/*
 * example_keith_bader_revisited.c — Finite-field basin dipoles and partitions of
 * the induced current in H2, LiH, HF, CO and H2O.
 *
 * The molecules are in aim's built-in compact basis, a code-test basis (CONVENTIONS.md, Section 5, item 3, Molecular
 * Auto Mode): it serves partitioning a density and exercising the code, not energies, states or response properties.
 * The lowest restricted determinants of HF and CO in it break the axial symmetry (a determinant of that kind is not the
 * state of the molecule), so Parts I and II take the symmetric GASSCF ground states of the two instead: HF in CAS(2,2) and
 * CO in the full valence CAS(10,8), Sigma+ states on orbitals that keep the group, with the electric response of
 * aim_gasscf_electric and the magnetic one of aim_wfn_run_gasscf_ensemble_magnetic (London orbitals, coupled-perturbed
 * state-averaged GASSCF). H2, LiH and H2O stay restricted determinants, which are minima in this basis.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_example_threads.h"

#include <ctype.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_EXAMPLE_THREAD_COUNT
#define AIM_EXAMPLE_THREAD_COUNT 0
#endif

/* CTest lists a case that exits 77 as Skipped (SKIP_RETURN_CODE, CMakeLists.txt). The comparisons with the literature
 * methods (Part III, the Keith per-basin polarizability; the H2+/HD+ series, the Keith-Bader reconciliation) exist only
 * when the library is built with AIM_ENABLE_LEGACY_LITERATURE: without it this program leaves them out, says so, and
 * exits 77 when everything else has passed. */
#define EXAMPLE_SKIP_CODE 77
static int g_legacy_skipped = 0;

static int compute_mu_z_basins(
    aim_ctx *ctx, int32_t nat, const double *Z, const double *xyz, double ez,
    double *mu_mol_out, double *mu_z_out, double *sum_N_out)
{
    const double E_vec[3] = {0.0, 0.0, ez};
    double mu_ref[3];
    aim_wfn *w = aim_wfn_from_geometry_field(ctx, nat, Z, xyz, 0, 0, E_vec, NULL);
    if (!w) return 0;

    aim_basin_flow_result fl[4];
    memset(fl, 0, sizeof(fl));
    aim_cp_search_options cp_opt;
    memset(&cp_opt, 0, sizeof(cp_opt));
    cp_opt.box_margin = 5.0;
    /* The polarizability from the basin dipoles is held to 1e-4 against the molecular one, a difference of dipoles at +-0.002
     * of at most 4e-7: the combined tolerance of the flow is 2e-7, ten times finer than the 2e-6 whose sector-reduced
     * dipoles of water were off by 2.5e-7 (the request, not the integrator, was too loose). */
    aim_basin_flow_options fopt = {1e-12, 2e-8, 2e-7, 4096, 1024};
    aim_density_basins_report drep;
    memset(&drep, 0, sizeof(drep));
    int32_t rc = nat == 2
        ? aim_integrate_diatomic_basins(ctx, w, &cp_opt, 1e-5, fl, &drep)
        : aim_integrate_density_basins_flow_sym(ctx, w, &cp_opt, &fopt, AIM_SYM_MAXIMAL, 4, fl, &drep, NULL);
    if (rc != AIM_OK || drep.n_basins < nat ||
        fabs(drep.closure_residual) > fmax(5e-3, 2e-4 * drep.n_electrons)) {
        fprintf(stderr, "Basin integration Fz=%g: status=%d, unconverged=%d, population residual=%g\n",
                ez, (int)rc, (int)drep.n_unconverged_basins, drep.closure_residual);
        aim_wfn_destroy(w);
        return 0;
    }
    /* Sum every electronic basin once, including non-nuclear attractors. */
    double mu_z = 0.0;
    for (int32_t a = 0; a < nat; ++a) mu_z += Z[a] * xyz[3 * a + 2];
    for (int32_t b = 0; b < drep.n_basins; ++b) {
        mu_z += fl[b].dipole[2] - fl[b].N * fl[b].moment_origin_xyz[2];
    }
    if (mu_mol_out) {
        if (aim_md_molecular_dipole(w, NULL, mu_ref) != AIM_OK) {
            aim_wfn_destroy(w);
            return 0;
        }
        *mu_mol_out = mu_ref[2];
    }
    if (mu_z_out) *mu_z_out = mu_z;
    if (sum_N_out) *sum_N_out = drep.sum_N;
    aim_wfn_destroy(w);
    return 1;
}

/* Pieces. With no argument the program runs all four parts in order, as it always has. --part N[,N...] chooses parts and
 * --molecule NAME[,NAME...] chooses molecules (either may be repeated); together they choose those molecules of those parts:
 * Parts I and II take H2 LiH HF CO H2O, Part III CN- NH4+ H3O+ Li2, Part IV H2+ HD+. A piece builds every wavefunction it
 * needs, so what it prints is what the full run prints for it. CTest registers the pieces as c_example_kb_* with the label
 * kb_split (CMakeLists.txt), so that they run side by side.
 * Exit status: 0 the checks passed, 1 one failed, 2 the arguments are not valid, 77 (EXAMPLE_SKIP_CODE) the checks passed and
 * the legacy literature comparisons of the piece are not built. A run with a selector names what failed on stderr (kb_fail);
 * the run without one prints what it always did. */
#define KB_PARTS 4
#define KB_MOL_MAX 32
#define KB_NAME_MAX 16

static const char *const kb_part_name[KB_PARTS + 1] = {"", "I", "II", "III", "IV"};
static const char *const kb_part_mols[KB_PARTS + 1][6] = {
    {NULL},
    {"H2", "LiH", "HF", "CO", "H2O", NULL},
    {"H2", "LiH", "HF", "CO", "H2O", NULL},
    {"CN-", "NH4+", "H3O+", "Li2", NULL},
    {"H2+", "HD+", NULL}
};

static struct {
    int chosen;                          /* --part or --molecule was given */
    int list;                            /* --list: print the pieces that are selected and stop */
    int n_part;
    int part_on[KB_PARTS + 1];
    int n_mol;
    char mol[KB_MOL_MAX][KB_NAME_MAX];
} g_sel;

static int kb_same_name(const char *a, const char *b)
{
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        ++a;
        ++b;
    }
    return *a == *b;
}

/* does this molecule of this part run? A name that kb_part_mols does not list would run in the full run and in no piece, so it
 * stops the program instead. */
static int kb_selected(int part, const char *name)
{
    int listed = 0;
    for (int i = 0; kb_part_mols[part][i]; ++i) listed |= kb_same_name(kb_part_mols[part][i], name);
    if (!listed) {
        fprintf(stderr, "internal error: %s of Part %s is not in kb_part_mols\n", name, kb_part_name[part]);
        exit(2);
    }
    if (g_sel.n_part > 0 && !g_sel.part_on[part]) return 0;
    if (g_sel.n_mol == 0) return 1;
    for (int i = 0; i < g_sel.n_mol; ++i) {
        if (kb_same_name(g_sel.mol[i], name)) return 1;
    }
    return 0;
}

static int kb_part_active(int part)
{
    for (int i = 0; kb_part_mols[part][i]; ++i) {
        if (kb_selected(part, kb_part_mols[part][i])) return 1;
    }
    return 0;
}

static int kb_runs_everything(void)
{
    for (int p = 1; p <= KB_PARTS; ++p) {
        for (int i = 0; kb_part_mols[p][i]; ++i) {
            if (!kb_selected(p, kb_part_mols[p][i])) return 0;
        }
    }
    return 1;
}

static void kb_usage(FILE *fp)
{
    fprintf(fp,
            "usage: example_keith_bader_revisited [--part N[,N...]]... [--molecule NAME[,NAME...]]... [--list]\n"
            "  no argument   all four parts, in order\n"
            "  --part N      Part N (1 to 4)\n"
            "  --molecule M  Parts I and II: H2 LiH HF CO H2O; Part III: CN- NH4+ H3O+ Li2; Part IV: H2+ HD+\n"
            "  both          the molecules named, in the parts named\n"
            "  --list        print the pieces selected (part and molecule), one to a line, and stop\n"
            "exit status: 0 passed, 1 a check failed, 2 the arguments are not valid, "
            "77 passed without the legacy literature comparisons\n");
}

/* 0: run what is selected; 1: the usage was asked for and printed; 2: the arguments are not valid (the reason is on stderr) */
static int kb_parse_args(int argc, char **argv)
{
    for (int i = 1; i < argc; ++i) {
        const char *arg = argv[i];
        const char *list = NULL;
        int is_part = 0;
        if (strcmp(arg, "-h") == 0 || strcmp(arg, "--help") == 0) {
            kb_usage(stdout);
            return 1;
        }
        if (strcmp(arg, "--list") == 0) {
            g_sel.list = 1;
            continue;
        }
        if (strcmp(arg, "--part") == 0 || strncmp(arg, "--part=", 7) == 0) {
            is_part = 1;
            if (arg[6] == '=') list = arg + 7;
        } else if (strcmp(arg, "--molecule") == 0 || strncmp(arg, "--molecule=", 11) == 0) {
            is_part = 0;
            if (arg[10] == '=') list = arg + 11;
        } else {
            fprintf(stderr, "unknown argument '%s'\n", arg);
            kb_usage(stderr);
            return 2;
        }
        if (!list) {
            if (i + 1 >= argc) {
                fprintf(stderr, "%s needs a value\n", arg);
                kb_usage(stderr);
                return 2;
            }
            list = argv[++i];
        }
        for (const char *p = list;;) {
            char item[KB_NAME_MAX];
            size_t n = strcspn(p, ",");
            if (n == 0 || n >= sizeof(item)) {
                fprintf(stderr, "'%s' is not a comma list of %s\n", list, is_part ? "parts (1 to 4)" : "molecule names");
                kb_usage(stderr);
                return 2;
            }
            memcpy(item, p, n);
            item[n] = '\0';
            if (is_part) {
                if (item[1] != '\0' || item[0] < '1' || item[0] > '0' + KB_PARTS) {
                    fprintf(stderr, "part '%s': the parts are 1 to %d\n", item, KB_PARTS);
                    kb_usage(stderr);
                    return 2;
                }
                if (!g_sel.part_on[item[0] - '0']) {
                    g_sel.part_on[item[0] - '0'] = 1;
                    ++g_sel.n_part;
                }
            } else {
                if (g_sel.n_mol >= KB_MOL_MAX) {
                    fprintf(stderr, "more than %d --molecule names\n", KB_MOL_MAX);
                    return 2;
                }
                memcpy(g_sel.mol[g_sel.n_mol++], item, n + 1u);
            }
            p += n;
            if (*p == '\0') break;
            ++p;
        }
    }
    g_sel.chosen = g_sel.n_part > 0 || g_sel.n_mol > 0;
    /* a name that no selected part has is a mistake, not an empty selection that passes */
    for (int i = 0; i < g_sel.n_mol; ++i) {
        int known = 0;
        for (int p = 1; p <= KB_PARTS; ++p) {
            if (g_sel.n_part > 0 && !g_sel.part_on[p]) continue;
            for (int k = 0; kb_part_mols[p][k]; ++k) {
                if (kb_same_name(g_sel.mol[i], kb_part_mols[p][k])) known = 1;
            }
        }
        if (!known) {
            fprintf(stderr, "molecule '%s' is in none of the selected parts\n", g_sel.mol[i]);
            kb_usage(stderr);
            return 2;
        }
    }
    return 0;
}

static void kb_list_pieces(void)
{
    for (int p = 1; p <= KB_PARTS; ++p) {
        for (int i = 0; kb_part_mols[p][i]; ++i) {
            if (kb_selected(p, kb_part_mols[p][i])) printf("%d %s\n", p, kb_part_mols[p][i]);
        }
    }
}

/* "Part I: H2, LiH; Part II: HF" */
static void kb_print_selection(void)
{
    for (int p = 1, first_part = 1; p <= KB_PARTS; ++p) {
        if (!kb_part_active(p)) continue;
        printf("%sPart %s:", first_part ? "" : "; ", kb_part_name[p]);
        first_part = 0;
        for (int i = 0, first = 1; kb_part_mols[p][i]; ++i) {
            if (!kb_selected(p, kb_part_mols[p][i])) continue;
            printf("%s %s", first ? "" : ",", kb_part_mols[p][i]);
            first = 0;
        }
    }
}

/* the failed clause of a piece, on stderr, by name and with the values it compares: no tolerance is repeated here */
#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 3, 4)))
#endif
static void kb_fail(int part, const char *piece, const char *fmt, ...)
{
    if (!g_sel.chosen) return; /* the run without a selector fails as it always did; remove this line to name the clause there too */
    va_list ap;
    fflush(stdout); /* the rows before the failure come first in a log that holds both streams */
    fprintf(stderr, "FAIL: Part %s, %s: ", kb_part_name[part], piece);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
}

/* A failure message for a check whose failure path has no room for a line of ours (one line under a condition that carries its
 * tolerances): kb_defer sets it before the check, kb_defer_clear removes it once the check has passed, and what is left when the
 * program ends is printed then, by the exit handler. */
static char g_deferred[640];

static void kb_report_deferred(void)
{
    if (g_sel.chosen && g_deferred[0]) {
        fflush(stdout);
        fputs(g_deferred, stderr);
    }
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 3, 4)))
#endif
static void kb_defer(int part, const char *piece, const char *fmt, ...)
{
    va_list ap;
    int n = snprintf(g_deferred, sizeof(g_deferred), "FAIL: Part %s, %s: ", kb_part_name[part], piece);
    if (n < 0 || (size_t)n >= sizeof(g_deferred)) {
        g_deferred[0] = '\0';
        return;
    }
    va_start(ap, fmt);
    int m = vsnprintf(g_deferred + n, sizeof(g_deferred) - (size_t)n, fmt, ap);
    va_end(ap);
    size_t used = m < 0 ? (size_t)n : (size_t)n + (size_t)m;
    if (used + 2u > sizeof(g_deferred)) used = sizeof(g_deferred) - 2u;
    g_deferred[used] = '\n';
    g_deferred[used + 1u] = '\0';
}

static void kb_defer_clear(void)
{
    g_deferred[0] = '\0';
}

/* The symmetric GASSCF states of HF and CO (Parts I and II). The lowest restricted determinant of the compact basis breaks the
 * axial group in both (CONVENTIONS.md, Section 4.14, item 17), so a determinant is not the state of the molecule; these are.
 * Each is the lowest root of the totally symmetric irrep (Sigma+) of the exact axial group, singlet, on orbitals that keep the
 * group (the seed is the cylindrical determinant, AIM_SCF_TARGET_FULL_GROUP), optimized to its own stationary point:
 *   HF  CAS(2,2): the sigma bond 3sigma/4sigma*. 1sigma, 2sigma and the 1pi pair are inactive, so the state is the closed-shell
 *       state of the molecule and no Delta or Pi-pair state can stand in its place (in CAS(8,5) the lowest root of the
 *       singlet sector is a degenerate Delta pair 0.116 Ha below the Sigma+ state: the poor 2p lone pairs of this basis).
 *   CO  CAS(10,8): the full valence space of the molecule (3sigma to 6sigma and 1pi, 2pi), 1sigma and 2sigma inactive.
 * References: Dalton 2026.0-dev MCSCF in C2v with the same basis (the recipe of src/aim_wfx_write.c written as INTGRL input), orbitals
 * and CI converged to 1e-10: energy, GIAO shieldings (**PROPERTIES .SHIELD), chi_zz (.MAGNET: on the axis there is no
 * paramagnetic term, and the current moment equals the energy curvature) and the dipole-length linear response alpha_zz
 * (**RESPONSE *LINEAR .DIPLEN). chi_iso is the current-moment magnetizability (London), the moment of the induced current, which
 * in a finite London basis differs from the energy-curvature magnetizability that Dalton reports (the second-order London
 * basis-derivative term; CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF): its pin is the value of this library at the converged state, whose
 * first-order density is verified against an independent numpy finite-field complex CASSCF on the same Hamiltonian family for the
 * smaller spaces (tests/test_gasscf_magnetic_ref.c), and whose common-gauge limit equals Dalton's .NOLOND. The energy-curvature
 * magnetizability comes with stream 7b. The provenance is in CONVENTIONS.md. Both pieces ask the solver for grad_tol 1e-8, so no
 * result depends on where the solver happens to stop (the electric response refuses a gradient above 1e-7, the magnetic one 1e-6). */
typedef struct kb_gas_state {
    int mol;                            /* index into the molecules of Parts I and II */
    int32_t n_inactive, n_active, n_active_electrons;
    double grad_tol;
    const char *space;
    double energy_ha;                   /* Dalton MCSCF */
    double alpha_zz;                    /* Dalton linear response */
    double chi_iso;                     /* current-moment magnetizability (London), field au (times c^2); the library's own value */
    double chi_zz;                      /* Dalton .MAGNET, equal to the current-moment magnetizability on the axis */
    double sigma_ppm[2];                /* Dalton .SHIELD */
} kb_gas_state;

static const kb_gas_state kb_gas[2] = {
    {2, 4, 2, 2, 1e-10, "CAS(2,2) sigma bond", -94.049217468326, 3.927700338, -1.276720, -1.329786695,
     {-1173.4702, 119.5038}},
    {3, 2, 8, 10, 1e-8, "CAS(10,8) full valence", -106.215158225617, 3.333046763, -0.413472, -1.739020761, {13.3249, -306.3179}}
};

static const kb_gas_state *kb_gas_find(int mol)
{
    for (int i = 0; i < 2; ++i) if (kb_gas[i].mol == mol) return kb_gas + i;
    return NULL;
}

typedef struct kb_state {
    aim_wfn *w;                         /* an RHF wavefunction (owned) or the state of a GASSCF result (borrowed) */
    aim_gasscf_ensemble_result *res;
} kb_state;

static void kb_state_destroy(kb_state *s)
{
    if (s->res) aim_gasscf_ensemble_result_destroy(s->res);
    else aim_wfn_destroy(s->w);
    s->w = NULL;
    s->res = NULL;
}

/* The symmetric GASSCF state of `gs` at the geometry, with its magnetic response (magnetic != 0, attached to the wavefunction)
 * or its electric one (erep). Returns 0 and a message on stderr when something is refused. */
static int kb_gas_run(aim_ctx *ctx, int32_t nat, const double *Z, const double *xyz, const kb_gas_state *gs, int magnetic,
                      kb_state *out, double *energy_out, aim_gasscf_magnetic_report *mrep, aim_gasscf_electric_report *erep,
                      const char *where)
{
    memset(out, 0, sizeof(*out));
    aim_wfn *seed = aim_wfn_from_geometry_target(ctx, nat, Z, xyz, 0, 0, AIM_SCF_TARGET_FULL_GROUP, NULL);
    if (!seed) { fprintf(stderr, "no cylindrical determinant for the seed of the %s state\n", gs->space); return 0; }
    aim_gasscf_spec common;
    memset(&common, 0, sizeof(common));
    common.n_gas = 1;
    common.gas_norb[0] = gs->n_active;
    common.cum_min[0] = common.cum_max[0] = gs->n_active_electrons;
    common.n_inactive = gs->n_inactive;
    common.grad_tol = gs->grad_tol;
    common.max_iterations = 300;
    aim_gasscf_ensemble_spec *spec = NULL;
    int32_t rc = aim_gasscf_ensemble_spec_create_symmetric_ground(seed, &common, 1, &spec);
    if (rc != AIM_OK) {
        fprintf(stderr, "symmetric ground state request refused: %s\n", aim_last_error_detail());
        aim_wfn_destroy(seed);
        return 0;
    }
    aim_gasscf_ensemble_report solve;
    memset(&solve, 0, sizeof(solve));
    if (magnetic) {
        out->res = aim_wfn_run_gasscf_ensemble_magnetic(ctx, seed, spec, NULL, mrep, &solve);
        if (!out->res) fprintf(stderr, "%s magnetic response (%s): status %d: %s | %s\n", gs->space, where, (int)mrep->status, mrep->detail, solve.detail);
    } else {
        aim_gasscf_electric_state est[1];
        out->res = aim_wfn_run_gasscf_ensemble_electric(ctx, seed, spec, 1, est, erep, &solve);
        if (!out->res) fprintf(stderr, "%s electric response (%s): status %d: %s\n", gs->space, where, (int)erep->status, solve.detail);
    }
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(seed);
    if (!out->res) return 0;
    out->w = (aim_wfn *)aim_gasscf_ensemble_result_aggregate_wfn(out->res);
    if (energy_out) *energy_out = solve.aggregate_energy_hartree;
    return out->w != NULL;
}

int main(int argc, char **argv)
{
    int arg_status = kb_parse_args(argc, argv);
    if (arg_status != 0) return arg_status == 1 ? 0 : 2;
    if (g_sel.list) {
        kb_list_pieces();
        return 0;
    }
    if (g_sel.chosen) (void)atexit(kb_report_deferred);
    int32_t thread_count = aim_example_thread_count(AIM_EXAMPLE_THREAD_COUNT);
    if (thread_count < 0) return 2;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, thread_count);
    if (!ctx) return 1;

    static const struct {
        const char *name;
        int32_t nat;
        double Z[3];
        double xyz[9];
    } mols[5] = {
        {"H2",  2, {1.0, 1.0, 0.0}, {0.0, 0.0, -0.7,  0.0, 0.0,  0.7,  0.0, 0.0, 0.0}},
        {"LiH", 2, {3.0, 1.0, 0.0}, {0.0, 0.0,  0.0,  0.0, 0.0,  3.01, 0.0, 0.0, 0.0}},
        {"HF",  2, {9.0, 1.0, 0.0}, {0.0, 0.0,  0.0,  0.0, 0.0,  1.73, 0.0, 0.0, 0.0}},
        {"CO",  2, {6.0, 8.0, 0.0}, {0.0, 0.0,  0.0,  0.0, 0.0,  2.13, 0.0, 0.0, 0.0}},
        {"H2O", 3, {8.0, 1.0, 1.0}, {0.0, 0.0,  0.0,  0.0, 1.43, 1.11, 0.0, -1.43, 1.11}}
    };
    /* Independent restricted Hartree-Fock GIAO/CPHF references in precisely
     * these geometries and the compact electronic basis of the SCF driver.
     * PySCF 2.15.1, properties 4eee5a430fb47eca5962f36fdcaf75c2b87e7ede.
     * Shieldings use the PySCF NMR operator. Magnetic moments are separate
     * integrals of (r - R_charge) x j^(B) / 2 from the PySCF occupied
     * London orbitals and their CPHF response (molecular grid level 5).
     * A finite field-dependent basis gives additional terms in d²E/dB².
     * Field normalization is B_au = B_Gaussian/c.
     * HF and CO are the symmetry-broken states of this basis. The cylindrical RHF state of CO (E = -105.753519805951 Ha,
     * which PySCF's default start reaches) is a saddle: two degenerate Delta modes of its orbital Hessian, at -0.353 Ha,
     * distort the density into a transverse quadrupole, and the lowest RHF state is the symmetry-broken minimum 0.0191 Ha
     * below it, which the SCF of this program returns at F = 0 and +-0.002 au. Its references are those of the state that
     * the stability analysis of PySCF follows to (stability.rhf_internal, two rounds, the same programs as above): the rotations
     * about the axis make it a continuous orbit of states of equal energy, and chi_iso, chi_zz and the shieldings are the mean
     * over eight members of the orbit (spread of the members: 8e-7 in chi_iso, 4e-6 in chi_zz, 4e-4 ppm in sigma, the
     * orientation dependence of the grid). The finite-field alpha_zz of Part I from the dipoles of PySCF at +-0.002 au is 4.14121
     * on this branch (the cylindrical saddle: 4.45482). */
    static const struct {
        double rhf_ha, chi_iso, chi_zz, sigma_ppm[3];
    } ref[5] = {
        {-1.132363703058, -0.824939810, -0.752892291, {26.697662, 26.697662, 0}},
        {-7.802500926541, -1.300503368, -1.458053961, {89.166650, 27.912354, 0}},
        {-94.817723614961, -4.257128100, -8.912566966, {2596.051751, 90.477701, 0}},
        {-105.772603696322, 2.206481300, 2.433721717, {-524.289255, -1484.633753, 0}},
        {-72.909786636516, -1.378144122, -1.702968372, {-1104.883409, 19.649302, 19.649302}}
    };

    const double E_step = 0.002;
    if (!kb_part_active(1)) goto part_1_done;
    printf("=== Part I: Electric polarizability from analytical and integrated dipoles ===\n");
    printf("%-5s  Sum_N      alpha_zz(AO)  alpha_zz(sum A)  Shift+10 diff   Origin-Invariant?\n", "Mol");
    for (int m = 0; m < 5; ++m) {
        if (!kb_selected(1, mols[m].name)) continue;
        int32_t nat = mols[m].nat;
        const kb_gas_state *gs = kb_gas_find(m);
        if (gs) {
            /* HF and CO: the symmetric GASSCF state, alpha_zz from its coupled-perturbed response (aim_gasscf_electric). The
             * partition of a response density over basins exists for determinants only: there is no basin sum here. */
            double xyz_shift[9], e0 = 0.0;
            memcpy(xyz_shift, mols[m].xyz, sizeof(xyz_shift));
            for (int a = 0; a < nat; ++a) xyz_shift[3 * a + 2] += 10.0;
            kb_state s0, s1;
            aim_gasscf_electric_report er0, er1;
            memset(&er0, 0, sizeof(er0));
            memset(&er1, 0, sizeof(er1));
            int got = kb_gas_run(ctx, nat, mols[m].Z, mols[m].xyz, gs, 0, &s0, &e0, NULL, &er0, "the geometry");
            if (got) {
                got = kb_gas_run(ctx, nat, mols[m].Z, xyz_shift, gs, 0, &s1, NULL, NULL, &er1, "the geometry shifted by +10 in z");
                if (!got) kb_state_destroy(&s0);
            }
            if (!got) {
                aim_ctx_destroy(ctx);
                kb_fail(1, mols[m].name, "symmetric GASSCF state %s: the electric response was not obtained", gs->space);
                return 1;
            }
            double alpha = er0.polarizability_au[8], shift_diff = fabs(er1.polarizability_au[8] - alpha), n_el = 0.0;
            for (int a = 0; a < nat; ++a) n_el += mols[m].Z[a];
            int good = er0.status == AIM_OK && er1.status == AIM_OK && fabs(alpha - gs->alpha_zz) < 1e-5 &&
                       shift_diff < 1e-5 && fabs(e0 - gs->energy_ha) < 2e-8;
            printf("%-5s  %8.5f   %12.5f   %14s   %12.3e   %s   (%s: E=%.9f, Dalton alpha_zz %.6f, %d negative orbital curvatures)\n",
                   mols[m].name, n_el, alpha, "none (GASSCF)", shift_diff, good ? "YES" : "NO", gs->space, e0, gs->alpha_zz,
                   (int)er0.negative_orbital_curvatures);
            fflush(stdout);
            kb_state_destroy(&s0);
            kb_state_destroy(&s1);
            if (!good) {
                aim_ctx_destroy(ctx);
                kb_fail(1, mols[m].name, "polarizability of the symmetric GASSCF state %s: alpha_zz=%.7f (Dalton %.7f), "
                        "shift difference %.3e, energy %.9f (Dalton %.9f)", gs->space, alpha, gs->alpha_zz, shift_diff, e0,
                        gs->energy_ha);
                return 1;
            }
            continue;
        }
        double ref_p, ref_m, mu_p, mu_m, sum_Np, sum_Nm;
        if (!compute_mu_z_basins(ctx, nat, mols[m].Z, mols[m].xyz, +E_step, &ref_p, &mu_p, &sum_Np) ||
            !compute_mu_z_basins(ctx, nat, mols[m].Z, mols[m].xyz, -E_step, &ref_m, &mu_m, &sum_Nm)) {
            aim_ctx_destroy(ctx);
            kb_fail(1, mols[m].name, "basin dipoles at Fz = +-%g, original origin: not obtained "
                    "(SCF in the field, basin integration or molecular dipole)", E_step);
            return 1;
        }
        double alpha_mol = (ref_p - ref_m) / (2.0 * E_step);
        double alpha_sum = (mu_p - mu_m) / (2.0 * E_step);

        double xyz_shift[9];
        memcpy(xyz_shift, mols[m].xyz, sizeof(xyz_shift));
        for (int a = 0; a < nat; ++a) xyz_shift[3 * a + 2] += 10.0;
        double mu_sp = 0.0, mu_sm = 0.0;
        if (!compute_mu_z_basins(ctx, nat, mols[m].Z, xyz_shift, +E_step, NULL, &mu_sp, NULL) ||
            !compute_mu_z_basins(ctx, nat, mols[m].Z, xyz_shift, -E_step, NULL, &mu_sm, NULL)) {
            aim_ctx_destroy(ctx);
            kb_fail(1, mols[m].name, "basin dipoles at Fz = +-%g, shifted by +10: not obtained "
                    "(SCF in the field, basin integration or molecular dipole)", E_step);
            return 1;
        }
        double alpha_shift = (mu_sp - mu_sm) / (2.0 * E_step);
        double shift_diff = fabs(alpha_shift - alpha_sum);
        int ok = (alpha_mol > 0.1) && (fabs(alpha_sum - alpha_mol) < 1e-4) && (shift_diff < 1e-2);
        printf("%-5s  %8.5f   %12.5f   %14.5f   %12.3e   %s\n",
               mols[m].name, 0.5 * (sum_Np + sum_Nm), alpha_mol, alpha_sum, shift_diff, ok ? "YES" : "NO");
        fflush(stdout);
        if (!ok) {
            aim_ctx_destroy(ctx);
            kb_fail(1, mols[m].name, "polarizability (alpha_zz(AO) positive, alpha_zz(sum A) equal to it, the same after the shift of +10): "
                    "alpha_zz(AO)=%.6f alpha_zz(sum A)=%.6f |sum A - AO|=%.3e shift diff=%.3e",
                    alpha_mol, alpha_sum, fabs(alpha_sum - alpha_mol), shift_diff);
            return 1;
        }
    }
part_1_done:
    if (!kb_part_active(2)) goto part_2_done;

    printf("\n=== Part II: Magnetic response (local and interbasin moments) ===\n");
    printf("Note: built-in compact basis, a code-test basis (CONVENTIONS.md, Section 5, item 3, Molecular Auto Mode). The lowest RHF states of HF and CO break the axial symmetry in it; those two are the symmetric GASSCF states (HF CAS(2,2), CO CAS(10,8)) with the response of the state-averaged functional. A negative curvature of the imaginary (time-odd) orbital rotations is reported, not refused (HF CAS(2,2) has two, being a saddle of the real rotations as well; CO CAS(10,8) has none). Use a host-computed wavefunction for chemistry.\n");
    printf("chi: the current-moment magnetizability (London), Gaussian atomic units: the moment (1/2c) int (r - R) x j of the induced current. It is not the energy curvature d2E/dB2, which adds the second-order London basis-derivative term (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF).\n");
    printf("%-5s  chi_iso(mol)  KeithLocal   FluxCorr    sum(L+F)     LocalFrac   Closure     Shift(+7,-5,+10)\n", "Mol");
    for (int m = 0; m < 5; ++m) {
        if (!kb_selected(2, mols[m].name)) continue;
        int32_t nat = mols[m].nat;
        const kb_gas_state *gs = kb_gas_find(m);
        double energy = 0.0;
        double xyz_shift[9];
        for (int a = 0; a < nat; ++a) {
            xyz_shift[3 * a + 0] = mols[m].xyz[3 * a + 0] + 7.0;
            xyz_shift[3 * a + 1] = mols[m].xyz[3 * a + 1] - 5.0;
            xyz_shift[3 * a + 2] = mols[m].xyz[3 * a + 2] + 10.0;
        }
        kb_state S, SS;
        memset(&S, 0, sizeof(S));
        memset(&SS, 0, sizeof(SS));
        aim_gasscf_magnetic_report gas_rep, gas_reps;
        memset(&gas_rep, 0, sizeof(gas_rep));
        memset(&gas_reps, 0, sizeof(gas_reps));
        if (gs) {
            /* the symmetric GASSCF state, and its response by the coupled-perturbed equations of the state-averaged functional
             * (aim_wfn_run_gasscf_ensemble_magnetic): London orbitals, imaginary orbital and CI response, induced current */
            if (!kb_gas_run(ctx, nat, mols[m].Z, mols[m].xyz, gs, 1, &S, &energy, &gas_rep, NULL, "the geometry") ||
                !kb_gas_run(ctx, nat, mols[m].Z, xyz_shift, gs, 1, &SS, NULL, &gas_reps, NULL, "the geometry shifted by (+7,-5,+10)")) {
                kb_state_destroy(&S); kb_state_destroy(&SS);
                kb_fail(2, mols[m].name, "symmetric GASSCF state %s: the magnetic response was not obtained", gs->space);
                aim_ctx_destroy(ctx); return 1;
            }
        } else {
            S.w = aim_wfn_from_geometry(ctx, nat, mols[m].Z, mols[m].xyz, 0, 0, &energy);
            SS.w = aim_wfn_from_geometry(ctx, nat, mols[m].Z, xyz_shift, 0, 0, NULL);
        }
        aim_wfn *w = S.w, *ws = SS.w;
        const double ref_energy = gs ? gs->energy_ha : ref[m].rhf_ha;
        const double ref_chi_iso = gs ? gs->chi_iso : ref[m].chi_iso;
        const double ref_chi_zz = gs ? gs->chi_zz : ref[m].chi_zz;
        const double *ref_sigma = gs ? gs->sigma_ppm : ref[m].sigma_ppm;
        if (!w || !ws || !(fabs(energy - ref_energy) < (gs ? 2e-8 : 2e-9))) {
            fprintf(stderr, "%s energy %.12f, reference %.12f Ha\n", mols[m].name, energy, ref_energy);
            kb_fail(2, mols[m].name, "%s: %s (E=%.12f, reference %.12f Ha)", gs ? "symmetric GASSCF state" : "built-in RHF",
                    !w ? "no wavefunction at the original geometry" : !ws ? "no wavefunction at the shifted geometry"
                                                                         : gs ? "energy differs from the Dalton MCSCF reference"
                                                                              : "energy differs from the PySCF reference",
                    energy, ref_energy);
            kb_state_destroy(&S); kb_state_destroy(&SS); aim_ctx_destroy(ctx); return 1;
        }

        aim_magnetic_atom_result at[3], ats[3];
        aim_magnetic_response_report rep, reps;
        int32_t response_rc = aim_eval_magnetic_response(ctx, w, at, NULL, &rep);
        if (response_rc != AIM_OK) {
            fprintf(stderr, "%s unshifted magnetic response failed: status=%d\n", mols[m].name, (int)response_rc);
            kb_fail(2, mols[m].name, "magnetic response at the original geometry: status=%d", (int)response_rc);
            kb_state_destroy(&S); kb_state_destroy(&SS); aim_ctx_destroy(ctx); return 1;
        }
        response_rc = aim_eval_magnetic_response(ctx, ws, ats, NULL, &reps);
        if (response_rc != AIM_OK) {
            fprintf(stderr, "%s shifted magnetic response failed: status=%d\n", mols[m].name, (int)response_rc);
            kb_fail(2, mols[m].name, "magnetic response at the shifted geometry: status=%d", (int)response_rc);
            kb_state_destroy(&S); kb_state_destroy(&SS); aim_ctx_destroy(ctx); return 1;
        }
        double sum_tot = rep.chi_iso_keith_local_sum_au + rep.chi_iso_flux_corr_sum_au;
        double sdiff = fabs(reps.chi_iso_mol_au - rep.chi_iso_mol_au);
        double c2 = AIM_C_AU * AIM_C_AU;
        double err_iso = c2 * rep.chi_iso_mol_au - ref_chi_iso;
        double err_zz = c2 * rep.chi_zz_mol_au - ref_chi_zz;
        if (!(fabs(err_iso) < 2e-5 && fabs(err_zz) < 2e-5)) {
            fprintf(stderr, "%s current-moment magnetizability (London) differs from its reference (field au), iso=%+.5g, zz=%+.5g; ",
                    mols[m].name, err_iso, err_zz);
            fprintf(stderr, "chi_iso=%+.12g chi_zz=%+.12g ref_iso=%+.12g ref_zz=%+.12g\n",
                    c2 * rep.chi_iso_mol_au, c2 * rep.chi_zz_mol_au, ref_chi_iso, ref_chi_zz);
            kb_fail(2, mols[m].name, "chi_iso and chi_zz of the current-moment magnetizability (London) against the reference (field au): iso %+.5g, zz %+.5g",
                    err_iso, err_zz);
            kb_state_destroy(&S); kb_state_destroy(&SS); aim_ctx_destroy(ctx); return 1;
        }
        printf("%-5s  %11.6f  %11.6f  %10.6f  %11.6f   %8.3f   %9.2e   %9.2e\n",
               mols[m].name, rep.chi_iso_mol_au, rep.chi_iso_keith_local_sum_au,
               rep.chi_iso_flux_corr_sum_au, sum_tot, rep.keith_local_fraction,
               rep.closure_error_chi, sdiff);
        kb_defer(2, mols[m].name, "closure and origin shift of the current-moment chi_iso: closure error %.3e, shifted closure error %.3e, "
                 "chi_iso shift difference (+7,-5,+10) %.3e, |sum(L+F) - chi_iso| %.3e",
                 rep.closure_error_chi, reps.closure_error_chi, sdiff, fabs(sum_tot - rep.chi_iso_mol_au));
        if (rep.n_negative_rotation_curvatures > 0) {
            printf("   Stationary %s has %d negative magnetic rotation curvatures; lowest %.6g Ha\n",
                   gs ? "GASSCF state" : "RHF solution", (int)rep.n_negative_rotation_curvatures,
                   rep.smallest_rotation_curvature_ha);
        }
        if (!(rep.closure_error_chi < 1e-10 && reps.closure_error_chi < 1e-10 &&
              sdiff < 1e-8 && fabs(sum_tot - rep.chi_iso_mol_au) < 1e-10)) {
            kb_state_destroy(&S); kb_state_destroy(&SS); aim_ctx_destroy(ctx); return 1;
        }
        kb_defer_clear();

        /* Isotropic shielding includes induced currents in every basin. */
        for (int a = 0; a < nat; ++a) {
            double n_sdiff = fabs(ats[a].nmr_sigma_iso_ppm - at[a].nmr_sigma_iso_ppm);
            printf("   NMR[%s atom %d Z=%.0f]: sigma_iso=%.4f ppm (intra=%.4f + neighbor_flux=%.4f) | shift_diff=%.2e ppm\n",
                   mols[m].name, a + 1, mols[m].Z[a], at[a].nmr_sigma_iso_ppm,
                   at[a].nmr_sigma_intra_basin_ppm, at[a].nmr_sigma_neighbor_flux_ppm, n_sdiff);
            double n_err = at[a].nmr_sigma_iso_ppm - ref_sigma[a];
            if (!(n_sdiff < 1e-5 && fabs(n_err) < 0.05)) {
                fprintf(stderr, "%s atom %d shielding difference from GIAO/CPHF %+.5g ppm\n",
                        mols[m].name, a + 1, n_err);
                kb_fail(2, mols[m].name, "atom %d isotropic shielding: %+.5g ppm from GIAO/CPHF, %.2e ppm between the original and shifted origin",
                        a + 1, n_err, n_sdiff);
                kb_state_destroy(&S); kb_state_destroy(&SS); aim_ctx_destroy(ctx); return 1;
            }
        }
        if (gs)
            printf("   GASSCF %s: %d orbital pairs, %d negative imaginary-rotation curvatures (lowest %.4g Ha), orbital gradient %.1e, "
                   "|CP residual| %.1e, Hessian asymmetry %.1e\n", gs->space, (int)gas_rep.n_orbital_pairs,
                   (int)gas_rep.negative_orbital_curvatures, rep.smallest_rotation_curvature_ha, gas_rep.orbital_gradient_max,
                   gas_rep.max_equation_residual, gas_rep.hessian_asymmetry);
        kb_state_destroy(&S);
        kb_state_destroy(&SS);
    }
part_2_done:
    if (!kb_part_active(3)) goto part_3_done;

    printf("\n=== Part III: Charged-Ion & NNA Origin-Invariant Moving-IAS Electric Polarizability ===\n");
    printf("Ion    nbas  alpha_iso_mol   basin_sum_iso  closure_a    closure_dq   max_shift_diff\n");
    {
        /* CN-, NH4+ and H3O+: cylindrical or tetrahedral closed shells whose response exists. OH- and HCO+ of the corpus are
         * refused in the compact built-in basis (a symmetry-broken determinant has a null mode in its response Hessian:
         * test_keith_bader_oviedo_corpus.c and test_response_si.c say why). */
        static const char *const part3_ions[3] = {"CN-", "NH4+", "H3O+"};
        static const double part3_shift[3] = {7.0, -5.0, 10.0};
        for (int m = 0; m < 3; ++m) {
            if (!kb_selected(3, part3_ions[m])) continue;
            aim_corpus_entry_spec sp;
            if (aim_corpus_find(part3_ions[m], AIM_CORPUS_CLASS_CHARGED_IONS, &sp) != AIM_OK) {
                aim_ctx_destroy(ctx);
                kb_fail(3, part3_ions[m], "the ion is not in the corpus of charged ions (aim_corpus_find)");
                return 1;
            }
            double e0 = 0.0, e1 = 0.0;
            aim_wfn *w0 = aim_corpus_build_wfn(ctx, sp.index, NULL, NULL, &e0);
            aim_wfn *w1 = aim_corpus_build_wfn(ctx, sp.index, part3_shift, NULL, &e1);
            if (!w0 || !w1) {
                kb_fail(3, part3_ions[m], "no wavefunction at the %s geometry (aim_corpus_build_wfn)", !w0 ? "original" : "shifted");
                aim_wfn_destroy(w0); aim_wfn_destroy(w1); aim_ctx_destroy(ctx);
                return 1;
            }
            aim_electric_basin_result b0[8], b1[8];
            aim_electric_response_report r0, r1;
            memset(b0, 0, sizeof(b0));
            memset(b1, 0, sizeof(b1));
            if (aim_eval_electric_response(ctx, w0, 8, b0, NULL, &r0) != AIM_OK ||
                aim_eval_electric_response(ctx, w1, 8, b1, NULL, &r1) != AIM_OK) {
                aim_wfn_destroy(w0); aim_wfn_destroy(w1); aim_ctx_destroy(ctx);
                kb_fail(3, part3_ions[m], "electric response at the original or the shifted geometry did not return (aim_eval_electric_response)");
                return 1;
            }
            double sum_iso = 0.0, max_sdiff = 0.0;
            for (int32_t b = 0; b < r0.n_basins; ++b) {
                sum_iso += b0[b].alpha_iso;
                for (int k = 0; k < 9; ++k) {
                    double d = fabs(b1[b].alpha_total[k] - b0[b].alpha_total[k]);
                    if (d > max_sdiff) max_sdiff = d;
                }
            }
            printf("%-5s  %4d  %13.6f   %13.6f  %9.2e    %9.2e    %9.2e\n",
                   sp.slug, (int)r0.n_basins, r0.alpha_iso_mol_exact, sum_iso,
                   r0.closure_error_alpha, r0.closure_error_charge_deriv, max_sdiff);
            if (!(r0.n_basins == sp.n_atoms && r1.n_basins == r0.n_basins &&
                  r0.closure_error_alpha < 5e-3 && r1.closure_error_alpha < 5e-3 &&
                  r0.closure_error_charge_deriv < 1e-3 && r1.closure_error_charge_deriv < 1e-3 &&
                  max_sdiff < 5e-3)) {
                aim_wfn_destroy(w0); aim_wfn_destroy(w1); aim_ctx_destroy(ctx);
                kb_fail(3, part3_ions[m], "electric response: basins %d (atoms %d, shifted %d), closure error %.3e (shifted %.3e), "
                        "charge-derivative closure %.3e (shifted %.3e), largest alpha shift difference %.3e",
                        (int)r0.n_basins, (int)sp.n_atoms, (int)r1.n_basins, r0.closure_error_alpha, r1.closure_error_alpha,
                        r0.closure_error_charge_deriv, r1.closure_error_charge_deriv, max_sdiff);
                return 1;
            }
#ifdef AIM_ENABLE_LEGACY_LITERATURE
            {
                const double orig0[3] = {0.0, 0.0, 0.0};
                aim_legacy_keith_polarizability_reconcile k0[8], k1[8];
                if (aim_legacy_reconcile_keith_polarizability(1, r0.n_basins, b0, orig0, k0) != AIM_OK ||
                    aim_legacy_reconcile_keith_polarizability(1, r0.n_basins, b0, part3_shift, k1) != AIM_OK) {
                    aim_wfn_destroy(w0); aim_wfn_destroy(w1); aim_ctx_destroy(ctx);
                    kb_fail(3, part3_ions[m], "the Keith per-basin polarizability did not return (aim_legacy_reconcile_keith_polarizability)");
                    return 1;
                }
                double max_leg_shift = 0.0, max_aim_diff = 0.0;
                for (int32_t b = 0; b < r0.n_basins; ++b) {
                    for (int k = 0; k < 9; ++k) {
                        double dl = fabs(k1[b].alpha_total_legacy[k] - k0[b].alpha_total_legacy[k]);
                        double da = fabs(k1[b].alpha_total_aim[k] - k0[b].alpha_total_aim[k]);
                        if (dl > max_leg_shift) max_leg_shift = dl;
                        if (da > max_aim_diff) max_aim_diff = da;
                    }
                }
                if (!(max_leg_shift > 0.1 && max_aim_diff < 1e-10)) {
                    aim_wfn_destroy(w0); aim_wfn_destroy(w1); aim_ctx_destroy(ctx);
                    kb_fail(3, part3_ions[m], "Keith per-basin polarizability: the legacy form shifts by %.3e with the origin, "
                            "the AIM form by %.3e (the legacy form must depend on the origin, the AIM form not)",
                            max_leg_shift, max_aim_diff);
                    return 1;
                }
            }
#else
            g_legacy_skipped = 1;
#endif
            aim_wfn_destroy(w0);
            aim_wfn_destroy(w1);
        }

        if (!kb_selected(3, "Li2")) goto part_3_li2_done;
        aim_corpus_entry_spec li2_sp;
        if (aim_corpus_find("Li2", AIM_CORPUS_CLASS_NNA_IONIC, &li2_sp) != AIM_OK) {
            aim_ctx_destroy(ctx);
            kb_fail(3, "Li2", "the molecule is not in the corpus of non-nuclear-attractor ionic cases (aim_corpus_find)");
            return 1;
        }
        aim_wfn *w_li2 = aim_corpus_build_wfn(ctx, li2_sp.index, NULL, NULL, NULL);
        aim_electric_basin_result b_li2[8];
        aim_electric_response_report r_li2;
        memset(b_li2, 0, sizeof(b_li2));
        if (!w_li2 || aim_eval_electric_response(ctx, w_li2, 8, b_li2, NULL, &r_li2) != AIM_OK) {
            kb_fail(3, "Li2", "%s", !w_li2 ? "no wavefunction (aim_corpus_build_wfn)"
                                           : "electric response did not return (aim_eval_electric_response)");
            aim_wfn_destroy(w_li2); aim_ctx_destroy(ctx);
            return 1;
        }
        printf("Li2    %4d  %13.6f   n_non_nuclear=%d  closure_a=%.2e\n",
               (int)r_li2.n_basins, r_li2.alpha_iso_mol_exact, (int)r_li2.n_non_nuclear,
               r_li2.closure_error_alpha);
        if (!(r_li2.n_non_nuclear >= 1 && r_li2.n_basins == 3 && r_li2.closure_error_alpha < 1e-2)) {
            aim_wfn_destroy(w_li2); aim_ctx_destroy(ctx);
            kb_fail(3, "Li2", "electric response: non-nuclear attractors %d, basins %d, closure error %.3e",
                    (int)r_li2.n_non_nuclear, (int)r_li2.n_basins, r_li2.closure_error_alpha);
            return 1;
        }
        aim_wfn_destroy(w_li2);
part_3_li2_done: ;
    }
part_3_done:
    if (!kb_part_active(4)) goto part_4_done;

    printf("\n=== Part IV: H2+ / HD+ 4-Rung Series (Joint Manifold, Space/Spacetime CPs, Classical Comparator Line & Exp Convergence) ===\n");
    for (int is_hd = 0; is_hd <= 1; ++is_hd) {
        if (!kb_selected(4, is_hd ? "HD+" : "H2+")) continue;
        aim_h2p_series_report srep;
        if (aim_eval_h2p_hd_series(ctx, is_hd, 2.0, "cc-pvdz", "prot-sp-iso", &srep) != AIM_OK) {
            aim_ctx_destroy(ctx);
            kb_fail(4, is_hd ? "HD+" : "H2+", "the four-rung series did not return (aim_eval_h2p_hd_series)");
            return 1;
        }
        printf("--- %s (References: threshold-derived E0=%.8f Ha, nonadiabatic <R>=%.5f bohr, J=0 interval=%.3f cm^-1 | Comparator Line R_cl=%.2f) ---\n",
               is_hd ? "HD+" : "H2+", srep.E_exp_ha, srep.R_exp_bohr, srep.nu01_exp_cm1, srep.classical_R_bohr);
        printf("  Pinned GTO NEO-FCI (cc-pvdz/prot-sp-iso): NR E0=%.8f Ha | Dirac-Coulomb-Gaunt E0=%.8f Ha\n",
               srep.gto_neo_fci_nr_E0_ha, srep.gto_neo_fci_4c_E0_ha);
        for (int r = 0; r < 4; ++r) {
            const aim_h2p_series_rung *rg = &srep.rungs[r];
            printf("  [%d] %-34s | E0=%.8f |dE_exp|=%.2e Ha | <R>=%.5f <1/R>=%.5f | nu01=%.2f\n"
                   "      Expectation: %s\n"
                   "      Joint(R*=%.4f rank=%d sig=%d NA=%.6f NB=%.6f) | CompLine(NA=%.6f NB=%.6f zBCP=%.5f)\n"
                   "      Space{%d,%d,%d,%d} Spacetime(statRank=%d evt=(%d,%+d)) | c2_ex=%.4f c2_mod=%.4f | sig=(%.3f,%.3f) ppm\n",
                   r, rg->label, rg->E0_ha, rg->abs_err_vs_exp_ha, rg->exp_R_bohr, rg->exp_inv_R_au, rg->nu01_cm1,
                   rg->expectation_definition,
                   rg->joint_R_star_bohr, rg->joint_hess_rank, rg->joint_hess_sig, rg->joint_N_A, rg->joint_N_B,
                   rg->comp_line_N_A, rg->comp_line_N_B, rg->comp_line_z_bcp_bohr,
                   rg->space_cp_nbrc[0], rg->space_cp_nbrc[1], rg->space_cp_nbrc[2], rg->space_cp_nbrc[3],
                   rg->spacetime_stationary_rank4, rg->spacetime_event_rank4, rg->spacetime_event_sig4,
                   rg->stark_c2_exact_par, rg->stark_c2_model_par, rg->nmr_sigma_A_ppm, rg->nmr_sigma_B_ppm);
            if (rg->is_joint_manifold) {
                printf("      Axial curvature from two coupled channels plus complementary clamped response; "
                       "transverse alpha from radial average of the clamped ground channel\n"
                       "      Joint diamagnetic shielding=(%.4f, %.4f) ppm; radial-average clamped shielding=(%.4f, %.4f) ppm\n",
                       rg->nmr_sigma_dia_A_ppm, rg->nmr_sigma_dia_B_ppm,
                       rg->nmr_sigma_clamped_A_ppm, rg->nmr_sigma_clamped_B_ppm);
            }
        }
#ifdef AIM_ENABLE_LEGACY_LITERATURE
        aim_legacy_keith_bader_mc_reconcile kbr;
        memset(&kbr, 0, sizeof(kbr));
        if (aim_legacy_reconcile_keith_bader_mc(1, &srep, &kbr) != AIM_OK ||
            !(kbr.c2_par_bader_negT > 0.0 && kbr.c2_par_lchem_exact < 0.0 && kbr.raw_cation_shift_10bohr > 5.0)) {
            aim_ctx_destroy(ctx);
            kb_fail(4, is_hd ? "HD+" : "H2+", "Keith-Bader reconciliation (aim_legacy_reconcile_keith_bader_mc; zeros if it did not return): "
                    "c2_par Bader with -T %.6g, c2_par exact %.6g, raw cation shift at 10 bohr %.6g",
                    kbr.c2_par_bader_negT, kbr.c2_par_lchem_exact, kbr.raw_cation_shift_10bohr);
            return 1;
        }
#else
        g_legacy_skipped = 1;
#endif
        printf("  Change in absolute error from clamped NR to clamped Dirac: %+.3e Ha\n",
               srep.rungs[1].abs_err_vs_exp_ha - srep.rungs[0].abs_err_vs_exp_ha);
        if (!(srep.rungs[3].abs_err_vs_exp_ha < srep.rungs[2].abs_err_vs_exp_ha &&
              srep.rungs[2].abs_err_vs_exp_ha < srep.rungs[0].abs_err_vs_exp_ha)) {
            aim_ctx_destroy(ctx);
            kb_fail(4, is_hd ? "HD+" : "H2+", "the error against the spectroscopic E0 must fall from rung 0 through rung 2 to rung 3: "
                    "|dE_exp| of rungs 0 to 3 = %.3e, %.3e, %.3e, %.3e Ha",
                    srep.rungs[0].abs_err_vs_exp_ha, srep.rungs[1].abs_err_vs_exp_ha,
                    srep.rungs[2].abs_err_vs_exp_ha, srep.rungs[3].abs_err_vs_exp_ha);
            return 1;
        }
    }
part_4_done:

    aim_ctx_destroy(ctx);
    if (kb_runs_everything()) printf("PASS: Electric finite-field, magnetic partition and H2+/HD+ series checks passed.\n");
    else {
        printf("PASS: the checks of the selected pieces passed (");
        kb_print_selection();
        printf(").\n");
    }
    if (g_legacy_skipped) {
        fprintf(stderr, "SKIP: the legacy literature comparisons (the Keith per-basin polarizability of Part III, the Keith-Bader "
                        "reconciliation of the H2+/HD+ series) were not run: AIM_ENABLE_LEGACY_LITERATURE is OFF "
                        "(configure with -DAIM_ENABLE_LEGACY_LITERATURE=ON)\n");
        return EXAMPLE_SKIP_CODE;
    }
    return 0;
}
