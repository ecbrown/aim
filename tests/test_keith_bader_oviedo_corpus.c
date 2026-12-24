/*
 * test_keith_bader_oviedo_corpus.c — Five-class Bader / Laidig / Keith / Oviedo
 * benchmark corpus, unforced NNA Punctured-Maxwell BIE, and origin-invariant
 * moving-IAS electric polarizability verification.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"

#include <ctype.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Two kinds of claim, two bases (CONVENTIONS.md, Section 9, item 18). The compact built-in basis of aim_wfn_from_geometry is a
 * code-test basis: what it gives is asserted only where it is an identity of the method, which holds in any basis (the basin
 * populations sum to the electrons, the basin interaction energies to the energy of the SCF, the basin polarizabilities to the
 * molecular one, the response of an ion does not depend on the origin, the groups of an alkane transfer, and the density at the
 * bond critical point of H2, LiF and NaCl and at the non-nuclear attractor of Li2 has the signs it has in every basis). What
 * depends on the chemistry of the molecule (the charge-shift bond of F2, the pi bond of C2H4 against the cylindrical bond of C2H2,
 * HCN against HNC, and the responses of HF, OH- and HCO+) is asserted in cc-pVDZ, where the closed shell of each of them is the
 * stable lowest RHF state (aim_corpus_build_wfn_basis, aim_corpus_evaluate_entry_basis), and its SCF energy is the one of PySCF.
 *
 * Pieces. With no argument the program runs the whole corpus in order and prints on stdout what it always printed: the PASS line (and the
 * INFO line when the legacy comparison is not built); what it says on stderr as it goes is the progress below. The corpus is also a table of pieces (g_pieces below): one molecule, or the
 * pair of molecules that one assertion compares (HCN and HNC; propane and butane), in one basis, each with up to three stages.
 * --class N[,N...] chooses classes, --molecule NAME[,NAME...] chooses molecules (either may be repeated; a pair is chosen by either
 * of its names), --stage bie|response|legacy chooses stages and --basis compact|cc-pvdz chooses the basis; together they choose
 * those stages of those molecules of those classes in those bases. A piece builds every wavefunction it needs, so what it checks is
 * what the full run checks for it.
 *   bie       the critical-point search and the basin integration (with the basin interaction energies where the full run takes
 *             them: the integrator is the one of that call), the Zero-ODE flux of the diatomics, and the checks on what those
 *             give: closures of N and of the energy, N, G and E_BIE of the groups of Class 3, the bond critical points, the
 *             non-nuclear attractors, the charges of the isomers;
 *   response  the wavefunction and its electric response alone (and, for the ions of Class 5, the response at the shifted
 *             geometry and the curvature), with the checks on them: the closure, the origin invariance, the signs, alpha_iso of
 *             the groups of Class 3, and the responses that are refused with a named null mode;
 *   legacy    the comparison with Keith's per-basin polarizability, which needs AIM_ENABLE_LEGACY_LITERATURE.
 * Both stages of a piece in one run (the default) make the one call of the full run, with the same flags. Alone, each takes
 * what its checks read from the same functions and nothing else: the basin integrator of the bie stage is that of the call
 * of the full run (aim_integrate_density_basins_bie with the energies where that call has them, the natural-flow integrator
 * where it does not, and the rays without the energies for C2H2 in cc-pVDZ alone, whose natural flow does not converge: a known
 * defect of the integrator, named in the row of the evaluation), and the response stage does not integrate the basins at all.
 * CTest registers the pieces as c_corpus_c<class>_<molecule>[_bie|_resp][_ccpvdz] (and _hosted) with the label corpus_split
 * (CMakeLists.txt), so that they run side by side; --verify-registered CLASS:MOLECULE[:STAGE[,STAGE][:BASIS]]... (the
 * c_corpus_pieces_registered test) checks that what CTest runs is every stage of every piece in every basis.
 * Exit status: 0 the checks passed, 1 one failed, 2 the arguments are not valid, 77 a piece chosen for the legacy stage alone
 * found the legacy literature comparisons not built. A run with a selector names what failed on stderr (corpus_fail) and prints
 * one row for each evaluation on stdout; the run without one prints on stdout what it always did. Every run says where it is on stderr
 * and in the file AIM_TEST_PROGRESS_FILE (corpus_progress). */
#define CORPUS_CLASSES 5
#define CORPUS_SEL_MAX 32
#define CORPUS_NAME_MAX 16
#define CORPUS_MAX_PIECES 64
#define CCPVDZ "cc-pvdz"

#define STAGE_BIE 1u
#define STAGE_RESPONSE 2u
#define STAGE_LEGACY 4u
#define STAGE_ALL (STAGE_BIE | STAGE_RESPONSE | STAGE_LEGACY)

/* The closure identities, as every evaluation that takes the quantity asserts them (CONVENTIONS.md, Section 9, item 18 (f)). The population and
 * the energy are bounded by what the integrators are asked of each basin, as many times as there are basins: the embedded estimates of the
 * basins add, and the measured closures of the run recorded there are a hundredth of them (populations) and a third (energies) or less. */
#define TOL_N_BASIN 1e-4           /* |sum_A N_A - N_elec| < n_basins x this, electrons: the tolerance on the population of one basin */
#define TOL_BIE_BASIN 5e-3         /* |sum_A E_BIE,A - E_SCF| < n_basins x this, hartree: the tolerance on the energy of one basin */
#define TOL_ALPHA_CLOSURE 1e-3     /* sum over the nine components of |sum_A alpha_A - alpha_mol|, atomic units */
#define TOL_SHIFT_BASIN 2e-3       /* the largest change of a basin polarizability when the ion is moved by (+7, -5, +10) bohr, atomic units */
#define TOL_ZF_COS 5e-2            /* the root mean square of the cosine of the Zero-ODE flux against the zero-flux surface of a diatomic */
/* The groups of Class 3 (propane CH2 against the two CH2 of n-butane). */
#define TOL_CH2_N_SPREAD 5e-2      /* electrons */
#define TOL_CH2_G_SPREAD 5e-2      /* hartree */
#define TOL_CH2_E_SPREAD 1e-1      /* hartree: the basin interaction energy of the group */
#define TOL_CH2_ALPHA_SPREAD 1.5   /* atomic units */
/* The SCF energy of an entry in a standard basis against PySCF (CONVENTIONS.md, Section 9, item 18), hartree. */
#define TOL_ENERGY_REF 1e-7
#define TOL_ALPHA_REF 5e-4       /* atomic units: the finite-field reference has four decimals and a finite-difference error of 1e-5 */

static const char *const k_stage_name[3] = {"bie", "response", "legacy"};

/* PySCF 2.15.1 RHF (conv_tol 1e-13, internally stable), cc-pVDZ, at the geometries of the corpus; the SCF energy of aim's explicit
 * contracted shells is expected to agree with it as the compact basis does (1e-9 hartree and better). */
static const struct { const char *slug; double e_ha; double alpha_iso; double alpha_zz; } k_ccpvdz_ref[] = {
    {"F2",   -198.685048290064, NAN, NAN},
    {"C2H4",  -78.039977039585, NAN, NAN},
    {"C2H2",  -76.825738954542, NAN, NAN},
    {"HCN",   -92.883203148851, NAN, NAN},
    {"HNC",   -92.865982853024, NAN, NAN},
    {"HF",   -100.019465590850, 2.3651, 4.0033},
    {"OH-",   -75.330832901483, 5.1649, 9.0311},
    {"HCO+", -112.978219073987, 8.0752, 12.8799}
};
/* alpha_iso and alpha_zz above (atomic units): the finite-field polarizability of the same RHF, PySCF 2.15.1 (central differences of
 * the dipole in a field of 1e-3, four decimals): the analytic coupled-perturbed response of the SCF is expected to agree with it to
 * the 1e-4 of the last decimal and of the finite difference, TOL_ALPHA_REF */

typedef struct corpus_env {
    aim_ctx *ctx;
    aim_corpus_entry_result *res;
    aim_corpus_entry_result *res2;
    const char *basis;   /* the basis of the piece that runs: NULL is the compact built-in basis */
} corpus_env;

typedef struct corpus_piece {
    int          cls;      /* class 1 to 5 */
    const char  *members;  /* the molecules of the piece, comma separated: --molecule names any one of them */
    unsigned     stages;   /* the STAGE_* bits that it has */
    const char  *basis;    /* NULL: the compact built-in basis; else the name of a Gaussian basis of aim_wfn_from_geometry_basis_field */
    int          arg;      /* a parameter of the piece function */
    int        (*run)(corpus_env *env, const struct corpus_piece *piece, unsigned stages);
} corpus_piece;

static struct {
    int      chosen;                 /* --class, --molecule, --stage or --basis was given */
    int      list;                   /* --list: print the pieces that are selected and stop */
    int      n_class;
    int      class_on[CORPUS_CLASSES + 1];
    int      n_mol;
    char     mol[CORPUS_SEL_MAX][CORPUS_NAME_MAX];
    int      n_stage;
    unsigned stage_mask;
    int      n_basis;
    char     basis[CORPUS_SEL_MAX][CORPUS_NAME_MAX];
    int      n_verify;
    const char *verify[CORPUS_MAX_PIECES];
} g_sel;

static int g_ran_other; /* a piece other than the legacy one ran: its checks passed, so a legacy piece that is not built is no skip */
static time_t g_start_wall;
static clock_t g_start_cpu;
static const char *g_basis_tag = ""; /* " [cc-pvdz]" while a piece of a standard basis runs, for the messages */

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

/* the same for a check of 1.1.1, which names its class, molecule and basis in the message */
static int expect_piece(int cond, int cls, const char *piece, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s (Class %d, %s%s)\n", msg, cls, piece, g_basis_tag);
        return 0;
    }
    return 1;
}

/* the clause that failed, by class and molecule, with the values it compares (a run with a selector only: the run without one
 * fails as it always did) */
#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 3, 4)))
#endif
static void corpus_fail(int cls, const char *piece, const char *fmt, ...)
{
    if (!g_sel.chosen) return;
    va_list ap;
    fflush(stdout); /* the rows before the failure come first in a log that holds both streams */
    fprintf(stderr, "FAIL: Class %d, %s%s: ", cls, piece, g_basis_tag);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
}

/* Progress. A test that can run for minutes says where it is (CONVENTIONS.md, Section 9, item 15): every line is flushed to stderr and
 * appended to the file named by AIM_TEST_PROGRESS_FILE (CTest sets it to <build>/Testing/progress/<test>.log: CTest holds the output
 * of a test until the test ends, the file can be followed with tail -f). A line has the time since the program began and since the
 * last line, the piece that runs, and what began or ended: the piece, each evaluation (with its seconds and its basins), and the
 * stages that the library reports through aim_ctx_set_progress (the SCF, the critical points, the basins one by one, the Zero-ODE flux,
 * the response, the response at the shifted geometry, the curvature; aim_corpus_evaluate_entry_basis). */
static FILE *g_progress_file;
static struct timespec g_t_start;
static double g_t_last;
static char g_piece_label[112] = "corpus";

static void corpus_close_progress(void)
{
    if (g_progress_file) fclose(g_progress_file);
    g_progress_file = NULL;
}

static double corpus_now(void)
{
    struct timespec ts;
    if (timespec_get(&ts, TIME_UTC) == 0) return 0.0;
    return (double)(ts.tv_sec - g_t_start.tv_sec) + 1e-9 * (double)(ts.tv_nsec - g_t_start.tv_nsec);
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 1, 2)))
#endif
static void corpus_progress(const char *fmt, ...)
{
    char line[360];
    const double now = corpus_now();
    int n = snprintf(line, sizeof(line), "[%8.1f s +%7.1f s] %s: ", now, now - g_t_last, g_piece_label);
    if (n < 0) {
        n = 0;
        line[0] = '\0';
    }
    if ((size_t)n < sizeof(line)) {
        va_list ap;
        va_start(ap, fmt);
        (void)vsnprintf(line + n, sizeof(line) - (size_t)n, fmt, ap);
        va_end(ap);
    }
    g_t_last = now;
    fprintf(stderr, "%s\n", line);
    fflush(stderr);
    if (g_progress_file) {
        fprintf(g_progress_file, "%s\n", line);
        fflush(g_progress_file);
    }
}

/* the observer of the context: the stages of the library and the phases of the response are always shown, the integrators' own reports (the
 * rounds of the critical-point search, the atoms of the ray integration, the basins of the flow) once a second at most, or every ten
 * seconds when the step stands still */
static void corpus_progress_cb(const aim_progress_event *ev, void *user)
{
    static char last_phase[24];
    static int last_step = -1;
    static double last_time = -1e30;
    (void)user;
    const char *phase = ev->phase ? ev->phase : "?";
    if (strcmp(phase, "corpus") != 0 && strcmp(phase, "response") != 0) {
        const double now = corpus_now();
        const int changed = ev->step_done != last_step || strcmp(phase, last_phase) != 0;
        if (!(ev->fraction >= 1.0 || (changed && now - last_time >= 1.0) || now - last_time >= 10.0)) return;
        last_step = ev->step_done;
        last_time = now;
        snprintf(last_phase, sizeof(last_phase), "%s", phase);
    }
    corpus_progress("%s %d/%d (%3.0f%%) %s", phase, (int)ev->step_done, (int)ev->step_total, 100.0 * ev->fraction,
                    ev->detail ? ev->detail : "");
}

static int corpus_same_name(const char *a, const char *b)
{
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        ++a;
        ++b;
    }
    return *a == *b;
}

/* the molecules of a piece, one at a time: the i-th name of a comma list, 0 when there is none */
static int corpus_member(const char *members, int i, char *out, size_t n)
{
    const char *s = members;
    for (int k = 0; k < i; ++k) {
        s += strcspn(s, ",");
        if (*s == '\0') return 0;
        ++s;
    }
    const size_t len = strcspn(s, ",");
    if (len == 0 || len >= n) return 0;
    memcpy(out, s, len);
    out[len] = '\0';
    return 1;
}

/* does a comma separated list name this molecule? */
static int corpus_list_has(const char *list, const char *name)
{
    char item[CORPUS_NAME_MAX];
    for (int i = 0; corpus_member(list, i, item, sizeof(item)); ++i) {
        if (corpus_same_name(item, name)) return 1;
    }
    return 0;
}

/* one row for an evaluation, with a selector only: what the checks compare, and the time (wall, and CPU of all the workers) */
/* The route by which the basins of an evaluation are integrated, as the library takes it (compute_bie of the evaluation, and the non-nuclear
 * attractor that an entry expects, for which there is no natural flow): named in the row and in the progress line of the evaluation. */
static const char *corpus_basin_route(const aim_corpus_entry_spec *sp, int32_t compute_bie)
{
    if (compute_bie == 1) return "rays with the energies";
    if (compute_bie == 2 || sp->expected_nna > 0) return "rays without the energies";
    return "natural flow";
}

static void corpus_row(int cls, const char *slug, const char *route, int bie, int resp, const aim_corpus_entry_result *r, double wall_s,
                       double cpu_s)
{
    if (!g_sel.chosen) return;
    printf("Class %d %-8s%s E=%.9f cps(n,b,r,c)=(%d,%d,%d,%d) euler=%d nbasins=%d(nna %d) unconverged=%d |dN|=%.2e", cls, slug, g_basis_tag,
           r->scf_energy_ha, (int)r->cp_counts_nbrc[0], (int)r->cp_counts_nbrc[1], (int)r->cp_counts_nbrc[2], (int)r->cp_counts_nbrc[3],
           (int)r->cp_euler, (int)r->n_basins, (int)r->n_non_nuclear, (int)r->n_unconverged_basins, fabs(r->closure_residual_N));
    printf(" max|L|=%.2e Ha", r->max_abs_L_ha); /* the Lagrangian of a zero-flux basin vanishes: computed with every basin integration */
    if (bie) printf(" |dE_BIE|=%.3e Ha", fabs(r->closure_residual_bie_ha));
    printf(" eps_max=%.3e lap[%.3e,%.3e]", r->max_bcp_ellipticity, r->min_bcp_laplacian, r->max_bcp_laplacian);
    if (isfinite(r->zero_ode_rms_zf_cos)) printf(" zf_rms=%.2e zf_dN=%.2e", r->zero_ode_rms_zf_cos, r->zero_ode_closure_N);
    if (resp) {
        printf(" alpha_iso=%.5f alpha_closure=%.3e", r->alpha_iso_mol_au, r->alpha_closure_err);
        if (isfinite(r->max_origin_shift_basin_diff)) {
            printf(" shift_diff=%.3e alpha_zz=%.5f sum_basins_zz=%.5f", r->max_origin_shift_basin_diff, r->mol_alpha_zz_from_scf,
                   r->bie_internal_zz_curvature);
        }
    }
    printf(" basins=%s | %.0f s wall, %.0f s cpu\n", route, wall_s, cpu_s);
    fflush(stdout);
}

static int run_corpus_slug(
    aim_ctx *ctx, const char *basis, const char *slug, int32_t cls,
    int32_t compute_bie, int32_t compute_zero_ode, int32_t compute_electric,
    int32_t verify_origin_shift, int32_t compute_bie_curvature,
    aim_corpus_entry_result *res)
{
    aim_corpus_entry_spec sp;
    if (aim_corpus_find(slug, cls, &sp) != AIM_OK) {
        fprintf(stderr, "FAIL: missing corpus entry %s\n", slug);
        return 0;
    }
    const time_t t0 = time(NULL);
    const clock_t c0 = clock();
    const char *route = corpus_basin_route(&sp, compute_bie);
    corpus_progress("START evaluate %s (basins by %s, Zero-ODE %d, response %d, origin shift %d, curvature %d)", slug, route,
                    (int)compute_zero_ode, (int)compute_electric, (int)verify_origin_shift, (int)compute_bie_curvature);
    int32_t rc = basis
        ? aim_corpus_evaluate_entry_basis(ctx, sp.index, basis, compute_bie, compute_zero_ode, compute_electric,
                                          verify_origin_shift, compute_bie_curvature, res)
        : aim_corpus_evaluate_entry(ctx, sp.index, compute_bie, compute_zero_ode, compute_electric,
                                    verify_origin_shift, compute_bie_curvature, res);
    corpus_progress("END evaluate %s: rc=%d, %.0f s wall, %.0f s cpu, %d basins (%d non-nuclear, %d unconverged)", slug, (int)rc,
                    difftime(time(NULL), t0), (double)(clock() - c0) / (double)CLOCKS_PER_SEC, (int)res->n_basins, (int)res->n_non_nuclear,
                    (int)res->n_unconverged_basins);
    if (rc != AIM_OK) {
        fprintf(stderr, "FAIL: corpus evaluate %s%s returned rc=%d\n", slug, g_basis_tag, (int)rc);
        corpus_fail((int)cls, slug, "aim_corpus_evaluate_entry_basis returned rc=%d (bie %d, zero-ODE %d, response %d, origin shift %d, curvature %d)",
                    (int)rc, (int)compute_bie, (int)compute_zero_ode, (int)compute_electric, (int)verify_origin_shift,
                    (int)compute_bie_curvature);
        return 0;
    }
    corpus_row((int)cls, slug, route, compute_bie == 1, compute_electric != 0, res, difftime(time(NULL), t0),
               (double)(clock() - c0) / (double)CLOCKS_PER_SEC);
    return 1;
}

/* The response stage alone: the wavefunction of the entry and its electric response, then (verify_origin_shift) the response of
 * the wavefunction at the geometry shifted by (+7, -5, +10) and (compute_curvature) the molecular alpha_zz, as
 * aim_corpus_evaluate_entry takes them after its basin integration (src/aim_corpus.c); the fields of res that the checks of the
 * response read are filled as it fills them (n_basins and n_non_nuclear are those of the response, which finds the attractors
 * itself). Nothing here depends on the basin integrator. */
static int run_corpus_response(aim_ctx *ctx, const char *basis, const char *slug, int32_t cls, int32_t verify_origin_shift,
                               int32_t compute_curvature, aim_corpus_entry_result *res)
{
    aim_corpus_entry_spec sp;
    if (aim_corpus_find(slug, cls, &sp) != AIM_OK) {
        fprintf(stderr, "FAIL: missing corpus entry %s\n", slug);
        return 0;
    }
    const time_t t0 = time(NULL);
    const clock_t c0 = clock();
    memset(res, 0, sizeof(*res));
    res->index = sp.index;
    res->corpus_class = sp.corpus_class;
    res->n_atoms = sp.n_atoms;
    res->min_bcp_laplacian = NAN;
    res->max_bcp_laplacian = NAN;
    res->zero_ode_rms_zf_cos = NAN;
    res->zero_ode_N_elec = NAN;
    res->zero_ode_closure_N = NAN;
    res->sum_E_bie_ha = NAN;
    res->closure_residual_N = NAN; /* the basins are not integrated here: no clause of this stage reads these */
    res->closure_residual_bie_ha = NAN;
    res->alpha_iso_mol_au = NAN;
    res->alpha_closure_err = NAN;
    res->max_origin_shift_basin_diff = NAN;
    res->mol_alpha_zz_from_scf = NAN;
    res->bie_internal_zz_curvature = NAN;
    int32_t rc = AIM_OK;
    aim_electric_response_report rep;
    memset(&rep, 0, sizeof(rep));
    corpus_progress("START response %s (origin shift %d, curvature %d): SCF", slug, (int)verify_origin_shift, (int)compute_curvature);
    aim_wfn *wfn = basis ? aim_corpus_build_wfn_basis(ctx, sp.index, basis, NULL, NULL, &res->scf_energy_ha)
                         : aim_corpus_build_wfn(ctx, sp.index, NULL, NULL, &res->scf_energy_ha);
    if (!wfn) {
        corpus_progress("response %s: no wavefunction", slug);
        rc = AIM_ERR_CONVERGE;
    } else {
        corpus_progress("response %s: SCF done, E=%.9f Ha; electric response", slug, res->scf_energy_ha);
        rc = aim_eval_electric_response(ctx, wfn, 16, res->electric_basins, NULL, &rep);
        corpus_progress("response %s: electric response done rc=%d, %d basins, closure %.2e", slug, (int)rc, (int)rep.n_basins,
                        rep.closure_error_alpha);
        aim_wfn_destroy(wfn);
    }
    if (rc == AIM_OK) {
        res->n_basins = rep.n_basins;
        res->n_non_nuclear = rep.n_non_nuclear;
        res->alpha_iso_mol_au = rep.alpha_iso_mol_exact;
        res->alpha_closure_err = rep.closure_error_alpha;
        if (verify_origin_shift) {
            static const double shift[3] = {7.0, -5.0, 10.0};
            corpus_progress("response %s: origin shift, SCF at the shifted geometry", slug);
            aim_wfn *wsh = basis ? aim_corpus_build_wfn_basis(ctx, sp.index, basis, shift, NULL, NULL)
                                 : aim_corpus_build_wfn(ctx, sp.index, shift, NULL, NULL);
            if (!wsh) {
                rc = AIM_ERR_CONVERGE;
            } else {
                aim_electric_basin_result sbas[16];
                aim_electric_response_report srep;
                memset(sbas, 0, sizeof(sbas));
                memset(&srep, 0, sizeof(srep));
                corpus_progress("response %s: origin shift, electric response at the shifted geometry", slug);
                rc = aim_eval_electric_response(ctx, wsh, 16, sbas, NULL, &srep);
                corpus_progress("response %s: origin shift done rc=%d", slug, (int)rc);
                aim_wfn_destroy(wsh);
                if (rc == AIM_OK) {
                    double max_d = 0.0;
                    if (srep.n_basins != rep.n_basins) {
                        max_d = INFINITY;
                    } else {
                        for (int32_t b = 0; b < rep.n_basins; ++b) {
                            for (int k = 0; k < 9; ++k) {
                                const double d = fabs(sbas[b].alpha_total[k] - res->electric_basins[b].alpha_total[k]);
                                if (d > max_d) max_d = d;
                            }
                        }
                    }
                    res->max_origin_shift_basin_diff = max_d;
                }
            }
        }
        if (compute_curvature) res->mol_alpha_zz_from_scf = rep.alpha_mol_exact[8];
    }
    corpus_progress("END response %s: rc=%d, %.0f s wall, %.0f s cpu, %d basins", slug, (int)rc, difftime(time(NULL), t0),
                    (double)(clock() - c0) / (double)CLOCKS_PER_SEC, (int)res->n_basins);
    if (rc != AIM_OK) {
        fprintf(stderr, "FAIL: corpus evaluate %s%s returned rc=%d\n", slug, g_basis_tag, (int)rc);
        corpus_fail((int)cls, slug, "the wavefunction or its electric response returned rc=%d (origin shift %d, curvature %d)", (int)rc,
                    (int)verify_origin_shift, (int)compute_curvature);
        return 0;
    }
    if (g_sel.chosen) {
        printf("Class %d %-8s%s E=%.9f response only: nbasins=%d(nna %d) alpha_iso=%.5f alpha_closure=%.3e", (int)cls, slug, g_basis_tag,
               res->scf_energy_ha, (int)res->n_basins, (int)res->n_non_nuclear, res->alpha_iso_mol_au, res->alpha_closure_err);
        if (verify_origin_shift) printf(" shift_diff=%.3e", res->max_origin_shift_basin_diff);
        if (compute_curvature) printf(" alpha_zz=%.5f", res->mol_alpha_zz_from_scf);
        printf(" | %.0f s wall, %.0f s cpu\n", difftime(time(NULL), t0), (double)(clock() - c0) / (double)CLOCKS_PER_SEC);
        fflush(stdout);
    }
    return 1;
}

/* One evaluation of a piece, by stage. The flags are those of the call of the full run for the molecule: bie (the basin
 * integrator takes the energies), zero_ode, resp (the response is taken: not for HF in the compact basis), shift and curvature
 * (the ions). With both stages the call is that one. The bie stage alone is that call without the response (the critical points,
 * the basin integration and the Zero-ODE), the response stage alone is run_corpus_response. 1 when the evaluations asked for
 * succeeded or none was asked for. */
static int corpus_eval(corpus_env *e, const char *slug, int32_t cls, unsigned st, int bie, int zero_ode, int resp, int shift,
                       int curvature, aim_corpus_entry_result *res)
{
    const int do_bie = (st & STAGE_BIE) != 0;
    const int do_resp = (st & STAGE_RESPONSE) != 0 && resp;
    if (do_bie) return run_corpus_slug(e->ctx, e->basis, slug, cls, bie, zero_ode, do_resp, do_resp && shift, do_resp && curvature, res);
    if (do_resp) return run_corpus_response(e->ctx, e->basis, slug, cls, shift, curvature, res);
    return 1;
}

/* The basin integration of an evaluation, as one clause: no basin that did not converge, and the populations sum to the
 * electrons of the molecule within what each basin was asked for. */
static int corpus_basins_close(int cls, const char *piece, const aim_corpus_entry_result *r)
{
    const double tol = TOL_N_BASIN * (double)(r->n_basins > 0 ? r->n_basins : 1);
    if (!expect_piece(r->n_unconverged_basins == 0 && fabs(r->closure_residual_N) < tol, cls, piece,
                      "the basin integration converges and the populations sum to the electrons of the molecule")) {
        corpus_fail(cls, piece, "unconverged basins %d (none allowed), |sum N - N_elec| %.3e (< %.1e = %d x %.0e)", (int)r->n_unconverged_basins,
                    fabs(r->closure_residual_N), tol, (int)r->n_basins, TOL_N_BASIN);
        return 0;
    }
    return 1;
}

/* The basin interaction energies sum to the energy of the SCF. */
static int corpus_bie_closes(int cls, const char *piece, const aim_corpus_entry_result *r)
{
    const double tol = TOL_BIE_BASIN * (double)(r->n_basins > 0 ? r->n_basins : 1);
    if (!expect_piece(fabs(r->closure_residual_bie_ha) < tol, cls, piece, "the basin interaction energies sum to the energy of the SCF")) {
        corpus_fail(cls, piece, "|sum E_BIE - E_SCF| %.3e Ha (< %.1e = %d x %.0e)", fabs(r->closure_residual_bie_ha), tol, (int)r->n_basins,
                        TOL_BIE_BASIN);
        return 0;
    }
    return 1;
}

/* The polarizabilities of the basins (with their charge flux) sum to the molecular polarizability. */
static int corpus_response_closes(int cls, const char *piece, const aim_corpus_entry_result *r)
{
    const double tol = TOL_ALPHA_CLOSURE;
    if (!expect_piece(r->alpha_closure_err < tol, cls, piece, "the polarizabilities of the basins sum to the molecular polarizability")) {
        corpus_fail(cls, piece, "polarizability closure %.3e (< %.1e)", r->alpha_closure_err, tol);
        return 0;
    }
    return 1;
}

/* In cc-pVDZ the SCF energy is that of PySCF: the state of the entry is the stable closed shell. */
static int corpus_energy_ref(const corpus_env *e, int cls, const char *slug, double energy)
{
    if (!e->basis || !corpus_same_name(e->basis, CCPVDZ)) return 1;
    for (size_t k = 0; k < sizeof(k_ccpvdz_ref) / sizeof(k_ccpvdz_ref[0]); ++k) {
        if (strcmp(k_ccpvdz_ref[k].slug, slug) != 0) continue;
        if (!expect_piece(fabs(energy - k_ccpvdz_ref[k].e_ha) < TOL_ENERGY_REF, cls, slug,
                          "the SCF energy in cc-pVDZ agrees with the PySCF reference")) {
            corpus_fail(cls, slug, "E_SCF %.12f Ha, PySCF %.12f Ha, difference %.3e (< %.0e)", energy, k_ccpvdz_ref[k].e_ha,
                        energy - k_ccpvdz_ref[k].e_ha, TOL_ENERGY_REF);
            return 0;
        }
        return 1;
    }
    return 1;
}

/* In cc-pVDZ the polarizability of the SCF is the finite-field one of PySCF: alpha_iso, and alpha_zz where the evaluation takes it
 * (alpha_zz NaN: not taken). */
static int corpus_alpha_ref(const corpus_env *e, int cls, const char *slug, double alpha_iso, double alpha_zz)
{
    if (!e->basis || !corpus_same_name(e->basis, CCPVDZ)) return 1;
    for (size_t k = 0; k < sizeof(k_ccpvdz_ref) / sizeof(k_ccpvdz_ref[0]); ++k) {
        if (strcmp(k_ccpvdz_ref[k].slug, slug) != 0 || !isfinite(k_ccpvdz_ref[k].alpha_iso)) continue;
        const int zz_ok = !isfinite(alpha_zz) || fabs(alpha_zz - k_ccpvdz_ref[k].alpha_zz) < TOL_ALPHA_REF;
        if (!expect_piece(isfinite(alpha_iso) && fabs(alpha_iso - k_ccpvdz_ref[k].alpha_iso) < TOL_ALPHA_REF && zz_ok, cls, slug,
                          "the polarizability of the SCF in cc-pVDZ agrees with the finite-field one of PySCF")) {
            corpus_fail(cls, slug, "alpha_iso %.5f (PySCF %.4f), alpha_zz %.5f (PySCF %.4f), tolerance %.0e", alpha_iso,
                        k_ccpvdz_ref[k].alpha_iso, alpha_zz, k_ccpvdz_ref[k].alpha_zz, TOL_ALPHA_REF);
            return 0;
        }
        return 1;
    }
    return 1;
}

/* 1 when the electric response of a corpus entry is refused with AIM_ERR_PRECISION and a named null mode of the rotation
 * Hessian (the occupied and the virtual orbital with the largest weight in it, and a ratio to the largest eigenvalue
 * below the 1e-8 of the guard): the answer for the entries whose compact-basis RHF breaks the cylindrical symmetry. */
static int response_refused_with_null_mode(aim_ctx *ctx, const char *slug, int32_t cls)
{
    aim_corpus_entry_spec sp;
    aim_electric_basin_result basins[16];
    aim_electric_response_report rep;
    if (aim_corpus_find(slug, cls, &sp) != AIM_OK) return 0;
    corpus_progress("START response of %s (expected to be refused): SCF", slug);
    aim_wfn *w = aim_corpus_build_wfn(ctx, sp.index, NULL, NULL, NULL);
    memset(basins, 0, sizeof(basins));
    memset(&rep, 0, sizeof(rep));
    rep.null_mode_occupied = rep.null_mode_virtual = -1; /* a refusal that names no mode is not the refusal that is asserted */
    corpus_progress("response of %s: SCF done; electric response", slug);
    const int32_t rc = w ? aim_eval_electric_response(ctx, w, 16, basins, NULL, &rep) : AIM_ERR_ARG;
    aim_wfn_destroy(w);
    corpus_progress("END response of %s: rc=%d", slug, (int)rc);
    if (g_sel.chosen) {
        printf("Class %d %-8s response refused: rc=%d null mode (occupied %d, virtual %d) eigenvalue %.3e Ha, ratio %.3e\n",
               (int)cls, slug, (int)rc, (int)rep.null_mode_occupied, (int)rep.null_mode_virtual, rep.null_mode_eigenvalue_ha,
               rep.null_mode_ratio);
        fflush(stdout);
    }
    return rc == AIM_ERR_PRECISION && rep.null_mode_occupied >= 0 && rep.null_mode_virtual >= 0 && rep.null_mode_ratio < 1e-8;
}

/* N, G and alpha_iso (and E_BIE when it was taken) of a group of atoms of an entry: the sums of aim_corpus_eval_ch2_transferability
 * (src/aim_corpus.c, aim_corpus_sum_subset), over the rows of the atoms of the group. What the stage that ran did not take is NaN. */
static void corpus_group(const aim_corpus_entry_result *r, int n, const int32_t *ids, int have_basins, int have_bie, int have_resp,
                         double *N, double *G, double *E_bie, double *alpha_iso)
{
    double sN = 0.0, sG = 0.0, sE = 0.0, sA = 0.0;
    for (int q = 0; q < n; ++q) {
        const int32_t aid = ids[q];
        if (aid >= 0 && aid < r->n_basins) {
            sN += r->basins[aid].N;
            sG += r->basins[aid].G;
            if (have_bie) sE += r->basins[aid].E_BIE;
            if (have_resp) sA += r->electric_basins[aid].alpha_iso;
        }
    }
    *N = have_basins ? sN : NAN;
    *G = have_basins ? sG : NAN;
    *E_bie = (have_basins && have_bie) ? sE : NAN;
    *alpha_iso = have_resp ? sA : NAN;
}

/* ------------------------------------------------------------------------------------------------------------------ */
/* Class 1: Closed-shell diatomics & hydrides (including 3rd-row HCl). The electric response of HF is refused in the compact
 * built-in basis, as that of OH- and HCO+ below, and for the same reason, which is the basis and not the SCF: the p shell
 * of F (exponents 11.05 and 2.50) is too tight to bind the 1pi orbitals. At the corpus bond length (1.730 bohr) the
 * cylindrical 1sigma^2 2sigma^2 3sigma^2 1pi^4 determinant has its 1pi at +0.586 Ha and lies 0.7935 Ha above the RHF
 * solution, sigma^8 pi^2 (E = -94.817724 against -94.024203 Ha; one pi component doubly occupied, the other empty at
 * +0.845 Ha); an occupation-fixed RHF reproduces both energies, and PySCF on the same integrals finds the same two
 * states at 1.733 bohr (-94.815249 and -94.020390 Ha, aim's SCF to 4e-14). The rotations of the broken-symmetry
 * solution about the axis are an exact null mode of the orbital Hessian (occupied 3, virtual 0; -5.3e-10 Ha, 1.9e-12 of
 * the largest eigenvalue), so aim_eval_electric_response refuses. The BIE and the Zero-ODE of HF do not use the
 * response and are checked. In cc-pVDZ the closed-shell state of HF is the stable lowest one (E = -100.019465590850 Ha,
 * PySCF), and its response is taken like that of the others. */
static int piece_class1(corpus_env *e, const corpus_piece *p, unsigned st)
{
    const char *slug = p->members;
    aim_corpus_entry_result *res = e->res;
    const int response_refused = e->basis == NULL && strcmp(slug, "HF") == 0;
    const int do_bie = (st & STAGE_BIE) != 0;
    const int do_resp = (st & STAGE_RESPONSE) != 0 && !response_refused;
    if (do_bie || do_resp) {
        if (!corpus_eval(e, slug, AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, st, 1, 1, !response_refused, 0, 0, res)) return 0;
        if (!corpus_energy_ref(e, 1, slug, res->scf_energy_ha)) return 0;
        if (do_bie && (!corpus_basins_close(1, slug, res) || !corpus_bie_closes(1, slug, res))) return 0;
        if (do_resp && !corpus_response_closes(1, slug, res)) return 0;
    }
    if (do_resp && !corpus_alpha_ref(e, 1, slug, res->alpha_iso_mol_au, NAN)) return 0;
    if (response_refused && (st & STAGE_RESPONSE) &&
        !expect(response_refused_with_null_mode(e->ctx, slug, AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES),
                "HF in the compact basis: the response is refused with a named null mode")) {
        corpus_fail(1, slug, "the response was not refused with AIM_ERR_PRECISION and a named null mode (ratio below 1e-8)");
        return 0;
    }
    if (do_bie && res->n_atoms == 2 && !expect(isfinite(res->zero_ode_rms_zf_cos) && res->zero_ode_rms_zf_cos < TOL_ZF_COS,
                                              "Class 1 diatomic Zero-ODE rms zero-flux cosine")) {
        corpus_fail(1, slug, "Zero-ODE rms zero-flux cosine %.3e (finite, < %.0e)", res->zero_ode_rms_zf_cos, TOL_ZF_COS);
        return 0;
    }
    if (do_bie && strcmp(slug, "H2") == 0 &&
        !expect(isfinite(res->min_bcp_laplacian) && res->min_bcp_laplacian < 0.0,
                "H2 shared covalent BCP has negative Laplacian")) {
        corpus_fail(1, slug, "Laplacian of the bond critical point %.3e (finite, negative)", res->min_bcp_laplacian);
        return 0;
    }
    return 1;
}

/* Class 2: Multiple bonds, 3rd-row CS2, and HCN/HNC isomerism.
 * Closure identities of the compact basis for the molecules that have no clause of their own there: C2H4 and C2H2 (the basin
 * integration without the energies and the response: arg 0), HCN and HNC (with the energies: arg 1), CH4 and C2H6 of Class 3
 * (arg 1). The members of a piece are evaluated one after the other. What the bond of C2H4 and C2H2 is, and which of HCN and HNC
 * is the more stable, is asserted in cc-pVDZ (piece_bond_physics, piece_isomers). */
static int piece_closures(corpus_env *e, const corpus_piece *p, unsigned st)
{
    char slug[CORPUS_NAME_MAX];
    for (int i = 0; corpus_member(p->members, i, slug, sizeof(slug)); ++i) {
        aim_corpus_entry_result *res = e->res;
        if (!corpus_eval(e, slug, p->cls, st, p->arg, 0, 1, 0, 0, res)) return 0;
        if (st & STAGE_BIE) {
            if (!corpus_basins_close(p->cls, slug, res)) return 0;
            if (p->arg && !corpus_bie_closes(p->cls, slug, res)) return 0;
        }
        if ((st & STAGE_RESPONSE) && !corpus_response_closes(p->cls, slug, res)) return 0;
    }
    return 1;
}

static int piece_cs2(corpus_env *e, const corpus_piece *p, unsigned st)
{
    const char *slug = p->members;
    aim_corpus_entry_result *res = e->res;
    const int do_bie = (st & STAGE_BIE) != 0;
    const int do_resp = (st & STAGE_RESPONSE) != 0;
    if (!corpus_eval(e, slug, AIM_CORPUS_CLASS_MULTIPLE_BONDS, st, 1, 0, 1, 0, 0, res)) return 0;
    if (do_bie && (!corpus_basins_close(2, slug, res) || !corpus_bie_closes(2, slug, res))) return 0;
    if (do_resp && !corpus_response_closes(2, slug, res)) return 0;
    return 1;
}

/* The physics of the bond, in cc-pVDZ (PySCF 2.15.1 RHF, the same geometries, internally stable; CONVENTIONS.md, Section 9,
 * item 18): the charge-shift bond of F2 (E = -198.685048290064 Ha; bond critical point rho = 0.26387, laplacian = +0.46442, so
 * the Laplacian is positive at a density that is a covalent bond's, 0.2 to 0.3 in every standard basis, where the compact basis
 * has 0.0575), the pi bond of C2H4 against the cylindrical bond of C2H2 (E = -78.039977039585 and -76.825738954542 Ha; the
 * ellipticity of the C=C bond critical point 0.4226, that of C#C 0 with its bond critical point at the midpoint, a Hessian of
 * (-0.5648, -0.5648, +0.1143); the compact basis has a density maximum there instead). The molecules have the nuclei and the bond
 * critical points that they have, n - b + r - c = 1, and the populations of the basins sum to the electrons. */
static int piece_bond_physics(corpus_env *e, const corpus_piece *p, unsigned st)
{
    (void)st;
    const char *slug = p->members;
    aim_corpus_entry_result *res = e->res;
    const int is_f2 = strcmp(slug, "F2") == 0;
    const int is_c2h4 = strcmp(slug, "C2H4") == 0;
    const int32_t want_n = is_f2 ? 2 : is_c2h4 ? 6 : 4;
    const int32_t want_b = is_f2 ? 1 : is_c2h4 ? 5 : 3;
    /* The basins are integrated by the natural flow, as in the compact basis, except for C2H2: in cc-pVDZ the flow of the library does
     * not converge for it (the error of its first basin stays at 5.7e-3, for a tolerance of 1e-4, from 300 patches to 992 of 2048:
     * a defect of the integrator, reproducer upload/repro/c2h2_ccpvdz_natural_flow.c, CONVENTIONS.md Section 9 item 18 (h)), and its
     * basins are integrated by rays without the energies (compute_bie 2) instead. The route is named in the row of the evaluation. */
    const int32_t basin_route = strcmp(slug, "C2H2") == 0 ? 2 : 0;
    if (!corpus_eval(e, slug, p->cls, STAGE_BIE, basin_route, 0, 0, 0, 0, res)) return 0;
    if (!corpus_energy_ref(e, p->cls, slug, res->scf_energy_ha)) return 0;
    if (!corpus_basins_close(p->cls, slug, res)) return 0;
    if (!expect_piece(res->cp_counts_nbrc[0] == want_n && res->cp_counts_nbrc[1] == want_b && res->cp_counts_nbrc[2] == 0 &&
                          res->cp_counts_nbrc[3] == 0 && res->cp_euler == 1,
                      p->cls, slug, "the critical points are the nuclei and the bond critical points of the molecule, n - b + r - c = 1")) {
        corpus_fail(p->cls, slug, "(n,b,r,c) = (%d,%d,%d,%d), expected (%d,%d,0,0); n - b + r - c = %d (1)", (int)res->cp_counts_nbrc[0],
                    (int)res->cp_counts_nbrc[1], (int)res->cp_counts_nbrc[2], (int)res->cp_counts_nbrc[3], (int)want_n, (int)want_b,
                    (int)res->cp_euler);
        return 0;
    }
    if (is_f2) {
        /* the density at the bond critical point, which the result of an entry does not carry: its critical points again */
        aim_corpus_entry_spec sp;
        double rho_b = NAN, lap_b = NAN;
        if (!expect(aim_corpus_find(slug, p->cls, &sp) == AIM_OK, "find the entry for its bond critical point")) return 0;
        aim_wfn *w = aim_corpus_build_wfn_basis(e->ctx, sp.index, e->basis, NULL, NULL, NULL);
        const int32_t max_cps = 512 + 32 * sp.n_atoms;
        aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
        aim_cp_search_report cp_rep;
        memset(&cp_rep, 0, sizeof(cp_rep));
        if (w && cps) {
            const int32_t rc = aim_search_critical_points(e->ctx, w, NULL, max_cps, cps, &cp_rep);
            if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
                for (int32_t j = 0; j < cp_rep.n_written; ++j) {
                    if (cps[j].type != AIM_CP_BOND) continue;
                    rho_b = cps[j].rho;
                    lap_b = cps[j].laplacian;
                }
            }
        }
        free(cps);
        aim_wfn_destroy(w);
        if (g_sel.chosen) {
            printf("Class %d F2 bond critical point%s: rho_b=%.5f laplacian=%+.5f (PySCF 0.26387, +0.46442)\n", p->cls, g_basis_tag, rho_b, lap_b);
            fflush(stdout);
        }
        if (!expect_piece(isfinite(rho_b) && rho_b > 0.15 && isfinite(lap_b) && lap_b > 0.0 && res->max_bcp_laplacian > 0.0, p->cls, slug,
                          "F2 charge-shift bond: a positive Laplacian at a bond critical point of covalent density")) {
            corpus_fail(p->cls, slug, "bond critical point rho_b %.5f (above 0.15), laplacian %.5f (positive), largest laplacian of the entry %.5f",
                        rho_b, lap_b, res->max_bcp_laplacian);
            return 0;
        }
        return 1;
    }
    if (!expect_piece(is_c2h4 ? res->max_bcp_ellipticity > 0.15 : res->max_bcp_ellipticity < 1e-3, p->cls, slug,
                      "C2H4 double bond exhibits pi ellipticity vs cylindrical C2H2")) {
        corpus_fail(p->cls, slug, "largest bond ellipticity %.3e (%s)", res->max_bcp_ellipticity,
                    is_c2h4 ? "above 0.15 for the pi bond (PySCF 0.4226)" : "below 1e-3 for the cylindrical bonds");
        return 0;
    }
    return 1;
}

/* HCN is more stable than HNC with a distinct nitrogen basin charge, in cc-pVDZ, where HCN lies lower by 17.2 mEh (PySCF: -92.883203148851 and
 * -92.865982853024 Ha; 19.5 mEh in 6-31G*, with every one of the four states stable), as in every basis of chemistry. In the compact built-in
 * basis HNC lies below HCN, by 45 mEh for the symmetric states and 235 mEh for the symmetry-broken minima (CONVENTIONS.md, Section 5,
 * Molecular Auto Mode and Section 9, item 17), and its closure identities alone are asserted (piece_closures). */
static int piece_isomers(corpus_env *e, const corpus_piece *p, unsigned st)
{
    (void)st;
    aim_corpus_entry_result *res = e->res, *res2 = e->res2;
    if (!corpus_eval(e, "HCN", AIM_CORPUS_CLASS_MULTIPLE_BONDS, STAGE_BIE, 0, 0, 0, 0, 0, res) ||
        !corpus_eval(e, "HNC", AIM_CORPUS_CLASS_MULTIPLE_BONDS, STAGE_BIE, 0, 0, 0, 0, 0, res2)) {
        return 0;
    }
    if (!corpus_energy_ref(e, p->cls, "HCN", res->scf_energy_ha) || !corpus_energy_ref(e, p->cls, "HNC", res2->scf_energy_ha)) return 0;
    if (!corpus_basins_close(p->cls, "HCN", res) || !corpus_basins_close(p->cls, "HNC", res2)) return 0;
    if (!expect_piece(res->cp_counts_nbrc[0] == 3 && res->cp_counts_nbrc[1] == 2 && res->cp_counts_nbrc[2] == 0 && res->cp_counts_nbrc[3] == 0 &&
                          res2->cp_counts_nbrc[0] == 3 && res2->cp_counts_nbrc[1] == 2 && res2->cp_counts_nbrc[2] == 0 &&
                          res2->cp_counts_nbrc[3] == 0,
                      p->cls, "HCN,HNC", "the critical points are the three nuclei and the two bond critical points of each isomer")) {
        corpus_fail(p->cls, "HCN,HNC", "(n,b,r,c) of HCN (%d,%d,%d,%d) and of HNC (%d,%d,%d,%d), expected (3,2,0,0)", (int)res->cp_counts_nbrc[0],
                    (int)res->cp_counts_nbrc[1], (int)res->cp_counts_nbrc[2], (int)res->cp_counts_nbrc[3], (int)res2->cp_counts_nbrc[0],
                    (int)res2->cp_counts_nbrc[1], (int)res2->cp_counts_nbrc[2], (int)res2->cp_counts_nbrc[3]);
        return 0;
    }
    if (g_sel.chosen) {
        printf("Class 2 HCN,HNC%s: nitrogen basin charge %.6f (HCN) and %.6f (HNC), E(HNC) - E(HCN) = %.6f Ha (PySCF 0.017220296)\n",
               g_basis_tag, res->basins[2].q, res2->basins[1].q, res2->scf_energy_ha - res->scf_energy_ha);
        fflush(stdout);
    }
    if (!expect_piece(res->scf_energy_ha < res2->scf_energy_ha && fabs(res->basins[2].q - res2->basins[1].q) > 0.05, p->cls, "HCN,HNC",
                      "HCN more stable than HNC with distinct nitrogen basin charge")) {
        corpus_fail(p->cls, "HCN,HNC", "E(HCN) %.9f and E(HNC) %.9f Ha (HCN lower); nitrogen charges %.5f (HCN) and %.5f (HNC), difference above 0.05",
                    res->scf_energy_ha, res2->scf_energy_ha, res->basins[2].q, res2->basins[1].q);
        return 0;
    }
    return 1;
}

/* Class 3: Homologous CH2 transferability (CH4 -> C2H6 -> C3H8 -> n-C4H10 vs C6H6).
 * The full run used to call aim_corpus_eval_ch2_transferability, which evaluates the five molecules and takes the groups but
 * reports none of their closures; the evaluations are made one by one now (propane and butane together, for the clause that
 * compares them), so that the closures of the basin integration, of the energies and of the response are asserted for each,
 * and the E_BIE of the groups is compared. The routine stays in the library (`aim corpus --ch2`). */
static int piece_ch2_groups(corpus_env *e, const corpus_piece *p, unsigned st)
{
    (void)p;
    const int do_bie = (st & STAGE_BIE) != 0;
    const int do_resp = (st & STAGE_RESPONSE) != 0;
    aim_corpus_entry_result *r3 = e->res, *r4 = e->res2;
    if (!corpus_eval(e, "C3H8", AIM_CORPUS_CLASS_CH2_TRANSFER, st, 1, 0, 1, 0, 0, r3)) return 0;
    if (do_bie && (!corpus_basins_close(3, "C3H8", r3) || !corpus_bie_closes(3, "C3H8", r3))) return 0;
    if (do_resp && !corpus_response_closes(3, "C3H8", r3)) return 0;
    if (!corpus_eval(e, "n-C4H10", AIM_CORPUS_CLASS_CH2_TRANSFER, st, 1, 0, 1, 0, 0, r4)) return 0;
    if (do_bie && (!corpus_basins_close(3, "n-C4H10", r4) || !corpus_bie_closes(3, "n-C4H10", r4))) return 0;
    if (do_resp && !corpus_response_closes(3, "n-C4H10", r4)) return 0;
    /* the groups: the interior CH2 of propane is the carbon 1 and the hydrogens 6 and 7, the twin interior CH2 of n-butane are
     * {1, 7, 8} and {2, 9, 10} (the alkane builder of src/aim_corpus.c lists the carbons, then the hydrogens of each carbon in turn) */
    static const int32_t ch2_c3[3] = {1, 6, 7};
    static const int32_t ch2_c4a[3] = {1, 7, 8};
    static const int32_t ch2_c4b[3] = {2, 9, 10};
    double n3, g3, e3, a3, n4a, g4a, e4a, a4a, n4b, g4b, e4b, a4b;
    corpus_group(r3, 3, ch2_c3, do_bie, do_bie, do_resp, &n3, &g3, &e3, &a3);
    corpus_group(r4, 3, ch2_c4a, do_bie, do_bie, do_resp, &n4a, &g4a, &e4a, &a4a);
    corpus_group(r4, 3, ch2_c4b, do_bie, do_bie, do_resp, &n4b, &g4b, &e4b, &a4b);
    const double n4 = 0.5 * (n4a + n4b), g4 = 0.5 * (g4a + g4b), e4 = 0.5 * (e4a + e4b), a4 = 0.5 * (a4a + a4b);
    if (g_sel.chosen) {
        printf("Class 3 CH2 groups: propane N=%.6f G=%.6f E_BIE=%.6f alpha_iso=%.5f; n-butane (mean of the two) N=%.6f G=%.6f E_BIE=%.6f alpha_iso=%.5f\n",
               n3, g3, e3, a3, n4, g4, e4, a4);
        printf("Class 3 CH2 groups: spreads dN=%.3e dG=%.3e dE_BIE=%.3e dalpha_iso=%.3e; the two groups of butane differ by dN=%.3e dG=%.3e dE_BIE=%.3e dalpha_iso=%.3e\n",
               fabs(n4 - n3), fabs(g4 - g3), fabs(e4 - e3), fabs(a4 - a3), n4a - n4b, g4a - g4b, e4a - e4b, a4a - a4b);
        fflush(stdout);
    }
    /* N and G of the groups come from the basin integration (the bie stage), alpha_iso from the response */
    if (!expect((!do_bie || (isfinite(n3) && isfinite(n4) && fabs(n3 - 8.0) < 0.25 && fabs(n4 - 8.0) < 0.25 &&
                             fabs(n4 - n3) < TOL_CH2_N_SPREAD && fabs(g4 - g3) < TOL_CH2_G_SPREAD)) &&
                    (!do_resp || fabs(a4 - a3) < TOL_CH2_ALPHA_SPREAD),
                "CH2 N, G, and alpha_iso transfer tightly between propane and butane vs benzene CH")) {
        corpus_fail(3, "C3H8,n-C4H10", "CH2 population %.5f (propane) and %.5f (butane), each within 0.25 of 8, spread %.3e (< %.1e); "
                    "G spread %.3e Ha (< %.1e); alpha_iso spread %.3e (< %.1e)",
                    n3, n4, fabs(n4 - n3), TOL_CH2_N_SPREAD, fabs(g4 - g3), TOL_CH2_G_SPREAD, fabs(a4 - a3), TOL_CH2_ALPHA_SPREAD);
        return 0;
    }
    if (do_bie && !expect(isfinite(e3) && isfinite(e4) && fabs(e4 - e3) < TOL_CH2_E_SPREAD,
                          "CH2 basin interaction energy transfers between propane and butane")) {
        corpus_fail(3, "C3H8,n-C4H10", "E_BIE of the CH2 group %.6f Ha (propane) and %.6f Ha (butane), spread %.3e (< %.1e)", e3, e4,
                    fabs(e4 - e3), TOL_CH2_E_SPREAD);
        return 0;
    }
    return 1;
}

static int piece_benzene(corpus_env *e, const corpus_piece *p, unsigned st)
{
    (void)p;
    const int do_bie = (st & STAGE_BIE) != 0;
    const int do_resp = (st & STAGE_RESPONSE) != 0;
    aim_corpus_entry_result *res = e->res;
    if (!corpus_eval(e, "C6H6", AIM_CORPUS_CLASS_CH2_TRANSFER, st, 1, 0, 1, 0, 0, res)) return 0;
    if (do_bie && (!corpus_basins_close(3, "C6H6", res) || !corpus_bie_closes(3, "C6H6", res))) return 0;
    if (do_resp && !corpus_response_closes(3, "C6H6", res)) return 0;
    static const int32_t bz_ch[2] = {0, 6}; /* the carbon 0 and its hydrogen 6 */
    double n, g, ebie, a;
    corpus_group(res, 2, bz_ch, do_bie, do_bie, do_resp, &n, &g, &ebie, &a);
    if (g_sel.chosen) {
        printf("Class 3 C6H6 CH unit: N=%.6f G=%.6f E_BIE=%.6f alpha_iso=%.5f\n", n, g, ebie, a);
        fflush(stdout);
    }
    if (!do_bie) return 1; /* the population of the CH unit comes from the basin integration */
    if (!expect(isfinite(n) && n > 6.5, "CH2 N, G, and alpha_iso transfer tightly between propane and butane vs benzene CH")) {
        corpus_fail(3, "C6H6", "population of the CH unit %.5f (finite, above 6.5)", n);
        return 0;
    }
    return 1;
}

/* Class 4: Unforced 3-basin NNA Punctured-Maxwell BIE (Li2) & ionic/charge-shift Laplacian (LiF, NaCl). Na2 is a closure case: its
 * midpoint non-nuclear attractor is a feature of the compact basis (a bond critical point in 6-31G*, cc-pVDZ and STO-3G, PySCF:
 * Hessian (-0.0021, -0.0021, +0.0019) at the midpoint in 6-31G*, against (-0.0035, -0.0015, -0.0015) in the compact basis), so its
 * attractors are reported and not asserted; that of Li2 is in 6-31G*, cc-pVDZ, cc-pVTZ and STO-3G alike (rho = 0.013, Hessian
 * (-0.0036, -0.0035, -0.0035) in 6-31G*). */
static int piece_nna(corpus_env *e, const corpus_piece *p, unsigned st)
{
    const char *slug = p->members;
    aim_corpus_entry_result *res = e->res;
    const int nna_claim = strcmp(slug, "Li2") == 0;
    const int do_bie = (st & STAGE_BIE) != 0;
    const int do_resp = (st & STAGE_RESPONSE) != 0;
    if (!corpus_eval(e, slug, AIM_CORPUS_CLASS_NNA_IONIC, st, 1, 0, 1, 0, 0, res)) return 0;
    /* The row of a non-nuclear attractor is marked atom_index -1, by the regional route of the basin integration and, since 1.1.1, by
     * the route by attractor that the compact Li2 takes (its search box is crossed by the density: AIM_CPS_DENSITY_AT_BOX, 0x40, which
     * keeps the regional route out); that route numbered it as its attractor before. */
    double nna_N = 0.0;
    int found_nna = 0;
    for (int32_t b = 0; b < res->n_basins; ++b) {
        if (res->basins[b].atom_index == -1) {
            nna_N += res->basins[b].N;
            ++found_nna;
        }
    }
    if (g_sel.chosen && do_bie) {
        printf("Class 4 %-8s non-nuclear attractors: %d, population %.6f in %d basin(s)\n", slug, (int)res->n_non_nuclear, nna_N, found_nna);
        fflush(stdout);
    }
    if (do_bie && nna_claim &&
        !expect(res->n_non_nuclear >= 1 && res->n_basins == 3 && found_nna >= 1 && nna_N > 0.3,
                "NNA alkali dimer yields 3 basins, the row of the non-nuclear attractor (atom_index -1) with a population above 0.3")) {
        corpus_fail(4, slug, "non-nuclear attractors %d, basins %d (3 for Li2), rows marked -1: %d, their population %.5f (above 0.3 for Li2)",
                    (int)res->n_non_nuclear, (int)res->n_basins, found_nna, nna_N);
        return 0;
    }
    if (do_bie && !corpus_bie_closes(4, slug, res)) return 0;
    if (do_resp && !corpus_response_closes(4, slug, res)) return 0;
    if (do_bie && !corpus_basins_close(4, slug, res)) return 0;
    return 1;
}

static int piece_ionic(corpus_env *e, const corpus_piece *p, unsigned st)
{
    const char *slug = p->members;
    aim_corpus_entry_result *res = e->res;
    const int do_bie = (st & STAGE_BIE) != 0;
    const int do_resp = (st & STAGE_RESPONSE) != 0;
    /* F2 takes its charge-shift clause in cc-pVDZ (piece_bond_physics): its compact density has no bond to speak of */
    const int laplacian_claim = strcmp(slug, "F2") != 0;
    if (!corpus_eval(e, slug, AIM_CORPUS_CLASS_NNA_IONIC, st, 1, 0, 1, 0, 0, res)) return 0;
    if (do_bie) {
        if (laplacian_claim &&
            !expect(isfinite(res->max_bcp_laplacian) && res->max_bcp_laplacian > 0.0,
                    "ionic and charge-shift bonds show a positive Laplacian at a bond critical point")) {
            corpus_fail(4, slug, "largest Laplacian of a bond critical point %.3e (finite, positive)", res->max_bcp_laplacian);
            return 0;
        }
        if (!corpus_bie_closes(4, slug, res) || !corpus_basins_close(4, slug, res)) return 0;
    }
    if (do_resp && !corpus_response_closes(4, slug, res)) return 0;
    return 1;
}

/* Class 5: Charged ions (NH4+, H3O+, CN-) origin invariance, field curvature, & legacy wall; OH- and HCO+ are the expected
 * refusals below in the compact basis, and ions like the others in cc-pVDZ (E = -75.330832901483 and -112.978219073987 Ha,
 * PySCF). CN- takes the full-group state by name in the compact basis. */
static int piece_ion(corpus_env *e, const corpus_piece *p, unsigned st)
{
    const char *slug = p->members;
    aim_corpus_entry_result *res = e->res;
    const int do_bie = (st & STAGE_BIE) != 0;
    const int do_resp = (st & STAGE_RESPONSE) != 0;
    if (!corpus_eval(e, slug, AIM_CORPUS_CLASS_CHARGED_IONS, st, 1, 0, 1, 1, 1, res)) return 0;
    if (!corpus_energy_ref(e, 5, slug, res->scf_energy_ha)) return 0;
    if (do_bie && (!corpus_basins_close(5, slug, res) || !corpus_bie_closes(5, slug, res))) return 0;
    if (!do_resp) return 1;
    if (!corpus_alpha_ref(e, 5, slug, res->alpha_iso_mol_au, res->mol_alpha_zz_from_scf)) return 0;
    double sum_zz = 0.0;
    for (int32_t b = 0; b < res->n_basins; ++b) sum_zz += res->electric_basins[b].alpha_total[8];
    /* the library's sum of the basin alpha_zz, which is taken with the basin integration of the energies and is the sum just made */
    const double curvature = do_bie ? res->bie_internal_zz_curvature : sum_zz;
    if (!corpus_response_closes(5, slug, res)) return 0;
    if (!expect(res->max_origin_shift_basin_diff < TOL_SHIFT_BASIN &&
                res->mol_alpha_zz_from_scf > 0.0 &&
                curvature > 0.0 &&
                fabs(res->mol_alpha_zz_from_scf - sum_zz) / fmax(1.0, fabs(res->mol_alpha_zz_from_scf)) < 0.05,
                "charged ion (+7,-5,+10) per-basin alpha_total origin invariance & SCF/BIE curvature sign")) {
        corpus_fail(5, slug, "largest per-basin shift difference %.3e (< %.0e), alpha_zz of the SCF %.5f (positive), sum of the basin alpha_zz "
                    "%.5f (positive, within 5%% of the SCF's), library curvature %.5f (positive)",
                    res->max_origin_shift_basin_diff, TOL_SHIFT_BASIN, res->mol_alpha_zz_from_scf, sum_zz, curvature);
        return 0;
    }
    return 1;
}

/* The two ions of the class whose response is refused in the compact built-in basis. OH-: the basis cannot bind the
 * extra electron in the pi shell (the cylindrical 1sigma^2 2sigma^2 3sigma^2 1pi^4 determinant lies 1.09 Ha above, pi at
 * +1.17 Ha). Effectively the anion ejects an electron, leaving the hydroxyl X 2Pi core with its degenerate, partly
 * filled 1pi shell, which a closed-shell determinant cannot represent; RHF therefore pairs the electrons as
 * sigma^8 pi^2, breaking the cylindrical symmetry (one pi component doubly occupied, the displaced pair in a 4sigma
 * continuum-like orbital at +0.56 Ha). The rotations of that solution about the axis form an exact null mode of the
 * response Hessian, so the response is refused. A diffuse basis binds the electron in pi and restores the
 * closed-shell 1Sigma+ state. HCO+ is the same case in this basis: its two pi orbitals have different energies
 * (-0.132 and -0.043 Ha) and the density differs by 3.6e-2 between the x and y directions, so the mode is null as well
 * (5.8e-8 Ha, 2.6e-10 of the largest eigenvalue, left over from the convergence of the density). In cc-pVDZ both are
 * stable closed shells (piece_ion). */
static int piece_refused(corpus_env *e, const corpus_piece *p, unsigned st)
{
    (void)st;
    const char *slug = p->members;
    aim_corpus_entry_spec rsp;
    if (!expect(aim_corpus_find(slug, AIM_CORPUS_CLASS_CHARGED_IONS, &rsp) == AIM_OK, "find the refused ion")) return 0;
    corpus_progress("START response of %s (expected to be refused): SCF", slug);
    aim_wfn *w_ref = aim_corpus_build_wfn(e->ctx, rsp.index, NULL, NULL, NULL);
    aim_electric_basin_result ref_basins[16];
    aim_electric_response_report ref_rep;
    memset(ref_basins, 0, sizeof(ref_basins));
    memset(&ref_rep, 0, sizeof(ref_rep));
    ref_rep.null_mode_occupied = ref_rep.null_mode_virtual = -1; /* a refusal that names no mode is not the refusal that is asserted */
    corpus_progress("response of %s: SCF done; electric response", slug);
    const int32_t ref_rc = w_ref ? aim_eval_electric_response(e->ctx, w_ref, 16, ref_basins, NULL, &ref_rep) : AIM_ERR_ARG;
    corpus_progress("END response of %s: rc=%d", slug, (int)ref_rc);
    if (g_sel.chosen) {
        printf("Class 5 %-8s response refused: rc=%d null mode (occupied %d, virtual %d) eigenvalue %.3e Ha, ratio %.3e\n", slug, (int)ref_rc,
               (int)ref_rep.null_mode_occupied, (int)ref_rep.null_mode_virtual, ref_rep.null_mode_eigenvalue_ha, ref_rep.null_mode_ratio);
        fflush(stdout);
    }
    if (!expect(ref_rc == AIM_ERR_PRECISION && ref_rep.null_mode_occupied >= 0 && ref_rep.null_mode_virtual >= 0 &&
                ref_rep.null_mode_ratio < 1e-8,
                "OH- and HCO+ in the compact basis: the response is refused with a named null mode")) {
        corpus_fail(5, slug, "response rc=%d (AIM_ERR_PRECISION=%d), null mode occupied %d virtual %d, ratio %.3e (below 1e-8)",
                    (int)ref_rc, (int)AIM_ERR_PRECISION, (int)ref_rep.null_mode_occupied, (int)ref_rep.null_mode_virtual,
                    ref_rep.null_mode_ratio);
        aim_wfn_destroy(w_ref);
        return 0;
    }
    aim_wfn_destroy(w_ref);
    return 1;
}

static int piece_legacy(corpus_env *e, const corpus_piece *p, unsigned st)
{
    (void)p;
    (void)st;
#ifdef AIM_ENABLE_LEGACY_LITERATURE
    aim_corpus_entry_spec cn_sp;
    if (!expect(aim_corpus_find("CN-", AIM_CORPUS_CLASS_CHARGED_IONS, &cn_sp) == AIM_OK, "find CN-")) return 0;
    aim_wfn *w_cn = aim_corpus_build_wfn(e->ctx, cn_sp.index, NULL, NULL, NULL);
    aim_electric_basin_result bas_cn[8];
    aim_electric_response_report rep_cn;
    memset(bas_cn, 0, sizeof(bas_cn));
    memset(&rep_cn, 0, sizeof(rep_cn));
    if (!expect(w_cn != NULL &&
                aim_eval_electric_response(e->ctx, w_cn, 8, bas_cn, NULL, &rep_cn) == AIM_OK &&
                rep_cn.n_basins >= 2,
                "evaluate CN- polarizability for legacy comparator")) {
        corpus_fail(5, "CN-", "the electric response of CN- for the legacy comparator did not return (wavefunction %s)", w_cn ? "built" : "not built");
        aim_wfn_destroy(w_cn);
        return 0;
    }
    const double orig0[3] = {0.0, 0.0, 0.0};
    const double orig1[3] = {0.0, 0.0, 10.0};
    aim_legacy_keith_polarizability_reconcile k0[8], k1[8];
    if (!expect(aim_legacy_reconcile_keith_polarizability(0, rep_cn.n_basins, bas_cn, orig0, k0) == AIM_ERR_LEGACY_WALLED &&
                aim_legacy_reconcile_keith_polarizability(1, rep_cn.n_basins, bas_cn, orig0, k0) == AIM_OK &&
                aim_legacy_reconcile_keith_polarizability(1, rep_cn.n_basins, bas_cn, orig1, k1) == AIM_OK,
                "legacy Keith polarizability requires opt-in and succeeds when opted in")) {
        corpus_fail(5, "CN-", "the legacy reconciliation did not refuse without the opt-in or did not return with it");
        aim_wfn_destroy(w_cn);
        return 0;
    }
    double max_leg_shift = 0.0, max_aim_shift = 0.0;
    for (int32_t b = 0; b < rep_cn.n_basins; ++b) {
        for (int c = 0; c < 9; ++c) {
            double dl = fabs(k1[b].alpha_total_legacy[c] - k0[b].alpha_total_legacy[c]);
            double da = fabs(k1[b].alpha_total_aim[c] - k0[b].alpha_total_aim[c]);
            if (dl > max_leg_shift) max_leg_shift = dl;
            if (da > max_aim_shift) max_aim_shift = da;
        }
    }
    if (g_sel.chosen) {
        printf("Class 5 CN- legacy: the legacy per-basin alpha shifts by %.3e with the origin, the canonical one by %.3e\n", max_leg_shift,
               max_aim_shift);
        fflush(stdout);
    }
    if (!expect(max_leg_shift > 0.1 && max_aim_shift < 1e-10,
                "legacy per-basin alpha_ct shifts with origin while canonical alpha_total_aim is invariant")) {
        corpus_fail(5, "CN-", "origin shift of 10 bohr: legacy form %.3e (above 0.1), canonical form %.3e (below 1e-10)", max_leg_shift,
                    max_aim_shift);
        aim_wfn_destroy(w_cn);
        return 0;
    }
    aim_wfn_destroy(w_cn);
    (void)e;
    (void)g_ran_other; /* only the build without the comparison reads it */
    return 1;
#else
    /* The core corpus is complete without this separately gated literature comparison. */
    (void)e;
    printf("INFO: optional legacy Keith-polarizability comparator not run; "
           "enable AIM_ENABLE_LEGACY_LITERATURE to include it.\n");
    /* a piece chosen for the comparison alone has run nothing: it is Skipped, not Passed */
    if (g_sel.chosen && !g_ran_other) {
        aim_test_skip("the legacy Keith-polarizability comparator of CN- was not run: AIM_ENABLE_LEGACY_LITERATURE is OFF "
                      "(configure with -DAIM_ENABLE_LEGACY_LITERATURE=ON)");
    }
    return 1;
#endif
}

/* ------------------------------------------------------------------------------------------------------------------ */
/* The pieces, in the order of the full run. */
static const corpus_piece g_pieces[] = {
    /* Class 1 */
    {1, "H2",  STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_class1},
    {1, "LiH", STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_class1},
    {1, "HF",  STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_class1},
    {1, "HCl", STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_class1},
    {1, "H2O", STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_class1},
    {1, "HF",  STAGE_BIE | STAGE_RESPONSE, CCPVDZ, 0, piece_class1},
    /* Class 2 */
    {2, "C2H4",    STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_closures},
    {2, "C2H2",    STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_closures},
    {2, "CS2",     STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_cs2},
    {2, "HCN,HNC", STAGE_BIE | STAGE_RESPONSE, NULL,   1, piece_closures},
    {2, "C2H4",    STAGE_BIE,                  CCPVDZ, 0, piece_bond_physics},
    {2, "C2H2",    STAGE_BIE,                  CCPVDZ, 0, piece_bond_physics},
    {2, "HCN,HNC", STAGE_BIE,                  CCPVDZ, 0, piece_isomers},
    /* Class 3 */
    {3, "CH4",           STAGE_BIE | STAGE_RESPONSE, NULL, 1, piece_closures},
    {3, "C2H6",          STAGE_BIE | STAGE_RESPONSE, NULL, 1, piece_closures},
    {3, "C3H8,n-C4H10",  STAGE_BIE | STAGE_RESPONSE, NULL, 0, piece_ch2_groups},
    {3, "C6H6",          STAGE_BIE | STAGE_RESPONSE, NULL, 0, piece_benzene},
    /* Class 4 */
    {4, "Li2",  STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_nna},
    {4, "Na2",  STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_nna},
    {4, "LiF",  STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_ionic},
    {4, "NaCl", STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_ionic},
    {4, "F2",   STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_ionic},
    {4, "F2",   STAGE_BIE,                  CCPVDZ, 0, piece_bond_physics},
    /* Class 5 */
    {5, "NH4+", STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_ion},
    {5, "H3O+", STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_ion},
    {5, "CN-",  STAGE_BIE | STAGE_RESPONSE, NULL,   0, piece_ion},
    {5, "OH-",  STAGE_RESPONSE,             NULL,   0, piece_refused},
    {5, "HCO+", STAGE_RESPONSE,             NULL,   0, piece_refused},
    {5, "OH-",  STAGE_BIE | STAGE_RESPONSE, CCPVDZ, 0, piece_ion},
    {5, "HCO+", STAGE_RESPONSE,             CCPVDZ, 0, piece_ion},
    {5, "CN-",  STAGE_LEGACY,               NULL,   0, piece_legacy}
};
#define CORPUS_N_PIECES ((int)(sizeof(g_pieces) / sizeof(g_pieces[0])))
_Static_assert(sizeof(g_pieces) / sizeof(g_pieces[0]) <= CORPUS_MAX_PIECES, "the table of pieces outgrew CORPUS_MAX_PIECES");

/* ------------------------------------------------------------------------------------------------------------------ */
/* Selection */

/* the name of the basis of a piece, "compact" for the compact built-in basis */
static const char *corpus_basis_name(const corpus_piece *p)
{
    return p->basis ? p->basis : "compact";
}

/* the stages of this piece that the selection runs (0: the piece is not run) */
static unsigned corpus_piece_stages(const corpus_piece *p)
{
    if (g_sel.n_class > 0 && !g_sel.class_on[p->cls]) return 0;
    if (g_sel.n_mol > 0) {
        int hit = 0;
        for (int i = 0; i < g_sel.n_mol; ++i) hit |= corpus_list_has(p->members, g_sel.mol[i]);
        if (!hit) return 0;
    }
    if (g_sel.n_basis > 0) {
        int hit = 0;
        for (int i = 0; i < g_sel.n_basis; ++i) hit |= corpus_same_name(g_sel.basis[i], corpus_basis_name(p));
        if (!hit) return 0;
    }
    unsigned st = p->stages;
    if (g_sel.n_stage > 0) st &= g_sel.stage_mask;
    return st;
}

static void corpus_usage(FILE *fp)
{
    fprintf(fp,
            "usage: test_keith_bader_oviedo_corpus [--class N[,N...]]... [--molecule NAME[,NAME...]]... [--stage STAGE[,STAGE...]]...\n"
            "                                      [--basis BASIS[,BASIS...]]... [--list]\n"
            "                                      [--verify-registered CLASS:MOLECULE[:STAGE[,STAGE][:BASIS]]...]\n"
            "  no argument   the whole corpus, in order (what c_keith_bader_oviedo_corpus runs)\n"
            "  --class N     Class N (1 to 5)\n"
            "  --molecule M  Class 1: H2 LiH HF HCl H2O; Class 2: C2H4 C2H2 CS2 HCN HNC (the isomers are one piece);\n"
            "                Class 3: CH4 C2H6 C3H8 n-C4H10 (the two groups are one piece) C6H6; Class 4: Li2 Na2 LiF NaCl F2;\n"
            "                Class 5: NH4+ H3O+ CN- OH- HCO+\n"
            "  --stage S     bie, response or legacy (default: every stage of the piece)\n"
            "  --basis B     compact (the built-in basis of aim_wfn_from_geometry) or cc-pvdz (F2, C2H4, C2H2, HCN, HNC, HF, OH-, HCO+)\n"
            "  all of them   the stages named of the molecules named, in the classes named, in the bases named\n"
            "  --list        print the pieces selected (class, molecules, stages, basis), one to a line, and stop\n"
            "  --verify-registered SPEC...  check that the pieces named (as CTest registers them) run every stage of every piece\n"
            "exit status: 0 passed, 1 a check failed, 2 the arguments are not valid, 77 passed without the legacy literature comparison\n");
}

/* 0: run what is selected; 1: the usage was asked for and printed; 2: the arguments are not valid (the reason is on stderr) */
static int corpus_parse_args(int argc, char **argv)
{
    for (int i = 1; i < argc; ++i) {
        const char *arg = argv[i];
        const char *list = NULL;
        int kind = 0; /* 1 class, 2 molecule, 3 stage, 4 basis */
        if (strcmp(arg, "-h") == 0 || strcmp(arg, "--help") == 0) {
            corpus_usage(stdout);
            return 1;
        }
        if (strcmp(arg, "--list") == 0) {
            g_sel.list = 1;
            continue;
        }
        if (strcmp(arg, "--verify-registered") == 0) {
            for (++i; i < argc && strncmp(argv[i], "--", 2) != 0; ++i) {
                if (g_sel.n_verify >= CORPUS_MAX_PIECES) {
                    fprintf(stderr, "more than %d registered pieces\n", CORPUS_MAX_PIECES);
                    return 2;
                }
                g_sel.verify[g_sel.n_verify++] = argv[i];
            }
            --i;
            if (g_sel.n_verify == 0) {
                fprintf(stderr, "--verify-registered needs the pieces to check\n");
                corpus_usage(stderr);
                return 2;
            }
            continue;
        }
        if (strcmp(arg, "--class") == 0 || strncmp(arg, "--class=", 8) == 0) {
            kind = 1;
            if (arg[7] == '=') list = arg + 8;
        } else if (strcmp(arg, "--molecule") == 0 || strncmp(arg, "--molecule=", 11) == 0) {
            kind = 2;
            if (arg[10] == '=') list = arg + 11;
        } else if (strcmp(arg, "--stage") == 0 || strncmp(arg, "--stage=", 8) == 0) {
            kind = 3;
            if (arg[7] == '=') list = arg + 8;
        } else if (strcmp(arg, "--basis") == 0 || strncmp(arg, "--basis=", 8) == 0) {
            kind = 4;
            if (arg[7] == '=') list = arg + 8;
        } else {
            fprintf(stderr, "unknown argument '%s'\n", arg);
            corpus_usage(stderr);
            return 2;
        }
        if (!list) {
            if (i + 1 >= argc) {
                fprintf(stderr, "%s needs a value\n", arg);
                corpus_usage(stderr);
                return 2;
            }
            list = argv[++i];
        }
        for (const char *s = list;;) {
            char item[CORPUS_NAME_MAX];
            const size_t n = strcspn(s, ",");
            if (n == 0 || n >= sizeof(item)) {
                fprintf(stderr, "'%s' is not a comma list of %s\n", list,
                        kind == 1 ? "classes (1 to 5)" : kind == 2 ? "molecule names" : kind == 3 ? "stages (bie, response, legacy)" : "bases (compact, cc-pvdz)");
                corpus_usage(stderr);
                return 2;
            }
            memcpy(item, s, n);
            item[n] = '\0';
            if (kind == 1) {
                if (item[1] != '\0' || item[0] < '1' || item[0] > '0' + CORPUS_CLASSES) {
                    fprintf(stderr, "class '%s': the classes are 1 to %d\n", item, CORPUS_CLASSES);
                    corpus_usage(stderr);
                    return 2;
                }
                if (!g_sel.class_on[item[0] - '0']) {
                    g_sel.class_on[item[0] - '0'] = 1;
                    ++g_sel.n_class;
                }
            } else if (kind == 2) {
                if (g_sel.n_mol >= CORPUS_SEL_MAX) {
                    fprintf(stderr, "more than %d --molecule names\n", CORPUS_SEL_MAX);
                    return 2;
                }
                memcpy(g_sel.mol[g_sel.n_mol++], item, n + 1u);
            } else if (kind == 3) {
                int known = 0;
                for (int k = 0; k < 3; ++k) {
                    if (corpus_same_name(item, k_stage_name[k])) {
                        g_sel.stage_mask |= 1u << k;
                        known = 1;
                    }
                }
                if (!known) {
                    fprintf(stderr, "stage '%s': the stages are bie, response and legacy\n", item);
                    corpus_usage(stderr);
                    return 2;
                }
                g_sel.n_stage = 1;
            } else {
                int known = 0;
                for (int k = 0; k < CORPUS_N_PIECES; ++k) known |= corpus_same_name(item, corpus_basis_name(&g_pieces[k]));
                if (!known) {
                    fprintf(stderr, "basis '%s': the bases are compact and cc-pvdz\n", item);
                    corpus_usage(stderr);
                    return 2;
                }
                if (g_sel.n_basis >= CORPUS_SEL_MAX) {
                    fprintf(stderr, "more than %d --basis names\n", CORPUS_SEL_MAX);
                    return 2;
                }
                memcpy(g_sel.basis[g_sel.n_basis++], item, n + 1u);
            }
            s += n;
            if (*s == '\0') break;
            ++s;
        }
    }
    g_sel.chosen = g_sel.n_class > 0 || g_sel.n_mol > 0 || g_sel.n_stage > 0 || g_sel.n_basis > 0;
    /* a name that no piece of the selected classes has is a mistake, not an empty selection that passes */
    for (int i = 0; i < g_sel.n_mol; ++i) {
        int known = 0;
        for (int k = 0; k < CORPUS_N_PIECES; ++k) {
            const corpus_piece *p = &g_pieces[k];
            if (g_sel.n_class > 0 && !g_sel.class_on[p->cls]) continue;
            if (corpus_list_has(p->members, g_sel.mol[i])) known = 1;
        }
        if (!known) {
            fprintf(stderr, "molecule '%s' is in none of the selected classes\n", g_sel.mol[i]);
            corpus_usage(stderr);
            return 2;
        }
    }
    if (g_sel.chosen) {
        int any = 0;
        for (int k = 0; k < CORPUS_N_PIECES; ++k) any |= corpus_piece_stages(&g_pieces[k]) != 0;
        if (!any) {
            fprintf(stderr, "no piece has the stages and the molecules named in the classes and the bases named\n");
            corpus_usage(stderr);
            return 2;
        }
    }
    return 0;
}

static void corpus_stage_string(unsigned st, char *out, size_t n)
{
    size_t used = 0;
    out[0] = '\0';
    for (int k = 0; k < 3; ++k) {
        if (!(st & (1u << k))) continue;
        const int w = snprintf(out + used, n - used, "%s%s", used ? "," : "", k_stage_name[k]);
        if (w < 0 || (size_t)w >= n - used) break;
        used += (size_t)w;
    }
}

static void corpus_print_stages(FILE *fp, unsigned st)
{
    int first = 1;
    for (int k = 0; k < 3; ++k) {
        if (!(st & (1u << k))) continue;
        fprintf(fp, "%s%s", first ? "" : ",", k_stage_name[k]);
        first = 0;
    }
}

static void corpus_list_pieces(void)
{
    for (int k = 0; k < CORPUS_N_PIECES; ++k) {
        const unsigned st = corpus_piece_stages(&g_pieces[k]);
        if (!st) continue;
        printf("%d %s ", g_pieces[k].cls, g_pieces[k].members);
        corpus_print_stages(stdout, st);
        printf(" %s\n", corpus_basis_name(&g_pieces[k]));
    }
}

/* every stage of every piece, in every basis, must be run by one of the registered CTest pieces, and each of them must run
 * something. The specifications are CLASS:MOLECULE[:STAGE[,STAGE][:BASIS]] (no stage, or an empty one: every stage; no basis:
 * the compact basis). 0 when they do, else 1 with the reason on stderr. */
static int corpus_verify_registered(void)
{
    unsigned covered[CORPUS_MAX_PIECES] = {0};
    int bad = 0;
    for (int i = 0; i < g_sel.n_verify; ++i) {
        char spec[96];
        const char *s = g_sel.verify[i];
        if (strlen(s) >= sizeof(spec)) {
            fprintf(stderr, "registered piece '%s' is too long\n", s);
            bad = 1;
            continue;
        }
        strcpy(spec, s);
        char *colon1 = strchr(spec, ':');
        char *colon2 = colon1 ? strchr(colon1 + 1, ':') : NULL;
        char *colon3 = colon2 ? strchr(colon2 + 1, ':') : NULL;
        if (!colon1 || colon1 == spec || colon1[1] == ':' || colon1[1] == '\0' || spec[1] != ':' || spec[0] < '1' ||
            spec[0] > '0' + CORPUS_CLASSES) {
            fprintf(stderr, "registered piece '%s' is not CLASS:MOLECULE[:STAGE[,STAGE][:BASIS]]\n", s);
            bad = 1;
            continue;
        }
        const int cls = spec[0] - '0';
        if (colon2) *colon2 = '\0';
        if (colon3) *colon3 = '\0';
        const char *mol = colon1 + 1;
        const char *basis = (colon3 && colon3[1] != '\0') ? colon3 + 1 : "compact";
        unsigned want = STAGE_ALL;
        if (colon2 && colon2[1] != '\0') {
            want = 0;
            for (const char *t = colon2 + 1;;) {
                const size_t n = strcspn(t, ",");
                char item[CORPUS_NAME_MAX];
                int known = 0;
                if (n > 0 && n < sizeof(item)) {
                    memcpy(item, t, n);
                    item[n] = '\0';
                    for (int k = 0; k < 3; ++k) {
                        if (corpus_same_name(item, k_stage_name[k])) {
                            want |= 1u << k;
                            known = 1;
                        }
                    }
                }
                if (!known) {
                    fprintf(stderr, "registered piece '%s': unknown stage\n", s);
                    bad = 1;
                    break;
                }
                t += n;
                if (*t == '\0') break;
                ++t;
            }
        }
        int hit = 0;
        for (int k = 0; k < CORPUS_N_PIECES; ++k) {
            const corpus_piece *p = &g_pieces[k];
            if (p->cls != cls || !corpus_list_has(p->members, mol) || !corpus_same_name(basis, corpus_basis_name(p))) continue;
            if (p->stages & want) {
                covered[k] |= p->stages & want;
                hit = 1;
            }
        }
        if (!hit) {
            fprintf(stderr, "registered piece '%s' runs nothing\n", s);
            bad = 1;
        }
    }
    for (int k = 0; k < CORPUS_N_PIECES; ++k) {
        const corpus_piece *p = &g_pieces[k];
        if ((covered[k] & p->stages) == p->stages) continue;
        fprintf(stderr, "no registered piece runs Class %d %s (%s), stages ", p->cls, p->members, corpus_basis_name(p));
        corpus_print_stages(stderr, p->stages & ~covered[k]);
        fprintf(stderr, "\n");
        bad = 1;
    }
    return bad;
}

/* "Class 1: H2 (bie,response); Class 3: C6H6 (response)" */
static void corpus_print_selection(void)
{
    for (int k = 0, first = 1; k < CORPUS_N_PIECES; ++k) {
        const unsigned st = corpus_piece_stages(&g_pieces[k]);
        if (!st) continue;
        printf("%sClass %d: %s%s (", first ? "" : "; ", g_pieces[k].cls, g_pieces[k].members, g_pieces[k].basis ? " in " CCPVDZ : "");
        corpus_print_stages(stdout, st);
        printf(")");
        first = 0;
    }
}

int main(int argc, char **argv)
{
    const int arg_status = corpus_parse_args(argc, argv);
    if (arg_status != 0) return arg_status == 1 ? 0 : 2;
    if (g_sel.n_verify > 0) {
        const int bad = corpus_verify_registered();
        if (!bad) printf("PASS: the registered corpus pieces run every stage of every piece.\n");
        return bad ? 1 : 0;
    }
    if (g_sel.list) {
        corpus_list_pieces();
        return 0;
    }

    int32_t count = aim_corpus_count();
    if (!expect(count == 36, "corpus contains 36 entries across 5 classes")) return 1;

    int class_counts[6] = {0};
    for (int32_t i = 0; i < count; ++i) {
        aim_corpus_entry_spec sp;
        if (!expect(aim_corpus_get(i, &sp) == AIM_OK, "aim_corpus_get valid")) return 1;
        if (!expect(sp.corpus_class >= 1 && sp.corpus_class <= 5 && sp.n_atoms >= 2 && sp.slug[0],
                    "corpus entry metadata valid")) {
            return 1;
        }
        class_counts[sp.corpus_class]++;
    }
    if (!expect(class_counts[1] > 0 && class_counts[2] > 0 && class_counts[3] > 0 &&
                class_counts[4] > 0 && class_counts[5] > 0, "all 5 corpus classes populated")) {
        return 1;
    }

    (void)timespec_get(&g_t_start, TIME_UTC);
    const char *progress_path = getenv("AIM_TEST_PROGRESS_FILE");
    if (progress_path && *progress_path) g_progress_file = fopen(progress_path, "a");
    (void)atexit(corpus_close_progress);
    corpus_progress("START %s: %s, %d worker(s)%s", g_sel.chosen ? "selected pieces" : "the whole corpus",
                    g_sel.chosen ? "see the lines of each piece" : "every piece in order", (int)AIM_TEST_THREAD_COUNT,
                    g_progress_file ? ", progress also in AIM_TEST_PROGRESS_FILE" : "");

    corpus_env env;
    memset(&env, 0, sizeof(env));
    env.ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(env.ctx != NULL, "create test aim_ctx")) return 1;
    (void)aim_ctx_set_progress(env.ctx, corpus_progress_cb, NULL);

    env.res = (aim_corpus_entry_result *)calloc(1, sizeof(*env.res));
    env.res2 = (aim_corpus_entry_result *)calloc(1, sizeof(*env.res2));
    if (!expect(env.res != NULL && env.res2 != NULL, "allocate corpus result buffers")) {
        free(env.res); free(env.res2); aim_ctx_destroy(env.ctx);
        return 1;
    }

    g_start_wall = time(NULL);
    g_start_cpu = clock();
    int n_selected = 0, i_selected = 0;
    for (int k = 0; k < CORPUS_N_PIECES; ++k) n_selected += corpus_piece_stages(&g_pieces[k]) != 0;
    for (int k = 0; k < CORPUS_N_PIECES; ++k) {
        const corpus_piece *p = &g_pieces[k];
        const unsigned st = corpus_piece_stages(p);
        if (!st) continue;
        char stages[32];
        corpus_stage_string(st, stages, sizeof(stages));
        env.basis = p->basis;
        g_basis_tag = p->basis ? " [" CCPVDZ "]" : "";
        snprintf(g_piece_label, sizeof(g_piece_label), "Class %d %s [%s]%s", p->cls, p->members, stages, g_basis_tag);
        ++i_selected;
        const double piece_t0 = corpus_now();
        const clock_t piece_c0 = clock();
        corpus_progress("START piece %d of %d", i_selected, n_selected);
        const int piece_ok = p->run(&env, p, st);
        corpus_progress("END piece %d of %d: %s, %.1f s wall, %.0f s cpu", i_selected, n_selected, piece_ok ? "checks passed" : "A CHECK FAILED",
                        corpus_now() - piece_t0, (double)(clock() - piece_c0) / (double)CLOCKS_PER_SEC);
        if (!piece_ok) {
            free(env.res); free(env.res2); aim_ctx_destroy(env.ctx);
            return 1;
        }
        if (!(st == STAGE_LEGACY)) g_ran_other = 1;
    }
    snprintf(g_piece_label, sizeof(g_piece_label), "corpus");
    corpus_progress("END: every selected piece passed, %.1f s wall", corpus_now());

    free(env.res);
    free(env.res2);
    aim_ctx_destroy(env.ctx);
    if (!g_sel.chosen) {
        printf("PASS: 5-class corpus, unforced NNA BIE, and origin-invariant moving-IAS polarizability verified.\n");
    } else {
        printf("PASS: the checks of the selected pieces passed (");
        corpus_print_selection();
        printf("; %.0f s wall, %.0f s cpu).\n", difftime(time(NULL), g_start_wall), (double)(clock() - g_start_cpu) / (double)CLOCKS_PER_SEC);
    }
    return aim_test_status(0);
}
