/*
 * test_molden.c -- the Molden import (src/aim_molden.c, CONVENTIONS.md "Molden Import and Its Convention Guard")
 *
 * One case per argument, each also run through the hosted copy of the library:
 *
 *   exporter_pyscf        VERIFIED BY REAL FILES: PySCF (pyscf.tools.molden) wrote water cc-pVDZ (spherical d), water 6-31G** (Cartesian d),
 *                         HF cc-pVTZ (spherical f), the OH doublet from an unrestricted determinant, CASSCF(4,4) natural orbitals
 *                         of water, and a C1 toy basis with s to g shells (spherical and Cartesian). Each is loaded from the Molden
 *                         file and from the WFX that PySCF's exporter of this tree wrote from the same arrays; density, gradient
 *                         and Laplacian agree to 1e-10 at ten points, the electron count is the file's, the record names the
 *                         standard convention, and the pair density is unavailable for the Molden state and available for the WFX.
 *   uhf_s2                the spin labels of the unrestricted file: the electron counts of the two spins and <S^2> of the imported
 *                         determinant against the value PySCF gives (0.7546033769518301).
 *   exporter_openmolcas   VERIFIED BY REAL FILES: OpenMolcas wrote natively (water cc-pVTZ with spherical f, cc-pVQZ with spherical g; the five
 *                         occupied orbitals of each): the standard convention restores orthonormality to the 8 decimals of the file,
 *                         and the density agrees with the SCF density that PySCF computes for the same molecule and basis.
 *   exporter_dalton       VERIFIED BY A REAL FILE: Dalton 2026.0-dev, [GTO] before [Atoms], [Atoms] AU, six-decimal coefficients.
 *   exporter_nwchem       VERIFIED BY REAL FILES: NWChem 7.3.1 with molden_norm janpa, none (the standard convention) and nwchem (the
 *                         coefficients of unnormalized primitives, which the guard finds and repairs).
 *   exporter_bagel        VERIFIED BY A REAL FILE: BAGEL, [Atoms] Angs, lowercase labels, bare atom numbers in [GTO], no Sym= line;
 *                         the density is the density-fitted Hartree-Fock state of PySCF with the same auxiliary basis.
 *   exporter_cp2k         VERIFIED BY A REAL FILE: CP2K 2026.2-dev (all-electron GAPW), every section header indented by a blank;
 *                         orthonormality and convention only (no independent reference state).
 *   exporter_psi4         VERIFIED BY REAL FILES: Psi4 1.12a1 (spherical cc-pVDZ and cc-pVTZ, Cartesian 6-31G** d).
 *   sp_shell              the sp shell of a 6-31G file against the same state written as separate s and p shells.
 *   constructed_dialects  VERIFIED BY CONSTRUCTION, not by an exporter's file: the toy files rewritten by hand in the conventions
 *                         of other programs (the ORCA-style sign change of the spherical functions of |m| = 3 and 4, Cartesian g in
 *                         lexicographic order, the Cartesian normalizations of Psi4 <= 1.3.2 and CFOUR 2.1, coefficients of
 *                         unnormalized primitives, orbitals of the contractions as given). The guard finds each, reports it in
 *                         the record, and the density is the standard one to 1e-10.
 *   refusals              every named refusal: the pseudopotential markers (four ways), a valence-only basis on a first-row atom, a missing section, an unsupported shell, a
 *                         Cartesian h shell, [STO], a count of functions that disagrees with the keywords, a charge out of range,
 *                         a non-integer electron count, and orbitals that are orthonormal in no convention (a duplicated orbital).
 *   declaration           aim_molden_options: a closed shell and an unrestricted determinant declared Hartree-Fock keep their pair
 *                         density; natural orbitals, fractional occupations and several unlabelled singly occupied orbitals are refused.
 *   containers            Molden -> JSON -> WFX, and Molden -> AIM-H5 -> WFX: the import record (/system/import_record,
 *                         aim_h5_read_import_record), source format, spin labels and density survive the conversions (the AIM-H5
 *                         half needs HDF5).
 *   layout                the same water file in angstroms, with Fortran D exponents, with the zero coefficients left out, with
 *                         [Atoms] behind [GTO], with indented section headers, and with protein-style atom names (OS, HG, HE) that
 *                         the symbol table reads as other elements; a file that does not state its unit is refused.
 *   sniff                 aim_is_molden_file: the name, the first line, and what is neither.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DATA AIM_SOURCE_DIR "/tests/data/molden/"
#define SCRATCH AIM_BINARY_DIR "/test_molden_"

static int n_fail = 0;

#define CHECK(cond, ...)                                   \
    do {                                                   \
        if (!(cond)) {                                     \
            ++n_fail;                                      \
            fprintf(stderr, "FAIL (line %d): ", __LINE__); \
            fprintf(stderr, __VA_ARGS__);                  \
            fprintf(stderr, "\n");                         \
        }                                                  \
    } while (0)

/* ten points that lie in the molecules of every file (bohr) */
#define NPTS 10
static const double PTS[NPTS][3] = {
    {0.00, 0.00, 0.35}, {0.00, 0.75, -0.55}, {0.00, -1.40, -0.85}, {0.45, 0.30, 0.90}, {-0.70, 0.25, 0.10},
    {0.00, 1.90, -0.60}, {1.10, -0.60, -0.40}, {0.15, -0.20, 1.60}, {-0.90, 1.30, 0.50}, {0.30, 0.10, -0.15}};

/* the SCF density that PySCF 2.15 gives for water (the geometry of the OpenMolcas input, 1e-12 convergence) at the ten points:
 * rho, d rho / dx, dy, dz and the Laplacian */
static const double molcas_ref_ccpvtz[10][5] = {
    {8.678162008969137e+00, -9.317132643932292e-15, -7.224581176357159e-16, -1.207497394433749e+02, 8.969848656606872e+02},
    {5.165223286239919e-01, -1.447061972855423e-15, -4.044961741551996e-01, 4.727589266845341e-01, -1.588769386873988e+00},
    {4.213409503432464e-01, 4.850317625077296e-16, 1.665746406797876e-01, -3.496021443004915e-01, -1.734775202627724e+01},
    {4.631676009443030e-01, -5.109845560214500e-01, -4.309531916932404e-01, -9.464485409535092e-01, -3.959518129812034e-01},
    {7.466093610886350e-01, 1.385826393576417e+00, -6.107984344863975e-01, 1.234962354888206e-01, -3.058632934393746e+00},
    {1.167229467934857e-01, 1.206472422537685e-17, -3.141776952489774e-01, -7.945358369999359e-02, 1.080985377541205e-01},
    {1.731796328545014e-01, -3.604527047547927e-01, 1.554869447050524e-01, 1.428974248901671e-01, 5.353905078858696e-01},
    {1.083712822811294e-01, -2.672441669256475e-02, 4.304537215098511e-02, -2.799555533153969e-01, 3.630713268140785e-01},
    {7.745461174585476e-02, 1.044283496347237e-01, -1.565512453028735e-01, -6.503124461690644e-02, 3.150302116953932e-01},
    {1.492156072853257e+00, -5.120710530653225e+00, -1.992949714100113e+00, 5.290501723946429e+00, 6.897206515937347e+01},
};
static const double molcas_ref_ccpvqz[10][5] = {
    {8.668730910334176e+00, -1.936595537578042e-15, -3.535907867500618e-14, -1.200501557636493e+02, 8.917860905753098e+02},
    {5.216631460479343e-01, 1.691366088404940e-15, -3.698609740599668e-01, 4.545144359194666e-01, -1.681144199005212e+00},
    {4.261422780153913e-01, 3.861877073643908e-15, 1.292555875506493e-01, -5.091871455004600e-01, -1.838200136120170e+01},
    {4.605921177418338e-01, -5.037595369232589e-01, -4.237851628100438e-01, -9.311362042544755e-01, -2.193574742159701e-01},
    {7.455702759247185e-01, 1.433338154605331e+00, -6.244760787357122e-01, 1.239444195389740e-01, -3.105940570019805e+00},
    {1.152527391515570e-01, 3.488133605759432e-16, -3.009044434967282e-01, -7.463145969012644e-02, 9.151608231338135e-02},
    {1.733497919468223e-01, -3.677827675237373e-01, 1.598713383954106e-01, 1.467951203582096e-01, 5.023132472856919e-01},
    {1.070681674461764e-01, -2.718993148053570e-02, 4.350112186815132e-02, -2.840765702358202e-01, 4.039694547962090e-01},
    {7.657257464665947e-02, 1.045705948547162e-01, -1.553877464098754e-01, -6.520852565419807e-02, 3.431830544017310e-01},
    {1.487106142922666e+00, -5.177709987491127e+00, -1.991424427299422e+00, 5.312059230325719e+00, 7.024050259795769e+01},
};

/* the SCF densities that PySCF 2.15 gives for water at the geometry of the input decks of the real-exporter files (O at z = 0.1173 A,
 * H at y = +-0.7572 A, z = -0.4692 A; 1e-12 convergence), at the same ten points: rho, d rho / dx, dy, dz and the Laplacian.
 * ref_h2o_ccpvdz_df is the density-fitted Hartree-Fock state with the cc-pVDZ-JKFIT auxiliary basis, which is what BAGEL computes. */
/* ref_h2o_ccpvdz: E = -76.026772053394, nao 24 */
static const double ref_h2o_ccpvdz[10][5] = {
    {4.091861532108560e+01, 2.510236924341841e-15, -4.298644773470528e-14, -6.346549374294173e+02, 1.685813066251626e+02},
    {4.478950245815897e-01, -2.108112603969984e-16, -2.453865748627371e-01, 4.205826357532284e-01, -1.144734671881676e+00},
    {3.745322297327088e-01, -4.944480682147744e-16, 1.774082668931480e-01, 6.324819044899696e-02, -1.193380835669964e+01},
    {5.668490933333566e-01, -6.332478579894916e-01, -5.668916548691434e-01, -1.047131920729517e+00, -7.365727058246769e-01},
    {7.373395925101583e-01, 1.401456274635839e+00, -6.217274522624774e-01, 3.678294511722597e-01, -2.992593112306941e+00},
    {1.188715555598022e-01, 1.750597983526226e-16, -2.899381895097268e-01, -5.466148656351220e-02, -3.311588966980988e-02},
    {1.622356569583054e-01, -3.401093410872004e-01, 1.367828405637737e-01, 1.624742358897972e-01, 4.077598967106475e-01},
    {1.469595682061036e-01, -3.896371533967519e-02, 6.584397165612989e-02, -3.858833959376754e-01, 3.927614526869427e-01},
    {8.270875996457422e-02, 1.202902628251577e-01, -1.753985134328520e-01, -6.514467502646218e-02, 3.869349609440578e-01},
    {1.080049892106123e+00, -1.358572887942988e+00, -6.462828877426237e-01, 2.445103955548191e+00, 1.979730653627163e+01},
};
/* ref_h2o_631gss_cart: E = -76.023127489601, nao 25 */
static const double ref_h2o_631gss_cart[10][5] = {
    {4.076716950558055e+01, 4.256507402751795e-15, -5.343381986877560e-15, -6.282631572771711e+02, 4.714649859154192e+02},
    {4.491505871933174e-01, 2.519905722025409e-16, -2.237495537498003e-01, 4.122857305902723e-01, -1.057161804003059e+00},
    {4.129370931743255e-01, 7.413720552193709e-17, 1.504102512088439e-01, 2.109634122574767e-02, -1.725109036055732e+01},
    {5.709464791894721e-01, -6.396419791994095e-01, -5.648544949921146e-01, -1.059492160987497e+00, -1.042756599347100e+00},
    {7.386022153555682e-01, 1.349856164790143e+00, -6.097390693904849e-01, 3.647835604147288e-01, -3.329435097959885e+00},
    {1.209738249727481e-01, -8.467643272967954e-17, -3.120773910677190e-01, -6.202882121558145e-02, -7.551500688200924e-02},
    {1.626948954041137e-01, -3.377511135695197e-01, 1.409986890972870e-01, 1.613528209954250e-01, 4.093266821645215e-01},
    {1.420405821580212e-01, -3.799713015635321e-02, 6.303073336846854e-02, -3.802238990578421e-01, 4.525364518420535e-01},
    {8.099512259660040e-02, 1.173559371678345e-01, -1.740284633941447e-01, -6.287072521459008e-02, 3.987770718585598e-01},
    {1.068944199375542e+00, -1.386157810279736e+00, -6.546878569766622e-01, 2.481131655704993e+00, 2.043576452079157e+01},
};
/* ref_h2o_ccpvtz: E = -76.057127420274, nao 58 */
static const double ref_h2o_ccpvtz[10][5] = {
    {4.088515774307077e+01, -2.211779920253612e-15, -1.813078766982334e-14, -6.334180505768290e+02, 3.627535969334767e+02},
    {4.568362120522853e-01, -2.353478726818353e-15, -2.696148241361801e-01, 4.733301497471840e-01, -1.117593700070295e+00},
    {4.181688960993536e-01, -2.114449340094467e-17, 9.620875345360366e-02, -4.205470271908752e-02, -2.233880343958083e+01},
    {5.657820920167176e-01, -6.315563492168328e-01, -5.531509794040066e-01, -1.031047596534980e+00, -1.350581987618878e+00},
    {7.231853638680864e-01, 1.317009926110163e+00, -5.667109013241221e-01, 3.451172354317930e-01, -2.821180110492440e+00},
    {1.195507976205768e-01, 2.748312771883407e-16, -3.238567321136955e-01, -6.518995647899185e-02, 3.364118878974037e-02},
    {1.575084150693101e-01, -3.181996396175164e-01, 1.272225621588921e-01, 1.490394598124778e-01, 4.882834382823632e-01},
    {1.409864635805535e-01, -3.742770594653891e-02, 6.051646475071883e-02, -3.663524032296694e-01, 4.611279499388988e-01},
    {8.335653801769152e-02, 1.145597832197507e-01, -1.676862894958828e-01, -6.002578252616096e-02, 3.303715945940190e-01},
    {1.090138141854831e+00, -1.533242100277604e+00, -6.599471242731791e-01, 2.593399477706508e+00, 1.826920643778755e+01},
};
/* ref_h2o_ccpvdz_df: E = -76.026751140544, nao 24 */
static const double ref_h2o_ccpvdz_df[10][5] = {
    {4.091864085281904e+01, -4.662765037006587e-16, 1.151856388048600e-15, -6.346551454223701e+02, 1.685750431290307e+02},
    {4.478959559070481e-01, -3.986834900564464e-16, -2.454034356860934e-01, 4.206056954753249e-01, -1.144830546053108e+00},
    {3.745187901284943e-01, 3.634338573739983e-16, 1.774000959894091e-01, 6.324728861996709e-02, -1.193305327406014e+01},
    {5.668532995628714e-01, -6.332315562638472e-01, -5.669071034891220e-01, -1.047116722642812e+00, -7.366610340211142e-01},
    {7.373377987930679e-01, 1.401446186262449e+00, -6.217229079975661e-01, 3.678375251010496e-01, -2.992549733602669e+00},
    {1.188703157588925e-01, 1.885142704760864e-16, -2.899265935607079e-01, -5.466797773360979e-02, -3.314802449383705e-02},
    {1.622339788885054e-01, -3.401022617760397e-01, 1.367852068976148e-01, 1.624774349078327e-01, 4.077656533200830e-01},
    {1.469652783117026e-01, -3.896393060499159e-02, 6.584692280707230e-02, -3.858894904197263e-01, 3.927388351109747e-01},
    {8.270794604546833e-02, 1.202840993366889e-01, -1.753989563509918e-01, -6.513895492590831e-02, 3.869292613219529e-01},
    {1.080051204862669e+00, -1.358605050740123e+00, -6.462632127162512e-01, 2.445090780278250e+00, 1.979728622205318e+01},
};

/* ------------------------------------------------------------------------------------------------------------------------ */

static char *read_all(const char *path, size_t *len_out)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long n = ftell(fp);
    if (n < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char *s = (char *)calloc((size_t)n + 1u, 1u);
    if (s && fread(s, 1u, (size_t)n, fp) != (size_t)n) { free(s); s = NULL; }
    fclose(fp);
    if (s && len_out) *len_out = (size_t)n;
    return s;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    const size_t n = strlen(text);
    const int ok = fwrite(text, 1u, n, fp) == n;
    return fclose(fp) == 0 && ok;
}

static int file_exists(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (fp) fclose(fp);
    return fp != NULL;
}

/* text with the first `from` replaced by `to` (NULL when `from` does not occur) */
static char *with_replaced(const char *text, const char *from, const char *to)
{
    const char *at = strstr(text, from);
    if (!at) return NULL;
    char *out = (char *)malloc(strlen(text) + strlen(to) + 1u);
    if (!out) return NULL;
    const size_t head = (size_t)(at - text);
    memcpy(out, text, head);
    strcpy(out + head, to);
    strcpy(out + head + strlen(to), at + strlen(from));
    return out;
}

static aim_wfn *load(const char *path, int32_t *fmt, double *oerr, int32_t *perm, int32_t *st)
{
    int32_t f = 0, p = 0, s = AIM_OK;
    double o = 0.0;
    aim_wfn *w = aim_wfn_load_file(path, fmt ? fmt : &f, oerr ? oerr : &o, perm ? perm : &p, st ? st : &s);
    return w;
}

/* The density, its gradient and its Laplacian of two handles at the ten points agree to tol of the larger value of each point
 * (the value itself for rho and the Laplacian, the largest component for the gradient). */
static int jets(const aim_wfn *w, double rho[NPTS], double grad[3 * NPTS], double lap[NPTS])
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return 0;
    double hess[9 * NPTS];
    const int32_t rc = aim_eval_density_batch(ctx, w, NPTS, &PTS[0][0], 2, 0, rho, grad, hess, lap, NULL, NULL);
    aim_ctx_destroy(ctx);
    return rc == AIM_OK;
}

static int same_density(const aim_wfn *a, const aim_wfn *b, double tol, const char *what)
{
    double ra[NPTS], ga[3 * NPTS], la[NPTS], rb[NPTS], gb[3 * NPTS], lb[NPTS];
    if (!jets(a, ra, ga, la) || !jets(b, rb, gb, lb)) {
        CHECK(0, "%s: the density jets could not be evaluated", what);
        return 0;
    }
    int ok = 1;
    double worst = 0.0;
    for (int i = 0; i < NPTS; ++i) {
        const double sr = fmax(fabs(rb[i]), 1e-12), sl = fmax(fabs(lb[i]), 1e-6);
        const double sg = fmax(fmax(fabs(gb[3 * i]), fabs(gb[3 * i + 1])), fmax(fabs(gb[3 * i + 2]), 1e-8));
        worst = fmax(worst, fabs(ra[i] - rb[i]) / sr);
        worst = fmax(worst, fabs(la[i] - lb[i]) / sl);
        for (int c = 0; c < 3; ++c) worst = fmax(worst, fabs(ga[3 * i + c] - gb[3 * i + c]) / sg);
    }
    ok = worst <= tol;
    CHECK(ok, "%s: density, gradient or Laplacian differ by %.3e of the value (bound %.1e)", what, worst, tol);
    return ok;
}

static int density_vs_reference(const aim_wfn *w, const double ref[NPTS][5], double tol, const char *what)
{
    double r[NPTS], g[3 * NPTS], l[NPTS];
    if (!jets(w, r, g, l)) {
        CHECK(0, "%s: the density jets could not be evaluated", what);
        return 0;
    }
    double worst = 0.0;
    for (int i = 0; i < NPTS; ++i) {
        const double sg = fmax(fmax(fabs(ref[i][1]), fabs(ref[i][2])), fmax(fabs(ref[i][3]), 1e-8));
        worst = fmax(worst, fabs(r[i] - ref[i][0]) / ref[i][0]);
        worst = fmax(worst, fabs(l[i] - ref[i][4]) / fmax(fabs(ref[i][4]), 1e-3));
        for (int c = 0; c < 3; ++c) worst = fmax(worst, fabs(g[3 * i + c] - ref[i][1 + c]) / sg);
    }
    CHECK(worst <= tol, "%s: density, gradient or Laplacian differ from PySCF's by %.3e of the value (bound %.1e)", what, worst, tol);
    return worst <= tol;
}

/* ---- exporter_pyscf ------------------------------------------------------------------------------------------------------ */

typedef struct pyscf_case {
    const char *stem;
    double nelec;
    double charge;
    int32_t n_orbitals;
    int determinant; /* 1: a single determinant, whose pair density the WFX reference keeps */
} pyscf_case;

static void case_exporter_pyscf(void)
{
    static const pyscf_case cases[] = {
        {"pyscf_h2o_rhf_ccpvdz", 10.0, 0.0, 24, 1},      {"pyscf_h2o_rhf_631gss_cart", 10.0, 0.0, 25, 1},
        {"pyscf_hf_rhf_ccpvtz", 10.0, 0.0, 44, 1},       {"pyscf_oh_uhf_ccpvdz", 9.0, 0.0, 38, 1},
        {"pyscf_h2o_casscf44_no", 10.00001, 0.0, 24, 0}, {"pyscf_toy_sph", 12.0, -1.0, 27, 1},
        {"pyscf_toy_cart", 12.0, -1.0, 37, 1}};
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) {
        const pyscf_case *c = &cases[k];
        char mpath[512], wpath[512];
        (void)snprintf(mpath, sizeof(mpath), DATA "%s.molden", c->stem);
        (void)snprintf(wpath, sizeof(wpath), DATA "%s.wfx", c->stem);
        int32_t fm = 0, fw = 0, pm = -1, pw = -1, sm = AIM_OK, sw = AIM_OK;
        double om = -1.0, ow = -1.0;
        aim_wfn *m = load(mpath, &fm, &om, &pm, &sm);
        aim_wfn *w = load(wpath, &fw, &ow, &pw, &sw);
        CHECK(m != NULL && sm == AIM_OK, "%s: the Molden file does not load (status %d: %s)", c->stem, (int)sm, aim_last_error_detail());
        CHECK(w != NULL && sw == AIM_OK, "%s: the WFX reference does not load (status %d)", c->stem, (int)sw);
        if (m && w) {
            CHECK(fm == AIM_FMT_MOLDEN, "%s: the format is %d, not AIM_FMT_MOLDEN", c->stem, (int)fm);
            CHECK(fw != AIM_FMT_MOLDEN && fw != AIM_FMT_UNKNOWN, "%s: the WFX is read as format %d", c->stem, (int)fw);
            CHECK(pm == 0 && om >= 0.0 && om <= 1e-10, "%s: repaired %d, orthonormality %.3e", c->stem, (int)pm, om);
            CHECK(fabs(aim_wfn_nelec(m) - c->nelec) <= 1e-12 && fabs(aim_wfn_nelec(m) - aim_wfn_nelec(w)) <= 1e-12,
                  "%s: %.12f electrons from the Molden file, %.12f from the WFX, %.12f expected", c->stem, aim_wfn_nelec(m),
                  aim_wfn_nelec(w), c->nelec);
            aim_import_record rec;
            CHECK(aim_wfn_get_import_record(m, &rec) == AIM_OK && rec.present, "%s: no import record", c->stem);
            CHECK(strcmp(rec.source_format, "molden") == 0 && strcmp(rec.program, "pyscf") == 0 && strcmp(rec.dialect, "standard") == 0,
                  "%s: record says source %s, program %s, dialect %s", c->stem, rec.source_format, rec.program, rec.dialect);
            CHECK(strstr(rec.normalization, "primitives=normalized contraction=unit cartesian=unit") != NULL &&
                      strstr(rec.ordering, "cartesian d,f,g=molden,molden,molden spherical=molden signs=molden") != NULL,
                  "%s: record names %s; %s", c->stem, rec.normalization, rec.ordering);
            CHECK(rec.repaired == 0 && rec.ortho_error_before <= 1e-10 && rec.ortho_error_after == rec.ortho_error_before,
                  "%s: record: repaired %d, error %.3e -> %.3e", c->stem, (int)rec.repaired, rec.ortho_error_before, rec.ortho_error_after);
            CHECK(fabs(rec.implied_charge - c->charge) <= 1e-9 && rec.n_orbitals_file == c->n_orbitals && rec.declared_determinant == 0,
                  "%s: record: charge %+g, %d orbitals, declared %d", c->stem, rec.implied_charge, (int)rec.n_orbitals_file,
                  (int)rec.declared_determinant);
            char reason[96] = "";
            CHECK(aim_wfn_pair_density_unavailable(m, reason, sizeof(reason)) == 1 && strcmp(reason, "molden_no_method_record") == 0,
                  "%s: the pair density of a Molden state is unavailable with the reason molden_no_method_record (\"%s\")", c->stem, reason);
            CHECK((aim_wfn_pair_density_unavailable(w, NULL, 0) == 0) == (c->determinant != 0),
                  "%s: the WFX reference of a %s should %s its pair density", c->stem, c->determinant ? "determinant" : "natural-orbital state",
                  c->determinant ? "keep" : "lack");
            (void)same_density(m, w, 1e-10, c->stem);
        }
        if (m) aim_wfn_destroy(m);
        if (w) aim_wfn_destroy(w);
    }
}

/* ---- uhf_s2 -------------------------------------------------------------------------------------------------------------- */

/* the tag's text of a WFX document: the pointer after <name> and the pointer of </name> */
static const char *tag_span(const char *doc, const char *name, const char **close)
{
    char open[96], end[96];
    (void)snprintf(open, sizeof(open), "<%s>", name);
    (void)snprintf(end, sizeof(end), "</%s>", name);
    const char *a = strstr(doc, open);
    if (!a) return NULL;
    a += strlen(open);
    const char *b = strstr(a, end);
    if (!b) return NULL;
    *close = b;
    return a;
}

/* <S^2> of the determinant of the orbitals that a WFX holds (Alpha and Beta orbitals, occupation 1):
 * Sz (Sz + 1) + N_beta - sum_ij |<alpha_i|beta_j>|^2, with the overlap of the primitives from the library */
static int s2_of_wfx(const char *wfx, double *s2, int *n_alpha, int *n_beta)
{
    size_t len = 0;
    char *doc = read_all(wfx, &len);
    if (!doc) return 0;
    const char *close = NULL;
    int ok = 1;
    const char *p = tag_span(doc, "Number of Primitives", &close);
    const int nprim = p ? atoi(p) : 0;
    p = tag_span(doc, "Number of Occupied Molecular Orbitals", &close);
    const int nmo = p ? atoi(p) : 0;
    ok = nprim > 0 && nmo > 0;
    int *spin = (int *)calloc((size_t)(nmo > 0 ? nmo : 1), sizeof(int));
    double *coef = (double *)calloc((size_t)(nmo > 0 ? nmo : 1) * (size_t)(nprim > 0 ? nprim : 1), sizeof(double));
    double *S = (double *)calloc((size_t)(nprim > 0 ? nprim : 1) * (size_t)(nprim > 0 ? nprim : 1), sizeof(double));
    ok = ok && spin && coef && S;
    if (ok) {
        const char *sp = tag_span(doc, "Molecular Orbital Spin Types", &close);
        ok = sp != NULL;
        for (int i = 0; ok && i < nmo; ++i) {
            while (*sp == ' ' || *sp == '\n' || *sp == '\r') ++sp;
            if (strncmp(sp, "Alpha and Beta", 14) == 0) ok = 0;
            else if (strncmp(sp, "Alpha", 5) == 0) { spin[i] = 1; sp += 5; }
            else if (strncmp(sp, "Beta", 4) == 0) { spin[i] = 2; sp += 4; }
            else ok = 0;
        }
    }
    if (ok) {
        const char *mp = tag_span(doc, "Molecular Orbital Primitive Coefficients", &close);
        ok = mp != NULL;
        for (int i = 0; ok && i < nmo; ++i) {
            const char *mn = strstr(mp, "</MO Number>");
            ok = mn != NULL;
            if (!ok) break;
            mp = mn + strlen("</MO Number>");
            for (int j = 0; j < nprim; ++j) {
                char *e = NULL;
                coef[(size_t)i * (size_t)nprim + (size_t)j] = strtod(mp, &e);
                ok = e != mp;
                mp = e;
            }
        }
    }
    int32_t st = AIM_OK;
    aim_wfn *w = ok ? aim_wfn_load_file(wfx, NULL, NULL, NULL, &st) : NULL;
    ok = ok && w && aim_wfn_nao(w) == nprim && aim_md_int1e(w, S, NULL, NULL) == AIM_OK;
    if (ok) {
        int na = 0, nb = 0;
        double overlap2 = 0.0;
        for (int i = 0; i < nmo; ++i) {
            if (spin[i] == 1) ++na;
            else ++nb;
        }
        for (int i = 0; i < nmo; ++i) {
            if (spin[i] != 1) continue;
            for (int j = 0; j < nmo; ++j) {
                if (spin[j] != 2) continue;
                double sij = 0.0;
                for (int a = 0; a < nprim; ++a) {
                    double t = 0.0;
                    for (int b = 0; b < nprim; ++b) t += S[(size_t)a * (size_t)nprim + (size_t)b] * coef[(size_t)j * (size_t)nprim + (size_t)b];
                    sij += coef[(size_t)i * (size_t)nprim + (size_t)a] * t;
                }
                overlap2 += sij * sij;
            }
        }
        const double sz = 0.5 * (double)(na - nb);
        *s2 = sz * (sz + 1.0) + (double)nb - overlap2;
        *n_alpha = na;
        *n_beta = nb;
    }
    if (w) aim_wfn_destroy(w);
    free(spin); free(coef); free(S); free(doc);
    return ok;
}

static void case_uhf_s2(void)
{
    const char *molden = DATA "pyscf_oh_uhf_ccpvdz.molden";
    const char *out = SCRATCH "uhf.wfx";
    aim_import_record rec;
    (void)remove(out);
    const int32_t rc = aim_molden_to_wfx(molden, out, NULL, &rec);
    CHECK(rc == AIM_OK, "the unrestricted file is not converted (status %d: %s)", (int)rc, aim_last_error_detail());
    double s2 = -1.0;
    int na = 0, nb = 0;
    CHECK(s2_of_wfx(out, &s2, &na, &nb), "the converted WFX of the unrestricted file does not read");
    CHECK(na == 5 && nb == 4, "alpha and beta electrons are %d and %d, not 5 and 4", na, nb);
    CHECK(fabs(s2 - 0.7546033769518301) <= 1e-9, "<S^2> of the imported determinant is %.12f, PySCF's is 0.754603376952", s2);
    CHECK(rec.present && rec.n_orbitals_file == 38 && rec.declared_determinant == 0, "the record of the unrestricted conversion");
    /* the WFX reference that PySCF's exporter wrote from the same arrays has the same <S^2> */
    double s2w = -1.0;
    int naw = 0, nbw = 0;
    CHECK(s2_of_wfx(DATA "pyscf_oh_uhf_ccpvdz.wfx", &s2w, &naw, &nbw) && fabs(s2w - s2) <= 1e-10 && naw == na && nbw == nb,
          "<S^2> from the reference WFX is %.12f (%d, %d)", s2w, naw, nbw);
    (void)remove(out);
}

/* ---- exporter_openmolcas ------------------------------------------------------------------------------------------------- */

static void case_exporter_openmolcas(void)
{
    static const struct {
        const char *file;
        const double (*ref)[5];
        double eps_max;
    } cases[] = {{"openmolcas_h2o_ccpvtz_occ.molden", molcas_ref_ccpvtz, 1e-6}, {"openmolcas_h2o_ccpvqz_occ.molden", molcas_ref_ccpvqz, 1e-6}};
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) {
        char path[512];
        (void)snprintf(path, sizeof(path), DATA "%s", cases[k].file);
        int32_t fmt = 0, perm = -1, st = AIM_OK;
        double oe = -1.0;
        aim_wfn *w = load(path, &fmt, &oe, &perm, &st);
        CHECK(w != NULL && st == AIM_OK, "%s: not loaded (status %d: %s)", cases[k].file, (int)st, aim_last_error_detail());
        if (!w) continue;
        aim_import_record rec;
        CHECK(aim_wfn_get_import_record(w, &rec) == AIM_OK && rec.present && strcmp(rec.dialect, "standard") == 0 && rec.repaired == 0 &&
                  rec.ortho_error_before <= cases[k].eps_max && perm == 0,
              "%s: the standard convention does not hold (error %.3e)", cases[k].file, rec.ortho_error_before);
        CHECK(fabs(aim_wfn_nelec(w) - 10.0) <= 1e-12 && fabs(rec.implied_charge) <= 1e-9, "%s: %.9f electrons", cases[k].file, aim_wfn_nelec(w));
        (void)density_vs_reference(w, cases[k].ref, 2e-5, cases[k].file);
        aim_wfn_destroy(w);
    }
}

/* ---- exporters: real files from Dalton, NWChem, BAGEL, CP2K and Psi4 ------------------------------------------------------ */

/* One file that a program wrote (the input deck is in the header of this file). The record must name the convention that the guard
 * found, and the density must be the one of the independent calculation to `tol` of the value; a file without a reference
 * (`ref == NULL`) is checked for the orthonormality of its orbitals in the convention found, and for its electron count. */
typedef struct real_file {
    const char *file;
    const double (*ref)[5];
    double tol;             /* bound on the density, gradient and Laplacian against the reference */
    const char *program;    /* the program the record names; "" when the file names none */
    const char *dialect;    /* "standard" or "variant" */
    const char *normalization; /* words the record's normalization must hold */
    double before_max;      /* standard: the error of the format's own convention is at most this */
    double before_min;      /* variant: the format's own convention must fail by at least this */
    double after_max;
    int repaired;
} real_file;

static void check_real_files(const real_file *cases, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        const real_file *c = &cases[k];
        char path[512];
        (void)snprintf(path, sizeof(path), DATA "%s", c->file);
        int32_t fmt = 0, perm = -1, st = AIM_OK;
        double oe = -1.0;
        aim_wfn *w = load(path, &fmt, &oe, &perm, &st);
        CHECK(w != NULL && st == AIM_OK && fmt == AIM_FMT_MOLDEN, "%s: not loaded as Molden (status %d: %s)", c->file, (int)st, aim_last_error_detail());
        if (!w) continue;
        aim_import_record rec;
        CHECK(aim_wfn_get_import_record(w, &rec) == AIM_OK && rec.present && strcmp(rec.source_format, "molden") == 0, "%s: no import record", c->file);
        CHECK(strcmp(rec.program, c->program) == 0, "%s: the record names the program \"%s\", not \"%s\"", c->file, rec.program, c->program);
        CHECK(strcmp(rec.dialect, c->dialect) == 0 && rec.repaired == c->repaired, "%s: dialect \"%s\" (repaired %d), expected \"%s\" (%d)", c->file,
              rec.dialect, (int)rec.repaired, c->dialect, c->repaired);
        if (c->normalization) {
            CHECK(strstr(rec.normalization, c->normalization) != NULL, "%s: the normalization is \"%s\", expected \"%s\"", c->file, rec.normalization,
                  c->normalization);
        }
        if (c->before_max > 0.0) CHECK(rec.ortho_error_before <= c->before_max, "%s: the error of the standard convention is %.3e (bound %.1e)", c->file, rec.ortho_error_before, c->before_max);
        if (c->before_min > 0.0) CHECK(rec.ortho_error_before >= c->before_min, "%s: the standard convention fails by only %.3e", c->file, rec.ortho_error_before);
        CHECK(rec.ortho_error_after <= c->after_max && oe <= c->after_max, "%s: the orbitals are orthonormal to %.3e (bound %.1e)", c->file,
              rec.ortho_error_after, c->after_max);
        CHECK(fabs(aim_wfn_nelec(w) - 10.0) <= 1e-12 && fabs(rec.implied_charge) <= 1e-9, "%s: %.9f electrons", c->file, aim_wfn_nelec(w));
        CHECK(aim_wfn_pair_density_unavailable(w, NULL, 0) == 1, "%s: the pair density of a Molden file must be unavailable", c->file);
        if (c->ref) (void)density_vs_reference(w, c->ref, c->tol, c->file);
        aim_wfn_destroy(w);
    }
}

/* Dalton 2026.0-dev (git f65763e9d3), molden.inp of a Hartree-Fock run with cc-pVDZ on water: the sections come in the order [GTO],
 * [SCFCONV], [TITLE], [Atoms] (AU written "AU"), [5D7F], [9G], [MO]; the coefficients carry six decimals. */
static void case_exporter_dalton(void)
{
    static const real_file cases[] = {{"dalton_h2o_ccpvdz.molden", ref_h2o_ccpvdz, 5e-5, "dalton", "standard", "primitives=normalized", 5e-6, 0.0, 5e-6, 0}};
    check_real_files(cases, sizeof(cases) / sizeof(cases[0]));
}

/* NWChem 7.3.1: `property / moldenfile / molden_norm janpa|nwchem|none` on the same cc-pVDZ Hartree-Fock state. janpa and none are
 * the standard convention; nwchem writes the coefficients of unnormalized primitives, which the standard convention fails by 3.2 and
 * the guard repairs. The orbitals have 16 decimals. */
static void case_exporter_nwchem(void)
{
    static const real_file cases[] = {
        {"nwchem_h2o_ccpvdz_janpa.molden", ref_h2o_ccpvdz, 1e-5, "", "standard", "primitives=normalized", 1e-8, 0.0, 1e-8, 0},
        {"nwchem_h2o_ccpvdz_none.molden", ref_h2o_ccpvdz, 1e-5, "", "standard", "primitives=normalized", 1e-8, 0.0, 1e-8, 0},
        {"nwchem_h2o_ccpvdz_nwchem.molden", ref_h2o_ccpvdz, 1e-5, "", "variant", "primitives=unnormalized contraction=unit cartesian=unit", 0.0, 1.0, 1e-8, 1}};
    check_real_files(cases, sizeof(cases) / sizeof(cases[0]));
}

/* BAGEL (git 2a63da5df): `print` with `orbitals`, from a density-fitted Hartree-Fock run; [Atoms] Angs, lowercase labels, atom lines
 * that are the bare number, shell lines without a scale factor, and no Sym= line in [MO]. */
static void case_exporter_bagel(void)
{
    static const real_file cases[] = {{"bagel_h2o_ccpvdz_df.molden", ref_h2o_ccpvdz_df, 2e-6, "", "standard", "primitives=normalized", 1e-8, 0.0, 1e-8, 0}};
    check_real_files(cases, sizeof(cases) / sizeof(cases[0]));
}

/* CP2K 2026.2-dev: all-electron GAPW, PBE, `&MO_MOLDEN`: every section header is indented by a blank, the coordinates have six decimals
 * and the file has no reference (the plane-wave and atomic-grid integration of this run is no Hartree-Fock or PBE state that another
 * program reproduces to the digits of the file); the check is the convention and the orthonormality of 18 orbitals (6-31G*, spherical d) and of 63 (6-31++G(3df,2pd), spherical f). */
static void case_exporter_cp2k(void)
{
    static const real_file cases[] = {
        {"cp2k_h2o_631gs_gapw.molden", NULL, 0.0, "", "standard", "primitives=normalized", 2e-6, 0.0, 2e-6, 0},
        {"cp2k_h2o_631ppg3f2d_gapw.molden", NULL, 0.0, "", "standard", "primitives=normalized", 5e-6, 0.0, 5e-6, 0}};
    check_real_files(cases, sizeof(cases) / sizeof(cases[0]));
}

/* Psi4 1.12a1.dev93: psi4.molden(wfn, file, dovirtual=True) after a restricted Hartree-Fock run (pk): cc-pVDZ and cc-pVTZ with
 * spherical functions and 6-31G** with Cartesian d. */
static void case_exporter_psi4(void)
{
    static const real_file cases[] = {
        {"psi4_h2o_ccpvdz.molden", ref_h2o_ccpvdz, 2e-6, "", "standard", "primitives=normalized", 1e-8, 0.0, 1e-8, 0},
        {"psi4_h2o_631gss_cart.molden", ref_h2o_631gss_cart, 2e-6, "", "standard", "cartesian=unit", 1e-8, 0.0, 1e-8, 0},
        {"psi4_h2o_ccpvtz.molden", ref_h2o_ccpvtz, 2e-6, "", "standard", "primitives=normalized", 1e-8, 0.0, 1e-8, 0}};
    check_real_files(cases, sizeof(cases) / sizeof(cases[0]));
}

/* ---- sp_shell ------------------------------------------------------------------------------------------------------------ */

static void case_sp_shell(void)
{
    int32_t st1 = AIM_OK, st2 = AIM_OK;
    aim_wfn *sp = load(DATA "constructed_h2o_rhf_631g_sp.molden", NULL, NULL, NULL, &st1);
    aim_wfn *pl = load(DATA "pyscf_h2o_rhf_631g.molden", NULL, NULL, NULL, &st2);
    CHECK(sp && pl, "the sp-shell file or its plain twin does not load (%d, %d: %s)", (int)st1, (int)st2, aim_last_error_detail());
    if (sp && pl) {
        CHECK(aim_wfn_nao(sp) == aim_wfn_nao(pl), "the primitive counts differ: %d and %d", (int)aim_wfn_nao(sp), (int)aim_wfn_nao(pl));
        (void)same_density(sp, pl, 1e-12, "sp shells against separate s and p shells");
        aim_wfn_basis_shells view;
        CHECK(aim_wfn_get_basis_shells(sp, &view) == AIM_OK && view.n_shells == 9, "the shell archive of the sp file holds %d shells",
              (int)view.n_shells);
    }
    if (sp) aim_wfn_destroy(sp);
    if (pl) aim_wfn_destroy(pl);
}

/* ---- constructed_dialects ------------------------------------------------------------------------------------------------ */

typedef struct dialect_case {
    const char *file;        /* a hand-made variant */
    const char *standard;    /* the PySCF file of the same state */
    const char *normalization; /* the words the record must hold */
    const char *ordering;
    double before_min;       /* the standard convention must fail by at least this */
} dialect_case;

static void case_constructed_dialects(void)
{
    static const dialect_case cases[] = {
        {"constructed_toy_sph_signs", "pyscf_toy_sph", "primitives=normalized contraction=unit cartesian=unit", "signs=flip-m3-m4", 1e-3},
        {"constructed_toy_sph_unnormalized", "pyscf_toy_sph", "primitives=unnormalized contraction=unit cartesian=unit", "signs=molden", 1e-3},
        {"constructed_toy_sph_asgiven", "pyscf_toy_sph", "primitives=normalized contraction=as-given cartesian=unit", "signs=molden", 1e-3},
        {"constructed_toy_cart_glex", "pyscf_toy_cart", "cartesian=unit", "d,f,g=molden,molden,lexicographic", 1e-3},
        {"constructed_toy_cart_axial", "pyscf_toy_cart", "cartesian=axial", "d,f,g=molden,molden,molden", 1e-3},
        {"constructed_toy_cart_unity", "pyscf_toy_cart", "cartesian=unity", "d,f,g=molden,molden,molden", 1e-3}};
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) {
        const dialect_case *c = &cases[k];
        char vpath[512], spath[512];
        (void)snprintf(vpath, sizeof(vpath), DATA "%s.molden", c->file);
        (void)snprintf(spath, sizeof(spath), DATA "%s.molden", c->standard);
        int32_t fv = 0, pv = -1, sv = AIM_OK, ss = AIM_OK;
        double ov = -1.0;
        aim_wfn *v = load(vpath, &fv, &ov, &pv, &sv);
        aim_wfn *s = load(spath, NULL, NULL, NULL, &ss);
        CHECK(v != NULL && sv == AIM_OK, "%s: not imported (status %d: %s)", c->file, (int)sv, aim_last_error_detail());
        CHECK(s != NULL, "%s: the standard file does not load", c->standard);
        if (v && s) {
            aim_import_record rec;
            CHECK(aim_wfn_get_import_record(v, &rec) == AIM_OK && rec.present && strcmp(rec.dialect, "variant") == 0 && rec.repaired == 1 && pv == 1,
                  "%s: the guard reports dialect %s, repaired %d (load flag %d)", c->file, rec.dialect, (int)rec.repaired, (int)pv);
            CHECK(rec.ortho_error_before >= c->before_min && rec.ortho_error_after <= 1e-10 && ov <= 1e-10,
                  "%s: orthonormality %.3e before, %.3e after", c->file, rec.ortho_error_before, rec.ortho_error_after);
            CHECK(strstr(rec.normalization, c->normalization) != NULL, "%s: normalization words \"%s\" lack \"%s\"", c->file, rec.normalization,
                  c->normalization);
            CHECK(strstr(rec.ordering, c->ordering) != NULL, "%s: ordering words \"%s\" lack \"%s\"", c->file, rec.ordering, c->ordering);
            CHECK(fv == AIM_FMT_MOLDEN && fabs(aim_wfn_nelec(v) - aim_wfn_nelec(s)) <= 1e-12, "%s: format %d, %.12f electrons", c->file, (int)fv,
                  aim_wfn_nelec(v));
            (void)same_density(v, s, 1e-10, c->file);
        }
        if (v) aim_wfn_destroy(v);
        if (s) aim_wfn_destroy(s);
    }
}

/* ---- refusals ------------------------------------------------------------------------------------------------------------ */

/* the file must be refused with the status, and the detail must carry the code in brackets */
static void expect_refusal(const char *path, int32_t status, const char *code)
{
    int32_t st = AIM_OK;
    aim_wfn *w = load(path, NULL, NULL, NULL, &st);
    char want[96];
    (void)snprintf(want, sizeof(want), "molden refused [%s]", code);
    CHECK(w == NULL && st == status, "%s: expected status %d, got %d%s", path, (int)status, (int)st, w ? " (loaded)" : "");
    CHECK(strstr(aim_last_error_detail(), want) != NULL, "%s: the detail \"%s\" lacks \"%s\"", path, aim_last_error_detail(), want);
    if (w) aim_wfn_destroy(w);
}

static void expect_text_refusal(const char *name, const char *text, int32_t status, const char *code)
{
    char path[512];
    (void)snprintf(path, sizeof(path), SCRATCH "%s.molden", name);
    CHECK(write_text(path, text), "cannot write %s", path);
    expect_refusal(path, status, code);
    (void)remove(path);
}

static const char *const hydrogen_atom =
    "[Molden Format]\n[Atoms] (AU)\nH   1   1     0.0 0.0 0.0\n[GTO]\n1 0\n s 1 1.00\n 1.0 1.0\n\n";

static void case_refusals(void)
{
    /* pseudopotentials: the file as PySCF wrote it (a [core] section), the section removed (the effective charge in the column), the
     * true charge in the column (ten electrons short), and the electrons restored (only the basis is left to show it) */
    expect_refusal(DATA "pyscf_nah_ecp_lanl2dz.molden", AIM_ERR_UNSUPPORTED, "ecp_section");
    expect_refusal(DATA "constructed_nah_ecp_stripped_marker.molden", AIM_ERR_UNSUPPORTED, "ecp_charge_column");
    expect_refusal(DATA "constructed_nah_ecp_true_z.molden", AIM_ERR_UNSUPPORTED, "charge_out_of_range");
    expect_refusal(DATA "constructed_nah_ecp_electrons_restored.molden", AIM_ERR_UNSUPPORTED, "ecp_core_basis");

    /* a first-row atom with no function for its 1s core, as a valence-only method (xtb) writes it: the tight s exponents of the oxygen of the
     * 6-31G water file replaced by valence ones (ten electrons, so no charge shows it; the orbitals are not tested before the basis is) */
    {
        char *t = read_all(DATA "pyscf_h2o_rhf_631g.molden", NULL);
        static const char *const from[] = {"5484.6717 ", "825.23495 ", "188.04696 ", "52.9645 ", "16.89757 "};
        static const char *const to[] = {"0.54846717 ", "0.82523495 ", "1.8804696 ", "5.29645 ", "1.689757 "};
        for (size_t k = 0; t && k < sizeof(from) / sizeof(from[0]); ++k) {
            char *u = with_replaced(t, from[k], to[k]);
            free(t);
            t = u;
        }
        CHECK(t != NULL, "the exponents of the oxygen are not found in the 6-31G water file");
        if (t) expect_text_refusal("valence_only_oxygen", t, AIM_ERR_UNSUPPORTED, "ecp_core_basis");
        free(t);
    }

    /* sections and counts */
    expect_text_refusal("no_mo", "[Molden Format]\n[Atoms] (AU)\nH 1 1 0 0 0\n[GTO]\n1 0\n s 1 1.00\n 1.0 1.0\n\n", AIM_ERR_PARSE, "missing_section");
    expect_text_refusal("no_gto", "[Molden Format]\n[Atoms] (AU)\nH 1 1 0 0 0\n[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 1\n 1 1.0\n", AIM_ERR_PARSE,
                        "missing_section");
    expect_text_refusal("no_atoms", "[Molden Format]\n[GTO]\n1 0\n s 1 1.00\n 1.0 1.0\n\n[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 1\n 1 1.0\n",
                        AIM_ERR_PARSE, "missing_section");
    {
        char text[1024];
        (void)snprintf(text, sizeof(text), "%s[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 1\n 1 1.0\n 2 0.5\n", hydrogen_atom);
        expect_text_refusal("ao_count_sparse", text, AIM_ERR_PARSE, "ao_count");
        char *bad = with_replaced(hydrogen_atom, " s 1 1.00", " i 1 1.00");
        (void)snprintf(text, sizeof(text), "%s[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 1\n 1 1.0\n", bad ? bad : "");
        expect_text_refusal("shell_i", text, AIM_ERR_UNSUPPORTED, "unsupported_shell");
        free(bad);
        bad = with_replaced(hydrogen_atom, " s 1 1.00", " h 1 1.00");
        (void)snprintf(text, sizeof(text), "%s[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 1\n 1 1.0\n", bad ? bad : "");
        expect_text_refusal("shell_h_cartesian", text, AIM_ERR_UNSUPPORTED, "cartesian_h");
        free(bad);
        (void)snprintf(text, sizeof(text), "%s[STO]\n 1 0 0 0 0 1.0 1.0\n[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 1\n 1 1.0\n", hydrogen_atom);
        expect_text_refusal("sto", text, AIM_ERR_UNSUPPORTED, "sto_basis");
        /* the electron count: 0.4 electrons is no state; two electrons on a hydrogen atom of charge 1 is a charge of -1 (fine), ten is -9 */
        (void)snprintf(text, sizeof(text), "%s[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 0.4\n 1 1.0\n", hydrogen_atom);
        expect_text_refusal("fractional_electrons", text, AIM_ERR_UNSUPPORTED, "non_integer_electrons");
        (void)snprintf(text, sizeof(text), "%s[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 2\n 1 1.0\n", hydrogen_atom);
        {
            int32_t st = AIM_OK;
            char path[512];
            (void)snprintf(path, sizeof(path), SCRATCH "anion.molden");
            CHECK(write_text(path, text), "cannot write the anion file");
            aim_wfn *an = load(path, NULL, NULL, NULL, &st);
            CHECK(an != NULL, "H- with two electrons is a charge of -1 and loads (%d: %s)", (int)st, aim_last_error_detail());
            aim_import_record rec;
            CHECK(an && aim_wfn_get_import_record(an, &rec) == AIM_OK && fabs(rec.implied_charge + 1.0) <= 1e-12, "the implied charge of H- is -1");
            if (an) aim_wfn_destroy(an);
            (void)remove(path);
        }
    }
    /* a charge beyond the bound: the hydrogen nucleus with a Z column of 9 would be an effective charge; use a true Z of 9 for fluorine
     * with one electron (a charge of +8) */
    {
        char *text = with_replaced(hydrogen_atom, "H   1   1 ", "F   1   9 ");
        char buf[1024];
        (void)snprintf(buf, sizeof(buf), "%s[MO]\n Sym= a\n Ene= 0\n Spin= Alpha\n Occup= 1\n 1 1.0\n", text ? text : "");
        expect_text_refusal("charge_out_of_range", buf, AIM_ERR_UNSUPPORTED, "charge_out_of_range");
        free(text);
    }
    /* a keyword that disagrees with the count of the orbitals: the cc-pVDZ water file without its [5d7f] line has Cartesian d functions */
    {
        size_t len = 0;
        char *base = read_all(DATA "pyscf_h2o_rhf_ccpvdz.molden", &len);
        char *no_flags = base ? with_replaced(base, "[5d7f]\n", "") : NULL;
        CHECK(no_flags != NULL, "the keyword line of the cc-pVDZ file is not found");
        if (no_flags) expect_text_refusal("flags_removed", no_flags, AIM_ERR_PARSE, "ao_count");
        /* orbitals that are orthonormal in no convention: the first orbital listed twice (their overlap is the norm, 1) */
        char *dup = NULL;
        if (base) {
            const char *mo = strstr(base, "[MO]\n");
            const char *first = mo ? strstr(mo, " Sym=") : NULL;
            const char *second = first ? strstr(first + 1, " Sym=") : NULL;
            if (mo && first && second) {
                const size_t extra = (size_t)(second - first);
                dup = (char *)malloc(len + extra + 1u);
                if (dup) {
                    memcpy(dup, base, len);
                    memcpy(dup + len, first, extra);
                    dup[len + extra] = '\0';
                }
            }
        }
        CHECK(dup != NULL, "the duplicate-orbital file could not be made");
        if (dup) expect_text_refusal("duplicate_orbital", dup, AIM_ERR_UNSUPPORTED, "orthonormality");
        free(dup); free(no_flags); free(base);
    }
    /* aim_molden_to_wfx leaves no file behind a refused import */
    {
        const char *out = SCRATCH "refused.wfx";
        (void)remove(out);
        CHECK(aim_molden_to_wfx(DATA "pyscf_nah_ecp_lanl2dz.molden", out, NULL, NULL) == AIM_ERR_UNSUPPORTED && !file_exists(out),
              "a refused conversion wrote a file");
        CHECK(aim_molden_to_wfx(NULL, out, NULL, NULL) == AIM_ERR_ARG && aim_molden_to_wfx(DATA "pyscf_h2_rhf_631g.molden", NULL, NULL, NULL) == AIM_ERR_ARG,
              "a null path is not an argument error");
        aim_molden_options bad = {7};
        CHECK(aim_molden_to_wfx(DATA "pyscf_h2_rhf_631g.molden", out, &bad, NULL) == AIM_ERR_ARG, "an unknown declaration is not an argument error");
    }
}

/* ---- declaration --------------------------------------------------------------------------------------------------------- */

static void case_declaration(void)
{
    static const struct {
        const char *stem;
        int expect_ok;
    } cases[] = {{"pyscf_h2o_rhf_631g", 1}, {"pyscf_oh_uhf_ccpvdz", 1}, {"pyscf_h2_rhf_631g", 1}, {"pyscf_h2o_casscf44_no", 0}};
    aim_molden_options hf;
    hf.declare_determinant = AIM_MOLDEN_DECLARE_HF;
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) {
        char in[512];
        const char *out = SCRATCH "declared.wfx";
        (void)snprintf(in, sizeof(in), DATA "%s.molden", cases[k].stem);
        (void)remove(out);
        aim_import_record rec;
        const int32_t rc = aim_molden_to_wfx(in, out, &hf, &rec);
        if (cases[k].expect_ok) {
            CHECK(rc == AIM_OK, "%s: the declaration is refused (%d: %s)", cases[k].stem, (int)rc, aim_last_error_detail());
            int32_t st = AIM_OK;
            aim_wfn *w = rc == AIM_OK ? load(out, NULL, NULL, NULL, &st) : NULL;
            CHECK(w != NULL, "%s: the declared WFX does not load (%d)", cases[k].stem, (int)st);
            if (w) {
                char reason[96] = "";
                CHECK(aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 0, "%s: the declared determinant has no pair density (\"%s\")",
                      cases[k].stem, reason);
                aim_import_record got;
                CHECK(aim_wfn_get_import_record(w, &got) == AIM_OK && got.present && got.declared_determinant == 1 && rec.declared_determinant == 1,
                      "%s: the record does not carry the declaration", cases[k].stem);
                aim_wfn_destroy(w);
            }
        } else {
            CHECK(rc == AIM_ERR_UNSUPPORTED && strstr(aim_last_error_detail(), "molden refused [declaration_refused]") != NULL && !file_exists(out),
                  "%s: fractional occupations are refused (%d: %s)", cases[k].stem, (int)rc, aim_last_error_detail());
        }
        (void)remove(out);
    }
    /* the names and element numbers that critic2 requires, from the import and from a rewrite of its WFX */
    {
        const char *files[2] = {SCRATCH "elements.wfx", SCRATCH "elements_again.wfx"};
        CHECK(aim_molden_to_wfx(DATA "pyscf_h2o_rhf_631g.molden", files[0], NULL, NULL) == AIM_OK, "conversion for the element sections");
        aim_wfn *w = load(files[0], NULL, NULL, NULL, NULL);
        CHECK(w && aim_wfn_write_wfx3(w, files[1]) == AIM_OK, "rewrite for the element sections");
        if (w) aim_wfn_destroy(w);
        for (int k = 0; k < 2; ++k) {
            size_t len = 0;
            char *doc = read_all(files[k], &len);
            const char *end = NULL, *names = doc ? tag_span(doc, "Nuclear Names", &end) : NULL;
            char sym[3][8] = {"", "", ""};
            int z[3] = {0, 0, 0};
            CHECK(names && sscanf(names, "%7s %7s %7s", sym[0], sym[1], sym[2]) == 3 && strcmp(sym[0], "O1") == 0 &&
                      strcmp(sym[1], "H2") == 0 && strcmp(sym[2], "H3") == 0, "%s: names %s %s %s", files[k], sym[0], sym[1], sym[2]);
            const char *numbers = doc ? tag_span(doc, "Atomic Numbers", &end) : NULL;
            CHECK(numbers && sscanf(numbers, "%d %d %d", &z[0], &z[1], &z[2]) == 3 && z[0] == 8 && z[1] == 1 && z[2] == 1,
                  "%s: element numbers %d %d %d", files[k], z[0], z[1], z[2]);
            /* a ghost centre has no element number: the rewrite then has neither section */
            if (k == 1 && doc) {
                char *ghost = with_replaced(doc, "<Nuclear Charges>\n 8.0000000000000000e+00", "<Nuclear Charges>\n 0.0000000000000000e+00");
                char *bare = ghost ? with_replaced(ghost, "<Atomic Numbers>\n 8", "<Atomic Numbers>\n 0") : NULL;
                const char *in = SCRATCH "elements_ghost.wfx", *back = SCRATCH "elements_ghost_again.wfx";
                CHECK(bare && write_text(in, bare), "cannot write the file with a ghost centre");
                aim_wfn *g = load(in, NULL, NULL, NULL, NULL);
                CHECK(g && aim_wfn_write_wfx3(g, back) == AIM_OK, "rewrite of the file with a ghost centre");
                if (g) aim_wfn_destroy(g);
                char *text = read_all(back, &len);
                CHECK(text && !strstr(text, "<Nuclear Names>") && !strstr(text, "<Atomic Numbers>"),
                      "a file with a ghost centre was given element names or numbers");
                free(text);
                free(bare);
                free(ghost);
                (void)remove(in);
                (void)remove(back);
            }
            free(doc);
            (void)remove(files[k]);
        }
    }
    /* the same file without a declaration: unavailable, whatever its occupations */
    {
        const char *out = SCRATCH "undeclared.wfx";
        aim_import_record rec;
        CHECK(aim_molden_to_wfx(DATA "pyscf_h2o_rhf_631g.molden", out, NULL, &rec) == AIM_OK && rec.declared_determinant == 0, "undeclared conversion");
        aim_wfn *w = load(out, NULL, NULL, NULL, NULL);
        char reason[96] = "";
        CHECK(w && aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1 && strcmp(reason, "molden_no_method_record") == 0,
              "the undeclared WFX keeps the reason (\"%s\")", reason);
        if (w) aim_wfn_destroy(w);
        (void)remove(out);
    }
    /* two singly occupied orbitals of no stated spin are no determinant that the file fixes: refused */
    {
        size_t len = 0;
        char *base = read_all(DATA "pyscf_h2o_rhf_631g.molden", &len);
        /* the highest occupied orbital and the next one: occupations 2 and 0 become 1 and 1 */
        char *a = base ? (char *)malloc(len + 1u) : NULL;
        if (a) memcpy(a, base, len + 1u);
        CHECK(a != NULL, "the 6-31G file is not readable");
        if (a) {
            const char *mo = strstr(a, "[MO]\n");
            char *homo = NULL;
            const char *p = mo;
            for (int k = 0; p && k < 5; ++k) p = strstr(p + 1, "Occup=");   /* the fifth orbital: the HOMO */
            if (p) {
                homo = a + (p - a);
                memcpy(homo, "Occup=    1.0", 13);   /* "Occup=    2.0" -> "Occup=    1.0" (same width) */
                const char *q = strstr(homo + 13, "Occup=");
                if (q) memcpy(a + (q - a), "Occup=    1.0", 13);
            }
            const char *out = SCRATCH "highspin.wfx";
            const char *in = SCRATCH "highspin.molden";
            CHECK(write_text(in, a), "cannot write the two-singly-occupied file");
            const int32_t rc = aim_molden_to_wfx(in, out, &hf, NULL);
            CHECK(rc == AIM_ERR_UNSUPPORTED && strstr(aim_last_error_detail(), "[declaration_refused]") != NULL && !file_exists(out),
                  "two unlabelled singly occupied orbitals: %d: %s", (int)rc, aim_last_error_detail());
            (void)remove(in);
        }
        free(a); free(base);
    }
}

/* ---- containers ---------------------------------------------------------------------------------------------------------- */

/* Molden -> JSON -> WFX: the JSON image keeps the file whole, so the record, the labels and the density come back (no HDF5 needed) */
static void json_round_trip(void)
{
    const char *molden = DATA "pyscf_oh_uhf_ccpvdz.molden";
    const char *json = SCRATCH "oh.json";
    const char *back = SCRATCH "oh_from_json.wfx";
    (void)remove(json);
    (void)remove(back);
    /* Molden -> WFX directly: the destination holds the converted text and not the Molden bytes */
    int32_t rc = aim_convert_container(molden, back);
    CHECK(rc == AIM_OK && aim_is_molden_file(back) == 0, "Molden -> WFX failed or wrote Molden text (%d: %s)", (int)rc, aim_last_error_detail());
    (void)remove(back);
    rc = aim_convert_container(molden, json);
    CHECK(rc == AIM_OK, "Molden -> JSON failed (%d: %s)", (int)rc, aim_last_error_detail());
    rc = aim_convert_container(json, back);
    CHECK(rc == AIM_OK && aim_is_molden_file(back) == 0, "JSON -> WFX failed or wrote Molden text (%d: %s)", (int)rc, aim_last_error_detail());
    aim_wfn *rt = load(back, NULL, NULL, NULL, NULL);
    aim_wfn *direct = load(molden, NULL, NULL, NULL, NULL);
    CHECK(rt != NULL && direct != NULL, "the WFX written from the JSON image does not load");
    if (rt && direct) {
        aim_import_record rec;
        CHECK(aim_wfn_get_import_record(rt, &rec) == AIM_OK && rec.present && strcmp(rec.source_format, "molden") == 0 && strcmp(rec.program, "pyscf") == 0,
              "the WFX from the JSON image has no import record");
        (void)same_density(rt, direct, 1e-12, "WFX from the JSON image against the Molden file");
    }
    double s2 = -1.0;
    int na = 0, nb = 0;
    CHECK(s2_of_wfx(back, &s2, &na, &nb) && na == 5 && nb == 4 && fabs(s2 - 0.7546033769518301) <= 1e-9,
          "the spin labels do not survive the JSON image: %d and %d electrons, <S^2> %.9f", na, nb, s2);
    if (rt) aim_wfn_destroy(rt);
    if (direct) aim_wfn_destroy(direct);
    (void)remove(json);
    (void)remove(back);
}

static void case_containers(void)
{
    json_round_trip();
    if (!aim_has_hdf5()) {
        aim_test_skip("HDF5 is not built: the AIM-H5 round trip of the import record is not tested");
        return;
    }
    const char *molden = DATA "pyscf_oh_uhf_ccpvdz.molden";
    const char *h5 = SCRATCH "oh.aimh5";
    const char *back = SCRATCH "oh_back.wfx";
    (void)remove(h5);
    (void)remove(back);
    const int32_t rc = aim_convert_container(molden, h5);
    CHECK(rc == AIM_OK, "Molden -> AIM-H5 failed (%d: %s)", (int)rc, aim_last_error_detail());
    aim_import_record rec;
    CHECK(aim_h5_read_import_record(h5, &rec) == AIM_OK && rec.present && strcmp(rec.source_format, "molden") == 0 && strcmp(rec.program, "pyscf") == 0 &&
              strcmp(rec.dialect, "standard") == 0 && rec.n_orbitals_file == 38 && rec.ortho_error_before <= 1e-10 && rec.declared_determinant == 0,
          "the record of the container: present %d source %s", (int)rec.present, rec.source_format);
    int32_t fmt = 0, st = AIM_OK;
    aim_wfn *from_h5 = load(h5, &fmt, NULL, NULL, &st);
    aim_wfn *direct = load(molden, NULL, NULL, NULL, NULL);
    CHECK(from_h5 != NULL && fmt == AIM_FMT_H5, "the container does not load (%d: %s)", (int)st, aim_last_error_detail());
    if (from_h5 && direct) {
        aim_import_record r2;
        CHECK(aim_wfn_get_import_record(from_h5, &r2) == AIM_OK && r2.present && strcmp(r2.source_format, "molden") == 0 &&
                  r2.ortho_error_before == rec.ortho_error_before,
              "the handle of the container carries no import record");
        char reason[96] = "";
        CHECK(aim_wfn_pair_density_unavailable(from_h5, reason, sizeof(reason)) == 1 && strcmp(reason, "molden_no_method_record") == 0,
              "the container keeps the reason (\"%s\")", reason);
        (void)same_density(from_h5, direct, 1e-12, "AIM-H5 of the Molden file against the Molden file");
    }
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK, "AIM-H5 -> WFX failed");
    double s2 = -1.0;
    int na = 0, nb = 0;
    CHECK(s2_of_wfx(back, &s2, &na, &nb) && na == 5 && nb == 4 && fabs(s2 - 0.7546033769518301) <= 1e-9,
          "the spin labels do not survive the container: %d and %d electrons, <S^2> %.9f", na, nb, s2);
    aim_wfn *rt = load(back, NULL, NULL, NULL, NULL);
    CHECK(rt != NULL && direct != NULL, "the WFX written back does not load");
    if (rt && direct) {
        aim_import_record r3;
        CHECK(aim_wfn_get_import_record(rt, &r3) == AIM_OK && r3.present && strcmp(r3.source_format, "molden") == 0, "the WFX written back has no record");
        (void)same_density(rt, direct, 1e-12, "WFX written back from the container against the Molden file");
    }
    /* a file that is not an import has no record */
    CHECK(aim_h5_read_import_record(h5, &rec) == AIM_OK, "reading the record twice");
    if (rt) aim_wfn_destroy(rt);
    if (from_h5) aim_wfn_destroy(from_h5);
    if (direct) aim_wfn_destroy(direct);
    {
        const char *h5w = SCRATCH "wfx_only.aimh5";
        (void)remove(h5w);
        aim_import_record none;
        CHECK(aim_convert_container(DATA "pyscf_h2o_rhf_631g.wfx", h5w) == AIM_OK && aim_h5_read_import_record(h5w, &none) == AIM_OK && !none.present,
              "a WFX that is no import has an import record");
        (void)remove(h5w);
    }
    (void)remove(h5);
    (void)remove(back);
}

/* ---- layout -------------------------------------------------------------------------------------------------------------- */

/* the water cc-pVDZ file with [Atoms] in angstroms (the coordinates times a_0 in angstrom), */
static char *text_in_angstrom(const char *text)
{
    const char *head = strstr(text, "[Atoms] (AU)\n");
    const char *gto = strstr(text, "[GTO]\n");
    if (!head || !gto || gto < head) return NULL;
    char *out = (char *)malloc(strlen(text) + 1024u);
    if (!out) return NULL;
    size_t o = (size_t)(head - text);
    memcpy(out, text, o);
    o += (size_t)sprintf(out + o, "[Atoms] (Angs)\n");
    const char *p = head + strlen("[Atoms] (AU)\n");
    while (p < gto) {
        char sym[32];
        int num = 0, z = 0;
        double x, y, zc;
        int used = 0;
        if (sscanf(p, "%31s %d %d %lf %lf %lf%n", sym, &num, &z, &x, &y, &zc, &used) != 6) { free(out); return NULL; }
        o += (size_t)sprintf(out + o, "%s %d %d %.15f %.15f %.15f\n", sym, num, z, x * AIM_BOHR_TO_ANGSTROM, y * AIM_BOHR_TO_ANGSTROM, zc * AIM_BOHR_TO_ANGSTROM);
        p += used;
        while (*p == '\n' || *p == '\r' || *p == ' ') ++p;
    }
    strcpy(out + o, gto);
    return out;
}

/* the [Atoms] block behind [GTO] and its shell flags, as Dalton writes the sections */
static char *text_atoms_after_gto(const char *text)
{
    const char *atoms = strstr(text, "[Atoms] (AU)\n");
    const char *gto = strstr(text, "[GTO]\n");
    const char *mo = strstr(text, "[MO]\n");
    if (!atoms || !gto || !mo || !(atoms < gto && gto < mo)) return NULL;
    char *out = (char *)malloc(strlen(text) + 1u);
    if (!out) return NULL;
    size_t o = (size_t)(atoms - text);
    memcpy(out, text, o);
    memcpy(out + o, gto, (size_t)(mo - gto));
    o += (size_t)(mo - gto);
    memcpy(out + o, atoms, (size_t)(gto - atoms));
    o += (size_t)(gto - atoms);
    strcpy(out + o, mo);
    return out;
}

/* every section header indented by a blank, as CP2K writes them */
static char *text_indented_headers(const char *text)
{
    char *out = (char *)malloc(2u * strlen(text) + 2u);
    if (!out) return NULL;
    size_t o = 0;
    for (size_t i = 0; text[i]; ++i) {
        if (text[i] == '[' && (i == 0 || text[i - 1] == '\n')) out[o++] = ' ';
        out[o++] = text[i];
    }
    out[o] = '\0';
    return out;
}

/* protein-style atom names that the symbol table reads as other elements: OS (osmium), HG (mercury) and HE (helium) for an oxygen and two
 * hydrogens; the charge column decides */
static char *text_pdb_labels(const char *text)
{
    char *a = with_replaced(text, "O   1   8", "OS  1   8");
    char *b = a ? with_replaced(a, "H   2   1", "HG  2   1") : NULL;
    char *c = b ? with_replaced(b, "H   3   1", "HE  3   1") : NULL;
    free(a);
    free(b);
    return c;
}

/* every Fortran-style exponent: 1.5e-03 written as 1.5D-03 */
static char *text_with_d_exponents(const char *text)
{
    char *out = (char *)malloc(strlen(text) + 1u);
    if (!out) return NULL;
    size_t o = 0;
    for (size_t i = 0; text[i]; ++i) {
        const int digit_before = i > 0 && (text[i - 1] >= '0' && text[i - 1] <= '9');
        const int sign_after = text[i + 1] == '+' || text[i + 1] == '-';
        out[o++] = (text[i] == 'e' && digit_before && sign_after) ? 'D' : text[i];
    }
    out[o] = '\0';
    return out;
}

/* the coefficient lines of the orbitals that hold a value of at most 1e-14 in modulus are left out (a sparse list) */
static char *text_sparse(const char *text)
{
    const char *mo = strstr(text, "[MO]\n");
    if (!mo) return NULL;
    char *out = (char *)malloc(strlen(text) + 1u);
    if (!out) return NULL;
    size_t o = (size_t)(mo - text);
    memcpy(out, text, o);
    const char *p = mo;
    while (*p) {
        const char *eol = strchr(p, '\n');
        const size_t n = eol ? (size_t)(eol - p) + 1u : strlen(p);
        int idx = 0;
        double v = 0.0;
        const int coef = sscanf(p, "%d %lf", &idx, &v) == 2 && strchr(p, '=') == NULL;
        if (!(coef && fabs(v) <= 1e-14)) {
            memcpy(out + o, p, n);
            o += n;
        }
        p += n;
    }
    out[o] = '\0';
    return out;
}

static void case_layout(void)
{
    size_t len = 0;
    char *base = read_all(DATA "pyscf_h2o_rhf_ccpvdz.molden", &len);
    aim_wfn *ref = load(DATA "pyscf_h2o_rhf_ccpvdz.molden", NULL, NULL, NULL, NULL);
    CHECK(base && ref, "the cc-pVDZ water file does not load");
    if (!base || !ref) {
        free(base);
        if (ref) aim_wfn_destroy(ref);
        return;
    }
    static const struct {
        const char *name;
        char *(*fn)(const char *);
    } forms[] = {{"angstrom", text_in_angstrom},
                 {"d_exponents", text_with_d_exponents},
                 {"sparse", text_sparse},
                 {"atoms_after_gto", text_atoms_after_gto},
                 {"pdb_labels", text_pdb_labels},
                 {"indented_headers", text_indented_headers}};
    for (size_t k = 0; k < sizeof(forms) / sizeof(forms[0]); ++k) {
        char *t = forms[k].fn(base);
        char path[512];
        (void)snprintf(path, sizeof(path), SCRATCH "layout_%s.molden", forms[k].name);
        CHECK(t != NULL && write_text(path, t), "%s: the rewritten file is not made", forms[k].name);
        if (t) {
            int32_t st = AIM_OK;
            aim_wfn *w = load(path, NULL, NULL, NULL, &st);
            CHECK(w != NULL, "%s: not loaded (%d: %s)", forms[k].name, (int)st, aim_last_error_detail());
            if (w) {
                (void)same_density(w, ref, 1e-11, forms[k].name);
                aim_wfn_destroy(w);
            }
            (void)remove(path);
        }
        free(t);
    }
    /* a unit that [Atoms] does not state is no guess */
    {
        char *t = with_replaced(base, "[Atoms] (AU)", "[Atoms]");
        if (t) expect_text_refusal("no_unit", t, AIM_ERR_PARSE, "atoms_unit");
        CHECK(t != NULL, "the [Atoms] line is not found");
        free(t);
    }
    free(base);
    aim_wfn_destroy(ref);
}

/* ---- sniff --------------------------------------------------------------------------------------------------------------- */

static void case_sniff(void)
{
    char *text = read_all(DATA "pyscf_h2_rhf_631g.molden", NULL);
    CHECK(text != NULL, "the H2 file is not readable");
    CHECK(aim_is_molden_file("/nonexistent/where/x.molden") == 1 && aim_is_molden_file("/nonexistent/where/ORCA.MOLDEN.INPUT") == 1,
          "the names .molden and .molden.input (any case) are Molden files");
    CHECK(aim_is_molden_file("/nonexistent/where/x.wfx") == 0 && aim_is_molden_file(NULL) == 0 && aim_is_molden_file("") == 0,
          "a file that does not exist and is not named so is no Molden file");
    CHECK(aim_is_molden_file(DATA "pyscf_h2_rhf_631g.wfx") == 0, "a WFX is no Molden file");
    if (text) {
        /* the first line decides, whatever the name: no extension, leading blank lines, a carriage-return line ending, a byte-order mark */
        const char *plain = SCRATCH "no_extension";
        CHECK(write_text(plain, text) && aim_is_molden_file(plain) == 1, "a Molden text without an extension is recognized by its first line");
        int32_t fmt = 0, st = AIM_OK;
        aim_wfn *w = load(plain, &fmt, NULL, NULL, &st);
        CHECK(w != NULL && fmt == AIM_FMT_MOLDEN, "the file without an extension loads as AIM_FMT_MOLDEN (%d: %s)", (int)st, aim_last_error_detail());
        if (w) aim_wfn_destroy(w);
        (void)remove(plain);
        char *lead = (char *)malloc(strlen(text) + 16u);
        if (lead) {
            (void)snprintf(lead, strlen(text) + 16u, "\xEF\xBB\xBF\n\n  %s", text);
            CHECK(write_text(plain, lead) && aim_is_molden_file(plain) == 1, "a byte-order mark and blank lines do not hide the first line");
            (void)remove(plain);
            free(lead);
        }
        /* Windows line ends */
        size_t n = strlen(text);
        char *crlf = (char *)malloc(2u * n + 1u);
        if (crlf) {
            size_t o = 0;
            for (size_t i = 0; i < n; ++i) {
                if (text[i] == '\n') crlf[o++] = '\r';
                crlf[o++] = text[i];
            }
            crlf[o] = '\0';
            const char *dos = SCRATCH "dos.molden.input";
            CHECK(write_text(dos, crlf), "cannot write the CRLF file");
            aim_wfn *a = load(dos, NULL, NULL, NULL, NULL);
            aim_wfn *b = load(DATA "pyscf_h2_rhf_631g.molden", NULL, NULL, NULL, NULL);
            CHECK(a && b, "the CRLF copy named .molden.input does not load");
            if (a && b) (void)same_density(a, b, 1e-14, "carriage-return line ends");
            if (a) aim_wfn_destroy(a);
            if (b) aim_wfn_destroy(b);
            (void)remove(dos);
            free(crlf);
        }
    }
    free(text);
}

int main(int argc, char **argv)
{
    const char *only = argc > 1 ? argv[1] : NULL;
    struct {
        const char *name;
        void (*fn)(void);
    } cases[] = {{"exporter_pyscf", case_exporter_pyscf},
                 {"uhf_s2", case_uhf_s2},
                 {"exporter_openmolcas", case_exporter_openmolcas},
                 {"exporter_dalton", case_exporter_dalton},
                 {"exporter_nwchem", case_exporter_nwchem},
                 {"exporter_bagel", case_exporter_bagel},
                 {"exporter_cp2k", case_exporter_cp2k},
                 {"exporter_psi4", case_exporter_psi4},
                 {"sp_shell", case_sp_shell},
                 {"constructed_dialects", case_constructed_dialects},
                 {"refusals", case_refusals},
                 {"declaration", case_declaration},
                 {"containers", case_containers},
                 {"layout", case_layout},
                 {"sniff", case_sniff}};
    int ran = 0;
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) {
        if (only && strcmp(only, cases[k].name) != 0) continue;
        cases[k].fn();
        ++ran;
    }
    if (ran == 0) {
        fprintf(stderr, "no case named %s\n", only ? only : "");
        return 2;
    }
    if (n_fail) fprintf(stderr, "test_molden: %d check(s) failed\n", n_fail);
    else fprintf(stderr, "test_molden: all checks passed (%d case%s)\n", ran, ran == 1 ? "" : "s");
    return aim_test_status(n_fail ? 1 : 0);
}
