/*
 * test_spin_1rdm.c - aim_wfn_set_spin_1rdm and aim_wfn_get_spin_1rdm: attach a correlated spin-density 1-RDM to a
 * wavefunction, read it back, refuse what is not a spin density, and see it consumed.
 *
 * The wavefunction is one electron in two s Gaussians on a proton (two_S = 1). The spin density matrix of the orbital
 * the wavefunction was built with is replaced by that of another normalized orbital; the Fermi-contact density at the
 * nucleus that aim_eval_epr_hyperfine reports then has to be D_spin contracted with the two basis-function values at the
 * nucleus (aim_eval_ao_jet), and the report carries the <S^2> that was attached.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) fprintf(stderr, "FAIL: %s\n", msg);
    return cond;
}

/* sum_{mu nu} D[mu nu] phi_mu(R) phi_nu(R) for the basis functions of the wavefunction at R */
static double contract_at(const aim_wfn *w, const double *D, const double *R)
{
    double ao[2] = {0.0, 0.0}, s = 0.0;
    if (aim_eval_ao_jet(w, R, 0, ao) != AIM_OK) return NAN;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) s += D[2 * i + j] * ao[i] * ao[j];
    return s;
}

int main(void)
{
    const double z[1] = {1.0}, xyz[3] = {0.0, 0.0, 0.0};
    const int32_t sh_atom[2] = {0, 0}, sh_l[2] = {0, 0}, sh_n[2] = {1, 1};
    const double exps[2] = {0.5, 3.0}, cfs[2] = {1.0, 1.0}, occ[1] = {1.0};
    double c_mo[2] = {0.9, 0.2}; /* the orbital the wavefunction is built with, normalized below */
    aim_wfn *w = aim_wfn_create_gto(1, z, xyz, 2, sh_atom, sh_l, sh_n, exps, cfs, 0, 0, 1, occ, c_mo);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    int rc_main = 1;
    double S[4];
    if (!expect(w != NULL && ctx != NULL && aim_wfn_nao(w) == 2 && aim_md_int1e(w, S, NULL, NULL) == AIM_OK,
                "build the one-electron two-function wavefunction and its overlap")) goto done;
    /* the occupied orbital, normalized in the overlap metric, so that its density integrates to one electron */
    const double n_mo = c_mo[0] * (S[0] * c_mo[0] + S[1] * c_mo[1]) + c_mo[1] * (S[2] * c_mo[0] + S[3] * c_mo[1]);
    c_mo[0] /= sqrt(n_mo);
    c_mo[1] /= sqrt(n_mo);
    aim_wfn_destroy(w);
    w = aim_wfn_create_gto(1, z, xyz, 2, sh_atom, sh_l, sh_n, exps, cfs, 0, 0, 1, occ, c_mo);
    if (!expect(w != NULL, "rebuild the wavefunction with the normalized orbital")) goto done;
    /* the spin density of the other orbital c', scaled so that Tr(S D) = 2 S = 1 */
    double cp[2] = {0.3, 0.8};
    const double norm2 = cp[0] * (S[0] * cp[0] + S[1] * cp[1]) + cp[1] * (S[2] * cp[0] + S[3] * cp[1]);
    cp[0] /= sqrt(norm2);
    cp[1] /= sqrt(norm2);
    const double D[4] = {cp[0] * cp[0], cp[0] * cp[1], cp[1] * cp[0], cp[1] * cp[1]};
    double tr = 0.0;
    for (int i = 0; i < 4; ++i) tr += S[i] * D[i];
    if (!expect(fabs(tr - 1.0) < 1e-13, "the fixture spin density satisfies Tr(S D) = 1")) goto done;

    /* nothing attached yet */
    int32_t two_s = -1;
    double s2 = -1.0, back[4];
    if (!expect(aim_wfn_get_spin_1rdm(w, &two_s, &s2, 4, back) == AIM_ERR_UNSUPPORTED,
                "a wavefunction without a spin 1-RDM reports it unavailable")) goto done;
    if (!expect(aim_wfn_get_spin_1rdm(NULL, &two_s, &s2, 4, back) == AIM_ERR_ARG &&
                aim_wfn_get_spin_1rdm(w, &two_s, &s2, -1, back) == AIM_ERR_ARG &&
                aim_wfn_get_spin_1rdm(w, &two_s, &s2, 4, NULL) == AIM_ERR_ARG,
                "get: a missing wavefunction, a negative capacity or a capacity without a buffer is refused")) goto done;

    /* the spin density of the orbital the wavefunction has, for the baseline of the consumer */
    aim_epr_nucleus_result nuc_mo, nuc_set;
    aim_epr_hyperfine_report rep_mo, rep_set;
    if (!expect(aim_eval_epr_hyperfine(ctx, w, NULL, 8, &nuc_mo, NULL, &rep_mo) == AIM_OK && rep_mo.two_spin_S == 1,
                "baseline hyperfine from the occupied orbital")) goto done;

    /* set: refusals, none of which attaches anything */
    double bad[4];
    if (!expect(aim_wfn_set_spin_1rdm(NULL, 1, 0.75, D) == AIM_ERR_ARG &&
                aim_wfn_set_spin_1rdm(w, 1, 0.75, NULL) == AIM_ERR_ARG &&
                aim_wfn_set_spin_1rdm(w, -1, 0.75, D) == AIM_ERR_ARG &&
                aim_wfn_set_spin_1rdm(w, 1, NAN, D) == AIM_ERR_ARG,
                "set: a missing wavefunction or matrix, a negative 2S or a non-finite <S^2> is refused")) goto done;
    memcpy(bad, D, sizeof(bad));
    bad[1] += 1e-3; /* beyond the 1e-8 symmetry bound */
    if (!expect(aim_wfn_set_spin_1rdm(w, 1, 0.75, bad) == AIM_ERR_ARG, "set: a non-symmetric matrix is refused")) goto done;
    memcpy(bad, D, sizeof(bad));
    bad[3] = NAN;
    if (!expect(aim_wfn_set_spin_1rdm(w, 1, 0.75, bad) == AIM_ERR_ARG, "set: a non-finite element is refused")) goto done;
    if (!expect(aim_wfn_set_spin_1rdm(w, 2, 2.0, D) == AIM_ERR_ARG,
                "set: Tr(S D) = 1 does not match 2S = 2, and the call is refused")) goto done;
    if (!expect(aim_wfn_get_spin_1rdm(w, &two_s, &s2, 4, back) == AIM_ERR_UNSUPPORTED,
                "the refused calls attached nothing")) goto done;

    /* attach, with a deliberate <S^2> that is not S(S+1) */
    const double s2_attached = 0.8;
    if (!expect(aim_wfn_set_spin_1rdm(w, 1, s2_attached, D) == AIM_OK, "attach the spin density of the other orbital")) goto done;
    two_s = -1;
    s2 = -1.0;
    memset(back, 0, sizeof(back));
    if (!expect(aim_wfn_get_spin_1rdm(w, &two_s, &s2, 4, back) == AIM_OK && two_s == 1 && s2 == s2_attached &&
                memcmp(back, D, sizeof(D)) == 0,
                "read back the 2S, the <S^2> and the matrix exactly")) goto done;
    two_s = -1;
    s2 = -1.0;
    if (!expect(aim_wfn_get_spin_1rdm(w, &two_s, &s2, 0, NULL) == AIM_OK && two_s == 1 && s2 == s2_attached,
                "capacity 0 asks for the 2S and the <S^2> alone")) goto done;
    if (!expect(aim_wfn_get_spin_1rdm(w, NULL, NULL, 3, back) == AIM_ERR_RANGE &&
                aim_wfn_get_spin_1rdm(w, NULL, NULL, 4, back) == AIM_OK,
                "a matrix does not fit in a capacity below nao * nao")) goto done;

    /* a matrix that is symmetric to within 1e-8 is stored symmetrized: the mean of the two off-diagonal elements */
    memcpy(bad, D, sizeof(bad));
    bad[1] += 4e-9;
    bad[2] -= 4e-9;
    if (!expect(aim_wfn_set_spin_1rdm(w, 1, s2_attached, bad) == AIM_OK && aim_wfn_get_spin_1rdm(w, NULL, NULL, 4, back) == AIM_OK &&
                back[1] == back[2] && fabs(back[1] - D[1]) < 1e-15,
                "an almost symmetric matrix is stored symmetrized")) goto done;
    if (!expect(aim_wfn_set_spin_1rdm(w, 1, s2_attached, D) == AIM_OK, "attach the exact matrix again")) goto done;

    /* the consumer: aim_eval_epr_hyperfine uses the attached matrix and the attached <S^2> */
    if (!expect(aim_eval_epr_hyperfine(ctx, w, NULL, 8, &nuc_set, NULL, &rep_set) == AIM_OK && rep_set.two_spin_S == 1,
                "hyperfine with the attached spin density")) goto done;
    const double want = contract_at(w, D, xyz);
    const double d_mo[4] = {c_mo[0] * c_mo[0], c_mo[0] * c_mo[1], c_mo[1] * c_mo[0], c_mo[1] * c_mo[1]};
    const double want_mo = contract_at(w, d_mo, xyz);
    if (!expect(isfinite(want) && fabs(nuc_set.spin_density_at_nuc - want) < 1e-12 * fabs(want),
                "the spin density at the nucleus is D_spin contracted with the basis functions at the nucleus")) {
        fprintf(stderr, "      reported %.15g, D_spin . phi(R) phi(R) = %.15g\n", nuc_set.spin_density_at_nuc, want);
        goto done;
    }
    if (!expect(fabs(nuc_mo.spin_density_at_nuc - want_mo * 1.0) < 1e-12 * fabs(want_mo) &&
                fabs(nuc_set.spin_density_at_nuc - nuc_mo.spin_density_at_nuc) > 1e-2 * fabs(want_mo),
                "it is not the spin density of the orbital the wavefunction was built with")) goto done;
    if (!expect(fabs(rep_set.s2_expectation - s2_attached) < 1e-15 &&
                fabs(rep_set.spin_contamination - fabs(s2_attached - 0.75)) < 1e-15 && rep_mo.spin_contamination == 0.0,
                "the report carries the attached <S^2> and its contamination")) goto done;
    if (!expect(fabs(nuc_set.A_fc_mhz / nuc_set.spin_density_at_nuc - nuc_mo.A_fc_mhz / nuc_mo.spin_density_at_nuc) <
                1e-12 * fabs(nuc_mo.A_fc_mhz / nuc_mo.spin_density_at_nuc),
                "the Fermi-contact coupling is the same multiple of the density, whichever matrix gave it")) goto done;

    printf("PASS: spin 1-RDM attached, refused, read back and consumed by the EPR hyperfine (D.phi.phi = %.12g)\n", want);
    rc_main = 0;
done:
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(w);
    return rc_main;
}
