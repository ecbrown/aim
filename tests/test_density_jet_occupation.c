/*
 * test_density_jet_occupation.c -- aim_eval_density_jet leaves out an orbital only when its occupation is exactly
 * zero, as aim_eval_density_batch does, in every order and in the bound alike. An orbital of occupation 1e-20 that
 * is the whole density at a far point (the compact orbital's Gaussian underflows there) is in orders 3 to 6 and in the
 * bound, and doubling its occupation doubles each of them bit for bit; orders 0 to 2 are the batch's bits.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

#define N6   AIM_AO_JET_NCOMP(6)
#define NMAX AIM_AO_JET_NCOMP(AIM_AO_JET_MAX_ORDER)

/* one center, two s shells: a compact one (exponent 10) for the first orbital and a diffuse one (exponent 0.01) for the
 * second, whose occupation is given */
static aim_wfn *two_orbitals(double occ2)
{
    const double Z = 1.0, X[3] = {0.0, 0.0, 0.0}, ex[2] = {10.0, 0.01}, cf[2] = {1.0, 1.0};
    const int32_t at[2] = {0, 0}, l[2] = {0, 0}, np[2] = {1, 1};
    const double occ[2] = {2.0, occ2}, C[4] = {1.0, 0.0, 0.0, 1.0};
    return aim_wfn_create_gto(1, &Z, X, 2, at, l, np, ex, cf, 0, 0, 2, occ, C);
}

int main(void)
{
    const double tiny = 1e-20;
    const double far_point[3] = {15.0, 0.0, 0.0}; /* exp(-2 * 10 * 15^2) underflows to zero, exp(-2 * 0.01 * 15^2) does not */
    aim_wfn *a = two_orbitals(tiny), *b = two_orbitals(2.0 * tiny), *zero = two_orbitals(0.0);
    CHECK(a && b && zero, "the wavefunctions");

    double Da[N6], Ea[N6], Sa[N6], Db[N6], Eb[N6], Sb[N6], Dz[N6], Ez[N6], Sz[N6];
    int32_t ma = -1, mb = -1, mz = -1;
    CHECK(aim_eval_density_jet(a, far_point, 6, Da, Ea, Sa, &ma) != AIM_ERR_ARG, "jet of the tiny occupation");
    CHECK(aim_eval_density_jet(b, far_point, 6, Db, Eb, Sb, &mb) != AIM_ERR_ARG, "jet of twice the occupation");
    CHECK(aim_eval_density_jet(zero, far_point, 6, Dz, Ez, Sz, &mz) != AIM_ERR_ARG, "jet of the zero occupation");

    for (int c = 0; c < N6; ++c) {
        CHECK(Dz[c] == 0.0 && Ez[c] == 0.0, "the orbital of occupation 0 adds nothing: D[%d] = %g, bound %g", c, Dz[c], Ez[c]);
    }
    for (int n = 0; n <= 6; ++n) {
        int c = n ? AIM_AO_JET_NCOMP(n - 1) : 0; /* the first component of order n: (n, 0, 0), along the point's axis */
        CHECK(Da[c] != 0.0 && isfinite(Da[c]), "order %d: the orbital of occupation %g is in the derivative (%g)", n, tiny, Da[c]);
        CHECK(Ea[c] > 0.0, "order %d: and in the bound (%g)", n, Ea[c]);
        CHECK(Db[c] == 2.0 * Da[c], "order %d: twice the occupation, twice the derivative: %.17g and %.17g", n, Db[c], Da[c]);
        CHECK(Eb[c] == 2.0 * Ea[c], "order %d: and twice the bound: %.17g and %.17g", n, Eb[c], Ea[c]);
    }

    /* orders 0 to 2 are the batch's bits */
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    double rho = 0.0, g[3] = {0}, H[9] = {0};
    CHECK(aim_eval_density_batch(ctx, a, 1, far_point, 2, 0, &rho, g, H, NULL, NULL, NULL) == AIM_OK, "batch");
    CHECK(memcmp(&Da[0], &rho, sizeof rho) == 0 && memcmp(&Da[1], &g[0], sizeof g[0]) == 0 &&
              memcmp(&Da[4], &H[0], sizeof H[0]) == 0,
          "the jet's orders 0 to 2 are the batch's bits: %.17g, %.17g, %.17g and %.17g, %.17g, %.17g", Da[0], Da[1],
          Da[4], rho, g[0], H[0]);
    CHECK(rho != 0.0, "the batch has the orbital too");
    aim_ctx_destroy(ctx);

    {
        double *ha = malloc((size_t)NMAX * sizeof(double)), *hea = malloc((size_t)NMAX * sizeof(double));
        double *hb = malloc((size_t)NMAX * sizeof(double)), *heb = malloc((size_t)NMAX * sizeof(double));
        double *hz = malloc((size_t)NMAX * sizeof(double)), *hez = malloc((size_t)NMAX * sizeof(double));
        CHECK(ha && hea && hb && heb && hz && hez, "high-order occupation memory");
        static const int hi_orders[2] = {16, 64};
        for (int oi = 0; oi < 2; ++oi) {
            int ord = hi_orders[oi];
            int c = AIM_AO_JET_NCOMP(ord - 1);
            CHECK(aim_eval_density_jet(a, far_point, ord, ha, hea, NULL, NULL) != AIM_ERR_ARG, "order %d tiny", ord);
            CHECK(aim_eval_density_jet(b, far_point, ord, hb, heb, NULL, NULL) != AIM_ERR_ARG, "order %d twice", ord);
            CHECK(aim_eval_density_jet(zero, far_point, ord, hz, hez, NULL, NULL) != AIM_ERR_ARG, "order %d zero", ord);
            CHECK(hz[c] == 0.0 && hez[c] == 0.0, "order %d zero orbital excluded", ord);
            CHECK(ha[c] != 0.0 && isfinite(ha[c]) && hb[c] == 2.0 * ha[c] && heb[c] == 2.0 * hea[c],
                  "order %d scaling matches occupation", ord);
        }
        free(ha); free(hea); free(hb); free(heb); free(hz); free(hez);
    }

    aim_wfn_destroy(a);
    aim_wfn_destroy(b);
    aim_wfn_destroy(zero);
    printf("density jet: an orbital of occupation %g is in every order and in the bound; exact zero is out\n", tiny);
    return 0;
}
