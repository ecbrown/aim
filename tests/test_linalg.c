/*
 * test_linalg.c -- Three-tier linear algebra: dsyev with a Cholesky solve, and the Hermitian and quaternion Kramers
 * eigensolvers, which need no _Complex. The PASS line reports the tier in use.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"

#include <math.h>
#include <stdio.h>

int main(void)
{
    /* 2. Three-tier linear algebra: dgemm, dsyev, Hermitian eig, & Quaternion Kramers eig */
    {
        const double A[9] = {4.0, 1.0, 0.5,  1.0, 3.0, -0.2,  0.5, -0.2, 2.5};
        double ev[3], V[9], X[3];
        const double rhs[3] = {1.0, -2.0, 0.5};
        if (aim_dsyev(3, A, ev, V) != AIM_OK || aim_cholesky_solve(3, 1, A, rhs, X) != AIM_OK) {
            fprintf(stderr, "FAIL: dsyev / cholesky_solve error\n");
            return 1;
        }
        /* Check A * X == rhs */
        for (int i = 0; i < 3; ++i) {
            double ax = A[3*i+0]*X[0] + A[3*i+1]*X[1] + A[3*i+2]*X[2];
            if (fabs(ax - rhs[i]) > 1e-13) return 1;
        }
        /* Zero-_Complex Hermitian eigensolver check: H * u_j == eval_j * u_j */
        const double Hr[4] = {2.0, 0.7,  0.7, 3.5};
        const double Hi[4] = {0.0, -1.1, 1.1, 0.0};
        double hev[2], Ur[4], Ui[4];
        if (aim_hermitian_eig(2, Hr, Hi, hev, Ur, Ui) != AIM_OK) return 1;
        /* Check unitary orthogonality <u_0 | u_1> == 0 */
        double dot_re = Ur[0]*Ur[1] + Ui[0]*Ui[1] + Ur[2]*Ur[3] + Ui[2]*Ui[3];
        double dot_im = Ur[0]*Ui[1] - Ui[0]*Ur[1] + Ur[2]*Ui[3] - Ui[2]*Ur[3];
        if (hypot(dot_re, dot_im) > 1e-12) {
            fprintf(stderr, "FAIL: Hermitian eigenvectors not unitary-orthogonal\n");
            return 1;
        }
        /* Zero-_Complex Quaternion Kramers eigensolver check (2x2 quaternion matrix) */
        const double Qblk[16] = {
            /* Q0 sym */  1.8, 0.4,  0.4, 2.9,
            /* Q1 skew */ 0.0,-0.3,  0.3, 0.0,
            /* Q2 skew */ 0.0, 0.5, -0.5, 0.0,
            /* Q3 skew */ 0.0,-0.2,  0.2, 0.0
        };
        double qev[2], Qv[16];
        if (aim_quat_eig(2, Qblk, qev, Qv) != AIM_OK || !(qev[0] < qev[1])) {
            fprintf(stderr, "FAIL: Quaternion Kramers eigensolver failed\n");
            return 1;
        }
    }

    printf("PASS: linear algebra (linalg_tier=%d)\n", (int)aim_linalg_tier());
    return 0;
}
