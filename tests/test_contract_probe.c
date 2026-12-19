/*
 * test_contract_probe.c — the sources of aim set "no contraction" themselves (CTest c_fp_contract_off)
 *
 * With a = 1 + 2^-52 and b = 1 - 2^-52 the product is 1 - 2^-104, which rounds to 1 when it is formed on its own; a fused
 * multiply-add of a * b - 1 keeps it. So a * b + c with c = -1 is exactly 0 without contraction and -2^-104 with it,
 * across statements (gcc with -std=gnu17, the default of -ffp-contract=fast) and within one expression (clang's
 * default). This program is compiled the way a host may compile aim.c at its worst, -std=gnu17 -O2 -march=native with no
 * -ffp-contract=off, but after aim_internal.h, which sets the contraction pragma that the library's sources carry; it
 * must still get exactly 0. On a target without a fused multiply-add the result is 0 whatever the compiler does.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <stdio.h>

static volatile double va = 1.0 + 0x1p-52;
static volatile double vb = 1.0 - 0x1p-52;
static volatile double vc = -1.0;

int main(void)
{
    const double a = va, b = vb, c = vc;
    const double t = a * b;
    const double across = t + c;
    const double within = a * b + c;
    if (across != 0.0 || within != 0.0) {
        fprintf(stderr, "FAIL: a * b + c contracted: across statements %.17g, within an expression %.17g (expected 0)\n",
                across, within);
        return 1;
    }
    printf("PASS: no fused multiply-add contraction after aim_internal.h.\n");
    return 0;
}
