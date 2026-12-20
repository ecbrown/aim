/*
 * test_basin_pcell_fine.c - source regression for nested azimuthal cell estimates.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"

#include <stdio.h>

AIM_INTERNAL int32_t aim_basin_test_pcell_fine_sum(void);

int main(void)
{
    const int32_t status = aim_basin_test_pcell_fine_sum();
    if (status != AIM_OK) {
        fprintf(stderr, "nested basin cell fine-sum regression failed: status=%d\n", (int)status);
        return 1;
    }
    return 0;
}
