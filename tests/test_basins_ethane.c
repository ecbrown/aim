/*
 * test_basins_ethane.c -- Two rays of a carbon in ethane (PySCF) leave its basin, re-enter it and leave again;
 * their basin integrals against reference values.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"

#include <math.h>
#include <stdio.h>

int main(void)
{
    /* 9d2. Ethane (PySCF wfn): two rays of carbon 1 leave its basin, re-enter it and leave again. In the
     * first the gap is 0.1 bohr and lies between probes of one owner; in the second the far piece is 0.18 bohr
     * thin between a hydrogen and the other carbon. Probes alone returned 0.621416 and 0.512063. */
    {
        static const double dir[2][3] = {{0.88441706751570748, 0.027744342328359144, -0.46587198043634653},
                                         {0.83602958562864926, 0.029019757412925822, -0.54791640387314944}};
        static const double n_ray[2] = {0.616753, 0.512298};
        char path[1024];
        int32_t fmt = 0, rep = 0, st = 0;
        double oerr = 1.0, out[11];
        snprintf(path, sizeof(path), "%s/tests/data/ethane_pyscf.wfx", AIM_SOURCE_DIR);
        aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
        if (!w) {
            fprintf(stderr, "FAIL: cannot load %s\n", path);
            return 1;
        }
        for (int k = 0; k < 2; ++k) {
            if (aim_ray_basin_integrals(w, 0, dir[k], 5e-5, 3e-3, 0, out) != AIM_OK ||
                fabs(out[0] - n_ray[k]) > 2e-5) {
                fprintf(stderr, "FAIL: ethane ray %d N=%.7f expected %.6f\n", k, out[0], n_ray[k]);
                return 1;
            }
        }
        aim_wfn_destroy(w);
    }

    printf("PASS: ethane rays that leave and re-enter a basin\n");
    return 0;
}
