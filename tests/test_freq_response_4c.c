/*
 * test_freq_response_4c.c - the frequency-response 1-RDM and 2-RDM blocks of a four-component density,
 * aim_wfx_4c_density_get_freq_response_2rdm (with the 1-RDM getter and the two counts it is read with).
 *
 * The density is the hydrogenic Dirac spinor of aim_test_spinor.h with response blocks appended to its file: one 1-RDM
 * block (MAGZ, dimension 2: 4 elements, real and imaginary parts) and two 2-RDM blocks (ZQUAD, dimension 2: 16 elements,
 * real and imaginary parts; XQUAD, dimension 1: one element, a real part only, so its imaginary part is zero). What the
 * getter returns is what the file holds, element by element, with the header of the block as its metadata; a capacity
 * below the block size is AIM_ERR_RANGE, an index outside the blocks AIM_ERR_RANGE, a missing density AIM_ERR_ARG.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_spinor.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#  include <process.h>
#  define AIM_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_TEST_PID() ((int)getpid())
#endif

static int expect(int cond, const char *msg)
{
    if (!cond) fprintf(stderr, "FAIL: %s\n", msg);
    return cond;
}

/* Insert `blocks` before the end-of-file tag of the WFX at path; returns 1 on success. */
static int insert_before_end(const char *path, const char *blocks)
{
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    char *text = (char *)malloc(1u << 16);
    if (!text) { fclose(f); return 0; }
    const size_t n = fread(text, 1u, (1u << 16) - 1u, f);
    fclose(f);
    text[n] = '\0';
    char *end = strstr(text, "<End of WFX File>");
    if (!end) { free(text); return 0; }
    *end = '\0';
    f = fopen(path, "wb");
    if (!f) { free(text); return 0; }
    const int ok = fputs(text, f) >= 0 && fputs(blocks, f) >= 0 && fputs("<End of WFX File>\n", f) >= 0;
    free(text);
    return fclose(f) == 0 && ok;
}

int main(void)
{
    char path[512], bare[512];
    snprintf(path, sizeof(path), "%s/freq_response_4c_%d.wfx", AIM_BINARY_DIR, AIM_TEST_PID());
    snprintf(bare, sizeof(bare), "%s/freq_response_4c_bare_%d.wfx", AIM_BINARY_DIR, AIM_TEST_PID());
    static const char blocks[] =
        "<Frequency Response 1-RDMs>\n<FRDM1 Block>\n MAGZ 0.05 0.0 1 2\n"
        " <Real Part>\n 0.25 0.5 -0.125 0.75\n </Real Part>\n <Imag Part>\n -0.5 0.0 0.0625 0.375\n </Imag Part>\n"
        "</FRDM1 Block>\n</Frequency Response 1-RDMs>\n"
        "<Frequency Response 2-RDMs>\n"
        "<FRDM2 Block>\n ZQUAD 0.0428 0.001 1 2\n"
        " <Real Part>\n 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16\n </Real Part>\n"
        " <Imag Part>\n -1 -2 -3 -4 -5 -6 -7 -8 -9 -10 -11 -12 -13 -14 -15 -16\n </Imag Part>\n</FRDM2 Block>\n"
        "<FRDM2 Block>\n XQUAD 0.1 0.0 0 1\n <Real Part>\n 0.5\n </Real Part>\n</FRDM2 Block>\n"
        "</Frequency Response 2-RDMs>\n";
    int rc_main = 1;
    aim_wfx_4c_density *d = NULL, *d_bare = NULL;
    if (!expect(aim_test_write_hydrogenic_spinor(path, 1.0, 1, 0.0) && aim_test_write_hydrogenic_spinor(bare, 1.0, 1, 0.0) &&
                insert_before_end(path, blocks), "write the spinor file with its response blocks, and the file without")) goto done;
    int32_t st = -1, st_bare = -1;
    d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
    d_bare = aim_wfx_4c_density_load_state(bare, 1, "CI_UNRELAXED", &st_bare);
    if (!expect(d != NULL && st == AIM_OK && d_bare != NULL && st_bare == AIM_OK, "load the two densities")) goto done;

    /* counts: one 1-RDM block and two 2-RDM blocks; none in the density without; a missing density is -1 */
    if (!expect(aim_wfx_4c_density_freq_response_1rdm_count(d) == 1 && aim_wfx_4c_density_freq_response_2rdm_count(d) == 2 &&
                aim_wfx_4c_density_freq_response_1rdm_count(d_bare) == 0 && aim_wfx_4c_density_freq_response_2rdm_count(d_bare) == 0 &&
                aim_wfx_4c_density_freq_response_1rdm_count(NULL) == -1 && aim_wfx_4c_density_freq_response_2rdm_count(NULL) == -1,
                "block counts: 1 and 2, 0 and 0 without blocks, -1 for no density")) goto done;

    /* the first 2-RDM block: the header as metadata, the 16 elements as written, real and imaginary */
    aim_freq_response_meta meta;
    double re[16], im[16];
    memset(&meta, 0, sizeof(meta));
    if (!expect(aim_wfx_4c_density_get_freq_response_2rdm(d, 0, &meta, 16, re, im) == AIM_OK && strcmp(meta.label, "ZQUAD") == 0 &&
                meta.block_index == 0 && meta.omega_au == 0.0428 && meta.damping_au == 0.001 && meta.is_4c == 1 && meta.dim == 2,
                "2-RDM block 0: label ZQUAD, omega 0.0428, damping 0.001, four-component, dimension 2")) goto done;
    {
        int ok = 1;
        for (int i = 0; i < 16; ++i) ok = ok && re[i] == (double)(i + 1) && im[i] == -(double)(i + 1);
        if (!expect(ok, "2-RDM block 0: the 16 real and 16 imaginary elements are the file's, in order")) goto done;
    }
    /* the second: one element, a real part only; the imaginary part is zero, the metadata its own */
    re[0] = im[0] = 7.0;
    memset(&meta, 0, sizeof(meta));
    if (!expect(aim_wfx_4c_density_get_freq_response_2rdm(d, 1, &meta, 1, re, im) == AIM_OK && strcmp(meta.label, "XQUAD") == 0 &&
                meta.block_index == 1 && meta.omega_au == 0.1 && meta.damping_au == 0.0 && meta.is_4c == 0 && meta.dim == 1 &&
                re[0] == 0.5 && im[0] == 0.0, "2-RDM block 1: one element, 0.5 with a zero imaginary part")) goto done;
    /* the metadata alone, the real part alone, and the same block through the 1-RDM getter of the same density */
    memset(&meta, 0, sizeof(meta));
    double only_re[16];
    if (!expect(aim_wfx_4c_density_get_freq_response_2rdm(d, 0, &meta, 0, NULL, NULL) == AIM_OK && meta.dim == 2 &&
                aim_wfx_4c_density_get_freq_response_2rdm(d, 0, NULL, 16, only_re, NULL) == AIM_OK && only_re[15] == 16.0 &&
                aim_wfx_4c_density_get_freq_response_1rdm(d, 0, &meta, 4, re, im) == AIM_OK && strcmp(meta.label, "MAGZ") == 0 &&
                re[0] == 0.25 && re[3] == 0.75 && im[0] == -0.5 && im[3] == 0.375 && meta.dim == 2,
                "metadata without values, values without metadata, and the 1-RDM block beside them")) goto done;

    /* the refusals */
    if (!expect(aim_wfx_4c_density_get_freq_response_2rdm(d, 0, &meta, 15, re, im) == AIM_ERR_RANGE &&
                aim_wfx_4c_density_get_freq_response_2rdm(d, 0, &meta, -1, re, im) == AIM_ERR_RANGE &&
                aim_wfx_4c_density_get_freq_response_1rdm(d, 0, &meta, 3, re, im) == AIM_ERR_RANGE,
                "a capacity below dim^4 (2-RDM) or dim^2 (1-RDM) is AIM_ERR_RANGE")) goto done;
    if (!expect(aim_wfx_4c_density_get_freq_response_2rdm(d, 2, &meta, 16, re, im) == AIM_ERR_RANGE &&
                aim_wfx_4c_density_get_freq_response_2rdm(d, -1, &meta, 16, re, im) == AIM_ERR_RANGE &&
                aim_wfx_4c_density_get_freq_response_2rdm(d_bare, 0, &meta, 16, re, im) == AIM_ERR_RANGE &&
                aim_wfx_4c_density_get_freq_response_2rdm(NULL, 0, &meta, 16, re, im) == AIM_ERR_ARG,
                "an index outside the blocks, and any index of a density without blocks, is AIM_ERR_RANGE; no density AIM_ERR_ARG")) goto done;

    printf("PASS: 4c frequency-response blocks: counts, the 2-RDM blocks element by element with their headers, and the refusals\n");
    rc_main = 0;
done:
    aim_wfx_4c_density_destroy(d);
    aim_wfx_4c_density_destroy(d_bare);
    remove(path);
    remove(bare);
    return rc_main;
}
