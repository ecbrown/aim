/*
 * test_wfx_layout.c -- a two-component spinor file is read in one layout by the converter and by the loaders
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Dalton's two-component Kramers-restricted GASSCF export (b2m_krgas) declares <Relativistic Hamiltonian> 2C-BP1E,
 * carries a <Quaternion Kramers Spinor Basis> of large-component spinors only (there are no small-component
 * functions, and no <Small Component Primitive Count>), and keeps the scalar projection of its state: orbitals,
 * occupations, 1-RDMs and active 2-RDMs. The loaders class such a file as not four-component (no small component and
 * a 2C label) and read its scalar projection, but aim_wfx_to_h5 sent every file with a quaternion spinor basis to the
 * four-component writer, which needs the small-component count and refused it with AIM_ERR_PARSE: aim convert and
 * aim run failed on a file aim inspect loaded (RELEASE_BLOCKERS B23). Dalton keeps its layout; aim now reads it one
 * way: a file is written in the spinor layout when it is four-component by the loaders' rule (small-component
 * functions, or a 4C label) and in the scalar layout otherwise, so the two-component file converts, its container
 * says it is not four-component, and it loads exactly as the file does.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_HAVE_HDF5
#  include <hdf5.h>
#endif

static int g_fail = 0;

#define CHECK(cond, ...)                                       \
    do {                                                       \
        if (!(cond)) {                                         \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            fprintf(stderr, __VA_ARGS__);                      \
            fputc('\n', stderr);                               \
            g_fail = 1;                                        \
        }                                                      \
    } while (0)

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    char *buf = (char *)calloc(1u << 20, 1u);
    const size_t n = buf ? fread(buf, 1u, (1u << 20) - 1u, fp) : 0;
    fclose(fp);
    if (!buf || n == 0) { free(buf); return NULL; }
    return buf;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fputs(text, fp);
    return fclose(fp) == 0;
}

#ifdef AIM_HAVE_HDF5
/* /system/<name> of an AIM-H5 container: the integer, or -1 when the container has none */
static int system_flag(const char *h5, const char *name)
{
    char dataset[128];
    snprintf(dataset, sizeof(dataset), "/system/%s", name);
    hid_t f = H5Fopen(h5, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) return -1;
    int32_t v = -1;
    hid_t d = H5Dopen2(f, dataset, H5P_DEFAULT);
    if (d >= 0) {
        if (H5Dread(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) < 0) v = -1;
        H5Dclose(d);
    }
    H5Fclose(f);
    return (int)v;
}
#endif

int main(void)
{
    char wfx[1024], h5[1024], wfx2[1024], h54[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_wfx_layout_2c.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_wfx_layout_2c.aimh5", AIM_BINARY_DIR);
    snprintf(wfx2, sizeof(wfx2), "%s/test_wfx_layout_2c_rt.wfx", AIM_BINARY_DIR);
    snprintf(h54, sizeof(h54), "%s/test_wfx_layout_4c.aimh5", AIM_BINARY_DIR);
    remove(h5);
    remove(h54);

    /* LiH with the blocks of a Dalton 2c Kramers-restricted export: label, Kramers mode, spinor count and the
     * quaternion spinor basis of large-component spinors */
    char *base = read_text(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx");
    CHECK(base != NULL, "read the LiH fixture");
    if (!base) return 1;
    char *end_tag = strstr(base, "<End of WFX File>");
    CHECK(end_tag != NULL, "the fixture ends with its tag");
    if (!end_tag) { free(base); return 1; }
    *end_tag = '\0';
    char *text = (char *)calloc(strlen(base) + 4096u, 1u);
    if (!text) { free(base); return 1; }
    strcpy(text, base);
    strcat(text,
           "<Relativistic Hamiltonian>\n 2C-BP1E   1.370359990840000E+002\n</Relativistic Hamiltonian>\n"
           "<Kramers Symmetry Mode>\n KR\n</Kramers Symmetry Mode>\n"
           "<Kramers Spinor Count>\n 2\n</Kramers Spinor Count>\n"
           "<Quaternion Kramers Spinor Basis>\n"
           "<Spinor Number>\n 1\n</Spinor Number>\n"
           "  1.0E+000  0.0E+000  0.0E+000  0.0E+000  0.0E+000  0.0E+000  1.0E+000  0.0E+000\n"
           "<Spinor Number>\n 2\n</Spinor Number>\n"
           "  0.0E+000  0.0E+000  1.0E+000  0.0E+000  1.0E+000  0.0E+000  0.0E+000  0.0E+000\n"
           "</Quaternion Kramers Spinor Basis>\n"
           "<End of WFX File>\n");
    free(base);
    CHECK(write_text(wfx, text), "write the two-component variant");
    free(text);

    /* the loaders: the scalar projection loads, and the file is not a four-component state */
    int32_t st = AIM_OK;
    aim_wfn *w = aim_wfn_load_file(wfx, NULL, NULL, NULL, &st);
    CHECK(w != NULL, "the scalar projection of the two-component file loads (%d)", (int)st);
    const double nelec = w ? aim_wfn_nelec(w) : -1.0;
    const int32_t nao = w ? aim_wfn_nao(w) : -1;
    aim_wfn_destroy(w);
    aim_wfx_4c_density *d4 = aim_wfx_4c_density_load_state(wfx, 1, "CI_UNRELAXED", &st);
    CHECK(d4 == NULL && st == AIM_ERR_UNSUPPORTED, "the four-component loader refuses it as unsupported (%d)", (int)st);
    aim_wfx_4c_density_destroy(d4);

    /* the converter reads it the same way: it converts (it failed with AIM_ERR_PARSE) ... */
    const int32_t rc = aim_wfx_to_h5(wfx, h5);
    if (rc == AIM_ERR_UNSUPPORTED) { remove(wfx); printf("PASS: wfx layout (no HDF5)\n"); return 0; }
    CHECK(rc == AIM_OK, "aim_wfx_to_h5 of the two-component file: %d (%s)", (int)rc, aim_last_error_detail());
#ifdef AIM_HAVE_HDF5
    /* ... and says it is not four-component */
    CHECK(system_flag(h5, "is_four_component") == 0, "the container is not four-component (%d)",
          system_flag(h5, "is_four_component"));
#endif
    /* the container loads as the file does */
    w = aim_wfn_load_file(h5, NULL, NULL, NULL, &st);
    CHECK(w != NULL && fabs(aim_wfn_nelec(w) - nelec) < 1e-12 && aim_wfn_nao(w) == nao,
          "the container loads as the file does (%d: %.6f electrons, %d functions, expected %.6f and %d)", (int)st,
          w ? aim_wfn_nelec(w) : -1.0, w ? (int)aim_wfn_nao(w) : -1, nelec, (int)nao);
    aim_wfn_destroy(w);
    /* and goes back to a WFX that loads */
    CHECK(aim_h5_to_wfx(h5, wfx2) == AIM_OK, "the container exports to WFX");
    w = aim_wfn_load_file(wfx2, NULL, NULL, NULL, &st);
    CHECK(w != NULL && fabs(aim_wfn_nelec(w) - nelec) < 1e-12, "the exported WFX loads (%d)", (int)st);
    aim_wfn_destroy(w);

    /* a four-component file still takes the spinor layout, and says so */
    const int32_t rc4 = aim_wfx_to_h5(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", h54);
    CHECK(rc4 == AIM_OK, "aim_wfx_to_h5 of the four-component fixture: %d", (int)rc4);
#ifdef AIM_HAVE_HDF5
    CHECK(system_flag(h54, "is_four_component") == 1 && system_flag(h54, "is_spinor") == 1,
          "the four-component container keeps the spinor layout (%d, %d)", system_flag(h54, "is_four_component"),
          system_flag(h54, "is_spinor"));
#endif

    remove(wfx);
    remove(wfx2);
    remove(h5);
    remove(h54);
    if (g_fail) return 1;
    printf("PASS: a two-component spinor file is read in one layout by the converter and the loaders\n");
    return 0;
}
