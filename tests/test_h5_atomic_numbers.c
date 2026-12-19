/*
 * test_h5_atomic_numbers.c -- /geometry/atomic_numbers of an .aimh5 is an integer from -118 to 118: the element number of
 * a centre (1 to 118), 0 for a ghost centre, a negative number for a point charge, which is how DIRAC writes the charge
 * of an embedding point in its WFX (-2, -1 in the NiO6 cluster export).
 *
 * The container is turned back into WFX text, which writes the block <Atomic Numbers> as integers. The conversion used
 * (int)floor(value + 0.5) on whatever the dataset held, which is undefined for NaN, infinities and values beyond the
 * range of int (UBSan aborts; a release build wrote -2147483648) and silently rounded 2.5 to 3. A dataset that is not
 * such an integer is now refused with AIM_ERR_PARSE by every entry that reads the container, and nothing is written.
 * The conversion into the container no longer records an out-of-range number either: a centre whose nuclear charge is
 * beyond 118 in magnitude (a hydrogen-like ion past Oganesson) is recorded as 0, so that the container aim writes
 * itself is always one it reads.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_SOURCE_DIR
#  error "AIM_SOURCE_DIR names the source tree (tests/data)"
#endif
#ifndef AIM_BINARY_DIR
#  error "AIM_BINARY_DIR names the scratch directory"
#endif

static int expect(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

#ifndef AIM_HAVE_HDF5

int main(void)
{
    /* Without HDF5 there is no container to read: the conversion says so cleanly */
    const char *wfx = AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx";
    const char *h5 = AIM_BINARY_DIR "/h5_atomic_numbers_none.aimh5";
    const char *back = AIM_BINARY_DIR "/h5_atomic_numbers_none.wfx";
    if (!expect(aim_wfx_to_h5(wfx, h5) == AIM_ERR_UNSUPPORTED && aim_h5_to_wfx(h5, back) == AIM_ERR_UNSUPPORTED,
                "a build without HDF5 reports AIM_ERR_UNSUPPORTED")) return 1;
    printf("PASS: test_h5_atomic_numbers (non-HDF5 build).\n");
    return 0;
}

#else /* AIM_HAVE_HDF5 */

#include <hdf5.h>

static int file_exists(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    fclose(fp);
    return 1;
}

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    size_t cap = 1u << 16, len = 0;
    char *buf = (char *)malloc(cap);
    while (buf) {
        size_t nr = fread(buf + len, 1u, cap - len - 1u, fp);
        len += nr;
        if (nr == 0 || ferror(fp)) break;
        if (len + 1u >= cap) {
            char *grown = (char *)realloc(buf, cap * 2u);
            if (!grown) { free(buf); buf = NULL; break; }
            buf = grown;
            cap *= 2u;
        }
    }
    fclose(fp);
    if (buf) buf[len] = '\0';
    return buf;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    size_t n = strlen(text);
    int ok = fwrite(text, 1u, n, fp) == n;
    return fclose(fp) == 0 && ok;
}

/* text with the body of <tag> ... </tag> replaced by body; NULL when the block is absent */
static char *replace_block_body(const char *text, const char *tag, const char *body)
{
    char open[128], close[128];
    (void)snprintf(open, sizeof(open), "<%s>", tag);
    (void)snprintf(close, sizeof(close), "</%s>", tag);
    const char *a = strstr(text, open);
    const char *b = a ? strstr(a, close) : NULL;
    if (!a || !b) return NULL;
    a += strlen(open);
    size_t head = (size_t)(a - text), tail = strlen(b);
    char *out = (char *)malloc(head + strlen(body) + tail + 1u);
    if (!out) return NULL;
    memcpy(out, text, head);
    memcpy(out + head, body, strlen(body));
    memcpy(out + head + strlen(body), b, tail + 1u);
    return out;
}

/* The integers of the <Atomic Numbers> block of a WFX file: how many, or -1 when it is absent or not integers */
static int atomic_numbers_of(const char *wfx_path, long *out, int cap)
{
    char *text = read_text(wfx_path);
    if (!text) return -1;
    const char *p = strstr(text, "<Atomic Numbers>");
    const char *end = p ? strstr(p, "</Atomic Numbers>") : NULL;
    int n = -1;
    if (p && end) {
        p += strlen("<Atomic Numbers>");
        n = 0;
        while (p < end) {
            char *next = NULL;
            long v = strtol(p, &next, 10);
            if (next == p) {
                while (p < end && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')) ++p;
                if (p < end) { n = -1; break; }
                break;
            }
            if (n < cap) out[n] = v;
            ++n;
            p = next;
        }
    }
    free(text);
    return n;
}

/* Overwrites element `index` of the float64 dataset /geometry/atomic_numbers */
static int poke_atomic_number(const char *h5_path, int index, double value)
{
    hid_t file = H5Fopen(h5_path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t dset = file >= 0 ? H5Dopen2(file, "/geometry/atomic_numbers", H5P_DEFAULT) : -1;
    hid_t space = dset >= 0 ? H5Dget_space(dset) : -1;
    hssize_t n = space >= 0 ? H5Sget_simple_extent_npoints(space) : -1;
    double buf[8];
    int ok = n > index && n <= 8 && H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    if (ok) {
        buf[index] = value;
        ok = H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    }
    if (space >= 0) H5Sclose(space);
    if (dset >= 0) H5Dclose(dset);
    if (file >= 0) H5Fclose(file);
    return ok;
}

/* One poisoned dataset element: a value that is not an element number must be refused by both entries that read the
 * container, and the conversion must leave no output behind; an element number must convert as before */
static int check_poison(const char *wfx, const char *h5, const char *back, int index, double value,
                        int accepted, const long *expected_numbers)
{
    char msg[256];
    (void)remove(h5);
    (void)remove(back);
    (void)snprintf(msg, sizeof(msg), "convert %s to a container", wfx);
    int ok = expect(aim_wfx_to_h5(wfx, h5) == AIM_OK, msg);
    (void)snprintf(msg, sizeof(msg), "poke atomic_numbers[%d] = %.17g", index, value);
    ok = ok && expect(poke_atomic_number(h5, index, value), msg);
    if (!ok) return 0;

    int32_t rc = aim_h5_to_wfx(h5, back);
    char detail_convert[512], detail_load[512];
    (void)snprintf(detail_convert, sizeof(detail_convert), "%s", aim_last_error_detail());
    int32_t status = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_file(h5, NULL, NULL, NULL, &status);
    (void)snprintf(detail_load, sizeof(detail_load), "%s", aim_last_error_detail());
    if (accepted) {
        long got[8] = {0};
        int n = atomic_numbers_of(back, got, 8);
        (void)snprintf(msg, sizeof(msg), "atomic_numbers[%d] = %.17g is an integer from -118 to 118 and converts (status %d)",
                       index, value, (int)rc);
        ok = expect(rc == AIM_OK, msg);
        (void)snprintf(msg, sizeof(msg), "atomic_numbers[%d] = %.17g loads as a wavefunction (status %d)",
                       index, value, (int)status);
        ok = expect(wfn != NULL && status == AIM_OK, msg) && ok;
        (void)snprintf(msg, sizeof(msg), "atomic_numbers[%d] = %.17g is written as the integer %ld", index, value,
                       expected_numbers[index]);
        ok = expect(n == 2 && got[0] == expected_numbers[0] && got[1] == expected_numbers[1], msg) && ok;
    } else {
        (void)snprintf(msg, sizeof(msg), "atomic_numbers[%d] = %.17g is refused by aim_h5_to_wfx with AIM_ERR_PARSE "
                       "(status %d)", index, value, (int)rc);
        ok = expect(rc == AIM_ERR_PARSE, msg);
        (void)snprintf(msg, sizeof(msg), "atomic_numbers[%d] = %.17g leaves no WFX behind", index, value);
        ok = expect(!file_exists(back), msg) && ok;
        (void)snprintf(msg, sizeof(msg), "atomic_numbers[%d] = %.17g is refused by aim_wfn_load_file with "
                       "AIM_ERR_PARSE (status %d)", index, value, (int)status);
        ok = expect(wfn == NULL && status == AIM_ERR_PARSE, msg) && ok;
        /* both entries name the element of the dataset and its value, as "/geometry/atomic_numbers[1] = 2.5 is not an
         * integer from -118 to 118" */
        char want_head[64];
        (void)snprintf(want_head, sizeof(want_head), "/geometry/atomic_numbers[%d] = ", index);
        (void)snprintf(msg, sizeof(msg), "atomic_numbers[%d] = %.17g: aim_h5_to_wfx says \"%.100s\"", index, value,
                       detail_convert);
        ok = expect(strncmp(detail_convert, want_head, strlen(want_head)) == 0 &&
                        strstr(detail_convert, " is not an integer from -118 to 118") != NULL,
                    msg) && ok;
        (void)snprintf(msg, sizeof(msg), "atomic_numbers[%d] = %.17g: aim_wfn_load_file says \"%.100s\"", index, value,
                       detail_load);
        ok = expect(strncmp(detail_load, want_head, strlen(want_head)) == 0 &&
                        strstr(detail_load, " is not an integer from -118 to 118") != NULL,
                    msg) && ok;
    }
    aim_wfn_destroy(wfn);
    (void)remove(h5);
    (void)remove(back);
    return ok;
}

/* A WFX without <Atomic Numbers> whose nuclear charges are `charges` (the text of the block): converted into a
 * container and back, the block that comes out must hold the expected element numbers, and nothing may be refused */
static int check_fallback(const char *base_text, const char *charges, long expect0, long expect1)
{
    const char *wfx = AIM_BINARY_DIR "/h5_atomic_numbers_charges.wfx";
    const char *h5 = AIM_BINARY_DIR "/h5_atomic_numbers_charges.aimh5";
    const char *back = AIM_BINARY_DIR "/h5_atomic_numbers_charges_back.wfx";
    char body[128], msg[256];
    (void)snprintf(body, sizeof(body), "\n %s\n", charges);
    char *text = replace_block_body(base_text, "Nuclear Charges", body);
    int ok = text != NULL && write_text(wfx, text);
    free(text);
    (void)remove(h5);
    (void)remove(back);
    (void)snprintf(msg, sizeof(msg), "write the WFX with nuclear charges %s", charges);
    ok = expect(ok, msg);
    (void)snprintf(msg, sizeof(msg), "convert the WFX with nuclear charges %s", charges);
    ok = ok && expect(aim_wfx_to_h5(wfx, h5) == AIM_OK, msg);
    int32_t rc = ok ? aim_h5_to_wfx(h5, back) : AIM_ERR_ARG;
    long got[8] = {0};
    int n = ok ? atomic_numbers_of(back, got, 8) : -1;
    (void)snprintf(msg, sizeof(msg), "the container written from nuclear charges %s reads back (status %d)", charges, (int)rc);
    ok = ok && expect(rc == AIM_OK, msg);
    (void)snprintf(msg, sizeof(msg), "nuclear charges %s are recorded as the element numbers %ld %ld (read %ld %ld)",
                   charges, expect0, expect1, n == 2 ? got[0] : -1L, n == 2 ? got[1] : -1L);
    ok = ok && expect(n == 2 && got[0] == expect0 && got[1] == expect1, msg);
    (void)remove(wfx);
    (void)remove(h5);
    (void)remove(back);
    return ok;
}

int main(void)
{
    const char *wfx = AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx";
    const char *h5 = AIM_BINARY_DIR "/h5_atomic_numbers.aimh5";
    const char *back = AIM_BINARY_DIR "/h5_atomic_numbers.wfx";

    /* the intact container: Li and H, written as 3 and 1 */
    (void)remove(h5);
    (void)remove(back);
    long got[8] = {0};
    int ok = expect(aim_wfx_to_h5(wfx, h5) == AIM_OK && aim_h5_to_wfx(h5, back) == AIM_OK,
                    "convert LiH to a container and back");
    int n = ok ? atomic_numbers_of(back, got, 8) : -1;
    ok = ok && expect(n == 2 && got[0] == 3 && got[1] == 1, "the intact container writes the element numbers 3 and 1");
    (void)remove(h5);
    (void)remove(back);

    /* not an integer from -118 to 118: not finite, beyond int, beyond 118 in magnitude, fractional */
    static const struct { int index; double value; } refused[] = {
        {0, NAN}, {1, NAN}, {0, INFINITY}, {1, -INFINITY}, {0, 1e300}, {1, -1e300},
        {0, 2147483648.0}, {1, 4294967296.0}, {0, -2147483649.0}, {1, 2.5}, {0, 0.5}, {1, -2.5}, {0, 118.5},
        {1, 119.0}, {0, 1000.0}, {1, -119.0}, {0, -1000.0}};
    for (size_t i = 0; i < sizeof(refused) / sizeof(refused[0]); ++i)
        ok = check_poison(wfx, h5, back, refused[i].index, refused[i].value, 0, NULL) && ok;

    /* element numbers, a ghost centre, the last element, point charges as DIRAC writes them, and an integer with noise */
    static const long keep0[2] = {0, 1}, keep1[2] = {3, 118}, keep2[2] = {3, 1}, keep3[2] = {-1, 1}, keep4[2] = {3, -2},
                      keep5[2] = {-118, 1};
    ok = check_poison(wfx, h5, back, 0, 0.0, 1, keep0) && ok;
    ok = check_poison(wfx, h5, back, 1, 118.0, 1, keep1) && ok;
    ok = check_poison(wfx, h5, back, 0, 3.0 + 1e-9, 1, keep2) && ok;
    ok = check_poison(wfx, h5, back, 0, -1.0, 1, keep3) && ok;
    ok = check_poison(wfx, h5, back, 1, -2.0, 1, keep4) && ok;
    ok = check_poison(wfx, h5, back, 0, -118.0, 1, keep5) && ok;

    /* a container written from a WFX without <Atomic Numbers> never holds a number it will not read back: a charge is
     * recorded as the nearest integer, and as 0 (not an element) when that is beyond 118 in magnitude */
    char *base_text = read_text(wfx);
    if (expect(base_text != NULL, "read the LiH fixture")) {
        ok = check_fallback(base_text, "-0.8 137.0", -1, 0) && ok;
        ok = check_fallback(base_text, "-2.0 -300.0", -2, 0) && ok;
        ok = check_fallback(base_text, "0.4 2.6", 0, 3) && ok;
        ok = check_fallback(base_text, "3.0 1.0", 3, 1) && ok;
    } else {
        ok = 0;
    }
    free(base_text);

    if (!ok) return 1;
    printf("PASS: test_h5_atomic_numbers (atomic numbers of a container: element numbers or refused).\n");
    return 0;
}

#endif /* AIM_HAVE_HDF5 */
