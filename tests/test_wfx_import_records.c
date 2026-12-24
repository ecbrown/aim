/*
 * test_wfx_import_records.c -- two records of a ChronusQ WFX that the import to AIM-H5 has to keep (1.1.1)
 *
 *   1. The velocities of the nuclei. The record of the format is <Nuclear Velocities>; ChronusQ writes the same array as
 *      <Nuclear Velocities AU>. Either is read, by the loader and by the import, scalar and spinor files alike; a file that
 *      holds both holds the array twice and the two must agree number for number; a block with the wrong count, or one that
 *      is not closed, is refused. The import writes /geometry/nuclear_velocities_au, and a WFX written back from the
 *      container has the standard tag.
 *   2. <AIM Active 2-RDM Provenance>: whether the rest of the space is reconstructed exactly. The import writes the datasets
 *      that ChronusQ's own AIM-H5 export has beside its pair tensors (state_id, basis_scope, basis_scope_by_block,
 *      full_space_reconstruction_supported), with the state of each block read from the rank-two RDM_BLOCK link of the catalog.
 *      A file without the record gets no dataset (never a 0), a record that cannot be read refuses the import, the scalar
 *      image of a spinor state carries none of its own, and the record survives the round trip to a WFX and back.
 *   2b. The blocks of the frequency-dependent response densities (<Frequency Response 1-RDMs> and 2-RDMs): a container that holds
 *      them is written back to a WFX that loads, with the label first in the header line of each block as the parser reads it,
 *      and the container made from that WFX holds the same blocks.
 *   3. <AIM Species Active Spaces>: the active space of the electrons and of each quantum species (HOST_SYNC_SPEC.md). The
 *      import writes /system/species_active_spaces, a WFX written back from the container has the record again, a file
 *      without it gets no group, and a record that contradicts the file (a symbol that no species has, a particle count that
 *      is not the state's, numbers out of range, a symbol twice, an unclosed record) refuses the import.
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

#ifdef AIM_HAVE_HDF5
#  include <hdf5.h>
#endif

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

static char *read_all(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long n = ftell(fp);
    if (n < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char *s = (char *)calloc((size_t)n + 1u, 1u);
    if (s && fread(s, 1u, (size_t)n, fp) != (size_t)n) { free(s); s = NULL; }
    fclose(fp);
    return s;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    size_t n = strlen(text);
    int ok = fwrite(text, 1u, n, fp) == n;
    return fclose(fp) == 0 && ok;
}

/* text with `add` put before the first `marker` (the end of the file when there is none) */
static char *with_before(const char *text, const char *marker, const char *add)
{
    const char *at = strstr(text, marker);
    size_t head = at ? (size_t)(at - text) : strlen(text);
    char *out = (char *)malloc(strlen(text) + strlen(add) + 1u);
    if (!out) return NULL;
    memcpy(out, text, head);
    strcpy(out + head, add);
    strcpy(out + head + strlen(add), text + head);
    return out;
}

#ifdef AIM_HAVE_HDF5
/* text with the first `from` replaced by `to` (NULL when `from` does not occur) */
static char *with_replaced(const char *text, const char *from, const char *to)
{
    const char *at = strstr(text, from);
    if (!at) return NULL;
    char *out = (char *)malloc(strlen(text) + strlen(to) + 1u);
    if (!out) return NULL;
    size_t head = (size_t)(at - text);
    memcpy(out, text, head);
    strcpy(out + head, to);
    strcpy(out + head + strlen(to), at + strlen(from));
    return out;
}

/* text without the block that starts at `open` and ends after the first `close` (NULL when it does not occur) */
static char *without_block(const char *text, const char *open, const char *close)
{
    const char *a = strstr(text, open);
    const char *b = a ? strstr(a, close) : NULL;
    if (!a || !b) return NULL;
    b += strlen(close);
    char *out = (char *)malloc(strlen(text) + 1u);
    if (!out) return NULL;
    size_t head = (size_t)(a - text);
    memcpy(out, text, head);
    strcpy(out + head, b);
    return out;
}

static int file_has(const char *path, const char *needle)
{
    char *t = read_all(path);
    int found = t && strstr(t, needle) != NULL;
    free(t);
    return found;
}
#endif

/* the velocities of the nuclei of a file that loads (n numbers); 0 when it does not load or has none */
static int load_velocities(const char *path, double *vel, size_t n, int32_t *status)
{
    int32_t fmt = 0, perm = 0, st = AIM_OK;
    double ortho = 0.0;
    aim_wfn *w = aim_wfn_load_file(path, &fmt, &ortho, &perm, &st);
    if (status) *status = st;
    if (!w) return 0;
    aim_wfx_frame_meta meta;
    memset(&meta, 0, sizeof(meta));
    int has = aim_wfn_get_frame_meta(w, &meta, vel) == AIM_OK && meta.has_nuclear_velocities && aim_wfn_natoms(w) * 3 == (int32_t)n;
    aim_wfn_destroy(w);
    return has;
}

#ifdef AIM_HAVE_HDF5
/* the elements of an integer dataset as long long: their number, -1 when the dataset is not there or is not integer data */
static long read_ints(const char *h5, const char *dataset, long long *out, size_t cap)
{
    hid_t f = H5Fopen(h5, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) return -1;
    hid_t d = H5Dopen2(f, dataset, H5P_DEFAULT);
    long n = -1;
    if (d >= 0) {
        hid_t sp = H5Dget_space(d);
        hid_t ty = H5Dget_type(d);
        hssize_t cnt = sp >= 0 ? H5Sget_simple_extent_npoints(sp) : -1;
        if (cnt >= 0 && (size_t)cnt <= cap && H5Tget_class(ty) == H5T_INTEGER &&
            H5Dread(d, H5T_NATIVE_LLONG, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0) n = (long)cnt;
        if (ty >= 0) H5Tclose(ty);
        if (sp >= 0) H5Sclose(sp);
        H5Dclose(d);
    }
    H5Fclose(f);
    return n;
}

static long read_reals(const char *h5, const char *dataset, double *out, size_t cap)
{
    hid_t f = H5Fopen(h5, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) return -1;
    hid_t d = H5Dopen2(f, dataset, H5P_DEFAULT);
    long n = -1;
    if (d >= 0) {
        hid_t sp = H5Dget_space(d);
        hssize_t cnt = sp >= 0 ? H5Sget_simple_extent_npoints(sp) : -1;
        if (cnt >= 0 && (size_t)cnt <= cap && H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0)
            n = (long)cnt;
        if (sp >= 0) H5Sclose(sp);
        H5Dclose(d);
    }
    H5Fclose(f);
    return n;
}

/* one pair group of a container: the number of blocks and the flags and states of them (-1: no such dataset) */
typedef struct pair_view {
    long n_flags, n_states;
    long long flags[8], states[8];
} pair_view;

static void view_pair_group(const char *h5, const char *group, pair_view *v)
{
    char path[160];
    memset(v, 0, sizeof(*v));
    (void)snprintf(path, sizeof(path), "%s/full_space_reconstruction_supported", group);
    v->n_flags = read_ints(h5, path, v->flags, 8u);
    (void)snprintf(path, sizeof(path), "%s/state_id", group);
    v->n_states = read_ints(h5, path, v->states, 8u);
}
#endif

/* ---- 1. the velocities of the nuclei ---------------------------------------------------------------------------------- */

static void test_velocities(void)
{
    const char *scalar_src = AIM_SOURCE_DIR "/tests/data/he2_8bohr_631g.wfx"; /* two nuclei, a scalar file */
    const char *spinor_src = AIM_SOURCE_DIR "/tests/data/cas_be_2c_swap_sto3g.wfx"; /* one nucleus, ChronusQ's spinor layout */
    const char *std = "<Nuclear Velocities>\n 1.0e-3 -2.0e-3 3.0e-3 4.0e-3 5.0e-3 -6.0e-3\n</Nuclear Velocities>\n";
    const char *au = "<Nuclear Velocities AU>\n 1.0e-3 -2.0e-3 3.0e-3 4.0e-3 5.0e-3 -6.0e-3\n</Nuclear Velocities AU>\n";
    const char *au_other = "<Nuclear Velocities AU>\n 1.0e-3 -2.0e-3 3.0e-3 4.0e-3 5.0e-3 -7.0e-3\n</Nuclear Velocities AU>\n";
    const char *au_short = "<Nuclear Velocities AU>\n 1.0e-3 -2.0e-3 3.0e-3 4.0e-3 5.0e-3\n</Nuclear Velocities AU>\n";
    const char *au_open = "<Nuclear Velocities AU>\n 1.0e-3 -2.0e-3 3.0e-3 4.0e-3 5.0e-3 -6.0e-3\n";
    const double want[6] = {1.0e-3, -2.0e-3, 3.0e-3, 4.0e-3, 5.0e-3, -6.0e-3};
    const char *marker = "<End of WFX File>";
    char *base = read_all(scalar_src);
    CHECK(base != NULL, "read the scalar fixture");
    if (!base) return;

    char path[1024];
    (void)snprintf(path, sizeof(path), "%s/test_wfx_import_records_vel.wfx", AIM_BINARY_DIR);
    double vel[6];
    int32_t st = AIM_OK;

    /* the file as it is has none: no record is not a zero velocity */
    CHECK(!load_velocities(scalar_src, vel, 6u, &st) && st == AIM_OK, "a file without velocities has none");

    /* the standard tag, ChronusQ's tag, and both with one array */
    const char *good[3][2] = {{"standard tag", std}, {"<Nuclear Velocities AU>", au}, {"both tags, one array", NULL}};
    for (int c = 0; c < 3; ++c) {
        char *both = NULL, *text = NULL;
        if (c == 2) {
            both = (char *)malloc(strlen(std) + strlen(au) + 1u);
            if (both) { strcpy(both, std); strcat(both, au); }
            text = with_before(base, marker, both);
        } else {
            text = with_before(base, marker, good[c][1]);
        }
        CHECK(text && write_text(path, text), "write the %s file", good[c][0]);
        memset(vel, 0, sizeof(vel));
        int has = load_velocities(path, vel, 6u, &st);
        int same = has;
        for (int k = 0; same && k < 6; ++k) same = vel[k] == want[k];
        CHECK(has && same && st == AIM_OK, "the loader reads the velocities of the %s file", good[c][0]);
        free(both);
        free(text);
    }

    /* two records that differ, a wrong count, a block that is not closed: refused, never half read */
    const char *bad[3][2] = {{"two records that differ", NULL}, {"a block of five numbers", au_short}, {"an unclosed block", au_open}};
    for (int c = 0; c < 3; ++c) {
        char *both = NULL, *text = NULL;
        if (c == 0) {
            both = (char *)malloc(strlen(std) + strlen(au_other) + 1u);
            if (both) { strcpy(both, std); strcat(both, au_other); }
            text = with_before(base, marker, both);
        } else {
            text = with_before(base, marker, bad[c][1]);
        }
        CHECK(text && write_text(path, text), "write the file with %s", bad[c][0]);
        int32_t fmt = 0, perm = 0;
        double ortho = 0.0;
        st = AIM_OK;
        aim_wfn *w = aim_wfn_load_file(path, &fmt, &ortho, &perm, &st);
        CHECK(w == NULL && st == AIM_ERR_PARSE, "a file with %s is refused with AIM_ERR_PARSE (status %d)", bad[c][0], (int)st);
        if (w) aim_wfn_destroy(w);
        free(both);
        free(text);
    }

    /* a trajectory: the velocities of a frame replace the shared ones, whichever spelling the frame and the shared part have (a
     * frame that spells them otherwise is no second record), and a frame without them keeps the shared ones */
    {
        const char *frames_open = "<Time-Dependent Wavefunction Frames>\n<Number of Frames>\n 2\n</Number of Frames>\n"
                                  "<Frame>\n<Time Step Index>\n 0\n</Time Step Index>\n</Frame>\n"
                                  "<Frame>\n<Time Step Index>\n 4\n</Time Step Index>\n";
        const char *frames_close = "</Frame>\n</Time-Dependent Wavefunction Frames>\n";
        const char *frame_std = "<Nuclear Velocities>\n 7.0e-3 8.0e-3 9.0e-3 1.0e-2 1.1e-2 1.2e-2\n</Nuclear Velocities>\n";
        const char *frame_au = "<Nuclear Velocities AU>\n 7.0e-3 8.0e-3 9.0e-3 1.0e-2 1.1e-2 1.2e-2\n</Nuclear Velocities AU>\n";
        const char *shared[2] = {std, au};
        const char *frame[2] = {frame_std, frame_au};
        const char *name[2] = {"standard", "<Nuclear Velocities AU>"};
        const double later[6] = {7.0e-3, 8.0e-3, 9.0e-3, 1.0e-2, 1.1e-2, 1.2e-2};
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                size_t cap = strlen(shared[a]) + strlen(frames_open) + strlen(frame[b]) + strlen(frames_close) + 1u;
                char *tail = (char *)malloc(cap);
                if (tail) {
                    (void)snprintf(tail, cap, "%s%s%s%s", shared[a], frames_open, frame[b], frames_close);
                }
                char *text = tail ? with_before(base, marker, tail) : NULL;
                CHECK(text && write_text(path, text), "write the trajectory with the shared %s tag and a frame with the %s tag", name[a], name[b]);
                for (int32_t f = 0; f < 2; ++f) {
                    aim_wfx_frame_meta fm;
                    memset(&fm, 0, sizeof(fm));
                    st = AIM_OK;
                    aim_wfn *w = aim_wfx_load_frame(path, f, &fm, &st);
                    double fv[6] = {0};
                    int ok = w && aim_wfn_get_frame_meta(w, &fm, fv) == AIM_OK && fm.has_nuclear_velocities;
                    const double *want_f = f == 0 ? want : later;
                    for (int k = 0; ok && k < 6; ++k) ok = fv[k] == want_f[k];
                    CHECK(ok, "frame %d of a trajectory with the shared %s tag and a frame with the %s tag has its own velocities (status %d)", (int)f,
                          name[a], name[b], (int)st);
                    if (w) aim_wfn_destroy(w);
                }
                free(text);
                free(tail);
            }
        }
    }

#ifdef AIM_HAVE_HDF5
    /* the import: /geometry/nuclear_velocities_au, from either tag; a WFX written back has the standard one */
    char h5[1024], back[1024];
    (void)snprintf(h5, sizeof(h5), "%s/test_wfx_import_records_vel.aimh5", AIM_BINARY_DIR);
    (void)snprintf(back, sizeof(back), "%s/test_wfx_import_records_vel_back.wfx", AIM_BINARY_DIR);
    char *text = with_before(base, marker, au);
    CHECK(text && write_text(path, text), "write the <Nuclear Velocities AU> file for the import");
    (void)remove(h5);
    CHECK(aim_wfx_to_h5(path, h5) == AIM_OK, "the import of a file with <Nuclear Velocities AU> succeeds");
    double got[6] = {0};
    CHECK(read_reals(h5, "/geometry/nuclear_velocities_au", got, 6u) == 6 && memcmp(got, want, sizeof(want)) == 0,
          "the container holds the velocities of <Nuclear Velocities AU>");
    memset(vel, 0, sizeof(vel));
    CHECK(load_velocities(h5, vel, 6u, &st) && memcmp(vel, want, sizeof(want)) == 0, "the container loads with its velocities");
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK && file_has(back, "<Nuclear Velocities>") && !file_has(back, "<Nuclear Velocities AU>"),
          "a WFX written back from the container has the standard tag, once");
    memset(vel, 0, sizeof(vel));
    CHECK(load_velocities(back, vel, 6u, &st) && memcmp(vel, want, sizeof(want)) == 0, "the written-back WFX loads with its velocities");
    free(text);

    /* a spinor file in the layout of the host */
    char *sp_base = read_all(spinor_src);
    CHECK(sp_base != NULL, "read the spinor fixture");
    if (sp_base) {
        const char *au3 = "<Nuclear Velocities AU>\n 2.0e-4 -3.0e-4 5.0e-4\n</Nuclear Velocities AU>\n";
        char *sp_text = with_before(sp_base, marker, au3);
        CHECK(sp_text && write_text(path, sp_text), "write the spinor file with <Nuclear Velocities AU>");
        (void)remove(h5);
        CHECK(aim_wfx_to_h5(path, h5) == AIM_OK, "the import of a spinor file with <Nuclear Velocities AU> succeeds");
        const double want3[3] = {2.0e-4, -3.0e-4, 5.0e-4};
        memset(got, 0, sizeof(got));
        CHECK(read_reals(h5, "/geometry/nuclear_velocities_au", got, 3u) == 3 && memcmp(got, want3, sizeof(want3)) == 0,
              "the container of a spinor file holds the velocities of <Nuclear Velocities AU>");
        free(sp_text);
        free(sp_base);
    }
    (void)remove(h5);
    (void)remove(back);
#else
    (void)spinor_src;
#endif
    (void)remove(path);
    free(base);
}

/* ---- 2. <AIM Active 2-RDM Provenance> ----------------------------------------------------------------------------------- */

#ifdef AIM_HAVE_HDF5
static int import_text(const char *text, const char *wfx_path, const char *h5_path)
{
    (void)remove(h5_path);
    return write_text(wfx_path, text) && aim_wfx_to_h5(wfx_path, h5_path) == AIM_OK;
}

static void test_provenance(void)
{
    const char *spinor_src = AIM_SOURCE_DIR "/tests/data/cas_be_2c_swap_sto3g.wfx"; /* a real ChronusQ export, flag 1, one block */
    const char *scalar_src = AIM_SOURCE_DIR "/tests/data/cc_rhf_h2_631g_ccsd_pair.wfx"; /* scalar active pair, scope full_space */
    const char *image_src = AIM_SOURCE_DIR "/tests/data/cc_ghf_h2_631g_ccsd_pair.wfx"; /* a spinor pair and its scalar image */
    const char *flag1 = "<full_space_reconstruction_supported>\n 1\n";
    const char *flag0 = "<full_space_reconstruction_supported>\n 0\n";
    const char *flag2 = "<full_space_reconstruction_supported>\n 2\n";
    const char *open_tag = "<AIM Active 2-RDM Provenance>";
    const char *close_tag = "</AIM Active 2-RDM Provenance>\n";
    const char *spinor = "/rdm/kramers_active_2rdm";
    const char *scalar = "/rdm/active_2rdm";
    char wfx[1024], h5[1024], back[1024], h5b[1024];
    (void)snprintf(wfx, sizeof(wfx), "%s/test_wfx_import_records_prov.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5, sizeof(h5), "%s/test_wfx_import_records_prov.aimh5", AIM_BINARY_DIR);
    (void)snprintf(back, sizeof(back), "%s/test_wfx_import_records_prov_back.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5b, sizeof(h5b), "%s/test_wfx_import_records_prov_back.aimh5", AIM_BINARY_DIR);

    char *be = read_all(spinor_src);
    CHECK(be != NULL && strstr(be, flag1) != NULL, "the spinor fixture states the flag 1");
    if (!be) return;
    pair_view v;

    /* the record as the host wrote it: flag 1, the state of the block from the catalog */
    CHECK(import_text(be, wfx, h5), "import the spinor fixture");
    view_pair_group(h5, spinor, &v);
    CHECK(v.n_flags == 1 && v.flags[0] == 1, "flag 1 of the one block (%ld values, first %lld)", v.n_flags, v.flags[0]);
    CHECK(v.n_states == 1 && v.states[0] == 0, "the block belongs to state 0 of the catalog (%ld values, first %lld)", v.n_states, v.states[0]);

    /* the round trip: the record is in the WFX written back, and in the container made from that WFX */
    (void)remove(back);
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK && file_has(back, "<AIM Active 2-RDM Provenance>") &&
          file_has(back, "<basis_scope>\n active_space\n</basis_scope>") && file_has(back, flag1),
          "a WFX written back from the container carries the record (scope active_space, flag 1)");
    char *back_text = read_all(back);
    CHECK(back_text != NULL && import_text(back_text, wfx, h5b), "import the WFX written back");
    view_pair_group(h5b, spinor, &v);
    CHECK(v.n_flags == 1 && v.flags[0] == 1 && v.n_states == 1 && v.states[0] == 0,
          "the container of the written-back WFX holds the same flag and state");
    free(back_text);

    /* flag 0: reconstruction not established; the container says so, and so does the WFX written back */
    char *text = with_replaced(be, flag1, flag0);
    CHECK(text && import_text(text, wfx, h5), "import the spinor fixture with the flag 0");
    view_pair_group(h5, spinor, &v);
    CHECK(v.n_flags == 1 && v.flags[0] == 0, "flag 0 is written as 0 (%ld values, first %lld)", v.n_flags, v.flags[0]);
    (void)remove(back);
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK && file_has(back, flag0), "the WFX written back keeps the flag 0");
    free(text);

    /* no record: no dataset, never a 0 */
    text = without_block(be, open_tag, close_tag);
    CHECK(text && import_text(text, wfx, h5), "import the spinor fixture without the record");
    view_pair_group(h5, spinor, &v);
    CHECK(v.n_flags == -1 && v.n_states == -1, "a file without the record has neither the flag nor the state of its block");
    (void)remove(back);
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK && !file_has(back, open_tag), "the WFX written back does not invent the record");
    free(text);

    /* a record that cannot be read refuses the import: a flag that is 0 or 1 only, a closed record, a scope */
    text = with_replaced(be, flag1, flag2);
    (void)remove(h5);
    CHECK(text && write_text(wfx, text) && aim_wfx_to_h5(wfx, h5) != AIM_OK, "a flag of 2 refuses the import");
    free(text);
    {
        char *cut = with_replaced(be, "</AIM Active 2-RDM Provenance>", "");
        (void)remove(h5);
        CHECK(cut && write_text(wfx, cut) && aim_wfx_to_h5(wfx, h5) != AIM_OK, "a record that is not closed refuses the import");
        free(cut);
        cut = with_replaced(be, "<basis_scope>\n active_space\n</basis_scope>\n", "");
        (void)remove(h5);
        CHECK(cut && write_text(wfx, cut) && aim_wfx_to_h5(wfx, h5) != AIM_OK, "a record without its scope refuses the import");
        free(cut);
    }

    /* the record is read once for the whole file: one that cannot be read refuses the import where there is no pair block too, and
     * one that can be read is no reason for a dataset where there is nothing to describe */
    {
        char *he2 = read_all(AIM_SOURCE_DIR "/tests/data/he2_8bohr_631g.wfx");
        const char *bad_record = "<AIM Active 2-RDM Provenance>\n<basis_scope>\n active_space\n</basis_scope>\n"
                                 "<full_space_reconstruction_supported>\n 2\n</full_space_reconstruction_supported>\n"
                                 "</AIM Active 2-RDM Provenance>\n";
        const char *good_record = "<AIM Active 2-RDM Provenance>\n<basis_scope>\n active_space\n</basis_scope>\n"
                                  "<full_space_reconstruction_supported>\n 1\n</full_space_reconstruction_supported>\n"
                                  "</AIM Active 2-RDM Provenance>\n";
        char *bare = he2 ? with_before(he2, "<End of WFX File>", bad_record) : NULL;
        (void)remove(h5);
        CHECK(bare && write_text(wfx, bare) && aim_wfx_to_h5(wfx, h5) != AIM_OK, "a flag of 2 refuses the import of a file with no pair block");
        free(bare);
        bare = he2 ? with_before(he2, "<End of WFX File>", good_record) : NULL;
        CHECK(bare && import_text(bare, wfx, h5), "a readable record in a file with no pair block is imported");
        view_pair_group(h5, scalar, &v);
        CHECK(v.n_flags == -1 && v.n_states == -1, "and writes no flag of a pair block that is not there");
        free(bare);
        free(he2);
    }

    /* the record twice is two statements of one fact: refused, never read as its first copy */
    {
        const char *rec = strstr(be, open_tag);
        const char *rec_end = rec ? strstr(rec, close_tag) : NULL;
        char *twice = NULL;
        if (rec && rec_end) {
            size_t rec_len = (size_t)(rec_end - rec) + strlen(close_tag);
            char *copy = (char *)malloc(rec_len + 1u);
            if (copy) {
                memcpy(copy, rec, rec_len);
                copy[rec_len] = '\0';
                twice = with_before(be, "<End of WFX File>", copy);
                free(copy);
            }
        }
        (void)remove(h5);
        CHECK(twice && write_text(wfx, twice) && aim_wfx_to_h5(wfx, h5) != AIM_OK, "a file with the record twice refuses the import");
        int32_t fmt = 0, perm = 0, st = AIM_OK;
        double ortho = 0.0;
        aim_wfn *w = twice ? aim_wfn_load_file(wfx, &fmt, &ortho, &perm, &st) : NULL;
        CHECK(w == NULL && st == AIM_ERR_PARSE, "a file with the record twice is refused by the loader (status %d)", (int)st);
        if (w) aim_wfn_destroy(w);
        free(twice);
    }

    /* the scalar pair of a coupled-cluster state: the group of the scalar blocks, scope full_space, the state of the catalog */
    char *sc = read_all(scalar_src);
    CHECK(sc != NULL && import_text(sc, wfx, h5), "import the scalar coupled-cluster pair fixture");
    view_pair_group(h5, scalar, &v);
    CHECK(v.n_flags == 1 && v.flags[0] == 1 && v.n_states == 1 && v.states[0] == 0,
          "the scalar pair group holds flag 1 and state 0 (%ld, %ld)", v.n_flags, v.n_states);
    view_pair_group(h5, spinor, &v);
    CHECK(v.n_flags == -1, "a scalar file has no spinor pair group");
    (void)remove(back);
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK && file_has(back, "<basis_scope>\n full_space\n</basis_scope>"),
          "the scope of the scalar record survives the round trip");
    free(sc);

    /* a spinor state with its scalar image: the record describes the spinor pair, the image has none of its own, and the WFX
     * written back has the record once */
    char *im = read_all(image_src);
    CHECK(im != NULL && import_text(im, wfx, h5), "import the spinor pair with its scalar image");
    view_pair_group(h5, spinor, &v);
    CHECK(v.n_flags == 1 && v.flags[0] == 1 && v.n_states == 1 && v.states[0] == 0, "the spinor pair group holds flag 1 and state 0");
    view_pair_group(h5, scalar, &v);
    CHECK(v.n_flags == -1, "the scalar image of a spinor state holds no record of its own");
    (void)remove(back);
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK, "write back the spinor pair with its image");
    back_text = read_all(back);
    CHECK(back_text != NULL && strstr(back_text, open_tag) != NULL &&
          strstr(strstr(back_text, open_tag) + 1, open_tag) == NULL, "the WFX written back has the record once");
    free(back_text);
    free(im);

    free(be);
    (void)remove(wfx); (void)remove(h5); (void)remove(back); (void)remove(h5b);
}
#endif

/* ---- 2b. frequency-response blocks, H5 -> WFX -> H5 ------------------------------------------------------------------- */

#ifdef AIM_HAVE_HDF5
static void test_freq_response_round_trip(void)
{
    char *base = read_all(AIM_SOURCE_DIR "/tests/data/he2_8bohr_631g.wfx");
    CHECK(base != NULL, "read the scalar fixture");
    if (!base) return;
    const char *blocks =
        "<Frequency Response 1-RDMs>\n"
        "<FRDM1 Block>\n MAGZ 0.05 0.01 0 2\n <Real Part>\n 1.0 2.0 3.0 4.0\n </Real Part>\n"
        " <Imag Part>\n 0.5 0.0 0.0 -0.5\n </Imag Part>\n</FRDM1 Block>\n"
        "<FRDM1 Block>\n ELEC 0.1 0.0 0 2\n <Real Part>\n 5.0 6.0 7.0 8.0\n </Real Part>\n</FRDM1 Block>\n"
        "</Frequency Response 1-RDMs>\n"
        "<Frequency Response 2-RDMs>\n"
        "<FRDM2 Block>\n DALPHA 0.2 0.001 0 1\n <Real Part>\n 0.25\n </Real Part>\n</FRDM2 Block>\n"
        "</Frequency Response 2-RDMs>\n";
    char *text = with_before(base, "<End of WFX File>", blocks);
    char wfx[1024], h5[1024], back[1024], h5b[1024];
    (void)snprintf(wfx, sizeof(wfx), "%s/test_wfx_import_records_fr.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5, sizeof(h5), "%s/test_wfx_import_records_fr.aimh5", AIM_BINARY_DIR);
    (void)snprintf(back, sizeof(back), "%s/test_wfx_import_records_fr_back.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5b, sizeof(h5b), "%s/test_wfx_import_records_fr_back.aimh5", AIM_BINARY_DIR);
    CHECK(text && import_text(text, wfx, h5), "import a file with frequency-response blocks");
    (void)remove(back);
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK, "write the container back to a WFX");
    /* the header line of a block starts with its label */
    CHECK(file_has(back, "<FRDM1 Block>\n MAGZ ") && file_has(back, "<FRDM1 Block>\n ELEC ") && file_has(back, "<FRDM2 Block>\n DALPHA "),
          "the label comes first in the header line of every block of the WFX written back");

    /* the file, the container and the file written back hold the same blocks */
    const char *paths[3] = {wfx, h5, back};
    const char *what[3] = {"the file", "the container", "the WFX written back"};
    for (int k = 0; k < 3; ++k) {
        int32_t fmt = 0, perm = 0, st = AIM_OK;
        double ortho = 0.0;
        aim_wfn *w = aim_wfn_load_file(paths[k], &fmt, &ortho, &perm, &st);
        CHECK(w != NULL, "%s loads (status %d)", what[k], (int)st);
        if (!w) continue;
        CHECK(aim_wfn_freq_response_1rdm_count(w) == 2 && aim_wfn_freq_response_2rdm_count(w) == 1, "%s holds two 1-RDM blocks and one 2-RDM block", what[k]);
        aim_freq_response_meta m1, m2;
        double re[4] = {0}, im[4] = {0}, re2[1] = {0}, im2[1] = {0};
        memset(&m1, 0, sizeof(m1));
        memset(&m2, 0, sizeof(m2));
        CHECK(aim_wfn_get_freq_response_1rdm(w, 0, &m1, 4, re, im) == AIM_OK && strcmp(m1.label, "MAGZ") == 0 && m1.dim == 2 && m1.is_4c == 0 &&
              fabs(m1.omega_au - 0.05) < 1e-15 && fabs(m1.damping_au - 0.01) < 1e-15 && re[0] == 1.0 && re[3] == 4.0 && im[0] == 0.5 && im[3] == -0.5,
              "%s: the first 1-RDM block is MAGZ with its numbers", what[k]);
        CHECK(aim_wfn_get_freq_response_1rdm(w, 1, &m1, 4, re, im) == AIM_OK && strcmp(m1.label, "ELEC") == 0 && re[1] == 6.0 && im[1] == 0.0,
              "%s: the second 1-RDM block is ELEC", what[k]);
        CHECK(aim_wfn_get_freq_response_2rdm(w, 0, &m2, 1, re2, im2) == AIM_OK && strcmp(m2.label, "DALPHA") == 0 && m2.dim == 1 && re2[0] == 0.25 &&
              fabs(m2.damping_au - 0.001) < 1e-15, "%s: the 2-RDM block is DALPHA", what[k]);
        aim_wfn_destroy(w);
    }

    /* the container made from the WFX written back has the same datasets */
    char *back_text = read_all(back);
    CHECK(back_text != NULL && import_text(back_text, wfx, h5b), "import the WFX written back");
    double a[4] = {0}, b[4] = {0};
    CHECK(read_reals(h5, "/fields/freq_response_1rdm/block_0/re", a, 4u) == 4 && read_reals(h5b, "/fields/freq_response_1rdm/block_0/re", b, 4u) == 4 &&
          memcmp(a, b, sizeof(a)) == 0, "the real part of the first block survives the round trip");
    CHECK(read_reals(h5, "/fields/freq_response_1rdm/block_0/im", a, 4u) == 4 && read_reals(h5b, "/fields/freq_response_1rdm/block_0/im", b, 4u) == 4 &&
          memcmp(a, b, sizeof(a)) == 0, "the imaginary part of the first block survives the round trip");
    CHECK(read_reals(h5b, "/fields/freq_response_2rdm/block_0/re", b, 1u) == 1 && b[0] == 0.25, "and the 2-RDM block");
    free(back_text);
    free(text);
    free(base);
    (void)remove(wfx); (void)remove(h5); (void)remove(back); (void)remove(h5b);
}
#endif

/* ---- 3. <AIM Species Active Spaces> ------------------------------------------------------------------------------------ */

#ifdef AIM_HAVE_HDF5
#define SPACE_RECORD(sym, orb, aorb, par, apar)                                                                        \
    "<AIM Species Active Space Record>\n<AIM Species Symbol>\n " sym "\n</AIM Species Symbol>\n"                      \
    "<AIM Species Orbitals>\n " orb "\n</AIM Species Orbitals>\n"                                                    \
    "<AIM Species Active Orbitals>\n " aorb "\n</AIM Species Active Orbitals>\n"                                     \
    "<AIM Species Particles>\n " par "\n</AIM Species Particles>\n"                                                  \
    "<AIM Species Active Particles>\n " apar "\n</AIM Species Active Particles>\n</AIM Species Active Space Record>\n"
/* the same record without its closing tag */
#define SPACE_RECORD_OPEN(sym, orb, aorb, par, apar)                                                                   \
    "<AIM Species Active Space Record>\n<AIM Species Symbol>\n " sym "\n</AIM Species Symbol>\n"                      \
    "<AIM Species Orbitals>\n " orb "\n</AIM Species Orbitals>\n"                                                    \
    "<AIM Species Active Orbitals>\n " aorb "\n</AIM Species Active Orbitals>\n"                                     \
    "<AIM Species Particles>\n " par "\n</AIM Species Particles>\n"                                                  \
    "<AIM Species Active Particles>\n " apar "\n</AIM Species Active Particles>\n"
#define SPACES(records) "<AIM Species Active Spaces>\n" records "</AIM Species Active Spaces>\n"

static void test_species_active_spaces(void)
{
    /* HD+: one electron in 2 orbitals, a quantum nucleus H and a quantum nucleus D, one particle and one orbital each */
    const char *src = AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx";
    char wfx[1024], h5[1024], back[1024], h5b[1024];
    (void)snprintf(wfx, sizeof(wfx), "%s/test_wfx_import_records_sp.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5, sizeof(h5), "%s/test_wfx_import_records_sp.aimh5", AIM_BINARY_DIR);
    (void)snprintf(back, sizeof(back), "%s/test_wfx_import_records_sp_back.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5b, sizeof(h5b), "%s/test_wfx_import_records_sp_back.aimh5", AIM_BINARY_DIR);
    char *base = read_all(src);
    CHECK(base != NULL, "read the HD+ fixture");
    if (!base) return;
    const char *group = "/system/species_active_spaces";
    long long v[16];
    char dataset[160];

    /* the record, as a host writes it: the electrons first, then the species in the order of the species block */
    const char *whole = SPACES(SPACE_RECORD("electron", "2", "2", "1", "1") SPACE_RECORD("H", "1", "1", "1", "1")
                               SPACE_RECORD("D", "1", "1", "1", "1"));
    char *text = with_before(base, "<End of WFX File>", whole);
    CHECK(text && import_text(text, wfx, h5), "import HD+ with the record of the three spaces");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_records", group);
    CHECK(read_ints(h5, dataset, v, 16u) == 1 && v[0] == 3, "three records");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_orbitals", group);
    CHECK(read_ints(h5, dataset, v, 16u) == 3 && v[0] == 2 && v[1] == 1 && v[2] == 1, "the orbitals of the whole spaces");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_active_orbitals", group);
    CHECK(read_ints(h5, dataset, v, 16u) == 3 && v[0] == 2 && v[1] == 1 && v[2] == 1, "the orbitals of the active spaces");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_particles", group);
    CHECK(read_ints(h5, dataset, v, 16u) == 3 && v[0] == 1 && v[1] == 1 && v[2] == 1, "the particles");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_active_particles", group);
    CHECK(read_ints(h5, dataset, v, 16u) == 3 && v[0] == 1 && v[1] == 1 && v[2] == 1, "the active particles");

    /* the round trip: the WFX written back has the record, and the container made from that WFX holds the same numbers */
    (void)remove(back);
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK && file_has(back, "<AIM Species Active Spaces>") &&
          file_has(back, "<AIM Species Symbol>\n electron\n</AIM Species Symbol>") &&
          file_has(back, "<AIM Species Symbol>\n H\n</AIM Species Symbol>") && file_has(back, "<AIM Species Symbol>\n D\n</AIM Species Symbol>"),
          "a WFX written back from the container has the record, with the symbols in order");
    char *back_text = read_all(back);
    CHECK(back_text != NULL && import_text(back_text, wfx, h5b), "import the WFX written back");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_orbitals", group);
    CHECK(read_ints(h5b, dataset, v, 16u) == 3 && v[0] == 2 && v[1] == 1 && v[2] == 1, "the written-back container holds the same orbitals");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_active_particles", group);
    CHECK(read_ints(h5b, dataset, v, 16u) == 3 && v[0] == 1 && v[1] == 1 && v[2] == 1, "and the same active particles");
    free(back_text);
    free(text);

    /* a space that is less is recorded as less, and the numbers are the host's */
    const char *less = SPACES(SPACE_RECORD("electron", "2", "1", "1", "1") SPACE_RECORD("H", "1", "1", "1", "1")
                              SPACE_RECORD("D", "1", "0", "1", "0"));
    text = with_before(base, "<End of WFX File>", less);
    CHECK(text && import_text(text, wfx, h5), "import HD+ with spaces that are less");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_active_orbitals", group);
    CHECK(read_ints(h5, dataset, v, 16u) == 3 && v[0] == 1 && v[1] == 1 && v[2] == 0, "the active orbitals that the host records");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_active_particles", group);
    CHECK(read_ints(h5, dataset, v, 16u) == 3 && v[0] == 1 && v[1] == 1 && v[2] == 0, "the active particles that the host records");
    free(text);

    /* a file without the record gets no group: an absent record is not a statement that the spaces are whole */
    CHECK(import_text(base, wfx, h5), "import HD+ without the record");
    (void)snprintf(dataset, sizeof(dataset), "%s/n_records", group);
    CHECK(read_ints(h5, dataset, v, 16u) == -1, "no group without the record");
    (void)remove(back);
    CHECK(aim_h5_to_wfx(h5, back) == AIM_OK && !file_has(back, "<AIM Species Active Spaces>"), "the WFX written back does not invent it");

    /* a record that contradicts the file refuses the import */
    struct { const char *what; const char *record; } bad[] = {
        {"a symbol that no species has", SPACES(SPACE_RECORD("electron", "2", "2", "1", "1") SPACE_RECORD("T", "1", "1", "1", "1"))},
        {"two electrons for a one-electron state", SPACES(SPACE_RECORD("electron", "2", "2", "2", "2"))},
        {"two particles of H, which has one", SPACES(SPACE_RECORD("electron", "2", "2", "1", "1") SPACE_RECORD("H", "1", "1", "2", "2"))},
        {"more active orbitals than orbitals", SPACES(SPACE_RECORD("electron", "2", "3", "1", "1"))},
        {"more active particles than particles", SPACES(SPACE_RECORD("electron", "2", "2", "1", "2"))},
        {"no orbitals", SPACES(SPACE_RECORD("electron", "0", "0", "1", "1"))},
        {"a symbol twice", SPACES(SPACE_RECORD("electron", "2", "2", "1", "1") SPACE_RECORD("electron", "2", "2", "1", "1"))},
        {"no record in the block", "<AIM Species Active Spaces>\n</AIM Species Active Spaces>\n"},
        {"an unclosed block", "<AIM Species Active Spaces>\n" SPACE_RECORD("electron", "2", "2", "1", "1")},
        {"a record that is not closed, in the middle", SPACES(SPACE_RECORD("electron", "2", "2", "1", "1") SPACE_RECORD_OPEN("H", "1", "1", "1", "1")
                                                               SPACE_RECORD("D", "1", "1", "1", "1"))},
        {"a record that is not closed, the last", SPACES(SPACE_RECORD("electron", "2", "2", "1", "1") SPACE_RECORD("H", "1", "1", "1", "1")
                                                          SPACE_RECORD_OPEN("D", "1", "1", "1", "1"))},
    };
    for (size_t k = 0; k < sizeof(bad) / sizeof(bad[0]); ++k) {
        text = with_before(base, "<End of WFX File>", bad[k].record);
        (void)remove(h5);
        CHECK(text && write_text(wfx, text) && aim_wfx_to_h5(wfx, h5) != AIM_OK, "a record with %s refuses the import", bad[k].what);
        free(text);
    }
    /* the record of a quantum species in a file that has no species block */
    {
        char *he2 = read_all(AIM_SOURCE_DIR "/tests/data/he2_8bohr_631g.wfx");
        text = he2 ? with_before(he2, "<End of WFX File>", SPACES(SPACE_RECORD("electron", "4", "4", "4", "4") SPACE_RECORD("H", "1", "1", "1", "1"))) : NULL;
        (void)remove(h5);
        CHECK(text && write_text(wfx, text) && aim_wfx_to_h5(wfx, h5) != AIM_OK, "a species that the file does not have refuses the import");
        free(text);
        text = he2 ? with_before(he2, "<End of WFX File>", SPACES(SPACE_RECORD("electron", "8", "8", "4", "4"))) : NULL;
        CHECK(text && import_text(text, wfx, h5), "the record of the electrons alone, in a file that has no species");
        (void)snprintf(dataset, sizeof(dataset), "%s/n_records", group);
        CHECK(read_ints(h5, dataset, v, 16u) == 1 && v[0] == 1, "one record");
        free(text);
        free(he2);
    }
    free(base);
    (void)remove(wfx); (void)remove(h5); (void)remove(back); (void)remove(h5b);
}
#endif

int main(void)
{
#ifdef AIM_HAVE_HDF5
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
#endif
    test_velocities();
#ifdef AIM_HAVE_HDF5
    if (aim_has_hdf5()) {
        test_provenance();
        test_freq_response_round_trip();
        test_species_active_spaces();
    } else aim_test_skip("HDF5 is not built: the import to AIM-H5 is not tested");
#else
    aim_test_skip("HDF5 is not built: the import to AIM-H5 is not tested");
#endif
    printf("test_wfx_import_records: %d failure(s)\n", n_fail);
    return aim_test_status(n_fail ? 1 : 0);
}
