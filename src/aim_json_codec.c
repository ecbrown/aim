/*
 * aim_json_codec.c — Symmetric Streaming Container Codec (.aimh5 <-> .wfx <-> .json)
 *
 * Encodes real primitive orbitals, geometry, critical points and atomic basin
 * values in the aim.container.v1 JSON representation.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_wfx_internal.h"
#include "aim_h5_internal.h"
#include "aim/observables.h"
#include "aim_json_internal.h"

#include <ctype.h>
#include <float.h>
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int aim_json_ends_ci(const char *s, const char *suf)
{
    if (!s || !suf) return 0;
    size_t n = strlen(s), m = strlen(suf);
    if (n < m) return 0;
    for (size_t i = 0; i < m; ++i) {
        if (tolower((unsigned char)s[n - m + i]) != tolower((unsigned char)suf[i])) return 0;
    }
    return 1;
}

AIM_INTERNAL int aim_json_is_path(const char *path)
{
    return aim_json_ends_ci(path, ".json");
}

static void aim_json_fput_num(FILE *fp, double v)
{
    if (!isfinite(v)) {
        fputs("null", fp);
    } else {
#ifdef DBL_DECIMAL_DIG
        fprintf(fp, "%.*g", DBL_DECIMAL_DIG, v);
#else
        fprintf(fp, "%.*g", DECIMAL_DIG, v);
#endif
    }
}

static void aim_json_fput_str(FILE *fp, const char *s)
{
    if (!s) {
        fputs("null", fp);
        return;
    }
    fputc('"', fp);
    for (const unsigned char *p = (const unsigned char *)s; *p; ++p) {
        if (*p == '"' || *p == '\\') {
            fputc('\\', fp);
            fputc((int)*p, fp);
        } else if (*p == '\n') {
            fputs("\\n", fp);
        } else if (*p < 0x20u) {
            fprintf(fp, "\\u%04x", (unsigned)*p);
        } else {
            fputc((int)*p, fp);
        }
    }
    fputc('"', fp);
}

/* The route record of a density-grid run (/aim/route): experimental in aim 0.0.2, with the reasons of the run (B18, B19). */
static void aim_json_route(FILE *fp, const aim_h5_grid_route *r)
{
    fputs(",\n  \"grid_route\": {\n    \"route\": ", fp); aim_json_fput_str(fp, r->route);
    fputs(",\n    \"status\": ", fp); aim_json_fput_str(fp, r->status);
    fputs(",\n    \"release\": ", fp); aim_json_fput_str(fp, r->release);
    fputs(",\n    \"blockers\": ", fp); aim_json_fput_str(fp, r->blockers);
    fprintf(fp, ",\n    \"b18\": %d,\n    \"b19\": %d", (int)r->b18, (int)r->b19);
    fputs(",\n    \"unmet\": ", fp); aim_json_fput_str(fp, r->unmet[0] ? r->unmet : NULL);
    fprintf(fp, ",\n    \"nuclear_evaluated\": %d,\n    \"nuclear_atom\": %d", (int)r->nuclear_evaluated,
            (int)r->nuclear_atom);
    fputs(",\n    \"nuclear_relative_max\": ", fp); aim_json_fput_num(fp, r->nuclear_relative_max);
    fputs(",\n    \"nuclear_absolute_max\": ", fp); aim_json_fput_num(fp, r->nuclear_absolute_max);
    fputs(",\n    \"grid_minus_count\": ", fp); aim_json_fput_num(fp, r->grid_minus_count);
    fputs(",\n    \"summary\": ", fp); aim_json_fput_str(fp, r->summary);
    fputs("\n  }", fp);
}

/* The physical file image is authoritative. Preview arrays have their own
 * explicit domain and remain available without decoding the image. */
static int32_t aim_json_write_image(FILE *out, const char *src, const char *kind)
{
    FILE *in = fopen(src, "rb");
    if (!in) return AIM_ERR_IO;
    static const char digits[] = "0123456789abcdef";
    unsigned char raw[4096];
    char hex[8192];
    uintmax_t bytes = 0;
    fprintf(out, ",\n  \"source_format\": \"%s\",\n  \"source_hex\": \"", kind);
    size_t n;
    while ((n = fread(raw, 1, sizeof(raw), in)) != 0) {
        if (n > UINTMAX_MAX - bytes) { fclose(in); return AIM_ERR_RANGE; }
        for (size_t i = 0; i < n; ++i) {
            hex[2*i] = digits[raw[i] >> 4];
            hex[2*i + 1] = digits[raw[i] & 15];
        }
        if (fwrite(hex, 2, n, out) != n) { fclose(in); return AIM_ERR_IO; }
        bytes += n;
    }
    int ok = !ferror(in);
    if (fclose(in) != 0) ok = 0;
    if (fprintf(out, "\",\n  \"source_size\": %ju", bytes) < 0) ok = 0;
    return ok && bytes ? AIM_OK : AIM_ERR_IO;
}

static int aim_json_hex_digit(int c)
{
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    return -1;
}

/* Consume a physical image incrementally. Keep only ordinary JSON metadata
 * in memory for the same syntax and key checks used by the structured reader. */
static int32_t aim_json_read_image_data(FILE *in, const char *dst, char **image, uintmax_t *nbytes)
{
    int32_t rc = aim_h5_reserve_sibling(dst, ".image", image);
    if (rc != AIM_OK) return rc;
    FILE *out = fopen(*image, "wb");
    if (!out) return AIM_ERR_IO;
    unsigned char chunk[8192];
    size_t used = 0;
    int c;
    while ((c = fgetc(in)) != '"') {
        int hi = aim_json_hex_digit(c), lo = aim_json_hex_digit(fgetc(in));
        if (hi < 0 || lo < 0 || *nbytes == UINTMAX_MAX) { rc = AIM_ERR_PARSE; break; }
        chunk[used++] = (unsigned char)(16 * hi + lo);
        ++*nbytes;
        if (used == sizeof(chunk)) {
            if (fwrite(chunk, 1, used, out) != used) { rc = AIM_ERR_IO; break; }
            used = 0;
        }
    }
    if (fwrite(chunk, 1, used, out) != used || ferror(in)) rc = AIM_ERR_IO;
    if (fclose(out) != 0) rc = AIM_ERR_IO;
    return rc;
}

static int32_t aim_json_document(const char *src, const char *dst, char **doc, size_t *len,
                                 char **image, uintmax_t *bytes)
{
    FILE *in = fopen(src, "rb");
    if (!in) return AIM_ERR_IO;
    size_t cap = 4096, used = 0, begin = 0;
    char *buf = (char *)malloc(cap);
    int32_t rc = buf ? AIM_OK : AIM_ERR_NOMEM;
    int depth = 0, quoted = 0, escaped = 0, last = 0, image_key = 0, c;
    while (rc == AIM_OK && (c = fgetc(in)) != EOF) {
        if (used + 2 >= cap) {
            if (cap > SIZE_MAX / 2) { rc = AIM_ERR_RANGE; break; }
            char *next = (char *)realloc(buf, cap * 2);
            if (!next) { rc = AIM_ERR_NOMEM; break; }
            buf = next;
            cap *= 2;
        }
        buf[used++] = (char)c;
        if (quoted) {
            if (!escaped && c == '"') {
                quoted = 0;
                buf[used] = '\0';
                image_key = depth == 1 && (last == ',' || last == '{') &&
                            aim_json_string_equal(buf + begin, "source_hex");
                last = '"';
            } else if (!escaped && c == '\\') escaped = 1;
            else escaped = 0;
        } else if (c == '"') {
            if (image_key && last == ':') {
                if (*image) { rc = AIM_ERR_PARSE; break; }
                rc = aim_json_read_image_data(in, dst, image, bytes);
                buf[used++] = '"';
                image_key = 0;
                last = '"';
            } else {
                quoted = 1;
                escaped = 0;
                begin = used - 1;
            }
        } else if (!isspace((unsigned char)c)) {
            if (c == '{' || c == '[') ++depth;
            else if (c == '}' || c == ']') --depth;
            if (depth < 0 || depth > 64) { rc = AIM_ERR_PARSE; break; }
            if (c != ':') image_key = 0;
            last = c;
        }
    }
    if (ferror(in)) rc = AIM_ERR_IO;
    if (fclose(in) != 0) rc = AIM_ERR_IO;
    if (rc == AIM_OK) { buf[used] = '\0'; *doc = buf; *len = used; }
    else free(buf);
    return rc;
}

static void aim_json_put_string(FILE *fp, const char *s)
{
    fputc('"', fp);
    for (const unsigned char *p = (const unsigned char *)s; *p; ++p) {
        if (*p == '"' || *p == '\\') { fputc('\\', fp); fputc((int)*p, fp); }
        else if (*p < 0x20U) fprintf(fp, "\\u%04x", (unsigned)*p);
        else fputc((int)*p, fp);
    }
    fputc('"', fp);
}

static void aim_json_emit_mo_coefficients(FILE *fp, const char *name, const aim_wfn *wfn, const double *coeffs)
{
    fprintf(fp, "],\n    \"%s\": [", name);
    size_t count = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            double cmo = coeffs[(size_t)i * (size_t)wfn->nao + (size_t)mu];
            for (int32_t t = wfn->ao_term_off[mu]; t < wfn->ao_term_off[mu + 1]; ++t) {
                if (count++) fputs(", ", fp);
                aim_json_fput_num(fp, cmo * wfn->terms[t].weight);
            }
        }
    }
}

static void aim_json_geometry(FILE *fp, int32_t nat, const double *Z, const double *xyz, double nelec)
{
    fputs(",\n", fp);
    fprintf(fp, "  \"geometry\": {\n    \"n_atoms\": %d,\n    \"nelec\": ", (int)nat);
    aim_json_fput_num(fp, nelec);
    fprintf(fp, ",\n    \"atomic_Z\": [");
    for (int32_t a = 0; a < nat; ++a) {
        if (a) fputs(", ", fp);
        aim_json_fput_num(fp, Z[a]);
    }
    fprintf(fp, "],\n    \"atom_xyz\": [");
    for (int32_t a = 0; a < nat; ++a) {
        if (a) fputs(", ", fp);
        fputc('[', fp);
        aim_json_fput_num(fp, xyz[3 * a + 0]); fputs(", ", fp);
        aim_json_fput_num(fp, xyz[3 * a + 1]); fputs(", ", fp);
        aim_json_fput_num(fp, xyz[3 * a + 2]);
        fputc(']', fp);
    }
    fprintf(fp, "]\n  }");
}

#ifdef AIM_HAVE_HDF5
/* Isolate a requested project member before writing an authoritative image.
 * References to sibling molecules are deliberately excluded from this copy. */
static int32_t aim_json_write_selected_image(FILE *fp, const char *spec, const char *dst)
{
    char *physical = NULL, *member = NULL, *snapshot = NULL;
    int32_t rc = aim_h5_split_path_target(spec, &physical, &member);
    if (rc != AIM_OK) return rc;
    aim_h5_io_lock();
    if (member) {
        H5E_auto2_t old_func; void *old_client;
        aim_h5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fapl = aim_h5_make_fapl(0);
        hid_t fid = fapl >= 0 ? H5Fopen(physical, H5F_ACC_RDONLY, fapl) : -1;
        if (fapl >= 0) H5Pclose(fapl);
        int close_mol = 0;
        hid_t mol = fid >= 0 ? aim_h5_open_mol_root_ro_nolock(fid, member, &close_mol, &rc) : -1;
        if (mol < 0 && rc == AIM_OK) rc = AIM_ERR_IO;
        if (mol >= 0 && close_mol) {
            rc = aim_h5_reserve_sibling(dst, ".aimh5", &snapshot);
            if (rc == AIM_OK) rc = aim_h5_project_create(snapshot, member);
            hid_t w_fapl = aim_h5_make_fapl(1);
            hid_t out = rc == AIM_OK && w_fapl >= 0 ? H5Fopen(snapshot, H5F_ACC_RDWR, w_fapl) : -1;
            if (w_fapl >= 0) H5Pclose(w_fapl);
            hid_t group = out >= 0 ? aim_h5_h5_group_open_opt(out, "molecules") : -1;
            hid_t project = out >= 0 ? aim_h5_h5_group_open_opt(out, "project") : -1;
            if (rc == AIM_OK && (group < 0 || project < 0 ||
                H5Ocopy(mol, ".", group, member, H5P_DEFAULT, H5P_DEFAULT) < 0 ||
                !aim_h5_h5_replace_i32_attr(project, "molecule_count", 1) ||
                !aim_h5_h5_replace_str_attr(project, "active_molecule", member))) rc = AIM_ERR_IO;
            if (project >= 0) H5Gclose(project);
            if (group >= 0) H5Gclose(group);
            if (out >= 0 && H5Fclose(out) < 0) rc = AIM_ERR_IO;
            H5Gclose(mol);
        }
        if (fid >= 0) H5Fclose(fid);
        aim_h5_silence_h5_errors_end(old_func, old_client);
    }
    if (rc == AIM_OK) rc = aim_json_write_image(fp, snapshot ? snapshot : physical, "aimh5");
    aim_h5_io_unlock();
    if (snapshot) { remove(snapshot); free(snapshot); }
    free(physical); free(member);
    return rc;
}

static void aim_json_preview_h5_geometry(FILE *fp, const char *path)
{
    aim_h5_io_lock();
    H5E_auto2_t old_func; void *old_client;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_OK, n = 0;
    hid_t gg = aim_h5_open_mol_subgroup_ro_locked(path, "geometry", &fid, &mol, &close_mol, &rc);
    if (gg >= 0 && aim_h5_h5_get_i32_scalar(gg, "n_atoms", &n) && n >= 0) {
        size_t nz = 0, nc = 0;
        double *Z = aim_h5_h5_read_f64_all(gg, "atomic_numbers", NULL, NULL, &nz);
        double *xyz = aim_h5_h5_read_f64_all(gg, "coordinates_bohr", NULL, NULL, &nc);
        double ne = NAN;
        hid_t sys = aim_h5_h5_group_open_opt(mol, "system");
        if (sys >= 0) {
            (void)aim_h5_h5_get_f64_scalar(sys, "n_electrons", &ne);
            H5Gclose(sys);
        }
        if (Z && xyz && nz == (size_t)n && nz <= SIZE_MAX / 3u && 3u*nz == nc)
            aim_json_geometry(fp, n, Z, xyz, ne);
        free(Z); free(xyz);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, gg);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
}
#endif

#ifdef AIM_HAVE_HDF5

/* The symmetry record of a run (/aim/symmetry): the groups, the tolerance and its source, the line the run printed and
 * the notice that says why the certified group is smaller than the nuclear frame's, when it is. Written only for a file
 * that has the record; the image below carries the whole of it. */
static void aim_json_symmetry(FILE *fp, const char *h5_path)
{
    aim_h5_symmetry_report sr;
    if (aim_h5_read_symmetry(h5_path, &sr) != AIM_OK) return;
    static const char *const mode_name[3] = {"auto", "report", "off"};
    static const char *const tol_name[3] = {"default", "declared", "user"};
    fputs(",\n  \"symmetry\": {\n    \"mode\": ", fp);
    aim_json_fput_str(fp, (sr.mode >= 0 && sr.mode <= 2) ? mode_name[sr.mode] : "");
    fputs(",\n    \"frame_group\": ", fp);
    aim_json_fput_str(fp, sr.label_found);
    fputs(",\n    \"certified_group\": ", fp);
    aim_json_fput_str(fp, sr.label_used);
    fprintf(fp, ",\n    \"n_operations_frame\": %d,\n    \"n_operations_certified\": %d,\n    \"n_rejected\": %d",
            (int)sr.n_found, (int)sr.n_used, (int)sr.n_rejected);
    fputs(",\n    \"state_tolerance\": ", fp);
    aim_json_fput_num(fp, sr.state_tol);
    fputs(",\n    \"state_tolerance_source\": ", fp);
    aim_json_fput_str(fp, (sr.state_tol_source >= 0 && sr.state_tol_source <= 2) ? tol_name[sr.state_tol_source] : "");
    fputs(",\n    \"declared_scf_convergence\": ", fp);
    aim_json_fput_num(fp, sr.declared_scf_convergence);
    fputs(",\n    \"worst_rejected_ratio\": ", fp);
    aim_json_fput_num(fp, sr.worst_rejected_ratio);
    fputs(",\n    \"summary\": ", fp);
    aim_json_fput_str(fp, sr.summary);
    fputs(",\n    \"notice\": ", fp);
    if (sr.notice[0] == '\0') {
        fputs("null", fp);
    } else {
        fputs("{\"text\": ", fp);
        aim_json_fput_str(fp, sr.notice);
        fprintf(fp, ", \"n_operations_near\": %d, \"worst_ratio\": ", (int)sr.notice_n_window);
        aim_json_fput_num(fp, sr.notice_ratio);
        fputs(", \"sym_state_tol\": ", fp);
        aim_json_fput_num(fp, sr.notice_tol);
        fputs(", \"group\": ", fp);
        aim_json_fput_str(fp, sr.notice_group);
        fprintf(fp, ", \"n_operations\": %d}", (int)sr.notice_n_used);
    }
    fputs("\n  }", fp);
}
#endif

static int32_t aim_json_export_impl(const char *src_path, const char *json_out_path)
{
    if (!src_path || !*src_path || !json_out_path || !*json_out_path) return AIM_ERR_ARG;

    char *temp = NULL;
    const char *work_h5 = src_path;
    int is_h5_src = aim_is_h5_file(src_path);
    int use_h5_meta = aim_has_hdf5();
    if (aim_h5_file_has_magic(src_path) && (!use_h5_meta || !is_h5_src)) return AIM_ERR_UNSUPPORTED;
    if (!is_h5_src && use_h5_meta) {
        int32_t rc = aim_h5_reserve_sibling(json_out_path, ".aimh5", &temp);
        if (rc != AIM_OK) return rc;
        rc = aim_wfx_to_h5(src_path, temp);
        if (rc != AIM_OK) { remove(temp); free(temp); return rc; }
        work_h5 = temp;
    }

    int32_t fmt = 0, perm_rep = 0, wrc = 0;
    double ortho_err = 0.0;
    aim_wfn *wfn = use_h5_meta
                 ? aim_wfn_load_file(work_h5, &fmt, &ortho_err, &perm_rep, &wrc)
                 : aim_wfn_load_file(src_path, &fmt, &ortho_err, &perm_rep, &wrc);
    if (!wfn && !use_h5_meta) {
        if (temp) { remove(temp); free(temp); }
        return (wrc != AIM_OK) ? wrc : AIM_ERR_IO;
    }

    FILE *fp = fopen(json_out_path, "wb");
    if (!fp) {
        aim_wfn_destroy(wfn);
        if (temp) { remove(temp); free(temp); }
        return AIM_ERR_IO;
    }

    fprintf(fp, "{\n  \"format\": \"aim.container.v1\",\n  \"version\": \"%s\"",
            aim_version_string());
    if (wfn) {
        int32_t nat = wfn->n_atoms;
        int32_t total_prims = (wfn->ao_term_off && wfn->nao > 0) ? wfn->ao_term_off[wfn->nao] : 0;

        aim_json_geometry(fp, nat, wfn->atomic_Z, wfn->atom_xyz, wfn->nelec);
        fputs(",\n", fp);

        /* Primitive wavefunction block matching aim_wfn_create_raw_prims */
        fprintf(fp, "  \"wavefunction\": {\n    \"n_prims\": %d,\n    \"n_mo\": %d,\n",
                (int)total_prims, (int)wfn->n_no);
        fprintf(fp, "    \"prim_center\": [");
        int32_t p_idx = 0;
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            for (int32_t t = wfn->ao_term_off[mu]; t < wfn->ao_term_off[mu + 1]; ++t) {
                if (p_idx++) fputs(", ", fp);
                int32_t atom = aim_wfx_center_index(wfn, wfn->terms[t].center);
                if (atom < 0) {
                    fclose(fp);
                    aim_wfn_destroy(wfn);
                    if (temp) { remove(temp); free(temp); }
                    return AIM_ERR_UNSUPPORTED;
                }
                fprintf(fp, "%d", atom);
            }
        }
        fprintf(fp, "],\n    \"prim_lxyz\": [");
        p_idx = 0;
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            for (int32_t t = wfn->ao_term_off[mu]; t < wfn->ao_term_off[mu + 1]; ++t) {
                if (p_idx++) fputs(", ", fp);
                fprintf(fp, "[%d, %d, %d]",
                        (int)wfn->terms[t].exp_xyz[0],
                        (int)wfn->terms[t].exp_xyz[1],
                        (int)wfn->terms[t].exp_xyz[2]);
            }
        }
        fprintf(fp, "],\n    \"prim_exponents\": [");
        p_idx = 0;
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            for (int32_t t = wfn->ao_term_off[mu]; t < wfn->ao_term_off[mu + 1]; ++t) {
                if (p_idx++) fputs(", ", fp);
                aim_json_fput_num(fp, wfn->terms[t].alpha);
            }
        }
        fprintf(fp, "],\n    \"mo_occ\": [");
        for (int32_t i = 0; i < wfn->n_no; ++i) {
            if (i) fputs(", ", fp);
            aim_json_fput_num(fp, wfn->no_occ[i]);
        }
        aim_json_emit_mo_coefficients(fp, "mo_prim_coeffs", wfn, wfn->no_C);
        if (wfn->mo_C_im) aim_json_emit_mo_coefficients(fp, "mo_prim_coeffs_im", wfn, wfn->mo_C_im);
        fputc(']', fp);
        /* what the point group did to the GASSCF that made the state: a symmetry-adapted GASSCF is a constrained optimization */
        if (wfn->gasscf_constraint[0]) {
            fputs(",\n    \"gasscf_constraint\": ", fp);
            aim_json_put_string(fp, wfn->gasscf_constraint);
        }
        fputs("\n  }", fp);

    } else {
#ifdef AIM_HAVE_HDF5
        aim_json_preview_h5_geometry(fp, work_h5);
#endif
        int32_t n_molecules = 0;
        if (aim_h5_molecule_count(work_h5, &n_molecules) == AIM_OK)
            fprintf(fp, ",\n  \"n_molecules\": %d", (int)n_molecules);
        int32_t mesh[3]; double lattice[9];
        if (aim_h5_periodic_grid_info(work_h5, mesh, lattice) == AIM_OK) {
            fprintf(fp, ",\n  \"periodic\": {\"mesh\": [%d, %d, %d], \"lattice_bohr\": [",
                    (int)mesh[0], (int)mesh[1], (int)mesh[2]);
            for (int k = 0; k < 9; ++k) {
                if (k) fputs(", ", fp);
                aim_json_fput_num(fp, lattice[k]);
            }
            fputs("]}", fp);
        }
    }

    /* Route record of a density-grid run: the populations below are experimental in aim 0.0.2 */
    aim_h5_grid_route route = {0};
    const int has_route = use_h5_meta && aim_h5_read_grid_route(work_h5, &route) == AIM_OK;
    if (has_route) aim_json_route(fp, &route);

    /* Topology section (HDF5 builds) */
    int32_t ncps = 0;
    if (use_h5_meta && aim_h5_read_topology(work_h5, &ncps, 0, NULL, NULL) == AIM_OK && ncps >= 0) {
        aim_cp *cps = (ncps > 0) ? (aim_cp *)calloc((size_t)ncps, sizeof(aim_cp)) : NULL;
        aim_cp_search_report trep;
        memset(&trep, 0, sizeof(trep));
        if ((ncps == 0 || cps) && aim_h5_read_topology_checked(work_h5, ncps, cps, &trep) == AIM_OK) {
            fprintf(fp, ",\n  \"topology\": {\n    \"n_cps\": %d,\n    \"counts_nbrc\": [%d, %d, %d, %d],\n    \"euler\": %d,\n    \"cps\": [\n",
                    (int)ncps, (int)trep.counts_nbrc[0], (int)trep.counts_nbrc[1],
                    (int)trep.counts_nbrc[2], (int)trep.counts_nbrc[3], (int)trep.euler);
            for (int32_t c = 0; c < ncps; ++c) {
                fprintf(fp, "      {\"rank\": %d, \"signature\": %d, \"type\": %d, \"xyz\": [",
                        (int)cps[c].rank, (int)cps[c].signature, (int)cps[c].type);
                aim_json_fput_num(fp, cps[c].xyz[0]); fputs(", ", fp);
                aim_json_fput_num(fp, cps[c].xyz[1]); fputs(", ", fp);
                aim_json_fput_num(fp, cps[c].xyz[2]);
                fputs("], \"rho\": ", fp); aim_json_fput_num(fp, cps[c].rho);
                fputs(", \"grad_norm\": ", fp); aim_json_fput_num(fp, cps[c].grad_norm);
                fputs(", \"laplacian\": ", fp); aim_json_fput_num(fp, cps[c].laplacian);
                fputs(", \"hess_eig\": [", fp);
                aim_json_fput_num(fp, cps[c].hess_eig[0]); fputs(", ", fp);
                aim_json_fput_num(fp, cps[c].hess_eig[1]); fputs(", ", fp);
                aim_json_fput_num(fp, cps[c].hess_eig[2]);
                fprintf(fp, "], \"local_test_passed\": %d, \"krawczyk_radius\": ", (int)cps[c].local_test_passed);
                aim_json_fput_num(fp, cps[c].krawczyk_radius);
                fprintf(fp, "}%s\n", (c + 1 < ncps) ? "," : "");
            }
            fprintf(fp, "    ]\n  }");
        }
        free(cps);
    }

    /* The status of the AOM-derived outputs of the file (AIM_AOM_STATUS): one field per quantity group */
    aim_h5_aom_status_group aom_grp[AIM_H5_AOM_STATUS_MAX];
    int32_t n_aom_grp = 0;
    if (!use_h5_meta || aim_h5_read_aom_status(work_h5, AIM_H5_AOM_STATUS_MAX, aom_grp, &n_aom_grp) != AIM_OK) n_aom_grp = 0;
    if (n_aom_grp > AIM_H5_AOM_STATUS_MAX) n_aom_grp = AIM_H5_AOM_STATUS_MAX;

    /* Basins section (HDF5 builds) */
    int32_t nb = 0, has_bie = 0;
    if (use_h5_meta && aim_h5_read_basins(work_h5, &nb, &has_bie, 0, NULL, NULL) == AIM_OK && nb > 0) {
        aim_atom_result *at = (aim_atom_result *)calloc((size_t)nb, sizeof(aim_atom_result));
        if (at && aim_h5_read_basins(work_h5, &nb, &has_bie, nb, at, NULL) == AIM_OK) {
            /* the partition of the energies of the rows (a table of two partitions is not comparable with the other) */
            char part[64] = {0};
            char part_json[160] = "";
            int32_t part_inferred = 0;
            if (has_bie && aim_h5_read_bie_partition(work_h5, part, sizeof(part), &part_inferred) == AIM_OK && part[0])
                (void)snprintf(part_json, sizeof(part_json), "    \"partition\": \"%s\",\n    \"partition_inferred\": %d,\n",
                               part, (int)part_inferred);
            fprintf(fp, ",\n  \"basins\": {\n    \"n_atoms\": %d,\n    \"has_bie\": %d,\n%s", (int)nb, (int)has_bie, part_json);
            for (int32_t g = 0; g < n_aom_grp; ++g) {
                if (strcmp(aom_grp[g].name, "basin_lambda") == 0) {
                    fputs("    \"lambda_loc_status\": ", fp); aim_json_fput_str(fp, aom_grp[g].status); fputs(",\n", fp);
                }
            }
            if (has_route) {
                fputs("    \"route_status\": ", fp);
                aim_json_fput_str(fp, route.status);
                fputs(",\n    \"route_blockers\": ", fp);
                aim_json_fput_str(fp, route.blockers);
                fputs(",\n", fp);
            }
            fputs("    \"atoms\": [\n", fp);
            for (int32_t a = 0; a < nb; ++a) {
                fprintf(fp, "      {\"atom_index\": %d, \"nuclear_charge\": ", (int)at[a].atom_index);
                aim_json_fput_num(fp, at[a].nuclear_charge);
                fputs(", \"center\": [", fp);
                for (int d = 0; d < 3; ++d) {
                    if (d) fputs(", ", fp);
                    aim_json_fput_num(fp, at[a].center[d]);
                }
                fputc(']', fp);
                fputs(", \"N\": ", fp); aim_json_fput_num(fp, at[a].N);
                fputs(", \"q\": ", fp); aim_json_fput_num(fp, at[a].q);
                fputs(", \"dipole\": [", fp);
                aim_json_fput_num(fp, at[a].dipole[0]); fputs(", ", fp);
                aim_json_fput_num(fp, at[a].dipole[1]); fputs(", ", fp);
                aim_json_fput_num(fp, at[a].dipole[2]);
                fputs("], \"volume\": ", fp); aim_json_fput_num(fp, at[a].volume);
                fputs(", \"G\": ", fp); aim_json_fput_num(fp, at[a].G);
                fputs(", \"K\": ", fp); aim_json_fput_num(fp, at[a].K);
                fputs(", \"L\": ", fp); aim_json_fput_num(fp, at[a].L);
                fputs(", \"V_BIE\": ", fp); aim_json_fput_num(fp, at[a].V_BIE);
                fputs(", \"E_BIE\": ", fp); aim_json_fput_num(fp, at[a].E_BIE);
                fputs(", \"dV_surf\": ", fp); aim_json_fput_num(fp, at[a].dV_surf);
                fputs(", \"lambda_loc\": ", fp); aim_json_fput_num(fp, at[a].lambda_loc);
                if (at[a].host_basin != 0) fprintf(fp, ", \"host_basin\": %d", (int)at[a].host_basin);
                fprintf(fp, "}%s\n", (a + 1 < nb) ? "," : "");
            }
            fprintf(fp, "    ]\n  }");
        }
        free(at);
    }

    if (n_aom_grp > 0) {
        fputs(",\n  \"approximation\": {", fp);
        for (int32_t g = 0; g < n_aom_grp; ++g) {
            fputs(g ? ", " : "", fp);
            aim_json_fput_str(fp, aom_grp[g].name); fputs(": ", fp); aim_json_fput_str(fp, aom_grp[g].status);
        }
        fputc('}', fp);
    }
#ifdef AIM_HAVE_HDF5
    if (use_h5_meta && is_h5_src) aim_json_symmetry(fp, work_h5);
#endif

    const char *kind = "aimh5";
    if (!is_h5_src) {
        FILE *native = fopen(src_path, "rb");
        int c = EOF;
        if (native) {
            do { c = fgetc(native); } while (c != EOF && isspace((unsigned char)c));
            fclose(native);
        }
        kind = c == '<' ? "wfx" : "wfn";
        /* a Molden file keeps its own bytes as the image, typed so that restoring it converts it again (aim_wfx_read_raw_file_buf) */
        if (aim_is_molden_file(src_path)) kind = "molden";
    }
    int32_t image_status;
#ifdef AIM_HAVE_HDF5
    if (is_h5_src) image_status = aim_json_write_selected_image(fp, src_path, json_out_path);
    else
#endif
    image_status = aim_json_write_image(fp, src_path, kind);
    fprintf(fp, "\n}\n");
    int failed = ferror(fp);
    if (fclose(fp) != 0) failed = 1;
    aim_wfn_destroy(wfn);
    if (temp) { remove(temp); free(temp); }
    return failed ? AIM_ERR_IO : image_status;
}

/* Lightweight cursor helpers for parsing AIM JSON key arrays safely without external deps */
static int aim_json_read_f64_after(const char *p, double *val_out)
{
    if (!p) return 0;
    while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') ++p;
    if (strncmp(p, "null", 4) == 0) {
        *val_out = NAN;
        return 1;
    }
    char *ep = NULL;
    double v = aim_strtod_fortran(p, &ep);
    if (ep == p || !isfinite(v)) return 0;
    *val_out = v;
    return 1;
}

static int aim_json_read_i32_after(const char *p, int32_t *val_out)
{
    double d = 0.0;
    if (!aim_json_read_f64_after(p, &d) || !isfinite(d) || d < INT32_MIN || d > INT32_MAX || trunc(d) != d) return 0;
    *val_out = (int32_t)d;
    return 1;
}

/* the string value that starts at p (a double quote), without the escapes of the quote and the backslash that aim_json_put_string writes */
static int aim_json_read_string_after(const char *p, char *out, size_t cap)
{
    if (!p || *p != '"' || cap == 0) return 0;
    ++p;
    size_t n = 0;
    while (*p && *p != '"') {
        char c = *p++;
        if (c == '\\') {
            c = *p++;
            if (c != '"' && c != '\\') return 0;
        }
        if (n + 1 >= cap) return 0;
        out[n++] = c;
    }
    if (*p != '"') return 0;
    out[n] = '\0';
    return 1;
}

static int aim_json_read_flat_f64_array(const char *p, int32_t expected_n, double *out)
{
    if (!p || *p != '[' || expected_n <= 0 || !out) return 0;
    int depth = 1;
    ++p;
    for (int32_t i = 0; i < expected_n; ++i) {
        while (*p && depth > 0 &&
               (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n' ||
                *p == ',' || *p == '[' || *p == ']')) {
            if (*p == '[') ++depth;
            else if (*p == ']') --depth;
            ++p;
        }
        if (depth <= 0 || !*p) return 0;
        if (strncmp(p, "null", 4) == 0) {
            out[i] = NAN;
            p += 4;
        } else {
            char *ep = NULL;
            out[i] = aim_strtod_fortran(p, &ep);
            if (ep == p || !isfinite(out[i])) return 0;
            p = ep;
        }
        if (i + 1 < expected_n && *p == '\0') return 0;
    }
    p = aim_json_ws(p);
    while (depth > 0 && *p == ']') {
        --depth;
        p = aim_json_ws(p + 1);
    }
    return depth == 0;
}

static int aim_json_read_flat_i32_array(const char *p, int32_t expected_n, int32_t *out)
{
    double *tmp = (double *)malloc((size_t)expected_n * sizeof(double));
    if (!tmp) return 0;
    int ok = aim_json_read_flat_f64_array(p, expected_n, tmp);
    if (ok) {
        for (int32_t i = 0; i < expected_n; ++i) {
            if (!isfinite(tmp[i]) || tmp[i] < INT32_MIN || tmp[i] > INT32_MAX || trunc(tmp[i]) != tmp[i]) {
                ok = 0;
                break;
            }
            out[i] = (int32_t)tmp[i];
        }
    }
    free(tmp);
    return ok;
}

static const char *aim_json_find_matching_brace(const char *p)
{
    if (!p || (*p != '{' && *p != '[')) return NULL;
    return aim_json_value_end(p, 0);
}

static int aim_json_is_container(const char *buf, size_t len)
{
    const char *end = aim_json_value_end(buf, 0);
    if (!end || aim_json_ws(end) != buf + len) return 0;
    const char *format = aim_json_find_key_in_section(buf, end, "format");
    return aim_json_string_equal(format, "aim.container.v1");
}

static int32_t aim_json_convert_impl(const char *src_path, const char *dst_path);

/* A missing image selects the original structured format. The decoded file
 * remains private until its contents agree with the declared representation. */
static int32_t aim_json_restore_image(const char *src, const char *dst, int *found)
{
    *found = 0;
    size_t len = 0;
    char *doc = NULL, *image = NULL;
    uintmax_t bytes = 0;
    int32_t rc = aim_json_document(src, dst, &doc, &len, &image, &bytes);
    if (rc == AIM_OK && !aim_json_is_container(doc, len)) rc = AIM_ERR_PARSE;
    if (rc == AIM_OK) {
        const char *end = doc + len;
        const char *kind = aim_json_find_key_in_section(doc, end, "source_format");
        const char *size = aim_json_find_key_in_section(doc, end, "source_size");
        const char *data = aim_json_find_key_in_section(doc, end, "source_hex");
        if (kind || size || data) {
            *found = 1;
            const char *suffix = aim_json_string_equal(kind, "aimh5") ? ".aimh5" :
                                 aim_json_string_equal(kind, "wfx") ? ".wfx" :
                                 aim_json_string_equal(kind, "wfn") ? ".wfn" :
                                 aim_json_string_equal(kind, "molden") ? ".molden" : NULL;
            char *tail = NULL;
            errno = 0;
            uintmax_t count = size ? strtoumax(size, &tail, 10) : 0;
            if (!image || !suffix || !bytes || !size || *size < '0' || *size > '9' || errno ||
                tail != aim_json_number_end(size) || count != bytes || !aim_json_string_equal(data, "")) {
                rc = AIM_ERR_PARSE;
            } else if (strcmp(suffix, ".aimh5") == 0) {
                if (!aim_has_hdf5()) rc = AIM_ERR_UNSUPPORTED;
                else if (!aim_is_h5_file(image)) rc = AIM_ERR_PARSE;
            } else {
                int32_t fmt = AIM_FMT_UNKNOWN, status = AIM_OK;
                aim_wfn *w = aim_wfn_load_file(image, &fmt, NULL, NULL, &status);
                int is_wfn = fmt == AIM_FMT_WIDE_WFN || fmt == AIM_FMT_WFN_CLASSIC;
                int want_wfn = strcmp(suffix, ".wfn") == 0;
                if (w) {
                    if (fmt == AIM_FMT_H5 || is_wfn != want_wfn) rc = AIM_ERR_PARSE;
                    aim_wfn_destroy(w);
                } else if (!want_wfn && aim_has_hdf5() && !aim_h5_file_has_magic(image)) {
                    /* Four-component and multicomponent WFX can require a
                     * dedicated density handle. Validate the actual container. */
                    char *probe = NULL;
                    rc = aim_h5_reserve_sibling(dst, ".aimh5", &probe);
                    if (rc == AIM_OK) rc = aim_wfx_to_h5(image, probe);
                    if (probe) { remove(probe); free(probe); }
                } else rc = status == AIM_OK ? AIM_ERR_PARSE : status;
            }
            if (rc == AIM_OK) {
                int same = aim_json_ends_ci(dst, suffix) ||
                           (strcmp(suffix, ".aimh5") == 0 && aim_json_ends_ci(dst, ".h5"));
                if (same) {
                    rc = aim_h5_replace_file(image, dst);
                } else {
                    char *typed = NULL;
                    rc = aim_h5_reserve_sibling(dst, suffix, &typed);
                    if (rc == AIM_OK) rc = aim_h5_replace_file(image, typed);
                    if (rc == AIM_OK) rc = aim_json_convert_impl(typed, dst);
                    if (typed) { remove(typed); free(typed); }
                }
            }
        }
    }
    if (image) { remove(image); free(image); }
    free(doc);
    return rc;
}

static int aim_json_next_object(const char **cur, const char **obj, const char **end)
{
    *obj = aim_json_ws(*cur);
    if (**obj != '{') return 0;
    *end = aim_json_value_end(*obj, 1);
    if (!*end) return 0;
    *cur = aim_json_ws(*end);
    if (**cur == ',') *cur = aim_json_ws(*cur + 1);
    return 1;
}

static int32_t aim_json_scalar_wfn(const char *buf, size_t len, aim_wfn **out)
{
    const char *buf_end = buf + len;
    const char *p_geo = aim_json_find_key_in_section(buf, buf_end, "geometry");
    const char *geo_end = aim_json_find_matching_brace(p_geo);
    const char *p_wfn = aim_json_find_key_in_section(buf, buf_end, "wavefunction");
    const char *wfn_end = aim_json_find_matching_brace(p_wfn);
    if (!p_geo || !geo_end || !p_wfn || !wfn_end) {
        return AIM_ERR_PARSE;
    }

    int32_t nat = 0, n_prims = 0, n_mo = 0;
    if (!aim_json_read_i32_after(aim_json_find_key_in_section(p_geo, geo_end, "n_atoms"), &nat) ||
        !aim_json_read_i32_after(aim_json_find_key_in_section(p_wfn, wfn_end, "n_prims"), &n_prims) ||
        !aim_json_read_i32_after(aim_json_find_key_in_section(p_wfn, wfn_end, "n_mo"), &n_mo) ||
        nat <= 0 || nat > INT32_MAX / 3 || (uint64_t)nat * 3 * sizeof(double) > SIZE_MAX ||
        n_prims <= 0 || n_prims > AIM_MAX_SQUARE || (uint64_t)n_prims * n_prims > SIZE_MAX / sizeof(double) ||
        n_mo <= 0 || n_mo > AIM_MAX_SQUARE || (uint64_t)n_mo * n_mo > SIZE_MAX / sizeof(double) || (size_t)n_mo * (size_t)n_prims > len) {
        return AIM_ERR_PARSE;
    }

    double *Z_arr = (double *)calloc((size_t)nat, sizeof(double));
    double *xyz_arr = (double *)calloc((size_t)nat * 3u, sizeof(double));
    int32_t *pc = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *pl = (int32_t *)calloc((size_t)n_prims * 3u, sizeof(int32_t));
    double *pe = (double *)calloc((size_t)n_prims, sizeof(double));
    double *occ = (double *)calloc((size_t)n_mo, sizeof(double));
    double *cmo = (double *)calloc((size_t)n_mo * (size_t)n_prims, sizeof(double));
    const char *p_im = aim_json_find_key_in_section(p_wfn, wfn_end, "mo_prim_coeffs_im");
    double *cim = p_im ? calloc((size_t)n_mo * (size_t)n_prims, sizeof(*cim)) : NULL;
    if (!Z_arr || !xyz_arr || !pc || !pl || !pe || !occ || !cmo || (p_im && !cim)) {
        free(Z_arr); free(xyz_arr); free(pc); free(pl); free(pe); free(occ); free(cmo); free(cim);
        return AIM_ERR_NOMEM;
    }

    int ok = aim_json_read_flat_f64_array(aim_json_find_key_in_section(p_geo, geo_end, "atomic_Z"), nat, Z_arr) &&
             aim_json_read_flat_f64_array(aim_json_find_key_in_section(p_geo, geo_end, "atom_xyz"), 3 * nat, xyz_arr) &&
             aim_json_read_flat_i32_array(aim_json_find_key_in_section(p_wfn, wfn_end, "prim_center"), n_prims, pc) &&
             aim_json_read_flat_i32_array(aim_json_find_key_in_section(p_wfn, wfn_end, "prim_lxyz"), 3 * n_prims, pl) &&
             aim_json_read_flat_f64_array(aim_json_find_key_in_section(p_wfn, wfn_end, "prim_exponents"), n_prims, pe) &&
             aim_json_read_flat_f64_array(aim_json_find_key_in_section(p_wfn, wfn_end, "mo_occ"), n_mo, occ) &&
             aim_json_read_flat_f64_array(aim_json_find_key_in_section(p_wfn, wfn_end, "mo_prim_coeffs"), n_mo * n_prims, cmo) &&
             (!p_im || (aim_json_read_flat_f64_array(p_im, n_mo * n_prims, cim) &&
                        aim_all_finite(cim, (size_t)n_mo * (size_t)n_prims))) &&
             aim_all_finite(Z_arr, (size_t)nat) && aim_coords_ok(xyz_arr, 3u * (size_t)nat) &&
             aim_alphas_ok(pe, (size_t)n_prims) && aim_all_finite(occ, (size_t)n_mo) &&
             aim_all_finite(cmo, (size_t)n_mo * (size_t)n_prims);
    if (!ok) {
        free(Z_arr); free(xyz_arr); free(pc); free(pl); free(pe); free(occ); free(cmo); free(cim);
        return AIM_ERR_PARSE;
    }

    int32_t wst = AIM_OK;
    aim_wfn *wfn = aim_finalize_raw_prim_wfn(
        nat, Z_arr, xyz_arr, n_prims, pc, NULL, pl, pe, n_mo, occ, cmo, cim, NULL, 0, NULL, NULL, NULL, &wst);
    free(pc); free(pl); free(pe);
    if (!wfn) {
        return (wst != AIM_OK) ? wst : AIM_ERR_PARSE;
    }
    {
        char constraint[sizeof(wfn->gasscf_constraint)];
        const char *p_gc = aim_json_find_key_in_section(p_wfn, wfn_end, "gasscf_constraint");
        if (p_gc && aim_json_read_string_after(p_gc, constraint, sizeof(constraint))) {
            snprintf(wfn->gasscf_constraint, sizeof(wfn->gasscf_constraint), "%s", constraint);
        }
    }
    *out = wfn;
    return AIM_OK;
}


/* Key `name` in [p, end); a file written before 0.0.2 may carry the IQA spelling `legacy_name` instead. */
static const char *aim_json_find_key_bie_compat(const char *p, const char *end, const char *name,
                                                const char *legacy_name)
{
    const char *k = aim_json_find_key_in_section(p, end, name);
    if (!k && legacy_name) k = aim_json_find_key_in_section(p, end, legacy_name);
    return k;
}

static int32_t aim_json_import_impl(const char *json_path, const char *h5_out_path)
{
    if (!json_path || !*json_path || !h5_out_path || !*h5_out_path) return AIM_ERR_ARG;
    if (!aim_has_hdf5()) return AIM_ERR_UNSUPPORTED;

    size_t len = 0;
    int32_t rc = AIM_OK;
    char *buf = aim_wfx_read_raw_file_buf(json_path, &len, &rc);
    if (!buf) return (rc != AIM_OK) ? rc : AIM_ERR_IO;
    if (!aim_json_is_container(buf, len)) { free(buf); return AIM_ERR_PARSE; }
    const char *buf_end = buf + len;

    aim_wfn *wfn = NULL;
    rc = aim_json_scalar_wfn(buf, len, &wfn);
    if (rc != AIM_OK) { free(buf); return rc; }

    rc = aim_h5_project_create(h5_out_path, "AIM JSON Container Import");
    if (rc == AIM_OK) {
        rc = aim_h5_add_wfn_molecule(h5_out_path, "root", wfn, "AIM JSON Container Import");
    }
    aim_wfn_destroy(wfn);
    if (rc != AIM_OK) {
        free(buf);
        return rc;
    }

    /* Restore optional topology and basin results */
    const char *p_top = aim_json_find_key_in_section(buf, buf_end, "topology");
    const char *top_end = aim_json_find_matching_brace(p_top);
    if (p_top) {
        int32_t n = 0;
        aim_cp_search_report rep = {0};
        const char *list = aim_json_find_key_in_section(p_top, top_end, "cps");
        if (!top_end || !list || *list != '[' ||
            !aim_json_read_i32_after(aim_json_find_key_in_section(p_top, top_end, "n_cps"), &n) ||
            n < 0 || (size_t)n > len ||
            !aim_json_read_flat_i32_array(aim_json_find_key_in_section(p_top, top_end, "counts_nbrc"), 4, rep.counts_nbrc) ||
            !aim_json_read_i32_after(aim_json_find_key_in_section(p_top, top_end, "euler"), &rep.euler)) {
            free(buf);
            return AIM_ERR_PARSE;
        }
        aim_cp *cps = n ? (aim_cp *)calloc((size_t)n, sizeof(*cps)) : NULL;
        if (n && !cps) { free(buf); return AIM_ERR_NOMEM; }
        const char *cur = aim_json_ws(list + 1);
        for (int32_t i = 0; i < n && rc == AIM_OK; ++i) {
            const char *obj, *end;
            if (!aim_json_next_object(&cur, &obj, &end)) { rc = AIM_ERR_PARSE; break; }
            aim_cp *cp = cps + i;
            const char *passed = aim_json_find_key_in_section(obj, end, "local_test_passed");
            const char *radius = aim_json_find_key_in_section(obj, end, "krawczyk_radius");
            cp->krawczyk_radius = -1.0;
            if (!aim_json_read_i32_after(aim_json_find_key_in_section(obj, end, "rank"), &cp->rank) ||
                !aim_json_read_i32_after(aim_json_find_key_in_section(obj, end, "signature"), &cp->signature) ||
                !aim_json_read_i32_after(aim_json_find_key_in_section(obj, end, "type"), &cp->type) ||
                !aim_json_read_flat_f64_array(aim_json_find_key_in_section(obj, end, "xyz"), 3, cp->xyz) ||
                !aim_json_read_flat_f64_array(aim_json_find_key_in_section(obj, end, "hess_eig"), 3, cp->hess_eig) ||
                !aim_json_read_f64_after(aim_json_find_key_in_section(obj, end, "rho"), &cp->rho) ||
                !aim_json_read_f64_after(aim_json_find_key_in_section(obj, end, "grad_norm"), &cp->grad_norm) ||
                !aim_json_read_f64_after(aim_json_find_key_in_section(obj, end, "laplacian"), &cp->laplacian) ||
                (passed && !aim_json_read_i32_after(passed, &cp->local_test_passed)) ||
                (radius && !aim_json_read_f64_after(radius, &cp->krawczyk_radius))) rc = AIM_ERR_PARSE;
            if (!cp->local_test_passed) ++rep.n_local_test_failed;
        }
        if (*cur != ']') rc = AIM_ERR_PARSE;
        if (rep.n_local_test_failed) rep.status_flags |= AIM_CPS_LOCAL_TEST_FAILED;
        rep.n_written = rep.n_found = n;
        if (rc == AIM_OK) rc = aim_h5_write_topology(h5_out_path, n, cps, &rep);
        free(cps);
    }

    const char *p_bas = aim_json_find_key_in_section(buf, buf_end, "basins");
    if (p_bas && rc == AIM_OK) {
        const char *end_bas = aim_json_find_matching_brace(p_bas);
        const char *list = aim_json_find_key_in_section(p_bas, end_bas, "atoms");
        int32_t n = 0, has_bie = 0;
        if (!end_bas || !list || *list != '[' ||
            !aim_json_read_i32_after(aim_json_find_key_in_section(p_bas, end_bas, "n_atoms"), &n) ||
            n <= 0 || (size_t)n > len ||
            !aim_json_read_i32_after(aim_json_find_key_bie_compat(p_bas, end_bas, "has_bie", "has_iqa"), &has_bie)) {
            free(buf);
            return AIM_ERR_PARSE;
        }
        aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)n, sizeof(*atoms));
        if (!atoms) { free(buf); return AIM_ERR_NOMEM; }
        const char *cur = aim_json_ws(list + 1);
        for (int32_t i = 0; i < n && rc == AIM_OK; ++i) {
            const char *obj, *end;
            if (!aim_json_next_object(&cur, &obj, &end)) { rc = AIM_ERR_PARSE; break; }
            aim_atom_result *at = atoms + i;
            at->reserved_energy = NAN;
            at->center[0] = at->center[1] = at->center[2] = NAN;
            const char *center = aim_json_find_key_in_section(obj, end, "center");
            if ((center && !aim_json_read_flat_f64_array(center, 3, at->center)) ||
                !aim_json_read_flat_f64_array(aim_json_find_key_in_section(obj, end, "dipole"), 3, at->dipole) ||
                !aim_json_read_i32_after(aim_json_find_key_in_section(obj, end, "atom_index"), &at->atom_index))
                rc = AIM_ERR_PARSE;
            const char *const names[] = {"nuclear_charge", "N", "q", "volume", "G", "K", "L",
                                         "V_BIE", "E_BIE", "dV_surf", "lambda_loc"};
            /* pre-0.0.2 spelling of the two BIE keys (one-way legacy read) */
            const char *const legacy[] = {NULL, NULL, NULL, NULL, NULL, NULL, NULL,
                                          "V_IQA", "E_IQA", NULL, NULL};
            double *const values[] = {&at->nuclear_charge, &at->N, &at->q, &at->volume, &at->G, &at->K,
                                      &at->L, &at->V_BIE, &at->E_BIE, &at->dV_surf, &at->lambda_loc};
            for (size_t j = 0; j < sizeof(names)/sizeof(names[0]); ++j)
                if (!aim_json_read_f64_after(aim_json_find_key_bie_compat(obj, end, names[j], legacy[j]), values[j]))
                    rc = AIM_ERR_PARSE;
            /* K3 host column: absent in files written before 0.0.2, where every row is a basin */
            const char *host_key = aim_json_find_key_in_section(obj, end, "host_basin");
            if (host_key && !aim_json_read_i32_after(host_key, &at->host_basin)) rc = AIM_ERR_PARSE;
        }
        if (*cur != ']') rc = AIM_ERR_PARSE;
        if (rc == AIM_OK) rc = aim_h5_write_basins(h5_out_path, n, atoms, NULL, has_bie);
        /* the partition of the energies, when the table says it and says it was recorded (not inferred) */
        if (rc == AIM_OK && has_bie) {
            const char *pk = aim_json_find_key_in_section(p_bas, list, "partition");
            const char *ik = aim_json_find_key_in_section(p_bas, list, "partition_inferred");
            int32_t inferred = 0;
            if (pk && *pk == '"' && !(ik && aim_json_read_i32_after(ik, &inferred) && inferred)) {
                char name[64];
                size_t k = 0;
                for (const char *q = pk + 1; *q && *q != '"' && k + 1 < sizeof(name); ++q) name[k++] = *q;
                name[k] = '\0';
                (void)aim_h5_write_bie_partition(h5_out_path, name);
            }
        }
        free(atoms);
    }

    free(buf);
    return rc;
}

static int32_t aim_json_convert_impl(const char *src_path, const char *dst_path)
{
    if (!src_path || !*src_path || !dst_path || !*dst_path) return AIM_ERR_ARG;

    int src_json = aim_json_ends_ci(src_path, ".json");
    int src_h5   = !src_json && aim_is_h5_file(src_path);
    if (!src_json && aim_h5_file_has_magic(src_path) && (!aim_has_hdf5() || !src_h5)) return AIM_ERR_UNSUPPORTED;
    int dst_json = aim_json_ends_ci(dst_path, ".json");
    int dst_wfx = aim_json_ends_ci(dst_path, ".wfx");
    int dst_wfn = aim_json_ends_ci(dst_path, ".wfn");
    if (src_json && !dst_json) {
        int found = 0;
        int32_t rc = aim_json_restore_image(src_path, dst_path, &found);
        if (rc != AIM_OK || found) return rc;
    }
    if (src_json && dst_json) {
        size_t len = 0;
        char *buf = NULL, *image = NULL;
        uintmax_t bytes = 0;
        int32_t rc = aim_json_document(src_path, dst_path, &buf, &len, &image, &bytes);
        if (rc == AIM_OK && !aim_json_is_container(buf, len)) rc = AIM_ERR_PARSE;
        if (image) { remove(image); free(image); }
        free(buf);
        if (rc != AIM_OK) return rc;
        goto copy_file;
    }
    if (dst_json) return aim_json_export_impl(src_path, dst_path);
    if (dst_wfn && !src_json) {
        int32_t status = AIM_OK;
        aim_wfn *wfn = aim_wfn_load_file(src_path, NULL, NULL, NULL, &status);
        if (!wfn) return status != AIM_OK ? status : AIM_ERR_UNSUPPORTED;
        status = aim_wfn_write_wide_wfn(wfn, dst_path);
        aim_wfn_destroy(wfn);
        return status;
    }
    if (src_json) {
        if (dst_wfx || dst_wfn) {
            if (!aim_has_hdf5() || dst_wfn) {
                /* Direct JSON -> WFX fallback on non-HDF5 hosts */
                size_t len = 0;
                int32_t rrc = AIM_OK;
                char *jbuf = aim_wfx_read_raw_file_buf(src_path, &len, &rrc);
                if (!jbuf) return (rrc != AIM_OK) ? rrc : AIM_ERR_IO;
                if (!aim_json_is_container(jbuf, len)) { free(jbuf); return AIM_ERR_PARSE; }
                aim_wfn *w = NULL;
                rrc = aim_json_scalar_wfn(jbuf, len, &w);
                free(jbuf);
                if (rrc == AIM_OK) {
                    rrc = dst_wfn ? aim_wfn_write_wide_wfn(w, dst_path) : aim_wfn_write_wfx3(w, dst_path);
                    aim_wfn_destroy(w);
                }
                return rrc;
            }
            char *tmp_h5 = NULL;
            int32_t rc = aim_h5_reserve_sibling(dst_path, ".aimh5", &tmp_h5);
            if (rc != AIM_OK) return rc;
            rc = aim_json_import_impl(src_path, tmp_h5);
            if (rc == AIM_OK) rc = aim_h5_to_wfx(tmp_h5, dst_path);
            remove(tmp_h5);
            free(tmp_h5);
            return rc;
        }
        return aim_has_hdf5() ? aim_json_import_impl(src_path, dst_path) : AIM_ERR_UNSUPPORTED;
    }
    if (src_h5 && dst_wfx) {
        return aim_h5_to_wfx(src_path, dst_path);
    }
    if (!src_h5 && !dst_wfx) {
        return aim_wfx_to_h5(src_path, dst_path);
    }
    if (dst_wfx && aim_json_ends_ci(src_path, ".wfn")) {
        int32_t status = AIM_OK;
        aim_wfn *wfn = aim_wfn_load_file(src_path, NULL, NULL, NULL, &status);
        if (!wfn) return status != AIM_OK ? status : AIM_ERR_UNSUPPORTED;
        status = aim_wfn_write_wfx3(wfn, dst_path);
        aim_wfn_destroy(wfn);
        return status;
    }
    /* a Molden file is no WFX: the destination holds the AIM-WFX text of its conversion, with the import record */
    if (dst_wfx && !src_json && aim_is_molden_file(src_path)) return aim_molden_to_wfx(src_path, dst_path, NULL, NULL);
copy_file:;
    FILE *in = fopen(src_path, "rb");
    if (!in) return AIM_ERR_IO;
    FILE *out = fopen(dst_path, "wb");
    if (!out) { fclose(in); return AIM_ERR_IO; }
    char buf[65536];
    size_t nr;
    while ((nr = fread(buf, 1, sizeof(buf), in)) > 0) {
        if (fwrite(buf, 1, nr, out) != nr) {
            fclose(in);
            fclose(out);
            return AIM_ERR_IO;
        }
    }
    int failed = ferror(in) || ferror(out);
    if (fclose(in) != 0) failed = 1;
    if (fclose(out) != 0) failed = 1;
    return failed ? AIM_ERR_IO : AIM_OK;
}

AIM_INTERNAL char *aim_json_read_as_wfx(const char *path, size_t *len, int32_t *status)
{
    char *stage = NULL, *buf = NULL;
    int32_t rc = aim_h5_reserve_sibling(path, ".wfx", &stage);
    if (rc == AIM_ERR_IO) rc = aim_h5_reserve_sibling("aim-read", ".wfx", &stage);
    if (rc == AIM_OK) rc = aim_json_convert_impl(path, stage);
    if (rc == AIM_OK) buf = aim_wfx_read_raw_file_buf(stage, len, &rc);
    if (stage) { remove(stage); free(stage); }
    if (status) *status = rc;
    return buf;
}

static int32_t aim_json_write_atomically(const char *src, const char *dst, const char *suffix,
                                        int32_t (*writer)(const char *, const char *))
{
    if (!src || !*src || !dst || !*dst) return AIM_ERR_ARG;
    if (aim_h5_file_has_magic(dst) && (!aim_has_hdf5() || !aim_is_h5_file(dst))) return AIM_ERR_UNSUPPORTED;
    char *stage = NULL;
    int32_t rc = aim_h5_reserve_sibling(dst, suffix, &stage);
    if (rc != AIM_OK) return rc;
    rc = writer(src, stage);
    if (rc == AIM_OK) rc = aim_h5_replace_file(stage, dst);
    if (rc != AIM_OK) remove(stage);
    free(stage);
    return rc;
}

int32_t aim_json_export_file(const char *src, const char *dst)
{
    return aim_json_write_atomically(src, dst, ".json", aim_json_export_impl);
}

static int32_t aim_json_import_native_or_structured(const char *src, const char *dst)
{
    int found = 0;
    int32_t rc = aim_json_restore_image(src, dst, &found);
    return rc != AIM_OK || found ? rc : aim_json_import_impl(src, dst);
}

int32_t aim_json_import_to_h5(const char *src, const char *dst)
{
    if (!aim_has_hdf5()) return AIM_ERR_UNSUPPORTED;
    return aim_json_write_atomically(src, dst, ".aimh5", aim_json_import_native_or_structured);
}

int32_t aim_convert_container(const char *src, const char *dst)
{
    aim_error_detail_clear();
    const char *const extensions[] = {".wfn", ".wfx", ".json", ".aimh5", ".h5"};
    for (size_t i = 0; i < sizeof(extensions) / sizeof(extensions[0]); ++i) {
        if (aim_json_ends_ci(dst, extensions[i]))
            return aim_json_write_atomically(src, dst, extensions[i], aim_json_convert_impl);
    }
    return AIM_ERR_ARG;
}
