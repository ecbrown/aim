/*
 * aim_sparse_ao.c -- sparse variable-size AO block matrices for localized SCF work
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_sparse_ao.h"

typedef struct aim_sparse_ao_scalar {
    int32_t col;
    double re, im;
} aim_sparse_ao_scalar;

struct aim_sparse_ao_pattern {
    int32_t n_atoms, n_shells, nao;
    int32_t symmetric;
    int32_t *shell_atom;
    int32_t *shell_nfunc;
    int64_t *shell_ao_ptr;
    int32_t *shell_ao;
    int32_t *ao_shell;
    int32_t *ao_local;
    int64_t n_entry;
    int64_t *row_ptr;
    int32_t *col;
    int32_t *entry_row;
    int64_t *pair_id;
    uint8_t *transpose;
    int64_t n_pair;
    int32_t *pair_row, *pair_col;
    int64_t *pair_off;
    int64_t n_pair_value;
    int64_t n_directed_value;
    int64_t *entry_off;
};

struct aim_sparse_ao_matrix {
    const aim_sparse_ao_pattern *pattern;
    int32_t is_complex, is_hermitian, owns_pattern;
    double *re, *im;
    double error_bound;
};

static int aim_sparse_size_ok(int64_t n, size_t item)
{
    return n >= 0 && (uint64_t)n <= (uint64_t)(SIZE_MAX / item);
}

static int aim_sparse_add_i64(int64_t a, int64_t b, int64_t *out)
{
    if (a < 0 || b < 0 || a > INT64_MAX - b) return 0;
    *out = a + b;
    return 1;
}

static int aim_sparse_cmp_i32(const void *pa, const void *pb)
{
    int32_t a = *(const int32_t *)pa, b = *(const int32_t *)pb;
    return (a > b) - (a < b);
}

static int aim_sparse_cmp_scalar(const void *pa, const void *pb)
{
    const aim_sparse_ao_scalar *a = (const aim_sparse_ao_scalar *)pa;
    const aim_sparse_ao_scalar *b = (const aim_sparse_ao_scalar *)pb;
    return (a->col > b->col) - (a->col < b->col);
}

static int aim_sparse_find_entry(const aim_sparse_ao_pattern *p, int32_t row, int32_t col, int64_t *entry_out)
{
    int64_t lo, hi;
    if (!p || row < 0 || row >= p->n_shells || col < 0 || col >= p->n_shells) return 0;
    lo = p->row_ptr[row]; hi = p->row_ptr[row + 1];
    while (lo < hi) {
        int64_t mid = lo + (hi - lo) / 2;
        if (p->col[mid] < col) lo = mid + 1;
        else hi = mid;
    }
    if (lo >= p->row_ptr[row + 1] || p->col[lo] != col) return 0;
    if (entry_out) *entry_out = lo;
    return 1;
}

static int aim_sparse_pattern_shapes_equal(const aim_sparse_ao_pattern *a, const aim_sparse_ao_pattern *b)
{
    if (!a || !b || a->n_atoms != b->n_atoms || a->n_shells != b->n_shells || a->nao != b->nao) return 0;
    return memcmp(a->shell_atom, b->shell_atom, (size_t)a->n_shells * sizeof(*a->shell_atom)) == 0 &&
           memcmp(a->shell_nfunc, b->shell_nfunc, (size_t)a->n_shells * sizeof(*a->shell_nfunc)) == 0 &&
           memcmp(a->shell_ao_ptr, b->shell_ao_ptr, ((size_t)a->n_shells + 1u) * sizeof(*a->shell_ao_ptr)) == 0 &&
           memcmp(a->shell_ao, b->shell_ao, (size_t)a->nao * sizeof(*a->shell_ao)) == 0;
}

static void aim_sparse_pattern_free(aim_sparse_ao_pattern *p)
{
    if (!p) return;
    free(p->shell_atom); free(p->shell_nfunc); free(p->shell_ao_ptr); free(p->shell_ao);
    free(p->ao_shell); free(p->ao_local); free(p->row_ptr); free(p->col); free(p->entry_row); free(p->pair_id);
    free(p->transpose); free(p->pair_row); free(p->pair_col); free(p->pair_off); free(p->entry_off); free(p);
}

/* Build a block-CSR pattern from sorted, unique row lists. If symmetric is requested, add missing transpose edges
 * before storage and enforce the same per-row cap after closure. */
static int32_t aim_sparse_pattern_from_rows(const aim_sparse_ao_pattern *shape, const int64_t *row_ptr,
                                             const int32_t *col, int64_t n_entry, int32_t symmetric,
                                             int64_t max_blocks_per_row, aim_sparse_ao_pattern **out,
                                             aim_sparse_ao_report *report)
{
    aim_sparse_ao_pattern *p = NULL;
    int64_t *candidate_ptr = NULL, *cursor = NULL, *rp = NULL;
    int32_t *candidate_col = NULL;
    int64_t maxrow = 0, total_candidates = 0, n_unique = 0;
    if (!shape || !row_ptr || !out || n_entry < 0 || max_blocks_per_row < 1) return AIM_ERR_ARG;
    *out = NULL;
    if (symmetric != 0 && symmetric != 1) return AIM_ERR_ARG;
    if (row_ptr[0] != 0 || row_ptr[shape->n_shells] != n_entry ||
        !aim_sparse_size_ok(n_entry, sizeof(*candidate_col)) ||
        (uint64_t)shape->n_shells + 1u > SIZE_MAX / sizeof(int64_t)) return AIM_ERR_RANGE;
    candidate_ptr = (int64_t *)calloc((size_t)shape->n_shells + 1u, sizeof(*candidate_ptr));
    cursor = (int64_t *)malloc((size_t)shape->n_shells * sizeof(*cursor));
    if (!candidate_ptr || !cursor) { free(candidate_ptr); free(cursor); return AIM_ERR_NOMEM; }
    for (int32_t r = 0; r < shape->n_shells; ++r) {
        if (row_ptr[r] < 0 || row_ptr[r + 1] < row_ptr[r] || row_ptr[r + 1] > n_entry) {
            free(candidate_ptr); free(cursor); return AIM_ERR_ARG;
        }
        for (int64_t k = row_ptr[r]; k < row_ptr[r + 1]; ++k) {
            if (col[k] < 0 || col[k] >= shape->n_shells || (k > row_ptr[r] && col[k] <= col[k - 1])) {
                free(candidate_ptr); free(cursor); return AIM_ERR_ARG;
            }
            if (!aim_sparse_add_i64(candidate_ptr[r + 1], 1, &candidate_ptr[r + 1])) {
                free(candidate_ptr); free(cursor); return AIM_ERR_RANGE;
            }
            if (symmetric && col[k] != r &&
                !aim_sparse_add_i64(candidate_ptr[col[k] + 1], 1, &candidate_ptr[col[k] + 1])) {
                free(candidate_ptr); free(cursor); return AIM_ERR_RANGE;
            }
        }
    }
    for (int32_t r = 0; r < shape->n_shells; ++r) {
        if (!aim_sparse_add_i64(candidate_ptr[r], candidate_ptr[r + 1], &candidate_ptr[r + 1]) ||
            !aim_sparse_add_i64(total_candidates, candidate_ptr[r + 1] - candidate_ptr[r], &total_candidates)) {
            free(candidate_ptr); free(cursor); return AIM_ERR_RANGE;
        }
    }
    if (!aim_sparse_size_ok(total_candidates, sizeof(*candidate_col))) { free(candidate_ptr); free(cursor); return AIM_ERR_RANGE; }
    candidate_col = (int32_t *)malloc((size_t)(total_candidates ? total_candidates : 1) * sizeof(*candidate_col));
    if (!candidate_col) { free(candidate_ptr); free(cursor); return AIM_ERR_NOMEM; }
    memcpy(cursor, candidate_ptr, (size_t)shape->n_shells * sizeof(*cursor));
    for (int32_t r = 0; r < shape->n_shells; ++r) for (int64_t k = row_ptr[r]; k < row_ptr[r + 1]; ++k) {
        int32_t c = col[k];
        candidate_col[cursor[r]++] = c;
        if (symmetric && c != r) candidate_col[cursor[c]++] = r;
    }
    rp = (int64_t *)calloc((size_t)shape->n_shells + 1u, sizeof(*rp));
    if (!rp) { free(candidate_ptr); free(cursor); free(candidate_col); return AIM_ERR_NOMEM; }
    for (int32_t r = 0; r < shape->n_shells; ++r) {
        int64_t start = candidate_ptr[r], n = candidate_ptr[r + 1] - start;
        qsort(candidate_col + start, (size_t)n, sizeof(*candidate_col), aim_sparse_cmp_i32);
        int64_t write = n_unique;
        for (int64_t k = 0; k < n; ++k) {
            int32_t c = candidate_col[start + k];
            if (write == n_unique || c != candidate_col[write - 1]) candidate_col[write++] = c;
        }
        int64_t row_count = write - n_unique;
        if (row_count > max_blocks_per_row || !aim_sparse_add_i64(n_unique, row_count, &n_unique)) {
            free(candidate_ptr); free(cursor); free(candidate_col); free(rp); return AIM_ERR_RANGE;
        }
        rp[r + 1] = n_unique;
        if (row_count > maxrow) maxrow = row_count;
    }
    maxrow = 0;
    for (int32_t r = 0; r < shape->n_shells; ++r) if (rp[r + 1] - rp[r] > maxrow) maxrow = rp[r + 1] - rp[r];
    p = (aim_sparse_ao_pattern *)calloc(1, sizeof(*p));
    if (!p) { free(candidate_ptr); free(cursor); free(candidate_col); free(rp); return AIM_ERR_NOMEM; }
    p->n_atoms = shape->n_atoms; p->n_shells = shape->n_shells; p->nao = shape->nao; p->symmetric = symmetric != 0;
    p->shell_atom = (int32_t *)malloc((size_t)p->n_shells * sizeof(*p->shell_atom));
    p->shell_nfunc = (int32_t *)malloc((size_t)p->n_shells * sizeof(*p->shell_nfunc));
    p->shell_ao_ptr = (int64_t *)malloc(((size_t)p->n_shells + 1u) * sizeof(*p->shell_ao_ptr));
    p->shell_ao = (int32_t *)malloc((size_t)p->nao * sizeof(*p->shell_ao));
    p->ao_shell = (int32_t *)malloc((size_t)p->nao * sizeof(*p->ao_shell));
    p->ao_local = (int32_t *)malloc((size_t)p->nao * sizeof(*p->ao_local));
    p->row_ptr = rp; rp = NULL;
    p->col = (int32_t *)malloc((size_t)(n_unique ? n_unique : 1) * sizeof(*p->col));
    p->entry_row = (int32_t *)malloc((size_t)(n_unique ? n_unique : 1) * sizeof(*p->entry_row));
    p->pair_id = (int64_t *)malloc((size_t)(n_unique ? n_unique : 1) * sizeof(*p->pair_id));
    p->transpose = (uint8_t *)malloc((size_t)(n_unique ? n_unique : 1) * sizeof(*p->transpose));
    p->entry_off = (int64_t *)calloc((size_t)n_unique + 1u, sizeof(*p->entry_off));
    if (!p->shell_atom || !p->shell_nfunc || !p->shell_ao_ptr || !p->shell_ao || !p->ao_shell || !p->ao_local ||
        !p->col || !p->entry_row || !p->pair_id || !p->transpose || !p->entry_off) {
        free(candidate_ptr); free(cursor); free(candidate_col); free(rp); aim_sparse_pattern_free(p); return AIM_ERR_NOMEM;
    }
    memcpy(p->shell_atom, shape->shell_atom, (size_t)p->n_shells * sizeof(*p->shell_atom));
    memcpy(p->shell_nfunc, shape->shell_nfunc, (size_t)p->n_shells * sizeof(*p->shell_nfunc));
    memcpy(p->shell_ao_ptr, shape->shell_ao_ptr, ((size_t)p->n_shells + 1u) * sizeof(*p->shell_ao_ptr));
    memcpy(p->shell_ao, shape->shell_ao, (size_t)p->nao * sizeof(*p->shell_ao));
    memcpy(p->ao_shell, shape->ao_shell, (size_t)p->nao * sizeof(*p->ao_shell));
    memcpy(p->ao_local, shape->ao_local, (size_t)p->nao * sizeof(*p->ao_local));
    p->n_entry = n_unique;
    memcpy(p->col, candidate_col, (size_t)n_unique * sizeof(*p->col));
    for (int32_t r = 0; r < p->n_shells; ++r) for (int64_t i = p->row_ptr[r]; i < p->row_ptr[r + 1]; ++i) {
        p->entry_row[i] = r; p->transpose[i] = (uint8_t)(r < p->col[i]); p->pair_id[i] = -1;
    }
    /* Canonical pair ids are assigned in lower-triangle lexicographic order, independent of directed CSR order. */
    p->n_pair = 0;
    for (int64_t i = 0; i < n_unique; ++i) {
        int32_t r = p->entry_row[i], c = p->col[i];
        if (r >= c) p->pair_id[i] = p->n_pair++;
    }
    p->pair_row = (int32_t *)malloc((size_t)(p->n_pair ? p->n_pair : 1) * sizeof(*p->pair_row));
    p->pair_col = (int32_t *)malloc((size_t)(p->n_pair ? p->n_pair : 1) * sizeof(*p->pair_col));
    if (!p->pair_row || !p->pair_col) { free(candidate_ptr); free(cursor); free(candidate_col); aim_sparse_pattern_free(p); return AIM_ERR_NOMEM; }
    for (int64_t i = 0; i < n_unique; ++i) if (p->pair_id[i] >= 0) {
        p->pair_row[p->pair_id[i]] = p->entry_row[i];
        p->pair_col[p->pair_id[i]] = p->col[i];
    }
    /* A symmetric graph has one canonical id shared by its upper entry. */
    if (p->symmetric) {
        for (int64_t i = 0; i < n_unique; ++i) {
            if (p->pair_id[i] < 0) {
                int32_t r = p->entry_row[i], c = p->col[i]; int64_t found;
                if (!aim_sparse_find_entry(p, c, r, &found) || p->pair_id[found] < 0) {
                    free(candidate_ptr); free(cursor); free(candidate_col); aim_sparse_pattern_free(p); return AIM_ERR_CONVERGE;
                }
                p->pair_id[i] = p->pair_id[found];
            }
        }
    }
    for (int64_t i = 0; i < n_unique; ++i) {
        int32_t r = p->entry_row[i], c = p->col[i];
        int64_t sz = (int64_t)p->shell_nfunc[r] * p->shell_nfunc[c];
        if (!aim_sparse_add_i64(p->entry_off[i], sz, &p->entry_off[i + 1])) { free(candidate_ptr); free(cursor); free(candidate_col); aim_sparse_pattern_free(p); return AIM_ERR_RANGE; }
    }
    p->n_directed_value = n_unique ? p->entry_off[n_unique] : 0;
    p->pair_off = (int64_t *)calloc((size_t)p->n_pair + 1u, sizeof(*p->pair_off));
    if (!p->pair_off) { free(candidate_ptr); free(cursor); free(candidate_col); aim_sparse_pattern_free(p); return AIM_ERR_NOMEM; }
    /* Pair ids are assigned by canonical row encounter; derive canonical dimensions by locating each lower entry. */
    for (int64_t i = 0; i < n_unique; ++i) {
        int32_t r = p->entry_row[i], c = p->col[i];
        if (r >= c) {
            int64_t id = p->pair_id[i], sz = (int64_t)p->shell_nfunc[r] * p->shell_nfunc[c];
            if (id < 0 || id >= p->n_pair) { free(candidate_ptr); free(cursor); free(candidate_col); aim_sparse_pattern_free(p); return AIM_ERR_CONVERGE; }
            p->pair_off[id + 1] = sz;
        }
    }
    for (int64_t i = 0; i < p->n_pair; ++i) {
        int64_t sz = p->pair_off[i + 1];
        if (!aim_sparse_add_i64(p->pair_off[i], sz, &p->pair_off[i + 1])) { free(candidate_ptr); free(cursor); free(candidate_col); aim_sparse_pattern_free(p); return AIM_ERR_RANGE; }
    }
    p->n_pair_value = p->pair_off[p->n_pair];
    free(candidate_ptr); free(cursor); free(candidate_col);
    *out = p;
    if (report) {
        memset(report, 0, sizeof(*report)); report->candidate_blocks = total_candidates;
        report->stored_blocks = p->symmetric ? p->n_pair : p->n_entry;
        report->stored_scalars = p->symmetric ? p->n_pair_value : p->n_directed_value;
        report->peak_row_workspace = maxrow;
    }
    return AIM_OK;
}

static int32_t aim_sparse_pattern_clone_shape(const aim_sparse_ao_pattern *src, aim_sparse_ao_pattern **shape_out)
{
    aim_sparse_ao_pattern *p;
    if (!src || !shape_out) return AIM_ERR_ARG;
    p = (aim_sparse_ao_pattern *)calloc(1, sizeof(*p));
    if (!p) return AIM_ERR_NOMEM;
    p->n_atoms = src->n_atoms; p->n_shells = src->n_shells; p->nao = src->nao;
    p->shell_atom = (int32_t *)malloc((size_t)p->n_shells * sizeof(*p->shell_atom));
    p->shell_nfunc = (int32_t *)malloc((size_t)p->n_shells * sizeof(*p->shell_nfunc));
    p->shell_ao_ptr = (int64_t *)malloc(((size_t)p->n_shells + 1u) * sizeof(*p->shell_ao_ptr));
    p->shell_ao = (int32_t *)malloc((size_t)p->nao * sizeof(*p->shell_ao));
    p->ao_shell = (int32_t *)malloc((size_t)p->nao * sizeof(*p->ao_shell));
    p->ao_local = (int32_t *)malloc((size_t)p->nao * sizeof(*p->ao_local));
    if (!p->shell_atom || !p->shell_nfunc || !p->shell_ao_ptr || !p->shell_ao || !p->ao_shell || !p->ao_local) {
        aim_sparse_pattern_free(p); return AIM_ERR_NOMEM;
    }
    memcpy(p->shell_atom, src->shell_atom, (size_t)p->n_shells * sizeof(*p->shell_atom));
    memcpy(p->shell_nfunc, src->shell_nfunc, (size_t)p->n_shells * sizeof(*p->shell_nfunc));
    memcpy(p->shell_ao_ptr, src->shell_ao_ptr, ((size_t)p->n_shells + 1u) * sizeof(*p->shell_ao_ptr));
    memcpy(p->shell_ao, src->shell_ao, (size_t)p->nao * sizeof(*p->shell_ao));
    memcpy(p->ao_shell, src->ao_shell, (size_t)p->nao * sizeof(*p->ao_shell));
    memcpy(p->ao_local, src->ao_local, (size_t)p->nao * sizeof(*p->ao_local));
    *shape_out = p;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_ao_pattern_from_atoms(
    int32_t n_atoms, int32_t n_shells, int32_t nao,
    const int32_t *shell_atom, const int32_t *shell_nfunc,
    const int64_t *shell_ao_ptr, const int32_t *shell_ao,
    const int64_t *atom_row_ptr, const int32_t *atom_col,
    int64_t n_atom_edges, int32_t max_atom_neighbors, int64_t max_blocks_per_row,
    aim_sparse_ao_pattern **out, aim_sparse_ao_report *report_out)
{
    aim_sparse_ao_pattern shape;
    int32_t *ao_shell = NULL, *ao_local = NULL, *atom_shell = NULL;
    int64_t *atom_shell_ptr = NULL, *rows = NULL;
    int32_t *cols = NULL;
    int64_t nedge_seen = 0, max_workspace = 0;
    int32_t rc = AIM_ERR_ARG;
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (n_atoms < 1 || n_shells < 1 || nao < 1 || max_atom_neighbors < 0 || max_blocks_per_row < 1 ||
        !shell_atom || !shell_nfunc || !shell_ao_ptr || !shell_ao || !atom_row_ptr ||
        (n_atom_edges > 0 && !atom_col) || n_atom_edges < 0) return AIM_ERR_ARG;
    if (!aim_sparse_size_ok(n_shells, sizeof(int32_t)) || !aim_sparse_size_ok(nao, sizeof(int32_t)) ||
        !aim_sparse_size_ok(n_atom_edges, sizeof(int32_t)) || (uint64_t)n_atoms + 1u > SIZE_MAX / sizeof(int64_t)) return AIM_ERR_RANGE;
    memset(&shape, 0, sizeof(shape));
    shape.n_atoms = n_atoms; shape.n_shells = n_shells; shape.nao = nao;
    shape.shell_atom = (int32_t *)shell_atom; shape.shell_nfunc = (int32_t *)shell_nfunc;
    shape.shell_ao_ptr = (int64_t *)shell_ao_ptr; shape.shell_ao = (int32_t *)shell_ao;
    ao_shell = (int32_t *)malloc((size_t)nao * sizeof(*ao_shell));
    ao_local = (int32_t *)malloc((size_t)nao * sizeof(*ao_local));
    atom_shell_ptr = (int64_t *)calloc((size_t)n_atoms + 1u, sizeof(*atom_shell_ptr));
    atom_shell = (int32_t *)malloc((size_t)n_shells * sizeof(*atom_shell));
    if (!ao_shell || !ao_local || !atom_shell_ptr || !atom_shell) { rc = AIM_ERR_NOMEM; goto done; }
    if (shell_ao_ptr[0] != 0 || shell_ao_ptr[n_shells] != nao) goto done;
    int64_t expected_ao = 0;
    for (int32_t s = 0; s < n_shells; ++s) {
        if (shell_atom[s] < 0 || shell_atom[s] >= n_atoms || shell_nfunc[s] < 1 ||
            shell_ao_ptr[s] != expected_ao || shell_nfunc[s] > nao - expected_ao) goto done;
        expected_ao += shell_nfunc[s];
        ++atom_shell_ptr[shell_atom[s] + 1];
    }
    if (expected_ao != nao) goto done;
    for (int32_t a = 0; a < n_atoms; ++a) atom_shell_ptr[a + 1] += atom_shell_ptr[a];
    int64_t *cursor = (int64_t *)malloc((size_t)n_atoms * sizeof(*cursor));
    uint8_t *seen = (uint8_t *)calloc((size_t)nao, sizeof(*seen));
    if (!cursor || !seen) { free(cursor); free(seen); rc = AIM_ERR_NOMEM; goto done; }
    memcpy(cursor, atom_shell_ptr, (size_t)n_atoms * sizeof(*cursor));
    for (int32_t s = 0; s < n_shells; ++s) atom_shell[cursor[shell_atom[s]]++] = s;
    for (int32_t s = 0; s < n_shells; ++s) {
        for (int32_t f = 0; f < shell_nfunc[s]; ++f) {
            int32_t ao = shell_ao[shell_ao_ptr[s] + f];
            if (ao < 0 || ao >= nao || seen[ao]) { free(cursor); free(seen); goto done; }
            seen[ao] = 1; ao_shell[ao] = s; ao_local[ao] = f;
        }
    }
    free(cursor); free(seen);
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (atom_row_ptr[a] < 0 || atom_row_ptr[a + 1] < atom_row_ptr[a] || atom_row_ptr[a + 1] > n_atom_edges ||
            atom_row_ptr[a + 1] - atom_row_ptr[a] > max_atom_neighbors) goto done;
        int32_t last = -1;
        for (int64_t k = atom_row_ptr[a]; k < atom_row_ptr[a + 1]; ++k) {
            int32_t b = atom_col[k];
            if (b < 0 || b >= n_atoms || b == a || b <= last) goto done;
            last = b; ++nedge_seen;
        }
    }
    if (atom_row_ptr[0] != 0 || atom_row_ptr[n_atoms] != n_atom_edges || nedge_seen != n_atom_edges) goto done;
    /* Check undirected closure by binary search in each sorted atom row. */
    for (int32_t a = 0; a < n_atoms; ++a) for (int64_t k = atom_row_ptr[a]; k < atom_row_ptr[a + 1]; ++k) {
        int32_t b = atom_col[k]; int64_t lo = atom_row_ptr[b], hi = atom_row_ptr[b + 1];
        while (lo < hi) { int64_t mid = lo + (hi - lo) / 2; if (atom_col[mid] < a) lo = mid + 1; else hi = mid; }
        if (lo >= atom_row_ptr[b + 1] || atom_col[lo] != a) goto done;
    }
    rows = (int64_t *)calloc((size_t)n_shells + 1u, sizeof(*rows));
    if (!rows) { rc = AIM_ERR_NOMEM; goto done; }
    int64_t cap = max_blocks_per_row;
    if (!aim_sparse_size_ok(cap, sizeof(*cols))) { rc = AIM_ERR_RANGE; goto done; }
    cols = (int32_t *)malloc((size_t)cap * sizeof(*cols));
    if (!cols) { rc = AIM_ERR_NOMEM; goto done; }
    int64_t total = 0;
    for (int32_t s = 0; s < n_shells; ++s) {
        int32_t atom = shell_atom[s]; int64_t n = 0;
        for (int64_t q = atom_shell_ptr[atom]; q < atom_shell_ptr[atom + 1]; ++q) {
            if (n >= cap) { rc = AIM_ERR_RANGE; goto done; }
            cols[n++] = atom_shell[q];
        }
        for (int64_t e = atom_row_ptr[atom]; e < atom_row_ptr[atom + 1]; ++e) {
            int32_t neighbor = atom_col[e];
            for (int64_t q = atom_shell_ptr[neighbor]; q < atom_shell_ptr[neighbor + 1]; ++q) {
                if (n >= cap) { rc = AIM_ERR_RANGE; goto done; }
                cols[n++] = atom_shell[q];
            }
        }
        qsort(cols, (size_t)n, sizeof(*cols), aim_sparse_cmp_i32);
        int64_t u = 0;
        for (int64_t q = 0; q < n; ++q) if (!u || cols[q] != cols[u - 1]) cols[u++] = cols[q];
        if (u > max_blocks_per_row || !aim_sparse_add_i64(total, u, &total)) { rc = AIM_ERR_RANGE; goto done; }
        rows[s + 1] = total;
        if (u > max_workspace) max_workspace = u;
    }
    int64_t ncol = rows[n_shells];
    if (!aim_sparse_size_ok(ncol, sizeof(*cols))) { rc = AIM_ERR_RANGE; goto done; }
    int32_t *allcol = (int32_t *)malloc((size_t)(ncol ? ncol : 1) * sizeof(*allcol));
    if (!allcol) { rc = AIM_ERR_NOMEM; goto done; }
    int64_t pos = 0;
    for (int32_t s = 0; s < n_shells; ++s) {
        int32_t atom = shell_atom[s]; int64_t n = 0;
        for (int64_t q = atom_shell_ptr[atom]; q < atom_shell_ptr[atom + 1]; ++q) cols[n++] = atom_shell[q];
        for (int64_t e = atom_row_ptr[atom]; e < atom_row_ptr[atom + 1]; ++e)
            for (int64_t q = atom_shell_ptr[atom_col[e]]; q < atom_shell_ptr[atom_col[e] + 1]; ++q) cols[n++] = atom_shell[q];
        qsort(cols, (size_t)n, sizeof(*cols), aim_sparse_cmp_i32);
        int64_t u = 0;
        for (int64_t q = 0; q < n; ++q) if (!u || cols[q] != cols[u - 1]) cols[u++] = cols[q];
        memcpy(allcol + pos, cols, (size_t)u * sizeof(*allcol)); pos += u;
    }
    shape.ao_shell = ao_shell; shape.ao_local = ao_local;
    rc = aim_sparse_pattern_from_rows(&shape, rows, allcol, ncol, 1, max_blocks_per_row, out, report_out);
    if (rc == AIM_OK && report_out) { report_out->neighbor_visits = n_atom_edges + n_shells; report_out->peak_row_workspace = max_workspace; }
    free(allcol);
done:
    free(ao_shell); free(ao_local); free(atom_shell_ptr); free(atom_shell); free(rows); free(cols);
    return rc;
}

AIM_INTERNAL int32_t aim_sparse_ao_pattern_product(const aim_sparse_ao_pattern *a, const aim_sparse_ao_pattern *b,
                                                    int32_t hermitian_storage, int64_t max_row_work,
                                                    aim_sparse_ao_pattern **out, aim_sparse_ao_report *report_out)
{
    int64_t *rp = NULL, visits = 0, peak = 0;
    int32_t *tmp = NULL, *col = NULL;
    aim_sparse_ao_pattern *shape = NULL;
    int32_t rc;
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!aim_sparse_pattern_shapes_equal(a, b) || max_row_work < 1 ||
        (hermitian_storage != 0 && hermitian_storage != 1)) return AIM_ERR_ARG;
    rc = aim_sparse_pattern_clone_shape(a, &shape); if (rc != AIM_OK) return rc;
    rp = (int64_t *)calloc((size_t)a->n_shells + 1u, sizeof(*rp));
    if (!rp || !aim_sparse_size_ok(max_row_work, sizeof(*tmp))) { rc = rp ? AIM_ERR_RANGE : AIM_ERR_NOMEM; goto done; }
    tmp = (int32_t *)malloc((size_t)max_row_work * sizeof(*tmp));
    if (!tmp) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t i = 0; i < a->n_shells; ++i) {
        int64_t n = 0;
        for (int64_t x = a->row_ptr[i]; x < a->row_ptr[i + 1]; ++x) {
            int32_t k = a->col[x];
            for (int64_t y = b->row_ptr[k]; y < b->row_ptr[k + 1]; ++y) {
                if (n >= max_row_work) { rc = AIM_ERR_RANGE; goto done; }
                tmp[n++] = b->col[y]; ++visits;
            }
        }
        qsort(tmp, (size_t)n, sizeof(*tmp), aim_sparse_cmp_i32);
        int64_t u = 0;
        for (int64_t q = 0; q < n; ++q) if (!u || tmp[q] != tmp[u - 1]) tmp[u++] = tmp[q];
        if (!aim_sparse_add_i64(rp[i], u, &rp[i + 1])) { rc = AIM_ERR_RANGE; goto done; }
        if (u > peak) peak = u;
    }
    col = (int32_t *)malloc((size_t)(rp[a->n_shells] ? rp[a->n_shells] : 1) * sizeof(*col));
    if (!col) { rc = AIM_ERR_NOMEM; goto done; }
    int64_t pos = 0;
    for (int32_t i = 0; i < a->n_shells; ++i) {
        int64_t n = 0;
        for (int64_t x = a->row_ptr[i]; x < a->row_ptr[i + 1]; ++x) {
            int32_t k = a->col[x];
            for (int64_t y = b->row_ptr[k]; y < b->row_ptr[k + 1]; ++y) tmp[n++] = b->col[y];
        }
        qsort(tmp, (size_t)n, sizeof(*tmp), aim_sparse_cmp_i32);
        int64_t u = 0;
        for (int64_t q = 0; q < n; ++q) if (!u || tmp[q] != tmp[u - 1]) tmp[u++] = tmp[q];
        memcpy(col + pos, tmp, (size_t)u * sizeof(*col)); pos += u;
    }
    rc = aim_sparse_pattern_from_rows(shape, rp, col, rp[a->n_shells], hermitian_storage != 0,
                                      INT64_MAX, out, report_out);
    if (rc == AIM_OK && report_out) { report_out->neighbor_visits = visits; report_out->peak_row_workspace = peak; }
done:
    aim_sparse_pattern_free(shape); free(rp); free(tmp); free(col);
    return rc;
}

AIM_INTERNAL int32_t aim_sparse_ao_pattern_union(const aim_sparse_ao_pattern *a, const aim_sparse_ao_pattern *b,
                                                  int32_t hermitian_storage, int64_t max_blocks_per_row,
                                                  aim_sparse_ao_pattern **out, aim_sparse_ao_report *report_out)
{
    aim_sparse_ao_pattern *shape = NULL;
    int64_t *rp = NULL; int32_t *col = NULL; int32_t rc;
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!aim_sparse_pattern_shapes_equal(a, b) || max_blocks_per_row < 1 ||
        (hermitian_storage != 0 && hermitian_storage != 1)) return AIM_ERR_ARG;
    rc = aim_sparse_pattern_clone_shape(a, &shape); if (rc != AIM_OK) return rc;
    rp = (int64_t *)calloc((size_t)a->n_shells + 1u, sizeof(*rp));
    if (!rp) { rc = AIM_ERR_NOMEM; goto done; }
    int64_t cap = 0;
    for (int32_t i = 0; i < a->n_shells; ++i) {
        int64_t n, next;
        if (!aim_sparse_add_i64(a->row_ptr[i + 1] - a->row_ptr[i], b->row_ptr[i + 1] - b->row_ptr[i], &n) ||
            !aim_sparse_add_i64(cap, n, &next)) { rc = AIM_ERR_RANGE; goto done; }
        cap = next;
    }
    if (!aim_sparse_size_ok(cap, sizeof(*col))) { rc = AIM_ERR_RANGE; goto done; }
    col = (int32_t *)malloc((size_t)(cap ? cap : 1) * sizeof(*col));
    if (!col) { rc = AIM_ERR_NOMEM; goto done; }
    int64_t pos = 0, peak = 0;
    for (int32_t i = 0; i < a->n_shells; ++i) {
        int64_t ia = a->row_ptr[i], ib = b->row_ptr[i], start = pos;
        while (ia < a->row_ptr[i + 1] || ib < b->row_ptr[i + 1]) {
            int32_t c;
            if (ib >= b->row_ptr[i + 1] || (ia < a->row_ptr[i + 1] && a->col[ia] < b->col[ib])) c = a->col[ia++];
            else if (ia >= a->row_ptr[i + 1] || b->col[ib] < a->col[ia]) c = b->col[ib++];
            else { c = a->col[ia++]; ++ib; }
            col[pos++] = c;
        }
        int64_t nr = pos - start;
        if (nr > peak) peak = nr;
        rp[i + 1] = pos;
    }
    rc = aim_sparse_pattern_from_rows(shape, rp, col, pos, hermitian_storage != 0, max_blocks_per_row, out, report_out);
    if (rc == AIM_OK && report_out) report_out->peak_row_workspace = peak;
done:
    aim_sparse_pattern_free(shape); free(rp); free(col);
    return rc;
}

AIM_INTERNAL void aim_sparse_ao_pattern_destroy(aim_sparse_ao_pattern *pattern) { aim_sparse_pattern_free(pattern); }

static int32_t aim_sparse_matrix_alloc(const aim_sparse_ao_pattern *p, int32_t is_complex,
                                       int32_t is_hermitian, aim_sparse_ao_matrix **out)
{
    aim_sparse_ao_matrix *m;
    int64_t nval;
    if (!p || !out || (is_hermitian && !p->symmetric)) return AIM_ERR_ARG;
    *out = NULL;
    nval = is_hermitian ? p->n_pair_value : p->n_directed_value;
    if (!aim_sparse_size_ok(nval, sizeof(double))) return AIM_ERR_RANGE;
    m = (aim_sparse_ao_matrix *)calloc(1, sizeof(*m));
    if (!m) return AIM_ERR_NOMEM;
    m->re = (double *)calloc((size_t)(nval ? nval : 1), sizeof(*m->re));
    if (is_complex) m->im = (double *)calloc((size_t)(nval ? nval : 1), sizeof(*m->im));
    if (!m->re || (is_complex && !m->im)) { free(m->re); free(m->im); free(m); return AIM_ERR_NOMEM; }
    m->pattern = p; m->is_complex = is_complex != 0; m->is_hermitian = is_hermitian != 0;
    *out = m;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_create(const aim_sparse_ao_pattern *pattern, int32_t is_complex,
                                                  int32_t is_hermitian, aim_sparse_ao_matrix **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (is_complex != 0 && is_complex != 1) return AIM_ERR_ARG;
    if (is_hermitian != 0 && is_hermitian != 1) return AIM_ERR_ARG;
    return aim_sparse_matrix_alloc(pattern, is_complex, is_hermitian, out);
}

AIM_INTERNAL void aim_sparse_ao_matrix_destroy(aim_sparse_ao_matrix *matrix)
{
    if (!matrix) return;
    if (matrix->owns_pattern) aim_sparse_pattern_free((aim_sparse_ao_pattern *)matrix->pattern);
    free(matrix->re); free(matrix->im); free(matrix);
}

/* Read a stored directed block without allocating or expanding a dense AO matrix. */
static int aim_sparse_matrix_value_entry(const aim_sparse_ao_matrix *m, int64_t entry, int32_t local_row,
                                         int32_t local_col, double *re, double *im)
{
    const aim_sparse_ao_pattern *p = m->pattern;
    int32_t row = p->entry_row[entry];
    int32_t col = p->col[entry];
    int32_t nr = p->shell_nfunc[row], nc = p->shell_nfunc[col];
    int64_t ix;
    if (local_row < 0 || local_row >= nr || local_col < 0 || local_col >= nc) return 0;
    if (m->is_hermitian) {
        int64_t id = p->pair_id[entry];
        if (id < 0 || id >= p->n_pair) return 0;
        if (p->transpose[entry]) ix = p->pair_off[id] + (int64_t)local_col * nr + local_row;
        else ix = p->pair_off[id] + (int64_t)local_row * nc + local_col;
    } else ix = p->entry_off[entry] + (int64_t)local_row * nc + local_col;
    *re = m->re[ix]; *im = m->im ? m->im[ix] : 0.0;
    if (m->is_hermitian && p->transpose[entry]) *im = -*im;
    return 1;
}

static int aim_sparse_matrix_get0(const aim_sparse_ao_matrix *m, int32_t mu, int32_t nu, double *re, double *im)
{
    const aim_sparse_ao_pattern *p = m->pattern;
    int32_t rs, cs, rl, cl; int64_t entry;
    if (mu < 0 || mu >= p->nao || nu < 0 || nu >= p->nao) return 0;
    rs = p->ao_shell[mu]; cs = p->ao_shell[nu]; rl = p->ao_local[mu]; cl = p->ao_local[nu];
    if (!aim_sparse_find_entry(p, rs, cs, &entry)) { *re = 0.0; *im = 0.0; return 1; }
    return aim_sparse_matrix_value_entry(m, entry, rl, cl, re, im);
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_set(aim_sparse_ao_matrix *matrix, int32_t mu, int32_t nu,
                                               double value_re, double value_im)
{
    const aim_sparse_ao_pattern *p;
    int32_t rs, cs, rl, cl; int64_t entry, ix; double im = value_im;
    if (!matrix || !isfinite(value_re) || !isfinite(value_im)) return AIM_ERR_ARG;
    p = matrix->pattern;
    if (mu < 0 || mu >= p->nao || nu < 0 || nu >= p->nao) return AIM_ERR_RANGE;
    rs = p->ao_shell[mu]; cs = p->ao_shell[nu]; rl = p->ao_local[mu]; cl = p->ao_local[nu];
    if (!aim_sparse_find_entry(p, rs, cs, &entry)) return (value_re == 0.0 && value_im == 0.0) ? AIM_OK : AIM_ERR_RANGE;
    if (!matrix->is_complex && value_im != 0.0) return AIM_ERR_ARG;
    if (matrix->is_hermitian) {
        if (p->transpose[entry]) { int32_t t = rl; rl = cl; cl = t; im = -im; }
        if (rs == cs && rl == cl && im != 0.0) return AIM_ERR_ARG;
        int64_t id = p->pair_id[entry];
        if (id < 0) return AIM_ERR_CONVERGE;
        int32_t lo = rs > cs ? cs : rs;
        ix = p->pair_off[id] + (int64_t)rl * p->shell_nfunc[lo] + cl;
        matrix->re[ix] = value_re;
        if (matrix->im) matrix->im[ix] = im;
        if (rs == cs && rl != cl) {
            int64_t mirror = p->pair_off[id] + (int64_t)cl * p->shell_nfunc[lo] + rl;
            matrix->re[mirror] = value_re;
            if (matrix->im) matrix->im[mirror] = -im;
        }
        return AIM_OK;
    } else ix = p->entry_off[entry] + (int64_t)rl * p->shell_nfunc[cs] + cl;
    matrix->re[ix] = value_re;
    if (matrix->im) matrix->im[ix] = im;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_get(const aim_sparse_ao_matrix *matrix, int32_t mu, int32_t nu,
                                               double *value_re, double *value_im)
{
    if (!matrix || !value_re || !value_im) return AIM_ERR_ARG;
    if (!aim_sparse_matrix_get0(matrix, mu, nu, value_re, value_im)) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int64_t aim_sparse_row_scalar_capacity(const aim_sparse_ao_matrix *m, int32_t row)
{
    const aim_sparse_ao_pattern *p = m->pattern;
    int32_t s = p->ao_shell[row];
    int64_t n = 0;
    for (int64_t e = p->row_ptr[s]; e < p->row_ptr[s + 1]; ++e) n += p->shell_nfunc[p->col[e]];
    return n;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_visit_row(const aim_sparse_ao_matrix *matrix, int32_t row,
                                                    aim_sparse_ao_row_fn visit, void *user)
{
    const aim_sparse_ao_pattern *p;
    aim_sparse_ao_scalar *values;
    int64_t n = 0, cap;
    int32_t shell, local, rc = AIM_OK;
    if (!matrix || !visit || row < 0 || row >= matrix->pattern->nao) return AIM_ERR_ARG;
    p = matrix->pattern; shell = p->ao_shell[row]; local = p->ao_local[row]; cap = aim_sparse_row_scalar_capacity(matrix, row);
    if (!aim_sparse_size_ok(cap, sizeof(*values))) return AIM_ERR_RANGE;
    values = (aim_sparse_ao_scalar *)malloc((size_t)(cap ? cap : 1) * sizeof(*values));
    if (!values) return AIM_ERR_NOMEM;
    for (int64_t e = p->row_ptr[shell]; e < p->row_ptr[shell + 1]; ++e) {
        int32_t cs = p->col[e], nc = p->shell_nfunc[cs];
        for (int32_t c = 0; c < nc; ++c) {
            int32_t ao = p->shell_ao[p->shell_ao_ptr[cs] + c]; double re, im;
            if (!aim_sparse_matrix_value_entry(matrix, e, local, c, &re, &im)) { free(values); return AIM_ERR_CONVERGE; }
            values[n++] = (aim_sparse_ao_scalar){ao, re, im};
        }
    }
    qsort(values, (size_t)n, sizeof(*values), aim_sparse_cmp_scalar);
    for (int64_t i = 0; i < n; ++i) {
        rc = visit(values[i].col, values[i].re, values[i].im, user);
        if (rc != AIM_OK) break;
    }
    free(values);
    return rc;
}

typedef struct aim_sparse_apply_ctx {
    const double *xr, *xi;
    double yr, yi;
} aim_sparse_apply_ctx;

static int32_t aim_sparse_apply_visit(int32_t col, double ar, double ai, void *user)
{
    aim_sparse_apply_ctx *ctx = (aim_sparse_apply_ctx *)user;
    double xr = ctx->xr[col], xi = ctx->xi ? ctx->xi[col] : 0.0;
    ctx->yr += ar * xr - ai * xi;
    ctx->yi += ar * xi + ai * xr;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_apply(const aim_sparse_ao_matrix *matrix,
                                                 const double *x_re, const double *x_im,
                                                 double *y_re, double *y_im)
{
    if (!matrix || !x_re || !y_re || (matrix->is_complex && (!x_im || !y_im)) || (x_im && !y_im)) return AIM_ERR_ARG;
    for (int32_t i = 0; i < matrix->pattern->nao; ++i) {
        aim_sparse_apply_ctx ctx = {x_re, x_im, 0.0, 0.0};
        int32_t rc = aim_sparse_ao_matrix_visit_row(matrix, i, aim_sparse_apply_visit, &ctx);
        if (rc != AIM_OK) return rc;
        if (!isfinite(ctx.yr) || !isfinite(ctx.yi)) return AIM_ERR_RANGE;
        y_re[i] = ctx.yr;
        if (y_im) y_im[i] = ctx.yi;
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_trace(const aim_sparse_ao_matrix *matrix,
                                                 double *trace_re, double *trace_im)
{
    if (!matrix || !trace_re || !trace_im) return AIM_ERR_ARG;
    *trace_re = 0.0; *trace_im = 0.0;
    for (int32_t ao = 0; ao < matrix->pattern->nao; ++ao) {
        double re, im;
        if (!aim_sparse_matrix_get0(matrix, ao, ao, &re, &im)) return AIM_ERR_CONVERGE;
        *trace_re += re; *trace_im += im;
    }
    if (!isfinite(*trace_re) || !isfinite(*trace_im)) return AIM_ERR_RANGE;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_frobenius(const aim_sparse_ao_matrix *matrix, double *norm_out)
{
    const aim_sparse_ao_pattern *p;
    double sum = 0.0;
    if (!matrix || !norm_out) return AIM_ERR_ARG;
    p = matrix->pattern;
    if (matrix->is_hermitian) {
        for (int64_t id = 0; id < p->n_pair; ++id) {
            int32_t r = p->pair_row[id], c = p->pair_col[id];
            double factor = r == c ? 1.0 : 2.0;
            int64_t n = p->pair_off[id + 1] - p->pair_off[id];
            for (int64_t k = 0; k < n; ++k) {
                double re = matrix->re[p->pair_off[id] + k], im = matrix->im ? matrix->im[p->pair_off[id] + k] : 0.0;
                sum += factor * (re * re + im * im);
            }
        }
    } else {
        for (int64_t k = 0; k < p->n_directed_value; ++k) {
            double re = matrix->re[k], im = matrix->im ? matrix->im[k] : 0.0;
            sum += re * re + im * im;
        }
    }
    if (!isfinite(sum) || sum < 0.0) return AIM_ERR_RANGE;
    *norm_out = sqrt(sum);
    return AIM_OK;
}

static int32_t aim_sparse_add_error(double inherited, double dropped, double max_error, double *total)
{
    double sum = inherited + dropped;
    if (!isfinite(sum) || !isfinite(max_error) || max_error < 0.0) return AIM_ERR_ARG;
    if (sum > max_error) return AIM_ERR_CONVERGE;
    *total = sum;
    return AIM_OK;
}

/* Drop only complete off-diagonal shell blocks. Hermitian storage has one canonical block, so its two orientations
 * are removed together and the reported norm includes both. */
static int32_t aim_sparse_drop(aim_sparse_ao_matrix *m, double tol, double max_error,
                               double inherited, aim_sparse_ao_report *report)
{
    const aim_sparse_ao_pattern *p = m->pattern;
    double dropped = 0.0; int64_t count = 0;
    if (!isfinite(tol) || tol < 0.0 || !isfinite(max_error) || max_error < 0.0) return AIM_ERR_ARG;
    if (m->is_hermitian) {
        for (int64_t id = 0; id < p->n_pair; ++id) {
            int32_t r = p->pair_row[id], c = p->pair_col[id];
            if (r == c) continue;
            double sq = 0.0;
            for (int64_t k = p->pair_off[id]; k < p->pair_off[id + 1]; ++k) {
                double re = m->re[k], im = m->im ? m->im[k] : 0.0;
                sq += 2.0 * (re * re + im * im);
            }
            double norm = sqrt(sq);
            if (norm <= tol) {
                dropped += norm; ++count;
                memset(m->re + p->pair_off[id], 0, (size_t)(p->pair_off[id + 1] - p->pair_off[id]) * sizeof(double));
                if (m->im) memset(m->im + p->pair_off[id], 0, (size_t)(p->pair_off[id + 1] - p->pair_off[id]) * sizeof(double));
            }
        }
    } else {
        for (int32_t r = 0; r < p->n_shells; ++r) for (int64_t e = p->row_ptr[r]; e < p->row_ptr[r + 1]; ++e) {
            int32_t c = p->col[e]; if (r == c) continue;
            double sq = 0.0;
            for (int64_t k = p->entry_off[e]; k < p->entry_off[e + 1]; ++k) {
                double re = m->re[k], im = m->im ? m->im[k] : 0.0;
                sq += re * re + im * im;
            }
            double norm = sqrt(sq);
            if (norm <= tol) {
                dropped += norm; ++count;
                memset(m->re + p->entry_off[e], 0, (size_t)(p->entry_off[e + 1] - p->entry_off[e]) * sizeof(double));
                if (m->im) memset(m->im + p->entry_off[e], 0, (size_t)(p->entry_off[e + 1] - p->entry_off[e]) * sizeof(double));
            }
        }
    }
    double total;
    int32_t rc = aim_sparse_add_error(inherited, dropped, max_error, &total);
    if (rc != AIM_OK) return rc;
    m->error_bound = total;
    if (report) { report->dropped_blocks += count; report->newly_dropped_error_bound += dropped; report->error_bound = total; }
    return AIM_OK;
}

static int aim_sparse_patterns_compatible(const aim_sparse_ao_pattern *a, const aim_sparse_ao_pattern *b)
{
    return aim_sparse_pattern_shapes_equal(a, b);
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_add(const aim_sparse_ao_matrix *a, double alpha,
                                               const aim_sparse_ao_matrix *b, double beta,
                                               int64_t max_blocks_per_row, double block_drop_tol,
                                               double max_error, aim_sparse_ao_matrix **out,
                                               aim_sparse_ao_report *report_out)
{
    aim_sparse_ao_pattern *pattern = NULL;
    aim_sparse_ao_matrix *m = NULL;
    aim_sparse_ao_report pr;
    int32_t herm, complex_values, rc;
    double inherited;
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!a || !b || !isfinite(alpha) || !isfinite(beta) || !aim_sparse_patterns_compatible(a->pattern, b->pattern)) return AIM_ERR_ARG;
    if (!isfinite(block_drop_tol) || block_drop_tol < 0.0 || !isfinite(max_error) || max_error < 0.0) return AIM_ERR_ARG;
    herm = a->is_hermitian && b->is_hermitian;
    complex_values = a->is_complex || b->is_complex;
    rc = aim_sparse_ao_pattern_union(a->pattern, b->pattern, herm, max_blocks_per_row, &pattern, &pr);
    if (rc != AIM_OK) return rc;
    rc = aim_sparse_matrix_alloc(pattern, complex_values, herm, &m);
    if (rc != AIM_OK) { aim_sparse_pattern_free(pattern); return rc; }
    if (herm) {
        for (int64_t id = 0; id < pattern->n_pair; ++id) {
            int32_t sr = pattern->pair_row[id], sc = pattern->pair_col[id];
            int32_t nr = pattern->shell_nfunc[sr], nc = pattern->shell_nfunc[sc];
            for (int32_t i = 0; i < nr; ++i) for (int32_t j = 0; j < nc; ++j) {
                int32_t mu = pattern->shell_ao[pattern->shell_ao_ptr[sr] + i];
                int32_t nu = pattern->shell_ao[pattern->shell_ao_ptr[sc] + j];
                double ar, ai, br, bi;
                (void)aim_sparse_matrix_get0(a, mu, nu, &ar, &ai);
                (void)aim_sparse_matrix_get0(b, mu, nu, &br, &bi);
                if (sr == sc && mu < nu) continue;
                rc = aim_sparse_ao_matrix_set(m, mu, nu, alpha * ar + beta * br, alpha * ai + beta * bi);
                if (rc != AIM_OK) goto fail;
            }
        }
    } else {
        for (int32_t sr = 0; sr < pattern->n_shells; ++sr) for (int64_t e = pattern->row_ptr[sr]; e < pattern->row_ptr[sr + 1]; ++e) {
            int32_t sc = pattern->col[e], nr = pattern->shell_nfunc[sr], nc = pattern->shell_nfunc[sc];
            for (int32_t i = 0; i < nr; ++i) for (int32_t j = 0; j < nc; ++j) {
                int32_t mu = pattern->shell_ao[pattern->shell_ao_ptr[sr] + i];
                int32_t nu = pattern->shell_ao[pattern->shell_ao_ptr[sc] + j];
                double ar, ai, br, bi;
                (void)aim_sparse_matrix_get0(a, mu, nu, &ar, &ai);
                (void)aim_sparse_matrix_get0(b, mu, nu, &br, &bi);
                rc = aim_sparse_ao_matrix_set(m, mu, nu, alpha * ar + beta * br, alpha * ai + beta * bi);
                if (rc != AIM_OK) goto fail;
            }
        }
    }
    inherited = fabs(alpha) * a->error_bound + fabs(beta) * b->error_bound;
    if (!isfinite(inherited)) { rc = AIM_ERR_RANGE; goto fail; }
    if (report_out) { memset(report_out, 0, sizeof(*report_out)); report_out->stored_blocks = m->is_hermitian ? pattern->n_pair : pattern->n_entry; report_out->stored_scalars = m->is_hermitian ? pattern->n_pair_value : pattern->n_directed_value; report_out->inherited_error_bound = inherited; }
    rc = aim_sparse_drop(m, block_drop_tol, max_error, inherited, report_out);
    if (rc != AIM_OK) goto fail;
    m->owns_pattern = 1;
    *out = m;
    return AIM_OK;
fail:
    aim_sparse_ao_matrix_destroy(m); aim_sparse_pattern_free(pattern);
    return rc;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_trace_product(const aim_sparse_ao_matrix *a,
                                                        const aim_sparse_ao_matrix *b,
                                                        double *trace_re, double *trace_im)
{
    if (!a || !b || !trace_re || !trace_im || !aim_sparse_patterns_compatible(a->pattern, b->pattern)) return AIM_ERR_ARG;
    *trace_re = 0.0; *trace_im = 0.0;
    for (int32_t i = 0; i < a->pattern->nao; ++i) {
        int32_t shell = a->pattern->ao_shell[i], local = a->pattern->ao_local[i];
        for (int64_t e = a->pattern->row_ptr[shell]; e < a->pattern->row_ptr[shell + 1]; ++e) {
            int32_t cs = a->pattern->col[e];
            for (int32_t c = 0; c < a->pattern->shell_nfunc[cs]; ++c) {
                int32_t j = a->pattern->shell_ao[a->pattern->shell_ao_ptr[cs] + c];
                double ar, ai, br, bi;
                if (!aim_sparse_matrix_value_entry(a, e, local, c, &ar, &ai) || !aim_sparse_matrix_get0(b, j, i, &br, &bi)) return AIM_ERR_CONVERGE;
                *trace_re += ar * br - ai * bi;
                *trace_im += ar * bi + ai * br;
            }
        }
    }
    if (!isfinite(*trace_re) || !isfinite(*trace_im)) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int32_t aim_sparse_product_block(const aim_sparse_ao_matrix *a, const aim_sparse_ao_matrix *b,
                                        int32_t sr, int32_t sc, int32_t i, int32_t j,
                                        double *sum_re, double *sum_im, int64_t *products)
{
    const aim_sparse_ao_pattern *pa = a->pattern, *pb = b->pattern;
    double re = 0.0, im = 0.0;
    for (int64_t ea = pa->row_ptr[sr]; ea < pa->row_ptr[sr + 1]; ++ea) {
        int32_t sk = pa->col[ea], nk = pa->shell_nfunc[sk]; int64_t eb;
        if (!aim_sparse_find_entry(pb, sk, sc, &eb)) continue;
        for (int32_t k = 0; k < nk; ++k) {
            int32_t ka = pa->shell_ao[pa->shell_ao_ptr[sk] + k];
            int32_t kb = pb->shell_ao[pb->shell_ao_ptr[sk] + k];
            double ar, ai, br, bi;
            if (ka != kb || !aim_sparse_matrix_value_entry(a, ea, i, k, &ar, &ai) ||
                !aim_sparse_matrix_value_entry(b, eb, k, j, &br, &bi)) return AIM_ERR_CONVERGE;
            re += ar * br - ai * bi;
            im += ar * bi + ai * br;
            if (!aim_sparse_add_i64(*products, 1, products)) return AIM_ERR_RANGE;
        }
    }
    *sum_re = re; *sum_im = im;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_multiply(const aim_sparse_ao_matrix *a,
                                                    const aim_sparse_ao_matrix *b,
                                                    int32_t hermitian_out, int64_t max_row_work,
                                                    double hermitian_tol, double block_drop_tol,
                                                    double max_error, aim_sparse_ao_matrix **out,
                                                    aim_sparse_ao_report *report_out)
{
    aim_sparse_ao_pattern *pattern = NULL;
    aim_sparse_ao_matrix *raw = NULL, *m = NULL;
    aim_sparse_ao_report pr;
    int32_t complex_values, rc;
    int64_t products = 0;
    double inherited, residual = 0.0;
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!a || !b || !aim_sparse_patterns_compatible(a->pattern, b->pattern) ||
        (hermitian_out != 0 && hermitian_out != 1) || max_row_work < 1 || !isfinite(hermitian_tol) || hermitian_tol < 0.0 ||
        !isfinite(block_drop_tol) || block_drop_tol < 0.0 || !isfinite(max_error) || max_error < 0.0) return AIM_ERR_ARG;
    rc = aim_sparse_ao_pattern_product(a->pattern, b->pattern, hermitian_out, max_row_work, &pattern, &pr);
    if (rc != AIM_OK) return rc;
    complex_values = a->is_complex || b->is_complex;
    rc = aim_sparse_matrix_alloc(pattern, complex_values, 0, &raw);
    if (rc != AIM_OK) goto fail;
    for (int32_t sr = 0; sr < pattern->n_shells; ++sr) for (int64_t e = pattern->row_ptr[sr]; e < pattern->row_ptr[sr + 1]; ++e) {
        int32_t sc = pattern->col[e];
        for (int32_t i = 0; i < pattern->shell_nfunc[sr]; ++i) for (int32_t j = 0; j < pattern->shell_nfunc[sc]; ++j) {
            double re, im;
            rc = aim_sparse_product_block(a, b, sr, sc, i, j, &re, &im, &products);
            if (rc != AIM_OK) goto fail;
            int32_t mu = pattern->shell_ao[pattern->shell_ao_ptr[sr] + i];
            int32_t nu = pattern->shell_ao[pattern->shell_ao_ptr[sc] + j];
            rc = aim_sparse_ao_matrix_set(raw, mu, nu, re, im);
            if (rc != AIM_OK) goto fail;
        }
    }
    if (hermitian_out) {
        for (int32_t sr = 0; sr < pattern->n_shells; ++sr) for (int64_t e = pattern->row_ptr[sr]; e < pattern->row_ptr[sr + 1]; ++e) {
            int32_t sc = pattern->col[e];
            for (int32_t i = 0; i < pattern->shell_nfunc[sr]; ++i) for (int32_t j = 0; j < pattern->shell_nfunc[sc]; ++j) {
                int32_t mu = pattern->shell_ao[pattern->shell_ao_ptr[sr] + i];
                int32_t nu = pattern->shell_ao[pattern->shell_ao_ptr[sc] + j];
                double lr, li, rr, ri;
                (void)aim_sparse_matrix_get0(raw, mu, nu, &lr, &li);
                (void)aim_sparse_matrix_get0(raw, nu, mu, &rr, &ri);
                double defect = hypot(lr - rr, li + ri);
                if (defect > residual) residual = defect;
            }
        }
        if (residual > hermitian_tol) { rc = AIM_ERR_CONVERGE; goto fail; }
        rc = aim_sparse_matrix_alloc(pattern, complex_values, 1, &m);
        if (rc != AIM_OK) goto fail;
        for (int64_t id = 0; id < pattern->n_pair; ++id) {
            int32_t sr = pattern->pair_row[id], sc = pattern->pair_col[id];
            for (int32_t i = 0; i < pattern->shell_nfunc[sr]; ++i) for (int32_t j = 0; j < pattern->shell_nfunc[sc]; ++j) {
                int32_t mu = pattern->shell_ao[pattern->shell_ao_ptr[sr] + i];
                int32_t nu = pattern->shell_ao[pattern->shell_ao_ptr[sc] + j];
                if (sr == sc && mu < nu) continue;
                double re, im;
                (void)aim_sparse_matrix_get0(raw, mu, nu, &re, &im);
                if (sr == sc && mu == nu) im = 0.0;
                rc = aim_sparse_ao_matrix_set(m, mu, nu, re, im);
                if (rc != AIM_OK) goto fail;
            }
        }
    } else m = raw, raw = NULL;
    double na, nb;
    rc = aim_sparse_ao_matrix_frobenius(a, &na); if (rc != AIM_OK) goto fail;
    rc = aim_sparse_ao_matrix_frobenius(b, &nb); if (rc != AIM_OK) goto fail;
    inherited = a->error_bound * nb + na * b->error_bound + a->error_bound * b->error_bound;
    if (!isfinite(inherited)) { rc = AIM_ERR_RANGE; goto fail; }
    if (report_out) {
        memset(report_out, 0, sizeof(*report_out));
        report_out->neighbor_visits = pr.neighbor_visits; report_out->candidate_blocks = pr.candidate_blocks;
        report_out->scalar_products = products; report_out->hermitian_residual = residual;
        report_out->inherited_error_bound = inherited;
        report_out->stored_blocks = m->is_hermitian ? pattern->n_pair : pattern->n_entry;
        report_out->stored_scalars = m->is_hermitian ? pattern->n_pair_value : pattern->n_directed_value;
    }
    rc = aim_sparse_drop(m, block_drop_tol, max_error, inherited, report_out);
    if (rc != AIM_OK) goto fail;
    aim_sparse_ao_matrix_destroy(raw);
    m->owns_pattern = 1;
    *out = m;
    return AIM_OK;
fail:
    aim_sparse_ao_matrix_destroy(raw); aim_sparse_ao_matrix_destroy(m); aim_sparse_pattern_free(pattern);
    return rc;
}

typedef struct aim_sparse_pair_item {
    int32_t mu, nu;
    uint8_t weight;
    double re, im;
} aim_sparse_pair_item;

static int aim_sparse_cmp_pair_item(const void *pa, const void *pb)
{
    const aim_sparse_pair_item *a = (const aim_sparse_pair_item *)pa;
    const aim_sparse_pair_item *b = (const aim_sparse_pair_item *)pb;
    if (a->mu != b->mu) return (a->mu > b->mu) - (a->mu < b->mu);
    return (a->nu > b->nu) - (a->nu < b->nu);
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_pair_view(const aim_sparse_ao_matrix *matrix,
                                                     aim_sparse_ao_pair_view *out)
{
    const aim_sparse_ao_pattern *p;
    aim_sparse_pair_item *items = NULL;
    int64_t count = 0, pos = 0;
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!matrix || !matrix->is_hermitian) return AIM_ERR_ARG;
    p = matrix->pattern;
    for (int64_t id = 0; id < p->n_pair; ++id) {
        int32_t sr = p->pair_row[id], sc = p->pair_col[id];
        int32_t nr = p->shell_nfunc[sr], nc = p->shell_nfunc[sc];
        for (int32_t i = 0; i < nr; ++i) for (int32_t j = 0; j < nc; ++j) {
            int32_t mu = p->shell_ao[p->shell_ao_ptr[sr] + i];
            int32_t nu = p->shell_ao[p->shell_ao_ptr[sc] + j];
            if (sr == sc && mu < nu) continue;
            if (count == INT64_MAX) return AIM_ERR_RANGE;
            ++count;
        }
    }
    if (!aim_sparse_size_ok(count, sizeof(*items))) return AIM_ERR_RANGE;
    items = (aim_sparse_pair_item *)malloc((size_t)(count ? count : 1) * sizeof(*items));
    if (!items) return AIM_ERR_NOMEM;
    for (int64_t id = 0; id < p->n_pair; ++id) {
        int32_t sr = p->pair_row[id], sc = p->pair_col[id];
        int32_t nr = p->shell_nfunc[sr], nc = p->shell_nfunc[sc];
        for (int32_t i = 0; i < nr; ++i) for (int32_t j = 0; j < nc; ++j) {
            int32_t mu = p->shell_ao[p->shell_ao_ptr[sr] + i];
            int32_t nu = p->shell_ao[p->shell_ao_ptr[sc] + j];
            if (sr == sc && mu < nu) continue;
            double re, im;
            if (!aim_sparse_matrix_get0(matrix, mu, nu, &re, &im)) { free(items); return AIM_ERR_CONVERGE; }
            if (mu < nu) { int32_t t = mu; mu = nu; nu = t; im = -im; }
            items[pos++] = (aim_sparse_pair_item){mu, nu, (uint8_t)(mu == nu ? 1 : 2), re, im};
        }
    }
    qsort(items, (size_t)count, sizeof(*items), aim_sparse_cmp_pair_item);
    out->mu = (int32_t *)malloc((size_t)(count ? count : 1) * sizeof(*out->mu));
    out->nu = (int32_t *)malloc((size_t)(count ? count : 1) * sizeof(*out->nu));
    out->weight = (uint8_t *)malloc((size_t)(count ? count : 1) * sizeof(*out->weight));
    out->value_re = (double *)malloc((size_t)(count ? count : 1) * sizeof(*out->value_re));
    out->value_im = (double *)malloc((size_t)(count ? count : 1) * sizeof(*out->value_im));
    if (!out->mu || !out->nu || !out->weight || !out->value_re || !out->value_im) {
        free(items); aim_sparse_ao_pair_view_destroy(out); return AIM_ERR_NOMEM;
    }
    out->n_pair = count;
    for (int64_t k = 0; k < count; ++k) {
        out->mu[k] = items[k].mu; out->nu[k] = items[k].nu; out->weight[k] = items[k].weight;
        out->value_re[k] = items[k].re; out->value_im[k] = items[k].im;
    }
    free(items);
    return AIM_OK;
}

AIM_INTERNAL void aim_sparse_ao_pair_view_destroy(aim_sparse_ao_pair_view *view)
{
    if (!view) return;
    free(view->mu); free(view->nu); free(view->weight); free(view->value_re); free(view->value_im);
    memset(view, 0, sizeof(*view));
}

typedef struct aim_sparse_export_ctx {
    aim_sparse_csr_data *data;
    int64_t at;
} aim_sparse_export_ctx;

static int32_t aim_sparse_export_visit(int32_t col, double re, double im, void *user)
{
    aim_sparse_export_ctx *ctx = (aim_sparse_export_ctx *)user;
    ctx->data->col[ctx->at] = col; ctx->data->val_re[ctx->at] = re;
    if (ctx->data->val_im) ctx->data->val_im[ctx->at] = im;
    ++ctx->at;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_ao_matrix_csr_export(const aim_sparse_ao_matrix *matrix,
                                                      aim_sparse_csr_data *out)
{
    int64_t nnz = 0;
    if (!matrix || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    int32_t nao = matrix->pattern->nao;
    if ((uint64_t)nao + 1u > SIZE_MAX / sizeof(*out->row_ptr)) return AIM_ERR_RANGE;
    out->row_ptr = (int64_t *)malloc(((size_t)nao + 1u) * sizeof(*out->row_ptr));
    if (!out->row_ptr) return AIM_ERR_NOMEM;
    out->row_ptr[0] = 0;
    for (int32_t i = 0; i < nao; ++i) {
        int64_t cap = aim_sparse_row_scalar_capacity(matrix, i);
        if (!aim_sparse_add_i64(nnz, cap, &nnz)) { aim_sparse_csr_data_destroy(out); return AIM_ERR_RANGE; }
        out->row_ptr[i + 1] = nnz;
    }
    if (!aim_sparse_size_ok(nnz, sizeof(*out->col)) || !aim_sparse_size_ok(nnz, sizeof(*out->val_re))) {
        aim_sparse_csr_data_destroy(out); return AIM_ERR_RANGE;
    }
    out->col = (int32_t *)malloc((size_t)(nnz ? nnz : 1) * sizeof(*out->col));
    out->val_re = (double *)malloc((size_t)(nnz ? nnz : 1) * sizeof(*out->val_re));
    if (matrix->is_complex) out->val_im = (double *)malloc((size_t)(nnz ? nnz : 1) * sizeof(*out->val_im));
    if (!out->col || !out->val_re || (matrix->is_complex && !out->val_im)) {
        aim_sparse_csr_data_destroy(out); return AIM_ERR_NOMEM;
    }
    out->nrow = nao; out->ncol = nao; out->nnz = nnz;
    for (int32_t i = 0; i < nao; ++i) {
        aim_sparse_export_ctx ctx = {out, out->row_ptr[i]};
        int32_t rc = aim_sparse_ao_matrix_visit_row(matrix, i, aim_sparse_export_visit, &ctx);
        if (rc != AIM_OK || ctx.at != out->row_ptr[i + 1]) {
            aim_sparse_csr_data_destroy(out); return rc == AIM_OK ? AIM_ERR_CONVERGE : rc;
        }
    }
    return AIM_OK;
}

AIM_INTERNAL void aim_sparse_csr_data_destroy(aim_sparse_csr_data *data)
{
    if (!data) return;
    free(data->row_ptr); free(data->col); free(data->val_re); free(data->val_im);
    memset(data, 0, sizeof(*data));
}

AIM_INTERNAL aim_sparse_csr_view aim_sparse_csr_data_view(const aim_sparse_csr_data *data)
{
    aim_sparse_csr_view view = {0, 0, 0, NULL, NULL, NULL, NULL};
    if (!data) return view;
    view.nrow = data->nrow; view.ncol = data->ncol; view.nnz = data->nnz;
    view.row_ptr = data->row_ptr; view.col = data->col; view.val_re = data->val_re; view.val_im = data->val_im;
    return view;
}

static int32_t aim_sparse_metric_idempotency(const aim_sparse_ao_matrix *d, const aim_sparse_ao_matrix *s,
                                             int64_t max_row_work, double hermitian_tol,
                                             double *trace_out, double *idempotency_out, double max_error)
{
    aim_sparse_ao_matrix *ds = NULL, *dsd = NULL, *diff = NULL;
    int32_t rc;
    rc = aim_sparse_ao_matrix_trace_product(d, s, trace_out, &(double){0.0});
    if (rc != AIM_OK) return rc;
    rc = aim_sparse_ao_matrix_multiply(d, s, 0, max_row_work, hermitian_tol, 0.0, max_error, &ds, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_multiply(ds, d, 1, max_row_work, hermitian_tol, 0.0, max_error, &dsd, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_add(dsd, 1.0, d, -1.0, INT64_MAX, 0.0, max_error, &diff, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_frobenius(diff, idempotency_out);
done:
    aim_sparse_ao_matrix_destroy(ds); aim_sparse_ao_matrix_destroy(dsd); aim_sparse_ao_matrix_destroy(diff);
    return rc;
}

AIM_INTERNAL int32_t aim_sparse_ao_density_mcweeny_step(const aim_sparse_ao_matrix *overlap,
                                                        const aim_sparse_ao_matrix *density,
                                                        int64_t max_row_work, double hermitian_tol,
                                                        double block_drop_tol, double max_error,
                                                        aim_sparse_ao_matrix **out,
                                                        aim_sparse_ao_report *report_out)
{
    aim_sparse_ao_matrix *ds = NULL, *q = NULL, *qs = NULL, *t = NULL, *next = NULL;
    aim_sparse_ao_matrix *n_s = NULL, *n_s_n = NULL, *ndiff = NULL;
    int32_t rc;
    double tr0, idem0, tr1, idem1, tim;
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!overlap || !density || !overlap->is_hermitian || !density->is_hermitian ||
        !aim_sparse_patterns_compatible(overlap->pattern, density->pattern) || max_row_work < 1 ||
        !isfinite(hermitian_tol) || hermitian_tol < 0.0 || !isfinite(block_drop_tol) || block_drop_tol < 0.0 ||
        !isfinite(max_error) || max_error < 0.0) return AIM_ERR_ARG;
    rc = aim_sparse_metric_idempotency(density, overlap, max_row_work, hermitian_tol, &tr0, &idem0, max_error);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_multiply(density, overlap, 0, max_row_work, hermitian_tol, block_drop_tol, max_error, &ds, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_multiply(ds, density, 1, max_row_work, hermitian_tol, block_drop_tol, max_error, &q, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_multiply(q, overlap, 0, max_row_work, hermitian_tol, block_drop_tol, max_error, &qs, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_multiply(qs, density, 1, max_row_work, hermitian_tol, block_drop_tol, max_error, &t, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_add(q, 3.0, t, -2.0, INT64_MAX, block_drop_tol, max_error, &next, report_out);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_trace_product(next, overlap, &tr1, &tim);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_multiply(next, overlap, 0, max_row_work, hermitian_tol, block_drop_tol, max_error, &n_s, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_multiply(n_s, next, 1, max_row_work, hermitian_tol, block_drop_tol, max_error, &n_s_n, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_add(n_s_n, 1.0, next, -1.0, INT64_MAX, 0.0, max_error, &ndiff, NULL);
    if (rc != AIM_OK) goto done;
    rc = aim_sparse_ao_matrix_frobenius(ndiff, &idem1);
    if (rc != AIM_OK) goto done;
    next->owns_pattern = 1;
    *out = next; next = NULL;
    if (report_out) {
        report_out->metric_trace_before = tr0;
        report_out->metric_trace_after = tr1;
        report_out->idempotency_before = idem0;
        report_out->idempotency_after = idem1;
        report_out->error_bound = (*out)->error_bound;
    }
done:
    aim_sparse_ao_matrix_destroy(ds); aim_sparse_ao_matrix_destroy(q); aim_sparse_ao_matrix_destroy(qs);
    aim_sparse_ao_matrix_destroy(t); aim_sparse_ao_matrix_destroy(next); aim_sparse_ao_matrix_destroy(n_s);
    aim_sparse_ao_matrix_destroy(n_s_n); aim_sparse_ao_matrix_destroy(ndiff);
    return rc;
}
