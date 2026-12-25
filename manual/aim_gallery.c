/* Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 * Generate the scientific data for the two AIM gallery views.
 */
#include "aim_internal.h"
#include <stdint.h>
#include <stdlib.h>

#define WATER_UNIFORM_FRAMES 101
#define WATER_MAX_EVENT_STEPS 12
#define WATER_EVENT_CAPACITY (3 * (WATER_UNIFORM_FRAMES - 1))
#define WATER_EVENT_WIDTH 0.00015
#define GRID 41
#define TRACE_POINTS 240

struct water_frame {
    aim_scene scene;
    double t;
    double energy;
    double xyz[9];
    double cp_gap;
    double curvature;
    int hh;
    int cp_counts[4];
    unsigned int bond_mask;
    int computed;
    int bond_mask_valid;
};

struct water_frames {
    struct water_frame *items;
    size_t count;
    size_t capacity;
};

enum water_event_kind {
    WATER_EVENT_CP_COUNTS = 0,
    WATER_EVENT_BOND_GRAPH = 1,
    WATER_EVENT_HH_PATH = 2
};

enum water_event_status {
    WATER_EVENT_BRACKETED = 0,
    WATER_EVENT_UNRESOLVED = 1,
    WATER_EVENT_BRANCH_CHANGE = 2,
    WATER_EVENT_STEP_LIMIT = 3
};

struct water_event {
    enum water_event_kind kind;
    enum water_event_status status;
    double lo;
    double hi;
    double unresolved_t;
    int has_unresolved_t;
    int lo_cp[4];
    int hi_cp[4];
    unsigned int lo_bond_mask;
    unsigned int hi_bond_mask;
    int lo_hh;
    int hi_hh;
};

static const double water_z[3] = {8.0, 1.0, 1.0};

static void vec(FILE *out, const double xyz[3])
{
    fprintf(out, "[%.9g,%.9g,%.9g]", xyz[0], xyz[1], xyz[2]);
}

static double dist(const double a[3], const double b[3])
{
    return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
}

static double dot(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void points(FILE *out, int32_t n, const double *xyz)
{
    fputc('[', out);
    for (int32_t i = 0; i < n; ++i) {
        if (i) fputc(',', out);
        vec(out, xyz + 3 * i);
    }
    fputc(']', out);
}

static void scene(FILE *out, const aim_scene *s)
{
    fputs("{\"xyz\":", out);
    points(out, s->n_atoms, s->atom_xyz);
    fputs(",\"Z\":[", out);
    for (int32_t i = 0; i < s->n_atoms; ++i) fprintf(out, "%s%.0f", i ? "," : "", s->atom_Z[i]);
    fputs("],\"cps\":[", out);
    for (int32_t i = 0; i < s->n_cps; ++i) {
        fprintf(out, "%s{\"sig\":%d,\"rho\":%.10g,\"xyz\":", i ? "," : "", s->cps[i].signature, s->cps[i].rho);
        vec(out, s->cps[i].xyz);
        fputc('}', out);
    }
    fputs("],\"bonds\":[", out);
    for (int32_t i = 0; i < s->n_lines; ++i) {
        const aim_scene_polyline *line = &s->lines[i];
        fprintf(out, "%s{\"a\":%d,\"b\":%d,\"xyz\":", i ? "," : "", line->atom_a, line->atom_b);
        points(out, line->n_pts, s->line_pts_xyz + 3 * line->pt_offset);
        fputc('}', out);
    }
    fputs("]}", out);
}

static int32_t field(void *user, const double xyz[3], int32_t order, double *scratch,
                     double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    double jet[10];
    int32_t rc = aim_eval_density_jet(user, xyz, order, jet, NULL, NULL, NULL);
    if (rc != AIM_OK && rc != AIM_ERR_PRECISION) return rc;
    *rho = jet[0];
    if (order >= 1 && grad) memcpy(grad, jet + 1, 3 * sizeof(*grad));
    if (order >= 2 && hess) {
        const double matrix[9] = {jet[4], jet[5], jet[6], jet[5], jet[7], jet[8], jet[6], jet[8], jet[9]};
        memcpy(hess, matrix, sizeof(matrix));
    }
    return AIM_OK;
}

static int eigen(const aim_wfn *wfn, const double xyz[3], double values[3], double vectors[9])
{
    double h[9], rho;
    return field((void *)wfn, xyz, 2, NULL, &rho, NULL, h) == AIM_OK &&
           aim_dsyev(3, h, values, vectors) == AIM_OK;
}

static int trace(const aim_wfn *wfn, const double from[3], const double target[3],
                 const double normal[3], int sign, double path[TRACE_POINTS][3])
{
    double direction[3], xyz[3];
    for (int k = 0; k < 3; ++k) direction[k] = target[k] - from[k];
    const double along = dot(direction, normal);
    for (int k = 0; k < 3; ++k) direction[k] = sign > 0 ? direction[k] - along * normal[k] : along * normal[k];
    const double norm = sqrt(dot(direction, direction));
    if (norm < 1e-12) return 0;
    memcpy(path[0], from, sizeof(path[0]));
    for (int k = 0; k < 3; ++k) xyz[k] = from[k] + 0.004 * direction[k] / norm;
    aim_density_source source = {.eval = field, .user = (void *)wfn};
    double scratch = 0, step = 0.02;
    int32_t rejections = 0;
    for (int i = 1; i < TRACE_POINTS - 1; ++i) {
        memcpy(path[i], xyz, sizeof(path[i]));
        const double delta = dist(xyz, target);
        if (delta < 0.016) {
            memcpy(path[i + 1], target, sizeof(path[i + 1]));
            return i + 2;
        }
        double next[3], accepted;
        if (aim_topology_flow_advance(&source, &scratch, xyz, sign, fmin(0.035, 0.4 * delta),
                                      &step, &rejections, next, &accepted) != AIM_OK) return 0;
        memcpy(xyz, next, sizeof(xyz));
    }
    return 0;
}

static int write_plane(FILE *out, const aim_wfn *wfn, int index, const aim_scene_cp *cp)
{
    double values[3], axes[9];
    if (!eigen(wfn, cp->xyz, values, axes) || !(values[0] < 0 && values[2] > 0)) return 0;
    const double span = 0.38;
    const double u[3] = {axes[2], axes[5], axes[8]}, v[3] = {axes[0], axes[3], axes[6]};
    fprintf(out, "{\"cp\":%d,\"n\":%d,\"span\":%.3f,\"u\":", index, GRID, span);
    vec(out, u);
    fputs(",\"v\":", out);
    vec(out, v);
    fputs(",\"z\":[", out);
    for (int y = 0; y < GRID; ++y) {
        for (int x = 0; x < GRID; ++x) {
            const double a = span * (2.0 * x / (GRID - 1) - 1.0);
            const double b = span * (2.0 * y / (GRID - 1) - 1.0);
            double xyz[3], rho;
            for (int k = 0; k < 3; ++k) xyz[k] = cp->xyz[k] + a * u[k] + b * v[k];
            if (field((void *)wfn, xyz, 0, NULL, &rho, NULL, NULL) != AIM_OK || !isfinite(rho)) return 0;
            fprintf(out, "%s%.7g", (y || x) ? "," : "", rho - cp->rho);
        }
    }
    fputs("]}", out);
    return 1;
}

static int tetrahedrane(FILE *out, aim_ctx *ctx, const char *input, const char *svg)
{
    aim_wfn *wfn = aim_wfn_load_wfx(input, NULL);
    if (!wfn) return 0;
    aim_scene s;
    int32_t rc = aim_scene_build(ctx, wfn, "Tetrahedrane", AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS, &s);
    if (rc != AIM_OK) { aim_wfn_destroy(wfn); return 0; }
    int counts[4] = {0};
    const aim_scene_cp *cage = NULL;
    for (int32_t i = 0; i < s.n_cps; ++i) {
        int k = (s.cps[i].signature + 3) / 2;
        if (k >= 0 && k < 4) ++counts[k];
        if (s.cps[i].signature == 3) cage = &s.cps[i];
    }
    fprintf(stderr, "Tetrahedrane critical points %d/%d/%d/%d, %d bond paths\n",
            counts[0], counts[1], counts[2], counts[3], s.n_lines);
    int ok = counts[0] == 8 && counts[1] == 10 && counts[2] == 4 && counts[3] == 1 && s.n_lines == 10;
    if (!ok) goto done;
    if (aim_scene_export_svg(&s, svg) != AIM_OK) { ok = 0; goto done; }
    fputs("{\"scene\":", out);
    scene(out, &s);
    fputs(",\"separatrices\":[", out);
    int n_paths = 0, cage_paths = 0, ring_paths = 0;
    for (int32_t i = 0; i < s.n_cps; ++i) {
        const aim_scene_cp *ring = &s.cps[i];
        if (ring->signature != 1) continue;
        double values[3], axes[9], path[TRACE_POINTS][3];
        if (!eigen(wfn, ring->xyz, values, axes)) { ok = 0; goto done; }
        const double normal[3] = {axes[0], axes[3], axes[6]};
        int n = trace(wfn, ring->xyz, cage->xyz, normal, -1, path);
        if (n) {
            fprintf(out, "%s{\"kind\":\"cage\",\"xyz\":", n_paths++ ? "," : "");
            points(out, n, path[0]);
            fputc('}', out);
            ++cage_paths;
        }
        /* Among the six carbon-edge saddles, its three face edges are the closest. */
        const aim_scene_cp *nearest[3] = {NULL, NULL, NULL};
        double distances[3] = {DBL_MAX, DBL_MAX, DBL_MAX};
        for (int32_t j = 0; j < s.n_cps; ++j) {
            const aim_scene_cp *bond = &s.cps[j];
            if (bond->signature != -1) continue;
            double d = dist(ring->xyz, bond->xyz);
            for (int rank = 0; rank < 3; ++rank) if (d < distances[rank]) {
                for (int end = 2; end > rank; --end) {
                    distances[end] = distances[end - 1];
                    nearest[end] = nearest[end - 1];
                }
                distances[rank] = d;
                nearest[rank] = bond;
                break;
            }
        }
        for (int j = 0; j < 3; ++j) if (nearest[j]) {
            n = trace(wfn, ring->xyz, nearest[j]->xyz, normal, 1, path);
            if (n) {
                fprintf(out, "%s{\"kind\":\"ring\",\"xyz\":", n_paths++ ? "," : "");
                points(out, n, path[0]);
                fputc('}', out);
                ++ring_paths;
            }
        }
    }
    fprintf(stderr, "Tetrahedrane separatrices %d ring–bond, %d ring–cage\n", ring_paths, cage_paths);
    if (ring_paths != 12 || cage_paths != 4) { ok = 0; goto done; }
    fputs("],\"planes\":[", out);
    int n_planes = 0;
    for (int32_t i = 0; i < s.n_cps; ++i) {
        if (abs(s.cps[i].signature) != 1) continue;
        if (n_planes++) fputc(',', out);
        if (!write_plane(out, wfn, i, &s.cps[i])) { ok = 0; goto done; }
    }
    fputs("]}", out);
done:
    aim_scene_free(&s);
    aim_wfn_destroy(wfn);
    return ok;
}

static aim_wfn *water(aim_ctx *ctx, struct water_frame *f, double t, int insertion)
{
    const double theta = (104.5 + (insertion ? 0.0 : 17.0 * (2 * t - 1))) * AIM_PI / 180.0;
    const double half_width = 1.81 * sin(theta / 2);
    const double height = 1.81 * cos(theta / 2);
    f->t = t;
    f->energy = NAN;
    f->hh = -1;
    f->computed = 0;
    f->bond_mask_valid = 0;
    f->bond_mask = 0;
    for (int i = 0; i < 4; ++i) f->cp_counts[i] = -1;
    f->cp_gap = f->curvature = -1;
    memset(f->xyz, 0, sizeof(f->xyz));
    if (insertion) {
        f->xyz[1] = 3.4 + (height - 3.4) * t;
        f->xyz[3] = -(0.7 + (half_width - 0.7) * t * t);
    } else {
        f->xyz[1] = height;
        f->xyz[3] = -half_width;
    }
    f->xyz[6] = -f->xyz[3];
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, 3, water_z, f->xyz, 0, 1, &f->energy);
    if (!wfn || aim_scene_build(ctx, wfn, "Water", AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS, &f->scene) != AIM_OK) {
        aim_wfn_destroy(wfn);
        return NULL;
    }
    f->computed = 1;
    for (int i = 0; i < 4; ++i) f->cp_counts[i] = 0;
    for (int32_t i = 0; i < f->scene.n_cps; ++i) {
        const int signature = f->scene.cps[i].signature;
        const int slot = signature == -3 ? 0 : signature == -1 ? 1 : signature == 1 ? 2 : signature == 3 ? 3 : -1;
        if (slot >= 0) ++f->cp_counts[slot];
    }
    f->bond_mask_valid = 1;
    int unknown_endpoint = 0, hh_found = 0;
    for (int32_t i = 0; i < f->scene.n_lines; ++i) {
        const aim_scene_polyline *line = &f->scene.lines[i];
        if (line->atom_a < 0 || line->atom_b < 0 || line->atom_a >= 3 || line->atom_b >= 3) {
            unknown_endpoint = 1;
            f->bond_mask_valid = 0;
            continue;
        }
        const int lo = line->atom_a < line->atom_b ? line->atom_a : line->atom_b;
        const int hi = line->atom_a < line->atom_b ? line->atom_b : line->atom_a;
        f->bond_mask |= 1U << (3 * lo + hi);
        if (lo == 1 && hi == 2) hh_found = 1;
    }
    f->hh = unknown_endpoint ? -1 : hh_found;
    return wfn;
}

static int water_halfbond(const struct water_frame *f)
{
    int best = -1;
    double d_best = DBL_MAX;
    for (int32_t i = 0; i < f->scene.n_cps; ++i) {
        const aim_scene_cp *cp = &f->scene.cps[i];
        if (cp->signature != -1) continue;
        const double d = hypot(hypot(cp->xyz[0], cp->xyz[1]), cp->xyz[2]);
        if (d < d_best) { best = i; d_best = d; }
    }
    return best;
}

static void water_record(FILE *out, const struct water_frame *f)
{
    fprintf(out, "{\"t\":%.9g,\"hh\":%d,\"computed\":%s,\"cp\":", f->t, f->hh,
            f->computed ? "true" : "false");
    if (f->computed) fprintf(out, "[%d,%d,%d,%d]", f->cp_counts[0], f->cp_counts[1], f->cp_counts[2], f->cp_counts[3]);
    else fputs("null", out);
    fprintf(out, ",\"bondmask\":%u,\"bondmask_valid\":%s,\"xyz\":", f->bond_mask,
            f->bond_mask_valid ? "true" : "false");
    points(out, 3, f->xyz);
    fputs(",\"scene\":", out);
    if (f->scene.n_atoms) scene(out, &f->scene);
    else fputs("null", out);
    fprintf(out, ",\"gap\":%.9g,\"curvature\":%.9g}", f->cp_gap, f->curvature);
}

static int water_frames_add(aim_ctx *ctx, struct water_frames *frames, double t, size_t *index)
{
    for (size_t i = 0; i < frames->count; ++i) {
        if (frames->items[i].t == t) { *index = i; return 1; }
    }
    if (frames->count == frames->capacity) {
        size_t capacity = frames->capacity ? 2 * frames->capacity : WATER_UNIFORM_FRAMES;
        if (capacity < frames->capacity || capacity > SIZE_MAX / sizeof(*frames->items)) return 0;
        struct water_frame *items = realloc(frames->items, capacity * sizeof(*items));
        if (!items) return 0;
        frames->items = items;
        frames->capacity = capacity;
    }
    const size_t i = frames->count++;
    memset(&frames->items[i], 0, sizeof(frames->items[i]));
    aim_wfn *wfn = water(ctx, &frames->items[i], t, 1);
    aim_wfn_destroy(wfn);
    *index = i;
    return 1;
}

static int water_event_key_valid(const struct water_frame *frame, enum water_event_kind kind)
{
    if (!frame->computed) return 0;
    if (kind == WATER_EVENT_BOND_GRAPH) return frame->bond_mask_valid;
    if (kind == WATER_EVENT_HH_PATH) return frame->hh >= 0;
    return 1;
}

static int water_event_key_equal(const struct water_frame *a, const struct water_frame *b,
                                 enum water_event_kind kind)
{
    if (kind == WATER_EVENT_BOND_GRAPH) return a->bond_mask == b->bond_mask;
    if (kind == WATER_EVENT_HH_PATH) return a->hh == b->hh;
    for (int i = 0; i < 4; ++i) if (a->cp_counts[i] != b->cp_counts[i]) return 0;
    return 1;
}

static const char *water_event_name(enum water_event_kind kind)
{
    if (kind == WATER_EVENT_BOND_GRAPH) return "bond_graph";
    if (kind == WATER_EVENT_HH_PATH) return "hh_bond_path";
    return "critical_point_topology";
}

static const char *water_event_status_name(enum water_event_status status)
{
    if (status == WATER_EVENT_UNRESOLVED) return "unresolved_sample";
    if (status == WATER_EVENT_BRANCH_CHANGE) return "additional_branch_inside_bracket";
    if (status == WATER_EVENT_STEP_LIMIT) return "refinement_limit";
    return "bracketed";
}

static void water_event_endpoints(struct water_event *event,
                                  const struct water_frame *lo, const struct water_frame *hi)
{
    event->lo = lo->t;
    event->hi = hi->t;
    event->lo_hh = lo->hh;
    event->hi_hh = hi->hh;
    event->lo_bond_mask = lo->bond_mask;
    event->hi_bond_mask = hi->bond_mask;
    for (int i = 0; i < 4; ++i) {
        event->lo_cp[i] = lo->cp_counts[i];
        event->hi_cp[i] = hi->cp_counts[i];
    }
}

static int water_refine_event(aim_ctx *ctx, struct water_frames *frames,
                              enum water_event_kind kind, size_t left, size_t right,
                              struct water_event *event)
{
    event->kind = kind;
    event->status = WATER_EVENT_BRACKETED;
    event->has_unresolved_t = 0;
    for (int step = 0; step < WATER_MAX_EVENT_STEPS; ++step) {
        const double lo = frames->items[left].t, hi = frames->items[right].t;
        if (hi - lo <= WATER_EVENT_WIDTH) break;
        const double t = lo + 0.5 * (hi - lo);
        size_t middle = 0;
        if (!water_frames_add(ctx, frames, t, &middle)) return 0;
        const struct water_frame *sample = &frames->items[middle];
        if (!water_event_key_valid(sample, kind)) {
            event->status = WATER_EVENT_UNRESOLVED;
            event->unresolved_t = t;
            event->has_unresolved_t = 1;
            break;
        }
        if (water_event_key_equal(sample, &frames->items[left], kind)) left = middle;
        else if (water_event_key_equal(sample, &frames->items[right], kind)) right = middle;
        else {
            event->status = WATER_EVENT_BRANCH_CHANGE;
            event->unresolved_t = t;
            event->has_unresolved_t = 1;
            break;
        }
    }
    if (event->status == WATER_EVENT_BRACKETED &&
        frames->items[right].t - frames->items[left].t > WATER_EVENT_WIDTH)
        event->status = WATER_EVENT_STEP_LIMIT;
    water_event_endpoints(event, &frames->items[left], &frames->items[right]);
    return 1;
}

static void water_event_record(FILE *out, const struct water_event *event)
{
    fprintf(out, "{\"kind\":\"%s\",\"status\":\"%s\",\"lo\":%.9g,\"hi\":%.9g,\"width\":%.9g,"
                 "\"left\":{\"hh\":%d,\"cp\":[%d,%d,%d,%d],\"bondmask\":%u},"
                 "\"right\":{\"hh\":%d,\"cp\":[%d,%d,%d,%d],\"bondmask\":%u}",
            water_event_name(event->kind), water_event_status_name(event->status), event->lo, event->hi,
            event->hi - event->lo, event->lo_hh, event->lo_cp[0], event->lo_cp[1], event->lo_cp[2],
            event->lo_cp[3], event->lo_bond_mask, event->hi_hh, event->hi_cp[0], event->hi_cp[1],
            event->hi_cp[2], event->hi_cp[3], event->hi_bond_mask);
    if (event->has_unresolved_t) fprintf(out, ",\"unresolved_t\":%.9g", event->unresolved_t);
    fputc('}', out);
}

static int water_frame_compare(const void *left, const void *right)
{
    const struct water_frame *a = left, *b = right;
    return a->t < b->t ? -1 : a->t > b->t ? 1 : 0;
}

static struct water_frame *water_frame_at(struct water_frames *frames, double t)
{
    for (size_t i = 0; i < frames->count; ++i) if (frames->items[i].t == t) return &frames->items[i];
    return NULL;
}

static aim_ctx *gallery_serial_child_ctx(void)
{
    aim_ctx *sub = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!sub) return NULL;
    if (aim_ctx_set_param_f64(sub, "scene.path_max_step", 0.005) != AIM_OK ||
        aim_ctx_set_param_i64(sub, "scene.path_max_steps", 4096) != AIM_OK) {
        aim_ctx_destroy(sub);
        return NULL;
    }
    return sub;
}

typedef struct water_batch_job {
    struct water_frame *items;
    int insertion;
    int *status;
} water_batch_job;

static void water_batch_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    water_batch_job *job = (water_batch_job *)arg;
    aim_ctx *sub = gallery_serial_child_ctx();
    if (!sub) {
        for (aim_int i = begin; i < end; ++i) job->status[i] = 0;
        return;
    }
    const double denom = job->insertion ? (double)(WATER_UNIFORM_FRAMES - 1) : 6.0;
    for (aim_int i = begin; i < end; ++i) {
        memset(&job->items[i], 0, sizeof(job->items[i]));
        aim_wfn *wfn = water(sub, &job->items[i], (double)i / denom, job->insertion);
        job->status[i] = wfn != NULL ? 1 : 0;
        aim_wfn_destroy(wfn);
    }
    aim_ctx_destroy(sub);
}

static int water_series(FILE *out, aim_ctx *ctx, const char *svg)
{
    struct water_frames frames = {0};
    struct water_event events[WATER_EVENT_CAPACITY] = {0};
    size_t event_count = 0, hh_event = WATER_EVENT_CAPACITY;
    int ok = 0;
    fputs("{\"scissor\":[", out);
    struct water_frame scissor[7];
    int scissor_ok[7] = {0};
    memset(scissor, 0, sizeof(scissor));
    water_batch_job scissor_job = {scissor, 0, scissor_ok};
    aim_parallel_for(ctx, 7, water_batch_worker, &scissor_job);
    for (int i = 0; i < 7; ++i) {
        if (i) fputc(',', out);
        water_record(out, &scissor[i]);
    }
    if (!scissor_ok[3] || aim_scene_export_svg(&scissor[3].scene, svg) != AIM_OK) {
        for (int i = 0; i < 7; ++i) aim_scene_free(&scissor[i].scene);
        return 0;
    }
    for (int i = 0; i < 7; ++i) aim_scene_free(&scissor[i].scene);

    const size_t uniform_count = WATER_UNIFORM_FRAMES;
    frames.capacity = uniform_count + (size_t)WATER_MAX_EVENT_STEPS * 16u;
    frames.items = calloc(frames.capacity, sizeof(*frames.items));
    int uniform_ok[WATER_UNIFORM_FRAMES] = {0};
    if (!frames.items) goto done;
    frames.count = uniform_count;
    water_batch_job uniform_job = {frames.items, 1, uniform_ok};
    aim_parallel_for(ctx, (aim_int)uniform_count, water_batch_worker, &uniform_job);
    for (size_t i = 0; i < uniform_count; ++i) {
        const struct water_frame *f = &frames.items[i];
        fprintf(stderr, "Insertion uniform t=%.6f computed=%d H-H=%d CPs=%d\n",
                f->t, f->computed, f->hh, f->scene.n_cps);
    }
    for (size_t i = 0; i + 1 < uniform_count; ++i) {
        for (int kind = WATER_EVENT_CP_COUNTS; kind <= WATER_EVENT_HH_PATH; ++kind) {
            const struct water_frame *left = &frames.items[i], *right = &frames.items[i + 1];
            const enum water_event_kind event_kind = (enum water_event_kind)kind;
            if (!water_event_key_valid(left, event_kind) || !water_event_key_valid(right, event_kind) ||
                water_event_key_equal(left, right, event_kind)) continue;
            if (event_count >= WATER_EVENT_CAPACITY ||
                !water_refine_event(ctx, &frames, event_kind, i, i + 1, &events[event_count])) goto done;
            const struct water_event *event = &events[event_count++];
            fprintf(stderr, "Insertion transition %s status=%s t=[%.9f,%.9f] width=%.3g\n",
                    water_event_name(event->kind), water_event_status_name(event->status),
                    event->lo, event->hi, event->hi - event->lo);
            if (event_kind == WATER_EVENT_HH_PATH && hh_event == WATER_EVENT_CAPACITY)
                hh_event = event_count - 1;
        }
    }
    qsort(frames.items, frames.count, sizeof(*frames.items), water_frame_compare);
    fprintf(stderr, "Insertion snapshot summary uniform=%zu actual=%zu event_brackets=%zu target_width=%.3g\n",
            uniform_count, frames.count, event_count, WATER_EVENT_WIDTH);
    const struct water_event *bond_event = hh_event < event_count ? &events[hh_event] : NULL;
    struct water_frame detail = {0};
    aim_wfn *near = NULL;
    int plane_index = -1;
    if (bond_event && bond_event->status == WATER_EVENT_BRACKETED) {
        near = water(ctx, &detail, bond_event->lo, 1);
        plane_index = water_halfbond(&detail);
        if (near && plane_index >= 0) {
            const double *bcp = detail.scene.cps[plane_index].xyz;
            double eval[3], axes[9];
            struct water_frame *lo_frame = water_frame_at(&frames, bond_event->lo);
            if (lo_frame && eigen(near, bcp, eval, axes))
                lo_frame->curvature = fmin(fabs(eval[0]), fmin(fabs(eval[1]), fabs(eval[2])));
            double gap = DBL_MAX;
            for (int32_t k = 0; k < detail.scene.n_cps; ++k) {
                if (detail.scene.cps[k].signature == 1) gap = fmin(gap, dist(detail.scene.cps[k].xyz, bcp));
            }
            if (lo_frame && gap < DBL_MAX) lo_frame->cp_gap = gap;
        }
    }
    fputs("],\"insertion\":[", out);
    for (size_t i = 0; i < frames.count; ++i) {
        if (i) fputc(',', out);
        water_record(out, &frames.items[i]);
    }
    fputs("],\"transition\":", out);
    if (bond_event) fprintf(out, "[%.9g,%.9g]", bond_event->lo, bond_event->hi);
    else fputs("null", out);
    fputs(",\"events\":[", out);
    for (size_t i = 0; i < event_count; ++i) {
        if (i) fputc(',', out);
        water_event_record(out, &events[i]);
    }
    fputs("],\"plane\":", out);
    if (near && plane_index >= 0) {
        if (!write_plane(out, near, plane_index, &detail.scene.cps[plane_index])) {
            aim_wfn_destroy(near);
            aim_scene_free(&detail.scene);
            goto done;
        }
    } else fputs("null", out);
    aim_wfn_destroy(near);
    aim_scene_free(&detail.scene);
    fputc('}', out);
    ok = 1;
done:
    for (size_t i = 0; i < frames.count; ++i) aim_scene_free(&frames.items[i].scene);
    free(frames.items);
    return ok;
}

static void water_plot_point(FILE *out, const double xyz[3], const double origin[3],
                             const double right[3], const double up[3], int panel)
{
    double delta[3] = {xyz[0] - origin[0], xyz[1] - origin[1], xyz[2] - origin[2]};
    fprintf(out, "%.2f %.2f ", 260 + 520 * panel + 70 * dot(delta, right), 166 - 70 * dot(delta, up));
}

static int water_intro(aim_ctx *ctx, const char *input, const char *svg)
{
    aim_wfn *wfn = aim_wfn_load_wfx(input, NULL);
    if (!wfn) return 0;
    aim_scene sc;
    int32_t rc = aim_scene_build(ctx, wfn, "Water RHF/6-31G*",
                         AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_CONTOURS, &sc);
    aim_wfn_destroy(wfn);
    if (rc != AIM_OK) return 0;

    double right[3], up[3], origin[3];
    int n_bonds = 0, n_contours = 0;
    for (int i = 0; i < sc.n_lines; ++i) {
        if (sc.lines[i].kind == AIM_SCENE_LINE_BOND_PATH) ++n_bonds;
        if (sc.lines[i].kind == AIM_SCENE_LINE_CONTOUR && sc.lines[i].level_val >= .01) ++n_contours;
    }
    if (n_bonds != 2 || sc.n_cps != 5 || n_contours == 0 ||
        !aim_scene_water_axes(&sc, right, up, origin)) {
        aim_scene_free(&sc);
        return 0;
    }
    FILE *out = fopen(svg, "wb");
    if (!out) {
        aim_scene_free(&sc);
        return 0;
    }
    fputs("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1040\" height=\"412\" viewBox=\"0 0 1040 412\">\n"
          "<title>Water electron density and molecular graph</title>\n"
          "<desc>Contours and paths computed from the same RHF/6-31G* density. Both panels show oxygen above two hydrogens.</desc>\n"
          "<defs><clipPath id=\"contour-window\"><rect x=\"13\" y=\"42\" width=\"494\" height=\"325\"/></clipPath></defs>\n"
          "<g fill=\"#fbfaf6\" stroke=\"#b4c6c0\">"
          "<rect x=\"1\" y=\"1\" width=\"518\" height=\"410\" rx=\"11\"/>"
          "<rect x=\"521\" y=\"1\" width=\"518\" height=\"410\" rx=\"11\"/></g>\n"
          "<g fill=\"#142e35\" font-family=\"sans-serif\" font-size=\"23\" font-weight=\"bold\">"
          "<text x=\"22\" y=\"33\">Electron-density contours</text>"
          "<text x=\"542\" y=\"33\">Molecular graph</text></g>\n", out);
    for (int panel = 0; panel < 2; ++panel) {
        if (panel == 0) {
            fputs("<g clip-path=\"url(#contour-window)\">"
                  "<path fill=\"none\" stroke=\"#355b64\" stroke-width=\"1.45\" d=\"", out);
        } else {
            fputs("<path fill=\"none\" stroke=\"#19343a\" stroke-width=\"4\" stroke-linecap=\"round\" d=\"", out);
        }
        for (int32_t i = 0; i < sc.n_lines; ++i) {
            const aim_scene_polyline *line = &sc.lines[i];
            int draw = panel == 0 ? line->kind == AIM_SCENE_LINE_CONTOUR && line->level_val >= .01
                                  : line->kind == AIM_SCENE_LINE_BOND_PATH;
            if (!draw) continue;
            for (int32_t j = 0; j < line->n_pts; ++j) {
                fputc(j == 0 ? 'M' : 'L', out);
                water_plot_point(out, sc.line_pts_xyz + 3 * (line->pt_offset + j), origin, right, up, panel);
            }
        }
        fputs(panel == 0 ? "\"/></g>\n" : "\"/>\n", out);
        if (panel == 1) {
            for (int32_t a = 0; a < sc.n_atoms; ++a) {
                int oxygen = sc.atom_Z[a] == 8;
                fputs("<g transform=\"translate(", out);
                water_plot_point(out, sc.atom_xyz + 3 * a, origin, right, up, panel);
                fprintf(out, ")\"><circle r=\"%d\" fill=\"%s\" stroke=\"#7e655c\" stroke-width=\"1.7\"/>"
                        "<text y=\"6\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"19\" "
                        "font-weight=\"bold\" fill=\"#19343a\">%s</text></g>\n",
                        oxygen ? 19 : 15, oxygen ? "#ed9d83" : "#faf4e7", oxygen ? "O" : "H");
            }
        }
        for (int32_t i = 0; i < sc.n_cps; ++i) {
            const aim_scene_cp *cp = &sc.cps[i];
            if (cp->signature != -1) continue;
            fputs("<g transform=\"translate(", out);
            water_plot_point(out, cp->xyz, origin, right, up, panel);
            fputs(")\"><circle r=\"5.5\" fill=\"#1f775e\" stroke=\"#fbfaf6\" stroke-width=\"1.1\"/></g>\n", out);
        }
    }
    fputs("<g font-family=\"sans-serif\" font-size=\"16\" fill=\"#364e54\">"
          "<text x=\"22\" y=\"393\">Contours from 0.01 to 2.5 e/bohr&#179;</text>"
          "<circle cx=\"548\" cy=\"388\" r=\"5.5\" fill=\"#1f775e\"/>"
          "<text x=\"562\" y=\"393\">Bond critical point</text>"
          "<path stroke=\"#364e54\" stroke-width=\"2\" d=\"M899 389h70\"/>"
          "<text x=\"977\" y=\"393\">1 bohr</text></g></svg>\n", out);
    aim_scene_free(&sc);
    int ok = !ferror(out);
    if (fclose(out) != 0) ok = 0;
    if (!ok) remove(svg);
    return ok;
}

enum { BASIN_TRACE_CAPACITY = 2 * TRACE_POINTS + 5 };
struct basin_path {
    double points[BASIN_TRACE_CAPACITY][2];
    int n;
};

struct water_slice {
    double origin[3], right[3], up[3];
};

static const double water_frame_lo[2] = {-3.3, -2.7};
static const double water_frame_hi[2] = { 3.3,  1.9};

static void water_slice_project(const struct water_slice *slice, const double xyz[3], double p[2])
{
    double r[3];
    for (int k = 0; k < 3; ++k) r[k] = xyz[k] - slice->origin[k];
    p[0] = dot(r, slice->right);
    p[1] = dot(r, slice->up);
}

static int water_slice_trace(const aim_density_source *source, const struct water_slice *slice,
                             const double seed[3], struct basin_path *path)
{
    double xyz[3], scratch = 0;
    double step = .026;
    int32_t rejects = 0;
    memcpy(xyz, seed, sizeof(xyz));
    path->n = 1;
    water_slice_project(slice, xyz, path->points[0]);
    while (path->n < TRACE_POINTS) {
        double next[3], p[2];
        if (aim_topology_flow_advance(source, &scratch, xyz, -1, .085, &step,
                                      &rejects, next, NULL) != AIM_OK) return 0;
        water_slice_project(slice, next, p);
        const double *prev = path->points[path->n - 1];
        double stop = 1, wall = 0;
        int hit = -1;
        for (int k = 0; k < 2; ++k) {
            if (p[k] >= water_frame_lo[k] && p[k] <= water_frame_hi[k]) continue;
            double edge = (p[k] < water_frame_lo[k]) ? water_frame_lo[k] : water_frame_hi[k];
            double t = (edge - prev[k]) / (p[k] - prev[k]);
            if (t < stop) {
                stop = t;
                wall = edge;
                hit = k;
            }
        }
        if (hit >= 0) {
            double *end = path->points[path->n++];
            for (int k = 0; k < 2; ++k) end[k] = prev[k] + stop * (p[k] - prev[k]);
            end[hit] = wall;
            return 1;
        }
        memcpy(path->points[path->n++], p, sizeof(p));
        for (int k = 0; k < 3; ++k)
            xyz[k] = slice->origin[k] + p[0] * slice->right[k] + p[1] * slice->up[k];
    }
    return 0;
}

static int water_slice_ias(const aim_density_source *source, const struct water_slice *slice,
                           const aim_scene_cp *cp, struct basin_path *ias)
{
    double h[9], rho, hv[3], hu[3];
    if (field(source->user, cp->xyz, 2, NULL, &rho, NULL, h) != AIM_OK) return 0;
    for (int k = 0; k < 3; ++k) {
        hu[k] = dot(h + 3 * k, slice->right);
        hv[k] = dot(h + 3 * k, slice->up);
    }
    const double theta = .5 * atan2(2 * dot(slice->right, hv), dot(slice->right, hu) - dot(slice->up, hv));
    struct basin_path branches[2];
    for (int side = 0; side < 2; ++side) {
        double seed[3], sign = side ? 1e-5 : -1e-5;
        for (int k = 0; k < 3; ++k) {
            seed[k] = cp->xyz[k] + sign * (-sin(theta) * slice->right[k] + cos(theta) * slice->up[k]);
        }
        if (!water_slice_trace(source, slice, seed, &branches[side])) return 0;
    }
    ias->n = 0;
    for (int i = branches[0].n - 1; i >= 0; --i) {
        memcpy(ias->points[ias->n++], branches[0].points[i], sizeof(ias->points[0]));
    }
    water_slice_project(slice, cp->xyz, ias->points[ias->n++]);
    memcpy(ias->points + ias->n, branches[1].points, (size_t)branches[1].n * sizeof(ias->points[0]));
    ias->n += branches[1].n;
    return 1;
}

static double water_frame_position(const double xy[2])
{
    double width = water_frame_hi[0] - water_frame_lo[0], height = water_frame_hi[1] - water_frame_lo[1];
    if (xy[1] == water_frame_lo[1]) return (xy[0] - water_frame_lo[0]) / width;
    if (xy[0] == water_frame_hi[0]) return 1 + (xy[1] - water_frame_lo[1]) / height;
    if (xy[1] == water_frame_hi[1]) return 2 + (water_frame_hi[0] - xy[0]) / width;
    return 3 + (water_frame_hi[1] - xy[1]) / height;
}

static int water_polygon_contains(const struct basin_path *polygon, const double point[2])
{
    int inside = 0;
    for (int i = 0, j = polygon->n - 1; i < polygon->n; j = i++) {
        const double *a = polygon->points[i], *b = polygon->points[j];
        if ((a[1] > point[1]) == (b[1] > point[1])) continue;
        if (point[0] < a[0] + (point[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])) inside = !inside;
    }
    return inside;
}

static int water_hydrogen_polygon(const struct basin_path *ias, const double hydrogen[2],
                                  const double oxygen[2], struct basin_path *polygon)
{
    for (int reversed = 0; reversed < 2; ++reversed) {
        polygon->n = ias->n;
        for (int i = 0; i < ias->n; ++i) {
            int src = reversed ? ias->n - 1 - i : i;
            memcpy(polygon->points[i], ias->points[src], sizeof(polygon->points[i]));
        }
        double start = water_frame_position(polygon->points[polygon->n - 1]);
        double end = water_frame_position(polygon->points[0]);
        if (end <= start) end += 4;
        for (int j = (int)start + 1; j < end; ++j) {
            int corner = j % 4;
            double *p = polygon->points[polygon->n++];
            p[0] = (corner == 1 || corner == 2) ? water_frame_hi[0] : water_frame_lo[0];
            p[1] = (corner >= 2) ? water_frame_hi[1] : water_frame_lo[1];
        }
        if (water_polygon_contains(polygon, hydrogen) && !water_polygon_contains(polygon, oxygen)) return 1;
    }
    return 0;
}

static void water_basin_point(FILE *out, const double xy[2])
{
    fprintf(out, "%.2f %.2f ", 320 + 83 * xy[0], 205 - 83 * xy[1]);
}

static void water_basin_path(FILE *out, const struct basin_path *path)
{
    for (int i = 0; i < path->n; ++i) {
        fputc(i == 0 ? 'M' : 'L', out);
        water_basin_point(out, path->points[i]);
    }
}

static void water_scene_contours(FILE *out, const aim_scene *sc, const struct water_slice *slice)
{
    fputs("<g clip-path=\"url(#water-frame)\" fill=\"none\" stroke=\"#536b68\" "
          "stroke-width=\".9\" stroke-linecap=\"round\" stroke-linejoin=\"round\">\n", out);
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *line = &sc->lines[i];
        if (line->kind != AIM_SCENE_LINE_CONTOUR || line->level_val < .01) continue;
        fputs("<path d=\"", out);
        for (int32_t j = 0; j < line->n_pts; ++j) {
            double p[2];
            water_slice_project(slice, sc->line_pts_xyz + 3 * (line->pt_offset + j), p);
            fputc(j == 0 ? 'M' : 'L', out);
            water_basin_point(out, p);
        }
        fputs("\"/>\n", out);
    }
    fputs("</g>\n", out);
}

static int water_basins(aim_ctx *ctx, const char *input, const char *svg,
                        int draw_contours, int draw_flow)
{
    aim_wfn *wfn = aim_wfn_load_wfx(input, NULL);
    if (!wfn) return 0;
    aim_scene sc;
    int32_t scene_flags = AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS;
    if (draw_contours) scene_flags |= AIM_SCENE_INCLUDE_CONTOURS;
    int32_t rc = aim_scene_build(ctx, wfn, "Water RHF/6-31G*", scene_flags, &sc);
    if (rc != AIM_OK) {
        aim_wfn_destroy(wfn);
        return 0;
    }
    const aim_density_source source = {.eval = field, .user = wfn};
    struct water_slice slice;
    struct basin_path ias[2], hbasin[2];
    int n_ias = 0, n_contours = 0, ok = 0;
    if (draw_contours) {
        for (int32_t i = 0; i < sc.n_lines; ++i) {
            if (sc.lines[i].kind == AIM_SCENE_LINE_CONTOUR && sc.lines[i].level_val >= .01) ++n_contours;
        }
    }
    if (draw_contours && n_contours == 0) goto done;
    if (sc.n_cps != 5 || !aim_scene_water_axes(&sc, slice.right, slice.up, slice.origin)) goto done;
    for (int32_t i = 0; i < sc.n_cps; ++i) {
        const aim_scene_cp *cp = &sc.cps[i];
        if (cp->signature != -1) continue;
        double nearest = DBL_MAX, h[2], o[2] = {0, 0};
        for (int32_t a = 0; a < sc.n_atoms; ++a) {
            const double *atom = sc.atom_xyz + 3 * a;
            double d = dist(cp->xyz, atom);
            if (sc.atom_Z[a] == 1 && d < nearest) {
                nearest = d;
                water_slice_project(&slice, atom, h);
            }
        }
        if (n_ias >= 2 || nearest == DBL_MAX || !water_slice_ias(&source, &slice, cp, &ias[n_ias]) ||
            !water_hydrogen_polygon(&ias[n_ias], h, o, &hbasin[n_ias])) goto done;
        ++n_ias;
    }
    if (n_ias != 2) goto done;
    FILE *out = fopen(svg, "wb");
    if (!out) goto done;
    fputs("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"640\" height=\"475\" viewBox=\"0 0 640 475\">\n", out);
    fputs(draw_contours
          ? "<title>Water density contours, basins and zero-flux boundaries in the molecular plane</title>\n"
          : "<title>Water basins and zero-flux boundaries in the molecular plane</title>\n", out);
    fputs("<defs><marker id=\"ascent\" viewBox=\"0 0 6 6\" refX=\"4.5\" refY=\"3\" "
          "markerWidth=\"6\" markerHeight=\"6\" orient=\"auto\"><path d=\"M0 0L6 3L0 6Z\" fill=\"#6c8282\"/></marker></defs>\n"
          "<rect width=\"640\" height=\"475\" fill=\"#fbfaf6\"/>"
          "<g font-family=\"sans-serif\" fill=\"#19343a\"><text x=\"46\" y=\"30\" font-size=\"21\" font-weight=\"bold\">", out);
    fputs(draw_contours ? "Water contours and basins in the molecular plane" :
          "Water basins in the molecular plane", out);
    fputs("</text></g>\n", out);
    if (draw_contours) {
        fputs("<defs><clipPath id=\"water-frame\"><rect x=\"46.1\" y=\"47.3\" "
              "width=\"547.8\" height=\"381.8\"/></clipPath></defs>\n", out);
    }
    fputs("<rect x=\"46.1\" y=\"47.3\" width=\"547.8\" height=\"381.8\" fill=\"#d9ebe7\"/>\n", out);
    for (int i = 0; i < n_ias; ++i) {
        fputs("<path fill=\"#f2e8d3\" d=\"", out);
        water_basin_path(out, &hbasin[i]);
        fputs("Z\"/>\n", out);
    }
    if (draw_contours) water_scene_contours(out, &sc, &slice);
    int n_flow = 0;
    if (draw_flow) {
        fputs("<g fill=\"none\" stroke=\"#6c8282\" stroke-opacity=\".63\" stroke-width=\".8\">\n", out);
        for (int32_t i = 0; i < sc.n_cps; ++i) {
            const aim_scene_cp *cp = &sc.cps[i];
            if (cp->signature != -3) continue;
            for (int j = 0; j < 24; ++j) {
                const double theta = (j + .29) * (AIM_TWO_PI / 24);
                double seed[3];
                for (int k = 0; k < 3; ++k) {
                    seed[k] = cp->xyz[k] + .12 * (cos(theta) * slice.right[k] + sin(theta) * slice.up[k]);
                }
                struct basin_path line;
                (void)water_slice_trace(&source, &slice, seed, &line);
                if (line.n < 5) continue;
                ++n_flow;
                fputs("<path d=\"", out);
                water_basin_path(out, &line);
                const int mid = line.n / 2;
                fputs("\"/><path marker-end=\"url(#ascent)\" d=\"M", out);
                water_basin_point(out, line.points[mid]);
                fputc('L', out);
                water_basin_point(out, line.points[mid - 1]);
                fputs("\"/>\n", out);
            }
        }
        fputs("</g>", out);
    }
    fputs("<path fill=\"none\" stroke=\"#20343b\" stroke-width=\"2.4\" d=\"", out);
    for (int32_t i = 0; i < sc.n_lines; ++i) {
        const aim_scene_polyline *line = &sc.lines[i];
        if (line->kind != AIM_SCENE_LINE_BOND_PATH) continue;
        for (int32_t j = 0; j < line->n_pts; ++j) {
            double p[2];
            water_slice_project(&slice, sc.line_pts_xyz + 3 * (line->pt_offset + j), p);
            fputc(j == 0 ? 'M' : 'L', out);
            water_basin_point(out, p);
        }
    }
    fputs("\"/><path fill=\"none\" stroke=\"#176752\" stroke-width=\"4.2\" d=\"", out);
    for (int i = 0; i < n_ias; ++i) water_basin_path(out, &ias[i]);
    fputs("\"/><rect x=\"46.1\" y=\"47.3\" width=\"547.8\" height=\"381.8\" fill=\"none\" stroke=\"#95adaa\"/>\n", out);
    for (int32_t i = 0; i < sc.n_cps; ++i) {
        const aim_scene_cp *cp = &sc.cps[i];
        double p[2];
        water_slice_project(&slice, cp->xyz, p);
        fputs("<g transform=\"translate(", out);
        water_basin_point(out, p);
        if (cp->signature == -1) {
            fputs(")\"><circle r=\"5.5\" fill=\"#176752\" stroke=\"white\" stroke-width=\"1.2\"/></g>\n", out);
        } else {
            const int oxygen = fabs(p[0]) < .3;
            fprintf(out, ")\"><circle r=\"10\" fill=\"%s\" stroke=\"#294448\"/>"
                    "<text y=\"4.4\" fill=\"#19343a\" font-family=\"sans-serif\" font-size=\"13\" "
                    "text-anchor=\"middle\" font-weight=\"bold\">%s</text></g>\n",
                    oxygen ? "#ed9d83" : "#faf4e7", oxygen ? "O" : "H");
        }
    }
    if (draw_contours) {
        fputs("<g font-family=\"sans-serif\" font-size=\"14\" fill=\"#364e54\">"
              "<path stroke=\"#536b68\" stroke-width=\"1.3\" d=\"M46 451h27\"/>"
              "<text x=\"80\" y=\"456\">Density contour</text>"
              "<path stroke=\"#176752\" stroke-width=\"4.2\" d=\"M198 451h27\"/>"
              "<text x=\"232\" y=\"456\">IAS</text>"
              "<path stroke=\"#20343b\" stroke-width=\"2.4\" d=\"M286 451h27\"/>"
              "<text x=\"320\" y=\"456\">Bond path</text>"
              "<path stroke=\"#364e54\" stroke-width=\"2\" d=\"M434 451h83\"/>"
              "<text x=\"525\" y=\"456\">1 bohr</text></g></svg>\n", out);
    } else {
        fputs("<g font-family=\"sans-serif\" font-size=\"14\" fill=\"#364e54\">"
              "<path stroke=\"#176752\" stroke-width=\"4.2\" d=\"M46 451h27\"/><text x=\"80\" y=\"456\">IAS</text>"
              "<path stroke=\"#20343b\" stroke-width=\"2.4\" d=\"M153 451h27\"/>"
              "<text x=\"187\" y=\"456\">Bond path</text>"
              "<path stroke=\"#6c8282\" marker-end=\"url(#ascent)\" d=\"M283 451h27\"/>"
              "<text x=\"317\" y=\"456\">Density ascent</text>"
              "<path stroke=\"#364e54\" stroke-width=\"2\" d=\"M453 451h83\"/>"
              "<text x=\"544\" y=\"456\">1 bohr</text></g></svg>\n", out);
    }
    ok = (!draw_flow || n_flow >= 60) && !ferror(out);
    if (fclose(out) != 0) ok = 0;
    if (!ok) remove(svg);
    if (draw_flow) fprintf(stderr, "Water basin slice: %d IAS cuts reach the frame; %d gradient paths drawn.\n", n_ias, n_flow);
done:
    aim_scene_free(&sc);
    aim_wfn_destroy(wfn);
    return ok;
}

int main(int argc, char **argv)
{
    const int intro = argc == 4 && strcmp(argv[1], "--water-intro") == 0;
    const int basins = argc == 4 && strcmp(argv[1], "--water-basins") == 0;
    const int contours = argc == 4 && strcmp(argv[1], "--water-contour-basins") == 0;
    if (argc != 5 && !intro && !basins && !contours) {
        fputs("usage: aim_gallery_gen tetrahedrane.wfx gallery.json water.svg tetrahedrane.svg\n"
              "       aim_gallery_gen --water-intro water.wfx figure.svg\n"
              "       aim_gallery_gen --water-basins water.wfx figure.svg\n"
              "       aim_gallery_gen --water-contour-basins water.wfx figure.svg\n", stderr);
        return EXIT_FAILURE;
    }
    int32_t n_workers = 4;
    const char *env_t = getenv("AIM_TEST_THREAD_COUNT");
    if (env_t && *env_t) {
        char *end = NULL;
        long parsed = strtol(env_t, &end, 10);
        if (end != env_t && *end == '\0' && parsed >= 1L && parsed <= (long)INT32_MAX) {
            n_workers = (int32_t)parsed;
        }
    }
    aim_ctx *ctx = aim_ctx_create(n_workers > 1 ? AIM_EXEC_OSTHREAD : AIM_EXEC_SERIAL, n_workers);
    if (!ctx) return EXIT_FAILURE;
    if (intro || basins || contours) {
        int ok = intro ? water_intro(ctx, argv[2], argv[3]) :
                  water_basins(ctx, argv[2], argv[3], contours, basins);
        aim_ctx_destroy(ctx);
        return ok ? EXIT_SUCCESS : EXIT_FAILURE;
    }
    int32_t path_rc = aim_ctx_set_param_f64(ctx, "scene.path_max_step", 0.005);
    if (path_rc == AIM_OK) path_rc = aim_ctx_set_param_i64(ctx, "scene.path_max_steps", 4096);
    if (path_rc != AIM_OK) {
        fprintf(stderr, "aim_gallery_gen: unable to set gallery bond-path resolution (status %d)\n", path_rc);
        aim_ctx_destroy(ctx);
        return EXIT_FAILURE;
    }
    FILE *out = fopen(argv[2], "w");
    if (!out) { perror(argv[2]); aim_ctx_destroy(ctx); return EXIT_FAILURE; }
    fputs("{\"tetrahedrane\":", out);
    int ok = tetrahedrane(out, ctx, argv[1], argv[4]);
    if (ok) {
        fputs(",\"water\":", out);
        ok = water_series(out, ctx, argv[3]);
    }
    if (ok) fputs("}\n", out);
    int closed = fclose(out);
    aim_ctx_destroy(ctx);
    if (!ok || closed != 0) { remove(argv[2]); return EXIT_FAILURE; }
    return EXIT_SUCCESS;
}
