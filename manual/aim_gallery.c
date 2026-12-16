/* Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 * Generate the scientific data for the two AIM gallery views.
 */
#include "aim_internal.h"

#define WATER_CAPACITY 19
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
    f->hh = 0;
    for (int32_t i = 0; i < f->scene.n_lines; ++i) {
        const aim_scene_polyline *line = &f->scene.lines[i];
        if (line->atom_a < 0 || line->atom_b < 0) { f->hh = -1; break; }
        if ((line->atom_a == 1 && line->atom_b == 2) || (line->atom_a == 2 && line->atom_b == 1)) f->hh = 1;
    }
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
    fprintf(out, "{\"t\":%.9g,\"hh\":%d,\"xyz\":", f->t, f->hh);
    points(out, 3, f->xyz);
    fputs(",\"scene\":", out);
    if (f->scene.n_atoms) scene(out, &f->scene);
    else fputs("null", out);
    fprintf(out, ",\"gap\":%.9g,\"curvature\":%.9g}", f->cp_gap, f->curvature);
}

static int water_series(FILE *out, aim_ctx *ctx, const char *svg)
{
    struct water_frame cuts[WATER_CAPACITY] = {0};
    int n = 11, before = -1, after = -1, ok = 0;
    fputs("{\"scissor\":[", out);
    for (int i = 0; i < 7; ++i) {
        struct water_frame f = {0};
        aim_wfn *wfn = water(ctx, &f, i / 6.0, 0);
        if (i) fputc(',', out);
        water_record(out, &f);
        if (i == 3 && (!wfn || aim_scene_export_svg(&f.scene, svg) != AIM_OK)) {
            aim_wfn_destroy(wfn);
            aim_scene_free(&f.scene);
            return 0;
        }
        aim_wfn_destroy(wfn);
        aim_scene_free(&f.scene);
    }
    fputs("],\"insertion\":[", out);
    for (int i = 0; i < n; ++i) aim_wfn_destroy(water(ctx, &cuts[i], i / 10.0, 1));
    for (int i = 0; i < n; ++i) {
        fprintf(stderr, "Insertion t=%.6f H-H=%d CPs=%d\n", cuts[i].t, cuts[i].hh, cuts[i].scene.n_cps);
        if (after >= 0) continue;
        if (cuts[i].hh == 1) before = i;
        if (cuts[i].hh == 0 && before >= 0) after = i;
    }
    if (before < 0 || after < 0 || cuts[n - 1].hh != 0) goto done;
    for (int refine = 0; refine < 6 && n < WATER_CAPACITY; ++refine) {
        const double t = 0.5 * (cuts[before].t + cuts[after].t);
        aim_wfn_destroy(water(ctx, &cuts[n], t, 1));
        if (cuts[n].hh == 1) before = n;
        else if (cuts[n].hh == 0) after = n;
        else { ++n; break; }
        ++n;
    }
    const double lo = cuts[before].t, hi = cuts[after].t;
    struct water_frame detail = {0};
    aim_wfn *near = water(ctx, &detail, lo, 1);
    const int index = water_halfbond(&detail);
    if (!near || index < 0) { aim_wfn_destroy(near); aim_scene_free(&detail.scene); goto done; }
    const double *bcp = detail.scene.cps[index].xyz;
    double eval[3], axes[9];
    if (eigen(near, bcp, eval, axes)) cuts[before].curvature = fmin(fabs(eval[0]), fmin(fabs(eval[1]), fabs(eval[2])));
    double gap = DBL_MAX;
    for (int32_t k = 0; k < detail.scene.n_cps; ++k) {
        if (detail.scene.cps[k].signature == 1) gap = fmin(gap, dist(detail.scene.cps[k].xyz, bcp));
    }
    if (gap < DBL_MAX) cuts[before].cp_gap = gap;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) if (cuts[j].t < cuts[i].t) {
            struct water_frame swap = cuts[j]; cuts[j] = cuts[i]; cuts[i] = swap;
        }
        if (i) fputc(',', out);
        water_record(out, &cuts[i]);
    }
    fprintf(out, "],\"transition\":[%.9g,%.9g],\"plane\":", lo, hi);
    ok = write_plane(out, near, index, &detail.scene.cps[index]);
    aim_wfn_destroy(near);
    aim_scene_free(&detail.scene);
    if (ok) fputc('}', out);
done:
    for (int i = 0; i < n; ++i) aim_scene_free(&cuts[i].scene);
    return ok;
}

int main(int argc, char **argv)
{
    if (argc != 5) {
        fputs("usage: aim_gallery_gen tetrahedrane.wfx gallery.json water.svg tetrahedrane.svg\n", stderr);
        return EXIT_FAILURE;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 4);
    if (!ctx) return EXIT_FAILURE;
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
