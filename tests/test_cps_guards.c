/*
 * test_cps_guards.c -- the steps of the region report that keep a rising path and a capture ball on the right side of
 * a zero of the density (src/aim_cps.c). Each case is a synthetic density whose answer follows from its formula:
 *   - the capture ball around a maximum is cut back where the density is zero on a sample radius, and where the
 *     gradient on the sphere points outward, as it does beyond a zero surface;
 *   - a step from a critical point along an ascending eigenvector is shortened until the midpoint, which lies in a
 *     thin zero of the density, is behind it;
 *   - the rounding-level acceptance of a step, along an eigenvector (also at a density scale of 1e-300) and in the
 *     ascent, and the cosine of two gradients, which is formed from unit vectors so that gradients near the bottom of
 *     the double range keep their sign;
 *   - the capture ball of a maximum whose gradient on the sphere is a few multiples of the smallest subnormal (density
 *     scale 1e-300): the inward direction is the sign of a cosine, not of a raw dot product that rounds to zero;
 *   - the certificate of a source (aim_sym_detect_source, which the search asks for before it allocates its own scratch)
 *     takes the scratch of its probes from the n_scratch that the caller declares: a count whose byte size cannot be
 *     represented is refused with AIM_ERR_NOMEM, with no group made and the source not called, and the refusal is made
 *     before calloc is asked, which an address sanitizer stops at (c_cps_regions_scale reached it through the search).
 * With the midpoint check of the eigenvector step removed, the capture ball's sample and gradient checks removed, or
 * the raw dot product of two gradients restored, a case here fails; with the refusal of the certificate removed, the last
 * case fails in a build with AddressSanitizer (calloc parameters overflow) and not in one without.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <float.h>
#include <math.h>
#include <stdio.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

/* rho = rho0 (1 + k z^2) (1 - exp(-((z - zn) / w)^2)): a ridge that rises along z from the origin, with a thin zero at
 * z = zn, where the density is exactly 0 */
typedef struct { double rho0, k, zn, w; } ridge;

static int32_t ridge_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                          double H[9])
{
    (void)scratch;
    const ridge *m = (const ridge *)user;
    const double z = x[2], t = (z - m->zn) / m->w, n = exp(-t * t), r = m->rho0 * (1.0 + m->k * z * z);
    *rho = r * (1.0 - n);
    if (order >= 2) {
        const double dr = 2.0 * m->rho0 * m->k * z, dn = -2.0 * t / m->w * n;
        g[0] = g[1] = 0.0;
        g[2] = dr * (1.0 - n) - r * dn;
        for (int i = 0; i < 9; ++i) H[i] = 0.0;
    }
    return AIM_OK;
}

/* rho = rho0 exp(-(r / s)^2) (1 - exp(-((r - rn) / w)^2)) about the origin: a decreasing envelope with a thin spherical
 * zero at r = rn */
typedef struct { double rho0, s, rn, w; } shell;

static int32_t shell_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                          double H[9])
{
    (void)scratch;
    const shell *m = (const shell *)user;
    const double r = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    const double t = (r - m->rn) / m->w, n = exp(-t * t), e = m->rho0 * exp(-(r / m->s) * (r / m->s));
    *rho = e * (1.0 - n);
    if (order >= 2) {
        const double d = (r > 0.0) ? e * (-2.0 * r / (m->s * m->s) * (1.0 - n) + n * 2.0 * (r - m->rn) / (m->w * m->w)) : 0.0;
        for (int i = 0; i < 3; ++i) g[i] = (r > 0.0) ? d * x[i] / r : 0.0;
        for (int i = 0; i < 9; ++i) H[i] = 0.0;
    }
    return AIM_OK;
}

/* rho = rho0 (1 - r / rn)^2: the density falls to zero at r = rn and rises again beyond it, with no thin feature at all
 * for the floor test to see; only the gradient on a sphere beyond rn points outward */
static int32_t valley_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                           double H[9])
{
    (void)scratch;
    const shell *m = (const shell *)user;
    const double r = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]), q = 1.0 - r / m->rn;
    *rho = m->rho0 * q * q;
    if (order >= 2) {
        const double d = -2.0 * m->rho0 * q / m->rn;
        for (int i = 0; i < 3; ++i) g[i] = (r > 0.0) ? d * x[i] / r : 0.0;
        for (int i = 0; i < 9; ++i) H[i] = 0.0;
    }
    return AIM_OK;
}

/* The scratch that the internal steps take holds n_scratch doubles of the source and one more, the count of its calls
 * (AIM_CPS_NCALL in src/aim_cps.c): a source here has n_scratch = 0, which counts as 1, so the arrays below have 2. */
static aim_density_source source_of(aim_density_jet_fn fn, void *user)
{
    static const double center[3] = {0.0, 0.0, 0.0};
    aim_density_source s = {fn, user, 0, 1, 0, 0, 0, center, NULL, NULL, NULL};
    return s;
}

static int check_eigenvector_step(void)
{
    const double lo[3] = {-1.0, -1.0, -1.0}, hi[3] = {1.0, 1.0, 1.0}, x[3] = {0.0, 0.0, 0.0}, v[3] = {0.0, 0.0, 1.0};
    double scratch[2] = {0.0, 0.0}, y[3], ry = 0.0, gy[3];
    int ok = 0;

    /* a zero of width 4e-5 at z = 5e-4 lies at the midpoint of the first step of 1e-3: the step is halved until the
     * whole of it, midpoint included, is on the near side: 2.5e-4 */
    ridge m = {1.0, 4e4, 5e-4, 2e-5};
    aim_density_source src = source_of(ridge_eval, &m);
    CHECK(aim_cps_eig_step(&src, x, 1.0, v, 8e4, 1e-3, 1e-10, lo, hi, scratch, y, &ry, gy, &ok) == AIM_OK && ok == 1,
          "a step beside a zero is found");
    CHECK(y[2] > 0.0 && y[2] < m.zn && y[2] == 2.5e-4, "the step ends on the near side of the zero at %.17g (zero at %g)",
          y[2], m.zn);
    CHECK(ry > 1.0 && gy[2] > 0.0, "and its density rises: %.17g, gradient %.3g", ry, gy[2]);

    /* the same ridge with its zero far away: the first step is taken whole */
    ridge distant = {1.0, 4e4, 0.5, 2e-5}; /* not "far": windows.h defines that name as a macro */
    src = source_of(ridge_eval, &distant);
    CHECK(aim_cps_eig_step(&src, x, 1.0, v, 8e4, 1e-3, 1e-10, lo, hi, scratch, y, &ry, gy, &ok) == AIM_OK && ok == 1 &&
              y[2] == 1e-3,
          "a step with no zero ahead is not shortened: %.17g", y[2]);

    /* a zero at the end point of the first two tries: the third is taken */
    ridge end = {1.0, 4e4, 1e-3, 2e-5};
    src = source_of(ridge_eval, &end);
    CHECK(aim_cps_eig_step(&src, x, 1.0, v, 8e4, 1e-3, 1e-10, lo, hi, scratch, y, &ry, gy, &ok) == AIM_OK && ok == 1 &&
              y[2] > 0.0 && y[2] < end.zn,
          "a step whose end point is a zero is shortened: %.17g", y[2]);

    /* no ascending direction: nothing is taken */
    CHECK(aim_cps_eig_step(&src, x, 1.0, v, -1.0, 1e-3, 1e-10, lo, hi, scratch, y, &ry, gy, &ok) == AIM_OK && ok == 0,
          "a negative eigenvalue gives no step");
    return 0;
}

/* A step along an ascending eigenvector whose rise is below rounding, at a density scale of 1 and of 1e-300, where the
 * gradient (2 rho0 k z along z, about 1e-23 of the density) is in the subnormal range at the second scale. The step is
 * accepted only if its direction is confirmed, and it is, by the cosine of the gradient and the unit eigenvector. */
static int check_eigenvector_step_rounding(void)
{
    static const double scale[2] = {1.0, 1e-300};
    const double lo[3] = {-1.0, -1.0, -1.0}, hi[3] = {1.0, 1.0, 1.0}, x[3] = {0.0, 0.0, 0.0}, v[3] = {0.0, 0.6, 0.8};
    for (int s = 0; s < 2; ++s) {
        const double C = scale[s];
        double scratch[2] = {0.0, 0.0}, y[3], ry = 0.0, gy[3];
        int ok = 0;
        ridge flat = {C, 1e-20, 10.0, 2e-5}; /* the zero is far away; the rise over a step is 1e-26 of the density */
        aim_density_source src = source_of(ridge_eval, &flat);
        CHECK(aim_cps_eig_step(&src, x, C, v, 1e-10 * C, 1e-3, 1e-10 * C, lo, hi, scratch, y, &ry, gy, &ok) == AIM_OK &&
                  ok == 1,
              "scale %g: a step with a rounding-level rise and a confirmed direction is accepted", C);
        CHECK(y[1] == 6e-4 && y[2] == 8e-4 && ry == C && gy[2] > 0.0,
              "scale %g: the first step is taken whole: y = (%g, %g), rho %.17g, gradient %.3g", C, y[1], y[2], ry, gy[2]);
    }
    return 0;
}

static int check_capture_ball(void)
{
    const double lo[3] = {-1.0, -1.0, -1.0}, hi[3] = {1.0, 1.0, 1.0}, x[3] = {0.0, 0.0, 0.0};
    double scratch[2] = {0.0, 0.0}, r;

    /* a zero on the sample radius 0.5 r of the first try, 0.005: the floor test cuts the ball to 0.0025 */
    shell notch = {1.0, 0.05, 0.005, 2e-5};
    aim_density_source src = source_of(shell_eval, &notch);
    r = 0.01;
    CHECK(aim_cps_fit_ball(&src, x, 1e-10, lo, hi, &r, scratch) == AIM_OK, "ball with a zero on a sample radius");
    CHECK(r == 0.0025 && r < notch.rn, "the ball stops short of the zero at %g: radius %.17g", notch.rn, r);

    /* the same density with its zero far away: the ball is kept */
    shell none = {1.0, 0.05, 0.5, 2e-5};
    src = source_of(shell_eval, &none);
    r = 0.01;
    CHECK(aim_cps_fit_ball(&src, x, 1e-10, lo, hi, &r, scratch) == AIM_OK && r == 0.01,
          "a ball with no zero inside is not cut: %.17g", r);

    /* a zero between the sample radii 0.005 and 0.01, at 0.006: both samples are above the floor, the gradient on the
     * outer sphere points outward, and only that test cuts the ball: to 0.005 */
    shell valley = {1.0, 0.0, 0.006, 0.0};
    src = source_of(valley_eval, &valley);
    r = 0.01;
    CHECK(aim_cps_fit_ball(&src, x, 1e-10, lo, hi, &r, scratch) == AIM_OK, "ball around a valley");
    CHECK(r == 0.005 && r < valley.rn, "the ball does not reach beyond the zero at %g: radius %.17g", valley.rn, r);

    /* a maximum below the floor has no ball; nor has one outside the box */
    shell low = {1e-12, 0.05, 0.5, 2e-5};
    src = source_of(shell_eval, &low);
    r = 0.01;
    CHECK(aim_cps_fit_ball(&src, x, 1e-10, lo, hi, &r, scratch) == AIM_OK && r == 0.0, "a maximum below the floor: %g", r);
    src = source_of(shell_eval, &none);
    const double lo2[3] = {1.0, 1.0, 1.0}, hi2[3] = {2.0, 2.0, 2.0};
    r = 0.01;
    CHECK(aim_cps_fit_ball(&src, x, 1e-10, lo2, hi2, &r, scratch) == AIM_OK && r == 0.0, "a maximum outside the box: %g", r);
    return 0;
}

/* rho = C exp(-k x . A x / 2), A = [[2, -3, 0], [-3, 5, 0], [0, 0, 1]] (positive definite), k = 7e-22: a maximum at the
 * origin on a density that falls by 1e-21 over the ball. The floor C / 2 is met everywhere in it. At C = 1e-300 the
 * gradient on the sphere is a few multiples of the smallest subnormal, with the inward direction in its signs; the raw
 * dot product of such a gradient with the sample direction can round to zero. */
typedef struct { double C, k; } gauss3;

static int32_t gauss3_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                           double H[9])
{
    (void)scratch;
    const gauss3 *m = (const gauss3 *)user;
    static const double A[9] = {2.0, -3.0, 0.0, -3.0, 5.0, 0.0, 0.0, 0.0, 1.0};
    const double Ax[3] = {2.0 * x[0] - 3.0 * x[1], -3.0 * x[0] + 5.0 * x[1], x[2]};
    const double r = m->C * exp(-0.5 * m->k * (x[0] * Ax[0] + x[1] * Ax[1] + x[2] * Ax[2]));
    *rho = r;
    if (order >= 2) {
        for (int i = 0; i < 3; ++i) {
            g[i] = -r * (m->k * Ax[i]);
            for (int j = 0; j < 3; ++j) H[3 * i + j] = r * (m->k * m->k * Ax[i] * Ax[j] - m->k * A[3 * i + j]);
        }
    }
    return AIM_OK;
}

static int check_capture_ball_subnormal_gradient(void)
{
    static const double scale[2] = {1.0, 1e-300};
    const double lo[3] = {-2.0, -2.0, -2.0}, hi[3] = {2.0, 2.0, 2.0}, x[3] = {0.0, 0.0, 0.0};
    for (int s = 0; s < 2; ++s) {
        gauss3 m = {scale[s], 7e-22};
        aim_density_source src = source_of(gauss3_eval, &m);
        double scratch[2] = {0.0, 0.0}, r = 0.01;
        CHECK(aim_cps_fit_ball(&src, x, 0.5 * m.C, lo, hi, &r, scratch) == AIM_OK && r == 0.01,
              "scale %g: the ball of a maximum with no zero near it keeps its radius 0.01: %.17g", m.C, r);
    }
    return 0;
}

static int check_rounding_level(void)
{
    /* a step that does not rise: accepted at rounding level only when the direction is confirmed and the first-order
     * rise is itself at rounding level; the same at a density scale near the bottom of the double range */
    static const double scale[3] = {1.0, 1e-150, 1e-300};
    for (int s = 0; s < 3; ++s) {
        const double r0 = scale[s], eps = DBL_EPSILON * r0;
        CHECK(aim_cps_step_up(r0, r0 * (1.0 + 1e-3), 0.0, 0) == 1, "a rise is accepted at scale %g", r0);
        CHECK(aim_cps_step_up(r0, r0, 0.01 * eps, 1) == 1, "no fall, rounding-level rise, direction confirmed: accepted at scale %g", r0);
        CHECK(aim_cps_step_up(r0, r0, 0.01 * eps, 0) == 0, "direction not confirmed: refused at scale %g", r0);
        CHECK(aim_cps_step_up(r0, r0 * (1.0 - 1e-12), 0.01 * eps, 1) == 0, "a fall beyond rounding: refused at scale %g", r0);
        CHECK(aim_cps_step_up(r0, r0, 1e-3 * r0, 1) == 0, "a first-order rise that is not rounding: refused at scale %g", r0);
    }
    return 0;
}

static int check_cosine(void)
{
    /* the raw product of two gradients of 1e-170 is 1e-340, below the smallest subnormal: zero, and its sign is gone */
    volatile double raw_a = 1e-170, raw_b = 2e-170;
    CHECK(raw_a * raw_b == 0.0, "the product of 1e-170 and 2e-170 underflows to zero here, which is the hazard");
    const double a[3] = {1e-170, 0.0, 0.0}, b[3] = {2e-170, 0.0, 0.0}, c[3] = {-3e-170, 0.0, 0.0}, d[3] = {0.0, 5e-170, 0.0};
    CHECK(fabs(aim_cps_cosine(a, b) - 1.0) < 1e-15, "parallel at 1e-170: %.17g", aim_cps_cosine(a, b));
    CHECK(fabs(aim_cps_cosine(a, c) + 1.0) < 1e-15, "opposite at 1e-170: %.17g", aim_cps_cosine(a, c));
    CHECK(fabs(aim_cps_cosine(a, d)) < 1e-15, "orthogonal at 1e-170: %.17g", aim_cps_cosine(a, d));
    const double e[3] = {1e-300, 1e-300, 0.0}, f[3] = {1e-300, -1e-300, 0.0}, g[3] = {2e-300, 2e-300, 0.0};
    CHECK(fabs(aim_cps_cosine(e, f)) < 1e-15 && fabs(aim_cps_cosine(e, g) - 1.0) < 1e-15, "at 1e-300: %.17g, %.17g",
          aim_cps_cosine(e, f), aim_cps_cosine(e, g));
    const double s1[3] = {4.9e-324, 0.0, 0.0}, s2[3] = {9.8e-324, 0.0, 0.0};
    CHECK(fabs(aim_cps_cosine(s1, s2) - 1.0) < 1e-15, "at the smallest subnormal: %.17g", aim_cps_cosine(s1, s2));
    const double zero[3] = {0.0, 0.0, 0.0};
    CHECK(aim_cps_cosine(zero, a) == 0.0 && aim_cps_cosine(a, zero) == 0.0, "a zero vector gives 0");
    const double big[3] = {1e200, 0.0, 0.0}, big2[3] = {-3e200, 4e200, 0.0};
    CHECK(fabs(aim_cps_cosine(big, big2) + 0.6) < 1e-15, "and at 1e200: %.17g", aim_cps_cosine(big, big2));
    return 0;
}

typedef struct { int calls; } call_counter;

static int32_t counted_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                            double H[9])
{
    (void)scratch;
    ++((call_counter *)user)->calls;
    const double r = exp(-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]));
    *rho = r;
    if (order >= 1 && g) {
        for (int i = 0; i < 3; ++i) g[i] = -2.0 * x[i] * r;
    }
    if (order >= 2 && H) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) H[3 * i + j] = r * (4.0 * x[i] * x[j] - (i == j ? 2.0 : 0.0));
        }
    }
    return AIM_OK;
}

/* The certificate of a source gives the callback n_scratch doubles and four more. A count that the caller declares and whose
 * byte size is not representable cannot be allocated: aim_sym_detect_source (and aim_sym_get_source, which asks it in the
 * automatic mode) answers AIM_ERR_NOMEM with an empty group, and the source is not called. The counts are the first that
 * wraps (the four doubles that follow the declared ones make 2^61, whose byte size is 2^64), the one that the region
 * report's own test declares (SIZE_MAX / 8 + 1) and the largest aim_int. Before the refusal the count went to calloc: the
 * C library answers NULL there, which is why the result was the same, and AddressSanitizer stops the process at that call
 * ("calloc parameters overflow: count * size (2305843009213693956 * 8)") whatever the library would do with the answer.
 * The largest count that does not wrap is not tried: its allocation fails by size, in every build, and a sanitizer
 * reports a request of that size too. */
static int check_certificate_scratch(void)
{
    const double centers[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    const aim_int largest = (aim_int)(SIZE_MAX / sizeof(double));
    const aim_int declared[3] = {largest - 3, largest + 1, INT64_MAX};
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "context");
    for (int k = 0; k < 3; ++k) {
        call_counter c = {0};
        aim_density_source src = {counted_eval, &c, declared[k], 2, 0, 0, 0, centers, NULL, NULL, NULL};
        aim_sym_group g;
        int32_t rc = aim_sym_detect_source(ctx, &src, &g);
        CHECK(rc == AIM_ERR_NOMEM && g.n_ops == 0 && c.calls == 0,
              "certificate of a source that declares %lld doubles of scratch: status %d, %d operations, %d calls of the source",
              (long long)declared[k], (int)rc, (int)g.n_ops, c.calls);
        rc = aim_sym_get_source(ctx, &src, &g);
        CHECK(rc == AIM_ERR_NOMEM && g.n_ops == 0 && c.calls == 0,
              "the group of a source that declares %lld doubles of scratch: status %d, %d operations, %d calls of the source",
              (long long)declared[k], (int)rc, (int)g.n_ops, c.calls);
    }
    /* a source that declares no scratch is certified as before: the status is OK and the source is asked at its centres */
    {
        call_counter c = {0};
        aim_density_source src = {counted_eval, &c, 0, 2, 0, 0, 0, centers, NULL, NULL, NULL};
        aim_sym_group g;
        CHECK(aim_sym_detect_source(ctx, &src, &g) == AIM_OK && g.n_ops >= 1 && c.calls > 0,
              "certificate of a source with no scratch: %d operations, %d calls of the source", (int)g.n_ops, c.calls);
        aim_sym_group_free(&g);
    }
    aim_ctx_destroy(ctx);
    return 0;
}

int main(void)
{
    if (check_eigenvector_step() || check_eigenvector_step_rounding() || check_capture_ball() ||
        check_capture_ball_subnormal_gradient() || check_rounding_level() || check_cosine() ||
        check_certificate_scratch()) {
        return 1;
    }
    printf("region-report guards: eigenvector step, capture ball, rounding level, cosine and the scratch of a certificate\n");
    return 0;
}
