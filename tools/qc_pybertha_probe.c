/* Compare matched native BERTHA and AIM spinor density probes.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"

#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

int32_t pybertha_aim_eval_4c_density(const char *path, int32_t state, const char *kind,
    const double xyz[3], int32_t order, double *rho, double grad[3], double hess[9]);
int32_t pybertha_aim_eval_4c_current(const char *path, int32_t state, const char *kind,
    const double xyz[3], double current[3]);

static const char *const reference_keys[] = {
    "energy_hartree", "ndim", "nshift", "nocc", "input_sha256", "fitting_sha256", "wrapper_sha256"
};

typedef struct native_reference {
    char values[sizeof(reference_keys) / sizeof(reference_keys[0])][65];
} native_reference;

static int read_line(FILE *in, char *line, int size)
{
    if (!fgets(line, size, in)) return 0;
    char *end = strchr(line, '\n');
    if (!end) return -1;
    if (end > line && end[-1] == '\r') --end;
    *end = '\0';
    return 1;
}

static int expect_line(FILE *in, const char *expected)
{
    char line[128];
    return read_line(in, line, sizeof(line)) == 1 && strcmp(line, expected) == 0;
}

static int expect_fitted_density(FILE *in)
{
    char observable[128];
    if (read_line(in, observable, sizeof(observable)) != 1) return 0;
    if (strcmp(observable, "# observable=fitted_electron_density_J0") == 0) {
        return expect_line(in, "# native_evaluator=bertha.get_density_on_grid/fit_dens");
    }
    /* The original version-one metadata named the same fitted evaluator. */
    return strcmp(observable, "# observable=electron_density_J0") == 0 &&
           expect_line(in, "# native_evaluator=bertha.get_density_on_grid");
}

static int read_reference_header(FILE *in, native_reference *reference, int orbital)
{
    const char *marker = orbital ? "# AIM_NATIVE_ORBITAL_DENSITY_PROBE_RESULTS,1"
                                 : "# AIM_NATIVE_DENSITY_PROBE_RESULTS,1";
    if (!expect_line(in, marker) || !expect_line(in, "# producer=PyBERTHA") ||
        !expect_line(in, "# state=static_DKS_SCF")) return 0;
    if (orbital) {
        if (!expect_line(in, "# observable=electron_density_J0") ||
            !expect_line(in, "# native_evaluator=libberthaserial.density_")) return 0;
    } else if (!expect_fitted_density(in)) return 0;
    if (!expect_line(in, "# coordinate_units=bohr") ||
        !expect_line(in, "# density_units=electron_per_bohr^3")) return 0;

    char line[256];
    for (;;) {
        if (read_line(in, line, sizeof(line)) != 1) return 0;
        if (strncmp(line, "# ", 2) != 0) break;
        for (size_t i = 0; i < sizeof(reference_keys) / sizeof(reference_keys[0]); ++i) {
            const size_t n = strlen(reference_keys[i]);
            if (strncmp(line + 2, reference_keys[i], n) != 0 || line[2 + n] != '=') continue;
            const char *value = line + 3 + n;
            const size_t len = strlen(value);
            if (reference->values[i][0] || len == 0 || len >= sizeof(reference->values[i])) return 0;
            if (i >= 4u && (len != 64u || strspn(value, "0123456789abcdef") != 64u)) return 0;
            memcpy(reference->values[i], value, len + 1u);
        }
    }
    const char *columns = orbital ? "point_id,x_bohr,y_bohr,z_bohr,rho_orbital_au"
                                   : "point_id,x_bohr,y_bohr,z_bohr,rho_native_au";
    return strcmp(line, columns) == 0;
}

static int same_reference(const native_reference *fitted, const native_reference *orbital)
{
    for (size_t i = 0; i < sizeof(reference_keys) / sizeof(reference_keys[0]); ++i) {
        if (!fitted->values[i][0] || strcmp(fitted->values[i], orbital->values[i]) != 0) {
            fprintf(stderr, "BERTHA fitted and orbital references differ in %s\n", reference_keys[i]);
            return 0;
        }
    }
    return 1;
}

static int read_reference_point(FILE *in, const char *id, const double xyz[3], double *rho)
{
    char line[256], native_id[48];
    double q[3];
    int end = 0;
    if (read_line(in, line, sizeof(line)) != 1 ||
        sscanf(line, "%47[^,],%lf,%lf,%lf,%lf%n", native_id, &q[0], &q[1], &q[2], rho, &end) != 5 ||
        line[end] || strcmp(id, native_id) != 0 || !isfinite(*rho) || *rho < 0.0) return 0;
    return q[0] == xyz[0] && q[1] == xyz[1] && q[2] == xyz[2];
}

static int compare_point(const char *const paths[2], const char *id, const double xyz[3],
                         double fitted_rho, const double *orbital_rho)
{
    double rho[2], current[2][3];
    for (int i = 0; i < 2; ++i) {
        int32_t density_rc = pybertha_aim_eval_4c_density(paths[i], 1, "SCF", xyz, 0, &rho[i], NULL, NULL);
        int32_t current_rc = pybertha_aim_eval_4c_current(paths[i], 1, "SCF", xyz, current[i]);
        if (density_rc != 0 || current_rc != 0 || !isfinite(rho[i]) || rho[i] < 0.0) {
            fprintf(stderr, "%s: %s density status=%" PRId32 ", current status=%" PRId32 "\n",
                    id, paths[i], density_rc, current_rc);
            return 0;
        }
    }
    printf("%s at (%.15g, %.15g, %.15g) bohr: BERTHA fitted rho %.15g, WFX %.15g, AIM-H5 %.15g\n",
           id, xyz[0], xyz[1], xyz[2], fitted_rho, rho[0], rho[1]);
    printf("  WFX current (%.15g, %.15g, %.15g), AIM-H5 (%.15g, %.15g, %.15g)\n",
           current[0][0], current[0][1], current[0][2], current[1][0], current[1][1], current[1][2]);
    int ok = fabs(rho[0] - rho[1]) <= 1e-10;
    if (orbital_rho) {
        printf("  BERTHA orbital rho %.15g, WFX residual %+.6g, AIM-H5 residual %+.6g\n",
               *orbital_rho, rho[0] - *orbital_rho, rho[1] - *orbital_rho);
        if (fabs(rho[0] - *orbital_rho) > 1e-7 || fabs(rho[1] - *orbital_rho) > 1e-7) ok = 0;
    }
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(current[0][k]) || !isfinite(current[1][k]) ||
            fabs(current[0][k] - current[1][k]) > 1e-10 || fabs(current[0][k]) > 1e-8) ok = 0;
    }
    return ok;
}

static int compare_probes(FILE *requests, FILE *fitted, FILE *orbital, const char *const paths[2])
{
    native_reference fitted_meta = {0}, orbital_meta = {0};
    if (!expect_line(requests, "# AIM_NATIVE_DENSITY_PROBES,1") ||
        !expect_line(requests, "point_id,x_bohr,y_bohr,z_bohr") ||
        !read_reference_header(fitted, &fitted_meta, 0) ||
        (orbital && (!read_reference_header(orbital, &orbital_meta, 1) ||
                     !same_reference(&fitted_meta, &orbital_meta)))) return 0;

    char line[256];
    int status, ok = 1;
    size_t checked = 0;
    while ((status = read_line(requests, line, sizeof(line))) == 1) {
        char id[48];
        double xyz[3], fitted_rho, orbital_rho;
        int end = 0;
        if (sscanf(line, "%47[^,],%lf,%lf,%lf%n", id, &xyz[0], &xyz[1], &xyz[2], &end) != 4 ||
            line[end] || !isfinite(xyz[0]) || !isfinite(xyz[1]) || !isfinite(xyz[2]) ||
            !read_reference_point(fitted, id, xyz, &fitted_rho) ||
            (orbital && !read_reference_point(orbital, id, xyz, &orbital_rho))) return 0;
        ++checked;
        if (!compare_point(paths, id, xyz, fitted_rho, orbital ? &orbital_rho : NULL)) ok = 0;
    }
    return ok && checked > 0 && status == 0 && !ferror(requests) &&
           read_line(fitted, line, sizeof(line)) == 0 && !ferror(fitted) &&
           (!orbital || (read_line(orbital, line, sizeof(line)) == 0 && !ferror(orbital)));
}

int main(int argc, char **argv)
{
    if (argc != 5 && argc != 6) {
        fprintf(stderr, "Usage: %s export.wfx export.aimh5 requests.csv fitted.csv [orbital.csv]\n", argv[0]);
        return 2;
    }
    const int32_t tier = aim_linalg_tier();
    const int32_t int_bits = aim_linalg_int_bits();
    const int32_t legacy = aim_has_legacy_literature();
    printf("AIM BLAS tier %d, integer width %d, legacy literature %d\n", (int)tier, (int)int_bits, (int)legacy);
    if (tier != AIM_LINALG_SYSTEM || int_bits != 32 || legacy != 0) {
        fprintf(stderr, "The PyBERTHA bridge requires LP64 BLAS/LAPACK and a core AIM build\n");
        return 1;
    }
    const char *paths[2] = {argv[1], argv[2]};
    FILE *requests = fopen(argv[3], "r");
    FILE *fitted = fopen(argv[4], "r");
    FILE *orbital = argc == 6 ? fopen(argv[5], "r") : NULL;
    const int ok = requests && fitted && (argc == 5 || orbital) && compare_probes(requests, fitted, orbital, paths);
    if (requests) fclose(requests);
    if (fitted) fclose(fitted);
    if (orbital) fclose(orbital);
    if (!ok) fprintf(stderr, "BERTHA density archive or AIM export consistency check failed\n");
    return ok ? 0 : 1;
}
