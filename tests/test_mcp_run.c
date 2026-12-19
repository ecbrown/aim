/*
 * test_mcp_run.c — Local MCP run/reservation helper contract checks.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_cli_mcp_host.h"
#include "aim.h"
#include "aim_test_skip.h"

#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

static int path_exists(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    (void)fclose(fp);
    return 1;
}

static int read_text(const char *path, char *out, size_t capacity)
{
    if (!path || !out || capacity < 2u) return 0;
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    size_t n = fread(out, 1u, capacity - 1u, fp);
    int read_error = ferror(fp);
    int close_error = fclose(fp) != 0;
    int ok = !read_error && !close_error && n < capacity - 1u;
    if (!ok) return 0;
    out[n] = '\0';
    return 1;
}

static int write_state_fixture(const char *path)
{
    const double coefficient = pow(1.0 / 3.14159265358979323846, 0.75);
    char text[10000];
    int n = snprintf(text, sizeof(text),
        "<Title>\n Synthetic MCP He run regression\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n<Number of Primitives>\n 1\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
        "<Net Charge>\n 0.0\n</Net Charge>\n<Number of Electrons>\n 2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n 2.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1\n</Primitive Centers>\n<Primitive Types>\n 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n 0.5\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 2.0\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<AIM Extended WFX Version>\n AIM-WFX-3.0 MCP test\n</AIM Extended WFX Version>\n"
        "<Extended MO Count>\n 1\n</Extended MO Count>\n"
        "<Extended MO Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17e\n"
        "</Extended MO Primitive Coefficients>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n<AIM State ID>\n 42\n</AIM State ID>\n"
        "<AIM Has Native Root>\n 1\n</AIM Has Native Root>\n<AIM Native Root>\n 0\n</AIM Native Root>\n"
        "<AIM Native Root Index Base>\n 0\n</AIM Native Root Index Base>\n"
        "<AIM Native Root Resolved>\n 1\n</AIM Native Root Resolved>\n<AIM State Symmetry>\n A1\n</AIM State Symmetry>\n"
        "<AIM State Spin Sector>\n closed_shell\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n 1\n</AIM Has State Multiplicity>\n<AIM State Multiplicity>\n 1\n</AIM State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n 1\n</AIM Has State Spin Projection>\n<AIM State Spin Projection>\n 0.0\n</AIM State Spin Projection>\n"
        "<AIM Has State Energy>\n 1\n</AIM Has State Energy>\n<AIM State Energy Hartree>\n -1.0\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n 0\n</AIM Has Ensemble ID>\n<AIM Has Ensemble Member>\n 0\n</AIM Has Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n 0\n</AIM Has Ensemble Weight>\n"
        "<AIM State Producer>\n synthetic_test_fixture\n</AIM State Producer>\n"
        "<AIM State Method>\n RHF\n</AIM State Method>\n<AIM State Label>\n He test state\n</AIM State Label>\n"
        "<AIM State Solved>\n 1\n</AIM State Solved>\n<AIM State Converged>\n 1\n</AIM State Converged>\n"
        "<AIM State Selected>\n 1\n</AIM State Selected>\n<AIM RDM Block Link>\n"
        "<AIM RDM Record ID>\n -1\n</AIM RDM Record ID>\n<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n"
        "<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n<AIM Density Kind>\n PRIMARY_ORBITALS\n</AIM Density Kind>\n"
        "<AIM RDM Storage>\n PRIMARY_ORBITALS\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "</AIM State Identity Record>\n</AIM RDM State Catalog>\n<End of WFX File>\n",
        coefficient, coefficient);
    if (n < 0 || (size_t)n >= sizeof(text)) return 0;
    FILE *fp = fopen(path, "wbx");
    if (!fp) return 0;
    size_t length = (size_t)n;
    int write_error = fwrite(text, 1u, length, fp) != length;
    int close_error = fclose(fp) != 0;
    int ok = !write_error && !close_error;
    if (!ok) (void)remove(path);
    return ok;
}

int main(void)
{
    struct timespec now;
    if (!aim_cli_mcp_utc(&now)) return 1;
    char out_path[4096], receipt_path[4096], out_marker[4120], receipt_marker[4120];
    char fixture_path[4096];
    int n = snprintf(fixture_path, sizeof(fixture_path), "%s/mcp-run-test-%" PRIdMAX "-%09ld.wfx",
                     AIM_BINARY_DIR, (intmax_t)now.tv_sec, now.tv_nsec);
    if (n < 0 || (size_t)n >= sizeof(fixture_path)) return 2;
    n = snprintf(out_path, sizeof(out_path), "%s/mcp-run-test-%" PRIdMAX "-%09ld.aimh5",
                     AIM_BINARY_DIR, (intmax_t)now.tv_sec, now.tv_nsec);
    if (n < 0 || (size_t)n >= sizeof(out_path)) return 2;
    n = snprintf(receipt_path, sizeof(receipt_path), "%s/mcp-run-test-%" PRIdMAX "-%09ld.receipt.json",
                 AIM_BINARY_DIR, (intmax_t)now.tv_sec, now.tv_nsec);
    if (n < 0 || (size_t)n >= sizeof(receipt_path)) return 2;
    n = snprintf(out_marker, sizeof(out_marker), "%s.mcp-reserve", out_path);
    if (n < 0 || (size_t)n >= sizeof(out_marker)) return 2;
    n = snprintf(receipt_marker, sizeof(receipt_marker), "%s.mcp-reserve", receipt_path);
    if (n < 0 || (size_t)n >= sizeof(receipt_marker)) return 2;

    char args[9000];
    n = snprintf(args, sizeof(args), "{\"out_aimh5\":\"%s\",\"receipt_json\":\"%s\"}",
                 out_path, receipt_path);
    if (n < 0 || (size_t)n >= sizeof(args)) return 2;
    char result[32768];
    int is_error = -1;
    if (!aim_cli_mcp_host_tool("aim_reserve", args, result, sizeof(result), &is_error) ||
        is_error != 0 || !strstr(result, "\"ok\":true") || !strstr(result, "\"reservation_id\":")) {
        fprintf(stderr, "MCP reserve result was invalid: %s\n", result);
        return 3;
    }
    if (!path_exists(out_marker) || !path_exists(receipt_marker)) {
        fprintf(stderr, "MCP reserve did not create both sidecars\n");
        return 4;
    }
    if (!aim_cli_mcp_host_tool("aim_reserve", args, result, sizeof(result), &is_error) ||
        is_error != 1 || !strstr(result, "\"ok\":false")) {
        fprintf(stderr, "MCP reserve did not reject an existing reservation\n");
        return 5;
    }
    (void)remove(out_marker);
    (void)remove(receipt_marker);

    char invalid_run[9000];
    n = snprintf(invalid_run, sizeof(invalid_run),
                 "{\"input_path\":\"%s/missing-state.wfx\",\"out_aimh5\":\"%s\","
                 "\"receipt_json\":\"%s\"}", AIM_BINARY_DIR, out_path, receipt_path);
    if (n < 0 || (size_t)n >= sizeof(invalid_run)) return 2;
    if (!aim_cli_mcp_host_tool("aim_run", invalid_run, result, sizeof(result), &is_error) ||
        is_error != 1 || !strstr(result, "\"failure_stage\":\"request\"")) {
        fprintf(stderr, "MCP run accepted a request without an exact state selector\n");
        return 6;
    }
    if (aim_cli_mcp_host_tool("unrecognized", "{}", result, sizeof(result), &is_error) != 0) {
        fprintf(stderr, "MCP host helper claimed an unknown tool\n");
        return 7;
    }
    if (!aim_has_hdf5()) {
        aim_test_skip("test_mcp_run: the HDF5 runtime case needs HDF5 (libaim built without it)");
        puts("MCP local run/reservation helper contract passed (HDF5 runtime case skipped)");
        return aim_test_status(0);
    }

    if (!write_state_fixture(fixture_path)) {
        fprintf(stderr, "Could not write synthetic exact-state WFX fixture\n");
        return 8;
    }
    char run_args[16000];
    n = snprintf(run_args, sizeof(run_args),
        "{\"input_path\":\"%s\",\"state_id\":42,\"density_kind\":\"PRIMARY_ORBITALS\","
        "\"out_aimh5\":\"%s\",\"receipt_json\":\"%s\",\"native_operator\":\"nonrelativistic_coulomb\","
        "\"bie\":\"auto\",\"integrals\":\"none\",\"threads\":1,"
        "\"tol_molecular_hartree\":1e-10,\"tol_regional_hartree\":1e-6,\"tol_end_to_end_hartree\":1e-6}",
        fixture_path, out_path, receipt_path);
    if (n < 0 || (size_t)n >= sizeof(run_args)) return 2;
    if (!aim_cli_mcp_host_tool("aim_run", run_args, result, sizeof(result), &is_error) ||
        is_error != 0 || !strstr(result, "\"ok\":true") || !strstr(result, "\"receipt_sha256\":")) {
        fprintf(stderr, "MCP exact-state run failed: %s\n", result);
        (void)remove(fixture_path); (void)remove(out_path); (void)remove(receipt_path);
        (void)remove(out_marker); (void)remove(receipt_marker);
        return 9;
    }
    char receipt[32768];
    if (!read_text(receipt_path, receipt, sizeof(receipt)) ||
        !strstr(receipt, "\"schema\":\"aim.mcp.run-receipt.v1\"") ||
        !strstr(receipt, "\"state_id\":42") ||
        !strstr(receipt, "\"aim_molecular_minus_native\"") ||
        !strstr(receipt, "\"aim_regional_minus_molecular\"") ||
        !strstr(receipt, "\"aim_regional_minus_native\"") ||
        !strstr(receipt, "\"artifact_sha256\":") ||
        !strstr(receipt, "\"aimh5_sha256\":" ) ||
        strstr(receipt, "\"scientific_status\":\"passed\"")) {
        fprintf(stderr, "MCP run receipt missed closure evidence or passed an intentionally mismatched fixture\n");
        (void)remove(fixture_path); (void)remove(out_path); (void)remove(receipt_path);
        return 10;
    }
    (void)remove(fixture_path); (void)remove(out_path); (void)remove(receipt_path);
    puts("MCP local run/reservation helper contract passed");
    return 0;
}
