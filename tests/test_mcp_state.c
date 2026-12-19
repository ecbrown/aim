/*
 * test_mcp_state.c — MCP archived-state discovery and exact-selection regression.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#  define popen _popen
#  define pclose _pclose
#endif

#ifndef AIM_BINARY_DIR
#  define AIM_BINARY_DIR "."
#endif
#ifndef AIM_CLI_BIN_PATH
#  define AIM_CLI_BIN_PATH "aim"
#endif

static int expect(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    size_t length = strlen(text);
    int wrote = fwrite(text, 1u, length, fp) == length;
    int closed = fclose(fp) == 0;
    int ok = wrote && closed;
    if (!ok) (void)remove(path);
    return ok;
}

static int make_fixture(const char *path, int duplicate_root)
{
    const double coefficient = pow(1.0 / 3.14159265358979323846, 0.75);
    char text[12000];
    int n = snprintf(text, sizeof(text),
        "<Title>\n MCP state test\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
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
        "<AIM RDM State Catalog>\n"
        "<AIM State Identity Record>\n<AIM State ID>\n 42\n</AIM State ID>\n"
        "<AIM Has Native Root>\n 1\n</AIM Has Native Root>\n<AIM Native Root>\n 0\n</AIM Native Root>\n"
        "<AIM Native Root Index Base>\n 0\n</AIM Native Root Index Base>\n<AIM Native Root Resolved>\n 1\n</AIM Native Root Resolved>\n"
        "<AIM State Symmetry>\n A1\n</AIM State Symmetry>\n<AIM State Spin Sector>\n doublet\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n 1\n</AIM Has State Multiplicity>\n<AIM State Multiplicity>\n 2\n</AIM State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n 1\n</AIM Has State Spin Projection>\n<AIM State Spin Projection>\n 0.5\n</AIM State Spin Projection>\n"
        "<AIM Has State Energy>\n 1\n</AIM Has State Energy>\n<AIM State Energy Hartree>\n -1.0\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n 1\n</AIM Has Ensemble ID>\n<AIM Ensemble ID>\n 7\n</AIM Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n 1\n</AIM Has Ensemble Member>\n<AIM Ensemble Member>\n 1\n</AIM Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n 1\n</AIM Has Ensemble Weight>\n<AIM Ensemble Weight>\n 1.0\n</AIM Ensemble Weight>\n"
        "<AIM State Solved>\n 1\n</AIM State Solved>\n<AIM State Converged>\n 1\n</AIM State Converged>\n"
        "<AIM State Selected>\n 1\n</AIM State Selected>\n<AIM RDM Block Link>\n"
        "<AIM RDM Record ID>\n -1\n</AIM RDM Record ID>\n<AIM RDM Rank>\n 1\n</AIM RDM Rank>\n"
        "<AIM WFX State Ordinal>\n 1\n</AIM WFX State Ordinal>\n<AIM Density Kind>\n PRIMARY_ORBITALS\n</AIM Density Kind>\n"
        "<AIM RDM Storage>\n PRIMARY_ORBITALS\n</AIM RDM Storage>\n</AIM RDM Block Link>\n</AIM State Identity Record>\n"
        "<AIM State Identity Record>\n<AIM State ID>\n 84\n</AIM State ID>\n"
        "<AIM Has Native Root>\n 1\n</AIM Has Native Root>\n<AIM Native Root>\n 1\n</AIM Native Root>\n"
        "<AIM Native Root Index Base>\n 0\n</AIM Native Root Index Base>\n<AIM Native Root Resolved>\n 1\n</AIM Native Root Resolved>\n"
        "<AIM State Symmetry>\n B1\n</AIM State Symmetry>\n<AIM State Spin Sector>\n triplet\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n 1\n</AIM Has State Multiplicity>\n<AIM State Multiplicity>\n 3\n</AIM State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n 1\n</AIM Has State Spin Projection>\n<AIM State Spin Projection>\n 1.0\n</AIM State Spin Projection>\n"
        "<AIM Has State Energy>\n 1\n</AIM Has State Energy>\n<AIM State Energy Hartree>\n -0.9\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n 1\n</AIM Has Ensemble ID>\n<AIM Ensemble ID>\n 7\n</AIM Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n 1\n</AIM Has Ensemble Member>\n<AIM Ensemble Member>\n 1\n</AIM Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n 1\n</AIM Has Ensemble Weight>\n<AIM Ensemble Weight>\n 0.0\n</AIM Ensemble Weight>\n"
        "<AIM State Solved>\n 1\n</AIM State Solved>\n<AIM State Converged>\n 1\n</AIM State Converged>\n"
        "<AIM State Selected>\n 0\n</AIM State Selected>\n</AIM State Identity Record>\n",
        coefficient, coefficient);
    if (n < 0 || (size_t)n >= sizeof(text)) return 0;
    size_t used = (size_t)n;
    if (duplicate_root) {
        n = snprintf(text + used, sizeof(text) - used,
            "<AIM State Identity Record>\n<AIM State ID>\n 85\n</AIM State ID>\n"
            "<AIM Has Native Root>\n 1\n</AIM Has Native Root>\n<AIM Native Root>\n 0\n</AIM Native Root>\n"
            "<AIM Native Root Index Base>\n 0\n</AIM Native Root Index Base>\n<AIM Native Root Resolved>\n 1\n</AIM Native Root Resolved>\n"
            "<AIM State Symmetry>\n A1\n</AIM State Symmetry>\n<AIM Has State Multiplicity>\n 0\n</AIM Has State Multiplicity>\n"
            "<AIM Has State Spin Projection>\n 0\n</AIM Has State Spin Projection>\n<AIM Has State Energy>\n 0\n</AIM Has State Energy>\n"
            "<AIM Has Ensemble ID>\n 0\n</AIM Has Ensemble ID>\n<AIM Has Ensemble Member>\n 0\n</AIM Has Ensemble Member>\n"
            "<AIM Has Ensemble Weight>\n 0\n</AIM Has Ensemble Weight>\n<AIM State Solved>\n 1\n</AIM State Solved>\n"
            "<AIM State Converged>\n 1\n</AIM State Converged>\n<AIM State Selected>\n 0\n</AIM State Selected>\n"
            "</AIM State Identity Record>\n");
        if (n < 0 || (size_t)n >= sizeof(text) - used) return 0;
        used += (size_t)n;
    }
    n = snprintf(text + used, sizeof(text) - used,
                 "</AIM RDM State Catalog>\n<End of WFX File>\n");
    if (n < 0 || (size_t)n >= sizeof(text) - used) return 0;
    return write_text(path, text);
}

static int json_string(const char *source, char *dest, size_t cap)
{
    size_t used = 0u;
    if (cap < 3u) return 0;
    dest[used++] = '"';
    for (const unsigned char *p = (const unsigned char *)source; *p; ++p) {
        if (*p == '"' || *p == '\\') {
            if (used + 2u >= cap) return 0;
            dest[used++] = '\\';
            dest[used++] = (char)*p;
        } else if (*p < 0x20u) {
            if (used + 6u >= cap) return 0;
            int n = snprintf(dest + used, cap - used, "\\u%04x", (unsigned)*p);
            if (n != 6) return 0;
            used += 6u;
        } else {
            if (used + 1u >= cap) return 0;
            dest[used++] = (char)*p;
        }
    }
    if (used + 2u > cap) return 0;
    dest[used++] = '"';
    dest[used] = '\0';
    return 1;
}

static int shell_quote(const char *source, char *dest, size_t cap)
{
    size_t used = 0u;
    if (cap < 3u) return 0;
    dest[used++] = '\'';
    for (const char *p = source; *p; ++p) {
        if (*p == '\'') {
            static const char escaped[] = "'\\''";
            if (used + sizeof(escaped) - 1u >= cap) return 0;
            memcpy(dest + used, escaped, sizeof(escaped) - 1u);
            used += sizeof(escaped) - 1u;
        } else {
            if (used + 1u >= cap) return 0;
            dest[used++] = *p;
        }
    }
    if (used + 2u > cap) return 0;
    dest[used++] = '\'';
    dest[used] = '\0';
    return 1;
}

static int run_mcp(const char *request_lines, char *output, size_t cap, const char *aim_bin)
{
    char input[4096], command[8192], q_input[8192], q_bin[8192];
    int n = snprintf(input, sizeof(input), "%s/mcp_state_requests.jsonl", AIM_BINARY_DIR);
    if (n < 0 || (size_t)n >= sizeof(input) || !write_text(input, request_lines) ||
        !shell_quote(input, q_input, sizeof(q_input)) || !shell_quote(aim_bin, q_bin, sizeof(q_bin))) return 0;
    n = snprintf(command, sizeof(command), "%s mcp < %s", q_bin, q_input);
    if (n < 0 || (size_t)n >= sizeof(command)) return 0;
    FILE *fp = popen(command, "r");
    if (!fp) return 0;
    size_t used = 0u;
    while (used + 1u < cap) {
        size_t got = fread(output + used, 1u, cap - used - 1u, fp);
        if (got == 0u) break;
        used += got;
    }
    output[used] = '\0';
    int status = pclose(fp);
    (void)remove(input);
    return status == 0;
}

static int mcp_requests_for_path(const char *path, char *requests, size_t cap)
{
    char escaped[4096];
    if (!json_string(path, escaped, sizeof(escaped))) return 0;
    int n = snprintf(requests, cap,
        "{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"tools/list\",\"params\":{}}\n"
        "{\"jsonrpc\":\"2.0\",\"id\":2,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_list_states\",\"arguments\":{\"path\":%s}}}\n"
        "{\"jsonrpc\":\"2.0\",\"id\":3,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\",\"arguments\":{\"path\":%s,\"state_id\":42}}}\n"
        "{\"jsonrpc\":\"2.0\",\"id\":4,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\",\"arguments\":{\"path\":%s,\"native_root\":0,\"native_root_index_base\":0,\"symmetry\":\"A1\"}}}\n"
        "{\"jsonrpc\":\"2.0\",\"id\":5,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\",\"arguments\":{\"path\":%s,\"state_id\":999}}}\n"
        "{\"jsonrpc\":\"2.0\",\"id\":6,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\",\"arguments\":{\"path\":%s,\"state_id\":42,\"state_id\":84}}}\n"
        "{\"jsonrpc\":\"2.0\",\"id\":7,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\",\"arguments\":{\"path\":%s,\"wfx_ordinal\":1}}}\n",
        escaped, escaped, escaped, escaped, escaped, escaped);
    return n >= 0 && (size_t)n < cap;
}

static int check_outputs(const char *out)
{
    return expect(strstr(out, "\"aim_list_states\"") != NULL &&
                  strstr(out, "\"aim_select_state\"") != NULL &&
                  strstr(out, "\"aim_run\"") != NULL && strstr(out, "\"aim_reserve\"") != NULL,
                  "MCP tools/list advertises state and host tools") &&
           expect(strstr(out, "\"state_id\":42") != NULL && strstr(out, "\"state_id\":84") != NULL &&
                  strstr(out, "\"native_root_index_base\":0") != NULL && strstr(out, "\"symmetry\":\"A1\"") != NULL &&
                  strstr(out, "\"spin_sector\":\"doublet\"") != NULL && strstr(out, "\"multiplicity\":2") != NULL &&
                  strstr(out, "\"ensemble_weight\":0") != NULL && strstr(out, "\"wfx_ordinal\":1") != NULL,
                  "state listing preserves file-local IDs, root base, spin/symmetry, zero weight, and WFX ordinal") &&
           expect(strstr(out, "\"id\":3,\"result\"") != NULL && strstr(out, "\"mode\":\"state_id\"") != NULL &&
                  strstr(out, "\"id\":4,\"result\"") != NULL && strstr(out, "\"mode\":\"native_root\"") != NULL,
                  "state selection resolves both exact identity forms") &&
           expect(strstr(out, "\"id\":5,\"result\"") != NULL && strstr(out, "\"state_identity_not_found\"") != NULL &&
                  strstr(out, "\"id\":6,\"error\":{\"code\":-32602") != NULL &&
                  strstr(out, "\"id\":7,\"error\":{\"code\":-32602") != NULL,
                  "missing IDs, duplicate selectors, and ordinal-as-identity fail closed");
}

int main(void)
{
    char wfx[4096], ambiguous_wfx[4096], h5[4096], requests[16384], output[32768];
    const char *aim_bin = AIM_CLI_BIN_PATH;
    (void)snprintf(wfx, sizeof(wfx), "%s/mcp_state_fixture.wfx", AIM_BINARY_DIR);
    (void)snprintf(ambiguous_wfx, sizeof(ambiguous_wfx), "%s/mcp_state_ambiguous_fixture.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5, sizeof(h5), "%s/mcp_state_fixture.aimh5", AIM_BINARY_DIR);
    (void)remove(wfx); (void)remove(ambiguous_wfx); (void)remove(h5);
    if (!expect(make_fixture(wfx, 0), "write exact-state WFX fixture")) return 1;
    if (!expect(mcp_requests_for_path(wfx, requests, sizeof(requests)), "format WFX MCP requests") ||
        !expect(run_mcp(requests, output, sizeof(output), aim_bin), "run bounded MCP WFX state requests") ||
        !check_outputs(output)) return 1;

    if (aim_has_hdf5()) {
        if (!expect(aim_wfx_to_h5(wfx, h5) == AIM_OK, "convert state fixture to AIM-H5") ||
            !expect(mcp_requests_for_path(h5, requests, sizeof(requests)), "format AIM-H5 MCP requests") ||
            !expect(run_mcp(requests, output, sizeof(output), aim_bin), "run bounded MCP AIM-H5 state requests") ||
            !check_outputs(output)) return 1;
    } else aim_test_skip("test_mcp_state: the AIM-H5 MCP state subcase requires HDF5; the WFX state checks continue");

    if (!expect(make_fixture(ambiguous_wfx, 1), "write ambiguous-root WFX fixture")) return 1;
    char escaped[4096];
    if (!json_string(ambiguous_wfx, escaped, sizeof(escaped))) return 1;
    int n = snprintf(requests, sizeof(requests),
        "{\"jsonrpc\":\"2.0\",\"id\":8,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\",\"arguments\":{\"path\":%s,\"native_root\":0,\"native_root_index_base\":0,\"symmetry\":\"A1\"}}}\n",
        escaped);
    if (!expect(n >= 0 && (size_t)n < sizeof(requests), "format ambiguous-root request") ||
        !expect(run_mcp(requests, output, sizeof(output), aim_bin), "run bounded ambiguity request") ||
        !expect(strstr(output, "\"isError\":true") != NULL &&
                (strstr(output, "ambiguous_state_identity") != NULL || strstr(output, "state_catalog_invalid") != NULL),
                "duplicate root/symmetry identity is rejected")) return 1;

    (void)remove(wfx); (void)remove(ambiguous_wfx); (void)remove(h5);
    puts("PASS: MCP archived state discovery, exact selection, and ambiguity rejection.");
    return aim_test_status(0);
}
