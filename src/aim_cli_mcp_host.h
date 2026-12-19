/*
 * aim_cli_mcp_host.h — Private MCP host-tool backend for the AIM CLI.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_CLI_MCP_HOST_H
#define AIM_CLI_MCP_HOST_H

#include <stddef.h>
#include <time.h>

/* Use the system's UTC clock for reservation records and unique paths. */
int aim_cli_mcp_utc(struct timespec *now);

/* Return one when the tool name is handled and zero otherwise. For a handled
 * tool, result_json receives an object suitable for both the MCP text result
 * and structuredContent fields; is_error distinguishes tool failure from an
 * incomplete scientific qualification. */
int aim_cli_mcp_host_tool(const char *name, const char *args,
                          char *result_json, size_t result_cap,
                          int *is_error);

#endif
