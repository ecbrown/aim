/*
 * aim/params.h — Unified C17 Parameter Registry, Validation & Runtime Context Overrides
 *
 * Exposes every adjustable numerical, basis, integration, surface, diagnostic,
 * observable, crystal, FCI, ETO, and precision-ion parameter with strict types,
 * physical bounds, units, defaults, and practical guidance.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_PARAMS_H
#define AIM_PARAMS_H

#include "aim/ctx.h"

#ifdef __cplusplus
extern "C" {
#endif

enum aim_param_type {
    AIM_PARAM_INT64 = 1,
    AIM_PARAM_REAL  = 2,
    AIM_PARAM_BOOL  = 3,
    AIM_PARAM_ENUM  = 4
};

enum aim_param_bound_flags {
    AIM_PARAM_MIN_CLOSED = 1 << 0,
    AIM_PARAM_MIN_OPEN   = 1 << 1,
    AIM_PARAM_MAX_CLOSED = 1 << 2,
    AIM_PARAM_MAX_OPEN   = 1 << 3,
    AIM_PARAM_ZERO_AUTO  = 1 << 4,
    AIM_PARAM_OFF_ZERO   = 1 << 5  /* REAL: the tokens "off" and "none" are accepted and mean 0 */
};

typedef struct aim_param_spec {
    const char *key;          /* canonical dotted identifier, e.g. "basin.max_radial_panels" */
    const char *cli_flag;     /* canonical CLI option, e.g. "--max-radial-panels" */
    const char *domain;       /* subsystem group, e.g. "basin", "df", "cp", "crystal", "fci" */
    int32_t     type;         /* enum aim_param_type */
    int32_t     bound_flags;  /* bitmask of enum aim_param_bound_flags */
    int64_t     default_i64;  /* default for INT64 / BOOL / ENUM */
    int64_t     min_i64;      /* inclusive nonzero min for INT64 / BOOL / ENUM */
    int64_t     max_i64;      /* inclusive max for INT64 / BOOL / ENUM */
    double      default_f64;  /* default for REAL */
    double      min_f64;      /* min bound for REAL */
    double      max_f64;      /* max bound for REAL */
    const char *default_str;  /* formatted default for CLI display & manual tables */
    const char *enum_choices; /* pipe-separated valid tokens for ENUM, else "" */
    const char *units;        /* physical units string */
    const char *summary;      /* concise description */
    const char *advice;       /* practical tuning guidance */
} aim_param_spec;

AIM_API int32_t aim_param_count(void);
AIM_API int32_t aim_param_get_spec(int32_t index, aim_param_spec *out);
AIM_API int32_t aim_param_find(const char *key_or_flag);

AIM_API int32_t aim_ctx_reset_params(aim_ctx *ctx);
AIM_API int32_t aim_ctx_param_is_set(const aim_ctx *ctx, int32_t index);

AIM_API int32_t aim_ctx_set_param_str(
    aim_ctx *ctx,
    const char *key_or_flag,
    const char *value_str,
    char *err_buf,
    int32_t err_cap);

AIM_API int32_t aim_ctx_set_param_i64(
    aim_ctx *ctx,
    const char *key_or_flag,
    int64_t value);

AIM_API int32_t aim_ctx_set_param_f64(
    aim_ctx *ctx,
    const char *key_or_flag,
    double value);

AIM_API int32_t aim_ctx_get_param_i64(
    const aim_ctx *ctx,
    const char *key_or_flag,
    int64_t *value_out);

AIM_API int32_t aim_ctx_get_param_f64(
    const aim_ctx *ctx,
    const char *key_or_flag,
    double *value_out);

AIM_API int32_t aim_ctx_get_param_str(
    const aim_ctx *ctx,
    const char *key_or_flag,
    char *buf,
    int32_t buf_cap);

#ifdef __cplusplus
}
#endif

#endif /* AIM_PARAMS_H */
