/*
 * aim_error_detail.c — the words of the last refusal or flag on the calling thread
 *
 * A call that returns NULL or AIM_ERR_CONVERGE cannot say why in its return value. The calls that refuse or flag a result with a
 * cause worth knowing (the GASSCF that did not converge, the native SCF that landed in a symmetry-broken shell) leave it here;
 * aim_last_error_detail() returns it. One buffer per thread, so that concurrent calls do not read each other's.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <stdarg.h>
#include <stdio.h>

#define AIM_ERROR_DETAIL_CAP 512

static _Thread_local char aim_error_detail_buf[AIM_ERROR_DETAIL_CAP];

const char *aim_last_error_detail(void)
{
    return aim_error_detail_buf;
}

AIM_INTERNAL void aim_error_detail_clear(void)
{
    aim_error_detail_buf[0] = '\0';
}

AIM_INTERNAL void aim_error_detail_set(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    (void)vsnprintf(aim_error_detail_buf, sizeof(aim_error_detail_buf), fmt, ap);
    va_end(ap);
}
