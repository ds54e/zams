// SPDX-License-Identifier: Apache-2.0 OR MIT
#ifndef BSIM4_ECL_BATCH_H
#define BSIM4_ECL_BATCH_H
#include "osdi.h"

// Optional host extension, independent of the standard OSDI descriptor.
// Keep the device matrix hot through the last requested additive load.
typedef struct {
    void *inst, *model;
    double *solve, *prev, *next, *f, *q, *lr, *lq;
    uint32_t ret;
} BatchLane;

// Private V1 request shared with arena.rs. Descriptor calls stay exact.
#define EVAL_FAST_RESIDUAL (UINT32_C(1) << 31)
#define EVAL_BYPASS_AX (UINT32_C(1) << 30)
#define EVAL_BYPASS_MX (UINT32_C(1) << 29)
#define EVAL_MX_HOT (UINT32_C(1) << 25)
#define EVAL_OVERWRITE (UINT32_C(1) << 26)
#define EVAL_REPORT_HITS (UINT32_C(1) << 27)
// Input only, on negotiated mirror lanes with a proven bypass miss.
enum { MX_MISS=1<<23 };
enum { RET_TAYLOR=1<<16, RET_CUTOFF=1<<17, RET_TABLE=1<<18,
       RET_ANCHOR_HIT=1<<19, RET_UNCHANGED_JAC=1<<20, RET_JAC_RESIDENT=1<<21,
       RET_AX_KEPT=1<<24 };
#define EVAL_RESET_BYPASS (UINT32_C(1) << 28)
#endif
