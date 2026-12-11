// KT-5b: Standard IEEE 1800-2023 §38.36 VPI Scheduler Oracle for Icarus Verilog (vvp).
// Mirrors Xezim's VPI mode (3) protocol (`xezim/tests/dpi/kt3_solver_bridge.c`):
//   - cbValueChange on digital inputs -> coalesced cbReadWriteSynch (post-NBA quiescence)
//   - cbAfterDelay for next analog wakeup, cancelled & rescheduled via vpi_remove_cb
//   - vpi_put_value(..., NULL, vpiNoDelay) for E2L deposits
//
// Modes (selected via VPI plusargs):
//   +kt5b_mode=sched   +kt5b_case=cancel|round5p2|sync_c   (pure-C deterministic oracle)
//   +kt5b_mode=bridge  +kt5b_case=sync|sar|pll [+kt5b_depth=1|8|64] [+kt5b_end=<ticks>]
//                      +kt5b_bridge=./libkt5b_solver.so    (live zams-solve bridge)
#include "vpi_user.h"
#include <assert.h>
#include <dlfcn.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef void (*emit_fn)(int);
typedef void *(*bridge_create_fn)(const char *case_name, uint32_t depth, uint64_t end_ticks,
                                  uint32_t sar_samples, size_t driver_net_id);
typedef uint64_t (*bridge_advance_fn)(void *ctx, uint64_t now, int settle, uint32_t value,
                                      emit_fn emit);
typedef void (*bridge_finish_fn)(void *ctx, uint64_t *traj_hash, uint64_t *event_hash,
                                 uint64_t *boundary_events, double *f_locked_hz, int *had_error);

typedef struct {
    const char *mode;
    const char *case_name;
    const char *bridge_path;
    const char *in_names[2];
    const char *out_name;
    uint32_t depth;
    uint64_t end_ticks;
    uint32_t sar_samples;
    size_t driver_net_id;
    int verbose;
} Config;

static Config cfg;
static vpiHandle inputs[2], output, timer;
static uint64_t due;
static int rw_pending;

// Telemetry counters for IEEE 1800 scheduler auditing.
static uint64_t cnt_vc;
static uint64_t cnt_rw;
static uint64_t cnt_delay;
static uint64_t cnt_cancel;
static uint64_t cnt_emit;
static uint64_t trace_hash = 0xcbf29ce484222325ULL;
static int oracle_errors;

// Bridge FFI state (mode=bridge).
static void *bridge_dl;
static void *bridge_ctx;
static bridge_create_fn bridge_create;
static bridge_advance_fn bridge_advance;
static bridge_finish_fn bridge_finish;

// Pure-C scheduler oracle state (mode=sched).
static int sched_phase;
static uint32_t sched_last_val = 0xffffffffU;
static int sched_saw_t0_rw;
static int sched_saw_nba_a5;
static int sched_cancelled_t10;
static int sched_fired_t7;
static int sched_fired_t10;
static int round_step;

static void hash_u64(uint64_t v) {
    for (int i = 0; i < 8; ++i) {
        trace_hash ^= (v >> (i * 8)) & 0xffU;
        trace_hash *= 0x100000001b3ULL;
    }
}

// Verilog-AMS §7.3.6 / PhysTime::tick_rn() exact round-half-up in integer picoseconds
// on a `tick_ps` SV tick grid (e.g., 1000 ps = 1 ns): 4500 ps -> 5, 5200 ps -> 5, 6500 ps -> 7.
static uint64_t tick_rn_ps(uint64_t phys_ps, uint64_t tick_ps) {
    uint64_t q = phys_ps / tick_ps;
    uint64_t r = phys_ps % tick_ps;
    if (r * 2 >= tick_ps) {
        return q + 1;
    }
    return q;
}

static vpiHandle on_cb(int reason, PLI_INT32 (*fn)(p_cb_data), vpiHandle obj, uint64_t delay) {
    s_vpi_time t = { .type = vpiSimTime, .high = (PLI_UINT32)(delay >> 32), .low = (PLI_UINT32)delay };
    s_vpi_value v = { .format = vpiSuppressVal };
    s_cb_data cb = {
        .reason = reason,
        .cb_rtn = fn,
        .obj = obj,
        .time = &t,
        .value = &v,
        .index = 0,
        .user_data = NULL,
    };
    vpiHandle h = vpi_register_cb(&cb);
    assert(h != NULL);
    return h;
}

static uint32_t read_input(vpiHandle h) {
    s_vpi_value v = { .format = vpiIntVal };
    vpi_get_value(h, &v);
    return (uint32_t)v.value.integer;
}

static void emit(int bit) {
    s_vpi_value v = { .format = vpiIntVal };
    v.value.integer = bit;
    vpi_put_value(output, &v, NULL, vpiNoDelay);
    cnt_emit++;
}

static PLI_INT32 wake(p_cb_data cb);
static void request_rw(void);

// ---------------------------------------------------------------------------
// Pure-C deterministic scheduler oracle (`+kt5b_mode=sched`)
// ---------------------------------------------------------------------------
static uint64_t sched_advance(uint64_t now, int settle, uint32_t value) {
    hash_u64((now << 1) | (uint64_t)(settle ? 1 : 0));
    hash_u64(value);

    if (strcmp(cfg.case_name, "cancel") == 0) {
        if (cfg.verbose) {
            vpi_printf("KT5B_SCHED cancel now=%" PRIu64 " settle=%d val=0x%x\n", now, settle, value);
        }
        if (settle && now == 0) {
            sched_saw_t0_rw = 1;
            // Schedule an initial analog wakeup at t=10 (will be cancelled at t=4).
            return 10;
        }
        if (settle && now == 2) {
            // TB drives `din <= 8'hA5;` via NBA at t=2; cbReadWriteSynch MUST observe 0xA5.
            if (value == 0xA5U) {
                sched_saw_nba_a5 = 1;
            } else {
                vpi_printf("KT5B_ERROR: at t=2 expected post-NBA value 0xA5, got 0x%x\n", value);
                oracle_errors++;
            }
            // Keep existing timer at t=10 unchanged (tests timer==due preservation).
            return 10;
        }
        if (settle && now == 4) {
            // TB changes din to 8'h5A at t=4 -> cancel pending t=10 timer and reschedule t=7!
            if (value != 0x5AU) {
                vpi_printf("KT5B_ERROR: at t=4 expected 0x5A, got 0x%x\n", value);
                oracle_errors++;
            }
            sched_cancelled_t10 = 1;
            return 7;
        }
        if (!settle && now == 7) {
            sched_fired_t7 = 1;
            emit(1);
            return UINT64_MAX;
        }
        if (!settle && now == 10) {
            sched_fired_t10 = 1;
            vpi_printf("KT5B_ERROR: cancelled cbAfterDelay at t=10 unexpectedly fired!\n");
            oracle_errors++;
            return UINT64_MAX;
        }
        return UINT64_MAX;
    }

    if (strcmp(cfg.case_name, "round5p2") == 0) {
        // Test physical timestamps in picoseconds on a 1 ns (1000 ps) SV tick grid
        // using Verilog-AMS §7.3.6 round-half-up (matching Rust PhysTime::tick_rn):
        //   3500 ps -> tick 4 (half-up, odd)
        //   4500 ps -> tick 5 (half-up, even — distinguishes half-up from ties-to-even!)
        //   5200 ps -> tick 5? Tested at 6200 ps -> tick 6 (5.2 ns fractional rounding)
        //   7800 ps -> tick 8 (round up)
        //   10000 ps -> tick 10 (exact)
        static const uint64_t phys_ps_schedule[] = { 3500, 4500, 6200, 7800, 10000 };
        static const int emit_vals[] = { 1, 0, 1, 0, 1 };
        const int n_steps = (int)(sizeof(phys_ps_schedule) / sizeof(phys_ps_schedule[0]));
        if (settle && now == 0) {
            round_step = 0;
            return tick_rn_ps(phys_ps_schedule[0], 1000);
        }
        if (!settle && round_step < n_steps) {
            uint64_t expected = tick_rn_ps(phys_ps_schedule[round_step], 1000);
            if (now != expected) {
                vpi_printf("KT5B_ERROR: round5p2 step=%d expected tick %" PRIu64 " got %" PRIu64 "\n",
                           round_step, expected, now);
                oracle_errors++;
            }
            if (cfg.verbose) {
                vpi_printf("KT5B_ROUND step=%d phys_ps=%" PRIu64 " sv_tick=%" PRIu64 " out=%d\n",
                           round_step, phys_ps_schedule[round_step], now, emit_vals[round_step]);
            }
            emit(emit_vals[round_step]);
            round_step++;
            if (round_step < n_steps) {
                return tick_rn_ps(phys_ps_schedule[round_step], 1000);
            }
        }
        return UINT64_MAX;
    }

    if (strcmp(cfg.case_name, "sync_c") == 0) {
        // Memoryless Sync Microbench mirror: on every req change at cbReadWriteSynch,
        // emit ack = req immediately (matching 1 ns comparator with 0 delay).
        if (settle && value != sched_last_val) {
            sched_last_val = value;
            emit((int)(value & 1U));
        }
        if (now >= cfg.end_ticks) {
            return UINT64_MAX;
        }
        return cfg.end_ticks;
    }

    vpi_printf("KT5B_ERROR: unknown sched case '%s'\n", cfg.case_name);
    oracle_errors++;
    return UINT64_MAX;
}

// ---------------------------------------------------------------------------
// Core VPI mode (3) state machine (identical structure to kt3_solver_bridge.c)
// ---------------------------------------------------------------------------
static void run_step(p_cb_data cb, int settle, uint32_t value) {
    uint64_t now = ((uint64_t)(uint32_t)cb->time->high << 32) | (uint32_t)cb->time->low;
    uint64_t next;
    if (strcmp(cfg.mode, "bridge") == 0) {
        next = bridge_advance(bridge_ctx, now, settle, value, emit);
    } else {
        next = sched_advance(now, settle, value);
    }
    if (timer && next == due) {
        return;
    }
    if (timer) {
        vpi_remove_cb(timer);
        timer = NULL;
        cnt_cancel++;
    }
    if (next == UINT64_MAX - 1) {
        request_rw();
    } else if (next != UINT64_MAX) {
        assert(next >= now);
        due = next;
        timer = on_cb(cbAfterDelay, wake, NULL, due - now);
    }
}

static PLI_INT32 wake(p_cb_data cb) {
    cnt_delay++;
    timer = NULL;
    run_step(cb, 0, 0);
    return 0;
}

static PLI_INT32 settle_cb(p_cb_data cb) {
    cnt_rw++;
    rw_pending = 0;
    uint32_t value = 0;
    if (inputs[0]) {
        value = read_input(inputs[0]);
    }
    if (inputs[1]) {
        value |= (read_input(inputs[1]) & 1U) << 1;
    }
    run_step(cb, 1, value);
    return 0;
}

static void request_rw(void) {
    if (!rw_pending) {
        rw_pending = 1;
        on_cb(cbReadWriteSynch, settle_cb, NULL, 0);
    }
}

static PLI_INT32 changed(p_cb_data cb) {
    (void)cb;
    cnt_vc++;
    request_rw();
    return 0;
}

static void parse_plusargs(void) {
    cfg.mode = "sched";
    cfg.case_name = "cancel";
    cfg.bridge_path = "./libkt5b_solver.so";
    cfg.in_names[0] = NULL;
    cfg.in_names[1] = NULL;
    cfg.out_name = NULL;
    cfg.depth = 1;
    cfg.end_ticks = 0;
    cfg.sar_samples = 1024;
    cfg.driver_net_id = 0;
    cfg.verbose = 0;

    s_vpi_vlog_info info;
    if (!vpi_get_vlog_info(&info)) {
        return;
    }
    for (int i = 0; i < info.argc; ++i) {
        const char *arg = info.argv[i];
        if (strncmp(arg, "+kt5b_mode=", 11) == 0) cfg.mode = arg + 11;
        else if (strncmp(arg, "+kt5b_case=", 11) == 0) cfg.case_name = arg + 11;
        else if (strncmp(arg, "+kt5b_bridge=", 13) == 0) cfg.bridge_path = arg + 13;
        else if (strncmp(arg, "+kt5b_in0=", 10) == 0) cfg.in_names[0] = arg + 10;
        else if (strncmp(arg, "+kt5b_in1=", 10) == 0) cfg.in_names[1] = arg + 10;
        else if (strncmp(arg, "+kt5b_out=", 10) == 0) cfg.out_name = arg + 10;
        else if (strncmp(arg, "+kt5b_depth=", 12) == 0) cfg.depth = (uint32_t)strtoul(arg + 12, NULL, 10);
        else if (strncmp(arg, "+kt5b_end=", 10) == 0) cfg.end_ticks = strtoull(arg + 10, NULL, 10);
        else if (strncmp(arg, "+kt5b_samples=", 14) == 0) cfg.sar_samples = (uint32_t)strtoul(arg + 14, NULL, 10);
        else if (strncmp(arg, "+kt5b_driver_net=", 17) == 0) cfg.driver_net_id = (size_t)strtoull(arg + 17, NULL, 10);
        else if (strcmp(arg, "+kt5b_verbose") == 0) cfg.verbose = 1;
    }

    // Default signal names per case if not overridden on command line.
    if (!cfg.in_names[0] && !cfg.out_name) {
        if (strcmp(cfg.case_name, "pll") == 0) {
            cfg.in_names[0] = "top.up";
            cfg.in_names[1] = "top.dn";
            cfg.out_name = "top.vco_clk";
        } else if (strcmp(cfg.case_name, "sar") == 0) {
            cfg.in_names[0] = "top.dac_code";
            cfg.out_name = "top.cmp";
        } else if (strcmp(cfg.case_name, "sync") == 0 || strcmp(cfg.case_name, "sync_c") == 0) {
            cfg.in_names[0] = "top.req";
            cfg.out_name = "top.ack";
        } else {
            cfg.in_names[0] = "top.din";
            cfg.out_name = "top.dout";
        }
    }
}

static PLI_INT32 start_sim(p_cb_data cb) {
    (void)cb;
    parse_plusargs();
    timer = NULL;
    rw_pending = 0;
    cnt_vc = cnt_rw = cnt_delay = cnt_cancel = cnt_emit = 0;
    oracle_errors = 0;
    sched_phase = 0;
    sched_last_val = 0xffffffffU;
    sched_saw_t0_rw = sched_saw_nba_a5 = sched_cancelled_t10 = sched_fired_t7 = sched_fired_t10 = 0;
    round_step = 0;

    if (strcmp(cfg.mode, "bridge") == 0) {
        bridge_dl = dlopen(cfg.bridge_path, RTLD_NOW | RTLD_LOCAL);
        if (!bridge_dl) {
            vpi_printf("KT5B_FATAL: dlopen(%s) failed: %s\n", cfg.bridge_path, dlerror());
            vpi_control(vpiFinish, 1);
            return 0;
        }
        bridge_create = (bridge_create_fn)dlsym(bridge_dl, "kt5b_solver_create");
        bridge_advance = (bridge_advance_fn)dlsym(bridge_dl, "kt5b_solver_advance");
        bridge_finish = (bridge_finish_fn)dlsym(bridge_dl, "kt5b_solver_finish");
        assert(bridge_create && bridge_advance && bridge_finish);
        bridge_ctx = bridge_create(cfg.case_name, cfg.depth, cfg.end_ticks, cfg.sar_samples,
                                   cfg.driver_net_id);
        assert(bridge_ctx != NULL);
    }

    output = vpi_handle_by_name((PLI_BYTE8 *)cfg.out_name, NULL);
    if (!output) {
        vpi_printf("KT5B_FATAL: cannot resolve output handle '%s'\n", cfg.out_name);
        vpi_control(vpiFinish, 1);
        return 0;
    }
    for (int i = 0; i < 2; ++i) {
        inputs[i] = NULL;
        if (!cfg.in_names[i]) continue;
        inputs[i] = vpi_handle_by_name((PLI_BYTE8 *)cfg.in_names[i], NULL);
        if (!inputs[i]) {
            vpi_printf("KT5B_FATAL: cannot resolve input handle '%s'\n", cfg.in_names[i]);
            vpi_control(vpiFinish, 1);
            return 0;
        }
        on_cb(cbValueChange, changed, inputs[i], 0);
    }
    // Publish the complete time-zero vector at quiescence.
    request_rw();
    return 0;
}

static PLI_INT32 finish_sim(p_cb_data cb) {
    (void)cb;
    if (timer) {
        vpi_remove_cb(timer);
        timer = NULL;
    }
    if (strcmp(cfg.mode, "bridge") == 0 && bridge_ctx) {
        uint64_t traj_hash = 0, event_hash = 0, boundary_events = 0;
        double f_locked_hz = 0.0;
        int had_error = 0;
        bridge_finish(bridge_ctx, &traj_hash, &event_hash, &boundary_events, &f_locked_hz, &had_error);
        bridge_ctx = NULL;
        vpi_printf("KT5B_BRIDGE case=%s depth=%u traj_hash=%016" PRIx64
                   " event_hash=%016" PRIx64 " boundary_events=%" PRIu64
                   " f_locked_hz=%.9f cb_vc=%" PRIu64 " cb_rw=%" PRIu64
                   " cb_delay=%" PRIu64 " cb_cancel=%" PRIu64 " emits=%" PRIu64
                   " error=%d\n",
                   cfg.case_name, cfg.depth, traj_hash, event_hash, boundary_events,
                   f_locked_hz, cnt_vc, cnt_rw, cnt_delay, cnt_cancel, cnt_emit, had_error);
        if (bridge_dl) {
            dlclose(bridge_dl);
            bridge_dl = NULL;
        }
    } else {
        if (strcmp(cfg.case_name, "cancel") == 0) {
            if (!sched_saw_t0_rw || !sched_saw_nba_a5 || !sched_cancelled_t10 ||
                !sched_fired_t7 || sched_fired_t10) {
                vpi_printf("KT5B_ERROR: cancel invariants failed t0=%d nba=%d cancel=%d t7=%d t10=%d\n",
                           sched_saw_t0_rw, sched_saw_nba_a5, sched_cancelled_t10,
                           sched_fired_t7, sched_fired_t10);
                oracle_errors++;
            }
        } else if (strcmp(cfg.case_name, "round5p2") == 0 && round_step != 5) {
            vpi_printf("KT5B_ERROR: round5p2 expected 5 steps, completed %d\n", round_step);
            oracle_errors++;
        }
        vpi_printf("KT5B_ORACLE mode=%s case=%s trace_hash=%016" PRIx64
                   " cb_vc=%" PRIu64 " cb_rw=%" PRIu64 " cb_delay=%" PRIu64
                   " cb_cancel=%" PRIu64 " emits=%" PRIu64 " errors=%d\n",
                   cfg.mode, cfg.case_name, trace_hash,
                   cnt_vc, cnt_rw, cnt_delay, cnt_cancel, cnt_emit, oracle_errors);
    }
    return 0;
}

static void boot(void) {
    on_cb(cbStartOfSimulation, start_sim, NULL, 0);
    on_cb(cbEndOfSimulation, finish_sim, NULL, 0);
}

void (*vlog_startup_routines[])(void) = { boot, NULL };
