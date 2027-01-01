/* Event and sampled cosimulation using the common IEEE VPI ABI. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/socket.h>
#include <sys/un.h>
#include <unistd.h>

typedef void *Handle;
typedef struct { int type; uint32_t high, low; double real; } Time;
#if defined(ZAMS_VPI_ICARUS)
typedef struct { int32_t aval, bval; } Word;
#elif defined(ZAMS_VPI_XEZIM)
typedef struct { uint32_t aval, bval; } Word;
#else
#error Select a VPI backend
#endif
typedef struct { int format; union { Word *vector; double real; } value; } Value;
typedef struct Callback {
    int reason;
    int (*call)(struct Callback *);
    Handle obj;
    Time *time;
    Value *value;
    int index;
    char *data;
} Callback;
typedef struct {
    int type, subtype;
    char *name;
    int (*call)(char *), (*compile)(char *), (*size)(char *);
    char *data;
} Task;
enum { vpiSysTask=1, vpiSimTime=2, vpiSize=4,
       cbReadWriteSynch=6, cbReadOnlySynch=7, cbAfterDelay=9,
       vpiVectorVal=9, vpiTimePrecision=12, vpiNoDelay=1 };
extern Handle vpi_register_systf(Task *);
extern Handle vpi_register_cb(Callback *);
extern Handle vpi_handle_by_name(const char *, Handle);
extern int vpi_free_object(Handle);
extern int vpi_get(int, Handle);
extern void vpi_get_time(Handle, Time *);
extern void vpi_get_value(Handle, Value *);
extern Handle vpi_put_value(Handle, Value *, Time *, int);

static FILE *rx, *tx;
static int inherited = -1, saved_stdout = -1;
static Handle reply, drives, before, after;
static Handle inputs[REAL_IN + 1], outputs[REAL_OUT + 1];
static Handle vpi_kick;
static uint64_t stop_tick, generation;
static int armed, private_grant;
#ifdef ADC_CODE
static Handle strobe, code;
static int code_width;
#endif

static void fail(const char *reason) {
    fprintf(stderr, "ZAMS VPI: %s\n", reason);
    _Exit(1);
}

static Handle lookup_signal(const char *name, int index, int width, int required) {
    char path[96];
    snprintf(path, sizeof path, "zams_cosim_harness.%s", name);
    if (index >= 0) {
        size_t n = strlen(path);
        snprintf(path+n, sizeof path-n, "_%d", index);
    }
    Handle h = vpi_handle_by_name(path, NULL);
    if (!h || vpi_get(vpiSize, h) != width) {
        if (required) fail(path);
        return NULL;
    }
    return h;
}

static Handle signal_handle(const char *name, int index, int width) {
    return lookup_signal(name, index, width, 1);
}

static Word *read_vector(Handle h);
#if OBS_WIDTH
static void obs_schema(void);
#endif

static void start(void) {
    if (vpi_get(vpiTimePrecision, NULL) != -15)
        fail("vpiTimePrecision must be -15 (1 fs)");
    const char *path = getenv("ZAMS_VPI_SOCK");
    struct sockaddr_un addr = {.sun_family=AF_UNIX};
    if (!path || strlen(path) >= sizeof addr.sun_path) fail("invalid ZAMS_VPI_SOCK");
    int fd = inherited;
    if (fd < 0) {
        strcpy(addr.sun_path, path);
        fd = socket(AF_UNIX, SOCK_STREAM, 0);
        if (fd < 0 || connect(fd, (struct sockaddr *)&addr, sizeof addr))
            fail("cannot connect to ZAMS_VPI_SOCK");
    }
    if (!(rx = fdopen(fd, "r")) || !(tx = fdopen(dup(fd), "w")))
        fail("socket connection failed");
    fputs("ZAMS_COSIM_RUNNER_V4\n", tx);
    fputs(OFFER "\n", tx);
    fflush(tx);
    char digest[66];
    if (!fgets(digest,sizeof digest,rx) || strcmp(digest,DIGEST "\n"))
        fail("V4 layout digest mismatch");
    fputs("ZAMS_COSIM_RUNNER_V4 " DIGEST "\n",tx);
#if OBS_WIDTH
    obs_schema();
#endif
    if (EVENT) fputs("ZAMS_COSIM_RENEW_V4\n", tx);
    fflush(tx);
    if (EVENT) vpi_kick = signal_handle("vpi_kick", -1, 1);
    if (EVENT || OBS_WIDTH) {
        Word *v = read_vector(signal_handle("stop_tick", -1, 64));
        if (v[0].bval || v[1].bval) fail("unknown stop tick");
        stop_tick = ((uint64_t)(uint32_t)v[1].aval << 32) | (uint32_t)v[0].aval;
    }
#ifdef ADC_CODE
    strobe = signal_handle("adc_strobe", -1, 1);
    code = vpi_handle_by_name(ADC_CODE, NULL);
    if (!code || (code_width = vpi_get(vpiSize, code)) < 1 || code_width > 53)
        fail("invalid ADC code");
#endif
    if (SENSES) reply = signal_handle("reply", -1, SENSES);
    if (DRIVES) drives = signal_handle("drives", -1, DRIVES);
    if (SPLIT) {
        before = signal_handle("before_reply", -1, DRIVES);
        after = signal_handle("after_reply", -1, DRIVES);
    }
    for (int i=0; i<REAL_IN; i++)
        inputs[i] = signal_handle("real_reply", i, 64);
    for (int i=0; i<REAL_OUT; i++) outputs[i] = signal_handle("real_drive", i, 64);
}

static uint64_t now_fs(void) {
    Time t = {.type=vpiSimTime};
    vpi_get_time(NULL, &t);
    return ((uint64_t)t.high << 32) | t.low;
}

static uint64_t tick(void) {
    uint64_t fs = now_fs();
    if (fs % QUANTUM) fail("off-grid sample");
    return fs / QUANTUM;
}

static Word *read_vector(Handle h) {
    Value val = {.format=vpiVectorVal};
    vpi_get_value(h, &val);
    if (!val.value.vector) fail("cannot sample vector");
    return val.value.vector;
}

static void write_vector(Handle h, Word *words) {
    Value val = {.format=vpiVectorVal, .value.vector=words};
    vpi_put_value(h, &val, NULL, vpiNoDelay);
}

static char digit(Word *v, int i) {
    uint32_t mask = UINT32_C(1) << (i%32);
    Word w = v[i/32];
    return "01zx"[!!(w.aval & mask) + 2*!!(w.bval & mask)];
}

static void logic(Handle h, int width) {
    fputc(' ', tx);
    if (!h) { fputc('0', tx); return; }
    Word *v = read_vector(h);
    for (int i=width-1; i>=0; i--) fputc(digit(v, i), tx);
}

static void schedule(int reason, int (*call)(Callback *), uint64_t delay, char *data) {
    Time time = {.type=vpiSimTime, .high=delay >> 32, .low=(uint32_t)delay};
    Callback cb = {.reason=reason, .call=call, .time=&time, .data=data};
    Handle h = vpi_register_cb(&cb);
    if (!h) fail("cannot register VPI callback");
    vpi_free_object(h);
}

#if OBS_WIDTH
#include "observe.h"
#endif

/* Only one wakeup per grant. A dirty edge remains a preemption even if
   the bus returns to its original value before the next grid point. */
static void wake(void) {
    static Word level;
    armed = 0;
    generation++;
    level.aval ^= 1;
    write_vector(vpi_kick, &level);
}

static void read_grant(int c);

static int deadline(Callback *cb) {
    uint64_t *tag = (uint64_t *)cb->data;
    int current = *tag == generation;
    if (current && private_grant && cb->reason == cbAfterDelay) {
        /* Give Active and NBA watchers the entire slot to invalidate us. */
        schedule(cbReadWriteSynch, deadline, 0, cb->data);
        return 0;
    }
    free(tag);
    if (!current) return 0;
    if (private_grant) {
        fprintf(tx, "ZAMS_COSIM %" PRIu64 " RENEW\n", tick());
        if (fflush(tx)) fail("sending renewal");
        read_grant(fgetc(rx));
    } else {
        wake();
    }
    return 0;
}

static void read_grant(int c) {
    private_grant = c == '-';
    if (private_grant) c = fgetc(rx);
    uint64_t target = 0, now = tick();
    do {
        if (c < '0' || c > '9' || target > (UINT64_MAX - (c-'0')) / 10)
            fail("invalid grant");
        target = target * 10 + (c-'0');
    } while ((c = fgetc(rx)) != '\n');
    if (now == stop_tick && target == now && !private_grant) return;
    if (target <= now || target > stop_tick || (private_grant && target == stop_tick)
        || target > UINT64_MAX / QUANTUM) fail("invalid deadline");
    uint64_t *tag = malloc(sizeof *tag);
    if (!tag) fail("timer allocation");
    *tag = ++generation;
    armed = 1;
    schedule(cbAfterDelay, deadline, (target - now) * QUANTUM, (char *)tag);
}

/* This callback runs after all same-time NBA stages, like $strobe. */
static int settled(Callback *cb) {
    (void)cb;
    /* A held-drive restore can end at this DRIVE without a cut ACK. */
    if (saved_stdout >= 0 && fflush(stdout)) fail("flushing replay output");
    fprintf(tx, "ZAMS_COSIM %" PRIu64, tick());
    logic(drives, DRIVES);
    if (SPLIT) { logic(before, DRIVES); logic(after, DRIVES); }
    for (int i=0; i<REAL_OUT; i++) {
        Word *v = read_vector(outputs[i]);
        if (v[0].bval || v[1].bval) fail("X/Z in d2a_real word");
        fprintf(tx, " %08" PRIx32 "%08" PRIx32, (uint32_t)v[1].aval, (uint32_t)v[0].aval);
    }
#ifdef ADC_CODE
    logic(strobe, 1);
    logic(code, code_width);
#endif
    fputc('\n', tx);
    if (fflush(tx)) fail("sending VPI frame");
    int c = fgetc(rx);
    int resume = c == '!';
    if (resume) c = fgetc(rx);
    if (EVENT) read_grant(c);
    else if (c != '0' || fgetc(rx) != '\n') fail("missing ACK");
#if OBS_WIDTH
    /* Ignore the harness's one-fs exit delay beyond the inclusive stop. */
    obs_done = tick() == stop_tick;
#endif
    if (resume) {
        /* Flush the muted prefix before restoring live stdout in this slot. */
        if (saved_stdout < 0 || fflush(NULL) || dup2(saved_stdout, STDOUT_FILENO) < 0)
            fail("restoring stdout");
        close(saved_stdout);
        saved_stdout = -1;
    }
    return 0;
}

static int sample(char *data) {
    (void)data;
    if (!tx) start();
    fprintf(tx, "ZAMS_COSIM %" PRIu64 "\n", tick());
    if (fflush(tx)) fail("OPEN failed");
    Word bits[SENSES/32 + 1] = {0};
    if (!SENSES && fgetc(rx) != '0') fail("missing sense placeholder");
    for (int i=SENSES-1; i>=0; i--) {
        int c = fgetc(rx);
        uint32_t mask = UINT32_C(1) << (i%32);
        if (c == '1' || c == 'x') bits[i/32].aval |= mask;
        if (c == 'z' || c == 'x') bits[i/32].bval |= mask;
        if (c != '0' && c != '1' && c != 'x' && c != 'z') fail("invalid sense bit");
    }
    if (SENSES) write_vector(reply, bits);
    for (int i=0; i<REAL_IN; i++) {
        uint64_t raw;
        if (fgetc(rx) != ' ' || fscanf(rx, "%16" SCNx64, &raw) != 1) fail("invalid a2d_real");
        Word v[2] = {{(uint32_t)raw, 0}, {(uint32_t)(raw >> 32), 0}};
        write_vector(inputs[i], v);
    }
    if (fgetc(rx) != '\n') fail("invalid reply");
#if OBS_WIDTH
    obs_exchange = 1;
    obs_arm(NULL);
#else
    schedule(cbReadOnlySynch, settled, 0, NULL);
#endif
    return 0;
}

static void oscillation_samples(void) {
    /* An optimizer may prune write-only registers. Never send a partial set. */
    Handle samples[4];
    for (int i=0; i<4; i++) {
        samples[i] = lookup_signal("osc", i, DRIVES, 0);
        if (!samples[i]) return;
    }
    for (int i=0; i<4; i++) {
        fputs("ZAMS_COSIM_OSC", tx);
        logic(samples[i], DRIVES);
        fputc('\n', tx);
    }
}

static int unsettled(char *data) {
    (void)data;
    if (!tx) start();
    uint64_t fs = now_fs();
    if (DRIVES) oscillation_samples();
    fprintf(tx, "ZAMS_COSIM %" PRIu64 " UNSETTLED\n", fs / QUANTUM + (fs % QUANTUM != 0));
    fflush(tx);
    _Exit(1);
}

static int watch_dirty(char *data) {
    static uint64_t last;
    static int changes;
    uint64_t fs = now_fs();
    if (fs != last) { last = fs; changes = 0; }
    if (++changes == MAX_DELTAS) return unsettled(data);
    if (armed) wake();
    return 0;
}

static void register_tasks(void) {
    const char *mute = getenv("ZAMS_VPI_MUTE_STDOUT");
    if (mute && !strcmp(mute, "1")) {
        const char *fd = getenv("ZAMS_VPI_STDOUT_FD");
        if (!fd || (saved_stdout = atoi(fd)) <= STDERR_FILENO) fail("missing stdout fd");
    }
    const char *path = getenv("ZAMS_VPI_SOCK");
    if (path && !strcmp(path, "inherited")) {
        inherited = dup(STDIN_FILENO);
        if (inherited < 0 || !freopen("/dev/null", "r", stdin)) fail("inheriting socket");
    }
    static Task open = {.type=vpiSysTask, .name=EVENT ? "$zams_vpi_open" : "$zams_open", .call=sample};
    static Task osc = {.type=vpiSysTask, .name="$zams_unsettled", .call=unsettled};
    static Task watch = {.type=vpiSysTask, .name="$zams_watch_dirty", .call=watch_dirty};
    if (!vpi_register_systf(&open) || !vpi_register_systf(EVENT ? &watch : &osc))
        fail("task registration");
#if OBS_WIDTH
    schedule(cbStartOfSimulation, obs_start, 0, NULL);
    schedule(cbEndOfSimulation, obs_end, 0, NULL);
#endif
}
void (*vlog_startup_routines[])(void) = {register_tasks, NULL};
