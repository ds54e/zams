/* Included only in observation builds of the VPI shim. This code never writes
   a signal, schedules a delay or wakes the exchange loop. */
enum { vpiType=1, vpiName=2, vpiDirection=20, vpiPort=44, vpiNet=36,
       vpiReg=48, vpiIntegerVar=25, vpiTimeVar=63, vpiRealVar=47,
       vpiRealVal=7, cbValueChange=1, cbStartOfSimulation=11, cbEndOfSimulation=12 };
extern Handle vpi_iterate(int, Handle);
extern Handle vpi_scan(Handle);
extern char *vpi_get_str(int, Handle);

typedef struct {
    const char *path, *scope, *name, *direction;
    Handle signal;
    int width, real;
    char previous[OBS_WIDTH+1];
} Observation;

static Observation observed[] = {
#include "signals.inc"
};
#define OBS_COUNT (sizeof observed / sizeof observed[0])
static int obs_started, obs_pending, obs_exchange, obs_done;
static uint64_t obs_time;
static FILE *obs_records;
static char *obs_buffer;
static size_t obs_size;
static unsigned obs_count;
static int obs_overflow;

/* vpiPort reports a count for unpacked arrays and sometimes 64 for real.
   Check the connected object independently before reading any vector. */
static void obs_resolve(Observation *o) {
    o->signal = vpi_handle_by_name(o->path, NULL);
    if (!o->signal) fail(o->path);
    switch (vpi_get(vpiType, o->signal)) {
    case vpiNet: case vpiReg: case vpiIntegerVar: case vpiTimeVar: break;
    case vpiRealVar: o->real = 1; break;
    default: fail("unsupported VPI observation type");
    }
    o->width = o->real ? 64 : vpi_get(vpiSize, o->signal);
    if (o->width < 1 || o->width > OBS_WIDTH) fail("invalid VPI observation width");
    Handle scope = vpi_handle_by_name(o->scope, NULL);
    if (!scope) fail(o->scope);
    Handle iter = vpi_iterate(vpiPort, scope), port;
    while (iter && (port = vpi_scan(iter))) {
        const char *name = vpi_get_str(vpiName, port);
        if (!name || strcmp(name, o->name)) continue;
        if (o->direction) fail("duplicate VPI port");
        if (!o->real && vpi_get(vpiSize, port) != o->width)
            fail("VPI port width mismatch");
        switch (vpi_get(vpiDirection, port)) {
        case 1: o->direction = "input"; break;
        case 2: o->direction = "output"; break;
        case 3: o->direction = "inout"; break;
        default: fail("invalid VPI port direction");
        }
    }
    if (!o->direction) o->direction = "internal";
}

static void obs_read(Observation *o, char *out) {
    if (o->real) {
        Value v = {.format=vpiRealVal};
        vpi_get_value(o->signal, &v);
        uint64_t bits;
        memcpy(&bits, &v.value.real, sizeof bits);
        snprintf(out, 18, "r%016" PRIx64, bits);
    } else {
        Word *v = read_vector(o->signal);
        for (int i=o->width-1; i>=0; i--) *out++ = digit(v, i);
        *out = 0;
    }
}

static void obs_schema(void) {
    if (!obs_started) fail("missing observation startup");
    fprintf(tx, "ZAMS_COSIM_OBS SCHEMA zams.port-schema/1 %zu", OBS_COUNT);
    for (size_t i=0; i<OBS_COUNT; i++) {
        Observation *o = &observed[i];
        fprintf(tx, " %s:%s:%s:%d", o->path + sizeof("zams_cosim_harness.dut.") - 1,
                o->direction, o->real ? "real" : "logic", o->width);
    }
    fputc('\n', tx);
}

/* Bound each batch by the existing OBS record and transport limits. */
static void obs_append(size_t i, const char *value) {
    if (obs_count == 65536 || obs_size + strlen(value) + 128 > 64*1024*1024) {
        obs_overflow = 1;
        return;
    }
    if (!obs_records && !(obs_records = open_memstream(&obs_buffer, &obs_size)))
        fail("allocating OBS frame");
    if (fprintf(obs_records, " %" PRIu64 ":%zu:%s", obs_time, i, value) < 0
        || fflush(obs_records)) fail("buffering OBS frame");
    obs_count++;
}

static void obs_flush(void) {
    if (obs_records && fclose(obs_records)) fail("closing OBS frame");
    fprintf(tx, "ZAMS_COSIM_OBS %" PRIu64 " %d %u%s\n", tick(), obs_overflow,
            obs_count, obs_buffer ? obs_buffer : "");
    free(obs_buffer);
    obs_records = NULL;
    obs_buffer = NULL;
    obs_size = obs_count = obs_overflow = 0;
}

static int settled(Callback *);
static int obs_settled(Callback *cb) {
    if (now_fs() != obs_time) fail("incomplete VPI observation slot");
    obs_pending = 0;
    for (size_t i=0; i<OBS_COUNT; i++) {
        Observation *o = &observed[i];
        char current[OBS_WIDTH+1];
        obs_read(o, current);
        int changed = strcmp(o->previous, current);
        if (changed) strcpy(o->previous, current);
        if (!obs_time || changed) obs_append(i, o->previous);
    }
    if (!obs_exchange) return 0;
    obs_exchange = 0;
    obs_flush();
    return settled(cb);
}

/* One read-only callback per slot, shared with the bridge's settled DRIVE.
   Intermediate zero-width pulses and callback order have no wire meaning. */
static int obs_arm(Callback *cb) {
    (void)cb;
    if (!obs_done && !obs_pending) {
        obs_pending = 1;
        obs_time = now_fs();
        schedule(cbReadOnlySynch, obs_settled, 0, NULL);
    }
    return 0;
}

static int obs_start(Callback *cb) {
    for (size_t i=0; i<OBS_COUNT; i++) {
        Observation *o = &observed[i];
        obs_resolve(o);
        /* Xezim can initialize a clock before the first value callback. */
        obs_read(o, o->previous);
        Callback watch = {.reason=cbValueChange, .call=obs_arm, .obj=o->signal};
        Handle h = vpi_register_cb(&watch);
        if (!h) fail("registering VPI observation");
        vpi_free_object(h);
    }
    obs_started = 1;
    return obs_arm(cb);
}

static int obs_end(Callback *cb) {
    (void)cb;
    /* An active-region $finish can discard the entire NBA and RO regions. */
    if (obs_pending) {
        if (tx) {
            fprintf(tx, "ZAMS_COSIM_OBS INCOMPLETE %" PRIu64 "\n", obs_time);
            fflush(tx);
        }
        fail("incomplete final VPI observation");
    }
    return 0;
}
