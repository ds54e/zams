// Reuse the resistor's callbacks and typed noise metadata up to the first
// version-specific field. STRIDE selects the actual C layout.
#include <stdint.h>
#ifndef MINOR
#define MINOR 5
#endif
uint32_t OSDI_VERSION_MAJOR = 0, OSDI_VERSION_MINOR = MINOR;

#if MINOR == 6
// No further symbols. The version diagnostic must take precedence.
#elif defined(BAD_SIZE) || defined(MISSING_SIZE)
uint32_t OSDI_NUM_DESCRIPTORS = 1;
#ifdef BAD_SIZE
uint32_t OSDI_DESCRIPTOR_SIZE = BAD_SIZE;
#endif
// Size validation must precede descriptor lookup.
#else
#define CUSTOM_DESCRIPTORS
#define VERSION_04
#include "mock_resistor.c"

#ifndef FLAGS
#define FLAGS 0
#endif
#ifndef STRIDE
#define STRIDE 360
#endif

typedef struct {
    _Alignas(8) unsigned char prefix[offsetof(OsdiDescriptor, absdelay_count)];
#if STRIDE == 352
    uint32_t flags;
#elif MINOR == 4
    uint32_t absdelay_count;
    const OsdiAbsDelayInfo *absdelay_info;
#else
    uint32_t module_flags, absdelay_count;
    const void *absdelays;
#if STRIDE >= 368
    void *jacobian_values;
#endif
#if STRIDE == 400
    void (*accept)(void *, void *, OsdiSimInfo *);
    uint32_t transition_count;
    void *transitions;
    uint32_t discontinuity_offset;
#endif
#endif
} Descriptor;

_Static_assert(sizeof(Descriptor) == STRIDE, "descriptor stride");
#define COUNT (STRIDE == 360 ? 1 : 2)
uint32_t OSDI_DESCRIPTOR_SIZE = sizeof(Descriptor), OSDI_NUM_DESCRIPTORS = COUNT;
Descriptor OSDI_DESCRIPTORS[COUNT];

#if MINOR == 5
typedef struct { OsdiInitInfo base; uint32_t entity_seed; } InitInfo05;
typedef struct { OsdiSimInfo base; double dt; } SimInfo05;
_Static_assert(offsetof(InitInfo05, entity_seed) == 16, "entity_seed offset");
_Static_assert(offsetof(SimInfo05, dt) == 72, "dt offset");

static void setup_model05(void *h, void *m, OsdiSimParas *p, OsdiInitInfo *out) {
    InitInfo05 *res = (InitInfo05 *)out;
    if (res->entity_seed != 0) res->base.flags = EVAL_RET_FLAG_FATAL;
    else setup_model(h, m, p, out);
}

static void setup_instance05(void *h, void *i, void *m, double temp, uint32_t nt,
                             OsdiSimParas *p, OsdiInitInfo *out) {
    InitInfo05 *res = (InitInfo05 *)out;
    if (res->entity_seed != 0) res->base.flags = EVAL_RET_FLAG_FATAL;
    else setup_instance(h, i, m, temp, nt, p, out);
}

static uint32_t eval05(void *h, void *i, void *m, OsdiSimInfo *s) {
    SimInfo05 *info = (SimInfo05 *)s;
    if (info->dt != 0.0) return EVAL_RET_FLAG_FATAL;
    return eval(h, i, m, s);
}
#elif STRIDE == 352
static uint32_t eval_late(void *h, void *i, void *m, OsdiSimInfo *s) {
    uint32_t status = eval(h, i, m, s);
    if (s->abstime > 2e-9) {
        Instance *inst = i;
        inst->f[0] += 0.001;
        inst->f[1] -= 0.001;
    }
    return status;
}
#endif

__attribute__((constructor)) static void init_compat(void) {
    OsdiDescriptor d = make_descriptor();
#if MINOR == 5
    d.setup_model = setup_model05;
    d.setup_instance = setup_instance05;
    d.eval = eval05;
#ifdef TABLE_NOISE
    d.noise_source_type[1] = NOISE_TYPE_TABLE;
#endif
#ifdef NO_NOISE
    d.num_noise_src = 0;
    d.noise_sources = NULL;
    d.noise_source_type = NULL;
    d.load_noise = NULL;
#endif
#endif
    for (size_t k = 0; k < COUNT; ++k) {
        Descriptor *row = &OSDI_DESCRIPTORS[k];
        if (k) d.name = "resistor_2";
#if STRIDE == 400
        row->discontinuity_offset = UINT32_MAX;
#endif
        // Put feature declarations on the last descriptor to catch skipped rows.
        if (k == COUNT - 1) {
#if STRIDE == 352
            row->flags = FLAGS;
            d.eval = eval_late;
#elif MINOR == 5
            row->module_flags = FLAGS;
#endif
#ifdef ABSDELAY
            row->absdelay_count = 1;
#endif
#ifdef TRANSITION
            row->transition_count = 1;
#endif
#ifdef DISCONTINUITY
            row->discontinuity_offset = 0;
#endif
        }
        memcpy(row->prefix, &d, sizeof(row->prefix));
    }
}
#endif
