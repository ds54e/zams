// Reuse the resistor's callbacks and typed noise metadata up to the first
// version-specific field. STRIDE selects the actual C layout.
#include <stdint.h>
#include "exports.h"
#ifndef MINOR
#define MINOR 5
#endif
MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR = 0, OSDI_VERSION_MINOR = MINOR;

#if MINOR == 6
// No further symbols. The version diagnostic must take precedence.
#elif defined(EMPTY_ARRAY)
MOCK_EXPORT uint32_t OSDI_NUM_DESCRIPTORS = 0;
#elif defined(BAD_SIZE) || defined(MISSING_SIZE)
MOCK_EXPORT uint32_t OSDI_NUM_DESCRIPTORS = 1;
#ifdef BAD_SIZE
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE = BAD_SIZE;
#endif
// Size validation must precede descriptor lookup.
#else
#define CUSTOM_DESCRIPTORS
#ifdef THERMAL_NOII
#include "mock_noii.c"
#else
#define VERSION_04
#include "mock_resistor.c"
#endif

#ifndef FLAGS
#define FLAGS 0
#endif
#ifndef STRIDE
#define STRIDE 360
#endif

// Some Windows headers expand offsetof to a pointer expression. Use an
// integer constant for the array bound so it stays a fixed-size member.
enum { PREFIX_SIZE = offsetof(OsdiDescriptor, absdelay_count) };
typedef struct {
    _Alignas(8) unsigned char prefix[PREFIX_SIZE];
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
#if STRIDE == 376
    void (*accept)(void *, void *);
#elif STRIDE == 400
    void (*accept)(void *, void *, OsdiSimInfo *);
    uint32_t transition_count;
    void *transitions;
    uint32_t discontinuity_offset;
#endif
#endif
} Descriptor;

_Static_assert(sizeof(Descriptor) == STRIDE, "descriptor stride");
#define COUNT (STRIDE == 360 ? 1 : 2)
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE = sizeof(Descriptor), OSDI_NUM_DESCRIPTORS = COUNT;
MOCK_EXPORT Descriptor OSDI_DESCRIPTORS[COUNT];

#if MINOR == 5
typedef struct { OsdiInitInfo base; uint32_t entity_seed; } InitInfo05;
typedef struct { OsdiSimInfo base; double dt; } SimInfo05;
_Static_assert(offsetof(InitInfo05, entity_seed) == 16, "entity_seed offset");
_Static_assert(offsetof(SimInfo05, dt) == 72, "dt offset");

#ifdef OP_INFO
// Only the last descriptor advertises these outputs. Keep the resistor's
// parameter IDs and callbacks for the first three entries.
static OsdiParamOpvar outputs[PARAMS + 3] = {
    [PARAMS] = {.name=(char *[]){"Current", "Ibranch"}, .num_alias=1,
                .flags=PARA_KIND_OPVAR | PARA_TY_REAL, .units="A",
                .description="Current from p to n"},
    PARAM("mode", PARA_KIND_OPVAR, PARA_TY_INT),
    PARAM("noise_only", PARA_KIND_OPVAR, PARA_TY_REAL),
};
static void *access_outputs(void *i, void *m, uint32_t id, uint32_t flags) {
    if (id == PARAMS + 1) return &((Instance *)i)->mode;
    if (id == PARAMS + 2) return &((Instance *)i)->bound;
    return access_param(i, m, id, flags);
}
#endif

static void setup_model05(void *h, void *m, OsdiSimParas *p, OsdiInitInfo *out) {
    InitInfo05 *res = (InitInfo05 *)out;
    if (res->entity_seed != 0) res->base.flags = EVAL_RET_FLAG_FATAL;
    else setup_model(h, m, p, out);
}

static void setup_instance05(void *h, void *i, void *m, double temp, uint32_t nt,
                             OsdiSimParas *p, OsdiInitInfo *out) {
    InitInfo05 *res = (InitInfo05 *)out;
    setup_instance(h, i, m, temp, nt, p, out);
#ifdef SIGMA_PROBE
    Instance *inst = i;
    inst->rd = inst->hidden * res->entity_seed;
#elif defined(SEED_PROBE)
    ((Instance *)i)->rd = res->entity_seed;
#else
    (void)res;
#endif
#ifdef TERMINAL_SHORT
    ((Instance *)i)->collapsed = ((Model *)m)->scale == 2;
#endif
#ifdef THERMAL_NOII
    ((Instance *)i)->rd = 4. * 1.380649e-23 * temp;
#endif
}

static uint32_t eval05(void *h, void *i, void *m, OsdiSimInfo *s) {
    SimInfo05 *info = (SimInfo05 *)s;
    if (!(s->flags & ANALYSIS_TRAN) && info->dt != 0.) return EVAL_RET_FLAG_FATAL;
    uint32_t result = eval(h, i, m, s);
#ifdef SEED_PROBE
    ((Instance *)i)->op = ((Instance *)i)->rd;
#endif
#ifdef OP_INFO
    ((Instance *)i)->mode = signbit(((Instance *)i)->op) ? -1 : 1;
#endif
#ifdef DIRECT_CHARGE
    Instance *inst = i;
    double cap = ((Model *)m)->setup_gmin;
    double bias = s->prev_solve[inst->mapping[0]] - s->prev_solve[inst->mapping[1]];
    branch(inst->q, inst->c, 0, 1, cap*bias, cap);
#endif
    return result;
}

#ifdef STEP_PROBE
static uint32_t eval_step(void *h, void *i, void *m, OsdiSimInfo *s) {
    SimInfo05 *info = (SimInfo05 *)s;
    uint32_t result = eval05(h, i, m, s);
    if (s->flags & ANALYSIS_TRAN) {
        Instance *inst = i;
        // A failed trial must leave neither private state nor a pending accept.
        if (info->dt > 0.25) {
            inst->hidden = -100.;
            return EVAL_RET_FLAG_FATAL;
        }
        inst->rd = info->dt;
        double offset = (inst->hidden + info->dt) / ((Model *)m)->r;
        inst->f[0] -= offset;
        inst->f[1] += offset;
#ifdef ACCEPT_STATE
        s->next_state[0] = s->prev_state[0] + info->dt;
#endif
    }
    return result;
}
#endif

#ifdef ACCEPT_PROBE
#if STRIDE == 376
static void accept05(void *i, void *m) {
    (void)m;
    ((Instance *)i)->hidden += 1.;
}
#else
static void accept05(void *i, void *m, OsdiSimInfo *s) {
    (void)m;
    Instance *inst = i;
    double dt = ((SimInfo05 *)s)->dt;
    if (dt != inst->rd || dt <= 0. || !(s->flags & ANALYSIS_TRAN) ||
        s->abstime <= 0. || !s->paras.names || !s->prev_solve) {
        inst->hidden = -100.;
        return;
    }
#ifdef ACCEPT_STATE
    if (s->next_state[0] != s->prev_state[0] + dt) inst->hidden = -100.;
    s->next_state[0] += 1.;
#endif
    inst->hidden += 1.;
}
#endif
#endif

#ifdef DIRECT_VALUES
typedef struct {
    uint32_t resist_flags, react_flags, resist_off, react_off;
} JacobianValue;
static JacobianValue values[NN];
static void set_values(Descriptor *row, OsdiDescriptor *d) {
    for (size_t k = 0; k < NN; ++k) {
        values[k] = (JacobianValue){PARA_KIND_INST, 0, OFF(g) + sizeof(double)*k, X};
#ifdef DIRECT_CHARGE
        jac[k].react_ptr_off = OFF(jq) + sizeof(double*)*k;
        jac[k].flags |= JACOBIAN_ENTRY_REACT;
        // Share constant diagonal terms in the model, read the rest from eval.
        if (k/N == k%N) {
            values[k].react_flags = PARA_KIND_MODEL;
            values[k].react_off = offsetof(Model, setup_gmin);
        } else {
            values[k].react_flags = PARA_KIND_INST;
            values[k].react_off = OFF(c) + sizeof(double)*k;
        }
#endif
    }
#ifdef BAD_VALUE_OFFSET
    values[0].resist_off = OFF(jr);
#endif
#ifdef MISSING_VALUE
    values[0].resist_off = X;
#endif
#ifdef BAD_VALUE_KIND
    values[0].resist_flags = PARA_TY_INT;
#endif
#ifdef BAD_MODEL_OFFSET
    values[0].resist_flags = PARA_KIND_MODEL;
    values[0].resist_off = sizeof(Model);
#endif
    row->jacobian_values = values;
    d->load_jacobian_resist = NULL;
    d->load_jacobian_react = NULL;
}
#endif
#elif STRIDE == 352
static uint32_t eval_late(void *h, void *i, void *m, OsdiSimInfo *s) {
    uint32_t status = eval(h, i, m, s);
    if (s->abstime > 2e-9) {
        Instance *inst = i;
        inst->op += 0.001;
        inst->f[0] += 0.001;
        inst->f[1] -= 0.001;
    }
    return status;
}
#endif

#ifdef THERMAL_REFS
MOCK_EXPORT uint32_t OSDI_NATURES_LEN = 2, OSDI_DISCIPLINES_LEN = 1;
MOCK_EXPORT OsdiNature OSDI_NATURES[] = {{.name="Voltage"}, {.name="Temperature"}};
MOCK_EXPORT OsdiDiscipline OSDI_DISCIPLINES[] = {{.name="thermal"}};
#ifdef DIRECT_NATURE
static OsdiNatureRef refs[] = {{NATREF_NATURE,1}, {NATREF_NATURE,0}};
#else
static OsdiNatureRef refs[] = {{NATREF_DISCIPLINE_POTENTIAL,0}, {NATREF_NATURE,0}};
#endif
#endif
#ifdef CONTRACT
#include "contract.h"
#endif
MOCK_INIT(init_compat) {
    OsdiDescriptor d = make_descriptor();
#if MINOR == 5
#ifdef THERMAL_REFS
    d.unknown_nature = refs;
#endif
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
#ifdef DUPLICATE_MODEL
        if (k) d.name = "ReSiStOr";
#else
        if (k) d.name = "resistor_2";
#endif
#if STRIDE == 400
        row->discontinuity_offset = UINT32_MAX;
#endif
        // Put feature declarations on the last descriptor to catch skipped rows.
        if (k == COUNT - 1) {
#ifdef MISSING_NOISE_CALLBACK
            d.load_noise = NULL;
#endif
#if STRIDE == 352
            row->flags = FLAGS;
            d.eval = eval_late;
#elif MINOR == 5
            row->module_flags = FLAGS;
#ifdef CONTRACT
            contract_descriptor(row, &d);
#endif
#ifdef OP_INFO
            memcpy(outputs, params, PARAMS * sizeof(*params));
            outputs[PARAMS + 1].units = " \t";
            outputs[PARAMS + 1].description = "\xff";
            d.param_opvar = outputs;
            d.num_opvars = 3;
            d.access = access_outputs;
#ifdef BAD_ALIAS_COUNT
            outputs[PARAMS].num_alias = UINT32_MAX;
#elif defined(BAD_OP_COUNT)
            d.num_opvars = UINT32_MAX;
#elif defined(BAD_ALIAS_NAME)
            outputs[PARAMS].name[1] = NULL;
#endif
#endif
#ifdef TERMINAL_SHORT
            d.num_collapsible = 1;
#ifdef BAD_FIRST_PIN
            pairs[0].node_1 = X;
#elif defined(NULL_PAIRS)
            d.collapsible = NULL;
#elif defined(OVERLAP_FLAGS)
            d.collapsed_offset = d.node_mapping_offset;
#endif
#endif
#ifdef STEP_PROBE
            d.eval = eval_step;
#endif
#ifdef ACCEPT_PROBE
            row->accept = accept05;
#endif
#ifdef ACCEPT_STATE
            d.num_states = 1;
#endif
#ifdef DIRECT_VALUES
            set_values(row, &d);
#endif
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
