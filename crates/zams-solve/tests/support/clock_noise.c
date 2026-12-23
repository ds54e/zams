// A structurally reactive resistor with zero charge at all operating points.
#define MODEL_NAME "clock_resistor"
#define N 2
#define T 2
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"p", "n"};
static OsdiParamOpvar params[] = {PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) {}
static void initialize(Instance *i, Model *m) {}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    i->op = v / 1024.;
    branch(i->f, i->g, 0, 1, i->op, 1. / 1024.);
    return 0;
}

static void noise_params(void *inst, void *model, double *power, double *exp) {
    power[0] = 1e-18;
#ifdef BIAS_WHITE
    double v = ((Instance *)inst)->op * 1024.;
    power[0] *= 1. + v * v;
#endif
    exp[0] = 0.;
#ifdef POWER_ALPHA
    exp[0] = POWER_ALPHA;
#endif
#ifdef BIAS_FLICKER
    double current = ((Instance *)inst)->op;
    power[1] = current * current;
    exp[1] = 1.;
#endif
}
static void noise(void *inst, void *model, double hz, double *psd) {
    double exp[2];
    noise_params(inst, model, psd, exp);
#ifdef POWER_ALPHA
    psd[0] /= pow(hz, exp[0]);
#endif
#ifdef BIAS_FLICKER
    psd[1] /= hz;
#endif
}
static void set_noise(OsdiDescriptor *d) {
    static OsdiNoiseSource src[] = {{"thermal", {0, 1}}, {"flicker", {0, 1}}};
    static uint32_t types[] = {NOISE_TYPE_WHITE, NOISE_TYPE_FLICKER};
    d->num_noise_src = 1;
#ifdef POWER_ALPHA
    types[0] = NOISE_TYPE_FLICKER;
#endif
#ifdef BIAS_FLICKER
    d->num_noise_src = 2;
#endif
    d->noise_sources = src;
    d->noise_source_type = types;
    d->load_noise = noise;
#ifndef NO_POWER_PARAMS
    d->load_noise_params = noise_params;
#endif
}
#define MOCK_NOISE
#include "descriptor.h"
