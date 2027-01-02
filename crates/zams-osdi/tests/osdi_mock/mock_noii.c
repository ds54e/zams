// One coherent white current drives a PSP-style internal flow equation.
#define VERSION_04
#ifdef NQS_FLICKER
#define MODEL_NAME "PSPNQS103VA"
#else
#define MODEL_NAME "PSP103_mock"
#endif
#define N 3
#define T 2
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 1
#define INST_PARAMS 1
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"DI", "SI", "flow(NOII)"};
static OsdiParamOpvar params[] = {
    PARAM("$mfactor", PARA_KIND_INST, PARA_TY_REAL),
#ifdef NQS_FLICKER
    PARAM("cigid", PARA_KIND_OPVAR, PARA_TY_REAL)
#else
    PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL)
#endif
};
static void *access_param(void *inst, void *m, uint32_t id, uint32_t flags) {
    if (id == 0) {
        if (!(flags & ACCESS_FLAG_INSTANCE)) return &((Model *)m)->r;
        if (flags & ACCESS_FLAG_SET) ((Instance *)inst)->mode = 1;
        return &((Instance *)inst)->hidden;
    }
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) {
    (void)out;
    if (!m->r) m->r = 1.;
}
static void initialize(Instance *i, Model *m) {
    if (!i->mode) i->hidden = m->r;
}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    (void)m;
    // OpenVAF scales KCL rows and native PSDs, but leaves the flow equation alone.
    double copies = i->hidden;
    double current = s->prev_solve[i->mapping[2]];
    i->f[0] = -copies * current;
    i->f[1] = copies * current;
    i->f[2] = current;
    i->g[0*N+2] = -copies;
    i->g[1*N+2] = copies;
    i->g[2*N+2] = 1.;
#ifdef THERMAL_NOII
#ifdef FLAT_FLICKER
    // The deck supplies the only conductance and both white sources are silent.
    double g = 0.;
#else
    // The independent idid source represents this two-siemens branch.
    double g = 2. * copies;
#endif
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    branch(i->f, i->g, 0, 1, g * v, g);
    // A half-unit flow diagonal doubles both projected current gains.
    i->f[2] = 0.5 * current;
    i->g[2*N+2] = 0.5;
#endif
    return 0;
}
static void noise(void *inst, void *model, double hz, double *psd) {
    (void)model; (void)hz;
    Instance *i = inst;
#if defined(THERMAL_NOII) && defined(FLAT_FLICKER)
    psd[0] = psd[1] = 0.;
    psd[2] = 1e-20 * i->hidden;
#elif defined(THERMAL_NOII)
    psd[0] = i->hidden * i->rd;
    psd[1] = 2. * psd[0];
#ifdef NQS_FLICKER
    psd[2] = psd[0] / hz;
#else
    psd[2] = -0.;
#endif
#else
    psd[0] = i->hidden;
#endif
}
#ifdef NQS_FLICKER
static void laws(void *inst, void *model, double *power, double *exponent) {
    noise(inst, model, 1., power);
#ifdef FLAT_FLICKER
    exponent[2] = 0.;
#else
    exponent[2] = 1.;
#endif
}
#endif
static void set_noise(OsdiDescriptor *d) {
#ifdef THERMAL_NOII
    static OsdiNoiseSource sources[] = {
        {"igig", {2, X}}, {"idid", {0, 1}}, {"silent", {1, 0}}
    };
#ifdef MIXED_NOISE_ROWS
    sources[0].nodes.node_2 = 0;
#endif
    static uint32_t types[] = {NOISE_TYPE_WHITE, NOISE_TYPE_WHITE, NOISE_TYPE_WHITE};
#ifdef NQS_FLICKER
    sources[2].name = "flicker";
    types[2] = NOISE_TYPE_FLICKER;
    d->load_noise_params = laws;
#endif
    d->noise_sources = sources;
    d->num_noise_src = 3;
    d->noise_source_type = types;
#else
    static OsdiNoiseSource source = {"igig", {2, X}};
    static uint32_t type = NOISE_TYPE_WHITE;
    d->noise_sources = &source;
    d->num_noise_src = 1;
    d->noise_source_type = &type;
#endif
    nodes[2].is_flow = true;
    d->load_noise = noise;
}
#define MOCK_NOISE
#include "descriptor.h"
