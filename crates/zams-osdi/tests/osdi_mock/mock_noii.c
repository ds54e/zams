// One coherent white current drives a PSP-style internal flow equation.
#define VERSION_04
#define MODEL_NAME "PSP103_mock"
#define N 3
#define T 2
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"DI", "SI", "flow(NOII)"};
static OsdiParamOpvar params[] = {PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *m, uint32_t id, uint32_t flags) {
    (void)m; (void)id; (void)flags;
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) { (void)m; (void)out; }
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    (void)m;
    double current = s->prev_solve[i->mapping[2]];
    i->f[0] = -current;
    i->f[1] = i->f[2] = current;
    i->g[0*N+2] = -1.;
    i->g[1*N+2] = i->g[2*N+2] = 1.;
#ifdef THERMAL_NOII
    // The independent idid source represents this two-siemens branch.
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    branch(i->f, i->g, 0, 1, 2. * v, 2.);
    // A half-unit flow diagonal doubles both projected current gains.
    i->f[2] = 0.5 * current;
    i->g[2*N+2] = 0.5;
#endif
    return 0;
}
static void noise(void *inst, void *model, double hz, double *psd) {
    (void)inst; (void)model; (void)hz;
#ifdef THERMAL_NOII
    psd[0] = ((Instance *)inst)->rd;
    psd[1] = 2. * psd[0];
    psd[2] = -0.;
#else
    psd[0] = 1.;
#endif
}
static void set_noise(OsdiDescriptor *d) {
#ifdef THERMAL_NOII
    static OsdiNoiseSource sources[] = {
        {"igig", {2, X}}, {"idid", {0, 1}}, {"silent", {1, 0}}
    };
    static uint32_t types[] = {NOISE_TYPE_WHITE, NOISE_TYPE_WHITE, NOISE_TYPE_WHITE};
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
