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
    return 0;
}
static void noise(void *inst, void *model, double hz, double *psd) {
    (void)inst; (void)model; (void)hz;
    psd[0] = 1.;
}
static void set_noise(OsdiDescriptor *d) {
    static OsdiNoiseSource source = {"igig", {2, X}};
    static uint32_t type = NOISE_TYPE_WHITE;
    nodes[2].is_flow = true;
    d->noise_sources = &source;
    d->num_noise_src = 1;
    d->noise_source_type = &type;
    d->load_noise = noise;
}
#define MOCK_NOISE
#include "descriptor.h"
