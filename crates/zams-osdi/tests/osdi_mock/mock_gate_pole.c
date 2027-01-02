// A private RC driven by one white flow. Terminal charge depends on the
// private voltage even when the RC time is below the step resolution.
#define VERSION_04
#define MODEL_NAME "PSP103_mock"
#define N 4
#define T 2
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 1
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"DI", "GP", "flow(NOII)", "NOI"};
static OsdiParamOpvar params[] = {
    PARAM("swign", PARA_KIND_MODEL, PARA_TY_INT),
    PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL)
};
static void *access_param(void *inst, void *m, uint32_t id, uint32_t flags) {
    (void)flags;
    if (!id) return &((Model *)m)->scale;
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) {
    (void)out;
    m->r = m->scale ? 1e-3 : 1e40;
}
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    (void)branch;
    double draw = s->prev_solve[i->mapping[2]];
    double v = s->prev_solve[i->mapping[3]];
    i->f[2] = -draw;
    i->g[2*N+2] = -1.;
    i->f[3] = m->r*v + draw;
    i->g[3*N+3] = m->r;
    i->g[3*N+2] = 1.;
    double c[] = {1e-15, -3e-15, 0., 2e-15};
    for (int k=0;k<N;k++) {
        i->q[k] = c[k]*v;
        i->c[k*N+3] = c[k];
    }
    return 0;
}
static void noise(void *inst, void *m, double hz, double *psd) {
    (void)inst; (void)hz;
    psd[0] = 1.6e-20 * ((Model *)m)->r;
#ifdef DUPLICATE_IGIG
    psd[1] = 3e-20;
#endif
}
static void set_noise(OsdiDescriptor *d) {
    static OsdiNoiseSource sources[] = {{"igig", {2, X}}, {"igig", {0, 1}}};
    static uint32_t types[] = {NOISE_TYPE_WHITE, NOISE_TYPE_WHITE};
    d->noise_sources = sources;
#ifdef DUPLICATE_IGIG
    d->num_noise_src = 2;
#else
    d->num_noise_src = 1;
#endif
    d->noise_source_type = types;
    nodes[2].is_flow = true;
    d->load_noise = noise;
}
#define MOCK_NOISE
#include "descriptor.h"
