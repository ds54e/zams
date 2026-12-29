// Four-terminal transconductor with a control on pin 1, like a MOS gate.
#define MODEL_NAME "vccs"
#define N 4
#define T 4
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"out", "in", "return", "ref"};
static OsdiParamOpvar params[] = {PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *m, uint32_t id, uint32_t flags) {
    (void)m; (void)id; (void)flags;
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) { (void)m; (void)out; }
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    (void)m;
    const double gm = 1e-6;
    i->op = gm * (s->prev_solve[i->mapping[1]] - s->prev_solve[i->mapping[3]]);
    branch(i->f, i->g, 0, 2, i->op, 0.);
    i->g[1] = i->g[2*N+3] = gm;
    i->g[3] = i->g[2*N+1] = -gm;
    return 0;
}
#include "descriptor.h"
