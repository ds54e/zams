// One biased internal node and a second independent storage row.
#define MODEL_NAME "bias"
#define N 4
#define T 2
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"p", "n", "inner", "aux"};
static OsdiParamOpvar params[] = {PARAM("bias", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) {}
static void initialize(Instance *i, Model *m) {}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    double *v = s->prev_solve;
    double p = v[i->mapping[0]], n = v[i->mapping[1]];
    double inner = v[i->mapping[2]], aux = v[i->mapping[3]];
    branch(i->q, i->c, 2, 1, (inner-n)*1e-12, 1e-12);
    // Only the speculative bias reaches 1 V. The declared 0 V
    // storage state remains a valid starting point for the global jump.
#ifdef ABORT_JUMP
    if (inner > 0.5 && (s->flags & ENABLE_LIM)) return EVAL_RET_FLAG_FATAL;
#endif
#ifdef ABORT_FLAG
    if (inner > 0.5) return ABORT_FLAG;
#endif
    branch(i->f, i->g, 2, 0, (inner-p)*1e-3, 1e-3);
#ifdef NONFINITE
    if (inner > 0.5) i->f[2] = NAN;
#endif
#ifdef THERMAL
    i->q[3] = 1e-12*aux;
    i->c[3*N+3] = 1e-12;
    i->f[3] = aux-p;
    i->g[3*N+3] = 1.;
    i->g[3*N] = -1.;
#else
    branch(i->q, i->c, 3, 1, (aux-n)*1e-12, 1e-12);
#ifdef SINGULAR
    // Static KCL depends on a pin but has no pivot in the free block.
    i->f[3] = 1e-3*(p-n);
    i->g[3*N] = 1e-3;
    i->g[3*N+1] = -1e-3;
#endif
#endif
    return 0;
}
#ifdef THERMAL
#define MOCK_NOISE
static void set_noise(OsdiDescriptor *d) {
    nodes[3].units = "K";
    nodes[3].residual_units = "W";
}
#endif
#include "descriptor.h"
