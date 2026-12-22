// An electrical terminal and an internal equation both have excess-phase
// names. Only the internal equation can store unbalanced charge.
#define N 5
#define T 4
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 1
#define INST_PARAMS 1
#define STATES 0
#define BOUND X
#include "../../../zams-osdi/tests/osdi_mock/device.h"

MOCK_EXPORT OsdiLimFunction OSDI_LIM_TABLE[] = {{"limitlog", 1, NULL}};
MOCK_EXPORT uint32_t OSDI_LIM_TABLE_LEN = 1;
typedef double (*LimitLog)(bool, bool *, double, double, double);

static char *node_names[] = {"xf1", "b", "e", "s", "xf2"};
static OsdiParamOpvar params[] = {
    PARAM("fault", PARA_KIND_INST, PARA_TY_INT),
    PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL),
};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Instance *i = inst;
    if (id == 0) {
        if (flags & ACCESS_FLAG_INSTANCE) return &i->mode;
        return &((Model *)model)->scale;
    }
    return &i->op;
}
static void configure(Model *m, OsdiInitInfo *out) {}
static void initialize(Instance *i, Model *m) {}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *info) {
    bool check = false;
    LimitLog limit = (LimitLog)OSDI_LIM_TABLE[0].func_ptr;
    if (!limit || limit(false, &check, 150., 50., 10.) != 61. || !check)
        return EVAL_RET_FLAG_FATAL;
    double v = info->prev_solve[i->mapping[4]];
    i->f[4] = v;
    i->g[4*N+4] = 1.;
    i->q[4] = 1e-13*v;
    i->c[4*N+4] = 1e-13;
    if (i->mode) {
        i->q[0] = -1e-13*v;
        i->c[4] = -1e-13;
    }
    return 0;
}
#include "../../../zams-osdi/tests/osdi_mock/descriptor.h"
