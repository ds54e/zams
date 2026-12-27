// Weak leakage and quadratic storage. At zero bias the tangent misses all charge.
#define MODEL_NAME "quadratic"
#define N 2
#define T 2
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 1
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "../../../zams-osdi/tests/osdi_mock/device.h"

MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_CHARGE = 1;
MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP = 1;
static char *node_names[] = {"p", "n"};
static OsdiParamOpvar params[] = {
    PARAM("qcoef", PARA_KIND_MODEL, PARA_TY_REAL),
    PARAM("q", PARA_KIND_OPVAR, PARA_TY_REAL),
};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Model *m = model;
    if (id == 0) {
        if (flags & ACCESS_FLAG_SET) m->r_given = true;
        return &m->r;
    }
    return id == 1 ? &((Instance *)inst)->op : NULL;
}
static void configure(Model *m, OsdiInitInfo *out) {
    if (!m->r_given) m->r = 0x1p-20;
}
static void initialize(Instance *i, Model *m) {}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    branch(i->f, i->g, 0, 1, 0x1p-26 * v, 0x1p-26);
    i->op = m->r * v * v;
    branch(i->q, i->c, 0, 1, i->op, 2. * m->r * v);
    return 0;
}
#include "../../../zams-osdi/tests/osdi_mock/descriptor.h"
