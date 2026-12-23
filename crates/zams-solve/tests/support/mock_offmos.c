// Off-state MOS switch with nonlinear gate overlap and weak drain leakage.
#define MODEL_NAME "offmos"
#define N 4
#define T 4
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "../../../zams-osdi/tests/osdi_mock/device.h"

MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_CHARGE = 1;
MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP = 1;
static char *node_names[] = {"d","g","s","b"};
static OsdiParamOpvar params[] = {PARAM("q", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) {}
static void initialize(Instance *i, Model *m) {}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    double d = s->prev_solve[i->mapping[0]];
    double g = s->prev_solve[i->mapping[1]];
    double src = s->prev_solve[i->mapping[2]];
    double u = fmax(0., g - src - 0.45);
    double gm = u > 0. ? 1e-3 * (d - src) : 0.;
    double gd = 1e-10 + 1e-3 * u;
    branch(i->f, i->g, 0, 2, gd * (d - src), gd);
    i->g[1] += gm;
    i->g[2] -= gm;
    i->g[2*N+1] -= gm;
    i->g[2*N+2] += gm;
    double v = g - d;
    i->op = 1e-14 * v * (1. + v);
    branch(i->q, i->c, 1, 0, i->op, 1e-14 * (1. + 2. * v));
    return 0;
}
#include "../../../zams-osdi/tests/osdi_mock/descriptor.h"
