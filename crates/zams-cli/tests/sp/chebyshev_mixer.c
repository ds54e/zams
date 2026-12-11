// Four-terminal transconductance for the Spectre HBAC fixture. With a
// 1-ohm load the output is probe * T16(pump), all relative to ref.
#define MODEL_NAME "chebyshev"
#define N 4
#define T 4
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"out", "probe", "pump", "ref"};
static OsdiParamOpvar params[] = {PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    return id == 0 ? &((Instance *)inst)->op : NULL;
}
static void configure(Model *model, OsdiInitInfo *info) {}
static void initialize(Instance *instance, Model *model) {}

static uint32_t evaluate(Instance *i, Model *model, OsdiSimInfo *info) {
    double ref = info->prev_solve[i->mapping[3]];
    double probe = info->prev_solve[i->mapping[1]] - ref;
    double t = info->prev_solve[i->mapping[2]] - ref;
    double derivative = 1.;
    for (int k = 0; k < 4; ++k) {
        derivative *= 4. * t;
        t = 2. * t * t - 1.;
    }
    i->op = probe * t;
    i->f[0] = -i->op;
    i->f[3] = i->op;
    double gradient[N] = {0., t, probe * derivative, -t - probe * derivative};
    for (int k = 0; k < N; ++k) {
        i->g[k] = -gradient[k];
        i->g[3*N + k] = gradient[k];
    }
    return 0;
}
#include "descriptor.h"
