// Two series contacts around a resistive core with selectable internal taps.
#define MODEL_NAME "series"
#define T 2
#define N (T + INTERIOR)
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define BOUND X
#define STATES 0
#include "../../../zams-osdi/tests/osdi_mock/device.h"

MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_CHARGE = 1;
MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP = 1;
static char *node_names[] = {"p", "n", "i1", "i2", "i3", "i4", "i5", "i6", "i7", "i8", "i9"};
static OsdiParamOpvar params[] = {PARAM("amps", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    return id == 0 ? &((Instance *)inst)->op : NULL;
}
static void configure(Model *m, OsdiInitInfo *out) {}
static void initialize(Instance *i, Model *m) {}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    int p = 0;
    for (int k = T; k <= N; k++) {
        int n = k == N ? 1 : k;
        double g = k == T ? 1./1024. : k == N ? 1./2048. : 1./4096.;
        double v = s->prev_solve[i->mapping[p]] - s->prev_solve[i->mapping[n]];
        branch(i->f, i->g, p, n, v*g, g);
        p = n;
    }
    i->op = i->f[0];
    return 0;
}
#include "../../../zams-osdi/tests/osdi_mock/descriptor.h"
