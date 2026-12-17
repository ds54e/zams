// A replayable one-state limiter with a narrow change of slope.
#define MODEL_NAME "limiter"
#define N 2
#define T 2
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 1
#define BOUND X
#include "../../../zams-osdi/tests/osdi_mock/device.h"

MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP = 1;
MOCK_EXPORT uint32_t ZAMS_OSDI_STATELESS_INSTANCE = 1;
static char *node_names[] = {"p", "n"};
static OsdiParamOpvar params[] = {PARAM("amps", PARA_KIND_OPVAR, PARA_TY_REAL)};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) {}
static void initialize(Instance *i, Model *m) {}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    double h = 0x1p-18, x = fabs(v) / h;
    s->next_state[i->state] = v;
    bool limit = (s->flags & ENABLE_LIM) != 0;
    // A retry at either kink must see the original negative zero.
    if (limit && x == 1024.) {
        double old = s->prev_state[i->state];
        if (old != 0. || !signbit(old)) return EVAL_RET_FLAG_FATAL;
    }
    double slope = x >= 1023. ? 8. : 1.;
    i->op = x >= 1023. ? copysign((1028. + 8. * (x - 1024.)) * h, v) : v;
    branch(i->f, i->g, 0, 1, i->op, slope);
    // Decline the negative probe immediately. Reject the positive chord
    // at its following full stamp, after the limiter has advanced twice.
    return limit && (v == -1024. * h || v == 1020. * h) ? EVAL_RET_FLAG_LIM : 0;
}
#include "../../../zams-osdi/tests/osdi_mock/descriptor.h"
