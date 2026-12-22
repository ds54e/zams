// A 1 kOhm resistor. Named variants probe the host's descriptor policy.
#ifndef MODEL_NAME
#define MODEL_NAME "resistor"
#define DEFAULT_TNOM 25.
#else
#define DEFAULT_TNOM 27.
#endif
#define N 2
#define T 2
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 1
#define INST_PARAMS 0
#define BOUND X
#define STATES 0
#define setup_instance(...) base_setup_instance(__VA_ARGS__)
#include "../../../zams-osdi/tests/osdi_mock/device.h"
#undef setup_instance

// This resistor has no storage, even though the common mock descriptor
// supplies reactive residual slots for all models.
MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_CHARGE = 1;
MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP = 1;

static char *node_names[] = {"p", "n"};
static OsdiParamOpvar params[] = {
    {.name=(char *[]){"tnom", "tref", "tr"}, .num_alias=2,
     .flags=PARA_KIND_MODEL | PARA_TY_REAL},
    PARAM("given", PARA_KIND_OPVAR, PARA_TY_REAL),
};

// Use the common mock's real parameter and given bit for TNOM.
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Model *m = model;
    if (id == 0) {
        if (flags & ACCESS_FLAG_SET) m->r_given = true;
        return &m->r;
    }
    return id == 1 ? &((Instance *)inst)->op : NULL;
}
static void configure(Model *m, OsdiInitInfo *out) {
    if (!m->r_given) m->r = DEFAULT_TNOM;
}
static void initialize(Instance *i, Model *m) {
    i->op = m->r_given;
}
static void setup_instance(void *h, void *inst, void *model, double temp,
                           uint32_t nt, OsdiSimParas *p, OsdiInitInfo *out) {
    base_setup_instance(h, inst, model, temp, nt, p, out);
    ((Instance *)inst)->rd = 1000. * (1. + 0.004 * (temp - 273.15 - ((Model *)model)->r));
}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    branch(i->f, i->g, 0, 1, v / i->rd, 1. / i->rd);
    return 0;
}
#include "../../../zams-osdi/tests/osdi_mock/descriptor.h"
