// Four-terminal conductance with observable model parameters for routing tests.
#define N 4
#define T 4
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 6
#define INST_PARAMS 1
#define STATES 0
#define BOUND X
#define MOS_GEOMETRY
#include "device.h"

static char *node_names[] = {"d", "g", "s", "b"};
static OsdiParamOpvar params[] = {
    PARAM("sw_et", PARA_KIND_INST, PARA_TY_INT),
    PARAM("type", PARA_KIND_MODEL, PARA_TY_INT),
    PARAM("binunit", PARA_KIND_MODEL, PARA_TY_REAL),
    {.name=(char *[]){"soa_limit", "vgs_max"}, .num_alias=1, .flags=PARA_KIND_MODEL | PARA_TY_REAL},
    PARAM("lmin", PARA_KIND_MODEL, PARA_TY_REAL),
    PARAM("lintnoi", PARA_KIND_MODEL, PARA_TY_REAL),
    PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL),
};

static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Instance *i = inst;
    Model *m = model;
    switch (id) {
        case 0: return &i->mode;
        case 1: return &m->scale;
        case 2:
            if (flags & ACCESS_FLAG_SET) m->r_given = true;
            return &m->r;
        case 3: return &m->geometry.delvto;
        case 4: return &m->geometry.w;
        case 5: return &m->geometry.l;
        case 6: return &i->op;
        default: return NULL;
    }
}

static void configure(Model *m, OsdiInitInfo *out) {
    (void)out;
    if (!m->r_given) m->r = 9;
}

static void initialize(Instance *i, Model *m) { (void)i; (void)m; }

static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *info) {
    double g = 10 + m->scale + m->r + m->geometry.delvto + m->geometry.w;
    double v = info->prev_solve[i->mapping[0]] - info->prev_solve[i->mapping[2]];
    i->op = g * v;
    branch(i->f, i->g, 0, 2, i->op, g);
    return 0;
}

#include "descriptor.h"
