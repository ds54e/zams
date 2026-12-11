// Conductance depends quadratically on width so the sensitivity identifies
// the geometry at which the derivative was taken.
#define MODEL_NAME "geometry_probe"
#define N 2
#define T 2
#define HAS_CHARGE 0
#define COLLAPSES 0
#ifdef GEOMETRY_SWITCH
#define PARAMS 5
#else
#define PARAMS 4
#endif
#define INST_PARAMS 4
#define MOS_GEOMETRY
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"p", "n"};
static OsdiParamOpvar params[] = {
    {.name=(char *[]){"w", "width"}, .num_alias=1, .flags=PARA_KIND_INST | PARA_TY_REAL},
    PARAM("l", PARA_KIND_INST, PARA_TY_REAL),
    PARAM("mult", PARA_KIND_INST, PARA_TY_REAL),
    PARAM("nf", PARA_KIND_INST, PARA_TY_INT),
#ifdef GEOMETRY_SWITCH
    PARAM("swgeo", PARA_KIND_MODEL, PARA_TY_INT),
#endif
    PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL),
};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Instance *i = inst;
    Model *m = model;
    bool local = flags & ACCESS_FLAG_INSTANCE;
    Geometry *geom = local ? &i->geometry : &m->geometry;
    switch (id) {
    case 0: return &geom->w;
    case 1: return &geom->l;
    case 2: return local ? &i->rd : &m->r;
    case 3: return local ? &i->mode : &m->scale;
#ifdef GEOMETRY_SWITCH
    case 4: return &m->swgeo;
#endif
    case PARAMS: return &i->op;
    default: return NULL;
    }
}
static void configure(Model *m, OsdiInitInfo *out) { (void)m; (void)out; }
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    (void)m;
    double g = i->geometry.w * i->geometry.w;
    i->op = g * (s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]]);
    branch(i->f, i->g, 0, 1, i->op, g);
    return 0;
}
#include "descriptor.h"
