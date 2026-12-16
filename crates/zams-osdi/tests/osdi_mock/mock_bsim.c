// Expose the geometry and release actually written by the SPICE adapter.
#ifndef MODEL_NAME
#define MODEL_NAME "bsim3v3"
#endif
#define N 4
#define T 4
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 5
#define INST_PARAMS 3
#define MOS_GEOMETRY
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"d", "g", "s", "b"};
static OsdiParamOpvar params[] = {
    PARAM("l", PARA_KIND_INST, PARA_TY_REAL),
    PARAM("w", PARA_KIND_INST, PARA_TY_REAL),
    PARAM("ad", PARA_KIND_INST, PARA_TY_REAL),
    PARAM("type", PARA_KIND_MODEL, PARA_TY_INT),
#ifdef REAL_VERSION
    PARAM("version", PARA_KIND_MODEL, PARA_TY_REAL),
#else
    PARAM("version", PARA_KIND_MODEL, PARA_TY_STR),
#endif
    PARAM("ids", PARA_KIND_OPVAR, PARA_TY_REAL),
};

static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Instance *i = inst;
    Model *m = model;
    Geometry *geom = flags & ACCESS_FLAG_INSTANCE ? &i->geometry : &m->geometry;
    switch (id) {
    case 0: return &geom->l;
    case 1: return &geom->w;
    case 2: return &geom->delvto;
    case 3: return &m->scale;
#ifdef REAL_VERSION
    case 4: return &m->r;
#else
    case 4: return &m->label;
#endif
    case 5: return &i->op;
    default: return NULL;
    }
}
static void configure(Model *m, OsdiInitInfo *out) { (void)m; (void)out; }
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    (void)m;
    i->op = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[2]];
    branch(i->f, i->g, 0, 2, i->op, 1.);
    return 0;
}
#include "descriptor.h"
