// Conductance depends quadratically on width so the sensitivity identifies
// the geometry at which the derivative was taken.
#ifdef TRANSIENT_GIVEN
#define CONVERTED_DEFAULT
#define WIDTH_NAME "delvto"
#define GAIN_NAME "vth0"
#else
#define WIDTH_NAME "w"
#define GAIN_NAME "gain"
#endif
#define MODEL_NAME "geometry_probe"
#define N 2
#define T 2
#if defined(GEOMETRY_ALIAS) || defined(GEOMETRY_BATCH) || defined(CONVERTED_DEFAULT)
#define HAS_CHARGE 1
#else
#define HAS_CHARGE 0
#endif
#define COLLAPSES 0
#if defined(GEOMETRY_SWITCH) || defined(CONVERTED_DEFAULT)
#define PARAMS 5
#else
#define PARAMS 4
#endif
#define INST_PARAMS 4
#define MOS_GEOMETRY
#define STATES 0
#define BOUND X
#include "device.h"

#ifdef GEOMETRY_BATCH
#include <stdatomic.h>
// Count native transient evaluations across nominal workers and stencil arenas.
static _Atomic unsigned evaluations;
#define PROBE_OPVAR "evaluations"
#else
#define PROBE_OPVAR "current"
#endif
static char *node_names[] = {"p", "n"};
static OsdiParamOpvar params[] = {
    {.name=(char *[]){WIDTH_NAME, "width"}, .num_alias=1, .flags=PARA_KIND_INST | PARA_TY_REAL},
    PARAM("l", PARA_KIND_INST, PARA_TY_REAL),
    PARAM("mult", PARA_KIND_INST, PARA_TY_REAL),
    PARAM("nf", PARA_KIND_INST, PARA_TY_INT),
#ifdef GEOMETRY_SWITCH
    PARAM("swgeo", PARA_KIND_MODEL, PARA_TY_INT),
#elif defined(CONVERTED_DEFAULT)
    PARAM(GAIN_NAME, PARA_KIND_MODEL, PARA_TY_REAL),
#endif
    PARAM(PROBE_OPVAR, PARA_KIND_OPVAR, PARA_TY_REAL),
};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Instance *i = inst;
    Model *m = model;
    bool local = flags & ACCESS_FLAG_INSTANCE;
    Geometry *geom = local ? &i->geometry : &m->geometry;
    switch (id) {
    case 0:
        if (flags & ACCESS_FLAG_SET) geom->w_given = true;
        return &geom->w;
    case 1: return &geom->l;
    case 2: return local ? &i->rd : &m->r;
    case 3: return local ? &i->mode : &m->scale;
#ifdef GEOMETRY_SWITCH
    case 4: return &m->swgeo;
#elif defined(CONVERTED_DEFAULT)
    case 4:
        if (flags & ACCESS_FLAG_SET) m->r_given = true;
        return &m->r;
#endif
    case PARAMS: return &i->op;
    default: return NULL;
    }
}
static void configure(Model *m, OsdiInitInfo *out) {
    (void)m; (void)out;
#ifdef CONVERTED_DEFAULT
    m->r = 10. * (m->r_given ? m->r : 2.);
#endif
}
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    (void)m;
#ifdef CONVERTED_DEFAULT
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    double g = m->r * m->r;
    double c = i->geometry.w_given ? 1. + i->geometry.w : 2.;
#ifdef TRANSIENT_GIVEN
    // The given-dependent charge law is invisible to DC and at t=0.
    if (!(s->flags & ANALYSIS_TRAN) || s->abstime == 0.) c = 2.;
#endif
    branch(i->f, i->g, 0, 1, g*v, g);
    branch(i->q, i->c, 0, 1, c*v, c);
#elif defined(GEOMETRY_ALIAS)
    // T_n(cos(theta)) = cos(n theta). At w=l=1 both laws and
    // their voltage Jacobians vanish, but their geometry partials persist.
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    double a = 1., b = v, da = 0., db = 1.;
    for (int n = 2; n <= 16; ++n) {
        double c = 2.*v*b - a, dc = 2.*(b + v*db) - da;
        a = b; da = db; b = c; db = dc;
    }
    double w = i->geometry.w - 1., l = i->geometry.l - 1.;
    branch(i->f, i->g, 0, 1, w*(1.+b), w*db);
    branch(i->q, i->c, 0, 1, l*a, l*da);
#elif defined(GEOMETRY_BATCH)
    if (s->flags & ANALYSIS_TRAN)
        atomic_fetch_add_explicit(&evaluations, 1, memory_order_relaxed);
    i->op = atomic_load_explicit(&evaluations, memory_order_relaxed);
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    double w = i->geometry.w, l = i->geometry.l;
    double g = w*w*w + l, c = l*l*l + w;
    branch(i->f, i->g, 0, 1, g*v*(1.+v), g*(1.+2.*v));
    branch(i->q, i->c, 0, 1, c*v*(1.-v), c*(1.-2.*v));
#else
    double g = i->geometry.w * i->geometry.w;
    i->op = g * (s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]]);
    branch(i->f, i->g, 0, 1, i->op, g);
#endif
    return 0;
}
#include "descriptor.h"
