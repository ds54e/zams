// Exercise simulator inputs and error returns using Part A's mock ABI plumbing.
#define MODEL_NAME "control_probe"
#define N 2
#define T 2
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 1
#define INST_PARAMS 1
#define STATES 0
#define BOUND OFF(bound)
#include "device.h"

static char *node_names[] = {"p", "n"};
static OsdiParamOpvar params[] = {
    PARAM("size", PARA_KIND_INST, PARA_TY_REAL),
    PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL),
};
static void *access_param(void *inst, void *m, uint32_t id, uint32_t flags) {
    if (id == 0)
        return flags & ACCESS_FLAG_INSTANCE ? &((Instance *)inst)->rd : &((Model *)m)->r;
    return id == 1 ? &((Instance *)inst)->op : NULL;
}
static void configure(Model *m, OsdiInitInfo *out) { (void)m; (void)out; }
static void initialize(Instance *i, Model *m) {
    (void)m;
    i->hidden = i->rd * i->rd;
}
static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    if ((s->flags & ANALYSIS_TRAN) && (s->flags & INIT_LIM))
        return EVAL_RET_FLAG_FATAL;
    if (s->abstime == 3e-12)
        return EVAL_RET_FLAG_FATAL;
    double g = s->paras.vals[0];
    if (m->setup_gmin != g)
        return EVAL_RET_FLAG_FATAL;
    i->bound = 1e-12;
    const double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    // A recoverable failure at the same bias as the size -2 fatal error.
    if (i->rd == -4.0 && v < -0.5) i->bound = 0.;
    if (s->flags & ANALYSIS_AC) {
        // Distinguish the small-signal callback from a cached DC evaluation.
        branch(i->q, i->c, 0, 1, 1e-9 * v, 1e-9);
    }
    g += 1e-3 * i->hidden;
    double cap = 2e-15 * i->hidden;
#ifdef TRANSIENT_CHARGE_ONLY
    // Exercise a compact model that suppresses storage during static analysis.
    if (s->flags & ANALYSIS_STATIC) cap = 0.;
#endif
    branch(i->q, i->c, 0, 1, cap * v, cap);
    i->op = g * v;
    if (i->rd == -3.0) {
        // Transient callbacks accumulate a bias current that persists into DC.
        if ((s->flags & ANALYSIS_TRAN) && s->abstime > 0.) i->mode++;
        i->op += 1e-5 * i->mode;
    }
    if (i->rd == -1.0 && s->prev_solve[i->mapping[0]] > 1.0)
        i->op += 0.01; // Absolute threshold, invisible to low-bias purity probes.
    if (i->rd == -2.0) {
        // Direct Newton has a singular tangent at zero. Gmin stepping tries a
        // negative voltage, while a later positive seed has a regular root.
        if (v < -0.5) return EVAL_RET_FLAG_FATAL;
        g = v > 0.1 ? 1.0 : 0.0;
        i->op = g ? v - 0.25 : 0.001;
    }
    branch(i->f, i->g, 0, 1, i->op, g);
    return 0;
}
#include "descriptor.h"
