// Expose the geometry and release actually written by the SPICE adapter.
#ifndef MODEL_NAME
#define MODEL_NAME "bsim3v3"
#endif
#define N 4
#define T 4
#if defined(BSIM3_CHARGE) || defined(VX_CHARGE)
#define HAS_CHARGE 1
#else
#define HAS_CHARGE 0
#endif
#define COLLAPSES 0
#define PARAMS 5
#define INST_PARAMS 3
#define MOS_GEOMETRY
#define STATES 0
#define BOUND X
#include "device.h"

#ifdef VX_CHARGE
MOCK_EXPORT uint32_t ZAMS_OSDI_STATELESS_INSTANCE = 1;
MOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP = 1;
#endif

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
#ifdef CUTOFF_GMIN
    branch(i->f, i->g, 0, 2, CUTOFF_GMIN * i->op, CUTOFF_GMIN);
#else
    branch(i->f, i->g, 0, 2, i->op, 1.);
#endif
#ifdef VX_CHARGE
    // Smooth MOS capacitor with a nonlinear gate-to-bulk charge in fC.
    double v = s->prev_solve[i->mapping[1]] - s->prev_solve[i->mapping[3]];
    branch(i->q, i->c, 1, 3, 1e-15 * v * (4. + v*v), 1e-15 * (4. + 3.*v*v));
#endif
#ifdef BSIM3_CHARGE
    // Analytic probe of BSIM3 qualification at the Vbs = 0 branch change.
    // Q is continuous, but its slope at equality belongs to the forward side.
    double vg = s->prev_solve[i->mapping[1]];
    double vs = s->prev_solve[i->mapping[2]];
    double vbs = s->prev_solve[i->mapping[3]] - vs;
#ifdef SMALL_BULK_KINK
    // A small change in slope on a standing charge. At Vbs=0 the
    // positive source-voltage perturbation follows the stamped branch.
    double cbs = vbs <= 0. ? 2.35e-17 : 2.38e-17;
    double cgs = 3e-16;
    branch(i->q, i->c, 3, 2, -1.3e-14, 0.);
#else
    double cbs = (m->scale < 0 ? -vbs : vbs) < 0 ? 2e-12 : 4e-12;
    double cgs = 3e-12;
#endif
    branch(i->q, i->c, 1, 0, 1e-12 * (vg - s->prev_solve[i->mapping[0]]), 1e-12);
    branch(i->q, i->c, 1, 2, cgs * (vg - vs), cgs);
    branch(i->q, i->c, 3, 2, cbs * vbs, cbs);
#ifdef CGS_SCALE
    // Corrupt only the source column at the kink. Keep Q exact and
    // balance the gate error on the source row so only the FD can catch it.
    if (vbs == 0.) {
        i->c[1*N+2] = -cgs * CGS_SCALE;
        i->c[2*N+2] += cgs * (CGS_SCALE - 1.);
    }
#endif
#ifdef UNBALANCED_SOURCE
    if (vbs == 0.) i->c[2*N+2] += 2e-18;
#endif
#ifdef DROP_BULK_TANGENT
    // Still conservative, but neither one-sided derivative vanishes.
    if (vbs == 0.) branch(i->q, i->c, 3, 2, 0., -cbs);
#endif
#ifdef EXTRA_BULK_CHARGE
    if (vbs == 0.) i->q[3] += 1e-14;
#endif
#ifdef EXTRA_BULK_CAP
    if (vbs == 0.) i->c[3*N+3] += 1e-14;
#endif
#endif
    return 0;
}
#ifdef VERSION_04
// Analytic probes of the adapter inputs.
// The unit D-S conductance has Johnson noise. Give its 1/f source an
// inverse-area law so incorrect geometry or TNOM is visible in the PSD.
static void setup_noisy(void *h, void *inst, void *model, double temp, uint32_t nt,
                        OsdiSimParas *p, OsdiInitInfo *out) {
    setup_instance(h, inst, model, temp, nt, p, out);
    if (out->flags) return;
    Instance *i = inst;
    double area = i->geometry.l * i->geometry.w;
    double nominal = 0.;
    for (size_t k = 0; p->names[k]; ++k)
        if (!strcmp(p->names[k], "tnom")) nominal = p->vals[k] + 273.15;
    if (!(nominal > 0.)) {
        out->flags = EVAL_RET_FLAG_FATAL;
        return;
    }
    i->bound = 4. * 1.380649e-23 * temp;
    // An unsized instance has no flicker contribution.
    i->rd = area > 0. ? 1e-30 * (temp / nominal) / area : 0.;
}
static void load_noise(void *inst, void *model, double freq, double *dst) {
    (void)model;
    Instance *i = inst;
    dst[0] = i->bound;
    dst[1] = i->rd / freq;
}
static void set_noise(OsdiDescriptor *d) {
    static OsdiNoiseSource sources[] = {{"thermal", {0, 2}}, {"flicker", {0, 2}}};
    static uint32_t types[] = {NOISE_TYPE_WHITE, NOISE_TYPE_FLICKER};
    d->setup_instance = setup_noisy;
    d->noise_sources = sources;
    d->num_noise_src = 2;
    d->noise_source_type = types;
    d->load_noise = load_noise;
}
#define MOCK_NOISE
#endif
#include "descriptor.h"
