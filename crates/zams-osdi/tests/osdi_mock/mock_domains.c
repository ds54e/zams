// Electrical charge, heat storage and an internal noise drive in one descriptor.
#define MODEL_NAME "domains"
#define N 6
#define T 3
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 2
#define INST_PARAMS 1
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"t", "n", "theta", "gi", "branch", "aux"};
static OsdiParamOpvar params[] = {
    PARAM("fault", PARA_KIND_INST, PARA_TY_INT),
    PARAM("cth0", PARA_KIND_MODEL, PARA_TY_REAL),
    PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL),
};

static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Instance *i = inst;
    if (id == 0) {
        if (flags & ACCESS_FLAG_INSTANCE) return &i->mode;
        return &((Model *)model)->scale;
    }
    if (id == 1) {
        Model *m = model;
        if (flags & ACCESS_FLAG_SET) m->r_given = true;
        return &m->r;
    }
    return &i->op;
}
static void configure(Model *m, OsdiInitInfo *out) { if (!m->r_given) m->r = 1e-13; (void)out; }
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }

static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *info) {
    (void)m;
    double *v = info->prev_solve;
    branch(i->f, i->g, 0, 1, v[i->mapping[0]] - v[i->mapping[1]], 1.0);

    // Balanced dQ/dT, plus independent thermal storage.
    double theta = v[i->mapping[2]];
    // Mode 8 stores CTH0 * theta^2 / 2, with a zero slope at zero bias.
    const double storage = i->mode == 8 ? m->r * theta : m->r;
    double forward = 3e-14;
    double back = -forward;
    if (i->mode == 1 && (info->flags & ENABLE_LIM)) {
        // Only the limited path is faulty. Including heat would make its sum zero.
        forward = -storage;
        back = 0.;
    }
    i->q[0] = forward * theta;
    i->q[1] = back * theta;
    i->q[2] = storage * theta * (i->mode == 8 ? 0.5 : 1.);
    i->c[0*N+2] = forward;
    i->c[1*N+2] = back;
    i->c[2*N+2] = storage;
    if (i->mode == 4 || (i->mode == 5 && (info->flags & ENABLE_LIM))) {
        i->q[0] += storage * v[i->mapping[3]];
        i->c[0*N+3] = storage;
    }
    // An incorrect off-diagonal flow stamp with a matching frozen RHS.
    if (i->mode == 6) i->c[5*N+4] = 0.5;
    // These transfers exist only in the linearized noise system.
    i->g[5*N+5] = i->mode == 2 ? 0. : 1.;
    i->g[0*N+5] = -1.;
    i->c[0*N+5] = i->mode == 7 ? 0. : 0.25;
    i->c[1*N+5] = -0.25;
    i->c[5*N+5] = i->mode == 3 ? 0. : 0.5;
    return 0;
}
// Independent frozen RHS for the resistive and reactive transfers.
static void domains_dc(void *inst, void *m, double *dst, double *v) {
    (void)m;
    Instance *i = inst;
    const uint32_t *pin = i->mapping;
    double branch = v[pin[0]] - v[pin[1]];
    dst[pin[0]] += branch - i->f[0] - v[pin[5]];
    dst[pin[1]] -= branch + i->f[1];
    dst[pin[5]] += v[pin[5]];
}
static void domains_tran(void *inst, void *m, double *dst, double *v, double alpha) {
    Instance *i = inst;
    const uint32_t *pin = i->mapping;
    domains_dc(inst, m, dst, v);
    for (size_t row=0; row<3; row++)
        dst[pin[row]] += alpha * i->c[row*N+2] * v[pin[2]];
    dst[pin[0]] += alpha * 0.25 * v[pin[5]];
    dst[pin[1]] -= alpha * 0.25 * v[pin[5]];
    dst[pin[5]] += alpha * 0.5 * v[pin[5]];
    if (i->mode == 6) dst[pin[5]] += alpha * 0.5 * v[pin[4]];
}
static void noise(void *i, void *m, double hz, double *psd, double *log_psd) {
    (void)i; (void)m; (void)hz;
    psd[0] = psd[1] = 1.;
    log_psd[0] = log_psd[1] = 0.;
}
static void set_noise(OsdiDescriptor *d) {
    static OsdiNoiseSource src[] = {{"drive", {5, X}}, {"branch", {4, X}}};
#ifdef ELECTRICAL_PORT_NAMES
    nodes[0].name = "dt";
    nodes[1].name = "Tnode";
#endif
    nodes[2].units = "K";
    nodes[2].residual_units = "W";
    nodes[4].is_flow = true;
    nodes[5].resist_residual_off = nodes[5].react_residual_off = X;
    d->load_spice_rhs_dc = domains_dc;
    d->load_spice_rhs_tran = domains_tran;
    d->noise_sources = src;
    d->num_noise_src = 2;
    d->load_noise = noise;
}
#define MOCK_NOISE
#include "descriptor.h"
