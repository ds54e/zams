// SPDX-License-Identifier: Apache-2.0
// Two private potentials driven by the same electrical port.
#define MODEL_NAME "actuator"
#define N 4
#define T 2
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 2
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"p", "n", "x", "phi"};
static OsdiParamOpvar params[] = {
    PARAM("g0", PARA_KIND_MODEL, PARA_TY_REAL),
    PARAM("fault", PARA_KIND_MODEL, PARA_TY_INT),
    PARAM("force", PARA_KIND_OPVAR, PARA_TY_REAL)
};
static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    Model *m = model;
    (void)flags;
    if (id == 0) return &m->r;
    if (id == 1) return &m->scale;
    return &((Instance *)inst)->op;
}
static void configure(Model *m, OsdiInitInfo *out) {
    if (!m->r) m->r = 2e-6;
    (void)out;
}
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }

static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *info) {
    double v[N];
    for (int k=0; k<N; ++k) v[k] = info->prev_solve[i->mapping[k]];
    double voltage = v[0]-v[1], gap = m->r-v[2], cap = 8.854e-19/gap;
    i->op = 0.5*cap*voltage*voltage/gap;
    i->f[2] = v[2]-i->op;
    i->g[2*N] = -cap*voltage/gap;
    i->g[2*N+1] = -i->g[2*N];
    i->g[2*N+2] = 1.-2.*i->op/gap;
    branch(i->q, i->c, 0, 1, cap*voltage, cap);
    i->c[2] = cap*voltage/gap;
    if (m->scale == 1) i->g[2*N+2] *= 1.01;
    if (m->scale == 2) i->c[2] *= 1.01;
    if (m->scale == 4) i->c[2] *= gap*gap/(gap*gap-1e-12);
    i->c[N+2] = -i->c[2]; // Keep even the faulty charge stamp conservative.

    // Saturating magnetic branch with a 10 nWb flux scale.
    double y = tanh(v[3]/1e-8);
    i->f[3] = 1e-3*(y-0.5*voltage);
    i->g[3*N] = -5e-4;
    i->g[3*N+1] = 5e-4;
    i->g[3*N+3] = m->scale == 3 ? 1e3 : 1e5*(1.-y*y);
    return 0;
}

static void set_noise(OsdiDescriptor *d) {
    (void)d;
    nodes[2].units = "m";
    nodes[2].residual_units = "N";
    nodes[3].units = "Wb";
}
#define MOCK_NOISE
#include "descriptor.h"
