// SPDX-License-Identifier: Apache-2.0
// OSDI 0.4 adapter for the UC Berkeley BSIM Research Group's BSIM3.
#include "shim.h"

enum { N = 6, NJ = 22 };
typedef struct {
    IFvalue value[NP];
    bool given[NP];
    BSIM3model model;
} Card;

typedef struct {
    IFvalue value[NI];
    bool given[NI], collapse[2];
    BSIM3model model;
    BSIM3instance device;
    struct bsim3SizeDependParam size;
    double temperature, state[BSIM3numStates], op[NO];
    uint32_t map[N];
    double f[N], q[N], jac[NJ][2], *jr[NJ], *jq[NJ];
} Device;

#define OFF(field) offsetof(Device,field)
enum {
#define BIND(ptr,r,c) J_##ptr,
#include "bindings.h"
};
#undef BIND
static OsdiJacobianEntry entries[NJ] = {
#define BIND(ptr,r,c) {{r,c}, OFF(jq[J_##ptr]), JACOBIAN_ENTRY_RESIST|JACOBIAN_ENTRY_REACT},
#include "bindings.h"
#undef BIND
};

// Zams may clone or relocate a configured device. Rebind every retained
// pointer before using the per-instance temperature and size data.
static void bind_device(Device *x) {
    x->model.gen.GENinstances = &x->device;
    x->device.gen.GENmodPtr = &x->model;
    x->device.pParam = &x->size;
    x->model.pSizeDependParamKnot = &x->size;
#define BIND(ptr,r,c) x->device.ptr = x->jac[J_##ptr];
#include "bindings.h"
#undef BIND
}

static void *access_param(void *inst, void *card, uint32_t id, uint32_t flags) {
    Device *x = inst;
    Card *m = card;
    // Expose the signed rows used by load_q, including the source row
    // absent from the native ask table. D and S charge lives on di and si.
    if (id >= NP+NO) {
        static const int row[] = {4, 1, 5, 3};
        return x && id < NP+NO+4 ? &x->q[row[id-NP-NO]] : NULL;
    }
    if (id >= NP) return x && id < NP+NO ? &x->op[id-NP] : NULL;
    if (flags & ACCESS_FLAG_INSTANCE) {
        if (!x || id >= NI) return NULL;
        if (flags & ACCESS_FLAG_SET) x->given[id] = true;
        return &x->value[id];
    }
    if (flags & ACCESS_FLAG_SET) m->given[id] = true;
    return &m->value[id];
}

static double sim_param(OsdiSimParas *p, const char *name, double fallback) {
    if (p && p->names)
        for (int i=0; p->names[i]; ++i)
            if (!strcmp(p->names[i], name)) return p->vals[i];
    return fallback;
}

static void setup_model(void *handle, void *card, OsdiSimParas *p, OsdiInitInfo *res) {
    Card *a = card;
    BSIM3model *m = &a->model;
    *res = (OsdiInitInfo){.flags=EVAL_RET_FLAG_FATAL};
    memset(m, 0, sizeof *m);
    m->BSIM3type = a->given[P_type] ? a->value[P_type].iValue : 1;
    if (m->BSIM3type != 1 && m->BSIM3type != -1) return;
    m->BSIM3typeGiven = 1;
    for (int i=0; i<NP; ++i)
        if (a->given[i] && mid[i] && BSIM3mParam(mid[i], &a->value[i], &m->gen)) return;
    if (m->BSIM3nqsMod || m->BSIM3acmMod) return;
#ifndef BSIM3V324
    if (m->BSIM3acnqsMod) return;
#else
    if (m->BSIM3noiMod > 4) return;
#endif
    res->flags = 0;
}

static void setup(void *handle, void *inst, void *card, double temp, uint32_t terminals,
                  OsdiSimParas *p, OsdiInitInfo *res) {
    Device *x = inst;
    const Card *a = card;
    BSIM3instance *h = &x->device;
    BSIM3model *m = &x->model;
    *res = (OsdiInitInfo){.flags=EVAL_RET_FLAG_FATAL};
    if (terminals != 4 || !(temp > 0)) return;
    x->temperature = temp;
    *m = a->model;
    memset(h, 0, sizeof *h);
    memset(&x->size, 0, sizeof x->size);
    h->BSIM3name = m->BSIM3modName = DESCRIPTOR;
    h->BSIM3gNode = 1;
    h->BSIM3sNode = 2;
    h->BSIM3bNode = 3;
    h->gen.GENmodPtr = m;
    m->gen.GENinstances = h;
    for (int i=0; i<NI; ++i) {
        IFvalue value = x->given[i] ? x->value[i] : a->value[i];
        if ((x->given[i] || (!mid[i] && a->given[i])) &&
            BSIM3param(iid[i], &value, &h->gen, NULL)) return;
    }
    if (h->BSIM3nqsMod) return;
#ifndef BSIM3V324
    if (h->BSIM3acnqsMod) return;
#endif
    CKTcircuit c = {.CKTtemp=temp, .CKTnomTemp=sim_param(p,"tnom",27)+CONSTCtoK,
                    .size=&x->size};
    SMPmatrix matrix = {0};
    int states = 0;
    if (BSIM3setup(&matrix, &m->gen, &c, &states) || BSIM3temp(&m->gen, &c)) return;
    if (m->BSIM3noiMod < 1 || m->BSIM3noiMod > 6 || !(h->BSIM3m > 0)) return;
    x->collapse[0] = h->BSIM3dNodePrime == h->BSIM3dNode;
    x->collapse[1] = h->BSIM3sNodePrime == h->BSIM3sNode;
    // The host sums collapsed rows and columns. Keep private indices here.
    h->BSIM3dNodePrime = 4;
    h->BSIM3sNodePrime = 5;
    bind_device(x);
    res->flags = 0;
}

static uint32_t evaluate(void *handle, void *inst, void *card, OsdiSimInfo *info) {
    Device *x = inst;
    BSIM3instance *h = &x->device;
    bind_device(x);
    double v[N], *s = x->state;
    for (int i=0; i<N; ++i) v[i] = info->prev_solve[x->map[i]];
    int type = x->model.BSIM3type;
    // Small-signal initialization evaluates currents and terminal charges
    // at the supplied bias, without SPICE integration, bypass or limiting.
    s[h->BSIM3vbs] = type*(v[3]-v[5]);
    s[h->BSIM3vgs] = type*(v[1]-v[5]);
    s[h->BSIM3vds] = type*(v[4]-v[5]);
    CKTcircuit c = {.CKTtemp=x->temperature, .CKTmode=MODEINITSMSIG,
                    .CKTstates={s}, .CKTomega=1, .CKTgmin=sim_param(&info->paras,"gmin",1e-12)};
    memset(x->jac, 0, sizeof x->jac);
    // Y(omega=1) = dI/dV + j dQ/dV for the quasi-static model.
    if (BSIM3load(&x->model.gen, &c) || BSIM3acLoad(&x->model.gen, &c))
        return EVAL_RET_FLAG_FATAL;
    double scale = h->BSIM3m * type;
    x->f[0] = h->BSIM3m*h->BSIM3drainConductance*(v[0]-v[4]);
    x->f[1] = 0;
    x->f[2] = h->BSIM3m*h->BSIM3sourceConductance*(v[2]-v[5]);
    x->f[3] = scale*(h->BSIM3cbs+h->BSIM3cbd-h->BSIM3csub);
    x->f[4] = scale*((h->BSIM3mode >= 0 ? h->BSIM3cd+h->BSIM3csub : -h->BSIM3cd)
                     - h->BSIM3cbd) - x->f[0];
    x->f[5] = -(x->f[0]+x->f[2]+x->f[3]+x->f[4]);
    x->q[0] = x->q[2] = 0;
    x->q[1] = scale*s[h->BSIM3qg];
    x->q[3] = scale*s[h->BSIM3qb];
    x->q[4] = scale*s[h->BSIM3qd];
    x->q[5] = -(x->q[1]+x->q[3]+x->q[4]);
    if (info->flags & CALC_OP)
        for (int i=0; i<NO; ++i) {
            IFvalue value = {0};
            if (BSIM3ask(&c, &h->gen, oid[i], &value, NULL)) return EVAL_RET_FLAG_FATAL;
            x->op[i] = value.rValue;
        }
    return 0;
}

static void noise(void *inst, void *card, double freq, double *noizDens) {
    Device *x = inst;
    BSIM3model *model = &x->model;
    // A frequency sweep can read a relocated operating point. Rebind the
    // size link locally without writing into the shared bias snapshot.
    BSIM3instance local = x->device, *here = &local;
    struct bsim3SizeDependParam *pParam = &x->size;
    here->pParam = pParam;
    CKTcircuit c = {.CKTtemp=x->temperature, .CKTstates={x->state}}, *ckt = &c;
    Ndata d = {freq}, *data = &d;
    double lnNdens[BSIM3NSRCS], m = here->BSIM3m, vds, T1, T10, T11, Ssi, Swi;
#ifdef BSIM3V324
    double vgs, Slimit;
#endif
#include "density.h"
}

static void noise_params(void *inst, void *card, double *power, double *exponent) {
    Device *x = inst;
    noise(inst, card, 1, power);
    exponent[0] = exponent[1] = exponent[2] = 0;
    exponent[3] = x->model.BSIM3ef;
}

static void resist(void *inst, void *card) {
    Device *x = inst;
    for (int i=0; i<NJ; ++i) *x->jr[i] += x->jac[i][0];
}
static void react(void *inst, void *card, double alpha) {
    Device *x = inst;
    for (int i=0; i<NJ; ++i) *x->jq[i] += alpha*x->jac[i][1];
}
static void tran(void *inst, void *card, double alpha) {
    Device *x = inst;
    for (int i=0; i<NJ; ++i) *x->jr[i] += x->jac[i][0]+alpha*x->jac[i][1];
}
static void load_f(void *inst, void *card, double *dst) {
    Device *x = inst;
    for (int i=0; i<N; ++i) dst[x->map[i]] += x->f[i];
}
static void load_q(void *inst, void *card, double *dst) {
    Device *x = inst;
    for (int i=0; i<N; ++i) dst[x->map[i]] += x->q[i];
}
static void no_limit(void *inst, void *card, double *dst) {}

#define NODE(i,name) {name,"V","A",OFF(f[i]),OFF(q[i]),UINT32_MAX,UINT32_MAX,false}
static OsdiNode nodes[] = {NODE(0,"d"),NODE(1,"g"),NODE(2,"s"),NODE(3,"b"),
                           NODE(4,"di"),NODE(5,"si")};
static OsdiNodePair pairs[] = {{4,0},{5,2}};
static OsdiNoiseSource sources[] = {{"rd",{4,0}}, {"rs",{5,2}},
                                    {"thermal",{4,5}}, {"flicker",{4,5}}};
static uint32_t types[] = {NOISE_TYPE_WHITE,NOISE_TYPE_WHITE,NOISE_TYPE_WHITE,NOISE_TYPE_FLICKER};
uint32_t OSDI_VERSION_MAJOR=0, OSDI_VERSION_MINOR=4, OSDI_NUM_DESCRIPTORS=1;
uint32_t OSDI_DESCRIPTOR_SIZE=sizeof(OsdiDescriptor);
OsdiDescriptor OSDI_DESCRIPTORS[] = {{
    .name=DESCRIPTOR, .num_nodes=N, .num_terminals=4, .nodes=nodes,
    .num_jacobian_entries=NJ, .jacobian_entries=entries, .num_collapsible=2,
    .collapsible=pairs, .collapsed_offset=OFF(collapse), .node_mapping_offset=OFF(map),
    .num_params=NP, .num_instance_params=NI, .num_opvars=NO+4, .param_opvar=parameters,
    .bound_step_offset=UINT32_MAX, .jacobian_ptr_resist_offset=OFF(jr),
    .instance_size=sizeof(Device), .model_size=sizeof(Card),
    .setup_model=setup_model, .setup_instance=setup, .access=access_param, .eval=evaluate,
    .load_residual_resist=load_f, .load_residual_react=load_q,
    .load_limit_rhs_resist=no_limit, .load_limit_rhs_react=no_limit,
    .load_jacobian_resist=resist, .load_jacobian_react=react, .load_jacobian_tran=tran,
    .num_noise_src=4, .noise_sources=sources, .noise_source_type=types,
    .load_noise=noise, .load_noise_params=noise_params
}};
