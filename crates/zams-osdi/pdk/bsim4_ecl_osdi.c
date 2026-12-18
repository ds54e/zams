// SPDX-License-Identifier: Apache-2.0 OR MIT
#include "bsim4_ecl_shim.h"

// Quasi-static D/G/S/B wrapper. Configured cards are shared read-only.
typedef struct { IFvalue value[NP]; bool given[NP]; BSIM4model model; } Card;
enum { NS=12, NN=14 };
typedef struct { uint8_t row,col,slot; } Entry;
typedef struct {
    IFvalue value[NI], op[NO];
    bool given[NI], collapse[7];
    uint32_t map[N], state[NS];
    double *jr[NJ], *jq[NJ], g[NJ];
    double f[N], q[N], lr[N], lq[N], temp, power[NN];
    int gmin_index;
    BSIM4instance device;
    struct bsim4SizeDependParam size;
    // Relocation may outlive the original allocation. Compare addresses
    // without reading a pointer whose target has been freed.
    uintptr_t bound_self;
    SMPmatrix mat;
    BSIM4instance work;
    double ac_bias[N], ac_gmin;
    bool ac_valid;
    Entry active[NJ];
    int count;
} Instance;

#define OFF(field) offsetof(Instance,field)
#define ENTRY(i,r,c) {{r,c},OFF(jq[i]),JACOBIAN_ENTRY_RESIST|JACOBIAN_ENTRY_REACT}
#include "jac.h"

static void rebind(Instance *x,const BSIM4model *model);

static void *access_param(void *inst,void *card,uint32_t id,uint32_t flags) {
    Instance *x=inst;
    Card *m=card;
    if (id>=NP) return id<NP+NO && x ? &x->op[id-NP] : NULL;
    if (flags & ACCESS_FLAG_INSTANCE) {
        if (id>=NI) return NULL;
        if (flags & ACCESS_FLAG_SET) x->given[id]=true;
        return &x->value[id];
    }
    if (flags & ACCESS_FLAG_SET) m->given[id]=true;
    return &m->value[id];
}

static int sim_index(OsdiSimParas *p,const char *key) {
    if (!p || !p->names) return -1;
    for (int i=0;p->names[i];i++)
        if (!strcmp(key,p->names[i])) return i;
    return -1;
}

static double nominal_temp(OsdiSimParas *p) {
    int i=sim_index(p,"tnom");
    return (i<0 ? 27 : p->vals[i])+CONSTCtoK;
}

static void setup_model(void *handle,void *card,OsdiSimParas *p,OsdiInitInfo *result) {
    *result=(OsdiInitInfo){.flags=EVAL_RET_FLAG_FATAL};
    Card *m=card;
    if (!m->given[P_type]) m->value[P_type].iValue=1;
    if (!m->given[P_binunit]) m->value[P_binunit].iValue=1;
    if (!m->given[P_fnoimod]) m->value[P_fnoimod].iValue=1;
    if (!m->given[P_version]) m->value[P_version].rValue=4.83;
    if ((m->value[P_type].iValue!=1 && m->value[P_type].iValue!=-1) || (unsigned)m->value[P_tnoimod].iValue>2 ||
        (unsigned)m->value[P_fnoimod].iValue>1) return;
    BSIM4model *model=&m->model;
    model->BSIM4type=m->value[P_type].iValue;
    model->BSIM4typeGiven=1;
    for (int j=0;j<NP;j++)
        if (m->given[j] && mid[j] && BSIM4mParam(mid[j],&m->value[j],&model->gen)) return;
    CKTcircuit c={.CKTnomTemp=nominal_temp(p)};
    int states=0;
    if (BSIM4setup(NULL,&model->gen,&c,&states)) return;
    result->flags=0;
}

static double gmin(Instance *x,OsdiSimParas *p) {
    // Cache only the slot. Hosts may step the value or replace the list.
    int i=x->gmin_index;
    if (i>=0 && p->names) {
        int j=0;
        while (j<i && p->names[j]) j++;
        if (p->names[j] && !strcmp(p->names[j],"gmin")) return p->vals[j];
    }
    x->gmin_index=sim_index(p,"gmin");
    return x->gmin_index<0 ? 1e-12 : p->vals[x->gmin_index];
}

static void setup(void *handle,void *inst,void *card,double temp,uint32_t terminals,
                  OsdiSimParas *p,OsdiInitInfo *result) {
    *result=(OsdiInitInfo){0};
    const Card *a=card;
    Instance *x=inst;
    BSIM4instance *h=&x->device;
    // Berkeley mutates model fields during temperature and geometry setup.
    // Only this temporary copy may hold a link to the instance or size.
    BSIM4model local=a->model;
    BSIM4model *m=&local;
    CKTcircuit c={.CKTtemp=temp,.CKTnomTemp=nominal_temp(p),.size=&x->size};
    int states=0;
    result->flags=EVAL_RET_FLAG_FATAL;
    if (terminals!=4) return;
    x->gmin_index=sim_index(p,"gmin");
    if (!m->BSIM4tnomGiven) m->BSIM4tnom=c.CKTnomTemp;
    for (int j=0;j<NI;j++) {
        if (!x->given[j] && !mid[j] && a->given[j]) {
            x->given[j]=true;
            x->value[j]=a->value[j];
        }
        if (x->given[j] && BSIM4param(iid[j],&x->value[j],&h->gen,NULL)) return;
    }
    c.CKTtemp+=h->BSIM4dtemp;
    if (c.CKTtemp<=0) return;
    h->BSIM4gNodeExt=1;
    h->BSIM4sNode=2;
    h->BSIM4bNode=3;
    h->BSIM4name=m->BSIM4modName="bsim4_ecl";
    m->gen.GENinstances=h;
    int error=BSIM4setup(NULL,&m->gen,&c,&states) || h->BSIM4trnqsMod || h->BSIM4acnqsMod ||
        h->BSIM4nf!=floor(h->BSIM4nf) || BSIM4temp(&m->gen,&c);
    h->BSIM4name=NULL;
    h->pParam=NULL;
    if (error) return;
#define THERMAL(field) x->size.thermal.field=m->field;
#include "thermal.h"
#undef THERMAL
    x->temp=c.CKTtemp;
    int nodes[]={0,1,2,3,h->BSIM4dNodePrime,h->BSIM4sNodePrime,h->BSIM4gNodePrime,
        h->BSIM4gNodeMid,h->BSIM4bNodePrime,h->BSIM4sbNode,h->BSIM4dbNode};
    for (int j=0;j<7;j++) x->collapse[j]=nodes[j+4]<4;

    // Berkeley accumulates aliased entries in the same matrix cell. Emit
    // that cell once, in native row-major order even after node collapse.
    uint8_t slots[N][N]={0};
    int count=h->BSIM4rbodyMod ? NJ : sizeof core / sizeof *core;
    for (int i=0;i<count;i++) {
        int j=h->BSIM4rbodyMod ? i : core[i];
        OsdiNodePair pair=jac[j].nodes;
        slots[nodes[pair.node_1]][nodes[pair.node_2]]=j+1;
    }
    x->count=0;
    for (int r=0;r<N;r++) for (int col=0;col<N;col++)
        if (slots[r][col]) x->active[x->count++]=(Entry){r,col,slots[r][col]-1};
    rebind(x,&a->model);
    result->flags=0;
}

static int bind_matrix(BSIM4instance *here,const BSIM4model *model,SMPmatrix *matrix) {
#include "bind.h"
    return OK;
}

// A relocated copy must rebuild all interior pointers from the immutable
// setup device before reading any of the old scratch.
static void rebind(Instance *x,const BSIM4model *model) {
    x->work=x->device;
    x->work.pParam=&x->size;
    bind_matrix(&x->work,model,&x->mat);
    x->ac_valid=false;
    x->bound_self=(uintptr_t)x;
}

static uint32_t evaluate(Instance *x,const Card *a,const OsdiSimInfo *info,double conductance) {
    const BSIM4model *model=&a->model;
    if (x->bound_self != (uintptr_t)x) rebind(x,model);
    BSIM4instance *h=&x->work;
    double saved_von=h->BSIM4von;
    int saved_mode=h->BSIM4mode;
    double v[N], rhs[N]={0}, s[BSIM4numStates]={0}, delta[N];
    for (int j=0;j<N;j++) v[j]=info->prev_solve[x->map[j]];
    uint32_t flags=info->flags;
    CKTcircuit c={.CKTtemp=x->temp,.CKTomega=1,.CKTmode=MODEDCTRANCURVE,
        .instance=h,.CKTgmin=conductance,.CKTstates={s},
        .CKTrhsOld=v,.CKTrhs=rhs,.limit=flags&ENABLE_LIM,.init=flags&INIT_LIM};
    // DC, AC and noise can request the same quasi-static tangent. BSIM4load
    // writes only real cells. Invalidate the cache on a residual pass,
    // but leave unused imaginary cells alone until their next load.
    bool cache_ac=!c.limit && (flags&CALC_REACT_JACOBIAN);
    bool reuse_ac=cache_ac && x->ac_valid &&
        !memcmp(&x->ac_gmin,&c.CKTgmin,sizeof(double)) && !memcmp(x->ac_bias,v,sizeof v);
    x->ac_valid=false;
    bool clear_imag=!reuse_ac && (flags&(CALC_REACT_JACOBIAN|CALC_REACT_LIM_RHS|CALC_OP));
    for (int i=0;i<x->count;i++) {
        Entry e=x->active[i];
        double *cell=x->mat.v[e.row][e.col];
        cell[0]=0;
        if (clear_imag) cell[1]=0;
    }
    if (c.limit && !c.init) {
        for (int j=0;j<11;j++) s[j]=info->prev_state[x->state[j]];
        h->BSIM4von=info->prev_state[x->state[11]];
    }
    // DC sweep mode evaluates terminal charges but does no time integration.
    int error=BSIM4load(&model->gen,&c);
    if (error) goto done;
    int d=h->BSIM4dNodePrime, g=h->BSIM4gNodePrime, b=h->BSIM4bNodePrime, u=h->BSIM4sNodePrime;
    double sign=model->BSIM4type;
    if (info->next_state) {
        for (int j=0;j<11;j++) info->next_state[x->state[j]]=s[j];
        info->next_state[x->state[11]]=h->BSIM4von;
    }
    if (c.limited) {
        memset(delta,0,sizeof delta);
        // State voltages are polarity-normalized and referenced to intrinsic S.
        int nodes[]={0,b,g,d,h->BSIM4dbNode,0,h->BSIM4sbNode,1,h->BSIM4gNodeMid,2,0};
        for (int j=10;j>0;j--) if (j!=5)
            delta[nodes[j]]=v[u]+sign*s[j]-v[nodes[j]];
    }
    memset(x->q,0,sizeof x->q);
    double scale=sign*h->BSIM4mult_q*h->BSIM4m;
    x->q[g]=scale*s[h->BSIM4qg];
    x->q[d]=scale*s[h->BSIM4qd];
    x->q[u]=scale*s[h->BSIM4qs];
    x->q[b]=scale*s[h->BSIM4qb];
    if (h->BSIM4rgateMod==3) x->q[7]=scale*s[h->BSIM4qgmid];
    if (h->BSIM4rbodyMod) {
        x->q[9]=scale*s[h->BSIM4qbs];
        x->q[10]=scale*s[h->BSIM4qbd];
    }
    // Native RHS = G*Vlimited - F. OSDI expects F and J*(Vlimited-V)
    // separately. Imaginary admittance at omega=1 gives the charge tangent.
    for (int r=0;r<N;r++) {
        x->f[r]=-rhs[r];
        x->lr[r]=x->lq[r]=0;
    }
    // In the common unlimited case delta is identically zero. Keep
    // descriptor order and avoid a second reduction into each row.
    if (!c.limited) {
        for (int i=0;i<x->count;i++) {
            Entry e=x->active[i];
            double y=x->mat.v[e.row][e.col][0];
            if (flags&CALC_RESIST_JACOBIAN) x->g[i]=y;
            x->f[e.row]+=y*(v[e.col]-v[e.row]);
        }
    } else {
        for (int i=0;i<x->count;i++) {
            Entry e=x->active[i];
            int r=e.row, j=e.col;
            double y=x->mat.v[r][j][0];
            if (flags&CALC_RESIST_JACOBIAN) x->g[i]=y;
            x->f[r]+=y*((v[j]-v[r])+(delta[j]-delta[r]));
            x->lr[r]+=y*delta[j];
        }
    }
    bool need_lq=c.limited && (flags&CALC_REACT_LIM_RHS);
    bool need_ac=(flags&CALC_REACT_JACOBIAN) || need_lq;
    if (need_ac && !reuse_ac) {
        error=BSIM4acLoad(&model->gen,&c);
        if (error) goto done;
        if (cache_ac) {
            memcpy(x->ac_bias,v,sizeof v);
            x->ac_gmin=c.CKTgmin;
        }
        // acLoad also stamps the real part, so G was saved above in
        // active-entry order. The imaginary cells remain available to
        // both OSDI loaders without a second gather and scratch copy.
        if (need_lq) for (int i=0;i<x->count;i++) {
            Entry e=x->active[i];
            x->lq[e.row]+=x->mat.v[e.row][e.col][1]*delta[e.col];
        }
    }
    if (flags&CALC_OP) {
        for (int j=0;j<NO;j++) if (oid[j]) BSIM4ask(&c,&h->gen,oid[j],&x->op[j],NULL);
        x->op[P_id-NP].rValue=x->f[0];
        x->op[P_vgs-NP].rValue=v[1]-v[2];
        x->op[P_vds-NP].rValue=v[0]-v[2];
        x->op[P_vbs-NP].rValue=v[3]-v[2];
        // OP-only calls need just the quasi-static gate diagonal. Match
        // b4acld's order, including the separate midgate overlap for mode 3.
        if (!need_ac) {
            double cgg=h->BSIM4cggb;
            if (h->BSIM4rgateMod!=3) cgg=cgg+h->BSIM4cgdo+h->BSIM4cgso+x->size.BSIM4cgbo;
            x->mat.v[g][g][1]+=(h->BSIM4mult_q*h->BSIM4m)*cgg;
        }
        x->op[P_cgg-NP].rValue=x->mat.v[g][g][1];
    }
    if (flags&(CALC_NOISE|CALC_OP)) {
        Ndata data={.freq=1,.legacy=a->value[P_version].rValue==4.5};
        error=BSIM4noise(N_DENS,0,&model->gen,&c,&data,x->power);
        if (error) goto done;
        x->op[P_corl_d-NP].rValue=data.drain;
        x->op[P_corl_g-NP].rValue=data.gate;
        x->op[P_corl_tau-NP].rValue=data.tau;
        x->op[P_corl_mode-NP].rValue=h->BSIM4mode;
        x->power[13]=h->BSIM4rgateMod==3 ? x->power[2] : 0;
        if (h->BSIM4rgateMod==3) x->power[2]=0;
    }
    x->ac_valid=cache_ac;
done:
    h->BSIM4von=saved_von;
    h->BSIM4mode=saved_mode;
    if (error) return EVAL_RET_FLAG_FATAL;
    return c.limited ? EVAL_RET_FLAG_LIM : 0;
}

static uint32_t eval(void *handle,void *inst,void *card,OsdiSimInfo *info) {
    return evaluate(inst,card,info,gmin(inst,&info->paras));
}

static void noise(void *inst,void *model,double hz,double *out) {
    Instance *x=inst;
    memcpy(out,x->power,sizeof x->power);
    // The one-sided flicker law has no DC bin, even at zero drain current.
    if (hz>0.0) out[BSIM4FLNOIZ]/=pow(hz,((const Card*)model)->model.BSIM4ef);
    else out[BSIM4FLNOIZ]=0.0;
}
static void laws(void *inst,void *model,double *power,double *exp) {
    noise(inst,model,1,power);
    memset(exp,0,NN*sizeof(double));
    exp[BSIM4FLNOIZ]=((const Card*)model)->model.BSIM4ef;
}
#define LOAD(field) static void load_##field(void *inst,void *model,double *out) { \
    Instance *x=inst; for (int j=0;j<N;j++) out[x->map[j]]+=x->field[j]; }
LOAD(f)
LOAD(q)
LOAD(lr)
LOAD(lq)
static void resist(void *inst,void *model) {
    Instance *x=inst;
    for (int i=0;i<x->count;i++) {
        int j=x->active[i].slot;
        *x->jr[j]+=x->g[i];
    }
}
static void react(void *inst,void *model,double alpha) {
    Instance *x=inst;
    for (int i=0;i<x->count;i++) {
        Entry e=x->active[i];
        *x->jq[e.slot]+=alpha*x->mat.v[e.row][e.col][1];
    }
}
static void tran(void *inst,void *model,double alpha) {
    Instance *x=inst;
    for (int i=0;i<x->count;i++) {
        Entry e=x->active[i];
        *x->jr[e.slot]+=x->g[i]+alpha*x->mat.v[e.row][e.col][1];
    }
}

// Optional host extension, independent of the standard OSDI descriptor.
// Keep the device matrix hot through the last requested additive load.
typedef struct {
    void *inst, *model;
    double *solve, *prev, *next, *f, *q, *lr, *lq;
    uint32_t ret;
} BatchLane;

void ZAMS_OSDI_EVAL_BATCH_V1(BatchLane *lanes, uint32_t count, OsdiSimParas *paras,
                             double time, uint32_t flags, uint32_t jacobians) {
    if (count == 0 || !lanes || !paras) return;
    OsdiSimInfo info = {.paras=*paras, .abstime=time, .flags=flags};
    // V1 shares one read-only parameter list for the entire call.
    double conductance=gmin(lanes[0].inst,paras);
    for (uint32_t i=0; i<count; ++i) {
        BatchLane *lane=&lanes[i];
        Instance *x=lane->inst;
        info.prev_solve=lane->solve;
        info.prev_state=lane->prev;
        info.next_state=lane->next;
        lane->ret=evaluate(x,lane->model,&info,conductance);
        if (lane->ret & (EVAL_RET_FLAG_FATAL|EVAL_RET_FLAG_FINISH|EVAL_RET_FLAG_STOP)) return;
        // V1 targets are disjoint and start at +0. Preserve node order
        // within each field, including aliases after collapse.
        for (int j=0;j<N;j++) {
            uint32_t row=x->map[j];
            lane->f[row]+=x->f[j];
            lane->q[row]+=x->q[j];
        }
        if ((flags&ENABLE_LIM) && (lane->ret&EVAL_RET_FLAG_LIM)) {
            load_lr(x,lane->model,lane->lr);
            load_lq(x,lane->model,lane->lq);
        }
        if (!jacobians) continue;
        if (flags&CALC_REACT_JACOBIAN) {
            for (int j=0;j<x->count;j++) {
                Entry e=x->active[j];
                *x->jr[e.slot]+=x->g[j];
                *x->jq[e.slot]+=x->mat.v[e.row][e.col][1];
            }
        } else {
            resist(x,lane->model);
        }
    }
}

#define NODE(i,name) {name,"V","A",OFF(f[i]),OFF(q[i]),OFF(lr[i]),OFF(lq[i]),false}
static OsdiNode nodes[]={NODE(0,"d"),NODE(1,"g"),NODE(2,"s"),NODE(3,"b"),
    NODE(4,"di"),NODE(5,"si"),NODE(6,"gi"),NODE(7,"gm"),NODE(8,"bi"),
    NODE(9,"sbulk"),NODE(10,"dbulk")};
static OsdiNodePair pairs[]={{4,0},{5,2},{6,1},{7,1},{8,3},{9,3},{10,3}};
static OsdiNoiseSource sources[NN]={
    {"rd",{4,0}},{"rs",{5,2}},{"rg",{6,1}},{"rbps",{8,9}},{"rbpd",{8,10}},
    {"rbpb",{8,3}},{"rbsb",{3,9}},{"rbdb",{3,10}},{"thermal",{4,5}},
    {"flicker",{4,5}},{"igs",{6,5}},{"igd",{6,4}},{"igb",{6,8}},{"rgmid",{7,1}}};
static uint32_t types[NN]={[BSIM4FLNOIZ]=NOISE_TYPE_FLICKER};
// Quasi-static Q and dQ/dV use the instantaneous bias and setup
// temperature only. The adapter never reads info->abstime.
const uint32_t ZAMS_OSDI_TIME_INDEPENDENT_CHARGE=1;
const uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP=1;
const uint32_t ZAMS_OSDI_EXPLICIT_RESIDUALS=1;
// setup rejects both transient and AC NQS. All history is in OSDI states.
const uint32_t ZAMS_OSDI_STATELESS_INSTANCE=1;
uint32_t OSDI_VERSION_MAJOR=0, OSDI_VERSION_MINOR=4, OSDI_NUM_DESCRIPTORS=1;
uint32_t OSDI_DESCRIPTOR_SIZE=sizeof(OsdiDescriptor);
OsdiDescriptor OSDI_DESCRIPTORS[]={{
    .name="bsim4_ecl",.num_nodes=N,.num_terminals=4,.nodes=nodes,
    .num_jacobian_entries=NJ,.jacobian_entries=jac,.num_collapsible=7,
    .collapsible=pairs,.collapsed_offset=OFF(collapse),.node_mapping_offset=OFF(map),
    .num_params=NP,.num_instance_params=NI,.num_opvars=NO,.param_opvar=params,
    .num_states=NS,.state_idx_off=OFF(state),.bound_step_offset=UINT32_MAX,
    .jacobian_ptr_resist_offset=OFF(jr),.instance_size=sizeof(Instance),.model_size=sizeof(Card),
    .setup_model=setup_model,.setup_instance=setup,.access=access_param,.eval=eval,
    .load_residual_resist=load_f,.load_residual_react=load_q,
    .load_limit_rhs_resist=load_lr,.load_limit_rhs_react=load_lq,
    .load_jacobian_resist=resist,.load_jacobian_react=react,.load_jacobian_tran=tran,
    .num_noise_src=NN,.noise_sources=sources,.noise_source_type=types,
    .load_noise=noise,.load_noise_params=laws
}};
