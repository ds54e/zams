// The mismatch fixture exposes two PSP-style instance parameters to the CLI.
#ifdef PSP_MISMATCH_FIXTURE
#define MODEL_NAME "psp103va"
#define WIDTH_PARAM "factuo"
#define DEFAULT_WIDTH 1.0
#else
#define MODEL_NAME "mos4"
#define WIDTH_PARAM "w"
#define DEFAULT_WIDTH 1e-6
#endif
#define N 5
#define T 4
#define HAS_CHARGE 1
#define COLLAPSES 1
#define PARAMS 5
#define INST_PARAMS 5
#define MOS_GEOMETRY
#define STATES 1
#define BOUND X
#ifdef CERTIFICATE_FAULTS
// A redundant collapse changes the raw flag without changing the wiring.
#define COLLAPSE_TO 0
#endif
#include "device.h"

MOCK_EXPORT OsdiLimFunction OSDI_LIM_TABLE[]={{"fetlim",1,NULL},{"limvds",0,NULL}};
MOCK_EXPORT uint32_t OSDI_LIM_TABLE_LEN=2;
typedef double (*Fetlim)(bool,bool*,double,double,double);

static char *node_names[]={"d","g","s","b","di"};
static OsdiParamOpvar params[]={
    PARAM("rd",PARA_KIND_INST,PARA_TY_REAL),
    PARAM("stateful_mode",PARA_KIND_INST,PARA_TY_INT),
    PARAM(WIDTH_PARAM,PARA_KIND_INST,PARA_TY_REAL),
    PARAM("l",PARA_KIND_INST,PARA_TY_REAL),
    PARAM("delvto",PARA_KIND_INST,PARA_TY_REAL),
    PARAM("ids",PARA_KIND_OPVAR,PARA_TY_REAL)};
static void *access_param(void *inst,void *model,uint32_t id,uint32_t flags) {
    Instance *i=inst; Model *m=model;
    Geometry *geom=flags & ACCESS_FLAG_INSTANCE ? &i->geometry : &m->geometry;
    switch(id) {
    case 0:return flags & ACCESS_FLAG_INSTANCE ? &i->rd : &m->r;
    case 1:return flags & ACCESS_FLAG_INSTANCE ? &i->mode : &m->scale;
    case 2:if (flags & ACCESS_FLAG_SET) geom->w_given=true;return &geom->w;
    case 3:if (flags & ACCESS_FLAG_SET) geom->l_given=true;return &geom->l;
    case 4:if (flags & ACCESS_FLAG_SET) geom->delvto_given=true;return &geom->delvto;
    case 5:return &i->op;
    default:return NULL;
    }
}
static void configure(Model *m,OsdiInitInfo *out) {
    (void)out;
    if (!m->geometry.w_given) m->geometry.w=DEFAULT_WIDTH;
    if (!m->geometry.l_given) m->geometry.l=1e-6;
}
static void initialize(Instance *i,Model *m) {
    if (!i->geometry.w_given) i->geometry.w=m->geometry.w;
    if (!i->geometry.l_given) i->geometry.l=m->geometry.l;
    if (!i->geometry.delvto_given) i->geometry.delvto=m->geometry.delvto;
    i->collapsed=i->rd==0;
}
static uint32_t evaluate(Instance *i,Model *m,OsdiSimInfo *info) {
    (void)m;
    double v[N];
    for (int k=0;k<N;k++) v[k]=info->prev_solve[i->mapping[k]];
    int drain=v[4]>=v[2]?4:2, source=6-drain;
    double gate=v[1], vgs=gate-v[source];
    double vth=0.4+i->geometry.delvto;
    double beta=0.01*(i->geometry.w/i->geometry.l);
    if (i->mode==4 && (info->flags & ANALYSIS_TRAN)) beta *= 2.;
    bool limited=false;
    if (info->flags & ENABLE_LIM) {
        vgs=((Fetlim)OSDI_LIM_TABLE[0].func_ptr)(!!(info->flags & INIT_LIM),
                &limited,vgs,info->prev_state[i->state],vth);
        v[1]=v[source]+vgs;
    }
    info->next_state[i->state]=vgs;
    double vds=v[drain]-v[source];
    double body=sqrt(fmax(0.1,0.8+v[source]-v[3]));
    double over=v[1]-v[source]-vth-0.2*(body-sqrt(0.8));
    double gm=0,gds=0;
    i->op=0;
    if (over>0) {
        double vd=fmin(vds,over);
        i->op=beta*vd*(over-0.5*vd);
        gm=beta*vd;gds=beta*(over-vd);
    }
    double gmb=0.8+v[source]-v[3]>0.1 ? gm*0.1/body : 0;
    double grad[N]={0};
    grad[1]=gm; grad[3]=gmb; grad[drain]=gds; grad[source]=-(gm+gmb+gds);
    if (i->mode==1) {
        i->op+=i->hidden;
        i->hidden+=1e-5*(1+v[1]);
    } else if (i->mode==2) {
        if (i->hidden > v[1]) {
            i->op+=i->hidden-v[1];
            grad[1]-=1.;
        }
        i->hidden=v[1];
    }
    // Only a limited high-bias evaluation writes this private state. A
    // subsequent unlimited evaluation reads it without changing it.
    if ((i->mode==3 || i->mode==5) && (info->flags & ANALYSIS_TRAN)) {
        if (info->flags & ENABLE_LIM) {
            if (v[0] > 0.8) i->hidden=1e-5;
        } else if (i->mode==3 || v[0] > 0.8) {
            i->op+=i->hidden;
        }
    }
    i->f[drain]+=i->op; i->f[source]-=i->op;
#ifdef ACTIVE_G_ERROR
    // Defect detectable only under forward (or reverse-polarity) gate drive.
    if (ACTIVE_G_ERROR * (v[1]-v[2]) > 0.8 && ACTIVE_G_ERROR * (v[4]-v[2]) > 0.4)
        grad[1] += 0.125;
#endif
    for (int k=0;k<N;k++) {
        i->g[drain*N+k]+=grad[k];i->g[source*N+k]-=grad[k];
    }
    if (i->rd>0) branch(i->f,i->g,0,4,(v[0]-v[4])/i->rd,1/i->rd);
    branch(i->q,i->c,1,4,0.002*(v[1]-v[4]),0.002);
    branch(i->q,i->c,1,2,0.003*(v[1]-v[2]),0.003);
#ifdef ZERO_VSB_ERROR
    // A constant-zero branch at exactly Vsb=0 drops the tangent of Qsb.
    double vsb = v[2] - v[3];
    branch(i->q,i->c,2,3,0.001 * vsb, vsb == 0. ? 0. : 0.001);
#endif
    for (int k=0;k<N;k++) {
        i->lr[k]=i->g[k*N+1]*(v[1]-gate);
        i->lq[k]=i->c[k*N+1]*(v[1]-gate);
    }
#ifdef CERTIFICATE_FAULTS
    if ((info->flags & ANALYSIS_TRAN) && info->abstime > 0 && v[0] != v[2]) {
        if (i->geometry.delvto == 10.) i->f[2] = NAN;
        if (i->geometry.delvto == 11.) i->c[0] += 0.125;
        if (i->geometry.delvto == 12.) i->hidden = 1.;
        if (i->geometry.delvto == 13.) i->q[2] += 1e-3;
    }
    // A DC-only derivative defect distinguishes a full miss from a TRAN witness.
    if ((i->rd < 0 || i->geometry.delvto == 0.003) && (info->flags & ANALYSIS_DC)) i->g[0] += 0.125;
#endif
    return limited ? EVAL_RET_FLAG_LIM : 0;
}
#ifdef CERTIFICATE_FAULTS
static void load_faulty_f(void *inst, void *model, double *dst) {
    Instance *i = inst;
    load_f(inst, model, dst);
    if (i->geometry.delvto == 12. && i->hidden != 0.)
        dst[i->mapping[0]] += i->hidden++;
}
#define load_f load_faulty_f
#endif
#include "descriptor.h"

// Exercise the opt-in batch ABI through the same equations as scalar eval.
// This fixture requests derivatives even in dynamic residual-only mode.
typedef struct {
    void *inst, *model;
    double *solve, *prev, *next, *f, *q, *lr, *lq;
    uint32_t ret;
} BatchLane;

MOCK_EXPORT void ZAMS_OSDI_EVAL_BATCH_V1(BatchLane *lanes, uint32_t count,
        OsdiSimParas *paras, double time, uint32_t flags, uint32_t jacobians) {
    for (uint32_t j=0; j<count; ++j) {
        BatchLane *a=&lanes[j];
        OsdiSimInfo info={.paras=*paras, .abstime=time, .flags=flags,
            .prev_solve=a->solve, .prev_state=a->prev, .next_state=a->next};
        a->ret=eval(NULL,a->inst,a->model,&info);
#ifdef BATCH_PROBE
        // Distinguish a single four-lane call from scalar dispatch. Fail
        // after mutating the second instance to exercise epoch rollback.
        if (time==42.0 && count==4 && j==1) a->ret=EVAL_RET_FLAG_STOP;
        if (time==43.0 && count==1) a->ret=EVAL_RET_FLAG_FINISH;
#endif
        if (a->ret & (EVAL_RET_FLAG_FATAL|EVAL_RET_FLAG_FINISH|EVAL_RET_FLAG_STOP)) return;
        load_f(a->inst,a->model,a->f);
        if (flags&ENABLE_LIM) load_lr(a->inst,a->model,a->lr);
        load_q(a->inst,a->model,a->q);
        if (flags&ENABLE_LIM) load_lq(a->inst,a->model,a->lq);
        if (jacobians) {
            load_g(a->inst,a->model);
            if (flags&CALC_REACT_JACOBIAN) load_c(a->inst,a->model,1.);
        }
    }
}
