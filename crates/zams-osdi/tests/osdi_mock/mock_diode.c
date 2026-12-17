#define MODEL_NAME "diode"
#define N 2
#define T 2
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 1
#define BOUND OFF(bound)
#include "device.h"

#ifdef WRONG_LIMIT_ARITY
#define LIMIT_ARGS 1
#else
#define LIMIT_ARGS 2
#endif
MOCK_EXPORT OsdiLimFunction OSDI_LIM_TABLE[]={{"pnjlim",LIMIT_ARGS,NULL}};
#ifndef MISSING_LIMIT_LEN
MOCK_EXPORT uint32_t OSDI_LIM_TABLE_LEN=1;
#endif
typedef double (*Pnjlim)(bool,bool*,double,double,double,double);
static char *node_names[]={"a","k"};
static OsdiParamOpvar params[]={PARAM("id",PARA_KIND_OPVAR,PARA_TY_REAL)};
static void *access_param(void *inst,void *m,uint32_t id,uint32_t flags) {
    (void)m;(void)flags;
    return id==0 ? &((Instance*)inst)->op : NULL;
}
static void configure(Model *m,OsdiInitInfo *out) {(void)m;(void)out;}
static void initialize(Instance *i,Model *m) {(void)i;(void)m;}
static uint32_t evaluate(Instance *i,Model *m,OsdiSimInfo *s) {
    (void)m;
    double v=s->prev_solve[i->mapping[0]]-s->prev_solve[i->mapping[1]], w=v;
    bool limited=false;
    if (s->flags & ENABLE_LIM)
        w=((Pnjlim)OSDI_LIM_TABLE[0].func_ptr)(!!(s->flags&INIT_LIM),&limited,v,s->prev_state[i->state],0.026,0.6);
    s->next_state[i->state]=w;
    double sat=1e-12, vt=0.026;
    i->op=sat*expm1(w/vt);
    double g=sat*exp(w/vt)/vt;
    // Nonlinear junction charge and a transit-time diffusion term.
    double q=0.01*(w+w*w*w/3)+0.001*i->op;
    double c=0.01*(1+w*w)+0.001*g;
    branch(i->f,i->g,0,1,i->op,g);
    branch(i->q,i->c,0,1,q,c);
#ifdef WRONG_C
    // Balanced columns, incorrect derivative.
    i->c[0] += 0.125;
    i->c[2] -= 0.125;
#endif
#ifdef NONCONSERVING
    i->c[0]+=0.125;
#endif
    i->lr[0]=g*(w-v); i->lr[1]=-i->lr[0];
    i->lq[0]=c*(w-v); i->lq[1]=-i->lq[0];
    i->bound=1e-9/(1+w*w);
    return limited ? EVAL_RET_FLAG_LIM : 0;
}
#include "descriptor.h"
