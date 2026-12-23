// Memoryless three-terminal heater. Fault mode removes only the dI/dT column.
#define MODEL_NAME "et"
#define N 3
#define T 3
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 2
#define INST_PARAMS 1
#define STATES 0
#define BOUND X
#include "device.h"
static char *node_names[]={"p","n","dt"};
static OsdiParamOpvar params[]={
    PARAM("fault", PARA_KIND_INST, PARA_TY_INT),
    PARAM("rth", PARA_KIND_MODEL, PARA_TY_REAL),
    PARAM("current", PARA_KIND_OPVAR, PARA_TY_REAL)
};
static void *access_param(void *inst,void *model,uint32_t id,uint32_t flags){
    Instance *i=inst;
    Model *m=model;
    if(id==0) return flags & ACCESS_FLAG_INSTANCE ? &i->mode : &m->scale;
    if(id==1){if(flags & ACCESS_FLAG_SET)m->r_given=true;return &m->r;}
    return &i->op;
}
static void configure(Model *m,OsdiInitInfo *out){(void)out;if(!m->r_given)m->r=1000.;}
static void initialize(Instance *i,Model *m){(void)i;(void)m;}
static uint32_t evaluate(Instance *i,Model *m,OsdiSimInfo *info){
    double *x=info->prev_solve;
    double v=x[i->mapping[0]]-x[i->mapping[1]], t=x[i->mapping[2]];
    double g=1e-3+2e-5*t, current=g*v;
    branch(i->f,i->g,0,1,current,g);
    i->op=current;
    if(!i->mode || v<1.9){i->g[2]=2e-5*v;i->g[5]=-i->g[2];}
    // With zero rth, leave the port connected but suppress heat generation.
    if(m->r==0.)return 0;
    i->f[2]=t/m->r-v*current;
    i->g[6]=-2.*current;i->g[7]=2.*current;i->g[8]=1./m->r-2e-5*v*v;
    return 0;
}
static void set_noise(OsdiDescriptor *d){
    (void)d;
    nodes[2].units="K";nodes[2].residual_units="W";
}
#define MOCK_NOISE
#include "descriptor.h"
