// SPDX-License-Identifier: Apache-2.0
// Analytic transconductor for interface tests only. No compact-model equations.
#ifndef MINOR
#define MINOR 4
#endif
#if MINOR > 3
#define VERSION_04
#endif
#define CUSTOM_DESCRIPTORS
#ifdef HV6
#define N 6
#define T 6
#elif defined(TRAP_TEST)
#define N 7
#define T 5
#else
#define N 5
#define T 5
#endif
#define TEMP_PIN (T-1)
#define HAS_CHARGE 1
#define COLLAPSES 1
#define PARAMS 7
#define INST_PARAMS 3
#define MOS_GEOMETRY
#define STATES 0
#define BOUND X
#include "device.h"
#ifndef FAMILY
#define FAMILY 0
#endif
static char *families[]={"bsimcmg_va","asmhemt","mvsg_cmc","hisimhv_va","bsimimg"};
#define MODEL_NAME families[FAMILY]
#ifdef HV6
static char *node_names[]={"d","g","s","b","sub","temp"};
#elif defined(TRAP_TEST)
static char *node_names[]={"d","g","s","b","dt","dtrapin2","tr"};
#else
static char *node_names[]={"d","g","s","e","t"};
#endif
#ifdef TRAP_TEST
#define POLARITY "trapselect"
#elif defined(DEVTYPE)
#define POLARITY "devtype"
#else
#define POLARITY "type"
#endif
static OsdiParamOpvar params[]={
    PARAM("nfin",PARA_KIND_INST,PARA_TY_REAL),
    PARAM("nf",PARA_KIND_INST,PARA_TY_REAL),
    PARAM("l",PARA_KIND_INST,PARA_TY_REAL),
    PARAM(POLARITY,PARA_KIND_MODEL,PARA_TY_INT),
    PARAM("shmod",PARA_KIND_MODEL,PARA_TY_REAL),
    PARAM("nqsmod",PARA_KIND_MODEL,PARA_TY_REAL),
    PARAM("tnoimod",PARA_KIND_MODEL,PARA_TY_REAL),
    PARAM("power",PARA_KIND_OPVAR,PARA_TY_REAL)};
static void *access_param(void *inst,void *model,uint32_t id,uint32_t flags) {
    Instance *i=inst; Model *m=model;
    Geometry *geom=flags & ACCESS_FLAG_INSTANCE ? &i->geometry : &m->geometry;
    switch(id) {
    case 0:return &geom->w;
    case 1:return &geom->delvto;
    case 2:return &geom->l;
    case 3:if(flags&ACCESS_FLAG_SET)m->r_given=true;return &m->scale;
    case 4:return &m->r;
    case 5:return &m->geometry.l;
    case 6:return &m->geometry.delvto;
    case 7:return &i->op;
    default:return NULL;
    }
}
static void configure(Model *m,OsdiInitInfo *out) {
#ifdef TRAP_TEST
    m->r=1.; // Keep the temperature-rise column active during qualification.
    if (m->scale<0 || m->scale>2) out->flags=EVAL_RET_FLAG_FATAL;
#else
    if (!m->r_given) m->scale=1;
#ifdef DEVTYPE
    if (m->scale!=1 && m->scale!=0) out->flags=EVAL_RET_FLAG_FATAL;
#else
    if (m->scale!=1 && m->scale!=-1) out->flags=EVAL_RET_FLAG_FATAL;
#endif
#endif
}
static void initialize(Instance *i,Model *m) {
    if(!i->geometry.w)i->geometry.w=1.;
    if(!i->geometry.delvto)i->geometry.delvto=1.;
    i->collapsed=m->r==0.;
}
static uint32_t evaluate(Instance *i,Model *m,OsdiSimInfo *info) {
    double v[N];
    for(int k=0;k<N;k++){
        v[k]=info->prev_solve[i->mapping[k]];
        if(!isfinite(v[k])||fabs(v[k])>1e6)return EVAL_RET_FLAG_FATAL;
    }
    int sign=m->scale==1?1:-1;
    double fins=i->geometry.w;
    double g=1e-4*fins*i->geometry.delvto*(1+0.01*fins);
    double vd=v[0]-v[2],vg=v[1]-v[2];
    double id=g*(vd+0.1*vg+sign*0.01);
    branch(i->f,i->g,0,2,id,g);
    i->g[1]+=.1*g;i->g[2]-=.1*g;
    i->g[2*N+1]-=.1*g;i->g[2*N+2]+=.1*g;
    double cap=1e-14*(1.+m->geometry.l);
    branch(i->q,i->c,1,2,vg*cap,cap);
    i->op=id*vd;
#ifdef TRAP_TEST
    // Emulate cancellation in a weak temperature derivative. At zero rise
    // a microkelvin perturbation loses 0.16%, a millikelvin less than 0.001%.
    v[TEMP_PIN]=(1e8+v[TEMP_PIN])-1e8;
    // Each nonzero selector leaves the other trap network without a DC row.
    for(int k=5;k<7;k++) if(m->scale!=k-4) {
        i->f[k]=v[k];
        i->g[k*N+k]=1.;
    }
#endif
    if(m->r){
        i->f[TEMP_PIN]=.001*v[TEMP_PIN]-i->op;
        i->g[TEMP_PIN*N+TEMP_PIN]=.001;
        i->g[TEMP_PIN*N]=-id-vd*g;
        i->g[TEMP_PIN*N+1]=-vd*.1*g;
        i->g[TEMP_PIN*N+2]=id+vd*1.1*g;
    }
    return 0;
}
#if MINOR > 3
static void noise(void *inst,void *model,double hz,double *dst) {
    (void)inst;(void)hz;
    dst[0]=1e-20*(1+((Model*)model)->geometry.delvto);
}
#endif
#include "descriptor.h"
#ifndef STRIDE
#define STRIDE sizeof(OsdiDescriptor)
#endif
MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR=0,OSDI_VERSION_MINOR=MINOR;
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE=STRIDE,OSDI_NUM_DESCRIPTORS=1;
MOCK_EXPORT uint64_t OSDI_DESCRIPTORS[STRIDE/8];
MOCK_INIT(init_family) {
    OsdiDescriptor d=make_descriptor();
    if(FAMILY==4){nodes[1].name="fg";nodes[3].name="bg";}
    if(FAMILY>=1 && FAMILY<=3 && T==5){nodes[3].name="b";nodes[4].name="dt";}
    nodes[TEMP_PIN].units="K";nodes[TEMP_PIN].residual_units="W";
#ifdef HV6
    pairs[0]=(OsdiNodePair){4,5};
#else
    pairs[0]=(OsdiNodePair){TEMP_PIN,X};
#endif
#if MINOR > 3
    static OsdiNoiseSource src[]={{"channel",{0,2}}};
    static uint32_t types[]={NOISE_TYPE_WHITE};
    d.noise_sources=src;d.num_noise_src=1;d.noise_source_type=types;d.load_noise=noise;
    memcpy(OSDI_DESCRIPTORS,&d,offsetof(OsdiDescriptor,absdelay_count));
#if MINOR == 5
#if STRIDE == 400
    OSDI_DESCRIPTORS[49]=UINT32_MAX;
#endif
#endif
#else
    memcpy(OSDI_DESCRIPTORS,&d,sizeof(d));
#endif
}
