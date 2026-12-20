// SPDX-License-Identifier: Apache-2.0 OR MIT
#include "bsim4_ecl_shim.h"

// Quasi-static D/G/S/B wrapper. Configured cards are shared read-only.
typedef struct { IFvalue value[NP]; bool given[NP]; BSIM4model model; } Card;
enum { NS=12, NN=14 };
typedef struct { uint8_t row,col,slot; } Entry;
typedef struct bsim4SizeDependParam Size;
typedef struct {
    BSIM4instance device;
    double mat_r[NJ];
    double *jr[NJ], *jq[NJ];
    Entry active[NJ];
    double f[N], q[N], lr[N], lq[N], temp;
    Publication pub;
    uint32_t map[N], state[NS], jac_flags;
    // Compare addresses without dereferencing pointers after relocation.
    uintptr_t bound_self;
    int gmin_index, count;
    bool collapse[7], forward, is_sky130, is_planar;
    uint8_t sky_offset;
} Instance;
typedef char hot_size_limit[sizeof(Instance)<=4608 ? 1 : -1];

typedef struct {
    Instance hot;
    // All exported opvars are real. Reuse the space formerly occupied by
    // their IFvalue vector payloads without over-aligning the host arena.
    unsigned char sky_storage[sizeof(HotSky130)+64-sizeof(uintptr_t)];
    IFvalue value[NI];
    double op[NO];
    bool given[NI];
    double power[NN];
    // A standard OSDI host leaves this null and owns an inline Size tail.
    // ZAMS supplies private scratch during setup, then interns its exact
    // contents in the configured card and installs the immutable address.
    Size *shared;
} Device;
typedef char size_slot_last[offsetof(Device,shared)+sizeof(Size *)==sizeof(Device) ? 1 : -1];
const uint32_t ZAMS_OSDI_SHARED_SIZE_V1=sizeof(Size);

static bool sky130(const BSIM4instance *h,const BSIM4model *model);
static bool planar(const BSIM4instance *h,const BSIM4model *model);

// OSDI provides word alignment. Keep the offset in the relocatable image
// and only form a typed pointer after aligning the storage at this address.
static uint8_t sky_offset(const Device *dev) {
    return (-(uintptr_t)dev->sky_storage)&63;
}

static HotSky130 *sky_constants(Device *dev) {
    return (HotSky130 *)(dev->sky_storage+dev->hot.sky_offset);
}

// Keep the original equations for degenerate junction parameters even
// when all six trap-assisted tunneling current coefficients are zero.
static bool no_tat(const HotSky130 *h,const BSIM4model *m) {
    return h->BSIM4SjctTempRevSatCur==0 && h->BSIM4DjctTempRevSatCur==0 &&
           h->BSIM4SswTempRevSatCur==0 && h->BSIM4DswTempRevSatCur==0 &&
           h->BSIM4SswgTempRevSatCur==0 && h->BSIM4DswgTempRevSatCur==0 &&
           h->Nvtmrss>0 && h->Nvtmrsd>0 && h->Nvtmrssws>0 && h->Nvtmrsswd>0 &&
           h->Nvtmrsswgs>0 && h->Nvtmrsswgd>0 && m->BSIM4vtss>0 && m->BSIM4vtsd>0 &&
           m->BSIM4vtssws>0 && m->BSIM4vtsswd>0 && m->BSIM4vtsswgs>0 && m->BSIM4vtsswgd>0;
}

static Size *size_storage(Device *dev) {
    return dev->shared ? dev->shared : (Size *)(dev+1);
}

#define OFF(field) offsetof(Instance,field)
#define ENTRY(i,r,c) {{r,c},OFF(jq[i]),JACOBIAN_ENTRY_RESIST|JACOBIAN_ENTRY_REACT}
#include "jac.h"

static void *access_param(void *inst,void *card,uint32_t id,uint32_t flags) {
    Device *x=inst;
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
    Device *dev=inst;
    Instance *x=&dev->hot;
    x->jac_flags=0;
    Size *size=size_storage(dev);
    BSIM4instance *h=&x->device;
    // Berkeley mutates model fields during temperature and geometry setup.
    // Only this temporary copy may hold a link to the instance or size.
    BSIM4model local=a->model;
    BSIM4model *m=&local;
    CKTcircuit c={.CKTtemp=temp,.CKTnomTemp=nominal_temp(p),.size=size};
    int states=0;
    result->flags=EVAL_RET_FLAG_FATAL;
    if (terminals!=4) return;
    x->gmin_index=sim_index(p,"gmin");
    if (!m->BSIM4tnomGiven) m->BSIM4tnom=c.CKTnomTemp;
    for (int j=0;j<NI;j++) {
        if (!dev->given[j] && !mid[j] && a->given[j]) {
            dev->given[j]=true;
            dev->value[j]=a->value[j];
        }
        if (dev->given[j] && BSIM4param(iid[j],&dev->value[j],&h->gen,NULL)) return;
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
#define THERMAL(field) size->thermal.field=m->field;
#include "thermal.h"
#undef THERMAL
    x->is_sky130=sky130(h,&a->model);
    x->is_planar=planar(h,&a->model);
    if (x->is_sky130) {
        x->sky_offset=sky_offset(dev);
        setup_sky130(sky_constants(dev),h,size,&a->model);
    }
    x->temp=c.CKTtemp;
    int nodes[]={0,1,2,3,h->BSIM4dNodePrime,h->BSIM4sNodePrime,h->BSIM4gNodePrime,
        h->BSIM4gNodeMid,h->BSIM4bNodePrime,h->BSIM4sbNode,h->BSIM4dbNode};
    for (int j=0;j<7;j++) x->collapse[j]=nodes[j+4]<4;
    // Cache only setup-owned offsets. Host mappings can change after setup.
    x->pub=(Publication){
        .no_tat=x->is_sky130 && no_tat(sky_constants(dev),m),
        .sign=m->BSIM4type, .scale=m->BSIM4type*h->BSIM4mult_q*h->BSIM4m,
        .d=nodes[4], .s=nodes[5], .g=nodes[6], .mid=nodes[7],
        .b=nodes[8], .sb=nodes[9], .db=nodes[10],
        .layout=(nodes[4]==4) | ((nodes[5]==5)<<1),
        .qg=h->BSIM4qg, .qd=h->BSIM4qd, .qs=h->BSIM4qs, .qb=h->BSIM4qb,
        .qmid=h->BSIM4qgmid, .qbs=h->BSIM4qbs, .qbd=h->BSIM4qbd
    };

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
    x->bound_self=0;
    result->flags=0;
}

// The setup shim models complex cells. BSIM4load only needs real cells.
#undef SMPmakeElt
#define SMPmakeElt(m,r,c) (&x->mat_r[(m)->index[r][c]])
static int bind_matrix(Instance *x,const BSIM4model *model,SMPmatrix *matrix) {
    BSIM4instance *here=&x->device;
#include "bind.h"
    return OK;
}

// Rebuild matrix aliases on first use and after relocation. NQS is
// rejected at setup, so the unused Q-node pointers are never loaded.
static void rebind(Instance *x,const BSIM4model *model) {
    Device *dev=(Device *)x;
    if (x->is_sky130) {
        uint8_t offset=sky_offset(dev);
        if (offset!=x->sky_offset) {
            memmove(dev->sky_storage+offset,dev->sky_storage+x->sky_offset,sizeof(HotSky130));
            x->sky_offset=offset;
        }
    }
    x->device.pParam=size_storage(dev);
    SMPmatrix matrix={0};
    for (int i=0;i<x->count;i++) {
        Entry e=x->active[i];
        matrix.index[e.row][e.col]=i;
    }
    bind_matrix(x,model,&matrix);
    x->bound_self=(uintptr_t)x;
}

// Quasi-static imaginary stamps of b4acld at omega=1. BSIM4load has
// already evaluated the device, including the bias-dependent overlaps.
static double gate_cap(const Instance *x) {
    const BSIM4instance *h=&x->device;
    return x->pub.mid==7 ? h->BSIM4cggb :
        h->BSIM4cggb+h->BSIM4cgdo+h->BSIM4cgso+h->pParam->BSIM4cgbo;
}

// Use the bound real pointers as compact indices, never as complex cells.
// A limiter-only request needs just one row at a time, in native column order.
static inline double *cap_cell(const Instance *x,const double *real,double *cells,double *row) {
    const int i=real-x->mat_r;
    return cells ? &cells[i] : &row[x->active[i].col];
}

static void limit_row(Instance *x,const double *diag,double *row,const double *delta) {
    int i=diag-x->mat_r;
    const int r=x->active[i].row;
    while (i>0 && x->active[i-1].row==r) i--;
    for (;i<x->count && x->active[i].row==r;i++) {
        int col=x->active[i].col;
        x->lq[r]+=row[col]*delta[col];
        row[col]=0;
    }
}

typedef struct {
    double GPgp, GPdp, GPsp, GPbp, DPdp, DPgp, DPsp, DPbp;
    double SPdp, SPgp, SPsp, SPbp, BPdp, BPgp, BPsp, BPbp;
    double DPdb, SPsb, DBdp, DBdb, SBsp, SBsb;
    double GMgm, GMdp, GMsp, GMbp, DPgm, SPgm, BPgm;
} CapValues;

// Each capacitor has a distinct cell, even with access nodes collapsed.
// Retain Berkeley's initial +0.0 before adding to any host destination.
static inline CapValues cap_values(const Instance *x,bool mid,bool body) {
    const BSIM4instance *h=&x->device;
    const bool forward=x->forward;
    CapValues caps={0};
    const double scale=h->BSIM4mult_q*h->BSIM4m;
    const double od=h->BSIM4cgdo, os=h->BSIM4cgso, ob=h->pParam->BSIM4cgbo;
    const double jd=h->BSIM4capbd, js=h->BSIM4capbs;
    // Reconstruct the source row in Berkeley's summation order before
    // exchanging drain and source. Junctions and overlaps stay physical.
    const double csd=-(h->BSIM4cddb+h->BSIM4cgdb+h->BSIM4cbdb);
    const double csg=-(h->BSIM4cdgb+h->BSIM4cggb+h->BSIM4cbgb);
    const double css=-(h->BSIM4cdsb+h->BSIM4cgsb+h->BSIM4cbsb);
    const double cdb=-(h->BSIM4cddb+h->BSIM4cdgb+h->BSIM4cdsb);
    const double gg=gate_cap(x);
    double gd=forward ? h->BSIM4cgdb : h->BSIM4cgsb;
    double gs=forward ? h->BSIM4cgsb : h->BSIM4cgdb;
    double dg=forward ? h->BSIM4cdgb : csg;
    double sg=forward ? csg : h->BSIM4cdgb;
    double bg=h->BSIM4cbgb;
    double dm=0, sm=0, bm=0;
    if (mid) {
        dm=-od;
        sm=-os;
        bm=-ob;
        caps.GMgm+=scale*(od+os+ob);
        caps.GMdp+=scale*dm;
        caps.GMsp+=scale*sm;
        caps.GMbp+=scale*bm;
    } else {
        gd-=od;
        gs-=os;
        dg-=od;
        sg-=os;
        bg-=ob;
    }
    const double dd=forward ? h->BSIM4cddb+jd+od : jd+od+css;
    const double ds=forward ? h->BSIM4cdsb : csd;
    const double sd=forward ? csd : h->BSIM4cdsb;
    const double ss=forward ? js+os+css : h->BSIM4cddb+js+os;
    double bd=forward ? h->BSIM4cbdb : h->BSIM4cbsb;
    double bs=forward ? h->BSIM4cbsb : h->BSIM4cbdb;
    double db=-(dg+dd+ds+dm), sb=-(sg+sd+ss+sm);
    if (body) {
        db=forward ? cdb : db+jd;
        sb=forward ? sb+js : cdb;
    } else {
        bd-=jd;
        bs-=js;
    }
    const double bb=forward ? -(bd+bg+bs+bm) : -(bg+bd+bs+bm);
    caps.GPgp+=scale*gg;
    caps.GPdp+=scale*gd;
    caps.GPsp+=scale*gs;
    caps.GPbp+=scale*-(gg+gd+gs);

    // Keep the signed zero imaginary conductances in the QS expressions.
    const double mi=h->BSIM4mult_i*h->BSIM4m, gm=forward ? 0.0 : -0.0;
    caps.DPdp+=scale*dd+mi*0.0;
    caps.DPgp+=scale*dg+mi*gm;
    caps.DPsp+=scale*ds-mi*0.0;
    caps.DPbp+=scale*db+mi*gm;
    if (mid) caps.DPgm+=scale*dm;
    if (body) caps.DPdb+=scale*-jd;
    caps.SPdp+=scale*sd-mi*0.0;
    caps.SPgp+=scale*sg-mi*gm;
    caps.SPsp+=scale*ss+mi*0.0;
    caps.SPbp+=scale*sb-mi*gm;
    if (mid) caps.SPgm+=scale*sm;
    if (body) caps.SPsb+=scale*-js;
    caps.BPdp+=scale*bd;
    caps.BPgp+=scale*bg;
    caps.BPsp+=scale*bs;
    caps.BPbp+=scale*bb;
    if (mid) caps.BPgm+=scale*bm;
    if (body) {
        caps.DBdp+=scale*-jd;
        caps.DBdb-=scale*-jd;
        caps.SBsp+=scale*-js;
        caps.SBsb-=scale*-js;
    }
    return caps;
}

static inline void cap_entries(Instance *x,double *cells,const double *delta) {
    const BSIM4instance *h=&x->device;
    double row[N];
    if (!cells) memset(row,0,sizeof row);
#define CAP(name) (*cap_cell(x,h->BSIM4##name##Ptr,cells,row)=caps.name)
#define END_ROW(diag) do { if (!cells) limit_row(x,h->BSIM4##diag##Ptr,row,delta); } while (0)
    const bool mid=x->pub.mid==7, body=x->pub.b==8;
    const CapValues caps=cap_values(x,mid,body);
    if (mid) {
        CAP(GMgm);
        CAP(GMdp);
        CAP(GMsp);
        CAP(GMbp);
        END_ROW(GMgm);
    }
    CAP(GPgp);
    CAP(GPdp);
    CAP(GPsp);
    CAP(GPbp);
    END_ROW(GPgp);
    CAP(DPdp);
    CAP(DPgp);
    CAP(DPsp);
    CAP(DPbp);
    if (mid) CAP(DPgm);
    if (body) CAP(DPdb);
    END_ROW(DPdp);
    CAP(SPdp);
    CAP(SPgp);
    CAP(SPsp);
    CAP(SPbp);
    if (mid) CAP(SPgm);
    if (body) CAP(SPsb);
    END_ROW(SPsp);
    CAP(BPdp);
    CAP(BPgp);
    CAP(BPsp);
    CAP(BPbp);
    if (mid) CAP(BPgm);
    END_ROW(BPbp);
    if (body) {
        CAP(DBdp);
        CAP(DBdb);
        END_ROW(DBdb);
        CAP(SBsp);
        CAP(SBsb);
        END_ROW(SBsb);
    }
#undef END_ROW
#undef CAP
}

// Emit in compact row order, including zero cells. The common fused
// batch adds directly to both host matrices without a temporary JQ.
static inline void sky130_caps(Instance *x,double *mat_q) {
    const CapValues caps=cap_values(x,false,true);
#define SKY_CAP(i,j,value) do { \
    if (mat_q) mat_q[i]=(value); \
    else { *x->jr[j]+=x->mat_r[i]; *x->jq[j]+=(value); } \
} while (0)
    switch (x->pub.layout) {
#include "sky130_caps.h"
    }
#undef SKY_CAP
}

// Scalar hosts can load repeatedly with different scales after eval returns.
// Reconstruct JQ from the evaluated device, keeping its storage call-local.
enum CapLoad { REACTIVE, TRANSIENT, BATCH_BOTH };
static void stamp_caps(Instance *x,const Card *card,enum CapLoad load,double alpha,
                       const double *delta) {
    // Never clear a full matrix for a residual or limiter-only request.
    if (!(x->jac_flags&CALC_REACT_JACOBIAN)) return;
    if (x->bound_self!=(uintptr_t)x) rebind(x,&card->model);
    double mat_q[NJ];
    if (x->is_sky130) {
        if (load==BATCH_BOTH && !delta) {
            sky130_caps(x,NULL);
            return;
        }
        sky130_caps(x,mat_q);
    } else {
        memset(mat_q,0,x->count*sizeof *mat_q);
        cap_entries(x,mat_q,NULL);
    }
    if (delta) for (int i=0;i<x->count;i++) {
        Entry e=x->active[i];
        x->lq[e.row]+=mat_q[i]*delta[e.col];
    }
    for (int i=0;i<x->count;i++) {
        int j=x->active[i].slot;
        if (load==TRANSIENT) {
            *x->jr[j]+=x->mat_r[i]+alpha*mat_q[i];
        } else if (load==BATCH_BOTH) {
            *x->jr[j]+=x->mat_r[i];
            *x->jq[j]+=mat_q[i];
        } else {
            *x->jq[j]+=alpha*mat_q[i];
        }
    }
}

static void noise(void *inst,void *model,double hz,double *out) {
    Device *dev=inst;
    memcpy(out,dev->power,sizeof dev->power);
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
    if (!(x->jac_flags&CALC_RESIST_JACOBIAN)) return;
    for (int i=0;i<x->count;i++) {
        int j=x->active[i].slot;
        *x->jr[j]+=x->mat_r[i];
    }
}
static void react(void *inst,void *model,double alpha) {
    stamp_caps(inst,model,REACTIVE,alpha,NULL);
}
static void tran(void *inst,void *model,double alpha) {
    Instance *x=inst;
    if (!(x->jac_flags&CALC_RESIST_JACOBIAN)) return;
    stamp_caps(x,model,TRANSIENT,alpha,NULL);
}

// Optional host extension, independent of the standard OSDI descriptor.
// Keep the device matrix hot through the last requested additive load.
typedef struct {
    void *inst, *model;
    double *solve, *prev, *next, *f, *q, *lr, *lq;
    uint32_t ret;
} BatchLane;

// Private V1 request shared with arena.rs. Descriptor calls stay exact.
#define EVAL_FAST_RESIDUAL (UINT32_C(1) << 31)

static bool planar(const BSIM4instance *h,const BSIM4model *model) {
    return h->BSIM4rgateMod==0 && h->BSIM4rbodyMod==0 &&
           model->BSIM4igcMod==0 && model->BSIM4igbMod==0;
}

static bool sky130(const BSIM4instance *h,const BSIM4model *model) {
    return h->BSIM4rgateMod==0 && h->BSIM4rbodyMod==1 &&
           model->BSIM4igcMod==0 && model->BSIM4igbMod==0 &&
           model->BSIM4rdsMod==0 && model->BSIM4capMod==2 &&
           model->BSIM4mobMod==0 && model->BSIM4dioMod==1 && model->BSIM4perMod==1 &&
           h->BSIM4trnqsMod==0 && h->BSIM4acnqsMod==0;
}

// Register allocation in the specialized load can change which NaN sign
// an operation propagates. Leave exceptional biases on the generic path.
static bool finite_bias(const CKTcircuit *c,bool restore_state) {
    if (!isfinite(c->CKTgmin) || !isfinite(c->CKTtemp)) return false;
    for (int j=0;j<N;j++) if (!isfinite(c->CKTrhsOld[j])) return false;
    if (restore_state) {
        for (int j=0;j<NS-1;j++) if (!isfinite(c->CKTstate0[j])) return false;
        if (!isfinite(c->instance->BSIM4von)) return false;
    }
    return true;
}

// State voltages are polarity-normalized and referenced to intrinsic S.
// Descending order matters when multiple states describe a collapsed pin.
static inline void limiter_delta(const Publication *p,const double *v,const double *s,double *delta) {
    const uint8_t nodes[]={0,p->b,p->g,p->d,p->db,0,p->sb,1,p->mid,2,0};
    memset(delta,0,N*sizeof *delta);
    for (int j=10;j>0;j--) if (j!=5)
        delta[nodes[j]]=v[p->s]+p->sign*s[j]-v[nodes[j]];
}

static inline void publish_charge(Instance *x,const double *s) {
    const Publication *p=&x->pub;
    memset(x->q,0,sizeof x->q);
    x->q[p->g]=p->scale*s[p->qg];
    x->q[p->d]=p->scale*s[p->qd];
    x->q[p->s]=p->scale*s[p->qs];
    x->q[p->b]=p->scale*s[p->qb];
    if (p->mid==7) x->q[7]=p->scale*s[p->qmid];
    if (p->b==8) {
        x->q[9]=p->scale*s[p->qbs];
        x->q[10]=p->scale*s[p->qbd];
    }
}

// A residual probe publishes no Jacobian. When limiting actually changed
// a bias, contract the requested corrections at that same bias using private
// scratch. Do not rerun the host callbacks or replace the probe's F/Q/state.
static int residual_correction(Instance *x,const CKTcircuit *c,const Sky130Bias *input,
                               bool calc_lq) {
    double delta[N], state[BSIM4numStates]={0};
    limiter_delta(&x->pub,c->CKTrhsOld,c->CKTstate0,delta);
    Instance scratch={.device=x->device,.pub=x->pub};
    CKTcircuit local=*c;
    local.instance=&scratch.device;
    local.CKTstate0=state;
    int error=sky130_limit_rhs(&local,false,input,delta,x->lr);
    if (!error && calc_lq) {
        scratch.forward=scratch.device.BSIM4mode>=0;
        const CapValues caps=cap_values(&scratch,false,true);
#define SKY_CAP(i,j,value) x->lq[x->active[i].row]+=(value)*delta[x->active[i].col]
        switch (x->pub.layout) {
#include "sky130_caps.h"
        }
#undef SKY_CAP
    }
    return error;
}

static void eval_batch(BatchLane *lanes,uint32_t count,OsdiSimParas *paras,
                       uint32_t flags,uint32_t jacobians,bool specialize) {
    if (count == 0 || !lanes || !paras) return;
    // V1 shares parameters and requests, but each lane can have its own card.
    const uint32_t both=CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN;
    const bool load_targets=lanes[0].f!=NULL;
    const uint32_t calc_jac=flags&both, load_jac=load_targets && jacobians ? calc_jac : 0;
    const bool calc_jq=flags&CALC_REACT_JACOBIAN, calc_lq=flags&CALC_REACT_LIM_RHS;
    const bool calc_op=flags&CALC_OP, calc_noise=flags&(CALC_NOISE|CALC_OP);
    // A refresh needs the full load even if the host defers the additive
    // loaders. LQ and operating points also read the intrinsic dQ/dV table.
    const bool rhs_only=(flags&(both|CALC_REACT_LIM_RHS|CALC_OP))==0;
    const bool residual=load_targets && !jacobians && (flags&EVAL_FAST_RESIDUAL) &&
        !calc_jac && !calc_noise && !(flags&ANALYSIS_NOISE);
    const double g_min=gmin(lanes[0].inst,paras);
    const bool restore_state=(flags&ENABLE_LIM) && !(flags&INIT_LIM);
    for (uint32_t k=0;k<count;k++) {
        BatchLane *lane=&lanes[k];
        const Card *a=lane->model;
        const BSIM4model *model=&a->model;
        Device *dev=lane->inst;
        Instance *x=&dev->hot;
        if (x->bound_self != (uintptr_t)x) rebind(x,model);
        BSIM4instance *h=&x->device;
        const double saved_von=h->BSIM4von;
        const int saved_mode=h->BSIM4mode;
        double v[N], rhs[N], s[BSIM4numStates], delta[N];
        CKTcircuit circuit={.CKTomega=1,.CKTmode=MODEDCTRANCURVE,.CKTgmin=g_min,
            .CKTstates={s},.CKTrhsOld=v,.CKTrhs=rhs,
            .limit=flags&ENABLE_LIM,.init=flags&INIT_LIM,.instance=h,.CKTtemp=x->temp};
        CKTcircuit *c=&circuit;
        for (int j=0;j<N;j++) v[j]=lane->solve[x->map[j]];
        x->jac_flags=0;
        if (restore_state) {
            for (int j=0;j<NS-1;j++) s[j]=lane->prev[x->state[j]];
            h->BSIM4von=lane->prev[x->state[NS-1]];
        }
        const bool fast=specialize && finite_bias(c,restore_state);
        const bool use_sky=fast && x->is_sky130;
        // SKY130 reads initial voltages from a shared zero history and
        // overwrites all published states. OP also reads untouched CQ slots.
        if (!use_sky || calc_op) {
            int start=restore_state ? NS-1 : 0;
            memset(s+start,0,(BSIM4numStates-start)*sizeof(double));
        }
        int error;
        Sky130Bias input;
        // Limit once. A finite limited bias still uses the scalar residual.
        // LR and LQ need derivatives only when a limiter actually fired.
        const bool finite_sky=use_sky && sky130_bias(c,sky_constants(dev),&x->pub,&input);
        const bool res=residual && finite_sky;
        const bool direct=use_sky && (rhs_only || res);
        if (!res) memset(rhs,0,sizeof rhs);
        if (res) {
            error=BSIM4load_sky130_res(c,&input,x->f,x->q);
            memset(x->lr,0,sizeof x->lr);
        } else if (direct)
            error=BSIM4load_sky130_rhs(c,calc_noise,&input,x->f,x->q,x->lr);
        else if (use_sky)
            error=BSIM4load_sky130(c,calc_noise,&input,x->mat_r);
        else {
            memset(x->mat_r,0,x->count*sizeof *x->mat_r);
            if (fast && x->is_planar)
                error=rhs_only ? BSIM4load_rhs_planar(&model->gen,c,calc_noise)
                               : BSIM4load_planar(&model->gen,c,calc_noise);
            else if (fast && rhs_only)
                error=BSIM4load_rhs(&model->gen,c,calc_noise);
            else
                error=BSIM4load(&model->gen,c,calc_noise);
        }
        if (error) goto done;
        if (lane->next) {
            for (int j=0;j<11;j++) lane->next[x->state[j]]=s[j];
            lane->next[x->state[11]]=h->BSIM4von;
        }
        memset(x->lq,0,sizeof x->lq);
        if (res && c->limited && (flags&(CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS))) {
            error=residual_correction(x,c,&input,calc_lq);
            if (error) goto done;
        }
        if (!direct) {
            publish_charge(x,s);
            // Native RHS = G*Vlimited - F. The direct loader has already
            // folded the same row-ordered products into F and LR.
            for (int r=0;r<N;r++) x->f[r]=-rhs[r];
            memset(x->lr,0,sizeof x->lr);
            if (!c->limited) {
                for (int j=0;j<x->count;j++) {
                    Entry e=x->active[j];
                    x->f[e.row]+=x->mat_r[j]*(v[e.col]-v[e.row]);
                }
            } else {
                limiter_delta(&x->pub,v,s,delta);
                for (int j=0;j<x->count;j++) {
                    Entry e=x->active[j];
                    int r=e.row, col=e.col;
                    double y=x->mat_r[j];
                    x->f[r]+=y*((v[col]-v[r])+(delta[col]-delta[r]));
                    x->lr[r]+=y*delta[col];
                }
            }
        }
        // The Berkeley mode is restored before the host calls a loader.
        if (calc_jq || (!res && c->limited && calc_lq)) x->forward=h->BSIM4mode>=0;
        if (calc_op) {
            for (int j=0;j<NO;j++) if (oid[j]) {
                IFvalue value;
                if (BSIM4ask(c,&h->gen,oid[j],&value,NULL)==OK) dev->op[j]=value.rValue;
            }
            dev->op[P_id-NP]=x->f[0];
            dev->op[P_vgs-NP]=v[1]-v[2];
            dev->op[P_vds-NP]=v[0]-v[2];
            dev->op[P_vbs-NP]=v[3]-v[2];
            // Match the additive stamp into an initially positive zero cell.
            dev->op[P_cgg-NP]=0.0+(h->BSIM4mult_q*h->BSIM4m)*gate_cap(x);
        }
        if (calc_noise) {
            Ndata data={.freq=1,.legacy=a->value[P_version].rValue==4.5};
            error=BSIM4noise(N_DENS,0,&model->gen,c,&data,dev->power);
            if (error) goto done;
            dev->op[P_corl_d-NP]=data.drain;
            dev->op[P_corl_g-NP]=data.gate;
            dev->op[P_corl_tau-NP]=data.tau;
            dev->op[P_corl_mode-NP]=h->BSIM4mode;
            dev->power[13]=x->pub.mid==7 ? dev->power[2] : 0;
            if (x->pub.mid==7) dev->power[2]=0;
        }
    done:
        h->BSIM4von=saved_von;
        h->BSIM4mode=saved_mode;
        if (error) {
            lane->ret=EVAL_RET_FLAG_FATAL;
            return;
        }
        x->jac_flags=calc_jac;
        lane->ret=c->limited ? EVAL_RET_FLAG_LIM : 0;
        // A fused batch can reuse JQ for limiting. Otherwise reduce one
        // row at a time without materializing a reactive matrix.
        const double *lim_delta=!res && c->limited && calc_lq ? delta : NULL;
        if (load_jac&CALC_REACT_JACOBIAN)
            stamp_caps(x,a,load_jac==both ? BATCH_BOTH : REACTIVE,1.0,lim_delta);
        else if (lim_delta)
            cap_entries(x,NULL,lim_delta);
        if (!load_targets) continue;
        // V1 targets are disjoint and start at +0. Preserve node order
        // within each field, including aliases after collapse.
        for (int j=0;j<N;j++) {
            uint32_t row=x->map[j];
            lane->f[row]+=x->f[j];
            lane->q[row]+=x->q[j];
        }
        if (c->limit && c->limited) {
            load_lr(x,lane->model,lane->lr);
            load_lq(x,lane->model,lane->lq);
        }
        if (load_jac==CALC_RESIST_JACOBIAN) resist(x,lane->model);
    }
}

// Keep the scalar descriptor's call local even if another loaded OSDI
// library exports the same V1 symbol for a different device layout.
#if defined(__ELF__) && defined(__GNUC__)
__attribute__((visibility("protected")))
#endif
void ZAMS_OSDI_EVAL_BATCH_V1(BatchLane *lanes, uint32_t count, OsdiSimParas *paras,
                             double time, uint32_t flags, uint32_t jacobians) {
    (void)time;
    eval_batch(lanes,count,paras,flags,jacobians,true);
}

// The standard descriptor evaluates one device and leaves additive loads
// to the host's separate callbacks. A null F target selects that path.
static uint32_t eval(void *handle,void *inst,void *card,OsdiSimInfo *info) {
    BatchLane lane={.inst=inst,.model=card,.solve=info->prev_solve,
        .prev=info->prev_state,.next=info->next_state};
    ZAMS_OSDI_EVAL_BATCH_V1(&lane,1,&info->paras,0,info->flags,0);
    return lane.ret;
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
    .jacobian_ptr_resist_offset=OFF(jr),.instance_size=sizeof(Device)+sizeof(Size),.model_size=sizeof(Card),
    .setup_model=setup_model,.setup_instance=setup,.access=access_param,.eval=eval,
    .load_residual_resist=load_f,.load_residual_react=load_q,
    .load_limit_rhs_resist=load_lr,.load_limit_rhs_react=load_lq,
    .load_jacobian_resist=resist,.load_jacobian_react=react,.load_jacobian_tran=tran,
    .num_noise_src=NN,.noise_sources=sources,.noise_source_type=types,
    .load_noise=noise,.load_noise_params=laws
}};
