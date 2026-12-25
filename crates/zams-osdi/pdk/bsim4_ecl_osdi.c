// SPDX-License-Identifier: Apache-2.0 OR MIT
#include <stdlib.h>
#if defined(__AVX2__)
#include <immintrin.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif
#ifdef _MSC_VER
#include <intrin.h>
#include <malloc.h>
#else
#include <stdatomic.h>
#include <pthread.h>
#endif
#include "bsim4_ecl_shim.h"
#include "bsim4_ecl_batch.h"

// Quasi-static D/G/S/B wrapper. Configured cards are shared read-only.
typedef struct { double mx_radius, reltol, abstol; bool ax_history_free, calibrated_defaults; } BypassOptions;
typedef struct { IFvalue value[NP]; bool given[NP]; BSIM4model model; BypassOptions bypass; } Card;

// Called only during private model setup. Each card retains its own immutable
// tolerances, including when several decks share a loaded descriptor.
#ifdef _MSC_VER
__declspec(dllexport)
#endif
void OSDI_ZAMS_SET_BYPASS_V1(void *card,double radius_uv,uint32_t history_free,
                             double reltol,double abstol) {
    ((Card *)card)->bypass=(BypassOptions){
        .mx_radius=radius_uv/1e6, .reltol=reltol, .abstol=abstol,
        .ax_history_free=history_free!=0, .calibrated_defaults=reltol==1e-4 && abstol==1e-12
    };
}

// Reserve 5% of the SPICE current convergence budget (ngspice 47,
// src/spicelib/devices/bsim4/b4ld.c, current convergence checks).
// Explicit tolerances apply to both presets. For the default pair keep
// the calibrated MX envelope and the tighter absolute-only AX floor.
static double current_budget(BypassOptions o,double id) {
    const double relative=o.calibrated_defaults ? 5e-4 : o.reltol;
    return 0.05*(o.abstol+relative*id);
}
enum { NS=12, NN=14, MAX_BYPASS=49 };
// Host-owned mirror for negotiated transient batches only. The host
// supplies 64-byte alignment and one pointer per compacted native lane.
#ifdef _MSC_VER
typedef struct __declspec(align(64)) {
#else
typedef struct __attribute__((aligned(64))) {
#endif
    uint8_t caps, layout;
    int8_t sign;
    uint8_t map[N], owned;
    double gmin, radius, half_slope, vtm, budget;
    double v[N], dv[N-1], state[NS], f[N], q[N], jr[45], jq[45];
} MxHot;
typedef struct { OsdiSimParas base; MxHot *const *entries; } MxParas;
const uint32_t ZAMS_OSDI_MX_HOT_V1=sizeof(MxHot);

typedef struct { uint8_t row,col,slot; } Entry;
typedef struct bsim4SizeDependParam Size;
#ifdef BSIM4_AX_SIMD
#include "bsim4_ecl_soa.h"
#endif
typedef struct {
    // Pointer-free, initialized doubles for identical-finger replay.
    // A residual load can overwrite every working buffer and device slope.
    double valid, caps, gmin, v[N], dv[N-1];
    double state[4], aux[NS-5], von;
    double half_slope, vtm, current_budget, f[N], q[N], jr[MAX_BYPASS], jq[MAX_BYPASS];
} Reference;

typedef struct { JunctionEntry slots[2]; } JunctionCache;
typedef struct {
    BSIM4instance device;
    double mat_r[NJ];
    double *jr[NJ], *jq[NJ];
    Entry active[NJ];
    int gmin_index;
    double f[N], q[N], lr[N], lq[N], temp;
    Publication pub;
    uint32_t map[N], state[NS], jac_flags;
    // Compare addresses without dereferencing pointers after relocation.
    uintptr_t bound_self;
    uint8_t count;
    bool collapse[7], forward, is_sky130, is_planar, soa_planar;
    uint8_t sky_offset;
    bool use_ref_jac;
    uint8_t junction_next[2];
    JunctionCache junction[2];
} Instance;
typedef char hot_size_limit[sizeof(Instance)<=4608 ? 1 : -1];

typedef struct {
    Instance hot;
    // Keep the setup tag and replay data near the hot publication map.
    // The host discovers the reference offset through the V2 export.
#ifdef BSIM4_AX_SIMD
    uint64_t param_id;
#endif
    Reference ref;
    // All exported opvars are real. Reuse the space formerly occupied by
    // their IFvalue vector payloads without over-aligning the host arena.
    unsigned char sky_storage[sizeof(HotSky130)+64-sizeof(uintptr_t)];
    IFvalue value[NI];
    double op[NO];
    bool given[NI];
    double power[NN];
    struct MxSlot *mx_slot;
    // A standard OSDI host leaves this null and owns an inline Size tail.
    // ZAMS supplies private scratch during setup, then interns its exact
    // contents in the configured card and installs the immutable address.
    Size *shared;
} Device;
typedef char size_slot_last[offsetof(Device,shared)+sizeof(Size *)==sizeof(Device) ? 1 : -1];
const uint32_t ZAMS_OSDI_BSIM4_OVERWRITE_V1=1;
// AX overwrite additionally requires identity state indices, separate JR/JQ
// and the input residency promise. Older hosts never opt in on AX.
#ifdef _MSC_VER
__declspec(dllexport)
#endif
const uint32_t OSDI_ZAMS_AX_RESIDENT_V1=1;
const uint32_t ZAMS_OSDI_SHARED_SIZE_V1=sizeof(Size);
// V1 always meant offset zero. Older hosts must never copy device pointers.
const uint32_t ZAMS_OSDI_BYPASS_WORDS_V2=sizeof(Reference)/sizeof(double);
const uint32_t ZAMS_OSDI_BYPASS_OFFSET_V2=offsetof(Device,ref);

static bool sky130(const BSIM4instance *h,const BSIM4model *model);
static bool planar(const BSIM4instance *h,const BSIM4model *model);
static bool soa_supported(const BSIM4instance *h,const BSIM4model *model);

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
    OSDI_ZAMS_SET_BYPASS_V1(card,100.,1,1e-4,1e-12);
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
    memset(&dev->ref,0,sizeof dev->ref);
    dev->mx_slot=NULL;
    x->use_ref_jac=false;
    memset(x->junction_next,0,sizeof x->junction_next);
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
    x->soa_planar=x->is_planar && soa_supported(h,&a->model);
    if (x->is_sky130 || x->soa_planar) {
        x->sky_offset=sky_offset(dev);
        memset(sky_constants(dev),0,sizeof(HotSky130));
        setup_sky130(sky_constants(dev),h,size,&a->model);
#ifdef BSIM4_AX_SIMD
        dev->param_id=ax_setup(sky_constants(dev),size,c.CKTtemp);
#endif
    }
    x->temp=c.CKTtemp;
    int nodes[]={0,1,2,3,h->BSIM4dNodePrime,h->BSIM4sNodePrime,h->BSIM4gNodePrime,
        h->BSIM4gNodeMid,h->BSIM4bNodePrime,h->BSIM4sbNode,h->BSIM4dbNode};
    for (int j=0;j<7;j++) x->collapse[j]=nodes[j+4]<4;
    // Cache only setup-owned offsets. Host mappings can change after setup.
    x->pub=(Publication){
        .finite_vcrit=isfinite(size->thermal.BSIM4vcrit),
        .no_tat=(x->is_sky130 || x->soa_planar) && no_tat(sky_constants(dev),m),
        .sign=m->BSIM4type, .scale=m->BSIM4type*h->BSIM4mult_q*h->BSIM4m,
        .d=nodes[4], .s=nodes[5], .g=nodes[6], .mid=nodes[7],
        .b=nodes[8], .sb=nodes[9], .db=nodes[10],
        .layout=(nodes[4]==4) | ((nodes[5]==5)<<1) | (x->soa_planar ? 4 : 0),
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
    // Use the tail of the fixed cell array for the disjoint inactive slots.
    if (x->is_sky130) {
        bool used[NJ]={0};
        for (int i=0;i<x->count;i++) used[x->active[i].slot]=true;
        for (int i=0,j=x->count;i<NJ;i++) if (!used[i]) x->active[j++].slot=i;
    }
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
    if (x->is_sky130 || x->soa_planar) {
        uint8_t offset=sky_offset(dev);
        if (offset!=x->sky_offset) {
            // Only a relocated, differently aligned image needs a repair.
            // Copy via aligned storage because the two byte ranges overlap.
            HotSky130 saved;
            memcpy(&saved,dev->sky_storage+x->sky_offset,sizeof saved);
            memcpy(dev->sky_storage+offset,&saved,sizeof saved);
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
static inline CapValues cap_components(const CapInputs *h,bool forward,bool mid,bool body,
        double scale,double mi,double gg,double od,double os,double ob,double jd,double js) {
    CapValues caps={0};
    // Reconstruct the source row in Berkeley's summation order before
    // exchanging drain and source. Junctions and overlaps stay physical.
    const double csd=-(h->BSIM4cddb+h->BSIM4cgdb+h->BSIM4cbdb);
    const double csg=-(h->BSIM4cdgb+h->BSIM4cggb+h->BSIM4cbgb);
    const double css=-(h->BSIM4cdsb+h->BSIM4cgsb+h->BSIM4cbsb);
    const double cdb=-(h->BSIM4cddb+h->BSIM4cdgb+h->BSIM4cdsb);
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
    const double gm=forward ? 0.0 : -0.0;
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

static inline CapValues cap_values(const Instance *x,bool mid,bool body) {
    const BSIM4instance *h=&x->device;
    const CapInputs in={h->BSIM4cggb,h->BSIM4cgdb,h->BSIM4cgsb,
        h->BSIM4cdgb,h->BSIM4cddb,h->BSIM4cdsb,h->BSIM4cbgb,h->BSIM4cbdb,h->BSIM4cbsb};
    return cap_components(&in,x->forward,mid,body,h->BSIM4mult_q*h->BSIM4m,
        h->BSIM4mult_i*h->BSIM4m,gate_cap(x),h->BSIM4cgdo,h->BSIM4cgso,h->pParam->BSIM4cgbo,
        h->BSIM4capbd,h->BSIM4capbs);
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
    const CapValues caps=cap_values(x,false,x->pub.b==8);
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
// Fused batch refreshes and hits already have the compact reactive matrix.
enum CapLoad { REACTIVE, TRANSIENT, BATCH_BOTH };
static void stamp_caps(Instance *x,const Card *card,enum CapLoad load,double alpha,
                       const double *delta) {
    // Never clear a full matrix for a residual or limiter-only request.
    if (!(x->jac_flags&CALC_REACT_JACOBIAN)) return;
    if (x->bound_self!=(uintptr_t)x) rebind(x,&card->model);
    Reference *ref=&((Device *)x)->ref;
    double scratch[NJ];
    double *mat_q=x->use_ref_jac ? ref->jq : scratch;
    const double *mat_r=x->use_ref_jac ? ref->jr : x->mat_r;
    if (!x->use_ref_jac && x->is_sky130) {
        if (load==BATCH_BOTH && !delta) {
            sky130_caps(x,NULL);
            return;
        }
        sky130_caps(x,mat_q);
    } else if (!x->use_ref_jac) {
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
            *x->jr[j]+=mat_r[i]+alpha*mat_q[i];
        } else if (load==BATCH_BOTH) {
            *x->jr[j]+=mat_r[i];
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
    const Reference *ref=&((Device *)x)->ref;
    const double *mat_r=x->use_ref_jac ? ref->jr : x->mat_r;
    for (int i=0;i<x->count;i++) {
        int j=x->active[i].slot;
        *x->jr[j]+=mat_r[i];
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

enum { BIT_JAC=CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN, BIT_REVERSE=1, BIT_FAST=2, BIT_TABLE=16 };

static bool planar(const BSIM4instance *h,const BSIM4model *model) {
    return h->BSIM4rgateMod==0 && h->BSIM4rbodyMod==0 &&
           model->BSIM4igcMod==0 && model->BSIM4igbMod==0;
}

static bool soa_supported(const BSIM4instance *h,const BSIM4model *model) {
    return h->BSIM4rgateMod==0 &&
           model->BSIM4igcMod==0 && model->BSIM4igbMod==0 &&
           model->BSIM4rdsMod==0 && model->BSIM4capMod==2 &&
           model->BSIM4mobMod==0 && model->BSIM4dioMod==1 &&
           h->BSIM4trnqsMod==0 && h->BSIM4acnqsMod==0;
}

static bool sky130(const BSIM4instance *h,const BSIM4model *model) {
    return h->BSIM4rbodyMod==1 && model->BSIM4perMod==1 && soa_supported(h,model);
}

// Register allocation in the specialized load can change which NaN sign
// an operation propagates. Leave exceptional biases on the generic path.
static inline bool finite_values(const double *v,int n) {
    int j=0;
#if defined(__AVX2__)
    const __m256i exponent=_mm256_set1_epi64x(INT64_C(0x7ff0000000000000));
    __m256i bad=_mm256_setzero_si256();
    for (;j+4<=n;j+=4) {
        __m256i bits=_mm256_castpd_si256(_mm256_loadu_pd(v+j));
        bad=_mm256_or_si256(bad,_mm256_cmpeq_epi64(_mm256_and_si256(bits,exponent),exponent));
    }
    if (!_mm256_testz_si256(bad,bad)) return false;
#elif defined(__SSE2__)
    // SSE2 is always present on the x86-64 baseline. Compare only the
    // exponent so a NaN payload never enters a signaling comparison.
    const __m128d exponent=_mm_set1_pd(INFINITY);
    __m128d bad=_mm_setzero_pd();
    for (;j+2<=n;j+=2) {
        __m128d bits=_mm_and_pd(_mm_loadu_pd(v+j),exponent);
        bad=_mm_or_pd(bad,_mm_cmpeq_pd(bits,exponent));
    }
    if (_mm_movemask_pd(bad)) return false;
#endif
    for (;j<n;j++) if (!isfinite(v[j])) return false;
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
                               bool calc_lq,const AxLane *row) {
    double delta[N], state[BSIM4numStates]={0};
    limiter_delta(&x->pub,c->CKTrhsOld,c->CKTstate0,delta);
    Instance scratch={.device=x->device,.pub=x->pub};
    CKTcircuit local=*c;
    local.instance=&scratch.device;
    local.CKTstate0=state;
    int error=row ? sky130_ax_limit(&local,row,input,delta,x->lr)
                  : sky130_limit_rhs(&local,false,input,delta,x->lr);
    if (!error && calc_lq) {
        scratch.forward=scratch.device.BSIM4mode>=0;
        const CapValues caps=cap_values(&scratch,false,x->pub.b==8);
#define SKY_CAP(i,j,value) x->lq[x->active[i].row]+=(value)*delta[x->active[i].col]
        switch (x->pub.layout) {
#include "sky130_caps.h"
        }
#undef SKY_CAP
    }
    return error;
}

// A zero delta still needs the same current kernel and signed zeros.
// A common-mode translation can preserve rounded source-relative voltages
// yet change a subtraction in G*V. Check those differences on shifts only.
static bool exact_drops(const Instance *x,const double *v,const double *bias) {
    const Reference *ref=&((const Device *)x)->ref;
    if (memcmp(bias,ref->dv,sizeof ref->dv)) return false;
    for (int j=0;j<x->count;j++) {
        Entry e=x->active[j];
        double a=v[e.col]-v[e.row], b=ref->v[e.col]-ref->v[e.row];
        if (memcmp(&a,&b,sizeof a)) return false;
    }
    return true;
}

// Mirror only ordinary SKY130 anchors. Other hosts and older adapters
// continue using the pointer-free V2 image for native replay.
static void mirror_reference(const Instance *x,MxHot *hot,double radius) {
    const Reference *ref=&((const Device *)x)->ref;
    hot->caps=0;
    static const uint8_t counts[]={33,39,39,45};
    if (!x->is_sky130 || !ref->valid || x->pub.layout>=4 || x->count!=counts[x->pub.layout] ||
        !isfinite(x->device.pParam->thermal.BSIM4vcrit) || !(CONSTvt0+CONSTvt0>=0.01)) return;
    for (int i=0;i<NS;i++) if (x->state[i]!=(uint32_t)i) return;
    for (int i=0;i<N;i++) {
        if (x->map[i]>N) return;
        hot->map[i]=x->map[i];
    }
    hot->layout=x->pub.layout;
    hot->sign=x->pub.sign;
    hot->gmin=ref->gmin;
    hot->radius=radius;
    memcpy(hot->v,ref->v,sizeof hot->v);
    memcpy(hot->dv,ref->dv,sizeof hot->dv);
    memcpy(hot->state,ref->state,sizeof ref->state);
    memcpy(hot->state+4,ref->aux,sizeof ref->aux);
    hot->state[11]=ref->von;
    memcpy(hot->f,ref->f,sizeof hot->f);
    memcpy(hot->q,ref->q,sizeof hot->q);
    hot->caps=(uint8_t)ref->caps;
    if ((hot->caps&BIT_JAC)==BIT_JAC) {
        hot->half_slope=ref->half_slope;
        hot->vtm=ref->vtm;
        hot->budget=ref->current_budget;
        memcpy(hot->jr,ref->jr,x->count*sizeof(double));
        memcpy(hot->jq,ref->jq,x->count*sizeof(double));
    }
}

// The interior kernel already filled F, Q and JR in reference order.
// Finish the tangent without installing any interpolated fields in h.
static void interior_tangent(Instance *x,const MxSample *m,const MxTerms *t,bool forward,BypassOptions options) {
    Reference *ref=&((Device *)x)->ref;
    const BSIM4instance *h=&x->device;
    const double ob=h->pParam->BSIM4cgbo, gg=t->caps.BSIM4cggb+t->cgdo+t->cgso+ob;
    const CapValues caps=cap_components(&t->caps,forward,false,true,h->BSIM4mult_q*h->BSIM4m,
        h->BSIM4mult_i*h->BSIM4m,gg,t->cgdo,t->cgso,ob,t->capbd,t->capbs);
#define SKY_CAP(i,j,value) ref->jq[i]=(value)
    switch (x->pub.layout) {
#include "sky130_caps.h"
    }
#undef SKY_CAP
    const double scale=fabs(h->BSIM4m*h->BSIM4mult_i);
    const double id=scale*fabs(m->value.y[0]);
    ref->current_budget=current_budget(options,id);
    ref->vtm=h->pParam->thermal.BSIM4vtm;
    const double slope=scale*(fabs(m->dg.y[0])+fabs(m->dd.y[0])+fabs(m->db.y[0])+
        fabs(t->gbd)+fabs(t->gbs)+fabs(m->dg.y[1])+fabs(m->dd.y[1])+
        fabs(m->db.y[1])+fabs(m->dg.y[2])+fabs(m->dg.y[3]));
    ref->half_slope=0.5*slope;
}

// Store the scaled nonlinear slopes while the full device is available.
// Linear access resistors have no Taylor remainder.
static void save_reference(Instance *x,const double *v,const double *bias,
                           const double *s,double g_min,uint32_t caps,MxHot *hot,BypassOptions options,
                           double von,bool published) {
    const BSIM4instance *h=&x->device;
    Reference *ref=&((Device *)x)->ref;
    memcpy(ref->state,s,sizeof ref->state);
    memcpy(ref->aux,s+4,sizeof ref->aux);
    memcpy(ref->dv,bias,sizeof ref->dv);
    memcpy(ref->v,v,sizeof ref->v);
    ref->gmin=g_min;
    ref->von=von;
    ref->caps=caps;
    ref->valid=true;
    if (published) {
        if (hot) mirror_reference(x,hot,options.mx_radius);
        return;
    }
    memcpy(ref->f,x->f,sizeof ref->f);
    memcpy(ref->q,x->q,sizeof ref->q);
    if (caps&CALC_RESIST_JACOBIAN)
        memcpy(ref->jr,x->mat_r,x->count*sizeof(double));
    if (caps&CALC_REACT_JACOBIAN) {
        if (x->is_sky130) sky130_caps(x,ref->jq);
        else {
            memset(ref->jq,0,x->count*sizeof(double));
            cap_entries(x,ref->jq,NULL);
        }
    }
    if ((caps&BIT_JAC)==BIT_JAC) {
        const double scale=fabs(h->BSIM4m*h->BSIM4mult_i);
        const double id=scale*fabs(h->BSIM4cd);
        ref->current_budget=current_budget(options,id);
        ref->vtm=h->pParam->thermal.BSIM4vtm;
        const double slope=scale*(fabs(h->BSIM4gm)+fabs(h->BSIM4gds)+fabs(h->BSIM4gmbs)+
            fabs(h->BSIM4gbd)+fabs(h->BSIM4gbs)+fabs(h->BSIM4gbgs)+fabs(h->BSIM4gbds)+
            fabs(h->BSIM4gbbs)+fabs(h->BSIM4ggidlg)+fabs(h->BSIM4ggislg));
        ref->half_slope=0.5*slope;
    }
    if (hot) mirror_reference(x,hot,options.mx_radius);
}

static void generic_taylor(const Instance *x,const Reference *ref,const double *dv,
                           double *f,double *q) {
    memcpy(f,ref->f,sizeof ref->f);
    memcpy(q,ref->q,sizeof ref->q);
    for (int j=0;j<x->count;j++) {
        Entry e=x->active[j];
        f[e.row]+=ref->jr[j]*dv[e.col];
        q[e.row]+=ref->jq[j]*dv[e.col];
    }
}

// The four setup layouts fix the row-major order of every product,
// including diagonal and zero terms. Accumulate each row in a register.
static void sky130_current(unsigned layout,const double *matrix,const double *v,
                           const double *rhs,double *restrict f) {
    switch (layout) {
#include "sky130_current.h"
    }
}

static void sky130_taylor(unsigned layout,const Reference *ref,const double *dv,
                          double *restrict f,double *restrict q) {
    switch (layout) {
#include "sky130_taylor.h"
    }
}

// Finish the bias on a miss too: the full load may publish a new reference.
typedef enum { MISS, EXACT, MOVED } Bypass;
static Bypass motion(const Instance *x,const double *v,double *bias,bool *eligible,bool reuse,
                     uint32_t preset,double v_bypass,BypassOptions options,double *dv) {
    const Reference *ref=&((const Device *)x)->ref;
    const Publication *p=&x->pub;
    double delta_max=0;
    if (!reuse) {
        double source=v[p->s];
        for (int j=0;j<p->s;j++) bias[j]=v[j]-source;
        for (int j=p->s+1;j<N;j++) bias[j-1]=v[j]-source;
        *eligible=finite_values(bias,N-1);
        return MISS;
    }
    dv[p->s]=0.;
    for (int j=0,i=0;j<N;j++) if (j!=p->s) {
        double value=v[j]-v[p->s];
        if (!isfinite(value)) {
            *eligible=false;
            return MISS;
        }
        bias[i]=value;
        dv[j]=value-ref->dv[i];
        double d=fabs(dv[j]);
        if (d>delta_max) delta_max=d;
        i++;
    }
    if (delta_max>v_bypass) return MISS;
    if (delta_max==0.0) return exact_drops(x,v,bias) ? EXACT : MISS;
    if (((uint32_t)ref->caps&BIT_JAC)!=BIT_JAC) return MISS;
    const double swing=MAX(delta_max,MAX(fabs(dv[p->g]-dv[p->d]),
                           MAX(fabs(dv[p->b]-dv[p->d]),fabs(dv[p->db]-dv[p->d]))));
    const double budget=preset==EVAL_BYPASS_AX && options.calibrated_defaults
        ? 0.05*options.abstol : ref->current_budget;
    // Keep the division last: a cached reciprocal changes boundary decisions.
    const double remainder=ref->half_slope*swing*swing/ref->vtm;
    return remainder < budget ? MOVED : MISS;
}

static bool predict(const Instance *x,const double *dv,double *f,double *q) {
    const Reference *ref=&((const Device *)x)->ref;
    const Publication *p=&x->pub;
    if (x->is_sky130) sky130_taylor(p->layout,ref,dv,f,q);
    else generic_taylor(x,ref,dv,f,q);
    return finite_values(f,N) && finite_values(q,N);
}

// Each direction uses up to 16 independently published 346 KiB planes.
// Once visible, neither keys nor knots are ever replaced or modified.
enum { MX_SLOTS=64, MX_GS=113, MX_DS=49, MX_BS=16, MX_READY=1 };
// Retain the original rounded spacing when extending the body grid.
static const double mx_gstep=3.96/(MX_GS-1), mx_dstep=1.98/(MX_DS-1),
                    mx_bstep=2.10/12, mx_bmax=0.675;
// Same order as SkyChannel: Ids, Isub, Igidl, Igisl, Qg, Qd, Qb, von.
typedef char knot_size[sizeof(MxKnot)==64 && sizeof(SkyChannel)==64 ? 1 : -1];
typedef struct { MxKnot knot[MX_DS][MX_GS]; } MxPlane;

#ifdef _MSC_VER
// The Windows target is x64. Volatile loads with a compiler barrier
// have acquire ordering there, including on older MSVC without stdatomic.
typedef volatile long MxState;
static long mx_acquire(MxState *s) { long v=*s; _ReadWriteBarrier(); return v; }
static void mx_publish(MxState *s) { _InterlockedExchange(s,MX_READY); }
static volatile long mx_lock;
static void mx_enter(void) { while (_InterlockedExchange(&mx_lock,1)) _mm_pause(); }
static void mx_leave(void) { _InterlockedExchange(&mx_lock,0); }
#else
typedef atomic_int MxState;
static int mx_acquire(MxState *s) { return atomic_load_explicit(s,memory_order_acquire); }
static void mx_publish(MxState *s) { atomic_store_explicit(s,MX_READY,memory_order_release); }
static pthread_mutex_t mx_lock=PTHREAD_MUTEX_INITIALIZER;
static void mx_enter(void) { pthread_mutex_lock(&mx_lock); }
static void mx_leave(void) { pthread_mutex_unlock(&mx_lock); }
#endif

typedef struct MxSlot {
    MxState state;
    uint64_t hash;
    bool asymmetric;
    MxState ready[2*MX_BS];
    MxPlane *plane[2*MX_BS];
    SkyChannelKey key;
} MxSlot;
// Append only: devices cache slot addresses for their entire lifetime.
typedef struct MxChunk MxChunk;
#ifdef _MSC_VER
typedef MxChunk *volatile MxChunkPtr;
static MxChunk *mx_next(MxChunkPtr *p) {
    MxChunk *next=*p;
    _ReadWriteBarrier();
    return next;
}
static void mx_link(MxChunkPtr *p,MxChunk *next) {
    _InterlockedExchangePointer((void *volatile *)p,next);
}
#else
typedef _Atomic(MxChunk *) MxChunkPtr;
static MxChunk *mx_next(MxChunkPtr *p) {
    return atomic_load_explicit(p,memory_order_acquire);
}
static void mx_link(MxChunkPtr *p,MxChunk *next) {
    atomic_store_explicit(p,next,memory_order_release);
}
#endif
struct MxChunk { MxSlot slots[MX_SLOTS]; MxChunkPtr next; };
static MxChunk mx_registry;

static MxChunk *mx_next_or_grow(MxChunk *chunk) {
    MxChunk *next=mx_next(&chunk->next);
    if (next) return next;
    mx_enter();
    next=mx_next(&chunk->next);
    if (!next) {
        next=calloc(1,sizeof *next);
        if (next) {
#ifndef _MSC_VER
            atomic_init(&next->next,NULL);
            for (int i=0;i<MX_SLOTS;i++) {
                atomic_init(&next->slots[i].state,0);
                for (int b=0;b<2*MX_BS;b++) atomic_init(&next->slots[i].ready[b],0);
            }
#endif
            mx_link(&chunk->next,next);
        }
    }
    mx_leave();
    return next;
}

static void mx_free(MxPlane *plane) {
#ifdef _MSC_VER
    _aligned_free(plane);
#else
    free(plane);
#endif
}

static void mx_release(void) {
    MxChunk *chunk=&mx_registry;
    while (chunk) {
        MxChunk *next=mx_next(&chunk->next);
        for (int i=0;i<MX_SLOTS;i++)
            for (int b=0;b<2*MX_BS;b++)
                mx_free(chunk->slots[i].plane[b]);
        if (chunk!=&mx_registry) free(chunk);
        chunk=next;
    }
}

static uint64_t mx_hash(uint64_t hash,const void *data,size_t bytes) {
    const unsigned char *p=data;
    for (size_t i=0;i<bytes;i++) hash=(hash^p[i])*UINT64_C(1099511628211);
    return hash;
}

static MxSlot *mx_slot(Device *dev,const HotSky130 *hot,const Size *size) {
    // The immutable registry lives for the DSO lifetime. Resolve once per
    // setup, comparing actual channel inputs even for non-interned sizes.
    if (dev->mx_slot) return dev->mx_slot;
    const SkyChannelKey key=sky130_channel_key(hot,size,dev->hot.temp);
    const uint64_t hash=mx_hash(UINT64_C(14695981039346656037),&key,sizeof key);
    for (MxChunk *chunk=&mx_registry;chunk;chunk=mx_next_or_grow(chunk)) {
        for (int i=0;i<MX_SLOTS;i++) {
            MxSlot *t=&chunk->slots[i];
            if (mx_acquire(&t->state)!=MX_READY) {
                mx_enter();
                if (mx_acquire(&t->state)!=MX_READY) {
                    if (t==&mx_registry.slots[0] && atexit(mx_release)) {
                        mx_leave();
                        return NULL;
                    }
                    t->key=key;
                    t->hash=hash;
                    // Equal leakage models can exchange D/S on a folded plane.
                    // Distinct physical parameters need their own reverse samples.
#define MX_DIFF(f) (size->BSIM4##f##gidl!=size->BSIM4##f##gisl)
                    t->asymmetric=!hot->no_gidl && (MX_DIFF(a) || MX_DIFF(b) || MX_DIFF(c) ||
                        MX_DIFF(e) || MX_DIFF(r) || MX_DIFF(k) || MX_DIFF(f));
#undef MX_DIFF
                    mx_publish(&t->state);
                }
                mx_leave();
            }
            if (t->hash==hash && !memcmp(&t->key,&key,sizeof key)) {
                dev->mx_slot=t;
                return t;
            }
        }
    }
    return NULL;
}

static const MxPlane *mx_plane(MxSlot *t,int b,CKTcircuit *c,const HotSky130 *hot) {
    if (mx_acquire(&t->ready[b])==MX_READY) return t->plane[b];
    // Compute privately so unrelated planes can populate concurrently.
#ifdef _MSC_VER
    MxPlane *plane=_aligned_malloc(sizeof *plane,64);
#else
    MxPlane *plane=aligned_alloc(64,sizeof *plane);
#endif
    if (!plane) return NULL;
    const bool reverse=b>=MX_BS;
    const double vb=-1.95+(b%MX_BS)*mx_bstep;
    for (int d=0;d<MX_DS;d++) for (int g=0;g<MX_GS;g++) {
        const double vd=d*mx_dstep, vg=-1.98+g*mx_gstep;
        const double shift=reverse ? -vd : 0.;
        SkyChannel k=sky130_channel(c,hot,c->instance->pParam,false,
                                    vg+shift,reverse ? -vd : vd,vb+shift);
        for (int i=0;i<8;i++) if (!isfinite(k.value[i])) {
            // A bad knot is reproducible for this immutable key. Publish
            // a null plane so the exact fallback won't rebuild it per lane.
            mx_free(plane);
            plane=NULL;
            goto publish;
        }
        memcpy(plane->knot[d][g].y,k.value,sizeof k.value);
    }
publish:
    mx_enter();
    if (mx_acquire(&t->ready[b])!=MX_READY) {
        t->plane[b]=plane;
        mx_publish(&t->ready[b]);
        plane=NULL;
    }
    const MxPlane *result=t->plane[b];
    mx_leave();
    if (plane) mx_free(plane);
    return result;
}

// Cardinal Hermite basis and its derivative in volts. At either end
// extrapolate the missing neighbor quadratically, so the endpoint slope
// is one-sided and the adjacent interior knot retains its centered slope.
typedef struct { int first; double w[4], dw[4]; } MxBasis;
static void mx_ghost(double *w,bool left) {
    if (left) {
        double ghost=w[0];
        w[0]=w[1]+3.*ghost; w[1]=w[2]-3.*ghost; w[2]=w[3]+ghost; w[3]=0.;
    } else {
        double ghost=w[3];
        w[3]=w[2]+3.*ghost; w[2]=w[1]-3.*ghost; w[1]=w[0]+ghost; w[0]=0.;
    }
}

static inline MxBasis mx_basis(double p,int n,double step,bool jacobian) {
    int i=(int)p;
    if (i>=n-1) i=n-2;
    double t=fmin(1.,p-i),u=1.-t;
    MxBasis a={i-1,{-0.5*t*u*u,u*(1.+t-1.5*t*t),t*(1.+u-1.5*u*u),-0.5*u*t*t},{0}};
    if (jacobian) {
        a.dw[0]=-0.5*u*(1.-3.*t);
        a.dw[1]=t*(4.5*t-5.);
        a.dw[2]=u*(5.-4.5*u);
        a.dw[3]=0.5*t*(3.*t-2.);
        for (int j=0;j<4;j++) a.dw[j]/=step;
    }
    if (i==0 || i==n-2) {
        a.first=i==0 ? 0 : n-4;
        mx_ghost(a.w,i==0);
        if (jacobian) mx_ghost(a.dw,i==0);
    }
    return a;
}

typedef struct { double vg, vd, vb; bool reverse; } MxBias;
static bool mx_bias(const Sky130Bias *bias,MxBias *out) {
    // Reverse D/S before indexing. Native publication exchanges the rows
    // and columns back, leaving junctions and overlaps on physical pins.
    const double shift=bias->vds<0. ? bias->vds : 0.;
    const double vg=bias->vgs-shift, vd=fabs(bias->vds), vb=bias->vbs-shift;
    *out=(MxBias){vg,vd,vb,bias->vds<0.};
    return vg>=-1.98 && vg<=1.98 && vd<=1.98 && vb>=-1.95 && vb<=mx_bmax;
}


#if !defined(__AVX2__) || defined(BSIM4_ECL_PARITY)
static inline void mx_channel_scalar(const MxPlane *lo,const MxPlane *hi,double t,
                                     MxBasis g,MxBasis d,bool jacobian,MxSample *out) {
    *out=(MxSample){0};
    for (int r=0;r<4;r++) {
        const MxKnot *l=&lo->knot[d.first+r][g.first];
        const MxKnot *h=&hi->knot[d.first+r][g.first];
        MxKnot row={0}, dg={0}, db={0};
        for (int j=0;j<4;j++) for (int k=0;k<8;k++) {
            double diff=h[j].y[k]-l[j].y[k];
            double y=l[j].y[k]+t*diff;
            row.y[k]+=g.w[j]*y;
            if (jacobian) {
                dg.y[k]+=g.dw[j]*y;
                db.y[k]+=g.w[j]*diff;
            }
        }
        for (int k=0;k<8;k++) {
            out->value.y[k]+=d.w[r]*row.y[k];
            if (jacobian) {
                out->dg.y[k]+=d.w[r]*dg.y[k];
                out->dd.y[k]+=d.dw[r]*row.y[k];
                out->db.y[k]+=d.w[r]*db.y[k]/mx_bstep;
            }
        }
    }
}
#endif

// Each lane follows one channel component through the original j and r
// reductions. Keep the per-row body division and both initial +0 sums.
static void mx_channel_value(const MxPlane *lo,const MxPlane *hi,double t,
                             MxBias bias,MxSample *out) {
    const MxBasis g=mx_basis((bias.vg+1.98)/mx_gstep,MX_GS,mx_gstep,false);
    const MxBasis d=mx_basis(bias.vd/mx_dstep,MX_DS,mx_dstep,false);
#if defined(__AVX2__)
    const __m256d fraction=_mm256_set1_pd(t);
    for (int k=0;k<8;k+=4) {
        __m256d value=_mm256_setzero_pd();
        for (int r=0;r<4;r++) {
            const MxKnot *l=&lo->knot[d.first+r][g.first];
            const MxKnot *h=&hi->knot[d.first+r][g.first];
            __m256d row=_mm256_setzero_pd();
            for (int j=0;j<4;j++) {
                __m256d low=_mm256_load_pd(l[j].y+k);
                __m256d diff=_mm256_sub_pd(_mm256_load_pd(h[j].y+k),low);
                __m256d y=_mm256_add_pd(low,_mm256_mul_pd(fraction,diff));
                row=_mm256_add_pd(row,_mm256_mul_pd(_mm256_set1_pd(g.w[j]),y));
            }
            value=_mm256_add_pd(value,_mm256_mul_pd(_mm256_set1_pd(d.w[r]),row));
        }
        _mm256_storeu_pd(out->value.y+k,value);
    }
#else
    mx_channel_scalar(lo,hi,t,g,d,false,out);
#endif
}

static void mx_channel_jac(const MxPlane *lo,const MxPlane *hi,double t,
                           MxBias bias,MxSample *out) {
    const MxBasis g=mx_basis((bias.vg+1.98)/mx_gstep,MX_GS,mx_gstep,true);
    const MxBasis d=mx_basis(bias.vd/mx_dstep,MX_DS,mx_dstep,true);
#if defined(__AVX2__)
    const __m256d fraction=_mm256_set1_pd(t), step=_mm256_set1_pd(mx_bstep);
    for (int k=0;k<8;k+=4) {
        __m256d value=_mm256_setzero_pd(), dg=value, dd=value, db=value;
        for (int r=0;r<4;r++) {
            const MxKnot *l=&lo->knot[d.first+r][g.first];
            const MxKnot *h=&hi->knot[d.first+r][g.first];
            __m256d row=_mm256_setzero_pd(), row_g=row, row_b=row;
            for (int j=0;j<4;j++) {
                __m256d low=_mm256_load_pd(l[j].y+k);
                __m256d diff=_mm256_sub_pd(_mm256_load_pd(h[j].y+k),low);
                __m256d y=_mm256_add_pd(low,_mm256_mul_pd(fraction,diff));
                __m256d w=_mm256_set1_pd(g.w[j]);
                row=_mm256_add_pd(row,_mm256_mul_pd(w,y));
                row_g=_mm256_add_pd(row_g,_mm256_mul_pd(_mm256_set1_pd(g.dw[j]),y));
                row_b=_mm256_add_pd(row_b,_mm256_mul_pd(w,diff));
            }
            __m256d w=_mm256_set1_pd(d.w[r]);
            value=_mm256_add_pd(value,_mm256_mul_pd(w,row));
            dg=_mm256_add_pd(dg,_mm256_mul_pd(w,row_g));
            dd=_mm256_add_pd(dd,_mm256_mul_pd(_mm256_set1_pd(d.dw[r]),row));
            db=_mm256_add_pd(db,_mm256_div_pd(_mm256_mul_pd(w,row_b),step));
        }
        _mm256_storeu_pd(out->value.y+k,value);
        _mm256_storeu_pd(out->dg.y+k,dg);
        _mm256_storeu_pd(out->dd.y+k,dd);
        _mm256_storeu_pd(out->db.y+k,db);
    }
#else
    mx_channel_scalar(lo,hi,t,g,d,true,out);
#endif
}

static bool mx_channel(Device *dev,CKTcircuit *c,const HotSky130 *hot,MxBias bias,
                       bool jacobian,MxSample *out) {
    const Size *size=c->instance->pParam;
    MxSlot *slot=mx_slot(dev,hot,size);
    if (!slot) return false;
    const double p=(bias.vb+1.95)/mx_bstep;
    const int b=p>=MX_BS-1 ? MX_BS-2 : (int)p;
    const double t=fmin(1.,p-b);
    const int plane=b+(bias.reverse && slot->asymmetric ? MX_BS : 0);
    const MxPlane *lo=mx_plane(slot,plane,c,hot);
    if (!lo) return false;
    const MxPlane *hi=mx_plane(slot,plane+1,c,hot);
    if (!hi) return false;
    if (jacobian) mx_channel_jac(lo,hi,t,bias,out);
    else mx_channel_value(lo,hi,t,bias,out);
    if (bias.reverse && !slot->asymmetric) {
        // Return leakage in physical pin order for both publication paths.
        MxKnot *rows[]={&out->value,&out->dg,&out->dd,&out->db};
        for (int i=0;i<(jacobian ? 4 : 1);i++) {
            double tmp=rows[i]->y[2];
            rows[i]->y[2]=rows[i]->y[3];
            rows[i]->y[3]=tmp;
        }
    }
    return true;
}

// Strict comparisons leave rounded fade boundaries to mx_edge.
static inline bool mx_interior(MxBias bias) {
    return fabs(bias.vg)<1.98-mx_gstep && bias.vd<1.98-mx_dstep &&
           bias.vb>-1.95+0.5*mx_bstep && bias.vb<mx_bmax-0.5*mx_bstep;
}

// Multiply the face weights and differentiate their product at corners.
static void mx_fade(double u,double du,int axis,double *w,double dw[3]) {
    if (u>=1.) return;
    const double s=u*u*(3.-2.*u);
    for (int i=0;i<3;i++) dw[i]*=s;
    dw[axis]+=*w*6.*u*(1.-u)*du;
    *w*=s;
}

static int mx_edge(CKTcircuit *c,const Sky130Bias *input,MxBias bias,MxSample *m,double *matrix) {
    double w=1., dw[3]={0};
    mx_fade((bias.vg+1.98)/mx_gstep, 1./mx_gstep,0,&w,dw);
    mx_fade((1.98-bias.vg)/mx_gstep,-1./mx_gstep,0,&w,dw);
    mx_fade((1.98-bias.vd)/mx_dstep,-1./mx_dstep,1,&w,dw);
    mx_fade((bias.vb+1.95)*2./mx_bstep, 2./mx_bstep,2,&w,dw);
    mx_fade((mx_bmax-bias.vb)*2./mx_bstep,-2./mx_bstep,2,&w,dw);
    if (w==1.) return OK;

    BSIM4instance *h=c->instance;
    if (!matrix) {
        const SkyChannel e=sky130_channel(c,input->hot,h->pParam,false,
                                          input->vgs,input->vds,input->vbs);
        for (int k=0;k<8;k++) m->value.y[k]=e.value[k]+w*(m->value.y[k]-e.value[k]);
        return OK;
    }
    // Read the intrinsic rows before the table loader overwrites the
    // scratch RHS and matrix. Only leakage slopes use physical D/S pins.
    memset(c->CKTrhs,0,N*sizeof(double));
    int error=BSIM4load_sky130(c,false,input,matrix);
    if (error) return error;
    const MxKnot e={{h->BSIM4cd,h->BSIM4csub,h->BSIM4Igidl,h->BSIM4Igisl,
                     h->BSIM4qgate,h->BSIM4qdrn,h->BSIM4qbulk,h->BSIM4von}};
    const MxKnot dg={{h->BSIM4gm,h->BSIM4gbgs,h->BSIM4ggidlg,h->BSIM4ggislg,
                      h->BSIM4cggb,h->BSIM4cdgb,h->BSIM4cbgb}};
    const MxKnot dd={{h->BSIM4gds,h->BSIM4gbds,
                      bias.reverse ? h->BSIM4ggidls : h->BSIM4ggidld,
                      bias.reverse ? h->BSIM4ggisls : h->BSIM4ggisld,
                      h->BSIM4cgdb,h->BSIM4cddb,h->BSIM4cbdb}};
    const MxKnot db={{h->BSIM4gmbs,h->BSIM4gbbs,h->BSIM4ggidlb,h->BSIM4ggislb,
                      h->BSIM4cgbb,h->BSIM4cdbb,h->BSIM4cbbb}};
    for (int k=0;k<8;k++) {
        const double diff=m->value.y[k]-e.y[k];
        m->value.y[k]=e.y[k]+w*diff;
        m->dg.y[k]=dg.y[k]+w*(m->dg.y[k]-dg.y[k])+diff*dw[0];
        m->dd.y[k]=dd.y[k]+w*(m->dd.y[k]-dd.y[k])+diff*dw[1];
        m->db.y[k]=db.y[k]+w*(m->db.y[k]-db.y[k])+diff*dw[2];
    }
    return OK;
}

static void mx_install(BSIM4instance *h,const MxSample *m,bool reverse) {
    h->BSIM4von=m->value.y[7];
    h->BSIM4cd=m->value.y[0];
    h->BSIM4gm=m->dg.y[0];
    h->BSIM4gds=m->dd.y[0];
    h->BSIM4gmbs=m->db.y[0];
    h->BSIM4csub=m->value.y[1];
    h->BSIM4gbgs=m->dg.y[1];
    h->BSIM4gbds=m->dd.y[1];
    h->BSIM4gbbs=m->db.y[1];
    // The native stamps reverse Isub with the channel. Leakage stays on
    // physical pins. The folded reference pin has slope -(dg + dd + db).
    h->BSIM4Igidl=m->value.y[2];
    h->BSIM4ggidlg=m->dg.y[2];
    h->BSIM4ggidlb=m->db.y[2];
    h->BSIM4ggidld=reverse ? -(m->dg.y[2]+m->dd.y[2]+m->db.y[2]) : m->dd.y[2];
    h->BSIM4Igisl=m->value.y[3];
    h->BSIM4ggislg=m->dg.y[3];
    h->BSIM4ggislb=m->db.y[3];
    h->BSIM4ggisls=reverse ? m->dd.y[3] : -(m->dg.y[3]+m->dd.y[3]+m->db.y[3]);
    h->BSIM4qgate=m->value.y[4];
    h->BSIM4qdrn=m->value.y[5];
    h->BSIM4qbulk=m->value.y[6];
#define MX_ROW(pin,i) do { \
    h->BSIM4c##pin##gb=m->dg.y[i]; \
    h->BSIM4c##pin##db=m->dd.y[i]; \
    h->BSIM4c##pin##sb=-(m->dg.y[i]+m->dd.y[i]+m->db.y[i]); \
} while (0)
    MX_ROW(g,4);
    MX_ROW(d,5);
    MX_ROW(b,6);
#undef MX_ROW
}

// Use the physical post-limiter junction drops, even in reverse mode.
// All branch selectors apart from these bits are immutable at setup.
static inline JunctionHit junction_pin(Instance *x,int pin,double voltage) {
    JunctionEntry *slots=x->junction[pin].slots;
    // 0 and 1 fill the two slots. 2 and 3 alternate eviction victims.
    unsigned next=x->junction_next[pin];
    for (unsigned i=0;i<next && i<2;i++)
        if (!memcmp(&slots[i].voltage,&voltage,sizeof voltage))
            return (JunctionHit){slots+i,true};
    JunctionEntry *entry=slots+(next&1);
    x->junction_next[pin]=next<2 ? next+1 : (next^1);
    entry->voltage=voltage;
    return (JunctionHit){entry,false};
}

static inline JunctionLookup junction_lookup(Instance *x,const Sky130Bias *input) {
    return (JunctionLookup){junction_pin(x,0,input->vsbs),
                            junction_pin(x,1,input->vdbs-input->vds)};
}

// First contributions reproduce the additive +0.0 seed, including -0.0.
// Compact rows can alias at tied pins, collapsed nodes and ground.
static inline void publish_pair(const Instance *x,double *a,double *b,
                                const double *u,const double *v) {
    static const uint32_t identity[N]={0,1,2,3,4,5,6,7,8,9,10};
    if (!memcmp(x->map,identity,sizeof identity)) {
        for (int j=0;j<N;j++) {
            a[j]=0.0+u[j];
            b[j]=0.0+v[j];
        }
        return;
    }
    uint32_t seen=0;
    for (int j=0;j<N;j++) {
        uint32_t r=x->map[j], bit=UINT32_C(1)<<r;
        if (seen&bit) {
            a[r]+=u[j];
            b[r]+=v[j];
        } else {
            a[r]=0.0+u[j];
            b[r]=0.0+v[j];
            seen|=bit;
        }
    }
}

// Host ownership survives residual misses even when tangent residency
// does not. Unknown storage (including restores and rebinds) is fully
// cleared. For a nonresident owned stamp repair only dirty inactive cells.
static void overwrite_reference(Instance *x,const Reference *ref,bool resident,bool owned) {
    double *jr=x->jr[0], *jq=x->jq[0];
    if (!resident && !owned) {
        memset(jr,0,NJ*sizeof(double));
        memset(jq,0,NJ*sizeof(double));
    } else if (!resident) {
        for (int i=x->count;i<NJ;i++) {
            const int j=x->active[i].slot;
            uint64_t a,b;
            memcpy(&a,jr+j,sizeof a);
            memcpy(&b,jq+j,sizeof b);
            if (a|b) jr[j]=jq[j]=0.0;
        }
    }
#define SKY_CAP(i,j,value) do { jr[j]=0.0+ref->jr[i]; jq[j]=0.0+ref->jq[i]; } while (0)
    switch (x->pub.layout) {
#include "sky130_caps.h"
    }
#undef SKY_CAP
}

static inline void prefetch_lane(const BatchLane *lane,bool replay) {
#if defined(__GNUC__) || defined(__clang__)
    const Device *dev=lane->inst;
    __builtin_prefetch(dev->hot.map,0,3);
    __builtin_prefetch(&dev->hot.pub,0,3);
    __builtin_prefetch(&dev->hot.bound_self,0,3);
    __builtin_prefetch(&dev->ref,0,3);
    __builtin_prefetch(&((const Card *)lane->model)->bypass,0,3);
    __builtin_prefetch(lane->solve,0,3);
    if (replay) {
        __builtin_prefetch(lane->prev,0,3);
        __builtin_prefetch(dev->ref.dv,0,3);
        __builtin_prefetch(dev->ref.f,0,3);
        __builtin_prefetch(dev->ref.jr,0,3);
        __builtin_prefetch(dev->ref.jq,0,3);
    }
#else
    (void)lane;
    (void)replay;
#endif
}

static inline void sky_states(const Sky130Bias *p,double *s) {
    s[0]=p->vbs-p->vds; s[1]=p->vbs; s[2]=p->vgs; s[3]=p->vds;
    s[4]=p->vdbs; s[5]=p->vdbs-p->vds; s[6]=p->vsbs;
    s[7]=p->vges; s[8]=p->vgms; s[9]=p->vses; s[10]=p->vdes;
}

enum { AX_BATCH=16 };
typedef struct {
    void (*run)(AxLane *,int);
    int width;
} AxKernel;

#ifdef BSIM4_AX_SIMD
#include "sky130_ax_count.h"
// The optional current stage shares one compact queue across vector
// widths. No storage or pointer escapes this worker's V1 call.
typedef struct {
    double iv[AX_CARRY][AX_BATCH];
    AxLane *lanes[AX_BATCH];
    int used;
} AxPending;

static void ax_current1(AxLane *lane,const double *iv) {
    const HotSky130 *hot=lane->hot;
    const Size *pParam=lane->size;
#include "sky130_ax_iv_scalar.h"
    lane->out.value[0]=cdrain;
    lane->out.value[1]=BSIM4csub;
}

#define AX_WIDTH 4
#include "bsim4_ecl_ax.h"
#define AX_WIDTH 8
#include "bsim4_ecl_ax.h"

// The eight-lane path calls AVX2 for short tails. GCC 15 can also emit
// narrow EVEX inserts (AVX-512VL) even with just target("avx512f").
static const AxKernel *ax_select_kernel(bool avx2,bool avx512f,bool avx512vl) {
    static const AxKernel four={ax_channel_avx2,4}, eight={ax_channel_avx512,8};
    if (!avx2) return NULL;
    return avx512f && avx512vl ? &eight : &four;
}
#endif

static const AxKernel *ax_kernel(void) {
#ifdef BSIM4_AX_SIMD
    return ax_select_kernel(__builtin_cpu_supports("avx2"),__builtin_cpu_supports("avx512f"),
                            __builtin_cpu_supports("avx512vl"));
#else
    return NULL;
#endif
}

// Stage only through the limiter and bypass decision. This is the same
// prepass for scalar and packed loads. Each lane retains its own history,
// publication map and card. No host callback is repeated when a group ends.
typedef struct {
    double saved_von;
    int saved_mode;
    uint32_t caps;
    bool resident, fast, soa, candidate, exact, eligible, inside, hit, moved, res, preserve, touched;
    double v[N], s[BSIM4numStates];
    CKTcircuit circuit;
    Sky130Bias input;
    MxBias folded;
    AxLane *channel;
    double bias[N-1], predicted_f[N], predicted_q[N];
} PreparedLane;

static inline void prepare_device(PreparedLane *p,BSIM4instance *h,bool restore,double threshold) {
    p->touched=true;
    p->saved_von=h->BSIM4von;
    p->saved_mode=h->BSIM4mode;
    if (restore) h->BSIM4von=threshold;
}

// soa_supported() fixes the structural switches. Polarity is normalized
// by the limiter, and each row supplies its own hot constants and size.
// Only the need for analytical partials separates two eligible misses.
typedef struct { PreparedLane *last; int count; } AxGroup;

static void run_ax(const AxKernel *kernel,AxGroup group,AxLane *rows) {
    // A lone tail resumes at the scalar load with its already limited
    // bias. This also covers a singleton group and its private correction.
    if ((group.count & (kernel->width-1))==1) {
        group.last->channel=NULL;
        --group.count;
    }
    if (group.count) kernel->run(rows,group.count);
}

static unsigned prepare_batch(PreparedLane *work,AxLane *rows,BatchLane *lanes,uint32_t count,
                              MxHot *const *entries,double g_min,uint32_t flags,
                              bool specialize,bool residual,bool overwrite,const AxKernel *kernel) {
    const uint32_t calc_jac=flags&BIT_JAC;
    const bool calc_op=flags&CALC_OP, calc_noise=flags&(CALC_NOISE|CALC_OP);
    const bool load_targets=lanes[0].f!=NULL;
    const bool restore_state=(flags&ENABLE_LIM) && !(flags&INIT_LIM);
    const uint32_t preset=flags&(EVAL_BYPASS_AX|EVAL_BYPASS_MX);
    const bool mx_tran=preset==EVAL_BYPASS_MX && (flags&ANALYSIS_TRAN);
    const bool ax_tran=preset==EVAL_BYPASS_AX && (flags&ANALYSIS_TRAN);
    const bool cache=preset!=0 && load_targets && !calc_noise && !(flags&(ANALYSIS_NOISE|INIT_LIM));
    const double v_bypass=preset==EVAL_BYPASS_AX ? 1e-6 : preset==EVAL_BYPASS_MX ? 1e-4 : 0.;
    const bool ax=overwrite && ax_tran;
    const bool replay=ax && restore_state && !(flags&EVAL_RESET_BYPASS);
    AxGroup values={0}, partials={0};
    unsigned ready=0;
    do {
        unsigned k=ready++;
        if (k+1<count) prefetch_lane(lanes+k+1,replay);
        BatchLane *lane=lanes+k;
        PreparedLane *p=work+k;
        const Card *a=lane->model;
        const BypassOptions options=a->bypass;
        const BSIM4model *model=&a->model;
        Device *dev=lane->inst;
        Instance *x=&dev->hot;
        const bool rebound=x->bound_self!=(uintptr_t)x;
        if (rebound) rebind(x,model);
        MxHot *hot=entries && overwrite ? entries[k] : NULL;
        if (hot && (rebound || (flags&EVAL_RESET_BYPASS))) hot->caps=hot->owned=0;
        const bool miss=hot && (lane->ret&MX_MISS);
        p->resident=overwrite && !rebound && !(flags&EVAL_RESET_BYPASS) &&
            (lane->ret&RET_JAC_RESIDENT);
        BSIM4instance *h=&x->device;
        p->touched=false;
        double *v=p->v, *s=p->s;
        for (int j=0;j<N;j++) v[j]=lane->solve[x->map[j]];
        if (restore_state) {
            // Only negotiated AX guarantees an identity state mapping.
            if (ax) memcpy(s,lane->prev,NS*sizeof(double));
            else for (int j=0;j<NS;j++) s[j]=lane->prev[x->state[j]];
        }
        const double threshold=restore_state ? s[NS-1] : 0.;
        const bool fast=specialize && isfinite(g_min) && isfinite(x->temp) &&
            finite_values(v,N) && (!restore_state || finite_values(s,NS));
        const bool use_sky=fast && x->is_sky130;
        const bool soa=use_sky || (fast && x->soa_planar && (kernel || residual) && !mx_tran);
        p->soa=soa;
        const bool mx=mx_tran && use_sky;
        Reference *ref=&dev->ref;
        uint32_t caps=0;
        bool compatible=false, reuse=false;
        // Some generic distributed-gate/body configurations exceed the
        // compact replay budget. Their ordinary matrix still has NJ slots.
        const bool candidate=cache && fast && x->count<=MAX_BYPASS;
        if (preset && (flags&EVAL_RESET_BYPASS)) ref->valid=false;
        if (candidate) {
            const bool reverse=restore_state && s[3]<0;
            caps=calc_jac | (residual && soa ? BIT_FAST : 0) |
                (reverse ? BIT_REVERSE : 0);
            const uint32_t prior=ref->caps;
            // A table tangent is never a reference for ax. Both reuse
            // paths require the right kernel, Jacobians and gmin.
            compatible=!miss && ref->valid && (!(prior&BIT_TABLE) || mx_tran) &&
                (!((caps^prior)&BIT_FAST) || (prior&BIT_JAC)==BIT_JAC) &&
                !(calc_jac&~prior) && !memcmp(&g_min,&ref->gmin,sizeof g_min);
            // Strict AX and the pre-limiter shortcut require the complete
            // restored history, including signed zeros.
            reuse=compatible && !((caps^prior)&BIT_REVERSE) &&
                (!restore_state || (!memcmp(s,ref->state,sizeof ref->state) &&
                                     !memcmp(s+4,ref->aux,sizeof ref->aux) &&
                                     !memcmp(&threshold,&ref->von,sizeof(double))));
        }
        p->candidate=candidate;
        p->fast=fast;
        p->channel=NULL;
        p->hit=p->moved=p->res=p->preserve=p->inside=p->eligible=false;
        // At identical pins and complete limiter history even the pre-pass
        // would only recreate the cached next state.
        p->exact=reuse && !memcmp(v,ref->v,sizeof p->v);
        if (p->exact) {
            p->hit=true;
            // Publication only needs these flags on exact replay.
            p->circuit.limit=p->circuit.limited=p->circuit.cutoff=false;
            continue;
        }
        p->circuit=(CKTcircuit){.CKTomega=1,.CKTmode=MODEDCTRANCURVE,.CKTgmin=g_min,
            .CKTstates={s},.CKTrhsOld=v,
            .limit=flags&ENABLE_LIM,.init=flags&INIT_LIM,.instance=h,.CKTtemp=x->temp};
        CKTcircuit *c=&p->circuit;
        // SKY130 reads initial voltages from a shared zero history and
        // overwrites all published states. OP also reads untouched CQ slots.
        if (!soa || calc_op) {
            int start=restore_state ? NS-1 : 0;
            memset(s+start,0,(BSIM4numStates-start)*sizeof(double));
        }
        Sky130Bias *input=&p->input;
        // Limit once. A finite limited bias still uses the direct residual.
        // LR and LQ need derivatives only when a limiter actually fired.
        // On identity-limited replay the working device is never read or
        // written. Defer restoring its history until a load needs it.
        const bool identity=use_sky && preset && restore_state &&
            sky130_identity(v,s,threshold,sky_constants(dev),&x->pub,input);
        if (!identity) prepare_device(p,h,restore_state,threshold);
        const bool finite_sky=soa && (identity || sky130_bias(c,sky_constants(dev),&x->pub,input));
        p->res=residual && finite_sky;

        MxBias *folded=&p->folded;
        bool eligible=candidate && !c->limited && (!soa || finite_sky);
        const bool inside=mx && eligible && mx_bias(input,folded);
        // Only an unlimited pre-pass establishes the physical orientation.
        // SAMPLE starts from zero history even for a reverse device.
        if (mx && eligible)
            caps=(caps&~BIT_REVERSE) | (folded->reverse ? BIT_REVERSE : 0);
        if (mx && eligible && compatible) {
            const uint32_t prior=ref->caps;
            const Sky130Bias old={.vgs=ref->state[h->BSIM4vgs],.vds=ref->state[h->BSIM4vds],
                                  .vbs=ref->state[h->BSIM4vbs]};
            MxBias a;
            const bool was_inside=mx_bias(&old,&a);
            reuse=(input->vds<0.)==((prior&BIT_REVERSE)!=0) &&
                inside==was_inside && a.reverse==folded->reverse &&
                (!inside || (int)((a.vb+1.95)/mx_bstep)==(int)((folded->vb+1.95)/mx_bstep));
        }
        if (ax_tran && options.ax_history_free && use_sky && eligible) {
            const bool reverse=input->vds<0.;
            caps=(caps&~BIT_REVERSE) | (reverse ? BIT_REVERSE : 0);
            reuse=compatible && reverse==(ref->state[3]<0.);
        }
        // A residual miss with a live Newton reference cannot save a new
        // bias. For a refresh, bypass with reuse=false only collects drops.
        p->preserve=eligible && !calc_jac && ref->valid && ((uint32_t)ref->caps&BIT_JAC);
        if (eligible && !(miss && p->preserve)) {
            double dv[N];
            Bypass result=motion(x,v,p->bias,&eligible,reuse,preset,mx ? options.mx_radius : v_bypass,options,dv);
            if (result==MOVED && !predict(x,dv,p->predicted_f,p->predicted_q)) result=MISS;
            p->hit=result!=MISS;
            p->moved=result==MOVED;
        }
        p->eligible=eligible;
        p->inside=inside;
        p->caps=caps;
        if (identity && !p->hit) prepare_device(p,h,true,threshold);
        // Only the specialized quasi-static loads are infallible. Never
        // prepare subsequent lanes across a possible generic load error.
        if (!kernel || !finite_sky) break;
        if (!p->hit) {
            // A limited probe consumes the same partials privately, without
            // replacing the resident Newton reference or touching its slots.
            // Ordinary V1 residuals must reproduce Berkeley's rounded
            // G*V - RHS. Only FAST_RESIDUAL authorizes direct currents.
            const bool jac=!residual || (c->limited && (flags&(CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS)));
            // Keep Newton and probe groups in the same order so they share
            // setup tiles. Only private corrections grow from the far end.
            AxLane *row;
            if (jac && residual) {
                if (!partials.count) partials.last=p;
                row=rows+AX_BATCH-1-partials.count++;
            } else {
                values.last=p;
                row=rows+values.count++;
            }
            p->channel=row;
            row->jacobian=jac;
            row->exact_rhs=!residual && !calc_jac && !(flags&CALC_REACT_LIM_RHS);
#ifdef BSIM4_AX_SIMD
            row->param_id=dev->param_id;
#endif
            row->hot=input->hot;
            row->size=h->pParam;
            row->CKTtemp=x->temp;
            row->vgs=input->vgs;
            row->vds=input->vds;
            row->vbs=input->vbs;
            // The single bulk uses limited Vbs for both physical junctions.
            // Preserve the unmodified Vdbs/Vsbs history in input.
            row->vsbs=use_sky ? input->vsbs : input->vbs;
            row->vdbs=use_sky ? input->vdbs : input->vbs;
            row->CKTgmin=g_min;
            row->no_tat=x->pub.no_tat;
            row->allow_cutoff=use_sky && eligible && p->res;
            row->cutoff=false;
        }
    } while (kernel && ready<count && ready<AX_BATCH);
    if (values.count) run_ax(kernel,values,rows);
    if (partials.count) run_ax(kernel,partials,rows+AX_BATCH-partials.count);
    return ready;
}

static void eval_batch_impl(BatchLane *lanes,uint32_t count,OsdiSimParas *paras,
                            uint32_t flags,uint32_t jacobians,bool specialize,const AxKernel *kernel) {
    if (count == 0 || !lanes || !paras) return;
    MxHot *const *entries=NULL;
    if ((flags&(EVAL_OVERWRITE|EVAL_MX_HOT))==(EVAL_OVERWRITE|EVAL_MX_HOT) && lanes[0].f) {
        entries=((const MxParas *)paras)->entries;
        flags&=~EVAL_MX_HOT;
    }
    const double g_min=gmin(lanes[0].inst,paras);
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
    const uint32_t preset=flags&(EVAL_BYPASS_AX|EVAL_BYPASS_MX);
    const bool mx_tran=preset==EVAL_BYPASS_MX && (flags&ANALYSIS_TRAN);
    const uint32_t ordinary=ANALYSIS_TRAN|ENABLE_LIM|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|
        CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS|BIT_JAC|EVAL_BYPASS_MX|EVAL_BYPASS_AX|EVAL_OVERWRITE|
        EVAL_REPORT_HITS|EVAL_FAST_RESIDUAL|EVAL_RESET_BYPASS;
    const bool ax_tran=preset==EVAL_BYPASS_AX && (flags&ANALYSIS_TRAN);
    const bool overwrite=load_targets && (mx_tran || ax_tran) && (flags&EVAL_OVERWRITE) && !(flags&~ordinary)
        && (load_jac==both || !calc_jac);
    const bool ax=overwrite && ax_tran;
    if (!specialize || (preset&EVAL_BYPASS_MX) || !load_targets || calc_noise || (flags&ANALYSIS_NOISE) ||
        !(calc_jac || residual || (!jacobians && (flags&(CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL)))))
        kernel=NULL;
    PreparedLane work[AX_BATCH];
    AxLane rows[AX_BATCH];
    unsigned next=0, ready=0;
    for (uint32_t k=0;k<count;k++) {
        if (next==ready) {
            ready=prepare_batch(work,rows,lanes+k,count-k,entries ? entries+k : NULL,
                                g_min,flags,specialize,residual,overwrite,kernel);
            next=0;
        }
        PreparedLane *p=work+next++;
        BatchLane *lane=lanes+k;
        const Card *a=lane->model;
        const BypassOptions options=a->bypass;
        const BSIM4model *model=&a->model;
        Device *dev=lane->inst;
        Instance *x=&dev->hot;
        Reference *ref=&dev->ref;
        BSIM4instance *h=&x->device;
        MxHot *hot=entries && overwrite ? entries[k] : NULL;
        CKTcircuit *c=&p->circuit;
        double rhs[N], delta[N], *v=p->v, *s=p->s;
        c->CKTrhs=rhs;
        double *predicted_f=p->predicted_f, *predicted_q=p->predicted_q;
        const bool fast=p->fast, use_sky=fast && x->is_sky130, candidate=p->candidate;
        const bool resident=p->resident, eligible=p->eligible, preserve=p->preserve;
        bool hit=p->hit, moved=p->moved, res=p->res, table=false, interior=false, table_res=false;
        int error=OK;
        if (p->exact) {
            if (lane->next) {
                for (int j=0;j<4;j++) lane->next[x->state[j]]=ref->state[j];
                for (int j=4;j<NS-1;j++) lane->next[x->state[j]]=ref->aux[j-4];
                lane->next[x->state[NS-1]]=ref->von;
            }
            goto done;
        }
        const Sky130Bias *input=&p->input;
        MxBias *folded=&p->folded;
        MxSample sample;
        table=eligible && p->inside && !hit && mx_channel(dev,c,input->hot,*folded,calc_jac!=0,&sample);
        if (table) {
            const bool inside_cell=mx_interior(*folded);
            interior=inside_cell && overwrite && calc_jac==both && isfinite(sample.value.y[7]);
            if (!inside_cell)
                error=mx_edge(c,input,*folded,&sample,calc_jac ? x->mat_r : NULL);
            if (error) goto done;
            if (!calc_jac) res=true;
        }
        // Edge blending also leaves a complete value sample. A probe
        // must never replace a live Newton reference, even at a new gmin.
        table_res=table && overwrite && res && isfinite(sample.value.y[7]);
        JunctionLookup lookup=table ? junction_lookup(x,input) : (JunctionLookup){0};
        const bool direct=res || (p->soa && rhs_only);
        if (!res && !(hit && p->soa)) memset(rhs,0,sizeof rhs);
        if (hit && p->soa) {
            sky_states(input,s);
            error=OK;
        } else if (table_res) {
            error=sky130_table_res(c,sample.value.y,input,
                preserve ? predicted_f : ref->f,preserve ? predicted_q : ref->q,lookup);
        } else if (res) {
            if (p->channel) {
                c->cutoff=p->channel->cutoff;
#ifdef BSIM4_ECL_PARITY
                if (c->cutoff) ++sky130_cutoff_calls;
#endif
                error=BSIM4load_soa_rhs(c,p->channel,input,x->f,x->q);
            } else {
                const double *values=table ? sample.value.y : NULL;
                error=BSIM4load_sky130_res(c,use_sky && eligible && preset!=0 && !table,
                                           values,input,x->f,x->q,lookup);
            }
            if (!overwrite || c->limited) memset(x->lr,0,sizeof x->lr);
        } else if (interior) {
            MxTerms terms;
            error=sky130_interior(c,false,input,ref->jr,lookup,&sample,&terms,ref->f,ref->q);
            if (!error) interior_tangent(x,&sample,&terms,!folded->reverse,options);
        } else if (table) {
            mx_install(h,&sample,folded->reverse);
            error=BSIM4load_sky130_table(c,false,input,x->mat_r,lookup);
        } else if (direct && p->channel)
            error=BSIM4load_soa_exact(c,p->channel,input,x->f,x->q,x->lr);
        else if (direct)
            error=BSIM4load_sky130_rhs(c,calc_noise,input,x->f,x->q,x->lr);
        else if (p->channel)
            error=sky130_ax_matrix(c,p->channel,input,x->mat_r);
        else if (p->soa)
            error=BSIM4load_sky130(c,calc_noise,input,x->mat_r);
        else {
            memset(x->mat_r,0,x->count*sizeof *x->mat_r);
            if (hit)
                error=BSIM4load_bypass(&model->gen,c,false);
            else if (fast && x->is_planar)
                error=rhs_only ? BSIM4load_rhs_planar(&model->gen,c,calc_noise)
                               : BSIM4load_planar(&model->gen,c,calc_noise);
            else if (fast && rhs_only)
                error=BSIM4load_rhs(&model->gen,c,calc_noise);
            else
                error=BSIM4load(&model->gen,c,calc_noise);
        }
        hit=hit && !c->limited && !error;
        // A residual, including a limited probe or a cutoff, must leave
        // an existing Newton tangent intact. A Jacobian miss replaces it.
        if (candidate && !hit && (calc_jac || !((uint32_t)ref->caps&BIT_JAC))) ref->valid=false;
        if (error) goto done;
        const double von=hit ? ref->von : table ? sample.value.y[7] : h->BSIM4von;
        if (lane->next) {
            if (ax) {
                memcpy(lane->next,s,(NS-1)*sizeof(double));
                lane->next[NS-1]=von;
            } else {
                for (int j=0;j<NS-1;j++) lane->next[x->state[j]]=s[j];
                lane->next[x->state[NS-1]]=von;
            }
        }
        if (hit) goto done;
        if (!overwrite || c->limited) memset(x->lq,0,sizeof x->lq);
        if (res && c->limited && (flags&(CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS))) {
            error=residual_correction(x,c,input,calc_lq,p->channel);
            if (error) goto done;
        }
        if (!direct && !interior) {
            publish_charge(x,s);
            // Native RHS = G*Vlimited - F. The direct loader has already
            // folded the same row-ordered products into F and LR.
            if (!overwrite || c->limited) memset(x->lr,0,sizeof x->lr);
            if (ax && use_sky && !c->limited) {
                sky130_current(x->pub.layout,x->mat_r,v,rhs,x->f);
            } else {
                for (int r=0;r<N;r++) x->f[r]=-rhs[r];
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
        }
        // The Berkeley mode is restored before the host calls a loader.
        if (!interior && (calc_jq || (!res && c->limited && calc_lq))) x->forward=h->BSIM4mode>=0;
        if (calc_op) {
            // The appended ng_* slots keep BSIM4ask's intrinsic voltages,
            // polarity and multiplicity. Override only the Zams report slots.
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
        if (eligible && !ref->valid && !c->limited && !c->cutoff && isfinite(von))
            save_reference(x,v,p->bias,s,g_min,p->caps | (table ? BIT_TABLE : 0),hot,options,von,interior || table_res);
    done:
        if (hot && !ref->valid) hot->caps=0;
        if (p->touched) {
            h->BSIM4von=p->saved_von;
            h->BSIM4mode=p->saved_mode;
        }
        const bool use_ref=!error && candidate && calc_jac && ref->valid;
        const uint32_t jac_flags=error ? 0 : calc_jac;
        if (x->use_ref_jac!=use_ref) x->use_ref_jac=use_ref;
        if (x->jac_flags!=jac_flags) x->jac_flags=jac_flags;
        if (error) {
            lane->ret=EVAL_RET_FLAG_FATAL;
            return;
        }
        lane->ret=c->limited ? EVAL_RET_FLAG_LIM : 0;
        if (load_targets && (flags&EVAL_REPORT_HITS)) {
            if (hit && moved) lane->ret|=RET_TAYLOR;
            if (hit && use_ref) lane->ret|=RET_ANCHOR_HIT|RET_UNCHANGED_JAC;
            if (c->cutoff) lane->ret|=RET_CUTOFF;
            if (table) lane->ret|=RET_TABLE;
        }
        // Only a compatible hit (including a bitwise gmin match) can
        // keep the previous stamp. A refresh must publish its own slots,
        // including +0 for inactive entries, before granting residency.
        const bool keep=resident && hit;
        const bool skip_jac=keep && use_ref && load_jac==both;
        if (ax && skip_jac) lane->ret|=RET_AX_KEPT;
        const bool write_ref=overwrite && use_sky && use_ref && load_jac==both && !skip_jac;
        if (write_ref)
            overwrite_reference(x,ref,resident,hot && hot->owned);
        else if (overwrite && load_jac==both && !skip_jac) {
            memset(x->jr[0],0,NJ*sizeof(double));
            memset(x->jq[0],0,NJ*sizeof(double));
        }
        if (hot && load_jac==both) hot->owned=1;
        if (overwrite && (load_jac==both ? use_ref : keep))
            lane->ret|=RET_JAC_RESIDENT;
        // A fused batch can reuse JQ for limiting. Otherwise reduce one
        // row at a time without materializing a reactive matrix.
        const double *lim_delta=!res && c->limited && calc_lq ? delta : NULL;
        if (!preset && load_jac==both && use_sky && !lim_delta)
            sky130_caps(x,NULL);
        else if (!skip_jac && !write_ref && (load_jac&CALC_REACT_JACOBIAN))
            stamp_caps(x,a,load_jac==both ? BATCH_BOTH : REACTIVE,1.0,lim_delta);
        else if (lim_delta)
            cap_entries(x,NULL,lim_delta);
        if (!load_targets) continue;
        const bool local=(hit && moved) || (table_res && preserve);
        const bool published=hit || interior || table_res;
        const double *f=local ? predicted_f : published ? ref->f : x->f;
        const double *q=local ? predicted_q : published ? ref->q : x->q;
        if (overwrite) {
            publish_pair(x,lane->f,lane->q,f,q);
            // Unlimited lanes borrow the host's read-only +0.0 slice.
            if (c->limit && c->limited) publish_pair(x,lane->lr,lane->lq,x->lr,x->lq);
            continue;
        }
        // V1 targets are disjoint and start at +0. Preserve node order
        // within each field, including aliases after collapse.
        for (int j=0;j<N;j++) {
            uint32_t row=x->map[j];
            lane->f[row]+=f[j];
            lane->q[row]+=q[j];
        }
        if (c->limit && c->limited) {
            load_lr(x,lane->model,lane->lr);
            load_lq(x,lane->model,lane->lq);
        }
        if (load_jac==CALC_RESIST_JACOBIAN) resist(x,lane->model);
    }
}

static void eval_batch(BatchLane *lanes,uint32_t count,OsdiSimParas *paras,
                       uint32_t flags,uint32_t jacobians,bool specialize) {
    const AxKernel *kernel=count>1 ? ax_kernel() : NULL;
    eval_batch_impl(lanes,count,paras,flags,jacobians,specialize,kernel);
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
