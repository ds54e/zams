// SPDX-License-Identifier: Apache-2.0 OR MIT
// Local C11 simulator services for the UC Berkeley 4.8.3 equations.
#ifndef BSIM4_ECL_SHIM_H
#define BSIM4_ECL_SHIM_H
#include "osdi.h"
#include <string.h>
#include <stddef.h>
#include <math.h>
#if defined(__x86_64__) && defined(__GNUC__) && !defined(_MSC_VER) && !defined(BSIM4_AX_SCALAR) && \
    (defined(__AVX2__) || defined(__AVX512F__) || defined(BSIM4_ENABLE_SIMD))
// The target attributes apply only to the private packed math and AX
// functions. The dispatch and scalar fallback keep the translation unit ISA.
#include <immintrin.h>
#define BSIM4_AX_SIMD 1
#endif
#define DET_WIDTH 1
#include "bsim4_ecl_math.h"
#ifdef BSIM4_AX_SIMD
#define DET_WIDTH 4
#include "bsim4_ecl_math.h"
#ifndef BSIM4_AX_AVX2_ONLY
#define DET_WIDTH 8
#include "bsim4_ecl_math.h"
#endif
#endif
#define N 11
#define OK 0
#define E_BADPARM 1
#define E_NOMEM 2
#define TRUE 1
#define FALSE 0
#define MAX(a,b) ((a)>(b)?(a):(b))
#define ABS fabs
#define NG_IGNORE(x) ((void)(x))
#define CONSTCtoK 273.15
#define CONSTroot2 1.4142135623730951
#define CHARGE 1.602176634e-19
#define CONSTboltz 1.380649e-23
#define CONSTvt0 (300.15*CONSTboltz/CHARGE)
#define PREDICTOR
#define NOBYPASS
#define NEWCONV
#define cp_getvar(...) 0
#define copy(x) (x)
#define wl_append_word(...) ((void)0)
#define TMALLOC(t,n) ((t*)ckt->size)
#define CKTinst2Node(...) 1
#define CKTdltNNum(...) ((void)0)
#define CKTterr(...) ((void)0)
#define FREE(x) ((void)0)
#define NIintegrate(...) 0
#define CKTstate0 CKTstates[0]
#define CKTstate1 CKTstates[1]
#define SMPmakeElt(m,r,c) ((m)->cells[(m)->index[r][c]])
enum { MODEDCTRANCURVE=1, MODEAC=2, MODETRAN=4, MODEINITSMSIG=8,
    MODETRANOP=16, MODEUIC=32, MODEINITTRAN=64, MODEINITJCT=128, MODEINITFIX=256, MODEDCOP=512 };
typedef struct GENinstance { void *GENmodPtr,*GENnextInstance; char *GENname; int GENstate; } GENinstance;
typedef struct GENmodel { void *GENnextModel,*GENinstances; char *GENmodName; } GENmodel;
typedef union { double rValue; int iValue; char *sValue;
    struct {int numValue; struct {double *rVec;} vec;} v;
} IFvalue;
typedef char *IFuid;
typedef struct { int number,nsGiven; double nodeset; } CKTnode;
typedef struct {
    double CKTtemp, CKTnomTemp, CKTgmin, CKTomega, CKTag[1], CKTreltol, CKTabstol;
    double *CKTstates[2], *CKTrhs, *CKTrhsOld;
    int CKTmode, CKTnoncon, CKTcopyNodesets;
    void *size;
    struct sBSIM4instance *instance;
    CKTnode node;
    bool limit, init, limited, cutoff;
} CKTcircuit;
typedef struct { double real,imag; } SPcomplex;
// The dense lookup exists only while binding the compact matrix.
typedef struct { uint8_t index[N][N]; double (*cells)[2]; } SMPmatrix;
static int CKTmkVolt(CKTcircuit *c, CKTnode **node, char *name, char *key) {
    const char *labels[] = {"drain","source","gate","midgate","body","sbody","dbody"};
    for (int i=0;i<7;i++) if (!strcmp(key,labels[i])) {
        *node=&c->node;
        c->node.number=i+4;
        return OK;
    }
    return E_BADPARM;
}

uint32_t OSDI_LIM_TABLE_LEN=3;
OsdiLimFunction OSDI_LIM_TABLE[]={{"fetlim",1,NULL},{"limvds",0,NULL},{"pnjlim",2,NULL}};
// Some OSDI hosts leave individual limiter slots unset. Keep the fallbacks
// in sync with src/limiter.rs, including its sticky "limited" flag.
static inline double fetlim(bool init,bool *check,double v,double old,double threshold) {
    if (OSDI_LIM_TABLE[0].func_ptr)
        return ((double(*)(bool,bool*,double,double,double))OSDI_LIM_TABLE[0].func_ptr)(
            init,check,v,old,threshold);
    double over=fabs(old-threshold), high=2*over+2, low=over+1;
    double on=threshold+3.5, delta=v-old, result=v;
    if (init) result=threshold+0.1;
    else if (old>=threshold && old>=on) {
        if (delta<=0 && v<on) result=fmax(v,threshold+2);
        else if (-delta>low) result=old-low;
        else if (delta>=high) result=old+high;
    } else if (old>=threshold) {
        result=delta<=0 ? fmax(v,threshold-0.5) : fmin(v,threshold+4);
    } else if (delta<=0) {
        if (-delta>high) result=old-high;
    } else if (v<=threshold+0.5) {
        if (delta>low) result=old+low;
    } else result=threshold+0.5;
    if (init || result!=v || !isfinite(result)) *check=true;
    return result;
}

static inline double limvds(bool init,bool *check,double v,double old) {
    if (OSDI_LIM_TABLE[1].func_ptr)
        return ((double(*)(bool,bool*,double,double))OSDI_LIM_TABLE[1].func_ptr)(
            init,check,v,old);
    double result=v;
    if (init) result=0.1;
    else if (old>=3.5) {
        if (v>old) result=fmin(v,3*old+2);
        else if (v<3.5) result=fmax(v,2);
    } else result=v>old ? fmin(v,4) : fmax(v,-0.5);
    if (init || result!=v) *check=true;
    return result;
}

static inline double pnjlim(bool init,bool *check,double v,double old,double vt,double crit) {
    if (OSDI_LIM_TABLE[2].func_ptr)
        return ((double(*)(bool,bool*,double,double,double,double))OSDI_LIM_TABLE[2].func_ptr)(
            init,check,v,old,vt,crit);
    double fallback=isfinite(old) ? old : 0;
    if (init || !isfinite(v) || !isfinite(old) || !isfinite(vt) || vt<=0 || !isfinite(crit)) {
        *check=true;
        return init && isfinite(crit) ? crit : fallback;
    }
    if (v>crit && fabs(v-old)>vt+vt && (old>0 || v>0)) {
        double delta=(v-old)/vt, result;
        if (old<=0) result=vt*log1p(v/vt);
        else result=old+copysign(vt*(2+log1p(fabs(delta)-2)),delta);
        if (!isfinite(result)) {
            *check=true;
            return fallback;
        }
        result=fmax(fmin(old,v),fmin(result,fmax(old,v)));
        if (result!=v) *check=true;
        return result;
    }
    if (v<0) {
        double floor=old>0 ? -old-1 : 2*old-1;
        if (v<floor) *check=true;
        return fmax(v,floor);
    }
    return v;
}
#define DEVfetlim(v,o,t) (ckt->limit ? fetlim(ckt->init,&ckt->limited,v,o,t) : (v))
#define DEVlimvds(v,o) (ckt->limit ? limvds(ckt->init,&ckt->limited,v,o) : (v))
#define DEVpnjlim(v,o,t,k,p) (*(p)=0, ckt->limit ? pnjlim(ckt->init,&ckt->limited,v,o,t,k) : (v))

#define NONOISE // Integrated noise history is unused by the spectral density shim.
#define NSTATVARS 3
#define N_MINLOG 1e-38
#define M_PI 3.141592653589793
enum {N_DENS, N_GAIN, THERMNOISE, SHOTNOISE};
typedef struct { double freq; bool legacy; double drain, gate, tau; } Ndata;
// b4noi.c calls NevalSrc2 with +pi/2 and a gate power proportional to
// (omega*sigrat)^2/(1+(omega*sigrat)^2). Keep the pole for signed sidebands.
// T2 is GammaGd0 before the gate roll-off, including neither multiplier.
#define NevalSrc2(out,ln,c,kind,d,s,p1,g,u,p2,phi) do { \
    double scale=4*CONSTboltz*(c)->CKTtemp; \
    data->drain=scale*(p1); data->gate=scale*T2*mult_i; data->tau=sigrat; \
    *(out)=data->drain+scale*(p2); \
} while (0)
static void NevalSrc(double *out,double *ln,CKTcircuit *c,int kind,int a,int b,double x) {
    *out=kind==N_GAIN ? 1 : kind==THERMNOISE ? 4*CONSTboltz*c->CKTtemp*x : 2*CHARGE*fabs(x);
    if (ln) *ln=zams_det_log_f64(MAX(*out,N_MINLOG));
}

#include "bsim4def.h"
#include "b4mpar.c"
#include "b4par.c"
// The host owns stdout (JSON/CSV). Berkeley uses both printf and
// fprintf(stdout, ...) for card diagnostics. Keep the redirect local.
#define printf(...) fprintf(stderr, __VA_ARGS__)
#include "b4geo.c"
#include "b4set.c"
#include "b4check.c"
#define IFerrorf(...) unused
#define SPfrontEnd (&(struct {int unused;}){0})
#define fprintf(stream, ...) (fprintf)(stderr, __VA_ARGS__)
#include "b4temp.c"
#undef fprintf
#undef DEXP
#include "b4ld.c"
#include "b4noi.c"
#include "b4ask.c"
#include "b4mask.c"
#include "b4pzld.c"
#include "b4cvtest.c"
#include "b4getic.c"
#include "b4trunc.c"
#include "b4mdel.c"
#undef printf
#include "params.h"
#endif
