// SPDX-License-Identifier: Apache-2.0
// Local simulator services for one quasi-static device. No ngspice linkage.
#include "osdi.h"
#include <math.h>
#include <stddef.h>
#include <string.h>

#define OK 0
#define E_BADPARM 1
#define E_NOMEM 2
#define TRUE 1
#define FALSE 0
#define MAX(a,b) ((a)>(b)?(a):(b))
#define MIN(a,b) ((a)<(b)?(a):(b))
#define ABS fabs
#define NG_IGNORE(x) ((void)(x))
#define CONSTCtoK 273.15
#define CONSTroot2 1.4142135623730951
#define CHARGE 1.6021766208e-19
#define CONSTboltz 1.38064852e-23
#define CONSTvt0 (300.15*CONSTboltz/CHARGE)
#define PREDICTOR
#define NOBYPASS
#define NEWCONV
#define NONOISE
#define NSTATVARS 3
#define N_MINLOG 1e-38
#define cp_getvar(...) 0
#define copy(x) (x)
#define wl_append_word(...) ((void)0)
#define TMALLOC(t,n) ((t*)ckt->size)
#define FREE(x) ((void)0)
#define CKTinst2Node(...) 1
#define CKTdltNNum(...) ((void)0)
#define NIintegrate(...) 0
#define CKTstate0 CKTstates[0]
#define CKTstate1 CKTstates[1]
#define SMPmakeElt(m,r,c) ((m)->scratch)
#define DEVfetlim(v,...) (v)
#define DEVlimvds(v,...) (v)
#define DEVpnjlim(v,o,t,k,p) (*(p)=0,(v))
#define ACM_SourceDrainResistances(...) E_BADPARM
#define ACM_saturationCurrents(...) E_BADPARM
#define ACM_junctionCapacitances(...) E_BADPARM

enum { MODEDCTRANCURVE=1, MODEAC=2, MODETRAN=4, MODEINITSMSIG=8,
       MODETRANOP=16, MODEUIC=32, MODEINITTRAN=64, MODEINITJCT=128, MODEINITFIX=256, MODEDCOP=512 };
typedef struct GENinstance { void *GENmodPtr,*GENnextInstance; char *GENname; int GENstate; } GENinstance;
typedef struct GENmodel { void *GENnextModel,*GENinstances; char *GENmodName; } GENmodel;
typedef union { double rValue; int iValue; char *sValue;
    struct { int numValue; struct { double *rVec; } vec; } v;
} IFvalue;
typedef char *IFuid;
typedef struct { int number,nsGiven; double nodeset; } CKTnode;
typedef struct {
    double CKTtemp, CKTnomTemp, CKTgmin, CKTomega, CKTag[1], CKTreltol, CKTabstol;
    double *CKTstates[2], *CKTrhs, *CKTrhsOld;
    int CKTmode, CKTnoncon, CKTcopyNodesets;
    void *size;
    CKTnode node;
    struct { int JOBtype; } *CKTcurJob;
} CKTcircuit;
typedef struct { double real,imag; } SPcomplex;
typedef struct { double scratch[2]; } SMPmatrix;
typedef struct { double freq; } Ndata;
static int CKTmkVolt(CKTcircuit *c, CKTnode **node, char *name, char *key) {
    *node = &c->node;
    if (!strcmp(key, "drain")) c->node.number = 4;
    else if (!strcmp(key, "source")) c->node.number = 5;
    else return E_BADPARM;
    return OK;
}

enum { N_GAIN, THERMNOISE };
static void NevalSrc(double *out, double *ln, CKTcircuit *c, int kind, int a, int b, double x) {
    *out = kind == N_GAIN ? 1 : 4 * CONSTboltz * c->CKTtemp * x;
}

#pragma GCC visibility push(hidden)
#include "bsim3def.h"
#include "b3mpar.c"
#include "b3par.c"
#define printf(...) fprintf(stderr, __VA_ARGS__)
#include "b3set.c"
#include "b3check.c"
#define SPfrontEnd (&(struct { int unused; }){0})
#define IFerrorf(...) unused
#define fprintf(stream, ...) (fprintf)(stderr, __VA_ARGS__)
#include "b3temp.c"
#undef fprintf
#undef printf
#include "b3ld.c"
#include "b3acld.c"
#include "b3ask.c"
#include "strong.h"
#pragma GCC visibility pop
#include "parameters.h"
