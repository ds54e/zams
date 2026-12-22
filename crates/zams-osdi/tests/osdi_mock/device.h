// Common ABI plumbing for the three analytic devices. Each C file supplies the
// terminal count, parameter access, setup and constitutive equations.
#pragma once
#include "exports.h"
#ifdef VERSION_04
#include "osdi_0_4.h"
#else
#include "osdi_0_3.h"
#endif
#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define NN (N*N)
#define X UINT32_MAX
#define OFF(field) offsetof(Instance, field)
#define PARAM(id, kind, ty) { .name=(char *[]){id}, .flags=(uint32_t)(kind) | (ty) }
#ifdef MOS_GEOMETRY
typedef struct {
    double w, l, delvto;
    bool w_given, l_given, delvto_given;
} Geometry;
#endif
typedef struct {
#ifdef MOS_GEOMETRY
    Geometry geometry;
#endif
    double r;
    double setup_gmin;
    char *label;
    int scale;
#ifdef GEOMETRY_SWITCH
    int swgeo;
#endif
    bool r_given;
} Model;

typedef struct {
    uint32_t mapping[N], state;
    bool collapsed;
    double *jr[NN], *jq[NN];
    double f[N], q[N], g[NN], c[NN], lr[N], lq[N];
#ifdef MOS_GEOMETRY
    Geometry geometry;
#endif
    double rd, hidden, op, bound;
#ifdef CONTRACT
    double start, rise, fall, tol, pending, accepted, output;
    uint32_t indices[5];
#endif
    int mode;
    char *label;
} Instance;

static OsdiNode nodes[N];
static OsdiJacobianEntry jac[NN];
#ifndef COLLAPSE_TO
#define COLLAPSE_TO (N-1)
#endif
static OsdiNodePair pairs[]={{0,COLLAPSE_TO}};
static void *access_param(void *,void *,uint32_t,uint32_t);
static void configure(Model *,OsdiInitInfo *);
static void initialize(Instance *,Model *);
static uint32_t evaluate(Instance *,Model *,OsdiSimInfo *);

static void setup_model(void *h,void *m,OsdiSimParas *p,OsdiInitInfo *out) {
    (void)h;
    if (!p->names || strcmp(p->names[0],"gmin"))
        abort();
#ifdef SIGNED_ZERO_GMIN
    if (!(p->vals[0]>=0.0))
#else
    if (!(p->vals[0]>0.0))
#endif
        abort();
    ((Model *)m)->setup_gmin = p->vals[0];
    configure(m,out);
}
static void setup_instance(void *h,void *inst,void *m,double temp,uint32_t nt,
                           OsdiSimParas *p,OsdiInitInfo *out) {
    (void)h; (void)p;
    if (temp<=0 || nt>T) {out->flags=EVAL_RET_FLAG_FATAL;return;}
    Instance *i=inst;
    for (size_t k=0;k<N;k++) if (i->mapping[k]!=k) abort();
    initialize(i,m);
}
static uint32_t eval(void *h,void *inst,void *m,OsdiSimInfo *info) {
    (void)h;
    Instance *i=inst;
    if (info->abstime<0) {i->op=-1; return EVAL_RET_FLAG_FATAL;}
    memset(i->f,0,sizeof(i->f)); memset(i->q,0,sizeof(i->q));
    memset(i->g,0,sizeof(i->g)); memset(i->c,0,sizeof(i->c));
    memset(i->lr,0,sizeof(i->lr)); memset(i->lq,0,sizeof(i->lq));
    return evaluate(i,m,info);
}
#define RESIDUAL(field) \
static void load_##field(void *inst,void *model,double *dst) { \
    (void)model; Instance *i=inst; \
    for (size_t k=0;k<N;k++) dst[i->mapping[k]]+=i->field[k]; \
}
RESIDUAL(f)
RESIDUAL(q)
RESIDUAL(lr)
RESIDUAL(lq)
static void load_g(void *inst,void *m) {
    (void)m; Instance *i=inst;
#ifdef REPORT_EVAL_FLAGS
    if (!((uint32_t)i->op & CALC_RESIST_JACOBIAN)) abort();
#endif
    for (size_t k=0;k<NN;k++) *i->jr[k]+=i->g[k];
}
static void load_c(void *inst,void *m,double alpha) {
    (void)m; Instance *i=inst;
#ifdef REPORT_EVAL_FLAGS
    if (!((uint32_t)i->op & CALC_REACT_JACOBIAN)) abort();
#endif
    if (alpha!=1) abort();
    for (size_t k=0;k<NN;k++)
        if (jac[k].react_ptr_off!=X) *i->jq[k]+=alpha*i->c[k];
}
static void spice_dc(void *i,void *m,double *d,double *v) {
#ifdef COLORED_FLOW
    Instance *inst=i; Model *model=m;
    double g=model->scale/model->r;
    double current=g*(v[inst->mapping[0]]-v[inst->mapping[1]]);
    d[inst->mapping[0]]+=current-inst->f[0];
    d[inst->mapping[1]]-=current+inst->f[1];
#else
    (void)i;(void)m;(void)d;(void)v;abort();
#endif
}
static void spice_tran(void *i,void *m,double *d,double *v,double a) {
    (void)a;spice_dc(i,m,d,v);
}
static void branch(double *values,double *matrix,int p,int n,double value,double deriv) {
    values[p]+=value; values[n]-=value;
    matrix[p*N+p]+=deriv; matrix[p*N+n]-=deriv;
    matrix[n*N+p]-=deriv; matrix[n*N+n]+=deriv;
}
