// SPDX-License-Identifier: Apache-2.0 OR MIT
// Test TU only. Run the pinned DC, TRAN and AC loaders on a dense matrix,
// independent of the compact bindings. Compare every bit, including zero signs.
#include <assert.h>
#include <stdlib.h>
#define BSIM4_ECL_PARITY
#include "bsim4_ecl_shim.h"

// Observe the actual wrapper calls. Comparing two generic loads would also
// pass memcmp if a Jacobian request accidentally disabled specialization.
static enum { GENERIC, RHS, PLANAR, SKY130, SKY130_RHS, SKY130_RES, SKY130_TABLE_RES } selected;
#define BSIM4load_rhs(...) (selected=RHS, BSIM4load_rhs(__VA_ARGS__))
#define BSIM4load_planar(...) (selected=PLANAR, BSIM4load_planar(__VA_ARGS__))
#define BSIM4load_rhs_planar(...) (selected=PLANAR, BSIM4load_rhs_planar(__VA_ARGS__))
#define BSIM4load_sky130(...) (selected=SKY130, BSIM4load_sky130(__VA_ARGS__))
#define BSIM4load_sky130_rhs(...) (selected=SKY130_RHS, BSIM4load_sky130_rhs(__VA_ARGS__))
#define sky130_table_res(...) (selected=SKY130_TABLE_RES, sky130_table_res(__VA_ARGS__))
static int residual_calls;
#define BSIM4load_soa_rhs(...) (residual_calls++, selected=SKY130_RES, BSIM4load_soa_rhs(__VA_ARGS__))
#define BSIM4load_sky130_res(...) (residual_calls++, selected=SKY130_RES, BSIM4load_sky130_res(__VA_ARGS__))
static BSIM4instance *fail_noise;
#define BSIM4noise(mode,op,model,c,data,power) \
    ((c)->instance==fail_noise ? E_BADPARM : BSIM4noise(mode,op,model,c,data,power))
#include "bsim4_ecl_osdi.c"
#undef BSIM4noise
#undef BSIM4load_rhs
#undef BSIM4load_planar
#undef BSIM4load_rhs_planar
#undef BSIM4load_sky130
#undef BSIM4load_sky130_rhs
#undef BSIM4load_sky130_res
#undef BSIM4load_soa_rhs
#undef sky130_table_res
#include "b4acld.c"

#undef SMPmakeElt
#define SMPmakeElt(m,r,c) ((m)[r][c])
// Reserve a distinct charge node for the native NQS test.
typedef double Dense[N+1][N+1][2];
static int bind_dense(BSIM4instance *here,const BSIM4model *model,Dense matrix) {
#include "bind.h"
    return OK;
}

// Poison unused fields so a stray read affects the stamp and an unnecessary
// store is visible even when the physical value would have been zero.
static void check_unused_fields(BSIM4instance *h,int rds,bool seed) {
    double *fields[]={&h->BSIM4grdsw,&h->BSIM4IdovVds,&h->BSIM4qinv,&h->BSIM4noiGd0,
        &h->BSIM4nstar,&h->BSIM4Abulk,&h->BSIM4Vgsteff,&h->BSIM4Vdseff,&h->BSIM4ueff,
        &h->BSIM4EsatL,&h->BSIM4Coxeff,&h->BSIM4AbovVgst2Vtm};
    double *access[]={&h->BSIM4gstot,&h->BSIM4gstotd,&h->BSIM4gstotg,&h->BSIM4gstots,
        &h->BSIM4gstotb,&h->BSIM4gdtot,&h->BSIM4gdtotd,&h->BSIM4gdtotg,&h->BSIM4gdtots,
        &h->BSIM4gdtotb};
    for (size_t i=0;i<sizeof fields/sizeof *fields;i++) {
        if (seed) *fields[i]=NAN;
        else assert(isnan(*fields[i]));
    }
    if (!rds) for (size_t i=0;i<sizeof access/sizeof *access;i++) {
        if (seed) *access[i]=NAN;
        else assert(isnan(*access[i]));
    }
}

static void check_ulp(double ref,double result) {
    if (isnan(ref)) assert(isnan(result));
    else assert(!memcmp(&ref,&result,sizeof ref));
}

static void check_exp_boundary(double x) {
    const double values[]={nextafter(x,-INFINITY),x,nextafter(x,INFINITY)};
    for (int j=0;j<3;j++) {
        double ref,slope;
        DEXP(values[j],ref,slope);
        (void)slope;
        check_ulp(ref,sky130_exp(values[j]));
    }
}

static void check_math4(void) {
    // The residual drops the derivative of Berkeley's bounded exponential.
    // Check its value on both sides of each guard and throughout the exponential arm.
    check_exp_boundary(-EXP_THRESHOLD);
    check_exp_boundary(EXP_THRESHOLD);
    check_exp_boundary(-INFINITY);
    check_exp_boundary(INFINITY);
    check_exp_boundary(NAN);
    for (int i=-8192;i<=8192;i++) check_exp_boundary(i*(EXP_THRESHOLD/8192.));
}

static void check_current(double ref,double actual,double tolerance) {
    double error=fabs(actual-ref);
    if (!(error<=tolerance*fabs(ref))) {
        fprintf(stderr,"SKY130 current %.17g vs %.17g (error %g)\n",ref,actual,error);
        abort();
    }
}

// Berkeley's G*V - RHS rounds differently from summing branch currents.
// Build the direct F reference from the generic load's device fields and
// published voltages, independently of the residual kernel and hot cache.
static void check_residual(const BatchLane *ref,const BatchLane *actual,double tolerance) {
    const Instance *x=ref->inst, *y=actual->inst;
    const BSIM4instance *h=&x->device;
    const Publication *p=&x->pub;
    double v[N], state[NS], f[N]={0}, sums[N]={0};
    for (int j=0;j<N;j++) v[j]=ref->solve[x->map[j]];
    for (int j=0;j<NS;j++) state[j]=ref->next[x->state[j]];
    if (ref->ret&EVAL_RET_FLAG_LIM) {
        double delta[N];
        limiter_delta(p,v,state,delta);
        for (int j=0;j<N;j++) v[j]+=delta[j];
    }
    const bool forward=state[h->BSIM4vds]>=0.;
    const double m=h->BSIM4mult_i*h->BSIM4m, scale=p->sign*m;
    const double channel=forward ? h->BSIM4cd : -h->BSIM4cd;
    double drain=h->BSIM4Igidl, source=h->BSIM4Igisl;
    if (forward) drain+=h->BSIM4csub;
    else source+=h->BSIM4csub;
    f[p->d]=scale*(channel+(drain-h->BSIM4cbd));
    f[p->s]=scale*(source-channel-h->BSIM4cbs);
    if (p->b==8) {
        f[p->b]=-scale*(drain+source);
        f[p->db]=scale*h->BSIM4cbd;
        f[p->sb]=scale*h->BSIM4cbs;
    } else f[p->b]=-scale*(drain+source-h->BSIM4cbd-h->BSIM4cbs);
    // Stamp each resistor once, in the native column order at each pin.
    const struct { int a,b; double g; } branches[]={
        {0,p->d,h->BSIM4drainConductance},{2,p->s,h->BSIM4sourceConductance},
        {3,p->b,h->BSIM4grbpb},{3,p->sb,h->BSIM4grbsb},{3,p->db,h->BSIM4grbdb},
        {p->b,p->sb,h->BSIM4grbps},{p->b,p->db,h->BSIM4grbpd}};
    for (size_t j=0;j<(p->b==8 ? sizeof branches/sizeof *branches : 2);j++) {
        int a=branches[j].a, b=branches[j].b;
        double current=m*branches[j].g*(v[a]-v[b]);
        f[a]+=current;
        f[b]-=current;
    }
    for (int j=0;j<N;j++) {
        sums[x->map[j]]+=f[j];
        check_current(x->f[j],y->f[j],tolerance);
        check_current(ref->f[j],actual->f[j],tolerance);
    }
    assert(!memcmp(f,y->f,sizeof f));
    assert(!memcmp(sums,actual->f,sizeof sums));
    assert(!memcmp(x->q,y->q,sizeof x->q));
    assert(!memcmp(ref->q,actual->q,sizeof x->q));
}

// Run the same complete wrapper twice from identical instance images. Bind
// fresh matrix pointers in each copy and compare even inactive stamp slots.
static void check_dispatch(Device *dev,Card *card,OsdiSimInfo sim,bool expect_rhs) {
    struct Stamp { double f[N], q[N], lr[N], lq[N], jr[NJ], jq[NJ], next[NS]; };
    struct Stamp out[2]={0};
    Device copy[2]={*dev,*dev};
    BatchLane reference;
    uint32_t status[2];
    bool finite=true;
    for (int j=0;j<N;j++) if (!isfinite(sim.prev_solve[dev->hot.map[j]])) finite=false;
    if ((sim.flags&(ENABLE_LIM|INIT_LIM))==ENABLE_LIM)
        for (int j=0;j<NS;j++) if (!isfinite(sim.prev_state[dev->hot.state[j]])) finite=false;
    const bool direct=finite && expect_rhs && sky130(&dev->hot.device,&card->model);
    double poison[NJ];
    for (int j=0;j<NJ;j++) poison[j]=1000.+j;
    for (int i=0;i<2;i++) {
        Instance *x=&copy[i].hot;
        memcpy(x->mat_r,poison,sizeof poison);
        x->device.BSIM4capbs=x->device.BSIM4capbd=NAN;
        x->device.BSIM4cgdo=x->device.BSIM4cgso=NAN;
        copy[i].shared=size_storage(dev);
        x->bound_self=0;
        x->device.BSIM4cggb=NAN;
        if (i && finite && expect_rhs && !(sim.flags&CALC_NOISE)) {
            // A relocated residual lane must dispatch from the setup cache.
            BSIM4instance *h=&x->device;
            if (direct || x->is_planar) h->BSIM4rgateMod=3;
            if (direct) {
                h->BSIM4rbodyMod=0;
                h->BSIM4mult_q=NAN;
                h->BSIM4dNodePrime=h->BSIM4gNodePrime=h->BSIM4sNodePrime=3;
                h->BSIM4bNodePrime=h->BSIM4dbNode=h->BSIM4sbNode=3;
            }
        }
        for (int j=0;j<NJ;j++) {
            x->jr[j]=&out[i].jr[j];
            x->jq[j]=&out[i].jq[j];
        }
        BatchLane lane={.inst=&copy[i],.model=card,.solve=sim.prev_solve,
            .prev=sim.prev_state,.next=out[i].next,.f=out[i].f,.q=out[i].q,
            .lr=out[i].lr,.lq=out[i].lq};
        selected=GENERIC;
        if (i) ZAMS_OSDI_EVAL_BATCH_V1(&lane,1,&sim.paras,sim.abstime,sim.flags,1);
        else eval_batch(&lane,1,&sim.paras,sim.flags,1,false);
        if (!i || !finite) assert(selected==GENERIC);
        else if (direct) assert(selected==SKY130_RHS);
        else if (sky130(&x->device,&card->model)) assert(selected==SKY130);
        else if (planar(&dev->hot.device,&card->model)) assert(selected==PLANAR);
        else assert(selected==(expect_rhs ? RHS : GENERIC));
        if (!i) reference=lane;
        status[i]=lane.ret;
    }
    assert(status[0]==status[1] && !(status[0]&EVAL_RET_FLAG_FATAL));
    if (sim.flags&INIT_LIM) assert(status[0]==EVAL_RET_FLAG_LIM);
    if (finite) {
        assert(isfinite(copy[0].hot.device.BSIM4cggb));
        if (expect_rhs) assert(isnan(copy[1].hot.device.BSIM4cggb));
        else assert(!memcmp(&copy[0].hot.device.BSIM4cggb,&copy[1].hot.device.BSIM4cggb,sizeof(double)));
    }
    if (memcmp(&out[0],&out[1],sizeof out[0])) {
        for (size_t j=0;j<sizeof out[0];j+=sizeof(double)) {
            double a,b;
            memcpy(&a,(char *)&out[0]+j,sizeof a);
            memcpy(&b,(char *)&out[1]+j,sizeof b);
            if (memcmp(&a,&b,sizeof a))
                fprintf(stderr,"flags=%u Vg=%a stamp[%zu] %a vs %a\n",
                    sim.flags,sim.prev_solve[1],j/sizeof a,a,b);
        }
        abort();
    }
    // Compare before additive loads can hide signed zeros or alias pins.
    assert(!memcmp(copy[0].hot.f,copy[1].hot.f,sizeof copy[0].hot.f));
    assert(!memcmp(copy[0].hot.q,copy[1].hot.q,sizeof copy[0].hot.q));
    assert(!memcmp(copy[0].hot.lr,copy[1].hot.lr,sizeof copy[0].hot.lr));
    assert(!memcmp(copy[0].hot.lq,copy[1].hot.lq,sizeof copy[0].hot.lq));
    if (direct) {
        const Instance *x=&copy[1].hot;
        assert(!memcmp(x->mat_r,poison,sizeof poison));
        assert(isnan(x->device.BSIM4capbs) && isnan(x->device.BSIM4capbd));
        assert(isnan(x->device.BSIM4cgdo) && isnan(x->device.BSIM4cgso));
    } else assert(!memcmp(copy[0].hot.mat_r,copy[1].hot.mat_r,sizeof copy[0].hot.mat_r));
    assert(!memcmp(copy[0].op,copy[1].op,sizeof copy[0].op));
    assert(!memcmp(copy[0].power,copy[1].power,sizeof copy[0].power));

    // Repeat with the V1 opt-in. Compare both private pins and host sums,
    // including ties. Noise, OP and either Jacobian must fall back.
    const uint32_t jac=sim.flags&(CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN);
    const bool fast=finite && (dev->hot.is_sky130 || dev->hot.soa_planar) && !jac &&
        !(sim.flags&(CALC_NOISE|CALC_OP|ANALYSIS_NOISE));
    struct Stamp actual={0};
    Device trial=*dev;
    Instance *x=&trial.hot;
    trial.shared=size_storage(dev);
    x->bound_self=0;
    memcpy(x->mat_r,poison,sizeof poison);
    x->device.BSIM4gm=x->device.BSIM4gds=x->device.BSIM4gbd=NAN;
    x->device.BSIM4cggb=x->device.BSIM4capbd=NAN;
    x->device.BSIM4cd=x->device.BSIM4csub=x->device.BSIM4cbs=x->device.BSIM4cbd=NAN;
    x->device.BSIM4Igidl=x->device.BSIM4Igisl=x->device.BSIM4qgate=x->device.BSIM4qbulk=NAN;
    for (int j=0;j<NJ;j++) {
        x->jr[j]=&actual.jr[j];
        x->jq[j]=&actual.jq[j];
    }
    BatchLane lane={.inst=&trial,.model=card,.solve=sim.prev_solve,.prev=sim.prev_state,
        .next=actual.next,.f=actual.f,.q=actual.q,.lr=actual.lr,.lq=actual.lq};
    selected=GENERIC;
    ZAMS_OSDI_EVAL_BATCH_V1(&lane,1,&sim.paras,sim.abstime,sim.flags|EVAL_FAST_RESIDUAL,jac!=0);
    assert(lane.ret==status[0] && (selected==SKY130_RES)==fast);
    if (fast) {
        assert(!memcmp(x->mat_r,poison,sizeof poison));
        assert(isnan(x->device.BSIM4gm) && isnan(x->device.BSIM4gds) && isnan(x->device.BSIM4gbd));
        assert(isnan(x->device.BSIM4cggb) && isnan(x->device.BSIM4capbd));
        assert(isnan(x->device.BSIM4cd) && isnan(x->device.BSIM4csub));
        assert(isnan(x->device.BSIM4cbs) && isnan(x->device.BSIM4cbd));
        assert(isnan(x->device.BSIM4Igidl) && isnan(x->device.BSIM4Igisl));
        assert(isnan(x->device.BSIM4qgate) && isnan(x->device.BSIM4qbulk));
        check_residual(&reference,&lane,1e-13);
    } else {
        assert(!memcmp(actual.f,out[0].f,sizeof actual.f));
        assert(!memcmp(x->q,copy[0].hot.q,sizeof x->q));
        assert(!memcmp(actual.q,out[0].q,sizeof actual.q));
    }
    assert(!memcmp(actual.lr,out[0].lr,sizeof actual.lr));
    assert(!memcmp(actual.lq,out[0].lq,sizeof actual.lq));
    assert(!memcmp(actual.next,out[0].next,sizeof actual.next));
    assert(!memcmp(actual.jr,out[0].jr,sizeof actual.jr));
    assert(!memcmp(actual.jq,out[0].jq,sizeof actual.jq));
}

static void check_planar(Device *dev,Card *card,OsdiSimInfo sim) {
    check_dispatch(dev,card,sim,false);
}

// The public descriptor rejects NQS and integrates in the host. Exercise
// Berkeley's own transient charge currents and NQS partitioning directly,
// with a nonzero integration coefficient and independent Q-node stamps.
static void check_native_rhs(Device *dev,Card *card,OsdiSimInfo sim,int mode,int nqs) {
    BSIM4instance h[2]={dev->hot.device,dev->hot.device};
    Dense matrix[2]={0};
    double state[2][BSIM4numStates]={0}, rhs[2][N+1]={0}, v[N+1];
    memcpy(v,sim.prev_solve,N*sizeof(double));
    v[N]=2.5e-6;
    CKTcircuit c[2];
    int status[2];
    for (int i=0;i<2;i++) {
        h[i].pParam=size_storage(dev);
        h[i].BSIM4trnqsMod=h[i].BSIM4acnqsMod=nqs;
        h[i].BSIM4qNode=nqs ? N : 0;
        h[i].BSIM4cggb=NAN;
        assert(bind_dense(&h[i],&card->model,matrix[i])==OK);
        c[i]=(CKTcircuit){.instance=&h[i],.CKTmode=mode,.CKTtemp=dev->hot.temp,
            .CKTgmin=1e-12,.CKTag={1.25e9},.CKTstates={state[i]},.CKTrhs=rhs[i],
            .CKTrhsOld=v,.limit=sim.flags&ENABLE_LIM,.init=sim.flags&INIT_LIM};
        if (!i) status[i]=BSIM4load(&card->model.gen,&c[i],false);
        else if (mode==MODEDCTRANCURVE && !nqs)
            status[i]=BSIM4load_rhs(&card->model.gen,&c[i],false);
        else status[i]=BSIM4load_rhs_native(&card->model.gen,&c[i],false);
    }
    assert(status[0]==OK && status[0]==status[1]);
    assert(c[0].CKTnoncon==c[1].CKTnoncon && c[0].limited==c[1].limited);
    if (mode&MODEINITJCT) assert(c[0].CKTnoncon==1);
    assert(h[0].BSIM4mode==h[1].BSIM4mode && isnan(h[1].BSIM4cggb));
    assert(!memcmp(&h[0].BSIM4von,&h[1].BSIM4von,sizeof(double)));
    assert(!memcmp(state[0],state[1],sizeof state[0]));
    assert(!memcmp(rhs[0],rhs[1],sizeof rhs[0]));
    assert(!memcmp(matrix[0],matrix[1],sizeof matrix[0]));
    if (nqs) assert(matrix[0][N][N][0]!=0.0);
}

static void check_rhs(Device *dev,Card *card,OsdiSimInfo sim) {
    sim.flags|=CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|CALC_RESIST_LIM_RHS;
    check_dispatch(dev,card,sim,true);
    if (!(sim.flags&ANALYSIS_TRAN)) return;
    check_native_rhs(dev,card,sim,MODEDCTRANCURVE,0);
    check_native_rhs(dev,card,sim,MODETRAN,0);
    check_native_rhs(dev,card,sim,MODETRAN,1);
    if (sim.flags&INIT_LIM) check_native_rhs(dev,card,sim,MODETRAN|MODEINITJCT,1);

    // Restore a nonzero limiter history, tie drain to bulk and apply the
    // descriptor's internal collapses before accumulating the terminal rows.
    Instance *x=&dev->hot;
    double prev[NS]={0.1,-0.1,0.4,-0.2,0.1,-0.1,0.1,0.4,0.4,0.01,-0.2,0.5};
    sim.prev_state=prev;
    sim.flags=(sim.flags|ENABLE_LIM)&~INIT_LIM;
    x->map[3]=0;
    for (int j=0;j<7;j++) if (x->collapse[j]) x->map[j+4]=x->map[pairs[j].node_2];
    const uint32_t requests[]={0,CALC_NOISE,CALC_REACT_LIM_RHS,CALC_OP,
        CALC_RESIST_JACOBIAN,CALC_REACT_JACOBIAN,
        CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN|CALC_REACT_LIM_RHS};
    for (size_t i=0;i<sizeof requests/sizeof *requests;i++) {
        OsdiSimInfo test=sim;
        test.flags|=requests[i];
        check_dispatch(dev,card,test,requests[i]==0 || requests[i]==CALC_NOISE);
    }
    for (int j=0;j<N;j++) x->map[j]=j;
}

static void check_point(Device *dev,Card *card,OsdiSimInfo *sim) {
    Instance *x=&dev->hot;
    BSIM4instance ref=x->device;
    ref.pParam=size_storage(dev);
    Dense dense={0};
    double state[BSIM4numStates]={0}, rhs[N]={0};
    assert(bind_dense(&ref,&card->model,dense)==OK);
    CKTcircuit c={.CKTomega=1,.instance=&ref,.CKTstates={state},.CKTtemp=x->temp,
        .CKTmode=MODEDCTRANCURVE,.CKTgmin=gmin(x,&sim->paras),.CKTrhs=rhs,
        .CKTrhsOld=sim->prev_solve,.limit=sim->flags&ENABLE_LIM,.init=sim->flags&INIT_LIM};
    assert(BSIM4load(&card->model.gen,&c,true)==OK);
    if (sim->flags&ANALYSIS_TRAN) check_unused_fields(&x->device,card->model.BSIM4rdsMod,true);
    uint32_t status=eval(NULL,dev,card,sim);
    if (sim->flags&ANALYSIS_TRAN) check_unused_fields(&x->device,card->model.BSIM4rdsMod,false);
    assert(status==((sim->flags&INIT_LIM) ? EVAL_RET_FLAG_LIM : 0));
    double actual[N][N]={0}, out[NJ], expected[NJ];
    for (int i=0;i<x->count;i++) {
        Entry e=x->active[i];
        actual[e.row][e.col]=x->mat_r[i];
    }
    for (int r=0;r<N;r++) for (int j=0;j<N;j++)
        assert(!memcmp(&actual[r][j],&dense[r][j][0],sizeof(double)));

    memset(dense,0,sizeof dense);
    assert(BSIM4acLoad(&card->model.gen,&c)==OK);
    for (int j=0;j<NJ;j++) {
        out[j]=-0.0;
        x->jq[j]=&out[j];
    }
    react(dev,card,1.0);
    for (int i=0;i<x->count;i++) {
        Entry e=x->active[i];
        actual[e.row][e.col]=out[e.slot];
    }
    for (int r=0;r<N;r++) for (int j=0;j<N;j++) {
        assert(isfinite(actual[r][j]));
        if (memcmp(&actual[r][j],&dense[r][j][1],sizeof(double))) {
            fprintf(stderr,"flags=%u mode=%d gate=%d body=%d JQ[%d,%d] %a vs %a\n",
                sim->flags,ref.BSIM4mode,ref.BSIM4rgateMod,ref.BSIM4rbodyMod,
                r,j,actual[r][j],dense[r][j][1]);
            abort();
        }
    }
    // A negative scale and -0.0 targets expose zero signs in the
    // additive descriptor loader, including untouched alias slots.
    for (int j=0;j<NJ;j++) out[j]=expected[j]=-0.0;
    for (int i=0;i<x->count;i++) {
        Entry e=x->active[i];
        expected[e.slot]+=-2.5*dense[e.row][e.col][1];
    }
    react(dev,card,-2.5);
    assert(!memcmp(out,expected,sizeof out));
    if (sim->flags&INIT_LIM) {
        double delta[N]={0}, lq[N]={0};
        int nodes[]={0,ref.BSIM4bNodePrime,ref.BSIM4gNodePrime,ref.BSIM4dNodePrime,
            ref.BSIM4dbNode,0,ref.BSIM4sbNode,1,ref.BSIM4gNodeMid,2,0};
        for (int j=10;j>0;j--) if (j!=5)
            delta[nodes[j]]=sim->prev_solve[ref.BSIM4sNodePrime]+
                card->model.BSIM4type*state[j]-sim->prev_solve[nodes[j]];
        for (int r=0;r<N;r++) for (int j=0;j<N;j++)
            lq[r]+=dense[r][j][1]*delta[j];
        assert(!memcmp(lq,x->lq,sizeof lq));
        sim->flags &= ~CALC_REACT_JACOBIAN;
        assert(eval(NULL,dev,card,sim)==status);
        assert(!memcmp(lq,x->lq,sizeof lq));
    }
    if (sim->flags&ANALYSIS_TRAN) {
        // Replay with the full noise/OP calculations after a trimmed load.
        // INIT_LIM also exercises the limiter-only path without JQ.
        Instance trimmed=*x;
        OsdiSimInfo full=*sim;
        full.flags|=CALC_OP|CALC_NOISE;
        assert(eval(NULL,dev,card,&full)==status);
        assert(!memcmp(trimmed.f,x->f,sizeof x->f));
        assert(!memcmp(trimmed.q,x->q,sizeof x->q));
        assert(!memcmp(trimmed.lr,x->lr,sizeof x->lr));
        assert(!memcmp(trimmed.lq,x->lq,sizeof x->lq));
        assert(!memcmp(trimmed.mat_r,x->mat_r,x->count*sizeof *x->mat_r));
        assert(isfinite(x->device.BSIM4IdovVds));
        assert(isfinite(x->device.BSIM4qinv));
    }
}

// Exercise partial requests at a different bias from the last full stamp.
// An unrequested loader must leave even the signs of target zeros alone.
static void check_load_flags(Device *dev,Card *card,OsdiSimInfo sim) {
    Instance *x=&dev->hot;
    double jr[NJ], jq[NJ], expected[NJ], zero[NJ]={0};
    double v[N]={0}, f[N]={0}, q[N]={0};
    sim.prev_solve=v;
    for (int j=0;j<NJ;j++) {
        x->jr[j]=&jr[j];
        x->jq[j]=&jq[j];
    }
    const uint32_t both=CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN;
    const uint32_t requests[]={both,0,CALC_REACT_JACOBIAN,CALC_RESIST_JACOBIAN};
    for (int k=0;k<4;k++) {
        v[0]=v[4]=k ? -0.25 : 0.85;
        v[1]=v[6]=v[7]=k ? 0.6 : 1.2;
        sim.flags=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|requests[k];
        assert(!eval(NULL,dev,card,&sim));
        for (int j=0;j<NJ;j++) jr[j]=jq[j]=expected[j]=-0.0;
        if (requests[k]==both) {
            react(dev,card,1.0);
            for (int i=0;i<x->count;i++) {
                int j=x->active[i].slot;
                expected[j]+=x->mat_r[i]+2.5*jq[j];
            }
        }
        tran(dev,card,2.5);
        assert(!memcmp(jr,expected,sizeof jr));
        if (!(requests[k]&CALC_RESIST_JACOBIAN)) {
            resist(dev,card);
            assert(!memcmp(jr,expected,sizeof jr));
        }
        if (!(requests[k]&CALC_REACT_JACOBIAN)) {
            react(dev,card,2.5);
            assert(!memcmp(jq,expected,sizeof jq));
        }
    }
    // A reactive-only batch must not also load the real scratch cells.
    BatchLane lane={.inst=dev,.model=card,.solve=v,.f=f,.q=q};
    memset(jr,0,sizeof jr);
    memset(jq,0,sizeof jq);
    ZAMS_OSDI_EVAL_BATCH_V1(&lane,1,&sim.paras,0,ANALYSIS_AC|CALC_REACT_JACOBIAN,1);
    assert(!lane.ret && !memcmp(jr,zero,sizeof jr));
    assert(memcmp(jq,zero,sizeof jq));
}

// Compare a mixed batch to separate descriptor calls, including the state
// and every additive target. A limited lane must not affect its successor.
static void check_batch(Device *dev,Card *card,OsdiSimInfo sim) {
    Card other={0};
    Device *second=calloc(1,OSDI_DESCRIPTORS[0].instance_size);
    assert(second);
    OsdiInitInfo init;
    other.given[P_type]=true;
    other.value[P_type].iValue=-card->model.BSIM4type;
    setup_model(NULL,&other,&sim.paras,&init);
    assert(!init.flags);
    setup(NULL,second,&other,300.15,4,&sim.paras,&init);
    assert(!init.flags);
    for (int j=0;j<N;j++) second->hot.map[j]=j;
    for (int j=0;j<NS;j++) second->hot.state[j]=j;

    double bias[N]={1.5,4.5,0,-0.1,1.5,0,4.5,4.5,-0.1,-0.1,-0.1}, zero[N]={0};
    for (int j=0;j<N;j++) bias[j]*=card->model.BSIM4type;
    BatchLane lanes[]={{.inst=dev,.model=card,.solve=bias,.prev=sim.prev_state},
                       {.inst=second,.model=&other,.solve=zero,.prev=sim.prev_state}};
    const uint32_t both=CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN;
    const uint32_t requests[]={both,CALC_RESIST_JACOBIAN,CALC_REACT_JACOBIAN,0,
        ENABLE_LIM|both,ENABLE_LIM|CALC_RESIST_JACOBIAN,ENABLE_LIM|CALC_REACT_JACOBIAN,
        ENABLE_LIM,ENABLE_LIM|INIT_LIM|both};
    for (size_t k=0;k<sizeof requests/sizeof *requests;k++) {
        sim.flags=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|
            CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS|requests[k];
        const bool load_jac=!(sim.flags&INIT_LIM);
        struct Stamp { double f[N], q[N], lr[N], lq[N], jr[NJ], jq[NJ], next[NS]; };
        struct Stamp expected[2]={0}, actual[2]={0};
        uint32_t status[2];
        for (int i=0;i<2;i++) {
            BatchLane *lane=&lanes[i];
            Instance *x=lane->inst;
            struct Stamp *ref=&expected[i], *out=&actual[i];
            sim.prev_solve=lane->solve;
            sim.next_state=ref->next;
            status[i]=eval(NULL,x,lane->model,&sim);
            assert(!(status[i]&EVAL_RET_FLAG_FATAL));
            load_f(x,lane->model,ref->f);
            load_q(x,lane->model,ref->q);
            load_lr(x,lane->model,ref->lr);
            load_lq(x,lane->model,ref->lq);
            for (int j=0;j<NJ;j++) {
                x->jr[j]=&ref->jr[j];
                x->jq[j]=&ref->jq[j];
            }
            if (load_jac) {
                resist(x,lane->model);
                react(x,lane->model,1.0);
            }
            for (int j=0;j<NJ;j++) {
                x->jr[j]=&out->jr[j];
                x->jq[j]=&out->jq[j];
            }
            lane->f=out->f;
            lane->q=out->q;
            lane->lr=out->lr;
            lane->lq=out->lq;
            lane->next=out->next;
        }
        if ((sim.flags&ENABLE_LIM) && !(sim.flags&INIT_LIM))
            assert(status[0]==EVAL_RET_FLAG_LIM && !status[1]);
        ZAMS_OSDI_EVAL_BATCH_V1(lanes,2,&sim.paras,0,sim.flags,load_jac);
        assert(lanes[0].ret==status[0] && lanes[1].ret==status[1]);
        assert(!memcmp(actual,expected,sizeof expected));
    }
    free(second);
}

static const HotSky130 *checked_sky130_cache(Device *dev) {
    // Inspect the byte address before making any over-aligned typed access.
    assert(sizeof(HotSky130)==10*64);
    assert(dev->hot.sky_offset+sizeof(HotSky130)<=sizeof dev->sky_storage);
    assert(((uintptr_t)(dev->sky_storage+dev->hot.sky_offset)&63)==0);
    return sky_constants(dev);
}

// Compare disjoint copies to single-lane calls. Count kernel entries as
// well as comparing bits so an accidentally disabled fast path fails.
static void check_sky130_x4(Device *dev,Card *card,OsdiSimInfo sim) {
    enum { LANES=9 };
    const uint32_t both=CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN;
    const uint32_t newton=ENABLE_LIM|both|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
    const uint32_t probe=EVAL_FAST_RESIDUAL|ENABLE_LIM|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
    const uint32_t ax=EVAL_BYPASS_AX|EVAL_RESET_BYPASS;
    enum History { ZERO, SETTLED, GATE_STEP, JUNCTION_STEP, NONFINITE };
    const struct { uint32_t flags; enum History history; } requests[]={
        {0,ZERO},{both,ZERO},{CALC_RESIST_JACOBIAN,ZERO},{CALC_REACT_JACOBIAN,ZERO},
        {both|CALC_OP|CALC_NOISE,ZERO},{ENABLE_LIM|both,ZERO},{INIT_LIM|ENABLE_LIM|both,ZERO},
        {ENABLE_LIM,SETTLED},{newton,SETTLED},{newton|CALC_OP|CALC_NOISE,SETTLED},
        {newton,GATE_STEP},{newton,JUNCTION_STEP},{newton,NONFINITE},
        {EVAL_FAST_RESIDUAL,ZERO},{probe,SETTLED},{probe,GATE_STEP},{probe,JUNCTION_STEP},
        {probe,NONFINITE},{probe|INIT_LIM,ZERO},{probe|both,SETTLED},
        {ax|newton,SETTLED},{ax|newton,GATE_STEP},{ax|newton,JUNCTION_STEP},{ax|newton,NONFINITE},
        {ax|CALC_RESIST_JACOBIAN,ZERO},{ax|CALC_REACT_JACOBIAN,ZERO},
        {ax|probe,GATE_STEP},{ax|probe,JUNCTION_STEP}};
    Card other=*card;
    // Shared model selectors do not imply shared geometry or temperature.
    Device *wide=calloc(1,OSDI_DESCRIPTORS[0].instance_size);
    assert(wide);
    wide->given[P_w]=wide->given[P_l]=true;
    wide->value[P_w].rValue=3.2e-6;
    wide->value[P_l].rValue=0.35e-6;
    OsdiInitInfo init;
    setup(NULL,wide,card,293.15,4,&sim.paras,&init);
    assert(!init.flags);
    assert(memcmp(checked_sky130_cache(wide),checked_sky130_cache(dev),sizeof(HotSky130)));
    for (int j=0;j<N;j++) wide->hot.map[j]=j;
    for (int j=0;j<NS;j++) wide->hot.state[j]=j;
    double bias[LANES][N]={0}, prev[LANES][NS];
    for (int i=0;i<LANES;i++) {
        double d=i%2 ? -0.35 : 0.82, g=0.27*i, b=-0.03*i;
        double v[]={d,g,0,b,d-0.002,0.003,g,g,b+0.004,b-0.003,b+0.007};
        for (int j=0;j<N;j++) bias[i][j]=i ? card->model.BSIM4type*v[j] : -0.;
        // Seed each lane from a separate generic sweep, including reverse
        // operation, so the next probe starts from a settled bias.
        BatchLane seed={.inst=i%3 ? dev : wide,.model=card,.solve=bias[i],.next=prev[i]};
        eval_batch(&seed,1,&sim.paras,ANALYSIS_TRAN|both,0,false);
        assert(!seed.ret);
    }
    for (size_t r=0;r<sizeof requests/sizeof *requests;r++) {
        uint32_t flags=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|requests[r].flags;
        enum History history=requests[r].history;
        bool fast=(flags&EVAL_FAST_RESIDUAL) && !(flags&both);
        // A nonfinite history forces only that lane off the fast path.
        // Finite gate and junction steps must still use it after limiting.
        const bool step=history==GATE_STEP || history==JUNCTION_STEP;
        const bool fallback=step || history==NONFINITE;
        double gate=bias[3][1], db=bias[3][10], old=prev[3][7];
        if (history==GATE_STEP) bias[3][1]=card->model.BSIM4type*6.0;
        if (history==JUNCTION_STEP) bias[3][10]=card->model.BSIM4type*2.0;
        if (history==NONFINITE) prev[3][7]=NAN;
        for (int split=-1;split<=(fallback ? -1 : 4);split++) {
            struct Stamp { double f[N], q[N], lr[N], lq[N], jr[NJ], jq[NJ], next[NS]; };
            struct Stamp output[2][LANES]={0};
            Device copy[2][LANES];
            BatchLane batch[2][LANES];
            for (int run=0;run<2;run++) {
                for (int i=0;i<LANES;i++) {
                    Device *device=&copy[run][i];
                    Device *source=i%3 ? dev : wide;
                    *device=*source;
                    device->shared=size_storage(source);
                    Instance *x=&device->hot;
                    x->bound_self=0;
                    x->device.BSIM4cggb=NAN;
                    x->device.BSIM4von=10.+i;
                    x->device.BSIM4mode=10+i;
                    if (run && history==ZERO && !(flags&(CALC_NOISE|CALC_OP))) {
                        // Relocation must not rebuild the cache or fetch
                        // these inputs from the cold copy.
                        BSIM4instance *h=&x->device;
                        h->BSIM4Aseff=h->BSIM4Pdeff=h->BSIM4SjctTempRevSatCur=NAN;
                        h->BSIM4vth0=h->BSIM4u0temp=h->BSIM4vsattemp=NAN;
                        h->BSIM4k2ox=h->BSIM4vfbzb=h->BSIM4coxp=NAN;
                        h->BSIM4grbpd=h->BSIM4sourceConductance=NAN;
                        h->BSIM4trnqsMod=1; // selector is already specialized
                    }
                    struct Stamp *out=&output[run][i];
                    for (int j=0;j<NJ;j++) {
                        x->jr[j]=&out->jr[j];
                        x->jq[j]=&out->jq[j];
                    }
                    batch[run][i]=(BatchLane){.inst=device,.model=i==split ? &other : card,
                        .solve=bias[i],.prev=history==ZERO ? sim.prev_state : prev[i],
                        .next=out->next,.f=out->f,
                        .q=out->q,.lr=out->lr,.lq=out->lq};
                }
            }
            for (int i=0;i<LANES;i++) {
                // Include residual-only lanes in the generic full-load oracle.
                eval_batch(&batch[0][i],1,&sim.paras,flags,1,false);
            }
            residual_calls=0;
            ZAMS_OSDI_EVAL_BATCH_V1(batch[1],LANES,&sim.paras,0,flags,!fast);
            const int expected=fast ? LANES-(history==NONFINITE) : 0;
            assert(residual_calls==expected);
            for (int i=0;i<LANES;i++) {
                assert(batch[0][i].ret==batch[1][i].ret);
                assert(!(batch[1][i].ret&EVAL_RET_FLAG_FATAL));
                if (history!=ZERO)
                    assert(batch[1][i].ret==((step && i==3) ? EVAL_RET_FLAG_LIM : 0));
                Device *a=&copy[0][i], *b=&copy[1][i];
                const HotSky130 *original=sky_constants(i%3 ? dev : wide);
                assert(!memcmp(checked_sky130_cache(b),original,sizeof *original));
                assert(b->hot.device.BSIM4von==10.+i && b->hot.device.BSIM4mode==10+i);
                if (fast && !(history==NONFINITE && i==3)) {
                    struct Stamp *ref=&output[0][i], *got=&output[1][i];
                    check_residual(&batch[0][i],&batch[1][i],1e-12);
                    assert(!memcmp(ref->lr,got->lr,sizeof ref->lr));
                    assert(!memcmp(ref->lq,got->lq,sizeof ref->lq));
                    assert(!memcmp(ref->next,got->next,sizeof ref->next));
                    assert(!memcmp(ref->jr,got->jr,sizeof ref->jr));
                    assert(!memcmp(ref->jq,got->jq,sizeof ref->jq));
                    struct Stamp single={0};
                    BatchLane lane=batch[1][i];
                    lane.f=single.f; lane.q=single.q; lane.lr=single.lr; lane.lq=single.lq;
                    lane.next=single.next;
                    selected=GENERIC;
                    ZAMS_OSDI_EVAL_BATCH_V1(&lane,1,&sim.paras,0,flags,0);
                    assert(lane.ret==batch[1][i].ret && selected==SKY130_RES);
                    assert(!memcmp(got,&single,sizeof single));
                } else {
                    assert(!memcmp(&output[0][i],&output[1][i],sizeof output[0][i]));
                    assert(!memcmp(a->hot.f,b->hot.f,sizeof a->hot.f));
                    assert(!memcmp(a->hot.q,b->hot.q,sizeof a->hot.q));
                }
                assert(!memcmp(a->hot.lr,b->hot.lr,sizeof a->hot.lr));
                assert(!memcmp(a->hot.lq,b->hot.lq,sizeof a->hot.lq));
                if ((flags&both) || (fast && history==NONFINITE && i==3)) {
                    assert(!memcmp(a->hot.mat_r,b->hot.mat_r,sizeof a->hot.mat_r));
                    assert(!memcmp(&a->hot.device.BSIM4cggb,&b->hot.device.BSIM4cggb,sizeof(double)));
                } else {
                    Device *source=i%3 ? dev : wide;
                    assert(!memcmp(source->hot.mat_r,b->hot.mat_r,sizeof b->hot.mat_r));
                    assert(isnan(b->hot.device.BSIM4cggb));
                }
                assert(!memcmp(a->op,b->op,sizeof a->op));
                assert(!memcmp(a->power,b->power,sizeof a->power));
            }
            if (fast && split<0 && history!=NONFINITE) {
                // Rotate all nine inputs through every batch position.
                // Compare full stamps and limiter history.
                for (int shift=1;shift<LANES;shift++) {
                    struct Stamp rotated[LANES]={0};
                    BatchLane shuffled[LANES];
                    for (int j=0;j<LANES;j++) {
                        int i=(j+shift)%LANES;
                        shuffled[j]=batch[1][i];
                        shuffled[j].f=rotated[i].f;
                        shuffled[j].q=rotated[i].q;
                        shuffled[j].lr=rotated[i].lr;
                        shuffled[j].lq=rotated[i].lq;
                        shuffled[j].next=rotated[i].next;
                    }
                    residual_calls=0;
                    ZAMS_OSDI_EVAL_BATCH_V1(shuffled,LANES,&sim.paras,0,flags,0);
                    // cx always runs the kernel, even at identical pins.
                    assert(residual_calls==LANES);
                    assert(!memcmp(rotated,output[1],sizeof rotated));
                    for (int j=0;j<LANES;j++)
                        assert(shuffled[j].ret==batch[1][(j+shift)%LANES].ret);
                }
                if (history==SETTLED) {
                    // Neither a different kernel nor a nonfinite pin should
                    // force neighboring devices off the scalar residual path.
                    double saved=bias[3][10];
                    bias[3][10]=NAN;
                    copy[1][2].hot.is_sky130=false;
                    residual_calls=0;
                    ZAMS_OSDI_EVAL_BATCH_V1(batch[1],LANES,&sim.paras,0,flags,0);
                    assert(residual_calls==LANES-2);
                    bias[3][10]=saved;
                    copy[1][2].hot.is_sky130=true;
                }
            }
            if (split<0 && (flags&CALC_NOISE)) {
                // Fail after lane zero publishes. Preserve every saved mode and von.
                fail_noise=&copy[1][1].hot.device;
                ZAMS_OSDI_EVAL_BATCH_V1(batch[1],4,&sim.paras,0,flags,1);
                fail_noise=NULL;
                assert(batch[1][1].ret==EVAL_RET_FLAG_FATAL);
                for (int i=0;i<4;i++) {
                    BSIM4instance *h=&copy[1][i].hot.device;
                    assert(h->BSIM4von==10.+i && h->BSIM4mode==10+i);
                }
            }
        }
        bias[3][1]=gate;
        bias[3][10]=db;
        prev[3][7]=old;
    }
    free(wide);
}

typedef struct {
    double f[N], q[N], lr[N], lq[N], jr[NJ], jq[NJ], next[NS];
} Probe;

static uint32_t probe_batch(Device *dev,Card *card,double *v,double *prev,double gmin,
                            uint32_t flags,Probe *out,bool oracle) {
    char *names[]={"gmin",NULL};
    OsdiSimParas paras={.names=names,.vals=&gmin};
    memset(out,0,sizeof *out);
    for (int i=0;i<NJ;i++) {
        dev->hot.jr[i]=out->jr+i;
        dev->hot.jq[i]=out->jq+i;
    }
    BatchLane lane={.inst=dev,.model=card,.solve=v,.prev=prev,.next=out->next,
        .f=out->f,.q=out->q,.lr=out->lr,.lq=out->lq};
    flags|=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL;
    selected=GENERIC;
    if (oracle) eval_batch(&lane,1,&paras,flags,1,false);
    else ZAMS_OSDI_EVAL_BATCH_V1(&lane,1,&paras,0,flags,(flags&BIT_JAC)!=0);
    return lane.ret;
}

#ifdef BSIM4_AX_SIMD
static void *check_ax_worker(void *arg) {
    AxLane *a=arg;
    AxParams expected[2];
    for (int j=0;j<2;j++)
        ax_parameters(expected+j,a[j].hot,a[j].size,a[j].CKTtemp);
    AxParams *slot=ax_cache.recent+a->param_id%AX_RECENT;
    assert(!slot->id);
    // Both generations must survive each transpose, including when a
    // later lane hits the column just warmed by the first one.
    for (int j=0;j<2;j++) {
        AxLane *in[]={a+j,a+(1-j),a+j,a+(1-j)};
        const AxParams *p[4];
        ax_columns(p,in,4);
        assert(p[0]==slot && p[2]==slot && slot->id==a[j].param_id);
        for (int i=0;i<4;i++)
            assert(!memcmp(p[i]->field,expected[(i+j)%2].field,sizeof p[i]->field));
    }
    return NULL;
}

static void check_ax_tiles(Device *dev) {
    const AxKernel *kernel=ax_kernel();
    if (!kernel) return;
    const HotSky130 *hot=sky_constants(dev);
    const Size *size=size_storage(dev);
    double temp=dev->hot.temp;
    int width=kernel->width;
    // Two groups guarantee one complete setup tile even if setup began
    // partway through a group. No evaluation should need to repack it.
    uint64_t ids[AX_MAX_WIDTH];
    for (int i=0;i<2*width;i++) ids[i%width]=ax_setup(hot,size,temp);
    bool miss;
    double *tile=ax_slot(ids,width,&miss);
    assert(!miss && !((uintptr_t)tile&63));
    AxParams expected;
    ax_parameters(&expected,hot,size,temp);
    for (int j=0;j<AX_FIELDS;j++) for (int i=0;i<width;i++)
        assert(!memcmp(tile+j*width+i,expected.field+j,sizeof(double)));

    // Reuse the same addresses for changed temperatures until the original
    // column is evicted. Check reconstruction from the original setup data.
    AxLane a={.param_id=ids[0],.hot=hot,.size=size,.CKTtemp=temp};
    AxLane collision[]={a,a};
    for (int i=1;i<=AX_RECENT;i++) {
        uint64_t id=ax_setup(hot,size,temp+i);
        assert(id!=ids[0]);
        if (id%AX_RECENT==ids[0]%AX_RECENT) {
            collision[1].param_id=id;
            collision[1].CKTtemp=temp+i;
        }
    }
    assert(ax_cache.recent[ids[0]%AX_RECENT].id!=ids[0]);
    assert(collision[1].param_id!=ids[0]);
    pthread_t worker;
    if (pthread_create(&worker,NULL,check_ax_worker,collision) || pthread_join(worker,NULL)) abort();
    AxLane *in[]={&a};
    const AxParams *p;
    ax_columns(&p,in,1);
    assert(!memcmp(p->field,expected.field,sizeof expected.field));
}
#endif

// Exercise both compiled widths where available, including disabled
// submodels, mixed current cutoffs and every possible padded tail.
static void check_ax_channel(Device *dev) {
#ifdef BSIM4_AX_SIMD
    // Test masked CPUID combinations without executing unsupported code.
    const AxKernel *four=ax_select_kernel(true,false,false), *eight=ax_select_kernel(true,true,true);
    assert(four->width==4 && four->run==ax_channel_avx2);
    assert(eight->width==8 && eight->run==ax_channel_avx512);
    for (int mask=0;mask<8;mask++)
        assert(ax_select_kernel(mask&1,mask&2,mask&4)==(mask==7 ? eight : mask&1 ? four : NULL));
    assert(ax_kernel()==(!__builtin_cpu_supports("avx2") ? NULL :
                         __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512vl") ?
                         eight : four));
    for (int w=4;w<=8;w+=4) {
        if (!ax_kernel() || w>ax_kernel()->width) continue;
        AxLane lanes[AX_BATCH];
        for (int n=1;n<=AX_BATCH;n++) {
            for (int j=0;j<n;j++) {
                int i=j+17*n;
                lanes[j]=(AxLane){.param_id=dev->param_id,.hot=sky_constants(dev),.size=size_storage(dev),.CKTtemp=dev->hot.temp,
                    .vgs=j%5 ? (i%37-16)*0.1 : -2.,.vds=(i%9-4)*0.45,.vbs=(i%13-10)*0.12,
                    .allow_cutoff=j%3!=1};
                lanes[j].slopes.gm=lanes[j].junction.BSIM4gbd=lanes[j].junction.cgdo=NAN;
            }
            (w==4 ? four : eight)->run(lanes,n);
            for (int j=0;j<n;j++) {
                const AxLane *a=lanes+j;
                assert(isnan(a->slopes.gm) && isnan(a->junction.BSIM4gbd) && isnan(a->junction.cgdo));
                CKTcircuit c={.CKTtemp=a->CKTtemp};
                SkyChannel ref=sky130_channel(&c,a->hot,a->size,a->allow_cutoff,a->vgs,a->vds,a->vbs);
                assert(a->cutoff==c.cutoff && !memcmp(&ref,&a->out,sizeof ref));
            }
        }
    }
#else
    (void)dev;
    assert(!ax_kernel());
#endif
}

// Count real, post-bypass rows at the target boundary. Keep the scalar
// oracle on exactly the same history and host buffers.
static int ax_rows, ax_partials, ax_groups;
static void count_ax(AxLane *group,int n) {
    assert(n>=2 && n<=AX_BATCH && n%ax_kernel()->width!=1);
    ++ax_groups;
    ax_rows+=n;
    for (int j=0;j<n;j++) {
        assert(group[j].jacobian==group[0].jacobian);
        ax_partials+=group[j].jacobian;
    }
    ax_kernel()->run(group,n);
}

static void check_ax_batch(int body) {
    enum { LANES=AX_BATCH+3 };
    Card cards[4]={0};
    OsdiSimParas paras={0};
    OsdiInitInfo init;
    for (int i=0;i<4;i++) {
        Card *a=cards+i;
        a->given[P_type]=a->given[P_rbodymod]=a->given[P_rsh]=true;
        a->value[P_type].iValue=i%2 ? -1 : 1;
        a->value[P_rbodymod].iValue=body<0 ? i/2 : body;
        if (!a->value[P_rbodymod].iValue) {
            a->given[P_permod]=true;
            a->value[P_permod].iValue=i%2;
        }
        a->value[P_rsh].rValue=12.5;
        if (i>=2) {
            a->given[P_vth0]=true;
            a->value[P_vth0].rValue=a->value[P_type].iValue*0.52;
        }
        setup_model(NULL,a,&paras,&init);
        assert(!init.flags);
    }
    Probe out[2][LANES]={0};
    BatchLane batch[2][LANES];
    double v[LANES][N], prev[LANES][NS];
    for (int j=0;j<LANES;j++) {
        Card *card=cards+j%4;
        double d=j%3 ? 0.8 : -0.25, g=j%4 ? 1.1 : -2., b=-0.1;
        double pin[]={d,g,0,b,d,0,g,g,b,b,b};
        for (int i=0;i<N;i++) v[j][i]=card->model.BSIM4type*pin[i];
        for (int r=0;r<2;r++) {
            Device *dev=calloc(1,OSDI_DESCRIPTORS[0].instance_size);
            assert(dev);
            dev->given[P_w]=dev->given[P_l]=true;
            dev->value[P_w].rValue=(1.+0.1*j)*1e-6;
            dev->value[P_l].rValue=(0.2+0.01*j)*1e-6;
            dev->given[P_nrd]=dev->given[P_nrs]=true;
            dev->value[P_nrd].rValue=(j&1) ? 0.75 : 0.;
            dev->value[P_nrs].rValue=(j&2) ? 1.25 : 0.;
            setup(NULL,dev,card,245.+8*j,4,&paras,&init);
            assert(!init.flags && (dev->hot.is_sky130 || dev->hot.soa_planar));
            Instance *x=&dev->hot;
            for (int i=0;i<N;i++) x->map[i]=i;
            for (int i=0;i<NS;i++) x->state[i]=i;
            Probe *o=&out[r][j];
            for (int i=0;i<NJ;i++) {
                x->jr[i]=o->jr+i;
                x->jq[i]=o->jq+i;
            }
            batch[r][j]=(BatchLane){.inst=dev,.model=card,.solve=v[j],.prev=prev[j],.next=o->next,
                                    .f=o->f,.q=o->q,.lr=o->lr,.lq=o->lq};
        }
#ifdef BSIM4_AX_SIMD
        if (!j && body==1) check_ax_tiles(batch[0][j].inst);
#endif
        check_ax_channel(batch[0][j].inst);
    }
    const uint32_t ax=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|
        EVAL_BYPASS_AX|EVAL_OVERWRITE|EVAL_REPORT_HITS;
    AxKernel counted={count_ax,ax_kernel() ? ax_kernel()->width : 0};
    const AxKernel *kernel=ax_kernel() ? &counted : NULL;
    // Chord probes also occur without an AX preset. An ordinary V1
    // residual has a separate bitwise contract. Exercise both, then vary
    // gmin with exactly the same setup images and group membership.
    const uint32_t plain=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL;
    const uint32_t requests[]={BIT_JAC,0,EVAL_FAST_RESIDUAL,EVAL_FAST_RESIDUAL};
    char *names[]={"gmin",NULL};
    for (unsigned k=0;k<sizeof requests/sizeof *requests;k++) {
        double gmin=1e-12*(k+1);
        OsdiSimParas sim={.names=names,.vals=&gmin};
        ax_rows=ax_partials=0;
        for (int i=0;i<2;i++) {
            memset(out[i],0,sizeof out[i]);
            eval_batch_impl(batch[i],LANES,&sim,plain|requests[k],k==0,true,i ? kernel : NULL);
        }
        assert(ax_rows==(kernel ? LANES : 0));
        assert(ax_partials==(k<2 ? ax_rows : 0));
        assert(!memcmp(out[0],out[1],sizeof out[0]));
    }
    // Interleaved cards, dimensions, signs and layouts share one group.
    // Exercise every remainder, including a scalar tail after a full pack.
    for (int n=1;n<=AX_BATCH;n++) {
        ax_rows=ax_groups=0;
        for (int i=0;i<2;i++)
            eval_batch_impl(batch[i],n,&paras,ax|EVAL_FAST_RESIDUAL|EVAL_RESET_BYPASS,
                            0,true,i ? kernel : NULL);
        int packed=kernel ? n-(n%kernel->width==1) : 0;
        assert(ax_rows==packed && ax_groups==(packed!=0));
        assert(!memcmp(out[0],out[1],sizeof out[0]));
        for (int j=0;j<n;j++) assert(batch[0][j].ret==batch[1][j].ret);
    }
    // A Jacobian request without EVAL_FAST_RESIDUAL must use the packed
    // partials, including its padded final group. Check inactive slots too.
    ax_rows=ax_partials=ax_groups=0;
    for (int i=0;i<2;i++) {
        for (int j=0;j<LANES;j++) {
            memset(out[i][j].jr,0xff,sizeof out[i][j].jr);
            memset(out[i][j].jq,0xff,sizeof out[i][j].jq);
        }
        eval_batch_impl(batch[i],LANES,&paras,ax|BIT_JAC,1,true,i ? kernel : NULL);
        for (int j=0;j<LANES;j++) assert(batch[i][j].ret==RET_JAC_RESIDENT);
    }
    assert(ax_rows==(kernel ? LANES : 0) && ax_partials==ax_rows && ax_groups==(kernel ? 2 : 0));
    assert(!memcmp(out[0],out[1],sizeof out[0]));
    for (int j=0;j<LANES;j++) {
        memcpy(prev[j],out[0][j].next,sizeof prev[j]);
        if (j%5) v[j][1]+=j%5==1 ? 1e-10 : 0.003;
    }
    // Mix exact and Taylor hits with misses, one limited probe and a
    // nonfinite history. All pre-existing Newton stamps must survive.
    prev[7][2]=6.;
    prev[13][7]=NAN;
    const uint32_t probe=ax|ENABLE_LIM|EVAL_FAST_RESIDUAL|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
    ax_rows=ax_partials=residual_calls=0;
    eval_batch_impl(batch[0],LANES,&paras,probe,0,true,NULL);
    const int misses=residual_calls;
    assert(misses>4 && misses<LANES-1);
    residual_calls=0;
    eval_batch_impl(batch[1],LANES,&paras,probe,0,true,kernel);
    // The single limited probe uses the scalar derivative correction.
    assert(residual_calls==misses && ax_rows==(kernel ? misses-1 : 0));
    assert(!ax_partials);
    assert(!memcmp(out[0],out[1],sizeof out[0]));
    // Lane zero reverses. Only SKY130 admits history-free AX reuse on
    // that first restored state. Planar keeps the existing stricter test.
    assert(batch[1][0].ret==(body==1 ? RET_JAC_RESIDENT : 0));
    assert(batch[1][1].ret==(RET_TAYLOR|RET_JAC_RESIDENT));
    assert(batch[1][7].ret&EVAL_RET_FLAG_LIM);
    for (int j=0;j<LANES;j++) {
        Device *a=batch[0][j].inst, *b=batch[1][j].inst;
        assert(batch[0][j].ret==batch[1][j].ret && !memcmp(&a->ref,&b->ref,sizeof a->ref));
        free(a);
        free(b);
    }
}

static void check_bypass(Device *dev,Card *card,bool alternate) {
    Device oracle=*dev;
    oracle.shared=size_storage(dev);
    Instance *x=&dev->hot;
    const int type=x->pub.sign;
    double v[N]={0.75,0,0,-0.125,0.75,0,0,0,-0.125,-0.125,-0.125};
    for (int j=0;j<N;j++) v[j]*=type;
    Probe anchor,actual,full;
    const uint32_t lim=ENABLE_LIM|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
    assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_BYPASS_AX|BIT_JAC,&anchor,false));
    assert(dev->ref.valid && ((uint32_t)dev->ref.caps&BIT_JAC)==BIT_JAC);
    // Neither an identical cx load nor a changed cx bias may read or
    // overwrite the cold reference, even when a reset bit is supplied.
    Reference saved=dev->ref;
    for (int i=0;i<2;i++) {
        v[1]=type*i*0.75;
        assert(!probe_batch(dev,card,v,NULL,1e-12,BIT_JAC|EVAL_RESET_BYPASS,&actual,false));
        if (x->is_sky130) assert(selected==SKY130);
        assert(!memcmp(&saved,&dev->ref,sizeof saved));
        assert(!probe_batch(&oracle,card,v,NULL,1e-12,BIT_JAC,&full,true));
        assert(!memcmp(&actual,&full,sizeof full));
    }
    v[1]=0.;
    for (int i=0;i<2;i++) {
        double shifted[N];
        for (int j=0;j<N;j++) shifted[j]=v[j]+i*0.25;
        assert(!probe_batch(dev,card,shifted,anchor.next,1e-12,EVAL_BYPASS_AX|BIT_JAC|lim,&actual,false));
        if (x->is_sky130) assert(selected==GENERIC);
        assert(!probe_batch(&oracle,card,shifted,anchor.next,1e-12,BIT_JAC|lim,&full,true));
        assert(!memcmp(&actual,&full,sizeof full));
    }
    // Two probes from one exact anchor, then return to it. Check both
    // contractions independently using the host's actual matrix slots.
    for (int i=0;i<2;i++) {
        double step=type*(i ? 5e-5 : 1e-6);
        v[1]=step;
        uint32_t preset=i ? EVAL_BYPASS_MX : EVAL_BYPASS_AX;
        assert(!probe_batch(dev,card,v,anchor.next,1e-12,preset|lim,&actual,false));
        assert(dev->ref.valid && ((uint32_t)dev->ref.caps&BIT_JAC)==BIT_JAC);
        if (x->is_sky130) assert(selected==GENERIC);
        assert(!probe_batch(&oracle,card,v,anchor.next,1e-12,lim,&full,true));
        for (int j=0;j<x->count;j++) {
            Entry e=x->active[j];
            if (e.col!=1) continue;
            check_ulp(anchor.f[e.row]+anchor.jr[e.slot]*step,actual.f[e.row]);
            check_ulp(anchor.q[e.row]+anchor.jq[e.slot]*step,actual.q[e.row]);
        }
        for (int j=0;j<N;j++) assert(fabs(actual.f[j]-full.f[j])<1e-14);
        assert(!memcmp(actual.next,full.next,11*sizeof(double)));
        check_ulp(anchor.next[11],actual.next[11]);
    }
    v[1]=0;
    assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_BYPASS_AX|BIT_JAC,&actual,false));
    assert(!memcmp(&anchor,&actual,sizeof actual));
    // Neither a partial Jacobian nor a changed gmin can supply a tangent.
    v[1]=2e-6;
    assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_BYPASS_AX|CALC_RESIST_JACOBIAN,&actual,false));
    assert(((uint32_t)dev->ref.caps&BIT_JAC)==CALC_RESIST_JACOBIAN);
    v[1]+=1e-7;
    assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_BYPASS_AX|BIT_JAC,&actual,false));
    assert(dev->ref.dv[1]==v[1]);
    assert(!probe_batch(dev,card,v,NULL,1e-8,EVAL_BYPASS_AX,&actual,false));
    assert(dev->ref.gmin==1e-12);
    assert(!probe_batch(&oracle,card,v,NULL,1e-8,0,&full,true));
    assert(!memcmp(&actual,&full,sizeof full));
    // A changed limiter history vetoes reuse, without evicting the anchor.
    anchor.next[2]=6.;
    assert(probe_batch(dev,card,v,anchor.next,1e-12,EVAL_BYPASS_AX|lim,&actual,false)==EVAL_RET_FLAG_LIM);
    assert(dev->ref.valid && dev->ref.dv[1]==v[1]);
    // Exercise both physical budgets across threshold. Check real hits on
    // conducting devices, and compare their residuals to independent loads.
    for (int mx=0;mx<2;mx++) {
        uint32_t preset=mx ? EVAL_BYPASS_MX : EVAL_BYPASS_AX;
        int active=0;
        for (int i=0;i<=20;i++) {
            v[1]=type*i*0.1;
            assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_BYPASS_AX|BIT_JAC,&anchor,false));
            const BSIM4instance *h=&x->device;
            const double id=fabs(h->BSIM4m*h->BSIM4mult_i)*fabs(h->BSIM4cd);
            // ngspice 47 b4ld.c uses |I| * reltol + abstol. Compare
            // the 5% host reserve against an independent full device load.
            const double budget=alternate ? 0.05*(2e-12+2e-4*id)
                : mx ? 0.05*(1e-12+5e-4*id) : 5e-14;
            v[1]+=type*(mx ? 4.99e-5 : 9.99e-7);
            uint32_t ret=probe_batch(dev,card,v,NULL,1e-12,preset|EVAL_REPORT_HITS,&actual,false);
            assert(!probe_batch(&oracle,card,v,NULL,1e-12,0,&full,true));
            assert(ret==0 || ret==RET_TAYLOR || (mx && x->is_sky130 && ret==RET_TABLE));
            if (ret!=RET_TABLE)
                for (int j=0;j<N;j++) assert(fabs(actual.f[j]-full.f[j])<=budget);
            if (id>1e-6 && ret==RET_TAYLOR) active++;
        }
        assert(active>0);
    }
    // At zero Vds the current tolerance is absolute, even in strong
    // inversion. Large gds must veto a full-radius mx perturbation.
    v[0]=v[4]=0.;
    assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_BYPASS_AX|BIT_JAC,&anchor,false));
    v[0]=v[4]=type*4.99e-5;
    assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_BYPASS_MX|EVAL_REPORT_HITS,&actual,false));
    assert(!probe_batch(&oracle,card,v,NULL,1e-12,0,&full,true));
    assert(!memcmp(&actual,&full,sizeof full));
    v[0]=v[4]=0.;
    assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_BYPASS_AX|BIT_JAC,&actual,false));
    assert(!memcmp(&anchor,&actual,sizeof actual));
}

static void check_mx_slopes(Device *dev,Card *card,double *v,uint32_t residual,const Probe *jacobian,double step) {
    for (int col=0;col<N;col++) {
        Probe plus,minus;
        double old=v[col];
        v[col]=old+step;
        assert(probe_batch(dev,card,v,NULL,1e-12,residual,&plus,false)==RET_TABLE);
        v[col]=old-step;
        assert(probe_batch(dev,card,v,NULL,1e-12,residual,&minus,false)==RET_TABLE);
        v[col]=old;
        for (int k=0;k<dev->hot.count;k++) {
            Entry e=dev->hot.active[k];
            if (e.col!=col) continue;
            double jr=(plus.f[e.row]-minus.f[e.row])/(2.*step);
            double jq=(plus.q[e.row]-minus.q[e.row])/(2.*step);
            assert(fabs(jacobian->jr[e.slot]-jr)<1e-11);
            assert(fabs(jacobian->jq[e.slot]-jq)<3e-22);
        }
    }
}

// Compare both polarities and D/S directions against independent Berkeley
// stamps. Repeat with a warm registry and with the residual-only kernel.
static void check_mx_table(Device *dev,Card *card) {
    Device oracle=*dev;
    oracle.shared=size_storage(dev);
    const uint32_t flags=EVAL_REPORT_HITS|EVAL_RESET_BYPASS|EVAL_BYPASS_MX;
    const uint32_t residual=flags|EVAL_FAST_RESIDUAL;
    for (int i=-8;i<=8;i++) {
        double d=i*0.107+0.04112, g=0.91+i*0.0871;
        double b=fmin(0.,d)-0.09012;
        double v[]={d,g,0.,b,d-0.002,0.003,g,g,b,b-0.01,b-0.03};
        for (int j=0;j<N;j++) v[j]*=dev->hot.pub.sign;
        Probe full,actual,again,jacobian;
        assert(!probe_batch(&oracle,card,v,NULL,1e-12,BIT_JAC,&full,true));
        assert(probe_batch(dev,card,v,NULL,1e-12,residual,&actual,false)==RET_TABLE);
        assert(dev->ref.valid && ((uint32_t)dev->ref.caps&BIT_TABLE));
        Reference residual_ref=dev->ref;
        assert(probe_batch(dev,card,v,NULL,1e-12,residual|EVAL_OVERWRITE,&again,false)==RET_TABLE);
        assert(selected==SKY130_TABLE_RES);
        assert(!memcmp(&actual,&again,sizeof actual));
        assert(!memcmp(&residual_ref,&dev->ref,sizeof residual_ref));
        assert(!probe_batch(dev,card,v,NULL,1e-12,residual&~EVAL_RESET_BYPASS,&again,false));
        assert(selected==GENERIC); // Tier 0 skipped the load.
        assert(!memcmp(&actual,&again,sizeof actual));
        assert(probe_batch(dev,card,v,NULL,1e-12,residual,&again,false)==RET_TABLE);
        assert(!memcmp(&actual,&again,sizeof actual));
        assert(probe_batch(dev,card,v,NULL,1e-12,flags|BIT_JAC,&jacobian,false)==RET_TABLE);
        Reference reference=dev->ref;
        Probe published;
        assert(probe_batch(dev,card,v,NULL,1e-12,flags|BIT_JAC|EVAL_OVERWRITE,&published,false)
               ==(RET_TABLE|RET_JAC_RESIDENT));
        assert(!memcmp(&published,&jacobian,sizeof published));
        assert(!memcmp(&reference,&dev->ref,sizeof reference));
        // Force a residual miss with an existing Newton tangent. Poison
        // the instance buffers and verify neither is used as scratch.
        for (int j=0;j<N;j++) dev->hot.f[j]=dev->hot.q[j]=42.;
        BSIM4instance saved=dev->hot.device;
        const uint32_t direct=(residual&~EVAL_RESET_BYPASS)|EVAL_OVERWRITE;
        assert(probe_batch(dev,card,v,NULL,1e-7,direct,&published,false)==RET_TABLE);
        assert(selected==SKY130_TABLE_RES);
        assert(!memcmp(&reference,&dev->ref,sizeof reference));
        assert(!memcmp(&saved,&dev->hot.device,sizeof saved));
        for (int j=0;j<N;j++) assert(dev->hot.f[j]==42. && dev->hot.q[j]==42.);
        assert(probe_batch(dev,card,v,NULL,1e-7,direct&~EVAL_OVERWRITE,&again,false)==RET_TABLE);
        assert(selected==SKY130_RES && !memcmp(&published,&again,sizeof again));
        assert(!memcmp(&reference,&dev->ref,sizeof reference));
        const BSIM4instance *h=&dev->hot.device;
        check_ulp(-(h->BSIM4qgate+h->BSIM4qdrn+h->BSIM4qbulk),h->BSIM4qsrc);
        for (int j=0;j<N;j++) {
            // Body interpolation is linear. Bound the error against the
            // channel current (terminal currents include series branches).
            double id=fabs(oracle.hot.device.BSIM4cd);
            assert(fabs(actual.f[j]-full.f[j])<1e-12+0.001*id);
            assert(fabs(actual.q[j]-full.q[j])<1e-19+0.0011*fabs(full.q[j]));
            assert(fabs(actual.f[j]-jacobian.f[j])<1e-17);
            check_ulp(actual.q[j],jacobian.q[j]);
        }
        assert(!memcmp(actual.next,full.next,(NS-1)*sizeof(double)));
        assert(!memcmp(jacobian.next,actual.next,sizeof actual.next));
        assert(fabs(actual.next[NS-1]-full.next[NS-1])<1e-3);
        check_mx_slopes(dev,card,v,residual,&jacobian,1e-6);
        assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_FAST_RESIDUAL|EVAL_BYPASS_AX,&again,false));
        assert(!memcmp(again.q,full.q,sizeof full.q));
        assert(!probe_batch(dev,card,v,NULL,1e-12,EVAL_FAST_RESIDUAL,&again,false));
        assert(!memcmp(again.q,full.q,sizeof full.q));
    }
    for (int i=1;i<MX_DS-1;i++) {
        MxBasis left=mx_basis(i-1e-9,MX_DS,mx_dstep,true), right=mx_basis(i,MX_DS,mx_dstep,true);
        for (int j=0;j<MX_DS;j++) {
            int l=j-left.first, r=j-right.first;
            double dl=l>=0 && l<4 ? left.dw[l] : 0.;
            double dr=r>=0 && r<4 ? right.dw[r] : 0.;
            assert(fabs(dl-dr)<2e-7);
        }
    }
}

// Compare the complete native sample to scalar reductions, including the
// physical leakage order. Use both ghost stencils and the extended slabs.
static void check_mx_components(Device *dev) {
    CKTcircuit c={.instance=&dev->hot.device,.CKTtemp=dev->hot.temp};
    const HotSky130 *hot=sky_constants(dev);
    const double gates[]={-1.98,-1.97,-1.98+84*mx_gstep,0.923,1.97,1.98};
    const double drains[]={0.,0.013,23*mx_dstep,0.751,1.974,1.98};
    const double bodies[]={-1.95,-1.95+9*mx_bstep,-0.17,0.41,0.675};
    for (int rev=0;rev<2;rev++)
    for (size_t i=0;i<sizeof gates/sizeof *gates;i++)
    for (size_t j=0;j<sizeof drains/sizeof *drains;j++)
    for (size_t k=0;k<sizeof bodies/sizeof *bodies;k++) {
        MxBias bias={gates[i],drains[j],bodies[k],rev};
        MxSample jac,value,scalar;
        assert(mx_channel(dev,&c,hot,bias,true,&jac));
        assert(mx_channel(dev,&c,hot,bias,false,&value));
        const MxSlot *slot=dev->mx_slot;
        const double p=(bias.vb+1.95)/mx_bstep;
        const int b=p>=MX_BS-1 ? MX_BS-2 : (int)p;
        const int plane=b+(rev && slot->asymmetric ? MX_BS : 0);
        const MxPlane *lo=slot->plane[plane], *hi=slot->plane[plane+1];
        const double t=fmin(1.,p-b);
        const MxBasis g=mx_basis((bias.vg+1.98)/mx_gstep,MX_GS,mx_gstep,true);
        const MxBasis d=mx_basis(bias.vd/mx_dstep,MX_DS,mx_dstep,true);
        mx_channel_scalar(lo,hi,t,g,d,true,&scalar);
#ifdef BSIM4_AX_SIMD
        // On wide hosts check the narrow implementation as well.
        if (ax_kernel()) for (int partials=0;partials<=1;partials++) {
            MxSample packed;
            ax_interpolate_avx2(lo,hi,t,&g,&d,partials,&packed);
            assert(!memcmp(&packed,&scalar,partials ? sizeof scalar : sizeof scalar.value));
        }
#endif
        if (rev && !slot->asymmetric) {
            MxKnot *rows[]={&scalar.value,&scalar.dg,&scalar.dd,&scalar.db};
            for (int r=0;r<4;r++) {
                double tmp=rows[r]->y[3];
                rows[r]->y[3]=rows[r]->y[2];
                rows[r]->y[2]=tmp;
            }
        }
        assert(!memcmp(&jac,&scalar,sizeof jac));
        assert(!memcmp(&value.value,&scalar.value,sizeof value.value));
    }
    // One nonfinite component invalidates the entire immutable plane.
    // Later callers must see the exact fallback, never a partial stencil.
    MxSlot invalid={0};
    HotSky130 bad=*hot;
    bad.BSIM4vth0=NAN;
    assert(!mx_plane(&invalid,0,&c,&bad));
    assert(mx_acquire(&invalid.ready[0])==MX_READY);
    assert(!mx_plane(&invalid,0,&c,&bad));
}

// Force table loads even at repeated biases. Alternate residual and
// Jacobian callers, change gmin, and compare a cold, full TAT calculation.
static void check_junction_cache(Device *dev,Card *card) {
    Device cold=*dev;
    cold.shared=size_storage(dev);
    cold.hot.pub.no_tat=false;
    Instance *x=&dev->hot;
    memset(x->junction_next,0,sizeof x->junction_next);
    const uint32_t reset=EVAL_BYPASS_MX|EVAL_RESET_BYPASS|EVAL_REPORT_HITS;
    const double sb[]={-0.125,0.0625,-0.125,0.0625,-0.125,-0.125,-0.125};
    const double db[]={-0.125,0.5625,-0.125,0.5625,0.5625,-0.125,0.5625};
    for (int i=0;i<7;i++) {
        double v[]={0.5,0.9+i*0.01,0.,-0.125,0.5,0.,0.,0.,-0.125,sb[i],db[i]};
        for (int j=0;j<N;j++) v[j]*=x->pub.sign;
        uint32_t flags=reset|((i==0 || i==3 || i==6) ? EVAL_FAST_RESIDUAL : BIT_JAC);
        double gmin=i<2 ? 1e-12 : 1e-7;
        Probe warm,full;
        memset(cold.hot.junction_next,0,sizeof cold.hot.junction_next);
        assert(probe_batch(&cold,card,v,NULL,gmin,flags,&full,false)==RET_TABLE);
        int source=x->junction_next[0],drain=x->junction_next[1];
        assert(probe_batch(dev,card,v,NULL,gmin,flags,&warm,false)==RET_TABLE);
        // Four distinct pairs, only two distinct values per junction.
        assert((x->junction_next[0]==source)==(i>=2));
        assert((x->junction_next[1]==drain)==(i>=2));
        assert(!memcmp(&warm,&full,sizeof warm));
    }
    // The physical key must distinguish both signs of either zero.
    memset(x->junction_next,0,sizeof x->junction_next);
    Sky130Bias bias={0};
    JunctionLookup key=junction_lookup(x,&bias);
    assert(!key.s.hit && !key.d.hit);
    bias.vsbs=-0.;
    key=junction_lookup(x,&bias);
    assert(!key.s.hit && key.d.hit);
    key=junction_lookup(x,&bias);
    assert(key.s.hit && key.d.hit);
    bias.vdbs=-0.;
    key=junction_lookup(x,&bias);
    assert(key.s.hit && !key.d.hit);
    memset(x->junction_next,0,sizeof x->junction_next);
}

static void check_resident_stamp(Device *dev,Card *card) {
    const uint32_t flags=EVAL_BYPASS_MX|EVAL_REPORT_HITS|BIT_JAC;
    double v[]={0.5,0.9,0.,-0.125,0.5,0.,0.,0.,-0.125,-0.125,-0.125};
    for (int j=0;j<N;j++) v[j]*=dev->hot.pub.sign;
    Probe expected,stamp;
    assert(probe_batch(dev,card,v,NULL,1e-12,flags|EVAL_RESET_BYPASS,&expected,false)==RET_TABLE);
    assert(probe_batch(dev,card,v,NULL,1e-12,flags|EVAL_RESET_BYPASS|EVAL_OVERWRITE,
                       &stamp,false)==(RET_TABLE|RET_JAC_RESIDENT));
    assert(!memcmp(&stamp,&expected,sizeof stamp));
    OsdiSimParas paras={0};
    BatchLane lane={.inst=dev,.model=card,.solve=v,.next=stamp.next,.f=stamp.f,.q=stamp.q,
        .lr=stamp.lr,.lq=stamp.lq,.ret=RET_JAC_RESIDENT};
    // A write to even one host slot, including inactive ones, is visible.
    for (int i=0;i<NJ;i++) stamp.jr[i]=stamp.jq[i]=42.;
    for (int i=0;i<N;i++) stamp.f[i]=stamp.q[i]=stamp.lr[i]=stamp.lq[i]=42.;
    for (int i=0;i<NS;i++) stamp.next[i]=42.;
    const uint32_t request=flags|ANALYSIS_TRAN|EVAL_OVERWRITE|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL;
    ZAMS_OSDI_EVAL_BATCH_V1(&lane,1,&paras,0,request,1);
    assert(lane.ret==(RET_ANCHOR_HIT|RET_UNCHANGED_JAC|RET_JAC_RESIDENT));
    for (int i=0;i<NJ;i++) assert(stamp.jr[i]==42. && stamp.jq[i]==42.);
    for (int i=0;i<N;i++) assert(stamp.lr[i]==42. && stamp.lq[i]==42.);
    assert(!memcmp(stamp.f,expected.f,sizeof stamp.f));
    assert(!memcmp(stamp.q,expected.q,sizeof stamp.q));
    assert(!memcmp(stamp.next,expected.next,sizeof stamp.next));
    // A reset overrides even an explicit promise of residency.
    ZAMS_OSDI_EVAL_BATCH_V1(&lane,1,&paras,0,request|EVAL_RESET_BYPASS,1);
    assert(lane.ret==(RET_TABLE|RET_JAC_RESIDENT));
    assert(!memcmp(stamp.jr,expected.jr,sizeof stamp.jr));
    assert(!memcmp(stamp.jq,expected.jq,sizeof stamp.jq));
}

static void check_mx_history(Device *dev,Card *card) {
    const uint32_t flags=EVAL_BYPASS_MX|EVAL_REPORT_HITS;
    const double type=dev->hot.pub.sign;
    for (int rev=0;rev<2;rev++) {
        // The reverse point folds to vb=0.375, beyond the old upper face.
        double d=rev ? -0.5 : 0.5, g=rev ? 0.75 : 1.25, b=-0.125;
        double v[]={d,g,0.,b,d,0.,g,g,b,b,b};
        for (int j=0;j<N;j++) v[j]*=type;
        Probe anchor,step,sample,next;
        assert(probe_batch(dev,card,v,NULL,1e-12,flags|BIT_JAC|EVAL_RESET_BYPASS,&anchor,false)==RET_TABLE);
        assert(selected==GENERIC); // No exact load for an interior point.
        Reference saved=dev->ref;
        assert(!!((uint32_t)saved.caps&BIT_REVERSE)==rev);
        v[1]+=type*2e-6;
        assert(probe_batch(dev,card,v,anchor.next,1e-12,flags|BIT_JAC|ENABLE_LIM,&step,false)==
               (RET_TAYLOR|RET_ANCHOR_HIT|RET_UNCHANGED_JAC));
        assert(step.next[2]!=anchor.next[2]);
        v[1]+=type*2e-6;
        assert(probe_batch(dev,card,v,step.next,1e-12,flags|BIT_JAC|ENABLE_LIM,&next,false)==
               (RET_TAYLOR|RET_ANCHOR_HIT|RET_UNCHANGED_JAC));
        assert(!memcmp(anchor.jr,next.jr,sizeof next.jr));
        assert(!memcmp(anchor.jq,next.jq,sizeof next.jq));
        assert(probe_batch(dev,card,v,NULL,1e-12,flags|EVAL_FAST_RESIDUAL,&sample,false)==RET_TAYLOR);
        assert(!memcmp(next.f,sample.f,sizeof next.f));
        assert(!memcmp(next.q,sample.q,sizeof next.q));
        assert(!memcmp(&saved,&dev->ref,sizeof saved));
        // Even identical pins must run the limiter with changed history.
        v[1]=type*g;
        next.next[2]=6.;
        assert(probe_batch(dev,card,v,next.next,1e-12,flags|ENABLE_LIM,&sample,false)==EVAL_RET_FLAG_LIM);
        assert(!memcmp(&saved,&dev->ref,sizeof saved));
    }
}

// Restore the same positive-Vds history on both probes. Only the first
// probe can use the Newton tangent, so a stale charge prediction is visible.
static void check_mx_crossings(Device *dev,Card *card) {
    const uint32_t flags=EVAL_BYPASS_MX|EVAL_REPORT_HITS;
    const double type=dev->hot.pub.sign;
    for (int i=0;i<3;i++) {
        const double step=i==0 ? 1e-11 : 1e-7;
        const double plane=-1.95+9*mx_bstep;
        double d=i==2 ? 0.65 : step, b=i==2 ? plane-step : -0.12;
        double v[]={d,1.2,0.,b,d,0.,1.2,1.2,b,b,b};
        for (int j=0;j<N;j++) v[j]*=type;
        Probe anchor,warm,fresh;
        assert(probe_batch(dev,card,v,NULL,1e-12,flags|BIT_JAC|EVAL_RESET_BYPASS,&anchor,false)==RET_TABLE);
        if (i==2) v[8]=type*(plane+step);
        else v[0]=v[4]=-type*step;
        const uint32_t probe=flags|ENABLE_LIM|EVAL_FAST_RESIDUAL;
        assert(probe_batch(dev,card,v,anchor.next,1e-12,probe,&warm,false)==RET_TABLE);
        assert(probe_batch(dev,card,v,anchor.next,1e-12,probe|EVAL_RESET_BYPASS,&fresh,false)==RET_TABLE);
        assert(!memcmp(warm.q,fresh.q,sizeof warm.q));
    }
}

static void check_mx_faces(Device *dev,Card *card) {
    const uint32_t flags=EVAL_BYPASS_MX|EVAL_REPORT_HITS;
    const uint32_t reset=flags|EVAL_RESET_BYPASS;
    const double type=dev->hot.pub.sign, eps=1e-9;
    for (int rev=0;rev<2;rev++) {
        const int drain=rev ? dev->hot.pub.s : dev->hot.pub.d;
        const int pins[]={1,1,drain,8,8};
        const double faces[]={-1.98,1.98,1.98,-1.95,0.675};
        const double widths[]={mx_gstep,-mx_gstep,-mx_dstep,0.5*mx_bstep,-0.5*mx_bstep};
        for (int i=0;i<5;i++) {
            const int col=pins[i];
            double d=rev ? 0. : 0.75, s=rev ? 0.015625 : 0., g=1.25, b=-0.12;
            double v[]={d,g,s,b,d,s,g,g,b,b,b};
            for (int j=0;j<N;j++) v[j]*=type;
            v[col]=type*faces[i];
            if (col==drain) v[rev ? 2 : 0]=v[col];
            Probe exact,face,inner,outer;
            assert(!probe_batch(dev,card,v,NULL,1e-12,BIT_JAC,&exact,false));
            assert(probe_batch(dev,card,v,NULL,1e-12,reset|BIT_JAC,&face,false)==RET_TABLE);
            assert(!memcmp(exact.q,face.q,sizeof face.q));
            // Cross in both directions with a live tangent, including the
            // exact-to-table transition. Differentiate along the face normal.
            double delta=type*copysign(eps,widths[i]);
            v[col]=type*faces[i]+delta;
            assert(probe_batch(dev,card,v,NULL,1e-12,reset|BIT_JAC,&inner,false)==RET_TABLE);
            v[col]=type*faces[i]-delta;
            assert(!probe_batch(dev,card,v,NULL,1e-12,flags|BIT_JAC,&outer,false));
            v[col]=type*faces[i]+delta;
            assert(probe_batch(dev,card,v,NULL,1e-12,flags|BIT_JAC,&inner,false)==RET_TABLE);
            for (int k=0;k<dev->hot.count;k++) {
                Entry e=dev->hot.active[k];
                if (e.col!=col) continue;
                double jr=(inner.f[e.row]-outer.f[e.row])/(2.*delta);
                double jq=(inner.q[e.row]-outer.q[e.row])/(2.*delta);
                assert(fabs(face.jr[e.slot]-jr)<1e-9+2e-7*fabs(jr));
                assert(fabs(face.jq[e.slot]-jq)<3e-19);
            }
            // Mid-fade the weight derivative is maximal. Exercise all
            // physical columns, including the folded reference pin.
            v[col]=type*(faces[i]+0.5*widths[i]);
            assert(probe_batch(dev,card,v,NULL,1e-12,reset|BIT_JAC,&inner,false)==RET_TABLE);
            check_mx_slopes(dev,card,v,reset|EVAL_FAST_RESIDUAL,&inner,5e-6);
        }
    }
}

static void check_mx_domain(Device *dev,Card *card) {
    const uint32_t flags=BIT_JAC|EVAL_REPORT_HITS|EVAL_RESET_BYPASS;
    const double type=dev->hot.pub.sign;
    Probe exact,actual;
    // Keep the intrinsic and external D/S nodes equal for all layouts.
    double v[N]={0};
    for (int edge=0;edge<2;edge++) {
        v[1]=type*(edge ? 1.98 : -1.98);
        v[0]=v[4]=type*(edge ? 1.98 : 0.);
        v[8]=type*(edge ? 0.675 : -1.95);
        assert(probe_batch(dev,card,v,NULL,1e-12,flags|EVAL_BYPASS_MX,&actual,false)==RET_TABLE);
        for (int j=0;j<N;j++)
            assert(isfinite(actual.f[j]) && isfinite(actual.q[j]));
    }
    for (int i=0;i<5;i++) {
        v[1]=type*(i==0 ? -1.99 : i==1 ? 1.99 : 1.);
        v[0]=v[4]=type*(i==2 ? 1.99 : 0.75);
        v[8]=type*(i==3 ? -1.96 : i==4 ? 0.68 : -0.12);
        assert(!probe_batch(dev,card,v,NULL,1e-12,flags,&exact,false));
        assert(!probe_batch(dev,card,v,NULL,1e-12,flags|EVAL_BYPASS_MX,&actual,false));
        assert(!memcmp(&exact,&actual,sizeof exact));
        assert(dev->ref.valid && !((uint32_t)dev->ref.caps&BIT_TABLE));
        const uint32_t reuse=EVAL_BYPASS_MX|EVAL_REPORT_HITS;
        assert(probe_batch(dev,card,v,NULL,1e-12,reuse|BIT_JAC,&actual,false)==
               (RET_ANCHOR_HIT|RET_UNCHANGED_JAC));
        assert(selected==GENERIC && !memcmp(&exact,&actual,sizeof exact));
        if (i==0) {
            // Exercise both sides of the configured radius outside the table.
            double radius=card->bypass.mx_radius;
            v[1]=type*(-1.99+radius-1e-7);
            assert(probe_batch(dev,card,v,NULL,1e-12,reuse,&actual,false)==RET_TAYLOR);
            v[1]=type*(-1.99+radius+1e-7);
            assert(!probe_batch(dev,card,v,NULL,1e-12,reuse,&actual,false));
            assert(selected==SKY130_RHS);
        }
    }
    v[8]=type*-0.12;
    double previous[NS]={0};
    previous[2]=6.;
    uint32_t limited=flags|ENABLE_LIM|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
    assert(probe_batch(dev,card,v,previous,1e-12,limited,&exact,false)==EVAL_RET_FLAG_LIM);
    assert(probe_batch(dev,card,v,previous,1e-12,limited|EVAL_BYPASS_MX,&actual,false)==EVAL_RET_FLAG_LIM);
    assert(!memcmp(&exact,&actual,sizeof exact));
    v[1]=NAN;
    assert(!probe_batch(dev,card,v,NULL,1e-12,flags|EVAL_BYPASS_MX,&actual,false));
    assert(selected==GENERIC);
}

static void check_cutoff(Device *dev,Card *card) {
    Device oracle=*dev;
    oracle.shared=size_storage(dev);
    const double type=dev->hot.pub.sign;
    Probe full,actual;
    for (int i=0;i<2;i++) {
        double d=i ? 0. : 1., s=1.-d;
        double v[]={d,-2.,s,-0.125,d,s,-2.,-2.,-0.125,-0.125,-0.125};
        for (int j=0;j<N;j++) v[j]*=type;
        assert(!probe_batch(&oracle,card,v,NULL,1e-12,BIT_JAC,&full,true));
        const BSIM4instance *h=&oracle.hot.device;
        assert(fabs(h->BSIM4cd*h->BSIM4m*h->BSIM4mult_i)<1e-15);
        for (int mx=0;mx<2;mx++) {
            int before=sky130_cutoff_calls;
            uint32_t flags=EVAL_FAST_RESIDUAL|EVAL_REPORT_HITS|(mx ? EVAL_BYPASS_MX : EVAL_BYPASS_AX);
            assert(probe_batch(dev,card,v,NULL,1e-12,flags,&actual,false)==RET_CUTOFF);
            assert(sky130_cutoff_calls==before+1 && dev->ref.valid);
            assert(((uint32_t)dev->ref.caps&BIT_JAC)==BIT_JAC);
            assert(!memcmp(full.q,actual.q,sizeof full.q));
            assert(!memcmp(full.next,actual.next,sizeof full.next));
            for (int j=0;j<N;j++) assert(fabs(full.f[j]-actual.f[j])<1e-15);
        }
    }
}

// Exercise the SAR workload shape with distinct, non-interned sizes.
// Repeat the two cards and W/L/nf combinations at nine temperatures to
// cross two chunk boundaries. Junction and multiplier changes still share.
static void check_mx_slots(void) {
    OsdiInitInfo init;
    OsdiSimParas paras={0};
    enum { KEYS=16*9 };
    MxSlot *slots[KEYS]={0};
    Card card[2]={0};
    for (int i=0;i<2;i++) {
        card[i].given[P_rbodymod]=card[i].given[P_type]=card[i].given[P_rsh]=true;
        card[i].value[P_rbodymod].iValue=1;
        card[i].value[P_type].iValue=i ? -1 : 1;
        card[i].value[P_rsh].rValue=12.5;
        setup_model(NULL,&card[i],&paras,&init);
        assert(!init.flags);
    }
    for (int i=0;i<1415;i++) {
        Device *dev=calloc(1,OSDI_DESCRIPTORS[0].instance_size);
        assert(dev);
        const int ids[]={P_w,P_l,P_nf,P_m,P_ad,P_as,P_pd,P_ps,P_nrd,P_nrs};
        const double k=i+1.;
        const double values[]={i&1 ? 2e-6 : 4e-6,i&2 ? 0.15e-6 : 0.5e-6,i&4 ? 2. : 1.,
                               k,k*1e-15,k*2e-15,5e-6+k*1e-8,5e-6+k*2e-8,k*0.01,k*0.02};
        for (size_t j=0;j<sizeof ids/sizeof *ids;j++) {
            dev->given[ids[j]]=true;
            dev->value[ids[j]].rValue=values[j];
        }
        setup(NULL,dev,&card[(i>>3)&1],300.15+(i%KEYS)/16,4,&paras,&init);
        assert(!init.flags && dev->hot.is_sky130);
        MxSlot *slot=mx_slot(dev,sky_constants(dev),size_storage(dev));
        assert(slot);
        if (i<KEYS) {
            for (int j=0;j<i;j++) assert(slots[j]!=slot);
            slots[i]=slot;
        } else assert(slots[i%KEYS]==slot);
        free(dev);
    }
}

static void check_identity_boundaries(void) {
    bool limited=false;
    int check=1;
    for (int sign=-1;sign<=1;sign+=2) {
        double edge=sign*0.01, outside=nextafter(edge,sign*INFINITY);
        assert(identity_fetlim(edge,0.,0.) && !identity_fetlim(outside,0.,0.));
        assert(identity_limvds(edge,0.) && !identity_limvds(outside,0.));
        assert(identity_pnjlim(edge,0.,0.005,true,&check) && !check);
        assert(!identity_pnjlim(outside,0.,0.005,true,&check));
        check_ulp(edge,fetlim(false,&limited,edge,0.,0.));
        check_ulp(edge,limvds(false,&limited,edge,0.));
        check_ulp(edge,pnjlim(false,&limited,edge,0.,0.005,0.));
        assert(!limited);
    }
    assert(identity_limvds(-0.5,-0.5));
    assert(!identity_limvds(nextafter(-0.5,-INFINITY),-0.5));
    assert(!identity_pnjlim(0.,0.,nextafter(0.005,0.),true,&check));
    assert(!identity_pnjlim(0.,0.,INFINITY,true,&check));
    assert(!identity_pnjlim(0.,0.,0.005,false,&check));
    assert(!identity_fetlim(0.,NAN,0.));
}

// Install host callbacks for a known identity step. Count the calls that
// would otherwise cross the OSDI boundary on a moved Jacobian hit.
static int callbacks;
static double count_drain(bool init,bool *check,double v,double old) {
    assert(!init && !*check && identity_limvds(v,old));
    callbacks++;
    return v;
}
static double count_gate(bool init,bool *check,double v,double old,double threshold) {
    assert(!init && !*check && identity_fetlim(v,old,threshold));
    callbacks++;
    return v;
}
static double count_junction(bool init,bool *check,double v,double old,double vt,double crit) {
    int local;
    assert(!init && !*check && identity_pnjlim(v,old,vt,isfinite(crit),&local));
    callbacks++;
    return v;
}

static void check_sky130_fast(Device *dev,Card *card) {
    Instance *x=&dev->hot;
    const Publication *p=&x->pub;
    const uint32_t ax=EVAL_BYPASS_AX|BIT_JAC|EVAL_REPORT_HITS;
    const uint32_t lim=ENABLE_LIM|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
    const int counts[]={33,39,39,45};
    assert(x->count==counts[p->layout]);
    for (int rev=0;rev<2;rev++) {
        const double d=rev ? -0.41 : 0.41;
        double v[]={d,0.73,0.,-0.1,d,0.,0.73,0.73,-0.09,-0.11,-0.12};
        for (int j=0;j<N;j++) v[j]*=p->sign;
        Probe anchor,actual,slow;
        assert(!probe_batch(dev,card,v,NULL,1e-12,BIT_JAC,&slow,false));
        assert(!probe_batch(dev,card,v,slow.next,1e-12,ax|lim|EVAL_RESET_BYPASS,&anchor,false));
        // Real compact slopes, nonuniform displacements and signed zero rows.
        Reference ref=dev->ref;
        for (int i=0;i<64;i++) {
            double dv[N], f[N], q[N], expected_f[N], expected_q[N];
            for (int j=0;j<N;j++) {
                dv[j]=p->sign*((17*i+11*j)%23-11)*1.1e-8;
                if (i==63) {
                    dv[j]=j%2 ? -0. : 0.;
                    ref.f[j]=ref.q[j]=-0.;
                }
            }
            dv[p->s]=0.;
            generic_taylor(x,&ref,dv,expected_f,expected_q);
            sky130_taylor(p->layout,&ref,dv,f,q);
            assert(!memcmp(f,expected_f,sizeof f) && !memcmp(q,expected_q,sizeof q));
            // Compare the unlimited Newton current to the descriptor walk.
            for (int j=0;j<N;j++) expected_f[j]=-ref.f[j];
            for (int j=0;j<x->count;j++) {
                Entry e=x->active[j];
                expected_f[e.row]+=ref.jr[j]*(dv[e.col]-dv[e.row]);
            }
            sky130_current(p->layout,ref.jr,dv,ref.f,f);
            assert(!memcmp(f,expected_f,sizeof f));
        }

        CKTcircuit c={.instance=&x->device,.CKTrhsOld=v,.limit=true,.CKTstates={anchor.next}};
        Sky130Bias fast,original;
        for (int i=-8;i<=8;i++) {
            v[p->g]=p->sign*(0.73+i*0.00037);
            v[p->d]=p->sign*(d-i*0.00019);
            v[p->sb]=p->sign*(-0.11+i*0.00047);
            assert(sky130_identity(v,anchor.next,x->device.BSIM4von,sky_constants(dev),p,&fast));
            assert(sky130_bias(&c,sky_constants(dev),p,&original) && !c.limited);
            assert(!memcmp(&fast,&original,offsetof(Sky130Bias,check)));
            assert(fast.check==original.check && fast.hot==original.hot && fast.pub==original.pub);
        }
        // Each actual restored argument can veto the proof, including the
        // reverse Vgd, Vbd, Vdbd and reconstructed source junction drop.
        v[p->g]=p->sign*(0.73+1e-7);
        v[p->d]=p->sign*d;
        v[p->sb]=p->sign*-0.11;
        const int history[]={2,3,rev ? 0 : 1,rev ? 5 : 4,6};
        for (int i=0;i<5;i++) {
            double *old=anchor.next+history[i], saved=*old;
            *old+=0.02;
            assert(!sky130_identity(v,anchor.next,x->device.BSIM4von,sky_constants(dev),p,&fast) && !c.limited);
            *old=saved;
        }
        OSDI_LIM_TABLE[0].func_ptr=(void *)count_gate;
        OSDI_LIM_TABLE[1].func_ptr=(void *)count_drain;
        OSDI_LIM_TABLE[2].func_ptr=(void *)count_junction;
        callbacks=0;
        assert(probe_batch(dev,card,v,anchor.next,1e-12,ax|lim,&actual,false)==
               (RET_ANCHOR_HIT|RET_UNCHANGED_JAC|RET_TAYLOR));
        assert(callbacks==0);
        assert(!probe_batch(dev,card,v,anchor.next,1e-12,BIT_JAC|lim,&slow,false));
        assert(callbacks==5);
        for (int i=0;i<3;i++) OSDI_LIM_TABLE[i].func_ptr=NULL;
        assert(!memcmp(actual.next,slow.next,(NS-1)*sizeof(double)));
        check_ulp(anchor.next[NS-1],actual.next[NS-1]);
        anchor.next[2]+=1e-7;
        uint32_t expected=card->bypass.ax_history_free ? RET_TAYLOR : 0;
        assert(probe_batch(dev,card,v,anchor.next,1e-12,EVAL_BYPASS_AX|EVAL_REPORT_HITS|lim,
                           &actual,false)==expected);
        // Fail on the last callback. The fallback must publish all limited
        // voltages, additive targets and corrections exactly once.
        v[p->sb]=p->sign*-5.;
        assert(!sky130_identity(v,anchor.next,x->device.BSIM4von,sky_constants(dev),p,&fast) && !c.limited);
        assert(probe_batch(dev,card,v,anchor.next,1e-12,ax|lim,&actual,false)==EVAL_RET_FLAG_LIM);
        assert(probe_batch(dev,card,v,anchor.next,1e-12,BIT_JAC|lim,&slow,false)==EVAL_RET_FLAG_LIM);
        assert(!memcmp(&actual,&slow,sizeof slow));
    }
}

// Exercise every combination of collapsed and separate access nodes.
// Compare each generated row order against the independent generic stamps.
static void check_sky130_layouts(int type,bool alternate) {
    Card card={0};
    OsdiInitInfo init;
    double prev[NS]={0};
    OsdiSimInfo sim={.prev_state=prev};
    card.given[P_type]=card.given[P_rbodymod]=card.given[P_rsh]=true;
    card.value[P_type].iValue=type;
    card.value[P_rbodymod].iValue=1;
    card.value[P_rsh].rValue=12.5;
    setup_model(NULL,&card,&sim.paras,&init);
    assert(!init.flags);
    if (alternate) {
        OSDI_ZAMS_SET_BYPASS_V1(&card,50.,0,2e-4,2e-12);
        assert(card.bypass.mx_radius==5e-5 && !card.bypass.ax_history_free);
    }
    for (int layout=0;layout<4;layout++) {
        Device *dev=calloc(1,OSDI_DESCRIPTORS[0].instance_size);
        assert(dev);
        dev->given[P_nrd]=dev->given[P_nrs]=true;
        dev->value[P_nrd].rValue=layout&1 ? 0.75 : 0.;
        dev->value[P_nrs].rValue=layout&2 ? 1.25 : 0.;
        setup(NULL,dev,&card,300.15,4,&sim.paras,&init);
        assert(!init.flags && dev->hot.is_sky130 && dev->hot.pub.layout==layout);
        assert(dev->hot.pub.no_tat);
        for (int j=0;j<N;j++) dev->hot.map[j]=j;
        for (int j=0;j<NS;j++) dev->hot.state[j]=j;
        check_sky130_fast(dev,&card);
        check_bypass(dev,&card,alternate);
        check_cutoff(dev,&card);
        check_mx_table(dev,&card);
        check_junction_cache(dev,&card);
        check_resident_stamp(dev,&card);
        check_mx_history(dev,&card);
        check_mx_crossings(dev,&card);
        check_mx_faces(dev,&card);
        check_mx_domain(dev,&card);
        for (int i=-8;i<=8;i++) {
            double d=i*0.125, g=i*0.17+0.55;
            double v[]={d,g,0.,-0.11,d-0.002,0.003,g,g,-0.09,-0.1,-0.12};
            for (int j=0;j<N;j++) v[j]*=type;
            sim.prev_solve=v;
            sim.flags=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL;
            check_dispatch(dev,&card,sim,true);
            // Same bias with real solver flags and restored limiter history.
            // A request for LQ alone must not force derivatives on a quiet lane.
            assert(!eval(NULL,dev,&card,&(OsdiSimInfo){.flags=sim.flags,.prev_solve=v,
                                                       .next_state=prev}));
            OsdiSimInfo restored=sim;
            restored.flags|=ENABLE_LIM|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
            check_dispatch(dev,&card,restored,false);
            sim.flags|=ENABLE_LIM|INIT_LIM|CALC_RESIST_LIM_RHS;
            check_dispatch(dev,&card,sim,true);
            sim.flags|=CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN|CALC_REACT_LIM_RHS;
            check_dispatch(dev,&card,sim,false);
        }
        free(dev);
    }
}

// At grid points the table must reproduce the Berkeley branch values.
// Between points differentiate the stamped residual on physical pins.
static void check_mx_leakage(int type,bool asymmetric) {
    Card card={0};
    OsdiInitInfo init;
    OsdiSimParas paras={0};
    card.given[P_type]=card.given[P_rbodymod]=true;
    card.value[P_type].iValue=type;
    card.value[P_rbodymod].iValue=1;
    const int ids[]={P_alpha0,P_alpha1,P_beta0,P_agidl,P_agisl,P_bgidl,P_egidl};
    const double values[]={3e-8,0.85,13.86,1e-12,asymmetric ? 3e-12 : 1e-12,2e7,-0.4};
    for (size_t j=0;j<sizeof ids/sizeof *ids;j++) {
        card.given[ids[j]]=true;
        card.value[ids[j]].rValue=values[j];
    }
    setup_model(NULL,&card,&paras,&init);
    assert(!init.flags);
    Device *dev=calloc(1,OSDI_DESCRIPTORS[0].instance_size);
    assert(dev);
    setup(NULL,dev,&card,300.15,4,&paras,&init);
    assert(!init.flags && dev->hot.is_sky130 && !sky_constants(dev)->no_gidl);
    for (int j=0;j<N;j++) dev->hot.map[j]=j;
    for (int j=0;j<NS;j++) dev->hot.state[j]=j;
    Device oracle=*dev;
    oracle.shared=size_storage(dev);
    const uint32_t flags=EVAL_BYPASS_MX|EVAL_REPORT_HITS|EVAL_RESET_BYPASS;
    for (int rev=0;rev<2;rev++) for (int on=0;on<2;on++) {
        double vd=46*mx_dstep, d=rev ? 0. : vd, s=rev ? vd : 0.;
        double g=-1.98+(on ? 84 : 50)*mx_gstep, b=-1.95+9*mx_bstep;
        double v[]={d,g,s,b,d,s,g,g,b,b,b};
        for (int j=0;j<N;j++) v[j]*=type;
        Probe full,jac,res;
        assert(!probe_batch(&oracle,&card,v,NULL,1e-12,BIT_JAC,&full,true));
        assert(probe_batch(dev,&card,v,NULL,1e-12,flags|BIT_JAC,&jac,false)==RET_TABLE);
        const BSIM4instance *h=&dev->hot.device, *ref=&oracle.hot.device;
        if (on) assert(ref->BSIM4csub>0.);
        else assert(ref->BSIM4Igidl>0. && ref->BSIM4Igisl>0.);
        check_current(ref->BSIM4csub,h->BSIM4csub,1e-10);
        check_current(ref->BSIM4Igidl,h->BSIM4Igidl,1e-10);
        check_current(ref->BSIM4Igisl,h->BSIM4Igisl,1e-10);
        check_current(full.next[NS-1],jac.next[NS-1],1e-13);
        v[1]+=type*0.01;
        v[rev ? 2 : 0]-=type*0.01;
        v[8]+=type*0.06;
        assert(probe_batch(dev,&card,v,NULL,1e-12,flags|BIT_JAC,&jac,false)==RET_TABLE);
        assert(probe_batch(dev,&card,v,NULL,1e-12,flags|EVAL_FAST_RESIDUAL,&res,false)==RET_TABLE);
        for (int j=0;j<N;j++) assert(fabs(res.f[j]-jac.f[j])<1e-17);
        check_mx_slopes(dev,&card,v,flags|EVAL_FAST_RESIDUAL,&jac,1e-6);
        // Three simultaneous fades exercise the product rule with
        // physical GIDL/GISL currents in both channel directions.
        v[1]=type*(on ? 1.96 : -1.96);
        v[rev ? 2 : 0]=type*1.96;
        v[3]=v[8]=v[9]=v[10]=type*0.635;
        assert(probe_batch(dev,&card,v,NULL,1e-12,flags|BIT_JAC,&jac,false)==RET_TABLE);
        check_mx_slopes(dev,&card,v,flags|EVAL_FAST_RESIDUAL,&jac,2.5e-6);
    }
    check_mx_components(dev);
    free(dev);
}

static void check_sky130_model(int type,bool alternate,bool no_gidl) {
    Card card={0};
    OsdiInitInfo init;
    double prev[NS]={0};
    OsdiSimInfo sim={.flags=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL,
                     .prev_state=prev};
    card.given[P_type]=card.given[P_rbodymod]=true;
    card.value[P_type].iValue=type;
    card.value[P_rbodymod].iValue=1;
    const int ids[]={P_jtss,P_agidl,P_agisl,P_bgidl,P_cgidl,P_alpha0,P_beta0};
    const double values[]={1.5,2e-8,3e-8,2e8,0.5,1e-8,0.3};
    for (size_t j=0;j<sizeof ids/sizeof *ids;j++) {
        card.given[ids[j]]=true;
        card.value[ids[j]].rValue=values[j];
    }
    if (no_gidl)
        card.value[P_agidl].rValue=card.value[P_agisl].rValue=0.0;
    if (alternate) {
        // Exercise both sides of the cached velocity and DITS guards,
        // alternate GIDL and CV models, and both poly-depletion calls.
        card.given[P_gidlmod]=card.given[P_cvchargemod]=true;
        card.value[P_gidlmod].iValue=card.value[P_cvchargemod].iValue=1;
        const int extra[]={P_ngate,P_lambda,P_vtl,P_pdits,P_pditsd,P_pditsl,
                           P_ados,P_bdos,P_lpe0,P_lpeb};
        const double inputs[]={2e20,2e-10,1.2e5,0.12,0.6,1e5,0.93,1.05,1e-7,3e-8};
        for (size_t j=0;j<sizeof extra/sizeof *extra;j++) {
            card.given[extra[j]]=true;
            card.value[extra[j]].rValue=inputs[j];
        }
    }
    setup_model(NULL,&card,&sim.paras,&init);
    assert(!init.flags);
    Device *dev=calloc(1,OSDI_DESCRIPTORS[0].instance_size);
    assert(dev);
    dev->given[P_ad]=dev->given[P_as]=dev->given[P_mult_i]=true;
    dev->value[P_ad].rValue=dev->value[P_as].rValue=6e-13;
    dev->value[P_mult_i].rValue=0.73;
    setup(NULL,dev,&card,300.15,4,&sim.paras,&init);
    assert(!init.flags && dev->hot.is_sky130 && !dev->hot.pub.no_tat);
    const HotSky130 *hot=checked_sky130_cache(dev);
    assert(hot->overshoot==alternate && hot->velocity_limit==alternate);
    assert(hot->no_gidl==no_gidl);
    assert(hot->BSIM4type==type && hot->BSIM4cvchargeMod==alternate);
    assert(hot->BSIM4ados==card.model.BSIM4ados && hot->BSIM4bdos==card.model.BSIM4bdos);
    for (int j=0;j<N;j++) dev->hot.map[j]=j;
    for (int j=0;j<NS;j++) dev->hot.state[j]=j;
    check_junction_cache(dev,&card);
    const double partitions[]={-1.,0.,0.5,1.};
    for (int j=0;j<4;j++) {
        card.model.BSIM4xpart=partitions[j];
        // The host keeps configured cards immutable. Refresh the cache
        // when changing the card in place for this partition sweep.
        setup_sky130(sky_constants(dev),&dev->hot.device,size_storage(dev),&card.model);
#ifdef BSIM4_AX_SIMD
        dev->param_id=ax_setup(sky_constants(dev),size_storage(dev),dev->hot.temp);
#endif
        assert(hot->BSIM4xpart==partitions[j]);
        check_ax_channel(dev);
        check_sky130_x4(dev,&card,sim);
        for (int i=0;i<4;i++) {
            double d=i&1 ? 0. : 1.8, s=1.8-d, g=i&2 ? 1.4 : -0.5;
            double v[]={d,g,s,-0.1,d,s,g,g,-0.1,-0.1,-0.1};
            for (int k=0;k<N;k++) v[k]*=type;
            sim.prev_solve=v;
            check_dispatch(dev,&card,sim,true);
            OsdiSimInfo full=sim;
            full.flags|=CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN;
            check_dispatch(dev,&card,full,false);
        }
    }
    free(dev);
}

static void check_sky130_leakage(int type) {
    check_mx_leakage(type,false);
    check_mx_leakage(type,true);
    check_sky130_model(type,false,false);
    check_sky130_model(type,true,false);
    check_sky130_model(type,true,true);
}

static void check_sky130_guard(BSIM4instance *h,BSIM4model *m) {
    int *selectors[]={&h->BSIM4rgateMod,&h->BSIM4rbodyMod,&m->BSIM4igcMod,&m->BSIM4igbMod,
        &m->BSIM4rdsMod,&m->BSIM4capMod,&m->BSIM4mobMod,&m->BSIM4dioMod,&m->BSIM4perMod,
        &h->BSIM4trnqsMod,&h->BSIM4acnqsMod};
    for (size_t j=0;j<sizeof selectors/sizeof *selectors;j++) {
        *selectors[j]^=1;
        assert(!sky130(h,m));
        *selectors[j]^=1;
    }
}

static void check_card(int type,int gate,int body,int cap,int rds,int igc,int igb) {
    Card card={0};
    Device *dev=calloc(1,OSDI_DESCRIPTORS[0].instance_size);
    assert(dev);
    Instance *x=&dev->hot;
    OsdiInitInfo init;
    double prev[NS]={0}, next[NS];
    OsdiSimInfo sim={.prev_state=prev,.next_state=next};
    const int ids[]={P_type,P_rgatemod,P_rbodymod,P_capmod,P_rdsmod,P_igcmod,P_igbmod};
    const int values[]={type,gate,body,cap,rds,igc,igb};
    for (int i=0;i<7;i++) {
        card.given[ids[i]]=true;
        card.value[ids[i]].iValue=values[i];
    }
    card.given[P_cgdo]=card.given[P_cgso]=card.given[P_cgbo]=true;
    card.value[P_cgdo].rValue=1.8e-10;
    card.value[P_cgso].rValue=2.1e-10;
    card.value[P_cgbo].rValue=3.5e-11;
    setup_model(NULL,&card,&sim.paras,&init);
    assert(!init.flags);
    const int params[]={P_w,P_l,P_nf,P_m,P_mult_q,P_ad,P_as,P_pd,P_ps};
    const double inputs[]={2e-6,0.5e-6,2,1.25,0.83,7e-13,6e-13,4e-6,3e-6};
    for (int i=0;i<9;i++) {
        dev->given[params[i]]=true;
        dev->value[params[i]].rValue=inputs[i];
    }
    setup(NULL,dev,&card,327.15,4,&sim.paras,&init);
    assert(!init.flags);
    assert(planar(&x->device,&card.model)==(!gate && !body && !igc && !igb));
    const bool tt=!gate && body==1 && cap==2 && !rds && !igc && !igb;
    assert(sky130(&x->device,&card.model)==tt);
    assert(x->is_sky130==tt && x->is_planar==planar(&x->device,&card.model));
    if (tt) {
        const HotSky130 *hot=checked_sky130_cache(dev);
        assert(!memcmp(&hot->BSIM4u0temp,&x->device.BSIM4u0temp,sizeof(double)));
        assert(!memcmp(&hot->BSIM4vth0,&x->device.BSIM4vth0,sizeof(double)));
        check_sky130_guard(&x->device,&card.model);
    }
    for (int j=0;j<N;j++) x->map[j]=j;
    for (int j=0;j<NS;j++) x->state[j]=j;
    if (!gate && !body && cap==2 && !igc && !igb) check_bypass(dev,&card,false);
    const uint32_t analyses[]={ANALYSIS_DC,ANALYSIS_AC,ANALYSIS_TRAN,ANALYSIS_TRAN|ENABLE_LIM|INIT_LIM};
    const double biases[][4]={{-0.,0.,0.,-0.},{0.82,1.2,0.,-0.11},{-0.35,0.73,0.12,-0.4},
                               {0.02,-0.2,0.,0.04},{1.5,4.5,-0.1,0.2}};
    for (int a=0;a<4;a++) for (int i=0;i<5;i++) {
        const double *p=biases[i];
        double v[]={p[0],p[1],p[2],p[3],p[0],p[2],p[1],p[1],p[3],p[3],p[3]};
        if (i>0) {
            v[4]-=0.002;
            v[5]+=0.003;
            v[6]-=0.001;
            v[7]+=0.005;
            v[8]+=0.004;
            v[9]-=0.003;
            v[10]+=0.007;
        }
        for (int j=0;j<N;j++) v[j]*=type;
        sim.prev_solve=v;
        sim.abstime=a>=2 ? i*1e-9 : 0;
        sim.flags=analyses[a];
        check_rhs(dev,&card,sim);
        sim.flags|=CALC_REACT_JACOBIAN|CALC_REACT_LIM_RHS;
        if ((!gate && !body) || tt) {
            OsdiSimInfo test=sim;
            test.flags|=CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|CALC_RESIST_JACOBIAN|
                CALC_RESIST_LIM_RHS;
            check_planar(dev,&card,test);
            test.flags|=CALC_OP|CALC_NOISE;
            check_planar(dev,&card,test);
            test.flags=(test.flags|ENABLE_LIM)&~(CALC_OP|CALC_NOISE|INIT_LIM|
                CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN);
            check_planar(dev,&card,test);
        }
        check_point(dev,&card,&sim);
    }
    if (planar(&x->device,&card.model) || tt) {
        double v[N]={-0.,NAN,-0.,0.,-0.,-0.,NAN,NAN};
        sim.prev_solve=v;
        sim.flags=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|
            CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN;
        check_planar(dev,&card,sim);
        if (tt) {
            // A nonfinite private DB voltage or restored threshold must
            // bypass both SKY130 loaders, even with finite terminal pins.
            v[1]=v[6]=v[7]=0.8;
            v[10]=NAN;
            check_dispatch(dev,&card,sim,false);
            sim.flags&=~(CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN);
            check_dispatch(dev,&card,sim,false);
            v[10]=0.;
            sim.flags|=ENABLE_LIM;
            prev[NS-1]=NAN;
            check_dispatch(dev,&card,sim,false);
            prev[NS-1]=0.;
        }
    }
    check_load_flags(dev,&card,sim);
    check_batch(dev,&card,sim);
    if (tt) {
        const double partitions[]={-1.,0.,0.5,1.};
        for (int j=0;j<4;j++) {
            card.model.BSIM4xpart=partitions[j];
            setup_sky130(sky_constants(dev),&dev->hot.device,size_storage(dev),&card.model);
#ifdef BSIM4_AX_SIMD
            dev->param_id=ax_setup(sky_constants(dev),size_storage(dev),dev->hot.temp);
#endif
            check_sky130_x4(dev,&card,sim);
        }
    }
    free(dev);
}

int main(int argc,char **argv) {
    if (argc==2 && !strcmp(argv[1],"--ab")) {
        check_sky130_layouts(1,true);
        check_sky130_layouts(-1,true);
        return 0;
    }
    check_ax_batch(1);
    check_ax_batch(0);
    check_ax_batch(-1);
    if (argc==2 && !strcmp(argv[1],"--ax")) return 0;
    check_identity_boundaries();
    check_math4();
    check_mx_slots();
    check_sky130_layouts(1,false);
    check_sky130_layouts(-1,false);
    check_sky130_leakage(1);
    check_sky130_leakage(-1);
    for (int type=-1;type<=1;type+=2)
        for (int gate=0;gate<=3;gate++)
            for (int body=0;body<=2;body++)
                for (int cap=0;cap<=2;cap++)
                    for (int rds=0;rds<=1;rds++)
                        check_card(type,gate,body,cap,rds,0,0);
    check_card(1,0,0,2,0,1,0);
    check_card(-1,0,0,2,0,0,1);
    return 0;
}
