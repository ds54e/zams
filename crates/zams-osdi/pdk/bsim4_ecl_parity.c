// SPDX-License-Identifier: Apache-2.0 OR MIT
// Test TU only. Run the pinned DC, TRAN and AC loaders on a dense matrix,
// independent of the compact bindings. Compare every bit, including zero signs.
#include <assert.h>
#include <stdlib.h>
#define BSIM4_ECL_PARITY
#include "bsim4_ecl_shim.h"

// Observe the actual wrapper calls. Comparing two generic loads would also
// pass memcmp if a Jacobian request accidentally disabled specialization.
static enum { GENERIC, RHS, PLANAR, SKY130, SKY130_RHS, SKY130_RES } selected;
#define BSIM4load_rhs(...) (selected=RHS, BSIM4load_rhs(__VA_ARGS__))
#define BSIM4load_planar(...) (selected=PLANAR, BSIM4load_planar(__VA_ARGS__))
#define BSIM4load_rhs_planar(...) (selected=PLANAR, BSIM4load_rhs_planar(__VA_ARGS__))
#define BSIM4load_sky130(...) (selected=SKY130, BSIM4load_sky130(__VA_ARGS__))
#define BSIM4load_sky130_rhs(...) (selected=SKY130_RHS, BSIM4load_sky130_rhs(__VA_ARGS__))
static int residual_calls;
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
    // Check its value on both sides of each guard and throughout the libm arm.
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
    f[p->b]=-scale*(drain+source);
    f[p->db]=scale*h->BSIM4cbd;
    f[p->sb]=scale*h->BSIM4cbs;
    // Stamp each resistor once, in the native column order at each pin.
    const struct { int a,b; double g; } branches[]={
        {0,p->d,h->BSIM4drainConductance},{2,p->s,h->BSIM4sourceConductance},
        {3,p->b,h->BSIM4grbpb},{3,p->sb,h->BSIM4grbsb},{3,p->db,h->BSIM4grbdb},
        {p->b,p->sb,h->BSIM4grbps},{p->b,p->db,h->BSIM4grbpd}};
    for (size_t j=0;j<sizeof branches/sizeof *branches;j++) {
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
    const bool fast=finite && dev->hot.is_sky130 && !jac &&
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
    assert(sizeof(HotSky130)==9*64);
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
    enum History { ZERO, SETTLED, GATE_STEP, JUNCTION_STEP, NONFINITE };
    const struct { uint32_t flags; enum History history; } requests[]={
        {0,ZERO},{both,ZERO},{CALC_RESIST_JACOBIAN,ZERO},{CALC_REACT_JACOBIAN,ZERO},
        {both|CALC_OP|CALC_NOISE,ZERO},{ENABLE_LIM|both,ZERO},{INIT_LIM|ENABLE_LIM|both,ZERO},
        {ENABLE_LIM,SETTLED},{newton,SETTLED},{newton|CALC_OP|CALC_NOISE,SETTLED},
        {newton,GATE_STEP},{newton,JUNCTION_STEP},{newton,NONFINITE},
        {EVAL_FAST_RESIDUAL,ZERO},{probe,SETTLED},{probe,GATE_STEP},{probe,JUNCTION_STEP},
        {probe,NONFINITE},{probe|INIT_LIM,ZERO},{probe|both,SETTLED}};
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
                    // Every batch lane must match an isolated scalar call.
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
                    assert(residual_calls==expected);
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

// Exercise every combination of collapsed and separate access nodes.
// Compare each generated row order against the independent generic stamps.
static void check_sky130_layouts(int type) {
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
    const double partitions[]={-1.,0.,0.5,1.};
    for (int j=0;j<4;j++) {
        card.model.BSIM4xpart=partitions[j];
        // The host keeps configured cards immutable. Refresh the cache
        // when changing the card in place for this partition sweep.
        setup_sky130(sky_constants(dev),&dev->hot.device,size_storage(dev),&card.model);
        assert(hot->BSIM4xpart==partitions[j]);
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
            check_sky130_x4(dev,&card,sim);
        }
    }
    free(dev);
}

int main(void) {
    check_math4();
    check_sky130_layouts(1);
    check_sky130_layouts(-1);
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
