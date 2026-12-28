// Included by mock_compat.c after the 400-byte descriptor and resistor ABI.
#define INITIAL_STEP (1u << 17)
#define FINAL_STEP (1u << 18)

#ifdef CONTRACT_FD
static uint32_t contract_eval(void *h, void *i, void *m, OsdiSimInfo *s) {
    uint32_t ret = eval05(h,i,m,s);
    Instance *a = i;
    const double slope = -6.572720686499573e-10;
    double v = s->prev_solve[a->mapping[1]];
    // Quantization after cancellation against a larger internal branch.
    double current = 8.187022403648125e-2 + ldexp(floor(1. + ldexp(slope*(v-1.),48)),-48);
    memset(a->g,0,sizeof(a->g));
    a->f[0]=current;
    a->f[1]=-current;
    double stamp=slope;
    if (((Model *)m)->scale==2) stamp=-slope;
    if (((Model *)m)->scale==3) stamp=0.;
    a->g[1]=stamp;
    a->g[N+1]=-stamp;
    return ret;
}
#elif defined(CONTRACT_DELAY)
static uint32_t contract_eval(void *h, void *i, void *m, OsdiSimInfo *s) {
    uint32_t ret = eval05(h,i,m,s);
    Instance *a = i;
#ifdef AC_DELAY
    // Drive the delay with terminal voltage for the 1 GHz CLI sweep.
    a->rd=(((Model *)m)->r - 500.) * 0.5e-12;
    a->f[2]=s->prev_solve[a->mapping[2]]-s->prev_solve[a->mapping[0]];
    a->g[2*N]=-1.;
#else
    a->rd=0.25;
    a->f[2]=s->prev_solve[a->mapping[2]]-s->abstime;
#endif
    a->g[2*N+2]=1.;
    double z=s->prev_solve[a->mapping[3]];
    a->f[0]-=z/1000.;
    a->f[1]+=z/1000.;
    a->g[3]=-0.001;
    a->g[N+3]=0.001;
    return ret;
}
#else
static void contract_setup(void *h, void *i, void *m, double temp, uint32_t nt,
                           OsdiSimParas *p, OsdiInitInfo *out) {
    if (out->flags!=1) {out->flags=2;return;}
    out->flags=0;
    setup_instance05(h,i,m,temp,nt,p,out);
    ((Instance *)i)->hidden=7.;
}

static uint32_t contract_eval(void *h, void *i, void *m, OsdiSimInfo *s) {
    uint32_t ret=eval05(h,i,m,s);
    Instance *a=i;
    double t=s->abstime, dt=((SimInfo05 *)s)->dt;
    a->mode=-1;
    a->bound=INFINITY;
    if (s->flags & ANALYSIS_TRAN) {
        if (dt>0.5) { a->hidden=-1.; return EVAL_RET_FLAG_FATAL; }
        if (t==0.125) a->mode=1;
        if (t==0.625) ret|=16;
        if (t==0.875) { a->hidden=-1.; return EVAL_RET_FLAG_STOP; }
        if (t<0.125) a->bound=0.125;
        a->start=t+0.0625;
        a->rise=0.25;
        a->fall=0.125;
        a->pending=(t>=0.125 && t<0.625) ? 1. : 0.;
        a->f[0]-=a->output/1000.;
        a->f[1]+=a->output/1000.;
    }
    s->next_state[0]=a->hidden;
    s->next_state[1]=s->flags;
    s->next_state[2]=s->prev_state[2]+!!(s->flags & INITIAL_STEP);
    s->next_state[3]=s->prev_state[3]+!!(s->flags & FINAL_STEP);
    s->next_state[4]=dt;
    return ret;
}

static void contract_accept(void *i, void *m, OsdiSimInfo *s) {
    (void)m;
    Instance *a=i;
    double dt=((SimInfo05 *)s)->dt;
    if (dt==0. || a->pending==a->accepted) a->start=-1.;
    a->accepted=a->pending;
    if (dt>0.) a->hidden+=1.;
    s->next_state[0]=a->hidden;
}
#endif

static void contract_descriptor(Descriptor *row, OsdiDescriptor *d) {
    d->eval=contract_eval;
#ifdef CONTRACT_FD
    (void)row;
#elif defined(CONTRACT_DELAY)
#ifdef DUPLICATE_DELAY_NODE
    static const uint32_t delay[]={2,2,OFF(rd),X};
#else
    static const uint32_t delay[]={2,3,OFF(rd),X};
#endif
    row->absdelay_count=1;
    row->absdelays=delay;
    row->module_flags=1;
#else
    static uint32_t transition[]={OFF(start),OFF(rise),OFF(fall),OFF(tol),
                                  OFF(pending),OFF(accepted),OFF(output)};
#ifdef CONTRACT_OVERLAP
    transition[6]=OFF(jr);
#endif
    d->setup_instance=contract_setup;
    d->bound_step_offset=OFF(bound);
    d->num_states=5;
    d->state_idx_off=OFF(indices);
    row->module_flags=15;
    row->accept=contract_accept;
    row->discontinuity_offset=OFF(mode);
    row->transition_count=1;
    row->transitions=transition;
#endif
}
