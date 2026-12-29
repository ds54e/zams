// Include after the device-specific definitions.
static OsdiDescriptor make_descriptor(void) {
    for (size_t k=0;k<N;k++) {
        nodes[k]=(OsdiNode){.name=node_names[k],.units="V",.residual_units="A",
            .resist_residual_off=OFF(f)+8*k,.react_residual_off=OFF(q)+8*k,
            .resist_limit_rhs_off=OFF(lr)+8*k,.react_limit_rhs_off=OFF(lq)+8*k};
#ifdef MOCK_POTENTIAL_UNITS
        nodes[k].units=MOCK_POTENTIAL_UNITS;
        nodes[k].residual_units=MOCK_FLOW_UNITS;
#endif
    }
#ifdef NULL_RESIDUAL_UNITS
    for (size_t k=0;k<N;k++) nodes[k].residual_units=NULL;
#endif
#ifdef EMPTY_RESIDUAL_UNITS
    nodes[0].residual_units="";
#endif
#ifdef MIXED_V_RESIDUAL
    nodes[0].units="K";
    nodes[0].residual_units="W";
    nodes[1].residual_units=MIXED_V_RESIDUAL;
#endif
#ifdef NO_ELECTRICAL_ROWS
    for (size_t k=0;k<N;k++) nodes[k].is_flow=true;
#endif
    for (uint32_t k=0;k<NN;k++) {
        jac[k]=(OsdiJacobianEntry){.nodes={k/N,k%N},
            .react_ptr_off=HAS_CHARGE ? OFF(jq)+sizeof(double*)*k : X,
            .flags=JACOBIAN_ENTRY_RESIST | (HAS_CHARGE ? JACOBIAN_ENTRY_REACT : 0)};
    }
    OsdiDescriptor d={
        .name=MODEL_NAME,.num_nodes=N,.num_terminals=T,.nodes=nodes,
        .num_jacobian_entries=NN,.jacobian_entries=jac,
        .num_collapsible=COLLAPSES,.collapsible=pairs,.collapsed_offset=OFF(collapsed),
        .num_params=PARAMS,.num_instance_params=INST_PARAMS,.num_opvars=1,.param_opvar=params,
        .node_mapping_offset=OFF(mapping),.jacobian_ptr_resist_offset=OFF(jr),
        .num_states=STATES,.state_idx_off=OFF(state),.bound_step_offset=BOUND,
        .instance_size=sizeof(Instance),.model_size=sizeof(Model),
        .access=access_param,.setup_model=setup_model,.setup_instance=setup_instance,.eval=eval,
        .load_residual_resist=load_f,.load_residual_react=load_q,
        .load_limit_rhs_resist=load_lr,.load_limit_rhs_react=load_lq,
        .load_spice_rhs_dc=spice_dc,.load_spice_rhs_tran=spice_tran,
        .load_jacobian_resist=load_g,.load_jacobian_react=load_c,
    };
#ifdef MOCK_NOISE
    set_noise(&d);
#endif
#ifdef NO_TERMINALS
    d.num_terminals=0;
#endif
#ifdef BAD_OFFSET
    d.node_mapping_offset=d.instance_size;
#endif
#ifdef BAD_OVERLAP
    d.node_mapping_offset=d.jacobian_ptr_resist_offset;
#endif
#ifdef BAD_NODE
    jac[0].nodes.node_1=N;
#endif
#ifdef NULL_EVAL
    d.eval=NULL;
#endif
    return d;
}

#ifndef CUSTOM_DESCRIPTORS
MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR=0, OSDI_VERSION_MINOR=OSDI_VERSION_MINOR_CURR;
#ifndef MISSING_SIZE
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE=sizeof(OsdiDescriptor);
#endif
#ifdef VERSION_04
#define DESCRIPTOR_COUNT 2
#else
#define DESCRIPTOR_COUNT 1
#endif
MOCK_EXPORT uint32_t OSDI_NUM_DESCRIPTORS=DESCRIPTOR_COUNT;
MOCK_EXPORT OsdiDescriptor OSDI_DESCRIPTORS[DESCRIPTOR_COUNT];

MOCK_INIT(descriptor_init) {
    OsdiDescriptor d=make_descriptor();
#ifdef WRONG_SIZE
    OSDI_DESCRIPTOR_SIZE--;
#endif
    OSDI_DESCRIPTORS[0]=d;
#ifdef VERSION_04
    d.name="resistor_2";
    OSDI_DESCRIPTORS[1]=d;
#endif
}
#endif

#ifdef REPORT_SNAPSHOT_FIELDS
int main(void) {
    printf("%zu %zu %zu\n",OFF(jr),OFF(jq),OFF(label));
    return 0;
}
#endif

#ifdef MOCK_BATCH
// Exercise the opt-in batch ABI through the same equations as scalar eval.
typedef struct {
    void *inst, *model;
    double *solve, *prev, *next, *f, *q, *lr, *lq;
    uint32_t ret;
} BatchLane;

MOCK_EXPORT uint32_t ZAMS_OSDI_MX_HOT_V1 = 1;

MOCK_EXPORT void ZAMS_OSDI_EVAL_BATCH_V1(BatchLane *lanes, uint32_t count,
        OsdiSimParas *paras, double time, uint32_t flags, uint32_t jacobians) {
    for (uint32_t j=0; j<count; ++j) {
        BatchLane *a=&lanes[j];
        OsdiSimInfo info={.paras=*paras, .abstime=time, .flags=flags,
            .prev_solve=a->solve, .prev_state=a->prev, .next_state=a->next};
        a->ret=eval(NULL,a->inst,a->model,&info);
#ifdef BATCH_PROBE
        // Distinguish a single four-lane call from scalar dispatch. Fail
        // after mutating the second instance to exercise epoch rollback.
        if (time==42.0 && count==4 && j==1) a->ret=EVAL_RET_FLAG_STOP;
        if (time==43.0 && count==1) a->ret=EVAL_RET_FLAG_FINISH;
#endif
        if (a->ret & (EVAL_RET_FLAG_FATAL|EVAL_RET_FLAG_FINISH|EVAL_RET_FLAG_STOP)) return;
        load_f(a->inst,a->model,a->f);
        if (flags&ENABLE_LIM) load_lr(a->inst,a->model,a->lr);
        load_q(a->inst,a->model,a->q);
        if (flags&ENABLE_LIM) load_lq(a->inst,a->model,a->lq);
        if (jacobians) {
            load_g(a->inst,a->model);
            if (flags&CALC_REACT_JACOBIAN) load_c(a->inst,a->model,1.);
        }
    }
}
#endif
