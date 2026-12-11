use std::mem::{align_of, offset_of, size_of};
use zams_osdi::abi::*;

pub fn expected(v4: bool) -> String {
    let mut result = String::new();
    use std::fmt::Write;
    macro_rules! layout {($t:ident {$($f:ident),*})=>{{
        writeln!(result,"{} {} {}",stringify!($t),size_of::<$t>(),align_of::<$t>()).unwrap();
        $(writeln!(result,"{}.{} {}",stringify!($t),stringify!($f),offset_of!($t,$f)).unwrap();)*
    }}}
    layout!(OsdiLimFunction {
        name,
        num_args,
        func_ptr
    });
    layout!(OsdiSimParas {
        names,
        vals,
        names_str,
        vals_str
    });
    layout!(OsdiSimInfo {
        paras,
        abstime,
        prev_solve,
        prev_state,
        next_state,
        flags
    });
    layout!(OsdiInitErrorPayload { parameter_id });
    layout!(OsdiInitError { code, payload });
    layout!(OsdiInitInfo {
        flags,
        num_errors,
        errors
    });
    layout!(OsdiNodePair { node_1, node_2 });
    layout!(OsdiJacobianEntry {
        nodes,
        react_ptr_off,
        flags
    });
    layout!(OsdiNode {
        name,
        units,
        residual_units,
        resist_residual_off,
        react_residual_off,
        resist_limit_rhs_off,
        react_limit_rhs_off,
        is_flow
    });
    layout!(OsdiParamOpvar {
        name,
        num_alias,
        description,
        units,
        flags,
        len
    });
    layout!(OsdiNoiseSource { name, nodes });
    if v4 {
        writeln!(
            result,
            "OsdiDescriptor {} {}",
            size_of::<OsdiDescriptor04>(),
            align_of::<OsdiDescriptor04>()
        )
        .unwrap();
        macro_rules! prefix {($($f:ident),*)=>{$(writeln!(result,"OsdiDescriptor.{} {}",stringify!($f),offset_of!(DescriptorFields<Noise04>,$f)).unwrap();)*}}
        prefix!(
            name,
            num_nodes,
            num_terminals,
            nodes,
            num_jacobian_entries,
            jacobian_entries,
            num_collapsible,
            collapsible,
            collapsed_offset,
            noise_sources,
            num_noise_src,
            num_params,
            num_instance_params,
            num_opvars,
            param_opvar,
            node_mapping_offset,
            jacobian_ptr_resist_offset,
            num_states,
            state_idx_off,
            bound_step_offset,
            instance_size,
            model_size,
            access,
            setup_model,
            setup_instance,
            eval,
            load_noise,
            load_residual_resist,
            load_residual_react,
            load_limit_rhs_resist,
            load_limit_rhs_react,
            load_spice_rhs_dc,
            load_spice_rhs_tran,
            load_jacobian_resist,
            load_jacobian_react,
            load_jacobian_tran
        );
    } else {
        layout!(OsdiDescriptor {
            name,
            num_nodes,
            num_terminals,
            nodes,
            num_jacobian_entries,
            jacobian_entries,
            num_collapsible,
            collapsible,
            collapsed_offset,
            noise_sources,
            num_noise_src,
            num_params,
            num_instance_params,
            num_opvars,
            param_opvar,
            node_mapping_offset,
            jacobian_ptr_resist_offset,
            num_states,
            state_idx_off,
            bound_step_offset,
            instance_size,
            model_size,
            access,
            setup_model,
            setup_instance,
            eval,
            load_noise,
            load_residual_resist,
            load_residual_react,
            load_limit_rhs_resist,
            load_limit_rhs_react,
            load_spice_rhs_dc,
            load_spice_rhs_tran,
            load_jacobian_resist,
            load_jacobian_react,
            load_jacobian_tran
        });
    }
    if v4 {
        macro_rules! tail {($($f:ident),*)=>{$(writeln!(result,"OsdiDescriptor.{} {}",stringify!($f),offset_of!(OsdiDescriptor04,$f)).unwrap();)*}}
        tail!(
            given_flag_model,
            given_flag_instance,
            num_resistive_jacobian_entries,
            num_reactive_jacobian_entries,
            write_jacobian_array_resist,
            write_jacobian_array_react,
            num_inputs,
            inputs,
            load_jacobian_with_offset_resist,
            load_jacobian_with_offset_react,
            unknown_nature,
            residual_nature,
            noise_source_type,
            load_noise_params,
            absdelay_count,
            absdelay_info
        );
    }
    macro_rules! flags {($($f:ident),*)=>{$(writeln!(result,"{} {}",stringify!($f),$f).unwrap();)*}}
    flags!(
        PARA_TY_MASK,
        PARA_TY_REAL,
        PARA_TY_INT,
        PARA_TY_STR,
        PARA_KIND_MASK,
        PARA_KIND_MODEL,
        PARA_KIND_INST,
        PARA_KIND_OPVAR,
        ACCESS_FLAG_READ,
        ACCESS_FLAG_SET,
        ACCESS_FLAG_INSTANCE,
        JACOBIAN_ENTRY_RESIST_CONST,
        JACOBIAN_ENTRY_REACT_CONST,
        JACOBIAN_ENTRY_RESIST,
        JACOBIAN_ENTRY_REACT,
        CALC_RESIST_RESIDUAL,
        CALC_REACT_RESIDUAL,
        CALC_RESIST_JACOBIAN,
        CALC_REACT_JACOBIAN,
        CALC_NOISE,
        CALC_OP,
        CALC_RESIST_LIM_RHS,
        CALC_REACT_LIM_RHS,
        ENABLE_LIM,
        INIT_LIM,
        ANALYSIS_NOISE,
        ANALYSIS_DC,
        ANALYSIS_AC,
        ANALYSIS_TRAN,
        ANALYSIS_IC,
        ANALYSIS_STATIC,
        ANALYSIS_NODESET,
        EVAL_RET_FLAG_LIM,
        EVAL_RET_FLAG_FATAL,
        EVAL_RET_FLAG_FINISH,
        EVAL_RET_FLAG_STOP,
        LOG_LVL_MASK,
        LOG_LVL_DEBUG,
        LOG_LVL_DISPLAY,
        LOG_LVL_INFO,
        LOG_LVL_WARN,
        LOG_LVL_ERR,
        LOG_LVL_FATAL,
        LOG_FMT_ERR,
        INIT_ERR_OUT_OF_BOUNDS
    );
    result
}
