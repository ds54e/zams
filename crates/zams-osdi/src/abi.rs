//! OSDI wire types. Descriptor tails vary by version and exported byte stride.
use std::ffi::{c_char, c_void};
pub type Data = *mut c_void;
pub const OSDI_VERSION_MAJOR_CURR: u32 = 0;
pub const OSDI_VERSION_MINOR_CURR: u32 = 5;
pub const PARA_TY_MASK: u32 = 3;
pub const PARA_TY_REAL: u32 = 0;
pub const PARA_TY_INT: u32 = 1;
pub const PARA_TY_STR: u32 = 2;
pub const PARA_KIND_MASK: u32 = 3 << 30;
pub const PARA_KIND_MODEL: u32 = 0 << 30;
pub const PARA_KIND_INST: u32 = 1 << 30;
pub const PARA_KIND_OPVAR: u32 = 2 << 30;
pub const ACCESS_FLAG_READ: u32 = 0;
pub const ACCESS_FLAG_SET: u32 = 1;
pub const ACCESS_FLAG_INSTANCE: u32 = 4;
pub const JACOBIAN_ENTRY_RESIST_CONST: u32 = 1;
pub const JACOBIAN_ENTRY_REACT_CONST: u32 = 2;
pub const JACOBIAN_ENTRY_RESIST: u32 = 4;
pub const JACOBIAN_ENTRY_REACT: u32 = 8;
pub const JACOBIAN_ENTRY_RESIST_WEAK_CONST: u32 = 16;
pub const JACOBIAN_ENTRY_REACT_WEAK_CONST: u32 = 32;
pub const MODULEFLAG_ABSTIME: u32 = 1;
pub const MODULEFLAG_HIDDEN_STATE: u32 = 2;
pub const MODULEFLAG_INITIAL_STEP: u32 = 4;
pub const MODULEFLAG_FINAL_STEP: u32 = 8;
pub const MODULEFLAG_COMPACT: u32 = 16;
pub const CALC_RESIST_RESIDUAL: u32 = 1;
pub const CALC_REACT_RESIDUAL: u32 = 2;
pub const CALC_RESIST_JACOBIAN: u32 = 4;
pub const CALC_REACT_JACOBIAN: u32 = 8;
pub const NOISE_TYPE_WHITE: u32 = 0;
pub const NOISE_TYPE_FLICKER: u32 = 1;
pub const NOISE_TYPE_TABLE: u32 = 2;
pub const CALC_NOISE: u32 = 16;
pub const CALC_OP: u32 = 32;
pub const CALC_RESIST_LIM_RHS: u32 = 64;
pub const CALC_REACT_LIM_RHS: u32 = 128;
pub const ENABLE_LIM: u32 = 256;
pub const INIT_LIM: u32 = 512;
pub const ANALYSIS_NOISE: u32 = 1024;
pub const ANALYSIS_DC: u32 = 2048;
pub const ANALYSIS_AC: u32 = 4096;
pub const ANALYSIS_TRAN: u32 = 8192;
pub const ANALYSIS_IC: u32 = 16384;
pub const ANALYSIS_STATIC: u32 = 32768;
pub const ANALYSIS_NODESET: u32 = 65536;
pub const INITIAL_STEP: u32 = 1 << 17;
pub const FINAL_STEP: u32 = 1 << 18;
/// Berkeley V1 batch only. Permit source-relative Taylor updates within
/// 1 µV. Transient SKY130 accepts changed limiter history after an unlimited
/// step in the same orientation. Set `ZAMS_AX_HISTORY_FREE=0` to opt out.
pub const EVAL_BYPASS_AX: u32 = 1 << 30;
/// Transient SKY130 uses `ZAMS_MX_RADIUS_UV` (default 100 µV). Other MX
/// evaluations use 100 µV. Options are fixed during model setup.
pub const EVAL_BYPASS_MX: u32 = 1 << 29;
// Opt in to private per-lane return bits without changing the V1 stride.
pub(crate) const EVAL_REPORT_HITS: u32 = 1 << 27;
// Negotiated Berkeley V1 only. AX requires its own resident marker and
// identity state indices. Each lane overwrites every state and
// compact F/Q row, plus LR/LQ on limiting. JR and JQ are separate,
// contiguous arrays in descriptor order. RET_JAC_RESIDENT on entry
// promises that both still contain the last acknowledged reference.
pub(crate) const EVAL_OVERWRITE: u32 = 1 << 26;
// Only together with negotiated overwrite. The first field of MxParas is
// the ordinary parameter block. The lane pointers expire with the call.
pub(crate) const EVAL_MX_HOT: u32 = 1 << 25;
#[repr(C)]
pub(crate) struct MxParas {
    pub base: OsdiSimParas,
    pub entries: *const *mut MxHot,
}

/// Host-only key for a SKY130 first-order tangent. Generations are local
/// to one arena and identify the original full evaluation across hits and
/// matching bypass restores. They do not imply host Jacobian residency.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MxAffineAnchor {
    /// External drain, gate, source and bulk voltages in descriptor order.
    pub external: [f64; 4],
    /// Maximum source-relative motion in volts. Internal pins, limiter
    /// history, orientation and curvature must also pass the hit test.
    pub radius: f64,
    /// Bit 0 selects internal drain, bit 1 internal source.
    pub layout: u8,
    pub gmin: f64,
    pub generation: u64,
}

// ZAMS_OSDI_MX_HOT_V1. All fields are plain numbers, never native pointers.
// A zero capability byte revokes the mirror without touching cold coefficients.
#[repr(C, align(64))]
pub(crate) struct MxHot {
    pub caps: u8,
    pub layout: u8,
    pub sign: i8,
    pub map: [u8; 11],
    pub owned: u8,
    pub gmin: f64,
    pub radius: f64,
    pub half_slope: f64,
    pub vtm: f64,
    pub budget: f64,
    pub v: [f64; 11],
    pub dv: [f64; 10],
    pub state: [f64; 12],
    pub f: [f64; 11],
    pub q: [f64; 11],
    pub jr: [f64; 45],
    pub jq: [f64; 45],
}

// Input-only BatchLane.ret hint. The mirror proved a native bypass miss.
pub(crate) const MX_MISS: u32 = 1 << 23;
pub(crate) const RET_TAYLOR: u32 = 1 << 16;
pub(crate) const RET_CUTOFF: u32 = 1 << 17;
pub(crate) const RET_TABLE: u32 = 1 << 18;
/// A Berkeley Jacobian evaluation reused its existing reference.
pub const RET_ANCHOR_HIT: u32 = 1 << 19;
/// The requested Jacobian entries came from the unchanged reference.
pub const RET_UNCHANGED_JAC: u32 = 1 << 20;
/// The separate host Jacobians now hold the current Berkeley reference.
pub const RET_JAC_RESIDENT: u32 = 1 << 21;
/// MX replayed identical inputs with the same tangent.
pub const RET_DORMANT_EXACT: u32 = 1 << 22;
// AX overwrite only. Both arrays survived this Newton call without a
// write. A reference hit alone can also mean a reload after rollback.
pub(crate) const RET_AX_KEPT: u32 = 1 << 24;
pub(crate) const EVAL_RESET_BYPASS: u32 = 1 << 28;
pub(crate) const EVAL_FAST_RESIDUAL: u32 = 1 << 31;
pub const INIT_HIDDEN_STATE: u32 = 1;
pub const EVAL_RET_FLAG_LIM: u32 = 1;
pub const EVAL_RET_FLAG_FATAL: u32 = 2;
pub const EVAL_RET_FLAG_FINISH: u32 = 4;
pub const EVAL_RET_FLAG_STOP: u32 = 8;
/// Optional step-boundary hint, distinct from the standard terminating $stop.
pub const RET_FLAG_STOP_STEP: u32 = 1 << 4;
pub const LOG_LVL_MASK: u32 = 7;
pub const LOG_LVL_DEBUG: u32 = 0;
pub const LOG_LVL_DISPLAY: u32 = 1;
pub const LOG_LVL_INFO: u32 = 2;
pub const LOG_LVL_WARN: u32 = 3;
pub const LOG_LVL_ERR: u32 = 4;
pub const LOG_LVL_FATAL: u32 = 5;
pub const LOG_FMT_ERR: u32 = 16;
pub const INIT_ERR_OUT_OF_BOUNDS: u32 = 1;

/// Host-side alias for a reactive contribution. There is no separate pointer flag
/// in OSDI 0.3/0.4. The actual binding test is `react_ptr_off != u32::MAX`.
pub const JACOBIAN_ENTRY_REACT_PTR: u32 = JACOBIAN_ENTRY_REACT;
pub const GROUND: u32 = u32::MAX;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiLimFunction {
    pub name: *mut c_char,
    pub num_args: u32,
    pub func_ptr: Data,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiSimParas {
    pub names: *mut *mut c_char,
    pub vals: *mut f64,
    pub names_str: *mut *mut c_char,
    pub vals_str: *mut *mut c_char,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiSimInfo {
    pub paras: OsdiSimParas,
    pub abstime: f64,
    pub prev_solve: *mut f64,
    pub prev_state: *mut f64,
    pub next_state: *mut f64,
    pub flags: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiSimInfo05 {
    pub base: OsdiSimInfo,
    pub dt: f64,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub union OsdiInitErrorPayload {
    pub parameter_id: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiInitError {
    pub code: u32,
    pub payload: OsdiInitErrorPayload,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiInitInfo {
    pub flags: u32,
    pub num_errors: u32,
    pub errors: *mut OsdiInitError,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiInitInfo05 {
    pub base: OsdiInitInfo,
    pub entity_seed: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiNodePair {
    pub node_1: u32,
    pub node_2: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiJacobianEntry {
    pub nodes: OsdiNodePair,
    pub react_ptr_off: u32,
    pub flags: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiNode {
    pub name: *mut c_char,
    pub units: *mut c_char,
    pub residual_units: *mut c_char,
    pub resist_residual_off: u32,
    pub react_residual_off: u32,
    pub resist_limit_rhs_off: u32,
    pub react_limit_rhs_off: u32,
    /// C bool wire byte. Validate before interpreting it as a Rust bool.
    pub is_flow: u8,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiParamOpvar {
    pub name: *mut *mut c_char,
    pub num_alias: u32,
    pub description: *mut c_char,
    pub units: *mut c_char,
    pub flags: u32,
    pub len: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiNoiseSource {
    pub name: *mut c_char,
    pub nodes: OsdiNodePair,
}

/// Delay metadata from the OSDI 0.4 descriptor.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiAbsDelayInfo {
    pub input_node_1: u32,
    pub input_node_2: u32,
    pub output_node: u32,
    pub delay_offset: u32,
    pub max_delay_offset: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiAbsDelay {
    pub y_node: u32,
    pub z_node: u32,
    pub td_offset: u32,
    pub maxdelay_offset: u32,
}

/// Byte offsets in the 400-byte descriptor's transition table.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiTransition {
    pub tbegin_offset: u32,
    pub tr_offset: u32,
    pub tf_offset: u32,
    pub time_tol_offset: u32,
    pub input_pending_offset: u32,
    pub input_accepted_offset: u32,
    pub output_offset: u32,
}

pub type Access = unsafe extern "C" fn(Data, Data, u32, u32) -> Data;
pub type SetupModel = unsafe extern "C" fn(Data, Data, *mut OsdiSimParas, *mut OsdiInitInfo);
pub type SetupInstance =
    unsafe extern "C" fn(Data, Data, Data, f64, u32, *mut OsdiSimParas, *mut OsdiInitInfo);
pub type Eval = unsafe extern "C" fn(Data, Data, Data, *mut OsdiSimInfo) -> u32;
/// One lane of the optional ZAMS_OSDI_EVAL_BATCH_V1 extension. The host
/// supplies disjoint scratch, prebound Jacobian pointers and, unless
/// EVAL_OVERWRITE was negotiated, zeroed additive targets. The adapter
/// writes the ordinary eval return flags and requested status bits to `ret`.
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub(crate) struct BatchLane {
    pub inst: Data,
    pub model: Data,
    pub solve: *mut f64,
    pub prev: *mut f64,
    pub next: *mut f64,
    pub f: *mut f64,
    pub q: *mut f64,
    pub lr: *mut f64,
    pub lq: *mut f64,
    pub ret: u32,
}

/// Lanes, count, common parameters, time, native flags, load Jacobians (0/1).
/// Dynamic residuals can request derivatives without loading their values.
pub(crate) type EvalBatch =
    unsafe extern "C" fn(*mut BatchLane, u32, *mut OsdiSimParas, f64, u32, u32);
pub type Load = unsafe extern "C" fn(Data, Data, *mut f64);
pub type Jacobian = unsafe extern "C" fn(Data, Data);
pub type JacobianScaled = unsafe extern "C" fn(Data, Data, f64);
pub type Noise03 = unsafe extern "C" fn(Data, Data, f64, *mut f64, *mut f64);
pub type Noise04 = unsafe extern "C" fn(Data, Data, f64, *mut f64);
pub type NoiseParams = unsafe extern "C" fn(Data, Data, *mut f64, *mut f64);
pub type OsdiDescriptor = DescriptorFields<Noise03>;

#[repr(C)]
pub struct DescriptorFields<N> {
    pub name: *mut c_char,
    pub num_nodes: u32,
    pub num_terminals: u32,
    pub nodes: *mut OsdiNode,
    pub num_jacobian_entries: u32,
    pub jacobian_entries: *mut OsdiJacobianEntry,
    pub num_collapsible: u32,
    pub collapsible: *mut OsdiNodePair,
    pub collapsed_offset: u32,
    pub noise_sources: *mut OsdiNoiseSource,
    pub num_noise_src: u32,
    pub num_params: u32,
    pub num_instance_params: u32,
    pub num_opvars: u32,
    pub param_opvar: *mut OsdiParamOpvar,
    pub node_mapping_offset: u32,
    pub jacobian_ptr_resist_offset: u32,
    pub num_states: u32,
    pub state_idx_off: u32,
    pub bound_step_offset: u32,
    pub instance_size: u32,
    pub model_size: u32,
    pub access: Option<Access>,
    pub setup_model: Option<SetupModel>,
    pub setup_instance: Option<SetupInstance>,
    pub eval: Option<Eval>,
    pub load_noise: Option<N>,
    pub load_residual_resist: Option<Load>,
    pub load_residual_react: Option<Load>,
    pub load_limit_rhs_resist: Option<Load>,
    pub load_limit_rhs_react: Option<Load>,
    pub load_spice_rhs_dc: Option<unsafe extern "C" fn(Data, Data, *mut f64, *mut f64)>,
    pub load_spice_rhs_tran: Option<unsafe extern "C" fn(Data, Data, *mut f64, *mut f64, f64)>,
    pub load_jacobian_resist: Option<Jacobian>,
    pub load_jacobian_react: Option<JacobianScaled>,
    pub load_jacobian_tran: Option<JacobianScaled>,
}

// Keep the legacy descriptor's flat public fields (including offset_of!)
// while defining its common 0.4/0.5 prefix only once.
macro_rules! descriptors_04 {
    ($($fields:tt)*) => {
        #[repr(C)]
        pub struct OsdiDescriptor04Prefix {
            $($fields)*
        }

        #[repr(C)]
        pub struct OsdiDescriptor04 {
            $($fields)*
            pub absdelay_count: u32,
            pub absdelay_info: *const OsdiAbsDelayInfo,
        }
    };
}

// OpenVAF-Reloaded osdi_0_5.h. Each non-null descriptor array has
// num_nodes entries indexing the corresponding exported library table.
#[repr(C)]
pub struct OsdiNatureRef {
    pub ref_type: u32,
    pub index: u32,
}
#[repr(C)]
pub struct OsdiNature {
    pub name: *const c_char,
    pub parent_type: u32,
    pub parent: u32,
    pub ddt: u32,
    pub idt: u32,
    pub attr_start: u32,
    pub num_attr: u32,
}
#[repr(C)]
pub struct OsdiDiscipline {
    pub name: *const c_char,
    pub flow: u32,
    pub potential: u32,
    pub domain: u32,
    pub attr_start: u32,
    pub num_flow_attr: u32,
    pub num_potential_attr: u32,
    pub num_user_attr: u32,
}

descriptors_04! {
    pub base: DescriptorFields<Noise04>,
    pub given_flag_model: Option<unsafe extern "C" fn(Data, u32) -> u32>,
    pub given_flag_instance: Option<unsafe extern "C" fn(Data, u32) -> u32>,
    pub num_resistive_jacobian_entries: u32,
    pub num_reactive_jacobian_entries: u32,
    pub write_jacobian_array_resist: Option<Load>,
    pub write_jacobian_array_react: Option<Load>,
    pub num_inputs: u32,
    pub inputs: *mut OsdiNodePair,
    pub load_jacobian_with_offset_resist: Option<unsafe extern "C" fn(Data, Data, usize)>,
    pub load_jacobian_with_offset_react: Option<unsafe extern "C" fn(Data, Data, usize)>,
    pub unknown_nature: Data,
    pub residual_nature: Data,
    pub noise_source_type: *mut u32,
    pub load_noise_params: Option<NoiseParams>,
}

#[repr(C)]
pub struct OsdiDescriptor04Official {
    pub prefix: OsdiDescriptor04Prefix,
    pub flags: u32,
}

#[repr(C)]
pub struct OsdiDescriptor05 {
    pub prefix: OsdiDescriptor04Prefix,
    pub module_flags: u32,
    pub absdelay_count: u32,
    pub absdelays: *const OsdiAbsDelay,
}

/// A missing contribution has offset UINT32_MAX. Otherwise the flags
/// identify a real value in the model or instance allocation.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct OsdiJacobianValue {
    pub resist_flags: u32,
    pub react_flags: u32,
    pub resist_off: u32,
    pub react_off: u32,
}

#[repr(C)]
pub struct OsdiDescriptor05Values {
    pub base: OsdiDescriptor05,
    pub jacobian_values: *const OsdiJacobianValue,
}

/// OpenVAF-Reloaded 2b5909bc, openvaf/osdi/header/osdi_0_5.h.
/// The 376-byte descriptor's callback takes only the two data pointers.
#[repr(C)]
pub struct OsdiDescriptor05Accept {
    pub base: OsdiDescriptor05Values,
    pub accept: Option<Accept05>,
}

pub type Accept05 = unsafe extern "C" fn(Data, Data);
pub type Accept05Ext = unsafe extern "C" fn(Data, Data, *mut OsdiSimInfo);

#[repr(C)]
pub struct OsdiDescriptor05Ext {
    pub base: OsdiDescriptor05,
    pub jacobian_values: Data,
    pub accept: Option<Accept05Ext>,
    pub transition_count: u32,
    pub transitions: Data,
    pub discontinuity_offset: u32,
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::mem::{align_of, offset_of, size_of};

    macro_rules! layout {
        ($ty:ty, $size:expr, $($field:ident: $offset:expr),+ $(,)?) => {
            assert_eq!(size_of::<$ty>(), $size);
            $(assert_eq!(offset_of!($ty, $field), $offset, stringify!($field));)+
        };
    }

    #[test]
    fn callback_info_layouts() {
        layout!(OsdiSimInfo, 72, paras: 0, abstime: 32, prev_solve: 40,
            prev_state: 48, next_state: 56, flags: 64);
        layout!(OsdiSimInfo05, 80, base: 0, dt: 72);
        layout!(OsdiInitInfo, 16, flags: 0, num_errors: 4, errors: 8);
        layout!(OsdiInitInfo05, 24, base: 0, entity_seed: 16);
        layout!(OsdiAbsDelay, 16, y_node: 0, z_node: 4, td_offset: 8, maxdelay_offset: 12);
    }

    #[test]
    fn descriptor_layouts() {
        layout!(OsdiDescriptor04Prefix, 344,
            base: 0,
            given_flag_model: 0xf0,
            given_flag_instance: 0xf8,
            num_resistive_jacobian_entries: 0x100,
            num_reactive_jacobian_entries: 0x104,
            write_jacobian_array_resist: 0x108,
            write_jacobian_array_react: 0x110,
            num_inputs: 0x118,
            inputs: 0x120,
            load_jacobian_with_offset_resist: 0x128,
            load_jacobian_with_offset_react: 0x130,
            unknown_nature: 0x138,
            residual_nature: 0x140,
            noise_source_type: 0x148,
            load_noise_params: 0x150,
        );
        layout!(OsdiDescriptor04Official, 352, prefix: 0, flags: 0x158);
        layout!(OsdiDescriptor04, 360, base: 0, load_noise_params: 0x150,
            absdelay_count: 0x158, absdelay_info: 0x160);
        layout!(OsdiDescriptor05, 360, prefix: 0, module_flags: 0x158,
            absdelay_count: 0x15c, absdelays: 0x160);
        layout!(OsdiJacobianValue, 16, resist_flags: 0, react_flags: 4,
            resist_off: 8, react_off: 12);
        layout!(OsdiDescriptor05Values, 368, base: 0, jacobian_values: 0x168);
        layout!(OsdiDescriptor05Accept, 376, base: 0, accept: 0x170);
        layout!(OsdiDescriptor05Ext, 400, base: 0, jacobian_values: 0x168,
            accept: 0x170, transition_count: 0x178, transitions: 0x180,
            discontinuity_offset: 0x188);
    }

    #[test]
    fn absdelay_info_matches_osdi_0_4_header() {
        assert_eq!(size_of::<OsdiAbsDelayInfo>(), 20);
        assert_eq!(align_of::<OsdiAbsDelayInfo>(), align_of::<u32>());
        assert_eq!(offset_of!(OsdiAbsDelayInfo, input_node_1), 0);
        assert_eq!(offset_of!(OsdiAbsDelayInfo, input_node_2), 4);
        assert_eq!(offset_of!(OsdiAbsDelayInfo, output_node), 8);
        assert_eq!(offset_of!(OsdiAbsDelayInfo, delay_offset), 12);
        assert_eq!(offset_of!(OsdiAbsDelayInfo, max_delay_offset), 16);
    }
}
