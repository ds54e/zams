//! Charge-based DC, AC and mixed-signal transient solver. Times are seconds,
//! potentials volts and terminal currents positive into the device.
pub mod ac_recycling;
pub mod adjoint;
pub mod aging;
pub mod aging_adjoint;
pub mod amg_pdn;
pub mod analog_fom_adjoint;
pub mod array_dormancy;
#[cfg(feature = "legacy-islands")]
pub mod batch_soa;
#[doc(hidden)]
pub mod benchmarks;
pub mod bjt_adjoint;
mod branch_pool;
#[cfg(feature = "legacy-islands")]
pub mod btf_preorder;
pub mod campaign_fork;
pub mod converter_adjoint;
pub mod corner_pruning;
#[cfg(feature = "legacy-islands")]
pub mod d1_speculative;
pub mod dae_ir;
pub mod dbeta;
pub mod delta_adjoint;
pub mod delta_eco;
pub mod delta_netlist;
pub use branch_pool::BranchPool;
mod bridge;
pub mod comparator_adjoint;
pub mod flight;
pub use checkpoint_sens::{
    checkpointed_transient_sensitivity, CheckpointSchedule, CheckpointSensitivity,
};
// Prefix serialization and checkpoint sensitivities need the original
// device values and row mappings without exposing Core to callers.
#[path = ""]
mod circuit {
    include!("circuit.rs");
    pub mod batched_mc;
    pub mod checkpoint_sens;
    #[path = "circuit/dcop.rs"]
    mod dcop;
    pub mod delta_ac;
    #[path = "dae_ir/lower.rs"]
    pub mod lower;
    pub use dcop::{DcopCache, OrbitCache};
    pub mod delta_hb;
    #[cfg(test)]
    pub(crate) mod f0_replay;
    #[path = "circuit/homotopy.rs"]
    mod homotopy;
    pub mod incremental_cache;
    pub mod mx_adjoint;
    pub mod noise_adjoint;
    pub mod pll_adjoint;
    pub mod settling_adjoint;
    pub mod sparam_adjoint;
    pub mod stb_adjoint;
    pub mod trannoise_adjoint;
    pub mod uic_adjoint;
}
use zams_lin::complex;
mod waveform;
pub use complex::Complex64;
pub use waveform::AnalyticWaveform;
pub mod determinism_cert;
#[doc(hidden)]
pub mod detmath;
pub mod device;
mod disk_io;
pub(crate) mod dormancy;
mod driver_breaks;
pub mod dwr_controller;
pub mod dwr_transient;
pub mod envelope;
pub mod expr;
pub mod eye_adjoint;
mod fingerprint;
pub mod floquet;
mod guard;
pub mod high_sigma;
pub mod high_sigma_ais;
pub mod iip3_adjoint;
mod integrate;
mod interface;
pub mod ldo_adjoint;
pub mod linear;
mod lumped;
pub mod mf_adjoint_opt;
pub mod mfmc;
pub mod minimax_pvt_adjoint;
pub mod mlmc_yield;
#[cfg(feature = "legacy-islands")]
pub mod multirate;
mod netlist;
mod noise;
mod norton_ramp;
pub mod opt_engine;
pub mod oscillator;
pub mod osdi_adjoint;
use norton_ramp::NortonRamp;
#[cfg(feature = "legacy-islands")]
pub mod parareal;
pub mod pareto_adjoint;
pub mod passive;
pub mod pex_adjoint;
pub mod pex_s1;
pub mod pod_deim;
pub(crate) mod policy;
mod postmortem;
pub use postmortem::{FailureHistory, FAILURE_CAPACITY};
pub mod emir;
pub mod emir_adjoint;
pub mod fra;
pub mod pmic_adjoint;
pub mod power_fsm;
pub mod ppv_adjoint;
pub mod prima_mor;
pub mod profiling;
pub mod prove;
pub mod pvt_opt;
pub mod qmc_sobol;
#[cfg(feature = "legacy-islands")]
pub mod rosenbrock_w;
pub mod saltation_adjoint;
pub mod sar_zoom;
#[cfg(feature = "legacy-islands")]
pub mod schur_ddm;
pub mod six_sigma_e2e;
pub mod snap_fork;
mod soa;
mod solve_env;
pub use solve_env::set_toolchain_directory;
pub mod sorm_yield;
pub use soa::{SoaPeak, SoaReading, SoaStress};
mod names;
pub use names::NameArena;
pub mod sparse_ldlt;
pub mod sparse_lu;
pub mod sprim_rlc;
pub mod sram_adjoint;
pub(crate) mod surrogate;
pub mod swcap_adjoint;
pub mod thermal_adjoint;
pub mod ticer;
pub mod tral;
pub mod tree_fork;
pub mod vams;
pub mod watch_abort;
pub mod wcd_adjoint;
pub mod wide_touchstone;
pub mod window;

#[cfg(test)]
#[path = "../tests/support/archived_deck.rs"]
mod archived_deck;
#[cfg(test)]
#[path = "../tests/support/mock_mos.rs"]
mod mock_fixture;
#[cfg(test)]
#[path = "../tests/support/native.rs"]
mod native;
#[cfg(test)]
#[path = "../tests/support/osdi_dir.rs"]
mod osdi_dir;
pub use bridge::*;
pub use ccc_plan::{CapEdge, CccPartition, CccPlan, CccStats, PartitionId};
pub use circuit::noise_adjoint::*;
pub use circuit::*;
pub use device::*;
pub use guard::*;
pub use integrate::*;
pub use interface::*;
pub use linear::OrderingPolicy;
pub use netlist::{
    escape_spice_name, parse_netlist, parse_spice_file, parse_spice_lines,
    parse_spice_lines_with_ports, parse_spice_str, passive_parameter, scale_decimal,
    spice_terminal_instance, DcSweep, ModelCard, ModelSchema, ModelToken, NoiseSweep,
    ResistorGeometry, ScalarStorage, SensAnalysis, SensOutput, SpiceComments, SpiceConditions,
    SpiceDeck, SpiceElement, SpiceLine, SpiceTemplate, StbSweep, SweepGrid, TfAnalysis,
};
pub use sparse_lu::{SparseLuMode, StructuralSingularity};
pub use zams_api as api;

pub type Result<T> = std::result::Result<T, api::AmsError>;
pub(crate) fn error(s: impl Into<String>) -> api::AmsError {
    api::AmsError::ProtocolViolation(s.into())
}

pub const FNV_OFFSET: u64 = 0xcbf29ce484222325;
pub fn fnv1a(mut hash: u64, bytes: &[u8]) -> u64 {
    for &byte in bytes {
        hash = (hash ^ u64::from(byte)).wrapping_mul(0x100000001b3);
    }
    hash
}

// The implementation lives under circuit's private circuit_components module.
mod ccc_plan {
    use crate::{error, Node, Result};
    use std::{collections::BTreeMap, ops::Range};

    /// Dense ordinal within a single CCC plan.
    #[repr(transparent)]
    #[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
    pub struct PartitionId(u32);

    impl PartitionId {
        pub(crate) fn new(index: usize) -> Result<Self> {
            u32::try_from(index)
                .map(Self)
                .map_err(|_| error("CCC partition count overflow"))
        }

        pub fn index(self) -> usize {
            self.0 as usize
        }
    }

    /// A contiguous slice of the worklist. Ineligible singletons must stay active.
    #[derive(Debug, Eq, PartialEq)]
    pub struct CccPartition {
        pub(crate) id: PartitionId,
        pub(crate) devices: Range<usize>,
        pub(crate) boundary: Range<usize>,
        pub(crate) eligible: bool,
    }

    /// One crossing capacitor, with endpoints ordered by partition ID.
    #[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
    pub struct CapEdge {
        pub a: PartitionId,
        pub b: PartitionId,
        /// Index in the assembled circuit, after any capacitor transformations.
        pub capacitor: usize,
    }

    /// Immutable worklist and dependencies. A partition is not an independent solve.
    #[derive(Debug, Eq, PartialEq)]
    pub struct CccPlan {
        pub(crate) partitions: Box<[CccPartition]>,
        pub(crate) order: Box<[u32]>,
        pub(crate) inverse: Box<[u32]>,
        pub(crate) owner: Box<[usize]>,
        pub(crate) boundary: Box<[Node]>,
        pub(crate) gate_edges: Box<[(PartitionId, PartitionId)]>,
        pub(crate) bulk_edges: Box<[(PartitionId, PartitionId)]>,
        pub(crate) cap_edges: Box<[CapEdge]>,
        pub(crate) unsupported_devices: usize,
        pub(crate) fingerprint: u64,
    }

    /// Topology counts for the assembled circuit.
    #[derive(Debug, Eq, PartialEq)]
    pub struct CccStats {
        pub devices: usize,
        pub partitions: usize,
        pub max_size: usize,
        /// Partition size to number of partitions.
        pub sizes: BTreeMap<usize, usize>,
        pub gate_edges: usize,
        pub bulk_edges: usize,
        pub cap_crossings: usize,
        pub cap_pairs: usize,
        pub fallback_devices: usize,
        pub unsupported_devices: usize,
        pub rail_only_devices: usize,
    }
}

#[cfg(test)]
mod device_math_tests {
    use std::{fs, path::Path};

    // Keep host math available to independent reference calculations in tests.
    // Model test modules and standalone tests start and end at column zero.
    fn production(source: &str) -> String {
        let mut lines = source.lines().peekable();
        let mut code = String::new();
        while let Some(line) = lines.next() {
            if line == "#[test]"
                || (line == "#[cfg(test)]"
                    && lines
                        .peek()
                        .is_some_and(|s| s.starts_with("mod ") && s.ends_with('{')))
            {
                for line in lines.by_ref() {
                    if line == "}" {
                        break;
                    }
                }
                continue;
            }
            code.extend(line.split("//").next().unwrap().split_whitespace());
        }
        code
    }

    fn host_call(source: &str) -> Option<&'static str> {
        let code = production(source);
        [
            "exp", "exp2", "exp_m1", "expm1", "ln", "ln_1p", "log", "log2", "log10", "powf",
            "powi", "sin", "cos", "sin_cos", "tan", "asin", "acos", "atan", "atan2", "sinh",
            "cosh", "tanh", "asinh", "acosh", "atanh", "hypot", "cbrt", "sqrt", "mul_add",
        ]
        .into_iter()
        .find(|name| {
            code.contains(&format!(".{name}("))
                || ["f64::", "<f64>::"].iter().any(|prefix| {
                    code.match_indices(&format!("{prefix}{name}"))
                        .any(|(i, m)| {
                            !code[i + m.len()..]
                                .starts_with(|c: char| c.is_alphanumeric() || c == '_')
                        })
                })
        })
    }

    #[test]
    fn first_party_device_math_uses_shared_kernels() {
        for planted in [
            "x\n .exp ()",
            "f64 :: powf(x, y)",
            "map(f64::sqrt)",
            "<f64>::sin(x)",
        ] {
            assert!(host_call(planted).is_some(), "{planted}");
        }
        fn check(path: &Path) {
            if path.is_dir() {
                for entry in fs::read_dir(path).unwrap() {
                    check(&entry.unwrap().path());
                }
            } else if path.extension().is_some_and(|ext| ext == "rs") {
                if let Some(name) = host_call(&fs::read_to_string(path).unwrap()) {
                    panic!("{} calls host {name}, use crate::detmath", path.display());
                }
            }
        }
        let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        for name in [
            "device.rs",
            "device",
            "osdi/bsim4_soa.rs",
            "osdi/mismatch.rs",
            "osdi.rs",
            "circuit.rs",
            "circuit/capacitance.rs",
            "waveform.rs",
            "lti.rs",
            "expr.rs",
            "expr/numbers.rs",
            "netlist.rs",
            "netlist/mos1.rs",
            "netlist/hierarchy/expansion.rs",
            "noise.rs",
            "noise_adjoint.rs",
            "vams/rng.rs",
            "aging.rs",
            "aging_adjoint.rs",
            "adjoint/noise.rs",
            "sens/noise.rs",
            "batched_mc.rs",
            "trannoise_adjoint.rs",
            "tline.rs",
            "hb/drive.rs",
            "hb/pnoise.rs",
            "guard.rs",
            "dc_root.rs",
            "passive/mod.rs",
            "passive/rlgc.rs",
            "passive/rlgc/cascade.rs",
            "passive/rlgc/modal.rs",
            "passive/rlgc/minors.rs",
            "passive/transient.rs",
            "passive/segmented.rs",
            "passive/step.rs",
            "passive/lumped.rs",
            "passive/noise.rs",
            "bjt_adjoint.rs",
            "ccc/vx_driver.rs",
            "integrate.rs",
            "dc.rs",
        ] {
            check(&src.join(name));
        }
    }
}
