//! Native device assembly. All descriptor indices are resolved before Newton.
#[path = "osdi/bsim4_soa.rs"]
pub(crate) mod bsim4_soa;
#[path = "osdi/fused.rs"]
mod fused;
pub(super) use fused::Fused;
#[path = "osdi/mismatch.rs"]
mod mismatch;
pub use mismatch::{PelgromMismatch, PelgromParameter};
#[path = "osdi/scatter.rs"]
mod scatter;
#[path = "osdi/shadow.rs"]
mod shadow;
#[path = "osdi/tape.rs"]
mod tape;
#[path = "osdi/vx.rs"]
mod vx;
// Keep the adjoint's jump replay inside the circuit module so it can use
// the forward solver's private workspace and derivative stamps.
#[path = "adjoint/startup.rs"]
mod startup;
use super::*;
use crate::detmath;
use crate::integrate::{BypassSnapshot, NativeImage};
use crate::linear::{
    all_finite, parallel_indexed_jobs, parallel_jobs, sticky_jobs, workers_for, CHUNK_CSC,
    CHUNK_ROWS,
};
use crate::tral::{Anchor, Baseline, Gauge};
use bsim4_soa::{Input as Bsim4Input, Lane8, Params as Bsim4Params, SimdF64, Tile as Bsim4Tile};
use std::sync::atomic::{AtomicU64, Ordering};
use std::{
    collections::HashMap,
    path::{Path, PathBuf},
    sync::{Mutex, OnceLock},
    time::Duration,
};
use zams_osdi::{
    abi, mos::BSIM3V32, MappedStamp, OsdiArena, OsdiLibrary, ParamScope, Purity, PurityReport,
    QualificationCache,
};

fn bsim4_preset(mode: zams_api::AdapterMode) -> u32 {
    use zams_api::AdapterMode;
    match mode {
        AdapterMode::Off => 0,
        AdapterMode::Ax => abi::EVAL_BYPASS_AX,
        AdapterMode::Mx | AdapterMode::Vx => abi::EVAL_BYPASS_MX,
    }
}

fn stamp_flags(mode: EvalMode, preset: u32, exact: bool, retry: bool) -> u32 {
    let analysis = match mode.analysis {
        Analysis::Ac => abi::ANALYSIS_AC,
        Analysis::Noise => abi::ANALYSIS_NOISE,
        Analysis::Tran if !exact && !retry && !mode.init => abi::ANALYSIS_TRAN | preset,
        Analysis::Tran => abi::ANALYSIS_TRAN,
        Analysis::Dc | Analysis::SourceStep(_) => abi::ANALYSIS_DC | abi::ANALYSIS_STATIC,
    };
    analysis
        | if mode.limit { abi::ENABLE_LIM } else { 0 }
        | if mode.init { abi::INIT_LIM } else { 0 }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Bsim {
    Bsim3,
    Bsim4,
}

fn version<T>(inputs: &[(String, T)]) -> Option<&T> {
    inputs
        .iter()
        .rev()
        .find(|(k, _)| k.eq_ignore_ascii_case("version"))
        .map(|(_, v)| v)
}

// Numeric BSIM releases concatenate minor and patch digits (4.6.5 -> 4.65).
// Keep dotted releases intact and pass the original inputs to loaded descriptors.
fn check_bsim4_version(
    params: &[(String, f64)],
    strings: &[(String, String)],
    libraries: &Libraries,
) -> Result<()> {
    let numeric;
    let release = if let Some(text) = version(strings) {
        let text = text.trim();
        // SKY130A writes numeric releases as strings such as 4.500000e+0.
        // Normalize only supported exponent forms, leaving dotted releases intact.
        match text.parse::<f64>() {
            Ok(value) if text.contains(['e', 'E']) && (4.5..4.9).contains(&value) => {
                numeric = value.to_string();
                &numeric
            }
            _ => text,
        }
    } else if let Some(value) = version(params) {
        numeric = format!("{value:?}");
        &numeric
    } else {
        return Ok(());
    };
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let mut parts = release.split('.');
    let minor = match (parts.next(), parts.next(), parts.next(), parts.next()) {
        (Some("4"), None, None, None) => Some(b'0'),
        (Some("4"), Some(v), None, None) if digits(v) => Some(v.as_bytes()[0]),
        (Some("4"), Some(v), Some(patch), None) if v.len() == 1 && digits(v) && digits(patch) => {
            Some(v.as_bytes()[0])
        }
        _ => None,
    };
    let Some(minor @ b'0'..=b'8') = minor else {
        return Err(error(format!(
            "unsupported BSIM4 version={release}, expected 4.0 through 4.8.x"
        )));
    };
    if minor != b'8'
        && libraries
            .warned_bsim4
            .lock()
            .unwrap()
            .insert(release.to_owned())
    {
        let _ = writeln!(
            std::io::stderr(),
            "warning: BSIM4 version={release} evaluated with 4.8.3 equations"
        );
    }
    Ok(())
}

impl Bsim {
    pub(crate) fn from_card(kind: &str, params: &[(String, f64)]) -> Option<Self> {
        match kind {
            "nmos" | "pmos" => match params
                .iter()
                .rev()
                .find(|(k, _)| k.eq_ignore_ascii_case("level"))?
                .1
            {
                8. | 49. | 53. => Some(Self::Bsim3),
                14. | 54. => Some(Self::Bsim4),
                _ => None,
            },
            _ if zams_osdi::mos::is_bsim4(kind) => Some(Self::Bsim4),
            _ if zams_osdi::mos::is_bsim3(kind) => Some(Self::Bsim3),
            _ => None,
        }
    }

    fn check_terminals(self, terminals: &[Node]) -> Result<()> {
        if terminals.len() != 4 {
            let name = if self == Self::Bsim3 {
                "BSIM3"
            } else {
                "BSIM4"
            };
            return Err(error(format!("{name} requires D, G, S, B terminals")));
        }
        Ok(())
    }

    fn descriptor<'a>(
        self,
        kind: &'a str,
        params: &[(String, f64)],
        strings: &[(String, String)],
        libraries: &Libraries,
    ) -> Result<&'a str> {
        let available = |name: &str| libraries.find_model(name).is_some();
        if self == Self::Bsim3 {
            if zams_osdi::mos::bsim3_revision(kind, params, strings).map_err(error)?
                == zams_osdi::mos::Bsim3Revision::V32
            {
                return available(BSIM3V32)
                    .then_some(BSIM3V32)
                    .ok_or_else(|| error("MODEL_UNAVAILABLE: unknown OSDI model bsim3v32"));
            }
        } else {
            check_bsim4_version(params, strings, libraries)?;
        }
        if !matches!(kind, "nmos" | "pmos") && available(kind) {
            return Ok(kind);
        }
        Ok(match self {
            Self::Bsim3 if matches!(kind, "nmos" | "pmos" | "bsim3" | "bsim3v3") => {
                zams_osdi::mos::BSIM3_DESCRIPTORS
                    .iter()
                    .copied()
                    .find(|&name| name != BSIM3V32 && available(name))
                    .unwrap_or("bsim3v3")
            }
            Self::Bsim4 if matches!(kind, "nmos" | "pmos" | "bsim4") => {
                if available("bsim4_ecl") {
                    "bsim4_ecl"
                } else {
                    "bsim4va"
                }
            }
            _ => kind,
        })
    }
}

const FATAL_PREFIX: &str = "OSDI fatal:";

// The pinned PSP103VA electrical network uses branch voltages. NOI and flow(NOII) are absolute.
const PSP103_FLOATING_NODES: &[&str] =
    &["D", "G", "S", "B", "GP", "SI", "DI", "BP", "BI", "BS", "BD"];

pub(crate) fn is_fatal_osdi_error(error: &crate::api::AmsError) -> bool {
    matches!(error, crate::api::AmsError::ProtocolViolation(msg) if msg.starts_with(FATAL_PREFIX))
}

pub(crate) fn native_error(e: zams_osdi::OsdiError) -> crate::api::AmsError {
    match e {
        zams_osdi::OsdiError::NoiseDensity(msg) => crate::api::AmsError::NoiseUnresolved(msg),
        zams_osdi::OsdiError::EvalFailed { .. } => error(format!("{FATAL_PREFIX} {e}")),
        zams_osdi::OsdiError::FatalMessage(msg) => error(format!("{FATAL_PREFIX} {msg}")),
        _ => error(format!("OSDI: {e}")),
    }
}

#[derive(Default)]
pub(super) struct Libraries {
    native_bsim4: NativeBsim4,
    pub(super) bsim4_batches: Vec<Arc<Bsim4Device>>,
    warned_bsim4: Mutex<std::collections::BTreeSet<String>>,
    pub(super) last_instance: Option<InstanceBinding>,
    regroup: bool,
    bypass: Option<bool>,
    experimental_anchor: Option<bool>,
    tral_local_wake: Option<bool>,
    loaded: Vec<LoadedLibrary>,
    pub(super) recipes: Vec<(ArenaRecipe, PurityReport)>,
    instance_pool: InstancePool,
    certificates: Arc<QualificationCache>,
    models: ModelCards,
}

// The deck reader binds internal ICs and sensitivity parameters immediately
// after each M/N card. Only a descriptor-backed instance owns an arena.
pub(super) enum InstanceBinding {
    Osdi(usize),
    NativeBsim4([Option<Node>; 5]),
}

struct LoadedLibrary {
    library: Arc<OsdiLibrary>,
    verified_bsim4: bool,
}

// Keep a single replayable copy of a model card for worker clones and fingerprints.
#[derive(Clone, Ord, PartialOrd, PartialEq, Eq)]
pub(super) struct ModelInputs {
    pub(super) numeric: Vec<(String, u64)>,
    pub(super) strings: Vec<(String, String)>,
}

// Per-build binding of a deck model. Instance selectors may specialize
// its inputs, but never change the base card or another instance.
pub(crate) enum PreparedModel {
    Loaded(LoadedModel),
    NativeBsim4 {
        descriptor: String,
        numeric: Vec<(String, f64)>,
        tnom_c: Option<f64>,
    },
}

pub(crate) struct LoadedModel {
    slab: Option<zams_osdi::InstanceSlab>,
    library: Arc<OsdiLibrary>,
    verified_bsim4: bool,
    model: Arc<str>,
    bsim: Option<(Bsim, [usize; 4])>,
    inputs: Arc<ModelInputs>,
    tnom_c: Option<f64>,
}

impl PreparedModel {
    pub(crate) fn reserve_instances(&mut self, count: usize) -> Result<()> {
        if let Self::Loaded(card) = self {
            card.slab = Some(
                zams_osdi::InstanceSlab::new(&card.library, &card.model, count)
                    .map_err(native_error)?,
            );
        }
        Ok(())
    }
}

// Built-in cards never own a foreign descriptor, template, or limiter image.
// Allocate their private unknowns in deck order, then pack the final (possibly
// short) group once, when the builder knows the complete circuit.
#[derive(Default)]
struct NativeBsim4 {
    force: bool,
    pending: Vec<Bsim4Instance>,
    counts: Option<Arc<[AtomicU64; 2]>>,
}

struct Bsim4Instance {
    name: String,
    params: Bsim4Params<f64>,
    rows: [Node; 9],
    fingerprint: u64,
    insulated_gate: bool,
}

fn missing_bsim4(descriptor: &str, key: Option<&str>) -> crate::api::AmsError {
    let detail = key.map_or_else(String::new, |key| format!(" (unsupported input {key})"));
    error(format!(
        "unknown OSDI model {descriptor}: unsupported built-in BSIM4 card, load bsim4_ecl.osdi{detail}"
    ))
}

impl CircuitBuilder {
    pub(crate) fn model_descriptor<'a>(
        &self,
        card: &'a crate::ModelCard,
    ) -> Result<Option<(&OsdiLibrary, &'a str)>> {
        let kind = card.model_type.as_str();
        let name = if let Some(family) = Bsim::from_card(kind, &card.numeric) {
            family.descriptor(kind, &card.numeric, &card.strings, &self.libraries)?
        } else {
            zams_osdi::spice_descriptor_alias(kind, &card.numeric, |name| {
                self.libraries.find_model(name).is_some()
            })
            .unwrap_or(kind)
        };
        Ok(self
            .libraries
            .find_model(name)
            .map(|loaded| (loaded.library.as_ref(), name)))
    }

    /// Force the built-in quasi-static BSIM4 evaluator for subsequent BSIM4
    /// cards, even when a descriptor has been loaded. The default prefers
    /// loaded descriptors. Unsupported cards require explicit OSDI setup.
    pub fn set_native_bsim4(&mut self, enabled: bool) {
        self.libraries.native_bsim4.force = enabled;
    }

    /// Zero-bias threshold magnitudes in built-in BSIM4 assembly order,
    /// after geometry binning and instance shifts, before tile packing.
    pub fn native_bsim4_thresholds(&self) -> Vec<f64> {
        self.libraries
            .native_bsim4
            .pending
            .iter()
            .map(|d| d.params.threshold())
            .collect()
    }

    /// Observe full and residual-only tile evaluations, respectively. Counts
    /// include worker clones of this build and never enter the numerical state.
    pub fn track_native_bsim4(&mut self) -> impl Fn() -> (u64, u64) {
        let counters = self
            .libraries
            .native_bsim4
            .counts
            .get_or_insert_default()
            .clone();
        move || {
            (
                counters[0].load(Ordering::Relaxed),
                counters[1].load(Ordering::Relaxed),
            )
        }
    }

    fn add_native_bsim4(
        &mut self,
        descriptor: &str,
        model: &[(String, f64)],
        mut instance: Vec<(String, f64)>,
        terminals: &[Node],
        (temp_c, tnom_c): (f64, Option<f64>),
        path: Option<&str>,
    ) -> Result<()> {
        Bsim::Bsim4.check_terminals(terminals)?;
        if terminals
            .iter()
            .any(|&n| n != GROUND && n.0 >= self.init.len())
        {
            return Err(error("unknown OSDI terminal"));
        }
        // Keep the two scopes separate. In particular an instance selector
        // must never hide an unsupported selector on the model.
        let (temp, delta) = zams_osdi::mos::take_bsim_temperature_inputs(&mut instance);
        let temp_c = temp.unwrap_or(temp_c + delta);
        let params =
            bsim4_soa::checked_params(model, &instance, temp_c, tnom_c).map_err(|reason| {
                match reason {
                    bsim4_soa::CardError::Unsupported => missing_bsim4(descriptor, None),
                    bsim4_soa::CardError::UnsupportedInput(key) => {
                        missing_bsim4(descriptor, Some(&key))
                    }
                    bsim4_soa::CardError::Invalid(key, value) => error(format!(
                        "unsupported built-in BSIM4 card: invalid effective {key}={value}"
                    )),
                }
            })?;
        let mut digest = crate::fingerprint::Digest::new();
        digest.numbers(&[temp_c]);
        digest.word(tnom_c.map_or(u64::MAX, f64::to_bits));
        for scope in [model, &instance] {
            digest.word(scope.len() as u64);
            for (key, value) in scope {
                digest.bytes(key.as_bytes());
                digest.word(value.to_bits());
            }
        }
        let private = params
            .private_rows()
            .map(|active| active.then(|| self.private_node()));
        let [d, g, s, b] = [terminals[0], terminals[1], terminals[2], terminals[3]];
        let [di, si, bi, sb, db] = private;
        // A stiff access resistor can hold D' or S' within VNTOL of
        // ground while the net terminal charge crosses zero. Give the
        // Gear charge stencil a local absolute scale on those rows only.
        for node in [di, si].into_iter().flatten() {
            self.charge_atol(node, params.access_charge_atol(self.newton_tolerances()[2]));
        }
        let rows = [
            d,
            g,
            s,
            b,
            di.unwrap_or(d),
            si.unwrap_or(s),
            bi.unwrap_or(b),
            sb.unwrap_or(b),
            db.unwrap_or(b),
        ];
        // Classify with the adapter's rule and its instance precedence. Card
        // admission is a separate policy, which may widen on its own.
        let insulated_gate =
            super::charge_closure::insulated_bsim_gate(Bsim::Bsim4, |key| {
                [&instance[..], model]
                    .iter()
                    .find_map(|scope| {
                        let mut entries = scope.iter().rev();
                        entries.find(|(k, _)| k.eq_ignore_ascii_case(key))
                    })
                    .map_or(0., |(_, v)| *v)
            });
        self.libraries.native_bsim4.pending.push(Bsim4Instance {
            name: path.unwrap_or(descriptor).to_owned(),
            params,
            rows,
            fingerprint: digest.0,
            insulated_gate,
        });
        self.libraries.last_instance = Some(InstanceBinding::NativeBsim4(private));
        Ok(())
    }

    fn bind_native_bsim4(&mut self) {
        let pending = std::mem::take(&mut self.libraries.native_bsim4.pending);
        let gmin = self.gmin.unwrap_or(Self::DEFAULT_GMIN);
        for group in pending.chunks(Lane8::WIDTH) {
            let batch = Arc::new(Bsim4Device::new(
                group,
                gmin,
                self.libraries.native_bsim4.counts.clone(),
            ));
            // Keep the solver's lane order and checkpoint layout. Public pins
            // can follow private rows from earlier lanes and may be shared.
            let mut ports: Vec<_> = batch
                .lanes
                .iter()
                .flat_map(|lane| &lane[..4])
                .copied()
                .collect();
            ports.sort_unstable();
            ports.dedup();
            let index = self.register_device(None, batch.clone(), true);
            self.libraries.bsim4_batches.push(batch);
            if ports.len() >= 2 {
                let names = group
                    .iter()
                    .map(|d| d.name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ");
                self.charge_devices.push((names, index, ports.into()));
            }
        }
    }
}

pub(super) struct Bsim4Device {
    nodes: Vec<Node>,
    lanes: Vec<[usize; 9]>,
    insulated_gates: Vec<bool>,
    sparse_slots: Option<Vec<usize>>,
    resist: Vec<bool>,
    charge: Vec<bool>,
    gmin: f64,
    fingerprint: u64,
    counts: Option<Arc<[AtomicU64; 2]>>,
    // DeviceEval is shared by independent worker circuits. Only scratch
    // storage is shared. No evaluation depends on a previous worker's bias.
    scratch: Mutex<Bsim4Scratch>,
}

struct Bsim4Scratch {
    tile: Bsim4Tile<Lane8>,
    unlimited: bool,
}

impl std::fmt::Debug for Bsim4Device {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Bsim4Device")
            .field("nodes", &self.nodes)
            .finish_non_exhaustive()
    }
}

impl Circuit {
    pub(super) fn bsim4_terminal_count(&self) -> usize {
        self.core.bsim4_batches.iter().map(|b| b.lanes.len()).sum()
    }

    pub(super) fn bsim4_pin_stamp(
        &self,
        mut index: usize,
        x: &[f64],
        rates: Option<&[f64]>,
    ) -> Result<Vec<[f64; 3]>> {
        for batch in &self.core.bsim4_batches {
            if index < batch.lanes.len() {
                let inputs = batch.inputs(|i| voltage(x, batch.nodes[i]));
                let mut scratch = batch.scratch.lock().unwrap();
                scratch.unlimited = false;
                if rates.is_some() {
                    scratch.tile.eval_batch(&inputs[..batch.lanes.len()]);
                } else {
                    scratch
                        .tile
                        .eval_residual_batch(&inputs[..batch.lanes.len()]);
                }
                let tile = &scratch.tile;
                return Ok((0..4)
                    .map(|p| {
                        let rate = rates.map_or(0., |dx| {
                            tile.c[p]
                                .iter()
                                .zip(batch.lanes[index])
                                .map(|(cap, i)| cap.lane(index) * voltage(dx, batch.nodes[i]))
                                .sum()
                        });
                        [
                            tile.current[p].lane(index),
                            tile.charge[p].lane(index),
                            rate,
                        ]
                    })
                    .collect());
            }
            index -= batch.lanes.len();
        }
        Err(error("unknown built-in BSIM4 instance"))
    }

    /// Signed currents into D, G, S and B in built-in BSIM4 assembly order.
    /// Sample the converged bias before scattering shared or grounded pins.
    pub fn builtin_bsim4_currents<'a>(
        &'a self,
        x: &'a [f64],
    ) -> Result<impl Iterator<Item = [f64; 4]> + 'a> {
        if x.len() != self.core.init.len() {
            return Err(error("BSIM4 bias has the wrong dimension"));
        }
        Ok(self.core.bsim4_batches.iter().flat_map(move |batch| {
            let inputs = batch.inputs(|i| voltage(x, batch.nodes[i]));
            let mut scratch = batch.scratch.lock().unwrap();
            scratch.unlimited = false;
            let count = batch.lanes.len();
            scratch.tile.eval_residual_batch(&inputs[..count]);
            // The evaluator already folds inactive private rows into the pins.
            let pins = [0, 1, 2, 3].map(|pin| scratch.tile.current[pin]);
            (0..count).map(move |lane| pins.map(|pin| pin.lane(lane)))
        }))
    }
}

impl Bsim4Device {
    #[cfg(test)]
    pub(super) fn lane_nodes(&self) -> impl Iterator<Item = [Node; 9]> + '_ {
        self.lanes.iter().map(|lane| lane.map(|i| self.nodes[i]))
    }

    // Add each private drain/source KCL to its external terminal once.
    // Ground has no KCL row, so its private node keeps its own residual.
    pub(super) fn sum_access_kcl(&self, residual: &mut [f64]) {
        for &[d, _, s, _, di, si, ..] in &self.lanes {
            for (pin, inner) in [(d, di), (s, si)] {
                let terminal = self.nodes[pin];
                if pin != inner && terminal != GROUND {
                    residual[terminal.0] += std::mem::take(&mut residual[self.nodes[inner].0]);
                }
            }
        }
    }

    fn new(group: &[Bsim4Instance], gmin: f64, counts: Option<Arc<[AtomicU64; 2]>>) -> Self {
        let mut nodes = Vec::new();
        let mut params = Vec::with_capacity(group.len());
        let mut digest = crate::fingerprint::Digest::new();
        digest.bytes(b"BSIM4.8.3 Lane8");
        digest.word(gmin.to_bits());
        let mut lanes = Vec::with_capacity(group.len());
        for device in group {
            digest.word(device.fingerprint);
            digest.nodes(&device.rows);
            params.push(device.params);
            lanes.push(device.rows.map(|node| {
                nodes.iter().position(|&n| n == node).unwrap_or_else(|| {
                    nodes.push(node);
                    nodes.len() - 1
                })
            }));
        }
        // Structural charge edges belong to individual devices, even when
        // unrelated circuits share a SIMD tile. Access resistors store no Q.
        let n = nodes.len();
        let mut resist = vec![false; n * n];
        let mut charge = vec![false; n * n];
        // Scatter adds even structural zeros. Both Jacobians stay within
        // each lane's Cartesian product, including the tied return plate.
        // Mark local slots after aliasing private rows and shared terminals.
        let mut touched = vec![false; n * n];
        for rows in &lanes {
            for &row in rows {
                for &col in rows {
                    touched[row * n + col] = true;
                }
            }
        }
        // Contiguous fills beat indexed stores on short tiles. Keep the
        // index list only when we can skip more than 3/4 of each matrix.
        let used = touched.iter().filter(|&&slot| slot).count();
        let sparse_slots = (4 * used < n * n).then(|| {
            touched
                .iter()
                .enumerate()
                .filter_map(|(i, &used)| used.then_some(i))
                .collect()
        });
        for &[d, g, s, b, di, si, bi, sb, db] in &lanes {
            for row in [di, si, bi] {
                for col in [di, g, si, bi] {
                    resist[row * n + col] = true;
                }
            }
            for row in [di, g, si, bi] {
                for col in [di, g, si, bi] {
                    charge[row * n + col] = true;
                }
            }
            for (a, b) in [
                (d, di),
                (s, si),
                (b, bi),
                (b, sb),
                (b, db),
                (bi, sb),
                (bi, db),
                (si, sb),
                (di, db),
            ] {
                for i in [a, b] {
                    for j in [a, b] {
                        resist[i * n + j] = true;
                    }
                }
            }
            for (a, b) in [(si, sb), (di, db)] {
                for i in [a, b] {
                    for j in [a, b] {
                        charge[i * n + j] = true;
                    }
                }
            }
        }
        Self {
            nodes,
            lanes,
            insulated_gates: group.iter().map(|d| d.insulated_gate).collect(),
            sparse_slots,
            resist,
            charge,
            gmin,
            fingerprint: digest.0,
            counts,
            scratch: Mutex::new(Bsim4Scratch {
                tile: Bsim4Tile::new(&params),
                unlimited: false,
            }),
        }
    }

    fn inputs(&self, read: impl Fn(usize) -> f64) -> [Bsim4Input; 8] {
        let mut inputs = [Bsim4Input {
            v: [0.; 9],
            gmin: self.gmin,
            prev: [0.; 12],
            limit: false,
            init: false,
        }; 8];
        for (input, lane) in inputs.iter_mut().zip(&self.lanes) {
            input.v = lane.map(&read);
        }
        inputs
    }

    fn residual(&self, tile: &mut Bsim4Tile, inputs: &[Bsim4Input]) {
        tile.eval_residual_batch(inputs);
        if let Some(counts) = &self.counts {
            counts[1].fetch_add(1, Ordering::Relaxed);
        }
    }
}

impl DeviceEval for Bsim4Device {
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn insulated_gate(&self, pin: Node) -> bool {
        // A shared gate loses insulation if any lane also uses it as D, S,
        // B or a private row, including aliases within the same transistor,
        // or if any transistor it drives has gate current, resistance or NQS.
        let mut gate = false;
        for (lane, &insulated) in self.lanes.iter().zip(&self.insulated_gates) {
            if self.nodes[lane[0]] == pin || lane[2..].iter().any(|&i| self.nodes[i] == pin) {
                return false;
            }
            if self.nodes[lane[1]] == pin {
                if !insulated {
                    return false;
                }
                gate = true;
            }
        }
        gate && pin != GROUND
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        Some(self.fingerprint)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn packs_instances(&self) -> bool {
        true
    }
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        self.resist[row * self.nodes.len() + col]
    }
    fn charge_entry(&self, row: usize, col: usize) -> bool {
        self.charge[row * self.nodes.len() + col]
    }
    fn check_sensitivity(&self) -> Result<()> {
        Err(error(
            "BSIM4 parameter sensitivities require bsim4_ecl.osdi",
        ))
    }
    fn check_ac_sensitivity(&self) -> Result<()> {
        self.check_sensitivity()
    }
    fn check_paired_ac_mismatch(&self) -> Result<()> {
        // The built-in stamp supports AC sweeps without parameter partials.
        Ok(())
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Err(error("BSIM4 noise requires bsim4_ecl.osdi"))
    }

    fn clear_stamp(&self, out: &mut LocalStamp) {
        let LocalStamp {
            f,
            q,
            jf,
            jq,
            dq_dt,
        } = out;
        let n = self.nodes.len();
        if f.len() != n || q.len() != n || jf.len() != n * n || jq.len() != n * n {
            out.clear(n);
            return;
        }
        dq_dt.clear();
        f.fill(0.);
        q.fill(0.);
        if let Some(slots) = &self.sparse_slots {
            for &slot in slots {
                jf[slot] = 0.;
                jq[slot] = 0.;
            }
        } else {
            jf.fill(0.);
            jq.fill(0.);
        }
    }

    fn evaluate(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> crate::EvalFlags {
        let mut scratch = self.scratch.lock().unwrap();
        let init = point.enable_lim && point.init_lim;
        scratch.unlimited = !init;
        let tile = &mut scratch.tile;
        if init {
            let mut inputs = self.inputs(|i| point.x[i]);
            let inputs = &mut inputs[..self.lanes.len()];
            for input in &mut *inputs {
                input.init = true;
                input.limit = true;
            }
            tile.eval_batch(inputs);
        } else {
            tile.eval_batch_unlim(point.x, &self.lanes, self.gmin);
        }
        if let Some(counts) = &self.counts {
            counts[0].fetch_add(1, Ordering::Relaxed);
        }
        let n = self.nodes.len();
        for (i, rows) in self.lanes.iter().enumerate() {
            // With gate and intrinsic bulk tied, their large opposite
            // charges can bury the entire off-state channel charge. Stamp
            // the other plates against that common terminal, per instance,
            // before accumulating unrelated devices in the SIMD tile.
            let common = rows[1];
            let tied = common == rows[6];
            for (r, &row) in rows.iter().enumerate() {
                out.f[row] += tile.current[r].lane(i) - tile.lr[r].lane(i);
                let return_plate = tied && row == common;
                if !return_plate {
                    let q = tile.charge[r].lane(i) - tile.lq[r].lane(i);
                    out.q[row] += q;
                    if tied {
                        out.q[common] -= q;
                    }
                }
                for (c, &col) in rows.iter().enumerate() {
                    out.jf[row * n + col] += tile.g[r][c].lane(i);
                    if !return_plate {
                        let cap = tile.c[r][c].lane(i);
                        out.jq[row * n + col] += cap;
                        if tied {
                            out.jq[common * n + col] -= cap;
                        }
                    }
                }
            }
        }
        crate::EvalFlags {
            limited: Lane8::any(tile.limited),
            bound_step: None,
        }
    }

    // Newton supplies both endpoints to built-in junction limiters. Evaluate
    // the proposed step without derivatives, reconstructing the previous
    // bias on a rejected step or after a concurrent worker used the scratch.
    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        if old.iter().zip(new).all(|(a, b)| (a - b).abs() < 0.01) {
            return 1.;
        }
        let mut scratch = self.scratch.lock().unwrap();
        let unlimited = std::mem::take(&mut scratch.unlimited);
        let tile = &mut scratch.tile;
        let count = self.lanes.len();
        let mut inputs = self.inputs(|i| old[i]);
        let inputs = &mut inputs[..count];
        if !unlimited
            || inputs.iter().enumerate().any(|(i, input)| {
                input
                    .v
                    .iter()
                    .zip(&tile.v)
                    .any(|(x, v)| x.to_bits() != v.lane(i).to_bits())
            })
        {
            self.residual(tile, inputs);
        }
        for (i, input) in inputs.iter_mut().enumerate() {
            input.prev = tile.next.map(|v| v.lane(i));
            input.v = self.lanes[i].map(|j| new[j]);
            input.limit = true;
        }
        self.residual(tile, inputs);
        if Lane8::any(tile.limited)
            || tile
                .current
                .iter()
                .chain(&tile.charge)
                .any(|v| v.0[..count].iter().any(|x| !x.is_finite()))
        {
            0.5
        } else {
            1.
        }
    }
}

// A configured native model has a narrower key than an instance certificate.
// Its template owns the library, keeping this handle identity live.
#[derive(Ord, PartialOrd, Eq, PartialEq)]
struct ModelCard {
    library: usize,
    descriptor: String,
    inputs: Arc<ModelInputs>,
    tnom_c: Option<u64>,
    gmin: u64,
    sim_tolerances: [u64; 5],
}

const MAX_LIBRARY_PATHS: usize = 64;
// Per DeckModelCache, including all builders that share it. Keep the
// first cards and build further distinct tuples without retaining them.
const MAX_MODEL_CARDS: usize = 1024;

type ModelCards = Arc<std::sync::Mutex<BTreeMap<ModelCard, zams_osdi::InstanceTemplate>>>;

// Builder-local indices. Only the shared lists survive circuit assembly.
// IDs follow first use in deck order, independent of the hash seed.
#[derive(Default)]
struct InternTable<K, V> {
    ids: HashMap<K, u32>,
    values: Vec<V>,
}

impl<K: Eq + std::hash::Hash, V> InternTable<K, V> {
    fn intern(&mut self, key: K, build: impl FnOnce(&K) -> V) -> Result<u32> {
        use std::collections::hash_map::Entry;
        match self.ids.entry(key) {
            Entry::Occupied(entry) => Ok(*entry.get()),
            Entry::Vacant(entry) => {
                let id = u32::try_from(self.values.len())
                    .map_err(|_| error("too many distinct OSDI instance inputs"))?;
                self.values.push(build(entry.key()));
                entry.insert(id);
                Ok(id)
            }
        }
    }
}

#[derive(Default)]
struct InstancePool {
    symbols: InternTable<Arc<str>, Arc<str>>,
    numeric: InternTable<Vec<(u32, u64)>, NumericInputs>,
    strings: InternTable<Vec<(u32, u32)>, StringInputs>,
}

impl InstancePool {
    fn symbol(&mut self, text: &str) -> Result<u32> {
        if let Some(&id) = self.symbols.ids.get(text) {
            return Ok(id);
        }
        self.symbols.intern(text.into(), Arc::clone)
    }

    // Preserve every assignment, including aliases and repeated names. A
    // stencil searches backwards and setup replays the list forwards.
    fn numeric(&mut self, inputs: &[(String, f64)]) -> Result<NumericInputs> {
        let key = inputs
            .iter()
            .map(|(name, v)| Ok((self.symbol(name)?, v.to_bits())))
            .collect::<Result<Vec<_>>>()?;
        let symbols = &self.symbols.values;
        let id = self.numeric.intern(key, |key| {
            key.iter()
                .map(|&(k, bits)| (symbols[k as usize].clone(), f64::from_bits(bits)))
                .collect()
        })?;
        Ok(self.numeric.values[id as usize].clone())
    }

    fn strings(&mut self, inputs: &[(String, String)]) -> Result<StringInputs> {
        let key = inputs
            .iter()
            .map(|(name, v)| Ok((self.symbol(name)?, self.symbol(v)?)))
            .collect::<Result<Vec<_>>>()?;
        let symbols = &self.symbols.values;
        let id = self.strings.intern(key, |key| {
            key.iter()
                .map(|&(k, v)| (symbols[k as usize].clone(), symbols[v as usize].clone()))
                .collect()
        })?;
        Ok(self.strings.values[id as usize].clone())
    }
}

#[derive(Clone, Default)]
pub(super) struct InstanceList<T, View = ()> {
    entries: Arc<Vec<(Arc<str>, T)>>,
    view: View,
}

type NumericInputs = InstanceList<f64, Arc<OnceLock<Vec<(String, f64)>>>>;
type StringInputs = InstanceList<Arc<str>>;

impl<T, View: Default> FromIterator<(Arc<str>, T)> for InstanceList<T, View> {
    fn from_iter<I: IntoIterator<Item = (Arc<str>, T)>>(iter: I) -> Self {
        Self {
            entries: Arc::new(iter.into_iter().collect()),
            view: View::default(),
        }
    }
}

// Setup and fingerprints borrow the interned entries directly.
impl<'a, T, View> IntoIterator for &'a InstanceList<T, View> {
    type Item = &'a (Arc<str>, T);
    type IntoIter = std::slice::Iter<'a, (Arc<str>, T)>;

    fn into_iter(self) -> Self::IntoIter {
        self.entries.iter()
    }
}

impl<T, View> InstanceList<T, View> {
    pub(super) fn len(&self) -> usize {
        self.entries.len()
    }

    pub(super) fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}

impl std::ops::Deref for StringInputs {
    type Target = [(Arc<str>, Arc<str>)];
    fn deref(&self) -> &Self::Target {
        &self.entries
    }
}

// The BSIM4 and planar selectors accept String slices, as does the sweep
// comparison. Materialize one read-only view per distinct list on demand.
impl std::ops::Deref for NumericInputs {
    type Target = [(String, f64)];
    fn deref(&self) -> &Self::Target {
        self.view.get_or_init(|| {
            self.entries
                .iter()
                .map(|(k, v)| (k.to_string(), *v))
                .collect()
        })
    }
}

impl NumericInputs {
    pub(super) fn make_mut(&mut self) -> &mut Vec<(Arc<str>, f64)> {
        self.view = Arc::default();
        Arc::make_mut(&mut self.entries)
    }
}

/// Reapply the original card through native setup so all pointer slots bind to
/// this worker's storage. Never copy a live model or instance byte block.
#[derive(Clone)]
pub(super) struct ArenaRecipe {
    env: &'static zams_api::ZamsEnv,
    bypass: bool,
    experimental_anchor: bool,
    verified_bsim4: bool,
    tral_local_wake: bool,
    certificates: Arc<QualificationCache>,
    pub(super) configured: Option<zams_osdi::InstanceTemplate>,
    pub(super) common_mode: Option<Vec<String>>,
    pub(super) library: Arc<OsdiLibrary>,
    pub(super) model: Arc<str>,
    pub(super) inputs: Arc<ModelInputs>,
    pub(super) entity_seed: u32,
    pub(super) instance: NumericInputs,
    pub(super) instance_strings: StringInputs,
    pub(super) terminals: Arc<[u32]>,
    pub(super) first: u32,
    pub(super) temp_c: f64,
    pub(super) tnom_c: Option<f64>,
    pub(super) gmin: f64,
    pub(super) sim_tolerances: [f64; 5],
}
impl std::fmt::Debug for ArenaRecipe {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ArenaRecipe")
            .field("model", &self.model)
            .finish_non_exhaustive()
    }
}
// Fixed-width FNV-1a over the qualified, case-folded SPICE path.
fn instance_seed(path: &str) -> u32 {
    path.bytes().fold(0x811c9dc5, |hash, byte| {
        (hash ^ u32::from(byte.to_ascii_lowercase())).wrapping_mul(0x01000193)
    })
}

// Keep the assembled rows first, then each device's local storage rows in
// scatter order. Shared thermal pins accumulate in registration order.
pub(super) fn heat_capacities(
    arenas: &mut [OsdiArena],
    initial: &[f64],
    die: &super::thermal::Die,
) -> Result<Vec<f64>> {
    let mut capacity = Vec::new();
    let mut start = initial.len();
    for arena in arenas {
        let end = start + arena.active_nodes();
        if arena.scatter().slot_class.contains(&SlotClass::Thermal) {
            capacity.resize(end, 0.);
            thermal_capacities(arena, initial, &mut capacity[start..])?;
            for (slot, &row) in arena.scatter().local_to_external.iter().enumerate() {
                if arena.scatter().slot_class[slot] == SlotClass::Thermal {
                    capacity[row as usize] += capacity[start + slot];
                }
            }
        }
        start = end;
    }
    if !die.nodes.is_empty() {
        capacity.resize(start, 0.);
        for &(p, n, c) in &die.capacitors {
            for node in [p, n] {
                if node != super::GROUND {
                    capacity[node.0] += c;
                }
            }
        }
    }
    Ok(capacity)
}

// Sum duplicate descriptor entries after node collapse. The transient
// diagonal already includes the native geometry and multiplicity scaling.
fn thermal_capacities(arena: &mut OsdiArena, initial: &[f64], capacity: &mut [f64]) -> Result<()> {
    use ParamScope::{Instance, Model};
    let bias: Vec<_> = arena
        .scatter()
        .local_to_external
        .iter()
        .map(|&row| initial[row as usize])
        .collect();
    let saved = arena.snapshot();
    let probe = arena.eval(&bias, 0., abi::ANALYSIS_TRAN).map(|stamp| {
        for (&(row, col), &value) in stamp.scatter.jacobian.iter().zip(stamp.jq) {
            if row == col
                && row != abi::GROUND
                && stamp.scatter.slot_class[row as usize] == SlotClass::Thermal
            {
                capacity[row as usize] += value;
            }
        }
    });
    arena.restore(&saved).map_err(native_error)?;
    probe.map_err(native_error)?;

    let mut fallback = None;
    for (slot, cth) in capacity.iter_mut().enumerate() {
        if arena.scatter().slot_class[slot] != SlotClass::Thermal {
            continue;
        }
        if *cth == 0. {
            *cth = *fallback.get_or_insert_with(|| {
                let base = ["cth", "cth0", "ctho"]
                    .into_iter()
                    .find_map(|name| {
                        arena
                            .get_real_param(Instance, name)
                            .or_else(|_| arena.get_real_param(Model, name))
                            .ok()
                    })
                    .unwrap_or(0.);
                let multiplier = arena
                    .get_real_param(Instance, "m")
                    .or_else(|_| arena.get_real_param(Instance, "$mfactor"))
                    .unwrap_or(1.);
                base * multiplier
            });
        }
        if !cth.is_finite() || *cth < 0. {
            *cth = 0.;
        }
    }
    Ok(())
}

fn bipolar_descriptor(model: &str) -> bool {
    [zams_osdi::VBIC_GENERIC, "hicum", "mextram"]
        .iter()
        .any(|prefix| {
            model
                .get(..prefix.len())
                .is_some_and(|name| name.eq_ignore_ascii_case(prefix))
        })
}

fn nominal_warning(
    model: &str,
    deck: Option<f64>,
    params: &[(String, f64)],
    parameter_id: impl Fn(&str) -> Option<u32>,
) -> Option<String> {
    let tnom = deck?;
    if tnom == 27. || !bipolar_descriptor(model) {
        return None;
    }
    let nominal = if model
        .get(..7)
        .is_some_and(|s| s.eq_ignore_ascii_case("mextram"))
    {
        parameter_id("tref").or_else(|| parameter_id("tnom"))
    } else {
        parameter_id("tnom")
    };
    let explicit =
        nominal.is_some_and(|id| params.iter().any(|(key, _)| parameter_id(key) == Some(id)));
    (!explicit).then(|| {
        format!(
            "warning: {model} omits nominal temperature, retaining its Verilog-A default \
             (typically 27 °C). .options tnom={tnom} only supplies the host simparam"
        )
    })
}

impl ArenaRecipe {
    pub(super) fn uic_bsim4(&self) -> bool {
        self.model.eq_ignore_ascii_case("bsim4_ecl")
            && self.library.model_info().any(StrictDevice::berkeley)
            && self.instance_strings.is_empty()
            && !self
                .instance
                .iter()
                .any(|(key, _)| key.to_ascii_lowercase().starts_with("ic"))
    }

    // Replay all inputs (including aliases) so the last assignment wins in
    // card units. For an omitted axis the post-setup default is only a
    // candidate. The stencil checks its explicit center against the original.
    pub(super) fn model_axis_value(&self, axis: &str, default: f64) -> Result<f64> {
        let mut b = self.library.instance(&self.model).map_err(native_error)?;
        b.set_real_param(ParamScope::Model, axis, default)
            .map_err(native_error)?;
        self.apply_model_inputs(&mut b)?;
        b.get_real_param(ParamScope::Model, axis)
            .map_err(native_error)
    }

    pub(super) fn configure_model(&self) -> Result<zams_osdi::InstanceBuilder> {
        let b = self.library.instance(&self.model).map_err(native_error)?;
        self.configure_builder(b)
    }

    fn configure_builder(
        &self,
        mut b: zams_osdi::InstanceBuilder,
    ) -> Result<zams_osdi::InstanceBuilder> {
        let [reltol, abstol, vntol, epsmin, ini_lim] = self.sim_tolerances;
        b.set_sim_limits(epsmin, ini_lim).map_err(native_error)?;
        b.set_bypass_options(self.env.radius_uv, self.env.history_free)
            .map_err(native_error)?;
        b.set_newton_tolerances(reltol, abstol, vntol)
            .map_err(native_error)?;
        self.apply_model_inputs(&mut b)?;
        Ok(b)
    }

    fn apply_model_inputs(&self, b: &mut zams_osdi::InstanceBuilder) -> Result<()> {
        if let Some(tnom) = self.tnom_c {
            // Bipolar VA models own their nominal temperature. Leave it
            // unset unless the card supplies it via a descriptor name or
            // alias. The host TNOM simparam is independent.
            if !bipolar_descriptor(&self.model)
                && !self
                    .inputs
                    .numeric
                    .iter()
                    .any(|(k, _)| k.eq_ignore_ascii_case("tnom"))
            {
                match b.set_param_numeric(ParamScope::Model, "tnom", tnom) {
                    Ok(()) | Err(zams_osdi::OsdiError::UnknownParam(_)) => (),
                    Err(e) => return Err(native_error(e)),
                }
            }
        }
        for (name, bits) in &self.inputs.numeric {
            b.set_param_numeric(ParamScope::Model, name, f64::from_bits(*bits))
                .map_err(native_error)?;
        }
        for (name, val) in &self.inputs.strings {
            b.set_string_param(ParamScope::Model, name, val)
                .map_err(native_error)?;
        }
        Ok(())
    }
    pub(super) fn build(&self) -> Result<OsdiArena> {
        let b = match &self.configured {
            Some(model) => model.instance().map_err(native_error)?,
            None => self.configure_model()?,
        };
        self.setup(b)
    }
    pub(super) fn setup(&self, mut b: zams_osdi::InstanceBuilder) -> Result<OsdiArena> {
        b.set_entity_seed(self.entity_seed);
        for (name, value) in &self.instance {
            b.set_param_numeric(ParamScope::Instance, name, *value)
                .map_err(native_error)?;
        }
        for (name, value) in &self.instance_strings {
            b.set_string_param(ParamScope::Instance, name, value)
                .map_err(native_error)?;
        }
        let temperature = self.temp_c + 273.15;
        let tnom = self.tnom_c.unwrap_or(27.) + 273.15;
        let mut arena = b
            .setup_cached(
                temperature,
                &self.terminals,
                self.first,
                tnom,
                self.gmin,
                &self.certificates,
            )
            .map_err(native_error)?;
        if let Some(group) = &self.common_mode {
            let names: Vec<_> = group.iter().map(String::as_str).collect();
            arena.declare_common_mode(&names).map_err(native_error)?;
        } else if self.library.is_pinned_psp103(&self.model)
            && !self.terminals.contains(&abi::GROUND)
        {
            // A card that collapses the declared network to ground retains
            // absolute trust radii, as does an unrecognized build of the model.
            let _ = arena.declare_common_mode(PSP103_FLOATING_NODES);
        }
        Ok(arena)
    }
}

impl Core {
    fn osdi_bypass(&self) -> bool {
        self.recipes.first().is_some_and(|(r, _)| r.bypass)
    }
}

/// Read-only transient policy exposed to the integrator and circuit users.
pub trait TransientPolicy {
    /// TRAL policy on a bypass-enabled circuit, if explicitly configured.
    /// Inline Newton bypass does not install a TRAL policy.
    fn osdi_bypass_config(&self) -> Option<TralConfig>;
}

impl TransientPolicy for Circuit {
    fn osdi_bypass_config(&self) -> Option<TralConfig> {
        self.tral.filter(|_| self.core.osdi_bypass())
    }
}

// The checkpoint code and the integrator use the same legacy method name.
// Keep the recipe lookup private to the circuit module. Outside it, method
// syntax accesses only the transient policy, without allocating a wrapper.
impl std::ops::Deref for Circuit {
    type Target = dyn TransientPolicy;

    fn deref(&self) -> &Self::Target {
        self
    }
}

impl Circuit {
    // Independent images must be owned by the arenas that will restore them.
    // Expose only fresh evaluations of the immutable cards, never the live pool.
    pub(crate) fn adjoint_osdi_cards(&self) -> impl Iterator<Item = Result<(OsdiArena, f64)>> + '_ {
        self.core
            .recipes
            .iter()
            .map(|(r, _)| Ok((r.build()?, self.core.gmin)))
    }

    // Read the unassembled law from the replay arena at its current step
    // origin. Restore private bytes and pending accepts even on probe failure.
    pub(crate) fn probe_adjoint_osdi(
        &self,
        instance: usize,
        x: &[f64],
        time: f64,
        flags: u32,
        read: impl FnOnce(zams_osdi::InstanceEvalOutput<'_>) -> Result<()>,
    ) -> Result<()> {
        let w = self.workspace.lock().unwrap();
        let native = w
            .native
            .as_ref()
            .ok_or_else(|| error("no OSDI instances"))?;
        let mut pool = native.pool.lock().unwrap();
        let arena = pool
            .devices
            .get_mut(instance)
            .ok_or_else(|| error("missing OSDI probe instance"))?;
        let saved = arena.snapshot();
        let rows = self.core.layouts[instance].rows();
        let result = arena
            .eval_dae_mapped(x, rows, time, flags, self.core.gmin, true)
            .map_err(native_error)
            .and_then(read);
        pool.restore(&[(instance, saved)])?;
        result
    }

    pub(crate) fn adjoint_osdi_pairs(
        &self,
        p: &crate::adjoint::ScopedParam,
    ) -> Result<(f64, [crate::osdi_adjoint::Pair; 2])> {
        let s = self.mismatch_stencil::<true>(p)?;
        let pairs = [
            s.fine,
            s.coarse.ok_or_else(|| error("missing coarse OSDI pair"))?,
        ];
        Ok((s.value, pairs.map(|p| (p.span, [p.plus, p.minus]))))
    }

    // A trial may use multiple workspaces for the same arena pool. All must
    // use native integrator tangents during a step. OSDI 0.5 also needs a
    // fresh sample when its time origin changes, even at identical bias.
    pub(crate) fn native_step_origin(&mut self, origin: Option<f64>) -> Result<()> {
        if self.reduced_newton && shadow::enabled() {
            if let Some(time) = origin {
                shadow::origin(self, time);
            }
        }
        if self.core.traits.osdi {
            let w = self.workspace.lock().unwrap();
            let mut pool = w.native.as_ref().unwrap().inner.pool.lock().unwrap();
            pool.in_step = origin.is_some();
            if self.core.osdi05 {
                pool.invalidate()?;
                for arena in &mut pool.devices {
                    arena.set_transient_origin(origin).map_err(native_error)?;
                }
            }
        }
        Ok(())
    }

    /// In MX the step leaving an exact DC operating point keeps exact device
    /// evaluation. Its history charge was solved without the transient
    /// preset, so an MX charge at the first endpoint would inject dQ/h.
    pub(crate) fn native_exact_step(&self, exact: bool) {
        let w = self.workspace.lock().unwrap();
        if let Some(native) = w.native.as_ref() {
            native.pool.lock().unwrap().exact_step = exact;
        }
    }

    pub(crate) fn native_final_step(&self) -> bool {
        self.core.osdi_final_step
    }

    pub(crate) fn native_accepts_steps(&self) -> bool {
        self.core.osdi_accept || self.core.osdi_events
    }

    pub(crate) fn native_events(&self) -> bool {
        self.core.osdi_events
    }

    pub(crate) fn native_boundary(&self, x: &[f64], finish: Option<f64>) -> Result<()> {
        if !self.core.osdi_events {
            return Ok(());
        }
        let w = self.workspace.lock().unwrap();
        let mut pool = w.native.as_ref().unwrap().pool.lock().unwrap();
        pool.invalidate()?;
        let mut bias = Vec::new();
        for arena in pool.devices.iter_mut().filter(|a| a.has_events()) {
            bias.clear();
            bias.extend(
                arena
                    .scatter()
                    .local_to_external
                    .iter()
                    .map(|&row| x[row as usize]),
            );
            match finish {
                None => arena.initialize_transient(&bias),
                Some(time) => arena.finish_transient(&bias, time),
            }
            .map_err(native_error)?;
        }
        Ok(())
    }

    pub(crate) fn native_accept(&self, time: f64, image: &mut Option<NativeImage>) -> Result<()> {
        if self.native_accepts_steps() {
            let w = self.workspace.lock().unwrap();
            let mut pool = w.native.as_ref().unwrap().pool.lock().unwrap();
            pool.workers = w.workers;
            // Root isolation and error estimates may have evaluated other
            // biases since the endpoint. Commit only the winning image.
            pool.restore(
                image
                    .as_deref()
                    .ok_or_else(|| error("missing OSDI endpoint"))?,
            )?;
            for arena in &mut pool.devices {
                arena.accept_step(time).map_err(native_error)?;
            }
            *image = Some(pool.native_snapshot());
        }
        if self.reduced_newton && shadow::enabled() {
            shadow::accept(self, time);
        }
        Ok(())
    }

    /// Whether the simulator has enabled transient device latency.
    pub fn tral_enabled(&self) -> bool {
        self.tral.is_some()
    }

    // Checkpoints bind the recipe even when delay history disables TRAL.
    pub(super) fn osdi_bypass_config(&self) -> Option<f64> {
        self.core
            .osdi_bypass()
            .then(|| bypass_radius(self.core.tolerances[0], 0.))
    }

    // Identical library bytes can be loaded with or without the pinned
    // adapter receipt. Bind the actual eligible lanes, even in mixed banks.
    pub(crate) fn hash_probe_eligibility(&self, params: &mut crate::fingerprint::Digest) {
        let workspace = self.workspace.lock().unwrap();
        let Some(native) = &workspace.native else {
            return;
        };
        let native = &native.inner;
        let arenas = native.pool.lock().unwrap();
        if native.bypass.is_some()
            || !arenas.history_dependent.is_empty()
            || arenas.strict.is_empty()
        {
            return;
        }
        params.words(&[
            u64::from_le_bytes(*b"PRBANCH2"),
            PROBE_CEILING.to_bits(),
            arenas.strict.len() as u64,
        ]);
        for device in &arenas.strict {
            params.word(device.is_some() as u64);
        }
        let mx = self
            .tral
            .is_some_and(|cfg| cfg.rho_v == crate::tral::MX_RADIUS);
        // Both the full Jacobian and SAMPLE use this ceiling. The
        // per-instance curvature budget can only tighten it.
        params.words(&[
            u64::from_le_bytes(*b"TAYLOR01"),
            mx as u64,
            sample_radius(mx).to_bits(),
            CURVATURE_SPAN.to_bits(),
            DEFAULT_CHGTOL.to_bits(),
        ]);
    }

    pub(crate) fn checkpoint_tangents(
        &self,
        time: f64,
        x: &[f64],
        tral: Option<&TralImage>,
        image: &NativeImage,
    ) -> Result<()> {
        let enabled = self
            .workspace
            .lock()
            .unwrap()
            .native
            .as_ref()
            .is_some_and(|n| n.inner.strict_revoked.is_some());
        if enabled && !self.has_adapter_bypass() {
            // Use the cold reader's unlimited native SAMPLE, including its
            // dormant TRAL biases. This also revokes the warm stage key.
            self.replay_limiters(time, x, tral, crate::integrate::limiter_values(image), None)?;
        }
        Ok(())
    }

    /// Zero-bias radius in volts. Each terminal adds a tenth of its
    /// relative voltage tolerance, up to a total radius of 35 µV.
    pub fn osdi_bypass_radius(&self) -> Option<f64> {
        self.osdi_bypass_config()
    }

    // Frequent anchor rebuilds can cost more than evaluating a small deck.
    // Keep large pure networks and diode circuits on per-device TRAL wakeup.
    pub(crate) fn tral_motion_eligible(&self) -> bool {
        self.pure_osdi_transient()
            && self.core.diodes.is_empty()
            && (self.stateful() || self.core.layouts.len() <= 64)
    }
}

// The quasi-static Berkeley BSIM4 adapter needs snapshots for 11 limited
// voltages and von. A limited A-B-A sequence may change those words even
// when the unlimited stamp is memoryless. Every arena must pass the probes
// and have a time-independent full stamp. Older adapters declaring only Q
// fail both gates even with standard limiters. Replay additionally requires
// repeatable evaluations and a clean INIT_LIM restart.
pub(super) fn pure_osdi_transient(arenas: &[OsdiArena], stateful: bool) -> bool {
    !arenas.is_empty()
        && arenas.iter().all(|a| {
            let report = a.purity_report();
            report.periodic_memoryless()
                && report.time_independent
                && !a.stamp_may_depend_on_time()
                && (!stateful || a.stateless_instance())
        })
}

pub(super) fn needs_snapshot(d: &OsdiArena) -> bool {
    d.num_states() > 0 || matches!(d.purity_report().purity, Purity::Stateful { .. })
}

impl Libraries {
    // Bind the immutable process policy once, on the first instance. Replays
    // and worker clones use the same policy as the original model setup.
    fn setup_env(&self) -> Result<&'static zams_api::ZamsEnv> {
        match self.recipes.first() {
            Some((recipe, _)) => Ok(recipe.env),
            None => zams_api::ZamsEnv::from_env().map_err(error),
        }
    }

    fn find_model(&self, name: &str) -> Option<&LoadedLibrary> {
        self.loaded.iter().find(|loaded| {
            loaded
                .library
                .model_names()
                .any(|n| n.eq_ignore_ascii_case(name))
        })
    }

    fn attach(&mut self, library: Arc<OsdiLibrary>) -> Result<()> {
        if self
            .loaded
            .iter()
            .any(|old| Arc::ptr_eq(&old.library, &library))
        {
            return Ok(());
        }
        library
            .check_registration(self.loaded.iter().map(|old| old.library.as_ref()))
            .map_err(native_error)?;
        // Check the loaded image even when a worker reuses a handle.
        self.loaded.push(LoadedLibrary {
            verified_bsim4: StrictDevice::verified_adapter(&library),
            library,
        });
        Ok(())
    }

    pub(super) fn allows_dc_prediction(
        &self,
        voltage_terminals: &[Node],
        arenas: &[OsdiArena],
    ) -> bool {
        if self.recipes.iter().all(|(r, _)| r.terminals.len() <= 2) {
            return true;
        }
        // A MOS transfer curve can have a free drain, but its gate, source
        // and bulk must be driven independently of the output. A floating
        // voltage source fixes only a difference, not either terminal.
        let mut driven = std::collections::BTreeSet::new();
        for pair in voltage_terminals.as_chunks::<2>().0 {
            if let [GROUND, rail] | [rail, GROUND] = pair {
                driven.insert(*rail);
            }
        }
        let fixed = |&pin: &u32| pin == abi::GROUND || driven.contains(&Node(pin as usize));
        self.recipes.iter().zip(arenas).all(|((r, _), arena)| {
            if r.terminals.len() != 4 || !r.terminals[1..].iter().all(fixed) {
                return false;
            }
            let bsim4 = (r.model.eq_ignore_ascii_case("bsim4va")
                || r.model.eq_ignore_ascii_case("bsim4_ecl"))
                && arena
                    .node_names()
                    .get(..4)
                    .is_some_and(|pins| pins == ["d", "g", "s", "b"]);
            r.library.is_pinned_psp103(&r.model) || bsim4
        })
    }
}

pub(super) fn predictable_models(recipes: &[(ArenaRecipe, zams_osdi::PurityReport)]) -> bool {
    recipes.iter().all(|(recipe, report)| {
        recipe.terminals.len() <= 2 || (report.periodic_memoryless() && report.limiter_replays)
    })
}

/// Sweep-local ownership of libraries, immutable configured models and qualification certificates.
/// Each builder runs setup_instance and owns its mutable device storage.
/// Once a cache is full, builders load additional libraries and cards on demand.
#[derive(Default)]
pub struct DeckModelCache {
    certificates: Arc<QualificationCache>,
    libraries: BTreeMap<PathBuf, Arc<OsdiLibrary>>,
    expected_sha256: BTreeMap<PathBuf, String>,
    models: ModelCards,
}

fn check_library(path: &Path, library: &OsdiLibrary, expected: Option<&str>) -> Result<()> {
    if expected.is_some() && library.sha256() != expected {
        return Err(error(format!("{}: OSDI SHA-256 mismatch", path.display())));
    }
    Ok(())
}

impl DeckModelCache {
    /// Retained configured model cards and in-memory qualification reports.
    pub fn entry_counts(&self) -> (usize, usize) {
        (
            self.models.lock().unwrap().len(),
            self.certificates.report_count(),
        )
    }

    /// Pin an explicitly loaded library for subsequent builders using this path.
    /// Unlike automatic retention, the caller controls the set of pinned paths.
    pub fn register_library(&mut self, path: &Path, library: &Arc<OsdiLibrary>) {
        if !self.libraries.contains_key(path) {
            self.libraries.insert(path.to_owned(), library.clone());
        }
    }

    /// Borrow the handle used by circuit builders for this path.
    pub fn library(&self, path: &Path) -> Option<&Arc<OsdiLibrary>> {
        self.libraries.get(path)
    }

    /// Check the actual cached image, including handles pinned by another worker.
    /// A missing fingerprint cannot satisfy a supplied receipt.
    pub fn library_with_sha256(
        &self,
        path: &Path,
        expected: Option<&str>,
    ) -> Result<Option<&Arc<OsdiLibrary>>> {
        let library = self.library(path);
        if let Some(lib) = library {
            check_library(path, lib, expected)?;
        }
        Ok(library)
    }

    /// Validate both the incoming handle and any handle already pinned to this path.
    pub fn register_library_with_sha256(
        &mut self,
        path: &Path,
        library: &Arc<OsdiLibrary>,
        expected: Option<&str>,
    ) -> Result<()> {
        check_library(path, library, expected)?;
        if self.library_with_sha256(path, expected)?.is_none() {
            self.register_library(path, library);
        }
        Ok(())
    }

    pub(crate) fn attach_registered(
        &self,
        builder: &mut CircuitBuilder,
        path: &Path,
    ) -> Result<()> {
        let library = self
            .library(path)
            .ok_or_else(|| error(format!("unregistered OSDI library {}", path.display())))?;
        self.bind_library(builder, library.clone())
    }

    pub(crate) unsafe fn attach(
        &mut self,
        builder: &mut CircuitBuilder,
        path: &Path,
    ) -> Result<()> {
        let expected = self.expected_sha256.get(path).map(String::as_str);
        let library = if let Some(library) = self.library_with_sha256(path, expected)? {
            library.clone()
        } else {
            let library = unsafe { OsdiLibrary::load_with_optional_sha256(path, expected) }
                .map_err(native_error)?;
            if self.libraries.len() < MAX_LIBRARY_PATHS {
                self.libraries.insert(path.to_owned(), library.clone());
            }
            library
        };
        self.bind_library(builder, library)
    }

    fn bind_library(&self, builder: &mut CircuitBuilder, library: Arc<OsdiLibrary>) -> Result<()> {
        builder.libraries.attach(library)?;
        builder.libraries.certificates = self.certificates.clone();
        builder.libraries.models = self.models.clone();
        Ok(())
    }
}

impl crate::SpiceDeck {
    /// As in [Self::build_circuit], with receipts for the specified libraries.
    ///
    /// # Safety
    /// The native-library contract of [Self::build_circuit] applies.
    pub unsafe fn build_circuit_with_sha256(
        &self,
        expected: Option<&BTreeMap<PathBuf, String>>,
    ) -> Result<Circuit> {
        let circuit = unsafe { self.circuit_builder_with_sha256(expected)? }.build()?;
        if let Some(noise) = &self.noise {
            noise.resolve_output(&circuit)?;
        }
        Ok(circuit)
    }

    /// As in [Self::circuit_builder], with optional lowercase SHA-256 receipts
    /// keyed by the exact paths in `self.libraries`. Unlisted paths load normally.
    ///
    /// # Safety
    /// The native-library contract of [Self::build_circuit] applies.
    pub unsafe fn circuit_builder_with_sha256(
        &self,
        expected: Option<&BTreeMap<PathBuf, String>>,
    ) -> Result<CircuitBuilder> {
        unsafe { self.circuit_builder_cached_with_sha256(&mut DeckModelCache::default(), expected) }
    }

    /// Apply receipts to this build, including cache hits and loads beyond
    /// the cache capacity. The worker may serve other decks with different receipts.
    ///
    /// # Safety
    /// The native-library contract of [Self::build_circuit] applies.
    pub unsafe fn circuit_builder_cached_with_sha256(
        &self,
        cache: &mut DeckModelCache,
        expected: Option<&BTreeMap<PathBuf, String>>,
    ) -> Result<CircuitBuilder> {
        let Some(expected) = expected else {
            return unsafe { self.circuit_builder_cached(cache) };
        };
        // Only carry receipts for this deck through the existing builder loop.
        cache.expected_sha256 = self
            .libraries
            .iter()
            .filter_map(|path| expected.get(path).map(|sha| (path.clone(), sha.clone())))
            .collect();
        let result = unsafe { self.circuit_builder_cached(cache) };
        cache.expected_sha256.clear();
        result
    }
}

impl CircuitBuilder {
    fn osdi_tolerances(&self) -> [f64; 5] {
        let [rel, abs, volt] = self.tolerances.unwrap_or(Self::DEFAULT_NEWTON_TOLERANCES);
        let [epsmin, ini_lim] = self.sim_limits.unwrap_or(Self::DEFAULT_SIM_LIMITS);
        [rel, abs, volt, epsmin, ini_lim]
    }

    // Native setup can read $simparam and cache it in the model. Replay
    // changed recipes before constructing layouts or cloning workers.
    pub(super) fn sync_osdi_tolerances(&mut self) -> Result<()> {
        self.bind_native_bsim4();
        let sim_tolerances = self.osdi_tolerances();
        for ((recipe, report), arena) in self.libraries.recipes.iter_mut().zip(&mut self.arenas) {
            if recipe.sim_tolerances.map(f64::to_bits) == sim_tolerances.map(f64::to_bits) {
                continue;
            }
            self.libraries.regroup = true;
            recipe.sim_tolerances = sim_tolerances;
            recipe.configured = None;
            let updated = recipe.build()?;
            // Internal node IDs were reserved when the instance was added.
            if updated.scatter().local_to_external != arena.scatter().local_to_external
                || updated.scatter().node_mapping != arena.scatter().node_mapping
            {
                return Err(error("OSDI node mapping changed with Newton tolerances"));
            }
            recipe.configured = Some(updated.instance_template());
            *report = updated.purity_report().clone();
            *arena = updated;
        }
        // The incremental public builder cannot know the final card
        // counts when assigning internal rows. Rebind those arenas and
        // specialized cards once, with the final model identities.
        if self.libraries.regroup && self.arenas.len() > 1 {
            let builders = zams_osdi::InstanceTemplate::grouped_builders(
                self.libraries
                    .recipes
                    .iter()
                    .map(|(r, _)| r.configured.as_ref().unwrap()),
            )
            .map_err(native_error)?;
            for ((recipe, report), (arena, builder)) in self
                .libraries
                .recipes
                .iter()
                .zip(self.arenas.iter_mut().zip(builders))
            {
                let bound = recipe.setup(builder)?;
                if bound.scatter().local_to_external != arena.scatter().local_to_external
                    || bound.scatter().node_mapping != arena.scatter().node_mapping
                    || bound.purity_report() != report
                {
                    return Err(error("OSDI setup changed while binding primary slab"));
                }
                *arena = bound;
            }
        }
        Ok(())
    }

    /// Enable voltage bypass during transient Newton solves with exact endpoint checks.
    pub fn set_osdi_bypass(&mut self, enabled: bool) {
        self.libraries.bypass = Some(enabled);
        for (recipe, _) in &mut self.libraries.recipes {
            recipe.bypass = enabled;
        }
    }

    /// Localize certified TRAL defect wakes to devices incident to the
    /// discrepant rows. The default preserves whole-bank certification.
    /// This setting has no effect with TRAL disabled.
    pub fn set_tral_local_wake(&mut self, enabled: bool) {
        self.libraries.tral_local_wake = Some(enabled);
        for (recipe, _) in &mut self.libraries.recipes {
            recipe.tral_local_wake = enabled;
        }
    }

    /// Load a native compact-model library.
    ///
    /// # Safety
    /// The DSO must satisfy the native callback and memory contract of
    /// `zams_osdi::OsdiLibrary::load`.
    pub unsafe fn load_osdi_library(&mut self, path: impl AsRef<Path>) -> Result<()> {
        unsafe { self.load_osdi_library_with_sha256(path, None) }
    }

    /// Load a library with an optional lowercase SHA-256 receipt.
    ///
    /// # Safety
    /// The native-library contract of [Self::load_osdi_library] applies.
    pub unsafe fn load_osdi_library_with_sha256(
        &mut self,
        path: impl AsRef<Path>,
        expected: Option<&str>,
    ) -> Result<()> {
        let path = path.as_ref();
        let library = unsafe { OsdiLibrary::load_with_optional_sha256(path, expected) }
            .map_err(native_error)?;
        self.libraries.attach(library)
    }

    /// Enable common-mode TRAL projection for an instance whose equations are
    /// invariant to jointly translating the named descriptor potentials at all biases.
    pub fn declare_osdi_common_mode(&mut self, instance: usize, nodes: &[&str]) -> Result<()> {
        let arena = self
            .arenas
            .get_mut(instance)
            .ok_or_else(|| error("unknown OSDI instance"))?;
        arena.declare_common_mode(nodes).map_err(native_error)?;
        self.libraries.recipes[instance].0.common_mode =
            Some(nodes.iter().map(|s| s.to_string()).collect());
        self.libraries.recipes[instance].1 = arena.purity_report().clone();
        Ok(())
    }

    /// One descriptor name per private electrical row. Series resistances
    /// can move all of a terminal's charge onto these rows. Collapsed rows
    /// already contribute to the charge of their representative.
    pub fn bin_internal_charge_nodes(&self, instance: usize) -> Result<Vec<String>> {
        let arena = self
            .arenas
            .get(instance)
            .ok_or_else(|| error("unknown geometry probe instance"))?;
        let mut names: Vec<_> = arena
            .active_node_names()
            .into_iter()
            .zip(&arena.scatter().slot_class)
            .filter_map(|(name, class)| (*class == SlotClass::Internal).then_some(name))
            .collect();
        names.sort_unstable();
        Ok(names)
    }

    /// Evaluate a configured geometry bin at a common descriptor-node bias.
    /// Rebuild with independent external terminals so deck ground and ties do
    /// not discard individual charge rows. Omitted terminals default to zero.
    /// Solve unconstrained private rows and include their response in gm.
    pub fn bin_sample(
        &self,
        instance: usize,
        bias: &[(&str, f64)],
        drain: &str,
        gate: &str,
        charges: &[&str],
    ) -> Result<zams_osdi::binning::BinSample> {
        let mut recipe = self
            .libraries
            .recipes
            .get(instance)
            .ok_or_else(|| error("unknown geometry probe instance"))?
            .0
            .clone();
        recipe.first = recipe.terminals.len() as u32;
        recipe.terminals = (0..recipe.first).collect();
        recipe.common_mode = None;
        let mut arena = recipe.build()?;
        let node = |name: &str| {
            arena
                .node_names()
                .iter()
                .position(|n| n.eq_ignore_ascii_case(name))
                .ok_or_else(|| error(format!("unknown bin probe node {name}")))
        };
        let mut volts = vec![None; arena.active_nodes()];
        for &(name, v) in bias {
            let slot = arena.scatter().node_mapping[node(name)?];
            if !v.is_finite() || (slot == abi::GROUND && v != 0.) {
                return Err(error(format!("invalid bin bias at {name}")));
            }
            if slot != abi::GROUND && volts[slot as usize].replace(v).is_some_and(|old| old != v) {
                return Err(error(format!(
                    "conflicting bin biases on collapsed node {name}"
                )));
            }
        }
        let (d, g) = (node(drain)?, node(gate)?);
        let rows = charges
            .iter()
            .map(|name| node(name))
            .collect::<Result<Vec<_>>>()?;
        let mut free: Vec<_> = volts
            .iter()
            .zip(&arena.scatter().slot_class)
            .map(|(v, class)| v.is_none() && matches!(class, SlotClass::Internal | SlotClass::Flow))
            .collect();
        let mut volts: Vec<_> = volts.into_iter().map(Option::unwrap_or_default).collect();
        if free.contains(&true) {
            Native::solve_bias(&mut arena, &mut volts, &mut free, recipe.gmin, None)?;
        }
        let mut sample = zams_osdi::binning::BinSample::at_bias(&mut arena, &volts, d, g, &rows)
            .map_err(native_error)?;
        // A selected intrinsic drain or gate acts as a port for the partial
        // derivative. Other unpinned internal nodes follow the gate through
        // their KCL equations: Gii * dVi/dVg = -Gig.
        let [drain, gate] = [d, g].map(|i| arena.scatter().node_mapping[i] as usize);
        let slots: Vec<_> = (0..free.len())
            .filter(|&i| free[i] && i != drain && i != gate)
            .collect();
        if !slots.is_empty() {
            let out = arena
                .eval(&volts, 0., abi::ANALYSIS_TRAN)
                .map_err(native_error)?;
            let jac = Native::bias_jacobian(&out);
            let response = Native::internal_step(&jac, &slots, |i| -jac.get(i, gate))?;
            for (&i, dv) in slots.iter().zip(response) {
                sample.gm += jac.get(drain, i) * dv;
            }
        }
        Ok(sample)
    }

    /// BSIM3v3 accepts level 8/49/53 or an explicit BSIM3 descriptor.
    /// Version 3.2.x requires a bsim3v32 descriptor.
    /// BSIM4 accepts bsim4_ecl, bsim4va, BSIM4, or a level 54/14
    /// NMOS/PMOS card. Supply D, G, S, B in order, total width and length in
    /// metres, junction areas in m², and temperature in degrees Celsius.
    /// Built-in BSIM4 applies DTEMP only when the instance omits TEMP.
    /// On raw VBIC OSDI instances TEMP is the setup temperature in kelvin,
    /// and DTEMP remains the model's additive local temperature rise.
    pub fn add_osdi_instance(
        &mut self,
        model: &str,
        params: &[(String, f64)],
        strings: &[(String, String)],
        instance: &[(String, f64)],
        terminals: &[Node],
        temp_c: f64,
    ) -> Result<()> {
        let mut card = self.prepare_osdi_model(model, params, strings, self.tnom, terminals)?;
        self.add_osdi_instance_at(
            &mut card,
            instance.to_vec(),
            vec![],
            terminals,
            temp_c,
            None,
        )
    }

    pub(crate) fn prepare_osdi_model(
        &self,
        model: &str,
        params: &[(String, f64)],
        strings: &[(String, String)],
        mut tnom_c: Option<f64>,
        terminals: &[Node],
    ) -> Result<PreparedModel> {
        let kind = model.to_ascii_lowercase();
        let family = Bsim::from_card(&kind, params);
        let model = if let Some(family) = family {
            family.check_terminals(terminals)?;
            family.descriptor(&kind, params, strings, &self.libraries)?
        } else {
            zams_osdi::spice_descriptor_alias(model, params, |name| {
                self.libraries.find_model(name).is_some()
            })
            .unwrap_or(model)
        };
        let loaded = self.libraries.find_model(model);
        if family == Some(Bsim::Bsim4)
            && kind != "bsim4va"
            && (loaded.is_none() || self.libraries.native_bsim4.force)
        {
            // Version is routing metadata for the fixed built-in equations.
            // All other inputs must still pass native card qualification.
            if let Some((key, _)) = strings
                .iter()
                .find(|(key, _)| !key.eq_ignore_ascii_case("version"))
            {
                return Err(missing_bsim4(model, Some(key)));
            }
            let mut numeric = params.to_vec();
            numeric.retain(|(key, _)| !key.eq_ignore_ascii_case("version"));
            if matches!(kind.as_str(), "nmos" | "pmos") {
                numeric.retain(|(k, _)| !k.eq_ignore_ascii_case("type"));
                numeric.push(("type".into(), if kind == "pmos" { -1. } else { 1. }));
            }
            return Ok(PreparedModel::NativeBsim4 {
                descriptor: model.into(),
                numeric,
                tnom_c,
            });
        }
        let loaded = loaded.ok_or_else(|| error(format!("unknown OSDI model {model}")))?;
        let lib = &loaded.library;
        // Report once per prepared card, outside worker and stencil replay.
        if let Some(warning) =
            nominal_warning(model, tnom_c, params, |key| lib.parameter_id(model, key))
        {
            let _ = writeln!(std::io::stderr(), "{warning}");
        }
        let mut numeric: Vec<_> = params
            .iter()
            .map(|(k, v)| (k.clone(), v.to_bits()))
            .collect();
        let mut strings = strings.to_vec();
        if let Some(family) = family {
            if let Some(&(_, nominal)) = params
                .iter()
                .rev()
                .find(|(k, _)| k.eq_ignore_ascii_case("tnom"))
            {
                if !nominal.is_finite() || nominal <= -273.15 {
                    return Err(error("MOS model tnom must exceed absolute zero"));
                }
                // Some descriptors read only the simulator TNOM. Include the
                // card override in the setup_model cache key in that case.
                if lib.parameter_scope(model, "tnom").is_none() {
                    numeric.retain(|(k, _)| !k.eq_ignore_ascii_case("tnom"));
                    tnom_c = Some(nominal);
                }
            }
            if family == Bsim::Bsim3 {
                // Some native descriptors omit SPICE routing metadata. Leave
                // all size coefficients on the model for native setup_instance.
                let supported = |key: &str| {
                    !key.eq_ignore_ascii_case("level")
                        && (!key.eq_ignore_ascii_case("version")
                            || lib.parameter_scope(model, key).is_some())
                };
                numeric.retain(|(key, _)| supported(key));
                strings.retain(|(key, _)| supported(key));
            }
            if matches!(kind.as_str(), "nmos" | "pmos") {
                numeric.retain(|(k, _)| !k.eq_ignore_ascii_case("type"));
                let polarity: f64 = if kind == "pmos" { -1. } else { 1. };
                numeric.push(("type".into(), polarity.to_bits()));
            }
        } else {
            // Direct cards can bypass the SPICE router. Keep selectors that
            // are real parameters (including aliases) of this descriptor.
            let supported = |key: &str| {
                !(key.eq_ignore_ascii_case("level") || key.eq_ignore_ascii_case("version"))
                    || lib.parameter_scope(model, key).is_some()
            };
            numeric.retain(|(key, _)| supported(key));
            strings.retain(|(key, _)| supported(key));
        }
        let bsim = family
            .map(|f| lib.mos_terminal_order(model).map(|order| (f, order)))
            .transpose()
            .map_err(native_error)?;
        Ok(PreparedModel::Loaded(LoadedModel {
            slab: None,
            library: lib.clone(),
            verified_bsim4: loaded.verified_bsim4,
            model: model.into(),
            bsim,
            inputs: Arc::new(ModelInputs { numeric, strings }),
            tnom_c,
        }))
    }

    pub(crate) fn bind_osdi_ics(&mut self, path: &str, locals: &[&str]) {
        let index = match self.libraries.last_instance {
            Some(InstanceBinding::Osdi(index)) => index,
            Some(InstanceBinding::NativeBsim4(rows)) => {
                for (&name, row) in ["di", "si", "bi", "sbulk", "dbulk"].iter().zip(rows) {
                    if let Some(row) = row {
                        for local in locals.iter().filter(|s| s.eq_ignore_ascii_case(name)) {
                            self.osdi_ic_nodes.insert(format!("{path}.{local}"), row);
                        }
                    }
                }
                return;
            }
            None => return,
        };
        let arena = &self.arenas[index];
        let first = self.libraries.recipes[index].0.first;
        for local in locals {
            if let Some(id) = arena
                .node_names()
                .iter()
                .position(|n| n.eq_ignore_ascii_case(local))
            {
                let row = arena.scatter().external_node(id).unwrap();
                if row >= first && row != abi::GROUND {
                    self.osdi_ic_nodes
                        .insert(format!("{path}.{local}"), Node(row as usize));
                }
            }
        }
    }

    pub(crate) fn add_osdi_instance_at(
        &mut self,
        card: &mut PreparedModel,
        mut instance: Vec<(String, f64)>,
        instance_strings: Vec<(String, String)>,
        terminals: &[Node],
        temp_c: f64,
        path: Option<&str>,
    ) -> Result<()> {
        let card = match card {
            PreparedModel::Loaded(card) => card,
            PreparedModel::NativeBsim4 {
                descriptor,
                numeric,
                tnom_c,
            } => {
                if let Some((name, _)) = instance_strings.first() {
                    return Err(error(format!(
                        "expected numeric BSIM4 instance parameter {name}"
                    )));
                }
                return self.add_native_bsim4(
                    descriptor,
                    numeric,
                    instance,
                    terminals,
                    (temp_c, *tnom_c),
                    path,
                );
            }
        };
        let lib = &card.library;
        let model = card.model.as_ref();
        let tnom_c = card.tnom_c;
        let mut inputs = card.inputs.clone();
        let mut temperature = temp_c;
        let mapped;
        let terminals = if let Some((family, order)) = card.bsim {
            family.check_terminals(terminals)?;
            temperature = zams_osdi::mos::take_bsim_temperature(&mut instance, temp_c);
            instance.retain(|(k, v)| {
                let lowercase;
                let key = if k.bytes().any(|b| b.is_ascii_uppercase()) {
                    lowercase = k.to_ascii_lowercase();
                    lowercase.as_str()
                } else {
                    k.as_str()
                };
                match key {
                    // VA exposes these SPICE instance selectors at model scope.
                    // Include overrides in the immutable card key before lookup.
                    "rgatemod" | "rbodymod" | "geomod" | "trnqsmod" | "acnqsmod"
                        if family == Bsim::Bsim4 =>
                    {
                        Arc::make_mut(&mut inputs)
                            .numeric
                            .push((k.clone(), v.to_bits()));
                    }
                    // A single finger is implicit on plain BSIM3 descriptors.
                    // Keep non-unit counts strict to avoid changing geometry.
                    "nf" if family == Bsim::Bsim3
                        && *v == 1.
                        && lib.parameter_scope(model, "nf").is_none() => {}
                    key @ ("nf" | "delvto" | "delvt0" | "nqsmod" | "acnqsmod")
                        if family == Bsim::Bsim3
                            && lib.parameter_scope(model, key) == Some(ParamScope::Model) =>
                    {
                        Arc::make_mut(&mut inputs)
                            .numeric
                            .push((k.clone(), v.to_bits()));
                    }
                    _ => return true,
                }
                false
            });
            mapped = order.map(|i| terminals[i]);
            &mapped[..]
        } else {
            // ngspice-47 handles raw OSDI TEMP in kelvin at setup_instance.
            // Keep DTEMP (an alias for trise) on the device, including when
            // TEMP is present. A descriptor's own TEMP takes precedence.
            if zams_osdi::vbic_module(model).is_some()
                && lib.parameter_scope(model, "temp").is_none()
            {
                instance.retain(|(key, value)| {
                    if key.eq_ignore_ascii_case("temp") {
                        temperature = value - 273.15;
                        false
                    } else {
                        true
                    }
                });
            }
            terminals
        };
        let first = u32::try_from(self.init.len()).map_err(|_| error("node count overflow"))?;
        let terms = terminals
            .iter()
            .map(|n| {
                if *n == GROUND {
                    Ok(abi::GROUND)
                } else if n.0 < self.init.len() {
                    Ok(n.0 as u32)
                } else {
                    Err(error("unknown OSDI terminal"))
                }
            })
            .collect::<Result<Vec<_>>>()?;
        let sim_tolerances = self.osdi_tolerances();
        self.libraries.regroup |= !Arc::ptr_eq(&inputs, &card.inputs);
        let key = ModelCard {
            library: Arc::as_ptr(lib) as usize,
            descriptor: model.to_ascii_lowercase(),
            inputs,
            tnom_c: tnom_c.map(f64::to_bits),
            gmin: self.gmin.unwrap_or(1e-12).to_bits(),
            sim_tolerances: sim_tolerances.map(f64::to_bits),
        };
        let (inputs, configured) = self
            .libraries
            .models
            .lock()
            .unwrap()
            .get_key_value(&key)
            .map(|(key, template)| (key.inputs.clone(), Some(template.clone())))
            .unwrap_or_else(|| (key.inputs.clone(), None));
        let policy = self.libraries.setup_env()?;
        let bypass = self.libraries.bypass.unwrap_or(policy.osdi_bypass);
        let experimental_anchor = self
            .libraries
            .experimental_anchor
            .unwrap_or(policy.experimental_anchor);
        let tral_local_wake = self
            .libraries
            .tral_local_wake
            .unwrap_or(policy.tral_local_wake);
        let entity_seed = if lib.version() == zams_osdi::AbiVersion::V0_5 {
            // The public builder also supports unnamed devices. Give those
            // deterministic ordinals before any parallel worker is created.
            path.map_or_else(
                || instance_seed(&format!("#{}", self.arenas.len())),
                instance_seed,
            )
        } else {
            0
        };
        let mut recipe = ArenaRecipe {
            env: policy,
            entity_seed,
            bypass,
            experimental_anchor,
            verified_bsim4: card.verified_bsim4,
            tral_local_wake,
            configured,
            certificates: self.libraries.certificates.clone(),
            common_mode: None,
            library: lib.clone(),
            model: card.model.clone(),
            inputs,
            instance: self.libraries.instance_pool.numeric(&instance)?,
            instance_strings: self.libraries.instance_pool.strings(&instance_strings)?,
            terminals: terms.into(),
            first,
            temp_c: temperature,
            tnom_c,
            gmin: self.gmin.unwrap_or(1e-12),
            sim_tolerances,
        };
        let arena = if let Some(slab) = &mut card.slab {
            let builder = slab
                .take(recipe.configured.as_ref())
                .map_err(native_error)?;
            let builder = if recipe.configured.is_none() {
                recipe.configure_builder(builder)?
            } else {
                builder
            };
            recipe.setup(builder)?
        } else {
            self.libraries.regroup = true;
            recipe.build()?
        };
        let template = arena.instance_template();
        if recipe.configured.is_none() {
            let mut models = self.libraries.models.lock().unwrap();
            if models.len() < MAX_MODEL_CARDS {
                models.entry(key).or_insert_with(|| template.clone());
            }
        }
        recipe.configured = Some(template);
        let report = arena.purity_report();
        let count = arena
            .scatter()
            .local_to_external
            .iter()
            .filter(|&&n| n >= first)
            .count();
        self.init.resize(self.init.len() + count, 0.);
        // A nonlinear V(...) contribution is a controlled voltage source.
        // As with a built-in controlled source, the terminal-current probe
        // cannot interpret its KVL residual as a current.
        self.controlled_sources += usize::from(arena.has_nonlinear_voltage_contribution());
        self.libraries.recipes.push((recipe, report.clone()));
        let index = self.arenas.len();
        self.arenas.push(arena);
        self.libraries.last_instance = Some(InstanceBinding::Osdi(index));
        Ok(())
    }
}

/// Native MOS outputs in descriptor polarity and SI units.
#[derive(Debug, Clone, Copy)]
pub struct MosOperatingPoint {
    pub gm: Option<f64>,
    pub gds: Option<f64>,
    pub vth: Option<f64>,
    pub vdsat: Option<f64>,
    pub cgg: Option<f64>,
    pub region: Option<f64>,
    pub id: Option<f64>,
    pub gm_over_id: Option<f64>,
}

// Match the recorded sweep's addition order, including the rounding at
// the boundary between built-in sources and native descriptors. Delay the
// correlated terms until every independent descriptor has contributed.
#[derive(Default)]
struct NativeNoisePower {
    descriptors: f64,
    pairs: Vec<f64>,
}

impl NativeNoisePower {
    fn finish(self, builtin: f64) -> f64 {
        self.pairs
            .into_iter()
            .fold(builtin + self.descriptors, |sum, p| sum + p)
    }

    fn accumulate(
        &mut self,
        sources: &[(String, u32, u32)],
        densities: &[f64],
        pair: Option<zams_osdi::DrainGate>,
        hz: f64,
        weight: &impl Fn(u32) -> crate::complex::ComplexSum,
    ) {
        debug_assert_eq!(sources.len(), densities.len());
        // Adjacent descriptors often share a branch. Its squared gain is
        // independent of polarity, but each PSD must still round separately.
        let mut previous = None;
        let mut transfer = |&(_, p, n): &(String, u32, u32)| {
            if let Some((a, b, gain)) = previous {
                if (p, n) == (a, b) || (p, n) == (b, a) {
                    return gain;
                }
            }
            let gain = weight(p).difference(weight(n)).norm2();
            previous = Some((p, n, gain));
            gain
        };

        // Batch independent products only. Carry the running sum across both
        // block and device boundaries in the original descriptor order.
        let (blocks, tail) = sources.as_chunks::<4>();
        let (psds, rest) = densities.as_chunks::<4>();
        for (block, psd) in blocks.iter().zip(psds) {
            let gains = block.each_ref().map(&mut transfer);
            let terms: [f64; 4] = std::array::from_fn(|i| psd[i] * gains[i]);
            for term in terms {
                self.descriptors += term;
            }
        }
        for (source, density) in tail.iter().zip(rest) {
            self.descriptors += density * transfer(source);
        }
        if let Some(pair) = pair {
            self.pairs
                .push(crate::noise::PairGain::new(pair, weight).at(hz).norm2());
        }
    }
}

impl Circuit {
    /// Whether the circuit has no delay history and all OSDI cards passed the
    /// unlimited memorylessness and snapshot replay probes.
    pub fn periodic_memoryless(&self) -> bool {
        !self.has_delay_history() && self.osdi_periodic_memoryless()
    }

    pub(super) fn osdi_periodic_memoryless(&self) -> bool {
        self.core
            .recipes
            .iter()
            .all(|(_, report)| report.periodic_memoryless())
    }

    // Only forced shooting checks the prescribed period separately. Allow
    // time dependence alone, keeping the history and replay requirements.
    pub(crate) fn forced_shooting_memoryless(&self) -> bool {
        !self.has_delay_history()
            && !self.core.osdi_accept
            && !self.core.osdi_events
            && !self.core.osdi_absdelay
            && self.core.recipes.iter().all(|(_, r)| {
                r.periodic_memoryless()
                    || (!r.time_independent
                        && r.unlimited_memoryless
                        && r.repeatable
                        && r.snapshot_replays
                        && r.limiter_replays)
            })
    }

    // Compare individual stamps before scatter so opposing currents cannot
    // cancel. Use private instances and hold the bias fixed across each pair.
    pub(super) fn osdi_forcing_repeats(&self, start: f64, period: f64, x: &[f64]) -> Result<bool> {
        if !self.core.osdi_may_depend_on_time {
            return Ok(true);
        }
        for (recipe, report) in self.core.recipes.iter() {
            let mut arena = recipe.build()?;
            if !arena.stamp_may_depend_on_time() {
                continue;
            }
            let map = arena.scatter();
            let local: Vec<_> = map
                .local_to_external
                .iter()
                .map(|&i| x[i as usize])
                .collect();
            // Both the current and slope can vanish at the starting bias.
            let mut excited = vec![0.; local.len()];
            for (i, &class) in map.slot_class.iter().enumerate() {
                if class == zams_osdi::SlotClass::Terminal {
                    excited[i] = 0.05 / (1 + i) as f64;
                }
            }
            let entry = arena.snapshot();
            let mut sample =
                |bias: &[f64], t: f64, reset: bool, values: &mut Vec<f64>| -> Result<()> {
                    if reset {
                        arena.restore(&entry).map_err(native_error)?;
                    }
                    let stamp = arena
                        .eval_with_gmin(bias, t, abi::ANALYSIS_TRAN, self.core.gmin)
                        .map_err(native_error)?;
                    values.clear();
                    for part in [stamp.f, stamp.q, stamp.jr, stamp.jq] {
                        values.extend_from_slice(part);
                    }
                    values.push(stamp.bound_step.unwrap_or(0.));
                    Ok(())
                };
            for bias in [&local, &excited] {
                let (mut a, mut b, mut replay) = (Vec::new(), Vec::new(), Vec::new());
                let mut errors = Vec::new();
                // Midpoints avoid sampling opposite sides of a clock edge
                // because of roundoff. Scale each coefficient independently.
                for i in 0..64 {
                    let t = start + period * ((i as f64 + 0.5) / 64.);
                    sample(bias, t + period, true, &mut b)?;
                    sample(bias, t, true, &mut a)?;
                    if !report.time_independent {
                        // A dependence on the previous evaluation time also
                        // fails the purity time probe. Exclude that history.
                        sample(bias, t + period, false, &mut replay)?;
                        if replay != b {
                            return Ok(false);
                        }
                    }
                    errors.resize(a.len(), (0_f64, 0_f64));
                    for ((scale, diff), (&u, &v)) in errors.iter_mut().zip(a.iter().zip(&b)) {
                        if !u.is_finite() || !v.is_finite() {
                            return Ok(false);
                        }
                        *scale = scale.max(u.abs()).max(v.abs());
                        *diff = diff.max((u - v).abs());
                    }
                }
                if errors.iter().any(|&(scale, diff)| diff > 1e-10 * scale) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    pub(crate) fn hash_noise_sources(&self, hash: &mut crate::fingerprint::Digest) {
        hash.numbers(&[self.core.temperature]);
        hash.word(self.core.resistors.len() as u64);
        if !self.core.resistor_noise_streams.is_empty() {
            hash.bytes(b"TICER resistor streams");
            hash.words(&self.core.resistor_noise_streams);
            for key in self.ticer_flicker_streams() {
                hash.word(key);
            }
        }
        for (&i, m) in &self.core.resistor_models {
            hash.bytes(b"resistor noise");
            hash.words(&[i as u64, m.enabled as u64]);
            hash.numbers(&[m.kf, m.af, m.ef, m.copies]);
        }
        if !self.core.resistor_temperatures.is_empty() {
            hash.bytes(b"local resistor temperatures");
            hash.word(self.core.resistor_temperatures.len() as u64);
            for (&index, &kelvin) in &self.core.resistor_temperatures {
                hash.words(&[index as u64, kelvin.to_bits()]);
            }
        }
        for &(p, n, r) in &self.core.resistors {
            hash.nodes(&[p, n]);
            hash.numbers(&[r]);
        }
    }

    fn noise_node(row: u32) -> Node {
        if row == abi::GROUND {
            GROUND
        } else {
            Node(row as usize)
        }
    }

    pub(super) fn native_noise_power(
        &self,
        builtin: f64,
        bias: &[f64],
        hz: f64,
        weight: impl Fn(u32) -> crate::complex::ComplexSum,
    ) -> Result<f64> {
        let workspace = self.workspace.lock().unwrap();
        let Some(native) = &workspace.native else {
            return Ok(builtin);
        };
        let mut pool = native.pool.lock().unwrap();
        let mut power = NativeNoisePower::default();
        let mut local = Vec::new();
        let grid = [hz];
        for arena in &mut pool.devices {
            local.clear();
            local.extend(
                arena
                    .scatter()
                    .local_to_external
                    .iter()
                    .map(|&row| bias[row as usize]),
            );
            let t = arena.noise_tape(&local, &grid).map_err(native_error)?;
            power.accumulate(
                t.sources(),
                t.densities(0).unwrap(),
                t.drain_gate,
                hz,
                &weight,
            );
        }
        Ok(power.finish(builtin))
    }

    pub(crate) fn require_clocked_declarations(&self) -> Result<()> {
        if self
            .core
            .devices
            .iter()
            .any(|d| d.0.noise_capability() == crate::NoiseCapability::Unknown)
        {
            return Err(error("unknown device noise capability"));
        }
        if let Some(native) = &mut self.workspace.lock().unwrap().native {
            for ((recipe, _), arena) in self
                .core
                .recipes
                .iter()
                .zip(&mut native.pool.lock().unwrap().devices)
            {
                if arena.noise_capability() != zams_osdi::NoiseCapability::WhiteOnly
                    && !arena.supports_bsim4_noise()
                    && !Self::supports_psp_flicker(recipe, arena)?
                    && !arena.supports_clocked_noise()
                {
                    arena
                        .require_white_noise_declarations()
                        .map_err(native_error)?;
                }
            }
            // A new held current is projected against the last accepted Q.
            // An affine Q can conflict with the native law on a clamped pin.
            // Bind this on declaration so a mid-cell restart gets it too.
            native.clocked_charge = self.core.native_storage.contains(&true);
        }
        Ok(())
    }

    fn supports_psp_flicker(recipe: &ArenaRecipe, arena: &mut OsdiArena) -> Result<bool> {
        Ok(recipe.library.is_pinned_psp103(&recipe.model)
            && arena
                .get_int_param(ParamScope::Model, "swgeo")
                .map_err(native_error)?
                == 1)
    }

    pub(crate) fn require_white_declarations(
        &self,
        analysis: &str,
        strict_descriptor: bool,
    ) -> Result<()> {
        if self.core.resistor_models.values().any(|m| m.kf != 0.) {
            return Err(error(format!(
                "{analysis} requires white sources, resistor KF declares 1/f noise"
            )));
        }
        if self.has_diode_flicker() {
            return Err(error(format!(
                "{analysis} does not support diode 1/f flicker noise"
            )));
        }
        self.require_native_white_declarations(strict_descriptor)?;
        for device in &self.core.devices {
            let reason = match device.0.noise_capability() {
                crate::NoiseCapability::WhiteOnly => continue,
                crate::NoiseCapability::Unknown => "unknown device noise capability",
                crate::NoiseCapability::Colored => "declared 1/f flicker or colored noise source",
            };
            return Err(error(format!("{analysis} requires white noise: {reason}")));
        }
        Ok(())
    }

    pub(crate) fn require_native_white_declarations(&self, strict_descriptor: bool) -> Result<()> {
        if let Some(native) = &self.workspace.lock().unwrap().native {
            for arena in &mut native.pool.lock().unwrap().devices {
                if !strict_descriptor
                    && arena.noise_capability() == zams_osdi::NoiseCapability::WhiteOnly
                {
                    continue;
                }
                arena
                    .require_white_noise_declarations()
                    .map_err(native_error)?;
            }
        }
        Ok(())
    }

    pub(super) fn visit_native_white_noise(
        &self,
        t: f64,
        bias: &[f64],
        analysis: &str,
        mut visit: impl FnMut(zams_osdi::WhiteNoiseSource),
    ) -> Result<()> {
        let workspace = self.workspace.lock().unwrap();
        let Some(native) = &workspace.native else {
            return Ok(());
        };
        for arena in &mut native.pool.lock().unwrap().devices {
            let local = arena
                .scatter()
                .local_to_external
                .iter()
                .map(|&row| bias[row as usize])
                .collect::<Vec<_>>();
            let sample = arena.white_noise(&local, t).map_err(native_error)?;
            if sample.has_nonzero_colored {
                return Err(error(format!(
                    "{analysis} requires colored OSDI noise (including 1/f) to be identically zero"
                )));
            }
            for source in sample.sources {
                visit(source);
            }
        }
        Ok(())
    }

    /// True when the default driven spectrum needs to omit model 1/f terms.
    pub fn has_model_flicker(&self) -> bool {
        self.has_diode_flicker()
            || self.core.resistor_models.values().any(|m| m.kf != 0.)
            || self.core.devices.iter().any(|d| {
                d.0.model_flicker() && d.0.noise_capability() == crate::NoiseCapability::Colored
            })
            || self
                .workspace
                .lock()
                .unwrap()
                .native
                .as_ref()
                .is_some_and(|native| {
                    native
                        .pool
                        .lock()
                        .unwrap()
                        .devices
                        .iter_mut()
                        .any(|a| a.noise_capability() == zams_osdi::NoiseCapability::Colored)
                })
    }

    pub(crate) fn periodic_device_noise(
        &self,
        t: f64,
        bias: &[f64],
    ) -> Result<Vec<crate::floquet::NoiseSource>> {
        self.periodic_model_noise(t, bias, true)
    }

    pub(crate) fn periodic_model_noise(
        &self,
        t: f64,
        bias: &[f64],
        flicker: bool,
    ) -> Result<Vec<crate::floquet::NoiseSource>> {
        self.periodic_noise_ids(t, bias, flicker, None)
    }

    pub(super) fn periodic_noise_ids(
        &self,
        t: f64,
        bias: &[f64],
        flicker: bool,
        mut ids: Option<&mut Vec<Arc<str>>>,
    ) -> Result<Vec<crate::floquet::NoiseSource>> {
        use crate::floquet::{NoiseSource, NoiseSpectrum};
        if self
            .core
            .devices
            .iter()
            .any(|d| d.0.noise_capability() == crate::NoiseCapability::Unknown)
        {
            return Err(error("unknown device noise capability"));
        }
        if !flicker
            && self.core.devices.iter().any(|d| {
                !d.0.model_flicker() && d.0.noise_capability() == crate::NoiseCapability::Colored
            })
        {
            return Err(error(
                "explicit flicker sources require --flicker or flicker=yes",
            ));
        }
        let mut sources = self.hb_local_noise(bias, flicker, ids.as_deref_mut())?;
        let workspace = self.workspace.lock().unwrap();
        let Some(native) = &workspace.native else {
            return Ok(sources);
        };
        for (instance, ((recipe, _), arena)) in self
            .core
            .recipes
            .iter()
            .zip(&mut native.pool.lock().unwrap().devices)
            .enumerate()
        {
            let local: Vec<_> = arena
                .scatter()
                .local_to_external
                .iter()
                .map(|&row| bias[row as usize])
                .collect();
            let sample = arena.periodic_noise(&local, t).map_err(native_error)?;
            if let Some(pair) = sample.drain_gate {
                if let Some(ids) = &mut ids {
                    ids.push(format!("osdi[{instance}].corl").into())
                }
                sources.push(NoiseSource {
                    rows: Vec::new(),
                    spectrum: NoiseSpectrum::DrainGate(pair),
                });
            }
            for white in sample.sources {
                if let Some(ids) = &mut ids {
                    ids.push(
                        format!(
                            "osdi[{instance}].{}[{}]",
                            white.name, white.descriptor_index
                        )
                        .into(),
                    )
                }
                sources.push(NoiseSource {
                    rows: white
                        .rows
                        .into_iter()
                        .map(|(n, w)| (Node(n as usize), w))
                        .collect(),
                    spectrum: NoiseSpectrum::White(white.density),
                });
            }
            if arena.noise_capability() == zams_osdi::NoiseCapability::WhiteOnly {
                if sample.has_nonzero_colored {
                    return Err(error("unexpected colored HB OSDI source"));
                }
                continue;
            }
            if !flicker && arena.noise_capability() == zams_osdi::NoiseCapability::Colored {
                continue;
            }
            if let Some(channel) = sample.bsim4_channel {
                let (p, n, law) = Self::bsim4_flicker(channel);
                if let Some(ids) = &mut ids {
                    ids.push(format!("osdi[{instance}].flicker[0]").into())
                }
                sources.push(NoiseSource::between(p, n, NoiseSpectrum::PowerLaw(law)));
                continue;
            }
            let laws = if Self::supports_psp_flicker(recipe, arena)? {
                Self::psp_flicker(arena, &local)?
            } else if arena.supports_power_laws() {
                Self::generic_flicker(sample.power_laws).collect()
            } else {
                return Err(error("unsupported colored HB OSDI noise"));
            };
            for (j, (p, n, law)) in laws.into_iter().enumerate() {
                if let Some(ids) = &mut ids {
                    ids.push(format!("osdi[{instance}].flicker[{j}]").into())
                }
                sources.push(NoiseSource::between(p, n, NoiseSpectrum::PowerLaw(law)));
            }
        }
        Ok(sources)
    }

    fn generic_flicker(
        laws: Vec<(u32, u32, f64, f64)>,
    ) -> impl Iterator<Item = (Node, Node, PowerLaw)> {
        laws.into_iter().map(|(p, n, pwr, exp)| {
            (
                Self::noise_node(p),
                Self::noise_node(n),
                PowerLaw { pwr, exp },
            )
        })
    }

    fn bsim4_flicker(channel: zams_osdi::Bsim4ChannelNoise) -> (Node, Node, PowerLaw) {
        (
            Self::noise_node(channel.drain),
            Self::noise_node(channel.source),
            PowerLaw {
                pwr: channel.flicker,
                exp: channel.exponent,
            },
        )
    }

    // The pinned PSP103 global card uses EFO/EFEDGEO for the two
    // DI-SI power laws. Read their 1 Hz powers in descriptor order.
    fn psp_flicker(arena: &mut OsdiArena, local: &[f64]) -> Result<Vec<(Node, Node, PowerLaw)>> {
        let tape = arena.noise_tape(local, &[1.]).map_err(native_error)?;
        let mut laws = Vec::with_capacity(2);
        for ((name, p, n), &pwr) in tape.sources().iter().zip(tape.densities(0).unwrap()) {
            let key = match name.as_str() {
                "flicker" => "efo",
                "flickeredge" => "efedgeo",
                _ => continue,
            };
            let exp = arena
                .get_real_param(ParamScope::Model, key)
                .map_err(native_error)?;
            if !exp.is_finite() {
                return Err(error("invalid PSP103 flicker exponent"));
            }
            laws.push((
                Self::noise_node(*p),
                Self::noise_node(*n),
                PowerLaw {
                    pwr,
                    exp: exp.max(0.),
                },
            ));
        }
        if laws.len() != 2 {
            return Err(error("missing PSP103 flicker descriptors"));
        }
        Ok(laws)
    }

    pub(super) fn native_phase_noise_power(
        &self,
        t: f64,
        bias: &[f64],
        current: &[f64],
    ) -> Result<f64> {
        let mut power = 0.;
        self.visit_native_white_noise(t, bias, "phase diffusion", |source| {
            let gain: f64 = source
                .rows
                .iter()
                .map(|&(row, weight)| {
                    weight * crate::voltage(current, self.residual_row(Node(row as usize)))
                })
                .sum();
            power += source.density * gain * gain;
        })?;
        Ok(power)
    }

    // Exactly one key per bound resistor law. An unbound suffix, including
    // all diode and device laws, uses the ordinary law indices.
    pub(crate) fn ticer_flicker_streams(&self) -> impl Iterator<Item = u64> + '_ {
        flicker_resistors(&self.core.resistor_models)
            .map_while(|i| self.core.resistor_noise_streams.get(i).copied())
            .map(ticer_flicker_key)
            .fuse()
    }

    pub(crate) fn transient_device_noise(
        &self,
        bias: &[f64],
        mut flicker: crate::noise::Flicker<'_>,
    ) -> Result<Vec<(Node, Node, f64)>> {
        use crate::noise::Flicker;
        let mut sources = Vec::new();
        if let Flicker::Collect(laws) = &mut flicker {
            for i in flicker_resistors(&self.core.resistor_models) {
                let (p, n, _) = self.resistor_noise(i);
                laws.push((p, n, self.resistor_flicker(i, bias)));
            }
            for d in &self.core.diodes {
                if d.kf != 0. {
                    laws.push((
                        d.p,
                        d.n,
                        PowerLaw {
                            pwr: d.kf * detmath::pow(d.current(bias).abs(), d.af),
                            exp: 1.,
                        },
                    ));
                }
            }
        }
        for device in &self.core.devices {
            let local = terminal_bias(device.0.as_ref(), bias);
            match &mut flicker {
                Flicker::Collect(laws) => laws.extend(device.flicker_sources(&local, bias.len())?),
                Flicker::OmitModel if device.0.model_flicker() => {}
                _ => device
                    .require_white(&local, bias.len(), "transient white noise")
                    .map_err(|e| error(format!("{FATAL_PREFIX} {e}")))?,
            }
            let white = device
                .white_sources(&local, bias.len())
                .map_err(|e| error(format!("{FATAL_PREFIX} {e}")))?;
            sources.extend(white);
        }
        Ok(sources)
    }

    pub(crate) fn add_white_noise(
        &self,
        config: &crate::Config,
        interval: std::ops::Range<f64>,
        x: &[f64],
        device_sources: &[(Node, Node, f64)],
        k: f64,
        history: &mut [f64],
    ) -> Result<f64> {
        use crate::noise::{sqrt_seconds, wiener};
        let Some(seed) = config.noise_seed() else {
            return Ok(0.);
        };
        let (t, end) = (interval.start, interval.end);
        if !(t >= 0. && end <= (1_u64 << 48) as f64) {
            return Err(error("Wiener interval outside fixed-point time range"));
        }
        let charge = |source, density: f64| {
            k * (detmath::sqrt(0.5 * density) * sqrt_seconds(wiener(seed, source, t, end)))
        };
        self.scatter_white_noise(t, x, device_sources, None, history, |i, p| {
            charge(i, p) * config.noise_scale
        })
    }

    pub(crate) fn scatter_white_noise(
        &self,
        t: f64,
        x: &[f64],
        device_sources: &[(Node, Node, f64)],
        mut clock: Option<&mut crate::noise::ClockSources>,
        history: &mut [f64],
        draw: impl Fn(u64, f64) -> f64,
    ) -> Result<f64> {
        let mut add = |n, value| inject(history, self.residual_row(n), value);
        // Reserve even streams for primitive resistors. OSDI streams use an
        // instance in netlist order and the original descriptor source index.
        if self.core.temperature < 0. || !self.core.temperature.is_finite() {
            return Err(error("invalid resistor noise temperature"));
        }
        for i in 0..self.core.resistors.len() {
            let (p, n, density) = self.resistor_noise(i);
            if self.residual_row(p) == self.residual_row(n) {
                continue;
            }
            let stream = self
                .core
                .resistor_noise_streams
                .get(i)
                .copied()
                .unwrap_or(2 * i as u64);
            let value = draw(stream, density);
            add(p, value);
            add(n, -value);
        }
        for (i, switch) in self.switches.iter().enumerate() {
            let (p, n, density) = self.switch_noise(i, switch);
            if self.residual_row(p) == self.residual_row(n) {
                continue;
            }
            let stream = 2 * (self.core.resistors.len() + i) as u64;
            let value = draw(stream, density);
            add(p, value);
            add(n, -value);
        }
        // Each diode or device source gets an even stream after resistors and switches.
        // Series-resistance noise was already injected by the resistor loop.
        let mut stream = 2 * (self.core.resistors.len() + self.switches.len()) as u64;
        let mut add_source = |p, n, density| {
            if self.residual_row(p) != self.residual_row(n) {
                let value = draw(stream, density);
                add(p, value);
                add(n, -value);
            }
            stream += 2;
        };
        for diode in &self.core.diodes {
            add_source(
                diode.p,
                diode.n,
                crate::device::shot_noise(diode.current(x)),
            );
        }
        for &(p, n, density) in device_sources {
            add_source(p, n, density);
        }
        // Append one independent stream per termination. Reserve silent ports'
        // slots so enabling one cannot change the realizations of the others.
        for (_, (p, n, density)) in self.rf_port_noise() {
            if !density.is_finite() {
                return Err(error("non-finite RF port noise density"));
            }
            add_source(p, n, density);
        }
        let mut max_c2 = 0_f64;
        if !self.core.layouts.is_empty() {
            let workspace = self.workspace.lock().unwrap();
            let native = workspace.native.as_ref().unwrap();
            let mut arenas = native.pool.lock().unwrap();
            // Evaluate in independent arenas, then scatter in netlist order
            // so workers cannot change the order of floating-point additions.
            arenas.sample_white_noise(native.workers, x, t, clock.as_ref().map(|c| c.band))?;
            let Arenas { devices, noise, .. } = &mut *arenas;
            let samples = noise
                .iter_mut()
                .flat_map(|slot| slot.get_mut().unwrap().samples.drain(..));
            for (i, (arena, sample)) in devices.iter_mut().zip(samples).enumerate() {
                if let (Some(clock), Some(pair)) = (clock.as_mut(), sample.drain_gate) {
                    clock.pairs.push((i, pair));
                }
                let flicker = clock.as_mut().filter(|c| c.flicker);
                if let Some(clock) = flicker
                    .filter(|_| arena.noise_capability() == zams_osdi::NoiseCapability::Colored)
                {
                    clock.tables.extend(sample.tables);
                    if let Some(channel) = sample.bsim4_channel {
                        clock.laws.push(Self::bsim4_flicker(channel));
                    } else if Self::supports_psp_flicker(&self.core.recipes[i].0, arena)? {
                        let local: Vec<_> = arena
                            .scatter()
                            .local_to_external
                            .iter()
                            .map(|&row| x[row as usize])
                            .collect();
                        clock.laws.extend(Self::psp_flicker(arena, &local)?);
                    } else {
                        clock.laws.extend(Self::generic_flicker(sample.power_laws));
                    }
                } else if sample.has_nonzero_colored {
                    return Err(error(format!(
                        "{FATAL_PREFIX} transient white noise requires colored OSDI noise (including 1/f) on instance {i} to be identically zero"
                    )));
                }
                max_c2 = max_c2.max(sample.c_igid_squared.unwrap_or(0.));
                for src in sample.sources {
                    if src.density == 0. || src.rows.is_empty() {
                        continue;
                    }
                    let stream = ((i as u64) << 33) | ((src.descriptor_index as u64) << 1) | 1;
                    let value = draw(stream, src.density);
                    for (n, gain) in src.rows {
                        add(Node(n as usize), gain * value);
                    }
                }
            }
        }
        Ok(max_c2)
    }

    /// Rebuild a private probe with the assembled instance's model defaults,
    /// scoped simulator options and external row mapping. Sampling it cannot
    /// change the live device history.
    pub fn osdi_probe_arena(&self, instance: usize) -> Result<OsdiArena> {
        let (recipe, _) = self
            .core
            .recipes
            .get(instance)
            .ok_or_else(|| error(format!("unknown OSDI instance {instance}")))?;
        recipe.build()
    }

    /// Qualification used by this circuit, including its own witness.
    /// Reading it performs no setup or additional cache lookup.
    pub fn osdi_qualification(&self, instance: usize) -> Option<&zams_osdi::PurityReport> {
        self.core.recipes.get(instance).map(|(_, report)| report)
    }

    /// Temperature passed to setup_instance, including SPICE BSIM overrides.
    pub fn osdi_temperature_c(&self, instance: usize) -> Option<f64> {
        Some(self.core.recipes.get(instance)?.0.temp_c)
    }

    /// Descriptor selected at assembly, including resolution of generic BSIM cards.
    /// Instance indices follow the same order as [Self::dc_opvars].
    pub fn osdi_model_info(&self, instance: usize) -> Option<zams_osdi::ModelInfo<'_>> {
        let recipe = &self.core.recipes.get(instance)?.0;
        recipe
            .library
            .model_info()
            .find(|m| m.name.eq_ignore_ascii_case(&recipe.model))
    }

    pub(super) fn osdi_pin_count(&self, index: usize) -> Option<usize> {
        Some(self.core.recipes.get(index)?.0.terminals.len())
    }

    /// Map an external current name to its physical descriptor pin.
    pub fn osdi_current_pin(&self, index: usize, name: &str) -> Option<usize> {
        let recipe = &self.core.recipes.get(index)?.0;
        let pins = recipe.library.terminal_names(&recipe.model)?;
        let pins = &pins[..pins.len().min(recipe.terminals.len())];
        if let Ok(roles) = recipe.library.mos_roles(&recipe.model) {
            if let Some(i) = ["id", "ig", "is", "ib"].iter().position(|&s| s == name) {
                return Some(roles.dgsb[i]).filter(|&p| p < pins.len());
            }
        }
        if name == "i" && pins.len() == 2 {
            return Some(0);
        }
        let terminal = name.strip_prefix('i')?;
        pins.iter().position(|s| s.eq_ignore_ascii_case(terminal))
    }

    /// External D/G/S/B nodes as bound to the selected descriptor, before
    /// circuit ties. An N card alone says nothing about terminal roles.
    pub fn osdi_mos_terminals(&self, instance: usize) -> Option<[Node; 4]> {
        let recipe = &self.core.recipes.get(instance)?.0;
        let roles = recipe.library.mos_roles(&recipe.model).ok()?;
        roles
            .dgsb
            .iter()
            .all(|&i| i < recipe.terminals.len())
            .then(|| {
                roles.dgsb.map(|i| match recipe.terminals[i] {
                    abi::GROUND => GROUND,
                    pin => Node(pin as usize),
                })
            })
    }

    /// Observe a native instance at a converged time-zero operating point.
    /// Instances follow OSDI assembly order, including flattened subcircuits.
    /// For bsim4va without native outputs, signed terminal currents, voltages,
    /// charges, gm, gds, gmbs and the gate capacitance row come from its stamps.
    /// Internal Vth, Vdsat and region remain absent.
    pub fn dc_opvars<const N: usize>(
        &self,
        instance: usize,
        x: &[f64],
        names: [&str; N],
    ) -> Result<[Option<f64>; N]> {
        self.read_opvars(instance, x, None, names, true)
    }

    /// Sample instantaneous operating-point outputs at the supplied print time.
    /// PSP103 pin saves include all copies and follow the model polarity convention.
    pub fn opvars_at<const N: usize>(
        &self,
        instance: usize,
        x: &[f64],
        bias: impl Into<zams_osdi::SavedBias>,
        names: [&str; N],
    ) -> Result<[Option<f64>; N]> {
        self.read_opvars(instance, x, Some(bias.into()), names, true)
    }

    /// Like dc_opvars, with nulls for non-finite optional scalar outputs.
    pub fn info_opvars<const N: usize>(
        &self,
        instance: usize,
        x: &[f64],
        names: [&str; N],
    ) -> Result<[Option<f64>; N]> {
        self.read_opvars(instance, x, None, names, false)
    }

    fn read_opvars<const N: usize>(
        &self,
        instance: usize,
        x: &[f64],
        saved: Option<zams_osdi::SavedBias>,
        names: [&str; N],
        strict: bool,
    ) -> Result<[Option<f64>; N]> {
        if x.len() != self.core.init.len() {
            return Err(error("DC opvar bias has the wrong dimension"));
        }
        let w = self.workspace.lock().unwrap();
        let native = w
            .native
            .as_ref()
            .ok_or_else(|| error("no OSDI instances"))?;
        let mut pool = native.pool.lock().unwrap();
        let arena = pool
            .devices
            .get_mut(instance)
            .ok_or_else(|| error("unknown OSDI instance index"))?;
        let local: Vec<_> = arena
            .scatter()
            .local_to_external
            .iter()
            .map(|&row| x[row as usize])
            .collect();
        if let Some(bias) = saved {
            arena.opvars_at(&local, bias, names)
        } else if strict {
            arena.dc_opvars(&local, names)
        } else {
            arena.info_opvars(&local, names)
        }
        .map_err(native_error)
    }

    fn op_model(&self, instance: usize) -> Result<&str> {
        self.core
            .recipes
            .get(instance)
            .map(|(recipe, _)| recipe.model.as_ref())
            .ok_or_else(|| error("unknown OSDI instance index"))
    }

    // Read the configured scalar so aliases and inherited X multipliers
    // follow exactly the same path as the instance stamp.
    fn instance_factor(&self, instance: usize, key: &str) -> Result<f64> {
        use zams_osdi::OsdiError;
        let w = self.workspace.lock().unwrap();
        let native = w
            .native
            .as_ref()
            .ok_or_else(|| error("no OSDI instances"))?;
        let mut pool = native.pool.lock().unwrap();
        let arena = pool
            .devices
            .get_mut(instance)
            .ok_or_else(|| error("unknown OSDI instance index"))?;
        match arena.get_real_param(ParamScope::Instance, key) {
            Ok(value) => Ok(value),
            Err(OsdiError::UnknownParam(_)) => Ok(1.),
            Err(OsdiError::UnsupportedFeature(_)) => arena
                .get_int_param(ParamScope::Instance, key)
                .map(f64::from)
                .map_err(native_error),
            Err(e) => Err(native_error(e)),
        }
    }

    /// Physical copies for drawn width. PSP's own MULT is independent
    /// of the simulator multiplier and already enters its native outputs.
    pub fn osdi_width_multiplier(&self, instance: usize) -> Result<f64> {
        let model = self.op_model(instance)?;
        let m = self.instance_factor(instance, "$mfactor")?;
        if zams_osdi::mos::is_psp103(model) {
            Ok(m * self.instance_factor(instance, "mult")?)
        } else if m == 0. && model.eq_ignore_ascii_case("bsim4_ecl") {
            // Berkeley leaves an unspecified M input slot at zero. Explicit
            // nonpositive values are rejected during setup.
            Ok(1.)
        } else {
            Ok(m)
        }
    }

    /// Copies still missing from native small-signal outputs. Berkeley BSIM and
    /// VBIC already include them, as do terminal currents and AC stamps.
    pub fn osdi_opvar_scale(&self, instance: usize) -> Result<f64> {
        let model = self.op_model(instance)?;
        if zams_osdi::mos::is_bsim4(model)
            || zams_osdi::mos::is_bsim3(model)
            || zams_osdi::vbic_module(model).is_some()
        {
            Ok(1.)
        } else {
            self.instance_factor(instance, "$mfactor")
        }
    }

    /// Custom MOS outputs can include the multiplier themselves. For
    /// parallel copies use the same unambiguous terminal stamp in all tables.
    /// Keep the native intrinsic quantities for known per-copy descriptors.
    pub fn osdi_use_mos_stamp(&self, instance: usize, scale: f64) -> Result<bool> {
        let model = self.op_model(instance)?;
        Ok(scale != 1.
            && !zams_osdi::mos::is_psp103(model)
            && !["bsimbulk", "bsimcmg_va", "bsimsoi_va"]
                .iter()
                .any(|name| model.eq_ignore_ascii_case(name))
            && self.osdi_mos_terminals(instance).is_some())
    }

    /// PSP103 exports vdss and ide (active drain current per copy). Its
    /// normalized vgt and vsat distinguish cutoff (0), linear (1), and saturation (2).
    /// Other models use their native region code. With |Id| <= abstol the
    /// gm/|Id| ratio is unresolved.
    pub fn mos_operating_point(&self, instance: usize, x: &[f64]) -> Result<MosOperatingPoint> {
        let psp = zams_osdi::mos::is_psp103(self.op_model(instance)?);
        let scale = self.osdi_opvar_scale(instance)?;
        let [gm, gds, vth, vdsat, cgg, id, region, vgt, vsat] = self.dc_opvars(
            instance,
            x,
            [
                "gm",
                "gds",
                "vth",
                if psp { "vdss" } else { "vdsat" },
                "cgg",
                if psp { "ide" } else { "id" },
                "region",
                "vgt",
                "vsat",
            ],
        )?;
        let [gm, gds, cgg] = if self.osdi_use_mos_stamp(instance, scale)? {
            let (caps, gm_total, gds_total) = self.osdi_mos_admittance(instance, x)?;
            [
                gm.map(|_| gm_total),
                gds.map(|_| gds_total),
                cgg.and(Some(caps.cgg()?)),
            ]
        } else {
            [gm, gds, cgg].map(|v| v.map(|v| v * scale))
        };
        let id = if psp { id.map(|v| v * scale) } else { id };
        let region = if psp {
            vgt.zip(vsat).map(|(drive, margin)| {
                if drive <= 0. {
                    0.
                } else if margin < 0. {
                    1.
                } else {
                    2.
                }
            })
        } else {
            region
        };
        let gm_over_id = gm
            .zip(id)
            .filter(|(_, current)| current.abs() > self.current_tolerance())
            .map(|(gm, current)| gm / current.abs())
            .filter(|ratio| ratio.is_finite());
        Ok(MosOperatingPoint {
            gm,
            gds,
            vth,
            vdsat,
            cgg,
            region,
            id,
            gm_over_id,
        })
    }
}
#[derive(Clone, Debug)]
pub(super) struct VoltageSwitch {
    instance: usize,
    flow: usize,
    pins: [Node; 2],
}

impl Circuit {
    fn native_switches(&self) -> &[VoltageSwitch] {
        self.core.plans.native_switches.get_or_init(|| {
            let mut switches = Vec::new();
            for (instance, device) in self.core.layouts.iter().enumerate() {
                for &(flow, pins) in &device.layout.voltage_switches {
                    switches.push(VoltageSwitch {
                        instance,
                        flow,
                        pins: pins.map(|slot| {
                            if slot == abi::GROUND {
                                GROUND
                            } else {
                                Node(device.rows[slot as usize])
                            }
                        }),
                    });
                }
            }
            switches
        })
    }

    pub(crate) fn native_voltage_steps(
        &self,
        end: f64,
        first: &[f64],
        last: &[f64],
    ) -> Result<Vec<Node>> {
        let mut steps = Vec::new();
        let tol = self.core.tolerances[2];
        for &VoltageSwitch {
            instance,
            flow,
            pins: [p, n],
        } in self.native_switches()
        {
            let drop = |x| voltage(x, p) - voltage(x, n);
            let change = (drop(last) - drop(first)).abs();
            if change <= tol {
                continue;
            }
            // Compare the two control levels at one time, holding the
            // old output voltage and zero branch current. Closing a relay
            // imposes the full voltage change. Releasing it leaves I = 0.
            // A private probe cannot advance the accepted native history.
            let mut probe = self.osdi_probe_arena(instance)?;
            if needs_snapshot(&probe) {
                continue;
            }
            let rows = self.core.layouts[instance].rows();
            let mut local: Vec<_> = rows.iter().map(|&i| first[i]).collect();
            local[flow] = 0.;
            let mut residual = |bias: &[f64]| -> Result<f64> {
                let out = probe
                    .eval_dae_with_gmin(bias, end, abi::ANALYSIS_TRAN, self.core.gmin, false)
                    .map_err(native_error)?;
                Ok(out.f[flow])
            };
            let before = residual(&local)?;
            for (slot, &i) in rows.iter().enumerate() {
                if slot != flow && i != p.0 && i != n.0 {
                    local[slot] = last[i];
                }
            }
            let imposed = (residual(&local)? - before).abs();
            if imposed > tol && (imposed - change).abs() <= tol {
                steps.push(Node(rows[flow]));
            }
        }
        Ok(steps)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Layout {
    node_mapping: Vec<u32>,
    internal: Vec<bool>,
    flow_slots: Vec<u32>,
    voltage_switches: Vec<(usize, [u32; 2])>,
    non_electrical_slots: Vec<u32>,
    thermal_slots: Vec<u32>,
    absolute_storage: Vec<u32>,
    names: Vec<String>,
    entries: Vec<(u32, u32, bool)>,
    // Shared by all instances of the same compact descriptor mapping.
    active_entries: Vec<usize>,
    active_columns: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct BoundLayout {
    layout: Arc<Layout>,
    rows: Arc<[usize]>,
    charge_conserved: bool,
}

/// Condense stores sorted interior rows followed by sorted boundary rows.
pub(super) struct PrivateDeviceBlock<'a> {
    pub(super) interior: &'a [usize],
    pub(super) boundary: &'a [usize],
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct ReducedStamp {
    pub(super) entry: usize,
    pub(super) red_row: u32,
    pub(super) red_col: u32,
}

#[derive(Debug, PartialEq, Eq)]
pub(super) enum OsdiBoundaryOwnership {
    ClassA {
        // Residual destinations in compact slot order. Keep every active
        // descriptor entry, including repeated contributions from tied pins.
        red_rows: Vec<u32>,
        stamps: Vec<ReducedStamp>,
    },
    ClassB {
        block_id: usize,
        // Compact device slot -> block offset (interior, then boundary).
        local_rows: Vec<usize>,
    },
    ClassC,
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct ReducedDevicePlan {
    pub(super) devices: Vec<OsdiBoundaryOwnership>,
    pub(super) eligible_for_reduced_newton: bool,
    n_red: usize,
    // Condense block ID -> reduced destinations in block boundary order.
    boundaries: Vec<Vec<u32>>,
    // Chunks with private devices use their own compact voltage bindings.
    gathers: Vec<ChunkGather>,
    // The circuit driver numbers its private blocks in device order.
    // Uniform five-row banks can stream corrections in that same order.
    five: Vec<FivePins>,
    // Compile symbolic offsets now. The driver freezes its matrix later,
    // so the first packed stamp must still verify the actual layout.
    pattern: Option<tape::Pattern>,
    jac_slots: std::sync::OnceLock<JacobianSlots>,
}

#[derive(Debug, PartialEq, Eq)]
struct FivePins {
    rows: [u32; 4],
    len: u8,
}

impl FivePins {
    fn bind(devices: &[OsdiBoundaryOwnership], boundaries: &[Vec<u32>]) -> Vec<Self> {
        devices
            .iter()
            .enumerate()
            .map(|(i, device)| {
                let OsdiBoundaryOwnership::ClassB {
                    block_id,
                    local_rows,
                } = device
                else {
                    return None;
                };
                let pins = &boundaries[*block_id];
                if *block_id != i
                    || local_rows.len() != 5 + pins.len()
                    || !(1..=4).contains(&pins.len())
                {
                    return None;
                }
                let mut rows = [0; 4];
                rows[..pins.len()].copy_from_slice(pins);
                Some(Self {
                    rows,
                    len: pins.len() as u8,
                })
            })
            .collect::<Option<_>>()
            .unwrap_or_default()
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
struct ChunkGather {
    schur5: u16,
    boundary: Vec<u32>,
    // Lane, original block ID and private voltage count, in device order.
    blocks: Vec<(usize, usize, usize)>,
    stamps: scatter::PrivateScatter,
    tape: Vec<tape::Op>,
    direct: bool,
    // Compact slot bindings in callback order. A pure Class A chunk
    // addresses the original reduced vector directly.
    rows: Vec<u32>,
    offsets: [usize; REDUCED_CHUNK + 1],
    len: usize,
}

impl ChunkGather {
    fn new(devices: &[OsdiBoundaryOwnership], boundaries: &[Vec<u32>]) -> Self {
        let mut gather = Self::default();
        if devices
            .iter()
            .all(|d| matches!(d, OsdiBoundaryOwnership::ClassA { .. }))
        {
            for (j, device) in devices.iter().enumerate() {
                if let OsdiBoundaryOwnership::ClassA { red_rows, .. } = device {
                    gather.rows.extend(red_rows);
                    gather.offsets[j + 1] = gather.rows.len();
                }
            }
            return gather;
        }
        for device in devices {
            match device {
                OsdiBoundaryOwnership::ClassA { red_rows, .. } => gather.boundary.extend(red_rows),
                OsdiBoundaryOwnership::ClassB { block_id, .. } => {
                    gather.boundary.extend(&boundaries[*block_id])
                }
                OsdiBoundaryOwnership::ClassC => return Self::default(),
            }
        }
        gather.boundary.sort_unstable();
        gather.boundary.dedup();
        let index = |r: &u32| gather.boundary.binary_search(r).unwrap() as u32;
        gather.len = gather.boundary.len();
        for (lane, device) in devices.iter().enumerate() {
            match device {
                OsdiBoundaryOwnership::ClassA { red_rows, .. } => {
                    gather.rows.extend(red_rows.iter().map(index));
                }
                OsdiBoundaryOwnership::ClassB {
                    block_id,
                    local_rows,
                } => {
                    let boundary = &boundaries[*block_id];
                    let ni = local_rows.len() - boundary.len();
                    let base = gather.len;
                    gather.blocks.push((lane, *block_id, ni));
                    gather.len += ni;
                    gather.rows.extend(local_rows.iter().map(|&r| {
                        if r < ni {
                            (base + r) as u32
                        } else {
                            index(&boundary[r - ni])
                        }
                    }));
                }
                OsdiBoundaryOwnership::ClassC => unreachable!(),
            }
            gather.offsets[lane + 1] = gather.rows.len();
        }
        gather
    }

    fn fill(&self, first: usize, step: &ReducedStep<'_>, dst: &mut [f64]) {
        let (red, mut private) = dst.split_at_mut(self.boundary.len());
        for (v, &row) in red.iter_mut().zip(&self.boundary) {
            *v = step.x[row as usize];
        }
        if !self.tape.is_empty() {
            for (dst, block) in private
                .as_chunks_mut::<5>()
                .0
                .iter_mut()
                .zip(&step.private[first..])
            {
                dst.copy_from_slice(block.as_ref().unwrap().x);
            }
            return;
        }
        for &(_, id, n) in &self.blocks {
            let (x, rest) = private.split_at_mut(n);
            x.copy_from_slice(step.private[id].as_ref().unwrap().x);
            private = rest;
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
struct JacobianSlots {
    scatter: Arc<ReducedScatter>,
    nnz: usize,
    first_row: usize,
    base: usize,
}

impl JacobianSlots {
    fn matches(&self, jac: &Matrix) -> bool {
        jac.nnz() == self.nnz && jac.row(self.first_row).as_ptr().addr() == self.base
    }
}

use scatter::ReducedScatter;

impl ReducedDevicePlan {
    // One visit per active Class A descriptor or row-major Schur entry.
    fn visit_pairs(&self, mut bind: impl FnMut(u32, u32) -> Option<()>) -> Option<()> {
        for device in &self.devices {
            match device {
                OsdiBoundaryOwnership::ClassA { stamps, .. } => {
                    for s in stamps {
                        bind(s.red_row, s.red_col)?;
                    }
                }
                OsdiBoundaryOwnership::ClassB { block_id, .. } => {
                    let boundary = &self.boundaries[*block_id];
                    for &r in boundary {
                        for &c in boundary {
                            bind(r, c)?;
                        }
                    }
                }
                OsdiBoundaryOwnership::ClassC => unreachable!(),
            }
        }
        Some(())
    }

    fn bind_jacobian(&self, jac: &mut Matrix) -> Option<JacobianSlots> {
        let first_row = (0..jac.dim()).find(|&i| !jac.row(i).is_empty())?;
        let col = jac.row(first_row)[0].0;
        // Standalone evaluations can start with an unpacked, incomplete
        // matrix. Only the frozen device matrix has stable flat slots.
        jac.checked_entry_mut(first_row, col)?;
        let scatter = if let Some(pattern) = self.pattern.as_ref().filter(|p| p.matches(jac)) {
            Arc::clone(&pattern.scatter)
        } else {
            let mut slots = Vec::new();
            self.visit_pairs(|r, c| {
                let row = r as usize;
                let offset = jac
                    .row(row)
                    .binary_search_by_key(&(c as usize), |p| p.0)
                    .ok()?;
                slots.push(u32::try_from(jac.row_slots(row).start + offset).ok()?);
                Some(())
            })?;
            Arc::new(ReducedScatter::new(self, jac.nnz(), &slots))
        };
        Some(JacobianSlots {
            scatter,
            nnz: jac.nnz(),
            first_row,
            base: jac.row(first_row).as_ptr().addr(),
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn stamp_reduced(
        &self,
        outputs: &[ReducedOutput],
        scratch: &mut ReducedScratch,
        rhs: &mut [f64],
        jac: Option<&mut Matrix>,
        workers: usize,
        k: f64,
        dispatch: Option<&mut shadow::Dispatch>,
    ) -> Result<()> {
        let _scatter = crate::profiling::Stage::Scatter.enter();
        let workers = workers_for(workers, outputs.len(), 64);
        let slopes = &scratch.physical.devices;
        if let Some(jac) = jac {
            if self.jac_slots.get().is_none() {
                if let Some(slots) = self.bind_jacobian(jac) {
                    let _ = self.jac_slots.set(slots);
                }
            }
            if let Some(map) = self.jac_slots.get().filter(|m| m.matches(jac)) {
                return map.scatter.run(
                    outputs,
                    slopes,
                    rhs,
                    jac.entries_mut(),
                    workers,
                    &scratch.summaries,
                    k.to_bits(),
                    &mut scratch.scatter,
                    dispatch,
                );
            }
            // An unpacked or alternate standalone matrix has no stable offsets.
            scratch.scatter.invalidate();
            if scratch.scatter.five.is_empty() {
                self.scatter_reduced::<true>(outputs, slopes, rhs, |r, c, v| {
                    jac.add(r as usize, c as usize, v);
                });
            } else {
                for (tile, pins) in scratch
                    .scatter
                    .five
                    .iter()
                    .zip(self.five.chunks(REDUCED_CHUNK))
                {
                    tile.add_rhs(pins, rhs);
                    tile.add_matrix(pins, jac);
                }
            }
            return Ok(());
        }

        // Keep short residual streams on the caller. A long stream can
        // reuse the compiled row destinations even without a new matrix.
        let packed = !scratch.scatter.five.is_empty();
        let serial = dispatch.is_none()
            && (workers == 1 || outputs.len() <= REDUCED_CHUNK * crate::linear::INLINE_JOBS);
        if packed || (workers > 1 && rhs.len() > 32) {
            if let Some(map) = self.jac_slots.get() {
                return map.scatter.run(
                    outputs,
                    slopes,
                    rhs,
                    &mut [],
                    if packed && serial { 1 } else { workers },
                    &scratch.summaries,
                    k.to_bits(),
                    &mut scratch.scatter,
                    dispatch,
                );
            }
        }
        if packed {
            for (tile, pins) in scratch
                .scatter
                .five
                .iter()
                .zip(self.five.chunks(REDUCED_CHUNK))
            {
                tile.add_rhs(pins, rhs);
            }
        } else {
            self.scatter_reduced::<false>(outputs, slopes, rhs, |_, _, _| {});
        }
        Ok(())
    }

    fn scatter_reduced<const JACOBIAN: bool>(
        &self,
        outputs: &[ReducedOutput],
        slopes: &[DeviceSlopes],
        rhs: &mut [f64],
        mut add: impl FnMut(u32, u32, f64),
    ) {
        for ((device, dst), slopes) in self.devices.iter().zip(outputs).zip(slopes) {
            match device {
                OsdiBoundaryOwnership::ClassA { red_rows, stamps } => {
                    for (&r, &value) in red_rows.iter().zip(&dst.local) {
                        rhs[r as usize] += value;
                    }
                    if JACOBIAN {
                        for s in stamps {
                            add(s.red_row, s.red_col, slopes.combined[s.entry]);
                        }
                    }
                }
                OsdiBoundaryOwnership::ClassB {
                    block_id,
                    local_rows,
                } => {
                    let boundary = &self.boundaries[*block_id];
                    let n = local_rows.len();
                    let ni = n - boundary.len();
                    for (&r, row) in boundary.iter().zip(dst.local.chunks_exact(n + 1).skip(ni)) {
                        rhs[r as usize] += row[n];
                        if JACOBIAN {
                            for (&c, &v) in boundary.iter().zip(&row[ni..n]) {
                                add(r, c, v);
                            }
                        }
                    }
                }
                OsdiBoundaryOwnership::ClassC => unreachable!(),
            }
        }
    }

    // The row maps must agree and number the reduced domain exactly once.
    // Missing block ownership is allowed for passive mesh interiors.
    fn interior_owners(
        dim: usize,
        kept_nodes: &[bool],
        full_to_red: &[Option<u32>],
        blocks: &[Option<PrivateDeviceBlock<'_>>],
    ) -> Option<Vec<Option<usize>>> {
        if kept_nodes.len() != dim || full_to_red.len() != dim {
            return None;
        }
        let mut used = vec![false; kept_nodes.iter().filter(|&&kept| kept).count()];
        for (&kept, &red) in kept_nodes.iter().zip(full_to_red) {
            if kept != red.is_some() {
                return None;
            }
            if let Some(r) = red {
                let slot = used.get_mut(r as usize)?;
                if *slot {
                    return None;
                }
                *slot = true;
            }
        }
        let mut owner = vec![None; dim];
        for (id, block) in blocks.iter().enumerate() {
            let Some(block) = block else { continue };
            for &row in block.interior {
                if *kept_nodes.get(row)? || owner[row].replace(id).is_some() {
                    return None;
                }
            }
            for &row in block.boundary {
                if !*kept_nodes.get(row)? {
                    return None;
                }
            }
        }
        Some(owner)
    }

    /// Inspect immutable bindings in instance order. Index blocks by their
    /// original Condense ID, leaving passive or unsupported blocks as None.
    pub(super) fn build(
        core: &Core,
        kept_nodes: &[bool],
        full_to_red: &[Option<u32>],
        blocks: &[Option<PrivateDeviceBlock<'_>>],
    ) -> Self {
        let Some(mut owner) =
            Self::interior_owners(core.init.len(), kept_nodes, full_to_red, blocks)
        else {
            return Self {
                devices: core
                    .layouts
                    .iter()
                    .map(|_| OsdiBoundaryOwnership::ClassC)
                    .collect(),
                eligible_for_reduced_newton: false,
                n_red: 0,
                boundaries: Vec::new(),
                gathers: Vec::new(),
                five: Vec::new(),
                pattern: None,
                jac_slots: Default::default(),
            };
        };

        // Compact slots are unique within each instance. Disqualify both
        // devices if another instance also touches a private row.
        let mut seen = vec![false; owner.len()];
        for layout in core.layouts.iter() {
            for &row in layout.rows() {
                if seen[row] {
                    owner[row] = None;
                }
                seen[row] = true;
            }
        }

        let devices: Vec<_> = core
            .layouts
            .iter()
            .map(|layout| {
                layout
                    .boundary_ownership(full_to_red, blocks, &owner)
                    .unwrap_or(OsdiBoundaryOwnership::ClassC)
            })
            .collect();
        let boundaries: Vec<Vec<_>> = blocks
            .iter()
            .map(|block| {
                block
                    .iter()
                    .flat_map(|b| b.boundary)
                    .map(|&row| full_to_red[row].unwrap())
                    .collect()
            })
            .collect();
        let n_red = kept_nodes.iter().filter(|&&keep| keep).count();
        let five = FivePins::bind(&devices, &boundaries);
        let gathers: Vec<_> = devices
            .chunks(REDUCED_CHUNK)
            .enumerate()
            .map(|(i, chunk)| {
                let mut gather = ChunkGather::new(chunk, &boundaries);
                if !five.is_empty() {
                    gather.tape.reserve_exact(chunk.len());
                }
                for (j, device) in chunk.iter().enumerate() {
                    let d = i * REDUCED_CHUNK + j;
                    if let OsdiBoundaryOwnership::ClassB {
                        block_id,
                        local_rows,
                    } = device
                    {
                        if five.is_empty()
                            || core.layouts[d].layout.entries.len() != tape::BSIM_ENTRIES
                        {
                            gather.stamps.bind(j, &core.layouts[d].layout, local_rows);
                        }
                        if !five.is_empty() {
                            let rows = &gather.rows[gather.offsets[j]..gather.offsets[j + 1]];
                            gather.tape.push(tape::Op::compile(
                                &core.layouts[d].layout,
                                local_rows,
                                rows,
                            ));
                        }
                        if boundaries[*block_id].len() == 4
                            && core.layouts[d].layout.node_mapping
                                == [0, 1, 2, 3, 4, 5, 1, 1, 6, 7, 8]
                            && core.layouts[d].layout.entries.len() == 62
                            && core.recipes[d]
                                .0
                                .schur5_pins(core.layouts[d].rows(), local_rows)
                        {
                            gather.schur5 |= 1 << j;
                        }
                    }
                }
                if !gather.tape.is_empty() {
                    gather.direct = gather.tape.iter().all(tape::Op::direct);
                    gather.rows = Vec::new();
                }
                gather
            })
            .collect();
        let mut plan = Self {
            eligible_for_reduced_newton: !devices.contains(&OsdiBoundaryOwnership::ClassC)
                && gathers.iter().all(|g| u32::try_from(g.len).is_ok())
                && u32::try_from(n_red).is_ok()
                && u32::try_from(blocks.len()).is_ok(),
            five,
            devices,
            n_red,
            boundaries,
            gathers,
            pattern: None,
            jac_slots: Default::default(),
        };
        if plan.eligible_for_reduced_newton && !plan.devices.is_empty() {
            plan.pattern = tape::Pattern::compile(&plan, core, full_to_red);
        }
        plan
    }

    fn binding(&self, i: usize) -> &[u32] {
        let gather = &self.gathers[i / REDUCED_CHUNK];
        if !gather.tape.is_empty() {
            gather.tape[i % REDUCED_CHUNK].binding()
        } else {
            let j = i % REDUCED_CHUNK;
            &gather.rows[gather.offsets[j]..gather.offsets[j + 1]]
        }
    }
}

impl BoundLayout {
    fn boundary_ownership(
        &self,
        full_to_red: &[Option<u32>],
        blocks: &[Option<PrivateDeviceBlock<'_>>],
        owner: &[Option<usize>],
    ) -> Option<OsdiBoundaryOwnership> {
        let rows = self.rows();
        if let Some(&first) = rows.iter().find(|&&i| full_to_red[i].is_none()) {
            let block_id = owner[first]?;
            let block = blocks[block_id].as_ref()?;
            let n = block.interior.len();
            if rows.len() != n + block.boundary.len() {
                return None;
            }
            let local_rows = rows
                .iter()
                .map(|&row| {
                    if full_to_red[row].is_some() {
                        Some(n + block.boundary.binary_search(&row).ok()?)
                    } else if owner[row] == Some(block_id) {
                        block.interior.binary_search(&row).ok()
                    } else {
                        None
                    }
                })
                .collect::<Option<Vec<_>>>()?;
            return Some(OsdiBoundaryOwnership::ClassB {
                block_id,
                local_rows,
            });
        }

        let red_rows = rows
            .iter()
            .map(|&i| full_to_red[i])
            .collect::<Option<Vec<_>>>()?;
        let stamps = self
            .layout
            .active_entries
            .iter()
            .map(|&entry| {
                let (row, col, _) = self.layout.entries[entry];
                ReducedStamp {
                    entry,
                    red_row: red_rows[row as usize],
                    red_col: red_rows[col as usize],
                }
            })
            .collect();
        Some(OsdiBoundaryOwnership::ClassA { red_rows, stamps })
    }
}

/// Private voltages, row-major interior RC matrices and sources (including
/// charge history), all in the interior order of PrivateDeviceBlock.
pub(super) struct PrivateStep<'a> {
    pub(super) x: &'a [f64],
    pub(super) g_ii: &'a [f64],
    pub(super) c_ii: &'a [f64],
    pub(super) sources: &'a [f64],
}

impl PrivateStep<'_> {
    #[inline]
    fn validate(&self, ni: usize, n: usize) -> Result<()> {
        if n > DENSE_MAX
            || self.x.len() != ni
            || self.sources.len() != ni
            || self.g_ii.len() != ni * ni
            || self.c_ii.len() != ni * ni
        {
            return Err(error("invalid private OSDI dimensions"));
        }
        if !all_finite(self.x) {
            return Err(error("nonfinite private OSDI voltage"));
        }
        Ok(())
    }
}

// All lane offsets and augmented matrix slots fit the packed u16 indices.
const _: () = assert!(REDUCED_CHUNK * DENSE_MAX * DENSE_MAX <= u16::MAX as usize);

// The driver builds PrivateBlock.g/c once, along with the plan and its
// scratch banks. An alter builds a new plan. In contrast, standalone stamps
// may even mutate a borrowed matrix in place between calls.
#[derive(Default)]
struct PassiveChunk {
    key: Option<(u64, u64)>,
    revision: u64,
    offsets: [u16; REDUCED_CHUNK],
    zero_rc: u16,
    // A fixed bank of +0 conductances and zero capacitances stays +0
    // for every finite integration weight, including a negative zero.
    fixed_zero: bool,
    combined: Vec<f64>,
    // Only standalone callers need a bitwise witness at the input boundary.
    unbound: Vec<f64>,
}

struct PrivateMatrix<'a> {
    x: &'a [f64],
    sources: &'a [f64],
    rc: &'a [f64],
    zero_rc: bool,
    stamps: &'a [[u16; 2]],
    revision: u64,
}

impl PassiveChunk {
    // The circuit driver owns an immutable bank. Standalone callers can
    // modify even a same-address matrix, including the sign of a zero.
    fn matches<'a>(
        &self,
        blocks: impl Iterator<Item = (usize, &'a PrivateStep<'a>)>,
        generation: u64,
        k: f64,
        fixed: bool,
    ) -> bool {
        if self.key != Some((generation, k.to_bits())) || fixed != self.unbound.is_empty() {
            return false;
        }
        if fixed {
            return true;
        }
        let mut stored = self.unbound.as_slice();
        for (_, b) in blocks {
            for values in [b.g_ii, b.c_ii] {
                let Some((old, tail)) = stored.split_at_checked(values.len()) else {
                    return false;
                };
                if !crate::sparse_lu::same_stamp(old, values) {
                    return false;
                }
                stored = tail;
            }
        }
        stored.is_empty()
    }

    fn prepare<'a>(
        &mut self,
        blocks: impl Iterator<Item = (usize, &'a PrivateStep<'a>)> + Clone,
        generation: u64,
        k: f64,
        fixed: bool,
    ) -> bool {
        if self.matches(blocks.clone(), generation, k, fixed) {
            return true;
        }
        // One contiguous row-major slab per callback, in descriptor order.
        self.invalidate_factors();
        let key = Some((generation, k.to_bits()));
        if fixed && self.key.is_some_and(|(g, _)| g == generation) && self.fixed_zero {
            // Even when the passive slab is identical, the revision above
            // retires all active/affine factors at the previous weight.
            self.key = key;
            return false;
        }
        if !fixed {
            self.fixed_zero = false;
        } else if self.key.is_none_or(|(g, _)| g != generation) || !self.unbound.is_empty() {
            self.fixed_zero = blocks.clone().all(|(_, b)| {
                b.g_ii.iter().all(|g| g.to_bits() == 0) && b.c_ii.iter().all(|&c| c == 0.)
            });
        }
        self.combined.clear();
        self.unbound.clear();
        self.zero_rc = 0;
        for (j, b) in blocks {
            self.offsets[j] = self.combined.len() as u16;
            self.combined
                .extend(b.g_ii.iter().zip(b.c_ii).map(|(&g, &c)| g + k * c));
            if self.combined[usize::from(self.offsets[j])..]
                .iter()
                .all(|v| v.to_bits() == 0)
            {
                self.zero_rc |= 1 << j;
            }
            if !fixed {
                self.unbound.extend_from_slice(b.g_ii);
                self.unbound.extend_from_slice(b.c_ii);
            }
        }
        self.key = key;
        false
    }

    fn invalidate_factors(&mut self) {
        self.revision = self
            .revision
            .checked_add(1)
            .expect("private revision exhausted");
    }

    #[inline]
    fn bind<'a>(&'a self, j: usize, b: &PrivateStep<'a>) -> PrivateMatrix<'a> {
        let start = usize::from(self.offsets[j]);
        PrivateMatrix {
            x: b.x,
            sources: b.sources,
            rc: &self.combined[start..start + b.g_ii.len()],
            zero_rc: self.zero_rc & (1 << j) != 0,
            stamps: &[],
            revision: self.revision,
        }
    }

    #[cfg(test)]
    fn single<'a>(&'a mut self, b: &'a PrivateStep<'a>, k: f64) -> PrivateMatrix<'a> {
        self.prepare(std::iter::once((0, b)), 1, k, false);
        self.bind(0, b)
    }
}

pub(super) struct ReducedStep<'a> {
    pub(super) x: &'a [f64],
    pub(super) private: &'a [Option<PrivateStep<'a>>],
    pub(super) t: f64,
    pub(super) mode: EvalMode,
    pub(super) gmin: f64,
    pub(super) k: f64,
}

#[derive(Clone, Copy)]
struct ReducedSummary {
    limited: bool,
    limit_correction: bool,
    bound_step: f64,
    private_norm: f64,
    // Bit j marks an exact active Jacobian hit in this chunk.
    frozen_mask: u16,
    wakes: u16,
    hits: u64,
    #[cfg(test)]
    rhs_mask: u16,
}

impl Default for ReducedSummary {
    fn default() -> Self {
        Self {
            limited: false,
            limit_correction: false,
            bound_step: f64::INFINITY,
            private_norm: 0.,
            frozen_mask: 0,
            wakes: 0,
            hits: 0,
            #[cfg(test)]
            rhs_mask: 0,
        }
    }
}

impl ReducedSummary {
    #[inline]
    fn include(&mut self, output: &ReducedOutput) {
        self.limited |= output.limited;
        self.limit_correction |= output.limit_correction;
        self.private_norm = self.private_norm.max(output.private_norm);
        if let Some(h) = output.bound_step {
            self.bound_step = self.bound_step.min(h);
        }
    }

    fn collect(&mut self, outputs: &[ReducedOutput]) {
        // Include cached matrix-and-RHS hits, which skip assembly entirely.
        for output in outputs {
            self.include(output);
        }
    }
}

// A Class B instance covers its entire block and shared interiors are
// rejected by build(). Thus each such output owns exactly one block cache.
// Place the frequently updated keys and residual status on one line. The
// generic solver keeps its Schur matrix and delta RHS in local. Five-row
// banks use the flat factor and terminal streams and leave local empty.
#[derive(Default)]
#[repr(C, align(64))]
struct ReducedOutput {
    last_k_bits: u64,
    // Zero retires the active factor after an affine replacement.
    active_revision: u64,
    private_norm: f64,
    active_rhs: Vec<f64>,
    cache: Option<Box<PrivateCache>>,
    native_jac: bool,
    vx_epoch: u64,
    limit_correction: bool,
    limited: bool,
    bound_step: Option<f64>,
    local: Vec<f64>,
    // Row swaps must survive even for active devices without a TRAL cache.
    pivots: [u8; DENSE_MAX],
    // Pivot column -> original block interior offset.
    permutation: ColumnOrder,
    last_affine: Option<Arc<Anchor>>,
    #[cfg(test)]
    residual_key: Vec<u64>,
}

// Interior columns have the same size bound as the pivot rows. Keep
// both orders with the factors so recovery never chases a second allocation.
#[derive(Debug, Default, PartialEq, Eq)]
struct ColumnOrder {
    order: [u8; DENSE_MAX],
    len: usize,
}

impl ColumnOrder {
    fn identity(len: usize) -> Self {
        debug_assert!(len <= DENSE_MAX);
        Self {
            order: std::array::from_fn(|i| i as u8),
            len,
        }
    }

    fn columns(&self) -> &[u8] {
        &self.order[..self.len]
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Reuse {
    None,
    Matrix,
    MatrixAndRhs,
}

struct PrivateCache {
    // None identifies the current intra-stage tangent. Every fresh
    // callback replaces its factors, even at the same bias.
    anchor: Option<Arc<Anchor>>,
    block_id: usize,
    rows: Vec<usize>,
    matrix: (u64, u64),
    rhs: Vec<u64>,
    reuse: Reuse,
}

// A reduced probe belongs to the last full stamp in this Newton chain.
// The combined Jacobian already lives in DeviceSlopes. Only the voltage and
// stage current need to survive a residual overwriting the correction RHS.
const PROBE_CEILING: f64 = 50e-6;

#[derive(Clone, Copy, PartialEq)]
enum ProbeKind {
    Linear,
    Charge,
    Channel,
}

#[derive(Clone, Copy)]
struct ProbeEntry {
    entry: u8,
    r: u8,
    c: u8,
    kind: ProbeKind,
}

impl ProbeEntry {
    // Contacts still contribute their full current to the prediction.
    // Keep charge and conductance separate to avoid cancellation here.
    fn add_slope(self, slope: &mut f64, g: f64, q: f64, k: f64) {
        if self.kind == ProbeKind::Channel {
            *slope += g.abs();
        }
        if self.kind != ProbeKind::Linear {
            *slope += k.abs() * q.abs();
        }
    }
}

#[derive(Default)]
struct BerkeleyMap {
    nodes: [u32; 11],
    all: Box<[ProbeEntry]>,
    active: Box<[ProbeEntry]>,
}

impl BerkeleyMap {
    // The pinned Berkeley layout has 11 nodes and 62 descriptors. Resolve
    // contacts only after collapse, ties and grounding. Keep loader order.
    fn mapping(scatter: &zams_osdi::ScatterMap) -> Arc<Self> {
        let nodes = &scatter.node_mapping;
        let intrinsic = [nodes[4], nodes[6], nodes[5], nodes[8]];
        let all: Box<[_]> = scatter
            .jacobian
            .iter()
            .enumerate()
            .map(|(entry, &(r, c))| {
                let contact = |a, b| (r == a && c == b) || (r == b && c == a);
                let kind = if !intrinsic.contains(&r) || !intrinsic.contains(&c) {
                    ProbeKind::Linear
                } else if r == c
                    || contact(nodes[0], nodes[4])
                    || contact(nodes[2], nodes[5])
                    || contact(nodes[3], nodes[8])
                    || contact(nodes[1], nodes[6])
                {
                    ProbeKind::Charge
                } else {
                    ProbeKind::Channel
                };
                ProbeEntry {
                    entry: entry as u8,
                    r: r as u8,
                    c: c as u8,
                    kind,
                }
            })
            .collect();
        let active = scatter.active_jacobian_indices().map(|j| all[j]).collect();
        Arc::new(Self {
            nodes: nodes.as_slice().try_into().unwrap(),
            all,
            active,
        })
    }
}

struct ProbeAnchor {
    entries: Arc<BerkeleyMap>,
    rows: [[f64; 2]; 11],
    slope: f64,
    radius: f64,
}

impl ProbeAnchor {
    fn new(entries: &Arc<BerkeleyMap>) -> Self {
        Self {
            entries: entries.clone(),
            rows: [[0.; 2]; 11],
            slope: 0.,
            radius: -1.,
        }
    }

    fn stage(
        &mut self,
        rows: &[u32],
        x: &[f64],
        out: &zams_osdi::InstanceEvalOutput<'_>,
        k: f64,
        slope: Option<f64>,
    ) {
        // Negative retires the anchor, zero defers the curvature check.
        self.radius = -1.;
        if out.limited || out.bound_step.is_some() {
            return;
        }
        for (i, &r) in rows.iter().enumerate() {
            let current = out.f[i] + k * out.q[i];
            if !current.is_finite() {
                return;
            }
            self.rows[i] = [x[r as usize], current];
        }
        // Taylor already visits the native derivatives for charge closure.
        // A probe-only pass has no Taylor tangent to supply this bound.
        self.slope = slope.unwrap_or_else(|| {
            let mut slope = 0.;
            for &term in &self.entries.active {
                let j = term.entry as usize;
                let (g, q) = (out.jr[j], out.jq[j]);
                if !g.is_finite() || !q.is_finite() {
                    return f64::INFINITY;
                }
                term.add_slope(&mut slope, g, q, k);
            }
            slope
        });
        self.radius = 0.;
    }

    fn predict(
        &mut self,
        rows: &[u32],
        x: &[f64],
        combined: &[f64],
        [reltol, abstol, vntol]: [f64; 3],
        dst: &mut [f64],
    ) -> bool {
        if self.radius < 0. {
            return false;
        }
        let mut delta = [0.; 11];
        let (mut lo, mut hi) = (0_f64, 0_f64);
        for (i, &r) in rows.iter().enumerate() {
            let v = x[r as usize];
            let old = self.rows[i][0];
            let dv = v - old;
            lo = lo.min(dv);
            hi = hi.max(dv);
            if hi - lo > PROBE_CEILING
                || !dv.is_finite()
                || (v == 0. && v.to_bits() != old.to_bits())
            {
                self.radius = -1.;
                return false;
            }
            delta[i] = dv;
        }
        if self.radius == 0. {
            if !self.slope.is_finite() {
                self.radius = -1.;
                return false;
            }
            // A quarter of the absolute plus small-signal relative budget
            // over the same 10 mV span as SAMPLE, with no preset multiplier.
            self.radius = if self.slope > 0. {
                let budget = abstol / self.slope + vntol.min(1e-3 * reltol);
                detmath::sqrt(0.25 * CURVATURE_SPAN * budget).min(PROBE_CEILING)
            } else {
                PROBE_CEILING
            };
        }
        if hi - lo > self.radius {
            self.radius = -1.;
            return false;
        }
        for (v, row) in dst.iter_mut().zip(&self.rows) {
            *v = row[1];
        }
        if hi != lo {
            for &term in &self.entries.active {
                let dv = delta[term.c as usize];
                if dv != 0. {
                    dst[term.r as usize] += combined[term.entry as usize] * dv;
                }
            }
        }
        true
    }
}

// Keep reusable storage per lane, but only copy state on a native miss.
// The mask belongs to one residual pass, including across accepted chords.
#[derive(Default)]
struct ProbeBatch {
    // Only an immediate retry at the restored generation can reuse an
    // image based on limiter equality. The image itself owns the epoch.
    restored: u32,
    images: [Option<zams_osdi::OsdiStateSnapshot>; REDUCED_CHUNK],
    touched: u32,
    misses: u32,
}

impl ProbeBatch {
    fn miss(&mut self, j: usize, arena: &OsdiArena) {
        self.misses += 1;
        if needs_snapshot(arena) {
            self.touched |= 1 << j;
            if let Some(image) = &mut self.images[j] {
                if self.restored & (1 << j) != 0
                    && arena.num_states() == 12
                    && arena.stateless_instance()
                    && !arena.limiter_dirty(image)
                {
                    return;
                }
                arena.snapshot_states_into(image);
            } else {
                self.images[j] = Some(arena.snapshot_states());
            }
        }
    }
}

#[derive(Default)]
pub(super) struct ReducedScratch {
    pub(super) probe_tolerances: Option<[f64; 3]>,
    probe_key: Option<[u64; 4]>,
    tangent_generation: Option<u64>,
    outputs: Vec<ReducedOutput>,
    passives: Vec<PassiveChunk>,
    private_owner: std::sync::Weak<JacobianGeneration>,
    vx_owner: std::sync::Weak<()>,
    jacobian_generation: u64,
    summaries: Vec<ReducedSummary>,
    scatter: scatter::ScatterCache,
    factors: Vec<tape::Batch>,
    reference: Arc<()>,
    private_norm: f64,
    limit_correction: bool,
    probe_history: Vec<ProbeBatch>,
    restored_probe: Option<(std::sync::Weak<Mutex<Arenas>>, u64)>,
    pub(super) probe_anchor_hits: u64,
    pub(super) probe_anchor_misses: u64,
    pub(super) physical: ReducedPhysical,
}

impl ReducedScratch {
    fn take_tangent(&mut self, arenas: &Arenas) -> Option<TangentStamp> {
        let generation = self.tangent_generation.take();
        arenas.tangent_at.filter(|stamp| {
            stamp.source != TangentSource::FrozenEndpoint
                && generation == Some(arenas.generation)
                && stamp.key[0] == arenas.stage.get()
                && arenas
                    .strict_revoked
                    .as_ref()
                    .is_some_and(|flag| !flag.load(std::sync::atomic::Ordering::Relaxed))
        })
    }

    pub(super) fn restore_probe(&mut self, native: &Native) -> Result<()> {
        if !self.probe_history.iter().any(|b| b.touched != 0) {
            return Ok(());
        }
        let _timer = crate::profiling::Other::SnapshotRestore.enter();
        let mut arenas = native.pool.lock().unwrap();
        // Only misses are restored. They retired their tangents in the probe,
        // so an immediate Newton retry can still use the untouched lanes.
        let retained = self
            .take_tangent(&arenas)
            .filter(|s| s.source == TangentSource::PartialProbe && Some(s.key) == self.probe_key);
        arenas.jacobian_generation.bump();
        arenas.invalidate_history()?;
        let jobs = arenas
            .devices
            .chunks_mut(REDUCED_CHUNK)
            .zip(&mut self.probe_history)
            .filter(|(_, b)| b.touched != 0);
        sticky_jobs(jobs, native.workers, |(devices, batch)| {
            let mut touched = batch.touched;
            while touched != 0 {
                let j = touched.trailing_zeros() as usize;
                touched &= touched - 1;
                devices[j]
                    .restore(batch.images[j].as_ref().unwrap())
                    .map_err(native_error)?;
            }
            batch.restored = std::mem::take(&mut batch.touched);
            Ok(())
        })?;
        if retained.is_some() {
            arenas.tangent_at = retained;
            self.tangent_generation = Some(arenas.generation);
        }
        self.restored_probe = Some((Arc::downgrade(&native.pool), arenas.generation));
        Ok(())
    }

    fn fold_summaries(&mut self, mut bound: f64) -> (bool, f64) {
        let mut limited = false;
        for chunk in &self.summaries {
            limited |= chunk.limited;
            bound = bound.min(chunk.bound_step);
            self.limit_correction |= chunk.limit_correction;
            self.private_norm = self.private_norm.max(chunk.private_norm);
        }
        (limited, bound)
    }

    pub(super) fn private_norm(&self) -> f64 {
        self.private_norm
    }

    pub(super) fn has_limit_correction(&self) -> bool {
        self.limit_correction
    }
}

// Only the circuit driver's WorkspaceNative conversion supplies a frozen
// PrivateBlock bank. Standalone callers can supply different G/C matrices
// on every invocation, even at the same address, stage and integration weight.
pub(super) enum ReducedContext<'a> {
    Native(&'a mut Native),
    Standalone(&'a mut Native),
    Locked(&'a mut Arenas),
}

impl<'a> From<&'a mut Arenas> for ReducedContext<'a> {
    fn from(arenas: &'a mut Arenas) -> Self {
        Self::Locked(arenas)
    }
}

impl<'a> From<&'a mut Native> for ReducedContext<'a> {
    fn from(native: &'a mut Native) -> Self {
        Self::Standalone(native)
    }
}

// The locked driver replays the native device to recover private deltas.
// Keep that callback and its accounting consistent: only reuse factors
// after the batch has confirmed the exact, unlimited anchor stamp.
struct LockedTrial {
    image: TralImage,
    plan: Arc<StampPlan>,
    oldest: u64,
}

impl LockedTrial {
    fn matching_anchor(
        &self,
        i: usize,
        out: &zams_osdi::InstanceEvalOutput<'_>,
        gmin: f64,
    ) -> Option<&Arc<Anchor>> {
        let anchor = self.image.anchors[i].as_ref()?;
        (anchor.step >= self.oldest
            && anchor.gmin == gmin
            && out
                .lim_rhs_resist
                .iter()
                .chain(out.lim_rhs_react)
                .all(|v| v.to_bits() == 0)
            && anchor.matches_stamp(&self.plan.devices[i].static_slots, out))
        .then_some(anchor)
    }
}

enum ReducedValues<'a> {
    Predicted(&'a [f64]),
    Active(zams_osdi::InstanceEvalOutput<'a>),
    Affine(&'a Arc<Anchor>, &'a Instance, &'a zams_osdi::ScatterMap),
}

impl ReducedValues<'_> {
    fn delta_rhs(&self, i: usize, k: f64) -> f64 {
        match self {
            Self::Active(out) => {
                (out.lim_rhs_resist[i] - out.f[i]) + k * (out.lim_rhs_react[i] - out.q[i])
            }
            Self::Predicted(rows) => -rows[i],
            Self::Affine(_, d, _) => -d.affine[i][0] - k * d.affine[i][1],
        }
    }

    fn jacobian(&self, k: f64, mut add: impl FnMut(usize, usize, usize, f64)) {
        match self {
            Self::Active(out) => {
                for entry in out.scatter.active_jacobian_indices() {
                    let (i, j) = out.scatter.jacobian[entry];
                    add(
                        entry,
                        i as usize,
                        j as usize,
                        out.jr[entry] + k * out.jq[entry],
                    );
                }
            }
            Self::Predicted(_) => unreachable!("probe has no derivatives"),
            Self::Affine(anchor, d, scatter) => {
                // Capture drops zero terms but keeps descriptor order. Tied
                // entries with the same static slot have the same local pair.
                let mut slots = d.slots.static_slots.iter();
                for term in &anchor.terms {
                    let &(entry, _) = slots.find(|&&(_, slot)| slot == term.static_slot).unwrap();
                    let (i, j) = scatter.jacobian[entry];
                    add(entry, i as usize, j as usize, term.jr + k * term.jq);
                }
            }
        }
    }
}

impl PrivateMatrix<'_> {
    // Called only after TRAL checks the anchor's time, gmin and region.
    // The affine Jacobian survives bias motion, but the correction RHS
    // depends on both the projected delta and the actual RC voltages.
    fn prepare_cache(
        &self,
        slot: &mut Option<Box<PrivateCache>>,
        anchor: &Arc<Anchor>,
        block_id: usize,
        rows: &[usize],
        k: f64,
        delta: &[f64],
    ) -> Reuse {
        self.prepare_tangent(
            slot,
            Some(anchor),
            block_id,
            rows,
            k,
            delta.iter().copied(),
            true,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn prepare_tangent(
        &self,
        slot: &mut Option<Box<PrivateCache>>,
        anchor: Option<&Arc<Anchor>>,
        block_id: usize,
        rows: &[usize],
        k: f64,
        bias: impl Iterator<Item = f64> + Clone,
        reuse: bool,
    ) -> Reuse {
        let matrix = (self.revision, k.to_bits());
        let rhs = bias
            .chain(self.x.iter().chain(self.sources).copied())
            .map(f64::to_bits);
        if let Some(cache) = slot.as_mut().filter(|c| {
            reuse
                && (match (&c.anchor, anchor) {
                    (Some(old), Some(new)) => Arc::ptr_eq(old, new),
                    (None, None) => true,
                    _ => false,
                })
                && c.block_id == block_id
                && c.rows == rows
                && c.matrix == matrix
        }) {
            cache.reuse = if cache.rhs.iter().copied().eq(rhs.clone()) {
                Reuse::MatrixAndRhs
            } else {
                cache.rhs.clear();
                cache.rhs.extend(rhs);
                Reuse::Matrix
            };
            return cache.reuse;
        }
        // The caller publishes the scratch only after all reductions succeed.
        let cache = slot.get_or_insert_with(|| {
            Box::new(PrivateCache {
                anchor: None,
                block_id,
                rows: Vec::new(),
                matrix,
                rhs: Vec::new(),
                reuse: Reuse::None,
            })
        });
        cache.anchor = anchor.cloned();
        cache.block_id = block_id;
        cache.rows.clear();
        cache.rows.extend_from_slice(rows);
        cache.matrix = matrix;
        cache.rhs.clear();
        cache.rhs.extend(rhs);
        cache.reuse = Reuse::None;
        Reuse::None
    }

    #[inline]
    fn current(&self, k: f64, slot: &ReducedOutput) -> bool {
        slot.active_revision == self.revision && slot.last_k_bits == k.to_bits()
    }

    fn unchanged_jacobian(&self, bits: u32, k: f64, slot: &ReducedOutput) -> bool {
        bits & abi::RET_UNCHANGED_JAC != 0 && self.current(k, slot)
    }

    #[cfg(test)]
    // The eliminated column and private norm remain in the slot until
    // another assembly. Include charge history and the actual limited RHS:
    // identical pins alone cannot certify either across a restore.
    #[allow(clippy::too_many_arguments)]
    fn residual(
        &self,
        bits: u32,
        bias: impl Iterator<Item = f64> + Clone,
        rows: &[usize],
        k: f64,
        out: &ReducedValues<'_>,
        slot: &mut ReducedOutput,
        slopes: &mut DeviceSlopes,
    ) -> Result<bool> {
        let key = std::iter::once(k)
            .chain(bias)
            .chain(self.sources.iter().copied())
            .chain((0..rows.len()).map(|i| out.delta_rhs(i, k)))
            .map(f64::to_bits);
        let same_rc = self.current(k, slot);
        if bits & abi::RET_ANCHOR_HIT != 0
            && same_rc
            && slot.residual_key.iter().copied().eq(key.clone())
        {
            return Ok(true);
        }
        self.assemble::<false>(rows, k, out, slot, slopes, true)?;
        slot.residual_key.clear();
        if same_rc {
            slot.residual_key.extend(key);
        }
        Ok(false)
    }

    // The plan fixes the local row map and descriptor order. Identical
    // combined entries reproduce even tied-node additions in that order.
    fn matches_active(
        &self,
        k: f64,
        out: &ReducedValues<'_>,
        slot: &ReducedOutput,
        slopes: &DeviceSlopes,
    ) -> bool {
        let ReducedValues::Active(active) = out else {
            return false;
        };
        if !self.current(k, slot) || slopes.combined.len() != active.jr.len() {
            return false;
        }
        let same = |entry: usize| {
            (active.jr[entry] + k * active.jq[entry]).to_bits() == slopes.combined[entry].to_bits()
        };
        if self.stamps.is_empty() {
            active.scatter.active_jacobian_indices().all(same)
        } else {
            self.stamps.iter().all(|&[entry, _]| same(entry as usize))
        }
    }

    fn add_jacobian(
        &self,
        rows: &[usize],
        k: f64,
        out: &ReducedValues<'_>,
        local: &mut [f64],
        slopes: &mut DeviceSlopes,
    ) {
        let physical = slopes.prepare(out, false);
        if let ReducedValues::Active(active) = out {
            if !self.stamps.is_empty() {
                for &[entry, slot] in self.stamps {
                    let entry = entry as usize;
                    let v = active.jr[entry] + k * active.jq[entry];
                    slopes.combined[entry] = v;
                    local[slot as usize] += v;
                }
                return;
            }
        }
        out.jacobian(k, |entry, i, j, v| {
            if physical {
                slopes.combined[entry] = v;
            }
            local[(rows.len() + 1) * rows[i] + rows[j]] += v;
        });
    }

    fn assemble_jacobian(
        &self,
        bits: u32,
        rows: &[usize],
        k: f64,
        out: &ReducedValues<'_>,
        slot: &mut ReducedOutput,
        slopes: &mut DeviceSlopes,
    ) -> Result<bool> {
        let frozen =
            self.unchanged_jacobian(bits, k, slot) || self.matches_active(k, out, slot, slopes);
        if frozen {
            slopes.prepare(out, false);
        }
        if bits & abi::RET_DORMANT_EXACT != 0 {
            self.assemble::<true>(rows, k, out, slot, slopes, frozen)?;
        } else {
            self.assemble::<false>(rows, k, out, slot, slopes, frozen)?;
        }
        Ok(frozen
            || slot
                .cache
                .as_ref()
                .is_some_and(|c| c.reuse == Reuse::Matrix))
    }

    // Only dormant callbacks maintain this key. Even then, the private
    // voltages, charge history and signed limiter zeros must match.
    fn active_reuse(
        &self,
        k: f64,
        out: &ReducedValues<'_>,
        dst: &mut ReducedOutput,
        replay: bool,
    ) -> Reuse {
        let reuse = if replay { Reuse::Matrix } else { Reuse::None };
        let current = self.current(k, dst);
        let key = &mut dst.active_rhs;
        let (ReducedValues::Active(a), None) = (out, &dst.cache) else {
            key.clear();
            return reuse;
        };
        let inputs = [
            self.x,
            self.sources,
            a.f,
            a.q,
            a.lim_rhs_resist,
            a.lim_rhs_react,
        ];
        let len = 2 * self.x.len() + 4 * a.f.len();
        if replay {
            if !current {
                key.clear();
                return reuse;
            }
            if key.len() == len {
                let mut rest = key.as_slice();
                if inputs.iter().all(|src| {
                    let (old, tail) = rest.split_at(src.len());
                    rest = tail;
                    crate::sparse_lu::same_stamp(old, src)
                }) {
                    return Reuse::MatrixAndRhs;
                }
            }
        }
        key.clear();
        key.reserve(len);
        for src in inputs {
            key.extend_from_slice(src);
        }
        reuse
    }

    fn assemble<const DORMANT: bool>(
        &self,
        local_rows: &[usize],
        k: f64,
        out: &ReducedValues<'_>,
        dst: &mut ReducedOutput,
        slopes: &mut DeviceSlopes,
        frozen: bool,
    ) -> Result<()> {
        let replay = frozen || dst.cache.as_ref().is_some_and(|c| c.reuse == Reuse::Matrix);
        if DORMANT {
            if self.active_reuse(k, out, dst, replay) == Reuse::MatrixAndRhs {
                return Ok(());
            }
        } else {
            // Moving tangents and residuals replace the correction column.
            // Retire any dormant key without reading or saving F/Q.
            dst.active_rhs.clear();
        }
        // Dispatch only the common private sizes and terminal counts.
        macro_rules! small {
            ($($ni:literal => [$($n:literal),+]),+) => {
                match (self.x.len(), local_rows.len()) {
                    $($(($ni, $n) => self.assemble_small::<$ni, $n>(
                        local_rows, k, out, dst, slopes, replay,
                    ),)+)+
                    _ => self.assemble_generic(local_rows, k, out, dst, slopes, replay),
                }
            };
        }
        let result = small!(
            1 => [2, 3, 4, 5],
            2 => [3, 4, 5, 6],
            3 => [4, 5, 6, 7],
            4 => [5, 6, 7, 8],
            5 => [6, 7, 8, 9]
        );
        if replay {
            return result;
        }
        if result.is_ok() && matches!(out, ReducedValues::Active(_)) {
            dst.last_k_bits = k.to_bits();
            dst.active_revision = self.revision;
        } else {
            dst.active_revision = 0;
        }
        result
    }

    // Keep the correction column contiguous until the final store. The
    // lower triangle stays in pivot order, even after subsequent rook swaps.
    fn assemble_small<const NI: usize, const N: usize>(
        &self,
        rows: &[usize],
        k: f64,
        out: &ReducedValues<'_>,
        dst: &mut ReducedOutput,
        slopes: &mut DeviceSlopes,
        replay: bool,
    ) -> Result<()> {
        let width = N + 1;
        let x: &[f64; NI] = self.x.try_into().unwrap();
        let sources: &[f64; NI] = self.sources.try_into().unwrap();
        let rc: &[[f64; NI]; NI] = self.rc.as_chunks::<NI>().0.try_into().unwrap();
        let mut rhs = [0.; N];
        // Pure device interiors have no passive stamp or history. With
        // validated finite voltages, +0 minus either signed zero stays +0.
        // A negative-zero source still needs the ordered subtractions.
        if !self.zero_rc || sources.iter().any(|v| v.to_bits() != 0) {
            for i in 0..NI {
                let mut v = sources[i];
                for (a, x) in rc[i].iter().zip(x) {
                    v -= a * x;
                }
                rhs[i] = v;
            }
        }
        let rows: &[usize; N] = rows.try_into().unwrap();
        if let ReducedValues::Active(active) = out {
            // Check the compact shape once. Assemble in the original slot
            // order, including the two limiter subtractions on every row.
            let f = &active.f[..N];
            let q = &active.q[..N];
            let lr = &active.lim_rhs_resist[..N];
            let lq = &active.lim_rhs_react[..N];
            for i in 0..N {
                rhs[rows[i]] += (lr[i] - f[i]) + k * (lq[i] - q[i]);
            }
        } else {
            for (i, &row) in rows.iter().enumerate() {
                rhs[row] += out.delta_rhs(i, k);
            }
        }
        dst.private_norm = rhs[..NI].iter().fold(0_f64, |m, v| m.max(v.abs()));
        if replay {
            if dst.permutation.len != NI || dst.local.len() != N * width {
                return Err(error("missing frozen private OSDI factors"));
            }
            let local = &mut dst.local[..N * width];
            for p in 0..NI {
                rhs.swap(p, dst.pivots[p] as usize);
                let v = rhs[p];
                for i in p + 1..N {
                    rhs[i] -= local[width * i + p] * v;
                }
            }
            if !all_finite(&rhs) {
                return Err(error("nonfinite private OSDI Schur update"));
            }
            for i in 0..N {
                local[width * i + N] = rhs[i];
            }
            return Ok(());
        }

        dst.local.resize(N * width, 0.);
        let local = &mut dst.local[..N * width];
        // The RC square and the correction column are overwritten below.
        // Only the remaining Jacobian slots need a positive-zero seed.
        for i in 0..N {
            let row = &mut local[width * i..][..width];
            if i < NI {
                row[..NI].copy_from_slice(&rc[i]);
                row[NI..N].fill(0.);
            } else {
                row[..N].fill(0.);
            }
            row[N] = rhs[i];
        }
        self.add_jacobian(rows, k, out, local, slopes);
        dst.eliminate(NI, N)
    }

    fn assemble_generic(
        &self,
        local_rows: &[usize],
        k: f64,
        out: &ReducedValues<'_>,
        dst: &mut ReducedOutput,
        slopes: &mut DeviceSlopes,
        replay: bool,
    ) -> Result<()> {
        let local = &mut dst.local;
        let n = local_rows.len();
        let ni = self.x.len();
        let width = n + 1;
        if replay {
            if local.len() != n * width || dst.permutation.len != ni {
                return Err(error("missing frozen private OSDI factors"));
            }
            for row in local.chunks_exact_mut(width).skip(ni) {
                row[n] = 0.;
            }
        } else {
            local.clear();
            local.resize(n * width, 0.);
        }
        let coefficient = |i: usize| self.rc[i];
        match *self.x {
            [x] => {
                let a = coefficient(0);
                if !replay {
                    local[0] = a;
                }
                local[n] = self.sources[0] - a * x;
            }
            [x, y] => {
                let (a, b, c, d) = (
                    coefficient(0),
                    coefficient(1),
                    coefficient(2),
                    coefficient(3),
                );
                if !replay {
                    local[0] = a;
                    local[1] = b;
                    local[width] = c;
                    local[width + 1] = d;
                }
                local[n] = self.sources[0] - a * x - b * y;
                local[width + n] = self.sources[1] - c * x - d * y;
            }
            _ => {
                for (i, row) in local.chunks_exact_mut(width).take(ni).enumerate() {
                    row[n] = self.sources[i];
                    for (j, &x) in self.x.iter().enumerate() {
                        let v = coefficient(i * ni + j);
                        if !replay {
                            row[j] = v;
                        }
                        row[n] -= v * x;
                    }
                }
            }
        }
        for (i, &row) in local_rows.iter().enumerate() {
            local[row * width + n] += out.delta_rhs(i, k);
        }
        // A large private defect can disappear in the reduced RHS.
        dst.private_norm = local
            .chunks_exact(width)
            .take(ni)
            .fold(0_f64, |norm, row| norm.max(row[n].abs()));
        if replay {
            // Elimination swaps only the trailing columns, so each lower
            // column still holds its multipliers in that pivot's row order.
            let mut replay_column = |p: usize| {
                let pivot = dst.pivots[p] as usize;
                if p != pivot {
                    local.swap(p * width + n, pivot * width + n);
                }
                let rhs = local[p * width + n];
                for row in local.chunks_exact_mut(width).skip(p + 1) {
                    row[n] -= row[p] * rhs;
                }
            };
            match ni {
                1 => replay_column(0),
                2 => {
                    replay_column(0);
                    replay_column(1);
                }
                5 => {
                    replay_column(0);
                    replay_column(1);
                    replay_column(2);
                    replay_column(3);
                    replay_column(4);
                }
                _ => (0..ni).for_each(replay_column),
            }
            if local.chunks_exact(width).any(|row| !row[n].is_finite()) {
                return Err(error("nonfinite private OSDI Schur update"));
            }
            return Ok(());
        }
        self.add_jacobian(local_rows, k, out, local, slopes);

        dst.eliminate(ni, n)
    }
}

impl ReducedOutput {
    // Read the augmented rows in place. The RHS is the one from the latest
    // assembly, including residual-only updates to otherwise frozen factors.
    #[inline(always)]
    fn expand_five<const WIDTH: usize>(
        &self,
        pins: &[u32],
        red: &[f64],
        dx: &mut [f64],
    ) -> Result<()> {
        debug_assert_eq!(WIDTH, pins.len() + 6);
        if self.local.len() != WIDTH * (WIDTH - 1) || self.permutation.len != 5 {
            return Err(error("invalid private OSDI factors"));
        }
        let [a, b, c, d, e, ..] = self.local.as_chunks::<WIDTH>().0 else {
            return Err(error("invalid private OSDI factors"));
        };
        let mut rhs = [
            a[WIDTH - 1],
            b[WIDTH - 1],
            c[WIDTH - 1],
            d[WIDTH - 1],
            e[WIDTH - 1],
        ];
        for (j, &pin) in (5..WIDTH - 1).zip(pins) {
            let x = red[pin as usize];
            for (v, row) in rhs.iter_mut().zip([a, b, c, d, e]) {
                *v -= row[j] * x;
            }
        }
        let [ra, rb, rc, rd, re] = rhs;
        let x4 = re / e[4];
        let x3 = (rd - d[4] * x4) / d[3];
        let x2 = (rc - c[3] * x3 - c[4] * x4) / c[2];
        let x1 = (rb - b[2] * x2 - b[3] * x3 - b[4] * x4) / b[1];
        let x0 = (ra - a[1] * x1 - a[2] * x2 - a[3] * x3 - a[4] * x4) / a[0];
        if !all_finite(&[x0, x1, x2, x3, x4]) {
            return Err(error("nonfinite private OSDI correction"));
        }
        let cols = &self.permutation.order;
        dx[cols[0] as usize] = x0;
        dx[cols[1] as usize] = x1;
        dx[cols[2] as usize] = x2;
        dx[cols[3] as usize] = x3;
        dx[cols[4] as usize] = x4;
        Ok(())
    }

    #[inline]
    fn check_pivot(d: f64, scale: f64, ni: usize) -> Result<()> {
        if !d.is_finite()
            || !scale.is_finite()
            || d.abs() <= crate::linear::rank_threshold(ni) * scale
        {
            return Err(error("unresolved private OSDI pivot"));
        }
        Ok(())
    }

    #[inline(always)]
    fn eliminate_column(local: &mut [f64], width: usize, p: usize, d: f64) {
        let (top, below) = local.split_at_mut((p + 1) * width);
        let upper = &top[p * width + p + 1..];
        for row in below.chunks_exact_mut(width) {
            let multiplier = row[p] / d;
            row[p] = multiplier;
            for (v, u) in row[p + 1..].iter_mut().zip(upper) {
                *v -= multiplier * u;
            }
        }
    }

    fn eliminate_small(&mut self, ni: usize, width: usize) -> Result<()> {
        let local = &mut self.local;
        if ni == 1 {
            let d = local[0];
            Self::check_pivot(d, d.abs(), 1)?;
            self.pivots[0] = 0;
            Self::eliminate_column(local, width, 0, d);
        } else {
            // A 2x2 rook can change columns only once. As in the general
            // search, keep the incumbent on ties, including in column one.
            let mut r = usize::from(local[width].abs() > local[0].abs());
            let swap_columns = local[r * width + 1].abs() > local[r * width].abs();
            if swap_columns && local[(1 - r) * width + 1].abs() > local[r * width + 1].abs() {
                r = 1 - r;
            }
            if r == 1 {
                let (first, rest) = local.split_at_mut(width);
                first.swap_with_slice(&mut rest[..width]);
            }
            if swap_columns {
                self.permutation.order.swap(0, 1);
                for row in local.chunks_exact_mut(width) {
                    row.swap(0, 1);
                }
            }
            self.pivots[..2].copy_from_slice(&[r as u8, 1]);
            let d = local[0];
            Self::check_pivot(d, d.abs(), 2)?;
            let mut scale = local[width + 1].abs();
            let lower = local[width].abs() / d.abs();
            let u = local[1].abs();
            Self::eliminate_column(local, width, 0, d);
            let multiplier = local[width];
            if multiplier != 0. {
                scale += multiplier.abs() * u;
            }
            if u != 0. {
                scale += lower * u;
            }
            let d = local[width + 1];
            Self::check_pivot(d, scale, 2)?;
            Self::eliminate_column(local, width, 1, d);
        }
        if !all_finite(local) {
            return Err(error("nonfinite private OSDI Schur update"));
        }
        Ok(())
    }

    fn eliminate(&mut self, ni: usize, n: usize) -> Result<()> {
        let width = n + 1;
        self.permutation = ColumnOrder::identity(ni);
        match ni {
            1 | 2 => self.eliminate_small(ni, width),
            3 => self.eliminate_fixed::<3>(width),
            4 => self.eliminate_fixed::<4>(width),
            // A MOS stamp has up to four distinct non-ground terminals.
            // Give its Schur updates constant row lengths and strides.
            5 => match width {
                7 => self.eliminate_fixed::<5>(7),
                8 => self.eliminate_fixed::<5>(8),
                9 => self.eliminate_fixed::<5>(9),
                10 => self.eliminate_fixed::<5>(10),
                _ => self.eliminate_fixed::<5>(width),
            },
            _ => self.eliminate_general(ni, n),
        }
    }

    // Keep cancellation bounds on the stack and expose each shrinking
    // search to the compiler. Later row swaps must skip earlier multipliers.
    #[inline(always)]
    fn eliminate_fixed<const NI: usize>(&mut self, width: usize) -> Result<()> {
        let local = &mut self.local[..(width - 1) * width];
        let cols = &mut self.permutation.order[..NI];
        let mut storage = [0.; 25];
        let bounds = &mut storage[..NI * NI];
        for (i, row) in bounds.as_chunks_mut::<NI>().0.iter_mut().enumerate() {
            for j in 0..NI {
                row[j] = local[i * width + j].abs();
            }
        }
        let mut step = |p| Self::rook_step(local, bounds, cols, width, NI, p);
        self.pivots[0] = step(0)?;
        self.pivots[1] = step(1)?;
        self.pivots[2] = step(2)?;
        if NI >= 4 {
            self.pivots[3] = step(3)?;
        }
        if NI == 5 {
            self.pivots[4] = step(4)?;
        }
        if !all_finite(local) {
            return Err(error("nonfinite private OSDI Schur update"));
        }
        Ok(())
    }

    // Inline with constant ni and p for small blocks. Keep the same
    // pivot, tie and cancellation rules for every interior size.
    #[inline(always)]
    fn rook_step(
        local: &mut [f64],
        bounds: &mut [f64],
        permutation: &mut [u8],
        width: usize,
        ni: usize,
        p: usize,
    ) -> Result<u8> {
        // Ascending rook search. Only strict improvements change the
        // candidate, so a tied diagonal wins and the search terminates.
        let (mut r, mut c) = (p, p);
        let mut best = local[p * width + p].abs();
        loop {
            for i in p..ni {
                let value = local[i * width + c].abs();
                if value > best {
                    r = i;
                    best = value;
                }
            }
            let prev = c;
            for j in p..ni {
                let value = local[r * width + j].abs();
                if value > best {
                    c = j;
                    best = value;
                }
            }
            if c == prev {
                break;
            }
        }
        let d = local[r * width + c];
        let scale = bounds[r * ni + c];
        Self::check_pivot(d, scale, ni)?;
        if r != p {
            for j in p..width {
                local.swap(p * width + j, r * width + j);
            }
            for j in p..ni {
                bounds.swap(p * ni + j, r * ni + j);
            }
        }
        if c != p {
            permutation.swap(p, c);
            // Earlier upper rows are still needed for back substitution.
            for row in local.chunks_exact_mut(width) {
                row.swap(p, c);
            }
            for row in bounds.chunks_exact_mut(ni) {
                row.swap(p, c);
            }
        }
        // Later row swaps skip this column, preserving each multiplier
        // in elimination order for cached RHS replay.
        Self::eliminate_column(local, width, p, d);
        // As in Condense, propagate cancellation in either factor without
        // multiplying two inflated majorants. Only private rows need bounds.
        for i in p + 1..ni {
            let multiplier = local[i * width + p];
            let lower = bounds[i * ni + p] / d.abs();
            for j in p + 1..ni {
                let u = local[p * width + j];
                if multiplier != 0. {
                    bounds[i * ni + j] += multiplier.abs() * bounds[p * ni + j];
                }
                if u != 0. {
                    bounds[i * ni + j] += lower * u.abs();
                }
            }
        }
        Ok(r as u8)
    }

    fn eliminate_general(&mut self, ni: usize, n: usize) -> Result<()> {
        let width = n + 1;
        // Reuse the tail of the block allocation for the componentwise
        // cancellation bounds. Boundary rows and columns never compete.
        self.local.resize(n * width + ni * ni, 0.);
        let (local, bounds) = self.local.split_at_mut(n * width);
        for (a, row) in bounds.chunks_exact_mut(ni).zip(local.chunks_exact(width)) {
            for (v, entry) in a.iter_mut().zip(row) {
                *v = entry.abs();
            }
        }
        for p in 0..ni {
            let pivot = Self::rook_step(local, bounds, &mut self.permutation.order, width, ni, p)?;
            self.pivots[p] = pivot;
        }
        if !all_finite(local) {
            return Err(error("nonfinite private OSDI Schur update"));
        }
        self.local.truncate(n * width);
        Ok(())
    }
}

// Keep only the combined Newton coefficients consumed by the scatter.
// The arena is overwritten by the endpoint sample before physical_row runs.
// Its rare indexed read materializes only the requested device's stamp.
#[derive(Default)]
pub(super) struct ReducedPhysical {
    selected: Vec<usize>,
    devices: Vec<DeviceSlopes>,
}

#[derive(Default)]
struct DeviceSlopes {
    probe: Option<Box<ProbeAnchor>>,
    combined: Vec<f64>,
    roundoff: Option<Roundoff>,
}

struct Roundoff {
    workspace: Vec<f64>,
    affine: Option<(Arc<Anchor>, Arc<InstanceSlots>)>,
    stamp: std::sync::OnceLock<super::PhysicalStamp>,
}

impl ReducedPhysical {
    pub(super) fn len(&self) -> usize {
        self.selected.len()
    }

    pub(super) fn push(&mut self, stamp: super::PhysicalStamp) {
        self.selected.push(stamp.device);
        self.devices
            .resize_with(stamp.device + 1, DeviceSlopes::default);
        self.devices[stamp.device] = DeviceSlopes {
            probe: None,
            combined: stamp.jr,
            roundoff: Some(Roundoff {
                workspace: stamp.jq,
                affine: None,
                stamp: Default::default(),
            }),
        };
    }
}

impl std::ops::Index<usize> for ReducedPhysical {
    type Output = super::PhysicalStamp;

    fn index(&self, slot: usize) -> &Self::Output {
        let device = self.selected[slot];
        let slopes = &self.devices[device];
        let source = slopes.roundoff.as_ref().unwrap();
        source.stamp.get_or_init(|| {
            let n = source.workspace.len();
            let mut stamp = super::PhysicalStamp {
                device,
                jr: vec![0.; n],
                jq: vec![0.; n],
            };
            if let Some((anchor, slots)) = &source.affine {
                stamp.read_affine(&anchor.terms, &slots.static_slots);
            } else {
                // physical_row uses the same k as this Newton pass, so
                // (jr + k * jq, 0) gives the same per-descriptor slope.
                if n == 62 {
                    stamp.read_active(&slopes.combined, &[0.; 62]);
                } else {
                    stamp.read_active(&slopes.combined, &source.workspace);
                }
            }
            stamp
        })
    }
}

impl DeviceSlopes {
    fn prepare(&mut self, out: &ReducedValues<'_>, boundary: bool) -> bool {
        if let Some(source) = &mut self.roundoff {
            source.stamp.take();
            source.affine = match out {
                ReducedValues::Affine(anchor, d, _) => Some((Arc::clone(anchor), d.slots.clone())),
                ReducedValues::Active(_) | ReducedValues::Predicted(_) => None,
            };
        }
        match out {
            ReducedValues::Active(out) => {
                self.combined.resize(out.jr.len(), 0.);
                true
            }
            ReducedValues::Affine(_, _, scatter) if boundary => {
                self.combined.clear();
                self.combined.resize(scatter.jacobian.len(), 0.);
                true
            }
            _ => false,
        }
    }
}

const REDUCED_CHUNK: usize = scatter::EVAL_DEVICES;

// Keep short waves serial. Beyond that, budget one complete callback per
// worker. The tail and the reduction order are independent of this count.
fn eval_workers(budget: usize, devices: usize) -> usize {
    if devices < 8 * scatter::EVAL_DEVICES {
        return 1;
    }
    workers_for(budget, devices, scatter::EVAL_DEVICES)
}

// Independent four-pin Schur reference for the assembly tests.
#[cfg(test)]
#[derive(Default, Clone)]
struct CompactAffine4 {
    pins_ref: [f64; 4],
    b_red0: [f64; 4],
    schur: [[f64; 4]; 4],
    k_bits: u64,
    valid: bool,
}

#[cfg(test)]
impl CompactAffine4 {
    fn capture(&mut self, slot: &ReducedOutput, pins: [f64; 4], k: f64) {
        self.pins_ref = pins;
        self.k_bits = k.to_bits();
        let tile = slot.local.as_chunks::<10>().0;
        for (i, row) in tile[5..9].iter().enumerate() {
            self.schur[i].copy_from_slice(&row[5..9]);
            self.b_red0[i] = row[9];
        }
        self.valid = true;
    }

    #[inline]
    fn delta(&self, k: f64, pins: [f64; 4], radius: f64) -> Option<[f64; 4]> {
        if !self.valid || self.k_bits != k.to_bits() {
            return None;
        }
        let dv = std::array::from_fn(|j| pins[j] - self.pins_ref[j]);
        dv.iter().all(|v| v.abs() <= radius).then_some(dv)
    }

    #[inline]
    fn apply(&self, slot: &mut ReducedOutput, dv: [f64; 4], mut private: [f64; 5]) -> Result<()> {
        let tile: &mut [[f64; 10]; 9] = slot.local.as_chunks_mut::<10>().0.try_into().unwrap();
        // Replay just the five interior rows for the ordinary backsolve.
        // Keep the pre-elimination KCL norm for the Newton convergence test.
        slot.private_norm = private.iter().fold(0_f64, |m, x| m.max(x.abs()));
        for p in 0..5 {
            private.swap(p, slot.pivots[p] as usize);
            let v = private[p];
            tile[p][9] = v;
            for i in p + 1..5 {
                private[i] -= tile[i][p] * v;
            }
        }
        for (i, a) in self.schur.iter().enumerate() {
            let b = detmath::mul_add(-a[0], dv[0], self.b_red0[i]);
            let b = detmath::mul_add(-a[1], dv[1], b);
            let b = detmath::mul_add(-a[2], dv[2], b);
            tile[5 + i][9] = detmath::mul_add(-a[3], dv[3], b);
        }
        if !all_finite(&private) || tile[5..].iter().any(|row| !row[9].is_finite()) {
            return Err(error("nonfinite private OSDI Schur update"));
        }
        Ok(())
    }
}

impl ReducedDevicePlan {
    #[allow(clippy::too_many_arguments)]
    fn evaluate_chunk<'a, const MEASURE: bool>(
        &self,
        step: &ReducedStep<'_>,
        request: &DeviceEvaluation<'a>,
        locked: Option<&LockedTrial>,
        first: usize,
        batch: &mut [OsdiArena],
        same_reference: bool,
        passives: &PassiveChunk,
        lane_bits: &mut [u32; REDUCED_CHUNK],
        strict: &'a mut [Option<StrictDevice>],
        tangent: Option<TangentPolicy>,
        probe: Option<[f64; 3]>,
        mut history: Option<&mut ProbeBatch>,
        tangents: Option<TangentSlice<'a>>,
        vx: Option<&'a mut [vx::Lane]>,
        hits: &mut u64,
        devs: &'a mut [Instance],
        dst: &mut [ReducedOutput],
        jac: &mut [DeviceSlopes],
        summary: &mut ReducedSummary,
        voltages: &mut [f64],
        mut tape: Option<tape::Worker<'_>>,
        mut observation: Option<&mut shadow::Chunk>,
    ) -> Result<()> {
        *summary = ReducedSummary::default();
        if let Some(batch) = &mut history {
            batch.touched = 0;
            batch.misses = 0;
        }
        let gather = &self.gathers[first / REDUCED_CHUNK];
        let local;
        let request = if voltages.is_empty() {
            request
        } else {
            gather.fill(first, step, voltages);
            local = DeviceEvaluation {
                x: voltages,
                ..*request
            };
            &local
        };
        let count = batch.len();
        // The locked TRAL hint only affects private factors. The native
        // batch still runs in descriptor order and can witness a SAMPLE.
        if request.need_jacobian && (request.trial.is_none() || tangent.is_some()) {
            StrictDevice::begin_chunk(strict, batch);
        }
        if !MEASURE
            && gather.direct
            && request.trial.is_none()
            && locked.is_none()
            && tangents.is_none()
            && tangent.is_none()
            && probe.is_none()
        {
            return tape.unwrap().native(
                step,
                request,
                batch,
                &step.private[first..first + count],
                passives,
                same_reference,
                lane_bits,
                strict,
                history,
                vx,
                hits,
                dst,
                jac,
                summary,
            );
        }
        // A failed private pivot permits a full Newton retry, but a later
        // callback in this chunk can still rule out that retry.
        let mut assembly = Ok(());
        let mut borrowed = [const { None }; REDUCED_CHUNK];
        let values = &mut borrowed[..count];
        let mut strict_slots = [const { None }; REDUCED_CHUNK];
        for (slot, device) in strict_slots.iter_mut().zip(strict) {
            *slot = device.as_mut();
        }
        let mut synthetic = 0u32;
        let bypass = request.flags & (abi::EVAL_BYPASS_AX | abi::EVAL_BYPASS_MX) != 0;
        let mut reused = 0u32;
        let mut captured = 0u32;
        let mut waking = 0u32;
        let mut unchanged = 0u32;
        if let Some(lanes) = vx {
            (*hits, summary.wakes) = vx::evaluate(
                lanes,
                batch,
                request,
                |j| self.binding(first + j),
                history,
                |j, out, bits, stamp| {
                    lane_bits[j] = bits;
                    if request.need_jacobian {
                        if stamp.record(&mut dst[j]) {
                            unchanged |= 1 << j;
                        }
                        if matches!(stamp, vx::Stamp::Predicted(_)) {
                            synthetic |= 1 << j;
                        }
                    }
                    values[j] = Some(ReducedValues::Active(out));
                },
            )?;
        } else if let Some(mut cache) = tangents {
            // Use packed boundary/private coordinates for both lookup
            // and capture. Batch misses across holes, retaining each
            // original descriptor position for ordered Schur assembly.
            let mut misses = [const { None }; REDUCED_CHUNK];
            let mut mask = 0;
            let mut entries = [const { None }; REDUCED_CHUNK];
            let rows = |j: usize| self.binding(first + j).iter().map(|&r| r as usize);
            for (j, (d, arena)) in devs.iter_mut().zip(batch.iter_mut()).enumerate() {
                let entry = cache.take(1);
                if entry.matches(&mut d.local, rows(j), request) {
                    synthetic |= 1 << j;
                    let out = entry.affine(d, arena, request);
                    values[j] = Some(ReducedValues::Active(out));
                    *hits += 1;
                } else {
                    entries[j] = Some(entry);
                    misses[j] = Some(arena);
                    mask |= 1 << j;
                }
            }
            if mask != 0 {
                OsdiArena::eval_batch_with_bits(
                    OsdiArena::packed_lanes(&mut misses, mask),
                    request.x,
                    |j| self.binding(first + j),
                    step.t,
                    request.flags,
                    step.gmin,
                    MappedStamp::Newton,
                    |j, out, bits| {
                        lane_bits[j] = bits;
                        entries[j]
                            .as_mut()
                            .unwrap()
                            .observe(&devs[j], rows(j), request, &out);
                        values[j] = Some(ReducedValues::Active(out));
                    },
                )
                .map_err(native_error)?;
            }
        } else if request.trial.is_some()
            || tangent.is_some()
            || (probe.is_some() && !request.need_jacobian)
        {
            let mut active = TrialBatch::default();
            for (j, (d, arena)) in devs.iter_mut().zip(batch.iter_mut()).enumerate() {
                let i = first + j;
                if !request.use_affine(d) {
                    if d.init_on_wake {
                        // trial_flags may add INIT_LIM for this lane alone.
                        waking |= 1 << j;
                    }
                    if tangent.is_some_and(|t| t.reuse)
                        && !d.init_on_wake
                        && strict_slots[j]
                            .as_mut()
                            .and_then(|s| Some((s.tangent.as_mut()?, &s.entries)))
                            .is_some_and(|(a, entries)| {
                                a.predict(
                                    self.binding(i).iter().map(|&r| r as usize),
                                    request.x,
                                    entries,
                                    arena.state_slice(),
                                    &mut d.local,
                                    request.tangent_source == TangentSource::PartialProbe,
                                )
                            })
                    {
                        // Leave all twelve limiter states, including von, at
                        // the actual x0. Do not install a synthetic history.
                        let slot = strict_slots[j].take().unwrap();
                        let anchor = slot.tangent.as_ref().unwrap();
                        values[j] = Some(ReducedValues::Active(anchor.output(arena)));
                        reused |= 1 << j;
                        d.strict_hits += 1;
                        *hits += 1;
                        continue;
                    }
                    let predicted = !request.need_jacobian
                        && probe.is_some_and(|tolerances| {
                            let slopes = &mut jac[j];
                            slopes.probe.as_mut().is_some_and(|anchor| {
                                anchor.predict(
                                    self.binding(i),
                                    request.x,
                                    &slopes.combined,
                                    tolerances,
                                    &mut d.local,
                                )
                            })
                        });
                    if predicted {
                        d.probe_hits += 1;
                        *hits += 1;
                        values[j] = Some(ReducedValues::Predicted(&d.local));
                    } else {
                        if let Some(history) = &mut history {
                            history.miss(j, arena);
                        }
                        active.push(j, d, arena);
                    }
                    continue;
                }
                if let Some(slot) = &mut strict_slots[j] {
                    slot.invalidate_tangent();
                }
                let trial = request.trial.unwrap();
                let anchor = trial.image.as_ref().unwrap().anchors[i].as_ref().unwrap();
                let slot = &mut dst[j];
                slot.limited = false;
                slot.bound_step = None;
                if let OsdiBoundaryOwnership::ClassB {
                    block_id,
                    local_rows,
                } = &self.devices[i]
                {
                    let block = step.private[*block_id].as_ref().unwrap();
                    if request.need_jacobian
                        && passives.bind(j, block).prepare_cache(
                            &mut slot.cache,
                            anchor,
                            *block_id,
                            local_rows,
                            step.k,
                            &d.local,
                        ) == Reuse::MatrixAndRhs
                    {
                        continue;
                    }
                }
                anchor.affine(&d.local, &mut d.affine);
                values[j] = Some(ReducedValues::Affine(anchor, d, arena.scatter()));
            }
            active.evaluate(
                request,
                first,
                |j| self.binding(first + j),
                |j, out, bits| {
                    lane_bits[j] = bits;
                    values[j] = Some(ReducedValues::Active(out));
                },
            )?;
        } else {
            if let Some(history) = history {
                for (j, arena) in batch.iter().enumerate() {
                    history.miss(j, arena);
                }
            }
            OsdiArena::eval_batch_with_bits(
                batch.iter_mut().enumerate(),
                request.x,
                |j| self.binding(first + j),
                step.t,
                request.flags,
                step.gmin,
                request.mapped_stamp(),
                |j, out, bits| {
                    lane_bits[j] = bits;
                    values[j] = Some(ReducedValues::Active(out));
                },
            )
            .map_err(native_error)?;
        }
        for (j, slot) in dst.iter_mut().enumerate() {
            let i = first + j;

            let prior_native = slot.native_jac;
            if request.need_jacobian {
                slot.native_jac = false;
            }
            if request.need_jacobian
                && (!matches!(values[j], Some(ReducedValues::Active(_)))
                    || (tangent.is_some() && probe.is_none()))
            {
                // A latent writer may wake on a subsequent residual. A
                // terminal refresh also retires any previous probe.
                jac[j].probe = None;
            }
            let Some(out) = values[j].as_ref() else {
                // A private block reused both matrix and RHS.
                summary.frozen_mask |= 1 << j;
                debug_assert!(matches!(
                    slot.cache.as_ref().map(|c| c.reuse),
                    Some(Reuse::MatrixAndRhs)
                ));
                continue;
            };
            slot.limit_correction = matches!(out, ReducedValues::Active(a)
                if a.lim_rhs_resist.iter().chain(a.lim_rhs_react).any(|&v| v != 0.));
            (slot.limited, slot.bound_step) = match out {
                ReducedValues::Active(out) => (out.limited, out.bound_step),
                ReducedValues::Affine(..) | ReducedValues::Predicted(_) => (false, None),
            };
            let slopes = &mut jac[j];
            if let (Some(device), ReducedValues::Active(active)) = (&mut strict_slots[j], out) {
                let mut probe_slope = None;
                if !request.need_jacobian {
                    // This lane ran a native probe and advanced its limiter.
                    // Predicted lanes retain the original split stamp at x0.
                    device.invalidate_tangent();
                } else if let Some(policy) = tangent {
                    let anchor = device.tangent.get_or_insert_with(Default::default);
                    if device.reusable && waking & (1 << j) == 0 {
                        anchor.capture(
                            self.binding(i),
                            request.x,
                            active,
                            policy,
                            device.charge_tol,
                            &device.entries,
                        );
                        probe_slope = Some(anchor.probe_slope);
                        if anchor.valid {
                            captured |= 1 << j;
                        }
                    } else {
                        anchor.valid = false;
                    }
                } else if request.trial.is_none() {
                    device.capture_checked(
                        self.binding(i).iter().map(|&p| request.x[p as usize]),
                        active,
                        slot.limit_correction,
                    );
                }
                // StrictDevice::bank qualifies the replayable 12-state
                // Berkeley adapter. Never promote a residual to a tangent.
                if request.need_jacobian && probe.is_some() {
                    let anchor = slopes
                        .probe
                        .get_or_insert_with(|| Box::new(ProbeAnchor::new(&device.entries)));
                    if slot.limit_correction {
                        anchor.radius = -1.;
                    } else {
                        anchor.stage(self.binding(i), request.x, active, step.k, probe_slope);
                    }
                }
            }
            // Only a native, unlimited Jacobian in this bank can refer to
            // the previous native tangent. Synthetic callbacks emit no bits.
            let native_jac = request.need_jacobian
                && bypass
                && matches!(out, ReducedValues::Active(_))
                && (synthetic | reused) & (1 << j) == 0
                && !slot.limited;
            let bits = if unchanged & (1 << j) != 0 && slot.last_k_bits == step.k.to_bits() {
                abi::RET_UNCHANGED_JAC
            } else if native_jac
                && prior_native
                && same_reference
                && slot.last_k_bits == step.k.to_bits()
            {
                lane_bits[j]
            } else {
                0
            };
            let (block_id, local_rows) = match &self.devices[i] {
                OsdiBoundaryOwnership::ClassA { red_rows, stamps } => {
                    slot.cache = None;
                    let initialized = !slot.local.is_empty();
                    slot.local.clear();
                    slot.local
                        .extend((0..red_rows.len()).map(|r| out.delta_rhs(r, step.k)));
                    if !request.need_jacobian {
                        continue;
                    }
                    slot.native_jac = native_jac;
                    let same_k = initialized && slot.last_k_bits == step.k.to_bits();
                    slot.last_k_bits = step.k.to_bits();
                    if let ReducedValues::Active(active) = out {
                        slot.last_affine = None;
                        let mut same = same_k && slopes.combined.len() == active.jr.len();
                        slopes.prepare(out, true);
                        if same && bits & abi::RET_UNCHANGED_JAC != 0 {
                            summary.frozen_mask |= 1 << j;
                            continue;
                        }
                        for s in stamps {
                            let v = active.jr[s.entry] + step.k * active.jq[s.entry];
                            same &= v.to_bits() == slopes.combined[s.entry].to_bits();
                            slopes.combined[s.entry] = v;
                        }
                        if same {
                            summary.frozen_mask |= 1 << j;
                        }
                    } else if let ReducedValues::Affine(anchor, ..) = out {
                        if same_k
                            && slot
                                .last_affine
                                .as_ref()
                                .is_some_and(|a| Arc::ptr_eq(a, anchor))
                        {
                            summary.frozen_mask |= 1 << j;
                        } else {
                            slot.last_affine = Some(Arc::clone(anchor));
                            slopes.prepare(out, true);
                            out.jacobian(step.k, |entry, _, _, v| slopes.combined[entry] = v);
                        }
                    }
                    continue;
                }
                OsdiBoundaryOwnership::ClassB {
                    block_id,
                    local_rows,
                } => (block_id, local_rows),
                OsdiBoundaryOwnership::ClassC => unreachable!(),
            };
            let input = step.private[*block_id].as_ref().unwrap();
            let mut block = passives.bind(j, input);
            block.stamps = gather.stamps.lane(j);
            if !request.need_jacobian {
                // A residual overwrites just the correction column. Keep
                // the private factors if the local tangent survives.
                if let Some(cache) = slot.cache.as_mut().filter(|c| c.anchor.is_none()) {
                    cache.rhs.clear();
                    cache.reuse = Reuse::Matrix;
                } else {
                    slot.cache = None;
                }
            } else if (reused | captured) & (1 << j) != 0 {
                // Identical packed bias and RC inputs also preserve the
                // eliminated RHS. A moved bias needs a fresh RHS solve.
                let bias = self.binding(i).iter().map(|&r| request.x[r as usize]);
                if block.prepare_tangent(
                    &mut slot.cache,
                    None,
                    *block_id,
                    local_rows,
                    step.k,
                    bias,
                    reused & (1 << j) != 0,
                ) == Reuse::MatrixAndRhs
                {
                    summary.frozen_mask |= 1 << j;
                    continue;
                }
            } else if let ReducedValues::Active(out) = out {
                if let Some(anchor) = locked.and_then(|s| s.matching_anchor(i, out, step.gmin)) {
                    // An empty projection distinguishes a verified native
                    // RHS from an affine RHS, including signed zeros.
                    if block.prepare_cache(
                        &mut slot.cache,
                        anchor,
                        *block_id,
                        local_rows,
                        step.k,
                        &[],
                    ) == Reuse::MatrixAndRhs
                    {
                        summary.frozen_mask |= 1 << j;
                        continue;
                    }
                } else {
                    slot.cache = None;
                }
            }
            if assembly.is_ok() {
                let start = MEASURE.then(Instant::now);
                if request.need_jacobian {
                    slot.native_jac = native_jac;
                }
                assembly = if let Some(worker) = &mut tape {
                    worker
                        .assemble(
                            j,
                            &block,
                            local_rows,
                            step.k,
                            out,
                            slot,
                            slopes,
                            bits,
                            request.need_jacobian,
                        )
                        .map(|frozen| {
                            if request.need_jacobian && frozen {
                                summary.frozen_mask |= 1 << j;
                            }
                        })
                } else if request.need_jacobian {
                    block
                        .assemble_jacobian(bits, local_rows, step.k, out, slot, slopes)
                        .map(|frozen| {
                            if frozen {
                                summary.frozen_mask |= 1 << j;
                            }
                        })
                } else {
                    block.assemble::<false>(local_rows, step.k, out, slot, slopes, true)
                };
                if let Some(start) = start {
                    let span = (start, Instant::now());
                    let replay = !request.need_jacobian || summary.frozen_mask & (1 << j) != 0;
                    observation
                        .as_deref_mut()
                        .unwrap()
                        .assembly(j, span, input, step.k, out, replay);
                }
            }
        }
        assembly?;
        summary.collect(dst);
        Ok(())
    }

    // Standalone tests also exercise arbitrary block numbering with passive
    // gaps. Feed the same flat back substitution used by the circuit driver.
    #[cfg(test)]
    fn expand_private_deltas(
        &self,
        scratch: &ReducedScratch,
        dx_red: &[f64],
        blocks: &mut [Vec<f64>],
    ) -> Result<()> {
        let mut offsets = vec![0; blocks.len() + 1];
        for device in &self.devices {
            if let OsdiBoundaryOwnership::ClassB {
                block_id,
                local_rows,
            } = device
            {
                offsets[block_id + 1] = local_rows.len() - self.boundaries[*block_id].len();
            }
        }
        for i in 0..blocks.len() {
            offsets[i + 1] += offsets[i];
        }
        let mut flat = vec![0.; offsets[blocks.len()]];
        self.expand_private_range(scratch, dx_red, 0..self.devices.len(), &offsets, &mut flat)?;
        for (dst, range) in blocks.iter_mut().zip(offsets.windows(2)) {
            if range[0] != range[1] {
                *dst = flat[range[0]..range[1]].to_vec();
            }
        }
        Ok(())
    }

    /// Recover private corrections into the worker's contiguous block range.
    pub(super) fn expand_private_range(
        &self,
        scratch: &ReducedScratch,
        dx_red: &[f64],
        range: std::ops::Range<usize>,
        offsets: &[usize],
        private_dx_out: &mut [f64],
    ) -> Result<()> {
        if !self.eligible_for_reduced_newton
            || scratch.outputs.len() != self.devices.len()
            || dx_red.len() != self.n_red
            // Expansion partitions cover the whole device range and join
            // before publication. Only the first validates the shared RHS.
            || (range.start == 0 && !all_finite(dx_red))
        {
            return Err(error("invalid reduced OSDI correction"));
        }
        let base = offsets[range.start];
        if !self.five.is_empty() {
            let slots = &scratch.outputs[range.clone()];
            let pins = &self.five[range.clone()];
            let (blocks, tail) = private_dx_out.as_chunks_mut::<5>();
            if !tail.is_empty() || blocks.len() != slots.len() {
                return Err(error("missing private OSDI correction block"));
            }
            // Validate every split, including the last, before relying on
            // the one-to-one binding between factors and output chunks.
            if offsets[range.start..=range.end]
                .iter()
                .enumerate()
                .any(|(i, &v)| v != base + i * 5)
            {
                return Err(error("missing private OSDI correction block"));
            }
            if !scratch.factors.is_empty() {
                return tape::expand(&scratch.factors, range.start, pins, dx_red, blocks);
            }
            for ((saved, pins), dx) in slots.iter().zip(pins).zip(blocks) {
                match pins.len {
                    1 => saved.expand_five::<7>(&pins.rows[..1], dx_red, dx),
                    2 => saved.expand_five::<8>(&pins.rows[..2], dx_red, dx),
                    3 => saved.expand_five::<9>(&pins.rows[..3], dx_red, dx),
                    _ => saved.expand_five::<10>(&pins.rows, dx_red, dx),
                }?;
            }
            return Ok(());
        }
        for (device, saved) in self.devices[range.clone()]
            .iter()
            .zip(&scratch.outputs[range])
        {
            let OsdiBoundaryOwnership::ClassB {
                block_id,
                local_rows,
            } = device
            else {
                continue;
            };
            let boundary = &self.boundaries[*block_id];
            let n = local_rows.len();
            let ni = n - boundary.len();
            let start = offsets[*block_id] - base;
            let dx = private_dx_out
                .get_mut(start..offsets[block_id + 1] - base)
                .filter(|dx| dx.len() == ni)
                .ok_or_else(|| error("missing private OSDI correction block"))?;
            let cols = saved.permutation.columns();
            if cols.len() != ni || saved.local.len() != n * (n + 1) {
                return Err(error("invalid private OSDI factors"));
            }
            let row = |i: usize| &saved.local[i * (n + 1)..][..=n];
            let reduced_rhs = |row: &[f64]| {
                let mut rhs = row[n];
                for (&a, &r) in row[ni..n].iter().zip(boundary) {
                    rhs -= a * dx_red[r as usize];
                }
                rhs
            };
            match ni {
                1 => dx[0] = reduced_rhs(row(0)) / row(0)[0],
                2 => {
                    let second = reduced_rhs(row(1)) / row(1)[1];
                    dx[cols[1] as usize] = second;
                    dx[cols[0] as usize] = (reduced_rhs(row(0)) - row(0)[1] * second) / row(0)[0];
                }
                5 if (1..=4).contains(&boundary.len()) => {
                    match boundary.len() {
                        1 => saved.expand_five::<7>(boundary, dx_red, dx),
                        2 => saved.expand_five::<8>(boundary, dx_red, dx),
                        3 => saved.expand_five::<9>(boundary, dx_red, dx),
                        _ => saved.expand_five::<10>(boundary, dx_red, dx),
                    }?;
                    continue;
                }
                _ => {
                    for i in (0..ni).rev() {
                        let row = row(i);
                        let mut rhs = reduced_rhs(row);
                        for j in i + 1..ni {
                            rhs -= row[j] * dx[cols[j] as usize];
                        }
                        dx[cols[i] as usize] = rhs / row[i];
                    }
                }
            }
            if dx.iter().any(|v| !v.is_finite()) {
                return Err(error("nonfinite private OSDI correction"));
            }
        }
        Ok(())
    }

    /// Add the OSDI Newton correction system J dx = lim - f + k (lim_q - q).
    /// The caller seeds boundary passive terms and history, and supplies private
    /// inputs by original block ID. Return limiting and the tightest step bound.
    pub(super) fn evaluate_and_stamp_reduced<'a>(
        &self,
        context: impl Into<ReducedContext<'a>>,
        scratch: &mut ReducedScratch,
        step: ReducedStep<'_>,
        jac: Option<&mut Matrix>,
        rhs: &mut [f64],
    ) -> Result<(bool, f64)> {
        let pool;
        let mut guard;
        let context = context.into();
        let fixed_passives = matches!(context, ReducedContext::Native(_));
        let (arenas, native) = match context {
            ReducedContext::Locked(arenas) => (arenas, None),
            ReducedContext::Native(native) | ReducedContext::Standalone(native) => {
                pool = native.pool.clone();
                guard = pool.lock().unwrap();
                guard.workers = native.workers;
                (&mut *guard, Some(native))
            }
        };
        // Specialize the entire worker loop so the default path has no
        // clocks, shadow state or instrumentation branches inside a tile.
        if arenas.shadow.is_some() && step.mode.analysis == Analysis::Tran {
            self.reduced_pass::<true>(arenas, native, fixed_passives, scratch, step, jac, rhs)
        } else {
            self.reduced_pass::<false>(arenas, native, fixed_passives, scratch, step, jac, rhs)
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn reduced_pass<const MEASURE: bool>(
        &self,
        arenas: &mut Arenas,
        native: Option<&mut Native>,
        fixed_passives: bool,
        scratch: &mut ReducedScratch,
        step: ReducedStep<'_>,
        jac: Option<&mut Matrix>,
        rhs: &mut [f64],
    ) -> Result<(bool, f64)> {
        let need_jacobian = jac.is_some();
        // A failed pass must not leave older factors available for expansion.
        let mut outputs = std::mem::take(&mut scratch.outputs);
        if outputs.is_empty() {
            scratch.scatter.invalidate();
        }
        scratch.private_norm = 0.;
        scratch.limit_correction = false;
        if !self.eligible_for_reduced_newton
            || arenas.devices.len() != self.devices.len()
            || native
                .as_ref()
                .is_some_and(|n| n.devices.len() != self.devices.len())
            || step.x.len() != self.n_red
            || jac.as_ref().is_some_and(|m| m.dim() != self.n_red)
            || (!need_jacobian && outputs.len() != self.devices.len())
            || rhs.len() != self.n_red
            || !step.k.is_finite()
        {
            return Err(error("invalid reduced OSDI system"));
        }
        // Reject malformed inputs before any arena can advance its epoch.
        if !all_finite(step.x) {
            return Err(error("nonfinite reduced OSDI voltage"));
        }
        arenas.observe_bias(step.mode.analysis, step.gmin);
        let passive_generation = arenas.passive_generation;
        if scratch.private_owner.as_ptr() != Arc::as_ptr(&arenas.jacobian_generation) {
            // Different pools can have the same numeric generation.
            scratch.private_owner = Arc::downgrade(&arenas.jacobian_generation);
            for slab in &mut scratch.passives {
                slab.key = None;
            }
        }
        let blocks = |i: usize| {
            self.gathers[i]
                .blocks
                .iter()
                .map(|&(j, id, _)| (j, step.private[id].as_ref().unwrap()))
        };
        let mut voltage_len = 0;
        for (i, gather) in self.gathers.iter().enumerate() {
            voltage_len += gather.len;
            let missing = || error("missing private OSDI block");
            if self.five.is_empty() {
                for &(_, id, ni) in &gather.blocks {
                    let block = step
                        .private
                        .get(id)
                        .and_then(Option::as_ref)
                        .ok_or_else(missing)?;
                    block.validate(ni, ni + self.boundaries[id].len())?;
                }
            } else {
                // FivePins already proved the ordering and the bound on n.
                // Still validate every supplied slice before any callback.
                let first = i * REDUCED_CHUNK;
                let chunk = step
                    .private
                    .get(first..first + gather.blocks.len())
                    .ok_or_else(missing)?;
                for block in chunk {
                    block.as_ref().ok_or_else(missing)?.validate(5, 9)?;
                }
            }
            // A residual must use the previous chord. Reject changed inputs
            // before any worker can advance a limiter in another chunk.
            if !need_jacobian
                && !gather.blocks.is_empty()
                && !scratch.passives.get(i).is_some_and(|slab| {
                    slab.matches(blocks(i), passive_generation, step.k, fixed_passives)
                })
            {
                return Err(error("missing frozen private OSDI factors"));
            }
        }

        let x = step.x;
        // A fresh callback may issue a new epoch even at identical bias.
        // Never carry an image across a Jacobian, accepted chord, pool
        // replacement, or a trial that may run a separate time probe.
        let retry = scratch
            .restored_probe
            .take()
            .is_some_and(|(owner, generation)| {
                !need_jacobian
                    && generation == arenas.generation
                    && native.as_ref().is_some_and(|n| {
                        n.trial.is_none() && owner.as_ptr() == Arc::as_ptr(&n.pool)
                    })
            });
        let live = scratch.take_tangent(arenas);
        let same_reference = arenas.reduced_reference.as_ptr() == Arc::as_ptr(&scratch.reference);
        arenas.invalidate()?;
        let locked = if native.is_none() && step.mode.analysis == Analysis::Tran && !step.mode.init
        {
            arenas.reduced_trial.upgrade()
        } else {
            None
        };
        let mut latent_bound = None;
        let mut trial = None;
        let mut devices = &mut [][..];
        let mut bypass = None;
        let mut policy = None;
        let mut probe = None;
        let mut probe_stats = None;
        let mut tangent = None;
        let mut tangent_stats = None;
        let mut vx = None;
        let mut vx_retry = false;
        let stage = arenas.stage.get();
        let key = [
            stage,
            step.t.to_bits(),
            step.k.to_bits(),
            step.gmin.to_bits(),
        ];
        let live = live.filter(|stamp| stamp.key == key);
        let previous = scratch.probe_key.take();
        let mut mode = step.mode;
        let measured = crate::profiling::Stage::Eval.enter().is_some();
        if measured && mode.analysis == Analysis::Tran {
            arenas.transient_profile = true;
        }
        if let Some(native) = native {
            // The initialization timing read consumed the previous interval.
            // A reduced-only run need not go through a full Newton stamp.
            if measured && (native.reduced_newton || arenas.bsim4_preset != 0) {
                native
                    .bypass_profile
                    .get_mut()
                    .unwrap()
                    .get_or_insert((0, 0));
            }
            mode.fast_residual = native.fast_residual && mode.analysis == Analysis::Tran;
            if native.reduced_newton
                && arenas.taylor_sample_stage != Some(stage)
                && need_jacobian
                && mode.analysis == Analysis::Tran
                && mode.limit
                && !mode.init
                && native.bypass.is_none()
                && !arenas.strict.is_empty()
                && arenas.history_dependent.is_empty()
            {
                let mx = native
                    .trial
                    .as_ref()
                    .is_some_and(|t| t.config.rho_v == crate::tral::MX_RADIUS);
                tangent = Some(TangentPolicy {
                    radius: sample_radius(mx),
                    abstol: native.tral_tolerances[1],
                    k: step.k,
                    reuse: live.is_some(),
                });
            }
            if !need_jacobian {
                native.residual_evals += 1;
            }
            let reuse = need_jacobian
                && native.bypass.is_some()
                && native.trial.is_none()
                && mode.analysis == Analysis::Tran
                && mode.limit
                && !mode.init;
            if reuse {
                native.clear_endpoint();
                policy = native.begin_bypass(arenas, step.t, mode, true, StampForm::Delta)?;
            } else {
                native.reset_bypass();
            }
            if mode.limit
                && !mode.init
                && mode.analysis == Analysis::Tran
                && !arenas.strict.is_empty()
                && native.bypass.is_none()
                && (need_jacobian || previous == Some(key))
            {
                probe = scratch.probe_tolerances;
            }
            if native.trial.is_some() {
                latent_bound = native.select_latent(
                    step.t,
                    x,
                    step.mode,
                    step.gmin,
                    false,
                    false,
                    arenas,
                    Some((self, &step)),
                    false,
                )?;
                trial = native.trial.as_ref();
            } else {
                native.non_trial_passes += 1;
                native.tral_stats.total_device_evals += self.devices.len() as u64;
                native.tral_stats.active_evals += self.devices.len() as u64;
            }
            if trial.is_some() || reuse || tangent.is_some() || (probe.is_some() && !need_jacobian)
            {
                devices = &mut native.devices;
            }
            vx_retry = native.vx.as_ref().is_some_and(|bank| bank.retry);
            if native.reduced_newton
                && trial.is_none()
                && mode.analysis == Analysis::Tran
                && mode.limit
                && !mode.init
                && !arenas.exact_step
                && step.k > 0.
                && !vx_retry
                && native.vx.is_some()
            {
                vx = native
                    .vx
                    .as_mut()
                    .map(|bank| (bank, &mut native.tral_stats));
            } else if reuse {
                bypass = native
                    .bypass
                    .as_mut()
                    .map(|cache| (cache, &mut native.tral_stats));
            } else if tangent.is_some() {
                tangent_stats = Some((&mut native.tral_stats, &mut native.bypass_profile));
            } else if probe.is_some() && !need_jacobian {
                probe_stats = Some(&mut native.tral_stats);
            }
        }
        let flags = stamp_flags(
            mode,
            arenas.bsim4_preset,
            arenas.exact(arenas.taylor_sample_stage == Some(stage)),
            vx_retry,
        );
        let pass = (flags & (abi::EVAL_BYPASS_AX | abi::EVAL_BYPASS_MX) != 0)
            .then(|| arenas.bsim4_pass(need_jacobian, measured));
        let jacobian_generation = arenas.jacobian_generation.get();
        let refresh_jacobian = scratch.jacobian_generation != jacobian_generation;
        #[cfg(test)]
        let disable_private_cache = arenas.disable_private_cache;
        scratch
            .passives
            .resize_with(self.gathers.len(), PassiveChunk::default);
        let mut passives = scratch.passives.iter_mut();
        scratch.scatter.five.resize_with(
            self.five.len().div_ceil(REDUCED_CHUNK),
            scatter::FiveTile::default,
        );
        scratch
            .factors
            .resize_with(scratch.scatter.five.len(), tape::Batch::default);
        let mut tiles = scratch.scatter.five.iter_mut().zip(&mut scratch.factors);
        let mut counters = arenas
            .bsim4_lanes
            .as_deref_mut()
            .unwrap_or_default()
            .iter_mut();
        let request = DeviceEvaluation {
            trial,
            latent: latent_bound.is_some(),
            x,
            t: step.t,
            flags,
            gmin: step.gmin,
            mode,
            need_jacobian,
            tangent_source: live.map_or(TangentSource::Newton, |s| s.source),
            affine_stamp: false,
            combined: None,
        };
        outputs.resize_with(self.devices.len(), ReducedOutput::default);
        // An exact retry or initialization pass can replace the split
        // tangent. Only a VX pool can own these generation keys.
        if arenas.vx && need_jacobian {
            let owner = vx.as_ref().map(|(bank, _)| &bank.owner);
            if owner.is_none_or(|key| scratch.vx_owner.as_ptr() != Arc::as_ptr(key)) {
                scratch.vx_owner = owner.map(Arc::downgrade).unwrap_or_default();
                for slot in outputs.iter_mut() {
                    slot.vx_epoch = 0;
                }
            }
        }
        let workers = eval_workers(arenas.workers, self.devices.len());
        let chunk = REDUCED_CHUNK;
        scratch
            .physical
            .devices
            .resize_with(self.devices.len(), DeviceSlopes::default);
        let mut slab = bypass.as_mut().map(|(cache, _)| cache.prepare(policy));
        let use_strict = need_jacobian
            && slab.is_none()
            && mode.analysis == Analysis::Tran
            && trial.is_none()
            && mode.limit
            && !mode.init
            && !arenas.strict.is_empty();
        let save_misses = !need_jacobian && mode.limit;
        if save_misses {
            scratch
                .probe_history
                .resize_with(self.devices.len().div_ceil(chunk), ProbeBatch::default);
        }
        scratch.summaries.resize(
            self.devices.len().div_ceil(chunk),
            ReducedSummary::default(),
        );

        let need_slots = use_strict
            || tangent.is_some()
            || (probe.is_some() && (need_jacobian || live.is_some()));
        let mut history = scratch.probe_history.iter_mut();
        let mut strict = arenas.strict.chunks_mut(chunk);
        let mut instances = devices.chunks_mut(chunk);
        let mut dormant = vx.as_mut().map(|(bank, _)| bank.lanes.chunks_mut(chunk));
        let mut shadow = if MEASURE {
            arenas.shadow.as_deref_mut()
        } else {
            None
        };
        let mut observations = shadow.as_mut().map(|s| s.chunks.iter_mut());
        let batch = &mut arenas.devices.direct;
        arenas.devices.voltages.resize(voltage_len, 0.);
        let mut voltages = arenas.devices.voltages.as_mut_slice();
        let jobs = batch
            .chunks_mut(chunk)
            .zip(outputs.chunks_mut(chunk))
            .zip(scratch.physical.devices.chunks_mut(chunk))
            .zip(&mut scratch.summaries)
            .enumerate()
            .map(|(i, (((batch, dst), slopes), summary))| {
                let (local, tail) = std::mem::take(&mut voltages).split_at_mut(self.gathers[i].len);
                voltages = tail;
                (
                    i * chunk,
                    passives.next().unwrap(),
                    tiles.next().map(|(values, batch)| tape::Worker {
                        ops: &self.gathers[i].tape,
                        batch,
                        values,
                    }),
                    pass.and_then(|p| counters.next().map(|c| (c, p))),
                    if save_misses {
                        let state = history.next().unwrap();
                        if !retry {
                            state.restored = 0;
                        }
                        Some(state)
                    } else {
                        None
                    },
                    slab.as_mut().map(|cache| cache.take(batch.len())),
                    dormant.as_mut().and_then(Iterator::next),
                    batch,
                    instances.next().unwrap_or_default(),
                    if need_slots {
                        strict.next().unwrap()
                    } else {
                        &mut []
                    },
                    dst,
                    slopes,
                    summary,
                    local,
                    observations.as_mut().and_then(Iterator::next),
                )
            });
        // Only fatal callbacks participate in the pool's first-error
        // selection. Keep the earliest fallback separately in device order.
        let fallback = Mutex::new(None);
        let dispatch = MEASURE.then(Instant::now);
        let result = eval_jobs(
            jobs,
            workers,
            |(
                first,
                passives,
                tile,
                counter,
                history,
                tangents,
                lanes,
                batch,
                devices,
                slots,
                dst,
                slopes,
                summary,
                local,
                mut observation,
            )| {
                let mut lane_bits = [0; REDUCED_CHUNK];
                let counter = counter.and_then(|(counter, pass)| {
                    if pass == Bsim4Pass::Unmeasured {
                        counter.begin(pass, batch);
                        None
                    } else {
                        counter.begin(Bsim4Pass::LaneBits, batch);
                        Some((counter, pass))
                    }
                });
                let mut local_hits = 0;
                let start = MEASURE.then(Instant::now);
                let i = first / chunk;
                if need_jacobian && !self.gathers[i].blocks.is_empty() {
                    #[cfg(test)]
                    if disable_private_cache {
                        passives.key = None;
                    }
                    let current =
                        passives.prepare(blocks(i), passive_generation, step.k, fixed_passives);
                    if current && refresh_jacobian {
                        if lanes.is_some() {
                            // Only a bank-owned split tangent can outlive a
                            // limiter rollback. Recheck the epoch at emission.
                            for slot in &mut *dst {
                                slot.native_jac = false;
                                if slot.vx_epoch == 0 {
                                    slot.active_revision = 0;
                                }
                            }
                        } else {
                            passives.invalidate_factors();
                        }
                    }
                }
                let result = Self::evaluate_chunk::<MEASURE>(
                    self,
                    &step,
                    &request,
                    locked.as_deref(),
                    first,
                    batch,
                    same_reference,
                    passives,
                    &mut lane_bits,
                    slots,
                    tangent,
                    probe,
                    history,
                    tangents,
                    lanes,
                    &mut local_hits,
                    devices,
                    dst,
                    slopes,
                    summary,
                    local,
                    tile,
                    observation.as_deref_mut(),
                );
                if let Some((counter, pass)) = counter {
                    counter.record_lanes(pass, &lane_bits[..batch.len()], batch);
                }
                if let Some(start) = start {
                    observation.unwrap().span = Some((start, Instant::now()));
                }
                summary.hits = local_hits;
                if let Err(err) = result {
                    if is_fatal_osdi_error(&err) {
                        return Err(err);
                    }
                    let mut saved = fallback.lock().unwrap();
                    if saved.as_ref().is_none_or(|(index, _)| first < *index) {
                        *saved = Some((first, err));
                    }
                }
                Ok(())
            },
        );
        if let Some(s) = &mut shadow {
            s.evaluated(
                self,
                stage,
                need_jacobian,
                &step,
                &arenas.devices.voltages,
                dispatch.unwrap().elapsed(),
            );
        }
        let fallback = fallback.into_inner().unwrap();
        let hits =
            if tangent_stats.is_some() || probe_stats.is_some() || bypass.is_some() || vx.is_some()
            {
                scratch
                    .summaries
                    .iter_mut()
                    .map(|s| std::mem::take(&mut s.hits))
                    .sum::<u64>()
            } else {
                0
            };
        scratch.probe_anchor_hits = if vx.is_some() && !need_jacobian {
            hits
        } else {
            0
        };
        scratch.probe_anchor_misses = 0;
        if let Some((_, stats)) = vx {
            stats.active_evals -= hits;
            stats.latent_hits += hits;
            stats.wake_events += scratch
                .summaries
                .iter()
                .map(|s| u64::from(s.wakes))
                .sum::<u64>();
        }
        if let Some((stats, profile)) = tangent_stats {
            stats.active_evals -= hits;
            stats.latent_hits += hits;
            Native::profile_bypass(profile, 0, hits);
        }
        if let Some(stats) = probe_stats {
            scratch.probe_anchor_hits = hits;
            scratch.probe_anchor_misses = scratch
                .probe_history
                .iter()
                .map(|b| u64::from(b.misses))
                .sum();
            stats.active_evals -= hits;
            stats.latent_hits += hits;
        }
        if let Some((cache, stats)) = bypass {
            cache.hits = hits;
            stats.active_evals -= cache.hits;
            stats.latent_hits += cache.hits;
            // Publish only complete tangents. The full SAMPLE pass consumes
            // this same key and requires exact F and Q at the expanded bias.
            if result.is_ok() && fallback.is_none() {
                cache.last = Some((stage, step.t.to_bits()));
            }
        }
        result?;
        if let Some((_, err)) = fallback {
            return Err(err);
        }

        #[cfg(test)]
        if need_jacobian {
            for (gather, summary) in self.gathers.iter().zip(&scratch.summaries) {
                arenas.private_matrix_hits += gather
                    .blocks
                    .iter()
                    .filter(|&&(lane, _, _)| summary.frozen_mask & (1 << lane) != 0)
                    .count();
            }
        }
        scratch.probe_key = probe.map(|_| key);
        let start = MEASURE.then(Instant::now);
        self.stamp_reduced(
            &outputs,
            scratch,
            rhs,
            jac,
            workers,
            step.k,
            shadow.as_mut().map(|s| &mut s.scatter),
        )?;
        if let Some(s) = shadow {
            s.scattered(start.unwrap().elapsed());
        }
        // Ordinary residual-only callbacks preserve a native tangent. A
        // trial capture can request a new Jacobian even on a residual pass.
        if need_jacobian || (same_reference && trial.is_none()) {
            arenas.reduced_reference = Arc::downgrade(&scratch.reference);
        }
        let status = scratch.fold_summaries(latent_bound.unwrap_or(f64::INFINITY));
        if !need_jacobian {
            // Native misses retired their own split stamps in evaluate_chunk.
            // Keep the original x0 through a chain of predictions. A Newton
            // retry after a partial probe still requires exact stationary hits.
            if let Some(mut stamp) = live.filter(|_| probe.is_some() && hits != 0) {
                if hits != self.devices.len() as u64 {
                    stamp.source = TangentSource::PartialProbe;
                } else if stamp.source == TangentSource::Newton {
                    stamp.source = TangentSource::Probe;
                }
                arenas.record_newton(step.t, step.gmin);
                arenas.tangent_at = Some(stamp);
                scratch.tangent_generation = Some(arenas.generation);
            }
            scratch.outputs = outputs;
            return Ok(status);
        }
        // Only a successful Jacobian stamp consumes a pending refresh.
        scratch.jacobian_generation = jacobian_generation;
        if use_strict || tangent.is_some() {
            arenas.record_newton(step.t, step.gmin);
            arenas.tangent_at = tangent.map(|_| TangentStamp {
                key,
                source: TangentSource::Newton,
            });
            scratch.tangent_generation = tangent.map(|_| arenas.generation);
        }
        scratch.outputs = outputs;
        Ok(status)
    }
}

// A latent anchor and the last native limiter input have independent
// lifetimes. Keep only overrides, in lane order, alongside the anchors.
type LimiterBiases = Arc<[(usize, Arc<[f64]>)]>;

#[derive(Debug, Clone)]
pub(crate) struct TralImage {
    anchors_image: crate::tral::TralImage,
    pub(super) limiter_biases: LimiterBiases,
    // Derived from the validated noise configuration, never serialized.
    clocked_charge: bool,
}

impl From<TralImage> for crate::tral::TralImage {
    fn from(image: TralImage) -> Self {
        image.anchors_image
    }
}

impl std::ops::Deref for TralImage {
    type Target = crate::tral::TralImage;

    fn deref(&self) -> &Self::Target {
        &self.anchors_image
    }
}

impl std::ops::DerefMut for TralImage {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.anchors_image
    }
}

impl TralImage {
    // A packed nonzero word never has a zero byte mask.
    const PACKED_PREFIX: [u8; 2] = [1, 0];
    const BIAS_PREFIX: [u8; 2] = [3, 0];

    fn write_biases(&self, w: &mut crate::disk_io::Encoder) {
        w.word(self.limiter_biases.len() as u64);
        for (i, bias) in self.limiter_biases.iter() {
            w.word(*i as u64);
            w.floats(bias);
        }
    }

    fn read_biases(
        r: &mut crate::disk_io::Decoder<'_>,
        circuit: &Circuit,
    ) -> Result<LimiterBiases> {
        let count = r.count(16)?;
        let layouts = &circuit.core.layouts;
        if count == 0 || count > layouts.len() {
            return Err(crate::disk_io::invalid());
        }
        let mut next = 0;
        (0..count)
            .map(|_| {
                let i = r.size()?;
                if i < next || i >= layouts.len() {
                    return Err(crate::disk_io::invalid());
                }
                next = i + 1;
                let bias = r.floats(layouts[i].rows().len())?;
                if bias.iter().any(|v| !v.is_finite()) {
                    return Err(crate::disk_io::invalid());
                }
                Ok((i, bias))
            })
            .collect()
    }

    fn write_cooldown(w: &mut crate::disk_io::Encoder, until: &[u64]) {
        w.word(until.len() as u64);
        for &step in until {
            w.word(step);
        }
    }

    fn read_cooldown(r: &mut crate::disk_io::Decoder<'_>, devices: usize) -> Result<Arc<[u64]>> {
        if r.count(8)? != devices {
            return Err(crate::disk_io::invalid());
        }
        (0..devices).map(|_| r.word()).collect()
    }

    // A checkpoint resumes at step + 1. Older images may still contain
    // an array whose last active writer expired at the accepted step.
    fn cooling_after(&self, step: u64) -> Option<&[u64]> {
        self.cooldown_until
            .as_deref()
            .filter(|until| until.iter().any(|&end| end > step))
    }

    pub(crate) fn encode(&self, w: &mut crate::disk_io::Encoder) {
        if !self.limiter_biases.is_empty() {
            // Zero is never a valid cooldown count for a native bank.
            w.word(u64::MAX);
            w.word(0);
            self.write_biases(w);
        }
        if let Some(until) = self.cooling_after(self.step) {
            w.word(u64::MAX); // reserved invalid step in the original format
            Self::write_cooldown(w, until);
        }
        self.anchors_image.encode(w);
    }

    pub(crate) fn pack(&self) -> Arc<[u8]> {
        let anchors = self.anchors_image.pack();
        let cooldown = self.cooling_after(self.step);
        if cooldown.is_none() && self.limiter_biases.is_empty() {
            return anchors;
        }
        let mut w = crate::disk_io::Encoder(Vec::new());
        if !self.limiter_biases.is_empty() {
            w.0.extend(Self::BIAS_PREFIX);
            self.write_biases(&mut w);
        }
        if let Some(until) = cooldown {
            w.0.extend(Self::PACKED_PREFIX);
            Self::write_cooldown(&mut w, until);
        }
        w.0.extend_from_slice(&anchors);
        w.0.into()
    }

    pub(crate) fn unpack(circuit: &Circuit, bytes: &[u8]) -> Result<Self> {
        let mut r = crate::disk_io::Decoder(bytes);
        let limiter_biases = if let Some(rest) = r.0.strip_prefix(&Self::BIAS_PREFIX) {
            r.0 = rest;
            Self::read_biases(&mut r, circuit)?
        } else {
            Default::default()
        };
        let cooldown = if let Some(rest) = r.0.strip_prefix(&Self::PACKED_PREFIX) {
            r.0 = rest;
            Some(Self::read_cooldown(&mut r, circuit.core.layouts.len())?)
        } else {
            None
        };
        let mut anchors_image = crate::tral::TralImage::unpack(circuit, r.0)?;
        anchors_image.cooldown_until = cooldown;
        // A portable checkpoint is validated before its new workspace exists.
        // Carry the endpoint policy with the anchors across that first trial.
        let w = circuit.workspace.lock().unwrap();
        Ok(Self {
            anchors_image,
            limiter_biases,
            clocked_charge: w.native.as_ref().is_some_and(|n| n.clocked_charge),
        })
    }
}

impl Circuit {
    pub(crate) fn restore_tral_stats(&self, stats: crate::TralStats) {
        if let Some(native) = &mut self.workspace.lock().unwrap().native {
            native.reset_tral_stats(stats);
        }
    }
    // Both the inner packed anchor decoder and disk continuation use this reader.
    pub(crate) fn decode_tral<T: From<TralImage>>(
        &self,
        r: &mut crate::disk_io::Decoder<'_>,
    ) -> Result<T> {
        let w = self.workspace.lock().unwrap();
        let native = w.native.as_ref().ok_or_else(crate::disk_io::invalid)?;
        let mut step = r.word()?;
        let limiter_biases = if step == u64::MAX && r.0.starts_with(&0u64.to_le_bytes()) {
            r.word()?;
            let biases = TralImage::read_biases(r, self)?;
            step = r.word()?;
            biases
        } else {
            Default::default()
        };
        let cooldown_until = if step == u64::MAX {
            let until = TralImage::read_cooldown(r, native.devices.len())?;
            step = r.word()?;
            Some(until)
        } else {
            None
        };
        if self.tral.is_none() || step == u64::MAX || r.size()? != native.devices.len() {
            return Err(crate::disk_io::invalid());
        }
        let anchors = native
            .devices
            .iter()
            .map(|d| {
                r.flag()?
                    .then(|| {
                        Anchor::decode(
                            r,
                            step,
                            d.slots.rows.len(),
                            &d.gauge,
                            &d.slots.static_slots,
                            &d.slots.charge_slots,
                        )
                        .map(Arc::new)
                    })
                    .transpose()
            })
            .collect::<Result<_>>()?;
        Ok(TralImage {
            anchors_image: crate::tral::TralImage {
                step,
                anchors,
                cooldown_until,
            },
            limiter_biases,
            clocked_charge: native.clocked_charge,
        }
        .into())
    }
    pub(crate) fn active_tral_rows(&self, image: &TralImage) -> Vec<Node> {
        let mut rows: Vec<_> = self
            .core
            .layouts
            .iter()
            .zip(image.anchors.iter())
            .filter(|(_, anchor)| anchor.as_ref().is_none_or(|a| a.step == image.step))
            .flat_map(|(layout, _)| layout.rows.iter().map(|&i| self.residual_row(Node(i))))
            .filter(|&n| n != GROUND)
            .collect();
        rows.sort_unstable();
        rows.dedup();
        rows
    }
}
impl Layout {
    fn from(arena: &OsdiArena) -> Self {
        let map = arena.scatter();
        // A lone diagonal derivative stores an absolute quantity, including
        // a terminal capacitance with an implicit return through ground.
        // Preserve it across a jump, even when its initial value is zero.
        let mut column_entries = vec![0; arena.active_nodes()];
        for (&(_, col), reactive) in map.jacobian.iter().zip(arena.reactive_entries()) {
            if reactive && col != abi::GROUND {
                column_entries[col as usize] += 1;
            }
        }
        let absolute_storage = map
            .jacobian
            .iter()
            .zip(arena.reactive_entries())
            .filter_map(|(&(row, col), reactive)| {
                (reactive
                    && row == col
                    && col != abi::GROUND
                    && map.slot_class[col as usize] != SlotClass::SmallSignal
                    && column_entries[col as usize] == 1)
                    .then_some(row)
            })
            .collect();
        // A comparator has a KVL row without continuous control derivatives.
        // Its current enters one or two terminal KCL rows. A relay also
        // has a diagonal entry for its open (zero current) equation.
        let mut voltage_switches = Vec::new();
        for (flow, &is_flow) in map.local_is_flow.iter().enumerate() {
            if !is_flow {
                continue;
            }
            let branch = flow as u32;
            let mut outputs = map.jacobian.iter().filter_map(|&(r, c)| {
                (c == branch && map.slot_class.get(r as usize) == Some(&SlotClass::Terminal))
                    .then_some(r)
            });
            let Some(p) = outputs.next() else { continue };
            let pins = [p, outputs.next().unwrap_or(abi::GROUND)];
            if outputs.next().is_none()
                && pins[0] != pins[1]
                && map.jacobian.contains(&(branch, p))
                && map
                    .jacobian
                    .iter()
                    .zip(arena.reactive_entries())
                    .all(|(&(r, c), q)| r != branch || (!q && (c == branch || pins.contains(&c))))
            {
                voltage_switches.push((flow, pins));
            }
        }
        let active_entries: Vec<_> = map.active_jacobian_indices().collect();
        let mut active_columns = vec![false; arena.active_nodes()];
        for &k in &active_entries {
            active_columns[map.jacobian[k].1 as usize] = true;
        }
        Self {
            active_entries,
            active_columns: active_columns
                .into_iter()
                .enumerate()
                .filter_map(|(col, active)| active.then_some(col))
                .collect(),
            node_mapping: map.node_mapping.clone(),
            internal: map
                .slot_class
                .iter()
                .map(|&class| class == zams_osdi::SlotClass::Internal)
                .collect(),
            voltage_switches,
            flow_slots: map
                .local_is_flow
                .iter()
                .enumerate()
                .filter_map(|(i, &flow)| flow.then_some(i as u32))
                .collect(),
            non_electrical_slots: map
                .slot_class
                .iter()
                .enumerate()
                .filter_map(|(i, &class)| {
                    (!matches!(
                        class,
                        zams_osdi::SlotClass::Terminal | zams_osdi::SlotClass::Internal
                    ))
                    .then_some(i as u32)
                })
                .chain(arena.implicit_equation_slots())
                .collect(),
            thermal_slots: map
                .slot_class
                .iter()
                .enumerate()
                .filter_map(|(i, &class)| {
                    (class == zams_osdi::SlotClass::Thermal).then_some(i as u32)
                })
                .collect(),
            absolute_storage,
            names: arena.active_node_names(),
            entries: map
                .jacobian
                .iter()
                .zip(arena.reactive_entries())
                .map(|(&(i, j), q)| (i, j, q))
                .collect(),
        }
    }
}

impl BoundLayout {
    pub(super) fn collect(arenas: &[OsdiArena]) -> Vec<Self> {
        // The descriptor fixes names, flow flags and entry order. Its complete
        // node mapping also distinguishes tied, grounded and collapsed variants.
        let mut layouts = std::collections::HashMap::new();
        arenas
            .iter()
            .map(|arena| {
                let key = (
                    arena.node_names().as_ptr(),
                    arena.scatter().node_mapping.as_slice(),
                );
                let layout = layouts
                    .entry(key)
                    .or_insert_with(|| Arc::new(Layout::from(arena)));
                Self {
                    layout: Arc::clone(layout),
                    rows: arena
                        .scatter()
                        .local_to_external
                        .iter()
                        .map(|&r| r as usize)
                        .collect(),
                    charge_conserved: arena.purity_report().charge_conserved,
                }
            })
            .collect()
    }

    pub(super) fn matches(&self, arena: &OsdiArena) -> bool {
        self.rows.iter().copied().eq(arena
            .scatter()
            .local_to_external
            .iter()
            .map(|&r| r as usize))
            // Recipe edits retain the descriptor. Its names, row classes and
            // Jacobian coordinates are fixed once the compact mapping matches.
            && self.layout.node_mapping == arena.scatter().node_mapping
    }

    pub(super) fn rows(&self) -> &[usize] {
        &self.rows
    }

    pub(super) fn internal_rows(&self) -> impl Iterator<Item = usize> + '_ {
        self.rows
            .iter()
            .zip(&self.layout.internal)
            .filter_map(|(&row, &internal)| internal.then_some(row))
    }

    // The Berkeley adapter advertises the union of resistive and reactive
    // coordinates. Its quasi-static charge publication only writes intrinsic
    // D/S/G/B, the two junctions and a distinct mid-gate when present.
    pub(super) fn bsim4_charge_nodes(&self) -> Option<[Node; 7]> {
        let map = &self.layout.node_mapping;
        if map.len() != 11 || self.layout.entries.len() != 62 {
            return None;
        }
        let mid = if map[7] == map[1] { 6 } else { 7 };
        Some([4, 5, 6, 8, 9, 10, mid].map(|i| {
            let slot = map[i];
            if slot == abi::GROUND {
                GROUND
            } else {
                Node(self.rows[slot as usize])
            }
        }))
    }

    pub(super) fn absolute_storage_rows(&self) -> impl Iterator<Item = usize> + '_ {
        self.layout
            .absolute_storage
            .iter()
            .map(|&slot| self.rows[slot as usize])
    }

    fn implicit_storage(&self) -> impl Iterator<Item = usize> + '_ {
        self.layout.absolute_storage.iter().filter_map(|&slot| {
            let k = slot as usize;
            (self.layout.internal[k] && self.layout.names[k].starts_with("implicit_equation_"))
                .then_some(k)
        })
    }

    pub(super) fn has_implicit_storage(&self) -> bool {
        self.implicit_storage().next().is_some()
    }

    pub(super) fn implicit_rows(&self) -> impl Iterator<Item = usize> + '_ {
        self.implicit_storage().map(|slot| self.rows[slot])
    }

    pub(super) fn entries(&self) -> impl ExactSizeIterator<Item = (Node, Node, bool)> + '_ {
        let node = |slot| {
            if slot == abi::GROUND {
                GROUND
            } else {
                Node(self.rows[slot as usize])
            }
        };
        self.layout
            .entries
            .iter()
            .map(move |&(i, j, q)| (node(i), node(j), q))
    }

    pub(super) fn hash_layout(&self, h: &mut crate::fingerprint::Digest) {
        h.word(self.rows.len() as u64);
        for &row in self.rows.iter() {
            h.word(row as u64);
        }
        h.word(self.layout.flow_slots.len() as u64);
        for &slot in &self.layout.flow_slots {
            h.word(self.rows[slot as usize] as u64);
        }
        for name in &self.layout.names {
            h.bytes(name.as_bytes());
        }
        h.word(self.entries().len() as u64);
        for (a, b, q) in self.entries() {
            h.nodes(&[a, b]);
            h.word(q as u64);
        }
    }
    pub(super) fn local_names(&self) -> &[String] {
        &self.layout.names
    }
    pub(super) fn node_name(&self, index: usize) -> Option<&str> {
        self.rows
            .iter()
            .position(|&i| i == index)
            .map(|k| self.layout.names[k].as_str())
    }
    /// Bound both absolute potential updates and device-local voltage differences.
    pub(super) fn voltage_excursion(&self, step: impl Fn(usize) -> f64, thermal: &[bool]) -> f64 {
        let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
        for &i in self.rows.iter() {
            if !thermal[i] && !self.has_flow_row(i) {
                let delta = step(i);
                lo = lo.min(delta);
                hi = hi.max(delta);
            }
        }
        hi - lo
    }
    pub(super) fn has_flow_row(&self, idx: usize) -> bool {
        self.layout
            .flow_slots
            .iter()
            .any(|&slot| self.rows[slot as usize] == idx)
    }
    pub(super) fn is_thermal_row(&self, idx: usize) -> bool {
        self.layout
            .thermal_slots
            .iter()
            .any(|&slot| self.rows[slot as usize] == idx)
    }
    pub(super) fn pattern(
        &self,
        pat: &mut Matrix,
        caps: &mut Vec<(Node, Node)>,
        heat_capacity: &[f64],
    ) {
        for row in self.absolute_storage_rows() {
            caps.push((Node(row), GROUND));
        }
        // Electrical junctions can contribute dQ/dT in the same column.
        // Preserve the heat balance even when that column is shared.
        for &slot in &self.layout.thermal_slots {
            let row = self.rows[slot as usize];
            if heat_capacity[row] > 0. {
                caps.push((Node(row), GROUND));
            }
        }
        for (i, j, react) in self.entries() {
            if react {
                stamp(pat, i, j, 1.);
                // A flux linkage or implicit ddt has its own continuity
                // equation. Its derivatives couple unknowns in the Jacobian,
                // but do not transfer plate charge between those rows.
                let independent = self.layout.non_electrical_slots.iter().any(|&s| {
                    self.rows[s as usize] == i.0
                        && (self.layout.internal[s as usize] || self.layout.flow_slots.contains(&s))
                });
                // dQ/dT belongs in the Jacobian, but connecting it to the
                // heat store would ground floating electrical junctions.
                if independent {
                    caps.push((i, GROUND));
                } else if !self.is_thermal_row(j.0) || heat_capacity[j.0] == 0. {
                    caps.push((i, j));
                }
            }
        }
    }

    pub(super) fn conserved_charge_edges(&self, edges: &mut Vec<(Node, Node)>) {
        if !self.charge_conserved {
            edges.extend(self.rows.iter().map(|&r| (Node(r), GROUND)));
            return;
        }
        for row in self.absolute_storage_rows() {
            edges.push((Node(row), GROUND));
        }
        let mut non_elec = vec![false; self.rows.len()];
        for &slot in &self.layout.non_electrical_slots {
            non_elec[slot as usize] = true;
            edges.push((Node(self.rows[slot as usize]), GROUND));
        }
        let node = |slot| {
            if slot == abi::GROUND {
                GROUND
            } else {
                Node(self.rows[slot as usize])
            }
        };
        for &(i, j, react) in &self.layout.entries {
            if !react {
                continue;
            }
            // Thermal/flow columns (e.g. dQ_i/dT on VBIC dt) parameterize
            // electrical charges without transferring electrical charge out
            // of a floating island.
            let i_non_elec = i != abi::GROUND && non_elec[i as usize];
            let j_non_elec = j != abi::GROUND && non_elec[j as usize];
            if i_non_elec || j_non_elec {
                continue;
            }
            edges.push((node(i), node(j)));
        }
    }
}

// Stay within linear::dispatch_jobs' inline storage, even above 2048
// devices. Balance large dispatches so the final one isn't a tiny tail.
fn eval_jobs<I: ExactSizeIterator>(
    mut jobs: I,
    workers: usize,
    op: impl Fn(I::Item) -> Result<()> + Sync,
) -> Result<()>
where
    I::Item: Send,
{
    const INLINE: usize = 128;
    let waves = jobs.len().div_ceil(INLINE).max(1);
    for remaining in (1..=waves).rev() {
        let count = jobs.len().div_ceil(remaining);
        sticky_jobs(jobs.by_ref().take(count), workers, &op)?;
    }
    Ok(())
}

// Only tile ownership changes with worker speed. The pool publishes the
// borrows and joins all workers, so the counter only needs unique indices.
fn parallel_tile_ids(
    count: usize,
    workers: usize,
    run: impl Fn(usize) -> Result<()> + Sync,
) -> Result<()> {
    use std::sync::atomic::{AtomicUsize, Ordering};

    let lanes = workers.min(count);
    if lanes <= 1 {
        return (0..count).try_for_each(run);
    }
    let next = AtomicUsize::new(0);
    let failure = Mutex::new(None);
    // Unit elements let the persistent pool start one loop per lane without
    // allocating any storage, even when the worker budget changes.
    crate::linear::parallel(&mut vec![(); lanes], lanes, 1, |_, ()| loop {
        let index = next.fetch_add(1, Ordering::Relaxed);
        if index >= count {
            return Ok(());
        }
        if let Err(err) = run(index) {
            // All lower IDs are already claimed. Report the earliest failing
            // device in netlist order, even if a later callback failed first.
            let mut first = failure.lock().unwrap();
            if first.as_ref().is_none_or(|(id, _)| index < *id) {
                *first = Some((index, err));
            }
            return Ok(());
        }
    })?;
    failure
        .into_inner()
        .unwrap()
        .map_or(Ok(()), |(_, err)| Err(err))
}

// Keep the original noise grain. These callbacks also snapshot native
// history and are substantially heavier than ordinary mapped stamps.
const NOISE_DEVICES: usize = 8;

#[derive(Default)]
struct NoiseTile<'a> {
    devices: &'a mut [OsdiArena],
    samples: Vec<zams_osdi::WhiteNoiseSample>,
    local: Vec<f64>,
}

impl NoiseTile<'_> {
    fn evaluate(&mut self, x: &[f64], t: f64, band: Option<(f64, f64)>) -> Result<()> {
        self.samples.clear();
        for arena in &mut *self.devices {
            self.local.clear();
            self.local.extend(
                arena
                    .scatter()
                    .local_to_external
                    .iter()
                    .map(|&n| x[n as usize]),
            );
            self.samples.push(
                match band {
                    Some((lo, hi)) => arena.clocked_noise(&self.local, t, lo, hi),
                    None => arena.white_noise(&self.local, t),
                }
                .map_err(native_error)?,
            );
        }
        Ok(())
    }
}

const JOB: usize = 256;
type ArenaImage = (usize, zams_osdi::OsdiStateSnapshot);
const PARALLEL_HISTORY_BYTES: usize = 1 << 20;

// Images are in instance order, but stateless arenas can leave gaps.
// Split on the last device of each job so even a sparse history has
// disjoint ownership without requiring OsdiArena to be Sync.
fn arena_jobs<'a, 'pool: 'a, T: 'a>(
    mut devices: &'pool mut [OsdiArena],
    chunks: impl Iterator<Item = T> + 'a,
    last_index: impl Fn(&T) -> usize + 'a,
) -> impl Iterator<Item = (usize, &'pool mut [OsdiArena], T)> + 'a {
    let mut start = 0;
    chunks.map(move |chunk| {
        let last = last_index(&chunk);
        let len = last
            .saturating_add(1)
            .saturating_sub(start)
            .min(devices.len());
        let (batch, rest) = std::mem::take(&mut devices).split_at_mut(len);
        devices = rest;
        let offset = start;
        start += len;
        (offset, batch, chunk)
    })
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Bsim4Pass {
    Unmeasured,
    // Reduced callbacks publish per-lane events directly. Discard their
    // overlapping native totals on the next transition.
    LaneBits,
    Residual,
    Jacobian,
}

#[derive(Debug, Default, PartialEq, Eq)]
struct Bsim4Hits {
    residual: u64,
    jacobian: u64,
    cutoff: u64,
    table: u64,
}

impl Bsim4Hits {
    fn record(&mut self, pass: Bsim4Pass, [bypass, cutoff, table]: [u64; 3]) {
        match pass {
            Bsim4Pass::Unmeasured | Bsim4Pass::LaneBits => return,
            Bsim4Pass::Residual => self.residual += bypass,
            Bsim4Pass::Jacobian => self.jacobian += bypass,
        }
        self.cutoff += cutoff;
        self.table += table;
    }
}

// A failed evaluation may leave later jobs unclaimed. Keep each
// callback batch's own tag until that batch actually changes passes.
struct Bsim4Batch {
    pass: Bsim4Pass,
    hits: Bsim4Hits,
}

impl Bsim4Batch {
    fn record_lanes(&mut self, pass: Bsim4Pass, bits: &[u32], devices: &mut [OsdiArena]) {
        // Berkeley V1 reporting bits. These precede the host's unchanged-J
        // qualification, which masks residuals and the first call in a bank.
        const TAYLOR: u32 = 1 << 16;
        const CUTOFF: u32 = 1 << 17;
        const TABLE: u32 = 1 << 18;
        let mut counts = [0; 3];
        for &lane in bits {
            counts[0] += u64::from(lane & TAYLOR != 0);
            counts[1] += u64::from(lane & CUTOFF != 0);
            counts[2] += u64::from(lane & TABLE != 0);
        }
        if counts[2] != 0 {
            // Tied fingers copy their leader's TABLE bit. Only the adapter
            // knows how many table evaluations actually ran.
            counts[2] = devices.iter_mut().map(|a| a.take_bsim4_hits()[2]).sum();
        }
        self.hits.record(pass, counts);
    }

    fn begin(&mut self, next: Bsim4Pass, devices: &mut [OsdiArena]) {
        if self.pass != next {
            for arena in devices {
                self.hits.record(self.pass, arena.take_bsim4_hits());
            }
            self.pass = next;
        }
    }
}

#[derive(Default)]
pub(super) struct ArenaDevices {
    direct: Vec<OsdiArena>,
    voltages: Vec<f64>,
}

impl ArenaDevices {
    fn new(direct: Vec<OsdiArena>) -> Self {
        Self {
            direct,
            voltages: Vec::new(),
        }
    }
}

impl std::ops::Deref for ArenaDevices {
    type Target = Vec<OsdiArena>;
    fn deref(&self) -> &Self::Target {
        &self.direct
    }
}

impl std::ops::DerefMut for ArenaDevices {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.direct
    }
}

impl<'a> IntoIterator for &'a mut ArenaDevices {
    type Item = &'a mut OsdiArena;
    type IntoIter = std::slice::IterMut<'a, OsdiArena>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter_mut()
    }
}

impl<'a> IntoIterator for &'a ArenaDevices {
    type Item = &'a OsdiArena;
    type IntoIter = std::slice::Iter<'a, OsdiArena>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

// Discarding a trial can happen with the pool already locked. Share the
// invalidation counter with Native so it never needs to reacquire that lock.
#[derive(Default)]
struct JacobianGeneration(std::sync::atomic::AtomicU64);

impl JacobianGeneration {
    fn bump(&self) {
        use std::sync::atomic::Ordering::Relaxed;
        self.0
            .try_update(Relaxed, Relaxed, |n| n.checked_add(1))
            .expect("OSDI Jacobian generation exhausted");
    }

    fn get(&self) -> u64 {
        self.0.load(std::sync::atomic::Ordering::Relaxed)
    }
}

pub(super) struct Arenas {
    shadow: Option<Box<shadow::Shadow>>,
    in_step: bool,
    fixed_integral_devices: Vec<usize>,
    // Both reduced and full stamps use the same preset for this pool.
    bsim4_preset: u32,
    vx: bool,
    // Suppress MX for the first step after an exact DC point.
    exact_step: bool,
    // Native counters follow the pool even when a retry restores history.
    bsim4_hits: Bsim4Hits,
    transient_profile: bool,
    bsim4_lanes: Option<Vec<Bsim4Batch>>,
    // A native reference belongs to the scratch bank that saw its Jacobian.
    reduced_reference: std::sync::Weak<()>,
    // A trial owns this view. Finish, rejection or a wake revokes it
    // without taking the pool lock a second time.
    reduced_trial: std::sync::Weak<LockedTrial>,
    pub(super) workers: usize,
    noise: Vec<Mutex<NoiseTile<'static>>>,
    pub(super) devices: ArenaDevices,
    // Every Newton invocation takes one iteration history, including
    // retries at identical time and bias with no state to restore.
    stage: std::cell::Cell<u64>,
    generation: u64,
    // Restores fence live Jacobian reuse, but a residual can still solve
    // with the frozen factors until the passive inputs or bias change.
    jacobian_generation: Arc<JacobianGeneration>,
    passive_generation: u64,
    passive_bias: Option<(Analysis, u64)>,
    #[cfg(test)]
    disable_private_cache: bool,
    #[cfg(test)]
    private_matrix_hits: usize,
    history_dependent: Vec<usize>,
    snapshot_devices: Vec<usize>,
    iteration_images: std::cell::RefCell<Vec<ArenaImage>>,
    // A watchdog retains the entry and post-Newton snapshots concurrently.
    snapshot_images: std::cell::RefCell<[Vec<ArenaImage>; 2]>,
    // Exact payload for a complete state-only bank, known at setup.
    small_state_bank: bool,
    replayable_limiters: bool,
    // A single successful Newton pass can witness the immediately following
    // SAMPLE. All pool mutations revoke it, including restores and retries.
    strict: Vec<Option<StrictDevice>>,
    tangent_at: Option<TangentStamp>,
    taylor_sample_stage: Option<u64>,
    newton_at: Option<(u64, u64, u64)>,
    // A probe can advance the limiters without changing generation. Its
    // workspace must be able to revoke the witness under the same pool lock.
    strict_revoked: Option<Arc<AtomicBool>>,
    // Alternate the accepted and trial images. A saved simulator snapshot
    // can pin either buffer, in which case its next writer allocates afresh.
    images: [Option<NativeImage>; 2],
}
impl Arenas {
    // Both AX and MX use the same negotiated pointer-free reference layout.
    // Keep disk discovery, encoding and validation in identical lane order.
    fn adapter_lanes(&self) -> impl Iterator<Item = (usize, &OsdiArena)> {
        self.devices
            .iter()
            .enumerate()
            .filter(|(_, arena)| arena.has_mx_bypass_layout())
    }

    fn exact(&self, exact: bool) -> bool {
        exact || (self.exact_step && self.bsim4_preset == abi::EVAL_BYPASS_MX)
    }

    pub(super) fn configured(devices: Vec<OsdiArena>, mode: zams_api::AdapterMode) -> Self {
        let mut arenas = Self::new(devices);
        arenas.vx = mode == zams_api::AdapterMode::Vx;
        // A batch callback alone does not guarantee a native MX anchor.
        // Leave the indexed OpenVAF path and its finger replay intact.
        if !arenas.vx || arenas.devices.iter().any(OsdiArena::has_mx_hot) {
            arenas.bsim4_preset = bsim4_preset(mode);
        }
        arenas
    }

    pub(super) fn new(devices: Vec<OsdiArena>) -> Self {
        Self {
            shadow: None,
            in_step: false,
            fixed_integral_devices: devices
                .iter()
                .enumerate()
                .filter_map(|(i, a)| (a.num_fixed_integrals() != 0).then_some(i))
                .collect(),
            bsim4_preset: 0,
            vx: false,
            exact_step: false,
            bsim4_hits: Bsim4Hits::default(),
            transient_profile: false,
            bsim4_lanes: None,
            reduced_reference: Default::default(),
            reduced_trial: Default::default(),
            strict: Vec::new(),
            tangent_at: None,
            taylor_sample_stage: None,
            newton_at: None,
            strict_revoked: None,
            noise: Vec::new(),
            workers: 1,
            replayable_limiters: devices.iter().all(|a| a.purity_report().limiter_replays),
            iteration_images: Default::default(),
            snapshot_images: Default::default(),
            small_state_bank: devices.iter().all(OsdiArena::stateless_instance)
                && devices.iter().map(OsdiArena::num_states).sum::<usize>()
                    < PARALLEL_HISTORY_BYTES / std::mem::size_of::<f64>(),
            snapshot_devices: devices
                .iter()
                .enumerate()
                .filter_map(|(i, a)| needs_snapshot(a).then_some(i))
                .collect(),
            history_dependent: devices
                .iter()
                .enumerate()
                .filter_map(|(i, a)| (!a.purity_report().repeatable).then_some(i))
                .collect(),
            devices: ArenaDevices::new(devices),
            stage: Default::default(),
            generation: 0,
            jacobian_generation: Arc::default(),
            passive_generation: 0,
            passive_bias: None,
            #[cfg(test)]
            disable_private_cache: false,
            #[cfg(test)]
            private_matrix_hits: 0,
            images: [None, None],
        }
    }
    // No counter work or storage until profiling starts. The first
    // measured batch discards any earlier unmeasured adapter hits.
    fn bsim4_pass(&mut self, jacobian: bool, measured: bool) -> Bsim4Pass {
        if !measured {
            return Bsim4Pass::Unmeasured;
        }
        self.bsim4_lanes.get_or_insert_with(|| {
            (0..self.devices.len().div_ceil(REDUCED_CHUNK))
                .map(|_| Bsim4Batch {
                    pass: Bsim4Pass::Unmeasured,
                    hits: Bsim4Hits::default(),
                })
                .collect()
        });
        if jacobian {
            Bsim4Pass::Jacobian
        } else {
            Bsim4Pass::Residual
        }
    }

    // The small scalar path has no evaluation tiles. Also use this at
    // interval end, after every borrowed native output has been consumed.
    fn begin_bsim4_pass(&mut self, jacobian: bool, measured: bool) {
        let next = self.bsim4_pass(jacobian, measured);
        if let Some(batches) = &mut self.bsim4_lanes {
            for (batch, devices) in batches
                .iter_mut()
                .zip(self.devices.chunks_mut(REDUCED_CHUNK))
            {
                batch.begin(next, devices);
                let hits = std::mem::take(&mut batch.hits);
                self.bsim4_hits.jacobian += hits.jacobian;
                self.bsim4_hits.residual += hits.residual;
                self.bsim4_hits.cutoff += hits.cutoff;
                self.bsim4_hits.table += hits.table;
            }
        }
    }

    fn take_bsim4_profile(&mut self) -> Bsim4Hits {
        self.begin_bsim4_pass(false, false);
        std::mem::take(&mut self.bsim4_hits)
    }

    fn sample_white_noise(
        &mut self,
        workers: usize,
        x: &[f64],
        t: f64,
        band: Option<(f64, f64)>,
    ) -> Result<()> {
        let mut chunks = self.devices.chunks_mut(NOISE_DEVICES);
        self.noise.resize_with(chunks.len(), Mutex::default);
        let mut tiles: Vec<_> = std::mem::take(&mut self.noise)
            .into_iter()
            .map(|slot| {
                Mutex::new(NoiseTile {
                    devices: chunks.next().unwrap(),
                    ..slot.into_inner().unwrap()
                })
            })
            .collect();
        let result = if workers <= 1 || tiles.len() <= 1 {
            tiles
                .iter_mut()
                .try_for_each(|tile| tile.get_mut().unwrap().evaluate(x, t, band))
        } else {
            parallel_tile_ids(tiles.len(), workers, |i| {
                tiles[i].lock().unwrap().evaluate(x, t, band)
            })
        };
        self.noise = tiles
            .into_iter()
            .map(|tile| {
                let NoiseTile { samples, local, .. } = tile
                    .into_inner()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                Mutex::new(NoiseTile {
                    samples,
                    local,
                    devices: &mut [],
                })
            })
            .collect();
        result
    }

    fn capture_images(&self, ids: &[usize], images: &mut Vec<ArenaImage>) {
        if images.len() != ids.len() {
            images.clear();
            images.extend(ids.iter().map(|&i| (i, self.devices[i].snapshot_states())));
        } else {
            for (i, image) in images {
                self.devices[*i].snapshot_states_into(image);
            }
        }
    }

    // Outputs from a non-repeatable callback depend on its private bytes.
    // Compare Newton candidates starting from the same device history.
    pub(super) fn iteration_history(&self) -> Vec<ArenaImage> {
        let _timer = crate::profiling::Other::SnapshotRestore.enter();
        self.stage.set(self.stage.get().wrapping_add(1));
        if self.snapshot_devices.is_empty() {
            // A stateless rejection has no arena image to restore. Fence
            // every new Newton stage, including a retry at the same time.
            self.jacobian_generation.bump();
        }
        if self.history_dependent.is_empty() {
            return Vec::new();
        }
        // The driver owns the index vector. Cloning the handles leaves the
        // variable-sized instance, solve and state buffers here for refresh.
        let mut images = self.iteration_images.borrow_mut();
        self.capture_images(&self.history_dependent, &mut images);
        images.clone()
    }

    fn revoke_snapshot_witness(&self) {
        if self.tangent_at.is_some() {
            if let Some(revoked) = &self.strict_revoked {
                revoked.store(true, std::sync::atomic::Ordering::Relaxed);
            }
        }
    }

    pub(super) fn snapshots(&self) -> Vec<ArenaImage> {
        let _timer = crate::profiling::Other::SnapshotRestore.enter();
        self.revoke_snapshot_witness();
        if self.snapshot_devices.is_empty() {
            return Vec::new();
        }
        let mut images = self.snapshot_images.borrow_mut();
        images.swap(0, 1);
        self.capture_images(&self.snapshot_devices, &mut images[0]);
        images[0].clone()
    }

    fn history_workers(&self, images: &[ArenaImage]) -> usize {
        let lanes = workers_for(self.workers, images.len(), JOB);
        if lanes <= 1 || self.small_state_bank {
            return 1;
        }
        let mut bytes = 0;
        for (_, image) in images {
            bytes += image.inst_bytes().len()
                + std::mem::size_of_val(image.state_values())
                + std::mem::size_of_val(image.prev_solve());
            if bytes >= PARALLEL_HISTORY_BYTES {
                return lanes;
            }
        }
        1
    }

    fn refresh(&mut self, images: &mut [ArenaImage]) -> Result<()> {
        // Even a small limiter image touches a separate arena per device.
        // On large BSIM4 banks reuse the evaluation workers for these
        // ordered, disjoint refreshes. Initial capture keeps its witness.
        let (lanes, grain) = if self.small_state_bank && (self.bsim4_preset != 0 || self.vx) {
            (
                workers_for(self.workers, images.len(), JOB),
                4 * REDUCED_CHUNK,
            )
        } else {
            (self.history_workers(images), JOB)
        };
        if lanes == 1 {
            for (i, image) in images {
                self.devices[*i].snapshot_states_into(image);
            }
            return Ok(());
        }
        let jobs = arena_jobs(&mut self.devices, images.chunks_mut(grain), |slots| {
            slots.last().unwrap().0
        });
        sticky_jobs(jobs, lanes, |(offset, devices, slots)| {
            for (i, image) in slots {
                devices[*i - offset].snapshot_states_into(image);
            }
            Ok(())
        })
    }

    fn save_history(&mut self, images: &mut Vec<ArenaImage>, workers: usize) -> Result<()> {
        let _timer = crate::profiling::Other::SnapshotRestore.enter();
        self.workers = workers;
        if images.len() == self.snapshot_devices.len() {
            return self.refresh(images);
        }
        let lanes = workers_for(workers, self.snapshot_devices.len(), JOB);
        if lanes == 1 || self.small_state_bank {
            // Keep the original serial snapshot's witness policy.
            if lanes == 1 {
                self.revoke_snapshot_witness();
            }
            self.capture_images(&self.snapshot_devices, images);
            return Ok(());
        }
        // Allocate each first image on its writer. Subsequent saves reuse
        // the flat storage and the arena-owned state buffers via refresh.
        let mut batches = vec![Vec::new(); self.snapshot_devices.len().div_ceil(JOB)];
        let chunks = self.snapshot_devices.chunks(JOB).zip(&mut batches);
        let jobs = arena_jobs(&mut self.devices, chunks, |(ids, _)| *ids.last().unwrap());
        parallel_jobs(jobs, lanes, |(offset, part, (ids, batch))| {
            batch.extend(ids.iter().map(|&i| (i, part[i - offset].snapshot_states())));
            Ok(())
        })?;
        images.clear();
        images.reserve(self.snapshot_devices.len());
        images.extend(batches.into_iter().flatten());
        Ok(())
    }

    pub(super) fn strict_lane(&self, i: usize) -> bool {
        self.strict.get(i).is_some_and(Option::is_some)
    }

    pub(super) fn native_snapshot(&mut self) -> NativeImage {
        let _timer = crate::profiling::Other::SnapshotRestore.enter();
        // try_frozen_endpoint saves rollback state between the probe and its
        // absolute SAMPLE. Taking that image does not advance any limiter.
        // Detach the witness while copying (the serial path revokes it)
        // and restrict it to that one SAMPLE. Restoring still invalidates it.
        let endpoint = self.tangent_at.take().and_then(|mut stamp| {
            if matches!(
                stamp.source,
                TangentSource::Probe | TangentSource::PartialProbe
            ) && stamp.key[0] == self.stage.get()
                && self.newton_at.is_some()
            {
                stamp.source = TangentSource::FrozenEndpoint;
                Some(stamp)
            } else {
                self.newton_at = None;
                None
            }
        });
        self.images.swap(0, 1);
        let mut image = self.images[0].take();
        if let Some(slots) = image.as_mut().and_then(Arc::get_mut) {
            self.refresh(slots)
                .expect("infallible arena snapshot refresh");
        } else {
            let mut slots = Vec::new();
            self.save_history(&mut slots, self.workers)
                .expect("infallible arena snapshot");
            image = Some(slots.into());
        }
        self.images[0] = image.clone();
        self.tangent_at = endpoint;
        image.unwrap()
    }
    pub(super) fn restore(&mut self, images: &[ArenaImage]) -> Result<()> {
        let _timer = crate::profiling::Other::SnapshotRestore.enter();
        self.jacobian_generation.bump();
        if images.is_empty() {
            return Ok(());
        }
        self.invalidate_history()?;
        let restore = |offset: usize, devices: &mut [OsdiArena], slots: &[ArenaImage]| {
            for (i, image) in slots {
                devices
                    .get_mut(i.wrapping_sub(offset))
                    .ok_or_else(|| error("OSDI snapshot instance mismatch"))?
                    .restore(image)
                    .map_err(native_error)?;
            }
            Ok(())
        };
        let lanes = self.history_workers(images);
        if lanes == 1 {
            return restore(0, &mut self.devices, images);
        }
        let jobs = arena_jobs(&mut self.devices, images.chunks(JOB), |slots| {
            slots.last().unwrap().0
        });
        parallel_jobs(jobs, lanes, |(offset, devices, slots)| {
            restore(offset, devices, slots)
        })
    }
    fn record_newton(&mut self, t: f64, gmin: f64) {
        self.newton_at = Some((self.stage.get(), t.to_bits(), gmin.to_bits()));
        self.strict_revoked
            .as_ref()
            .unwrap()
            .store(false, std::sync::atomic::Ordering::Relaxed);
    }

    fn observe_bias(&mut self, analysis: Analysis, gmin: f64) {
        let bias = (analysis, gmin.to_bits());
        if self.passive_bias != Some(bias) {
            self.passive_generation = self
                .passive_generation
                .checked_add(1)
                .expect("OSDI passive generation exhausted");
            self.passive_bias = Some(bias);
        }
    }

    fn invalidate(&mut self) -> Result<()> {
        self.reduced_reference = Default::default();
        self.invalidate_history()
    }

    pub(super) fn reset_active_bypass(&mut self) {
        if self.bsim4_preset != 0 {
            self.reset_bypass();
        }
    }

    // Discarded branches can leave a different tangent in every device,
    // including devices with no limiter state in the saved image.
    pub(super) fn reset_bypass(&mut self) {
        self.forget_bypass_stamp();
        for arena in &mut self.devices {
            arena.reset_bypass();
        }
    }

    fn forget_bypass_stamp(&mut self) {
        self.jacobian_generation.bump();
        self.reduced_reference = Default::default();
        self.newton_at = None;
        self.tangent_at = None;
        self.taylor_sample_stage = None;
    }

    // Ordinary limiter restores within a trajectory keep Berkeley references.
    fn invalidate_history(&mut self) -> Result<()> {
        self.newton_at = None;
        self.tangent_at = None;
        self.generation = self
            .generation
            .checked_add(1)
            .ok_or_else(|| error("OSDI state generation exhausted"))?;
        Ok(())
    }
}
pub(super) type ArenaPool = Arc<std::sync::Mutex<Arenas>>;

pub(crate) struct AdapterBypassState {
    pub(crate) bank: BypassSnapshot,
    pub(crate) endpoint: bool,
}

impl Circuit {
    // Circuit::tral_stats dereferences WorkspaceNative, which revokes the
    // accepted endpoint even though reading these counters needs no arena.
    pub(crate) fn disk_tral_stats(&self) -> TralStats {
        self.workspace
            .lock()
            .unwrap()
            .native
            .as_ref()
            .map_or_else(Default::default, |n| n.inner.tral_stats)
    }

    /// Configure an independent native pool before starting a simulation.
    /// Worker forks inherit the policy without consulting process arguments.
    pub fn set_adapter_mode(&mut self, mode: zams_api::AdapterMode) -> Result<()> {
        if self.adapter_mode != mode {
            let mut worker = self.clone();
            worker.adapter_mode = mode;
            if !self.core.recipes.is_empty() {
                worker = worker.worker_without_probes(&[])?;
            }
            *self = worker;
        }
        Ok(())
    }

    /// Select callback dispatch for this native pool. Configure each independent
    /// worker clone before use. Dispatch, like worker count, is execution-only.
    pub fn set_osdi_batch_policy(&self, policy: zams_osdi::BatchPolicy) {
        let w = self.workspace.lock().unwrap();
        if let Some(native) = &w.native {
            for arena in &mut native.inner.pool.lock().unwrap().devices {
                arena.set_batch_policy(policy);
            }
        }
    }

    fn with_adapter_bypass<T>(&self, f: impl FnOnce(&Native, &Arenas) -> T) -> Option<T> {
        let w = self.workspace.lock().unwrap();
        // Dereferencing WorkspaceNative would revoke endpoint residency.
        let native = &w.native.as_ref()?.inner;
        let arenas = native.pool.lock().unwrap();
        if arenas.bsim4_preset == 0 || arenas.adapter_lanes().next().is_none() {
            return None;
        }
        Some(f(native, &arenas))
    }

    // A taped run must see fresh device stamps. Build a private arena so
    // changing adapter policy cannot alter a sibling simulation.
    pub(crate) fn disable_adjoint_bypass(&mut self) -> Result<()> {
        if self.core.recipes.is_empty()
            || (!self
                .core
                .recipes
                .iter()
                .any(|(r, _)| r.bypass || r.experimental_anchor)
                && !self.has_adapter_bypass()
                && self.adapter_mode != zams_api::AdapterMode::Vx
                && !self.core.large_limiter_bank())
        {
            return Ok(());
        }
        let mut exact = self.clone();
        let core = Arc::make_mut(&mut exact.core);
        core.affine_probe_limits = Some((0., 0.));
        for (recipe, _) in Arc::make_mut(&mut core.recipes) {
            recipe.bypass = false;
            recipe.experimental_anchor = false;
        }
        exact.adapter_mode = zams_api::AdapterMode::Off;
        exact = exact.worker_without_probes(&[])?;
        *self = exact;
        Ok(())
    }

    pub(crate) fn has_adapter_bypass(&self) -> bool {
        self.with_adapter_bypass(|_, _| ()).is_some()
    }

    pub(crate) fn solver_policy(&self) -> Result<zams_api::SolverPolicy> {
        use zams_api::AdapterMode;
        let adapter = match self.with_adapter_bypass(|_, arenas| arenas.bsim4_preset) {
            // Sharing a native MX policy does not share the VX trajectory.
            _ if self.adapter_mode == AdapterMode::Vx => AdapterMode::Vx,
            None => AdapterMode::Off,
            Some(abi::EVAL_BYPASS_AX) => AdapterMode::Ax,
            Some(abi::EVAL_BYPASS_MX) => AdapterMode::Mx,
            Some(_) => return Err(error("unsupported native adapter mode")),
        };
        Ok(zams_api::SolverPolicy {
            env: *self.core.env,
            osdi_batch: None,
            adapter,
        })
    }

    pub(crate) fn encode_adapter_bypass(&self, accepted: Option<&NativeImage>) -> Option<Vec<u8>> {
        self.with_adapter_bypass(|native, arenas| {
            let mut out = crate::disk_io::Encoder(Vec::new());
            let endpoint = native.endpoint_generation == Some(arenas.generation)
                && arenas.images[0]
                    .as_ref()
                    .zip(accepted)
                    .is_some_and(|(a, b)| Arc::ptr_eq(a, b));
            out.flag(endpoint);
            out.word(arenas.devices.len() as u64);
            for (i, arena) in arenas.adapter_lanes() {
                out.word(i as u64);
                let at = out.0.len();
                out.word(0);
                arena.encode_mx_bypass(&mut out.0);
                let len = (out.0.len() - at - 8) as u64;
                out.0[at..at + 8].copy_from_slice(&len.to_le_bytes());
            }
            out.0
        })
    }

    pub(crate) fn decode_adapter_bypass(
        &self,
        section: Option<&[u8]>,
    ) -> Result<Option<AdapterBypassState>> {
        use crate::disk_io::{invalid, Decoder};
        let decoded = self.with_adapter_bypass(|_, arenas| {
            let mut r = Decoder(section.ok_or_else(invalid)?);
            let endpoint = r.flag()?;
            if r.size()? != arenas.devices.len() {
                return Err(invalid());
            }
            let mut devices = Vec::new();
            // Walk the destination in canonical order. Missing, duplicate and
            // foreign lanes are invalid, even when the whole file checksums.
            for (i, arena) in arenas.adapter_lanes() {
                if r.size()? != i {
                    return Err(invalid());
                }
                devices.push((i, arena.decode_mx_bypass(r.blob()?).ok_or_else(invalid)?));
            }
            if !r.0.is_empty() {
                return Err(invalid());
            }
            Ok(AdapterBypassState {
                bank: BypassSnapshot {
                    devices,
                    endpoint: None,
                },
                endpoint,
            })
        });
        if decoded.is_none() && section.is_some() {
            return Err(invalid());
        }
        decoded.transpose()
    }
}

impl Native {
    // Only on a freshly allocated numerical workspace. Its generic
    // tangent cache is private even when the arena owns model history.
    // Adapter policy on the shared pool must never be changed here.
    pub(super) fn disable_sample_bypass(&mut self) -> bool {
        self.bypass = None;
        let arenas = self.pool.lock().unwrap();
        arenas.bsim4_preset == 0 && arenas.strict.is_empty() && self.vx.is_none()
    }

    pub(super) fn snapshot_bypass(&self) -> Option<Arc<BypassSnapshot>> {
        let arenas = self.pool.lock().unwrap();
        if arenas.bsim4_preset == 0 {
            return None;
        }
        let devices: Vec<_> = arenas
            .devices
            .iter()
            .enumerate()
            .filter_map(|(i, arena)| Some((i, arena.capture_bypass()?)))
            .collect();
        if devices.is_empty() {
            return None;
        }
        Some(Arc::new(BypassSnapshot {
            devices,
            endpoint: if self.endpoint_generation == Some(arenas.generation) {
                arenas.images[0].clone()
            } else {
                None
            },
        }))
    }

    pub(super) fn restore_bypass(&mut self, saved: Option<&BypassSnapshot>) {
        self.jr_unowned_dirty = true;
        let mut arenas = self.pool.lock().unwrap();
        if arenas.bsim4_preset == 0 {
            arenas.jacobian_generation.bump();
            return;
        }
        self.endpoint_generation = None;
        arenas.forget_bypass_stamp();
        let batch = &mut *arenas.devices;
        let saved = saved.filter(|s| {
            s.devices
                .iter()
                .all(|(i, bank)| batch.get(*i).is_some_and(|a| a.owns_bypass(bank)))
        });
        let mut devices = saved.into_iter().flat_map(|s| &s.devices).peekable();
        for (i, arena) in batch.iter_mut().enumerate() {
            arena.restore_bypass(
                devices
                    .next_if(|(index, _)| *index == i)
                    .map(|(_, bank)| bank),
            );
        }
        // The next accepted entry may skip reloading these same limiters.
        // Never advertise a speculative workspace's F/Q as a current sample.
        if let Some(image) = saved.and_then(|s| s.endpoint.as_ref()) {
            arenas.images[0] = Some(image.clone());
            self.endpoint_generation = Some(arenas.generation);
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Latency {
    Active,
    /// The first trial step after a full endpoint evaluation.
    StepLatent,
    /// At least one accepted step has already used this anchor.
    Latent,
}

const LATENT_DEVICES: usize = 64;

#[derive(Default)]
struct Selection {
    stats: TralStats,
    columns: Vec<usize>,
    displaced: Vec<usize>,
    invalidated: bool,
    bound: f64,
}

fn same_bias(a: &Anchor, b: &Anchor) -> bool {
    a.rows
        .iter()
        .zip(&b.rows)
        .all(|(a, b)| a[0].to_bits() == b[0].to_bits())
}

struct TralTrial {
    config: crate::TralConfig,
    image: Option<TralImage>,
    step: u64,
    end: f64,
    checked_time_bits: Option<u64>,
}

#[derive(Debug)]
struct InstanceSlots {
    rows: Arc<[usize]>,
    charge_rows: Vec<Node>,
    // descriptor slot, global matrix slot
    static_slots: Vec<(usize, usize)>,
    charge_slots: Vec<(usize, usize)>,
    columns: Vec<usize>,
}

impl InstanceSlots {
    fn touches(&self, support: &[bool]) -> bool {
        self.rows.iter().any(|&r| support.get(r) == Some(&true))
            || self
                .charge_rows
                .iter()
                .any(|r| support.get(r.0) == Some(&true))
    }
}

struct Instance {
    has_limiter: bool,
    limiter_bias: Option<Arc<[f64]>>,
    strict_hits: u64,
    probe_hits: u64,
    local: Vec<f64>,
    slots: Arc<InstanceSlots>,
    eligible: bool,
    check_time: bool,
    same_as_previous: bool,
    gauge: Option<Arc<Gauge>>,
    // StepLatent starts with an accepted anchor. Once outside its region
    // this device stays Active through the endpoint residual check.
    latency: Latency,
    radius: f64,
    used_anchor: bool,
    local_wake: bool,
    init_on_wake: bool,
    limit_changed: bool,
    // Keep native pairs for reduced endpoint reductions, including active
    // writers whose contributions may disappear in a batch subtotal.
    retain_sample: bool,
    // Affine stamp, or the native F,Q pair during an endpoint check.
    affine: Vec<[f64; 2]>,
    candidate: Option<Arc<Anchor>>,
}

impl Instance {
    fn wake(&mut self, stats: &mut TralStats) {
        if self.used_anchor || self.latency == Latency::Latent {
            self.init_on_wake = true;
            stats.wake_events += 1;
        }
        self.latency = Latency::Active;
        self.candidate = None;
    }

    fn new(
        l: &BoundLayout,
        slots: &Arc<InstanceSlots>,
        arenas: &[OsdiArena],
        i: usize,
        local: Vec<f64>,
        local_wake: bool,
    ) -> Self {
        let arena = &arenas[i];
        Self {
            has_limiter: arena.num_states() != 0,
            limiter_bias: None,
            strict_hits: 0,
            probe_hits: 0,
            gauge: Gauge::new(&arena.purity_report().gauge_slots, l.local_names()),
            check_time: arena.stamp_may_depend_on_time(),
            same_as_previous: i > 0 && arena.same_pure_setup(&arenas[i - 1]),
            // An arbitrarily small control change can replace an implicit
            // storage equation with its reset constraint or switch an
            // ideal voltage law. An affine stamp cannot predict either.
            eligible: !l.has_implicit_storage()
                && !arena.has_nonlinear_flow_input()
                && l.layout.voltage_switches.is_empty()
                && arena.purity_report().time_independent
                && ((arena.num_states() == 0 && arena.purity_report().purity == Purity::Pure)
                    || (arena.stateless_instance() && arena.purity_report().periodic_memoryless())),
            latency: Latency::Active,
            radius: 0.,
            used_anchor: false,
            local_wake,
            init_on_wake: false,
            limit_changed: false,
            retain_sample: false,
            affine: Vec::new(),
            candidate: None,
            slots: slots.clone(),
            local,
        }
    }
}

/// Counts include speculative solves and rejected transient trials.
#[derive(Debug, Clone)]
pub struct NewtonTiming {
    /// Complete native assembly passes (one evaluation per device on a cache miss).
    pub osdi_newton_evals: u64,
    pub osdi_residual_evals: u64,
    /// Residual checks that also solved for an estimated correction with frozen factors.
    pub chord_solves: u64,
    pub condense_reduce_time: Duration,
    pub condense_expand_time: Duration,
    pub condense_fallbacks: u64,
    /// Number of interior rows in the most recent successful reduction.
    pub condensed_rows: usize,
    pub osdi_eval_time: Duration,
    pub lu_factor_time: Duration,
    pub lu_refactor_time: Duration,
    pub lu_solve_time: Duration,
    /// Dense Newton solves retried with sparse LU after the error check.
    pub dense_fallbacks: u64,
    histogram: [u64; 101],
}
impl Default for NewtonTiming {
    fn default() -> Self {
        Self {
            osdi_eval_time: Duration::ZERO,
            osdi_newton_evals: 0,
            osdi_residual_evals: 0,
            chord_solves: 0,
            condense_reduce_time: Duration::ZERO,
            condense_expand_time: Duration::ZERO,
            condense_fallbacks: 0,
            condensed_rows: 0,
            lu_factor_time: Duration::ZERO,
            lu_refactor_time: Duration::ZERO,
            lu_solve_time: Duration::ZERO,
            dense_fallbacks: 0,
            histogram: [0; 101],
        }
    }
}
impl NewtonTiming {
    pub fn newton_iters_total(&self) -> u64 {
        self.histogram
            .iter()
            .enumerate()
            .map(|(n, count)| n as u64 * count)
            .sum()
    }
    pub fn newton_iters_avg(&self) -> f64 {
        self.newton_iters_total() as f64 / self.histogram.iter().sum::<u64>().max(1) as f64
    }
    pub fn newton_iters_p99(&self) -> usize {
        let rank = (99 * self.histogram.iter().sum::<u64>()).div_ceil(100);
        let mut count = 0;
        self.histogram
            .iter()
            .position(|n| {
                count += n;
                count >= rank
            })
            .unwrap_or(100)
    }
    pub(super) fn stage(&mut self, n: usize) {
        // Include extended jump recovery in the final (100+) bucket.
        let n = n.min(self.histogram.len() - 1);
        self.histogram[n] += 1;
    }
}

fn bypass_radius(reltol: f64, old: f64) -> f64 {
    (10e-6 + 0.1 * reltol * old.abs()).min(35e-6)
}

// Tangents belong to this workspace. Stage identity scopes speculative
// limiter history, while each device determines its tangent's lifetime.
struct BypassCache {
    slots: Vec<BypassSlot>,
    values: Vec<f64>,
    reltol: f64,
    standalone_radius: f64,
    last: Option<(u64, u64)>,
    hits: u64,
    // Hits followed by an exact residual, pending the stage decision.
    checking: u64,
    checked_unlimited: bool,
    same_stage_declines: u8,
}

struct BypassSlot {
    start: usize,
    end: usize,
    // Offsets of JR and JQ from `start`. The folded JR + k*JQ follows.
    jr: usize,
    jq: usize,
    eligible: bool,
    time_independent: bool,
    time_bits: u64,
    folded_k: Option<u64>,
    was_hit: bool,
    displaced_hit: bool,
    stateful_hit: bool,
    stateful: bool,
    anchor_limited: bool,
    state_moved: bool,
    slope_floor: f64,
    stationary_only: bool,
    valid: bool,
    gmin: u64,
    bound: Option<f64>,
    hits: u64,
}

// Standalone absolute stamps have no enclosing transient solve to check
// the voltage update. Keep their original same-stage Newton contract.
#[derive(Clone, Copy)]
enum BypassPolicy {
    Standalone { radius: f64 },
    Transient,
}

struct TangentSlice<'a> {
    slots: &'a mut [BypassSlot],
    values: &'a mut [f64],
    reltol: f64,
    policy: Option<BypassPolicy>,
}

impl BypassCache {
    fn new(core: &Core, arenas: &[OsdiArena]) -> Self {
        let mut end = 0;
        let [reltol, abstol, vntol] = core.tolerances;
        let floor = abstol / vntol;
        let slots = arenas
            .iter()
            .zip(core.layouts.iter())
            .map(|(a, layout)| {
                let start = end;
                // v, f, q, two affine outputs, zero limiter RHS, JR, JQ and JR+k*JQ.
                let jr = 6 * a.active_nodes();
                let jq = jr + a.scatter().jacobian.len();
                end += jq + 2 * a.scatter().jacobian.len();
                let report = a.purity_report();
                BypassSlot {
                    start,
                    end,
                    jr,
                    jq,
                    eligible: layout.layout.voltage_switches.is_empty()
                        && report.periodic_memoryless()
                        && report.limiter_replays
                        && report.charge_conserved
                        && !a.has_accept(),
                    time_independent: report.time_independent
                        && !a.stamp_may_depend_on_time()
                        && report.repeatable,
                    time_bits: 0,
                    folded_k: None,
                    was_hit: false,
                    displaced_hit: false,
                    stateful_hit: false,
                    stateful: needs_snapshot(a),
                    anchor_limited: false,
                    state_moved: false,
                    slope_floor: if layout
                        .rows
                        .iter()
                        .any(|&i| core.g.row(i).iter().all(|&(_, g)| g.abs() < floor))
                    {
                        floor
                    } else {
                        0.
                    },
                    stationary_only: false,
                    valid: false,
                    gmin: 0,
                    bound: None,
                    hits: 0,
                }
            })
            .collect();
        Self {
            slots,
            values: vec![0.; end],
            reltol,
            standalone_radius: (8e-6 * detmath::sqrt(abstol / 1e-12) * detmath::sqrt(vntol / 1e-6))
                .clamp(4e-6, 25e-6),
            last: None,
            hits: 0,
            checking: 0,
            checked_unlimited: false,
            same_stage_declines: 0,
        }
    }

    fn reset(&mut self) {
        if self.last.take().is_some() {
            for slot in &mut self.slots {
                slot.valid = false;
            }
        }
        self.hits = 0;
        self.checking = 0;
        self.checked_unlimited = false;
        self.same_stage_declines = 0;
    }

    fn prepare(&mut self, policy: Option<BypassPolicy>) -> TangentSlice<'_> {
        TangentSlice {
            slots: &mut self.slots,
            values: &mut self.values,
            reltol: self.reltol,
            policy,
        }
    }
}

impl<'a> TangentSlice<'a> {
    // Split the descriptor and numeric slabs together. Returned stamps may
    // borrow this prefix until their scatter color has finished.
    fn take(&mut self, n: usize) -> Self {
        let len = self.slots[n - 1].end - self.slots[0].start;
        let (slots, rest) = std::mem::take(&mut self.slots).split_at_mut(n);
        self.slots = rest;
        let (values, rest) = std::mem::take(&mut self.values).split_at_mut(len);
        self.values = rest;
        Self {
            slots,
            values,
            reltol: self.reltol,
            policy: self.policy,
        }
    }

    fn matches(
        &self,
        local: &mut [f64],
        rows: impl Iterator<Item = usize>,
        req: &DeviceEvaluation<'_>,
    ) -> bool {
        let Some(policy) = self.policy else {
            return false;
        };
        let slot = &self.slots[0];
        if !slot.valid
            || slot.gmin != req.gmin.to_bits()
            || (!slot.time_independent && slot.time_bits != req.t.to_bits())
        {
            return false;
        }
        // Even at identical bias, SAMPLE can write different limiter
        // state bits than ENABLE_LIM (including the sign of zero).
        if slot.stateful && slot.anchor_limited != req.mode.limit {
            return false;
        }
        for ((dv, row), &old) in local.iter_mut().zip(rows).zip(&*self.values) {
            let x = req.x[row];
            *dv = x - old;
            if !dv.is_finite() || (x == 0. && x.to_bits() != old.to_bits()) {
                return false;
            }
            if *dv == 0. {
                continue;
            }
            if slot.stationary_only {
                return false;
            }
            let radius = match policy {
                BypassPolicy::Transient if req.mode.limit => bypass_radius(self.reltol, old),
                // A cold checkpoint has no tangent. Samples may only replay
                // the exact f0 and q0 at zero displacement (handled above).
                BypassPolicy::Transient => return false,
                BypassPolicy::Standalone { radius } => radius,
            };
            if dv.abs() > radius {
                return false;
            }
        }
        // A native residual at a different bias can advance the limiter.
        // On return to the anchor, replay it before reusing exact samples.
        !slot.state_moved || local.iter().any(|&dv| dv != 0.)
    }

    // Residual probes can invalidate a tangent but never supply derivatives.
    // Only a native miss after a hit counts as a certification callback.
    fn observe(
        &mut self,
        d: &Instance,
        rows: impl Iterator<Item = usize>,
        req: &DeviceEvaluation<'_>,
        out: &zams_osdi::InstanceEvalOutput<'_>,
    ) -> bool {
        let slot = &mut self.slots[0];
        let was_hit = std::mem::take(&mut slot.was_hit);
        // Only a native sample after a Newton hit can advance the
        // limiter history that a declined balance check will rewind.
        slot.stateful_hit = was_hit && slot.stateful && !req.mode.limit;
        if !slot.eligible
            || out.limited
            || out
                .lim_rhs_resist
                .iter()
                .chain(out.lim_rhs_react)
                .any(|&v| v != 0.)
        {
            slot.valid = false;
        } else if req.mode.limit && req.need_jacobian {
            slot.anchor_limited = req.mode.limit;
            self.capture(d, rows, req, out);
        } else {
            slot.valid &= slot.gmin == req.gmin.to_bits();
            slot.state_moved = slot.stateful;
            // A distant residual may advance the limiter beyond the range
            // where the stored tangent can safely be replayed.
            if slot.valid && slot.stateful {
                slot.valid = rows
                    .zip(&*self.values)
                    .all(|(row, &old)| (req.x[row] - old).abs() <= bypass_radius(self.reltol, old));
            }
        }
        was_hit
    }

    fn capture(
        &mut self,
        d: &Instance,
        rows: impl Iterator<Item = usize>,
        req: &DeviceEvaluation<'_>,
        out: &zams_osdi::InstanceEvalOutput<'_>,
    ) {
        let slot = &mut self.slots[0];
        slot.valid = true;
        slot.displaced_hit = false;
        slot.state_moved = false;
        slot.time_bits = req.t.to_bits();
        slot.folded_k = None;
        // Refresh weak, flat-charge tangents on any displacement. With
        // nonzero charge slope the transient endpoint checks the defect.
        slot.stationary_only = slot.slope_floor > 0.
            && d.slots
                .static_slots
                .iter()
                .all(|&(k, _)| out.jr[k].abs() < slot.slope_floor && out.jq[k] == 0.);
        slot.gmin = req.gmin.to_bits();
        slot.bound = out.bound_step;
        let n = out.f.len();
        debug_assert_eq!(6 * n, slot.jr);
        let values = &mut *self.values;
        for (v, row) in values[..n].iter_mut().zip(rows) {
            *v = req.x[row];
        }
        // Slice copies preserve the native bit patterns, including -0.
        values[n..2 * n].copy_from_slice(out.f);
        values[2 * n..3 * n].copy_from_slice(out.q);
        values[slot.jr..slot.jq].copy_from_slice(out.jr);
        values[slot.jq..][..out.jq.len()].copy_from_slice(out.jq);
    }

    fn affine(
        self,
        d: &Instance,
        arena: &'a OsdiArena,
        request: &DeviceEvaluation<'_>,
    ) -> zams_osdi::InstanceEvalOutput<'a> {
        let slot = &mut self.slots[0];
        slot.hits += 1;
        slot.was_hit = request.mode.limit;
        slot.stateful_hit = false;
        let n = d.local.len();
        let entries = slot.jq - slot.jr;
        let (rows, jac) = self.values.split_at_mut(slot.jr);
        let (split, folded) = jac.split_at_mut(2 * entries);
        let (jr, jq) = split.split_at(entries);
        let (base, scratch) = rows[n..].split_at_mut(2 * n);
        let (work, zero) = scratch.split_at_mut(2 * n);
        let scatter = arena.scatter();
        let displaced = d.local.iter().any(|&dv| dv != 0.);
        // Only transient hits participate in a stage balance decision.
        // A stationary sample must retain the preceding Newton displacement.
        slot.displaced_hit = matches!(self.policy, Some(BypassPolicy::Transient))
            && (displaced || (!request.mode.limit && slot.displaced_hit));
        let (f, q) = if !displaced {
            base.split_at(n)
        } else {
            work.copy_from_slice(base);
            let (f, q) = work.split_at_mut(n);
            for &(k, _) in &d.slots.static_slots {
                let (r, c) = scatter.jacobian[k];
                let dv = d.local[c as usize];
                if dv != 0. {
                    if jr[k] != 0. {
                        f[r as usize] += jr[k] * dv;
                    }
                    if jq[k] != 0. {
                        q[r as usize] += jq[k] * dv;
                    }
                }
            }
            (&*f, &*q)
        };
        // Keep the split derivatives for affine residuals. Reuse the folded
        // stamp until the integration coefficient or the tangent changes.
        let (jr, jq) = if let Some(k) = request.combined {
            if slot.folded_k != Some(k.to_bits()) {
                folded.copy_from_slice(jr);
                for &(src, _) in &d.slots.charge_slots {
                    folded[src] += k * jq[src];
                }
                slot.folded_k = Some(k.to_bits());
            }
            (&*folded, &[][..])
        } else {
            (jr, jq)
        };
        zams_osdi::InstanceEvalOutput {
            scatter,
            f,
            q,
            jr,
            jq,
            lim_rhs_resist: zero,
            lim_rhs_react: zero,
            limited: false,
            bound_step: slot.bound,
        }
    }
}

pub(super) const AX_SAMPLE_RADIUS: f64 = 1e-6;
const MX_SAMPLE_RADIUS: f64 = 50e-6;
// No global CHGTOL is exposed by Core. Honor tighter row overrides.
const DEFAULT_CHGTOL: f64 = 1e-18;
const CURVATURE_SPAN: f64 = 0.01;

fn sample_radius(mx: bool) -> f64 {
    if mx {
        MX_SAMPLE_RADIUS
    } else {
        AX_SAMPLE_RADIUS
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum TangentSource {
    Newton,
    Probe,
    PartialProbe,
    FrozenEndpoint,
}

#[derive(Clone, Copy)]
struct TangentStamp {
    key: [u64; 4],
    source: TangentSource,
}

#[derive(Clone, Copy)]
struct TangentPolicy {
    radius: f64,
    abstol: f64,
    k: f64,
    reuse: bool,
}

// Only allocated for verified 11-node, 62-entry Berkeley descriptors.
// Keep x0 and both split Jacobians immutable across hits, including a
// sequence of residual probes interleaved with full Newton iterations.
#[derive(Default)]
struct LocalTangent {
    valid: bool,
    x0: [f64; 11],
    f0: [f64; 11],
    q0: [f64; 11],
    f: [f64; 11],
    q: [f64; 11],
    // Native derivatives are also used by the next Newton iteration.
    // Only one descriptor per column can differ for charge prediction.
    split: Vec<f64>,
    closing_entry: [u8; 11],
    closing_value: [f64; 11],
    probe_slope: f64,
    radius: f64,
}

impl LocalTangent {
    fn capture(
        &mut self,
        rows: &[u32],
        x: &[f64],
        out: &zams_osdi::InstanceEvalOutput<'_>,
        policy: TangentPolicy,
        chgtol: f64,
        entries: &BerkeleyMap,
    ) {
        self.valid = false;
        self.probe_slope = f64::INFINITY;
        let n = rows.len();
        if out.limited
            || out.bound_step.is_some()
            || out
                .lim_rhs_resist
                .iter()
                .chain(out.lim_rhs_react)
                .any(|&v| v != 0.)
            || out.jr.len() != 62
            || out.jq.len() != 62
            || out.f.iter().chain(out.q).any(|v| !v.is_finite())
        {
            return;
        }
        for (v, &r) in self.x0.iter_mut().zip(rows) {
            *v = x[r as usize];
            if !v.is_finite() {
                return;
            }
        }
        self.f0[..n].copy_from_slice(out.f);
        self.q0[..n].copy_from_slice(out.q);
        // Include the return through ground in the column balance. Close
        // each live column on its last nonzero descriptor, in loader order,
        // only if the discrepancy is consistent with floating point noise.
        let mut columns = [(0., 0., None); 11];
        let mut slopes = [[0.; 2]; 12];
        let mut probe_slope = 0.;
        for &term in &entries.all {
            let j = term.entry as usize;
            let (g, q) = (out.jr[j], out.jq[j]);
            if !g.is_finite() || !q.is_finite() {
                return;
            }
            if term.c == abi::GROUND as u8 {
                continue;
            }
            if q != 0. {
                let (sum, norm, last) = &mut columns[term.c as usize];
                *last = Some((j, *sum));
                *sum += q;
                *norm += q.abs();
            }
            let r = (term.r as usize).min(n);
            if r < n {
                term.add_slope(&mut probe_slope, g, q, policy.k);
            }
            if term.kind == ProbeKind::Channel {
                slopes[r][0] += g.abs();
            }
            slopes[r][1] += q.abs();
        }
        self.probe_slope = probe_slope;
        self.closing_entry.fill(u8::MAX);
        for (c, (sum, norm, last)) in columns.into_iter().enumerate() {
            if !norm.is_finite() || sum.abs() > 128. * f64::EPSILON * norm {
                return;
            }
            if let Some((j, before)) = last {
                self.closing_entry[c] = j as u8;
                self.closing_value[c] = -before;
            }
        }
        // Bound 0.5 * curvature * |dv|^2 independently for every row.
        // A charge error consumes both the charge budget and |k| times
        // that error from KCL. Use the same 10 mV scale as ProbeAnchor.
        let mut squared = policy.radius * policy.radius;
        for [g, q] in slopes {
            let stage = g + policy.k.abs() * q;
            if !stage.is_finite() {
                return;
            }
            if stage > 0. {
                squared = squared.min(2. * CURVATURE_SPAN * policy.abstol / stage);
            }
            if q > 0. {
                squared = squared.min(2. * CURVATURE_SPAN * chgtol / q);
            }
        }
        self.radius = detmath::sqrt(squared);
        self.valid = self.radius.is_finite();
        if self.valid {
            self.split.resize(2 * 62, 0.);
            let (jr, jq) = self.split.split_at_mut(62);
            jr.copy_from_slice(out.jr);
            jq.copy_from_slice(out.jq);
        }
    }

    fn closed_charge(&self, j: usize, c: usize) -> f64 {
        if self.closing_entry[c] as usize == j {
            self.closing_value[c]
        } else {
            self.split[62 + j]
        }
    }

    fn predict(
        &mut self,
        rows: impl Iterator<Item = usize>,
        x: &[f64],
        entries: &BerkeleyMap,
        state: &[f64],
        dv: &mut [f64],
        stationary_only: bool,
    ) -> bool {
        if !self.valid || state.len() != 12 || !state.iter().all(|v| v.is_finite()) {
            return false;
        }
        let n = dv.len();
        let mut moved = false;
        for ((delta, &v0), r) in dv.iter_mut().zip(&self.x0).zip(rows) {
            let v = x[r];
            *delta = v - v0;
            if !delta.is_finite() || (v == 0. && v0 == 0. && v.to_bits() != v0.to_bits()) {
                return false;
            }
            moved |= *delta != 0.;
        }
        if stationary_only && (moved || state[3] < 0.) {
            return false;
        }
        self.f[..n].copy_from_slice(&self.f0[..n]);
        self.q[..n].copy_from_slice(&self.q0[..n]);
        if !moved {
            return true;
        }

        let nodes = &entries.nodes;
        let pin = |a: &[f64], p: usize| a.get(nodes[p] as usize).copied().unwrap_or(0.);
        let source = pin(dv, 5);
        // Restrict even nominally linear contacts to the limiter basin.
        if dv.iter().any(|&v| (v - source).abs() > CURVATURE_SPAN) {
            return false;
        }
        // The three channel biases are source referenced. Check the
        // junction and mid-gate biases too when they have private nodes.
        for p in [6, 4, 8, 7, 9, 10] {
            if (pin(dv, p) - source).abs() > self.radius {
                return false;
            }
        }
        // Keep the same VDS direction, body diode branches and gate
        // overdrive region. State[11] is the adapter's polarity-normalized von.
        let vds = pin(&self.x0, 4) - pin(&self.x0, 5);
        let vgs = pin(&self.x0, 6) - pin(&self.x0, 5);
        let polarity = if vds != 0. {
            (vds * state[3]).signum()
        } else {
            (vgs * state[2]).signum()
        };
        let crosses = |old: f64, delta: f64| (old < 0.) != (old + delta < 0.);
        for (a, b) in [(4, 5), (9, 5), (10, 4)] {
            if crosses(
                polarity * (pin(&self.x0, a) - pin(&self.x0, b)),
                polarity * (pin(dv, a) - pin(dv, b)),
            ) {
                return false;
            }
        }
        let reference = if state[3] < 0. { 4 } else { 5 };
        if crosses(
            polarity * (pin(&self.x0, 6) - pin(&self.x0, reference)) - state[11],
            polarity * (pin(dv, 6) - pin(dv, reference)),
        ) {
            return false;
        }
        let jr = &self.split[..62];
        for &ProbeEntry { entry, r, c, .. } in &entries.active {
            let j = entry as usize;
            let delta = dv[c as usize];
            if delta != 0. {
                self.f[r as usize] += jr[j] * delta;
                self.q[r as usize] += self.closed_charge(j, c as usize) * delta;
            }
        }
        self.f[..n]
            .iter()
            .chain(&self.q[..n])
            .all(|v| v.is_finite())
    }

    fn output<'a>(&'a self, arena: &'a OsdiArena) -> zams_osdi::InstanceEvalOutput<'a> {
        let n = arena.active_nodes();
        let zero = &[0.; 11][..n];
        let (jr, jq) = self.split.split_at(62);
        zams_osdi::InstanceEvalOutput {
            scatter: arena.scatter(),
            f: &self.f[..n],
            q: &self.q[..n],
            jr,
            jq,
            lim_rhs_resist: zero,
            lim_rhs_react: zero,
            limited: false,
            bound_step: None,
        }
    }
}

// Only the Berkeley adapter has the required VDS reconstruction and
// SAMPLE state-write contract. The noise interface alone also accepts
// unrelated bsim4va builds. Check the single 0.4 descriptor, the adapter's
// correlation outputs and 49 + 13 Jacobian layout before reading state[3].
struct StrictDevice {
    // The reduced solver owns a separate split tangent. In particular,
    // neither a strict SAMPLE nor a residual probe can install one.
    tangent: Option<Box<LocalTangent>>,
    entries: Arc<BerkeleyMap>,
    charge_tol: f64,
    // Compact local voltages, F and Q for exact replay.
    rows: Box<[f64]>,
    reusable: bool,
}

impl StrictDevice {
    fn invalidate_tangent(&mut self) {
        if let Some(anchor) = &mut self.tangent {
            anchor.valid = false;
        }
    }

    fn berkeley(info: zams_osdi::ModelInfo<'_>) -> bool {
        // prepare_bsim4_ecl.py appends seven ngspice readouts after the
        // original correlation slots. Accept only the two known layouts.
        let mut tail = info.opvars.iter().rev().map(|v| v.name.as_str());
        let readouts = [
            "ng_cgdo", "ng_cgso", "ng_cgg", "ng_vbs", "ng_vds", "ng_vgs", "ng_id",
        ];
        if tail.clone().take(readouts.len()).eq(readouts) {
            tail.by_ref().take(readouts.len()).for_each(drop);
        }
        info.version == zams_osdi::AbiVersion::V0_4
            && info.name == "bsim4_ecl"
            && !info.uses_abstime
            && tail
                .take(4)
                .eq(["corl_mode", "corl_tau", "corl_g", "corl_d"])
    }

    // Only the configured toolchain can attest to the adapter's state layout.
    // A deck can supply both a library and a matching sidecar at any other path.
    fn verified_adapter(library: &OsdiLibrary) -> bool {
        let mut models = library.model_info();
        if !models.next().is_some_and(Self::berkeley) || models.next().is_some() {
            return false;
        }
        let Some(digest) = library.sha256() else {
            return false;
        };
        Self::matches_toolchain_receipt(crate::solve_env::INPUTS.osdi_dir.as_deref(), digest)
    }

    fn matches_toolchain_receipt(root: Option<&Path>, digest: &str) -> bool {
        let Some(root) = root.filter(|p| !p.as_os_str().is_empty()) else {
            return false;
        };
        std::fs::read_to_string(root.join("osdi/bsim4_ecl.osdi.sha256"))
            .is_ok_and(|s| s.lines().eq([digest]))
    }

    fn bank(core: &Core, devices: &[OsdiArena]) -> Vec<Option<Self>> {
        let mut bank = Vec::new();
        let mut mappings = std::collections::HashMap::new();
        for (i, (a, (recipe, _))) in devices.iter().zip(core.recipes.iter()).enumerate() {
            if a.num_states() != 12
                || !recipe.verified_bsim4
                || !recipe.model.eq_ignore_ascii_case("bsim4_ecl")
                || !recipe.library.has_time_independent_stamp()
                || !circuit_probe::replayable_limiters(std::slice::from_ref(a))
                || !a.supports_bsim4_noise()
                || a.scatter().node_mapping.len() != 11
                || a.scatter().jacobian.len() != 62
            {
                continue;
            }
            if bank.is_empty() {
                bank.resize_with(devices.len(), || None);
            }
            bank[i] = Some(Self {
                tangent: None,
                entries: mappings
                    .entry(a.scatter().node_mapping.as_slice())
                    .or_insert_with(|| BerkeleyMap::mapping(a.scatter()))
                    .clone(),
                charge_tol: core.layouts[i]
                    .rows()
                    .iter()
                    .map(|&r| core.q.atol[r])
                    .filter(|&tol| tol > 0.)
                    .fold(DEFAULT_CHGTOL, f64::min),
                rows: vec![0.; 3 * a.active_nodes()].into_boxed_slice(),
                reusable: false,
            });
        }
        bank
    }

    fn begin_chunk(slots: &mut [Option<Self>], arenas: &[OsdiArena]) {
        for (slot, arena) in slots.iter_mut().zip(arenas) {
            if let Some(slot) = slot {
                slot.reusable = arena.state_slice()[3] >= 0.;
            }
        }
    }

    fn capture(
        &mut self,
        pins: impl Iterator<Item = f64>,
        out: &zams_osdi::InstanceEvalOutput<'_>,
    ) {
        let correction = self.reusable
            && out
                .lim_rhs_resist
                .iter()
                .chain(out.lim_rhs_react)
                .any(|&v| v != 0.);
        self.capture_checked(pins, out, correction);
    }

    fn capture_checked(
        &mut self,
        pins: impl Iterator<Item = f64>,
        out: &zams_osdi::InstanceEvalOutput<'_>,
        correction: bool,
    ) {
        // SAMPLE starts from zero VDS. A negative incoming VDS can take
        // a different reconstruction branch even without limiting.
        self.reusable = self.reusable && !out.limited && out.bound_step.is_none() && !correction;
        if self.reusable {
            let (voltage, residual) = self.rows.split_at_mut(out.f.len());
            for (v, x) in voltage.iter_mut().zip(pins) {
                *v = x;
            }
            let (f, q) = residual.split_at_mut(out.f.len());
            f.copy_from_slice(out.f);
            q.copy_from_slice(out.q);
        }
    }

    fn reuse_newton_residual(&self, d: &Instance, y: &[f64]) -> bool {
        self.reusable
            && self.rows.len() == 3 * d.slots.rows.len()
            && self
                .rows
                .iter()
                .zip(d.slots.rows.iter())
                .all(|(&x, &p)| y[p].to_bits() == x.to_bits())
    }

    fn output<'a>(&'a self, arena: &'a OsdiArena) -> zams_osdi::InstanceEvalOutput<'a> {
        let n = arena.active_nodes();
        let (f, q) = self.rows[n..].split_at(n);
        let zero = &[0.; 11][..n];
        zams_osdi::InstanceEvalOutput {
            scatter: arena.scatter(),
            f,
            q,
            lim_rhs_resist: zero,
            lim_rhs_react: zero,
            jr: &[],
            jq: &[],
            limited: false,
            bound_step: None,
        }
    }
}

// The colored and serial scatter paths both compact misses and consume
// borrowed stamps in the original order.
enum BypassSlice<'a> {
    Tangent(TangentSlice<'a>),
    Strict(&'a mut [Option<StrictDevice>]),
    Vx(&'a mut [vx::Lane]),
}

impl<'a> BypassSlice<'a> {
    fn take(&mut self, n: usize) -> Self {
        match self {
            Self::Tangent(s) => Self::Tangent(s.take(n)),
            Self::Vx(s) => {
                let (head, tail) = std::mem::take(s).split_at_mut(n);
                *s = tail;
                Self::Vx(head)
            }
            Self::Strict(s) => {
                let (head, tail) = std::mem::take(s).split_at_mut(n);
                *s = tail;
                Self::Strict(head)
            }
        }
    }

    fn matches(&mut self, d: &mut Instance, req: &DeviceEvaluation<'_>) -> bool {
        match self {
            Self::Vx(s) => s[0].predict(d.slots.rows.iter().copied(), req),
            Self::Tangent(s) => s.matches(&mut d.local, d.slots.rows.iter().copied(), req),
            Self::Strict(s) => {
                let hit = !req.need_jacobian
                    && s[0]
                        .as_ref()
                        .is_some_and(|slot| slot.reuse_newton_residual(d, req.x));
                if hit {
                    d.strict_hits += 1;
                }
                hit
            }
        }
    }

    fn observe(
        self,
        d: &Instance,
        req: &DeviceEvaluation<'_>,
        out: zams_osdi::InstanceEvalOutput<'a>,
    ) -> (zams_osdi::InstanceEvalOutput<'a>, bool) {
        let checked = match self {
            Self::Vx(s) => return s[0].miss(d.slots.rows.iter().copied(), req, out),
            Self::Tangent(mut s) => s.observe(d, d.slots.rows.iter().copied(), req, &out),
            Self::Strict(s) => {
                if req.need_jacobian {
                    if let Some(slot) = &mut s[0] {
                        slot.capture(d.slots.rows.iter().map(|&p| req.x[p]), &out);
                    }
                }
                false
            }
        };
        (out, checked)
    }

    fn affine(
        self,
        d: &Instance,
        arena: &'a OsdiArena,
        req: &DeviceEvaluation<'_>,
    ) -> zams_osdi::InstanceEvalOutput<'a> {
        match self {
            Self::Tangent(s) => s.affine(d, arena, req),
            Self::Vx(s) => s[0].output(arena),
            Self::Strict(s) => s[0].as_ref().unwrap().output(arena),
        }
    }
}

// Only callback lanes move. Both Schur assembly and colored scatter consume
// the original 16 device positions, including holes left by affine stamps.
#[derive(Default)]
struct TrialBatch<'a, 'd> {
    active: u32,
    arenas: [Option<&'a mut OsdiArena>; scatter::EVAL_DEVICES],
    devices: [Option<&'d mut Instance>; scatter::EVAL_DEVICES],
}

impl<'a, 'd> TrialBatch<'a, 'd> {
    fn push(&mut self, j: usize, d: &'d mut Instance, arena: &'a mut OsdiArena) {
        self.active |= 1 << j;
        self.arenas[j] = Some(arena);
        self.devices[j] = Some(d);
    }

    fn evaluate<'r>(
        mut self,
        request: &DeviceEvaluation<'_>,
        first: usize,
        binding: impl Fn(usize) -> &'r [u32],
        mut emit: impl FnMut(usize, zams_osdi::InstanceEvalOutput<'a>, u32),
    ) -> Result<()> {
        let mut groups = [0u32; 4];
        while self.active != 0 {
            let j = self.active.trailing_zeros() as usize;
            self.active &= self.active - 1;
            let arena = self.arenas[j].as_deref().unwrap();
            let d = self.devices[j].as_deref_mut().unwrap();
            let flags = request.trial_flags(first + j, arena, d, Some(binding(j)));
            // Capture needs both derivatives even on a residual pass. A
            // stateless transient trial also combines derivatives at scatter.
            let newton = (!request.need_jacobian && request.capture_trial(d).is_some())
                || request.split_trial_stamp(arena);
            let init = flags & abi::INIT_LIM != 0;
            groups[2 * usize::from(newton) + usize::from(init)] |= 1 << j;
        }
        let mut result = Ok(());
        let mut prefix = u32::MAX;
        for (group, mask) in groups.into_iter().enumerate() {
            let mut pending = mask & prefix;
            if pending == 0 {
                continue;
            }
            let flags = request.flags | if group & 1 != 0 { abi::INIT_LIM } else { 0 };
            let stamp = if group >= 2 {
                MappedStamp::Newton.into()
            } else {
                request.mapped_stamp()
            };
            let lanes = OsdiArena::packed_lanes(&mut self.arenas, pending);
            let status = OsdiArena::eval_batch_with_bits(
                lanes,
                request.x,
                &binding,
                request.t,
                flags,
                request.bias(),
                stamp,
                |j, out, bits| {
                    pending &= !(1 << j);
                    let d = self.devices[j].take().unwrap();
                    let capture = request.capture_trial(d);
                    if capture.is_some() {
                        for (v, &r) in d.local.iter_mut().zip(binding(j)) {
                            *v = request.x[r as usize];
                        }
                    }
                    request.record_trial(d, capture, &out);
                    emit(j, out, bits);
                },
            );
            if let Err(err) = status {
                // The first unreported lane failed. Other flag groups can
                // still contain an earlier failure in netlist order.
                prefix = (1 << pending.trailing_zeros()) - 1;
                result = Err(native_error(err));
            }
        }
        result
    }
}

struct DeviceEvaluation<'a> {
    trial: Option<&'a TralTrial>,
    latent: bool,
    x: &'a [f64],
    t: f64,
    flags: u32,
    gmin: f64,
    mode: EvalMode,
    need_jacobian: bool,
    tangent_source: TangentSource,
    affine_stamp: bool,
    combined: Option<f64>,
}
impl DeviceEvaluation<'_> {
    // Match OsdiArena::dae_mode for MappedStamp::Newton. Transient
    // stamps request both derivatives even if the device folds them.
    fn static_newton(&self) -> bool {
        self.need_jacobian && self.combined.is_none() && self.flags & abi::ANALYSIS_STATIC != 0
    }

    fn scatter_jq(&self) -> bool {
        self.need_jacobian && self.combined.is_none() && !self.static_newton()
    }

    fn bias(&self) -> zams_osdi::EvalBias {
        zams_osdi::EvalBias {
            gmin: self.gmin,
            source_scale: match self.mode.analysis {
                Analysis::SourceStep(bits) => f64::from_bits(bits),
                _ => 1.,
            },
        }
    }

    fn use_affine(&self, d: &Instance) -> bool {
        self.latent && d.latency != Latency::Active
    }

    fn mapped_stamp(&self) -> (MappedStamp, bool) {
        match self.combined {
            Some(k) => MappedStamp::Transient(k).into(),
            None if self.need_jacobian => MappedStamp::Newton.into(),
            None if self.mode.fast_residual => MappedStamp::FastResidual,
            None => MappedStamp::Residual.into(),
        }
    }

    // Stateless arenas have no rollback image to invalidate a local PSP
    // chord. Fuse derivatives at scatter so a retry sees the current bias.
    fn split_trial_stamp(&self, arena: &OsdiArena) -> bool {
        self.trial.is_some() && self.combined.is_some() && arena.num_states() == 0
    }

    fn apply_affine(&self, i: usize, d: &mut Instance) -> bool {
        if let Some(trial) = self.trial.filter(|_| self.use_affine(d)) {
            if !self.affine_stamp {
                trial.image.as_ref().unwrap().anchors[i]
                    .as_ref()
                    .unwrap()
                    .affine(&d.local, &mut d.affine);
            }
            return true;
        }
        false
    }

    // A new accepted TRAL anchor must have both native derivatives at the endpoint.
    // Never install a Taylor prediction as its own successor.
    fn taylor_sample<'a>(
        &self,
        device: &'a mut Option<StrictDevice>,
        arena: &OsdiArena,
        d: &mut Instance,
    ) -> Option<(&'a LocalTangent, bool)> {
        // A non-TRAL frozen endpoint consumes the ordinary scatter directly.
        // Only a regrouped sample needs a second copy of every local row.
        d.retain_sample =
            self.trial.is_some() || self.tangent_source != TangentSource::FrozenEndpoint;
        let slot = device.as_mut()?;
        if !slot.reusable
            || d.init_on_wake
            || (self.tangent_source == TangentSource::FrozenEndpoint && arena.state_slice()[3] < 0.)
        {
            return None;
        }
        let anchor = slot.tangent.as_mut()?;
        if !anchor.predict(
            d.slots.rows.iter().copied(),
            self.x,
            &slot.entries,
            arena.state_slice(),
            &mut d.local,
            self.tangent_source == TangentSource::PartialProbe,
        ) {
            return None;
        }
        let moved = d.local.iter().any(|&v| v != 0.);
        // Contacts and common-mode motion must also fit the SAMPLE ceiling.
        if moved && d.local.iter().any(|v| v.abs() > anchor.radius) {
            return None;
        }
        let capture = self.capture_trial(d);
        if moved {
            d.candidate = None;
        } else if capture.is_some() {
            let n = d.local.len();
            d.local.copy_from_slice(&anchor.x0[..n]);
        }
        d.strict_hits += 1;
        self.record_trial(d, capture.filter(|_| !moved), &anchor.output(arena));
        if moved && self.trial.is_some_and(|s| self.t == s.end) {
            d.limiter_bias = Some(Arc::from(&anchor.x0[..d.local.len()]));
        }
        Some((anchor, moved))
    }

    // Uncolored layouts use the original usize bindings in netlist order.
    #[inline]
    fn evaluate<'a>(
        &self,
        i: usize,
        arena: &'a mut OsdiArena,
        d: &mut Instance,
    ) -> Result<Option<zams_osdi::InstanceEvalOutput<'a>>> {
        if self.apply_affine(i, d) {
            return Ok(None);
        }
        let capture = self.capture_trial(d);
        let flags = if self.trial.is_some() {
            self.trial_flags(i, arena, d, None)
        } else {
            self.flags
        };
        let out = if let Some(k) = self.combined.filter(|_| !self.split_trial_stamp(arena)) {
            for (v, &r) in d.local.iter_mut().zip(d.slots.rows.iter()) {
                *v = self.x[r];
            }
            arena.eval_transient_stamp(&d.local, self.t, flags, self.gmin, k)
        } else {
            arena.eval_dae_mapped(
                self.x,
                &d.slots.rows,
                self.t,
                flags,
                self.bias(),
                self.need_jacobian || capture.is_some(),
            )
        }
        .map_err(native_error)?;
        if self.trial.is_some() {
            if capture.is_some() {
                for (v, &r) in d.local.iter_mut().zip(d.slots.rows.iter()) {
                    *v = self.x[r];
                }
            }
            self.record_trial(d, capture, &out);
        }
        Ok(Some(out))
    }

    fn trial_flags(
        &self,
        i: usize,
        arena: &OsdiArena,
        d: &mut Instance,
        batch_rows: Option<&[u32]>,
    ) -> u32 {
        // Keep the limiter warm on a small excursion from a latent anchor.
        // INIT_LIM would forward-bias even a reverse-biased bulk junction.
        // ENABLE_LIM still applies to the actual device step.
        let mut flags = self.flags;
        // A speculative residual must leave wake initialization pending
        // for the first committed Newton stamp, including after a retry.
        if self.mode.limit
            && self.need_jacobian
            && std::mem::take(&mut d.init_on_wake)
            && arena.num_states() > 0
        {
            // Bound the branch motion independently of the user-set TRAL
            // radius, well inside the two-Vt knee at room temperature.
            const WARM_LIMITER_SPAN: f64 = 0.01;
            let nearby = self
                .trial
                .and_then(|trial| trial.image.as_ref())
                .and_then(|image| image.anchors[i].as_ref())
                .is_some_and(|anchor| {
                    anchor.gmin == self.gmin
                        && arena.purity_report().limiter_replays
                        && anchor.in_region(
                            self.x,
                            batch_rows
                                .map(|rows| rows.iter().map(|&r| r as usize).collect::<Vec<_>>())
                                .as_deref()
                                .unwrap_or(&d.slots.rows),
                            &arena.scatter().local_is_flow,
                            &mut d.local,
                            false,
                            WARM_LIMITER_SPAN,
                        )
                });
            if !nearby {
                flags |= abi::INIT_LIM;
            }
        }
        flags
    }

    fn capture_trial(&self, d: &Instance) -> Option<&TralTrial> {
        self.trial.filter(|s| {
            if !d.eligible || d.limit_changed || self.mode.analysis != Analysis::Tran {
                return false;
            }
            let endpoint = !self.mode.limit && self.t == s.end;
            d.latency == Latency::Active && endpoint
        })
    }

    fn record_trial(
        &self,
        d: &mut Instance,
        capture: Option<&TralTrial>,
        out: &zams_osdi::InstanceEvalOutput<'_>,
    ) {
        if let Some(trial) = self.trial.filter(|_| !self.mode.limit && d.has_limiter) {
            // Active lanes replay at the endpoint. An exact residual can
            // also advance a dormant lane without replacing its anchor.
            d.limiter_bias = (d.latency != Latency::Active && !trial.config.certify)
                .then(|| d.slots.rows.iter().map(|&r| self.x[r]).collect());
        }
        if self.need_jacobian || !self.mode.limit {
            d.limit_changed |= out.limited;
        }
        if !self.need_jacobian
            && (d.retain_sample || (d.local_wake && d.latency != Latency::Active))
        {
            // Keep the per-instance sample before shared rows are summed.
            // Reconstruct its prediction only if Newton rejects this check.
            d.affine.clear();
            d.affine
                .extend(out.f.iter().zip(out.q).map(|(&f, &q)| [f, q]));
        }
        if let Some(s) = capture {
            d.candidate = (!out.limited).then(|| {
                Arc::new(Anchor::capture(
                    &d.local,
                    d.gauge.as_ref(),
                    &d.slots.static_slots,
                    &d.slots.charge_slots,
                    out,
                    s.step,
                    self.gmin,
                ))
            });
        }
    }
}

#[derive(Clone, Copy)]
pub(super) enum StampForm {
    Standalone,
    Absolute,
    /// Differentiated constraints read separate native C and Q.
    Split,
    EndpointReplay,
    Delta,
    TransientDelta(f64),
    SeededDelta(f64),
}

// Single-chunk primitive stamps and uncolored native stamps historically
// accumulate device conductances before kC. Batched stamps start at G + kC.
// Use the immutable plan even when a trial runs its colors serially.
pub(super) fn seed_charge(devices: usize, native: Option<&Native>) -> bool {
    devices > DEVICE_GRAIN || native.is_some_and(|n| n.plan.colors.is_some())
}

// The RHS keeps the original row order independently of the CSC seed.
#[derive(Debug, Default)]
struct DeltaRows {
    resist: LinearRows,
    // Visit each capacitive row once, including compensated floating plates.
    charge: Vec<usize>,
}

#[derive(Debug)]
pub(super) struct LinearDeltaPlan {
    rows: Vec<DeltaRows>,
    jac: fused::LinearJacobian,
}

/// Narrow a frozen linear-RC stamp index for a packed plan.
pub(super) fn rc_index(i: usize) -> Result<u32> {
    u32::try_from(i).map_err(|_| error(format!("linear RC stamp index {i} exceeds u32 range")))
}

impl LinearDeltaPlan {
    pub(super) fn new(
        native: &Native,
        linear: &[(usize, usize, usize)],
        rc: &RcStamp,
    ) -> Result<Self> {
        let mut rows: Vec<_> = (0..native.f.len().div_ceil(CHUNK_ROWS))
            .map(|_| DeltaRows::default())
            .collect();
        for &(i, j, slot) in linear {
            rows[i / CHUNK_ROWS]
                .resist
                .push(rc_index(i % CHUNK_ROWS)?, rc_index(j)?, rc_index(slot)?)
                .ok_or_else(|| error("linear RC chunk exceeds u32 range"))?;
        }
        // RcStamp enumerates the linear capacitance in CSR order.
        for &slot in &rc.slots {
            let dst = native.resist_csc[slot];
            let i = native.plan.flow_pattern.row_idx[dst];
            let charge = &mut rows[i / CHUNK_ROWS].charge;
            if charge.last() != Some(&i) {
                charge.push(i);
            }
        }
        Ok(Self {
            rows,
            jac: fused::LinearJacobian::new(
                &native.resist_csc,
                linear,
                rc,
                &native.plan.touched,
                seed_charge(0, Some(native)),
            )?,
        })
    }
}

// A direct stamp replaces F, Q and the bound, but leaves local charges
// and current scales intact. Save only the overwritten SAMPLE outputs.
#[derive(Default)]
struct StationarySample {
    // Private, unshared snapshots keep their state buffers across probes.
    history: Vec<ArenaImage>,
    generation: Option<u64>,
    f: Vec<f64>,
    q: Vec<f64>,
    bound: f64,
}

type EndpointOutput<'a> = Option<(&'a [f64], &'a [f64], bool, Option<f64>)>;

pub(super) struct Native {
    pub(super) pool: ArenaPool,
    jacobian_generation: Arc<JacobianGeneration>,
    pub(super) tral_stats: crate::TralStats,
    // Outside a trial every arena is active. Fold these passes into the
    // snapshot to avoid a serial device walk when TRAL is disabled.
    non_trial_passes: u64,
    fast_residual: bool,
    reduced_newton: bool,
    bypass_profile: Mutex<Option<(u64, u64)>>,
    strict_revoked: Option<Arc<AtomicBool>>,
    arena_stats: Vec<TralArenaStats>,
    selection: Vec<Selection>,
    displaced: Vec<usize>,
    // Empty between callbacks. Only the allocation survives the arena borrow.
    outputs: Vec<EndpointOutput<'static>>,
    pub(super) refreshed_displaced: bool,
    bypass: Option<BypassCache>,
    vx: Option<vx::Bank>,
    tral_tolerances: [f64; 3],
    trial: Option<TralTrial>,
    locked_trial: Option<Arc<LockedTrial>>,
    // Set by the first reduced stamp and retained for expanded samples.
    tral_reduced_newton: bool,
    clocked_charge: bool,
    calibrated_k: Option<u64>,
    tral_direct_tangent: bool,
    baseline: Baseline,
    baseline_image: Option<TralImage>,
    affine_stamp: bool,
    combined_jacobian: bool,
    linear_charge: Vec<f64>,
    devices: Vec<Instance>,
    pub(super) f: Vec<f64>,
    pub(super) q: Vec<f64>,
    lr: Vec<f64>,
    lq: Vec<f64>,
    limiter_dirty: bool,
    limit_correction: bool,
    pub(super) jr: Vec<f64>,
    // Only a completed all-active scatter can certify the unowned CSC
    // slots. A new pattern or worker always allocates its own Native.
    jr_unowned_dirty: bool,
    linear: fused::LinearBase,
    charge_at_resist: Vec<usize>,
    jq_csc: Vec<f64>,
    // Static Newton represents +0 in both layouts without writing them.
    // A failed scatter must also discard any partial JQ before a read.
    jq_dirty: bool,
    resist_csc: Vec<usize>,
    charge_csc: Vec<usize>,
    // Scalar evaluation still needs the immutable reduction boundaries
    // when parallel scatter is disabled on a batched layout.
    plan: Arc<StampPlan>,
    colors: Option<scatter::Workspace>,
    active_columns: Vec<usize>,
    marked_columns: Vec<bool>,
    pub(super) jq: Matrix,
    jq_slots: Vec<(usize, usize, usize, Option<usize>)>,
    x: Vec<f64>,
    time: f64,
    analysis: Analysis,
    pub(super) generation: Option<u64>,
    has_jacobian: bool,
    sample_affine: bool,
    sample_stage: u64,
    // Limiter residency does not imply that the workspace stamp is current.
    endpoint_generation: Option<u64>,
    stationary: StationarySample,
    residual_history: Vec<ArenaImage>,
    // The unlimited balance check can replace residual_history while a
    // speculative correction still needs its own rollback point.
    chord_history: Vec<ArenaImage>,
    pub(super) workers: usize,
    newton_evals: u64,
    residual_evals: u64,
    eval_time: Duration,
    gmin: f64,
    pub(super) bound_step: f64,
    pub(super) current_scale: Vec<f64>,
    pub(super) limited: bool,
    pub(super) local_charge: Vec<f64>,
}

impl std::fmt::Debug for Native {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Native")
            .field("instances", &self.devices.len())
            .finish()
    }
}
// Workers share the matrix bindings and batch schedule. Each workspace owns
// its numerical buffers and derives device eligibility from its own arenas.
#[derive(Debug)]
pub(super) struct StampPlan {
    flow_pattern: crate::sparse_lu::CscPattern,
    devices: Vec<Arc<InstanceSlots>>,
    touched: Vec<usize>,
    colors: Option<scatter::Colors>,
    flat: std::sync::OnceLock<scatter::Flat>,
    latent: std::sync::OnceLock<LatentPlan>,
    endpoint: std::sync::OnceLock<EndpointRefresh>,
    small_bindings: std::sync::OnceLock<Vec<(usize, Vec<u32>)>>,
}

impl StampPlan {
    fn new(
        core: &Core,
        a: &Matrix,
        jq: &Matrix,
        flow: &crate::sparse_lu::PatternMap,
        charge_csc: &[usize],
    ) -> Self {
        let devices: Vec<_> = core
            .layouts
            .iter()
            .map(|l| {
                let mut static_slots = Vec::with_capacity(l.layout.active_entries.len());
                let mut charge_slots = vec![];
                for &k in &l.layout.active_entries {
                    let (r, c, react) = l.layout.entries[k];
                    let i = Node(l.rows[r as usize]);
                    let j = Node(l.rows[c as usize]);
                    static_slots.push((k, flow.csr_to_csc[a.slot(i.0, j.0)]));
                    let row = core.representative(i);
                    if react && row != GROUND {
                        charge_slots.push((k, charge_csc[jq.slot(row.0, j.0)]));
                    }
                }
                Arc::new(InstanceSlots {
                    rows: l.rows.clone(),
                    charge_rows: l
                        .rows
                        .iter()
                        .map(|&i| core.representative(Node(i)))
                        .collect(),
                    columns: {
                        let mut cols: Vec<_> = l
                            .layout
                            .active_columns
                            .iter()
                            .map(|&col| l.rows[col])
                            .collect();
                        cols.sort_unstable();
                        cols
                    },
                    static_slots,
                    charge_slots,
                })
            })
            .collect();
        let mut touched: Vec<_> = devices
            .iter()
            .flat_map(|d| d.static_slots.iter().map(|&(_, dst)| dst))
            .collect();
        touched.sort_unstable();
        touched.dedup();
        let colors = (devices.len() >= 32)
            .then(|| scatter::Colors::build(&devices, a.dim(), a.nnz(), jq.nnz()))
            .flatten();
        Self {
            flat: if colors.is_none() {
                scatter::Flat::bind(&devices).into()
            } else {
                Default::default()
            },
            flow_pattern: flow.pattern.clone(),
            touched,
            devices,
            colors,
            latent: Default::default(),
            endpoint: Default::default(),
            small_bindings: Default::default(),
        }
    }
}

// Active stamps have already merged their shared rails. An anchor must add
// directly to that sum, in instance and descriptor order. Index writers by
// destination chunk once so workers never regroup floating-point additions.
#[derive(Debug)]
struct LatentPlan {
    rows: Vec<Vec<usize>>,
    resist: Vec<Vec<usize>>,
    charge: Vec<Vec<usize>>,
    local_sizes: Vec<usize>,
}

impl LatentPlan {
    const ROWS: usize = 128;
    const SLOTS: usize = 512;

    fn new(devices: &[Instance], rows: usize, nr: usize, nq: usize) -> Self {
        let mut plan = Self {
            rows: vec![Vec::new(); rows.div_ceil(Self::ROWS)],
            resist: vec![Vec::new(); nr.div_ceil(Self::SLOTS)],
            charge: vec![Vec::new(); nq.div_ceil(Self::SLOTS)],
            local_sizes: vec![0; devices.len().div_ceil(LATENT_DEVICES)],
        };
        for (i, d) in devices.iter().enumerate() {
            let register = |writers: &mut Vec<usize>| {
                if writers.last() != Some(&i) {
                    writers.push(i);
                }
            };
            plan.local_sizes[i / LATENT_DEVICES] += d.slots.rows.len();
            for (&r, &qr) in d.slots.rows.iter().zip(&d.slots.charge_rows) {
                register(&mut plan.rows[r / Self::ROWS]);
                if qr != GROUND {
                    register(&mut plan.rows[qr.0 / Self::ROWS]);
                }
            }
            for &(_, slot) in &d.slots.static_slots {
                register(&mut plan.resist[slot / Self::SLOTS]);
            }
            for &(_, slot) in &d.slots.charge_slots {
                register(&mut plan.charge[slot / Self::SLOTS]);
            }
        }
        plan
    }

    fn add_rows(
        &self,
        devices: &[Instance],
        workers: usize,
        f: &mut [f64],
        scale: &mut [f64],
        q: &mut [f64],
        local: &mut [f64],
    ) -> Result<()> {
        enum Job<'a> {
            Rows(usize, &'a mut [f64], &'a mut [f64], &'a mut [f64]),
            Local(&'a [Instance], &'a mut [f64]),
        }
        let rows = f
            .chunks_mut(Self::ROWS)
            .zip(scale.chunks_mut(Self::ROWS))
            .zip(q.chunks_mut(Self::ROWS))
            .enumerate()
            .map(|(i, ((f, scale), q))| Job::Rows(i, f, scale, q));
        let mut rest = local;
        let locals = devices
            .chunks(LATENT_DEVICES)
            .zip(&self.local_sizes)
            .map(|(devs, &n)| {
                let (dst, tail) = std::mem::take(&mut rest).split_at_mut(n);
                rest = tail;
                Job::Local(devs, dst)
            });
        parallel_jobs(rows.chain(locals), workers, |job| {
            match job {
                Job::Rows(chunk, f, scale, q) => {
                    let start = chunk * Self::ROWS;
                    for &i in &self.rows[chunk] {
                        let d = &devices[i];
                        if d.latency == Latency::Active {
                            continue;
                        }
                        for ((&r, &qr), &[flow, charge]) in
                            d.slots.rows.iter().zip(&d.slots.charge_rows).zip(&d.affine)
                        {
                            if r / Self::ROWS == chunk {
                                f[r - start] += flow;
                                scale[r - start] += flow.abs();
                            }
                            if qr != GROUND && qr.0 / Self::ROWS == chunk {
                                q[qr.0 - start] += charge;
                            }
                        }
                    }
                }
                Job::Local(devs, mut local) => {
                    for d in devs {
                        let (dst, tail) = local.split_at_mut(d.slots.rows.len());
                        local = tail;
                        if d.latency != Latency::Active {
                            for (value, &[_, charge]) in dst.iter_mut().zip(&d.affine) {
                                *value = charge;
                            }
                        }
                    }
                }
            }
            Ok(())
        })
    }

    fn add_terms(
        &self,
        devices: &[Instance],
        image: &TralImage,
        workers: usize,
        combined: Option<f64>,
        jr: &mut [f64],
        jq: &mut [f64],
    ) -> Result<()> {
        let resist = jr
            .chunks_mut(Self::SLOTS)
            .enumerate()
            .map(|(i, dst)| (false, i, dst));
        let charge = jq
            .chunks_mut(Self::SLOTS)
            .enumerate()
            .map(|(i, dst)| (true, i, dst));
        parallel_jobs(resist.chain(charge), workers, |(reactive, chunk, dst)| {
            let writers = if reactive { &self.charge } else { &self.resist };
            for &i in &writers[chunk] {
                if devices[i].latency == Latency::Active {
                    continue;
                }
                for term in &image.anchors[i].as_ref().unwrap().terms {
                    if reactive {
                        if let Some(slot) = term.charge_slot.filter(|s| s / Self::SLOTS == chunk) {
                            dst[slot % Self::SLOTS] += term.jq;
                        }
                    } else if term.static_slot / Self::SLOTS == chunk {
                        let mut v = term.jr;
                        if let Some(k) = combined.filter(|_| term.charge_slot.is_some()) {
                            v += k * term.jq;
                        }
                        dst[term.static_slot % Self::SLOTS] += v;
                    }
                }
            }
            Ok(())
        })
    }
}

fn same_limiter_states(before: &[f64], after: &[f64]) -> bool {
    before.len() == 12 && same_state(before, after)
}

fn same_state(x: &[f64], y: &[f64]) -> bool {
    x.len() == y.len() && x.iter().zip(y).all(|(a, b)| a.to_bits() == b.to_bits())
}

impl Native {
    pub(super) fn new(core: &Core, a: &Matrix, p: &Projection, pool: ArenaPool) -> Self {
        let n = a.dim();
        let mut jq = core.q.pat.clone();
        jq.freeze();
        let mut jq_slots = vec![];
        for i in 0..n {
            for &(j, _) in jq.row(i) {
                jq_slots.push((
                    i,
                    j,
                    a.slot(i, j),
                    p.differential
                        .binary_search(&i)
                        .is_ok()
                        .then(|| p.matrix.slot(i, j)),
                ));
            }
        }
        let flow = crate::sparse_lu::CscPattern::from_matrix(a).unwrap();
        let charge_csc = crate::sparse_lu::CscPattern::from_matrix(&jq)
            .unwrap()
            .csr_to_csc;
        // Contact endpoints can change between forks. Slot reuse requires the
        // same flow coordinates. A charge-row merge invalidates the core plan.
        let build_plan = || Arc::new(StampPlan::new(core, a, &jq, &flow, &charge_csc));
        let cached = core.native_stamps.get_or_init(build_plan);
        let plan = if cached.flow_pattern.col_ptr == flow.pattern.col_ptr
            && cached.flow_pattern.row_idx == flow.pattern.row_idx
        {
            cached.clone()
        } else {
            build_plan()
        };
        let resist_csc = flow.csr_to_csc;
        let mut arenas = pool.lock().unwrap();
        // ProbeAnchor and LocalTangent both require this bank. A verified
        // toolchain alone must never enable either trajectory change.
        if arenas.strict.is_empty()
            && core
                .recipes
                .first()
                .is_some_and(|(r, _)| r.experimental_anchor && !r.bypass)
        {
            arenas.strict = StrictDevice::bank(core, &arenas.devices);
            if !arenas.strict.is_empty() {
                arenas.strict_revoked = Some(Arc::default());
            }
        }
        let strict_revoked = arenas.strict_revoked.clone();
        let jacobian_generation = arenas.jacobian_generation.clone();
        let devices = core
            .layouts
            .iter()
            .zip(&plan.devices)
            .enumerate()
            .map(|(i, (l, slots))| {
                Instance::new(
                    l,
                    slots,
                    &arenas.devices,
                    i,
                    vec![0.; l.rows.len()],
                    core.recipes[i].0.tral_local_wake,
                )
            })
            .collect();
        let bypass = core
            .osdi_bypass()
            .then(|| BypassCache::new(core, &arenas.devices));
        let vx = if arenas.vx && bypass.is_none() && arenas.strict.is_empty() {
            vx::Bank::new(core, &arenas.devices)
        } else {
            None
        };
        drop(arenas);
        let linear_charge = jq_slots
            .iter()
            .map(|&(i, j, _, _)| core.q.lin.get(i, j))
            .collect();
        // The last reactive slot is a permanent zero for purely resistive coordinates.
        let mut charge_at_resist = vec![jq.nnz(); a.nnz()];
        for (csr, &(_, _, slot, _)) in jq_slots.iter().enumerate() {
            charge_at_resist[resist_csc[slot]] = charge_csc[csr];
        }
        Self {
            pool,
            jacobian_generation,
            bypass,
            vx,
            tral_tolerances: core.tolerances,
            trial: None,
            locked_trial: None,
            tral_reduced_newton: false,
            clocked_charge: false,
            calibrated_k: None,
            tral_direct_tangent: false,
            baseline: Baseline::default(),
            baseline_image: None,
            affine_stamp: false,
            combined_jacobian: false,
            tral_stats: Default::default(),
            non_trial_passes: 0,
            fast_residual: false,
            reduced_newton: false,
            bypass_profile: Default::default(),
            strict_revoked,
            arena_stats: Vec::new(),
            selection: Vec::new(),
            displaced: Vec::new(),
            outputs: Vec::new(),
            refreshed_displaced: false,
            linear_charge,
            local_charge: vec![0.; core.layouts.iter().map(|l| l.rows.len()).sum()],
            active_columns: Vec::with_capacity(n),
            marked_columns: vec![false; n],
            colors: plan.colors.as_ref().map(scatter::Colors::workspace),
            plan,
            devices,
            resist_csc,
            charge_csc,
            charge_at_resist,
            jq_csc: vec![0.; jq.nnz() + 1],
            jq_dirty: false,
            f: vec![0.; n],
            q: vec![0.; n],
            lr: vec![0.; n],
            lq: vec![0.; n],
            limiter_dirty: false,
            limit_correction: false,
            jr: vec![0.; a.nnz()],
            jr_unowned_dirty: true,
            linear: fused::LinearBase::new(a.nnz()),
            jq,
            jq_slots,
            x: vec![0.; n],
            time: 0.,
            analysis: Analysis::Dc,
            generation: None,
            has_jacobian: false,
            sample_affine: false,
            sample_stage: 0,
            endpoint_generation: None,
            stationary: StationarySample::default(),
            residual_history: vec![],
            chord_history: vec![],
            workers: 1,
            newton_evals: 0,
            residual_evals: 0,
            eval_time: Duration::ZERO,
            gmin: 0.,
            bound_step: f64::INFINITY,
            current_scale: vec![0.; n],
            limited: false,
        }
    }
    pub(super) fn reset_tral_stats(&mut self, totals: TralStats) {
        self.tral_stats = totals;
        self.non_trial_passes = 0;
        self.reset_bypass();
        if let Some(bank) = &mut self.vx {
            bank.reset();
            for lane in &mut bank.lanes {
                lane.hits = 0;
            }
        }
        if let Some(cache) = &mut self.bypass {
            for slot in &mut cache.slots {
                slot.hits = 0;
            }
        }
        if self.strict_revoked.is_some() {
            for device in &mut self.devices {
                device.strict_hits = 0;
                device.probe_hits = 0;
            }
        }
        self.arena_stats.fill(TralArenaStats::default());
    }

    pub(super) fn tral_arena_stats(&self) -> Vec<TralArenaStats> {
        (0..self.devices.len())
            .map(|i| {
                let s = self.arena_stats.get(i).copied().unwrap_or_default();
                let hits = self.devices[i].strict_hits
                    + self.devices[i].probe_hits
                    + self.vx.as_ref().map_or(0, |b| b.lanes[i].hits)
                    + self.bypass.as_ref().map_or(0, |b| b.slots[i].hits);
                TralArenaStats {
                    active_evals: s.active_evals + self.non_trial_passes - hits,
                    latent_hits: s.latent_hits + hits,
                }
            })
            .collect()
    }

    pub(super) fn discard_trial(&mut self) {
        self.jr_unowned_dirty = true;
        self.linear.invalidate();
        if let Some(bank) = &mut self.vx {
            bank.rollback();
            bank.retry = true;
        }
        self.jacobian_generation.bump();
        self.reset_bypass();
        if self.trial.is_some() {
            for d in &mut self.devices {
                d.candidate = None;
                d.latency = Latency::Active;
                d.used_anchor = false;
                d.init_on_wake = false;
                d.limit_changed = false;
            }
        }
        self.generation = None;
        self.sample_affine = false;
        self.trial = None;
        self.tral_reduced_newton = false;
        self.locked_trial = None;
        self.baseline_image = None;
        self.affine_stamp = false;
        self.combined_jacobian = false;
        self.baseline.valid = false;
    }

    pub(super) fn begin_trial(
        &mut self,
        config: crate::TralConfig,
        image: Option<&TralImage>,
        end: f64,
        sync: bool,
    ) {
        self.generation = None;
        self.sample_affine = false;
        self.clear_endpoint();
        self.affine_stamp = false;
        for j in self.active_columns.drain(..) {
            self.marked_columns[j] = false;
        }
        // Non-trial passes need just a scalar count. Allocate individual
        // counters only when devices can take different TRAL paths.
        self.arena_stats
            .resize(self.devices.len(), TralArenaStats::default());
        self.clocked_charge |= image.is_some_and(|s| s.clocked_charge);
        let step = image.map_or(1, |s| s.step + 1);
        self.calibrated_k = None;
        let cooldown = image.and_then(|s| s.cooldown_until.as_deref());
        let mut biases = image
            .map_or(&[][..], |s| &s.limiter_biases[..])
            .iter()
            .peekable();
        for (i, d) in self.devices.iter_mut().enumerate() {
            let anchor = image
                .filter(|_| d.eligible)
                .and_then(|s| s.anchors[i].as_ref());
            d.limiter_bias = biases
                .next_if(|(lane, _)| *lane == i)
                .map(|(_, bias)| bias.clone());
            let cooling = cooldown.is_some_and(|until| step <= until[i]);
            d.latency = match anchor {
                Some(a)
                    if !cooling && !sync && step - a.step <= u64::from(config.max_latent_steps) =>
                {
                    // The full-Newton ceiling is scaled once per trial.
                    // Reduced Newton calibrates separately for each k.
                    d.radius = config.rho_v;
                    if a.step + 1 == step {
                        Latency::StepLatent
                    } else {
                        Latency::Latent
                    }
                }
                _ => Latency::Active,
            };
            d.init_on_wake =
                d.latency == Latency::Active && anchor.is_some_and(|a| step - a.step > 1);
            if d.init_on_wake {
                self.tral_stats.wake_events += 1;
            }
            d.candidate = None;
            d.used_anchor = false;
            d.limit_changed = false;
        }
        // Only a wholly latent step can share the previous reduction.
        // The immutable anchor array identifies the exact accepted inputs,
        // even across rejected trials, restored snapshots and forks.
        self.baseline.valid = self
            .baseline_image
            .take()
            .zip(image)
            .is_some_and(|(old, new)| {
                Arc::ptr_eq(&old.anchors, &new.anchors)
                    && self.devices.iter().all(|d| d.latency != Latency::Active)
            });
        self.tral_reduced_newton = false;
        self.tral_direct_tangent = false;
        self.locked_trial = image.filter(|_| !sync).and_then(|image| {
            // A caller can already own the arena lock across trial retries.
            // This optional hint must never wait for that same lock.
            let mut arenas = self.pool.try_lock().ok()?;
            let view = Arc::new(LockedTrial {
                image: image.clone(),
                plan: self.plan.clone(),
                oldest: step.saturating_sub(u64::from(config.max_latent_steps)),
            });
            arenas.reduced_trial = Arc::downgrade(&view);
            Some(view)
        });
        self.trial = Some(TralTrial {
            config,
            image: image.cloned(),
            step,
            end,
            checked_time_bits: None,
        });
    }

    fn certify(&self) -> bool {
        self.trial.as_ref().is_some_and(|s| s.config.certify)
    }

    /// Solve each device in isolation. Only copy a converged bias back to
    /// the seed, so a failed solve cannot change a different device's start.
    pub(super) fn follow_terminals(
        &mut self,
        layouts: &[BoundLayout],
        x: &mut [f64],
        fixed: &[bool],
        gmin: f64,
    ) -> Result<Vec<usize>> {
        let mut pool = self.pool.lock().unwrap();
        let mut skipped = Vec::new();
        let mut sampled = false;
        for (i, bound) in layouts.iter().enumerate() {
            let rows = bound.rows();
            let biased = rows.iter().any(|&row| x[row] != 0.);
            if !biased && !bound.has_implicit_storage() {
                continue;
            }
            let arena = &mut pool.devices[i];
            let mut free: Vec<_> = rows
                .iter()
                .zip(&arena.scatter().slot_class)
                .map(|(&row, class)| {
                    biased && !fixed[row] && matches!(class, SlotClass::Internal | SlotClass::Flow)
                })
                .collect();
            for k in bound.implicit_storage() {
                free[k] = !fixed[rows[k]];
            }
            if !free.contains(&true) {
                continue;
            }
            sampled = true;
            let snapshot = needs_snapshot(arena).then(|| arena.snapshot_states());
            let mut bias: Vec<_> = rows.iter().map(|&row| x[row]).collect();
            let result = Self::solve_bias(arena, &mut bias, &mut free, gmin, Some(bound));
            if let Some(snapshot) = snapshot {
                self.jacobian_generation.bump();
                arena.restore(&snapshot).map_err(native_error)?;
            }
            match result {
                Ok(()) => {
                    for (k, &row) in rows.iter().enumerate() {
                        if free[k] {
                            x[row] = bias[k];
                        }
                    }
                }
                // Even a model abort can be specific to a speculative
                // Newton iterate. The real startup still checks the model.
                Err(_) => skipped.push(i),
            }
        }
        if sampled {
            pool.invalidate()?;
            self.generation = None;
            self.endpoint_generation = None;
        }
        Ok(skipped)
    }

    fn bias_jacobian(out: &zams_osdi::InstanceEvalOutput<'_>) -> Matrix {
        let mut g = Matrix::new(out.f.len());
        for k in out.scatter.active_jacobian_indices() {
            let (r, c) = out.scatter.jacobian[k];
            g.add(r as usize, c as usize, out.jr[k]);
        }
        g
    }

    // Held slots have zero correction. Solve the small free block with
    // the same pivot checks as the circuit's dense solve.
    fn internal_step(g: &Matrix, slots: &[usize], rhs: impl Fn(usize) -> f64) -> Result<Vec<f64>> {
        let mut a = Matrix::new(slots.len());
        for (i, &r) in slots.iter().enumerate() {
            for (j, &c) in slots.iter().enumerate() {
                a.add(i, j, g.get(r, c));
            }
        }
        let rhs: Vec<_> = slots.iter().copied().map(rhs).collect();
        Ok(crate::linear::solve(&a, &rhs, &Backend::Auto)?.0)
    }

    fn solve_bias(
        arena: &mut OsdiArena,
        bias: &mut [f64],
        free: &mut [bool],
        gmin: f64,
        startup: Option<&BoundLayout>,
    ) -> Result<()> {
        let n = bias.len();
        // OpenVAF switches idt(x, ic) from the derivative equation to
        // state - ic = 0 during the initial-condition evaluation.
        let flags = if startup.is_some_and(BoundLayout::has_implicit_storage) {
            abi::ANALYSIS_TRAN | abi::ANALYSIS_IC
        } else {
            abi::ANALYSIS_TRAN
        };
        for iter in 0..50 {
            let out = arena
                .eval_dae_with_gmin(bias, 0., flags, gmin, true)
                .map_err(native_error)?;
            let g = Self::bias_jacobian(&out);
            // Only a speculative startup seed may skip unreachable rows.
            // A bin measurement must fail on a singular internal block.
            if let (0, Some(bound)) = (iter, startup) {
                // Reachability through the static Jacobian, after summing
                // collapsed entries. A floating island has no bias to follow.
                let mut held: Vec<_> = free.iter().map(|f| !f).collect();
                if bound.has_implicit_storage() {
                    // A constant initial value needs no path to a terminal.
                    for k in bound.implicit_storage() {
                        held[k] |= g.get(k, k) != 0.;
                    }
                    // The current of an ideal voltage output is determined
                    // by the external load during the global jump.
                    for &slot in &bound.layout.flow_slots {
                        let k = slot as usize;
                        if !(0..n).any(|i| free[i] && g.get(i, k) != 0.) {
                            free[k] = false;
                        }
                    }
                }
                loop {
                    let mut changed = false;
                    for k in 0..n {
                        if !held[k] && g.row(k).iter().any(|&(j, v)| held[j] && v != 0.) {
                            held[k] = true;
                            changed = true;
                        }
                    }
                    if !changed {
                        break;
                    }
                }
                for (f, reachable) in free.iter_mut().zip(held) {
                    *f &= reachable;
                }
                if !free.contains(&true) {
                    return Ok(());
                }
            }

            let slots: Vec<_> = (0..n).filter(|&k| free[k]).collect();
            let step = Self::internal_step(&g, &slots, |i| -out.f[i])?;
            let dv = slots
                .iter()
                .zip(&step)
                .filter(|&(&k, _)| !out.scatter.local_is_flow[k])
                .map(|(_, d)| d.abs())
                .fold(0., f64::max);
            let scale = if iter == 0 { 1. } else { (0.3 / dv).min(1.) };
            for (&k, d) in slots.iter().zip(step) {
                bias[k] += scale * d;
            }
            if !all_finite(bias) {
                break;
            }
            if dv < 1e-9 {
                return Ok(());
            }
        }
        Err(error("OSDI internal bias did not converge"))
    }

    pub(super) fn has_latent(&self) -> bool {
        self.trial.is_some() && self.devices.iter().any(|d| d.latency != Latency::Active)
    }

    pub(super) fn wake_latent(&mut self) -> bool {
        let Some(trial) = self.trial.as_ref().filter(|s| s.config.certify) else {
            return false;
        };
        let Some(image) = &trial.image else {
            return false;
        };
        if !self.devices.first().is_some_and(|d| d.local_wake) {
            return self.wake_latent_on_rows(None);
        }
        // Newton reports the stage verdict. Localize the discrepancy using
        // the native and affine laws at that same candidate, before shared
        // rail cancellation. Charge may scatter to a different representative.
        let mut support = vec![false; self.f.len()];
        let mut predicted = Vec::new();
        for (d, anchor) in self.devices.iter().zip(image.anchors.iter()) {
            if d.latency == Latency::Active {
                continue;
            }
            anchor.as_ref().unwrap().affine(&d.local, &mut predicted);
            for (i, (&[f, q], &[fa, qa])) in d.affine.iter().zip(&predicted).enumerate() {
                if f != fa {
                    support[d.slots.rows[i]] = true;
                }
                let qr = d.slots.charge_rows[i];
                if q != qa && qr != GROUND {
                    support[qr.0] = true;
                }
            }
        }
        // Without direct factors the caller also declines certification
        // when the laws agree exactly. A fresh native tangent is mandatory
        // in that case, since another identical affine pass cannot certify.
        if !self.tral_direct_tangent && !support.contains(&true) {
            return self.wake_latent_on_rows(None);
        }
        self.wake_latent_on_rows(Some(&support))
    }

    pub(super) fn wake_latent_on_rows(&mut self, support: Option<&[bool]>) -> bool {
        let Some(trial) = self.trial.as_mut() else {
            return false;
        };
        let n = self.devices.len();
        let mut woke = false;
        for (i, d) in self.devices.iter_mut().enumerate() {
            if d.latency != Latency::Active && support.is_none_or(|mask| d.slots.touches(mask)) {
                d.wake(&mut self.tral_stats);
                if self.tral_reduced_newton {
                    // A failed affine balance is likely to recur at the
                    // next bias. Keep only these writers active for eight
                    // more accepted steps, irrespective of Newton retries.
                    let image = trial.image.as_mut().unwrap();
                    let until = image
                        .cooldown_until
                        .get_or_insert_with(|| vec![0; n].into());
                    Arc::make_mut(until)[i] = trial.step.saturating_add(8);
                }
                for &j in &d.slots.columns {
                    if !self.marked_columns[j] {
                        self.marked_columns[j] = true;
                        self.active_columns.push(j);
                    }
                }
                woke = true;
            }
        }
        if woke {
            self.locked_trial = None;
            self.generation = None;
            self.endpoint_generation = None;
            self.affine_stamp = false;
            self.sample_affine = false;
            self.baseline.valid = false;
            self.tral_stats.defect_wakes += 1;
        }
        woke
    }

    pub(super) fn repair_history(
        &mut self,
        history: &crate::integrate::ChargeHistory,
        time: f64,
        x: &Arc<[f64]>,
        q: &mut Arc<[f64]>,
    ) -> Result<Option<crate::integrate::ChargeHistory>> {
        let Some(trial) = &self.trial else {
            return Ok(None);
        };
        // Certified endpoints already stored native local charges in the LTE stencil.
        if trial.config.certify {
            return Ok(None);
        }
        let Some(image) = &trial.image else {
            return Ok(None);
        };
        if self.devices.iter().all(|d| d.latency != Latency::Active) {
            return Ok(None);
        }
        // Publish neither stencil until every replay has succeeded. Accepted
        // history remains shared through rejection, including the start q.
        let mut start_q = q.clone();
        let mut repaired: Option<crate::integrate::ChargeHistory> = None;
        let mut pool = self.pool.lock().unwrap();
        let mut replayed = false;
        let mut offset = x.len();
        for (i, (d, anchor)) in self
            .devices
            .iter_mut()
            .zip(image.anchors.iter())
            .enumerate()
        {
            let start = offset;
            offset += d.slots.rows.len();
            let Some(a) = anchor
                .as_ref()
                .filter(|a| d.latency == Latency::Active && image.step > a.step)
            else {
                continue;
            };
            // The anchor sample and anything before it are already exact (or
            // were repaired at the preceding wake). Ignore unchanged biases.
            let age = (image.step - a.step) as usize;
            for lag in 0..age.min(history.len() + 1) {
                let (t, v) = if lag == 0 {
                    (time, x)
                } else {
                    let h = &history[history.len() - lag];
                    (h.time, &h.x)
                };
                if d.slots
                    .rows
                    .iter()
                    .zip(&a.rows)
                    .all(|(&r, row)| v[r] == row[0])
                {
                    continue;
                }
                for (local, &r) in d.local.iter_mut().zip(d.slots.rows.iter()) {
                    *local = v[r];
                }
                if !replayed {
                    pool.invalidate()?;
                    self.generation = None;
                    self.endpoint_generation = None;
                    replayed = true;
                }
                let values = if lag == 0 {
                    &mut start_q
                } else {
                    &mut repaired.get_or_insert_with(|| history.clone())[history.len() - lag].q
                };
                // A stateless instance can still carry limiter state. Never
                // leave the arena at a historical bias, even on failure.
                let arena = &mut pool.devices[i];
                let snapshot = needs_snapshot(arena).then(|| arena.snapshot_states());
                let result = arena
                    .eval_dae_with_gmin(&d.local, t, abi::ANALYSIS_TRAN, a.gmin, false)
                    .map(|native| Arc::make_mut(values)[start..offset].copy_from_slice(native.q));
                if let Some(snapshot) = snapshot {
                    self.jacobian_generation.bump();
                    arena.restore(&snapshot).map_err(native_error)?;
                }
                result.map_err(native_error)?;
                self.arena_stats[i].active_evals += 1;
                self.tral_stats.active_evals += 1;
                self.tral_stats.total_device_evals += 1;
            }
        }
        *q = start_q;
        Ok(repaired)
    }
    pub(super) fn finish_trial(&mut self) -> Option<TralImage> {
        let TralTrial {
            mut image, step, ..
        } = self.trial.take()?;
        // The next trial starts at step + 1. Release the dense array as
        // soon as no writer can still be cooling on that trial.
        if let Some(image) = image.as_mut().filter(|s| s.cooling_after(step).is_none()) {
            image.cooldown_until = None;
        }
        self.tral_reduced_newton = false;
        self.locked_trial = None;
        self.generation = None;
        self.endpoint_generation = None;
        let limiter_biases = self
            .devices
            .iter_mut()
            .enumerate()
            .filter_map(|(i, d)| d.limiter_bias.take().map(|bias| (i, bias)))
            .collect();
        if self.devices.iter().all(|d| d.latency != Latency::Active) {
            let mut image = image?;
            image.limiter_biases = limiter_biases;
            image.step = step;
            if self.baseline.valid {
                self.baseline_image = Some(image.clone());
            }
            return Some(image);
        }
        let anchors = self
            .devices
            .iter_mut()
            .enumerate()
            .map(|(i, d)| {
                if d.latency != Latency::Active {
                    image.as_ref()?.anchors[i].clone()
                } else {
                    d.candidate.take()
                }
            })
            .collect();
        Some(TralImage {
            anchors_image: crate::tral::TralImage {
                step,
                anchors,
                cooldown_until: image.and_then(|image| image.anchors_image.cooldown_until),
            },
            limiter_biases,
            clocked_charge: self.clocked_charge,
        })
    }

    pub(super) fn set_fast_residual(&mut self, reduced_newton: bool) {
        if (reduced_newton || self.pool.lock().unwrap().bsim4_preset != 0)
            && self.bypass_profile.get_mut().unwrap().is_none()
        {
            Self::profile_bypass(&mut self.bypass_profile, 0, 0);
        }
        if self.reduced_newton != reduced_newton {
            self.clear_endpoint();
            self.reduced_newton = reduced_newton;
        }
        let fast = MappedStamp::fast_residual_enabled(reduced_newton);
        if self.fast_residual != fast {
            self.fast_residual = fast;
            self.generation = None;
            self.endpoint_generation = None;
        }
    }

    pub(super) fn set_workers(&mut self, workers: usize) {
        self.workers = workers.max(1);
    }
    fn profile_bypass(profile: &mut Mutex<Option<(u64, u64)>>, samples: u64, jacobians: u64) {
        if crate::profiling::Stage::Eval.enter().is_some() {
            let counts = profile.get_mut().unwrap().get_or_insert((0, 0));
            counts.0 += samples;
            counts.1 += jacobians;
        }
    }
    pub(super) fn record_timing(&self, timing: &mut NewtonTiming) {
        if let Some((taylor_sample_hits, jacobian_bypass_hits)) =
            self.bypass_profile.lock().unwrap().take()
        {
            let mut arenas = self.pool.lock().unwrap();
            let phase = if std::mem::take(&mut arenas.transient_profile) {
                ""
            } else {
                " phase=initialization"
            };
            let Bsim4Hits {
                residual,
                jacobian,
                cutoff,
                table,
            } = arenas.take_bsim4_profile();
            drop(arenas);
            // Retain the legacy total for existing profile consumers.
            let total = residual + jacobian;
            let _ = writeln!(std::io::stderr(), "profile taylor_sample_hits={taylor_sample_hits} jacobian_bypass_hits={jacobian_bypass_hits} in_c_bypass_hits={total} in_c_residual_bypass_hits={residual} in_c_jacobian_bypass_hits={jacobian} in_c_cutoff_hits={cutoff} in_c_table_hits={table}{phase}");
        }
        timing.osdi_eval_time = self.eval_time;
        timing.osdi_newton_evals = self.newton_evals;
        timing.osdi_residual_evals = self.residual_evals;
    }
    pub(super) fn eval(
        &mut self,
        t: f64,
        x: &[f64],
        mode: EvalMode,
        gmin: f64,
        need_jacobian: bool,
    ) -> Result<()> {
        let pool = self.pool.clone();
        let mut arenas = pool.lock().unwrap();
        self.eval_stamp(
            t,
            x,
            mode,
            gmin,
            need_jacobian,
            &mut arenas,
            StampForm::Standalone,
        )?;
        // HB starts at the DC solution and shooting propagates the native
        // state. Constrain only the correction dx = 0 for disconnected modes
        // in their standalone linearizations. Never change F, Q or step history.
        if need_jacobian
            && mode.analysis == Analysis::Tran
            && !mode.limit
            && !mode.init
            && !arenas.in_step
            && !arenas.fixed_integral_devices.is_empty()
        {
            // A subsequent step must load the native tangent even at this bias.
            self.generation = None;
            self.jr_unowned_dirty = true;
            for &i in &arenas.fixed_integral_devices {
                for row in arenas.devices[i].fixed_integral_rows() {
                    let r = self.devices[i].slots.rows[row.map_err(native_error)?];
                    let slot = self.jq.slot(r, r);
                    let (_, _, flow, _) = self.jq_slots[slot];
                    self.jr[self.resist_csc[flow]] = 1.;
                    self.jq.entries_mut()[slot].1 = 0.;
                }
            }
        }
        Ok(())
    }
    // Combined stamps may contain a local chord correction. Only a fresh
    // device evaluation without limiter history can supply an exact sample.
    fn full_newton_residual(&self, arenas: &Arenas) -> bool {
        self.bypass.is_none()
            && self.trial.is_none()
            && !self.combined_jacobian
            && arenas.snapshot_devices.is_empty()
    }

    pub(super) fn clear_endpoint(&mut self) {
        self.endpoint_generation = None;
        if let Some(revoked) = &self.strict_revoked {
            revoked.store(true, std::sync::atomic::Ordering::Relaxed);
        }
    }

    // A retry or restored stateless snapshot can revisit the same stage
    // time without changing the arena generation.
    pub(super) fn reset_bypass(&mut self) {
        self.clear_endpoint();
        if let Some(cache) = &mut self.bypass {
            cache.reset();
        }
    }

    #[cfg(test)]
    fn bypass_hits(&self) -> u64 {
        self.bypass.as_ref().map_or(0, |cache| cache.hits)
    }

    pub(super) fn can_modify_newton(&self, arenas: &Arenas, pure_transient: bool) -> bool {
        self.trial.is_none()
            && arenas.history_dependent.is_empty()
            // For large networks the saved Jacobian loads and refactor
            // justify a limiter checkpoint. A pure transient with state
            // requires explicit stateless-instance and time declarations.
            && (arenas.snapshot_devices.is_empty()
                || (pure_transient && arenas.replayable_limiters && self.devices.len() >= 512))
    }

    pub(super) fn save_chord_history(&mut self, arenas: &mut Arenas) -> Result<()> {
        arenas.save_history(&mut self.chord_history, self.workers)
    }

    pub(super) fn restore_chord_history(&self, arenas: &mut Arenas) -> Result<()> {
        arenas.restore(&self.chord_history)
    }

    pub(super) fn has_limit_correction(&self) -> bool {
        self.limit_correction
    }

    // The time-independent stamp declaration alone says nothing about
    // SAMPLE state writes. Require a fresh unlimited callback at this exact
    // point in this stage, with all twelve input and output states identical.
    fn stationary_history(&mut self, arenas: &mut Arenas) -> bool {
        let n = arenas.devices.len();
        if n == 0 || self.residual_history.len() != n {
            return false;
        }
        let outputs = &mut self.stationary.history;
        if outputs.is_empty() {
            if !arenas.devices.iter().all(|arena| {
                arena.num_states() == 12 && arena.stateless_instance() && !arena.has_accept()
            }) {
                return false;
            }
            arenas
                .save_history(outputs, self.workers)
                .expect("infallible arena snapshot");
        }
        // Refresh and compare on the same worker. One job per lane keeps
        // even a large bank within the scheduler's inline storage.
        let workers = workers_for(self.workers, n, JOB);
        let size = n.div_ceil(workers);
        let jobs = arenas
            .devices
            .chunks_mut(size)
            .zip(self.residual_history.chunks(size))
            .zip(outputs.chunks_mut(size))
            .enumerate();
        let stationary = AtomicBool::new(true);
        parallel_jobs(jobs, workers, |(chunk, ((devices, inputs), outputs))| {
            for (j, ((arena, (id, input)), (out_id, output))) in
                devices.iter().zip(inputs).zip(outputs).enumerate()
            {
                arena.snapshot_states_into(output);
                if *id != chunk * size + j
                    || *out_id != *id
                    || !same_limiter_states(input.state_values(), output.state_values())
                {
                    stationary.store(false, std::sync::atomic::Ordering::Relaxed);
                    break;
                }
            }
            Ok(())
        })
        .expect("infallible arena snapshot refresh");
        stationary.into_inner()
    }

    // Also reset the permanent zero at the end of the CSC. Residual and
    // folded passes have no separate JQ to publish, but the cached probe
    // can still read these slots when seeding its linear system.
    fn clear_jq(&mut self) {
        self.jq_csc.fill(0.);
        for (_, value) in self.jq.entries_mut() {
            *value = 0.;
        }
        self.jq_dirty = false;
    }

    pub(super) fn clear_stale_jq(&mut self) {
        if self.jq_dirty {
            self.clear_jq();
        }
    }

    pub(super) fn begin_cached_jacobian(
        &mut self,
        t: f64,
        x: &[f64],
        gmin: f64,
        arenas: &mut Arenas,
    ) -> Result<()> {
        self.clear_stale_jq();
        let keep = self.bypass.is_none()
            && self.trial.is_none()
            && !self.has_jacobian
            && !self.sample_affine
            && !self.limited
            && self.sample_stage == arenas.stage.get()
            && self.same_sample(t, x, Analysis::Tran, gmin, arenas)
            && self.stationary_history(arenas);
        // The probe can overlay passive G + kC directly on the CSC.
        self.jr_unowned_dirty = true;
        self.linear.invalidate();
        // A shared pool must retire every previous generation even if
        // every device in this workspace happens to hit the cache.
        arenas.invalidate()?;
        self.generation = None;
        self.reset_bypass();
        self.stationary.generation = keep.then_some(arenas.generation);
        if keep {
            self.stationary.f.clone_from(&self.f);
            self.stationary.q.clone_from(&self.q);
            self.stationary.bound = self.bound_step;
        }
        Ok(())
    }

    pub(super) fn reuse_newton_residual(
        &mut self,
        t: f64,
        x: &[f64],
        y: &[f64],
        gmin: f64,
        arenas: &mut Arenas,
    ) -> bool {
        let witness = self.stationary.generation.take();
        if self.limited || !same_state(x, y) || self.has_limit_correction() {
            return false;
        }
        if !self.full_newton_residual(arenas) {
            if witness != Some(arenas.generation)
                || self.sample_stage != arenas.stage.get()
                || self.time.to_bits() != t.to_bits()
                || self.gmin.to_bits() != gmin.to_bits()
                || !same_state(&self.x, x)
                || !self.stationary_history(arenas)
            {
                return false;
            }
            // Reuse the proven SAMPLE itself, never the limited stamp.
            self.f.copy_from_slice(&self.stationary.f);
            self.q.copy_from_slice(&self.stationary.q);
            self.bound_step = self.stationary.bound;
        }
        // The direct solver may have folded linear terms and k*JQ into
        // JR. Publish only F, Q, local charges, scales and the step bound.
        self.has_jacobian = false;
        self.record_sample(t, y, Analysis::Tran, gmin, arenas);
        true
    }

    fn record_sample(&mut self, t: f64, x: &[f64], analysis: Analysis, gmin: f64, arenas: &Arenas) {
        self.generation = Some(arenas.generation);
        self.sample_stage = arenas.stage.get();
        self.endpoint_generation = None;
        self.x.copy_from_slice(x);
        self.time = t;
        self.analysis = analysis;
        self.gmin = gmin;
    }

    fn same_sample(
        &self,
        t: f64,
        x: &[f64],
        analysis: Analysis,
        gmin: f64,
        arenas: &Arenas,
    ) -> bool {
        self.generation == Some(arenas.generation)
            && self.analysis == analysis
            && self.time.to_bits() == t.to_bits()
            && self.gmin.to_bits() == gmin.to_bits()
            && same_state(&self.x, x)
    }

    // A private callback can advance its history even on an unlimited
    // residual. Re-evaluating the accepted endpoint needs the inputs to
    // that callback. Never rewind across a different sample or arena write.
    pub(super) fn restore_dc_inputs(&self, t: f64, x: &[f64], gmin: f64) -> Result<()> {
        let mut arenas = self.pool.lock().unwrap();
        if !arenas.history_dependent.is_empty()
            && self.same_sample(t, x, Analysis::Dc, gmin, &arenas)
        {
            arenas.restore(&self.residual_history)?;
        }
        Ok(())
    }

    // The unlimited balance check owns the flow, while q and local_charge
    // remain in this workspace. Validate and capture under one arena lock.
    pub(super) fn sample_endpoint(
        &mut self,
        t: f64,
        x: &[f64],
        gmin: f64,
        verified: Option<u64>,
        stateful: bool,
    ) -> Result<(bool, Option<NativeImage>)> {
        let pool = self.pool.clone();
        let mut arenas = pool.lock().unwrap();
        arenas.workers = self.workers;
        let same = self.same_sample(t, x, Analysis::Tran, gmin, &arenas);
        let current = same
            && verified == Some(arenas.generation)
            && !self.limited
            && !((self.certify() || self.clocked_charge) && self.sample_affine);
        if !current {
            // An unverified residual cannot become a hit in eval_stamp. Replay
            // its inputs so rechecking a stateful device advances it only once.
            if same {
                if !self.has_jacobian {
                    arenas.restore(&self.residual_history)?;
                }
                self.generation = None;
            }
            self.eval_stamp(
                t,
                x,
                EvalMode::SAMPLE,
                gmin,
                false,
                &mut arenas,
                StampForm::EndpointReplay,
            )?;
        }
        self.endpoint_generation = if stateful { self.generation } else { None };
        if let Some(cache) = &mut self.bypass {
            cache.checked_unlimited = false;
        }
        if let Some(shadow) = &mut arenas.shadow {
            shadow.capture(t, x, &self.local_charge);
        }
        Ok((current, stateful.then(|| arenas.native_snapshot())))
    }
    pub(super) fn capacitance(&mut self) -> Matrix {
        debug_assert!(!self.affine_stamp);
        self.clear_stale_jq();
        let mut matrix = self.jq.clone();
        for (e, v) in matrix.entries_mut().iter_mut().zip(&self.linear_charge) {
            e.1 += v;
        }
        matrix
    }
    pub(super) fn jacobian_at_csr_slot(&self, csr_slot: usize) -> f64 {
        self.jr[self.resist_csc[csr_slot]]
    }

    // OpenVAF changes the private idt row from Q = x to the algebraic
    // constraint F = x - ic, Q = ic while reset is asserted. Check the
    // tangent as well: a stopped ramp can also have x = Q and F = 0.
    pub(super) fn integral_clamped(&self, i: usize, x: f64) -> bool {
        let slot = self.jq.slot(i, i);
        self.has_jacobian
            && !self.combined_jacobian
            && self.f[i] == x - self.q[i]
            && self.jacobian_at_csr_slot(self.jq_slots[slot].2) == 1.
            && (self.jq_dirty || self.jq_csc[self.charge_csc[slot]] == 0.)
    }
    pub(super) fn defect_sample(
        &mut self,
        t: f64,
        x: &[f64],
        gmin: f64,
        support: &[bool],
        f: &mut [f64],
        q: &mut [f64],
    ) -> Result<()> {
        let mut pool = self.pool.lock().unwrap();
        pool.invalidate()?;
        for (d, arena) in self.devices.iter_mut().zip(&mut pool.devices) {
            if !d
                .slots
                .charge_rows
                .iter()
                .any(|row| support.get(row.0) == Some(&true))
            {
                continue;
            }
            for (local, &i) in d.local.iter_mut().zip(d.slots.rows.iter()) {
                *local = x[i];
            }
            let out = arena
                .eval_dae_with_gmin(&d.local, t, abi::ANALYSIS_TRAN, gmin, false)
                .map_err(native_error)?;
            for ((row, &flow), &charge) in d.slots.charge_rows.iter().zip(out.f).zip(out.q) {
                if support.get(row.0) == Some(&true) {
                    f[row.0] += flow;
                    q[row.0] += charge;
                }
            }
        }
        Ok(())
    }

    pub(super) fn changed_columns(&self) -> Option<&[usize]> {
        // Only TRAL partitions the Jacobian into active and frozen columns.
        self.trial.as_ref().map(|_| self.active_columns.as_slice())
    }

    // mx can also probe freshly stamped Berkeley devices. The solver
    // separately rejects any wake between factorization and this probe.
    pub(super) fn can_probe_reduced(&self, scratch: &ReducedScratch) -> bool {
        self.can_check_chord()
            || (scratch.probe_key.is_some()
                && self
                    .trial
                    .as_ref()
                    .is_some_and(|t| t.config.rho_v == crate::tral::MX_RADIUS)
                && self
                    .devices
                    .iter()
                    .zip(&scratch.physical.devices)
                    .all(|(d, s)| d.latency != Latency::Active || s.probe.is_some()))
    }

    // Ordinary chords require a fresh stamp for newly active writers
    // outside cooldown. Only can_probe_reduced admits a local tangent.
    pub(super) fn can_check_chord(&self) -> bool {
        let Some(trial) = &self.trial else {
            return true;
        };
        self.active_columns.is_empty()
            || (self.tral_reduced_newton
                && trial
                    .image
                    .as_ref()
                    .and_then(|image| image.cooldown_until.as_ref())
                    .is_some_and(|until| {
                        self.devices
                            .iter()
                            .zip(until.iter())
                            .all(|(d, &end)| d.latency != Latency::Active || trial.step <= end)
                    }))
    }

    #[allow(clippy::too_many_arguments)]
    fn select_latent(
        &mut self,
        t: f64,
        x: &[f64],
        mode: EvalMode,
        gmin: f64,
        affine_stamp: bool,
        exact: bool,
        arenas: &mut Arenas,
        reduced: Option<(&ReducedDevicePlan, &ReducedStep<'_>)>,
        refresh: bool,
    ) -> Result<Option<f64>> {
        let trial = self.trial.as_mut().unwrap();
        // Midpoint and embedded stages can change k within the same trial.
        // Full Newton already has its trial radius and no packed plan.
        let calibrate = reduced
            .map(|(_, step)| step.k)
            .filter(|k| self.calibrated_k != Some(k.to_bits()));
        let tolerances = self.tral_tolerances;
        let rho_v = trial.config.rho_v;
        let n = self.devices.len();
        let new_time = trial.checked_time_bits != Some(t.to_bits());
        let image = trial.image.as_ref();
        let workers = workers_for(self.workers, n, LATENT_DEVICES);
        self.selection
            .resize_with(n.div_ceil(LATENT_DEVICES), Selection::default);
        let mut devices = self.devices.as_mut_slice();
        let mut native = arenas.devices.as_mut_slice();
        let mut stats = self.arena_stats.as_mut_slice();
        let mut first = 0;
        let mut used = 0;
        let jobs = self.selection.iter_mut().map_while(|part| {
            if devices.is_empty() {
                return None;
            }
            // Never split a run that could share a time probe, even when
            // the first member wakes. Probe counts are visible in checkpoints.
            let mut len = LATENT_DEVICES.min(devices.len());
            if let Some(image) = image.filter(|_| new_time) {
                while len < devices.len()
                    && devices[len].check_time
                    && devices[len].same_as_previous
                    && devices[len].latency != Latency::Active
                    && devices[len - 1].latency != Latency::Active
                    && same_bias(
                        image.anchors[first + len - 1].as_ref().unwrap(),
                        image.anchors[first + len].as_ref().unwrap(),
                    )
                {
                    len += 1;
                }
            }
            let (devs, tail) = std::mem::take(&mut devices).split_at_mut(len);
            devices = tail;
            let (pool, tail) = std::mem::take(&mut native).split_at_mut(len);
            native = tail;
            let (counts, tail) = std::mem::take(&mut stats).split_at_mut(len);
            stats = tail;
            let start = first;
            first += len;
            used += 1;
            // A lane stops after its first error. Reset queued parts here
            // so skipped jobs cannot replay work from an earlier selection.
            part.stats = TralStats::default();
            part.invalidated = false;
            Some((start, devs, pool, counts, part))
        });
        let retain_sample = self.tral_reduced_newton && !mode.limit && !mode.init;
        let result = parallel_jobs(jobs, workers, |(start, devs, pool, counts, part)| {
            part.columns.clear();
            part.displaced.clear();
            part.bound = f64::INFINITY;
            let mut mapped = Vec::new();
            let mut block_x = [0.; DENSE_MAX];
            let mut checked: Option<(&Anchor, zams_osdi::InstanceEvalOutput<'_>)> = None;
            for (j, ((d, arena), count)) in devs.iter_mut().zip(pool).zip(counts).enumerate() {
                d.retain_sample = retain_sample;
                if d.latency == Latency::Active {
                    checked = None;
                } else {
                    let anchor = image.unwrap().anchors[start + j].as_ref().unwrap();
                    if let Some(k) = calibrate {
                        d.radius = anchor.calibrated_radius(rho_v, tolerances, k);
                    }
                    let mut inside =
                        mode.analysis == Analysis::Tran && !mode.init && anchor.gmin == gmin;
                    let scatter = if inside && d.check_time && new_time {
                        // At zero bias only a slope may change. Validate each
                        // complete stamp even when parallel copies share a probe.
                        if !d.same_as_previous
                            || !checked
                                .as_ref()
                                .is_some_and(|(prev, _)| same_bias(prev, anchor))
                        {
                            for (v, row) in d.local.iter_mut().zip(&anchor.rows) {
                                *v = row[0];
                            }
                            d.limiter_bias = None;
                            let out = arena
                                .eval_dae_with_gmin(&d.local, t, abi::ANALYSIS_TRAN, gmin, true)
                                .map_err(native_error)?;
                            count.active_evals += 1;
                            part.stats.active_evals += 1;
                            checked = Some((anchor, out));
                        }
                        let (_, out) = checked.as_ref().unwrap();
                        inside = anchor.matches_stamp(&d.slots.static_slots, out);
                        out.scatter
                    } else {
                        checked = None;
                        arena.scatter()
                    };
                    // Selection precedes the evaluation gather. Read only
                    // this latent device's block, in its original row order.
                    let (x, rows) = if let Some((plan, step)) = reduced {
                        match &plan.devices[start + j] {
                            OsdiBoundaryOwnership::ClassA { red_rows, .. } => {
                                mapped.clear();
                                mapped.extend(red_rows.iter().map(|&r| r as usize));
                                (x, &mapped[..])
                            }
                            OsdiBoundaryOwnership::ClassB {
                                block_id,
                                local_rows,
                            } => {
                                let private = step.private[*block_id].as_ref().unwrap().x;
                                let (interior, boundary) = block_x.split_at_mut(private.len());
                                interior.copy_from_slice(private);
                                for (v, &row) in
                                    boundary.iter_mut().zip(&plan.boundaries[*block_id])
                                {
                                    *v = x[row as usize];
                                }
                                (&block_x[..], &local_rows[..])
                            }
                            OsdiBoundaryOwnership::ClassC => unreachable!(),
                        }
                    } else {
                        (x, &d.slots.rows[..])
                    };
                    if inside
                        && anchor.in_region(
                            x,
                            rows,
                            &scatter.local_is_flow,
                            &mut d.local,
                            !affine_stamp && (!exact || d.local_wake),
                            d.radius,
                        )
                    {
                        d.used_anchor |= !exact;
                        if exact {
                            part.stats.certify_evals += 1;
                        } else {
                            if let Some(h) = anchor.bound {
                                part.bound = part.bound.min(h);
                            }
                            // A displaced expanded SAMPLE is served by a
                            // native residual. Keep the affine contribution
                            // for rounding, but don't report an affine hit
                            // that would request another endpoint callback.
                            if refresh
                                && EndpointRefresh::displaced(image.unwrap(), start + j, rows, x)
                            {
                                part.displaced.push(start + j);
                            } else {
                                count.latent_hits += 1;
                                part.stats.latent_hits += 1;
                            }
                            continue;
                        }
                    } else {
                        d.wake(&mut part.stats);
                        part.invalidated = true;
                    }
                }
                count.active_evals += 1;
                part.stats.active_evals += 1;
                if d.latency == Latency::Active {
                    part.columns.extend_from_slice(&d.slots.columns);
                }
            }
            Ok(())
        });
        // Arena counters and wakes are already committed, including in a
        // partially completed job. Publish the selection only on success.
        for part in &self.selection[..used] {
            if part.invalidated {
                self.baseline.valid = false;
                self.locked_trial = None;
            }
            self.tral_stats.total_device_evals += part.stats.active_evals + part.stats.latent_hits;
            self.tral_stats.active_evals += part.stats.active_evals;
            self.tral_stats.latent_hits += part.stats.latent_hits;
            self.tral_stats.certify_evals += part.stats.certify_evals;
            self.tral_stats.wake_events += part.stats.wake_events;
        }
        result?;
        if let Some(k) = calibrate {
            self.calibrated_k = Some(k.to_bits());
            self.tral_reduced_newton = true;
        }
        trial.checked_time_bits = Some(t.to_bits());
        for j in self.active_columns.drain(..) {
            self.marked_columns[j] = false;
        }
        let mut bound = f64::INFINITY;
        let mut latent = false;
        for part in &self.selection[..used] {
            bound = bound.min(part.bound);
            latent |= part.stats.latent_hits != 0 || !part.displaced.is_empty();
            if refresh {
                self.displaced.extend_from_slice(&part.displaced);
            }
            for &j in &part.columns {
                if !self.marked_columns[j] {
                    self.marked_columns[j] = true;
                    self.active_columns.push(j);
                }
            }
        }
        Ok(latent.then_some(bound))
    }
    // The expanded residual already contains every affine stamp. Evaluate
    // only displaced survivors, without waking them or replacing anchors.
    fn refresh_displaced(
        &mut self,
        arenas: &mut Arenas,
        t: f64,
        x: &[f64],
        gmin: f64,
    ) -> Result<()> {
        let colors = self.plan.colors.as_ref();
        // Small layouts have no colored voltage stream. Use the expanded
        // rows here, never the packed boundary/private Newton coordinates.
        let ids = &self.displaced;
        if colors.is_none() && self.plan.small_bindings.get().is_none() {
            let mut small = Vec::new();
            let mut offset = 0;
            for slots in &self.plan.devices {
                let rows = slots
                    .rows
                    .iter()
                    .map(|&r| u32::try_from(r))
                    .collect::<std::result::Result<Vec<_>, _>>()
                    .map_err(|_| error("invalid latent endpoint binding"))?;
                small.push((offset, rows));
                offset += slots.rows.len();
            }
            self.plan.small_bindings.get_or_init(|| small);
        }
        let small = self.plan.small_bindings.get();
        let binding = |i: usize| match colors {
            Some(colors) => colors.endpoint_binding(i),
            None => {
                let (start, rows) = &small.unwrap()[i];
                (*start, rows.as_slice())
            }
        };
        let mut outputs = std::mem::take(&mut self.outputs);
        outputs.resize_with(ids.len(), || None);
        let chunks = ids
            .chunks(scatter::EVAL_DEVICES)
            .zip(outputs.chunks_mut(scatter::EVAL_DEVICES));
        let jobs = arena_jobs(&mut arenas.devices, chunks, |(ids, _)| *ids.last().unwrap());
        let workers = eval_workers(self.workers, ids.len());
        let result = parallel_indexed_jobs(jobs, workers, |_, (mut start, batch, (ids, dst))| {
            let mut arenas = batch.iter_mut();
            // Number the selected lanes densely, even across tile boundaries.
            let lanes = ids.iter().enumerate().map(|(j, &i)| {
                let arena = arenas.nth(i - start).unwrap();
                start = i + 1;
                (j, arena)
            });
            OsdiArena::eval_mapped_batch_indexed(
                lanes,
                x,
                |j| binding(ids[j]).1,
                t,
                abi::ANALYSIS_TRAN,
                gmin,
                if self.fast_residual {
                    MappedStamp::FastResidual
                } else {
                    MappedStamp::Residual.into()
                },
                |j, out| dst[j] = Some((out.f, out.q, out.limited, out.bound_step)),
            )
            .map_err(native_error)
        });
        for (&i, output) in ids.iter().zip(outputs.drain(..)) {
            let Some((f, q, limited, bound)) = output else {
                continue;
            };
            self.arena_stats[i].active_evals += 1;
            self.tral_stats.active_evals += 1;
            self.tral_stats.total_device_evals += 1;
            self.limited |= limited;
            if let Some(h) = bound {
                self.bound_step = self.bound_step.min(h);
            }
            let (start, rows) = binding(i);
            if self.devices[i].has_limiter {
                self.devices[i].limiter_bias = Some(rows.iter().map(|&r| x[r as usize]).collect());
            }
            let pairs = &mut self.devices[i].affine;
            for (j, &row) in rows.iter().enumerate() {
                let r = row as usize;
                pairs[j] = [f[j], q[j]];
                self.local_charge[start + j] = q[j];
                // Single writers are complete here. Shared rows are rebuilt
                // below, never patched by subtracting a rounded affine sum.
                self.f[r] = 0. + f[j];
                self.current_scale[r] = f[j].abs();
                self.q[r] = 0. + q[j];
            }
        }
        self.outputs = outputs.into_iter().map(|_| None).collect();
        result
    }

    #[cfg(test)]
    pub(super) fn endpoint_pair(&self, i: usize, j: usize) -> [f64; 2] {
        self.devices[i].affine[j]
    }

    // Both full and reduced Newton passes share the stage key. An unlimited
    // endpoint followed by another iteration indicates a declined KCL check.
    fn begin_bypass(
        &mut self,
        arenas: &mut Arenas,
        t: f64,
        mode: EvalMode,
        need_jacobian: bool,
        form: StampForm,
    ) -> Result<Option<BypassPolicy>> {
        let stage = arenas.stage.get();
        let mut policy = None;
        if let Some(cache) = self.bypass.as_mut() {
            // Consume the key before callbacks. Discard partial writes on
            // the next pass if an error prevents publishing a new key.
            let last = cache.last.take();
            if last.is_none() {
                for slot in &mut cache.slots {
                    slot.valid = false;
                }
            }
            let same_stage = last == Some((stage, t.to_bits()));
            if !same_stage {
                cache.same_stage_declines = 0;
            }
            let declined = same_stage && mode.limit && cache.checked_unlimited;
            let mut force_refresh = false;
            if declined {
                self.generation = None;
                arenas.restore(&self.residual_history)?;
                cache.same_stage_declines = cache.same_stage_declines.saturating_add(1);
                let mut invalidated = false;
                for slot in &mut cache.slots {
                    // A replayed stationary sample left the limiter untouched.
                    if slot.displaced_hit || slot.stateful_hit {
                        invalidated |= slot.valid;
                        slot.valid = false;
                        slot.displaced_hit = false;
                        slot.stateful_hit = false;
                    }
                }
                // If nothing changed or a selective wake already failed,
                // give Newton a fresh stamp for this pass.
                force_refresh = !invalidated || cache.same_stage_declines >= 2;
                if cache.checking != 0 {
                    self.tral_stats.wake_events += cache.checking;
                    self.tral_stats.defect_wakes += 1;
                }
            }
            // The next stage may use a clean tangent even at iteration zero.
            if last.is_some() && !mode.init && !force_refresh {
                policy = match form {
                    StampForm::Standalone => (same_stage && mode.limit && need_jacobian).then_some(
                        BypassPolicy::Standalone {
                            radius: cache.standalone_radius,
                        },
                    ),
                    _ => Some(BypassPolicy::Transient),
                };
            }
            cache.checked_unlimited = !mode.limit && !mode.init;
            cache.checking = if same_stage && cache.checked_unlimited {
                cache.hits
            } else {
                0
            };
        }
        Ok(policy)
    }

    pub(super) fn eval_locked(
        &mut self,
        t: f64,
        x: &[f64],
        mode: EvalMode,
        gmin: f64,
        need_jacobian: bool,
        arenas: &mut Arenas,
    ) -> Result<()> {
        self.eval_stamp(t, x, mode, gmin, need_jacobian, arenas, StampForm::Absolute)
    }
    #[allow(clippy::too_many_arguments)]
    pub(super) fn eval_stamp(
        &mut self,
        t: f64,
        x: &[f64],
        mode: EvalMode,
        gmin: f64,
        need_jacobian: bool,
        arenas: &mut Arenas,
        form: StampForm,
    ) -> Result<()> {
        arenas.workers = self.workers;
        arenas.observe_bias(mode.analysis, gmin);
        self.stationary.generation = None;
        self.endpoint_generation = None;
        let stage = arenas.stage.get();
        let seeded = need_jacobian && matches!(form, StampForm::SeededDelta(_));
        if seeded {
            self.jr_unowned_dirty = true;
        } else if need_jacobian {
            self.linear.invalidate();
        }
        let form = match form {
            StampForm::SeededDelta(k) => StampForm::TransientDelta(k),
            other => other,
        };
        let delta = matches!(form, StampForm::Delta | StampForm::TransientDelta(_));
        // Reduced balance refreshes displaced affine hits with native F,Q.
        // If the stage cannot publish a generation, replay that native law
        // for both assembled charge and local LTE history without waking it.
        // Clocked noise also needs a native endpoint. Keep affine Newton
        // stamps and anchors between samples, just as on reduced replay.
        let endpoint_replay = matches!(form, StampForm::EndpointReplay)
            && (self.tral_reduced_newton || (self.clocked_charge && self.has_latent()));
        // Re-entering Newton in the same stage after an absolute Taylor
        // SAMPLE means reduced_balance declined it. Its retry must use
        // native F,Q on every lane, including stationary and latent ones.
        let retry = matches!(form, StampForm::Absolute | StampForm::Split)
            && arenas.taylor_sample_stage == Some(arenas.stage.get());
        let exact = (self.certify() || endpoint_replay || retry) && !need_jacobian;
        let bypass =
            self.bypass.is_some() && self.trial.is_none() && mode.analysis == Analysis::Tran;
        if mode.analysis != Analysis::Tran {
            self.reset_bypass();
        }
        let policy = if bypass {
            self.begin_bypass(arenas, t, mode, need_jacobian, form)?
        } else {
            None
        };
        let flags = stamp_flags(
            mode,
            arenas.bsim4_preset,
            arenas.exact(exact || endpoint_replay),
            retry || self.vx.as_ref().is_some_and(|bank| bank.retry),
        );
        let refresh_jq = self.jq_dirty && flags & abi::ANALYSIS_STATIC == 0;
        if !mode.limit
            && !mode.init
            && !self.limited
            && self.same_sample(t, x, mode.analysis, gmin, arenas)
        {
            let stale = (exact && self.sample_affine) || (need_jacobian && refresh_jq);
            if !seeded && !bypass && !stale && (!need_jacobian || self.has_jacobian) {
                return Ok(());
            }
            // A Jacobian upgrade replaces the residual callback at this point.
            // Replay its input history so the device advances exactly once.
            if !self.has_jacobian {
                arenas.restore(&self.residual_history)?;
            }
        }
        let eval = crate::profiling::Stage::Eval.enter();
        if eval.is_some() && mode.analysis == Analysis::Tran && t > 0. {
            arenas.transient_profile = true;
        }
        let start = Instant::now();
        let witness = !need_jacobian
            && !mode.init
            && !mode.limit
            && mode.analysis == Analysis::Tran
            && arenas.newton_at == Some((stage, t.to_bits(), gmin.to_bits()))
            && arenas
                .strict_revoked
                .as_ref()
                .is_some_and(|revoked| !revoked.load(std::sync::atomic::Ordering::Relaxed));
        // A reduced tangent already owns x0/F0/Q0. Its capture skips the
        // duplicate strict residual buffer, so only use that buffer when
        // the witness came from a strict stamp.
        let strict_witness = witness && arenas.tangent_at.is_none();
        let mut tangent_source = arenas
            .tangent_at
            .map_or(TangentSource::Newton, |s| s.source);
        // Only the absolute reduced endpoint goes through the KCL check and
        // exact retry below. Keep standalone partial replays stationary.
        if matches!(form, StampForm::Absolute) && tangent_source == TangentSource::PartialProbe {
            tangent_source = TangentSource::FrozenEndpoint;
        }
        let taylor = self.reduced_newton
            && witness
            && arenas.tangent_at.is_some()
            && !exact
            && !bypass
            && (matches!(form, StampForm::Absolute)
                || (matches!(form, StampForm::Standalone)
                    && tangent_source != TangentSource::FrozenEndpoint));
        arenas.invalidate()?;
        // A DC recovery lane can also certify its root with a full
        // Jacobian. Keep that sample's inputs for the independent audit.
        let replay_dc = mode.analysis == Analysis::Dc && !arenas.history_dependent.is_empty();
        if !mode.limit && (!need_jacobian || bypass || replay_dc) {
            arenas.save_history(&mut self.residual_history, self.workers)?;
        }
        // Use the same per-descriptor rounding in scalar and colored trials.
        let colored = self.colors.is_some();
        let combined = match form {
            StampForm::TransientDelta(k)
                if k != 0. && (colored || self.trial.is_some()) && mode.limit && need_jacobian =>
            {
                Some(k)
            }
            _ => None,
        };
        self.combined_jacobian = combined.is_some();
        let endpoint =
            !delta || (mode.analysis == Analysis::Tran && self.full_newton_residual(arenas));
        self.bound_step = f64::INFINITY;
        let incremental = !exact
            && self
                .trial
                .as_ref()
                .is_some_and(|s| s.config.enable_incremental_scatter);
        let affine_stamp = incremental
            && mode.limit
            && need_jacobian
            && !delta
            && !matches!(form, StampForm::Split);
        self.displaced.clear();
        self.refreshed_displaced = false;
        let refresh = self.tral_reduced_newton
            && matches!(form, StampForm::Absolute)
            && !need_jacobian
            && !exact
            && !mode.limit
            && !mode.init
            && mode.analysis == Analysis::Tran;
        let latent_bound = if self.trial.is_some() {
            if need_jacobian {
                self.tral_direct_tangent = matches!(form, StampForm::TransientDelta(_));
            }
            self.select_latent(t, x, mode, gmin, affine_stamp, exact, arenas, None, refresh)?
        } else {
            self.non_trial_passes += 1;
            self.tral_stats.total_device_evals += self.devices.len() as u64;
            self.tral_stats.active_evals += self.devices.len() as u64;
            None
        };
        let latent = latent_bound.is_some();
        // Only actual anchor substitutions can mask a planned first writer.
        // Certified residuals and all-active trials overwrite every owned slot.
        let fresh = colored && !latent;
        // A scalar or latent pass can write beyond the first-writer set.
        if !fresh {
            self.jr_unowned_dirty = true;
            self.current_scale.fill(0.);
            self.f.fill(0.);
            self.q.fill(0.);
        }
        // Only limited passes write corrections. A fresh limited pass
        // overwrites every owned slot, even after a partial callback failure.
        if self.limiter_dirty && !(fresh && mode.limit) {
            self.lr.fill(0.);
            self.lq.fill(0.);
            self.limit_correction = false;
        }
        self.limiter_dirty = mode.limit;
        let mut cache = self.bypass.as_mut().filter(|_| bypass);
        let mut slab = cache
            .as_mut()
            .map(|cache| BypassSlice::Tangent(cache.prepare(policy)));
        let mut hits = 0;
        let mut checked = 0;
        let affine_stamp = affine_stamp && latent;
        let trial = self.trial.as_ref();
        let incremental = incremental && latent;
        let jq = &mut self.jq_csc;
        // For a Newton stamp J*x - (f0 + J*(x-v0)) equals J*v0 - f0.
        // Candidate checks require exact flow and charge at the sampled bias.
        self.affine_stamp = affine_stamp;
        let rebuild = incremental && !self.baseline.valid && need_jacobian;
        if need_jacobian {
            if rebuild {
                self.baseline.clear(self.jr.len(), jq.len(), x.len());
            }
            if !fresh && !seeded {
                self.jr.fill(0.);
            }
        }
        let mut counter_pass = None;
        if flags & (abi::EVAL_BYPASS_AX | abi::EVAL_BYPASS_MX) != 0 {
            if self.colors.is_some() {
                counter_pass = Some(arenas.bsim4_pass(need_jacobian, eval.is_some()));
            } else {
                arenas.begin_bsim4_pass(need_jacobian, eval.is_some());
            }
        }
        self.limited = false;
        let mut charges = self.local_charge.as_mut_slice();
        let request = DeviceEvaluation {
            trial,
            latent,
            x,
            t,
            flags,
            gmin,
            mode: EvalMode {
                fast_residual: self.fast_residual && mode.analysis == Analysis::Tran,
                ..mode
            },
            need_jacobian,
            tangent_source,
            affine_stamp,
            combined,
        };
        let scatter_jq = request.scatter_jq();
        // Keep both layouts unpublished through every fallible callback and
        // reduction. A fresh scatter overwrites only the owned CSC slots.
        self.has_jacobian = false;
        if request.static_newton() || scatter_jq {
            self.jq_dirty = true;
        }
        if scatter_jq && (!fresh || refresh_jq) {
            jq.fill(0.);
        }
        // Retain the ordinary contiguous path for direct/combined stamps.
        // TRAL owns certification, affine rows and endpoint anchor capture.
        let capture = !bypass
            && !arenas.strict.is_empty()
            && !delta
            && trial.is_none()
            && need_jacobian
            && mode.limit
            && !mode.init
            && mode.analysis == Analysis::Tran;
        let replay =
            strict_witness && !bypass && !latent && !exact && trial.is_none_or(|s| t != s.end);
        let mut taylor_slots = None;
        if taylor {
            taylor_slots = Some(arenas.strict.as_mut_slice());
        } else if capture || replay {
            if capture && !colored {
                StrictDevice::begin_chunk(&mut arenas.strict, &arenas.devices);
            }
            slab = Some(BypassSlice::Strict(&mut arenas.strict));
        }
        let vx_sample = self.reduced_newton
            && !exact
            && trial.is_none()
            && !mode.init
            && !mode.limit
            && !need_jacobian
            && mode.analysis == Analysis::Tran
            && matches!(form, StampForm::Absolute | StampForm::EndpointReplay)
            && !arenas.exact_step
            && self.vx.as_ref().is_some_and(|bank| !bank.retry);
        if vx_sample {
            slab = self
                .vx
                .as_mut()
                .map(|bank| BypassSlice::Vx(&mut bank.lanes));
        }
        let corrections = scatter::Corrections::default();
        let mut buffers = scatter::Buffers {
            seeded,
            corrections: &corrections,
            flow: &mut self.f,
            lim: &mut self.lr,
            scale: &mut self.current_scale,
            charge: &mut self.q,
            qlim: &mut self.lq,
            jr: &mut self.jr,
            jq,
        };
        if let Some(workspace) = &mut self.colors {
            let colors = self.plan.colors.as_ref().unwrap();
            let workers = eval_workers(self.workers, self.devices.len());
            // Keep the flag dirty through the join, including partial writes
            // on error. Combined stamps can fold k*JQ into reactive-only JR
            // slots, so they cannot certify zeros for a later DC pass.
            let mut dirty = std::mem::replace(&mut self.jr_unowned_dirty, true);
            if need_jacobian && fresh && !seeded {
                if dirty || !matches!(mode.analysis, Analysis::Dc | Analysis::SourceStep(_)) {
                    colors.clear_unowned_jr(buffers.jr);
                }
                dirty = combined.is_some();
            }
            let result = colors.run(
                &mut self.devices,
                &mut arenas.devices,
                counter_pass.zip(arenas.bsim4_lanes.as_deref_mut()),
                workspace,
                slab.take(),
                taylor_slots,
                charges,
                buffers,
                workers,
                endpoint,
                &request,
            );
            // A failed pass can skip the private merge. Only the buffers
            // describe which previous or partial writes survived the join.
            if result.is_err() {
                self.limit_correction =
                    self.limiter_dirty && self.lr.iter().chain(&self.lq).any(|&v| v != 0.);
            }
            (self.limited, self.bound_step, hits, checked) = result?;
            self.jr_unowned_dirty = dirty;
        } else {
            // Scalar reference replays of a colored plan bind lazily.
            let flat = self
                .plan
                .flat
                .get_or_init(|| scatter::Flat::bind(&self.plan.devices));
            let direct = !endpoint && matches!(form, StampForm::TransientDelta(_)) && mode.limit;
            let mut scatter = |i: usize,
                               out: &zams_osdi::InstanceEvalOutput<'_>,
                               local: &mut [f64],
                               dst: &mut scatter::Buffers<'_>| {
                let _scatter = eval
                    .as_ref()
                    .and_then(|_| crate::profiling::Stage::Scatter.enter());
                self.limited |= out.limited;
                if let Some(h) = out.bound_step {
                    self.bound_step = self.bound_step.min(h);
                }

                flat.add(i, out, local, dst, &request, direct);
                // A later scalar callback may fail after these writes.
                self.limit_correction = dst.corrections.any();
            };
            if let Some(slots) = taylor_slots {
                for (i, ((arena, d), slot)) in arenas
                    .devices
                    .iter_mut()
                    .zip(&mut self.devices)
                    .zip(slots.iter_mut())
                    .enumerate()
                {
                    let (local, rest) = charges.split_at_mut(d.slots.rows.len());
                    charges = rest;
                    if request.apply_affine(i, d) {
                        continue;
                    }
                    if let Some((anchor, moved)) = request.taylor_sample(slot, arena, d) {
                        hits += 1;
                        checked += u64::from(moved);
                        scatter(i, &anchor.output(arena), local, &mut buffers);
                    } else if let Some(out) = request.evaluate(i, arena, d)? {
                        if trial.is_none() {
                            request.record_trial(d, None, &out);
                        }
                        scatter(i, &out, local, &mut buffers);
                    }
                }
            } else if let Some(order) = self.plan.colors.as_ref().filter(|_| trial.is_some()) {
                // Evaluate serially in netlist order, including error precedence.
                let mut outputs = Vec::with_capacity(self.devices.len());
                for (i, (arena, d)) in arenas.devices.iter_mut().zip(&mut self.devices).enumerate()
                {
                    outputs.push(request.evaluate(i, arena, d)?);
                }
                order.scalar_order(&mut buffers, &request, |range, local, dst| {
                    let mut local = &mut charges[local];
                    for i in range {
                        let d = &self.devices[i];
                        let (q, rest) = local.split_at_mut(d.slots.rows.len());
                        local = rest;
                        if let Some(out) = &outputs[i] {
                            scatter(i, out, q, dst);
                        }
                    }
                });
            } else {
                for (i, (arena, d)) in arenas.devices.iter_mut().zip(&mut self.devices).enumerate()
                {
                    let (local, rest) = charges.split_at_mut(d.slots.rows.len());
                    charges = rest;
                    if let Some(slab) = &mut slab {
                        let mut entry = slab.take(1);
                        if entry.matches(d, &request) {
                            hits += 1;
                            let out = entry.affine(d, arena, &request);
                            scatter(i, &out, local, &mut buffers);
                        } else {
                            let out = arena
                                .eval_dae_mapped(
                                    x,
                                    &d.slots.rows,
                                    t,
                                    flags,
                                    request.bias(),
                                    request.need_jacobian,
                                )
                                .map_err(native_error)?;
                            let (out, check) = entry.observe(d, &request, out);
                            checked += u64::from(check);
                            scatter(i, &out, local, &mut buffers);
                        }
                    } else if let Some(out) = request.evaluate(i, arena, d)? {
                        scatter(i, &out, local, &mut buffers);
                    }
                }
            }
        }
        self.limit_correction = corrections.any();
        if capture {
            arenas.record_newton(t, gmin);
        }
        self.tral_stats.active_evals -= hits;
        self.tral_stats.latent_hits += hits;
        if vx_sample {
            self.tral_stats.wake_events += checked;
        }
        if let Some(cache) = cache {
            if cache.checking != 0 {
                cache.checking = checked;
                self.tral_stats.certify_evals += checked;
            }
            if self.limited && !mode.limit {
                return Err(error("limited OSDI bypass endpoint"));
            }
            cache.last = Some((stage, t.to_bits()));
            cache.hits = hits;
        }
        if let Some(bound) = latent_bound {
            self.bound_step = self.bound_step.min(bound);
            let image = trial.unwrap().image.as_ref().unwrap();
            let workers = workers_for(self.workers, self.devices.len(), LATENT_DEVICES);
            if !affine_stamp {
                let plan = self.plan.latent.get_or_init(|| {
                    LatentPlan::new(&self.devices, self.f.len(), self.jr.len(), jq.len())
                });
                plan.add_rows(
                    &self.devices,
                    workers,
                    &mut self.f,
                    &mut self.current_scale,
                    &mut self.q,
                    &mut self.local_charge,
                )?;
                if need_jacobian && !incremental {
                    let charge = if !scatter_jq {
                        &mut [][..]
                    } else {
                        &mut jq[..]
                    };
                    plan.add_terms(
                        &self.devices,
                        image,
                        workers,
                        combined,
                        &mut self.jr,
                        charge,
                    )?;
                }
            }
            if rebuild {
                // Baseline::add also owns the private affine intercepts.
                for (d, anchor) in self.devices.iter().zip(image.anchors.iter()) {
                    if request.use_affine(d) {
                        self.baseline.add(
                            anchor.as_ref().unwrap(),
                            &d.slots.rows,
                            &d.slots.charge_rows,
                        );
                    }
                }
                self.baseline.valid = true;
            }
            if incremental && need_jacobian && !affine_stamp {
                // Keep the reusable baseline split across changes of k.
                let charge = if !scatter_jq {
                    &mut [][..]
                } else {
                    &mut jq[..]
                };
                let resist = if seeded {
                    fused::add_baseline(
                        &mut self.jr,
                        &self.plan.touched,
                        &self.baseline,
                        &self.charge_at_resist,
                        combined,
                    );
                    &mut [][..]
                } else {
                    &mut self.jr[..]
                };
                let resist = resist
                    .chunks_mut(CHUNK_CSC)
                    .enumerate()
                    .map(|(i, dst)| (false, i, dst));
                let charge = charge
                    .chunks_mut(CHUNK_CSC)
                    .enumerate()
                    .map(|(i, dst)| (true, i, dst));
                parallel_jobs(resist.chain(charge), workers, |(reactive, chunk, dst)| {
                    let start = chunk * CHUNK_CSC;
                    if let Some(k) = combined {
                        for ((v, &g), &slot) in dst
                            .iter_mut()
                            .zip(&self.baseline.jr[start..])
                            .zip(&self.charge_at_resist[start..])
                        {
                            *v += g + k * self.baseline.jq[slot];
                        }
                    } else {
                        let base = if reactive {
                            &self.baseline.jq
                        } else {
                            &self.baseline.jr
                        };
                        for (v, b) in dst.iter_mut().zip(&base[start..]) {
                            *v += b;
                        }
                    }
                    Ok(())
                })?;
            }
        }
        if scatter_jq && (!delta || refresh_jq) {
            for (e, &s) in self.jq.entries_mut().iter_mut().zip(&self.charge_csc) {
                e.1 = jq[s];
            }
        }
        if taylor {
            // The second count excludes exact (zero-motion) strict replays.
            Self::profile_bypass(&mut self.bypass_profile, checked, 0);
            if checked != 0 && matches!(form, StampForm::Absolute) {
                arenas.taylor_sample_stage = Some(stage);
            }
        }
        if !self.displaced.is_empty() {
            self.arena_stats
                .resize(self.devices.len(), TralArenaStats::default());
            self.refresh_displaced(arenas, t, x, gmin)?;
            self.refreshed_displaced = true;
        }
        // Even stationary anchors can cancel active writers on shared
        // rails. Undo the grouping by latency for every reduced SAMPLE.
        // Probe endpoints keep the native SAMPLE's original summation order.
        if (self.tral_reduced_newton
            || (taylor && matches!(tangent_source, TangentSource::Newton | TangentSource::Probe)))
            && !need_jacobian
            && !mode.limit
            && !mode.init
            && mode.analysis == Analysis::Tran
        {
            let plan = self.plan.endpoint.get_or_init(|| {
                EndpointRefresh::new(self.f.len(), self.plan.devices.iter().map(|d| &d.rows[..]))
            });
            plan.sum_shared(&mut self.f, &mut self.current_scale, &mut self.q, |i, j| {
                self.devices[i].affine[j]
            });
        }
        self.eval_time += start.elapsed();
        if need_jacobian {
            self.newton_evals += 1;
        } else {
            self.residual_evals += 1;
        }
        if scatter_jq {
            self.jq_dirty = false;
        } else if refresh_jq {
            // Residual and folded loads leave the preceding static zero JQ.
            self.clear_jq();
        }
        self.has_jacobian = need_jacobian;
        if seeded
            || mode.limit
            || mode.init
            || (taylor && matches!(form, StampForm::Standalone) && checked != 0)
        {
            self.generation = None;
        } else {
            self.sample_affine = !exact && self.has_latent();
            self.record_sample(t, x, mode.analysis, gmin, arenas);
        }
        Ok(())
    }
    /// Assemble the transient RHS. A full cached probe also needs a fresh
    /// linear image in its cleared CSC buffer before overlaying device slots.
    pub(super) fn delta_system<const JACOBIAN: bool>(
        &mut self,
        rhs: &mut [f64],
        plan: &LinearDeltaPlan,
        base: &[(usize, f64)],
        charge: &ChargeModel,
        x: &[f64],
        (k, history): (f64, &[f64]),
    ) -> Result<()> {
        if JACOBIAN {
            self.jr_unowned_dirty = true;
            self.linear.invalidate();
            plan.jac.build(&mut self.jr, base, k);
            plan.jac.add_deferred_charge(&mut self.jr, k);
            if k != 0. && !self.combined_jacobian {
                self.clear_stale_jq();
                for (v, &slot) in self.jr.iter_mut().zip(&self.charge_at_resist) {
                    *v += k * self.jq_csc[slot];
                }
            }
        }
        // Each job owns disjoint rows. Always rebuild the history-dependent RHS.
        let accumulate = |index: usize, values: &mut [f64]| {
            let start = index * CHUNK_ROWS;
            let end = start + values.len();
            let rows = &plan.rows[index];
            rows.resist.subtract(base, x, values);

            // Stream independent rows between the two sparse subtractions.
            // Keep even zero limiter terms and omit missing history entirely
            // so each row retains its original rounding and signed zeros.
            let f = &self.f[start..end];
            let lr = &self.lr[start..end];
            let q = &self.q[start..end];
            let lq = &self.lq[start..end];
            if rows.charge.is_empty() {
                for i in 0..values.len() {
                    values[i] += lr[i] - f[i];
                    values[i] += k * (lq[i] - q[i]);
                }
            } else {
                for i in 0..values.len() {
                    values[i] += lr[i] - f[i];
                }
                for &row in &rows.charge {
                    charge.subtract_linear(row, x, k, &mut values[row - start]);
                }
                for i in 0..values.len() {
                    values[i] += k * (lq[i] - q[i]);
                }
            }
            for (b, h) in values
                .iter_mut()
                .zip(history.get(start..).unwrap_or_default())
            {
                *b += h;
            }
        };
        let rows = rhs.chunks_mut(CHUNK_ROWS).enumerate();
        let workers = workers_for(self.workers, self.f.len(), CHUNK_ROWS);
        parallel_jobs(rows, workers, |(index, values)| {
            accumulate(index, values);
            Ok(())
        })
    }

    // Let each native descriptor add directly to the running CSR value.
    // Adding a device subtotal here would round shared coordinates differently.
    pub(super) fn seed_csr(&mut self, entries: &[(usize, f64)]) {
        self.jr_unowned_dirty = true;
        self.linear.invalidate();
        for (&(_, value), &dst) in entries.iter().zip(&self.resist_csc) {
            self.jr[dst] = value;
        }
    }

    fn resist_rhs(&mut self, rhs: &mut [f64]) {
        // A CSR stamp does not leave factors for the voltage defect check.
        self.tral_direct_tangent = false;
        for (i, b) in rhs.iter_mut().enumerate() {
            *b += self.lr[i] - self.f[i];
        }
    }

    pub(super) fn resist_seeded(&mut self, a: &mut Matrix, rhs: &mut [f64]) {
        self.resist_rhs(rhs);
        for (entry, &s) in a.entries_mut().iter_mut().zip(&self.resist_csc) {
            entry.1 = self.jr[s];
        }
    }

    pub(super) fn resist(&mut self, a: &mut Matrix, rhs: &mut [f64], x: Option<&[f64]>) {
        self.resist_rhs(rhs);
        if let Some(x) = x {
            let mut k = 0;
            for (i, b) in rhs.iter_mut().enumerate() {
                let row = a.row(i);
                for &(j, _) in row {
                    *b += self.jr[self.resist_csc[k]] * x[j];
                    k += 1;
                }
            }
        }
        if self.affine_stamp {
            for (b, offset) in rhs.iter_mut().zip(&self.baseline.rhs_r) {
                *b += offset;
            }
            for (entry, &s) in a.entries_mut().iter_mut().zip(&self.resist_csc) {
                entry.1 += self.baseline.jr[s];
            }
        }
        for (entry, &s) in a.entries_mut().iter_mut().zip(&self.resist_csc) {
            entry.1 += self.jr[s];
        }
    }
    pub(super) fn charge(
        &mut self,
        k: f64,
        jump: bool,
        a: &mut Matrix,
        rhs: &mut [f64],
        x: Option<&[f64]>,
        differential: &[usize],
    ) {
        if jump {
            for &i in differential {
                rhs[i] += self.lq[i] - self.q[i];
            }
        } else {
            for (i, b) in rhs.iter_mut().enumerate() {
                *b += k * (self.lq[i] - self.q[i]);
            }
        }
        if self.combined_jacobian {
            debug_assert!(!jump && x.is_none());
            return;
        }
        self.clear_stale_jq();
        let entries = a.entries_mut();
        if self.affine_stamp {
            debug_assert!(!jump);
            for (b, offset) in rhs.iter_mut().zip(&self.baseline.rhs_q) {
                *b += k * offset;
            }
            for (&(_, _, slot, _), &s) in self.jq_slots.iter().zip(&self.charge_csc) {
                entries[slot].1 += k * self.baseline.jq[s];
            }
        }
        for (&(i, j, s, projected), &cs) in self.jq_slots.iter().zip(&self.charge_csc) {
            let v = self.jq_csc[cs];
            let slot = if jump {
                let Some(dst) = projected else { continue };
                dst
            } else {
                s
            };
            entries[slot].1 += k * v;
            if let Some(x) = x {
                rhs[i] += k * v * x[j];
            }
        }
    }
    pub(super) fn snapshots(&self) -> Vec<ArenaImage> {
        self.pool.lock().unwrap().snapshots()
    }
    pub(super) fn restore(&mut self, s: &[(usize, zams_osdi::OsdiStateSnapshot)]) -> Result<()> {
        let _timer = crate::profiling::Other::SnapshotRestore.enter();
        self.jr_unowned_dirty = true;
        let mut arenas = self.pool.lock().unwrap();
        if arenas.tangent_at.take().is_some() {
            arenas.newton_at = None;
        }
        // Consume this privilege once. A copied image, arbitrary snapshot
        // or intervening pool write still requires a full restore.
        if self.endpoint_generation.take() == Some(arenas.generation)
            && arenas.images[0]
                .as_deref()
                .is_some_and(|image| std::ptr::eq(image, s))
        {
            arenas.jacobian_generation.bump();
            return Ok(());
        }
        if let Some(cache) = &mut self.bypass {
            cache.reset();
        }
        // A rejected trial restores the circuit image without going through
        // Simulator::restore. Only the resident endpoint above can keep its
        // tangent. Newton's limiter-only restores call Arenas::restore directly.
        arenas.reset_active_bypass();
        arenas.workers = self.workers;
        arenas.restore(s)
    }
}

#[cfg(test)]
use crate::mock_fixture;

#[cfg(test)]
impl Native {
    pub(super) fn poison_jq(&mut self) {
        self.jq_csc.fill(f64::NAN);
        for (_, v) in self.jq.entries_mut() {
            *v = f64::NAN;
        }
    }

    // Both runs start with poison. The reference materializes +0 in both
    // layouts unconditionally, independently of any guard in the reader.
    pub(super) fn check_static_jq(&mut self, always_clear: bool) {
        let poison = f64::NAN.to_bits();
        assert!(self.jq_dirty && self.jq_csc.iter().all(|v| v.to_bits() == poison));
        assert!(self.jq.value_bits().all(|bits| bits == poison));
        if always_clear {
            self.clear_jq();
        }
    }
}

#[cfg(test)]
impl Circuit {
    pub(crate) fn entry_chords(&self) -> usize {
        self.workspace.lock().unwrap().chords.entries
    }
}

#[cfg(test)]
#[path = "osdi/qualification_tests.rs"]
mod qualification_tests;

#[cfg(test)]
#[path = "osdi/tral_tests.rs"]
mod tral_tests;

#[cfg(test)]
impl CircuitBuilder {
    pub(crate) fn attach_bsim4_fixture(&mut self, path: &Path) -> Result<()> {
        let adapter = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
        assert_eq!(path, adapter);
        *self = tests::with_osdi_fixture(std::mem::take(self), &adapter)?;
        Ok(())
    }

    pub(crate) fn mock_osdi_library(name: &str) -> Result<Arc<OsdiLibrary>> {
        Ok(tests::delayed_resistor(name)?.libraries.loaded[0]
            .library
            .clone())
    }
}

#[cfg(test)]
mod tests {
    use super::mock_fixture::mock_mos;
    use super::*;
    use crate::{api::*, AnalogSolverBridge, Config, Simulator};

    #[test]
    fn direct_osdi_card_ignores_only_undeclared_selectors() -> Result<()> {
        let add = |key: &str| {
            let mut b = CircuitBuilder::with_mock_resistor()?;
            let pin = b.node("p");
            b.add_osdi_instance(
                "resistor",
                &[(key.into(), 9.)],
                &[("version".into(), "1.3".into())],
                &[],
                &[pin, GROUND],
                27.,
            )
        };
        add("LEVEL")?;
        assert!(add("levle").unwrap_err().to_string().contains("levle"));
        Ok(())
    }

    #[test]
    fn nominal_warning_only_for_omitted_bipolar_card_temperature() {
        for name in ["VBIC13_4t", "hicumL2va", "mextram504"] {
            let nominal = if name == "mextram504" { "tref" } else { "tnom" };
            let warn = |deck, params: &[(String, f64)]| {
                nominal_warning(name, deck, params, |key| {
                    if key.eq_ignore_ascii_case(nominal) || key == "nominal_alias" {
                        Some(12)
                    } else if key == "tr" {
                        Some(13)
                    } else {
                        None
                    }
                })
            };
            let warning = warn(Some(50.), &[]).unwrap();
            assert!(warning.contains("27 °C") && warning.contains("tnom=50"));
            assert!(warn(None, &[]).is_none());
            assert!(warn(Some(27.), &[]).is_none());
            assert!(warn(Some(50.), &[("tr".into(), 1e-12)]).is_some());
            for alias in [nominal.to_ascii_uppercase(), "nominal_alias".into()] {
                assert!(warn(Some(50.), &[(alias, 50.)]).is_none());
            }
        }
        assert!(nominal_warning("bsim4va", Some(50.), &[], |_| None).is_none());
    }

    #[test]
    fn bsim4_batch_requires_explicit_transient_preset() {
        use zams_api::AdapterMode;
        assert_eq!(bsim4_preset(AdapterMode::default()), 0);
        assert_eq!(bsim4_preset(AdapterMode::Ax), abi::EVAL_BYPASS_AX);
        assert_eq!(bsim4_preset(AdapterMode::Mx), abi::EVAL_BYPASS_MX);
        assert_eq!(bsim4_preset(AdapterMode::Vx), abi::EVAL_BYPASS_MX);
    }

    #[test]
    fn native_bsim4_gate_insulation_follows_the_adapter_selectors() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let [d, a, b] = ["d", "a", "b"].map(|name| builder.node(name));
        let mut add = |gate, key: &str, value, on_model: bool| {
            let mut model = vec![("level".to_string(), 54.)];
            let mut instance = vec![("w".to_string(), 1e-6)];
            let scope = if on_model { &mut model } else { &mut instance };
            scope.push((key.into(), value));
            let pins = [d, gate, GROUND, GROUND];
            builder.add_osdi_instance("nmos", &model, &[], &instance, &pins, 27.)
        };
        for gate in [a, b, a] {
            add(gate, "TRNQSMOD", 0., false)?;
        }
        // No leaky or relaxing gate reaches the native device today.
        for key in ["igcmod", "igbmod", "rgatemod", "trnqsmod"] {
            assert!(add(a, key, 1., true).is_err(), "{key}");
        }
        for key in ["rgatemod", "trnqsmod"] {
            assert!(add(a, key, 1., false).is_err(), "{key}");
        }
        let group = &mut builder.libraries.native_bsim4.pending;
        assert_eq!(group.len(), 3);
        assert!(group.iter().all(|d| d.insulated_gate));
        let dev = Bsim4Device::new(group, 1e-12, None);
        assert!(dev.insulated_gate(a) && dev.insulated_gate(b));
        assert!(!dev.insulated_gate(d) && !dev.insulated_gate(GROUND));
        // If admission widens, one such lane must veto the shared net only.
        group[2].insulated_gate = false;
        let dev = Bsim4Device::new(group, 1e-12, None);
        assert!(!dev.insulated_gate(a) && dev.insulated_gate(b));
        Ok(())
    }

    #[test]
    fn native_bsim4_sparse_clear_isolates_poisoned_stamps() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let [d, g, s, a, b] = ["d", "g", "s", "a", "b"].map(|name| builder.node(name));
        for i in 0..8 {
            let (pins, body) = match i {
                0 => ([d, g, s, GROUND], true),
                1 => ([a, b, s, b], false),
                _ => (
                    ["d", "g", "s", "b"].map(|p| builder.node(&format!("{p}{i}"))),
                    true,
                ),
            };
            builder.add_osdi_instance(
                "nmos",
                &[
                    ("level".into(), 54.),
                    ("rbodymod".into(), f64::from(body)),
                    ("tnoimod".into(), f64::from(body)),
                ],
                &[],
                &[("l".into(), 160e-9), ("w".into(), 1.1e-6)],
                &pins,
                27.,
            )?;
        }
        let group = &builder.libraries.native_bsim4.pending;
        assert_eq!(group[0].params.private_rows(), [true; 5]);
        assert_eq!(group[1].params.private_rows(), [false; 5]);
        // A short tile must clear even the gaps between lanes.
        for count in [2, 3] {
            let dev = Bsim4Device::new(&group[..count], 1e-12, None);
            assert!(dev.sparse_slots.is_none());
            let mut stamp = LocalStamp::default();
            stamp.clear(dev.nodes.len());
            stamp.jf.fill(f64::NAN);
            stamp.jq.fill(f64::NAN);
            dev.clear_stamp(&mut stamp);
            assert!(stamp.jf.iter().chain(&stamp.jq).all(|v| v.to_bits() == 0));
        }
        let dev = Bsim4Device::new(group, 1e-12, None);
        let n = dev.nodes.len();
        assert!(dev.sparse_slots.is_some());
        let mut x = vec![0.; builder.init.len()];
        x[g.0] = 1.5;
        x[a.0] = 0.6;
        let mut local = Vec::new();
        let mut shared = LocalStamp::default();
        let mut dedicated = LocalStamp::default();
        shared.clear(n);
        // A partially sized stamp must be initialized in full, even if both
        // Jacobians already have the right length and contain stale data.
        dedicated.jf = vec![f64::NAN; n * n];
        dedicated.jq = dedicated.jf.clone();
        for (init, vd, vs) in [(true, 0., 0.), (false, 0.2, 0.9), (false, 0.9, 0.2)] {
            x[d.0] = vd;
            x[s.0] = vs;
            x[group[0].rows[4].0] = vd;
            x[group[0].rows[5].0] = vs;
            let mode = EvalMode {
                init,
                limit: true,
                ..EvalMode::SAMPLE
            };
            // Shared samples may follow an unrelated device of the same size.
            // Poison even the cross-lane slots skipped by the sparse clear.
            shared.jf.fill(f64::NAN);
            shared.jq.fill(f64::NAN);
            let reference = evaluate(&dev, 0., &x, mode, &mut local, &mut shared);
            shared.validate(n, false)?;
            dedicated.dq_dt.push(f64::NAN);
            dev.clear_stamp(&mut dedicated);
            assert!(dedicated.dq_dt.is_empty());
            let flags = evaluate_cleared(&dev, 0., &x, mode, &mut local, &mut dedicated);
            assert_eq!(flags.limited, reference.limited);
            for (got, expected) in [
                (&dedicated.f, &shared.f),
                (&dedicated.q, &shared.q),
                (&dedicated.jf, &shared.jf),
                (&dedicated.jq, &shared.jq),
            ] {
                assert_eq!(got.len(), expected.len());
                for (a, b) in got.iter().zip(expected) {
                    assert_eq!(a.to_bits(), b.to_bits());
                }
            }
            // Poison the whole write set, including structural zeros. A
            // missing slot in the clear plan would survive the next +=.
            for rows in &dev.lanes {
                for &r in rows {
                    for &c in rows {
                        dedicated.jf[r * n + c] = f64::NAN;
                        dedicated.jq[r * n + c] = f64::NAN;
                    }
                }
            }
        }
        dev.clear_stamp(&mut dedicated);
        assert!(dedicated
            .jf
            .iter()
            .chain(&dedicated.jq)
            .all(|v| v.to_bits() == 0));
        Ok(())
    }

    #[test]
    fn exact_fallback_and_newton_retry_suppress_bsim4_preset() {
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let native = abi::ANALYSIS_TRAN | abi::ENABLE_LIM;
        for preset in [abi::EVAL_BYPASS_MX, abi::EVAL_BYPASS_AX] {
            assert_eq!(stamp_flags(mode, preset, false, false), native | preset);
            // A Jacobian retry can have exact == false.
            for (exact, retry) in [(true, false), (false, true), (true, true)] {
                assert_eq!(stamp_flags(mode, preset, exact, retry), native);
            }
        }
        assert_eq!(stamp_flags(mode, 0, false, false), native);
    }

    #[test]
    fn first_step_after_exact_dc_suppresses_bsim4_preset() {
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let native = abi::ANALYSIS_TRAN | abi::ENABLE_LIM;
        let mut arenas = Arenas::configured(Vec::new(), zams_api::AdapterMode::Mx);
        let flags = |a: &Arenas| stamp_flags(mode, a.bsim4_preset, a.exact(false), false);
        assert_eq!(flags(&arenas), native | abi::EVAL_BYPASS_MX);
        arenas.exact_step = true;
        assert_eq!(flags(&arenas), native);
        // The SAMPLE charge at the DC point uses the same exact law.
        assert_eq!(
            stamp_flags(
                EvalMode::SAMPLE,
                arenas.bsim4_preset,
                arenas.exact(false),
                false
            ),
            abi::ANALYSIS_TRAN
        );
        arenas.exact_step = false;
        assert_eq!(flags(&arenas), native | abi::EVAL_BYPASS_MX);

        let mut ax = Arenas::configured(Vec::new(), zams_api::AdapterMode::Ax);
        ax.exact_step = true;
        assert_eq!(flags(&ax), native | abi::EVAL_BYPASS_AX);
        assert!(ax.exact(true));
    }

    #[test]
    fn native_hit_totals_split_bypass_and_preserve_cutoff_and_table_counts() {
        let mut hits = Bsim4Hits::default();
        hits.record(Bsim4Pass::Unmeasured, [100, 200, 300]);
        hits.record(Bsim4Pass::Residual, [1, 2, 3]);
        hits.record(Bsim4Pass::Jacobian, [4, 5, 6]);
        hits.record(Bsim4Pass::Residual, [7, 0, 0]);
        assert_eq!(
            hits,
            Bsim4Hits {
                residual: 8,
                jacobian: 4,
                cutoff: 7,
                table: 9
            }
        );
    }

    #[test]
    fn mixed_bsim3_bins_apply_family_scale_once_at_setup() -> Result<()> {
        let mut deck = crate::parse_spice_str(
            "mixed BSIM3 geometry
             .model nch.1 nmos level=49 lmin=0 lmax=1u wmin=1u wmax=4u
             .model nch.2 bsim3v3 lmin=1u lmax=3u wmin=1u wmax=4u
             .subckt cell d
             Mlevel d g 0 0 nch l=.5 w=2 ad=4
             Mnative d g 0 0 nch l=2 w=3 ad=6
             Mexact d g 0 0 nch.2 l=2u w=3u ad=6p
             .ends
             X1 d cell
             .option scale=1u",
            None,
        )?;
        assert_eq!(deck.elements()[0].args[0], "nch%2e1");
        assert_eq!(deck.elements()[1].args[0], "nch%2e2");
        deck.libraries.push(mock_fixture::compile_mock("bsim"));
        let mut builder = unsafe { deck.circuit_builder()? };
        assert_eq!(builder.arenas.len(), 3);
        for (arena, (l, w, ad)) in builder.arenas.iter_mut().zip([
            (2e-6, 3e-6, 6e-12),   // Mexact
            (0.5e-6, 2e-6, 4e-12), // Mlevel
            (2e-6, 3e-6, 6e-12),   // Mnative
        ]) {
            for (key, expected) in [("l", l), ("w", w), ("ad", ad)] {
                assert_eq!(
                    arena.get_real_param(ParamScope::Instance, key).unwrap(),
                    expected
                );
            }
        }
        Ok(())
    }

    #[test]
    fn bsim3v32_requires_its_own_descriptor() -> Result<()> {
        let select = |b: &CircuitBuilder, model: &str| -> Result<_> {
            let deck =
                crate::parse_spice_str(&format!("BSIM3 revision\n.model nch {model}"), None)?;
            let card = &deck.models["nch"];
            let PreparedModel::Loaded(loaded) = b.prepare_osdi_model(
                &card.model_type,
                &card.numeric,
                &card.strings,
                None,
                &[GROUND; 4],
            )?
            else {
                panic!("unexpected built-in model for {model}");
            };
            Ok(loaded.model.to_string())
        };
        let path = crate::native::build_dir().join("bsim3v32.osdi");
        let source =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_bsim.c");
        crate::native::compile(&source, &path, &[r#"-DMODEL_NAME="bsim3v32""#]);
        let mut with_v32 = with_osdi_fixture(CircuitBuilder::new(), &path)?;
        let mut without_v32 = CircuitBuilder::new();
        let v33_cards = [
            "nmos level=49",
            "pmos level=8 version=3.3.0",
            "nmos level=53 version=3.3",
        ];
        for model in v33_cards {
            assert_eq!(
                select(&with_v32, model).unwrap_err(),
                error("unknown OSDI model bsim3v3")
            );
        }
        let v33 = CircuitBuilder::mock_osdi_library("bsim")?;
        for loaded in [false, true] {
            if loaded {
                without_v32.libraries.attach(v33.clone())?;
                with_v32.libraries.attach(v33.clone())?;
            }
            for model in [
                "nmos LEVEL=49 VERSION=3.2.4",
                "pmos level=8 version=3.2",
                "nmos level=53 version=3.24",
                "bsim3 version=\"3.2.0\"",
                "bsim3v3 version=3.2.4",
                "bsim3v32",
            ] {
                assert_eq!(
                    select(&without_v32, model).unwrap_err(),
                    error("MODEL_UNAVAILABLE: unknown OSDI model bsim3v32"),
                    "{model}"
                );
                assert_eq!(select(&with_v32, model)?, "bsim3v32", "{model}");
            }
        }
        for model in v33_cards {
            assert_eq!(select(&with_v32, model)?, "bsim3v3", "{model}");
        }
        for revision in [
            "3.0",
            "3.1",
            "3.2.1",
            "3.2.5",
            "3.200",
            "3.3.1",
            "3.4",
            "abc",
            "\"3.2.4a\"",
        ] {
            let model = format!("nmos level=49 version={revision}");
            let err = select(&with_v32, &model).unwrap_err();
            assert!(
                err.to_string().contains("MODEL_UNAVAILABLE"),
                "{model}: {err}"
            );
        }
        for (i, release) in ["3.20", "3.2.2", "3.23", "3.2.4", "3.24"]
            .into_iter()
            .enumerate()
        {
            let deck = crate::parse_spice_str(
                &format!("patch\n.model nch nmos level=49 version={release}"),
                None,
            )?;
            let card = &deck.models["nch"];
            with_v32.add_osdi_instance(
                &card.model_type,
                &card.numeric,
                &card.strings,
                &[],
                &[GROUND; 4],
                27.,
            )?;
            assert_eq!(
                with_v32.arenas[i]
                    .get_string_param(ParamScope::Model, "version")
                    .unwrap(),
                release
            );
        }
        assert!(select(&with_v32, "bsim3v32 version=3.3").is_err());
        Ok(())
    }

    #[test]
    fn bsim3_real_version_descriptors_receive_the_numeric_release() -> Result<()> {
        let source =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_bsim.c");
        let dir = crate::native::build_dir();
        let mut builder = CircuitBuilder::new();
        for name in ["bsim3v32", "bsim3v3"] {
            let path = dir.join(format!("{name}.osdi"));
            crate::native::compile(
                &source,
                &path,
                &["-DREAL_VERSION", &format!(r#"-DMODEL_NAME="{name}""#)],
            );
            builder = with_osdi_fixture(builder, &path)?;
        }
        for (release, expected) in [("3.2", 3.2), ("3.20", 3.2), ("3.30", 3.3), ("3.2.4", 3.24)] {
            // The CLI quotes BSIM3 literals to preserve the original spelling.
            let deck = crate::parse_spice_str(
                &format!("real version\n.model n nmos level=49 version=\"{release}\""),
                None,
            )?;
            let card = &deck.models["n"];
            builder.add_osdi_instance(
                &card.model_type,
                &card.numeric,
                &card.strings,
                &[],
                &[GROUND; 4],
                27.,
            )?;
            let arena = builder.arenas.last_mut().unwrap();
            assert_eq!(
                arena.get_real_param(ParamScope::Model, "version").unwrap(),
                expected,
                "{release}"
            );
        }
        Ok(())
    }

    #[test]
    fn bsim4_descriptor_numeric_releases_and_native_metadata() -> Result<()> {
        let mut loaded = bsim4_fixture()
            .map(|(path, _)| with_osdi_fixture(CircuitBuilder::new(), &path))
            .transpose()?;
        let native = CircuitBuilder::new();
        // Dotted patch digits concatenate in the real OSDI slot. The
        // built-in engine instead drops VERSION after validating the card.
        for (raw, expected) in [
            ("", 4.83_f64),
            ("4.5", 4.5),
            ("4.50", 4.5),
            ("4.5.0", 4.5),
            ("4.6", 4.6),
            ("4.62", 4.62),
            ("4.6.5", 4.65),
            ("4.7", 4.7),
            ("4.8", 4.8),
            ("4.8.0", 4.8),
            ("4.8.3", 4.83),
            ("4.83", 4.83),
            ("4.8.12", 4.812),
        ] {
            let strings: Vec<_> = (!raw.is_empty())
                .then(|| ("version".into(), raw.into()))
                .into_iter()
                .collect();
            let params = [("level".into(), 54.)];
            let pins = [GROUND; 4];
            let PreparedModel::NativeBsim4 { numeric, .. } =
                native.prepare_osdi_model("nmos", &params, &strings, None, &pins)?
            else {
                panic!("unexpected provider for {raw}");
            };
            assert_eq!(numeric, [("level".into(), 54.), ("type".into(), 1.)]);
            assert_eq!(
                native.libraries.warned_bsim4.lock().unwrap().contains(raw),
                expected < 4.8,
                "{raw}"
            );
            if let Some(b) = &mut loaded {
                b.add_osdi_instance("nmos", &params, &strings, &[], &pins, 27.)?;
                let release = b
                    .arenas
                    .last_mut()
                    .unwrap()
                    .get_real_param(ParamScope::Model, "version")
                    .unwrap();
                assert_eq!(release.to_bits(), expected.to_bits(), "{raw}");
            }
        }
        Ok(())
    }

    #[test]
    fn bsim4_numeric_and_string_releases_are_checked_before_provider_selection() -> Result<()> {
        let b = CircuitBuilder::new();
        for kind in ["nmos level=54", "pmos level=14", "bsim4", "bsim4_ecl"] {
            for release in [
                "4.0",
                "4.5",
                "4.6.5",
                "\"4.7\"",
                "4.8.3",
                "4.83",
                "3.9",
                "5",
                "99",
                "\"bogus\"",
            ] {
                let deck = crate::parse_spice_str(
                    &format!("BSIM4 revision\n.model nch {kind} VERSION={release}"),
                    None,
                )?;
                let card = &deck.models["nch"];
                let prepared = b.prepare_osdi_model(
                    &card.model_type,
                    &card.numeric,
                    &card.strings,
                    None,
                    &[GROUND; 4],
                );
                if matches!(release, "3.9" | "5" | "99" | "\"bogus\"") {
                    let err = prepared.err().expect("bad BSIM4 version").to_string();
                    assert!(
                        err.contains("BSIM4 version=") && err.contains(release.trim_matches('"')),
                        "{err}"
                    );
                } else {
                    assert!(matches!(prepared?, PreparedModel::NativeBsim4 { .. }));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bsim4_rf_selector_scalar_fallback_and_worker_bits() -> Result<()> {
        // SKY130 uses the joint 3/1/1 selector. Exercise the individual
        // exclusions as well as both alternative junction laws on that RF card.
        let selectors = [
            (3., 0., 1.),
            (0., 1., 1.),
            (0., 0., 0.),
            (0., 0., 2.),
            (3., 1., 1.),
            (3., 1., 0.),
            (3., 1., 2.),
        ];
        let model = |(gate, access, diode)| {
            [
                ("level".into(), 54.),
                ("rbodymod".into(), 1.),
                ("rgatemod".into(), gate),
                ("rdsmod".into(), access),
                ("diomod".into(), diode),
            ]
        };
        let instance = [
            ("w".into(), 2e-6),
            ("l".into(), 0.5e-6),
            ("ad".into(), 1e-12),
            ("as".into(), 1e-12),
        ];
        let qualifies = |s| bsim4_soa::qualify_bsim4_soa(&model(s), &instance, 27., None).is_some();
        assert!(qualifies((0., 0., 1.)));
        for s in selectors {
            assert!(!qualifies(s), "{s:?}");
            let err = CircuitBuilder::new()
                .add_osdi_instance("nmos", &model(s), &[], &instance, &[GROUND; 4], 27.)
                .unwrap_err();
            assert!(
                err.to_string().contains("load bsim4_ecl.osdi"),
                "{s:?}: {err}"
            );
        }
        let Some((path, trusted)) = bsim4_fixture() else {
            return Ok(());
        };
        let mut b = with_osdi_fixture(CircuitBuilder::new(), &path)?;
        b.set_osdi_bypass(false);
        let tile_calls = b.track_native_bsim4();
        // Separate pins avoid cross-batch summation. Provide at least
        // eight complete batches so the parallel comparison does real work.
        let count = selectors.len() * 64;
        let mut drains = Vec::new();
        for i in 0..count {
            let d = b.private_node();
            let g = b.private_node();
            let sign = if i % 2 == 0 { 1. } else { -1. };
            drains.push((b.voltage(d, GROUND, Source::Dc(sign * 1.2)), sign));
            b.voltage(g, GROUND, Source::Dc(sign * (1.1 + (i % 5) as f64 * 0.01)));
            b.add_osdi_instance(
                if sign > 0. { "nmos" } else { "pmos" },
                &model(selectors[i % selectors.len()]),
                &[],
                &instance,
                &[d, g, GROUND, GROUND],
                27.,
            )?;
        }
        let c = b.build()?;
        assert_eq!(c.core.recipes.len(), count);
        assert!(c.core.bsim4_batches.is_empty());
        if trusted {
            assert!(c
                .core
                .recipes
                .iter()
                .all(|(r, _)| r.verified_bsim4 && bsim4_soa::qualify_recipe(r).is_none()));
        }
        let run = |workers, scalar| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            assert_eq!(eval_workers(workers, count), workers);
            if scalar {
                // Force the direct callback as an oracle for batched dispatch.
                assert!(c
                    .workspace
                    .lock()
                    .unwrap()
                    .native
                    .as_mut()
                    .unwrap()
                    .colors
                    .take()
                    .is_some());
            }
            let x = c.dc(0., &Backend::Sparse)?;
            for &(branch, sign) in &drains {
                assert!(-sign * x[branch.0] > 1e-6);
            }
            let mut bits: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            assert_eq!(n.colors.is_none(), scalar);
            for analysis in [Analysis::Dc, Analysis::Ac, Analysis::Tran] {
                let mode = EvalMode {
                    analysis,
                    ..EvalMode::SAMPLE
                };
                let before = n.tral_stats;
                n.eval(1e-9, &x, mode, c.core.gmin, true)?;
                // Every active descriptor here is excluded by a selector.
                assert_eq!(
                    n.tral_stats.total_device_evals - before.total_device_evals,
                    count as u64
                );
                assert_eq!(
                    n.tral_stats.active_evals - before.active_evals,
                    count as u64
                );
                assert_eq!(
                    n.pool.lock().unwrap().take_bsim4_profile(),
                    Bsim4Hits::default()
                );
                assert_eq!(tile_calls(), (0, 0));
                assert!(n.jr.iter().any(|&v| v != 0.));
                if analysis != Analysis::Dc {
                    assert!(n.jq_csc.iter().any(|&v| v != 0.));
                }
                for field in [&n.f, &n.q, &n.jr, &n.jq_csc, &n.local_charge] {
                    assert!(field.iter().all(|v| v.is_finite()));
                    bits.extend(field.iter().map(|v| v.to_bits()));
                }
            }
            Ok(bits)
        };
        let reference = run(1, true)?;
        for workers in [1, 4, 8] {
            let actual = run(workers, false)?;
            assert_eq!(reference.len(), actual.len());
            for (i, (a, b)) in reference.iter().zip(&actual).enumerate() {
                assert_eq!(a, b, "{workers} workers, word {i}");
            }
            eprintln!("BSIM4 RF {workers}T: {count} scalar fallback lanes per pass, 0 built-in tile calls, {} words at 0 ULP", actual.len());
        }
        Ok(())
    }

    #[test]
    fn bsim4_instance_shifts_dc_ac_tran_noise() -> Result<()> {
        use crate::Complex64;
        const H: f64 = 1e-10;
        const HZ: f64 = 1e9;
        let fixture = bsim4_fixture();
        for (kind, sign) in [("nmos", 1.), ("pmos", -1.)] {
            let measure = |extra: &[(&str, f64)]| -> Result<_> {
                let build = |path: Option<&Path>| -> Result<_> {
                    let mut b = CircuitBuilder::new();
                    if let Some(path) = path {
                        b = with_osdi_fixture(b, path)?;
                    }
                    b.set_native_bsim4(path.is_none());
                    let calls = b.track_native_bsim4();
                    let [d, g] = ["d", "g"].map(|n| b.node(n));
                    let drain = b.voltage(d, GROUND, Source::Dc(sign * 1.2));
                    b.named_voltage(
                        "vg",
                        g,
                        GROUND,
                        Source::Pwl(vec![(0., sign * 1.1), (2. * H, sign * 1.3)]),
                        Complex64::new(1., 0.),
                    )?;
                    let mut instance = vec![("w".into(), 2e-6), ("l".into(), 1e-6)];
                    instance.extend(extra.iter().map(|&(k, v)| (k.into(), v)));
                    b.add_osdi_instance(
                        kind,
                        &[("level".into(), 54.), ("vth0".into(), sign * 0.45)],
                        &[],
                        &instance,
                        &[d, g, GROUND, GROUND],
                        27.,
                    )?;
                    let c = b.build()?;
                    if path.is_some() {
                        assert_eq!(c.osdi_model_info(0).unwrap().name, "bsim4_ecl");
                        // The uncolored single-device bank uses eval_dae_mapped.
                        let w = c.workspace.lock().unwrap();
                        assert!(w.native.as_ref().unwrap().colors.is_none());
                        assert!(c.core.bsim4_batches.is_empty());
                    } else {
                        assert!(c.osdi_model_info(0).is_none());
                        assert_eq!(c.core.bsim4_batches.len(), 1);
                    }
                    let bias = c.dc(0., &Backend::Auto)?;
                    let ac = c.map_ac_frequencies(&[HZ], Some("vg"), 1, &Backend::Auto, |p| {
                        p.x[drain.0]
                    })?[0];
                    let noise = c.noise_sweep(&[HZ], (drain, GROUND), "vg", &Backend::Auto);
                    let mut sim = Simulator::new(c, bsim4_config(H), vec![], true)?;
                    sim.advance(H)?;
                    let mid = sim.x[drain.0];
                    sim.advance(3. * H)?;
                    let end = sim.x[drain.0];
                    assert_eq!(calls().0 > 0, path.is_none());
                    // Polarity-normalized Id, gm, quadrature and the two
                    // drain currents during and after the gate ramp.
                    let trace = [
                        -sign * bias[drain.0],
                        -ac.re,
                        ac.im,
                        -sign * mid,
                        -sign * end,
                    ];
                    assert!(trace.iter().all(|v| v.is_finite() && *v != 0.), "{trace:?}");
                    assert!(
                        trace[0] > 0. && trace[1] > 0. && trace[4] > trace[0],
                        "{trace:?}"
                    );
                    Ok((trace, noise, sim.circuit, bias, d))
                };
                let (soa, noise, _, bias, d) = build(None)?;
                let error = noise.unwrap_err();
                assert!(
                    error
                        .to_string()
                        .contains("BSIM4 noise requires bsim4_ecl.osdi"),
                    "{error}"
                );
                let mut results = vec![soa.to_vec()];
                if let Some((path, _)) = &fixture {
                    let (scalar, noise, descriptor, _, _) = build(Some(path))?;
                    let point = noise?[0];
                    assert!(point.output_psd > 0. && point.input_psd > 0.);
                    // With the drain clamped, its branch measures all drain
                    // current noise. Use the descriptor's sources at the SoA
                    // bias and refer them to the input with the SoA AC gain.
                    let power = descriptor.native_noise_power(0., &bias, HZ, |row| {
                        Complex64::new(f64::from(row as usize == d.0), 0.).into()
                    })?;
                    let input = power / (soa[1] * soa[1] + soa[2] * soa[2]);
                    results[0].extend([power, input]);
                    let mut reference = scalar.to_vec();
                    reference.extend([point.output_psd, point.input_psd]);
                    for (i, (&a, &b)) in results[0].iter().zip(&reference).enumerate() {
                        assert!(
                            (a / b - 1.).abs() < 1e-10,
                            "{kind} {extra:?} field {i}: {a:e} vs {b:e}"
                        );
                    }
                    results.push(reference);
                }
                Ok(results)
            };
            let baseline = measure(&[])?;
            let bits = |rows: &[Vec<f64>]| {
                rows.iter()
                    .flatten()
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>()
            };
            for default in [("mulu0", 1.), ("delvto", 0.), ("dtemp", 0.)] {
                assert_eq!(
                    bits(&measure(&[default])?),
                    bits(&baseline),
                    "{kind} {default:?}"
                );
            }
            // In strong inversion higher mobility increases Id and gm.
            // Increase |Vth| for either polarity. Heating reduces mobility.
            for (shift, direction) in [
                (("mulu0", 1.25), 1.),
                (("delvto", sign * 0.06), -1.),
                (("dtemp", 40.), -1.),
            ] {
                let shifted = measure(&[shift])?;
                if shift.0 == "dtemp" {
                    assert_eq!(bits(&shifted), bits(&measure(&[("temp", 67.)])?));
                }
                for (a, b) in shifted.iter().zip(&baseline) {
                    for i in [0, 1, 3, 4] {
                        assert!(
                            (a[i] / b[i] - 1.) * direction > 0.01,
                            "{kind} {shift:?} field {i}: {a:?} vs {b:?}"
                        );
                    }
                    if let ([out, input], [out0, input0]) = (&a[5..], &b[5..]) {
                        // At this bias drain noise tracks gm, while the
                        // input-referred PSD varies in the opposite direction.
                        assert!(
                            (out / out0 - 1.) * direction > 0.01,
                            "{kind} {shift:?}: {out:e} vs {out0:e}"
                        );
                        assert!(
                            (input / input0 - 1.) * direction < -0.01,
                            "{kind} {shift:?}: {input:e} vs {input0:e}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bsim4_misspelled_instance_parameters_fail_closed() -> Result<()> {
        let fixture = bsim4_fixture();
        for kind in ["nmos", "pmos"] {
            for typo in ["mul_u0", "delvto_bad", "dtempp"] {
                for path in std::iter::once(None).chain(fixture.as_ref().map(|(p, _)| Some(p))) {
                    let mut b = CircuitBuilder::new();
                    if let Some(path) = path {
                        b = with_osdi_fixture(b, path)?;
                    }
                    let err = b
                        .add_osdi_instance(
                            kind,
                            &[("level".into(), 54.)],
                            &[],
                            &[(typo.into(), 0.1)],
                            &[GROUND; 4],
                            27.,
                        )
                        .unwrap_err()
                        .to_string();
                    let expected = if path.is_some() {
                        typo
                    } else {
                        "unsupported built-in BSIM4 card"
                    };
                    assert!(err.contains(expected), "{kind} {typo}: {err}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn native_bsim4_explicit_temperature_overrides_dtemp() -> Result<()> {
        for level in [14, 54] {
            let current = |ambient, local: &str, workers| -> Result<_> {
                let c = crate::parse_netlist(&format!(
                    "* BSIM4 temperature
                     .model n nmos(level={level})
                     .temp {ambient}
                     V1 d 0 1.2
                     M1 d d 0 0 n w=2u l=0.5u {local}"
                ))?;
                c.set_osdi_workers(workers);
                Ok(c.dc(0., &Backend::Auto)?[c.branch("v1").unwrap().0].to_bits())
            };
            let reference = current(77, "", 1)?;
            assert_ne!(reference, current(127, "", 1)?);
            for workers in [1, 4] {
                for local in [
                    "temp=77",
                    "dtemp=50",
                    "temp=77 dtemp=50",
                    "DTEMP=50 TEMP=77",
                ] {
                    assert_eq!(current(27, local, workers)?, reference, "{level} {local}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bsim3_string_descriptor_accepts_unquoted_numeric_version() -> Result<()> {
        let mut deck = crate::parse_spice_str(
            "BSIM3 version
             .options temp=35 tnom=20
             Vd d 0 1 AC 1
             Vg g 0 1
             .model nch nmos level=49 version=3.3
             .model hot nmos level=49 version=3.3 tnom=60
             M1 d g 0 0 nch l=1u w=2u
             M2 d g 0 0 hot l=1u w=2u nf=1 dtemp=15
             M3 d g 0 0 hot l=1u w=2u temp=50",
            None,
        )?;
        deck.libraries.push(mock_fixture::compile_mock("bsim"));
        let mut builder = unsafe { deck.circuit_builder()? };
        assert_eq!(
            builder.arenas[0]
                .get_string_param(ParamScope::Model, "version")
                .unwrap(),
            "3.3"
        );
        let setup: Vec<_> = builder
            .libraries
            .recipes
            .iter()
            .map(|(r, _)| (r.temp_c, r.tnom_c))
            .collect();
        assert_eq!(
            setup,
            [(35., Some(20.)), (50., Some(60.)), (50., Some(60.))]
        );
        assert_eq!(builder.libraries.models.lock().unwrap().len(), 2);
        for (key, val) in [("nf", 2.), ("temp", -273.15), ("dtemp", -400.)] {
            assert!(
                builder
                    .add_osdi_instance("bsim3v3", &[], &[], &[(key.into(), val)], &[GROUND; 4], 27.)
                    .is_err(),
                "{key}"
            );
        }
        // This fixture stamps a unit D-S conductance per device. Exercise
        // setup replay from the distinct nominal-temperature cache entries.
        let circuit = builder.build()?;
        let run = |c: Circuit, workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            assert_eq!(x[c.branch("vd").unwrap().0], -3.);
            let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e3).collect();
            c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| {
                p.x.iter()
                    .map(|z| (z.re.to_bits(), z.im.to_bits()))
                    .collect::<Vec<_>>()
            })
        };
        assert_eq!(run(circuit.worker_clone()?, 1)?, run(circuit, 20)?);
        Ok(())
    }

    #[test]
    fn noise_power_preserves_descriptor_rounding_and_low_words() {
        use crate::{complex::ComplexSum, Complex64};
        let common = Complex64::new(2_f64.powi(56), -2_f64.powi(56));
        let mut branch = ComplexSum::from(common);
        branch.add(Complex64::new(0.6, -0.8));
        let weight = |row| match row {
            0 => branch,
            1 => ComplexSum::from(common),
            2 => Complex64::new(-1.25, 0.5).into(),
            abi::GROUND => ComplexSum::default(),
            _ => unreachable!(),
        };
        let sources = [
            (0, 1),
            (1, 0),
            (0, 1),
            (0, 1),
            (1, 0),
            (2, abi::GROUND),
            (2, 2),
            (0, 1),
            (2, abi::GROUND),
            (1, 0),
            (0, 1),
        ]
        .map(|(p, n)| (String::new(), p, n));
        let densities = [1., 1., 1., 1., 1., 3., 1e30, 0., 0.7, 0.1, 5.];
        // At 2^53 each unit term rounds away. Summing a block first would retain it.
        for initial in [0., 2_f64.powi(53)] {
            for len in 0..=sources.len() {
                let sources = &sources[..len];
                let densities = &densities[..len];
                let mut expected = initial;
                for ((_, p, n), density) in sources.iter().zip(densities) {
                    expected += density * weight(*p).difference(weight(*n)).norm2();
                }
                let lookups = std::cell::Cell::new(0);
                let mut power = NativeNoisePower {
                    descriptors: initial,
                    ..Default::default()
                };
                power.accumulate(sources, densities, None, 1., &|row| {
                    lookups.set(lookups.get() + 1);
                    weight(row)
                });
                assert_eq!(power.finish(0.).to_bits(), expected.to_bits(), "len={len}");
                if len == 5 {
                    // One branch spans the first full block and its tail.
                    assert_eq!(lookups.get(), 2);
                }
            }
        }
    }

    #[test]
    fn noise_power_adds_coherent_drain_gate_after_descriptors() {
        use crate::Complex64;
        let pair = zams_osdi::DrainGate {
            drain: 0,
            gate: 1,
            source: 2,
            drain_amplitude: 1.,
            gate_amplitude: std::f64::consts::SQRT_2,
            tau: 1. / std::f64::consts::TAU,
        };
        let weight = |row| match row {
            0 => Complex64::new(4., 1.).into(),
            1 => Complex64::new(2., 2.).into(),
            2 => Complex64::new(2., 1.).into(),
            _ => unreachable!(),
        };
        // At the pole the gate contributes -1 to the drain's +2.
        let sources = [(String::new(), 1, 2)];
        let large = 2_f64.powi(53);
        // With one unit carried in, adding the pair first would yield large + 2.
        for (initial, density, expected) in [(0., 3., 4.), (1., large, large)] {
            let mut power = NativeNoisePower::default();
            power.accumulate(&sources, &[density], Some(pair), 1., &weight);
            assert_eq!(power.finish(initial).to_bits(), expected.to_bits());
        }
        // Even a pair from the first device follows the last device's
        // descriptors. Interleaving it here would round to large + 2.
        let mut power = NativeNoisePower::default();
        power.accumulate(&sources, &[1.], Some(pair), 1., &weight);
        power.accumulate(&sources, &[large], None, 1., &weight);
        assert_eq!(power.finish(0.).to_bits(), large.to_bits());
    }

    #[test]
    fn native_noise_power_matches_recorded_tapes_across_workers() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("noii"))? };
        let d = b.node("d");
        let s = b.node("s");
        b.resistor(d, GROUND, 4.);
        b.resistor(s, GROUND, 9.);
        b.capacitor(s, GROUND, 0.01);
        b.named_current(
            "test",
            GROUND,
            d,
            Source::Dc(0.),
            crate::Complex64::new(1., 0.),
        )?;
        for _ in 0..20 {
            b.add_osdi_instance("PSP103_mock", &[], &[], &[], &[d, s], 27.)?;
        }
        let c = b.build()?;
        let sweep = |k, workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let points = c.ranked_noise_sweep(&[1.], (d, s), "test", k, workers, &Backend::Auto)?;
            let point = &points[0].point;
            assert!(point.output_psd > 0. && point.input_psd.is_finite());
            Ok([point.output_psd, point.input_psd].map(f64::to_bits))
        };
        // Ranking forces the independent recorded-tape path even at one frequency.
        let reference = sweep(1, 1)?;
        for workers in [1, 20] {
            assert_eq!(sweep(0, workers)?, reference);
            assert_eq!(sweep(1, workers)?, reference);
        }
        Ok(())
    }

    #[test]
    fn worker_rebinds_native_slots_after_switch_rewiring() -> Result<()> {
        // The two switch positions bracket d in lexical order.
        let build = |terminal: &str| -> Result<Circuit> {
            let mut deck = crate::parse_spice_str(&format!(
                "worker slots\nRa a 0 1k\nRd d 0 1k\nRb f 0 1k\nVg g 0 1\n.model dut mos4\nM1 d g 0 0 dut\nS1 g {terminal} g 0 sw\n.model sw SW(ron=1 roff=1meg)"
            ), None)?;
            deck.libraries.push(mock_mos().into());
            unsafe { deck.build_circuit() }
        };
        let slots = |c: &Circuit| {
            c.workspace.lock().unwrap().native.as_ref().unwrap().devices[0]
                .slots
                .clone()
        };
        let mut c = build("a")?;
        let original = slots(&c);
        assert!(Arc::ptr_eq(&original, &slots(&c.worker_clone()?)));

        // Rewiring preserves the number of matrix entries but moves their CSC slots.
        c.switch_mut(0).n = c.node("f").unwrap();
        let rebound = slots(&c.worker_clone()?);
        let reference = slots(&build("f")?);
        assert_ne!(original.static_slots, reference.static_slots);
        assert_eq!(rebound.static_slots, reference.static_slots);
        Ok(())
    }

    #[test]
    fn shorted_device_source_preserves_history_and_reserves_its_stream() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let out = b.node("out");
        b.capacitor(p, GROUND, 1.);
        b.capacitor(out, GROUND, 1.);
        let c = b.build()?;
        let end = 1e-9;
        let sources = [(p, p, 1e100), (out, GROUND, 2.)];
        let mut history = c.initial();
        history[p.0] = 1.;
        let config = crate::Config {
            white_noise_seed: Some(7),
            ..Default::default()
        };
        c.add_white_noise(&config, 0.0..end, &c.initial(), &sources, 1., &mut history)?;
        // Adding and subtracting the shorted source would round away the 1.
        assert_eq!(history[p.0], 1.);
        assert_eq!(
            history[out.0],
            crate::noise::sqrt_seconds(crate::noise::wiener(7, 2, 0., end))
        );
        Ok(())
    }

    #[test]
    fn shorted_switch_preserves_capacitor_history_and_next_switch_stream() -> Result<()> {
        let c = crate::parse_netlist("C1 p 0 1\nC2 out 0 1\nV1 ctrl 0 0\nS1 p p ctrl 0 sw\nS2 out 0 ctrl 0 sw\n.model sw SW(ron=1 roff=2)")?;
        let p = c.node("p").unwrap();
        let out = c.node("out").unwrap();
        let mut x = c.initial();
        x[p.0] = 1e-100;
        let mut history = c.charges(&x)?;
        assert_eq!(history[p.0], 1e-100);
        let end = 1e-9;
        let config = crate::Config {
            white_noise_seed: Some(7),
            ..Default::default()
        };
        c.add_white_noise(&config, 0.0..end, &x, &[], 1., &mut history)?;
        assert_eq!(history[p.0], 1e-100);
        let density = c.switch_noise(1, &c.switches[1]).2;
        assert_eq!(
            history[out.0],
            (0.5 * density).sqrt()
                * crate::noise::sqrt_seconds(crate::noise::wiener(7, 2, 0., end))
        );
        Ok(())
    }

    #[test]
    fn periodic_analyses_require_memoryless_unlimited_outputs() -> Result<()> {
        use crate::adjoint::AdjointTape;
        use crate::floquet::{ForcedOrbit, Shooting};

        let mut deck = crate::parse_spice_str(
            "limiter versus hidden state\n.model dut mos4\nM1 d g 0 0 dut\nVd d 0 0.1\nVg g 0 0.2",
            None,
        )?;
        deck.libraries.push(mock_mos().into());
        let base = unsafe { deck.build_circuit()? };
        let shooting = Shooting {
            period: 1e-9,
            max_newton: 2,
            atol: 1e-9,
            rtol: 1e-6,
        };
        // Mode 0 uses fetlim scratch, mode 1 accumulates private state,
        // mode 2 remembers falling gate bias, and mode 3 leaks limiter history.
        for mode in [0., 1., 2., 3.] {
            let circuit = base.worker_clone_with_recipe(&[(0, "stateful_mode", mode)])?;
            assert_eq!(circuit.native_snapshot().unwrap().len(), 1);
            assert_eq!(circuit.periodic_memoryless(), mode == 0.);
            assert!(!circuit.pure_osdi_transient() && !circuit.core.replayable_limiters);
            let cfg = Config {
                adaptive: false,
                method: crate::Method::BackwardEuler,
                initial_step: shooting.period,
                max_step: shooting.period,
                ..Config::default()
            };
            let mut sim = Simulator::new(circuit, cfg, vec![], true)?;
            let epoch = sim.circuit.native_snapshot().unwrap()[0].1.epoch();
            let orbit = ForcedOrbit::shoot(&sim, shooting);
            assert_eq!(epoch, sim.circuit.native_snapshot().unwrap()[0].1.epoch());
            let tape = AdjointTape::record(&mut sim, shooting.period);
            if mode == 0. {
                assert!(orbit?.closure_error() <= 1.);
                tape?;
                crate::adjoint::CellTape::record(
                    &mut sim,
                    2. * shooting.period,
                    &[],
                    |_, _| vec![],
                )
                .map_err(|e| error(e.to_string()))?;
                assert_eq!(sim.time, 2. * shooting.period);
            } else {
                let hb = sim.circuit.harmonic_balance(1e9, 9).unwrap_err();
                assert!(hb.to_string().contains("memoryless OSDI"));
                assert!(orbit.err().unwrap().to_string().contains("memoryless"));
                assert!(tape.err().unwrap().to_string().contains("hidden state"));
                assert_eq!(sim.time, 0.);
            }
        }
        Ok(())
    }

    #[test]
    fn limiter_only_parameter_gradient_uses_dc_and_transient_laws() -> Result<()> {
        use crate::adjoint::{AdjointTape, ParamSpec, ScopedParam};
        let mut deck = crate::parse_spice_str(
            "analysis-dependent MOS\n.model dut mos4\nM1 d g 0 0 dut stateful_mode=4\nR1 supply d 500\nVdd supply 0 1\nVg g 0 1",
            None,
        )?;
        deck.libraries.push(mock_mos().into());
        let c = unsafe { deck.build_circuit()? };
        let d = c.node("d").unwrap();
        let cfg = Config {
            method: crate::Method::TrBdf2,
            adaptive: false,
            initial_step: 0.1,
            max_step: 0.1,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg.clone(), vec![], true)?;
        let (dc, _) = c.jacobians(0., &sim.x)?;
        let (tran, _) = c.transient_jacobians(0., &sim.x)?;
        assert!((dc.get(d.0, d.0) - tran.get(d.0, d.0)).abs() > 1e-3);
        // Even a failed shot must restore the entry image, including a bias
        // evaluation made since the last accepted step.
        let epoch = c.native_snapshot().unwrap()[0].1.epoch();
        let failed = crate::floquet::ForcedOrbit::shoot(
            &sim,
            crate::floquet::Shooting {
                period: 0.3,
                max_newton: 0,
                atol: 1e-10,
                rtol: 1e-8,
            },
        );
        assert!(failed.err().unwrap().to_string().contains("did not close"));
        assert_eq!(epoch, c.native_snapshot().unwrap()[0].1.epoch());
        let tape = AdjointTape::record(&mut sim, 0.3)?;
        let mut objective = vec![0.; sim.x.len()];
        objective[d.0] = 1.;
        let step = 1e-5;
        let params = [ParamSpec {
            instance: 0,
            name: "delvto".into(),
            step,
        }];
        let grad = tape.param_gradient(&objective, &params, 1)?[0];
        let mut cell_sim = Simulator::new(c.worker_clone()?, cfg.clone(), vec![], true)?;
        let cell = crate::adjoint::CellTape::record(&mut cell_sim, 0.3, &[], |_, _| vec![])
            .map_err(|e| error(e.to_string()))?;
        let cell_grad = cell
            .param_gradient(&objective, &params, 1, cell.path())
            .map_err(|e| error(e.to_string()))?[0];
        let model_param = ScopedParam {
            scope: ParamScope::Model,
            ..ScopedParam::from(&params[0])
        };
        let cell_model_grad = cell
            .param_gradient_scoped(&objective, &[model_param], 1, cell.path())
            .map_err(|e| error(e.to_string()))?[0];
        let endpoint = |delta| -> Result<f64> {
            let worker = c.worker_clone_with_recipe(&[(0, "delvto", delta)])?;
            let mut sim = Simulator::new(worker, cfg.clone(), vec![], true)?;
            sim.advance(0.3)?;
            Ok(sim.voltage(d))
        };
        let fd = (endpoint(step)? - endpoint(-step)?) / (2. * step);
        for g in [grad, cell_grad, cell_model_grad] {
            assert!(fd.abs() > 0.1 && (g - fd).abs() < 1e-6, "{g} vs {fd}");
        }
        Ok(())
    }

    #[test]
    fn hierarchical_native_rows_and_steps_match_flat_bits() -> Result<()> {
        use crate::{SpiceLine, SpiceTemplate};
        let input = ".subckt cell gate rd=10
            Rload supply drain 100
            M1 drain gate 0 0 device rd={rd}
            Vsense probe drain 0
            Rprobe probe 0 1k
            .ends
            .global supply
            .model device mos4
            Vdd supply 0 1
            Vg gate 0 pwl(0 0.5 1m 0.8)
            Xa gate cell
            Xb gate cell
            Xc gate cell rd=0
            Xd 0 cell";
        let template = SpiceTemplate::from_lines(
            input
                .lines()
                .map(|line| SpiceLine {
                    text: line.trim().into(),
                    source: None,
                })
                .collect(),
        )?;
        let build = |mut deck: crate::SpiceDeck| {
            deck.libraries.push(mock_mos().into());
            unsafe { deck.build_circuit() }
        };
        let compact = build(template.point(0)?)?;
        let flat = build(template.point_flat(0)?)?;
        let layouts = &compact.core.layouts;
        assert!(Arc::ptr_eq(&layouts[0].layout, &layouts[1].layout));
        assert_ne!(layouts[0].rows, layouts[1].rows);
        for i in [2, 3] {
            assert!(!Arc::ptr_eq(&layouts[0].layout, &layouts[i].layout));
        }
        // Ten terminal rows, then Vdd and Vg. Each M1 internal
        // precedes its Vsense branch unless the drain collapses.
        for (i, cell) in ["xa", "xb", "xc", "xd"].iter().enumerate() {
            let drain = compact.node(&format!("{cell}.drain")).unwrap();
            let di = compact.osdi_node(i, "di").unwrap();
            assert_eq!(drain.0, 2 + 2 * i);
            assert_eq!(di.0, [12, 14, drain.0, 17][i]);
            assert_eq!(Some(di), flat.osdi_node(i, "di"));
            let branch = format!("{cell}.vsense");
            assert_eq!(compact.branch(&branch), Some(Node([13, 15, 16, 18][i])));
            assert_eq!(compact.branch(&branch), flat.branch(&branch));
        }
        let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(
            bits(&compact.dc(0., &Backend::Auto)?),
            bits(&flat.dc(0., &Backend::Auto)?)
        );
        let simulate = |c| {
            Simulator::new(
                c,
                Config {
                    initial_step: 1e-5,
                    max_step: 1e-5,
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let mut a = simulate(compact.worker_clone()?)?;
        let mut b = simulate(flat)?;
        let stop = 1e-4;
        while a.time < stop {
            let (x, _) = a.step(stop)?;
            let (y, _) = b.step(stop)?;
            assert_eq!(x.end.to_bits(), y.end.to_bits());
            assert_eq!(bits(&x.stage), bits(&y.stage));
            assert_eq!(bits(&x.last), bits(&y.last));
        }
        Ok(())
    }

    #[test]
    fn local_tnom_follows_native_model_scope_across_workers() -> Result<()> {
        let mut deck = crate::parse_spice_str(
            "local native temperatures
             .options temp=25 tnom=30
             .model global resistor
             .subckt cell p ref=50
             .model local resistor
             .model fixed resistor(tnom=35)
             .model plain mos4
             .subckt leaf a
             .options tnom=12
             N1 a 0 local
             .ends
             Xleaf p leaf
             N2 p 0 fixed
             M1 p 0 0 0 plain rd=0
             .options tnom={ref}
             .ends
             Xhot h cell
             Xcold c cell ref=10
             N3 g 0 global
             Vh h 0 1
             Vc c 0 1
             Vg g 0 1",
            None,
        )?;
        deck.libraries.push(mock_fixture::compile_mock("tnom"));
        deck.libraries.push(mock_mos().into());
        let builder = unsafe { deck.circuit_builder()? };
        // Even a descriptor without a TNOM parameter receives the local
        // simulator option. Explicit model parameters remain independent.
        let nominal: Vec<_> = builder
            .libraries
            .recipes
            .iter()
            .map(|(r, _)| r.tnom_c)
            .collect();
        assert_eq!(nominal, [30., 10., 10., 10., 50., 50., 50.].map(Some));
        let c = builder.build()?;
        let run = |c: Circuit, workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            let current = |tnom: f64| -1e-3 / (1. + 0.004 * (25. - tnom));
            for (branch, expected) in [
                ("vh", current(50.) + current(35.)),
                ("vc", current(10.) + current(35.)),
                ("vg", current(30.)),
            ] {
                let got = x[c.branch(branch).unwrap().0];
                assert!(
                    (got - expected).abs() < 1e-14,
                    "{branch} {got} vs {expected}"
                );
            }
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(c.worker_clone()?, 1)?, run(c, 20)?);
        Ok(())
    }

    #[test]
    fn source_scale_tracks_dc_trials_at_identical_bias() -> Result<()> {
        for count in [1, 256] {
            let mut b = CircuitBuilder::with_mock_model("simparam")?;
            let p = b.node("p");
            for _ in 0..count {
                b.add_osdi_instance(
                    "simparam",
                    &[],
                    &[("key".into(), "sourceScaleFactor".into())],
                    &[],
                    &[p, GROUND],
                    27.,
                )?;
            }
            let c = b.build()?;
            for workers in [1, 4, 8] {
                c.set_osdi_workers(workers);
                for alpha in [1., 0., 0.25, 0.875, 1.] {
                    let terms = DcTerms {
                        alpha,
                        ..DcTerms::CLEAN
                    };
                    let (flow, _, _) = c.terminal_balance(0., &[1.], terms, false)?;
                    assert_eq!(flow[p.0], count as f64 * alpha);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn simparams_invalidate_setup_checkpoint_and_prefix() -> Result<()> {
        use crate::incremental_cache::{PrefixCacheKey, PrefixInputs};
        let lib = mock_fixture::compile_mock("simparam");
        let mut cache = DeckModelCache::default();
        let mut checkpoints = std::collections::BTreeSet::new();
        let mut prefixes = std::collections::HashSet::new();
        for (option, reference) in [
            ("", [1e-4, 1e-28, 0.]),
            ("reltol=2e-4", [2e-4, 1e-28, 0.]),
            ("epsmin=3e-28", [1e-4, 3e-28, 0.]),
            ("iniLim=1", [1e-4, 1e-28, 1.]),
        ] {
            let mut deck = crate::parse_spice_str(
                &format!("simparams\n.options temp=27 {option}\nI1 0 p 3\n.end"),
                None,
            )?;
            deck.libraries.push(lib.clone());
            // SAFETY: the local fixture is the only library.
            let mut b = unsafe { deck.circuit_builder_cached(&mut cache)? };
            let p = b.node("p");
            for key in ["reltol", "epsmin", "iniLim"] {
                b.add_osdi_instance(
                    "simparam",
                    &[],
                    &[("key".into(), key.into())],
                    &[],
                    &[p, GROUND],
                    27.,
                )?;
            }
            let c = b.build()?;
            let bias = c.dc(0., &Backend::Auto)?;
            for (i, expected) in reference.into_iter().enumerate() {
                assert_eq!(c.dc_opvars(i, &bias, ["value"])?, [Some(expected)]);
            }
            assert!(checkpoints.insert(c.checkpoint_key(true)?.1 .0));
            let sim = Simulator::new(c, Config::default(), vec![], true)?;
            assert!(prefixes.insert(PrefixCacheKey::compute(&sim, 0., &PrefixInputs::default())?));
        }
        Ok(())
    }

    #[test]
    fn native_tnom_defaults_survive_cache_and_worker_rebuilds() -> Result<()> {
        let lib = mock_fixture::compile_mock("tnom");
        let mut cache = DeckModelCache::default();
        let mut keys = Vec::new();
        for (temp, option, card, nominal, given) in [
            (25., "", "", 25., 0.),
            (25., "tnom=27", "", 27., 1.),
            (25., "tnom=40", "", 40., 1.),
            (25., "tnom=40", "tnom=35", 35., 1.),
            (45., "", "", 25., 0.),
            (25., "", "", 25., 0.),
        ] {
            let mut deck = crate::parse_spice_str(&format!(
                "native temperature\n.options temp={temp} {option}\nV1 p 0 1\nN1 p 0 dut\n.model dut resistor({card})"
            ), None)?;
            deck.libraries.push(lib.clone());
            let c = unsafe { deck.circuit_builder_cached(&mut cache)? }.build()?;
            let (_, params) = c.checkpoint_key(true)?;
            keys.push(params.0);
            let mut currents = Vec::new();
            for (workers, circuit) in [(1, c.worker_clone()?), (20, c)] {
                circuit.set_osdi_workers(workers);
                let x = circuit.dc_op(0., &circuit.initial(), &Backend::Auto)?;
                let current = x[circuit.branch("v1").unwrap().0];
                let flag = circuit.dc_opvars(0, &x, ["given"])?[0];
                assert_eq!(flag, Some(given), "{option} {card} current={current}");
                let expected = -1e-3 / (1. + 0.004 * (temp - nominal));
                assert!(
                    (current - expected).abs() < 1e-14,
                    "{current} vs {expected}"
                );
                currents.push(current.to_bits());
                let (_, rebuilt) = circuit.checkpoint_key(true)?;
                assert_eq!(rebuilt.0, params.0);
            }
            assert_eq!(currents[0], currents[1]);
        }
        assert_ne!(keys[0], keys[1]);
        assert_eq!(keys.first(), keys.last());
        Ok(())
    }

    #[test]
    fn driven_pins_do_not_qualify_an_unknown_four_terminal_model_for_secants() -> Result<()> {
        let mut deck = crate::parse_spice_str(
            "mock transfer\n.model device mos4\nVg g 0 0\nVd d 0 1\nM1 d g 0 0 device rd=0",
            None,
        )?;
        deck.libraries.push(mock_mos().into());
        let c = unsafe { deck.build_circuit()? };
        assert!(!c.can_predict_dc());
        Ok(())
    }

    #[test]
    fn deck_sha256_checks_cold_loads_cached_builds_and_worker_pins() -> Result<()> {
        let path = mock_fixture::compile_mock("mos4");
        let mut deck = crate::parse_spice_str(
            "checked deck\n.model device mos4\nM1 d g 0 0 device rd=0",
            None,
        )?;
        deck.libraries.push(path.clone());
        let digest = OsdiLibrary::file_sha256(&path).unwrap();
        let wrong = "0".repeat(64);
        let good = BTreeMap::from([(path.clone(), digest.clone())]);
        let bad = BTreeMap::from([(path.clone(), wrong.clone())]);
        let mut cache = DeckModelCache::default();
        let build = |cache: &mut DeckModelCache, receipts| unsafe {
            deck.circuit_builder_cached_with_sha256(cache, Some(receipts))
        };
        assert!(
            matches!(build(&mut cache, &bad), Err(e) if e.to_string().contains("SHA-256 mismatch"))
        );
        assert!(cache.library(&path).is_none());
        assert!(unsafe { deck.build_circuit_with_sha256(Some(&bad)) }.is_err());
        let first = build(&mut cache, &good)?;
        let handle = &first.libraries.loaded[0].library;
        assert_eq!(handle.sha256(), Some(digest.as_str()));
        assert!(
            matches!(build(&mut cache, &bad), Err(e) if e.to_string().contains("SHA-256 mismatch"))
        );
        let again = build(&mut cache, &good)?;
        assert!(Arc::ptr_eq(handle, &again.libraries.loaded[0].library));

        let mut worker = DeckModelCache::default();
        assert!(worker
            .register_library_with_sha256(&path, handle, Some(&wrong))
            .is_err());
        assert!(worker.library(&path).is_none());
        worker.register_library_with_sha256(&path, handle, Some(&digest))?;
        assert!(worker.library_with_sha256(&path, Some(&wrong)).is_err());
        assert!(build(&mut worker, &bad).is_err());
        let legacy = unsafe { deck.circuit_builder_cached(&mut worker)? };
        assert!(Arc::ptr_eq(handle, &legacy.libraries.loaded[0].library));

        let other = unsafe { OsdiLibrary::load(mock_fixture::compile_mock("diode")) }
            .map_err(native_error)?;
        let mut stale = DeckModelCache::default();
        stale.register_library(&path, &other);
        assert!(stale
            .register_library_with_sha256(&path, handle, Some(&digest))
            .is_err());
        assert!(build(&mut stale, &good).is_err());

        let mut direct = CircuitBuilder::new();
        assert!(unsafe { direct.load_osdi_library_with_sha256(&path, Some(&wrong)) }.is_err());
        assert!(direct.libraries.loaded.is_empty());
        unsafe { direct.load_osdi_library_with_sha256(&path, Some(&digest))? };
        assert!(Arc::ptr_eq(handle, &direct.libraries.loaded[0].library));
        Ok(())
    }

    #[test]
    fn sweep_reuses_configured_model_and_allocates_private_instances() -> Result<()> {
        let mut deck = crate::parse_spice_str(
            "mock sweep\n.model device mos4\nM1 d g 0 0 device rd=0",
            None,
        )?;
        deck.libraries.push(mock_mos().into());
        let mut cache = DeckModelCache::default();
        let first = unsafe { deck.circuit_builder_cached(&mut cache)? };
        let image = first.arenas[0].snapshot();
        let model = Arc::downgrade(first.arenas[0].configured_model());
        drop(first);
        deck.options.insert("temp".into(), "80".into());
        let mut second = unsafe { deck.circuit_builder_cached(&mut cache)? };
        assert!(Arc::ptr_eq(
            &model.upgrade().unwrap(),
            second.arenas[0].configured_model()
        ));
        assert!(second.arenas[0].restore(&image).is_err());
        deck.options.insert("tnom".into(), "90".into());
        let changed = unsafe { deck.circuit_builder_cached(&mut cache)? };
        assert!(!Arc::ptr_eq(
            second.arenas[0].configured_model(),
            changed.arenas[0].configured_model()
        ));
        Ok(())
    }

    #[test]
    fn thermal_storage_cannot_cancel_an_electrical_charge_defect() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        unsafe { builder.load_osdi_library(mock_fixture::compile_mock("domains"))? };
        let pins = [builder.node("p"), GROUND, builder.node("theta")];
        builder.add_osdi_instance("domains", &[], &[], &[], &pins, 27.)?;
        let fault = [("fault".into(), 1.)];
        assert_eq!(
            builder.add_osdi_instance("domains", &[], &[], &fault, &pins, 27.),
            Err(native_error(zams_osdi::OsdiError::ChargeNotConserved {
                max_col_sum: 1e-13
            }))
        );
        Ok(())
    }

    #[test]
    fn tral_arena_stats_count_shared_probes_repairs_and_cache_hits() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("time_charge"))? };
        let p = b.node("p");
        for _ in 0..2 {
            b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
        }
        let mut c = b.build()?;
        let mut x = c.initial();
        let work = |active_evals, latent_hits| TralArenaStats {
            active_evals,
            latent_hits,
        };
        c.charges_at(0., &x)?;
        c.charges_at(0., &x)?;
        assert_eq!(c.tral_arena_stats(), [work(1, 0); 2]);

        c.configure_tral(Some(Default::default()));
        assert_eq!(c.tral_arena_stats(), [work(0, 0); 2]);
        c.begin_tral(None, 0., false);
        c.charges_at(0., &x)?;
        let first = c.finish_tral().unwrap();
        c.begin_tral(Some(&first), 0.5, false);
        x[p.0] = 1e-4;
        let mut q = c.truncation_charges(0.5, &x)?;
        // Both anchors hit, but only the first arena runs the time probe.
        assert_eq!(c.tral_arena_stats(), [work(2, 1), work(1, 1)]);
        let second = c.finish_tral().unwrap();
        c.begin_tral(Some(&second), 1., true);
        c.repair_tral_history(&Default::default(), 0.5, &x.into(), &mut q)?;
        assert_eq!(c.tral_arena_stats(), [work(3, 1), work(2, 1)]);
        assert_eq!(c.tral_stats().total_device_evals, 7);
        Ok(())
    }

    #[test]
    fn tral_certified_defect_wakes_only_the_failed_row_zero_ulp() -> Result<()> {
        let mut b = delayed_resistor("quadratic")?;
        b.set_osdi_bypass(false);
        b.set_tral_local_wake(true);
        let count = 256;
        for i in 0..count {
            let p = b.node(&format!("p{i}"));
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        }
        let circuit = b.build()?;
        let hot = 129;
        let target = 5e-7;
        let run = |workers, tral| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.configure_tral(tral);
            let zero = vec![0.; count];
            c.begin_tral(None, 0., false);
            c.charges_at(0., &zero)?;
            let image = c.finish_tral();
            c.begin_tral(image.as_ref(), 1., false);
            let mut history = zero.clone();
            // Only this weak node has a charge defect. Its current
            // imbalance passes abstol but the voltage correction fails.
            history[hot] = target * 2f64.powi(-26);
            let (x, _) = c
                .factored_stage(
                    1.,
                    &zero,
                    2f64.powi(20),
                    &history,
                    &Backend::Sparse,
                    &mut None,
                )
                .map_err(|e| e.cause)?;
            let next = c.finish_tral();
            let stats = c.tral_stats();
            let work = c.tral_arena_stats();
            if let Some(old) = image {
                let next = next.unwrap();
                assert_eq!((stats.defect_wakes, stats.wake_events), (1, 1));
                for i in 0..count {
                    assert_eq!(
                        Arc::ptr_eq(
                            old.anchors[i].as_ref().unwrap(),
                            next.anchors[i].as_ref().unwrap()
                        ),
                        i != hot
                    );
                }
                assert!(work[0].latent_hits > work[hot].latent_hits);
            } else {
                assert!(next.is_none());
                assert_eq!(
                    (stats.latent_hits, stats.wake_events, stats.defect_wakes),
                    (0, 0, 0)
                );
            }
            Ok((
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                stats,
                work,
            ))
        };
        let certified = Some(TralConfig {
            certify: true,
            ..Default::default()
        });
        let off = run(1, None)?;
        assert_eq!(off, run(4, None)?);
        let on = run(1, certified)?;
        assert_eq!(on, run(4, certified)?);
        // Without certification Newton accepts the first sub-abstol
        // update. Certification refines just the weak node.
        assert_eq!(off.0[hot], target.to_bits());
        assert!(f64::from_bits(on.0[hot]) < 0.75 * target);
        for i in (0..count).filter(|&i| i != hot) {
            assert_eq!(off.0[i], on.0[i]);
        }
        Ok(())
    }

    #[test]
    fn tral_supported_wake_repairs_only_incident_history_and_rolls_back() -> Result<()> {
        use crate::integrate::{ChargeHistory, ChargeSample};
        let mut b = delayed_resistor("quadratic")?;
        let p = b.node("p");
        let q = b.node("q");
        for pin in [p, q, p] {
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.set_tral_local_wake(true);
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let cfg = TralConfig::default();
        let v = 2f64.powi(-13);
        let mut image = None;
        let mut samples = Vec::new();
        for t in [0., 1., 2.] {
            let x: Arc<[f64]> = [t * v, t * v].into();
            n.begin_trial(cfg, image.as_ref(), t, false);
            n.eval(t, &x, EvalMode::SAMPLE, 0., false)?;
            let q = [0., 0.]
                .into_iter()
                .chain(n.local_charge.iter().copied())
                .collect::<Vec<_>>();
            assert_eq!(q, [0.; 5]);
            samples.push(ChargeSample {
                time: t,
                x,
                q: q.into(),
            });
            image = n.finish_trial();
        }
        let start = samples.pop().unwrap();
        let history = ChargeHistory::One(samples.pop().unwrap());
        let image = image.unwrap();
        for workers in [1, 4] {
            n.set_workers(workers);
            n.begin_trial(cfg, Some(&image), 3., false);
            n.eval(3., &start.x, EvalMode::SAMPLE, 0., true)?;
            assert!(n.baseline.valid && n.sample_affine);
            assert!(!n.wake_latent_on_rows(Some(&[false; 2])));
            assert!(n.wake_latent_on_rows(Some(&[true, false])));
            assert!(!n.wake_latent_on_rows(Some(&[true, false])));
            assert!(!n.baseline.valid && n.generation.is_none());
            assert!(n.has_latent() && !n.can_check_chord());
            // Same bias and time must miss the cached affine sample.
            n.eval(3., &start.x, EvalMode::SAMPLE, 0., false)?;
            let exact = |v: f64| 2f64.powi(-20) * v * v;
            let now = exact(2. * v);
            assert_eq!(n.local_charge, [now, 0., now]);
            let mut q0 = start.q.clone();
            let repaired = n
                .repair_history(&history, start.time, &start.x, &mut q0)?
                .unwrap();
            assert_eq!(&*q0, &[0., 0., now, 0., now]);
            assert_eq!(&*repaired[0].q, &[0., 0., exact(v), 0., exact(v)]);
            assert_eq!(&*history[0].q, &[0.; 5]);
            assert_eq!(&*start.q, &[0.; 5]);
            n.discard_trial();
            n.begin_trial(cfg, Some(&image), 3., false);
            n.eval(3., &start.x, EvalMode::SAMPLE, 0., false)?;
            assert_eq!(n.local_charge, [0.; 3]);
            assert!(n.active_columns.is_empty());
            let retry = n.finish_trial().unwrap();
            assert!(Arc::ptr_eq(&retry.anchors, &image.anchors));
        }
        Ok(())
    }

    #[test]
    fn tral_selection_error_merges_partial_work_and_skips_unstarted_jobs() -> Result<()> {
        for workers in [1, 20] {
            let mut b = CircuitBuilder::with_mock_model("time_charge")?;
            let p = b.node("p");
            for _ in 0..2 * LATENT_DEVICES + 1 {
                b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
            }
            let mut c = b.build()?;
            c.set_osdi_workers(workers);
            c.configure_tral(Some(Default::default()));
            let x = c.initial();
            c.begin_tral(None, 0., false);
            c.charges_at(0., &x)?;
            let image = c.finish_tral().unwrap();
            c.begin_tral(Some(&image), 0.5, false);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            n.reset_tral_stats(Default::default());
            // Force independent probes and fail the second one's layout check.
            // With two lanes, job 1 completes and job 2 stays queued behind 0.
            for d in &mut n.devices {
                d.same_as_previous = false;
            }
            n.devices[1].local.clear();
            assert!(n
                .eval(0.5, &x, EvalMode::SAMPLE, c.core.gmin, false)
                .is_err());
            assert_eq!(n.trial.as_ref().unwrap().checked_time_bits, None);
            let done = if workers == 1 {
                1
            } else {
                1 + LATENT_DEVICES as u64
            };
            let counts = n.tral_arena_stats();
            assert_eq!(counts.iter().map(|s| s.active_evals).sum::<u64>(), done);
            assert_eq!(counts.iter().map(|s| s.latent_hits).sum::<u64>(), done);
            assert_eq!(n.tral_stats.active_evals, done);
            assert_eq!(n.tral_stats.latent_hits, done);
            assert_eq!(n.tral_stats.total_device_evals, 2 * done);
            n.devices[1].local.push(0.);
            n.eval(0.5, &x, EvalMode::SAMPLE, c.core.gmin, false)?;
            assert_eq!(
                n.tral_stats.total_device_evals,
                2 * (done + counts.len() as u64)
            );
        }
        Ok(())
    }

    #[test]
    fn tral_anchor_chunks_keep_shared_rail_order_and_local_zero_bits() -> Result<()> {
        let mut b = delayed_resistor("quadratic")?;
        let rail = b.node("rail");
        for i in 0..20 * LATENT_DEVICES + 3 {
            let pin = b.node(&format!("p{i}"));
            let other = if i % 7 == 0 { GROUND } else { rail };
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, other], 27.)?;
        }
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let mut x: Vec<_> = (0..n.x.len()).map(|i| (i % 37) as f64 / 43.).collect();
        x[rail.0] = 0.;
        let config = TralConfig {
            enable_incremental_scatter: false,
            ..Default::default()
        };
        n.begin_trial(config, None, 0., false);
        n.eval(0., &x, EvalMode::SAMPLE, 0., false)?;
        let mut image = n.finish_trial().unwrap();
        // Local storage is copied verbatim, even though the global charge
        // reduction starts at positive zero.
        let anchors = Arc::get_mut(&mut image.anchors).unwrap();
        Arc::get_mut(anchors[0].as_mut().unwrap()).unwrap().rows[0][2] = -0.;
        let mut f = vec![0.; x.len()];
        let mut q = f.clone();
        let mut scale = f.clone();
        let mut jr = vec![0.; n.jr.len()];
        let mut jq = vec![0.; n.jq_csc.len()];
        let mut local = Vec::new();
        for (d, a) in n.devices.iter().zip(image.anchors.iter()) {
            let a = a.as_ref().unwrap();
            for ((&r, &qr), &[_, flow, charge]) in
                d.slots.rows.iter().zip(&d.slots.charge_rows).zip(&a.rows)
            {
                f[r] += flow;
                scale[r] += flow.abs();
                inject(&mut q, qr, charge);
                local.push(charge);
            }
            for term in &a.terms {
                jr[term.static_slot] += term.jr;
                if let Some(slot) = term.charge_slot {
                    jq[slot] += term.jq;
                }
            }
        }
        for workers in [1, 20] {
            n.set_workers(workers);
            n.begin_trial(config, Some(&image), 1., false);
            n.eval(1., &x, EvalMode::SAMPLE, 0., true)?;
            assert!(n.active_columns.is_empty());
            for (actual, expected) in [
                (&n.f, &f),
                (&n.q, &q),
                (&n.local_charge, &local),
                (&n.current_scale, &scale),
                (&n.jr, &jr),
                (&n.jq_csc, &jq),
            ] {
                assert!(same_state(actual, expected), "{workers} workers");
            }
            assert_eq!(n.local_charge[0].to_bits(), (-0_f64).to_bits());
        }
        Ok(())
    }

    #[test]
    fn tral_colors_combined_matches_scalar_after_partial_wake() -> Result<()> {
        let mut b = delayed_resistor("quadratic")?;
        let quiet = b.node("quiet");
        let ramp = b.node("ramp");
        let common = b.node("common");
        // The first writer to the shared diagonal stays latent. The
        // following writer wakes, then a rejected trial is retried at
        // the old bias. The final coefficient stresses rail rounding.
        for i in 0..1280 {
            let pin = if i % 2 == 0 { quiet } else { ramp };
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, common], 27.)?;
        }
        let c = b.build()?;
        let mut x = c.initial();
        x[quiet.0] = 0.125;
        x[ramp.0] = 0.25;
        x[common.0] = -0.;
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        n.begin_trial(Default::default(), None, 0., false);
        n.eval(0., &x, EvalMode::SAMPLE, 0., false)?;
        let image = n.finish_trial().unwrap();
        let pool = n.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let mut run = |n: &mut Native, workers, incremental| -> Result<_> {
            n.set_workers(workers);
            let cfg = TralConfig {
                enable_incremental_scatter: incremental,
                ..Default::default()
            };
            let mut bits = Vec::new();
            for retry in [false, true] {
                n.begin_trial(cfg, Some(&image), 1., false);
                let mut bias = x.clone();
                for k in [4., 8., 16., 17.3] {
                    if !retry && k == 8. {
                        bias[ramp.0] += 0.125;
                    }
                    n.eval_stamp(
                        1.,
                        &bias,
                        EvalMode {
                            limit: true,
                            ..EvalMode::SAMPLE
                        },
                        0.,
                        true,
                        &mut arenas,
                        StampForm::TransientDelta(k),
                    )?;
                    assert!(n.combined_jacobian);
                    assert!(n.has_latent());
                    assert_eq!(n.active_columns.is_empty(), retry || k == 4.);
                    let slope = |v| 2f64.powi(-26) + k * 2f64.powi(-19) * v;
                    let diag = n.devices[0].slots.static_slots.last().unwrap().1;
                    if k <= 16. {
                        assert_eq!(n.jr[diag], 640. * (slope(x[quiet.0]) + slope(bias[ramp.0])));
                    }
                    for values in [&n.f, &n.q, &n.lr, &n.lq, &n.jr] {
                        bits.extend(values.iter().map(|v| v.to_bits()));
                    }
                }
                n.discard_trial();
            }
            Ok(bits)
        };
        for incremental in [false, true] {
            let colors = n.colors.take().unwrap();
            let expected = run(n, 1, incremental)?;
            n.colors = Some(colors);
            for workers in [1, 20] {
                assert_eq!(run(n, workers, incremental)?, expected);
            }
        }
        Ok(())
    }

    #[test]
    fn tral_arena_stats_follow_instance_order_and_match_across_workers() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("tnom"))? };
        let fixed = b.node("fixed");
        let ramp = b.node("ramp");
        let h = 2f64.powi(-30);
        let end = 8. * h;
        b.voltage(fixed, GROUND, Source::Dc(0.1));
        b.voltage(ramp, GROUND, Source::Pwl(vec![(0., 0.), (end, 0.003)]));
        // Two independent scatter batches. Only the ramp leaves its trust region.
        for pin in [fixed, ramp] {
            for _ in 0..16 {
                b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 25.)?;
            }
        }
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    osdi_workers,
                    tral: Some(Default::default()),
                    adaptive: false,
                    initial_step: h,
                    max_step: h,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let mut trace = Vec::new();
            while sim.time < end {
                let (s, _) = sim.step(end)?;
                trace.extend([s.middle.to_bits(), s.end.to_bits()]);
                trace.extend(s.stage.iter().chain(s.last.iter()).map(|v| v.to_bits()));
            }
            let arenas = sim.tral_arena_stats();
            let total = sim.tral_stats();
            assert_eq!(arenas.len(), 32);
            assert!(arenas[..16].iter().all(|s| *s == arenas[0]));
            assert!(arenas[16..].iter().all(|s| *s == arenas[16]));
            assert!(arenas[0].latent_hits > arenas[16].latent_hits);
            assert!(arenas[0].active_evals < arenas[16].active_evals);
            assert_eq!(
                arenas.iter().map(|s| s.active_evals).sum::<u64>(),
                total.active_evals
            );
            assert_eq!(
                arenas.iter().map(|s| s.latent_hits).sum::<u64>(),
                total.latent_hits
            );
            Ok((trace, arenas))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn condense_osdi_chains_and_chord() -> Result<()> {
        super::super::schur::tests::compare(delayed_resistor("tnom")?, true, false)
    }

    #[test]
    fn condense_osdi_private_rows_chords_and_tral() -> Result<()> {
        super::super::schur::tests::devices(delayed_resistor("series2")?, 256, 0)
    }

    #[test]
    fn condense_osdi_few_devices_and_300_chains() -> Result<()> {
        super::super::schur::tests::devices(delayed_resistor("series2")?, 8, 600)
    }

    #[test]
    fn condense_osdi_whole_device_limits_and_ic() -> Result<()> {
        super::super::schur::tests::enrollment(delayed_resistor("series7")?, 7)?;
        super::super::schur::tests::enrollment(delayed_resistor("series9")?, 9)
    }

    #[test]
    fn reduced_device_plan_private_and_split_blocks_at_one_and_four_workers() -> Result<()> {
        let mut b = delayed_resistor("series2")?;
        let lo = b.node("lo");
        let hi = b.node("hi");
        b.add_osdi_instance("series", &[], &[], &[], &[hi, lo], 25.)?;
        b.add_osdi_instance("series", &[], &[], &[], &[lo, GROUND], 25.)?;
        let circuit = b.build()?;
        let kept = [true, true, false, false, true, true];
        let red = [Some(0), Some(1), None, None, Some(2), Some(3)];
        let plan = |blocks: &[Option<PrivateDeviceBlock<'_>>]| {
            circuit.set_osdi_workers(1);
            let one = ReducedDevicePlan::build(&circuit.core, &kept, &red, blocks);
            circuit.set_osdi_workers(4);
            assert_eq!(
                one,
                ReducedDevicePlan::build(&circuit.core, &kept, &red, blocks)
            );
            one
        };
        let block = |interior: &'static [usize]| {
            Some(PrivateDeviceBlock {
                interior,
                boundary: &[0, 1],
            })
        };
        let private = plan(&[None, block(&[2, 3])]);
        assert!(private.eligible_for_reduced_newton);
        assert_eq!(
            private.devices[0],
            OsdiBoundaryOwnership::ClassB {
                block_id: 1,
                local_rows: vec![3, 2, 0, 1],
            }
        );
        assert!(matches!(
            private.devices[1],
            OsdiBoundaryOwnership::ClassA { .. }
        ));

        for unsupported in [plan(&[block(&[2]), block(&[3])]), plan(&[])] {
            assert!(!unsupported.eligible_for_reduced_newton);
            assert_eq!(unsupported.devices[0], OsdiBoundaryOwnership::ClassC);
            assert_eq!(unsupported.devices[1], private.devices[1]);
        }
        Ok(())
    }

    #[test]
    fn eval_wave_limits_workers_without_splitting_native_batches() {
        assert_eq!(eval_workers(20, 127), 1);
        assert_eq!(eval_workers(32, 32 * scatter::EVAL_DEVICES - 1), 31);
        for n in [606, 1415, 1890, 2048, 3200] {
            for budget in [1, 2, 4, 8, 12, 16, 20, 32] {
                assert_eq!(eval_workers(budget, n), budget);
            }
        }
    }

    #[test]
    fn reduced_scatter_preserves_seed_and_descriptor_order_across_workers() -> Result<()> {
        const N: usize = 707;
        let mut plan = ReducedDevicePlan {
            devices: Vec::new(),
            eligible_for_reduced_newton: true,
            n_red: N,
            boundaries: Vec::new(),
            gathers: Vec::new(),
            five: Vec::new(),
            pattern: None,
            jac_slots: Default::default(),
        };
        let mut outputs = Vec::new();
        let mut slopes = Vec::new();
        let mut jac = Matrix::new(N);
        for i in 0..1415 {
            let r = 1 + i % (N - 1);
            for row in [0, r] {
                for col in [0, r] {
                    jac.add(row, col, 1.);
                }
            }
            let value = [1e20, 1., -1e20, 3.][i % 4];
            let mut out = ReducedOutput {
                limited: i == 1414,
                bound_step: Some(1. / (i + 1) as f64),
                limit_correction: i == 15,
                private_norm: if i == 16 { 42. } else { 0. },
                ..Default::default()
            };
            let mut slope = DeviceSlopes::default();
            if i % 3 == 0 {
                // One interior, then two Schur rows with a trailing RHS.
                plan.devices.push(OsdiBoundaryOwnership::ClassB {
                    block_id: plan.boundaries.len(),
                    local_rows: vec![0, 1, 2],
                });
                plan.boundaries.push(vec![0, r as u32]);
                out.local = vec![f64::NAN; 12];
                out.local[5..8].copy_from_slice(&[value, -0., value]);
                out.local[9..12].copy_from_slice(&[2., -value, -value]);
            } else {
                plan.devices.push(OsdiBoundaryOwnership::ClassA {
                    red_rows: vec![0, r as u32],
                    stamps: [0, 0, 0, r as u32]
                        .into_iter()
                        .enumerate()
                        .map(|(entry, row)| ReducedStamp {
                            entry,
                            red_row: row,
                            red_col: row,
                        })
                        .collect(),
                });
                slope.combined = vec![value, -value, 1., value];
                out.local = vec![value, -value];
            }
            outputs.push(out);
            slopes.push(slope);
        }
        jac.freeze();
        let mut bank = ReducedScratch::default();
        bank.physical.devices = slopes;
        bank.summaries.resize(
            outputs.len().div_ceil(REDUCED_CHUNK),
            ReducedSummary::default(),
        );
        let mut run = |workers, matrix: bool, frozen: bool| -> Result<_> {
            for summary in &mut bank.summaries {
                summary.frozen_mask = if frozen { u16::MAX } else { 0 };
            }
            for (col, v) in jac.entries_mut() {
                *v = if *col == 0 { 0.125 } else { -0. };
            }
            let mut rhs = vec![0.25; N];
            plan.stamp_reduced(
                &outputs,
                &mut bank,
                &mut rhs,
                matrix.then_some(&mut jac),
                workers,
                1.,
                None,
            )?;
            if matrix {
                assert_eq!(bank.scatter.dirty.iter().all(|&word| word == 0), frozen);
            }
            Ok(rhs
                .into_iter()
                .map(f64::to_bits)
                .chain(jac.value_bits())
                .collect::<Vec<_>>())
        };
        // One worker and parallel workers use the same slot groups.
        let matrix = run(1, true, false)?;
        let residual = run(1, false, false)?;
        assert!(!plan.jac_slots.get().unwrap().scatter.jac.is_empty());
        for workers in [2, 4, 8, 12, 16, 20, 32] {
            assert_eq!(residual, run(workers, false, false)?);
        }
        let scatter = &plan.jac_slots.get().unwrap().scatter;
        // One hot rail plus 1,415 remaining writes in 256-write grains.
        assert_eq!(scatter.rhs.len(), 7);
        assert!((2..=32).contains(&scatter.jac.len()));
        for workers in [1, 2, 4, 8, 12, 16, 20, 32] {
            assert_eq!(matrix, run(workers, true, false)?);
            assert_eq!(matrix, run(workers, true, true)?);
        }

        let mut scratch = ReducedScratch::default();
        for chunk in outputs.chunks(REDUCED_CHUNK) {
            let mut summary = ReducedSummary::default();
            summary.collect(chunk);
            scratch.summaries.push(summary);
        }
        let (limited, bound) = scratch.fold_summaries(1.);
        assert!(limited);
        assert_eq!(bound, 1. / 1415.);
        assert!(scratch.has_limit_correction());
        assert_eq!(scratch.private_norm(), 42.);
        Ok(())
    }

    #[test]
    fn reduced_class_a_matches_full_stamp_and_dense_schur_zero_ulp_workers() -> Result<()> {
        check_reduced_stamp(false)
    }

    #[test]
    fn reduced_class_b_matches_full_stamp_and_dense_schur_zero_ulp_workers() -> Result<()> {
        check_reduced_stamp(true)
    }

    fn check_reduced_stamp(private: bool) -> Result<()> {
        let mut b = mock_mos_builder()?;
        b.set_osdi_bypass(false);
        let gate = b.node("g");
        let drain = b.node("d");
        let source = b.node("s");
        let mut x = vec![0.92, 0.37, 0.08];
        let mut interiors = Vec::new();
        // Give all four workers a full chunk and leave a tail to claim.
        for i in 0..4 * REDUCED_CHUNK + 1 {
            // Interleave private pairs (source, internal drain) with collapsed
            // instances sharing the same rails. Exercise ties and ground.
            let (s, rd) = if private && i % 2 == 0 {
                let s = b.private_node();
                interiors.push([s.0, s.0 + 1]);
                x.extend([0.06 + i as f64 * 0.002, 0.29 - i as f64 * 0.003]);
                (s, 12. + i as f64)
            } else {
                (source, 0.)
            };
            let body = if i % 3 == 0 { GROUND } else { s };
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[("rd".into(), rd), ("w".into(), (i + 1) as f64 * 1e-6)],
                &[drain, gate, s, body],
                27.,
            )?;
        }
        // One passive-only row is absent from both direct device paths.
        let mesh = b.private_node();
        x.push(0.4);
        let circuit = b.build()?;
        let mut red = vec![None; x.len()];
        red[..3].copy_from_slice(&[Some(2), Some(0), Some(1)]);
        let kept: Vec<_> = red.iter().map(Option::is_some).collect();
        let mut blocks = vec![None];
        let mut inputs = vec![None];
        for interior in &interiors {
            blocks.push(Some(PrivateDeviceBlock {
                interior,
                boundary: &[0, 1],
            }));
            inputs.push(Some(PrivateStep {
                x: &x[interior[0]..=interior[1]],
                g_ii: &[0.06, -0.02, -0.02, 0.05],
                c_ii: &[0.013, -0.01, -0.01, 0.011],
                sources: &[0.012, -0.002],
            }));
        }
        let plan = ReducedDevicePlan::build(&circuit.core, &kept, &red, &blocks);
        assert!(plan.eligible_for_reduced_newton);
        assert_eq!(
            plan.devices
                .iter()
                .filter(|d| matches!(d, OsdiBoundaryOwnership::ClassB { .. }))
                .count(),
            interiors.len()
        );
        let boundary = [drain.0, source.0, gate.0];
        let x_red = boundary.map(|i| x[i]);
        let mut w = circuit.workspace.lock().unwrap();
        let Workspace { native, matrix, .. } = &mut *w;
        let native = native.as_mut().unwrap();
        let initial = native.snapshots();
        let mut scratch = ReducedScratch::default();
        let mut packed = Matrix::new(3);
        for i in 0..3 {
            for j in 0..3 {
                packed.add(i, j, 1.);
            }
        }
        packed.freeze();
        for (device, layout) in circuit.core.layouts.iter().enumerate() {
            let n = layout.entries().len();
            scratch.physical.push(super::super::PhysicalStamp {
                device,
                jr: vec![0.; n],
                jq: vec![0.; n],
            });
        }
        let mut storage = None;
        for (analysis, k, limit) in [(Analysis::Dc, 0., false), (Analysis::Tran, 2.75, true)] {
            let mode = EvalMode {
                analysis,
                init: limit,
                limit,
                ..EvalMode::SAMPLE
            };
            native.restore(&initial)?;
            native.eval(1e-9, &x, mode, 1e-12, true)?;
            let mut a = matrix.clone();
            for (_, v) in a.entries_mut() {
                *v = 0.;
            }
            let mut b = vec![0.; x.len()];
            native.resist(&mut a, &mut b, None);
            native.charge(k, false, &mut a, &mut b, None, &[]);
            a.add(drain.0, drain.0, 0.125);
            b[gate.0] += 0.03125;
            a.add(mesh.0, mesh.0, 1.);
            b[mesh.0] = -x[mesh.0];
            for (pair, block) in interiors.iter().zip(inputs.iter().flatten()) {
                for (i, &r) in pair.iter().enumerate() {
                    b[r] += block.sources[i];
                    for (j, &c) in pair.iter().enumerate() {
                        let v = block.g_ii[2 * i + j] + k * block.c_ii[2 * i + j];
                        a.add(r, c, v);
                        b[r] -= v * x[c];
                    }
                }
            }

            // Independently solve the full dense interior for each coupling
            // column and the RHS, including all private blocks together.
            let ni = x.len() - 3;
            let mut ii = Matrix::new(ni);
            for i in 0..ni {
                for j in 0..ni {
                    ii.add(i, j, a.get(i + 3, j + 3));
                }
            }
            let mut expected = Vec::new();
            for col in boundary.map(Some).into_iter().chain([None]) {
                let value = |i| col.map_or(b[i], |j| a.get(i, j));
                let v: Vec<_> = (3..x.len()).map(value).collect();
                let (y, _) = crate::linear::solve(&ii, &v, &Backend::Auto)?;
                for r in boundary {
                    let correction: f64 =
                        y.iter().enumerate().map(|(i, v)| a.get(r, i + 3) * v).sum();
                    expected.push(value(r) - correction);
                }
            }
            let mut one = Vec::new();
            for (workers, indexed, restore) in [
                (1, false, true),
                (4, false, true),
                (4, false, false),
                (1, true, true),
                (4, true, true),
                (4, true, false),
            ] {
                native.set_workers(workers);
                if restore {
                    native.restore(&initial)?;
                }
                let step = ReducedStep {
                    x: &x_red,
                    private: &inputs,
                    t: 1e-9,
                    mode,
                    gmin: 1e-12,
                    k,
                };
                // Compare the standalone insertion path against repeated
                // packed stamps with shared coordinates and a partial chunk.
                let mut sparse = Matrix::new(3);
                let jac = if !indexed {
                    &mut sparse
                } else {
                    for (_, v) in packed.entries_mut() {
                        *v = 0.;
                    }
                    &mut packed
                };
                jac.add(0, 0, 0.125);
                let mut rhs = [0., 0., 0.03125];
                let mut arenas = native.pool.lock().unwrap();
                arenas.workers = workers;
                let status = plan.evaluate_and_stamp_reduced(
                    &mut *arenas,
                    &mut scratch,
                    step,
                    Some(jac),
                    &mut rhs,
                )?;
                let ptr = scratch.outputs.as_ptr();
                assert_eq!(*storage.get_or_insert(ptr), ptr);
                if indexed {
                    assert!(plan.jac_slots.get().unwrap().matches(jac));
                }
                assert!(scratch.physical.devices.iter().all(|s| s
                    .roundoff
                    .as_ref()
                    .unwrap()
                    .stamp
                    .get()
                    .is_none()));
                let stamp = &scratch.physical[0];
                assert!(same_state(&stamp.jr, &scratch.physical.devices[0].combined));
                assert!(scratch.physical.devices[1]
                    .roundoff
                    .as_ref()
                    .unwrap()
                    .stamp
                    .get()
                    .is_none());
                assert_eq!(status, (native.limited, native.bound_step));
                for (chunk, summary) in scratch.summaries.iter().enumerate() {
                    let mask = if !one.is_empty() {
                        if chunk == 4 {
                            1
                        } else {
                            u16::MAX
                        }
                    } else {
                        0
                    };
                    // Even lanes own private rows. Restoring invalidates
                    // their factors. The next unchanged pass must hit again.
                    let mask = if private && restore {
                        mask & 0xaaaa
                    } else {
                        mask
                    };
                    assert_eq!(summary.frozen_mask, mask);
                }
                let mut actual = Vec::new();
                for j in 0..3 {
                    actual.extend((0..3).map(|i| jac.get(i, j)));
                }
                actual.extend(rhs);
                for (&v, &want) in actual.iter().zip(&expected) {
                    assert!((v - want).abs() < 1e-13, "{analysis:?} {v:e} vs {want:e}");
                }
                // Check the interior equations in their original order,
                // with a nonzero trial step on the permuted boundary.
                let dx_red = [0.03, -0.04, 0.02];
                let mut dx = vec![Vec::new(); blocks.len()];
                dx[0].push(42.);
                plan.expand_private_deltas(&scratch, &dx_red, &mut dx)?;
                assert_eq!(dx[0], [42.]);
                for (pair, values) in interiors.iter().zip(&dx[1..]) {
                    for &r in pair {
                        let mut residual = -b[r];
                        for (&col, &v) in
                            boundary.iter().zip(&dx_red).chain(pair.iter().zip(values))
                        {
                            residual += a.get(r, col) * v;
                        }
                        assert!(residual.abs() < 1e-13, "{analysis:?} row {r}: {residual:e}");
                    }
                    actual.extend(values);
                }
                if one.is_empty() {
                    one = actual;
                } else {
                    assert!(same_state(&one, &actual));
                }
            }
        }
        Ok(())
    }

    fn reduced_bits<'a>(
        plan: &ReducedDevicePlan,
        context: impl Into<ReducedContext<'a>>,
        scratch: &mut ReducedScratch,
        step: ReducedStep<'_>,
    ) -> Result<Vec<u64>> {
        let mut jac = Matrix::new(plan.n_red);
        let mut rhs = vec![0.; plan.n_red];
        let (limited, bound) =
            plan.evaluate_and_stamp_reduced(context, scratch, step, Some(&mut jac), &mut rhs)?;
        let mut bits = vec![limited as u64, bound.to_bits()];
        for i in 0..plan.n_red {
            bits.extend((0..plan.n_red).map(|j| jac.get(i, j).to_bits()));
        }
        bits.extend(rhs.into_iter().map(f64::to_bits));
        // Compare the leading rows as well as the Schur complement. RHS
        // replay must preserve both permutations for back substitution.
        let dx: Vec<_> = (0..plan.n_red).map(|i| 0.01 * (i + 1) as f64).collect();
        let mut private = vec![Vec::new(); plan.boundaries.len()];
        plan.expand_private_deltas(scratch, &dx, &mut private)?;
        bits.extend(private.into_iter().flatten().map(f64::to_bits));
        Ok(bits)
    }

    #[test]
    fn reduced_bypass_uses_packed_bias_and_certifies_expanded_charge() -> Result<()> {
        for workers in [1, 4] {
            let mut b = CircuitBuilder::with_mock_model("quadratic")?;
            b.set_osdi_bypass(true);
            let a = b.node("a");
            let p = b.private_node();
            let z = b.node("z");
            for pin in [a, p, z] {
                b.resistor(pin, GROUND, 1.);
                b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
            }
            for _ in 0..REDUCED_CHUNK {
                b.add_osdi_instance("quadratic", &[], &[], &[], &[a, GROUND], 27.)?;
            }
            let c = b.build()?;
            let plan = ReducedDevicePlan::build(
                &c.core,
                &[true, false, true],
                &[Some(1), None, Some(0)],
                &[Some(PrivateDeviceBlock {
                    interior: &[p.0],
                    boundary: &[],
                })],
            );
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            n.set_workers(workers);
            let mut scratch = ReducedScratch::default();
            let mut stamp = |n: &mut Native, x: [f64; 3]| {
                reduced_bits(
                    &plan,
                    n,
                    &mut scratch,
                    ReducedStep {
                        x: &[x[2], x[0]],
                        private: &[Some(PrivateStep {
                            x: &[x[1]],
                            g_ii: &[1.],
                            c_ii: &[0.],
                            sources: &[0.],
                        })],
                        t: 1.,
                        mode: EvalMode {
                            limit: true,
                            ..EvalMode::SAMPLE
                        },
                        gmin: 0.,
                        k: 1.,
                    },
                )
            };
            let start = [0.125, 0.5, 0.25];
            let initial = stamp(n, start)?;
            let x = [start[0] + 16e-6, start[1] + 14e-6, start[2] + 4e-6];
            let moved = stamp(n, x)?;
            assert_eq!(n.bypass_hits(), 2);
            // Boundary z retains its original slope. The private tangent
            // also hits even though its full index addresses a in packed x.
            assert_eq!(initial[2], moved[2]);
            assert_ne!(initial[5], moved[5]);
            let pool = n.pool.clone();
            n.eval_locked(
                1.,
                &x,
                EvalMode::SAMPLE,
                0.,
                false,
                &mut pool.lock().unwrap(),
            )?;
            assert_eq!(n.tral_stats.certify_evals, 2);
            for i in [p.0, z.0] {
                assert_eq!(n.q[i], 2f64.powi(-20) * x[i] * x[i]);
            }
            // A declined check selectively refreshes both displaced devices.
            let retry = stamp(n, x)?;
            assert_ne!(retry[2], moved[2]);
            assert_eq!(n.bypass_hits(), (REDUCED_CHUNK + 1) as u64);
            assert_eq!(n.tral_stats.defect_wakes, 1);
            assert_eq!(n.tral_stats.wake_events, 2);
        }
        Ok(())
    }

    #[test]
    fn reduced_bypass_rejects_affine_root_on_exact_sample_kcl() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(true);
        let p = b.node("p");
        let mid = b.node("mid");
        b.resistor(p, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        let current = 2f64.powi(-19);
        b.current(GROUND, p, Source::Dc(current));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        let c = b.build()?;
        // At zero bias the device has no charge slope. The first update
        // stays inside 10 uV but its missing quadratic charge fails KCL.
        let k = 2f64.powi(30);
        let (x, _) = c.reduced_stage(1., &[0.; 2], k, &[0.; 2])?.unwrap();
        let v = x[p.0];
        let balance = (0.5 + 2f64.powi(-26)) * v + k * 2f64.powi(-20) * v * v;
        assert!((balance - current).abs() < 1e-4 * current);
        let stats = c.tral_stats();
        assert!(stats.latent_hits > 0 && stats.certify_evals > 0);
        assert_eq!(stats.defect_wakes, 1);
        Ok(())
    }

    #[test]
    fn tral_calibrates_each_quadratic_charge_anchor_within_configured_radius() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        for name in ["low", "high"] {
            let pin = b.node(name);
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(&c.core, &[true; 2], &[Some(0), Some(1)], &[]);
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let cfg = TralConfig::default();
        n.begin_trial(cfg, None, 0., false);
        n.eval(0., &[0.0625, 0.5], EvalMode::SAMPLE, 0., false)?;
        let image = n.finish_trial().unwrap();
        n.begin_trial(cfg, Some(&image), 1., false);
        reduced_bits(
            &plan,
            &mut *n,
            &mut ReducedScratch::default(),
            ReducedStep {
                x: &[0.0625, 0.5],
                private: &[],
                t: 1.,
                mode: EvalMode::SAMPLE,
                gmin: 0.,
                k: 1.,
            },
        )?;
        assert!((n.devices[0].radius - 6.25e-4).abs() < 1e-18);
        assert_eq!(n.devices[1].radius, cfg.rho_v);
        n.eval(1., &[0.06325, 0.50075], EvalMode::SAMPLE, 0., true)?;
        assert!(n.devices[0].latency == Latency::Active);
        assert!(n.devices[1].latency != Latency::Active);
        Ok(())
    }

    #[test]
    fn tral_reduced_radius_tracks_stage_k_and_defect_cooldown_counts_accepted_steps() -> Result<()>
    {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        for name in ["a", "b"] {
            let pin = b.node(name);
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(&c.core, &[true; 2], &[Some(0), Some(1)], &[]);
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let cfg = TralConfig {
            rho_v: 2.5e-4,
            ..Default::default()
        };
        let x = [0.125, 0.25];
        let stamp = |n: &mut Native, k| {
            reduced_bits(
                &plan,
                n,
                &mut ReducedScratch::default(),
                ReducedStep {
                    x: &x,
                    private: &[],
                    t: 1.,
                    mode: EvalMode::SAMPLE,
                    gmin: 0.,
                    k,
                },
            )
        };
        n.begin_trial(cfg, None, 0., false);
        n.eval(0., &x, EvalMode::SAMPLE, 0., false)?;
        let initial = n.finish_trial().unwrap();

        // A full Newton wake must never seed the reduced cooldown.
        n.begin_trial(cfg, Some(&initial), 1., false);
        assert!(n.wake_latent_on_rows(Some(&[true, false])));
        n.eval(1., &x, EvalMode::SAMPLE, 0., false)?;
        assert!(n.finish_trial().unwrap().cooldown_until.is_none());

        n.begin_trial(cfg, Some(&initial), 1., false);
        stamp(n, 1.)?;
        let first = n.devices[0].radius;
        stamp(n, 1e6)?;
        assert!(n.devices[0].radius < first);
        stamp(n, 1.)?;
        assert_eq!(n.devices[0].radius, first);
        assert!(n.wake_latent_on_rows(Some(&[true, false])));
        n.eval(1., &x, EvalMode::SAMPLE, 0., false)?;
        let mut image = n.finish_trial().unwrap();
        assert!(initial.cooldown_until.is_none());
        let wakes = n.tral_stats.defect_wakes;
        for step in 2..=9 {
            let t = f64::from(step);
            // Reject one trial with this same accepted input.
            n.begin_trial(cfg, Some(&image), t, false);
            n.discard_trial();
            n.begin_trial(cfg, Some(&image), t, false);
            stamp(n, 1.)?;
            assert!(n.devices[0].latency == Latency::Active);
            assert!(n.devices[1].latency != Latency::Active);
            assert!(!n.wake_latent_on_rows(Some(&[true, false])));
            n.eval(t, &x, EvalMode::SAMPLE, 0., false)?;
            image = n.finish_trial().unwrap();
            assert!(image.anchors[0].is_some());
        }
        assert_eq!(n.tral_stats.defect_wakes, wakes);
        assert!(image.cooldown_until.is_none());
        let mut expired = image.clone();
        expired.cooldown_until = Some([image.step, 0].into());
        assert_eq!(expired.pack(), image.pack());
        let encode = |s: &TralImage| {
            let mut w = crate::disk_io::Encoder(Vec::new());
            s.encode(&mut w);
            w.0
        };
        assert_eq!(encode(&expired), encode(&image));
        n.begin_trial(cfg, Some(&image), 10., false);
        assert!(n.devices[0].latency == Latency::StepLatent);
        Ok(())
    }

    #[test]
    fn d1_split_stamp_keeps_latent_charge() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let p = b.node("p");
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        let mut c = b.build()?;
        c.configure_tral(Some(TralConfig::default()));
        let bias = 0.0625;
        let dv = 1. / 4096.;
        c.begin_tral(None, 0., false);
        c.charges_at(0., &[bias])?;
        let image = c.finish_tral().unwrap();
        c.begin_tral(Some(&image), 1., false);
        let mut w = c.workspace.lock().unwrap();
        let pool = w.native.as_ref().unwrap().pool.clone();
        w.mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        w.stamp_locked(
            &c,
            1.,
            &[bias + dv],
            Equation::Differentiated(&[]),
            Some(&mut pool.lock().unwrap()),
        );
        assert!(w.native_error.is_none());
        let n = w.native.as_mut().unwrap();
        assert!(n.has_latent());
        // Q(v) = 2^-20 v². Both the slope and the tangent's value must
        // be available separately to the differentiated projection.
        let slope = 2f64.powi(-19) * bias;
        assert_eq!(n.capacitance().get(0, 0), slope);
        assert_eq!(n.q[0], slope * (bias / 2. + dv));
        Ok(())
    }

    #[test]
    fn tral_full_newton_keeps_configured_radius_and_affine_trajectory_zero_ulp() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let p = b.node("p");
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        let mut c = b.build()?;
        assert!(!c.reduced_newton);
        c.configure_tral(Some(TralConfig::default()));
        let bias = 0.0625;
        c.begin_tral(None, 0., false);
        c.charges_at(0., &[bias])?;
        let anchor = c.finish_tral().unwrap();
        let mut image = anchor.clone();
        // The second step crosses the calibrated 0.625 mV radius, but
        // both exact affine roots are inside the configured 1 mV radius.
        for (t, dv) in [(1., 1. / 4096.), (2., 3. / 4096.)] {
            c.begin_tral(Some(&image), t, false);
            let v = bias + dv;
            let q = 2f64.powi(-20) * bias * (bias + 2. * dv);
            let history = [2f64.powi(-26) * v + q];
            let (x, report) = c
                .factored_stage(t, &[v], 1., &history, &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            let endpoint = c.sample_endpoint(t, &x, report, true)?;
            assert_eq!(x[p.0].to_bits(), v.to_bits());
            assert_eq!(endpoint.charge[p.0].to_bits(), q.to_bits());
            image = c.finish_tral().unwrap();
            assert!(Arc::ptr_eq(&anchor.anchors, &image.anchors));
        }
        assert_eq!(c.tral_stats().wake_events, 0);
        Ok(())
    }

    #[test]
    fn tral_reduced_endpoint_replay_keeps_native_charge_without_stage_generation() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        // The time-dependent device prevents can_check_stage from attaching
        // a generation to the otherwise successful reduced balance.
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("time_charge"))? };
        let [p, idle, mid] = ["p", "idle", "mid"].map(|name| b.node(name));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        b.add_osdi_instance("resistor", &[], &[], &[], &[idle, GROUND], 27.)?;
        b.resistor(mid, GROUND, 1024.);
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.configure_tral(Some(TralConfig::default()));
        let zero = c.initial();
        c.begin_tral(None, 0., false);
        c.charges_at(0., &zero)?;
        let image = c.finish_tral().unwrap();
        c.begin_tral(Some(&image), 1., false);
        // A small displacement passes KCL. The zero-bias tangent gives Q=0.
        let history = [2f64.powi(-56), 0., 0.];
        let (x, report) = c
            .reduced_stage(1., &zero, 2f64.powi(20), &history)?
            .unwrap();
        assert!(report.balance.as_ref().unwrap().generation.is_none());
        let q = 2f64.powi(-20) * x[p.0] * x[p.0];
        assert_ne!(q, 0.);
        {
            let w = c.workspace.lock().unwrap();
            let n = w.native.as_ref().unwrap();
            assert!(!c.can_check_stage(n));
            assert_eq!(n.q[p.0].to_bits(), q.to_bits());
            assert_eq!(n.local_charge[0].to_bits(), q.to_bits());
        }
        let endpoint = c.sample_endpoint(1., &x, report, true)?;
        assert_eq!(endpoint.charge[p.0].to_bits(), q.to_bits());
        assert_eq!(
            endpoint.native_truncation.unwrap()[x.len()].to_bits(),
            q.to_bits()
        );
        assert_eq!(c.tral_stats().wake_events, 0);
        Ok(())
    }

    #[test]
    fn tral_shared_rail_refresh_and_replay_follow_descriptor_order_zero_ulp() -> Result<()> {
        let count = 20 * 64 + 3;
        let width = scatter::batch_size_for_devices(count);
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let [rail, low, high, tiny, moving] =
            ["rail", "low", "high", "tiny", "moving"].map(|name| b.node(name));
        // The last writer in batch one cancels the first in batch two.
        // Summing the second batch privately loses every tiny contribution.
        let pins = |i| match i {
            i if i == width - 1 => [rail, low],
            i if i == width => [high, rail],
            i if i > width && i % 2 == 1 => [rail, tiny],
            _ => [rail, moving],
        };
        for i in 0..count {
            b.add_osdi_instance("quadratic", &[], &[], &[], &pins(i), 27.)?;
        }
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true; 5],
            &[Some(0), Some(1), Some(2), Some(3), Some(4)],
            &[],
        );
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let gmin = c.core.gmin;
        let x = [0., -0.25, 0.25, -2f64.powi(-56), 0.];
        let mut bias = x;
        bias[low.0] = 0.; // active
        n.begin_trial(Default::default(), None, 0., false);
        n.eval(0., &bias, EvalMode::SAMPLE, gmin, false)?;
        let stationary = n.finish_trial().unwrap();
        bias[moving.0] = -2f64.powi(-12); // displaced, with nonzero affine Q
        n.begin_trial(Default::default(), None, 0., false);
        n.eval(0., &bias, EvalMode::SAMPLE, gmin, false)?;
        let image = n.finish_trial().unwrap();
        let mut expected = [0.; 3];
        for i in 0..count {
            let [p, m] = pins(i);
            let v = x[p.0] - x[m.0];
            let sign = if p == rail { 1. } else { -1. };
            let f = sign * 2f64.powi(-26) * v;
            expected[0] += f;
            expected[1] += f.abs();
            expected[2] += sign * 2f64.powi(-20) * v * v;
        }
        assert!(expected[0] > 0. && expected[2] > 0.);
        let bits =
            |n: &Native| [n.f[rail.0], n.current_scale[rail.0], n.q[rail.0]].map(f64::to_bits);
        for (anchors, displaced) in [(&image, true), (&stationary, false)] {
            for workers in [1, 12, 20] {
                n.set_workers(workers);
                n.begin_trial(Default::default(), Some(anchors), 1., false);
                reduced_bits(
                    &plan,
                    &mut *n,
                    &mut ReducedScratch::default(),
                    ReducedStep {
                        x: &x,
                        private: &[],
                        t: 1.,
                        mode: EvalMode::SAMPLE,
                        gmin,
                        k: 1.,
                    },
                )?;
                let pool = n.pool.clone();
                n.eval_locked(
                    1.,
                    &x,
                    EvalMode::SAMPLE,
                    gmin,
                    false,
                    &mut pool.lock().unwrap(),
                )?;
                assert_eq!(n.refreshed_displaced, displaced);
                assert_eq!(bits(n), expected.map(f64::to_bits));
                let local = n.local_charge.clone();
                assert!(!n.sample_endpoint(1., &x, gmin, None, false)?.0);
                assert!(!n.refreshed_displaced);
                assert_eq!(bits(n), expected.map(f64::to_bits));
                assert!(same_state(&local, &n.local_charge));
                n.finish_trial();
            }
        }
        Ok(())
    }

    #[test]
    fn tral_displaced_endpoints_match_serial_defects_zero_ulp() -> Result<()> {
        // Every fourth device is displaced. Fill 20 callback jobs plus a tail.
        for count in [13, 20 * 64 + 7] {
            let mut b = delayed_resistor("quadratic")?;
            let pins = ["rail", "still", "moving", "awake", "late"].map(|name| b.node(name));
            for i in 0..count {
                let pin = pins[1 + i % 4];
                let other = if i % 3 == 0 { GROUND } else { pins[0] };
                b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, other], 27.)?;
            }
            let c = b.build()?;
            let plan = ReducedDevicePlan::build(
                &c.core,
                &[true; 5],
                &[Some(0), Some(1), Some(2), Some(3), Some(4)],
                &[],
            );
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            let gmin = c.core.gmin;
            let bias = [0.1, -0.2, 0.7, 0.3, 0.4];
            n.begin_trial(Default::default(), None, 0., false);
            n.eval(0., &bias, EvalMode::SAMPLE, gmin, false)?;
            let image = n.finish_trial().unwrap();
            let mut iterate = bias;
            iterate[3] += 0.1;
            let newton = |n: &mut Native| {
                reduced_bits(
                    &plan,
                    n,
                    &mut ReducedScratch::default(),
                    ReducedStep {
                        x: &iterate,
                        private: &[],
                        t: 1.,
                        mode: EvalMode {
                            limit: true,
                            ..EvalMode::SAMPLE
                        },
                        gmin,
                        k: 17.3,
                    },
                )
            };
            // All skipped Newton lanes are at their anchor bias. Compare
            // the compacted stamp to the original contiguous native batch.
            n.set_workers(1);
            let full = newton(n)?;
            let run = |n: &mut Native, workers, serial| -> Result<_> {
                n.set_workers(workers);
                n.begin_trial(Default::default(), Some(&image), 1., false);
                assert_eq!(newton(n)?, full);
                let mut bits = Vec::new();
                // Some devices wake only at SAMPLE. The others share a rail
                // with displaced anchors and must see corrections in order.
                let mut x = iterate;
                x[2] += 0.000123;
                x[4] += 0.02;
                let before = n.tral_arena_stats();
                let pool = n.pool.clone();
                let mut arenas = pool.lock().unwrap();
                if serial {
                    n.eval_stamp(
                        1.,
                        &x,
                        EvalMode::SAMPLE,
                        gmin,
                        false,
                        &mut arenas,
                        StampForm::Standalone,
                    )?;
                } else {
                    n.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
                }
                let mut refresh = EndpointRefresh::default();
                refresh.sample(&c.core, (1., &x), &image, &before, n, &mut arenas)?;
                let after = n.tral_arena_stats();
                for (i, (&calls, d)) in refresh.calls.iter().zip(&n.devices).enumerate() {
                    assert_eq!(calls, u64::from(serial && i % 4 == 1));
                    assert_eq!(
                        after[i].active_evals - before[i].active_evals + calls,
                        u64::from(i % 4 != 0)
                    );
                    assert_eq!(d.latency == Latency::Active, i % 4 >= 2);
                }
                for v in [&n.f, &n.current_scale, &n.q, &n.local_charge] {
                    bits.extend(v.iter().map(|v| v.to_bits()));
                }
                bits.extend([n.limited as u64, n.bound_step.to_bits()]);
                let next = n.finish_trial().unwrap();
                assert!(Arc::ptr_eq(
                    next.anchors[1].as_ref().unwrap(),
                    image.anchors[1].as_ref().unwrap()
                ));
                Ok(bits)
            };
            let expected = run(n, 1, true)?;
            for workers in [1, 20] {
                assert_eq!(run(n, workers, false)?, expected);
            }
        }
        Ok(())
    }

    #[test]
    fn tral_limited_residual_preserves_pending_wake_and_anchor_eligibility() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("limiter")?;
        let pin = b.node("pin");
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        n.begin_trial(Default::default(), None, 1., false);
        n.devices[0].init_on_wake = true;
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let x = [1020. * 2f64.powi(-18)];
        n.eval(1., &x, mode, 0., false)?;
        assert!(n.limited);
        assert!(n.devices[0].init_on_wake);
        assert!(!n.devices[0].limit_changed);
        n.eval(1., &x, mode, 0., true)?;
        assert!(n.limited);
        assert!(!n.devices[0].init_on_wake);
        assert!(n.devices[0].limit_changed);
        Ok(())
    }

    #[test]
    fn tral_indexed_batches_cross_holes_and_separate_init_lim() -> Result<()> {
        // The V1 probe stops only on a four-lane call at t=42.
        let library = crate::native::build_dir().join("tral_probe.osdi");
        crate::native::compile(
            &Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/support/mock_limiter.c"),
            &library,
            &["-DMOCK_BATCH", "-DBATCH_PROBE"],
        );
        let mut b = CircuitBuilder::new();
        // SAFETY: the in-tree fixture implements the V1 lane contract.
        unsafe { b.load_osdi_library(library)? };
        let [fixed, cold, warm, moving] =
            ["fixed", "cold", "warm", "moving"].map(|name| b.node(name));
        for i in 0..32 {
            let pin = match i {
                1 | 5 | 9 | 13 => cold,
                2 | 6 | 10 | 14 | 15 => warm,
                3 | 11 | 17 | 31 => moving,
                _ => fixed,
            };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true; 4],
            &[Some(0), Some(1), Some(2), Some(3)],
            &[],
        );
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        for arena in &mut n.pool.lock().unwrap().devices {
            arena.set_batch_policy(zams_osdi::BatchPolicy::Native);
        }
        n.begin_trial(Default::default(), None, 0., false);
        n.eval(0., &[0.; 4], EvalMode::SAMPLE, 0., false)?;
        let image = n.finish_trial().unwrap();
        assert!(image.anchors.iter().all(Option::is_some));
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let reduced = |n: &mut Native, x: &[f64], t| {
            reduced_bits(
                &plan,
                n,
                &mut ReducedScratch::default(),
                ReducedStep {
                    x,
                    private: &[],
                    t,
                    mode,
                    gmin: 0.,
                    k: 1.,
                },
            )
        };
        let storage = n.colors.as_ref().unwrap().storage();
        for workers in [1, 20] {
            n.set_workers(workers);
            // Five more active lanes must not join the four cold wakes.
            for warm_bias in [0., 0.002] {
                let x = [0., 0.125, warm_bias, 0.];
                n.begin_trial(Default::default(), Some(&image), 42., false);
                reduced(n, &[0.; 4], 41.)?;
                assert!(is_fatal_osdi_error(&reduced(n, &x, 42.).unwrap_err()));
                n.begin_trial(Default::default(), Some(&image), 42., false);
                n.eval(41., &[0.; 4], mode, 0., true)?;
                assert!(is_fatal_osdi_error(
                    &n.eval(42., &x, mode, 0., true).unwrap_err()
                ));
                assert!(n.colors.as_ref().unwrap().is_idle());
                assert_eq!(n.colors.as_ref().unwrap().storage(), storage);
            }
            // Two displaced hits per original tile form one residual call.
            n.begin_trial(Default::default(), Some(&image), 42., false);
            reduced(n, &[0.; 4], 42.)?;
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            let err = n
                .eval_locked(
                    42.,
                    &[0., 0., 0., 1e-5],
                    EvalMode::SAMPLE,
                    0.,
                    false,
                    &mut arenas,
                )
                .unwrap_err();
            assert!(is_fatal_osdi_error(&err));
        }
        Ok(())
    }

    #[test]
    fn reduced_mixed_native_batch_scalar_and_workers_zero_ulp() -> Result<()> {
        assert_eq!(reduced_mixed_trace(false)?, reduced_mixed_trace(true)?);
        Ok(())
    }

    fn reduced_mixed_trace(native: bool) -> Result<Vec<u64>> {
        let mock = crate::native::build_dir().join("probe.osdi");
        crate::native::compile(
            &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c"),
            &mock,
            &["-DBATCH_PROBE"],
        );
        let mut models = vec![("mos4", mock, 4)];
        let bsim = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
        if bsim.is_file() {
            models.push(("bsim4_ecl", bsim, 33));
        }
        let mut bits = Vec::new();
        for (model, library, count) in models {
            let mut b = CircuitBuilder::new();
            // SAFETY: the in-tree batch probe and offline Berkeley fixture
            // implement the OSDI descriptor and V1 lane contracts.
            unsafe { b.load_osdi_library(library)? };
            let d = b.node("d");
            let g = b.node("g");
            let mut interiors = Vec::new();
            for i in 0..count {
                let source = if i % 2 == 0 {
                    let s = b.private_node();
                    interiors.push([s.0]);
                    s
                } else {
                    GROUND
                };
                b.add_osdi_instance(
                    model,
                    &[],
                    &[],
                    &[("w".into(), (1 + i) as f64 * 1e-6), ("l".into(), 1e-6)],
                    &[d, g, source, GROUND],
                    27.,
                )?;
            }
            let c = b.build()?;
            let blocks: Vec<_> = interiors
                .iter()
                .map(|interior| {
                    Some(PrivateDeviceBlock {
                        interior,
                        boundary: &[0, 1],
                    })
                })
                .collect();
            let bias: Vec<_> = (0..blocks.len()).map(|i| [0.01 * i as f64]).collect();
            let private: Vec<_> = bias
                .iter()
                .map(|x| {
                    Some(PrivateStep {
                        x,
                        g_ii: &[0.1],
                        c_ii: &[1e-12],
                        sources: &[0.001],
                    })
                })
                .collect();
            let mut red = vec![None; 2 + private.len()];
            red[..2].copy_from_slice(&[Some(1), Some(0)]);
            let kept: Vec<_> = red.iter().map(Option::is_some).collect();
            let plan = ReducedDevicePlan::build(&c.core, &kept, &red, &blocks);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            for arena in &mut n.pool.lock().unwrap().devices {
                arena.set_batch_policy(if native {
                    zams_osdi::BatchPolicy::Native
                } else {
                    zams_osdi::BatchPolicy::Scalar
                });
            }
            let initial = n.snapshots();
            let mut scratch = ReducedScratch::default();
            let mut run = |workers, t| -> Result<Vec<u64>> {
                n.set_workers(workers);
                n.restore(&initial)?;
                let mut trace = Vec::new();
                for (limit, k) in [(true, 0.), (false, 1e9)] {
                    trace.extend(reduced_bits(
                        &plan,
                        &mut *n,
                        &mut scratch,
                        ReducedStep {
                            x: &[0.91, 0.36],
                            private: &private,
                            t,
                            k,
                            gmin: 1e-12,
                            mode: EvalMode {
                                limit,
                                init: limit,
                                ..EvalMode::SAMPLE
                            },
                        },
                    )?);
                    assert_eq!(
                        n.pool.lock().unwrap().devices.voltages.len(),
                        2 * plan.devices.len().div_ceil(REDUCED_CHUNK) + private.len()
                    );
                    assert!(scratch.outputs.iter().all(|o| o.cache.is_none()));
                }
                Ok(trace)
            };
            let serial = run(1, 1e-9)?;
            assert_eq!(serial, run(4, 1e-9)?);
            bits.extend(serial);
            if model == "mos4" {
                // Only a real four-lane V1 call stops at t=42.
                assert_eq!(run(1, 42.).is_err(), native);
            }
        }
        Ok(bits)
    }

    #[test]
    fn reduced_latent_private_cache_hits_and_invalidations_zero_ulp_workers() -> Result<()> {
        let mut b = delayed_resistor("series2")?;
        let p = b.node("p");
        let q = b.node("q");
        for _ in 0..4 {
            b.add_osdi_instance("series", &[], &[], &[], &[p, q], 27.)?;
        }
        let c = b.build()?;
        // Leave the last device on the boundary. Private blocks have a
        // hole at ID zero and share both rails with the Class A instance.
        let mut blocks = vec![None];
        let interiors = [[2, 3], [4, 5], [6, 7]];
        blocks.extend(interiors.iter().map(|interior| {
            Some(PrivateDeviceBlock {
                interior,
                boundary: &[0, 1],
            })
        }));
        let red = [
            Some(1),
            Some(0),
            None,
            None,
            None,
            None,
            None,
            None,
            Some(2),
            Some(3),
        ];
        let plan = ReducedDevicePlan::build(&c.core, &red.map(|v| v.is_some()), &red, &blocks);
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let mut baseline = Vec::new();
        for workers in [1, 4] {
            n.set_workers(workers);
            let mut scratch = ReducedScratch::default();
            let mut trace = Vec::new();
            let mut locked = ReducedScratch::default();
            let mut run = |n: &mut Native, k, source, bias, gmin, hits: [Reuse; 4]| -> Result<_> {
                let mut inputs = vec![None];
                let x = [bias, 0.25];
                let sources = [source, -0.001];
                for i in 0..3 {
                    inputs.push(Some(PrivateStep {
                        x: if i == 0 { &x } else { &[0.5, 0.25] },
                        // Force both a row and a column interchange.
                        g_ii: &[0.01, 0., -0.03, 0.04],
                        c_ii: &[0.001, 0., 0., 0.002],
                        sources: if i == 0 { &sources } else { &[0.002, -0.001] },
                    }));
                }
                let step = || ReducedStep {
                    x: &[0.125, 0.75, 0.5, 0.25],
                    private: &inputs,
                    t: 1.,
                    mode: EvalMode::SAMPLE,
                    gmin,
                    k,
                };
                let bits = reduced_bits(&plan, &mut *n, &mut scratch, step())?;
                let reuse: Vec<_> = scratch
                    .outputs
                    .iter()
                    .map(|o| o.cache.as_ref().map_or(Reuse::None, |c| c.reuse))
                    .collect();
                assert_eq!(reuse, hits);
                // A cold reduction of the same anchors must match every bit.
                assert_eq!(
                    bits,
                    reduced_bits(&plan, &mut *n, &mut ReducedScratch::default(), step())?
                );
                // The stage driver already holds the pool lock. At the
                // accepted bias its verified native factors have the same
                // reuse pattern, even after a discarded trial.
                if bias == 0.5 && gmin == 0. {
                    let mut pool = n.pool.lock().unwrap();
                    assert_eq!(bits, reduced_bits(&plan, &mut *pool, &mut locked, step())?);
                    for (o, want) in locked.outputs.iter().zip(hits) {
                        assert_eq!(o.cache.as_ref().map_or(Reuse::None, |c| c.reuse), want);
                    }
                }
                trace.extend_from_slice(&bits);
                Ok(bits)
            };
            let cold = [Reuse::None; 4];
            let hit = Reuse::MatrixAndRhs;
            let all = [hit, hit, hit, Reuse::None];
            let rhs_only = [Reuse::Matrix, hit, hit, Reuse::None];
            let others = [Reuse::None, hit, hit, Reuse::None];
            let exact = run(n, 2., 0.002, 0.5, 0., cold)?;
            n.begin_trial(Default::default(), None, 1., false);
            assert_eq!(exact, run(n, 2., 0.002, 0.5, 0., cold)?);
            let image = n.finish_trial().unwrap();
            assert!(image.anchors.iter().all(Option::is_some));
            n.begin_trial(Default::default(), Some(&image), 1., false);
            let before = n.tral_stats;
            assert_eq!(exact, run(n, 2., 0.002, 0.5, 0., cold)?);
            assert_eq!(exact, run(n, 2., 0.002, 0.5, 0., all)?);
            assert_eq!(n.tral_stats.active_evals, before.active_evals);
            assert_eq!(n.tral_stats.latent_hits - before.latent_hits, 16);
            // Discard the trial while the block caches are warm.
            n.discard_trial();
            let before = n.tral_stats;
            assert_eq!(exact, run(n, 2., 0.002, 0.5, 0., cold)?);
            assert_eq!(n.tral_stats.active_evals - before.active_evals, 8);
            n.begin_trial(Default::default(), Some(&image), 1., false);
            assert_eq!(exact, run(n, 2., 0.002, 0.5, 0., cold)?);
            let changed_k = run(n, 3., 0.002, 0.5, 0., cold)?;
            assert_ne!(exact, changed_k);
            assert_ne!(changed_k, run(n, 3., 0.003, 0.5, 0., rhs_only)?);
            run(n, 3., 0.003, 0.5001, 0., rhs_only)?;
            run(n, 3., 0.003, 0.5001, 0., all)?;
            // One private instance exits the trust region and stays awake.
            run(n, 3., 0.003, 0.55, 0., others)?;
            run(n, 3., 0.003, 0.5001, 0., others)?;
            // A new trial can keep the other accepted anchors by identity.
            let next = n.finish_trial().unwrap();
            n.begin_trial(Default::default(), Some(&next), 1., false);
            run(n, 3., 0.003, 0.5001, 0., others)?;
            run(n, 3., 0.003, 0.5001, 0., all)?;
            n.begin_trial(Default::default(), Some(&image), 1., false);
            run(n, 3., 0.003, 0.5001, 0., others)?;
            run(n, 3., 0.003, 0.5001, 1e-12, cold)?;
            n.discard_trial();
            assert_eq!(exact, run(n, 2., 0.002, 0.5, 0., cold)?);
            if workers == 1 {
                baseline = trace;
            } else {
                assert_eq!(trace, baseline);
            }
        }
        Ok(())
    }

    #[test]
    fn private_cache_forced_reject_transient_zero_ulp_workers() -> Result<()> {
        // Cross the parallel dispatch threshold, including a one-lane tail.
        const DEVICES: usize = REDUCED_CHUNK * 8 + 1;
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        // Use the ordinary live Jacobian path on successive Newton
        // corrections. A residual-only chord cannot exercise a new J hit.
        b.set_osdi_bypass(true);
        let pin = b.node("p");
        let h = 2f64.powi(-20);
        b.current(GROUND, pin, Source::Pwl(vec![(0., 0.), (h, 0.01)]));
        b.capacitor(pin, GROUND, h / 32.);
        b.diode(pin, GROUND, 1e-8, 0.026);
        for _ in 0..DEVICES {
            b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
            b.capacitor(Node(b.init.len() - 1), GROUND, h / 4096.);
        }
        let circuit = b.build()?;
        let run = |osdi_workers, disabled| -> Result<_> {
            assert_eq!(eval_workers(osdi_workers, DEVICES), osdi_workers);
            let mut sim = Simulator::new(
                circuit.worker_clone()?,
                Config {
                    backend: Backend::Sparse,
                    reduced_newton: true,
                    osdi_workers,
                    initial_step: h,
                    max_step: h,
                    rtol: 1e-6,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let pool = bsim4_pool(&sim);
            pool.lock().unwrap().disable_private_cache = disabled;
            drop(pool);
            let start = sim.snapshot()?;
            let trace = |sim: &mut Simulator| -> Result<_> {
                let mut bits = Vec::new();
                // Force the first proposal across a full RC ramp. Compare the
                // retried mesh, both stages, and the next charge histories.
                for _ in 0..5 {
                    let (step, _) = sim.step(h)?;
                    bits.extend([
                        sim.time.to_bits(),
                        sim.stats.accepted,
                        sim.stats.rejected,
                        sim.stats.lte_rejected,
                        sim.stats.last_lte.to_bits(),
                        sim.trajectory_hash,
                    ]);
                    bits.extend(
                        step.first
                            .iter()
                            .chain(&step.stage)
                            .chain(step.last.iter())
                            .chain(sim.accepted_charge())
                            .chain(sim.accepted_qdot())
                            .map(|x| x.to_bits()),
                    );
                }
                assert!(sim.stats.lte_rejected > 0);
                assert_eq!(sim.circuit.newton_timing().condense_fallbacks, 0);
                assert!(sim.circuit.workspace.lock().unwrap().reduced_native_passes > 0);
                Ok(bits)
            };
            let first = trace(&mut sim)?;
            sim.restore(&start)?;
            assert_eq!(trace(&mut sim)?, first);
            let pool = bsim4_pool(&sim);
            let pool = pool.lock().unwrap();
            assert_eq!(pool.private_matrix_hits == 0, disabled);
            Ok(first)
        };
        let reference = run(1, true)?;
        for workers in [1, 4, 8] {
            if workers != 1 {
                assert_eq!(run(workers, true)?, reference);
            }
            assert_eq!(run(workers, false)?, reference);
        }
        Ok(())
    }

    #[test]
    fn private_residual_retry_after_probe_restore_zero_ulp_workers() -> Result<()> {
        const COUNT: usize = 8 * REDUCED_CHUNK + 1;
        let mut b = CircuitBuilder::with_mock_model("limiter")?;
        let pin = b.node("p");
        let mut interiors = Vec::new();
        for _ in 0..COUNT {
            let q = b.private_node();
            interiors.push([q.0]);
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, q], 27.)?;
        }
        let c = b.build()?;
        let blocks: Vec<_> = interiors
            .iter()
            .map(|interior| {
                Some(PrivateDeviceBlock {
                    interior,
                    boundary: &[0],
                })
            })
            .collect();
        let mut red = vec![None; COUNT + 1];
        red[0] = Some(0);
        let kept: Vec<_> = red.iter().map(Option::is_some).collect();
        let plan = ReducedDevicePlan::build(&c.core, &kept, &red, &blocks);
        let inputs: Vec<_> = (0..COUNT)
            .map(|_| {
                Some(PrivateStep {
                    x: &[0.],
                    g_ii: &[0.5],
                    c_ii: &[0.25],
                    sources: &[0.],
                })
            })
            .collect();
        let step = |x| ReducedStep {
            x,
            private: &inputs,
            t: 1.,
            mode: EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            },
            gmin: c.core.gmin,
            k: 2.,
        };
        for workers in [1, 4] {
            assert_eq!(eval_workers(workers, COUNT), workers);
            let c = c.worker_clone()?;
            let mut w = c.workspace.lock().unwrap();
            let native = w.native.as_mut().unwrap();
            native.set_workers(workers);
            let mut scratch = ReducedScratch::default();
            // The limiter requires a previous -0 at the kink. Its slope
            // jumps from 1 to 8, but the frozen interior pivot stays 2.
            reduced_bits(&plan, &mut *native, &mut scratch, step(&[-0.]))?;
            for retry in [false, true] {
                if retry {
                    scratch.restore_probe(native)?;
                }
                let mut rhs = [0.];
                let status = plan.evaluate_and_stamp_reduced(
                    &mut *native,
                    &mut scratch,
                    step(&[-1. / 256.]),
                    None,
                    &mut rhs,
                )?;
                let current = 1028. * 2f64.powi(-18);
                assert_eq!(status, (true, f64::INFINITY));
                assert_eq!(rhs[0].to_bits(), (COUNT as f64 * current / 2.).to_bits());
                assert_eq!(scratch.private_norm().to_bits(), current.to_bits());
                let mut dx = vec![Vec::new(); COUNT];
                plan.expand_private_deltas(&scratch, &[0.125], &mut dx)?;
                for block in dx {
                    assert_eq!(block[0].to_bits(), ((0.125 - current) / 2.).to_bits());
                }
            }
            // The retry must not certify the old factors for a live Jacobian.
            let fresh = reduced_bits(&plan, &mut *native, &mut scratch, step(&[-0.]))?;
            assert_eq!(native.pool.lock().unwrap().private_matrix_hits, 0);
            assert_eq!(
                reduced_bits(&plan, &mut *native, &mut scratch, step(&[-0.]))?,
                fresh
            );
            assert_eq!(native.pool.lock().unwrap().private_matrix_hits, COUNT);
        }
        Ok(())
    }

    fn private_pair(model: &str) -> Result<(Circuit, ReducedDevicePlan)> {
        let mut b = CircuitBuilder::with_mock_model(model)?;
        let p = b.node("p");
        let q = b.private_node();
        b.add_osdi_instance(model, &[], &[], &[], &[p, q], 27.)?;
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true, false],
            &[Some(0), None],
            &[Some(PrivateDeviceBlock {
                interior: &[1],
                boundary: &[0],
            })],
        );
        Ok((c, plan))
    }

    #[test]
    fn private_residual_checks_passives_across_history_changes() -> Result<()> {
        for model in ["limiter", "quadratic"] {
            let (c, plan) = private_pair(model)?;
            let w = c.workspace.lock().unwrap();
            let mut arenas = w.native.as_ref().unwrap().pool.lock().unwrap();
            let saved = arenas.snapshots();
            assert_eq!(saved.is_empty(), model == "quadratic");
            let mut scratch = ReducedScratch::default();
            let inputs = |g_ii, c_ii| {
                [Some(PrivateStep {
                    x: &[0.2],
                    g_ii,
                    c_ii,
                    sources: &[0.],
                })]
            };
            let original = inputs(&[0.25], &[0.]);
            let changed_g = inputs(&[0.5], &[0.]);
            let changed_c = inputs(&[0.25], &[-0.]);
            let step = || ReducedStep {
                x: &[0.1],
                private: &original,
                t: 1.,
                mode: EvalMode::SAMPLE,
                gmin: 1e-12,
                k: 2.,
            };
            for change in 0..6 {
                reduced_bits(&plan, &mut *arenas, &mut scratch, step())?;
                if saved.is_empty() {
                    arenas.iteration_history();
                } else {
                    arenas.restore(&saved)?;
                }
                let mut probe = step();
                match change {
                    1 => probe.private = &changed_g,
                    2 => probe.private = &changed_c,
                    3 => probe.k = probe.k.next_up(),
                    4 => probe.gmin = probe.gmin.next_up(),
                    5 => probe.mode.analysis = Analysis::Dc,
                    _ => {}
                }
                let revision = scratch.passives[0].revision;
                let result = plan.evaluate_and_stamp_reduced(
                    &mut *arenas,
                    &mut scratch,
                    probe,
                    None,
                    &mut [0.],
                );
                assert_eq!(scratch.passives[0].revision, revision);
                if change == 0 {
                    result?;
                } else {
                    assert_eq!(
                        result.unwrap_err(),
                        error("missing frozen private OSDI factors")
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn private_passive_changes_restores_and_source_steps_invalidate_zero_ulp() -> Result<()> {
        let (c, plan) = private_pair("limiter")?;
        let run = |disabled| -> Result<_> {
            let c = c.worker_clone()?;
            let mut w = c.workspace.lock().unwrap();
            let native = w.native.as_mut().unwrap();
            let pool = native.pool.clone();
            let mut arenas = pool.lock().unwrap();
            arenas.disable_private_cache = disabled;
            let mut scratch = ReducedScratch::default();
            let mut g = [0.25_f64];
            let mut cap = [0.];
            let mut k = 2.;
            let mut gmin = 1e-12;
            let mut analysis = Analysis::Tran;
            let mut bits = Vec::new();
            let saved = arenas.snapshots();
            for turn in 0..14 {
                match turn {
                    2 => g[0] = g[0].next_up(),
                    3 => cap[0] = -0.,
                    4 => cap[0] = 0.02,
                    5 => k = -0.,
                    6 => k = 0.,
                    7 => gmin = 1e-8,
                    8 => analysis = Analysis::SourceStep(0.5_f64.to_bits()),
                    9 => analysis = Analysis::SourceStep(0.75_f64.to_bits()),
                    10 => analysis = Analysis::Tran,
                    11 => arenas.restore(&saved)?,
                    12 => native.discard_trial(),
                    _ => {}
                }
                let before = arenas.private_matrix_hits;
                let x = [0.1 + turn as f64 / 256.];
                let sources = [turn as f64 * 0.015];
                bits.extend(reduced_bits(
                    &plan,
                    &mut *arenas,
                    &mut scratch,
                    ReducedStep {
                        x: &x,
                        private: &[Some(PrivateStep {
                            x: &[0.2],
                            sources: &sources,
                            g_ii: &g,
                            c_ii: &cap,
                        })],
                        t: 1.,
                        mode: EvalMode {
                            analysis,
                            ..EvalMode::SAMPLE
                        },
                        gmin,
                        k,
                    },
                )?);
                assert_eq!(
                    arenas.private_matrix_hits > before,
                    !disabled && matches!(turn, 1 | 13),
                    "turn {turn}"
                );
                bits.push(scratch.private_norm.to_bits());
                bits.extend(arenas.devices[0].state_slice().iter().map(|v| v.to_bits()));
            }
            Ok(bits)
        };
        assert_eq!(run(false)?, run(true)?);
        Ok(())
    }

    #[test]
    fn private_packed_schur_and_moving_rhs_match_scalar_bitwise() -> Result<()> {
        let mut state = 17_u64;
        let mut samples = |n: usize| -> Vec<f64> {
            (0..n)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    ((state >> 58) as f64 - 32.) / 113.
                })
                .collect()
        };
        let k = 1.7;
        for ni in 1..=5 {
            for n in ni + 1..=ni + 4 {
                let width = n + 1;
                let rows: Vec<_> = (0..n).rev().collect();
                let mut map = zams_osdi::ScatterMap::default();
                map.jacobian = (0..n as u32)
                    .flat_map(|i| (0..n as u32).map(move |j| (i, j)))
                    .collect();
                map.jacobian.extend([(1, 0), (u32::MAX, 1), (1, 0)]);
                let jr = samples(map.jacobian.len());
                let jq = samples(map.jacobian.len());
                let mut g = samples(ni * ni);
                let c = samples(ni * ni);
                for i in 0..ni {
                    g[i * ni + (ni - i - 1)] += 8.;
                }
                let mut packed = PassiveChunk::default();
                let mut fast = ReducedOutput::default();
                let mut slopes = DeviceSlopes::default();
                for turn in 0..3 {
                    let x = samples(ni);
                    let sources = samples(ni);
                    let f = samples(n);
                    let q = samples(n);
                    let out = ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                        scatter: &map,
                        f: &f,
                        q: &q,
                        jr: &jr,
                        jq: &jq,
                        lim_rhs_resist: &[-0.; 9][..n],
                        lim_rhs_react: &[0.; 9][..n],
                        limited: false,
                        bound_step: None,
                    });
                    let input = PrivateStep {
                        x: &x,
                        sources: &sources,
                        g_ii: &g,
                        c_ii: &c,
                    };
                    let block = packed.single(&input, k);
                    let flags = if turn == 2 { abi::RET_UNCHANGED_JAC } else { 0 };
                    let hit =
                        block.assemble_jacobian(flags, &rows, k, &out, &mut fast, &mut slopes)?;
                    assert_eq!(hit, turn != 0);

                    // Assemble the original scalar stamp and factor it from
                    // scratch without the packed RC or the small kernels.
                    let mut local = vec![0.; n * width];
                    for i in 0..ni {
                        local[i * width + n] = sources[i];
                        for j in 0..ni {
                            let a = g[i * ni + j] + k * c[i * ni + j];
                            local[i * width + j] = a;
                            local[i * width + n] -= a * x[j];
                        }
                    }
                    for (i, &row) in rows.iter().enumerate() {
                        local[row * width + n] += out.delta_rhs(i, k);
                    }
                    out.jacobian(k, |_, i, j, v| local[rows[i] * width + rows[j]] += v);
                    let norm = (0..ni).fold(0_f64, |m, i| m.max(local[i * width + n].abs()));
                    let mut cold = ReducedOutput {
                        local,
                        permutation: ColumnOrder::identity(ni),
                        ..Default::default()
                    };
                    cold.eliminate_general(ni, n)?;
                    assert_eq!(fast.permutation, cold.permutation);
                    assert_eq!(fast.pivots, cold.pivots);
                    assert_eq!(fast.private_norm.to_bits(), norm.to_bits());
                    assert!(
                        same_state(&fast.local, &cold.local),
                        "{ni} of {n}, turn {turn}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn private_small_pivots_match_general_elimination_bitwise() {
        // Cover strict ties, both swaps, cancellation, and rejected pivots.
        let values = [-2., -0., 1e-12, 1., 2., 2. + 1e-14];
        for ni in [1usize, 2] {
            let n = ni + 2;
            for mut code in 0..values.len().pow((ni * ni) as u32) {
                let mut local: Vec<_> = (0..n * (n + 1)).map(|i| (i as f64 - 7.) / 11.).collect();
                for i in 0..ni {
                    for j in 0..ni {
                        local[i * (n + 1) + j] = values[code % values.len()];
                        code /= values.len();
                    }
                }
                let mut fast = ReducedOutput {
                    local: local.clone(),
                    ..Default::default()
                };
                let mut reference = ReducedOutput {
                    local,
                    permutation: ColumnOrder::identity(ni),
                    ..Default::default()
                };
                let status = fast.eliminate(ni, n);
                assert_eq!(status, reference.eliminate_general(ni, n));
                if status.is_ok() {
                    assert_eq!(fast.permutation, reference.permutation);
                    assert!(same_state(&fast.local, &reference.local));
                }
            }
        }
    }

    #[test]
    fn five_row_tiles_match_scalar_scatter_and_partitioned_expansion() -> Result<()> {
        check_five_tiles::<257, 41>()?;
        // Cross two 32-callback windows and a full 128-destination stripe.
        check_five_tiles::<{ 64 * REDUCED_CHUNK + 257 }, 139>()
    }

    fn check_five_tiles<const COUNT: usize, const N: usize>() -> Result<()> {
        // All four terminal counts, a partial callback and nonzero worker
        // offsets. Tied rails are sensitive to both order and signed zero.
        let boundaries: Vec<_> = (0..COUNT)
            .map(|d| {
                (0..=d % 4)
                    .map(|p| {
                        if p == 0 {
                            0
                        } else {
                            (1 + (d + p) % (N - 1)) as u32
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        let devices: Vec<_> = boundaries
            .iter()
            .enumerate()
            .map(|(block_id, pins)| OsdiBoundaryOwnership::ClassB {
                block_id,
                local_rows: (0..5 + pins.len()).collect(),
            })
            .collect();
        let mut plan = ReducedDevicePlan {
            five: FivePins::bind(&devices, &boundaries),
            devices,
            boundaries,
            n_red: N,
            eligible_for_reduced_newton: true,
            gathers: Vec::new(),
            pattern: None,
            jac_slots: Default::default(),
        };
        assert_eq!(plan.five.len(), COUNT);
        let mut jac = Matrix::new(N);
        let mut bank = ReducedScratch::default();
        let mut outputs = Vec::new();
        for (d, pins) in plan.boundaries.iter().enumerate() {
            for &r in pins {
                for &c in pins {
                    jac.add(r as usize, c as usize, 1.);
                }
            }
            let n = 5 + pins.len();
            let mut slot = ReducedOutput {
                local: (0..n * (n + 1))
                    .map(|j| [1e16, -0., 1., -1e16, 3.][(j + d) % 5])
                    .collect(),
                permutation: ColumnOrder::identity(5),
                ..Default::default()
            };
            slot.permutation.order.swap(0, d % 5);
            for (i, row) in slot.local.chunks_exact_mut(n + 1).take(5).enumerate() {
                row[i] = (i + 1) as f64;
            }
            outputs.push(slot);
        }
        jac.freeze();
        let mut expected = jac.clone();
        bank.physical
            .devices
            .resize_with(COUNT, DeviceSlopes::default);
        bank.summaries
            .resize(COUNT.div_ceil(REDUCED_CHUNK), ReducedSummary::default());
        bank.scatter
            .five
            .resize_with(bank.summaries.len(), scatter::FiveTile::default);
        for (workers, matrix, frozen) in [
            (1, true, false),
            (4, false, false),
            (8, true, true),
            (20, true, false),
        ] {
            for (d, (out, pins)) in outputs.iter_mut().zip(&plan.five).enumerate() {
                let width = pins.len as usize + 6;
                for row in out.local.chunks_exact_mut(width).skip(5) {
                    row[width - 1] = [1e16, 1., -1e16, -0.][(d + workers) % 4];
                    if matrix && !frozen {
                        row[5] = [1e16, 1., -1e16, -0.][(d + workers) % 4];
                    }
                }
            }
            for (j, (tile, summary)) in bank
                .scatter
                .five
                .iter_mut()
                .zip(&mut bank.summaries)
                .enumerate()
            {
                let first = j * REDUCED_CHUNK;
                summary.frozen_mask = if frozen { u16::MAX } else { 0 };
                let end = (first + REDUCED_CHUNK).min(COUNT);
                tile.collect(
                    &outputs[first..end],
                    &plan.five[first..],
                    if matrix { !summary.frozen_mask } else { 0 },
                );
            }
            for (_, v) in jac.entries_mut().iter_mut().chain(expected.entries_mut()) {
                *v = -0.;
            }
            let mut rhs = [-0.; N];
            let mut reference = rhs;
            plan.scatter_reduced::<true>(
                &outputs,
                &bank.physical.devices,
                &mut reference,
                |r, c, v| {
                    if matrix {
                        expected.add(r as usize, c as usize, v);
                    }
                },
            );
            plan.stamp_reduced(
                &outputs,
                &mut bank,
                &mut rhs,
                matrix.then_some(&mut jac),
                workers,
                1.,
                None,
            )?;
            assert!(same_state(&reference, &rhs));
            assert!(jac.value_bits().eq(expected.value_bits()));
            if matrix {
                // A second packed allocation must not reuse the first
                // matrix's binding. The insertion path consumes the same tile.
                let mut other = jac.clone();
                for (_, v) in other.entries_mut() {
                    *v = -0.;
                }
                assert!(!plan.jac_slots.get().unwrap().matches(&other));
                let mut rhs = [-0.; N];
                plan.stamp_reduced(
                    &outputs,
                    &mut bank,
                    &mut rhs,
                    Some(&mut other),
                    workers,
                    1.,
                    None,
                )?;
                assert!(same_state(&reference, &rhs));
                assert!(other.value_bits().eq(expected.value_bits()));
            }
        }
        bank.outputs = outputs;
        let offsets: Vec<_> = (0..=COUNT).map(|d| 5 * d).collect();
        let red = [0.125; N];
        let mut dx = vec![0.; 5 * COUNT];
        for range in [0..129, 129..COUNT] {
            let part = &mut dx[offsets[range.start]..offsets[range.end]];
            plan.expand_private_range(&bank, &red, range, &offsets, part)?;
        }
        let mut bad = offsets.clone();
        bad[128] -= 1;
        assert!(plan
            .expand_private_range(&bank, &red, 0..COUNT, &bad, &mut vec![0.; dx.len()])
            .is_err());
        plan.five.clear();
        let mut reference = vec![0.; dx.len()];
        plan.expand_private_range(&bank, &red, 0..COUNT, &offsets, &mut reference)?;
        assert!(same_state(&reference, &dx));
        Ok(())
    }

    #[test]
    fn private_five_rook_and_backsolve_match_general_bitwise() -> Result<()> {
        let mut state = 17_u64;
        let mut sample = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 58) as f64 - 32.) / 13.
        };
        for nb in [0, 1, 2, 3, 4, 7, DENSE_MAX - 5] {
            let n = 5 + nb;
            let width = n + 1;
            let boundary: Vec<_> = (0..nb as u32).rev().collect();
            let plan = ReducedDevicePlan {
                devices: vec![OsdiBoundaryOwnership::ClassB {
                    block_id: 0,
                    local_rows: (0..n).collect(),
                }],
                eligible_for_reduced_newton: true,
                n_red: nb,
                boundaries: vec![boundary.clone()],
                gathers: Vec::new(),
                five: Vec::new(),
                pattern: None,
                jac_slots: Default::default(),
            };
            let red: Vec<_> = (0..nb).map(|_| sample()).collect();
            for case in 0..64 {
                let mut local: Vec<_> = (0..n * width).map(|_| sample()).collect();
                if case < 5 {
                    for (i, row) in local.chunks_exact_mut(width).take(5).enumerate() {
                        row[..5].fill(-0.);
                        row[i] = 1.;
                    }
                    match case {
                        0 => local[1] = -1., // tied diagonal
                        1 => {
                            local[1] = 1.;
                            local[width] = 1.;
                            local[width + 1] = 1. + f64::EPSILON;
                        }
                        2 => local[4 * width + 4] = 0.,
                        3 => local[2 * width + 2] = f64::NAN,
                        _ => local[n] = f64::INFINITY,
                    }
                }
                let mut fast = ReducedOutput {
                    local: local.clone(),
                    ..Default::default()
                };
                let mut reference = ReducedOutput {
                    local,
                    permutation: ColumnOrder::identity(5),
                    ..Default::default()
                };
                let status = fast.eliminate(5, n);
                assert_eq!(status, reference.eliminate_general(5, n));
                if (1..5).contains(&case) {
                    assert!(status.is_err());
                    continue;
                }
                status?;
                assert_eq!(fast.permutation, reference.permutation);
                assert!(same_state(&fast.local, &reference.local));
                let mut expected = [0.; 5];
                for i in (0..5).rev() {
                    let row = &reference.local[i * width..][..width];
                    let mut rhs = row[n];
                    for (&v, &r) in row[5..n].iter().zip(&boundary) {
                        rhs -= v * red[r as usize];
                    }
                    for j in i + 1..5 {
                        rhs -= row[j] * expected[reference.permutation.order[j] as usize];
                    }
                    expected[reference.permutation.order[i] as usize] = rhs / row[i];
                }
                if nb == 4 {
                    let mut dx = [0.; 5];
                    fast.expand_five::<10>(&boundary, &red, &mut dx)?;
                    assert!(same_state(&expected, &dx));
                }
                let scratch = ReducedScratch {
                    outputs: vec![fast],
                    ..Default::default()
                };
                let mut actual = [Vec::new()];
                plan.expand_private_deltas(&scratch, &red, &mut actual)?;
                assert!(same_state(&expected, &actual[0]));
            }
        }
        Ok(())
    }

    #[test]
    fn four_pin_affine_matches_binary_class_b_assembly_and_expansion() -> Result<()> {
        // Power-of-two coefficients isolate layout and permutation errors
        // from rounding changes due to precontracting the four pin rows.
        let mut map = zams_osdi::ScatterMap::default();
        map.jacobian = (0..4)
            .flat_map(|i| [(i, i + 5), (i + 5, i), (i + 5, i + 5)])
            .collect();
        let jr = [-0.5, -0.5, 1.].repeat(4);
        let g: [f64; 25] = std::array::from_fn(|i| if i % 6 == 0 { 2. } else { 0. });
        let rows = [0, 1, 2, 3, 4, 5, 6, 7, 8];
        let assemble = |pins: [f64; 4], x: [f64; 5]| -> Result<ReducedOutput> {
            let step = PrivateStep {
                x: &x,
                sources: &[0.25; 5],
                g_ii: &g,
                c_ii: &[0.; 25],
            };
            let mut f = [0.; 9];
            for i in 0..4 {
                f[i] = -0.5 * pins[i];
                f[i + 5] = pins[i] - 0.5 * x[i];
            }
            let out = ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                scatter: &map,
                f: &f,
                q: &[0.; 9],
                jr: &jr,
                jq: &[0.; 12],
                lim_rhs_resist: &[0.; 9],
                lim_rhs_react: &[0.; 9],
                limited: false,
                bound_step: None,
            });
            let mut slot = ReducedOutput::default();
            PassiveChunk::default()
                .single(&step, 1.)
                .assemble::<false>(
                    &rows,
                    1.,
                    &out,
                    &mut slot,
                    &mut DeviceSlopes::default(),
                    false,
                )?;
            Ok(slot)
        };
        let pins = [0.25, 0.5, 0.75, 1.];
        let mut slot = assemble(pins, [0.; 5])?;
        let delta = [1. / 16384., -1. / 32768., 0., 1. / 8192.];
        let moved = std::array::from_fn(|i| pins[i] + delta[i]);
        let x = [0.25, -0.5, 0., 0.125, -0.25];
        let cold = assemble(moved, x)?;
        let mut anchor = CompactAffine4::default();
        anchor.capture(&slot, pins, 1.);
        let private =
            std::array::from_fn(|i| 0.25 - 2. * x[i] + if i < 4 { 0.5 * moved[i] } else { 0. });
        anchor.apply(&mut slot, delta, private)?;
        assert!(same_state(&slot.local, &cold.local));
        let mut actual = [0.; 5];
        let mut expected = [0.; 5];
        slot.expand_five::<10>(&[2, 0, 1, 3], &delta, &mut actual)?;
        cold.expand_five::<10>(&[2, 0, 1, 3], &delta, &mut expected)?;
        assert!(same_state(&actual, &expected));
        Ok(())
    }

    #[test]
    fn compact_affine_requires_exact_weight_and_checks_each_pin_from_the_anchor() {
        let mut anchor = CompactAffine4::default();
        let radius = 150e-6;
        assert!(anchor.delta(0., [0.; 4], radius).is_none());
        anchor.valid = true;
        assert!(anchor.delta(-0., [0.; 4], radius).is_none());
        for i in 0..4 {
            for sign in [-1., 1.] {
                let mut pins = [0.; 4];
                pins[i] = sign * radius;
                assert_eq!(anchor.delta(0., pins, radius), Some(pins));
                pins[i] = sign * radius.next_up();
                assert!(anchor.delta(0., pins, radius).is_none());
            }
        }
    }

    #[test]
    fn affine_schur_is_mx_only_and_switchable() {
        for key in ["ZAMS_MX_AFFINE_SCHUR", "ZAMS_MX_AFFINE_UV"] {
            assert!(zams_api::ZamsEnv::parse([(key, "1")]).is_err());
        }
    }

    #[test]
    fn packed_schur5_k_only_retains_tied_descriptor_order() -> Result<()> {
        let mut map = zams_osdi::ScatterMap::default();
        map.jacobian = vec![(0, 0), (0, 0), (0, 5), (5, 0), (6, 6), (6, 6)];
        let step = PrivateStep {
            x: &[0.2; 5],
            sources: &[1.; 5],
            g_ii: &std::array::from_fn::<_, 25, _>(|i| if i % 6 == 0 { 3. } else { 0. }),
            c_ii: &[0.025; 25],
        };
        let stamp = |jq: &'static [f64]| {
            ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                scatter: &map,
                f: &[0.1; 9],
                q: &[0.02; 9],
                jr: &[0.11, 0.07, -0.31, 0.1, 1e16, -1e16],
                jq,
                lim_rhs_resist: &[0.; 9],
                lim_rhs_react: &[0.; 9],
                limited: false,
                bound_step: None,
            })
        };
        let rows = [0, 1, 2, 3, 4, 5, 6, 7, 8];
        let mut cached = ReducedOutput::default();
        let mut slopes = DeviceSlopes::default();
        let full = stamp(&[0.01, 0.02, 0.09, 0.05, 0.1, 0.3]);
        let mut packed = PassiveChunk::default();
        packed.single(&step, 1.).assemble_jacobian(
            0,
            &rows,
            1.,
            &full,
            &mut cached,
            &mut slopes,
        )?;
        for k in [3., 1., -0., 0.] {
            let mut cold = ReducedOutput::default();
            let mut expected = DeviceSlopes::default();
            let step = packed.single(&step, k);
            step.assemble_generic(&rows, k, &full, &mut cold, &mut expected, false)?;
            // A new integration weight must replay the original split descriptors.
            assert!(!step.assemble_jacobian(
                abi::RET_UNCHANGED_JAC,
                &rows,
                k,
                &full,
                &mut cached,
                &mut slopes
            )?);
            assert!(same_state(&cached.local, &cold.local));
            assert!(same_state(&slopes.combined, &expected.combined));
            assert_eq!(cached.private_norm.to_bits(), cold.private_norm.to_bits());
        }
        Ok(())
    }

    #[test]
    fn mx_schur5_private_norm_expansion_and_rollback_zero_ulp_workers() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let mut b = bsim4_anchor_builder(path)?;
        b.libraries.experimental_anchor = Some(false);
        let nodes = ["d", "g", "s", "b"].map(|name| b.node(name));
        const COUNT: usize = 20 * 10 * REDUCED_CHUNK + 1;
        for _ in 0..COUNT {
            b.add_osdi_instance(
                "bsim4_ecl",
                &[("rbodymod".into(), 1.), ("rsh".into(), 12.5)],
                &[],
                &[("nrd".into(), 0.75), ("nrs".into(), 1.25)],
                &nodes,
                27.,
            )?;
        }
        let c = b.build()?;
        let blocks: Vec<_> = c
            .core
            .layouts
            .iter()
            .map(|layout| {
                assert_eq!(layout.rows().len(), 9);
                Some(PrivateDeviceBlock {
                    interior: &layout.rows()[4..],
                    boundary: &[0, 1, 2, 3],
                })
            })
            .collect();
        let mut red = vec![None; c.core.init.len()];
        red[..4].copy_from_slice(&[Some(2), Some(0), Some(3), Some(1)]);
        let kept: Vec<_> = red.iter().map(Option::is_some).collect();
        let plan = ReducedDevicePlan::build(&c.core, &kept, &red, &blocks);
        assert!(plan.eligible_for_reduced_newton);
        assert_eq!(plan.gathers[0].schur5, u16::MAX);
        assert!(plan.gathers.iter().all(|g| g.direct));
        // Give the scalar reference neither the five-row layout nor
        // precompiled descriptor destinations.
        let mut scalar = ReducedDevicePlan::build(&c.core, &kept, &red, &blocks);
        scalar.five.clear();
        scalar.pattern = None;
        scalar.gathers = scalar
            .devices
            .chunks(REDUCED_CHUNK)
            .map(|chunk| ChunkGather::new(chunk, &scalar.boundaries))
            .collect();
        let mut reference = None;
        for (plan, workers) in [
            (&scalar, 1),
            (&plan, 1),
            (&plan, 6),
            (&plan, 12),
            (&plan, 20),
        ] {
            assert_eq!(eval_workers(workers, COUNT), workers);
            let c = c.worker_clone()?;
            let mut w = c.workspace.lock().unwrap();
            let native = w.native.as_mut().unwrap();
            let mut arenas = native.pool.lock().unwrap();
            arenas.workers = workers;
            arenas.bsim4_preset = abi::EVAL_BYPASS_MX;
            let mut scratch = ReducedScratch::default();
            // Exercise both unobserved interiors and physical rows that
            // must keep their original combined descriptor slopes.
            scratch.physical.push(super::super::PhysicalStamp {
                device: 0,
                jr: vec![0.; 62],
                jq: vec![0.; 62],
            });
            let mut matrix = Matrix::new(4);
            for i in 0..4 {
                for j in 0..4 {
                    matrix.add(i, j, 1.);
                }
            }
            matrix.freeze();
            let mut run = |arenas: &mut Arenas,
                           s: &mut ReducedScratch,
                           dv: f64,
                           jac: bool,
                           k: f64,
                           source: f64,
                           limit: bool|
             -> Result<_> {
                let x = [0.73 + dv, -0.12, 0.413, 0.];
                let xi = [0.413 + dv / 2., 0., -0.12, -0.13, -0.14];
                let g: [f64; 25] = std::array::from_fn(|i| if i % 6 == 0 { 2. } else { 0. });
                let sources = [source, 0., 0., 0., 0.];
                let private: Vec<_> = (0..COUNT)
                    .map(|i| {
                        Some(PrivateStep {
                            x: &xi,
                            g_ii: &g,
                            c_ii: &[1e-15; 25],
                            sources: if i == 1 { &sources } else { &[0.; 5] },
                        })
                    })
                    .collect();
                for (_, v) in matrix.entries_mut() {
                    *v = 0.;
                }
                let mut rhs = [0.; 4];
                let status = plan.evaluate_and_stamp_reduced(
                    &mut *arenas,
                    s,
                    ReducedStep {
                        x: &x,
                        private: &private,
                        t: 1.,
                        mode: EvalMode {
                            limit,
                            ..EvalMode::SAMPLE
                        },
                        gmin: 1e-12,
                        k,
                    },
                    jac.then_some(&mut matrix),
                    &mut rhs,
                )?;
                let mut dx = vec![Vec::new(); COUNT];
                plan.expand_private_deltas(s, &[0.01, -0.02, 0.03, -0.04], &mut dx)?;
                assert_eq!(s.factors.is_empty(), plan.five.is_empty());
                if let Some(pattern) = &plan.pattern {
                    assert!(Arc::ptr_eq(
                        &pattern.scatter,
                        &plan.jac_slots.get().unwrap().scatter
                    ));
                }
                let mut bits = vec![
                    status.0 as u64,
                    status.1.to_bits(),
                    s.private_norm.to_bits(),
                ];
                bits.extend(dx.iter().flatten().map(|v| v.to_bits()));
                bits.extend(
                    arenas
                        .devices
                        .iter()
                        .flat_map(|a| a.state_slice().iter().map(|v| v.to_bits())),
                );
                bits.extend(matrix.value_bits());
                bits.push(s.has_limit_correction() as u64);
                Ok((rhs, bits))
            };
            let k = 1e9;
            run(&mut arenas, &mut scratch, 0., true, k, 0., false)?;
            run(&mut arenas, &mut scratch, 0., true, k, 0., true)?;
            let saved = arenas.snapshots();
            let start = run(&mut arenas, &mut scratch, 0., true, k, 0., true)?;
            let moved = run(&mut arenas, &mut scratch, 1e-9, true, k, 0., true)?;
            let exact = run(&mut arenas, &mut scratch, 1e-9, false, k, 0., true)?;
            assert!(same_state(&moved.0, &exact.0));
            assert_eq!(moved.1[..3], exact.1[..3]);
            run(&mut arenas, &mut scratch, 2e-9, false, k, -0., true)?;
            run(&mut arenas, &mut scratch, 0.3, true, k, 0., true)?;
            arenas.restore(&saved)?;
            arenas.reset_bypass();
            let retry = run(&mut arenas, &mut scratch, 0., true, k, 0., true)?;
            assert!(same_state(&start.0, &retry.0));
            assert_eq!(start.1, retry.1);
            // Repeat the ordinary MxHot and full RHS assembly after rollback.
            let ordinary = run(&mut arenas, &mut scratch, 1e-9, true, k, 0., true)?;
            assert_eq!(ordinary.1, moved.1);
            for (a, b) in moved.0.into_iter().zip(ordinary.0) {
                assert!((a - b).abs() < 1e-12, "{a} {b}");
            }
            run(&mut arenas, &mut scratch, 1e-9, true, k * 2., 0., true)?;
            // Refresh at x0, observe one successful MX motion, then
            // contract within that certificate. No native lane should
            // execute in the reduced pass for the smaller movement.
            arenas.reset_bypass();
            run(&mut arenas, &mut scratch, 0., true, k, 0., true)?;
            let before_probe = run(&mut arenas, &mut scratch, 4e-9, true, k, 0., true)?;
            let direct = run(&mut arenas, &mut scratch, 1e-9, false, k, 0., true)?;
            drop(arenas);
            scratch.restore_probe(native)?;
            let mut arenas = native.pool.lock().unwrap();
            let rolled_back = run(&mut arenas, &mut scratch, 4e-9, true, k, 0., true)?;
            assert_eq!(rolled_back.1, before_probe.1);
            let reference_probe = run(&mut arenas, &mut scratch, 1e-9, false, k, 0., true)?;
            assert_eq!(direct.1, reference_probe.1);
            let trace = moved
                .0
                .map(f64::to_bits)
                .into_iter()
                .chain(moved.1)
                .chain(direct.0.map(f64::to_bits))
                .chain(direct.1)
                .collect::<Vec<_>>();
            assert_eq!(reference.get_or_insert_with(|| trace.clone()), &trace);
            for preset in [0, abi::EVAL_BYPASS_AX] {
                arenas.reset_bypass();
                arenas.bsim4_preset = preset;
                let first = run(&mut arenas, &mut scratch, 0., true, k, 0., true)?;
                let second = run(&mut arenas, &mut scratch, 0., true, k, 0., true)?;
                assert!(same_state(&first.0, &second.0));
                assert_eq!(first.1, second.1);
            }
        }
        Ok(())
    }

    #[test]
    fn active_five_by_nine_replays_only_bit_identical_factors() -> Result<()> {
        let mut map = zams_osdi::ScatterMap::default();
        map.jacobian = (0..9).flat_map(|i| (0..9).map(move |j| (i, j))).collect();
        map.jacobian.extend([(2, 3), (u32::MAX, 0)]);
        let rows = [2, 0, 4, 1, 3, 8, 6, 5, 7];
        let mut g = [0.; 25];
        for i in 0..5 {
            g[i * 5 + i] = 2. + i as f64;
        }
        g[20] = -9.;
        let mut c = [0.; 25];
        let mut jr: [f64; 83] = std::array::from_fn(|i| (i as f64 - 31.) / 101.);
        let mut jq = [0.03125; 83];
        let mut slot = ReducedOutput::default();
        let mut slopes = DeviceSlopes::default();
        let mut packed = PassiveChunk::default();
        let mut k = 2_f64;
        for turn in 0..9 {
            match turn {
                2 => jr[82] = f64::NAN, // inactive
                3 => g[1] = -0.,
                4 => c[1] = -0.,
                5 => k = k.next_up(),
                6 => jr[81] = jr[81].next_up(),
                7 => jq[80] = -0.03125,
                _ => {}
            }
            let x = [turn as f64 / 11., -0., 0.3, 0.1, -0.2];
            let step = PrivateStep {
                x: &x,
                g_ii: &g,
                c_ii: &c,
                sources: &[2., 1., 3., 0., -1.],
            };
            let f = [turn as f64 / 7.; 9];
            let out = ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                scatter: &map,
                f: &f,
                q: &[0.1; 9],
                jr: &jr,
                jq: &jq,
                lim_rhs_resist: &[-0.; 9],
                lim_rhs_react: &[0.; 9],
                limited: false,
                bound_step: None,
            });
            let step = packed.single(&step, k);
            let frozen = step.matches_active(k, &out, &slot, &slopes);
            assert_eq!(frozen, matches!(turn, 1 | 2 | 8), "turn {turn}");
            step.assemble::<false>(&rows, k, &out, &mut slot, &mut slopes, frozen)?;
            let mut cold = ReducedOutput::default();
            step.assemble_generic(
                &rows,
                k,
                &out,
                &mut cold,
                &mut DeviceSlopes::default(),
                false,
            )?;
            assert_eq!(slot.permutation, cold.permutation);
            assert_eq!(slot.pivots, cold.pivots);
            assert_eq!(slot.private_norm.to_bits(), cold.private_norm.to_bits());
            assert!(same_state(&slot.local, &cold.local));
        }
        Ok(())
    }

    #[test]
    fn native_private_rhs_requires_exact_inputs_and_history() -> Result<()> {
        let rows = [0, 1, 2, 3, 4, 5, 6, 7, 8];
        let mut slot = ReducedOutput::default();
        let mut slopes = DeviceSlopes::default();
        let mut packed = PassiveChunk::default();
        let g: [f64; 25] = std::array::from_fn(|i| if i % 6 == 0 { 1. } else { 0. });
        let mut data = [[0.; 9]; 6];
        for turn in 0..=6 {
            if turn != 0 {
                // Pin each source of signed zero separately, including
                // limiter corrections whose numerical sum is unchanged.
                data[turn - 1][0] = -0.;
            }
            let step = PrivateStep {
                x: &data[0][..5],
                sources: &data[1][..5],
                g_ii: &g,
                c_ii: &[0.; 25],
            };
            let out = ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                scatter: &Default::default(),
                f: &data[2],
                q: &data[3],
                lim_rhs_resist: &data[4],
                lim_rhs_react: &data[5],
                jr: &[],
                jq: &[],
                limited: false,
                bound_step: None,
            });
            let step = packed.single(&step, 2.);
            if turn != 0 {
                assert_eq!(step.active_reuse(2., &out, &mut slot, true), Reuse::Matrix);
            }
            step.assemble::<true>(&rows, 2., &out, &mut slot, &mut slopes, false)?;
            assert_eq!(
                step.active_reuse(2., &out, &mut slot, true),
                Reuse::MatrixAndRhs
            );
            assert_eq!(
                step.active_reuse(2_f64.next_up(), &out, &mut slot, true),
                Reuse::Matrix
            );
            step.assemble::<true>(&rows, 2., &out, &mut slot, &mut slopes, true)?;
        }
        Ok(())
    }

    #[test]
    fn only_dormant_private_jacobians_retain_the_rhs_key() -> Result<()> {
        let rows = [0, 1, 2, 3, 4, 5, 6, 7, 8];
        let g: [f64; 25] = std::array::from_fn(|i| if i % 6 == 0 { 1. } else { 0. });
        let step = PrivateStep {
            x: &[0.; 5],
            sources: &[0.; 5],
            g_ii: &g,
            c_ii: &[0.; 25],
        };
        let map = zams_osdi::ScatterMap::default();
        let stamp = |f: &'static [f64]| {
            ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                scatter: &map,
                f,
                q: &[0.; 9],
                lim_rhs_resist: &[0.; 9],
                lim_rhs_react: &[0.; 9],
                jr: &[],
                jq: &[],
                limited: false,
                bound_step: None,
            })
        };
        let mut slot = ReducedOutput::default();
        let mut slopes = DeviceSlopes::default();
        let mut packed = PassiveChunk::default();
        let step = packed.single(&step, 2.);
        let moving = abi::RET_UNCHANGED_JAC | abi::RET_ANCHOR_HIT;
        let dormant = moving | abi::RET_DORMANT_EXACT;
        for bits in [0, moving] {
            step.assemble_jacobian(bits, &rows, 2., &stamp(&[1.; 9]), &mut slot, &mut slopes)?;
            assert_eq!(slot.active_rhs.capacity(), 0);
        }
        for residual in [false, true] {
            step.assemble_jacobian(dormant, &rows, 2., &stamp(&[1.; 9]), &mut slot, &mut slopes)?;
            assert!(!slot.active_rhs.is_empty());
            assert_eq!(slot.local[9], -1.);
            let out = stamp(&[2.; 9]);
            if residual {
                step.assemble::<false>(&rows, 2., &out, &mut slot, &mut slopes, true)?;
            } else {
                step.assemble_jacobian(moving, &rows, 2., &out, &mut slot, &mut slopes)?;
            }
            assert!(slot.active_rhs.is_empty());
            assert_eq!(slot.local[9], -2.);
        }
        Ok(())
    }

    #[test]
    fn unchanged_jacobian_skips_descriptor_scan_and_matches_cold_schur_bits() -> Result<()> {
        let mut map = zams_osdi::ScatterMap::default();
        map.jacobian = (0..46).map(|i| (i % 9, (i * 5 + i / 9) % 9)).collect();
        let rows = [2, 0, 4, 1, 3, 8, 6, 5, 7];
        let g: [f64; 25] = std::array::from_fn(|i| if i % 6 == 0 { 5. } else { 0. });
        let mut input = PrivateStep {
            x: &[0.1, -0., 0.2, 0.3, -0.4],
            g_ii: &g,
            c_ii: &[0.; 25],
            sources: &[2., 1., 3., 0., -1.],
        };
        let jr: [f64; 46] = std::array::from_fn(|i| (i as f64 - 10.) / 101.);
        let stamp = |f: &'static [f64], jq: &'static [f64]| {
            ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                scatter: &map,
                f,
                q: &[0.1; 9],
                jr: &jr,
                jq,
                lim_rhs_resist: &[-0.; 9],
                lim_rhs_react: &[0.; 9],
                limited: false,
                bound_step: None,
            })
        };
        let mut slot = ReducedOutput::default();
        let mut slopes = DeviceSlopes::default();
        let mut packed = PassiveChunk::default();
        let step = packed.single(&input, 2.);
        let flags = abi::RET_UNCHANGED_JAC | abi::RET_ANCHOR_HIT;
        assert!(!step.unchanged_jacobian(flags, 2., &slot));
        step.assemble::<false>(
            &rows,
            2.,
            &stamp(&[0.; 9], &[0.125; 46]),
            &mut slot,
            &mut slopes,
            false,
        )?;
        let mut cold = ReducedOutput::default();
        step.assemble::<false>(
            &rows,
            2.,
            &stamp(&[0.7; 9], &[0.125; 46]),
            &mut cold,
            &mut DeviceSlopes::default(),
            false,
        )?;
        // No JQ storage: touching even the first descriptor would panic.
        assert!(step.assemble_jacobian(
            flags,
            &rows,
            2.,
            &stamp(&[0.7; 9], &[]),
            &mut slot,
            &mut slopes
        )?);
        assert!(same_state(&slot.local, &cold.local));
        assert_eq!(slot.private_norm.to_bits(), cold.private_norm.to_bits());
        assert_eq!(slot.permutation, cold.permutation);
        assert!(!step.unchanged_jacobian(abi::RET_ANCHOR_HIT, 2., &slot));
        assert!(!step.unchanged_jacobian(flags, 2_f64.next_up(), &slot));
        input.c_ii = &[-0.; 25];
        let step = packed.single(&input, 2.);
        assert!(!step.unchanged_jacobian(flags, 2., &slot));
        Ok(())
    }

    #[test]
    fn anchor_residual_replays_private_and_boundary_bits_only_for_identical_inputs() -> Result<()> {
        let mut map = zams_osdi::ScatterMap::default();
        map.jacobian = (0..9).map(|i| (i, (i + 1) % 9)).collect();
        let rows = [0, 1, 2, 3, 4, 5, 6, 7, 8];
        let g: [f64; 25] = std::array::from_fn(|i| if i % 6 == 0 { 3. } else { 0. });
        let out = ReducedValues::Active(zams_osdi::InstanceEvalOutput {
            scatter: &map,
            f: &[0.7; 9],
            q: &[0.1; 9],
            jr: &[0.5; 9],
            jq: &[0.125; 9],
            lim_rhs_resist: &[-0.; 9],
            lim_rhs_react: &[0.; 9],
            limited: false,
            bound_step: None,
        });
        let mut slot = ReducedOutput::default();
        let mut cold = ReducedOutput::default();
        let mut slopes = DeviceSlopes::default();
        let mut packed = PassiveChunk::default();
        let mut bias = [0.1, -0., 0.2, 0.3, -0.4, 0., 0.6, 0.8, 1.];
        let mut sources = [2., 1., 3., 0., -1.];
        for turn in 0..7 {
            match turn {
                2 => bias[5] = -0.,
                3 => bias[1] = 0.,
                4 => sources[2] = 4.,
                _ => {}
            }
            let step = PrivateStep {
                x: &bias[..5],
                g_ii: &g,
                c_ii: &[0.; 25],
                sources: &sources,
            };
            let step = packed.single(&step, 2.);
            if turn == 0 {
                step.assemble::<false>(&rows, 2., &out, &mut slot, &mut slopes, false)?;
            }
            let flags = if turn == 5 { 0 } else { abi::RET_ANCHOR_HIT };
            let replay = step.residual(
                flags,
                bias.into_iter(),
                &rows,
                2.,
                &out,
                &mut slot,
                &mut slopes,
            )?;
            assert_eq!(replay, matches!(turn, 1 | 6));
            step.assemble::<false>(
                &rows,
                2.,
                &out,
                &mut cold,
                &mut DeviceSlopes::default(),
                false,
            )?;
            assert!(same_state(&slot.local, &cold.local));
            assert_eq!(slot.private_norm.to_bits(), cold.private_norm.to_bits());
        }
        Ok(())
    }

    #[test]
    fn private_five_cached_pivots_replay_rhs_bitwise() -> Result<()> {
        let out = zams_osdi::InstanceEvalOutput {
            scatter: &Default::default(),
            f: &[0.; 5],
            q: &[0.; 5],
            jr: &[],
            jq: &[],
            lim_rhs_resist: &[0.; 5],
            lim_rhs_react: &[0.; 5],
            limited: false,
            bound_step: None,
        };
        let anchor = Arc::new(Anchor::capture(&[0.; 5], None, &[], &[], &out, 1, 0.));
        let out = ReducedValues::Active(out);
        let rows = [0, 1, 2, 3, 4];
        let mut cached = ReducedOutput::default();
        let mut slopes = DeviceSlopes::default();
        let mut packed = PassiveChunk::default();
        for (v, expected) in [(0., Reuse::None), (0.7, Reuse::Matrix)] {
            let step = PrivateStep {
                x: &[v, 0.2, 0.3, 0.4, 0.5],
                g_ii: &[
                    1., 0., 0., 0., 0., 2., 3., 0., 0., 0., 0., 4., 5., 0., 0., 0., 0., 6., 7., 0.,
                    0., 0., 0., 8., 9.,
                ],
                c_ii: &[0.; 25],
                sources: &[1., 2., 3., 4., 5.],
            };
            let step = packed.single(&step, 1.);
            assert_eq!(
                step.prepare_cache(&mut cached.cache, &anchor, 0, &rows, 1., &[]),
                expected
            );
            step.assemble::<false>(&rows, 1., &out, &mut cached, &mut slopes, false)?;
            assert_eq!(cached.pivots[0], 4);
            assert_eq!(cached.permutation.order[0], 4);
            let mut cold = ReducedOutput::default();
            step.assemble::<false>(&rows, 1., &out, &mut cold, &mut slopes, false)?;
            assert_eq!(cached.permutation, cold.permutation);
            assert!(same_state(&cached.local, &cold.local));
        }
        Ok(())
    }

    #[test]
    fn private_rook_recovers_cutoff_delta_and_rejects_cancellation() -> Result<()> {
        let plan = ReducedDevicePlan {
            devices: vec![OsdiBoundaryOwnership::ClassB {
                block_id: 0,
                local_rows: vec![0, 1, 2],
            }],
            eligible_for_reduced_newton: true,
            n_red: 1,
            boundaries: vec![vec![0]],
            gathers: Vec::new(),
            five: Vec::new(),
            pattern: None,
            jac_slots: Default::default(),
        };
        // Column 1's original maximum is 100. The tiny independent
        // conductance is resolved even though 100 * rank_threshold(2)
        // exceeds gmin. The rook also exchanges columns here.
        let mut saved = ReducedOutput {
            local: vec![
                50., 100., -50., 200., 1e-12, 0., 0., 2e-12, 0., -100., 100., 0.,
            ],
            ..Default::default()
        };
        saved.eliminate(2, 3)?;
        assert_eq!(saved.permutation.columns(), [1, 0]);
        let scratch = ReducedScratch {
            outputs: vec![saved],
            ..Default::default()
        };
        let mut dx = [Vec::new()];
        plan.expand_private_deltas(&scratch, &[2.], &mut dx)?;
        assert_eq!(dx[0], [2., 2.]);
        plan.expand_private_deltas(&scratch, &[0.], &mut dx)?;
        assert_eq!(dx[0], [2., 1.]);
        assert!(plan.expand_private_deltas(&scratch, &[], &mut dx).is_err());
        let mut cancelled = ReducedOutput {
            local: vec![100., 100., 0., 100., 100. + 1e-12, 0.],
            ..Default::default()
        };
        assert!(cancelled.eliminate(2, 2).is_err());
        Ok(())
    }

    #[test]
    fn reduced_singular_private_block_does_not_scatter_partial_stamps() -> Result<()> {
        let mut b = mock_mos_builder()?;
        let d = b.node("d");
        let g = b.node("g");
        for gate in [d, g] {
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[("rd".into(), 0.)],
                &[d, gate, GROUND, GROUND],
                27.,
            )?;
        }
        let c = b.build()?;
        // The private gate has no DC current equation. The other MOS is
        // entirely on the boundary and would otherwise change both outputs.
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true, false],
            &[Some(0), None],
            &[Some(PrivateDeviceBlock {
                interior: &[1],
                boundary: &[0],
            })],
        );
        assert!(plan.eligible_for_reduced_newton);
        let step = ReducedStep {
            x: &[0.9],
            private: &[Some(PrivateStep {
                x: &[0.8],
                g_ii: &[0.],
                c_ii: &[0.1],
                sources: &[0.],
            })],
            t: 0.,
            mode: EvalMode {
                analysis: Analysis::Dc,
                ..EvalMode::SAMPLE
            },
            gmin: 0.,
            k: 0.,
        };
        let mut w = c.workspace.lock().unwrap();
        let mut jac = Matrix::new(1);
        jac.add(0, 0, 2.);
        let mut rhs = [1.];
        assert!(plan
            .evaluate_and_stamp_reduced(
                w.native.as_mut().unwrap(),
                &mut ReducedScratch::default(),
                step,
                Some(&mut jac),
                &mut rhs
            )
            .is_err());
        assert_eq!(jac.get(0, 0), 2.);
        assert_eq!(rhs, [1.]);
        Ok(())
    }

    #[test]
    fn reduced_fatal_callback_takes_priority_over_private_pivot() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("limiter")?;
        let pin = b.node("out");
        let p = b.private_node();
        let q = b.private_node();
        // The floating limiter has a singular private block. The boundary
        // limiter reports a fatal error at its kink without a -0.0 history.
        for pins in [[p, q], [pin, GROUND]] {
            b.add_osdi_instance("limiter", &[], &[], &[], &pins, 27.)?;
        }
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true, false, false],
            &[Some(0), None, None],
            &[Some(PrivateDeviceBlock {
                interior: &[p.0, q.0],
                boundary: &[],
            })],
        );
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        for workers in [2, 1] {
            n.set_workers(workers);
            if workers == 1 {
                // Split the callbacks into separate runs within one chunk.
                n.begin_trial(Default::default(), None, 1., false);
                n.devices[1].init_on_wake = true;
            }
            let mut run = |bias| {
                reduced_bits(
                    &plan,
                    &mut *n,
                    &mut ReducedScratch::default(),
                    ReducedStep {
                        x: &[bias],
                        private: &[Some(PrivateStep {
                            x: &[0.; 2],
                            g_ii: &[0.; 4],
                            c_ii: &[0.; 4],
                            sources: &[0.; 2],
                        })],
                        t: 1.,
                        mode: EvalMode {
                            limit: true,
                            ..EvalMode::SAMPLE
                        },
                        gmin: c.core.gmin,
                        k: 0.,
                    },
                )
                .unwrap_err()
            };
            assert!(is_fatal_osdi_error(&run(1. / 256.)), "{workers} workers");
            assert_eq!(run(0.), error("unresolved private OSDI pivot"));
        }
        Ok(())
    }

    pub(super) fn delayed_resistor(fixture: &str) -> Result<CircuitBuilder> {
        let mut builder = CircuitBuilder::new();
        unsafe { builder.load_osdi_library(mock_fixture::compile_mock(fixture))? };
        if fixture == "limiter" {
            // The mapped-tile tests need a mixed nonlinear circuit. A pure
            // limiter bank uses the direct caches even with bypass enabled.
            let p = builder.node("p");
            builder.diode(p, GROUND, 1e-14, 0.026);
        }
        Ok(builder)
    }

    #[test]
    fn osdi_bypass_pure_limiter_bank_keeps_direct_caches_zero_ulp() -> Result<()> {
        let run = |workers, bypass| -> Result<_> {
            let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
            b.set_osdi_bypass(bypass);
            let p = b.node("p");
            let clock = b.node("clock");
            b.voltage(clock, GROUND, Source::Dc(1.));
            for _ in 0..640 {
                b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
            }
            let c = b.build()?;
            c.set_osdi_workers(workers);
            let (x, _) = c.stage(1., &[0.; 3], 1., &[0.; 3], &Backend::Sparse)?;
            assert_eq!(x[clock.0], 1.);
            // The 1 V clock edge needs fresh Jacobians. A smaller step on
            // the bank also admits a residual-only chord probe.
            let mut history = [0.; 3];
            history[p.0] = 640. / 1024.;
            let (y, _) = c.stage(2., &x, 1., &history, &Backend::Sparse)?;
            assert_eq!(y[p.0], 1. / 1024.);
            let w = c.workspace.lock().unwrap();
            assert!(w.native.as_ref().unwrap().changed_columns().is_none());
            assert!(w.jacobian_cache.is_some());
            assert!(w.probe_cache.is_some());
            assert_eq!(w.chords.modifiable, 2);
            Ok(x.into_iter().chain(y).map(f64::to_bits).collect::<Vec<_>>())
        };
        let reference = run(1, false)?;
        for workers in [1, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn bypass_declines_refresh_rewound_limiters_and_bound_selective_retries() -> Result<()> {
        for model in ["quadratic", "limiter"] {
            let stateless = model == "quadratic";
            let mut b = CircuitBuilder::with_mock_model(model)?;
            b.set_osdi_bypass(true);
            let moving = b.node("moving");
            let fixed = b.node("fixed");
            for pin in [moving, fixed] {
                b.resistor(pin, GROUND, 1.);
                b.add_osdi_instance(model, &[], &[], &[], &[pin, GROUND], 27.)?;
            }
            let c = b.build()?;
            let mut w = c.workspace.lock().unwrap();
            let native = w.native.as_mut().unwrap();
            let pool = native.pool.clone();
            let mut arenas = pool.lock().unwrap();
            let mut x = c.initial();
            let newton = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            let gmin = c.core.gmin;
            native.eval_locked(0., &x, newton, gmin, true, &mut arenas)?;
            for _ in 0..2 {
                // A new stage at the same time gets its own first retry.
                arenas.iteration_history();
                for decline in 1..=2 {
                    x[moving.0] += 1e-6;
                    native.eval_locked(0., &x, newton, gmin, true, &mut arenas)?;
                    assert_eq!(native.bypass_hits(), 2);
                    native.eval_locked(0., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
                    assert_eq!(native.bypass_hits(), u64::from(stateless));
                    // Only a stateless fixed device can replay the sample
                    // and keep its tangent through the first retry.
                    native.eval_locked(0., &x, newton, gmin, true, &mut arenas)?;
                    assert_eq!(native.bypass_hits(), u64::from(stateless && decline == 1));
                }
            }
            // No displaced hit to wake at this bias. Even the first retry
            // must refresh all stamps.
            arenas.iteration_history();
            native.eval_locked(0., &x, newton, gmin, true, &mut arenas)?;
            native.eval_locked(0., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert_eq!(native.bypass_hits(), if stateless { 2 } else { 0 });
            native.eval_locked(0., &x, newton, gmin, true, &mut arenas)?;
            assert_eq!(native.bypass_hits(), 0);

            // Move only at SAMPLE, after an undisplaced Newton hit. Both
            // limiters ran at SAMPLE, so both must refresh on retry.
            arenas.iteration_history();
            native.eval_locked(0., &x, newton, gmin, true, &mut arenas)?;
            assert_eq!(native.bypass_hits(), 2);
            x[moving.0] += 1e-6;
            native.eval_locked(0., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert_eq!(native.bypass_hits(), u64::from(stateless));
            native.eval_locked(0., &x, newton, gmin, true, &mut arenas)?;
            assert_eq!(native.bypass_hits(), 0);
        }
        Ok(())
    }

    #[test]
    fn stateful_bypass_discards_tangent_after_distant_residual() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(true);
        let p = b.node("p");
        let n = b.node("n");
        b.add_osdi_instance("limiter", &[], &[], &[], &[p, n], 27.)?;
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        let native = w.native.as_mut().unwrap();
        let pool = native.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let mut x = c.initial();
        let newton = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let gmin = c.core.gmin;
        native.eval_locked(0., &x, newton, gmin, true, &mut arenas)?;
        // Move only the second terminal, then return just inside the
        // original radius. Newton must refresh the old limiter tangent.
        x[n.0] = 11e-6;
        native.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
        x[n.0] = 9e-6;
        native.eval_locked(2., &x, newton, gmin, true, &mut arenas)?;
        assert_eq!(native.bypass_hits(), 0);
        native.eval_locked(2., &x, newton, gmin, true, &mut arenas)?;
        assert_eq!(native.bypass_hits(), 1);
        Ok(())
    }

    #[test]
    fn osdi05_stride_376_mixed_rows_one_and_twenty_workers_zero_ulp() -> Result<()> {
        let mut builder = delayed_resistor("step376")?;
        let out = builder.node("out");
        // Equal conductances share a node. Only the second descriptor accumulates
        // accepted steps, so the voltage is half its private offset plus half dt.
        for _ in 0..257 {
            for model in ["resistor_2", "resistor"] {
                builder.add_osdi_instance(model, &[], &[], &[], &[out, GROUND], 27.)?;
            }
        }
        let circuit = builder.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: crate::Method::BackwardEuler,
                osdi_workers,
                adaptive: false,
                initial_step: 0.25,
                max_step: 0.25,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            for (end, expected) in [(0.125, 0.0625), (0.1875, 0.53125), (0.3125, 1.0625)] {
                let (step, _) = sim.step(end)?;
                assert_eq!(sim.time, end);
                assert!((sim.voltage(out) - expected).abs() < 1e-10);
                trace.extend(step.last.iter().map(|v| v.to_bits()));
                trace.push(sim.trajectory_hash);
            }
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn osdi05_accept_follows_transient_endpoints_and_snapshot_replay() -> Result<()> {
        for fixture in ["step376", "step400"] {
            let mut b = delayed_resistor(fixture)?;
            let out = b.node("out");
            b.add_osdi_instance("resistor_2", &[], &[], &[], &[out, GROUND], 27.)?;
            let c = b.build()?;
            // The callback updates only private bytes, with zero OSDI states.
            assert!(c.stateful());
            assert!(!c.periodic_memoryless());
            for method in [crate::Method::BackwardEuler, crate::Method::TrBdf2] {
                let config = Config {
                    method,
                    adaptive: false,
                    initial_step: 0.5,
                    max_step: 0.5,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
                assert_eq!(sim.voltage(out), 0.);
                // The DSO deliberately corrupts its trial bytes then fails
                // whenever dt exceeds 0.25. The retry must start clean.
                assert!(sim.step(0.5).is_err());
                assert_eq!(sim.time, 0.);
                sim.step(0.125)?;
                assert!((sim.voltage(out) - 0.125).abs() < 1e-10);
                let saved = sim.snapshot()?;
                let advance = |sim: &mut Simulator| -> Result<_> {
                    let mut bits = Vec::new();
                    for (end, expected) in [(0.1875, 1.0625), (0.3125, 2.125)] {
                        sim.step(end)?;
                        assert_eq!(sim.time, end);
                        let v = sim.voltage(out);
                        assert!((v - expected).abs() < 1e-10, "{fixture} {method:?}: {v}");
                        bits.push(v.to_bits());
                    }
                    Ok(bits)
                };
                let reference = advance(&mut sim)?;
                sim.restore(&saved)?;
                assert_eq!(advance(&mut sim)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn declined_and_rolled_back_chords_restore_negative_zero_limiter_state() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pin = b.node("out");
        for _ in 0..512 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let circuit = b.build()?;
        let h = 1. / 262144.;
        for sign in [-1., 1.] {
            for workers in [1, 20] {
                let c = circuit.worker_clone()?;
                c.set_osdi_workers(workers);
                let history = [512. * sign * 1024. * h];
                let (x, _) = c.stage(1., &[-0.], 1., &history, &Backend::Sparse)?;
                assert_eq!(x[0].to_bits(), (sign * 1023.5 * h).to_bits());
                let w = c.workspace.lock().unwrap();
                assert_eq!(w.chords.modifiable, 1);
                assert_eq!(w.chords.rollbacks, usize::from(sign > 0.));
                let saved = &w.native.as_ref().unwrap().chord_history;
                assert_eq!(saved.len(), 512);
            }
        }
        Ok(())
    }

    #[test]
    fn tral_rechecks_delayed_resistive_stamps_across_workers() -> Result<()> {
        let mut builder = delayed_resistor("time_resistor")?;
        let out = builder.node("out");
        let params = [("r".into(), 1024.)];
        for _ in 0..32 {
            builder.add_osdi_instance("resistor", &params, &[], &[], &[out, GROUND], 27.)?;
        }
        let circuit = builder.build()?;
        let run = |osdi_workers, tral| -> Result<_> {
            let cfg = Config {
                method: crate::Method::BackwardEuler,
                adaptive: false,
                initial_step: 0.125,
                max_step: 0.125,
                osdi_workers,
                tral,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
            let mut trace = Vec::new();
            while sim.time < 3. {
                let (step, _) = sim.step(3.)?;
                trace.extend(step.last.iter().map(|v| v.to_bits()));
                // The first change doubles G at zero bias. The second adds
                // current inside the voltage radius, before the final sync.
                let expected = if sim.time > 2. { -1. / 2048. } else { 0. };
                assert_eq!(sim.voltage(out), expected, "t={}", sim.time);
                if tral.is_some() && sim.time == 1.125 {
                    assert_eq!(sim.tral_stats().wake_events, 32);
                }
            }
            if tral.is_some() {
                assert!(sim.tral_stats().latent_hits > 0);
            }
            Ok(trace)
        };
        let reference = run(1, None)?;
        for workers in [1, 20] {
            assert_eq!(run(workers, Some(Default::default()))?, reference);
        }
        Ok(())
    }

    #[test]
    fn tral_keeps_delayed_time_only_charge_active() -> Result<()> {
        let mut builder = delayed_resistor("time_charge")?;
        let out = builder.node("out");
        builder.add_osdi_instance("resistor", &[], &[], &[], &[out, GROUND], 27.)?;
        let circuit = builder.build()?;
        let run = |workers, tral| -> Result<_> {
            let mut sim = Simulator::new(
                circuit.clone(),
                Config {
                    method: crate::Method::SpiceTrap,
                    initial_step: 0.01,
                    max_step: 0.01,
                    osdi_workers: workers,
                    tral,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            sim.advance(4.)?;
            // Q = 1e-6 (t - 2)^3 after onset, V = -R dQ/dt with R = 1 kOhm.
            assert!(
                (sim.voltage(out) + 0.012).abs() < 1e-6,
                "{}",
                sim.voltage(out)
            );
            Ok(sim.voltage(out).to_bits())
        };
        let reference = run(1, None)?;
        for workers in [1, 20] {
            assert_eq!(run(workers, Some(Default::default()))?, reference);
        }
        Ok(())
    }

    #[test]
    fn time_only_local_charges_control_lte_when_their_node_sum_is_zero() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        unsafe { builder.load_osdi_library(mock_fixture::compile_mock("time_charge"))? };
        let p = builder.node("p");
        for pins in [[p, GROUND], [GROUND, p]] {
            builder.add_osdi_instance("resistor", &[], &[], &[], &pins, 27.)?;
        }
        let c = builder.build()?;
        assert!(!c.differential(p.0));
        let initial = c.initial();
        assert_eq!(c.charges_at(3., &initial)?[p.0], 0.);
        let q = c.truncation_charges(3., &initial)?;
        assert_eq!(&q[initial.len()..], &[1e-6, -1e-6]);

        // Reach the onset with one or two old charge samples.
        for h in [2., 1.] {
            let mut sim = Simulator::new(
                c.clone(),
                Config {
                    method: crate::Method::SpiceTrap,
                    initial_step: h,
                    max_step: h,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            sim.advance(2.)?;
            assert_eq!(sim.stats.lte_rejected, 0);
            sim.step(3.)?;
            assert!(sim.stats.lte_rejected > 0 && sim.time < 3.);
        }
        Ok(())
    }

    #[test]
    fn canonical_instance_seed_is_stable_across_case_and_hierarchy() {
        assert_eq!(instance_seed("XTOP.N1"), 0x904b0929);
        assert_eq!(instance_seed("xtop.n1"), instance_seed("XTOP.N1"));
        assert_ne!(instance_seed("xa.n1"), instance_seed("xb.n1"));
    }

    #[test]
    fn thermal_energy_scales_with_heat_capacity_and_has_a_finite_floor() {
        let cth = 4.29e-13;
        assert_eq!(thermal_energy_tolerance(cth), cth * 1e-4);
        for value in [0., -1., f64::NAN, f64::INFINITY] {
            assert_eq!(thermal_energy_tolerance(value), THERMAL_Q_FLOOR);
        }
        assert!(thermal_energy_tolerance(0.) > 0.);
    }

    #[test]
    fn thermal_energy_uses_effective_reactive_capacity_at_initial_bias() -> Result<()> {
        // A zero diagonal falls back to CTH0. For a nonzero diagonal the
        // derivative at the specified bias takes precedence over the card.
        for (theta, capacity) in [(0., 1e-9), (2., 2e-9), (-1., 0.)] {
            let mut builder = CircuitBuilder::with_mock_model("domains")?;
            let pins = [builder.node("p"), GROUND, builder.node("theta")];
            builder.ic(pins[2], theta);
            builder.add_osdi_instance(
                "domains",
                &[("cth0".into(), 1e-9)],
                &[],
                &[("fault".into(), 8.)],
                &pins,
                27.,
            )?;
            let local = builder.arenas[0].scatter().node_mapping[2] as usize;
            let c = builder.build()?;
            for row in [pins[2].0, c.initial().len() + local] {
                assert_eq!(
                    c.thermal_charge_atol(row),
                    thermal_energy_tolerance(capacity)
                );
            }
        }
        Ok(())
    }

    #[test]
    fn recipe_override_recomputes_local_and_assembled_heat_capacity() -> Result<()> {
        let build = |fault| -> Result<_> {
            let mut builder = CircuitBuilder::with_mock_model("domains")?;
            let pins = [builder.node("p"), GROUND, builder.node("theta")];
            builder.ic(pins[2], 2.);
            builder.add_osdi_instance(
                "domains",
                &[("cth0".into(), 1e-9)],
                &[],
                &[("fault".into(), fault)],
                &pins,
                27.,
            )?;
            builder.build()
        };
        let original = build(8.)?;
        let edited = original.worker_clone_with_recipe(&[(0, "fault", 0.)])?;
        let fresh = build(0.)?;
        assert_ne!(original.core.heat_capacity, fresh.core.heat_capacity);
        assert_eq!(edited.core.heat_capacity, fresh.core.heat_capacity);
        Ok(())
    }

    #[test]
    fn thermal_rows_use_energy_tolerances_and_skip_electrical_gmin() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        unsafe { builder.load_osdi_library(mock_fixture::compile_mock("domains"))? };
        let pins = [builder.node("p"), GROUND, builder.node("theta")];
        builder.add_osdi_instance("domains", &[], &[], &[], &pins, 27.)?;
        let map = builder.arenas[0].scatter();
        let local = map.node_mapping[2] as usize;
        let flow = map.external_node(4).unwrap() as usize;
        let c = builder.build()?;
        // The flow row in this descriptor has a current residual.
        assert_eq!(
            c.passive_linear_decomposition().active.controlled_sources,
            0
        );
        let theta = pins[2].0;
        let p = pins[0].0;
        let dim = c.initial().len();
        for row in [theta, dim + local] {
            assert!(c.has_charge_storage(row));
            assert_eq!(c.flow_atol(row), 1e-9);
            assert_eq!(c.thermal_charge_atol(row), 1e-13 * THERMAL_X_ATOL);
            assert_eq!(c.relative_storage_tolerance(row, 0., 1e-4), 0.);
        }
        assert_eq!(c.state_atol(theta, 1e-6), 1e-4);
        assert_eq!(c.relative_storage_tolerance(p, 0., 1.), 1e-14);
        let mut x = vec![0.; dim];
        x[theta] = 10.;
        x[p] = -0.5;
        assert_eq!(c.excursion(&x), 1.);
        let zero = vec![0.; dim];
        let mut prior = zero.clone();
        prior[flow] = 100.; // branch current alone must not limit the predictor
        assert_eq!(c.extrapolate(&zero, &prior, 2.)[flow], -200.);
        prior[theta] = 20.;
        assert_eq!(c.extrapolate(&zero, &prior, 2.)[theta], -10.);
        prior[p] = -1.;
        let predicted = c.extrapolate(&zero, &prior, 2.);
        assert_eq!(predicted[p], 0.2);
        assert_eq!(predicted[theta], -4.);
        assert_eq!(c.extrapolate(&zero, &prior, 0.01)[p], 0.01);
        let shunt = DcTerms {
            g: 1e-3,
            ..DcTerms::CLEAN
        };
        let clean = c.dc_residual(0., &x)?;
        let perturbed = c.terminal_balance(0., &x, shunt, false)?.0;
        assert_eq!(clean[theta], perturbed[theta]);
        assert!((perturbed[p] - clean[p] - shunt.g * x[p]).abs() < 1e-15);
        let mut w = c.workspace.lock().unwrap();
        w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
        let clean = w.matrix.clone();
        w.stamp(&c, 0., &x, Equation::Dc(shunt));
        assert_eq!(clean.get(theta, theta), w.matrix.get(theta, theta));
        assert!((w.matrix.get(p, p) - clean.get(p, p) - shunt.g).abs() < 1e-15);

        // Check the unlimited jump residual at zero bias against distinct
        // electrical charge and thermal energy conservation floors.
        for (row, mismatch, balanced) in [
            (theta, 0.5e-17, true),
            (theta, 2e-17, false),
            (p, 0.5e-12, false),
        ] {
            let mut target = zero.clone();
            target[row] = mismatch;
            let eq = Equation::Jump(JumpCharge::fixed(&target), &[]);
            w.stamp(&c, 0., &zero, eq);
            assert!(w.projection.differential.contains(&row));
            assert_eq!(
                c.native_balanced(
                    0.,
                    &zero,
                    eq,
                    &mut w,
                    &mut None,
                    crate::linear::JumpSolve::Strict
                )?,
                balanced
            );
        }
        Ok(())
    }

    #[test]
    fn singular_jump_rechecks_thermal_energy_in_joules() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("domains"))? };
        let p = b.node("p");
        let theta = b.node("theta");
        b.add_osdi_instance("domains", &[], &[], &[], &[p, GROUND, theta], 27.)?;
        // The ideal temperature clamp makes its stored energy redundant.
        b.voltage(theta, GROUND, crate::Source::Dc(0.));
        for local in [3, 4] {
            let node = Node(b.arenas[0].scatter().external_node(local).unwrap() as usize);
            b.resistor(node, GROUND, 1.);
        }
        let c = b.build()?;
        let zero = c.initial().to_vec();
        for (row, mismatch, accepted) in [
            (theta, 0.5e-17, true),
            (theta, 2e-17, false),
            (p, 0.5e-12, false),
        ] {
            let mut target = zero.clone();
            target[row.0] = mismatch;
            let jump = c.jump_with_charge(0., &zero, &target, &Backend::Auto);
            assert_eq!(jump.is_ok(), accepted, "{jump:?}");
        }
        Ok(())
    }

    #[test]
    fn delta_system_sparse_chunks_preserve_rhs_and_csc_bits() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("time_charge")?;
        let p = b.private_node();
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
        // Diagonal gmin slots leave a whole CSC chunk with no linear work.
        for _ in 0..2 * CHUNK_CSC {
            b.private_node();
        }
        let tail = b.private_node();
        b.resistor(p, tail, 7.);
        b.capacitor(p, tail, 0.1);
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        let Workspace {
            native,
            linear_terms,
            rc,
            ..
        } = &mut *w;
        let n = native.as_mut().unwrap();
        let plan = LinearDeltaPlan::new(n, linear_terms, rc)?;
        assert_eq!(plan.jac.linear_chunks, [0, 2]);
        let base: Vec<_> = rc.base.iter().map(|&g| (0, g)).collect();
        let mut x = vec![0.; n.f.len()];
        x[p.0] = 1.1;
        x[tail.0] = 0.3;
        n.lr.fill(-0.);
        n.lq.fill(-0.);
        n.f[p.0] = 1e-15;
        n.q[tail.0] = -0.4;
        n.jq_csc[0] = 0.75;
        let initial = vec![-0.; n.jr.len()];
        for (k, len, combined) in [
            (0.3, CHUNK_ROWS + 1, true),
            (2., x.len(), false),
            (-0., 0, false),
        ] {
            let history = &x[..len];
            n.combined_jacobian = combined;
            let mut expected = vec![-0.; x.len()];
            let mut jac = initial.clone();
            for &(i, j, slot) in &*linear_terms {
                expected[i] -= base[slot].1 * x[j];
                jac[n.resist_csc[slot]] += base[slot].1;
            }
            for (i, v) in expected.iter_mut().enumerate() {
                *v += n.lr[i] - n.f[i];
                c.core.q.subtract_linear(i, &x, k, v);
                *v += k * (n.lq[i] - n.q[i]);
                if let Some(h) = history.get(i) {
                    *v += h;
                }
            }
            for (slot, cap) in rc.capacitance() {
                jac[n.resist_csc[slot]] += k * cap;
            }
            if k != 0. && !combined {
                for (v, &slot) in jac.iter_mut().zip(&n.charge_at_resist) {
                    *v += k * n.jq_csc[slot];
                }
            }
            for workers in [1, 20] {
                n.set_workers(workers);
                n.jr.copy_from_slice(&initial);
                let mut rhs = vec![-0.; x.len()];
                n.delta_system::<true>(&mut rhs, &plan, &base, &c.core.q, &x, (k, history))?;
                assert!(same_state(&rhs, &expected));
                assert!(same_state(&n.jr, &jac));
                rhs.fill(-0.);
                n.delta_system::<false>(&mut rhs, &plan, &base, &c.core.q, &x, (k, history))?;
                assert!(same_state(&rhs, &expected));
                assert!(same_state(&n.jr, &jac));
            }
        }
        Ok(())
    }

    #[test]
    fn direct_delta_chunks_follow_replaced_norton_stamps() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("time_charge"))? };
        let rail = b.node("rail");
        b.add_osdi_instance("resistor", &[], &[], &[], &[rail, GROUND], 27.)?;
        b.norton_port(rail, None, 0.1, 0.)?;
        // Neither floating terminal has another stamp. All four slots must
        // come from the port itself, even at released DC.
        let pad = b.node("pad");
        let ret = b.node("return");
        b.norton_port_between(pad, ret, None, 0.1, 0.)?;
        for i in 0..CHUNK_ROWS + 1 {
            let p = b.node(&format!("p{i}"));
            b.resistor(p, rail, 3.);
            b.capacitor(p, rail, 0.125);
        }
        let mut c = b.build()?;
        c.set_osdi_workers(7);
        let x: Vec<_> = (0..c.initial().len())
            .map(|i| (1 + i % 9) as f64 / 7.)
            .collect();
        let mut reference = c.worker_clone()?;
        reference.set_osdi_workers(7);
        let mut reference_w = reference.workspace.lock().unwrap();
        let reference_pool = reference_w.native.as_ref().unwrap().pool.clone();
        let mut reference_arenas = reference_pool.lock().unwrap();
        let mut w = c.workspace.lock().unwrap();
        let pool = w.native.as_ref().unwrap().pool.clone();
        let mut arenas = pool.lock().unwrap();
        for row in [pad, ret] {
            for col in [pad, ret] {
                let slot = w.matrix.slot(row.0, col.0);
                assert!(w.linear_terms.contains(&(row.0, col.0, slot)));
            }
        }
        w.mode.limit = true;
        for (g, k, h) in [(0.125, 3., x.len()), (1.5, 0., 0), (2.25, 0.1, CHUNK_ROWS)] {
            c.norton_drives = vec![NortonRamp::constant((g, 0.25)); 2].into();
            let eq = Equation::Transient(k, &x[..h]);
            // Change the fixed devices, stamp the ordinary CSR reference, then
            // revisit this exact iterate through the reusable CSC path.
            w.direct_csc = false;
            w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
            for (row, sign) in [(pad, 1.), (ret, -1.)] {
                assert_eq!(w.matrix.get(row.0, pad.0), sign * g);
                assert_eq!(w.matrix.get(row.0, ret.0), -sign * g);
                let history = x[..h].get(row.0).copied().unwrap_or(0.);
                assert_eq!(
                    w.rhs[row.0],
                    sign * (0.25 - g * x[pad.0] + g * x[ret.0]) + history
                );
            }
            let rhs = w.rhs.clone();
            let values = crate::linear::Csc::from(&w.matrix).values;
            w.direct_csc = true;
            w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
            assert!(w.native_error.is_none() && w.direct_csc);
            let bits = |v: &f64| v.to_bits();
            assert!(rhs.iter().map(bits).eq(w.rhs.iter().map(bits)));
            assert!(values
                .iter()
                .map(bits)
                .eq(w.native.as_ref().unwrap().jr.iter().map(bits)));
        }
        // Compare the proposed CSC fast path at non-monotone stage times to a
        // fresh constant CSR stamp. A current-only ramp may reuse frozen G.
        for from in [(0.125, -2.), (2.25, -2.)] {
            let ramp = NortonRamp::new(0., 8., from, (2.25, 2.))?;
            c.norton_drives = vec![ramp; 2].into();
            let eq = Equation::Transient(0.25, &x);
            for t in [2., 8., 9., 3., 5.] {
                reference.norton_drives = vec![NortonRamp::constant(ramp.at(t)); 2].into();
                reference_w.mode = w.mode;
                reference_w.stamp_newton(&reference, t, &x, eq, Some(&mut reference_arenas), true);
                let values = crate::linear::Csc::from(&reference_w.matrix).values;
                w.direct_csc = true;
                w.stamp_newton(&c, t, &x, eq, Some(&mut arenas), true);
                assert!(w.native_error.is_none());
                assert_eq!(reference_w.rhs, w.rhs);
                if w.direct_csc {
                    assert_eq!(values, w.native.as_ref().unwrap().jr);
                } else {
                    assert_eq!(values, crate::linear::Csc::from(&w.matrix).values);
                }
                let fixed = from.0 == ramp.target.0 || t >= ramp.end;
                assert_eq!(w.constant_devices.is_some(), fixed);
                if t == 9. || (from.0 == ramp.target.0 && t == 5.) {
                    assert!(w.direct_csc);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn colored_transient_hashes_match_at_batch_boundaries() -> Result<()> {
        let lib = mock_fixture::compile_mock("tnom");
        for (count, batch_size) in [
            (31, 16),
            (32, 16),
            (39, 16),
            (40, 16),
            (127, 16),
            (128, 32),
            (255, 32),
            (511, 32),
            (512, 64),
            (513, 64),
            (1415, 64),
        ] {
            assert_eq!(scatter::batch_size_for_devices(count), batch_size);
            let mut b = CircuitBuilder::new();
            unsafe { b.load_osdi_library(&lib)? };
            let a = b.node("a");
            let z = b.node("z");
            for node in [a, z] {
                b.current(GROUND, node, Source::Pwl(vec![(0., 1e-3), (2e-9, 2e-3)]));
                b.capacitor(node, GROUND, 1e-11);
            }
            // At 32 the two batches are independent. At 39/40 the first
            // color has 16 + 7/8 devices. Larger decks share a private rail.
            let split = if count <= 32 { 16 } else { 32 };
            for i in 0..count {
                let node = if i < split { a } else { z };
                let temp = 25. + (i % 13) as f64;
                b.add_osdi_instance("resistor", &[], &[], &[], &[node, GROUND], temp)?;
            }
            let c = b.build()?;
            let run = |osdi_workers| -> Result<_> {
                let mut sim = Simulator::new(
                    c.worker_clone()?,
                    Config {
                        osdi_workers,
                        initial_step: 1e-9,
                        max_step: 1e-9,
                        adaptive: false,
                        ..Default::default()
                    },
                    vec![],
                    true,
                )?;
                {
                    let w = sim.circuit.workspace.lock().unwrap();
                    let native = w.native.as_ref().unwrap();
                    assert_eq!(native.workers, osdi_workers);
                    assert_eq!(native.colors.is_some(), count >= 32);
                }
                let mut trace = Vec::new();
                while sim.time < 2e-9 {
                    let (step, _) = sim.step(2e-9)?;
                    trace.extend(
                        step.first
                            .iter()
                            .chain(&step.stage)
                            .chain(step.last.iter())
                            .map(|v| v.to_bits()),
                    );
                    trace.push(sim.trajectory_hash);
                }
                Ok(trace)
            };
            let serial = run(1)?;
            assert_eq!(serial, run(12)?, "{count} devices");
            assert_eq!(serial, run(20)?, "{count} devices");
        }
        Ok(())
    }

    #[test]
    fn limited_nr_correction_matches_buffers_through_cancel_error_and_restore() -> Result<()> {
        fn check(n: &Native) -> bool {
            let nonzero = n.lr.iter().chain(&n.lq).any(|&v| v != 0.);
            assert_eq!(n.has_limit_correction(), n.limiter_dirty && nonzero);
            assert_eq!(n.has_limit_correction(), nonzero);
            if let Some(colors) = &n.colors {
                assert!(colors.is_idle());
            }
            nonzero
        }

        let mut b = delayed_resistor("diode")?;
        let rail = b.node("rail");
        // Opposite batches cancel on the shared rail. Each batch also
        // owns a public row with pairs of opposing junctions.
        let width = scatter::batch_size_for_devices(256);
        for batch in 0..256 / width {
            let pin = b.node(&format!("p{batch}"));
            for i in 0..width {
                let (node, reverse) = if i < 2 {
                    (rail, batch % 2)
                } else {
                    (pin, i % 2)
                };
                let pins = if reverse == 0 {
                    [node, GROUND]
                } else {
                    [GROUND, node]
                };
                b.add_osdi_instance("diode", &[], &[], &[], &pins, 27.)?;
            }
        }
        let circuit = b.build()?;
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        for colored in [true, false] {
            let c = circuit.worker_clone()?;
            let mut x = c.initial();
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            assert!(n.colors.is_some());
            if !colored {
                n.colors = None;
            }
            n.set_workers(4);
            let saved = n.snapshots();
            assert!(!check(n));
            x.fill(0.96);
            n.eval(0., &x, mode, 0., true)?;
            assert!(check(n) && n.lr[rail.0] != 0. && n.lq[rail.0] != 0.);
            // Negative time makes the mock fail before the colored merge.
            assert!(n.eval(-1., &x, mode, 0., true).is_err());
            check(n);
            n.restore(&saved)?;
            check(n);

            // INIT_LIM forces every junction to the same critical voltage.
            x.fill(0.);
            n.eval(1., &x, EvalMode { init: true, ..mode }, 0., true)?;
            assert!(n.limited && !check(n));
            // Only scalar callbacks publish the rail before the missing
            // pin fails. Colored batches keep it private until the merge.
            assert!(n.eval(2., &[0.96], mode, 0., true).is_err());
            assert_eq!(check(n), !colored);
            n.restore(&saved)?;
            check(n);
            // Let the first batch write a public row before the next fails.
            // A fused pass must release its correction counts on error too.
            assert!(n.eval(2., &[0.96, 0.96], mode, 0., true).is_err());
            check(n);
            n.restore(&saved)?;
            n.eval(3., &x, mode, 0., true)?;
            assert!(!check(n));
            x.fill(0.96);
            n.eval(4., &x, mode, 0., true)?;
            assert!(check(n));
            n.eval(5., &x, EvalMode::SAMPLE, 0., false)?;
            assert!(!check(n));
        }
        Ok(())
    }

    #[test]
    fn colored_diode_currents_and_limiter_rhs_match_batch_order_bitwise() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("diode"))? };
        let rail = b.node("rail");
        // Vary the compact row count within each batch and leave a partial tail.
        let mut pins = Vec::new();
        for i in 0..20 * 64 + 3 {
            let pin = b.node(&format!("p{i}"));
            let other = if i % 5 == 0 { GROUND } else { rail };
            b.add_osdi_instance("diode", &[], &[], &[], &[pin, other], 27.)?;
            pins.push((pin, other));
        }
        let circuit = b.build()?;
        let run = |workers| -> Result<Vec<u64>> {
            // Start each worker count with the same diode limiter history.
            let c = circuit.worker_clone()?;
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            assert!(n.colors.is_some());
            n.set_workers(workers);
            let mut x = vec![0.; n.x.len()];
            x[rail.0] = 0.125;
            for (i, &(p, _)) in pins.iter().enumerate() {
                x[p.0] = [0.96, 0.61, -0.25, 0.33][i % 4];
            }
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            let mut bits = Vec::new();
            for (limit, form) in [
                (true, StampForm::TransientDelta(1e9)),
                (false, StampForm::Absolute),
            ] {
                let mode = EvalMode {
                    limit,
                    ..EvalMode::SAMPLE
                };
                n.eval_stamp(1e-9, &x, mode, 1e-12, limit, &mut arenas, form)?;
                assert_eq!(n.has_limit_correction(), limit);
                if limit {
                    assert!(n.limited && n.lr.iter().any(|&v| v != 0.));
                }
                // Each unshared anode records the opposite of its rail contribution.
                // Reconstruct the original two-level sum from those independent rows.
                for field in [&n.f, &n.q, &n.lr, &n.lq] {
                    let size = scatter::batch_size_for_devices(pins.len());
                    let expected = pins.chunks(size).fold(0_f64, |total, batch| {
                        total
                            + batch
                                .iter()
                                .filter(|(_, other)| *other == rail)
                                .fold(0., |sum, (p, _)| sum - field[p.0])
                    });
                    assert_eq!(field[rail.0].to_bits(), expected.to_bits());
                    bits.extend(field.iter().map(|v| v.to_bits()));
                }
                for field in [&n.jr, &n.local_charge, &n.current_scale] {
                    bits.extend(field.iter().map(|v| v.to_bits()));
                }
                bits.push(n.bound_step.to_bits());
            }
            Ok(bits)
        };
        let serial = run(1)?;
        for workers in [2, 4, 8, 12, 16, 20, 32] {
            assert_eq!(serial, run(workers)?, "{workers}T");
        }
        // The scalar path clears the prior corrections even when the
        // next stamp also enables limiting.
        let mut w = circuit.workspace.lock().unwrap();
        let native = w.native.as_mut().unwrap();
        native.colors = None;
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let mut x = circuit.initial();
        let (anode, _) = pins[0];
        x[anode.0] = 0.96;
        native.eval(0., &x, mode, 1e-12, true)?;
        assert!(native.has_limit_correction());
        x.fill(0.);
        native.eval(1e-9, &x, mode, 1e-12, true)?;
        assert!(!native.has_limit_correction());
        Ok(())
    }

    fn mock_mos_builder() -> Result<CircuitBuilder> {
        let mut b = CircuitBuilder::new();
        unsafe {
            b.load_osdi_library(mock_mos())?;
        }
        Ok(b)
    }

    #[test]
    fn instance_recipe_preserves_duplicates_through_stencils_and_forks() -> Result<()> {
        let mut b = mock_mos_builder()?;
        let pins = [b.node("d"), b.node("g"), GROUND, GROUND];
        let params = [("w".into(), 1e-6), ("l".into(), 2e-6), ("w".into(), 3e-6)];
        for _ in 0..2 {
            b.add_osdi_instance("mos4", &[], &[], &params, &pins, 27.)?;
        }
        let original = b.build()?;
        let mut stencils = original.geometry_stencils(0, "m1")?;
        let width = &mut stencils[0];
        assert_eq!(width.value, 3e-6);
        let read = |a: &mut OsdiArena| a.get_real_param(ParamScope::Instance, "w").unwrap();
        assert!(read(&mut width.fine.plus) > width.value);
        assert!(read(&mut width.fine.minus) < width.value);

        let edited = original.worker_clone_with_recipe(&[(0, "W", 4e-6)])?;
        assert_eq!(read(&mut edited.core.recipes[0].0.build()?), 4e-6);
        for recipe in [
            &original.core.recipes[0].0,
            &original.core.recipes[1].0,
            &edited.core.recipes[1].0,
        ] {
            assert!(recipe.instance.iter().map(|(k, v)| (&**k, *v)).eq([
                ("w", 1e-6),
                ("l", 2e-6),
                ("w", 3e-6)
            ]));
            assert_eq!(read(&mut recipe.build()?), 3e-6);
        }
        Ok(())
    }

    #[test]
    fn instance_recipe_preserves_signed_zero_and_omission() -> Result<()> {
        let mut b = mock_mos_builder()?;
        let pins = [b.node("d"), b.node("g"), GROUND, GROUND];
        for v in [0., -0., 0.] {
            b.add_osdi_instance("mos4", &[], &[], &[("delvto".into(), v)], &pins, 27.)?;
        }
        b.add_osdi_instance("mos4", &[], &[], &[], &pins, 27.)?;
        let c = b.build()?;
        for ((recipe, _), v) in c.core.recipes.iter().zip([0_f64, -0., 0.]) {
            assert_eq!(recipe.instance[0].1.to_bits(), v.to_bits());
            let mut arena = recipe.build()?;
            let actual = arena
                .get_real_param(ParamScope::Instance, "delvto")
                .unwrap();
            assert_eq!(actual.to_bits(), v.to_bits());
        }
        assert!(c.core.recipes[3].0.instance.is_empty());
        Ok(())
    }

    #[test]
    fn instance_recipe_replay_keeps_native_strings_alive_after_drop() -> Result<()> {
        let mut b = delayed_resistor("resistor")?;
        let pins = [b.node("p"), GROUND];
        let mut card = b.prepare_osdi_model("resistor", &[], &[], None, &pins)?;
        let labels = [("first", "Ω"), ("first", "Ω"), ("Ω", "first")];
        card.reserve_instances(labels.len())?;
        for (a, z) in labels {
            let strings = vec![("label".into(), a.into()), ("label".into(), z.into())];
            b.add_osdi_instance_at(&mut card, vec![], strings, &pins, 27., None)?;
        }
        let mut arenas = Vec::new();
        for ((recipe, _), (a, z)) in b.libraries.recipes.iter().zip(labels) {
            assert!(recipe.instance_strings.iter().map(|(_, v)| &**v).eq([a, z]));
            arenas.push(recipe.clone().build()?);
        }
        drop(b);
        drop(card);
        for (_, expected) in labels.into_iter().rev() {
            let mut arena = arenas.pop().unwrap();
            let image = arena.snapshot();
            arena.restore(&image).map_err(native_error)?;
            let label = arena
                .get_string_param(ParamScope::Instance, "label")
                .unwrap();
            assert_eq!(label, expected);
        }
        Ok(())
    }

    #[test]
    fn native_bsim4_does_not_alias_osdi_sensitivity_targets() -> Result<()> {
        let mut b = mock_mos_builder()?;
        let pins = [b.node("d"), b.node("g"), GROUND, GROUND];
        for (name, model) in [
            ("m1", "bsim4_ecl"),
            ("n2", "mos4"),
            ("n3", "bsim4_ecl"),
            ("m4", "mos4"),
        ] {
            let mut card = b.prepare_osdi_model(model, &[], &[], None, &pins)?;
            b.add_osdi_instance_at(&mut card, vec![], vec![], &pins, 27., Some(name))?;
            b.record_sens_primitive(name, char::from(name.as_bytes()[0]), None);
        }
        assert!(matches!(
            b.sens_devices.ordinary(),
            [(first, sens::Device::Osdi(0)), (second, sens::Device::Osdi(1))]
                if first == "n2" && second == "m4"
        ));
        Ok(())
    }

    #[test]
    fn steady_state_scatter_reuses_storage_on_every_worker() -> Result<()> {
        check_scatter_allocations(false)
    }

    #[test]
    fn osdi_bypass_reuses_storage_on_every_worker() -> Result<()> {
        check_scatter_allocations(true)
    }

    fn check_scatter_allocations(bypass: bool) -> Result<()> {
        use crate::circuit::workspace_tests::ALLOCATIONS;

        let mut b = mock_mos_builder()?;
        b.set_osdi_bypass(bypass);
        let rail = b.node("rail");
        // Shared rail, repeated coordinates, conflicting adjacent batches
        // and a final partial evaluation job.
        // Also exceed the inline job limit to catch dispatch allocations.
        let count = if bypass { 1415 } else { 2048 + 3 };
        let nodes: Vec<_> = (0..=count).map(|i| b.node(&format!("g{i}"))).collect();
        for pins in nodes.windows(2) {
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[("rd".into(), 0.)],
                &[pins[0], pins[1], rail, rail],
                27.,
            )?;
        }
        let c = b.build()?;
        let mut x = c.initial();
        x[rail.0] = -0.;
        for (i, n) in nodes.iter().enumerate() {
            x[n.0] = (i % 17) as f64 / 16.;
        }
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let pool = n.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let cycle = |n: &mut Native, arenas: &mut Arenas, t| -> Result<()> {
            let mode = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            for (mode, jac, form) in [
                (mode, true, StampForm::TransientDelta(5e10)),
                (mode, false, StampForm::TransientDelta(5e10)),
                (mode, true, StampForm::Absolute),
                (EvalMode::SAMPLE, false, StampForm::Absolute),
            ] {
                n.eval_stamp(t, &x, mode, c.core.gmin, jac, arenas, form)?;
            }
            Ok(())
        };
        let storage = n.colors.as_ref().unwrap().storage();
        for workers in [1, 12, 20] {
            n.set_workers(workers);
            cycle(n, &mut arenas, 0.)?;
            let mut counts = [0; 20];
            let counts = &mut counts[..workers];
            crate::linear::parallel(counts, workers, 1, |_, _| {
                ALLOCATIONS.set(Some(0));
                Ok(())
            })?;
            for step in 1..=5 {
                cycle(n, &mut arenas, step as f64 * 1e-9)?;
            }
            crate::linear::parallel(counts, workers, 1, |_, count| {
                *count = ALLOCATIONS.take().unwrap();
                Ok(())
            })?;
            assert!(counts.iter().all(|&v| v == 0), "{workers}T {counts:?}");
            let workspace = n.colors.as_ref().unwrap();
            assert!(workspace.is_idle());
            assert_eq!(workspace.storage(), storage);
            assert!(n.lr.iter().chain(&n.lq).all(|v| v.to_bits() == 0));
        }
        Ok(())
    }

    fn mos_transient_circuit(mut b: CircuitBuilder) -> Result<Circuit> {
        let gate = b.node("gate");
        let supply = b.node("supply");
        b.voltage(
            gate,
            GROUND,
            Source::Pwl(vec![(0., 0.55), (2e-9, 0.95), (4e-9, 0.6)]),
        );
        b.voltage(supply, GROUND, Source::Dc(1.));
        // 30 complete reduction batches and a 30-device tail. Tied pins
        // exercise repeated derivatives, including on the common source.
        let source = b.node("source");
        b.resistor(source, GROUND, 0.01);
        for group in 0..30 {
            let drain = b.node(&format!("d{group}"));
            b.resistor(supply, drain, 8.);
            b.capacitor(drain, GROUND, 1e-12);
            for i in 0..65 {
                b.add_osdi_instance(
                    "mos4",
                    &[],
                    &[],
                    &[("rd".into(), 0.), ("w".into(), (1 + i % 7) as f64 * 1e-6)],
                    &[drain, gate, source, source],
                    27.,
                )?;
            }
        }
        b.build()
    }

    fn mos_transient_bits(c: Circuit, osdi_workers: usize) -> Result<Vec<u64>> {
        let mut sim = Simulator::new(
            c,
            Config {
                method: crate::Method::SpiceTrap,
                osdi_workers,
                initial_step: 5e-10,
                max_step: 5e-10,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut bits = Vec::new();
        while sim.time < 4e-9 {
            let (step, _) = sim.step(4e-9)?;
            bits.extend([step.start, step.middle, step.end].map(f64::to_bits));
            bits.extend(
                step.first
                    .iter()
                    .chain(&step.stage)
                    .chain(step.last.iter())
                    .chain(sim.accepted_charge())
                    .chain(sim.accepted_qdot())
                    .map(|v| v.to_bits()),
            );
            bits.push(sim.trajectory_hash);
        }
        Ok(bits)
    }

    #[test]
    fn mos_transient_waveform_and_charge_bits_match_at_one_and_twenty_threads() -> Result<()> {
        let c = mos_transient_circuit(mock_mos_builder()?)?;
        let serial = mos_transient_bits(c.worker_clone()?, 1)?;
        for workers in [12, 20] {
            assert_eq!(serial, mos_transient_bits(c.worker_clone()?, workers)?);
        }
        Ok(())
    }

    #[test]
    fn disk_qualification_cold_and_warm_transients_match_at_one_and_twenty_threads() -> Result<()> {
        let mut reference = None;
        for workers in [1, 20] {
            let dir = mock_mos().with_extension(format!("{workers}.qualifications"));
            std::fs::create_dir(&dir).unwrap();
            for warm in [false, true] {
                let mut builder = mock_mos_builder()?;
                builder.libraries.certificates =
                    Arc::new(QualificationCache::with_disk_cache(&dir));
                let circuit = mos_transient_circuit(builder)?;
                // Seven distinct widths. Each new circuit has a fresh memory cache.
                assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 7);
                let bits = mos_transient_bits(circuit, workers)?;
                if let Some(expected) = &reference {
                    assert_eq!(&bits, expected, "workers={workers}, warm={warm}");
                } else {
                    reference = Some(bits);
                }
            }
            std::fs::remove_dir_all(dir).unwrap();
        }
        Ok(())
    }

    fn check_profiled_osdi_bits(run: impl Fn(Circuit, usize) -> Result<Vec<u64>>) -> Result<()> {
        use crate::profiling::{Stage, StageTimings};

        let mut b = mock_mos_builder()?;
        let gate = b.node("gate");
        let supply = b.node("supply");
        b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.65), (1., 0.85)]));
        b.voltage(supply, GROUND, Source::Dc(1.));
        // Each drain spans two conflicting batches. The common gate uses
        // private sums, and the final batch has only three instances.
        for group in 0..11 {
            let drain = b.node(&format!("d{group}"));
            b.resistor(supply, drain, 4.);
            let count = if group == 10 { 3 } else { 128 };
            for i in 0..count {
                b.add_osdi_instance(
                    "mos4",
                    &[],
                    &[],
                    &[("rd".into(), 0.), ("w".into(), (1 + i % 5) as f64 * 1e-6)],
                    &[drain, gate, GROUND, GROUND],
                    27.,
                )?;
            }
        }
        let circuit = b.build()?;
        let mut reference = None;
        for workers in [1, 20] {
            for profile in [false, true] {
                let c = circuit.worker_clone()?;
                let mut timings = StageTimings::default();
                let solve = || run(c, workers);
                let bits = if profile {
                    timings.measure(solve)
                } else {
                    solve()
                }?;
                assert!(!bits.is_empty());
                for stage in [Stage::Eval, Stage::Scatter] {
                    assert_eq!(!timings.elapsed(stage).is_zero(), profile, "{stage:?}");
                }
                if let Some(expected) = &reference {
                    assert_eq!(&bits, expected, "workers={workers}, profile={profile}");
                } else {
                    reference = Some(bits);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn colored_dc_bits_with_and_without_profiling() -> Result<()> {
        check_profiled_osdi_bits(|c, workers| {
            c.set_osdi_workers(workers);
            let dc = c.dc(0., &Backend::Auto)?;
            assert!(!c.newton_timing().osdi_eval_time.is_zero());
            Ok(dc.into_iter().map(f64::to_bits).collect())
        })
    }

    #[test]
    fn colored_transient_bits_with_and_without_profiling() -> Result<()> {
        check_profiled_osdi_bits(|c, osdi_workers| {
            let config = Config {
                osdi_workers,
                initial_step: 0.25,
                max_step: 0.25,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            let mut trace = Vec::new();
            while sim.time < 1. {
                let (step, _) = sim.step(1.)?;
                trace.extend([step.start, step.middle, step.end].map(f64::to_bits));
                trace.extend(
                    step.first
                        .iter()
                        .chain(&step.stage)
                        .chain(step.last.iter())
                        .map(|v| v.to_bits()),
                );
                trace.push(sim.trajectory_hash);
            }
            assert!(!sim.circuit.newton_timing().osdi_eval_time.is_zero());
            Ok(trace)
        })
    }

    #[test]
    fn unowned_jr_matches_unconditional_clear_across_analysis_changes() -> Result<()> {
        let mut b = mock_mos_builder()?;
        let (d, g, p) = (b.node("d"), b.node("g"), b.node("p"));
        b.spice_ic(g, 0.75);
        b.spice_ic(d, 0.25);
        b.resistor(d, p, 7.);
        b.capacitor(p, g, 0.125);
        for _ in 0..96 {
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[("rd".into(), 0.)],
                &[d, g, GROUND, GROUND],
                27.,
            )?;
        }
        let bank = b.build()?;
        let run = |always_clear: bool, workers| -> Result<_> {
            let c = bank.worker_clone()?.start_transient(true)?;
            let (x, _) = c.uic_state(&mut Vec::new())?;
            assert_eq!(x[g.0], 0.75);
            let mut w = c.workspace.lock().unwrap();
            let slot = w.matrix.slot(p.0, g.0);
            let n = w.native.as_mut().unwrap();
            n.set_workers(workers);
            let passive = n.resist_csc[slot];
            assert!(n.colors.is_some() && n.jr_unowned_dirty);
            assert!(!n.plan.touched.contains(&passive));
            n.jr[passive] = -0.;
            let saved = n.snapshots();
            let pool = n.pool.clone();
            let dc = EvalMode {
                analysis: Analysis::Dc,
                limit: true,
                ..EvalMode::SAMPLE
            };
            let tran = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            let ac = EvalMode {
                analysis: Analysis::Ac,
                ..EvalMode::SAMPLE
            };
            let mut trace = Vec::new();
            let mut stamp = |n: &mut Native, mode, form| -> Result<()> {
                n.jr_unowned_dirty |= always_clear;
                n.eval_stamp(
                    0.,
                    &x,
                    mode,
                    c.core.gmin,
                    true,
                    &mut pool.lock().unwrap(),
                    form,
                )?;
                if matches!(mode.analysis, Analysis::Dc | Analysis::SourceStep(_)) {
                    assert!(!n.jr_unowned_dirty);
                    assert_eq!(n.jr[passive].to_bits(), 0);
                }
                trace.extend(n.jr.iter().map(|v| v.to_bits()));
                Ok(())
            };
            stamp(n, dc, StampForm::Delta)?;
            stamp(n, dc, StampForm::Delta)?;
            stamp(n, ac, StampForm::Standalone)?;
            stamp(n, dc, StampForm::Delta)?;
            stamp(n, tran, StampForm::TransientDelta(1e9))?;
            assert!(n.combined_jacobian && n.jr_unowned_dirty);
            stamp(n, dc, StampForm::Delta)?;
            // Source homotopy, then the separate dynamic C load used by PTA.
            stamp(
                n,
                dc.with_sources(DcTerms {
                    alpha: 0.5,
                    ..DcTerms::CLEAN
                }),
                StampForm::Delta,
            )?;
            stamp(n, dc, StampForm::Absolute)?;
            stamp(n, EvalMode::SAMPLE, StampForm::Standalone)?;
            assert!(n.capacitance().get(g.0, g.0) > 0.);
            stamp(n, dc, StampForm::Delta)?;
            // Seeded transient assembly carries passive terms outside the
            // descriptor footprint, even with no resistive gate current.
            let seed = vec![(0, 0.125); n.jr.len()];
            n.seed_csr(&seed);
            assert!(n.jr_unowned_dirty);
            stamp(n, tran, StampForm::SeededDelta(1e9))?;
            assert_eq!(n.jr[passive], 0.125);
            stamp(n, dc, StampForm::Delta)?;
            assert!(n.eval(0., &[], dc, 0., true).is_err());
            assert!(n.jr_unowned_dirty);
            stamp(n, dc, StampForm::Delta)?;
            n.restore(&saved)?;
            assert!(n.jr_unowned_dirty);
            stamp(n, dc, StampForm::Delta)?;
            Ok(trace)
        };
        let reference = run(true, 1)?;
        for workers in [1, 8] {
            assert_eq!(run(false, workers)?, reference);
        }
        Ok(())
    }

    fn check_multi_instance_stamps(analysis: Analysis) -> Result<()> {
        let mut b = mock_mos_builder()?;
        // Each batch owns its nodes, so even the scalar path has exactly the
        // same reduction order. Tied and grounded pins exercise both full
        // descriptor streams and selections with holes.
        let count = 20 * 64 + 3;
        let size = scatter::batch_size_for_devices(count);
        let mut bias = Vec::new();
        for start in (0..count).step_by(size) {
            let d = b.node(&format!("d{start}"));
            let g = b.node(&format!("g{start}"));
            let s = b.node(&format!("s{start}"));
            bias.extend([(d, 0.3), (g, 0.85), (s, 0.1)]);
            for i in start..(start + size).min(count) {
                let body = if i % 3 == 0 { GROUND } else { s };
                b.add_osdi_instance(
                    "mos4",
                    &[],
                    &[],
                    &[("rd".into(), 0.), ("w".into(), (1 + i % 7) as f64 * 1e-6)],
                    &[d, g, s, body],
                    27.,
                )?;
            }
        }
        let circuit = b.build()?;
        let mut w = circuit.workspace.lock().unwrap();
        let native = w.native.as_mut().unwrap();
        let mut x = vec![0.; native.x.len()];
        for (pin, value) in bias {
            x[pin.0] = value;
        }
        let stamp = |n: &mut Native, workers| -> Result<_> {
            n.set_workers(workers);
            let mode = EvalMode {
                analysis,
                limit: true,
                ..EvalMode::SAMPLE
            };
            n.eval(1e-9, &x, mode, 0., true)?;
            assert!(n.jr.iter().any(|&v| v != 0.));
            assert_eq!(
                n.jq_csc.iter().any(|&v| v != 0.),
                analysis == Analysis::Tran
            );
            Ok([
                &n.f,
                &n.q,
                &n.lr,
                &n.lq,
                &n.current_scale,
                &n.jr,
                &n.jq_csc,
                &n.local_charge,
            ]
            .map(|field| field.iter().map(|v| v.to_bits()).collect::<Vec<_>>()))
        };
        let colors = native.colors.take().unwrap();
        let expected = stamp(native, 1)?;
        native.colors = Some(colors);
        for workers in [1, 20] {
            assert_eq!(stamp(native, workers)?, expected, "{workers} workers");
        }
        Ok(())
    }

    #[test]
    fn multi_instance_dc_stamps_match_scalar_bits() -> Result<()> {
        check_multi_instance_stamps(Analysis::Dc)
    }

    #[test]
    fn multi_instance_transient_stamps_match_scalar_bits() -> Result<()> {
        check_multi_instance_stamps(Analysis::Tran)
    }

    #[test]
    fn tran_to_dc_readers_match_unconditional_jq_clear() -> Result<()> {
        let mut b = mock_mos_builder()?;
        let (d, g) = (b.node("d"), b.node("g"));
        b.capacitor(d, GROUND, 0.125);
        for _ in 0..32 {
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[("rd".into(), 0.)],
                &[d, g, GROUND, GROUND],
                27.,
            )?;
        }
        let bank = b.build()?;
        let run = |always_clear: bool, workers| -> Result<_> {
            let c = bank.worker_clone()?;
            let mut x = c.initial();
            x[d.0] = 0.25;
            x[g.0] = 0.75;
            let mut w = c.workspace.lock().unwrap();
            let Workspace {
                native,
                matrix,
                linear_terms,
                rc,
                ..
            } = &mut *w;
            let n = native.as_mut().unwrap();
            n.set_workers(workers);
            let plan = LinearDeltaPlan::new(n, linear_terms, rc)?;
            let base: Vec<_> = rc.base.iter().map(|&g| (0, g)).collect();
            let gate = n.resist_csc[matrix.slot(g.0, g.0)];
            let dc = |n: &mut Native| -> Result<()> {
                n.eval(0., &x, EvalMode::SAMPLE, c.core.gmin, true)?;
                assert!(n.jq.get(g.0, g.0) > 0.);
                n.poison_jq();
                let mode = EvalMode {
                    analysis: Analysis::Dc,
                    ..EvalMode::SAMPLE
                };
                n.eval(0., &x, mode, c.core.gmin, true)?;
                n.check_static_jq(always_clear);
                Ok(())
            };
            let mut trace = Vec::new();
            // Each reader must be the first to observe the static stamp.
            dc(n)?;
            let cap = n.capacitance();
            assert_eq!(cap.get(d.0, d.0), 0.125);
            assert_eq!(cap.get(g.0, g.0).to_bits(), 0);
            trace.extend(cap.value_bits());

            dc(n)?;
            n.jr[gate] = -0.;
            n.finish_delta(&plan, 2.);
            // Adding k * (+0) must still normalize the negative zero.
            assert_eq!(n.jr[gate].to_bits(), 0);
            trace.extend(n.jr.iter().map(|v| v.to_bits()));

            dc(n)?;
            let mut rhs = vec![0.; x.len()];
            n.delta_system::<true>(&mut rhs, &plan, &base, &c.core.q, &x, (2., &[]))?;
            trace.extend(n.jr.iter().chain(&rhs).map(|v| v.to_bits()));

            dc(n)?;
            n.charge(2., false, matrix, &mut rhs, Some(&x), &[]);
            trace.extend(matrix.value_bits());
            trace.extend(rhs.iter().map(|v| v.to_bits()));
            assert!(trace.iter().all(|&bits| f64::from_bits(bits).is_finite()));
            Ok(trace)
        };
        let reference = run(true, 1)?;
        for workers in [1, 8] {
            assert_eq!(run(false, workers)?, reference);
        }
        Ok(())
    }

    #[test]
    fn failed_dynamic_refresh_keeps_jq_dirty_until_retry() -> Result<()> {
        let mut b = delayed_resistor("diode")?;
        let p = b.node("p");
        let q = b.node("q");
        for pin in [p, q] {
            b.add_osdi_instance("diode", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let c = b.build()?;
        let x = c.initial();
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let dc = EvalMode {
            analysis: Analysis::Dc,
            ..EvalMode::SAMPLE
        };
        n.eval(0., &x, dc, c.core.gmin, true)?;
        // The first diode scatters before the second binding fails.
        assert!(n
            .eval(0., &x[..1], EvalMode::SAMPLE, c.core.gmin, true)
            .is_err());
        assert!(n.jq_csc.iter().any(|&v| v != 0.));
        assert!(n.jq_dirty);
        n.eval(0., &x, EvalMode::SAMPLE, c.core.gmin, true)?;
        assert!(!n.jq_dirty);
        assert!(n.jq.get(p.0, p.0) > 0.);
        assert_eq!(n.jq.get(p.0, p.0), n.jq.get(q.0, q.0));
        Ok(())
    }

    #[test]
    fn poisoned_static_jq_cannot_reach_dynamic_stamps_sensitivity_or_noise() -> Result<()> {
        // Cover scalar, colored public and private (more than four batches)
        // destinations, with a passive-only capacitor and the CSC sentinel.
        for count in [1, 32, 161] {
            let mut b = delayed_resistor("diode")?;
            let (input, out) = (b.node("input"), b.node("out"));
            b.named_voltage(
                "vin",
                input,
                GROUND,
                Source::Dc(0.1),
                crate::Complex64::new(1., 0.),
            )?;
            b.resistor(input, out, 100.);
            b.record_sens_resistor("r1", 100., 1.);
            b.capacitor(input, out, 0.001);
            for _ in 0..count {
                b.add_osdi_instance("diode", &[], &[], &[], &[out, GROUND], 27.)?;
            }
            let bank = b.build()?;
            let run = |always_clear: bool, workers| -> Result<_> {
                let c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                let mut x = c.initial();
                x[input.0] = 0.1;
                x[out.0] = 0.075;
                let mut words = Vec::new();
                let dc = |words: &mut Vec<f64>| -> Result<()> {
                    let mut w = c.workspace.lock().unwrap();
                    let n = w.native.as_mut().unwrap();
                    n.poison_jq();
                    let mode = EvalMode {
                        analysis: Analysis::Dc,
                        limit: true,
                        ..EvalMode::SAMPLE
                    };
                    n.eval(0., &x, mode, c.core.gmin, true)?;
                    assert!(n.q[out.0] != 0. && n.local_charge[0] != 0.);
                    n.check_static_jq(always_clear);
                    words.extend(&n.q);
                    words.extend(&n.local_charge);
                    Ok(())
                };
                for analysis in [Analysis::Ac, Analysis::Tran] {
                    dc(&mut words)?;
                    let (g, q) = if analysis == Analysis::Ac {
                        c.ac_jacobians(0., &x)?
                    } else {
                        c.transient_jacobians(0., &x)?
                    };
                    assert!(q.get(out.0, out.0) > 0.001);
                    for i in 0..g.dim() {
                        words.extend(g.row(i).iter().chain(q.row(i)).map(|e| e.1));
                    }
                    let w = c.workspace.lock().unwrap();
                    let n = w.native.as_ref().unwrap();
                    assert!(!n.jq_dirty);
                    words.extend(&n.jq_csc);
                }
                for form in [StampForm::Split, StampForm::TransientDelta(2.)] {
                    dc(&mut words)?;
                    let mut w = c.workspace.lock().unwrap();
                    let n = w.native.as_mut().unwrap();
                    let pool = n.pool.clone();
                    let mode = EvalMode {
                        limit: true,
                        ..EvalMode::SAMPLE
                    };
                    n.eval_stamp(
                        0.,
                        &x,
                        mode,
                        c.core.gmin,
                        true,
                        &mut pool.lock().unwrap(),
                        form,
                    )?;
                    words.extend(&n.jr);
                    words.extend(&n.jq_csc);
                    assert!(n.jq.value_bits().map(f64::from_bits).all(f64::is_finite));
                    if matches!(form, StampForm::Split) {
                        words.extend(n.jq.value_bits().map(f64::from_bits));
                    }
                }
                dc(&mut words)?;
                {
                    let mut w = c.workspace.lock().unwrap();
                    let n = w.native.as_mut().unwrap();
                    n.eval(0., &x, EvalMode::SAMPLE, c.core.gmin, false)?;
                    assert!(!n.jq_dirty && n.jq_csc.iter().all(|v| v.to_bits() == 0));
                    assert!(n.jq.value_bits().all(|bits| bits == 0));
                    n.eval(0., &x, EvalMode::SAMPLE, c.core.gmin, true)?;
                    assert!(n.jq.get(out.0, out.0) > 0.);
                    words.extend(&n.jq_csc);
                }
                dc(&mut words)?;
                let sens = c.ac_sensitivity(&[1.], (out, GROUND), &Backend::Sparse)?;
                let point = &sens.points[0];
                assert!(!point.derivatives.is_empty());
                for z in std::iter::once(&point.output).chain(&point.derivatives) {
                    words.extend([z.re, z.im]);
                }
                dc(&mut words)?;
                let noise = c.noise_sweep(&[1.], (out, GROUND), "vin", &Backend::Sparse)?;
                assert!(noise[0].output_psd > 0.);
                words.extend([noise[0].output_psd, noise[0].input_psd]);
                assert!(words.iter().all(|v| v.is_finite()));
                Ok(words.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            let reference = run(true, 1)?;
            for workers in [1, 8] {
                assert_eq!(run(false, workers)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn colored_duplicate_and_shared_rail_stamps_match_across_worker_counts() -> Result<()> {
        let mut b = mock_mos_builder()?;
        let rail = b.node("rail");
        let gates: Vec<_> = (0..1536).map(|i| b.node(&format!("g{i}"))).collect();
        for (i, &d) in gates.iter().enumerate() {
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[("rd".into(), 0.)],
                &[d, gates[(i + 1) % gates.len()], rail, rail],
                27.,
            )?;
        }
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        let native = w.native.as_mut().unwrap();
        let x: Vec<_> = (0..native.x.len())
            .map(|i| 0.1 + (i % 7) as f64 / 16.)
            .collect();
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let snapshot = |n: &Native| {
            [
                &n.f,
                &n.q,
                &n.lr,
                &n.lq,
                &n.current_scale,
                &n.jr,
                &n.jq_csc,
                &n.local_charge,
            ]
            .into_iter()
            .flatten()
            .copied()
            .collect::<Vec<_>>()
        };
        let colors = native.colors.take().unwrap();
        native.eval(1e-9, &x, mode, 0., true)?;
        let serial = snapshot(native);
        native.colors = Some(colors);
        native.eval(1e-9, &x, mode, 0., true)?;
        let one = snapshot(native);
        assert!(one
            .iter()
            .zip(&serial)
            .all(|(a, b)| (a - b).abs() <= 1e-12 * (a.abs() + b.abs()).max(1e-26)));
        native.set_workers(20);
        native.eval(1e-9, &x, mode, 0., true)?;
        assert!(one
            .iter()
            .zip(snapshot(native))
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        let coefficient = 5e10;
        let separate: Vec<_> = native
            .jr
            .iter()
            .zip(&native.charge_at_resist)
            .map(|(&r, &q)| r + coefficient * native.jq_csc[q])
            .collect();
        let pool = native.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let mut combined = Vec::new();
        for workers in [1, 20] {
            native.set_workers(workers);
            native.eval_stamp(
                1e-9,
                &x,
                mode,
                0.,
                true,
                &mut arenas,
                StampForm::TransientDelta(coefficient),
            )?;
            if workers == 1 {
                assert!(native
                    .jr
                    .iter()
                    .zip(&separate)
                    .all(|(a, b)| (a - b).abs() <= 1e-12 * (a.abs() + b.abs()).max(1e-26)));
                combined.extend(native.jr.iter().map(|v| v.to_bits()));
            } else {
                assert!(combined
                    .iter()
                    .copied()
                    .eq(native.jr.iter().map(|v| v.to_bits())));
            }
        }
        Ok(())
    }

    #[test]
    #[ignore = "requires third_party/osdi toolchain"]
    fn ten_thousand_psp_model_bytes() -> Result<()> {
        let dir = crate::osdi_dir::osdi_dir();
        let mut deck = format!(
            "PSP model memory\n.include {}\npre_osdi {}\n",
            dir.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod")
                .display(),
            dir.join("osdi/psp103.osdi").display()
        );
        use std::fmt::Write;
        for i in 0..5_000 {
            writeln!(deck, "Mp{i} d g vdd vdd sg13g2_lv_pmos_psp w=1u l=0.13u").unwrap();
            writeln!(deck, "Mn{i} d g 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u").unwrap();
        }
        let deck = crate::parse_spice_str(&deck, None)?;
        let builder = unsafe { deck.circuit_builder()? };
        let mut unique = BTreeMap::new();
        let mut private = 0;
        for arena in &builder.arenas {
            let model = arena.configured_model();
            let bytes = model.storage_bytes();
            unique.insert(Arc::as_ptr(model), bytes);
            private += bytes;
        }
        let shared: usize = unique.values().sum();
        assert_eq!(builder.arenas.len(), 10_000);
        assert_eq!(unique.len(), 2);
        println!("10,000 PSP103 native model blobs: {private} bytes unshared, {shared} shared");
        assert!(private >= 50 * shared);
        assert_eq!(builder.libraries.models.lock().unwrap().len(), 2);
        Ok(())
    }

    fn mixed_modes() -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        unsafe {
            b.load_osdi_library(mock_mos())?;
        }
        let d = b.node("drain");
        b.named_voltage(
            "vd",
            d,
            GROUND,
            Source::Dc(0.1),
            crate::Complex64::new(1., 0.),
        )?;
        for mode in [0., 1.] {
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[("rd".into(), 0.), ("stateful_mode".into(), mode)],
                &[d, GROUND, GROUND, GROUND],
                27.,
            )?;
        }
        assert_eq!(b.arenas[0].purity_report().purity, Purity::Pure);
        assert!(matches!(
            b.arenas[1].purity_report().purity,
            Purity::Stateful { .. }
        ));
        b.l2e(SsL2e::new(d, d, GROUND, 1e3, Coupling::Pin4));
        b.build()
    }
    // At zero bias ids = 0 + hidden exactly. Read it via the mock's typed
    // opvar, then undo the observation (the callback increments hidden).
    fn hidden(c: &Circuit) -> u64 {
        let w = c.workspace.lock().unwrap();
        let mut arenas = w.native.as_ref().unwrap().pool.lock().unwrap();
        let a = &mut arenas.devices[1];
        let before = a.snapshot();
        a.eval(&vec![0.; a.active_nodes()], 0., abi::ANALYSIS_TRAN)
            .unwrap();
        let bits = a.get_opvar("ids").unwrap().to_bits();
        arenas.restore(&[(1, before)]).unwrap();
        bits
    }

    #[test]
    fn strict_bsim4_requires_the_adapter_descriptor() {
        let opvars =
            ["corl_d", "corl_g", "corl_tau", "corl_mode"].map(|name| zams_osdi::OpvarInfo {
                name: name.into(),
                units: None,
                description: None,
            });
        let info = zams_osdi::ModelInfo {
            name: "bsim4_ecl",
            version: zams_osdi::AbiVersion::V0_4,
            descriptor_size: std::mem::size_of::<abi::OsdiDescriptor04>(),
            uses_abstime: false,
            opvars: &opvars,
            unsupported_extensions: &[],
        };
        assert!(StrictDevice::berkeley(info));
        for other in [
            zams_osdi::ModelInfo {
                name: "bsim4va",
                ..info
            },
            zams_osdi::ModelInfo {
                name: "third_party",
                ..info
            },
            zams_osdi::ModelInfo {
                opvars: &opvars[..3],
                ..info
            },
            zams_osdi::ModelInfo {
                uses_abstime: true,
                ..info
            },
            zams_osdi::ModelInfo {
                version: zams_osdi::AbiVersion::V0_5,
                ..info
            },
        ] {
            assert!(!StrictDevice::berkeley(other));
        }
    }

    #[test]
    fn strict_bsim4_requires_explicit_toolchain_receipt() {
        let root = crate::native::build_dir();
        let digest = "ab".repeat(32);
        let matches = |dir| StrictDevice::matches_toolchain_receipt(dir, &digest);
        assert!(!matches(None));
        assert!(!matches(Some(Path::new(""))));
        let dir = root.join("osdi");
        std::fs::create_dir(&dir).unwrap();
        let receipt = dir.join("bsim4_ecl.osdi.sha256");
        assert!(!matches(Some(&root)));
        for (contents, expected) in [
            ("0".repeat(64), false),
            (format!("{digest}\nextra"), false),
            (format!("{digest}\n\n"), false),
            (digest.clone(), true),
            (format!("{digest}\n"), true),
        ] {
            std::fs::write(&receipt, &contents).unwrap();
            assert_eq!(matches(Some(&root)), expected, "{contents:?}");
        }
    }

    fn bsim4_fixture() -> Option<(PathBuf, bool)> {
        let root = crate::osdi_dir::osdi_dir();
        let path = root.join("osdi/bsim4_ecl.osdi");
        if !path.is_file() {
            return None;
        }
        let digest = OsdiLibrary::file_sha256(&path).unwrap();
        let trusted = crate::osdi_dir::configured_dir().is_some()
            && std::fs::read_to_string(root.join("osdi/bsim4_ecl.osdi.sha256"))
                .is_ok_and(|s| s.lines().eq([digest.as_str()]));
        Some((path, trusted))
    }

    fn batch_bsim4_fixture() -> Option<&'static Path> {
        // A preinstalled V1 adapter can predate hit reporting. Build the
        // matching callback from the same pinned bundle as zams-osdi.
        let root = crate::osdi_dir::osdi_dir();
        if crate::osdi_dir::configured_dir().is_none() && !root.exists() {
            return None;
        }
        static PATH: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
        Some(PATH.get_or_init(|| {
            let path = crate::native::build_dir().join("bsim4_ecl.osdi");
            let script =
                Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/pdk/prepare_bsim4_ecl.py");
            let python = if cfg!(windows) { "python" } else { "python3" };
            let build = std::process::Command::new(python)
                .arg("-B")
                .arg(script)
                .arg(root)
                .arg(&path)
                .output()
                .unwrap();
            assert!(build.status.success(), "{build:?}");
            path
        }))
    }

    #[test]
    fn bsim4_fingers_refresh_poisoned_jq_from_dc_to_ac() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let (b, d, g) = bsim4_bypass_builder(path, 1e-9)?;
        let bank = b.build()?;
        let run = |always_clear: bool, workers| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            x[d.0] = 0.5;
            x[g.0] = 0.75;
            {
                let mut w = c.workspace.lock().unwrap();
                let n = w.native.as_mut().unwrap();
                assert!(n.colors.is_some() && n.devices.len() == BYPASS_LANES);
                n.poison_jq();
                let dc = EvalMode {
                    analysis: Analysis::Dc,
                    ..EvalMode::SAMPLE
                };
                n.eval(0., &x, dc, c.core.gmin, true)?;
                n.check_static_jq(always_clear);
            }
            let (flow, charge) = c.ac_jacobians(0., &x)?;
            assert!(charge.get(g.0, g.0) > 0.);
            let w = c.workspace.lock().unwrap();
            let n = w.native.as_ref().unwrap();
            assert!(!n.jq_dirty);
            let bits: Vec<_> = flow
                .value_bits()
                .chain(charge.value_bits())
                .chain(n.jq_csc.iter().map(|v| v.to_bits()))
                .collect();
            assert!(bits.iter().all(|&b| f64::from_bits(b).is_finite()));
            Ok(bits)
        };
        let reference = run(true, 1)?;
        for workers in [1, 8] {
            assert_eq!(run(false, workers)?, reference);
        }
        Ok(())
    }

    #[test]
    fn bsim4_ecl_limiter_bank_matches_full_dc_and_newton_bits() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let mut b = with_osdi_fixture(CircuitBuilder::new(), path)?;
        b.set_osdi_bypass(false);
        let [rail, gate] = ["rail", "gate"].map(|name| b.node(name));
        b.voltage(rail, GROUND, Source::Dc(0.6));
        b.voltage(gate, GROUND, Source::Dc(0.));
        // Distinct drains with equal biases cannot reuse another finger's stamp.
        const COUNT: usize = 2756;
        for _ in 0..COUNT {
            let d = b.private_node();
            b.resistor(d, rail, 1000.);
            b.add_osdi_instance(
                "bsim4_ecl",
                &[("rbodymod".into(), 1.)],
                &[],
                &[],
                &[d, gate, GROUND, GROUND],
                27.,
            )?;
        }
        let bank = b.build()?;
        assert!(bank.stateful() && bank.pure_osdi_transient() && bank.core.large_limiter_bank());
        let run = |workers, cached: bool| -> Result<_> {
            let mut template = bank.clone();
            if !cached {
                Arc::make_mut(&mut template.core).replayable_limiters = false;
            }
            let c = template.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.dc(0., &Backend::Sparse)?;
            let mut trace: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
            let mut w = c.workspace.lock().unwrap();
            let Workspace { sparse, matrix, .. } = &mut *w;
            CachedNewtonLu::prepare(
                &mut sparse[0],
                matrix,
                &Backend::Sparse,
                workers,
                &c.core.plans.newton_plan,
            )?;
            if w.use_fused() {
                w.prepare_fused(&c.core)?;
            }
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            w.mode = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            // The gate step also clamps VDS. Neither limited visit can
            // seed a hit until the input and output limiter words settle.
            for (step, v) in [0., 0., 1.8, 1.8, 1.8, 1.8, 1.8].into_iter().enumerate() {
                x[gate.0] = v;
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
                w.direct_csc = true;
                w.stamp_newton(
                    &c,
                    1e-9,
                    &x,
                    Equation::Transient(1e9, &x),
                    Some(&mut arenas),
                    true,
                );
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                assert_eq!(w.used_probe_jacobian, cached);
                let n = w.native.as_ref().unwrap();
                assert_eq!(n.limited, matches!(step, 2 | 3), "step {step}");
                let calls = n.tral_stats.active_evals - before;
                let hit = cached && matches!(step, 1 | 6);
                assert_eq!(calls, if hit { 0 } else { COUNT as u64 }, "step {step}");
                trace.extend([n.bound_step.to_bits(), u64::from(n.limited)]);
                for field in [&n.f, &n.q, &n.jr, &w.rhs] {
                    trace.extend(field.iter().map(|v| v.to_bits()));
                }
                for a in &arenas.devices {
                    trace.extend(a.state_slice().iter().map(|v| v.to_bits()));
                }
            }
            // Change the bias twice to exercise both initial capture and
            // refresh of the residual-only limiter history.
            let n = w.native.as_mut().unwrap();
            for v in [0.9, 1.1] {
                x[gate.0] = v;
                n.eval_locked(2e-9, &x, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
                for field in [&n.f, &n.q, &n.current_scale, &n.local_charge] {
                    trace.extend(field.iter().map(|v| v.to_bits()));
                }
                for a in &arenas.devices {
                    trace.extend(a.state_slice().iter().map(|v| v.to_bits()));
                }
            }
            Ok(trace)
        };
        let reference = run(1, false)?;
        for (workers, cached) in [(4, false), (8, false), (1, true), (4, true), (8, true)] {
            let actual = run(workers, cached)?;
            assert_eq!(actual.len(), reference.len());
            assert_eq!(
                actual.iter().zip(&reference).position(|(a, b)| a != b),
                None,
                "{workers} threads, cached={cached}"
            );
        }
        Ok(())
    }

    const BYPASS_LANES: usize = 32;

    fn bsim4_bypass_builder(path: &Path, h: f64) -> Result<(CircuitBuilder, Node, Node)> {
        let mut b = bsim4_anchor_builder(path)?;
        let [d, g] = ["d", "g"].map(|name| b.node(name));
        b.voltage(d, GROUND, Source::Dc(0.5));
        b.voltage(
            g,
            GROUND,
            Source::Pwl(vec![
                (0., 0.75),
                (3. * h, 0.75000006),
                (4. * h, 0.8),
                (5. * h, 0.7500002),
                (6. * h, 0.75000021),
            ]),
        );
        // Use the batched scatter path and the SKY130 body network.
        for _ in 0..BYPASS_LANES {
            b.add_osdi_instance(
                "bsim4_ecl",
                &[("rbodymod".into(), 1.)],
                &[],
                &[],
                &[d, g, GROUND, GROUND],
                27.,
            )?;
        }
        Ok((b, d, g))
    }

    fn bsim4_config(h: f64) -> Config {
        Config {
            method: crate::Method::Gear2,
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        }
    }

    fn bsim4_pool(sim: &Simulator) -> ArenaPool {
        sim.circuit
            .workspace
            .lock()
            .unwrap()
            .native
            .as_ref()
            .unwrap()
            .pool
            .clone()
    }

    fn bsim4_hits(sim: &Simulator) -> u64 {
        bsim4_pool(sim)
            .lock()
            .unwrap()
            .devices
            .iter_mut()
            .map(|a| a.take_bsim4_hits()[0])
            .sum()
    }

    // Reach the same warm bias at h for both presets. Only MX needs an
    // exact step out of DC before it can establish a Taylor reference.
    fn warm_bsim4(sim: &mut Simulator, preset: u32, h: f64) -> Result<()> {
        if preset == abi::EVAL_BYPASS_MX {
            sim.advance(h / 2.)?;
            assert_eq!(bsim4_hits(sim), 0);
        }
        sim.advance(h)?;
        assert!(bsim4_hits(sim) > 0);
        Ok(())
    }

    fn bsim4_waveform_bits(sim: &Simulator) -> Vec<u64> {
        sim.x
            .iter()
            .chain(sim.accepted_charge())
            .chain(sim.accepted_qdot())
            .chain(sim.accepted_osdi_states(0).unwrap())
            .map(|v| v.to_bits())
            .collect()
    }

    #[test]
    fn vx_dormancy_bsim4_wake_is_worker_invariant() -> Result<()> {
        let Some((path, _)) = bsim4_fixture() else {
            return Ok(());
        };
        let run = |osdi_workers| -> Result<Vec<u64>> {
            let h = 2f64.powi(-30);
            let mut b = with_osdi_fixture(CircuitBuilder::new(), &path)?;
            let [d, g] = ["d", "g"].map(|name| b.node(name));
            b.voltage(d, GROUND, Source::Dc(0.5));
            b.voltage(
                g,
                GROUND,
                Source::Pwl(vec![
                    (0., 0.75),
                    (4. * h, 0.75000006),
                    (5. * h, 0.8),
                    (9. * h, 0.8),
                ]),
            );
            for _ in 0..129 {
                b.add_osdi_instance(
                    "bsim4_ecl",
                    &[("rbodymod".into(), 1.)],
                    &[],
                    &[],
                    &[d, g, GROUND, GROUND],
                    27.,
                )?;
            }
            let mut circuit = b.build()?;
            circuit.set_adapter_mode(zams_api::AdapterMode::Vx)?;
            let config = Config {
                reduced_newton: true,
                osdi_workers,
                chord_depth: 2,
                ..bsim4_config(h)
            };
            let mut sim = Simulator::new(circuit, config, vec![], true)?;
            let mut waveform = vec![];
            for step in 1..=9 {
                sim.advance(f64::from(step) * h)?;
                waveform.extend(bsim4_waveform_bits(&sim));
            }
            let stats = sim.tral_stats();
            assert_eq!(
                sim.circuit.solver_policy()?.adapter,
                zams_api::AdapterMode::Vx
            );
            assert!(stats.latent_hits > 0 && stats.wake_events > 0, "{stats:?}");
            waveform.extend([stats.latent_hits, stats.wake_events]);
            Ok(waveform)
        };
        let serial = run(1)?;
        for workers in [2, 4, 8] {
            assert_eq!(serial, run(workers)?);
        }
        Ok(())
    }

    #[test]
    fn vx_dormancy_private_block_requires_same_integration_coefficient() -> Result<()> {
        let Some((path, _)) = bsim4_fixture() else {
            return Ok(());
        };
        let mut b = with_osdi_fixture(CircuitBuilder::new(), &path)?;
        let nodes = ["d", "g", "s", "b"].map(|name| b.node(name));
        b.add_osdi_instance(
            "bsim4_ecl",
            &[("rbodymod".into(), 1.), ("rsh".into(), 12.5)],
            &[],
            &[("nrd".into(), 0.75), ("nrs".into(), 1.25)],
            &nodes,
            27.,
        )?;
        let mut c = b.build()?;
        c.set_adapter_mode(zams_api::AdapterMode::Vx)?;
        let rows = c.core.layouts[0].rows();
        assert_eq!(rows.len(), 9);
        let blocks = [Some(PrivateDeviceBlock {
            interior: &rows[4..],
            boundary: &[0, 1, 2, 3],
        })];
        let mut red = vec![None; c.core.init.len()];
        red[..4].copy_from_slice(&[Some(0), Some(1), Some(2), Some(3)]);
        let kept: Vec<_> = red.iter().map(Option::is_some).collect();
        let plan = ReducedDevicePlan::build(&c.core, &kept, &red, &blocks);
        let x = vec![0.; c.core.init.len()];
        c.accept_dormancy(&x, &x, None)?;
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        n.set_fast_residual(true);
        let g: [f64; 25] = std::array::from_fn(|i| if i % 6 == 0 { 2. } else { 0. });
        let private = [Some(PrivateStep {
            x: &[0.; 5],
            g_ii: &g,
            c_ii: &[1e-15; 25],
            sources: &[0.; 5],
        })];
        let step = |k| ReducedStep {
            x: &[0.; 4],
            private: &private,
            t: 1e-9,
            mode: EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            },
            gmin: c.core.gmin,
            k,
        };
        let mut scratch = ReducedScratch::default();
        let first = reduced_bits(&plan, &mut *n, &mut scratch, step(1e9))?;
        let replay = reduced_bits(&plan, &mut *n, &mut scratch, step(1e9))?;
        assert_eq!(first, replay);
        assert_eq!(n.tral_stats.latent_hits, 1);
        assert_eq!(n.pool.lock().unwrap().private_matrix_hits, 1);
        // Same bias and split G/C, different G + kC. Rebuild the factors.
        let changed = reduced_bits(&plan, &mut *n, &mut scratch, step(2e9))?;
        assert_ne!(first, changed);
        assert_eq!(n.tral_stats.latent_hits, 2);
        assert_eq!(n.pool.lock().unwrap().private_matrix_hits, 1);
        Ok(())
    }

    #[test]
    fn osdi_ccc_shadow_transient_zero_ulp() -> Result<()> {
        // The ramp ends at 6h. Observe a pass after two full constant-bias
        // intervals even when the adapter refreshes charge during the ramp.
        const STEPS: u32 = 9;
        const CHILD: &str = "ZAMS_TEST_CCC_TRACE";
        let Some((path, _)) = bsim4_fixture() else {
            return Ok(());
        };
        // Fresh processes exercise the real OnceLock without racing other
        // tests or changing the parent process environment.
        if let Some(trace) = crate::osdi_dir::test_input(CHILD) {
            let trace = PathBuf::from(trace);
            let enabled = trace.ends_with("on.bits");
            if enabled {
                CircuitBuilder::set_osdi_shadow_log(trace.with_file_name("ccc.log"))?;
            }
            // Resolve both quiet ramp steps and the 50 mV excursion.
            let h = 2f64.powi(-20);
            let (b, _, _) = bsim4_bypass_builder(&path, h)?;
            let config = Config {
                reduced_newton: true,
                ..bsim4_config(h)
            };
            let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
            bsim4_pool(&sim).lock().unwrap().bsim4_preset = abi::EVAL_BYPASS_MX;
            let mut waveform = vec![];
            for step in 1..=STEPS {
                sim.advance(f64::from(step) * h)?;
                waveform.push(sim.time.to_bits());
                waveform.extend(bsim4_waveform_bits(&sim));
                for i in 1..BYPASS_LANES {
                    waveform.extend(
                        sim.accepted_osdi_states(i)
                            .unwrap()
                            .iter()
                            .map(|v| v.to_bits()),
                    );
                }
                assert_eq!(bsim4_pool(&sim).lock().unwrap().shadow.is_some(), enabled);
            }
            let passes = sim.circuit.workspace.lock().unwrap().reduced_native_passes;
            assert!(passes > 0);
            waveform.push(passes);
            std::fs::write(
                trace,
                waveform
                    .into_iter()
                    .flat_map(u64::to_le_bytes)
                    .collect::<Vec<_>>(),
            )
            .unwrap();
            return Ok(());
        }
        let dir = crate::native::build_dir();
        let report = dir.join("ccc.log");
        let run = |enabled| {
            let trace = dir.join(if enabled { "on.bits" } else { "off.bits" });
            let mut child = std::process::Command::new(crate::native::current_exe().unwrap());
            child
                .args(["--exact", std::thread::current().name().unwrap()])
                .env(CHILD, &trace);
            let output = child.output().unwrap();
            assert!(output.status.success(), "{output:?}");
            std::fs::read(trace).unwrap()
        };
        let baseline = run(false);
        assert!(!report.exists());
        let observed = run(true);
        assert_eq!(baseline, observed);
        let passes = u64::from_le_bytes(baseline[baseline.len() - 8..].try_into().unwrap());
        let log = std::fs::read_to_string(report).unwrap();
        let mut lines = log.lines();
        let parse = |line: &str, prefix| {
            line.strip_prefix(prefix)
                .unwrap()
                .split_whitespace()
                .map(|field| {
                    let (key, value) = field.split_once('=').unwrap();
                    (key.to_owned(), value.parse::<f64>().unwrap())
                })
                .collect::<BTreeMap<_, _>>()
        };
        let stats = parse(lines.next().unwrap(), "ccc_shadow ");
        assert_eq!(stats["devices"], BYPASS_LANES as f64);
        assert_eq!(stats["jacobian_passes"], passes as f64);
        let passes = stats["eval_passes"] as u64;
        assert_eq!(stats["scatter_passes"], passes as f64);
        assert_eq!(stats["visits"], (BYPASS_LANES as u64 * passes) as f64);
        assert_eq!(stats["accepted"], f64::from(STEPS));
        assert_eq!(stats["stages"], f64::from(STEPS));
        assert!(stats["k_repeats"] > 0. && stats["k_repeats"] < f64::from(STEPS));
        assert!(stats["private_assembly_ns"] > 0.);
        assert!(stats["eval_compute_ns"] > 0.);
        assert_eq!(
            stats["eval_ns"],
            stats["eval_compute_ns"] + stats["eval_dispatch_join_ns"]
        );
        assert!(stats["quiet2"] > 0. && stats["quiet2"] < stats["visits"]);
        assert!(stats["sleep_50uv"] > 0.);
        assert_eq!(stats["private_calls"], stats["visits"]);
        for id in 0..BYPASS_LANES {
            let device = parse(lines.next().unwrap(), "ccc_device ");
            assert_eq!(device["id"], id as f64);
            assert_eq!(device["visits"], passes as f64);
            for uv in [50, 100, 250, 500] {
                assert!(device[&format!("sleep_{uv}uv")] <= device[&format!("pins_{uv}uv")]);
            }
        }
        assert!(lines.next().is_none());
        Ok(())
    }

    #[test]
    fn bsim4_simulator_restore_discards_speculative_taylor_references() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let h = 2f64.powi(-32);
        for preset in [abi::EVAL_BYPASS_MX, abi::EVAL_BYPASS_AX] {
            let (b, _, g) = bsim4_bypass_builder(path, h)?;
            let mut sim = Simulator::new(b.build()?, bsim4_config(h), vec![], true)?;
            bsim4_pool(&sim).lock().unwrap().bsim4_preset = preset;
            // Exercise both a cold mark and a mark after a Taylor hit.
            for start in [0, 1] {
                if start == 1 {
                    warm_bsim4(&mut sim, preset, h)?;
                }
                let trace = |sim: &mut Simulator| -> Result<_> {
                    let mut bits = Vec::new();
                    for step in start + 1..=3 {
                        sim.advance(step as f64 * h)?;
                        bits.extend(bsim4_waveform_bits(sim));
                    }
                    Ok((bits, sim.trajectory_hash, bsim4_hits(sim)))
                };
                let mark = sim.snapshot()?;
                let expected = trace(&mut sim)?;
                assert!(expected.2 > 0);
                // Move outside either bypass radius, then establish a different
                // tangent within Taylor range of the accepted bias.
                sim.advance(6. * h)?;
                assert!(bsim4_hits(&sim) > 0);
                sim.restore(&mark)?;
                let actual = trace(&mut sim)?;
                assert_eq!(actual.1, expected.1, "preset {preset}, step {start}");
                assert_eq!(actual.0, expected.0, "preset {preset}, step {start}");
                assert_eq!(actual.2, expected.2, "preset {preset}, step {start}");
                assert_eq!(trace(&mut sim.replay(&mark)?)?, expected);
                sim.restore(&mark)?;

                // A rejected Newton trial has only a limiter image and must
                // start cold. Compare with rejection before any trial stamp.
                let accepted = sim.circuit.native_snapshot();
                sim.circuit.restore_rejected_trial(&accepted)?;
                let rejected = trace(&mut sim)?;
                sim.restore(&mark)?;
                let accepted = sim.circuit.native_snapshot();
                {
                    let mut w = sim.circuit.workspace.lock().unwrap();
                    let mut trial = sim.x.to_vec();
                    trial[g.0] += 2e-7;
                    w.native.as_mut().unwrap().eval(
                        sim.time + h,
                        &trial,
                        EvalMode::SAMPLE,
                        sim.circuit.core.gmin,
                        true,
                    )?;
                }
                // Count only the continuation, excluding speculative hits.
                bsim4_hits(&sim);
                sim.circuit.restore_rejected_trial(&accepted)?;
                assert!(bsim4_pool(&sim)
                    .lock()
                    .unwrap()
                    .devices
                    .iter()
                    .all(|arena| arena.last_eval_bits() == 0));
                assert_eq!(trace(&mut sim)?, rejected);
                sim.restore(&mark)?;
            }
        }
        Ok(())
    }

    #[test]
    fn bsim4_failed_reduced_stage_discards_tangent_before_retry_or_full_newton() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let h = 2f64.powi(-32);
        for preset in [abi::EVAL_BYPASS_MX, abi::EVAL_BYPASS_AX] {
            for retry in [true, false] {
                let (mut b, d, g) = bsim4_bypass_builder(path, h)?;
                if retry {
                    // A dropped coupling selects the exact reduced retry.
                    for node in [d, g] {
                        b.capacitor(node, GROUND, h);
                    }
                    b.capacitor(d, g, h / 1024.);
                }
                let circuit = b.build()?;
                let run = |fail: bool| -> Result<_> {
                    let mut sim =
                        Simulator::new(circuit.worker_clone()?, bsim4_config(h), vec![], true)?;
                    bsim4_pool(&sim).lock().unwrap().bsim4_preset = preset;
                    // The accepted gate has moved slightly from the native
                    // reference. Reuse at the next predictor is observable.
                    warm_bsim4(&mut sim, preset, h)?;
                    if !fail {
                        bsim4_pool(&sim).lock().unwrap().reset_bypass();
                    }
                    sim.circuit.reduced_newton = fail || retry;
                    let c = &sim.circuit;
                    if fail || retry {
                        let mut w = c.workspace.lock().unwrap();
                        let mut plan =
                            ReducedNewton::build_tangent(c, w.workers, &w.matrix, fail).unwrap();
                        assert_eq!(plan.dropped_caps.len(), usize::from(fail && retry));
                        if fail {
                            // Fail private expansion immediately after the first stamp.
                            assert!(!plan.private_dx.is_empty());
                            plan.private_dx.clear();
                        }
                        w.reduced = Some(Box::new(plan));
                    }
                    let history = sim
                        .accepted_charge()
                        .iter()
                        .map(|q| q / h)
                        .collect::<Vec<_>>();
                    let (x, _) = c.stage(2. * h, &sim.x, h.recip(), &history, &Backend::Sparse)?;
                    let w = c.workspace.lock().unwrap();
                    assert_eq!(w.timing.condense_fallbacks, u64::from(fail));
                    assert_eq!(w.reduced_native_passes > u64::from(fail), retry);
                    drop(w);
                    Ok((
                        bsim4_hits(&sim),
                        x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                    ))
                };
                // Only the discarded stamp may use the warm reference once
                // per lane. All remaining passes must match a cold solve.
                let (cold_hits, cold) = run(false)?;
                let (hits, actual) = run(true)?;
                assert_eq!(
                    hits,
                    cold_hits + BYPASS_LANES as u64,
                    "preset {preset}, reduced retry {retry}"
                );
                assert_eq!(actual, cold);
            }
        }
        Ok(())
    }

    #[test]
    fn bsim4_snapshot_preserves_shared_pool_taylor_references_zero_ulp() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let h = 2f64.powi(-32);
        for preset in [abi::EVAL_BYPASS_MX, abi::EVAL_BYPASS_AX] {
            let run = |observe: bool| -> Result<_> {
                let (mut builder, _, _) = bsim4_bypass_builder(path, h)?;
                // Observe native AX/MX hits even when the local build matches
                // the toolchain receipt and solver anchors could serve them.
                for (recipe, _) in &mut builder.libraries.recipes {
                    recipe.experimental_anchor = false;
                }
                let c = builder.build()?;
                let config = Config {
                    reduced_newton: true,
                    ..bsim4_config(h)
                };
                let mut b = Simulator::new(c.clone(), config.clone(), vec![], true)?;
                let mut a = Simulator::new(c, config, vec![], true)?;
                // Cold starts isolate native arenas. Explicitly exercise a
                // sibling workspace on the same freshly initialized pool.
                assert!(!Arc::ptr_eq(&bsim4_pool(&a), &bsim4_pool(&b)));
                b.circuit.workspace = a.circuit.fresh_workspace();
                assert!(!Arc::ptr_eq(&a.circuit.workspace, &b.circuit.workspace));
                let shared = bsim4_pool(&a);
                assert!(Arc::ptr_eq(&shared, &bsim4_pool(&b)));
                // Turn on the preset after fresh_workspace so both simulators
                // exercise the same bank even with startup isolation enabled.
                shared.lock().unwrap().bsim4_preset = preset;
                warm_bsim4(&mut a, preset, h)?;
                assert!(a.circuit.workspace.lock().unwrap().reduced_native_passes > 0);
                let flags = || {
                    shared
                        .lock()
                        .unwrap()
                        .devices
                        .iter()
                        .map(OsdiArena::last_eval_bits)
                        .collect::<Vec<_>>()
                };
                let before = flags();
                assert!(before.iter().any(|&bits| bits != 0));
                if observe {
                    std::thread::scope(|scope| scope.spawn(|| b.snapshot()).join().unwrap())?;
                    assert_eq!(flags(), before);
                }
                let mut trace = Vec::new();
                for step in [2., 3.] {
                    a.advance(step * h)?;
                    trace.push((bsim4_hits(&a), bsim4_waveform_bits(&a)));
                }
                assert!(trace.iter().all(|(hits, _)| *hits > 0));
                Ok((trace, a.trajectory_hash))
            };
            assert_eq!(run(true)?, run(false)?, "preset {preset}");
        }
        Ok(())
    }

    #[test]
    fn bsim4_edited_snapshot_resamples_in_private_arenas() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let h = 2f64.powi(-32);
        for preset in [abi::EVAL_BYPASS_MX, abi::EVAL_BYPASS_AX] {
            let (builder, _, gate) = bsim4_bypass_builder(path, h)?;
            let c = builder.build()?;
            let mut a = Simulator::new(c.clone(), bsim4_config(h), vec![], true)?;
            bsim4_pool(&a).lock().unwrap().bsim4_preset = preset;
            warm_bsim4(&mut a, preset, h)?;
            let generation = bsim4_pool(&a).lock().unwrap().generation;
            let mut b = Simulator::new(c, bsim4_config(h), vec![], true)?;
            assert!(!Arc::ptr_eq(&bsim4_pool(&a), &bsim4_pool(&b)));
            bsim4_pool(&b).lock().unwrap().bsim4_preset = preset;
            let original = b.accepted_charge().to_vec();
            Arc::make_mut(&mut b.x)[gate.0] = 0.8;
            let mark = b.snapshot()?;
            assert_eq!(bsim4_pool(&a).lock().unwrap().generation, generation);
            b.restore(&mark)?;
            assert_ne!(b.accepted_charge(), original);
            assert_eq!(b.accepted_charge(), b.circuit.charges_at(b.time, &b.x)?);
        }
        Ok(())
    }

    fn anchor_builder() -> CircuitBuilder {
        let mut b = CircuitBuilder::new();
        b.libraries.experimental_anchor = Some(true);
        b.set_osdi_bypass(false);
        b
    }

    #[test]
    fn strict_bsim4_requires_explicit_anchor_opt_in() -> Result<()> {
        let Some((path, true)) = bsim4_fixture() else {
            return Ok(());
        };
        for value in ["true", "1", "0"] {
            assert!(zams_api::ZamsEnv::parse([("ZAMS_EXPERIMENTAL_ANCHOR", value)]).is_err());
        }
        let mut b = CircuitBuilder::new();
        // SAFETY: the pinned Berkeley fixture implements the OSDI descriptor.
        unsafe { b.load_osdi_library(&path)? };
        b.set_osdi_bypass(false);
        let [d, g] = ["d", "g"].map(|name| b.node(name));
        b.add_osdi_instance(
            "bsim4_ecl",
            &[],
            &[],
            &[("w".into(), 2e-6), ("l".into(), 1e-6)],
            &[d, g, GROUND, GROUND],
            27.,
        )?;
        let c = b.build()?;
        for circuit in [&c, &c.worker_clone()?] {
            let w = circuit.workspace.lock().unwrap();
            let pool = w.native.as_ref().unwrap().pool.lock().unwrap();
            assert!(pool.strict.is_empty());
            assert!(pool.strict_revoked.is_none());
        }
        Ok(())
    }

    #[test]
    fn strict_bsim4_accepts_matching_sibling_receipt_for_custom_path() -> Result<()> {
        let Some((source, trusted)) = bsim4_fixture() else {
            return Ok(());
        };
        // A custom path qualifies only by matching the toolchain image.
        let dir = crate::native::build_dir();
        let copy = dir.join("copy.osdi");
        std::fs::copy(&source, &copy).unwrap();
        let original = OsdiLibrary::file_sha256(&copy).unwrap();
        // A trailer byte keeps the installed receipt from qualifying this copy.
        let modified = dir.join("custom.osdi");
        let mut image = std::fs::read(source).unwrap();
        image.push(0);
        std::fs::write(&modified, image).unwrap();
        let digest = OsdiLibrary::file_sha256(&modified).unwrap();
        assert_ne!(original, digest);
        let mut cache = DeckModelCache::default();
        for (path, receipt, direct, expected) in [
            (&copy, None, false, trusted),
            (&copy, Some(original), true, trusted),
            (&modified, Some("0".repeat(64)), false, false),
            (&modified, Some(format!("{digest}\n")), false, false),
            (&modified, Some(digest.clone()), true, false),
            (&modified, Some(format!("{digest}\nextra")), false, false),
        ] {
            if let Some(contents) = &receipt {
                std::fs::write(path.with_added_extension("sha256"), contents).unwrap();
            }
            let mut b = anchor_builder();
            // SAFETY: the Berkeley fixture's executable code is unchanged.
            if direct {
                unsafe { b.load_osdi_library(path)? };
            } else {
                unsafe { cache.attach(&mut b, path)? };
            }
            let d = b.node("d");
            let g = b.node("g");
            b.add_osdi_instance(
                "bsim4_ecl",
                &[],
                &[],
                &[("w".into(), 2e-6), ("l".into(), 1e-6)],
                &[d, g, GROUND, GROUND],
                27.,
            )?;
            let c = b.build()?;
            let w = c.workspace.lock().unwrap();
            let pool = w.native.as_ref().unwrap().pool.lock().unwrap();
            assert_eq!(
                matches!(pool.strict.as_slice(), [Some(_)]),
                expected,
                "{path:?} {receipt:?} direct={direct}"
            );
        }
        Ok(())
    }

    #[test]
    fn strict_bsim4_requires_clean_residual_and_bitwise_pins() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let p = b.node("p");
        b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let n = w.native.as_ref().unwrap();
        let pool = n.pool.lock().unwrap();
        assert!(pool.strict.is_empty());
        let arena = &pool.devices[0];
        let d = &n.devices[0];
        let mut stamp = zams_osdi::InstanceEvalOutput {
            scatter: arena.scatter(),
            f: &[-0.],
            q: &[1.],
            jr: &[3.],
            jq: &[4.],
            lim_rhs_resist: &[-0.],
            lim_rhs_react: &[0.],
            limited: false,
            bound_step: None,
        };
        let mut device = StrictDevice {
            tangent: None,
            entries: Arc::default(),
            charge_tol: DEFAULT_CHGTOL,
            rows: vec![0.; 3].into_boxed_slice(),
            reusable: true,
        };
        device.capture([0.].into_iter(), &stamp);
        assert!(device.reuse_newton_residual(d, &[0.]));
        assert!(!device.reuse_newton_residual(d, &[-0.]));
        assert!(!device.reuse_newton_residual(d, &[f64::from_bits(1)]));
        let out = device.output(arena);
        assert!(same_state(out.f, stamp.f) && same_state(out.q, stamp.q));
        assert!(out.jr.is_empty() && out.jq.is_empty());
        for (limited, lr, lq) in [
            (true, &[0.], &[0.]),
            (false, &[1.], &[0.]),
            (false, &[0.], &[1.]),
        ] {
            device.reusable = true;
            stamp.limited = limited;
            stamp.lim_rhs_resist = lr;
            stamp.lim_rhs_react = lq;
            device.capture([0.].into_iter(), &stamp);
            assert!(!device.reuse_newton_residual(d, &[0.]));
        }
        Ok(())
    }

    #[test]
    fn bypass_capture_preserves_signed_zeros_at_fixed_offsets() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let p = b.node("p");
        for _ in 0..2 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let n = w.native.as_ref().unwrap();
        let pool = n.pool.lock().unwrap();
        let mut cache = BypassCache::new(&c.core, &pool.devices);
        cache.values.fill(f64::NAN);
        let stamp = zams_osdi::InstanceEvalOutput {
            scatter: pool.devices[1].scatter(),
            f: &[-0.],
            q: &[1.],
            jr: &[-0., 3., 0., -0.],
            jq: &[4., -0., 0., 5.],
            lim_rhs_resist: &[0.],
            lim_rhs_react: &[0.],
            limited: false,
            bound_step: None,
        };
        let request = DeviceEvaluation {
            trial: None,
            latent: false,
            x: &[-0.],
            t: 0.,
            flags: 0,
            gmin: 0.,
            mode: EvalMode::SAMPLE,
            need_jacobian: true,
            tangent_source: TangentSource::Newton,
            affine_stamp: false,
            combined: None,
        };
        // Write the second device only. v, f, q, three scratch pairs worth
        // of rows, then JR, JQ and the folded stamp.
        let mut tangents = cache.prepare(None);
        tangents.take(1);
        tangents.capture(&n.devices[1], [0].into_iter(), &request, &stamp);
        let start = cache.slots[1].start;
        assert_eq!((start, cache.slots[1].end), (18, 36));
        let mut written = vec![(0, -0.), (1, -0.), (2, 1.)];
        written.extend((6..).zip([-0., 3., 0., -0., 4., -0., 0., 5.]));
        for (i, v) in cache.values.iter().enumerate() {
            match written.iter().find(|w| start + w.0 == i) {
                Some((_, expected)) => assert_eq!(v.to_bits(), f64::to_bits(*expected), "{i}"),
                None => assert!(v.is_nan(), "{i}"),
            }
        }
        Ok(())
    }

    #[test]
    fn probe_radius_excludes_access_and_body_but_predicts_their_currents() {
        // Tie drain to gate and source to bulk. The drain contact
        // now looks like d'-g, while the channel still has d'-s'.
        let mut scatter = zams_osdi::ScatterMap::default();
        scatter.node_mapping = vec![0, 0, 1, 1, 2, 3, 0, 0, 4, 5, 6];
        scatter.jacobian = vec![(2, 3), (2, 2), (2, 0), (3, 3), (3, 1), (4, 4), (4, 5)];
        let map = BerkeleyMap::mapping(&scatter);
        let mut anchor = ProbeAnchor::new(&map);
        let mut reference = None;
        let rows = [0, 1, 2, 3, 4, 5, 6];
        let tol = [1e-4, 1e-12, 1e-6];
        let k = 1e9;
        let mut dst = [0.; 7];
        for access in [0., 0.1, 1e3] {
            let jr = [1e-4, access, -access, access, -access, access, -access];
            let out = zams_osdi::InstanceEvalOutput {
                scatter: &scatter,
                f: &[0.; 7],
                q: &[0.; 7],
                jr: &jr,
                jq: &[1e-15; 7],
                lim_rhs_resist: &[0.; 7],
                lim_rhs_react: &[0.; 7],
                limited: false,
                bound_step: None,
            };
            anchor.stage(&rows, &[0.; 7], &out, k, None);
            let combined = jr.map(|g| g + k * 1e-15);
            let mut x = [0.; 7];
            x[0] = 1e-5;
            x[5] = 1e-5;
            assert!(anchor.predict(&rows, &x, &combined, tol, &mut dst));
            assert_eq!(*reference.get_or_insert(anchor.radius), anchor.radius);
            assert!((1e-5..=PROBE_CEILING).contains(&anchor.radius));
            assert_eq!(dst[2], combined[2] * x[0]);
            assert_eq!(dst[4], combined[6] * x[5]);
            x[0] = 2e-5;
            assert!(!anchor.predict(&rows, &x, &combined, tol, &mut dst));
        }
    }

    #[test]
    fn probe_ceiling_rejects_before_curvature_and_retires_misses() {
        let mut scatter = zams_osdi::ScatterMap::default();
        scatter.node_mapping = vec![0; 11];
        scatter.jacobian = vec![(0, 1)];
        let mut anchor = ProbeAnchor::new(&BerkeleyMap::mapping(&scatter));
        let tol = [1e-4, 1e-12, 1e-6];
        let mut dst = [0.; 2];
        for x in [[1e-4, 0.], [3e-5, -3e-5], [f64::NAN, 0.], [-0., 0.]] {
            anchor.radius = 0.;
            assert!(!anchor.predict(&[0, 1], &x, &[], tol, &mut dst));
            assert!(!anchor.predict(&[0, 1], &[0.; 2], &[], tol, &mut dst));
        }
    }

    #[test]
    fn taylor_bsim4_screens_region_curvature_and_unusable_stamps() {
        let mut map = zams_osdi::ScatterMap::default();
        map.node_mapping = vec![0, 1, 2, 3, 0, 2, 1, 1, 3, 3, 3];
        map.jacobian = vec![(0, 1); 62];
        map.jacobian[1] = (2, 1);
        let mut tangent = LocalTangent::default();
        let x0 = [0.4, 0.8, 0.2, 0.1];
        let mut state = [0.; 12];
        state[2] = 0.6;
        state[3] = 0.2;
        state[11] = 0.45;
        let mut stamp = zams_osdi::InstanceEvalOutput {
            scatter: &map,
            f: &[0.; 4],
            q: &[0.; 4],
            jr: &[0.; 62],
            jq: &[0.; 62],
            lim_rhs_resist: &[0.; 4],
            lim_rhs_react: &[0.; 4],
            limited: false,
            bound_step: None,
        };
        let policy = TangentPolicy {
            radius: sample_radius(true),
            abstol: 1e-12,
            k: 1.,
            reuse: true,
        };
        let entries = BerkeleyMap::mapping(&map);
        let capture = |a: &mut LocalTangent, out: &zams_osdi::InstanceEvalOutput<'_>, mx| {
            a.capture(
                &[0, 1, 2, 3],
                &x0,
                out,
                TangentPolicy {
                    radius: sample_radius(mx),
                    ..policy
                },
                DEFAULT_CHGTOL,
                &entries,
            );
        };
        let accepts = |a: &mut LocalTangent, dv| {
            let mut y = x0;
            y[1] += dv;
            a.predict(0..4, &y, &entries, &state, &mut [0.; 4], false)
        };
        capture(&mut tangent, &stamp, false);
        assert!(accepts(&mut tangent, 0.9e-6));
        assert!(!accepts(&mut tangent, 1.1e-6));
        assert!(tangent.predict(0..4, &x0, &entries, &state, &mut [0.; 4], true));
        let mut moved = x0;
        moved[1] = moved[1].next_up();
        assert!(!tangent.predict(0..4, &moved, &entries, &state, &mut [0.; 4], true));
        capture(&mut tangent, &stamp, true);
        assert!(accepts(&mut tangent, 49e-6));
        assert!(!accepts(&mut tangent, 51e-6));
        assert!(!accepts(&mut tangent, f64::NAN));
        let mut knee = state;
        knee[11] = 0.600001;
        assert!(!tangent.predict(
            0..4,
            &[0.4, 0.800002, 0.2, 0.1],
            &entries,
            &knee,
            &mut [0.; 4],
            false,
        ));
        let mut jr = [0.; 62];
        jr[0] = 1.;
        stamp.jr = &jr;
        capture(&mut tangent, &stamp, true);
        assert!(!accepts(&mut tangent, 1e-6));
        stamp.jr = &[0.; 62];
        let mut jq = [0.; 62];
        jq[..2].copy_from_slice(&[1e-7, -1e-7]);
        stamp.jq = &jq;
        capture(&mut tangent, &stamp, true);
        assert!(!accepts(&mut tangent, 1e-6));
        stamp.jq = &[1e-12; 62];
        capture(&mut tangent, &stamp, true);
        assert!(!tangent.valid);
        stamp.jq = &[0.; 62];
        stamp.limited = true;
        capture(&mut tangent, &stamp, true);
        assert!(!tangent.valid);
        stamp.limited = false;
        stamp.bound_step = Some(1.);
        capture(&mut tangent, &stamp, true);
        assert!(!tangent.valid);
        stamp.bound_step = None;
        stamp.jr = &[];
        capture(&mut tangent, &stamp, true);
        assert!(!tangent.valid);
    }

    #[test]
    fn issue_1354_resistive_pmos_feeds() -> Result<()> {
        let Some((path, _)) = bsim4_fixture() else {
            return Ok(());
        };
        let mut b = with_osdi_fixture(CircuitBuilder::new(), &path)?;
        let dd = b.node("dd");
        let input = b.node("in");
        b.voltage(dd, GROUND, Source::Dc(1.8));
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., 0.), (50e-12, 0.), (90e-12, 1.8)]),
        );
        let mut outputs = Vec::new();
        for _ in 0..100 {
            let local = b.private_node();
            let out = b.private_node();
            b.resistor(dd, local, 0.1);
            for (sign, source) in [(-1., local), (1., GROUND)] {
                b.add_osdi_instance(
                    "bsim4_ecl",
                    &[
                        ("type".into(), sign),
                        ("vth0".into(), sign * 0.5),
                        ("k1".into(), 0.53),
                        ("k2".into(), -0.0186),
                    ],
                    &[],
                    &[("l".into(), 160e-9), ("w".into(), 1.1e-6)],
                    &[out, input, source, source],
                    27.,
                )?;
            }
            b.capacitor(out, GROUND, 4e-15);
            outputs.push(out);
        }
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    osdi_workers,
                    initial_step: 1e-13,
                    max_step: 1e-11,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            assert!((sim.x[outputs[0].0] - 1.8).abs() < 5e-9);
            assert!(sim.circuit.rail_rows.is_none());
            let (first, _) = sim.step(3e-10)?;
            for out in &outputs {
                assert!((first.last[out.0] - 1.8).abs() < 5e-9);
            }
            assert!(sim.circuit.rail_rows.is_some());
            assert!(sim.circuit.start_transient(false)?.rail_rows.is_none());
            let mut falling = None;
            while sim.time < 3e-10 {
                let (step, _) = sim.step(3e-10)?;
                if falling.is_none() && step.last[outputs[0].0] < 0.9 {
                    falling = Some((step.start, step.end));
                }
            }
            let (start, end) = falling.expect("missing falling edge");
            assert!(start < 97e-12 && end > 95e-12);
            assert!(outputs.iter().all(|out| sim.x[out.0].abs() < 1e-6));
            Ok(sim.trajectory_digest().unwrap())
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    fn bsim4_anchor_builder(path: &Path) -> Result<CircuitBuilder> {
        with_osdi_fixture(anchor_builder(), path)
    }

    pub(super) fn with_osdi_fixture(mut b: CircuitBuilder, path: &Path) -> Result<CircuitBuilder> {
        // SAFETY: these tests use trusted Berkeley, PSP103, in-tree BSIM mock and analytic fixtures.
        unsafe { b.load_osdi_library(path)? };
        Ok(b)
    }

    #[test]
    fn psp103_saved_pin_currents_include_all_copies_once() -> Result<()> {
        let path = crate::osdi_dir::osdi_dir().join("osdi/psp103.osdi");
        if !path.is_file() {
            return Ok(());
        }
        let run = |threads| -> Result<_> {
            let mut bits = Vec::new();
            for (m, mult, vd) in [(1., 3., 1.), (3., 1., 1.), (6., 2., -0.5)] {
                let mut b = with_osdi_fixture(CircuitBuilder::new(), &path)?;
                let [d, g] = ["d", "g"].map(|name| b.node(name));
                let supply = b.voltage(d, GROUND, Source::Dc(vd));
                let gate = b.voltage(g, GROUND, Source::Dc(1.2));
                b.add_osdi_instance(
                    "psp103va",
                    &[
                        ("type".into(), 1.),
                        ("swigate".into(), 1.),
                        ("iginvlw".into(), 1e5),
                        ("swimpact".into(), 1.),
                    ],
                    &[],
                    &[
                        ("w".into(), 2e-6),
                        ("l".into(), 0.3e-6),
                        ("m".into(), m),
                        ("mult".into(), mult),
                    ],
                    &[d, g, GROUND, GROUND],
                    27.,
                )?;
                let c = b.build()?;
                c.set_osdi_workers(threads);
                let x = c.dc(0., &Backend::Auto)?;
                let names = ["id", "ig", "is", "ib", "ide", "ige", "ise", "ibe", "sdint"];
                let info = c.osdi_model_info(0).unwrap();
                for name in names {
                    assert!(info.opvars.iter().any(|o| o.name == name));
                }
                let sample = c.opvars_at(0, &x, 0., names)?.map(Option::unwrap);
                let [id, ig, is, ib, ide, ige, ise, ibe, sdint] = sample;
                let raw = c
                    .dc_opvars(0, &x, ["ide", "ige", "ise", "ibe"])?
                    .map(Option::unwrap);
                assert_eq!(raw, [ide, ige, ise, ibe]);
                assert_eq!(sdint < 0., vd < 0.);
                let (d, s) = if vd < 0. { (ise, ide) } else { (ide, ise) };
                assert_eq!([id, ig, is, ib], [d, ige, s, ibe].map(|i| i * m));
                assert!(ig != 0. && ib != 0.);
                assert!((ig + x[gate.0]).abs() < 1e-18);
                assert!((id + x[supply.0]).abs() < 2e-11, "{sample:?}");
                assert_eq!(c.mos_operating_point(0, &x)?.id, Some(ide * m));
                bits.extend(x.into_iter().chain(sample).map(f64::to_bits));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    // Run the same cells against the optional library here so the integration
    // tests need neither a native loader nor a bundled shared object.
    mod v0460 {
        use crate as zams_solve;
        include!("../tests/v0460_native_bsim4_soa.rs");

        #[test]
        fn live_bsim4_parity() -> Result<()> {
            let Some((path, _)) = super::bsim4_fixture() else {
                return Ok(());
            };
            let largest_error = |a: &[f64], b: &[f64]| {
                assert_eq!(a.len(), b.len());
                a.iter()
                    .zip(b)
                    .map(|(x, y)| (x - y).abs())
                    .fold(0., f64::max)
            };
            for sky in [false, true] {
                for kind in CELLS {
                    let loaded = || super::with_osdi_fixture(CircuitBuilder::new(), &path);
                    let live = cell(loaded()?, sky, kind)?;
                    assert!(live.osdi_model_info(0).is_some());
                    let mut b = loaded()?;
                    b.set_native_bsim4(true);
                    let native = cell(b, sky, kind)?;
                    assert!(native.osdi_model_info(0).is_none());
                    // Compare the entire linearization, including the private
                    // access and body rows, at identical terminal voltages.
                    let mut bias = live.dc(0., &Backend::Sparse)?;
                    bias[live.node("in").unwrap().0] = 0.9;
                    let (g, c) = live.ac_jacobians(0., &bias)?;
                    let (ng, nc) = native.ac_jacobians(0., &bias)?;
                    for i in 0..bias.len() {
                        for j in 0..bias.len() {
                            let dg = (g.get(i, j) - ng.get(i, j)).abs();
                            let dc = (c.get(i, j) - nc.get(i, j)).abs();
                            assert!(
                                dg <= 1e-12 && dc <= 1e-25,
                                "{kind:?} sky={sky} ({i},{j}) ΔG={dg:e} ΔC={dc:e}"
                            );
                        }
                    }
                    for preset in PRESETS {
                        let a = run(live.worker_clone()?, 1, preset, kind)?;
                        let b = run(native.worker_clone()?, 1, preset, kind)?;
                        let dc_ac = largest_error(&a.linear, &b.linear);
                        let volt = largest_error(&a.wave, &b.wave);
                        let ps = largest_error(&a.crossings, &b.crossings) * 1e12;
                        eprintln!("{kind:?} sky={sky} {preset:?} dc/ac={dc_ac:e} wave={volt:e} V edge={ps:e} ps");
                        assert!(dc_ac <= 1e-9 && volt <= 1e-9 && ps <= 1e-3);
                    }
                }
            }
            Ok(())
        }
    }

    #[test]
    fn bsim4_reduced_profile_counts_raw_lanes_once_across_passes() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let mut b = bsim4_anchor_builder(path)?;
        b.libraries.experimental_anchor = Some(false);
        let pins = ["d", "g", "s", "b"].map(|pin| b.node(pin));
        const COUNT: usize = REDUCED_CHUNK * 8 + 1;
        for _ in 0..COUNT {
            b.add_osdi_instance("bsim4_ecl", &[], &[], &[], &pins, 27.)?;
        }
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true; 4],
            &[Some(0), Some(1), Some(2), Some(3)],
            &[],
        );
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        n.set_workers(8);
        n.set_fast_residual(true);
        let pool = n.pool.clone();
        pool.lock().unwrap().bsim4_preset = abi::EVAL_BYPASS_AX;
        let mut scratch = ReducedScratch::default();
        let mut timings = crate::profiling::StageTimings::default();
        let mut run = |delta: f64, jacobian: bool| -> Result<_> {
            let mut jac = Matrix::new(4);
            let mut rhs = [0.; 4];
            plan.evaluate_and_stamp_reduced(
                &mut *n,
                &mut scratch,
                ReducedStep {
                    x: &[0.5, 1. + delta, 0., -0.125],
                    private: &[],
                    t: 1.,
                    mode: EvalMode::SAMPLE,
                    gmin: 1e-12,
                    k: 1e9,
                },
                jacobian.then_some(&mut jac),
                &mut rhs,
            )?;
            Ok(rhs.map(f64::to_bits))
        };
        run(0., true)?;
        run(1e-8, false)?;
        timings.measure(|| -> Result<()> {
            run(2e-8, false)?;
            run(3e-8, true)?;
            run(4e-8, false)?;
            Ok(())
        })?;
        let mut arenas = pool.lock().unwrap();
        assert!(arenas.transient_profile);
        let hits = arenas.take_bsim4_profile();
        assert_eq!(hits.jacobian, COUNT as u64);
        assert_eq!(hits.residual, (COUNT * 2) as u64);
        assert_eq!(arenas.take_bsim4_profile(), Bsim4Hits::default());
        Ok(())
    }

    #[test]
    fn bsim4_profile_splits_native_passes_and_consumes_each_interval_once() -> Result<()> {
        let Some(path) = batch_bsim4_fixture() else {
            return Ok(());
        };
        let mut b = bsim4_anchor_builder(path)?;
        let nodes = ["d", "g", "s", "b"].map(|pin| b.node(pin));
        let count = 12 * scatter::EVAL_DEVICES + 1;
        for _ in 0..count {
            b.add_osdi_instance("bsim4_ecl", &[], &[], &[], &nodes, 27.)?;
        }
        let mut arenas = Arenas::new(b.arenas);
        arenas.workers = 12;
        let run = |arenas: &mut Arenas, measured, jac, delta| {
            arenas.begin_bsim4_pass(jac, measured);
            OsdiArena::eval_mapped_batch_with_native(
                &mut arenas.devices,
                &[0.5, 1. + delta, 0., -0.125],
                std::iter::repeat_n(&[0, 1, 2, 3][..], count),
                0.,
                abi::ANALYSIS_TRAN | abi::EVAL_BYPASS_AX,
                1e-12,
                if jac {
                    MappedStamp::Newton
                } else {
                    MappedStamp::Residual
                },
                true,
                |_| {},
            )
            .map_err(native_error)
        };
        run(&mut arenas, false, true, 0.)?;
        run(&mut arenas, false, false, 1e-8)?;
        assert!(arenas.bsim4_lanes.is_none());
        run(&mut arenas, true, false, 2e-8)?;
        run(&mut arenas, true, false, 3e-8)?;
        assert_eq!(arenas.bsim4_hits, Bsim4Hits::default());
        run(&mut arenas, true, true, 4e-8)?;
        let count = count as u64;
        assert_eq!(arenas.bsim4_hits.residual, 2 * count);
        let hits = arenas.take_bsim4_profile();
        assert_eq!((hits.residual, hits.jacobian), (2 * count, count));
        assert_eq!(arenas.take_bsim4_profile(), Bsim4Hits::default());
        Ok(())
    }

    #[test]
    fn taylor_bsim4_private_full_stamp_and_sample_keep_x0() -> Result<()> {
        let Some((path, true)) = bsim4_fixture() else {
            return Ok(());
        };
        let mut b = bsim4_anchor_builder(&path)?;
        let d = b.node("d");
        let g = b.node("g");
        let count = 8 * REDUCED_CHUNK + 1;
        let mut interiors = Vec::new();
        for _ in 0..count {
            let s = b.private_node();
            interiors.push([s.0]);
            b.add_osdi_instance(
                "bsim4_ecl",
                &[],
                &[],
                &[("w".into(), 2e-6), ("l".into(), 1e-6)],
                &[d, g, s, GROUND],
                27.,
            )?;
        }
        let c = b.build()?;
        let blocks = interiors
            .iter()
            .map(|interior| {
                Some(PrivateDeviceBlock {
                    interior,
                    boundary: &[0, 1],
                })
            })
            .collect::<Vec<_>>();
        let mut red = vec![None; count + 2];
        red[..2].copy_from_slice(&[Some(1), Some(0)]);
        let kept = red.iter().map(Option::is_some).collect::<Vec<_>>();
        let plan = ReducedDevicePlan::build(&c.core, &kept, &red, &blocks);
        assert!(plan.eligible_for_reduced_newton);
        let mut reference = None;
        for workers in [1, 12, 20] {
            let c = c.worker_clone()?;
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            n.set_workers(workers);
            n.set_fast_residual(true);
            let mut scratch = ReducedScratch {
                probe_tolerances: Some(c.core.tolerances),
                ..Default::default()
            };
            let stamp = |n: &mut Native, s: &mut ReducedScratch, v: f64, jac: bool| {
                let private = (0..count)
                    .map(|_| {
                        Some(PrivateStep {
                            x: std::slice::from_ref(&v),
                            g_ii: &[1.],
                            c_ii: &[0.],
                            sources: &[0.],
                        })
                    })
                    .collect::<Vec<_>>();
                let mut rhs = [0.; 2];
                let mut m = Matrix::new(2);
                plan.evaluate_and_stamp_reduced(
                    n,
                    s,
                    ReducedStep {
                        x: &[0.75, 0.31],
                        private: &private,
                        t: 1.,
                        k: 1e9,
                        gmin: c.core.gmin,
                        mode: EvalMode {
                            limit: true,
                            ..EvalMode::SAMPLE
                        },
                    },
                    jac.then_some(&mut m),
                    &mut rhs,
                )?;
                Ok::<_, crate::api::AmsError>(rhs.map(f64::to_bits))
            };
            let mut timings = crate::profiling::StageTimings::default();
            let mut trace = vec![];
            timings.measure(|| -> Result<()> {
                trace.extend(stamp(n, &mut scratch, 0.01, true)?);
                let epoch = || n.pool.lock().unwrap().devices[0].snapshot_states().epoch();
                let initial = epoch();
                trace.extend(stamp(n, &mut scratch, 0.01, true)?);
                assert_eq!(
                    scratch.outputs[0].cache.as_ref().unwrap().reuse,
                    Reuse::MatrixAndRhs
                );
                trace.extend(stamp(n, &mut scratch, 0.01 + 1e-9, true)?);
                assert_eq!(
                    scratch.outputs[0].cache.as_ref().unwrap().reuse,
                    Reuse::Matrix
                );
                trace.extend(stamp(n, &mut scratch, 0.01 + 2e-9, false)?);
                assert_eq!(scratch.probe_anchor_hits, count as u64);
                let mut y = vec![0.01 + 3e-9; count + 2];
                y[..2].copy_from_slice(&[0.31, 0.75]);
                n.eval(1., &y, EvalMode::SAMPLE, c.core.gmin, false)?;
                let arenas = n.pool.lock().unwrap();
                assert_eq!(arenas.devices[0].snapshot_states().epoch(), initial);
                let tangent = arenas.strict[0].as_ref().unwrap().tangent.as_ref().unwrap();
                assert_eq!(tangent.x0[2], 0.01);
                let map = arenas.devices[0].scatter();
                let jr = &tangent.split[..62];
                assert_eq!(tangent.split.len(), 2 * 62);
                for col in 0..3 {
                    let sum = map
                        .jacobian
                        .iter()
                        .enumerate()
                        .filter(|(_, (_, c))| *c == col)
                        .map(|(j, _)| tangent.closed_charge(j, col as usize))
                        .sum::<f64>();
                    assert_eq!(sum, 0.);
                }
                let mut expected = [tangent.f0[2], tangent.q0[2]];
                for j in map
                    .active_jacobian_indices()
                    .filter(|&j| map.jacobian[j] == (2, 2))
                {
                    expected[0] += jr[j] * (y[2] - 0.01);
                    expected[1] += tangent.closed_charge(j, 2) * (y[2] - 0.01);
                }
                assert_eq!([n.f[2], n.q[2]], expected);
                trace.extend(n.f.iter().chain(&n.q).map(|v| v.to_bits()));
                drop(arenas);
                stamp(n, &mut scratch, 0.01, true)?;
                let pool = n.pool.clone();
                let mut arenas = pool.lock().unwrap();
                // Mix native misses, displaced hits and stationary lanes
                // across batch boundaries, including the partial final tile.
                for (i, v) in y[2..].iter_mut().enumerate() {
                    match i % 3 {
                        1 => *v += 1e-3,
                        2 => *v = 0.01,
                        _ => {}
                    }
                }
                let epochs = arenas
                    .devices
                    .iter()
                    .map(|a| a.snapshot_states().epoch())
                    .collect::<Vec<_>>();
                n.eval_locked(1., &y, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
                assert!(arenas.tangent_at.is_none());
                for (i, a) in arenas.devices.iter().enumerate() {
                    assert_eq!(a.snapshot_states().epoch() == epochs[i], i % 3 != 1);
                }
                trace.extend(
                    n.f.iter()
                        .chain(&n.q)
                        .chain(&n.current_scale)
                        .chain(&n.local_charge)
                        .map(|v| v.to_bits()),
                );
                assert!(n.displaced.is_empty());
                assert!(!n.refreshed_displaced);
                assert_eq!([n.f[2], n.q[2]], expected);
                assert_eq!(n.local_charge[2].to_bits(), expected[1].to_bits());
                let states = arenas.devices[0].state_slice().to_vec();
                drop(arenas);

                // A failed balance returns to Newton without advancing the
                // stage. Even the stationary lanes must get a native SAMPLE.
                stamp(n, &mut scratch, 0.01, true)?;
                let mut arenas = pool.lock().unwrap();
                let before: Vec<_> = arenas
                    .devices
                    .iter()
                    .map(|a| a.snapshot_states().epoch())
                    .collect();
                n.eval_locked(1., &y, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
                for (a, epoch) in arenas.devices.iter().zip(before) {
                    assert!(a.snapshot_states().epoch() > epoch);
                }
                assert!(!same_limiter_states(
                    &states,
                    arenas.devices[0].state_slice()
                ));
                Ok(())
            })?;
            assert_eq!(
                *n.bypass_profile.lock().unwrap(),
                Some(((count + count.div_ceil(3)) as u64, 2 * count as u64))
            );
            assert_eq!(reference.get_or_insert_with(|| trace.clone()), &trace);
        }
        Ok(())
    }

    #[test]
    fn mx_displaced_limiter_checkpoint_replays_each_lane_zero_ulp() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(false);
        let [pin, fixed, out] = ["pin", "fixed", "out"].map(|name| b.node(name));
        let h = 2f64.powi(-32);
        let stop = 12. * h;
        b.voltage(pin, GROUND, Source::Pwl(vec![(0., 0.), (stop, 12e-6)]));
        b.voltage(fixed, GROUND, Source::Dc(0.1));
        b.resistor(pin, out, 1e3);
        b.capacitor(out, GROUND, 1e-13);
        for pins in [[pin, GROUND], [fixed, GROUND], [GROUND, pin]] {
            b.add_osdi_instance("limiter", &[], &[], &[], &pins, 27.)?;
        }
        let c = b.build()?;
        let mut reference = None;
        for workers in [1, 12, 20] {
            let config = Config {
                method: crate::Method::Gear2,
                initial_step: h,
                max_step: h,
                adaptive: false,
                reduced_newton: true,
                osdi_workers: workers,
                tral: Some(TralConfig {
                    rho_v: crate::tral::MX_RADIUS,
                    ..Default::default()
                }),
                ..Default::default()
            };
            let mut warm = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
            // Landing on the stop would force a TRAL sync and hide the bug.
            while warm.time < 4. * h {
                warm.step(stop)?;
            }
            assert!(warm.circuit.newton_timing().condensed_rows > 0);
            assert!(warm.tral_stats().latent_hits > 0);
            assert!(warm.active_tral_rows().is_empty());
            let bias = warm.voltage(pin);
            assert!(bias > 0.);
            assert_eq!(
                warm.accepted_osdi_states(0).unwrap()[0].to_bits(),
                bias.to_bits()
            );
            assert_eq!(
                warm.accepted_osdi_states(2).unwrap()[0].to_bits(),
                (-bias).to_bits()
            );
            let mut bytes = vec![];
            warm.save_analog(&mut bytes)?;
            let (mut cold, _) =
                Simulator::from_analog_checkpoint(c.worker_clone()?, config, true, &bytes[..])?;
            let trace = |sim: &mut Simulator| -> Result<_> {
                let mut bits = Vec::new();
                loop {
                    bits.extend(
                        sim.x
                            .iter()
                            .chain(sim.accepted_charge())
                            .chain(sim.accepted_qdot())
                            .map(|v| v.to_bits()),
                    );
                    for i in 0..3 {
                        bits.extend(
                            sim.accepted_osdi_states(i)
                                .unwrap()
                                .iter()
                                .map(|v| v.to_bits()),
                        );
                    }
                    if sim.time >= stop {
                        break;
                    }
                    sim.step(stop)?;
                }
                Ok((bits, sim.trajectory_hash))
            };
            let expected = trace(&mut warm)?;
            assert_eq!(trace(&mut cold)?, expected);
            assert_eq!(reference.get_or_insert_with(|| expected.clone()), &expected);
        }
        Ok(())
    }

    #[test]
    fn bsim4_reduced_rail_restart_zero_ulp() -> Result<()> {
        use crate::Method::{BackwardEuler, Gear2, TrBdf2};
        let Some((path, true)) = bsim4_fixture() else {
            return Ok(());
        };
        for anchors in [false, true] {
            for (cells, method, weak_gate) in [
                (255, Gear2, false),
                (256, Gear2, false),
                (300, Gear2, false),
                (256, Gear2, true),
                (256, TrBdf2, false),
                (256, BackwardEuler, false),
            ] {
                let mut b = bsim4_anchor_builder(&path)?;
                b.libraries.experimental_anchor = Some(anchors);
                decomposition_tests::check_rail_restart(b, cells, method, weak_gate, |b, d, g| {
                    b.add_osdi_instance(
                        "bsim4_ecl",
                        &[],
                        &[],
                        &[("w".into(), 2e-6), ("l".into(), 1e-6)],
                        &[d, g, GROUND, GROUND],
                        27.,
                    )?;
                    Ok(())
                })?;
            }
        }
        Ok(())
    }

    #[test]
    fn taylor_bsim4_checkpoint_warm_cold_bits() -> Result<()> {
        let Some((path, true)) = bsim4_fixture() else {
            return Ok(());
        };
        let mut b = anchor_builder();
        // SAFETY: the pinned Berkeley fixture implements the OSDI descriptor.
        unsafe { b.load_osdi_library(&path)? };
        let [d, g, mid] = ["d", "g", "mid"].map(|name| b.node(name));
        let h = 2f64.powi(-32);
        b.voltage(g, GROUND, Source::Pwl(vec![(0., 0.75), (8. * h, 0.750001)]));
        b.resistor(g, mid, 100.);
        b.resistor(mid, d, 100.);
        b.capacitor(mid, GROUND, 1e-12);
        b.add_osdi_instance(
            "bsim4_ecl",
            &[],
            &[],
            &[("w".into(), 2e-6), ("l".into(), 1e-6)],
            &[d, g, GROUND, GROUND],
            27.,
        )?;
        let c = b.build()?;
        for mx in [false, true] {
            let config = Config {
                method: crate::Method::Gear2,
                initial_step: h,
                max_step: h,
                adaptive: false,
                reduced_newton: true,
                chord_depth: 3,
                tral: mx.then_some(TralConfig {
                    rho_v: crate::tral::MX_RADIUS,
                    ..Default::default()
                }),
                ..Default::default()
            };
            let mut warm = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
            let mut timings = crate::profiling::StageTimings::default();
            timings.measure(|| warm.advance(3. * h))?;
            assert!(warm.circuit.newton_timing().condensed_rows > 0);
            let mark = warm.snapshot()?;
            let mut bytes = vec![];
            warm.save_analog(&mut bytes)?;
            let (mut cold, _) =
                Simulator::from_analog_checkpoint(c.worker_clone()?, config, true, &bytes[..])?;
            let advance = |sim: &mut Simulator| -> Result<_> {
                sim.advance(7. * h)?;
                let bits = sim
                    .x
                    .iter()
                    .chain(sim.accepted_charge())
                    .chain(sim.accepted_qdot())
                    .chain(sim.accepted_osdi_states(0).unwrap())
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>();
                Ok((bits, sim.trajectory_hash))
            };
            let expected = advance(&mut warm)?;
            assert_eq!(advance(&mut cold)?, expected);
            warm.restore(&mark)?;
            assert_eq!(advance(&mut warm)?, expected);
        }
        Ok(())
    }

    #[test]
    fn reduced_bsim4_partial_probe_replays_only_stationary_lanes_zero_ulp() -> Result<()> {
        let Some((path, true)) = bsim4_fixture() else {
            return Ok(());
        };
        const COUNT: usize = 606;
        const DRIFT: usize = REDUCED_CHUNK - 1;
        const MISS: usize = COUNT - 1;
        let mut b = bsim4_anchor_builder(&path)?;
        let [d, g, miss, drift] = ["d", "g", "miss", "drift"].map(|pin| b.node(pin));
        for i in 0..COUNT {
            let gate = match i {
                DRIFT => drift,
                MISS => miss,
                _ => g,
            };
            b.add_osdi_instance("bsim4_ecl", &[], &[], &[], &[d, gate, GROUND, GROUND], 27.)?;
        }
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true; 4],
            &[Some(0), Some(1), Some(2), Some(3)],
            &[],
        );
        let run = |workers, tral, reuse: bool| -> Result<_> {
            let c = c.worker_clone()?;
            let mut w = c.workspace.lock().unwrap();
            let n: &mut Native = w.native.as_mut().unwrap();
            n.set_workers(workers);
            n.set_fast_residual(true);
            if tral {
                n.begin_trial(Default::default(), None, 1., false);
            }
            let pool = n.pool.clone();
            let mut scratch = ReducedScratch {
                probe_tolerances: Some(c.core.tolerances),
                ..Default::default()
            };
            let base = [0.31, 0.75, 0.75, 0.75];
            let step = ReducedStep {
                x: &base,
                private: &[],
                t: 1.,
                mode: EvalMode {
                    limit: true,
                    ..EvalMode::SAMPLE
                },
                gmin: c.core.gmin,
                k: 1e9,
            };
            let mut trace = reduced_bits(&plan, &mut *n, &mut scratch, ReducedStep { ..step })?;
            // First reject a probe and retry Newton. Then accept a probe
            // and SAMPLE. The tail misses and one hit moves within radius.
            for retry in [true, false] {
                let mut x = base;
                if retry {
                    x[drift.0] += 1e-9;
                }
                let mut probe = x;
                probe[miss.0] += 3e-3;
                let mut rhs = [0.; 4];
                plan.evaluate_and_stamp_reduced(
                    &mut *n,
                    &mut scratch,
                    ReducedStep { x: &probe, ..step },
                    None,
                    &mut rhs,
                )?;
                trace.extend(rhs.map(f64::to_bits));
                assert_eq!(scratch.probe_anchor_hits, COUNT as u64 - 1);
                assert_eq!(scratch.probe_anchor_misses, 1);
                if !reuse {
                    n.clear_endpoint();
                }
                if retry {
                    scratch.restore_probe(n)?;
                }
                let before = pool
                    .lock()
                    .unwrap()
                    .devices
                    .iter()
                    .map(|a| a.snapshot_states().epoch())
                    .collect::<Vec<_>>();
                if retry {
                    trace.extend(reduced_bits(
                        &plan,
                        &mut *n,
                        &mut scratch,
                        ReducedStep { x: &x, ..step },
                    )?);
                } else {
                    n.eval(1., &x, EvalMode::SAMPLE, c.core.gmin, false)?;
                    trace.extend(
                        n.f.iter()
                            .chain(&n.q)
                            .chain(&n.current_scale)
                            .chain(&n.local_charge)
                            .map(|v| v.to_bits()),
                    );
                }
                let arenas = pool.lock().unwrap();
                for (i, (arena, epoch)) in arenas.devices.iter().zip(before).enumerate() {
                    assert_eq!(
                        arena.snapshot_states().epoch() == epoch,
                        reuse && i != DRIFT && i != MISS,
                        "lane {i}, retry={retry}"
                    );
                    trace.extend(arena.state_slice().iter().map(|v| v.to_bits()));
                }
            }
            Ok(trace)
        };
        for tral in [false, true] {
            let native = run(1, tral, false)?;
            for workers in [1, 2, 4, 8, 12, 16, 20, 32] {
                assert_eq!(run(workers, tral, true)?, native, "{workers}T, tral={tral}");
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_bsim4_frozen_sample_keeps_only_in_radius_probe_survivors() -> Result<()> {
        let Some((path, true)) = bsim4_fixture() else {
            return Ok(());
        };
        // Exercise scalar scatter and a colored bank with a partial last tile.
        for count in [8usize, 606] {
            let mut b = bsim4_anchor_builder(&path)?;
            let [d, quiet, switch, far] = ["d", "quiet", "switch", "far"].map(|p| b.node(p));
            for i in 0..count {
                let gate = if i.is_multiple_of(8) {
                    switch
                } else if i == count - 1 {
                    far
                } else {
                    quiet
                };
                b.add_osdi_instance("bsim4_ecl", &[], &[], &[], &[d, gate, GROUND, GROUND], 27.)?;
            }
            let mut c = b.build()?;
            c.set_adapter_mode(zams_api::AdapterMode::Ax)?;
            let plan = ReducedDevicePlan::build(
                &c.core,
                &[true; 4],
                &[Some(0), Some(1), Some(2), Some(3)],
                &[],
            );
            let mut reference = None;
            for workers in [1, 4, 8, 20] {
                let c = c.worker_clone()?;
                let mut w = c.workspace.lock().unwrap();
                let n: &mut Native = w.native.as_mut().unwrap();
                n.set_workers(workers);
                n.set_fast_residual(true);
                let mut scratch = ReducedScratch {
                    probe_tolerances: Some(c.core.tolerances),
                    ..Default::default()
                };
                let base = [0.31, 0.75, 0.75, 0.75];
                let step = ReducedStep {
                    x: &base,
                    private: &[],
                    t: 1.,
                    k: 1e9,
                    gmin: c.core.gmin,
                    mode: EvalMode {
                        limit: true,
                        ..EvalMode::SAMPLE
                    },
                };
                reduced_bits(&plan, &mut *n, &mut scratch, ReducedStep { ..step })?;
                // A miss must stay retired even if the voltage returns to x0.
                for swing in [3e-3, 0.] {
                    let mut probe = base;
                    probe[switch.0] += swing;
                    probe[quiet.0] += 2e-8;
                    plan.evaluate_and_stamp_reduced(
                        &mut *n,
                        &mut scratch,
                        ReducedStep { x: &probe, ..step },
                        None,
                        &mut [0.; 4],
                    )?;
                    assert_eq!(scratch.probe_anchor_misses, count.div_ceil(8) as u64);
                }
                let pool = n.pool.clone();
                let mut arenas = pool.lock().unwrap();
                let rollback = arenas.native_snapshot();
                let mut y = base;
                y[quiet.0] += 1e-8;
                y[far.0] += 1.01e-6;
                let sample = |n: &mut Native, a: &mut Arenas| {
                    n.eval_locked(step.t, &y, EvalMode::SAMPLE, step.gmin, false, a)
                };
                crate::profiling::StageTimings::default().measure(|| sample(n, &mut arenas))?;
                let expected = count - count.div_ceil(8) - 1;
                assert_eq!(
                    *n.bypass_profile.lock().unwrap(),
                    Some((expected as u64, 0))
                );
                assert!(arenas.tangent_at.is_none());
                assert_eq!(arenas.taylor_sample_stage, Some(arenas.stage.get()));
                let mut trace =
                    n.f.iter()
                        .chain(&n.q)
                        .chain(&n.current_scale)
                        .chain(&n.local_charge)
                        .map(|v| v.to_bits())
                        .collect::<Vec<_>>();
                for (i, image) in rollback.iter() {
                    let arena = &arenas.devices[*i];
                    let hit = !i.is_multiple_of(8) && *i != count - 1;
                    assert_eq!(arena.snapshot_states().epoch() == image.epoch(), hit);
                    trace.extend(arena.state_slice().iter().map(|v| v.to_bits()));
                }
                assert_eq!(reference.get_or_insert_with(|| trace.clone()), &trace);

                // Reject the endpoint and recompute from identical limiter inputs.
                // Check both the charge and its contribution to the KCL residual.
                let (f, q) = (n.f.clone(), n.q.clone());
                arenas.restore(&rollback)?;
                sample(n, &mut arenas)?;
                for (i, image) in rollback.iter() {
                    assert_ne!(arenas.devices[*i].snapshot_states().epoch(), image.epoch());
                }
                for i in 0..y.len() {
                    let dq = q[i] - n.q[i];
                    assert!(dq.abs() <= DEFAULT_CHGTOL);
                    assert!((f[i] - n.f[i] + step.k * dq).abs() <= c.core.tolerances[1]);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_bsim4_probe_packs_misses_and_keeps_the_full_anchor() -> Result<()> {
        let Some((path, true)) = bsim4_fixture() else {
            return Ok(());
        };
        let mut b = anchor_builder();
        // SAFETY: the pinned Berkeley fixture implements the OSDI descriptor.
        unsafe { b.load_osdi_library(&path)? };
        let [d, g, moving] = ["d", "g", "moving"].map(|name| b.node(name));
        let count = 2 * REDUCED_CHUNK + 1;
        for j in 0..count {
            b.add_osdi_instance(
                "bsim4_ecl",
                &[],
                &[],
                &[("w".into(), 2e-6), ("l".into(), 1e-6)],
                &[d, if j % 3 == 1 { moving } else { g }, GROUND, GROUND],
                27.,
            )?;
        }
        let passive = b.node("passive");
        for node in [d, g, moving, passive] {
            b.resistor(node, GROUND, 1.);
        }
        let c = b.build()?;
        // The toolchain receipt is independent of the library content
        // fingerprint. A mixed bank must bind the actual eligible lanes.
        let hash = || {
            let mut params = crate::fingerprint::Digest::new();
            c.hash_probe_eligibility(&mut params);
            params.0
        };
        let pool = c
            .workspace
            .lock()
            .unwrap()
            .native
            .as_ref()
            .unwrap()
            .pool
            .clone();
        let all = hash();
        let first = pool.lock().unwrap().strict[0].take();
        let mixed = hash();
        assert_ne!(mixed, all);
        pool.lock().unwrap().strict[0] = first;
        assert_eq!(hash(), all);
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true, true, true, false],
            &[Some(1), Some(2), Some(0), None],
            &[],
        );
        let mut reference = None;
        for workers in [1, 12, 20] {
            let c = c.worker_clone()?;
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            n.set_workers(workers);
            n.begin_trial(
                TralConfig {
                    rho_v: crate::tral::MX_RADIUS,
                    ..Default::default()
                },
                None,
                1.,
                false,
            );
            let mut scratch = ReducedScratch {
                probe_tolerances: Some(c.core.tolerances),
                ..Default::default()
            };
            let mut jac = Matrix::new(3);
            let k = 1e9;
            let base = [0.75, 0.31, 0.75];
            let stamp = |n: &mut Native, s: &mut ReducedScratch, x: &[f64], jac, t| {
                let mut rhs = [0.; 3];
                plan.evaluate_and_stamp_reduced(
                    n,
                    s,
                    ReducedStep {
                        x,
                        private: &[],
                        t,
                        k,
                        gmin: c.core.gmin,
                        mode: EvalMode {
                            limit: true,
                            ..EvalMode::SAMPLE
                        },
                    },
                    jac,
                    &mut rhs,
                )
                .map(|_| rhs)
            };
            let epochs = |n: &Native| {
                n.pool
                    .lock()
                    .unwrap()
                    .devices
                    .iter()
                    .map(|a| a.snapshot_states().epoch())
                    .collect::<Vec<_>>()
            };
            stamp(n, &mut scratch, &base, Some(&mut jac), 1.)?;
            assert!(n.can_probe_reduced(&scratch));
            let start = epochs(n);
            let mut trace = Vec::new();
            assert_eq!(
                scratch.physical.devices[0].probe.as_ref().unwrap().radius,
                0.
            );
            for dv in [1e-7, -2e-7] {
                let x = [base[0] + 3e-3, base[1], base[2] + dv];
                let rhs = stamp(n, &mut scratch, &x, None, 1.)?;
                trace.extend(rhs.map(f64::to_bits));
                let now = epochs(n);
                for j in 0..count {
                    assert_eq!(now[j] == start[j], j % 3 != 1);
                }
                assert_eq!(scratch.probe_anchor_hits, (count - count / 3) as u64);
                assert_eq!(scratch.probe_anchor_misses, (count / 3) as u64);
                for j in 0..count {
                    let batch = &scratch.probe_history[j / REDUCED_CHUNK];
                    assert_eq!(batch.images[j % REDUCED_CHUNK].is_some(), j % 3 == 1);
                }
                scratch.restore_probe(n)?;
                assert_eq!(epochs(n), start);
                let anchor = scratch.physical.devices[0].probe.as_ref().unwrap();
                assert!((2e-7..=PROBE_CEILING).contains(&anchor.radius));
                assert_eq!(anchor.rows[1][0], base[2]);
                let slopes = &scratch.physical.devices[0];
                let mut expected = anchor.rows[..2]
                    .iter()
                    .map(|row| row[1])
                    .collect::<Vec<_>>();
                let arenas = n.pool.lock().unwrap();
                let scatter = arenas.devices[0].scatter();
                for j in scatter.active_jacobian_indices() {
                    let (r, col) = scatter.jacobian[j];
                    let change =
                        x[plan.binding(0)[col as usize] as usize] - anchor.rows[col as usize][0];
                    expected[r as usize] += slopes.combined[j] * change;
                }
                assert_eq!(n.devices[0].local, expected);
            }
            let stats = n.tral_arena_stats();
            assert_eq!(stats[0].latent_hits, 2);
            assert_eq!(stats[1].latent_hits, 0);
            let before = epochs(n);
            stamp(n, &mut scratch, &base, None, 2.)?;
            assert!(epochs(n).iter().zip(before).all(|(&a, b)| a > b));
            assert_eq!(reference.get_or_insert_with(|| trace.clone()), &trace);
        }
        // No latent devices at trial entry. The moving lane misses the
        // residual probe, then hits Taylor at the expanded endpoint.
        let mut reference = None;
        for workers in [1, 12, 20] {
            let mut c = c.worker_clone()?;
            c.reduced_newton = true;
            c.chord_depth = 3;
            c.set_osdi_workers(workers);
            c.configure_tral(Some(TralConfig {
                rho_v: crate::tral::MX_RADIUS,
                ..Default::default()
            }));
            c.begin_tral(None, 1., false);
            let mut timings = crate::profiling::StageTimings::default();
            let (y, report) = timings
                .measure(|| c.reduced_stage(1., &[0.; 4], 1., &[0., 0., 3e-3, 0.]))?
                .unwrap();
            {
                let w = c.workspace.lock().unwrap();
                let profile = w.reduced_profile.as_ref().unwrap();
                assert!(profile.probe_anchor_hits > 0 && profile.probe_anchor_misses > 0);
            }
            let stats = c.tral_arena_stats();
            assert!(stats[0].latent_hits > 0 && stats[0].active_evals >= 2);
            assert_eq!(stats[1].latent_hits, 1);
            let image = c.finish_tral().unwrap();
            assert!(image.anchors[1].is_none());
            assert!(image.limiter_biases.iter().any(|(i, _)| *i == 1));
            let decoded = TralImage::unpack(&c, &image.pack())?;
            assert_eq!(decoded.limiter_biases, image.limiter_biases);
            let balance = report.balance.unwrap();
            let bits = y
                .iter()
                .chain(&balance.flow)
                .chain(&balance.builtin_charge)
                .map(|v| v.to_bits())
                .collect::<Vec<_>>();
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
        Ok(())
    }

    #[test]
    fn strict_bsim4_reduced_and_locked_replay_zero_ulp() -> Result<()> {
        let Some((path, trusted)) = bsim4_fixture() else {
            return Ok(());
        };
        let newton = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        for count in [1, 4 * REDUCED_CHUNK + 1] {
            let mut b = anchor_builder();
            // SAFETY: the offline Berkeley fixture implements the OSDI descriptor.
            unsafe { b.load_osdi_library(&path)? };
            let d = b.node("d");
            let g = b.node("g");
            for _ in 0..count {
                b.add_osdi_instance(
                    "bsim4_ecl",
                    &[],
                    &[],
                    &[("w".into(), 2e-6), ("l".into(), 1e-6)],
                    &[d, g, GROUND, GROUND],
                    27.,
                )?;
            }
            let c = b.build()?;
            let plan = ReducedDevicePlan::build(&c.core, &[true; 2], &[Some(1), Some(0)], &[]);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            n.set_workers(4);
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            if !trusted {
                assert!(arenas.strict.is_empty());
                continue;
            }
            assert_eq!(arenas.strict.len(), count);
            assert!(n.arena_stats.is_empty());
            let gmin = c.core.gmin;
            let x = [0.31, 0.75];
            let red = [x[1], x[0]];
            let mut scratch = ReducedScratch::default();
            let mut reduced = |a: &mut Arenas, k| {
                reduced_bits(
                    &plan,
                    a,
                    &mut scratch,
                    ReducedStep {
                        x: &red,
                        private: &[],
                        t: 1.,
                        k,
                        gmin,
                        mode: newton,
                    },
                )
            };
            let bits = |n: &Native, a: &Arenas| {
                n.f.iter()
                    .chain(&n.q)
                    .chain(&n.lr)
                    .chain(&n.lq)
                    .chain(&n.local_charge)
                    .chain(&n.current_scale)
                    .chain(a.devices.iter().flat_map(OsdiArena::state_slice))
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>()
            };
            let epoch = |a: &Arenas| a.devices[0].snapshot_states().epoch();
            let initial = arenas.snapshots();
            arenas.workers = 1;
            let first = reduced(&mut arenas, 1e9)?;
            arenas.workers = 4;
            let loaded = epoch(&arenas);
            arenas.restore(&initial)?;
            assert_eq!(first, reduced(&mut arenas, 1e9)?);
            // Newton always reloads the derivatives.
            assert!(epoch(&arenas) > loaded);
            // Prime stationary inputs. The full and reduced views have
            // opposite row numbering, but the local key must be identical.
            n.eval_locked(0., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            n.eval_locked(1., &x, newton, gmin, true, &mut arenas)?;
            assert!(!n.limited && !n.has_limit_correction());
            let stationary = epoch(&arenas);
            n.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert_eq!(epoch(&arenas), stationary);
            let endpoint = bits(n, &arenas);
            let refolded = reduced(&mut arenas, 2e9)?;
            let loaded = epoch(&arenas);
            assert!(loaded > stationary);
            n.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert_eq!(epoch(&arenas), loaded);
            assert_eq!(bits(n, &arenas), endpoint);
            assert!(arenas.newton_at.is_none());
            assert_eq!(n.tral_stats.latent_hits, 2 * count as u64);
            assert!(n.tral_arena_stats().iter().all(|s| s.latent_hits == 2));
            let strict = std::mem::take(&mut arenas.strict);
            assert_eq!(refolded, reduced(&mut arenas, 2e9)?);
            n.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert_eq!(bits(n, &arenas), endpoint);
            assert!(epoch(&arenas) > loaded);

            // Disturb just the first local pin in the saved witness.
            // All other lanes, including a partial last batch, still hit.
            arenas.strict = strict;
            assert_eq!(refolded, reduced(&mut arenas, 2e9)?);
            arenas.strict[0].as_mut().unwrap().rows[0] = x[0].next_up();
            let old = epoch(&arenas);
            let before = n.tral_stats;
            n.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert!(epoch(&arenas) > old);
            assert_eq!(bits(n, &arenas), endpoint);
            assert_eq!(n.tral_stats.active_evals - before.active_evals, 1);
            assert_eq!(
                n.tral_stats.latent_hits - before.latent_hits,
                count as u64 - 1
            );
            let stats = n.tral_arena_stats();
            assert_eq!(stats[0].latent_hits, 2);
            assert!(stats[1..].iter().all(|s| s.latent_hits == 3));
            assert_eq!(
                stats.iter().map(|s| s.active_evals).sum::<u64>(),
                n.tral_stats.active_evals
            );
            assert_eq!(refolded, reduced(&mut arenas, 2e9)?);
            // A probe can touch limiter state without changing generation.
            n.clear_endpoint();
            let old = epoch(&arenas);
            n.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert!(epoch(&arenas) > old);
            for (t, y, g) in [
                (1_f64.next_up(), x, gmin),
                (1., x, gmin.next_up()),
                (1., [x[0], x[1].next_up()], gmin),
            ] {
                reduced(&mut arenas, 2e9)?;
                let old = epoch(&arenas);
                n.eval_locked(t, &y, EvalMode::SAMPLE, g, false, &mut arenas)?;
                assert!(epoch(&arenas) > old);
            }
            reduced(&mut arenas, 2e9)?;
            // Save and restore may leave the same state bits but must
            // revoke the cross-mode witness. A DC pass also revokes it.
            n.save_chord_history(&mut arenas)?;
            n.restore_chord_history(&mut arenas)?;
            assert!(arenas.newton_at.is_none());
            assert_eq!(refolded, reduced(&mut arenas, 2e9)?);
            let dc = EvalMode {
                analysis: Analysis::Dc,
                ..EvalMode::SAMPLE
            };
            n.eval_locked(1., &x, dc, gmin, false, &mut arenas)?;
            assert!(arenas.newton_at.is_none());

            // Reverse history always needs the unlimited reconstruction.
            let reverse = [-0.23, 0.71];
            n.eval_locked(1., &reverse, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            n.eval_locked(1., &reverse, newton, gmin, true, &mut arenas)?;
            assert!(!n.limited && !n.has_limit_correction());
            let old = epoch(&arenas);
            n.eval_locked(1., &reverse, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert!(epoch(&arenas) > old);
            n.eval_locked(2., &reverse, newton, gmin, true, &mut arenas)?;
            let old = epoch(&arenas);
            n.eval_locked(2., &reverse, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert!(epoch(&arenas) > old);

            for (v, gmin, mode) in [
                ([x[0], x[1].next_up()], gmin, newton),
                ([0., x[1]], gmin, newton),
                ([-0., x[1]], gmin, newton),
                ([-0., x[1]], gmin.next_up(), newton),
                (
                    [-0., x[1]],
                    gmin.next_up(),
                    EvalMode {
                        init: true,
                        ..newton
                    },
                ),
            ] {
                let old = epoch(&arenas);
                n.eval_locked(1., &v, mode, gmin, true, &mut arenas)?;
                assert!(epoch(&arenas) > old);
            }
            assert!(n.arena_stats.is_empty());
            assert_eq!(n.tral_arena_stats().len(), count);
            n.reset_tral_stats(TralStats::default());
            assert!(n.arena_stats.is_empty());
            assert_eq!(n.tral_arena_stats(), vec![TralArenaStats::default(); count]);

            // A locked factor hint must not suppress the witness.
            drop(arenas);
            let image = TralImage {
                anchors_image: crate::tral::TralImage {
                    step: 1,
                    anchors: vec![None; count].into(),
                    cooldown_until: None,
                },
                limiter_biases: Default::default(),
                clocked_charge: false,
            };
            n.begin_trial(Default::default(), Some(&image), 2., false);
            let mut arenas = pool.lock().unwrap();
            assert!(arenas.reduced_trial.upgrade().is_some());
            n.eval_locked(0., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert_eq!(refolded, reduced(&mut arenas, 2e9)?);
            let old = epoch(&arenas);
            n.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert_eq!(epoch(&arenas), old);
            assert_eq!(bits(n, &arenas), endpoint);
            assert_eq!(n.tral_stats.latent_hits, count as u64);
            assert!(n
                .tral_arena_stats()
                .iter()
                .all(|s| s.latent_hits == 1 && s.active_evals == 1));
        }
        Ok(())
    }

    #[test]
    fn stationary_sample_requires_all_twelve_state_bits() {
        let states = [-0.; 12];
        assert!(same_limiter_states(&states, &states));
        assert!(!same_limiter_states(&states[..11], &states[..11]));
        for i in 0..12 {
            let mut changed = states;
            changed[i] = 0.;
            assert!(!same_limiter_states(&states, &changed));
        }
    }

    #[test]
    fn sampled_image_restore_is_a_one_shot_with_or_without_bypass() -> Result<()> {
        for bypass in [false, true] {
            let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
            b.set_osdi_bypass(bypass);
            let p = b.node("p");
            b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
            let c = b.build()?;
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            let (_, image) = n.sample_endpoint(1., &[-0.], c.core.gmin, None, true)?;
            let image = image.unwrap();
            let generation = n.pool.lock().unwrap().generation;
            n.restore(&image)?;
            assert_eq!(n.pool.lock().unwrap().generation, generation);
            n.restore(&image)?;
            assert_eq!(n.pool.lock().unwrap().generation, generation + 1);
            assert_eq!(
                n.snapshots()[0].1.state_values()[0].to_bits(),
                (-0_f64).to_bits()
            );
        }
        Ok(())
    }

    #[test]
    fn failed_frozen_expansion_restores_the_skipped_limiter_image() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let [pin, mid] = ["pin", "mid"].map(|name| b.node(name));
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        let mut c = b.build()?;
        c.reduced_newton = true;
        let mut w = c.workspace.lock().unwrap();
        assert!(w.prepare_reduced(&c));
        let mut plan = w.reduced.take().unwrap();
        let native = w.native.as_mut().unwrap();
        let (_, image) = native.sample_endpoint(1., &[-0., 0.], c.core.gmin, None, true)?;
        let image = image.unwrap();
        let pool = native.pool.clone();
        let before = pool.lock().unwrap().generation;

        // A probe anchor hit skips this limiter, so restore_probe has no
        // saved input for it. Only restoring the skipped image advances the
        // generation, since expansion fails before the SAMPLE callback.
        plan.scratch.probe_anchor_hits = 1;
        plan.assembler.as_mut().unwrap().reject_expansions(1);
        let stage = ReducedHistory {
            rhs: &[0.; 2],
            iteration: &[],
        };
        assert!(matches!(
            plan.try_frozen_endpoint(&c, &mut w, 1., 1., stage),
            Ok(None)
        ));
        let arenas = pool.lock().unwrap();
        assert_eq!(arenas.generation, before + 1);
        let restored = &arenas.snapshots()[0].1;
        assert_eq!(restored.epoch(), image[0].1.epoch());
        assert_eq!(restored.state_values()[0].to_bits(), (-0_f64).to_bits());
        Ok(())
    }

    #[test]
    fn first_newton_stamp_skips_only_the_entry_restore() -> Result<()> {
        for workers in [1, 4, 20] {
            let c = mixed_modes()?;
            c.set_osdi_workers(workers);
            let pool = c
                .workspace
                .lock()
                .unwrap()
                .native
                .as_ref()
                .unwrap()
                .pool
                .clone();
            let start = {
                let arenas = pool.lock().unwrap();
                assert_eq!(arenas.history_dependent, [1]);
                arenas.generation
            };
            let x = c.initial();
            c.stage(1e-3, &x, 1e3, &vec![0.; x.len()], &Backend::Sparse)?;
            let timing = c.newton_timing();
            assert!(timing.osdi_newton_evals > 1 && timing.osdi_residual_evals > 0);
            // Every callback pass and every nonempty restore advances the
            // generation. Only the very first pass has no preceding restore.
            let passes = timing.osdi_newton_evals + timing.osdi_residual_evals;
            assert_eq!(pool.lock().unwrap().generation - start, 2 * passes - 1);
        }
        Ok(())
    }

    #[test]
    fn history_reuses_unpinned_payloads_and_inlines_small_copies() -> Result<()> {
        let c = mixed_modes()?;
        let w = c.workspace.lock().unwrap();
        let n = w.native.as_ref().unwrap();
        let mut arenas = n.pool.lock().unwrap();
        let address = |images: &[ArenaImage]| {
            assert!(!images[0].1.inst_bytes().is_empty());
            images[0].1.inst_bytes().as_ptr()
        };
        let iteration = address(&arenas.iteration_history());
        assert_eq!(iteration, address(&arenas.iteration_history()));
        let first = address(&arenas.snapshots());
        let pinned = arenas.snapshots();
        assert_eq!(first, address(&arenas.snapshots()));
        assert_ne!(address(&pinned), address(&arenas.snapshots()));
        arenas.restore(&pinned)?;
        drop(arenas);
        let mut b = CircuitBuilder::with_mock_model("limiter")?;
        let p = b.node("p");
        for _ in 0..(8 * JOB) {
            b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
        }
        let mut arenas = Arenas::new(b.arenas);
        arenas.workers = 8;
        let mut images = arenas.snapshots();
        assert_eq!(workers_for(8, images.len(), JOB), 8);
        assert_eq!(arenas.history_workers(&images), 1);
        arenas.refresh(&mut images)?;
        arenas.restore(&images)?;
        Ok(())
    }

    #[test]
    fn parallel_history_preserves_sparse_indices_epochs_and_signed_zero() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("tnom"))? };
        let p = b.node("p");
        for i in 0..(8 * JOB + 3) {
            if i % 17 == 0 {
                b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
            }
            b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
        }
        let mut pool = Arenas::new(b.arenas);
        let bits = |images: &[ArenaImage]| {
            images
                .iter()
                .map(|(i, s)| (*i, s.epoch(), s.state_values()[0].to_bits()))
                .collect::<Vec<_>>()
        };
        let set = |pool: &mut Arenas, sign: f64| -> Result<()> {
            for &i in &pool.snapshot_devices {
                let v = if i % 3 == 0 {
                    -0.
                } else {
                    sign * i as f64 / 1048576.
                };
                pool.devices[i]
                    .eval(&[v], 0., abi::ANALYSIS_TRAN)
                    .map_err(native_error)?;
            }
            Ok(())
        };
        set(&mut pool, 1.)?;
        let reference = pool.snapshots();
        let expected = bits(&reference);
        assert!(expected.iter().any(|s| s.2 == (-0_f64).to_bits()));
        for workers in [1, 4, 20] {
            let mut history = Vec::new();
            pool.save_history(&mut history, workers)?;
            assert_eq!(bits(&history), expected);
            let pinned = pool.native_snapshot();
            set(&mut pool, -1.)?;
            pool.save_history(&mut history, workers)?;
            let changed = bits(&pool.snapshots());
            assert_ne!(expected, changed);
            assert_eq!(bits(&history), changed);
            pool.restore(&reference)?;
            assert_eq!(bits(&pool.snapshots()), expected);
            pool.restore(&history)?;
            assert_eq!(bits(&pool.snapshots()), changed);
            assert_eq!(bits(&pinned), expected);
            pool.restore(&pinned)?;
        }
        Ok(())
    }

    #[test]
    fn newton_residual_reuse_matches_unlimited_sample_bitwise() -> Result<()> {
        // Small banks use inline bypass, large banks use the direct Jacobian cache.
        for (model, count) in [("quadratic", 1), ("limiter", 1), ("limiter", 1024)] {
            let build = |bypass| {
                let mut b = CircuitBuilder::with_mock_model(model)?;
                b.set_osdi_bypass(bypass);
                let p = b.node("p");
                for _ in 0..count {
                    b.add_osdi_instance(model, &[], &[], &[], &[p, GROUND], 27.)?;
                }
                b.build()
            };
            let run = |bank: &Circuit, workers, allow_reuse: bool| -> Result<_> {
                let c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                let mut w = c.workspace.lock().unwrap();
                let pool = w.native.as_ref().unwrap().pool.clone();
                let mut arenas = pool.lock().unwrap();
                let gmin = c.core.gmin;
                let mut bits = Vec::new();
                for v in [1. / 1024., 0., -0.] {
                    let x = [v];
                    // Prime the exact pin data at the same bias before Newton.
                    w.native.as_mut().unwrap().eval_locked(
                        0.,
                        &x,
                        EvalMode::SAMPLE,
                        gmin,
                        false,
                        &mut arenas,
                    )?;
                    w.direct_csc = c.core.large_limiter_bank();
                    w.mode = EvalMode {
                        limit: true,
                        ..EvalMode::SAMPLE
                    };
                    w.stamp_newton(
                        &c,
                        1.,
                        &x,
                        Equation::Transient(1., &[]),
                        Some(&mut arenas),
                        true,
                    );
                    if let Some(e) = w.native_error.take() {
                        return Err(e);
                    }
                    assert_eq!(w.used_probe_jacobian, c.core.large_limiter_bank());
                    if c.stateful() && v == 0. {
                        // Model an ENABLE_LIM write of the opposite zero
                        // without changing any of the clean stamp buffers.
                        arenas.devices[0]
                            .eval(&[-v], 1., abi::ANALYSIS_TRAN | abi::ENABLE_LIM)
                            .map_err(native_error)?;
                        assert_eq!(
                            arenas.devices[0].snapshot_states().state_values()[0].to_bits(),
                            (-v).to_bits()
                        );
                    }
                    let n = w.native.as_mut().unwrap();
                    let reused =
                        allow_reuse && n.reuse_newton_residual(1., &x, &x, gmin, &mut arenas);
                    assert_eq!(reused, allow_reuse && !c.stateful() && n.bypass.is_none());
                    if !reused {
                        n.eval_locked(1., &x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
                    }
                    assert!(n.same_sample(1., &x, Analysis::Tran, gmin, &arenas));
                    bits.extend(
                        n.f.iter()
                            .chain(&n.q)
                            .chain(&n.local_charge)
                            .chain(&n.current_scale)
                            .chain([&n.bound_step])
                            .map(|v| v.to_bits()),
                    );
                    for (_, state) in arenas.snapshots() {
                        assert!(same_state(state.state_values(), &x));
                        bits.push(state.state_values()[0].to_bits());
                    }
                }
                Ok(bits)
            };
            let off = build(false)?;
            let on = build(true)?;
            let reference = run(&off, 1, false)?;
            for workers in [1, 20] {
                assert_eq!(run(&off, workers, true)?, reference);
                assert_eq!(run(&on, workers, true)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn stationary_cached_jacobian_reuses_exact_sample_bits() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(false);
        let p = b.node("p");
        for _ in 0..1024 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
        }
        let bank = b.build()?;
        for fast in [false, true] {
            for workers in [1, 4, 20] {
                let c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                c.workspace.lock().unwrap().fast_solve = fast;
                let v = 1. / 1024.;
                let flow = c.flow(0., &[v])?;
                let charge = c.truncation_charges(0., &[v])?;
                let before = c.newton_timing().osdi_residual_evals;
                for (pass, t) in [(1, 1.), (2, 2.)] {
                    let (x, report) = c
                        .factored_stage(t, &[v], 1., &flow, &Backend::Sparse, &mut None)
                        .map_err(|e| e.cause)?;
                    assert_eq!(x[0].to_bits(), v.to_bits());
                    let sample = c.sample_endpoint(t, &x, report, true)?;
                    assert!(same_state(&sample.flow, &flow));
                    assert!(same_state(&sample.native_truncation.unwrap(), &charge));
                    // One unlimited callback per stage. Only its verified
                    // SAMPLE may be reused for the endpoint.
                    assert_eq!(c.newton_timing().osdi_residual_evals, before + pass);
                }
                assert_eq!(
                    c.workspace
                        .lock()
                        .unwrap()
                        .jacobian_cache
                        .as_ref()
                        .unwrap()
                        .passes,
                    2
                );
                // The linear fixture has an exactly balanced affine stamp
                // even at a displacement. SAMPLE must still move its state.
                let moved = v + 2f64.powi(-22);
                c.stage(3., &[moved], 1., &[1024. * moved], &Backend::Sparse)?;
                assert_eq!(c.newton_timing().osdi_residual_evals, before + 3);
                assert!(c
                    .native_snapshot()
                    .unwrap()
                    .iter()
                    .all(|(_, image)| same_state(image.state_values(), &[moved])));
            }
        }
        Ok(())
    }

    #[test]
    fn physical_flow_chunks_keep_card_order_and_compensation() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let rail = b.node("rail");
        b.add_osdi_instance("limiter", &[], &[], &[], &[rail, GROUND], 27.)?;
        for i in 0..(4 * CHUNK_ROWS + 3) {
            let p = b.private_node();
            b.resistor(p, rail, 1. / (i + 1) as f64);
            b.resistor(GROUND, p, 1.3);
            b.resistor(rail, p, 7.);
            b.capacitor(p, rail, 1e-12);
        }
        let c = b.build()?;
        let x: Vec<_> = (0..c.initial().len())
            .map(|i| {
                if i % 7 == 0 {
                    -0.
                } else {
                    (i % 13) as f64 / 17.
                }
            })
            .collect();
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let (r, scale, bound) = c.terminal_balance(1., &x, DcTerms::CLEAN, true)?;
            Ok(r.into_iter()
                .chain(scale)
                .chain([bound])
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        let expected = run(1)?;
        for workers in [4, 20] {
            assert_eq!(run(workers)?, expected);
        }
        assert!(c.core.plans.flow_branches.get().is_some());
        Ok(())
    }

    #[test]
    fn endpoint_requires_exact_unlimited_sample() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("tnom"))? };
        let pad = b.node("pad");
        b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 25.)?;
        b.capacitor(pad, GROUND, 1.);
        let c = b.build()?;
        assert!(c.pure_osdi_transient() && c.tral_motion_eligible());
        for (time, voltage, reuse) in [
            (0., 0., true),
            (0., -0., false),
            (-0., 0., false),
            (0., 0_f64.next_up(), false),
            (0., 1e-15, false),
        ] {
            let initial = c.newton_timing().osdi_residual_evals;
            let (x, report) = c
                .factored_stage(0., &[0.], 1., &[0.], &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            assert_eq!(x[0].to_bits(), 0);
            let before = c.newton_timing().osdi_residual_evals;
            assert_eq!(before, initial);
            let sample = c.sample_endpoint(time, &[voltage], report, true)?;
            assert_eq!(
                c.newton_timing().osdi_residual_evals - before,
                u64::from(!reuse)
            );
            assert_eq!(sample.charge[0], voltage);
            assert_eq!(sample.flow[0], voltage / 1000.);
        }
        // Even a correction far below Newton's voltage tolerance needs
        // fresh flow and charge at the actual candidate before KCL.
        let before = c.newton_timing().osdi_residual_evals;
        let (y, report) = c
            .factored_stage(0., &[0.], 1., &[1e-15], &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        assert_eq!(c.newton_timing().osdi_residual_evals, before + 1);
        assert!(y[0] > 0.);
        let checked = report.balance.unwrap();
        assert_eq!(checked.flow[0], y[0] / 1000.);
        assert_eq!(checked.builtin_charge, y);
        Ok(())
    }

    #[test]
    fn combined_newton_stamp_still_needs_an_exact_residual() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(mock_fixture::compile_mock("tnom"))? };
        let pad = b.node("pad");
        for _ in 0..128 {
            b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 25.)?;
        }
        let c = b.build()?;
        assert!(c.pure_osdi_transient());
        // Even at an unchanged iterate, combined scatter may have used a
        // device-local chord. Only the subsequent SAMPLE can be shared.
        let before = c.newton_timing().osdi_residual_evals;
        let (x, report) = c
            .factored_stage(0., &[0.], 1., &[0.], &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        assert_eq!(x[0].to_bits(), 0);
        assert_eq!(c.newton_timing().osdi_residual_evals, before + 1);
        c.sample_endpoint(0., &x, report, true)?;
        assert_eq!(c.newton_timing().osdi_residual_evals, before + 1);
        Ok(())
    }

    #[test]
    fn clean_dc_audit_replays_private_inputs_without_advancing_history() -> Result<()> {
        let c = mixed_modes()?;
        let branch = c.branch("vd").unwrap().0;
        // Each call to the stateful MOS adds 10 uA to its next drain
        // current. Start away from cold history and solve twice.
        c.flow(0., &c.initial())?;
        for _ in 0..2 {
            let before = f64::from_bits(hidden(&c));
            let root = c.dc(0., &Backend::Sparse)?;
            // The undriven pad also returns 0.1 V through its 1 Tohm leg.
            assert!((root[branch] + before + 0.1 / 1e12).abs() < 1e-15);
            assert_eq!(c.dc_stats().clean_warning, None);
            assert_eq!(f64::from_bits(hidden(&c)), before + 1e-5);
        }
        Ok(())
    }

    #[test]
    fn stateful_endpoint_replays_the_residual_without_advancing_twice() -> Result<()> {
        let sim = Simulator::new(mixed_modes()?, Config::default(), vec![], true)?;
        let c = &sim.circuit;
        assert!(!c.pure_osdi_transient());
        let history: Vec<_> = sim.accepted_charge().iter().map(|q| 1e3 * q).collect();
        let (x, report) = c
            .factored_stage(1e-3, &sim.x, 1e3, &history, &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        let flow = report.balance.as_ref().unwrap().flow.clone();
        let before = c.newton_timing().osdi_residual_evals;
        let sample = c.sample_endpoint(1e-3, &x, report, true)?;
        assert_eq!(c.newton_timing().osdi_residual_evals, before + 1);
        assert_eq!(sample.flow, flow);
        Ok(())
    }

    #[test]
    fn endpoint_rechecks_flow_after_a_stateful_intervening_sample() -> Result<()> {
        let sim = Simulator::new(mixed_modes()?, Config::default(), vec![], true)?;
        let c = &sim.circuit;
        let t = 1e-3;
        let k = 1. / t;
        let history: Vec<_> = sim.accepted_charge().iter().map(|q| k * q).collect();
        let (x, report) = c
            .factored_stage(t, &sim.x, k, &history, &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        let original_flow = report.balance.as_ref().unwrap().flow.clone();
        c.flow(t / 2., &x)?;
        let sample = c.sample_endpoint(t, &x, report, true)?;
        assert_ne!(sample.flow, original_flow);
        assert_eq!(sample.flow, c.flow(t, &x)?);
        assert_eq!(sample.charge, c.charges_at(t, &x)?);
        assert_eq!(
            sample.native_truncation.unwrap(),
            c.truncation_charges(t, &x)?
        );
        Ok(())
    }

    #[test]
    fn worker_rebuilds_arenas_and_rejects_private_state_export() -> Result<()> {
        let circuit = mixed_modes()?;
        let worker = circuit.worker_clone()?;
        let pool = |c: &Circuit| {
            c.workspace
                .lock()
                .unwrap()
                .native
                .as_ref()
                .unwrap()
                .pool
                .clone()
        };
        assert!(!Arc::ptr_eq(&pool(&circuit), &pool(&worker)));
        let before = hidden(&worker);
        let sim = Simulator::new(circuit, Config::default(), vec![], true)?;
        assert_eq!(hidden(&worker), before);
        assert!(sim.checkpoint(&[]).is_err());
        Ok(())
    }

    #[test]
    fn soa_midpoint_preserves_stateful_arena_and_main_workspace() -> Result<()> {
        let cfg = Config {
            method: crate::Method::BackwardEuler,
            adaptive: false,
            initial_step: 1e-3,
            max_step: 1e-3,
            ..Default::default()
        };
        let mut sim = Simulator::new(mixed_modes()?, cfg.clone(), vec![], true)?;
        let mut bare = Simulator::new(mixed_modes()?, cfg, vec![], true)?;
        let p = sim.circuit.node("drain").unwrap();
        let branch = sim.circuit.branch("vd").unwrap();
        sim.peak_soa_batch(&[(p, GROUND), (branch, GROUND)], 3e-3)?;
        for t in [3e-3, 4e-3] {
            sim.advance(t)?;
            bare.advance(t)?;
            assert_eq!(sim.trajectory_hash, bare.trajectory_hash);
            assert_eq!(hidden(&sim.circuit), hidden(&bare.circuit));
            let a = sim.circuit.newton_timing();
            let b = bare.circuit.newton_timing();
            assert_eq!(a.osdi_newton_evals, b.osdi_newton_evals);
            assert_eq!(a.osdi_residual_evals, b.osdi_residual_evals);
        }
        Ok(())
    }

    #[test]
    fn bias_sweeps_restore_native_history() -> Result<()> {
        let c = mixed_modes()?;
        let before = hidden(&c);
        let dc = crate::DcSweep {
            source: "vd".into(),
            start: 0.,
            stop: 0.1,
            step: 0.05,
        };
        let dc_points = c.dc_sweep(&dc, &Backend::Sparse)?;
        assert_eq!(dc_points.len(), 3);
        assert_eq!(before, hidden(&c));
        let ac = AcSweep {
            scale: AcScale::Lin,
            points: 2,
            start: 10.,
            stop: 100.,
        };
        let ac_points = c.ac_sweep(&ac, &Backend::Sparse)?;
        assert_eq!(ac_points.len(), 2);
        assert_eq!(before, hidden(&c));
        Ok(())
    }

    #[test]
    fn mixed_purity_cache_and_stateful_bridge_rollback() -> Result<()> {
        let c = mixed_modes()?;
        assert!(!c.periodic_memoryless());
        assert!(c.charges_at(-1., &c.initial()).is_err());
        assert!(c.flow(-1., &c.initial()).is_err());
        let cfg = Config {
            adaptive: false,
            initial_step: 1e-3,
            max_step: 1e-3,
            ..Default::default()
        };
        let parent = hidden(&c);
        let sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        let initial = hidden(&sim.circuit);
        let mut bridge = AnalogSolverBridge::new(sim, 1e-3, 128)?;
        bridge.set_speculation_depth(64);
        assert_eq!(bridge.speculation_depth(), 1);
        bridge.add_producer(1);
        bridge.bind_input(0, 0)?;
        let end = PhysTime::at(SvTick(100));
        let mut speculative = None;
        for generation in 0..3 {
            bridge.certify(PhysTime(0), end, generation, &[1])?;
            assert!(bridge.simulator().time > 0.);
            let advanced = hidden(&bridge.simulator().circuit);
            assert_eq!(hidden(&c), parent);
            assert_ne!(advanced, initial);
            assert_eq!(*speculative.get_or_insert(advanced), advanced);
            bridge.invalidate(generation + 1, &[0])?;
            assert_eq!(bridge.simulator().time, 0.);
            assert_eq!(hidden(&bridge.simulator().circuit), initial);
            assert_eq!(hidden(&c), parent);
        }
        println!("mock_mos4 Pure/Stateful hidden {initial:016x} -> {:016x} -> {initial:016x}, {} invalidations, effective depth {}",speculative.unwrap(),bridge.metrics().rollback_count,bridge.speculation_depth());
        Ok(())
    }

    #[test]
    fn tral_keeps_registered_and_hidden_state_devices_active() -> Result<()> {
        let c = mixed_modes()?;
        let mut sim = Simulator::new(
            c,
            Config {
                tral: Some(Default::default()),
                adaptive: false,
                initial_step: 1e-9,
                max_step: 1e-9,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(4e-9)?;
        let stats = sim.circuit.tral_stats();
        assert!(stats.total_device_evals > 0);
        assert_eq!(stats.active_evals, stats.total_device_evals);
        assert_eq!((stats.latent_hits, stats.wake_events), (0, 0));
        Ok(())
    }
    #[test]
    fn jacobian_upgrade_advances_private_history_only_once() -> Result<()> {
        let c = mixed_modes()?;
        let x = c.initial();
        c.charges_at(1., &x)?;
        let after_residuals = c.native_snapshot();
        c.capacitance(1., &x)?;
        let upgraded = hidden(&c);
        c.native_restore(&after_residuals)?;
        assert_eq!(upgraded, hidden(&c));
        Ok(())
    }

    #[test]
    #[ignore = "requires third_party/osdi toolchain"]
    fn stage_endpoint_reuses_physical_residuals_and_upgrades_for_capacitance() -> Result<()> {
        let path = crate::osdi_dir::osdi_dir().join("oracle/decks/psp103_inv_tran.sp");
        let deck = crate::parse_spice_str(&crate::archived_deck::read_deck(&path), path.parent())?;
        let circuit = unsafe { deck.build_circuit() }?;
        let sim = Simulator::new(circuit, deck.transient_config()?, vec![], true)?;
        let c = &sim.circuit;
        let t = 1e-12;
        let k = 2. / t;
        let hist: Vec<_> = sim
            .accepted_charge()
            .iter()
            .zip(sim.accepted_qdot())
            .map(|(q, rate)| k * q + rate)
            .collect();
        let (y, _) = c.stage(t, &sim.x, k, &hist, &sim.config.backend)?;
        let counts = || {
            let timing = c.newton_timing();
            (timing.osdi_newton_evals, timing.osdi_residual_evals)
        };
        let (newton, residual) = counts();
        c.charges_at(t, &y)?;
        c.flow_with_bound(t, &y)?;
        c.truncation_charges(t, &y)?;
        assert_eq!(counts(), (newton, residual));
        c.capacitance(t, &y)?;
        assert_eq!(counts(), (newton + 1, residual));
        c.capacitance(t, &y)?;
        c.charges_at(t, &y)?;
        assert_eq!(counts(), (newton + 1, residual));
        Ok(())
    }

    #[test]
    fn jump_rejects_snapshot_from_another_circuit() -> Result<()> {
        let mut sim = Simulator::new(mixed_modes()?, Config::default(), vec![], true)?;
        let seed = sim.jump_seed()?;
        sim.circuit = mixed_modes()?;
        let err = sim.jump_from(&seed).unwrap_err();
        assert!(format!("{err:?}").contains("another arena"));
        Ok(())
    }
}
