//! Native device assembly. All descriptor indices are resolved before Newton.
#[path = "osdi/fused.rs"]
mod fused;
pub(super) use fused::Fused;
#[path = "osdi/mismatch.rs"]
mod mismatch;
pub use mismatch::{PelgromMismatch, PelgromParameter};
#[path = "osdi/scatter.rs"]
mod scatter;
// Keep the adjoint's jump replay inside the circuit module so it can use
// the forward solver's private workspace and derivative stamps.
#[path = "adjoint/startup.rs"]
mod startup;
use super::*;
use crate::integrate::NativeImage;
use crate::linear::{parallel_jobs, workers_for, CHUNK_CSC, CHUNK_ROWS};
use crate::tral::{Anchor, Baseline, Gauge};
use std::{
    path::{Path, PathBuf},
    sync::Mutex,
    time::Duration,
};
use zams_osdi::{
    abi, MappedStamp, OsdiArena, OsdiLibrary, ParamScope, Purity, PurityReport, QualificationCache,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Bsim {
    Bsim3,
    Bsim4,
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
            "bsim4" | "bsim4va" | "bsim4_ecl" => Some(Self::Bsim4),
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

    fn descriptor<'a>(self, kind: &'a str, libraries: &Libraries) -> &'a str {
        let available = |name: &str| {
            libraries
                .loaded
                .iter()
                .any(|lib| lib.model_names().any(|n| n.eq_ignore_ascii_case(name)))
        };
        if !matches!(kind, "nmos" | "pmos") && available(kind) {
            return kind;
        }
        match self {
            Self::Bsim3 if matches!(kind, "nmos" | "pmos" | "bsim3" | "bsim3v3") => {
                zams_osdi::mos::BSIM3_DESCRIPTORS
                    .iter()
                    .copied()
                    .find(|name| available(name))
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
        }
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
        zams_osdi::OsdiError::EvalFailed { .. } => error(format!("{FATAL_PREFIX} {e}")),
        _ => error(format!("OSDI: {e}")),
    }
}

#[derive(Default)]
pub(super) struct Libraries {
    bypass: Option<bool>,
    loaded: Vec<Arc<OsdiLibrary>>,
    pub(super) recipes: Vec<(ArenaRecipe, PurityReport)>,
    certificates: Arc<QualificationCache>,
    models: ModelCards,
}

// Keep a single replayable copy of a model card for worker clones and fingerprints.
#[derive(Clone, Ord, PartialOrd, PartialEq, Eq)]
pub(super) struct ModelInputs {
    pub(super) numeric: Vec<(String, u64)>,
    pub(super) strings: Vec<(String, String)>,
}

// Per-build binding of a deck model. Instance selectors may specialize
// its inputs, but never change the base card or another instance.
pub(crate) struct PreparedModel {
    library: Arc<OsdiLibrary>,
    model: Arc<str>,
    bsim: Option<(Bsim, [usize; 4])>,
    inputs: Arc<ModelInputs>,
    tnom_c: Option<f64>,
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
}

const MAX_LIBRARY_PATHS: usize = 64;
const MAX_MODEL_CARDS: usize = 1024;

type ModelCards = Arc<std::sync::Mutex<BTreeMap<ModelCard, zams_osdi::InstanceTemplate>>>;

/// Reapply the original card through native setup so all pointer slots bind to
/// this worker's storage. Never copy a live model or instance byte block.
#[derive(Clone)]
pub(super) struct ArenaRecipe {
    bypass: bool,
    certificates: Arc<QualificationCache>,
    pub(super) configured: Option<zams_osdi::InstanceTemplate>,
    pub(super) common_mode: Option<Vec<String>>,
    pub(super) library: Arc<OsdiLibrary>,
    pub(super) model: Arc<str>,
    pub(super) inputs: Arc<ModelInputs>,
    pub(super) instance: Vec<(String, f64)>,
    pub(super) terminals: Arc<[u32]>,
    pub(super) first: u32,
    pub(super) temp_c: f64,
    pub(super) tnom_c: Option<f64>,
    pub(super) gmin: f64,
}
impl std::fmt::Debug for ArenaRecipe {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ArenaRecipe")
            .field("model", &self.model)
            .finish_non_exhaustive()
    }
}
impl ArenaRecipe {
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
        let mut b = self.library.instance(&self.model).map_err(native_error)?;
        self.apply_model_inputs(&mut b)?;
        Ok(b)
    }

    fn apply_model_inputs(&self, b: &mut zams_osdi::InstanceBuilder) -> Result<()> {
        if let Some(tnom) = self.tnom_c {
            if !self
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
        for (name, value) in &self.instance {
            b.set_param_numeric(ParamScope::Instance, name, *value)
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
    // A trial may use multiple workspaces for the same arena pool. Invalidate
    // all cached samples when the time origin changes, even at identical bias.
    pub(crate) fn native_step_origin(&mut self, origin: Option<f64>) -> Result<()> {
        if self.core.osdi05 {
            let w = self.workspace.lock().unwrap();
            let mut pool = w.native.as_ref().unwrap().pool.lock().unwrap();
            pool.invalidate()?;
            for arena in &mut pool.devices {
                arena.set_transient_origin(origin).map_err(native_error)?;
            }
        }
        Ok(())
    }

    pub(crate) fn native_accept(&self, time: f64, image: &mut Option<NativeImage>) -> Result<()> {
        if self.core.osdi_accept {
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
        self.recipes.iter().zip(arenas).all(|((r, report), arena)| {
            if r.terminals.len() != 4 || !r.terminals[1..].iter().all(fixed) {
                return false;
            }
            let bsim4 = (r.model.eq_ignore_ascii_case("bsim4va")
                || r.model.eq_ignore_ascii_case("bsim4_ecl"))
                && arena
                    .node_names()
                    .get(..4)
                    .is_some_and(|pins| pins == ["d", "g", "s", "b"]);
            (r.library.is_pinned_psp103(&r.model) || bsim4)
                && report.periodic_memoryless()
                && report.limiter_replays
        })
    }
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
        builder.libraries.certificates = self.certificates.clone();
        builder.libraries.models = self.models.clone();
        builder.libraries.loaded.push(library);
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
    /// Enable voltage bypass during transient Newton solves with exact endpoint checks.
    /// Overrides ZAMS_OSDI_BYPASS, which defaults to off and is sampled
    /// when the first OSDI instance is bound.
    pub fn set_osdi_bypass(&mut self, enabled: bool) {
        self.libraries.bypass = Some(enabled);
        for (recipe, _) in &mut self.libraries.recipes {
            recipe.bypass = enabled;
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
        self.libraries.loaded.push(
            unsafe { OsdiLibrary::load_with_optional_sha256(path, expected) }
                .map_err(native_error)?,
        );
        Ok(())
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

    /// Evaluate a configured geometry bin at a common descriptor-node bias.
    /// Rebuild with independent external terminals so deck ground and ties do
    /// not discard individual charge rows. Unspecified probe voltages are zero.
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
        let volts: Vec<_> = volts.into_iter().map(Option::unwrap_or_default).collect();
        let (d, g) = (node(drain)?, node(gate)?);
        let rows = charges
            .iter()
            .map(|name| node(name))
            .collect::<Result<Vec<_>>>()?;
        zams_osdi::binning::BinSample::at_bias(&mut arena, &volts, d, g, &rows)
            .map_err(native_error)
    }

    /// BSIM3v3 accepts level 8/49/53 or an explicit BSIM3 descriptor.
    /// BSIM4 accepts bsim4_ecl, bsim4va, BSIM4, or a level 54/14
    /// NMOS/PMOS card. Supply D, G, S, B in order, total width and length in
    /// metres, junction areas in m², and temperature in degrees Celsius.
    pub fn add_osdi_instance(
        &mut self,
        model: &str,
        params: &[(String, f64)],
        strings: &[(String, String)],
        instance: &[(String, f64)],
        terminals: &[Node],
        temp_c: f64,
    ) -> Result<()> {
        let card = self.prepare_osdi_model(model, params, strings, self.tnom, terminals)?;
        self.add_osdi_instance_at(&card, instance.to_vec(), terminals, temp_c)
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
        if let Some(family) = family {
            family.check_terminals(terminals)?;
        }
        let model = family.map_or(model, |f| f.descriptor(&kind, &self.libraries));
        let lib = self
            .libraries
            .loaded
            .iter()
            .find(|l| l.model_names().any(|n| n.eq_ignore_ascii_case(model)))
            .ok_or_else(|| error(format!("unknown OSDI model {model}")))?;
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
        }
        let bsim = family
            .map(|f| lib.mos_terminal_order(model).map(|order| (f, order)))
            .transpose()
            .map_err(native_error)?;
        Ok(PreparedModel {
            library: lib.clone(),
            model: model.into(),
            bsim,
            inputs: Arc::new(ModelInputs { numeric, strings }),
            tnom_c,
        })
    }

    pub(crate) fn add_osdi_instance_at(
        &mut self,
        card: &PreparedModel,
        mut instance: Vec<(String, f64)>,
        terminals: &[Node],
        temp_c: f64,
    ) -> Result<()> {
        let lib = &card.library;
        let model = card.model.as_ref();
        let tnom_c = card.tnom_c;
        let mut inputs = card.inputs.clone();
        let mut temperature = temp_c;
        let mapped;
        let terminals = if let Some((family, order)) = card.bsim {
            family.check_terminals(terminals)?;
            let mut delta = 0.;
            instance.retain(|(k, v)| {
                let lowercase;
                let key = if k.bytes().any(|b| b.is_ascii_uppercase()) {
                    lowercase = k.to_ascii_lowercase();
                    lowercase.as_str()
                } else {
                    k.as_str()
                };
                match key {
                    "temp" => temperature = *v,
                    "dtemp" => delta = *v,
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
            temperature += delta;
            mapped = order.map(|i| terminals[i]);
            &mapped[..]
        } else {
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
        let key = ModelCard {
            library: Arc::as_ptr(lib) as usize,
            descriptor: model.to_ascii_lowercase(),
            inputs,
            tnom_c: tnom_c.map(f64::to_bits),
            gmin: self.gmin.unwrap_or(1e-12).to_bits(),
        };
        let (inputs, configured) = self
            .libraries
            .models
            .lock()
            .unwrap()
            .get_key_value(&key)
            .map(|(key, template)| (key.inputs.clone(), Some(template.clone())))
            .unwrap_or_else(|| (key.inputs.clone(), None));
        let bypass = *self
            .libraries
            .bypass
            .get_or_insert_with(|| std::env::var_os("ZAMS_OSDI_BYPASS").is_some_and(|v| v == "1"));
        let mut recipe = ArenaRecipe {
            bypass,
            configured,
            certificates: self.libraries.certificates.clone(),
            common_mode: None,
            library: lib.clone(),
            model: card.model.clone(),
            inputs,
            instance,
            terminals: terms.into(),
            first,
            temp_c: temperature,
            tnom_c,
            gmin: self.gmin.unwrap_or(1e-12),
        };
        let arena = recipe.build()?;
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
        self.libraries.recipes.push((recipe, report.clone()));
        self.arenas.push(arena);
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

    pub(crate) fn hash_noise_sources(&self, hash: &mut crate::fingerprint::Digest) {
        hash.numbers(&[self.core.temperature]);
        hash.word(self.core.resistors.len() as u64);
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
        if let Some(native) = &self.workspace.lock().unwrap().native {
            for ((recipe, _), arena) in self
                .core
                .recipes
                .iter()
                .zip(&mut native.pool.lock().unwrap().devices)
            {
                if arena.noise_capability() != zams_osdi::NoiseCapability::WhiteOnly
                    && !arena.supports_bsim4_noise()
                    && !Self::supports_psp_flicker(recipe, arena)?
                {
                    arena
                        .require_white_noise_declarations()
                        .map_err(native_error)?;
                }
            }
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
        autonomous: bool,
    ) -> Result<()> {
        if self.has_diode_flicker() {
            return Err(error(format!(
                "{analysis} does not support diode 1/f flicker noise"
            )));
        }
        self.require_native_white_declarations(autonomous)?;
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

    pub(crate) fn require_native_white_declarations(&self, autonomous: bool) -> Result<()> {
        if let Some(native) = &self.workspace.lock().unwrap().native {
            for arena in &mut native.pool.lock().unwrap().devices {
                if !autonomous && arena.noise_capability() == zams_osdi::NoiseCapability::WhiteOnly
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

    pub(crate) fn periodic_device_noise(
        &self,
        t: f64,
        bias: &[f64],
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
        let mut sources = self.hb_local_noise(bias)?;
        let workspace = self.workspace.lock().unwrap();
        let Some(native) = &workspace.native else {
            return Ok(sources);
        };
        for ((recipe, _), arena) in self
            .core
            .recipes
            .iter()
            .zip(&mut native.pool.lock().unwrap().devices)
        {
            let local: Vec<_> = arena
                .scatter()
                .local_to_external
                .iter()
                .map(|&row| bias[row as usize])
                .collect();
            let sample = arena.periodic_noise(&local, t).map_err(native_error)?;
            if let Some(pair) = sample.drain_gate {
                sources.push(NoiseSource {
                    rows: Vec::new(),
                    spectrum: NoiseSpectrum::DrainGate(pair),
                });
            }
            for white in sample.sources {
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
            if let Some(channel) = sample.bsim4_channel {
                let (p, n, law) = Self::bsim4_flicker(channel);
                sources.push(NoiseSource::between(p, n, NoiseSpectrum::PowerLaw(law)));
                continue;
            }
            if !Self::supports_psp_flicker(recipe, arena)? {
                return Err(error("unsupported colored HB OSDI noise"));
            }
            for (p, n, law) in Self::psp_flicker(arena, &local)? {
                sources.push(NoiseSource::between(p, n, NoiseSpectrum::PowerLaw(law)));
            }
        }
        Ok(sources)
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

    pub(crate) fn transient_device_noise(
        &self,
        bias: &[f64],
        mut flicker: Option<&mut Vec<(Node, Node, PowerLaw)>>,
    ) -> Result<Vec<(Node, Node, f64)>> {
        let mut sources = Vec::new();
        if let Some(laws) = &mut flicker {
            for d in &self.core.diodes {
                if d.kf != 0. {
                    laws.push((
                        d.p,
                        d.n,
                        PowerLaw {
                            pwr: d.kf * d.current(bias).abs().powf(d.af),
                            exp: 1.,
                        },
                    ));
                }
            }
        }
        for device in &self.core.devices {
            let local = terminal_bias(device.0.as_ref(), bias);
            if let Some(laws) = &mut flicker {
                laws.extend(device.flicker_sources(&local, bias.len())?);
            } else {
                device
                    .require_white(&local, bias.len(), "transient white noise")
                    .map_err(|e| error(format!("{FATAL_PREFIX} {e}")))?;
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
        use crate::noise::wiener;
        let Some(seed) = config.noise_seed() else {
            return Ok(0.);
        };
        let (t, end) = (interval.start, interval.end);
        let charge =
            |source, density: f64| k * ((0.5 * density).sqrt() * wiener(seed, source, t, end));
        self.scatter_white_noise(t, x, device_sources, None, history, |i, p| {
            charge(i, p) * config.noise_scale
        })
    }

    pub(crate) fn scatter_white_noise(
        &self,
        t: f64,
        x: &[f64],
        device_sources: &[(Node, Node, f64)],
        mut flicker: Option<&mut Vec<(Node, Node, PowerLaw)>>,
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
            let value = draw(2 * i as u64, density);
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
        let mut max_c2 = 0_f64;
        if !self.core.layouts.is_empty() {
            let workspace = self.workspace.lock().unwrap();
            let native = workspace.native.as_ref().unwrap();
            let mut arenas = native.pool.lock().unwrap();
            // Evaluate in independent arenas, then scatter in netlist order
            // so workers cannot change the order of floating-point additions.
            arenas.sample_white_noise(native.workers, x, t)?;
            let Arenas { devices, noise, .. } = &mut *arenas;
            let samples = noise
                .iter_mut()
                .flat_map(|slot| slot.get_mut().unwrap().samples.drain(..));
            for (i, (arena, sample)) in devices.iter_mut().zip(samples).enumerate() {
                if let Some(laws) = flicker
                    .as_mut()
                    .filter(|_| arena.noise_capability() == zams_osdi::NoiseCapability::Colored)
                {
                    if let Some(channel) = sample.bsim4_channel {
                        laws.push(Self::bsim4_flicker(channel));
                    } else {
                        let local: Vec<_> = arena
                            .scatter()
                            .local_to_external
                            .iter()
                            .map(|&row| x[row as usize])
                            .collect();
                        laws.extend(Self::psp_flicker(arena, &local)?);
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

    /// Descriptor selected at assembly, including resolution of generic BSIM cards.
    /// Instance indices follow the same order as [Self::dc_opvars].
    pub fn osdi_model_info(&self, instance: usize) -> Option<zams_osdi::ModelInfo<'_>> {
        let recipe = &self.core.recipes.get(instance)?.0;
        recipe
            .library
            .model_info()
            .find(|m| m.name.eq_ignore_ascii_case(&recipe.model))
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
        arena.dc_opvars(&local, names).map_err(native_error)
    }

    /// PSP103 exports vdss and ide (total drain current). Its polarity-normalized
    /// vgt and vsat distinguish cutoff (0), linear (1), and saturation (2).
    /// Other models use their native region code. With |Id| <= abstol the
    /// gm/|Id| ratio is unresolved.
    pub fn mos_operating_point(&self, instance: usize, x: &[f64]) -> Result<MosOperatingPoint> {
        let recipe = &self
            .core
            .recipes
            .get(instance)
            .ok_or_else(|| error("unknown OSDI instance index"))?
            .0;
        let psp = ["PSP103VA", "PSP103TVA", "PSPNQS103VA"]
            .iter()
            .any(|model| recipe.model.eq_ignore_ascii_case(model));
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
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Layout {
    node_mapping: Vec<u32>,
    internal: Vec<bool>,
    flow_slots: Vec<u32>,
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
}

impl Circuit {
    pub(crate) fn restore_tral_stats(&self, stats: crate::TralStats) {
        if let Some(native) = &mut self.workspace.lock().unwrap().native {
            native.reset_tral_stats(stats);
        }
    }
    pub(crate) fn decode_tral(&self, r: &mut crate::disk_io::Decoder<'_>) -> Result<TralImage> {
        let w = self.workspace.lock().unwrap();
        let native = w.native.as_ref().ok_or_else(crate::disk_io::invalid)?;
        let step = r.word()?;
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
        Ok(TralImage { step, anchors })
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
        // A lone reactive derivative dQ_i/dx_i on a private state cannot
        // transfer charge to another terminal. OpenVAF emits such absolute
        // states for laplace_* operators. Preserve Q_i across a jump.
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
                    && map.slot_class[col as usize] == zams_osdi::SlotClass::Internal
                    && column_entries[col as usize] == 1)
                    .then_some(row)
            })
            .collect();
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
            flow_slots: map
                .local_is_flow
                .iter()
                .enumerate()
                .filter_map(|(i, &flow)| flow.then_some(i as u32))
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

    pub(super) fn absolute_storage_rows(&self) -> impl Iterator<Item = usize> + '_ {
        self.layout
            .absolute_storage
            .iter()
            .map(|&slot| self.rows[slot as usize])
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
    pub(super) fn pattern(&self, pat: &mut Matrix, caps: &mut Vec<(Node, Node)>) {
        for row in self.absolute_storage_rows() {
            caps.push((Node(row), GROUND));
        }
        for (i, j, react) in self.entries() {
            if react {
                stamp(pat, i, j, 1.);
                caps.push((i, j));
            }
        }
    }
}

// Only tile ownership changes with worker speed. The pool publishes the
// borrows and joins all workers, so the counter only needs unique indices.
fn parallel_tiles<T: Send>(
    tiles: &mut [Mutex<T>],
    order: Option<&[usize]>,
    workers: usize,
    run: impl Fn(usize, &mut T) -> Result<()> + Sync,
) -> Result<()> {
    use std::sync::atomic::{AtomicUsize, Ordering};

    let count = order.map_or(tiles.len(), <[usize]>::len);
    let tile_id = |i: usize| order.map_or(i, |ids| ids[i]);
    let lanes = workers.min(count);
    if lanes <= 1 {
        return (0..count)
            .map(tile_id)
            .try_for_each(|id| run(id, tiles[id].get_mut().unwrap()));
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
        let id = tile_id(index);
        if let Err(err) = run(id, &mut tiles[id].lock().unwrap()) {
            // All lower IDs are already claimed. Report the earliest failing
            // device in netlist order, even if a later callback failed first.
            let mut first = failure.lock().unwrap();
            if first.as_ref().is_none_or(|(index, _)| id < *index) {
                *first = Some((id, err));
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
    fn evaluate(&mut self, x: &[f64], t: f64) -> Result<()> {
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
                arena
                    .white_noise(&self.local, t)
                    .map_err(|e| error(format!("{FATAL_PREFIX} {e}")))?,
            );
        }
        Ok(())
    }
}

const JOB: usize = 256;
type ArenaImage = (usize, zams_osdi::OsdiStateSnapshot);

// Images are in instance order, but stateless arenas can leave gaps.
// Split on the last device of each job so even a sparse history has
// disjoint ownership without requiring OsdiArena to be Sync.
fn arena_jobs<'a, T: 'a>(
    mut devices: &'a mut [OsdiArena],
    chunks: impl Iterator<Item = T> + 'a,
    last_index: impl Fn(&T) -> usize + 'a,
) -> impl Iterator<Item = (usize, &'a mut [OsdiArena], T)> + 'a {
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

pub(super) struct Arenas {
    pub(super) workers: usize,
    noise: Vec<Mutex<NoiseTile<'static>>>,
    pub(super) devices: Vec<OsdiArena>,
    // Every Newton invocation takes one iteration history, including
    // retries at identical time and bias with no state to restore.
    stage: std::cell::Cell<u64>,
    generation: u64,
    history_dependent: Vec<usize>,
    snapshot_devices: Vec<usize>,
    replayable_limiters: bool,
    // Alternate the accepted and trial images. A saved simulator snapshot
    // can pin either buffer, in which case its next writer allocates afresh.
    images: [Option<NativeImage>; 2],
}
impl Arenas {
    pub(super) fn new(devices: Vec<OsdiArena>) -> Self {
        Self {
            noise: Vec::new(),
            workers: 1,
            replayable_limiters: devices.iter().all(|a| a.purity_report().limiter_replays),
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
            devices,
            stage: Default::default(),
            generation: 0,
            images: [None, None],
        }
    }
    fn sample_white_noise(&mut self, workers: usize, x: &[f64], t: f64) -> Result<()> {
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
        let result = parallel_tiles(&mut tiles, None, workers, |_, tile| tile.evaluate(x, t));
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

    // Outputs from a non-repeatable callback depend on its private bytes.
    // Compare Newton candidates starting from the same device history.
    pub(super) fn iteration_history(&self) -> Vec<(usize, zams_osdi::OsdiStateSnapshot)> {
        self.stage.set(self.stage.get().wrapping_add(1));
        self.history_dependent
            .iter()
            .map(|&i| (i, self.devices[i].snapshot_states()))
            .collect()
    }
    pub(super) fn snapshots(&self) -> Vec<(usize, zams_osdi::OsdiStateSnapshot)> {
        self.snapshot_devices
            .iter()
            .map(|&i| (i, self.devices[i].snapshot_states()))
            .collect()
    }
    fn refresh(&mut self, images: &mut [ArenaImage]) -> Result<()> {
        let lanes = workers_for(self.workers.min(8), images.len(), JOB);
        let jobs = arena_jobs(&mut self.devices, images.chunks_mut(JOB), |slots| {
            slots.last().unwrap().0
        });
        parallel_jobs(jobs, lanes, |(offset, devices, slots)| {
            for (i, image) in slots {
                devices[*i - offset].snapshot_states_into(image);
            }
            Ok(())
        })
    }

    fn save_history(&mut self, images: &mut Vec<ArenaImage>, workers: usize) -> Result<()> {
        self.workers = workers;
        if images.len() == self.snapshot_devices.len() {
            return self.refresh(images);
        }
        let lanes = workers_for(workers.min(8), self.snapshot_devices.len(), JOB);
        if lanes == 1 {
            *images = self.snapshots();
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

    pub(super) fn native_snapshot(&mut self) -> NativeImage {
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
        image.unwrap()
    }
    pub(super) fn restore(&mut self, images: &[ArenaImage]) -> Result<()> {
        if images.is_empty() {
            return Ok(());
        }
        self.invalidate()?;
        let lanes = workers_for(self.workers.min(8), images.len(), JOB);
        let jobs = arena_jobs(&mut self.devices, images.chunks(JOB), |slots| {
            slots.last().unwrap().0
        });
        parallel_jobs(jobs, lanes, |(offset, devices, slots)| {
            for (i, image) in slots {
                devices
                    .get_mut(i.wrapping_sub(offset))
                    .ok_or_else(|| error("OSDI snapshot instance mismatch"))?
                    .restore(image)
                    .map_err(native_error)?;
            }
            Ok(())
        })
    }
    fn invalidate(&mut self) -> Result<()> {
        self.generation = self
            .generation
            .checked_add(1)
            .ok_or_else(|| error("OSDI state generation exhausted"))?;
        Ok(())
    }
}
pub(super) type ArenaPool = Arc<std::sync::Mutex<Arenas>>;
#[derive(Clone, Copy, PartialEq, Eq)]
enum Latency {
    Active,
    /// The first trial step after a full endpoint evaluation.
    StepLatent,
    /// At least one accepted step has already used this anchor.
    Latent,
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

struct Instance {
    local: Vec<f64>,
    slots: Arc<InstanceSlots>,
    eligible: bool,
    check_time: bool,
    same_as_previous: bool,
    gauge: Option<Arc<Gauge>>,
    // StepLatent starts with an accepted anchor. Once outside its region
    // this device stays Active through the endpoint residual check.
    latency: Latency,
    used_anchor: bool,
    init_on_wake: bool,
    limit_changed: bool,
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
    }

    fn new(
        l: &BoundLayout,
        slots: &Arc<InstanceSlots>,
        arenas: &[OsdiArena],
        i: usize,
        local: Vec<f64>,
    ) -> Self {
        let arena = &arenas[i];
        Self {
            gauge: Gauge::new(&arena.purity_report().gauge_slots, l.local_names()),
            check_time: arena.stamp_may_depend_on_time(),
            same_as_previous: i > 0 && arena.same_pure_setup(&arenas[i - 1]),
            eligible: arena.purity_report().time_independent
                && ((arena.num_states() == 0 && arena.purity_report().purity == Purity::Pure)
                    || (arena.stateless_instance() && arena.purity_report().periodic_memoryless())),
            latency: Latency::Active,
            used_anchor: false,
            init_on_wake: false,
            limit_changed: false,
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
        self.histogram[n] += 1;
    }
}

#[derive(Clone, Copy)]
struct TrialEvaluation<'a> {
    state: &'a TralTrial,
    exact: bool,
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
    at_endpoint: bool,
    hits: u64,
    // Hits followed by an exact residual, pending the stage decision.
    checking: u64,
    checked_unlimited: bool,
    same_stage_declines: u8,
}

struct BypassSlot {
    start: usize,
    end: usize,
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

struct BypassSlice<'a> {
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
                end += 6 * a.active_nodes() + 3 * a.scatter().jacobian.len();
                let report = a.purity_report();
                BypassSlot {
                    start,
                    end,
                    eligible: report.periodic_memoryless()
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
            standalone_radius: (8e-6 * (abstol / 1e-12).sqrt() * (vntol / 1e-6).sqrt())
                .clamp(4e-6, 25e-6),
            last: None,
            at_endpoint: false,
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
        self.at_endpoint = false;
    }

    fn prepare(&mut self, policy: Option<BypassPolicy>) -> BypassSlice<'_> {
        BypassSlice {
            slots: &mut self.slots,
            values: &mut self.values,
            reltol: self.reltol,
            policy,
        }
    }
}

impl<'a> BypassSlice<'a> {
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

    fn matches(&self, d: &mut Instance, req: &DeviceEvaluation<'_>) -> bool {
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
        for ((dv, &row), &old) in d
            .local
            .iter_mut()
            .zip(d.slots.rows.iter())
            .zip(&*self.values)
        {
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
        !slot.state_moved || d.local.iter().any(|&dv| dv != 0.)
    }

    // Residual probes can invalidate a tangent but never supply derivatives.
    // Only a native miss after a hit counts as a certification callback.
    fn observe(
        &mut self,
        d: &Instance,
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
            self.capture(d, req, out);
        } else {
            slot.valid &= slot.gmin == req.gmin.to_bits();
            slot.state_moved = slot.stateful;
            // A distant residual may advance the limiter beyond the range
            // where the stored tangent can safely be replayed.
            if slot.valid && slot.stateful {
                slot.valid = d.slots.rows.iter().zip(&*self.values).all(|(&row, &old)| {
                    (req.x[row] - old).abs() <= bypass_radius(self.reltol, old)
                });
            }
        }
        was_hit
    }

    fn capture(
        &mut self,
        d: &Instance,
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
        let (rows, jac) = self.values.split_at_mut(6 * n);
        let (v, rest) = rows.split_at_mut(n);
        for (v, &row) in v.iter_mut().zip(d.slots.rows.iter()) {
            *v = req.x[row];
        }
        // Slice copies preserve the native bit patterns, including -0.
        rest[..n].copy_from_slice(out.f);
        rest[n..2 * n].copy_from_slice(out.q);
        let (jr, rest) = jac.split_at_mut(out.jr.len());
        let jq = &mut rest[..out.jq.len()];
        jr.copy_from_slice(out.jr);
        jq.copy_from_slice(out.jq);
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
        let (rows, jac) = self.values.split_at_mut(6 * n);
        let (split, folded) = jac.split_at_mut(2 * (jac.len() / 3));
        let (jr, jq) = split.split_at(split.len() / 2);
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

struct DeviceEvaluation<'a> {
    trial: Option<TrialEvaluation<'a>>,
    x: &'a [f64],
    t: f64,
    flags: u32,
    gmin: f64,
    mode: EvalMode,
    need_jacobian: bool,
    affine_stamp: bool,
    combined: Option<f64>,
}
impl DeviceEvaluation<'_> {
    fn use_affine(&self, d: &Instance) -> bool {
        self.trial.is_some_and(|s| !s.exact) && d.latency != Latency::Active
    }

    #[inline]
    fn evaluate<'a>(
        &self,
        i: usize,
        arena: &'a mut OsdiArena,
        d: &mut Instance,
        batch_rows: Option<&[u32]>,
    ) -> Result<Option<zams_osdi::InstanceEvalOutput<'a>>> {
        if self.trial.is_some() {
            return self.evaluate_trial(i, arena, d, batch_rows);
        }
        self.mapped(arena, d, batch_rows, self.flags).map(Some)
    }

    fn mapped_stamp(&self) -> MappedStamp {
        match self.combined {
            Some(k) => MappedStamp::Transient(k),
            None if self.need_jacobian => MappedStamp::Newton,
            None => MappedStamp::Residual,
        }
    }

    #[inline]
    fn mapped<'a>(
        &self,
        arena: &'a mut OsdiArena,
        d: &mut Instance,
        batch_rows: Option<&[u32]>,
        flags: u32,
    ) -> Result<zams_osdi::InstanceEvalOutput<'a>> {
        // A stateless arena has no rollback image to invalidate a local
        // PSP chord. Fuse its derivatives at scatter during a trial so a
        // wake or retry always evaluates the current bias.
        let stamp = if self.trial.is_some() && self.combined.is_some() && arena.num_states() == 0 {
            MappedStamp::Newton
        } else {
            self.mapped_stamp()
        };
        let out = if let Some(rows) = batch_rows {
            arena.eval_mapped_stamp(self.x, rows, self.t, flags, self.gmin, stamp)
        } else if let MappedStamp::Transient(k) = stamp {
            for (v, &i) in d.local.iter_mut().zip(d.slots.rows.iter()) {
                *v = self.x[i];
            }
            arena.eval_transient_stamp(&d.local, self.t, flags, self.gmin, k)
        } else {
            arena.eval_dae_mapped(
                self.x,
                &d.slots.rows,
                self.t,
                flags,
                self.gmin,
                self.need_jacobian,
            )
        };
        out.map_err(native_error)
    }

    fn evaluate_trial<'a>(
        &self,
        i: usize,
        arena: &'a mut OsdiArena,
        d: &mut Instance,
        batch_rows: Option<&[u32]>,
    ) -> Result<Option<zams_osdi::InstanceEvalOutput<'a>>> {
        if let Some(trial) = self.trial.filter(|_| self.use_affine(d)) {
            if !self.affine_stamp {
                trial.state.image.as_ref().unwrap().anchors[i]
                    .as_ref()
                    .unwrap()
                    .affine(&d.local, &mut d.affine);
            }
            return Ok(None);
        }
        let capture = self.trial.filter(|s| {
            if !d.eligible || d.limit_changed || self.mode.analysis != Analysis::Tran {
                return false;
            }
            let endpoint = !self.mode.limit && self.t == s.state.end;
            d.latency == Latency::Active && endpoint
        });
        // Keep the limiter warm on a small excursion from a latent anchor.
        // INIT_LIM would forward-bias even a reverse-biased bulk junction.
        // ENABLE_LIM still applies to the actual device step.
        let mut flags = self.flags;
        if self.mode.limit && std::mem::take(&mut d.init_on_wake) && arena.num_states() > 0 {
            // Bound the branch motion independently of the user-set TRAL
            // radius, well inside the two-Vt knee at room temperature.
            const WARM_LIMITER_SPAN: f64 = 0.01;
            let nearby = self
                .trial
                .and_then(|trial| trial.state.image.as_ref())
                .and_then(|image| image.anchors[i].as_ref())
                .is_some_and(|anchor| {
                    anchor.gmin == self.gmin
                        && arena.purity_report().limiter_replays
                        && anchor.in_region(
                            self.x,
                            &d.slots.rows,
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
        let out = if capture.is_some() {
            // Only an anchor needs the bias after the callback.
            for (v, &i) in d.local.iter_mut().zip(d.slots.rows.iter()) {
                *v = self.x[i];
            }
            arena
                .eval_dae_with_gmin(&d.local, self.t, flags, self.gmin, true)
                .map_err(native_error)?
        } else {
            self.mapped(arena, d, batch_rows, flags)?
        };
        d.limit_changed |= out.limited;
        if let Some(s) = capture {
            d.candidate = (!out.limited).then(|| {
                Arc::new(Anchor::capture(
                    &d.local,
                    d.gauge.as_ref(),
                    &d.slots.static_slots,
                    &d.slots.charge_slots,
                    &out,
                    s.state.step,
                    self.gmin,
                ))
            });
        }
        Ok(Some(out))
    }
}

#[derive(Clone, Copy)]
pub(super) enum StampForm {
    Standalone,
    Absolute,
    Delta,
    TransientDelta(f64),
}

// Each row and each CSC slot has exactly one writer. Keep G and C separate:
// adding their sum to a device Jacobian would change its rounding.
#[derive(Debug, Default)]
struct LinearTerms {
    // Read the current frozen conductance by CSR slot, including after rollback.
    resist: Vec<(usize, usize)>,
    charge: Vec<(usize, f64)>,
}

#[derive(Debug)]
pub(super) struct LinearDeltaPlan {
    // CSR indices are columns. CSC indices are local to the destination chunk.
    resist: Vec<(usize, usize)>,
    offsets: Vec<usize>,
    csc: Vec<LinearTerms>,
}

impl LinearDeltaPlan {
    pub(super) fn new(native: &Native, linear: &[(usize, usize, usize)], rc: &RcStamp) -> Self {
        let mut offsets = vec![0; native.f.len() + 1];
        let mut resist = Vec::with_capacity(linear.len());
        let mut csc: Vec<_> = (0..native.jr.len().div_ceil(CHUNK_CSC))
            .map(|_| LinearTerms::default())
            .collect();
        for &(i, j, slot) in linear {
            resist.push((j, slot));
            offsets[i + 1] += 1;
            let dst = native.resist_csc[slot];
            csc[dst / CHUNK_CSC].resist.push((dst % CHUNK_CSC, slot));
        }
        for i in 0..native.f.len() {
            offsets[i + 1] += offsets[i];
        }
        for (slot, c) in rc.capacitance() {
            let dst = native.resist_csc[slot];
            csc[dst / CHUNK_CSC].charge.push((dst % CHUNK_CSC, c));
        }
        Self {
            resist,
            offsets,
            csc,
        }
    }
}

pub(super) struct Native {
    pub(super) pool: ArenaPool,
    pub(super) tral_stats: crate::TralStats,
    // Outside a trial every arena is active. Fold these passes into the
    // snapshot to avoid a serial device walk when TRAL is disabled.
    non_trial_passes: u64,
    arena_stats: Vec<TralArenaStats>,
    bypass: Option<BypassCache>,
    trial: Option<TralTrial>,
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
    pub(super) jr: Vec<f64>,
    charge_at_resist: Vec<usize>,
    jq_csc: Vec<f64>,
    resist_csc: Vec<usize>,
    charge_csc: Vec<usize>,
    // Scalar evaluation still needs the immutable reduction boundaries
    // when parallel scatter is disabled on a batched layout.
    plan: Arc<StampPlan>,
    colors: Option<scatter::Colors>,
    // Only empty job buffers survive between colored passes. The borrowed
    // numeric outputs stay in each arena's own scratch.
    stamps: scatter::Stamps,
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
    colors: Option<scatter::Colors>,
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
        let colors = (devices.len() >= 32)
            .then(|| scatter::Colors::build(&devices, a.dim(), a.nnz(), jq.nnz()))
            .flatten();
        Self {
            flow_pattern: flow.pattern.clone(),
            devices,
            colors,
        }
    }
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
        let arenas = pool.lock().unwrap();
        let devices = core
            .layouts
            .iter()
            .zip(&plan.devices)
            .enumerate()
            .map(|(i, (l, slots))| {
                Instance::new(l, slots, &arenas.devices, i, vec![0.; l.rows.len()])
            })
            .collect();
        let bypass = core
            .osdi_bypass()
            .then(|| BypassCache::new(core, &arenas.devices));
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
            bypass,
            trial: None,
            baseline: Baseline::default(),
            baseline_image: None,
            affine_stamp: false,
            combined_jacobian: false,
            tral_stats: Default::default(),
            non_trial_passes: 0,
            arena_stats: vec![TralArenaStats::default(); core.layouts.len()],
            linear_charge,
            local_charge: vec![0.; core.layouts.iter().map(|l| l.rows.len()).sum()],
            active_columns: Vec::with_capacity(n),
            marked_columns: vec![false; n],
            colors: plan.colors.clone(),
            stamps: plan
                .colors
                .as_ref()
                .map_or_else(Vec::new, scatter::Colors::stamps),
            plan,
            devices,
            resist_csc,
            charge_csc,
            charge_at_resist,
            jq_csc: vec![0.; jq.nnz() + 1],
            f: vec![0.; n],
            q: vec![0.; n],
            lr: vec![0.; n],
            lq: vec![0.; n],
            limiter_dirty: false,
            jr: vec![0.; a.nnz()],
            jq,
            jq_slots,
            x: vec![0.; n],
            time: 0.,
            analysis: Analysis::Dc,
            generation: None,
            has_jacobian: false,
            sample_affine: false,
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
    // Only used by private DC workers after validating all layouts. Snapshots
    // belong to the old arenas, even when the new cards have identical values.
    pub(super) fn replace_dc_arenas(&mut self, core: &Core, arenas: Vec<OsdiArena>) {
        self.discard_trial();
        self.residual_history.clear();
        self.chord_history.clear();
        for (i, (device, layout)) in self.devices.iter_mut().zip(&*core.layouts).enumerate() {
            let mut local = std::mem::take(&mut device.local);
            local.fill(0.);
            *device = Instance::new(layout, &device.slots, &arenas, i, local);
        }
        self.bypass = core.osdi_bypass().then(|| BypassCache::new(core, &arenas));
        *self.pool.lock().unwrap() = Arenas::new(arenas);
    }

    pub(super) fn reset_tral_stats(&mut self, totals: TralStats) {
        self.tral_stats = totals;
        self.non_trial_passes = 0;
        self.reset_bypass();
        if let Some(cache) = &mut self.bypass {
            for slot in &mut cache.slots {
                slot.hits = 0;
            }
        }
        self.arena_stats.fill(TralArenaStats::default());
    }

    pub(super) fn tral_arena_stats(&self) -> Vec<TralArenaStats> {
        self.arena_stats
            .iter()
            .enumerate()
            .map(|(i, s)| {
                let hits = self.bypass.as_ref().map_or(0, |b| b.slots[i].hits);
                TralArenaStats {
                    active_evals: s.active_evals + self.non_trial_passes - hits,
                    latent_hits: s.latent_hits + hits,
                }
            })
            .collect()
    }

    pub(super) fn discard_trial(&mut self) {
        self.reset_bypass();
        self.generation = None;
        self.sample_affine = false;
        self.trial = None;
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
        let step = image.map_or(1, |s| s.step + 1);
        for (i, d) in self.devices.iter_mut().enumerate() {
            let anchor = image.and_then(|s| s.anchors[i].as_ref());
            d.latency = match anchor {
                Some(a) if !sync && step - a.step <= u64::from(config.max_latent_steps) => {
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

    pub(super) fn has_latent(&self) -> bool {
        self.trial.is_some() && self.devices.iter().any(|d| d.latency != Latency::Active)
    }

    pub(super) fn wake_latent(&mut self) -> bool {
        if self.trial.is_none() {
            return false;
        }
        let mut woke = false;
        for d in &mut self.devices {
            if d.latency != Latency::Active {
                d.wake(&mut self.tral_stats);
                woke = true;
            }
        }
        if woke {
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
        let mut repaired: Option<crate::integrate::ChargeHistory> = None;
        let mut pool = self.pool.lock().unwrap();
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
                let native = pool.devices[i]
                    .eval_dae_with_gmin(&d.local, t, abi::ANALYSIS_TRAN, a.gmin, false)
                    .map_err(native_error)?;
                self.arena_stats[i].active_evals += 1;
                self.tral_stats.active_evals += 1;
                self.tral_stats.total_device_evals += 1;
                let values = if lag == 0 {
                    &mut *q
                } else {
                    &mut repaired.get_or_insert_with(|| history.clone())[history.len() - lag].q
                };
                Arc::make_mut(values)[start..offset].copy_from_slice(native.q);
            }
        }
        Ok(repaired)
    }
    pub(super) fn finish_trial(&mut self) -> Option<TralImage> {
        let TralTrial { image, step, .. } = self.trial.take()?;
        self.generation = None;
        if self.devices.iter().all(|d| d.latency != Latency::Active) {
            let mut image = image?;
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
        Some(TralImage { step, anchors })
    }

    pub(super) fn set_workers(&mut self, workers: usize) {
        self.workers = workers.max(1);
    }
    pub(super) fn record_timing(&self, timing: &mut NewtonTiming) {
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
        )
    }
    // Combined stamps may contain a local chord correction. Only a fresh
    // device evaluation without limiter history can supply an exact sample.
    fn full_newton_residual(&self, arenas: &Arenas) -> bool {
        self.bypass.is_none()
            && self.trial.is_none()
            && !self.combined_jacobian
            && arenas.snapshot_devices.is_empty()
    }

    // A retry or restored stateless snapshot can revisit the same stage
    // time without changing the arena generation.
    pub(super) fn reset_bypass(&mut self) {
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
        self.limiter_dirty && self.lr.iter().chain(&self.lq).any(|&v| v != 0.)
    }

    // A clean ENABLE_LIM stamp does not certify SAMPLE state writes, even
    // at identical bias. In particular, a replayable limiter may write a
    // different sign of zero. Only full_newton_residual excludes all state.
    pub(super) fn reuse_newton_residual(
        &mut self,
        t: f64,
        x: &[f64],
        y: &[f64],
        gmin: f64,
        arenas: &Arenas,
    ) -> bool {
        if !self.full_newton_residual(arenas)
            || self.limited
            || !same_state(x, y)
            || self.has_limit_correction()
        {
            return false;
        }
        // The direct solver may have folded linear terms and k*JQ into
        // JR. Publish only F, Q, local charges, scales and the step bound.
        self.has_jacobian = false;
        self.record_sample(t, y, Analysis::Tran, gmin, arenas);
        true
    }

    fn record_sample(&mut self, t: f64, x: &[f64], analysis: Analysis, gmin: f64, arenas: &Arenas) {
        self.generation = Some(arenas.generation);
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
            && !(self.certify() && self.sample_affine);
        if !current {
            // An unverified residual cannot become a hit in eval_stamp. Replay
            // its inputs so rechecking a stateful device advances it only once.
            if same {
                if !self.has_jacobian {
                    arenas.restore(&self.residual_history)?;
                }
                self.generation = None;
            }
            self.eval_locked(t, x, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
        }
        if let Some(cache) = &mut self.bypass {
            cache.at_endpoint = self.trial.is_none();
            cache.checked_unlimited = false;
        }
        Ok((current, stateful.then(|| arenas.native_snapshot())))
    }
    pub(super) fn capacitance(&self) -> Matrix {
        let mut matrix = self.jq.clone();
        for (e, v) in matrix.entries_mut().iter_mut().zip(&self.linear_charge) {
            e.1 += v;
        }
        matrix
    }
    pub(super) fn jacobian_at_csr_slot(&self, csr_slot: usize) -> f64 {
        self.jr[self.resist_csc[csr_slot]]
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

    // Outside TRAL the Newton stamp is already eligible. Within TRAL,
    // require a frozen affine network with no active Jacobian columns.
    pub(super) fn can_check_chord(&self) -> bool {
        self.trial.is_none() || self.active_columns.is_empty()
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
    ) -> Result<bool> {
        let trial = self.trial.as_mut().unwrap();
        self.tral_stats.total_device_evals += self.devices.len() as u64;
        if let Some(image) = &trial.image {
            let new_time = trial.checked_time_bits != Some(t.to_bits());
            let mut checked: Option<(&Anchor, zams_osdi::InstanceEvalOutput<'_>)> = None;
            for (i, ((d, anchor), arena)) in self
                .devices
                .iter_mut()
                .zip(image.anchors.iter())
                .zip(&mut arenas.devices)
                .enumerate()
            {
                if d.latency == Latency::Active {
                    checked = None;
                    continue;
                }
                let anchor = anchor.as_ref().unwrap();
                let mut inside =
                    mode.analysis == Analysis::Tran && !mode.init && anchor.gmin == gmin;
                let scatter = if inside && d.check_time && new_time {
                    // F or Q can change after the purity probes. At zero
                    // bias only a slope may change. Check the complete
                    // stamp once per distinct stage time.
                    // Parallel copies with identical setup and anchor bias
                    // can use the same probe. Validate each stamp separately.
                    if !d.same_as_previous
                        || !checked.as_ref().is_some_and(|(prev, _)| {
                            prev.rows
                                .iter()
                                .zip(&anchor.rows)
                                .all(|(a, b)| a[0].to_bits() == b[0].to_bits())
                        })
                    {
                        for (v, row) in d.local.iter_mut().zip(&anchor.rows) {
                            *v = row[0];
                        }
                        let out = arena
                            .eval_dae_with_gmin(&d.local, t, abi::ANALYSIS_TRAN, gmin, true)
                            .map_err(native_error)?;
                        self.arena_stats[i].active_evals += 1;
                        self.tral_stats.active_evals += 1;
                        self.tral_stats.total_device_evals += 1;
                        checked = Some((anchor, out));
                    }
                    let (_, out) = checked.as_ref().unwrap();
                    inside = anchor.matches_stamp(&d.slots.static_slots, out);
                    out.scatter
                } else {
                    checked = None;
                    arena.scatter()
                };
                if inside
                    && anchor.in_region(
                        x,
                        &d.slots.rows,
                        &scatter.local_is_flow,
                        &mut d.local,
                        !affine_stamp && !exact,
                        trial.config.rho_v,
                    )
                {
                    d.used_anchor |= !exact;
                } else {
                    d.wake(&mut self.tral_stats);
                    self.baseline.valid = false;
                }
            }
            trial.checked_time_bits = Some(t.to_bits());
        }
        for j in self.active_columns.drain(..) {
            self.marked_columns[j] = false;
        }
        let mut hits = 0;
        for (d, stats) in self.devices.iter().zip(&mut self.arena_stats) {
            if d.latency != Latency::Active {
                if exact {
                    stats.active_evals += 1;
                    self.tral_stats.certify_evals += 1;
                } else {
                    stats.latent_hits += 1;
                    hits += 1;
                }
                continue;
            }
            stats.active_evals += 1;
            for &j in &d.slots.columns {
                if !self.marked_columns[j] {
                    self.marked_columns[j] = true;
                    self.active_columns.push(j);
                }
            }
        }
        self.tral_stats.latent_hits += hits;
        self.tral_stats.active_evals += self.devices.len() as u64 - hits;
        Ok(hits != 0)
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
        let delta = matches!(form, StampForm::Delta | StampForm::TransientDelta(_));
        let exact = self.certify() && !need_jacobian;
        let bypass =
            self.bypass.is_some() && self.trial.is_none() && mode.analysis == Analysis::Tran;
        let stage = arenas.stage.get();
        if mode.analysis != Analysis::Tran {
            self.reset_bypass();
        }
        let mut policy = None;
        if let Some(cache) = self.bypass.as_mut().filter(|_| bypass) {
            // Consume the key before callbacks. Discard partial writes on
            // the next pass if an error prevents publishing a new key.
            let last = cache.last.take();
            if last.is_none() {
                for slot in &mut cache.slots {
                    slot.valid = false;
                }
            }
            cache.at_endpoint = false;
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
        if !mode.limit
            && !mode.init
            && !self.limited
            && self.same_sample(t, x, mode.analysis, gmin, arenas)
        {
            let stale = exact && self.sample_affine;
            if !bypass && !stale && (!need_jacobian || self.has_jacobian) {
                return Ok(());
            }
            // A Jacobian upgrade replaces the residual callback at this point.
            // Replay its input history so the device advances exactly once.
            if !self.has_jacobian {
                arenas.restore(&self.residual_history)?;
            }
        }
        let eval = crate::profiling::Stage::Eval.enter();
        let start = Instant::now();
        arenas.invalidate()?;
        // Replay these inputs for a Jacobian upgrade or endpoint recheck.
        if !mode.limit && (!need_jacobian || bypass) {
            arenas.save_history(&mut self.residual_history, self.workers)?;
        }
        // FIRST writes are valid only when no anchor can mask a device.
        // Combining derivatives is independent of that optimization. Use
        // the same per-descriptor rounding in scalar and colored trials.
        let colored = self.colors.is_some();
        let fresh = colored && self.trial.is_none();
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
        if !fresh {
            self.current_scale.fill(0.);
            self.f.fill(0.);
            self.q.fill(0.);
        }
        // Only limited passes write corrections. A fresh limited pass
        // overwrites every owned slot, even after a partial callback failure.
        if self.limiter_dirty && !(fresh && mode.limit) {
            self.lr.fill(0.);
            self.lq.fill(0.);
        }
        self.limiter_dirty = mode.limit;
        let incremental = !exact
            && self
                .trial
                .as_ref()
                .is_some_and(|s| s.config.enable_incremental_scatter);
        let affine_stamp = incremental && mode.limit && need_jacobian && !delta;
        let latent = if self.trial.is_some() {
            self.select_latent(t, x, mode, gmin, affine_stamp, exact, arenas)?
        } else {
            self.non_trial_passes += 1;
            self.tral_stats.total_device_evals += self.devices.len() as u64;
            self.tral_stats.active_evals += self.devices.len() as u64;
            false
        };
        let grain = if self.bypass.is_some() {
            self.colors.as_ref().map_or(64, scatter::Colors::grain)
        } else {
            64
        };
        let mut cache = self.bypass.as_mut().filter(|_| bypass);
        let mut slab = cache.as_mut().map(|cache| cache.prepare(policy));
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
            if !fresh {
                self.jr.fill(0.);
                if combined.is_none() {
                    jq.fill(0.);
                }
            }
        }
        let flags = match mode.analysis {
            Analysis::Ac => abi::ANALYSIS_AC,
            Analysis::Tran => abi::ANALYSIS_TRAN,
            Analysis::Dc => abi::ANALYSIS_DC | abi::ANALYSIS_STATIC,
        } | if mode.limit { abi::ENABLE_LIM } else { 0 }
            | if mode.init { abi::INIT_LIM } else { 0 };
        self.limited = false;
        let mut charges = self.local_charge.as_mut_slice();
        let request = DeviceEvaluation {
            trial: trial.map(|state| TrialEvaluation { state, exact }),
            x,
            t,
            flags,
            gmin,
            mode,
            need_jacobian,
            affine_stamp,
            combined,
        };
        let mut buffers = scatter::Buffers {
            flow: &mut self.f,
            lim: &mut self.lr,
            scale: &mut self.current_scale,
            charge: &mut self.q,
            qlim: &mut self.lq,
            jr: &mut self.jr,
            jq,
        };
        if let Some(colors) = &mut self.colors {
            let workers = workers_for(self.workers, self.devices.len(), grain);
            (self.limited, self.bound_step, hits, checked) = colors.run(
                &mut self.devices,
                &mut arenas.devices,
                &mut self.stamps,
                slab.take(),
                charges,
                buffers,
                workers,
                endpoint,
                &request,
            )?;
        } else {
            let mut scatter = |d: &Instance,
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

                // Keep LTE charges and flow scales for a possible exact
                // endpoint. Other direct stamps need only the Newton RHS.
                if !endpoint && matches!(form, StampForm::TransientDelta(_)) && mode.limit {
                    for (k, &i) in d.slots.rows.iter().enumerate() {
                        debug_assert_eq!(d.slots.charge_rows[k], Node(i));
                        dst.flow[i] += out.f[k];
                        dst.lim[i] += out.lim_rhs_resist[k];
                        dst.charge[i] += out.q[k];
                        dst.qlim[i] += out.lim_rhs_react[k];
                    }
                } else {
                    local.copy_from_slice(out.q);
                    for (k, &i) in d.slots.rows.iter().enumerate() {
                        dst.flow[i] += out.f[k];
                        dst.scale[i] += out.f[k].abs();
                        let row = d.slots.charge_rows[k];
                        inject(dst.charge, row, out.q[k]);
                        if mode.limit {
                            dst.lim[i] += out.lim_rhs_resist[k];
                            inject(dst.qlim, row, out.lim_rhs_react[k]);
                        }
                    }
                }
                if !need_jacobian {
                    return;
                }
                if let Some(k) = combined {
                    let mut reactive = d.slots.charge_slots.iter().peekable();
                    for &(src, slot) in &d.slots.static_slots {
                        let mut v = out.jr[src];
                        if !out.jq.is_empty() && reactive.next_if(|&&(j, _)| j == src).is_some() {
                            v += k * out.jq[src];
                        }
                        dst.jr[slot] += v;
                    }
                    return;
                }
                // Reactive slots are a descriptor-ordered subset. When
                // every entry carries both derivatives, stream them together
                // while keeping each reduction in its original order.
                if d.slots.static_slots.len() == d.slots.charge_slots.len() {
                    for (&(k, r), &(_, q)) in d.slots.static_slots.iter().zip(&d.slots.charge_slots)
                    {
                        dst.jr[r] += out.jr[k];
                        dst.jq[q] += out.jq[k];
                    }
                } else {
                    for &(k, slot) in &d.slots.static_slots {
                        dst.jr[slot] += out.jr[k];
                    }
                    for &(k, slot) in &d.slots.charge_slots {
                        dst.jq[slot] += out.jq[k];
                    }
                }
            };
            if let Some(order) = self.plan.colors.as_ref().filter(|_| trial.is_some()) {
                // Evaluate serially in netlist order, including error precedence.
                let mut outputs = Vec::with_capacity(self.devices.len());
                for (i, (arena, d)) in arenas.devices.iter_mut().zip(&mut self.devices).enumerate()
                {
                    outputs.push(request.evaluate(i, arena, d, None)?);
                }
                order.scalar_order(&mut buffers, &request, |range, local, dst| {
                    let mut local = &mut charges[local];
                    for i in range {
                        let d = &self.devices[i];
                        let (q, rest) = local.split_at_mut(d.slots.rows.len());
                        local = rest;
                        if let Some(out) = &outputs[i] {
                            scatter(d, out, q, dst);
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
                            scatter(d, &out, local, &mut buffers);
                        } else {
                            let out = arena
                                .eval_dae_mapped(
                                    x,
                                    &d.slots.rows,
                                    t,
                                    flags,
                                    gmin,
                                    request.need_jacobian,
                                )
                                .map_err(native_error)?;
                            checked += u64::from(entry.observe(d, &request, &out));
                            scatter(d, &out, local, &mut buffers);
                        }
                    } else if let Some(out) = request.evaluate(i, arena, d, None)? {
                        scatter(d, &out, local, &mut buffers);
                    }
                }
            }
        }
        if let Some(cache) = cache {
            self.tral_stats.active_evals -= hits;
            self.tral_stats.latent_hits += hits;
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
        // Both paths add anchors in instance order after the active
        // reduction, including the ordered private sums for shared rails.
        if latent {
            let mut charges = self.local_charge.as_mut_slice();
            for (i, d) in self.devices.iter().enumerate() {
                let (local, rest) = charges.split_at_mut(d.slots.rows.len());
                charges = rest;
                if !request.use_affine(d) {
                    continue;
                }
                let anchor = trial.unwrap().image.as_ref().unwrap().anchors[i]
                    .as_ref()
                    .unwrap();
                if let Some(h) = anchor.bound {
                    self.bound_step = self.bound_step.min(h);
                }
                if !affine_stamp {
                    for (((&r, &qr), &[f, q]), lq) in d
                        .slots
                        .rows
                        .iter()
                        .zip(&d.slots.charge_rows)
                        .zip(&d.affine)
                        .zip(local)
                    {
                        self.f[r] += f;
                        self.current_scale[r] += f.abs();
                        inject(&mut self.q, qr, q);
                        *lq = q;
                    }
                }
                if rebuild {
                    self.baseline
                        .add(anchor, &d.slots.rows, &d.slots.charge_rows);
                } else if let Some(k) = combined.filter(|_| !incremental) {
                    for term in &anchor.terms {
                        let mut v = term.jr;
                        if term.charge_slot.is_some() {
                            v += k * term.jq;
                        }
                        self.jr[term.static_slot] += v;
                    }
                } else if need_jacobian && !incremental {
                    for term in &anchor.terms {
                        self.jr[term.static_slot] += term.jr;
                        if let Some(slot) = term.charge_slot {
                            jq[slot] += term.jq;
                        }
                    }
                }
            }
        }
        if rebuild {
            self.baseline.valid = true;
        }
        if incremental && need_jacobian && !affine_stamp {
            let resist = self.jr.iter_mut().zip(&self.baseline.jr);
            if let Some(k) = combined {
                // Keep the reusable baseline split. A retry or a later
                // stage may use the same anchors with a different k.
                for ((v, &g), &slot) in resist.zip(&self.charge_at_resist) {
                    *v += g + k * self.baseline.jq[slot];
                }
            } else {
                for (v, base) in resist {
                    *v += base;
                }
                for (v, base) in jq.iter_mut().zip(&self.baseline.jq) {
                    *v += base;
                }
            }
        }
        if need_jacobian && !delta {
            for (e, &s) in self.jq.entries_mut().iter_mut().zip(&self.charge_csc) {
                e.1 = jq[s];
            }
        }
        self.eval_time += start.elapsed();
        if need_jacobian {
            self.newton_evals += 1;
        } else {
            self.residual_evals += 1;
        }
        self.has_jacobian = need_jacobian;
        if mode.limit || mode.init {
            self.generation = None;
        } else {
            self.sample_affine = !exact && self.has_latent();
            self.record_sample(t, x, mode.analysis, gmin, arenas);
        }
        Ok(())
    }
    /// Complete the transient Jacobian in the CSC buffer written by device
    /// scatter. This buffer is private to a limited Newton evaluation.
    pub(super) fn delta_system<const JACOBIAN: bool>(
        &mut self,
        rhs: &mut [f64],
        plan: &LinearDeltaPlan,
        base: &[(usize, f64)],
        charge: &ChargeModel,
        x: &[f64],
        (k, history): (f64, &[f64]),
    ) -> Result<()> {
        // Scatter (including the ordered private merge) has joined. RHS
        // and CSC chunks now have disjoint outputs and read only frozen data.
        let nnz = if JACOBIAN { self.jr.len() } else { 0 };
        let workers = workers_for(self.workers, rhs.len() * 2 + nnz, CHUNK_CSC);
        let rows = rhs
            .chunks_mut(CHUNK_ROWS)
            .enumerate()
            .map(|(i, r)| (false, i, r));
        let csc = self.jr[..nnz]
            .chunks_mut(CHUNK_CSC)
            .enumerate()
            .map(|(i, v)| (true, i, v));
        parallel_jobs(rows.chain(csc), workers, |(jac, index, values)| {
            if jac {
                let start = index * CHUNK_CSC;
                let chunk = &plan.csc[index];
                for &(dst, slot) in &chunk.resist {
                    values[dst] += base[slot].1;
                }
                for &(dst, c) in &chunk.charge {
                    values[dst] += k * c;
                }
                if k != 0. && !self.combined_jacobian {
                    for (v, &slot) in values.iter_mut().zip(&self.charge_at_resist[start..]) {
                        *v += k * self.jq_csc[slot];
                    }
                }
            } else {
                let start = index * CHUNK_ROWS;
                for (offset, b) in values.iter_mut().enumerate() {
                    let row = start + offset;
                    let range = plan.offsets[row]..plan.offsets[row + 1];
                    for &(j, slot) in &plan.resist[range] {
                        *b -= base[slot].1 * x[j];
                    }
                    *b += self.lr[row] - self.f[row];
                    charge.subtract_linear(row, x, k, b);
                    *b += k * (self.lq[row] - self.q[row]);
                    // A static sample can supply an empty history.
                    if let Some(h) = history.get(row) {
                        *b += h;
                    }
                }
            }
            Ok(())
        })
    }

    pub(super) fn resist(&self, a: &mut Matrix, rhs: &mut [f64], x: Option<&[f64]>) {
        for (i, b) in rhs.iter_mut().enumerate() {
            *b += self.lr[i] - self.f[i];
        }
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
    pub(super) fn snapshots(&self) -> Vec<(usize, zams_osdi::OsdiStateSnapshot)> {
        self.pool.lock().unwrap().snapshots()
    }
    pub(super) fn restore(&mut self, s: &[(usize, zams_osdi::OsdiStateSnapshot)]) -> Result<()> {
        let mut arenas = self.pool.lock().unwrap();
        if let Some(cache) = &mut self.bypass {
            // The integrator hands back the just-sampled image even on
            // ordinary forward steps. No limiter history changes in that
            // case. Every actual restore discards the cached tangents.
            if cache.at_endpoint
                && self.generation == Some(arenas.generation)
                && arenas.images[0]
                    .as_deref()
                    .is_some_and(|image| std::ptr::eq(image, s))
            {
                cache.at_endpoint = false;
                return Ok(());
            }
            cache.reset();
        }
        arenas.workers = self.workers;
        arenas.restore(s)
    }
}

#[cfg(test)]
use crate::mock_fixture;

#[cfg(test)]
#[path = "osdi/qualification_tests.rs"]
mod qualification_tests;

#[cfg(test)]
#[path = "osdi/tral_tests.rs"]
mod tral_tests;

#[cfg(test)]
mod tests {
    use super::mock_fixture::mock_mos;
    use super::*;
    use crate::{api::*, AnalogSolverBridge, Config, Simulator};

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
            (0.5e-6, 2e-6, 4e-12),
            (2e-6, 3e-6, 6e-12),
            (2e-6, 3e-6, 6e-12),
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
        let build = |terminal: &str| -> Result<Circuit> {
            let mut deck = crate::parse_spice_str(&format!(
                "worker slots\nRa a 0 1k\nRd d 0 1k\nRb b 0 1k\nVg g 0 1\n.model dut mos4\nM1 d g 0 0 dut\nS1 g {terminal} g 0 sw\n.model sw SW(ron=1 roff=1meg)"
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
        c.switch_mut(0).n = c.node("b").unwrap();
        let rebound = slots(&c.worker_clone()?);
        let reference = slots(&build("b")?);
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
        assert_eq!(history[out.0], crate::noise::wiener(7, 2, 0., end));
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
            (0.5 * density).sqrt() * crate::noise::wiener(7, 2, 0., end)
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
        // Each native internal follows its terminals and precedes the next
        // voltage source branch. A collapsed drain consumes no additional row.
        for (i, cell) in ["xa", "xb", "xc", "xd"].iter().enumerate() {
            let drain = compact.node(&format!("{cell}.drain")).unwrap();
            let di = compact.osdi_node(i, "di").unwrap();
            assert_eq!(di.0, drain.0 + usize::from(i != 2));
            assert_eq!(Some(di), flat.osdi_node(i, "di"));
            let branch = format!("{cell}.vsense");
            assert_eq!(compact.branch(&branch), Some(Node(di.0 + 2)));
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
        assert_eq!(nominal, [50., 50., 50., 10., 10., 10., 30.].map(Some));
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
        let handle = &first.libraries.loaded[0];
        assert_eq!(handle.sha256(), Some(digest.as_str()));
        assert!(
            matches!(build(&mut cache, &bad), Err(e) if e.to_string().contains("SHA-256 mismatch"))
        );
        let again = build(&mut cache, &good)?;
        assert!(Arc::ptr_eq(handle, &again.libraries.loaded[0]));

        let mut worker = DeckModelCache::default();
        assert!(worker
            .register_library_with_sha256(&path, handle, Some(&wrong))
            .is_err());
        assert!(worker.library(&path).is_none());
        worker.register_library_with_sha256(&path, handle, Some(&digest))?;
        assert!(worker.library_with_sha256(&path, Some(&wrong)).is_err());
        assert!(build(&mut worker, &bad).is_err());
        let legacy = unsafe { deck.circuit_builder_cached(&mut worker)? };
        assert!(Arc::ptr_eq(handle, &legacy.libraries.loaded[0]));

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
        assert!(Arc::ptr_eq(handle, &direct.libraries.loaded[0]));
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
        super::super::condense::tests::compare(delayed_resistor("tnom")?, true, false)
    }

    #[test]
    fn condense_osdi_private_rows_chords_and_tral() -> Result<()> {
        super::super::condense::tests::devices(delayed_resistor("series2")?, 256, 0)
    }

    #[test]
    fn condense_osdi_few_devices_and_300_chains() -> Result<()> {
        super::super::condense::tests::devices(delayed_resistor("series2")?, 8, 600)
    }

    #[test]
    fn condense_osdi_whole_device_limits_and_ic() -> Result<()> {
        super::super::condense::tests::enrollment(delayed_resistor("series7")?, 7)?;
        super::super::condense::tests::enrollment(delayed_resistor("series9")?, 9)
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
    fn thermal_rows_use_energy_tolerances_and_skip_electrical_gmin() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        unsafe { builder.load_osdi_library(mock_fixture::compile_mock("domains"))? };
        let pins = [builder.node("p"), GROUND, builder.node("theta")];
        builder.add_osdi_instance("domains", &[], &[], &[], &pins, 27.)?;
        let map = builder.arenas[0].scatter();
        let local = map.node_mapping[2] as usize;
        let flow = map.external_node(4).unwrap() as usize;
        let c = builder.build()?;
        let theta = pins[2].0;
        let p = pins[0].0;
        let dim = c.initial().len();
        for row in [theta, dim + local] {
            assert!(c.has_charge_storage(row));
            assert_eq!(c.flow_atol(row), 1e-9);
            assert_eq!(c.thermal_charge_atol(row), 1e-12);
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
            (theta, 0.5e-12, true),
            (theta, 2e-12, false),
            (p, 0.5e-12, false),
        ] {
            let mut target = zero.clone();
            target[row] = mismatch;
            let eq = Equation::Jump(JumpCharge::fixed(&target), &[]);
            w.stamp(&c, 0., &zero, eq);
            assert!(w.projection.differential.contains(&row));
            assert_eq!(
                c.native_balanced(0., &zero, eq, &mut w, &mut None)?,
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
            (theta, 0.5e-12, true),
            (theta, 2e-12, false),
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
            assert_eq!(run(1)?, run(20)?, "{count} devices");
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
        let run = |c: &Circuit, workers| -> Result<Vec<u64>> {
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
                    analysis: Analysis::Tran,
                    init: false,
                    limit,
                };
                n.eval_stamp(1e-9, &x, mode, 1e-12, limit, &mut arenas, form)?;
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
        assert_eq!(run(&circuit.worker_clone()?, 1)?, run(&circuit, 20)?);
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
        let nodes: Vec<_> = (0..=20 * 64 + 3)
            .map(|i| b.node(&format!("g{i}")))
            .collect();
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
        for workers in [1, 20] {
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
            assert!(n
                .stamps
                .iter_mut()
                .all(|slot| slot.get_mut().unwrap().is_idle()));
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
        assert_eq!(
            mos_transient_bits(c.worker_clone()?, 1)?,
            mos_transient_bits(c.worker_clone()?, 20)?
        );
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
                init: false,
                limit: true,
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
            analysis: Analysis::Tran,
            init: false,
            limit: true,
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
                    let reused = allow_reuse && n.reuse_newton_residual(1., &x, &x, gmin, &arenas);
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
        assert!(c.core.flow_branches.get().is_some());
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
        let sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        let initial = hidden(&c);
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
            let advanced = hidden(&c);
            assert_ne!(advanced, initial);
            assert_eq!(*speculative.get_or_insert(advanced), advanced);
            bridge.invalidate(generation + 1, &[0])?;
            assert_eq!(bridge.simulator().time, 0.);
            assert_eq!(hidden(&c), initial);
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
