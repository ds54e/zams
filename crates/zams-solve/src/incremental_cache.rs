//! Content-addressed continuation at an accepted transient boundary.
//!
//! Use the same explicit stop at the prefix in both runs. A change to the
//! mesh before that stop (including a source-dependent step limit) is an
//! input change. Supply external events in execution order, including ties.
//! The caller must keep the run inputs fixed through capture. Ordinary disk
//! restarts still require the entire original source schedule.

use crate::{
    disk_io::{Decoder, Encoder},
    error,
    fingerprint::Digest,
    fnv1a,
    linear::Backend,
    Circuit, Config, Node, ReducedPreset, Result, Simulator, Source, FNV_OFFSET, GROUND,
};
use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet},
    fs::{self, File, OpenOptions},
    io::{self, BufRead, Read, Write},
    path::{Path, PathBuf},
    sync::{Arc, Mutex, OnceLock, Weak},
    time::{Duration, SystemTime},
};
use zams_api::{PhysTime, SvTick};

/// Inputs outside the assembled circuit and effective solver configuration.
/// Supply the original temperatures in degrees C (before Kelvin conversion)
/// and any additional model receipts in stable binding order. Resident OSDI
/// libraries are always hashed directly from their verified receipts.
#[derive(Clone, Debug)]
pub struct PrefixInputs<'a> {
    pub solver_version: &'a str,
    /// Defaults to ZAMS_BUILD_SHA or the package version. Without a supplied
    /// build identifier the key also covers the running executable.
    pub build_fingerprint: &'a str,
    /// Scheduling mode. The circuit's cx/ax/mx preset is bound separately.
    pub solver_mode: &'a str,
    pub dc: bool,
    pub temperature: f64,
    pub tnom: f64,
    pub osdi_sha256: &'a [[u8; 32]],
    /// Seconds and canonical event bytes, including target and value.
    pub digital_events: &'a [(f64, &'a [u8])],
    /// Set for coupled checkpoints. Event-only analog callers leave this unset.
    pub runner: Option<RunnerIdentity<'a>>,
    /// Additional canonical static inputs, e.g. external model options.
    pub extra: &'a [u8],
}

impl Default for PrefixInputs<'_> {
    fn default() -> Self {
        Self {
            solver_version: env!("CARGO_PKG_VERSION"),
            build_fingerprint: option_env!("ZAMS_BUILD_SHA").unwrap_or(env!("CARGO_PKG_VERSION")),
            solver_mode: "single-rate",
            dc: true,
            temperature: 27.,
            tnom: 27.,
            osdi_sha256: &[],
            digital_events: &[],
            runner: None,
            extra: &[],
        }
    }
}

impl<'a> PrefixInputs<'a> {
    pub fn with_build_fingerprint(mut self, fingerprint: &'a str) -> Self {
        self.build_fingerprint = fingerprint;
        self
    }

    pub fn with_solver_mode(mut self, mode: &'a str) -> Self {
        self.solver_mode = mode;
        self
    }
}

#[derive(Clone, Copy, Debug)]
pub struct RunnerIdentity<'a> {
    pub protocol_version: u32,
    /// Stable receipt for the RTL, top, port layout and runner semantics.
    pub design_id: &'a [u8],
}

// The same framing is used for the cache and live controller checkpoints.
// Preserve event order (including ties), binary64 time and arbitrary payloads.
const EVENT_DOMAIN: &[u8] = b"zams/digital-events/v1";

fn event_digest(time: f64, events: &[(f64, &[u8])]) -> Result<Cow<'static, str>> {
    let mut w = Encoder(Vec::new());
    let mut previous = 0.;
    for &(at, event) in events {
        if !at.is_finite() || at < previous {
            return Err(error("invalid or unordered digital event"));
        }
        previous = at;
        if at <= time {
            if w.0.is_empty() {
                w.0.extend_from_slice(EVENT_DOMAIN);
            }
            w.digital_event(at, event);
        }
    }
    if w.0.is_empty() {
        static EMPTY: OnceLock<String> = OnceLock::new();
        return Ok(Cow::Borrowed(EMPTY.get_or_init(|| {
            sha256::digest(EVENT_DOMAIN).expect("fixed event domain")
        })));
    }
    sha256::digest(w.0.as_slice())
        .map(Cow::Owned)
        .map_err(cache_error)
}

/// Hosts without procfs supply the executable to hash for local builds.
#[cfg(not(target_os = "linux"))]
static HOST_IMAGE: OnceLock<PathBuf> = OnceLock::new();
#[cfg(not(target_os = "linux"))]
pub fn set_host_executable(path: PathBuf) {
    let _ = HOST_IMAGE.set(path);
}

fn build_identity() -> Result<&'static str> {
    if let Some(sha) = option_env!("ZAMS_BUILD_SHA") {
        return Ok(sha);
    }
    // Same-version development builds must not share prefixes. Hash once
    // per process and fail closed if the image cannot be read.
    static IMAGE: OnceLock<io::Result<String>> = OnceLock::new();
    IMAGE
        .get_or_init(|| {
            #[cfg(target_os = "linux")]
            let image = File::open("/proc/self/exe")?;
            #[cfg(not(target_os = "linux"))]
            let image = File::open(HOST_IMAGE.get().ok_or_else(|| {
                io::Error::other("host executable unavailable for build fingerprint")
            })?)?;
            sha256::digest(io::BufReader::new(image))
        })
        .as_deref()
        .map_err(|e| error(format!("build fingerprint: {e}")))
}

#[derive(Clone, Debug, Eq, PartialEq, Hash)]
struct DigitalBinding {
    protocol_version: u32,
    events_sha256: String,
}

/// Lowercase SHA-256. Filenames can only be constructed from computed keys.
#[derive(Clone, Debug, Eq, PartialEq, Hash)]
pub struct PrefixCacheKey {
    hex: String,
    time_bits: u64,
    workers: u64,
    digital: Option<DigitalBinding>,
}

impl PrefixCacheKey {
    /// Fingerprint the initialized simulator's inputs, independent of its
    /// current solution. The prefix includes events exactly at `time`.
    pub fn compute(sim: &Simulator, time: f64, inputs: &PrefixInputs<'_>) -> Result<Self> {
        Self::compute_with_policy(sim, time, inputs, &sim.circuit.solver_policy()?)
    }

    pub(crate) fn compute_with_policy(
        sim: &Simulator,
        time: f64,
        inputs: &PrefixInputs<'_>,
        policy: &zams_api::SolverPolicy,
    ) -> Result<Self> {
        let (mut w, digital) = Self::encode_prefix(sim, time, inputs, policy)?;
        if let Some(tag) = sim.circuit.stale_lu_band_tag(sim.config.sparse_lu_mode) {
            w.words(&tag);
        }
        Ok(Self {
            hex: sha256::digest(w.0.as_slice()).map_err(cache_error)?,
            time_bits: time.to_bits(),
            workers: sim.config.osdi_workers as u64,
            digital,
        })
    }

    fn encode_prefix(
        sim: &Simulator,
        time: f64,
        inputs: &PrefixInputs<'_>,
        policy: &zams_api::SolverPolicy,
    ) -> Result<(Encoder, Option<DigitalBinding>)> {
        if !time.is_finite()
            || time < 0.
            || inputs.solver_version.trim().is_empty()
            || inputs.build_fingerprint.trim().is_empty()
            || inputs.solver_mode.trim().is_empty()
            || !inputs.temperature.is_finite()
            || !inputs.tnom.is_finite()
        {
            return Err(error("invalid prefix cache inputs"));
        }
        let mut w = Encoder(Vec::with_capacity(1024));
        w.blob(b"zams/prefix/v7");
        w.blob(env!("CARGO_PKG_VERSION").as_bytes());
        w.blob(inputs.solver_version.as_bytes());
        w.blob(inputs.build_fingerprint.as_bytes());
        w.blob(build_identity()?.as_bytes());
        w.blob(inputs.solver_mode.as_bytes());
        w.float(time);
        w.flag(inputs.dc);
        w.flag(sim.circuit.implicit_ptc);
        w.flag(sim.circuit.latch_scc);
        w.flag(sim.circuit.dc_block_local);
        w.flag(sim.circuit.tight_initial_dc);
        w.float(inputs.temperature);
        w.float(inputs.tnom);
        w.blob(inputs.extra);
        if let Some(history) = &sim.circuit.terminal_history {
            history.encode_prefix_pins(&mut w);
        }
        w.blob(b"solver");
        match sim.circuit.reduced_preset {
            None => w.blob(b"cx"),
            Some(ReducedPreset::Ax) => {
                w.blob(b"ax");
                if sim
                    .circuit
                    .ax_static_qr_active_with(sim.config.reduced_newton)
                {
                    w.blob(b"AXQR0001");
                }
            }
            Some(ReducedPreset::Mx { reference_max_step }) => {
                w.blob(b"mx");
                w.float(reference_max_step);
            }
        }
        encode_config(&sim.config, &mut w);
        encode_policy(sim, policy, &mut w)?;
        w.blob(b"circuit");
        encode_circuit(&sim.circuit, time, &mut w)?;
        w.blob(b"osdi");
        w.word(inputs.osdi_sha256.len() as u64);
        for sha in inputs.osdi_sha256 {
            w.blob(sha);
        }
        w.blob(b"digital");
        let events_sha256 = event_digest(time, inputs.digital_events)?;
        w.blob(events_sha256.as_bytes());
        w.flag(inputs.runner.is_some());
        let digital = if let Some(runner) = inputs.runner {
            if runner.protocol_version != 3 || runner.design_id.is_empty() {
                return Err(error("invalid digital runner identity"));
            }
            w.word(DigitalCheckpointEnvelope::SCHEMA_VERSION.into());
            w.word(runner.protocol_version.into());
            w.blob(runner.design_id);
            Some(DigitalBinding {
                protocol_version: runner.protocol_version,
                events_sha256: events_sha256.into_owned(),
            })
        } else {
            None
        };
        Ok((w, digital))
    }

    pub fn as_hex(&self) -> &str {
        &self.hex
    }
}

fn encode_config(c: &Config, w: &mut Encoder) {
    w.flag(c.spd_ldlt);
    if c.spd_ldlt {
        w.word(crate::sparse_lu::ldl::FINGERPRINT);
    }
    w.words(&[
        c.method as u64,
        c.errpreset as u64,
        c.sparse_lu_mode as u64,
        c.chord_depth.into(),
        c.osdi_workers as u64,
        c.step_ladder_policy as u64,
    ]);
    for flag in [
        c.uic,
        c.condense,
        c.reduced_newton,
        c.reduced_step_control,
        c.observe_trajectory_hash,
        c.keep_noise_clock,
        c.noise_flicker,
        c.step_ladder,
        c.adaptive,
    ] {
        w.flag(flag);
    }
    if c.reduced_newton {
        w.word(crate::circuit::PASSIVE_BORDER_TAG);
    }
    // Preserve legacy keys when step policy follows the Newton selection.
    if c.mx_step_policy
        .is_some_and(|enabled| enabled != c.reduced_newton)
    {
        w.word(u64::from_le_bytes(*b"MXSTEP01"));
    }
    if c.sqrt2_ladder() {
        w.word(u64::from_le_bytes(*b"SQRT2GR1"));
    }
    w.floats(&[
        c.max_step,
        c.min_step,
        c.initial_step,
        c.rtol,
        c.atol,
        c.noise_scale,
    ]);
    for option in [
        c.trtol.map(f64::to_bits),
        c.chgtol.map(f64::to_bits),
        c.white_noise_seed,
        c.noise_fmax.map(f64::to_bits),
        c.noise_stop.map(f64::to_bits),
    ] {
        w.flag(option.is_some());
        if let Some(value) = option {
            w.word(value);
        }
    }
    if let Some(low) = c.noise_fmin {
        w.word(u64::from_le_bytes(*b"NOISEMIN"));
        w.float(low);
    }
    w.word(c.noise_names.len() as u64);
    for name in c.noise_names.iter() {
        w.blob(name.as_bytes());
    }
    w.flag(c.tral.is_some());
    if let Some(tral) = c.tral {
        w.float(tral.rho_v);
        w.word(tral.max_latent_steps.into());
        w.flag(tral.enable_incremental_scatter);
        w.flag(tral.certify);
    }
    match &c.backend {
        Backend::Auto => w.word(0),
        Backend::Sparse => w.word(1),
        Backend::Schur {
            border,
            num_workers,
        } => {
            w.word(2);
            w.word(*num_workers as u64);
            w.word(border.len() as u64);
            for &i in border {
                w.word(i as u64);
            }
        }
    }
}

// Use the existing receipt implementation, also used by circuit_fork.
#[expect(
    clippy::duplicate_mod,
    reason = "circuit_fork keeps its SHA-256 module private"
)]
#[path = "../../zams-cli/src/compile/sha256.rs"]
mod sha256;

impl Encoder {
    fn digital_event(&mut self, at: f64, payload: &[u8]) {
        self.float(at);
        self.blob(payload);
    }

    fn words(&mut self, values: &[u64]) {
        self.word(values.len() as u64);
        for &v in values {
            self.word(v);
        }
    }

    fn nodes(&mut self, nodes: &[Node]) {
        self.word(nodes.len() as u64);
        for &node in nodes {
            self.word(if node == GROUND {
                u64::MAX
            } else {
                node.0 as u64
            });
        }
    }

    fn optional_float(&mut self, value: Option<f64>) {
        self.flag(value.is_some());
        if let Some(v) = value {
            self.float(v);
        }
    }
}

impl Circuit {
    /// Resolve against the optimized, assembled circuit. Neither output selection
    /// nor worker scheduling is part of the numerical policy.
    pub fn resolved_policy(&self, config: &Config) -> Result<zams_api::ResolvedSolverPolicy> {
        self.policy_for(config, &self.solver_policy()?)
    }

    fn policy_for(
        &self,
        config: &Config,
        policy: &zams_api::SolverPolicy,
    ) -> Result<zams_api::ResolvedSolverPolicy> {
        use zams_api::solvpol2 as p;
        let crate::PolicyInputs {
            preset,
            cmin,
            v_bypass,
            tighten_initial_dc,
            mx_lumping,
            fold,
            prune_stubs,
            rc_fmax,
            ngspice_compat,
            strict_dc_float,
            shunt_policy,
        } = config.policy_inputs;
        let core = CoreFingerprint::get(&self.core)?;
        let mx_step_policy = match self.reduced_preset {
            Some(ReducedPreset::Ax) => p::MxStepPolicy::Ax,
            Some(ReducedPreset::Mx { reference_max_step }) => {
                p::MxStepPolicy::Mx { reference_max_step }
            }
            None if config.mx_step_policy == Some(true) => p::MxStepPolicy::Ax,
            None => p::MxStepPolicy::Off,
        };
        let tral = self.tral.map(|t| p::TralPolicy {
            rho_v: t.rho_v,
            max_latent_steps: t.max_latent_steps,
            enable_incremental_scatter: t.enable_incremental_scatter,
            certify: t.certify,
        });
        Ok(p::ResolvedSolverPolicy {
            preset,
            method: match config.method {
                crate::Method::TrBdf2 => p::Method::TrBdf2,
                crate::Method::Trapezoidal => p::Method::Trapezoidal,
                crate::Method::SpiceTrap => p::Method::SpiceTrap,
                crate::Method::Gear2 => p::Method::Gear2,
                crate::Method::BackwardEuler => p::Method::BackwardEuler,
            },
            errpreset: match config.errpreset {
                crate::ErrPreset::Moderate => p::ErrPreset::Moderate,
                crate::ErrPreset::Conservative => p::ErrPreset::Conservative,
                crate::ErrPreset::Liberal => p::ErrPreset::Liberal,
            },
            reltol: config.rtol,
            abstol: self.newton_tolerances()[1],
            vntol: config.atol,
            chgtol: config.chgtol,
            trtol: config.trtol,
            max_step: config.max_step,
            max_step_scale: if matches!(mx_step_policy, p::MxStepPolicy::Mx { .. }) {
                policy.env.max_step
            } else {
                1.
            },
            cmin,
            uic: config.uic,
            v_bypass,
            adapter_mode: policy.adapter,
            step_ladder: if !config.step_ladder {
                p::StepLadder::Off
            } else if config.sqrt2_ladder() {
                p::StepLadder::Sqrt2
            } else {
                p::StepLadder::EighthOctave
            },
            chord_depth: config.chord_depth,
            mx_step_policy,
            tighten_initial_dc,
            mx_lumping,
            tral,
            reduced_newton: config.reduced_newton,
            fold,
            prune_stubs,
            rc_fmax,
            dormancy: policy.adapter == zams_api::AdapterMode::Vx,
            sparse_lu_mode: match config.sparse_lu_mode {
                crate::SparseLuMode::CrossStageRefactor => p::SparseLuMode::CrossStageRefactor,
                crate::SparseLuMode::FullFactorPerStage => p::SparseLuMode::FullFactorPerStage,
                crate::SparseLuMode::StaleLuGmres => p::SparseLuMode::StaleLuGmres,
            },
            ordering_policy: match config.ordering_policy {
                crate::OrderingPolicy::AmdDefault => p::OrderingPolicy::AmdDefault,
                crate::OrderingPolicy::NestedDissection => p::OrderingPolicy::NestedDissection,
                crate::OrderingPolicy::AutoPex => p::OrderingPolicy::AutoPex,
            },
            fast_residual: zams_osdi::MappedStamp::fast_residual_enabled(config.reduced_newton),
            ngspice_compat,
            strict_dc_float,
            shunt_policy,
            topology_digest: core.topology,
            artifact_digest: core.artifacts,
        })
    }

    pub(crate) fn policy_record(
        &self,
        config: &Config,
        policy: &zams_api::SolverPolicy,
    ) -> Result<Vec<u8>> {
        zams_api::encode_solvpol2(&self.policy_for(config, policy)?).map_err(error)
    }
}

fn encode_policy(sim: &Simulator, policy: &zams_api::SolverPolicy, w: &mut Encoder) -> Result<()> {
    let circuit = &sim.circuit;
    // Channel models, switches, drivers and transitions use the checkpoint
    // encoding, starting *after* the core that includes future source edges.
    let (mut layout, mut params) = circuit.checkpoint_key_from((FNV_OFFSET, FNV_OFFSET), true);
    circuit.hash_evolution(&mut layout);
    layout.word(sim.guards.len() as u64);
    for guard in sim.guards.iter() {
        guard.hash_definition(&mut layout, &mut params)?;
    }
    circuit.hash_probe_eligibility(&mut params);
    w.words(&[layout.0, params.0]);
    // Disk restart replaces the destination's probes, including accumulated
    // charge and minima. Bind the ordered definitions, never their live state.
    w.word(sim.current_probes.len() as u64);
    for probe in sim.current_probes.iter() {
        w.nodes(&[probe.p, probe.n]);
        w.float(probe.conductance);
    }
    {
        let observations = circuit.observations.bindings.lock().unwrap();
        w.flag(observations.full);
        w.word(observations.rows.len() as u64);
        for &row in &observations.rows {
            w.word(row as u64);
        }
    }
    w.flag(circuit.fast_solve());
    w.flag(circuit.checkpoint_osdi_bypass());
    w.flag(zams_osdi::MappedStamp::fast_residual_enabled(
        sim.config.reduced_newton,
    ));
    w.flag(circuit.tral.is_some());
    if let Some(t) = circuit.tral {
        w.float(t.rho_v);
        w.word(t.max_latent_steps.into());
        w.flag(t.enable_incremental_scatter);
        w.flag(t.certify);
    }
    w.optional_float(circuit.interior_probe_radius(sim.config.condense));
    if let Some((radius, theta)) = circuit.affine_probe_limits(sim.config.condense) {
        w.floats(&[radius, theta]);
    } else {
        w.floats(&[]);
    }
    w.blob(&circuit.policy_record(&sim.config, policy)?);
    Ok(())
}

// A weak identity is valid only for this immutable assembly. Restamping
// through Arc::make_mut detaches it, even with no other strong owners.
// Slot collisions can displace work but never select another circuit's key.
struct CoreFingerprint {
    owner: Weak<super::Core>,
    digest: String,
    topology: [u8; 32],
    artifacts: [u8; 32],
    blocks: Mutex<BTreeMap<(usize, usize), String>>,
}

impl CoreFingerprint {
    fn get(core: &Arc<super::Core>) -> Result<Arc<Self>> {
        static SLOTS: [Mutex<Option<Arc<CoreFingerprint>>>; 127] =
            [const { Mutex::new(None) }; 127];
        let ptr = Arc::as_ptr(core);
        let slot = &SLOTS[ptr.addr() % SLOTS.len()];
        if let Some(hit) = slot.lock().unwrap().as_ref() {
            if hit.owner.as_ptr() == ptr {
                return Ok(Arc::clone(hit));
            }
        }
        // No slot lock during serialization or hashing. The address above
        // selects a slot only and never enters a portable digest.
        let mut w = Encoder(Vec::with_capacity(1024));
        w.blob(b"zams/prefix/core/v1");
        encode_core(core, &mut w)?;
        let digest = sha256::digest(w.0.as_slice()).map_err(cache_error)?;
        let mut topology = [0; 32];
        for (byte, hex) in topology
            .iter_mut()
            .zip(digest.as_bytes().as_chunks::<2>().0)
        {
            *byte = u8::from_str_radix(std::str::from_utf8(hex).unwrap(), 16).unwrap();
        }
        let mut artifacts = Encoder(Vec::new());
        for (recipe, _) in core.recipes.iter() {
            artifacts.blob(
                recipe
                    .library
                    .sha256()
                    .ok_or_else(|| error("missing OSDI SHA-256"))?
                    .as_bytes(),
            );
        }
        let fingerprint = Arc::new(Self {
            owner: Arc::downgrade(core),
            digest,
            topology,
            artifacts: zams_api::solvpol2::digest_bytes(&artifacts.0),
            blocks: Mutex::default(),
        });
        *slot.lock().unwrap() = Some(Arc::clone(&fingerprint));
        Ok(fingerprint)
    }
}

fn encode_circuit(circuit: &Circuit, time: f64, w: &mut Encoder) -> Result<()> {
    let core = &circuit.core;
    // The existing layout digest contains no source values or times. Also
    // require the disk validator to accept every model's portable identity.
    let (layout, _) = circuit.checkpoint_key(true)?;
    w.word(layout.0);
    let fingerprint = CoreFingerprint::get(core)?;
    w.blob(fingerprint.digest.as_bytes());
    w.word(circuit.switches.len() as u64);
    for (i, s) in circuit.switches.iter().enumerate() {
        w.nodes(&[s.p, s.n]);
        // The builder's initial bit can be superseded by switch_mut before
        // launch. Settling the switch during a run must not change this key.
        let initial = match &circuit.run_inputs {
            Some(inputs) if !matches!(inputs.editing, Some(super::InputEdit::Switch(j)) if j == i) => {
                inputs.switches[i].on
            }
            _ => s.on,
        };
        w.flag(initial);
        w.flag(s.control.is_some());
        if let Some((a, b)) = s.control {
            w.nodes(&[a, b]);
        }
        w.floats(&[s.ron, s.roff, s.threshold, s.hysteresis]);
    }
    w.word(core.devices.len() as u64);
    for d in &core.devices {
        w.nodes(d.0.nodes());
        w.word(
            d.0.checkpoint_fingerprint()
                .ok_or_else(|| error("device has no portable fingerprint"))?,
        );
    }
    w.blob(b"sources");
    w.word(core.sources.len() as u64);
    for (i, (a, b, source)) in core.sources.iter().enumerate() {
        w.nodes(&[*a, *b]);
        source_prefix(source, time, w, &fingerprint, i)?;
        // At a PWL knot the accepted derivative already uses the outgoing
        // slope, even though the voltage prefix ends at the knot itself.
        if !core.prescribed_rates.is_empty() {
            w.float(source.slope(time));
        }
    }
    Ok(())
}

fn encode_core(core: &super::Core, w: &mut Encoder) -> Result<()> {
    // The topology digest also feeds the resolved solver policy and prefix key.
    // Preserve the original byte stream for decks without the opt-in.
    if let Some(clamp) = core.negative_cap_clamp {
        w.blob(b"negative capacitor clamp");
        w.blob(&clamp.digest);
    }
    w.word(core.physical_unknowns as u64);
    {
        w.word(core.names.iter().len() as u64);
        for (name, &node) in core.names.iter() {
            w.blob(name.as_bytes());
            w.nodes(&[node]);
        }
    }
    {
        w.word(core.branches.len() as u64);
        for (name, &node) in &core.branches {
            w.blob(name.as_bytes());
            w.nodes(&[node]);
        }
    }
    w.nodes(&core.ic_nodes);
    w.floats(&core.init);
    w.word(core.nodeset.len() as u64);
    for &(node, value) in &core.nodeset {
        w.nodes(&[node]);
        w.float(value);
    }
    w.word(core.capacitor_ic.len() as u64);
    for ic in &core.capacitor_ic {
        w.word(ic.ordinal as u64);
        w.nodes(&[ic.p, ic.n]);
        w.float(ic.volts);
    }
    w.word(core.jfet_ic.len() as u64);
    for ic in &core.jfet_ic {
        w.word(ic.device as u64);
        w.nodes(&ic.nodes());
        w.float(ic.volts);
    }
    w.floats(&core.q.atol);
    // Newton reltol, abstol, vntol are distinct from Config's LTE budget.
    w.floats(&core.tolerances);
    w.floats(&[core.temperature, core.flux_rate_atol, core.gmin]);
    w.flag(core.dc_prediction);
    w.word(core.itl1 as u64);
    w.flag(core.passive_rlc);
    w.blob(b"mna");
    for m in [&core.g, &core.q.lin, &core.q.pat] {
        w.word(m.dim() as u64);
        for i in 0..m.dim() {
            w.word(m.row(i).len() as u64);
            for &(col, value) in m.row(i) {
                w.word(col as u64);
                w.float(value);
            }
        }
    }
    // Preserve individual elements even if parallel stamps round to the
    // same matrix, including in circuits with nonlinear devices.
    for elements in [&core.resistors, &core.capacitors] {
        w.word(elements.len() as u64);
        for &(p, n, value) in elements {
            w.nodes(&[p, n]);
            w.float(value);
        }
    }
    w.word(core.resistor_temperatures.len() as u64);
    for (&index, &kelvin) in &core.resistor_temperatures {
        w.word(index as u64);
        w.float(kelvin);
    }
    w.word(core.resistor_models.len() as u64);
    for (&index, model) in &core.resistor_models {
        w.word(index as u64);
        w.flag(model.enabled);
        w.floats(&[model.kf, model.af, model.ef, model.copies]);
    }
    w.word(core.inductors.len() as u64);
    for &(p, n, branch, value) in &core.inductors {
        w.nodes(&[p, n, branch]);
        w.float(value);
    }
    w.word(core.linear_branches.len() as u64);
    for &(a, b, c, d, v) in &core.linear_branches {
        w.nodes(&[a, b, c, d]);
        w.float(v);
    }
    w.word(core.tlines.len() as u64);
    for line in &core.tlines {
        let s = line.spec;
        w.nodes(&[s.p1, s.n1, s.p2, s.n2]);
        w.floats(&[s.z0, s.td]);
    }
    w.word(core.delay_taps.len() as u64);
    for tap in &core.delay_taps {
        w.nodes(&[tap.a, tap.y]);
        w.float(tap.td);
    }
    w.word(core.rf_ports.len() as u64);
    for port in &core.rf_ports {
        w.nodes(&[port.p, port.n]);
        w.floats(&[port.z0, port.dc, port.noise_kelvin]);
    }
    if !core.sens_devices.ports.is_empty() {
        w.blob(b"Series RF ports");
        w.word(core.sens_devices.ports.len() as u64);
        for port in &core.sens_devices.ports {
            w.nodes(&[port.row]);
            w.floats(&[port.z0, port.kelvin]);
        }
    }
    w.word(core.norton_ports.len() as u64);
    for p in &core.norton_ports {
        w.nodes(&[p.node, p.return_node, p.ref_node]);
        w.floats(&p.levels);
        w.word(p.direction as u64);
        w.optional_float(p.slope);
        w.optional_float(p.fixed_cap);
        w.floats(&[p.g_pub, p.delta_abs, p.delta_rel, p.transition]);
    }
    w.word(core.diodes.len() as u64);
    for d in &core.diodes {
        w.nodes(&[d.p, d.n]);
        w.flag(d.level_one);
        w.floats(&[
            d.isat,
            d.unit_isat,
            d.copies,
            d.gmin_cap,
            d.vt,
            d.kf,
            d.af,
            d.area,
            d.nominal_is,
            d.nominal_vt,
            d.log_is_scale,
        ]);
        w.flag(d.breakdown.is_some());
        if let Some(b) = d.breakdown {
            w.floats(&[b.bv, b.ibv]);
        }
    }
    w.word(core.source_bias.len() as u64);
    for &bias in &core.source_bias {
        w.optional_float(bias);
    }
    w.word(core.named_sources.len() as u64);
    for (name, source) in &core.named_sources {
        w.blob(name.as_bytes());
        w.word(source.index as u64);
        w.floats(&[source.ac.re, source.ac.im, source.multiplier.0]);
    }
    w.blob(b"native");
    w.word(core.recipes.len() as u64);
    for (recipe, report) in core.recipes.iter() {
        let sha = recipe
            .library
            .sha256()
            .ok_or_else(|| error("missing OSDI SHA-256"))?;
        w.blob(sha.as_bytes());
        w.blob(recipe.model.as_bytes());
        w.word(recipe.first.into());
        w.word(recipe.terminals.len() as u64);
        for &node in recipe.terminals.iter() {
            w.word(node.into());
        }
        w.word(report.gauge_slots.len() as u64);
        for &slot in &report.gauge_slots {
            w.word(slot as u64);
        }
        w.floats(&[recipe.temp_c, recipe.gmin]);
        w.word(recipe.entity_seed.into());
        w.floats(&recipe.sim_tolerances);
        w.floats(&[zams_osdi::SIMULATOR_VERSION, 1.]);
        w.optional_float(recipe.tnom_c);
        w.word(recipe.inputs.numeric.len() as u64);
        for (name, bits) in &recipe.inputs.numeric {
            w.blob(name.as_bytes());
            w.word(*bits);
        }
        w.word(recipe.instance.len() as u64);
        for (name, value) in &recipe.instance {
            w.blob(name.as_bytes());
            w.float(*value);
        }
        w.word(recipe.inputs.strings.len() as u64);
        for (name, value) in &recipe.inputs.strings {
            w.blob(name.as_bytes());
            w.blob(value.as_bytes());
        }
        if !recipe.instance_strings.is_empty() {
            w.blob(b"OSDI instance strings");
            w.word(recipe.instance_strings.len() as u64);
            for (name, value) in &recipe.instance_strings {
                w.blob(name.as_bytes());
                w.blob(value.as_bytes());
            }
        }
    }
    Ok(())
}

fn source_prefix(
    source: &Source,
    time: f64,
    w: &mut Encoder,
    fingerprint: &CoreFingerprint,
    index: usize,
) -> Result<()> {
    match source {
        Source::Dc(value) => {
            w.blob(b"dc");
            w.word(value.to_bits());
        }
        Source::Pwl(points) => {
            pwl_prefix(points, time, w, fingerprint, index)?;
            w.flag(false);
        }
        Source::RepeatingPwl(p) => {
            pwl_prefix(&p.points, time, w, fingerprint, index)?;
            let repeating = p.points.last().is_some_and(|point| point.0 <= time);
            w.flag(repeating);
            if repeating {
                w.words(&[p.repeat as u64, p.period.to_bits()]);
            }
        }
        Source::Pulse(p) => {
            w.blob(b"pulse");
            w.word(p.lo.to_bits());
            // Once an edge starts its slope depends on the entire ramp.
            // After the first cycle all periodic parameters are bound.
            // A short period can clip a ramp. Bind both coordinates of the
            // actual interpolation endpoint, including the clipped level.
            let [_, (high, peak), (falling, _), (low, last), (next, _)] = p.points(p.delay);
            w.word((p.delay <= time) as u64);
            if p.delay <= time {
                w.floats(&[p.delay, p.hi, p.rise, high, peak]);
            }
            w.word((falling <= time) as u64);
            if falling <= time {
                w.floats(&[p.width, p.fall, falling, low, last]);
            }
            w.word((next <= time) as u64);
            if next <= time {
                w.word(p.period.to_bits());
            }
        }
        Source::Analytic(wave) => {
            w.blob(b"analytic");
            let delays = wave.breaks();
            if time < delays[0] {
                w.blob(b"before delay");
                w.float(wave.sample(0.).0);
            } else {
                w.blob(b"active");
                // Use both lanes of the existing length-delimited analytic
                // fingerprint. The shape itself is private to waveform.
                for domain in [b"analytic/0", b"analytic/1"] {
                    let mut lane = Digest::new();
                    lane.bytes(domain);
                    wave.fingerprint(&mut lane);
                    if let Some([(_, _), (down, fall)]) = wave.exp_edges() {
                        if down > time {
                            // EXP ends in [fall, length(2), rise delay, return
                            // delay]. Roll the known future trailer off the
                            // non-cryptographic FNV accumulator. This retains
                            // the exact initial/pulsed/rise bits, even when
                            // two sets of operands round to identical samples.
                            for word in [down.to_bits(), delays[0].to_bits(), 2, fall.to_bits()] {
                                for byte in word.to_be_bytes() {
                                    lane.0 =
                                        lane.0.wrapping_mul(0xce965057aff6957b) ^ u64::from(byte);
                                }
                            }
                            lane.bytes(b"exp rise");
                            lane.word(delays[0].to_bits());
                        }
                    }
                    w.word(lane.0);
                }
            }
        }
    }
    Ok(())
}

fn pwl_prefix(
    points: &[(f64, f64)],
    time: f64,
    w: &mut Encoder,
    fingerprint: &CoreFingerprint,
    index: usize,
) -> Result<()> {
    w.blob(b"pwl");
    let n = points.partition_point(|p| p.0 <= time);
    w.word(n as u64);
    if n == 0 {
        // The solver holds the first level to the left of the first knot.
        w.word(points[0].1.to_bits());
        return Ok(());
    }
    // Chain complete blocks of knots, then encode the tail verbatim. Block
    // boundaries never depend on the length or content of the future suffix.
    let (blocks, tail) = points[..n].as_chunks::<PWL_BLOCK>();
    if !blocks.is_empty() {
        fingerprint.encode_blocks(index, blocks, w)?;
    }
    for &(t, value) in tail {
        w.float(t);
        w.float(value);
    }
    // Even a one-bit endpoint edit can affect an interior sample while
    // rounding to the same value at the cut. Hash both operands, not a sample.
    let ramp = points
        .get(n)
        .filter(|p| points[n - 1].0 < time && p.1.to_bits() != points[n - 1].1.to_bits());
    w.word(ramp.is_some() as u64);
    if let Some(&(t, value)) = ramp {
        w.floats(&[t, value]);
    }
    Ok(())
}

const PWL_BLOCK: usize = 256;

impl CoreFingerprint {
    fn encode_blocks(
        &self,
        index: usize,
        blocks: &[[(f64, f64); PWL_BLOCK]],
        w: &mut Encoder,
    ) -> Result<()> {
        let mut saved = self.blocks.lock().unwrap();
        let previous = saved.range((index, 0)..=(index, blocks.len())).next_back();
        let (start, mut digest) = match previous {
            Some((&(_, k), hash)) if k == blocks.len() => {
                w.blob(hash.as_bytes());
                return Ok(());
            }
            Some((&(_, k), hash)) => (k, hash.clone()),
            None => (0, String::new()),
        };
        let mut block = Encoder(Vec::with_capacity(8 + SHA_HEX + PWL_BLOCK * 16));
        for (i, chunk) in blocks.iter().enumerate().skip(start) {
            block.0.clear();
            block.blob(digest.as_bytes());
            for &(t, value) in chunk {
                block.float(t);
                block.float(value);
            }
            digest = sha256::digest(block.0.as_slice()).map_err(cache_error)?;
            // Bound retained history across all sources in this assembly.
            if saved.len() < 1024 {
                saved.insert((index, i + 1), digest.clone());
            }
        }
        w.blob(digest.as_bytes());
        Ok(())
    }
}

const MAGIC: &[u8; 8] = b"ZAMSPFX2";
const MAX_FILE: u64 = 256 * 1024 * 1024;
const SHA_HEX: usize = 64;

fn cache_error(e: io::Error) -> crate::api::AmsError {
    error(format!("prefix cache: {e}"))
}

/// Opaque runner output at the same accepted cut as the analog image.
/// The address depends on the inputs, so a cold runner can look it up
/// without first executing the prefix to reproduce its saved state.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DigitalCheckpointEnvelope {
    binding: DigitalBinding,
    runner_state: Vec<u8>,
}

impl DigitalCheckpointEnvelope {
    pub const SCHEMA_VERSION: u32 = 1;

    pub fn protocol_version(&self) -> u32 {
        self.binding.protocol_version
    }

    pub fn events_sha256(&self) -> &str {
        &self.binding.events_sha256
    }

    pub fn runner_state(&self) -> &[u8] {
        &self.runner_state
    }

    /// Size of the envelope preceding the opaque state. Both digests are
    /// lowercase SHA-256 hex, each framed with a little-endian u64 length.
    pub const HEADER_LEN: usize = 2 * 4 + 2 * (8 + SHA_HEX) + 8;

    // Recompute the entire fixed header on read. Neither version, digest
    // nor length is ever inferred from untrusted state.
    fn header(binding: &DigitalBinding, address: &[u8], state: &[u8]) -> io::Result<Vec<u8>> {
        if state.is_empty() || binding.protocol_version != 3 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid digital checkpoint",
            ));
        }
        let mut w = Encoder(Vec::with_capacity(Self::HEADER_LEN));
        w.0.extend(Self::SCHEMA_VERSION.to_le_bytes());
        w.0.extend(binding.protocol_version.to_le_bytes());
        w.blob(binding.events_sha256.as_bytes());
        // Bind the opaque bytes to this particular design and cut.
        let checksum = sha256::digest(address.chain(w.0.as_slice()).chain(state))?;
        w.blob(checksum.as_bytes());
        w.word(state.len() as u64);
        Ok(w.0)
    }

    /// A live CoSim session has a complete, already sealed .events stream
    /// and a portable replay journal in place of a standalone runner image.
    /// Stream the event bytes to avoid buffering a second copy of the log.
    pub fn replay_header(
        protocol_version: u32,
        events: impl BufRead,
        state: &[u8],
    ) -> io::Result<Vec<u8>> {
        let binding = DigitalBinding {
            protocol_version,
            events_sha256: sha256::digest(EncodedJournal {
                events,
                clock: JournalClock::default(),
                line: Vec::new(),
                encoded: Encoder(EVENT_DOMAIN.to_vec()),
                offset: 0,
            })?,
        };
        Self::header(&binding, b"zams/cosim-wire/v3", state)
    }

    fn encode(
        binding: &DigitalBinding,
        state: &[u8],
        key: &PrefixCacheKey,
        w: &mut Encoder,
    ) -> Result<()> {
        if (w.0.len() + Self::HEADER_LEN + SHA_HEX) as u64 + state.len() as u64 > MAX_FILE {
            return Err(error("invalid digital checkpoint size"));
        }
        w.0.reserve(Self::HEADER_LEN + state.len() + SHA_HEX);
        w.0.extend(Self::header(binding, key.as_hex().as_bytes(), state).map_err(cache_error)?);
        w.0.extend_from_slice(state);
        Ok(())
    }

    fn decode(r: &mut Decoder, key: &PrefixCacheKey) -> Option<Self> {
        let binding = key.digital.as_ref()?;
        let header = r.0.split_off(..Self::HEADER_LEN)?;
        let state = r.0;
        if Self::header(binding, key.as_hex().as_bytes(), state).ok()? != header {
            return None;
        }
        r.0 = &[];
        Some(Self {
            binding: binding.clone(),
            runner_state: state.to_vec(),
        })
    }
}

fn invalid_journal() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid CoSim event journal")
}

/// Clock and ordering checks for the CLI's .events format. Keep the exact
/// 64.64 tick value until after selecting the inclusive cut.
#[derive(Default)]
struct JournalClock {
    previous: Option<PhysTime>,
    tick_fs: Option<u64>,
}

impl JournalClock {
    fn seconds(&self, at: PhysTime) -> f64 {
        let quantum = match self.tick_fs {
            Some(1) => 1e-15,
            Some(10) => 1e-14,
            Some(100) => 1e-13,
            _ => 1e-12,
        };
        at.diff_sec(PhysTime(0), quantum)
    }

    fn read_record(&mut self, record: &[u8]) -> io::Result<PhysTime> {
        let line = record.strip_suffix(b"\n").ok_or_else(invalid_journal)?;
        if let Some(period) = line.strip_prefix(b"#tick_fs=") {
            if self.tick_fs.is_some() || self.previous.is_some() {
                return Err(invalid_journal());
            }
            self.tick_fs = Some(match period {
                b"1" => 1,
                b"10" => 10,
                b"100" => 100,
                b"1000" => 1000,
                _ => return Err(invalid_journal()),
            });
            return Ok(PhysTime(0));
        }
        let mut fields = line.split(|&b| b == b'\t');
        let stamp = std::str::from_utf8(fields.next().ok_or_else(invalid_journal)?)
            .map_err(|_| invalid_journal())?;
        let (whole, fraction) = stamp.split_once('.').ok_or_else(invalid_journal)?;
        if !whole.bytes().all(|b| b.is_ascii_digit())
            || fraction.len() != 16
            || !fraction.bytes().all(|b| b.is_ascii_hexdigit())
            || !(0..3).all(|_| fields.next().is_some_and(|field| !field.is_empty()))
            || fields.next().is_some()
        {
            return Err(invalid_journal());
        }
        let at = PhysTime::from_tick_and_frac(
            whole.parse().map_err(|_| invalid_journal())?,
            u64::from_str_radix(fraction, 16).map_err(|_| invalid_journal())?,
        );
        if self.previous.is_some_and(|prev| at < prev) {
            return Err(invalid_journal());
        }
        self.previous = Some(at);
        Ok(at)
    }
}

// Stream a sealed .events file through the same encoder without materializing
// the potentially gigabyte-sized transcript a second time.
struct EncodedJournal<R> {
    events: R,
    clock: JournalClock,
    line: Vec<u8>,
    encoded: Encoder,
    offset: usize,
}

impl<R: BufRead> Read for EncodedJournal<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.offset == self.encoded.0.len() {
            self.line.clear();
            if self.events.read_until(b'\n', &mut self.line)? == 0 {
                return Ok(0);
            }
            let at = self.clock.read_record(&self.line)?;
            self.encoded.0.clear();
            self.encoded
                .digital_event(self.clock.seconds(at), &self.line);
            self.offset = 0;
        }
        let n = (&self.encoded.0[self.offset..]).read(buf)?;
        self.offset += n;
        Ok(n)
    }
}

/// The caller supplies the current design receipt and journal. Restoring
/// returns exactly the validated prefix for appending subsequent events.
pub struct ControllerPrefix<'a> {
    runner: RunnerIdentity<'a>,
    time: f64,
    events: Vec<(f64, &'a [u8])>,
    journal: &'a [u8],
}

impl<'a> ControllerPrefix<'a> {
    pub fn new(runner: RunnerIdentity<'a>, cut: SvTick, journal: &'a [u8]) -> io::Result<Self> {
        let mut clock = JournalClock::default();
        let mut events = Vec::new();
        let mut length = 0;
        let boundary = PhysTime::at(cut);
        for record in journal.split_inclusive(|&b| b == b'\n') {
            let at = clock.read_record(record)?;
            if at <= boundary {
                // Include the original stamp as two distinct fractional events
                // may round to the same binary64 time.
                events.push((clock.seconds(at), record));
                length += record.len();
            }
        }
        let time = clock.seconds(boundary);
        if cut.0 > 1 << 53
            || cut.0 > 0 && time == clock.seconds(PhysTime::at(SvTick(cut.0 - 1)))
            || time == clock.seconds(PhysTime::at(SvTick(cut.0 + 1)))
        {
            return Err(invalid_journal());
        }
        Ok(Self {
            runner,
            time,
            events,
            journal: &journal[..length],
        })
    }

    fn inputs<'b>(&'b self, base: &PrefixInputs<'b>) -> Result<PrefixInputs<'b>> {
        if base.runner.is_some() || !base.digital_events.is_empty() {
            return Err(error("conflicting digital prefix inputs"));
        }
        Ok(PrefixInputs {
            runner: Some(self.runner),
            digital_events: &self.events,
            ..base.clone()
        })
    }

    pub fn save_state(
        &self,
        store: &PrefixCacheStore,
        sim: &Simulator,
        base: &PrefixInputs<'_>,
        state: Vec<u8>,
    ) -> Result<PrefixCacheKey> {
        if sim.time.to_bits() != self.time.to_bits() {
            return Err(zams_api::AmsError::InvalidTime(
                "controller and analog cuts differ",
            ));
        }
        store.save_with_digital(sim, &self.inputs(base)?, state)
    }

    /// Load into a fresh peer. Rejection or a cache miss leaves the
    /// destination solver untouched and never publishes a partial pair.
    pub fn load_state<T>(
        &self,
        store: &PrefixCacheStore,
        sim: &mut Simulator,
        base: &PrefixInputs<'_>,
        load: impl FnOnce(&[u8]) -> Option<T>,
    ) -> Result<Option<(T, &'a [u8])>> {
        store.resume_with_digital(sim, self.time, &self.inputs(base)?, |envelope| {
            load(envelope.runner_state()).map(|peer| (peer, self.journal))
        })
    }
}

/// A validated portable disk image and its accepted trajectory digest.
#[derive(Debug)]
pub struct PrefixCacheEntry {
    pub time: f64,
    pub golden_output_hash: u64,
    pub checkpoint: Vec<u8>,
    pub digital: Option<DigitalCheckpointEnvelope>,
}

impl PrefixCacheEntry {
    fn decode(key: &PrefixCacheKey, mut bytes: Vec<u8>) -> Option<Self> {
        let (body, checksum) = bytes.split_last_chunk::<SHA_HEX>()?;
        let mut r = Decoder(
            body.strip_prefix(MAGIC)?
                .strip_prefix(key.as_hex().as_bytes())?,
        );
        let time = r.nonnegative().ok()?;
        let golden_output_hash = r.word().ok()?;
        let image = r.blob().ok()?;
        if time.to_bits() != key.time_bits
            || golden_output_hash == 0
            || r.flag().ok()? != key.digital.is_some()
            || (key.digital.is_none() && !r.0.is_empty())
        {
            return None;
        }
        // Reject foreign addresses and malformed headers before hashing large
        // images. Neither half is exposed until both checksums are verified.
        let (payload, tail) = image.split_last_chunk::<8>()?;
        if !payload.starts_with(Simulator::ANALOG_CHECKPOINT_MAGIC)
            || payload.get(24..32)? != key.workers.to_le_bytes()
            || payload.get(32..40)? != golden_output_hash.to_le_bytes()
            || payload.get(40..48)? != key.time_bits.to_le_bytes()
            || sha256::digest(body).ok()?.as_bytes() != checksum
            || fnv1a(FNV_OFFSET, payload).to_le_bytes() != *tail
        {
            return None;
        }
        let digital = if key.digital.is_some() {
            Some(DigitalCheckpointEnvelope::decode(&mut r, key)?)
        } else {
            None
        };
        // Reuse the read allocation unless doing so would retain a large
        // runner state in the analog buffer.
        let range = body.subslice_range(image)?;
        let checkpoint = if image.len() < bytes.len() / 2 {
            image.to_vec()
        } else {
            bytes.truncate(range.end);
            bytes.drain(..range.start);
            bytes
        };
        Some(Self {
            time,
            golden_output_hash,
            checkpoint,
            digital,
        })
    }
}

/// Process-shared, entry-count-bounded LRU. Only files in the cache's own
/// namespace participate. Entries larger than 256 MiB are refused.
#[derive(Clone, Debug)]
pub struct PrefixCacheStore {
    root: PathBuf,
    lock_path: PathBuf,
    capacity: usize,
    recency: Arc<Mutex<Recency>>,
}

// An acceleration index only. The lock mtime changes on every hit and
// publication, including those by other processes. Directory changes also
// invalidate the index. File data is always read and verified from disk.
#[derive(Debug, Default)]
struct Recency {
    version: Option<(SystemTime, SystemTime)>,
    entries: BTreeSet<(SystemTime, PathBuf)>,
}

impl Recency {
    fn record(&mut self, path: PathBuf, old: Option<SystemTime>, stamp: SystemTime) -> bool {
        let mut entry = (old.unwrap_or(stamp), path);
        if old.is_some() && !self.entries.remove(&entry) {
            return false;
        }
        entry.0 = stamp;
        self.entries.insert(entry)
    }

    // Directory mtimes can coalesce. A peer can shrink the store on open
    // without publishing anything. Never unlink a stale index's victim.
    fn victim_is_current(&self, capacity: usize) -> bool {
        if self.entries.len() <= capacity {
            return true;
        }
        let (stamp, path) = self.entries.first().unwrap();
        path.symlink_metadata()
            .is_ok_and(|meta| meta.is_file() && meta.modified().ok() == Some(*stamp))
    }

    fn trim(&mut self, capacity: usize) -> io::Result<()> {
        if self.entries.len() > capacity {
            let (_, path) = self.entries.pop_first().unwrap();
            fs::remove_file(path)?;
        }
        Ok(())
    }
}

impl PrefixCacheStore {
    pub fn new(root: impl AsRef<Path>, capacity: usize) -> Result<Self> {
        if capacity == 0 {
            return Err(error("zero prefix cache capacity"));
        }
        fs::create_dir_all(root.as_ref()).map_err(cache_error)?;
        let store = Self {
            root: root.as_ref().to_owned(),
            lock_path: root.as_ref().join(".zprefix.lock"),
            capacity,
            recency: Arc::default(),
        };
        let guard = store.lock().map_err(cache_error)?;
        store
            .rebuild(&guard, &mut store.recency.lock().unwrap())
            .map_err(cache_error)?;
        Ok(store)
    }

    pub fn entry_path(&self, key: &PrefixCacheKey) -> PathBuf {
        let mut path = PathBuf::with_capacity(self.root.as_os_str().len() + SHA_HEX + 9);
        path.push(&self.root);
        path.push(key.as_hex());
        path.set_extension("zprefix");
        path
    }

    fn lock(&self) -> io::Result<File> {
        let lock = OpenOptions::new()
            .create(true)
            .truncate(false)
            .read(true)
            .write(true)
            .open(&self.lock_path)?;
        lock.lock()?;
        Ok(lock)
    }

    // Avoid equal mtimes on rapid hits or wall-clock rollback. The lock's
    // mtime is the last assigned timestamp and survives closing the store.
    fn touch(lock: &File, file: &File, previous: SystemTime) -> io::Result<SystemTime> {
        let now = SystemTime::now();
        let stamp = previous
            .checked_add(Duration::from_millis(1))
            .map_or(now, |t| t.max(now));
        lock.set_modified(stamp)?;
        file.set_modified(stamp)?;
        Ok(stamp)
    }

    fn version(&self, lock: &File) -> io::Result<(SystemTime, SystemTime)> {
        Ok((
            lock.metadata()?.modified()?,
            self.root.metadata()?.modified()?,
        ))
    }

    fn rebuild(&self, lock: &File, recency: &mut Recency) -> io::Result<()> {
        recency.version = None;
        recency.entries.clear();
        for entry in fs::read_dir(&self.root)? {
            let entry = entry?;
            let name = entry.file_name();
            let Some(hex) = name.to_str().and_then(|s| s.strip_suffix(".zprefix")) else {
                continue;
            };
            if hex.len() == SHA_HEX
                && hex
                    .bytes()
                    .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
                && entry.file_type()?.is_file()
            {
                recency
                    .entries
                    .insert((entry.metadata()?.modified()?, entry.path()));
                recency.trim(self.capacity)?;
            }
        }
        let (mut previous, directory) = self.version(lock)?;
        // A recreated lock must not put a new checkpoint behind older hits.
        if let Some(&(last, _)) = recency.entries.last() {
            if last > previous {
                lock.set_modified(last)?;
                previous = last;
            }
        }
        recency.version = Some((previous, directory));
        Ok(())
    }

    /// Capture at the simulator's accepted time. No key supplied by a caller
    /// can substitute for the actual inputs of the simulator being saved.
    pub fn save(&self, sim: &Simulator, inputs: &PrefixInputs<'_>) -> Result<PrefixCacheKey> {
        self.save_entry(sim, inputs, None)
    }

    /// Publish both halves under one checksum and one atomic rename.
    pub fn save_with_digital(
        &self,
        sim: &Simulator,
        inputs: &PrefixInputs<'_>,
        runner_state: Vec<u8>,
    ) -> Result<PrefixCacheKey> {
        self.save_entry(sim, inputs, Some(runner_state))
    }

    fn save_entry(
        &self,
        sim: &Simulator,
        inputs: &PrefixInputs<'_>,
        runner_state: Option<Vec<u8>>,
    ) -> Result<PrefixCacheKey> {
        let key = PrefixCacheKey::compute(sim, sim.time, inputs)?;
        if key.digital.is_some() != runner_state.is_some() {
            return Err(error(
                "runner identity and checkpoint must be supplied together",
            ));
        }
        let golden = sim
            .trajectory_digest()
            .ok_or_else(|| error("incomplete prefix trajectory"))?;
        let mut w = Encoder(Vec::with_capacity(1024));
        w.0.extend_from_slice(MAGIC);
        w.0.extend(key.as_hex().as_bytes());
        w.float(sim.time);
        w.word(golden);
        let length = w.0.len();
        w.word(0);
        sim.save_analog(&mut w.0)?;
        let size = (w.0.len() - length - 8) as u64;
        w.0[length..length + 8].copy_from_slice(&size.to_le_bytes());
        w.flag(key.digital.is_some());
        if let (Some(binding), Some(state)) = (&key.digital, runner_state) {
            DigitalCheckpointEnvelope::encode(binding, &state, &key, &mut w)?;
        }
        if w.0.len() as u64 + SHA_HEX as u64 > MAX_FILE {
            return Err(error("prefix cache entry too large"));
        }
        let checksum = sha256::digest(w.0.as_slice()).map_err(cache_error)?;
        w.0.extend(checksum.as_bytes());
        self.publish(&key, &w.0).map_err(cache_error)?;
        Ok(key)
    }

    fn publish(&self, key: &PrefixCacheKey, bytes: &[u8]) -> io::Result<()> {
        let guard = self.lock()?;
        let version = self.version(&guard)?;
        let path = self.entry_path(key);
        let old = match path.symlink_metadata() {
            Ok(meta) if meta.is_file() => Some(meta.modified()?),
            Ok(_) => None,
            Err(e) if e.kind() == io::ErrorKind::NotFound => None,
            Err(e) => return Err(e),
        };
        // All publishers share this lock. Never open an abandoned file
        // for writing, even if it has the expected temporary filename.
        let tmp = self.root.join(".zprefix.tmp");
        match fs::remove_file(&tmp) {
            Ok(()) => (),
            Err(e) if e.kind() == io::ErrorKind::NotFound => (),
            Err(e) => return Err(e),
        }
        let mut f = File::create_new(&tmp)?;
        let result: io::Result<SystemTime> = (|| {
            f.write_all(bytes)?;
            let stamp = Self::touch(&guard, &f, version.0)?;
            f.sync_all()?;
            drop(f);
            fs::rename(&tmp, &path)?;
            Ok(stamp)
        })();
        let stamp = result.inspect_err(|_| {
            let _ = fs::remove_file(tmp);
        })?;
        let mut recency = self.recency.lock().unwrap();
        if recency.version.take() == Some(version)
            && recency.record(path, old, stamp)
            && recency.victim_is_current(self.capacity)
        {
            recency.trim(self.capacity)?;
            recency.version = Some((stamp, self.root.metadata()?.modified()?));
        } else {
            self.rebuild(&guard, &mut recency)?;
        }
        #[cfg(unix)]
        File::open(&self.root)?.sync_all()?;
        Ok(())
    }

    /// Invalid, truncated, oversized or unreadable files are misses.
    pub fn get(&self, key: &PrefixCacheKey) -> Option<PrefixCacheEntry> {
        let path = self.entry_path(key);
        // Edited suffixes often miss at several consecutive cuts. A missing
        // name is already a miss at this instant. Recheck hits under the lock.
        path.symlink_metadata().ok()?;
        let guard = self.lock().ok()?;
        let meta = path.symlink_metadata().ok()?;
        if !meta.is_file() || meta.len() > MAX_FILE {
            return None;
        }
        let file = OpenOptions::new().read(true).write(true).open(&path).ok()?;
        let mut bytes = Vec::new();
        bytes.try_reserve_exact(meta.len() as usize + 1).ok()?;
        (&file).take(meta.len() + 1).read_to_end(&mut bytes).ok()?;
        if bytes.len() as u64 != meta.len() {
            return None;
        }
        let entry = PrefixCacheEntry::decode(key, bytes)?;
        let previous = guard.metadata().ok()?.modified().ok()?;
        let stamp = Self::touch(&guard, &file, previous).ok()?;
        let mut recency = self.recency.lock().unwrap();
        if let (Some((last, directory)), Ok(old)) = (recency.version.take(), meta.modified()) {
            if last == previous && recency.record(path, Some(old), stamp) {
                recency.version = Some((stamp, directory));
            }
        }
        Some(entry)
    }

    /// Recompute the address from the destination, then install an exact
    /// prefix hit. The destination's sources determine all future samples.
    /// Misses leave the simulator unchanged.
    pub fn resume(
        &self,
        sim: &mut Simulator,
        time: f64,
        inputs: &PrefixInputs<'_>,
    ) -> Result<bool> {
        if inputs.runner.is_some() {
            return Err(error("coupled prefix requires a digital restore"));
        }
        let key = PrefixCacheKey::compute(sim, time, inputs)?;
        let Some(entry) = self.get(&key) else {
            return Ok(false);
        };
        Self::install(sim, time, entry)
    }

    /// Stage a fresh runner before committing either half. Return None from
    /// load_state on rejection. A failed analog restore drops the staged runner.
    pub fn resume_with_digital<T>(
        &self,
        sim: &mut Simulator,
        time: f64,
        inputs: &PrefixInputs<'_>,
        load_state: impl FnOnce(&DigitalCheckpointEnvelope) -> Option<T>,
    ) -> Result<Option<T>> {
        if inputs.runner.is_none() {
            return Err(error("missing digital runner identity"));
        }
        let key = PrefixCacheKey::compute(sim, time, inputs)?;
        let Some(entry) = self.get(&key) else {
            return Ok(None);
        };
        let Some(runner) = entry.digital.as_ref().and_then(load_state) else {
            return Ok(None);
        };
        Ok(Self::install(sim, time, entry)?.then_some(runner))
    }

    fn install(sim: &mut Simulator, time: f64, entry: PrefixCacheEntry) -> Result<bool> {
        Ok(entry.time.to_bits() == time.to_bits()
            && sim.restart_verified_prefix(&entry.checkpoint).is_ok())
    }
}

/// Check every accepted time/state via the solver's cumulative trajectory
/// digest, then compare endpoint state, charge and current probes bit for bit.
/// An unobserved history can never establish equivalence.
pub fn verify_cold_equivalence(cold: &Simulator, cached: &Simulator) -> Result<()> {
    let probe = |p: &crate::CurrentProbe| {
        (
            p.p,
            p.n,
            [p.conductance, p.charge, p.min_n].map(f64::to_bits),
        )
    };
    let same = |a: &[f64], b: &[f64]| {
        a.iter()
            .map(|x| x.to_bits())
            .eq(b.iter().map(|x| x.to_bits()))
    };
    if cold.trajectory_digest().is_none()
        || cold.trajectory_digest() != cached.trajectory_digest()
        || cold.stats.accepted != cached.stats.accepted
        || cold.time.to_bits() != cached.time.to_bits()
        || !same(&cold.x, &cached.x)
        || !same(cold.accepted_charge(), cached.accepted_charge())
        || !same(cold.accepted_qdot(), cached.accepted_qdot())
        || cold
            .current_probes
            .iter()
            .map(probe)
            .ne(cached.current_probes.iter().map(probe))
    {
        return Err(error(
            "prefix replay differs from cold trajectory or history is incomplete",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Switch};

    #[test]
    fn stale_lu_band_preserves_legacy_keys_and_isolates_opt_in_widths() -> Result<()> {
        use crate::SparseLuMode;
        let make = |mode, width| {
            let mut circuit = crate::parse_netlist("R1 p 0 1\nC1 p 0 1")?;
            circuit.set_stale_lu_coefficient_band(width)?;
            let config = Config {
                sparse_lu_mode: mode,
                ..Config::default()
            };
            Simulator::new(circuit, config, vec![], true)
        };
        let inputs = PrefixInputs::default();
        let keys = |sim: &Simulator| -> Result<_> {
            let cp = sim.checkpoint(&[])?;
            let prefix = PrefixCacheKey::compute(sim, 0., &inputs)?;
            Ok((cp.static_params_hash(), prefix))
        };
        let mode = SparseLuMode::StaleLuGmres;
        let plain = make(mode, None)?;
        let legacy = keys(&plain)?;
        // Compare with the pre-band encodings including this build's
        // executable fingerprint and the resolved SOLVPOL2 record.
        assert_eq!(legacy.0, plain.test_params_with_policy(Some(&plain))?);
        let (bytes, _) =
            PrefixCacheKey::encode_prefix(&plain, 0., &inputs, &plain.circuit.solver_policy()?)?;
        assert_eq!(
            legacy.1.as_hex(),
            sha256::digest(bytes.0.as_slice()).map_err(cache_error)?
        );
        let mut previous = legacy.clone();
        let cp = plain.checkpoint(&[])?;
        for width in [0., 0.125, 0.25] {
            let mut banded = make(mode, Some(width))?;
            let current = keys(&banded)?;
            assert_ne!(current.0, legacy.0);
            assert_ne!(current.1, legacy.1);
            assert_ne!(current.0, previous.0);
            assert_ne!(current.1, previous.1);
            assert!(banded.resume(&cp).is_err());
            previous = current;
        }
        let inactive = SparseLuMode::CrossStageRefactor;
        assert_eq!(
            keys(&make(inactive, None)?)?,
            keys(&make(inactive, Some(0.125))?)?
        );
        Ok(())
    }

    #[test]
    fn series_port_noise_temperature_binds_checkpoint_and_prefix_keys() -> Result<()> {
        let keys = |kelvin| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            let row = b.named_voltage("p1", p, GROUND, Source::Dc(0.), Default::default())?;
            b.record_sens_source("p1", None)?;
            b.sens_port_impedance("p1", row, 50., kelvin)?;
            let circuit = b.build()?;
            let (layout, params) = circuit.checkpoint_key(true)?;
            let sim = Simulator::new(circuit, Config::default(), vec![], true)?;
            let prefix = PrefixCacheKey::compute(&sim, 0., &PrefixInputs::default())?;
            Ok((layout.0, params.0, prefix))
        };
        let on = keys(290.)?;
        assert_eq!(on, keys(290.)?);
        let off = keys(0.)?;
        assert_eq!(on.0, off.0);
        assert_ne!(on.1, off.1);
        assert_ne!(on.2, off.2);
        Ok(())
    }

    #[test]
    fn prescribed_rates_do_not_authorize_unidentified_callbacks() -> Result<()> {
        for expression in [false, true] {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let wave = Source::Pwl(vec![(0., 0.), (1., 1.)]);
            b.named_voltage("V1", a, GROUND, wave, Default::default())?;
            b.prescribed_voltage_derivative(a, GROUND, 1).unwrap();
            if expression {
                b.prescribed_expression_derivative(
                    &[(a, GROUND)],
                    |_, _, d| d[0],
                    std::iter::empty::<fn(f64, &[f64], &[f64]) -> bool>(),
                )
                .unwrap();
            } else {
                b.smooth_current(a, GROUND, |t| (t, 1.));
            }
            assert!(b.build()?.checkpoint_key(true).is_err());
        }
        Ok(())
    }

    #[test]
    fn prescribed_charge_rates_restart_and_bind_the_outgoing_slope() -> Result<()> {
        use crate::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Method};

        // The behavioral device fingerprints Q before replacing dQ/dt by
        // an auxiliary input. Its current is measured by the driving source.
        struct Charge([Node; 3], f64);
        impl DeviceEval for Charge {
            fn behavioral_source(&self) -> Option<&str> {
                Some("C1")
            }
            fn checkpoint_fingerprint(&self) -> Option<u64> {
                Some(self.1.to_bits())
            }
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                s.f[0] = p.x[2];
                s.jf[2] = 1.;
                EvalFlags::default()
            }
        }
        let build = |osdi_workers, cap: f64, tail| {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let o = b.node("o");
            let wave = Source::Pwl(vec![(0., 0.), (10e-9, 1.), (30e-9, 1.), (40e-9, tail)]);
            b.named_voltage("V1", a, GROUND, wave, Default::default())?;
            b.resistor(a, o, 1e3);
            b.capacitor(o, GROUND, 100e-12);
            let dv = b.prescribed_voltage_derivative(a, GROUND, 1).unwrap();
            b.vccs(a, GROUND, dv, GROUND, 100e-12);
            let dq = b
                .prescribed_expression_derivative(
                    &[(a, GROUND)],
                    move |_, v, d| cap * (1. + 0.5 * v[0]) * d[0],
                    std::iter::empty::<fn(f64, &[f64], &[f64]) -> bool>(),
                )
                .unwrap();
            b.device(Box::new(Charge([a, GROUND, dq], cap)));
            let config = Config {
                osdi_workers,
                method: Method::SpiceTrap,
                ..Default::default()
            };
            Simulator::new(b.build()?, config, vec![], true)
        };
        let run = |workers| -> Result<_> {
            let mut live = build(workers, 100e-12, 0.)?;
            live.advance(30e-9)?;
            let mut image = Vec::new();
            live.save_analog(&mut image)?;
            let key =
                |sim: &Simulator| PrefixCacheKey::compute(sim, 30e-9, &PrefixInputs::default());
            let mut replay = build(workers, 100e-12, 0.)?;
            assert_eq!(key(&live)?, key(&replay)?);
            for mut edit in [build(workers, 101e-12, 0.)?, build(workers, 100e-12, 0.5)?] {
                assert_ne!(key(&live)?, key(&edit)?);
                assert!(edit.restart_analog(&image[..]).is_err());
            }
            replay.restart_analog(&image[..])?;
            live.advance(100e-9)?;
            replay.advance(100e-9)?;
            verify_cold_equivalence(&live, &replay)?;
            Ok(live.trajectory_hash)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn pwl_blocks_preserve_exact_cuts_in_either_search_order() -> Result<()> {
        fn source(change: usize, count: usize) -> Result<Simulator> {
            let mut b = CircuitBuilder::new();
            for (name, scale) in [("a", 1.), ("b", 2.)] {
                let input = b.node(name);
                let samples = (0..count)
                    .map(|i| {
                        let value = scale * i as f64;
                        let edited = i == change && name == "b";
                        (i as f64, if edited { value.next_up() } else { value })
                    })
                    .collect();
                b.voltage(input, GROUND, Source::Pwl(samples));
            }
            Simulator::new(b.build()?, Config::default(), vec![], true)
        }

        let original = source(1024, 1024)?;
        let edited = source(512, 1200)?;
        let inputs = PrefixInputs::default();
        for cut in [900., 255., 511., 511.5, 256., 512., 255.5, 511.] {
            let a = PrefixCacheKey::compute(&original, cut, &inputs)?;
            let b = PrefixCacheKey::compute(&edited, cut, &inputs)?;
            assert_eq!(a == b, cut <= 511., "cut {cut}");
            // An independently assembled, shorter schedule has no later
            // blocks. Its active ramp operands must still agree.
            let short = source(1024, cut.ceil() as usize + 1)?;
            assert_eq!(a, PrefixCacheKey::compute(&short, cut, &inputs)?);
        }
        Ok(())
    }

    #[test]
    fn edited_switch_initial_state_is_independent_of_the_shared_core() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.current(GROUND, out, Source::Dc(1e-3));
        b.resistor(out, GROUND, 1e3);
        b.switch(Switch {
            p: out,
            n: GROUND,
            control: None,
            on: false,
            ron: 1.,
            roff: 1e9,
            threshold: 0.5,
            hysteresis: 0.,
        });
        let mut c = b.build()?;
        let inputs = PrefixInputs::default();
        let open = Simulator::new(c.clone(), Config::default(), vec![], true)?;
        let key = PrefixCacheKey::compute(&open, 0., &inputs)?;
        c.switch_mut(0).on = true;
        let closed = Simulator::new(c, Config::default(), vec![], true)?;
        assert_ne!(open.voltage(out).to_bits(), closed.voltage(out).to_bits());
        assert_ne!(key, PrefixCacheKey::compute(&closed, 0., &inputs)?);
        Ok(())
    }
}
