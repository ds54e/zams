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
    fs::{self, File, OpenOptions},
    io::{self, BufRead, Read, Write},
    path::{Path, PathBuf},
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

fn event_digest(time: f64, events: &[(f64, &[u8])]) -> Result<String> {
    let mut w = Encoder(EVENT_DOMAIN.to_vec());
    let mut previous = 0.;
    for &(at, event) in events {
        if !at.is_finite() || at < previous {
            return Err(error("invalid or unordered digital event"));
        }
        previous = at;
        if at <= time {
            w.digital_event(at, event);
        }
    }
    sha256::digest(w.0.as_slice()).map_err(cache_error)
}

fn build_identity() -> Result<&'static str> {
    if let Some(sha) = option_env!("ZAMS_BUILD_SHA") {
        return Ok(sha);
    }
    // Same-version development builds must not share prefixes. Hash once
    // per process and fail closed if the image cannot be read.
    static IMAGE: std::sync::OnceLock<io::Result<String>> = std::sync::OnceLock::new();
    IMAGE
        .get_or_init(|| {
            #[cfg(target_os = "linux")]
            let image = File::open("/proc/self/exe")?;
            #[cfg(not(target_os = "linux"))]
            let image = File::open(std::env::current_exe()?)?;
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
    digital: Option<DigitalBinding>,
}

impl PrefixCacheKey {
    /// Fingerprint the initialized simulator's inputs, independent of its
    /// current solution. The prefix includes events exactly at `time`.
    pub fn compute(sim: &Simulator, time: f64, inputs: &PrefixInputs<'_>) -> Result<Self> {
        if !time.is_finite()
            || time < 0.
            || inputs.solver_version.is_empty()
            || inputs.build_fingerprint.trim().is_empty()
            || inputs.solver_mode.trim().is_empty()
            || !inputs.temperature.is_finite()
            || !inputs.tnom.is_finite()
        {
            return Err(error("invalid prefix cache inputs"));
        }
        let mut w = Encoder(Vec::new());
        w.blob(b"zams/prefix/v2");
        w.blob(env!("CARGO_PKG_VERSION").as_bytes());
        w.blob(inputs.solver_version.as_bytes());
        w.blob(inputs.build_fingerprint.as_bytes());
        w.blob(build_identity()?.as_bytes());
        w.blob(inputs.solver_mode.as_bytes());
        w.float(time);
        w.flag(inputs.dc);
        w.float(inputs.temperature);
        w.float(inputs.tnom);
        w.blob(inputs.extra);
        w.blob(b"solver");
        match sim.circuit.reduced_preset {
            None => w.blob(b"cx"),
            Some(ReducedPreset::Ax) => w.blob(b"ax"),
            Some(ReducedPreset::Mx { reference_max_step }) => {
                w.blob(b"mx");
                w.float(reference_max_step);
            }
        }
        encode_config(&sim.config, &mut w);
        encode_policy(sim, &mut w)?;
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
            if !matches!(runner.protocol_version, 1 | 2) || runner.design_id.is_empty() {
                return Err(error("invalid digital runner identity"));
            }
            w.word(DigitalCheckpointEnvelope::SCHEMA_VERSION.into());
            w.word(runner.protocol_version.into());
            w.blob(runner.design_id);
            Some(DigitalBinding {
                protocol_version: runner.protocol_version,
                events_sha256,
            })
        } else {
            None
        };
        Ok(Self {
            hex: sha256::digest(w.0.as_slice()).map_err(cache_error)?,
            digital,
        })
    }

    pub fn as_hex(&self) -> &str {
        &self.hex
    }
}

fn encode_config(c: &Config, w: &mut Encoder) {
    w.words(&[
        c.method as u64,
        c.errpreset as u64,
        c.sparse_lu_mode as u64,
        c.chord_depth.into(),
        c.osdi_workers as u64,
    ]);
    for flag in [
        c.uic,
        c.condense,
        c.reduced_newton,
        c.reduced_step_control,
        c.observe_trajectory_hash,
        c.keep_noise_clock,
        c.step_ladder,
        c.adaptive,
    ] {
        w.flag(flag);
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
        c.white_noise_seed,
        c.noise_fmax.map(f64::to_bits),
    ] {
        w.flag(option.is_some());
        if let Some(value) = option {
            w.word(value);
        }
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

fn encode_policy(sim: &Simulator, w: &mut Encoder) -> Result<()> {
    let circuit = &sim.circuit;
    // Channel models, switches, drivers and transitions use the checkpoint
    // encoding, starting *after* the core that includes future source edges.
    let (mut layout, mut params) = circuit.checkpoint_key_from((FNV_OFFSET, FNV_OFFSET), true);
    layout.word(sim.guards.len() as u64);
    for guard in sim.guards.iter() {
        guard.hash_definition(&mut layout, &mut params)?;
    }
    circuit.hash_probe_eligibility(&mut params);
    w.words(&[layout.0, params.0]);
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
    // Process-level solver overrides must remain fixed for the run.
    // These controllers retain history that disk checkpoints omit. Binding
    // the flag alone cannot reproduce that history after a prefix restore.
    const UNSAVED_CONTROLLERS: [&str; 3] = [
        "ZAMS_MX_LADDER_HYST",
        "ZAMS_MX_PROACTIVE_DAMP",
        "ZAMS_MX_CAL_GEAR",
    ];
    for name in UNSAVED_CONTROLLERS.into_iter().chain([
        "ZAMS_MX_PRED_GEAR",
        "ZAMS_MX_SOFT_CROSSING",
        "ZAMS_MX_CHARGE_TRTOL_MULT",
        "ZAMS_MX_FAST_PI",
        "ZAMS_MX_RING",
        "ZAMS_MX_DAMP_STEPS",
        "ZAMS_MX_GEAR_LTE",
        "ZAMS_MX_GEAR_FAST_PI",
        "ZAMS_MX_GEAR_FUSED",
        "ZAMS_MX_ADAPTIVE_CHORD",
        "ZAMS_MX_FLOW_DC_PATTERN",
        "ZAMS_AX_FROZEN_GATE",
        "ZAMS_MX_DORMANT_UV",
        "ZAMS_MX_AFFINE_SCHUR",
        "ZAMS_MX_AFFINE_UV",
        "ZAMS_OSDI_BATCH",
        "ZAMS_EXPERIMENTAL_ANCHOR",
        "ZAMS_TRAL_LOCAL_WAKE",
    ]) {
        let value = std::env::var_os(name);
        if UNSAVED_CONTROLLERS.contains(&name) && value.as_deref() == Some("1".as_ref()) {
            return Err(error(format!(
                "incremental cache does not support {name}=1: controller history is not serialized"
            )));
        }
        w.flag(value.is_some());
        if let Some(v) = value {
            w.blob(v.as_encoded_bytes());
        }
    }
    Ok(())
}

fn encode_circuit(circuit: &Circuit, time: f64, w: &mut Encoder) -> Result<()> {
    let core = &circuit.core;
    // The existing layout digest contains no source values or times. Also
    // require the disk validator to accept every model's portable identity.
    let (layout, _) = circuit.checkpoint_key(true)?;
    w.word(layout.0);
    w.word(core.physical_unknowns as u64);
    for names in [&core.names, &core.branches] {
        w.word(names.len() as u64);
        for (name, &node) in names {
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
    w.floats(&core.q.atol);
    // Newton reltol, abstol, vntol are distinct from Config's LTE budget.
    w.floats(&core.tolerances);
    w.floats(&[core.temperature, core.flux_rate_atol, core.gmin]);
    w.flag(core.dc_prediction);
    w.flag(circuit.tight_initial_dc);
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
        w.floats(&[port.z0, port.dc]);
    }
    w.word(core.norton_ports.len() as u64);
    for p in &core.norton_ports {
        w.nodes(&[p.node, p.return_node, p.ref_node]);
        w.floats(&p.levels);
        w.word(p.direction as u64);
        w.optional_float(p.slope);
        w.floats(&[p.g_pub, p.delta_abs, p.delta_rel, p.transition]);
    }
    w.word(circuit.switches.len() as u64);
    for (s, &initial) in circuit.switches.iter().zip(&core.switch_initial_on) {
        w.nodes(&[s.p, s.n]);
        w.flag(initial);
        w.flag(s.control.is_some());
        if let Some((a, b)) = s.control {
            w.nodes(&[a, b]);
        }
        w.floats(&[s.ron, s.roff, s.threshold, s.hysteresis]);
    }
    w.word(core.diodes.len() as u64);
    for d in &core.diodes {
        w.nodes(&[d.p, d.n]);
        w.flag(d.level_one);
        w.floats(&[
            d.isat,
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
    for (a, b, source) in &core.sources {
        w.nodes(&[*a, *b]);
        source_prefix(source, time, w);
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
    }
    Ok(())
}

fn source_prefix(source: &Source, time: f64, w: &mut Encoder) {
    match source {
        Source::Dc(value) => {
            w.blob(b"dc");
            w.word(value.to_bits());
        }
        Source::Pwl(points) => pwl_prefix(points, time, w),
        Source::RepeatingPwl(p) => {
            pwl_prefix(&p.points, time, w);
            if p.points.last().is_some_and(|point| point.0 <= time) {
                w.blob(b"repeat");
                w.words(&[p.repeat as u64, p.period.to_bits()]);
            }
        }
        Source::Pulse(p) => {
            w.blob(b"pulse");
            w.word(p.lo.to_bits());
            // Once an edge starts its slope depends on the entire ramp.
            // After the first cycle all periodic parameters are bound.
            let [_, (high, _), (falling, _), (low, _), (next, _)] = p.points(p.delay);
            w.word((p.delay <= time) as u64);
            if p.delay <= time {
                w.floats(&[p.delay, p.hi, p.rise, high]);
            }
            w.word((falling <= time) as u64);
            if falling <= time {
                w.floats(&[p.width, p.fall, low]);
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
}

fn pwl_prefix(points: &[(f64, f64)], time: f64, w: &mut Encoder) {
    w.blob(b"pwl");
    let n = points.partition_point(|p| p.0 <= time);
    w.word(n as u64);
    if n == 0 {
        // The solver holds the first level to the left of the first knot.
        w.word(points[0].1.to_bits());
        return;
    }
    for &(t, value) in &points[..n] {
        w.floats(&[t, value]);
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
        if state.is_empty() || !matches!(binding.protocol_version, 1 | 2) {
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
        Self::header(&binding, b"zams/cosim-wire/v1", state)
    }

    fn encode(&self, key: &PrefixCacheKey, w: &mut Encoder) -> Result<()> {
        if self.runner_state.len() as u64 > MAX_FILE {
            return Err(error("invalid digital checkpoint size"));
        }
        w.0.extend(
            Self::header(&self.binding, key.as_hex().as_bytes(), self.runner_state())
                .map_err(cache_error)?,
        );
        w.0.extend(self.runner_state());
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
    fn decode(key: &PrefixCacheKey, bytes: &[u8]) -> Option<Self> {
        let (body, checksum) = bytes.split_last_chunk::<SHA_HEX>()?;
        if sha256::digest(body).ok()?.as_bytes() != checksum {
            return None;
        }
        let mut r = Decoder(
            body.strip_prefix(MAGIC)?
                .strip_prefix(key.as_hex().as_bytes())?,
        );
        let time = r.nonnegative().ok()?;
        let golden_output_hash = r.word().ok()?;
        let image = r.blob().ok()?;
        if r.flag().ok()? != key.digital.is_some() {
            return None;
        }
        let digital = if key.digital.is_some() {
            Some(DigitalCheckpointEnvelope::decode(&mut r, key)?)
        } else {
            None
        };
        if !r.0.is_empty() || golden_output_hash == 0 {
            return None;
        }
        // ZAMSCKP: magic, layout, full params, workers, trajectory, time.
        let (payload, tail) = image.split_last_chunk::<8>()?;
        if fnv1a(FNV_OFFSET, payload).to_le_bytes() != *tail
            || !payload.starts_with(Simulator::ANALOG_CHECKPOINT_MAGIC)
            || payload.get(32..40)? != golden_output_hash.to_le_bytes()
            || payload.get(40..48)? != time.to_le_bytes()
        {
            return None;
        }
        Some(Self {
            time,
            golden_output_hash,
            checkpoint: image.to_vec(),
            digital,
        })
    }
}

/// Process-shared, entry-count-bounded LRU. Only files in the cache's own
/// namespace participate. Entries larger than 256 MiB are refused.
#[derive(Clone, Debug)]
pub struct PrefixCacheStore {
    root: PathBuf,
    capacity: usize,
}

impl PrefixCacheStore {
    pub fn new(root: impl AsRef<Path>, capacity: usize) -> Result<Self> {
        if capacity == 0 {
            return Err(error("zero prefix cache capacity"));
        }
        fs::create_dir_all(root.as_ref()).map_err(cache_error)?;
        let store = Self {
            root: root.as_ref().to_owned(),
            capacity,
        };
        let _guard = store.lock().map_err(cache_error)?;
        store.evict().map_err(cache_error)?;
        Ok(store)
    }

    pub fn entry_path(&self, key: &PrefixCacheKey) -> PathBuf {
        self.root.join(format!("{}.zprefix", key.as_hex()))
    }

    fn lock(&self) -> io::Result<File> {
        let lock = OpenOptions::new()
            .create(true)
            .truncate(false)
            .read(true)
            .write(true)
            .open(self.root.join(".zprefix.lock"))?;
        lock.lock()?;
        Ok(lock)
    }

    // Avoid equal mtimes on rapid hits or wall-clock rollback. The lock's
    // mtime is the last assigned timestamp and survives closing the store.
    fn touch(lock: &File, file: &File) -> io::Result<()> {
        let now = SystemTime::now();
        let stamp = lock
            .metadata()?
            .modified()?
            .checked_add(Duration::from_millis(1))
            .map_or(now, |t| t.max(now));
        lock.set_modified(stamp)?;
        file.set_modified(stamp)
    }

    fn evict(&self) -> io::Result<()> {
        let mut entries = Vec::new();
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
                entries.push((entry.metadata()?.modified()?, entry.path()));
            }
        }
        entries.sort_unstable();
        for (_, path) in entries.iter().rev().skip(self.capacity) {
            fs::remove_file(path)?;
        }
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
        let digital = match (&key.digital, runner_state) {
            (Some(binding), Some(runner_state)) => Some(DigitalCheckpointEnvelope {
                binding: binding.clone(),
                runner_state,
            }),
            (None, None) => None,
            _ => {
                return Err(error(
                    "runner identity and checkpoint must be supplied together",
                ))
            }
        };
        let golden = sim
            .trajectory_digest()
            .ok_or_else(|| error("incomplete prefix trajectory"))?;
        let mut image = Vec::new();
        sim.save_analog(&mut image)?;
        let mut w = Encoder(MAGIC.to_vec());
        w.0.extend(key.as_hex().as_bytes());
        w.float(sim.time);
        w.word(golden);
        w.blob(&image);
        w.flag(digital.is_some());
        if let Some(envelope) = digital {
            envelope.encode(&key, &mut w)?;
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
        // All publishers share this lock. Never open an abandoned file
        // for writing, even if it has the expected temporary filename.
        let tmp = self.root.join(".zprefix.tmp");
        match fs::remove_file(&tmp) {
            Ok(()) => (),
            Err(e) if e.kind() == io::ErrorKind::NotFound => (),
            Err(e) => return Err(e),
        }
        let mut f = File::create_new(&tmp)?;
        let result = (|| {
            f.write_all(bytes)?;
            Self::touch(&guard, &f)?;
            f.sync_all()?;
            drop(f);
            fs::rename(&tmp, self.entry_path(key))
        })();
        if let Err(e) = result {
            let _ = fs::remove_file(tmp);
            return Err(e);
        }
        self.evict()?;
        #[cfg(unix)]
        File::open(&self.root)?.sync_all()?;
        Ok(())
    }

    /// Invalid, truncated, oversized or unreadable files are misses.
    pub fn get(&self, key: &PrefixCacheKey) -> Option<PrefixCacheEntry> {
        let guard = self.lock().ok()?;
        let path = self.entry_path(key);
        let meta = path.symlink_metadata().ok()?;
        if !meta.is_file() || meta.len() > MAX_FILE {
            return None;
        }
        let file = OpenOptions::new().read(true).write(true).open(path).ok()?;
        let mut bytes = Vec::new();
        (&file).take(MAX_FILE + 1).read_to_end(&mut bytes).ok()?;
        if bytes.len() as u64 != meta.len() {
            return None;
        }
        let entry = PrefixCacheEntry::decode(key, &bytes)?;
        Self::touch(&guard, &file).ok()?;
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
        // Ask the disk writer for its actual versioned identity. Portable
        // in-memory checkpoints have a size limit and exclude delay lines.
        let mut template = Vec::new();
        sim.save_analog(&mut template)?;
        let Some(destination) = template
            .strip_prefix(Simulator::ANALOG_CHECKPOINT_MAGIC)
            .and_then(|p| p.first_chunk::<16>())
        else {
            return Ok(false);
        };
        let mut image = entry.checkpoint;
        let Some((body, tail)) = image.split_last_chunk_mut::<8>() else {
            return Ok(false);
        };
        let Some((header, _)) = body.split_first_chunk_mut::<48>() else {
            return Ok(false);
        };
        if entry.time.to_bits() != time.to_bits() || header[8..16] != destination[..8] {
            return Ok(false);
        }
        // The ordinary ZAMSCKP parameter word includes the entire future.
        // Only after verifying the entry SHA, original disk checksum, time,
        // layout and destination prefix identity, rebind that one word in
        // the private copy. The disk reader still validates every section.
        if header[16..24] != destination[8..] {
            header[16..24].copy_from_slice(&destination[8..]);
            tail.copy_from_slice(&fnv1a(FNV_OFFSET, body).to_le_bytes());
        }
        Ok(sim.restart_analog(image.as_slice()).is_ok())
    }
}

/// Check every accepted time/state via the solver's cumulative trajectory
/// digest, then compare the endpoint state and charge arrays bit for bit.
/// An unobserved history can never establish equivalence.
pub fn verify_cold_equivalence(cold: &Simulator, cached: &Simulator) -> Result<()> {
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
    {
        return Err(error(
            "prefix replay differs from cold trajectory or history is incomplete",
        ));
    }
    Ok(())
}
