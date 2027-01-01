//! Value-only continuation of an accepted transient on a compatible worker.
#[path = "boundary_checkpoint.rs"]
mod boundary;
#[path = "disk_checkpoint.rs"]
mod disk;
use super::*;
use crate::{guard::GuardMemory, vams::Transition, PortReport, SsL2e, Switch};

/// Immutable in-process checkpoint. Clones share accepted numerical arrays.
/// The path word is opaque digital branch history supplied by the caller.
/// Native models requiring arena-private history cannot export this format.
#[derive(Clone, Debug)]
pub struct PortableCheckpoint {
    layout_hash: u64,
    static_params_hash: u64,
    time: f64,
    x: Arc<[f64]>,
    path_word: Arc<[u8]>,
    trajectory_hash: u64,
    source_charge: SourceChargeLedger,
    q: Arc<[f64]>,
    qdot: Arc<[f64]>,
    initial_dc: bool,
    // A cold start without DC need not be an explicit UIC start.
    uic_start: bool,
    floating_jump: Option<f64>,
    terminal_history: Option<Arc<TerminalHistory>>,
    dense_promoted: [bool; 2],
    reduced_fallbacks: ReducedFallbacks,
    newton: Option<Arc<[u8]>>,
    // Disk and clock-window restarts replay limiters. Portable branches exclude them.
    limiter_states: Option<Arc<[f64]>>,
    bound_step: f64,
    truncation: Option<Arc<[f64]>>,
    tral: Option<Arc<[u8]>>,
    // Store only live waves and launch queues. The destination supplies
    // the segmented model, bound by the static parameter fingerprint.
    channel_history: Option<Arc<[u8]>>,
    controller: Controller,
    transitions: Arc<[Transition]>,
    drivers: Arc<[SsL2e]>,
    switches: Arc<[Switch]>,
    guards: Arc<[GuardMemory]>,
    norton: Arc<[NortonObservation]>,
    norton_drives: Arc<[crate::NortonRamp]>,
    // Analog images have no reports. Share the live copy-on-write probe
    // table instead of copying it on both capture and installation.
    reports: Vec<((u32, u32), PortReport)>,
    probes: Arc<Vec<CurrentProbe>>,
    stats: Stats,
    conservation: crate::Conservation,
}

// Decode the controller markers against the destination's observations
// before changing its workspace. Only this checked state can be attached.
#[derive(Clone)]
pub(crate) struct CheckedState {
    controller: Controller,
    evolution: Option<Arc<crate::circuit::ModalLayout>>,
    tral: Option<crate::TralImage>,
    channels: Arc<[crate::passive::Channel]>,
}

impl PortableCheckpoint {
    pub fn layout_hash(&self) -> u64 {
        self.layout_hash
    }
    pub fn static_params_hash(&self) -> u64 {
        self.static_params_hash
    }
    pub fn time(&self) -> f64 {
        self.time
    }
    pub fn x(&self) -> &Arc<[f64]> {
        &self.x
    }
    pub fn path_word(&self) -> &[u8] {
        &self.path_word
    }
    pub fn trajectory_hash(&self) -> u64 {
        self.trajectory_hash
    }

    // Keep the checkpoint representation private. The window verifier scales
    // these three vectors separately and requires exact continuation history.
    pub(crate) fn window_state(&self) -> [&[f64]; 3] {
        [&self.x, &self.q, &self.qdot]
    }

    pub(crate) fn same_window_history(&self, other: &Self) -> bool {
        self.newton == other.newton && self.same_probe_history(other)
    }

    // The dithered probe has its own Jacobian and never supplies the
    // continuation. Only the nominal replay must match Newton history.
    pub(crate) fn same_probe_history(&self, other: &Self) -> bool {
        fn exact(a: &[f64], b: &[f64]) -> bool {
            a.iter().all(|v| v.is_finite()) && crate::sparse_lu::same_stamp(a, b)
        }
        fn optional(a: &Option<Arc<[f64]>>, b: &Option<Arc<[f64]>>) -> bool {
            match (a, b) {
                (Some(a), Some(b)) => exact(a, b),
                (None, None) => true,
                _ => false,
            }
        }
        fn samples(a: &[ChargeSample], b: &[ChargeSample]) -> bool {
            a.len() == b.len()
                && a.iter().zip(b).all(|(a, b)| {
                    a.time.is_finite()
                        && a.time.to_bits() == b.time.to_bits()
                        && exact(&a.x, &b.x)
                        && exact(&a.q, &b.q)
                })
        }
        fn same_controller(a: &Controller, b: &Controller) -> bool {
            a.noise_cell.is_none()
                && b.noise_cell.is_none()
                && a.freeze_next_cell == b.freeze_next_cell
                && a.next_h.is_finite()
                && a.next_h > 0.
                && a.next_h == b.next_h
                && a.previous_error.is_finite()
                && a.previous_error > 0.
                && a.previous_error == b.previous_error
                && a.ladder_dwell == b.ladder_dwell
                && a.damp == b.damp
                && a.alternating == b.alternating
                && exact(&a.delta, &b.delta)
                && samples(a.previous.as_slice(), b.previous.as_slice())
                && samples(&a.charge_history, &b.charge_history)
                && a.charge_history.dd3_valid == b.charge_history.dd3_valid
        }
        // Compare the actual memory bytes, including pending guard deadlines,
        // interrupted ramps and signed zero. A digest collision cannot certify a seam.
        fn same_boundary(a: &PortableCheckpoint, b: &PortableCheckpoint) -> bool {
            // After the length checks, an empty boundary encodes only the
            // zero report count and these five conservation words.
            if a.guards.is_empty()
                && a.drivers.is_empty()
                && a.transitions.is_empty()
                && a.reports.is_empty()
                && b.reports.is_empty()
            {
                let words = |c: crate::Conservation| {
                    (c.intervals, [c.r_v, c.r_i, c.r_q, c.r_e].map(f64::to_bits))
                };
                return words(a.conservation) == words(b.conservation);
            }
            let mut left = crate::disk_io::Encoder(Vec::with_capacity(48));
            if a.encode_boundary(&mut left, &[]).is_err() {
                return false;
            }
            let mut right = crate::disk_io::Encoder(Vec::with_capacity(left.0.len()));
            b.encode_boundary(&mut right, &[]).is_ok() && left.0 == right.0
        }
        self.layout_hash == other.layout_hash
            && self.static_params_hash == other.static_params_hash
            && self.path_word == other.path_word
            && self.time.is_finite()
            && self.time.to_bits() == other.time.to_bits()
            && self.initial_dc == other.initial_dc
            && self.uic_start == other.uic_start
            && self.floating_jump.is_none_or(f64::is_finite)
            && self.floating_jump.map(f64::to_bits) == other.floating_jump.map(f64::to_bits)
            && self.dense_promoted == other.dense_promoted
            && self.reduced_fallbacks == other.reduced_fallbacks
            && self.bound_step > 0.
            && self.bound_step == other.bound_step
            && optional(&self.limiter_states, &other.limiter_states)
            && optional(&self.truncation, &other.truncation)
            && self.tral == other.tral
            && self
                .switches
                .iter()
                .map(|s| s.on)
                .eq(other.switches.iter().map(|s| s.on))
            && same_controller(&self.controller, &other.controller)
            && self.probes.is_empty()
            && other.probes.is_empty()
            && self.norton.is_empty()
            && other.norton.is_empty()
            && self.norton_drives.is_empty()
            && other.norton_drives.is_empty()
            && self.guards.len() == other.guards.len()
            && self.drivers.len() == other.drivers.len()
            && self.transitions.len() == other.transitions.len()
            && same_boundary(self, other)
    }

    /// Conservative retained bytes including backing allocations, Arc headers and
    /// vector capacity. Shared arrays referenced twice are counted twice.
    pub fn size_bytes(&self) -> usize {
        fn slice<T>(s: &[T]) -> usize {
            2 * size_of::<usize>() + size_of_val(s)
        }
        let c = &self.controller;
        size_of::<Self>()
            + self.newton.as_deref().map_or(0, slice)
            + slice(&self.source_charge.sources)
            + self
                .source_charge
                .sources
                .iter()
                .filter_map(|s| s.name.as_deref())
                .map(|n| slice(n.as_bytes()))
                .sum::<usize>()
            + self.stats.failures.retained_bytes()
            + slice(&self.x)
            + slice(&self.path_word)
            + slice(&self.q)
            + slice(&self.qdot)
            + self.limiter_states.as_deref().map_or(0, slice)
            + self.truncation.as_deref().map_or(0, slice)
            + self.tral.as_deref().map_or(0, slice)
            + self.channel_history.as_deref().map_or(0, slice)
            + c.noise_cell.as_ref().map_or(0, |cell| {
                slice(&cell.current)
                    + slice(&cell.banks)
                    + slice(&cell.fitted)
                    + cell
                        .band
                        .as_deref()
                        .map_or(0, |b| slice(std::slice::from_ref(b)))
            })
            + slice(&c.delta)
            + slice(&c.alternating)
            + c.previous.as_ref().map_or(0, |p| slice(&p.x) + slice(&p.q))
            + 2 * size_of::<usize>()
            + size_of::<ChargeHistory>()
            + c.charge_history
                .iter()
                .map(|h| slice(&h.x) + slice(&h.q))
                .sum::<usize>()
            + slice(&self.transitions)
            + self
                .transitions
                .iter()
                .map(Transition::point_bytes)
                .sum::<usize>()
            + slice(&self.drivers)
            + slice(&self.switches)
            + slice(&self.guards)
            + slice(&self.norton)
            + slice(&self.norton_drives)
            + self.reports.capacity() * size_of::<((u32, u32), PortReport)>()
            + 2 * size_of::<usize>()
            + size_of_val(&*self.probes)
            + self.probes.capacity() * size_of::<CurrentProbe>()
            + self.terminal_history.as_ref().map_or(0, |h| {
                2 * size_of::<usize>()
                    + size_of_val(&**h)
                    + h.pins.capacity() * size_of::<terminal::PinState>()
            })
    }

    pub(crate) fn validate(
        &self,
        circuit: &Circuit,
        config: &Config,
        guards: &[SsE2l],
    ) -> Result<CheckedState> {
        portable_history(circuit)?;
        let (layout, params) = key(circuit, config, guards, true)?;
        if layout != self.layout_hash {
            return Err(error("portable checkpoint layout mismatch"));
        }
        if params != self.static_params_hash || self.uic_start != (self.time == 0. && config.uic) {
            return Err(error("portable checkpoint static parameter mismatch"));
        }
        let tral = self
            .tral
            .as_deref()
            .map(|bytes| crate::TralImage::unpack(circuit, bytes))
            .transpose()?;
        let mut state = self.checked_state(circuit, guards, tral)?;
        if let Some(history) = &self.channel_history {
            let mut r = crate::disk_io::Decoder(history);
            state.channels = self.decode_channels(circuit, config, &mut r, true)?;
            if !r.0.is_empty() {
                return Err(crate::disk_io::invalid());
            }
        }
        Ok(state)
    }

    fn checked_state(
        &self,
        circuit: &Circuit,
        guards: &[SsE2l],
        tral: Option<crate::TralImage>,
    ) -> Result<CheckedState> {
        let mut controller = self.controller.clone();
        let evolution =
            circuit.restore_modal_rows(&mut controller.alternating, guards, &self.probes)?;
        // After consuming modal markers, Trap can only have zero or one
        // turn. Reject exhausted counters before the next step adds one.
        if controller.alternating.iter().any(|&v| v > 1)
            || [
                self.stats.accepted,
                self.stats.rejected,
                self.stats.damping_steps,
            ]
            .contains(&u64::MAX)
        {
            return Err(crate::disk_io::invalid());
        }
        Ok(CheckedState {
            controller,
            evolution,
            tral,
            channels: circuit.channels.clone(),
        })
    }

    fn prepare_newton(
        &self,
        circuit: &Circuit,
        config: &Config,
        state: &CheckedState,
    ) -> Result<crate::circuit::NewtonReplay> {
        circuit.prepare_newton_replay(
            self.newton.as_deref(),
            config,
            &self.x,
            self.reduced_fallbacks,
            &state.evolution,
        )
    }

    fn attach(
        &self,
        mut circuit: Circuit,
        config: Config,
        mut guards: SnapshotData<Vec<SsE2l>>,
        lineage: Arc<()>,
        state: CheckedState,
        replay: crate::circuit::NewtonReplay,
    ) -> Simulator {
        circuit.evolution = state.evolution;
        circuit.channels = state.channels;
        circuit.floating_jump = self.floating_jump;
        circuit.terminal_history.clone_from(&self.terminal_history);
        circuit.set_dense_promoted(self.dense_promoted);
        circuit.set_reduced_fallbacks(self.reduced_fallbacks);
        circuit.install_newton_replay(replay);
        circuit.transitions = self.transitions.clone();
        // A shared driver array already has a matching breakpoint index.
        circuit.finish_input_edit();
        if !Arc::ptr_eq(circuit.drivers.storage(), &self.drivers) {
            circuit.drivers = crate::driver_breaks::Drivers::new(self.drivers.clone());
        }
        circuit.switches = self.switches.clone();
        circuit.norton_drives = self.norton_drives.clone();
        let accepted = Accepted {
            initial_dc: self.initial_dc,
            startup_dc: None,
            bound_step: self.bound_step,
            native: None,
            tral: state.tral,
            truncation: self.truncation.clone(),
            time: self.time,
            x: self.x.clone(),
            circuit: circuit.clone(),
            q: self.q.clone(),
            qdot: self.qdot.clone(),
        };
        if !self.guards.is_empty() {
            for (guard, &memory) in guards.iter_mut().zip(self.guards.iter()) {
                guard.restore(memory);
            }
        }
        Simulator {
            event_shooting: false,
            defer_clock_projection: false,
            sampled_clock: false,
            switch_plates: Vec::new(),
            uic_warnings: Vec::new(),
            tangent_scope: TangentScope::for_circuit(&circuit),
            scratch: TrialScratch::default(),
            source_charge: self.source_charge.clone(),
            lineage,
            accepted,
            circuit,
            config,
            guards,
            time: self.time,
            x: self.x.clone(),
            controller: state.controller,
            trajectory_hash: self.trajectory_hash,
            stats: self.stats.clone(),
            norton: self.norton.to_vec().into(),
            reports: self.reports.iter().copied().collect::<PortReports>().into(),
            current_probes: SnapshotData(self.probes.clone()),
            conservation_stats: self.conservation,
            flight_record: crate::flight::FlightRecord::disabled(),
        }
    }
}

fn portable_history(circuit: &Circuit) -> Result<()> {
    if circuit.stateful() {
        return Err(error("native model requires an arena-local state snapshot"));
    }
    if !circuit.line_history.is_empty() || circuit.channels.iter().any(|c| !c.is_segmented()) {
        return Err(error(
            "portable checkpoint cannot store delay histories; use a simulator snapshot",
        ));
    }
    Ok(())
}

fn key(
    circuit: &Circuit,
    config: &Config,
    guards: &[SsE2l],
    launch_events: bool,
) -> Result<(u64, u64)> {
    // Declaration checks may query mutable model parameters and bind
    // clocked charge. Never revoke the live native SAMPLE during capture.
    if circuit.traits().osdi && config.noise_seed().is_some() {
        config.check_noise_declarations(&circuit.worker_without_probes(&[])?)?;
    } else {
        config.check_noise_declarations(circuit)?;
    }
    finish_key(
        circuit,
        config,
        guards,
        circuit.checkpoint_key(launch_events)?,
        &circuit.solver_policy()?,
    )
}

fn finish_key(
    circuit: &Circuit,
    config: &Config,
    guards: &[SsE2l],
    (mut layout, mut params): (crate::fingerprint::Digest, crate::fingerprint::Digest),
    policy: &zams_api::SolverPolicy,
) -> Result<(u64, u64)> {
    // Modal z, Q, -F and both multistep samples occupy stable, unused
    // interior slots in the normal image. Reject a changed projection or
    // newly probed interior before decoding any of those slots as voltages.
    circuit.hash_evolution(&mut layout);
    // Verified prefixes also require a matching layout. The circuit latches
    // reduced Newton only on step entry, so use the launch configuration.
    if circuit.ax_static_qr_active_with(config.reduced_newton) {
        layout.word(u64::from_le_bytes(*b"AXQR0001"));
    }
    layout.word(guards.len() as u64);
    for g in guards {
        g.hash_definition(&mut layout, &mut params)?;
    }
    params.bytes(&circuit.policy_record(config, policy)?);
    if let Some(tag) = circuit.stale_lu_band_tag(config.sparse_lu_mode) {
        params.words(&tag);
    }
    Ok((layout.0, finish_params(circuit, config, params)))
}

fn finish_params(
    circuit: &Circuit,
    config: &Config,
    mut params: crate::fingerprint::Digest,
) -> u64 {
    if config.spd_ldlt {
        params.word(crate::sparse_lu::ldl::FINGERPRINT);
    }
    params.words(&[
        config.method as u64,
        config.sparse_lu_mode as u64,
        config.adaptive as u64,
    ]);
    // Preserve the existing parameter fingerprint for the default budget.
    if config.errpreset != ErrPreset::Moderate {
        params.word(config.errpreset as u64);
    }
    params.numbers(&[
        config.min_step,
        config.max_step,
        config.initial_step,
        config.rtol,
        config.atol,
    ]);
    params.word(config.trtol.map_or(u64::MAX, f64::to_bits));
    if let Some(q) = config.chgtol {
        params.words(&[u64::from_le_bytes(*b"CHGTOL  "), q.to_bits()]);
    }
    if let Some(seed) = config.white_noise_seed {
        params.word(seed);
        if config.noise_scale != 1. {
            params.words(&[
                u64::from_le_bytes(*b"NOISEAMP"),
                config.noise_scale.to_bits(),
            ]);
        }
        circuit.hash_noise_sources(&mut params);
    }
    if let Some(fmax) = config.noise_fmax {
        params.words(&[u64::from_le_bytes(*b"NOISECLK"), fmax.to_bits()]);
        if let Some(low) = config.noise_fmin {
            params.words(&[u64::from_le_bytes(*b"NOISEMIN"), low.to_bits()]);
        }
        if !config.noise_flicker {
            params.word(u64::from_le_bytes(*b"WHITECLK"));
        }
        if config.noise_scale == 0. && config.noise_seed().is_some() {
            params.word(u64::from_le_bytes(*b"QUIETCLK"));
        }
    }
    match &config.backend {
        Backend::Auto => params.word(0),
        Backend::Sparse => params.word(1),
        Backend::Schur {
            border,
            num_workers,
        } => {
            params.words(&[2, *num_workers as u64, border.len() as u64]);
            for &i in border {
                params.word(i as u64);
            }
        }
    }
    // The circuit latches TRAL settings when its simulator is initialized.
    // Config is public and can subsequently be edited independently.
    params.word(circuit.tral.is_some() as u64);
    if let Some(t) = circuit.tral {
        params.words(&[
            t.rho_v.to_bits(),
            t.max_latent_steps.into(),
            t.enable_incremental_scatter as u64,
        ]);
    }
    // Untagged checkpoints retain the original checked-solve fingerprint.
    if circuit.fast_solve() {
        params.words(&[u64::from_le_bytes(*b"FASTSOLV"), 1]);
    }
    // Linear stages never defer a check, so their fingerprint is unchanged.
    if circuit.traits().nonlinear() && circuit.interior_full_newton(circuit.fast_solve()) {
        params.words(&[u64::from_le_bytes(*b"INTNEWT1"), 1]);
    }
    // The next step takes its residual math from config and the latched
    // batch policy. Version both scalar and direct-current reduced paths.
    if config.reduced_newton {
        let fast = zams_osdi::MappedStamp::fast_residual_enabled(config.reduced_newton);
        params.words(&[u64::from_le_bytes(*b"REDRESI1"), fast as u64]);
        if !matches!(config.backend, Backend::Schur { .. }) {
            circuit.hash_probe_eligibility(&mut params);
        }
    }
    if let Some((radius, theta)) = circuit.affine_probe_limits(config.condense) {
        let (sample_radius, sample_theta) = circuit.sample_probe_limits();
        params.words(&[
            u64::from_le_bytes(*b"AFFPROBE"),
            radius.to_bits(),
            theta.to_bits(),
            u64::from_le_bytes(*b"PUREPRB1"),
            radius.min(sample_radius).to_bits(),
            theta.min(sample_theta).to_bits(),
        ]);
    }
    // Unset and explicit zero can both disable cross-stage prediction,
    // while only the former enables the default interior Newton radius.
    if let Some(radius) = circuit.interior_probe_radius(config.condense) {
        params.words(&[u64::from_le_bytes(*b"INTPROBE"), radius.to_bits()]);
    }
    if config.sqrt2_ladder() {
        params.words(&[u64::from_le_bytes(*b"SQRT2GR1"), 2]);
    } else if config.step_ladder {
        params.words(&[u64::from_le_bytes(*b"STEPGRID"), 8]);
    }
    // These settings may be checkpointed before the step copies them to the circuit.
    if config.chord_depth != 1 {
        params.words(&[u64::from_le_bytes(*b"CHORDDEP"), config.chord_depth.into()]);
    }
    if circuit.tral.is_some_and(|t| t.certify) {
        params.words(&[u64::from_le_bytes(*b"TRALCERT"), 1]);
    }
    if config.condense {
        params.words(&[u64::from_le_bytes(*b"CONDENSE"), 1]);
    }
    // Keep full Newton checkpoints compatible while distinguishing the request
    // even when the solver falls back to full Newton.
    if config.reduced_newton {
        params.words(&[
            u64::from_le_bytes(*b"REDNEWTO"),
            1,
            crate::circuit::PASSIVE_BORDER_TAG,
        ]);
        // Match Simulator::reduced_step_control so inactive requests keep the old key.
        if config.reduced_step_control
            && config.adaptive
            && config.noise_seed().is_none()
            && circuit.drivers.is_empty()
        {
            params.word(u64::from_le_bytes(*b"REDSTEP1"));
        }
    }
    // Preserve legacy keys when step policy follows the Newton selection.
    if config
        .mx_step_policy
        .is_some_and(|enabled| enabled != config.reduced_newton)
    {
        params.word(u64::from_le_bytes(*b"MXSTEP01"));
    }
    // Explicit certified TRAL can have identical settings without Newton bypass.
    if circuit.checkpoint_osdi_bypass() {
        params.words(&[u64::from_le_bytes(*b"OSBYPASS"), 1]);
    }
    params.0
}

impl Simulator {
    // Test the ordered checkpoint tags independently of the SOLVPOL2 record
    // preceding them. None reproduces the empty pre-cutover default policy.
    #[cfg(test)]
    pub(crate) fn test_params_with_policy(&self, source: Option<&Self>) -> Result<u64> {
        assert!(self.guards.is_empty());
        let (_, mut params) = self.circuit.checkpoint_key(true)?;
        if let Some(sim) = source {
            let policy = sim.circuit.resolved_policy(&sim.config)?;
            params.bytes(&zams_api::encode_solvpol2(&policy).map_err(error)?);
        }
        Ok(finish_params(&self.circuit, &self.config, params))
    }

    // The root preserves the same Newton history as a public snapshot.
    // Speculation may still fail, including before the first clock stop.
    pub(crate) fn window_root(&self) -> Result<Arc<SimSnapshot>> {
        let cp = self.window_checkpoint()?;
        let mut controller = cp.controller;
        // An arena-local snapshot already owns the immutable modal layout.
        if self.circuit.evolution.is_some() {
            controller
                .alternating
                .clone_from(&self.controller.alternating);
        }
        Ok(self.snapshot_from(&self.accepted, controller))
    }

    // Internal windows share the same circuit and inputs. Use disk restart's
    // limiter contract and the live image, without packing or imposing the
    // portable branch size limit. Histories outside this image stay serial.
    pub(crate) fn window_checkpoint(&self) -> Result<PortableCheckpoint> {
        let c = &self.circuit;
        c.check_modal_monitors(&self.guards, &self.current_probes)?;
        if !self.matches_accepted()
            || self.event_shooting
            || self.flight_record.enabled()
            || self.charge_ledger().is_some()
            || c.terminal_history.is_some()
            || c.has_delay_history()
            || c.has_adapter_bypass()
            || c.affine_probe_limits(self.config.condense).is_some()
            || c.tral.is_some()
            || self.accepted.tral.is_some()
            || self.config.noise_seed().is_some()
            || self.controller.noise_cell.is_some()
            || !self.norton.is_empty()
            || !self.reports.is_empty()
            || !self.current_probes.is_empty()
        {
            return Err(error("clock window needs sequential continuation"));
        }
        c.check_disk_native()?;
        // Only a matching, noise-free accepted sample reaches here. Its
        // controller is current and needs no history reset.
        let hashes = key(c, &self.config, &self.guards, true)?;
        let cp = self.checkpoint_values(hashes, &[], &self.accepted, self.controller.clone());
        if c.stateful() != cp.limiter_states.is_some()
            || cp
                .window_state()
                .iter()
                .any(|v| v.len() != self.x.len() || !crate::linear::all_finite(v))
        {
            return Err(error("unsupported clock window restart state"));
        }
        Ok(cp)
    }

    // Windows must still verify the live Newton path, including any full
    // solver fallback. Config is latched at step entry.
    pub(crate) fn needs_window_replay(&self) -> bool {
        self.cross_step_chords(self.config.method)
            || self.circuit.reduced_newton
            || self.config.reduced_newton
    }

    // Like read_disk, complete all fallible validation and limiter replay
    // before installing the accepted state. The live prefix owns diagnostics.
    pub(crate) fn install_window(&mut self, cp: &PortableCheckpoint) -> Result<()> {
        if key(&self.circuit, &self.config, &self.guards, true)?
            != (cp.layout_hash, cp.static_params_hash)
        {
            return Err(error("incompatible clock window"));
        }
        let state = cp.checked_state(&self.circuit, &self.guards, None)?;
        let replay = cp.prepare_newton(&self.circuit, &self.config, &state)?;
        let native = cp
            .limiter_states
            .as_ref()
            .map(|states| {
                self.circuit
                    .replay_limiters(cp.time, &cp.x, None, states.iter().copied(), None)
            })
            .transpose()?;
        if self.needs_window_replay() {
            // Discard the destination's pivot history only after all fallible
            // work. attach restores the promotion flags and fallback streak.
            self.circuit.reset_replay_caches();
        }
        let warnings = std::mem::take(&mut self.uic_warnings);
        self.install_checkpoint(cp, self.circuit.clone(), state, replay);
        self.accepted.native = native;
        self.uic_warnings = warnings;
        Ok(())
    }

    /// Capture an accepted branch point, including the adaptive step history.
    pub fn checkpoint(&self, path_word: &[u8]) -> Result<PortableCheckpoint> {
        const LIMIT: usize = 100 * 1024;
        portable_history(&self.circuit)?;
        if path_word.len() >= LIMIT {
            return Err(error("path word exceeds portable checkpoint limit"));
        }
        let (mut cp, tral) = self.capture_checkpoint(path_word)?;
        cp.tral = tral.as_ref().map(crate::TralImage::pack);
        if !self.circuit.channels.is_empty() {
            let mut w = crate::disk_io::Encoder(Vec::new());
            for channel in self.circuit.channels.iter() {
                channel.encode_portable(&mut w, LIMIT)?;
            }
            cp.channel_history = Some(w.0.into());
        }
        let bytes = cp.size_bytes();
        if bytes >= LIMIT {
            // A live Vec can have substantial spare capacity. Copy just
            // the active probes if that makes this branch fit.
            let spare = (cp.probes.capacity() - cp.probes.len()) * size_of::<CurrentProbe>();
            if bytes - spare < LIMIT {
                cp.probes = Arc::new(cp.probes.to_vec());
                return Ok(cp);
            }
            return Err(error(
                "portable checkpoint exceeds the sub-100 KiB size limit",
            ));
        }
        Ok(cp)
    }

    // Disk restart consumes the live image directly, without the portable
    // size budget or an intermediate pack/unpack cycle.
    fn capture_checkpoint(
        &self,
        path_word: &[u8],
    ) -> Result<(PortableCheckpoint, Option<crate::TralImage>)> {
        self.circuit
            .check_modal_monitors(&self.guards, &self.current_probes)?;
        let hashes = key(&self.circuit, &self.config, &self.guards, true)?;
        // An edited bias needs a fresh Q and flow evaluation. Keep its
        // SAMPLE and any limiter callbacks off the running worker as well.
        let sampled;
        let a = if self.matches_accepted() {
            &self.accepted
        } else {
            let worker = self.circuit.worker_without_probes(&[])?;
            sampled = Accepted::sample(&worker, self.time, self.x.clone())?;
            &sampled
        };
        if self.config.reduced_newton && !matches!(self.config.backend, Backend::Schur { .. }) {
            if let Some(image) = &a.native {
                self.circuit.validate_checkpoint_limiters(
                    self.time,
                    &self.x,
                    a.tral.as_ref(),
                    image,
                )?;
            }
        }
        let cp = self.checkpoint_values(hashes, path_word, a, self.saved_controller());
        Ok((cp, a.tral.clone()))
    }

    fn checkpoint_values(
        &self,
        (layout_hash, static_params_hash): (u64, u64),
        path_word: &[u8],
        a: &Accepted,
        mut controller: Controller,
    ) -> PortableCheckpoint {
        self.circuit.save_modal_rows(&mut controller.alternating);
        PortableCheckpoint {
            layout_hash,
            static_params_hash,
            time: self.time,
            x: self.x.clone(),
            path_word: if path_word.is_empty() {
                Arc::default()
            } else {
                path_word.into()
            },
            trajectory_hash: self.trajectory_hash,
            source_charge: self.source_charge.clone(),
            initial_dc: a.initial_dc,
            uic_start: self.time == 0. && self.config.uic,
            floating_jump: self.circuit.floating_jump,
            terminal_history: self.circuit.terminal_history.clone(),
            dense_promoted: self.circuit.dense_promoted(),
            reduced_fallbacks: self.circuit.reduced_fallbacks(),
            newton: self.newton_history(),
            // Keep the accepted limiter bits paired with a.tral. A dormant
            // device's last native bias can differ from the circuit endpoint.
            limiter_states: a
                .native
                .as_ref()
                .map(|image| limiter_values(image).collect()),
            bound_step: a.bound_step,
            q: a.q.clone(),
            qdot: a.qdot.clone(),
            truncation: a.truncation.clone(),
            tral: None,
            channel_history: None,
            controller,
            transitions: self.circuit.transitions.clone(),
            drivers: self.circuit.drivers.storage().clone(),
            switches: self.circuit.switches.clone(),
            guards: if self.guards.is_empty() {
                Arc::default()
            } else {
                self.guards.iter().map(SsE2l::memory).collect()
            },
            norton: if self.norton.is_empty() {
                Arc::default()
            } else {
                self.norton.as_slice().into()
            },
            norton_drives: self.circuit.norton_drives.clone(),
            reports: self.reports.iter().map(|(id, r)| (*id, *r)).collect(),
            probes: self.current_probes.0.clone(),
            stats: self.stats.clone(),
            conservation: self.conservation_stats,
        }
    }

    /// Restore validated values into the destination's own solver and native arenas.
    /// A compatibility error leaves the destination unchanged.
    pub fn resume(&mut self, cp: &PortableCheckpoint) -> Result<()> {
        let state = cp.validate(&self.circuit, &self.config, &self.guards)?;
        let replay = cp.prepare_newton(&self.circuit, &self.config, &state)?;
        self.install_checkpoint(cp, self.circuit.clone(), state, replay);
        Ok(())
    }

    fn install_checkpoint(
        &mut self,
        cp: &PortableCheckpoint,
        circuit: Circuit,
        state: CheckedState,
        replay: crate::circuit::NewtonReplay,
    ) {
        circuit.prepare_branch(self.config.osdi_workers);
        // This is still the same run. Independent workers start without one.
        let flight_record = std::mem::replace(
            &mut self.flight_record,
            crate::flight::FlightRecord::disabled(),
        );
        let mut next = cp.attach(
            circuit,
            self.config.clone(),
            self.guards.clone(),
            self.lineage.clone(),
            state,
            replay,
        );
        // Retain capacity only. Clear the logical lengths so even a
        // changed modal layout sees freshly initialized padding. Derived
        // plans, history rings and native state must start cold.
        fn recycle<T>(v: &mut Vec<T>) -> Vec<T> {
            v.clear();
            std::mem::take(v)
        }
        let old = &mut self.scratch;
        next.scratch.history = recycle(&mut old.history);
        next.scratch.noise = recycle(&mut old.noise);
        next.scratch.bias = recycle(&mut old.bias);
        next.scratch.chord = recycle(&mut old.chord);
        next.scratch.charge_defects = recycle(&mut old.charge_defects);
        next.scratch.mid_charge = recycle(&mut old.mid_charge);
        // Sampling belongs to the enclosing replay, not the saved state.
        next.sampled_clock = self.sampled_clock;
        next.flight_record = flight_record;
        *self = next;
    }

    /// The pool validates the root once per worker before dispatch.
    pub(crate) fn start_branch(
        &self,
        cp: &PortableCheckpoint,
        state: CheckedState,
    ) -> Result<Self> {
        let replay = cp.prepare_newton(&self.circuit, &self.config, &state)?;
        self.circuit.prepare_branch(self.config.osdi_workers);
        Ok(cp.attach(
            self.circuit.clone(),
            self.config.clone(),
            self.guards.clone(),
            Arc::new(()),
            state,
            replay,
        ))
    }

    /// Start an independent worker directly at a branch point without replaying DC.
    pub fn worker_clone(&self, cp: &PortableCheckpoint) -> Result<Self> {
        let state = cp.validate(&self.circuit, &self.config, &self.guards)?;
        let circuit = self.circuit.worker_clone()?;
        circuit.set_osdi_workers(self.config.osdi_workers);
        let replay = cp.prepare_newton(&circuit, &self.config, &state)?;
        Ok(cp.attach(
            circuit,
            self.config.clone(),
            self.guards.clone(),
            Arc::new(()),
            state,
            replay,
        ))
    }
}

#[test]
fn window_checkpoint_preserves_solver_choices_and_replays_limiters_atomically() -> Result<()> {
    use crate::{circuit::REDUCED_FAILURE_LIMIT, CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let pin = b.node("pin");
    b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.voltage(pin, GROUND, Source::Dc(0.001));
    let mut live = Simulator::new(
        b.build()?,
        Config {
            backend: Backend::Sparse,
            method: Method::SpiceTrap,
            reduced_newton: true,
            chord_depth: 3,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    live.step(1e-6)?;
    live.circuit.set_dense_promoted([true, false]);
    live.circuit.set_reduced_failures(REDUCED_FAILURE_LIMIT);
    let cp = live.window_checkpoint()?;
    let mut worker = live.disk_replay(live.window_root()?.as_ref())?;
    assert!(cp.same_window_history(&worker.window_checkpoint()?));
    worker.circuit.set_reduced_failures(1);
    assert!(!cp.same_window_history(&worker.window_checkpoint()?));
    worker.circuit.set_reduced_failures(REDUCED_FAILURE_LIMIT);
    worker.circuit.set_dense_promoted([false, true]);
    assert!(!cp.same_window_history(&worker.window_checkpoint()?));
    worker.circuit.set_reduced_failures(0);
    let before = worker.window_checkpoint()?;
    let mut corrupt = cp.clone();
    let states = Arc::make_mut(corrupt.limiter_states.as_mut().unwrap());
    states[0] = states[0].next_up();
    assert!(worker.install_window(&corrupt).is_err());
    assert!(before.same_window_history(&worker.window_checkpoint()?));
    worker.install_window(&cp)?;
    assert_eq!(worker.circuit.reduced_failures(), REDUCED_FAILURE_LIMIT);
    assert_eq!(worker.circuit.dense_promoted(), [true, false]);
    assert_eq!(worker.accepted_osdi_states(0), Some([0.001].as_slice()));
    assert!(cp.same_window_history(&worker.window_checkpoint()?));
    assert!(cp.same_window_history(&live.window_checkpoint()?));
    Ok(())
}

#[test]
fn checkpoint_binds_explicit_uic_only_until_the_first_step() -> Result<()> {
    let mut sim = Simulator::new(
        crate::parse_netlist("R1 x 0 1k\nC1 x 0 1u")?,
        Config::default(),
        vec![],
        false,
    )?;
    for uic in [false, true] {
        sim.config.uic = uic;
        let start = sim.checkpoint(&[])?;
        let mut disk = Vec::new();
        sim.save_analog(&mut disk)?;
        // The last section before the empty context length and checksum
        // must distinguish an explicit non-UIC start from a legacy image.
        let (&flag, body) = disk[..disk.len() - 16].split_last().unwrap();
        assert!(body.ends_with(b"UICSTART"));
        assert_eq!(flag, u8::from(uic));
        sim.config.uic = !uic;
        assert!(sim.resume(&start).is_err());
        let err = sim.restart_analog(&disk[..]).unwrap_err();
        assert!(
            err.to_string()
                .contains("circuit or configuration mismatch"),
            "{err}"
        );
        // Isolate the UICSTART check from the policy mismatch by changing
        // just the startup flag in an otherwise valid image.
        let mut wrong_flag = disk.clone();
        let size = wrong_flag.len();
        wrong_flag[size - 17] ^= 1;
        let checksum = crate::fnv1a(crate::FNV_OFFSET, &wrong_flag[..size - 8]);
        wrong_flag[size - 8..].copy_from_slice(&checksum.to_le_bytes());
        sim.config.uic = uic;
        let err = sim.restart_analog(&wrong_flag[..]).unwrap_err();
        assert!(err.to_string().contains("startup mismatch (UIC)"), "{err}");
        sim.resume(&start)?;
        sim.restart_analog(&disk[..])?;
    }
    sim.step(1e-6)?;
    let running = sim.checkpoint(&[])?;
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;
    // Only the startup section disappears. SOLVPOL2 continues to bind UIC.
    assert!(!disk[..disk.len() - 17].ends_with(b"UICSTART"));
    sim.config.uic = false;
    assert!(sim.resume(&running).is_err());
    assert!(sim.restart_analog(&disk[..]).is_err());
    sim.config.uic = true;
    sim.resume(&running)?;
    sim.restart_analog(&disk[..])?;
    Ok(())
}

#[test]
fn checkpoint_rejects_crossing_reduced_newton_modes() -> Result<()> {
    let mut sim = Simulator::new(
        crate::parse_netlist("R1 x 0 1\nC1 x 0 1u")?,
        Config::default(),
        vec![],
        true,
    )?;
    let full = sim.checkpoint(&[])?;
    sim.config.reduced_newton = true;
    let reduced = sim.checkpoint(&[])?;
    assert_eq!(full.layout_hash(), reduced.layout_hash());
    assert_ne!(full.static_params_hash(), reduced.static_params_hash());
    assert!(sim.resume(&full).is_err());
    sim.resume(&reduced)?;
    sim.config.reduced_newton = false;
    assert!(sim.resume(&reduced).is_err());
    sim.resume(&full)?;
    Ok(())
}

#[test]
fn checkpoint_rejects_mismatched_reduced_step_control() -> Result<()> {
    let mut sim = Simulator::new(
        crate::parse_netlist("R1 x 0 1\nC1 x 0 1u")?,
        Config {
            reduced_newton: true,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let standard = sim.checkpoint(&[])?;
    sim.config.reduced_step_control = true;
    assert!(sim.resume(&standard).is_err());
    let reduced = sim.checkpoint(&[])?;
    sim.resume(&reduced)?;
    sim.config.reduced_step_control = false;
    assert!(sim.resume(&reduced).is_err());
    sim.resume(&standard)?;

    sim.config.adaptive = false;
    let fixed = sim.checkpoint(&[])?;
    sim.config.reduced_step_control = true;
    sim.resume(&fixed)
}

#[test]
fn transient_checkpoint_replays_a_falling_ramp_across_worker_counts() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};

    let h = 2f64.powi(-20);
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let out = b.node("out");
    let id = b.transition_voltage(input, GROUND, 1., h, 4. * h, 4. * h)?;
    b.resistor(input, out, 1.);
    b.capacitor(out, GROUND, h);
    let build = |circuit, osdi_workers| {
        let config = Config {
            osdi_workers,
            backend: Backend::Sparse,
            initial_step: h,
            max_step: h,
            ..Default::default()
        };
        Simulator::new(circuit, config, vec![], true)
    };
    let mut circuit = b.build()?;
    // Only the live circuit receives the event. The other worker must
    // recover the pending corner and adaptive history from the checkpoint.
    let mut resumed = build(circuit.worker_clone()?, 20)?;
    Arc::make_mut(&mut circuit.transitions)[id.0].drive(0., -0., h, false, None)?;
    let mut live = build(circuit, 1)?;
    live.advance(3. * h)?;
    assert_eq!(live.voltage(input), 0.5);
    let cp = live.checkpoint(b"fall")?;
    resumed.resume(&cp)?;
    assert_eq!(resumed.config.osdi_workers, 20);
    assert_eq!(resumed.time.to_bits(), cp.time().to_bits());
    assert_eq!(resumed.trajectory_hash, cp.trajectory_hash());
    let corner = 5. * h;
    let stop = 7. * h;
    let mut landed = false;
    for sim in [&live, &resumed] {
        let ramp = &sim.circuit.transitions[id.0];
        assert_eq!(ramp.next_break(sim.time), Some(corner));
        assert_eq!(ramp.value(corner).to_bits(), (-0.0_f64).to_bits());
    }
    let bits = |values: &[f64]| values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    while live.time < stop {
        let a = live.step(stop)?.0;
        let b = resumed.step(stop)?.0;
        landed |= a.end == corner;
        assert_eq!(a.method, b.method);
        assert_eq!(a.start.to_bits(), b.start.to_bits());
        assert_eq!(a.middle.to_bits(), b.middle.to_bits());
        assert_eq!(a.end.to_bits(), b.end.to_bits());
        assert_eq!(bits(&a.first), bits(&b.first));
        assert_eq!(bits(&a.stage), bits(&b.stage));
        assert_eq!(bits(&a.last), bits(&b.last));
        assert_eq!(
            bits(live.accepted_charge()),
            bits(resumed.accepted_charge())
        );
        assert_eq!(bits(live.accepted_qdot()), bits(resumed.accepted_qdot()));
        assert_eq!(live.stats.rejected, resumed.stats.rejected);
        assert_eq!(live.trajectory_hash, resumed.trajectory_hash);
    }
    assert!(landed);
    assert!(live.voltage(out) > 0. && live.voltage(out) < 0.5);
    Ok(())
}

#[test]
fn invalid_turns_and_exhausted_counters_never_install() -> Result<()> {
    let mut sim = Simulator::new(
        crate::parse_netlist("R1 x 0 1\nC1 x 0 1u")?,
        Config::default(),
        vec![],
        true,
    )?;
    let mut before = Vec::new();
    sim.save_analog(&mut before)?;
    let mut source = sim.worker_clone(&sim.checkpoint(&[])?)?;
    for turns in [2, usize::MAX, 0] {
        Arc::make_mut(&mut source.controller.alternating)[0] = turns;
        if turns == 0 {
            source.stats.accepted = u64::MAX;
            source.stats.min_accepted = 0.;
        }
        let mut bad = Vec::new();
        source.save_analog(&mut bad)?;
        assert!(sim.restart_analog(&bad[..]).is_err());
        let mut after = Vec::new();
        sim.save_analog(&mut after)?;
        assert_eq!(before, after);
    }
    Ok(())
}

#[test]
fn portable_size_limit_includes_history_and_owned_path_bytes() -> Result<()> {
    const LIMIT: usize = 100 * 1024;
    let mut sim = Simulator::new(
        crate::parse_netlist("R1 x 0 1\nC1 x 0 1u")?,
        Config::default(),
        vec![],
        true,
    )?;
    sim.step(1e-3)?;
    let base = sim.checkpoint(&[])?;
    let mut path = vec![0xff; LIMIT - base.size_bytes() - 1];
    path[0] = 0;
    let saved = sim.checkpoint(&path)?;
    assert_eq!(saved.size_bytes(), LIMIT - 1);
    path.push(0);
    assert!(sim.checkpoint(&path).is_err());
    path.pop();
    assert_eq!(saved.path_word(), path);
    sim.step(1e-3)?;
    sim.resume(&saved)?;
    assert_eq!(sim.time.to_bits(), base.time().to_bits());
    assert_eq!(sim.trajectory_hash, base.trajectory_hash());
    Ok(())
}
