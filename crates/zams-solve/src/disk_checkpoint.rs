//! Versioned, little-endian continuation at an accepted analog step. Bind to
//! the destination circuit before installing any state. Diagnostic timing and
//! scratch factorization caches belong to the destination process.
use super::*;
use crate::disk_io::{invalid, Decoder, Encoder};
use std::io::{ErrorKind, Read, Write};

// Indices are bounded by 1e7. Leave white-only images byte compatible.
const HAS_FMIN: u64 = 1u64 << 60;
const HAS_FITTED: u64 = 1 << 61;
const HAS_BANKS: u64 = 1 << 63;
const HAS_PARENT_DRAW: u64 = 1 << 62;
const LINE_HISTORY: u64 = u64::from_le_bytes(*b"TLINHST1");
const LIMITER_STATES: u64 = u64::from_le_bytes(*b"OSDILIM1");
// Preserve the V1 wire spelling for every supported adapter preset.
const ADAPTER_BYPASS: &[u8; 8] = b"MXBYPAS1";
const PROBE_BIASES: u64 = u64::from_le_bytes(*b"PRBBIAS1");
const SOURCE_CHARGE: &[u8; 8] = b"SRCCHG01";
const UIC_START: &[u8; 8] = b"UICSTART";
const FLOATING_JUMP: &[u8; 8] = b"FLTJUMP1";
const DENSE_PROMOTION: &[u8; 8] = b"DNSPROM1";
const REDUCED_FALLBACKS: &[u8; 8] = b"REDFALL1";
const MX_LANCZOS_DISABLED: &[u8; 8] = b"MXLZOFF1";
const MX_CONTROL: &[u8; 8] = b"MXCTRL01";
const MX_RESERVED: &[u8; 12] = &[0; 12];
// Required for every solver configuration that can carry a factor.
// Even an empty history must be distinguishable from a pre-history file.
const NEWTON_HISTORY: &[u8; 8] = b"NEWTONT1";
const REDUCED_STEPS: &[u8; 8] = b"REDSTEP1";

// The tag occupies the old context-length slot. Its little-endian value
// exceeds the maximum image size, so a legacy reader rejects the length
// before copying any context. The stencil's previous time is already in
// the controller. No method is inferred from the configured preference.
const PROBE_QDT: &[u8; 8] = b"PROBQDT1";

impl crate::Terminal {
    fn encode(self, w: &mut Encoder) {
        use crate::TerminalDevice::*;
        let (kind, index) = match self.device {
            Mos1(i) => (0, i),
            Bjt(i) => (1, i),
            Jfet(i) => (2, i),
            Diode(i) => (3, i),
            Bsim4(i) => (4, i),
            Osdi(i) => (5, i),
            Capacitor(i) => (6, i),
        };
        w.word(kind);
        w.word(index as u64);
        w.word(self.pin as u64);
    }
}

impl TerminalHistory {
    // Bind waveform prefixes to the current law and sorted physical pins.
    // The evolving charges and rates belong only in the checkpoint.
    pub(crate) fn encode_prefix_pins(&self, w: &mut Encoder) {
        w.blob(PROBE_QDT);
        w.word(self.pins.len() as u64);
        for p in &self.pins {
            p.terminal.encode(w);
        }
    }

    fn encode(&self, w: &mut Encoder) {
        w.0.extend_from_slice(PROBE_QDT);
        w.word((24 + self.pins.len() * 80) as u64);
        w.float(self.start);
        w.float(self.middle);
        w.word(self.pins.len() as u64);
        for p in &self.pins {
            p.terminal.encode(w);
            for v in [p.previous_q, p.q, p.rate]
                .into_iter()
                .chain(p.current)
                .chain([p.settled])
            {
                w.float(v);
            }
        }
    }

    fn decode(c: &Circuit, end: f64, mut r: Decoder<'_>) -> Result<Self> {
        use crate::TerminalDevice::*;
        let start = r.nonnegative()?;
        let middle = r.finite()?;
        let count = r.count(80)?;
        if count == 0
            || count * 80 != r.0.len()
            || start > end
            || (middle != 0.5 && middle != GAMMA)
        {
            return Err(invalid());
        }
        let mut pins: Vec<terminal::PinState> = Vec::new();
        pins.try_reserve_exact(count).map_err(|_| invalid())?;
        for _ in 0..count {
            let kind = r.word()?;
            let i = r.size()?;
            let device = match kind {
                0 => Mos1(i),
                1 => Bjt(i),
                2 => Jfet(i),
                3 => Diode(i),
                4 => Bsim4(i),
                5 => Osdi(i),
                6 => Capacitor(i),
                _ => return Err(invalid()),
            };
            let pin = r.size()?;
            let terminal = crate::Terminal { device, pin };
            if pin >= c.pin_count(device).ok_or_else(invalid)?
                || pins.last().is_some_and(|p| p.terminal >= terminal)
            {
                return Err(invalid());
            }
            pins.push(terminal::PinState {
                terminal,
                previous_q: r.finite()?,
                q: r.finite()?,
                rate: r.finite()?,
                current: [r.finite()?, r.finite()?, r.finite()?],
                settled: r.finite()?,
            });
        }
        Ok(Self {
            start,
            middle,
            end,
            pins,
        })
    }
}

enum Restore {
    Fresh,
    Prepared,
    // PrefixCacheStore verified all inputs through the cut. The full source
    // schedule can differ, but MXBYPAS1 still checks the original header.
    VerifiedPrefix,
}

fn check_image_size(size: usize, limit: usize) -> Result<()> {
    if size > limit {
        return Err(error(format!(
            "analog checkpoint exceeds image-size limit ({size} bytes > {limit} bytes)"
        )));
    }
    Ok(())
}

// Delta, turn counters and idle rows often contain long runs of zeroes.
// Each zero byte in FNV-1a only multiplies by the prime, modulo 2^64.
fn image_hash(mut hash: u64, bytes: &[u8]) -> u64 {
    const ZERO_BLOCK: u64 = 0x100000001b3_u64.wrapping_pow(32);
    let (blocks, tail) = bytes.as_chunks::<32>();
    for block in blocks {
        hash = if *block == [0; 32] {
            hash.wrapping_mul(ZERO_BLOCK)
        } else {
            fnv1a(hash, block)
        };
    }
    fnv1a(hash, tail)
}

impl Encoder {
    fn sample(&mut self, s: &ChargeSample) {
        self.float(s.time);
        self.floats(&s.x);
        self.floats(&s.q);
    }

    fn finish_image(
        mut self,
        boundary: Option<&[u8]>,
        context: &[u8],
        limit: usize,
        (hashed, hash): (usize, u64),
    ) -> Result<Vec<u8>> {
        // A typed event boundary is the first blob inside the caller context.
        // Check the entire image before copying either part into the buffer.
        let len = context
            .len()
            .saturating_add(boundary.map_or(0, |b| 8 + b.len()));
        let size = self.0.len().saturating_add(len).saturating_add(16);
        check_image_size(size, limit)?;
        self.0
            .try_reserve_exact(size - self.0.len())
            .map_err(|_| invalid())?;
        self.word(len as u64);
        if let Some(boundary) = boundary {
            self.blob(boundary);
        }
        self.0.extend_from_slice(context);
        self.word(image_hash(hash, &self.0[hashed..]));
        Ok(self.0)
    }
}
impl Decoder<'_> {
    fn sample(&mut self, n: usize, q: usize, end: f64) -> Result<ChargeSample> {
        // The controller divides by the interval from this earlier endpoint.
        let time = self.nonnegative()?;
        if time >= end {
            return Err(invalid());
        }
        Ok(ChargeSample {
            time,
            x: self.finite_floats(n)?,
            q: self.finite_floats(q)?,
        })
    }
}

impl PortableCheckpoint {
    pub(super) fn decode_channels(
        &self,
        circuit: &Circuit,
        config: &Config,
        r: &mut Decoder<'_>,
        launch_events: bool,
    ) -> Result<Arc<[crate::passive::Channel]>> {
        let mut channels = circuit.channels.clone();
        if !channels.is_empty() {
            let tolerances = circuit.newton_tolerances();
            for channel in Arc::make_mut(&mut channels) {
                channel.decode(r, self.time, launch_events)?;
                channel.set_echo_tolerance(tolerances, config, !circuit.line_history.is_empty());
            }
        }
        Ok(channels)
    }
}

impl Simulator {
    /// Eight-byte prefix shared by analog disk images and nested bridge checkpoints.
    pub const ANALOG_CHECKPOINT_MAGIC: &'static [u8; 8] = b"ZAMSCKP\0";

    fn disk_template(&self) -> Result<(PortableCheckpoint, Option<crate::TralImage>)> {
        if self.guards.len() != self.circuit.typed_guards().count()
            || !self.circuit.drivers.is_empty()
            || (!self.circuit.transitions.is_empty() && self.circuit.event_bindings.is_empty())
            || !self.norton.is_empty()
            || !self.reports.is_empty()
        {
            return Err(error("disk restart requires an analog-only circuit"));
        }
        self.capture_checkpoint(&[])
    }

    /// Write numerical continuation state for an independently built compatible
    /// analog simulator. The caller owns atomic file publication. Restoring
    /// these legacy bytes starts a fresh source charge ledger at the cut.
    /// Use [Self::save_analog_with_source_charge] to retain its history.
    pub fn save_analog(&self, out: impl Write) -> Result<()> {
        self.save_analog_with_context(out, &[])
    }

    /// Include the source charge ledger in the checksummed analog image.
    /// Older readers do not understand this optional section.
    pub fn save_analog_with_source_charge(&self, out: impl Write) -> Result<()> {
        let (cp, tral) = self.disk_template()?;
        self.write_disk(out, &[], &cp, tral.as_ref(), true)
    }

    /// Include caller-owned continuation data (for example, measurement integrals)
    /// in the same checksummed image as the numerical state.
    pub fn save_analog_with_context(&self, out: impl Write, context: &[u8]) -> Result<()> {
        let (cp, tral) = self.disk_template()?;
        self.write_disk(out, context, &cp, tral.as_ref(), false)
    }

    pub(crate) fn save_bridge_group(&self) -> Result<Vec<u8>> {
        self.encode_bridge_group(None)
    }

    pub(crate) fn encode_bridge_group(
        &self,
        separate_charge: Option<&mut Vec<SourceChargeLedger>>,
    ) -> Result<Vec<u8>> {
        let (cp, tral) = self.capture_checkpoint(&[])?;
        let mut context = Encoder(Vec::new());
        cp.encode_boundary(&mut context, self.circuit.norton_ports())?;
        let include_charge = separate_charge.is_none();
        if let Some(ledgers) = separate_charge {
            ledgers.push(cp.source_charge.clone());
        }
        self.encode_disk(None, &context.0, &cp, tral.as_ref(), include_charge)
    }

    fn write_disk(
        &self,
        mut out: impl Write,
        context: &[u8],
        cp: &PortableCheckpoint,
        tral: Option<&crate::TralImage>,
        include_charge: bool,
    ) -> Result<()> {
        let mut boundary = Encoder(Vec::new());
        let events = !self.circuit.event_bindings.is_empty();
        if events {
            cp.encode_boundary(&mut boundary, &[])?;
        }
        let image = self.encode_disk(
            events.then_some(boundary.0.as_slice()),
            context,
            cp,
            tral,
            include_charge,
        )?;
        out.write_all(&image)
            .and_then(|_| out.flush())
            .map_err(|e| error(format!("writing analog checkpoint: {e}")))
    }

    fn encode_disk(
        &self,
        boundary: Option<&[u8]>,
        context: &[u8],
        cp: &PortableCheckpoint,
        tral: Option<&crate::TralImage>,
        include_charge: bool,
    ) -> Result<Vec<u8>> {
        let limit = self.disk_image_limit(cp);
        // The live stencil is a good estimate even when only partly populated.
        // Never reserve the delay or caller budgets from the image limit.
        let capacity = cp
            .size_bytes()
            .saturating_add(cp.limiter_states.as_deref().map_or(0, size_of_val));
        let mut w = Encoder(Vec::new());
        w.0.try_reserve_exact(capacity.min(limit))
            .map_err(|_| invalid())?;
        w.0.extend_from_slice(Self::ANALOG_CHECKPOINT_MAGIC);
        let mut prefix = (0, FNV_OFFSET);
        for v in [
            cp.layout_hash,
            cp.static_params_hash,
            self.config.osdi_workers as u64,
            cp.trajectory_hash,
        ] {
            w.word(v);
        }
        w.float(cp.time);
        w.flag(cp.initial_dc);
        w.float(cp.bound_step);
        for v in [&cp.x, &cp.q, &cp.qdot] {
            w.floats(v);
        }
        w.flag(cp.truncation.is_some());
        if let Some(v) = &cp.truncation {
            w.floats(v);
        }
        for channel in self.circuit.channels.iter() {
            channel.encode(&mut w);
        }
        w.flag(tral.is_some());
        if let Some(image) = tral {
            image.encode(&mut w);
        }
        let ts = self.circuit.disk_tral_stats();
        for v in [
            ts.total_device_evals,
            ts.active_evals,
            ts.latent_hits,
            ts.wake_events,
        ] {
            w.word(v);
        }
        if self.circuit.tral.is_some_and(|t| t.certify) {
            w.word(ts.certify_evals);
            w.word(ts.defect_wakes);
        }
        let c = &cp.controller;
        if self.config.noise_fmax.is_some() {
            w.flag(c.noise_cell.is_some());
            if let Some(cell) = &c.noise_cell {
                let colored = !cell.banks.is_empty();
                let mut tag = cell.index | if colored { HAS_BANKS } else { 0 };
                if !cell.fitted.is_empty() {
                    tag |= HAS_FITTED;
                }
                if cell.draw_seed != cell.seed {
                    tag |= HAS_PARENT_DRAW;
                }
                if cell.fmin() != self.config.noise_fmin {
                    return Err(error("noise_fmin changed since the last accepted cell"));
                }
                if let Some(low) = self.config.noise_fmin {
                    w.word(tag | HAS_FMIN);
                    w.float(low);
                } else {
                    w.word(tag);
                }
                if tag & HAS_PARENT_DRAW != 0 {
                    w.word(cell.draw_seed);
                }
                w.float(cell.max_c2);
                w.floats(&cell.current);
                if colored {
                    w.word(cell.banks.len() as u64);
                    for bank in cell.banks.iter() {
                        bank.encode(&mut w);
                    }
                }
                if !cell.fitted.is_empty() {
                    w.word(cell.fitted.len() as u64);
                    for bank in cell.fitted.iter() {
                        bank.encode(&mut w);
                    }
                }
            } else if let Some(low) = self.config.noise_fmin {
                // Initial or muted clock with no held current yet.
                w.word(HAS_FMIN);
                w.float(low);
            }
        }
        w.float(c.next_h);
        w.float(c.previous_error);
        if self.config.sqrt2_ladder() {
            w.word(c.ladder_dwell.into());
        }
        w.floats(&c.delta);
        w.0.extend(c.alternating.iter().flat_map(|&a| (a as u64).to_le_bytes()));
        w.word(c.damp as u64);
        w.flag(c.previous.is_some());
        if let Some(s) = &c.previous {
            w.sample(s);
        }
        w.word(c.charge_history.len() as u64);
        for s in c.charge_history.iter() {
            w.sample(s);
        }
        for s in cp.switches.iter() {
            w.flag(s.on);
        }
        w.word(cp.probes.len() as u64);
        for p in cp.probes.iter() {
            w.word(p.p.0 as u64);
            w.word(p.n.0 as u64);
            for v in [p.conductance, p.charge, p.min_n] {
                w.float(v);
            }
        }
        let s = &cp.stats;
        for v in [s.accepted, s.rejected, s.lte_rejected, s.damping_steps] {
            w.word(v);
        }
        w.float(s.min_accepted);
        w.float(s.max_c_igid_squared);
        let counts = s.rejection_reasons;
        for count in [counts.newton, counts.bound_step, counts.ringing] {
            w.word(count);
        }
        if include_charge && cp.source_charge.steps != 0 {
            w.0.extend_from_slice(SOURCE_CHARGE);
            cp.source_charge.encode(&mut w);
        }
        if !self.circuit.line_history.is_empty() {
            w.word(LINE_HISTORY);
            let length_at = w.0.len();
            w.word(0);
            self.circuit.encode_line_history(&mut w)?;
            let length = (w.0.len() - length_at - 8) as u64;
            w.0[length_at..length_at + 8].copy_from_slice(&length.to_le_bytes());
        }
        if let Some(states) = &cp.limiter_states {
            w.word(LIMITER_STATES);
            w.floats(states);
            if let Some(section) = self
                .circuit
                .encode_adapter_bypass(self.accepted.native.as_ref())
            {
                w.0.extend(ADAPTER_BYPASS);
                w.blob(&section);
                // Bind the bank to this exact prefix, including OSDILIM1.
                prefix = (w.0.len(), image_hash(FNV_OFFSET, &w.0));
                w.word(prefix.1);
            }
        }
        if self
            .circuit
            .affine_probe_limits(self.config.condense)
            .is_some()
        {
            w.word(PROBE_BIASES);
            for group in self.circuit.probe_biases() {
                w.word(group.len() as u64);
                for (index, bias) in group {
                    w.word(index as u64);
                    w.floats(&bias);
                }
            }
        }
        if cp.dense_promoted != [false; 2] {
            w.0.extend_from_slice(DENSE_PROMOTION);
            for flag in cp.dense_promoted {
                w.flag(flag);
            }
        }
        if cp.reduced_fallbacks.failures != 0 {
            w.0.extend_from_slice(REDUCED_FALLBACKS);
            w.word(cp.reduced_fallbacks.failures.into());
        }
        if cp.reduced_fallbacks.mx_lanczos_disabled {
            w.0.extend_from_slice(MX_LANCZOS_DISABLED);
        }
        if self.config.chord_depth > 1 || self.config.reduced_newton {
            w.0.extend_from_slice(NEWTON_HISTORY);
            w.blob(cp.newton.as_deref().unwrap_or_default());
        }
        if self.reduced_step_control() {
            w.0.extend_from_slice(REDUCED_STEPS);
            if let Some(crate::ReducedPreset::Mx { reference_max_step }) =
                self.circuit.reduced_preset
            {
                // V1 reserved fields for retired controller experiments.
                w.0.extend_from_slice(MX_CONTROL);
                w.float(reference_max_step);
                w.0.extend(MX_RESERVED);
            }
        }
        if let Some(time) = cp.floating_jump {
            w.0.extend_from_slice(FLOATING_JUMP);
            w.float(time);
        }
        w.blob(
            &self
                .circuit
                .policy_record(&self.config, &self.circuit.solver_policy()?)?,
        );
        // Encode both modes so an absent tag unambiguously means a legacy image.
        if cp.time == 0. {
            w.0.extend_from_slice(UIC_START);
            w.flag(cp.uic_start);
        }
        if let Some(history) = &cp.terminal_history {
            history.encode(&mut w);
        }
        w.finish_image(boundary, context, limit, prefix)
    }

    fn historical_disk_circuit(
        &self,
        expected: (u64, u64),
        prepared: bool,
    ) -> Result<(Circuit, bool)> {
        let mut circuit = self.circuit.clone();
        // Only the library words changed in v0.5.2's parameter fingerprint.
        // Reuse the alternate core across line realizations, never on save.
        let legacy = std::cell::OnceCell::new();
        let legacy_matches = |candidate: &Circuit, queues| -> Result<bool> {
            let Some(core) = *legacy.get_or_init(|| self.circuit.legacy_osdi_fingerprint()) else {
                return Ok(false);
            };
            let base = candidate.checkpoint_key_from(core, queues);
            Ok(finish_key(
                candidate,
                &self.config,
                &self.guards,
                base,
                &candidate.solver_policy()?,
            )? == expected)
        };
        if (prepared || circuit.channels.is_empty()) && legacy_matches(&circuit, true)? {
            return Ok((circuit, true));
        }
        if !circuit.channels.is_empty() {
            // The destination itself may already be running a legacy image.
            use crate::passive::LegacyLines;
            let matches = |candidate: &Circuit, queues| -> Result<bool> {
                Ok(
                    key(candidate, &self.config, &self.guards, queues)? == expected
                        || legacy_matches(candidate, queues)?,
                )
            };
            // Only the current realization needs source-band refinement. A
            // matching historical fingerprint binds the original operator.
            if circuit
                .reset_channels(self.accepted.initial_dc, true)
                .is_ok()
            {
                if matches(&circuit, true)? {
                    return Ok((circuit, true));
                }
                for channel in Arc::make_mut(&mut circuit.channels) {
                    channel.use_legacy_model(LegacyLines::HalfDelay, self.accepted.initial_dc)?;
                }
                circuit.refresh_line_bound();
                circuit.legacy_line_model = true;
                if matches(&circuit, true)? {
                    return Ok((circuit, true));
                }
            }
            for version in [LegacyLines::Mixed, LegacyLines::Segmented] {
                for channel in Arc::make_mut(&mut circuit.channels) {
                    channel.use_legacy_model(version, self.accepted.initial_dc)?;
                }
                circuit.refresh_line_bound();
                circuit.legacy_line_model = true;
                for queues in [true, false] {
                    if matches(&circuit, queues)? {
                        return Ok((circuit, queues));
                    }
                }
            }
        }
        Err(error("analog checkpoint circuit or configuration mismatch"))
    }

    /// Open an analog checkpoint directly, including historical line models
    /// whose source bandwidth exceeds the fresh-run synthesis budget. Returns
    /// the restored simulator and the caller-owned checkpoint context.
    pub fn from_analog_checkpoint(
        circuit: Circuit,
        config: Config,
        dc: bool,
        input: impl Read,
    ) -> Result<(Self, Vec<u8>)> {
        let mut sim = Self::initialize(circuit, config, vec![], dc, false)?;
        let context = sim.read_analog(input, Restore::Fresh, true)?;
        Ok((sim, context))
    }

    /// Verify the checksum, topology, parameters, integration settings and
    /// array dimensions before replacing the destination's accepted state.
    pub fn restart_analog(&mut self, input: impl Read) -> Result<()> {
        self.read_analog(input, Restore::Prepared, false).map(drop)
    }

    /// Restore the solver and return the caller-owned part of the verified image.
    pub fn restart_analog_with_context(&mut self, input: impl Read) -> Result<Vec<u8>> {
        self.read_analog(input, Restore::Prepared, true)
    }

    fn disk_image_limit(&self, cp: &PortableCheckpoint) -> usize {
        // Only use fixed dimensions. The five solution-width arrays exist at
        // startup, but cp.size_bytes() grows with history, noise and probes.
        let template = size_of_val(cp)
            .saturating_add(size_of_val(&*cp.x).saturating_mul(5))
            .saturating_add(size_of_val(&*cp.switches))
            .saturating_add(size_of_val(&*cp.guards))
            .saturating_add(size_of_val(&*cp.transitions))
            .saturating_add(size_of_val(&*cp.drivers))
            .saturating_add(size_of_val(&*cp.norton));
        let local = self.circuit.truncation_size().saturating_sub(cp.x.len());
        let delays = self
            .circuit
            .channels
            .iter()
            .fold(self.circuit.line_history.len(), |rows, channel| {
                rows.saturating_add(channel.waves.len())
            });
        // Allow for caller context, a full Gear stencil and native Jacobian
        // anchors. Each 16 MiB delay window holds over 340k endpoints, even
        // at 40 bytes per endpoint plus an 8-byte arrival. Never preallocate it.
        (256usize << 20)
            .saturating_add(template.saturating_mul(8))
            .saturating_add(cp.limiter_states.as_deref().map_or(0, size_of_val))
            .saturating_add(local.saturating_mul(1024))
            .saturating_add(delays.saturating_mul(16 << 20))
            .min(2 << 30)
            .min(isize::MAX as usize - 1)
    }

    fn disk_payload(body: &[u8]) -> Result<&[u8]> {
        body.strip_prefix(Self::ANALOG_CHECKPOINT_MAGIC).ok_or_else(|| {
            error("invalid analog disk checkpoint header, expected ZAMSCKP (regenerate with Zams)")
        })
    }

    fn read_image(mut input: impl Read, limit: usize, hint: usize) -> Result<Vec<u8>> {
        let read_error = |e| error(format!("reading analog checkpoint: {e}"));
        let mut magic = [0; Self::ANALOG_CHECKPOINT_MAGIC.len()];
        input.read_exact(&mut magic).map_err(|e| match e.kind() {
            ErrorKind::UnexpectedEof => invalid(),
            _ => read_error(e),
        })?;
        Self::disk_payload(&magic)?;
        check_image_size(magic.len(), limit)?;
        // Grow from trusted simulator dimensions, never a length on disk.
        // Bound each reservation, including the one-byte probe past the limit.
        let ceiling = limit.saturating_add(1);
        let mut target = hint.max(4096).min(ceiling);
        let mut bytes = Vec::new();
        bytes.try_reserve_exact(target).map_err(|_| invalid())?;
        bytes.extend_from_slice(&magic);
        loop {
            let extra = target - bytes.len();
            let read = input
                .by_ref()
                .take(extra as u64)
                .read_to_end(&mut bytes)
                .map_err(read_error)?;
            check_image_size(bytes.len(), limit)?;
            if read < extra {
                return Ok(bytes);
            }
            target = target.saturating_mul(2).min(ceiling);
            bytes
                .try_reserve_exact(target - bytes.len())
                .map_err(|_| invalid())?;
        }
    }

    fn read_analog(
        &mut self,
        input: impl Read,
        restore: Restore,
        keep_context: bool,
    ) -> Result<Vec<u8>> {
        let (cp, _) = self.disk_template()?;
        let bytes = Self::read_image(input, self.disk_image_limit(&cp), cp.size_bytes())?;
        self.restore_analog(&bytes, restore, cp, keep_context)
    }

    fn restore_analog(
        &mut self,
        bytes: &[u8],
        restore: Restore,
        cp: PortableCheckpoint,
        keep_context: bool,
    ) -> Result<Vec<u8>> {
        let events = !self.circuit.event_bindings.is_empty();
        self.read_disk(bytes, restore, cp, |cp, context| {
            let mut reader = Decoder(context);
            if events {
                cp.decode_boundary(reader.blob()?, &[], &mut Decoder(&[]))?;
            }
            let mut result = Vec::new();
            if keep_context {
                result
                    .try_reserve_exact(reader.0.len())
                    .map_err(|_| invalid())?;
                result.extend_from_slice(reader.0);
            }
            Ok(result)
        })
    }

    pub(crate) fn restart_verified_prefix(&mut self, bytes: &[u8]) -> Result<()> {
        let (cp, _) = self.disk_template()?;
        self.restore_analog(bytes, Restore::VerifiedPrefix, cp, false)
            .map(drop)
    }

    pub(crate) fn restore_bridge_group(&mut self, bytes: &[u8], ramps: &mut Decoder) -> Result<()> {
        let (cp, _) = self.capture_checkpoint(&[])?;
        let circuit = self.circuit.clone();
        self.read_disk(bytes, Restore::Prepared, cp, |cp, context| {
            cp.decode_boundary(context, circuit.norton_ports(), ramps)
        })
    }

    fn read_disk<T>(
        &mut self,
        bytes: &[u8],
        restore: Restore,
        mut cp: PortableCheckpoint,
        context: impl FnOnce(&mut PortableCheckpoint, &[u8]) -> Result<T>,
    ) -> Result<T> {
        check_image_size(bytes.len(), self.disk_image_limit(&cp))?;
        let (body, tail) = bytes.split_last_chunk::<8>().ok_or_else(invalid)?;
        let payload = Self::disk_payload(body)?;
        if *tail != image_hash(FNV_OFFSET, body).to_le_bytes() {
            return Err(invalid());
        }
        let mut r = Decoder(payload);
        let layout = r.word()?;
        let params = r.word()?;
        // A fresh worker reconstructs its own partition and numeric plans.
        // Rebinding workers after installation would discard the saved LU.
        // Existing workers and verified prefixes still bind the exact budget.
        let saved_workers = r.size()?;
        let prepared = !matches!(restore, Restore::Fresh);
        if layout != cp.layout_hash
            || (saved_workers != self.config.osdi_workers
                && (prepared || !(1..=256).contains(&saved_workers)))
        {
            return Err(error("analog checkpoint circuit or configuration mismatch"));
        }
        let (mut circuit, launch_events) = if matches!(restore, Restore::VerifiedPrefix)
            || (params == cp.static_params_hash && (prepared || self.circuit.channels.is_empty()))
        {
            (self.circuit.clone(), true)
        } else {
            self.historical_disk_circuit((layout, params), prepared)?
        };
        cp.trajectory_hash = r.word()?;
        // Validate the clock before using it to bound any delay history.
        cp.time = r.nonnegative()?;
        cp.initial_dc = r.flag()?;
        // A circuit with no active device or line limit writes +infinity.
        cp.bound_step = r.positive_or_inf()?;
        let n = self.x.len();
        let storage = self.circuit.truncation_size();
        // State, charge, rates and device-local LTE samples are signed and finite.
        cp.x = r.finite_floats(n)?;
        cp.q = r.finite_floats(n)?;
        cp.qdot = r.finite_floats(n)?;
        cp.truncation = r.flag()?.then(|| r.finite_floats(storage)).transpose()?;
        circuit.channels = cp.decode_channels(&circuit, &self.config, &mut r, launch_events)?;
        let tral = r
            .flag()?
            .then(|| self.circuit.decode_tral(&mut r))
            .transpose()?;
        let mut tral_stats = crate::TralStats {
            total_device_evals: r.word()?,
            active_evals: r.word()?,
            latent_hits: r.word()?,
            wake_events: r.word()?,
            ..Default::default()
        };
        if circuit.tral.is_some_and(|t| t.certify) {
            tral_stats.certify_evals = r.word()?;
            tral_stats.defect_wakes = r.word()?;
        }
        let c = &mut cp.controller;
        c.noise_cell = None;
        c.freeze_next_cell = false;
        if let Some(fmax) = self.config.noise_fmax {
            self.config.check_noise_horizon(cp.time)?;
            let present = r.flag()?;
            let tagged = if present || self.config.noise_fmin.is_some() {
                r.word()?
            } else {
                0
            };
            let low = (tagged & HAS_FMIN != 0).then(|| r.positive()).transpose()?;
            if low != self.config.noise_fmin || (!present && tagged & !HAS_FMIN != 0) {
                return Err(invalid());
            }
            if present {
                let index = tagged & !(HAS_BANKS | HAS_PARENT_DRAW | HAS_FITTED | HAS_FMIN);
                let seed = self.config.noise_seed().ok_or_else(invalid)?;
                let draw_seed = if tagged & HAS_PARENT_DRAW != 0 {
                    r.word()?
                } else {
                    seed
                };
                let width = 0.5 / fmax;
                let active = NoiseCell::index_at(cp.time, width);
                // The saved index distinguishes outgoing and already-settled
                // cells at the same mesh time without changing the disk format.
                c.freeze_next_cell = index.checked_add(1) == Some(active)
                    && NoiseCell::edge_index(cp.time, width) == Some(active);
                if index != active && !c.freeze_next_cell {
                    return Err(invalid());
                }
                // Reject unknown index bits before reading any variable-length cell data.
                let max_c2 = r.fraction()?;
                let current = r.finite_floats(n)?;
                let band = low.map(|hz| Arc::new(crate::noise::FlickerBand::new(hz, fmax)));
                c.noise_cell = Some(NoiseCell {
                    index,
                    seed,
                    draw_seed,
                    banks: if tagged & HAS_BANKS != 0 {
                        crate::noise::Bank::decode(&mut r, fmax, band.as_deref())?
                    } else {
                        Arc::default()
                    },
                    fmax,
                    fitted: if tagged & HAS_FITTED != 0 {
                        crate::noise::Bank::decode(&mut r, fmax, band.as_deref())?
                    } else {
                        Arc::default()
                    },
                    band,
                    scale: self.config.noise_scale,
                    current,
                    max_c2,
                });
            }
        }
        // The PI controller starts at 1 and floors accepted errors above zero.
        c.next_h = r.positive()?;
        c.previous_error = r.positive()?;
        if self.config.sqrt2_ladder() {
            c.ladder_dwell = match r.word()? {
                n @ 0..=2 => n as u8,
                _ => return Err(invalid()),
            };
        }
        c.delta = r.finite_floats(n)?;
        c.alternating = r
            .words(n)?
            .iter()
            .map(|&word| usize::try_from(u64::from_le_bytes(word)).unwrap_or(usize::MAX))
            .collect();
        c.damp = r.size()?;
        if c.governor().0 > DefectGovernor::MAX_STATE {
            return Err(invalid());
        }
        c.previous = r.flag()?.then(|| r.sample(n, n, cp.time)).transpose()?;
        let history = r.size()?;
        if history > 2 {
            return Err(invalid());
        }
        c.charge_history.clear();
        for _ in 0..history {
            let sample = r.sample(n, storage, cp.time)?;
            if c.charge_history
                .last()
                .is_some_and(|s| s.time >= sample.time)
            {
                return Err(invalid());
            }
            c.charge_history.push(sample);
        }
        for s in Arc::make_mut(&mut cp.switches) {
            s.on = r.flag()?;
        }
        let count = r.count(40)?;
        // Nine stats words and the context length must follow the probes.
        // count() already bounded count * 40 by the remaining span.
        if r.0.len() - count * 40 < 10 * 8 {
            return Err(invalid());
        }
        let mut probes = Vec::new();
        probes.try_reserve_exact(count).map_err(|_| invalid())?;
        for _ in 0..count {
            let p = Node(r.size()?);
            let n_node = Node(r.size()?);
            if [p, n_node]
                .iter()
                .any(|&node| node != crate::GROUND && node.0 >= n)
            {
                return Err(invalid());
            }
            let conductance = r.finite()?;
            let charge = r.finite()?;
            // Probes can be added mid-run. Until first observed, a probe has
            // zero charge and +infinity as its minimum node voltage.
            let min_n = if charge == 0. {
                r.finite_or_pos_inf()?
            } else {
                r.finite()?
            };
            probes.push(CurrentProbe {
                p,
                n: n_node,
                conductance,
                charge,
                min_n,
            });
        }
        cp.probes = probes.into();
        cp.stats = Stats {
            accepted: r.word()?,
            rejected: r.word()?,
            lte_rejected: r.word()?,
            damping_steps: r.word()?,
            min_accepted: r.finite_or_pos_inf()?,
            max_c_igid_squared: r.fraction()?,
            ..Default::default()
        };
        // Resetting Stats to its default leaves a zero minimum even after stepping.
        if cp.stats.min_accepted < 0.
            || (cp.stats.accepted != 0 && cp.stats.min_accepted == f64::INFINITY)
        {
            return Err(invalid());
        }
        let counts = &mut cp.stats.rejection_reasons;
        counts.lte = cp.stats.lte_rejected;
        counts.newton = r.word()?;
        counts.bound_step = r.word()?;
        counts.ringing = r.word()?;
        counts.other = [counts.lte, counts.newton, counts.bound_step, counts.ringing]
            .into_iter()
            .try_fold(cp.stats.rejected, u64::checked_sub)
            .ok_or_else(invalid)?;
        let has_charge = r.0.starts_with(SOURCE_CHARGE);
        if has_charge {
            r.0 = &r.0[SOURCE_CHARGE.len()..];
            cp.source_charge.decode(&mut r)?;
        }
        if !circuit.line_history.is_empty() {
            if r.word()? != LINE_HISTORY {
                return Err(invalid());
            }
            let mut section = Decoder(r.blob()?);
            circuit.decode_line_history(&mut section, cp.time)?;
            if !section.0.is_empty() {
                return Err(invalid());
            }
        }
        if let Some(states) = &mut cp.limiter_states {
            if r.word()? != LIMITER_STATES {
                return Err(invalid());
            }
            *states = r.finite_floats(states.len())?;
        }
        let section = if let Some(rest) = r.0.strip_prefix(ADAPTER_BYPASS) {
            r.0 = rest;
            let section = r.blob()?;
            let prefix = &body[..body.len() - r.0.len()];
            if cp.limiter_states.is_none() || r.word()? != image_hash(FNV_OFFSET, prefix) {
                return Err(invalid());
            }
            Some(section)
        } else {
            None
        };
        let mut adapter = circuit.decode_adapter_bypass(section)?;
        let biases = if circuit.affine_probe_limits(self.config.condense).is_some() {
            if r.word()? != PROBE_BIASES {
                return Err(invalid());
            }
            circuit.decode_probe_biases(&mut r)?
        } else {
            Default::default()
        };
        // Untagged images start with the context length, even when the
        // destination has already promoted one of its Newton patterns.
        cp.dense_promoted = if let Some(rest) = r.0.strip_prefix(DENSE_PROMOTION) {
            r.0 = rest;
            [r.flag()?, r.flag()?]
        } else {
            [false; 2]
        };
        // Images without a fallback streak keep the original encoding.
        cp.reduced_fallbacks.failures = if let Some(rest) = r.0.strip_prefix(REDUCED_FALLBACKS) {
            r.0 = rest;
            u8::try_from(r.word()?)
                .ok()
                .filter(|n| (1..=crate::circuit::REDUCED_FAILURE_LIMIT).contains(n))
                .ok_or_else(invalid)?
        } else {
            0
        };
        // An older image must rearm projection even on a latched destination.
        cp.reduced_fallbacks.mx_lanczos_disabled =
            if let Some(rest) = r.0.strip_prefix(MX_LANCZOS_DISABLED) {
                if !matches!(
                    circuit.reduced_preset,
                    Some(crate::ReducedPreset::Mx { .. })
                ) {
                    return Err(invalid());
                }
                r.0 = rest;
                true
            } else {
                false
            };
        cp.newton = if self.config.chord_depth > 1 || self.config.reduced_newton {
            r.0 = r.0.strip_prefix(NEWTON_HISTORY).ok_or_else(invalid)?;
            let bytes = r.blob()?;
            (!bytes.is_empty()).then(|| Arc::from(bytes))
        } else {
            None
        };
        // A manual Newton override can have the same solver settings as
        // ax but use different LTE cutbacks. Keep legacy images untagged.
        let reduced = r.0.strip_prefix(REDUCED_STEPS);
        if reduced.is_some() != self.reduced_step_control() {
            return Err(error("analog checkpoint step configuration mismatch"));
        }
        if let Some(rest) = reduced {
            r.0 = rest;
        }
        // Legacy images leave the defaults installed by charge_history.clear().
        if let Some(rest) = r.0.strip_prefix(MX_CONTROL) {
            r.0 = rest;
            let Some(crate::ReducedPreset::Mx { reference_max_step }) = circuit.reduced_preset
            else {
                return Err(invalid());
            };
            if reduced.is_none() || r.word()? != reference_max_step.to_bits() {
                return Err(error("analog checkpoint MX configuration mismatch"));
            }
            r.0 = r.0.strip_prefix(MX_RESERVED).ok_or_else(invalid)?;
        }
        // Legacy images omit the marker. Never inherit a later recovery
        // from the destination used as the decoding template.
        cp.floating_jump = if let Some(rest) = r.0.strip_prefix(FLOATING_JUMP) {
            r.0 = rest;
            let time = r.nonnegative()?;
            if time > cp.time {
                return Err(invalid());
            }
            Some(time)
        } else {
            None
        };
        let saved_policy = r
            .blob()
            .map_err(|_| error("expected SOLVPOL2 checkpoint"))?;
        if saved_policy != circuit.policy_record(&self.config, &circuit.solver_policy()?)? {
            return Err(error("analog checkpoint SOLVPOL2 policy mismatch"));
        }
        // v0.15.2 stored UIC only in the CLI startup identity. For untagged
        // images use the caller's mode, which the CLI checks against that identity.
        cp.uic_start = cp.time == 0. && self.config.uic;
        if let Some(rest) = r.0.strip_prefix(UIC_START) {
            r.0 = rest;
            if cp.time != 0. || r.flag()? != self.config.uic {
                return Err(error("analog checkpoint startup mismatch (UIC)"));
            }
        }
        cp.terminal_history = if let Some(rest) = r.0.strip_prefix(PROBE_QDT) {
            r.0 = rest;
            Some(Arc::new(TerminalHistory::decode(
                &circuit,
                cp.time,
                Decoder(r.blob()?),
            )?))
        } else {
            None
        };
        // A cached waveform already contains rows for the requested pins.
        // Reject a mismatched image before installing any of its state.
        if matches!(restore, Restore::VerifiedPrefix) {
            match (&circuit.terminal_history, &cp.terminal_history) {
                (None, None) => {}
                (Some(requested), Some(saved)) if requested.same_pins(saved) => {}
                _ => return Err(error("prefix checkpoint terminal current pins mismatch")),
            }
        }
        let context_len = r.size()?;
        if r.0.len() != context_len {
            return Err(invalid());
        }
        let result = context(&mut cp, r.0)?;
        let state = cp.checked_state(&circuit, &self.guards, tral)?;
        // checked_state consumes valid modal padding markers. A live Trap
        // counter can only be 0 or 1 and must be safe to increment.
        if state.controller.alternating.iter().any(|&turns| turns > 1) {
            return Err(invalid());
        }
        let newton = cp.prepare_newton(&circuit, &self.config, &state)?;
        let replay = circuit.replay_probe_biases(cp.time, self.config.condense, &biases)?;
        let native = cp
            .limiter_states
            .as_ref()
            .map(|states| {
                circuit.replay_limiters(
                    cp.time,
                    &cp.x,
                    state.tral.as_ref(),
                    states.iter().copied(),
                    adapter.as_mut().map(|state| &mut state.bank),
                )
            })
            .transpose()?;
        self.install_checkpoint(&cp, circuit, state, newton);
        // Only the restored layout knows which Q slots are modal. Legacy
        // bytes prove neither the launch charge nor the quadrature history.
        if has_charge {
            self.source_charge.stored_charge = self.circuit.net_electrical_charge(&cp.q);
        } else {
            self.source_charge = SourceChargeLedger::new(&self.circuit, &cp.q);
        }
        self.circuit
            .install_probe_replay(self.config.condense, replay);
        // Restoring the TRAL counters clears endpoint residency. Publish
        // the restored bank only after all other cache resets.
        self.circuit.restore_tral_stats(tral_stats);
        if let Some(mut state) = adapter {
            if state.endpoint {
                state.bank.endpoint = native.clone();
            }
            self.circuit.restore_bypass(Some(&state.bank));
        }
        self.accepted.native = native;
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gear() -> Result<Simulator> {
        let circuit = crate::parse_netlist("R1 x 0 1\nC1 x 0 1\n.ic V(x)=-1")?;
        let x = circuit.node("x").unwrap();
        let config = Config {
            method: Method::Gear2,
            initial_step: 1e-6,
            max_step: 1e-6,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit, config, vec![], false)?;
        sim.current_probes
            .push(CurrentProbe::new(crate::GROUND, x, 1.));
        Ok(sim)
    }

    fn save(sim: &Simulator) -> Result<Vec<u8>> {
        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        Ok(bytes)
    }

    #[test]
    fn missing_newton_history_rejects_stale_checkpoint_before_install() -> Result<()> {
        for reduced_newton in [false, true] {
            let mut sim = gear()?;
            sim.config.reduced_newton = reduced_newton;
            sim.config.chord_depth = if reduced_newton { 1 } else { 3 };
            let mut old = save(&sim)?;
            // Remove even the empty section at t=0 and repair the checksum.
            let offset = old.windows(8).position(|w| w == NEWTON_HISTORY).unwrap();
            old.drain(offset..offset + 16);
            let end = old.len() - 8;
            let hash = image_hash(FNV_OFFSET, &old[..end]);
            old[end..].copy_from_slice(&hash.to_le_bytes());
            sim.step(1e-5)?;
            let before = save(&sim)?;
            assert!(sim.restart_analog(&old[..]).is_err());
            assert_eq!(save(&sim)?, before);
        }
        Ok(())
    }

    #[test]
    fn noise_fmin_checkpoint_continues_every_step_across_workers() -> Result<()> {
        let build = |workers, low| {
            let circuit = crate::parse_netlist(
                "* flicker\nI1 0 out 10u\nR1 out 0 1meg\nD1 out 0 dm\n.model dm d(is=1e-14 kf=1e-12 af=1 cjo=10p)",
            )?;
            let config = Config {
                white_noise_seed: Some(123),
                noise_fmax: Some(1e6),
                noise_fmin: low,
                noise_flicker: true,
                osdi_workers: workers,
                initial_step: 2e-8,
                max_step: 1e-7,
                ..Default::default()
            };
            Simulator::new(circuit, config, vec![], true)
        };
        let low = 1e3_f64;
        for value in [0., -1., f64::NAN, f64::INFINITY, 1e-13, 1e6, 2e6] {
            assert!(build(1, Some(value)).is_err());
        }
        let mut expected = None;
        for workers in [1, 4, 8] {
            let mut live = build(workers, Some(low))?;
            let mut restored = build(workers, Some(low))?;
            let initial = save(&live)?;
            restored.restart_analog(&initial[..])?;
            let stop = 5e-6;
            while live.time < 1.2e-6 {
                live.step(stop)?;
            }
            let image = save(&live)?;
            let index = live.controller.noise_cell.as_ref().unwrap().index;
            let tag = HAS_BANKS | (1u64 << 60) | index;
            let offset = image
                .windows(8)
                .position(|w| w == tag.to_le_bytes())
                .unwrap();
            assert_eq!(&image[offset + 8..offset + 16], &low.to_le_bytes());
            for wrong in [None, Some(1e4)] {
                assert!(build(workers, wrong)?.restart_analog(&image[..]).is_err());
            }
            // Recompute the checksum so malformed payloads reach the tag and
            // frequency checks, including the reserved high index bits.
            for (at, word) in [
                (offset, tag | (1 << 59)),
                (offset, tag ^ HAS_FMIN),
                (offset + 8, f64::NAN.to_bits()),
                (offset + 8, 1e4_f64.to_bits()),
            ] {
                let mut bad = image.clone();
                bad[at..at + 8].copy_from_slice(&word.to_le_bytes());
                let end = bad.len() - 8;
                let hash = image_hash(FNV_OFFSET, &bad[..end]);
                bad[end..].copy_from_slice(&hash.to_le_bytes());
                assert!(restored.restart_analog(&bad[..]).is_err());
            }
            restored.restart_analog(&image[..])?;
            assert_eq!(save(&restored)?, image);
            let mut trajectory = Vec::new();
            while live.time < stop {
                let (a, _) = live.step(stop)?;
                let (b, _) = restored.step(stop)?;
                let bits = |s: &DenseStep| {
                    [s.start, s.middle, s.end]
                        .into_iter()
                        .chain(s.first.iter().chain(&s.stage).chain(s.last.iter()).copied())
                        .map(f64::to_bits)
                        .collect::<Vec<_>>()
                };
                let point = bits(&a);
                assert_eq!(point, bits(&b));
                assert_eq!(live.trajectory_hash, restored.trajectory_hash);
                trajectory.push((point, live.trajectory_hash));
            }
            assert_eq!(save(&restored)?, save(&live)?);
            assert_eq!(
                expected.get_or_insert_with(|| trajectory.clone()),
                &trajectory
            );
        }
        Ok(())
    }

    struct StaticR([Node; 2]);

    impl crate::DeviceEval for StaticR {
        fn ax_static_qr_eligible(&self) -> bool {
            true
        }
        fn checkpoint_fingerprint(&self) -> Option<u64> {
            Some(1)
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
        fn evaluate(
            &self,
            p: &crate::EvalPoint<'_>,
            s: &mut crate::LocalStamp,
        ) -> crate::EvalFlags {
            let v = p.x[0] - p.x[1];
            let r = 1. + v * v;
            let g = (1. - v * v) / (r * r);
            s.f.copy_from_slice(&[v / r, -v / r]);
            s.jf.copy_from_slice(&[g, -g, -g, g]);
            crate::EvalFlags::default()
        }
    }

    #[test]
    fn ax_static_qr_requires_voltage_rows_and_supported_devices() -> Result<()> {
        use crate::{
            CircuitBuilder, DiodeCapacitance, Mos1, MosType, NonlinearCapacitor, Source, GROUND,
        };
        for (current, storage) in [(true, false), (false, true), (false, false)] {
            let mut b = CircuitBuilder::new();
            let v = b.node("v");
            let i = b.voltage(v, GROUND, Source::Dc(0.));
            // Interleave a known charge, an opt-in callback and a MOS channel.
            let cap = DiodeCapacitance::new(1e-12, 1., 0.5, 0.5, 0.)?;
            b.diode_with_capacitance(v, GROUND, 1e-14, 0.02585, cap);
            b.device(Box::new(StaticR([if current { i } else { v }, GROUND])));
            b.mos1(Mos1::new(MosType::Nmos, v, v, GROUND, GROUND));
            if storage {
                b.nonlinear_capacitor(NonlinearCapacitor::new(v, GROUND, 1e-12, 1e-12));
            }
            assert_eq!(b.build()?.has_admissible_static_qr(), !current && !storage);
        }
        Ok(())
    }

    #[test]
    fn ax_static_qr_checkpoint_and_incremental_cache_isolation() -> Result<()> {
        use crate::incremental_cache::{PrefixCacheKey, PrefixInputs};
        use crate::{CircuitBuilder, ReducedPreset, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let [v, x] = ["v", "x"].map(|name| b.node(name));
        b.current(GROUND, v, Source::Pwl(vec![(0., 0.), (1., 0.1)]));
        b.resistor(v, x, 1.);
        b.capacitor(x, GROUND, 1.);
        b.device(Box::new(StaticR([v, GROUND])));
        let mut c = b.build()?;
        assert!(c.has_admissible_static_qr());
        assert!(!c.favors_reduced_newton());
        c.set_reduced_preset(Some(ReducedPreset::Ax));
        // Sensitivity selects the AX step policy without the transient opt-in.
        assert!(!c.ax_static_qr_active_with(true));
        let config = Config {
            reduced_newton: true,
            adaptive: false,
            initial_step: 0.125,
            max_step: 0.125,
            chord_depth: 3,
            ..Default::default()
        };
        let make = |tag| {
            let mut worker = c.worker_clone()?;
            worker.set_explicit_ax_static_qr(tag);
            Simulator::new(worker, config.clone(), vec![], true)
        };
        let keys = |s: &Simulator| -> Result<_> {
            let cp = s.checkpoint(&[])?;
            let prefix = PrefixCacheKey::compute(s, 0., &PrefixInputs::default())?;
            Ok((cp.layout_hash(), cp.static_params_hash(), prefix))
        };
        let plain = keys(&make(false)?)?;
        let tagged = keys(&make(true)?)?;
        assert_ne!(plain.0, tagged.0);
        assert_eq!(plain.1, tagged.1);
        assert_ne!(plain.2, tagged.2);
        for tag in [false, true] {
            let mut live = make(tag)?;
            let before = keys(&live)?;
            live.step(1.)?;
            assert_eq!(keys(&live)?, before);
            assert_eq!(
                live.circuit.newton_timing().condensed_rows,
                usize::from(tag)
            );
            let image = save(&live)?;
            let checkpoint = live.checkpoint(&[])?;
            assert!(make(!tag)?.resume(&checkpoint).is_err());
            live.step(1.)?;
            for mode in [Restore::Fresh, Restore::Prepared, Restore::VerifiedPrefix] {
                let mut other = make(!tag)?;
                let err = other.read_analog(&image[..], mode, false).unwrap_err();
                assert!(err.to_string().contains("configuration mismatch"), "{err}");
            }
            for mode in [Restore::Fresh, Restore::Prepared, Restore::VerifiedPrefix] {
                let mut resumed = make(tag)?;
                resumed.read_analog(&image[..], mode, false)?;
                resumed.step(1.)?;
                assert_eq!(save(&resumed)?, save(&live)?);
            }
        }

        let mut opted = c.worker_clone()?;
        opted.set_explicit_ax_static_qr(true);
        assert!(!opted.ax_static_qr_active_with(false));
        assert!(!opted
            .clone()
            .with_modal_rc(1., 2., 1, 1e-6)
            .ax_static_qr_active_with(true));
        let ax = Some(ReducedPreset::Ax);
        let mx = Some(ReducedPreset::Mx {
            reference_max_step: 0.125,
        });
        let rc = crate::parse_netlist("I1 0 v 1\nR1 v x 1\nR2 x 0 1\nC1 x 0 1")?;
        for (base, preset, reduced_newton) in [
            (&c, None, true),
            (&c, mx, true),
            (&c, ax, false),
            (&rc, ax, true),
        ] {
            let run = |tag| -> Result<_> {
                let mut worker = base.worker_clone()?;
                worker.set_reduced_preset(preset);
                worker.set_explicit_ax_static_qr(tag);
                assert!(!worker.ax_static_qr_active_with(reduced_newton));
                let cfg = Config {
                    reduced_newton,
                    ..config.clone()
                };
                let mut s = Simulator::new(worker, cfg, vec![], true)?;
                let key = keys(&s)?;
                s.step(1.)?;
                Ok((key, save(&s)?))
            };
            assert_eq!(run(false)?, run(true)?);
        }
        Ok(())
    }

    #[test]
    fn image_hash_matches_scalar_fnv_across_zero_blocks_and_splits() {
        let mut bytes = [0; 193];
        for (i, b) in bytes.iter_mut().enumerate() {
            if !(23..133).contains(&i) {
                *b = (i * 197) as u8;
            }
        }
        let expected = fnv1a(FNV_OFFSET, &bytes);
        for split in 0..=bytes.len() {
            let prefix = image_hash(FNV_OFFSET, &bytes[..split]);
            assert_eq!(prefix, fnv1a(FNV_OFFSET, &bytes[..split]));
            assert_eq!(image_hash(prefix, &bytes[split..]), expected);
        }
    }

    #[test]
    fn startup_and_populated_stencils_round_trip_every_bit() -> Result<()> {
        let mut live = gear()?;
        let mut dest = gear()?;
        let limit = dest.disk_image_limit(&dest.disk_template()?.0);
        assert!(((256 << 20)..(257 << 20)).contains(&limit));
        assert_eq!(live.stats.min_accepted, f64::INFINITY);
        assert_eq!(live.current_probes[0].min_n, f64::INFINITY);
        for step in 0..=3 {
            if step == 2 {
                let x = live.circuit.node("x").unwrap();
                live.current_probes
                    .push(CurrentProbe::new(x, crate::GROUND, 1.));
            }
            assert_eq!(live.accepted.bound_step, f64::INFINITY);
            assert_eq!(live.disk_image_limit(&live.disk_template()?.0), limit);
            let image = save(&live)?;
            dest.restart_analog(&image[..])?;
            assert_eq!(save(&dest)?, image);
            live.step(1.)?;
            dest.step(1.)?;
            assert_eq!(save(&dest)?, save(&live)?);
        }
        Ok(())
    }

    #[test]
    fn reset_stats_round_trip_before_and_after_the_next_step() -> Result<()> {
        let mut live = gear()?;
        let mut dest = gear()?;
        live.step(1.)?;
        live.stats = Stats::default();
        for accepted in 0..=1 {
            let image = save(&live)?;
            dest.restart_analog(&image[..])?;
            assert_eq!(dest.stats.accepted, accepted);
            assert_eq!(dest.stats.min_accepted.to_bits(), 0.0_f64.to_bits());
            assert_eq!(save(&dest)?, image);
            live.step(1.)?;
        }
        Ok(())
    }

    #[test]
    fn corrupt_numerical_state_is_rejected_before_install() -> Result<()> {
        let mut sim = gear()?;
        for _ in 0..3 {
            sim.step(1.)?;
        }
        let (mut cp, tral) = sim.disk_template()?;
        assert_eq!(cp.controller.charge_history.len(), 2);
        assert_ne!(cp.probes[0].charge, 0.);
        sim.step(1.)?;
        let live = save(&sim)?;

        // Change just one field and use the writer to recompute the checksum.
        macro_rules! reject {
            ($field:expr, $values:expr) => {{
                let original = $field;
                for bad in $values {
                    $field = bad;
                    let mut image = Vec::new();
                    sim.write_disk(&mut image, &[], &cp, tral.as_ref(), false)?;
                    assert!(
                        sim.restart_analog(&image[..]).is_err(),
                        "{} = {bad}",
                        stringify!($field)
                    );
                    assert_eq!(save(&sim)?, live);
                }
                $field = original;
            }};
        }
        let nonfinite = [f64::NAN, f64::NEG_INFINITY, f64::INFINITY];
        reject!(cp.time, nonfinite);
        reject!(cp.time, [-1.]);
        reject!(cp.bound_step, [f64::NAN, f64::NEG_INFINITY, -1., 0.]);
        reject!(Arc::make_mut(&mut cp.x)[0], nonfinite);
        reject!(Arc::make_mut(&mut cp.q)[0], nonfinite);
        reject!(Arc::make_mut(&mut cp.qdot)[0], nonfinite);
        reject!(Arc::make_mut(cp.truncation.as_mut().unwrap())[0], nonfinite);
        reject!(cp.controller.previous_error, nonfinite);
        reject!(cp.controller.previous_error, [-1., 0.]);
        reject!(Arc::make_mut(&mut cp.controller.delta)[0], nonfinite);
        reject!(cp.controller.previous.as_mut().unwrap().time, nonfinite);
        reject!(
            Arc::make_mut(&mut cp.controller.previous.as_mut().unwrap().x)[0],
            nonfinite
        );
        reject!(
            Arc::make_mut(&mut cp.controller.previous.as_mut().unwrap().q)[0],
            nonfinite
        );
        reject!(cp.controller.charge_history[0].time, nonfinite);
        reject!(
            cp.controller.charge_history[1].time,
            [cp.time, cp.controller.charge_history[0].time]
        );
        reject!(
            Arc::make_mut(&mut cp.controller.charge_history[1].x)[0],
            nonfinite
        );
        reject!(
            Arc::make_mut(&mut cp.controller.charge_history[0].q)[0],
            nonfinite
        );
        reject!(Arc::make_mut(&mut cp.probes)[0].conductance, nonfinite);
        reject!(Arc::make_mut(&mut cp.probes)[0].charge, nonfinite);
        reject!(Arc::make_mut(&mut cp.probes)[0].min_n, nonfinite);
        reject!(cp.stats.min_accepted, nonfinite);
        reject!(cp.stats.min_accepted, [-1.]);
        reject!(cp.stats.max_c_igid_squared, nonfinite);
        reject!(cp.stats.max_c_igid_squared, [-1., 1_f64.next_up()]);
        Ok(())
    }

    #[test]
    fn truncated_magic_is_an_invalid_checkpoint() -> Result<()> {
        let mut sim = gear()?;
        for len in 0..Simulator::ANALOG_CHECKPOINT_MAGIC.len() {
            let prefix = &Simulator::ANALOG_CHECKPOINT_MAGIC[..len];
            assert_eq!(sim.restart_analog(prefix), Err(invalid()), "{len} bytes");
        }
        Ok(())
    }

    #[test]
    fn delay_history_budget_matches_a_fresh_restart() -> Result<()> {
        let mut deck = String::from("V1 src 0 1\n");
        for i in 0..64 {
            deck.push_str(&format!("T{i} src 0 far{i} 0 Z0=64 TD=1\n"));
        }
        let build = || {
            let config = Config {
                initial_step: 0.125,
                max_step: 0.125,
                adaptive: false,
                ..Default::default()
            };
            Simulator::new(crate::parse_netlist(&deck)?, config, vec![], false)
        };
        let mut live = build()?;
        let mut dest = build()?;
        live.advance(0.75)?;
        let limit = dest.disk_image_limit(&dest.disk_template()?.0);
        // Budget a full TD of 112k steps per line without allocating the 287 MB image.
        assert!(limit >= 64 * 112_001 * 40);
        assert_eq!(live.disk_image_limit(&live.disk_template()?.0), limit);
        let image = save(&live)?;
        dest.restart_analog(&image[..])?;
        assert_eq!(save(&dest)?, image);
        live.advance(1.25)?;
        dest.advance(1.25)?;
        assert_eq!(save(&dest)?, save(&live)?);
        Ok(())
    }

    #[test]
    fn image_limit_includes_context_and_checksum_on_both_paths() -> Result<()> {
        let mut image = save(&gear()?)?;
        let limit = image.len();
        // Strip the empty context length and checksum to test the writer at a small limit.
        let prefix = || Encoder(image[..limit - 16].to_vec());
        let out = prefix().finish_image(None, &[], limit, (0, FNV_OFFSET))?;
        assert_eq!(out, image);

        let err = prefix()
            .finish_image(None, &[1], limit, (0, FNV_OFFSET))
            .unwrap_err();
        assert!(err.to_string().contains(&format!("{} bytes", limit + 1)));
        assert!(err.to_string().contains(&format!("{limit} bytes")));
        image.push(1);
        assert_eq!(Simulator::read_image(&image[..], limit, 0), Err(err));
        Ok(())
    }

    #[test]
    fn bounded_image_reader_checks_header_and_consumes_only_one_excess_byte() -> Result<()> {
        let sim = gear()?;
        let image = save(&sim)?;
        assert_eq!(Simulator::read_image(&image[..], image.len(), 0)?, image);
        let mut long = std::io::Cursor::new(&image);
        let err = Simulator::read_image(&mut long, 64, 0).unwrap_err();
        assert!(err.to_string().contains("image-size limit"), "{err}");
        assert_eq!(long.position(), 65);
        let mut wrong = std::io::Cursor::new([0; 128]);
        assert!(Simulator::read_image(&mut wrong, 64, 0).is_err());
        assert_eq!(
            wrong.position(),
            Simulator::ANALOG_CHECKPOINT_MAGIC.len() as u64
        );
        // Grow past several reservations and stop exactly at the budget.
        let mut large = image;
        large.resize(17_000, 0);
        assert_eq!(Simulator::read_image(&large[..], large.len(), 0)?, large);
        let mut stream = &large[..];
        assert!(Simulator::read_image(&mut stream, 16_384, 0).is_err());
        assert_eq!(stream.len(), large.len() - 16_385);
        Ok(())
    }
}

#[test]
fn disk_checkpoint_binds_mx_gear_policy() -> Result<()> {
    let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
    c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
        reference_max_step: 0.25,
    }));
    let cfg = Config {
        method: Method::Gear2,
        reduced_newton: true,
        reduced_step_control: true,
        errpreset: ErrPreset::Liberal,
        rtol: 2.5e-4,
        initial_step: 0.001,
        max_step: 0.25,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![], false)?;
    let save = |sim: &Simulator| -> Result<_> {
        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        Ok(bytes)
    };
    sim.advance(0.125)?;
    let image = save(&sim)?;
    // A changed effective gear order or charge floor must reject the image
    // transactionally, even when the circuit and current state match.
    let config = sim.config.clone();
    for change in [0, 1] {
        if change == 0 {
            sim.config.method = Method::SpiceTrap;
        } else {
            sim.config.chgtol = Some(5e-17);
        }
        let before = save(&sim)?;
        let err = sim.restart_analog(&image[..]).unwrap_err();
        assert!(err.to_string().contains("configuration mismatch"), "{err}");
        assert_eq!(save(&sim)?, before);
        sim.config = config.clone();
    }
    sim.advance(0.5)?;
    let continued = save(&sim)?;
    sim.restart_analog(&image[..])?;
    sim.advance(0.5)?;
    assert_eq!(save(&sim)?, continued);
    Ok(())
}

#[test]
fn disk_restart_binds_affine_probe_limits_before_the_first_stamp() -> Result<()> {
    let start = |limits| {
        let bank = Circuit::test_probe_bank(limits)?;
        Simulator::new(bank.worker_clone()?, Config::default(), vec![], true)
    };
    let radius = 1e-5_f64;
    let theta = 0.1_f64;
    let policy = Some((radius, theta));
    let mut bytes = Vec::new();
    start(policy)?.save_analog(&mut bytes)?;
    start(policy)?.restart_analog(&bytes[..])?;
    for other in [
        None,
        Some((radius.next_up(), theta)),
        Some((radius, theta.next_up())),
    ] {
        let mut sim = start(other)?;
        let mut original = Vec::new();
        sim.save_analog(&mut original)?;
        assert!(sim.restart_analog(&bytes[..]).is_err());
        let mut after = Vec::new();
        sim.save_analog(&mut after)?;
        assert_eq!(after, original);
    }
    Ok(())
}

#[test]
fn disk_limiter_replay_uses_the_accepted_anchor_and_checks_every_bit() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};

    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let pin = b.node("pin");
    for terminals in [[pin, GROUND], [GROUND, pin]] {
        b.add_osdi_instance("limiter", &[], &[], &[], &terminals, 27.)?;
    }
    let h = 1e-10;
    b.voltage(pin, GROUND, Source::Pwl(vec![(0., 0.), (8. * h, 0.001)]));
    let mut live = Simulator::new(
        b.build()?,
        Config {
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let save = |sim: &Simulator| -> Result<_> {
        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        Ok(bytes)
    };
    live.advance(3. * h)?;
    assert!(live.circuit.stateful());
    assert!(live.checkpoint(&[]).is_err());
    let anchor = live.snapshot()?;
    let saved = save(&live)?;
    let bias = live.voltage(pin);
    assert!(bias > 0.);
    live.advance(7. * h)?;
    let cold = save(&live)?;

    // Bridge capture runs after lookahead, on an independent worker.
    let mut replay = live.disk_replay(&anchor)?;
    assert_eq!(replay.trajectory_hash, anchor.trajectory_hash);
    assert_eq!(save(&live)?, cold);
    let (mut cp, tral) = replay.disk_template()?;
    let states = Arc::make_mut(cp.limiter_states.as_mut().unwrap());
    assert_eq!(states, &[bias, -bias]);
    states[1] = f64::from_bits(states[1].to_bits() ^ 1);
    let mut corrupt = Vec::new();
    replay.write_disk(&mut corrupt, &[], &cp, tral.as_ref(), false)?;
    let arena_bits = |sim: &Simulator| {
        limiter_values(&sim.circuit.native_snapshot().unwrap())
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    let before = arena_bits(&live);
    assert!(live.restart_analog(&corrupt[..]).is_err());
    assert_eq!(arena_bits(&live), before);
    assert_eq!(save(&live)?, cold);

    // The worker owns independent evaluation counters. Restore the full
    // disk image into both arenas before comparing all serialized fields.
    replay.advance(5. * h)?;
    replay.restart_analog(&saved[..])?;
    live.restart_analog(&saved[..])?;
    for sim in [&mut live, &mut replay] {
        assert_eq!(sim.accepted_osdi_states(0), Some([bias].as_slice()));
        assert_eq!(sim.accepted_osdi_states(1), Some([-bias].as_slice()));
        sim.advance(7. * h)?;
        assert_eq!(save(sim)?, cold);
    }
    Ok(())
}

#[test]
fn adaptive_disk_restart_replays_latent_tral_limiters_bit_exactly() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};

    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let pin = b.node("pin");
    let other = b.node("other");
    let out = b.node("out");
    let h = 1e-11;
    let stop = 64. * h;
    for (node, bias) in [(pin, 0.0015), (other, -0.0015)] {
        b.voltage(node, GROUND, Source::Pwl(vec![(0., 0.), (stop, bias)]));
    }
    b.resistor(pin, out, 1e3);
    b.capacitor(out, GROUND, 1e-13);
    // The second limiter sees twice the excursion and wakes first.
    for terminals in [[pin, GROUND], [pin, other]] {
        b.add_osdi_instance("limiter", &[], &[], &[], &terminals, 27.)?;
    }
    let config = Config {
        adaptive: true,
        initial_step: h,
        max_step: 4. * h,
        tral: Some(Default::default()),
        ..Default::default()
    };
    let circuit = b.build()?;
    let mut live = Simulator::new(circuit.worker_clone()?, config.clone(), vec![], true)?;
    // Keep the stop beyond the save point. Landing on it forces a TRAL sync.
    while live.time < 0.4 * stop {
        live.step(stop)?;
    }
    assert!(live.tral_stats().latent_hits > 0);
    let image = live.accepted.tral.as_ref().unwrap();
    assert!(image.anchors[0].as_ref().unwrap().step < image.anchors[1].as_ref().unwrap().step);
    let state = |sim: &Simulator, i| sim.accepted_osdi_states(i).unwrap()[0].to_bits();
    assert_ne!(state(&live, 0), live.voltage(pin).to_bits());
    let mut saved = Vec::new();
    live.save_analog(&mut saved)?;
    let (mut resumed, _) = Simulator::from_analog_checkpoint(circuit, config, true, &saved[..])?;
    let replay = live.disk_replay(live.snapshot()?.as_ref())?;
    for i in 0..2 {
        assert_eq!(state(&live, i), state(&resumed, i));
        assert_eq!(state(&live, i), state(&replay, i));
    }
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    let wakes = live.tral_stats().wake_events;
    while live.time < stop {
        let a = live.step(stop)?.0;
        let b = resumed.step(stop)?.0;
        assert_eq!(a.method, b.method);
        assert_eq!(a.end.to_bits(), b.end.to_bits());
        assert_eq!(a.middle.to_bits(), b.middle.to_bits());
        assert_eq!(bits(&a.stage), bits(&b.stage));
        assert_eq!(bits(&a.last), bits(&b.last));
        for i in 0..2 {
            assert_eq!(state(&live, i), state(&resumed, i));
        }
        assert_eq!(live.trajectory_hash, resumed.trajectory_hash);
        assert_eq!(live.tral_stats(), resumed.tral_stats());
    }
    assert!(live.tral_stats().wake_events > wakes);
    Ok(())
}

#[test]
fn disk_limiter_replay_rejects_a_mixed_bank_with_private_instances() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};

    // The ordinary MOS fixture lacks a stateless-instance declaration.
    // Its stateful mode additionally writes private history.
    for mode in [0., 1.] {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        unsafe { b.load_osdi_library(crate::mock_fixture::mock_mos())? };
        let pin = b.node("pin");
        b.voltage(pin, GROUND, Source::Dc(0.));
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.add_osdi_instance(
            "mos4",
            &[],
            &[],
            &[("rd".into(), 0.), ("stateful_mode".into(), mode)],
            &[pin, GROUND, GROUND, GROUND],
            27.,
        )?;
        let mut sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        let mark = sim.snapshot()?;
        let mut bytes = Vec::new();
        let err = sim.save_analog(&mut bytes).unwrap_err();
        assert!(err.to_string().contains("arena-local state snapshot"));
        assert!(bytes.is_empty());
        assert!(sim.disk_replay(&mark).is_err());
        sim.restore(&mark)?;
    }
    Ok(())
}

#[cfg(any(target_os = "linux", windows))]
#[test]
fn osdi_v052_fnv_checkpoint_restores_only_the_matching_library() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};

    let path = crate::mock_fixture::compile_mock("tnom");
    let bytes = std::fs::read(&path).unwrap();
    let mut builder = CircuitBuilder::new();
    // SAFETY: This is the repository's stateless resistor fixture.
    unsafe { builder.load_osdi_library(&path)? };
    let node = builder.node("pad");
    builder.add_osdi_instance("resistor", &[], &[], &[], &[node, GROUND], 25.)?;
    builder.capacitor(node, GROUND, 2e-12);
    builder.current(GROUND, node, Source::Dc(1e-3));
    let mut sim = Simulator::new(builder.build()?, Config::default(), vec![], false)?;
    sim.step(1e-9)?;
    let save = |sim: &Simulator| -> Result<_> {
        let mut image = Vec::new();
        sim.save_analog(&mut image)?;
        Ok(image)
    };
    let current = save(&sim)?;
    // Reproduce the old writer from the fixture bytes independently of
    // the restore lookup. The outer checksum is valid even for a wrong DSO.
    let old_image = |hash| -> Result<_> {
        let (mut cp, tral) = sim.disk_template()?;
        let core = sim.circuit.osdi_fingerprint(|_| Some(hash)).unwrap();
        let base = sim.circuit.checkpoint_key_from(core, true);
        let (layout, params) = finish_key(
            &sim.circuit,
            &sim.config,
            &sim.guards,
            base,
            &sim.circuit.solver_policy()?,
        )?;
        assert_eq!(layout, cp.layout_hash);
        assert_ne!(params, cp.static_params_hash);
        cp.static_params_hash = params;
        let mut image = Vec::new();
        sim.write_disk(&mut image, &[], &cp, tral.as_ref(), false)?;
        Ok(image)
    };
    let fnv = fnv1a(FNV_OFFSET, &bytes);
    let legacy = old_image(fnv)?;
    let wrong = old_image(fnv ^ 1)?;
    let mut corrupt = legacy.clone();
    corrupt[16] ^= 1;

    sim.step(1e-9)?;
    let before = save(&sim)?;
    assert_ne!(before, current);
    for bad in [wrong, corrupt] {
        assert!(sim.restart_analog(&bad[..]).is_err());
        assert_eq!(save(&sim)?, before);
    }
    sim.restart_analog(&legacy[..])?;
    assert_eq!(save(&sim)?, current);
    sim.step(1e-9)?;
    assert_eq!(save(&sim)?, before);
    sim.restart_analog(&current[..])?;
    assert_eq!(save(&sim)?, current);
    Ok(())
}

#[test]
fn gear_disk_restart_preserves_signed_zero_in_the_full_charge_stencil() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};

    let h = 2f64.powi(-20);
    let build = || {
        let mut b = CircuitBuilder::new();
        let idle = b.node("idle");
        let ramp = b.node("ramp");
        b.resistor(idle, GROUND, 1.);
        b.capacitor(idle, GROUND, h);
        b.capacitor(ramp, GROUND, h);
        b.current(GROUND, ramp, Source::Dc(1.));
        b.build()
    };
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            osdi_workers,
            method: Method::Gear2,
            initial_step: h,
            max_step: h,
            ..Default::default()
        };
        let mut sim = Simulator::new(build()?, config.clone(), vec![], false)?;
        for _ in 0..3 {
            sim.step(8. * h)?;
        }
        // Seed the idle row explicitly so the fixture does not depend on
        // which sign a particular factorization produces for a zero RHS.
        let mut cp = sim.checkpoint(&[])?;
        let idle = sim.circuit.node("idle").unwrap().0;
        let c = &mut cp.controller;
        assert_eq!(c.charge_history.len(), 2);
        let previous = c.previous.as_mut().unwrap();
        let recent = &mut c.charge_history[1];
        for values in [
            &mut cp.x,
            &mut cp.q,
            &mut cp.qdot,
            cp.truncation.as_mut().unwrap(),
            &mut c.delta,
            &mut previous.x,
            &mut previous.q,
            &mut recent.x,
            &mut recent.q,
        ] {
            assert_eq!(values[idle], 0.);
            Arc::make_mut(values)[idle] = -0.;
        }
        Arc::make_mut(&mut c.charge_history[0].q)[idle] = 0.;
        let mut branch = sim.worker_clone(&cp)?;
        sim.resume(&cp)?;
        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        let (mut loaded, _) =
            Simulator::from_analog_checkpoint(build()?, config, false, &bytes[..])?;
        let c = &loaded.controller;
        let previous = c.previous.as_ref().unwrap();
        assert_eq!(c.charge_history[0].q[idle].to_bits(), 0.0_f64.to_bits());
        for values in [
            &loaded.x,
            &loaded.accepted.q,
            &loaded.accepted.qdot,
            loaded.accepted.truncation.as_ref().unwrap(),
            &c.delta,
            &previous.x,
            &previous.q,
            &c.charge_history[1].x,
            &c.charge_history[1].q,
        ] {
            assert_eq!(values[idle].to_bits(), (-0.0_f64).to_bits());
        }
        // Only the worker word after the two fingerprints and the trailing
        // checksum may differ between the two budgets.
        let mut images = Vec::new();
        for step in 0..=4 {
            if step > 0 {
                sim.step(8. * h)?;
                loaded.step(8. * h)?;
                branch.step(8. * h)?;
                bytes.clear();
                sim.save_analog(&mut bytes)?;
            }
            let mut round_trip = Vec::new();
            loaded.save_analog(&mut round_trip)?;
            assert_eq!(round_trip, bytes);
            round_trip.clear();
            branch.save_analog(&mut round_trip)?;
            assert_eq!(round_trip, bytes);
            let (body, _) = bytes.split_last_chunk::<8>().unwrap();
            assert_eq!(&body[24..32], &(osdi_workers as u64).to_le_bytes());
            images.push([&body[..24], &body[32..]].concat());
        }
        Ok(images)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn invalid_certified_tral_images_leave_the_live_restart_state_intact() -> Result<()> {
    let h = 1e-11;
    let config = Config {
        method: Method::BackwardEuler,
        adaptive: false,
        initial_step: h,
        max_step: h,
        tral: Some(crate::TralConfig {
            certify: true,
            ..Default::default()
        }),
        ..Default::default()
    };
    let mut sim = Simulator::new(
        crate::CircuitBuilder::mock_rc_ramp(2, false)?,
        config,
        vec![],
        true,
    )?;
    sim.step(8. * h)?;
    sim.step(8. * h)?;
    let (cp, tral) = sim.disk_template()?;
    let image = tral.unwrap();
    assert!(image.anchors.iter().all(Option::is_some));
    assert!(sim.tral_stats().certify_evals > 0);
    let mut valid = Vec::new();
    sim.save_analog(&mut valid)?;

    // Use the writer so each invalid image passes checksum verification.
    // Exercise an anchor from the future, step overflow and a missing device.
    let mut future = image.clone();
    future.step = 0;
    let mut overflow = image.clone();
    overflow.step = u64::MAX;
    let mut missing = image;
    missing.anchors = missing.anchors[..1].into();
    let mut invalid_images = Vec::new();
    for bad in [future, overflow, missing] {
        let mut bytes = Vec::new();
        sim.write_disk(&mut bytes, &[], &cp, Some(&bad), false)?;
        invalid_images.push(bytes);
    }
    // Fail after reading the anchors and counters too. The extra byte is
    // outside the declared caller context, but covered by the checksum.
    let mut trailing = Encoder(valid[..valid.len() - 8].to_vec());
    trailing.flag(false);
    trailing.word(fnv1a(FNV_OFFSET, &trailing.0));
    invalid_images.push(trailing.0);

    sim.step(8. * h)?;
    let mut before = Vec::new();
    sim.save_analog(&mut before)?;
    for bytes in invalid_images {
        assert!(sim.restart_analog(&bytes[..]).is_err());
        let mut after = Vec::new();
        sim.save_analog(&mut after)?;
        assert_eq!(after, before);
    }
    sim.restart_analog(&valid[..])?;
    sim.step(8. * h)?;
    let mut replay = Vec::new();
    sim.save_analog(&mut replay)?;
    assert_eq!(replay, before);
    Ok(())
}

#[test]
fn delayed_modulation_rejects_legacy_pre_delay_checkpoint() -> Result<()> {
    // Parameter hashes from the same decks before the zero-before-TD tag.
    for (name, legacy) in [
        ("AM", 0x9daf_d742_04de_47be),
        ("SFFM", 0x5e91_2139_ec5f_08af),
    ] {
        let deck = crate::parse_spice_str(
            &format!("burst\nV1 out 0 {name}(2 1 3 1 2 .25)\nR1 out 0 1\n.tran .01 .5"),
            None,
        )?;
        let mut sim = Simulator::new(
            unsafe { deck.build_circuit()? },
            deck.transient_config()?,
            vec![],
            true,
        )?;
        let (mut cp, tral) = sim.disk_template()?;
        let mut bytes = Vec::new();
        sim.write_disk(&mut bytes, &[], &cp, tral.as_ref(), false)?;
        sim.restart_analog(bytes.as_slice())?;
        cp.static_params_hash = legacy;
        bytes.clear();
        sim.write_disk(&mut bytes, &[], &cp, tral.as_ref(), false)?;
        let err = sim.restart_analog(bytes.as_slice()).unwrap_err();
        assert!(err
            .to_string()
            .contains("circuit or configuration mismatch"));
    }
    Ok(())
}

#[test]
fn promoted_newton_restart_is_bit_exact() -> Result<()> {
    use crate::{
        AnalyticWaveform, CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Source,
        GROUND,
    };

    // B1 drive 0 V=V(in)*V(in)
    struct Square([Node; 2]);
    impl DeviceEval for Square {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn checkpoint_fingerprint(&self) -> Option<u64> {
            Some(u64::from_le_bytes(*b"V_SQUARE"))
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.f[0] = -p.x[1] * p.x[1];
            s.jf[1] = -2. * p.x[1];
            EvalFlags::default()
        }
    }

    let build = |osdi_workers| {
        let mut b = CircuitBuilder::new();
        let (input, drive, out) = (b.node("in"), b.node("drive"), b.node("out"));
        let sin = AnalyticWaveform::parse("sin", &[0., 1., 2e6], 1e-9, 400e-9)?;
        b.voltage(input, GROUND, Source::Analytic(sin));
        let branch = b.dependent_voltage("B1", drive, GROUND)?;
        b.device(Box::new(Square([branch, input])));
        b.resistor(drive, out, 0.3);
        b.capacitor(out, GROUND, 1e-9);
        let config = Config {
            osdi_workers,
            method: Method::SpiceTrap,
            ..Default::default()
        };
        Simulator::new(b.build()?, config, vec![], true)
    };

    for at in [100e-9, 211e-9] {
        let mut expected = None;
        for workers in [1, 20] {
            let mut reference = build(workers)?;
            assert_eq!(reference.x.len(), 5);
            assert_eq!(reference.circuit.dense_promoted(), [false; 2]);
            let initial = reference.snapshot()?;
            let mut speculative = reference.replay(&initial)?;
            speculative.advance(at)?;
            assert_eq!(speculative.circuit.dense_promoted(), [true, false]);
            assert_eq!(reference.circuit.dense_promoted(), [false; 2]);
            reference.advance(at)?;
            assert_eq!(reference.trajectory_hash, speculative.trajectory_hash);
            assert_eq!(reference.circuit.dense_promoted(), [true, false]);
            let promoted = reference.snapshot()?;
            let mut image = Vec::new();
            reference.save_analog(&mut image)?;
            let mut resumed = build(workers)?;
            resumed.restart_analog(&image[..])?;
            let mut portable = reference.worker_clone(&reference.checkpoint(&[])?)?;

            reference.advance(400e-9)?;
            let hash = *expected.get_or_insert(reference.trajectory_hash);
            assert_eq!(reference.trajectory_hash, hash);
            reference.restore(&initial)?;
            assert_eq!(reference.circuit.dense_promoted(), [false; 2]);
            let mut replay = reference.replay(&promoted)?;
            assert_eq!(reference.circuit.dense_promoted(), [false; 2]);
            reference.restore(&promoted)?;
            for sim in [&mut resumed, &mut portable, &mut reference, &mut replay] {
                assert_eq!(sim.circuit.dense_promoted(), [true, false]);
                sim.advance(400e-9)?;
                assert_eq!(sim.trajectory_hash, hash, "save at {at}, {workers} workers");
            }
        }
    }
    Ok(())
}

#[test]
fn optional_promotion_tag_precedes_caller_context() -> Result<()> {
    let mut sim = Simulator::new(
        crate::parse_netlist("R1 x 0 1")?,
        Config::default(),
        vec![],
        true,
    )?;
    let mut original = Vec::new();
    sim.save_analog_with_context(&mut original, DENSE_PROMOTION)?;
    sim.circuit.set_dense_promoted([false, true]);
    let mut tagged = Vec::new();
    sim.save_analog_with_context(&mut tagged, DENSE_PROMOTION)?;
    assert_eq!(tagged.len(), original.len() + 10);
    for (image, flags) in [(original, [false; 2]), (tagged, [false, true])] {
        assert_eq!(
            sim.restart_analog_with_context(&image[..])?,
            DENSE_PROMOTION
        );
        assert_eq!(sim.circuit.dense_promoted(), flags);
    }
    Ok(())
}

#[test]
fn invalid_disk_controller_and_counters_do_not_rewind_live_state() -> Result<()> {
    let mut sim = Simulator::new(
        crate::parse_netlist("V1 in 0 1\nR1 in x 1000\nC1 x 0 1u")?,
        Config::default(),
        vec![],
        false,
    )?;
    let save = |sim: &Simulator| -> Result<_> {
        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        Ok(bytes)
    };
    sim.step(1e-3)?;
    let (cp, tral) = sim.disk_template()?;
    let valid = save(&sim)?;
    sim.step(1e-3)?;
    let before = save(&sim)?;
    assert_ne!(before, valid);

    // Recompute the checksum through the writer to reach semantic validation.
    let reject = |sim: &mut Simulator, bad: &PortableCheckpoint| -> Result<()> {
        let mut bytes = Vec::new();
        sim.write_disk(&mut bytes, &[], bad, tral.as_ref(), false)?;
        assert!(sim.restart_analog(&bytes[..]).is_err());
        assert_eq!(save(sim)?, before);
        Ok(())
    };
    for h in [-0.0, -1., f64::NAN, f64::INFINITY] {
        let mut bad = cp.clone();
        bad.controller.next_h = h;
        reject(&mut sim, &bad)?;
    }
    for damp in [(DefectGovernor::MAX_STATE + 1) << 2, usize::MAX] {
        let mut bad = cp.clone();
        bad.controller.damp = damp;
        reject(&mut sim, &bad)?;
    }
    // The last valid countdown still permits all four damping values.
    let mut limit = cp.clone();
    limit.controller.damp = (DefectGovernor::MAX_STATE << 2) | 3;
    let mut bytes = Vec::new();
    sim.write_disk(&mut bytes, &[], &limit, tral.as_ref(), false)?;
    sim.restart_analog(&bytes[..])?;
    assert_eq!(sim.controller.damp, limit.controller.damp);
    sim.restart_analog(&before[..])?;
    // Each reason fits separately, but their sum exceeds the rejection count.
    let mut bad = cp.clone();
    bad.stats.rejected = 1;
    bad.stats.lte_rejected = 1;
    bad.stats.rejection_reasons.ringing = 1;
    reject(&mut sim, &bad)?;

    sim.step(1e-3)?;
    let expected = save(&sim)?;
    sim.restart_analog(&valid[..])?;
    sim.step(1e-3)?;
    assert_eq!(save(&sim)?, before);
    sim.step(1e-3)?;
    assert_eq!(save(&sim)?, expected);
    Ok(())
}

#[test]
fn portable_restart_across_worker_counts_matches_uninterrupted_stages() -> Result<()> {
    let h = 1e-11;
    let build = |osdi_workers| {
        Simulator::new(
            crate::CircuitBuilder::mock_rc_ramp(129, false)?,
            Config {
                osdi_workers,
                initial_step: h,
                max_step: h,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let mut reference = build(1)?;
    let mut destination = build(20)?;
    reference.advance(3.5 * h)?;
    destination.advance(5. * h)?;

    // Disk images bind the worker count. A portable branch can change it.
    let mut disk = Vec::new();
    reference.save_analog(&mut disk)?;
    let mut before = Vec::new();
    destination.save_analog(&mut before)?;
    assert!(destination.restart_analog(&disk[..]).is_err());
    let mut after = Vec::new();
    destination.save_analog(&mut after)?;
    assert_eq!(after, before);

    let cp = reference.checkpoint(b"\0\xff")?;
    destination.resume(&cp)?;
    assert_eq!(destination.config.osdi_workers, 20);
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    for stop in [6.25 * h, 9. * h] {
        while reference.time < stop {
            let a = reference.step(stop)?.0;
            let b = destination.step(stop)?.0;
            assert_eq!(a.end.to_bits(), b.end.to_bits());
            assert_eq!(bits(&a.first), bits(&b.first));
            assert_eq!(bits(&a.stage), bits(&b.stage));
            assert_eq!(bits(&a.last), bits(&b.last));
            assert_eq!(reference.trajectory_hash, destination.trajectory_hash);
            assert_eq!(
                reference.stats.rejection_reasons,
                destination.stats.rejection_reasons
            );
        }
    }
    Ok(())
}

#[test]
fn every_solver_policy_field_changes_prefix_and_disk_identity() -> Result<()> {
    use crate::incremental_cache::{PrefixCacheKey, PrefixInputs};
    use zams_api::{
        solvpol2::{Preset, ShuntPolicy},
        AdapterMode, SolverPolicy,
    };

    let mut sim = Simulator::new(
        crate::parse_netlist("R1 p 0 1\nC1 p 0 1")?,
        Config::default(),
        vec![],
        false,
    )?;
    let keys = |sim: &Simulator, policy: &SolverPolicy| -> Result<_> {
        Ok((
            PrefixCacheKey::compute_with_policy(sim, 0., &PrefixInputs::default(), policy)?,
            finish_key(
                &sim.circuit,
                &sim.config,
                &sim.guards,
                sim.circuit.checkpoint_key(true)?,
                policy,
            )?,
        ))
    };
    let base = SolverPolicy::default();
    let (prefix, disk) = keys(&sim, &base)?;
    let check = |sim: &Simulator, changed: SolverPolicy, field: &str| -> Result<()> {
        let (p, d) = keys(sim, &changed)?;
        assert_ne!(p, prefix, "prefix {field}");
        assert_ne!(d, disk, "disk {field}");
        Ok(())
    };
    let original = sim.config.policy_inputs;
    macro_rules! mutations {
        ($($field:ident => $value:expr),+ $(,)?) => {{
            let crate::PolicyInputs { $($field: _),+ } = original;
            $(
                sim.config.policy_inputs = crate::PolicyInputs { $field: $value, ..original };
                check(&sim, base, stringify!($field))?;
            )+
        }};
    }
    mutations! {
        preset => Preset::Ax,
        cmin => 1e-14,
        v_bypass => 1e-6,
        tighten_initial_dc => true,
        mx_lumping => true,
        fold => true,
        prune_stubs => true,
        rc_fmax => Some(1e10),
        ngspice_compat => true,
        strict_dc_float => true,
        shunt_policy => ShuntPolicy { rshunt: Some(1e12), cshunt: None },
    }
    sim.config.policy_inputs = original;
    for adapter in [AdapterMode::Ax, AdapterMode::Mx] {
        check(&sim, SolverPolicy { adapter, ..base }, "adapter")?;
    }
    // Execution lane selection no longer changes numerical policy.
    for osdi_batch in [Some(false), Some(true)] {
        assert_eq!(
            keys(&sim, &SolverPolicy { osdi_batch, ..base })?,
            (prefix.clone(), disk)
        );
    }
    Ok(())
}
