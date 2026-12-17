//! Versioned, little-endian continuation at an accepted analog step. Bind to
//! the destination circuit before installing any state. Diagnostic timing and
//! scratch factorization caches belong to the destination process.
use super::*;
use crate::disk_io::{invalid, Decoder, Encoder};
use std::io::{Read, Write};

const MAGIC: &[u8; 8] = b"XAMSCKP2";
// Indices are bounded by 1e7. Leave white-only images byte compatible.
const HAS_BANKS: u64 = 1 << 63;
const HAS_PARENT_DRAW: u64 = 1 << 62;
const LINE_HISTORY: u64 = u64::from_le_bytes(*b"TLINHST1");
const DENSE_PROMOTION: &[u8; 8] = b"DNSPROM1";

impl Encoder {
    fn sample(&mut self, s: &ChargeSample) {
        self.float(s.time);
        self.floats(&s.x);
        self.floats(&s.q);
    }
}
impl Decoder<'_> {
    fn sample(&mut self, n: usize, q: usize) -> Result<ChargeSample> {
        Ok(ChargeSample {
            time: self.float()?,
            x: self.floats(n)?,
            q: self.floats(q)?,
        })
    }
}

impl Simulator {
    fn disk_template(&self) -> Result<(PortableCheckpoint, Option<crate::TralImage>)> {
        if !self.guards.is_empty()
            || !self.circuit.drivers.is_empty()
            || !self.circuit.transitions.is_empty()
            || !self.norton.is_empty()
            || !self.reports.is_empty()
        {
            return Err(error("disk restart requires an analog-only circuit"));
        }
        self.capture_checkpoint(&[])
    }

    /// Write numerical continuation state for an independently built compatible
    /// analog simulator. The caller owns atomic file publication.
    pub fn save_analog(&self, out: impl Write) -> Result<()> {
        self.save_analog_with_context(out, &[])
    }

    /// Include caller-owned continuation data (for example, measurement integrals)
    /// in the same checksummed image as the numerical state.
    pub fn save_analog_with_context(&self, out: impl Write, context: &[u8]) -> Result<()> {
        let (cp, tral) = self.disk_template()?;
        self.write_disk(out, context, &cp, tral.as_ref())
    }

    pub(crate) fn save_bridge_group(&self) -> Result<Vec<u8>> {
        let (cp, tral) = self.capture_checkpoint(&[])?;
        let mut context = Encoder(Vec::new());
        cp.encode_boundary(&mut context, self.circuit.norton_ports())?;
        let mut bytes = Vec::new();
        self.write_disk(&mut bytes, &context.0, &cp, tral.as_ref())?;
        Ok(bytes)
    }

    fn write_disk(
        &self,
        mut out: impl Write,
        context: &[u8],
        cp: &PortableCheckpoint,
        tral: Option<&crate::TralImage>,
    ) -> Result<()> {
        let mut w = Encoder(MAGIC.to_vec());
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
        let ts = self.tral_stats();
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
                if cell.draw_seed != cell.seed {
                    tag |= HAS_PARENT_DRAW;
                }
                w.word(tag);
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
            }
        }
        w.float(c.next_h);
        w.float(c.previous_error);
        w.floats(&c.delta);
        for &a in c.alternating.iter() {
            w.word(a as u64);
        }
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
        if !self.circuit.line_history.is_empty() {
            w.word(LINE_HISTORY);
            let length_at = w.0.len();
            w.word(0);
            self.circuit.encode_line_history(&mut w)?;
            let length = (w.0.len() - length_at - 8) as u64;
            w.0[length_at..length_at + 8].copy_from_slice(&length.to_le_bytes());
        }
        if cp.dense_promoted != [false; 2] {
            w.0.extend_from_slice(DENSE_PROMOTION);
            for flag in cp.dense_promoted {
                w.flag(flag);
            }
        }
        w.word(context.len() as u64);
        w.0.extend_from_slice(context);
        w.word(fnv1a(FNV_OFFSET, &w.0));
        out.write_all(&w.0)
            .and_then(|_| out.flush())
            .map_err(|e| error(format!("writing analog checkpoint: {e}")))
    }

    fn historical_disk_circuit(&self, expected: (u64, u64)) -> Result<(Circuit, bool)> {
        let mut circuit = self.circuit.clone();
        if !circuit.channels.is_empty() {
            // The destination itself may already be running a legacy image.
            use crate::passive::LegacyLines;
            // Only the current realization needs source-band refinement. A
            // matching historical fingerprint binds the original operator.
            if circuit
                .reset_channels(self.accepted.initial_dc, true)
                .is_ok()
            {
                if key(&circuit, &self.config, &self.guards, true)? == expected {
                    return Ok((circuit, true));
                }
                for channel in Arc::make_mut(&mut circuit.channels) {
                    channel.use_legacy_model(LegacyLines::HalfDelay, self.accepted.initial_dc)?;
                }
                circuit.refresh_line_bound();
                circuit.legacy_line_model = true;
                if key(&circuit, &self.config, &self.guards, true)? == expected {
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
                    if key(&circuit, &self.config, &self.guards, queues)? == expected {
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
        let context = sim.read_analog(input, false)?;
        Ok((sim, context))
    }

    /// Verify the checksum, topology, parameters, integration settings and
    /// array dimensions before replacing the destination's accepted state.
    pub fn restart_analog(&mut self, input: impl Read) -> Result<()> {
        self.restart_analog_with_context(input).map(drop)
    }

    /// Restore the solver and return the caller-owned part of the verified image.
    pub fn restart_analog_with_context(&mut self, input: impl Read) -> Result<Vec<u8>> {
        self.read_analog(input, true)
    }

    fn read_analog(&mut self, mut input: impl Read, prepared: bool) -> Result<Vec<u8>> {
        let (cp, _) = self.disk_template()?;
        let mut bytes = Vec::new();
        input
            .read_to_end(&mut bytes)
            .map_err(|e| error(format!("reading analog checkpoint: {e}")))?;
        self.read_disk(&bytes, prepared, cp, |_, context| Ok(context.to_vec()))
    }

    pub(crate) fn restore_bridge_group(&mut self, bytes: &[u8], ramps: &mut Decoder) -> Result<()> {
        let (cp, _) = self.capture_checkpoint(&[])?;
        let circuit = self.circuit.clone();
        self.read_disk(bytes, true, cp, |cp, context| {
            cp.decode_boundary(context, circuit.norton_ports(), ramps)
        })
    }

    fn read_disk<T>(
        &mut self,
        bytes: &[u8],
        prepared: bool,
        mut cp: PortableCheckpoint,
        context: impl FnOnce(&mut PortableCheckpoint, &[u8]) -> Result<T>,
    ) -> Result<T> {
        let (body, tail) = bytes.split_last_chunk::<8>().ok_or_else(invalid)?;
        if !body.starts_with(MAGIC) || *tail != fnv1a(FNV_OFFSET, body).to_le_bytes() {
            return Err(invalid());
        }
        let mut r = Decoder(&body[8..]);
        let layout = r.word()?;
        let params = r.word()?;
        if layout != cp.layout_hash || r.size()? != self.config.osdi_workers {
            return Err(error("analog checkpoint circuit or configuration mismatch"));
        }
        let (mut circuit, launch_events) =
            if params == cp.static_params_hash && (prepared || self.circuit.channels.is_empty()) {
                (self.circuit.clone(), true)
            } else {
                self.historical_disk_circuit((layout, params))?
            };
        cp.trajectory_hash = r.word()?;
        cp.time = r.float()?;
        cp.initial_dc = r.flag()?;
        cp.bound_step = r.float()?;
        let n = self.x.len();
        let storage = self.circuit.truncation_size();
        cp.x = r.floats(n)?;
        cp.q = r.floats(n)?;
        cp.qdot = r.floats(n)?;
        cp.truncation = r.flag()?.then(|| r.floats(storage)).transpose()?;
        for channel in Arc::make_mut(&mut circuit.channels) {
            channel.decode(&mut r, cp.time, launch_events)?;
        }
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
            if !cp.time.is_finite() || cp.time < 0. {
                return Err(invalid());
            }
            if r.flag()? {
                let tagged = r.word()?;
                let index = tagged & !(HAS_BANKS | HAS_PARENT_DRAW);
                let seed = self.config.noise_seed().ok_or_else(invalid)?;
                let draw_seed = if tagged & HAS_PARENT_DRAW != 0 {
                    r.word()?
                } else {
                    seed
                };
                let max_c2 = r.nonnegative()?;
                let current = r.floats(n)?;
                let width = 0.5 / fmax;
                let active = NoiseCell::index_at(cp.time, width);
                // The saved index distinguishes outgoing and already-settled
                // cells at the same mesh time without changing the disk format.
                c.freeze_next_cell = index.checked_add(1) == Some(active)
                    && NoiseCell::edge_index(cp.time, width) == Some(active);
                if (index != active && !c.freeze_next_cell)
                    || current.iter().any(|v| !v.is_finite())
                {
                    return Err(invalid());
                }
                c.noise_cell = Some(NoiseCell {
                    index,
                    seed,
                    draw_seed,
                    banks: if tagged & HAS_BANKS != 0 {
                        crate::noise::Bank::decode(&mut r, fmax)?
                    } else {
                        Arc::default()
                    },
                    fmax,
                    scale: self.config.noise_scale,
                    current,
                    max_c2,
                });
            }
        }
        c.next_h = r.float()?;
        c.previous_error = r.float()?;
        c.delta = r.floats(n)?;
        c.alternating = (0..n).map(|_| r.size()).collect::<Result<_>>()?;
        c.damp = r.size()?;
        c.previous = r.flag()?.then(|| r.sample(n, n)).transpose()?;
        let history = r.size()?;
        if history > 2 {
            return Err(invalid());
        }
        c.charge_history.clear();
        for _ in 0..history {
            c.charge_history.push(r.sample(n, storage)?);
        }
        for s in Arc::make_mut(&mut cp.switches) {
            s.on = r.flag()?;
        }
        let count = r.size()?;
        if count > r.0.len() / 40 {
            return Err(invalid());
        }
        let mut probes = Vec::with_capacity(count);
        for _ in 0..count {
            let p = Node(r.size()?);
            let n_node = Node(r.size()?);
            if [p, n_node]
                .iter()
                .any(|&node| node != crate::GROUND && node.0 >= n)
            {
                return Err(invalid());
            }
            probes.push(CurrentProbe {
                p,
                n: n_node,
                conductance: r.float()?,
                charge: r.float()?,
                min_n: r.float()?,
            });
        }
        cp.probes = probes.into();
        cp.stats = Stats {
            accepted: r.word()?,
            rejected: r.word()?,
            lte_rejected: r.word()?,
            damping_steps: r.word()?,
            min_accepted: r.float()?,
            max_c_igid_squared: r.float()?,
            ..Default::default()
        };
        let counts = &mut cp.stats.rejection_reasons;
        counts.lte = cp.stats.lte_rejected;
        counts.newton = r.word()?;
        counts.bound_step = r.word()?;
        counts.ringing = r.word()?;
        counts.other = [counts.lte, counts.newton, counts.bound_step, counts.ringing]
            .into_iter()
            .try_fold(cp.stats.rejected, u64::checked_sub)
            .ok_or_else(invalid)?;
        if !circuit.line_history.is_empty() {
            if r.word()? != LINE_HISTORY {
                return Err(invalid());
            }
            let len = r.size()?;
            let mut section = Decoder(r.0.split_off(..len).ok_or_else(invalid)?);
            circuit.decode_line_history(&mut section, cp.time)?;
            if !section.0.is_empty() {
                return Err(invalid());
            }
        }
        // Untagged images start with the context length, even when the
        // destination has already promoted one of its Newton patterns.
        cp.dense_promoted = if let Some(rest) = r.0.strip_prefix(DENSE_PROMOTION) {
            r.0 = rest;
            [r.flag()?, r.flag()?]
        } else {
            [false; 2]
        };
        let context_len = r.size()?;
        if r.0.len() != context_len
            || !cp.time.is_finite()
            || cp.time < 0.
            || !(c.next_h > 0. && c.next_h.is_finite())
        {
            return Err(invalid());
        }
        let result = context(&mut cp, r.0)?;
        self.install_checkpoint(&cp, circuit, tral);
        self.circuit.restore_tral_stats(tral_stats);
        Ok(result)
    }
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
        sim.write_disk(&mut bytes, &[], &cp, Some(&bad))?;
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
        sim.write_disk(&mut bytes, &[], &cp, tral.as_ref())?;
        sim.restart_analog(bytes.as_slice())?;
        cp.static_params_hash = legacy;
        bytes.clear();
        sim.write_disk(&mut bytes, &[], &cp, tral.as_ref())?;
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
        sim.write_disk(&mut bytes, &[], bad, tral.as_ref())?;
        assert!(sim.restart_analog(&bytes[..]).is_err());
        assert_eq!(save(sim)?, before);
        Ok(())
    };
    for h in [-0.0, -1., f64::NAN, f64::INFINITY] {
        let mut bad = cp.clone();
        bad.controller.next_h = h;
        reject(&mut sim, &bad)?;
    }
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
