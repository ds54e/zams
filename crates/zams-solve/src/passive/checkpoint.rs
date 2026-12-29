use super::*;
use crate::passive::LegacyLines;
use crate::{
    disk_io::{invalid, Decoder, Encoder},
    fingerprint::Digest,
};

impl History {
    fn encode(&self, w: &mut Encoder) {
        let cells = self.read();
        w.word(cells.ends().len() as u64);
        for k in 0..cells.ends().len() {
            let c = cells.cell(k);
            w.float(c.end);
            w.floats(c.values);
            w.floats(c.integral);
        }
    }

    fn decode(r: &mut Decoder<'_>, width: usize, time: f64) -> Result<Self> {
        if !(1..=MAX_PORTS).contains(&width) {
            return Err(invalid());
        }
        // One end time and two length-prefixed vectors per cell. Check
        // the entire claimed payload before allocating either flat array.
        let stride = width.checked_mul(2).ok_or_else(invalid)?;
        let bytes = (stride + 3).checked_mul(8).ok_or_else(invalid)?;
        let count = r.count(bytes)?;
        let mut log = FlatLog::with_capacity(width, count).ok_or_else(invalid)?;
        let mut last = 0.;
        for _ in 0..count {
            let end = r.positive()?;
            if !(end > last && end <= time) {
                return Err(invalid());
            }
            last = end;
            log.ends.push(end);
            // Both the incident waves and their saved integrals are signed.
            for _ in 0..2 {
                if r.size()? != width {
                    return Err(invalid());
                }
                for _ in 0..width {
                    log.rows.push(r.finite()?);
                }
            }
        }
        Ok(Self::from_log(log))
    }
}
impl Channel {
    pub(crate) fn is_segmented(&self) -> bool {
        self.state.model.segmented().is_some()
    }

    // Bound temporary storage before packing a possibly long flight. Each
    // live cell and each queued launch takes at least one word on disk.
    pub(crate) fn encode_portable(&self, w: &mut Encoder, limit: usize) -> Result<()> {
        let rows = self.state.input.range.len()
            + self.state.core.range.len()
            + self.corners.len()
            + self.jumps.len();
        if rows >= limit.saturating_sub(w.0.len()) / 8 {
            return Err(error("line history exceeds portable checkpoint limit"));
        }
        self.encode(w);
        Ok(())
    }

    pub(crate) fn use_legacy_model(&mut self, version: LegacyLines, dc: bool) -> Result<()> {
        // HalfDelay modifies the source-band-refined baseline. The older
        // schemes always start from the as-built model, even when there is
        // no replacement for this channel in the requested version.
        if version != LegacyLines::HalfDelay {
            self.reset(dc);
        }
        if let Some(model) = self.original_model.legacy_model(version)? {
            self.state = WaveState::new(Arc::new(model));
            self.clear_cache();
        }
        Ok(())
    }
    pub(crate) fn fingerprint(
        &self,
        layout: &mut Digest,
        params: &mut Digest,
        launch_events: bool,
    ) {
        layout.nodes(&self.waves);
        let m = &self.state.model;
        params.numbers(&[self.energy_divisor, m.scale]);
        if let Some(p) = m.rlgc.as_deref().filter(|_| m.frequency_only()) {
            params.bytes(b"frequency-domain RLGC");
            params.numbers(&[p.line.length, p.reference]);
            for matrix in [&p.line.r, &p.line.l, &p.line.g, &p.line.c] {
                params.numbers(matrix);
            }
            params.numbers(p.line.rs.as_deref().unwrap_or_default());
            params.numbers(p.line.gd.as_deref().unwrap_or_default());
            if let Some(d) = &p.dielectric {
                params.numbers(&[d.f_low, d.f_high]);
                params.numbers(&d.delta_c);
            }
        }
        if let Some(line) = m.segmented() {
            params.bytes(if launch_events {
                b"segmented Branin with launch events"
            } else {
                b"segmented Branin"
            });
            params.numbers(&[line.td, line.dc[0].re, line.dc[1].re]);
            for &(delay, r, t) in &line.taps {
                params.numbers(&[delay, r, t]);
            }
        } else if let Some((td, _)) = m.transport_taps() {
            params.bytes(b"pure delay with launch events");
            params.numbers(&[td]);
        }
        if let Some(line) = m.through {
            params.bytes(b"dispersive RLGC through delay");
            params.numbers(&[line.td, line.mismatch, line.dc]);
        }
        if m.filtered_flight().is_some() {
            params.bytes(b"linear launches before rational nport");
        } else if m.delayed_nport() {
            // Older histories held point samples on both delay planes.
            params.bytes(b"conservative nport waves");
        }
        params.numbers(&m.delays);
        params.numbers(&m.direct);
        params.word(m.modes.len() as u64);
        for mode in &m.modes {
            params.numbers(&[mode.pole.re, mode.pole.im]);
            for z in &mode.residue {
                params.numbers(&[z.re, z.im]);
            }
        }
    }
    pub(crate) fn encode(&self, w: &mut Encoder) {
        let s = &self.state;
        w.flag(self.steady);
        w.float(s.time);
        w.float(s.supplied_energy);
        for z in s.states.iter() {
            w.float(z.re);
            w.float(z.im);
        }
        for v in [
            &s.initial_input,
            &s.initial_output,
            &s.last_input,
            &s.last_output,
        ] {
            w.floats(v);
        }
        s.input.encode(w);
        s.core.encode(w);
        if s.model.delay_window().is_some() || !self.arrivals.is_empty() {
            for launches in [&self.corners, &self.jumps] {
                w.word(launches.len() as u64);
                for &t in launches.iter() {
                    w.float(t);
                }
            }
        }
    }
    pub(crate) fn decode(
        &mut self,
        r: &mut Decoder<'_>,
        time: f64,
        launch_events: bool,
    ) -> Result<()> {
        let ports = self.state.model.ports();
        if !(1..=MAX_PORTS).contains(&ports) {
            return Err(invalid());
        }
        self.clear_cache();
        let s = &mut self.state;
        self.steady = r.flag()?;
        s.time = r.nonnegative()?;
        if s.time != time {
            return Err(invalid());
        }
        // Net supplied energy can be slightly negative. It, both parts of
        // each mode, and all four wave vectors must be finite.
        s.supplied_energy = r.finite()?;
        if s.states.len() > r.0.len() / 16 {
            return Err(invalid());
        }
        s.states = (0..s.states.len())
            .map(|_| Ok(C::new(r.finite()?, r.finite()?)))
            .collect::<Result<_>>()?;
        s.initial_input = r.finite_floats(ports)?;
        s.initial_output = r.finite_floats(ports)?;
        s.last_input = r.finite_floats(ports)?;
        s.last_output = r.finite_floats(ports)?;
        s.input = History::decode(r, s.model.input_width(), time)?;
        if s.model.transport_taps().is_some()
            && time > 0.
            && s.input.read().ends().last() != Some(&time)
        {
            return Err(invalid());
        }
        s.core = History::decode(r, ports, time)?;
        if let Some((td, tail)) = s
            .model
            .delay_window()
            .or_else(|| self.arrivals.last().map(|&d| (d, d)))
        {
            if !launch_events && self.arrivals.is_empty() {
                // Legacy records saved end-left and start-right waves, but no event
                // queues. Rebuild jumps at their exact launches. Retain each
                // in-flight endpoint as a potential continuous corner.
                let mut corners = VecDeque::new();
                let mut jumps = VecDeque::new();
                let mut launch = 0.;
                let mut left = &*s.initial_input;
                let input = s.input.read();
                for k in 0..input.ends().len() {
                    let c = input.cell(k);
                    if launch + td >= time {
                        corners.push_back(launch);
                    }
                    if launch + tail >= time && left != &c.values[ports..] {
                        jumps.push_back(launch);
                    }
                    launch = c.end;
                    left = &c.values[..ports];
                }
                corners.push_back(time);
                if left != &*s.last_input {
                    jumps.push_back(time);
                }
                self.corners = Arc::new(corners);
                self.jumps = Arc::new(jumps);
            } else {
                // Delayed n-ports keep fronts absorbed by the last endpoint.
                let oldest = if self.arrivals.is_empty() {
                    time
                } else {
                    time - super::arrival_roundoff(time)
                };
                for (queue, delay) in [(&mut self.corners, td), (&mut self.jumps, tail)] {
                    let count = r.count(8)?;
                    let mut launches = VecDeque::new();
                    for _ in 0..count {
                        let t = r.nonnegative()?;
                        if !(t <= time && t + delay >= oldest)
                            || launches.back().is_some_and(|&prev| prev >= t)
                        {
                            return Err(invalid());
                        }
                        launches.push_back(t);
                    }
                    *queue = Arc::new(launches);
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn segmented_checkpoint_rebuilds_echo_settings_from_the_active_model() -> Result<()> {
        use crate::{Config, Method, Simulator};
        let circuit = || {
            crate::parse_netlist(
                "V1 a 0 1\nO1 a 0 b 0 lm\n.model lm ltra(r=5 l=250n c=100p g=0 len=0.1)\nR2 b 0 50",
            )
        };
        let config = Config {
            method: Method::BackwardEuler,
            ..Default::default()
        };
        let live = Simulator::new(circuit()?, config.clone(), vec![], true)?;
        let source = &live.circuit.channels[0];
        let line = source.state.model.segmented().unwrap();
        let mut disk = Vec::new();
        live.save_analog(&mut disk)?;
        let portable = live.checkpoint(&[])?;
        for on_disk in [false, true] {
            let mut dest = Simulator::new(circuit()?, config.clone(), vec![], true)?;
            let channel = &mut Arc::make_mut(&mut dest.circuit.channels)[0];
            channel.set_echo_tolerance(
                [1e-4, 1e-12, 1e-6],
                &Config {
                    atol: 0.,
                    ..config.clone()
                },
                false,
            );
            assert!(channel.echo_tol[1] > 0.);
            channel.echo_gain = 0.;
            if on_disk {
                dest.restart_analog(&disk[..])?;
            } else {
                dest.resume(&portable)?;
            }
            let restored = &dest.circuit.channels[0];
            let model = restored.state.model.segmented().unwrap();
            assert_eq!(model.td, line.td);
            assert_eq!(model.taps, line.taps);
            assert_eq!(
                restored.echo_tol.map(f64::to_bits),
                source.echo_tol.map(f64::to_bits)
            );
            assert_eq!(restored.echo_gain.to_bits(), source.echo_gain.to_bits());
        }
        Ok(())
    }

    #[test]
    fn channel_rejects_nonfinite_modes_waves_and_history() -> Result<()> {
        let model = PassiveModel::from_modes(
            vec![1.],
            vec![0.],
            vec![crate::passive::Mode {
                pole: C::new(-2., 0.),
                residue: vec![C::new(0.5, 0.)],
            }],
        )?;
        let mut channel = Channel::new(vec![Node(0)], 1., Arc::new(model));
        channel.state.advance(1., &[-0.5])?;
        channel.state.supplied_energy = -f64::EPSILON;
        assert!(!channel.state.input.read().ends().is_empty());
        let mut saved = Encoder(Vec::new());
        channel.encode(&mut saved);
        let mut restored = channel.clone();
        restored.decode(&mut Decoder(&saved.0), 1., true)?;
        let mut replay = Encoder(Vec::new());
        restored.encode(&mut replay);
        assert_eq!(replay.0, saved.0);

        // After the steady flag every word is a finite number or a count.
        // The same bad bits must also fail the count checks before allocation.
        for offset in (1..saved.0.len()).step_by(8) {
            for value in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
                let mut bytes = saved.0.clone();
                bytes[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
                assert!(
                    channel
                        .clone()
                        .decode(&mut Decoder(&bytes), 1., true)
                        .is_err(),
                    "offset {offset}, value {value}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn history_checkpoint_four_way_zero_ulp() -> Result<()> {
        super::super::tests::four_way(|i, baseline| {
            let width = i % 16 + 1;
            let mut deque: VecDeque<(f64, Vec<f64>, Vec<f64>)> = VecDeque::new();
            let mut history = History::new(width);
            let mut bits = Vec::new();
            let mut start = 0.;
            for k in 1..=80 {
                let end = start + ((k + i) % 5 + 1) as f64 / 13.;
                let values: Vec<f64> = (0..width)
                    .map(|j| match (k + j) % 7 {
                        0 => -0.,
                        1 => 0.,
                        2 => f64::from_bits(1),
                        _ => (j as f64 - k as f64) / 9.,
                    })
                    .collect();
                let cutoff = end - 1.25;
                if baseline {
                    let integral = values
                        .iter()
                        .enumerate()
                        .map(|(j, &v)| deque.back().map_or(0., |c| c.2[j]) + (end - start) * v)
                        .collect();
                    deque.push_back((end, values, integral));
                    while deque.front().is_some_and(|c| c.0 < cutoff) {
                        deque.pop_front();
                    }
                    // The original little-endian word layout, including both lengths.
                    bits.push(deque.len() as u64);
                    for (t, v, integral) in &deque {
                        bits.push(t.to_bits());
                        for row in [v, integral] {
                            bits.push(row.len() as u64);
                            bits.extend(row.iter().map(|x| x.to_bits()));
                        }
                    }
                } else {
                    history.push(start, end, &values)?;
                    history.prune(cutoff);
                    let mut w = Encoder(Vec::new());
                    history.encode(&mut w);
                    bits.extend(
                        w.0.as_chunks::<8>()
                            .0
                            .iter()
                            .copied()
                            .map(u64::from_le_bytes),
                    );
                    if k % 23 == 0 {
                        let mut r = Decoder(&w.0);
                        history = History::decode(&mut r, width, end)?;
                        assert!(r.0.is_empty());
                    }
                }
                start = end;
            }
            Ok(bits)
        })
    }

    #[test]
    fn history_rejects_truncation_bad_lengths_and_excess_ports() -> Result<()> {
        let mut w = Encoder(Vec::new());
        w.word(1);
        w.float(1.);
        w.floats(&[-0., 2.]);
        // Do not recompute or normalize saved integrals.
        w.floats(&[-0., f64::from_bits(1)]);
        for len in 0..w.0.len() {
            assert!(History::decode(&mut Decoder(&w.0[..len]), 2, 1.).is_err());
        }
        for (offset, bad) in [
            (0, 2),
            (0, u64::MAX),
            (16, 1),
            (16, 3),
            (40, 0),
            (40, u64::MAX),
        ] {
            let mut bytes = w.0.clone();
            bytes[offset..offset + 8].copy_from_slice(&bad.to_le_bytes());
            assert!(History::decode(&mut Decoder(&bytes), 2, 1.).is_err());
        }
        for width in [0, MAX_PORTS + 1, usize::MAX] {
            assert!(History::decode(&mut Decoder(&[0; 8]), width, 0.).is_err());
        }
        assert!(FlatLog::with_capacity(16, usize::MAX).is_none());
        assert!(History::new(MAX_PORTS + 1)
            .push(0., 1., &[0.; MAX_PORTS + 1])
            .is_err());
        assert!(History::new(2).push(0., 1., &[0.]).is_err());
        let log = History::decode(&mut Decoder(&w.0), 2, 1.)?;
        let mut saved = Encoder(Vec::new());
        log.encode(&mut saved);
        assert_eq!(saved.0, w.0);
        Ok(())
    }

    #[test]
    fn snapshot_encodes_only_its_own_live_rows() -> Result<()> {
        let mut h = History::new(1);
        for i in 0..5 {
            let t = f64::from(i);
            h.push(t, t + 1., &[t])?;
        }
        h.prune(3.);
        let mut branch = h.clone();
        let mut saved = Encoder(Vec::new());
        branch.encode(&mut saved);
        h.push(5., 6., &[7.])?;
        assert!(Arc::ptr_eq(&branch.log, &h.log));
        for i in 6..17 {
            h.push(f64::from(i), f64::from(i + 1), &[0.])?;
        }
        h.prune(17.);
        h.push(17., 18., &[8.])?;
        assert!(!Arc::ptr_eq(&branch.log, &h.log));
        let mut replay = Encoder(Vec::new());
        branch.encode(&mut replay);
        assert_eq!(saved.0, replay.0);
        branch.push(5., 6., &[-7.])?;
        assert_eq!(branch.read().cell(3).integral[0], 3.);
        assert_eq!(h.read().cell(1).integral[0], 25.);
        Ok(())
    }

    #[test]
    fn legacy_retry_restores_unreplaced_channels_and_discards_trial_state() -> Result<()> {
        let model = |gain| PassiveModel::from_modes(vec![0.], vec![gain], vec![]).map(Arc::new);
        let original = model(0.25)?;
        let mut channel = Channel::new(vec![Node(0)], 1., original.clone());
        // A failed candidate may have a different realization and queues.
        channel.state = WaveState::new(model(0.75)?);
        channel.state.time = 1.;
        Arc::make_mut(&mut channel.jumps).push_back(1.);
        channel.use_legacy_model(LegacyLines::Segmented, false)?;
        assert!(Arc::ptr_eq(&channel.state.model, &original));
        assert_eq!(channel.state.time, 0.);
        assert!(channel.jumps.is_empty());
        assert!(!channel.steady);
        Ok(())
    }
}
