use super::*;
use crate::passive::LegacyLines;
use crate::{
    disk_io::{invalid, Decoder, Encoder},
    fingerprint::Digest,
};

impl History {
    fn encode(&self, w: &mut Encoder) {
        w.word(self.cells.len() as u64);
        for c in self.cells.iter() {
            w.float(c.end);
            w.floats(&c.values);
            w.floats(&c.integral);
        }
    }
    fn decode(r: &mut Decoder<'_>, ports: usize, time: f64) -> Result<Self> {
        let count = r.size()?;
        let mut cells = VecDeque::new();
        let mut last = 0.;
        for _ in 0..count {
            let end = r.float()?;
            if !(end > last && end <= time) {
                return Err(invalid());
            }
            last = end;
            cells.push_back(Arc::new(Cell {
                end,
                values: r.floats(ports)?.to_vec(),
                integral: r.floats(ports)?.to_vec(),
            }));
        }
        Ok(Self {
            cells: Arc::new(cells),
        })
    }
}
impl Channel {
    pub(crate) fn use_legacy_model(&mut self, version: LegacyLines, dc: bool) -> Result<()> {
        // HalfDelay modifies the source-band-refined baseline. The older
        // schemes always start from the as-built model, even when there is
        // no replacement for this channel in the requested version.
        if version != LegacyLines::HalfDelay {
            self.reset(dc);
        }
        if let Some(model) = self.original_model.legacy_model(version)? {
            self.state = WaveState::new(Arc::new(model));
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
        if s.model.delay_window().is_some() {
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
        let s = &mut self.state;
        self.steady = r.flag()?;
        s.time = r.float()?;
        if s.time != time {
            return Err(invalid());
        }
        s.supplied_energy = r.float()?;
        s.states = (0..s.states.len())
            .map(|_| Ok(C::new(r.float()?, r.float()?)))
            .collect::<Result<_>>()?;
        let ports = s.model.ports();
        s.initial_input = r.floats(ports)?;
        s.initial_output = r.floats(ports)?;
        s.last_input = r.floats(ports)?;
        s.last_output = r.floats(ports)?;
        let input_width = if s.model.transport_taps().is_some() {
            2 * ports
        } else {
            ports
        };
        s.input = History::decode(r, input_width, time)?;
        if s.model.transport_taps().is_some()
            && time > 0.
            && !s.input.cells.back().is_some_and(|c| c.end == time)
        {
            return Err(invalid());
        }
        s.core = History::decode(r, ports, time)?;
        if let Some((td, tail)) = s.model.delay_window() {
            if !launch_events {
                // ecc83ce saved end-left and start-right waves, but no event
                // queues. Rebuild jumps at their exact launches. Retain each
                // in-flight endpoint as a potential continuous corner.
                let mut corners = VecDeque::new();
                let mut jumps = VecDeque::new();
                let mut launch = 0.;
                let mut left = &*s.initial_input;
                for c in &*s.input.cells {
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
                for (queue, delay) in [(&mut self.corners, td), (&mut self.jumps, tail)] {
                    let count = r.size()?;
                    if count > r.0.len() / 8 {
                        return Err(invalid());
                    }
                    let mut launches = VecDeque::new();
                    for _ in 0..count {
                        let t = r.float()?;
                        if !(t >= 0. && t <= time && t + delay >= time)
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
        self.cache = Default::default();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
