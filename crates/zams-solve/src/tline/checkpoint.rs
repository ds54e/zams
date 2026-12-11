//! TLINHST1 stores counted lines followed, when present, by counted delay taps.
//! Each record has TD, counted endpoints (time, two left and two right values)
//! and counted arrival times. Scalar taps use the first value of each pair.
use super::*;
use crate::disk_io::{invalid, Decoder, Encoder};

impl<T> From<Vec<T>> for Window<T> {
    fn from(live: Vec<T>) -> Self {
        Self {
            range: 0..live.len(),
            log: Arc::new(Mutex::new(live)),
        }
    }
}

impl LineHistory {
    fn encode(&self, w: &mut Encoder) -> Result<()> {
        let last = self.last.as_ref().ok_or_else(invalid)?;
        self.samples.read(|samples| {
            w.word(samples.len() as u64 + 1);
            for p in samples.iter().chain([last]) {
                for v in [p.time, p.left[0], p.left[1], p.right[0], p.right[1]] {
                    w.float(v);
                }
            }
        });
        self.breaks.read(|b| w.floats(b));
        Ok(())
    }

    fn decode(r: &mut Decoder<'_>, time: f64, td: f64) -> Result<Self> {
        let count = r.size()?;
        if count == 0 || count > r.0.len() / 40 {
            return Err(invalid());
        }
        let mut samples = Vec::with_capacity(count);
        let mut previous = -1.;
        for _ in 0..count {
            let t = r.float()?;
            let left = [r.float()?, r.float()?];
            let right = [r.float()?, r.float()?];
            if !(t.is_finite() && t >= 0. && t > previous && t <= time)
                || !left.into_iter().chain(right).all(f64::is_finite)
            {
                return Err(invalid());
            }
            samples.push(Endpoint {
                time: t,
                left,
                right,
            });
            previous = t;
        }
        // Keep the endpoint bracketing time - TD (or the initial endpoint
        // during startup). Compare arrivals with the same rounding as incoming().
        let first = samples[0].time;
        if previous != time
            || (first != 0. && first + td > time)
            || samples.get(1).is_some_and(|p| p.time + td < time)
        {
            return Err(invalid());
        }
        let count = r.size()?;
        if count > samples.len() || count > r.0.len() / 8 {
            return Err(invalid());
        }
        let mut breaks = Vec::with_capacity(count);
        let mut launches = samples.iter();
        for _ in 0..count {
            let t = r.float()?;
            if !(t.is_finite() && t >= time && t <= time + td)
                || breaks.last().is_some_and(|&prev| prev >= t)
            {
                return Err(invalid());
            }
            if !launches.any(|p| p.time + td == t) {
                return Err(invalid());
            }
            breaks.push(t);
        }
        for p in &samples {
            let arrival = p.time + td;
            if p.left != p.right
                && arrival > time
                && breaks.binary_search_by(|t| t.total_cmp(&arrival)).is_err()
            {
                return Err(invalid());
            }
        }
        Ok(Self {
            last: samples.pop(),
            samples: samples.into(),
            breaks: breaks.into(),
        })
    }
}

impl Circuit {
    pub(crate) fn encode_line_history(&self, w: &mut Encoder) -> Result<()> {
        let (lines, taps) = self.line_history.split_at(self.core.tlines.len());
        w.word(lines.len() as u64);
        for (line, history) in self.core.tlines.iter().zip(lines) {
            w.float(line.spec.td);
            history.encode(w)?;
        }
        // No extension, including a zero count, in legacy TLINHST1 images.
        if !self.core.delay_taps.is_empty() {
            w.word(taps.len() as u64);
            for (tap, history) in self.core.delay_taps.iter().zip(taps) {
                w.float(tap.td);
                history.encode(w)?;
            }
        }
        Ok(())
    }

    pub(crate) fn decode_line_history(&mut self, r: &mut Decoder<'_>, time: f64) -> Result<()> {
        let mut histories = Vec::with_capacity(self.line_history.len());
        let mut group = |delays: &mut dyn ExactSizeIterator<Item = f64>| -> Result<()> {
            if r.size()? != delays.len() {
                return Err(invalid());
            }
            for td in delays {
                if r.float()?.to_bits() != td.to_bits() {
                    return Err(invalid());
                }
                histories.push(LineHistory::decode(r, time, td)?);
            }
            Ok(())
        };
        group(&mut self.core.tlines.iter().map(|line| line.spec.td))?;
        if !self.core.delay_taps.is_empty() {
            group(&mut self.core.delay_taps.iter().map(|tap| tap.td))?;
        }
        self.line_history = histories.into();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn restore_requires_queued_arrival_for_past_wave_jump() -> Result<()> {
        let td = 2.;
        let mut history = LineHistory::default();
        for (time, wave) in [(0., 0.), (0.25, 0.), (0.25, 1.), (1., 1.)] {
            history.accept(time, [wave, 0.], td, [0.; 3], Corners::default());
        }
        let decode = |h: &LineHistory| {
            let mut bytes = Encoder(vec![]);
            h.encode(&mut bytes)?;
            LineHistory::decode(&mut Decoder(&bytes.0), 1., td)
        };
        assert_eq!(decode(&history)?.next_break(1.), Some(2.25));
        // A queued arrival for a different valid launch cannot cover the jump.
        history.breaks = vec![3.].into();
        assert!(decode(&history).is_err());
        Ok(())
    }
}
