//! Event-driven type-II clock recovery. Times internal to the loop are in nominal UIs.
use super::{bathtub, interpolate, number, Clock, Eye, Flags, Fold, Opening, Result};

// Allow the oscillator to wander by ±1000 ppm while coasting between edges.
const COAST_TOLERANCE: f64 = 1e-3;
// Clamp the fitted period offset to ±5% of the nominal UI. Long runs
// between early edges can still cause a cycle slip before the fit settles.
const CAPTURE_RANGE: f64 = 0.05;
const HOLDOVER: f64 = 0.5 / COAST_TOLERANCE;
pub(super) const MIN_TRANSITIONS: u64 = 64;

fn ambiguous_cycles(predicted: f64, m: f64) -> bool {
    // Each perturbed count differs from m by at most
    // (|predicted - m| + |m| * tolerance) / (1 - tolerance).
    // Leave ample rounding margin below 0.5 * 0.999. Near a half-cycle
    // the original divisions and round-to-nearest decisions are authoritative.
    if (predicted - m).abs() + m.abs() * COAST_TOLERANCE < 0.49 {
        return false;
    }
    (predicted / (1. + COAST_TOLERANCE)).round() != (predicted / (1. - COAST_TOLERANCE)).round()
}

impl Fold {
    fn elapsed(self, from: Fold, ui: f64) -> f64 {
        (self.edge - from.edge) as f64 + (self.tie - from.tie) / ui
    }
}

#[derive(Clone, Copy)]
struct Loop {
    omega: f64, // natural angular frequency per nominal UI
    damping: f64,
    lock_ui: u64,
}

// Fit time versus unwrapped bit index during acquisition. Regress only the
// departure from nominal to retain small frequency offsets across long CIDs.
struct Acquisition {
    first: Fold,
    bits: u64,
    count: f64,
    mean_bit: f64,
    mean_offset: f64,
    sxx: f64,
    sxy: f64,
    syy: f64,
}

impl Acquisition {
    fn new(first: Fold) -> Self {
        Self {
            first,
            bits: 0,
            count: 1.,
            mean_bit: 0.,
            mean_offset: 0.,
            sxx: 0.,
            sxy: 0.,
            syy: 0.,
        }
    }

    fn observe(&mut self, edge: Fold, ui: f64) -> (f64, f64) {
        self.count += 1.;
        let k = self.bits as f64;
        let y = (edge.edge - self.first.edge - self.bits as i64) as f64
            + (edge.tie - self.first.tie) / ui;
        let dx = k - self.mean_bit;
        let dy = y - self.mean_offset;
        self.mean_bit += dx / self.count;
        self.mean_offset += dy / self.count;
        self.sxx += dx * (k - self.mean_bit);
        self.sxy += dx * (y - self.mean_offset);
        self.syy += dy * (y - self.mean_offset);
        // A few jittered edges can look like a steady drift and cause a
        // cycle slip on the next long run. Require eight edges and a trend
        // explaining most of the variance before widening the capture range.
        let slope = self.sxy / self.sxx;
        let explained = slope * self.sxy;
        let limit = if self.count >= 8. && explained > self.syy - explained {
            CAPTURE_RANGE
        } else {
            COAST_TOLERANCE
        };
        let drift = slope.clamp(-limit, limit);
        (
            1. + drift,
            y - self.mean_offset - drift * (k - self.mean_bit),
        )
    }
}

struct Track {
    last: Fold,
    period: f64,
    period_clock: Clock,
    post: f64, // observed minus corrected phase at last transition
    acquisition: Option<Acquisition>,
    first_interval: bool,
    last_error: Option<f64>, // pre-update residual if the last arrival was measured
    residual_range: (f64, f64), // locked phase errors in recovered UIs
}

impl Track {
    fn start(first: Fold, acquire: bool) -> Self {
        Self {
            last: first,
            period: 1.,
            period_clock: Clock::new(1., 0.),
            post: 0.,
            first_interval: true,
            last_error: None,
            residual_range: (0., 0.),
            acquisition: acquire.then(|| Acquisition::new(first)),
        }
    }

    fn set_period(&mut self, period: f64) {
        self.period = period;
        self.period_clock = Clock::new(period, 0.);
    }

    // Sample the rails only while this clock can coast. A crossing can
    // change the sampling phase inside a PWL segment, so split there.
    fn rails(
        &self,
        opening: &mut Opening,
        ui: f64,
        a: Fold,
        b: Fold,
        x: f64,
        y: f64,
    ) -> Result<()> {
        if self.acquisition.is_some() {
            return Ok(());
        }
        let limit = HOLDOVER * self.period;
        // With positive ui, a tie difference >= -ui contributes at least
        // -1 to elapsed. Only skip when even this lower bound is too late.
        if (a.edge - self.last.edge) as f64 - 1. + self.post > limit && a.tie - self.last.tie >= -ui
        {
            return Ok(());
        }
        let left = a.elapsed(self.last, ui) + self.post;
        let right = b.elapsed(self.last, ui) + self.post;
        let end = right.min(limit);
        if left > end {
            return Ok(());
        }
        let fa = self.period_clock.fold(left)?;
        let fb = self.period_clock.fold(end)?;
        let v = if right > end {
            interpolate(x, y, (end - left) / (right - left))
        } else {
            y
        };
        opening.center_rails(self.period, fa, fb, end - left, x, v);
        if left < end && x == opening.threshold && y == opening.threshold {
            opening.occupy(fa.tie * ui);
            opening.occupy(fb.tie * ui);
        }
        Ok(())
    }
}

pub(super) struct Timing {
    pll: Option<Loop>,
    pending: Opening, // rails since the last validated transition
    track: Option<Track>,
    fixed_edge: Option<i64>,
    repeat_crossings: u64,
    target: Option<f64>,
    ties: Vec<f64>,
    transitions: u64,
    intervals: u64,
    bits: u128,
    period_sum: f64,
    segments: u64,
    losses: u64,
}

impl Timing {
    pub(super) fn new(flags: &Flags, ui: f64, threshold: f64) -> Result<Option<Self>> {
        let value = |key: &str| flags.get(key).map(|s| number(key, s)).transpose();
        let target = value("--target-ber")?;
        if target.is_some_and(|p| p <= 0. || p >= 0.5) {
            return Err("--target-ber must be between 0 and 0.5 (exclusive)".into());
        }
        let pll = match flags.get("--cdr").map(String::as_str) {
            Some("pll") => {
                let bw = value("--cdr-bw")?.map_or(0.01, |hz| hz * ui);
                let damping = value("--cdr-damping")?.unwrap_or(std::f64::consts::FRAC_1_SQRT_2);
                let lock_ui = flags
                    .get("--cdr-lock-ui")
                    .map(|s| crate::integer(s))
                    .transpose()?
                    .unwrap_or(128);
                // Continuous closed-loop phase transfer H(s) = (2*z*s+1)/(s²+2*z*s+1)
                // with s normalized by the natural frequency. Set its -3 dB point.
                let a = 1. + 2. * damping * damping;
                let omega = std::f64::consts::TAU * bw / (a + a.hypot(1.)).sqrt();
                if !(0. < bw && bw < 0.5 && damping > 0. && omega > 0.) {
                    return Err("PLL requires positive damping and 0 < bandwidth < 0.5/UI".into());
                }
                Some(Loop {
                    omega,
                    damping,
                    lock_ui,
                })
            }
            Some(_) => return Err("--cdr requires pll".into()),
            None if flags.keys().any(|key| key.starts_with("--cdr-")) => {
                return Err("CDR loop options require --cdr pll".into());
            }
            None => None,
        };
        if pll.is_none() && target.is_none() {
            return Ok(None);
        }
        Ok(Some(Self {
            pll,
            pending: Opening::new(threshold),
            target,
            track: None,
            fixed_edge: None,
            repeat_crossings: 0,
            ties: Vec::new(),
            transitions: 0,
            intervals: 0,
            bits: 0,
            period_sum: 0.,
            segments: 0,
            losses: 0,
        }))
    }

    pub(super) fn reset(&mut self) {
        self.track = None;
        self.fixed_edge = None;
        self.pending = Opening::new(self.pending.threshold);
    }

    fn record(&mut self, tie: f64) {
        if self.target.is_some() {
            self.ties.push(tie);
        }
        self.transitions += 1;
    }

    fn interval(&mut self, m: u64, period: f64) {
        self.intervals += 1;
        self.bits += u128::from(m);
        self.period_sum += m as f64 * period;
    }

    fn advance(&mut self, pll: Loop, eye: &mut Eye, c: Fold) {
        let ui = eye.clock.ui;
        let Some(track) = &mut self.track else {
            self.track = Some(Track::start(c, pll.lock_ui != 0));
            self.segments += u64::from(pll.lock_ui == 0);
            return;
        };
        let elapsed = c.elapsed(track.last, ui);
        let mut post = track.post;
        let mut ambiguous = false;
        if track.first_interval {
            // A phase adjustment cannot recover an unknown coast count.
            let raw = elapsed / track.period;
            ambiguous = ambiguous_cycles(raw, raw.round());
            // The first crossing can be on an extreme of the jitter. If
            // centering between it and the nominal phase changes the nearest
            // cycle, use the nominal edge to disambiguate this first interval.
            let nominal = track.last.tie / ui;
            if (elapsed + 0.5 * nominal).round() != elapsed.round() {
                post = nominal;
            }
        }
        let predicted = (elapsed + post) / track.period;
        let m = predicted.round();
        // A cycle count must be unique throughout the holdover tolerance.
        ambiguous |= ambiguous_cycles(predicted, m);
        // An unambiguous repeat on the same recovered edge still bounds
        // the eye. Keep its displacement from the pre-update crossing
        // without steering the loop or consuming an acquisition interval.
        if m == 0. && !ambiguous && elapsed < 0.5 * track.period {
            if let Some(error) = track.last_error {
                eye.arrival((error + elapsed) * ui);
                self.repeat_crossings += 1;
            }
            return;
        }
        track.first_interval = false;
        let offset = ((c.edge - track.last.edge) as f64 - m) + (c.tie - track.last.tie) / ui;
        let error = (-m).mul_add(track.period - 1., offset) + post;
        // Check for phase wrap relative to the center of the observed jitter.
        // Using the last crossing as the reference would declare a slip when
        // jitter moves directly between -0.3 and +0.3 recovered UIs.
        let (low, high) = track.residual_range;
        let wrapped = track.acquisition.is_none() && m != (predicted - low.midpoint(high)).round();
        if m < 1. || ambiguous || wrapped {
            self.pending = Opening::new(self.pending.threshold);
            self.losses += u64::from(track.acquisition.is_none());
            *track = Track::start(c, pll.lock_ui != 0);
            self.segments += u64::from(pll.lock_ui == 0);
            return;
        }
        track.last = c;
        let period = track.period;
        // Bootstrap over one natural loop time. A straight line through a
        // longer acquisition lags a modulated clock. Let the PLL settle for
        // the remaining UIs without counting them as locked measurements.
        let seed = track.acquisition.as_mut().and_then(|fit| {
            let fitting = fit.bits as f64 * pll.omega < 1.;
            fit.bits += m as u64;
            fitting.then(|| fit.observe(c, ui))
        });
        // Backward-Euler type-II loop gains for the actual interval m*T.
        let (next, post) = seed.unwrap_or_else(|| {
            let h = pll.omega * m * period;
            let kp = 2. * pll.damping * h;
            let ki = h * h;
            let divisor = 1. + kp + ki;
            (period + (ki / divisor) * error / m, error / divisor)
        });
        track.post = post;
        track.set_period(next);
        if let Some(fit) = &track.acquisition {
            if fit.bits >= pll.lock_ui {
                self.segments += 1;
                track.acquisition = None;
            }
            return;
        }

        track.last_error = Some(error);
        let phase_error = error / period;
        track.residual_range = (low.min(phase_error), high.max(phase_error));
        eye.opening.include(&self.pending);
        self.pending = Opening::new(self.pending.threshold);
        eye.arrival(error * ui);
        self.record(error);
        self.interval(m as u64, period);
    }

    pub(super) fn segment(
        &mut self,
        eye: &mut Eye,
        a: Fold,
        b: Fold,
        x: f64,
        y: f64,
        c: Option<Fold>,
    ) -> Result<bool> {
        let Some(pll) = self.pll else {
            if let Some(c) = c {
                if let Some(last) = self.fixed_edge.replace(c.edge) {
                    if c.edge == last {
                        // Keep every crossing in the raw eye, but only the
                        // first per fixed edge in the NRZ transition model.
                        self.repeat_crossings += 1;
                        return Ok(false);
                    }
                    self.interval((c.edge - last).try_into()?, 1.);
                }
                self.record(c.tie / eye.clock.ui);
            }
            return Ok(false);
        };

        let ui = eye.clock.ui;
        let threshold = eye.opening.threshold;
        if let Some(track) = &self.track {
            let (end, value) = c.map_or((b, y), |c| (c, threshold));
            // A real plateau extends the preceding arrival, even if it is
            // the last locked transition of this run. Keep other rail data
            // pending until the next crossing validates the interval.
            let opening = if track.last_error.is_some() && x == threshold && y == threshold {
                &mut eye.opening
            } else {
                &mut self.pending
            };
            track.rails(opening, ui, a, end, x, value)?;
        }
        if let Some(c) = c {
            self.advance(pll, eye, c);
            // At an exact threshold sample the incoming chord owns the
            // arrival. There is no outgoing piece at the updated phase.
            if y != threshold {
                self.track
                    .as_ref()
                    .unwrap()
                    .rails(&mut self.pending, ui, c, b, threshold, y)?;
            }
        }
        Ok(true)
    }

    pub(super) fn report(mut self, ui: f64, eye: &Eye) -> Result<(f64, String)> {
        if self.transitions < MIN_TRANSITIONS || self.bits == 0 {
            return Err(format!(
                "need at least 64 locked transitions with measured UI intervals (found {})",
                self.transitions
            )
            .into());
        }
        let period = self.period_sum / self.bits as f64;
        let ui_hat = period * ui;
        if !ui_hat.is_finite() || ui_hat <= 0. {
            return Err("recovered period exceeds clock resolution".into());
        }
        let rho = self.intervals as f64 / self.bits as f64;
        let mut fields = format!(
            ",\"ui_hat\":{ui_hat},\"rho_t\":{rho},\"locked_transitions\":{}",
            self.transitions
        );
        if self.pll.is_some() {
            fields += &format!(
                ",\"cdr\":\"pll\",\"lock_segments\":{},\"lock_losses\":{}",
                self.segments, self.losses
            );
        }
        if self.pll.is_none() || self.repeat_crossings > 0 {
            fields += &format!(",\"repeat_crossings\":{}", self.repeat_crossings);
        }
        if let Some(target) = self.target {
            let (dj, rj) = bathtub::fit(&mut self.ties);
            let (tj, width) = bathtub::opening(dj, rj, period, rho, target)?;
            let [dj, rj, tj, width] = [dj, rj, tj, width].map(|v| v * ui);
            if ![dj, rj, tj, width].iter().all(|v| v.is_finite()) {
                return Err("BER eye width or jitter exceeds the finite time range".into());
            }
            // The fitted tails use one transition per bit. The measured
            // envelope also includes ringing and time spent at threshold.
            let observed = eye.width(ui_hat);
            let tj = tj.max(eye.jitter_pp()).max(ui_hat - observed);
            let width = width.min(observed).min(ui_hat - tj);
            fields += &format!(",\"target_ber\":{target},\"dj_pp\":{dj},\"rj_rms\":{rj},\"tj_at_ber\":{tj},\"eye_width_at_ber\":{width}");
        }
        Ok((ui_hat, fields))
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::tests::four_way;
    use super::*;

    #[test]
    fn acquisition_bounds_both_signs_of_apparent_period_drift() {
        for sign in [-1., 1.] {
            let mut fit = Acquisition::new(Fold { edge: 0, tie: 0. });
            for k in 1..=8 {
                fit.bits += 1;
                let edge = Fold {
                    edge: k,
                    tie: sign * k as f64 * 0.06,
                };
                let (period, _) = fit.observe(edge, 1.);
                let limit = if k < 7 { COAST_TOLERANCE } else { 0.05 };
                assert_eq!(period, 1. + sign * limit);
            }
        }
    }

    #[test]
    fn first_interval_ambiguity_survives_nominal_phase_compensation() {
        for lock in [0, 8] {
            let flags = Flags::from([
                ("--cdr".into(), "pll".into()),
                ("--cdr-lock-ui".into(), lock.to_string()),
                ("--target-ber".into(), "1e-6".into()),
            ]);
            let mut timing = Timing::new(&flags, 1., 0.).unwrap().unwrap();
            let mut eye = Eye::new(Clock::new(1., 0.), 0.);
            let pll = timing.pll.unwrap();
            timing.advance(
                pll,
                &mut eye,
                Fold {
                    edge: 0,
                    tie: -0.25,
                },
            );
            timing.pending.center(-0.5);
            // Raw 10.5 UIs would become an apparently unique 10.25.
            timing.advance(
                pll,
                &mut eye,
                Fold {
                    edge: 10,
                    tie: 0.25,
                },
            );
            let track = timing.track.as_ref().unwrap();
            assert!(track.first_interval);
            assert_eq!(track.last.edge, 10);
            assert_eq!(timing.losses, u64::from(lock == 0));
            assert_eq!(timing.segments, if lock == 0 { 2 } else { 0 });
            assert_eq!(
                (timing.intervals, timing.bits, timing.transitions),
                (0, 0, 0)
            );
            assert_eq!(eye.arrivals, 0);
            assert!(timing.ties.is_empty());
            assert_eq!(timing.pending.low, f64::NEG_INFINITY);
            assert_eq!(eye.opening.low, f64::NEG_INFINITY);
        }
    }

    #[test]
    fn holdover_matches_baseline_at_rounding_boundaries() {
        for k in -502..=502 {
            let half = f64::from(k) + 0.5;
            for value in [
                f64::from(k),
                half,
                half * (1. + COAST_TOLERANCE),
                half * (1. - COAST_TOLERANCE),
            ] {
                for predicted in [value.next_down(), value, value.next_up()] {
                    let baseline = (predicted / (1. + COAST_TOLERANCE)).round()
                        != (predicted / (1. - COAST_TOLERANCE)).round();
                    assert_eq!(
                        ambiguous_cycles(predicted, predicted.round()),
                        baseline,
                        "{predicted:?}"
                    );
                }
            }
        }
    }

    // Original rail sampling with both elapsed divisions and a fresh clock.
    fn baseline_rails(
        track: &Track,
        opening: &mut Opening,
        ui: f64,
        a: Fold,
        b: Fold,
        x: f64,
        y: f64,
    ) -> Result<()> {
        if track.acquisition.is_some() {
            return Ok(());
        }
        let left = a.elapsed(track.last, ui) + track.post;
        let right = b.elapsed(track.last, ui) + track.post;
        let end = right.min(HOLDOVER * track.period);
        if left > end {
            return Ok(());
        }
        let clock = Clock::new(track.period, 0.);
        let fa = clock.fold(left)?;
        let fb = clock.fold(end)?;
        let v = if right > end {
            interpolate(x, y, (end - left) / (right - left))
        } else {
            y
        };
        opening.center_rails(track.period, fa, fb, end - left, x, v);
        if left < end && x == opening.threshold && y == opening.threshold {
            opening.occupy(fa.tie * ui);
            opening.occupy(fb.tie * ui);
        }
        Ok(())
    }

    #[test]
    fn four_way_period_clock_and_rails_bits() {
        four_way(|case, baseline| {
            let ui = [1., 0.1, 97e-12, 1e-310, 1e290][case % 5];
            let lock = [0, 1, 4, 8][case / 5];
            let flags = Flags::from([
                ("--cdr".into(), "pll".into()),
                ("--cdr-lock-ui".into(), lock.to_string()),
            ]);
            let mut timing = Timing::new(&flags, ui, 0.).unwrap().unwrap();
            let mut eye = Eye::new(Clock::new(ui, 0.), 0.);
            let mut results = Vec::new();
            let rails = if baseline {
                baseline_rails
            } else {
                Track::rails
            };
            for i in 0..32 {
                // Vary the fitted and locked periods, then force loss and reacquisition.
                let edge = i + if i < 16 { 0 } else { 600 };
                let tie = ui * (i as f64 * 0.00017 + [0., 0.013, -0.021][i as usize % 3]);
                timing.advance(timing.pll.unwrap(), &mut eye, Fold { edge, tie });
                let track = timing.track.as_ref().unwrap();
                let fresh = Clock::new(track.period, 0.);
                let clock = if baseline {
                    &fresh
                } else {
                    &track.period_clock
                };
                results.push([clock.ui, clock.phase, clock.scale, track.post].map(f64::to_bits));

                // An ordinary ramp, a clipped ramp and plateaus on either side
                // of the last sample allowed while coasting.
                let limit = HOLDOVER * track.period - track.post;
                for (start, x, y) in [
                    (0., -1., 0.8),
                    (limit - 0.75, 0.7, -1.),
                    (limit.next_down(), 0., 0.),
                    (limit, 0., 0.),
                    (limit.next_up(), 0., 0.),
                    (limit + 3., 0., 0.),
                ] {
                    let a = Fold {
                        edge: edge + start.round() as i64,
                        tie: tie + (start - start.round()) * ui,
                    };
                    let b = Fold {
                        edge: a.edge + 2,
                        tie: a.tie,
                    };
                    let mut o = Opening::new(0.);
                    rails(track, &mut o, ui, a, b, x, y).unwrap();
                    results.push([o.low, o.high, o.occupied.0, o.occupied.1].map(f64::to_bits));
                }
            }
            assert_eq!(timing.losses, 1);
            results
        });
    }
}
