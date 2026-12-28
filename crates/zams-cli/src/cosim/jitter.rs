//! Passive threshold crossings on the committed analog trajectory.
use super::{checkpoint, islands, AnalogSolverBridge, Node, PhysTime, Result, SvTick, Tick};
use crate::probe_core::voltage_difference;
use std::io::Read;
use zams_solve::{CommittedSegment, Quadratic, GROUND};

// Independent binary64 interpolations can place the same physical root
// a few ULPs apart in 64.64 time. Compare in fixed point so large epochs
// never round distinct ticks together. Keep the original times for jitter.
pub(super) fn coincident(a: PhysTime, b: PhysTime) -> bool {
    let tolerance = a.0.max(b.0) >> (f64::MANTISSA_DIGITS - 3);
    a.0.abs_diff(b.0) <= tolerance.min(zams_api::ONE_TICK / 1024)
}

pub(super) struct Request {
    pub node: String,
    pub reference: Option<String>,
    pub threshold: f64,
    pub rising: bool,
    pub period: f64,
    pub start_ps: f64,
    pub stop_ps: Option<f64>,
}

const METRICS: [&str; 3] = ["period", "c2c", "tie"];
const FIELDS: [&str; 5] = [
    "rms_s",
    "sigma_s",
    "sigma_floor_s",
    "sigma_excess_s",
    "unresolved",
];

pub(super) fn labels() -> impl Iterator<Item = String> {
    ["jitter_edges", "jitter_floor_edges", "jitter_period_ref_s"]
        .into_iter()
        .map(String::from)
        .chain(
            METRICS
                .into_iter()
                .flat_map(|m| FIELDS.map(|f| format!("jitter_{m}_{f}"))),
        )
}

#[derive(Debug, PartialEq, Default, Clone, Copy)]
struct Moments {
    mean: f64,
    m2: f64,
}

impl Moments {
    fn push(&mut self, x: f64, n: u64) {
        let delta = x - self.mean;
        self.mean += delta / n as f64;
        self.m2 += delta * (x - self.mean);
    }
    fn sigma(&self, n: u64) -> f64 {
        (self.m2 / n as f64).sqrt()
    }
}

#[derive(Debug, PartialEq, Default)]
pub(super) struct Statistics {
    count: u64,
    first: PhysTime,
    last: PhysTime,
    previous_period: f64,
    period: f64,
    moments: [Moments; 3],
}

impl Statistics {
    fn edge(&mut self, at: PhysTime, quantum: Tick) {
        let k = self.count;
        if k == 0 {
            self.first = at;
        } else {
            let period = at.diff_sec(self.last, quantum.seconds());
            self.moments[0].push(period - self.period, k);
            if k >= 2 {
                self.moments[1].push(period - self.previous_period, k - 1);
            }
            self.previous_period = period;
        }
        let elapsed = at.diff_sec(self.first, quantum.seconds());
        self.moments[2].push(self.period.mul_add(-(k as f64), elapsed), k + 1);
        self.count += 1;
        self.last = at;
    }

    pub fn report(&self, quiet: &Self) -> impl Iterator<Item = (String, Option<f64>)> {
        let mut values = vec![
            Some(self.count as f64),
            Some(quiet.count as f64),
            Some(self.period),
        ];
        for (i, offsets) in [1, 2, 0].into_iter().enumerate() {
            let sigma = |s: &Self| {
                (s.count >= 4)
                    .then(|| s.moments[i].sigma(s.count - offsets))
                    .filter(|x| x.is_finite())
            };
            let measured = sigma(self);
            let floor = sigma(quiet);
            // Resolve only excess variance larger than the entire deterministic floor power.
            let excess = measured.zip(floor).and_then(|(s, f)| {
                (s > std::f64::consts::SQRT_2 * f).then(|| ((s - f) * (s + f)).sqrt())
            });
            values.extend([
                measured.map(|s| s.hypot(self.moments[i].mean)),
                measured,
                floor,
                excess,
                Some(f64::from(excess.is_none())),
            ]);
        }
        labels().zip(values)
    }
}

#[derive(Debug)]
pub(super) struct SpecMismatch;

impl std::fmt::Display for SpecMismatch {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("jitter checkpoint measurement specification mismatch")
    }
}

impl std::error::Error for SpecMismatch {}

// Without a current request there is no Meter::restore to validate a saved
// meter. Distinguish that case in the checkpoint key, leaving the structure
// and observation digests independent of report settings.
pub(super) fn checkpoint_key(
    key: String,
    requested: bool,
    replay: Option<&checkpoint::Replay>,
) -> Result<String> {
    if key.is_empty() || (!requested && replay.is_none()) {
        return Ok(key);
    }
    let tagged = crate::compile::digest(format!("jitter=1\n{key}").as_bytes())?;
    let (active, alternate) = if requested {
        (tagged, key)
    } else {
        (key, tagged)
    };
    if replay.is_some_and(|p| p.check_identity(&alternate, None).is_ok()) {
        return Err(checkpoint::RestoreError::Diverged(SpecMismatch.to_string()).into());
    }
    Ok(active)
}

pub(super) struct Meter {
    pub group: usize,
    pub(super) nodes: [Node; 2],
    threshold: f64,
    rising: bool,
    window: [PhysTime; 2],
    quantum: Tick,
    // The last strictly nonzero side survives exact zeros, shared endpoints and seals.
    crossings: Crossings,
    pub stats: Statistics,
}

impl Meter {
    pub fn bind(
        request: &Request,
        groups: &[islands::Island],
        quantum: Tick,
        stop: SvTick,
    ) -> Result<Self> {
        let (group, node) = islands::probe(groups, &request.node, None)?;
        let reference = match &request.reference {
            None => GROUND,
            Some(name) => {
                let (owner, n) = islands::probe(groups, name, Some(group))?;
                if owner != group {
                    return Err("jitter reference must be on the same island".into());
                }
                n
            }
        };
        let ps = |v| PhysTime::from_sec(v, 1. / quantum.per_ps() as f64);
        let start = ps(request.start_ps)?;
        let end = request
            .stop_ps
            .map(ps)
            .transpose()?
            .unwrap_or(PhysTime::at(stop));
        if start >= end || end > PhysTime::at(stop) {
            return Err(super::TrialCircuitError(
                "jitter acquisition window must fit the transient".into(),
            )
            .into());
        }
        Ok(Self {
            group,
            nodes: [node, reference],
            threshold: request.threshold,
            rising: request.rising,
            window: [start, end],
            quantum,
            crossings: Default::default(),
            stats: Statistics {
                period: request.period,
                ..Default::default()
            },
        })
    }

    pub fn seal(&mut self, solver: &AnalogSolverBridge, at: PhysTime) -> Result<()> {
        let [p, n] = self.nodes;
        let v = solver.group_voltage_at(self.group, at, p)?
            - solver.group_voltage_at(self.group, at, n)?;
        self.crossings
            .sample(at, v - self.threshold, &mut |at, high| {
                if high == self.rising && in_window(at, self.window) {
                    self.stats.edge(at, self.quantum);
                }
            });
        Ok(())
    }

    pub fn segment(&mut self, s: &CommittedSegment<'_>) {
        let [p, n] = self.nodes;
        self.crossings.segment(
            s,
            |x| voltage_difference(x, (p, n)) - self.threshold,
            &mut |at, high| {
                if high == self.rising && in_window(at, self.window) {
                    self.stats.edge(at, self.quantum);
                }
            },
        );
    }
}

fn in_window(at: PhysTime, [start, end]: [PhysTime; 2]) -> bool {
    (at >= start || coincident(at, start)) && (at <= end || coincident(at, end))
}

/// The last nonzero side carries through an exact root at a shared endpoint.
#[derive(Default)]
pub(super) struct Crossings(pub Option<bool>);

impl Crossings {
    pub fn sample(&mut self, at: PhysTime, value: f64, edge: &mut impl FnMut(PhysTime, bool)) {
        if value != 0. {
            let high = value > 0.;
            if self.0.replace(high) == Some(!high) {
                edge(at, high);
            }
        }
    }

    pub fn segment(
        &mut self,
        s: &CommittedSegment<'_>,
        value: impl Fn(&[f64]) -> f64,
        edge: &mut impl FnMut(PhysTime, bool),
    ) {
        let step = s.step;
        let samples = [value(&step.first), value(&step.stage), value(&step.last)];
        let q = Quadratic::through(samples[0], samples[1], samples[2], step.middle);
        let (lo, hi) = (s.fraction(s.start), s.fraction(s.end));
        let at = |u| {
            if u == lo {
                return s.start;
            }
            if u == hi {
                return s.end;
            }
            let span = s.end.0 - s.start.0;
            PhysTime(s.start.0 + (((u - lo) / (hi - lo) * span as f64) as u128).min(span))
        };
        let eval = |u| {
            if u == 0. {
                samples[0]
            } else if u == 1. {
                samples[2]
            } else {
                q.at(u)
            }
        };
        self.polynomial(q, lo, hi, at, eval, edge);
        if let Some(x) = s.right_limit {
            self.sample(s.end, value(x), edge);
        }
    }

    fn polynomial(
        &mut self,
        q: Quadratic,
        lo: f64,
        hi: f64,
        at: impl Fn(f64) -> PhysTime,
        eval: impl Fn(f64) -> f64,
        edge: &mut impl FnMut(PhysTime, bool),
    ) {
        // Split at the extremum so equal-sign endpoints can still enclose two roots.
        let vertex = -q.b / (2. * q.a);
        let mut left = lo;
        let mut v = eval(left);
        self.sample(at(left), v, edge);
        for right in (lo < vertex && vertex < hi)
            .then_some(vertex)
            .into_iter()
            .chain([hi])
        {
            let w = eval(right);
            if w != 0. && self.0 == Some(w < 0.) {
                let mut a = left;
                if v != 0. {
                    let mut b = right;
                    for _ in 0..56 {
                        let m = (a + b) * 0.5;
                        if m == a || m == b {
                            break;
                        }
                        if (q.at(m) > 0.) == (w > 0.) {
                            b = m;
                        } else {
                            a = m;
                        }
                    }
                    a = (a + b) * 0.5;
                }
                self.sample(at(a), w, edge);
            } else {
                self.sample(at(right), w, edge);
            }
            left = right;
            v = w;
        }
    }
}

impl Meter {
    // The map's structural digest deliberately excludes report settings.
    // Bind the history to the resolved signal pair and acquisition conditions.
    fn save_spec(&self, out: &mut Vec<u8>) {
        out.extend(b"JIT1");
        out.push(u8::from(self.rising));
        out.extend((self.group as u64).to_le_bytes());
        for node in self.nodes {
            out.extend((node.0 as u64).to_le_bytes());
        }
        out.extend(self.threshold.to_le_bytes());
        out.extend(self.stats.period.to_le_bytes());
        out.extend(self.quantum.fs().to_le_bytes());
        for at in self.window {
            out.extend(at.0.to_le_bytes());
        }
    }

    pub fn save(&self, out: &mut Vec<u8>) {
        self.save_spec(out);
        out.push(self.crossings.0.map_or(2, u8::from));
        let s = &self.stats;
        out.extend(s.count.to_le_bytes());
        out.extend(s.first.0.to_le_bytes());
        out.extend(s.last.0.to_le_bytes());
        out.extend(s.previous_period.to_le_bytes());
        for m in s.moments {
            out.extend(m.mean.to_le_bytes());
            out.extend(m.m2.to_le_bytes());
        }
    }

    pub fn restore(&mut self, input: &mut impl Read, sealed: SvTick) -> Result<()> {
        let mut expected = Vec::new();
        self.save_spec(&mut expected);
        let mut saved = vec![0; expected.len()];
        // A shorter host section can also mean the original map had no
        // jitter request. Never read old statistics as a new measurement.
        match input.read_exact(&mut saved) {
            Ok(()) if saved == expected => (),
            Err(err) if err.kind() != std::io::ErrorKind::UnexpectedEof => return Err(err.into()),
            _ => return Err(SpecMismatch.into()),
        }
        let mut side = [0];
        input.read_exact(&mut side)?;
        self.crossings.0 = match side[0] {
            0 => Some(false),
            1 => Some(true),
            2 => None,
            _ => return Err("invalid checkpoint jitter side".into()),
        };
        let s = &mut self.stats;
        s.count = checkpoint::word(input)?;
        for at in [&mut s.first, &mut s.last] {
            let mut bytes = [0; 16];
            input.read_exact(&mut bytes)?;
            *at = PhysTime(u128::from_le_bytes(bytes));
        }
        let mut number = || -> Result<f64> {
            let x = f64::from_bits(checkpoint::word(input)?);
            if !x.is_finite() {
                return Err("invalid checkpoint jitter statistic".into());
            }
            Ok(x)
        };
        s.previous_period = number()?;
        for m in &mut s.moments {
            m.mean = number()?;
            m.m2 = number()?;
        }
        if s.first > s.last || s.last > PhysTime::at(sealed) || s.count == u64::MAX {
            return Err("invalid checkpoint jitter history".into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_roundoff_does_not_merge_resolvable_edges() {
        let start = PhysTime::at(SvTick(16));
        let end = PhysTime::at(SvTick(136));
        let just_before = PhysTime::from_sec(16. - 1e-6, 1.).unwrap();
        let just_after = PhysTime::from_sec(136. + 1e-6, 1.).unwrap();
        assert!(!in_window(just_before, [start, end]));
        assert!(!in_window(just_after, [start, end]));
        assert!(!coincident(just_before, start));
        assert!(!coincident(
            PhysTime::at(SvTick(u64::MAX - 1)),
            PhysTime::at(SvTick(u64::MAX))
        ));
    }

    #[test]
    fn clipped_roots_tangencies_and_seal_jumps() {
        let mut meter = Crossings::default();
        let times = std::cell::RefCell::new(Vec::new());
        let mut record = |at, high| {
            if high {
                times.borrow_mut().push(at)
            }
        };
        let at = |u: f64| PhysTime::from_sec(u, 1.).unwrap();
        // Both endpoints are positive. The accepted prefix contains only the falling edge.
        let q = Quadratic {
            a: 1.,
            b: -1.,
            c: 3. / 16.,
        };
        meter.polynomial(q, 0., 0.5, at, |u| q.at(u), &mut record);
        assert_eq!(meter.0, Some(false));
        assert_eq!(times.borrow().len(), 0);
        meter.polynomial(q, 0.5, 0.75, at, |u| q.at(u), &mut record);
        meter.polynomial(q, 0.75, 1., at, |u| q.at(u), &mut record);
        assert_eq!(times.borrow()[0], at(0.75));
        meter.sample(at(1.), -1., &mut record);
        meter.sample(at(1.), 1., &mut record);
        meter.sample(at(1.), 1., &mut record);
        assert_eq!(times.borrow().len(), 2);
        let q = Quadratic {
            a: 1.,
            b: -1.,
            c: 0.25,
        };
        meter.polynomial(q, 0., 0.5, at, |u| q.at(u), &mut record);
        meter.polynomial(q, 0.5, 1., at, |u| q.at(u), &mut record);
        assert_eq!(times.borrow().len(), 2);

        // Visit both interior roots within a single committed span.
        let q = Quadratic { c: 3. / 16., ..q };
        meter.polynomial(
            q,
            0.,
            1.,
            |u| PhysTime(at(1.).0 + at(u).0),
            |u| q.at(u),
            &mut record,
        );
        assert_eq!(times.borrow().len(), 3);
        assert_eq!(*times.borrow().last().unwrap(), at(1.75));
    }
    #[test]
    fn independent_white_period_errors_have_sqrt_two_c2c_sigma() {
        let mut stats = Statistics {
            period: 1e-9,
            ..Default::default()
        };
        let mut at = PhysTime(0);
        let sigma = 1e-12;
        for k in 0..65536 {
            stats.edge(at, Tick::Ps);
            let sign = if crate::analysis::splitmix64(k) >> 63 == 0 {
                -1.
            } else {
                1.
            };
            at.0 += PhysTime::from_sec(stats.period + sign * sigma, 1e-12)
                .unwrap()
                .0;
        }
        let period = stats.moments[0].sigma(stats.count - 1);
        let c2c = stats.moments[1].sigma(stats.count - 2);
        println!(
            "white period sigma {period:e} s, c2c/period = {:.6}",
            c2c / period
        );
        assert!((period / sigma - 1.).abs() < 0.001);
        assert!((c2c / period - std::f64::consts::SQRT_2).abs() < 0.01);
    }
}
