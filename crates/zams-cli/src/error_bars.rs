//! Bilateral error-bars ladder for v0.35.0 T2 and the G2 shared unsettled witness.
//!
//! The ladder halves `reltol` and `max_step` each rung, bounded below by `1e-12 * |v|`.
//! Convergence is an estimate. Four endpoints alone cannot rule out exact
//! aliasing of a resonant waveform.

pub const STATUS_VERIFIED: &str = "verified";
pub const STATUS_FAIL_VERIFIED: &str = "fail_verified";
pub const STATUS_INCONCLUSIVE_SPREAD: &str = "inconclusive_spread";

pub const MIN_DEPTH: usize = 2;
pub const MAX_DEPTH: usize = 7;
pub const DEFAULT_DEPTH: usize = 4;

pub const RELTOL_FLOOR_COEF: f64 = 1e-12;
pub const DV_RECAPTURE_TOL: f64 = 1e-9;
pub const DI_RECAPTURE_TOL: f64 = 1e-12;
pub const EQUILIBRIUM_DISTANCE_TOL: f64 = 1e-6;
pub const G2_GROWTH_CEILING: f64 = 0.5;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorBarStatus {
    Verified,
    FailVerified,
    InconclusiveSpread,
}

impl ErrorBarStatus {
    pub const fn slug(self) -> &'static str {
        match self {
            Self::Verified => STATUS_VERIFIED,
            Self::FailVerified => STATUS_FAIL_VERIFIED,
            Self::InconclusiveSpread => STATUS_INCONCLUSIVE_SPREAD,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct LadderConfig {
    pub depth: usize,
    pub reltol0: f64,
    pub max_step0: f64,
    pub abstol: f64,
}

impl Default for LadderConfig {
    fn default() -> Self {
        Self {
            depth: DEFAULT_DEPTH,
            reltol0: 1e-6,
            max_step0: 1e-9,
            abstol: 1e-15,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LadderConfigError {
    DepthOutOfRange,
    NonFiniteReltol,
    NonFiniteMaxStep,
    NegativeAbstol,
}

impl LadderConfig {
    pub fn validate(&self) -> Result<(), LadderConfigError> {
        if !(MIN_DEPTH..=MAX_DEPTH).contains(&self.depth) {
            return Err(LadderConfigError::DepthOutOfRange);
        }
        // A positive starting tolerance can round to zero on a finer rung.
        if !self.reltol0.is_finite() || self.reltol_at(self.depth - 1) <= 0.0 {
            return Err(LadderConfigError::NonFiniteReltol);
        }
        if !self.max_step0.is_finite() || self.max_step_at(self.depth - 1) <= 0.0 {
            return Err(LadderConfigError::NonFiniteMaxStep);
        }
        if !self.abstol.is_finite() || self.abstol < 0.0 {
            return Err(LadderConfigError::NegativeAbstol);
        }
        Ok(())
    }

    // These public accessors can also be called while reporting invalid ladders.
    fn scale(rung: usize) -> f64 {
        0.5_f64.powi(i32::try_from(rung).unwrap_or(i32::MAX))
    }

    pub fn reltol_at(&self, rung: usize) -> f64 {
        self.reltol0 * Self::scale(rung)
    }

    pub fn max_step_at(&self, rung: usize) -> f64 {
        self.max_step0 * Self::scale(rung)
    }

    pub fn reltol_floor_reached(&self, rung: usize, v: f64) -> bool {
        self.reltol_at(rung) < RELTOL_FLOOR_COEF * v.abs()
    }
}

#[derive(Debug, Clone, Copy)]
pub enum Limit {
    AtMost(f64),
    AtLeast(f64),
    Range(f64, f64),
}

impl Limit {
    /// Bounds must be finite and a range must not be inverted.
    pub fn is_valid(&self) -> bool {
        match *self {
            Self::AtMost(l) | Self::AtLeast(l) => l.is_finite(),
            Self::Range(lo, hi) => lo.is_finite() && hi.is_finite() && lo <= hi,
        }
    }
}

/// One named measurement and its inclusive limit, from `zams sim --error-bars`.
#[derive(Debug, Clone)]
pub struct Spec {
    pub name: String,
    pub limit: Limit,
}

impl Spec {
    /// Parse a comma-separated list of `NAME <= X`, `NAME >= X` and
    /// `LO <= NAME <= HI`. The caller supplies the SPICE number syntax.
    /// Names are case-insensitive and each may appear only once.
    pub fn parse_list(
        text: &str,
        number: impl Fn(&str) -> Option<f64>,
    ) -> Result<Vec<Self>, String> {
        let mut specs: Vec<Self> = Vec::new();
        for item in text.split(',') {
            let spec = Self::parse(item, &number)?;
            if specs
                .iter()
                .any(|s| s.name.eq_ignore_ascii_case(&spec.name))
            {
                return Err(format!(
                    "--error-bars lists measurement {:?} more than once, use 'LO <= NAME <= HI' for two limits",
                    spec.name
                ));
            }
            specs.push(spec);
        }
        Ok(specs)
    }

    fn parse(text: &str, number: &impl Fn(&str) -> Option<f64>) -> Result<Self, String> {
        let invalid = || {
            format!(
                "invalid --error-bars {:?}, expected 'NAME <= X', 'NAME >= X' or 'LO <= NAME <= HI'",
                text.trim()
            )
        };
        let value = |s: &str| number(s).ok_or_else(invalid);
        let words: Vec<_> = text.split_whitespace().collect();
        let (name, limit) = match words[..] {
            [name, "<=", hi] => (name, Limit::AtMost(value(hi)?)),
            [name, ">=", lo] => (name, Limit::AtLeast(value(lo)?)),
            [lo, "<=", name, "<=", hi] => (name, Limit::Range(value(lo)?, value(hi)?)),
            _ => return Err(invalid()),
        };
        if !limit.is_valid() {
            return Err(invalid());
        }
        Ok(Self {
            name: name.to_owned(),
            limit,
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub struct NumericalSpread {
    pub lo: f64,
    pub hi: f64,
    pub floor: f64,
    pub converged: bool,
    pub depth: usize,
    pub richardson_used: bool,
}

#[derive(Debug, Clone, Copy)]
pub struct GradeOutcome {
    pub exit_code: i32,
    pub reason_code: &'static str,
    pub status: Option<ErrorBarStatus>,
    pub spread: Option<NumericalSpread>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RungVerdict {
    Pass,
    Fail,
}

fn rung_verdict(v: f64, limit: &Limit) -> RungVerdict {
    let pass = match *limit {
        Limit::AtMost(l) => v <= l,
        Limit::AtLeast(l) => v >= l,
        Limit::Range(lo, hi) => v >= lo && v <= hi,
    };
    if pass {
        RungVerdict::Pass
    } else {
        RungVerdict::Fail
    }
}

fn floor_for(reltol_k: f64, v_last: f64, abstol: f64) -> f64 {
    let raw = (reltol_k * v_last.abs()).max(abstol);
    raw.max(RELTOL_FLOOR_COEF * v_last.abs())
}

fn richardson(values: &[f64], span: f64) -> Option<(f64, f64)> {
    let &[.., a, b, c, d] = values else {
        return None;
    };
    // On a halved grid the ratio of successive differences tends to
    // 2^(-order). Require two consistent estimates in the same direction.
    // Near first order, slow phase drift in a ringing waveform can look
    // deceptively regular. Very high apparent orders suggest cancellation.
    let step = d - c;
    let previous = c - b;
    let ratios = [previous / (b - a), step / previous];
    // Subtracting a common bias can round a boundary ratio either way.
    let slack = f64::EPSILON.sqrt();
    if !ratios
        .iter()
        .all(|r| (0.125 - slack..=0.4 + slack).contains(r))
    {
        return None;
    }
    let [prior, ratio] = ratios;
    let slow = prior.max(ratio);
    let fast = prior.min(ratio);
    if slow > 1.25 * fast {
        return None;
    }
    // The last three readings predict every coarser difference. If the
    // discrepancy exceeds the remaining correction, bracket the whole
    // excursion. Differences exclude any DC offset shared by the rungs.
    let correction = step * ratio / (1.0 - ratio);
    let mut predicted = previous;
    let mut geometric = true;
    for pair in values[..values.len() - 2].windows(2).rev() {
        predicted /= ratio;
        let residual = (pair[1] - pair[0]) - predicted;
        if !residual.is_finite() || residual.abs() > correction.abs() {
            return None;
        }
        geometric &= residual == 0.;
    }
    let extrap = d + correction;
    let second_order = values
        .windows(3)
        .all(|v| ((v[1] - v[0]) - 4. * (v[2] - v[1])).abs() <= correction.abs());
    let err = if geometric {
        correction.abs()
    } else if second_order && values.len() >= 5 {
        // Phase drift can mimic second order through h/8. Only narrow
        // the bar once h/16 also fits the trend across the whole ladder.
        (d - b + correction).abs()
    } else if second_order || (ratio - 0.25).abs() <= (prior - 0.25).abs() + slack {
        // Keep the whole excursion through the extrapolate and allow
        // the same distance again for a reversal.
        2. * (span + correction.abs())
    } else {
        return None;
    };
    if !extrap.is_finite() || !err.is_finite() {
        return None;
    }
    Some((extrap, err))
}

fn bracket(
    values: &[f64],
    floor: f64,
    coarse_floor: f64,
    (lo, hi): (f64, f64),
) -> (f64, f64, bool) {
    let &[.., a, b] = values else {
        return (values[0], values[0], false);
    };
    // Both final steps must agree at the finest tolerance. Earlier rungs
    // can be less precise, but keep the full range even for a flat tail.
    let span = hi - lo;
    let flat_tail = (b - a).abs() <= floor
        && (values.len() == 2 || (a - values[values.len() - 3]).abs() <= floor);
    if flat_tail && (values.len() < 4 || span <= coarse_floor) {
        return (lo, hi, true);
    }
    if let &[.., x, y, _, _] = values {
        let previous = a - y;
        let ratio = (b - a) / previous;
        // A tight cluster can settle faster than the order window above,
        // even after an early reversal. Require at least half the significant
        // digits implied by the floor to agree across the *whole* ladder,
        // and a final contraction of at least eightfold. Keep the entire
        // excursion plus another full span on each side, without extrapolating.
        if span <= floor.sqrt() * b.abs().sqrt()
            && previous.abs() < (y - x).abs()
            && ratio > 0.
            && ratio <= 0.125
        {
            return (lo - span, hi + span, true);
        }
        if flat_tail || (ratio > 0. && ratio < 1.) {
            return (lo, hi, false);
        }
    }
    (a.min(b), a.max(b), false)
}

pub fn grade_bilateral(
    rung_values: &[f64],
    config: &LadderConfig,
    limit: &Limit,
    autonomous: bool,
) -> GradeOutcome {
    if autonomous {
        return GradeOutcome {
            exit_code: 3,
            reason_code: "ERROR_BARS_UNSUPPORTED_AUTONOMOUS",
            status: None,
            spread: None,
        };
    }
    if config.validate().is_err() {
        return GradeOutcome {
            exit_code: 3,
            reason_code: "LADDER_CONFIG_INVALID",
            status: None,
            spread: None,
        };
    }
    if !limit.is_valid() {
        return GradeOutcome {
            exit_code: 3,
            reason_code: "LIMIT_INVALID",
            status: None,
            spread: None,
        };
    }
    let depth = rung_values.len();
    if depth > config.depth {
        return GradeOutcome {
            exit_code: 3,
            reason_code: "LADDER_DEPTH_EXCEEDED",
            status: None,
            spread: None,
        };
    }

    let diverged = GradeOutcome {
        exit_code: 4,
        reason_code: "LADDER_DIVERGED",
        status: None,
        spread: None,
    };
    if depth == 0 || rung_values.iter().any(|v| !v.is_finite()) {
        return diverged;
    }

    let v_last = rung_values[depth - 1];
    let reltol_k = config.reltol_at(depth - 1);
    let floor = floor_for(reltol_k, v_last, config.abstol);
    let (min, max) = rung_values
        .iter()
        .fold((v_last, v_last), |(lo, hi), &v| (lo.min(v), hi.max(v)));

    let (lo, hi, converged, richardson_used) =
        if let Some((extrap, err)) = richardson(rung_values, max - min) {
            (extrap - err, extrap + err, true, true)
        } else {
            let coarse_floor = floor_for(config.reltol0, rung_values[0], config.abstol);
            let (lo, hi, converged) = bracket(rung_values, floor, coarse_floor, (min, max));
            (lo, hi, converged, false)
        };

    let lo = lo - floor;
    let hi = hi + floor;
    // An overflow at either edge can otherwise pass a one-sided limit.
    if !lo.is_finite() || !hi.is_finite() {
        return diverged;
    }
    let spread = NumericalSpread {
        lo,
        hi,
        floor,
        converged,
        depth,
        richardson_used,
    };

    // A truncated ladder cannot support a verdict in either direction.
    // `validate` guarantees that the configured depth is at least MIN_DEPTH.
    if depth < config.depth {
        return GradeOutcome {
            exit_code: 5,
            reason_code: "LADDER_DEPTH_INSUFFICIENT",
            status: Some(ErrorBarStatus::InconclusiveSpread),
            spread: Some(spread),
        };
    }

    if depth >= 2 {
        let prev = rung_verdict(rung_values[depth - 2], limit);
        let last = rung_verdict(rung_values[depth - 1], limit);
        if prev != last {
            return GradeOutcome {
                exit_code: 5,
                reason_code: "MARGIN_REACHED_BY_SPREAD",
                status: Some(ErrorBarStatus::InconclusiveSpread),
                spread: Some(spread),
            };
        }
    }

    if !spread.converged {
        return GradeOutcome {
            exit_code: 5,
            reason_code: "LADDER_NOT_CONVERGED",
            status: Some(ErrorBarStatus::InconclusiveSpread),
            spread: Some(spread),
        };
    }

    let (strict_pass, strict_fail) = match *limit {
        Limit::AtMost(l) => (hi <= l, lo > l),
        Limit::AtLeast(l) => (lo >= l, hi < l),
        Limit::Range(lo_l, hi_l) => (lo >= lo_l && hi <= hi_l, hi < lo_l || lo > hi_l),
    };

    if strict_pass {
        GradeOutcome {
            exit_code: 0,
            reason_code: "PASS",
            status: Some(ErrorBarStatus::Verified),
            spread: Some(spread),
        }
    } else if strict_fail {
        GradeOutcome {
            exit_code: 1,
            reason_code: "FAIL",
            status: Some(ErrorBarStatus::FailVerified),
            spread: Some(spread),
        }
    } else {
        GradeOutcome {
            exit_code: 5,
            reason_code: "NUMERICAL_SPREAD_STRADDLES_LIMIT",
            status: Some(ErrorBarStatus::InconclusiveSpread),
            spread: Some(spread),
        }
    }
}

impl Limit {
    /// The finite lower and upper bounds.
    pub fn bounds(&self) -> (Option<f64>, Option<f64>) {
        match *self {
            Self::AtMost(hi) => (None, Some(hi)),
            Self::AtLeast(lo) => (Some(lo), None),
            Self::Range(lo, hi) => (Some(lo), Some(hi)),
        }
    }
}

impl GradeOutcome {
    /// Distance from the worse edge of the bar to the limit, negative outside it.
    pub fn margin(&self, limit: &Limit) -> Option<f64> {
        let spread = self.spread?;
        let (min, max) = limit.bounds();
        [min.map(|l| spread.lo - l), max.map(|l| l - spread.hi)]
            .into_iter()
            .flatten()
            .reduce(f64::min)
            .filter(|m| m.is_finite())
    }

    /// The run's `error_bars` entry. `rungs` holds only the completed solves.
    pub fn json(&self, spec: &Spec, config: &LadderConfig, rungs: &[f64]) -> String {
        let number = |v: Option<f64>| {
            v.filter(|v| v.is_finite())
                .map_or_else(|| "null".to_owned(), |v| format!("{v:e}"))
        };
        let (min, max) = spec.limit.bounds();
        let spread = self.spread;
        let estimator = spread.map_or("null", |s| {
            if s.richardson_used {
                r#""richardson""#
            } else {
                r#""bracket""#
            }
        });
        let valid_config = config.validate().is_ok();
        let values = rungs
            .iter()
            .enumerate()
            .map(|(k, &v)| {
                let configured = valid_config && k < config.depth;
                format!(
                    r#"{{"reltol":{},"max_step":{},"value":{}}}"#,
                    number(configured.then(|| config.reltol_at(k))),
                    number(configured.then(|| config.max_step_at(k))),
                    number(Some(v))
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        format!(
            r#"{{"name":{},"status":{},"reason":"{}","exit_code":{},"min":{},"max":{},"value":{},"lo":{},"hi":{},"floor":{},"margin":{},"estimator":{estimator},"converged":{},"depth":{},"requested_depth":{},"rungs":[{values}]}}"#,
            crate::quote_json(&spec.name),
            self.status
                .map_or_else(|| "null".to_owned(), |s| format!("\"{}\"", s.slug())),
            self.reason_code,
            self.exit_code,
            number(min),
            number(max),
            number(rungs.last().copied()),
            number(spread.map(|s| s.lo)),
            number(spread.map(|s| s.hi)),
            number(spread.map(|s| s.floor)),
            number(self.margin(&spec.limit)),
            spread.is_some_and(|s| s.converged),
            rungs.len(),
            config.depth,
        )
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ActimesSettlement {
    pub dv: f64,
    pub di: f64,
    pub equilibrium_distance: f64,
    pub g2_growth: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ActimesOutcome {
    pub exit_code: i32,
    pub reason_code: &'static str,
}

pub const ACTIMES_OK: ActimesOutcome = ActimesOutcome {
    exit_code: 0,
    reason_code: "PASS",
};

pub fn check_actimes_settled(
    actimes: &[f64],
    t_start: f64,
    t_stop: f64,
    settlement: &ActimesSettlement,
) -> ActimesOutcome {
    if !t_start.is_finite() || !t_stop.is_finite() || t_stop <= t_start {
        return ActimesOutcome {
            exit_code: 3,
            reason_code: "ACTIMES_INVALID_RANGE",
        };
    }
    // No requested time means nothing was checked, not that all of them settled.
    if actimes.is_empty() {
        return ActimesOutcome {
            exit_code: 3,
            reason_code: "ACTIMES_INVALID_RANGE",
        };
    }
    let mut prev: Option<f64> = None;
    for &t in actimes {
        if !t.is_finite() || t < t_start || t > t_stop {
            return ActimesOutcome {
                exit_code: 3,
                reason_code: "ACTIMES_INVALID_RANGE",
            };
        }
        if let Some(p) = prev {
            if t <= p {
                return ActimesOutcome {
                    exit_code: 3,
                    reason_code: "ACTIMES_INVALID_RANGE",
                };
            }
        }
        prev = Some(t);
    }

    if !settlement.dv.is_finite()
        || !settlement.di.is_finite()
        || !settlement.equilibrium_distance.is_finite()
        || !settlement.g2_growth.is_finite()
    {
        return ActimesOutcome {
            exit_code: 5,
            reason_code: "ACTIMES_UNSETTLED",
        };
    }
    if settlement.dv.abs() > DV_RECAPTURE_TOL || settlement.di.abs() > DI_RECAPTURE_TOL {
        return ActimesOutcome {
            exit_code: 5,
            reason_code: "ACTIMES_UNSETTLED",
        };
    }
    if settlement.equilibrium_distance.abs() > EQUILIBRIUM_DISTANCE_TOL {
        return ActimesOutcome {
            exit_code: 5,
            reason_code: "ACTIMES_UNSETTLED",
        };
    }
    if settlement.g2_growth > G2_GROWTH_CEILING {
        return ActimesOutcome {
            exit_code: 5,
            reason_code: "ACTIMES_UNSETTLED",
        };
    }
    ACTIMES_OK
}
