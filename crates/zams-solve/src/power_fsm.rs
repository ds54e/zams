//! Trial-local sampled power control. All times are integer femtoseconds.
use std::ops::RangeInclusive;
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PowerError {
    pub reason_code: &'static str,
    pub exit_code: u8,
}

fn error(reason_code: &'static str, exit_code: u8) -> PowerError {
    PowerError {
        reason_code,
        exit_code,
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum DomainState {
    Off = 0,
    Ramp = 1,
    On = 2,
    Brownout = 3,
}

#[derive(Clone, Debug)]
pub struct PowerDomain {
    pub v_off: f64,
    pub v_on: f64,
    pub v_rec: f64,
    pub t_min_dwell_fs: u64,
    pub ramp_fs: u64,
    pub por_release: Vec<String>,
    /// Boundary port and declared clamp level.
    pub isolation: Vec<(String, bool)>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Action {
    State(DomainState),
    Clamp(String, Option<bool>),
    AssertPor,
    ReleasePor(String),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FsmEvent {
    pub at_fs: u64,
    pub domain: usize,
    pub action: Action,
}

struct Domain {
    cfg: PowerDomain,
    state: DomainState,
    since: u64,
    high_since: Option<u64>,
    released: usize,
}

pub struct PowerFsm {
    domains: Vec<Domain>,
    last: Option<u64>,
}

impl PowerFsm {
    /// Domain indices follow declaration order, as do the samples at each tick.
    pub fn new(configs: Vec<PowerDomain>) -> Result<Self, PowerError> {
        let mut domains = Vec::new();
        for cfg in configs {
            if !cfg.v_off.is_finite() || !cfg.v_on.is_finite() || cfg.v_off >= cfg.v_on {
                return Err(error("INVALID_HYSTERESIS", 2));
            }
            if !(cfg.v_off..=cfg.v_on).contains(&cfg.v_rec) {
                return Err(error("INVALID_RECOVERY_VOLTAGE", 3));
            }
            let mut ports = std::collections::BTreeSet::new();
            for name in cfg
                .por_release
                .iter()
                .chain(cfg.isolation.iter().map(|p| &p.0))
            {
                if name.trim().is_empty() || !ports.insert(name) {
                    return Err(error("INVALID_POWER_PORT", 3));
                }
            }
            domains.push(Domain {
                cfg,
                state: DomainState::Off,
                since: 0,
                high_since: None,
                released: 0,
            });
        }
        Ok(Self {
            domains,
            last: None,
        })
    }

    /// State entry times and the pending high qualification clock, if any.
    pub fn states(&self) -> Vec<(DomainState, u64, Option<u64>)> {
        self.domains
            .iter()
            .map(|d| (d.state, d.since, d.high_since))
            .collect()
    }

    /// Qualify cold start for one ramp period. Recovery bypasses qualification.
    /// Stage k (one-based) falls at floor(k * ramp_fs / count) from ramp entry.
    /// Sparse samples drain due POR edges in timestamp then declaration order.
    pub fn tick(&mut self, now_fs: u64, samples: &[f64]) -> Result<Vec<FsmEvent>, PowerError> {
        use Action::*;
        use DomainState::*;
        if self.last.is_some_and(|t| now_fs <= t)
            || samples.len() != self.domains.len()
            || samples.iter().any(|v| !v.is_finite())
        {
            return Err(error("INVALID_POWER_TICK", 4));
        }
        let first = self.last.replace(now_fs).is_none();
        let mut events = Vec::new();
        for (domain, (d, &v)) in self.domains.iter_mut().zip(samples).enumerate() {
            let c = &d.cfg;
            let mut emit = |at_fs, action| {
                events.push(FsmEvent {
                    at_fs,
                    domain,
                    action,
                })
            };
            let next = match d.state {
                Off if v < c.v_on => {
                    d.high_since = None;
                    Off
                }
                Off if now_fs - *d.high_since.get_or_insert(now_fs) >= c.ramp_fs => Ramp,
                Ramp if v < c.v_off => Off,
                On if v < c.v_off => Brownout,
                Brownout if v >= c.v_rec && now_fs - d.since >= c.t_min_dwell_fs => Ramp,
                other => other,
            };
            if first || next != d.state {
                d.state = next;
                d.since = now_fs;
                if next != Off {
                    d.high_since = None;
                }
                d.released = 0;
                emit(now_fs, State(next));
                if first || next != Ramp {
                    emit(now_fs, AssertPor);
                    for (port, level) in &c.isolation {
                        emit(now_fs, Clamp(port.clone(), Some(*level)));
                    }
                }
            }
            if d.state == Ramp {
                let elapsed = now_fs - d.since;
                let n = c.por_release.len();
                while d.released < n {
                    let offset = (c.ramp_fs as u128 * (d.released + 1) as u128 / n as u128) as u64;
                    if offset > elapsed {
                        break;
                    }
                    emit(
                        d.since + offset,
                        ReleasePor(c.por_release[d.released].clone()),
                    );
                    d.released += 1;
                }
                if elapsed >= c.ramp_fs && v >= c.v_on {
                    d.state = On;
                    d.since = now_fs;
                    emit(now_fs, State(On));
                    for (port, _) in &c.isolation {
                        emit(now_fs, Clamp(port.clone(), None));
                    }
                }
            }
        }
        events.sort_by_key(|e| e.at_fs);
        Ok(events)
    }
}

/// Strengths are the up/down bytes of the host rail drive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RailDrive {
    Released,
    Driven { up: u8, down: u8 },
}

/// Independent power_sha256 in lowercase hex. Each section starts with a
/// little-endian u64 element count. Times use the same encoding. Optional
/// clocks and drives have a presence byte. Isolation bits pack low bit first.
pub fn power_state_digest(
    states: &[(DomainState, u64, Option<u64>)],
    rails: &[RailDrive],
    isolation: &[bool],
) -> String {
    let mut bytes = Vec::from((states.len() as u64).to_le_bytes());
    for &(state, since, high) in states {
        bytes.push(state as u8);
        bytes.extend(since.to_le_bytes());
        bytes.push(high.is_some() as u8);
        if let Some(t) = high {
            bytes.extend(t.to_le_bytes());
        }
    }
    bytes.extend((rails.len() as u64).to_le_bytes());
    for rail in rails {
        match *rail {
            RailDrive::Released => bytes.push(0),
            RailDrive::Driven { up, down } => bytes.extend([1, up, down]),
        }
    }
    bytes.extend((isolation.len() as u64).to_le_bytes());
    for chunk in isolation.chunks(8) {
        bytes.push(chunk.iter().rev().fold(0, |acc, &b| (acc << 1) | b as u8));
    }
    portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
}

#[derive(Debug, PartialEq, Eq)]
pub struct PowerTimeline<'a> {
    pub tick_fs: u64,
    pub entries: Vec<(u64, &'a str, DomainState)>,
}

/// Parse decimal ticks and ASCII identifiers in strict (tick, domain) order.
/// The inclusive window is in physical femtoseconds.
pub fn parse_ptl(
    input: &str,
    window_fs: RangeInclusive<u64>,
) -> Result<PowerTimeline<'_>, PowerError> {
    let bad = error("PTL_INVALID", 3);
    let decimal = |s: &str| {
        s.bytes()
            .all(|b| b.is_ascii_digit())
            .then(|| s.parse::<u64>().ok())
            .flatten()
            .ok_or(bad)
    };
    let mut lines = input.lines();
    let tick_fs = decimal(
        lines
            .next()
            .and_then(|s| s.strip_prefix("#zams.ptl/1 tick_fs="))
            .ok_or(bad)?,
    )?;
    if tick_fs == 0 {
        return Err(bad);
    }
    let mut entries = Vec::new();
    let mut prev = None;
    for line in lines {
        let mut fields = line.split([' ', '\t']).filter(|field| !field.is_empty());
        let tick = decimal(fields.next().ok_or(bad)?)?;
        let domain = fields.next().ok_or(bad)?;
        let state = match fields.next() {
            Some("OFF") => DomainState::Off,
            Some("RAMP") => DomainState::Ramp,
            Some("ON") => DomainState::On,
            Some("BROWNOUT") => DomainState::Brownout,
            _ => return Err(bad),
        };
        let key = (tick, domain);
        if fields.next().is_some()
            || !window_fs.contains(&tick.checked_mul(tick_fs).ok_or(bad)?)
            || prev.is_some_and(|p| p >= key)
            || domain.as_bytes()[0].is_ascii_digit()
            || !domain
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b == b'_')
        {
            return Err(bad);
        }
        prev = Some(key);
        entries.push((tick, domain, state));
    }
    if entries.is_empty() {
        return Err(bad);
    }
    Ok(PowerTimeline { tick_fs, entries })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum SensitivityVerdict {
    NoDifferenceFound = 0,
    ClampLeakDetected = 5,
    ConfirmedFail = 1,
}

impl SensitivityVerdict {
    pub fn reason_code(self) -> &'static str {
        match self {
            Self::NoDifferenceFound => "NO_DIFFERENCE_FOUND",
            Self::ClampLeakDetected => "CLAMP_LEAK_DETECTED",
            Self::ConfirmedFail => "CONFIRMED_FAIL",
        }
    }
}

/// Compare one isolated pair. An optional certified lower bound on the
/// absolute difference must itself exceed tolerance to confirm failure.
pub fn compare_sensitivity(
    baseline: f64,
    inverted: f64,
    delta_abs: f64,
    delta_rel: f64,
    lower_bound: Option<f64>,
) -> Result<SensitivityVerdict, PowerError> {
    let tolerance = delta_abs + delta_rel * baseline.abs();
    let delta = (baseline - inverted).abs();
    let lower = lower_bound.unwrap_or(0.0);
    if !tolerance.is_finite()
        || !delta.is_finite()
        || delta_abs < 0.0
        || delta_rel < 0.0
        || !(0.0..=delta).contains(&lower)
    {
        return Err(error("INVALID_SENSITIVITY", 3));
    }
    Ok(if delta <= tolerance {
        SensitivityVerdict::NoDifferenceFound
    } else if lower > tolerance {
        SensitivityVerdict::ConfirmedFail
    } else {
        SensitivityVerdict::ClampLeakDetected
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaultOutcome {
    Detected,
    Undetected,
    InconclusiveSoft,
    SolverFailure,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum CoverageVerdict {
    Pass = 0,
    Fail = 1,
    Inconclusive = 5,
    ExecError = 4,
}

#[derive(Debug, PartialEq)]
pub struct FaultCoverage {
    pub coverage_lo: f64,
    pub coverage_hi: f64,
    pub verdict: CoverageVerdict,
    pub reason_code: &'static str,
}

impl FaultCoverage {
    /// All outcomes stay in the denominator. Only soft uncertainty widens the interval.
    pub fn evaluate(outcomes: &[FaultOutcome], target_coverage: f64) -> Result<Self, PowerError> {
        use CoverageVerdict::*;
        use FaultOutcome::*;
        if outcomes.is_empty() || !(0.0..=1.0).contains(&target_coverage) {
            return Err(error("INVALID_FAULT_CAMPAIGN", 3));
        }
        let mut detected = 0usize;
        let mut soft = 0usize;
        let mut failed = false;
        for outcome in outcomes {
            match outcome {
                Detected => detected += 1,
                Undetected => (),
                InconclusiveSoft => soft += 1,
                SolverFailure => failed = true,
            }
        }
        let n = outcomes.len() as f64;
        let coverage_lo = detected as f64 / n;
        let coverage_hi = (detected + soft) as f64 / n;
        let (verdict, reason_code) = if failed {
            (ExecError, "SOLVER_FAILURE")
        } else if coverage_lo >= target_coverage {
            (Pass, "COVERAGE_TARGET_MET")
        } else if coverage_hi < target_coverage {
            (Fail, "COVERAGE_BELOW_TARGET")
        } else {
            (Inconclusive, "COVERAGE_INTERVAL_STRADDLES_TARGET")
        };
        Ok(Self {
            coverage_lo,
            coverage_hi,
            verdict,
            reason_code,
        })
    }
}
