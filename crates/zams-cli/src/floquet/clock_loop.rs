//! Differentiate the SV one-reference-period return map at lock. Compare the
//! unit-circle crossing with growth of fresh, finite, many-period perturbations.
use crate::{
    digital::{DigitalBackend, PreparedSv},
    number, sample_number, Result, Scratch,
};
use std::fs;

#[derive(Clone, Copy)]
pub(super) enum Kind {
    Pll,
    Dll,
}

struct Bench {
    prepared: PreparedSv,
    kind: Kind,
}

#[derive(Clone, Copy)]
struct State {
    phase: f64,
    voltage: f64,
}
impl State {
    fn amplitude(self) -> f64 {
        self.phase.hypot(self.voltage)
    }
}

impl Bench {
    fn compile(backend: &DigitalBackend, kind: Kind) -> Result<Self> {
        let dir = Scratch::new()?;
        let source = dir.0.join("loop.sv");
        fs::write(&source, include_str!("clock_loop.sv"))?;
        let prepared = backend.prepare(dir, "clock_loop", &[&source], None)?;
        Ok(Self { kind, prepared })
    }

    // None denotes an escaped VCO with no next feedback edge.
    fn trace(
        &self,
        current: f64,
        phase: f64,
        voltage: f64,
        cycles: usize,
    ) -> Result<Option<Vec<State>>> {
        let pll = u8::from(matches!(self.kind, Kind::Pll));
        let dir = Scratch::new()?;
        let run = self
            .prepared
            .command(&dir, false)?
            .args([
                format!("+PLL={pll}"),
                format!("+CURRENT={current:.17e}"),
                format!("+PHASE={phase:.17e}"),
                format!("+VOLTAGE={voltage:.17e}"),
                format!("+CYCLES={cycles}"),
            ])
            .output()
            .map_err(|e| format!("starting vvp: {e}"))?;
        let log = std::str::from_utf8(&run.stdout)?;
        if !run.status.success() {
            return Err(format!(
                "clock-loop simulation failed: {log}{}",
                String::from_utf8_lossy(&run.stderr)
            )
            .into());
        }
        let mut states = Vec::new();
        for line in log.lines().filter_map(|s| s.strip_prefix("STATE ")) {
            let (p, v) = line.split_once(' ').ok_or("malformed SV strobe")?;
            states.push(State {
                phase: sample_number("SV phase", p)?,
                voltage: sample_number("SV voltage", v.trim())?,
            });
        }
        if states.len() < cycles && log.lines().any(|line| line == "VCO_ESCAPE") {
            return Ok(None);
        }
        // The bench may finish early only after a finite escape.
        if states.is_empty()
            || states.len() > cycles
            || (states.len() < cycles && states.last().unwrap().amplitude() <= 0.05)
        {
            return Err(format!("incomplete SV trace at {current} uA").into());
        }
        Ok(Some(states))
    }

    fn floquet_unstable(&self, current: f64) -> Result<bool> {
        const H: f64 = 1e-4; // 1000 simulator ticks in phase
        let column = |phase, voltage| -> Result<Option<State>> {
            let Some(plus) = self.trace(current, phase, voltage, 1)? else {
                return Ok(None);
            };
            let Some(minus) = self.trace(current, -phase, -voltage, 1)? else {
                return Ok(None);
            };
            let (plus, minus) = (plus[0], minus[0]);
            Ok(Some(State {
                phase: (plus.phase - minus.phase) / (2. * H),
                voltage: (plus.voltage - minus.voltage) / (2. * H),
            }))
        };
        let Some(v) = column(0., H)? else {
            return Ok(true);
        };
        if matches!(self.kind, Kind::Dll) {
            return Ok(v.voltage.abs() > 1.);
        }
        let Some(p) = column(H, 0.)? else {
            return Ok(true);
        };
        let trace = p.phase + v.voltage;
        let det = p.phase * v.voltage - v.phase * p.voltage;
        let disc = trace * trace - 4. * det;
        // For a complex conjugate pair the determinant is the squared modulus.
        let radius = if disc < 0. {
            det.sqrt()
        } else {
            (trace.abs() + disc.sqrt()) / 2.
        };
        Ok(radius > 1.)
    }

    fn transient_unstable(&self, current: f64) -> Result<bool> {
        const N: usize = 64;
        let Some(states) = self.trace(current, 8e-4, -3e-4, N)? else {
            return Ok(true);
        };
        if states.len() < N {
            return Ok(true);
        }
        // RMS over two eight-cycle windows rejects alternating sign and the
        // second pole's initial decay. A fully decayed trace has zero energy.
        let energy = |end: usize| {
            states[end - 8..end]
                .iter()
                .map(|s| s.amplitude().powi(2))
                .sum::<f64>()
        };
        // Below ten timing ticks the quantized PFD pulses can sustain a
        // small limit cycle even for a damped pole.
        let late = energy(N);
        Ok(late > 8. * 1e-6_f64.powi(2) && late > energy(32))
    }
}

#[derive(Clone, Copy)]
struct Bracket {
    low: f64,
    high: f64,
}
impl Bracket {
    fn midpoint(self) -> f64 {
        self.low + (self.high - self.low) / 2.
    }
    fn refine(mut self, mut unstable: impl FnMut(f64) -> Result<bool>) -> Result<Self> {
        if unstable(self.low)? || !unstable(self.high)? {
            return Err(
                "current range must bracket a stable lower and unstable upper current".into(),
            );
        }
        for _ in 0..64 {
            if self.high - self.low <= 0.001 * self.low {
                return Ok(self);
            }
            // Bisect in log current for very wide brackets. A linear
            // search can exhaust 64 trials just approaching the threshold.
            // Separate square roots avoid overflow in low * high.
            let mid = if self.high > 4. * self.low {
                self.low.sqrt() * self.high.sqrt()
            } else {
                self.midpoint()
            };
            if unstable(mid)? {
                self.high = mid
            } else {
                self.low = mid
            }
        }
        Err("current threshold bisection did not converge".into())
    }
}

pub(super) fn verify(backend: &DigitalBackend, kind: Kind, range: Option<&str>) -> Result<()> {
    let (low, high) = range
        .unwrap_or("50,250")
        .split_once(',')
        .ok_or("--current-range requires LOW,HIGH in microamps")?;
    let range = Bracket {
        low: number("--current-range", low)?,
        high: number("--current-range", high)?,
    };
    if range.low <= 0. || range.high <= range.low {
        return Err("require 0 < lower current < upper current".into());
    }
    let bench = Bench::compile(backend, kind)?;
    let predicted = range.refine(|i| bench.floquet_unstable(i))?;
    let measured = range.refine(|i| bench.transient_unstable(i))?;
    let error = (predicted.midpoint() / measured.midpoint() - 1.).abs();
    let worst = (predicted.high / measured.low - 1.)
        .abs()
        .max((predicted.low / measured.high - 1.).abs());
    let name = match kind {
        Kind::Pll => "cp-pll",
        Kind::Dll => "dll",
    };
    if worst > 0.05 {
        return Err(
            format!("{name} instability threshold exceeds the 5% transient tolerance").into(),
        );
    }
    println!(
        "{name} floquet_threshold_uA={:.6} transient_threshold_uA={:.6} relative_error={error:.6e}",
        predicted.midpoint(),
        measured.midpoint()
    );
    println!("floquet_bracket_uA=[{:.6},{:.6}] transient_bracket_uA=[{:.6},{:.6}] worst_relative_error={worst:.6e}", predicted.low, predicted.high, measured.low, measured.high);
    Ok(())
}
