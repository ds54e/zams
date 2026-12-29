//! Translate the two frozen STA edge windows into one periodic aggressor.
use super::{
    input::{Activity, Dump, Pin, TimingPath},
    Result,
};
use std::fmt::Write as _;

// Time from the beginning of a linear ramp to the STA threshold.
pub fn lead(d: &Dump, rise: bool, width: f64) -> f64 {
    let fraction = d.threshold("input", rise);
    width * if rise { fraction } else { 1. - fraction }
}

// Find the first launch that repeats the entire set of clock phases.
// Advancing all clocks by the same elapsed time preserves their correlation.
pub fn phase_count<'a>(path: &TimingPath, pins: impl Iterator<Item = &'a Pin>) -> Result<u32> {
    let mut periods = Vec::new();
    for pin in pins {
        if let Activity::Clock(period) = pin.activity {
            if path.launch_period <= 0. || path.launch_clock.is_empty() || period <= 0. {
                return Err("missing launch or aggressor clock period".into());
            }
            if !pin.related_launch_clocks.contains(&path.launch_clock) {
                return Err(format!("unresolved clock relation for {}", pin.name).into());
            }
            periods.push(period);
        }
    }
    repeating_launches(path.launch_period, &periods)
}

fn repeating_launches(launch: f64, periods: &[f64]) -> Result<u32> {
    (1..=64)
        .find(|&n| {
            periods.iter().all(|&period| {
                let cycles = (f64::from(n) * launch / period).round();
                // Both periods are independently rounded to binary32 seconds.
                let candidate = cycles * period / f64::from(n);
                cycles >= 1. && (candidate / launch - 1.).abs() <= 2. * f64::from(f32::EPSILON)
            })
        })
        .ok_or_else(|| "clock phases do not repeat within 64 launches".into())
}

#[test]
fn shared_phase_sequence_repeats_only_after_all_clocks_align() {
    assert_eq!(repeating_launches(2., &[0.5]).unwrap(), 1);
    assert_eq!(repeating_launches(2., &[4.]).unwrap(), 2);
    assert_eq!(repeating_launches(2., &[4., 3.]).unwrap(), 6);
    let ns = |value: f32| f64::from(value * 1e-9_f32);
    for (launch, period, count) in [(10., 3., 3), (5., 3., 3), (6., 1.2, 1), (2.4, 0.8, 1)] {
        assert_eq!(
            repeating_launches(ns(launch), &[ns(period)]).unwrap(),
            count
        );
    }
    assert_eq!(
        repeating_launches(f64::from(3e-9_f32), &[f64::from(1e-9_f32)]).unwrap(),
        1
    );
    assert!(repeating_launches(2., &[3., 47.]).is_err());
    assert!(repeating_launches(2., &[0.50001]).is_err());
}

pub struct Clock {
    pub period: f64,
    pub estimated: bool,
    other_width: f64,
    // Separation between threshold crossings at the early and late corners.
    separation: [f64; 2],
}

impl Clock {
    pub fn from_pin(d: &Dump, pin: &Pin, rise: bool) -> Result<Option<Self>> {
        if matches!(pin.activity, Activity::Data) {
            return Ok(None);
        }
        let edge = |rise: bool| match pin.windows[usize::from(rise)].as_slice() {
            &[slew, lo, hi] if lo <= hi && slew > 0. => Ok((d.ramp(slew, rise), lo, hi)),
            _ => Err("missing or invalid clock edge window"),
        };
        let (width, lo, hi) = edge(rise)?;
        let (other_width, a, b) = edge(!rise)?;
        let (period, estimated) = match pin.activity {
            Activity::Clock(period) => (period, false),
            // Two exact phases alone do not prove a period. Keep a diagnostic
            // replay of the symmetric case, never a signoff or SDF result.
            Activity::Unknown if lo == hi && a == b => (2. * (a - lo).abs(), true),
            _ => return Err("missing clock period".into()),
        };
        if !period.is_finite() || period <= 0. || hi - lo >= period || b - a >= period {
            return Err("missing or ambiguous clock period".into());
        }
        let separation = [(a - lo).rem_euclid(period), (b - hi).rem_euclid(period)];
        for delta in separation {
            let gap = delta + lead(d, rise, width) - lead(d, !rise, other_width);
            if !(gap >= width && gap + other_width <= period) {
                return Err("overlapping clock ramps".into());
            }
        }
        Ok(Some(Self {
            period,
            estimated,
            other_width,
            separation,
        }))
    }

    // Repeat both edges through the requested horizon, including edges before launch
    // that set the initial charge on the victim. Return the first omitted
    // ramp start so a delayed endpoint can extend the replay if needed.
    pub fn stamp(
        &self,
        cards: &mut String,
        node: &str,
        d: &Dump,
        (rise, at, width, swing): (bool, f64, f64, f64),
        fraction: f64,
        until: f64,
    ) -> Result<f64> {
        let period = self.period;
        let cycles = (until / period).ceil();
        if cycles > 4096. {
            return Err("too many clock cycles in transient".into());
        }
        let [early, late] = self.separation;
        let delta = early + fraction * (late - early);
        let first = (at - lead(d, rise, width)).rem_euclid(period) - period;
        let second = first + delta + lead(d, rise, width) - lead(d, !rise, self.other_width);
        let (low, high) = if rise { (0., swing) } else { (swing, 0.) };
        write!(cards, "V{node} {node} 0 PWL(")?;
        let mut initial = true;
        // Include the cycle straddling zero and the next omitted edge.
        for cycle in 0..=cycles as u32 + 2 {
            for (phase, duration, from, to) in [
                (first, width, low, high),
                (second, self.other_width, high, low),
            ] {
                let t = phase + f64::from(cycle) * period;
                let end = t + duration;
                if end <= 0. {
                    continue;
                }
                if initial {
                    let value = from + (to - from) * (-t / duration).max(0.);
                    write!(cards, "0 {value:e}")?;
                    initial = false;
                }
                if t > until {
                    cards.push_str(")\n");
                    return Ok(t);
                }
                if t > 0. {
                    write!(cards, " {t:e} {from:e}")?;
                }
                write!(cards, " {end:e} {to:e}")?;
            }
        }
        Err("invalid clock phase".into())
    }
}
