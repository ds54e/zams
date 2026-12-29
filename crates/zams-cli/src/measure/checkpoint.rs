//! Persist the small streaming accumulator for each resolved measurement.
use super::{Kind, Reading, Result};
use crate::{
    probe_core::{Extrema, Reduction, WindowIntegral},
    scaled::Scaled,
};

// Unversioned accumulators could integrate a fictitious ramp across a jump.
const VERSION: &[u8] = b"ZAMSMEAS2";

fn average(kind: &Kind) -> bool {
    matches!(kind, Kind::Window(Reduction::Avg, ..))
}

fn version(readings: &[Reading]) -> &'static [u8] {
    if readings.iter().any(|r| match &r.accumulator.spec.kind {
        Kind::When(e, rhs) | Kind::FindWhen(_, e, rhs) | Kind::DerivWhen(_, e, rhs) => {
            rhs.is_some() || e.probe.negative.is_some()
        }
        Kind::Delay(a, b) => [a, b].iter().any(|t| t.probe().is_some_and(|p| p.negative.is_some())),
        _ => false,
    }) {
        // Older WHEN state stored the unevaluated RHS probe. Neither that
        // state nor differential edge counts can recover terminal roundoff.
        b"ZAMSMEAS7"
    } else if readings.iter().any(|r| average(&r.accumulator.spec.kind)) {
        // The accumulated area alone cannot recover the range of segment means.
        b"ZAMSMEAS6"
    } else if readings.iter().any(|r| {
        let spec = r.accumulator.spec;
        spec.analysis == "ac"
            || matches!(&spec.kind, Kind::Window(op, ..) if !matches!(op, Reduction::Integ | Reduction::Avg))
    }) {
        // Preserve AC gaps, extremum coordinates and scaled RMS sums.
        b"ZAMSMEAS5"
    } else if readings.iter().any(|r| {
        matches!(r.accumulator.spec.kind, Kind::Delay(..))
            || r.accumulator.spec.uses_scaled_window()
    }) {
        // Older checkpoints lost fractional delays and out-of-range areas.
        b"ZAMSMEAS4"
    } else if readings
        .iter()
        .any(|r| matches!(r.accumulator.spec.kind, Kind::Deriv(..)))
    {
        // Older DERIV AT checkpoints could retain a finite slope after a jump.
        b"ZAMSMEAS3"
    } else {
        VERSION
    }
}

pub(crate) fn encode(readings: &[Reading]) -> Result<Vec<u8>> {
    if readings.is_empty() {
        return Ok(Vec::new());
    }
    let mut data = version(readings).to_vec();
    for reading in readings {
        let r = &reading.accumulator;
        // Never resume a partial result after a malformed time sequence.
        if let Some(reason) = r.invalid_time {
            return Err(
                format!("cannot checkpoint measurement {}: {reason}", reading.name()).into(),
            );
        }
        // Bind accumulated values to the fully elaborated definition (including
        // thresholds and windows). A changed representation fails closed.
        let spec = format!("{:?}", r.spec);
        data.extend((spec.len() as u64).to_le_bytes());
        data.extend(spec.as_bytes());
        let (time, samples) = r.prev.ok_or_else(|| {
            format!(
                "cannot checkpoint measurement {:?} before its first sample",
                reading.name()
            )
        })?;
        for v in [time, samples[0], samples[1], r.duration] {
            data.extend(v.to_le_bytes());
        }
        for v in [r.result, r.edges[0], r.edges[1]] {
            data.push(v.is_some() as u8);
            if let Some(v) = v {
                data.extend(v.to_le_bytes());
            }
        }
        for c in r.counts {
            data.extend(c.to_le_bytes());
        }
        if matches!(r.spec.kind, Kind::Delay(..)) {
            for delta in r.edge_residuals {
                data.extend(delta.to_le_bytes());
            }
        }
        if r.spec.analysis == "ac" {
            data.extend(reading.prev_defined.map(u8::from));
        }
        if r.spec.uses_scaled_window() {
            data.push(r.window.integral.is_some() as u8);
            if let Some(window) = &r.window.integral {
                for value in [window.length, window.area] {
                    data.extend(value.mantissa.to_le_bytes());
                    data.extend(i16::try_from(value.exponent)?.to_le_bytes());
                }
                if window.length.mantissa != 0. && average(&r.spec.kind) {
                    let (lo, hi) = window
                        .mean_bounds
                        .ok_or("missing measurement average bounds")?;
                    data.extend(lo.to_le_bytes());
                    data.extend(hi.to_le_bytes());
                }
            }
        } else if matches!(r.spec.kind, Kind::Window(..)) {
            data.push(r.window.extrema.is_some() as u8);
            if let Some(e) = r.window.extrema {
                for v in [e.min.0, e.min.1, e.max.0, e.max.1] {
                    data.extend(v.to_le_bytes());
                }
            }
        }
    }
    Ok(data)
}

pub(crate) fn restore(readings: &mut [Reading], mut data: &[u8]) -> Result<()> {
    fn word(data: &mut &[u8]) -> Result<u64> {
        Ok(u64::from_le_bytes(
            data.split_off(..8)
                .ok_or("truncated measurement state")?
                .try_into()?,
        ))
    }
    fn float(data: &mut &[u8]) -> Result<f64> {
        Ok(f64::from_bits(word(data)?))
    }
    fn scaled(data: &mut &[u8]) -> Result<Scaled> {
        let mantissa = float(data)?;
        let exponent = i16::from_le_bytes(
            data.split_off(..2)
                .ok_or("truncated measurement state")?
                .try_into()?,
        )
        .into();
        Ok(Scaled { mantissa, exponent })
    }
    fn optional(data: &mut &[u8]) -> Result<Option<f64>> {
        match data.split_off_first() {
            Some(0) => Ok(None),
            Some(1) => Ok(Some(float(data)?)),
            _ => Err("invalid measurement state".into()),
        }
    }
    if !readings.is_empty() {
        data = data
            .strip_prefix(version(readings))
            .ok_or("incompatible checkpoint .meas version")?;
    }
    for reading in readings {
        let r = &mut reading.accumulator;
        let n = usize::try_from(word(&mut data)?)?;
        if data.split_off(..n) != Some(format!("{:?}", r.spec).as_bytes()) {
            return Err("checkpoint .meas definition mismatch".into());
        }
        r.invalid_time = None;
        r.prev = Some((float(&mut data)?, [float(&mut data)?, float(&mut data)?]));
        r.duration = float(&mut data)?;
        r.result = optional(&mut data)?;
        r.edges = [optional(&mut data)?, optional(&mut data)?];
        r.counts = [word(&mut data)?, word(&mut data)?];
        if matches!(r.spec.kind, Kind::Delay(..)) {
            r.edge_residuals = [float(&mut data)?, float(&mut data)?];
        }
        if r.spec.analysis == "ac" {
            for flag in &mut reading.prev_defined {
                *flag = match data.split_off_first() {
                    Some(0) => false,
                    Some(1) => true,
                    _ => return Err("invalid AC measurement state".into()),
                };
            }
        }
        if r.spec.uses_scaled_window() {
            r.window.integral = match data.split_off_first() {
                Some(0) => None,
                Some(1) => {
                    let length = scaled(&mut data)?;
                    let area = scaled(&mut data)?;
                    let mean_bounds = if length.mantissa != 0. && average(&r.spec.kind) {
                        let (lo, hi) = (float(&mut data)?, float(&mut data)?);
                        if lo.is_nan() || hi.is_nan() || lo > hi {
                            return Err("invalid measurement average bounds".into());
                        }
                        Some((lo, hi))
                    } else {
                        None
                    };
                    Some(WindowIntegral {
                        length,
                        area,
                        mean_bounds,
                    })
                }
                _ => return Err("invalid measurement window".into()),
            };
        } else if matches!(r.spec.kind, Kind::Window(..)) {
            r.window.extrema = match data.split_off_first() {
                Some(0) => None,
                Some(1) => Some(Extrema {
                    min: (float(&mut data)?, float(&mut data)?),
                    max: (float(&mut data)?, float(&mut data)?),
                }),
                _ => return Err("invalid measurement extrema".into()),
            };
        }
    }
    if !data.is_empty() {
        return Err("checkpoint .meas count mismatch".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::measure::Measure;
    use zams_solve::CircuitBuilder;

    #[test]
    fn issue_2138_restart_requires_projected_expression_thresholds() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let a = builder.node("a");
        builder.node("b");
        let circuit = builder.build()?;
        let spec = Measure::parse(
            "tran m when v(a)='v(b)+1' rise=1",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        let mut original = [spec.start(&circuit)?];
        original[0].sample(0., |n| if n == a { 0.5 } else { 0. });
        let image = encode(&original)?;
        let mut resumed = [spec.start(&circuit)?];
        let mut legacy = image.clone();
        for version in b'2'..=b'6' {
            legacy[VERSION.len() - 1] = version;
            let err = restore(&mut resumed, &legacy).unwrap_err();
            assert!(err
                .to_string()
                .contains("incompatible checkpoint .meas version"));
        }
        restore(&mut resumed, &image)?;
        for rows in [&mut original, &mut resumed] {
            rows[0].sample(2., |n| if n == a { 1.5 } else { 0. });
            assert_eq!(rows[0].finish()?.1, 1.);
        }
        assert_eq!(encode(&original)?, encode(&resumed)?);
        Ok(())
    }

    #[test]
    fn restart_retains_crossing_offsets_and_scaled_window_sums() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        builder.node("n");
        let circuit = builder.build()?;
        let base = 2_f64.powi(52);
        for (op, samples, expected) in [
            ("trig v(n) val=.75 targ v(n) val=1.25", [0., 1., 2.], 0.5),
            ("avg v(n)", [1e308, 1e308, 1e308], 1e308),
        ] {
            let spec = Measure::parse(
                &format!("tran m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut original = [spec.start(&circuit)?];
            original[0].record(base, [samples[0]; 2]);
            original[0].record(base + 1., [samples[1]; 2]);
            let image = encode(&original)?;
            let mut resumed = [spec.start(&circuit)?];
            restore(&mut resumed, &image)?;
            for rows in [&mut original, &mut resumed] {
                rows[0].record(base + 2., [samples[2]; 2]);
                assert_eq!(rows[0].finish()?.1, expected, "{op}");
            }
            assert_eq!(encode(&original)?, encode(&resumed)?);
        }
        Ok(())
    }

    #[test]
    fn backward_time_cannot_be_checkpointed_as_a_valid_area() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        builder.node("n");
        let circuit = builder.build()?;
        let spec = Measure::parse(
            "tran area integ v(n)",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        let mut readings = [spec.start(&circuit)?];
        readings[0].record(0., [0.; 2]);
        readings[0].record(2., [2.; 2]);
        let image = encode(&readings)?;
        readings[0].record(1., [1.; 2]);
        assert!(encode(&readings)
            .unwrap_err()
            .to_string()
            .contains("decreasing"));
        restore(&mut readings, &image)?;
        assert_eq!(readings[0].finish()?.1, 2.);
        Ok(())
    }

    #[test]
    fn legacy_derivative_at_a_jump_cannot_resume() -> Result<()> {
        let spec = Measure::parse(
            "tran d deriv v(n) at=1",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        let mut builder = CircuitBuilder::new();
        builder.node("n");
        let circuit = builder.build()?;
        let mut readings = [spec.start(&circuit)?];
        assert!(encode(&readings)
            .unwrap_err()
            .to_string()
            .contains("before its first sample"));
        readings[0].record(0., [0., 0.]);
        readings[0].record(1., [1., 0.]);
        let mut old = encode(&readings)?;
        old[..VERSION.len()].copy_from_slice(VERSION);
        assert!(restore(&mut [spec.start(&circuit)?], &old).is_err());
        Ok(())
    }

    #[test]
    fn unversioned_ramp_sum_cannot_resume_a_held_cell_measurement() -> Result<()> {
        let spec = Measure::parse("tran area integ v(n)", str::to_owned, str::to_owned, |s| {
            Ok(s.parse()?)
        })?;
        let mut builder = CircuitBuilder::new();
        builder.node("n");
        let circuit = builder.build()?;
        let mut readings = [spec.start(&circuit)?];
        // The old sampler joined consecutive endpoints by a ramp.
        readings[0].record(0., [0., 0.]);
        readings[0].record(1., [2., 0.]);
        assert_eq!(readings[0].finish()?.1, 1.);
        let bytes = encode(&readings)?;
        let legacy = bytes.strip_prefix(version(&readings)).unwrap();
        let mut resumed = [spec.start(&circuit)?];
        assert!(restore(&mut resumed, legacy)
            .unwrap_err()
            .to_string()
            .contains("incompatible checkpoint .meas version"));
        assert!(resumed[0].value().is_none());
        assert!(encode(&[])?.is_empty());
        restore(&mut [], &[])?;
        Ok(())
    }

    #[test]
    fn restart_preserves_clipped_extrema_and_scaled_rms() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        builder.node("n");
        let circuit = builder.build()?;
        for (op, expected) in [
            ("max_at", 2.),
            ("min_at", 3.5),
            ("pp", 1.),
            ("rms", (26_f64 / 9.).sqrt()),
        ] {
            let spec = Measure::parse(
                &format!("tran m {op} v(n) from=0.5 to=3.5"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut original = [spec.start(&circuit)?];
            for (t, x) in [(0., 0.), (1., 2.), (2., 2.)] {
                original[0].record(t, [x, 0.]);
            }
            let mut resumed = [spec.start(&circuit)?];
            restore(&mut resumed, &encode(&original)?)?;
            for rows in [&mut original, &mut resumed] {
                rows[0].record(3.5, [1., 0.]);
                let value = rows[0].finish()?.1;
                assert!((value - expected).abs() < 1e-14, "{op}: {value}");
            }
            assert_eq!(encode(&original)?, encode(&resumed)?);
        }
        Ok(())
    }

    #[test]
    fn restart_preserves_a_phase_gap_before_a_nonzero_phasor() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        builder.node("n");
        let circuit = builder.build()?;
        let spec = Measure::parse(
            "ac m find vp(n) at=1.5",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        let mut original = [spec.start(&circuit)?];
        original[0].record_ac(1., [None, Some(0.)]);
        let mut resumed = [spec.start(&circuit)?];
        restore(&mut resumed, &encode(&original)?)?;
        for rows in [&mut original, &mut resumed] {
            rows[0].record_ac(2., [Some(90.), Some(0.)]);
            assert_eq!(rows[0].finish()?.1, 90.);
        }
        assert_eq!(encode(&original)?, encode(&resumed)?);
        Ok(())
    }
}
