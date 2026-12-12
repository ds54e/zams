//! Persist the small streaming accumulator for each resolved measurement.
use super::{Reading, Result};

// Unversioned accumulators could integrate a fictitious ramp across a jump.
const VERSION: &[u8] = b"ZAMSMEAS2";

// Older DERIV AT checkpoints could retain a finite slope after a jump.
fn version(readings: &[Reading]) -> &'static [u8] {
    if readings
        .iter()
        .any(|r| matches!(r.accumulator.spec.kind, super::Kind::Deriv(..)))
    {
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
        r.prev = Some((float(&mut data)?, [float(&mut data)?, float(&mut data)?]));
        r.duration = float(&mut data)?;
        r.result = optional(&mut data)?;
        r.edges = [optional(&mut data)?, optional(&mut data)?];
        r.counts = [word(&mut data)?, word(&mut data)?];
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
        let legacy = bytes.strip_prefix(VERSION).unwrap();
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
}
