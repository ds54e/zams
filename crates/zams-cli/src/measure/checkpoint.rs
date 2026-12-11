//! Persist the small streaming accumulator for each resolved measurement.
use super::{Reading, Result};

pub(crate) fn encode(readings: &[Reading]) -> Vec<u8> {
    let mut data = Vec::new();
    for reading in readings {
        let r = &reading.accumulator;
        // Bind accumulated values to the fully elaborated definition (including
        // thresholds and windows). A changed representation fails closed.
        let spec = format!("{:?}", r.spec);
        data.extend((spec.len() as u64).to_le_bytes());
        data.extend(spec.as_bytes());
        let (time, samples) = r.prev.expect("measurement sampled at initial bias");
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
    data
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
