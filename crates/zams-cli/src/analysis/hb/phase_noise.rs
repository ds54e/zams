//! Phase spectra, white diffusion, band-limited timing jitter and DC-source pulling.
use super::{
    autonomous, quoted, scalar, Circuit, Flags, HarmonicBalance, LoadedDeck, Result, Table,
};
use crate::{analysis::lti, scaled::Scaled};
use std::{
    f64::consts::{PI, TAU},
    io::Write,
};
use zams_solve::floquet::PhaseDiffusion;

fn offsets(deck: &LoadedDeck, flags: &Flags) -> Result<Vec<f64>> {
    let values = super::frequencies(deck, flags, "--pnoise", "hbnoise")?;
    if values.iter().any(|v| !v.is_finite() || *v < 0.) {
        return Err("phase noise offsets must be nonnegative and finite".into());
    }
    Ok(values)
}

fn jitter_band(flags: &Flags, offsets: &[f64]) -> Result<Option<(f64, f64)>> {
    if let Some(s) = flags.get("--jitter-band") {
        let (lo, hi) = s
            .split_once(',')
            .ok_or("--jitter-band requires LO,HI in Hz")?;
        let (lo, hi) = (scalar(lo.trim())?, scalar(hi.trim())?);
        if !(lo >= 0. && hi > lo && hi.is_finite()) {
            return Err("--jitter-band requires finite 0 <= LO < HI".into());
        }
        return Ok(Some((lo, hi)));
    }
    let lo = offsets.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = offsets.iter().copied().fold(0., f64::max);
    Ok((hi > lo).then_some((lo, hi)))
}

// Integral of L(df) = (w/pi)/(w^2 + df^2), w = pi*c*f0^2.
// tan(atan(hi/w) - atan(lo/w)) = w*(hi-lo)/(w^2 + lo*hi).
// Keep products scaled: the integrated power can underflow even while its
// square root is representable. Both endpoints lie on the same side of DC.
fn integrated_jitter(
    noise: &PhaseDiffusion,
    lo: f64,
    hi: f64,
    diagnostics: &mut impl Write,
) -> Result<f64> {
    if noise.c == 0. {
        return Ok(0.);
    }
    let carrier = Scaled::new(noise.f0_hz);
    let width = Scaled::new(PI)
        .mul(Scaled::new(noise.c))
        .mul(carrier)
        .mul(carrier);
    let lower = Scaled::new(lo);
    if lo == 0. || (lower.exponent, lower.mantissa) < (width.exponent, width.mantissa) {
        writeln!(diagnostics, "warning: jitter band lower limit {lo:e} Hz is below the oscillator linewidth; integrated SSB power includes the carrier core")?;
    }
    let tangent = width
        .mul(Scaled::new(hi - lo))
        .div(width.mul(width).add(lower.mul(Scaled::new(hi))));
    // For x < 2^-27 the relative correction in atan(x) is below half an ULP.
    let angle = if tangent.exponent < -27 {
        tangent
    } else {
        Scaled::new(tangent.value().atan())
    };
    let phase_variance = angle.mul(Scaled::new(2. / PI));
    let (mantissa, exponent) = (phase_variance.mantissa, phase_variance.exponent);
    let phase_rms = Scaled::from_parts(
        (mantissa * 2_f64.powi(exponent.rem_euclid(2))).sqrt(),
        exponent.div_euclid(2),
    );
    let rms = phase_rms.div(Scaled::new(TAU)).div(carrier).value();
    if !rms.is_finite() {
        return Err("non-finite integrated HB jitter".into());
    }
    Ok(rms)
}

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
    pnoise: bool,
) -> Result<()> {
    for key in [
        "--tones",
        "--fund2",
        "--source",
        "--sideband",
        "--noise-truncation-tol",
    ] {
        if flags.contains_key(key) {
            return Err(format!(
                "{key} is incompatible with autonomous HB phase noise and sensitivity"
            )
            .into());
        }
    }
    if let Some(k) = flags.get("--top-k") {
        if !pnoise || crate::integer::<usize>(k)? != 0 {
            return Err("autonomous HB PNoise supports totals only (--top-k 0)".into());
        }
    }
    if !pnoise && (flags.contains_key("--frequency") || lti::sweep_override(flags)) {
        return Err("an offset grid requires --pnoise".into());
    }

    let flicker = pnoise && crate::periodic::noise::flicker(deck, flags, "hbnoise")?;
    if flicker && (flags.contains_key("--jitter-band") || flags.contains_key("--sens")) {
        return Err("flicker phase spectra do not support --jitter-band or --sens".into());
    }
    let circuit = deck.circuit()?;
    let grid = if pnoise {
        if !flicker {
            crate::periodic::noise::validate_hb(deck, &circuit)?;
        }
        if deck.rf.hb_readouts.get("hbnoise").is_some_and(|card| {
            card.source.is_some() || card.reference.is_some() || card.limit.is_some()
        }) {
            return Err(
                "autonomous HB PNoise does not support input references or sideband limits".into(),
            );
        }
        let grid = offsets(deck, flags)?;
        let band = jitter_band(flags, &grid)?;
        Some((grid, band))
    } else {
        None
    };
    let (_, hb, _) = autonomous::solve(deck, &circuit, flags, workers, &mut table.diagnostics)?;
    let f0 = hb.frequency_hz;
    if let (true, Some((offsets, _))) = (flicker, &grid) {
        return table.phase_spectrum(f0, offsets, |df| circuit.hb_auto_pnoise_at(&hb, df));
    }
    let mut columns = if pnoise {
        vec![
            "offset_hz",
            "l_dbc_per_hz",
            "f0_hz",
            "diffusion_s",
            "sigma_dT_s",
            "jitter_lo_hz",
            "jitter_hi_hz",
            "integrated_rms_jitter_s",
        ]
    } else {
        vec!["f0_hz"]
    };
    let suffixes = if let Some(list) = flags.get("--sens") {
        columns.extend(["source", "df0_dp", "units"]);
        sensitivity_fields(deck, &circuit, &hb, list, table.json)?
    } else {
        vec![String::new()]
    };
    table.columns(columns.into_iter().map(str::to_owned))?;
    let Some((grid, band)) = grid else {
        for fields in suffixes {
            table.row(&format!("{f0}{fields}"));
        }
        return Ok(());
    };
    let noise = circuit.hb_auto_pnoise(&hb)?;
    let period_jitter = noise.c.sqrt() / f0.sqrt();
    if !period_jitter.is_finite() {
        return Err("non-finite HB period jitter".into());
    }
    let limits = if let Some((lo, hi)) = band {
        format!(
            "{lo},{hi},{}",
            integrated_jitter(&noise, lo, hi, &mut table.diagnostics)?
        )
    } else if table.json {
        "null,null,null".into()
    } else {
        ",,".into()
    };
    for df in grid {
        let db = noise.l_dbc_per_hz(df)?;
        let level = if table.json && db == f64::NEG_INFINITY {
            "null".into()
        } else {
            db.to_string()
        };
        let prefix = format!("{df},{level},{f0},{},{period_jitter},{limits}", noise.c);
        for fields in &suffixes {
            table.row(&format!("{prefix}{fields}"));
        }
    }
    Ok(())
}

fn sensitivity_fields(
    deck: &LoadedDeck,
    circuit: &Circuit,
    hb: &HarmonicBalance,
    list: &str,
    json: bool,
) -> Result<Vec<String>> {
    let adjoint = circuit.hb_auto_adjoint(hb)?;
    list.split(',')
        .map(|source| {
            let label = source.trim().to_ascii_lowercase();
            let name = deck.element_name(&label)?;
            let gain = adjoint
                .source_sensitivities
                .get(name)
                .ok_or_else(|| format!("unknown independent DC source {source}"))?;
            let units = if circuit.branch(name).is_some() {
                "Hz/V"
            } else {
                "Hz/A"
            };
            let source = quoted(deck.display_name(name), json);
            Ok(format!(",{source},{gain},\"{units}\""))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn band_jitter_warns_only_below_the_linewidth() {
        let noise = PhaseDiffusion { c: 1., f0_hz: 1. };
        for (lo, warn) in [(PI / 2., true), (PI, false), (2. * PI, false)] {
            let mut diagnostics = Vec::new();
            integrated_jitter(&noise, lo, 10., &mut diagnostics).unwrap();
            assert_eq!(
                String::from_utf8(diagnostics)
                    .unwrap()
                    .contains("below the oscillator linewidth"),
                warn
            );
        }
    }

    #[test]
    fn band_jitter_retains_a_representable_rms_in_the_far_tail() {
        let noise = PhaseDiffusion {
            c: 1e-200,
            f0_hz: 1.,
        };
        let rms = integrated_jitter(&noise, 1e200, 2e200, &mut std::io::sink()).unwrap();
        // Far from the linewidth, 2*integral(L) = c*f0^2/lo on [lo,2lo].
        assert!((rms / (1e-200 / TAU) - 1.).abs() < 1e-14);
        let quiet = PhaseDiffusion { c: 0., f0_hz: 1. };
        assert_eq!(
            integrated_jitter(&quiet, 0., 1., &mut std::io::sink()).unwrap(),
            0.
        );
    }
}
