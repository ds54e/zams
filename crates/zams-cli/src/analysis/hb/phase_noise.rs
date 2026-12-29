//! Phase spectra, white diffusion, band-limited timing jitter and DC-source pulling.
#[path = "allan.rs"]
mod allan;
use super::{
    autonomous, quoted, scalar, Circuit, Flags, HarmonicBalance, LoadedDeck, Result, Table,
};
use crate::{analysis::lti, scaled::Scaled};
use std::{
    f64::consts::{PI, TAU},
    io::Write,
};
use zams_solve::floquet::PhaseDiffusion;

impl Table {
    // A transverse perturbation decays by rho in one period. Compare the
    // corresponding exponential rate in Hz with the entire requested band.
    pub(crate) fn warn_phase_band(
        &mut self,
        f0: f64,
        rho: f64,
        offsets: &[f64],
        band: Option<(f64, f64)>,
    ) {
        let decay = -rho.ln() / TAU * f0;
        let high = offsets
            .iter()
            .copied()
            .fold(band.map_or(0., |b| b.1), f64::max);
        if high > decay {
            self.phase_warning = Some(format!(
                "Phase noise offset {high:e} Hz exceeds the slowest transverse Floquet decay rate ({decay:e} Hz). The near-carrier model includes mean charge dynamics for bias filtering. The zero-offset diffusion alone may not predict jitter. Check individual paths with hb --autonomous --pxf."
            ));
        }
    }

    pub(in crate::analysis) fn emit_phase_warning(&mut self) -> Result<()> {
        if let Some(message) = self.phase_warning.take() {
            if crate::outcome::json() {
                crate::outcome::report().diagnostic("PHASE_NOISE_BAND", "warning", &message);
            }
            writeln!(std::io::stderr(), "warning: {message}")?;
        }
        Ok(())
    }
}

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
    let lo = crate::probe_core::minimum(offsets.iter().copied());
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
) -> Result<Vec<[f64; 3]>> {
    for key in ["--tones", "--fund2", "--source", "--sideband"] {
        if flags.contains_key(key) {
            return Err(format!(
                "{key} is incompatible with autonomous HB phase noise and sensitivity"
            )
            .into());
        }
    }
    let top = flags
        .get("--top-k")
        .map_or(Ok(0), |v| crate::integer::<usize>(v))?;
    if !pnoise
        && (flags.contains_key("--frequency")
            || lti::sweep_override(flags)
            || flags.contains_key("--top-k"))
    {
        return Err("an offset grid or --top-k requires --pnoise".into());
    }
    if !pnoise && flags.contains_key("--noise-truncation-tol") {
        return Err("--noise-truncation-tol requires HB PNoise".into());
    }
    let tolerance = pnoise
        .then(|| super::noise::truncation_tolerance(flags))
        .transpose()?;
    let flicker = pnoise && crate::periodic::noise::flicker(deck, flags, "hbnoise", true)?;
    let (circuit, typed) = deck.noise_circuit()?;
    if pnoise {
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
    }
    let (_, hb, _) = autonomous::solve_checked(
        deck,
        &circuit,
        flags,
        workers,
        &mut table.diagnostics,
        tolerance,
    )?;
    let f0 = hb.frequency_hz;
    let mut columns = if !pnoise {
        vec!["f0_hz"]
    } else if flicker {
        let mut cols = vec![
            "offset_hz",
            "l_dbc_per_hz",
            "f0_hz",
            "phase_psd",
            "flicker_phase_psd",
        ];
        if flags.contains_key("--jitter-band") {
            cols.extend(["jitter_lo_hz", "jitter_hi_hz", "integrated_rms_jitter_s"])
        }
        cols
    } else {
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
    };
    let suffixes = if let Some(list) = flags.get("--sens") {
        columns.extend(["source", "df0_dp", "units"]);
        sensitivity_fields(deck, &circuit, &hb, list, table.json)?
    } else {
        vec![String::new()]
    };
    if flags.contains_key("--allan") {
        columns.extend(["tau_s", "sigma_y"])
    }
    if top > 0 {
        columns.extend([
            "rank",
            "contributor",
            "kind",
            "sideband",
            "phase_psd_part",
            "others_psd",
        ])
    }
    table.columns(columns.into_iter().map(str::to_owned))?;
    let mut samples = Vec::new();
    if !pnoise {
        for fields in suffixes {
            table.row(&format!("{f0}{fields}"))
        }
        return Ok(samples);
    }
    let grid = offsets(deck, flags)?;
    let band =
        jitter_band(flags, &grid)?.filter(|_| !flicker || flags.contains_key("--jitter-band"));
    table.warn_phase_band(
        f0,
        circuit.hb_auto_adjoint(&hb)?.transverse_radius,
        &grid,
        band,
    );
    let model = if flicker {
        if band.is_some() || flags.contains_key("--allan") {
            circuit.hb_auto_frequency_noise(&hb)?
        } else {
            Default::default()
        }
    } else {
        let noise = circuit.hb_auto_pnoise(&hb)?;
        zams_solve::HbFrequencyNoise {
            h0: 2. * noise.c,
            laws: Vec::new(),
        }
    };
    let noise = PhaseDiffusion {
        c: model.h0 / 2.,
        f0_hz: f0,
    };
    let response = circuit.hb_phase_response(&hb)?;
    let period_jitter = if let Some(r) = response.as_ref().filter(|_| !flicker) {
        r.period_variance(false)?.0.sqrt()
    } else {
        noise.c.sqrt() / f0.sqrt()
    };
    if !period_jitter.is_finite() {
        return Err("non-finite HB period jitter".into());
    }
    let limits = if let Some((lo, hi)) = band {
        let rms = if let Some(r) = &response {
            if lo == 0. || lo < PI * noise.c * f0 * f0 {
                writeln!(table.diagnostics, "warning: jitter band lower limit {lo:e} Hz is below the oscillator linewidth; integrated SSB power includes the carrier core")?;
            }
            r.band_jitter(noise, lo, hi, flicker)?
        } else if flicker {
            allan::jitter(&model, f0, lo, hi, &mut table.diagnostics)?
        } else {
            integrated_jitter(&noise, lo, hi, &mut table.diagnostics)?
        };
        format!(",{lo},{hi},{rms}")
    } else if flicker {
        String::new()
    } else if table.json {
        ",null,null,null".into()
    } else {
        ",,,".into()
    };
    let taus = if let Some(list) = flags.get("--allan") {
        list.split(',')
            .map(|s| {
                let tau = scalar(s.trim())?;
                Ok(format!(",{tau},{}", allan::deviation(&model, f0, tau)?))
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        vec![String::new()]
    };
    let white = if !flicker && top > 0 && response.is_none() {
        circuit.hb_auto_white_parts(&hb)?
    } else {
        vec![]
    };
    let native = (top > 0).then(|| lti::OsdiNoiseNames::new(deck));
    for df in grid {
        let (db, total, details, parts) = if flicker {
            let (p, parts) = if let Some(r) = &response {
                r.phase_noise_at(df, top > 0)?
            } else if top > 0 {
                circuit.hb_auto_pnoise_parts(&hb, df)?
            } else {
                (circuit.hb_auto_pnoise_at(&hb, df)?, Vec::new())
            };
            (
                p.l_dbc_per_hz,
                p.phase_psd,
                format!("{},{}", p.phase_psd, p.flicker_phase_psd),
                parts,
            )
        } else {
            let (db, parts) = if let Some(r) = &response {
                r.white_noise_at(noise, df, top > 0)?
            } else {
                (noise.l_dbc_per_hz(df)?, Vec::new())
            };
            (
                db,
                2. * 10_f64.powf(db / 10.),
                format!("{},{period_jitter}", noise.c),
                parts,
            )
        };
        let ranks = if let Some(native) = &native {
            let mut powers = std::collections::BTreeMap::new();
            let density = if response.is_some() {
                parts.iter().map(|p| p.power).sum()
            } else {
                model.h0
            };
            for part in parts.iter().chain(&white) {
                let name = typed
                    .as_ref()
                    .map_or(part.contributor.as_ref(), |t| t.label(&part.contributor));
                let psd = if flicker {
                    part.power * (f0 / df).powi(2)
                } else if density == 0. {
                    0.
                } else {
                    part.power / density * total
                };
                *powers
                    .entry((deck.display_name(name), part.kind, part.sideband))
                    .or_default() += psd;
            }
            ranking(powers, top, total, table.json, native)?
        } else {
            vec![String::new()]
        };
        samples.push([df, total, db]);
        let level = if table.json && db == f64::NEG_INFINITY {
            "null".into()
        } else {
            db.to_string()
        };
        let prefix = format!("{df},{level},{f0},{details}{limits}");
        for fields in &suffixes {
            for tau in &taus {
                for rank in &ranks {
                    table.row(&format!("{prefix}{fields}{tau}{rank}"))
                }
            }
        }
    }
    Ok(samples)
}

fn ranking(
    powers: std::collections::BTreeMap<(&str, &str, i32), f64>,
    top: usize,
    total: f64,
    json: bool,
    native: &lti::OsdiNoiseNames<'_>,
) -> Result<Vec<String>> {
    let mut parts: Vec<_> = powers.into_iter().filter(|(_, p)| *p != 0.).collect();
    parts.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let sum = parts.iter().map(|p| p.1).sum::<f64>();
    if !sum.is_finite() || !total.is_finite() || (sum - total).abs() > 1e-8 * total {
        return Err(format!("unresolved phase PSD attribution: {sum:e} vs {total:e}").into());
    }
    if parts.is_empty() {
        let empty = if json { "null" } else { "" };
        return Ok(vec![format!(",{empty},{empty},{empty},{empty},0,0")]);
    }
    let others = parts.iter().skip(top).map(|p| p.1).sum::<f64>();
    Ok(parts
        .into_iter()
        .take(top)
        .enumerate()
        .map(|(i, ((label, kind, r), power))| {
            format!(
                ",{},{},{},{r},{power},{others}",
                i + 1,
                quoted(&native.label(label), json),
                quoted(kind, json)
            )
        })
        .collect())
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
