//! Project AC gradients onto the same standardized draws used by DC mismatch.
use super::{
    dcmatch::{Axis, Changes, PairedValues, Projection},
    screening::{campaign_rank::Ranking, DeviceRank},
    *,
};
use std::collections::BTreeSet;
use zams_solve::{
    AcMismatchParameter as Parameter, AcMismatchPoint, AcMismatchPolar, Complex64,
    DcMismatchParameter, IqImbalance, Node, StbMetric, StbMismatch, XfPath, XfSource,
};

pub(super) const HELP: &str = "Estimate first-order AC mismatch at zero statistical draw.
  --probe EXPR          v(p), v(p,n), or i(branch). Overrides the Spectre card output.
  --probe rank(spec,corner,sigma_mc,n_runs,EXPR)  Rank device contributions to magnitude variance.
Device sigma is the signed square root of its contribution. --top-k applies after grouping.
  --start HZ [--stop HZ --points N --scale lin|log]  Override the frequency grid.
  --h VALUE             Elaboration half-step in standard deviations (default 0.001).
Uses deck AC excitations and the .ac grid or a named Spectre acmatch sweep.
Physical axes include R, C, L, K, controlled gains, diode Rs and switch Ron/Roff.
Each frequency and draw reports the nominal phasor, signed complex sensitivity,
Cartesian covariance, complex RMS and magnitude, dB and phase (degrees) sigmas.
Polar sigmas are empty in CSV and null in JSON at an output null
or within 1e-12 of the largest individual AC contribution at the probe.
Select one paired transfer ratio to replace deck AC excitations at the same output.
  --cmrr VP,VN                 Common mode / differential mode
  --psrr VDD,VP,VN             Supply / differential mode (or VDD,VIN for single-ended)
  --num-source A --den-source B   Unit drive A / unit drive B
Paired rows add linear rejection_floor, iq_gain_db and iq_phase_error_deg (+90° ideal).";

pub(super) const STB_HELP: &str = "Project bidirectional Tian loop stability mismatch.
  --probe Vprobe        Override the zero-volt loop probe from .stb
  --start HZ [--stop HZ --points N --scale lin|log]  Override the .stb sweep.
  --h VALUE             Elaboration half-step in standard deviations (default 0.001)
Use increasing frequencies resolving each crossing with less than half a turn per step.
Reports nominal and sigma for unity gain frequency (Hz), phase margin (degrees) and gain
margin (dB), with each draw's signed sensitivity and contribution to variance.
Use the lowest phase margin and its unity gain frequency, and the lowest gain margin.
Missing crossings give empty CSV fields or JSON null.";

// The flat element exposes a rectangular phasor. The solver retains the
// original signed magnitude and the card phase even at zero magnitude.
pub(super) fn drive_coordinates(
    c: &Circuit,
    hz: f64,
    names: impl IntoIterator<Item = String>,
) -> Result<BTreeMap<String, f64>> {
    let parameters: Vec<_> = names.into_iter().map(Parameter::Primitive).collect();
    let ground = (zams_solve::GROUND, zams_solve::GROUND);
    let basis = c
        .ac_mismatch(&[hz], ground, &parameters, &[&[][..]], None, &Backend::Auto)
        .map_err(crate::outcome::execution)?;
    Ok(basis.parameters.into_iter().collect())
}

pub(super) fn resolve_drives(c: &Circuit, hz: f64, sides: &mut [(Changes, Changes)]) -> Result<()> {
    let names: BTreeSet<_> = sides
        .iter()
        .flat_map(|(a, b)| a.drives.keys().chain(b.drives.keys()).cloned())
        .collect();
    if names.is_empty() {
        return Ok(());
    }
    let nominal = drive_coordinates(c, hz, names)?;
    for side in sides.iter_mut().flat_map(|(a, b)| [a, b]) {
        for (axis, value) in std::mem::take(&mut side.drives) {
            let center = nominal[&axis];
            if center != value {
                side.axes.insert(Axis::Primitive(axis), (center, value));
            }
        }
    }
    Ok(())
}

type Drive = (XfSource, Complex64);
pub(super) type Ratio = [Vec<Drive>; 2];

pub(super) fn ratio(deck: &LoadedDeck, flags: &Flags) -> Result<Option<Ratio>> {
    let drive = |name: &str, weight| -> Result<Drive> {
        let name = deck.element_name(name.trim())?;
        let (source, voltage, _) = deck
            .independent_sources()
            .find(|(source, _, _)| source.eq_ignore_ascii_case(name))
            .ok_or_else(|| format!("unknown independent source {name}"))?;
        let source = if voltage {
            XfSource::Voltage(source.to_owned())
        } else {
            XfSource::Current(source.to_owned())
        };
        Ok((source, Complex64::new(weight, 0.)))
    };
    let inputs = |p, n| -> Result<_> {
        let pair = vec![drive(p, 0.5)?, drive(n, -0.5)?];
        if pair[0].0 == pair[1].0 {
            return Err("differential drive requires distinct sources".into());
        }
        Ok(pair)
    };
    Ok(Some(
        match (
            flags.get("--cmrr"),
            flags.get("--psrr"),
            flags.get("--num-source"),
            flags.get("--den-source"),
        ) {
            (None, None, None, None) => return Ok(None),
            (Some(cm), None, None, None) => {
                let (p, n) = cm.split_once(',').ok_or("--cmrr requires VP,VN")?;
                [vec![drive(p, 1.)?, drive(n, 1.)?], inputs(p, n)?]
            }
            (None, Some(ps), None, None) => {
                let (supply, input) = ps
                    .split_once(',')
                    .ok_or("--psrr requires VDD,VP,VN or VDD,VIN")?;
                let den = match input.split_once(',') {
                    Some((p, n)) => inputs(p, n)?,
                    None => vec![drive(input, 1.)?],
                };
                [vec![drive(supply, 1.)?], den]
            }
            (None, None, Some(a), Some(b)) => [vec![drive(a, 1.)?], vec![drive(b, 1.)?]],
            _ => return Err("select --cmrr, --psrr, or both --num-source and --den-source".into()),
        },
    ))
}

pub(super) fn ac_parameters(parameters: Vec<DcMismatchParameter>) -> Vec<Parameter> {
    parameters
        .into_iter()
        .map(|p| match p {
            DcMismatchParameter::Primitive(n) => Parameter::Primitive(n),
            DcMismatchParameter::Osdi(s) => s.into(),
        })
        .collect()
}

// The mismatch solver starts at the requested grid. Recover the phase
// branch and orientation at its refined crossing.
fn align_phase_margin(
    c: &Circuit,
    probe: &str,
    workers: usize,
    backend: &Backend,
    r: &mut StbMismatch,
) -> Result<()> {
    if let (Some(unity), Some(pm)) = (&r.unity_gain_hz, &mut r.phase_margin_deg) {
        let mut trace = lti::StabilityTrace::default();
        trace.batch(
            &[unity.value],
            |hz| c.stb_sweep_with_workers(hz, probe, workers, backend),
            |_, _| {},
        )?;
        // Match the solver's crossing direction before comparing turns.
        // At an exact grid hit use the local logarithmic gain slope.
        let rising = r
            .points
            .iter()
            .rev()
            .find(|p| p.frequency_hz <= unity.value)
            .is_some_and(|p| {
                if p.frequency_hz == unity.value {
                    (p.d_t_d_omega / p.return_ratio).re > 0.
                } else {
                    p.return_ratio.abs() < 1.
                }
            });
        let (margin, reversed) = trace.margin_at_unity(rising)?;
        // The solver orients rising crossings outward. Reflect the nominal
        // and signed projections together when the trace chooses the other
        // orientation at a resonant entry or a later passband.
        if reversed != rising {
            pm.value = -pm.value;
            for value in pm.derivatives.iter_mut().chain(&mut pm.sensitivities) {
                *value = -*value;
            }
        }
        pm.value += 360. * ((margin - pm.value) / 360.).round();
    }
    Ok(())
}

// The solver refines the first simple crossing of each kind. Reuse its
// samples to locate later brackets, then refine only those intervals with
// the same draws and correlation. Compare margins after phase alignment.
pub(super) fn lowest_refined_margins(
    c: &Circuit,
    (probe, grid): (&str, &[f64]),
    parameters: &[Parameter],
    columns: &[Vec<(usize, f64)>],
    correlation: Option<&[Vec<f64>]>,
    workers: usize,
    backend: &Backend,
) -> Result<StbMismatch> {
    fn lower(new: &Option<StbMetric>, old: &Option<StbMetric>) -> bool {
        matches!((new, old), (Some(a), Some(b)) if a.value < b.value)
    }

    let solve = |hz: &[f64]| -> Result<StbMismatch> {
        let mut r = c
            .stb_refined_margins(hz, probe, parameters, columns, correlation, backend)
            .map_err(crate::outcome::execution)?;
        align_phase_margin(c, probe, workers, backend, &mut r)?;
        Ok(r)
    };
    let mut best = solve(grid)?;
    let mut trace = lti::StabilityTrace::default();
    for (i, p) in best.points.iter().enumerate() {
        let [.., unity, _, _, gain] = trace.sample(p.frequency_hz, p.return_ratio)?;
        if i == 0 {
            continue;
        }
        let left = grid[i - 1];
        let later_unity =
            unity.is_some() && best.unity_gain_hz.as_ref().is_some_and(|u| u.value <= left);
        let later_phase = best.phase_crossing_hz.is_some_and(|f| f <= left)
            && gain.is_some_and(|db| {
                // In the stop band, roundoff alone can flip the phase across
                // the negative real axis. Refine such a bracket only if its
                // interpolated margin could improve on the current minimum.
                let peak = best.points[i - 1]
                    .return_ratio
                    .abs()
                    .max(p.return_ratio.abs());
                peak > lti::BRIDGE_ROUNDOFF
                    || best.gain_margin_db.as_ref().is_some_and(|m| db < m.value)
            });
        if !later_unity && !later_phase {
            continue;
        }
        let candidate = solve(&grid[i - 1..=i])?;
        if later_unity && lower(&candidate.phase_margin_deg, &best.phase_margin_deg) {
            best.unity_gain_hz = candidate.unity_gain_hz;
            best.phase_margin_deg = candidate.phase_margin_deg;
        }
        if later_phase && lower(&candidate.gain_margin_db, &best.gain_margin_db) {
            best.phase_crossing_hz = candidate.phase_crossing_hz;
            best.gain_margin_db = candidate.gain_margin_db;
        }
    }
    Ok(best)
}

pub(super) fn stability(
    c: &Circuit,
    probe: &str,
    grid: &[f64],
    draws: Projection,
    workers: usize,
    table: &mut Table,
) -> Result<()> {
    let parameters = ac_parameters(draws.parameters);
    let correlation = draws.correlation.as_deref();
    let tian = |hz: &[f64]| c.stb_sweep_with_workers(hz, probe, workers, &Backend::Auto);
    let metrics = if parameters.is_empty() {
        let [unity, phase, _, gain] = lti::StabilityTrace::lowest_margins(grid, tian)?;
        [unity, phase, gain].map(|v| {
            v.map(|value| StbMetric {
                value,
                sigma: 0.,
                derivatives: Vec::new(),
                sensitivities: vec![0.; draws.labels.len()],
            })
        })
    } else {
        let r = lowest_refined_margins(
            c,
            (probe, grid),
            &parameters,
            &draws.columns,
            correlation,
            workers,
            &Backend::Auto,
        )?;
        [r.unity_gain_hz, r.phase_margin_deg, r.gain_margin_db]
    };
    table.columns(
        [
            "metric",
            "nominal",
            "sigma",
            "draw",
            "variance",
            "sensitivity",
            "contribution",
        ]
        .map(str::to_owned),
    )?;
    let names = ["unity_gain_hz", "phase_margin_deg", "gain_margin_db"];
    for (name, metric) in names.into_iter().zip(metrics) {
        let Some(m) = metric else {
            let missing = table.missing();
            for label in draws
                .labels
                .iter()
                .take(table.screening_limit.unwrap_or(usize::MAX))
            {
                table.screening_row(
                    format_args!(r#""{name}",{missing},{missing},{label}"#),
                    [None; 3],
                );
            }
            continue;
        };
        let variance = m.sigma * m.sigma;
        let shares: Vec<_> = (0..m.sensitivities.len())
            .map(|i| contribution(&m.sensitivities, correlation, i))
            .collect();
        if !variance.is_finite() || shares.iter().any(|s| !s.is_finite()) {
            return Err("non-finite STB variance contribution".into());
        }
        let totals = table.screening_fields([m.value, m.sigma].map(Some));
        let rows = draws.labels.iter().zip(m.sensitivities).zip(shares);
        for ((label, s), share) in table.contributors(rows, |(_, share)| *share) {
            table.screening_row(
                format_args!(r#""{name}",{totals},{label}"#),
                [variance, s, share].map(Some),
            );
        }
    }
    Ok(())
}

pub(super) fn contribution(s: &[f64], correlation: Option<&[Vec<f64>]>, i: usize) -> f64 {
    s[i] * correlation.map_or(s[i], |r| r[i].iter().zip(s).map(|(rho, v)| rho * v).sum())
}

pub(super) fn report(
    c: &Circuit,
    pair: (Node, Node),
    grid: &[f64],
    draws: Projection,
    ratio: Option<Ratio>,
    workers: usize,
    table: &mut Table,
) -> Result<()> {
    let extra: &[&str] = if ratio.is_some() {
        &["rejection_floor", "iq_gain_db", "iq_phase_error_deg"]
    } else {
        &[]
    };
    if draws.rank.is_some() {
        DeviceRank::columns(table, &["frequency_hz"])?;
    } else {
        table.columns(
            [
                "frequency_hz",
                "draw",
                "nominal_real",
                "nominal_imag",
                "sensitivity_real",
                "sensitivity_imag",
                "cov_rr",
                "cov_ri",
                "cov_ir",
                "cov_ii",
                "rms",
                "sigma_mag",
                "sigma_db",
                "sigma_phase_deg",
            ]
            .into_iter()
            .chain(extra.iter().copied())
            .map(str::to_owned),
        )?;
    }
    let parameters = ac_parameters(draws.parameters);
    let mut index = 0;
    let mut merge =
        |p: &mut AcMismatchPoint, mut numerator: Option<&mut AcMismatchPoint>| -> Result<()> {
            if !draws.paired.is_empty() {
                for (i, values) in &draws.paired {
                    p.sensitivities[*i] = values.output[index];
                    if let Some(a) = &mut numerator {
                        a.sensitivities[*i] = values.numerator[index];
                    }
                }
                statistics(p, draws.lower.as_deref())?;
                index += 1;
            }
            Ok(())
        };
    if let Some([num, den]) = ratio {
        let mut emit =
            |mut q: AcMismatchPoint, mut a: AcMismatchPoint, b: Complex64, iq| -> Result<()> {
                merge(&mut q, Some(&mut a))?;
                if let Some(rank) = &draws.rank {
                    magnitude_rank(table, rank, &q, draws.correlation.as_deref());
                    return Ok(());
                }
                // Combine the numerator columns before applying correlation. Ratio
                // RMS also includes denominator changes when the nominal leaks.
                let mut leakage = a.output.abs();
                if draws.paired.is_empty() {
                    leakage = leakage.hypot(a.rms);
                } else {
                    for s in dcmatch::components(&a.sensitivities, draws.lower.as_deref()) {
                        leakage = leakage.hypot(s.abs());
                    }
                }
                let floor = (leakage > 0.)
                    .then(|| b.abs() / leakage)
                    .filter(|v| v.is_finite());
                ratio_rows(table, &draws.labels, q, floor, iq);
                Ok(())
            };
        if parameters.is_empty() {
            let xf = c
                .xf_sweep_with_workers(grid, pair, workers, &Backend::Auto)
                .map_err(crate::outcome::execution)?;
            return nominal_ratios(xf, &[num, den], |hz, q, a, b, iq| {
                emit(
                    nominal(hz, q, draws.labels.len()),
                    nominal(hz, a, draws.labels.len()),
                    b,
                    iq,
                )
            });
        }
        let paths = [&num, &den].map(|excitation| XfPath {
            excitation,
            output: pair,
        });
        let result = c
            .ac_ratio_mismatch(
                grid,
                paths,
                &parameters,
                &draws.columns,
                draws.correlation.as_deref(),
                &Backend::Auto,
            )
            .map_err(crate::outcome::execution)?;
        for p in result.points {
            emit(p.ratio, p.numerator, p.denominator.output, p.iq)?;
        }
        return Ok(());
    }
    // Limit intermediate derivative storage on large primitive sweeps.
    let batch = if c.traits().osdi || parameters.is_empty() {
        grid.len()
    } else {
        workers
    };
    for frequencies in grid.chunks(batch) {
        let points = if parameters.is_empty() {
            // Declared but unused (or shadowed) draws still have output rows.
            c.map_ac_frequencies(frequencies, None, workers, &Backend::Auto, |p| {
                let output = crate::probe_core::ac_difference(&p, pair);
                nominal(p.frequency_hz, output, draws.labels.len())
            })
            .map_err(crate::outcome::execution)?
        } else {
            c.ac_mismatch(
                frequencies,
                pair,
                &parameters,
                &draws.columns,
                draws.correlation.as_deref(),
                &Backend::Auto,
            )
            .map_err(crate::outcome::execution)?
            .points
        };
        for mut p in points {
            merge(&mut p, None)?;
            if let Some(gradient) = &mut table.campaign_gradient {
                gradient.clear();
                if p.polar.is_some() {
                    let m = p.output.abs();
                    let unit = Complex64::new(p.output.re / m, -p.output.im / m);
                    let radial: Vec<_> = p.sensitivities.iter().map(|&v| (v * unit).re).collect();
                    *gradient = dcmatch::components(&radial, draws.lower.as_deref());
                }
                continue;
            }
            if let Some(rank) = &draws.rank {
                magnitude_rank(table, rank, &p, draws.correlation.as_deref());
            } else {
                rows(table, &draws.labels, p, &[]);
            }
        }
    }
    Ok(())
}

// MC reports |V|. Rotate each complex sensitivity into the nominal
// frame and use its radial part before applying the draw correlation.
fn magnitude_rank(
    table: &mut Table,
    rank: &DeviceRank,
    p: &AcMismatchPoint,
    correlation: Option<&[Vec<f64>]>,
) {
    let result = if let Some(polar) = &p.polar {
        let magnitude = p.output.abs();
        let unit = Complex64::new(p.output.re / magnitude, -p.output.im / magnitude);
        let s: Vec<_> = p.sensitivities.iter().map(|&v| (v * unit).re).collect();
        rank.rank(
            polar.magnitude * polar.magnitude,
            (0..s.len()).map(|i| contribution(&s, correlation, i)),
        )
    } else {
        Ranking::unranked("AC magnitude has no adjoint at a nominal null")
    };
    let prefix = table.prefix.len();
    write!(table.prefix, "{},", p.frequency_hz).unwrap();
    rank.emit(table, result);
    table.prefix.truncate(prefix);
}

fn nominal(frequency_hz: f64, output: Complex64, count: usize) -> AcMismatchPoint {
    AcMismatchPoint {
        frequency_hz,
        output,
        derivatives: Vec::new(),
        sensitivities: vec![Complex64::default(); count],
        covariance: [[0.; 2]; 2],
        rms: 0.,
        polar: (output != Complex64::default()).then_some(AcMismatchPolar {
            magnitude: 0.,
            db: 0.,
            phase_deg: 0.,
        }),
    }
}

pub(super) fn outputs(
    c: &Circuit,
    pair: (Node, Node),
    grid: &[f64],
    ratio: Option<&Ratio>,
) -> Result<PairedValues> {
    if let Some(paths) = ratio {
        let xf = c
            .xf_sweep_with_workers(grid, pair, 1, &Backend::Auto)
            .map_err(crate::outcome::execution)?;
        let mut values = PairedValues {
            output: Vec::with_capacity(grid.len()),
            numerator: Vec::with_capacity(grid.len()),
        };
        nominal_ratios(xf, paths, |_, q, a, _, _| {
            values.output.push(q);
            values.numerator.push(a);
            Ok(())
        })?;
        return Ok(values);
    }
    let output = c
        .map_ac_frequencies(grid, None, 1, &Backend::Auto, |p| {
            crate::probe_core::ac_difference(&p, pair)
        })
        .map_err(crate::outcome::execution)?;
    Ok(PairedValues {
        output,
        ..Default::default()
    })
}

// Include cross terms between the analytic and paired draw sensitivities
// before taking Cartesian and polar standard deviations.
fn statistics(p: &mut AcMismatchPoint, lower: Option<&[Vec<f64>]>) -> Result<()> {
    let magnitude = p.output.abs();
    let unit = if magnitude > 0. {
        Complex64::new(p.output.re / magnitude, -p.output.im / magnitude)
    } else {
        Complex64::default()
    };
    let (mut rr, mut ri, mut ii) = (0., 0., 0.);
    let (mut radial, mut tangent) = (0_f64, 0_f64);
    for s in dcmatch::components(&p.sensitivities, lower) {
        rr += s.re * s.re;
        ri += s.re * s.im;
        ii += s.im * s.im;
        let rotated = s * unit;
        radial = radial.hypot(rotated.re);
        tangent = tangent.hypot(rotated.im);
    }
    if ![rr, ri, ii, radial, tangent].iter().all(|v| v.is_finite()) {
        return Err("non-finite AC mismatch variance".into());
    }
    p.covariance = [[rr, ri], [ri, ii]];
    p.rms = rr.sqrt().hypot(ii.sqrt());
    // A paired draw must not reinstate polar sigmas at a cancellation null.
    p.polar = (p.polar.is_some() && magnitude > 0.)
        .then(|| AcMismatchPolar {
            magnitude: radial,
            db: radial / magnitude * (20. / std::f64::consts::LN_10),
            phase_deg: (tangent / magnitude).to_degrees(),
        })
        .filter(|v| v.db.is_finite() && v.phase_deg.is_finite());
    Ok(())
}

pub(super) fn nominal_ratios(
    xf: zams_solve::XfTable,
    [num, den]: &Ratio,
    mut visit: impl FnMut(f64, Complex64, Complex64, Complex64, Option<IqImbalance>) -> Result<()>,
) -> Result<()> {
    let paths = weighted_paths(&xf, [num, den])?;
    for point in xf.points {
        let [a, b] = gains(&paths, &point.gains);
        let hz = point.frequency_hz;
        if b == Complex64::default() {
            return Err(format!("zero transfer denominator at {hz} Hz").into());
        }
        let q = if a == b {
            Complex64::new(1., 0.)
        } else {
            a / b
        };
        if !q.is_finite() {
            return Err("non-finite AC transfer ratio".into());
        }
        let scale = q.re.abs().max(q.im.abs());
        let iq = (scale > 0.).then(|| IqImbalance {
            gain_db: 20. * (scale.log10() + (q.re / scale).hypot(q.im / scale).log10()),
            phase_error_deg: (q.im.atan2(q.re).to_degrees() + 90.).rem_euclid(360.) - 180.,
        });
        visit(hz, q, a, b, iq)?;
    }
    Ok(())
}

fn ratio_rows(
    table: &mut Table,
    labels: &[String],
    ratio: AcMismatchPoint,
    floor: Option<f64>,
    iq: Option<IqImbalance>,
) {
    let extra = [
        floor,
        iq.as_ref().map(|v| v.gain_db),
        iq.map(|v| v.phase_error_deg),
    ];
    rows(table, labels, ratio, &extra);
}

fn rows(table: &mut Table, labels: &[String], p: AcMismatchPoint, extra: &[Option<f64>]) {
    let hz = table.screening_fields([Some(p.frequency_hz)]);
    let polar = screening::polar(p.polar);
    let [[rr, ri], [ir, ii]] = p.covariance;
    let rows = labels.iter().zip(p.sensitivities);
    for (label, s) in table.contributors(rows, |(_, s)| s.abs()) {
        table.screening_row(
            format_args!("{hz},{label}"),
            [p.output.re, p.output.im, s.re, s.im, rr, ri, ir, ii, p.rms]
                .into_iter()
                .map(Some)
                .chain(polar)
                .chain(extra.iter().copied()),
        );
    }
}

#[test]
fn reentered_phase_margin_derivatives_follow_the_rising_crossing() -> Result<()> {
    // The RC pole ends the first passband. On the rising side of the LC
    // resonance the phase is near -102 degrees, so the aligned margin
    // increases with phase, reversing the initial rising convention.
    let margin = |resistance: f64| -> Result<StbMetric> {
        let circuit = zams_solve::parse_netlist(&format!(
            "E1 a 0 0 fb 13
R1 a b 1k
C1 b 0 1n
E2 c 0 b 0 1
L2 c x 1u
R2 x ret {resistance}
C2 ret 0 40p
Vprobe ret fb 0"
        ))?;
        let mut result = circuit.stb_refined_margins(
            &[23e6, 25e6],
            "vprobe",
            &[Parameter::Primitive("r2".into())],
            &[vec![(0, 0.01)]],
            None,
            &Backend::Auto,
        )?;
        align_phase_margin(&circuit, "vprobe", 1, &Backend::Auto, &mut result)?;
        Ok(result.phase_margin_deg.unwrap())
    };
    let nominal = margin(3.)?;
    assert!((nominal.value - 78.1743).abs() < 1e-4);
    let delta = 1e-3;
    let fd = (margin(3. + delta)?.value - margin(3. - delta)?.value) / (2. * delta);
    assert!((nominal.derivatives[0] - fd).abs() < 1e-5);
    assert!((nominal.sensitivities[0] - 0.01 * fd).abs() < 1e-7);
    Ok(())
}

#[test]
fn stb_correlated_contributions_can_be_negative() {
    let r = [vec![1., 0.75], vec![0.75, 1.]];
    let s = [1., -2.];
    assert_eq!(contribution(&s, Some(&r), 0), -0.5);
    assert_eq!(contribution(&s, Some(&r), 1), 2.5);
}

#[test]
fn nominal_null_preserves_draws_without_polar_sigmas() {
    let p = nominal(1., Complex64::default(), 2);
    assert_eq!(p.sensitivities, [Complex64::default(); 2]);
    assert_eq!(p.rms, 0.);
    assert!(p.polar.is_none());
}

#[test]
fn ratio_export_handles_each_optional_field_independently() {
    for (json, expected) in [
        (false, "0,\"q\",0,1,0,-1,0,0,0,0,0,0,,2,,,0\n"),
        (true, "[0,\"q\",0,1,0,-1,0,0,0,0,0,0,null,2,null,null,0]\n"),
    ] {
        let mut table = Table {
            json,
            ..Table::default()
        };
        let mut point = nominal(-0., Complex64::new(-0., 1.), 1);
        point.sensitivities[0] = Complex64::new(-0., -1.);
        point.polar = Some(AcMismatchPolar {
            magnitude: -0.,
            db: f64::INFINITY,
            phase_deg: 2.,
        });
        ratio_rows(
            &mut table,
            &["\"q\"".into()],
            point,
            Some(f64::NAN),
            Some(IqImbalance {
                gain_db: f64::NEG_INFINITY,
                phase_error_deg: -0.,
            }),
        );
        assert_eq!(table.rows, expected);
    }
}

type Paths = [Vec<(usize, Complex64)>; 2];
pub(super) fn weighted_paths(xf: &zams_solve::XfTable, [num, den]: [&[Drive]; 2]) -> Result<Paths> {
    let weights = |path: &[Drive]| -> Result<Vec<_>> {
        path.iter()
            .map(|(source, weight)| {
                let i = xf
                    .sources
                    .iter()
                    .position(|s| s == source)
                    .ok_or_else(|| format!("unknown XF source {source:?}"))?;
                Ok((i, *weight))
            })
            .collect()
    };
    Ok([weights(num)?, weights(den)?])
}
pub(super) fn gains(paths: &Paths, values: &[Complex64]) -> [Complex64; 2] {
    paths.each_ref().map(|path| {
        path.iter()
            .fold(Complex64::default(), |sum, &(i, w)| sum + values[i] * w)
    })
}
