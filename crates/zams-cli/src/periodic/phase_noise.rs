//! Device-resolved timing variance on an autonomous shooting orbit.
use super::{autonomous, load_transient_deck, noise, Result};
use crate::deck::Contributor;
use crate::devices::{NoiseStamp, Observer};
use std::{collections::BTreeMap, io::Write, path::Path};
use zams_solve::{
    adjoint::step_linearize,
    floquet::{AutonomousOrbit, NoiseSpectrum},
    linear::{solve, Backend, Matrix},
    sparse_lu::SparseLuBackend,
    voltage, Circuit, Node, GAMMA,
};

pub(super) fn run(flags: &BTreeMap<String, String>, out: impl Write) -> Result<()> {
    if flags.contains_key("--readout") {
        return Err("--readout is only supported for forced PNoise".into());
    }
    let deck = load_transient_deck(
        Path::new(flags.get("--netlist").ok_or("missing --netlist")?),
        flags,
    )?;
    super::require_dc_start(&deck, "pnoise")?;
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
    let probe = deck
        .rf
        .hb_readouts
        .get("pnoise")
        .and_then(|c| c.probe.as_ref());
    let options = autonomous::Options::with_probe(flags, probe)?;
    let offsets = super::noise_grid(&deck, flags)?;
    if offsets.iter().any(|f| !f.is_finite() || *f < 0.) {
        return Err("phase noise offsets must be nonnegative and finite".into());
    }
    let default_k = if deck.nports.is_empty() { 5 } else { 0 };
    let k: usize = flags
        .get("--top-k")
        .map_or(Ok(default_k), |s| crate::integer(s))?;
    if k != 0 && !deck.nports.is_empty() {
        return Err("lumped nport phase noise supports totals only (--top-k 0)".into());
    }
    let flicker = noise::flicker(&deck, flags, "pnoise", false)?;
    let mut table = crate::analysis::Table::for_flags(flags)?;
    let grouping = flags.get("--group-by");
    if grouping.is_some() && flicker {
        return Err(crate::outcome::input(
            "--group-by unsupported for flicker phase noise",
        ));
    }
    let attribute = !flicker && (k != 0 || grouping.is_some());
    let mut owners = BTreeMap::new();
    let observer = attribute.then_some(Observer::ResistorNoise(&mut owners));
    let (builder, mut typed) = deck.assemble(true, None, observer)?;
    let circuit = deck.finish_circuit(builder)?;
    let (orbit, probe) = options.shoot_circuit(&deck, circuit.clone())?;
    let response = circuit
        .shooting_phase_response(&orbit)
        .map_err(crate::outcome::execution)?;
    // Keep f0 and timing variance tied to the full circuit orbit. A time
    // shift produces N times the phase shift at the Nth harmonic.
    let f0 = orbit.period.recip();
    let harmonic = orbit.probe_harmonic as f64;
    let probe_hz = harmonic * f0;
    if crate::outcome::json() {
        let mut report = crate::outcome::report();
        report
            .fields
            .insert("crossings".into(), orbit.crossings.to_string());
        report
            .fields
            .insert("probe_hz".into(), probe_hz.to_string());
    } else if orbit.crossings > 1 {
        eprintln!("crossings={} probe_hz={probe_hz:.15e}", orbit.crossings);
    }
    if flicker {
        table.phase_spectrum(f0, &offsets, |df| {
            let mut point = if let Some(r) = &response {
                r.phase_noise_at(df, false)?.0
            } else {
                orbit.phase_noise_at(df)?
            };
            if harmonic > 1. {
                point.phase_psd *= harmonic * harmonic;
                point.flicker_phase_psd *= harmonic * harmonic;
                point.l_dbc_per_hz += 20. * harmonic.log10();
            }
            Ok(point)
        })?;
        table.warn_phase_band(f0, orbit.transverse_radius()?, &offsets, None);
        return table.write(out);
    }
    let mut diffusion = orbit.phase_diffusion()?;
    diffusion.f0_hz = probe_hz;
    table.warn_phase_band(f0, orbit.transverse_radius()?, &offsets, None);
    let native = if attribute && response.is_some() {
        // Bias response reports independent source slots. Bind them before
        // ranking so a quiet source cannot shift a later device's name.
        let junctions = deck
            .elements()
            .iter()
            .filter(|e| matches!(e.kind, 'q' | 'j'));
        for (i, e) in circuit.junction_transistor_indices().zip(junctions) {
            owners.insert(NoiseStamp::Device(i), e.name.clone());
        }
        for (name, channel, series) in circuit.mos1_noise_indices() {
            owners.insert(NoiseStamp::Device(channel), name.to_owned());
            for i in series {
                owners.insert(NoiseStamp::Resistor(i), name.to_owned());
            }
        }
        Some(crate::analysis::OsdiNoiseNames::new(&deck))
    } else {
        None
    };
    let owner = |id: &str, typed: Option<&crate::deck::TypedNoise>| {
        let stamp = NoiseStamp::parse(id);
        if let Some(owner) = typed.and_then(|t| t.contributors.get(id)) {
            return owner.clone();
        }
        if let Some((name, _)) = native.as_ref().and_then(|names| names.split(id)) {
            return Contributor::element(name.to_owned());
        }
        let name = stamp
            .and_then(|key| owners.get(&key))
            .map_or(id, String::as_str);
        Contributor::element(deck.display_name(name).to_owned())
    };
    let (variance, (ranked, coverage, others)) = if let Some(r) = &response {
        // Grouped PSD uses source weights at each offset. The ordinary
        // shooting table ranks the integrated one-period variances.
        let limit = if grouping.is_some() { 0 } else { k };
        let (variance, parts) = r.period_variance(limit > 0)?;
        let ranks = rank(limit, variance, || {
            let mut totals = BTreeMap::new();
            for (id, power) in parts {
                *totals.entry(owner(&id, typed.as_ref())).or_insert(0.) += power;
            }
            Ok(totals
                .into_iter()
                .map(|(key, power)| (key.name, power))
                .collect())
        })?;
        (variance, ranks)
    } else {
        let variance = diffusion.c * orbit.period;
        let ranks = rank(
            if grouping.is_some() { usize::MAX } else { k },
            variance,
            || {
                let mut circuit = circuit.clone();
                let mut models = noise::load(&deck, &mut circuit, typed.take())?;
                contributions(
                    &circuit,
                    &orbit,
                    probe,
                    &mut models,
                    grouping.map(|mode| (&deck, mode.as_str())),
                )
            },
        )?;
        (variance, ranks)
    };
    let level_at = |offset, ranked| match &response {
        Some(r) => r.white_noise_at(diffusion, offset, ranked),
        None => Ok((diffusion.l_dbc_per_hz(offset)?, Vec::new())),
    };
    if let Some(mode) = grouping {
        let mut grouped = crate::analysis::groups::Spectrum::default();
        for offset in offsets {
            let (level, parts) = level_at(offset, true)?;
            let total = 10f64.powf(level / 10.);
            if !total.is_finite() {
                return Err(crate::outcome::input(
                    "grouped phase noise requires positive offsets",
                ));
            }
            let db = if table.json && !level.is_finite() {
                "null".into()
            } else {
                format!("{level:.15e}")
            };
            let mut groups = Vec::new();
            if response.is_some() {
                let density = parts.iter().map(|p| p.power).sum::<f64>();
                for part in parts.into_iter().filter(|p| p.power > 0.) {
                    let source = owner(&part.contributor, typed.as_ref());
                    groups.push((source.group(&deck, mode), part.power / density * total));
                }
            } else {
                for (name, v) in &ranked {
                    let power = if variance == 0. {
                        0.
                    } else {
                        v / variance * total
                    };
                    groups.push((name.clone(), power));
                }
            }
            grouped.add(
                offset,
                format!(
                    "{offset:.15e},{db},{:.15e},{:.15e},{:.15e},{total}",
                    f0,
                    diffusion.c,
                    variance.sqrt()
                ),
                total,
                groups,
            );
        }
        grouped.write(
            &mut table,
            "offset_hz,l_dbc_per_hz,f0_hz,diffusion_s,sigma_dT_s,output_psd",
        )?;
        return table.write(out);
    }
    table.columns("offset_hz,l_dbc_per_hz,f0_hz,diffusion_s,sigma_dT_s,rank,device,period_variance_s2,coverage,others_variance_s2"
        .split(',').map(String::from))?;
    for offset in offsets {
        let (level, _) = level_at(offset, false)?;
        let db = if table.json && level == f64::NEG_INFINITY {
            "null".into()
        } else {
            format!("{level:.15e}")
        };
        let total = format!(
            "{offset:.15e},{db},{:.15e},{:.15e},{:.15e}",
            f0,
            diffusion.c,
            variance.sqrt()
        );
        if ranked.is_empty() {
            let blank = table.missing();
            table.row(&format!(
                "{total},{blank},{blank},{blank},{coverage:.15e},{others:.15e}"
            ));
        }
        for (i, (name, power)) in ranked.iter().enumerate() {
            table.row(&format!(
                "{total},{},{},{power:.15e},{coverage:.15e},{others:.15e}",
                i + 1,
                crate::analysis::hb::quoted(name, table.json)
            ));
        }
    }
    table.write(out)
}

type Contributions = Vec<(String, f64)>;

fn rank(
    k: usize,
    total: f64,
    compute: impl FnOnce() -> Result<Contributions>,
) -> Result<(Contributions, f64, f64)> {
    if !total.is_finite() || total < 0. {
        return Err("invalid total phase noise variance".into());
    }
    if k == 0 {
        return Ok((Vec::new(), f64::from(total == 0.), total));
    }
    let mut ranked = compute()?;
    ranked.retain(|(_, v)| *v > 0.);
    ranked.sort_by(|(a, x), (b, y)| y.total_cmp(x).then_with(|| a.cmp(b)));
    let (top, rest) = ranked.split_at(k.min(ranked.len()));
    let shown = top.iter().fold(0.0, |acc, &(_, v)| acc + v);
    let others = rest.iter().fold(0.0, |acc, &(_, v)| acc + v);
    let sum = shown + others;
    if !sum.is_finite() || (sum - total).abs() > 1e-3 * total {
        return Err(format!(
            "device phase noise variance sum {sum:e} disagrees with total {total:e}"
        )
        .into());
    }
    let coverage = if sum == 0. { 1. } else { shown / sum };
    ranked.truncate(k);
    Ok((ranked, coverage, others))
}

// The solver exposes the total diffusion. For attribution, differentiate the
// same two implicit residuals per interval with periodic endpoints and the
// shooting phase section. One transposed solve supplies d(log T)/d(RHS) for
// every current, including coherent multi-row OSDI sources.
fn contributions(
    c: &Circuit,
    orbit: &AutonomousOrbit,
    probe: Node,
    models: &mut [noise::Device],
    grouping: Option<(&crate::deck::LoadedDeck, &str)>,
) -> Result<Contributions> {
    let samples = orbit.samples().collect::<Vec<_>>();
    let n = samples[0].1.len();
    let border = 2 * (samples.len() - 1) * n;
    let mut adjoint = Matrix::new(border + 1);
    let mut biases = Vec::with_capacity(samples.len() - 1);
    // Endpoint j and middle stage j share a block of 2*n columns. Residual
    // multipliers are stored in pairs (middle, end) for each interval.
    let w = 1. / (GAMMA * (2. - GAMMA));
    for (j, pair) in samples.windows(2).enumerate() {
        let ((t0, x0), (te, xe)) = (pair[0], pair[1]);
        let h = te - t0;
        let alpha = 2. / (GAMMA * h);
        let tm = t0 + GAMMA * h;
        let charge0 = c.charges_at(t0, x0)?;
        let stage = middle_state(c, tm, x0, xe, &charge0, &c.flow(t0, x0)?, alpha)?;
        let (f0, q0) = c.transient_jacobians(t0, x0)?;
        let (fm, qm) = c.transient_jacobians(tm, &stage)?;
        let (fe, qe) = c.transient_jacobians(te, xe)?;
        let left = j * 2 * n;
        let mid = left + n;
        let end = (left + 2 * n) % border;
        let mut block = |equation, state, jac: &Matrix, scale| {
            for row in 0..n {
                for &(column, v) in jac.row(row) {
                    adjoint.add(state + column, equation + row, scale * v);
                }
            }
        };
        // Fm+F0 + alpha*(Qm-Q0) = 2*I; Fe+alpha*(Qe-Q0-w*(Qm-Q0)) = I.
        block(left, left, &f0, 1.);
        block(left, left, &q0, -alpha);
        block(left, mid, &fm, 1.);
        block(left, mid, &qm, alpha);
        block(mid, left, &q0, alpha * (w - 1.));
        block(mid, mid, &qm, -alpha * w);
        block(mid, end, &fe, 1.);
        block(mid, end, &qe, alpha);
        let qm = c.charges_at(tm, &stage)?;
        let qe = c.charges_at(te, xe)?;
        for i in 0..n {
            // alpha is proportional to 1/T on a fixed phase mesh.
            let delta = qm[i] - charge0[i];
            adjoint.add(border, left + i, -alpha * delta);
            adjoint.add(border, mid + i, -alpha * ((qe[i] - charge0[i]) - w * delta));
        }
        biases.push((tm, h, stage));
    }
    adjoint.add(probe.0, border, 1.);
    let mut rhs = vec![0.; border + 1];
    rhs[border] = 1.;
    let (lambda, _) = solve(&adjoint, &rhs, &Backend::Sparse)?;
    let mut power = vec![Vec::<f64>::new(); models.len()];
    let mut sources = Vec::new();
    for ((time, h, bias), interval) in biases.iter().zip(lambda.chunks_exact(2 * n)) {
        let (mid, end) = interval.split_at(n);
        for (device, variances) in models.iter_mut().zip(&mut power) {
            device.sample(c, *time, bias, &mut sources)?;
            if variances.len() < sources.len() {
                variances.resize(sources.len(), 0.);
            }
            for (source, variance) in sources.drain(..).zip(variances) {
                let NoiseSpectrum::White(density) = source.spectrum else {
                    return Err("non-white phase noise".into());
                };
                let gain = orbit.period
                    * source
                        .rows
                        .iter()
                        .map(|&(row, weight)| weight * (2. * voltage(mid, row) + voltage(end, row)))
                        .sum::<f64>();
                // A one-sided white density yields variance S/(2h) for
                // the interval-average current. Sum independent variances.
                *variance += interval_variance(density, gain, *h);
            }
        }
    }
    let mut grouped = BTreeMap::new();
    for (device, variances) in models.iter().zip(power) {
        for (source, variance) in variances.into_iter().enumerate() {
            let key = device
                .typed_contributor(source)
                .unwrap_or_else(|| Contributor::element(device.name.clone()));
            *grouped.entry(key).or_insert(0.) += variance;
        }
    }
    if grouped.values().any(|v| !v.is_finite() || *v < 0.) {
        return Err("invalid device phase noise contribution".into());
    }
    Ok(grouped
        .into_iter()
        .map(|(key, v)| {
            let name = match grouping {
                Some((deck, mode)) => key.group(deck, mode),
                None => key.name,
            };
            (name, v)
        })
        .collect())
}

fn interval_variance(density: f64, gain: f64, h: f64) -> f64 {
    use crate::scaled::Scaled;
    let gain = Scaled::new(gain);
    let mut variance = Scaled::new(density).mul(gain).mul(gain).div(Scaled::new(h));
    variance.exponent -= 1;
    variance.value()
}

// Recover the unexposed TR stage from its implicit equation at the verified
// left endpoint. Evaluating this equation directly keeps even redundant flat
// source knots from splitting the autonomous shooting mesh.
fn middle_state(
    c: &Circuit,
    tm: f64,
    x0: &[f64],
    xe: &[f64],
    q0: &[f64],
    f0: &[f64],
    alpha: f64,
) -> Result<Vec<f64>> {
    let mut x: Vec<_> = x0
        .iter()
        .zip(xe)
        .map(|(a, b)| a + GAMMA * (b - a))
        .collect();
    let mut work = vec![0.; x.len()];
    for _ in 0..12 {
        let q = c.charges_at(tm, &x)?;
        let mut delta = c.flow(tm, &x)?;
        for i in 0..x.len() {
            delta[i] = -(delta[i] + f0[i] + alpha * (q[i] - q0[i]));
        }
        let (f, q) = c.transient_jacobians(tm, &x)?;
        step_linearize(&f, &q, alpha, &[])?.solve(&mut delta, &mut work);
        let converged = delta
            .iter()
            .zip(&x)
            .all(|(dx, v)| dx.abs() <= 1e-13 + 1e-9 * v.abs());
        for (v, dx) in x.iter_mut().zip(delta) {
            *v += dx;
        }
        if converged {
            return Ok(x);
        }
    }
    Err("autonomous noise intermediate stage did not converge".into())
}

#[cfg(test)]
mod tests;
