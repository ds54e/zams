//! Every point starts with a fresh elaboration, DC bias and resonance search.
use super::{derivative, outcome, scalar, worker_error, Exit, Result};
use crate::{analysis::hb::autonomous as hb, deck::load_deck};
use std::{collections::BTreeMap, fmt::Write, path::Path, thread};
type Flags = BTreeMap<String, String>;

pub(super) fn header(flags: &Flags) -> Result<&'static str> {
    let mode = flags.get("--trim").map(String::as_str);
    let engine = flags.get("--engine").map(String::as_str);
    for (flag, allowed) in [
        ("--code-param", "dco"),
        ("--bits", "dco"),
        ("--major-carry-only", "dco"),
        ("--ref-temp", "tcxo"),
        ("--fit-order", "tcxo"),
    ] {
        if flags.contains_key(flag) && mode != Some(allowed) {
            return Err(format!("{flag} requires --trim {allowed}").into());
        }
    }
    if mode.is_some()
        && (flags.contains_key("--start")
            || flags.contains_key("--max-newton")
            || (mode != Some("vcxo")
                && (flags.contains_key("--vctrl") || flags.contains_key("--source"))))
    {
        return Err("incompatible HB trim options".into());
    }
    Ok(match (engine, mode) {
        (None | Some("shooting"), None)
            if ![
                "--band",
                "--fund",
                "--harmonics",
                "--initial-amplitude",
                "--cross-check",
            ]
            .iter()
            .any(|k| flags.contains_key(*k)) =>
        {
            "corner,vctrl_v,f0_hz,swing_vpp,amplitude_v,kvco_hz_per_v"
        }
        (Some("hb"), Some("tcxo")) => "corner,temp_c,f0_hz,ppm,fit_ppm,residual_ppm,df_unc_hz",
        (Some("hb"), Some("vcxo")) => {
            "corner,vctrl_v,f0_hz,kvco_hz_per_v,ppm_per_v,finite_difference_hz_per_v,df_unc_hz"
        }
        (Some("hb"), Some("dco")) => {
            "corner,code,f0_hz,df_unc_hz,lsb_hz,step_hz,dnl_lsb,inl_lsb,nonmonotonic,monotonic"
        }
        _ => return Err("use --engine hb --trim tcxo|vcxo|dco".into()),
    })
}

struct Point {
    hz: f64,
    unc: f64,
    gain: f64,
}
fn point(file: &str, flags: &Flags, voltage: Option<f64>) -> Result<Point> {
    let mut deck = load_deck(Path::new(file), flags).map_err(outcome::input_source)?;
    let source = if let Some(v) = voltage {
        let name = deck
            .element_name(flags.get("--source").map_or("Vctrl", String::as_str))?
            .to_owned();
        if !deck.elements().iter().any(|e| {
            e.kind == 'v'
                && e.name.eq_ignore_ascii_case(&name)
                && crate::deck::dc_source_value(&e.args).is_some()
        }) {
            return Err("VCXO requires an independent DC voltage source".into());
        }
        deck.set_dc_source(&name, v)?;
        Some(name.to_ascii_lowercase())
    } else {
        None
    };
    crate::soa::check_assertions(&deck, crate::soa::Scope::Campaign)?;
    let circuit = deck.circuit().map_err(outcome::input_source)?;
    let (_, orbit, _) =
        hb::solve(&deck, &circuit, flags, 1, &mut std::io::stderr()).map_err(|e| {
            // HB also validates the sweep options before entering the solver.
            if e.is::<zams_api::AmsError>() {
                outcome::execution(e)
            } else {
                e
            }
        })?;
    let adj = circuit
        .hb_auto_adjoint(&orbit)
        .map_err(outcome::execution)?;
    adj.check_frequency().map_err(outcome::execution)?;
    let gain = if let Some(s) = source {
        *adj.source_sensitivities
            .get(&s)
            .ok_or("unknown VCXO tuning source")?
    } else {
        0.
    };
    Ok(Point {
        hz: orbit.frequency_hz,
        unc: adj.df_unc_hz,
        gain,
    })
}

pub(super) fn curve(flags: &Flags, corner: &str, file: &str) -> Result<String> {
    header(flags)?;
    let json = crate::outcome::json();
    let corner = if json {
        crate::quoted(corner)
    } else {
        corner.to_owned()
    };
    let mut options = flags.clone();
    hb::period_estimate(&mut options)?;
    let flags = &options;
    let workers = crate::analysis::threads(flags)?;
    let mut rows = String::new();
    let list = |key: &str| -> Result<Vec<f64>> {
        flags
            .get(key)
            .ok_or_else(|| format!("missing {key}"))?
            .split(',')
            .map(|s| scalar(s.trim()))
            .collect()
    };
    match flags["--trim"].as_str() {
        "tcxo" => {
            let temps = list("--temp")?;
            let reference = flags.get("--ref-temp").map_or(Ok(25.), |v| scalar(v))?;
            let order = flags
                .get("--fit-order")
                .map_or(Ok(1), |v| crate::integer::<usize>(v))?;
            let mut distinct = temps.clone();
            distinct.sort_unstable_by(f64::total_cmp);
            distinct.dedup();
            if !(1..=5).contains(&order) || distinct.len() < order + 2 {
                return Err(
                    "TCXO requires --fit-order 1..5 and at least order+2 distinct temperatures"
                        .into(),
                );
            }
            let solve = |t: f64| {
                let mut sample = flags.clone();
                sample.insert("--temp".into(), t.to_string());
                point(file, &sample, None)
                    .map_err(|e| outcome::classify(e.as_ref()).error(format!("T={t}: {e}")))
            };
            let points = temps
                .iter()
                .copied()
                .map(solve)
                .collect::<std::result::Result<Vec<_>, _>>()?;
            let fref = if let Some(i) = temps.iter().position(|&t| t == reference) {
                points[i].hz
            } else {
                solve(reference)?.hz
            };
            let ppm: Vec<_> = points.iter().map(|p| 1e6 * (p.hz - fref) / fref).collect();
            let fit = fit(&temps, &ppm, order).map_err(outcome::execution)?;
            for (((t, p), y), estimate) in temps.iter().zip(points).zip(ppm).zip(fit) {
                writeln!(
                    rows,
                    "{corner},{t},{},{y},{estimate},{},{}",
                    p.hz,
                    y - estimate,
                    p.unc
                )?;
            }
        }
        "vcxo" => {
            let volts = list("--vctrl")?;
            if volts.len() < 2
                || !(volts.windows(2).all(|v| v[1] > v[0]) || volts.windows(2).all(|v| v[1] < v[0]))
            {
                return Err("VCXO requires strictly monotone control voltages".into());
            }
            let points = volts
                .iter()
                .map(|&v| {
                    point(file, flags, Some(v)).map_err(|e| {
                        outcome::classify(e.as_ref()).error(format!("Vctrl={v} V: {e}"))
                    })
                })
                .collect::<Result<Vec<_>>>()?;
            let hz: Vec<_> = points.iter().map(|p| p.hz).collect();
            for (i, p) in points.iter().enumerate() {
                let slope = derivative(&volts, &hz, i);
                if !slope.is_finite() || (slope - p.gain).abs() > 0.01 * p.gain.abs() {
                    return Err(Exit::Inconclusive.error(format!(
                        "unresolved VCXO derivative at {} V: adjoint {} vs {slope}",
                        volts[i], p.gain
                    )));
                }
                writeln!(
                    rows,
                    "{corner},{},{},{},{},{slope},{}",
                    volts[i],
                    p.hz,
                    p.gain,
                    1e6 * p.gain / p.hz,
                    p.unc
                )?;
            }
        }
        "dco" => {
            let bits = crate::integer::<usize>(flags.get("--bits").ok_or("missing --bits")?)?;
            let param = flags.get("--code-param").ok_or("missing --code-param")?;
            if !(10..=14).contains(&bits) || !flags.contains_key("--band") {
                return Err("DCO requires --bits 10..14 and --band LO,HI".into());
            }
            let last = (1usize << bits) - 1;
            let sparse = flags.contains_key("--major-carry-only");
            let codes: Vec<usize> = (0..=last)
                .filter(|&i| !sparse || i.is_power_of_two() || (i + 1).is_power_of_two())
                .collect();
            let points = thread::scope(|scope| -> Result<Vec<Point>> {
                let handles: Vec<_> = codes
                    .chunks(codes.len().div_ceil(workers))
                    .map(|chunk| {
                        scope.spawn(move || {
                            chunk
                                .iter()
                                .map(|code| {
                                    let mut sample = flags.clone();
                                    crate::collect_override(
                                        &mut sample,
                                        "--set".into(),
                                        &format!("{param}={code}"),
                                    )
                                    .map_err(|e| worker_error(format!("code {code}"), e))?;
                                    point(file, &sample, None)
                                        .map_err(|e| worker_error(format!("code {code}"), e))
                                })
                                .collect::<std::result::Result<Vec<_>, _>>()
                        })
                    })
                    .collect();
                let mut points = Vec::with_capacity(codes.len());
                for job in handles {
                    points.extend(
                        job.join()
                            .map_err(|_| outcome::execution("DCO worker panicked"))?
                            .map_err(|(exit, message)| exit.error(message))?,
                    );
                }
                Ok(points)
            })?;
            let first = points[0].hz;
            let lsb = (points.last().unwrap().hz - first) / last as f64;
            if lsb == 0. || !lsb.is_finite() {
                return Err(Exit::Inconclusive.error("unresolved DCO endpoint LSB"));
            }
            let mut monotone = true;
            for (pair, index) in points.windows(2).zip(codes.windows(2)) {
                if index[1] == index[0] + 1 {
                    if pair[0].unc + pair[1].unc > 0.01 * lsb.abs() {
                        return Err(Exit::Inconclusive
                            .error(format!("unresolved DCO step at code {}", index[1])));
                    }
                    monotone &= (pair[1].hz - pair[0].hz) / lsb > 0.;
                }
            }
            let overall = if sparse {
                "null"
            } else if monotone {
                "true"
            } else {
                "false"
            };
            for (i, (&code, p)) in codes.iter().zip(&points).enumerate() {
                let inl = if code == last {
                    0.
                } else {
                    (p.hz - first) / lsb - code as f64
                };
                let (step, dnl, bad) = if i > 0 && codes[i - 1] + 1 == code {
                    let step = p.hz - points[i - 1].hz;
                    (
                        step.to_string(),
                        (step / lsb - 1.).to_string(),
                        (step / lsb <= 0.).to_string(),
                    )
                } else {
                    let missing = if json { "null" } else { "" };
                    (missing.into(), missing.into(), "null".into())
                };
                writeln!(
                    rows,
                    "{corner},{code},{},{},{lsb},{step},{dnl},{inl},{bad},{overall}",
                    p.hz, p.unc
                )?;
            }
        }
        _ => unreachable!(),
    }
    Ok(rows)
}

// Householder QR on a centered Vandermonde matrix with the observations
// as its final column. Avoid squaring the condition number in normal equations.
fn fit(t: &[f64], y: &[f64], order: usize) -> Result<Vec<f64>> {
    let lo = t.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = t.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let half = (hi - lo) / 2.;
    let u: Vec<_> = t.iter().map(|v| (v - (lo + half)) / half).collect();
    let mut columns: Vec<Vec<f64>> = (0..=order)
        .map(|j| u.iter().map(|x| x.powi(j as i32)).collect())
        .collect();
    columns.push(y.to_vec());
    for j in 0..=order {
        let mut v = columns[j][j..].to_vec();
        let norm = v.iter().fold(0_f64, |s, &a| s.hypot(a));
        if !norm.is_finite() || norm <= 64. * f64::EPSILON * (t.len() as f64).sqrt() {
            return Err("rank deficient TCXO fit".into());
        }
        v[0] += norm.copysign(v[0]);
        let scale = 2. / v.iter().map(|x| x * x).sum::<f64>();
        for col in &mut columns[j..] {
            let z = scale * v.iter().zip(&col[j..]).map(|(a, b)| a * b).sum::<f64>();
            for (x, w) in col[j..].iter_mut().zip(&v) {
                *x -= z * w
            }
        }
    }
    let mut coeff = columns.pop().unwrap();
    coeff.truncate(order + 1);
    for i in (0..=order).rev() {
        coeff[i] = (coeff[i]
            - (i + 1..=order)
                .map(|j| columns[j][i] * coeff[j])
                .sum::<f64>())
            / columns[i][i];
    }
    u.iter()
        .map(|x| {
            let value = coeff.iter().rev().fold(0., |s, c| s * x + c);
            if !value.is_finite() {
                return Err("non-finite TCXO fit".into());
            }
            Ok(value)
        })
        .collect()
}
