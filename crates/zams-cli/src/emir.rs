//! Original-segment EM limits and one-way Joule heating.
use crate::{json_number as num, quoted, Result};
use std::io::Write as _;
use std::{collections::BTreeMap, fmt::Write, path::Path, process::ExitCode};
use zams_cli::json_envelope::Status;
use zams_solve::{linear::Backend, GROUND};

type Flags = BTreeMap<String, String>;
type Limits = BTreeMap<String, [Option<f64>; 3]>;

pub(super) fn parse_limits(src: &str) -> Result<Limits> {
    let mut limits = Limits::new();
    let mut layer = None;
    for (line_no, line) in crate::config_lines(src) {
        let bad = || format!("invalid or duplicate EM limit at line {line_no}");
        if let Some(name) = line.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
            let name = name.trim().to_ascii_lowercase();
            if name.is_empty()
                || !name
                    .bytes()
                    .all(|c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'-'))
                || limits.insert(name.clone(), [None; 3]).is_some()
            {
                return Err(bad().into());
            }
            layer = Some(name);
            continue;
        }
        let (key, value) = line.split_once('=').ok_or_else(bad)?;
        let axis = ["avg", "rms", "peak"]
            .iter()
            .position(|&s| s == key.trim())
            .ok_or_else(bad)?;
        let rule = layer
            .as_ref()
            .and_then(|name| limits.get_mut(name))
            .ok_or_else(bad)?;
        let slot = &mut rule[axis];
        let field = value
            .trim()
            .strip_prefix('"')
            .and_then(|s| s.strip_suffix('"'))
            .ok_or_else(bad)?;
        let mut words = field.split_whitespace();
        let number = words
            .next()
            .ok_or_else(bad)?
            .parse::<f64>()
            .map_err(|_| bad())?;
        let scale = match words.next() {
            Some("A/um") => 1e6,
            Some("mA/um") => 1e3,
            Some("A/m") => 1.,
            _ => return Err(bad().into()),
        };
        let limit = number * scale;
        if slot.is_some() || !limit.is_finite() || limit <= 0. || words.next().is_some() {
            return Err(bad().into());
        }
        *slot = Some(limit);
    }
    // A partial rule can still prove an excess. An explicitly empty rule
    // supplies no check at all and is usually a configuration error.
    if limits.is_empty() {
        return Err("empty EM limits file".into());
    }
    if let Some((name, _)) = limits
        .iter()
        .find(|(_, rule)| rule.iter().all(Option::is_none))
    {
        return Err(format!("empty EM limits for layer {name}").into());
    }
    Ok(limits)
}

fn combine(a: Status, b: Status) -> Status {
    match (a, b) {
        (Status::Fail, _) | (_, Status::Fail) => Status::Fail,
        (Status::Pass, Status::Pass) => Status::Pass,
        (Status::Inconclusive, _) | (_, Status::Inconclusive) => Status::Inconclusive,
        _ => Status::Unknown,
    }
}
#[cfg(test)]
fn verdict(currents: [Option<f64>; 3], limits: [Option<f64>; 3], resolved: bool) -> Status {
    interval_verdict(currents, limits, resolved, [0.; 3])
}
fn current_verdict(i: f64, limit: f64, delta: f64) -> Status {
    if !i.is_finite() || !limit.is_finite() || limit <= 0. {
        Status::Unknown
    } else if i.abs() - delta > limit {
        Status::Fail
    } else if i.abs() + delta <= limit {
        Status::Pass
    } else {
        Status::Inconclusive
    }
}
fn interval_verdict(
    currents: [Option<f64>; 3],
    limits: [Option<f64>; 3],
    resolved: bool,
    uncertainty: [f64; 3],
) -> Status {
    let start = if resolved {
        Status::Pass
    } else {
        Status::Unknown
    };
    currents
        .into_iter()
        .zip(limits)
        .zip(uncertainty)
        .fold(start, |status, (pair, delta)| {
            combine(
                status,
                match pair {
                    (Some(i), Some(l)) => current_verdict(i, l, delta),
                    _ => Status::Unknown,
                },
            )
        })
}
fn audit(c: &zams_solve::Circuit) -> Result<(Status, String)> {
    let mut rows = Vec::new();
    let mut status = Status::Pass;
    for a in c.thermal_audit(&Backend::Auto)? {
        status = combine(
            status,
            match (a.status, a.balanced()) {
                (zams_solve::ThermalStatus::Modeled, Some(true)) => Status::Pass,
                (zams_solve::ThermalStatus::Modeled, Some(false)) => Status::Fail,
                _ => Status::Unknown,
            },
        );
        rows.push(format!(r#"{{"instance":{},"status":"{}","delta_t_k":{},"p_elec_w":{},"p_therm_w":{},"balanced":{}}}"#,quoted(&a.instance),a.status.label(),num(a.delta_t),num(a.electrical_w),num(a.thermal_w),a.balanced().map_or_else(||"null".into(),|b|b.to_string())));
    }
    if rows.is_empty() {
        status = Status::Unknown;
    }
    Ok((status, format!(r#""thermal":[{}]"#, rows.join(","))))
}

fn analyze(flags: &Flags, workers: usize, unresolved: &mut usize) -> Result<(Status, String)> {
    let path = Path::new(
        flags
            .get("--netlist")
            .ok_or_else(|| crate::Exit::Usage.error("missing --netlist"))?,
    );
    if !flags.contains_key("--parasitics")
        && (!flags.contains_key("--thermal-audit")
            || [
                "--limits",
                "--pad",
                "--ground",
                "--rth-wire",
                "--tile-k",
                "--tc1",
                "--reduction",
                "--peak-basis",
            ]
            .iter()
            .any(|&key| flags.contains_key(key)))
    {
        return Err(
            crate::Exit::Usage.error("wire checks require --parasitics FILE (SPEF or DSPF)")
        );
    }
    if flags.get("--reduction").is_some_and(|s| s != "none") {
        return Err(crate::Exit::Usage.error("EM requires --reduction none"));
    }
    let deck = crate::deck::load_deck(path, flags)?;
    let input = |key: &str| flags.get(key).map(|s| crate::number(key, s)).transpose();
    let rth = input("--rth-wire")?;
    let tile = input("--tile-k")?.unwrap_or(0.);
    if tile < 0. {
        return Err("--tile-k must be a nonnegative temperature rise above ambient".into());
    }
    let tc = input("--tc1")?.unwrap_or(0.);
    if rth.is_some_and(|v| v <= 0.) || !(1. + tc * tile).is_finite() || 1. + tc * tile <= 0. {
        return Err("invalid wire thermal parameters".into());
    }
    let mut builder = deck.builder()?;
    builder.probe_stiff_links();
    builder.wire_tc1(tc)?;
    let mut c = deck.finish_circuit(builder)?;
    c.set_osdi_workers(workers);
    let resistances = deck.resistances(&c)?;
    resistances.check_implicit_dc(&c)?;
    let mut status = Status::Pass;
    let mut out = String::from("{");
    if flags.contains_key("--thermal-audit") {
        let (s, rows) = audit(&c)?;
        status = s;
        out.push_str(&rows);
        if deck.parasitics.is_none() {
            out.push('}');
            return Ok((status, out));
        }
        out.push(',');
    }
    let rc = deck.parasitics.as_ref().ok_or("missing --parasitics")?;
    let map = rc.wires.as_ref().ok_or("missing extraction provenance")?;
    if map.archived_eliminations() != 0 {
        return Err("EM requires unreduced extraction".into());
    }
    let records: Vec<_> = map
        .records
        .iter()
        .zip(rc.wire_nodes(&c)?)
        .filter(|(p, _)| p.kind == "R")
        .collect();
    if records.is_empty() {
        return Err("no resistor records".into());
    }
    let pad = c
        .node(flags.get("--pad").ok_or("missing --pad")?)
        .ok_or("unknown pad")?;
    let ground = match flags.get("--ground") {
        Some(n) => c.node(n).ok_or("unknown ground probe")?,
        None => GROUND,
    };
    let edges: Vec<_> = records
        .iter()
        .map(|(r, (p, n))| (*p, *n, r.nominal_value))
        .collect();
    let mut traces = c.wire_traces(&edges);
    drop(edges);
    let limits = match flags.get("--limits") {
        Some(file) => parse_limits(&crate::source_text::read_input_text(
            Path::new(file),
            crate::source_text::MAX_CONFIG_BYTES,
        )?)?,
        None => Limits::new(),
    };
    let thresholds: Vec<_> = records
        .iter()
        .map(|(seg, _)| {
            let layer = seg.layer.to_ascii_lowercase();
            let width = seg.width_m.filter(|w| w.is_finite() && *w > 0.);
            if !seg.explicit_layer || layer == "unknown" {
                return Ok([None; 3]);
            }
            let amps = limits
                .get(&layer)
                .copied()
                .unwrap_or_default()
                .map(|l| l.zip(width).map(|(l, w)| l * w));
            if amps.iter().flatten().any(|&a| !a.is_finite() || a <= 0.) {
                return Err(format!(
                    "unrepresentable EM limit for layer {layer} at segment {} (line {})",
                    seg.segment_id, seg.line
                )
                .into());
            }
            Ok(amps)
        })
        .collect::<Result<_>>()?;
    let mut uncertainty = vec![[0.; 3]; traces.len()];
    let mut gamma = 0;
    let mut bounce = 0_f64;
    let mut resolved = false;
    let mut time_resolved = false;
    let mut dc = None;
    let mut grade_refined = false;
    if let Some((_, stop)) = deck.tran {
        crate::sim::noise::reject_unsupported(&deck, "emir")?;
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        config.backend = Backend::Auto;
        let refinement = c.peak_refinement();
        // Halve the *observed* maximum step, since a source bandwidth
        // cap can be much smaller than the deck's requested print step.
        let empty = traces.clone();
        let mut previous = vec![[0.; 3]; traces.len()];
        let mut straddles = vec![false; traces.len()];
        // A constant dense trajectory has exact moments. Carry this
        // condition across all meshes, including discontinuity limits.
        let mut constant = c.max_source_frequency() == 0.;
        for level in 0..=7 {
            let mut sim =
                crate::sim::start_transient(&deck, c.clone(), config.clone(), &resistances)?;
            traces.clone_from(&empty);
            bounce = 0.;
            let mut replay = None;
            if let Some(method) = refinement {
                let mut fine = traces.clone();
                let result = sim.replay_peaks(stop, |step, right| {
                    for trace in &mut fine {
                        trace.observe(step, right, pad);
                    }
                    bounce =
                        bounce.max(zams_solve::emir::peak_voltage(step, right, ground, GROUND));
                    Ok(())
                })?;
                let count = result.steps;
                write!(out, r#""refinement_capped":{},"#, result.capped)?;
                grade_refined = flags.contains_key("--peak-basis") && count > 0 && !result.capped;
                replay = Some((result, fine));
                if grade_refined {
                    write!(out, r#""peak_basis":"refined","#)?;
                    crate::outcome::report()
                        .provenance
                        .insert("peak_basis".into(), crate::quoted("refined"));
                }
                write!(out, r#""refinement":"{method}","refined_steps":{count},"#)?;
            }
            let mut steps = 0;
            resolved = stop > 0.;
            let mut widest = 0_f64;
            while sim.time < stop {
                steps += 1;
                resolved &= sim.emir_time_resolved();
                let (step, _) = sim.step(sim.emir_step_limit(stop))?;
                widest = widest.max(step.end - step.start);
                resistances.check_endpoint(&sim, &step)?;
                if constant {
                    constant = step.first == step.last
                        && step.first == sim.x
                        && (step.stage.is_empty() || step.first.as_ref() == step.stage.as_slice());
                }
                gamma = gamma.max(sim.stats.last_linear.gamma_dim);
                for trace in &mut traces {
                    trace.observe(&step, &sim.x, pad);
                }
                bounce = bounce.max(zams_solve::emir::peak_voltage(
                    &step, &sim.x, ground, GROUND,
                ));
            }
            if let Some((result, fine)) = replay {
                for (coarse, refined) in traces.iter_mut().zip(fine) {
                    coarse.merge_replay(&refined, &result, grade_refined);
                }
                write!(out, r#""accepted_steps":{steps},"#)?;
            }
            for (i, t) in traces.iter().enumerate() {
                // Refinement cannot recover a voltage drop lost to roundoff,
                // even when the trajectory is constant across all meshes.
                uncertainty[i] = [t.cancellation_a; 3];
                if !resolved {
                    continue;
                }
                let (avg, rms) = t.moments(stop);
                let now = [avg, rms, t.peak];
                // Bound the signed difference before taking the magnitude.
                // A safety factor covers first-order convergence and motion
                // of a peak between adjacent dense polynomials.
                if level > 0 && !constant {
                    uncertainty[i] = std::array::from_fn(|j| {
                        4. * (now[j] - previous[i][j]).abs()
                            + (64. * f64::EPSILON * t.peak).max(t.cancellation_a)
                    });
                }
                straddles[i] = interval_verdict(now.map(Some), thresholds[i], true, uncertainty[i])
                    == Status::Inconclusive;
                previous[i] = now;
            }
            if !resolved || level >= 2 && !straddles.contains(&true) {
                break;
            }
            let next = 0.5 * widest.min(config.max_step);
            if next < config.min_step || next <= 0. {
                if level == 0 {
                    resolved = false;
                    uncertainty.fill([f64::INFINITY; 3]);
                }
                break;
            }
            config.max_step = next;
            config.initial_step = config.initial_step.min(next);
        }
        // A limit overlap affects the aggregate and the wire whose
        // interval straddles the limit. Other wires keep their own bounds.
        time_resolved = resolved && !straddles.contains(&true);
    } else {
        let x = c.operating_point(None, None, &Backend::Auto)?;
        if x.len() >= 100_000 {
            gamma = zams_solve::linear::LinearLu::factor(
                &c.jacobians(0., &x)?.0,
                &Backend::Auto,
                workers,
            )?
            .metrics()
            .gamma_dim;
        }
        bounce = zams_solve::voltage(&x, ground).abs();
        dc = Some(x);
    }
    write!(
        out,
        r#""file":{},"gamma_dim":{gamma},"time_resolved":{time_resolved},"ground_bounce_v":{},"segments":["#,
        quoted(&map.file),
        num(Some(bounce))
    )?;
    for (idx, ((seg, (p, n)), trace)) in records.into_iter().zip(traces).enumerate() {
        let r = seg.nominal_value;
        let (avg, rms, peak, drop) = if r <= 0. || p == n {
            (None, None, None, None)
        } else if let Some(x) = &dc {
            let (i, v) = trace.dc(x, pad);
            uncertainty[idx][0] = trace.current_roundoff(x);
            (Some(i), None, None, Some(v))
        } else {
            let (i, rms) = trace.moments(deck.tran.unwrap().1);
            (Some(i), Some(rms), Some(trace.peak), Some(trace.drop_v))
        };
        let max = thresholds[idx];
        let dt = rms
            .zip(rth)
            .map(|(i, k)| tile + i * i * r * (1. + tc * tile) * k);
        let valid = (resolved || grade_refined)
            && drop.is_some_and(f64::is_finite)
            && bounce.is_finite()
            && dt.is_none_or(f64::is_finite);
        let s = interval_verdict([avg, rms, peak], max, valid, uncertainty[idx]);
        status = combine(status, s);
        if matches!(s, Status::Unknown | Status::Inconclusive) {
            *unresolved += 1;
        }
        if crate::outcome::json() && s == Status::Fail {
            for (((metric, current), limit), delta) in ["avg", "rms", "peak"]
                .into_iter()
                .zip([avg, rms, peak])
                .zip(max)
                .zip(uncertainty[idx])
            {
                let Some((i, l)) = current.zip(limit) else {
                    continue;
                };
                if current_verdict(i, l, delta) != Status::Fail {
                    continue;
                }
                let object = format!("{}/{}", seg.net_name, seg.segment_id);
                let mut check = crate::outcome::Check::new(
                    format!("{object}.{metric}"),
                    "emir",
                    crate::Exit::Fail,
                );
                check.object = Some(object.clone());
                check.value = Some(i.abs());
                check.unit = Some("A");
                check.max = Some(l);
                check.margin = Some(l - i.abs());
                check.t_s = (metric == "peak").then_some(trace.peak_time);
                crate::outcome::report().diagnostic_at(
                    "EM_LIMIT",
                    "error",
                    crate::outcome::Located {
                        file: Some(std::path::Path::new(&map.file)),
                        line: usize::try_from(seg.line).ok(),
                        object: Some(&object),
                        t_s: check.t_s,
                        hint: None,
                    },
                    &format!("{metric} current exceeds segment limit"),
                );
                crate::outcome::check(check);
            }
        }
        if idx > 0 {
            out.push(',');
        }
        write!(
            out,
            r#"{{"net":{},"segment_id":{},"line":{},"layer":{},"width_m":{},"length_m":{},"r_ohm":{},"i_avg_a":{},"i_rms_a":{},"i_peak_a":{},"v_drop_v":{},"delta_t_k":{},"status":"{}"}}"#,
            quoted(&seg.net_name),
            quoted(&seg.segment_id),
            seg.line,
            quoted(if seg.explicit_layer {
                &seg.layer
            } else {
                "unknown"
            }),
            num(seg.width_m),
            num(seg.length_m),
            r,
            num(avg),
            num(rms),
            num(peak),
            num(drop),
            num(dt),
            s.label()
        )?;
    }
    out.push_str("]}");
    Ok((status, out))
}

pub(super) fn run(args: Vec<String>) -> Result<ExitCode> {
    let args = args.into_iter().map(|arg| match arg.as_str() {
        "--spef" | "--dspf" => "--parasitics".into(),
        "--wire-rth" => "--rth-wire".into(),
        _ => arg,
    });
    let Some(mut flags) = crate::parse_flags(
        args,
        &[
            "--netlist",
            "--parasitics",
            "--pad",
            "--ground",
            "--limits",
            "--rth-wire",
            "--tile-k",
            "--tc1",
            "--threads",
            "--osdi",
            "--thermal-audit",
            "--json",
            "--reduction",
            "--peak-basis",
        ],
    )?
    else {
        writeln!(
            crate::outcome::stdout(),
            "Usage: zams emir --netlist FILE --parasitics FILE --pad NODE --limits FILE [OPTIONS]
       zams emir --netlist FILE --thermal-audit [--osdi FILE]
Emit zams.emir/1 JSON for original SPEF or DSPF segments. Only PASS exits zero.
Use .tran for RMS and peak currents. DC alone cannot certify wires.
Nonlinear replay can prove a violation. Without one the result is inconclusive.
  --spef, --dspf   Aliases for --parasitics FILE
  --ground NODE    Measure ground bounce at NODE relative to 0
  --rth-wire K/W   Report one-way Joule temperature rise (also --wire-rth)
  --tile-k K       Tile rise above ambient (default 0)
  --tc1 1/K        Correct wire resistance at tile temperature for heating only
  --thermal-audit  Polish DC and check native device power balance
  --osdi FILE      Load a trusted model library
  --threads N      Solver workers (default 20)
  --reduction none Preserve original segments (only supported mode)
  --peak-basis refined  Grade observed nonlinear peaks without certifying time resolution
  --json           Emit zams.result/2 with located segment checks"
        )?;
        return Ok(ExitCode::SUCCESS);
    };
    if flags.get("--peak-basis").is_some_and(|v| v != "refined") {
        return Err("--peak-basis requires refined".into());
    }
    flags.insert("--spef".into(), String::new());
    let workers = crate::analysis::threads(&flags)?.min(20);
    crate::outcome::phase(crate::Exit::Input);
    let mut unresolved = 0;
    let (status, payload) = analyze(&flags, workers, &mut unresolved).unwrap_or_else(|e| {
        crate::outcome::report().record_error(e.as_ref());
        (
            Status::Unknown,
            format!(r#"{{"reason":{}}}"#, quoted(&e.to_string())),
        )
    });
    let report =
        crate::deterministic_report("zams.emir/1", "emir", None, workers, status, &payload)?;
    writeln!(crate::outcome::stdout(), "{report}")?;
    let mut aggregate = crate::outcome::Check::new(
        "emir",
        "limits",
        match status {
            Status::Pass => crate::Exit::Ok,
            Status::Fail => crate::Exit::Fail,
            _ => crate::Exit::Inconclusive,
        },
    );
    if unresolved > 0 {
        aggregate.reason = Some(format!("{unresolved} inconclusive segments"));
    }
    crate::outcome::check(aggregate);
    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn strict_em_limits() {
        for value in [
            "0 A/m",
            "-1 A/m",
            "1",
            "NaN A/m",
            "inf A/m",
            "1e308 A/um",
            "1 A",
            "1 A/m extra",
        ] {
            assert!(parse_limits(&format!("[M1]\nrms=\"{value}\"")).is_err());
        }
        for extra in [
            "[m1]",
            "unknown=\"2 A/m\"",
            "peak=\"2 A/m\"",
            "avg=1",
            "[M2] junk",
        ] {
            assert!(parse_limits(&format!("[M1]\npeak=\"1 A/m\"\n{extra}")).is_err());
        }
        assert_eq!(
            verdict([Some(0.), Some(0.), Some(f64::NAN)], [Some(1.); 3], true),
            Status::Unknown
        );
        assert_eq!(
            verdict([None, None, Some(2.)], [Some(1.); 3], false),
            Status::Fail
        );
    }
}
