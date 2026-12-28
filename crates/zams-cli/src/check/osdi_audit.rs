//! DC qualification of one elaborated four-terminal OSDI device.
use crate::{
    deck::{self, LoadedDeck},
    outcome::{self, Check, Exit},
    quoted, sample_number, Result,
};
use std::{io::Write, path::Path};
use zams_solve::{
    linear::{self, Backend},
    Circuit, Source, GROUND,
};

const H: f64 = 1e-5; // V
const RESIDUAL_TOL: f64 = 1e-12;
const JAC_ATOL: f64 = 1e-12; // S
const JAC_RTOL: f64 = 1e-3;
const CURRENT_ATOL: f64 = 1e-12; // A
const SOURCES: [&str; 3] = ["vg", "vd", "vb"];
const TERMS: [&str; 3] = ["gm", "gds", "gmb"];

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(mut flags) = crate::parse_flags_with_inputs(
        args,
        &[
            "--netlist",
            "--osdi",
            "--instance",
            "--temps",
            "--vdd",
            "--threads",
            "--json",
        ],
        |_, _| false,
        |_| Ok("--netlist"),
    )?
    else {
        writeln!(outcome::stdout(), "{}", super::HELP)?;
        return Ok(());
    };
    let path = flags.remove("--netlist").ok_or("missing audit deck")?;
    let workers = match flags.get("--threads").map(String::as_str) {
        None | Some("1") => 1,
        Some("4") => 4,
        _ => return Err("--threads must be 1 or 4 for --osdi-audit".into()),
    };
    let vdd = flags
        .get("--vdd")
        .map_or(Ok(1.2), |v| sample_number("--vdd", v))?;
    if vdd * 0.05 <= H || vdd + H == vdd {
        return Err("--vdd must resolve a 10 uV step at low and high drain bias".into());
    }
    let text = flags.get("--temps").map_or("-40,27,125", String::as_str);
    let temps = text
        .split(',')
        .map(|s| sample_number("--temps", s.trim()))
        .collect::<Result<Vec<_>>>()?;
    if temps.len() != 3
        || temps[0] <= -273.15
        || temps.windows(2).any(|p| p[0] + 273.15 >= p[1] + 273.15)
    {
        return Err(
            "--temps requires three increasing Celsius temperatures above absolute zero".into(),
        );
    }
    // Use the ordinary .temp override so expressions and model selection see each T.
    flags.insert("--temp".into(), text.into());
    outcome::phase(Exit::Fail);
    let (cards, rc) = deck::load_inputs(Path::new(&path), &flags, false, Some("dc"))?;
    let plan = deck::DeckPlan::with_grid_ledger(&cards, &flags, rc, None, "dc")?;
    if plan.template.point_count() != temps.len() {
        return Err("--osdi-audit requires a single deck point per temperature".into());
    }
    let probes = temps
        .iter()
        .enumerate()
        .map(|(i, &temp)| {
            let deck = plan.point(i, &plan.models)?;
            if deck.options.get("temp").and_then(|s| s.parse().ok()) != Some(temp) {
                return Err(format!("deck did not bind {temp} C").into());
            }
            isolate(&deck, flags.get("--instance").map(String::as_str))
        })
        .collect::<Vec<_>>();
    // A cold-only setup error must not suppress the other temperatures.
    let device = probes
        .iter()
        .find_map(|probe| probe.as_ref().ok().map(|(_, d)| d))
        .ok_or_else(|| {
            Exit::Fail.error(
                probes
                    .iter()
                    .zip(&temps)
                    .filter_map(|(p, t)| p.as_ref().err().map(|e| format!("{t} C: {e}")))
                    .collect::<Vec<_>>()
                    .join(", "),
            )
        })?;
    let mut results = Vec::new();
    let mut previous = None;
    let mut temperature_invariant = true;
    for probe in &probes {
        let mut corners = grid(device.polarity * vdd);
        let measured = match probe {
            Err(e) => Err(e.to_string()),
            Ok((_, other)) if other != device => {
                Err("OSDI instance, descriptor or polarity changed with temperature".into())
            }
            Ok((circuit, _)) => measure(circuit, &mut corners, workers).map_err(|e| e.to_string()),
        };
        match measured {
            Ok(bits) => {
                // Compare complete sweeps, including the six FD probes per bias.
                // An incomplete or inconsistent replay cannot establish invariance.
                temperature_invariant &= corners.iter().all(|c| c.bit_exact)
                    && previous.as_ref().is_none_or(|last| last == &bits);
                previous = Some(bits);
                grade_sweep(&mut corners);
            }
            Err(reason) => {
                temperature_invariant = false;
                for c in &mut corners {
                    c.failures.push(reason.clone());
                }
            }
        }
        results.push(corners);
    }
    grade_temperature(&temps, &mut results);
    report(device, &temps, &results, temperature_invariant)
}

#[derive(PartialEq)]
struct Device {
    instance: String,
    descriptor: String,
    polarity: f64,
}

fn isolate(deck: &LoadedDeck, instance: Option<&str>) -> Result<(Circuit, Device)> {
    let mut candidates = deck.elements().iter().filter(|e| {
        deck::osdi_instance(deck, e)
            && instance.is_none_or(|s| deck.probe_name(&e.name).eq_ignore_ascii_case(s))
    });
    let selected = candidates
        .next()
        .ok_or("no matching OSDI device, check --instance and --osdi")?;
    if candidates.next().is_some() {
        return Err("multiple OSDI devices, select one with --instance".into());
    }
    if selected.nodes.len() != 4
        || !selected
            .args
            .first()
            .is_some_and(|m| deck.models.contains_key(m))
    {
        return Err("expected a four-terminal OSDI MOS and a model card".into());
    }
    let polarity = crate::analysis::op::model_polarity(deck, selected);
    if polarity.abs() != 1. {
        return Err("invalid MOS polarity".into());
    }
    // Keep the bound geometry, bin and multiplier, even for hierarchical devices
    // whose original source and bulk shared a node. Do not stamp surrounding loads.
    let remove: Vec<_> = deck
        .elements()
        .iter()
        .filter(|e| e.name != selected.name)
        .map(|e| e.name.as_str())
        .collect();
    let mut base = deck.without_elements(&remove);
    base.nodeset.clear();
    base.ic.clear();
    base.capacitor_ic.clear();
    for (pin, node) in ["d", "g", "s", "b"].iter().enumerate() {
        base.split_loop_pin(0, pin, node)?;
    }
    let mut builder = deck.base_builder_with_observer(&base, None, None, true)?;
    for (node, name) in [("g", "vg"), ("d", "vd"), ("b", "vb"), ("s", "vs")] {
        let pin = builder.existing_node(node).ok_or("unbound OSDI terminal")?;
        builder.named_voltage(name, pin, GROUND, Source::Dc(0.), Default::default())?;
    }
    let circuit = builder.build()?;
    let model = circuit
        .osdi_model_info(0)
        .ok_or("expected an OSDI descriptor")?
        .name
        .to_owned();
    Ok((
        circuit,
        Device {
            instance: deck.probe_name(&selected.name).into(),
            descriptor: model,
            polarity,
        },
    ))
}

#[derive(Clone, Copy)]
struct Point {
    id: f64,
    source: f64,
    jac: [f64; 3],
    direct_gds: f64,
}

#[derive(Default)]
struct Sample {
    point: Option<Point>,
    bits: Vec<u64>,
    non_finite: usize,
    residual: Option<f64>,
    error: Option<String>,
}

impl Sample {
    fn record(&mut self, values: &[f64]) {
        self.non_finite += values.iter().filter(|v| !v.is_finite()).count();
        self.bits.extend(values.iter().map(|v| v.to_bits()));
    }

    fn solve(&mut self, mut c: Circuit, [g, d, b, s]: [usize; 4]) -> zams_solve::Result<()> {
        let x = c.operating_point(None, None, &Backend::Sparse)?;
        self.record(&x);
        if self.non_finite > 0 {
            return Ok(());
        }
        let r = c.dc_residual(0., &x)?;
        self.record(&r);
        if r.iter().all(|v| v.is_finite()) {
            self.residual = Some(r.iter().fold(0_f64, |m, v| m.max(v.abs())));
        }
        self.record(&c.charges(&x)?);
        let (flow, charge) = c.jacobians(0., &x)?;
        for matrix in [&flow, &charge] {
            for i in 0..matrix.dim() {
                self.bits.push(matrix.row(i).len() as u64);
                for &(col, value) in matrix.row(i) {
                    self.bits.push(col as u64);
                    self.record(&[value]);
                }
            }
        }
        if self.non_finite != 0 {
            return Ok(());
        }
        // Id = -I(Vd). Solve J^T y = -e_Vd once. Its clamp rows give
        // dId/dVg,dId/dVd,dId/dVb including all internal-node responses.
        let mut rhs = vec![0.; x.len()];
        rhs[d] = -1.;
        let y = linear::solve_transpose(&flow, &rhs, &Backend::Sparse)?;
        self.record(&y);
        // For a floating four-terminal MOS, shifting all four pins together
        // leaves Id unchanged. Compute gds from the other three sensitivities
        // to avoid subtracting two large drain contact conductances at cutoff.
        // Retain and independently check the direct drain derivative as well.
        let sum = y[s] + y[g] + y[b];
        let rounding = 4. * f64::EPSILON * (y[s].abs() + y[g].abs() + y[b].abs());
        let gds = if sum.abs() <= rounding { y[d] } else { -sum };
        self.record(&[gds]);
        if self.non_finite == 0 {
            self.point = Some(Point {
                id: -x[d],
                source: -x[s],
                jac: [y[g], gds, y[b]],
                direct_gds: y[d],
            });
        }
        Ok(())
    }
}

#[derive(Default)]
struct Corner {
    name: String,
    bias: [f64; 3],
    point: Option<Point>,
    fd: Option<[f64; 3]>,
    max_err: Option<f64>,
    max_abs: Option<f64>,
    direct_err: Option<f64>,
    non_finite: usize,
    residual: Option<f64>,
    bit_exact: bool,
    failures: Vec<String>,
}

fn grid(v: f64) -> Vec<Corner> {
    let mut grid = Vec::new();
    let mut add = |name: String, bias| {
        grid.push(Corner {
            name,
            bias,
            ..Default::default()
        })
    };
    for i in 0..=10 {
        let name = match i {
            0 => "cutoff".into(),
            2 => "subthreshold".into(),
            10 => "saturation".into(),
            _ => format!("gate_{i}"),
        };
        add(name, [v * (i as f64 / 10.), v, 0.]);
    }
    for i in (1..10).rev() {
        add(format!("drain_{i}"), [v, v * (i as f64 / 10.), 0.]);
    }
    let low = v * 0.05;
    add("linear".into(), [v, low, 0.]);
    add("reverse".into(), [v - low, -low, -low]);
    for i in 1..=3 {
        add(
            if i == 3 {
                "body_bias".into()
            } else {
                format!("body_{i}")
            },
            [v, v, -v * (i as f64 / 10.)],
        );
    }
    grid
}

fn measure(circuit: &Circuit, corners: &mut [Corner], workers: usize) -> Result<Vec<Vec<u64>>> {
    let mut rows = Vec::new();
    for c in corners.iter() {
        rows.push(c.bias);
        for axis in 0..3 {
            for delta in [-H, H] {
                let mut row = c.bias;
                row[axis] += delta;
                rows.push(row);
            }
        }
    }
    let branches = ["vg", "vd", "vb", "vs"].map(|s| circuit.branch(s).unwrap().0);
    let run = |n| {
        circuit.map_source_sweep(SOURCES, &rows, n, |c, _| {
            let mut sample = Sample::default();
            if let Err(e) = sample.solve(c.clone(), branches) {
                // Some public solver calls reject a vector before exposing
                // its entries. Count that rejection as one observed failure.
                if matches!(&e, zams_api::AmsError::ProtocolViolation(msg) if msg.contains("non-finite")) {
                    sample.non_finite += 1;
                }
                sample.error = Some(e.to_string());
            }
            Ok(sample)
        })
    };
    let primary = run(workers)?;
    let other = run(if workers == 1 { 4 } else { 1 })?;
    if primary.len() != rows.len() || other.len() != rows.len() {
        return Err("incomplete OSDI source sweep".into());
    }
    for ((corner, samples), replay) in corners
        .iter_mut()
        .zip(primary.as_chunks::<7>().0)
        .zip(other.as_chunks::<7>().0)
    {
        corner.grade(samples, replay);
    }
    Ok(primary.into_iter().map(|sample| sample.bits).collect())
}

impl Corner {
    fn grade(&mut self, samples: &[Sample; 7], replay: &[Sample; 7]) {
        self.bit_exact = true;
        for (k, (sample, repeat)) in samples.iter().zip(replay).enumerate() {
            if let Some(e) = &sample.error {
                self.failures.push(format!("sample {k}: {e}"));
            }
            self.non_finite += sample.non_finite;
            if sample.bits != repeat.bits || sample.error != repeat.error {
                self.bit_exact = false;
                self.failures.push(format!("sample {k}: 1T/4T mismatch"));
                self.non_finite += repeat.non_finite;
            }
            for r in [sample.residual, repeat.residual].into_iter().flatten() {
                self.residual = Some(r.max(self.residual.unwrap_or_default()));
            }
        }
        if self.non_finite > 0 {
            self.failures.push("non-finite sample".into());
        }
        if self.residual.is_some_and(|r| r > RESIDUAL_TOL) {
            self.failures.push("DC residual exceeds tolerance".into());
        }
        self.point = samples[0].point;
        if samples
            .iter()
            .chain(replay)
            .any(|s| s.point.is_none() || s.residual.is_none())
        {
            self.bit_exact = false;
            self.failures.push("incomplete operating point".into());
            return;
        }
        let fd = std::array::from_fn(|j| {
            (samples[j * 2 + 2].point.unwrap().id - samples[j * 2 + 1].point.unwrap().id) / (2. * H)
        });
        self.compare(fd);
    }

    fn compare(&mut self, fd: [f64; 3]) {
        let point = self.point.unwrap();
        for (i, term) in TERMS.iter().enumerate() {
            let analytic = point.jac[i];
            let diff = (analytic - fd[i]).abs();
            let scale = analytic.abs().max(fd[i].abs());
            if !diff.is_finite() {
                self.non_finite += 1;
                self.failures.push(format!("non-finite {term} comparison"));
                continue;
            }
            let rel = if scale == 0. { 0. } else { diff / scale };
            self.max_err = Some(rel.max(self.max_err.unwrap_or_default()));
            self.max_abs = Some(diff.max(self.max_abs.unwrap_or_default()));
            if diff > JAC_ATOL + JAC_RTOL * scale {
                self.failures
                    .push(format!("{term} differs from central FD"));
            }
        }
        if fd[1].is_finite() {
            let diff = (point.direct_gds - fd[1]).abs();
            let scale = point.direct_gds.abs().max(fd[1].abs());
            self.direct_err = Some(if scale == 0. { 0. } else { diff / scale });
            if diff > JAC_ATOL + JAC_RTOL * scale {
                self.failures
                    .push("direct gds differs from central FD".into());
            }
        }
        self.fd = Some(fd);
    }
}

fn grade_sweep(corners: &mut [Corner]) {
    let sat = corners.iter().position(|c| c.name == "saturation").unwrap();
    if let (Some(off), Some(on)) = (corners[0].point, corners[sat].point) {
        if on.id.abs() <= off.id.abs() + CURRENT_ATOL {
            corners[sat]
                .failures
                .push("no gate-controlled turn-on".into());
        }
    }
    for i in 0..corners.len() {
        let Some(p) = corners[i].point else { continue };
        if p.id * corners[i].bias[1].signum() < -CURRENT_ATOL {
            corners[i].failures.push("drain current sign".into());
        }
        if i == 0 {
            continue;
        }
        // The reverse bias swaps D and S, shifting Vgs and Vbs. Compare
        // against Is so gate leakage need not be zero.
        if corners[i].name == "reverse" {
            if let Some(q) = corners[i - 1].point {
                if (p.id - q.source).abs() > CURRENT_ATOL + 0.02 * p.id.abs().max(q.source.abs()) {
                    corners[i].failures.push("D/S symmetry".into());
                }
            }
            continue;
        }
        let prev = if corners[i - 1].name == "reverse" {
            sat
        } else {
            i - 1
        };
        let Some(q) = corners[prev].point else {
            continue;
        };
        let axis = (0..3)
            .find(|&j| corners[i].bias[j] != corners[prev].bias[j])
            .unwrap();
        let delta = corners[i].bias[axis] - corners[prev].bias[axis];
        // A smooth segment's secant should be commensurate with the endpoint slopes.
        let bound = 1.5 * delta.abs() * p.jac[axis].abs().max(q.jac[axis].abs());
        if (p.id - q.id).abs() > bound + CURRENT_ATOL {
            corners[i].failures.push("bias discontinuity".into());
        }
    }
}

fn grade_temperature(temps: &[f64], results: &mut [Vec<Corner>]) {
    for i in 0..results[0].len() {
        let [Some(a), Some(b), Some(c)] = [0, 1, 2].map(|j| results[j][i].point) else {
            continue;
        };
        let peak = a.id.abs().max(b.id.abs()).max(c.id.abs());
        // Near the temperature-coefficient crossover a transfer curve can
        // have a shallow extremum. Do not prescribe the direction of change.
        let slack = CURRENT_ATOL + 0.02 * peak;
        if b.id < a.id.min(c.id) - slack || b.id > a.id.max(c.id) + slack {
            results[1][i]
                .failures
                .push("non-monotone temperature shift".into());
        }
        // Bound jumps even for monotone data. Subthreshold leakage may
        // shift by decades, so compare log currents per degree with a
        // separate limit for the full-gate sweeps.
        let vdd = results[0][0].bias[1].abs();
        let limit = if results[0][i].bias[0].abs() >= 0.9 * vdd {
            0.02
        } else {
            0.15
        };
        for (j, pair) in [a, b, c].windows(2).enumerate() {
            let log_id = |p: Point| (p.id.abs() + CURRENT_ATOL).ln();
            if (log_id(pair[0]) - log_id(pair[1])).abs() > limit * (temps[j + 1] - temps[j]) {
                results[j + 1][i]
                    .failures
                    .push("temperature discontinuity".into());
            }
        }
    }
}

fn report(
    device: &Device,
    temps: &[f64],
    results: &[Vec<Corner>],
    temperature_invariant: bool,
) -> Result<()> {
    let instance = &device.instance;
    let descriptor = &device.descriptor;
    outcome::field("instance", quoted(instance));
    outcome::field("descriptor", quoted(descriptor));
    outcome::field("determinism_threads", "[1,4]".into());
    outcome::field("jac_rtol", JAC_RTOL.to_string());
    outcome::field("jac_atol_s", JAC_ATOL.to_string());
    outcome::field("fd_step_v", H.to_string());
    outcome::field("residual_tol", RESIDUAL_TOL.to_string());
    outcome::field("vdd", results[0][0].bias[1].abs().to_string());
    outcome::field(
        "temperature_invariant_warning",
        temperature_invariant.to_string(),
    );
    let mut temperatures = Vec::new();
    if !outcome::json() {
        writeln!(
            outcome::stdout(),
            "OSDI audit  {instance} ({descriptor})  1T vs 4T"
        )?;
    }
    if temperature_invariant {
        let message = "OSDI operating points, residuals and Jacobians are bit-identical at all three temperatures. \
                       The model may be temperature-independent or the temperature may not be reaching it.";
        if outcome::json() {
            outcome::report().diagnostic("OSDI_TEMPERATURE_INVARIANT", "warning", message);
        } else {
            writeln!(outcome::stdout(), "WARNING {message}")?;
        }
    }
    for (&temp, corners) in temps.iter().zip(results) {
        let mut rows = Vec::new();
        for c in corners {
            let exit = if c.failures.is_empty() {
                Exit::Ok
            } else {
                Exit::Fail
            };
            let mut check = Check::new(format!("{temp} C {}", c.name), "osdi_audit", exit);
            check.object = Some(instance.into());
            check.value = c.max_err;
            if !c.failures.is_empty() {
                check.reason = Some(c.failures.join(", "));
            }
            outcome::check(check);
            let [vg, vd, vb] = c.bias;
            let id = metric(c.point.map(|p| p.id));
            let err = metric(c.max_err);
            let r = metric(c.residual);
            let status = exit.status(true);
            if outcome::json() {
                let name = quoted(&c.name);
                let direct = metric(c.point.map(|p| p.direct_gds));
                let direct_err = metric(c.direct_err);
                let abs = metric(c.max_abs);
                let failures = crate::quoted_list(&c.failures);
                let [gm, gds, gmb] = [0, 1, 2].map(|i| metric(c.point.map(|p| p.jac[i])));
                let [fg, fd, fb] = [0, 1, 2].map(|i| metric(c.fd.map(|f| f[i])));
                rows.push(format!(
                    "{{\"name\":{name},\"status\":\"{status}\",\"vgs\":{vg},\"vds\":{vd},\"vbs\":{vb},\
                        \"id_a\":{id},\"gm\":{gm},\"gds\":{gds},\"gmb\":{gmb},\
                        \"fd_gm\":{fg},\"fd_gds\":{fd},\"fd_gmb\":{fb},\
                        \"direct_gds\":{direct},\"direct_gds_rel_err\":{direct_err},\
                        \"max_jac_abs_err_s\":{abs},\"max_jac_rel_err\":{err},\"max_residual\":{r},\
                        \"non_finite_count\":{},\"bit_exact\":{},\"failures\":[{failures}]}}",
                    c.non_finite, c.bit_exact
                ));
            } else {
                writeln!(
                    outcome::stdout(),
                    "{status} {temp} C {:<14} Vgs={vg} Vds={vd} Vbs={vb} Id={id} \
                     max_jac_rel_err={err} max_residual={r} non_finite_count={} bit_exact={}{}",
                    c.name,
                    c.non_finite,
                    c.bit_exact,
                    if c.failures.is_empty() {
                        String::new()
                    } else {
                        format!("  {}", c.failures.join(", "))
                    }
                )?;
            }
        }
        let metrics = summary(corners.iter(), &format!("{temp} C"))?;
        temperatures.push(format!(
            r#"{{"temp_c":{temp},{metrics},"corners":[{}]}}"#,
            rows.join(",")
        ));
    }
    let metrics = summary(results.iter().flatten(), "overall")?;
    if outcome::json() {
        writeln!(
            outcome::stdout(),
            r#"{{{metrics},"temperatures":[{}]}}"#,
            temperatures.join(",")
        )?;
    }
    Ok(())
}

// Shortest round-trip scientific notation keeps leakage-scale values legible.
fn metric(x: Option<f64>) -> String {
    x.filter(|v| v.is_finite())
        .map_or_else(|| "null".into(), |v| format!("{v:e}"))
}

fn summary<'a>(corners: impl Iterator<Item = &'a Corner> + Clone, label: &str) -> Result<String> {
    let count = corners.clone().count();
    let failed = corners.clone().filter(|c| !c.failures.is_empty()).count();
    let non_finite = corners.clone().map(|c| c.non_finite).sum::<usize>();
    let exact = corners.clone().all(|c| c.bit_exact);
    let r = metric(corners.clone().filter_map(|c| c.residual).reduce(f64::max));
    let abs = metric(corners.clone().filter_map(|c| c.max_abs).reduce(f64::max));
    let direct = metric(
        corners
            .clone()
            .filter_map(|c| c.direct_err)
            .reduce(f64::max),
    );
    let err = metric(corners.filter_map(|c| c.max_err).reduce(f64::max));
    let status = if failed == 0 { "PASS" } else { "FAIL" };
    if !outcome::json() {
        writeln!(
            outcome::stdout(),
            "{status} {label} corners={count} failed_corners={failed} max_jac_rel_err={err} \
             max_jac_abs_err_s={abs} max_direct_gds_rel_err={direct} max_residual={r} \
             non_finite_count={non_finite} bit_exact={exact}"
        )?;
    }
    Ok(format!(
        "\"status\":\"{status}\",\"corner_count\":{count},\"failed_corners\":{failed},\
                        \"non_finite_count\":{non_finite},\"bit_exact\":{exact},\"max_jac_abs_err_s\":{abs},\
                        \"max_direct_gds_rel_err\":{direct},\"max_residual\":{r},\"max_jac_rel_err\":{err}"
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reading(id: f64) -> Point {
        Point {
            id,
            source: -id,
            jac: [0.; 3],
            direct_gds: 0.,
        }
    }

    #[test]
    fn osdi_audit_rejects_bad_derivatives_and_non_finite_differences() {
        for (i, term) in TERMS.iter().enumerate() {
            let mut corner = Corner {
                point: Some(reading(0.)),
                ..Default::default()
            };
            let mut fd = [0.; 3];
            fd[i] = 1e-5;
            corner.compare(fd);
            assert_eq!(corner.max_err, Some(1.));
            assert!(corner.failures[0].contains(term));
        }
        let mut corner = Corner {
            point: Some(reading(0.)),
            ..Default::default()
        };
        corner.compare([f64::NAN, 0., f64::INFINITY]);
        assert_eq!(corner.non_finite, 2);
        assert_eq!(corner.failures.len(), 2);
    }

    #[test]
    fn osdi_audit_checks_residual_and_exact_bits_of_fd_samples() {
        let samples = std::array::from_fn(|_| Sample {
            point: Some(reading(0.)),
            bits: vec![0.0_f64.to_bits()],
            residual: Some(0.),
            ..Default::default()
        });
        let mut replay = std::array::from_fn(|_| Sample {
            point: Some(reading(0.)),
            bits: vec![0.0_f64.to_bits()],
            residual: Some(0.),
            ..Default::default()
        });
        replay[5].bits[0] = (-0.0_f64).to_bits();
        replay[6].residual = Some(2. * RESIDUAL_TOL);
        let mut c = Corner::default();
        c.grade(&samples, &replay);
        assert!(!c.bit_exact);
        assert!(c.failures.iter().any(|e| e.contains("1T/4T")));
        assert!(c.failures.iter().any(|e| e.contains("residual")));
    }

    #[test]
    fn osdi_audit_rejects_jumps_wrong_sign_and_broken_reverse_symmetry() {
        let mut corners = grid(1.2);
        for c in &mut corners {
            c.point = Some(reading(match c.name.as_str() {
                "cutoff" => -1e-3,
                "reverse" => -5e-4,
                _ => 1e-3,
            }));
        }
        grade_sweep(&mut corners);
        let failed = |name, reason| {
            corners
                .iter()
                .any(|c| c.name == name && c.failures.iter().any(|s| s == reason))
        };
        assert!(failed("cutoff", "drain current sign"));
        assert!(failed("gate_1", "bias discontinuity"));
        assert!(failed("reverse", "D/S symmetry"));
    }
}
