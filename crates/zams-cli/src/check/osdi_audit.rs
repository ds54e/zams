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
const JAC_ATOL: f64 = 1e-12; // S, upper bound on the roundoff allowance
const JAC_RTOL: f64 = 1e-3;
const CURRENT_ATOL: f64 = 1e-12; // A
const SOURCES: [&str; 3] = ["vg", "vd", "vb"];
const TERMS: [&str; 3] = ["gm", "gds", "gmb"];
const GATE_TERMS: [&str; 3] = ["dIg/dVg", "dIg/dVd", "dIg/dVb"];
const TEMP_SEGMENTS: usize = 8;
const STEPS: usize = 3;
const SAMPLES: usize = 1 + 2 * STEPS * SOURCES.len();

fn fd_steps(vdd: f64) -> [f64; STEPS] {
    // Even the widest stencil must stay on the same side of Vds=0.
    let h = H.min(0.05 * vdd / 32.);
    [h, 4. * h, 16. * h]
}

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
    // Keep the three requested points for the full audit. Intermediate
    // points are bound lazily to check the shape of the transfer curve.
    let mut sweep = vec![temps[0]];
    for &[lo, hi] in temps.array_windows() {
        for k in 1..TEMP_SEGMENTS {
            sweep.push(lo + (hi - lo) * (k as f64 / TEMP_SEGMENTS as f64));
        }
        sweep.push(hi);
    }
    flags.insert(
        "--temp".into(),
        sweep
            .iter()
            .map(f64::to_string)
            .collect::<Vec<_>>()
            .join(","),
    );
    outcome::phase(Exit::Fail);
    let (cards, rc) = deck::load_inputs(Path::new(&path), &flags, false, Some("dc"))?;
    let plan = deck::DeckPlan::with_grid_ledger(&cards, &flags, rc, None, "dc")?;
    if plan.template.point_count() != sweep.len() {
        return Err("--osdi-audit requires a single deck point per temperature".into());
    }
    let bind = |i: usize| {
        let temp = sweep[i];
        let deck = plan.point(i, &plan.models)?;
        if deck.options.get("temp").and_then(|s| s.parse().ok()) != Some(temp) {
            return Err(format!("deck did not bind {temp} C").into());
        }
        isolate(&deck, flags.get("--instance").map(String::as_str))
    };
    let probes = (0..sweep.len())
        .step_by(TEMP_SEGMENTS)
        .map(bind)
        .collect::<Vec<_>>();
    // A cold-only setup error must not suppress the other temperatures.
    let device = probes
        .iter()
        .find_map(|probe| probe.as_ref().ok().map(|(_, d)| d))
        .ok_or_else(|| {
            outcome::field("certified", "false".into());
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
                Err("OSDI instance, descriptor, polarity or igbmod changed with temperature".into())
            }
            Ok((circuit, _)) => {
                measure(circuit, &mut corners, workers, device.igbmod).map_err(|e| e.to_string())
            }
        };
        match measured {
            Ok(bits) => {
                // Compare complete sweeps, including every FD step at each bias.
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
    grade_temperature(&mut results, |index, biases| {
        let (circuit, other) = bind(index)?;
        if &other != device {
            return Err("OSDI device changed within temperature interval".into());
        }
        let drain = circuit.branch("vd").unwrap().0;
        let currents = circuit.map_source_sweep(SOURCES, biases, workers, |c, _| {
            Ok(c.dc(0., &Backend::Sparse).map(|x| -x[drain]))
        })?;
        if currents.len() != biases.len() {
            return Err("incomplete OSDI temperature probe".into());
        }
        Ok(currents)
    });
    report(device, &temps, &results, temperature_invariant)
}

#[derive(PartialEq)]
struct Device {
    instance: String,
    descriptor: String,
    polarity: f64,
    igbmod: bool,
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
    // Instance selectors take precedence over the bound (possibly binned) model.
    let igbmod = if let Some([_, value]) = selected.args[1..]
        .as_chunks::<2>()
        .0
        .iter()
        .rev()
        .find(|[key, _]| key.eq_ignore_ascii_case("igbmod"))
    {
        crate::expr::scalar(value)? != 0.
    } else {
        deck.models[&selected.args[0]]
            .numeric
            .iter()
            .rev()
            .find(|(key, _)| key.eq_ignore_ascii_case("igbmod"))
            .is_some_and(|(_, value)| *value != 0.)
    };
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
    // The builder stamps global shunts after element selection. Their
    // terminal currents belong to the surrounding circuit.
    base.options.remove("rshunt");
    base.options.remove("cshunt");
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
            igbmod,
        },
    ))
}

#[derive(Clone, Copy)]
struct Point {
    id: f64,
    ig: f64,
    gate_jac: [f64; 3],
    source: f64,
    jac: [f64; 3],
    direct_gds: f64,
    direct_roundoff: f64,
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
        // The direct adjoint entry is the negative dot product of the
        // drain column with y (excluding the clamp itself). Bound cancellation
        // by the scale of these terms, even when gds is only a few pS.
        let drain = c.node("d").unwrap().0;
        let direct_roundoff = f64::EPSILON
            * y.iter()
                .enumerate()
                .filter(|&(i, _)| i != d)
                .map(|(i, v)| (flow.get(i, drain) * v).abs())
                .sum::<f64>();
        self.record(&[gds, direct_roundoff]);

        // Igb flows between gate and body. A correct Id row alone supplies
        // no evidence about this path, even with an exact DC solution.
        rhs[d] = 0.;
        rhs[g] = -1.;
        let gate = linear::solve_transpose(&flow, &rhs, &Backend::Sparse)?;
        self.record(&gate);
        if self.non_finite == 0 {
            self.point = Some(Point {
                id: -x[d],
                ig: -x[g],
                gate_jac: [gate[g], gate[d], gate[b]],
                source: -x[s],
                jac: [y[g], gds, y[b]],
                direct_gds: y[d],
                direct_roundoff,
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
    fd: [Option<f64>; 3],
    gate_fd: [Option<f64>; 3],
    fd_verified: bool,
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

fn measure(
    circuit: &Circuit,
    corners: &mut [Corner],
    workers: usize,
    igbmod: bool,
) -> Result<Vec<Vec<u64>>> {
    let steps = fd_steps(corners[0].bias[1].abs());
    let mut rows = Vec::with_capacity(SAMPLES * corners.len());
    for c in corners.iter() {
        rows.push(c.bias);
        for axis in 0..3 {
            for h in steps {
                for delta in [-h, h] {
                    let mut row = c.bias;
                    row[axis] += delta;
                    rows.push(row);
                }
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
        .zip(primary.as_chunks::<SAMPLES>().0)
        .zip(other.as_chunks::<SAMPLES>().0)
    {
        corner.grade(samples, replay, steps, igbmod);
    }
    Ok(primary.into_iter().map(|sample| sample.bits).collect())
}

#[derive(Clone, Copy)]
struct Difference {
    slope: f64,
    roundoff: f64,
}

impl Difference {
    fn central(bias: f64, h: f64, lo: f64, hi: f64) -> Self {
        let span = (bias + h) - (bias - h);
        Self {
            slope: (hi - lo) / span,
            // Scale to the two currents being subtracted, never to another
            // terminal's current or a fixed conductance floor.
            roundoff: 8. * f64::EPSILON * hi.abs().max(lo.abs()) / span,
        }
    }

    fn resolved(self, scale_floor: f64) -> bool {
        self.slope == 0. || self.roundoff <= JAC_RTOL * self.slope.abs().max(scale_floor)
    }

    fn agrees(self, other: Self) -> bool {
        let scale = self.slope.abs().max(other.slope.abs());
        (self.slope - other.slope).abs()
            <= JAC_RTOL * scale + (self.roundoff + other.roundoff).min(JAC_ATOL)
    }
}

impl Corner {
    fn certified(&self) -> bool {
        self.fd_verified && self.failures.is_empty()
    }

    fn grade(
        &mut self,
        samples: &[Sample; SAMPLES],
        replay: &[Sample; SAMPLES],
        steps: [f64; STEPS],
        igbmod: bool,
    ) {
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
        let point = self.point.unwrap();
        for axis in 0..3 {
            let bias = self.bias[axis];
            let differences = |current: fn(Point) -> f64| {
                std::array::from_fn(|k| {
                    let i = 1 + 2 * (axis * STEPS + k);
                    Difference::central(
                        bias,
                        steps[k],
                        current(samples[i].point.unwrap()),
                        current(samples[i + 1].point.unwrap()),
                    )
                })
            };
            let drain = differences(|p| p.id);
            self.fd[axis] = self.compare(TERMS[axis], point.jac[axis], drain);
            if axis == 1 {
                self.compare("direct gds", point.direct_gds, drain);
            }
            self.gate_fd[axis] = self.compare(
                GATE_TERMS[axis],
                point.gate_jac[axis],
                differences(|p| p.ig),
            );
        }
        // A disabled or missing gate stamp can give an all-zero match.
        // An explicitly enabled gate-body path needs a measured response.
        if igbmod && self.gate_fd[2].is_none_or(|v| v == 0.) {
            self.failures.push("igbmod gate-body FD unverified".into());
        }
        self.fd_verified = self.failures.is_empty()
            && self.direct_err.is_some()
            && self.fd.iter().chain(&self.gate_fd).all(Option::is_some);
    }

    fn compare(
        &mut self,
        term: &str,
        analytic: f64,
        estimates: [Difference; STEPS],
    ) -> Option<f64> {
        if !analytic.is_finite()
            || estimates
                .iter()
                .any(|e| !e.slope.is_finite() || !e.roundoff.is_finite())
        {
            self.non_finite += 1;
            self.failures.push(format!("non-finite {term} comparison"));
            return None;
        }
        let pair = |floor| {
            estimates
                .array_windows::<2>()
                .find(|[a, b]| a.resolved(floor) && b.resolved(floor) && a.agrees(*b))
        };
        // Try every width before allowing a 1 pS resolution floor for
        // non-gate terms. Agreement with both secants still uses their
        // actual roundoff, independent of the stamp.
        let resolved = pair(0.).or_else(|| {
            if GATE_TERMS.contains(&term) {
                None
            } else {
                pair(JAC_ATOL)
            }
        });
        // In saturation even a correct gds can move Id by less than one
        // floating-point step. Require all widths to agree with the widest
        // secant and both drain stamps within their own subtraction errors.
        let widest = estimates[STEPS - 1];
        let bounded_gds = matches!(term, "gds" | "direct gds")
            && resolved.is_none_or(|pair| pair.iter().any(|s| s.slope == 0.))
            && estimates
                .iter()
                .all(|s| s.roundoff <= JAC_ATOL && s.agrees(widest));
        let (a, checks) = if bounded_gds {
            (widest, estimates.as_slice())
        } else if let Some(pair) = resolved {
            (pair[0], pair.as_slice())
        } else {
            self.failures.push(format!("{term} central FD unverified"));
            return None;
        };
        let diff = (analytic - a.slope).abs();
        if !diff.is_finite() {
            self.non_finite += 1;
            self.failures.push(format!("non-finite {term} comparison"));
            return None;
        }
        let scale = analytic.abs().max(a.slope.abs());
        let rel = if scale == 0. { 0. } else { diff / scale };
        if term == "direct gds" {
            self.direct_err = Some(rel);
        } else {
            self.max_err = Some(rel.max(self.max_err.unwrap_or_default()));
            self.max_abs = Some(diff.max(self.max_abs.unwrap_or_default()));
        }
        let stamp = Difference {
            slope: analytic,
            roundoff: if term == "direct gds" {
                self.point.map_or(0., |p| p.direct_roundoff)
            } else {
                0.
            },
        };
        // In deep cutoff a small gm can move Id by less than one ulp
        // of the standing drain leakage. Check a flat pair against the
        // widest probe before rejecting the stamp.
        let flat = analytic != 0. && checks.iter().any(|s| s.slope == 0.);
        if checks.iter().any(|s| !s.agrees(stamp))
            || (flat && !bounded_gds && (term != "gm" || !widest.agrees(stamp)))
        {
            self.failures
                .push(format!("{term} differs from central FD"));
        }
        Some(a.slope)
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

fn grade_temperature(
    results: &mut [Vec<Corner>],
    sample: impl Fn(usize, &[[f64; 3]]) -> Result<Vec<zams_solve::Result<f64>>>,
) {
    for j in 0..2 {
        let mut rows = Vec::new();
        let mut curves = Vec::new();
        for (i, first) in results[0].iter().enumerate() {
            let [Some(a), Some(b), Some(c)] =
                [first.point, results[1][i].point, results[2][i].point]
            else {
                continue;
            };
            let slack = CURRENT_ATOL + 0.02 * a.id.abs().max(b.id.abs()).max(c.id.abs());
            let turns = b.id < a.id.min(c.id) - slack || b.id > a.id.max(c.id) + slack;
            let (lo, hi) = if j == 0 { (a.id, b.id) } else { (b.id, c.id) };
            // Each endpoint has its own absolute current uncertainty.
            if !turns && (hi - lo).abs() <= 2. * CURRENT_ATOL + 0.02 * lo.abs().max(hi.abs()) {
                continue;
            }
            rows.push(first.bias);
            let mut curve = [f64::NAN; TEMP_SEGMENTS + 1];
            curve[0] = lo;
            curve[TEMP_SEGMENTS] = hi;
            curves.push((i, turns, curve));
        }
        if rows.is_empty() {
            continue;
        }
        for k in 1..TEMP_SEGMENTS {
            let ids = match sample(j * TEMP_SEGMENTS + k, &rows) {
                Ok(ids) => ids,
                Err(e) => {
                    for (i, _, _) in &curves {
                        results[j + 1][*i]
                            .failures
                            .push(format!("temperature probe failed: {e}"));
                    }
                    break;
                }
            };
            for ((i, _, curve), id) in curves.iter_mut().zip(ids) {
                let corner = &mut results[j + 1][*i];
                match id {
                    Err(e) => corner
                        .failures
                        .push(format!("temperature probe failed: {e}")),
                    Ok(v) if !v.is_finite() => {
                        corner.failures.push("non-finite temperature probe".into())
                    }
                    Ok(v) if v * corner.bias[1].signum() < -CURRENT_ATOL => {
                        corner
                            .failures
                            .push("temperature probe drain current sign".into());
                    }
                    Ok(v) => curve[k] = v,
                }
            }
        }
        for (i, turns, curve) in curves {
            if curve.iter().any(|id| id.is_nan()) {
                continue; // already diagnosed at the failed probe
            }
            // Compare adjacent log-current increments on an equally spaced
            // grid. A steep exponential has constant increments and a smooth
            // maximum reverses gradually. An isolated step concentrates
            // the change in one segment, regardless of gate overdrive.
            let log = curve.map(|id| (id.abs() + CURRENT_ATOL).ln());
            let jump = log.array_windows().enumerate().any(|(k, &[a, b, c])| {
                let (left, right) = (b - a, c - b);
                // Express the absolute current floor in log units too.
                let slack = CURRENT_ATOL / (curve[k + 1].abs() + CURRENT_ATOL);
                (left - right).abs() > slack + 0.02 + 0.3 * left.abs().max(right.abs())
            });
            if jump {
                let (index, reason) = if turns {
                    (1, "non-monotone temperature shift")
                } else {
                    (j + 1, "temperature discontinuity")
                };
                let failures = &mut results[index][i].failures;
                if !failures.iter().any(|f| f == reason) {
                    failures.push(reason.into());
                }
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
    let steps = fd_steps(results[0][0].bias[1].abs());
    outcome::field("fd_step_v", steps[0].to_string());
    outcome::field("fd_steps_v", format!("{steps:?}"));
    outcome::field("igbmod_enabled", device.igbmod.to_string());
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
            let certified = c.certified();
            let verified = c.fd_verified;
            let exit = if certified { Exit::Ok } else { Exit::Fail };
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
                let [fg, fd, fb] = c.fd.map(metric);
                let ig = metric(c.point.map(|p| p.ig));
                let [gg, gd, gb] = [0, 1, 2].map(|i| metric(c.point.map(|p| p.gate_jac[i])));
                let [fgg, fgd, fgb] = c.gate_fd.map(metric);
                rows.push(format!(
                    "{{\"name\":{name},\"status\":\"{status}\",\"vgs\":{vg},\"vds\":{vd},\"vbs\":{vb},\
                        \"certified\":{certified},\"fd_verified\":{verified},\
                        \"ig_a\":{ig},\"dig_dvg\":{gg},\"dig_dvd\":{gd},\"dig_dvb\":{gb},\
                        \"fd_dig_dvg\":{fgg},\"fd_dig_dvd\":{fgd},\"fd_dig_dvb\":{fgb},\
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
                     fd_verified={verified} max_jac_rel_err={err} max_residual={r} non_finite_count={} bit_exact={}{}",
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
    let failed = corners.clone().filter(|c| !c.certified()).count();
    let verified = count != 0 && corners.clone().all(|c| c.fd_verified);
    let certified = count != 0 && failed == 0;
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
    let status = if certified { "PASS" } else { "FAIL" };
    if !outcome::json() {
        writeln!(
            outcome::stdout(),
            "{status} {label} corners={count} failed_corners={failed} certified={certified} fd_verified={verified} max_jac_rel_err={err} \
             max_jac_abs_err_s={abs} max_direct_gds_rel_err={direct} max_residual={r} \
             non_finite_count={non_finite} bit_exact={exact}"
        )?;
    }
    Ok(format!(
        "\"status\":\"{status}\",\"certified\":{certified},\"fd_verified\":{verified},\"corner_count\":{count},\"failed_corners\":{failed},\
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
            ig: 0.,
            gate_jac: [0.; 3],
            jac: [0.; 3],
            direct_gds: 0.,
            direct_roundoff: 0.,
        }
    }

    #[test]
    fn osdi_audit_rejects_bad_derivatives_and_non_finite_differences() {
        let estimates = |slope| {
            [Difference {
                slope,
                roundoff: 0.,
            }; STEPS]
        };
        for term in TERMS.into_iter().chain(GATE_TERMS).chain(["direct gds"]) {
            for slope in [1e-5, 1e-18] {
                let mut corner = Corner::default();
                corner.compare(term, 0., estimates(slope));
                assert_eq!(corner.max_err.or(corner.direct_err), Some(1.));
                assert!(corner.failures[0].contains(term));
            }
        }
        let mut corner = Corner::default();
        corner.compare("gm", 0., estimates(f64::NAN));
        corner.compare("gmb", 0., estimates(f64::INFINITY));
        assert_eq!(corner.non_finite, 2);
        assert_eq!(corner.failures.len(), 2);
    }

    #[test]
    fn osdi_audit_bounds_saturated_gds_by_drain_current_roundoff() {
        // At fixed Vgs the cold CMG cutoff slope vanishes in Id subtraction.
        let steps = fd_steps(0.8);
        for (id, slope) in [(5.3e-13, 1.34e-28), (1.76e-4, 4.91e-13)] {
            let estimates =
                steps.map(|h| Difference::central(0.8, h, id - h * slope, id + h * slope));
            for term in ["gds", "direct gds"] {
                let mut good = Corner::default();
                good.compare(term, slope, estimates);
                assert!(good.failures.is_empty(), "{term} {id}");
                let mut bad = Corner::default();
                bad.compare(term, slope + 4. * estimates[2].roundoff, estimates);
                assert!(!bad.failures.is_empty());
            }
        }
    }

    #[test]
    fn osdi_audit_flat_cutoff_secants_bound_gm_by_drain_roundoff() {
        let estimates = fd_steps(1.2).map(|h| Difference::central(0., h, -1.2e-12, -1.2e-12));
        let mut good = Corner::default();
        good.compare("gm", 4.6e-29, estimates);
        assert!(good.failures.is_empty());
        let mut bad = Corner::default();
        bad.compare("gm", 1e-23, estimates);
        assert_eq!(bad.failures, ["gm differs from central FD"]);
    }

    #[test]
    fn osdi_audit_drain_contact_cancellation_only_bounds_the_direct_stamp() {
        let estimates = [Difference {
            slope: 1e-12,
            roundoff: 0.,
        }; STEPS];
        let mut c = Corner {
            point: Some(Point {
                direct_roundoff: 2e-13,
                ..reading(1e-12)
            }),
            ..Default::default()
        };
        c.compare("direct gds", 1.11e-12, estimates);
        assert!(c.failures.is_empty());
        c.compare("direct gds", 1.3e-12, estimates);
        c.compare("gds", 1.11e-12, estimates);
        assert_eq!(
            c.failures,
            [
                "direct gds differs from central FD",
                "gds differs from central FD"
            ]
        );
    }

    #[test]
    fn osdi_audit_prefers_resolved_secants_before_cutoff_fallback() {
        // The narrow pair could mask a stamp error that the widest
        // secant resolves. Select the same pair for both stamps.
        let estimates = [
            Difference {
                slope: 1.002e-14,
                roundoff: 3.2e-17,
            },
            Difference {
                slope: 1e-14,
                roundoff: 8e-18,
            },
            Difference {
                slope: 1e-14,
                roundoff: 2e-18,
            },
        ];
        let mut good = Corner::default();
        assert_eq!(good.compare("gm", 1e-14, estimates), Some(1e-14));
        assert!(good.failures.is_empty());
        let mut bad = Corner::default();
        bad.compare("gm", 1.0015e-14, estimates);
        assert!(!bad.failures.is_empty());
    }

    #[test]
    fn osdi_audit_requires_two_resolved_independent_steps() {
        let steps = fd_steps(1.2);
        // A small signal on a standing current needs the wider stencils.
        let slope = 4e-8;
        let estimates = steps.map(|h| Difference::central(0., h, 1. - h * slope, 1. + h * slope));
        assert!(!estimates[0].resolved(JAC_ATOL));
        let mut good = Corner::default();
        assert_eq!(
            good.compare("gm", slope, estimates),
            Some(estimates[1].slope)
        );
        assert!(good.failures.is_empty());

        // Only the first secant agrees with the stamp. The second and
        // third differ from each other as well, so no FD is established.
        let mut samples: [Sample; SAMPLES] = std::array::from_fn(|_| Sample {
            point: Some(reading(0.)),
            residual: Some(0.),
            ..Default::default()
        });
        samples[0].point.as_mut().unwrap().jac[0] = slope;
        for (k, h) in steps.into_iter().enumerate() {
            let delta = h * slope * (k + 1) as f64;
            samples[2 * k + 1].point = Some(reading(-delta));
            samples[2 * k + 2].point = Some(reading(delta));
        }
        let mut bad = Corner::default();
        bad.grade(&samples, &samples, steps, false);
        assert!(bad.fd[0].is_none());
        assert!(!bad.certified());
        assert_eq!(bad.failures, ["gm central FD unverified"]);
    }

    #[cfg(unix)]
    #[test]
    fn osdi_audit_uses_cmg_devtype_for_routed_and_native_cards() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let source = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_family.c");
        assert!(std::process::Command::new("cc")
            .args(["-shared", "-fPIC", "-DDEVTYPE"])
            .arg(source)
            .args(["-lm", "-o"])
            .arg(dir.0.join("cmg.osdi"))
            .status()?
            .success());
        let path = dir.0.join("device.sp");
        for (element, card, sign) in [
            ("M", "pmos level=72", -1.),
            ("N", "bsimcmg_va devtype=0", -1.),
            ("M", "nmos level=72", 1.),
            ("N", "bsimcmg_va devtype=1", 1.),
        ] {
            std::fs::write(
                &path,
                format!(
                    "CMG\npre_osdi cmg.osdi\n.model fin {card}\n{element}1 d g 0 0 fin l=30n\n.end"
                ),
            )?;
            let deck = deck::load_deck(&path, &Default::default())?;
            let (_, device) = isolate(&deck, None)?;
            assert_eq!(device.polarity, sign, "{card}");
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn osdi_audit_all_probe_bits_match_at_one_four_and_eight_workers() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let source =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
        assert!(std::process::Command::new("cc")
            .args(["-shared", "-fPIC"])
            .arg(source)
            .args(["-lm", "-o"])
            .arg(dir.0.join("mos.osdi"))
            .status()?
            .success());
        let path = dir.0.join("device.sp");
        std::fs::write(
            &path,
            "MOS
pre_osdi mos.osdi
.model qm mos4
M1 d g 0 0 qm rd=10
.end",
        )?;
        let deck = deck::load_deck(&path, &Default::default())?;
        let (circuit, device) = isolate(&deck, None)?;
        let run = |workers| -> Result<_> {
            let mut corners = grid(1.2);
            let bits = measure(&circuit, &mut corners, workers, device.igbmod)?;
            assert!(corners.iter().all(Corner::certified));
            assert_eq!(bits.len(), 25 * SAMPLES);
            Ok(bits)
        };
        let first = run(1)?;
        for workers in [4, 8] {
            for (i, sample) in run(workers)?.iter().enumerate() {
                assert_eq!(&first[i], sample, "{workers} workers, sample {i}");
            }
        }
        Ok(())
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
        replay[SAMPLES - 1].bits[0] = (-0.0_f64).to_bits();
        replay[6].residual = Some(2. * RESIDUAL_TOL);
        let mut c = Corner::default();
        c.grade(&samples, &replay, fd_steps(1.2), false);
        assert!(!c.certified());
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
