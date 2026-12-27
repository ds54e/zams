//! Local MOS1 mismatch. Each device owns a two-dimensional covariance block
//! for polarity-normalized threshold (V) and fractional beta. Grid entries
//! and sample statistics stay in seconds until the Liberty writer.

use super::{
    cells,
    engine::{sweep, Bench, Target, Window},
    liberty, oracle, sequential,
    verify::Probe,
    Result, Spec,
};
use crate::Exit;
use std::sync::atomic::{AtomicBool, Ordering};
use zams_cli::pdk_install::{hex, sha256_bytes};
use zams_solve::{
    batched_mc::perturbations, linear::Backend, ActiveStampSummary, CircuitBuilder, Config, Method,
    Mos1, Node, Simulator, Source, GROUND,
};

const MIN_SAMPLES: usize = 1_000;
const MAX_RELATIVE_ERROR: f64 = 0.10;
type Pair = [f64; 2]; // delay, transition

#[derive(Default)]
pub(super) struct Run {
    pub enabled: bool,
    pub samples: Option<usize>,
    pub seed: Option<u64>,
    pub avt: Option<f64>,
    pub abeta: Option<f64>,
    pub rho: Option<f64>,
    counts: Counts,
    points: Vec<String>,
}

impl Run {
    pub fn reset_audit(&mut self) {
        self.counts = Counts::default();
        self.points.clear();
    }

    fn coefficients(&self) -> [f64; 2] {
        [self.avt.unwrap_or(0.003), self.abeta.unwrap_or(0.01)]
    }

    pub fn validate(&mut self, mode: &str, s: &Spec) -> Result<()> {
        self.enabled |= self.samples.is_some();
        if self.seed.is_some() && self.samples.is_none() {
            return Err("--lvf-seed requires --lvf-mc".into());
        }
        if !self.enabled {
            if self.avt.is_some() || self.abeta.is_some() || self.rho.is_some() {
                return Err("LVF coefficients require --lvf or --lvf-mc".into());
            }
            return Ok(());
        }
        if mode != "--liberty" || s.mac.is_some() {
            return Err("LVF requires --liberty with MOS1 cells".into());
        }
        if let Some(n) = self.samples {
            if n < MIN_SAMPLES {
                return Err(format!("--lvf-mc requires at least {MIN_SAMPLES} samples").into());
            }
            crate::limits::points("LVF MC samples", n)?;
        }
        let a = self.coefficients();
        if a.iter().any(|v| !v.is_finite() || *v < 0.)
            || a == [0.; 2]
            || !(-1.0..=1.0).contains(&self.rho.unwrap_or_default())
        {
            return Err("invalid LVF Pelgrom sigma or covariance".into());
        }
        Ok(())
    }

    pub fn json_field(&self) -> String {
        if self.points.is_empty() && self.counts.attempted == 0 {
            return String::new();
        }
        let [avt, abeta] = self.coefficients();
        let rho = self.rho.unwrap_or_default();
        let mut audit = String::new();
        let points = self.points.join(",");
        if let Some(n) = self.samples {
            let seed = self.seed.unwrap_or(1);
            let digest = hex(&sha256_bytes(points.as_bytes()));
            audit = format!(
                r#""samples_per_point":{n},"seed":{seed},{},"audit_digest":"{digest}","#,
                self.counts.json()
            );
        }
        format!(
            r#""lvf":{{"avt_v_um":{avt:?},"abeta_um":{abeta:?},"rho":{rho:?},{audit}"points":[{points}]}},"#
        )
    }

    pub fn model<'a>(&self, s: &Spec, cell: Target<'a>) -> Result<Option<Model<'a>>> {
        if !self.enabled {
            return Ok(None);
        }
        let builder = if let Some(deck) = cell.deck {
            deck.builder()?
        } else {
            let mut builder = CircuitBuilder::new();
            cells::stamp_at(
                &mut builder,
                cell.reference.ok_or("missing LVF cell deck")?,
                s.corner.as_ref().map(|corner| corner.temp_c),
            );
            builder
        };
        let circuit = builder.build()?;
        let devices: Vec<_> = circuit.mos_models().cloned().collect();
        let passive = circuit.passive_linear_decomposition();
        // Only replay circuits fully described by the exported MOS1 and fixed
        // RC stamps. Never silently omit a private model or a charge law.
        let supported = ActiveStampSummary {
            devices: devices.len(),
            ..Default::default()
        };
        if devices.is_empty()
            || passive.active != supported
            || circuit.branch_rows().next().is_some()
        {
            return Err(
                Exit::Input.error("LVF requires a MOS1 cell with only fixed R/C parasitics")
            );
        }
        let mut nodes = vec![None; circuit.initial().len()];
        for (name, node) in circuit.named_nodes() {
            nodes[node.0] = Some(name.to_string());
        }
        let mut sigma = Vec::new();
        for m in &devices {
            // Coefficients are specified per micrometre, W and L in metres.
            let root_area = (m.w * m.l * m.multiplier).sqrt() * 1e6;
            for a in self.coefficients() {
                let value = a / root_area;
                if !value.is_finite() || (a > 0. && value <= 0.) || !(value * value).is_finite() {
                    return Err(Exit::Input.error("invalid LVF device covariance"));
                }
                sigma.push(value);
            }
        }
        Ok(Some(Model {
            cell,
            devices,
            nodes,
            resistors: resistors(&passive.g_lin)?,
            caps: circuit.fixed_capacitors().to_vec(),
            tolerances: circuit.newton_tolerances(),
            sigma,
            rho: self.rho.unwrap_or_default(),
        }))
    }

    pub fn grid(
        &mut self,
        s: &Spec,
        model: &Model,
        points: impl Iterator<Item = (Probe, Pair)>,
    ) -> Result<Vec<Pair>> {
        let c = model.cell;
        let points: Vec<_> = points.collect();
        let (sigmas, _) = sweep(s, c, &points, |bench, &(job, nominal)| {
            model.sensitivity(bench, job, nominal)
        })?;
        for ((job, nominal), &sigma) in points.into_iter().zip(&sigmas) {
            let name = c.name;
            let pin = c.pins[job.arc.pin];
            let mut record = format!(
                r#"{{"cell":"{name}","pin":"{pin}","mask":{},"rise":{},"slew_s":{:?},"load_f":{:?},"delay_sigma_s":{:?},"transition_sigma_s":{:?}"#,
                job.arc.mask, job.rise, job.slew, job.load, sigma[0], sigma[1]
            );
            if let Some(n) = self.samples {
                let seed = self.seed.unwrap_or(1);
                let mut counts = Counts::default();
                let result = audit_lvf_vs_mc(s, c, n, sigma, &mut counts, |bench, id| {
                    let delta = model.draw(seed, id)?;
                    model.measure(bench, job, &delta, Some(nominal[1]))
                });
                self.counts.attempted += counts.attempted;
                self.counts.valid += counts.valid;
                self.counts.failed += counts.failed;
                record.push_str(&format!(",{}", counts.json()));
                match result {
                    Ok(audit) => record.push_str(&audit),
                    Err(e) => {
                        self.points.push(record + "}");
                        return Err(Exit::Fail.error(format!(
                            "LVF {name}/{pin} mask {} {} slew {:e} s load {:e} F: {e}",
                            job.arc.mask,
                            job.edge(),
                            job.slew,
                            job.load
                        )));
                    }
                }
            }
            self.points.push(record + "}");
        }
        Ok(sigmas)
    }
}

// The passive decomposition preserves stamp order and omits ground rows
// and columns. Keep each two-terminal resistor intact: four separate
// controlled sources change the solver's contact and reduction decisions.
fn resistors(mut g: &[(usize, usize, f64)]) -> Result<Vec<(Node, Node, f64)>> {
    let mut result = Vec::new();
    while let Some((&(p, col, value), rest)) = g.split_first() {
        if p != col || !value.is_finite() || value <= 0. {
            return Err("unsupported LVF conductance stamp".into());
        }
        g = rest;
        let mut other = GROUND;
        if let Some(&(row, q, _)) = rest.first() {
            if row != q {
                if row != p || !rest.starts_with(&[(p, q, -value), (q, p, -value), (q, q, value)]) {
                    return Err("incomplete LVF resistor stamp".into());
                }
                other = Node(q);
                g = &rest[3..];
            }
        }
        result.push((Node(p), other, value.recip()));
    }
    Ok(result)
}

pub(super) struct Model<'a> {
    cell: Target<'a>,
    devices: Vec<Mos1>,
    nodes: Vec<Option<String>>,
    resistors: Vec<(Node, Node, f64)>,
    caps: Vec<(Node, Node, f64)>,
    tolerances: [f64; 3],
    sigma: Vec<f64>,
    rho: f64,
}

impl Model<'_> {
    fn stimulus(&self, b: &Bench, job: Probe) -> Result<(Vec<Source>, Window)> {
        let s = b.spec;
        let v = s.rails[0];
        let ramp = s.ramp(job.slew);
        if self.cell.sequential() && job.arc.pin == 1 {
            // Condition Q to the opposite value, change D, then clock in
            // the target bit one period later as in Capture::clock_arc.
            let ([data, Source::Pwl(mut clk)], mut w) =
                sequential::condition(b, usize::from(job.rise), !job.rise, ramp)
            else {
                return Err("missing LVF conditioning clock".into());
            };
            let period = (4. * ramp).max(s.settle * 0.5);
            w.mid = 4. * period;
            w.stop = w.mid + period + s.settle;
            w.pin = job.arc.pin;
            clk.extend(b.edge(w.mid, ramp, v, true));
            Ok((vec![data, Source::Pwl(clk)], w))
        } else {
            let mut inputs = b.static_inputs(job.arc.mask, v);
            inputs[job.arc.pin] = Source::Pwl(b.edge(ramp, ramp, v, job.input_rise()));
            Ok((inputs, Window::ramp(s, ramp, job.arc.pin)))
        }
    }

    // Each draw gets a fresh operating point, adaptive mesh and device state.
    // The node order includes private series/stack nodes of the original cell.
    fn measure(
        &self,
        b: &Bench,
        job: Probe,
        delta: &[f64],
        transition: Option<f64>,
    ) -> Result<Pair> {
        let s = b.spec;
        let v = s.rails[0];
        let mut builder = CircuitBuilder::new();
        let [relative, current, voltage] = self.tolerances;
        builder.set_newton_tolerances(relative, current, voltage)?;
        for name in &self.nodes {
            if let Some(name) = name {
                builder.node(name);
            } else {
                builder.private_node();
            }
        }
        for &(p, n, r) in &self.resistors {
            builder.resistor(p, n, r);
        }
        for &(p, n, value) in &self.caps {
            builder.capacitor(p, n, value);
        }
        if delta.len() != self.devices.len() * 2 {
            return Err("wrong LVF mismatch dimension".into());
        }
        for (m, d) in self.devices.iter().zip(delta.as_chunks::<2>().0) {
            let mut varied = m.clone();
            varied.vth += d[0];
            varied.kp *= 1. + d[1];
            if !varied.vth.is_finite() || !varied.kp.is_finite() || varied.kp <= 0. {
                return Err("invalid perturbed MOS1 threshold or beta".into());
            }
            builder.mos1(varied);
        }
        let rail = builder.existing_node("vdd").ok_or("missing LVF supply")?;
        builder.named_voltage("vrail", rail, GROUND, Source::Dc(v), Default::default())?;
        let (inputs, window) = self.stimulus(b, job)?;
        for (i, source) in inputs.into_iter().enumerate() {
            let pin = builder
                .existing_node(self.cell.pins[i])
                .ok_or("missing LVF input")?;
            builder.named_voltage(&format!("vpin{i}"), pin, GROUND, source, Default::default())?;
        }
        let y = builder
            .existing_node(self.cell.output)
            .ok_or("missing LVF output")?;
        let cap = builder.private_node();
        builder.named_voltage("vmeter", y, cap, Source::Dc(0.), Default::default())?;
        builder.capacitor(cap, GROUND, job.load);

        let circuit = builder.build()?;
        let mut sim = if let Some(transition) = transition {
            // Timing differences can be smaller than the nominal interpolation
            // error. Resolve the physical output edge with at least 32 steps.
            // Use Gear2 for every perturbation: a switched stack can have a
            // singular outgoing slope projection at a stimulus knot.
            let step = window.step.min(transition * s.derate / 32.);
            let config = Config {
                backend: Backend::Sparse,
                reduced_newton: true,
                method: Method::Gear2,
                max_step: step,
                initial_step: step / 8.,
                ..Default::default()
            };
            Simulator::new(circuit, config, vec![], true)?
        } else {
            b.simulator(circuit, window.step)?
        };
        let mut output = vec![(sim.time, sim.voltage(y))];
        while sim.time < window.stop {
            if output.len() > 2_000_000 {
                return Err("LVF transient step budget exceeded".into());
            }
            let (step, _) = sim.step(window.stop)?;
            sim.recycle_step(step);
            output.push((sim.time, sim.voltage(y)));
        }
        sim.finish_transient()?;
        if self.cell.sequential() && job.arc.pin == 1 {
            output.retain(|p| p.0 >= window.start);
            if output.is_empty()
                || !oracle::capture(&output, v, job.rise, window.mid, f64::INFINITY)
            {
                return Err("invalid LVF clock capture".into());
            }
        }
        let pair = liberty::timing(s, job, &output, window)?;
        check_timing(pair)
    }

    fn sensitivity(&self, b: &Bench, job: Probe, nominal: Pair) -> Result<Pair> {
        let mut delta = vec![0.; self.sigma.len()];
        let reference = self.measure(b, job, &delta, None)?;
        for (a, b) in reference.into_iter().zip(nominal) {
            if (a - b).abs() > 1e-18 + 1e-6 * b.abs() {
                return Err(format!(
                    "LVF zero mismatch measured {a:e} s, expected nominal {b:e} s"
                )
                .into());
            }
        }
        let mut variance = [0.; 2];
        for (i, scales) in self.sigma.as_chunks::<2>().0.iter().enumerate() {
            // Central differences in physical coordinates. The steps are
            // independent of the requested Pelgrom coefficients and MC seed.
            let mut loading = [[0.; 2]; 2];
            for (axis, h) in [0.005, 0.02].into_iter().enumerate() {
                if scales[axis] == 0. {
                    continue;
                }
                let index = 2 * i + axis;
                delta[index] = h;
                let plus = self.measure(b, job, &delta, Some(nominal[1]))?;
                delta[index] = -h;
                let minus = self.measure(b, job, &delta, Some(nominal[1]))?;
                delta[index] = 0.;
                for k in 0..2 {
                    loading[axis][k] = (plus[k] - minus[k]) / (2. * h) * scales[axis];
                }
            }
            // g^T Sigma g, summing independent 2x2 covariance blocks.
            for (k, var) in variance.iter_mut().enumerate() {
                let (a, b) = (loading[0][k], loading[1][k]);
                *var += a * a + b * b + 2. * self.rho * a * b;
            }
        }
        let sigma = variance.map(f64::sqrt);
        check_sigma(sigma)?;
        Ok(sigma)
    }

    fn draw(&self, seed: u64, id: u64) -> Result<Vec<f64>> {
        // Philox uses the sample ID, never the worker or the completion order.
        // Reuse a device realization across the cell's slew/load grid.
        let mut delta = perturbations(seed, id, &vec![1.; self.sigma.len()])?;
        let orthogonal = (1. - self.rho * self.rho).sqrt();
        for (z, scales) in delta
            .as_chunks_mut::<2>()
            .0
            .iter_mut()
            .zip(self.sigma.as_chunks::<2>().0)
        {
            z[1] = scales[1] * (self.rho * z[0] + orthogonal * z[1]);
            z[0] *= scales[0];
        }
        Ok(delta)
    }
}

fn check_timing(pair: Pair) -> Result<Pair> {
    if !pair[0].is_finite() || !pair[1].is_finite() || pair[1] <= 0. {
        return Err("invalid LVF timing measurement".into());
    }
    Ok(pair)
}

fn check_sigma(sigma: Pair) -> Result<()> {
    for value in sigma {
        let ns = (value * 1e9) as f32;
        if !ns.is_finite() || ns * 1e-9 <= 0. {
            return Err("LVF requires finite positive delay and transition sigma".into());
        }
    }
    Ok(())
}

#[derive(Default, Debug)]
struct Counts {
    attempted: usize,
    valid: usize,
    failed: usize,
}

impl Counts {
    fn json(&self) -> String {
        format!(
            r#""attempted_samples":{},"valid_samples":{},"failed_samples":{}"#,
            self.attempted, self.valid, self.failed
        )
    }
}

enum Sample {
    Valid(Pair),
    Failed(String),
    Cancelled,
}

fn audit_lvf_vs_mc(
    s: &Spec,
    cell: Target<'_>,
    n: usize,
    expected: Pair,
    counts: &mut Counts,
    measure: impl Fn(&Bench, u64) -> Result<Pair> + Sync,
) -> Result<String> {
    check_sigma(expected)?;
    if n < MIN_SAMPLES {
        return Err("insufficient LVF MC samples".into());
    }
    let stop = AtomicBool::new(false);
    let ids: Vec<_> = (0..n as u64).collect();
    let (samples, _) = sweep(s, cell, &ids, |bench, &id| {
        if stop.load(Ordering::Acquire) {
            return Ok(Sample::Cancelled);
        }
        Ok(match measure(bench, id).and_then(check_timing) {
            Ok(pair) => Sample::Valid(pair),
            Err(e) => {
                stop.store(true, Ordering::Release);
                Sample::Failed(format!("sample {id}: {e}"))
            }
        })
    })?;

    // sweep restores ID order. Account for all in-flight attempts on failure,
    // including other failed solves. Never replace, clip or retry a draw.
    let mut first_failure = None;
    let mut mean = [0.; 2];
    let mut m2 = [0.; 2];
    let mut bytes = Vec::new();
    for sample in samples {
        match sample {
            Sample::Valid(pair) => {
                counts.attempted += 1;
                counts.valid += 1;
                for k in 0..2 {
                    bytes.extend(pair[k].to_le_bytes());
                    let diff = pair[k] - mean[k];
                    mean[k] += diff / counts.valid as f64;
                    m2[k] += diff * (pair[k] - mean[k]);
                }
            }
            Sample::Failed(message) => {
                counts.attempted += 1;
                counts.failed += 1;
                first_failure.get_or_insert(message);
            }
            Sample::Cancelled => {}
        }
    }
    if counts.failed != 0 || counts.valid < MIN_SAMPLES || counts.valid != n {
        let reason = first_failure.as_deref().unwrap_or("incomplete sample set");
        return Err(format!("{reason}, {}", counts.json()).into());
    }
    let mc = m2.map(|x| (x / (counts.valid - 1) as f64).sqrt());
    check_sigma(mc)?;
    let relative = [0, 1].map(|k| (expected[k] - mc[k]).abs() / mc[k]);
    for (k, name) in ["delay", "transition"].into_iter().enumerate() {
        if !relative[k].is_finite() || relative[k] > MAX_RELATIVE_ERROR {
            return Err(format!(
                "{name} sigma relative error {:.6} exceeds 10% (LVF {:e} s, MC {:e} s)",
                relative[k], expected[k], mc[k]
            )
            .into());
        }
    }
    Ok(format!(
        r#","mc_delay_sigma_s":{:?},"mc_transition_sigma_s":{:?},"relative_error":{relative:?},"sample_digest":"{}""#,
        mc[0],
        mc[1],
        hex(&sha256_bytes(&bytes))
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn lvf_area_scaling_and_local_gaussian_covariance() -> Result<()> {
        let s = Spec::parse(r#"cell = "NAND2""#, Path::new("nand.toml"), false)?;
        let run = Run {
            enabled: true,
            rho: Some(-0.6),
            ..Default::default()
        };
        let model = run.model(&s, s.cells[0].into())?.unwrap();
        // The series pair is twice as wide as the parallel pair.
        for (i, area) in [0.2_f64, 0.2, 0.1, 0.1].into_iter().enumerate() {
            assert!((model.sigma[2 * i] * area.sqrt() - 0.003).abs() < 1e-16);
            assert!((model.sigma[2 * i + 1] * area.sqrt() - 0.01).abs() < 1e-16);
        }
        let mut moments = [0.; 4];
        for id in 0..10_000 {
            let d = model.draw(1, id)?;
            let [vt, beta, sibling] = [0, 1, 2].map(|i| d[i] / model.sigma[i]);
            for (sum, term) in
                moments
                    .iter_mut()
                    .zip([vt * vt, beta * beta, vt * beta, vt * sibling])
            {
                *sum += term;
            }
        }
        for (sum, target) in moments.into_iter().zip([1., 1., -0.6, 0.]) {
            assert!((sum / 10_000. - target).abs() < 0.05);
        }
        Ok(())
    }

    #[test]
    fn lvf_stops_on_nonconvergence_even_after_the_minimum() -> Result<()> {
        let s = Spec::parse("", Path::new("inv.toml"), false)?;
        let mut counts = Counts::default();
        let err = audit_lvf_vs_mc(
            &s,
            s.cells[0].into(),
            1_002,
            [1e-12; 2],
            &mut counts,
            |_, id| match id {
                1_000 => Err("injected non-convergence".into()),
                1_001 => panic!("a failed sample must not be replaced"),
                _ => Ok([if id % 2 == 0 { 1e-12 } else { 3e-12 }; 2]),
            },
        )
        .unwrap_err();
        assert!(err
            .to_string()
            .contains("sample 1000: injected non-convergence"));
        assert_eq!(
            (counts.attempted, counts.valid, counts.failed),
            (1_001, 1_000, 1)
        );
        Ok(())
    }

    #[test]
    fn lvf_checks_each_sigma_and_rejects_bad_samples() -> Result<()> {
        let s = Spec::parse("", Path::new("inv.toml"), false)?;
        let c = s.cells[0].into();
        for k in 0..2 {
            for bad in [0., -1., f64::NAN, f64::INFINITY, f64::MAX] {
                let mut pair = [1e-12; 2];
                pair[k] = bad;
                assert!(check_sigma(pair).is_err());
            }
            let mut expected = [1e-12; 2];
            expected[k] *= 1.11;
            let mut counts = Counts::default();
            let err = audit_lvf_vs_mc(&s, c, 1_000, expected, &mut counts, |_, id| {
                Ok([if id % 2 == 0 { 1e-12 } else { 3e-12 }; 2])
            })
            .unwrap_err();
            assert!(err
                .to_string()
                .contains(["delay sigma", "transition sigma"][k]));
            assert_eq!(counts.valid, 1_000);
            let mut counts = Counts::default();
            let err = audit_lvf_vs_mc(&s, c, 1_000, expected, &mut counts, |_, _| {
                let mut pair = [1e-12; 2];
                pair[k] = f64::NAN;
                Ok(pair)
            })
            .unwrap_err();
            assert!(err.to_string().contains("invalid LVF timing measurement"));
            assert_eq!((counts.attempted, counts.valid, counts.failed), (1, 0, 1));
        }
        Ok(())
    }
}
