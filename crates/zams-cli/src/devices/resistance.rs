//! Physical resistance is a property of a solution, independent of the
//! intermediate voltages visited by Newton and source stepping.
use super::{BehaviorKind, Expr, Extra, LocatedExtra};
use crate::{
    expr::{
        knots::{crossings, sort_unique, thresholds},
        Bounds,
    },
    Result,
};
use std::collections::BTreeSet;
use zams_solve::{
    adjoint::AdjointTape, linear::Backend, Circuit, HarmonicBalance, Node, Quadratic, Simulator,
    GROUND,
};

pub(super) fn positive(name: &str, r: f64) -> zams_solve::Result<()> {
    if r.is_finite() && r > 0. {
        Ok(())
    } else {
        Err(zams_api::AmsError::ProtocolViolation(format!(
            "{name}: behavioral resistance must be finite and positive, got {r}"
        )))
    }
}

pub(super) fn white_density(name: &str, kelvin: f64, r: f64) -> zams_solve::Result<f64> {
    positive(name, r)?;
    Ok(4. * 1.380649e-23 * kelvin / r)
}

pub(crate) struct BoundResistance {
    pub name: String,
    pub pins: [Node; 2],
    expr: Expr,
    kelvin: f64,
}

impl BoundResistance {
    pub fn white_density(&self, time: f64, state: &[f64]) -> zams_solve::Result<f64> {
        white_density(
            &self.name,
            self.kelvin,
            self.expr.eval(state, time, usize::MAX).0,
        )
    }
}

pub struct Resistances {
    laws: Vec<BoundResistance>,
    inputs: BTreeSet<Node>,
}

impl Resistances {
    pub(crate) fn bind(extra: &[LocatedExtra], circuit: &Circuit) -> Result<Self> {
        let mut checks = Vec::new();
        let mut inputs = BTreeSet::new();
        let mut input = |node: Node| {
            if node == GROUND {
                Expr::Number(0.)
            } else {
                inputs.insert(node);
                Expr::Input(node.0)
            }
        };
        let voltage = |n: &str| {
            circuit
                .node(n)
                .ok_or_else(|| format!("unknown resistor control node {n}"))
        };
        for (device, _) in extra {
            let Extra::Behavior {
                name,
                expr,
                p,
                n,
                kind: BehaviorKind::Resistance { kelvin, noise },
                ..
            } = device
            else {
                continue;
            };
            let mut expr = expr.clone();
            expr.bind(&mut |e| match e {
                Expr::Voltage(p, n) => Ok(Expr::Op(
                    "-".into(),
                    Box::new(input(voltage(p)?)),
                    Box::new(input(voltage(n)?)),
                )),
                Expr::Current(n) => circuit
                    .branch(n)
                    .map(&mut input)
                    .ok_or_else(|| format!("unknown resistor control branch {n}").into()),
                _ => Err("unresolved resistor expression".into()),
            })?;
            checks.push(BoundResistance {
                name: name.clone(),
                pins: [voltage(p)?, voltage(n)?],
                expr,
                kelvin: if noise.is_some_and(|m| !m.enabled) {
                    0.
                } else {
                    *kelvin
                },
            });
        }
        Ok(Self {
            laws: checks,
            inputs,
        })
    }

    pub(crate) fn into_laws(self) -> Vec<BoundResistance> {
        self.laws
    }

    pub fn is_empty(&self) -> bool {
        self.laws.is_empty()
    }

    pub fn check(&self, time: f64, state: &[f64]) -> Result<()> {
        for law in &self.laws {
            positive(&law.name, law.expr.eval(state, time, usize::MAX).0)
                .map_err(|e| zams_api::AmsError::ProtocolViolation(format!("{e} at t={time:e}")))?;
        }
        Ok(())
    }

    // Cover every sampled phase and the chords between resolved cycles.
    // A skip's endpoint agreement alone cannot establish positive R.
    pub fn check_envelope(
        &self,
        envelope: &zams_solve::envelope::Envelope,
        period: f64,
    ) -> Result<()> {
        for law in &self.laws {
            for (i, end) in envelope.strobes.iter().enumerate() {
                let start = &envelope.strobes[i.saturating_sub(1)];
                let input = |j: usize| {
                    let (a, b) = start.range[j];
                    let (c, d) = end.range[j];
                    Bounds::new(a.min(c), b.max(d))
                };
                let time =
                    Bounds::new(start.cycle as f64 * period, (end.cycle + 1) as f64 * period);
                if !law.expr.bounds(&input, time).is_some_and(|r| r.lo > 0.) {
                    return Err(format!(
                        "{}: cannot certify finite positive behavioral resistance over clock cycles {} through {}",
                        law.name, start.cycle, end.cycle
                    ).into());
                }
            }
        }
        Ok(())
    }

    /// Validate only the portion of the DAE polynomial that the host committed.
    /// Source corners are step endpoints. At a jump, check both limiting states.
    pub fn check_segment(&self, segment: &zams_solve::CommittedSegment<'_>) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }
        self.check_polynomial(
            segment.step,
            segment.fraction(segment.start),
            segment.fraction(segment.end),
        )?;
        if let Some(settled) = segment.right_limit {
            self.check(segment.step.end, settled)?;
        }
        Ok(())
    }

    fn check_polynomial(&self, step: &zams_solve::DenseStep, lo: f64, hi: f64) -> Result<()> {
        let dim = self.inputs.last().map_or(0, |n| n.0 + 1);
        let mut state = vec![0.; dim];
        let mut polys = vec![
            Quadratic {
                a: 0.,
                b: 0.,
                c: 0.
            };
            dim
        ];
        let mut grid = vec![lo, hi];
        for &Node(i) in &self.inputs {
            let q = Quadratic::through(step.first[i], step.stage[i], step.last[i], step.middle);
            polys[i] = q;
            let vertex = -0.5 * q.b / q.a;
            if lo < vertex && vertex < hi {
                grid.push(vertex);
            }
        }
        if lo < step.middle && step.middle < hi {
            grid.push(step.middle);
        }
        grid.extend((1..14).map(|i| lo + (hi - lo) * i as f64 / 14.));
        sort_unique(&mut grid);
        let mut sample = |e: &Expr, u| {
            for &node in &self.inputs {
                state[node.0] = step.node_at(node, u);
            }
            e.eval_path(&state, step.time_at(u), step.end - step.start, &|i| {
                2. * polys[i].a * u + polys[i].b
            })
        };
        for law in &self.laws {
            let checked = |u, r| -> Result<()> {
                positive(&law.name, r).map_err(|e| format!("{e} at t={:e}", step.time_at(u)).into())
            };
            let certified = |a, b| {
                let u = Bounds::new(a, b);
                let input = |i: usize| {
                    let q = polys[i];
                    // Enclose the actual Horner evaluation and the three
                    // stored states returned verbatim by DenseStep::node_at.
                    let mut v = Bounds::point(q.a)
                        .mul(u)
                        .add(Bounds::point(q.b))
                        .mul(u)
                        .add(Bounds::point(q.c));
                    for (at, y) in [
                        (0., step.first[i]),
                        (step.middle, step.stage[i]),
                        (1., step.last[i]),
                    ] {
                        if a <= at && at <= b {
                            v = v.union(Bounds::point(y));
                        }
                    }
                    v
                };
                law.expr
                    .bounds(&input, Bounds::new(step.time_at(a), step.time_at(b)))
                    .is_some_and(|r| r.lo > 0.)
            };
            if certified(lo, hi) {
                continue;
            }
            // Prefer the physical endpoint diagnostic at an invalid source corner.
            for u in [lo, hi] {
                checked(u, sample(&law.expr, u).0)?;
            }
            let mut cuts = grid.clone();
            let mut guards = vec![];
            thresholds(&law.expr, &mut guards, &mut vec![]);
            for guard in guards {
                let mut extrema = grid.clone();
                crossings(&grid, |u| sample(&guard, u).1, &mut extrema);
                sort_unique(&mut extrema);
                cuts.extend_from_slice(&extrema);
                crossings(&extrema, |u| sample(&guard, u).0, &mut cuts);
            }
            sort_unique(&mut cuts);
            let mut probes = cuts.clone();
            probes.extend(cuts.windows(2).map(|w| 0.5 * (w[0] + w[1])));
            sort_unique(&mut probes);
            crossings(&probes, |u| sample(&law.expr, u).1, &mut cuts);
            let mut evaluate = |u| -> Result<f64> {
                let r = sample(&law.expr, u).0;
                checked(u, r)?;
                Ok(r)
            };
            let values = probes
                .iter()
                .copied()
                .map(&mut evaluate)
                .collect::<Result<Vec<_>>>()?;
            for (u, r) in probes.windows(3).zip(values.windows(3)) {
                if r[1] <= r[0] && r[1] <= r[2] && (r[1] < r[0] || r[1] < r[2]) {
                    refine_valley(u[0], u[2], &mut evaluate)?;
                }
            }
            sort_unique(&mut cuts);
            for &u in &cuts {
                evaluate(u)?;
            }
            let mut pending: Vec<_> = cuts.windows(2).map(|w| (w[0], w[1])).collect();
            let mut budget = 4096usize;
            while let Some((a, b)) = pending.pop() {
                if certified(a, b) {
                    continue;
                }
                let mid = a + (b - a) * 0.5;
                evaluate(mid)?;
                if budget == 0 || mid == a || mid == b {
                    return Err(format!(
                        "{}: behavioral resistance positivity unresolved at t={:e}",
                        law.name,
                        step.time_at(mid)
                    )
                    .into());
                }
                budget -= 1;
                pending.extend([(mid, b), (a, mid)]);
            }
        }
        Ok(())
    }

    fn dc_failure(
        &self,
        cause: zams_api::AmsError,
        circuit: &Circuit,
        time: f64,
        guess: Option<&[f64]>,
        nominal: bool,
    ) -> Box<dyn std::error::Error> {
        if self.is_empty() {
            return cause.into();
        }
        let initial;
        let seed = match guess {
            Some(x) => x,
            None => {
                initial = circuit.initial();
                &initial
            }
        };
        if let Err(detail) = self.check(time, seed) {
            return format!("{cause}; at DC starting guess: {detail}").into();
        }
        // A gate can reach its supply in the first Newton update, making
        // the next tangent singular. Only the nominal residual is available
        // here, so use this prediction only for an unswept, unclamped solve.
        if nominal {
            let trial = circuit
                .worker_clone()
                .and_then(|worker| dc_predictor(&worker, time, seed));
            if let Some(detail) = trial.ok().and_then(|x| self.check(time, &x).err()) {
                return format!("{cause}; at linearized DC bias: {detail}").into();
            }
        }
        cause.into()
    }

    pub fn start(
        &self,
        circuit: Circuit,
        config: zams_solve::Config,
        guards: Vec<zams_solve::SsE2l>,
    ) -> Result<zams_solve::Simulator> {
        let diagnostics = (!self.is_empty()).then(|| circuit.clone());
        let sim = zams_solve::Simulator::new(circuit, config, guards, true).map_err(|e| {
            match &diagnostics {
                Some(c) => self.dc_failure(e, c, 0., None, false),
                None => e.into(),
            }
        })?;
        self.check(sim.time, &sim.x)?;
        Ok(sim)
    }

    pub fn operating_point(
        &self,
        circuit: &mut Circuit,
        time: f64,
        guess: Option<&[f64]>,
        source: Option<(&str, f64)>,
    ) -> Result<Vec<f64>> {
        self.operating_point_with_prev_bias(circuit, time, guess, source, None)
    }

    pub fn operating_point_with_prev_bias(
        &self,
        circuit: &mut Circuit,
        time: f64,
        guess: Option<&[f64]>,
        source: Option<(&str, f64)>,
        prev_bias: Option<f64>,
    ) -> Result<Vec<f64>> {
        let x = circuit
            .operating_point_at_with_prev_bias(time, guess, source, prev_bias, &Backend::Auto)
            .map_err(|e| self.dc_failure(e, circuit, time, guess, source.is_none()))?;
        self.check(time, &x)?;
        Ok(x)
    }

    pub fn sweep_result<T>(&self, result: zams_solve::Result<T>, circuit: &Circuit) -> Result<T> {
        result.map_err(|e| self.dc_failure(e, circuit, 0., None, false))
    }

    // Use the same bias law as the small-signal sweep for device outputs
    // and for validation of state-dependent resistances.
    pub fn implicit_bias(&self, circuit: &Circuit) -> Result<Vec<f64>> {
        let mut worker = circuit.worker_clone()?;
        if circuit.charge_closure_note().is_some() {
            let x = worker
                .ac_bias(&Backend::Auto)
                .map_err(crate::outcome::execution)?;
            self.check(0., &x)?;
            Ok(x)
        } else {
            self.operating_point(&mut worker, 0., None, None)
                .map_err(crate::outcome::execution)
        }
    }

    /// Some small-signal APIs solve the DC bias internally.
    pub fn check_implicit_dc(&self, circuit: &Circuit) -> Result<()> {
        if !self.laws.is_empty() {
            self.implicit_bias(circuit)?;
        }
        Ok(())
    }

    pub fn check_endpoint(
        &self,
        sim: &zams_solve::Simulator,
        step: &zams_solve::DenseStep,
    ) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }
        // TR-BDF2 accepts two solved states. A dense midpoint for Gear,
        // SPICE trap or fixed Euler can instead be an interpolated value.
        if step.method == zams_solve::Method::TrBdf2 && step.middle > 0. && step.middle < 1. {
            self.check(step.time_at(step.middle), &step.stage)?;
        }
        // A zero-time switch landing can have distinct left and right states.
        if !std::sync::Arc::ptr_eq(&step.last, &sim.x) {
            self.check(step.end, &step.last)?;
        }
        self.check(sim.time, &sim.x)
    }

    pub fn check_orbit<'a>(&self, samples: impl Iterator<Item = (f64, &'a [f64])>) -> Result<()> {
        if !self.laws.is_empty() {
            for (time, state) in samples {
                self.check(time, state)?;
            }
        }
        Ok(())
    }

    pub fn record(&self, sim: &mut Simulator, stop: f64) -> Result<AdjointTape> {
        let tape = match AdjointTape::record(sim, stop) {
            Ok(tape) => tape,
            Err(error) => {
                // A switch can end recording after the forward step has
                // landed. Diagnose an invalid resistance at that solution
                // before reporting that the adjoint interval is not smooth.
                self.check(sim.time, &sim.x)
                    .map_err(crate::outcome::execution)?;
                return Err(crate::outcome::execution(error));
            }
        };
        self.check_orbit(tape.samples())
            .map_err(crate::outcome::execution)?;
        Ok(tape)
    }

    // Bounded-memory adjoints discard the forward samples. Validate the
    // same trajectory from the startup snapshot before handing it over.
    pub fn check_implicit_tran(&self, sim: &mut Simulator, stop: f64) -> Result<()> {
        if !self.is_empty() {
            let start = sim.snapshot()?;
            self.advance(sim, stop).map_err(crate::outcome::execution)?;
            sim.restore(&start)?;
        }
        Ok(())
    }

    pub fn advance(&self, sim: &mut zams_solve::Simulator, end: f64) -> Result<()> {
        if self.laws.is_empty() || !end.is_finite() || end < sim.time {
            sim.advance(end)?;
            return Ok(());
        }
        self.check(sim.time, &sim.x)?;
        while sim.time < end {
            let (step, _) = sim.step(end)?;
            self.check_endpoint(sim, &step)?;
        }
        Ok(())
    }

    // Cosim can have speculative states beyond the sealed time. Read only
    // the accepted boundary values for nodes that actually control a resistor.
    pub fn check_sample(&self, time: f64, mut read: impl FnMut(Node) -> Result<f64>) -> Result<()> {
        let dim = self.inputs.last().map_or(0, |n| n.0 + 1);
        let mut state = vec![0.; dim];
        for &n in &self.inputs {
            state[n.0] = read(n)?;
        }
        self.check(time, &state)
    }

    pub fn check_qp(&self, hb: &zams_solve::QpHarmonicBalance) -> Result<()> {
        if self.laws.is_empty() {
            return Ok(());
        }
        // Match both phase grids in zams_solve::hb::qp, including the
        // independent sub-cell rotation applied by QpSystem::verify.
        for ([n1, n2], [offset1, offset2]) in [
            (hb.fft_size, [0., 0.]),
            (
                hb.fft_size.map(|n| 2 * n + 1),
                [std::f64::consts::FRAC_1_SQRT_2, 1. / 3_f64.sqrt()],
            ),
        ] {
            for i in 0..n1 {
                let phase1 = (i as f64 + offset1) / n1 as f64;
                for j in 0..n2 {
                    let phase2 = (j as f64 + offset2) / n2 as f64;
                    self.check_sample(0., |node| {
                        let mut value = hb.harmonics[0][node.0].re;
                        for (&(a, b), block) in hb.indices[1..].iter().zip(&hb.harmonics[1..]) {
                            let phase = f64::from(a) * phase1 + f64::from(b) * phase2;
                            let (s, c) = (std::f64::consts::TAU * phase).sin_cos();
                            let z = block[node.0];
                            value += 2. * (z.re * c - z.im * s);
                        }
                        Ok(value)
                    })?;
                }
            }
        }
        Ok(())
    }

    pub fn check_auto_hb(&self, hb: &HarmonicBalance) -> Result<()> {
        self.check_hb(hb)?;
        self.check_hb_grid(hb, 2 * hb.fft_size + 1)
    }

    pub fn check_hb(&self, hb: &HarmonicBalance) -> Result<()> {
        self.check_hb_grid(hb, (16 * hb.fft_size).max(1024))
    }

    fn check_hb_grid(&self, hb: &HarmonicBalance, samples: usize) -> Result<()> {
        if self.laws.is_empty() {
            return Ok(());
        }
        for i in 0..samples {
            let phase = i as f64 / samples as f64;
            self.check_sample(phase / hb.frequency_hz, |node| {
                let mut value = hb.harmonics[0][node.0].re;
                for (h, block) in hb.harmonics.iter().enumerate().skip(1) {
                    let (s, c) = (std::f64::consts::TAU * h as f64 * phase).sin_cos();
                    let z = block[node.0];
                    value += 2. * (z.re * c - z.im * s);
                }
                Ok(value)
            })?;
        }
        Ok(())
    }
}

fn refine_valley(
    mut a: f64,
    mut b: f64,
    evaluate: &mut impl FnMut(f64) -> Result<f64>,
) -> Result<()> {
    const RATIO: f64 = 0.6180339887498949;
    let mut x = b - RATIO * (b - a);
    let mut y = a + RATIO * (b - a);
    let (mut rx, mut ry) = (evaluate(x)?, evaluate(y)?);
    for _ in 0..32 {
        if rx <= ry {
            (b, y, ry) = (y, x, rx);
            x = b - RATIO * (b - a);
            rx = evaluate(x)?;
        } else {
            (a, x, rx) = (x, y, ry);
            y = a + RATIO * (b - a);
            ry = evaluate(y)?;
        }
    }
    Ok(())
}

// Evaluate one full-source Newton prediction for a failed nominal solve.
fn dc_predictor(circuit: &Circuit, time: f64, x: &[f64]) -> zams_solve::Result<Vec<f64>> {
    let residual = circuit.dc_residual(time, x)?;
    let (jacobian, _) = circuit.jacobians(time, x)?;
    let (delta, _) = zams_solve::linear::solve(&jacobian, &residual, &Backend::Sparse)?;
    Ok(x.iter().zip(delta).map(|(v, d)| v - d).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dense_cubic_and_quartic_resistance_pockets() {
        for (law, middle, safe_end) in [
            ("1+32*v(x)*(v(x)-0.5)*(v(x)-1)", 0.5, 0.2),
            ("(v(x)-0.09)^2-1e-3", 0.25, 0.2),
            ("if(v(x)>0.60 && v(x)<0.61,-1,1)", 0.5, 0.2),
            ("-20+120000*(v(x)-3/28)^2*((v(x)-1)^2+0.001)", 0.5, 0.05),
            // An isolated zero-width violation can lack a floating-point witness.
            ("if(v(x)*v(x)==0.5,-1,1)", 0.5, 0.2),
        ] {
            let mut expr = Expr::parse(law).unwrap();
            expr.bind(&mut |_| Ok(Expr::Input(0))).unwrap();
            let checks = Resistances {
                inputs: [Node(0)].into(),
                laws: vec![BoundResistance {
                    name: "rbad".into(),
                    pins: [Node(0), GROUND],
                    expr,
                    kelvin: 300.,
                }],
            };
            let step = zams_solve::DenseStep {
                start: 0.,
                end: 1.,
                middle: 0.5,
                first: [0.].into(),
                stage: vec![middle],
                last: [1.].into(),
                method: zams_solve::Method::Trapezoidal,
            };
            checks.check_polynomial(&step, 0., safe_end).unwrap();
            let error = checks.check_polynomial(&step, 0., 1.).unwrap_err();
            assert!(
                error.to_string().contains("rbad: behavioral resistance"),
                "{error}"
            );
        }
    }

    #[test]
    fn autonomous_hb_checks_resistance_at_odd_verification_phases() {
        let orbit = HarmonicBalance {
            frequency_hz: 1.,
            harmonics: vec![
                vec![zams_solve::Complex64::default()],
                vec![zams_solve::Complex64::new(0.5, 0.)],
            ],
            fft_size: 16,
        };
        // v(x) = cos(2*pi*phase). A narrow negative interval around
        // phase 1/33 falls strictly between samples of the dense radix-two grid.
        let center = (std::f64::consts::TAU / 33.).cos();
        let mut expr = Expr::parse(&format!("(v(x)-{center})^2-1e-16")).unwrap();
        expr.bind(&mut |_| Ok(Expr::Input(0))).unwrap();
        let checks = Resistances {
            inputs: [Node(0)].into(),
            laws: vec![BoundResistance {
                name: "rtest".into(),
                pins: [Node(0), GROUND],
                expr,
                kelvin: 300.,
            }],
        };
        checks.check_hb(&orbit).unwrap();
        let err = checks.check_auto_hb(&orbit).unwrap_err().to_string();
        assert!(
            err.contains("rtest: behavioral resistance must be finite and positive"),
            "{err}"
        );
    }
}
