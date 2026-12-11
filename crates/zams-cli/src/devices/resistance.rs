//! Physical resistance is a property of a solution, independent of the
//! intermediate voltages visited by Newton and source stepping.
use super::{BehaviorKind, Expr, Extra, LocatedExtra};
use crate::Result;
use std::collections::BTreeSet;
use zams_solve::{linear::Backend, Circuit, HarmonicBalance, Node, GROUND};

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

pub(crate) struct Resistances {
    laws: Vec<BoundResistance>,
    inputs: BTreeSet<Node>,
}

impl Resistances {
    pub fn bind(extra: &[LocatedExtra], circuit: &Circuit) -> Result<Self> {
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
                kind: BehaviorKind::Resistance { kelvin },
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
                kelvin: *kelvin,
            });
        }
        Ok(Self {
            laws: checks,
            inputs,
        })
    }

    pub fn into_laws(self) -> Vec<BoundResistance> {
        self.laws
    }

    pub fn is_empty(&self) -> bool {
        self.laws.is_empty()
    }

    pub fn check(&self, time: f64, state: &[f64]) -> Result<()> {
        for law in &self.laws {
            positive(&law.name, law.expr.eval(state, time, usize::MAX).0)
                .map_err(|e| format!("{e} at t={time:e}"))?;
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
        let x = circuit
            .operating_point_at(time, guess, source, &Backend::Auto)
            .map_err(|e| self.dc_failure(e, circuit, time, guess, source.is_none()))?;
        self.check(time, &x)?;
        Ok(x)
    }

    pub fn sweep_result<T>(&self, result: zams_solve::Result<T>, circuit: &Circuit) -> Result<T> {
        result.map_err(|e| self.dc_failure(e, circuit, 0., None, false))
    }

    /// Some small-signal APIs solve the DC bias internally.
    pub fn check_implicit_dc(&self, circuit: &Circuit) -> Result<()> {
        if !self.laws.is_empty() {
            self.operating_point(&mut circuit.worker_clone()?, 0., None, None)?;
        }
        Ok(())
    }

    pub fn check_endpoint(
        &self,
        sim: &zams_solve::Simulator,
        step: &zams_solve::DenseStep,
    ) -> Result<()> {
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

    pub fn check_hb(&self, hb: &HarmonicBalance) -> Result<()> {
        if self.laws.is_empty() {
            return Ok(());
        }
        // Include the oversampled verification grid used for the accepted HB orbit.
        let samples = (16 * hb.fft_size).max(1024);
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

// Evaluate one full-source Newton prediction for a failed nominal solve.
fn dc_predictor(circuit: &Circuit, time: f64, x: &[f64]) -> zams_solve::Result<Vec<f64>> {
    let residual = circuit.dc_residual(time, x)?;
    let (jacobian, _) = circuit.jacobians(time, x)?;
    let (delta, _) = zams_solve::linear::solve(&jacobian, &residual, &Backend::Sparse)?;
    Ok(x.iter().zip(delta).map(|(v, d)| v - d).collect())
}
