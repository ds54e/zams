//! Forced linear response of the two closed event meshes.
use super::*;
use crate::{adjoint::Tone, Circuit, Complex64 as Z, Source, StabilityPoint, GROUND};
use std::f64::consts::TAU;

pub(super) const DENSE_PAC_LIMIT: usize = 32;

pub struct EventPacPoint {
    pub sideband: Z,
    pub strobe: Z,
    /// Absolute change of the complex sideband upon mesh refinement.
    pub error_estimate: f64,
}

pub struct EventPstbReport {
    pub points: Vec<StabilityPoint>,
    pub error_estimates: Vec<f64>,
}

struct Mesh<'a> {
    map: Monodromy,
    matrix: Option<Vec<Vec<Z>>>,
    circuit: &'a Circuit,
    start: f64,
    period: f64,
    steps: usize,
    max_h: f64,
}

impl<'a> Mesh<'a> {
    fn new(orbit: &'a PeriodicOrbit) -> Result<Self> {
        let start = orbit.samples().next().unwrap().0;
        let mut last = start;
        let mut max_h: f64 = 0.;
        for (t, _) in orbit.samples() {
            max_h = max_h.max(t - last);
            last = t;
        }
        let map = orbit.monodromy(Boundary::Periodic)?;
        // For small maps one restart can cost more than a full projection.
        // Use the same coordinate columns as the Floquet test so cancellation
        // in stiff tangent stages cannot change the operator between products.
        let matrix = (map.dimension() <= DENSE_PAC_LIMIT)
            .then(|| map.event_matrix())
            .transpose()?;
        Ok(Self {
            map,
            matrix,
            circuit: orbit.tape.initial_circuit(),
            start,
            period: orbit.period,
            steps: orbit.tape.step_count(),
            max_h,
        })
    }

    fn apply(&self, x: &[f64]) -> Result<Vec<f64>> {
        let Some(matrix) = &self.matrix else {
            return self.map.apply(x);
        };
        Ok(matrix
            .iter()
            .map(|row| row.iter().zip(x).map(|(a, b)| a.re * b).sum())
            .collect())
    }

    fn read(&self, hz: f64, rhs: &[Z], nodes: &[Node], k: i32) -> Result<Vec<PacPoint>> {
        let n = self.map.dimension();
        let out = hz + f64::from(k) / self.period;
        if !hz.is_finite()
            || !out.is_finite()
            || rhs.len() != n
            || rhs.iter().any(|a| !a.is_finite())
            || nodes.iter().any(|&p| p != GROUND && p.0 >= n)
            || hz.abs().max(out.abs()) * self.max_h >= 0.5
        {
            return Err(error(
                "invalid event PAC drive, readout or frequency outside mesh Nyquist limit",
            )
            .into());
        }
        let mut drive = vec![Z::default(); n];
        for (i, &v) in rhs.iter().enumerate() {
            let row = self.circuit.residual_row(Node(i));
            if row != GROUND {
                drive[row.0] += v;
            }
        }
        let mut tone = Tone {
            start: self.start,
            hz,
            omega: TAU * out,
            imaginary: false,
            drive: &drive,
            nodes: &[],
            integrals: vec![],
        };
        let zero = vec![0.; n];
        let mut direct = self.map.propagate(&zero, Some(&mut tone))?.0;
        tone.imaginary = true;
        direct.extend(self.map.propagate(&zero, Some(&mut tone))?.0);
        let (s, c) = (TAU * hz * self.period).sin_cos();
        let z = Z::new(c, s);
        // Remove the algebraic b/z before solving for the carried response.
        let (re, im) = direct.split_at_mut(n);
        for (a, b) in re.iter_mut().zip(im.iter_mut()) {
            let x = Z::new(*a, *b) / z;
            *a = x.re;
            *b = x.im;
        }
        let [_, amp, volt] = self.circuit.newton_tolerances();
        let branch = (amp / volt).sqrt().clamp(1e-6, 1e6);
        let scale: Vec<_> = (0..n)
            .map(|i| {
                if self.circuit.source_branch(i) {
                    branch
                } else {
                    1.
                }
            })
            .collect();
        let mut carried = self.apply(re)?;
        carried.extend(self.apply(im)?);
        for (v, d) in carried.iter_mut().zip(scale.iter().cycle()) {
            *v /= d;
        }
        let delta = gmres(
            &carried,
            8. * f64::EPSILON * self.steps as f64,
            1e-12,
            |v, y| {
                for (part, step) in y.chunks_mut(n).enumerate() {
                    for ((a, b), d) in step.iter_mut().zip(&v[part * n..]).zip(&scale) {
                        *a = b * d;
                    }
                    let Ok(m) = self.apply(step) else {
                        step.fill(f64::NAN);
                        return;
                    };
                    for i in 0..n {
                        let zv = z * Z::new(v[i], v[i + n]);
                        step[i] = if part == 0 { zv.re } else { zv.im } - m[i] / scale[i];
                    }
                }
            },
        )?;
        for ((x, y), d) in direct.iter_mut().zip(delta).zip(scale.iter().cycle()) {
            *x += y * d;
        }
        tone.nodes = nodes;
        tone.integrals = vec![Z::default(); nodes.len()];
        for (part, x) in direct.chunks(n).enumerate() {
            tone.imaginary = part == 1;
            self.map.propagate(x, Some(&mut tone))?;
        }
        nodes
            .iter()
            .zip(tone.integrals)
            .map(|(&p, integral)| {
                let strobe = Z::new(
                    crate::voltage(&direct[..n], p),
                    crate::voltage(&direct[n..], p),
                );
                let sideband = integral * (1. / self.period);
                if !sideband.is_finite() || !strobe.is_finite() {
                    return Err(error("nonfinite event PAC readout").into());
                }
                Ok(PacPoint { strobe, sideband })
            })
            .collect()
    }

    fn pac(&self, hz: f64, rhs: &[Z], (p, n): (Node, Node), sideband: i32) -> Result<PacPoint> {
        let v = self.read(hz, rhs, &[p, n], sideband)?;
        Ok(PacPoint {
            strobe: v[0].strobe - v[1].strobe,
            sideband: v[0].sideband - v[1].sideband,
        })
    }

    fn ratio(&self, hz: f64, probe: &str) -> Result<Z> {
        let (branch, p, n, source) = self.circuit.stability_probe(probe)?;
        if !matches!(source,Source::Dc(v) if *v==0.) {
            return Err(error("PSTB requires a DC zero-volt probe").into());
        }
        let mut rhs = vec![Z::default(); self.map.dimension()];
        let one = Z::new(1., 0.);
        rhs[branch.0] = one;
        let v = self.read(hz, &rhs, &[p, n, branch], 0)?;
        let voltage = [0, 1, 2].map(|i| v[i].sideband);
        rhs.fill(Z::default());
        let at_p = voltage[0].abs() >= voltage[1].abs();
        let node = if at_p { p } else { n };
        rhs[node.0] = one;
        let current = self.read(hz, &rhs, &[node, branch], 0)?;
        let ib = current[1].sideband;
        let (ip, ineg) = if at_p { (ib, ib - one) } else { (ib + one, ib) };
        let ratio = StabilityPoint::tian_ratio(voltage, [ip, ineg, current[0].sideband]);
        if !ratio.is_finite() {
            return Err(error("undefined event PSTB return ratio").into());
        }
        Ok(ratio)
    }
}

impl PeriodicOrbit {
    pub(super) fn projected_pac(
        &self,
        hz: f64,
        rhs: &[Z],
        probe: (Node, Node),
        sideband: i32,
    ) -> Result<PacPoint> {
        Mesh::new(self)?.pac(hz, rhs, probe, sideband)
    }
}

impl EventOrbit {
    fn meshes(&self) -> Result<[Mesh<'_>; 2]> {
        if !self.forced {
            return Err(error("event PAC requires a forced orbit").into());
        }
        Ok([Mesh::new(&self.coarse)?, Mesh::new(&self.refined)?])
    }
    pub fn pac(
        &self,
        hz: f64,
        rhs: &[Z],
        probe: impl Into<(Node, Node)>,
        sideband: i32,
    ) -> Result<EventPacPoint> {
        let probe = probe.into();
        let [a, b] = self.meshes()?;
        let coarse = a.pac(hz, rhs, probe, sideband)?;
        let fine = b.pac(hz, rhs, probe, sideband)?;
        Ok(EventPacPoint {
            strobe: fine.strobe,
            sideband: fine.sideband,
            error_estimate: (fine.sideband - coarse.sideband).abs(),
        })
    }

    pub fn pstb(&self, frequencies: &[f64], probe: &str) -> Result<EventPstbReport> {
        self.pstb_with_workers(frequencies, probe, 1)
    }
    pub fn pstb_with_workers(
        &self,
        frequencies: &[f64],
        probe: &str,
        workers: usize,
    ) -> Result<EventPstbReport> {
        if !(1..=20).contains(&workers) || frequencies.iter().any(|&f| !f.is_finite() || f < 0.) {
            return Err(error("invalid event PSTB sweep").into());
        }
        let [a, b] = self.meshes()?;
        let mut results: Vec<_> = frequencies.iter().map(|_| None).collect();
        crate::linear::parallel(&mut results, workers, 1, |i, r| {
            let hz = frequencies[i];
            *r = Some((|| -> Result<_> {
                let coarse = a.ratio(hz, probe)?;
                let return_ratio = b.ratio(hz, probe)?;
                Ok((
                    StabilityPoint {
                        frequency_hz: hz,
                        return_ratio,
                    },
                    (coarse - return_ratio).abs(),
                ))
            })());
            Ok(())
        })?;
        let (points, error_estimates) = results
            .into_iter()
            .map(Option::unwrap)
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .unzip();
        Ok(EventPstbReport {
            points,
            error_estimates,
        })
    }
}
