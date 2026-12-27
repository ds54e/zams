//! Directional derivatives of Branin's equations on the accepted mesh.
//! Delayed launches are history variables, so keep them off the memoryless tape.
use super::*;
use crate::{adjoint::PencilLu, sparse_lu::SparseLuBackend, Method, Simulator, GAMMA};

impl LineHistory {
    // At fixed endpoints only the interpolation fraction depends on TD.
    // Before the first arrival the DC prehistory has zero slope.
    fn delay_partial(&self, t: f64, td: f64) -> Result<[f64; 2]> {
        let (lo, hi) = self.bracket(|e| e.time + td <= t);
        let Some(lo) = lo else { return Ok([0.; 2]) };
        let knot = || error("non-smooth Tline TD derivative at a delay interpolation knot");
        let hi = hi.ok_or_else(knot)?;
        let h = hi.time - lo.time;
        let offset = t - (lo.time + td);
        if !(offset > 0. && offset < h) {
            return Err(knot());
        }
        Ok(std::array::from_fn(|k| {
            (lo.right[1 - k] - hi.left[1 - k]) / h
        }))
    }
}

impl Circuit {
    pub(in crate::circuit) fn check_lossless_lines(&self) -> Result<()> {
        if self.core.tlines.iter().any(|line| line.internal) {
            return Err(error(
                "unsupported Tline sensitivity for internal flights of lossy lines",
            ));
        }
        Ok(())
    }
}

impl Simulator {
    /// Advance from the initial DC bias and return the derivative of every
    /// terminal and branch unknown at `stop` with respect to one lossless
    /// line's `name.z0` or `name.td`. Unnamed lines use `tline[index]`.
    /// The accepted times are held fixed. Jumps and TD interpolation knots
    /// return an error. As with tape recording, a failure may advance time.
    pub fn tline_transient_sensitivity(&mut self, stop: f64, parameter: &str) -> Result<Vec<f64>> {
        let c = &self.circuit;
        c.check_wire_adjoint()?;
        c.check_lossless_lines()?;
        if !self.at_initial_dc()
            || self.time != 0.
            || !stop.is_finite()
            || stop <= 0.
            || !c.dc_clamps().is_empty()
            || self.config.white_noise_seed.is_some()
            || !self.guards.is_empty()
            || !c.switches.is_empty()
            || !c.event_bindings.is_empty()
            || !c.core.delay_taps.is_empty()
            || !c.channels.is_empty()
            || c.traits().osdi
            || !c.supports_adjoint()
        {
            return Err(error("Tline sensitivity requires a smooth DC-started transient with lossless lines and memoryless loads"));
        }
        let unknown = || error(format!("unknown Tline parameter {parameter}"));
        let (name, axis) = parameter.rsplit_once('.').ok_or_else(unknown)?;
        let impedance = match axis.to_ascii_lowercase().as_str() {
            "z0" => true,
            "td" => false,
            _ => return Err(unknown()),
        };
        let lines = &c.core.tlines;
        let mut matches = (0..lines.len()).filter(|&i| c.tline_name(i).eq_ignore_ascii_case(name));
        let target = matches.next().ok_or_else(unknown)?;
        if matches.next().is_some() {
            return Err(error(format!("ambiguous Tline parameter {parameter}")));
        }

        // DC is an ideal through, hence dx=0, but each outgoing wave
        // V+Z0*I has a nonzero direct Z0 derivative even at DC.
        let mut history = vec![LineHistory::default(); lines.len()];
        for (i, (line, hist)) in lines.iter().zip(&mut history).enumerate() {
            let wave = if impedance && i == target {
                line.currents.map(|row| self.x[row.0])
            } else {
                [0.; 2]
            };
            hist.last = Some(Endpoint {
                time: 0.,
                left: wave,
                right: wave,
            });
        }
        // Restamp in a private workspace so the forward Newton caches,
        // accepted wave log and breakpoint decisions remain unchanged.
        let mut probe = c.worker_clone()?;
        let n = self.x.len();
        let mut dx = vec![0.; n];
        let mut dq = vec![0.; n];
        let mut rate = vec![0.; n];
        let mut older: Option<(f64, Vec<f64>)> = None;
        let mut lu = PencilLu::new();
        let mut work = vec![0.; n];
        while self.time < stop {
            probe.line_history = self.circuit.line_history.clone();
            let start = self.x.clone();
            let step = self.step(stop)?.0;
            if !Arc::ptr_eq(&start, &step.first) || !Arc::ptr_eq(&step.last, &self.x) {
                return Err(error("unsupported jump or projection in Tline sensitivity"));
            }
            let h = step.end - step.start;
            let mut stage = |t: f64, x: &[f64], alpha: f64, mut rhs: Vec<f64>| -> Result<_> {
                let (g, cap) = probe.transient_jacobians(t, x)?;
                // d(V_k - Z0 I_k) = d(incoming_k). The left-hand -Z0*dI
                // is already in G. Only accepted endpoints launch waves.
                let mut source_rate = vec![0.; n];
                for (i, (line, hist)) in probe.core.tlines.iter().zip(&history).enumerate() {
                    let mut source = hist.incoming(t, line.spec.td);
                    if i == target {
                        let direct = if impedance {
                            line.currents.map(|row| x[row.0])
                        } else {
                            probe.line_history[i].delay_partial(t, line.spec.td)?
                        };
                        for k in 0..2 {
                            source[k] += direct[k];
                        }
                    }
                    for (row, value) in line.currents.into_iter().zip(source) {
                        rhs[row.0] += value;
                        source_rate[row.0] = value;
                    }
                }
                lu.factor(&g, &cap, alpha)?.solve(&mut rhs, &mut work);
                if !crate::linear::all_finite(&rhs) {
                    return Err(error("non-finite Tline tangent"));
                }
                for (r, f) in source_rate.iter_mut().zip(g.product_rows(&rhs)) {
                    *r -= f;
                }
                Ok((cap.product(&rhs), source_rate, rhs))
            };

            let trap = |k: f64| dq.iter().zip(&rate).map(|(q, r)| k * q + r).collect();
            let (alpha, rhs) = match step.method {
                Method::TrBdf2 => {
                    let k = 2. / (GAMMA * h);
                    let mid = stage(step.start + GAMMA * h, &step.stage, k, trap(k))?.0;
                    let weight = 1. / (GAMMA * (2. - GAMMA));
                    (
                        k,
                        dq.iter()
                            .zip(mid)
                            .map(|(q, m)| k * (q + weight * (m - q)))
                            .collect(),
                    )
                }
                Method::BackwardEuler => (1. / h, dq.iter().map(|q| q / h).collect()),
                Method::Gear2 => {
                    let (dt, prior) = older
                        .take()
                        .ok_or_else(|| error("missing Tline Gear history"))?;
                    let (k, back) = crate::integrate::gear_coefficients(h, dt);
                    (
                        k,
                        dq.iter()
                            .zip(prior)
                            .map(|(q, old)| k * q + back * (q - old))
                            .collect(),
                    )
                }
                Method::Trapezoidal | Method::SpiceTrap => (2. / h, trap(2. / h)),
            };
            let next = stage(step.end, &step.last, alpha, rhs)?;
            older = Some((h, dq));
            (dq, rate, dx) = next;
            for (i, (line, hist)) in probe.core.tlines.iter().zip(&mut history).enumerate() {
                let mut wave = line.outgoing(&dx);
                if impedance && i == target {
                    for (v, row) in wave.iter_mut().zip(line.currents) {
                        *v += step.last[row.0];
                    }
                }
                hist.accept(
                    step.end,
                    wave,
                    line.spec.td,
                    [0.; 3],
                    Corners {
                        internal: true,
                        ..Default::default()
                    },
                );
            }
        }
        Ok(dx)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, Config};

    fn termination(z0: f64, td: f64) -> Result<Circuit> {
        parse_netlist(&format!(
            "Vin in 0 SIN(0.25 0.6 200meg) AC 1
Rs in near 30
T1 near 0 out 0 Z0={z0} TD={td}
Rl out 0 90
Cl out 0 2p"
        ))
    }

    #[test]
    fn lossless_line_dc_and_phasor_sensitivity() -> Result<()> {
        let grid = [1e7, 4e7, 1.25e8, 2e8, 5.3e8];
        let backend = &Backend::Auto;
        let values = [50., 1.05e-9];
        let c = termination(values[0], values[1])?;
        let out = c.node("out").unwrap();
        let dc = c.dc_sensitivity((out, GROUND), backend)?;
        let ac = c.ac_sensitivity(&grid, (out, GROUND), backend)?;
        let sample = |[z, delay]: [f64; 2]| {
            termination(z, delay)?.map_ac_frequencies(&grid, None, 1, backend, |p| p.x[out.0])
        };
        for (i, label) in ["t1.z0", "t1.td"].into_iter().enumerate() {
            let find = |table: &SensitivityTable| {
                table.parameters.iter().position(|p| p.0 == label).unwrap()
            };
            assert_eq!(dc.points[0].derivatives[find(&dc)].re, 0.);
            let j = find(&ac);
            assert_eq!(ac.parameters[j].1, values[i]);
            for h in [1e-4, 5e-5] {
                let mut plus = values;
                let mut minus = values;
                plus[i] *= 1. + h;
                minus[i] *= 1. - h;
                let hi = sample(plus)?;
                let lo = sample(minus)?;
                for (k, point) in ac.points.iter().enumerate() {
                    let fd = (hi[k] - lo[k]) * (plus[i] - minus[i]).recip();
                    let relative = (point.derivatives[j] - fd).abs() / fd.abs();
                    assert!(
                        relative <= 1e-6,
                        "{} Hz {label} h/p={h} rel={relative}",
                        grid[k]
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn reflected_z0_sensitivity_two_steps_and_forward_zero_ulp() -> Result<()> {
        const STOP: f64 = 5.37e-9;
        let start = |z, config| Simulator::new(termination(z, 1.05e-9)?, config, vec![], true);
        let forward = |z, config| -> Result<_> {
            let mut s = start(z, config)?;
            while s.time < STOP {
                s.step(STOP)?;
            }
            Ok(s)
        };
        let run = |config: Config| -> Result<_> {
            let reference = forward(50., config.clone())?;
            let mut s = start(50., config)?;
            let out = s.circuit.node("out").unwrap();
            let tangent = s.tline_transient_sensitivity(STOP, "T1.Z0")?;
            assert_eq!(
                s.trajectory_digest().unwrap(),
                reference.trajectory_digest().unwrap()
            );
            for (a, b) in s.x.iter().zip(reference.x.iter()) {
                assert_eq!(a.to_bits(), b.to_bits());
            }
            Ok((
                tangent[out.0],
                s.trajectory_digest(),
                tangent.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            ))
        };
        let fixed = Config {
            max_step: 1e-10,
            initial_step: 1e-10,
            adaptive: false,
            ..Config::default()
        };
        for config in [Config::default(), fixed.clone()] {
            assert_eq!(
                run(config.clone())?,
                run(Config {
                    osdi_workers: 4,
                    ..config
                })?
            );
        }
        let result = run(fixed.clone())?;
        for h in [0.01, 0.005] {
            let hi = forward(50. + h, fixed.clone())?;
            let lo = forward(50. - h, fixed.clone())?;
            let out = hi.circuit.node("out").unwrap();
            let fd = (hi.x[out.0] - lo.x[out.0]) / (2. * h);
            let relative = ((result.0 - fd) / fd).abs();
            eprintln!("t1.z0 transient h={h} relative error {relative:.3e}");
            assert!(
                relative <= 1e-6,
                "h={h} analytic={} fd={fd} rel={relative}",
                result.0
            );
        }
        Ok(())
    }

    #[test]
    fn delay_sensitivity_uses_remote_slope_and_rejects_knots() -> Result<()> {
        let mut h = LineHistory::default();
        for (t, wave) in [(0., [2., 4.]), (0.25, [3., 1.])] {
            h.accept(t, wave, 1., [0.; 3], Corners::default());
        }
        assert_eq!(h.delay_partial(0.99, 1.)?, [0.; 2]);
        assert_eq!(h.delay_partial(1.125, 1.)?, [12., -4.]);
        assert!(h.delay_partial(1., 1.).is_err());
        assert!(h.delay_partial(1.25, 1.).is_err());
        let mut s = Simulator::new(termination(50., 1e-9)?, Config::default(), vec![], true)?;
        assert!(s
            .tline_transient_sensitivity(1e-9, "t1.td")
            .unwrap_err()
            .to_string()
            .contains("knot"));
        Ok(())
    }
}
