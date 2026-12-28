//! Directional derivatives of Branin's equations on the accepted mesh.
//! Delayed launches are history variables, so keep them off the memoryless tape.
use super::*;
use crate::{adjoint::PencilLu, sparse_lu::SparseLuBackend, Method, Simulator, GAMMA};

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
    /// line's `name.z0` in card ohms. Unnamed lines use `tline[index]`.
    /// Accepted times are held fixed. Delay sensitivity is DC/AC-only because
    /// a delayed breakpoint lands on an interpolation knot. Jumps return an
    /// error and can leave the simulator advanced.
    pub fn tline_transient_sensitivity(&mut self, stop: f64, parameter: &str) -> Result<Vec<f64>> {
        let c = &self.circuit;
        c.check_wire_adjoint()?;
        c.check_lossless_lines()?;
        if matches!(c.reduced_preset, Some(ReducedPreset::Mx { .. })) {
            return Err(error("Tline sensitivity does not support --preset mx"));
        }
        if self.config.tral.is_some() || c.tral.is_some() {
            return Err(error("Tline sensitivity does not support TRAL=on"));
        }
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
        if axis.eq_ignore_ascii_case("td") {
            return Err(error("Tline .td sensitivity is DC/AC-only because transient delay breakpoints move with TD"));
        }
        if !axis.eq_ignore_ascii_case("z0") {
            return Err(unknown());
        }
        let lines = &c.core.tlines;
        let mut matches = (0..lines.len()).filter(|&i| c.tline_name(i).eq_ignore_ascii_case(name));
        let target = matches.next().ok_or_else(unknown)?;
        if matches.next().is_some() {
            return Err(error(format!("ambiguous Tline parameter {parameter}")));
        }

        // DC is an ideal through, hence dx=0, but each outgoing wave
        // V + (Z0 / copies) I has a direct card derivative even at DC.
        let line = lines[target];
        let add_z0_partial = |i, x: &[f64], mut wave: [f64; 2]| {
            if i == target {
                for (v, row) in wave.iter_mut().zip(line.currents) {
                    *v += x[row.0] / line.copies;
                }
            }
            wave
        };
        let mut history = vec![LineHistory::default(); lines.len()];
        for (i, hist) in history.iter_mut().enumerate() {
            let wave = add_z0_partial(i, &self.x, [0.; 2]);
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
                // G already includes -Z_eff dI. Move I dZ_eff to the right
                // alongside the incoming wave from accepted endpoints.
                let mut source_rate = vec![0.; n];
                for (i, (line, hist)) in probe.core.tlines.iter().zip(&history).enumerate() {
                    // The forward launches determine which knots are corners.
                    // Apply the very same interpolation weights to the tangent.
                    let [a, b] = hist.delayed(t, line.spec.td, Some(&probe.line_history[i]));
                    let source = add_z0_partial(i, x, [b, a]);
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
                let wave = add_z0_partial(i, &step.last, line.outgoing(&dx));
                hist.accept(
                    step.end,
                    wave,
                    line.spec.td,
                    [0.; 3],
                    Corners {
                        jumps_only: true,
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

    fn termination(z0: f64, td: f64, copies: u32) -> Result<Circuit> {
        parse_netlist(&format!(
            "Vin in 0 SIN(0.25 0.6 200meg) AC 1
Rs in near 30
T1 near 0 out 0 Z0={z0} TD={td} m={copies}
Rl out 0 90
Cl out 0 2p"
        ))
    }

    fn check_dc_and_phasor(copies: u32) -> Result<()> {
        let grid = [1e7, 4e7, 1.25e8, 2e8, 5.3e8];
        let backend = &Backend::Auto;
        let values = [50., 1.05e-9];
        let c = termination(values[0], values[1], copies)?;
        assert_eq!(c.core.tlines[0].spec.z0, values[0] / f64::from(copies));
        let out = c.node("out").unwrap();
        let dc = c.dc_sensitivity((out, GROUND), backend)?;
        let ac = c.ac_sensitivity(&grid, (out, GROUND), backend)?;
        let sample = |[z, delay]: [f64; 2]| -> Result<_> {
            let mut c = termination(z, delay, copies)?;
            let bias = c.operating_point(None, None, backend)?[out.0];
            let ac = c.map_ac_frequencies(&grid, None, 1, backend, |p| p.x[out.0])?;
            Ok((bias, ac))
        };
        for (i, label) in ["t1.z0", "t1.td"].into_iter().enumerate() {
            let find = |table: &SensitivityTable| {
                table.parameters.iter().position(|p| p.0 == label).unwrap()
            };
            let d = find(&dc);
            assert_eq!(dc.parameters[d].1, values[i]);
            assert_eq!(dc.points[0].derivatives[d].re, 0.);
            let j = find(&ac);
            assert_eq!(ac.parameters[j].1, values[i]);
            for h in [1e-4, 5e-5] {
                let mut plus = values;
                let mut minus = values;
                plus[i] *= 1. + h;
                minus[i] *= 1. - h;
                let (dc_hi, hi) = sample(plus)?;
                let (dc_lo, lo) = sample(minus)?;
                let span = plus[i] - minus[i];
                assert_eq!((dc_hi - dc_lo) / span, dc.points[0].derivatives[d].re);
                for (k, point) in ac.points.iter().enumerate() {
                    let fd = (hi[k] - lo[k]) * span.recip();
                    let relative = (point.derivatives[j] - fd).abs() / fd.abs();
                    assert!(
                        relative <= 1e-6,
                        "{} Hz {label} m={copies} h/p={h} rel={relative}",
                        grid[k]
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn lossless_line_dc_and_phasor_sensitivity() -> Result<()> {
        check_dc_and_phasor(1)
    }

    fn check_reflections(method: Method, copies: u32) -> Result<()> {
        const STOP: f64 = 5.37e-9;
        let start =
            |z, config| Simulator::new(termination(z, 1.05e-9, copies)?, config, vec![], true);
        let forward = |z, config| -> Result<_> {
            let mut s = start(z, config)?;
            let mut used_method = false;
            while s.time < STOP {
                used_method |= s.step(STOP)?.0.method == method;
            }
            assert!(used_method, "no accepted {method:?} step");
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
        let compare_workers = |config: Config| -> Result<_> {
            let result = run(config.clone())?;
            assert_eq!(
                result,
                run(Config {
                    osdi_workers: 4,
                    ..config
                })?,
                "{method:?} m={copies}"
            );
            Ok(result.0)
        };
        let adaptive = Config {
            method,
            ..Config::default()
        };
        compare_workers(adaptive.clone())?;
        let fixed = Config {
            max_step: 1e-10,
            initial_step: 1e-10,
            adaptive: false,
            ..adaptive
        };
        let analytic = compare_workers(fixed.clone())?;
        for h in [0.01, 0.005] {
            let hi = forward(50. + h, fixed.clone())?;
            let lo = forward(50. - h, fixed.clone())?;
            let out = hi.circuit.node("out").unwrap();
            let fd = (hi.x[out.0] - lo.x[out.0]) / (2. * h);
            let relative = ((analytic - fd) / fd).abs();
            eprintln!("{method:?} t1.z0 m={copies} h={h} relative error {relative:.3e}");
            assert!(
                relative <= 1e-6,
                "{method:?} m={copies} h={h} analytic={analytic} fd={fd} rel={relative}"
            );
        }
        Ok(())
    }

    #[test]
    fn reflected_z0_sensitivity_two_steps_and_forward_zero_ulp() -> Result<()> {
        for method in [
            Method::BackwardEuler,
            Method::Trapezoidal,
            Method::SpiceTrap,
            Method::Gear2,
            Method::TrBdf2,
        ] {
            check_reflections(method, 1)?;
        }
        Ok(())
    }

    #[test]
    fn z0_sensitivity_follows_the_chord_at_a_corner_and_the_quadratic_beyond() -> Result<()> {
        let start = |z0, osdi_workers| {
            let c = parse_netlist(&format!(
                "Vs s 0 SIN(0 1 0.125)
Vr in s PWL(0 0 1 0 3 2)
Rs in a 10
T1 a 0 out 0 Z0={z0} TD=4
Rl out 0 75"
            ))?;
            let config = Config {
                adaptive: false,
                initial_step: 0.25,
                max_step: 0.25,
                osdi_workers,
                ..Default::default()
            };
            Simulator::new(c, config, vec![], true)
        };
        // Both probes are halfway between delayed knots. Only the first
        // interval ends at the onset of the ramp superimposed on the sine.
        for (stop, corner) in [(4.875, true), (5.625, false)] {
            let forward = |z| -> Result<_> {
                let mut s = start(z, 1)?;
                s.advance(stop)?;
                Ok(s.voltage(s.circuit.node("out").unwrap()))
            };
            let h = 0.005;
            let fd = (forward(50. + h)? - forward(50. - h)?) / (2. * h);
            let run = |workers| -> Result<_> {
                let mut s = start(50., workers)?;
                let dx = s.tline_transient_sensitivity(stop, "t1.z0")?;
                assert_eq!(s.circuit.line_history[0].corner(stop + 0.125), corner);
                let d = dx[s.circuit.node("out").unwrap().0];
                assert!(((d - fd) / fd).abs() < 1e-6, "t={stop} tangent={d} fd={fd}");
                Ok((s.trajectory_digest().unwrap(), d.to_bits()))
            };
            assert_eq!(run(1)?, run(4)?);
        }
        Ok(())
    }

    #[test]
    fn parallel_line_z0_sensitivity_uses_card_ohms() -> Result<()> {
        check_dc_and_phasor(2)?;
        check_reflections(Method::TrBdf2, 2)
    }

    #[test]
    fn ac_mismatch_with_matched_tline_source() -> Result<()> {
        // The card and enclosing subcircuit each contribute two copies.
        let c = parse_netlist(
            ".subckt cable a b
T1 a 0 b 0 Z0=100 m=2 TD=1n
.ends
Vin in 0 AC 1
Rs in near 25
X1 near out cable m=2
Rl out 0 75",
        )?;
        let result = c.ac_mismatch(
            &[250e6],
            (c.node("out").unwrap(), GROUND),
            &[AcMismatchParameter::Primitive("Rl".into())],
            &[[(0, -2.)]],
            None,
            &Backend::Auto,
        )?;
        // The matched source absorbs every reflection. A quarter period
        // of delay gives -j Rl/(Rl + 25) and slope -j 25/(Rl + 25)^2.
        let p = &result.points[0];
        assert!((p.output - crate::Complex64::new(0., -0.75)).abs() < 1e-14);
        assert!((p.derivatives[0] - crate::Complex64::new(0., -0.0025)).abs() < 1e-14);
        assert!((p.sensitivities[0] - crate::Complex64::new(0., 0.005)).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn transient_rejects_delay_tral_and_mx_before_stepping() -> Result<()> {
        let mut s = Simulator::new(termination(50., 1e-9, 1)?, Config::default(), vec![], true)?;
        let reject = |s: &mut Simulator, stop, parameter, reason: &str| {
            let err = s.tline_transient_sensitivity(stop, parameter).unwrap_err();
            assert!(err.to_string().contains(reason), "{err}");
            assert_eq!(s.time, 0.);
        };
        for stop in [0.5e-9, 1e-9, 2e-9] {
            reject(&mut s, stop, "T1.TD", "DC/AC-only");
        }
        // Simulator::new clears TRAL for delay history. Check both flags
        // independently in case the configuration changes after startup.
        s.config.tral = Some(Default::default());
        reject(&mut s, 2e-9, "t1.z0", "TRAL=on");
        s.circuit.tral = s.config.tral.take();
        reject(&mut s, 2e-9, "t1.z0", "TRAL=on");
        s.circuit.tral = None;
        s.circuit.set_reduced_preset(Some(ReducedPreset::Mx {
            reference_max_step: 1e-10,
        }));
        reject(&mut s, 2e-9, "t1.z0", "--preset mx");
        Ok(())
    }
}
