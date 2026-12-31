use super::*;
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

fn dynamic_floating_circuit(c: f64) -> Result<Circuit> {
    let mut builder = CircuitBuilder::with_mock_resistor()?;
    let [a, b, spare] = ["a", "b", "spare"].map(|name| builder.node(name));
    builder.capacitor(a, b, c);
    builder.capacitor(a, GROUND, c * 2_f64.powi(-60));
    for node in [a, b] {
        builder.resistor(node, GROUND, 2_f64.powi(30));
    }
    builder.add_osdi_instance("resistor", &[], &[], &[], &[spare, GROUND], 27.)?;
    builder.build()
}

#[test]
fn dynamic_floating_jump_rejects_incompatible_net_charge() -> Result<()> {
    let c = 2_f64.powi(-20);
    let circuit = dynamic_floating_circuit(c)?;
    let x = circuit.initial();
    let target = [c * (1. + 2_f64.powi(-18)), -c, 0.];
    let err = circuit
        .jump_with_charge(0., &x, &target, &Backend::Auto)
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("inconsistent floating capacitor terminal charges"),
        "{err}"
    );
    circuit.jump_with_charge(0., &x, &[c, -c, 0.], &Backend::Auto)?;
    Ok(())
}

#[test]
fn floating_jump_follows_snapshots_and_checkpoints() -> Result<()> {
    use crate::{adjoint::AdjointTape, api::AmsError, Config, Simulator};

    // Scale the counterexample down so the rank-deficient projection
    // still needs recovery, but the net defect (2^-70 C) is below 1e-21 C.
    let c = 2_f64.powi(-52);
    let mut sim = Simulator::new(dynamic_floating_circuit(c)?, Config::default(), vec![], true)?;
    let before = sim.snapshot()?;
    let mut untagged = Vec::new();
    sim.save_analog(&mut untagged)?;
    sim.advance(1e-12)?;
    let mut seed = sim.jump_seed()?;
    seed.q_minus = [c * (1. + 2_f64.powi(-18)), -c, 0.].into();
    sim.jump_from(&seed)?;
    let time = sim.time;
    assert_eq!(sim.circuit.floating_jump, Some(time));
    // A start projection is published after the endpoint event.
    sim.circuit.record_floating_jump(0.);
    assert_eq!(sim.circuit.floating_jump, Some(time));
    let after = sim.snapshot()?;
    let portable = sim.checkpoint(&[])?;
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;

    sim.restore(&before)?;
    assert_eq!(sim.circuit.floating_jump, None);
    let mut worker = sim.worker_clone(&portable)?;
    let (mut restarted, _) = Simulator::from_analog_checkpoint(
        dynamic_floating_circuit(c)?,
        Config::default(),
        true,
        disk.as_slice(),
    )?;
    sim.restore(&after)?;
    for restored in [&mut sim, &mut worker, &mut restarted] {
        assert_eq!(restored.circuit.floating_jump, Some(time));
        assert_eq!(
            AdjointTape::record(restored, 2. * time).err(),
            Some(AmsError::FloatingChargeGroupAdjoint)
        );
    }
    restarted.restart_analog(untagged.as_slice())?;
    assert_eq!(restarted.circuit.floating_jump, None);
    Ok(())
}

#[test]
fn isolated_pulse_load_with_an_unrelated_charge_free_device() -> Result<()> {
    let diode = "D2 y 0 dd\n.model dd d(is=1e-14)";
    let mos = "M2 y 0 0 0 nm w=1u l=1u\n.model nm nmos(level=1)";
    // The resistor-only control gives 0.637455 V after discharge
    // through 0.1 ohm. With 10 milliohms it settles within 1 nV of zero.
    for (device, series, isolation, expected) in [
        (diode, "0.1", "100meg", 0.637455),
        (mos, "0.1", "100meg", 0.637455),
        (diode, "0.1", "1g", 0.637455),
        (mos, "0.1", "1g", 0.637455),
        (diode, "10m", "100meg", 0.),
    ] {
        let text = format!(
            "Isolated pulse load
             Vp s g PULSE(0 12 1u 50n 50n 5u 10u)
             Rs s o {series}
             Co o g 10u
             Rl o g 100
             Riso g 0 {isolation}
             R9 y 0 10k
             {device}"
        );
        let c = crate::parse_spice_str(&text, None)?
            .builtin_builder()?
            .build()?;
        let out = c.node("o").unwrap();
        let ret = c.node("g").unwrap();
        for method in [
            crate::Method::SpiceTrap,
            crate::Method::TrBdf2,
            crate::Method::BackwardEuler,
        ] {
            let config = crate::Config {
                method,
                initial_step: 10e-9,
                max_step: 10e-9,
                ..Default::default()
            };
            let mut sim = crate::Simulator::new(c.worker_clone()?, config, vec![], true)?;
            sim.advance(29e-6)?;
            let voltage = sim.voltage(out) - sim.voltage(ret);
            // First-order Euler has a larger discretization error and
            // depends on the final clipped interval at the 29 us stop.
            let (target, tol) = if expected == 0. {
                (0., 1e-9)
            } else if method == crate::Method::BackwardEuler {
                (0.64585, 1e-4)
            } else {
                (expected, 1e-5)
            };
            assert!(
                (voltage - target).abs() < tol,
                "{method:?} {series} {isolation} {voltage}"
            );
        }
    }
    Ok(())
}

#[test]
fn floating_charge_components() -> Result<()> {
    let c = crate::parse_netlist(
        "Ca a 0 1p\nCb b 0 1p\nCw wl 0 1p\nVwl wl 0 1\nCz z 0 1p\nRx x 0 1k",
    )?;
    let n = c.initial().len();
    let [a, b, wl, z] = ["a", "b", "wl", "z"].map(|name| c.node(name).unwrap().0);
    let mut g = Matrix::new(n);
    g.add(wl, c.branch("vwl").unwrap().0, 1.);
    g.freeze();
    for shunt in [1., 1e-4, 1e-9, 0.] {
        let mut q = Matrix::new(n);
        q.add(a, a, 1. + shunt);
        q.add(a, b, -1.);
        q.add(b, a, -1.);
        q.add(b, b, 1.);
        q.freeze();
        let groups = c.floating_charge_components(false, &q, &g, JumpCharge::fixed(&vec![0.; n]));
        // wl is driven, x has no pattern, z is a patterned zero row.
        assert_eq!(groups.last().unwrap().rows, [z]);
        assert_eq!(groups.len(), if shunt == 1. { 1 } else { 2 });
        if shunt < 1. {
            assert_eq!(groups[0].rows, [a, b]);
            if shunt == 1e-4 {
                assert!((groups[0].column_sums[&a] - shunt).abs() < 1e-15);
            } else {
                assert!(groups[0].column_sums.is_empty());
            }
        }
    }
    Ok(())
}

#[test]
fn prediction_range_bounds_ground_and_rejects_nonfinite_updates() {
    for delta in [
        0.2_f64.next_up(),
        -0.21,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
    ] {
        let mut range = PredictionRange::default();
        range.include(delta);
        range.include(0.);
        assert!(!range.within_limit());
    }
    let mut range = PredictionRange::default();
    range.include(0.125);
    range.include(-0.075);
    assert!(range.within_limit());
    range.include(-0.076);
    assert!(!range.within_limit());
}

#[test]
fn sparse_linear_charge_preserves_empty_rows_and_signed_zero() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rows: Vec<_> = (0..64).map(|_| b.private_node()).collect();
    b.capacitor(rows[63], GROUND, 1e-12);
    b.capacitor(rows[2], rows[3], 2e-12);
    for &pin in &rows {
        b.resistor(pin, GROUND, 1e3);
    }
    let c = b.build()?;
    let model = &c.core.q;
    assert_eq!(model.sparse_linear_rows, Some((1 << 63) | 12));
    let mut x = [-0.; 64];
    x[2] = 1.;
    for workers in [1, 20] {
        let mut charge = vec![1.; x.len()];
        c.builtin_charge_into(0., &x, workers, &mut charge, &mut FlowScratch::default())?;
        let mut rhs = [-0.; 64];
        model.subtract_rows(&x, 2., &mut rhs, workers)?;
        for i in 0..64 {
            assert_eq!(charge[i].to_bits(), model.linear_row(i, &x).to_bits());
            let mut expected = -0.;
            model.subtract_linear(i, &x, 2., &mut expected);
            assert_eq!(rhs[i].to_bits(), expected.to_bits());
        }
    }
    Ok(())
}

#[test]
fn nine_bias_rank_checks_reuse_storage_and_reject_singular_pivots() -> Result<()> {
    use crate::linear::Reference;
    let verify = |a: &Matrix| {
        crate::sparse_lu::verify_blocks(
            a,
            &[0.; 3],
            &[-0.; 3],
            &[0.; 3],
            &[Reference::Ordinary; 3],
            true,
            RankPolicy::NonlinearNewton,
        )
    };
    let matrix = |i, j, g| {
        let mut a = Matrix::new(3);
        for k in 0..3 {
            a.add(k, k, 1.);
        }
        a.add(i, j, g);
        a.add(j, i, 1.);
        a
    };
    // Move the live block without changing dimension or nonzero count.
    for (i, j) in [(0, 1), (1, 2), (0, 2)] {
        let mut a = matrix(i, j, -1.);
        verify(&a)?;
        verify(&a)?;
        ALLOCATIONS.set(Some(0));
        let result = (0..9).try_for_each(|_| {
            a.add(i, j, -0.25);
            verify(&a)
        });
        let count = ALLOCATIONS.take();
        result?;
        assert_eq!(count, Some(0));
        assert!(verify(&matrix(i, j, 1.)).is_err());
        verify(&a)?;
    }
    Ok(())
}

#[test]
fn flat_euler_ramp_preserves_negative_zero_history() -> Result<()> {
    let c = crate::parse_netlist("I1 0 out PWL(0 1 1 1 2 3)\nC1 out 0 1")?;
    let mut history = [-0.];
    assert!(!c.euler_ramp_history(0., 1., &mut history));
    assert_eq!(history[0].to_bits(), (-0_f64).to_bits());
    assert!(c.euler_ramp_history(1., 2., &mut history));
    assert_eq!(history[0], -1.);
    Ok(())
}

#[test]
fn sine_offset_mismatch_uses_declared_bias_and_injection_sign() -> Result<()> {
    let run = |workers, offset: f64| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "V1 in 0 SIN({offset} 0.1 1G) AC 1
             R1 in out 1k
             R2 out 0 1k
             I1 out 0 SIN(-0 1u 1G)"
        ))?;
        c.set_osdi_workers(workers);
        let output = (c.node("out").unwrap(), GROUND);
        let dc = c.dc_mismatch(
            output,
            &[DcMismatchAxis {
                parameter: DcMismatchParameter::Primitive("V1.dc".into()),
                sigma: 0.01,
            }],
            None,
            &Backend::Auto,
        )?;
        assert_eq!(dc.axes[0].nominal.to_bits(), offset.to_bits());
        assert_eq!(dc.output, 0.5 * offset);
        assert_eq!(dc.variance.sqrt(), 0.005);
        let current = c.dc_mismatch_projected(
            output,
            &[DcMismatchParameter::Primitive("i1.dc".into())],
            &[[(0, 1e-6)]],
            None,
            &Backend::Auto,
        )?;
        assert_eq!(
            current.parameters[0].nominal.to_bits(),
            (-0.0_f64).to_bits()
        );
        assert_eq!(current.parameters[0].derivative, -500.);
        let ac = c.ac_mismatch(
            &[1e6],
            output,
            &[AcMismatchParameter::Primitive("v1.dc".into())],
            &[[(0, 0.01)]],
            None,
            &Backend::Auto,
        )?;
        assert_eq!(ac.parameters[0].1.to_bits(), offset.to_bits());
        assert_eq!(ac.points[0].rms, 0.);
        Ok([dc.output, dc.variance, current.variance, ac.points[0].rms].map(f64::to_bits))
    };
    for offset in [-0.0, 1.] {
        assert_eq!(run(1, offset)?, run(20, offset)?);
    }
    Ok(())
}

#[test]
fn sine_mismatch_preserves_phase_and_explicit_operating_bias() -> Result<()> {
    for (prefix, nominal, expected) in [("", 1., 1.5), ("DC 2 ", 2., 2.)] {
        let c = crate::parse_netlist(&format!("V1 a 0 {prefix}SIN(1 0.5 1meg 0 0 90)"))?;
        let point = c.dc_mismatch_projected(
            (c.node("a").unwrap(), GROUND),
            &[DcMismatchParameter::Primitive("v1.dc".into())],
            &[[(0, 0.01)]],
            None,
            &Backend::Auto,
        )?;
        assert_eq!(point.parameters[0].nominal, nominal);
        assert_eq!(point.output, expected);
    }
    Ok(())
}

#[test]
fn dc_control_roundoff_is_limited_to_the_high_gain_law() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("input");
    let out = b.node("out");
    let other = b.node("other");
    b.voltage(input, GROUND, Source::Dc(1.));
    let gain = 1e8;
    let follower = b.vcvs(out, GROUND, input, out, gain);
    b.vcvs(other, GROUND, input, GROUND, 1.);
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let mut x = c.dc(0., &Backend::Auto)?;
        assert!((x[out.0] - gain / (1. + gain)).abs() < 1e-15);
        assert!(c.dc_residual(0., &x)?[follower.0].abs() > 1e-9);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        let bits = x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        x[other.0] += 1e-9;
        assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        x[other.0] = 1.;
        x[out.0] += 1e-12;
        assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn branch_update_roundoff_is_local_to_incident_kcl_rows() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let drain = b.node("drain");
    let gate = b.node("gate");
    let supply = b.voltage(rail, GROUND, Source::Dc(48.));
    let control = b.voltage(gate, GROUND, Source::Dc(1.));
    b.resistor(rail, drain, 1e-3);
    let c = b.build()?;
    let mut x = c.initial();
    x[rail.0] = 48.;
    x[drain.0] = 48.;
    x[gate.0] = 1.;
    let mut w = c.workspace.lock().unwrap();
    let eq = Equation::Dc(DcTerms::CLEAN);
    w.stamp(&c, 0., &x, eq);
    let mut y = x.clone();
    // 8 eps * (48 kA + 48 kA) is about 1.7e-10 A.
    y[supply.0] = 1e-10;
    assert!(!c.small_update(&x, &y));
    assert!(c.deck_update(&x, &y, &mut w, eq));
    y[supply.0] = 2e-10;
    assert!(!c.deck_update(&x, &y, &mut w, eq));
    y[supply.0] = 0.;
    y[control.0] = 1e-10;
    assert!(!c.deck_update(&x, &y, &mut w, eq));
    Ok(())
}

#[test]
fn feedforward_transconductor_preserves_linear_rc_noise_stability() -> Result<()> {
    struct Tanh([Node; 2]);
    impl DeviceEval for Tanh {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn resist_entry(&self, row: usize, col: usize) -> bool {
            // Only dI(out)/dV(in) varies along the orbit.
            (row, col) == (1, 0)
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            let t = p.x[0].tanh();
            s.f[1] = 1e-3 * t;
            s.jf[2] = 1e-3 * (1. - t * t);
            Default::default()
        }
        fn noise_capability(&self) -> crate::NoiseCapability {
            crate::NoiseCapability::WhiteOnly
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(vec![(self.0[1], GROUND, 1e-22)])
        }
    }
    let run = |workers| -> Result<f64> {
        let mut b = CircuitBuilder::new();
        let [src, input, out] = ["s", "in", "out"].map(|name| b.node(name));
        let tone = crate::AnalyticWaveform::parse("sin", &[0., 0.2, 1e6], 1e-8, 1e-6)?;
        b.voltage(src, GROUND, Source::Analytic(tone));
        b.resistor(src, input, 1e3);
        b.resistor(out, GROUND, 1e3);
        for node in [input, out] {
            b.capacitor(node, GROUND, 1e-11);
        }
        b.device(Box::new(Tanh([input, out])));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(1e6, 5)?;
        let noise = c.hb_pnoise_devices(&orbit, 1e5, [(out, GROUND); 2])?;
        Ok(noise.output_psd[0][0].re)
    };
    let psd = run(1)?;
    assert!((psd / 1.325086355926544e-16 - 1.).abs() < 1e-3, "{psd}");
    assert_eq!(psd.to_bits(), run(20)?.to_bits());
    Ok(())
}

#[test]
fn plateau_requires_bounded_voltage_updates_near_a_flat_cubic_root() -> Result<()> {
    struct Cubic([Node; 1]);
    impl DeviceEval for Cubic {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            let d = p.x[0] - 1.;
            s.f[0] = 1e-6 * d * d * d + 1e-12 * d;
            s.jf[0] = 3e-6 * d * d + 1e-12;
            Default::default()
        }
    }
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        b.device(Box::new(Cubic([v])));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let zero = c.initial();
        let dc = c.dc_newton(
            0.,
            &zero,
            &Backend::Auto,
            DcTerms::CLEAN,
            &AtomicBool::new(false),
        )?;
        let (tran, _) = c.stage(1., &zero, 1., &zero, &Backend::Auto)?;
        // The residual already fits the current tolerance 5 mV from the root.
        let roots = [dc[v.0], tran[v.0]];
        assert!(roots.iter().all(|v| (v - 1.).abs() < 1e-6), "{roots:?}");
        Ok(roots.map(f64::to_bits))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn mos_48v_milliohm_supply_dc_and_transient() -> Result<()> {
    let run = |workers, intrinsic: bool| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        // Stamp the branch between the two voltages. Its milliamp
        // current is summed between two terms of about 48 kA.
        let branch = b.voltage(v, GROUND, Source::Dc(48.));
        let d = b.node("d");
        let g = b.node("g");
        b.resistor(v, d, 1e-3);
        b.voltage(g, GROUND, Source::Dc(1.91));
        let mut m = Mos1::new(crate::MosType::Nmos, d, g, GROUND, GROUND);
        if !intrinsic {
            m.cox = 0.;
        }
        let oxide = m.cox * m.w * m.l;
        b.mos1(m);
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let dc = c.dc_newton(
            0.,
            &c.initial(),
            &Backend::Auto,
            DcTerms::CLEAN,
            &AtomicBool::new(false),
        )?;
        let (tran, report) = c
            .factored_stage(
                1e-6,
                &c.initial(),
                1e6,
                &c.initial(),
                &Backend::Auto,
                &mut None,
            )
            .map_err(|e| e.cause)?;
        assert!(c.dc_residual(0., &dc)?.iter().all(|r| r.abs() < 1e-12));
        assert!((dc[branch.0] + 2.088968e-3).abs() < 1e-11);
        // Without intrinsic charge the original 13-iteration roundoff
        // plateau remains. Ward–Dutton changes the drain current enough
        // to converge before reaching that plateau.
        assert_eq!(report.iterations, if intrinsic { 4 } else { 13 });
        // This stage starts with zero charge history. The saturated
        // drain holds -4/15 of Cox*W*L*Vov plus overlap and junction.
        let qd = -4. / 15. * oxide * (1.91 - 0.45)
            + 1e-15 * (48. - 1.91)
            + 1.6e-15 * (61_f64.sqrt() - 1.);
        assert!((tran[branch.0] - dc[branch.0] + 1e6 * qd).abs() < 2e-11);
        Ok(dc
            .iter()
            .chain(&tran)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>())
    };
    for intrinsic in [false, true] {
        assert_eq!(run(1, intrinsic)?, run(20, intrinsic)?);
    }
    Ok(())
}

#[test]
fn capacitor_noops_leave_initial_state_and_storage_unchanged() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let n = b.node("n");
    b.ic(a, 0.75);
    b.capacitor(a, n, -0.);
    b.capacitor(a, a, 10e-15);
    b.capacitor(a, a, -1e-15);
    b.capacitor_ic(a, n, 0., None)?;
    b.capacitor_ic(a, GROUND, 0., 0.)?;
    assert!(b.capacitor_ic(a, n, 0., 1.).is_err());
    assert!(b.capacitor_ic(a, a, 1e-12, 1.).is_err());
    assert!(b.caps.is_empty());
    let c = b.build()?;
    assert_eq!(c.initial(), [0.75, 0.]);
    assert!(c.core.capacitors.is_empty());
    assert_eq!(c.core.q.lin.nnz(), 0);
    Ok(())
}

#[test]
fn capacitor_ic_seeds_only_active_capacitors() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.capacitor_ic(GROUND, n, 1e-12, -0.25)?;
    b.capacitor_ic(p, n, 1e-12, 0.5)?;
    assert!(b.capacitor_ic(p, n, 0., f64::NAN).is_err());
    b.capacitor_ic(p, p, -1e-15, None)?;
    b.capacitor_ic(p, p, -1e-15, 0.)?;
    assert!(b.capacitor_ic(p, p, -1e-15, 1.).is_err());
    assert_eq!(b.build()?.initial(), [0.75, 0.25]);
    Ok(())
}

#[test]
fn capacitor_noops_still_validate_values_and_nodes() {
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.capacitor(a, a, value);
        assert!(b.build().is_err(), "accepted {value}");
    }
    for (p, n, c) in [
        (GROUND, Node(1), 0.),
        (Node(1), Node(1), 1.),
        (Node(1), Node(1), -1.),
    ] {
        let mut b = CircuitBuilder::new();
        b.capacitor(p, n, c);
        assert!(b.build().is_err());
    }
}

#[test]
fn linear_matrix_entry_reports_out_of_range_coordinates() {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, Node(3), 4.);
    assert_eq!(
        b.build().err(),
        Some(error(
            "invalid device parameter or node: conductance entry (0, 3) value=-0.25 dim=1"
        ))
    );

    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.capacitor(p, Node(1), 4.);
    assert_eq!(
        b.build().err(),
        Some(error(
            "invalid device parameter or node: capacitance entry (0, 1) value=-4 dim=1"
        ))
    );
}

#[test]
fn linear_matrix_entry_reports_nonfinite_stamps() {
    for value in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let control = b.node("control");
        b.vccs(p, GROUND, control, GROUND, value);
        assert_eq!(
            b.build().err(),
            Some(error(format!(
                "invalid device parameter or node: conductance entry (0, 1) value={value} dim=2"
            )))
        );

        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.capacitor(p, GROUND, value);
        assert_eq!(
            b.build().err(),
            Some(error(format!(
                "invalid device parameter or node: capacitance entry (0, 0) value={value} dim=1"
            )))
        );
    }
}

#[test]
fn linear_matrix_entry_reports_invalid_resistance_and_reciprocal() {
    for r in [
        0.,
        -0.,
        -1.,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        f64::from_bits(1),
    ] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(GROUND, p, r);
        b.node("later");
        let expected = format!(
            "invalid device parameter or node: conductance entry (0, 0) value={} dim=2 \
             (resistance={r:?}, expected finite positive resistance and finite conductance)",
            1. / r
        );
        assert_eq!(b.build().err(), Some(error(expected)));
    }
}

#[test]
fn stiff_diode_series_kvl_preserves_current_and_thermal_noise() -> Result<()> {
    let r = 2e-9;
    let voltage_psd = 4. * crate::device::BOLTZMANN * 300.15 * r;
    for level in [1, 3] {
        let c = crate::parse_netlist(&format!(
            "V1 a 0 0.6 AC 1\nD1 a 0 dm area=2\n.model dm D(level={level} rs=4n is=1e-14 cjo=1p)"
        ))?;
        let supply = c.branch("v1").unwrap();
        let j = c.diode_anode(0);
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            let sources = c.diode_white_noise(0, &x).collect::<Vec<_>>();
            assert_eq!(sources.len(), 2);
            let (row, reference, psd) = sources[0];
            assert_eq!((reference, psd), (GROUND, voltage_psd));
            assert_eq!((sources[1].0, sources[1].1), (j, GROUND));
            let current = x[row.0];
            assert!(current > 1e-4 && current < 1e-3);
            assert!((current + x[supply.0]).abs() < 1e-15);
            assert!((0.6 - x[j.0] - r * current).abs() < 2e-16);
            if level == 1 {
                // d(-I)/dRS = I * (dI/dV) / AREA.
                let sens = c.dc_sensitivity((supply, GROUND), &Backend::Auto)?;
                let i = sens
                    .parameters
                    .iter()
                    .position(|(k, _)| k == "d1.rs")
                    .unwrap();
                let g = c.map_ac_frequencies(&[0.], None, workers, &Backend::Auto, |p| {
                    -p.x[supply.0].re
                })?[0];
                let expected = current * g / 2.;
                assert!((sens.points[0].derivatives[i].re / expected - 1.).abs() < 1e-10);
            }
            let hz = [1e8];
            let y =
                c.map_ac_frequencies(&hz, None, workers, &Backend::Auto, |p| p.x[supply.0])?[0];
            let noise =
                c.ranked_noise_sweep(&hz, (supply, GROUND), "v1", 4, workers, &Backend::Auto)?;
            let series = noise[0]
                .contributors
                .iter()
                .find(|(name, _)| matches!(name.as_ref(), "d1.rs" | "resistor[0]"))
                .unwrap()
                .1;
            assert!((series / (voltage_psd * y.abs().powi(2)) - 1.).abs() < 1e-10);
            Ok(x.into_iter()
                .chain([y.re, y.im, series])
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn stiff_sidewall_and_bottom_resistors_drive_independent_noise_rows() -> Result<()> {
    let c = crate::parse_netlist(
        "V1 a 0 0.4\nD1 a 0 dm area=2 pj=3\n.model dm D(rs=4n rsw=12n jsw=1e-15)",
    )?;
    let x = c.dc(0., &Backend::Auto)?;
    let sources = c.diode_white_noise(0, &x).collect::<Vec<_>>();
    assert_eq!(sources.len(), 4);
    assert_ne!(sources[0].0, sources[1].0);
    let mut history = vec![0.; x.len()];
    c.scatter_white_noise(0., &x, &[], None, &mut history, |_, density| density)?;
    for ((row, reference, psd), r) in sources[..2].iter().copied().zip([2e-9, 4e-9]) {
        assert_eq!(reference, GROUND);
        assert_eq!(psd, 4. * crate::device::BOLTZMANN * 300.15 * r);
        assert_eq!(history[row.0], psd);
    }
    Ok(())
}

#[test]
fn foundry_gmin_tracks_each_active_intrinsic_path_once() -> Result<()> {
    // The private nodes follow the external anode in allocation order.
    for (area, rs, rsw, active) in [
        (1., 2., Some(4.), &[1, 2][..]),
        (1., 2., None, &[1]),
        (1., 0., Some(0.), &[0]),
        (0., 2., Some(4.), &[1]),
        (0., 2., Some(0.), &[0]),
        (0., 2., None, &[]),
    ] {
        for gmin in [0., 1e-6] {
            let mut b = CircuitBuilder::new();
            b.set_netlist_gmin(gmin)?;
            let p = b.node("p");
            let tt = 1e-9;
            b.diode_model(
                p,
                GROUND,
                DiodeModel {
                    isat: 1e-30,
                    rs,
                    capacitance: DiodeCapacitance::new(0., 1., 0., 0.5, tt)?,
                    foundry: Some(crate::FoundryDiodeModel {
                        level: 3,
                        area,
                        pj: 1.,
                        jsw: 1e-30,
                        rsw,
                        ..Default::default()
                    }),
                    ..Default::default()
                },
            )?;
            let c = b.build()?;
            let bias = vec![-0.5; c.initial().len()];
            let current = c.dc_residual(0., &bias)?;
            let charge = c.charges(&bias)?;
            for i in 0..bias.len() {
                let on = active.contains(&i);
                let expected = if on { -0.5 * gmin } else { 0. };
                assert_eq!(c.diffusion_row(i), on);
                assert!((current[i] - expected).abs() < 1e-16);
                assert!((charge[i] - tt * expected).abs() < 1e-28);
            }
        }
    }
    Ok(())
}

#[test]
fn bjt_diffusion_rows_use_only_active_prime_terminals() -> Result<()> {
    for tf in [0., 1e-9] {
        for tr in [0., 2e-9] {
            let mut b = CircuitBuilder::new();
            let pins = ["c", "b", "e", "s"].map(|name| b.node(name));
            let mut model = crate::BjtModel::default();
            for (name, value) in [
                ("tf", tf),
                ("tr", tr),
                ("cje", 1e-12),
                ("rc", 1.),
                ("rb", 2.),
                ("re", 3.),
            ] {
                model.set(name, value)?;
            }
            let bjt =
                Bjt::with_prime_nodes(crate::BjtType::Npn, pins, model, 300.15, 1., || {
                    b.private_node()
                })?;
            let intrinsic = bjt.nodes()[..3].to_vec();
            b.bjt(bjt);
            let c = b.build()?;
            assert!(pins.iter().all(|n| !c.diffusion_row(n.0)));
            for (pin, on) in intrinsic
                .iter()
                .zip([tr != 0., tf != 0. || tr != 0., tf != 0.])
            {
                assert_eq!(c.diffusion_row(pin.0), on);
            }
        }
    }
    Ok(())
}

#[test]
fn level_three_sidewall_only_diode_requires_perimeter_and_sidewall_terms() -> Result<()> {
    use crate::FoundryDiodeModel;
    let sidewall = FoundryDiodeModel {
        level: 3,
        area: 0.,
        pj: 2e-6,
        multiplier: 3.,
        jsw: 1e-9,
        cjp: 2e-9,
        mjsw: 0.,
        ..Default::default()
    };
    let build = |process| {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.diode_model(
            p,
            GROUND,
            DiodeModel {
                foundry: Some(process),
                ..Default::default()
            },
        )?;
        b.build()
    };
    let perimeter = sidewall.pj * sidewall.multiplier;
    let v = 0.2;
    for (jsw, cjp) in [
        (sidewall.jsw, 0.),
        (0., sidewall.cjp),
        (sidewall.jsw, sidewall.cjp),
    ] {
        let c = build(FoundryDiodeModel {
            jsw,
            cjp,
            ..sidewall
        })?;
        let expected = jsw * perimeter * (v / DiodeModel::default().vt).exp_m1();
        let i = c.dc_residual(0., &[v])?[0];
        assert!((i - expected).abs() <= 1e-12 * expected);
        assert_eq!(c.charges(&[v])?[0], cjp * perimeter * v);
    }
    for value in [0., -1., f64::NAN, f64::INFINITY] {
        if value != 0. {
            assert!(build(FoundryDiodeModel {
                pj: value,
                ..sidewall
            })
            .is_err());
            assert!(build(FoundryDiodeModel {
                area: value,
                ..sidewall
            })
            .is_err());
        }
        let err = build(FoundryDiodeModel {
            multiplier: value,
            ..sidewall
        })
        .err()
        .unwrap();
        assert!(err.to_string().contains("m="), "{err}");
    }
    for empty in [
        FoundryDiodeModel { pj: 0., ..sidewall },
        FoundryDiodeModel {
            jsw: 0.,
            cjp: 0.,
            ..sidewall
        },
    ] {
        let c = build(empty)?;
        assert_eq!(c.dc_residual(0., &[v])?, [0.]);
        assert_eq!(c.charges(&[v])?, [0.]);
    }
    Ok(())
}

#[test]
fn invalid_diode_area_and_multiplier_fail_before_stamping() {
    let check = |area, multiplier, key| {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let model = DiodeModel {
            rs: 1.,
            foundry: Some(crate::FoundryDiodeModel {
                area,
                multiplier,
                ..Default::default()
            }),
            ..Default::default()
        };
        let err = b.diode_model(p, GROUND, model).unwrap_err();
        assert!(err.to_string().contains(key), "{err}");
        assert!(b.devices.is_empty() && b.resistors.is_empty());
    };
    for v in [0., -1., f64::NAN, f64::INFINITY] {
        if v != 0. {
            check(v, 1., "area=");
        }
        check(0., v, "m=");
        check(1., v, "m=");
    }
    check(f64::MAX, 2., "area*m=");
    check(f64::MIN_POSITIVE, f64::MIN_POSITIVE, "area*m=");
}

#[test]
fn invalid_mos1_dimensions_fail_before_evaluation() {
    for v in [0., -1., f64::NAN, f64::INFINITY] {
        for key in ["w", "l"] {
            for boxed in [false, true] {
                let mut b = CircuitBuilder::new();
                let d = b.node("d");
                let mut m = Mos1::new(crate::MosType::Nmos, d, GROUND, GROUND, GROUND);
                if key == "w" {
                    m.w = v;
                } else {
                    m.l = v;
                }
                if boxed {
                    b.device(Box::new(m));
                } else {
                    b.named_mos1("m_bad", m);
                }
                let err = b.build().unwrap_err().to_string();
                assert!(err.contains(&format!("MOS1 {key}")), "{err}");
                assert!(boxed || err.contains("m_bad"), "{err}");
            }
        }
    }
}

#[test]
fn shooting_limits_foundry_and_mos1_junctions() -> Result<()> {
    use crate::MosType::{Nmos, Pmos};

    // Isolate each junction so another device cannot supply the limit.
    let check = |c: Circuit, forward: f64| {
        assert!(c.has_pn_junctions());
        let x = c.initial();
        let mut y = x.clone();
        let v = c.node("v").unwrap();
        y[v.0] = forward;
        let alpha = c.junction_damping(&x, &y);
        assert!(alpha > 0. && alpha < 1., "{alpha}");
        y[v.0] = -forward;
        assert_eq!(c.junction_damping(&x, &y), 1.);
    };
    for deck in [
        "D1 v 0 dm\n.model dm D(level=3 is=1e-14)",
        "D1 v 0 dm pj=1\n.model dm D(is=0 jsw=1e-14 rs=10 rsw=0)",
    ] {
        check(crate::parse_netlist(deck)?, 2.);
    }
    for (kind, forward) in [(Nmos, -2.), (Pmos, 2.)] {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        let (d, s) = if kind == Nmos {
            (v, GROUND)
        } else {
            (GROUND, v)
        };
        b.mos1(Mos1::new(kind, d, GROUND, s, GROUND));
        check(b.build()?, forward);
    }
    Ok(())
}

#[test]
fn zero_gmin_defaults_to_finite_switch_resistance() -> Result<()> {
    for form in ["conductance", "branch"] {
        let text = format!(
            "* off switches
Vctrl ctrl 0 0
Vs s 0 1
S1 s 0 ctrl 0 sm
W1 s 0 Vctrl wm
.model sm sw(vt=1)
.model wm csw(it=1)
.options gmin=0 switch={form}"
        );
        // Only the hierarchical reader accepts inline key/value switches.
        let inline = format!("{text}\nS2 s 0 ctrl 0 vt=1");
        let deck = crate::parse_spice_str(&inline, None)?;
        for (c, count) in [
            (crate::parse_netlist(&text)?, 2),
            (unsafe { deck.build_circuit()? }, 3),
        ] {
            let run = |workers| -> Result<_> {
                c.set_osdi_workers(workers);
                let output = (c.branch("vs").unwrap(), GROUND);
                let table = c.dc_sensitivity(output, &Backend::Auto)?;
                let point = &table.points[0];
                let mut bits = vec![point.output.re.to_bits()];
                for ((name, value), d) in table.parameters.iter().zip(&point.derivatives) {
                    if name.ends_with(".roff") {
                        assert_eq!(*value, 1e12);
                        assert!((d.re - 1e-24).abs() < 1e-38);
                        bits.push(d.re.to_bits());
                    }
                }
                assert_eq!(bits.len(), count + 1);
                Ok(bits)
            };
            assert_eq!(run(1)?, run(20)?);
        }
    }
    Ok(())
}

#[test]
fn prebound_switch_preserves_explicit_teraohm() -> Result<()> {
    for branch in [false, true] {
        let mut b = CircuitBuilder::new();
        b.set_netlist_gmin(1e-6)?;
        let ctrl = b.node("ctrl");
        let control = b.voltage(ctrl, GROUND, Source::Dc(0.));
        assert_eq!(b.switch_roff(None), 1e6);
        let sw = Switch {
            p: b.node("out"),
            n: GROUND,
            control: Some((control, GROUND)),
            ron: 1.,
            roff: b.switch_roff(Some(1e12)),
            threshold: 1.,
            hysteresis: 0.,
            on: false,
        };
        let i = if branch {
            b.branch_switch(sw).0
        } else {
            b.switch(sw)
        };
        assert_eq!(b.switches[i].roff, 1e12);
    }
    Ok(())
}

#[test]
fn inherited_file_current_matches_inline_waveform_and_overrides() -> Result<()> {
    use crate::Complex64;
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    // A caller with elaborated totals and one with raw file samples must
    // produce identical circuits for two instances of three copies.
    let wave = Source::Pwl(vec![(0., 6.), (2., 18.)]);
    let ac = Complex64::new(24., 0.);
    for invalid in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(b
            .named_current_scaled("x.i", GROUND, out, wave.clone(), ac, invalid)
            .is_err());
    }
    b.named_current_scaled("x.i", GROUND, out, wave, ac, 6.)?;
    let file = b.build()?;
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    let copies = SourceMultiplier::new(6.)?;
    let pins = [GROUND, out];
    let points = [(0., 1.), (2., 3.)];
    assert!(b
        .named_pwl_current("x.i", pins, &points, Some(f64::MAX), ac, copies)
        .is_err());
    assert!(b
        .named_pwl_current("x.i", pins, &[(0., f64::MAX)], None, ac, copies)
        .is_err());
    b.named_pwl_current("x.i", pins, &points, None, ac, copies)?;
    let raw = b.build()?;
    let mut deck = crate::parse_spice_str(
        "* inline equivalent
.subckt cell p
I 0 p PWL(0 1 2 3) AC 4 m=3
.ends
X out cell m=2
R out 0 1",
        None,
    )?;
    let inline = unsafe { deck.build_circuit()? };
    let run = |mut c: Circuit, workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap().0;
        let backend = &Backend::Auto;
        let mut values = vec![c.dc(1., backend)?[out]];
        for (p, value) in c
            .dc_sweep_values("X.I", &[1., 2., 3.], backend)?
            .iter()
            .zip([1., 2., 3.])
        {
            assert_eq!(p.value, value);
            assert_eq!(p.x[out], value * 6.);
            values.push(p.x[out]);
        }
        values.push(c.operating_point(None, Some(("x.i", -2.)), backend)?[out]);
        assert!(c.dc_sweep_values("x.i", &[f64::MAX], backend).is_err());
        values.push(c.dc(0., backend)?[out]);
        assert_eq!(values, [12., 6., 12., 18., -12., 6.]);
        let phasors = c.map_ac_frequencies(&[1.; 24], None, workers, backend, |p| p.x[out])?;
        assert_eq!(phasors, [ac; 24]);
        for phasor in phasors {
            values.extend([phasor.re, phasor.im]);
        }
        Ok(values.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let expected = run(inline.clone(), 1)?;
    assert_eq!(expected, run(inline, 20)?);
    assert_eq!(expected, run(file.clone(), 1)?);
    assert_eq!(expected, run(file, 20)?);
    assert_eq!(expected, run(raw.clone(), 1)?);
    assert_eq!(expected, run(raw, 20)?);
    assert!(deck.set_dc_source("x.i", f64::MAX).is_err());
    deck.set_dc_source("x.i", 5.)?;
    let c = unsafe { deck.build_circuit()? };
    assert_eq!(c.dc(0., &Backend::Auto)?[c.node("out").unwrap().0], 30.);
    Ok(())
}

#[test]
fn floating_kcl_keeps_cancelling_sources_on_one_node() -> Result<()> {
    use crate::{Config, Method, Simulator};
    let mut b = CircuitBuilder::new();
    let nodes = ["a", "b", "c"].map(|name| b.node(name));
    let r = 2_f64.powi(55);
    let h = 2_f64.powi(-30);
    for node in nodes {
        b.resistor(node, GROUND, r);
    }
    for pair in nodes.windows(2) {
        b.capacitor(pair[0], pair[1], h);
    }
    for i in [1., 1. / r, -1.] {
        b.current(GROUND, nodes[0], Source::Dc(i));
    }
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            osdi_workers,
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
        let mut bits = vec![];
        for t in [0., h] {
            sim.advance(t)?;
            let x = nodes.map(|n| sim.voltage(n));
            assert!((x.iter().sum::<f64>() - 1.).abs() < 1e-12, "{t} {x:?}");
            bits.extend(x.map(f64::to_bits));
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn modified_newton_rolls_back_a_divergent_chord_on_a_flat_segment() -> Result<()> {
    // In units of H, fresh Newton takes 0 -> 1024 -> 1023.5. The
    // residual drops from 1024 to 4, qualifying for reuse, but the
    // old unit slope sends the chord to 1020, where the slope is zero.
    const H: f64 = 1. / 262144.;
    struct Pwl {
        node: [Node; 1],
        plateau: f64,
    }
    impl DeviceEval for Pwl {
        fn nodes(&self) -> &[Node] {
            &self.node
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            let v = p.x[0];
            (s.f[0], s.jf[0]) = if v < 1012. * H {
                (v, 1.)
            } else if v < 1017. * H {
                let slope = (self.plateau - 1012. * H) / (5. * H);
                (1012. * H + slope * (v - 1012. * H), slope)
            } else if v < 1024. * H - (1028. * H - self.plateau) / 8. {
                (self.plateau, 0.)
            } else {
                (1028. * H + 8. * (v - 1024. * H), 8.)
            };
            Default::default()
        }
    }
    // At 1020 the residual either grows to 12 or shrinks to 2.
    // The latter needs rollback on the singular factorization itself.
    for plateau in [1012. * H, 1022. * H] {
        let mut builder = CircuitBuilder::new();
        let out = builder.node("out");
        builder.device(Box::new(Pwl {
            node: [out],
            plateau,
        }));
        let circuit = builder.build()?;
        let run = |workers, full_newton| -> Result<_> {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.workspace.lock().unwrap().full_newton = full_newton;
            let (x, _) = c.stage(1., &[0.], 1., &[1024. * H], &Backend::Sparse)?;
            Ok(x[0].to_bits())
        };
        let expected = run(1, true)?;
        assert_eq!(expected, (1023.5 * H).to_bits());
        for workers in [1, 20] {
            assert_eq!(run(workers, false)?, expected);
        }
    }
    Ok(())
}

#[test]
fn modified_newton_refreshes_on_slow_contraction_limiting_and_nonfinite_stamps() -> Result<()> {
    // The first step crosses a kink at 2 mV. With the new slope, one
    // correction and one verification solve suffice to finish the stage.
    struct Kink {
        node: [Node; 1],
        gain: f64,
        limit: bool,
    }
    impl DeviceEval for Kink {
        fn nodes(&self) -> &[Node] {
            &self.node
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            let v = p.x[0];
            s.f[0] = v;
            s.jf[0] = 1.;
            if v > 0.002 {
                // Keep the residual finite for the invalid derivative
                // case so a residual-only check cannot hide a bad stamp.
                if self.gain.is_finite() {
                    s.f[0] += self.gain * (v - 0.002);
                }
                s.jf[0] += self.gain;
            }
            crate::EvalFlags {
                limited: self.limit && p.enable_lim && v >= 0.004,
                ..Default::default()
            }
        }
    }

    for (gain, limit) in [(0.25, false), (0.001, true), (f64::NAN, false)] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.device(Box::new(Kink {
            node: [out],
            gain,
            limit,
        }));
        let c = b.build()?;
        for backend in [Backend::Auto, Backend::Sparse] {
            let result = c.factored_stage(1., &[0.], 1., &[0.004], &backend, &mut None);
            if gain.is_nan() {
                assert!(result.is_err());
                continue;
            }
            let (x, report) = result.map_err(|e| e.cause)?;
            assert_eq!(report.iterations, 3);
            assert!((x[0] - (0.004 + gain * 0.002) / (1. + gain)).abs() < 1e-15);
            if backend == Backend::Sparse {
                assert!(c.sparse_calls().1 >= 1);
            }
        }
    }
    Ok(())
}

#[test]
fn sparse_newton_ladder_preserves_dc_and_transient_bits() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let nodes: [Node; 4] = std::array::from_fn(|_| b.private_node());
    b.current(
        GROUND,
        nodes[0],
        Source::Pwl(vec![(0., 0.8), (1., 0.1), (2., 0.9)]),
    );
    for (i, &node) in nodes.iter().enumerate() {
        if i > 0 {
            b.resistor(nodes[i - 1], node, 0.7);
        }
        b.resistor(node, GROUND, 3.);
        b.diode(node, GROUND, 1e-7, 0.04);
        b.nonlinear_capacitor(NonlinearCapacitor::new(node, GROUND, 0.2, 0.05));
    }
    let circuit = b.build()?;
    // All four nodes, captured before workspace reuse. The last step
    // changes both the source direction and the integration coefficient.
    let expected = [
        [
            0x3fe31b988a5e8e4b,
            0x3fd8eb7ed38701c9,
            0x3fd183b709b123ce,
            0x3fcc666a033124b1,
        ],
        [
            0x3fe0fa3a5fe900d6,
            0x3fd6d1e0f14757f6,
            0x3fd064af5d87d102,
            0x3fcaed9e8e53702b,
        ],
        [
            0x3fd3a62837fa7c38,
            0x3fce6fd972b6a0ea,
            0x3fc8237bb4ed3b0d,
            0x3fc4f6325f354741,
        ],
        [
            0x3fe32113ea022ef3,
            0x3fd7bddaa14cd1ce,
            0x3fd016f97bcbb862,
            0x3fc98e52c186b31e,
        ],
    ];
    let bits = |x: &[f64]| nodes.map(|node| x[node.0].to_bits());
    let mut first_worker_trace: Option<Vec<[u64; 4]>> = None;
    for workers in [1, 20] {
        let c = circuit.worker_clone()?;
        c.set_osdi_workers(workers);
        let mut x = c.dc(0., &Backend::Sparse)?;
        let mut trace = vec![bits(&x)];
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        assert_eq!(bits(&x), expected[0]);
        #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
        for (g, w) in bits(&x).into_iter().zip(expected[0]) {
            assert!(g.abs_diff(w) <= 8, "dc drift > 8 ULP: {g} vs {w}");
        }
        let mut t = 0.;
        for (step, k) in [2., 2., 1.].into_iter().enumerate() {
            let mut history = c.charges_at(t, &x)?;
            for q in &mut history {
                *q *= k;
            }
            t += 1. / k;
            ALLOCATIONS.set(Some(0));
            let stage = c.factored_stage(t, &x, k, &history, &Backend::Sparse, &mut None);
            let count = ALLOCATIONS.take().unwrap();
            let (next, report) = stage.map_err(|e| e.cause)?;
            assert!(report.iterations > 3);
            trace.push(bits(&next));
            #[cfg(all(target_os = "linux", target_env = "gnu"))]
            assert_eq!(bits(&next), expected[step + 1]);
            #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
            for (g, w) in bits(&next).into_iter().zip(expected[step + 1]) {
                assert!(g.abs_diff(w) <= 8, "step {step} drift > 8 ULP: {g} vs {w}");
            }
            if step > 0 {
                // Only the owned solution, charge and flow leave the workspace.
                assert!(
                    count <= 3,
                    "{count} allocations at t={t}, {workers} workers"
                );
            }
            x = next;
        }
        if let Some(prev) = &first_worker_trace {
            assert_eq!(prev, &trace, "1T vs 20T bit-exact mismatch");
        } else {
            first_worker_trace = Some(trace);
        }
    }
    Ok(())
}

#[test]
fn only_early_transient_newton_can_skip_the_linear_residual() {
    use RankPolicy::{InteriorNewton, NonlinearNewton, Strict};
    let tran = Equation::Transient(1., &[]);
    for iter in 0..=4 {
        let step = Some(iter);
        assert_eq!(
            tran.rank_policy(true, true, step),
            if iter < 3 {
                InteriorNewton
            } else {
                NonlinearNewton
            }
        );
        assert_eq!(tran.rank_policy(true, false, step), NonlinearNewton);
        assert_eq!(tran.rank_policy(false, true, step), Strict);
        assert_eq!(
            Equation::Dc(DcTerms::CLEAN).rank_policy(true, true, step),
            NonlinearNewton
        );
        assert_eq!(
            Equation::Differentiated(&[]).rank_policy(true, true, step),
            Strict
        );
    }
    assert_eq!(tran.rank_policy(true, true, None), NonlinearNewton);
}

#[test]
fn sparse_activity_first_correction_preserves_zero_signs_without_allocation() -> Result<()> {
    const N: usize = 512;
    let mut a = Matrix::new(N);
    let mut values = [2.; N];
    values[1] = -2.;
    for (i, &d) in values.iter().enumerate() {
        a.add(i, i, d);
    }
    a.freeze();
    let mut rhs = [-0.; N];
    rhs[0] = 4.;
    for workers in [1, 20] {
        let mut f = Factorization::symbolic_sparse(&a, workers, &Default::default())?;
        let lu = f.sparse_numeric().unwrap();
        lu.factor_csc(&values)?;
        let mut x = Vec::with_capacity(N);
        ALLOCATIONS.set(Some(0));
        let result = lu.solve_csc_into(
            &a,
            &values,
            &rhs,
            workers,
            &mut x,
            RankPolicy::InteriorNewton,
        );
        let count = ALLOCATIONS.take();
        result?;
        assert_eq!(count, Some(0));
        for ((&v, &b), &d) in x.iter().zip(&rhs).zip(&values) {
            assert_eq!(v.to_bits(), (b / d).to_bits());
        }
    }
    Ok(())
}

#[test]
fn sparse_newton_reuses_compensated_residual_and_correction() -> Result<()> {
    // The first substitution rounds away the small voltage in row 0.
    // The homogeneous second equation then needs a compensated correction.
    let tiny = 2_f64.powi(-60);
    let mut a = Matrix::new(2);
    a.add(0, 0, 1.);
    a.add(0, 1, 1.);
    a.add(1, 0, 1.);
    a.add(1, 1, tiny);
    a.freeze();
    for workers in [1, 20] {
        let mut factors = Factorization::symbolic_sparse(&a, workers, &Default::default())?;
        let csc = [1., 1., 1., tiny];
        let mut x = Vec::new();
        for direct in [false, true] {
            for (step, drive) in [1., -2., 0.5].into_iter().enumerate() {
                let rhs = [drive, 0.];
                let lu = factors.sparse_numeric().unwrap();
                lu.update_stage(&a, direct.then_some(&csc), step, None)?;
                let mut raw = rhs;
                lu.solve(&mut raw, &mut [0.; 2]);
                assert_eq!(raw[0], 0.);
                if direct {
                    // On the same stamp only the interior solve can skip
                    // refinement. A strict RHS must still get it below.
                    lu.solve_csc_into(
                        &a,
                        &csc,
                        &rhs,
                        workers,
                        &mut x,
                        RankPolicy::InteriorNewton,
                    )?;
                    assert_eq!(x, raw);
                }
                ALLOCATIONS.set(Some(0));
                if direct {
                    lu.solve_csc_into(&a, &csc, &rhs, workers, &mut x, RankPolicy::Strict)?;
                } else {
                    x = factors.solve_checked_into(&a, &rhs, x)?.0;
                }
                let count = ALLOCATIONS.take();
                if step > 0 {
                    assert_eq!(count, Some(0));
                }
                assert_eq!(x[0].to_bits(), (-tiny * drive).to_bits());
                assert_eq!(x[1].to_bits(), drive.to_bits());
            }
        }
    }
    Ok(())
}

#[test]
fn sparse_newton_parallel_reductions_reuse_workspace() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.private_node();
    b.resistor(rail, GROUND, 1.);
    b.diode(rail, GROUND, 1e-8, 0.03);
    // One-way coupling splits both substitution and residual assembly
    // into fixed 256-term segments on the same row.
    for i in 0..2560 {
        let p = b.private_node();
        b.resistor(p, GROUND, 1.);
        b.capacitor(p, GROUND, 0.25);
        b.current(GROUND, p, Source::Dc(0.5 + 0.01 * (i % 7) as f64));
        b.vccs(GROUND, rail, p, GROUND, 0.001);
    }
    let circuit = b.build()?;
    let mut reference = Vec::new();
    for workers in [1, 20] {
        let c = circuit.worker_clone()?;
        c.set_osdi_workers(workers);
        let mut trace = Vec::new();
        let dc = c.dc(0., &Backend::Sparse)?;
        trace.extend(dc.iter().map(|v| v.to_bits()));
        let zero = c.initial();
        for (step, k) in [1., 2., 1.].into_iter().enumerate() {
            ALLOCATIONS.set(Some(0));
            let stage = c.factored_stage(1., &zero, k, &zero, &Backend::Sparse, &mut None);
            let count = ALLOCATIONS.take();
            let (x, report) = stage.map_err(|e| e.cause)?;
            assert!(report.iterations > 3);
            if step > 0 {
                // No prepared devices here, only the solution escapes.
                assert_eq!(count, Some(1), "{workers} workers, k={k}");
            }
            trace.extend(x.iter().map(|v| v.to_bits()));
        }
        if workers == 1 {
            reference = trace;
        } else {
            assert_eq!(trace, reference);
        }
    }
    Ok(())
}

#[test]
fn modified_newton_preserves_driven_replay() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let out = b.node("out");
    b.resistor(rail, GROUND, 1.);
    b.l2e(SsL2e::new(rail, out, GROUND, 50., Coupling::Lumped));
    b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 1., 0.1));
    let c = b.build()?;
    for backend in [Backend::Auto, Backend::Sparse] {
        let run = |full_newton| -> Result<_> {
            let c = c.worker_clone()?;
            c.workspace.lock().unwrap().full_newton = full_newton;
            let mut history = vec![0.; c.initial().len()];
            history[out.0] = 1e-4;
            let (x, _) = c.stage(1., &c.initial(), 1., &history, &backend)?;
            assert!(x[out.0] > 0.);
            Ok((
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                c.sparse_calls(),
            ))
        };
        assert_eq!(run(true)?, run(false)?);
    }
    Ok(())
}

#[test]
fn modified_newton_keeps_parallel_charge_order_across_step_changes() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    // Fill all twenty evaluation partitions on the same physical row.
    for _ in 0..20 * 128 {
        b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 1e-4, 1e-6));
    }
    let c = b.build()?;
    let run = |workers, backend| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let mut trace = Vec::new();
        for k in [1., 2., 0.5, 1.] {
            let (x, metrics) = c.stage(1., &[0.], k, &[1e-4], &backend)?;
            assert_eq!(metrics.reused_factor, backend == Backend::Sparse);
            let q = 2560. * x[0] * (1e-4 + 1e-6 * x[0] * x[0]);
            assert!((x[0] + k * q - 1e-4).abs() < 1e-16);
            trace.push(x[0].to_bits());
        }
        Ok(trace)
    };
    for backend in [Backend::Sparse, Backend::Auto] {
        assert_eq!(run(1, backend.clone())?, run(20, backend)?);
    }
    Ok(())
}

fn compare_modified_newton(circuit: Circuit, out: Node, end: f64) -> Result<(f64, f64)> {
    use crate::{Config, Method, Simulator};
    let run = |backend, osdi_workers, full_newton| -> Result<_> {
        let config = Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: 0.01,
            max_step: 0.01,
            backend,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], false)?;
        sim.circuit.workspace.lock().unwrap().full_newton = full_newton;
        let before = sim.circuit.sparse_calls();
        let mut trace = vec![];
        let mut range = (f64::INFINITY, f64::NEG_INFINITY);
        while sim.time < end {
            let step = sim.step(end)?.0;
            range.0 = range.0.min(step.last[out.0]);
            range.1 = range.1.max(step.last[out.0]);
            trace.push(step.end.to_bits());
            for values in [
                &step.stage[..],
                &step.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                trace.extend(values.iter().map(|v| v.to_bits()));
            }
        }
        let calls = sim.circuit.sparse_calls();
        Ok((trace, (calls.0 - before.0, calls.1 - before.1), range))
    };
    // Small automatic solves feed bit-exact trajectory and periodic
    // output contracts. Check every stage and accepted history value.
    let dense = run(Backend::Auto, 1, true)?;
    assert!(dense == run(Backend::Auto, 20, false)?);
    let (baseline, full, _) = run(Backend::Sparse, 1, true)?;
    let (trace, calls, range) = run(Backend::Sparse, 1, false)?;
    let (parallel, parallel_calls, _) = run(Backend::Sparse, 20, false)?;
    assert!(trace == parallel);
    assert_eq!(calls, parallel_calls);
    assert_eq!(trace.len(), baseline.len());
    let mut peak = 0_f64;
    for (&a, &b) in trace.iter().zip(&baseline) {
        let (a, b) = (f64::from_bits(a), f64::from_bits(b));
        assert!(a.is_finite() && b.is_finite());
        peak = peak.max((a - b).abs());
    }
    eprintln!("full {full:?} modified {calls:?} peak={peak:e} range={range:?}");
    assert!(peak < 1e-11, "peak error {peak:e}");
    assert!(
        calls.1 * 5 < full.1 * 4 && calls.0 + calls.1 < full.0 + full.1,
        "{calls:?} vs {full:?}"
    );
    Ok(range)
}

fn switching_gate(b: &mut CircuitBuilder) -> Node {
    let gate = b.node("gate");
    b.voltage(
        gate,
        GROUND,
        Source::Pwl(vec![(0., 0.), (1e-9, 1.2), (2e-9, 1.2), (3e-9, 0.)]),
    );
    gate
}

fn check_switching_trace(circuit: Circuit, out: Node, expected: u64) -> Result<()> {
    use crate::{Config, Method, Simulator};
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: 2.5e-10,
            max_step: 2.5e-10,
            backend: Backend::Sparse,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let mut bits = Vec::new();
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        while sim.time < 4e-9 {
            let step = sim.step(4e-9)?.0;
            assert!(step.end - step.start <= sim.config.max_step);
            low = low.min(step.last[out.0]);
            high = high.max(step.last[out.0]);
            bits.push(step.end.to_bits());
            for values in [
                &step.stage[..],
                &step.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                bits.extend(values.iter().map(|v| v.to_bits()));
            }
        }
        assert!(low < 0.1 && high > 0.6);
        Ok(bits)
    };
    let serial = run(1)?;
    assert_eq!(serial, run(20)?);
    // Pin the complete trajectory with the realized step cap.
    let mut digest = crate::fingerprint::Digest::new();
    digest.words(&serial);
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    assert_eq!(digest.0, expected);
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    let _ = (digest.0, expected);
    Ok(())
}

#[test]
fn switching_diode_transient_bits() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = switching_gate(&mut b);
    let out = b.node("out");
    b.current(GROUND, out, Source::Dc(5e-4));
    b.diode_with_capacitance(
        out,
        GROUND,
        1e-14,
        0.026,
        DiodeCapacitance::new(2e-13, 0.8, 0.5, 0.5, 1e-10)?,
    );
    b.switch(Switch {
        p: out,
        n: GROUND,
        control: Some((gate, GROUND)),
        ron: 100.,
        roff: 1e9,
        threshold: 0.6,
        hysteresis: 0.05,
        on: false,
    });
    check_switching_trace(b.build()?, out, 0x5137_883c_2b52_3970)
}

#[test]
fn resistive_mos_bank_matches_raw_terminal_stamps() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    let out = b.node("out");
    b.capacitor(out, GROUND, 1e-12);
    b.resistor(gate, GROUND, 1e3);
    for i in 0..9 {
        let mut m = Mos1::new(crate::MosType::Nmos, out, gate, GROUND, GROUND);
        m.cox = 0.;
        m.cj = 0.;
        m.cgdo = 0.;
        m.cgso = 0.;
        m.cgbo = 0.;
        m.multiplier = 1. + f64::from(i);
        b.mos1(m);
    }
    let c = b.build()?;
    assert!(!c.core.traits.nl_charge);
    let mut w = c.workspace.lock().unwrap();
    for x in [[1., 0.4], [0., -0.02], [0.8, 0.]] {
        let eq = Equation::Transient(1e9, &[0., 0.]);
        w.stamp(&c, 0., &x, eq);
        let matrix: Vec<_> = w.matrix.value_bits().collect();
        let rhs = w.rhs.clone();
        let flow = c.prepared_balance(&mut w, 0., &x)?.flow;
        w.stamp_newton(&c, 0., &x, eq, None, false);
        assert!(matrix.into_iter().eq(w.matrix.value_bits()));
        assert!(rhs.iter().zip(&w.rhs).all(|(a, b)| a.to_bits() == b.to_bits()));
        let actual = c.prepared_balance(&mut w, 0., &x)?.flow;
        assert!(flow.iter().zip(actual).all(|(a, b)| a.to_bits() == b.to_bits()));
    }
    Ok(())
}

#[test]
fn small_mos_stage_matches_full_newton_and_rejects_device_charge() -> Result<()> {
    for cap in [0., 1e-15] {
        let mut builder = CircuitBuilder::new();
        let gate = builder.node("gate");
        let out = builder.node("out");
        builder.voltage(gate, GROUND, Source::Dc(1.));
        builder.capacitor(out, GROUND, 1e-12);
        let mut mos = Mos1::new(crate::MosType::Nmos, out, gate, GROUND, GROUND);
        mos.cox = 0.;
        mos.cj = cap;
        mos.cgdo = 0.;
        mos.cgso = 0.;
        mos.cgbo = 0.;
        mos.multiplier = 3.;
        builder.mos1(mos);
        let c = builder.build()?;
        let t = 1e-12;
        let k = 1. / t;
        for v in [0.4, -0.02] {
            let x = [1., v, 0.];
            let history = [0., v, 0.];
            let (expected, full) = c.newton(
                t,
                &x,
                Equation::Transient(k, &history),
                &Backend::Auto,
                &mut None,
                &AtomicBool::new(false),
            ).map_err(|e| e.cause)?;
            let stage = c.mos_stage(t, &x, k, &history);
            if cap != 0. {
                assert!(stage.is_none());
                continue;
            }
            let (actual, report) = stage.unwrap();
            assert_eq!(report.iterations, full.iterations);
            let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
            assert_eq!(bits(actual), bits(expected));
            let a = report.balance.unwrap();
            let b = full.balance.unwrap();
            assert_eq!(bits(a.flow), bits(b.flow));
            assert_eq!(bits(a.builtin_charge), bits(b.builtin_charge));
        }
    }
    Ok(())
}

#[test]
fn switching_mos1_transient_bits() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = switching_gate(&mut b);
    let out = b.node("out");
    let dd = b.node("dd");
    b.voltage(dd, GROUND, Source::Dc(1.2));
    // Fill all 20 evaluation partitions, sharing the same output row.
    for _ in 0..10 * 128 {
        b.mos1(Mos1::new(crate::MosType::Pmos, out, gate, dd, dd));
        b.mos1(Mos1::new(crate::MosType::Nmos, out, gate, GROUND, GROUND));
    }
    b.capacitor(out, GROUND, 1e-10);
    check_switching_trace(b.build()?, out, 0x9cb3_e52e_8b9a_f56c)
}

#[test]
fn modified_newton_switching_diode() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let gate = b.node("gate");
    b.voltage(
        gate,
        GROUND,
        Source::Pwl(vec![(0., 0.), (1., 0.), (1.2, 1.), (3., 1.), (3.2, 0.)]),
    );
    b.current(GROUND, out, Source::Dc(0.5));
    b.diode(out, GROUND, 1e-10, 0.026);
    b.capacitor(out, GROUND, 1.);
    b.switch(Switch {
        p: out,
        n: GROUND,
        control: Some((gate, GROUND)),
        ron: 0.25,
        roff: 1e6,
        threshold: 0.5,
        hysteresis: 0.01,
        on: false,
    });
    b.ic(out, 0.5);
    let (low, high) = compare_modified_newton(b.build()?, out, 5.)?;
    assert!(low < 0.13 && high > 0.56);
    Ok(())
}

#[test]
fn modified_newton_nonlinear_lc_oscillator() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.inductor(out, GROUND, 1.);
    b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 1., 0.1));
    b.ic(out, 0.8);
    let (low, high) = compare_modified_newton(b.build()?, out, 14.)?;
    assert!(low < -0.79 && high > 0.79);
    Ok(())
}

#[test]
fn dense_ladder_reuses_only_identical_tran_stamps() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let mut prev = GROUND;
    for i in 0..12 {
        let node = b.private_node();
        b.resistor(prev, node, 100.);
        if i % 2 == 0 {
            b.capacitor(node, GROUND, 1e-12);
        } else {
            b.capacitor(GROUND, node, 1e-12);
        }
        prev = node;
    }
    let c = b.build()?;
    assert!(c.history_capacitors().is_empty());
    let run = |workers, policy| -> Result<_> {
        let mut circuit = c.worker_clone()?;
        circuit.set_osdi_workers(workers);
        circuit.sparse_lu_mode = policy;
        let mut state = vec![0.; 12];
        let mut trace = Vec::new();
        for (i, k) in [1e10, 1e10, 2e10, 2e10, 1e10].into_iter().enumerate() {
            let mut history: Vec<_> = state.iter().map(|v| v * (k * 1e-12)).collect();
            history[prev.0] += (i + 1) as f64 * 1e-4;
            let (x, m) = circuit.stage(0., &state, k, &history, &Backend::Auto)?;
            assert_eq!(
                m.reused_factor,
                policy == crate::SparseLuMode::CrossStageRefactor && matches!(i, 1 | 3)
            );
            assert!(x[prev.0] > 0.);
            trace.extend(x.iter().map(|v| v.to_bits()));
            state = x;
        }
        Ok(trace)
    };
    let full = run(1, crate::SparseLuMode::FullFactorPerStage)?;
    for workers in [1, 20] {
        assert_eq!(full, run(workers, crate::SparseLuMode::CrossStageRefactor)?);
    }
    Ok(())
}

#[test]
fn charge_history_keeps_shared_and_floating_branches() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, bias, other] = ["a", "bias", "other"].map(|name| b.node(name));
    b.capacitor(a, GROUND, 1e-12);
    b.capacitor(bias, GROUND, 2e-12);
    b.capacitor(bias, other, 3e-12);
    let c = b.build()?;
    assert_eq!(
        c.history_capacitors(),
        &[(bias, GROUND, 2e-12), (bias, other, 3e-12)]
    );
    assert!(c.history_storage_row(a.0));
    assert!(!c.history_storage_row(bias.0));
    Ok(())
}

#[test]
fn linear_sparse_checks_conductance_on_switch_and_replay() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.capacitor(out, GROUND, 0.5);
    let switch = b.switch(Switch {
        p: out,
        n: GROUND,
        control: None,
        ron: 0.25,
        roff: 8.,
        threshold: 1.,
        hysteresis: 0.,
        on: false,
    });
    let off = b.build()?;
    let mut on = off.clone();
    on.switch_mut(switch).on = true;
    // Both snapshots share the workspace. Only the RHS changes on
    // the second call, then only G changes, then we replay the first.
    for (c, rhs, g, reused) in [
        (&off, 1., 0.125, false),
        (&off, 2., 0.125, true),
        (&on, 2., 4., false),
        (&off, 1., 0.125, false),
    ] {
        let (x, metrics) = c.stage(0., &[0.], 2., &[rhs], &Backend::Sparse)?;
        assert_eq!(metrics.reused_factor, reused);
        assert!((x[0] - rhs / (1. + g)).abs() < 1e-15);
    }
    assert_eq!(off.sparse_calls(), (1, 2));
    Ok(())
}

#[test]
fn compact_gear_retry_and_replay_keep_one_symbolic_plan() -> Result<()> {
    use crate::{Config, Method, Simulator, SparseLuMode};
    let mut b = CircuitBuilder::new();
    // At h = previous_h = 1, Gear's k = 1.5 cancels the conductance.
    // The initial Euler step and the shorter retry are nonsingular.
    let x = b.node("x");
    b.vccs(x, GROUND, x, GROUND, -1.5);
    b.capacitor(x, GROUND, 1.);
    let mut last = GROUND;
    for _ in 0..12 {
        let node = b.private_node();
        b.resistor(last, node, 1.);
        last = node;
    }
    b.capacitor(last, GROUND, 1.);
    b.current(
        GROUND,
        last,
        Source::Pwl(vec![(0., 0.), (2., 0.), (2.5, 1.)]),
    );
    let circuit = b.build()?;
    let run = |osdi_workers, sparse_lu_mode| -> Result<_> {
        let config = Config {
            method: Method::Gear2,
            backend: Backend::Sparse,
            initial_step: 1.,
            max_step: 1.,
            osdi_workers,
            sparse_lu_mode,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        assert_eq!(sim.step(1.)?.0.method, Method::BackwardEuler);
        assert_eq!(sim.time, 1.);
        let mark = sim.snapshot()?;
        let replay = |sim: &mut Simulator| -> Result<_> {
            let mut trace = Vec::new();
            let mut restarted = false;
            while sim.time < 2.1 {
                let step = sim.step(2.1)?.0;
                if step.start == 1. {
                    assert_eq!(sim.stats.rejection_reasons.newton, 1);
                    assert_eq!(step.end, 1.25);
                }
                if step.start == 2. {
                    assert_eq!(step.method, Method::BackwardEuler);
                    restarted = true;
                } else {
                    assert_eq!(step.method, Method::Gear2);
                }
                trace.extend([step.end.to_bits(), sim.stats.rejected]);
                for field in [&sim.x[..], sim.accepted_charge(), sim.accepted_qdot()] {
                    trace.extend(field.iter().map(|x| x.to_bits()));
                }
            }
            assert!(restarted && sim.voltage(last) > 0.);
            trace.push(sim.trajectory_hash);
            Ok(trace)
        };
        let first = replay(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(first, replay(&mut sim)?);
        if sparse_lu_mode == SparseLuMode::CrossStageRefactor {
            let mut workspace = sim.circuit.workspace.lock().unwrap();
            let factor = workspace.sparse.sparse[0]
                .as_mut()
                .unwrap()
                .factorization
                .sparse_numeric()
                .unwrap();
            assert!(factor.is_compact());
            // Per-plan counters span the initial Euler step, both failed
            // trials and the restore. Only successful loads are counted.
            assert_eq!(factor.stats().factor_calls, 3);
            assert!(factor.stats().refactor_calls > 0);
        }
        Ok(first)
    };
    let fresh = run(1, SparseLuMode::FullFactorPerStage)?;
    for workers in [1, 20] {
        assert_eq!(fresh, run(workers, SparseLuMode::CrossStageRefactor)?);
    }
    Ok(())
}

#[test]
fn linear_sparse_rematches_and_recovers_after_singular_stage() -> Result<()> {
    // G + kC = [[k, 2], [2, k]]. The maximum product match swaps
    // rows below k=2. At k=2 the equations become dependent.
    let mut b = CircuitBuilder::new();
    let (p, q) = (b.node("p"), b.node("q"));
    for (i, j) in [(p, q), (q, p)] {
        b.capacitor(i, GROUND, 1.);
        b.vccs(i, GROUND, j, GROUND, 2.);
    }
    let circuit = b.build()?;
    let stage = |k| circuit.stage(0., &[0.; 2], k, &[1., 0.], &Backend::Sparse);
    for (step, k) in [1., 4., 3., 2., 2., 4., 4.].into_iter().enumerate() {
        if k == 2. {
            assert!(stage(k).is_err());
            continue;
        }
        let (x, metrics) = stage(k)?;
        assert_eq!(metrics.reused_factor, step == 6);
        let denom = k * k - 4.;
        assert!((x[0] - k / denom).abs() < 1e-15);
        assert!((x[1] + 2. / denom).abs() < 1e-15);
    }
    assert_eq!(circuit.sparse_calls(), (3, 1));
    Ok(())
}

#[test]
fn dense_retry_promotes_the_newton_pattern_only_once() -> Result<()> {
    // The driven row pivots ahead of x=0. Dense elimination leaves a
    // tiny nonzero x, which has unit componentwise backward error.
    let mut builder = CircuitBuilder::new();
    let x = builder.node("x");
    let y = builder.node("y");
    builder.resistor(x, GROUND, 1.);
    builder.vccs(y, GROUND, x, GROUND, 1.7);
    builder.vccs(y, GROUND, y, GROUND, 0.3);
    let c = builder.build()?;
    let mut w = c.workspace.lock().unwrap();
    let eq = Equation::Dc(DcTerms::CLEAN);
    w.stamp(&c, 0., &[0., 0.], eq);
    w.rhs[y.0] = 1.;
    for (call, iter) in [0, 1, 0, 1].into_iter().enumerate() {
        let (values, metrics) = w.solve_iteration(
            eq,
            &Backend::Auto,
            iter,
            true,
            Default::default(),
            &mut None,
        )?;
        assert_eq!(values[x.0], 0.);
        assert_eq!(metrics.sparse_fallback, call == 0);
        assert_eq!(w.sparse.sparse[0].is_none(), call == 0);
    }
    assert_eq!(w.timing.dense_fallbacks, 1);
    assert_eq!(w.lu_calls, (2, 2));
    Ok(())
}

#[test]
fn midpoint_reuses_verified_charge_and_flow_only_for_current_sample() -> Result<()> {
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

    let calls = Arc::new(AtomicUsize::new(0));
    let mut b = CircuitBuilder::with_mock_resistor()?;
    let p = b.node("p");
    b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 25.)?;
    b.capacitor(p, GROUND, 2.);
    let counter = calls.clone();
    b.smooth_current(p, GROUND, move |_| {
        counter.fetch_add(1, Relaxed);
        (0., 0.)
    });
    let c = b.build()?;
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        for (t, v, intervene, hit) in [
            (0., 0., false, true),
            (-0., 0., false, false),
            (0., -0., false, false),
            (0., 0.25, false, false),
            (0., 0., true, false),
        ] {
            let (_, report) = c
                .factored_stage(0., &[0.], 1., &[0.], &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            assert!(report.balance.as_ref().unwrap().generation.is_some());
            if intervene {
                c.flow(1., &[0.5])?;
                // Returning to the original point cannot restore the old generation.
                c.flow(0., &[0.])?;
            }
            let before = calls.load(Relaxed);
            let mut flow = FlowScratch::default();
            let mut q = [f64::NAN];
            c.stage_history(t, &[v], report, &mut q, Some(&mut flow), |_, q| q)?;
            assert_eq!(calls.load(Relaxed) - before, usize::from(!hit));
            assert_eq!(q[0].to_bits(), c.charges_at(t, &[v])?[0].to_bits());
            assert_eq!(flow.r[0].to_bits(), c.flow(t, &[v])?[0].to_bits());
        }
    }
    Ok(())
}

#[test]
fn endpoint_uses_builtin_charge_at_the_requested_time() -> Result<()> {
    struct ClockCharge([Node; 2]);
    impl DeviceEval for ClockCharge {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            s.q.copy_from_slice(&[p.time, -p.time]);
            crate::EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, GROUND, 1.);
    b.device(Box::new(ClockCharge([p, GROUND])));
    let c = b.build()?;
    let x = [0.];
    let time = 1_f64;
    let report = StageReport {
        floating_groups: Vec::new(),
        jump_rates: None,
        iterations: 1,
        metrics: Metrics::default(),
        balance: Some(VerifiedBalance {
            time,
            total_charge: None,
            builtin_charge: c.charges_at(time, &x)?,
            flow: vec![0.],
            bound_step: f64::INFINITY,
            generation: None,
            refreshed_generation: None,
            probe: None,
        }),
    };
    let end = time.next_up();
    let sample = c.sample_endpoint(end, &x, report, true)?;
    assert_eq!(sample.charge, [end]);
    assert!(sample.native_truncation.is_none());
    Ok(())
}

#[test]
fn rf_termination_damps_transient_lc_mode() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.capacitor(p, GROUND, 1e-9);
    let branch = b.inductor(p, GROUND, 1e-6);
    b.rf_port(p, GROUND, 50., 0.)?;
    let c = b.build()?;
    let zero = vec![0.; c.physical_unknowns()];
    let mut step = zero.clone();
    step[p.0] = 1.;
    step[branch.0] = 0.01;
    assert!(!c.needs_ringing_probe(&zero, &step, 1e-9, |i| i == p.0));
    assert!(c.needs_ringing_probe(&zero, &step, 1e-6, |i| i == p.0));
    Ok(())
}

struct CountingAllocator;
thread_local! {pub(crate) static ALLOCATIONS: Cell<Option<usize>> = const {Cell::new(None)};}
#[global_allocator]
static ALLOCATOR: CountingAllocator = CountingAllocator;
unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let _ = ALLOCATIONS.try_with(|count| {
            if let Some(n) = count.get() {
                count.set(Some(n + 1));
            }
        });
        // SAFETY: forward the original layout to the system allocator.
        unsafe { System.alloc(layout) }
    }
    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        // SAFETY: every allocation above came from System with this layout.
        unsafe { System.dealloc(p, layout) }
    }
}

#[test]
fn native_step_images_reuse_storage_without_overwriting_saved_history() -> Result<()> {
    let mut deck = crate::parse_spice_str(
        "snapshot\n.model dut mos4\nM1 d g 0 0 dut\nVd d 0 0.1\nVg g 0 0.2",
        None,
    )?;
    deck.libraries.push(crate::mock_fixture::mock_mos().into());
    let c = unsafe { deck.build_circuit()? };
    let saved = c.native_snapshot();
    let epoch = saved.as_ref().unwrap()[0].1.epoch();
    c.charges_at(1., &c.initial())?;
    // Warm both slots while retaining an older checkpoint.
    let mut accepted = c.native_snapshot();
    c.native_restore(&accepted)?;
    accepted = c.native_snapshot();
    assert_ne!(accepted.as_ref().unwrap()[0].1.epoch(), epoch);
    ALLOCATIONS.with(|count| count.set(Some(0)));
    for _ in 0..32 {
        c.native_restore(&accepted)?;
        accepted = c.native_snapshot();
    }
    assert_eq!(ALLOCATIONS.with(|count| count.take()), Some(0));
    c.native_restore(&saved)?;
    assert_eq!(c.native_snapshot().unwrap()[0].1.epoch(), epoch);
    Ok(())
}

#[test]
fn source_edge_time_counts_starts_before_stop_without_clipping() -> Result<()> {
    for wave in [
        "PULSE(0 1 3 4 1 2 10)",
        "PWL(0 0 3 0 7 1 9 1 10 0)",
        "PWL(0 0 4 1 6 1 7 0) r=0 td=3",
    ] {
        let c = crate::parse_netlist(&format!("V1 p 0 {wave}"))?;
        assert_eq!(c.min_source_edge_time_before(3.), f64::INFINITY);
        assert_eq!(c.min_source_edge_time_before(4.), 4.);
        assert_eq!(c.min_source_edge_time_before(9.), 4.);
        assert_eq!(c.min_source_edge_time_before(9.5), 1.);
        assert_eq!(c.min_source_edge_time(), 1.);
    }
    Ok(())
}

#[test]
fn issue_2099_single_shot_pulse_returns_low_after_seven_ns() -> Result<()> {
    let c = crate::parse_netlist("V1 p 0 PULSE(0 1 0 1n 1n 5n)")?;
    let Source::Pulse(pulse) = c.core.sources[0].2 else { unreachable!() };
    for period in [pulse.period, f64::INFINITY] {
        let p = PulseWaveform { period, ..pulse };
        assert_eq!(p.fall_end(), p.rise + p.width + p.fall);
        let wave = Source::Pulse(p);
        assert_eq!(wave.value(5e-9), 1.);
        assert!((wave.value(6.5e-9) - 0.5).abs() < 1e-14);
        assert_eq!(wave.value(7e-9_f64.next_up()), 0.);
        assert_eq!(wave.value(8e-9), 0.);
    }
    Ok(())
}

#[test]
fn pulse_filling_period_rounds_to_the_cycle_boundary() -> Result<()> {
    let line = "V1 p 0 PULSE(0 1 0 1n 1n 8n 10n)";
    let deck = crate::parse_spice_str(&format!("clock\n{line}\n.tran 1p 20n"), None)?;
    for c in [crate::parse_netlist(line)?, unsafe {
        deck.build_circuit()?
    }] {
        assert!(c.forcing_repeats(0., 10e-9));
        assert_eq!(c.min_source_interval(), 1e-9);
        let source = &c.core.sources[0].2;
        assert_eq!(source.value(10e-9), 0.);
        assert_eq!(c.next_break(10e-9), Some(10e-9 + 1e-9));
    }
    let clipped = crate::parse_netlist(&line.replace("8n", "8.000001n"))?;
    let source = &clipped.core.sources[0].2;
    assert!(source.value(10e-9_f64.next_down()) > 0.);
    assert_eq!(source.value(10e-9), 0.);
    Ok(())
}

#[test]
fn adjacent_pwl_corner_after_stop_or_independent_source() -> Result<()> {
    let stop = 1e-7_f64;
    let edge = stop.next_up();
    for split in [true, false] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1e3);
        b.capacitor(out, GROUND, 5e-12);
        b.current(
            GROUND,
            out,
            Source::Pwl(vec![(0., 0.), (edge, 0.), (2e-7, 1e-3)]),
        );
        if !split {
            b.current(
                GROUND,
                out,
                Source::Pwl(vec![(0., 0.), (stop, 0.), (2e-7, 1e-3)]),
            );
        }
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = crate::Config {
                initial_step: 5e-12,
                max_step: 5e-10,
                method: crate::Method::SpiceTrap,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = crate::Simulator::new(c.clone(), config, vec![], true)?;
            if split {
                sim.advance(stop)?;
                assert_eq!(sim.time, stop);
            }
            sim.advance(1.1e-7)?;
            assert!(sim.stats.min_accepted > 1e-16);
            assert!(sim.x[out.0] > 0.05);
            Ok(sim.trajectory_hash)
        };
        let reference = run(1)?;
        assert_eq!(run(4)?, reference);
        assert_eq!(run(8)?, reference);
    }
    for points in [
        vec![(0., 0.), (stop, 0.), (edge, 1.)],
        vec![(0., 0.), (edge, 0.), (edge, 1.)],
    ] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        b.current(out, GROUND, Source::Pwl(points));
        let c = b.build()?;
        assert_eq!(c.next_transient_break(stop, 1., 1e-20), Some(edge));
    }
    Ok(())
}

#[test]
fn driven_replay_keeps_the_pwl_corner_one_ulp_after_a_stop() -> Result<()> {
    let stop = 1e-7_f64;
    let edge = stop.next_up();
    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    b.resistor(pad, GROUND, 1e3);
    b.l2e(SsL2e::new(GROUND, pad, GROUND, 50., Coupling::Pin4));
    b.current(
        GROUND,
        pad,
        Source::Pwl(vec![(0., 0.), (edge, 0.), (2e-7, 1e-3)]),
    );
    let mut sim = crate::Simulator::new(b.build()?, crate::Config::default(), vec![], true)?;
    sim.advance(stop)?;
    assert_eq!(sim.time, stop);
    assert_eq!(sim.step(2e-7)?.0.end, edge);
    Ok(())
}

#[test]
fn adjacent_pulse_and_continuous_fixed_corner_merge_in_either_order() -> Result<()> {
    let early = 1_f64;
    let late = early.next_up();
    for (pulse, fixed) in [(early, late), (late, early)] {
        let merged = |wave: &str| -> Result<_> {
            let c = crate::parse_netlist(&format!(
                "I1 0 p PULSE(0 1 {pulse} 1 1 1 8)\nI2 0 p {wave}\nR1 p 0 1"
            ))?;
            assert_eq!(c.next_break(0.), Some(early));
            let run = |adaptive, osdi_workers| -> Result<_> {
                let cfg = crate::Config {
                    method: crate::Method::SpiceTrap,
                    initial_step: 2.,
                    max_step: 2.,
                    adaptive,
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = crate::Simulator::new(c.clone(), cfg, vec![], true)?;
                let end = sim.step(2.)?.0.end;
                Ok((end, sim.trajectory_hash))
            };
            assert_eq!(run(false, 1)?.0, early);
            let result = run(true, 1)?;
            assert_eq!(result, run(true, 20)?);
            Ok(result.0)
        };
        assert_eq!(merged(&format!("PWL(0 0 {fixed} 1)"))?, late);
        assert_eq!(merged(&format!("SIN(0 1 0.01 {fixed})"))?, late);
        assert_eq!(merged(&format!("AM(1 1 1 0.01 0.01 {fixed} 0 90)"))?, early);
        assert_eq!(
            merged(&format!("PWL(0 0 {fixed} 1 {} 0)", late.next_up()))?,
            early
        );
    }
    Ok(())
}

#[test]
fn coincident_pulse_end_merges_three_source_rc_corner() -> Result<()> {
    let early = 3e-9_f64;
    let late = early.next_up();
    // SPICE suffix scaling places the PWL knot and computed falling
    // edge on the later value. Give the first pulse its exact delay.
    let c = crate::parse_netlist(
        "V1 a 0 PULSE(0 1 3e-9 100p 100p 1n 8n)
         V2 b 0 PULSE(0 1 1n 100p 100p 1.9n 8n)
         V3 c 0 PWL(0 0 3n 1 4n 0)
         R1 a out 1k
         R2 b out 1k
         R3 c out 1k
         C1 out 0 1p",
    )?;
    assert_eq!(c.next_break(early.next_down()), Some(early));
    assert_eq!(c.next_break(early), Some(late));
    assert!(c.core.breaks.contains(&late));
    assert_eq!(c.coincident_pulse_end(early, late, false), early);
    assert_eq!(c.coincident_pulse_end(early, late, true), late);
    let mut sim = crate::Simulator::new(
        c,
        crate::Config {
            method: crate::Method::SpiceTrap,
            max_step: 50e-12,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut landed = false;
    while sim.time < 4e-9 {
        let end = sim.step(4e-9)?.0.end;
        assert_ne!(end, early);
        landed |= end == late;
    }
    assert!(landed);
    assert_eq!(sim.stats.rejection_reasons.newton, 0);
    assert!(sim.stats.min_accepted >= 1e-15);
    Ok(())
}

#[test]
fn coincident_periodic_and_delayed_edges_preserve_triangle_current() -> Result<()> {
    for clock in [
        "Vc c 0 PWL(0 0 8.5n 1 42.5n 1 51n 0 85n 0) R=0",
        "",
    ] {
        let text = format!(
            "Triangle and unrelated clocks
             Vt t 0 PULSE(0 1 0 42.5n 42.5n 0 85n)
             Vm t u 0
             C2 u 0 42.5p
             Va a 0 PULSE(0 1 0 8.5n 8.5n 34n 85n)
             Ra a 0 1k
             {clock}
             Rc c 0 1k"
        );
        let mut b = crate::parse_spice_str(&text, None)?.builtin_builder()?;
        if clock.is_empty() {
            // G2 0 c a 0 1m TD=85n, as stamped by the CLI.
            let (a, c) = (b.node("a"), b.node("c"));
            let tap = b.delay_tap(85. * 1e-9)?;
            b.vccs(tap.a, GROUND, a, GROUND, -1.);
            b.vccs(GROUND, c, tap.y, GROUND, 1e-3);
        }
        let c = b.build()?;
        let meter = c.branch("vm").unwrap();
        for method in [crate::Method::SpiceTrap, crate::Method::TrBdf2] {
            let config = crate::Config {
                method,
                initial_step: 1.7e-9,
                max_step: 1.7e-9,
                ..Default::default()
            };
            let mut sim = crate::Simulator::new(c.worker_clone()?, config, vec![], true)?;
            // 42.5 pF * (+/-1 V / 42.5 ns) on every linear segment.
            while sim.time < 850e-9 {
                let step = sim.step(850e-9)?.0;
                let current = step.last[meter.0];
                assert!(
                    (current.abs() - 1e-3).abs() < 1e-10,
                    "{clock} {method:?} t={} i={current}",
                    step.end
                );
            }
            assert!(sim.stats.min_accepted > 1e-16);
        }
    }
    Ok(())
}

#[test]
fn coincident_repeating_knots_preserve_short_ramps_and_jumps() -> Result<()> {
    let first = 1_f64;
    let last = first.next_up();
    for (points, expected) in [
        ("1 1".to_string(), last),
        (format!("1 1 {last} 0"), first),
        ("1 0 1 1".to_string(), first),
    ] {
        let c = crate::parse_netlist(&format!(
            "I1 0 p PWL(0 0 {points} 2 0) R=0
             I2 0 p PWL(0 0 {last} 1 3 0) R=0
             R1 p 0 1"
        ))?;
        assert_eq!(c.coincident_break_end(first, last), expected);
        assert_eq!(c.coincident_pulse_end(first, last, false), first);
    }
    Ok(())
}

#[test]
fn coincident_clocks_preserve_short_pulses_and_pwl_knots() -> Result<()> {
    let first = 1_f64;
    let last = first.next_up().next_up();
    let pulse = |delay, rise| {
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay,
            rise,
            width: 1.,
            fall: 1.,
            period: 4.,
        })
    };
    let merged = |extra: Option<Source>| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let n = b.node("n");
        b.resistor(n, GROUND, 1.);
        b.current(n, GROUND, pulse(first, 1.));
        b.current(n, GROUND, pulse(last, 1.));
        if let Some(source) = extra {
            b.current(n, GROUND, source);
        }
        Ok(b.build()?.coincident_break_end(first, last))
    };
    assert_eq!(merged(None)?, last);
    assert_eq!(merged(Some(pulse(first, last - first)))?, first);
    let knot = Source::Pwl(vec![(0., 0.), (first.next_up(), 1.)]);
    assert_eq!(merged(Some(knot))?, first);
    Ok(())
}

#[test]
fn repeating_pwl_keeps_the_original_period_after_delay() -> Result<()> {
    let card = "V1 p 0 PWL(0 -1 0.04 1 0.1 -1) r=0 td=3";
    let deck = crate::parse_spice_str(&format!("clock\n{card}"), None)?;
    for circuit in [crate::parse_netlist(card)?, unsafe {
        deck.build_circuit()?
    }] {
        let source = &circuit.core.sources[0].2;
        assert!(circuit.forcing_repeats(3., 0.1));
        assert!(!circuit.forcing_repeats(3., 0.05));
        assert!(circuit.core.breaks.is_empty());
        for k in [0_f64, 1., 2., 100_000_000.] {
            let peak = k.mul_add(0.1, 3.04);
            let end = k.mul_add(0.1, 3.1);
            assert_eq!(circuit.next_break(peak.next_down()), Some(peak));
            assert_eq!(circuit.next_break(peak), Some(end));
            assert_eq!(source.value(peak), 1.);
            assert_eq!(source.value(end), -1.);
            assert_eq!(source.slope(peak), -2. / (end - peak));
            assert_eq!(source.slope(end), 2. / ((k + 1.).mul_add(0.1, 3.04) - end));
        }
    }
    Ok(())
}

#[test]
fn pulse_restart_preserves_both_limits_on_rise_hold_and_fall() -> Result<()> {
    for (rise, width, fall, left) in [(4., 1., 1., 0.5), (1., 4., 1., 1.), (1., 0., 4., 0.75)] {
        let pulse = PulseWaveform::from_spice(&[0., 1., 0., rise, fall, width, 2.], 0.5, 5.)?;
        let mut builder = CircuitBuilder::new();
        let x = builder.node("x");
        builder.voltage(x, GROUND, Source::Pulse(pulse));
        let c = builder.build()?;
        for t in [2., 4.] {
            assert!(c.before_source_jump(t - 1., t - 0.1).is_none());
            let incoming = c.before_source_jump(t - 0.1, t).unwrap();
            assert_eq!(incoming.dc(t, &Backend::Auto)?[x.0], left);
            assert_eq!(c.dc(t, &Backend::Auto)?[x.0], 0.);
        }
    }
    Ok(())
}

#[test]
fn analytical_pulse_at_the_hundred_millionth_cycle() {
    let deck = crate::parse_spice_str(
        "Long clock\nVclk p 0 PULSE(0 1 20p 100p 200p 300p 1n)\n.tran 1p 100m\n.end",
        None,
    )
    .unwrap();
    let c = unsafe { deck.build_circuit() }.unwrap();
    let p = c.node("p").unwrap();
    let start = (99_999_999_f64).mul_add(1e-9, 20e-12);
    let mut t = start;
    for (offset, value) in [(100e-12, 1.), (400e-12, 1.), (600e-12, 0.)] {
        t = c.next_break(t).unwrap();
        assert!((t - (start + offset)).abs() <= f64::EPSILON * start);
        assert_eq!(c.dc(t, &Backend::Auto).unwrap()[p.0], value);
        assert_eq!(c.next_break(t.next_down()), Some(t));
    }
    assert_eq!(c.next_break(t), Some(100_000_000_f64.mul_add(1e-9, 20e-12)));
    let source = &c.core.sources[0].2;
    assert!(matches!(source, Source::Pulse(_)) && c.core.breaks.is_empty());
    assert!(size_of_val(source) <= 1024);
    ALLOCATIONS.set(Some(0));
    let copy = std::hint::black_box(source.clone());
    let mut edge = start;
    for _ in 0..32 {
        assert!(c.fixed_corner(edge));
        std::hint::black_box((copy.value(edge), copy.slope(edge)));
        edge = c.next_break(edge).unwrap();
    }
    assert_eq!(ALLOCATIONS.replace(None), Some(0));
}

#[test]
fn empty_bridge_ticks_allocate_nothing() {
    use crate::{api::*, AnalogSolverBridge, Config, Simulator};
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(1.));
    let guard = crate::cross(
        p,
        crate::Threshold::Absolute {
            low: 0.3,
            high: 0.7,
        },
        41,
        0,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    );
    let sim =
        Simulator::new(b.build().unwrap(), Config::default(), vec![guard], false).unwrap();
    let mut bridge = AnalogSolverBridge::new(sim, 1., 8).unwrap();
    let Certification::Clear(proofs) = bridge.negotiate(None, 0).unwrap() else {
        panic!()
    };
    bridge.recycle_proofs(proofs);
    ALLOCATIONS.set(Some(0));
    for generation in 0..64 {
        assert!(bridge.open(SvTick(0)).unwrap().is_empty());
        assert!(bridge
            .settle(PhysTime(0), generation, &[])
            .unwrap()
            .is_empty());
        bridge.seal(SvTick(0), PhysTime(0)).unwrap();
        let Certification::Clear(proofs) = bridge
            .certify(PhysTime(0), PhysTime(0), generation, &[41])
            .unwrap()
        else {
            panic!()
        };
        assert_eq!(proofs[0].generation, generation);
        bridge.recycle_proofs(proofs);
        let Certification::Clear(proofs) = bridge.negotiate(None, generation).unwrap() else {
            panic!()
        };
        assert_eq!(proofs[0].through, PhysTime(u128::MAX));
        bridge.recycle_proofs(proofs);
    }
    assert_eq!(ALLOCATIONS.replace(None), Some(0));
}

#[test]
fn fused_stamps_match_csr_bits_and_allocate_nothing() -> Result<()> {
    for (count, primitives, rows) in [
        (0, true, 65),
        (7, true, 65),
        (385, true, 65),
        (385, false, 8193),
        // Cross both the parallel CSC stamp and CSR residual boundaries.
        (0, true, 8195),
        // More than 128 chunks even with grouped MOS1 dispatch.
        (0, false, 8195),
    ] {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        b.resistor(rail, GROUND, 1.7);
        b.norton_port(rail, None, 0.1, 0.)?;
        let nodes: Vec<_> = (0..rows).map(|i| b.node(&format!("n{i}"))).collect();
        for &n in &nodes {
            b.resistor(n, rail, 3.1);
            b.capacitor(n, rail, 0.125);
            if primitives {
                b.diode(n, GROUND, 1e-15, 0.025);
                b.diode_with_capacitance(
                    n,
                    rail,
                    1e-14,
                    0.026,
                    DiodeCapacitance::new(0.001, 0.8, 0.5, 0.2, 1e-10)?,
                );
                b.nonlinear_capacitor(NonlinearCapacitor::new(n, GROUND, 0.03, 0.01));
            } else if count == 0 {
                for _ in 0..2 {
                    b.mos1(Mos1::new(crate::MosType::Nmos, n, rail, GROUND, GROUND));
                }
            }
        }
        if count > 0 {
            unsafe { b.load_osdi_library(crate::mock_fixture::mock_mos())? };
            for i in 0..count {
                b.add_osdi_instance(
                    "mos4",
                    &[],
                    &[],
                    &[("rd".into(), 0.)],
                    &[nodes[i % 65], nodes[(i + 1) % 65], rail, rail],
                    27.,
                )?;
            }
        }
        let mut c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        let Workspace {
            sparse: FactorCaches { sparse, .. },
            matrix,
            ..
        } = &mut *w;
        CachedNewtonLu::prepare(
            &mut sparse[0],
            matrix,
            &Backend::Sparse,
            1,
            &c.core.plans.newton_plan,
        )?;
        w.prepare_fused(&c.core)?;
        let pool = w.native.as_ref().map(|n| n.pool.clone());
        let mut arenas = pool.as_ref().map(|p| p.lock().unwrap());
        let snapshots = arenas.as_ref().map(|p| p.snapshots()).unwrap_or_default();
        w.mode.limit = true;
        for (g, k) in [(0.11, 3.1), (1., 0.), (0.11, 5e10)] {
            let x: Vec<_> = (0..w.matrix.dim())
                .map(|i| (i % 11) as f64 / (11. + g))
                .collect();
            let eq = Equation::Transient(k, &x[..x.len() - 1]);
            let mut reference = None;
            for (direct, workers) in [
                (false, 1),
                (true, 1),
                (true, 20),
                (true, 4),
                (true, 8),
                (true, 20),
                (true, 1),
            ] {
                if let Some(pool) = &mut arenas {
                    pool.restore(&snapshots)?;
                }
                w.workers = workers;
                if let Some(n) = &mut w.native {
                    n.set_workers(workers);
                }
                if !direct || workers == 20 {
                    c.norton_drives = vec![NortonRamp::constant((g, 0.25))].into();
                }
                w.direct_csc = direct;
                // Arm each pool thread as well as the caller after binding.
                let measure = direct && (w.use_fused() || w.delta_plan.is_some());
                let mut counts = [0; 20];
                if measure {
                    crate::linear::parallel(&mut counts, 20, 1, |_, _| {
                        ALLOCATIONS.set(Some(0));
                        Ok(())
                    })?;
                }
                w.stamp_newton(&c, 1., &x, eq, arenas.as_deref_mut(), true);
                if measure {
                    crate::linear::parallel(&mut counts, 20, 1, |_, n| {
                        *n = ALLOCATIONS.replace(None).unwrap();
                        Ok(())
                    })?;
                    assert_eq!(counts, [0; 20], "{workers}T count={count} k={k}");
                }
                assert!(w.native_error.is_none());
                assert_eq!(w.direct_csc, direct);
                let values = if direct {
                    w.native.as_ref().map_or_else(
                        || w.fused.as_ref().unwrap().values.clone(),
                        |n| n.jr.clone(),
                    )
                } else {
                    crate::linear::Csc::from(&w.matrix).values
                };
                let bits: Vec<_> = values.iter().chain(&w.rhs).map(|v| v.to_bits()).collect();
                let image = (bits, w.limited);
                assert_eq!(&image, reference.get_or_insert_with(|| image.clone()));
            }
        }
    }
    Ok(())
}

// Fully coupled ladder, larger than one parallel charge block. Build a
// scalar reference directly from the cards, independent of CSR binding.
fn check_dense_rc_ladder(gaps: bool) -> Result<()> {
    const N: usize = 131;
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..N).map(|_| b.private_node()).collect();
    for (i, &p) in nodes.iter().enumerate().rev() {
        b.resistor(GROUND, p, 137. + i as f64);
        b.capacitor(p, GROUND, 1.7e-12);
        for (j, &n) in nodes[..i].iter().enumerate().rev() {
            let distance = (i - j) as f64;
            b.resistor(p, n, 91. * distance);
            if !gaps || (i + j) % 7 != 0 {
                b.capacitor(n, p, 3.1e-14 / distance);
                // Parallel sub-ulp contributions distinguish compensated C
                // from a naive sum and from scaling before accumulation.
                b.capacitor(p, n, 1.3e-30 / distance);
                b.capacitor(n, p, 1.3e-30 / distance);
            }
            b.resistor(n, p, 3.7e17 * distance);
        }
    }
    b.current(GROUND, nodes[0], Source::Dc(0.0123));
    let circuit = b.build()?;
    let quad = |p, n, v: f64| [(p, p, v), (p, n, -v), (n, p, -v), (n, n, v)];
    let mut g = Matrix::new(N);
    for &(p, n, r) in &circuit.core.resistors {
        for (i, j, v) in quad(p, n, r.recip()) {
            stamp(&mut g, i, j, v);
        }
    }
    let mut caps = vec![vec![(0., 0.); N]; N];
    for &(p, n, c) in &circuit.core.capacitors {
        for (i, j, v) in quad(p, n, c) {
            if i != GROUND && j != GROUND {
                let (sum, tail) = &mut caps[i.0][j.0];
                let (next, low) = crate::linear::two_sum(*sum, v);
                *sum = next;
                *tail += low;
            }
        }
    }
    g.freeze();
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    let workers = [1, 20];
    let circuits = [circuit.worker_clone()?, circuit];
    for (c, count) in circuits.iter().zip(workers) {
        c.set_osdi_workers(count);
    }
    // Include a history-only update, a new coefficient, then restore G
    // twice before reusing the original coefficient.
    let k = 1.37e10;
    let mut x = vec![0.; N];
    for (step, scale) in [None, Some(k), Some(k), Some(2.3 * k), None, None, Some(k)]
        .into_iter()
        .enumerate()
    {
        let mut a = g.clone();
        let mut rhs = vec![0.; N];
        rhs[0] = 0.0123;
        let history: Vec<_> = (0..N).map(|i| (i + step) as f64 * 1.1e-7).collect();
        if let Some(scale) = scale {
            for (i, row) in caps.iter().enumerate() {
                rhs[i] += history[i];
                for (j, &(sum, tail)) in row.iter().enumerate() {
                    a.add(i, j, scale * (sum + tail));
                }
            }
        }
        let expected = crate::linear::solve(&a, &rhs, &Backend::Sparse)?.0;
        for (c, count) in circuits.iter().zip(workers) {
            let got = match scale {
                None => c.dc(0., &Backend::Sparse)?,
                Some(k) => c.stage(0., &x, k, &history, &Backend::Sparse)?.0,
            };
            let w = c.workspace.lock().unwrap();
            assert!(
                w.matrix.value_bits().eq(a.value_bits()),
                "{count}T step {step}"
            );
            assert_eq!(bits(&w.rhs), bits(&rhs), "{count}T step {step}");
            assert_eq!(bits(&got), bits(&expected), "{count}T step {step}");
        }
        x = expected;
    }
    Ok(())
}

// Drive the workspace directly, so a stage may also visit a ramp.
#[test]
fn static_rc_slots_match_a_full_base_restore() -> Result<()> {
    use crate::Logic;
    // Enough reactive slots for several parallel stamp blocks.
    const N: usize = 40_000;
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let pad = b.node("pad");
    b.resistor(rail, GROUND, 1.);
    b.current(GROUND, rail, Source::Dc(1.));
    let mut driver = SsL2e::new(rail, pad, GROUND, 50., Coupling::Lumped);
    driver.transition = 1e-9;
    driver.drive(0., Logic::High, 6, 6);
    b.l2e(driver);
    b.capacitor(pad, GROUND, 3e-13);
    let switch = b.switch(Switch {
        p: pad,
        n: rail,
        control: None,
        ron: 7.,
        roff: 1e9,
        threshold: 1.,
        hysteresis: 0.,
        on: false,
    });
    let mut prev = pad;
    for i in 0..N {
        let node = b.private_node();
        b.resistor(prev, node, 3. + (i % 11) as f64);
        b.capacitor(prev, node, 1.7e-14 / (1 + i % 5) as f64);
        b.capacitor(node, GROUND, 1.1e-15);
        prev = node;
    }
    let c = b.build()?;
    let mut on = c.clone();
    on.switch_mut(switch).on = true;
    let n = c.initial().len();
    let history: Vec<_> = (0..n).map(|i| i as f64 * 1e-9).collect();
    let circuits = [(1, false), (1, true), (20, true)].map(|(workers, separate)| {
        let copies = [&c, &on].map(|c| c.worker_clone().unwrap());
        let mut w = copies[0].workspace.lock().unwrap();
        w.workers = workers;
        assert!(2 * w.rc.static_count > w.matrix.nnz());
        assert!(!w.rc.dynamic.is_empty() && !w.rc.restore.is_empty());
        if !separate {
            w.rc.dynamic = (0..w.rc.slots.len()).collect();
            let nnz = w.matrix.nnz();
            w.rc.separate_static(0..nnz);
            assert_eq!(w.rc.static_count, 0);
        }
        drop(w);
        copies
    });
    let x = vec![0.; n];
    // Ramp, a changed coefficient, a settled drive with reuse, both switch
    // states, a DC image, and a return to an earlier time inside the ramp.
    let k = 1.37e10;
    let steps = [
        (0, 2e-10, Some(k)),
        (0, 5e-10, Some(k)),
        (0, 5e-10, Some(2.3 * k)),
        (0, 5e-10, None),
        (1, 7e-10, Some(k)),
        (1, 3e-9, Some(k)),
        (1, 3e-9, Some(k)),
        (0, 3e-9, Some(-0.)),
        (0, 3e-9, None),
        (0, 3e-9, Some(k)),
        (0, 2e-10, Some(k)),
    ];
    for (step, (id, t, k)) in steps.into_iter().enumerate() {
        let mut reference = None;
        for (variant, copies) in circuits.iter().enumerate() {
            let circuit = &copies[id];
            // All variants use one workspace per variant across both states.
            let mut w = copies[0].workspace.lock().unwrap();
            if variant != 0 && k.is_some() && w.constant_devices.is_none() {
                // A deferred stage must neither read nor keep these values.
                let skipped: Vec<_> = {
                    let rc = &w.rc;
                    let dynamic: std::collections::HashSet<_> = rc.dynamic.iter().collect();
                    (0..rc.slots.len())
                        .filter(|i| !dynamic.contains(i))
                        .map(|i| rc.slots[i])
                        .collect()
                };
                for slot in skipped {
                    w.matrix.entries_mut()[slot].1 = f64::NAN;
                }
            }
            w.mode = EvalMode::SAMPLE;
            let eq = match k {
                Some(k) => Equation::Transient(k, &history),
                None => Equation::Dc(DcTerms::CLEAN),
            };
            w.stamp_system(circuit, t, &x, eq, None, StampForm::Absolute);
            assert!(w.native_error.is_none());
            let bits: Vec<_> = w
                .matrix
                .value_bits()
                .chain(w.rhs.iter().map(|v| v.to_bits()))
                .collect();
            assert!(bits.iter().all(|&v| f64::from_bits(v).is_finite()));
            let expected = reference.get_or_insert_with(|| bits.clone());
            assert!(*expected == bits, "step {step} variant {variant}");
        }
    }
    Ok(())
}

#[test]
fn dense_rc_ladder_dc_and_transient_bits() -> Result<()> {
    check_dense_rc_ladder(false)
}

#[test]
fn dense_rc_ladder_with_resistive_gaps_dc_and_transient_bits() -> Result<()> {
    check_dense_rc_ladder(true)
}

#[test]
fn large_rc_charge_and_stage_stamps_match_ordered_rows() -> Result<()> {
    const N: usize = 100_003;
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..N).map(|_| b.private_node()).collect();
    // A shared plate in reverse extraction order, parallel capacitances,
    // and a mix of G-only, C-only and overlapping Jacobian coordinates.
    for (i, &p) in nodes.iter().enumerate().rev() {
        b.resistor(p, GROUND, 1300.);
        b.capacitor(p, GROUND, 1.3e-15);
        if i > 0 {
            b.resistor(nodes[i - 1], p, 17.);
            b.capacitor(nodes[0], p, 2.1e-16);
            if i % 3 == 0 {
                b.capacitor(p, nodes[0], 3.7e-17);
                b.capacitor(p, nodes[i - 1], 5.3e-16);
            }
        }
    }
    b.current(GROUND, nodes[0], Source::Pwl(vec![(0., 0.), (1., 0.25)]));
    let c = b.build()?;
    let x: Vec<_> = (0..N).map(|i| (i % 97) as f64 / 53. - 0.9).collect();
    let (g, cap) = c.transient_jacobians(0., &x)?;
    assert_eq!(cap.row(0).len(), N);
    assert_eq!(cap.get(1, 0), -2.1e-16);
    assert_eq!(cap.get(3, 0), -(2.1e-16 + 3.7e-17));
    let expected = cap.product(&x);
    let k = 1.7e10;
    for workers in [1, 20] {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let q = c.charges(&x)?;
        assert!(q
            .iter()
            .zip(&expected)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        let mut history = vec![f64::NAN; N];
        let report = StageReport {
            floating_groups: Vec::new(),
            jump_rates: None,
            iterations: 1,
            metrics: Metrics::default(),
            balance: None,
        };
        ALLOCATIONS.set(Some(0));
        let result = c.stage_history(0., &x, report, &mut history, None, |i, v| k * (v - q[i]));
        assert_eq!(ALLOCATIONS.replace(None), Some(0));
        result?;
        assert!(history.iter().all(|&value| value == 0.));
        let mut w = c.workspace.lock().unwrap();
        for (step, scale) in [k, k, 2. * k, 0., k, k].into_iter().enumerate() {
            if step == 5 {
                w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
                assert!(w.matrix.value_bits().eq(g.value_bits()));
            }
            let t = step as f64 / 8.;
            let history = if step % 2 == 0 { &q } else { &x };
            w.stamp(&c, t, &x, Equation::Transient(scale, history));
            assert!(w.native_error.is_none());
            assert_eq!(w.rhs[0].to_bits(), (0.25 * t + history[0]).to_bits());
            assert_eq!(&w.rhs[1..], &history[1..]);
            for i in 0..N {
                for &(j, value) in w.matrix.row(i) {
                    let target = g.get(i, j) + scale * cap.get(i, j);
                    assert_eq!(value.to_bits(), target.to_bits(), "{workers}T ({i},{j})");
                }
            }
        }
        // Report timings for local comparisons without wall-clock assertions.
        let start = Instant::now();
        for _ in 0..12 {
            for scale in [k, k, 2. * k, 2. * k] {
                w.stamp(&c, 0., &x, Equation::Transient(scale, &q));
                std::hint::black_box(&*w);
            }
        }
        let stamps = start.elapsed();
        drop(w);
        let start = Instant::now();
        for _ in 0..24 {
            std::hint::black_box(c.charges(&x)?);
        }
        let charges = start.elapsed();
        let start = Instant::now();
        for _ in 0..8 {
            std::hint::black_box(c.transient_jacobians(0., &x)?);
        }
        eprintln!(
            "{workers}T stamps={stamps:?} charges={charges:?} jacobians={:?}",
            start.elapsed()
        );
    }
    Ok(())
}

#[test]
fn sparse_rc_scatter_and_rhs_allocation_budget() -> Result<()> {
    use crate::sparse_lu::{scatter_csr_values, CscPattern};
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..4097).map(|_| b.private_node()).collect();
    for (i, &p) in nodes.iter().enumerate() {
        b.resistor(p, GROUND, 1.);
        if i > 0 {
            b.resistor(p, nodes[i - 1], 2.);
            b.capacitor(p, GROUND, 0.25);
        }
        if i > 2 && i % 3 == 0 {
            b.capacitor(p, nodes[i - 2], 0.125);
        }
    }
    b.current(GROUND, nodes[0], Source::Dc(0.5));
    let c = b.build()?;
    let mut w = c.workspace.lock().unwrap();
    assert!(w.linear_terms.is_empty());
    let x = c.initial();
    let history = vec![1.; nodes.len()];

    ALLOCATIONS.set(Some(0));
    let projection = Projection::new(&w.matrix, &c.core, false);
    let count = ALLOCATIONS.replace(None).unwrap();
    assert!(count < 32, "{count} allocations building jump rows");
    assert_eq!(projection.matrix.row(0), &[(0, 1.), (1, 1.)]);
    assert_eq!(projection.matrix.row(3), &[(1, 1.), (3, 1.)]);

    ALLOCATIONS.set(Some(0));
    let map = CscPattern::from_matrix(&w.matrix);
    // Three output arrays and one column cursor.
    assert_eq!(ALLOCATIONS.replace(None), Some(4));
    let map = map?;
    let mut values = vec![0.; w.matrix.nnz()];
    for k in [0., 2., 4., 2.] {
        ALLOCATIONS.set(Some(0));
        w.stamp(&c, 0., &x, Equation::Transient(k, &history));
        let a = &w.matrix;
        assert_eq!(ALLOCATIONS.replace(None), Some(0));
        assert_eq!(w.rhs[0], 1.5);
        assert_eq!(w.rhs[1..], history[1..]);
        let csr: Vec<_> = a.value_bits().map(f64::from_bits).collect();
        scatter_csr_values(&csr, &map.csr_to_csc, &mut values);
        let expected = crate::linear::Csc::from(a);
        assert_eq!(map.pattern.col_ptr, expected.offsets);
        assert_eq!(map.pattern.row_idx, expected.row_indices);
        assert!(values
            .iter()
            .zip(expected.values)
            .all(|(v, e)| v.to_bits() == e.to_bits()));
    }

    let mut factors = Factorization::new(&w.matrix, &Backend::Sparse)?;
    assert!(factors.sparse_numeric().is_some());
    for _ in 0..2 {
        ALLOCATIONS.set(Some(0));
        let solved = factors.solve_checked(&w.matrix, &w.rhs);
        // The owned solution is the only allocation, even on the first RHS.
        assert_eq!(ALLOCATIONS.replace(None), Some(1));
        assert!(w.matrix.backward_error(&solved?.0, &w.rhs) < 1e-14);
    }
    Ok(())
}

#[test]
fn builtin_stamps_reuse_terminal_buffers_from_first_iteration() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    let out = b.node("out");
    b.resistor(gate, GROUND, 1e3);
    b.diode_with_capacitance(
        out,
        GROUND,
        1e-14,
        0.026,
        DiodeCapacitance::new(2e-13, 0.8, 0.5, 0.5, 1e-10)?,
    );
    b.bjt(Bjt::new(
        crate::BjtType::Npn,
        [out, gate, GROUND, GROUND],
        crate::BjtModel::default(),
        300.15,
    )?);
    b.mos1(Mos1::new(crate::MosType::Nmos, out, gate, GROUND, GROUND));
    b.switch(Switch {
        p: out,
        n: GROUND,
        control: Some((gate, GROUND)),
        on: false,
        ron: 10.,
        roff: 1e9,
        threshold: 0.5,
        hysteresis: 0.01,
    });
    let mut c = b.build()?;
    let x = c.initial();
    let mut y = x.clone();
    for (iteration, v) in [1.2, 0., 0.9, 0.1].into_iter().enumerate() {
        y[gate.0] = v;
        y[out.0] = v;
        assert!(c.update_switches(&y));
        let mut w = c.workspace.lock().unwrap();
        ALLOCATIONS.set(Some(0));
        w.mode.limit = true;
        w.stamp_newton(&c, 0., &x, Equation::Transient(1e9, &x), None, true);
        let alpha = c.newton_damping(&x, &y, &mut w, false);
        w.mode.limit = false;
        w.stamp(&c, 0., &y, Equation::Transient(1e9, &x));
        assert_eq!(ALLOCATIONS.take(), Some(0));
        assert_eq!(alpha.to_bits(), c.junction_damping(&x, &y).to_bits());
        assert_eq!(alpha < 1., v > 0.5);
        drop(w);

        ALLOCATIONS.set(Some(0));
        let charge = c.charges_at(0., &y)?;
        let flow = c.flow(0., &y)?;
        // The first physical sample also sizes the row scale vector.
        assert_eq!(ALLOCATIONS.take(), Some(2 + usize::from(iteration == 0)));
        assert_eq!(charge.len(), flow.len());
    }
    Ok(())
}

#[test]
fn repeated_transient_and_jump_matrix_assembly_allocate_nothing() {
    let mut builder = CircuitBuilder::new();
    let rail = builder.node("rail");
    let pad = builder.node("pad");
    builder.capacitor(pad, rail, 1.);
    builder.diode(pad, GROUND, 1e-15, 0.025);
    builder.resistor(rail, GROUND, 10.);
    builder.l2e(SsL2e::new(rail, pad, GROUND, 50., Coupling::Lumped));
    builder.switch(Switch {
        p: rail,
        n: pad,
        control: None,
        on: true,
        ron: 1.,
        roff: 1e12,
        threshold: 0.,
        hysteresis: 0.,
    });
    let c = builder.build().unwrap();
    let x = c.initial();
    let mut workspace = c.workspace.lock().unwrap();
    ALLOCATIONS.set(Some(0));
    for k in 0..32 {
        workspace.stamp(&c, k as f64, &x, Equation::Transient(4., &x));
        workspace.stamp(&c, k as f64, &x, Equation::Jump(JumpCharge::fixed(&x), &[]));
    }
    assert_eq!(ALLOCATIONS.replace(None), Some(0));
}

#[test]
fn rejected_certificate_continues_newton_with_checked_solves() -> Result<()> {
    use crate::{Config, Method, ReducedPreset, Simulator};
    let run = |preset, inject| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let mut prev = b.node("in");
        b.voltage(
            prev,
            GROUND,
            crate::Source::Pwl(vec![(0., 0.), (1e-6, 1.)]),
        );
        for _ in 0..80 {
            let p = b.private_node();
            b.resistor(prev, p, 10.);
            b.capacitor(p, GROUND, 1e-10);
            b.diode(p, GROUND, 1e-9, 0.03);
            prev = p;
        }
        let mut c = b.build()?;
        c.set_reduced_preset(preset);
        let config = Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 1e-8,
            max_step: 1e-8,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        sim.circuit.workspace.lock().unwrap().certificates.inject = inject;
        sim.advance(5e-7)?;
        let w = sim.circuit.workspace.lock().unwrap();
        let counts = (w.certificates.checked, w.certificates.rejected);
        let enabled = w.interior_full_newton;
        drop(w);
        Ok((sim.x.to_vec(), counts, enabled))
    };
    let (exact, (_, rejected), enabled) = run(None, 0)?;
    assert!(!enabled && rejected == 0);
    let ax = Some(ReducedPreset::Ax);
    let (fast, (checked, rejected), enabled) = run(ax, 0)?;
    assert!(enabled && checked > 0);
    assert_eq!(rejected, 0);
    // A stage keeps its iterate and converges again with checked solves.
    let (retried, (_, rejected), enabled) = run(ax, 5)?;
    assert_eq!(rejected, 5);
    // The next stage may defer checks again.
    assert!(enabled);
    for ((x, y), z) in exact.iter().zip(&fast).zip(&retried) {
        assert!((x - y).abs() < 1e-9 && (x - z).abs() < 1e-6, "{x} {y} {z}");
    }
    Ok(())
}
