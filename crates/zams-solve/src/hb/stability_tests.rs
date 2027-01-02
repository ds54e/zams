use super::*;
use crate::{linear::Matrix, AnalyticWaveform, CircuitBuilder, Source, GROUND};
use std::cell::Cell;

#[test]
fn loose_orbit_tolerance_cannot_move_the_neutral_multiplier() -> Result<()> {
    let c = crate::parse_netlist("R1 x 0 1\n.options reltol=1e-3")?;
    assert_eq!(c.hb_truncation_rtol(), 1e-4);
    let resolved = |v| phase_resolved(Z::new(v, 0.), 1e-12, 1e-10, 0.90);
    assert!(resolved(1.));
    assert!(!resolved(1.0005));
    assert!(!resolved(1. + 2e-9));
    Ok(())
}

#[test]
fn series_ammeter_preserves_lna_floquet_multipliers() -> Result<()> {
    // The forced CLI reports the orbit but not its multipliers. Compare
    // the same LNA on a common mesh so the integration error cancels.
    let run = |branch: &str, threads| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "Vin in 0 SIN(0 0.02 1g)
             Rs1 in p1 50
             Vdd vdd 0 1.8
             Vb vb 0 0.8
             Rb vb g 5k
             C1 p1 g 100p
             M1 d g s 0 nm w=100u l=0.5u
             Rs s 0 5
             RL vdd d 100
             C2 d p2 100p
             Rl2 p2 0 50
             {branch}
             .model nm nmos level=1 vto=0.5 kp=200u lambda=0.05 cbd=20f cbs=20f"
        ))?;
        c.set_osdi_workers(threads);
        let hb = c.harmonic_balance(1e9, 5)?;
        let samples = super::super::synthesize(&hb.harmonics, 256)
            .iter()
            .map(|x| c.transient_jacobians(0., x))
            .collect::<Result<Vec<_>>>()?;
        let plan = FloatingPlan::build(&c, &samples);
        let projected = plan.project(&samples)?;
        let rows = charge_rows(&projected);
        let (mut roots, _) = multipliers(&projected, &rows, 1e9, &[], None, false, threads)
            .map_err(Failure::into_error)?;
        roots.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
        Ok(roots)
    };
    let reference = run("Cx d 0 0.2p", 1)?;
    // The slowest mode belongs to the input coupling network. Dropping
    // Cx from the pencil must be observable in the next multiplier.
    let unloaded = run("", 1)?;
    assert!((reference[1] - unloaded[1]).abs() > 1e-6);
    for branch in ["Vx d x 0\nCx x 0 0.2p", "Vx x d 0\nCx x 0 0.2p"] {
        let roots = run(branch, 1)?;
        let parallel = run(branch, 4)?;
        assert_eq!(roots.len(), reference.len());
        assert_eq!(parallel.len(), roots.len());
        for ((&mu, &expected), other) in roots.iter().zip(&reference).zip(parallel) {
            assert!((mu - expected).abs() < 1e-10, "{mu:?} vs {expected:?}");
            assert_eq!(mu.re.to_bits(), other.re.to_bits());
            assert_eq!(mu.im.to_bits(), other.im.to_bits());
        }
    }
    Ok(())
}

#[test]
fn ammeter_keeps_the_floating_gate_charge_constraint_algebraic() -> Result<()> {
    // No DC path to g. Evaluate at a specified gate bias instead of
    // asking the DC solver to choose the floating island's charge.
    let c = crate::parse_netlist(
        "Vin drive 0 sin(0 0.02 1g)
         Rin drive in 50
         Cin in g 100p
         M1 d g s s nm w=20u l=2u
         Rd d 0 1k
         Rs s 0 10
         Vx g x 0
         Cx x 0 0.2p
         .model nm nmos level=1 vto=0.7 kp=100u tox=20n",
    )?;
    let [g, x, d] = ["g", "x", "d"].map(|name| c.node(name).unwrap().0);
    let mut bias = vec![0.; c.initial().len()];
    bias[g] = 1.3;
    bias[x] = bias[g];
    bias[d] = 1.8;
    let mut pencil = c.transient_jacobians(0., &bias)?;
    let plan = FloatingPlan::build(&c, std::slice::from_ref(&pencil));
    assert!(plan.eliminations.iter().any(|group| group.hub == g));
    plan.apply_one(&mut pencil)?;
    assert!(pencil.1.row(g).is_empty());
    assert_eq!(pencil.1.get(x, x), 0.2e-12);
    Ok(())
}

// The compact netlist reader uses Ward–Dutton charge even for TOX cards.
// Stamp the separate Meyer rate equations used by the CLI.
fn meyer_nmos(b: &mut CircuitBuilder, name: &str, drain: Node, gate: Node) -> Result<()> {
    let mut m = crate::Mos1::level1(crate::MosType::Nmos, [drain, gate, GROUND, GROUND]);
    m.w = 20e-6;
    m.l = 2e-6;
    m.vth = 0.7;
    m.kp = 100e-6;
    let oxide = crate::device::Oxide {
        tox: 20e-9,
        ..Default::default()
    };
    m.cox = 3.9 * 8.854214871e-12 / oxide.tox;
    let rates = m.stamp_meyer(b, 27., oxide)?;
    b.named_mos1_at(name, m, 27., Some(rates), 0, [0; 2]);
    Ok(())
}

#[test]
fn constant_meyer_partition_certifies_the_driven_gate_pole() -> Result<()> {
    use crate::floquet::{ForcedOrbit, Shooting};
    use crate::{Config, Method, Simulator};

    // At 10 kHz the gate pole contributes -gain * 2πfRC to Im(H).
    // Saturation uses 2/3 of the 69 fF oxide capacitance, zero Vds all of it.
    for (amp, bias, dc, peak, gain, imag) in [
        (true, 1.3, 4.05, 0.6, -3., 8.7e-6),
        (false, 2., 2., 0.2, 1., -4.3e-6),
    ] {
        let run = |threads| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [input, gate] = ["in", "g"].map(|s| b.node(s));
            let wave = AnalyticWaveform::parse("sin", &[bias, 0.2, 1e6], 1e-9, 1e-6)?;
            let branch =
                b.named_voltage("v1", input, GROUND, Source::Analytic(wave), Z::default())?;
            b.resistor(input, gate, 1e3);
            let drain = if amp {
                let [vdd, out] = ["vdd", "out"].map(|s| b.node(s));
                b.voltage(vdd, GROUND, Source::Dc(5.));
                b.resistor(vdd, out, 5e3);
                out
            } else {
                GROUND
            };
            meyer_nmos(&mut b, "m1", drain, gate)?;
            let out = if amp { drain } else { gate };
            let c = b.build()?;
            c.set_osdi_workers(threads);
            let hb = c.harmonic_balance(1e6, 9)?;
            // The 1k gate resistor and at most 69 fF change the ideal
            // square-law amplitudes by less than 0.1 ppm at 1 MHz.
            assert!((hb.harmonics[0][out.0].re - dc).abs() < 1e-7);
            assert!((2. * hb.harmonics[1][out.0].abs() - peak).abs() < 1e-7);
            let xf = c.hb_pxf(&hb, 1e4, (out, GROUND))?.points[9].gains[0];
            assert!((xf.re - gain).abs() < 1e-7);
            assert!((xf.im - imag).abs() < 1e-7, "{xf:?}");
            let mut rhs = vec![Z::default(); c.initial().len()];
            rhs[branch.0].re = 1.;
            let sim = Simulator::new(
                c,
                Config {
                    method: Method::TrBdf2,
                    initial_step: 1e-9,
                    max_step: 1e-9,
                    adaptive: false,
                    osdi_workers: threads,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1e-6,
                    max_newton: 10,
                    atol: 1e-9,
                    rtol: 1e-7,
                },
            )?;
            orbit.require_stable()?;
            let pac = orbit.pac(1e4, &rhs, out, 0)?.sideband;
            assert!((pac - xf).abs() < 1e-7);
            let mut bits: Vec<_> = hb
                .harmonics
                .iter()
                .flatten()
                .chain([&xf, &pac])
                .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
                .collect();
            for (t, x) in orbit.samples() {
                bits.push(t.to_bits());
                bits.extend(x.iter().map(|v| v.to_bits()));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn cross_coupled_meyer_pair_rejects_the_unstable_symmetric_orbit() -> Result<()> {
    // At 1.3 V per drain, gm = 0.6 mS exceeds the 0.2 mS load
    // conductance in differential mode throughout the small supply swing.
    for threads in [1, 4] {
        let mut b = CircuitBuilder::new();
        let [vdd, a, z] = ["vdd", "a", "z"].map(|s| b.node(s));
        let wave = AnalyticWaveform::parse("sin", &[2.2, 0.02, 1e9], 1e-12, 1e-9)?;
        b.voltage(vdd, GROUND, Source::Analytic(wave));
        b.resistor(vdd, a, 5e3);
        b.resistor(vdd, z, 5e3);
        meyer_nmos(&mut b, "m1", a, z)?;
        meyer_nmos(&mut b, "m2", z, a)?;
        let c = b.build()?;
        c.set_osdi_workers(threads);
        let err = c.harmonic_balance(1e9, 9).unwrap_err();
        assert!(err.to_string().contains("unstable orbit"), "{err}");
    }
    Ok(())
}

// A commuting, periodically modulated rotation has exact log radius
// equal to the mean growth. Its backward Euler damping is O(1/N).
fn rotation(count: usize, growth: f64) -> Vec<Jacobian> {
    modulated_rotation(count, growth, 0.001, 1.)
}

fn modulated_rotation(count: usize, growth: f64, amplitude: f64, omega: f64) -> Vec<Jacobian> {
    (0..count)
        .map(|j| {
            let mut g = Matrix::new(2);
            let mut c = Matrix::new(2);
            let rate = growth + amplitude * (std::f64::consts::TAU * j as f64 / count as f64).cos();
            for i in 0..2 {
                g.add(i, i, -rate);
                c.add(i, i, 1.);
            }
            g.add(1, 0, omega);
            g.add(0, 1, -omega);
            (g, c)
        })
        .collect()
}

#[test]
fn frozen_step_batches_replay_every_phase_in_order() {
    // A fast pencil shift at every phase, with a short last batch.
    let samples = rotation(1031, -1500.);
    let radius = |workers| {
        let (r, resolved) = log_radius(&samples, 1., &[None; 2], None, true, workers, 1)
            .unwrap()
            .unwrap();
        assert!(r.is_finite() && r < 0.);
        (r.to_bits(), resolved)
    };
    let expected = radius(1);
    assert_eq!(radius(4), expected);
    assert_eq!(radius(8), expected);
}

#[test]
fn fast_rotation_recovers_physical_log_decay() {
    // Like the fast package/diode pair, but commuting at every phase so
    // the exact log radius is the integral of the growth rate, -25.
    let mesh = |n| modulated_rotation(n, -25., 0.001, 7900.);
    let substeps = ringing_substeps(&mesh(256), 1.);
    let samples = mesh(1024);
    let radius = |workers| {
        let (log_r, resolved) = log_radius(&samples, 1., &[None; 2], None, true, workers, substeps)
            .unwrap()
            .unwrap();
        // At most 1/8 radian per substep after two mesh doublings.
        assert!(resolved && (log_r + 25.).abs() < 0.02, "{log_r}");
        log_r.to_bits()
    };
    assert_eq!(radius(1), radius(4));
}

#[test]
fn faster_propagation_keeps_the_frozen_growth_screen() {
    let samples = modulated_rotation(64, 1., 0.001, 50.);
    // The growing pair rotates 50/64 radians per sample. Two substeps
    // bring it below half a radian only on the propagation mesh.
    let substeps = ringing_substeps(&samples, 1.);
    assert_eq!(substeps, 2);
    for workers in [1, 4] {
        assert!(
            log_radius(&samples, 1., &[None; 2], None, true, workers, substeps)
                .unwrap()
                .is_none()
        );
    }
}

#[test]
fn smooth_small_signal_driven_rotation_decays() -> Result<()> {
    let mesh = |n| modulated_rotation(n, -1., 0.0004, 1.);
    certify(
        &mesh(64),
        &mesh(32),
        Some(&DrivenSlots {
            rows: vec![0, 1],
            dependents: vec![vec![]; 2],
        }),
        1.,
        Boundary::default(),
        1,
        |n| Ok(mesh(n)),
    )
    .map_err(Failure::into_error)
}

#[test]
fn algebraic_pumped_stamp_reaches_first_storage_row_in_a_ladder() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [pump, mid, near, far] = ["pump", "mid", "near", "far"].map(|name| b.node(name));
    b.diode(pump, GROUND, 1e-12, 0.025);
    for (left, right) in [(pump, mid), (mid, near), (near, far)] {
        b.resistor(left, right, 1.);
    }
    for node in [near, far] {
        b.capacitor(node, GROUND, 1.);
    }
    let c = b.build()?;
    let mut orbit = HarmonicBalance {
        frequency_hz: 1.,
        harmonics: vec![vec![Z::default(); 4]; 2],
        fft_size: 16,
    };
    orbit.harmonics[1][pump.0].re = 1.;
    let pencil = c.jacobians(0., &[0.; 4])?;
    let rows = charge_rows(std::slice::from_ref(&pencil));
    let mask = orbit_driven_blocks(&c, &orbit, &pencil)?
        .unwrap()
        .charge_mask(&rows);
    assert_eq!(rows, [near.0, far.0]);
    assert!(mask[near.0]);
    assert!(!mask[far.0]);
    Ok(())
}

#[test]
fn refinement_resolves_margin_and_cache_tracks_orbit_edits() -> Result<()> {
    let mut b = CircuitBuilder::new();
    for name in ["x", "y"] {
        let node = b.node(name);
        b.resistor(node, GROUND, 1.);
    }
    let circuit = b.build()?;
    let mut orbit = HarmonicBalance {
        frequency_hz: 1.,
        harmonics: vec![vec![Z::default(); 2]; 2],
        fft_size: 16,
    };
    let count = Cell::new(0);
    let stable = -0.005;
    let refine = |n| {
        count.set(count.get() + 1);
        Ok(rotation(n, stable))
    };
    let (fine, coarse) = (rotation(64, stable), rotation(32, stable));
    check(&circuit, &orbit, &fine, &coarse, refine)?;
    assert!(count.get() > 1);
    check(&circuit, &orbit, &fine, &coarse, |_| {
        panic!("recomputed cached Floquet spectrum")
    })?;
    for z in [Z::new(-0., 0.), Z::new(-0., -0.)] {
        orbit.harmonics[1][0] = z;
        let before = count.get();
        check(&circuit, &orbit, &fine, &coarse, refine)?;
        assert!(
            count.get() > before,
            "reused certificate across a zero sign change"
        );
    }
    orbit.harmonics[1][0].re = 1.;
    let growth = 0.005;
    let err = check(
        &circuit,
        &orbit,
        &rotation(64, growth),
        &rotation(32, growth),
        |n| Ok(rotation(n, growth)),
    )
    .unwrap_err();
    assert!(err.to_string().contains("requires a stable orbit"), "{err}");
    Ok(())
}

#[test]
fn stable_rc_does_not_mask_a_growing_lc_pair() {
    // Exact exponents -0.01 and +0.0005 ± 3.5j. A feedforward
    // modulation leaves them unchanged while exercising the periodic path.
    let mesh = |count| {
        (0..count)
            .map(|i| {
                let (mut g, c) = identity_pencil(3);
                g.add(0, 0, -0.99);
                g.add(1, 1, -1.0005);
                g.add(2, 2, -1.0005);
                g.add(1, 2, 3.5);
                g.add(2, 1, -3.5);
                g.add(
                    0,
                    1,
                    (std::f64::consts::TAU * i as f64 / count as f64).cos(),
                );
                (g, c)
            })
            .collect::<Vec<_>>()
    };
    for workers in [1, 20] {
        let err = certify(
            &mesh(65),
            &mesh(32),
            Some(&DrivenSlots {
                rows: vec![0, 1, 2],
                dependents: vec![vec![]; 3],
            }),
            1.,
            Boundary::default(),
            workers,
            |n| Ok(mesh(n)),
        )
        .unwrap_err();
        assert!(err.to_string().contains("undecidable"), "{err}");
    }
}

#[test]
fn stable_rc_cannot_mask_a_stiff_growing_scalar() {
    let mesh = |count| {
        (0..count)
            .map(|i| {
                let theta = std::f64::consts::TAU * i as f64 / count as f64;
                let mut g = Matrix::new(2);
                let mut c = Matrix::new(2);
                g.add(0, 0, 1.);
                g.add(1, 1, -1. - 0.25 * theta.cos());
                c.add(0, 0, 1.);
                c.add(1, 1, 1e-17);
                (g, c)
            })
            .collect::<Vec<_>>()
    };
    // The second pole grows throughout the period, but backward Euler
    // maps it to a tiny negative value on both meshes.
    for workers in [1, 20] {
        let err = certify(
            &mesh(64),
            &mesh(32),
            None,
            1.,
            Boundary::default(),
            workers,
            |n| Ok(mesh(n)),
        )
        .unwrap_err();
        assert!(
            err.to_string().contains("unresolved non-decaying mode"),
            "{err}"
        );
    }
}

#[test]
fn algebraic_step_roundoff_is_relative_to_the_map() -> Result<()> {
    for scale in [0.5, 1e-12] {
        // A coupled block with eigenvalues scale and z. Only a root
        // computed within this block can incur QR error at its scale.
        let step = |z| {
            let a = Z::new(0.5 * (scale + z), 0.);
            let b = Z::new(0.5 * (scale - z), 0.);
            let zero = Z::default();
            vec![
                vec![a, b, zero],
                vec![b, a, zero],
                vec![zero, zero, Z::new(0.5, 0.)],
            ]
        };
        check_resolved_step(
            &step(-scale * f64::EPSILON),
            64,
            crate::Method::BackwardEuler,
        )?;
        assert!(
            check_resolved_step(&step(-scale * 1e-10), 64, crate::Method::BackwardEuler).is_err()
        );
    }
    // A large off-diagonal gain must not hide a resolved growing pole.
    let mut feedforward = vec![
        vec![Z::new(0.5, 0.), Z::new(1e6, 0.)],
        vec![Z::default(), Z::new(-1e-18, 0.)],
    ];
    assert!(check_resolved_step(&feedforward, 64, crate::Method::BackwardEuler).is_err());
    for z in [-0., 1e-18] {
        feedforward[1][1].re = z;
        check_resolved_step(&feedforward, 64, crate::Method::BackwardEuler)?;
    }
    Ok(())
}

fn identity_pencil(n: usize) -> Jacobian {
    let mut identity = Matrix::new(n);
    for i in 0..n {
        identity.add(i, i, 1.);
    }
    (identity.clone(), identity)
}

fn no_refinement(_: usize) -> Result<Vec<Jacobian>> {
    unreachable!("constant pencil requested refinement")
}

#[test]
fn oversized_charge_system_is_undecidable() {
    let samples = [identity_pencil(257)];
    // Sparse certification now covers the lumped pencil. A wave
    // boundary still requires the bounded dense calculation.
    certify(
        &samples,
        &samples,
        None,
        1.,
        Boundary::default(),
        1,
        no_refinement,
    )
    .unwrap();
    let ports = [WavePort {
        input: Node(0),
        launch: vec![],
        group: 0,
    }];
    let boundary = Boundary {
        ports: &ports,
        circuit: None,
        analysis: Analysis::Driven,
    };
    let err = certify(&samples, &samples, None, 1., boundary, 1, no_refinement).unwrap_err();
    assert!(err.to_string().contains("dense dimension limit"), "{err}");
}

#[test]
fn fixed_block_resolves_both_signs_across_frequency_scales() -> Result<()> {
    // det(G + s C) = (1 + s)(g + 1e-20 s) + 0.4. The slow
    // pole decays for either sign of g, the fast one only for g > 0.
    let mut g = Matrix::new(2);
    g.add(0, 0, 1.);
    g.add(0, 1, 4.);
    g.add(1, 0, -0.1);
    g.add(1, 1, 1.);
    let mut c = Matrix::new(2);
    c.add(0, 0, 1.);
    c.add(1, 1, 1e-20);
    let mut pencil = (g, c);
    for f0 in [1e-9, 1., 1e5] {
        check_poles(&pencil, &[0, 1], &[None; 2], f0, true, &mut 0).map_err(Failure::into_error)?;
        pencil.0.add(1, 1, -2.);
        let err = check_poles(&pencil, &[0, 1], &[None; 2], f0, true, &mut 0).unwrap_err();
        assert!(err.to_string().contains("stable orbit"), "{err}");
        pencil.0.add(1, 1, 2.);
    }
    Ok(())
}

#[test]
fn rounded_charge_pivot_cannot_certify_shooting_or_driven_hb() -> Result<()> {
    // det(C) = 0.81 - 0.9² is positive in exact arithmetic on the
    // stored entries. Rounding the product hides the pole at +1/det(C).
    let c = crate::parse_netlist(
        "C1 a b 0.9
Ca a 0 0.09999999999999998
Cb b 0 -0.08999999999999997
R1 a 0 1
G1 0 a b 0 0.9
G2 0 b b 0 1
V1 in 0 sin(0 1 1)
R2 in 0 1",
    )?;
    // One ulp above the cancellation still leaves the rank ambiguous.
    let mut pencil = c.transient_jacobians(0., &c.initial())?;
    let [a, b] = ["a", "b"].map(|name| c.node(name).unwrap().0);
    assert_eq!(pencil.1.get(b, b), 0.81);
    pencil.1.add(b, b, 0.5 * f64::EPSILON);
    assert!(matches!(
        check_poles(&pencil, &[a, b], &c.capacitor_shunts(), 1., true, &mut 0),
        Err(Failure::Unresolved(_))
    ));
    assert_shooting_and_driven_hb_reject(c)
}

#[test]
fn opposite_charge_rows_can_hide_a_signed_capacitor_shunt() -> Result<()> {
    // det(G + s C) = 1e-20 s² - (1 + 2e-20) s - 2. Assembly
    // rounds away Ca, hiding the positive pole near 1e20.
    let c = crate::parse_netlist(
        "C1 a z 2
C2 a z -1
Ca a 0 1e-20
Ra a 0 1
Rz z 0 1
G1 0 z z 0 3
V1 in 0 sin(0 1 1)
R2 in 0 1",
    )?;
    assert_shooting_and_driven_hb_reject(c)
}

fn assert_shooting_and_driven_hb_reject(c: Circuit) -> Result<()> {
    use crate::floquet::{ForcedOrbit, Shooting};
    use crate::{Config, Method, Simulator};

    let sim = Simulator::new(
        c.clone(),
        Config {
            method: Method::TrBdf2,
            initial_step: 0.01,
            max_step: 0.01,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let orbit = ForcedOrbit::shoot(
        &sim,
        Shooting {
            period: 1.,
            max_newton: 4,
            atol: 1e-9,
            rtol: 1e-7,
        },
    )?;
    for result in [
        orbit.require_stable(),
        c.harmonic_balance(1., 3).map(|_| ()),
    ] {
        let err = result.unwrap_err().to_string();
        assert!(
            err.contains("UNKNOWN") || err.contains("unstable orbit"),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn dense_constant_distinguishes_algebraic_and_fast_common_modes() -> Result<()> {
    // With no shunt the only finite pole is -2. A tiny shunt adds a
    // growing common mode, even when both assembled C matrices coincide.
    for cap in [0., 1e-20] {
        let mut b = CircuitBuilder::new();
        let [a, z] = ["a", "z"].map(|name| b.node(name));
        b.resistor(a, GROUND, 1.);
        b.resistor(z, GROUND, 1.);
        b.vccs(GROUND, z, z, GROUND, 3.);
        b.capacitor(a, z, 1.);
        b.capacitor(a, GROUND, cap);
        let circuit = b.build()?;
        let samples = [circuit.jacobians(0., &[0.; 2])?];
        let result = certify(
            &samples,
            &samples,
            None,
            1.,
            Boundary {
                circuit: Some(&circuit),
                ports: &[],
                analysis: Analysis::Driven,
            },
            1,
            no_refinement,
        );
        if cap == 0. {
            result.map_err(Failure::into_error)?;
        } else {
            let err = result.unwrap_err();
            assert!(err.to_string().contains("non-decaying"), "{err}");
        }
    }
    Ok(())
}

#[test]
fn sparse_event_growth_requires_a_resolved_step() -> Result<()> {
    let mut b = CircuitBuilder::new();
    for i in 0..=MAX_DENSE_ORDER {
        let node = b.node(&format!("x{i}"));
        b.capacitor(node, GROUND, 1.);
        b.resistor(node, GROUND, 1.);
        if i == MAX_DENSE_ORDER {
            b.vccs(GROUND, node, node, GROUND, 2.);
        }
    }
    let circuit = b.build()?;
    let x = vec![0.; MAX_DENSE_ORDER + 1];
    // The last branch has a pole at +1. Coarse implicit propagation
    // alone could make it appear stable.
    assert!(!circuit.growth_resolved(0., &x, 4.)?);
    assert!(circuit.growth_resolved(0., &x, 0.25)?);
    Ok(())
}

#[test]
fn sparse_event_floquet_withholds_an_unresolved_oscillatory_block() -> Result<()> {
    // A single ring has poles -1 - 2 exp(2 pi i k/n). The shifted test
    // proves Re(s) < 2, but the unshifted ring has growing complex pairs.
    let n = MAX_DENSE_ORDER + 1;
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..n).map(|i| b.node(&format!("x{i}"))).collect();
    for (i, &node) in nodes.iter().enumerate() {
        b.capacitor(node, GROUND, 1.);
        b.resistor(node, GROUND, 1.);
        b.vccs(node, GROUND, nodes[(i + 1) % n], GROUND, 2.);
    }
    let circuit = b.build()?;
    assert!(matches!(
        circuit.resolved_growth_frequency(0., &vec![0.; n], 0.25),
        Err(AmsError::FloquetUnresolved(_))
    ));
    Ok(())
}

#[test]
fn sparse_event_floquet_requires_decay_in_the_whole_tank_block() -> Result<()> {
    let check = |shunt: f64, current_loop: bool| -> Result<Option<f64>> {
        let mut b = CircuitBuilder::new();
        let tank = b.node("tank");
        b.capacitor(tank, GROUND, 1.);
        b.vccs(tank, GROUND, tank, GROUND, shunt);
        for i in 1..MAX_DENSE_ORDER {
            let node = b.node(&format!("x{i}"));
            b.resistor(tank, node, 1.);
            b.capacitor(node, GROUND, 1e-4);
        }
        b.inductor(tank, GROUND, 1.);
        if current_loop {
            let mid = b.node("mid");
            b.resistor(mid, GROUND, 1.);
            b.capacitor(mid, GROUND, 1.);
            b.inductor(tank, mid, 1.);
            b.inductor(mid, GROUND, 1.);
        }
        let circuit = b.build()?;
        circuit.resolved_growth_frequency(0., &vec![0.; circuit.physical_unknowns()], 0.125)
    };
    assert_eq!(check(0.1, false)?, Some(0.));
    // The tank diagonal stays positive. Clearing s(1 + 1e-4 s) from
    // the admittance leaves a cubic with negative linear coefficient.
    assert!(matches!(
        check(-0.1, false),
        Err(AmsError::FloquetUnresolved(_))
    ));
    // A circulating current in a closed loop of three ideal inductors never decays.
    assert!(matches!(
        check(0.1, true),
        Err(AmsError::FloquetUnresolved(_))
    ));
    Ok(())
}

#[test]
fn sparse_rc_blocks_do_not_mask_stiff_growth_or_marginal_poles() -> Result<()> {
    let mut pencil = identity_pencil(260);
    pencil.1.add(0, 1, -1.);
    pencil.1.add(1, 0, -1.);
    pencil.1.add(2, 2, 1e-7 - 1.);
    let samples = [pencil.clone()];
    certify(
        &samples,
        &samples,
        None,
        1.,
        Boundary::default(),
        1,
        no_refinement,
    )
    .map_err(Failure::into_error)?;
    for g in [-1e15, -9., 0., 1e-12] {
        let mut bad = pencil.clone();
        bad.0.add(3, 3, g - 1.);
        let samples = [bad];
        assert!(
            certify(
                &samples,
                &samples,
                None,
                1.,
                Boundary::default(),
                1,
                no_refinement
            )
            .is_err(),
            "g={g}"
        );
    }
    Ok(())
}

#[test]
fn varying_rc_needs_one_charge_norm_for_the_whole_period() {
    let rows = [0, 1];
    let certify = |samples: &[Jacobian]| varying_rc_decay(samples, &rows, &rows, DECAY_MARGIN);
    let mut first = identity_pencil(2);
    first.0.add(0, 1, -3.);
    let mut second = first.clone();
    second.1.add(0, 0, 2.);
    assert!(certify(&[first.clone(), second.clone()]));
    second.1.add(0, 1, 0.1);
    assert!(!certify(&[first.clone(), second]));

    // Both triangular systems decay in isolation. Switching the direction
    // of gain every second gives a period map with radius > 1.
    let mut reverse = identity_pencil(2);
    reverse.0.add(1, 0, -3.);
    assert!(certify(std::slice::from_ref(&reverse)));
    assert!(!certify(&[first, reverse]));

    // A series resistor to a pinned supply is a shunt after elimination.
    // Reversing just its KCL stamp turns it into a negative conductance.
    let mut branch = (Matrix::new(2), Matrix::new(2));
    branch.0.add(0, 1, 1.);
    branch.0.add(1, 0, 1.);
    branch.0.add(1, 1, -0.5);
    branch.1.add(0, 0, 1.);
    assert!(certify(std::slice::from_ref(&branch)));
    branch.0.add(0, 1, -2.);
    assert!(!certify(&[branch]));
}

#[test]
fn wave_scaling_rejects_unity_or_growing_round_trips() {
    // A large launch in one direction needs many powers to contract.
    let check = |gain| wave_contraction(&[vec![0., 128.], vec![gain / 128., 0.]]);
    assert!(check(0.99));
    assert!(!check(1.));
    assert!(!check(1.01));
}

#[test]
fn floquet_chained_rc_keeps_exact_ties_but_never_rounds_away_a_deficit() {
    // Four 0.1 S links sum to exactly 0.4 S, though three round up.
    let mut g = Matrix::new(5);
    let mut c = Matrix::new(5);
    for i in 0..5 {
        c.add(i, i, 1.);
        g.add(i, i, 0.4);
        for j in 0..5 {
            if j != i {
                g.add(i, j, -0.1);
            }
        }
    }
    let mut pencil = (g, c);
    assert!(!chained_rc_decay(&pencil, DECAY_MARGIN));
    pencil.0.add(0, 0, 0.4_f64.next_up() - 0.4);
    assert!(!chained_rc_decay(&pencil, 0.));
    pencil.0.add(0, 0, 0.1);
    assert!(chained_rc_decay(&pencil, DECAY_MARGIN));
    // A one-ulp increase in the last link is lost in the rounded radius.
    pencil.0.add(4, 3, 0.1 - 0.1_f64.next_up());
    assert!(!chained_rc_decay(&pencil, DECAY_MARGIN));
}

#[test]
fn floquet_directed_cycle_reaches_a_single_strict_row() -> Result<()> {
    // (2 + sC)(1 + sC)^(n-1) = 1. Only row zero has a return and
    // fast poles cluster near -1 under the midpoint map.
    let n = 513;
    let mut g = Matrix::new(n);
    let mut c = Matrix::new(n);
    for i in 0..n {
        g.add(i, i, 1.);
        g.add(i, (i + 1) % n, -1.);
        c.add(i, i, 1e-12);
    }
    g.add(0, 0, 1.);
    let pencil = (g, c);
    let rows = (0..n).collect::<Vec<_>>();
    let (roots, resolved) = sparse_spectrum(
        std::slice::from_ref(&pencil),
        &rows,
        1e6,
        &vec![false; n],
        &vec![None; n],
        None,
        SparseMesh::Constant,
    )
    .map_err(Failure::into_error)?;
    assert!(roots.is_empty() && resolved);
    // A path alone does not establish a requested minimum rate.
    assert!(!chained_rc_decay(&pencil, 1e11));
    Ok(())
}

#[test]
fn floquet_one_way_coupling_cannot_ground_a_floating_or_active_island() {
    let mut pencil = identity_pencil(MAX_DENSE_ORDER + 1);
    // The strict row sees the pair, but neither row can reach it.
    pencil.0.add(0, 1, -0.5);
    pencil.0.add(1, 2, -1.);
    pencil.0.add(2, 1, -1.);
    let check = |sample, f0| {
        certify(
            &[sample],
            &[],
            None,
            f0,
            Boundary::default(),
            1,
            no_refinement,
        )
    };
    assert!(check(pencil.clone(), 1.).is_err());
    let mut active = pencil.clone();
    active.0.add(2, 2, -1e-12);
    // At 1 µHz the pole near +5e-13 /s is well resolved.
    assert!(matches!(check(active, 1e-6), Err(Failure::Growing(_))));
    // Reverse the flux sign in C and remove both diagonal losses.
    // The LC block has det(G + s C) = -(1 + s²).
    pencil.0.add(1, 1, -1.);
    pencil.0.add(2, 2, -1.);
    pencil.1.add(2, 2, -2.);
    assert!(check(pencil, 1.).is_err());
}

#[test]
fn loaded_rc_networks_replay_shooting_and_hb_bit_exactly() -> Result<()> {
    use crate::floquet::{ForcedOrbit, NoiseReadout, Shooting};
    use crate::{Config, Method, Simulator};

    // A one-column grid is a ladder. Drive and load opposite corners.
    for (n, width) in [(513_usize, 1), (600, 1), (1000, 1), (529, 23), (625, 25)] {
        let run = |threads| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let input = b.node("n0");
            let wave = AnalyticWaveform::parse("sin", &[0., 1., 1e6], 1e-9, 1e-6)?;
            b.named_voltage("v1", input, GROUND, Source::Analytic(wave), Z::new(1., 0.))?;
            let nodes: Vec<_> = (1..=n).map(|i| b.node(&format!("n{i}"))).collect();
            let (r, cap) = if width == 1 {
                (1000. / n as f64, 1e-9 / n as f64)
            } else {
                (10., 10e-12)
            };
            b.resistor(input, nodes[0], r);
            for (i, &v) in nodes.iter().enumerate() {
                b.capacitor(v, GROUND, cap);
                if i >= width {
                    b.resistor(nodes[i - width], v, r);
                }
                if i % width != 0 {
                    b.resistor(nodes[i - 1], v, r);
                }
            }
            let out = nodes[n - 1];
            b.resistor(out, GROUND, 500.);
            let c = b.build()?;
            c.set_osdi_workers(threads);
            // Check the direct proof separately so the scaled fallback
            // cannot hide a missed tie on a ladder or four-way junction.
            let sample = c.transient_jacobians(0., &c.initial())?;
            let rows = charge_rows(std::slice::from_ref(&sample));
            let mut local = vec![usize::MAX; sample.0.dim()];
            let block = block_pencil(&sample, &rows, &mut local);
            assert!(chained_rc_decay(&block, DECAY_MARGIN * 1e6));
            let rhs = c.ac_rhs(Some("v1"))?;
            let hb = c.harmonic_balance(1e6, 3)?;
            let bands = c.hb_pac(&hb, 1e5, &rhs)?;
            let noise = c.hb_model_noise(&hb, 1e5, [(out, GROUND); 2], false)?;
            let sim = Simulator::new(
                c,
                Config {
                    method: Method::TrBdf2,
                    initial_step: 1e-9,
                    max_step: 1e-9,
                    adaptive: false,
                    osdi_workers: threads,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1e-6,
                    max_newton: 10,
                    atol: 1e-9,
                    rtol: 1e-7,
                },
            )?;
            orbit.require_stable()?;
            let pac = orbit.pac(1e5, &rhs, out, 0)?;
            let psd = orbit.model_noise(1e5, (out, GROUND), NoiseReadout::TimeAverage, false)?;
            if n == 513 {
                // Back-substitute I += jwCV and V += RI from the load.
                // Allow 1 µV of TR-BDF2 error at the final strobe.
                let expected = -0.203506372723511;
                assert!((2. * hb.harmonics[1][out.0].re - expected).abs() < 1e-10);
                assert!((orbit.samples().last().unwrap().1[out.0] - expected).abs() < 1e-6);
            }
            assert!((pac.sideband - bands[3][out.0]).abs() < 1e-7);
            assert!(psd > 0. && (noise.output_psd[0][0].re / psd - 1.).abs() < 1e-7);
            let mut bits: Vec<_> = hb
                .harmonics
                .iter()
                .chain(&bands)
                .flatten()
                .chain([
                    &pac.sideband,
                    &pac.strobe,
                    &noise.output_psd[0][0],
                    &noise.half_band_psd[0][0],
                ])
                .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
                .collect();
            bits.push(psd.to_bits());
            for (t, x) in orbit.samples() {
                bits.push(t.to_bits());
                bits.extend(x.iter().map(|v| v.to_bits()));
            }
            Ok(bits)
        };
        let serial = run(1)?;
        for threads in [4, 8] {
            assert!(serial == run(threads)?, "{n} nodes, {threads} threads");
        }
    }
    Ok(())
}

#[test]
fn driven_ladder_and_independent_diode_share_only_the_ideal_source() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let wave = AnalyticWaveform::parse("sin", &[0.5, 0.1, 1e6], 1e-9, 1e-6)?;
    b.voltage(input, GROUND, Source::Analytic(wave));
    let mut out = input;
    for i in 1..=100 {
        let next = b.node(&format!("x{i}"));
        b.resistor(out, next, 10.);
        b.capacitor(next, GROUND, 10e-12);
        out = next;
    }
    // The diode genuinely modulates one pole, but cannot feed back
    // through the ideal source into any of the ladder's 100 poles.
    let d = b.node("d");
    b.resistor(input, d, 1e3);
    b.capacitor(d, GROUND, 100e-12);
    b.diode(d, GROUND, 1e-14, 0.025865);
    let c = b.build()?;
    let orbit = c.harmonic_balance(1e6, 9)?;
    assert!(orbit.harmonics[2][d.0].abs() > 1e-6);
    assert!((2. * orbit.harmonics[1][out.0].abs() - 0.034574289434048).abs() < 1e-12);
    Ok(())
}

#[test]
fn driven_lumped_limit_does_not_extend_to_wave_or_autonomous_systems() -> Result<()> {
    let samples = [identity_pencil(256)];
    certify(
        &samples,
        &samples,
        None,
        1.,
        Boundary::default(),
        20,
        no_refinement,
    )
    .map_err(Failure::into_error)?;
    let samples = [identity_pencil(65)];
    let ports = [WavePort {
        input: Node(0),
        launch: vec![],
        group: 0,
    }];
    let wave = certify(
        &samples,
        &samples,
        None,
        1.,
        Boundary {
            ports: &ports,
            circuit: None,
            analysis: Analysis::Driven,
        },
        20,
        no_refinement,
    )
    .unwrap_err();
    assert!(wave.to_string().contains("dense dimension limit"), "{wave}");
    let auto = check_autonomous(&samples, &[None; 65], 1., false, |_| {
        Err(error("sampled autonomous pencil"))
    })
    .unwrap_err();
    assert!(
        auto.to_string().contains("sampled autonomous pencil"),
        "{auto}"
    );
    Ok(())
}

#[test]
fn batch_storage_and_cumulative_refinement_work_are_bounded() -> Result<()> {
    let n = 256;
    let pencil = identity_pencil(n);
    let workers = batch_size(n, &pencil, 20, 65)?;
    assert!((1..20).contains(&workers));
    assert_eq!(batch_size(n, &pencil, 1, 65)?, 1);
    assert!(batch_size(1, &identity_pencil(2048), 20, 65).is_err());
    assert!(check_mesh(&pencil, 1 << 20).is_err());
    // At maximum order 4096 sample solves exactly exhaust the budget.
    check_lumped_work(n, 4096)?;
    assert!(check_lumped_work(n, 4097).is_err());
    Ok(())
}

#[test]
fn hundred_row_radius_matches_serial_to_the_bit() -> Result<()> {
    let n = 100;
    let count = 43; // two full 20-worker batches and a short tail
    let rows: Vec<_> = (0..n).collect();
    let samples: Vec<_> = (0..count)
        .map(|k| {
            let (mut g, c) = identity_pencil(n);
            // Noncommuting shears on the two least damped rows.
            let phase = std::f64::consts::TAU * k as f64 / count as f64;
            g.add(0, 0, -0.2);
            g.add(1, 1, -0.4);
            g.add(0, 1, 0.2 * phase.sin());
            g.add(1, 0, 0.3 * phase.cos());
            (g, c)
        })
        .collect();
    let (serial, _) =
        multipliers(&samples, &rows, 1., &[], None, false, 1).map_err(Failure::into_error)?;
    assert!(serial.iter().all(|z| z.abs() > 0. && z.abs() < 1.));
    let (parallel, _) =
        multipliers(&samples, &rows, 1., &[], None, false, 20).map_err(Failure::into_error)?;
    for (a, b) in serial.iter().zip(parallel) {
        assert_eq!(
            [a.re.to_bits(), a.im.to_bits()],
            [b.re.to_bits(), b.im.to_bits()]
        );
    }
    Ok(())
}

#[test]
fn dense_reactive_stencil_uses_the_union_of_sampled_charge_edges() -> Result<()> {
    // A compact adapter reserves all terminal pairs, including ground.
    // The true charge is exchanged only among the three internal nodes.
    struct Dense([Node; 4]);
    impl crate::DeviceEval for Dense {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn evaluate(
            &self,
            _: &crate::EvalPoint<'_>,
            _: &mut crate::LocalStamp,
        ) -> crate::EvalFlags {
            crate::EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let [a, mid, z] = ["a", "mid", "z"].map(|name| b.node(name));
    b.device(Box::new(Dense([a, mid, z, GROUND])));
    for node in [a, mid, z] {
        b.resistor(node, GROUND, 1.);
    }
    let c = b.build()?;
    let pencil = |i, j| {
        let mut cap = Matrix::new(3);
        for (row, col) in [(i, j), (j, i)] {
            cap.add(row, row, 1.);
            cap.add(row, col, -1.);
        }
        (identity_pencil(3).0, cap)
    };
    let mut samples = [pencil(0, 1), pencil(1, 2)];
    let plan = FloatingPlan::build(&c, &samples);
    assert_eq!(plan.eliminations.len(), 1);
    let group = &plan.eliminations[0];
    assert_eq!(group.rows, [0, 1, 2]);
    assert_eq!(group.hub, 0);
    assert!(group.subtract.is_some());
    samples[1].1.add(2, 2, 1e-8);
    assert!(FloatingPlan::build(&c, &samples).eliminations.is_empty());
    assert!(plan.apply_one(&mut samples[1]).is_err());
    Ok(())
}

#[test]
fn algebraic_and_fixed_rows_do_not_veto_a_changing_charge_block() -> Result<()> {
    let mut blocks = ChargeBlocks::new(3);
    for value in [0.4, 0.5] {
        let mut map = vec![vec![Z::default(); 3]; 3];
        map[0][1].re = 1.;
        map[1][1].re = value;
        map[1][2].re = 0.1;
        map[2][1].re = 0.1;
        map[2][2].re = 0.5;
        blocks.observe(&map);
    }
    assert!(blocks
        .resolved(&[0, 1, 2], Some(&[true; 3]))
        .map_err(Failure::into_error)?);
    Ok(())
}

#[test]
fn passive_wave_proof_requires_damping_and_independent_current_columns() -> Result<()> {
    let certified = |load, parallel, clamp| -> Result<bool> {
        let mut b = CircuitBuilder::new();
        let [near, far, out] = ["near", "far", "out"].map(|name| b.node(name));
        b.voltage(near, GROUND, crate::Source::Dc(0.));
        b.tline(crate::Tline {
            p1: near,
            n1: GROUND,
            p2: far,
            n2: GROUND,
            z0: 50.,
            td: 1e-9,
        })?;
        b.resistor(far, GROUND, 50.);
        b.inductor(far, out, 1e-8);
        b.capacitor(out, GROUND, 1e-11);
        b.vccs(out, GROUND, out, GROUND, 1. / load);
        if parallel {
            b.inductor(far, out, 2e-8);
        }
        if clamp {
            b.voltage(far, GROUND, crate::Source::Dc(0.));
        }
        let c = b.build()?;
        let (_, cap) = c.transient_jacobians(0., &c.initial())?;
        let orbit = HarmonicBalance {
            frequency_hz: 1e6,
            harmonics: vec![vec![Z::default(); cap.dim()]; 2],
            fft_size: 16,
        };
        Ok(dissipative_wave_load(&c, &cap, &wave_ports(&c)?, &orbit))
    };
    assert!(certified(50., false, false)?);
    assert!(!certified(-50., false, false)?);
    // Neither circulating flux nor a line shorted at both ends decays.
    assert!(!certified(50., true, false)?);
    assert!(!certified(50., false, true)?);
    Ok(())
}

// Same dense current stencil as a typed I(out) <+ gain*tanh(scale*V(in)).
// The input is read only and the last terminal is the reference return.
struct TanhGm([Node; 3], f64, f64);

impl crate::DeviceEval for TanhGm {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        Some(crate::fnv1a(self.1.to_bits(), &self.2.to_le_bytes()))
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
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn evaluate(&self, p: &crate::EvalPoint<'_>, s: &mut crate::LocalStamp) -> crate::EvalFlags {
        let v = (self.2 * (p.x[0] - p.x[2])).tanh();
        let g = self.1 * self.2 * (1. - v * v);
        s.f[1] = self.1 * v;
        s.f[2] = -s.f[1];
        s.jf[3..].copy_from_slice(&[g, 0., -g, -g, 0., g]);
        crate::EvalFlags::default()
    }
}

#[test]
fn pierce_slow_bias_tracks_the_thermal_seed_to_saturation() -> Result<()> {
    let run = |threads| -> Result<_> {
        let point = pierce(threads, 1e6, 0.)?;
        let r = point.report.unwrap();
        let f = point.orbit.frequency_hz;
        assert!(r.coupled && r.one_minus_mu2 > 0.);
        // Independent 31-harmonic operating point.
        assert!((f - 10_009_855.949).abs() < 0.01);
        assert!((r.arm_current_a - 2.2314e-3).abs() < 1e-7);
        assert!((-r.neg_r_start_ohm / r.esr_ohm - 3.114).abs() < 1e-3);
        // Carrier RK4 at 1024 steps per 100 ns from the thermal arm
        // current alone. Interpolate |I| peaks to 10% and 90% of
        // 2.231402 mA. Doubling from 512 moved both by < 0.5 ns.
        assert!((r.t_start_s - 3.919204e-3).abs() < 60e-9);
        assert!((r.t_90_s - 5.422273e-3).abs() < 60e-9);
        Ok([f, r.arm_current_a, r.t_start_s, r.t_90_s, r.mu2_abs].map(f64::to_bits))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

// A square-law current from the gate to ground rectifies the drain swing.
struct Rectifier([Node; 2], f64);

impl crate::DeviceEval for Rectifier {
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
    fn evaluate(&self, p: &crate::EvalPoint<'_>, s: &mut crate::LocalStamp) -> crate::EvalFlags {
        s.f[1] = self.1 * p.x[0].powi(2);
        s.jf[2] = 2. * self.1 * p.x[0];
        crate::EvalFlags::default()
    }
}

fn pierce(threads: usize, rg: f64, rectifier: f64) -> Result<crate::ResonatorPoint> {
    let build = |arm: bool| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [d, g] = ["d", "g"].map(|s| b.node(s));
        b.inductor(d, GROUND, 1e-3);
        b.resistor(d, GROUND, 20e3);
        b.device(Box::new(TanhGm([g, d, GROUND], 0.15e-3, 2.)));
        b.resistor(g, GROUND, rg);
        if rectifier != 0. {
            b.device(Box::new(Rectifier([d, g], rectifier)));
        }
        for v in [g, d] {
            b.capacitor(v, GROUND, 20e-12);
        }
        b.capacitor(d, g, 3e-12);
        let mut pins = [[GROUND; 2]; 3];
        if arm {
            let [a, z] = ["m1", "m2"].map(|s| b.node(s));
            b.inductor(d, a, 10e-3);
            b.resistor(a, z, 30.);
            b.capacitor(z, g, 0.02533e-12);
            pins = [[d, a], [a, z], [z, g]];
        }
        let c = b.build()?;
        c.set_osdi_workers(threads);
        Ok((c, pins))
    };
    let (full, pins) = build(true)?;
    let open = build(false)?.0;
    let options = crate::AutoHb {
        probe: (pins[0][0], pins[2][1]),
        frequency_band_hz: (9.9e6, 10.2e6),
        harmonics: 22,
        initial_amplitude: 0.02,
    };
    full.harmonic_balance_resonator(&open, options, pins, true)
}

#[test]
fn pierce_rectified_gate_bias_tracks_slow_and_fast_startup() -> Result<()> {
    // Same carrier RK4 reference, using the indicated final arm currents.
    // Refining from 512 to 1024 steps per 100 ns moved each time by < 1 ns.
    for (rg, coupled, current, t10, t90) in [
        (1e6, true, 2.222947e-3, 3.917967e-3, 5.416341e-3),
        (1e5, false, 2.055379e-3, 4.114536e-3, 5.623247e-3),
    ] {
        let run = |threads| -> Result<_> {
            let point = pierce(threads, rg, 0.1 / rg)?;
            let r = point.report.unwrap();
            let h = &point.orbit.harmonics;
            // The drain inductor shorts DC. Gate KCL gives Vg = -0.1 <Vd²>.
            let bias = h[0][1].re;
            let mean_square = 2. * h[1..].iter().map(|v| v[0].norm2()).sum::<f64>();
            assert!(bias < -0.01 && (bias + 0.1 * mean_square).abs() < 1e-10);
            assert_eq!(r.coupled, coupled);
            assert!((r.arm_current_a - current).abs() < 1e-9);
            assert!((r.t_start_s - t10).abs() < 60e-9);
            assert!((r.t_90_s - t90).abs() < 60e-9);
            Ok([bias, r.arm_current_a, r.t_start_s, r.t_90_s].map(f64::to_bits))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn unilateral_dense_current_preserves_both_rc_poles() -> Result<()> {
    use crate::floquet::{ForcedOrbit, NoiseReadout, NoiseSource, NoiseSpectrum, Shooting};
    use crate::{Config, Method, Simulator};
    let stage = |cg, cl| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [s, input, out] = ["s", "in", "out"].map(|name| b.node(name));
        let wave = AnalyticWaveform::parse("sin", &[0., 0.2, 1e6], 1e-9, 1e-6)?;
        b.voltage(s, GROUND, Source::Analytic(wave));
        b.resistor(s, input, 1e3);
        b.resistor(out, GROUND, 1e3);
        for (v, present) in [(input, cg), (out, cl)] {
            if present {
                b.capacitor(v, GROUND, 10e-12);
            }
        }
        b.device(Box::new(TanhGm([input, out, GROUND], 1e-3, 1.)));
        Ok((b, out))
    };
    let shoot = |c, threads| -> Result<_> {
        let sim = Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                initial_step: 1e-9,
                max_step: 1e-9,
                adaptive: false,
                osdi_workers: threads,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 1e-6,
                max_newton: 10,
                atol: 1e-9,
                rtol: 1e-7,
            },
        )
    };
    let run = |threads, cg, cl| -> Result<_> {
        let (b, out) = stage(cg, cl)?;
        let c = b.build()?;
        c.set_osdi_workers(threads);
        let hb = c.harmonic_balance(1e6, 5)?;
        let peak = 2. * hb.harmonics[1][out.0].abs();
        if cg && cl {
            assert!((peak - 0.1972552).abs() < 1e-7);
        }
        let noise = |_: f64, _: &[f64]| {
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(1e-22),
            )])
        };
        let hb_psd = c.hb_pnoise(&hb, 1e5, out, noise)?.output_psd;
        let orbit = shoot(c, threads)?;
        orbit.require_stable()?;
        let pss_psd = orbit.pnoise(1e5, out, NoiseReadout::TimeAverage, noise)?;
        // White current injected after the mixer sees just the output RC.
        let wc = if cl {
            std::f64::consts::TAU * 1e5 * 10e-12
        } else {
            0.
        };
        let expected = 1e-22 / (1e-6 + wc * wc);
        assert!((hb_psd / expected - 1.).abs() < 1e-10);
        assert!((pss_psd / expected - 1.).abs() < 1e-5);
        Ok([peak, hb_psd, pss_psd].map(f64::to_bits))
    };
    for (cg, cl) in [(true, true), (true, false), (false, true)] {
        assert_eq!(run(1, cg, cl)?, run(4, cg, cl)?);
    }
    for threads in [1, 4] {
        let (mut b, out) = stage(true, true)?;
        // The varying gm is unilateral. The output pole is +10^6 /s.
        b.vccs(out, GROUND, out, GROUND, -1.01e-3);
        let c = b.build()?;
        c.set_osdi_workers(threads);
        let hb = c.harmonic_balance(1e6, 5).unwrap_err();
        let pss = shoot(c, threads)?.require_stable().unwrap_err();
        for err in [hb, pss] {
            assert!(err.to_string().contains("unstable orbit"), "{err}");
        }
    }
    Ok(())
}

#[test]
fn charged_junction_behind_passive_waves_matches_lumped_drive() -> Result<()> {
    use crate::{passive::PassiveModel, DiodeCapacitance, Tline};
    let run = |threads, line, tt, distributed| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [s, out] = ["s", "b"].map(|name| b.node(name));
        let wave = AnalyticWaveform::parse("sin", &[0.6, 0.05, 1e6], 1e-9, 1e-6)?;
        let branch = b.voltage(s, GROUND, Source::Analytic(wave));
        let drive = if line && distributed {
            let a = b.node("a");
            b.tline(Tline {
                p1: a,
                n1: GROUND,
                p2: out,
                n2: GROUND,
                z0: 50.,
                td: 10e-9,
            })?;
            a
        } else {
            out
        };
        b.resistor(s, drive, 50.);
        if !line && distributed {
            let load = PassiveModel::from_modes(vec![0.], vec![30. / 130.], vec![])?;
            b.passive_nport(&[(out, GROUND, 50.)], load.into())?;
        } else {
            b.resistor(out, GROUND, if line { 1e3 } else { 80. });
        }
        let (cjo, transit) = if tt { (0., 1e-9) } else { (1e-11, 0.) };
        b.diode_with_capacitance(
            out,
            GROUND,
            1e-12,
            0.025865,
            DiodeCapacitance::new(cjo, 1., 0.5, 0.5, transit)?,
        );
        let c = b.build()?;
        c.set_osdi_workers(threads);
        let hb = c.harmonic_balance(1e6, 9)?;
        let mut rhs = vec![Z::default(); c.initial().len()];
        rhs[branch.0].re = 1.;
        let pac = c.hb_pac(&hb, 1e5, &rhs)?;
        let psd = c
            .hb_pnoise_devices(&hb, 1e5, [(out, GROUND); 2])?
            .output_psd[0][0]
            .re;
        assert!(psd > 0. && psd.is_finite());
        Ok([2. * hb.harmonics[1][out.0].abs(), pac[9][out.0].abs(), psd])
    };
    for (line, tt) in [(true, false), (true, true), (false, false)] {
        let reference = run(1, line, tt, false)?;
        let one = run(1, line, tt, true)?;
        let four = run(4, line, tt, true)?;
        assert_eq!(one.map(f64::to_bits), four.map(f64::to_bits));
        // A matched line changes only the drive phase. S11 = 30/130
        // represents 80 ohms, including its thermal emission.
        for (x, y) in one.into_iter().zip(reference) {
            assert!((x / y - 1.).abs() < 1e-7, "{x} vs {y}");
        }
    }
    Ok(())
}

#[test]
fn wave_driven_rc_can_be_downstream_but_must_decay() -> Result<()> {
    let line = "V1 s 0 SIN(0.6 0.05 1meg)
        Rs s a 50
        T1 a 0 z 0 z0=50 td=10n
        Rb z 0 1k";
    let buffer = format!(
        "{line}
        D1 z 0 dm
        .model dm d(is=1e-12)
        E1 e 0 z 0 1
        R9 e f 1k
        C9 f 0 10p"
    );
    let c = crate::parse_netlist(&buffer)?;
    let y = c.harmonic_balance(1e6, 9)?.harmonics;
    let response = y[1][c.node("z").unwrap().0] / Z::new(1., std::f64::consts::TAU * 1e-2);
    assert!((response - y[1][c.node("f").unwrap().0]).abs() < 1e-10);
    let active = crate::parse_netlist(&format!("{buffer}\nGbad f 0 f 0 -2m"))?;
    let err = active.harmonic_balance(1e6, 9).unwrap_err();
    assert!(err.to_string().contains("Floquet"), "{err}");

    // Common-source stage in saturation, zero channel length modulation.
    // The line and gate resistor divide the drive by 1.05. Only gm(t)
    // varies. With MJ=0 the drain junction adds CBD directly to Cl.
    let stage = |model: &str| {
        format!(
            "{line}
            Vdd vdd 0 1.5
            Rd vdd b 1k
            M1 b z 0 0 nm w=10u l=1u
            .model nm nmos(level=1 vto=0.4 kp=100u {model})
            Cl b 0 10p"
        )
    };
    for (model, tau) in [("", 10e-9), ("cbd=10p mj=0", 20e-9)] {
        let run = |threads| -> Result<_> {
            let mos = crate::parse_netlist(&stage(model))?;
            mos.set_osdi_workers(threads);
            let hb = mos.harmonic_balance(1e6, 9)?;
            let peak = 2. * hb.harmonics[1][mos.node("b").unwrap().0].abs();
            let expected =
                (0.6 / 1.05 - 0.4) * 0.05 / 1.05 / 1f64.hypot(std::f64::consts::TAU * 1e6 * tau);
            assert!((peak - expected).abs() < 1e-8, "{peak} vs {expected}");
            Ok(hb)
        };
        assert!(same_orbit(&run(1)?, &run(4)?));
    }
    for threads in [1, 4] {
        // Gate-drain overlap lets stored charge launch a wave back onto the line.
        let feedback = crate::parse_netlist(&stage("cgdo=100p"))?;
        feedback.set_osdi_workers(threads);
        let err = feedback.harmonic_balance(1e6, 9).unwrap_err();
        assert!(err.to_string().contains("dynamic wave feedback"), "{err}");

        // With 20 pF and 1 mH, -0.4 uS net gives poles near +1e4 ± 7.07e6j.
        // Backward Euler hides this growth on the initial grids. Once sampled
        // gm is identified as unilateral the fixed output block must still fail.
        let mos = crate::parse_netlist(&format!(
            "{}\nLr b vdd 1m\nGbad b vdd b vdd -1.0004m",
            stage("cbd=10p mj=0")
        ))?;
        mos.set_osdi_workers(threads);
        let err = mos.harmonic_balance(1e6, 9).unwrap_err();
        assert!(err.to_string().contains("unstable orbit"), "{err}");
    }
    Ok(())
}

#[test]
fn static_line_charge_with_negative_conductance_refuses_mos_orbit() -> Result<()> {
    // At DC the source contributes 10 mS to z, less than the 15 mS
    // negative conductance. Disconnecting the waves hides this growth.
    check_line_pad_refusal(-0.3, "Gneg z 0 z 0 -15m")
}

#[test]
fn passive_line_pad_at_mos_gate_is_undecidable() -> Result<()> {
    // Removing Gneg leaves M1 off. Also restore its original gate bias
    // so the same passive pad drives a varying transconductance.
    check_line_pad_refusal(-0.3, "")?;
    check_line_pad_refusal(0.6, "")
}

fn check_line_pad_refusal(bias: f64, shunt: &str) -> Result<()> {
    use super::super::HbInputDiagnostic;

    let run = |threads| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "V1 s 0 SIN({bias} 0.05 1meg)
            Rs s a 100
            T1 a 0 z 0 z0=50 td=10n
            Cz z 0 1n
            {shunt}
            Vdd vdd 0 1.5
            Rd vdd b 1k
            M1 b z 0 0 nm w=10u l=1u
            .model nm nmos(level=1 vto=0.4 kp=100u)
            Cl b 0 10p"
        ))?;
        c.set_osdi_workers(threads);
        let orbit = driven_regressions::stationary(&c, 9)?;
        let dc: Vec<_> = orbit.harmonics[0].iter().map(|z| z.re).collect();
        let (_, cap) = c.transient_jacobians(0., &dc)?;
        // The whole-load proof excludes MOS devices. Cz can return a
        // wave even with a passive termination, so stability stays unknown.
        assert!(!dissipative_wave_load(&c, &cap, &wave_ports(&c)?, &orbit));
        let err = c.harmonic_balance(1e6, 9).unwrap_err();
        assert_eq!(
            HbInputDiagnostic::from_error(&err),
            Some(HbInputDiagnostic::StabilityUndecidable)
        );
        let err = err.to_string();
        assert!(err.contains("dynamic wave feedback"), "{err}");
        Ok((orbit, err))
    };
    let (one, err) = run(1)?;
    let (four, other) = run(4)?;
    assert!(same_orbit(&one, &four));
    assert_eq!(err, other);
    Ok(())
}

#[test]
fn fast_junction_modulation_can_exhaust_wave_damping() -> Result<()> {
    let c = crate::parse_netlist(
        "Rs a 0 50
        T1 a 0 b 0 z0=50 td=10n
        Rb b 0 1k
        D1 b 0 dm
        .model dm d(is=1e-12 cjo=10p)",
    )?;
    let b = c.node("b").unwrap().0;
    let (_, cap) = c.transient_jacobians(0., &c.initial())?;
    let ports = wave_ports(&c)?;
    let mut orbit = HarmonicBalance {
        frequency_hz: 1e6,
        harmonics: vec![vec![Z::default(); cap.dim()]; 2],
        fft_size: 16,
    };
    orbit.harmonics[0][b].re = 0.25;
    orbit.harmonics[1][b].re = 0.05;
    assert!(dissipative_wave_load(&c, &cap, &ports, &orbit));
    orbit.frequency_hz = 1e9;
    assert!(!dissipative_wave_load(&c, &cap, &ports, &orbit));
    Ok(())
}

#[test]
fn reverse_level_one_junction_bounds_both_sides_of_the_leakage_join() -> Result<()> {
    let line = "Rs s a 50
        T1 a 0 b 0 z0=50 td=10n
        Rb b 0 1k
        D1 b 0 dm";
    let run = |threads| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "V1 s 0 SIN(-0.5 0.05 1meg)\n{line}\n.model dm d(level=1 is=1p cjo=10p)"
        ))?;
        assert!(c.core.diodes[0].level_one);
        c.set_osdi_workers(threads);
        c.harmonic_balance(1e6, 9)
    };
    assert!(same_orbit(&run(1)?, &run(4)?));

    let c = crate::parse_netlist(&format!(
        "V1 s 0 0\n{line}\n.model dm d(level=1 is=1m tt=1n)"
    ))?;
    let b = c.node("b").unwrap().0;
    let vt = c.core.diodes[0].vt;
    let (_, cap) = c.transient_jacobians(0., &c.initial())?;
    let ports = wave_ports(&c)?;
    let mut orbit = HarmonicBalance {
        frequency_hz: 1e6,
        harmonics: vec![vec![Z::default(); cap.dim()]; 2],
        fft_size: 16,
    };
    orbit.harmonics[0][b].re = -3. * vt;
    orbit.harmonics[1][b].re = 0.025 * vt;
    assert!(dissipative_wave_load(&c, &cap, &ports, &orbit));
    // At 8 GHz the upper endpoint alone costs 2.54 mS, below the
    // 2.80 mS available. The left limit at -3 VT costs 3.23 mS.
    orbit.frequency_hz = 8e9;
    assert!(!dissipative_wave_load(&c, &cap, &ports, &orbit));
    Ok(())
}

#[test]
fn reverse_level_one_mixed_charge_uses_emission_scaled_voltage() -> Result<()> {
    let run = |threads| -> Result<_> {
        let c = crate::parse_netlist(
            "V1 s 0 SIN(-0.25 0.01 1meg)
            Rs s a 50
            T1 a 0 b 0 z0=50 td=10n
            Rb b 0 1k
            D1 b 0 dm
            .model dm d(level=1 n=1.7 is=1m cjo=10p vj=1 m=0.5 tt=1n)",
        )?;
        c.set_osdi_workers(threads);
        let d = &c.core.diodes[0];
        let vt = 1.7 * (crate::device::BOLTZMANN / 1.602176634e-19) * 300.15;
        assert!(d.level_one);
        assert_eq!(d.vt.to_bits(), vt.to_bits());
        let charge = &c.core.devices[d.charge_device.unwrap()].0;
        let join = -3. * vt;
        // TT*G' jumps by 4/3 going left, then falls as |V|^-5.
        // The depletion slope is continuous through the leakage join.
        let right = 1e-9 * 1e-3 * (-3_f64).exp() / vt.powi(2);
        // Only at -4 VT does the reverse slope -4G/V coincide with G/VT.
        for v in [join, join.next_down(), -4. * vt, -5. * vt] {
            let diffusion = if v == join {
                right
            } else {
                (4. / 3.) * right * (join / v).powi(5)
            };
            let expected = 0.5 * 10e-12 / (1. - v).powf(1.5) + diffusion;
            let actual = charge.ac_charge_curvature(v).unwrap();
            assert!(
                (actual / expected - 1.).abs() < 1e-14,
                "{v}: {actual} vs {expected}"
            );
        }
        let orbit = c.harmonic_balance(1e6, 9)?;
        let b = d.p.0;
        let swing: f64 = orbit.harmonics[1..].iter().map(|h| 2. * h[b].abs()).sum();
        assert!(orbit.harmonics[0][b].re + swing < join);
        // At this swing the two terms cost about 0.32 mS/GHz against
        // 1.21 mS available. A second 4/3 factor would reject 3.5 GHz.
        let ports = wave_ports(&c)?;
        let (_, cap) = c.transient_jacobians(0., &c.initial())?;
        let mut probe = orbit.clone();
        probe.frequency_hz = 3.5e9;
        assert!(dissipative_wave_load(&c, &cap, &ports, &probe));
        probe.frequency_hz = 4e9;
        assert!(!dissipative_wave_load(&c, &cap, &ports, &probe));
        Ok(orbit)
    };
    assert!(same_orbit(&run(1)?, &run(4)?));
    Ok(())
}

#[test]
fn charge_and_wave_can_form_a_loop_across_phases() -> Result<()> {
    let ports = [WavePort {
        input: Node(1),
        launch: vec![(Node(1), 0.5)],
        group: 0,
    }];
    let (mut g, mut cap) = identity_pencil(2);
    cap.replace_row(1, vec![]);
    let mut forward = g.clone();
    forward.add(0, 1, 1.);
    // At this phase only the reverse path exists. Stored charge
    // carries the excitation from the preceding phase into the wave.
    g.add(1, 0, 1.);
    let samples = [(forward, cap.clone()), (g, cap)];
    for rows in [&[0][..], &[]] {
        for threads in [1, 4] {
            let err = multipliers(&samples, rows, 1., &ports, None, false, threads).unwrap_err();
            assert!(err.to_string().contains("dynamic wave feedback"), "{err}");
        }
    }
    Ok(())
}

#[test]
fn unilateral_mask_keeps_static_and_late_feedback() -> Result<()> {
    for feedback in [false, true] {
        let mut b = CircuitBuilder::new();
        let [input, out] = ["in", "out"].map(|s| b.node(s));
        for n in [input, out] {
            b.resistor(n, GROUND, 1e3);
            b.capacitor(n, GROUND, 1e-11);
        }
        if feedback {
            b.resistor(out, input, 1e6);
        }
        b.device(Box::new(TanhGm([input, out, GROUND], 1e-3, 1.)));
        let c = b.build()?;
        let fine = [
            c.transient_jacobians(0., &[0., 0.])?,
            c.transient_jacobians(0., &[0.2, 0.])?,
        ];
        let mut history = SampledDrive::new(&c, &fine, &[]).unwrap();
        assert_eq!(history.refined(&fine, 3)?.is_none(), feedback);
        let mut late = fine[1].clone();
        late.0.add(out.0, out.0, 1e-18);
        assert!(history.refined(&[late], 4)?.is_none());
    }
    Ok(())
}

#[test]
fn euler_amplification_is_decided_over_the_full_period() -> Result<()> {
    // One amplifying interval among decaying ones, then the opposite.
    // The local Euler map 1/(1-3/4) is 4 in either case.
    for growing in [false, true] {
        let samples: Vec<_> = (0..64)
            .map(|i| {
                let (mut g, c) = identity_pencil(1);
                g.add(0, 0, if (i == 0) != growing { -49. } else { 63. });
                (g, c)
            })
            .collect();
        let (roots, _) =
            multipliers(&samples, &[0], 1., &[], None, false, 1).map_err(Failure::into_error)?;
        assert_eq!(roots[0].abs() > 1., growing);
    }
    for z in [Z::new(-0.2, 0.), Z::new(1.05, 0.4)] {
        assert!(check_resolved_step(&[vec![z]], 64, crate::Method::BackwardEuler).is_err());
    }
    assert!(check_resolved_step(&[vec![Z::new(4., 0.)]], 64, crate::Method::TrBdf2).is_err());
    Ok(())
}
