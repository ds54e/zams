//! Original-coordinate checks for the robust MNA solver.
use zams_solve::{
    linear::Backend,
    parse_netlist, parse_spice_str,
    sparse_lu::{CscPattern, HelixLu, RefactorStatus},
    Circuit, GROUND,
};

#[test]
fn transpose_respects_matching_scaling_and_block_couplings() {
    // Two coupled 2x2 diagonal blocks, with the rows of the first and
    // last block interleaved in original coordinates.
    let pattern = CscPattern {
        n: 4,
        col_ptr: vec![0, 2, 4, 7, 11],
        row_idx: vec![2, 0, 2, 0, 1, 2, 3, 3, 0, 2, 1],
    };
    let values = [8., 0.001, 2., -0.25, 0.25, 1., 3., -0.5, 0.125, 0.75, 2.];
    for workers in [1, 4] {
        let mut lu = HelixLu::analyze(&pattern, &values, workers).unwrap();
        lu.factor(&values).unwrap();
        assert!(lu.stats().nnz_off_block > 0);
        let expected = [0.125, 2., -1., 3.];
        let mut rhs = [0.; 4];
        for (j, v) in rhs.iter_mut().enumerate() {
            for k in pattern.col_ptr[j]..pattern.col_ptr[j + 1] {
                *v += expected[pattern.row_idx[k]] * values[k];
            }
        }
        lu.solve_transpose(&mut rhs, &mut [0.; 4]);
        for (v, w) in rhs.iter().zip(expected) {
            assert!((v - w).abs() < 1e-12);
        }
    }
}

#[test]
fn condition_estimate_uses_the_current_unscaled_matrix_including_repivots() {
    let p = CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    };
    let diagonal = [1e-7, 0., 0., 1e7];
    let mut lu = HelixLu::analyze(&p, &diagonal, 1).unwrap();
    lu.factor(&diagonal).unwrap();
    assert!((lu.estimate_kappa_1(&diagonal) / 1e14 - 1.).abs() < 1e-14);

    // The old pivot vanishes, forcing the fallback LU.
    let values = [0., 4., 2., 4.];
    assert_eq!(lu.refactor(&values).unwrap(), RefactorStatus::Repivoted);
    let mut rhs = [8., 14.];
    lu.solve_transpose(&mut rhs, &mut [0.; 2]);
    assert_eq!(rhs, [3., 2.]);
    // A^-1 = [-1/2, 1/4; 1/2, 0], hence its largest column sums to one.
    assert!((lu.estimate_kappa_1(&values) - 6.).abs() < 1e-14);
}

fn floating_switch(ron: f64, on: bool, simple: bool) -> Circuit {
    let control = if on { 1 } else { 0 };
    let body = format!("Vcm ref 0 1\nVdrive rail ref dc 1 ac 1\nRfeed rail p 2k\nRload n ref 3k\nVctl ctl 0 {control}\nS1 p n ctl 0 {ron} 1meg 0.5 0\n.option switch=branch");
    if simple {
        parse_netlist(&body).unwrap()
    } else {
        let deck = parse_spice_str(&format!("floating switch\n{body}\n.end"), None).unwrap();
        // This deck contains only built-in elements.
        unsafe { deck.build_circuit().unwrap() }
    }
}

#[test]
fn floating_branch_current_and_five_slots_survive_state_changes() {
    for simple in [false, true] {
        for ron in [0., 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3] {
            let mut c = floating_switch(ron, true, simple);
            let (p, n, i) = (
                c.node("p").unwrap().0,
                c.node("n").unwrap().0,
                c.branch("s1").unwrap().0,
            );
            let mut nnz = None;
            for on in [true, false, true] {
                c.switch_mut(0).on = on;
                let r = if on { ron.max(1e-12) } else { 1e6 };
                let (g, d) = if on { (1., -r) } else { (1. / r, -1.) };
                let a = c.jacobians(0., &c.initial()).unwrap().0;
                assert_eq!(
                    (
                        a.get(p, i),
                        a.get(n, i),
                        a.get(i, p),
                        a.get(i, n),
                        a.get(i, i)
                    ),
                    (1., -1., g, -g, d)
                );
                assert_eq!((a.get(p, n), a.get(n, p)), (0., 0.));
                assert_eq!(*nnz.get_or_insert(a.nnz()), a.nnz());
                for backend in [Backend::Auto, Backend::Sparse] {
                    let x = c.dc(0., &backend).unwrap();
                    let expected = 1. / (5000. + r);
                    assert!(
                        (x[i] / expected - 1.).abs() <= 1e-9,
                        "{backend:?}, Ron={ron:e}, on={on}: {} vs {expected}",
                        x[i]
                    );
                    assert!(c
                        .dc_residual(0., &x)
                        .unwrap()
                        .iter()
                        .all(|r| r.abs() < 1e-12));
                }
            }
        }
    }
}

#[test]
fn branch_noise_and_sensitivity_use_the_active_equation() {
    for on in [false, true] {
        let c = floating_switch(1e-6, on, false);
        let output = (c.branch("s1").unwrap(), GROUND);
        let backend = Backend::Auto;
        let r = if on { 1e-6 } else { 1e6 };
        let series: f64 = 5000. + r;
        let noise = c
            .ranked_noise_sweep(&[1e3], output, "vdrive", 3, 1, &backend)
            .unwrap();
        let switch_noise = noise[0]
            .contributors
            .iter()
            .find(|(label, _)| label.as_ref() == "s1")
            .unwrap()
            .1;
        let expected = 4. * 1.380649e-23 * 300.15 * r / series.powi(2);
        assert!((switch_noise / expected - 1.).abs() < 1e-9);
        for table in [
            c.dc_sensitivity(output, &backend).unwrap(),
            c.ac_sensitivity(&[1e3], output, &backend).unwrap(),
        ] {
            for (label, active) in [("s1.ron", on), ("s1.roff", !on)] {
                let j = table
                    .parameters
                    .iter()
                    .position(|(name, _)| name == label)
                    .unwrap();
                let derivative = table.points[0].derivatives[j];
                assert_eq!(derivative.im, 0.);
                if active {
                    assert!((derivative.re * series.powi(2) + 1.).abs() < 1e-9);
                } else {
                    assert_eq!(derivative.re, 0.);
                }
            }
        }
    }
}

#[test]
fn default_switch_preserves_checkpoint_and_trajectory_fingerprints() {
    let c = parse_netlist("V1 in 0 1\nR1 in p 2k\nS1 p n in 0 1m 1meg 0.5 0\nR2 n 0 3k\nC1 n 0 1p")
        .unwrap();
    assert!(c.branch("s1").is_none());
    let mut sim = zams_solve::Simulator::new(c, Default::default(), vec![], true).unwrap();
    sim.advance(1e-10).unwrap();
    let cp = sim.checkpoint(&[]).unwrap();
    // Retain the pre-branch-switch layout and exact trajectory. The static
    // key now binds the complete SOLVPOL2 policy.
    assert_eq!(
        (
            cp.layout_hash(),
            cp.static_params_hash(),
            cp.trajectory_hash()
        ),
        (
            11164681563204278729,
            4331802182986037090,
            6152257647488493441
        )
    );
}

#[test]
fn transient_switch_crossings_update_the_branch_current() {
    let c = parse_netlist("V1 rail 0 2\nVctl ctl 0 PWL(0 0 1n 1 2n 0)\nR1 rail p 2k\nR2 n 0 3k\nS1 p n ctl 0 1u 1meg 0.5 0.1\n.option switch=branch").unwrap();
    let branch = c.branch("s1").unwrap();
    let mut sim = zams_solve::Simulator::new(c, Default::default(), vec![], true).unwrap();
    for (time, resistance) in [(0.2e-9, 1e6), (1e-9, 1e-6), (2e-9, 1e6)] {
        sim.advance(time).unwrap();
        let current = sim.voltage(branch);
        assert!((current * (5000. + resistance) / 2. - 1.).abs() <= 1e-9);
    }
}

#[test]
fn capacitor_connected_branch_switch_retains_jump_current_pivot() {
    for ron in ["0", "1e-15", "1e-12"] {
        let c = parse_netlist(&format!(
            "Vctl ctl 0 PWL(0 0 1n 1)
R1 ctl cap 1k
C1 cap 0 1p
S1 cap 0 ctl 0 {ron} 1meg 0.5 0
.options reltol=1e-4, switch=branch, klu"
        ))
        .unwrap();
        let cap = c.node("cap").unwrap();
        let current = c.branch("s1").unwrap();
        let config = zams_solve::Config {
            method: zams_solve::Method::SpiceTrap,
            max_step: 10e-12,
            ..Default::default()
        };
        let mut sim = zams_solve::Simulator::new(c, config, vec![], true).unwrap();
        sim.advance(2e-9).unwrap();
        assert!((sim.voltage(current) - 1e-3).abs() < 1e-8);
        assert!(sim.voltage(cap).abs() < 1e-12);
    }
}

#[test]
fn current_switch_restart_checks_initial_state_even_after_transition() -> zams_solve::Result<()> {
    switch_restart(true)
}

#[test]
fn voltage_switch_restart_checks_initial_state_even_after_transition() -> zams_solve::Result<()> {
    switch_restart(false)
}

fn switch_restart(current: bool) -> zams_solve::Result<()> {
    use zams_solve::{CircuitBuilder, Simulator, Source, Switch};
    let build = |on, branch, transition| {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        let sense = b.node("sense");
        let out = b.node("out");
        b.voltage(rail, GROUND, Source::Dc(1.));
        let drive = if transition {
            Source::Pwl(vec![(0., 1e-4), (0.5e-9, 3e-4), (1e-9, 1e-4)])
        } else {
            Source::Dc(1e-4)
        };
        let control = if current {
            let branch = b.voltage(sense, GROUND, Source::Dc(0.));
            b.current(GROUND, sense, drive);
            branch
        } else {
            b.voltage(sense, GROUND, drive);
            sense
        };
        b.resistor(out, GROUND, 1e3);
        let sw = Switch {
            p: rail,
            n: out,
            control: Some((control, GROUND)),
            ron: 10.,
            roff: 1e6,
            threshold: 0.,
            hysteresis: 2e-4,
            on,
        };
        if branch {
            b.branch_switch(sw);
        } else {
            b.switch(sw);
        }
        Simulator::new(b.build()?, Default::default(), vec![], true)
    };
    for branch in [false, true] {
        for (initial, transition) in [(true, false), (false, false), (false, true)] {
            let mut source = build(initial, branch, transition)?;
            let out = source.circuit.node("out").unwrap().0;
            source.advance(1e-9)?;
            let expected = 1e3 / (1e3 + if initial || transition { 10. } else { 1e6 });
            assert!((source.x[out] - expected).abs() < 1e-12);
            let cp = source.checkpoint(&[])?;
            let mut bytes = Vec::new();
            source.save_analog(&mut bytes)?;
            let mut other = build(!initial, branch, transition)?;
            assert!(other.resume(&cp).is_err());
            assert!(other.restart_analog(bytes.as_slice()).is_err());
            assert_eq!(other.time, 0.);
            source.advance(2e-9)?;
            for disk in [true, false] {
                let mut same = build(initial, branch, transition)?;
                if disk {
                    same.restart_analog(bytes.as_slice())?;
                } else {
                    same.resume(&cp)?;
                }
                same.advance(2e-9)?;
                assert_eq!(same.trajectory_hash, source.trajectory_hash);
                assert_eq!(same.x[out].to_bits(), source.x[out].to_bits());
            }
        }
    }
    Ok(())
}
