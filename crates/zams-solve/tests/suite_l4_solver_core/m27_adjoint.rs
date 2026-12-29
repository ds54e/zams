//! Independent central differences rebuild and rebias both sides of each axis.
use std::time::Instant;
use zams_solve::{
    adjoint::{
        AdjointTape, CrossingDirection, TransientObjective as Obj, TransientParameter as Param,
    },
    checkpoint_sens::checkpointed_objective_sensitivity as solve,
    linear::Backend,
    parse_netlist, CheckpointSchedule, Circuit, Complex64 as Z, Config, Method, Result, Simulator,
    GROUND,
};

fn close(label: &str, got: f64, fd: f64, tol: f64) {
    assert!(
        fd.is_finite() && fd != 0. && (got - fd).abs() <= tol * fd.abs(),
        "{label}: {got:e} vs {fd:e}, relative error {:e}",
        (got - fd).abs() / fd.abs()
    );
}

const F: f64 = 1.7e8;
fn spectra<const N: usize>(
    build: impl Fn([f64; N]) -> Result<Circuit>,
    nominal: [f64; N],
    names: [&str; N],
) -> Result<()> {
    let c = build(nominal)?;
    let out = c.node("out").unwrap();
    let pair = (out, GROUND);
    let b = &Backend::Sparse;
    let tables = [
        c.dc_sensitivity(pair, b)?,
        c.ac_sensitivity(&[F], pair, b)?,
        c.noise_sensitivity(&[F], pair, None, b)?,
        c.noise_sensitivity(&[F], pair, Some("ibias"), b)?,
    ];
    let draws: Vec<_> = (0..N).map(|j| [(j, nominal[j] * 0.001)]).collect();
    // Capacitors have zero DC sensitivity but are invalid DC mismatch draws.
    let mut dc_axes = Vec::new();
    let mut dc_draws = Vec::new();
    for (i, name) in names.into_iter().enumerate() {
        let axis = Param::Primitive(name.into());
        if name == "c1" {
            let err = c
                .dc_mismatch_projected(pair, &[axis], &[[(0, 1.)]], None, b)
                .unwrap_err();
            assert!(err.to_string().contains(name), "{err}");
        } else {
            dc_draws.push([(dc_axes.len(), nominal[i] * 0.001)]);
            dc_axes.push(axis);
        }
    }
    let dc = c.dc_mismatch_projected(pair, &dc_axes, &dc_draws, None, b)?;
    let mut dc_params = dc.parameters.iter();
    let ac = c.ac_mismatch(
        &[F],
        pair,
        &names.map(|name| zams_solve::AcMismatchParameter::Primitive(name.into())),
        &draws,
        None,
        b,
    )?;
    let sample = |p| -> Result<_> {
        let c = build(p)?;
        let noise = c.noise_sweep(&[F], pair, "ibias", b)?[0];
        Ok([
            Z::new(c.dc(0., b)?[out.0], 0.),
            c.map_ac_frequencies_ref(&[F], None, 1, b, |pt| pt.x[out.0])?[0],
            Z::new(noise.output_psd, 0.),
            Z::new(noise.input_psd, 0.),
        ])
    };
    let expected = sample(nominal)?;
    for (i, key) in names.into_iter().enumerate() {
        let mut hi = nominal;
        let mut lo = nominal;
        hi[i] *= 1.00002;
        lo[i] *= 0.99998;
        let (plus, minus) = (sample(hi)?, sample(lo)?);
        for (k, table) in tables.iter().enumerate() {
            let j = table.parameters.iter().position(|v| v.0 == key).unwrap();
            let pt = &table.points[0];
            assert!((pt.output - expected[k]).abs() <= 1e-10 * expected[k].abs());
            let fd = (plus[k] - minus[k]) * (1. / (hi[i] - lo[i]));
            let got = pt.derivatives[j];
            if k == 1 {
                assert_eq!(ac.points[0].derivatives[i], got);
            }
            if k == 0 && key != "c1" {
                assert_eq!(dc_params.next().unwrap().derivative, got.re);
            }
            if k == 0 && matches!(key, "c1" | "l1") {
                assert_eq!(got, Z::default());
                continue;
            }
            assert!(
                fd.abs() > 0. && (got - fd).abs() <= 1e-6 * fd.abs(),
                "{key} analysis {k}: {got:?} vs {fd:?}, rel={:e}",
                (got - fd).abs() / fd.abs()
            );
        }
    }
    Ok(())
}

#[test]
fn rebiased_dc_ac_and_noise_process_and_design_axes() -> Result<()> {
    spectra(
        |[w, l, vth, kp, lambda, r, c, i]| {
            parse_netlist(&format!(
                "* biased common source
Vdd dd 0 1.8
Ibias 0 g DC {i} AC 1u 20
Rg g 0 10k
M1 out g s 0 n W={w} L={l}
.model n NMOS(level=1 kp={kp} vto={vth} lambda={lambda} gamma=0.2 cox=3m kf=1e-25)
Rs s 0 300
R1 dd out {r}
C1 out g {c}"
            ))
        },
        [8e-6, 1e-6, 0.41, 120e-6, 0.05, 3500., 0.4e-12, 85e-6],
        [
            "m1.w",
            "m1.l",
            "m1.vth0",
            "m1.kp",
            "m1.lambda",
            "r1",
            "c1",
            "ibias.dc",
        ],
    )?;
    spectra(
        |[i, is, r, c, l, g]| {
            parse_netlist(&format!(
                "* diode shunt with reactive feedback
Ibias 0 a DC {i} AC 1u
L1 a out {l}
Ra a 0 1k
G1 out 0 a 0 {g}
D1 out 0 {is} 0.026
R1 out 0 {r}
C1 out a {c}"
            ))
        },
        [1e-3, 1e-12, 2400., 1e-12, 340e-9, 1e-4],
        ["ibias.dc", "d1.is", "r1", "c1", "l1", "g1"],
    )
}

const STOP: f64 = 2e-9;
fn sim(c: Circuit, method: Method, workers: usize) -> Result<Simulator> {
    Simulator::new(
        c,
        Config {
            method,
            adaptive: true,
            initial_step: 3e-12,
            max_step: 7e-11,
            rtol: 2e-4,
            atol: 1e-9,
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        true,
    )
}
fn rc([r, c, i]: [f64; 3]) -> Result<Circuit> {
    parse_netlist(&format!(
        "* RC ramp
I1 0 out PULSE(0 {i} 0.17n 0.43n 1n 2n 6n)
R1 out 0 {r}
C1 out 0 {c}"
    ))
}
const RC: [f64; 3] = [900., 1e-12, 1e-3];
fn frozen<const N: usize>(
    build: impl Fn([f64; N]) -> Result<Circuit>,
    nominal: [f64; N],
    names: [&str; N],
    method: Method,
    objective: Obj,
) -> Result<()> {
    let make = |p| sim(build(p)?, method, 1);
    let mut run = make(nominal)?;
    let params = names.map(|key| Param::Primitive(key.into()));
    let result = solve(
        &mut run,
        STOP,
        objective,
        &params,
        CheckpointSchedule::new(9)?,
    )?;
    assert_eq!(run.time, STOP);
    assert_eq!(result.forward_steps, result.grid.len());
    assert_eq!(
        result.reverse_stages,
        result
            .grid
            .iter()
            .map(|k| 1 + usize::from(k.method == Method::TrBdf2))
            .sum::<usize>()
            + usize::from(
                matches!(objective, Obj::Crossing { .. })
                    && matches!(method, Method::Trapezoidal | Method::BackwardEuler)
            )
    );
    assert!(
        result.peak_checkpoints <= 9
            && result.peak_buffered_steps <= 9
            && result.replayed_steps > 0
    );
    assert!(result.grid.windows(2).any(|p| p[0].dt != p[1].dt));
    close(
        "nominal replay",
        result.replay_objective(make(nominal)?, objective)?,
        result.value(),
        1e-6,
    );
    for (j, key) in names.into_iter().enumerate() {
        let mut p = nominal;
        let h = nominal[j] * 1e-4;
        p[j] += h;
        let hi = result.replay_objective(make(p)?, objective)?;
        p[j] -= 2. * h;
        let lo = result.replay_objective(make(p)?, objective)?;
        close(
            key,
            result.gradients[j].derivative,
            (hi - lo) / (2. * h),
            1e-4,
        );
    }
    Ok(())
}

#[test]
fn issue_2096_fixed_mesh_adjoint_crosses_repeating_pwl_reset() -> Result<()> {
    let make = |r: f64, osdi_workers| {
        let circuit = parse_netlist(&format!(
            "I1 0 out PWL(0 0 1n 1m) r=0\nR1 out 0 {r}\nC1 out 0 1p"
        ))?;
        Simulator::new(
            circuit,
            Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 10e-12,
                max_step: 10e-12,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let stop = 1.5e-9;
    let run = |workers| -> Result<_> {
        let mut sim = make(1000., workers)?;
        let out = sim.circuit.node("out").unwrap();
        let tape = AdjointTape::record(&mut sim, stop)?;
        let (value, gradient) = tape.objective_gradient(
            Obj::Terminal(out),
            &[Param::Primitive("r1".into())],
            workers,
        )?;
        // RC = 1 ns. Superpose a unit ramp and a negative step at 1 ns.
        close(
            "terminal",
            value,
            0.5 + (-1.5_f64).exp() - 1. + (-0.5_f64).exp(),
            2e-5,
        );
        let voltage = |r| -> Result<f64> {
            let mut perturbed = make(r, workers)?;
            perturbed.advance(stop)?;
            Ok(perturbed.voltage(out))
        };
        let fd = (voltage(1000.1)? - voltage(999.9)?) / 0.2;
        close("r1", gradient[0].derivative, fd, 1e-6);
        Ok([value.to_bits(), gradient[0].derivative.to_bits()])
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn adaptive_stencils_windows_samples_and_crossing() -> Result<()> {
    let node = rc(RC)?.node("out").unwrap();
    for method in METHODS {
        frozen(
            rc,
            RC,
            ["r1", "c1", "i1.hi"],
            method,
            Obj::Crossing {
                node,
                threshold: 0.42,
                direction: CrossingDirection::Rising,
            },
        )?;
        frozen(rc, RC, ["r1", "c1", "i1.hi"], method, Obj::Terminal(node))?;
    }
    for objective in [
        Obj::Sample {
            node,
            time: 0.91e-9,
        },
        Obj::Integral {
            node,
            t1: 0.21e-9,
            t2: 1.75e-9,
        },
        Obj::Average {
            node,
            t1: 0.12e-9,
            t2: 1.7e-9,
        },
    ] {
        frozen(rc, RC, ["r1", "c1", "i1.hi"], Method::TrBdf2, objective)?;
    }
    Ok(())
}

#[test]
fn nonlinear_frozen_grid() -> Result<()> {
    let diode = |[r, is]: [f64; 2]| {
        parse_netlist(&format!(
            "Vin in 0 PWL(0 0 0.7n 0.7 2n 1)
R1 in out {r}
D1 out 0 model
.model model D(IS={is} CJO=0.2p TT=0.02n)
C1 out 0 0.6p"
        ))
    };
    let p = [1000., 1e-12];
    let node = diode(p)?.node("out").unwrap();
    frozen(
        diode,
        p,
        ["r1", "d1.is"],
        Method::Gear2,
        Obj::Average {
            node,
            t1: 0.6e-9,
            t2: STOP,
        },
    )?;
    let mos = |[w, l, vth]: [f64; 3]| {
        parse_netlist(&format!(
            "Vdd dd 0 1.2
Vg g 0 PWL(0 0.52 0.6n 0.61 2n 1.1)
M1 out g 0 0 n W={w} L={l}
.model n NMOS(level=1 kp=110u vto={vth} lambda=0.04 cox=3m)
R1 dd out 2k
C1 out 0 100f"
        ))
    };
    let p = [8e-6, 1e-6, 0.4];
    let node = mos(p)?.node("out").unwrap();
    frozen(
        mos,
        p,
        ["m1.w", "m1.l", "m1.vth0"],
        Method::TrBdf2,
        Obj::Terminal(node),
    )?;
    // Allow each side to choose its own LTE cuts and Newton history.
    let mut nominal = sim(mos(p)?, Method::TrBdf2, 1)?;
    let result = solve(
        &mut nominal,
        STOP,
        Obj::Terminal(node),
        &[Param::Primitive("m1.vth0".into())],
        CheckpointSchedule::new(8)?,
    )?;
    let eval = |delta| -> Result<_> {
        let mut shifted = p;
        shifted[2] += delta;
        let mut run = sim(mos(shifted)?, Method::TrBdf2, 1)?;
        run.advance(STOP)?;
        Ok(run.voltage(node))
    };
    let h = 0.001;
    close(
        "adaptive MOS threshold",
        result.gradients[0].derivative,
        (eval(h)? - eval(-h)?) / (2. * h),
        0.01,
    );
    Ok(())
}

#[test]
fn reactive_and_controlled_stamps_on_frozen_grid() -> Result<()> {
    let build = |[l, g]: [f64; 2]| {
        parse_netlist(&format!(
            "Vin in 0 PWL(0 0 0.6n 0.4 2n 1)
G1 0 a in 0 {g}
Ra a 0 700
L1 a out {l}
R1 out 0 1k
C1 out 0 0.5p"
        ))
    };
    let p = [250e-9, 1e-3];
    let node = build(p)?.node("out").unwrap();
    frozen(
        build,
        p,
        ["l1", "g1"],
        Method::TrBdf2,
        Obj::Sample {
            node,
            time: 1.55e-9,
        },
    )
}

#[test]
fn adaptive_regridding_and_bit_exact_replay() -> Result<()> {
    let node = rc(RC)?.node("out").unwrap();
    let params = ["r1", "c1", "i1.hi"].map(|s| Param::Primitive(s.into()));
    let run = |workers, budget| {
        solve(
            &mut sim(rc(RC)?, Method::Gear2, workers)?,
            STOP,
            Obj::Terminal(node),
            &params,
            CheckpointSchedule::new(budget)?,
        )
    };
    let full = run(1, usize::MAX)?;
    assert_eq!(full.replayed_steps, 0);
    assert!(full.grid.iter().any(|k| k.breakpoint));
    let measure = |p| -> Result<f64> {
        let mut s = sim(rc(p)?, Method::Gear2, 1)?;
        s.advance(STOP)?;
        Ok(s.voltage(node))
    };
    for j in 0..3 {
        let mut p = RC;
        let h = p[j] * 1e-3;
        p[j] += h;
        let hi = measure(p)?;
        p[j] -= 2. * h;
        close(
            "adaptive",
            full.gradients[j].derivative,
            (hi - measure(p)?) / (2. * h),
            0.01,
        );
    }
    for workers in 1..=8 {
        let checked = run(workers, 4)?;
        assert!(checked.replayed_steps > 0);
        assert_eq!(checked.value().to_bits(), full.value().to_bits());
        for (a, b) in checked.gradients.iter().zip(&full.gradients) {
            assert_eq!(a.derivative.to_bits(), b.derivative.to_bits());
        }
    }
    Ok(())
}

#[test]
fn crossing_diagnostics() -> Result<()> {
    for (threshold, reason) in [(2., "no matching"), (1e-14, "grazing")] {
        let mut s = sim(rc(RC)?, Method::TrBdf2, 1)?;
        let node = s.circuit.node("out").unwrap();
        s.config.atol = 1e-3;
        let err = solve(
            &mut s,
            STOP,
            Obj::Crossing {
                node,
                threshold,
                direction: CrossingDirection::Rising,
            },
            &[],
            CheckpointSchedule::new(4)?,
        )
        .unwrap_err();
        assert!(err.to_string().contains(reason), "{err}");
    }
    Ok(())
}

#[test]
fn thousand_parameter_cost_and_solve_count() -> Result<()> {
    use std::fmt::Write;
    const N: usize = 1024;
    let mut deck = String::from(
        "* parallel RC branches drive one load\nVin in 0 PWL(0 0 1n 0.9 2n 1)\nRload out 0 2\n",
    );
    let mut params = Vec::new();
    for j in 0..N {
        writeln!(
            deck,
            "Ra{j} in n{j} {}\nC{j} n{j} 0 0.4p\nRb{j} n{j} out 1k",
            800 + j
        )
        .unwrap();
        params.push(Param::Primitive(format!("ra{j}")));
    }
    let c = parse_netlist(&deck)?;
    let node = c.node("out").unwrap();
    let mut times = Vec::new();
    for _ in 0..5 {
        let mut forward = sim(c.worker_clone()?, Method::TrBdf2, 1)?;
        let mut taped = sim(c.worker_clone()?, Method::TrBdf2, 1)?;
        let t = Instant::now();
        forward.advance(STOP)?;
        let elapsed = t.elapsed();
        let t = Instant::now();
        let result = solve(
            &mut taped,
            STOP,
            Obj::Terminal(node),
            &params,
            CheckpointSchedule::new(16)?,
        )?;
        times.push(t.elapsed().as_secs_f64() / elapsed.as_secs_f64());
        assert_eq!(result.value().to_bits(), forward.voltage(node).to_bits());
        assert_eq!(result.reverse_stages, 2 * result.forward_steps);
        assert!(result.replayed_steps > 0);
        assert_eq!(result.gradients.len(), N);
        assert!(result
            .gradients
            .iter()
            .all(|g| g.derivative.is_finite() && g.derivative != 0.));
    }
    times.sort_by(f64::total_cmp);
    eprintln!("1024 parameters, total/forward ratios {times:?}");
    let max_ratio = if cfg!(debug_assertions) { 6. } else { 4. };
    assert!(
        times[2] <= max_ratio,
        "median total/forward ratio {} exceeded {max_ratio}",
        times[2]
    );
    Ok(())
}

#[test]
fn events_and_nonlinear_columns_match_at_every_worker_count() -> Result<()> {
    use zams_solve::{api, SsE2l, Threshold};
    let c = parse_netlist(
        "* MOS discharge
Vdd dd 0 1.2
Vg g 0 PWL(0 0.53 0.6n 0.65 2n 1.16)
M1 out g 0 0 n W=8u L=1u
.model n NMOS(level=1 kp=110u vto=0.4 lambda=0.04 cox=3m)
R1 dd out 2k
C1 out 0 100f",
    )?;
    let node = c.node("out").unwrap();
    let params = [
        "m1.w",
        "m1.l",
        "m1.kp",
        "m1.vth0",
        "m1.lambda",
        "r1",
        "c1",
        "vdd",
    ]
    .map(|key| Param::Primitive(key.into()));
    let run = |workers, budget, adaptive| -> Result<_> {
        let guard = SsE2l::new(
            node,
            Threshold::Absolute {
                low: 0.98,
                high: 1.04,
            },
            2,
            3,
            api::AmsDriverHandle {
                net: api::AmsSignalId(0),
                ordinal: 1,
            },
        );
        let config = Config {
            adaptive,
            osdi_workers: workers,
            method: Method::TrBdf2,
            initial_step: 2e-11,
            max_step: 7e-11,
            ..Config::default()
        };
        let mut s = Simulator::new(c.worker_clone()?, config, vec![guard], true)?;
        let result = solve(
            &mut s,
            STOP,
            Obj::Average {
                node,
                t1: 0.4e-9,
                t2: STOP,
            },
            &params,
            CheckpointSchedule::single_sweep(budget)?,
        )?;
        assert!(result
            .grid
            .iter()
            .any(|k| k.events.iter().any(|e| e.slot == 3 && e.part == 2)));
        assert_eq!(result.reverse_stages, 2 * result.forward_steps);
        assert!(result.gradients.iter().all(|d| d.derivative != 0.));
        Ok(result
            .gradients
            .into_iter()
            .map(|d| d.derivative.to_bits())
            .collect::<Vec<_>>())
    };
    for adaptive in [false, true] {
        let baseline = run(1, usize::MAX, adaptive)?;
        for w in 1..=8 {
            assert_eq!(baseline, run(w, 5, adaptive)?);
        }
    }
    Ok(())
}

#[test]
fn rejects_kink_and_undefined_noise_derivative() -> Result<()> {
    let c = parse_netlist("Vin out 0 PWL(0 0 1n 1 2n 0)\nR1 out 0 1k")?;
    let node = c.node("out").unwrap();
    let err = solve(
        &mut sim(c, Method::TrBdf2, 1)?,
        STOP,
        Obj::Crossing {
            node,
            threshold: 1.,
            direction: CrossingDirection::Rising,
        },
        &[],
        CheckpointSchedule::new(4)?,
    )
    .unwrap_err();
    assert!(err.to_string().contains("non-differentiable"), "{err}");
    let c = parse_netlist("I1 0 out 0\nD1 out 0 1e-12 0.026\nR1 out 0 1k")?;
    let node = c.node("out").unwrap();
    let err = c
        .noise_sensitivity(&[F], (node, GROUND), None, &Backend::Sparse)
        .unwrap_err();
    assert!(err.to_string().contains("shot noise"), "{err}");
    Ok(())
}

#[test]
fn rejects_resolved_voltage_with_vanishing_time_slope() -> Result<()> {
    // Voltage separation is much larger than atol. The 1e-14 V/s slope
    // alone must disqualify this bracket.
    let c = parse_netlist("Vin out 0 PWL(0 0 1e14 1)\nR1 out 0 1k")?;
    let node = c.node("out").unwrap();
    let mut run = Simulator::new(
        c,
        Config {
            initial_step: 1e14,
            max_step: 1e14,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let err = solve(
        &mut run,
        1e14,
        Obj::Crossing {
            node,
            threshold: 0.5,
            direction: CrossingDirection::Rising,
        },
        &[],
        CheckpointSchedule::single_sweep(1)?,
    )
    .unwrap_err();
    assert!(err.to_string().contains("near-zero slope"), "{err}");
    Ok(())
}

#[test]
fn rejects_uic_capacitive_divider_before_stepping() -> Result<()> {
    for adaptive in [false, true] {
        let c = parse_netlist("V1 a 0 1\nC1 a out 1p\nC2 out 0 1p")?;
        let node = c.node("out").unwrap();
        let mut run = Simulator::new(
            c,
            Config {
                adaptive,
                uic: true,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        // The UIC projection gives C1 / (C1 + C2), even before the first step.
        assert_eq!(run.voltage(node), 0.5);
        let err = AdjointTape::record(&mut run, STOP).err().unwrap();
        assert!(err.to_string().contains("UIC"), "{err}");
        assert_eq!(run.stats.accepted, 0);
        let err = solve(
            &mut run,
            STOP,
            Obj::Terminal(node),
            &[Param::Primitive("c1".into())],
            CheckpointSchedule::new(4)?,
        )
        .unwrap_err();
        assert!(err.to_string().contains("UIC"), "{err}");
        assert_eq!(run.stats.accepted, 0);
    }
    Ok(())
}

// Vary width so the MOS capacitance changes both the transfer and resistor noise.
fn check_mos_load(pins: &str, bias: f64, model: &str) -> Result<()> {
    let build = |w: f64| {
        parse_netlist(&format!(
            "Ibias 0 out DC {bias} AC 1u
R1 out 0 3k
M1 {pins} n W={w} L=1u
.model n NMOS(level=1 kp=110u vto=0.4 cox=3m {model})"
        ))
    };
    let w = 100e-6;
    let c = build(w)?;
    let out = c.node("out").unwrap();
    let pair = (out, GROUND);
    let b = &Backend::Sparse;
    let sample = |width| -> Result<_> {
        let c = build(width)?;
        Ok([
            c.map_ac_frequencies_ref(&[F], None, 1, b, |pt| pt.x[out.0])?[0],
            Z::new(c.noise_sweep(&[F], pair, "ibias", b)?[0].output_psd, 0.),
        ])
    };
    let h = w * 1e-5;
    let (plus, minus) = (sample(w + h)?, sample(w - h)?);
    let tables = [
        c.ac_sensitivity(&[F], pair, b)?,
        c.noise_sensitivity(&[F], pair, None, b)?,
    ];
    for (i, table) in tables.iter().enumerate() {
        let j = table.parameters.iter().position(|v| v.0 == "m1.w").unwrap();
        let got = table.points[0].derivatives[j];
        let fd = (plus[i] - minus[i]) * (0.5 / h);
        assert!(
            fd.abs() > 0. && (got - fd).abs() <= 1e-6 * fd.abs(),
            "{pins} analysis {i}: {got:?} vs {fd:?}"
        );
    }
    Ok(())
}

#[test]
fn idle_mos_at_zero_drain_bias_matches_fd() -> Result<()> {
    check_mos_load("out 0 0 0", 0., "cgdo=1n")?;
    check_mos_load("out 0 0 0", 0., "cgdo=1n gamma=0.2")
}

#[test]
fn tied_drain_source_mos_capacitor_matches_fd() -> Result<()> {
    check_mos_load("0 out 0 0", 300e-6, "gamma=0.2 kf=1e-25 nlev=2")
}

// At R1 = R2 the drain is at ground. Perturbing R1 reverses Vds unless
// the source follows the drain on the same node.
fn mos_divider(model: &str, gate: f64, source: &str, r: f64) -> Result<Circuit> {
    let mut deck = zams_solve::parse_spice_str(
        &format!(
            "* MOS1 drain reversal
Vp p 0 1
Vn n 0 -1
R1 p out {r}
R2 out n 3k
Ibias 0 out DC 0 AC 1u
Vg g 0 {gate}
M1 out g {source} 0 nch W=100u L=1u
.model nch NMOS(level=1 kp=110u vto=0.4 phi=0.6 {model})"
        ),
        None,
    )?;
    // TOX selects Meyer and explicit COX retains Ward–Dutton.
    deck.meyer_mos1 = true;
    // SAFETY: the test deck uses only built-in devices.
    unsafe { deck.build_circuit() }
}

#[test]
fn mos1_drain_reversal_matches_fd_in_deep_cutoff_or_with_tied_pins() -> Result<()> {
    for (model, gate, source) in [
        ("tox=10n", -0.3, "0"),
        ("cox=3m", 0.38, "0"),
        ("tox=10n", 0.3, "out"),
        ("cox=3m", 0.399, "out"),
    ] {
        spectra(|[r]| mos_divider(model, gate, source, r), [3000.], ["r1"])?;
    }
    Ok(())
}

#[test]
fn rejects_mos1_gate_charge_kinks_at_drain_reversal() -> Result<()> {
    for (model, gate) in [
        ("tox=10n", 0.3),
        ("tox=10n", -0.2),
        ("tox=10n", -0.2 - 1e-15),
        ("cox=3m", 0.399),
        ("cox=3m", 0.39375),
        ("cox=3m", 0.39375 - 1e-15),
    ] {
        let c = mos_divider(model, gate, "0", 3000.)?;
        let pair = (c.node("out").unwrap(), GROUND);
        for result in [
            c.ac_sensitivity(&[F], pair, &Backend::Sparse),
            c.noise_sensitivity(&[F], pair, None, &Backend::Sparse),
        ] {
            let err = result.unwrap_err();
            assert!(
                err.to_string()
                    .contains("non-differentiable MOS1 gate charge"),
                "{model} {gate}: {err}"
            );
        }
    }
    Ok(())
}

#[test]
fn rejects_mos1_body_and_gate_charge_corners() -> Result<()> {
    for (gate, model) in [(0.9, "gamma=0.2"), (0.1, "cox=3m"), (-0.2, "cox=3m")] {
        let c = parse_netlist(&format!(
            "Vg g 0 DC {gate} AC 1
Vb b 0 0
Vd out 0 0.8
M1 out g 0 b n W=8u L=1u
.model n NMOS(level=1 kp=110u vto=0.4 phi=0.6 {model})"
        ))?;
        let pair = (c.node("out").unwrap(), GROUND);
        for result in [
            c.ac_sensitivity(&[F], pair, &Backend::Sparse),
            c.noise_sensitivity(&[F], pair, None, &Backend::Sparse),
        ] {
            let err = result.unwrap_err();
            assert!(err.to_string().contains("non-differentiable MOS1"), "{err}");
        }
    }
    Ok(())
}

#[test]
fn rejects_mos1_ac_channel_boundaries() -> Result<()> {
    for (gate, drain) in [(0.4, 0.8), (0.9, 0.), (0.7, 0.3)] {
        let c = parse_netlist(&format!(
            "Vg g 0 DC {gate} AC 1
Vd out 0 {drain}
M1 out g 0 0 n W=8u L=1u
.model n NMOS(level=1 kp=110u vto=0.4)"
        ))?;
        let pair = (c.branch("vd").unwrap(), GROUND);
        c.dc_sensitivity(pair, &Backend::Sparse)?;
        let err = c.ac_sensitivity(&[F], pair, &Backend::Sparse).unwrap_err();
        assert!(
            err.to_string().contains("channel boundary"),
            "{gate} {drain}: {err}"
        );
    }
    Ok(())
}

const METHODS: [Method; 5] = [
    Method::TrBdf2,
    Method::Trapezoidal,
    Method::BackwardEuler,
    Method::Gear2,
    Method::SpiceTrap,
];

#[test]
fn adaptive_dense_crossing_matches_converged_fd() -> Result<()> {
    // The source is analytic. Independent continuous-time crossings eliminate
    // both integrator and interpolation error from the FD reference.
    let threshold = 0.8;
    let crossing = |offset: f64| (threshold - offset).asin() / (2. * std::f64::consts::PI * 1e9);
    let fd = |delta| (crossing(delta) - crossing(-delta)) / (2. * delta);
    let reference = fd(1e-5);
    close("FD convergence", fd(1e-4), reference, 1e-6);
    for method in METHODS {
        let c = parse_netlist("Vin out 0 SIN(0 1 1G)\nR1 out 0 1k")?;
        let node = c.node("out").unwrap();
        let mut run = sim(c, method, 1)?;
        run.config.max_step = 1.2e-11;
        let result = solve(
            &mut run,
            0.4e-9,
            Obj::Crossing {
                node,
                threshold,
                direction: CrossingDirection::Rising,
            },
            &[Param::Primitive("vin.offset".into())],
            CheckpointSchedule::new(6)?,
        )?;
        assert!(result.grid.windows(2).any(|p| p[0].dt != p[1].dt));
        close(
            &format!("{method:?}"),
            result.gradients[0].derivative,
            reference,
            0.01,
        );
    }
    Ok(())
}

#[test]
fn grazing_sine_peak_fails_loudly() -> Result<()> {
    for adaptive in [true, false] {
        for method in METHODS {
            for gap in [1e-5, 1e-6] {
                let c = parse_netlist("Vin out 0 SIN(0 1 1G)\nR1 out 0 1k")?;
                let node = c.node("out").unwrap();
                let mut run = Simulator::new(
                    c,
                    Config {
                        method,
                        adaptive,
                        initial_step: if adaptive { 3e-12 } else { 1e-11 },
                        max_step: 1e-11,
                        rtol: 2e-4,
                        atol: 1e-9,
                        ..Config::default()
                    },
                    vec![],
                    true,
                )?;
                let result = solve(
                    &mut run,
                    0.4e-9,
                    Obj::Crossing {
                        node,
                        threshold: 1. - gap,
                        direction: CrossingDirection::Rising,
                    },
                    &[Param::Primitive("vin.offset".into())],
                    CheckpointSchedule::new(6)?,
                );
                let err = result
                    .err()
                    .unwrap_or_else(|| panic!("{method:?} adaptive={adaptive} accepted gap {gap}"));
                assert!(
                    err.to_string().contains("grazing"),
                    "{method:?} {gap}: {err}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn thousand_mos1_widths_share_one_reverse_sweep() -> Result<()> {
    use std::fmt::Write;
    const N: usize = 1024;
    let width = |j: usize| (1. + j as f64 / N as f64) * 1e-6;
    let build = |changed, delta: f64| {
        let mut deck = String::from(
            "* parallel MOS1 bank\nVdd dd 0 1.2\nVg g 0 PWL(0 0.53 2n 1.05)\nR1 dd out 8\nC1 out 0 30p\n.model n NMOS(level=1 kp=110u vto=0.4 lambda=0.04 cox=3m)\n",
        );
        for j in 0..N {
            let w = width(j) + if j == changed { delta } else { 0. };
            let length = (1. + 0.5 * j as f64 / N as f64) * 1e-6;
            writeln!(deck, "M{j} out g 0 0 n W={w} L={length}").unwrap();
        }
        sim(parse_netlist(&deck)?, Method::TrBdf2, 1)
    };
    let mut nominal = build(N, 0.)?;
    let objective = Obj::Terminal(nominal.circuit.node("out").unwrap());
    let params: Vec<_> = (0..N)
        .map(|j| Param::Primitive(format!("m{j}.w")))
        .collect();
    let result = solve(
        &mut nominal,
        STOP,
        objective,
        &params,
        CheckpointSchedule::single_sweep(8)?,
    )?;
    assert_eq!(result.gradients.len(), N);
    assert_eq!(result.reverse_stages, 2 * result.forward_steps);
    assert!(result.replayed_steps > 0 && result.peak_checkpoints <= 8);
    for (j, g) in result.gradients.iter().enumerate() {
        assert_eq!(g.nominal, width(j));
        assert!(g.derivative.is_finite() && g.derivative < 0.);
    }
    for j in [0, N / 2, N - 1] {
        let h = width(j) * 1e-3;
        let hi = result.replay_objective(build(j, h)?, objective)?;
        let lo = result.replay_objective(build(j, -h)?, objective)?;
        close(
            &format!("m{j}.w"),
            result.gradients[j].derivative,
            (hi - lo) / (2. * h),
            1e-4,
        );
    }
    Ok(())
}
