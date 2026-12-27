#[allow(unused_imports)]
use crate::geometry_probe;
#[allow(unused_imports)]
use crate::native;
#[allow(unused_imports)]
use crate::osdi_dir;

use zams_solve::{
    adjoint::{
        AdjointTape,
        CrossingDirection::{Either, Falling, Rising},
        CrossingSpec, ParamScope, ScopedParam, TimingSensitivity, TransientParameter as Param,
    },
    *,
};

fn primitive(name: &str) -> Param {
    Param::Primitive(name.into())
}

fn simulator(c: Circuit, step: f64, workers: usize) -> Result<Simulator> {
    Simulator::new(
        c,
        Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: step,
            max_step: step,
            osdi_workers: workers,
            atol: 1e-12,
            rtol: 1e-9,
            ..Default::default()
        },
        vec![],
        true,
    )
}

fn oracle<const N: usize>(
    build: impl Fn([f64; N]) -> Result<Circuit>,
    params: [Param; N],
    nominal: [f64; N],
    increments: [f64; N],
    stop: f64,
) -> Result<()> {
    let make = |values, workers| simulator(build(values)?, stop / 8., workers);
    let mut serial = make(nominal, 1)?;
    let out = serial.circuit.node("out").unwrap().0;
    let tape = AdjointTape::record(&mut serial, stop)?;
    let mesh: Vec<_> = tape.samples().map(|(t, _)| t.to_bits()).collect();
    let weights: Vec<_> = tape
        .samples()
        .enumerate()
        .map(|(k, (_, x))| {
            let mut w = vec![0.; x.len()];
            w[out] = if k % 2 == 0 { 0.75 } else { -0.25 };
            w
        })
        .collect();
    let objective = |values| -> Result<f64> {
        let mut sim = make(values, 1)?;
        let mut k = 0;
        let mut j = 0.;
        let mut record = |t: f64, x: &[f64]| {
            assert_eq!(t.to_bits(), mesh[k]);
            j += weights[k][out] * x[out];
            k += 1;
        };
        record(sim.time, &sim.x);
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            if step.method == Method::TrBdf2 {
                record(
                    step.start + step.middle * (step.end - step.start),
                    &step.stage,
                );
            }
            record(step.end, &step.last);
        }
        assert_eq!(k, mesh.len());
        Ok(j)
    };
    let draws = [
        vec![(0, increments[0]), (1, -increments[1])],
        vec![(0, increments[0])],
    ];
    let rho = [vec![1., -0.25], vec![-0.25, 1.]];
    let axes: Vec<_> = params.iter().cycle().take(20).cloned().collect();
    let project = |tape: &AdjointTape, workers| {
        tape.mismatch_projected(&weights, &axes, &draws, Some(&rho), workers)
    };
    let result = project(&tape, 1)?;
    let parallel = project(&AdjointTape::record(&mut make(nominal, 20)?, stop)?, 20)?;
    let bits = |r: &adjoint::TransientMismatch| {
        [r.output, r.variance]
            .into_iter()
            .chain(r.parameters.iter().flat_map(|p| [p.nominal, p.derivative]))
            .chain(
                r.factors
                    .iter()
                    .flat_map(|f| [f.sensitivity, f.contribution]),
            )
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    assert_eq!(bits(&result), bits(&parallel));
    assert_eq!(result.output, objective(nominal)?);
    for (i, p) in result.parameters.iter().enumerate().skip(N) {
        assert_eq!(
            p.derivative.to_bits(),
            result.parameters[i % N].derivative.to_bits()
        );
    }
    let mut worst = 0.0_f64;
    let mut fd = [0.; N];
    for (i, p) in result.parameters[..N].iter().enumerate() {
        let mut plus = nominal;
        let mut minus = nominal;
        plus[i] += increments[i];
        minus[i] -= increments[i];
        fd[i] = (objective(plus)? - objective(minus)?) / (plus[i] - minus[i]);
        assert!((p.nominal - nominal[i]).abs() <= nominal[i].abs() * 1e-14);
        let relative = ((p.derivative - fd[i]) / fd[i]).abs();
        worst = worst.max(relative);
        assert!(
            relative < 1e-3,
            "{:?}: adj={}, fd={}",
            params[i],
            p.derivative,
            fd[i]
        );
    }
    eprintln!("{params:?}: maximum relative gradient error {worst:e}");
    let s = [
        increments[0] * fd[0] - increments[1] * fd[1],
        increments[0] * fd[0],
    ];
    for (k, f) in result.factors.iter().enumerate() {
        assert!((f.sensitivity - s[k]).abs() < 1e-3 * s[k].abs());
        let share = s[k] * (s[k] - 0.25 * s[1 - k]);
        assert!((f.contribution - share).abs() < 2e-3 * share.abs());
    }
    let variance = s[0] * s[0] + s[1] * s[1] - 0.5 * s[0] * s[1];
    assert!((result.variance - variance).abs() < 2e-3 * variance);
    Ok(())
}

#[test]
fn rc_distributed_objective_and_draws() -> Result<()> {
    oracle(
        |[r, c, v, i]| {
            parse_netlist(&format!("* RC\nVs in 0 {v}\nR1 in out {r}\nC1 out 0 {c}\nI1 out 0 {i}\nI2 0 out PWL(0 0 8n 1m)"))
        },
        ["R1", "c1", "vs.dc", "i1"].map(primitive),
        [500., 4e-12, 0.6, 2e-4],
        [0.01, 2e-16, 1e-4, 1e-8],
        8e-9,
    )
}

#[test]
fn diode_flow_diffusion_depletion_and_inductor() -> Result<()> {
    oracle(
        |[isat, vt, cjo, l]| {
            parse_netlist(&format!("* diode RLC\nV1 in 0 PWL(0 0.5 8n 0.8)\nR1 in a 300\nL1 a out {l}\nD1 out 0 dm\n.model dm D(IS={isat} N={} CJO={cjo} VJ=0.8 M=0.4 TT=0.3n)",vt/0.02585))
        },
        ["d1.is", "d1.vt", "D1.cjo", "l1"].map(primitive),
        [1e-12, 0.02585, 4e-12, 80e-9],
        [1e-16, 1e-6, 2e-16, 4e-12],
        8e-9,
    )
}

#[test]
fn sg13g2_psp103_distributed_objective() -> Result<()> {
    let bundle = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !bundle.exists() {
        eprintln!("SG13G2 optional OSDI bundle unavailable");
        return Ok(());
    }
    let axis = |name: &str, step| {
        ScopedParam {
            instance: 0,
            scope: ParamScope::Instance,
            name: name.into(),
            step,
        }
        .into()
    };
    oracle(
        |[w, r, delvto]| {
            let deck = parse_spice_str(
                &format!(
                    "SG13G2 NMOS transient
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
pre_osdi osdi/psp103.osdi
.option temp=27 tnom=27 reltol=1e-9 abstol=1e-15 vntol=1e-12
Mn out gate 0 0 sg13g2_lv_nmos_psp w={w} l=0.13u delvto={delvto}
Vrail rail 0 1.2
R1 rail out {r}
C1 out 0 20f
Vg gate 0 PWL(0 0.6 80p 0.8)"
                ),
                Some(&bundle),
            )?;
            unsafe { deck.build_circuit() }
        },
        [axis("w", 1e-11), primitive("r1"), axis("delvto", 1e-6)],
        [0.5e-6, 2000., 0.01],
        [5e-11, 0.05, 1e-5],
        80e-12,
    )
}

#[test]
fn omitted_charge_and_converted_model_centers_are_checked() -> Result<()> {
    let lib = geometry_probe::geometry_probe(Some("-DTRANSIENT_GIVEN"));
    let run = |card: &str, instance: &str, scope, name: &str| -> Result<f64> {
        let deck = parse_spice_str(&format!("probe\npre_osdi {}\n.model geom geometry_probe {card}\nN1 d 0 geom {instance}\nV1 d 0 1",lib.display()),None)?;
        let mut sim = simulator(unsafe { deck.build_circuit()? }, 0.1, 1)?;
        let mut w = vec![0.; sim.x.len()];
        w[sim.circuit.branch("v1").unwrap().0] = 1.;
        let param = ScopedParam {
            instance: 0,
            scope,
            name: name.into(),
            step: 1e-5,
        };
        Ok(AdjointTape::record(&mut sim, 0.3)?.param_gradient_scoped(&w, &[param], 1)?[0])
    };
    for (scope, name) in [
        (ParamScope::Instance, "delvto"),
        (ParamScope::Model, "vth0"),
    ] {
        let err = run("", "", scope, name).unwrap_err();
        assert!(
            err.to_string().contains("changes nominal device behavior"),
            "{err}"
        );
    }
    assert!((run("vth0=2", "delvto=1", ParamScope::Model, "vth0")? + 400.).abs() < 1e-6);
    Ok(())
}

fn relative(actual: f64, expected: f64, tol: f64) -> f64 {
    let err = ((actual - expected) / expected).abs();
    assert!(
        err < tol,
        "got {actual:e}, expected {expected:e}, relative error {err:e}"
    );
    err
}

fn timing_bits(s: &TimingSensitivity) -> Vec<u64> {
    std::iter::once(s.time)
        .chain(s.parameters.iter().flat_map(|p| [p.nominal, p.derivative]))
        .map(f64::to_bits)
        .collect()
}

#[test]
fn rc_crossing_ift() -> Result<()> {
    let r = 1000.;
    let c = 1e-12;
    let tau = r * c;
    let run = |workers| -> Result<_> {
        let deck = parse_spice_str(
            "RC\nV1 in 0 1\nR1 in out 1k\nC1 out 0 1p\n.ic v(out)=0",
            None,
        )?;
        let circuit = unsafe { deck.build_circuit()? };
        let out = circuit.node("out").unwrap();
        let input = circuit.node("in").unwrap();
        let mut sim = simulator(circuit, tau / 1024., workers)?;
        let tape = AdjointTape::record(&mut sim, tau)?;
        let mut cross = CrossingSpec::new(out, 0.5, Rising);
        let params: Vec<_> = ["r1", "c1", "v1"]
            .into_iter()
            .cycle()
            .take(20)
            .map(primitive)
            .collect();
        let s = tape.crossing_gradient(&cross, &params, workers)?;
        let half = tau * std::f64::consts::LN_2;
        let mut worst = relative(s.time, half, 1e-6);
        for (param, expected) in s
            .parameters
            .iter()
            .zip([half / r, half / c, -tau].into_iter().cycle())
        {
            worst = worst.max(relative(param.derivative, expected, 1e-6));
        }
        eprintln!("RC {workers}T worst relative error {worst:e}");
        // A threshold that tracks half the rail cancels supply sensitivity.
        cross.threshold = 0.;
        cross.terms.push((input, -0.5));
        let tracking = tape.crossing_gradient(&cross, &params[2..3], workers)?;
        assert_eq!(tracking.time.to_bits(), s.time.to_bits());
        assert!(tracking.parameters[0].derivative.abs() < 1e-10 * tau);
        Ok(timing_bits(&s))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn two_crossings_in_one_tr_bdf2_step() -> Result<()> {
    // v(t) = 1/4 + (t^2 - t)/C. Both endpoints are above threshold.
    let deck = parse_spice_str(
        "ramp\nC1 out 0 1\nI1 0 out PWL(0 -1 1 1)\n.ic v(out)=0.25",
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    let out = c.node("out").unwrap();
    let tape = AdjointTape::record(&mut simulator(c, 1., 1)?, 1.)?;
    assert_eq!(tape.samples().len(), 3);
    let stage_level = tape.samples().nth(1).unwrap().1[out.0];
    let stage = CrossingSpec::new(out, stage_level, Rising);
    assert_eq!(tape.crossing_gradient(&stage, &[], 1)?.time, GAMMA);
    let trigger = CrossingSpec::new(out, 0.0625, Falling);
    let target = CrossingSpec::new(out, 0.0625, Rising);
    let params = [primitive("c1")];
    let first = tape.crossing_gradient(&trigger, &params, 1)?;
    relative(first.time, 0.25, 1e-13);
    relative(first.parameters[0].derivative, 0.375, 1e-13);
    let mut second = CrossingSpec::new(out, 0.0625, Either);
    second.occurrence = 2;
    let last = tape.crossing_gradient(&second, &params, 1)?;
    relative(last.time, 0.75, 1e-13);
    relative(last.parameters[0].derivative, -0.375, 1e-13);
    let delay = tape.delay_gradient(&trigger, &target, &params, 1)?;
    relative(delay.time, 0.5, 1e-13);
    relative(delay.parameters[0].derivative, -0.75, 1e-13);
    let projected = delay.project(&[[(0, 0.1)]], None)?;
    relative(projected.output, 0.5, 1e-13);
    relative(projected.variance, 0.075_f64.powi(2), 1e-13);
    Ok(())
}

#[test]
fn shared_turning_contact_does_not_count_as_a_crossing() -> Result<()> {
    let c = parse_netlist("V1 out 0 PWL(0 0 1 1 2 0 3 2)")?;
    let out = c.node("out").unwrap();
    let tape = AdjointTape::record(&mut simulator(c, 1., 1)?, 3.)?;
    for direction in [Rising, Either] {
        let edge = CrossingSpec::new(out, 1., direction);
        for workers in [1, 20] {
            assert_eq!(tape.crossing_gradient(&edge, &[], workers)?.time, 2.5);
        }
    }
    Ok(())
}

#[test]
fn crossing_guard_uses_local_step_and_recorded_atol() -> Result<()> {
    let c = parse_netlist("V1 out 0 PWL(0 0 1 1)")?;
    let out = c.node("out").unwrap();
    let mut sim = simulator(c, 0.5, 1)?;
    sim.config.atol = 0.25 / 16.;
    let tape = AdjointTape::record(&mut sim, 0.75)?;
    sim.config.atol = 1e-12;
    let mut edge = CrossingSpec::new(out, 0.5, Rising);
    assert_eq!(tape.crossing_gradient(&edge, &[], 1)?.time, 0.5);
    edge.occurrence = 2;
    assert!(tape
        .crossing_gradient(&edge, &[], 1)
        .unwrap_err()
        .to_string()
        .contains("not found"));
    let shallow = CrossingSpec::new(out, 0.625, Rising);
    let normal = CrossingSpec::new(out, 0.375, Rising);
    for (a, b) in [(&shallow, &normal), (&normal, &shallow)] {
        let e = tape.delay_gradient(a, b, &[], 1).unwrap_err();
        assert!(e.to_string().contains("grazing"), "{e}");
    }
    for invalid in [
        CrossingSpec::new(out, f64::NAN, Either),
        CrossingSpec::new(Node(999), 0.5, Either),
        CrossingSpec::new(out, 0.375, Falling),
        CrossingSpec {
            occurrence: 0,
            ..normal
        },
    ] {
        assert!(tape.crossing_gradient(&invalid, &[], 1).is_err());
    }
    Ok(())
}

#[test]
fn crossing_rejects_flat_and_unsupported_steps() -> Result<()> {
    let c = parse_netlist("V1 out 0 0.5")?;
    let edge = CrossingSpec::new(c.node("out").unwrap(), 0.5, Either);
    for (method, reason) in [
        (Method::TrBdf2, "grazing"),
        (Method::BackwardEuler, "TR-BDF2"),
    ] {
        let mut sim = simulator(c.clone(), 0.5, 1)?;
        sim.config.method = method;
        let tape = AdjointTape::record(&mut sim, 1.)?;
        let e = tape.crossing_gradient(&edge, &[], 1).unwrap_err();
        assert!(e.to_string().contains(reason), "{e}");
    }
    Ok(())
}

#[test]
fn sg13g2_psp103_inverter_crossing_and_delay_fd() -> Result<()> {
    let bundle = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !bundle.exists() {
        eprintln!("SG13G2 optional OSDI bundle unavailable");
        return Ok(());
    }
    let stop = 180e-12;
    let nominal = [0.5e-6, 0.01, 5e-15];
    let make = |[w, delvto, cap]: [f64; 3], workers| -> Result<Simulator> {
        let deck = parse_spice_str(
            &format!(
                "SG13G2 inverter chain
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
pre_osdi osdi/psp103.osdi
.option temp=27 tnom=27 reltol=1e-10 abstol=1e-16 vntol=1e-13
Vdd rail 0 1.2
Vin in 0 PWL(0 0 50p 1.2)
Mn1 mid in 0 0 sg13g2_lv_nmos_psp w={w} l=0.13u delvto={delvto}
Mp1 mid in rail rail sg13g2_lv_pmos_psp w=1u l=0.13u
C1 mid 0 {cap}
Mn2 out mid 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u
Mp2 out mid rail rail sg13g2_lv_pmos_psp w=1u l=0.13u
C2 out 0 5f"
            ),
            Some(&bundle),
        )?;
        simulator(unsafe { deck.build_circuit()? }, 2e-12, workers)
    };
    let axis = |name: &str, step| {
        ScopedParam {
            instance: 0,
            scope: ParamScope::Instance,
            name: name.into(),
            step,
        }
        .into()
    };
    let params: Vec<_> = [axis("w", 1e-11), axis("delvto", 1e-6), primitive("c1")]
        .into_iter()
        .cycle()
        .take(20)
        .collect();
    let mut sim = make(nominal, 1)?;
    let mid = sim.circuit.node("mid").unwrap();
    let out = sim.circuit.node("out").unwrap();
    let trigger = CrossingSpec::new(mid, 0.6, Falling);
    let target = CrossingSpec::new(out, 0.6, Rising);
    let measure = |tape: &AdjointTape, workers| -> Result<_> {
        Ok([
            tape.crossing_gradient(&trigger, &params, workers)?,
            tape.crossing_gradient(&target, &params, workers)?,
            tape.delay_gradient(&trigger, &target, &params, workers)?,
        ])
    };
    let tape = AdjointTape::record(&mut sim, stop)?;
    let serial = measure(&tape, 1)?;
    let parallel = measure(&AdjointTape::record(&mut make(nominal, 20)?, stop)?, 20)?;
    assert_eq!(
        serial.each_ref().map(timing_bits),
        parallel.each_ref().map(timing_bits)
    );
    assert_eq!(serial[2].time, serial[1].time - serial[0].time);
    assert!(serial[2].time > 0.);

    // Independent bracketed roots of the forward dense steps. Check every
    // accepted stage timestamp, including the two perturbed runs per axis.
    let forward = |values| -> Result<[f64; 3]> {
        let mut sim = make(values, 1)?;
        let mut mesh = tape.samples().map(|(t, _)| t.to_bits());
        assert_eq!(mesh.next(), Some(sim.time.to_bits()));
        let mut times = [None; 2];
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            assert_eq!(step.method, Method::TrBdf2);
            for u in [step.middle, 1.] {
                assert_eq!(mesh.next(), Some(step.time_at(u).to_bits()));
            }
            for (time, (node, sign)) in times.iter_mut().zip([(mid, -1.), (out, 1.)]) {
                let guard = |u| sign * (step.node_at(node, u) - 0.6);
                if time.is_none() && guard(0.) < 0. && guard(1.) >= 0. {
                    *time = Some(step.time_at(brent(0., 1., 1e-14, guard)?));
                }
            }
        }
        assert_eq!(mesh.next(), None);
        let [a, b] = times.map(Option::unwrap);
        Ok([a, b, b - a])
    };
    for (s, expected) in serial.iter().zip(forward(nominal)?) {
        relative(s.time, expected, 1e-12);
    }
    let mut worst = 0.0_f64;
    for (i, h) in [5e-11, 1e-5, 5e-19].into_iter().enumerate() {
        let mut plus = nominal;
        let mut minus = nominal;
        plus[i] += h;
        minus[i] -= h;
        let p = forward(plus)?;
        let m = forward(minus)?;
        for (k, s) in serial.iter().enumerate() {
            let fd = (p[k] - m[k]) / (plus[i] - minus[i]);
            worst = worst.max(relative(s.parameters[i].derivative, fd, 1e-4));
        }
    }
    eprintln!("SG13G2 PSP103 crossing and delay worst relative error {worst:e}");
    Ok(())
}

#[test]
fn adaptive_inductor_tape_reaches_the_exact_strobe_with_bounded_steps() -> Result<()> {
    let c = parse_netlist(
        "* driven choke
Ibias 0 feed SIN(10m 1m 1meg)
L1 feed ret 100u
R1 ret 0 2",
    )?;
    let feed = c.node("feed").unwrap();
    let step = 100e-12;
    let stop = 1e-6;
    let config = Config {
        method: Method::TrBdf2,
        initial_step: step,
        max_step: step,
        adaptive: true,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], true)?;
    sim.jump()?;
    let tape = AdjointTape::record(&mut sim, stop)?;
    assert_eq!(sim.time, stop);
    // Every second TR-BDF2 sample is an accepted step endpoint.
    let mut previous = 0.;
    for (time, _) in tape.samples().step_by(2).skip(1) {
        assert!(time > previous && time - previous <= step);
        previous = time;
    }
    assert_eq!(previous, stop);
    let expected = 0.020 + 0.1 * std::f64::consts::TAU;
    assert!((sim.voltage(feed) - expected).abs() < 1e-6);
    Ok(())
}

#[test]
fn tranmatch_inductive_jump_load_matches_same_grid_difference() -> Result<()> {
    let run = |osdi_workers| -> Result<_> {
        let measure = |r: f64, params: &[Param]| -> Result<_> {
            let c = parse_netlist(&format!(
                "* inductive startup driving a resistive load
Iin 0 a SIN(0 1m 25MEG)
L1 a 0 1u
G1 0 out a 0 1m
R1 out 0 {r}"
            ))?;
            let out = c.node("out").unwrap();
            // Freeze every TR-BDF2 stage time across the three runs.
            let mut sim = simulator(c, 5e-10, osdi_workers)?;
            assert_eq!(sim.voltage(out), 0.);
            sim.jump()?;
            assert!(sim.voltage(out) > 0.1569);
            let tape = AdjointTape::record(&mut sim, 1e-8)?;
            let grid: Vec<_> = tape.samples().map(|(t, _)| t.to_bits()).collect();
            let target = CrossingSpec::new(out, 0.1569, Falling);
            Ok((grid, tape.crossing_gradient(&target, params, osdi_workers)?))
        };
        let params = ["r1", "g1", "l1"].map(primitive);
        let (grid, center) = measure(1000., &params)?;
        let (lo_grid, lo) = measure(999.999, &[])?;
        let (hi_grid, hi) = measure(1000.001, &[])?;
        assert_eq!(grid, lo_grid);
        assert_eq!(grid, hi_grid);
        let fd = (hi.time - lo.time) * (10. / 0.002);
        // Vout is proportional to R, G and L. Equal fractional
        // changes therefore give the same crossing derivative.
        let projected = center.project(&[[(0, 10.)], [(1, 1e-5)], [(2, 1e-8)]], None)?;
        assert!((projected.output - 3.524608636747e-10).abs() < 1e-20);
        assert!((fd - 1.22e-9).abs() < 1e-11, "{fd}");
        let mut bits = grid;
        bits.extend([projected.output, projected.variance, fd].map(f64::to_bits));
        for factor in projected.factors {
            let s = factor.sensitivity;
            assert!((s / fd - 1.).abs() < 1e-6, "{s} vs {fd}");
            bits.extend([s, factor.contribution].map(f64::to_bits));
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn tranmatch_startup_preserves_independent_capacitor_bias() -> Result<()> {
    let run = |workers| -> Result<_> {
        // Both drives jump by L di/dt = 0.1 V. Only the unbuffered
        // resistive output can follow the drive instantaneously.
        let c = parse_netlist(
            "* parallel measurements
I1 0 a PWL(0 0 10n 1m)
L1 a 0 1u
G1 0 out a 0 1m
R1 out 0 1k
I2 0 b PWL(0 0 10n 1m)
L2 b 0 1u
G2 0 held b 0 1m
R2 held 0 1k
C2 held 0 1p",
        )?;
        let out = c.node("out").unwrap();
        let held = c.node("held").unwrap();
        let mut sim = simulator(c, 1e-10, workers)?;
        sim.jump()?;
        assert!((sim.voltage(out) - 0.1).abs() < 1e-14);
        assert_eq!(sim.voltage(held), 0.);
        let tape = AdjointTape::record(&mut sim, 1e-10)?;
        let mut weights = vec![vec![0.; sim.x.len()]; tape.samples().len()];
        weights[0][out.0] = 1.;
        weights[0][held.0] = 1.;
        let gradient = tape.stage_gradient(&weights, &["g1", "g2"].map(primitive), workers)?;
        assert!((gradient[0].derivative - 100.).abs() < 1e-10);
        assert_eq!(gradient[1].derivative, 0.);
        Ok([gradient[0].derivative, gradient[1].derivative].map(f64::to_bits))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
