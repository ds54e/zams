//! Independent fixed-mesh finite differences plus the uncheckpointed tape as
//! a bitwise oracle. The checkpointed runs must replay bounded windows.
use zams_solve::{
    adjoint::{AdjointTape, CrossingDirection, TransientObjective, TransientParameter},
    checkpoint_sens::checkpointed_objective_sensitivity,
    checkpointed_transient_sensitivity, parse_netlist, CheckpointSchedule, Circuit, Config, Method,
    ReducedPreset, Result, Simulator,
};

const STOP: f64 = 2e-9;
const H: f64 = STOP / 32.;

fn simulator(mut circuit: Circuit, workers: usize, method: Method, ax: bool) -> Result<Simulator> {
    if ax {
        circuit.set_reduced_preset(Some(ReducedPreset::Ax));
    }
    Simulator::new(
        circuit,
        Config {
            method,
            adaptive: false,
            initial_step: H,
            max_step: H,
            osdi_workers: workers,
            reduced_newton: ax,
            reduced_step_control: ax,
            atol: 1e-13,
            rtol: 1e-10,
            ..Default::default()
        },
        vec![],
        true,
    )
}

fn verify<const N: usize>(
    build: impl Fn([f64; N]) -> Result<Circuit>,
    nominal: [f64; N],
    names: [&str; N],
    method: Method,
    ax: bool,
) -> Result<()> {
    verify_instances(build, nominal, names, method, ax, Default::default())
}

fn verify_instances<const N: usize>(
    build: impl Fn([f64; N]) -> Result<Circuit>,
    nominal: [f64; N],
    names: [&str; N],
    method: Method,
    ax: bool,
    mos: std::collections::BTreeMap<String, zams_solve::checkpoint_sens::Mos1Instance>,
) -> Result<()> {
    use zams_solve::checkpoint_sens::checkpointed_transient_sensitivity_with_mos1;
    let make = |p, workers| simulator(build(p)?, workers, method, ax);
    let params = names.map(|name| TransientParameter::Primitive(name.into()));
    let mut reference = make(nominal, 1)?;
    let out = reference.circuit.node("out").unwrap();
    let tape = AdjointTape::record(&mut reference, STOP)?;
    let mesh: Vec<_> = tape.samples().map(|(t, _)| t.to_bits()).collect();
    let mut objective = vec![vec![0.; reference.x.len()]; mesh.len()];
    objective.last_mut().unwrap()[out.0] = 1.;
    // Retain every accepted stage, without restoring a single snapshot.
    // This also covers MOS1 and PULSE axes absent from stage_gradient.
    let mut full_sim = make(nominal, 1)?;
    let full = checkpointed_transient_sensitivity_with_mos1(
        &mut full_sim,
        STOP,
        out,
        &params,
        CheckpointSchedule::new(mesh.len())?,
        &mos,
    )?;
    assert_eq!(full.replayed_steps, 0);
    assert_eq!(full.peak_replay_window, 0);
    assert_eq!(full.peak_boundaries, 0);
    assert_eq!(full.peak_buffered_steps, full.forward_steps);
    let expected = full.gradients;
    // Cross-check every shared axis against the independent AdjointTape.
    let shared: Vec<_> = names
        .iter()
        .enumerate()
        .filter_map(|(i, name)| {
            let key = name.to_ascii_lowercase();
            (!key.starts_with('m') && !key.ends_with(".hi") && !key.ends_with(".lo")).then_some(i)
        })
        .collect();
    let native: Vec<_> = shared.iter().map(|&i| params[i].clone()).collect();
    assert!(!native.is_empty());
    for (i, axis) in shared
        .into_iter()
        .zip(tape.stage_gradient(&objective, &native, 1)?)
    {
        assert_eq!(
            expected[i].derivative.to_bits(),
            axis.derivative.to_bits(),
            "{}",
            names[i]
        );
    }
    let objective_fd = |p| -> Result<f64> {
        let mut sim = make(p, 1)?;
        let mut grid = vec![sim.time.to_bits()];
        while sim.time < STOP {
            let (step, _) = sim.step(STOP)?;
            if step.method == Method::TrBdf2 {
                grid.push((step.start + step.middle * (step.end - step.start)).to_bits());
            }
            grid.push(step.end.to_bits());
        }
        assert_eq!(grid, mesh);
        Ok(sim.voltage(out))
    };
    let mut differences = [0.; N];
    for (i, value) in differences.iter_mut().enumerate() {
        let mut plus = nominal;
        let mut minus = nominal;
        let delta = nominal[i].abs() * 1e-5;
        plus[i] += delta;
        minus[i] -= delta;
        *value = (objective_fd(plus)? - objective_fd(minus)?) / (plus[i] - minus[i]);
        assert!(
            value.is_finite() && *value != 0.,
            "degenerate oracle for {}",
            names[i]
        );
    }
    let mut heavy = 0;
    for budget in [2, 8] {
        for workers in [1, 4, 8] {
            let mut sim = make(nominal, workers)?;
            let result = checkpointed_transient_sensitivity_with_mos1(
                &mut sim,
                STOP,
                out,
                &params,
                CheckpointSchedule::new(budget)?,
                &mos,
            )?;
            assert_eq!(sim.time, STOP);
            assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
            assert_eq!(result.voltage.to_bits(), reference.voltage(out).to_bits());
            assert_eq!(result.gradients.len(), N);
            assert_eq!(result.forward_steps as u64, reference.stats.accepted);
            assert!(result.forward_steps > budget);
            assert_eq!(result.peak_checkpoints, budget);
            assert_eq!(result.peak_buffered_steps, budget);
            assert!((1..=budget).contains(&result.peak_replay_window));
            assert!(result.peak_boundaries <= 2 * budget);
            assert!(result.replayed_steps >= 2 * result.forward_steps);
            assert!(
                result.checkpoint_bytes >= budget * std::mem::size_of::<zams_solve::SimSnapshot>()
            );
            if budget == 2 {
                heavy = result.replayed_steps;
            } else {
                assert!(result.replayed_steps < heavy);
            }
            for (i, gradient) in result.gradients.iter().enumerate() {
                let name = names[i];
                let actual = gradient.derivative;
                let fd = differences[i];
                let rel = ((actual - fd) / fd).abs();
                assert!(
                    rel < 1e-4,
                    "{name}: adjoint {actual:e}, FD {fd:e}, relative {rel:e}"
                );
                assert!((gradient.nominal / nominal[i] - 1.).abs() < 1e-12, "{name}");
                assert_eq!(
                    actual.to_bits(),
                    expected[i].derivative.to_bits(),
                    "{name}, {workers}T, budget {budget}"
                );
                if workers == 1 && budget == 2 {
                    eprintln!("{name} relative error {rel:e}");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn rc_ladder_includes_initial_bias_and_independent_sources() -> Result<()> {
    verify(
        |[r, c, v, i]| {
            parse_netlist(&format!(
                "* ladder
Vbias a 0 {v}
Iload out 0 {i}
Iin 0 b PWL(0 0 2n 0.6m)
R1 a b 700
C1 b 0 0.4p
R2 b mid {r}
C2 mid 0 {c}
R3 mid out 500
C3 out 0 0.8p"
            ))
        },
        [1200., 0.6e-12, 0.75, 5e-5],
        ["R2", "c2", "Vbias.dc", "iload"],
        Method::TrBdf2,
        false,
    )
}

#[test]
fn diode_clipper_flow_and_stored_charge() -> Result<()> {
    verify(
        |[isat, cjo, r, c, vj, m, rs]| {
            parse_netlist(&format!(
                "* clipper
Vin in 0 PWL(0 -0.1 1n 1.1 2n 0.35)
R1 in out {r}
D1 out 0 clip
.model clip D(IS={isat} CJO={cjo} VJ={vj} M={m} RS={rs} TT=0.08n)
C1 out 0 {c}"
            ))
        },
        [1e-12, 0.35e-12, 750., 0.45e-12, 0.8, 0.4, 5.],
        ["D1.is", "d1.cjo", "r1", "c1", "d1.vj", "d1.m", "d1.rs"],
        Method::TrBdf2,
        false,
    )
}

#[test]
fn ax_mos_inverter_switching_geometry_threshold_and_gain() -> Result<()> {
    verify(
        |[w, l, kp, vto, lambda, vdd, pto, cox, cgdo]| {
            parse_netlist(&format!(
                "* inverter
Vdd dd 0 {vdd}
Vg g 0 PWL(0 0 0.5n 0 2n 1.2)
Mn out g 0 0 nch W={w} L=1u
Mp out g dd dd pch W=12u L={l}
.model nch NMOS(level=1 kp={kp} vto={vto} lambda={lambda} cox=3m cgdo=0.1n)
.model pch PMOS(level=1 kp=60u vto={pto} lambda=0.02 cox={cox} cgdo={cgdo})
Cload out 0 180f"
            ))
        },
        [8e-6, 1e-6, 1.2e-4, 0.41, 0.035, 1.2, -0.4, 3e-3, 1e-10],
        [
            "mn.w",
            "MP.l",
            "mn.kp",
            "mn.vto",
            "mn.lambda",
            "vdd",
            "mp.vto",
            "mp.cox",
            "mp.cgdo",
        ],
        Method::TrBdf2,
        true,
    )
}

#[test]
fn multistep_history_and_single_stage_methods() -> Result<()> {
    for method in [
        Method::Gear2,
        Method::BackwardEuler,
        Method::SpiceTrap,
        Method::Trapezoidal,
    ] {
        verify(
            |[r, c]| {
                parse_netlist(&format!(
                    "* ramp\nV1 a 0 PWL(0 0 2n 1)\nR1 a out {r}\nC1 out 0 {c}"
                ))
            },
            [1000., 1e-12],
            ["r1", "c1"],
            method,
            false,
        )?;
    }
    Ok(())
}

#[test]
fn bounded_storage_with_one_odd_and_oversized_budgets() -> Result<()> {
    assert!(CheckpointSchedule::new(0).is_err());
    let mut expected = None;
    for budget in [1, 3, 64] {
        let c = parse_netlist("* ramp\nV1 a 0 PWL(0 0 2n 1)\nR1 a out 1k\nC1 out 0 1p")?;
        let out = c.node("out").unwrap();
        let mut sim = simulator(c, 1, Method::TrBdf2, false)?;
        let result = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &[TransientParameter::Primitive("R1".into())],
            CheckpointSchedule::new(budget)?,
        )?;
        let bits = result.gradients[0].derivative.to_bits();
        assert_eq!(*expected.get_or_insert(bits), bits);
        assert_eq!(result.peak_checkpoints, budget.min(result.forward_steps));
        assert!(result.peak_buffered_steps <= budget);
        assert!(result.peak_boundaries <= 2 * budget);
        assert_eq!(
            result.boundary_bytes,
            result.peak_boundaries * 6 * size_of_val(sim.x.as_ref())
        );
    }
    Ok(())
}

#[test]
fn differential_pair_comparator_near_balance() -> Result<()> {
    verify(
        |[vref, tail, r, w]| {
            parse_netlist(&format!(
                "* differential comparator
Vdd dd 0 1.8
Vin in 0 PWL(0 0.87 2n 0.95)
Vref ref 0 {vref}
It ss 0 {tail}
M1 out in ss 0 nch W={w} L=1u
M2 bar ref ss 0 nch W=10u L=1u
.model nch NMOS(level=1 vto=0.4 kp=120u lambda=0.025 cox=3m)
R1 dd out {r}
R2 dd bar 8k
C1 out 0 70f
C2 bar 0 70f"
            ))
        },
        [0.91, 100e-6, 8e3, 10e-6],
        ["vref", "it", "r1", "m1.w"],
        Method::TrBdf2,
        false,
    )
}

#[test]
fn switched_capacitor_sampler_in_hold() -> Result<()> {
    verify(
        |[level, w, c, r]| {
            parse_netlist(&format!(
                "* sample during the rising ramp, then hold
Vin in 0 PWL(0 0.1 2n 0.8)
Vclk clk 0 PULSE(0 {level} 0.25n 0.25n 0.25n 0.75n 4n)
Rin in src {r}
Msw src clk out 0 sw W={w} L=1u
.model sw NMOS(level=1 vto=0.4 kp=150u lambda=0.01 cgso=0.1n cgdo=0.1n)
Ch out 0 {c}
Rleak out 0 100meg"
            ))
        },
        [1.8, 12e-6, 0.25e-12, 300.],
        ["vclk.hi", "msw.w", "ch", "rin"],
        Method::TrBdf2,
        true,
    )
}

#[test]
fn square_root_budget_bounds_storage_and_replay_work() -> Result<()> {
    // A binary step keeps both horizons exact, with no final partial step.
    let h = 2f64.powi(-34);
    let mut storage = None;
    for steps in [128, 1024] {
        let circuit =
            parse_netlist("* slow ramp\nV1 a 0 PWL(0 0 100n 1)\nR1 a out 1k\nC1 out 0 10p")?;
        let out = circuit.node("out").unwrap();
        let mut sim = Simulator::new(
            circuit,
            Config {
                adaptive: false,
                initial_step: h,
                max_step: h,
                observe_trajectory_hash: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        let result = checkpointed_transient_sensitivity(
            &mut sim,
            h * steps as f64,
            out,
            &[TransientParameter::Primitive("C1".into())],
            CheckpointSchedule::new(32)?,
        )?;
        assert_eq!(result.forward_steps, steps);
        assert_eq!(result.peak_checkpoints, 32);
        assert_eq!(result.peak_buffered_steps, 32);
        assert_eq!(result.peak_replay_window, steps / 32);
        assert!(result.window_bytes >= 32 * size_of_val(sim.x.as_ref()));
        assert_eq!(result.replayed_steps, 2 * steps);
        let bytes = (
            result.checkpoint_bytes,
            result.boundary_bytes,
            result.window_bytes,
        );
        assert_eq!(*storage.get_or_insert(bytes), bytes);
        assert!(result.gradients[0].derivative < 0.);
    }
    Ok(())
}

#[test]
fn gear_entry_inside_transient_holds_earlier_history_fixed() -> Result<()> {
    let make = || -> Result<Simulator> {
        let circuit = parse_netlist("* ramp\nV1 a 0 PWL(0 0 2n 1)\nR1 a out 1k\nC1 out 0 1p")?;
        let mut sim = simulator(circuit, 1, Method::Gear2, false)?;
        for _ in 0..5 {
            sim.step(STOP)?;
        }
        Ok(sim)
    };
    let mut reference = make()?;
    let out = reference.circuit.node("out").unwrap();
    let params = ["R1", "C1"].map(|name| TransientParameter::Primitive(name.into()));
    let tape = AdjointTape::record(&mut reference, STOP)?;
    let mut objective = vec![vec![0.; reference.x.len()]; tape.samples().len()];
    objective.last_mut().unwrap()[out.0] = 1.;
    let expected = tape.stage_gradient(&objective, &params, 1)?;
    for budget in [2, 8] {
        let mut sim = make()?;
        let result = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &params,
            CheckpointSchedule::new(budget)?,
        )?;
        assert_eq!(result.forward_steps as u64 + 5, reference.stats.accepted);
        assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
        for (axis, oracle) in result.gradients.iter().zip(&expected) {
            assert_eq!(axis.derivative.to_bits(), oracle.derivative.to_bits());
        }
    }
    Ok(())
}

#[test]
fn invalid_inputs_fail_before_advancing() -> Result<()> {
    let circuit = parse_netlist("* bias\nV1 a 0 1\nR1 a out 1k\nC1 out 0 1p")?;
    let out = circuit.node("out").unwrap();
    let mut sim = simulator(circuit, 1, Method::TrBdf2, false)?;
    let schedule = CheckpointSchedule::new(2)?;
    for (stop, node, name) in [
        (STOP, out, "missing"),
        (STOP, zams_solve::GROUND, "r1"),
        (f64::NAN, out, "r1"),
        (0., out, "r1"),
    ] {
        let param = TransientParameter::Primitive(name.into());
        assert!(
            checkpointed_transient_sensitivity(&mut sim, stop, node, &[param], schedule).is_err()
        );
        assert_eq!(sim.time, 0.);
        assert_eq!(sim.stats.accepted, 0);
    }
    Ok(())
}

fn assert_rejected_before_step(mut sim: Simulator, reason: &str) -> Result<()> {
    let out = sim.circuit.node("out").unwrap();
    let start = sim.time.to_bits();
    let err = checkpointed_transient_sensitivity(
        &mut sim,
        1e-9,
        out,
        &[TransientParameter::Primitive("I1".into())],
        CheckpointSchedule::new(2)?,
    )
    .unwrap_err();
    assert!(err.to_string().contains(reason), "{err}");
    assert_eq!(sim.time.to_bits(), start);
    assert_eq!(sim.stats.accepted, 0);
    Ok(())
}

#[test]
fn ic_clamp_release_is_rejected_before_advancing() -> Result<()> {
    // Omitting the release projection doubles dV(out)/dI1 from 1k to 2k.
    let c = parse_netlist("I1 0 out 1m\nR1 out 0 1k\n.ic V(out)=0")?;
    let config = Config {
        initial_step: 1e-9,
        max_step: 1e-9,
        adaptive: false,
        ..Config::default()
    };
    assert_rejected_before_step(Simulator::new(c, config, vec![], true)?, ".ic")
}

#[test]
fn adaptive_backward_euler_is_rejected_before_advancing() -> Result<()> {
    let c =
        parse_netlist("I1 0 out 1m\nR1 out 0 1k\nC1 out 0 1p\nI2 0 out PULSE(0 1m 0 1n 1n 1n 4n)")?;
    let config = Config {
        method: Method::BackwardEuler,
        adaptive: true,
        ..Config::default()
    };
    // Adaptive Euler supports deterministic replay. A stochastic ramp
    // must still fail before the first step, with no change to the clock.
    let noisy = Config {
        white_noise_seed: Some(173),
        noise_fmax: Some(1e9),
        ..config.clone()
    };
    assert_rejected_before_step(
        Simulator::new(c.worker_clone()?, noisy, vec![], true)?,
        "noise",
    )?;

    // Check the deterministic ramp, including its initial bias.
    let out = c.node("out").unwrap();
    let mut sim = Simulator::new(c, config, vec![], true)?;
    let result = checkpointed_transient_sensitivity(
        &mut sim,
        1e-9,
        out,
        &[TransientParameter::Primitive("I1".into())],
        CheckpointSchedule::new(8)?,
    )?;
    assert_eq!(sim.time, 1e-9);
    assert!((result.gradients[0].derivative - 1000.).abs() < 1e-8);
    Ok(())
}

#[test]
fn nonfinite_entry_time_is_rejected_before_advancing() -> Result<()> {
    let c = parse_netlist("I1 0 out 1m\nR1 out 0 1k")?;
    let mut sim = simulator(c, 1, Method::TrBdf2, false)?;
    sim.time = f64::NAN;
    assert_rejected_before_step(sim, "interval")
}

#[test]
fn mos1_parallel_multiplier_includes_junctions_and_preserves_model_axes() -> Result<()> {
    verify_instances(
        |[copies, kp, cgdo, r]| {
            parse_netlist(&format!(
                "* parallel MOS with asymmetric junctions
Vdd dd 0 1.5
Vg g 0 pwl(0 .35 2n .85)
R1 dd out {r}
Mn out g 0 0 nch W=4u L=1u m={copies} ad=2p pd=6u
.model nch nmos(level=1 vto=.42 kp={kp} lambda=.02 cox=3m cgdo={cgdo} cj=.002 cjsw=.2n)
Cload out 0 100f"
            ))
        },
        [2.5, 1.2e-4, 1e-10, 4e3],
        ["mn.m", "mn.kp", "mn.cgdo", "r1"],
        Method::TrBdf2,
        false,
        [(
            "mn".into(),
            zams_solve::checkpoint_sens::Mos1Instance {
                copies: 2.5,
                junctions: 2,
            },
        )]
        .into(),
    )
}

#[test]
fn switches_and_mx_are_rejected_before_the_first_step() -> Result<()> {
    for (extra, mx, reason) in [
        (
            "S1 a out a 0 sw1\n.model sw1 sw(ron=10 roff=1meg vt=.5 vh=.1)",
            false,
            "switch",
        ),
        ("", true, "mx"),
    ] {
        let mut circuit = parse_netlist(&format!(
            "* bias\nV1 a 0 1\nR1 a out 1k\nC1 out 0 1p\n{extra}"
        ))?;
        if mx {
            circuit.set_reduced_preset(Some(ReducedPreset::Mx {
                reference_max_step: H,
            }));
        }
        let out = circuit.node("out").unwrap();
        let mut sim = simulator(circuit, 1, Method::TrBdf2, false)?;
        let err = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &[TransientParameter::Primitive("r1".into())],
            CheckpointSchedule::new(2)?,
        )
        .unwrap_err();
        assert!(err.to_string().contains(reason), "{err}");
        assert_eq!(sim.stats.accepted, 0);
    }
    Ok(())
}

#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

#[test]
fn native_mos_geometry_replays_at_zero_ulp() -> Result<()> {
    // Exercise the solver directly, including the older bsim4va descriptor
    // when present. The CLI's foundry tests use the supported ECL build.
    for (file, model) in [
        ("bsim4_ecl", "bsim4_ecl"),
        ("bsim4", "bsim4va"),
        ("psp103", "PSP103VA"),
    ] {
        let library = osdi_dir::osdi_dir().join(format!("osdi/{file}.osdi"));
        if !library.is_file() {
            assert!(
                file == "bsim4" || std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
                "missing {}",
                library.display()
            );
            continue;
        }
        let body = if file == "psp103" {
            ""
        } else {
            "k1=.53 k2=-.018"
        };
        let make = |width: f64, workers| {
            let mut deck = zams_solve::parse_spice_str(
                &format!(
                    "* native MOS gain stage
.model dut {model} type=1 {body}
Vdd dd 0 1.2
Vg in 0 pwl(0 .35 2n .86)
Rload dd out 5k
N1 out in 0 0 dut w={width} l=0.3u
Cload out 0 100f"
                ),
                None,
            )?;
            deck.libraries.push(library.clone());
            // SAFETY: the local test bundle supplies the trusted OSDI model.
            let circuit = unsafe { deck.build_circuit()? };
            simulator(circuit, workers, Method::TrBdf2, false)
        };
        let width = 2e-6;
        let mut reference = make(width, 1)?;
        let out = reference.circuit.node("out").unwrap();
        let mut params = vec![TransientParameter::Primitive("cload".into())];
        let axes = reference.circuit.transient_osdi_parameters(0)?;
        assert!(axes.iter().any(|p| p.name == "l"));
        let w = 1 + axes.iter().position(|p| p.name == "w").unwrap();
        params.extend(axes.into_iter().map(TransientParameter::Osdi));
        let tape = AdjointTape::record(&mut reference, STOP)?;
        let mut objective = vec![vec![0.; reference.x.len()]; tape.samples().len()];
        objective.last_mut().unwrap()[out.0] = 1.;
        let expected = tape.stage_gradient(&objective, &params, 1)?;
        let forward = |v| -> Result<f64> {
            let mut sim = make(v, 1)?;
            sim.advance(STOP)?;
            assert_eq!(sim.stats.accepted, reference.stats.accepted);
            Ok(sim.voltage(out))
        };
        let (hi, lo) = (width * (1. + 1e-5), width * (1. - 1e-5));
        let fd = (forward(hi)? - forward(lo)?) / (hi - lo);
        let rel = ((expected[w].derivative - fd) / fd).abs();
        assert!(
            rel <= 1e-4,
            "{model} W: {} vs {fd}, relative {rel}",
            expected[w].derivative
        );
        for workers in [1, 8] {
            for budget in [2, 8, usize::MAX] {
                let mut sim = make(width, workers)?;
                let result = checkpointed_transient_sensitivity(
                    &mut sim,
                    STOP,
                    out,
                    &params,
                    CheckpointSchedule::new(budget)?,
                )?;
                assert_eq!(result.replayed_steps > 0, budget != usize::MAX);
                assert_eq!(result.voltage.to_bits(), reference.voltage(out).to_bits());
                assert_eq!(result.gradients.len(), expected.len());
                for (i, (actual, oracle)) in result.gradients.iter().zip(&expected).enumerate() {
                    assert_eq!(actual.nominal.to_bits(), oracle.nominal.to_bits());
                    assert_eq!(
                        actual.derivative.to_bits(),
                        oracle.derivative.to_bits(),
                        "{model} {:?} {workers}T budget {budget}",
                        params[i]
                    );
                }
            }
        }
    }
    Ok(())
}

#[path = "../support/mock_mos.rs"]
mod mock_mos;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

#[test]
fn hidden_state_is_rejected_before_preparing_parameter_stencils() -> Result<()> {
    for mode in [1, 2, 3] {
        let mut deck = zams_solve::parse_spice_str(
            &format!(
                "* private state, hysteresis or limiter history
.model dut mos4
M1 out g 0 0 dut stateful_mode={mode}
Vd out 0 0.1
Vg g 0 0.2"
            ),
            None,
        )?;
        deck.libraries.push(mock_mos::mock_mos().into());
        // SAFETY: this test compiles the repository's MOS4 fixture.
        let circuit = unsafe { deck.build_circuit()? };
        let out = circuit.node("out").unwrap();
        let mut sim = simulator(circuit, 1, Method::TrBdf2, false)?;
        let err = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &[],
            CheckpointSchedule::new(2)?,
        )
        .unwrap_err();
        assert!(err.to_string().contains("hidden state"), "{err}");
        assert_eq!(sim.stats.accepted, 0);
    }
    Ok(())
}

/// Independent observations use sim.step and bisect the dense crossing. Include
/// a clipped first step (DC derivative) and a clipped last step in the window.
fn check_objectives(
    build: impl Fn([f64; 2]) -> Result<Circuit>,
    nominal: [f64; 2],
    names: [&str; 2],
    method: Method,
    threshold: f64,
    direction: CrossingDirection,
) -> Result<()> {
    let make = |values, workers| simulator(build(values)?, workers, method, false);
    let mut reference = make(nominal, 1)?;
    let out = reference.circuit.node("out").unwrap();
    let other = reference.circuit.node("ref").unwrap();
    let (t1, t2) = (0.31 * H, STOP - 0.43 * H);
    let objectives = [
        TransientObjective::Differential { p: out, n: other },
        TransientObjective::Integral { node: out, t1, t2 },
        TransientObjective::Average { node: out, t1, t2 },
        TransientObjective::Crossing {
            node: out,
            threshold,
            direction,
        },
    ];
    let measure = |values| -> Result<_> {
        let mut sim = make(values, 1)?;
        let mut grid = Vec::new();
        let mut area = 0.;
        let mut crossing = None;
        while sim.time < STOP {
            let a = sim.time;
            let x = sim.voltage(out);
            let (step, _) = sim.step(STOP)?;
            let b = sim.time;
            let y = sim.voltage(out);
            grid.push(b.to_bits());
            let (lo, hi) = (a.max(t1), b.min(t2));
            let line = |t| x + (y - x) * ((t - a) / (b - a));
            if lo < hi {
                area += (hi - lo) * (line(lo) + line(hi)) / 2.;
            }
            if (x - threshold) * (y - threshold) < 0.
                && (y > x) == (direction == CrossingDirection::Rising)
                && crossing.is_none()
            {
                let (mut lo, mut hi) = (0., 1.);
                for _ in 0..55 {
                    let u = (lo + hi) / 2.;
                    if (step.node_at(out, u) < threshold) == (y > x) {
                        lo = u;
                    } else {
                        hi = u;
                    }
                }
                crossing = Some((step.time_at(hi), grid.len()));
            }
        }
        let (time, edge) = crossing.expect("expected an interior crossing");
        Ok((
            [
                sim.voltage(out) - sim.voltage(other),
                area,
                area / (t2 - t1),
                time,
            ],
            grid,
            edge,
        ))
    };
    let (expected, grid, edge) = measure(nominal)?;
    let mut fd = [[0.; 2]; 4];
    for axis in 0..2 {
        let mut hi = nominal;
        let mut lo = nominal;
        hi[axis] *= 1.00001;
        lo[axis] *= 0.99999;
        let (plus, plus_grid, plus_edge) = measure(hi)?;
        let (minus, minus_grid, minus_edge) = measure(lo)?;
        assert_eq!(plus_grid, grid);
        assert_eq!(minus_grid, grid);
        assert_eq!((plus_edge, minus_edge), (edge, edge));
        for i in 0..4 {
            fd[i][axis] = (plus[i] - minus[i]) / (hi[axis] - lo[axis]);
            assert!(fd[i][axis].is_finite() && fd[i][axis] != 0.);
        }
    }
    let tape = AdjointTape::record(&mut reference, STOP)?;
    let params = names.map(|name| TransientParameter::Primitive(name.into()));
    for (i, objective) in objectives.into_iter().enumerate() {
        let mut oracle = None;
        for budget in [usize::MAX, 2, 4, 8] {
            for workers in [1, 4] {
                let mut sim = make(nominal, workers)?;
                let result = checkpointed_objective_sensitivity(
                    &mut sim,
                    STOP,
                    objective,
                    &params,
                    CheckpointSchedule::new(budget)?,
                )?;
                assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
                assert_eq!(result.forward_steps, grid.len());
                assert_eq!(result.replayed_steps == 0, budget == usize::MAX);
                assert!(
                    (result.value() - expected[i]).abs() <= 2e-14 * expected[i].abs(),
                    "{objective:?}"
                );
                let bits = result
                    .gradients
                    .iter()
                    .map(|g| g.derivative.to_bits())
                    .collect::<Vec<_>>();
                let observed = (result.value().to_bits(), bits);
                assert_eq!(
                    oracle.get_or_insert_with(|| observed.clone()),
                    &observed,
                    "{objective:?} {workers}T budget {budget}"
                );
                for (axis, g) in result.gradients.iter().enumerate() {
                    let rel = (g.derivative / fd[i][axis] - 1.).abs();
                    assert!(
                        rel <= 1e-4,
                        "{objective:?} {}: adjoint {}, FD {}, relative {rel:e}",
                        names[axis],
                        g.derivative,
                        fd[i][axis]
                    );
                }
            }
        }
        // MOS1 local axes are specific to the checkpointed implementation.
        let (value, gradient) = tape.objective_gradient(objective, &params[..1], 1)?;
        let (value_bits, bits) = oracle.unwrap();
        assert_eq!(value.to_bits(), value_bits);
        assert_eq!(gradient[0].derivative.to_bits(), bits[0]);
    }
    Ok(())
}

#[test]
fn rc_differential_integral_average_and_rising_crossing() -> Result<()> {
    for method in [
        Method::TrBdf2,
        Method::Gear2,
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
    ] {
        check_objectives(
            |[r, bias]| {
                parse_netlist(&format!(
                    "* nonuniform ramp
Vbias ref 0 {bias}
Iin 0 out PWL(0 0 0.37n 0.11m 2n 1m)
R1 ref out {r}
R2 out 0 10k
C1 out 0 0.45p"
                ))
            },
            [850., 0.18],
            ["r1", "vbias"],
            method,
            0.54,
            CrossingDirection::Rising,
        )?;
    }
    Ok(())
}

#[test]
fn mos1_differential_integral_average_and_falling_crossing() -> Result<()> {
    check_objectives(
        |[load, vto]| {
            parse_netlist(&format!(
                "* loaded inverter
Vdd ref 0 1.2
Vg in 0 PWL(0 0 0.5n 0 2n 1.2)
Mn out in 0 0 nch W=8u L=1u
Mp out in ref ref pch W=12u L=1u
.model nch NMOS(level=1 kp=120u vto={vto} lambda=0.035 cox=3m)
.model pch PMOS(level=1 kp=60u vto=-0.4 lambda=0.02 cox=3m)
Cload out 0 {load}"
            ))
        },
        [120e-15, 0.41],
        ["cload", "mn.vto"],
        Method::TrBdf2,
        0.69,
        CrossingDirection::Falling,
    )
}

#[test]
fn invalid_windows_thresholds_and_absent_edges_fail_closed() -> Result<()> {
    let c = parse_netlist("* constant\nV1 a 0 1\nR1 a out 1k\nC1 out 0 1p")?;
    let node = c.node("out").unwrap();
    let mut sim = simulator(c, 1, Method::TrBdf2, false)?;
    let schedule = CheckpointSchedule::new(2)?;
    let direction = CrossingDirection::Falling;
    for objective in [
        TransientObjective::Integral { node, t1: H, t2: H },
        TransientObjective::Average {
            node,
            t1: -H,
            t2: STOP,
        },
        TransientObjective::Average {
            node,
            t1: H,
            t2: STOP + H,
        },
        TransientObjective::Crossing {
            node,
            threshold: f64::NAN,
            direction,
        },
        TransientObjective::Differential {
            p: node,
            n: zams_solve::Node(sim.x.len()),
        },
    ] {
        assert!(
            checkpointed_objective_sensitivity(&mut sim, STOP, objective, &[], schedule).is_err()
        );
        assert_eq!(sim.stats.accepted, 0);
    }
    let missing = TransientObjective::Crossing {
        node,
        threshold: 0.5,
        direction,
    };
    let err =
        checkpointed_objective_sensitivity(&mut sim, STOP, missing, &[], schedule).unwrap_err();
    assert!(err.to_string().contains("no matching threshold crossing"));
    Ok(())
}

#[test]
fn revolve_ten_thousand_steps_binomial_replay_and_storage() -> Result<()> {
    let h = 2f64.powi(-40);
    let steps = 10_000;
    let mut expected = None;
    for budget in [80, 32] {
        let c = parse_netlist("* ramp\nV1 in 0 PWL(0 0 20n 1)\nR1 in out 1k\nC1 out 0 1p")?;
        let out = c.node("out").unwrap();
        let mut sim = Simulator::new(
            c,
            Config {
                adaptive: false,
                initial_step: h,
                max_step: h,
                method: Method::BackwardEuler,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        let result = checkpointed_transient_sensitivity(
            &mut sim,
            h * steps as f64,
            out,
            &[TransientParameter::Primitive("R1".into())],
            CheckpointSchedule::new(budget)?,
        )?;
        assert_eq!(result.forward_steps, steps);
        assert_eq!(result.peak_checkpoints, budget);
        assert!(result.peak_boundaries <= 2 * budget);
        assert!(result.peak_replay_window <= budget);
        let bits = result.gradients[0].derivative.to_bits();
        assert_eq!(*expected.get_or_insert(bits), bits);
        // Both horizons lie strictly between beta(s,1) and beta(s,2).
        // Griewank's optimum P(w,s) = t*w - C(s+t,t-1), t = 2.
        let windows = steps.div_ceil(budget);
        assert!(windows > budget + 1 && windows <= (budget + 1) * (budget + 2) / 2);
        let optimal = (2 * windows - (budget + 2)) * budget;
        // One additional chronological pass. At 32 slots the boundary
        // stack also needs regeneration in groups of <= 10 windows.
        let extra = if budget == 80 {
            0
        } else {
            let groups = windows.div_ceil(10);
            // Each group traverses all its steps once, then replays
            // only the interior windows (both outer windows excluded).
            steps + (windows - 2 * groups) * budget
        };
        assert_eq!(result.replayed_steps, optimal + steps + extra);
        assert!(result.replayed_steps <= 5 * steps);
    }
    Ok(())
}

#[test]
fn short_crossing_steps_use_the_monotone_swing_on_tape_and_checkpoints() -> Result<()> {
    for (sign, direction) in [
        (1., CrossingDirection::Rising),
        (-1., CrossingDirection::Falling),
    ] {
        let c = parse_netlist(&format!(
            "* 1 uV per accepted step at out\nV1 in 0 PWL(0 0 2n {}u)\nR1 in out 1k\nR2 out 0 1k",
            sign * 64.
        ))?;
        let node = c.node("out").unwrap();
        let make = || -> Result<_> {
            let mut sim = simulator(c.clone(), 1, Method::TrBdf2, false)?;
            sim.config.atol = 1e-6;
            Ok(sim)
        };
        let tape = AdjointTape::record(&mut make()?, STOP)?;
        let params = [TransientParameter::Primitive("r1".into())];
        for level in [1.25, 16.25, 31.25] {
            let threshold = sign * level * 1e-6;
            let objective = TransientObjective::Crossing {
                node,
                threshold,
                direction,
            };
            let edge = zams_solve::adjoint::CrossingSpec::new(node, threshold, direction);
            let full = tape.crossing_gradient(&edge, &params, 1);
            let replay = checkpointed_objective_sensitivity(
                &mut make()?,
                STOP,
                objective,
                &params,
                CheckpointSchedule::new(2)?,
            );
            if level != 16.25 {
                // A short unresolved edge cannot borrow swing beyond the interval.
                assert!(full.unwrap_err().to_string().contains("grazing"));
                assert!(replay.unwrap_err().to_string().contains("grazing"));
                continue;
            }
            let full = full?;
            let replay = replay?;
            let time = level * H;
            for (t, d) in [
                (full.time, full.parameters[0].derivative),
                (replay.value(), replay.gradients[0].derivative),
            ] {
                assert!((t / time - 1.).abs() < 1e-12);
                assert!((d / (time / 2000.) - 1.).abs() < 1e-12);
            }
        }
    }
    Ok(())
}
