//! Build this target in release mode on 405dff43 with the same test file,
//! save its test executable, then run on the candidate with
//! CHECKPOINT_BASELINE=/absolute/path/to/base flock -x /tmp/zams-bench.lock \
//!   cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_checkpoint_sens_turbo -- --ignored --nocapture
//! Timing excludes setup. A separate glibc libmemusage run measures whole-process
//! peak live heap, including the simulator, test harness and worker pool.
use std::{path::Path, process::Command, time::Instant};
use zams_solve::{
    adjoint::{AdjointTape, TransientObjective as Obj, TransientParameter as Param},
    checkpoint_sens::checkpointed_objective_sensitivity as solve,
    parse_netlist, CheckpointSchedule, CheckpointSensitivity, Config, Method, Result, Simulator,
};

fn ladder(workers: usize, method: Method, h: f64, adaptive: bool, r: f64) -> Result<Simulator> {
    let c = parse_netlist(&format!(
        "Vbias vdd 0 0.3
Iin 0 a PWL(0 0 2n 1m)
Iload out 0 50u
R1 vdd a 1k
C1 a 0 0.2p
R2 a b {r}
C2 b 0 0.3p
R3 b out 500
C3 out 0 0.4p
D1 out 0 1e-12 0.026"
    ))?;
    Simulator::new(
        c,
        Config {
            method,
            adaptive,
            osdi_workers: workers,
            initial_step: h,
            max_step: h,
            rtol: if adaptive { 1e-3 } else { 1e-10 },
            atol: 1e-13,
            ..Config::default()
        },
        vec![],
        true,
    )
}

fn axes() -> [Param; 8] {
    ["R2", "C2", "R1", "C1", "R3", "C3", "Vbias", "Iload"].map(|s| Param::Primitive(s.into()))
}

fn words(sim: &Simulator, result: &CheckpointSensitivity) -> Vec<u64> {
    let mut bits = vec![result.value().to_bits(), result.forward_steps as u64];
    bits.extend(sim.trajectory_digest());
    bits.extend(sim.x.iter().map(|x| x.to_bits()));
    for g in &result.gradients {
        bits.extend([g.nominal.to_bits(), g.derivative.to_bits()]);
    }
    bits
}

#[test]
fn checkpoint_windows_match_tape_and_frozen_differences() -> Result<()> {
    assert!(CheckpointSchedule::new(0).is_err());
    assert!(CheckpointSchedule::single_sweep(0).is_err());
    let h = 2f64.powi(-34);
    for (method, steps, adaptive) in [
        (Method::TrBdf2, 1, false),
        (Method::Gear2, 2, false),
        (Method::Gear2, 17, false),
        (Method::TrBdf2, 19, false),
        (Method::TrBdf2, 13, true),
    ] {
        // Repeated requests share the same stamps but have independent sums.
        // 128 columns over four TR-BDF2 steps fill all eight worker lanes.
        let count = if steps == 19 { 128 } else { 8 };
        let mut params: Vec<_> = axes().into_iter().cycle().take(count).collect();
        if adaptive {
            params.push(Param::Primitive("D1.is".into()));
        }
        let make = |workers, r| ladder(workers, method, h, adaptive, r);
        let mut reference = make(1, 300.)?;
        let stop = h * f64::from(steps);
        let objective = Obj::Average {
            node: reference.circuit.node("out").unwrap(),
            t1: 0.15 * stop,
            t2: stop,
        };
        let empty = solve(
            &mut reference,
            0.,
            objective,
            &params,
            CheckpointSchedule::new(1)?,
        );
        assert!(empty.is_err());
        assert_eq!(reference.stats.accepted, 0);
        let tape = AdjointTape::record(&mut reference, stop)?;
        let (value, gradients) = tape.objective_gradient(objective, &params, 1)?;
        for single in [false, true] {
            let mut expected = None;
            for budget in [usize::MAX, 1, 2, 4] {
                let schedule = if single {
                    CheckpointSchedule::single_sweep(budget)?
                } else {
                    CheckpointSchedule::new(budget)?
                };
                for workers in [1, 4, 8] {
                    let mut sim = make(workers, 300.)?;
                    let result = solve(&mut sim, stop, objective, &params, schedule)?;
                    assert_eq!(sim.time, stop);
                    assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
                    assert_eq!(result.value().to_bits(), value.to_bits());
                    assert_eq!(result.gradients.len(), params.len());
                    assert!(result.peak_checkpoints <= budget);
                    assert!(result.peak_replay_window <= budget);
                    assert!(result.peak_boundaries <= budget.saturating_mul(2));
                    assert_eq!(result.replayed_steps == 0, result.forward_steps <= budget);
                    for (g, oracle) in result.gradients.iter().zip(&gradients) {
                        assert_eq!(g.nominal.to_bits(), oracle.nominal.to_bits());
                        if single || adaptive {
                            // Reverse contraction sums the same stamps in the opposite order.
                            assert!(
                                (g.derivative - oracle.derivative).abs()
                                    <= 2e-12 * oracle.derivative.abs().max(1e-10)
                            );
                        } else {
                            assert_eq!(g.derivative.to_bits(), oracle.derivative.to_bits());
                        }
                    }
                    if expected.is_none() {
                        let voltage = |r| result.replay_objective(make(1, r)?, objective);
                        let fd = (voltage(300.003)? - voltage(299.997)?) / 0.006;
                        assert!((result.gradients[0].derivative / fd - 1.).abs() < 1e-6);
                    }
                    let actual = words(&sim, &result);
                    assert_eq!(
                        expected.get_or_insert_with(|| actual.clone()),
                        &actual,
                        "{method:?} {steps} steps, budget {budget}, {workers}T"
                    );
                }
            }
        }
    }
    Ok(())
}

fn measure(workers: usize, single: bool) -> Result<()> {
    let h = 2f64.powi(-40);
    let mut sim = ladder(workers, Method::TrBdf2, h, false, 300.)?;
    let objective = Obj::Terminal(sim.circuit.node("out").unwrap());
    let schedule = if single {
        CheckpointSchedule::single_sweep(32)?
    } else {
        CheckpointSchedule::new(16)?
    };
    // Contrast the small linear contractions with a nonlinear column that
    // keeps all configured lanes eligible throughout the single sweep.
    let mut params = axes().to_vec();
    if single {
        params.push(Param::Primitive("D1.is".into()));
    }
    let start = Instant::now();
    let result = solve(&mut sim, h * 1024., objective, &params, schedule)?;
    let ns = start.elapsed().as_nanos();
    assert_eq!(result.forward_steps, 1024);
    println!(
        "CHECKPOINT_SAMPLE {ns} {} {} {:?}",
        result.replayed_steps,
        result.reverse_stages,
        words(&sim, &result)
    );
    Ok(())
}

fn sample(binary: &Path, case: &str, heap: bool) -> (u128, String) {
    let mut cmd = Command::new(binary);
    // Keep the command-line allocation independent of the executable path.
    #[cfg(unix)]
    std::os::unix::process::CommandExt::arg0(&mut cmd, "checkpoint_sens");
    cmd.args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("CHECKPOINT_CASE", case);
    if heap {
        cmd.env("LD_PRELOAD", "libmemusage.so")
            .env("MEMUSAGE_NO_TIMER", "1");
    }
    let output = cmd.output().unwrap();
    let err = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{err}");
    let out = String::from_utf8(output.stdout).unwrap();
    let line = out
        .split_once("CHECKPOINT_SAMPLE ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    let (ns, words) = line.split_once(' ').unwrap();
    let measure = if heap {
        err.split_once("heap peak: ")
            .expect("requires glibc libmemusage")
            .1
            .split(',')
            .next()
            .unwrap()
    } else {
        ns
    };
    (measure.parse().unwrap(), words.to_owned())
}

#[test]
#[ignore = "paired release benchmark with glibc heap profiling"]
fn paired_release() -> Result<()> {
    if let Ok(case) = std::env::var("CHECKPOINT_CASE") {
        let (workers, single) = case.split_once(' ').unwrap();
        let workers = workers.parse().unwrap();
        let single = single.parse().unwrap();
        if std::env::var_os("MEMUSAGE_NO_TIMER").is_some() {
            // The thread-local pool signals its helpers on drop. Let them
            // finish before libmemusage uninstalls its allocation hooks.
            let threads = || std::fs::read_dir("/proc/self/task").unwrap().count();
            let before = threads();
            std::thread::spawn(move || measure(workers, single))
                .join()
                .unwrap()?;
            let start = Instant::now();
            while threads() > before {
                assert!(start.elapsed().as_secs() < 5, "workers still live");
                std::thread::yield_now();
            }
            return Ok(());
        }
        return measure(workers, single);
    }
    let base =
        std::env::var_os("CHECKPOINT_BASELINE").expect("supply the 405dff43 test executable");
    let new = std::env::current_exe().unwrap();
    for single in [false, true] {
        let mut expected = None;
        for workers in [1, 4, 8] {
            let case = format!("{workers} {single}");
            let mut pair = |swap, heap| {
                let mut bins = [Path::new(&base), &new];
                if swap {
                    bins.reverse();
                }
                let mut values = bins.map(|bin| {
                    let (value, words) = sample(bin, &case, heap);
                    assert_eq!(expected.get_or_insert_with(|| words.clone()), &words);
                    value
                });
                if swap {
                    values.reverse();
                }
                values
            };
            let [old_heap, new_heap] = pair(false, true);
            let mut times = std::array::from_fn::<_, 7, _>(|i| {
                let [a, b] = pair(i % 2 == 1, false);
                (a, b, a as f64 / b as f64)
            });
            times.sort_by(|a, b| a.2.total_cmp(&b.2));
            let (a, b, ratio) = times[3];
            let mode = if single { "single" } else { "tree" };
            println!("{mode} {workers}T median pair of 7: {a} -> {b} ns ({ratio:.3}x), peak heap {old_heap} -> {new_heap} bytes");
        }
    }
    Ok(())
}

#[test]
fn finite_objective_does_not_mask_overflow() -> Result<()> {
    // At zero bias the capacitor keeps the transient solve finite. The
    // integral's entry seed overflows only in the DC solve, even with no axes.
    // In the second circuit only the gain derivative overflows (10 kV drive).
    let h = 1e306;
    for (deck, axis, reason) in [
        (
            "R1 out 0 1k\nC1 out 0 1e304",
            None,
            "non-finite initial DC adjoint",
        ),
        (
            "V1 in 0 1e4\nG1 0 out in 0 1e-8\nR1 out 0 1",
            Some("G1"),
            "non-finite transient parameter gradient",
        ),
    ] {
        let c = parse_netlist(deck)?;
        let node = c.node("out").unwrap();
        let mut sim = Simulator::new(
            c,
            Config {
                initial_step: h,
                max_step: h,
                method: Method::BackwardEuler,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        let params: Vec<_> = axis
            .into_iter()
            .map(|s| Param::Primitive(s.into()))
            .collect();
        let err = solve(
            &mut sim,
            h,
            Obj::Integral {
                node,
                t1: 0.,
                t2: h,
            },
            &params,
            CheckpointSchedule::new(1)?,
        )
        .unwrap_err();
        assert!(err.to_string().contains(reason), "{err}");
    }
    Ok(())
}
