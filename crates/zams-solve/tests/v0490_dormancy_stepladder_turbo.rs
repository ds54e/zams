//! Build this target on 405dff43 first and save its release test executable.
//! Set DORMANCY_BASELINE to that executable and run the candidate with
//! --ignored --nocapture --test-threads=1 under the benchmark locks.
//! The regular test needs neither git nor a second build.
use std::{hint::black_box, ops::Range, path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::Backend, CircuitBuilder, Config, DeviceEval, EvalPoint, LocalStamp, Mos1, MosType,
    Node, Result, Simulator, Source, SparseLuMode, StepLadder, GROUND,
};

// The manager is crate-private and has no simulator hook in this release.
// Compile the same source here, including its native MOS regression tests.
#[path = "../src/detmath.rs"]
mod detmath;
#[path = "../src/dormancy.rs"]
mod dormancy;
use dormancy::{ChargeStep, Curvature, DormancyConfig, DormancyManager, DormancyMode};

fn error(s: impl Into<String>) -> zams_solve::api::AmsError {
    zams_solve::api::AmsError::ProtocolViolation(s.into())
}

const TAU: f64 = 1. / (1 << 30) as f64;
const C: f64 = TAU / 1024.;

// Binary slopes make the affine stamps independently reproducible with
// dormancy off, even when the predicted displacement is nonzero.
fn stamp<const N: usize>(out: &mut LocalStamp, v: f64, quadratic: bool) -> Curvature {
    out.clear(N);
    let (law, derivative) = if quadratic { (v * v, 2. * v) } else { (v, 1.) };
    for (value, matrix, scale) in [
        (&mut out.f, &mut out.jf, 1. / 1024.),
        (&mut out.q, &mut out.jq, C),
    ] {
        value[0] = scale * law;
        value[N - 1] = -value[0];
        let slope = scale * derivative;
        matrix[0] = slope;
        matrix[N - 1] = -slope;
        matrix[N * (N - 1)] = -slope;
        matrix[N * N - 1] = slope;
    }
    Curvature {
        l_i: if quadratic { 8. / 1024. } else { 0. },
        l_q: if quadratic { 8. * C } else { 0. },
        radius_v: 0.01,
    }
}

#[derive(Default, Debug, PartialEq)]
struct Lane {
    stamps: Vec<u64>,
    decisions: Vec<u64>,
}

fn partition<const N: usize, const TRACE: bool>(
    ids: Range<usize>,
    stride: usize,
    steps: usize,
    mode: DormancyMode,
    quadratic: bool,
) -> Result<Vec<Lane>> {
    let mut m = DormancyManager::<N>::new(
        ids.len(),
        DormancyConfig {
            mode,
            quiet_abs_v: 1e-4,
            min_quiet_steps: 2,
            ..Default::default()
        },
    )?;
    assert_eq!(m.enabled(), mode == DormancyMode::Enabled);
    let mut trace: Vec<_> = (0..ids.len())
        .step_by(stride)
        .map(|_| Lane::default())
        .collect();
    let mut out = LocalStamp::default();
    for k in 0..steps {
        for (i, lane) in trace.iter_mut().enumerate() {
            let device = i * stride;
            let id = ids.start + device;
            if (id + k).is_multiple_of(43) {
                continue;
            }
            let phase = (id * 3 + k) % 53;
            let v = if phase == 0 {
                0.75
            } else {
                0.25 + phase as f64 / (1 << 20) as f64
            };
            let mut x = [0.; N];
            x[0] = v;
            x[1] = -0.;
            let step = if k % 5 == 0 {
                ChargeStep::euler(TAU)
            } else {
                ChargeStep([1.5 / TAU, -2. / TAU, 0.5 / TAU])
            };
            // Dirty all five buffers, including a different stamp width.
            if TRACE && phase == 7 {
                out.clear(N + 1);
                out.dq_dt.push(f64::NAN);
            }
            m.evaluate_step(device, x, step, 1e-8, &mut out, |s| {
                Ok(Some(stamp::<N>(s, v, quadratic)))
            })?;
            if TRACE {
                assert!(out.dq_dt.is_empty());
                for values in [&out.f, &out.q, &out.jf, &out.jq] {
                    lane.stamps.extend(values.iter().map(|v| v.to_bits()));
                }
                lane.decisions
                    .push(m.pending_bound(device).unwrap_or(-1.).to_bits());
            } else {
                black_box(&out);
            }
        }
        if k % 73 == 37 {
            m.on_step_reject();
        } else {
            m.on_step_accepted();
        }
        if TRACE {
            for (i, lane) in trace.iter_mut().enumerate() {
                lane.decisions.push(u64::from(m.is_dormant(i * stride)));
            }
        }
    }
    for (i, lane) in trace.iter_mut().enumerate() {
        let s = m.stats(i * stride);
        if mode == DormancyMode::Enabled {
            assert!(s.skipped_evals > 0 && s.exact_evals > 0);
        }
        lane.decisions.extend([
            s.skipped_evals,
            s.exact_evals,
            s.wakeups_by_force,
            s.wakeups_by_voltage,
            s.wakeups_by_reject,
            s.wakeups_by_refresh,
            s.max_certified_residual.to_bits(),
        ]);
    }
    black_box(&m);
    Ok(trace)
}

fn partitions<const N: usize>(workers: usize, mode: DormancyMode) -> Result<Vec<Lane>> {
    const DEVICES: usize = 131;
    std::thread::scope(|scope| {
        let jobs: Vec<_> = (0..workers)
            .map(|j| {
                let ids = j * DEVICES / workers..(j + 1) * DEVICES / workers;
                scope.spawn(move || partition::<N, true>(ids, 1, 64, mode, false))
            })
            .collect();
        let mut lanes = Vec::new();
        for job in jobs {
            lanes.extend(job.join().unwrap()?);
        }
        Ok(lanes)
    })
}

fn check_partitions<const N: usize>() -> Result<()> {
    let exact = partitions::<N>(1, DormancyMode::Off)?;
    let serial = partitions::<N>(1, DormancyMode::Enabled)?;
    for (a, b) in serial.iter().zip(&exact) {
        assert_eq!(a.stamps, b.stamps);
    }
    for workers in [4, 8] {
        assert_eq!(partitions::<N>(workers, DormancyMode::Enabled)?, serial);
    }
    Ok(())
}

fn ladder(
    osdi_workers: usize,
    step_ladder_policy: StepLadder,
    sparse_lu_mode: SparseLuMode,
) -> Result<Vec<u64>> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let out = b.node("out");
    let knots = [TAU, 2. * TAU, 3. * TAU, 4. * TAU];
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![
            (0., 0.),
            (knots[0], 0.),
            (knots[1], 1.),
            (knots[2], 1.),
            (knots[3], 0.),
        ]),
    );
    b.resistor(input, out, 1024.);
    b.capacitor(out, GROUND, C);
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            backend: Backend::Sparse,
            osdi_workers,
            step_ladder: true,
            step_ladder_policy,
            sparse_lu_mode,
            initial_step: TAU,
            max_step: TAU,
            rtol: 1e-8,
            atol: 1e-11,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut bits = Vec::new();
    let mut corners = 0;
    let stop = 5. * TAU;
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        assert!(step.end > step.start && sim.stats.accepted < 100_000);
        if knots.get(corners) == Some(&step.end) {
            corners += 1;
        }
        // Superposition of four unit ramp responses, time in RC units.
        let [a, b, c, d] = knots.map(|t| {
            let u = ((step.end - t) / TAU).max(0.);
            u + (-u).exp_m1()
        });
        let error = (step.last[out.0] - (a - b - c + d)).abs();
        assert!(error < 5e-9, "t={} error={error:e} V", step.end);
        bits.extend([
            step.end.to_bits(),
            step.middle.to_bits(),
            sim.stats.last_lte.to_bits(),
            sim.stats.rejected,
            sim.stats.lte_rejected,
            sim.trajectory_hash,
        ]);
        for row in [
            &step.first[..],
            &step.stage,
            &step.last,
            sim.accepted_charge(),
            sim.accepted_qdot(),
        ] {
            bits.extend(row.iter().map(|x| x.to_bits()));
        }
        sim.recycle_step(step);
    }
    assert_eq!(corners, knots.len());
    assert!(sim.stats.lte_rejected > 0);
    Ok(bits)
}

#[test]
fn exact_partitions_and_adaptive_rc_across_workers() -> Result<()> {
    check_partitions::<4>()?;
    check_partitions::<9>()?;
    for policy in [StepLadder::EighthOctave, StepLadder::Sqrt2] {
        let reference = ladder(1, policy, SparseLuMode::FullFactorPerStage)?;
        for workers in [1, 4, 8] {
            assert_eq!(
                ladder(workers, policy, SparseLuMode::CrossStageRefactor)?,
                reference
            );
        }
    }
    Ok(())
}

const CASES: [&str; 5] = [
    "4-pin dense",
    "4-pin 1/32 active",
    "9-row dense",
    "4-pin dense quadratic",
    "RC ladder control",
];

fn measure(case: usize) -> Result<(u128, Vec<u64>)> {
    let now = Instant::now();
    if case == 4 {
        let mut last = Vec::new();
        for _ in 0..4 {
            last.clear();
            for policy in [StepLadder::EighthOctave, StepLadder::Sqrt2] {
                last.extend(black_box(ladder(
                    1,
                    policy,
                    SparseLuMode::CrossStageRefactor,
                )?));
            }
        }
        return Ok((now.elapsed().as_nanos(), last));
    }
    let mode = DormancyMode::Enabled;
    let lanes = match case {
        0 | 3 => partition::<4, false>(0..1024, 1, 512, mode, case == 3)?,
        1 => partition::<4, false>(0..8192, 32, 512, mode, false)?,
        2 => partition::<9, false>(0..512, 1, 512, mode, false)?,
        _ => unreachable!(),
    };
    let ns = now.elapsed().as_nanos();
    // Include a complete short trajectory across a word boundary outside
    // the timed region, alongside every timed device's counters and bound.
    let trace = match case {
        0 | 3 => partition::<4, true>(0..5, 1, 64, mode, case == 3)?,
        1 => partition::<4, true>(0..129, 32, 64, mode, false)?,
        _ => partition::<9, true>(0..5, 1, 64, mode, false)?,
    };
    let words = lanes
        .into_iter()
        .chain(trace)
        .flat_map(|lane| lane.stamps.into_iter().chain(lane.decisions))
        .collect();
    Ok((ns, words))
}

fn sample(exe: &Path) -> Vec<(u128, String)> {
    let result = Command::new(exe)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "--nocapture",
            "--test-threads=1",
        ])
        .env("DORMANCY_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let samples: Vec<_> = String::from_utf8(result.stdout)
        .unwrap()
        .lines()
        .filter_map(|line| line.strip_prefix("DS_SAMPLE "))
        .map(|line| {
            let (time, words) = line.split_once(' ').unwrap();
            (time.parse().unwrap(), words.to_owned())
        })
        .collect();
    assert_eq!(samples.len(), CASES.len());
    samples
}

#[test]
#[ignore = "paired release benchmark with a local 405dff43 executable"]
fn paired_release_benchmark() -> Result<()> {
    if std::env::var_os("DORMANCY_SAMPLE").is_some() {
        for case in 0..CASES.len() {
            let (ns, words) = measure(case)?;
            println!("\nDS_SAMPLE {ns} {words:x?}");
        }
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("DORMANCY_BASELINE")
        .expect("build this test on 405dff43 and set DORMANCY_BASELINE to the saved binary");
    let baseline = Path::new(&baseline);
    let mut pairs = [const { Vec::new() }; CASES.len()];
    for i in 0..8 {
        let (before, after) = if i % 2 == 0 {
            (sample(baseline), sample(&current))
        } else {
            let after = sample(&current);
            (sample(baseline), after)
        };
        for (case, ((a, left), (b, right))) in before.into_iter().zip(after).enumerate() {
            assert!(left == right, "{} differs from release", CASES[case]);
            if i != 0 {
                pairs[case].push((a as f64 / b as f64, a, b));
            }
        }
    }
    for (name, mut samples) in CASES.into_iter().zip(pairs) {
        samples.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (ratio, a, b) = samples[samples.len() / 2];
        println!(
            "{name}, median of 7 pairs, {:.6} ms -> {:.6} ms ({ratio:.3}x)",
            a as f64 / 1e6,
            b as f64 / 1e6
        );
    }
    Ok(())
}
