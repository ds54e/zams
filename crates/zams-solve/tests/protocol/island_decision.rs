//! Cycle #21 automatic-island decision experiment. See benches/island_decision.md.
use super::handle;
use std::time::Instant;
use zams_solve::{api::*, *};

const OUTPUT: [&str; 2] = ["fast", "slow"];
const TAU: [f64; 2] = [1. / 64., 1.];
const VDD: f64 = 1.25;
const GRID: u64 = 256;
const TICK: f64 = 1. / GRID as f64;

#[derive(Clone, Copy, Debug)]
enum Supply {
    GroundOnly,
    SharedDc,
}

// Each leg satisfies tau * dv/dt + v = VDD, v(0) = 0. Stamp either a
// grounded Norton equivalent or a unit resistor to a common, reversed source.
fn simulator(legs: &[usize], supply: Supply, workers: usize) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let boundary = match supply {
        Supply::GroundOnly => None,
        Supply::SharedDc => {
            let rail = b.node("vdd");
            let branch = b.voltage(GROUND, rail, Source::Dc(-VDD));
            Some(DcBoundary {
                rail,
                branch,
                voltage: VDD,
            })
        }
    };
    let mut guards = Vec::new();
    let mut outputs = Vec::new();
    for &i in legs {
        let v = b.node(OUTPUT[i]);
        outputs.push(v);
        if let Some(dc) = boundary {
            b.resistor(dc.rail, v, 1.);
        } else {
            b.current(GROUND, v, Source::Dc(VDD));
            b.resistor(v, GROUND, 1.);
        }
        b.capacitor(v, GROUND, TAU[i]);
        let id = i as u32;
        guards.push(cross(
            v,
            Threshold::Absolute {
                low: VDD / 2.,
                high: VDD / 2.,
            },
            id,
            id,
            handle(id),
        ));
    }
    let c = b.build()?;
    let report = c.island_report(&outputs)?;
    assert_eq!(
        report.topology.components,
        outputs.iter().map(|&v| vec![v]).collect::<Vec<_>>()
    );
    assert_eq!(report.topology.dc_boundaries, boundary.as_slice());
    assert!(report.vetoes.is_empty());
    Simulator::new(
        c,
        Config {
            initial_step: 1e-4,
            max_step: 0.125,
            adaptive: true,
            osdi_workers: workers,
            ..Config::default()
        },
        guards,
        false,
    )
}

struct Trace {
    samples: Vec<[u64; 2]>,
    events: Vec<AmsBoundaryEvent>,
    work: Vec<GroupMetrics>,
}

fn run(split: bool, supply: Supply, workers: usize) -> Result<Trace> {
    let first: &[usize] = if split { &[0] } else { &[0, 1] };
    let mut b = AnalogSolverBridge::new(simulator(first, supply, workers)?, TICK, 64)?;
    let slow = if split {
        b.add_group(simulator(&[1], supply, workers)?)?
    } else {
        0
    };
    let node = |group: usize, name: &str| b.group(group).unwrap().circuit.node(name).unwrap();
    let fast_node = node(0, OUTPUT[0]);
    let slow_node = node(slow, OUTPUT[1]);
    b.stop_at(PhysTime::at(SvTick(GRID)))?;
    let mut events = Vec::new();
    let mut samples = Vec::new();
    let mut from = PhysTime::at(SvTick(0));
    for k in 0..=GRID {
        let tick = SvTick(k);
        let at = PhysTime::at(tick);
        while from < at {
            match b.certify(from, at, 0, &[0, 1])? {
                Certification::Earliest(batch) => {
                    from = batch[0].at;
                    events.extend(batch);
                }
                Certification::Pending => continue,
                Certification::Clear(_) => break,
            }
        }
        events.extend(b.open(tick)?);
        b.seal(tick, at)?;
        samples.push([
            b.group_voltage_at(0, at, fast_node)?.to_bits(),
            b.group_voltage_at(slow, at, slow_node)?.to_bits(),
        ]);
        from = at;
    }
    let work = (0..=slow).map(|g| b.group_metrics(g).unwrap()).collect();
    Ok(Trace {
        samples,
        events,
        work,
    })
}

fn check_physics(trace: &Trace) -> [f64; 2] {
    let mut peak = [0_f64; 2];
    assert_eq!(trace.samples.len(), GRID as usize + 1);
    for (k, pair) in trace.samples.iter().enumerate() {
        for i in 0..2 {
            let actual = f64::from_bits(pair[i]);
            let exact = -VDD * (-(k as f64) * TICK / TAU[i]).exp_m1();
            assert!(
                actual.is_finite() && actual >= 0.,
                "tick {k}, {}: {actual}",
                OUTPUT[i]
            );
            peak[i] = peak[i].max((actual - exact).abs());
        }
    }
    assert!(
        peak.iter().all(|&e| e < 5e-4),
        "peak voltage error {peak:?}"
    );
    assert_eq!(trace.events.len(), 2);
    for (i, event) in trace.events.iter().enumerate() {
        let id = i as u32;
        assert_eq!(
            (event.part, event.slot, event.seq, event.generation),
            (id, id, 1, 0)
        );
        assert_eq!(event.driver, handle(id));
        assert_eq!(event.drive.value, AmsValue::scalar_1());
        let at = event.at.diff_sec(PhysTime::default(), TICK);
        assert!(
            (at / TAU[i] - std::f64::consts::LN_2).abs() < 1e-3,
            "crossing {i} at {at}"
        );
    }
    peak
}

fn assert_worker_parity(one: &Trace, twenty: &Trace) {
    assert_eq!(one.samples, twenty.samples);
    assert_eq!(one.work, twenty.work);
    assert_eq!(one.events, twenty.events);
    // Event equality covers only the canonical key (time, part, slot, seq).
    for (a, b) in one.events.iter().zip(&twenty.events) {
        assert_eq!(
            (a.generation, a.driver, &a.drive),
            (b.generation, b.driver, &b.drive)
        );
    }
}

#[test]
fn monolithic_and_serial_split_on_the_same_grid() -> Result<()> {
    for supply in [Supply::GroundOnly, Supply::SharedDc] {
        let mono = run(false, supply, 1)?;
        let split = run(true, supply, 1)?;
        let errors = [check_physics(&mono), check_physics(&split)];
        // Same-mode worker determinism is a separate question from cut eligibility.
        assert_worker_parity(&mono, &run(false, supply, 20)?);
        assert_worker_parity(&split, &run(true, supply, 20)?);

        // Nonnegative finite samples have monotonic IEEE bit representations.
        let mut ulps = [0; 2];
        for (left, right) in mono.samples.iter().zip(&split.samples) {
            for i in 0..2 {
                ulps[i] = ulps[i].max(left[i].abs_diff(right[i]));
            }
        }
        let mut crossing_delta = Vec::new();
        for (a, b) in mono.events.iter().zip(&split.events) {
            // check_physics checked the ordered identities in both traces.
            assert_eq!(a.drive, b.drive);
            crossing_delta.push(b.at.diff_sec(a.at, TICK));
        }
        assert!(split.work[0].accepted_steps > split.work[1].accepted_steps);
        assert!(
            ulps[1] > 0 && mono.events[1].at != split.events[1].at,
            "reassess the documented slow-leg counterexample"
        );
        eprintln!("{supply:?}: max error V {errors:?}, max ULP {ulps:?}, split - mono edge seconds {crossing_delta:?}");
        for trace in [&mono, &split] {
            eprintln!("  {:?}", trace.work);
        }

        // Five paired end-to-end observations after warm-up. Alternate run
        // order to avoid always giving the same layout the hotter cache.
        let timed = |split| -> Result<_> {
            let start = Instant::now();
            std::hint::black_box(run(split, supply, 1)?);
            Ok(start.elapsed())
        };
        for pair in 0..5 {
            let reverse = pair % 2 == 1;
            let first = timed(reverse)?;
            let second = timed(!reverse)?;
            let (m, s) = if reverse {
                (second, first)
            } else {
                (first, second)
            };
            eprintln!(
                "  pair {} mono {m:?}, split {s:?}, split/mono {:.3}",
                pair + 1,
                s.as_secs_f64() / m.as_secs_f64()
            );
        }
    }
    Ok(())
}

mod cut_veto;
