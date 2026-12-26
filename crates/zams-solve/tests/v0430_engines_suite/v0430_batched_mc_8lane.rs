//! Release timing includes the nominal trajectory, all model builds, DC,
//! waveform storage and full scalar reruns. Run this test in isolation for
//! timing, with --nocapture --test-threads=1. CI gates on numerical results.

use std::time::Instant;
use zams_solve::{
    batched_mc::{perturbations, philox, Bailout, Options, ReferenceGrid, Sample, LANE},
    Circuit, CircuitBuilder, Config, Mos1, MosType, Node, Result, Simulator, Source, GROUND,
};

const PS: f64 = 1e-12;
const FF: f64 = 1e-15;
const VDD: f64 = 1.2;
const STOP: f64 = 160. * PS;
const SEED: u64 = 0x4306;
// Common threshold and gain, six device-local pairs, wire R and C, tail selector.
const SIGMA: [f64; 17] = [
    0.004, 0.02, 0.006, 0.015, 0.006, 0.015, 0.006, 0.015, 0.006, 0.015, 0.006, 0.015, 0.006,
    0.015, 0.02, 0.015, 1.,
];
const Q: usize = 0;
const QB: usize = 1;
const WL: usize = 2;
const VOLTAGES: usize = 7;

fn tail(p: &[f64]) -> bool {
    p[16].abs() > 2.
}

// Write a zero into a 6T cell holding a one. The access pair sees loaded,
// resistively driven complementary bit lines and a finite word-line slew.
fn cell(p: &[f64]) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [q, qb, wl, bl, blb, supply, drive] =
        ["q", "qb", "wl", "bl", "blb", "vdd", "select"].map(|name| b.node(name));
    b.voltage(supply, GROUND, Source::Dc(VDD));
    b.voltage(
        drive,
        GROUND,
        Source::Pwl(vec![
            (0., 0.),
            (8. * PS, 0.),
            (38. * PS, VDD),
            (110. * PS, VDD),
            (136. * PS, 0.),
        ]),
    );
    let r = 1. + p[14];
    let cap = FF * (1. + p[15]);
    b.resistor(drive, wl, 300. * r);
    // Rare extra fanout has enough capacitance to defeat the nominal chord.
    b.capacitor(wl, GROUND, if tail(p) { 32. * cap } else { 9. * cap });
    for (line, rail) in [(bl, GROUND), (blb, supply)] {
        b.resistor(line, rail, 175. * r);
        b.capacitor(line, GROUND, 24. * cap);
    }
    for (i, (out, gate, line)) in [(q, qb, bl), (qb, q, blb)].into_iter().enumerate() {
        b.capacitor(out, GROUND, 5. * cap);
        for (j, (kind, pins, w)) in [
            (MosType::Pmos, [out, gate, supply, supply], 0.65),
            (MosType::Nmos, [out, gate, GROUND, GROUND], 1.6),
            (MosType::Nmos, [out, wl, line, GROUND], 1.45),
        ]
        .into_iter()
        .enumerate()
        {
            let k = 2 + 2 * (3 * i + j);
            let beta = if kind == MosType::Nmos { 180e-6 } else { 90e-6 };
            b.mos1(Mos1 {
                vth: 0.34 + p[0] + p[k],
                kp: beta * (1. + p[1] + p[k + 1]),
                w: w * 1e-6,
                l: 0.18e-6,
                lambda: 0.04,
                cox: 3e-3,
                cgso: 1.5e-10,
                cgdo: 1.5e-10,
                cj: 0.25 * w * FF,
                ..Mos1::level1(kind, pins)
            });
        }
    }
    for n in [q, blb, supply] {
        b.ic(n, VDD);
    }
    b.nodeset("q", VDD);
    b.nodeset("qb", 0.);
    b.set_newton_tolerances(1e-8, 1e-13, 1e-10)?;
    b.build()
}

fn settings() -> Config {
    Config {
        initial_step: 0.1 * PS,
        max_step: 0.3 * PS,
        atol: 1e-5,
        rtol: 1e-5,
        observe_trajectory_hash: false,
        ..Config::default()
    }
}

fn options(workers: usize) -> Options {
    Options {
        seed: SEED,
        workers,
        ..Options::default()
    }
}

fn capture() -> Result<ReferenceGrid> {
    ReferenceGrid::capture(cell(&[0.; SIGMA.len()])?, settings(), STOP)
}

// Measure the write delay and final hold margin using all accepted endpoints.
fn specs(t: &[f64], wave: &[Vec<f64>]) -> [f64; 2] {
    assert_eq!(t.len(), wave.len());
    let last = wave.last().unwrap();
    assert!(wave[0][Q] > 1.1 && wave[0][QB] < 0.1);
    assert!(last[Q] < 0.1 && last[QB] > 1.1);
    let half = VDD / 2.;
    let rising = |node: usize| {
        let i = wave
            .windows(2)
            .position(|w| w[0][node] < half && w[1][node] >= half)
            .expect("missing write edge");
        let u = (half - wave[i][node]) / (wave[i + 1][node] - wave[i][node]);
        t[i] + u * (t[i + 1] - t[i])
    };
    let delay = rising(QB) - rising(WL);
    assert!(delay > 0.);
    [delay, last[QB] - last[Q]]
}

fn same_bits(actual: &[Vec<f64>], expected: &[Vec<f64>]) {
    assert_eq!(actual.len(), expected.len());
    for (i, (a, b)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.len(), b.len());
        for (j, (&v, &w)) in a.iter().zip(b).enumerate() {
            assert!(v.is_finite());
            assert_eq!(v.to_bits(), w.to_bits(), "step {i}, row {j}");
        }
    }
}

fn same_sample(grid: &ReferenceGrid, got: &Sample, expected: &Sample) {
    assert_eq!(got.sample_id, expected.sample_id);
    assert_eq!(got.bailout, expected.bailout);
    assert_eq!(got.chord_solves, expected.chord_solves);
    same_bits(&got.waveform, &expected.waveform);
    assert_eq!(
        specs(grid.times(), &got.waveform).map(f64::to_bits),
        specs(grid.times(), &expected.waveform).map(f64::to_bits),
    );
}

#[test]
fn d1_every_row_every_sample_under_permutation_and_regrouping() -> Result<()> {
    let grid = capture()?;
    let ids: Vec<_> = (0..64).collect();
    let mut shuffled = ids.clone();
    for i in (1..ids.len()).rev() {
        let j = philox(31, i as u64, 0)[0] as usize % (i + 1);
        shuffled.swap(i, j);
    }
    let baseline = grid.run(&ids, &SIGMA, options(1), cell)?;
    for (&id, sample) in ids.iter().zip(&baseline) {
        assert_eq!(id, sample.sample_id);
    }
    assert!(baseline.iter().any(|s| s.bailout.is_some()));
    assert!(baseline.iter().any(|s| s.bailout.is_none()));
    for workers in [1, 4, 8] {
        for order in [&ids, &shuffled] {
            let got = grid.run(order, &SIGMA, options(workers), cell)?;
            assert_eq!(got.len(), ids.len());
            for (&id, s) in order.iter().zip(got) {
                same_sample(&grid, &s, &baseline[id as usize]);
            }
        }
    }
    for width in [1, 7] {
        for group in shuffled.chunks(width) {
            let got = grid.run(group, &SIGMA, options(1), cell)?;
            assert_eq!(got.len(), group.len());
            for (&id, s) in group.iter().zip(got) {
                same_sample(&grid, &s, &baseline[id as usize]);
            }
        }
    }
    Ok(())
}

// Independently initialize and integrate to STOP. Use dense output only
// for observation, never to force the sample onto the nominal mesh.
fn independent(c: Circuit, config: Config, times: &[f64]) -> Result<Vec<Vec<f64>>> {
    let mut sim = Simulator::new(c, config, vec![], true)?;
    let mut wave = Vec::with_capacity(times.len());
    wave.push(sim.x.to_vec());
    let stop = *times.last().unwrap();
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        assert!(step.end > step.start);
        while wave.len() < times.len() && times[wave.len()] <= step.end {
            let u = (times[wave.len()] - step.start) / (step.end - step.start);
            wave.push(
                (0..step.last.len())
                    .map(|i| step.node_at(Node(i), u))
                    .collect(),
            );
        }
        sim.recycle_step(step);
    }
    sim.finish_transient()?;
    assert_eq!(wave.len(), times.len());
    Ok(wave)
}

fn check_accuracy(grid: &ReferenceGrid, samples: &[Sample], exact: &[Vec<Vec<f64>>], label: &str) {
    assert_eq!(samples.len(), exact.len());
    let (mut voltage, mut delay) = (0_f64, 0_f64);
    for (sample, reference) in samples.iter().zip(exact) {
        for (a, b) in sample.waveform.iter().zip(reference) {
            for i in 0..VOLTAGES {
                assert!(a[i].is_finite() && b[i].is_finite());
                voltage = voltage.max((a[i] - b[i]).abs());
            }
        }
        let got = specs(grid.times(), &sample.waveform);
        let want = specs(grid.times(), reference);
        delay = delay.max((got[0] / want[0] - 1.).abs());
    }
    eprintln!("{label} max voltage error {voltage:.6e} V, max relative delay error {delay:.6e}");
    assert!(voltage < 1e-4 && delay < 1e-3);
}

#[test]
fn sram_accuracy_bailouts_and_single_core_throughput() -> Result<()> {
    let ids: Vec<_> = (0..128).collect();
    let start = Instant::now();
    let grid = capture()?;
    let samples = grid.run(&ids, &SIGMA, options(1), cell)?;
    let batched = start.elapsed().as_secs_f64();
    let scalar_runs = |config: Config| {
        ids.iter()
            .map(|&id| {
                let p = perturbations(SEED, id, &SIGMA)?;
                independent(cell(&p)?, config.clone(), grid.times())
            })
            .collect::<Result<Vec<_>>>()
    };
    let start = Instant::now();
    let exact = scalar_runs(settings())?;
    let scalar = start.elapsed().as_secs_f64();
    let bailouts = samples.iter().filter(|s| s.bailout.is_some()).count();
    eprintln!(
        "6T SRAM seed={SEED:#x} 1T samples={} steps={} scalar={scalar:.9}s batched={batched:.9}s \
         speedup={:.3}x bailouts={bailouts} ({:.3}%)",
        ids.len(),
        grid.times().len() - 1,
        scalar / batched,
        100. * bailouts as f64 / ids.len() as f64
    );
    assert!(bailouts > 0 && bailouts < ids.len() / 10);
    for (sample, reference) in samples.iter().zip(&exact) {
        let id = sample.sample_id;
        if tail(&perturbations(SEED, id, &SIGMA)?) {
            assert_eq!(sample.bailout, Some(Bailout::IterationLimit), "tail {id}");
            same_bits(&sample.waveform, reference);
        } else {
            assert_eq!(sample.bailout, None, "ordinary corner {id}");
            assert!(sample.chord_solves >= 2 * (grid.times().len() - 1));
        }
    }
    check_accuracy(&grid, &samples, &exact, "scalar");
    // A second, untimed oracle checks time discretization error as well.
    let tight = scalar_runs(Config {
        max_step: settings().max_step / 2.,
        atol: 1e-6,
        rtol: 1e-6,
        ..settings()
    })?;
    check_accuracy(&grid, &samples, &tight, "half-step scalar");
    Ok(())
}

fn ramp(amplitude: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let input = b.node("drive");
    let out = b.node("out");
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![(0., 0.), (1e-9, amplitude)]),
    );
    b.resistor(input, out, 1e3);
    b.capacitor(out, GROUND, 1e-12);
    b.build()
}

#[test]
fn one_large_lte_replays_just_that_lane_on_its_own_mesh() -> Result<()> {
    let config = Config {
        initial_step: 1e-10,
        max_step: 1e-10,
        atol: 1e-6,
        rtol: 1e-5,
        ..Config::default()
    };
    let grid = ReferenceGrid::capture(ramp(1e-4)?, config.clone(), 1e-9)?;
    let ids = [0, 1, 2, 3, 4, 5, 6, 7];
    let quiet = grid.run(&[0], &[1.], options(1), |_| ramp(1e-4))?;
    assert_eq!(quiet[0].bailout, None);
    let loud = independent(ramp(1.)?, config, grid.times())?;
    for position in 0..LANE {
        let mut order = ids;
        order.swap(position, 2);
        // Only sample 2 has a draw below -1.5. G and C stay nominal, so
        // linear chord convergence cannot catch the excessive input slew.
        let results = grid.run(&order, &[1.], options(1), |p| {
            ramp(if p[0] < -1.5 { 1. } else { 1e-4 })
        })?;
        for (i, s) in results.iter().enumerate() {
            if i == position {
                assert_eq!(s.bailout, Some(Bailout::LocalError));
                same_bits(&s.waveform, &loud);
            } else {
                assert_eq!(s.bailout, None);
                assert_eq!(s.chord_solves, quiet[0].chord_solves);
                same_bits(&s.waveform, &quiet[0].waveform);
            }
        }
    }
    Ok(())
}

#[test]
fn rejects_bad_inputs_and_unsolvable_operating_points() -> Result<()> {
    let grid = ReferenceGrid::capture(ramp(1.)?, Config::default(), 1e-10)?;
    let run = |opt| grid.run(&[0], &[1.], opt, |_| ramp(1.));
    for v in [f64::NAN, f64::INFINITY, -1., 0.] {
        assert!(run(Options {
            chord_tol: v,
            ..options(1)
        })
        .is_err());
        for (atol, rtol) in [(v, 1e-4), (1e-6, v)] {
            let config = Config {
                atol,
                rtol,
                ..Config::default()
            };
            assert!(ReferenceGrid::capture(ramp(1.)?, config, 1e-10).is_err());
        }
    }
    assert!(run(options(0)).is_err());
    assert!(run(Options {
        max_chord_iters: 0,
        ..options(1)
    })
    .is_err());
    assert!(grid
        .run(&[0], &[f64::NAN], options(1), |_| ramp(1.))
        .is_err());
    assert!(grid
        .run(&[0], &[1.], options(1), |_| ramp(f64::NAN))
        .is_err());
    assert!(grid.run(&[0], &SIGMA, options(1), cell).is_err());
    let mut b = CircuitBuilder::new();
    let n = b.node("conflict");
    b.voltage(n, GROUND, Source::Dc(1.));
    b.voltage(n, GROUND, Source::Dc(0.));
    assert!(ReferenceGrid::capture(b.build()?, Config::default(), 1e-10).is_err());
    Ok(())
}

#[test]
fn driven_plate_preserves_charge_at_slope_changes() -> Result<()> {
    let plate = |c| {
        let mut b = CircuitBuilder::new();
        let v = b.node("plate");
        b.voltage(
            v,
            GROUND,
            Source::Pwl(vec![(0., 0.), (1e-9, 1.), (2e-9, 1.), (3e-9, 0.)]),
        );
        b.capacitor(v, GROUND, c);
        b.build()
    };
    let cfg = Config {
        initial_step: 1e-10,
        max_step: 1e-10,
        ..Config::default()
    };
    let grid = ReferenceGrid::capture(plate(1e-12)?, cfg.clone(), 3e-9)?;
    let cap = 1.05e-12;
    let samples = grid.run(&[u64::MAX; 3], &[], options(1), |_| plate(cap))?;
    let exact = independent(plate(cap)?, cfg, grid.times())?;
    for s in samples {
        assert_eq!(s.sample_id, u64::MAX);
        assert_eq!(s.bailout, None);
        for (x, y) in s.waveform.iter().zip(&exact) {
            assert!((x[0] - y[0]).abs() < 1e-9 && (x[1] - y[1]).abs() < 1e-9);
        }
    }
    Ok(())
}
