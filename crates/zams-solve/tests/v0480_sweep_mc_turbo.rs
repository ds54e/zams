//! Run the same file at 8f8bfa2fa9c6 and HEAD with
//! `cargo test --release --offline --locked -p zams-solve --test v0480_sweep_mc_turbo -- --ignored --nocapture --test-threads=1`.
//! Save the release run's stderr. Set SWEEP_BASELINE_LOG to that file on
//! the optimized run to check the digests and print paired speedups.
//! Alternate executable order across repeats to control for drift.
//! The reference traits supply the missing batch methods on the release.

use std::time::Instant;
use zams_solve::{
    high_sigma::{Estimate, Moments, Proposal},
    linear::Backend,
    BranchPool, Circuit, CircuitBuilder, Complex64, Config, DcSweep, Result, Simulator, Source,
    GROUND,
};

type Bits = Vec<u64>;

fn ladder(taps: usize, diode: bool) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let mut node = b.node("rail");
    b.named_voltage("vdd", node, GROUND, Source::Dc(1.), Complex64::new(1., 0.))?;
    for i in 0..taps {
        let next = b.node(&format!("tap{i}"));
        b.resistor(node, next, 20. + (i % 7) as f64);
        b.capacitor(next, GROUND, 40e-15);
        b.resistor(next, GROUND, 2e6);
        node = next;
    }
    if diode {
        b.diode(node, GROUND, 1e-14, 0.026);
    }
    b.named_current("load", node, GROUND, Source::Dc(80e-6), Default::default())?;
    b.current(
        node,
        GROUND,
        Source::Pwl(vec![(0., 0.), (100e-12, 0.), (300e-12, 60e-6)]),
    );
    b.build()
}

fn dc(workers: usize, n: usize) -> Result<Bits> {
    let c = ladder(64, false)?;
    c.set_osdi_workers(workers);
    let sweep = DcSweep {
        source: "vdd".into(),
        start: 0.,
        stop: 1.25,
        step: 1.25 / (n - 1) as f64,
    };
    let points = c.dc_sweep(&sweep, &Backend::Auto)?;
    assert_eq!(points.len(), n);
    let mut bits = Vec::new();
    for p in points {
        bits.push(p.value.to_bits());
        bits.extend(p.x.into_iter().map(f64::to_bits));
    }
    Ok(bits)
}

fn draws(workers: usize, n: usize, diode: bool) -> Result<Bits> {
    let c = ladder(48, diode)?;
    let rng = Proposal::new(0x480, 1);
    let values: Vec<_> = (0..n)
        .map(|i| 0.8 + 0.06 * rng.sample(i as u64).0[0])
        .collect();
    let rows = BranchPool::dc_draws(&c, "vdd", &values, workers, &Backend::Auto)?;
    Ok(rows.into_iter().flatten().map(f64::to_bits).collect())
}

// Cold, independent forks on the release. Inherent methods take precedence
// on newer builds. The regression also checks the explicit reference path.
trait ReleaseCorners {
    fn map_source_sweep(
        &self,
        names: [&str; 2],
        rows: &[[f64; 2]],
        workers: usize,
        evaluate: impl Fn(&Circuit, usize) -> Result<Bits> + Sync,
    ) -> Result<Vec<Bits>>;
}

impl ReleaseCorners for Circuit {
    fn map_source_sweep(
        &self,
        names: [&str; 2],
        rows: &[[f64; 2]],
        workers: usize,
        evaluate: impl Fn(&Circuit, usize) -> Result<Bits> + Sync,
    ) -> Result<Vec<Bits>> {
        BranchPool::map_sweep(
            rows.len(),
            workers,
            || Ok(()),
            |_, i| {
                let [a, b] = rows[i];
                let c = self.sweep_worker(&[(names[0], a), (names[1], b)], &[])?;
                c.set_osdi_workers(1);
                evaluate(&c, i)
            },
        )
    }
}

fn corners(workers: usize, n: usize, tran: bool, reference: bool) -> Result<Bits> {
    let root = ladder(32, false)?;
    let names = ["vdd", "load"];
    let inputs: Vec<_> = (0..n)
        .map(|i| {
            [
                0.85 + (i % 32) as f64 * 0.01,
                50e-6 + (i / 32) as f64 * 1e-6,
            ]
        })
        .collect();
    let evaluate = |c: &Circuit, i: usize| {
        let [v, load] = inputs[i];
        let mut bits = vec![v.to_bits(), load.to_bits()];
        if tran {
            let config = Config {
                max_step: 50e-12,
                initial_step: 25e-12,
                osdi_workers: 1,
                ..Config::default()
            };
            let mut s = Simulator::new(c.clone(), config, vec![], true)?;
            bits.extend(s.x.iter().map(|x| x.to_bits()));
            while s.time < 500e-12 {
                let (step, _) = s.step(500e-12)?;
                bits.push(s.time.to_bits());
                bits.extend(s.x.iter().map(|x| x.to_bits()));
                s.recycle_step(step);
            }
            s.finish_transient()?;
        } else {
            let f = [1e4, 1e6, 1e8, 1e9, 1e10];
            for point in c.map_ac_frequencies(&f, None, 1, &Backend::Auto, |p| p)? {
                bits.push(point.frequency_hz.to_bits());
                bits.extend(
                    point
                        .x
                        .iter()
                        .flat_map(|x| [x.re.to_bits(), x.im.to_bits()]),
                );
            }
        }
        Ok(bits)
    };
    let rows = if reference {
        ReleaseCorners::map_source_sweep(&root, names, &inputs, workers, evaluate)?
    } else {
        root.map_source_sweep(names, &inputs, workers, evaluate)?
    };
    Ok(rows.into_iter().flatten().collect())
}

fn offset(x: &[f64]) -> f64 {
    0.5 * (x[0] - x[1] + x[2] - x[3])
}

fn proposal() -> Proposal {
    let mut p = Proposal::new(0x480, 4);
    for sign in [1., -1.] {
        p.pilot(
            |x| Some(sign * offset(x) - 6.),
            |_| Some(vec![0.5 * sign, -0.5 * sign, 0.5 * sign, -0.5 * sign]),
        );
    }
    assert_eq!(p.veto, None);
    p
}

trait ReleaseSampling {
    fn estimate_with_workers(
        &self,
        samples: usize,
        workers: usize,
        init: impl Fn() -> Result<()> + Sync,
        failed: impl Fn(&mut (), u64, &[f64]) -> Option<bool> + Sync,
    ) -> Result<Estimate>;
}

impl ReleaseSampling for Proposal {
    fn estimate_with_workers(
        &self,
        samples: usize,
        workers: usize,
        init: impl Fn() -> Result<()> + Sync,
        failed: impl Fn(&mut (), u64, &[f64]) -> Option<bool> + Sync,
    ) -> Result<Estimate> {
        let rows = BranchPool::map_sweep(samples, workers, init, |lane, i| {
            let (x, w) = self.sample(i as u64);
            Ok((w, failed(lane, i as u64, &x)))
        })?;
        let mut moments = Moments::default();
        for (weight, event) in rows {
            moments.record(weight, event);
        }
        Ok(moments.estimate(self.veto))
    }
}

fn sigma(workers: usize, n: usize) -> Result<Bits> {
    let p = proposal();
    let e = p.estimate_with_workers(n, workers, || Ok(()), |_, _, x| Some(offset(x).abs() > 6.))?;
    assert_eq!(e.reason, None);
    let [lo, hi] = e.ci.unwrap();
    Ok([e.p, e.upper_bound, e.ess, lo, hi, e.beta_width.unwrap()]
        .map(f64::to_bits)
        .to_vec())
}

fn digest(bits: &[u64]) -> u64 {
    bits.iter().fold(zams_solve::FNV_OFFSET, |hash, x| {
        zams_solve::fnv1a(hash, &x.to_le_bytes())
    })
}

// Small regression grids and larger timing grids use the same solvers.
type Case = (&'static str, usize, usize, fn(usize, usize) -> Result<Bits>);
const CASES: &[Case] = &[
    ("dc", 257, 32769, dc),
    ("mc", 64, 16384, |w, n| draws(w, n, false)),
    ("diode", 16, 2048, |w, n| draws(w, n, true)),
    ("ac", 16, 4096, |w, n| corners(w, n, false, false)),
    ("tran", 16, 1024, |w, n| corners(w, n, true, false)),
    ("sigma", 8192, 1_048_576, sigma),
];

#[test]
fn sweep_mc_determinism() -> Result<()> {
    for &(name, n, _, run) in CASES {
        let expected = run(1, n)?;
        #[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
        {
            // Ordered binary64 words. Relative to 8f8bfa2fa9c6 the shared
            // Shockley exponentials change diode, adaptive powers change tran,
            // and Box-Muller rounding changes sigma's effective sample size.
            let golden = match name {
                "dc" => 0x842c8dec6cd6bb2a,
                "mc" => 0x397a688a1f0d7645,
                "diode" => 0x9000716563756e5e,
                "ac" => 0x5eab1722644ac247,
                "tran" => 0x42722308ceed1aac,
                "sigma" => 0x8cfd8903010073e1,
                _ => unreachable!(),
            };
            assert_eq!(digest(&expected), golden, "{name} vs release");
        }
        if matches!(name, "ac" | "tran") {
            assert_eq!(expected, corners(1, n, name == "tran", true)?);
        }
        for workers in [4, 8] {
            assert_eq!(expected, run(workers, n)?, "{name} {workers}T");
        }
    }
    let p = proposal();
    let event = |_: &mut (), i: u64, x: &[f64]| {
        assert!(p
            .sample(i)
            .0
            .iter()
            .zip(x)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        (!i.is_multiple_of(37)).then(|| offset(x).abs() > 6.)
    };
    let reference = ReleaseSampling::estimate_with_workers(&p, 2053, 1, || Ok(()), event)?;
    for workers in [1, 4, 8] {
        let e = p.estimate_with_workers(2053, workers, || Ok(()), event)?;
        assert_eq!(e.reason, reference.reason);
        assert_eq!(e.p.to_bits(), reference.p.to_bits());
        assert_eq!(e.upper_bound.to_bits(), reference.upper_bound.to_bits());
        assert_eq!(e.ess.to_bits(), reference.ess.to_bits());
        assert_eq!(
            e.ci.unwrap().map(f64::to_bits),
            reference.ci.unwrap().map(f64::to_bits)
        );
        assert_eq!(
            e.beta_width.map(f64::to_bits),
            reference.beta_width.map(f64::to_bits)
        );
    }
    Ok(())
}

#[test]
#[ignore]
fn paired_release() -> Result<()> {
    let baseline = std::env::var_os("SWEEP_BASELINE_LOG")
        .map(|path| std::fs::read_to_string(path).expect("read baseline benchmark stderr"));
    for &(name, _, n, run) in CASES {
        let mut serial = None;
        for workers in [1, 8] {
            let start = Instant::now();
            let bits = run(workers, n)?;
            let wall = start.elapsed().as_nanos();
            let key = format!("{name} {workers}T {n} wall_ns=");
            let hash = format!("{:016x}", digest(&bits));
            eprintln!("{key}{wall} bits={hash}");
            if let Some(log) = &baseline {
                let entry = log
                    .lines()
                    .find_map(|line| line.split_once(&key))
                    .unwrap_or_else(|| panic!("missing baseline for {key}"))
                    .1;
                let (ns, expected) = entry.split_once(" bits=").unwrap();
                assert_eq!(hash, expected, "{key}vs release");
                let ratio = ns.parse::<u128>().unwrap() as f64 / wall as f64;
                eprintln!("{name} {workers}T baseline_ns={ns} speedup={ratio:.4}x");
            }
            if let Some(reference) = serial.take() {
                assert_eq!(bits, reference, "{name} 8T vs 1T");
            } else {
                serial = Some(bits);
            }
        }
    }
    Ok(())
}
