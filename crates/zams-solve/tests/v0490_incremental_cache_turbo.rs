//! Prefix continuation and multi-cut disk cache regression.
//!
//! Build this test with `cargo test --offline --locked --release -p zams-solve
//! --test v0490_incremental_cache_turbo --no-run` against 106c1645 first.
//! Copy the resulting executable aside and set PREFIX_CACHE_BASELINE to its
//! path. On the candidate run
//! `flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve
//! --test v0490_incremental_cache_turbo -- --ignored --nocapture`.
use std::{
    fs,
    hint::black_box,
    path::{Path, PathBuf},
    process::Command,
    sync::atomic::{AtomicU64, Ordering},
    time::Instant,
};
use zams_solve::{
    incremental_cache::{verify_cold_equivalence, PrefixCacheKey, PrefixCacheStore, PrefixInputs},
    linear::Backend,
    parse_netlist, CircuitBuilder, Config, CurrentProbe, ErrPreset, ReducedPreset, Result,
    Simulator, Source, GROUND,
};

struct CacheDir(PathBuf);

impl CacheDir {
    fn new() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "zams-prefix-turbo-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for CacheDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const H: f64 = 1. / (1 << 30) as f64;
const CUTS: usize = 128;

fn time(i: usize) -> f64 {
    i as f64 * H
}

// The supply drives independent loads. Edits replace the suffix starting
// after the named knot, so even the exact start of the first ramp can hit.
fn sweep(workers: usize, loads: usize, edit: usize, resistance: f64) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let knots = (0..=CUTS + 1)
        .map(|i| {
            (
                time(i),
                if i > edit {
                    0.1875
                } else {
                    (i % 8) as f64 / 8.
                },
            )
        })
        .collect();
    b.voltage(input, GROUND, Source::Pwl(knots));
    let out = b.node("out");
    b.resistor(input, out, resistance);
    b.capacitor(out, GROUND, 2e-12);
    for i in 0..loads {
        let load = b.node(&format!("load{i}"));
        b.resistor(out, load, 1500. + i as f64);
        b.capacitor(load, GROUND, 1e-12);
    }
    let config = Config {
        osdi_workers: workers,
        backend: Backend::Schur {
            border: vec![out.0],
            num_workers: workers,
        },
        initial_step: H,
        max_step: H,
        adaptive: false,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    sim.current_probes
        .push(CurrentProbe::new(input, out, resistance.recip()));
    Ok(sim)
}

fn check_state(reference: &Simulator, actual: &Simulator) -> Result<()> {
    verify_cold_equivalence(reference, actual)?;
    let probe = |sim: &Simulator| {
        assert_eq!(sim.current_probes.len(), 1);
        let p = &sim.current_probes[0];
        [p.conductance, p.charge, p.min_n].map(f64::to_bits)
    };
    assert_eq!(probe(reference), probe(actual));
    Ok(())
}

#[test]
fn prefix_reuse_eviction_invalidation_and_determinism() -> Result<()> {
    let dir = CacheDir::new();
    let store = PrefixCacheStore::new(&dir.0, 3)?;
    let inputs = PrefixInputs {
        extra: b"v(out)",
        ..Default::default()
    };
    let cut = time(24);
    let mut reference = None;
    for workers in [1, 4, 8] {
        let fresh = || sweep(workers, 16, 24, 1000.);
        // Worker budgets have separate keys but must give identical outputs.
        assert!(!store.resume(&mut fresh()?, cut, &inputs)?);
        let mut original = sweep(workers, 16, CUTS, 1000.)?;
        let mut keys = Vec::new();
        for i in [8, 16, 24] {
            original.advance(time(i))?;
            keys.push(store.save(&original, &inputs)?);
        }
        let peer = PrefixCacheStore::new(&dir.0, 3)?;
        assert!(peer.get(&keys[0]).is_some());
        original.advance(time(32))?;
        let latest = store.save(&original, &inputs)?;
        assert!(peer.get(&keys[1]).is_none());
        assert!(peer.get(&keys[0]).is_some());
        let mut warm = fresh()?;
        assert!(!peer.resume(&mut warm, time(16), &inputs)?);
        assert!(!peer.resume(&mut warm, time(32), &inputs)?);
        assert!(peer.resume(&mut warm, cut, &inputs)?);
        let mut cold = fresh()?;
        cold.advance(cut)?;
        check_state(&cold, &warm)?;
        for i in 25..=32 {
            warm.advance(time(i))?;
            cold.advance(time(i))?;
            check_state(&cold, &warm)?;
        }
        assert_ne!(original.trajectory_hash, warm.trajectory_hash);
        if let Some(one) = &reference {
            check_state(one, &warm)?;
        }
        cold.current_probes[0].charge = cold.current_probes[0].charge.next_up();
        assert!(verify_cold_equivalence(&cold, &warm).is_err());
        reference = Some(warm);

        let miss = |sim: &mut Simulator, variant: &PrefixInputs<'_>| -> Result<()> {
            let before = sim.trajectory_hash;
            assert_ne!(PrefixCacheKey::compute(sim, cut, variant)?, keys[2]);
            assert!(!store.resume(sim, cut, variant)?);
            assert_eq!(sim.time.to_bits(), 0);
            assert_eq!(sim.trajectory_hash, before);
            Ok(())
        };
        let mut candidate = fresh()?;
        assert_eq!(PrefixCacheKey::compute(&candidate, cut, &inputs)?, keys[2]);
        for variant in [
            PrefixInputs {
                temperature: inputs.temperature.next_up(),
                ..inputs.clone()
            },
            PrefixInputs {
                tnom: inputs.tnom.next_down(),
                ..inputs.clone()
            },
            PrefixInputs {
                extra: b"v(in)",
                ..inputs.clone()
            },
            PrefixInputs {
                digital_events: &[(cut, b"event")],
                ..inputs.clone()
            },
        ] {
            miss(&mut candidate, &variant)?;
        }
        let mut changed = sweep(workers, 16, 24, 1000_f64.next_up())?;
        changed.current_probes[0] = candidate.current_probes[0].clone();
        miss(&mut changed, &inputs)?;
        let config = candidate.config.clone();
        candidate.config.rtol = config.rtol.next_up();
        miss(&mut candidate, &inputs)?;
        candidate.config = config.clone();
        candidate.config.errpreset = ErrPreset::Conservative;
        miss(&mut candidate, &inputs)?;
        candidate.config = config.clone();
        candidate.config.noise_stop = Some(time(32));
        miss(&mut candidate, &inputs)?;
        candidate.config = config;
        candidate
            .circuit
            .set_reduced_preset(Some(ReducedPreset::Ax));
        miss(&mut candidate, &inputs)?;
        candidate.circuit.set_reduced_preset(None);
        let probe = candidate.current_probes[0].clone();
        candidate.current_probes[0].conductance = probe.conductance.next_up();
        miss(&mut candidate, &inputs)?;
        candidate.current_probes[0] = probe;
        candidate.current_probes[0].n = GROUND;
        miss(&mut candidate, &inputs)?;
        candidate.current_probes.clear();
        miss(&mut candidate, &inputs)?;
        let mut watched = fresh()?;
        assert!(watched.circuit.probe_node("load3").is_some());
        miss(&mut watched, &inputs)?;

        // A bad file must never install state, even immediately after a hit.
        let path = store.entry_path(&latest);
        let mut bytes = fs::read(&path).unwrap();
        let mut dest = sweep(workers, 16, CUTS, 1000.)?;
        assert!(store.resume(&mut dest, time(32), &inputs)?);
        let mid = bytes.len() / 2;
        bytes[mid] ^= 1;
        fs::write(&path, bytes).unwrap();
        assert!(!peer.resume(&mut dest, time(32), &inputs)?);
        check_state(&original, &dest)?;
        assert_eq!(store.save(&original, &inputs)?, latest);
        assert!(peer.get(&latest).is_some());
        assert!(store.get(&keys[2]).is_some());
        let writer = PrefixCacheStore::new(&dir.0, 3)?;
        #[cfg(unix)]
        let stamp = dir.0.metadata().unwrap().modified().unwrap();
        let reduced = PrefixCacheStore::new(&dir.0, 1)?;
        assert!(reduced.entry_path(&keys[2]).is_file());
        assert!(!reduced.entry_path(&latest).exists());
        assert!(!reduced.entry_path(&keys[0]).exists());
        // Simulate two directory changes in one filesystem timestamp tick.
        // Reading the survivor through get would advance the lock clock.
        #[cfg(unix)]
        fs::File::open(&dir.0).unwrap().set_modified(stamp).unwrap();
        assert_eq!(writer.save(&original, &inputs)?, latest);
        assert!(writer.get(&keys[2]).is_some() && writer.get(&latest).is_some());
    }

    let model = |noise, itl1| -> Result<_> {
        let c = parse_netlist(&format!(
            ".options itl1={itl1}\nV1 in 0 1\nR1 in 0 rmod\n.model rmod R(res=1k isnoisy={noise})"
        ))?;
        Simulator::new(c, Config::default(), vec![], true)
    };
    let nominal = model(1, 100)?;
    store.save(&nominal, &inputs)?;
    for mut changed in [model(0, 100)?, model(1, 101)?] {
        assert!(!store.resume(&mut changed, 0., &inputs)?);
    }
    Ok(())
}

const CASES: [(&str, usize); 7] = [
    ("key", 1024),
    ("get", 512),
    ("resume", 256),
    ("17-cut search", 64),
    ("misaddressed get", 256),
    ("save + eviction", 48),
    ("16K-knot PWL key", 512),
];

fn measure() -> Result<([u128; CASES.len()], u64)> {
    let dir = CacheDir::new();
    let store = PrefixCacheStore::new(&dir.0, CUTS)?;
    let inputs = PrefixInputs::default();
    let mut original = sweep(1, 128, CUTS, 1000.)?;
    let mut keys = Vec::new();
    let mut trajectories = Vec::new();
    for i in 1..=CUTS {
        original.advance(time(i))?;
        keys.push(store.save(&original, &inputs)?);
        trajectories.push(original.trajectory_hash);
    }
    let mut target = sweep(1, 128, CUTS, 1000.)?;
    assert!(store.resume(&mut target, time(CUTS), &inputs)?);
    verify_cold_equivalence(&original, &target)?;
    let mut edited = sweep(1, 128, CUTS - 16, 1000.)?;
    let mut elapsed = [0; CASES.len()];
    let index = |i| (i * 73) % CUTS;
    let start = Instant::now();
    for i in 0..CASES[0].1 {
        let j = index(i);
        let key = PrefixCacheKey::compute(black_box(&target), time(j + 1), &inputs)?;
        assert_eq!(key, keys[j]);
    }
    elapsed[0] = start.elapsed().as_nanos();
    let start = Instant::now();
    for i in 0..CASES[1].1 {
        let j = index(i);
        let entry = store.get(&keys[j]).unwrap();
        assert_eq!(entry.golden_output_hash, trajectories[j]);
        black_box(entry);
    }
    elapsed[1] = start.elapsed().as_nanos();
    let start = Instant::now();
    for i in 0..CASES[2].1 {
        let j = index(i);
        assert!(store.resume(&mut target, time(j + 1), &inputs)?);
        assert_eq!(target.trajectory_hash, trajectories[j]);
    }
    elapsed[2] = start.elapsed().as_nanos();
    let start = Instant::now();
    for _ in 0..CASES[3].1 {
        let mut hit = None;
        for j in (CUTS - 16..=CUTS).rev() {
            if store.resume(&mut edited, time(j), &inputs)? {
                hit = Some(j);
                break;
            }
        }
        assert_eq!(hit, Some(CUTS - 16));
        assert_eq!(edited.trajectory_hash, trajectories[CUTS - 17]);
    }
    elapsed[3] = start.elapsed().as_nanos();
    let path = store.entry_path(&keys[0]);
    fs::copy(store.entry_path(&keys[1]), &path).unwrap();
    let start = Instant::now();
    for _ in 0..CASES[4].1 {
        assert!(store.get(&keys[0]).is_none());
    }
    elapsed[4] = start.elapsed().as_nanos();
    let start = Instant::now();
    for i in 0..CASES[5].1 {
        let variant = PrefixInputs {
            extra: &i.to_le_bytes(),
            ..inputs.clone()
        };
        black_box(store.save(&original, &variant)?);
    }
    elapsed[5] = start.elapsed().as_nanos();

    // Visit 128 different interior cuts in a long source in permuted order.
    // A cold pass builds the reference keys outside the timed interval.
    let mut b = CircuitBuilder::new();
    let pin = b.node("pin");
    let knots = (0..16_384)
        .map(|i| (time(i), (i % 8) as f64 / 8.))
        .collect();
    b.voltage(pin, GROUND, Source::Pwl(knots));
    let long = Simulator::new(b.build()?, Config::default(), vec![], true)?;
    let key = |i| PrefixCacheKey::compute(&long, time(127 * (i + 1)), &inputs);
    let expected = (0..CUTS).map(key).collect::<Result<Vec<_>>>()?;
    let start = Instant::now();
    for i in 0..CASES[6].1 {
        let j = index(i);
        assert_eq!(key(j)?, expected[j]);
    }
    elapsed[6] = start.elapsed().as_nanos();
    Ok((elapsed, original.trajectory_hash))
}

fn sample(binary: &Path) -> Vec<u128> {
    let output = Command::new(binary)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .env("PREFIX_CACHE_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8(output.stdout).unwrap();
    stdout
        .split_once("PREFIX_SAMPLE ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect()
}

#[test]
#[ignore = "paired release timings under flock -x /tmp/zams-bench.lock"]
fn paired_release() -> Result<()> {
    if std::env::var_os("PREFIX_CACHE_SAMPLE").is_some() {
        let (times, digest) = measure()?;
        print!("PREFIX_SAMPLE {digest}");
        for ns in times {
            print!(" {ns}");
        }
        println!();
        return Ok(());
    }
    let Some(baseline) = std::env::var_os("PREFIX_CACHE_BASELINE") else {
        let (times, digest) = measure()?;
        println!("single build {digest:016x} (set PREFIX_CACHE_BASELINE to pair)");
        for ((name, n), ns) in CASES.into_iter().zip(times) {
            println!("{name}: {n} calls {ns} ns");
        }
        return Ok(());
    };
    let current = std::env::current_exe().unwrap();
    let mut pairs = vec![Vec::new(); CASES.len()];
    for i in 0..7 {
        let (before, after) = if i % 2 == 0 {
            (sample(baseline.as_ref()), sample(&current))
        } else {
            let after = sample(&current);
            (sample(baseline.as_ref()), after)
        };
        assert_eq!(before.len(), CASES.len() + 1, "baseline benchmark version");
        assert_eq!(after.len(), before.len());
        assert_eq!(before[0], after[0]);
        for (k, times) in pairs.iter_mut().enumerate() {
            let (x, y) = (before[k + 1], after[k + 1]);
            times.push((x, y, x as f64 / y as f64));
        }
    }
    for ((name, n), mut times) in CASES.into_iter().zip(pairs) {
        times.sort_by(|x, y| x.2.total_cmp(&y.2));
        let (x, y, speedup) = times[times.len() / 2];
        println!("{name} median of 7 pairs, {n} calls {x} -> {y} ns, {:.1} -> {:.1} ns/op, {speedup:.3}×",
            x as f64 / n as f64, y as f64 / n as f64);
    }
    Ok(())
}
