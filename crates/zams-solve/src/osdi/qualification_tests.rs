use super::mock_fixture::mock_mos;
use super::*;

fn qualification_evals(arena: &mut OsdiArena) -> Result<u64> {
    let entry = arena.snapshot();
    arena
        .eval(&vec![0.; arena.active_nodes()], 0., abi::ANALYSIS_DC)
        .map_err(native_error)?;
    let callbacks = arena.snapshot().epoch() - 1;
    arena.restore(&entry).map_err(native_error)?;
    Ok(callbacks)
}

#[test]
fn sweep_and_worker_share_certificates_and_witness_each_arena() -> Result<()> {
    let mut deck = crate::parse_spice_str(
        "mismatch sweep\n.model dut mos4\nM1 d g 0 0 dut delvto=0.01\nM2 d g 0 0 dut delvto=0.02",
        None,
    )?;
    deck.libraries.push(mock_mos().into());
    let mut cache = DeckModelCache::default();
    let mut first = unsafe { deck.circuit_builder_cached(&mut cache)? };
    assert!(qualification_evals(&mut first.arenas[0])? > 1);
    assert!(qualification_evals(&mut first.arenas[1])? > 1);
    let mut next = unsafe { deck.circuit_builder_cached(&mut cache)? };
    assert_eq!(next.arenas.len(), first.arenas.len());
    for (cached, full) in next.arenas.iter_mut().zip(&first.arenas) {
        assert_eq!(qualification_evals(cached)?, 1);
        assert_eq!(cached.purity_report(), full.purity_report());
    }
    let circuit = next.build()?;
    let worker = circuit.worker_clone_with_recipe(&[(0, "delvto", 0.03)])?;
    let workspace = worker.workspace.lock().unwrap();
    let mut pool = workspace.native.as_ref().unwrap().pool.lock().unwrap();
    assert!(qualification_evals(&mut pool.devices[0])? > 1);
    assert_eq!(qualification_evals(&mut pool.devices[1])?, 1);
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi PSP103 library and archived 1,000-MOS deck"]
fn psp103_pelgrom_build_speedup() -> Result<()> {
    let path = crate::osdi_dir::osdi_dir().join("oracle/decks/psp103_1kmos_chain.sp");
    let deck = crate::parse_spice_str(&crate::archived_deck::read_deck(&path), path.parent())?;
    let nominal = unsafe { deck.build_circuit()? };
    assert_eq!(nominal.core.recipes.len(), 1000);
    // Compare both polarities with full K5 at both ends of the audited
    // threshold range. Larger offsets still require individual qualification.
    for (base, _) in nominal.core.recipes.iter().take(2) {
        for offset in [-0.05, 0.05, 0.051] {
            let mut recipe = base.clone();
            let (_, v) = recipe
                .instance
                .iter_mut()
                .find(|(name, _)| name.eq_ignore_ascii_case("delvto"))
                .unwrap();
            *v = offset;
            let mut cached = recipe.build()?;
            assert_eq!(qualification_evals(&mut cached)? == 1, offset <= 0.05);
            recipe.certificates = Default::default();
            let full = recipe.build()?;
            assert!(cached.purity_report().max_col_sum.is_finite());
            assert_eq!(cached.purity_report(), full.purity_report());
        }
    }
    measure_pelgrom_builds(nominal, |round| round + 1, 1)
}

#[test]
fn pelgrom_certificate_build_speedup() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    unsafe { builder.load_osdi_library(mock_mos())? };
    let gate = builder.node("g");
    for i in 0..1024 {
        let drain = builder.node(&format!("d{}", i / 8));
        builder.add_osdi_instance("mos4", &[], &[], &[], &[drain, gate, GROUND, GROUND], 27.)?;
    }
    // The exact-card build lasts only a few milliseconds. Time a batch of
    // fresh workers over a comparable interval to one fully qualified build.
    measure_pelgrom_builds(builder.build()?, |_| 0, 15)
}

// Building a worker is single-threaded. On a busy runner one scheduling
// delay can exceed the entire cached build, even for the median sample.
#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
fn build_clock() -> Duration {
    const CLOCK_THREAD_CPUTIME_ID: i32 = 3;
    #[repr(C)]
    struct Timespec {
        sec: i64,
        nsec: i64,
    }
    unsafe extern "C" {
        fn clock_gettime(clock: i32, time: *mut Timespec) -> i32;
    }
    let mut time = Timespec { sec: 0, nsec: 0 };
    // SAFETY: time is writable and matches the 64-bit Linux timespec ABI.
    let rc = unsafe { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut time) };
    assert_eq!(rc, 0, "clock_gettime: {}", std::io::Error::last_os_error());
    Duration::new(time.sec as u64, time.nsec as u32)
}

// Wait for concurrent tests to finish. Each one keeps a thread alive, so only
// this test and the harness remain at the end. The wait is bounded.
fn wait_for_sibling_tests() {
    #[cfg(target_os = "linux")]
    for _ in 0..1200 {
        if std::fs::read_dir("/proc/self/task").unwrap().count() <= 2 {
            return;
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    #[cfg(not(target_os = "linux"))]
    std::thread::sleep(Duration::from_secs(10));
}

fn measure_pelgrom_builds(
    nominal: Circuit,
    draw: impl Fn(u64) -> u64,
    cached_builds: u32,
) -> Result<()> {
    #[cfg(not(all(target_os = "linux", target_pointer_width = "64")))]
    let build_clock = {
        let epoch = std::time::Instant::now();
        move || epoch.elapsed()
    };
    let count = nominal.core.recipes.len();
    let specs: Vec<_> = (0..count)
        .map(|instance| PelgromParameter {
            instance,
            parameter: "delvto",
            coefficient: 1e-9,
        })
        .collect();
    // Seed draw zero. The pinned PSP benchmark times five unseen draws.
    // The arbitrary native fixture only qualifies for exact-card reuse.
    PelgromMismatch::new(&nominal, &specs)?.worker(2718, 0)?;
    let measure = |cached: bool, trial| -> Result<Duration> {
        let mut template = nominal.clone();
        if !cached {
            // Private empty cache per device forces a full qualification
            // on every draw. Library, model and topology sharing are identical.
            let core = Arc::make_mut(&mut template.core);
            for (recipe, _) in Arc::make_mut(&mut core.recipes) {
                recipe.certificates = Default::default();
            }
        }
        let plan = PelgromMismatch::new(&template, &specs)?;
        let builds = if cached { cached_builds } else { 1 };
        // Take the median within each batch and across all five paired trials.
        let mut elapsed = Vec::with_capacity(builds as usize);
        for _ in 0..builds {
            let start = build_clock();
            let worker = plan.worker(2718, draw(trial))?;
            elapsed.push(build_clock() - start);
            std::hint::black_box(worker);
        }
        elapsed.sort_unstable();
        Ok(elapsed[elapsed.len() / 2])
    };
    // Cache and memory contention inflates even thread CPU time, mostly for the
    // cached build. Repeat a missed round up to twice, after concurrent tests
    // finish. Compare the fastest median of each side, so a slowed full build
    // cannot raise the ratio.
    let (mut best_full, mut best_cached) = (Duration::MAX, Duration::MAX);
    let mut speedup = 0.;
    for round in 1..=3 {
        let (mut full, mut cached) = (Vec::new(), Vec::new());
        for trial in 0..5 {
            if trial % 2 == 0 {
                cached.push(measure(true, trial)?);
                full.push(measure(false, trial)?);
            } else {
                full.push(measure(false, trial)?);
                cached.push(measure(true, trial)?);
            }
        }
        full.sort();
        cached.sort();
        best_full = best_full.min(full[2]);
        best_cached = best_cached.min(cached[2]);
        speedup = best_full.as_secs_f64() / best_cached.as_secs_f64();
        println!(
            "{count}-device Pelgrom worker build medians (draws {first}..={last}, round {round}): full {:?}, cached {:?}, best {speedup:.1}x",
            full[2], cached[2], first=draw(0), last=draw(4)
        );
        if speedup >= 15. {
            break;
        }
        if round < 3 {
            wait_for_sibling_tests();
        }
    }
    assert!(speedup >= 15., "build speedup {speedup:.1}x");
    Ok(())
}

#[test]
fn saturated_deck_cache_builds_uncached_libraries_and_model_cards() -> Result<()> {
    let mut cache = DeckModelCache::default();
    let mut builder = CircuitBuilder::new();
    let library = unsafe { OsdiLibrary::load(mock_mos()) }.map_err(native_error)?;
    for i in 0..MAX_LIBRARY_PATHS {
        cache
            .libraries
            .insert(format!("cached-{i}").into(), library.clone());
    }
    unsafe {
        cache.attach(&mut builder, mock_mos())?;
    }
    assert_eq!(cache.libraries.len(), MAX_LIBRARY_PATHS);
    let gate = builder.node("g");
    let pins = [gate, gate, GROUND, GROUND];
    for i in 0..=MAX_MODEL_CARDS {
        builder.add_osdi_instance(
            "mos4",
            &[("w".into(), (1 + i) as f64 * 1e-6)],
            &[],
            &[],
            &pins,
            27.,
        )?;
    }
    assert_eq!(cache.models.lock().unwrap().len(), MAX_MODEL_CARDS);
    assert_eq!(builder.arenas.len(), MAX_MODEL_CARDS + 1);
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi SG13G2 PSP103 library and model cards"]
fn sg13g2_psp103_residual_bypass() -> Result<()> {
    use std::fmt::Write;

    // Twenty independent batches of 64 devices with a shared supply reduction.
    const PAIRS: usize = 640;
    let dir = crate::osdi_dir::osdi_dir();
    let mut deck = format!(
        "SG13G2 residual comparison\n.include {}\npre_osdi {}\n",
        dir.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod")
            .display(),
        dir.join("osdi/psp103.osdi").display()
    );
    for i in 0..PAIRS {
        writeln!(
            deck,
            "Mp{i} d{i} g{i} vdd vdd sg13g2_lv_pmos_psp w=1u l=0.13u"
        )
        .unwrap();
        writeln!(
            deck,
            "Mn{i} d{i} g{i} 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u"
        )
        .unwrap();
    }
    let deck = crate::parse_spice_str(&deck, None)?;
    let c = unsafe { deck.build_circuit()? };
    assert_eq!(c.core.recipes.len(), 2 * PAIRS);
    assert!(c
        .core
        .recipes
        .iter()
        .all(|(r, _)| r.library.is_pinned_psp103(&r.model)));
    let mut points = vec![c.initial(); 8];
    for (step, x) in points.iter_mut().enumerate() {
        x[c.node("vdd").unwrap().0] = 1.2;
        for i in 0..PAIRS {
            x[c.node(&format!("g{i}")).unwrap().0] = ((i + 7 * step) % 25) as f64 * 0.05;
            x[c.node(&format!("d{i}")).unwrap().0] = ((3 * i + step) % 13) as f64 * 0.1;
        }
    }

    let mut w = c.workspace.lock().unwrap();
    let n = w.native.as_mut().unwrap();
    assert!(n.colors.is_some());
    let residual_bits = |n: &Native| {
        [&n.f, &n.q, &n.lr, &n.lq, &n.local_charge, &n.current_scale]
            .into_iter()
            .flatten()
            .map(|v| {
                assert!(v.is_finite());
                v.to_bits()
            })
            .chain([n.limited as u64, n.bound_step.to_bits()])
            .collect::<Vec<_>>()
    };
    let jacobian_bits = |n: &Native| {
        n.jr.iter()
            .chain(&n.jq_csc)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    let mode = EvalMode::SAMPLE;
    let gmin = c.core.gmin;
    for (step, x) in points.iter().enumerate() {
        let t = step as f64 * 1e-12;
        n.set_workers(1);
        n.eval(t, x, mode, gmin, true)?;
        let expected = residual_bits(n);
        let jac = jacobian_bits(n);
        assert!(n.f.iter().any(|v| *v != 0.) && n.q.iter().any(|v| *v != 0.));
        for workers in [1, 20] {
            n.set_workers(workers);
            // Seed different Jacobians and prevent a whole-point cache hit.
            n.eval(t, &points[(step + 1) % points.len()], mode, gmin, true)?;
            let previous = jacobian_bits(n);
            assert_ne!(previous, jac);
            n.eval(t, x, mode, gmin, false)?;
            assert!(!n.has_jacobian);
            assert_eq!(residual_bits(n), expected);
            assert_eq!(jacobian_bits(n), previous);
            n.eval(t, x, mode, gmin, true)?;
            assert!(n.has_jacobian);
            assert_eq!(residual_bits(n), expected);
            assert_eq!(jacobian_bits(n), jac);
        }
    }

    // Alternate order and time only uncached assembly, excluding setup and comparisons.
    n.set_workers(1);
    let mut times = [Vec::new(), Vec::new()];
    for round in 0..9 {
        for jac in [round % 2 == 0, round % 2 != 0] {
            let start = Instant::now();
            for (i, x) in points.iter().cycle().take(24).enumerate() {
                n.eval(i as f64 * 1e-12, x, mode, gmin, jac)?;
            }
            times[jac as usize].push(start.elapsed() / 24);
        }
    }
    let [residual, full] = times.map(|mut samples| {
        samples.sort_unstable();
        samples[4]
    });
    println!(
        "SG13G2 PSP103 1T medians for {} devices, full {full:?}, residual {residual:?}, {:.3}x",
        n.devices.len(),
        full.as_secs_f64() / residual.as_secs_f64()
    );
    Ok(())
}

#[test]
fn psp103_chain_stamps_match_bitwise_across_workers() -> Result<()> {
    // Reproduce the PSP chain's shared rail and adjacent stages with the
    // charge-bearing mock so rebinding is exercised without a PDK.
    let mut builder = CircuitBuilder::new();
    unsafe { builder.load_osdi_library(mock_mos())? };
    let vdd = builder.node("vdd");
    let nodes: Vec<_> = (0..=500).map(|i| builder.node(&format!("n{i}"))).collect();
    for pair in nodes.windows(2) {
        for rail in [vdd, GROUND] {
            builder.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[],
                &[pair[1], pair[0], rail, rail],
                27.,
            )?;
        }
    }
    let c = builder.build()?;
    let mut x = c.initial();
    x[vdd.0] = 1.2;
    for (i, node) in nodes.iter().enumerate() {
        x[node.0] = (i % 25) as f64 * 0.05;
    }
    let run = |workers| -> Result<_> {
        let worker = c.worker_clone()?;
        let mut w = worker.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        assert_eq!(n.devices.len(), 1000);
        assert!(n.colors.is_some());
        n.set_workers(workers);
        let pool = n.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        // Rebind from split to combined loaders, repeat at the same bias
        // to exercise chord reuse, then return to split Jacobians.
        let mut bits = Vec::new();
        for form in [
            StampForm::Absolute,
            StampForm::TransientDelta(5e10),
            StampForm::TransientDelta(5e10),
            StampForm::Absolute,
        ] {
            n.eval_stamp(1e-9, &x, mode, c.core.gmin, true, &mut arenas, form)?;
            assert_eq!(
                n.combined_jacobian,
                matches!(form, StampForm::TransientDelta(_))
            );
            for v in [
                &n.f,
                &n.q,
                &n.lr,
                &n.lq,
                &n.current_scale,
                &n.local_charge,
                &n.jr,
                &n.jq_csc,
            ]
            .into_iter()
            .flatten()
            {
                assert!(v.is_finite());
                bits.push(v.to_bits());
            }
            bits.extend([n.limited as u64, n.bound_step.to_bits()]);
        }
        Ok(bits)
    };
    let reference = run(1)?;
    let parallel = run(20)?;
    assert_eq!(reference.len(), parallel.len());
    for (i, (a, b)) in reference.iter().zip(&parallel).enumerate() {
        assert_eq!(a, b, "mock MOS chain stamp mismatch at word {i}");
    }
    Ok(())
}
