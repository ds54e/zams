use std::{
    collections::HashSet,
    fs,
    path::PathBuf,
    sync::atomic::{AtomicU64, Ordering},
};
use zams_solve::{incremental_cache::*, *};

struct TestDir(PathBuf);

impl TestDir {
    fn new() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "zams-prefix-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}
impl Drop for TestDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const H: f64 = 1. / (1 << 30) as f64;
const CUT: f64 = 2048. * H;
const STOP: f64 = 2112. * H;

fn solver(workers: usize, edited: bool) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let output = b.node("out");
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![
            (0., 0.),
            (8. * H, 1.),
            (CUT, 1.),
            (CUT + 8. * H, 1.),
            (CUT + 16. * H, if edited { 0.25 } else { 0.5 }),
        ]),
    );
    b.current(
        output,
        GROUND,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1e-4,
            delay: 4. * H,
            rise: 4. * H,
            width: CUT + if edited { 20. * H } else { 24. * H },
            fall: 4. * H,
            period: 2. * CUT,
        }),
    );
    b.resistor(input, output, 1000.);
    b.capacitor(output, GROUND, H / 100.);
    let config = Config {
        osdi_workers: workers,
        initial_step: H,
        max_step: H,
        ..Config::default()
    };
    Simulator::new(b.build()?, config, vec![], true)
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

#[test]
fn experimental_mx_controllers_prevent_prefix_reuse() -> Result<()> {
    const CONTROLLERS: [&str; 3] = [
        "ZAMS_MX_LADDER_HYST",
        "ZAMS_MX_PROACTIVE_DAMP",
        "ZAMS_MX_CAL_GEAR",
    ];
    let mut sim = adversary(84)?; // MX preset
    let inputs = PrefixInputs::default();
    let key = PrefixCacheKey::compute(&sim, CUT, &inputs);
    if let Ok(baseline) = std::env::var("ZAMS_TEST_PREFIX_BASELINE") {
        assert_ne!(key?.as_hex(), baseline);
        return Ok(());
    }
    if let Ok(name) = std::env::var("ZAMS_TEST_PREFIX_CONTROLLER") {
        let err = key.unwrap_err();
        assert!(err.to_string().contains(&name), "{err}");
        let dir = TestDir::new();
        let store = PrefixCacheStore::new(&dir.0, 1)?;
        assert!(store.save(&sim, &inputs).is_err());
        assert!(store.resume(&mut sim, CUT, &inputs).is_err());
        assert_eq!(sim.time, 0.);
        return Ok(());
    }
    // The controller switches are process-wide and read lazily.
    let mut cmd = std::process::Command::new(std::env::current_exe().unwrap());
    cmd.args([
        "--exact",
        "experimental_mx_controllers_prevent_prefix_reuse",
    ]);
    // Even an explicit off value must be fingerprinted separately from unset.
    let damp = "ZAMS_MX_PROACTIVE_DAMP";
    if std::env::var_os(damp).is_some() {
        cmd.env_remove(damp);
    } else {
        cmd.env(damp, "0");
    }
    cmd.env("ZAMS_TEST_PREFIX_BASELINE", key?.as_hex());
    assert!(cmd.status().unwrap().success());
    for name in CONTROLLERS {
        // MXCTRL01 now stores ladder and crossing history. Enabling either
        // must miss the original key. Calibrated Gear remains unsupported.
        if name == "ZAMS_MX_CAL_GEAR" {
            cmd.env_remove("ZAMS_TEST_PREFIX_BASELINE");
            cmd.env("ZAMS_TEST_PREFIX_CONTROLLER", name);
        }
        cmd.env(name, "1");
        assert!(cmd.status().unwrap().success(), "{name}");
        cmd.env_remove(name);
    }
    Ok(())
}

#[test]
fn future_edits_resume_real_checkpoints_bit_exactly_on_one_and_four_workers() -> Result<()> {
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 4)?;
    let original = PrefixInputs {
        digital_events: &[(H, b"clk=1"), (CUT + H, b"clk=0")],
        ..Default::default()
    };
    let edited = PrefixInputs {
        digital_events: &[(H, b"clk=1"), (CUT + 2. * H, b"data=1")],
        ..Default::default()
    };
    let mut reference = None;
    for workers in [1, 4] {
        let mut old = solver(workers, false)?;
        old.advance(CUT)?;
        let key = store.save(&old, &original)?;
        let mut resumed = solver(workers, true)?;
        assert_eq!(key, PrefixCacheKey::compute(&resumed, CUT, &edited)?);
        let entry = store.get(&key).unwrap();
        assert_eq!(entry.golden_output_hash, old.trajectory_hash);
        assert!(resumed.restart_analog(entry.checkpoint.as_slice()).is_err());
        assert!(store.resume(&mut resumed, CUT, &edited)?);
        let prefix_steps = resumed.stats.accepted;
        assert_eq!(prefix_steps, old.stats.accepted);
        verify_cold_equivalence(&old, &resumed)?;
        let mut cold = solver(workers, true)?;
        while cold.time < CUT {
            cold.step(STOP)?;
        }
        verify_cold_equivalence(&cold, &resumed)?;
        while cold.time < STOP {
            let a = cold.step(STOP)?.0;
            let b = resumed.step(STOP)?.0;
            assert_eq!(a.method, b.method);
            assert_eq!(
                bits(&[a.start, a.middle, a.end]),
                bits(&[b.start, b.middle, b.end])
            );
            for (x, y) in [
                (&a.first[..], &b.first[..]),
                (&a.stage[..], &b.stage[..]),
                (&a.last[..], &b.last[..]),
            ] {
                assert_eq!(bits(x), bits(y));
            }
            verify_cold_equivalence(&cold, &resumed)?;
        }
        let tail_steps = resumed.stats.accepted - prefix_steps;
        assert!(
            tail_steps > 0 && 10 * tail_steps < cold.stats.accepted,
            "{workers}T: {tail_steps} tail steps of {}",
            cold.stats.accepted
        );
        eprintln!(
            "{workers}T: {tail_steps} tail steps of {}",
            cold.stats.accepted
        );
        old.advance(STOP)?;
        assert!(verify_cold_equivalence(&old, &resumed).is_err());
        if let Some(other) = &reference {
            verify_cold_equivalence(other, &resumed)?;
        }
        reference = Some(resumed);
    }
    Ok(())
}

// Indices 0..80 perturb distinct physical fields by exactly one ULP.
// The passives are parallel, so some changes disappear in the assembled sum.
fn adversary(index: usize) -> Result<Simulator> {
    let change = |i, v: f64| if i == index { v.next_up() } else { v };
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let output = b.node("out");
    for i in 0..32 {
        // Cases 600..632 rewire one branch without changing its resistance.
        let terminal = if index == 600 + i { GROUND } else { input };
        b.resistor(terminal, output, change(i, 1000. + i as f64));
    }
    for i in 0..24 {
        b.capacitor(output, GROUND, change(32 + i, 1e-12 * (1 + i) as f64));
    }
    let knots = (0..12)
        .map(|i| {
            (
                change(56 + i, (1 + i) as f64 * H),
                change(68 + i, (i + 1) as f64 * 0.125),
            )
        })
        .collect();
    b.voltage(input, GROUND, Source::Pwl(knots));
    b.set_newton_tolerances(change(80, 1e-4), change(81, 1e-12), change(82, 1e-6))?;
    let mut c = b.build()?;
    c.set_reduced_preset(match index {
        83 => Some(ReducedPreset::Ax),
        84 => Some(ReducedPreset::Mx {
            reference_max_step: H,
        }),
        _ => None,
    });
    let config = Config {
        method: if index == 85 {
            Method::Gear2
        } else {
            Method::TrBdf2
        },
        rtol: change(86, 1e-4),
        atol: change(87, 1e-8),
        trtol: Some(change(88, 7.)),
        max_step: change(89, H),
        initial_step: change(90, H),
        min_step: change(91, 1e-21),
        adaptive: index != 92,
        step_ladder: index == 93,
        ..Default::default()
    };
    Simulator::new(c, config, vec![], true)
}

#[test]
fn zero_stale_hits_for_one_hundred_distinct_mutations() -> Result<()> {
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 4)?;
    let cut = 16. * H;
    let base = PrefixInputs {
        digital_events: &[(H, b"enable"), (16. * H, b"reset")],
        osdi_sha256: &[[0x42; 32]],
        ..Default::default()
    };
    let mut original = adversary(100)?;
    original.advance(cut)?;
    let key = store.save(&original, &base)?;
    assert!(store.get(&key).is_some());
    let mut seen = HashSet::from([key]);
    let mut changed_sha = base.osdi_sha256[0];
    changed_sha[31] ^= 1;
    let receipts = [changed_sha];
    for i in 0..100 {
        let mut inputs = base.clone();
        match i {
            94 => inputs.temperature = base.temperature.next_up(),
            95 => inputs.tnom = base.tnom.next_up(),
            96 => inputs.solver_version = "different build",
            97 => inputs.osdi_sha256 = &receipts,
            98 => inputs.digital_events = &[(H, b"disable"), (16. * H, b"reset")],
            99 => inputs.digital_events = &[(H, b"enable"), (16. * H, b"set")],
            _ => (),
        }
        let mut candidate = adversary(i)?;
        let changed = PrefixCacheKey::compute(&candidate, cut, &inputs)?;
        assert!(
            seen.insert(changed.clone()),
            "duplicate key at mutation {i}"
        );
        assert!(store.get(&changed).is_none(), "stale hit at mutation {i}");
        assert!(!store.resume(&mut candidate, cut, &inputs)?);
        assert_eq!(candidate.time, 0.);
    }
    assert_eq!(seen.len(), 101);
    Ok(())
}

#[test]
fn truncated_corrupted_and_misaddressed_entries_are_recoverable_misses() -> Result<()> {
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let inputs = PrefixInputs::default();
    let mut sim = solver(1, false)?;
    sim.advance(8. * H)?;
    let key = store.save(&sim, &inputs)?;
    let path = store.entry_path(&key);
    let bytes = fs::read(&path).unwrap();
    let mut bad = vec![
        vec![],
        bytes[..8].to_vec(),
        bytes[..bytes.len() - 1].to_vec(),
    ];
    for pos in [0, 8, 72, 80, 88, bytes.len() / 2, bytes.len() - 1] {
        let mut damaged = bytes.clone();
        damaged[pos] ^= 1;
        bad.push(damaged);
    }
    let mut appended = bytes.clone();
    appended.push(0);
    bad.push(appended);
    let other = store.save(
        &sim,
        &PrefixInputs {
            extra: b"other",
            ..inputs.clone()
        },
    )?;
    bad.push(fs::read(store.entry_path(&other)).unwrap());
    let mut target = solver(1, false)?;
    for corrupt in bad {
        fs::write(&path, corrupt).unwrap();
        assert!(store.get(&key).is_none());
        assert!(!store.resume(&mut target, sim.time, &inputs)?);
        assert_eq!(target.time, 0.);
    }
    fs::File::create(&path).unwrap().set_len(1 << 34).unwrap();
    assert!(store.get(&key).is_none());
    fs::write(dir.0.join(".zprefix.tmp"), b"abandoned partial image").unwrap();
    assert_eq!(store.save(&sim, &inputs)?, key);
    assert!(store.resume(&mut target, sim.time, &inputs)?);
    verify_cold_equivalence(&sim, &target)
}

#[test]
fn lru_tracks_reads_across_reopen_and_leaves_unrelated_files_alone() -> Result<()> {
    let dir = TestDir::new();
    let file = dir.0.join("other.zprefix");
    fs::write(&file, b"keep").unwrap();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let mut sim = solver(1, false)?;
    let inputs = PrefixInputs::default();
    sim.advance(H)?;
    let a = store.save(&sim, &inputs)?;
    sim.advance(2. * H)?;
    let b = store.save(&sim, &inputs)?;
    assert!(store.get(&a).is_some());
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    sim.advance(3. * H)?;
    let c = store.save(&sim, &inputs)?;
    assert!(store.get(&b).is_none());
    assert!(store.get(&a).is_some() && store.get(&c).is_some());
    assert_eq!(fs::read(file).unwrap(), b"keep");
    Ok(())
}

fn source_key(source: Source, time: f64) -> Result<PrefixCacheKey> {
    let mut builder = CircuitBuilder::new();
    let n = builder.node("source");
    builder.voltage(n, GROUND, source);
    let sim = Simulator::new(builder.build()?, Config::default(), vec![], true)?;
    PrefixCacheKey::compute(&sim, time, &PrefixInputs::default())
}

#[test]
fn ramps_bind_their_interpolation_operands_only_after_they_start() -> Result<()> {
    let pwl = |v| Source::Pwl(vec![(0., 0.), (H, 0.), (4. * H, v)]);
    let keys = |cut| -> Result<_> {
        Ok((
            source_key(pwl(1.), cut)?,
            source_key(pwl(1_f64.next_up()), cut)?,
        ))
    };
    let (a, b) = keys(H)?;
    assert_eq!(a, b);
    let (a, b) = keys(2. * H)?;
    assert_ne!(a, b);
    let pulse = PulseWaveform {
        lo: 0.,
        hi: 1.,
        delay: H,
        rise: H,
        width: H,
        fall: H,
        period: 6. * H,
    };
    let change = PulseWaveform {
        fall: H.next_up(),
        ..pulse
    };
    for (t, equal) in [(2. * H, true), (3.5 * H, false), (8. * H, false)] {
        assert_eq!(
            source_key(Source::Pulse(pulse), t)? == source_key(Source::Pulse(change), t)?,
            equal
        );
    }
    let exp = |fall| {
        AnalyticWaveform::parse("exp", &[0., 1., H, H, 4. * H, fall], H, STOP).map(Source::Analytic)
    };
    assert_eq!(
        source_key(exp(H)?, 2. * H)?,
        source_key(exp(2. * H)?, 2. * H)?
    );
    assert_ne!(
        source_key(exp(H)?, 5. * H)?,
        source_key(exp(2. * H)?, 5. * H)?
    );
    Ok(())
}

#[test]
fn invalid_times_incomplete_history_and_one_bit_output_errors_fail_closed() -> Result<()> {
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let inputs = PrefixInputs::default();
    let mut a = solver(1, false)?;
    let mut b = solver(1, false)?;
    for time in [f64::NAN, f64::INFINITY, -1.] {
        assert!(PrefixCacheKey::compute(&a, time, &inputs).is_err());
    }
    for events in [
        &[(f64::NAN, &b"x"[..])][..],
        &[(H, &b"y"[..]), (0., &b"x"[..])][..],
    ] {
        let invalid = PrefixInputs {
            digital_events: events,
            ..inputs.clone()
        };
        assert!(PrefixCacheKey::compute(&a, CUT, &invalid).is_err());
    }
    a.advance(H)?;
    b.advance(H)?;
    verify_cold_equivalence(&a, &b)?;
    let old = b.x.clone();
    std::sync::Arc::make_mut(&mut b.x)[0] = old[0].next_up();
    assert!(verify_cold_equivalence(&a, &b).is_err());
    b.x = old;
    for sim in [&mut a, &mut b] {
        sim.config.observe_trajectory_hash = false;
        sim.advance(2. * H)?;
        assert!(store.save(sim, &inputs).is_err());
    }
    assert!(verify_cold_equivalence(&a, &b).is_err());
    Ok(())
}

#[test]
fn simultaneous_publishers_never_observe_partial_images() -> Result<()> {
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let barrier = std::sync::Barrier::new(4);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                let mut sim = solver(1, false).unwrap();
                sim.advance(4. * H).unwrap();
                barrier.wait();
                for _ in 0..4 {
                    let key = store.save(&sim, &PrefixInputs::default()).unwrap();
                    let entry = store.get(&key).unwrap();
                    assert_eq!(entry.golden_output_hash, sim.trajectory_hash);
                }
            });
        }
    });
    Ok(())
}

#[test]
fn rewired_or_initially_closed_switch_cannot_share_an_open_switch_prefix() -> Result<()> {
    let build = |rewire, on| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let supply = b.node("supply");
        let out = b.node("out");
        b.voltage(supply, GROUND, Source::Dc(1.));
        b.resistor(supply, out, 1e3);
        b.switch(Switch {
            p: out,
            n: if rewire { supply } else { GROUND },
            control: None,
            on,
            ron: 1.,
            roff: 1e9,
            threshold: 0.5,
            hysteresis: 0.,
        });
        Simulator::new(b.build()?, Config::default(), vec![], true)
    };
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let inputs = PrefixInputs::default();
    let mut sim = build(false, false)?;
    sim.advance(H)?;
    let key = store.save(&sim, &inputs)?;
    for mut other in [build(false, true)?, build(true, false)?] {
        assert_ne!(key, PrefixCacheKey::compute(&other, H, &inputs)?);
        assert!(!store.resume(&mut other, H, &inputs)?);
    }
    Ok(())
}

#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

#[test]
fn native_model_edits_invalidate_but_later_knots_replay_across_worker_budgets() -> Result<()> {
    let library = native::build_dir().join("prefix-resistor.osdi");
    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/support/mock_tnom.c");
    native::compile(&source, &library, &[]);
    let cut = 32. * H;
    let stop = 35. * H;
    let build = |osdi_workers, tnom, target| -> Result<_> {
        let mut b = CircuitBuilder::new();
        // SAFETY: the repository's stateless resistor fixture is compiled above.
        unsafe { b.load_osdi_library(&library)? };
        let pad = b.node("pad");
        b.voltage(
            pad,
            GROUND,
            Source::Pwl(vec![(0., 0.1), (cut + H, 0.1), (stop, target)]),
        );
        // Four full worker grains and a partial native batch. The first
        // device has a separate card so its one-bit edit can be isolated.
        for i in 0..257 {
            let temp = if i == 0 { tnom } else { 25. };
            b.add_osdi_instance(
                "resistor",
                &[("tnom".into(), temp)],
                &[],
                &[],
                &[pad, GROUND],
                27.,
            )?;
        }
        let config = Config {
            osdi_workers,
            max_step: H,
            initial_step: H,
            adaptive: false,
            ..Default::default()
        };
        Simulator::new(b.build()?, config, vec![], true)
    };
    let inputs = PrefixInputs::default();
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let mut reference = None;
    for workers in [1, 4] {
        let mut original = build(workers, 25., 0.2)?;
        original.advance(cut)?;
        let key = store.save(&original, &inputs)?;
        let mut changed = build(workers, 25_f64.next_up(), 0.2)?;
        assert_ne!(key, PrefixCacheKey::compute(&changed, cut, &inputs)?);
        assert!(!store.resume(&mut changed, cut, &inputs)?);
        let mut resumed = build(workers, 25., 0.3)?;
        assert!(store.resume(&mut resumed, cut, &inputs)?);
        let mut cold = build(workers, 25., 0.3)?;
        cold.advance(stop)?;
        resumed.advance(stop)?;
        verify_cold_equivalence(&cold, &resumed)?;
        assert!(10 * (resumed.stats.accepted - original.stats.accepted) < cold.stats.accepted);
        if let Some(other) = &reference {
            verify_cold_equivalence(other, &resumed)?;
        }
        reference = Some(resumed);
    }
    Ok(())
}

#[test]
fn longer_stop_and_tied_digital_event_boundaries() -> Result<()> {
    let sim = solver(1, false)?;
    let key = |events| {
        PrefixCacheKey::compute(
            &sim,
            CUT,
            &PrefixInputs {
                digital_events: events,
                ..Default::default()
            },
        )
    };
    let a = key(&[(CUT, b"a"), (CUT, b"bc")])?;
    assert_ne!(a, key(&[(CUT, b"ab"), (CUT, b"c")])?);
    assert_ne!(a, key(&[(CUT, b"bc"), (CUT, b"a")])?);
    assert_eq!(a, key(&[(CUT, b"a"), (CUT, b"bc"), (CUT.next_up(), b"d")])?);

    let mut first = solver(1, false)?;
    first.advance(CUT)?;
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 1)?;
    let inputs = PrefixInputs::default();
    store.save(&first, &inputs)?;
    first.advance(STOP)?;
    let mut resumed = solver(1, false)?;
    assert!(store.resume(&mut resumed, CUT, &inputs)?);
    let mut cold = solver(1, false)?;
    cold.advance(2. * STOP)?;
    resumed.advance(2. * STOP)?;
    verify_cold_equivalence(&cold, &resumed)?;
    assert!(verify_cold_equivalence(&first, &resumed).is_err());
    Ok(())
}

#[test]
fn zero_stale_hits_for_one_thousand_coupled_mutations() -> Result<()> {
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let cut = 16. * H;
    let base = PrefixInputs {
        runner: Some(RunnerIdentity {
            protocol_version: 1,
            design_id: b"counter.sv:v1",
        }),
        digital_events: &[(H, b"clk=1"), (cut, b"d=0")],
        ..PrefixInputs::default()
            .with_build_fingerprint("build-a")
            .with_solver_mode("single-rate")
    };
    let mut sim = adversary(100)?;
    sim.advance(cut)?;
    let state: Vec<u8> = (0..=255).collect();
    let key = store.save_with_digital(&sim, &base, state.clone())?;
    let path = store.entry_path(&key);
    let bytes = fs::read(&path).unwrap();
    let blob = bytes.windows(state.len()).position(|w| w == state).unwrap();
    let mut seen = HashSet::from([key.clone()]);
    let mut stale = 0;
    for i in 0..1000 {
        let mut inputs = base.clone();
        let edit = format!("edit-{i}");
        let events = [(H, &b"clk=1"[..]), (cut, edit.as_bytes())];
        let mut candidate = match i {
            // Perturb physical stamps, knots, solver parameters and presets.
            0..94 | 600..632 => adversary(i)?,
            _ => adversary(100)?,
        };
        match i {
            0..94 | 600..632 => (),
            94..200 => inputs.build_fingerprint = &edit,
            200..300 => inputs.solver_mode = &edit,
            300..400 => inputs.temperature = f64::from_bits(base.temperature.to_bits() + i as u64),
            400..500 => inputs.digital_events = &events,
            500..600 => inputs.runner.as_mut().unwrap().design_id = edit.as_bytes(),
            632..700 => inputs.extra = edit.as_bytes(),
            700..900 => {
                let mut damaged = bytes.clone();
                damaged[blob + i - 700] ^= 1 << (i % 8);
                // Keep the outer checksum valid to exercise the envelope.
                rewrite_checksum(&path, &mut damaged);
            }
            _ => {
                let mut damaged = bytes.clone();
                let offset = (i - 900) * bytes.len() / 100;
                damaged[offset] ^= 1 << (i % 8);
                fs::write(&path, damaged).unwrap();
            }
        }
        let changed = PrefixCacheKey::compute(&candidate, cut, &inputs)?;
        if i < 700 {
            assert!(seen.insert(changed.clone()), "duplicate mutation {i}");
        } else {
            assert_eq!(changed, key);
        }
        let hit = store.resume_with_digital(&mut candidate, cut, &inputs, |_| Some(()))?;
        stale += usize::from(store.get(&changed).is_some() || hit.is_some());
        assert_eq!(candidate.time, 0., "installed stale state at {i}");
    }
    assert_eq!(stale, 0, "{stale}/1,000 stale hits");
    fs::write(path, bytes).unwrap();
    let mut warm = adversary(100)?;
    let restored =
        store.resume_with_digital(&mut warm, cut, &base, |e| Some(e.runner_state().to_vec()))?;
    assert_eq!(restored, Some(state));
    verify_cold_equivalence(&sim, &warm)
}

fn rewrite_checksum(path: &std::path::Path, bytes: &mut [u8]) {
    let (body, tail) = bytes.split_last_chunk_mut::<64>().unwrap();
    fs::write(path, body).unwrap();
    let sha = zams_osdi::OsdiLibrary::file_sha256(path).unwrap();
    tail.copy_from_slice(sha.as_bytes());
    fs::write(path, bytes).unwrap();
}

#[test]
fn mismatched_envelope_inside_a_valid_outer_checksum_is_a_miss() -> Result<()> {
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let mut sim = solver(1, false)?;
    sim.advance(H)?;
    let inputs = PrefixInputs {
        runner: Some(RunnerIdentity {
            protocol_version: 1,
            design_id: b"rtl",
        }),
        ..Default::default()
    };
    let key = store.save_with_digital(&sim, &inputs, vec![1, 2, 3])?;
    let path = store.entry_path(&key);
    let original = fs::read(&path).unwrap();
    let entry = store.get(&key).unwrap();
    // Magic, address, time, trajectory, image length, image, presence tag.
    let start = 8 + 64 + 3 * 8 + entry.checkpoint.len() + 1;
    let mut target = solver(1, false)?;
    let reject = |mut bytes: Vec<u8>, target: &mut Simulator| -> Result<()> {
        rewrite_checksum(&path, &mut bytes);
        assert!(store.get(&key).is_none());
        assert!(store
            .resume_with_digital(target, H, &inputs, |_| Some(()))?
            .is_none());
        assert_eq!(target.time, 0.);
        Ok(())
    };
    // Presence, schema, protocol, digest size, event digest, state length.
    for offset in [
        start - 1,
        start,
        start + 4,
        start + 8,
        start + 16,
        original.len() - 68,
    ] {
        let mut bad = original.clone();
        bad[offset] ^= 1;
        reject(bad, &mut target)?;
    }
    let other = PrefixInputs {
        runner: Some(RunnerIdentity {
            protocol_version: 1,
            design_id: b"other",
        }),
        ..inputs.clone()
    };
    let other_key = store.save_with_digital(&sim, &other, vec![4, 5, 6])?;
    let mut swapped = original.clone();
    swapped[start..].copy_from_slice(&fs::read(store.entry_path(&other_key)).unwrap()[start..]);
    reject(swapped, &mut target)?;
    fs::write(path, original).unwrap();
    assert!(store.get(&key).is_some());
    Ok(())
}

#[test]
fn coupled_checkpoints_require_both_halves_and_matching_versions() -> Result<()> {
    let dir = TestDir::new();
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let plain = PrefixInputs::default();
    let mut sim = solver(1, false)?;
    sim.advance(H)?;
    let mut target = solver(1, false)?;
    for invalid in [
        plain.clone().with_build_fingerprint(""),
        plain.clone().with_solver_mode(" "),
    ] {
        assert!(PrefixCacheKey::compute(&sim, H, &invalid).is_err());
    }
    let analog = store.save(&sim, &plain)?;
    assert!(store.save_with_digital(&sim, &plain, vec![1]).is_err());
    let mut inputs = PrefixInputs {
        runner: Some(RunnerIdentity {
            protocol_version: 1,
            design_id: b"rtl",
        }),
        ..plain
    };
    assert!(store.save(&sim, &inputs).is_err());
    assert!(store.save_with_digital(&sim, &inputs, vec![]).is_err());
    let v1 = store.save_with_digital(&sim, &inputs, vec![1])?;
    assert_ne!(analog, v1);
    assert!(store.resume(&mut target, H, &inputs).is_err());
    assert!(store
        .resume_with_digital(&mut target, H, &inputs, |_| None::<()>)?
        .is_none());
    inputs.runner.as_mut().unwrap().protocol_version = 2;
    assert!(store
        .resume_with_digital(&mut target, H, &inputs, |_| Some(()))?
        .is_none());
    assert_eq!(target.time, 0.);
    let v2 = store.save_with_digital(&sim, &inputs, vec![0, 255])?;
    assert_ne!(v1, v2);
    let envelope = store.get(&v2).unwrap().digital.unwrap();
    assert_eq!(envelope.protocol_version(), 2);
    assert_eq!(envelope.runner_state(), [0, 255]);
    inputs.runner.as_mut().unwrap().protocol_version = 3;
    assert!(PrefixCacheKey::compute(&sim, H, &inputs).is_err());
    Ok(())
}
