//! Offline mismatch qualification against independently configured native cards.
#[allow(unused_imports)]
use crate::geometry_probe as probe;
#[allow(unused_imports)]
use crate::mock_mos as fixture;
#[allow(unused_imports)]
use crate::native;
#[allow(unused_imports)]
use crate::osdi_dir;
use probe::geometry_probe;
use zams_solve::{
    linear::Backend, Circuit, CircuitBuilder, Config, Method, PelgromMismatch, PelgromParameter,
    Result, Simulator, Source, TralConfig, GROUND,
};

fn pair(width: f64, offsets: [f64; 2], rd: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(fixture::mock_mos())? };
    let gate = b.node("g");
    b.voltage(gate, GROUND, Source::Dc(0.9));
    for (name, offset) in ["a", "b"].into_iter().zip(offsets) {
        let drain = b.node(name);
        b.named_voltage(name, drain, GROUND, Source::Dc(0.1), Default::default())?;
        b.add_osdi_instance(
            "mos4",
            &[],
            &[],
            &[
                ("w".into(), width),
                ("l".into(), 1e-6),
                ("delvto".into(), offset),
                ("rd".into(), rd),
            ],
            &[drain, gate, GROUND, GROUND],
            27.,
        )?;
    }
    b.build()
}

fn threshold(instance: usize) -> PelgromParameter<'static> {
    PelgromParameter {
        instance,
        parameter: "delvto",
        coefficient: 10e-9,
    }
}

const H: f64 = 1e-9;

fn quadratic_builder() -> Result<CircuitBuilder> {
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(fixture::compile_mock("quadratic"))? };
    Ok(b)
}

fn tral_bank() -> Result<Circuit> {
    let mut b = quadratic_builder()?;
    let quiet = b.node("quiet");
    let ramp = b.node("ramp");
    let pair = b.node("pair");
    b.voltage(quiet, GROUND, Source::Dc(0.02));
    b.voltage(pair, GROUND, Source::Dc(0.01));
    b.voltage(ramp, GROUND, Source::Pwl(vec![(0., 0.), (10. * H, 1e-7)]));
    // Twenty full batches and a partial tail. Two batches conflict on pair,
    // while quiet and ramp have private sums. Only ramp exits the radius.
    for i in 0..20 * 64 + 3 {
        let node = match i {
            2 | 66 => pair,
            _ if i % 2 == 0 => quiet,
            _ => ramp,
        };
        b.add_osdi_instance("quadratic", &[], &[], &[], &[node, GROUND], 27.)?;
    }
    // Force the first mixed active/latent trial to fail Gear's LTE test.
    let pad = b.node("pad");
    b.resistor(pad, GROUND, 1e3);
    b.capacitor(pad, GROUND, 1e-12);
    b.smooth_current(GROUND, pad, |t| {
        let u = (t / H - 3.).max(0.);
        (1e-3 * u * u, 2e-3 * u / H)
    });
    b.build()
}

fn bank_steps(sim: &mut Simulator, count: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    for _ in 0..count {
        let (step, _) = sim.step(10. * H)?;
        bits.extend([step.start, step.middle, step.end].map(f64::to_bits));
        for row in [
            &step.stage[..],
            &step.last,
            sim.accepted_charge(),
            sim.accepted_qdot(),
        ] {
            bits.extend(row.iter().map(|v| v.to_bits()));
        }
        bits.extend([
            sim.stats.rejected,
            sim.stats.lte_rejected,
            sim.trajectory_hash,
        ]);
    }
    Ok(bits)
}

#[path = "../../../zams-osdi/tests/support/bsim4_ecl.rs"]
mod berkeley;

fn batch_simulator(circuit: &Circuit, osdi_workers: usize, chord_depth: u8) -> Result<Simulator> {
    let config = Config {
        backend: Backend::Sparse,
        method: Method::TrBdf2,
        initial_step: H,
        max_step: H,
        adaptive: false,
        osdi_workers,
        chord_depth,
        tral: None,
        ..Default::default()
    };
    Simulator::new(circuit.worker_clone()?, config, vec![], true)
}

#[test]
fn dynamic_osdi_tiles_and_deferred_colors_zero_ulp() -> Result<()> {
    let mut b = quadratic_builder()?;
    let rail = b.node("rail");
    b.voltage(rail, GROUND, Source::Pwl(vec![(0., -0.), (10. * H, 0.017)]));
    // Each pair of batches shares one pad, so both colors have more
    // jobs than workers. The rail gets private subtotals in netlist order.
    for pair in 0..47 {
        let pad = b.node(&format!("pad{pair}"));
        b.voltage(pad, GROUND, Source::Dc((pair as f64 - 23.) * 0.0013));
        let count = if pair == 46 { 64 + 3 } else { 2 * 64 };
        for j in 0..count {
            let pins = if j % 3 == 0 { [rail, pad] } else { [pad, rail] };
            b.add_osdi_instance("quadratic", &[], &[], &[], &pins, 27.)?;
        }
    }
    let circuit = b.build()?;
    let mut serial = batch_simulator(&circuit, 1, 1)?;
    let reference = bank_steps(&mut serial, 3)?;
    // Pin the pre-scheduler trajectory and exercise the sign bit of zero.
    assert_eq!(serial.trajectory_hash, 4_933_042_621_233_945_159);
    assert!(reference.contains(&(-0_f64).to_bits()));
    let mut parallel = batch_simulator(&circuit, 20, 1)?;
    assert_eq!(bank_steps(&mut parallel, 3)?, reference);
    Ok(())
}

fn compare_batch_trace(path: &std::path::Path, bits: Vec<u64>, baseline: bool, workers: usize) {
    let bytes: Vec<_> = bits.into_iter().flat_map(u64::to_le_bytes).collect();
    if baseline {
        std::fs::write(path, bytes).unwrap();
    } else {
        let reference = std::fs::read(path).unwrap();
        assert_eq!(bytes.len(), reference.len());
        if let Some(i) = bytes.iter().zip(reference).position(|(&a, b)| a != b) {
            panic!(
                "{} workers={workers} differs at word {}",
                path.display(),
                i / 8
            );
        }
    }
}

// Only a four-lane V1 call to the probe returns STOP at t=42. Check the
// solver actually dispatches the tail, even without the Berkeley bundle.
fn check_batch_dispatch(dir: &std::path::Path, enabled: bool) -> Result<()> {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let path = native::build_dir().join("probe.osdi");
    native::compile(
        &root.join("../zams-osdi/tests/osdi_mock/mock_resistor.c"),
        &path,
        &["-DMOCK_BATCH", "-DBATCH_PROBE"],
    );
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(path)? };
    let input = b.node("in");
    b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (10. * H, 0.01)]));
    for i in 0..20 * 64 + 4 {
        let pad = b.node(&format!("p{i}"));
        b.resistor(input, pad, 1e3);
        b.capacitor(pad, GROUND, 2e-12);
        b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 27.)?;
    }
    let c = b.build()?;
    for workers in [1, 20] {
        // Stateful BSIM4 limits tangent reuse to one correction. A stateless
        // RC bank can also reuse the tangent across the two TR-BDF2 stages.
        let run = |chord_depth| -> Result<_> {
            let mut sim = batch_simulator(&c, workers, chord_depth)?;
            let mut bits = bank_steps(&mut sim, 2)?;
            let mark = sim.snapshot()?;
            let tail = bank_steps(&mut sim, 2)?;
            let timing = sim.circuit.newton_timing();
            sim.restore(&mark)?;
            assert_eq!(bank_steps(&mut sim, 2)?, tail);
            bits.extend(tail);
            let reference = dir.join(format!("mock-{chord_depth}"));
            compare_batch_trace(&reference, bits, !enabled && workers == 1, workers);
            Ok(timing.osdi_newton_evals)
        };
        let default = run(1)?;
        let deep = run(4)?;
        assert!(deep < default, "Newton passes {deep} vs {default}");

        c.set_osdi_workers(workers);
        let result = c.dc(42., &Backend::Sparse);
        if enabled {
            let error = result.unwrap_err().to_string();
            assert!(error.contains("EvalFailed { flags: 8 }"), "{error}");
        } else {
            result?;
        }
    }
    Ok(())
}

#[test]
fn osdi_batch_colors_chord_checkpoint_zero_ulp() -> Result<()> {
    use std::{env, fmt::Write, fs, process::Command};

    // The opt-in is process-wide. Build the adapter once and use the same
    // library image and scalar checkpoint on both sides of the comparison.
    const DIR: &str = "ZAMS_TEST_BATCH_DIR";
    let Some(dir) = env::var_os(DIR) else {
        let dir = native::build_dir();
        if let Some(lib) = berkeley::library() {
            fs::copy(lib, dir.join("bsim4_ecl.osdi")).unwrap();
        }
        for enabled in [false, true] {
            let mut cmd = Command::new(env::current_exe().unwrap());
            cmd.args(["--exact", std::thread::current().name().unwrap()])
                .env(DIR, &dir)
                .env_remove("ZAMS_OSDI_BATCH");
            if enabled {
                cmd.env("ZAMS_OSDI_BATCH", "1");
            }
            let output = cmd.output().unwrap();
            assert!(output.status.success(), "batch={enabled} {output:?}");
        }
        return Ok(());
    };
    let dir = std::path::PathBuf::from(dir);
    let enabled = env::var("ZAMS_OSDI_BATCH").as_deref() == Ok("1");
    check_batch_dispatch(&dir, enabled)?;
    let lib = dir.join("bsim4_ecl.osdi");
    if !lib.exists() {
        return Ok(());
    }
    let mut src = String::from(
        "colored gate ramp and switching edge
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg g 0 PWL(0 0.2 2n 0.2005 4n 1.8 6n 1.798)
",
    );
    // Twenty full jobs share the gate. The short tail conflicts with
    // the first drain, forcing a second color and a deferred scatter.
    for bank in 0..20 {
        writeln!(src, "R{bank} d d{bank} 10").unwrap();
    }
    for i in 0..20 * 64 + 3 {
        writeln!(src, "M{i} d{} g 0 0 dut w=1u l=0.5u", i / 64 % 20).unwrap();
    }
    let mut deck = zams_solve::parse_spice_str(&src, None)?;
    deck.libraries.push(lib);
    let circuit = unsafe { deck.build_circuit()? };
    let trace = |sim: &mut Simulator, steps| -> Result<_> {
        let mut bits = Vec::new();
        for _ in 0..steps {
            bits.extend(bank_steps(sim, 1)?);
            for i in 0..20 * 64 + 3 {
                bits.extend(
                    sim.accepted_osdi_states(i)
                        .unwrap()
                        .iter()
                        .map(|v| v.to_bits()),
                );
            }
        }
        Ok(bits)
    };
    for chord_depth in [1, 4] {
        let reference = dir.join(format!("trace-{chord_depth}"));
        for osdi_workers in [1, 20] {
            let mut sim = batch_simulator(&circuit, osdi_workers, chord_depth)?;
            let mut bits = trace(&mut sim, 2)?;
            let baseline = !enabled && osdi_workers == 1;
            // Disk checkpoints bind the worker count. Replay each scalar
            // image with its matching budget in both dispatch modes.
            let checkpoint = dir.join(format!("step-{chord_depth}-{osdi_workers}"));
            if !enabled {
                sim.save_analog(fs::File::create(&checkpoint).unwrap())?;
            }
            let tail = trace(&mut sim, 4)?;
            let timing = sim.circuit.newton_timing();
            assert!(timing.osdi_newton_evals > 0 && timing.osdi_residual_evals > 0);
            assert!(timing.chord_solves > 0);
            sim.restart_analog(fs::File::open(&checkpoint).unwrap())?;
            assert!(
                trace(&mut sim, 4)? == tail,
                "restart batch={enabled} workers={osdi_workers} depth={chord_depth}"
            );
            bits.extend(tail);
            compare_batch_trace(&reference, bits, baseline, osdi_workers);
        }
    }
    Ok(())
}

#[test]
fn tral_colors_certified_endpoints_match_native_charge_bits() -> Result<()> {
    let bank = tral_bank()?;
    let run = |osdi_workers, tral| -> Result<_> {
        let cfg = Config {
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            initial_step: H,
            max_step: H,
            adaptive: false,
            osdi_workers,
            tral,
            ..Default::default()
        };
        let mut sim = Simulator::new(bank.worker_clone()?, cfg, vec![], true)?;
        let mut bits = Vec::new();
        for _ in 0..3 {
            sim.step(10. * H)?;
            bits.push(sim.time.to_bits());
            bits.extend(sim.accepted_charge().iter().map(|q| q.to_bits()));
        }
        let stats = sim.tral_stats();
        if tral.is_some() {
            assert!(stats.latent_hits > 0 && stats.certify_evals > 0);
        }
        Ok((bits, sim.trajectory_hash, stats))
    };
    let certified = Some(TralConfig {
        certify: true,
        ..Default::default()
    });
    let reference = run(1, None)?;
    let serial = run(1, certified)?;
    assert_eq!(serial.0, reference.0);
    assert_eq!(serial, run(20, certified)?);
    Ok(())
}

#[test]
fn tral_colors_partial_wake_and_gear_retry_bits() -> Result<()> {
    let bank = tral_bank()?;
    let run = |osdi_workers, tral| -> Result<_> {
        let cfg = Config {
            method: Method::Gear2,
            backend: Backend::Sparse,
            initial_step: H,
            max_step: H,
            osdi_workers,
            tral,
            ..Default::default()
        };
        let mut sim = Simulator::new(bank.worker_clone()?, cfg, vec![], true)?;
        let mut bits = bank_steps(&mut sim, 3)?;
        assert_eq!(sim.stats.rejected, 0);
        let mark = sim.snapshot()?;
        let tail = bank_steps(&mut sim, 4)?;
        let work = sim.tral_arena_stats();
        let stats = sim.tral_stats();
        assert!(sim.stats.lte_rejected > 0);
        if tral.is_some() {
            assert!(stats.wake_events > 0);
            assert!(work[0].latent_hits > work[1].latent_hits);
            assert!(work[0].active_evals < work[1].active_evals);
        } else {
            // Accepted times and all unknowns with TRAL off before fusion.
            assert_eq!(sim.trajectory_hash, 17144166737896701834);
        }
        sim.restore(&mark)?;
        assert_eq!(bank_steps(&mut sim, 4)?, tail);
        bits.extend(tail);
        Ok((bits, work, stats))
    };
    let config = TralConfig {
        // The fourth proposal is 30 nV from the first accepted bias.
        rho_v: 2.5e-8,
        ..Default::default()
    };
    for tral in [
        None,
        Some(config),
        Some(TralConfig {
            enable_incremental_scatter: false,
            ..config
        }),
    ] {
        assert_eq!(run(1, tral)?, run(20, tral)?);
    }
    Ok(())
}

#[test]
fn cold_cards_match_all_dc_unknowns_at_one_and_twenty_threads() -> Result<()> {
    let nominal = pair(1e-6, [0.03, -0.02], 10.)?;
    let plan = PelgromMismatch::new(&nominal, &[threshold(1), threshold(0)])?;
    let seed = u64::MAX;
    let serial = plan.run_dc(seed, 41, 1, &Backend::Sparse)?;
    let parallel = plan.run_dc(seed, 41, 20, &Backend::Sparse)?;
    assert_eq!((serial.len(), parallel.len()), (41, 41));
    assert!(serial.windows(2).all(|p| p[0] != p[1]));
    for (trial, (a, b)) in serial.iter().zip(parallel).enumerate() {
        let draws = plan.sample(seed, trial as u64)?;
        let mut cold = pair(1e-6, [draws[0].2, draws[1].2], 10.)?;
        let reference = cold.operating_point(None, None, &Backend::Sparse)?;
        let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(a), bits(&reference), "serial trial {trial}");
        assert_eq!(bits(&b), bits(&reference), "parallel trial {trial}");
    }
    Ok(())
}

#[test]
fn four_times_area_halves_sigma_on_the_same_die() -> Result<()> {
    let nominal = pair(1e-6, [0.; 2], 0.)?;
    let resized = nominal.worker_clone_with_recipe(&[(0, "W", 2e-6), (0, "L", 2e-6)])?;
    let specs = [
        threshold(0),
        threshold(1),
        PelgromParameter {
            instance: 0,
            parameter: "rd",
            coefficient: 1e-6,
        },
    ];
    let small = PelgromMismatch::new(&nominal, &specs)?;
    let large = PelgromMismatch::new(&resized, &[specs[2], specs[1], specs[0]])?;
    let mut sum = 0.;
    let mut squares = 0.;
    for i in 0..4096 {
        let a = small.sample(17, i)?;
        let b = large.sample(17, i)?;
        // Descriptor order is rd, delvto for M0, then delvto for M1.
        assert_eq!(a[1].2.to_bits(), (2. * b[1].2).to_bits());
        assert_eq!(a[2].2.to_bits(), b[2].2.to_bits());
        assert_ne!(a[1].2, a[2].2);
        assert!((a[0].2 - 100. * a[1].2).abs() > 1e-12);
        sum += a[1].2;
        squares += a[1].2.powi(2);
    }
    let mean = sum / 4096.;
    let stddev = (squares / 4096. - mean * mean).sqrt();
    assert!(mean.abs() < 0.001 && (stddev - 0.01).abs() < 0.0005);

    // At fixed aspect ratio and clamped Vds in the linear region, Id
    // depends linearly on delvto. Check the spread at the actual source branch.
    let branch = nominal.branch("a").unwrap().0;
    let bias = nominal.dc(0., &Backend::Sparse)?[branch];
    let currents =
        |c| PelgromMismatch::new(c, &[threshold(0)])?.run_dc(17, 41, 1, &Backend::Sparse);
    for (a, b) in currents(&nominal)?.iter().zip(currents(&resized)?) {
        let deviation = a[branch] - bias;
        assert_ne!(deviation, 0.);
        assert!((deviation - 2. * (b[branch] - bias)).abs() < 1e-16);
    }
    Ok(())
}

#[test]
fn reject_rd_collapse_without_changing_nominal_or_sibling() -> Result<()> {
    let nominal = pair(1e-6, [0.; 2], 10.)?;
    let before = nominal.dc(0., &Backend::Sparse)?;
    let sibling = nominal.worker_clone()?;
    let err = nominal
        .worker_clone_with_recipe(&[(0, "rd", 0.)])
        .unwrap_err();
    assert!(err.to_string().contains("layout at instance 0"), "{err}");
    assert_eq!(nominal.dc(0., &Backend::Sparse)?, before);
    assert_eq!(sibling.dc(0., &Backend::Sparse)?, before);
    Ok(())
}

fn geometry_circuit(lib: &std::path::Path, model_params: &str) -> Result<Circuit> {
    let deck = zams_solve::parse_spice_str(&format!(
        "geometry\npre_osdi {}\n.model geom geometry_probe {model_params}\nV1 d 0 1\nN1 d 0 geom w=2 width=3 l=1 mult=1 nf=1",
        lib.display()), None)?;
    unsafe { deck.build_circuit() }
}

#[test]
fn configured_alias_multiplicity_and_fingers_reach_sensitivity_and_mismatch() -> Result<()> {
    let lib = geometry_probe(None);
    let c = geometry_circuit(&lib, "")?;
    let worker = c.worker_clone_with_recipe(&[(0, "width", 5.)])?;
    for (c, width) in [(&c, 3.), (&worker, 5.)] {
        let table = c.dc_sensitivity((c.branch("v1").unwrap(), GROUND), &Backend::Auto)?;
        let i = table
            .parameters
            .iter()
            .position(|(k, _)| k == "n1.w")
            .unwrap();
        assert_eq!(table.parameters[i].1, width);
        assert!((table.points[0].derivatives[i].re + 2. * width).abs() < 1e-9);
    }

    check_finger_scaling(&c, false)?;
    Ok(())
}

#[test]
fn swgeo_selects_per_finger_or_total_width() -> Result<()> {
    let lib = geometry_probe(Some("-DGEOMETRY_SWITCH"));
    for mode in [0, 1] {
        let c = geometry_circuit(&lib, &format!("swgeo={mode}"))?;
        check_finger_scaling(&c, mode == 0)?;
    }
    Ok(())
}

#[test]
fn psp103_total_width_gives_the_same_draw_for_one_and_four_fingers() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    let offline = std::env::var_os("ZAMS_OSDI_DIR").is_none() && !root.try_exists().unwrap();
    let probe = offline.then(|| geometry_probe(Some("-DGEOMETRY_SWITCH")));
    let (lib, model, pins, parameter) = if let Some(probe) = &probe {
        (probe.to_path_buf(), "geometry_probe", "d 0", "l")
    } else {
        (
            root.join("osdi/psp103.osdi"),
            "PSP103VA",
            "d g 0 0",
            "delvto",
        )
    };
    let draw = |nf: u32| -> Result<f64> {
        let deck = zams_solve::parse_spice_str(&format!(
            "PSP103 total width\npre_osdi {}\n.model psp {model} swgeo=1\nVd d 0 0.75\nVg g 0 1\nN1 {pins} psp w=4u l=1u mult=1 nf={nf}",
            lib.display()
        ), None)?;
        let circuit = unsafe { deck.build_circuit()? };
        let axis = PelgromParameter {
            parameter,
            ..threshold(0)
        };
        Ok(PelgromMismatch::new(&circuit, &[axis])?.sample(17, 0)?[0].2)
    };
    let one = draw(1)?;
    assert!(one.is_finite() && one != 0.);
    assert_eq!(one, draw(4)?);
    Ok(())
}

fn check_finger_scaling(c: &Circuit, per_finger: bool) -> Result<()> {
    let param = [PelgromParameter {
        instance: 0,
        parameter: "l",
        coefficient: 1.,
    }];
    let draw = |c: &Circuit| -> Result<f64> {
        Ok(PelgromMismatch::new(c, &param)?.sample(13, 2)?[0].2 - 1.)
    };
    let reference = draw(c)?;
    assert!(reference.abs() > 1e-4);
    let finger_ratio = if per_finger { 3. } else { 1. };
    for (mult, nf, ratio) in [
        (4., 1., 2.),
        (1., 9., finger_ratio),
        (4., 9., 2. * finger_ratio),
    ] {
        let scaled = c.worker_clone_with_recipe(&[(0, "mult", mult), (0, "nf", nf)])?;
        assert!((draw(&scaled)? * ratio - reference).abs() < 1e-15);
    }
    for name in ["mult", "nf"] {
        let invalid = c.worker_clone_with_recipe(&[(0, name, 0.)])?;
        assert!(PelgromMismatch::new(&invalid, &param).is_err());
    }
    Ok(())
}

#[test]
fn hb_geometry_partial_checks_aliased_flow_and_charge_independently() -> Result<()> {
    let lib = geometry_probe(Some("-DGEOMETRY_ALIAS"));
    let deck = zams_solve::parse_spice_str(&format!(
        "alias\npre_osdi {}\n.model geom geometry_probe\nV1 d 0 SIN(0 1 1 0 0 90)\nN1 d 0 geom w=1 l=1",
        lib.display()), None)?;
    let c = unsafe { deck.build_circuit()? };
    let output = (c.branch("v1").unwrap(), GROUND);
    let orbit = c.harmonic_balance(1., 1)?;
    for (h, kind) in [
        (0, "flow projection for n1.w"),
        (1, "charge projection for n1.l"),
    ] {
        let e = c.hb_sensitivity(&orbit, h, output).unwrap_err();
        let diagnostic = e.to_string();
        for expected in [kind, &format!("output harmonic {h} (K=1)"), "--harmonics 2"] {
            assert!(diagnostic.contains(expected), "{diagnostic}");
        }
    }
    let resolved = c.hb_sensitivity(&c.harmonic_balance(1., 5)?, 0, output)?;
    let w = resolved
        .parameters
        .iter()
        .position(|(p, _)| p == "n1.w")
        .unwrap();
    assert!((resolved.points[0].derivatives[w].re + 1.).abs() < 1e-9);
    Ok(())
}

#[test]
fn profile_repeated_dc() -> Result<()> {
    use zams_solve::profiling::StageTimings;
    // Exercise worker reuse on every lane, including an uneven last trial.
    const TRIALS: usize = 41;
    let nominal = pair(4e-6, [0.; 2], 10.)?;
    let plan = PelgromMismatch::new(&nominal, &[threshold(0)])?;
    for backend in [Backend::Auto, Backend::Sparse] {
        let fresh = (0..TRIALS)
            .map(|trial| {
                plan.worker(8732, trial as u64)?
                    .operating_point(None, None, &backend)
            })
            .collect::<Result<Vec<_>>>()?;
        let mut times = StageTimings::default();
        let serial = times.measure(|| plan.run_dc(8732, TRIALS, 1, &backend))?;
        let parallel = plan.run_dc(8732, TRIALS, 20, &backend)?;
        assert_eq!((serial.len(), parallel.len()), (TRIALS, TRIALS));
        for (trial, ((x, y), reference)) in serial.iter().zip(parallel).zip(fresh).enumerate() {
            for result in [x, &y] {
                assert!(
                    result
                        .iter()
                        .map(|v| v.to_bits())
                        .eq(reference.iter().map(|v| v.to_bits())),
                    "trial {trial}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn repeated_alias_draws_start_with_cold_switches() -> Result<()> {
    let lib = geometry_probe(None);
    let deck = zams_solve::parse_spice_str(
        &format!(
            "hysteresis\npre_osdi {}\n.model geom geometry_probe\n\
         V1 rail 0 1\nR1 rail ctrl 1\nN1 ctrl 0 geom w=2 width=1 l=1 mult=1 nf=1\n\
         R2 rail out 1\nS1 out 0 ctrl 0 sm\n.model sm sw(ron=1 roff=10 vt=0.5 vh=0.05)",
            lib.display()
        ),
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    let before = c.dc(0., &Backend::Auto)?;
    let specs = ["l", "W"].map(|parameter| PelgromParameter {
        instance: 0,
        parameter,
        coefficient: 0.2,
    });
    let plan = PelgromMismatch::new(&c, &specs)?;
    let ctrl = c.node("ctrl").unwrap().0;
    let out = c.node("out").unwrap().0;
    for backend in [Backend::Auto, Backend::Sparse] {
        let serial = plan.run_dc(2718, 63, 1, &backend)?;
        let parallel = plan.run_dc(2718, 63, 20, &backend)?;
        // A warm switch would stay on for the second point of this pair.
        assert!(serial
            .windows(2)
            .any(|w| w[0][ctrl] > 0.55 && (0.45..0.55).contains(&w[1][ctrl]) && w[1][out] > 0.9));
        for (i, (x, y)) in serial.iter().zip(parallel).enumerate() {
            let cold = plan
                .worker(2718, i as u64)?
                .operating_point(None, None, &backend)?;
            let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(x), bits(&cold), "serial trial {i}");
            assert_eq!(bits(&y), bits(&cold), "parallel trial {i}");
        }
    }
    assert_eq!(c.dc(0., &Backend::Auto)?, before);
    Ok(())
}

#[test]
fn later_trial_layout_change_reports_index_and_leaves_template_intact() -> Result<()> {
    // Unit sigma. Seed 6 draws a positive rd offset followed by a negative
    // one. Center the second draw exactly at the node-collapse boundary.
    let spec = [PelgromParameter {
        instance: 0,
        parameter: "rd",
        coefficient: 1e-6,
    }];
    let zero = pair(1e-6, [0.; 2], 0.)?;
    let rd = -PelgromMismatch::new(&zero, &spec)?.sample(6, 1)?[0].2;
    let nominal = pair(1e-6, [0.; 2], rd)?;
    let before = nominal.dc(0., &Backend::Sparse)?;
    let plan = PelgromMismatch::new(&nominal, &spec)?;
    assert_eq!(plan.sample(6, 1)?[0].2, 0.);
    for threads in [1, 20] {
        let err = plan
            .run_dc(6, 41, threads, &Backend::Sparse)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("mismatch trial 1:") && err.contains("layout at instance 0"),
            "{err}"
        );
    }
    assert_eq!(nominal.dc(0., &Backend::Sparse)?, before);
    Ok(())
}
