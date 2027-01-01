//! Build this target against 405dff43, save its release executable, then set
//! SHADOW_PROVE_BASELINE to that path when running --ignored --nocapture.
//! Times cover the full transient with and without eligible shadow devices
//! and the two estimators. Fixture setup and report I/O are outside the timers.
#[allow(dead_code)]
#[path = "support/dc_cells.rs"]
mod dc_cells;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

use std::{fs, path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::Backend,
    parse_netlist, parse_spice_str,
    prove::{prove, Outcome, Probability, ProveConfig, ProveReport, Tier},
    sar_zoom::{SarZoomConfig, SarZoomController},
    Circuit, CircuitBuilder, Config, Method, ReducedPreset, Result, Simulator,
};

const H: f64 = 1. / 32768.;
const DEVICES: usize = 6;

fn cell(dir: &Path, descriptor: &str) -> Result<Circuit> {
    // Use the repository MOS fixture and the six-transistor test builder.
    // Rename only descriptor labels in Cargo scratch. Route the sizing
    // input to rd so that each device keeps a private drain row.
    let model = include_str!("../../zams-osdi/tests/osdi_mock/mock_mos4.c")
        .replace("\"mos4\"", &format!("\"{descriptor}\""))
        .replace("\"w\"", "\"width\"")
        .replace("\"rd\"", "\"w\"");
    let source = dir.join(format!("{descriptor}.c"));
    let library = dir.join(format!("{descriptor}.osdi"));
    fs::write(&source, model).unwrap();
    // With all six mock channels off, the cross-coupled storage nodes
    // float at DC. Use the fixture’s gate-to-bulk leakage to bias both.
    native::compile(&source, &library, &["-DGATE_LEAKAGE"]);
    let mut deck = parse_spice_str(
        &format!("shadow cell\n.model sg13g2_lv_nmos_psp {descriptor}\n.model sg13g2_lv_pmos_psp {descriptor}"),
        None,
    )?;
    deck.libraries.push(library);
    let resistances = std::array::from_fn::<_, DEVICES, _>(|i| (i, "w", 10.));
    let mut c =
        dc_cells::transistor_cell(1, 12, Some(&deck))?.worker_clone_with_recipe(&resistances)?;
    c.set_reduced_preset(Some(ReducedPreset::Mx {
        reference_max_step: H,
    }));
    Ok(c)
}

fn shadow(c: &Circuit, workers: usize, steps: u32) -> Result<(u128, Vec<u64>)> {
    let mut sim = Simulator::new(
        c.clone(),
        Config {
            osdi_workers: workers,
            method: Method::Gear2,
            reduced_newton: true,
            backend: Backend::Sparse,
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut bits = vec![];
    let start = Instant::now();
    for i in 1..=steps {
        sim.advance(f64::from(i) * H)?;
        if i <= 12 || i == steps {
            bits.push(sim.time.to_bits());
            bits.extend(
                sim.x
                    .iter()
                    .chain(sim.accepted_charge())
                    .chain(sim.accepted_qdot())
                    .map(|x| x.to_bits()),
            );
            for id in 0..DEVICES {
                bits.extend(
                    sim.accepted_osdi_states(id)
                        .unwrap()
                        .iter()
                        .map(|x| x.to_bits()),
                );
            }
        }
    }
    let elapsed = start.elapsed().as_nanos();
    bits.push(sim.trajectory_digest().unwrap());
    let (g, c) = sim.circuit.transient_jacobians(sim.time, &sim.x)?;
    for id in 0..DEVICES {
        let pin = |name| sim.circuit.osdi_node(id, name).unwrap().0;
        // Only the 10 ohm contact and the gate overlap can stamp these
        // private off-diagonals, even when two devices share their drain.
        assert_eq!(g.get(pin("d"), pin("di")), -0.1);
        assert_eq!(c.get(pin("di"), pin("g")), -0.002);
    }
    for (row, residual) in sim
        .circuit
        .dc_residual(sim.time, &sim.x)?
        .into_iter()
        .enumerate()
    {
        assert!(residual.is_finite());
        bits.push(residual.to_bits());
        for col in 0..sim.x.len() {
            for x in [g.get(row, col), c.get(row, col)] {
                assert!(x.is_finite());
                bits.push(x.to_bits());
            }
        }
    }
    Ok((elapsed, bits))
}

fn diagnostics(path: &Path, steps: u32) -> String {
    let log = fs::read_to_string(path).unwrap();
    fs::remove_file(path).unwrap();
    // Discard only the clock readings. Keep device order and every bin.
    let mut lines = log.lines();
    let summary = lines.next().unwrap();
    let field = |line: &str, name: &str| -> u64 {
        line.split_whitespace()
            .filter_map(|s| s.split_once('='))
            .find(|(k, _)| *k == name)
            .unwrap()
            .1
            .parse()
            .unwrap()
    };
    let passes = field(summary, "eval_passes");
    assert!(passes > 0);
    assert_eq!(field(summary, "accepted"), u64::from(steps));
    assert_eq!(field(summary, "devices"), DEVICES as u64);
    assert_eq!(field(summary, "visits"), passes * DEVICES as u64);
    assert_eq!(field(summary, "private_calls"), passes * DEVICES as u64);
    let mut quiet = 0;
    for id in 0..DEVICES {
        let line = lines.next().unwrap();
        assert_eq!(field(line, "id"), id as u64);
        assert_eq!(field(line, "visits"), passes);
        quiet += field(line, "quiet2");
    }
    assert!(lines.next().is_none());
    assert_eq!(field(summary, "quiet2"), quiet);
    assert!(quiet > 0);
    log.split_whitespace()
        .filter(|s| !s.contains("_ns="))
        .collect::<Vec<_>>()
        .join(" ")
}

fn certificate(report: ProveReport) -> Vec<u64> {
    let Probability::Qualified { mixture, splitting } = report.probability() else {
        panic!("{report:?}");
    };
    assert_eq!(report.tier(), Tier::Verified);
    let mut bits = vec![report.ess_fraction().to_bits()];
    for estimate in [mixture, splitting] {
        let [lo, hi] = estimate.ci95().unwrap();
        assert!((0.0..=estimate.probability()).contains(&lo));
        assert!((estimate.probability()..=1.).contains(&hi));
        bits.extend([estimate.probability(), lo, hi].map(f64::to_bits));
    }
    bits
}

fn simulator(workers: usize) -> Result<Simulator> {
    Simulator::new(
        parse_netlist("R1 n 0 1k\nC1 n 0 1p")?,
        Config {
            osdi_workers: workers,
            method: Method::SpiceTrap,
            white_noise_seed: Some(42),
            ..Default::default()
        },
        vec![],
        true,
    )
}

// For Z > 0 the Box-Muller radius drops out. Count the two positive
// quadrants directly, without using the platform's trigonometric library.
fn sign_reference(seed: u64, stages: u64) -> Vec<u64> {
    fn mix(mut x: u64) -> u64 {
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        x ^ (x >> 31)
    }
    let runs = |domain| {
        std::array::from_fn::<_, 20, _>(|i| {
            let root = mix(seed ^ mix(2 * i as u64 + domain));
            let hits = (0..64u64)
                .filter(|&j| {
                    // Mixture reserves two uniforms, the full path and a noise
                    // seed. Splitting uses one initial offset and a seed per draw.
                    let index = if domain == 0 {
                        3 + j * (stages + 3)
                    } else {
                        2 + 2 * j
                    };
                    let key = mix(root.wrapping_add(index.wrapping_mul(0x9e37_79b9_7f4a_7c15)));
                    matches!(mix(key ^ 0x49a7_7bd3_4910_c863) >> 62, 0 | 3)
                })
                .count();
            hits as f64 / 64.
        })
    };
    let a = runs(0);
    // Equal nonzero weights give exactly one effective sample per hit.
    let mut bits = vec![(a.iter().sum::<f64>() / 20.).to_bits()];
    for samples in [a, runs(1)] {
        let p = samples.iter().sum::<f64>() / 20.;
        let ss = samples.iter().map(|x| (x - p) * (x - p)).sum::<f64>();
        let radius = 2.093_024_054 * (ss / 380.).sqrt();
        bits.extend([p, p - radius, p + radius].map(f64::to_bits));
    }
    bits
}

fn check_certificates(workers: usize) -> Result<()> {
    let sim = simulator(workers)?;
    let sar = SarZoomController::new(Default::default(), 0.6)?;
    let mut cfg = ProveConfig {
        seed: u64::MAX,
        population: 64,
        shifts: vec![vec![0., 1., -3.], vec![-0., -2., 4.]],
    };
    let report = prove(&sim, &sar, &cfg, |_, _, stage, z| {
        assert_eq!(stage, 0);
        Ok(if z > 0. {
            Outcome::Failed
        } else {
            Outcome::Safe
        })
    })?;
    assert_eq!(certificate(report), sign_reference(cfg.seed, 3));
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let err = prove(&sim, &sar, &cfg, |s, _, _, _| {
            s.circuit.dc_residual(s.time, &[bad])?;
            Ok(Outcome::Failed)
        })
        .unwrap_err();
        assert!(err
            .to_string()
            .contains("invalid DC residual evaluation point"));
        cfg.shifts[1][2] = bad;
        assert!(prove(&sim, &sar, &cfg, |_, _, _, _| unreachable!()).is_err());
        cfg.shifts[1][2] = 4.;
    }
    Ok(())
}

fn experiment(workers: usize, population: usize) -> Result<(u128, Vec<u64>)> {
    let sim = simulator(workers)?;
    let sar = SarZoomController::new(
        SarZoomConfig {
            n_bits: 16,
            always_zoom_lsb_bits: 16,
            ..Default::default()
        },
        0.6,
    )?;
    // Two apertures per bit. Most paths already have a verdict at the first
    // strobe. The others fork through both strata, including an odd tail.
    let cfg = ProveConfig {
        seed: 739,
        population,
        shifts: vec![vec![0.4; 32], vec![-0.25; 32]],
    };
    let start = Instant::now();
    let report = prove(&sim, &sar, &cfg, |s, sar, stage, z| {
        let decision = sar.step(|_| Ok(z > 0.))?.unwrap();
        assert_eq!(usize::from(decision.bit_index), 15 - stage);
        assert_ne!(s.config.white_noise_seed, Some(42));
        if stage == 0 && z.abs() < 0.5 {
            return Ok(Outcome::Continue {
                promising: decision.bit,
            });
        }
        Ok(if z > 0. {
            Outcome::Failed
        } else {
            Outcome::Safe
        })
    })?;
    let elapsed = start.elapsed().as_nanos();
    assert_eq!(sim.config.white_noise_seed, Some(42));
    Ok((elapsed, certificate(report)))
}

#[test]
fn shadow_and_proof_zero_ulp() -> Result<()> {
    let dir = native::build_dir();
    let path = dir.join("trace.log");
    let c = cell(&dir, "bsim4va")?;
    let other = cell(&dir, "mos4")?;
    let (_, reference) = shadow(&c, 1, 12)?;
    let (_, untracked) = shadow(&other, 1, 12)?;
    CircuitBuilder::set_osdi_shadow_log(path.clone())?;
    let mut expected = None;
    for workers in [1, 4, 8] {
        assert_eq!(untracked, shadow(&other, workers, 12)?.1);
        assert!(!path.exists());
        assert_eq!(reference, shadow(&c, workers, 12)?.1);
        let sample = (diagnostics(&path, 12), experiment(workers, 65)?.1);
        assert_eq!(expected.get_or_insert_with(|| sample.clone()), &sample);
        check_certificates(workers)?;
    }
    Ok(())
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_release_benchmark() -> Result<()> {
    if std::env::var_os("SHADOW_PROVE_SAMPLE").is_some() {
        let dir = native::build_dir();
        let c = cell(&dir, "bsim4va")?;
        let other = cell(&dir, "mos4")?;
        let path = dir.join("trace.log");
        CircuitBuilder::set_osdi_shadow_log(path.clone())?;
        shadow(&c, 1, 12)?;
        diagnostics(&path, 12);
        shadow(&other, 1, 12)?;
        assert!(!path.exists());
        experiment(1, 65)?;
        for workers in [1, 4, 8] {
            let (a, bits) = shadow(&c, workers, 4096)?;
            let log = diagnostics(&path, 4096);
            let (empty, plain) = shadow(&other, workers, 4096)?;
            assert!(!path.exists());
            let (b, report) = experiment(workers, 513)?;
            println!("SAMPLE {workers} {a} {empty} {b} {bits:?} {plain:?} {report:?} {log}");
        }
        return Ok(());
    }
    let base =
        std::env::var_os("SHADOW_PROVE_BASELINE").expect("path to the release test executable");
    let current = std::env::current_exe().unwrap();
    let sample = |path: &Path| {
        let out = Command::new(path)
            .args([
                "--ignored",
                "--exact",
                "paired_release_benchmark",
                "--nocapture",
            ])
            .env("SHADOW_PROVE_SAMPLE", "1")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout)
            .unwrap()
            .lines()
            .filter_map(|line| {
                let mut fields = line.strip_prefix("SAMPLE ")?.splitn(5, ' ');
                let workers = fields.next().unwrap().parse::<usize>().unwrap();
                let times = [(); 3].map(|_| fields.next().unwrap().parse::<u128>().unwrap());
                Some((workers, times, fields.next().unwrap().to_string()))
            })
            .collect::<Vec<_>>()
    };
    let mut results = std::collections::BTreeMap::new();
    let mut reference = None;
    for i in 0..7 {
        let mut pair = [Path::new(&base), &current];
        if i % 2 == 1 {
            pair.reverse();
        }
        let mut measurements = pair.map(sample);
        if i % 2 == 1 {
            measurements.reverse();
        }
        let [a, b] = measurements;
        assert_eq!((a.len(), b.len()), (3, 3));
        for ((w, before, x), (v, after, y)) in a.into_iter().zip(b) {
            assert_eq!(w, v);
            assert_eq!(x, y);
            assert_eq!(reference.get_or_insert(x), &y);
            for (j, task) in ["shadow", "empty", "prove"].into_iter().enumerate() {
                results.entry((w, task)).or_insert_with(Vec::new).push((
                    before[j],
                    after[j],
                    before[j] as f64 / after[j] as f64,
                ));
            }
        }
    }
    for ((w, task), mut pairs) in results {
        pairs.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (a, b, ratio) = pairs[pairs.len() / 2];
        println!(
            "{w}T {task} median pair {:.6} ms -> {:.6} ms ({ratio:.3}x)",
            a as f64 / 1e6,
            b as f64 / 1e6
        );
    }
    Ok(())
}
