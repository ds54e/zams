//! Build this target with --release --no-run on 405dff43 before editing the solver.
//! Set CHORD_BASELINE to an absolute path to a saved copy of that executable. Run the
//! candidate with the same toolchain and profile under the machine's bench lock.
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_circuits_suite -- v0490_chord_depth_checkpoint_turbo:: --ignored --nocapture
use std::{hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{
    above,
    api::{AmsBridge, AmsDriverHandle, AmsSignalId, PhysTime, SvTick},
    fnv1a,
    linear::Backend,
    AnalogSolverBridge, BridgeCheckpoint, CircuitBuilder, Config, Method, Result, Simulator,
    Source, Threshold, FNV_OFFSET, GROUND,
};

const H: f64 = 1. / 1_048_576.;

fn config(osdi_workers: usize, chord_depth: u8) -> Config {
    Config {
        backend: Backend::Sparse,
        method: Method::TrBdf2,
        adaptive: false,
        initial_step: H,
        max_step: H,
        chord_depth,
        osdi_workers,
        ..Config::default()
    }
}

fn diodes(workers: usize, depth: u8, width: usize) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    b.set_newton_tolerances(1e-10, 1e-16, 1e-12)?;
    for i in 0..width {
        let v = b.node(&format!("v{i}"));
        let bias = (10. + (i % 16) as f64) * 1e-6;
        let load = b.node(&format!("load{i}"));
        b.diode(v, GROUND, 1e-6, 0.026);
        b.resistor(v, load, 100.);
        b.resistor(load, GROUND, 100.);
        b.capacitor(load, GROUND, H / 1000.);
        b.current(
            GROUND,
            v,
            Source::Pwl(vec![(0., bias), (128. * H, bias + 3e-6)]),
        );
    }
    let mut cfg = config(workers, depth);
    cfg.reduced_newton = true;
    Simulator::new(b.build()?, cfg, vec![], true)
}

fn chord_trace(workers: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    for depth in 1..=4 {
        let mut sim = diodes(workers, depth, 16)?;
        for _ in 0..16 {
            let (step, _) = sim.step(16. * H)?;
            bits.extend([
                step.middle.to_bits(),
                step.end.to_bits(),
                sim.trajectory_hash,
                sim.stats.rejected,
            ]);
            for row in [
                &step.first[..],
                &step.stage,
                &step.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                assert!(row.iter().all(|v| v.is_finite()));
                bits.extend(row.iter().map(|x| x.to_bits()));
            }
        }
        let solves = sim.circuit.newton_timing().chord_solves;
        assert!(solves > 0, "depth {depth} did not exercise Jacobian reuse");
        bits.push(solves);
    }
    Ok(bits)
}

fn driver(slot: u32) -> AmsDriverHandle {
    AmsDriverHandle {
        net: AmsSignalId(slot as usize),
        ordinal: 1,
    }
}

fn island(part: u32, width: u32) -> Result<(Simulator, zams_solve::NortonPortId)> {
    let mut b = CircuitBuilder::new();
    let v = b.node("pad");
    b.resistor(v, GROUND, 1000.);
    b.diode(v, GROUND, 1e-14, 0.026);
    b.capacitor(v, GROUND, H / 1000.);
    b.current(GROUND, v, Source::Pwl(vec![(0., 525e-6), (8. * H, 25e-6)]));
    let port = b.norton_port_with_ramp(v, None, 1., 0., H)?;
    let guards = (0..width)
        .map(|i| {
            let slot = 16 + part * width + (i + width / 2) % width;
            above(
                v,
                Threshold::Absolute {
                    low: 0.25,
                    high: 0.4,
                },
                part,
                slot,
                driver(slot),
            )
        })
        .collect();
    Ok((
        Simulator::new(b.build()?, config(1, 4), guards, true)?,
        port,
    ))
}

fn bridge(workers: usize, groups: u32, width: u32) -> Result<AnalogSolverBridge> {
    let (sim, port) = island(0, width)?;
    let mut b = AnalogSolverBridge::new(sim, H / 2., 8)?;
    b.bind_norton_port(0, 0, port, driver(0))?;
    for group in 1..groups {
        let (sim, port) = island(group, width)?;
        let part = b.add_group(sim)?;
        b.bind_norton_port(part, group, port, driver(group))?;
    }
    // V1 binds the inner worker budget. Vary actual island concurrency while
    // keeping each nested solver's configuration identical on the wire.
    b.set_island_workers(workers)?;
    b.set_speculation_depth(4);
    b.stop_at(PhysTime::at(SvTick(16)))?;
    Ok(b)
}

fn cuts(workers: usize, resume: bool) -> Result<(Vec<u64>, Vec<u8>)> {
    const WIDTH: u32 = 33;
    let start = || bridge(workers, 8, WIDTH);
    let mut b = start()?;
    let mut bits = vec![];
    let mut wire = vec![];
    for k in [0, 3, 6, 12, 16] {
        let at = PhysTime::at(SvTick(k));
        b.seal(SvTick(k), at)?;
        let image = b.checkpoint()?;
        let offset = wire.len();
        image.write_to(&mut wire)?;
        let read = BridgeCheckpoint::read_from(&wire[offset..])?;
        assert_eq!(image.as_bytes(), read.as_bytes());
        if resume {
            b = start()?;
            b.restore_checkpoint(&read)?;
            // An interior cut replays a successor and increments a work counter.
            if k % 2 == 0 {
                assert_eq!(b.checkpoint()?.as_bytes(), read.as_bytes());
            }
        }
        if k == 0 {
            assert_eq!(b.open(SvTick(0))?.len(), 8 * (WIDTH as usize + 1));
        }
        bits.extend([b.committed_trajectory_hash(), b.event_hash()]);
        b.append_sealed_bits(&mut bits);
    }
    Ok((bits, wire))
}

fn damaged_images() -> Result<()> {
    let mut b = bridge(1, 1, 33)?;
    let saved = b.checkpoint()?;
    let bytes = saved.as_bytes();
    for end in 0..bytes.len() {
        assert!(
            BridgeCheckpoint::read_from(&bytes[..end]).is_err(),
            "prefix {end}"
        );
    }
    let mut bad = bytes.to_vec();
    bad[10] ^= 1;
    assert!(BridgeCheckpoint::read_from(&bad[..]).is_err());

    // Keep a different live state so a partial restore is observable.
    b.open(SvTick(0))?;
    b.seal(SvTick(2), PhysTime::at(SvTick(2)))?;
    let before = b.checkpoint()?;
    let mut rejects = |mut body: Vec<u8>| -> Result<()> {
        body.extend(fnv1a(FNV_OFFSET, &body).to_le_bytes());
        let image = BridgeCheckpoint::read_from(&body[..])?;
        let mut reject = || b.restore_checkpoint(&image).unwrap_err().to_string();
        assert_eq!(reject(), reject());
        assert_eq!(before.as_bytes(), b.checkpoint()?.as_bytes());
        Ok(())
    };

    // V1 header, one producer, no sequences, finite stop, one group.
    let body = &bytes[..bytes.len() - 8];
    let producers = 10 + 8 + 16 + 4 * 8;
    let sequences = producers + 16;
    let groups = sequences + 8 + 1 + 16;
    let blob = groups + 8 + 16 + 8;
    let nested = blob + 8;
    assert!(bytes[nested..].starts_with(Simulator::ANALOG_CHECKPOINT_MAGIC));
    let pending = nested + u64::from_le_bytes(bytes[blob..nested].try_into().unwrap()) as usize + 1;
    let delivered = pending + 8 + 33 * 82 + 106; // logic records and one Norton sample
    let trailer = delivered + 8 + 3 * 8;
    assert!(body[trailer..].starts_with(b"LOOKAHD1"));
    for offset in [
        producers,
        sequences,
        groups,
        blob,
        nested,
        pending,
        delivered,
        trailer + 8,
    ] {
        let mut bad = body.to_vec();
        bad[offset..offset + 8].copy_from_slice(&u64::MAX.to_le_bytes());
        rejects(bad)?;
        rejects(body[..offset + 7].to_vec())?;
    }
    let mut bad = body.to_vec();
    bad[producers - 16..producers].fill(0xff); // event total would overflow
    rejects(bad)?;
    let mut bad = body.to_vec();
    bad[pending + 8 + 64] ^= 1; // registered slot, wrong driver ordinal
    rejects(bad)?;
    let mut bad = body.to_vec();
    bad[pending + 8 + 32..pending + 8 + 40].copy_from_slice(&f64::NAN.to_le_bytes());
    rejects(bad)?;
    Ok(())
}

#[test]
fn chord_and_checkpoint_zero_ulp() -> Result<()> {
    let chord = chord_trace(1)?;
    let (bits, bytes) = cuts(1, true)?;
    assert_eq!(bits, cuts(1, false)?.0);
    for workers in [4, 8] {
        assert_eq!(chord, chord_trace(workers)?);
        let (actual, wire) = cuts(workers, true)?;
        assert_eq!(bits, actual);
        assert_eq!(bytes, wire);
        assert_eq!(bits, cuts(workers, false)?.0);
    }
    damaged_images()
}

fn measure() -> Result<([u128; 4], Vec<u8>)> {
    let mut sim = diodes(1, 4, 128)?;
    let saved = sim.snapshot()?;
    let mut dest = bridge(1, 1, 2048)?;
    let b = bridge(1, 1, 2048)?;
    let image = b.checkpoint()?;
    dest.restore_checkpoint(&image)?;
    let start = Instant::now();
    for _ in 0..8 {
        sim.restore(&saved)?;
        sim.advance(128. * H)?;
        black_box(&sim.x);
    }
    let chord = start.elapsed().as_nanos();
    assert!(sim.circuit.newton_timing().chord_solves > 0);
    let start = Instant::now();
    for _ in 0..64 {
        black_box(b.checkpoint()?);
    }
    let capture = start.elapsed().as_nanos();
    let start = Instant::now();
    for _ in 0..64 {
        black_box(BridgeCheckpoint::read_from(image.as_bytes())?);
    }
    let read = start.elapsed().as_nanos();
    let start = Instant::now();
    for _ in 0..64 {
        dest.restore_checkpoint(&image)?;
    }
    let restore = start.elapsed().as_nanos();
    assert_eq!(dest.checkpoint()?.as_bytes(), image.as_bytes());
    let mut witness = image.as_bytes().to_vec();
    for x in sim.x.iter() {
        witness.extend(x.to_bits().to_le_bytes());
    }
    Ok(([chord, capture, read, restore], witness))
}

fn sample(exe: &Path) -> ([u128; 5], Vec<u8>) {
    let output = Command::new(exe)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "v0490_chord_depth_checkpoint_turbo::paired_release_benchmark",
            "--nocapture",
        ])
        .env("CHORD_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    // Match the timing line independently of the libtest progress banner.
    let header = output
        .stdout
        .windows(6)
        .position(|w| w == b"TIMES ")
        .unwrap();
    let mut lines = output.stdout[header + 6..].splitn(2, |&b| b == b'\n');
    let mut ns = std::str::from_utf8(lines.next().unwrap())
        .unwrap()
        .split_whitespace();
    let [chord, capture, read, restore] =
        std::array::from_fn(|_| ns.next().unwrap().parse::<u128>().unwrap());
    let len = ns.next().unwrap().parse::<usize>().unwrap();
    (
        [chord, capture, read, restore, capture + read + restore],
        lines.next().unwrap()[..len].to_vec(),
    )
}

#[test]
#[ignore = "paired release benchmark with 405dff43"]
fn paired_release_benchmark() -> Result<()> {
    if std::env::var_os("CHORD_SAMPLE").is_some() {
        use std::io::Write;
        let ([chord, capture, read, restore], mut bytes) = measure()?;
        // Pipe all words and images to the parent outside the timed interval.
        for workers in [1, 4, 8] {
            let (bits, wire) = cuts(workers, true)?;
            bytes.extend(wire);
            for word in chord_trace(workers)?.into_iter().chain(bits) {
                bytes.extend(word.to_le_bytes());
            }
        }
        println!("TIMES {chord} {capture} {read} {restore} {}", bytes.len());
        std::io::stdout().lock().write_all(&bytes).unwrap();
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let Some(base) = std::env::var_os("CHORD_BASELINE") else {
        println!(
            "Standalone ns [chord, capture, read, restore] = {:?}",
            measure()?.0
        );
        return Ok(());
    };
    let mut pairs = Vec::new();
    for i in 0..7 {
        let before = || sample(Path::new(&base));
        let after = || sample(&current);
        let ((a, reference), (b, actual)) = if i % 2 == 0 {
            (before(), after())
        } else {
            let candidate = after();
            (before(), candidate)
        };
        assert_eq!(reference.len(), actual.len());
        if let Some(i) = reference.iter().zip(actual).position(|(&a, b)| a != b) {
            panic!("405dff43 differs at byte {i}");
        }
        pairs.push((a, b));
    }
    for (j, label) in ["chord_depth", "capture", "read", "restore", "bridge total"]
        .iter()
        .enumerate()
    {
        let ratio = |(a, b): &([u128; 5], [u128; 5])| a[j] as f64 / b[j] as f64;
        pairs.sort_by(|x, y| ratio(x).total_cmp(&ratio(y)));
        let (a, b) = pairs[3];
        println!(
            "{label} median pair 405dff43 {:.6} ms -> candidate {:.6} ms ({:.3}×)",
            a[j] as f64 / 1e6,
            b[j] as f64 / 1e6,
            ratio(&pairs[3])
        );
    }
    Ok(())
}
