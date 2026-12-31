//! Copy this file into a checkout of 106c1645 and build the reference executable
//! with `cargo test --offline --locked --release -p zams-solve --test v0490_checkpoint_io_turbo --no-run`.
//! Save that executable as `$CARGO_TARGET_DIR/v0490-106c1645` or set
//! `CHECKPOINT_BASELINE` to its path. Run the following in the candidate checkout.
//! ```sh
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//!     --test v0490_checkpoint_io_turbo -- --ignored --nocapture --test-threads=1
//! ```
//! Without a reference executable the same command profiles the current build.
use std::{
    fs::{self, OpenOptions},
    hint::black_box,
    io::{Read, Seek},
    path::{Path, PathBuf},
    process::Command,
    time::Instant,
};
use zams_solve::{fnv1a, CircuitBuilder, Config, Method, Result, Simulator, FNV_OFFSET, GROUND};

const CONTEXT: &[u8] = b"\0cut\xff";
const STEP: f64 = 1. / 1_048_576.;

fn rc(nodes: usize, workers: usize) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let mut prev = GROUND;
    for i in 0..nodes {
        let node = b.node(&format!("rc{i}"));
        b.resistor(node, if i % 16 == 0 { GROUND } else { prev }, 1024.);
        b.capacitor(node, GROUND, STEP * (1 + i % 4) as f64);
        b.ic(node, (i % 31) as f64 / 16. - 1.);
        prev = node;
    }
    Simulator::new(
        b.build()?,
        Config {
            osdi_workers: workers,
            method: Method::Gear2,
            initial_step: STEP,
            max_step: STEP,
            ..Config::default()
        },
        vec![],
        false,
    )
}

fn populated(nodes: usize, workers: usize) -> Result<Simulator> {
    let mut sim = rc(nodes, workers)?;
    for _ in 0..3 {
        sim.step(1.)?;
    }
    Ok(sim)
}

fn save(sim: &Simulator) -> Result<Vec<u8>> {
    let mut bytes = vec![];
    sim.save_analog_with_context(&mut bytes, CONTEXT)?;
    Ok(bytes)
}

// Complete save_analog_with_context output from 106c1645 for populated(2, 1).
// Includes the original fingerprints, controller history, context and checksum.
fn legacy() -> Vec<u8> {
    unhex(concat!(
        "5a414d53434b50001277de8a00bfa4b5a9b203a5dcf4bb260100000000000000",
        "f13aed8897a920a30214214275bc9d3e00000000000000f07f02000000000000",
        "008bc65e780dfcefbfe48b029c1d00eebf02000000000000008bc65e780dfcaf",
        "bee48b029c1d00bebe020000000000000099805daafefb503f70aac3c5fdbe0f",
        "bf0102000000000000008bc65e780dfcafbee48b029c1d00bebe000000000000",
        "000000000000000000000000000000000000000000000000000000d246dcc8d0",
        "ab9c3e000000000000f03f020000000000000000000000000000000000000000",
        "0000000000000000000000000000000000000000000000000000000178c6b0e1",
        "41b08b3e02000000000000005917706c29feefbf278acecf0d00eebf02000000",
        "000000005917706c29feafbe278acecf0d00bebe0200000000000000632bd020",
        "db97773e02000000000000005d6d997e37ffefbf171896e30500eebf02000000",
        "000000005d6d997e37ffafbe171896e30500bebe78c6b0e141b08b3e02000000",
        "000000005917706c29feefbf278acecf0d00eebf02000000000000005917706c",
        "29feafbe278acecf0d00bebe0000000000000000030000000000000000000000",
        "0000000000000000000000000000000000000000632bd020db97773e00000000",
        "0000000000000000000000000000000000000000000000000000000005000000",
        "0000000000637574fff8fe8535110395ea",
    ))
}

fn unhex(hex: &str) -> Vec<u8> {
    (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect()
}

// Rev 3.1 changes only the parameter fingerprint, inserts a length-prefixed
// SOLVPOL2 record before the caller context, and updates the checksum.
fn baseline() -> Vec<u8> {
    let mut image = legacy();
    image[16..24].copy_from_slice(&unhex("a33f07a5137cc4f4"));
    image.splice(
        508..508,
        unhex(concat!(
            "9900000000000000534f4c56504f4c320004002d431cebe2361a3f11ea2d8199",
            "97713d3a8c30e28e79453e0000000000000000b03e000000000000f03f000000",
            "0000000000000000000000000000000001000000000000000000000000000000",
            "004812095ecfa4ad9623aa7ffb6a4c972205a16c943532d8eb494b7b89b12d0f",
            "2ee3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b8",
            "55",
        )),
    );
    image[682..].copy_from_slice(&unhex("a3208d3f1ebccc56"));
    image
}

fn seal(image: &mut [u8]) {
    let (body, checksum) = image.split_last_chunk_mut::<8>().unwrap();
    *checksum = fnv1a(FNV_OFFSET, body).to_le_bytes();
}

// The worker count is part of the v1 configuration contract. Check it and
// the checksum first, then compare every other byte across worker budgets.
fn normalized(mut bytes: Vec<u8>, workers: usize) -> Vec<u8> {
    let (body, checksum) = bytes.split_last_chunk::<8>().unwrap();
    assert_eq!(&body[24..32], &(workers as u64).to_le_bytes());
    assert_eq!(*checksum, fnv1a(FNV_OFFSET, body).to_le_bytes());
    bytes.truncate(bytes.len() - 8);
    bytes[24..32].fill(0);
    bytes
}

fn continued(nodes: usize, workers: usize) -> Result<[Vec<u8>; 2]> {
    let mut live = populated(nodes, workers)?;
    let bytes = save(&live)?;
    let mut dest = rc(nodes, workers)?;
    assert_eq!(dest.restart_analog_with_context(bytes.as_slice())?, CONTEXT);
    assert!(save(&dest)? == bytes);
    live.step(1.)?;
    dest.step(1.)?;
    assert_eq!(dest.trajectory_digest(), live.trajectory_digest());
    let after = save(&dest)?;
    assert!(after == save(&live)?);
    Ok([normalized(bytes, workers), normalized(after, workers)])
}

#[test]
fn byte_exact_restart_and_rejection() -> Result<()> {
    let original = baseline();
    let mut live = populated(2, 1)?;
    assert_eq!(save(&live)?, original);
    let mut short = [0; 512];
    assert!(live
        .save_analog_with_context(&mut short[..], CONTEXT)
        .is_err());
    assert_eq!(&short, &original[..short.len()]);

    let mut dest = rc(2, 1)?;
    // Both the magic and the first vector cross short reads.
    let fragments = original[..3].chain(&original[3..69]).chain(&original[69..]);
    assert_eq!(dest.restart_analog_with_context(fragments)?, CONTEXT);
    assert_eq!(save(&dest)?, original);
    live.step(1.)?;
    dest.step(1.)?;
    let before = save(&dest)?;
    assert_eq!(before, save(&live)?);
    assert_ne!(before, original);

    let mut reject = |bad: &[u8]| -> Result<()> {
        assert!(
            dest.restart_analog(bad).is_err(),
            "accepted {} bytes",
            bad.len()
        );
        assert_eq!(save(&dest)?, before, "failed restart changed live state");
        Ok(())
    };
    reject(&legacy())?;
    for cut in 0..original.len() {
        reject(&original[..cut])?;
        let mut damaged = original.clone();
        damaged[cut] ^= 0x80;
        reject(&damaged)?;
        // A valid checksum over a short body must still fail at the decoder.
        if cut >= 8 {
            damaged.truncate(cut);
            seal(&mut damaged);
            reject(&damaged)?;
        }
    }

    // Re-sign impossible lengths to exercise dimension, span and count checks
    // including lengths which would wrap an unchecked byte multiplication.
    for offset in [
        57, 81, 105, 130, 203, // x, q, qdot, truncation, delta
        260, 284, 308, 324, 348, 380, 404, // previous and both history samples
        428, 508, 669, // probe count, SOLVPOL2 and caller context
    ] {
        for length in [u64::MAX, (1 << 61) + 2] {
            let mut bad = original.clone();
            bad[offset..offset + 8].copy_from_slice(&length.to_le_bytes());
            seal(&mut bad);
            reject(&bad)?;
        }
    }
    for (offset, value) in [
        (24, 4), // workers
        (65, f64::NAN.to_bits()),
        (219, f64::INFINITY.to_bits()),
        (227, u64::MAX), // Trap turn count
        (235, 2),        // modal padding on an ordinary row
        (428, 1),        // one probe would consume the mandatory stats
    ] {
        let mut bad = original.clone();
        bad[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
        seal(&mut bad);
        reject(&bad)?;
    }
    let mut trailing = original.clone();
    trailing.push(0);
    seal(&mut trailing);
    reject(&trailing)?;
    live.step(1.)?;
    dest.step(1.)?;
    assert_eq!(save(&dest)?, save(&live)?);

    // Include a partial final RC chain, multiple read buffers and full stencils.
    assert!(continued(4099, 1)? == continued(4099, 4)?);
    Ok(())
}

fn profile(path: &Path) -> Result<[u128; 3]> {
    let sim = populated(50_000, 1)?;
    let mut dest = rc(50_000, 1)?;
    let reference = save(&sim)?;
    let (body, checksum) = reference.split_last_chunk::<8>().unwrap();
    let mut file = OpenOptions::new()
        .create_new(true)
        .read(true)
        .write(true)
        .open(path)
        .unwrap();
    // Warm file cache, including the writer's flush and the reader's checksum.
    // File setup, truncation, seek, and the independent FNV check are separate.
    let mut samples = [vec![], vec![], vec![]];
    for round in 0..10 {
        file.rewind().unwrap();
        file.set_len(0).unwrap();
        let start = Instant::now();
        sim.save_analog_with_context(&mut file, CONTEXT)?;
        let write = start.elapsed();
        file.rewind().unwrap();
        let start = Instant::now();
        let context = dest.restart_analog_with_context(&mut file)?;
        let read = start.elapsed();
        assert_eq!(context, CONTEXT);
        assert_eq!(dest.trajectory_digest(), sim.trajectory_digest());
        let start = Instant::now();
        let hash = fnv1a(FNV_OFFSET, black_box(body));
        let verify = start.elapsed();
        assert_eq!(hash.to_le_bytes(), *checksum);
        if round != 0 {
            for (times, elapsed) in samples.iter_mut().zip([write, read, verify]) {
                times.push(elapsed.as_nanos());
            }
        }
    }
    assert!(save(&dest)? == reference);
    assert!(fs::read(path).unwrap() == reference);
    Ok(samples.map(|mut times| {
        times.sort_unstable();
        times[times.len() / 2]
    }))
}

fn sample(binary: &Path, path: &Path) -> ([u128; 3], Vec<u8>) {
    let output = Command::new(binary)
        .args([
            "--ignored",
            "--exact",
            "paired_checkpoint_benchmark",
            "--nocapture",
        ])
        .env("CHECKPOINT_SAMPLE", path)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let mut fields = text.split_once("TIMES ").unwrap().1.split_whitespace();
    let bytes = fs::read(path).unwrap();
    fs::remove_file(path).unwrap();
    (
        std::array::from_fn(|_| fields.next().unwrap().parse().unwrap()),
        bytes,
    )
}

#[test]
#[ignore = "paired 50k-node release benchmark"]
fn paired_checkpoint_benchmark() -> Result<()> {
    if let Some(path) = std::env::var_os("CHECKPOINT_SAMPLE") {
        let [write, read, verify] = profile(Path::new(&path))?;
        println!("TIMES {write} {read} {verify}");
        return Ok(());
    }
    let path = std::env::temp_dir().join(format!("checkpoint-{}.bin", std::process::id()));
    let base = std::env::var_os("CHECKPOINT_BASELINE")
        .map(PathBuf::from)
        .or_else(|| {
            let path = PathBuf::from(std::env::var_os("CARGO_TARGET_DIR")?).join("v0490-106c1645");
            path.is_file().then_some(path)
        });
    let Some(base) = base else {
        let times = profile(&path)?;
        println!(
            "Standalone 50k nodes, {} bytes, median save/load/FNV ms {:?} (set CHECKPOINT_BASELINE for pairs)",
            fs::metadata(&path).unwrap().len(),
            times.map(|ns| ns as f64 / 1e6)
        );
        fs::remove_file(path).unwrap();
        return Ok(());
    };
    let current = std::env::current_exe().unwrap();
    let mut results = [vec![], vec![]];
    for i in 0..5 {
        let run = |path_bin| sample(path_bin, &path);
        let ((before, a), (after, b)) = if i % 2 == 0 {
            (run(&base), run(&current))
        } else {
            let new = run(&current);
            (run(&base), new)
        };
        assert!(a == b, "50k-node image changed");
        if i == 0 {
            println!(
                "50k nodes, {} identical bytes, 5 pairs of 9 warm file samples",
                a.len()
            );
        }
        for (j, times) in results.iter_mut().enumerate() {
            times.push((before[j], after[j], before[j] as f64 / after[j] as f64));
        }
    }
    for (name, mut times) in ["save", "load"].into_iter().zip(results) {
        times.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (before, after, ratio) = times[times.len() / 2];
        println!(
            "{name} median pair: 106c1645 {:.6} ms -> optimized {:.6} ms ({ratio:.3}x)",
            before as f64 / 1e6,
            after as f64 / 1e6
        );
    }
    Ok(())
}
