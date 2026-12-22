//! Contract pins and deterministic malformed-input qualification.
use std::{collections::BTreeMap, fs, io, path::Path, process::Command};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[path = "support/mutations.rs"]
mod mutations;
#[path = "support/test_dir.rs"]
mod test_dir;

struct Scratch(std::path::PathBuf);
impl Scratch {
    fn new() -> Self {
        Self(test_dir::create("contract"))
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

// These readers share private types with the binary. Run only its four
// parser properties, without pulling simulator-dependent tests into this gate.
#[test]
fn circuit_parsers() {
    let output = Command::new(env!("CARGO"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args([
            "test",
            "--offline",
            "--locked",
            "--bin",
            "zams",
            "--",
            "parser_cases::",
        ])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success() && log.contains("4 passed"),
        "{log}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../src/bin/bench/vacask/raw.rs"]
mod raw;

mod robustness {
    use super::*;
    use std::io::Cursor;
    use zams_cli::{
        campaign::*,
        pdk_install::{Engine, OsdiBundleManifest},
        xwf2,
    };

    use mutations::{reject, Rng};
    impl Rng {
        fn flip(&mut self, bytes: &mut [u8]) {
            bytes[self.index(bytes.len())] ^= 1 << self.index(8);
        }
    }
    fn waveform() -> Vec<u8> {
        let mut bytes = Vec::new();
        let mut w = xwf2::Writer::new(&mut bytes, &["time_s".into(), "v(out)".into()]).unwrap();
        for i in 0..64 {
            w.row(&[i as f64, -(i as f64) / 10.]).unwrap();
        }
        w.finish().unwrap();
        bytes
    }

    #[test]
    fn frozen_zwf_round_trip() {
        let bytes = waveform();
        assert_eq!(&bytes[..8], b"ZAMSWF2\0");
        assert_eq!(&bytes[bytes.len() - 8..], b"XWF2MET!");
        let mut reader = xwf2::Reader::open(Cursor::new(bytes)).unwrap();
        assert_eq!(reader.labels(), ["time_s", "v(out)"]);
        assert_eq!(reader.run_rows(0).unwrap(), 0..64);
        assert_eq!(reader.rows(), 64);
        assert_eq!(reader.run_count(), 1);
        for (i, t) in reader.samples(0, 0..64).unwrap().iter().enumerate() {
            assert_eq!(t.to_bits(), (i as f64).to_bits());
        }
        for (i, v) in reader.samples(1, 0..64).unwrap().iter().enumerate() {
            assert_eq!(v.to_bits(), (-(i as f64) / 10.).to_bits());
        }
    }

    #[test]
    fn zwf_and_raw_lengths() {
        let mut rng = Rng(0x2505);
        let zwf = waveform();
        let raw_plot = |points: usize, width: usize| {
            let mut s = format!(
                "Flags: real\nNo. Variables: {width}\nNo. Points: {points}\n\
                 Variables:\n0 time time\n1 v(out) voltage\nBinary:\n"
            )
            .into_bytes();
            s.extend([0; 32]);
            s
        };
        let raw = raw_plot(2, 2);
        assert_eq!(raw::raw(&raw, "time").unwrap().len(), 2);
        for i in 0..1000 {
            let mut data = zwf.clone();
            let n = data.len();
            match i % 4 {
                0 => data.truncate(rng.index(n)),
                1 => rng.flip(&mut data[36..n - 40]),
                2 => rng.flip(&mut data[n - 40..]),
                _ => {
                    let offset = 8 + 4 * rng.index(3);
                    data[offset..offset + 4].copy_from_slice(&(u32::MAX - i).to_le_bytes());
                }
            }
            reject(i as usize, &data, || {
                let mut reader = xwf2::Reader::open(Cursor::new(&data))?;
                for col in 0..2 {
                    reader.samples(col, 0..reader.rows())?;
                }
                io::Result::Ok(())
            });
            let mut data = raw.clone();
            match i % 5 {
                0 => data.truncate(rng.index(raw.len())),
                1 => data = raw_plot(usize::MAX - rng.index(256), 2),
                2 => data = raw_plot(2, usize::MAX - rng.index(256)),
                3 => data[rng.index(raw.len() - 32)] = 0xff,
                _ => data.resize(raw.len() + 1 + rng.index(256), 0),
            }
            reject(i as usize, &data, || raw::raw(&data, "time"));
        }
    }

    // One group, two columns, one run. Locate the blocks from the original
    // index so a damaged offset or size never controls the test's own slices.
    fn corrupt_waveforms() {
        use zams_solve::{fnv1a, FNV_OFFSET};
        let wave = waveform();
        assert!(wave.len() <= 1024);
        let footer = wave.len() - 32;
        let run = footer - 16;
        let word = |i| u64::from_le_bytes(wave[i..i + 8].try_into().unwrap()) as usize;
        let index = word(footer);
        let header = word(index);
        assert_eq!(index + 2 * 36, run);
        let repair_meta = |data: &mut [u8]| {
            let hash = fnv1a(FNV_OFFSET, &data[..header]);
            let hash = fnv1a(hash, &data[run..run + 8]);
            let hash = fnv1a(hash, &data[footer..footer + 24]);
            data[run + 8..footer].copy_from_slice(&hash.to_le_bytes());
        };
        let mut data = wave.clone();
        repair_meta(&mut data);
        assert_eq!(wave, data);
        for n in [0, 1_000_000_000, u32::MAX] {
            for at in [8, 12, 16] {
                let mut data = wave.clone();
                data[at..at + 4].copy_from_slice(&n.to_le_bytes());
                repair_meta(&mut data);
                assert!(xwf2::Reader::open(Cursor::new(data)).is_err(), "{at}: {n}");
            }
            for at in [footer, footer + 8, footer + 16] {
                let mut data = wave.clone();
                data[at..at + 8].copy_from_slice(&u64::from(n).to_le_bytes());
                repair_meta(&mut data);
                assert!(xwf2::Reader::open(Cursor::new(data)).is_err(), "{at}: {n}");
            }
        }
        // Valid metadata checksum, invalid first run. Must reach run_rows.
        data[run] = 1;
        repair_meta(&mut data);
        let mut reader = xwf2::Reader::open(Cursor::new(data)).unwrap();
        assert!(reader.run_rows(0).is_err());

        let repair = |data: &mut [u8], start, end| {
            let hash = fnv1a(FNV_OFFSET, &data[start..end]);
            data[end..end + 8].copy_from_slice(&hash.to_le_bytes());
        };
        for col in 0..2 {
            let entry = index + col * 36;
            let block = word(entry);
            let end = if col == 0 { word(index + 36) } else { index };
            let mut data = wave.clone();
            repair(&mut data, entry, entry + 28);
            repair(&mut data, block, end - 8);
            assert_eq!(data, wave);
            let reject_block = |data| {
                let mut reader = xwf2::Reader::open(Cursor::new(data)).unwrap();
                assert!(reader.samples(col, 0..64).is_err());
            };
            for n in [0, 1, 8, 1_000_000_000, u32::MAX] {
                let mut data = wave.clone();
                data[entry..entry + 8].copy_from_slice(&u64::from(n).to_le_bytes());
                repair(&mut data, entry, entry + 28);
                reject_block(data);
                let mut data = wave.clone();
                data[entry + 8..entry + 12].copy_from_slice(&n.to_le_bytes());
                repair(&mut data, entry, entry + 28);
                reject_block(data);
            }
            // The one-group directory still fits, but the decompressed byte
            // planes now disagree with the claimed row count.
            let mut short = wave.clone();
            short[footer + 8..footer + 16].copy_from_slice(&63_u64.to_le_bytes());
            repair_meta(&mut short);
            let mut reader = xwf2::Reader::open(Cursor::new(short)).unwrap();
            assert!(reader.samples(col, 0..63).is_err());

            // XOR mode, zero literals and an impossible first LZ4 match.
            let mut bad_match = wave.clone();
            bad_match[block..block + 4].copy_from_slice(&[2, 0, 0, 0]);
            repair(&mut bad_match, block, end - 8);
            reject_block(bad_match);
            for tag in 4..=u8::MAX {
                let mut data = wave.clone();
                data[block] = tag;
                repair(&mut data, block, end - 8);
                reject_block(data);
            }
            // Recognized decimal codec with an out-of-range scale.
            data[block..block + 2].copy_from_slice(&[3, 10]);
            repair(&mut data, block, end - 8);
            reject_block(data);
        }
    }

    #[test]
    fn every_waveform_prefix() {
        let wave = waveform();
        for end in 0..wave.len() {
            assert!(
                xwf2::Reader::open(Cursor::new(&wave[..end])).is_err(),
                "{end}"
            );
        }
    }

    fn ledger_fixture(dir: &Path) -> (CampaignFingerprint, [PointFingerprint; 1], Vec<Trial>) {
        let fp = CampaignFingerprint {
            binary_identity: "fixture".into(),
            analysis_kind: "dc".into(),
            solver_flags: BTreeMap::new(),
            settings: BTreeMap::new(),
            base_seed: 7,
            variation_mode: "all".into(),
            metric_names: vec!["v(out)".into()],
            start_mode: StartMode::Cold,
        };
        let points = [PointFingerprint::compute(&[], &[], "tt", 27., &BTreeMap::new()).unwrap()];
        let trials: Vec<_> = (0..CHUNK_TRIALS)
            .map(|i| Trial {
                status: if i == CHUNK_TRIALS - 1 {
                    TrialStatus::SolverFailed {
                        code: -3,
                        message: "no convergence Δ".into(),
                    }
                } else {
                    TrialStatus::Ok
                },
                metric_bits: vec![match i {
                    0 => (-0.0_f64).to_bits(),
                    1 => 0x7ff8_0000_0000_0042,
                    _ => (i as f64).to_bits(),
                }],
            })
            .collect();
        let mut campaign = Campaign::open(dir, &fp, &points, false).unwrap();
        campaign.append(0, 0, &trials).unwrap();
        campaign.close().unwrap();
        (fp, points, trials)
    }

    const HEADER: usize = 40;

    #[test]
    fn ledger_round_trip_and_every_prefix() {
        let root = Scratch::new();
        let dir = root.0.join("campaign");
        let (fp, points, trials) = ledger_fixture(&dir);
        let path = dir.join("trials.zlg");
        let first = fs::read(&path).unwrap().len();
        let mut campaign = Campaign::open(&dir, &fp, &points, true).unwrap();
        let mut second = trials.clone();
        second.reverse();
        campaign.append(0, 1, &second).unwrap();
        campaign.close().unwrap();
        let ledger = fs::read(&path).unwrap();
        for end in 0..=ledger.len() {
            fs::write(&path, &ledger[..end]).unwrap();
            let result = Campaign::open(&dir, &fp, &points, true);
            if end < HEADER {
                assert!(matches!(
                    result,
                    Err(CampaignError::Corrupt { offset: 0, .. })
                ));
                continue;
            }
            // Only incomplete final appends may be discarded, including a
            // partial length word, message, metric or digest.
            let campaign = result.unwrap();
            let kept = if end == ledger.len() {
                end
            } else if end >= first {
                first
            } else {
                HEADER
            };
            assert_eq!(campaign.recovered_bytes(), (end - kept) as u64, "{end}");
            assert_eq!(
                campaign.reader().chunk(0, 0),
                (end >= first).then_some(trials.as_slice())
            );
            assert_eq!(
                campaign.reader().chunk(0, 1),
                (end == ledger.len()).then_some(second.as_slice())
            );
            campaign.close().unwrap();
            assert_eq!(fs::read(&path).unwrap(), &ledger[..kept], "{end}");
        }
    }

    fn corrupt_ledgers() {
        use zams_cli::pdk_install::sha256_bytes;
        let root = Scratch::new();
        let dir = root.0.join("campaign");
        let (fp, points, _) = ledger_fixture(&dir);
        let path = dir.join("trials.zlg");
        let ledger = fs::read(&path).unwrap();
        assert!(ledger.len() <= 1024);
        let reject_record = |mut data: Vec<u8>, expected: &str| {
            let end = data.len() - 32;
            let digest = sha256_bytes(&data[HEADER..end]);
            data[end..].copy_from_slice(&digest);
            fs::write(&path, &data).unwrap();
            match Campaign::open(&dir, &fp, &points, true) {
                Err(CampaignError::Corrupt { offset, reason }) => {
                    assert_eq!(offset, HEADER as u64);
                    assert_eq!(reason, expected);
                }
                Err(e) => panic!("unexpected ledger error: {e}"),
                Ok(_) => panic!("expected {expected}"),
            }
        };
        // Framing includes the length, point digest, point index, chunk ID
        // and trial count. The point lookup happens only after digest verification.
        const POINT: usize = HEADER + 4 + 32;
        const COUNT: usize = POINT + 8;
        const STATUS: usize = COUNT + 2;
        for n in [1_000_000_000_u32, u32::MAX] {
            let mut data = ledger.clone();
            data[HEADER..HEADER + 4].copy_from_slice(&n.to_le_bytes());
            reject_record(data, "invalid record length");
            let mut data = ledger.clone();
            data[POINT..POINT + 4].copy_from_slice(&n.to_le_bytes());
            reject_record(data, "unknown point index");
        }
        let mut data = ledger.clone();
        data.push(0);
        let len = (data.len() - HEADER) as u32;
        data[HEADER..HEADER + 4].copy_from_slice(&len.to_le_bytes());
        reject_record(data, "record length disagrees with payload");

        for byte in 0..=u8::MAX {
            for (at, valid, reason) in [
                (COUNT, CHUNK_TRIALS as u8, "invalid trial count"),
                (STATUS + 1, 1, "invalid metric count"),
            ] {
                if byte != valid {
                    let mut data = ledger.clone();
                    data[at] = byte;
                    reject_record(data, reason);
                }
            }
            if byte > 1 {
                let mut data = ledger.clone();
                data[STATUS] = byte;
                reject_record(data, "invalid trial status");
            }
        }
        let mut data = ledger;
        let message = STATUS + (CHUNK_TRIALS - 1) * 11 + 1 + 4 + 2;
        data[message] = 0xff;
        reject_record(data, "invalid solver message");
    }

    #[test]
    fn repaired_checksums_and_allocation_guards() {
        // Keep allocator regressions isolated from the harness. Even an
        // untouched gigabyte reservation exceeds the Linux address-space cap.
        #[cfg(target_os = "linux")]
        if std::env::var_os("TORTURE_RLIMIT").is_none() {
            let output = Command::new("sh")
                .args(["-c", r#"ulimit -v 262144 && exec "$@""#, "sh"])
                .arg(std::env::current_exe().unwrap())
                .args([
                    "--exact",
                    "robustness::repaired_checksums_and_allocation_guards",
                ])
                .env("TORTURE_RLIMIT", "1")
                .output()
                .unwrap();
            assert!(
                output.status.success()
                    && String::from_utf8_lossy(&output.stdout).contains("1 passed"),
                "{output:?}"
            );
            return;
        }
        corrupt_waveforms();
        corrupt_ledgers();
    }

    #[test]
    fn ledger_and_manifest() {
        let mut rng = Rng(0x2506);
        let root = Scratch::new();
        let dir = root.0.join("campaign");
        let (fp, points, _) = ledger_fixture(&dir);
        let path = dir.join("trials.zlg");
        let ledger = fs::read(&path).unwrap();
        let entries = [Engine::Bsim4, Engine::Psp103, Engine::Bsim3].map(|engine| {
            format!(
                r#"{{"name":"{}","sha256":"{}"}}"#,
                engine.filename(),
                "a".repeat(64)
            )
        });
        let manifest = format!(
            r#"{{"schema":"zams.osdi-bundle/1","target":"linux-x86_64","entries":[{}]}}"#,
            entries.join(",")
        );
        OsdiBundleManifest::parse(&manifest).unwrap();
        for i in 0..1000 {
            let mut data = ledger.clone();
            // Torn final appends are recoverable. Truncate only the fixed header.
            match i % 5 {
                0 => data.truncate(rng.index(40)),
                1 => rng.flip(&mut data[..40]),
                2 => data[40..44].copy_from_slice(&(u32::MAX - i as u32).to_le_bytes()),
                _ => rng.flip(&mut data[44..]),
            }
            fs::write(&path, &data).unwrap();
            reject(i, &data, || {
                match Campaign::open(&dir, &fp, &points, true) {
                    Err(e @ CampaignError::Corrupt { .. }) => Err(e),
                    Err(e) => panic!("unexpected ledger error: {e}"),
                    Ok(c) => Ok(c),
                }
            });

            let s = match i % 4 {
                0 => manifest[..rng.index(manifest.len())].into(),
                1 => manifest.replace("linux-x86_64", &format!("\\uD800{i}")),
                2 => manifest.replace(&"a".repeat(64), &format!("{}λ{i}", rng.perturb("aaaa"))),
                _ => format!("{}]", rng.perturb(&manifest)),
            };
            reject(i, &s, || OsdiBundleManifest::parse(&s));
        }
    }
}

mod complexity {
    use super::*;
    use std::{
        fmt::Write,
        time::{Duration, Instant},
    };

    fn nested(n: usize, spectre: bool) -> String {
        let mut deck = String::new();
        if spectre {
            deck.push_str("simulator lang=spectre\n");
            for i in 0..n {
                writeln!(deck, "subckt c{i} (p)").unwrap();
            }
            deck.push_str(&"ends\n".repeat(n));
            deck.push_str("V1 (a 0) vsource dc=1\nR1 (a 0) resistor r=1k\nbase dc\n");
        } else {
            deck.push_str("fixture\n");
            for i in 0..n {
                writeln!(deck, ".subckt c{i} p").unwrap();
            }
            deck.push_str(&".ends\n".repeat(n));
            deck.push_str(".op\n.end\n");
        }
        deck
    }

    fn cycle(n: usize) -> String {
        let mut deck = String::from("fixture\n.param");
        for i in 0..n {
            write!(deck, " p{i}=p{}", (i + 1) % n).unwrap();
        }
        deck.push_str("\nR1 a 0 {p0}\n.op\n.end\n");
        deck
    }

    // Write diagnostics to disk so a long cycle trace cannot fill a pipe.
    // Kill a stalled child even if the original quadratic behavior returns.
    fn measure(path: &Path, code: i32, expected: &str) -> Duration {
        let log = path.with_extension("log");
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.arg(path).stderr(fs::File::create(&log).unwrap());
        let start = Instant::now();
        let mut child = cmd.spawn().unwrap();
        let status = loop {
            if let Some(status) = child.try_wait().unwrap() {
                break status;
            }
            if start.elapsed() > Duration::from_secs(2) {
                child.kill().unwrap();
                child.wait().unwrap();
                panic!("timeout on {path:?}");
            }
            std::thread::sleep(Duration::from_millis(1));
        };
        let elapsed = start.elapsed();
        let stderr = fs::read_to_string(log).unwrap();
        assert_eq!(status.code(), Some(code), "{path:?}: {stderr}");
        assert!(stderr.contains(expected), "{path:?}: {stderr}");
        elapsed
    }

    #[test]
    fn spectre_accepts_64_levels() {
        let dir = Scratch::new();
        let path = dir.0.join("limit.scs");
        fs::write(&path, nested(64, true)).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg(path)
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
    }

    #[test]
    fn rejection_ladders() {
        let dir = Scratch::new();
        for (file, code, message, limit_ms) in [
            (
                "nested.scs",
                3,
                ":66: subcircuit definition nesting exceeds maximum depth 64",
                200,
            ),
            (
                "nested.sp",
                3,
                ":130: subcircuit definition depth exceeds limit of 128",
                1000,
            ),
            ("continuations.sp", 4, "expression syntax near", 1000),
            ("cycle.sp", 4, ".param dependency cycle", 1000),
        ] {
            let path = dir.0.join(file);
            let mut previous = None;
            for n in [1_000, 10_000, 100_000, 200_000] {
                let deck = match file {
                    "cycle.sp" => cycle(n),
                    "continuations.sp" => {
                        format!("fixture\nR1 a 0 1\n{}.op\n.end\n", "+ 1\n".repeat(n))
                    }
                    _ => nested(n, file.ends_with(".scs")),
                };
                fs::write(&path, deck).unwrap();
                // Median excludes a single cold start or scheduler outlier.
                let mut times = [(); 3].map(|_| measure(&path, code, message));
                times.sort();
                let elapsed = times[1];
                eprintln!("{file} n={n}: {elapsed:?}");
                assert!(
                    elapsed < Duration::from_millis(limit_ms),
                    "{file} n={n}: {times:?}"
                );
                if let Some(last) = previous {
                    let factor = if n == 200_000 { 3 } else { 15 };
                    assert!(
                        elapsed <= last * factor,
                        "{file} n={n}: {last:?} to {elapsed:?}"
                    );
                }
                previous = Some(elapsed);
            }
        }
    }
}

mod contract {
    use super::*;
    const DIVIDER: &str = "divider\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n";

    fn run(dir: &Path, args: &[&str], code: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(dir)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?}: {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }

    #[test]
    fn exit_codes_and_json_schemas() {
        let dir = Scratch::new();
        let d = &dir.0;
        fs::write(d.join("deck.sp"), DIVIDER).unwrap();
        fs::write(d.join("short.sp"), "short\nV1 a 0 1\nV2 a 0 2\n.op\n.end\n").unwrap();
        run(d, &["unknown"], 1);
        run(d, &["check", "--bogus"], 2);
        run(d, &["mc", "--min-yield", "bogus"], 2);
        for (args, code) in [
            (&["deck.sp", "--json"][..], 0),
            (&["--json"], 2),
            (&["absent.sp", "--json"], 3),
            (&["short.sp", "--json"], 4),
            (&["deck.sp", "--json", "-o", "absent/data.csv"], 5),
        ] {
            let j = json::parse(&run(d, args, code));
            assert_eq!(j["schema"].string(), "zams.result/1");
            assert_eq!(j["command"].string(), "batch");
            assert_eq!(j["diagnostics"].array().is_empty(), code == 0);
            if code == 0 {
                assert_eq!(j["runs"].array()[0]["analysis"].string(), "op");
            }
        }
        let doctor = json::parse(&run(
            d,
            &["pdk", "doctor", "--format", "json", "--dest", "missing"],
            1,
        ));
        assert_eq!(doctor["schema"].string(), "zams.pdk_doctor/1");
        assert_eq!(doctor["schema_version"].number(), 1.);
        assert_eq!(doctor["status"].string(), "fail");

        run(
            d,
            &[
                "pvt",
                "mc",
                "--campaign",
                "run",
                "--netlist",
                "deck.sp",
                "--runs",
                "16",
                "--seed",
                "7",
                "--analysis",
                "dc",
                "--probe",
                "v(out)",
            ],
            0,
        );
        let report = json::parse(&fs::read_to_string(d.join("run/report.json")).unwrap());
        assert_eq!(report["schema"].string(), "zams.campaign/1");
        assert_eq!(report["schema_version"].number(), 1.);
        assert_eq!(report["overall"]["metrics"].array()[0]["mean"].number(), 1.);
    }

    #[test]
    fn table_and_check_report_versions() {
        let dir = Scratch::new();
        let d = &dir.0;
        fs::write(d.join("deck.sp"), DIVIDER).unwrap();
        let table = json::parse(&run(
            d,
            &["dc", "deck.sp", "--probe", "v(out)", "--format", "json"],
            0,
        ));
        assert_eq!(table["schema_version"].number(), 1.);
        assert_eq!(table["columns"].array()[0].string(), "v(out)");
        assert_eq!(table["rows"].array()[0].array()[0].number(), 1.);

        fs::write(d.join("deck.sp"), DIVIDER.replace(".op", ".dc V1 0 2 2")).unwrap();
        fs::write(
            d.join("check.json"),
            r#"{"schema_version":2,"cases":[{"name":"divider","netlist":"deck.sp","analysis":"dc","golden_csv":"golden.csv"}]}"#,
        )
        .unwrap();
        for (reference, code, status) in [
            (None, 5, "INCONCLUSIVE"),
            (Some("source_value,v(out)\n0,0\n2,0\n"), 1, "FAIL"),
            (Some("source_value,v(out)\n0,0\n2,1\n"), 0, "PASS"),
        ] {
            if let Some(csv) = reference {
                fs::write(d.join("golden.csv"), csv).unwrap();
            }
            let output = run(d, &["check", "--manifest", "check.json", "--json"], code);
            // The test reader lacks null, used by check for unevaluated gates.
            let report = json::parse(&output.replace(":null", r#":"null""#));
            assert_eq!(report["schema_version"].number(), 1.);
            assert_eq!(report["cases"].array()[0]["status"].string(), status);
        }
    }

    #[test]
    fn v020_cross_os_replay() {
        let dir = Scratch::new();
        let d = &dir.0;
        let kit = d.join("model kit");
        fs::create_dir_all(kit.join("lib dir")).unwrap();
        fs::create_dir_all(kit.join("data dir")).unwrap();
        fs::write(d.join("flat.sp"), DIVIDER).unwrap();
        fs::write(
            d.join("case.sp"),
            "divider\n.include \"model kit\\main file.inc\"\n.op\n.end\n",
        )
        .unwrap();
        fs::write(
            kit.join("main file.inc"),
            ".lib 'lib dir\\corner fast.lib' TT\nV1 in 0 PWL(FILE=\"data dir\\my wave.txt\")\n",
        )
        .unwrap();
        fs::write(
            kit.join("lib dir/corner fast.lib"),
            ".lib tt\nR1 in out 1k\nR2 out 0 1k\n.endl tt\n",
        )
        .unwrap();
        fs::write(kit.join("data dir/my wave.txt"), "0 2\r\n1 2\r\n").unwrap();
        let golden = run(d, &["dc", "--netlist", "case.sp", "--probe", "v(out)"], 0);
        assert_eq!(golden.lines().last(), Some("1"));
        assert_eq!(golden, run(d, &["dc", "flat.sp", "--probe", "v(out)"], 0));
    }
}
