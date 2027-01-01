#[path = "../support/test_dir.rs"]
mod test_dir;

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

const CACHE: &[&str] = &["--incremental", "--cache-dir", "cache"];
const VERIFY: &[&str] = &["--incremental", "--cache-dir", "cache", "--verify-cold"];

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        Self(test_dir::create("zams-sim-incremental"))
    }

    fn deck(&self, stimulus: &str) {
        fs::write(
            self.0.join("rc.sp"),
            format!(
                "RC transient
Vin in 0 {stimulus}
R1 in out 1k
C1 out 0 1p
.meas tran early find v(out) at=5n
.meas tran mean avg v(out) from=2n to=98n
.tran 100p 100n
.end
"
            ),
        )
        .unwrap();
    }

    fn run(&self, threads: &str, args: &[&str], success: bool) -> Output {
        self.invoke("sim", "v(in),v(out)", threads, args, success)
    }

    fn invoke(
        &self,
        cmd: &str,
        probes: &str,
        threads: &str,
        args: &[&str],
        success: bool,
    ) -> Output {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args([
                cmd,
                "--netlist",
                "rc.sp",
                "--probe",
                probes,
                "--threads",
                threads,
            ])
            .args(args)
            .output()
            .unwrap();
        assert_eq!(
            output.status.success(),
            success,
            "{cmd} {threads}T {args:?} {}",
            stderr(&output)
        );
        output
    }

    fn cuts(&self) -> Vec<(f64, PathBuf)> {
        self.cuts_before(100e-9)
    }

    fn cuts_before(&self, stop: f64) -> Vec<(f64, PathBuf)> {
        let mut cuts = Vec::new();
        let mut images = 0;
        for item in fs::read_dir(self.0.join("cache")).unwrap() {
            let path = item.unwrap().path();
            match path.extension().and_then(|ext| ext.to_str()) {
                Some("zsim") => {
                    let bytes = fs::read(&path).unwrap();
                    let time = f64::from_le_bytes(bytes[..8].try_into().unwrap());
                    assert!(time > 0. && time < stop);
                    assert!(path.with_extension("zprefix").is_file());
                    cuts.push((time, path));
                }
                Some("zprefix") => images += 1,
                _ => (),
            }
        }
        assert_eq!(images, cuts.len());
        assert!((1..=8).contains(&images));
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        cuts
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn stderr(output: &Output) -> &str {
    std::str::from_utf8(&output.stderr).unwrap()
}

fn field<'a>(output: &'a Output, name: &str) -> &'a str {
    stderr(output)
        .split_whitespace()
        .find_map(|token| token.strip_prefix(name))
        .unwrap_or_else(|| panic!("missing {name} in {}", stderr(output)))
}

fn check_resume(output: &Output, time: f64) {
    assert_eq!(
        field(output, "cache_hit="),
        if time > 0. { "true" } else { "false" }
    );
    assert_eq!(field(output, "prefix_time=").parse::<f64>().unwrap(), time);
    assert_eq!(field(output, "verify_cold_0_ulp="), "true");
}

fn check_preset_checkpoints(deck: &str, probes: &str, at: &str, work: [(u64, u64); 2]) {
    for (preset, expected) in ["ax", "mx"].into_iter().zip(work) {
        let dir = Fixture::new();
        fs::write(dir.0.join("rc.sp"), deck).unwrap();
        let run = |threads, args: &[&str]| {
            dir.invoke(
                "sim",
                probes,
                threads,
                &[&["--profile", "--preset", preset][..], args].concat(),
                true,
            )
        };
        // One independent 1T reference for every path, including the 4T runs.
        let plain = run("1", &[]);
        let hash = field(&plain, "trajectory_hash=");
        // Guard the ordinary path independently of checkpoint parity.
        // Count fresh searches separately from fixed-order updates.
        let check_work = |output: &Output| {
            let count = |key| field(output, key).parse::<u64>().unwrap();
            assert_eq!(
                (count("sparse_factors="), count("sparse_refactors=")),
                expected,
                "{preset}"
            );
        };
        check_work(&plain);
        for threads in ["1", "4"] {
            let exact = |output: &Output| {
                assert_eq!(
                    field(output, "trajectory_hash="),
                    hash,
                    "{preset} {threads}T"
                );
                assert_eq!(output.stdout, plain.stdout, "{preset} {threads}T");
            };
            if threads == "4" {
                let ordinary = run(threads, &[]);
                check_work(&ordinary);
                exact(&ordinary);
            }
            let saved = run(threads, &["--save-state", "state", "--save-at", at]);
            check_work(&saved);
            exact(&saved);
            for reader in ["1", "4"] {
                let restart = run(reader, &["--restart", "state"]);
                assert_eq!(field(&restart, "trajectory_hash="), hash);
                let (_, suffix) = std::str::from_utf8(&restart.stdout)
                    .unwrap()
                    .split_once('\n')
                    .unwrap();
                assert!(!suffix.is_empty() && plain.stdout.ends_with(suffix.as_bytes()));
            }

            let cache = format!("cache-{threads}");
            for hit in [false, true] {
                let sim = run(
                    threads,
                    &["--incremental", "--cache-dir", &cache, "--verify-cold"],
                );
                assert_eq!(field(&sim, "cache_hit="), hit.to_string());
                assert_eq!(field(&sim, "verify_cold_0_ulp="), "true");
                exact(&sim);
            }
        }
    }
}

#[test]
fn rl_checkpoint_and_incremental_match_cold_zero_ulp() {
    check_preset_checkpoints(
        include_str!("../../../../tests/fixtures/issues/2294/rl.sp"),
        "v(a),v(b),v(c),i(l2),i(v1)",
        "2.5n",
        [(1, 124), (1, 97)],
    );
}

#[test]
fn inverter_checkpoint_and_incremental_match_cold_zero_ulp() {
    check_preset_checkpoints(
        include_str!("../../../../tests/fixtures/issues/2294/inv.sp"),
        "v(a),v(b),v(c),v(d),v(e),v(f),v(vdd),i(v1),i(vdd)",
        "3n",
        [(189, 1378), (74, 1308)],
    );
}

#[test]
fn seeded_noise_clamp_checkpoint_matches_plain_zero_ulp() {
    let dir = Fixture::new();
    fs::write(
        dir.0.join("rc.sp"),
        include_str!("../../../../tests/fixtures/issues/970/clamp.sp"),
    )
    .unwrap();
    for preset in ["ax", "mx"] {
        let run = |threads, args: &[&str]| {
            dir.invoke(
                "sim",
                "v(a),v(p),i(vp)",
                threads,
                &[
                    &[
                        "--profile",
                        "--preset",
                        preset,
                        "--method",
                        "trbdf2",
                        "--noise-fmax",
                        "1meg",
                        "--noise-seed",
                        "123",
                    ][..],
                    args,
                ]
                .concat(),
                true,
            )
        };
        let plain = run("1", &[]);
        let hash = field(&plain, "trajectory_hash=");
        for threads in ["1", "4"] {
            if threads == "4" {
                let parallel = run(threads, &[]);
                assert_eq!(field(&parallel, "trajectory_hash="), hash);
                assert_eq!(parallel.stdout, plain.stdout);
            }
            // The first missing cross-step tangent changes the 54 ns sample.
            for at in ["52n", "54n"] {
                let saved = run(threads, &["--save-state", "state", "--save-at", at]);
                assert_eq!(field(&saved, "trajectory_hash="), hash);
                assert_eq!(saved.stdout, plain.stdout);
                let restart = run(threads, &["--restart", "state"]);
                assert_eq!(
                    field(&restart, "trajectory_hash="),
                    hash,
                    "{preset} {threads}T at {at}"
                );
                let (_, suffix) = std::str::from_utf8(&restart.stdout)
                    .unwrap()
                    .split_once('\n')
                    .unwrap();
                assert!(!suffix.is_empty() && plain.stdout.ends_with(suffix.as_bytes()));
                fs::remove_file(dir.0.join("state")).unwrap();
            }
        }
    }
}

#[test]
fn source_driven_charge_laws_restart_and_replay_at_one_and_four_threads() {
    for (wave, law) in [
        (
            "PULSE(0 1 10n 10n 1n 40n 100n)",
            "C1 a 0 C='100p*(1+0.5*v(a))'",
        ),
        ("SIN(0 1 10meg)", "C1 a 0 Q='100p*(v(a)+0.25*v(a)*v(a))'"),
        (
            "PWL(0 0 20n 1 50n 1 60n 0)",
            "B1 a 0 I='100p*(1+0.5*v(a))*ddt(v(a))'",
        ),
    ] {
        let dir = Fixture::new();
        let path = dir.0.join("rc.sp");
        let deck = format!(
            "Driven charge\nV1 a 0 {wave}\nR1 a o 1k\nC2 o 0 10p\n{law}\n.tran 1n 100n 0 500p\n.end\n"
        );
        fs::write(&path, &deck).unwrap();
        // The ideal drive masks the law at v(o). Its current observes dQ/dt.
        let probes = "v(o),i(V1)";
        let run = |cmd, threads, args: &[&str]| dir.invoke(cmd, probes, threads, args, true);
        let plain = run("sim", "1", &["--profile"]);
        let hash = field(&plain, "trajectory_hash=");
        // All three drives change over 15–16 ns. PULSE and PWL are flat over 30–31 ns.
        for ns in [15, 30] {
            let at = format!("{ns}n");
            for save_threads in ["1", "4"] {
                let state = format!("state-{at}-{save_threads}t");
                let saved = run(
                    "sim",
                    save_threads,
                    &["--profile", "--save-at", &at, "--save-state", &state],
                );
                assert_eq!(saved.stdout, plain.stdout);
                assert_eq!(field(&saved, "trajectory_hash="), hash);
                for threads in ["1", "4"] {
                    let restart = run("sim", threads, &["--profile", "--restart", &state]);
                    let resumed = std::str::from_utf8(&restart.stdout).unwrap();
                    let (_, suffix) = resumed.split_once('\n').unwrap();
                    // Header, then one sample per ns through 100 ns.
                    assert_eq!(resumed.lines().count(), 1 + 100 - ns);
                    assert!(plain.stdout.ends_with(suffix.as_bytes()));
                    assert_eq!(field(&restart, "trajectory_hash="), hash);
                }
            }
        }
        for threads in ["1", "4"] {
            for hit in [false, true] {
                let sim = run("sim", threads, &[VERIFY, &["--profile"]].concat());
                assert_eq!(sim.stdout, plain.stdout);
                assert_eq!(field(&sim, "trajectory_hash="), hash);
                assert_eq!(field(&sim, "cache_hit="), hit.to_string());
                assert_eq!(field(&sim, "verify_cold_0_ulp="), "true");
                let check = run("check", threads, VERIFY);
                let report = String::from_utf8(check.stdout).unwrap();
                assert!(report.contains(&format!("cache_hit={hit}")), "{report}");
                assert!(report.contains("cold 0 ULP=true"), "{report}");
            }
        }
        fs::write(path, deck.replace("100p*", "101p*")).unwrap();
        let stale = dir.invoke("sim", probes, "1", &["--restart", "state-15n-4t"], false);
        assert_eq!(stale.status.code(), Some(3), "{}", stderr(&stale));
        assert!(stale.stdout.is_empty() && stderr(&stale).contains("mismatch"));
        let edit = run("sim", "4", VERIFY);
        check_resume(&edit, 0.);
        assert_ne!(edit.stdout, plain.stdout);
    }
}

#[test]
fn measurement_cache_ignores_source_locations_but_keeps_coordinates() {
    for mode in ["sim", "check"] {
        let dir = Fixture::new();
        dir.deck("PWL(0 0 1n 1 83n 1 84n 0.5)");
        let original = fs::read_to_string(dir.0.join("rc.sp")).unwrap();
        let run = |path: &str, deck: &str, hit: bool| {
            fs::write(dir.0.join(path), deck).unwrap();
            let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
            command
                .current_dir(&dir.0)
                .args([mode, "--netlist", path, "--probe", "v(out)"])
                .args(VERIFY);
            if mode == "check" {
                command.args(["--prefix-time", "10n", "--json"]);
            } else {
                command.args(["--json"]);
            }
            let out = command.output().unwrap();
            assert!(out.status.success(), "{mode}: {}", stderr(&out));
            let json = std::str::from_utf8(&out.stdout).unwrap();
            assert!(json.contains(&format!(r#""cache_hit":{hit}"#)), "{json}");
            assert!(json.contains(r#""verify_cold_0_ulp":true"#), "{json}");
        };
        run("rc.sp", &original, false);
        run("rc.sp", &original.replace("Vin", "* comment\nVin"), true);
        run("copy.sp", &original, true);
        run("copy.sp", &original.replace("at=5n", "at=6n"), false);
    }
}

#[test]
fn late_edit_reuses_latest_valid_endpoint_and_matches_uninterrupted_run_at_1t_and_4t() {
    let mut outputs = Vec::new();
    for threads in ["1", "4"] {
        let dir = Fixture::new();
        dir.deck("PWL(0 0 1n 1 83n 1 84n 0.5)");
        let initial = dir.run(threads, CACHE, true);
        assert_eq!(field(&initial, "cache_hit="), "false");
        let cuts = dir.cuts();
        assert_eq!(cuts.len(), 8);
        let expected = cuts.iter().rev().find(|(t, _)| *t < 83e-9).unwrap().0;
        assert!(expected > 70e-9 && cuts.last().unwrap().0 > 84e-9);

        dir.deck("PWL(0 0 1n 1 83n 1 84n 0.25)");
        let warm = dir.run(threads, &[VERIFY, &["--profile"]].concat(), true);
        check_resume(&warm, expected);
        assert_eq!(field(&warm, "checkpoints_saved="), "1");
        assert_ne!(initial.stdout, warm.stdout);
        let fresh = dir.run(threads, &["--profile"], true);
        assert_eq!(warm.stdout, fresh.stdout);
        assert_eq!(
            field(&warm, "trajectory_hash="),
            field(&fresh, "trajectory_hash=")
        );
        assert!(
            field(&warm, "accepted=").parse::<usize>().unwrap()
                < field(&fresh, "accepted=").parse::<usize>().unwrap()
        );
        for name in ["early = ", "mean = "] {
            let measurement = |out: &Output| {
                stderr(out)
                    .lines()
                    .find(|s| s.starts_with(name))
                    .unwrap()
                    .to_owned()
            };
            assert_eq!(measurement(&warm), measurement(&fresh));
        }
        let latest = dir.cuts().last().unwrap().0;
        assert!(latest > expected);
        let again = dir.run(threads, CACHE, true);
        assert_eq!(
            field(&again, "prefix_time=").parse::<f64>().unwrap(),
            latest
        );
        assert_eq!(again.stdout, fresh.stdout);
        outputs.push(warm.stdout);
    }
    assert_eq!(outputs[0], outputs[1]);
}

#[test]
fn earlier_edit_falls_back_and_a_change_before_the_first_cut_forces_cold() {
    let dir = Fixture::new();
    dir.deck("PWL(0 0 1n 1 39n 1 40n 0.5)");
    let initial = dir.run("1", VERIFY, true);
    check_resume(&initial, 0.);
    let expected = dir
        .cuts()
        .into_iter()
        .rev()
        .find(|(t, _)| *t < 39e-9)
        .unwrap()
        .0;
    dir.deck("PWL(0 0 1n 1 39n 1 40n 0.25)");
    let earlier = dir.run("1", VERIFY, true);
    check_resume(&earlier, expected);
    assert_eq!(earlier.stdout, dir.run("1", &[], true).stdout);

    dir.deck("PWL(0 0 1n 0.9 39n 1 40n 0.25)");
    let miss = dir.run("1", VERIFY, true);
    check_resume(&miss, 0.);
    assert_eq!(miss.stdout, dir.run("1", &[], true).stdout);
    assert_eq!(dir.cuts().len(), 8);
}

#[test]
fn pending_line_arrivals_reuse_the_latest_cut_but_nearby_source_edits_do_not() {
    let dir = Fixture::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1067/delay.sp");
    let path = dir.0.join("rc.sp");
    fs::write(&path, deck).unwrap();
    let cold = dir.run("1", VERIFY, true);
    check_resume(&cold, 0.);
    assert_eq!(field(&cold, "checkpoints_saved="), "8");
    let cuts = dir.cuts_before(60e-6);
    assert_eq!(cuts.len(), 8);
    let latest = cuts[7].0;
    let warm = dir.run("1", VERIFY, true);
    check_resume(&warm, latest);
    assert_eq!(field(&warm, "checkpoints_saved="), "0");
    assert_eq!(warm.stdout, cold.stdout);

    // The prefix still ends on the same flat PWL segment. The new source
    // corner inside max_step can change the step preceding the cut.
    let edge = latest + 0.01e-6;
    let edited = deck.replace("40u 1)", &format!("40u 1 {edge:.17e} 1 57u 0)"));
    fs::write(path, edited).unwrap();
    let changed = dir.run("1", VERIFY, true);
    check_resume(&changed, cuts[6].0);
    assert_eq!(changed.stdout, dir.run("1", &[], true).stdout);
}

#[test]
fn pulse_starting_exactly_at_a_cut_requires_a_strictly_earlier_checkpoint() {
    let dir = Fixture::new();
    dir.deck("PULSE(0 1 92n 1n 1n 3n 200n)");
    dir.run("1", CACHE, true);
    let mut cuts = dir.cuts();
    let (edge, _) = cuts.pop().unwrap();
    dir.deck(&format!("PULSE(0 1 {edge:.17e} 1n 1n 3n 200n)"));
    let warm = dir.run("1", VERIFY, true);
    check_resume(&warm, cuts.last().unwrap().0);
    assert_eq!(warm.stdout, dir.run("1", &[], true).stdout);
}

#[test]
fn pulse_edit_replays_accepted_wave_and_skips_a_damaged_checkpoint() {
    let dir = Fixture::new();
    let wave = ["--wave-out", "out.xwf", "--wave-grid", "accepted", "--json"];
    dir.deck("PULSE(0 1 92n 1n 1n 3n 200n)");
    dir.run("1", &[CACHE, &wave].concat(), true);
    let mut cuts = dir.cuts();
    let (_, latest) = cuts.pop().unwrap();
    fs::write(latest.with_extension("zprefix"), b"broken").unwrap();
    dir.deck("PULSE(0 2 92n 1n 1n 3n 200n)");
    let hit = dir.run("1", &[VERIFY, &wave].concat(), true);
    check_resume(&hit, cuts.last().unwrap().0);
    let report = std::str::from_utf8(&hit.stdout).unwrap();
    assert!(
        report.contains(r#""cache_hit":true"#) && report.contains(r#""verify_cold_0_ulp":true"#)
    );
    let warm = fs::read(dir.0.join("out.xwf")).unwrap();
    dir.run("1", &wave, true);
    assert_eq!(warm, fs::read(dir.0.join("out.xwf")).unwrap());
}

#[test]
fn verify_cold_rejects_a_one_ulp_prefix_error_with_a_valid_checksum() {
    let dir = Fixture::new();
    dir.deck("PWL(0 0 1n 1 92n 1 93n 0.5)");
    dir.run("1", CACHE, true);
    let (_, path) = dir.cuts().pop().unwrap();
    let mut bytes = fs::read(&path).unwrap();
    // Skip the header and measurements, then change the first probe by one ULP.
    let state_len = u64::from_le_bytes(bytes[24..32].try_into().unwrap()) as usize;
    bytes[32 + state_len + 1 + 8] ^= 1;
    bytes.truncate(bytes.len() - 64);
    fs::write(&path, &bytes).unwrap();
    bytes.extend(
        zams_osdi::OsdiLibrary::file_sha256(&path)
            .unwrap()
            .as_bytes(),
    );
    fs::write(path, bytes).unwrap();

    let failure = dir.run("1", &[VERIFY, &["--json"]].concat(), false);
    assert!(
        stderr(&failure).contains("--verify-cold mismatch"),
        "{failure:?}"
    );
    assert!(stderr(&failure).contains("verify_cold_0_ulp=false"));
    assert!(String::from_utf8_lossy(&failure.stdout).contains(r#""status":"ERROR""#));
}

#[test]
fn invalid_incremental_arguments_fail_before_loading_the_deck() {
    let dir = Fixture::new();
    for (args, expected) in [
        (vec!["--incremental"], "requires --cache-dir"),
        (vec!["--verify-cold"], "requires --incremental"),
        (
            vec!["--incremental", "--cache-dir", "--verify-cold"],
            "missing value",
        ),
        (vec!["--incremental", "--incremental"], "repeated option"),
        (
            vec![
                "--incremental",
                "--cache-dir",
                "cache",
                "--prefix-time",
                "1n",
            ],
            "unknown option",
        ),
        (
            vec!["--incremental", "--cache-dir", "cache", "--restart", "file"],
            "cannot be combined",
        ),
    ] {
        let output = dir.run("1", &args, false);
        assert!(stderr(&output).contains(expected), "{args:?} {output:?}");
        assert!(output.stdout.is_empty());
    }
}
