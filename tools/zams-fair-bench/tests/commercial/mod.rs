use super::*;
use std::fmt::Write;

#[cfg(unix)]
mod sparse_lu;

const MESH: &str = "emir_rc_mesh_1k";
const SRAM: &str = "sram_array_bank";
const BUCK: &str = "pmic_buck_switch";
const MIXER: &str = "rf_mixer_twotone";
const BUS: &str = "coupled_bus_rlc";
const DECKS: [&str; 5] = [MESH, SRAM, BUCK, MIXER, BUS];
const PEX: &str = "pex_rc_mesh_3d";
const GRID: &str = "power_grid_emir_mesh";
const RF: &str = "rf_coupled_rlc_bus";
const ENGINES: [&str; 3] = [PEX, GRID, RF];

// Analytic fixtures exercise the gates independently of the deck generator.
// The bad traces preserve coverage, edge count and direction.
fn trace(name: &str, bad: bool) -> String {
    use std::f64::consts::TAU;
    let (n, stop) = match name {
        MESH | SRAM => (400, 8e-9),
        BUCK => (2400, 24e-6),
        MIXER => (1024, 1e-6),
        BUS => (600, 6e-9),
        PEX => (200, 2e-9),
        GRID => (400, 4e-9),
        RF => (750, 3e-9),
        _ => unreachable!(),
    };
    let extra = if name == GRID { ",v(bounce)" } else { "" };
    let mut csv = format!("time_s,v(out){extra}\n");
    for i in 0..=n {
        let t = f64::from(i) / f64::from(n);
        let v = match name {
            MESH if (60..210).contains(&i) => 0.954,
            MESH if bad && i == 350 => 1.004, // late ringing
            MESH => 1.,
            SRAM if i < 106 => 1.2,
            SRAM if bad && i > 300 => 0.1, // failed retention
            SRAM => 0.,
            BUCK if i < 50 => 0.,
            BUCK => {
                let drift = if bad && i > 2300 { 0.05 } else { 0. };
                2.18 + drift + 0.18 * (24. * TAU * t).sin()
            }
            MIXER => {
                let tone = |bin: f64| (bin * TAU * t).sin();
                let product = if bad { 0. } else { 0.025 };
                0.43 + 0.09 * tone(10.) + 0.08 * tone(13.) + product * (tone(3.) - tone(23.))
                    - 0.014 * tone(20.)
            }
            BUS if i >= 217 => 1.,
            BUS if !bad && (60..80).contains(&i) => 0.18,
            BUS => 0.,
            PEX if i < 33 => 0.,
            PEX if i < 61 => 0.94,
            PEX if bad => 0.98,
            PEX => 1.,
            GRID if (57..134).contains(&i) => 0.973,
            GRID if (207..322).contains(&i) => 0.945,
            GRID => 1.,
            RF if !bad && (80..110).contains(&i) => 0.2,
            RF if i < 285 => 0.,
            RF if i < 335 => 1.18,
            RF if i < 385 => 0.96,
            RF => 1.,
            _ => unreachable!(),
        };
        if name == GRID {
            let bounce = if bad { 0. } else { (1. - v) * 0.64 };
            writeln!(csv, "{},{v},{bounce}", t * stop).unwrap();
        } else {
            writeln!(csv, "{},{v}", t * stop).unwrap();
        }
    }
    csv
}

fn fixture() -> Fixture {
    let f = Fixture::new();
    for name in DECKS.into_iter().chain(ENGINES) {
        let data = trace(name, false);
        f.write(&format!("{name}-1.csv"), &data);
        f.write(&format!("{name}-4.csv"), data);
    }
    f
}

fn replay(f: &Fixture) -> Command {
    replay_suite(f, "commercial")
}

fn replay_suite(f: &Fixture, suite: &str) -> Command {
    let mut cmd = f.cli();
    cmd.args([
        "--suite",
        suite,
        "--reference",
        "A",
        "--csv",
        "A",
        "1",
        "{workload}-1.csv",
        "--csv",
        "B",
        "4",
        "{workload}-4.csv",
    ]);
    cmd
}

#[test]
fn suite_and_output_validation_preserve_core_defaults() {
    let f = Fixture::new();
    let mut core = f.imports();
    core.args(BUDGET);
    let implicit = success(&mut core);
    assert_eq!(success(core.args(["--suite", "core"])), implicit);
    assert!(implicit.0.contains(r#""suite":"core""#));
    assert!(!implicit.1.contains(MESH));
    for (args, reason) in [
        (&["--suite", "other"][..], "--suite"),
        (&["--suite", "core", "--suite", "commercial"], "duplicate"),
        (&["--markdown", "a", "--markdown-out", "b"], "duplicate"),
        (&["--markdown-out", "a", "--json", "a"], "distinct"),
    ] {
        failure(f.imports().args(args), reason);
    }
    failure(f.imports().args(["--suite", "commercial"]), "{workload}");
    failure(replay(&f).args(["--netlist", "deck.sp"]), "commercial");
    failure(replay(&f).args(["--probe", "v(wrong)"]), "v(out)");
}

#[test]
fn identical_replays_render_byte_for_byte_with_host_and_aws_provenance() {
    let f = fixture();
    let mut cmd = replay(&f);
    cmd.args(["--max-ps", "0"])
        .env("AWS_REGION", "region-1")
        .env("AWS_INSTANCE_TYPE", "mock.large")
        .env("AWS_AVAILABILITY_ZONE", "region-1a");
    let (json, md) = success(&mut cmd);
    assert_eq!(success(&mut cmd), (json.clone(), md.clone()));
    assert!(json.starts_with(r#"{"schema":"zams.fair-bench/1","reference":"A","#));
    assert!(json.contains(r#""suite":"commercial""#));
    assert!(json.contains(r#""aws_instance_type":"mock.large""#));
    for key in [
        "cpu_model",
        "available_parallelism",
        "region-1a",
        "mock.large",
        std::env::consts::ARCH,
    ] {
        assert!(json.contains(key) && md.contains(key), "{key}");
    }
    for field in [
        r#""accuracy_gate":"PASS""#,
        r#""binary_sha256":null"#,
        r#""rms_mv":0,"crossings":"#,
        r#""max_crossing_ps":0,"codes":null"#,
        r#""paired_speedup":null"#,
    ] {
        assert_eq!(json.matches(field).count(), 10, "{field}");
    }
    assert_eq!(md.matches("| PASS |").count(), 10);
    for name in DECKS {
        assert_eq!(json.matches(&format!(r#""workload":"{name}""#)).count(), 2);
        assert!(md.contains(&format!("## {name}\n")));
    }
    cmd.args(["--json", "out.json", "--markdown-out", "leader board.md"]);
    assert_eq!(success(&mut cmd), (String::new(), String::new()));
    assert_eq!(fs::read_to_string(f.0.join("out.json")).unwrap(), json);
    assert_eq!(fs::read_to_string(f.0.join("leader board.md")).unwrap(), md);
    failure(&mut cmd, "writing out.json");
}

fn rejected(cmd: &mut Command, f: &Fixture, reason: &str) {
    failure(
        cmd.args(["--json", "failed.json", "--markdown-out", "failed.md"]),
        reason,
    );
    assert!(!f.0.join("failed.json").exists() && !f.0.join("failed.md").exists());
}

#[test]
fn engines_check_deck_identity_and_both_grid_rails() {
    let f = fixture();
    let run = || replay_suite(&f, "v0430-engines");
    failure(run().args(["--netlist", "deck.sp"]), "v0430-engines");
    let (a, md) = success(&mut run());
    assert_eq!(a.matches(r#""deck_sha256":"#).count(), 6);
    assert_eq!(md.matches("| PASS |").count(), 6);
    assert!(md.contains("55.0000 mV worst IR drop and 35.2000 mV peak ground bounce"));
    assert!((number(&a, "ground_bounce_mv") - 35.2).abs() < 1e-10);
    let compare = || {
        let mut cmd = run();
        cmd.args(["--baseline-json", "a.json"]);
        cmd
    };
    f.write("a.json", &a);
    let (b, md) = success(&mut compare());
    assert_eq!(b.matches("rms_mv_delta").count(), 6);
    for name in ENGINES {
        assert!(md.contains(&format!("| {name} | B |")));
        let file = format!("{name}-1.csv");
        f.write(&file, trace(name, true));
        rejected(
            &mut compare(),
            &f,
            &format!("{name} FAIL: A: waveform failed workload envelope"),
        );
        f.write(&file, trace(name, false));
    }
    let grid = trace(GRID, false);
    f.write(
        &format!("{GRID}-4.csv"),
        grid.replacen(",1,0\n", ",1,0.001\n", 1),
    );
    rejected(&mut compare(), &f, "power_grid_emir_mesh FAIL: B: max mV");
    rejected(compare().args(["--max-mv", "2"]), &f, "RMS mV");
    f.write(&format!("{GRID}-4.csv"), grid.replace("v(bounce)", "v(g)"));
    rejected(&mut compare(), &f, "missing signal v(bounce)");
    f.write(
        "a.json",
        a.replace(r#""deck_sha256":""#, r#""deck_sha256":"bad"#),
    );
    rejected(&mut compare(), &f, "deck SHA-256 mismatch");
}

#[test]
fn all_identifies_core_failures_before_running_commercial_decks() {
    let f = Fixture::new();
    f.write("core-1.csv", GOLD);
    f.write("core-4.csv", SHIFT);
    let mut cmd = f.cli();
    cmd.args(["--suite", "all", "--reference", "A"])
        .args(["--csv", "A", "1", "{workload}-1.csv"])
        .args(["--csv", "B", "4", "{workload}-4.csv"]);
    rejected(&mut cmd, &f, "core FAIL: B: max mV");
}

#[test]
fn baseline_pairs_repeated_case_names_by_workload_and_requires_every_deck() {
    let f = fixture();
    let (a, _) = success(&mut replay(&f));
    f.write("previous.json", &a);
    let mut cmd = replay(&f);
    cmd.args(["--baseline-json", "previous.json"]);
    let (json, md) = success(&mut cmd);
    let summary = json.split_once(r#""delta_summary":"#).unwrap().1;
    let table = md.split_once("## A/B Delta Summary").unwrap().1;
    let mut rows = table.lines().filter(|s| s.starts_with("| ")).skip(1);
    for name in DECKS {
        for case in ["A", "B"] {
            assert!(summary.contains(&format!(r#""workload":"{name}","name":"{case}""#)));
            assert_eq!(
                rows.next().unwrap(),
                format!("| {name} | {case} | — | — | — | — | 0 | 0 | 0 |")
            );
        }
    }
    assert!(rows.next().is_none());
    // Drop both cases of the last deck while preserving valid JSON.
    let (prefix, _) = a.rsplit_once(r#",{"name":"A""#).unwrap();
    f.write("previous.json", format!("{prefix}]}}"));
    rejected(&mut cmd, &f, "missing workload coupled_bus_rlc case A");
}

#[test]
fn all_five_envelopes_apply_even_to_identical_reference_and_candidate() {
    let f = fixture();
    for name in DECKS {
        for threads in [1, 4] {
            f.write(&format!("{name}-{threads}.csv"), trace(name, true));
        }
        rejected(
            &mut replay(&f),
            &f,
            &format!("{name} FAIL: A: waveform failed workload envelope"),
        );
        for threads in [1, 4] {
            f.write(&format!("{name}-{threads}.csv"), trace(name, false));
        }
    }
}

#[test]
fn strict_error_budgets_and_corrupted_waves_stop_the_entire_suite() {
    let f = fixture();
    for name in DECKS {
        let path = format!("{name}-4.csv");
        let csv = trace(name, false);
        let (header, data) = csv.split_once('\n').unwrap();
        let (_, rest) = data.split_once('\n').unwrap();
        f.write(&path, format!("{header}\n0,NaN\n{rest}"));
        rejected(&mut replay(&f), &f, &format!("{name} FAIL: B: non-finite"));
        let first = data
            .lines()
            .next()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap();
        f.write(&path, format!("{header}\n0,{}\n{rest}", first + 0.001));
        rejected(&mut replay(&f), &f, &format!("{name} FAIL: B: max mV"));
        rejected(replay(&f).args(["--max-mv", "2"]), &f, "RMS mV");
        f.write(&path, csv);
    }
    let bus = trace(BUS, false);
    let shifted = bus.replacen(",1\n", ",0.9\n", 1);
    f.write(&format!("{BUS}-4.csv"), shifted);
    rejected(
        replay(&f).args(["--max-mv", "110", "--rms-mv", "110"]),
        &f,
        "crossing ps",
    );
    let short = bus.lines().take(600).collect::<Vec<_>>().join("\n");
    f.write(&format!("{BUS}-1.csv"), &short);
    f.write(&format!("{BUS}-4.csv"), short);
    rejected(&mut replay(&f), &f, "wrong transient time coverage");
}

#[test]
fn the_mixer_requires_samples_and_products_even_with_loose_comparison_budgets() {
    let f = fixture();
    f.write(&format!("{MIXER}-4.csv"), trace(MIXER, true));
    rejected(
        replay(&f).args(["--max-mv", "100", "--rms-mv", "100", "--max-ps", "1000000"]),
        &f,
        "rf_mixer_twotone FAIL: B: waveform failed workload envelope",
    );
    let samples = trace(MIXER, false);
    let sparse = samples
        .lines()
        .enumerate()
        .filter_map(|(i, row)| (!(10..50).contains(&i)).then_some(row))
        .collect::<Vec<_>>()
        .join("\n");
    f.write(&format!("{MIXER}-1.csv"), &sparse);
    f.write(&format!("{MIXER}-4.csv"), &sparse);
    rejected(&mut replay(&f), &f, "undersampled transient");
}

#[cfg(unix)]
mod timed {
    use super::*;
    use std::collections::BTreeSet;
    use zams_fair_bench::Plan;

    const MOCK: &str = r#"cd "${0%/*}"
read -r name < "$1"
[ "$3" = "$OMP_NUM_THREADS" ]
echo "$name $3" >> calls
if [ -e "$name.sp" ]; then cmp "$1" "$name.sp"; else cp "$1" "$name.sp"; fi
cat "$name-$3.csv" > "$2""#;

    // Parse the subset emitted by the generator. Check the component inventory,
    // model references and transient card in the exact deck seen by both children.
    fn parse_deck(name: &str, deck: &str) {
        let mut lines = deck.lines();
        assert_eq!(lines.next(), Some(name));
        assert_eq!(lines.next_back(), Some(".end"));
        let tran: Vec<_> = lines.next_back().unwrap().split_whitespace().collect();
        assert_eq!(tran[0], ".tran");
        assert_eq!(tran[1], tran[4]);
        let stop = match name {
            MESH | SRAM => 8e-9,
            BUCK => 24e-6,
            MIXER => 1e-6,
            BUS => 6e-9,
            PEX => 2e-9,
            GRID => 4e-9,
            RF => 3e-9,
            _ => unreachable!(),
        };
        assert_eq!(tran[2].parse::<f64>().unwrap(), stop);
        let mut devices = BTreeSet::new();
        let mut models = BTreeSet::new();
        let mut needs = BTreeSet::new();
        for line in lines {
            let fields: Vec<_> = line.split_whitespace().collect();
            let id = fields[0];
            if id == ".model" {
                assert!(models.insert(fields[1]));
                continue;
            }
            assert!(devices.insert(id.to_ascii_lowercase()));
            assert_ne!(fields[1], fields[2]);
            match id.as_bytes()[0] {
                b'R' | b'L' | b'C' | b'K' => assert_eq!(fields.len(), 4),
                b'V' | b'I' if line.contains("pulse(") => assert_eq!(fields.len(), 10),
                b'V' if line.contains("sin(") => assert_eq!(fields.len(), 6),
                b'V' => assert!(fields[3].parse::<f64>().is_ok()),
                b'M' | b'S' => {
                    needs.insert(fields[5]);
                }
                b'D' => {
                    needs.insert(fields[3]);
                }
                _ => panic!("unexpected card {line}"),
            }
        }
        assert_eq!(needs, models);
        let count = |prefix: &str| devices.iter().filter(|id| id.starts_with(prefix)).count();
        assert!(deck.contains(" out "));
        match name {
            MESH => assert_eq!((count("c"), count("r"), count("i")), (1024, 1985, 64)),
            SRAM => {
                assert_eq!((count("mn"), count("mp"), count("ma")), (32, 32, 32));
                assert_eq!(deck.matches(" wl bl ").count(), 15);
                assert!(deck.contains("Vwl wl 0 pulse("));
            }
            BUCK => assert_eq!(
                (count("s"), count("d"), count("l"), count("c")),
                (1, 1, 1, 1)
            ),
            MIXER => assert!(deck.contains("10meg)") && deck.contains("13meg)") && count("d") == 1),
            BUS => assert_eq!(
                (count("v"), count("r"), count("l"), count("c")),
                (3, 3, 3, 5)
            ),
            PEX => assert_eq!((count("cg"), count("rz"), count("cz")), (576, 159, 273)),
            GRID => assert_eq!((count("c"), count("r"), count("i")), (256, 962, 25)),
            RF => assert_eq!((count("l"), count("k"), count("cx")), (30, 30, 20)),
            _ => unreachable!(),
        }
    }

    #[test]
    fn engine_regression_limit_reaches_the_final_timed_case() {
        let f = fixture();
        f.program("mock", MOCK);
        let run = || {
            let mut cmd = f.cli();
            cmd.args(["--suite", "v0430-engines"])
                .args(["--reference", "A", "--runs", "1"])
                .args(["--csv", "A", "1", "{workload}-1.csv"])
                .args(["--command", "B", "4", "./mock"]);
            cmd
        };
        let (json, _) = success(&mut run());
        // Baseline medians of 1,000 s, 1,000 s and 1 ns isolate the last row.
        let key = r#""wall_ms":{"median":"#;
        let mut parts = json.split(key);
        let mut baseline = parts.next().unwrap().to_owned();
        for ms in ["1000000", "1000000", "0.000001"] {
            let (_, rest) = parts.next().unwrap().split_once(',').unwrap();
            write!(baseline, "{key}{ms},{rest}").unwrap();
        }
        f.write("a.json", baseline);
        rejected(
            run().args(["--baseline-json", "a.json", "--max-regression-pct", "5"]),
            &f,
            "rf_coupled_rlc_bus FAIL: B: wall time regression",
        );
    }

    #[test]
    fn timed_all_runs_independent_pairs_on_reproducible_decks() {
        let f = fixture();
        f.program("mock", MOCK);
        f.write("deck.sp", "core\nV1 x 0 1\n.tran 1p 8p\n.end\n");
        for threads in [1, 4] {
            f.write(
                &format!("core-{threads}.csv"),
                GOLD.replace("v(out)", "v(x)"),
            );
        }
        let exe = f.0.join("mock");
        let exe = exe.to_str().unwrap();
        let deck = f.0.join("deck.sp");
        let args = [
            "--suite",
            "all",
            "--netlist",
            deck.to_str().unwrap(),
            "--probe",
            "v(x)",
            "--code",
            "code",
            "--threshold-v",
            "0.3",
            "--command",
            "A",
            "1",
            exe,
            "--command",
            "B",
            "4",
            exe,
            "--reference",
            "A",
            "--runs",
            "2",
            "--max-ps",
            "0",
        ];
        let plan = Plan::parse(args.map(String::from)).unwrap();
        let report = plan.run().unwrap();
        let (json, md) = (report.json(), report.markdown());
        assert_eq!(report.json(), json);
        assert_eq!(report.markdown(), md);
        assert_eq!(json.matches(r#"["A","B"],["B","A"]"#).count(), 9);
        assert_eq!(json.matches(r#""wall_ms":{"median":"#).count(), 18);
        assert_eq!(json.matches(r#""paired_speedup":{"median":"#).count(), 9);
        assert_eq!(json.matches(r#""iqr":"#).count(), 27);
        assert_eq!(json.matches(r#""codes":"3/3""#).count(), 2);
        assert!(json.contains(r#""suite":"all""#));
        assert!(!json.contains("fair-bench-"));
        assert!(md.contains("Probe `v(x)` at 0.3 V") && md.contains("Probe `v(out)` at 0.97 V"));
        let hash = "424fda919e125eeece0569aa8f07196c5b5d3a01ab5ff646d84b1c9d4c464356";
        assert_eq!(json.matches(hash).count(), 18);
        assert!(md.contains(&format!("SHA-256 `{hash}`")));
        let mut calls = String::new();
        for name in std::iter::once("core").chain(DECKS).chain(ENGINES) {
            for threads in [1, 4, 4, 1] {
                writeln!(calls, "{name} {threads}").unwrap();
            }
            if name != "core" {
                parse_deck(
                    name,
                    &fs::read_to_string(f.0.join(format!("{name}.sp"))).unwrap(),
                );
            }
        }
        assert_eq!(fs::read_to_string(f.0.join("calls")).unwrap(), calls);
    }

    #[test]
    fn executable_sha256_handles_padding_and_distinguishes_imports() {
        let f = Fixture::new();
        // Precomputed SHA-256 for the complete scripts, including shell headers.
        for (len, expected) in [
            (
                55,
                "f7df2a1d9fe7c0911a8b11adef435816cc80812c424161bf3bcf6ea6f72a6e5d",
            ),
            (
                56,
                "126ecd77545fe789c082f99b7207085ff9565035acb6033f3690b63976fe630f",
            ),
            (
                64,
                "5ddcf6384c9574f15964617de3ca485f7faa551ab2a74b9d030600e3f46f3036",
            ),
        ] {
            f.program(
                "run",
                &format!(r#"cat gold > "$2" #{}"#, ".".repeat(len - 36)),
            );
            assert_eq!(fs::metadata(f.0.join("run")).unwrap().len(), len as u64);
            let mut cmd = f.cli();
            cmd.args(["--netlist", "deck.sp", "--runs", "1", "--reference", "A"])
                .args(["--csv", "A", "1", "gold", "--command", "B", "1", "./run"]);
            let (json, md) = success(&mut cmd);
            assert!(json.contains(r#""binary_sha256":null"#));
            assert!(json.contains(&format!(r#""binary_sha256":"{expected}""#)));
            assert!(md.contains(&format!("B SHA-256 `{expected}`")));
        }
    }

    #[test]
    fn late_bad_command_repeat_cannot_publish_earlier_winners() {
        let f = fixture();
        f.program(
            "mock",
            &format!(
                r#"{MOCK}
if [ "$name $3" = "coupled_bus_rlc 4" ]; then
  if [ -f seen ]; then echo "7e-9,inf" >> "$2"; fi
  touch seen
fi"#
            ),
        );
        let mut cmd = f.cli();
        cmd.env("PATH", format!(".:{}", std::env::var("PATH").unwrap()))
            .args([
                "--suite",
                "commercial",
                "--command",
                "A",
                "1",
                "mock",
                "--command",
                "B",
                "4",
                "mock",
                "--reference",
                "A",
                "--runs",
                "2",
            ]);
        rejected(&mut cmd, &f, "coupled_bus_rlc FAIL: B run 2: non-finite");
    }
}
