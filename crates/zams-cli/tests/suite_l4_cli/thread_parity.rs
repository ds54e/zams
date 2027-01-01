//! Compare binary artifacts and round-trip scalar words across worker counts.
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

struct Case {
    dir: PathBuf,
    threads: &'static str,
}

impl Case {
    fn run(&self, args: &[&str], code: i32) -> Output {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        command
            .current_dir(&self.dir)
            .args(args)
            .env("RAYON_NUM_THREADS", self.threads);
        // Conversion is serial. Exercise the worker flag on the producer.
        if args[0] != "wave" {
            command.args(["--threads", self.threads]);
        }
        let output = command.output().unwrap();
        assert_eq!(output.status.code(), Some(code), "{command:?} {output:?}");
        output
    }

    fn put(&self, name: &str, body: &str) {
        fs::write(self.dir.join(name), body).unwrap();
    }

    fn read(&self, name: &str) -> Vec<u8> {
        fs::read(self.dir.join(name)).unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

fn parity<T: Eq + std::fmt::Debug>(test: impl Fn(&Case) -> T) {
    let run = |threads| {
        test(&Case {
            dir: super::scratch("parity"),
            threads,
        })
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    assert_eq!(serial, run("8"));
}

#[test]
fn issue_2299_raw_round_trips_real_complex_and_axisless_plots() {
    fn plot(raw: &[u8]) -> (Vec<&str>, &[u8]) {
        let marker = b"Binary:\n";
        let end = raw.windows(marker.len()).position(|s| s == marker).unwrap();
        let header = std::str::from_utf8(&raw[..end]).unwrap();
        let fields = header
            .lines()
            .skip_while(|s| !s.starts_with("Plotname:"))
            .map(str::trim_end)
            .collect();
        (fields, &raw[end + marker.len()..])
    }

    parity(|case| {
        let rc = "* RC low-pass\nV1 in 0 DC 1 AC 1\nR1 in out 1k\nC1 out 0 1n\n";
        case.put(
            "rc.sp",
            &format!(
                "{rc}.control
tran 1u 5u
write tran.raw v(out)
write diff.raw v(in)-v(out) v(out)
ac lin 2 1k 2k
write ac.raw v(out)
write ratio.raw v(out)/v(in)
op
write op.raw v(in) v(out)
.endc
.end"
            ),
        );
        case.put(
            "noise.sp",
            &format!("{rc}.noise v(out) V1 dec 1 1k 10k\n.end"),
        );
        case.put(
            "current.sp",
            &format!("{rc}.control\nop\nwrite current.raw i(v1)*2 v(out)\n.endc\n.end"),
        );
        case.put(
            "density.sp",
            "* current input noise
I1 in 0 dc 0 ac 1
R1 in out 1k
R2 out 0 1k
.control
noise v(out) I1 lin 2 1k 2k
setplot noise1
write amps.raw
set sqrnoise
noise v(out) I1 lin 2 1k 2k
write total.raw
setplot noise3
write squared.raw
write input.raw inoise_spectrum
.endc
.end",
        );
        case.run(&["density.sp"], 0);
        case.run(&["rc.sp"], 0);
        case.run(&["noise", "noise.sp", "--raw-out", "noise.raw"], 0);
        case.run(&["current.sp"], 0);
        let mut plots = Vec::new();
        for name in [
            "tran", "ac", "noise", "op", "diff", "ratio", "current", "amps", "squared", "input",
            "total",
        ] {
            let path = format!("{name}.raw");
            case.run(&["wave", "import", &path, "--out", "a.zwf"], 0);
            let args = ["wave", "export", "a.zwf", "--format", "raw"];
            let raw = case.run(&args, 0).stdout;
            assert_eq!(plot(&raw), plot(&case.read(&path)), "{name}");
            if matches!(name, "op" | "noise" | "amps" | "squared") {
                let probe = if name == "op" {
                    "v(out)"
                } else {
                    "inoise_spectrum"
                };
                let selected = case
                    .run(&[&args[..], &["--probe", probe]].concat(), 0)
                    .stdout;
                let (header, bytes) = plot(&selected);
                assert!(header.last().unwrap().contains(probe));
                assert!(header.last().unwrap().ends_with(match name {
                    "amps" => "current-density",
                    "squared" => "current^2-density",
                    "noise" => "voltage-density",
                    _ => "voltage",
                }));
                let payload = plot(&raw).1;
                if name == "op" {
                    assert_eq!(bytes, &payload[8..]);
                } else {
                    assert_eq!(
                        bytes,
                        [&payload[..8], &payload[16..32], &payload[40..]].concat()
                    );
                }
            }
            plots.push(raw);
        }
        plots
    });
}

#[test]
fn issue_2300_transient_resume_invalidates_circuit_edits_per_point() {
    const DECK: &str = "divider with a random resistor
.param rl=1k rr='agauss(1k,30,3)'
V1 in 0 1
R1 in out {rr}
R2 out 0 {rl}
.tran 10n 1u
.dc V1 0 1 1
.end";
    parity(|case| {
        let run = |dir: &str, extra: &[&str], code| {
            let args = [
                "study",
                "mc",
                "--netlist",
                "d.sp",
                "--analysis",
                "tran",
                "--probe",
                "v(out)",
                "--runs",
                "16",
                "--seed",
                "1",
                "--campaign",
                dir,
            ];
            let out = case.run(&[&args[..], extra].concat(), code);
            String::from_utf8(out.stderr).unwrap()
        };
        let mut ledgers = Vec::new();
        for (dir, deck, flags) in [
            ("edit", DECK.replace("rl=1k", "rl=2k"), &[][..]),
            ("set", DECK.into(), &["--set", "rl=2k"]),
            ("temp", DECK.into(), &["--temp", "50"]),
            ("source", DECK.replace("V1 in 0 1", "V1 in 0 2"), &[]),
        ] {
            case.put("d.sp", DECK);
            run(dir, &[], 0);
            case.put("d.sp", &deck);
            let resume = [&["--resume"][..], flags].concat();
            let log = run(dir, &resume, 0);
            assert!(
                log.contains("solved_chunks=1 reused_chunks=0")
                    && log.contains("invalidated_points=[0]"),
                "{log}"
            );
            let cold = format!("{dir}_cold");
            run(&cold, flags, 0);
            assert_eq!(
                case.read(&format!("{dir}/report.json")),
                case.read(&format!("{cold}/report.json"))
            );
            let log = run(dir, &resume, 0);
            assert!(log.contains("solved_chunks=0 reused_chunks=1"), "{log}");
            ledgers.push(case.read(&format!("{dir}/trials.zlg")));
        }
        let deck = DECK
            .replace("rl", "alter")
            .replace(".end", ".alter\nV1 in 0 2\n.end");
        case.put("d.sp", &deck);
        run("ordinal", &["--set", "alter=1k"], 0);
        let before = case.read("ordinal/report.json");
        let resume = ["--resume", "--set", "alter=2k"];
        let log = run("ordinal", &resume, 0);
        assert!(
            log.contains("solved_chunks=2 reused_chunks=0")
                && log.contains("invalidated_points=[0, 1]"),
            "{log}"
        );
        run("ordinal_cold", &resume[1..], 0);
        let after = case.read("ordinal/report.json");
        assert_ne!(before, after);
        assert_eq!(after, case.read("ordinal_cold/report.json"));
        let log = run("ordinal", &resume, 0);
        assert!(log.contains("solved_chunks=0 reused_chunks=2"), "{log}");
        // The ledger appends complete chunks in worker completion order.
        // Compare every byte, including the point digest and trial words.
        let chunks = |bytes: &[u8]| {
            let mut frames = Vec::new();
            let mut rest = &bytes[40..];
            while !rest.is_empty() {
                let len = u32::from_le_bytes(rest[..4].try_into().unwrap()) as usize;
                assert!(len >= 46);
                let (frame, tail) = rest.split_at(len);
                frames.push(frame.to_vec());
                rest = tail;
            }
            frames.sort();
            frames
        };
        let ledger = case.read("ordinal/trials.zlg");
        let cold = case.read("ordinal_cold/trials.zlg");
        let mut frames = chunks(&ledger);
        assert_eq!(frames.len(), 4);
        let fresh = chunks(&cold);
        assert_eq!(fresh.len(), 2);
        assert!(fresh.iter().all(|chunk| frames.contains(chunk)));
        ledgers.push(ledger[..40].to_vec());
        ledgers.append(&mut frames);
        ledgers.push(after);

        case.put("d.sp", DECK);
        let error = run("source", &["--resume", "--preset", "ax"], 3);
        assert!(error.contains("settings.solver_policy"), "{error}");
        ledgers
    });
}

#[test]
fn issue_2301_fork_restamps_numeric_fields_and_preserves_startup() {
    const RC: &str = "RC at 1 V, the capacitance changes at 1 us
.param c=1n
V1 in 0 1
R1 in out 1k
C1 out 0 {c}
.tran 10n 3u
.end";
    parity(|case| {
        let args = [
            "fork",
            "campaign",
            "rc.sp",
            "--at",
            "1u",
            "--branch",
            "c=2n",
            "--probe",
            "v(out)",
            "--verify-cold",
            "--json",
        ];
        let solve = |deck: &str| {
            case.put("rc.sp", deck);
            let out = case.run(&args, 0);
            let doc = super::json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert_eq!(doc["status"].string(), "PASS");
            let run = &doc["runs"].array()[0];
            (
                run["final_v"].number().to_bits(),
                run["waveform_sha256"].string().to_owned(),
            )
        };
        let plain = solve(RC);
        // Charge conservation halves the voltage, followed by one RC time constant.
        let expected = 1. - 0.5 * (-1_f64).exp();
        assert!((f64::from_bits(plain.0) - expected).abs() < 1e-6);
        for value in ["{c} ic=0.1", "{c} tc1=0", "c={c}", "c={c} ic=0.1 tc1=0"] {
            assert_eq!(solve(&RC.replace("{c}", value)), plain, "{value}");
        }
        let diode = solve(&RC.replace(
            "C1 out 0 {c}",
            "C1 out 0 1n\n.model dm d(is=1e-14)\nD1 out 0 dm {c*1e9}",
        ));
        let sheet = solve(&RC.replace(
            "R1 in out 1k\nC1 out 0 {c}",
            ".model rm r(rsh=100)\nR1 in out rm l={c*1e4} w=1u\nR2 out 0 1k\nC1 out 0 1n",
        ));
        assert!((0.33..0.36).contains(&f64::from_bits(sheet.0)));
        assert!((0.5..0.7).contains(&f64::from_bits(diode.0)));
        case.put("rc.sp", &RC.replace("{c}", "1n ic={c*1e8}"));
        let rejected = case.run(&args, 3);
        assert!(String::from_utf8_lossy(&rejected.stderr).contains("startup conditions"));
        (plain, diode, sheet)
    });
}

#[test]
fn issue_2302_manifest_counts_only_indexed_sweep_headers() {
    const DC: &str = "* divider, two .alter points
.param r=1k
V1 in 0 1
R1 in out {r}
R2 out 0 1k
.dc V1 0 1 0.1
.meas dc vo find v(out) at=1
.meas dc sweep find v(out) at=0.5
.alter
.param r=3k
.end";
    let ac = DC
        .replace("in 0 1", "in 0 dc 1 ac 1")
        .replace(".dc V1 0 1 0.1", ".ac lin 2 1k 2k")
        .replace("meas dc", "meas ac")
        .replace("at=1", "at=1k")
        .replace("at=0.5", "at=2k");
    parity(|case| {
        let mut results = Vec::new();
        for (analysis, deck, expected) in [
            ("dc", DC, [0.5_f64, 0.25, 0.25, 0.125]),
            ("ac", ac.as_str(), [0.5, 0.5, 0.25, 0.25]),
        ] {
            case.put("named.sp", deck);
            for (name, min) in [("vo", 0.25), ("sweep", 0.125)] {
                case.put("named.json", &format!(r#"{{"schema_version":2,"cases":[{{"name":"named","netlist":"named.sp","analysis":"{analysis}",
                    "meas":[{{"name":"{name}","min":{min},"max":0.5}}]}}]}}"#));
                let out = case.run(&["check", "--manifest", "named.json"], 0);
                assert!(out.stdout.starts_with(b"PASS named "), "{out:?}");
                let log = String::from_utf8(out.stderr).unwrap();
                let words: Vec<_> = log
                    .lines()
                    .filter_map(|line| line.split_once(" = "))
                    .map(|(_, v)| v.parse::<f64>().unwrap().to_bits())
                    .collect();
                assert_eq!(words, expected.map(f64::to_bits));
                results.push(words);
            }
        }
        results
    });
}

#[test]
fn issue_2304_control_measurement_names_are_literal_plot_keys() {
    parity(|case| {
        let mut results = Vec::new();
        for (body, expected) in [
            (
                "foreach lv 0.1 0.5\n  meas tran tt_$lv when v(a)=$lv\nend",
                vec![("tt_0.1", 1e-7_f64), ("tt_0.5", 5e-7)],
            ),
            ("meas tran t-50 when v(a)=0.5", vec![("t-50", 5e-7)]),
            (
                "meas tran v(a) max v(a)
meas tran t-50 when v(a)=0.5
meas tran tt_0.1 when v(a)=0.1
meas tran copy1 param='t-50'
meas tran copy2 param='tt_0.1'
meas tran tran1.delay when v(a)=0.5
meas tran copy3 param='tran1.delay'
meas tran qualified param='tran1.t-50'
let t=52
meas tran diff param='t-51'
meas tran spaced param='t - 50'
meas tran first param='tran1.v(a)[0]'
meas tran sub param='$&t-50'
write spaced.raw t - 50
write literal.raw t-50",
                vec![
                    ("v(a)", 1.),
                    ("t-50", 5e-7),
                    ("tt_0.1", 1e-7),
                    ("copy1", 5e-7),
                    ("copy2", 1e-7),
                    ("tran1.delay", 5e-7),
                    ("copy3", 5e-7),
                    ("qualified", 5e-7),
                    ("diff", 1.),
                    ("spaced", 2.),
                    ("first", 0.),
                    ("sub", 5e-7),
                ],
            ),
            (
                "meas tran t+50 when v(a)=0.5
meas tran t:50 when v(a)=0.5
meas tran t@50 when v(a)=0.5
meas tran delay.5 when v(a)=0.5
meas tran copied param='delay.5'",
                vec![
                    ("t+50", 5e-7),
                    ("t:50", 5e-7),
                    ("t@50", 5e-7),
                    ("delay.5", 5e-7),
                    ("copied", 5e-7),
                ],
            ),
        ] {
            case.put(
                "ramp.sp",
                &format!(
                    "delay to several levels of a 1 V/us ramp
V1 a 0 PWL(0 0 1u 1)
R1 a 0 1k
.control
tran 10n 2u
{body}
echo script finished
.endc
.end"
                ),
            );
            let out = case.run(&["ramp.sp", "--json"], 0);
            let doc = super::json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert_eq!(doc["summary"]["console"].string(), "script finished\n");
            let metrics = doc["runs"].array()[0]["metrics"].array();
            assert_eq!(metrics.len(), expected.len());
            for (name, value) in expected {
                let metric = metrics.iter().find(|m| m["name"].string() == name).unwrap();
                let bits = metric["value"].number().to_bits();
                assert_eq!(bits, value.to_bits(), "{name}");
                results.push(bits);
            }
        }
        for (path, expected) in [("spaced.raw", 2.0_f64), ("literal.raw", 5e-7)] {
            let raw = case.read(path);
            assert!(raw.ends_with(&expected.to_le_bytes()), "{path}");
        }
        case.put(
            "missing.sp",
            "an unresolved result must also preserve the trace
V1 a 0 PWL(0 0 1u 1)
R1 a 0 1k
.control
tran 10n 2u
meas tran v(a) when v(a)=5
print v(a)[0]
.endc
.end",
        );
        let out = case.run(&["missing.sp"], 5);
        assert!(
            out.stdout.starts_with(b"v(a)[0] = 0.0000000000000000e0"),
            "{out:?}"
        );
        results
    });
}

#[test]
fn issue_2305_ac_captures_implicit_device_vectors_for_each_consumer() {
    parity(|case| {
        let mut results = Vec::new();
        for (width, gm) in [("10u", 7e-4_f64), ("20u", 1.4e-3)] {
            for command in [
                "meas ac y max @m1[gm]",
                "let q=@m1[gm]\nprint q",
                "wrdata o.txt @m1[gm]",
                "print @m1[gm]",
                "echo $&@m1[gm][0]",
                "settype conductance @m1[gm]",
            ] {
                case.put(
                    "gm.sp",
                    &format!(
                        "gm = kp * W/L * (vgs - vto)
V1 g 0 dc 1 ac 1
V2 d 0 dc 2
M1 d g 0 0 nm w={width} l=1u
.model nm nmos(vto=0.3 kp=1e-4)
.control
ac dec 1 1k 1meg
{command}
echo script finished
.endc
.end"
                    ),
                );
                let out = case.run(&["gm.sp", "--json"], 0);
                assert!(out.stderr.is_empty(), "{out:?}");
                let doc = super::json::parse(std::str::from_utf8(&out.stdout).unwrap());
                let console = doc["summary"]["console"]
                    .string()
                    .strip_suffix("script finished\n")
                    .unwrap();
                let mut words = Vec::new();
                if command.starts_with("meas") {
                    let metric = &doc["runs"].array()[0]["metrics"].array()[0];
                    assert_eq!(metric["name"].string(), "y");
                    words.push(metric["value"].number().to_bits());
                    assert_eq!(words, [gm.to_bits()]);
                } else if command.starts_with("echo") {
                    words.push(console.trim().parse::<f64>().unwrap().to_bits());
                    assert_eq!(words, [gm.to_bits()]);
                } else if command.starts_with("settype") {
                    assert!(console.is_empty());
                } else if command.starts_with("wrdata") {
                    let text = String::from_utf8(case.read("o.txt")).unwrap();
                    for row in text.lines() {
                        let fields: Vec<_> = row
                            .split_whitespace()
                            .map(|x| x.parse::<f64>().unwrap().to_bits())
                            .collect();
                        assert_eq!(fields[1..], [gm.to_bits(), 0.0_f64.to_bits()]);
                        words.extend(fields);
                    }
                    assert_eq!(words.len(), 12);
                } else {
                    for row in console.lines() {
                        let (_, value) = row.split_once(" = ").unwrap();
                        let (re, im) = value.split_once(',').unwrap();
                        words.extend([re, im].map(|s| s.parse::<f64>().unwrap().to_bits()));
                    }
                    assert_eq!(words, [gm.to_bits(), 0.0_f64.to_bits()].repeat(4));
                }
                results.push(words);
            }
        }
        case.put(
            "floating.sp",
            "positive frequency with a floating capacitive divider
V1 g 0 dc 1 ac 1
V2 d 0 dc 2
C1 g pad 1p
C2 pad 0 1p
M1 d g 0 0 nm w=10u l=1u
.model nm nmos(vto=0.3 kp=1e-4)
.control
ac lin 2 1k 2k
print @m1[gm] v(pad)
.endc
.end",
        );
        let out = case.run(&["floating.sp", "--json"], 0);
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(
            log.contains("passive charge closure at pad") && log.contains("artificial shunt 0.0 S"),
            "{log}"
        );
        let doc = super::json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let words: Vec<_> = doc["summary"]["console"]
            .string()
            .lines()
            .map(|line| {
                let (_, z) = line.split_once(" = ").unwrap();
                z.split_once(',')
                    .unwrap()
                    .0
                    .parse::<f64>()
                    .unwrap()
                    .to_bits()
            })
            .collect();
        assert_eq!(words, [7e-4_f64, 7e-4, 0.5, 0.5].map(f64::to_bits));
        results.push(words);
        results
    });
}

#[test]
fn issue_2305_foreach_discovers_comma_separated_devices() {
    parity(|case| {
        case.put(
            "devices.sp",
            "foreach device queries
V1 g 0 dc 1 ac 1
V2 d 0 dc 2
M1 d g 0 0 nm w=10u l=1u
M2 d g 0 0 nm w=20u l=1u
.model nm nmos(vto=0.3 kp=1e-4)
.control
ac lin 2 1k 2k
foreach n m1,m2
  settype conductance @{$n}[gm]
  echo $n
end
.endc
.end",
        );
        let out = case.run(&["devices.sp"], 0);
        assert!(out.stdout.starts_with(b"m1\nm2\n"), "{out:?}");
        out.stdout
    });
}
