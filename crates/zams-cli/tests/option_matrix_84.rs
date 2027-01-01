//! J24. Each cell grades a contrast, never a successful process or a policy hash.
//! Controls, equivalent spellings and worker replays earn no additional cells.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[path = "support/json.rs"]
mod json;
#[path = "support/result.rs"]
mod result;

use cold_cli::Bench;
use json::Json;
use std::{collections::BTreeSet, fs};
use zams_api::result_v3::{VerificationVerdict as Verdict, SCHEMA};

const SIM: &[&str] = &["sim", "--netlist", "case.sp", "--probe", "v(out),i(vwatch)"];
const HB: &[&str] = &["hb", "--netlist", "case.sp", "--probe", "v(out)"];
const BATCH: &[&str] = &["case.sp"];
const PRESETS: [&str; 4] = ["cx", "ax", "mx", "vx"];

#[derive(Default)]
struct Gate(BTreeSet<String>);

impl Gate {
    fn record(&mut self, name: String, verdict: Verdict) {
        assert!(verdict.is_pass(), "{name}: {}", verdict.as_str());
        assert!(self.0.insert(name.clone()), "duplicate cell {name}");
    }

    fn check(&mut self, name: String, activated: bool, correct: bool) {
        let verdict = if !activated {
            Verdict::Vacuous
        } else if !correct {
            Verdict::Fail
        } else {
            Verdict::Pass
        };
        self.record(name, verdict);
    }
}

fn report(b: &Bench, cmd: &[&str], flags: &str, exit: i32) -> (String, Json) {
    let mut command = b.command(cmd);
    command.args(flags.split_whitespace()).arg("--json");
    let out = command.output().unwrap();
    assert_eq!(out.status.code(), Some(exit), "{cmd:?} {flags}: {out:?}");
    let text = String::from_utf8(out.stdout).unwrap();
    let doc = json::parse(&text);
    assert_eq!(doc["schema"].string(), SCHEMA);
    assert_eq!(doc["exit_code"].number(), f64::from(exit));
    assert!(matches!(doc["truncated"], Json::False));
    // Bare simulations have no binding limits. HB lacks transient policy
    // evidence. Neither manifest supplies the verdict for our external check.
    let raw = doc["verdict"].string().parse::<Verdict>().unwrap();
    if exit == 0 && cmd == SIM {
        assert_eq!(raw, Verdict::Vacuous);
        assert_eq!(doc["status"].string(), "COMPLETED");
    } else {
        assert_eq!(raw, Verdict::Incomplete);
        assert_eq!(
            doc["status"].string(),
            if exit == 0 { "PASS" } else { "ERROR" }
        );
    }
    (text, doc)
}

fn reject(b: &Bench, cmd: &[&str], flags: &str, exit: i32, reason: &str) -> Verdict {
    let (_, doc) = report(b, cmd, flags, exit);
    assert!(doc["runs"].array().is_empty(), "{doc:?}");
    let code = if exit == 2 { "USAGE" } else { "INPUT" };
    if doc["diagnostics"].array().iter().any(|d| {
        d["severity"].string() == "error"
            && d["code"].string() == code
            && d["message"].string().contains(reason)
    }) {
        Verdict::Pass
    } else {
        eprintln!("missing {reason:?}: {doc:?}");
        Verdict::Fail
    }
}

struct Trace {
    doc: Json,
    csv: String,
}

impl Trace {
    fn samples(&self) -> impl Iterator<Item = [f64; 3]> + '_ {
        let mut lines = self.csv.lines();
        assert_eq!(lines.next(), Some("time_s,v(out),i(vwatch)"));
        lines.map(|line| {
            let mut fields = line.split(',');
            let row = std::array::from_fn(|_| fields.next().unwrap().parse::<f64>().unwrap());
            assert!(fields.next().is_none() && row.iter().all(|x| x.is_finite()));
            row
        })
    }

    fn initial(&self) -> f64 {
        let [time, value, _] = self.samples().next().unwrap();
        assert_eq!(time, 0.);
        value
    }
}

// Compare every accepted endpoint, including startup, as well as the complete
// result (trajectory hash, effective policy and work counters included).
fn solve(b: &Bench, cmd: &[&str], deck: &str, flags: &str) -> Trace {
    b.deck(deck);
    let run = |threads| {
        let mut args = format!("{flags} --threads {threads}");
        if cmd == SIM {
            args.push_str(" --wave-grid accepted --wave-out trace.zwf -o trace.csv");
        }
        let (text, doc) = report(b, cmd, &args, 0);
        let det = &doc["determinism"];
        assert_eq!(det["thread_count"].number(), f64::from(threads));
        assert!(matches!(det["fp_control_word_ok"], Json::True));
        let row = doc.single_run();
        let mut csv = String::new();
        let mut bytes = vec![];
        if cmd == SIM {
            assert_eq!(row["analysis"].string(), "tran");
            assert_eq!(row["t_last"].number(), row["tstop"].number());
            assert_eq!(det["trajectory_hash"].string().len(), 16);
            csv = b.text("trace.csv");
            bytes = fs::read(b.0.join("trace.zwf")).unwrap();
            assert!(csv.lines().count() > 2 && !bytes.is_empty());
            for path in ["trace.csv", "trace.zwf"] {
                fs::remove_file(b.0.join(path)).unwrap();
            }
        }
        (result::serial_provenance(&text), bytes, Trace { doc, csv })
    };
    let (one, bytes, trace) = run(1);
    let (four, replay, other) = run(4);
    assert_eq!(one, four, "{cmd:?} {flags}");
    assert!(
        bytes == replay && trace.csv == other.csv,
        "0 ULP violation: {flags}"
    );
    trace
}

fn sim(b: &Bench, deck: &str, flags: &str) -> Trace {
    // At an otherwise unloaded 1 V node, -I(Vwatch) measures the permanent
    // shunt directly, including leakage too small to move the divider by 1 ULP.
    let trace = solve(b, SIM, &format!("{deck}\nVwatch watch 0 1"), flags);
    let shunt = trace.doc["resolved_policy"]["permanent_shunt_siemens"].number();
    let expected: f64 = if deck.contains("rshunt=1e12") {
        1e-12
    } else {
        0.
    };
    assert_eq!(shunt.to_bits(), expected.to_bits(), "{flags}");
    for [time, _, current] in trace.samples() {
        assert_eq!(current, -expected, "{flags} at {time} s");
    }
    trace
}

// Reuse the complete numeric SKY130 nfet_01v8 TT bin from the descriptor
// tests, including its geometry coefficients. No external PDK or skip path.
fn sky130() -> String {
    let card = include_str!("../../zams-solve/src/osdi/bsim4_soa.rs")
        .split_once("const SKY_N:")
        .unwrap()
        .1
        .split('"')
        .nth(1)
        .unwrap();
    assert!(card.split_whitespace().count() > 275);
    format!(
        ".model mn nmos {}\nM1 out g 0 0 mn w=1.1u l=160n",
        card.replace('\n', " ")
    )
}

fn temperature(b: &Bench, gate: &mut Gate) {
    let sky = format!("Vg g 0 1.1\n{}", sky130());
    for (name, device, direction) in [
        ("R", "R2 out 0 1k tc1=.005", 1.),
        ("D", ".model dd d(is=1e-14)\nD1 out 0 dd", -1.),
        (
            "MOS1",
            ".model mn nmos(level=1 vto=.5 kp=200u)\nVg g 0 1.1\nM1 out g 0 0 mn w=10u l=1u",
            1.,
        ),
        ("BSIM4", sky.as_str(), 1.),
    ] {
        let bias = |device, instance, card, flags| {
            let deck =
                format!("Vdd dd 0 1.8\nR1 dd out 2k\n{device} {instance}\n{card}\n.tran 1n 2n");
            sim(b, &deck, flags).initial()
        };
        let cold = bias(device, "", ".option temp=37", "");
        let hot = bias(device, "", ".option temp=77", "");
        gate.check(
            format!("{name}/option temp"),
            (hot - cold).abs() > 1e-3,
            (hot - cold) * direction > 0.,
        );
        for (key, instance, card, args) in [
            ("dtemp", "dtemp=40", ".option temp=37", ""),
            ("temp", "temp=77", ".option temp=37", ""),
            (".temp", "", ".temp 77\n.option temp=37", ""),
            ("--temp", "", ".option temp=17\n.temp 37", "--temp 77"),
        ] {
            let v = bias(device, instance, card, args);
            gate.check(
                format!("{name}/{key}"),
                (v - cold).abs() > 1e-3,
                (v - hot).abs() < 1e-10,
            );
        }

        // A model TNOM overrides the global value. Remove just that field
        // from the TT card for the global TNOM experiment and its control.
        let inherited = device.replace("tnom=30 ", "");
        let nominal = bias(&inherited, "", ".option tnom=27", "");
        let shifted = bias(&inherited, "", ".option tnom=62", "");
        gate.check(
            format!("{name}/tnom"),
            (shifted - nominal).abs() > 1e-3,
            (nominal - shifted) * direction > 0.,
        );
    }
}

fn dynamics(b: &Bench, gate: &mut Gate) {
    let deck = format!(
        "Vdd dd 0 1.8
Vin g 0 PWL(0 .8 0.1n .8 0.5n 1.5 1n 1.5)
R1 dd x 2k
L1 x out 10n
C1 out 0 100f
{}
.tran 0.1n 1n 0 0.05n",
        sky130()
    );
    let default = sim(b, &deck, "");
    let runs = PRESETS.map(|p| sim(b, &deck, &format!("--preset {p}")));
    for (preset, base) in PRESETS.into_iter().zip(&runs) {
        let flags = format!("--preset {preset}");
        let row = base.doc.single_run();
        assert_eq!(base.doc["resolved_policy"]["preset"].string(), preset);
        assert_eq!(row["method"].string(), "SpiceTrap");
        assert_eq!(matches!(row["reduced_newton"], Json::True), preset != "cx");
        assert_eq!(matches!(row["tral_enabled"], Json::True), preset == "mx");
        let relaxed = matches!(preset, "mx" | "vx");
        assert_eq!(row["reltol"].number(), if relaxed { 2.5e-4 } else { 1e-4 });
        gate.check(
            format!("{preset}/preset"),
            runs.iter().filter(|r| r.csv == base.csv).count() == 1,
            (base.csv == default.csv) == (preset == "cx"),
        );

        for (key, tight, loose) in [
            ("reltol", 1e-5, 1e-2),
            ("abstol", 1e-13, 1e-5),
            ("vntol", 1e-5, 1e-2),
        ] {
            let strict = format!("{deck}\n.option {key}={tight:e}");
            let control = sim(b, &strict, &flags);
            let cli = sim(b, &strict, &format!("{flags} --{key} {loose:e}"));
            let reference = sim(b, &format!("{deck}\n.option {key}={loose:e}"), &flags);
            assert_eq!(control.doc.single_run()[key].number(), tight);
            assert_eq!(cli.doc.single_run()[key].number(), loose);
            gate.check(
                format!("{preset}/{key}"),
                control.csv != cli.csv,
                cli.csv == reference.csv,
            );
        }

        let gear = format!("{deck}\n.option method=gear");
        let trap = format!("{deck}\n.option method=trap");
        let card = sim(b, &gear, &flags);
        let cli = sim(b, &trap, &format!("{flags} --method gear"));
        let restored = sim(b, &gear, &format!("{flags} --method trap"));
        assert_eq!(card.doc.single_run()["method"].string(), "Gear2");
        assert_eq!(cli.doc.single_run()["method"].string(), "Gear2");
        assert_eq!(restored.doc.single_run()["method"].string(), "SpiceTrap");
        gate.check(
            format!("{preset}/gear"),
            cli.csv != base.csv,
            cli.csv == card.csv,
        );
        gate.check(
            format!("{preset}/trap"),
            restored.csv != card.csv,
            restored.csv == base.csv,
        );

        let startup = sim(b, &deck, &format!("{flags} --uic"));
        gate.check(
            format!("{preset}/uic"),
            startup.initial() != base.initial(),
            base.initial() > 1. && startup.initial() == 0.,
        );
    }
}

fn shunts(b: &Bench, gate: &mut Gate) {
    // At 1 Tohm even a stray 1 pS shunt moves 1/2 V to 1/3 V.
    const DIVIDER: &str = "V1 in 0 1\nR1 in out 1e12\nR2 out 0 1e12\n.tran 1n 2n";
    const REVERSE: &str =
        "V1 in 0 1\nR1 in out 1meg\nD1 0 out dd\n.model dd d(is=1e-18)\n.tran 1n 2n";
    for preset in PRESETS {
        let run = |deck, option| {
            sim(
                b,
                &format!("{deck}\n{option}"),
                &format!("--preset {preset}"),
            )
            .initial()
        };
        let bare = run(DIVIDER, "");
        let loaded = run(DIVIDER, ".option rshunt=1e12");
        gate.check(
            format!("{preset}/rshunt"),
            bare != loaded,
            bare == 0.5 && (loaded - 1. / 3.).abs() < 1e-14,
        );

        // GMIN belongs across the reverse-biased junction. Its 1 pS default
        // is independently resolvable here, even with no permanent shunt.
        let default = run(REVERSE, "");
        let zero = run(REVERSE, ".option gmin=0");
        let micro = run(REVERSE, ".option gmin=1u");
        gate.check(
            format!("{preset}/gmin=0"),
            zero != default,
            (zero - 1.).abs() < 1e-10 && (default - 1. / 1.000001).abs() < 1e-10,
        );
        gate.check(
            format!("{preset}/gmin=1u"),
            micro != default,
            (micro - 0.5).abs() < 1e-10 && run(DIVIDER, ".option gmin=1u") == bare,
        );
    }
}

fn invalid(b: &Bench, gate: &mut Gate) {
    const DECK: &str = "V1 in 0 1\nR1 in out 1k\nC1 out 0 1p\nVwatch watch 0 1\n.tran 1n 2n";
    solve(b, SIM, DECK, "");
    b.deck(DECK);
    for (flags, reason) in [
        ("--reltol 0", "--reltol must be finite and positive"),
        ("--abstol -1", "--abstol must be finite and positive"),
        ("--vntol 0", "--vntol must be finite and positive"),
        ("--preset default", "--preset requires cx, ax, mx or vx"),
        ("--preset vx --tral on", "--preset vx requires --tral off"),
        ("--method trap --method gear", "repeated option --method"),
    ] {
        gate.record(format!("sim/{flags}"), reject(b, SIM, flags, 2, reason));
    }
    for (option, reason) in [
        ("gmin=-1", "invalid gmin"),
        ("method=bad", "unsupported transient method bad"),
    ] {
        b.deck(&format!("{DECK}\n.option {option}"));
        gate.record(format!("sim/{option}"), reject(b, SIM, "", 3, reason));
    }
}

const DRIVEN: &str = "Vin in 0 SIN(.6 .02 1meg)
R1 in out 1k
C1 out 0 1p
D1 out 0 dd
.model dd d(is=1e-14)
.hb 1meg 7
.save v(out)";

fn spectrum(b: &Bench, deck: &str, cmd: &[&str]) -> [f64; 8] {
    let doc = solve(b, cmd, deck, "").doc;
    assert_eq!(doc.single_run()["analysis"].string(), "hb");
    assert_eq!(doc["summary"]["stability"].string(), "STABLE");
    let [check] = doc["checks"].array() else {
        panic!("{doc:?}")
    };
    assert!(matches!(check["binding"], Json::True));
    assert_eq!(
        check["status"].string().parse::<Verdict>().unwrap(),
        Verdict::Pass
    );
    let table = doc.table();
    assert_eq!(table["columns"].array()[4]["name"].string(), "amplitude");
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 8);
    std::array::from_fn(|h| {
        assert_eq!(rows[h].array()[0].string(), "v(out)");
        assert_eq!(rows[h].at(2), h as f64);
        assert_eq!(rows[h].at(3), h as f64 * 1e6);
        let amplitude = rows[h].at(4);
        assert!(amplitude.is_finite());
        amplitude
    })
}

fn legacy_hb(b: &Bench, gate: &mut Gate) {
    // Exercise both the positional .hb path and the explicit HB command.
    let amplitudes = |card: &str| {
        let deck = format!("{DRIVEN}\n{card}");
        let bins = spectrum(b, &deck, BATCH);
        assert_eq!(bins, spectrum(b, &deck, HB));
        bins
    };
    let base = amplitudes("");
    assert!(base[1] > 0.008 && base[2] > 0.0001);
    for (option, harmonic, range) in [
        ("temp=77", 0, 0.49..0.51),
        ("tnom=62", 0, 0.59..0.60),
        ("gmin=1m", 0, 0.29..0.31),
        ("cshunt=1n", 1, 0.002..0.004),
    ] {
        let value = amplitudes(&format!(".option {option}"))[harmonic];
        gate.check(
            format!("hb/{option}"),
            (value - base[harmonic]).abs() > 0.001,
            range.contains(&value),
        );
    }

    for (card, key) in [
        (".option method=gear", "method"),
        (".trannoise fmax=1g", "trannoise_fmax"),
    ] {
        b.deck(&format!("{DRIVEN}\n{card}"));
        let reason = format!("unsupported option {key} for driven HB");
        let verdict = reject(b, BATCH, "", 3, &reason);
        assert_eq!(reject(b, HB, "", 3, &reason), verdict);
        // In a mixed deck the transient owns this setting.
        let mixed = format!("{DRIVEN}\n{card}\n.tran 1n 2n");
        assert_eq!(spectrum(b, &mixed, HB), base);
        let batch = json::parse(&b.ok(&["case.sp", "--json"]));
        assert_eq!(batch["runs"].array().len(), 2);
        assert_eq!(batch["runs"].array()[1]["analysis"].string(), "tran");
        gate.record(format!("hb/{key}"), verdict);
    }

    b.deck(DRIVEN);
    for flags in [
        "--reltol 1e-5",
        "--abstol 1e-9",
        "--vntol 1e-5",
        "--method gear",
        "--uic",
        "--preset ax",
    ] {
        let key = flags.split_whitespace().next().unwrap();
        let verdict = reject(b, HB, flags, 2, &format!("unknown option {key}"));
        gate.record(format!("hb/{key}"), verdict);
    }
}

#[test]
fn option_matrix_84() {
    let b = Bench::new();
    let mut core = Gate::default();
    temperature(&b, &mut core); // 4 devices x 6
    dynamics(&b, &mut core); // 4 presets x 7
    shunts(&b, &mut core); // 4 presets x 3
    invalid(&b, &mut core); // 8
    assert_eq!(core.0.len(), 72);

    let mut hb = Gate::default();
    legacy_hb(&b, &mut hb);
    assert_eq!(hb.0.len(), 12);
}
