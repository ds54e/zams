//! Exercise the public commands, including real recordings and child simulations.
#![forbid(unsafe_code)]

use crate::{
    cold_cli::Bench,
    json::{self, Json},
};
use std::{fs, process::Output};
use zams_cli::xwf2::Writer;

const DECK: &str = "V1 z 0 1\nV2 a 0 -2\nR1 z 0 1k\nR2 a 0 1k\n.tran 1n 4n";
const SOA: &[&str] = &["sim", "--soa", "--netlist", "case.sp"];

fn run(b: &Bench, args: &[&str], code: i32) -> Output {
    let out = b.command(args).output().unwrap();
    assert_eq!(out.status.code(), Some(code), "{args:?}: {out:?}");
    out
}

fn report(b: &Bench, args: &[&str], code: i32) -> Json {
    let out = run(b, &[args, &["--json"]].concat(), code);
    let r = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(r["schema"].string(), "zams.result/3");
    assert_eq!(r["exit_code"].number(), f64::from(code));
    r
}

fn refused_element(b: &Bench, mode: &str, name: &str, command: &[&str]) {
    let audit = report(b, &["compat", "case.sp", "--analysis", mode], 3);
    let card = audit["summary"]["cards"]
        .array()
        .iter()
        .find(|c| c["status"].string() == "unsupported")
        .unwrap();
    assert_eq!(card["element"].string(), name);
    assert_eq!(card["analysis"].string(), mode);
    assert!(card["card"].string().to_ascii_lowercase().starts_with(name));
    let out = run(b, command, 3);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains(card["diagnostic"].string()), "{err}");
    assert!(err.contains(&format!("case.sp:{}:", card["line"].number())));
}

#[test]
fn compat_periodic_switches_and_transport_delays_follow_the_selected_engine() {
    let b = Bench::new();
    let base = "V1 in 0 DC 0.7 AC 1 SIN(0.7 0.05 1meg)\nR1 in out 1k\nR2 out 0 2k\nC1 out 0 10p\nR3 x 0 1k";
    let contact =
        "V2 in y 0\nR4 y 0 1k\nW1 out x V2 sm\n.model sm csw(it=.5m ih=.1m ron=10 roff=1meg)";
    let smooth = "S1 out x in 0 sm\n.model sm sw(vt=.7 vh=-.1 ron=10 roff=1meg)";
    let delay = "E1 x 0 out 0 2 TD=1n";
    for (device, name, modes) in [
        (contact, "w1", "pss pnoise hb"),
        (smooth, "s1", "pss pac pnoise hb"),
        (delay, "e1", "pss pac pnoise pz"),
    ] {
        b.deck(&format!("{base}\n{device}\n.tran 5n 1u"));
        for mode in modes.split_whitespace() {
            let mut args = vec![mode, "case.sp", "--probe", "v(out)"];
            match mode {
                "hb" => args.extend(["--fund", "1meg", "--harmonics", "3"]),
                "pz" => args.extend(["--source", "V1"]),
                "pss" => args.extend(["--period", "1u"]),
                _ => args.extend(["--period", "1u", "--frequency", "1k"]),
            }
            refused_element(&b, mode, name, &args);
        }
        let allowed = if name == "e1" { "hb" } else { "tran" };
        b.ok(&["compat", "case.sp", "--analysis", allowed]);
    }
    // A discrete switch anywhere in the circuit triggers event shooting.
    for (device, other) in [
        (contact, ""),
        (smooth, "S2 a 0 in 0 m2\n.model m2 sw(vh=.1)\nR4 a 0 1k"),
    ] {
        b.deck(&format!("{base}\n{device}\n{other}\n.tran 5n 1u"));
        b.ok(&["compat", "case.sp", "--analysis", "pac"]);
        b.ok(&[
            "pac",
            "case.sp",
            "--period",
            "1u",
            "--frequency",
            "1k",
            "--probe",
            "v(out)",
        ]);
    }
    b.deck(&format!("{base}\nE1 x 0 out 0 2 TD=0\n.tran 5n 1u"));
    b.ok(&["compat", "case.sp", "--analysis", "pss"]);
}

#[test]
fn compat_transient_noise_locates_only_lossy_lines() {
    let b = Bench::new();
    for (name, line) in [
        ("o1", "O1 a 0 b 0 cable\n.model cable ltra(len=1 r=10 l=250n c=100p)"),
        ("w1", "W1 N=1 a 0 b 0 RLGCMODEL=cable L=1\n.model cable W MODELTYPE=RLGC N=1 Ro=10 Lo=250n Co=100p"),
    ] {
        let body = format!("V1 a 0 1\nR1 b 0 50\n{line}\n.tran 1n 10n\n.trannoise fmax=500meg seed=1");
        b.deck(&body);
        refused_element(&b, "trannoise", name, &["sim", "case.sp", "--probe", "v(b)"]);
        run(&b, &["compat", "case.sp"], 3);
        run(&b, &["case.sp"], 3);
        b.deck(&body.replace("=10 ", "=0 "));
        b.ok(&["compat", "case.sp"]);
        b.ok(&["case.sp"]);
    }
}

#[test]
fn compat_sensitivity_uses_the_bound_diode_law_and_dc_or_ac_request() {
    let b = Bench::new();
    let base = "V1 a 0 DC 1 AC 1\nR1 a b 1k\nR2 b 0 2k";
    let jfet = "J1 b 0 0 jm\n.model jm njf(vto=-2 beta=1e-4)";
    for (name, device) in [
        ("j1", jfet),
        ("d1", "D1 b 0 dm\n.model dm d(ikf=1m)"),
        ("d1", "D1 b 0 dm\n.model dm d(isr=1p)"),
        ("d1", "D1 b 0 dm\n.model dm d(jsw=1p)"),
        ("d1", "D1 b 0 dm area=2\n.model dm d(bv=10)"),
        ("e1", "E1 c 0 b 0 2 TD=1n\nR3 c 0 1k"),
        ("g1", "G1 c 0 cur='v(b)*1m' TD=1n\nR3 c 0 1k"),
    ] {
        for sweep in ["", " ac dec 1 1k 10k"] {
            b.deck(&format!("{base}\n{device}\n.sens v(b){sweep}"));
            if name == "j1" && sweep.is_empty() {
                b.ok(&["compat", "case.sp"]);
                assert!(b.ok(&["sens", "case.sp"]).contains("j1.beta"));
                continue;
            }
            refused_element(&b, "sens", name, &["sens", "case.sp"]);
            run(&b, &["compat", "case.sp"], 3);
            run(&b, &["case.sp"], 3);
            b.ok(&["compat", "case.sp", "--analysis", "op"]);
        }
    }
    for (instance, model) in [("area=2", "level=1"), ("", "bv=10")] {
        b.deck(&format!(
            "{base}\nD1 b 0 dm {instance}\n.model dm d({model})\n.sens v(b)"
        ));
        b.ok(&["compat", "case.sp"]);
        b.ok(&["case.sp"]);
    }
    b.deck(&format!(
        "{base}\nD1 b 0 dm area={{size}}\n.model dm d(bv=10)\n.param size=1\n.step param size list 1 2\n.sens v(b)"
    ));
    refused_element(&b, "sens", "d1", &["sens", "case.sp"]);
}

#[test]
fn compat_distinguishes_batch_and_standalone_sp_options() {
    let b = Bench::new();
    let ports = "simulator lang=spectre\nP1 (a 0) port num=1 r=50\nP2 (b 0) port num=2 r=50\nR1 (a b) resistor r=10";
    let pair = "P3 (c 0) port num=3 r=50\nP4 (d 0) port num=4 r=50\nR2 (c d) resistor r=10";
    let spice = "SP ports\nP1 a 0 port=1\nP2 b 0 port=2\nR1 a b 10\n.sp lin 1 1g 1g 1\n.end";
    for (file, deck, line) in [
        (
            "case.scs",
            format!("{ports}\ns1 sp freq=1G donoise=yes\no1 dc"),
            5,
        ),
        (
            "case.scs",
            format!("{ports}\n{pair}\ns1 sp freq=1G mode=mm"),
            8,
        ),
        ("case.sp", spice.into(), 5),
    ] {
        fs::write(b.0.join(file), deck).unwrap();
        let audit = report(&b, &["compat", file], 3);
        let card = audit["summary"]["cards"]
            .array()
            .iter()
            .find(|c| c["status"].string() == "unsupported")
            .unwrap();
        assert_eq!(card["line"].number(), f64::from(line));
        assert!(card["diagnostic"].string().contains("zams sp"));
        let batch = report(&b, &[file], 3);
        assert!(batch["runs"].array().is_empty());
        assert!(batch["diagnostics"].array()[0]["message"]
            .string()
            .contains(&format!("{file}:{line}")));
        b.ok(&["compat", file, "--analysis", "sp"]);
        b.ok(&["sp", file]);
    }
    fs::write(
        b.0.join("case.scs"),
        format!("{ports}\ns1 sp freq=1G\no1 dc"),
    )
    .unwrap();
    b.ok(&["compat", "case.scs"]);
    b.ok(&["case.scs"]);
}

#[test]
fn compat_keeps_flag_operands_paired_and_validates_even_without_nports() {
    let b = Bench::new();
    b.deck(DECK);
    let a = b.ok(&[
        "compat",
        "case.sp",
        "--analysis",
        "hb",
        "--fund",
        "1meg",
        "--harmonics",
        "9",
        "--json",
    ]);
    assert_eq!(
        a,
        b.ok(&[
            "compat",
            "--json",
            "--harmonics",
            "9",
            "--fund",
            "1meg",
            "case.sp",
            "--analysis",
            "hb"
        ])
    );
    assert_eq!(json::parse(&a)["summary"]["dialect"].string(), "spice");
    b.ok(&[
        "compat",
        "case.sp",
        "--analysis",
        "pss",
        "--period",
        "1n",
        "--start",
        "0",
        "--method",
        "BE",
    ]);
    for opts in [
        &["--analysis", "unknown"][..],
        &["--analysis", "ac", "--analysis", "tran"],
        &["--analysis", "hb", "--fund"],
        &["--fund", "--analysis", "hb", "1meg"],
        &["--analysis", "hb", "--fund", "NaN"],
        &["--analysis", "hb", "--fund", "0"],
        &["--analysis", "dc", "--fund", "1meg"],
        &["--analysis", "hb", "--fund", "1meg", "--fund", "2meg"],
        &["--analysis", "hb", "--fund", "1meg", "--period", "1u"],
        &["--analysis", "hb", "--harmonics", "0"],
        &["--analysis", "hb", "--harmonics", "32"],
        &["--analysis", "hb", "--harmonics", "1.5"],
        &["--analysis", "pss", "--period", "-1n"],
        &["--analysis", "pss", "--period", "0"],
        &["--analysis", "pss", "--period", "inf"],
        &["--analysis", "pss", "--start", "-1"],
        &["--analysis", "pss", "--method", "trap"],
        &["--analysis", "tran", "--method", "bogus"],
        &["--analysis", "tran", "--method", "--unknown"],
    ] {
        let r = report(&b, &[&["compat", "case.sp"], opts].concat(), 2);
        assert_eq!(r["diagnostics"].array()[0]["code"].string(), "USAGE");
    }
}

#[test]
fn compat_frequency_and_period_check_the_same_forcing_and_channel() {
    let b = Bench::new();
    let refusal = |reason: &str| {
        let check = |flag, value| {
            run(
                &b,
                &[
                    "compat",
                    "case.sp",
                    "--analysis",
                    "pss",
                    flag,
                    value,
                    "--json",
                ],
                3,
            )
        };
        let hz = check("--fund", "1meg");
        let seconds = check("--period", "1u");
        assert!(String::from_utf8_lossy(&hz.stdout).contains(reason));
        assert_eq!(hz.stdout, seconds.stdout);
    };
    b.deck("V1 z 0 PWL(0 0 1u 1)\nR1 z 0 1k\n.tran 1n 2u");
    refusal("PWL_NONPERIODIC");
    b.ok(&[
        "compat",
        "case.sp",
        "--analysis",
        "pss",
        "--fund",
        "1meg",
        "--start",
        "1u",
    ]);
    fs::write(b.0.join("match.s1p"), "# Hz S RI R 50\n1e3 0 0\n1e11 0 0\n").unwrap();
    b.deck("Vin in 0 DC 1 PULSE(0 1 0 0.1n 0.1n 10n 1u) AC 1\nR1 in out 10\nYload out 0 nport file=\"match.s1p\"\n.tran 10n 1u");
    refusal("NPORT_HB_TRUNCATED");
}

#[test]
fn compat_distinguishes_single_and_two_tone_grids() {
    let b = Bench::new();
    b.deck(DECK);
    let hb = |file, fund, k, code| {
        run(
            &b,
            &[
                "compat",
                file,
                "--analysis",
                "hb",
                "--fund",
                fund,
                "--harmonics",
                k,
            ],
            code,
        )
    };
    hb("case.sp", "1meg", "31", 0);
    hb("case.sp", "1e307", "31", 3);
    hb("case.sp", "1meg", "3,2", 3);
    fs::write(
        b.0.join("two.scs"),
        "simulator lang=spectre
V1 (in 0) vsource type=sine ampl=0.1 freq=1M
R1 (in 0) resistor r=1k
h hb fundfreqs=[1M 1.7M] harms=[3 2]\n",
    )
    .unwrap();
    hb("two.scs", "1meg", "3,2", 0);
}

#[test]
fn compat_selects_the_requested_spectre_sweep() {
    let b = Bench::new();
    fs::write(
        b.0.join("mixed.scs"),
        "simulator lang=spectre
parameters res=1k
V1 (out 0) vsource dc=1 mag=1
R1 (out 0) resistor r=1/res
s1 sweep param=res values=[1k 0] {
 small ac start=1 stop=10 lin=2
}
trans tran stop=2n step=1n
save out\n",
    )
    .unwrap();
    let check = |mode, code| report(&b, &["compat", "mixed.scs", "--analysis", mode], code);
    let tran = check("tran", 0);
    assert_eq!(tran["summary"]["dialect"].string(), "spectre");
    assert_eq!(tran["summary"]["silent_ignores"].number(), 0.);
    let ac = check("ac", 3);
    let card = ac["summary"]["cards"]
        .array()
        .iter()
        .find(|c| c["line"].number() == 4.)
        .unwrap();
    assert!(card["diagnostic"].string().contains("division by zero"));
}

#[cfg(unix)]
#[test]
fn ngspice_short_and_long_batch_flags_write_the_same_raw_data() {
    use std::os::unix::process::CommandExt;
    let b = Bench::new();
    b.deck(DECK);
    let batch = |args: &[&str], code| {
        let out = b.command(args).arg0("ngspice").output().unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?}: {out:?}");
    };
    batch(&["-b", "-r", "short.raw", "case.sp"], 0);
    batch(&["--batch", "-r", "long.raw", "case.sp"], 0);
    let raw = fs::read(b.0.join("short.raw")).unwrap();
    assert!(raw.starts_with(b"Title:"));
    assert_eq!(raw, fs::read(b.0.join("long.raw")).unwrap());
    batch(
        &["-b", "-r", "bad.raw", "--rawfile=second.raw", "case.sp"],
        2,
    );
    batch(&["-b", "-r", "one.raw", "-r", "two.raw", "case.sp"], 0);
    for file in ["one.raw", "two.raw"] {
        assert_eq!(raw, fs::read(b.0.join(file)).unwrap());
    }
    batch(&["-b", "-r", "--output", "bad.log", "case.sp"], 2);
    for file in ["bad.raw", "second.raw", "bad.log"] {
        assert!(!b.0.join(file).exists());
    }
}

fn wave(b: &Bench, file: &str, rows: &[[f64; 2]]) {
    let mut w = Writer::new(
        fs::File::create(b.0.join(file)).unwrap(),
        &["time_s".into(), "v(z)".into()],
    )
    .unwrap();
    for row in rows {
        w.row(row).unwrap();
    }
    w.finish().unwrap();
}

const LIMITS: [&str; 4] = ["0", "0.125", "0", "0"];
const ONE: &str = r#"{"corners":[{"name":"TT","a":"ref","b":"ref"}]}"#;

fn equiv(b: &Bench, input: &str, [eps, dt, width, amp]: [&str; 4], code: i32) -> String {
    fs::write(b.0.join("pvt.json"), input).unwrap();
    let out = run(
        b,
        &[
            "study",
            "equiv",
            "--pvt",
            "pvt.json",
            "--epsilon-v",
            eps,
            "--delta-t",
            dt,
            "--glitch-min-width",
            width,
            "--glitch-min-amp",
            amp,
            "--json",
        ],
        code,
    );
    let text = String::from_utf8(out.stdout).unwrap();
    let r = json::parse(&text);
    assert_eq!(r["exit_code"].number(), f64::from(code));
    if code == 3 {
        assert_eq!(
            r["summary"]["study_equiv"]["reason_code"].string(),
            "TUBE_USAGE_INVALID"
        );
    }
    text
}

#[test]
fn pvt_rejects_bad_manifests_and_limits_even_for_identical_files() {
    let b = Bench::new();
    wave(&b, "ref", &[[0., 1.], [4., 1.]]);
    equiv(&b, ONE, LIMITS, 0);
    for input in [
        r#"{"corners":[]}"#,
        r#"{"corners":[{"name":" ","a":"ref","b":"ref"}]}"#,
        r#"{"corners":[{"name":"TT","a":"ref","b":"ref"},{"name":"T\u0054","a":"ref","b":"ref"}]}"#,
        r#"{"corners":[{"name":"TT","a":"ref","b":"ref","voltage_v":1e999}]}"#,
    ] {
        equiv(&b, input, LIMITS, 3);
    }
    for i in 0..4 {
        for value in ["-1m", "NaN", "inf", "-inf"] {
            let mut limits = LIMITS;
            limits[i] = value;
            equiv(&b, ONE, limits, 3);
        }
    }
    for dt in ["0", "0.4", "1"] {
        equiv(&b, ONE, ["0", dt, "0", "0"], 3);
    }
}

#[test]
fn pvt_checks_full_spans_and_rolls_up_nonfinite_traces_in_manifest_order() {
    let b = Bench::new();
    for (name, start, end) in [
        ("ref", 0., 4.),
        ("short", 0., 2.),
        ("late", 5., 9.),
        ("shift", 0.125, 4.125),
    ] {
        wave(&b, name, &[[start, 1.], [end, 1.]]);
    }
    let mismatch = r#"{"corners":[{"name":"truncated","a":"ref","b":"short"},{"name":"disjoint","a":"late","b":"ref"}]}"#;
    let r = json::parse(&equiv(&b, mismatch, LIMITS, 1));
    let summary = &r["summary"]["study_equiv"]["pvt_summary"];
    assert_eq!(summary["failed"].number(), 2.);
    assert_eq!(summary["worst_corner"].string(), "truncated");
    equiv(
        &b,
        &ONE.replace(r#""b":"ref""#, r#""b":"short""#),
        ["0", "0.2", "0", "0"],
        3,
    );
    for (name, value) in [
        ("nan", f64::NAN),
        ("pos", f64::INFINITY),
        ("neg", f64::NEG_INFINITY),
    ] {
        wave(&b, name, &[[0., 1.], [2., value], [4., 1.]]);
    }
    wave(&b, "dup", &[[0., 1.], [0., 1.], [4., 1.]]);
    wave(&b, "single", &[[0., 1.]]);
    let mixed = r#"{"corners":[
        {"name":"failure","a":"ref","b":"late"},
        {"name":"z","a":"nan","b":"nan"},
        {"name":"a","a":"ref","b":"pos"},
        {"name":"b","a":"neg","b":"ref"},
        {"name":"c","a":"dup","b":"ref"},
        {"name":"d","a":"ref","b":"single"},
        {"name":"ok","a":"shift","b":"ref"}]}"#;
    let r = json::parse(&equiv(&b, mixed, LIMITS, 3));
    let study = &r["summary"]["study_equiv"];
    let summary = &study["pvt_summary"];
    assert_eq!(summary["worst_corner"].string(), "z");
    assert_eq!(summary["failed"].number(), 1.);
    assert_eq!(summary["inconclusive"].number(), 5.);
    assert_eq!(summary["passed"].number(), 1.);
    assert_eq!(study["corners"].array()[6]["reason_code"].string(), "PASS");
}

const CORNERS: &[&str] = &[
    "study",
    "sim",
    "--corner",
    "TT=case.sp",
    "--corner",
    "SS=case.sp",
    "--probe",
    "v(z)",
];

#[test]
fn study_rejects_empty_or_repeated_corners_and_output_collisions_before_dispatch() {
    let b = Bench::new();
    b.deck(DECK);
    for pair in ["=case.sp", "SS=", "TT=case.sp"] {
        run(
            &b,
            &["study", "sim", "--corner", "TT=case.sp", "--corner", pair],
            2,
        );
    }
    run(&b, &["study", "sim", "--probe", "v(z)"], 2);
    for flag in ["--info-out", "--flight-record"] {
        let path = b.0.join("common");
        fs::write(&path, "original").unwrap();
        let out = run(&b, &[CORNERS, &[flag, "common", "--jobs", "2"]].concat(), 2);
        assert!(out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("duplicate PVT output"));
        assert_eq!(b.text("common"), "original");
    }
}

#[test]
fn study_reserves_each_sweep_point_record_and_forwards_sim_switches() {
    let b = Bench::new();
    b.deck(DECK);
    let args = [
        CORNERS,
        &["--temp", "27,45", "--flight-record", "{corner}.zfr"],
    ]
    .concat();
    let out = run(
        &b,
        &[&args[..], &["--wave-out", "{corner}.p1.zfr"]].concat(),
        2,
    );
    assert!(String::from_utf8_lossy(&out.stderr).contains("duplicate PVT output"));
    assert!(!b.0.join("TT.p0.zfr").exists());
    run(&b, &[&args[..], &["--preset=cx", "--verbose"]].concat(), 0);
    for corner in ["TT", "SS"] {
        for i in [0, 1] {
            assert!(b.0.join(format!("{corner}.p{i}.zfr")).is_file());
        }
    }
}

#[test]
fn one_and_four_workers_produce_identical_corner_reports_recordings_and_equivalence() {
    let b = Bench::new();
    let corners = ["TT", "SS", "FS", "FF"];
    let mut study = vec!["study", "sim", "--probe", "v(z)"];
    let specs = corners.map(|name| format!("{name}={{corner}}.sp"));
    for (i, spec) in specs.iter().enumerate() {
        let r = 1000 + i * 100;
        fs::write(
            b.0.join(format!("{}.sp", corners[i])),
            format!(
                "RC\nVin in 0 PWL(0 0 1n 1 4n 0)\nR1 in z {r}\nC1 z 0 1p\n.tran 100p 5n\n.end\n"
            ),
        )
        .unwrap();
        study.extend(["--corner", spec.as_str()]);
    }
    let simulate = |n: &str| {
        let path = "{corner}.zwf";
        let out = run(
            &b,
            &[
                &study[..],
                &["--jobs", n, "--threads", n, "--wave-out", path, "--json"],
            ]
            .concat(),
            0,
        );
        let r = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let names = r["runs"]
            .array()
            .iter()
            .map(|c| c["corner"].string())
            .collect::<Vec<_>>();
        assert_eq!(names, corners);
        // Keep artifact paths identical in the reports, then save each
        // recording for the independent waveform comparisons below.
        for corner in corners {
            fs::rename(
                b.0.join(format!("{corner}.zwf")),
                b.0.join(format!("{n}-{corner}.zwf")),
            )
            .unwrap();
        }
        (
            crate::wave_a::result::serial_provenance(std::str::from_utf8(&out.stdout).unwrap()),
            out.stderr,
        )
    };
    assert_eq!(simulate("1"), simulate("4"));
    for corner in corners {
        let bytes = |n| fs::read(b.0.join(format!("{n}-{corner}.zwf"))).unwrap();
        assert_eq!(bytes(1), bytes(4));
    }
    // Equivalence itself is serial. Compare the recordings from both worker budgets.
    let compare = |n| {
        let rows =
            corners.map(|c| format!(r#"{{"name":"{c}","a":"1-{c}.zwf","b":"{n}-{c}.zwf"}}"#));
        let input = format!(r#"{{"corners":[{}]}}"#, rows.join(","));
        equiv(&b, &input, ["0", "1p", "0", "0"], 0)
    };
    assert_eq!(compare(1), compare(4));
    equiv(
        &b,
        r#"{"corners":[{"name":"wrong","a":"1-TT.zwf","b":"4-FF.zwf"}]}"#,
        ["0", "1p", "0", "0"],
        1,
    );
}

#[test]
fn soa_and_assert_catch_the_same_inter_print_pulse_as_meas_max() {
    let b = Bench::new();
    // Both print samples are low. The periodic clock tightens the step
    // ceiling for MAX, enough to move the RC peak across the limit.
    let circuit = "Vclk clk 0 SIN(0 1 1G)
Vin in 0 PULSE(0 1.5 2n 10p 10p 100p 50n)
R1 in out 1k
C1 out 0 12f
.options method=be
.tran 10n 10n
.meas tran peak max v(out)";
    let evaluate = |threads| {
        b.deck(&format!("{circuit}\n.assert v(out) max=1.499629"));
        let sim = report(&b, &["sim", "case.sp", "--threads", threads], 1);
        let peak = sim["runs"].array()[0]["measurements"]["peak"].number();
        assert!(peak > 1.499629);
        b.deck(&format!("{circuit}\n.soa v(out) 1.499629"));
        let soa = report(&b, &[SOA, &["--threads", threads]].concat(), 1);
        let check = |r: &Json, kind| {
            let checks = r["checks"].array();
            assert_eq!(checks.len(), 1);
            let c = &checks[0];
            assert_eq!(c["kind"].string(), kind);
            assert_eq!(c["status"].string(), "FAIL");
            let value = c["value"].number();
            let time = c["t_s"].number();
            assert!(value >= peak && (2e-9..2.2e-9).contains(&time));
            [value, time, c["dwell_s"].number()].map(f64::to_bits)
        };
        let observed = check(&sim, "assert");
        assert_eq!(observed, check(&soa, "soa"));
        // Removing the MAX card must not change the standalone verdict.
        b.deck(circuit.split_once(".meas").unwrap().0);
        let args = [
            "--probe",
            "v(out)",
            "--limit",
            "1.499629",
            "--threads",
            threads,
        ];
        let standalone = report(&b, &[SOA, &args].concat(), 1);
        assert_eq!(observed, check(&standalone, "soa"));
        (peak.to_bits(), observed)
    };
    let one = evaluate("1");
    assert_eq!(one, evaluate("4"));
    assert_eq!(one, evaluate("8"));
}

#[test]
fn soa_rejects_bad_absolute_limits_and_all_nonfinite_thresholds() {
    let b = Bench::new();
    b.deck(DECK);
    // Zero is a valid absolute threshold, and equality is allowed.
    for (probe, code) in [("v(z)", 1), ("v(z,z)", 0)] {
        let r = report(
            &b,
            &[SOA, &["--probe", probe, "--limit", "0"]].concat(),
            code,
        );
        assert_eq!(r["checks"].array()[0]["max"].number(), 0.);
    }
    for value in ["NaN", "inf", "-inf", "1e999", "-1", "1junk"] {
        let r = report(
            &b,
            &[SOA, &["--probe", "v(z)", "--limit", value]].concat(),
            3,
        );
        assert!(r["checks"].array().is_empty());
    }
    for card in [
        ".soa v(z) -1",
        ".assert v(z) -1",
        ".assert v(z) min=NaN",
        ".biaschk v(z) max=inf",
        ".assert v(z) max=1e999",
    ] {
        b.deck(&format!("{DECK}\n{card}"));
        assert!(run(&b, SOA, 3).stdout.is_empty());
    }
}

#[test]
fn compat_binds_advisory_monitors_in_multi_analysis_decks() {
    let b = Bench::new();
    b.deck(&format!("{DECK}\n.soa v(missing) 1\n.op"));
    let r = report(&b, &["compat", "case.sp"], 3);
    assert!(r["summary"]["cards"]
        .array()
        .iter()
        .any(|c| c["card"].string() == ".soa v(missing) 1"
            && c["diagnostic"].string().contains("unknown probe")));
    // Explicit probes override advisory cards, while assertions remain mandatory.
    run(&b, &[SOA, &["--probe", "v(z)", "--limit", "1"]].concat(), 0);
}

#[test]
fn soa_rejects_inverted_signed_bounds_on_the_resolved_probe() {
    let b = Bench::new();
    for cards in [
        ".assert v(z) min=2\n.assert v(z) max=1",
        ".assert v(z,0) max=0.5\n.assert v(z) max=3\n.biaschk V(Z) min=2",
        ".assert v(z)*i(v1) min=-1m\n.assert v(z)*i(v1) max=-2m",
    ] {
        b.deck(&format!("{DECK}\n{cards}"));
        let out = run(&b, SOA, 3);
        assert!(out.stdout.is_empty());
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            err.contains("case.sp:") && err.contains("min") && err.contains("max"),
            "{err}"
        );
        let r = report(&b, &[SOA, &["--probe", "v(a)", "--limit", "3"]].concat(), 3);
        assert!(r["checks"].array().is_empty());
        for args in [
            &["compat", "case.sp"][..],
            &["compat", "case.sp", "--analysis", "tran"],
            &["case.sp"],
        ] {
            run(&b, args, 3);
        }
    }
    // Power monitors sharing a voltage but using different branch currents are independent.
    b.deck(&format!("{DECK}\n.assert v(a) min=-2\n.assert v(a) max=-2\n.assert v(z)*i(v1) max=-0.5m\n.assert v(z)*i(v2) min=1m"));
    run(&b, &["compat", "case.sp", "--analysis", "tran"], 0);
    run(&b, SOA, 0);
}

#[test]
fn soa_checks_are_stably_sorted_while_peak_reports_keep_request_order() {
    let b = Bench::new();
    b.deck(&format!(
        "{DECK}\n.assert v(z) max=0.5\n.assert v(a) min=-1\n.assert v(z) max=0.1"
    ));
    let peaks = |n: &str| {
        let args = [SOA, &["--threads", n]].concat();
        let out = run(&b, &args, 1);
        let doc = run(&b, &[&args[..], &["--json"]].concat(), 1);
        let text = String::from_utf8(doc.stdout).unwrap();
        let r = json::parse(&text);
        assert_eq!(
            r["provenance"]["threads"].number(),
            n.parse::<f64>().unwrap()
        );
        let checks = r["checks"].array();
        let names = |rows: &[Json], key: &str| {
            rows.iter()
                .map(|c| c[key].string().to_owned())
                .collect::<Vec<_>>()
        };
        assert_eq!(names(checks, "name"), ["v(a)", "v(z)", "v(z)"]);
        assert!(checks.iter().all(|c| c["status"].string() == "FAIL"));
        assert_eq!(checks[1]["max"].number(), 0.5);
        assert_eq!(checks[2]["max"].number(), 0.1);
        assert_eq!(
            names(r["summary"]["items"].array(), "probe"),
            ["v(z)", "v(a)", "v(z)"]
        );
        // Only the envelope records the worker budget. Compare the entire
        // legacy report verbatim and every byte after the JSON provenance.
        (
            out.stdout,
            out.stderr,
            text.split_once(r#""summary":"#).unwrap().1.to_owned(),
        )
    };
    assert_eq!(peaks("1"), peaks("4"));
}
