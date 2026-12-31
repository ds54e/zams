//! Exercise the real SPICE front end and both AC table writers.
#[expect(dead_code, reason = "Fixture already supplies the build directory")]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/wave_a.rs"]
mod wave_a;
use wave_a::{json::parse, Fixture};

const AMPLIFIER: &str = "AC coupled transconductance amplifier
Vin in 0 DC 0.1 AC 1.25 31
Rin in gate 100
Rg gate 0 5k
Cg gate 0 10p
D1 gate 0 active
.model active D(Is=10n N=1.1 Cjo=8p)
G1 0 a gate 0 5m
R1 a 0 330
C1 a 0 12n
L1 a l1 70u
Rs1 l1 0 50
G2 0 b a 0 7m
R2 b 0 220
C2 b 0 4n
L2 b l2 6u
Rs2 l2 0 35
G3 0 out b 0 8m
R3 out 0 510
C3 out 0 120p
L3 out l3 5u
Rs3 l3 0 75
Rfb out gate 15k
Itrim 0 b 0 AC 25u -35
.ac dec 40 100 100meg
.end
";

fn compare_rows(direct: &str, recycled: &str, count: usize) -> f64 {
    let a = parse(direct);
    let b = parse(recycled);
    let (a, b) = (
        &a["runs"].array()[0]["table"],
        &b["runs"].array()[0]["table"],
    );
    let labels = |doc: &wave_a::json::Json| {
        doc["columns"]
            .array()
            .iter()
            .map(|k| k["name"].string().to_owned())
            .collect::<Vec<_>>()
    };
    let columns = labels(a);
    assert_eq!(columns, labels(b));
    assert_eq!(a["rows"].array().len(), count);
    assert_eq!(b["rows"].array().len(), count);
    let mut worst = 0_f64;
    for (x, y) in a["rows"].array().iter().zip(b["rows"].array()) {
        assert_eq!(x.at(0).to_bits(), y.at(0).to_bits());
        assert_eq!(x.array().len(), columns.len());
        assert_eq!(y.array().len(), columns.len());
        for (i, label) in columns.iter().enumerate().skip(1) {
            let (expected, got) = (x.at(i), y.at(i));
            let error = (got - expected).abs();
            assert!(
                error <= 1e-11 * expected.abs(),
                "{} Hz {label} direct={expected:e}, recycled={got:e}",
                x.at(0)
            );
            if expected != 0. {
                worst = worst.max(error / expected.abs());
            }
        }
    }
    worst
}

fn check_sweep(deck: &str, probes: &str, count: usize) -> (f64, wave_a::json::Json) {
    let f = Fixture::new(deck);
    let args = ["ac", "test.sp", "--probe", probes];
    let direct = f.full_report(&[&args[..], &["--threads", "1"]].concat());
    let recycle =
        |threads| f.full_report(&[&args[..], &["--recycle", "--threads", threads]].concat());
    // Compare every row and summary.ac_recycling byte for byte.
    let serial = recycle("1");
    assert_eq!(serial, recycle("4"));
    assert_eq!(serial, recycle("8"));
    (compare_rows(&direct, &serial, count), parse(&serial))
}

#[test]
fn ac_recycling_binds_phased_and_dc_only_voltage_ports() {
    let deck = "RC voltage ports
V1 in 0 dc 0 ac 1 30 portnum 1 z0 50
V2 in 0 dc 0 portnum 2 z0 50
C1 in 0 1n
I2 0 in dc 0 ac 0.02
.ac lin 65 1meg 2meg
.end";
    let (_, doc) = check_sweep(deck, "v(in),i(V1),i(V2)", 65);
    let first = &doc["runs"].array()[0]["table"]["rows"].array()[0];
    assert!((first.at(1) - 0.948870).abs() < 1e-6);
    assert!((first.at(2) - 0.100952).abs() < 1e-6);
}

#[test]
fn ac_recycling_matches_every_amplifier_frequency_and_reuses_lu() {
    let f = Fixture::new(AMPLIFIER);
    let args = ["ac", "test.sp", "--probe", "v(out),v(a),i(Vin),i(L2)"];
    let opt = [&args[..], &["--recycle"]].concat();
    let run = |cmd: &[&str], format, threads| {
        let args = [cmd, &["--threads", threads]].concat();
        if format == "json" {
            f.full_report(&args)
        } else {
            f.run(&args, 0)
        }
    };
    let csv = run(&opt, "csv", "1");
    assert_eq!(csv, run(&opt, "csv", "4"));
    let direct = run(&args, "json", "1");
    assert!(!direct.contains("ac_recycling"));
    let recycled = run(&opt, "json", "1");
    assert_eq!(recycled, run(&opt, "json", "4"));
    let worst = compare_rows(&direct, &recycled, 241);
    let rows = parse(&recycled);
    let direct_csv = run(&args, "csv", "1");
    assert_eq!(direct_csv.lines().next(), csv.lines().next());
    for (doc, text) in [(&rows, &csv), (&parse(&direct), &direct_csv)] {
        assert_eq!(text.lines().count(), 242);
        for (row, line) in doc["runs"].array()[0]["table"]["rows"]
            .array()
            .iter()
            .zip(text.lines().skip(1))
        {
            let fields = line.split(',').map(|s| s.parse::<f64>().unwrap());
            assert!(fields.eq(row.array().iter().map(|v| v.number())));
        }
    }

    assert!(!f
        .run(&[&args[..], &["--json"]].concat(), 0)
        .contains("ac_recycling"));
    let report = f.deterministic(&opt, 0);
    let stats = &report["summary"]["ac_recycling"].array()[0];
    let full = &rows["summary"]["ac_recycling"].array()[0];
    for key in [
        "frequencies",
        "lu_factorizations",
        "recycled_hits",
        "max_backward_error",
    ] {
        assert_eq!(stats[key].number(), full[key].number());
    }
    let lu = stats["lu_factorizations"].number();
    let hits = stats["recycled_hits"].number();
    let backward = stats["max_backward_error"].number();
    eprintln!("241 frequencies, LU {lu}, recycled hits {hits}, worst relative error {worst:e}, max row backward error {backward:e}");
    assert_eq!(stats["frequencies"].number(), 241.);
    assert!((1.0..=16.).contains(&lu));
    assert!(hits >= 200.);
    assert!(backward > 0. && backward <= 1e-12);
}

#[test]
fn ac_recycling_certifies_pex_ladder_and_high_gain_stage() {
    let mut deck = String::from(
        "PEX ladder driving a capacitively coupled gate
.options rshunt=1e12 gmin=1e-12
Vin in 0 DC 0 AC 1 -23
Rvia in p0 1m
",
    );
    let mut probes = String::from("v(in),v(p0),v(gate),v(out),i(Vin)");
    for i in 0..128 {
        let j = i + 1;
        probes.push_str(&format!(",v(p{j})"));
        deck.push_str(&format!(
            "R{i} p{i} p{j} {}m\nC{i} p{j} 0 {}f\n",
            2 + i % 7,
            1 + i % 3
        ));
    }
    deck.push_str(
        "Rend p128 0 5
Cfeed p128 gate 2f
Rgate gate 0 1e12
Cgate gate 0 1f
Gm 0 out gate 0 10m
Rload out 0 10k
Cload out 0 1f
.ac dec 25 1meg 10g
.end
",
    );
    let (worst, doc) = check_sweep(&deck, &probes, 101);
    let stats = &doc["summary"]["ac_recycling"].array()[0];
    eprintln!("PEX worst relative error {worst:e}, {stats:?}");
    assert!(worst <= 1e-11, "PEX worst relative error {worst:e}");
    assert_eq!(stats["frequencies"].number(), 101.);
    assert!(stats["max_backward_error"].number() > 0.);
    assert!(stats["max_backward_error"].number() <= 1e-14);
    // Eight independent bands plus one LU for the drive check.
    assert!((9.0..=12.0).contains(&stats["lu_factorizations"].number()));
    assert!(stats["recycled_hits"].number() >= 80.);
}

#[test]
fn ac_recycling_band_boundaries_and_summaries_are_thread_independent() {
    let mut deck = String::from("RC loads\nVin in 0 0 AC 1 -23\n");
    for i in 0..256 {
        deck.push_str(&format!(
            "G{i} 0 p{i} in 0 1m\nR{i} p{i} 0 {}k\nC{i} p{i} 0 {}p\n",
            1 + i % 3,
            10 + i % 3
        ));
    }
    for (count, bands) in [(63, 1), (64, 8), (201, 8)] {
        let deck = format!("{deck}.ac lin {count} 1meg {count}meg\n.end\n");
        let (worst, doc) = check_sweep(&deck, "v(p0),v(p1),v(p2)", count);
        assert!(
            worst <= 1e-11,
            "{count} points, worst relative error {worst:e}"
        );
        let stats = &doc["summary"]["ac_recycling"].array()[0];
        assert_eq!(stats["frequencies"].number(), count as f64);
        // One RHS check and one anchor per band. The second point
        // builds the space used by every subsequent point in that band.
        assert_eq!(stats["lu_factorizations"].number(), (1 + bands) as f64);
        assert_eq!(stats["recycled_hits"].number(), (count - 2 * bands) as f64);
        assert!((0.0..=1e-14).contains(&stats["max_backward_error"].number()));
    }
}

#[test]
fn ac_recycling_checks_shifted_ladder_voltages_against_direct_ac() {
    let mut deck = String::from("Driven RC ladder\nVin p0 0 DC 0 AC 1\n");
    for i in 0..1024 {
        let j = i + 1;
        deck.push_str(&format!(
            "R{i} p{i} p{j} 100m\nC{i} p{j} 0 {}f\n",
            50 + i % 3
        ));
        if j % 32 == 0 {
            deck.push_str(&format!("Rf{j} p{j} p0 1\n"));
        }
    }
    deck.push_str("Rend p1024 0 5\n.ac dec 25 1meg 10g\n.end\n");
    let (worst, doc) = check_sweep(&deck, "v(p16),v(p1024)", 101);
    let stats = &doc["summary"]["ac_recycling"].array()[0];
    assert!(worst <= 1e-11, "{worst:e}");
    assert!(stats["max_backward_error"].number() <= 1e-14);
    assert_eq!(stats["lu_factorizations"].number(), 9.);
    assert_eq!(stats["recycled_hits"].number(), 85.);
}

#[test]
fn ac_recycling_high_q_ladder_matches_direct_ac_after_repeated_refreshes() {
    // A transconductance drive keeps direct AC on the complex LU path.
    let mut deck = String::from("Resonant ladder\nVin in 0 0 AC 1\nGdrive 0 p2047 in 0 1m\n");
    let lc = 1. / (std::f64::consts::TAU * 1e6);
    let mut last = String::from("0");
    for i in 1..=2047 {
        deck.push_str(&format!(
            "L{i} {last} p{i} {lc}\nC{i} p{i} 0 {lc}\nR{i} p{i} 0 10k\n"
        ));
        last = format!("p{i}");
    }
    deck.push_str(".ac lin 201 500k 1.5meg\n.end\n");
    let (worst, doc) = check_sweep(&deck, "v(p2047),v(p1),i(L1)", 201);
    let stats = &doc["summary"]["ac_recycling"].array()[0];
    eprintln!("High-Q ladder worst relative error {worst:e}, {stats:?}");
    assert_eq!(worst, 0.);
    assert_eq!(stats["frequencies"].number(), 201.);
    assert_eq!(stats["lu_factorizations"].number(), 202.);
    assert_eq!(stats["recycled_hits"].number(), 0.);
    assert!(stats["max_backward_error"].number() <= 1e-11);
}

#[test]
fn ac_recycling_reports_the_first_of_two_singular_bands() {
    // At 16 and 32 Hz the two lossless tanks have exactly unit reactance.
    // Each pole is the last point of a different eight-point band.
    let f = Fixture::new(
        "Lossless tanks
Ia 0 a 0 AC 1
La a 0 0.009947183943243459
Ca a 0 0.009947183943243459
Ib 0 b 0 AC 1
Lb b 0 0.0049735919716217296
Cb b 0 0.0049735919716217296
.ac lin 64 1 64
.end
",
    );
    let failure = |threads, grid: &[&str]| {
        let output = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "ac",
                "test.sp",
                "--recycle",
                "--probe",
                "v(a),v(b)",
                "--threads",
                threads,
            ])
            .args(grid)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(4), "{output:?}");
        assert!(output.stdout.is_empty());
        output.stderr
    };
    let band = |start, stop, hz| {
        let stderr = failure(
            "1",
            &[
                "--start", start, "--stop", stop, "--scale", "lin", "--points", "8",
            ],
        );
        let message = String::from_utf8_lossy(&stderr);
        let omega = std::f64::consts::TAU * hz;
        assert!(
            message.contains(&format!("AC anchor at {omega} rad/s: singular")),
            "{message}"
        );
        stderr
    };
    let first = band("9", "16", 16.);
    assert_ne!(first, band("25", "32", 32.));
    for threads in ["1", "4", "8"] {
        assert_eq!(failure(threads, &[]), first);
    }
}

#[test]
fn ac_recycling_refreshes_when_a_small_current_is_lost_in_kcl_cancellation() {
    let f = Fixture::new(
        "Unloaded low-pass
Vin in 0 0 AC 1
R1 in out 1k
C1 out 0 1n
.end
",
    );
    // At 10 Hz the real input current is about 4 pA, from the difference
    // between two nearly identical 1 mA terms in the input node equation.
    let args = [
        "ac",
        "test.sp",
        "--probe",
        "v(out),i(Vin)",
        "--start",
        "10",
        "--stop",
        "100g",
        "--points",
        "241",
    ];
    let direct = f.full_report(&args);
    let recycled = f.full_report(&[&args[..], &["--recycle"]].concat());
    compare_rows(&direct, &recycled, 241);
    let doc = parse(&recycled);
    let stats = &doc["summary"]["ac_recycling"].array()[0];
    let lu = stats["lu_factorizations"].number();
    assert!(lu > 10. && lu < 120., "{stats:?}");
    assert!(stats["recycled_hits"].number() > 100.);
}

#[test]
fn ac_recycling_sums_phasors_and_honors_named_unit_drives() {
    let f = Fixture::new(
        "Cancelling sources
Ia 0 out 0 AC 1e20 45
Ib 0 out 0 AC 0.002 20 m=3
Ic out 0 0 AC 1e20 45
R1 out 0 90
C1 out 0 4n
.ac dec 12 1k 1meg
.end
",
    );
    for extra in [&[][..], &["--source", "iC"]] {
        let args = [
            &["ac", "--netlist", "test.sp", "--probe", "v(out)"][..],
            extra,
        ]
        .concat();
        let direct = f.full_report(&args);
        let recycled = f.full_report(&[&args[..], &["--recycle"]].concat());
        compare_rows(&direct, &recycled, 37);
    }

    // A named source replaces the entire three-copy phasor with 1 A.
    // CSV contains just the table, so compare every printed bit of it.
    let args = [
        "ac", "test.sp", "--probe", "v(out)", "--source", "Ib", "--format", "csv",
    ];
    let direct = f.run(&args, 0);
    assert_eq!(direct.lines().count(), 38);
    assert_eq!(direct, f.run(&[&args[..], &["--recycle"]].concat(), 0));
}

#[test]
fn ac_recycling_preserves_subcircuit_and_file_excitations() {
    let f = Fixture::new(
        "Hierarchical drives
.subckt stage y
Vin in 0 0 AC 0.8 27
Rin in y 1k
Itrim 0 y 0 AC 0.1m -45
.ends stage
X1 out stage
Ifile 0 out PWL FILE='drive.txt' AC 0.2m 15
Rload out 0 2k
Cload out 0 1n
.ac dec 12 1k 1meg
.end
",
    );
    std::fs::write(f.0.join("drive.txt"), "0 0\n1 0\n").unwrap();
    let base = ["ac", "test.sp", "--probe", "v(out)"];
    for source in [&[][..], &["--source", "X1.Vin"], &["--source", "Ifile"]] {
        let args = [&base[..], source].concat();
        let direct = f.full_report(&args);
        let recycled = f.full_report(&[&args[..], &["--recycle"]].concat());
        compare_rows(&direct, &recycled, 37);
    }
}

#[test]
fn ac_recycling_keeps_stepped_plots_measurements_and_reports_in_order() {
    let f = Fixture::new(
        "Stepped source impedance
.param r=1000
Vin in 0 0 AC 1
R1 in out {r}
C1 out 0 1n
.ac dec 10 1k 1meg
.meas ac gain find vm(out) at=10k
.end
",
    );
    let run = |threads| {
        let text = f.full_report(&[
            "ac",
            "--recycle",
            "test.sp",
            "--probe",
            "v(out)",
            "--set",
            "r=1000,2000",
            "--threads",
            threads,
            "--raw-out",
            "ac.raw",
            "--raw-ascii",
        ]);
        (text, std::fs::read_to_string(f.0.join("ac.raw")).unwrap())
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    assert_eq!(serial.1.matches("Plotname: AC Analysis").count(), 2);
    let doc = parse(&serial.0);
    let summaries = doc["summary"]["ac_recycling"].array();
    assert_eq!(summaries.len(), 2);
    for (i, stats) in summaries.iter().enumerate() {
        assert_eq!(stats["point"].number(), i as f64);
        assert_eq!(stats["frequencies"].number(), 31.);
        let gain =
            doc["runs"].array()[0]["measurement_runs"].array()[i]["measurements"]["gain"].number();
        let rc = (i + 1) as f64 * 1e-6;
        let expected = 1. / 1_f64.hypot(std::f64::consts::TAU * 1e4 * rc);
        assert!((gain / expected - 1.).abs() <= 1e-11);
    }
}

#[test]
fn ac_recycling_is_rejected_outside_ac_sweeps() {
    let f = Fixture::new(AMPLIFIER);
    let check = |cmd: &[&str]| {
        let args = [cmd, &["--recycle", "--json"]].concat();
        let text = f.run(&args, 2);
        let doc = parse(&text);
        let diagnostic = &doc["diagnostics"].array()[0];
        assert_eq!(diagnostic["code"].string(), "USAGE", "{text}");
        assert!(
            diagnostic["message"].string().contains("option --recycle"),
            "{text}"
        );
        assert!(doc["runs"].array().is_empty(), "{text}");
        assert!(doc["artifacts"].array().is_empty(), "{text}");
    };
    // Retired commands emit one zams.result/3 ERROR document under --json,
    // and keep stdout empty in plain mode.
    let retired_plain = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args(["tran", "test.sp", "--recycle"])
        .output()
        .unwrap();
    assert_eq!(retired_plain.status.code(), Some(2));
    assert!(retired_plain.stdout.is_empty());
    assert_eq!(
        std::str::from_utf8(&retired_plain.stderr)
            .unwrap()
            .lines()
            .collect::<Vec<_>>(),
        ["zams: tran replaced_by sim"]
    );
    let retired = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args(["tran", "test.sp", "--recycle", "--json"])
        .output()
        .unwrap();
    assert_eq!(retired.status.code(), Some(2));
    let retired_text = std::str::from_utf8(&retired.stdout).unwrap();
    let retired_doc = wave_a::json::parse(retired_text);
    assert_eq!(
        retired_doc["schema"].string(),
        "zams.result/3",
        "{retired_text}"
    );
    assert_eq!(retired_doc["status"].string(), "ERROR", "{retired_text}");
    assert_eq!(
        retired_doc["verdict"].string(),
        "INCOMPLETE",
        "{retired_text}"
    );
    assert_eq!(retired_doc["exit_code"].number(), 2., "{retired_text}");
    let retired_diag = &retired_doc["diagnostics"].array()[0];
    assert_eq!(retired_diag["code"].string(), "USAGE", "{retired_text}");
    assert_eq!(
        retired_diag["message"].string(),
        "tran replaced_by sim",
        "{retired_text}"
    );
    assert_eq!(
        std::str::from_utf8(&retired.stderr)
            .unwrap()
            .lines()
            .collect::<Vec<_>>(),
        ["zams: tran replaced_by sim"]
    );
    for cmd in [
        "sim", "dc", "op", "noise", "mc", "stb", "sp", "hb", "rf", "sens", "pss",
    ] {
        check(&[cmd, "test.sp"]);
    }
    check(&["mc", "test.sp", "--analysis", "ac"]);
    check(&["mismatch", "ac", "test.sp"]);
    check(&["rpc", "--stdio"]);
    check(&["test.sp"]);
}

#[test]
fn ac_recycling_rejects_non_affine_stamps_and_invalid_requests() {
    let reject = |f: &Fixture, options: &[&str], code, message: &str| {
        let args = [
            &["ac", "test.sp", "--probe", "v(out)", "--json"][..],
            options,
        ]
        .concat();
        let text = f.run(&args, code);
        let doc = parse(&text);
        assert!(doc["runs"].array().is_empty(), "{text}");
        assert!(doc["artifacts"].array().is_empty(), "{text}");
        assert!(
            doc["diagnostics"].array()[0]["message"]
                .string()
                .contains(message),
            "{text}"
        );
    };
    // Both drives are finite but their combined Euclidean norm overflows.
    let large = Fixture::new(
        "Large drives
Ia 0 out 0 AC 1.6e308
Ib 0 b 0 AC 1.6e308
Ra out 0 1
Rb b 0 1
.ac lin 64 42 105
.end
",
    );
    reject(&large, &["--recycle"], 4, "invalid AC excitation at 42 Hz");
    for (device, reason) in [
        ("T1 in 0 out 0 z0=50 td=1n", "transmission lines"),
        ("E1 out 0 in 0 2 TD=37p", "delay taps"),
        ("G1 0 out VALUE={v(in)*1m} TD=1n", "delay taps"),
        ("E1 out 0 LAPLACE in 0 1 / 1,1n", "LAPLACE"),
        ("G1 0 out in 0 LAPLACE 1m / 1,1n", "LAPLACE"),
        (
            "O1 in 0 out 0 wire\n.model wire LTRA(len=1 r=10 l=250n c=100p)",
            "scattering channels",
        ),
        (
            "O1 in 0 out 0 wire\n.model wire MTL(len=1 r11=10 l11=250n c11=100p)",
            "scattering channels",
        ),
        (
            "W1 N=1 in 0 out 0 RLGCMODEL=wire L=0.1\n.model wire W MODELTYPE=RLGC N=1 Ro=10 Lo=250n Co=100p",
            "scattering channels",
        ),
        (
            "Q1 out in 0 fast\n.model fast npn(bf=100 tf=20p ptf=30)",
            "BJT PTF",
        ),
    ] {
        let f = Fixture::new(&format!(
            "Frequency dependent stamp
Vin in 0 0 AC 1
{device}
Rload out 0 50
.ac dec 10 1meg 1g
.end
"
        ));
        f.run(&["ac", "test.sp", "--probe", "v(out)"], 0);
        reject(&f, &["--recycle"], 3, reason);
    }

    let channel = Fixture::new(
        "Scattering channel
Vin in 0 AC 1
Rin in out 50
Yload out 0 nport file=\"load.s1p\"
.ac lin 2 1meg 2meg
.end
",
    );
    std::fs::write(
        channel.0.join("load.s1p"),
        "# MHz S RI R 50\n0 .5 0\n1 .25 -.25\n2 .1 -.2\n",
    )
    .unwrap();
    channel.run(&["ac", "test.sp", "--probe", "v(out)"], 0);
    reject(&channel, &["--recycle"], 3, "scattering channels");

    let typed =
        Fixture::new("Typed filter\nVin in 0 AC 1\nR1 out 0 50\n.ac lin 2 1meg 2meg\n.end\n");
    for (law, reason) in [
        ("absdelay(V(in), 1n)", "delay taps"),
        ("laplace_nd(V(in), {1}, {1,1n})", "LAPLACE"),
    ] {
        std::fs::write(
            typed.0.join("filter.va"),
            format!("module m(inout electrical in,out); analog I(out) <+ -{law}; endmodule"),
        )
        .unwrap();
        let model = ["--typed-vams", "filter.va"];
        typed.run(
            &[&["ac", "test.sp", "--probe", "v(out)"][..], &model].concat(),
            0,
        );
        reject(&typed, &[&["--recycle"][..], &model].concat(), 3, reason);
    }

    // The front end rejects frequency tables before building a circuit.
    for law in [
        "E1 out 0 FREQ {V(in)}=(0 1 0)",
        "G1 out 0 FREQ(V(in))=(0 1 0)",
        "B1 out 0 V=FREQ(V(in))=(0 1 0)",
    ] {
        let f = Fixture::new(&format!(
            "Table\nVin in 0 AC 1\n{law}\nR1 out 0 50\n.ac lin 2 1meg 2meg\n.end\n"
        ));
        reject(&f, &["--recycle"], 3, "FREQ_TABLE_UNSUPPORTED");
    }

    // The native model can supply a phase stamp for direct AC, but it
    // cannot be represented by the two fixed real Jacobians.
    let delayed = Fixture::new(
        "Native phase stamp
Vdrive in 0 DC 0 AC 1
R1 in out 50
.model delayed resistor_2
N1 out 0 delayed
.ac lin 1 1G 1G
.end
",
    );
    native::compile(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_compat.c"),
        &delayed.0.join("delay.osdi"),
        &[
            "-DSTRIDE=400",
            "-DCONTRACT",
            "-DCONTRACT_DELAY",
            "-DAC_DELAY",
        ],
    );
    delayed.run(
        &["ac", "test.sp", "--probe", "v(out)", "--osdi", "delay.osdi"],
        0,
    );
    reject(
        &delayed,
        &["--recycle", "--osdi", "delay.osdi"],
        3,
        "OSDI absdelay",
    );

    let f = Fixture::new(
        "No deck excitation
Vin in 0 1
R1 in out 1k
C1 out 0 1n
.ac lin 2 10 100
.end
",
    );
    reject(&f, &["--recycle"], 3, "nonzero AC excitation");
    reject(
        &f,
        &["--recycle", "--start", "0", "--scale", "lin"],
        3,
        "positive AC frequencies",
    );
    reject(
        &f,
        &["--recycle", "--source", "bad"],
        3,
        "unknown independent source",
    );
    reject(
        &f,
        &["--recycle", "--recycle"],
        2,
        "repeated option --recycle",
    );
    reject(
        &f,
        &["--recycle", "--threads", "0"],
        2,
        "--threads requires",
    );
    reject(&f, &["--recycle=off"], 2, "unknown option --recycle");
    for mode in ["--xf", "--pz"] {
        reject(&f, &[mode, "--recycle"], 2, "unknown option --recycle");
    }
    let args = ["ac", "test.sp", "--source", "Vin", "--probe", "v(out)"];
    compare_rows(
        &f.full_report(&args),
        &f.full_report(&[&args[..], &["--recycle"]].concat()),
        2,
    );
    assert!(f
        .run(&["ac", "--recycle", "--help"], 0)
        .contains("--recycle"));
}
