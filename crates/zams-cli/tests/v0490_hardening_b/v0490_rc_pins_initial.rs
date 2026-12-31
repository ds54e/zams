//! Black-box regressions for extracted terminals and startup directives.

use crate::cold_cli::Bench;
use std::{fs, process::Output};

const SIM: &[&str] = &["sim", "--netlist", "case.sp", "--probe", "v(out)"];
const DC: &[&str] = &[
    "dc",
    "--netlist",
    "case.sp",
    "--probe",
    "i(vd)",
    "--parasitics",
    "pins.dspf",
];

fn parity(b: &Bench, args: &[&str], code: i32) -> Output {
    let run = |threads| {
        let out = b
            .command(args)
            .args(["--threads", threads])
            .env("RAYON_NUM_THREADS", threads)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{out:?}");
        assert!(!String::from_utf8_lossy(&out.stderr).contains("panicked"));
        // Compare the binary samples too, so any nonzero ULP difference fails.
        let recording = args.windows(2).find_map(|pair| match pair[0] {
            "--raw-out" | "--wave-out" if code == 0 => Some(fs::read(b.0.join(pair[1])).unwrap()),
            _ => None,
        });
        (out, recording)
    };
    let (serial, recording) = run("1");
    let (parallel, other) = run("4");
    assert_eq!(serial.stdout, parallel.stdout);
    assert_eq!(serial.stderr, parallel.stderr);
    assert_eq!(recording, other);
    serial
}

fn rejected(b: &Bench, args: &[&str], reason: &str) -> String {
    let out = parity(b, args, 3);
    assert!(out.stdout.is_empty(), "{out:?}");
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(err.contains(reason), "expected {reason:?} in {err}");
    err
}

fn pins(b: &Bench, text: &str) {
    fs::write(b.0.join("pins.dspf"), text).unwrap();
}

// Check the named CSV column and the corresponding binary RAW sample.
fn bias(b: &Bench, args: &[&str], label: &str, expected: f64) -> String {
    let args = [args, &["--raw-out", "op.raw"]].concat();
    let csv = String::from_utf8(parity(b, &args, 0).stdout).unwrap();
    let (header, row) = csv.split_once('\n').unwrap();
    let col = header
        .split(',')
        .position(|s| s == label)
        .unwrap_or_else(|| panic!("{csv}"));
    let value: f64 = row.trim().split(',').nth(col).unwrap().parse().unwrap();
    assert!((value - expected).abs() < 1e-12, "{csv}");

    let bytes = fs::read(b.0.join("op.raw")).unwrap();
    let text = String::from_utf8_lossy(&bytes);
    let (header, _) = text.split_once("Binary:\n").unwrap();
    assert_eq!(header.matches(label).count(), 1, "{header}");
    assert!(
        header.contains(&format!("\t{col}\t{label}\tvoltage")),
        "{header}"
    );
    let offset = header.len() + "Binary:\n".len() + 8 * col;
    let sample = f64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap());
    assert_eq!(sample.to_bits(), value.to_bits());
    csv
}

fn check_extracted_net(node: &str, port: &str) {
    let b = Bench::new();
    let deck = format!("V1 in 0 1\nR1 in {node} 1k\nR2 {node} 0 1k");
    let dspf = format!(
        "*|DSPF 1.3\n*|DIVIDER /\n*|NET {node} 0\n{port}\n\
         *|I (R1:2 R1 2 O)\n*|I (R2:1 R2 1 I)\n\
         Ra R1:2 tap 50\nRb tap {node} 50\nRc {node} R2:1 300"
    );
    pins(&b, &dspf);
    let spef = format!(
        "*SPEF\n*R_UNIT 1 OHM\n*D_NET {node} 0\n*CONN\n*I R1:2 O\n*I R2:1 I\n\
         *RES\n1 R1:2 {node} 100\n2 {node} R2:1 300\n*END"
    );
    fs::write(b.0.join("pins.spef"), spef).unwrap();
    let label = format!("v({node})");
    for file in ["pins.spef", "pins.dspf"] {
        let args = ["op", "case.sp", "--parasitics", file];
        b.deck(&format!("{deck}\n.op"));
        let op = b.ok(&args);
        let header = op.lines().next().unwrap();
        assert_eq!(header.split(',').count(), 5, "{op}");
        assert!(!header.contains("%2e") && !header.contains("v(tap)"));
        b.deck(&format!("{deck}\n.save all\n.op\n.tran 1n 2n"));
        assert_eq!(bias(&b, &args, &label, 1300. / 2400.), op);

        let sim = [
            "sim",
            "case.sp",
            "--parasitics",
            file,
            "--wave-out",
            "v.zwf",
        ];
        parity(&b, &sim, 0);
        let wave = b.ok(&["wave", "query", "v.zwf", "--probe", &label]);
        let mut rows = wave.lines();
        assert_eq!(rows.next().unwrap(), format!("time_s,{label}"));
        assert_eq!(rows.clone().count(), 3);
        for row in rows {
            let v: f64 = row.split_once(',').unwrap().1.parse().unwrap();
            assert!((v - 1300. / 2400.).abs() < 1e-12, "{wave}");
        }
    }
}

#[test]
fn extracted_net_without_a_port_still_has_a_default_voltage() {
    check_extracted_net("out", "");
}

#[test]
fn extracted_dotted_net_keeps_its_public_label() {
    check_extracted_net("a.b", "*|P (a.b B 0)");

    // The literal dot must stay escaped if the public name selects a child.
    let b = Bench::new();
    b.deck(
        "V1 in 0 1\nR1 in x1.n 1k\nR2 x1.n 0 1k\nX1 0 cell\n\
            .subckt cell ref\nVchild n ref 0.4\n.ends\n.op",
    );
    pins(
        &b,
        "*|DIVIDER /\n*|NET x1.n 0\n*|P (x1.n B)\n\
              *|I (a R1 2 O)\n*|I (b R2 1 I)\nRa a x1.n 100\nRb x1.n b 100",
    );
    let args = ["op", "case.sp", "--parasitics", "pins.dspf"];
    let op = bias(&b, &args, "v(x1%2en)", 0.5);
    assert!(op.contains("v(x1.n)"), "{op}");
}

#[test]
fn extracted_controlled_sources_bind_grouped_output_pairs() {
    let b = Bench::new();
    let check = |source: &str, file: &str, expected| {
        b.deck(&format!(
            "V1 in 0 1\n{source}\nRs x y 1k\nRload y 0 1k\n.op"
        ));
        let args = ["dc", "case.sp", "--parasitics", file, "--probe", "v(y)"];
        bias(&b, &args, "v(y)", expected);
    };
    for (source, device, term, expected) in [
        ("E1 (x 0) in 0 2", "E1", 1, 2000. / 2100.),
        ("G1 (0 x) in 0 2m\nRg x 0 1k", "G1", 2, 2. / 3.),
    ] {
        let tap = format!("{device}:{term}");
        pins(
            &b,
            &format!("*|NET x 0\n*|I ({tap} {device} {term} B)\nRw x {tap} 100"),
        );
        check(source, "pins.dspf", expected);
    }
    // Move the sense pin as well. Its divider halves the input voltage.
    fs::write(
        b.0.join("pins.spef"),
        "*R_UNIT 1 OHM\n*D_NET x 0\n*CONN\n*I E1:1 O\n*RES\n1 x E1:1 100\n*END\n\
         *D_NET in 0\n*CONN\n*I E1:cp I\n*RES\n1 in E1:cp 1000\n2 E1:cp 0 1000\n*END",
    )
    .unwrap();
    for control in ["TD=1n (in, 0)", "in TD=1n 0"] {
        check(
            &format!("E1 (x, 0) {control} 2"),
            "pins.spef",
            1000. / 2100.,
        );
    }
}

#[test]
fn issue_1609_dspf_delimiter_survives_reduction_of_hierarchical_stubs() {
    let b = Bench::new();
    b.deck("V1 in 0 AC 1\nX1 in 0 cell\n.subckt cell a z\nR1 a mid 1k\nR2 mid z 1k\n.ends\n.ac lin 1 1g 1g");
    let run = |file| b.ok(&["ac", "case.sp", "--probe", "i(v1)", "--parasitics", file]);
    let spef = "*DIVIDER /\n*DELIMITER |\n*R_UNIT 1 OHM\n*C_UNIT 1 FF
*D_NET X1/mid 150
*CONN
*I X1/R1|2 B
*I X1/R2|1 B
*CAP
1 X1/mid|1 50
2 X1/mid|2 100
*RES
1 X1/R1|2 X1/mid|1 10
2 X1/mid|1 X1/R2|1 10
3 X1/mid|1 X1/mid|2 200
*END";
    fs::write(b.0.join("stub.spef"), spef).unwrap();
    let expected = run("stub.spef");
    let dspf = "*|DIVIDER /
*|DELIMITER \"|\"
*|NET X1/mid 150f
*|I (X1/R1|2 X1/R1 2 B)
*|I (X1/R2|1 X1/R2 1 B)
C1 X1/mid|1 0 50f
C2 X1/mid|2 0 100f
R1 X1/R1|2 X1/mid|1 10
R2 X1/mid|1 X1/R2|1 10
R3 X1/mid|1 X1/mid|2 200";
    pins(&b, dspf);
    assert_eq!(run("pins.dspf"), expected);
    for input in ["stub.spef", "pins.dspf"] {
        b.ok(&[
            "pdk",
            "rc",
            "--netlist",
            input,
            "--reduce",
            "out.dspf",
            "--rtol",
            "0",
        ]);
        assert!(b.text("out.dspf").contains("*|DELIMITER |\n"));
        assert_eq!(run("out.dspf"), expected);
    }
}

#[test]
fn quoted_dspf_divider_works_for_bias_emir_and_rc_inspection() {
    let b = Bench::new();
    b.deck("V1 a 0 1\nR1 a b 1k\nRL b 0 1k\n.op");
    pins(
        &b,
        r#"*|DSPF 1.3
*|DIVIDER "/"
*|DELIMITER ":"
*|NET a 0
*|P (a B 0)
*|I (R1:1 R1 1 B)
Rw1 a R1:1 500
*|NET b 0
*|P (b B 0)
*|I (R1:2 R1 2 B)
Rw2 b R1:2 500"#,
    );
    bias(
        &b,
        &["op", "case.sp", "--parasitics", "pins.dspf"],
        "v(b)",
        1. / 3.,
    );
    let rc = ["pdk", "rc", "--netlist", "pins.dspf"];
    assert_eq!(b.ok(&rc).trim(), "nodes=4 resistors=2 capacitors=0");
    // DC alone reports wire currents but cannot certify the segments.
    let args = ["emir", "case.sp", "--parasitics", "pins.dspf", "--pad", "a"];
    let emir = b.run(&args, false);
    assert_eq!(emir.status.code(), Some(5), "{emir:?}");
    let report = crate::json::parse(std::str::from_utf8(&emir.stdout).unwrap());
    let wires = report["payload"]["segments"].array();
    assert_eq!(wires.len(), 2);
    for wire in wires {
        assert!((wire["i_avg_a"].number().abs() - 1. / 3000.).abs() < 1e-12);
    }
    for bad in ["\"/.", "\"\"", "\"ab\""] {
        pins(&b, &format!("*|DIVIDER {bad}\nRw a b 1"));
        assert!(b.error(&rc).contains("invalid DSPF divider"));
    }
}

#[test]
fn extracted_port_remains_a_default_voltage_after_both_pins_move() {
    let b = Bench::new();
    pins(
        &b,
        "*|NET out 0
*|P (out B 0 0 0)
*|I (R1:2 R1 2 O 0 0 0)
*|I (R2:1 R2 1 I 0 0 0)
Ra R1:2 tap 50
Rb tap out 50
Rc out R2:1 300",
    );
    fs::write(
        b.0.join("pins.spef"),
        "*SPEF
*DELIMITER :
*R_UNIT 1 OHM
*D_NET out 0
*CONN
*P out B
*I R1:2 O
*I R2:1 I
*RES
1 R1:2 out 100
2 out R2:1 300
*END",
    )
    .unwrap();
    for save in ["", ".save all"] {
        b.deck(&format!(
            "V1 in 0 DC 1 AC 1\nR1 in out 1k\nR2 out 0 1k\n{save}\n.op\n.ac lin 2 1k 2k\n.tran 1n 2n"
        ));
        for file in ["pins.spef", "pins.dspf"] {
            let op = b.ok(&["op", "case.sp", "--parasitics", file]);
            let mut rows = op.lines();
            assert_eq!(rows.next(), Some("v(in),v(out),v(r1:2),v(r2:1),i(v1)"));
            let out: f64 = rows
                .next()
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse()
                .unwrap();
            assert!((out - 1300. / 2400.).abs() < 1e-12);
        }
        for command in ["dc", "ac", "sim"] {
            b.ok(&[
                command,
                "--netlist",
                "case.sp",
                "--parasitics",
                "pins.dspf",
                "--raw-out",
                "out.raw",
                "--raw-ascii",
            ]);
            let raw = b.text("out.raw");
            assert_eq!(raw.matches("v(out)").count(), 1, "{raw}");
            assert!(!raw.contains("v(tap)"));
        }
    }
    b.ok(&[
        "sim",
        "--netlist",
        "case.sp",
        "--parasitics",
        "pins.spef",
        "--wave-out",
        "out.xwf2",
    ]);
    b.ok(&["wave", "query", "out.xwf2", "--probe", "v(out)"]);

    // An unlisted capacitor keeps a terminal on the port. Save it once
    // for a wildcard and respect an explicit selection that omits it.
    for (save, count) in [("all", 1), ("v(in)", 0)] {
        b.deck(&format!(
            "V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\nC9 out 0 1p\n.save {save}\n.op"
        ));
        let op = b.ok(&["op", "case.sp", "--parasitics", "pins.spef"]);
        assert_eq!(op.matches("v(out)").count(), count, "{op}");
    }
}

#[test]
fn malformed_pins_never_rewrite_the_wrong_terminal() {
    let b = Bench::new();
    b.deck("Vd in 0 1\nRload in 0 1k");
    for (records, reason) in [
        ("*|I (a Rload)", "missing DSPF terminal"),
        ("*|I (a Rload 0 I)", "unknown extraction pin rload:0"),
        ("*|I (a Rgone P I)", "unresolved extraction instance rgone"),
        ("*|I (a Rload N I)", "belongs to in, deck connects 0"),
        (
            "*|I (a Rload p I)\n*|I (b RLOAD P I)",
            "duplicate extraction pin rload:p",
        ),
        (
            "*|I (a Rload + I)\n*|I (b rLoad 1 I)",
            "duplicate extraction pin rload:1",
        ),
    ] {
        pins(
            &b,
            &format!("*|NET in 0\n{records}\nRa in a 1k\nRb in b 1k"),
        );
        rejected(&b, DC, reason);
    }
    for tap in ["(0)", "a,"] {
        pins(
            &b,
            &format!("*|NET in 0\n*|I ({tap} Rload p I)\nRa in {tap} 1k"),
        );
        rejected(&b, DC, "invalid extraction tap");
    }
    pins(&b, ".subckt wire in\n+ IN\nRa in 0 1k\n.ends");
    rejected(&b, DC, "duplicate DSPF formal pin in");

    for (conn, reason) in [
        ("*I Rload: I", "expected SPEF instance:pin"),
        ("*I Rload:P I\n*I RLOAD:p I", "duplicate SPEF instance pin"),
    ] {
        pins(
            &b,
            &format!(
                "*SPEF\n*R_UNIT 1 OHM\n*D_NET in 0\n*CONN\n{conn}\n*RES\n1 in Rload:p 10\n*END"
            ),
        );
        rejected(&b, DC, reason);
    }
}

#[test]
fn empty_pin_slots_and_reserved_ground_formals_are_never_skipped() {
    let b = Bench::new();
    pins(&b, "*|NET in 0\n*|I (tap X1 p B)\nRw in tap 1k");
    for list in ["(in,,0)", "(,in,0)", "(in,0,)", "in, ,0"] {
        b.deck(&format!(
            "Vd in 0 1\n.subckt cell p n\nR1 p n 1k\n.ends\nX1 {list} cell"
        ));
        rejected(&b, DC, "missing deck terminal on x1");
    }
    for ground in ["0", "GnD"] {
        b.deck(&format!(
            "Vd in 0 1\n.subckt cell p {ground}\nR1 p {ground} 1k\n.ends\nX1 in 0 cell"
        ));
        pins(
            &b,
            &format!("*|NET 0 0\n*|I (tap X1 {ground} B)\nRw tap 0 1k"),
        );
        rejected(&b, DC, "cannot rebind ground formal x1:");
    }
}

#[test]
fn folded_pins_in_either_order_keep_the_return_resistance() {
    let b = Bench::new();
    b.deck("Vd in 0 1\nX1 (in, GnD) cell\n.subckt cell P n\nRload p n 1k\n.ends");
    let head = "*|NET IN 0\n*|I (head X1 p B)\nRh in head 500";
    let foot = "*|NET vSs 0\n*|I (foot x1 N B)\nRf foot VSS 500";
    let current = |a, z| {
        pins(&b, &format!("{a}\n{z}\n*|GROUND_NET Vss"));
        let out = parity(&b, DC, 0);
        assert!(out.stderr.is_empty());
        String::from_utf8(out.stdout).unwrap()
    };
    let csv = current(head, foot);
    assert_eq!(csv, current(foot, head));
    let amps: f64 = csv.lines().nth(1).unwrap().parse().unwrap();
    assert!((amps + 0.0005).abs() < 1e-15, "{csv}");
}

#[test]
fn explicit_spef_short_to_ground_survives_reduction() {
    let b = Bench::new();
    b.deck("Vd in 0 1\nRload in 0 1k");
    fs::write(b.0.join("wire.spef"), "*SPEF\n*R_UNIT 1 OHM\n*D_NET in 0\n*CONN\n*P in I\n*I Rload:P I\n*RES\n1 in Rload:p 1000\n2 Rload:p GND 0\n*END\n").unwrap();
    b.ok(&[
        "pdk",
        "rc",
        "--netlist",
        "wire.spef",
        "--reduce",
        "pins.dspf",
        "--rtol",
        "0",
        "--threads",
        "1",
    ]);
    let mut original = DC.to_vec();
    *original.last_mut().unwrap() = "wire.spef";
    let before = parity(&b, &original, 0).stdout;
    assert_eq!(before, b"i(vd)\n-0.001\n");
    assert_eq!(before, parity(&b, DC, 0).stdout);
}

#[test]
fn complete_pin_lists_still_need_a_conductive_path() {
    let b = Bench::new();
    b.deck("Vd in 0 1\nR1 in mid 1k\nR2 mid 0 1k");
    let taps = "*|NET mid 0\n*|I (a R1 n B)\n*|I (b R2 p B)";
    pins(&b, &format!("{taps}\nRw mid a 1k\nCcouple a b 1f"));
    rejected(&b, DC, "disconnected extraction pin r2:p on net mid");
    pins(&b, &format!("{taps}\nRw a b 2k"));
    let csv = String::from_utf8(parity(&b, DC, 0).stdout).unwrap();
    let current: f64 = csv.lines().nth(1).unwrap().parse().unwrap();
    assert!((current + 0.00025).abs() < 1e-15, "{csv}");

    pins(&b, "*|NET GND 0\n*|I (ret R2 n B)\nC1 ret 0 1p");
    rejected(&b, DC, "no conductive path to ground");
}

#[test]
fn return_contacts_include_separately_stamped_devices() {
    let b = Bench::new();
    for (node, wire, ohms) in [
        ("PaD", "*|P (pad B)\nRw ret pad 1k", 2000.),
        ("RET", "C1 ret 0 1p", 1000.),
    ] {
        pins(&b, &format!("*|NET GND 0\n*|I (ret R2 n B)\n{wire}"));
        for (drive, extra) in [
            (format!("Vret {node} 0 0"), 0.),
            (format!("Bdrv {node} 0 V=0"), 0.),
            (format!("Edrv {node} 0 in 0 0"), 0.),
            (format!("Edrv {node} 0 value={{v(in)*0}}"), 0.),
            (format!("P1 {node} 0 port=1 z0=50"), 50.),
        ] {
            b.deck(&format!("Vd in 0 1\nR2 in 0 1k\n{drive}"));
            let csv = String::from_utf8(parity(&b, DC, 0).stdout).unwrap();
            let amps: f64 = csv.lines().nth(1).unwrap().parse().unwrap();
            assert!((amps + 1. / (ohms + extra)).abs() < 1e-15, "{drive}: {csv}");
        }
    }
}

#[test]
fn rc_export_validates_ports_and_keeps_user_order_across_workers() {
    let b = Bench::new();
    b.deck("R1 near mid 1k\nR2 mid far 2k\nC1 mid Gnd 1p");
    let args = [
        "pdk",
        "rc",
        "--netlist",
        "case.sp",
        "--subckt-out",
        "link.subckt",
        "--ports",
    ];
    for (ports, reason) in [
        ("near,NEAR", "duplicate electrical port"),
        ("near,absent", "unknown reduction port"),
        ("0", "is ground"),
        ("gNd", "is ground"),
    ] {
        rejected(&b, &[&args[..], &[ports]].concat(), reason);
    }
    let err = b.error(&[&args[..], &["near,,far"]].concat());
    assert!(err.contains("nonempty names"), "{err}");
    assert!(!b.0.join("link.subckt").exists());
    let export = |threads| {
        let report = b.ok(&[
            &args[..],
            &[
                "FaR,near",
                "--threads",
                threads,
                "--touchstone-out",
                "link.s2p",
            ],
        ]
        .concat());
        assert!(report.contains("ports=FaR,near"), "{report}");
        (report, b.text("link.subckt"), b.text("link.s2p"))
    };
    assert_eq!(export("1"), export("4"));
}

#[test]
fn startup_errors_are_located_and_do_not_leak_partial_csv() {
    let b = Bench::new();
    for cmd in [".ic", ".nodeset"] {
        for (args, reason) in [
            ("V()=2", "invalid single-node target"),
            ("V(out,0)=1", "invalid single-node target"),
            ("V(out)=1 V(next)=", "missing value for V(next)"),
            ("V(out)=1,,V(out)=2", "after ','"),
            ("V(out)=1 V(OUT)=2", "conflicting"),
            ("V(out)=NaN", "non-finite"),
            ("V(out)=-iNF", "non-finite"),
            ("V(out)={+Infinity}", "non-finite"),
            ("V(out)=1e999", "non-finite"),
            ("V(out)={1/0}", "non-finite"),
            ("V(out)={0/0}", "non-finite"),
        ] {
            b.deck(&format!(
                "R1 out 0 1k\nC1 out 0 1u\n{cmd} {args}\n.tran 1n 2n"
            ));
            let err = rejected(&b, SIM, reason);
            assert!(err.contains("case.sp:4:") && err.contains(cmd), "{err}");
        }
    }
}

#[test]
fn statistical_ic_requires_an_operator_between_operands() {
    let b = Bench::new();
    for rhs in [
        "1{agauss(1,0,1)}",
        "{agauss(1,0,1)}2",
        "1'agauss(1,0,1)'",
        "1 {agauss(-1,0,1)}",
    ] {
        b.deck(&format!("R1 out 0 1k\n.ic v(out)={rhs}\n.tran 1n 2n"));
        rejected(&b, SIM, "invalid .ic value for V(out): missing operator");
    }
    let sample = |rhs| {
        b.deck(&format!(
            "R1 out 0 1k\nC1 out 0 1u\n.ic V(out)={rhs}\n.tran 1n 2n"
        ));
        parity(&b, SIM, 0).stdout
    };
    assert_eq!(sample("1+{agauss(1,0,1)}"), sample("2"));
}

#[test]
fn grounded_and_conflicting_formals_are_checked_even_with_uic() {
    let b = Bench::new();
    for cmd in [".ic", ".nodeset"] {
        b.deck(&format!(".subckt cell p\nR1 p 0 1k\n{cmd} v(P)=1\n.ends\nX1 out cell\n{cmd} v(OUT)=2\n.tran 1n 2n uic"));
        let err = rejected(&b, SIM, &format!("conflicting {cmd} values for V(out)"));
        assert!(
            err.contains("case.sp:7:") && err.contains("case.sp:4"),
            "{err}"
        );
    }
    b.deck(".subckt cell ref\n.nodeset v(ref)=1\n.ends\nX1 gNd cell\nR1 out 0 1k\n.tran 1n 2n uic");
    rejected(&b, SIM, "case.sp:3: cannot seed ground");
}

#[test]
fn startup_parameters_and_local_nodes_remain_distinct_across_steps() {
    let b = Bench::new();
    let simulate = |settings: &str| {
        b.deck(&format!(
            ".param inf=1 nan=2
.step param k list 1 2
.subckt cell p level=1
R1 local 0 1k
C1 local 0 1u
R2 p 0 1k
C2 p 0 1u
.ic V(LOCAL)={{level*k}} v(p)=level
.nodeset v(p)=level v(local)={{k*level}}
.ends
X1 out cell level=1
X2 alt cell level=2
{settings}
.tran 1n 2n uic"
        ));
        let args = [
            "sim",
            "--netlist",
            "case.sp",
            "--probe",
            "v(x1.local),v(x2.local)",
        ];
        let out = parity(&b, &args, 0);
        assert!(out.stderr.is_empty());
        String::from_utf8(out.stdout).unwrap()
    };
    let expected = simulate(".ic v(out)=1 v(alt)=2");
    assert_eq!(expected.lines().count(), 5);
    for (row, k) in expected.lines().skip(1).zip([1., 1., 2., 2.]) {
        let mut volts = row.split(',').skip(2).map(|v| v.parse::<f64>().unwrap());
        assert!((volts.next().unwrap() - k).abs() < 1e-5);
        assert!((volts.next().unwrap() - 2. * k).abs() < 1e-5);
    }
    assert_eq!(
        expected,
        simulate(".ic v(out)=INF v(alt)={NaN} v(OUT)=1\n.nodeset v(out)=inf v(alt)=nan")
    );
}

#[test]
fn unicode_and_dependency_errors_are_stable_across_threads() {
    let b = Bench::new();
    for (params, reason) in [
        ("a={1+µΩ}", "µΩ"),
        ("a={3*🛰}", "🛰"),
        ("z=zz a=aa", "undefined parameter aa"),
        ("a=b b={A+1}", "a -> b -> a (in parameter b)"),
        ("prefix=x x=y y={X+1}", "x -> y -> x (in parameter y)"),
    ] {
        b.deck(&format!(
            "* 電圧\n.param {params}\nR1 out 0 1k\n.ic v(out)=0\n.tran 1n 2n"
        ));
        let err = rejected(&b, SIM, reason);
        assert!(err.contains("case.sp:3:"), "{err}");
    }
}
