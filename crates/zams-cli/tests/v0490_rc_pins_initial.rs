//! Black-box regressions for extracted terminals and startup directives.
#[path = "support/cold_cli.rs"]
mod cold_cli;

use cold_cli::Bench;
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
        let out = b.run(&[args, &["--threads", threads]].concat(), code == 0);
        assert_eq!(out.status.code(), Some(code), "{out:?}");
        assert!(!String::from_utf8_lossy(&out.stderr).contains("panicked"));
        out
    };
    let serial = run("1");
    let parallel = run("4");
    assert_eq!(parallel.stdout, serial.stdout);
    assert_eq!(parallel.stderr, serial.stderr);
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
