//! Exercise Xschem's saved device names through the CLI and the stock launcher.
#![forbid(unsafe_code)]
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};
use zams_cli::pdk_install::{sha256_file, Engine};

const ZAMS: &str = env!("CARGO_BIN_EXE_zams");

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
impl Bench {
    fn new(deck: &str) -> Self {
        let path = test_dir::create("op-xschem");
        fs::write(path.join("test.sp"), format!("Xschem OP\n{deck}\n.end\n")).unwrap();
        Self(path)
    }
    fn output(&self, args: &[&str]) -> std::process::Output {
        Command::new(ZAMS)
            .current_dir(&self.0)
            .env_remove("ZAMS_NGSPICE_COMPAT")
            .env_remove("ZAMS_OSDI_DIR")
            .env("ZAMS_CACHE_DIR", self.0.join("cache"))
            .env("XDG_DATA_HOME", &self.0)
            .args(args)
            .output()
            .unwrap()
    }
    fn run(&self, args: &[&str]) -> String {
        let output = self.output(args);
        assert!(output.status.success(), "{args:?} {output:?}");
        String::from_utf8(output.stdout).unwrap()
    }
    fn raw(&self) -> String {
        fs::read_to_string(self.0.join("test.raw")).unwrap()
    }
    fn mock(&self, engine: Engine) {
        let path = native::build_dir().join(engine.filename());
        let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/pdk/router_model.c");
        native::compile(
            &source,
            &path,
            &[&format!("-DMODEL_NAME=\"{}\"", engine.descriptor())],
        );
        let dest = self.0.join(engine.filename());
        fs::copy(path, &dest).unwrap();
        fs::write(
            dest.with_added_extension("sha256"),
            sha256_file(&dest).unwrap(),
        )
        .unwrap();
    }
}

fn column(plot: &str, name: &str) -> Vec<(f64, f64)> {
    let (header, values) = plot.split_once("Values:\n").unwrap();
    let labels: Vec<_> = header
        .split_once("Variables:\n")
        .unwrap()
        .1
        .lines()
        .map(|l| l.split_whitespace().nth(1).unwrap())
        .collect();
    let index = labels
        .iter()
        .position(|&s| s == name)
        .unwrap_or_else(|| panic!("{name} in {header}"));
    assert_eq!(labels.iter().filter(|&&s| s == name).count(), 1);
    values
        .trim()
        .split("\n\n")
        .map(|row| {
            let v = row.split_whitespace().nth(index + 1).unwrap();
            let (re, im) = v.split_once(',').unwrap_or((v, "0"));
            (re.parse().unwrap(), im.parse().unwrap())
        })
        .collect()
}

const MOS: &str = ".model dut nmos level=1 vto=0.4 kp=100u
.subckt cell d g
M1 d g 0 0 dut w=10u l=1u
.ends
X1 d g cell
.option savecurrents
.save v(g) @m.x1.m1[gm] @m.x1.m1[region] @m.x1.m1[id]";

#[test]
fn issue_1710_dc_raw_uses_intrinsic_mos1_terminals() {
    for analysis in [
        ".op",
        ".dc vg 1 1.5 0.25",
        ".dc vg 1 1.5 0.25 vd 1.5 1.8 0.3",
    ] {
        let b = Bench::new(&format!(
            ".model nm nmos(level=1 vto=0.5 kp=200u lambda=0.02 rs=500 rd=300)
M1 d g 0 0 nm w=20u l=1u
Vd d 0 1.8
Vg g 0 1.5
.save v(d) v(g) i(vd) @m1[id] @m1[gm] @m1[vgs] @m1[vds] @m1[region]
{analysis}"
        ));
        b.run(&["dc", "test.sp", "--raw-out", "test.raw", "--raw-ascii"]);
        let raw = b.raw();
        for (i, (supply, _)) in column(&raw, "i(vd)").into_iter().enumerate() {
            let at = |key| column(&raw, key)[i].0;
            let id = at("i(@m1[id])");
            assert!(id > 0. && (id + supply).abs() < 1e-10, "{raw}");
            assert!(at("@m1[gm]") > 0.);
            assert_eq!(at("@m1[region]"), 2.);
            assert!((at("v(@m1[vgs])") - (at("v(g)") - 500. * id)).abs() < 1e-7);
            assert!((at("v(@m1[vds])") - (at("v(d)") - 800. * id)).abs() < 1e-7);
        }
    }
}

#[test]
fn tran_recomputes_device_outputs_at_each_print_point() {
    let b = Bench::new(&format!(
        "{MOS}\nVd d 0 1.2\nVg g 0 pwl(0 0 4n 1.2)\n.tran 1n 4n"
    ));
    b.run(&[
        "sim",
        "--netlist",
        "test.sp",
        "--raw-out",
        "test.raw",
        "--raw-ascii",
    ]);
    let raw = b.raw();
    let gm = column(&raw, "@m.x1.m1[gm]");
    assert_eq!(gm.len(), 5);
    for ((value, _), expected) in gm.into_iter().zip([0., 0., 2e-4, 5e-4, 8e-4]) {
        assert!((value - expected).abs() < 1e-12, "{raw}");
    }
    assert!(column(&raw, "i(@m.x1.m1[id])")[4].0 > 3e-4);
    assert!(!raw.contains(":state:"));
}

#[test]
fn batch_tran_and_ac_keep_device_bias_with_real_and_complex_rows() {
    let mos = MOS.replace(".save ", ".save ac ");
    let b = Bench::new(&format!(
        "{mos}\nVd d 0 1.2\nVg g 0 0.8 ac 1\n.tran 1n 3n\n.ac lin 2 1 10"
    ));
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    let plots: Vec<_> = raw.split("Title: ").skip(1).collect();
    assert_eq!(plots.len(), 2);
    let (tran, ac) = (plots[0], plots[1]);
    assert_eq!(column(tran, "v(g)"), vec![(0.8, 0.); 4]);
    assert!(!tran.contains("@m.x1.m1[gm]"));
    assert_eq!(column(tran, "i(@m.x1.m1[id])").len(), 4);
    assert_eq!(column(ac, "@m.x1.m1[gm]"), vec![(0.0004, 0.); 2]);
    assert_eq!(column(ac, "@m.x1.m1[region]"), vec![(2., 0.); 2]);
    for pin in ["id", "ig", "is", "ib"] {
        assert_eq!(column(ac, &format!("i(@m.x1.m1[{pin}])")).len(), 2);
    }
}

const PULSE: &str = "Vd vdd 0 1.8
Vg g 0 pulse(0 1.8 1.2n 0.2n 1n 5n 20n)
R1 vdd d 10k
.model dut nmos level=1 vto=0.4 kp=100u
M1 d g 0 0 dut w=10u l=1u
.option savecurrents
.tran 1n 4n";

#[test]
fn batch_pulsed_gate_omits_implicit_currents_and_rejects_explicit_frozen_saves() {
    // Keep the original regression name. Both paths now have the live solution.
    for save in ["", ".save v(g) @m1[id] @m1[gm]"] {
        let b = Bench::new(&format!("{PULSE}\n{save}"));
        b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
        let raw = b.raw();
        let supply = column(&raw, "i(vd)");
        assert!(supply[1].0.abs() < 1e-10 && supply[2].0 < -1.6e-4);
        let drain = column(&raw, "i(@m1[id])");
        assert_eq!(drain.len(), 5);
        for ((id, _), (iv, _)) in drain.into_iter().zip(supply) {
            assert!((id + iv).abs() < 1e-14, "{raw}");
        }
        if !save.is_empty() {
            let gm = column(&raw, "@m1[gm]");
            assert_eq!(gm[1].0, 0.);
            assert!(gm[2].0 > 0.);
        }
    }
}

#[test]
fn capacitive_gate_tran_omits_unsampled_pin_currents_and_rejects_explicit_saves() {
    let deck = "Vd d 0 1.2
Vg g 0 pulse(0 1.2 1n 1n 1n 3n 10n)
M1 d g 0 0 dut w=10u l=1u
.model dut nmos level=1 vto=0.4 kp=100u tox=10n cgso=1n cgdo=1n
.tran 0.25n 2n 0 0.02n
.option savecurrents";
    for args in [
        &["-b", "-r", "test.raw", "test.sp", "--raw-ascii"][..],
        &[
            "sim",
            "--netlist",
            "test.sp",
            "--raw-out",
            "test.raw",
            "--raw-ascii",
        ],
    ] {
        let b = Bench::new(deck);
        b.run(args);
        let raw = b.raw();
        // At 1.75 ns the gate is charging at 1.2 V/ns (about 52 µA).
        assert!((column(&raw, "i(vg)")[7].0 + 52e-6).abs() < 2e-6, "{raw}");
        assert!(column(&raw, "i(@m1[id])")[7].0 > 1e-4);
        for (gate, meter) in column(&raw, "i(@m1[ig])").iter().zip(column(&raw, "i(vg)")) {
            assert!((gate.0 + meter.0).abs() <= 1e-12, "{raw}");
        }
        for pin in ["ig", "is", "ib"] {
            let label = format!("@m1[{pin}]");
            let name = format!("i({label})");
            let explicit = Bench::new(&format!("{deck}\n.save tran {label}"));
            explicit.run(args);
            assert_eq!(column(&raw, &name), column(&explicit.raw(), &name));
        }
    }
}

#[test]
fn tran_builtin_currents_keep_their_ordinals_after_osdi_bipolar() {
    let b = Bench::new(
        "pre_osdi ./vbic.osdi
.model oq vbic13_4t
Vq1 c1 0 0.3
Q1 c1 0 0 0 0 oq
.model np npn is=1e-16 bf=100 cje=20f cjc=12f
Vq2 c2 0 1.1
Vq3 c3 0 1.1
Vb2 b2 0 PWL(0 0.55 50p 0.6)
Vb3 b3 0 PWL(0 0.65 50p 0.71)
Q2 c2 b2 0 np
Q3 c3 b3 0 np
.model dd d is=1e-16 cjo=30f
Vd2 d2 0 0.56
Vd3 d3 0 0.69
D2 d2 0 dd
D3 d3 0 dd
.model nj njf beta=20u vto=-1
Vj2 j2 0 0.2
Vj3 j3 0 0.7
J2 j2 0 0 nj
J3 j3 0 0 nj
.save i(vq1) @q2[ic] i(vq2) @q3[ic] i(vq3) @d2[id] i(vd2) @d3[id] i(vd3) @j2[id] i(vj2) @j3[id] i(vj3)
.tran 1p 40p 0 2p",
    );
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    native::compile(&source, &b.0.join("vbic.osdi"), &["-DVBIC_TERMINAL_PROBE"]);
    b.run(&[
        "sim",
        "test.sp",
        "--wave-grid",
        "accepted",
        "--raw-out",
        "test.raw",
        "--raw-ascii",
    ]);
    let raw = b.raw();
    // The VBIC fixture draws 0.3 mA through its collector-base resistor.
    assert!((column(&raw, "i(vq1)")[0].0 + 0.3e-3).abs() <= 1e-12);
    for (kind, pin) in [("q", "ic"), ("d", "id"), ("j", "id")] {
        let [a, b] = [2, 3].map(|i| {
            let name = format!("{kind}{i}");
            let currents = column(&raw, &format!("i(@{name}[{pin}])"));
            let meter = column(&raw, &format!("i(v{name})"));
            assert!(currents.len() > 1);
            for (current, reading) in currents.iter().zip(meter) {
                assert!(
                    (current.0 + reading.0).abs() <= 1e-12,
                    "{name} {current:?} {reading:?}"
                );
            }
            currents[0].0
        });
        assert!((a - b).abs() > 1e-6, "{kind}");
    }
}

#[test]
fn incremental_drain_current_replays_displacement_on_a_cache_hit() {
    // Keep the channel off so the overlap capacitance supplies the signal.
    let b = Bench::new(
        "Vd d 0 1.2
Vg g 0 PWL(0 0 10p 0 50p 0.3)
M1 d g 0 0 nm w=10u l=1u
.model nm nmos level=1 vto=0.4 kp=100u tox=10n cgso=1n cgdo=1n
.tran 1p 60p 0 2p",
    );
    let [cold, warm] = [false, true].map(|hit| {
        let output = b.output(&[
            "sim",
            "test.sp",
            "--probe",
            "@m1[id],i(vd)",
            "--wave-grid",
            "accepted",
            "--raw-out",
            "test.raw",
            "--raw-ascii",
            "--incremental",
            "--cache-dir",
            "prefixes",
            "--verify-cold",
        ]);
        let log = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{log}");
        assert!(log.contains(&format!("cache_hit={hit}")), "{log}");
        assert!(log.contains("verify_cold_0_ulp=true"), "{log}");
        b.raw()
    });
    assert_eq!(cold, warm);
    let drain = column(&warm, "i(@m1[id])");
    assert!(drain.iter().any(|i| i.0.abs() > 1e-6));
    for (current, meter) in drain.iter().zip(column(&warm, "i(vd)")) {
        assert!((current.0 + meter.0).abs() <= 1e-12);
    }
}

#[test]
fn tran_terminal_checkpoint_replays_every_accepted_pin_bit() {
    let b = Bench::new(
        "Vd d 0 1.2
Vg g 0 PWL(0 0 10p 0 50p 1.2 70p 1.2 110p 0)
Vs s 0 0
Vb b 0 0
M1 d g s b nm w=10u l=1u
.model nm nmos level=1 vto=0.4 kp=100u tox=10n cgso=1n cgdo=1n cbd=12f cbs=8f
.tran 1p 120p 0 2p",
    );
    let samples = |name| {
        let mut reader =
            zams_cli::zwf::Reader::open(fs::File::open(b.0.join(name)).unwrap()).unwrap();
        let n = reader.rows();
        assert_eq!(reader.labels().len(), 9);
        (0..9)
            .map(|i| reader.samples(i, 0..n).unwrap())
            .collect::<Vec<_>>()
    };
    for method in ["be", "trap", "trbdf2", "gear"] {
        let run = |threads, name, extra: &[&str]| {
            b.run(
                &[
                    &[
                        "sim",
                        "test.sp",
                        "--method",
                        method,
                        "--threads",
                        threads,
                        "--wave-out",
                        name,
                        "--wave-grid",
                        "accepted",
                        "--probe",
                        "i(vd),i(vg),i(vs),i(vb),@m1[id],@m1[ig],@m1[is],@m1[ib]",
                    ][..],
                    extra,
                ]
                .concat(),
            );
            samples(name)
        };
        let full = run(
            "1",
            "full.zwf",
            &["--save-state", "edge.ckp", "--save-at", "27p"],
        );
        let disk = fs::read(b.0.join("edge.ckp")).unwrap();
        assert!(disk.windows(8).any(|s| s == b"PROBQDT1"));
        let cut = f64::from_le_bytes(disk[40..48].try_into().unwrap());
        assert!((27e-12..30e-12).contains(&cut));
        for row in 0..full[0].len() {
            for j in 1..=4 {
                let defect = full[j][row] + full[j + 4][row];
                assert!(
                    defect.abs() <= 1e-12,
                    "{method} row={row} pin={j} defect={defect:e}"
                );
            }
            assert!(full[5..].iter().map(|col| col[row]).sum::<f64>().abs() <= 1e-12);
        }
        let offset = full[0].partition_point(|&t| t <= cut);
        assert!(full[6][offset].abs() > 1e-6);
        for (threads, start, args) in [
            ("4", 0, &[][..]),
            ("8", 0, &[][..]),
            ("1", offset, &["--restart", "edge.ckp"][..]),
        ] {
            let other = run(threads, "replay.zwf", args);
            for (reference, actual) in full.iter().zip(other) {
                assert!(
                    reference[start..]
                        .iter()
                        .map(|v| v.to_bits())
                        .eq(actual.iter().map(|v| v.to_bits())),
                    "{method} threads={threads} start={start}"
                );
            }
        }
    }
}

#[test]
fn tran_displacement_closes_resistive_drain_kcl() {
    let b = Bench::new(
        "Vd supply 0 1.2
Rload d supply 1k
Vg g 0 PWL(0 0 10p 0 50p 1.2 70p 1.2 110p 0)
M1 d g 0 0 nm w=10u l=1u
.model nm nmos level=1 vto=0.4 kp=100u tox=10n cgso=1n cgdo=1n cbd=12f cbs=8f
.tran 1p 120p 0 2p
.save @m1[id] @rload[i]",
    );
    for method in ["be", "trap", "trbdf2", "gear"] {
        b.run(&[
            "sim",
            "test.sp",
            "--method",
            method,
            "--wave-grid",
            "accepted",
            "--raw-out",
            "test.raw",
            "--raw-ascii",
        ]);
        let raw = b.raw();
        let drain = column(&raw, "i(@m1[id])");
        // With Vgs below threshold the gate overlap can push current out of D.
        assert!(drain.iter().any(|&(id, _)| id < -1e-6));
        for ((id, _), (ir, _)) in drain.into_iter().zip(column(&raw, "i(@rload[i])")) {
            assert!((id + ir).abs() <= 1e-12, "{method} id={id} ir={ir}");
        }
    }
}

#[test]
fn control_op_pin_current_does_not_force_a_transient_save() {
    let b = Bench::new(
        &PULSE
            .replace(".option savecurrents", ".save tran @m1[id]")
            .replace(
                ".tran 1n 4n",
                ".control
set filetype=ascii
op
write op.raw @m1[is]
tran 1n 4n
write test.raw
.endc",
            ),
    );
    b.run(&["-b", "test.sp"]);
    let op = fs::read_to_string(b.0.join("op.raw")).unwrap();
    assert_eq!(column(&op, "i(@m1[is])").len(), 1);
    let tran = b.raw();
    assert!(!tran.contains("@m1[is]"));
    assert_eq!(column(&tran, "i(@m1[id])").len(), 5);
}

#[test]
fn savecurrents_uic_does_not_solve_a_floating_gate_at_dc() {
    let b = Bench::new(
        "Vd vdd 0 1.8
C1 a 0 1f ic=1
.model dut nmos level=1 vto=0.4 kp=100u
M1 vdd a b 0 dut w=10u l=1u
Cb b 0 1f
.option savecurrents
.tran 1n 5n uic",
    );
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    assert_eq!(column(&raw, "v(a)")[0].0, 1.);
    assert!(column(&raw, "v(b)")[1].0 > 0.5);
    assert_eq!(column(&raw, "i(@m1[id])").len(), 6);
    b.run(&[
        "sim",
        "--netlist",
        "test.sp",
        "--raw-out",
        "test.raw",
        "--raw-ascii",
    ]);
    assert_eq!(column(&b.raw(), "i(@m1[id])").len(), 6);
}

#[test]
fn verify_ngspice_compares_public_probes_and_preserves_live_raw_currents() {
    let b = Bench::new(PULSE);
    let dir = osdi_dir::osdi_dir();
    let mut args = vec![
        "sim",
        "--netlist",
        "test.sp",
        "--verify-ngspice",
        "--raw-out",
        "test.raw",
        "--raw-ascii",
    ];
    if zams_cli::env_compat::bundled_ngspice(&dir).is_file() {
        args.extend(["--osdi-dir", dir.to_str().unwrap()]);
    } else if Command::new("ngspice").arg("--version").output().is_err() {
        eprintln!("ngspice unavailable");
        return;
    }
    b.run(&args);
    let raw = b.raw();
    assert!(!raw.contains(":state:"));
    let drain = column(&raw, "i(@m1[id])");
    assert!(drain[1].0.abs() < 1e-10 && drain[2].0 > 1.6e-4);
    for ((id, _), (supply, _)) in drain.into_iter().zip(column(&raw, "i(vd)")) {
        assert!((id + supply).abs() < 1e-14);
    }

    // Private PSP nodes cannot be sent to ngspice. Keep the public trace.
    let psp = dir.join("osdi/psp103.osdi");
    if psp.is_file() {
        let b = Bench::new(
            "Vd d 0 1.2
Vg g 0 0.8
.model dut psp103va
N1 d g 0 0 dut w=10u l=1u
.option savecurrents
.tran 1n 4n",
        );
        args.extend(["--osdi", psp.to_str().unwrap()]);
        let out = b.output(&args);
        assert!(out.status.success(), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("omits implicit device currents"));
        let raw = b.raw();
        assert_eq!(column(&raw, "i(vd)").len(), 5);
        assert!(!raw.contains(":state:") && !raw.contains("@n1["));
    }
}

#[test]
fn batch_ac_binds_one_thousand_mos_current_sets() {
    use std::fmt::Write;
    let mut deck =
        String::from("Vd d 0 1.2\nVg g 0 0.8 ac 1\n.model dut nmos level=1 vto=.4 kp=100u\n");
    for i in 0..1000 {
        writeln!(deck, "M{i} d g 0 0 dut w=1u l=1u").unwrap();
    }
    deck.push_str(".option savecurrents\n.ac lin 1 1 1");
    let b = Bench::new(&deck);
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    assert_eq!(raw.matches("i(@m").count(), 4000);
    assert_eq!(column(&raw, "i(@m0[id])"), column(&raw, "i(@m999[id])"));
}

#[test]
fn mos1_pmos_currents_and_voltages_match_ngspice() {
    let b = Bench::new(
        "Vd d 0 -1.2
Vg g 0 -0.8
Vb b 0 0.1
.model dut pmos level=1 vto=-.45 kp=100u
M1 d g 0 b dut w=10u l=1u
.option savecurrents
.save @m1[vgs] @m1[vds] @m1[vbs] @m1[vdsat] @m1[vth]
.op",
    );
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    // Convert ngspice 47 currents to pin polarity. Nonzero body bias tests ib.
    for (name, expected) in [
        ("i(@m1[id])", -6.125000131e-5),
        ("i(@m1[is])", 6.124999989e-5),
        ("i(@m1[ib])", 1.42e-12),
        ("v(@m1[vgs])", 0.8),
        ("v(@m1[vds])", 1.2),
        ("v(@m1[vbs])", -0.1),
        ("v(@m1[vth])", -0.45),
        ("v(@m1[vdsat])", -0.35),
    ] {
        assert!(
            (column(&raw, name)[0].0 / expected - 1.).abs() < 1e-7,
            "{name} in {raw}"
        );
    }
}

#[test]
fn mos1_temperature_and_reverse_mode_use_the_active_source() {
    let b = Bench::new(
        "Vd d 0 1.2
Vg g 0 0.4
.model dut nmos level=1 vto=.45 kp=100u
M1 d g 0 0 dut w=10u l=1u
M2 d g 0 0 dut w=10u l=1u temp=27
M3 d g 0 0 dut w=10u l=1u dtemp=-98
.temp 125
.save @m1[vth] @m1[vdsat] @m1[region] @m2[vth] @m3[region]
.op",
    );
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    assert!((column(&raw, "v(@m1[vth])")[0].0 - 0.351369835).abs() < 1e-8);
    assert!((column(&raw, "v(@m1[vdsat])")[0].0 - 0.048630165).abs() < 1e-8);
    assert_eq!(column(&raw, "@m1[region]")[0].0, 2.);
    assert_eq!(column(&raw, "v(@m2[vth])")[0].0, 0.45);
    assert_eq!(column(&raw, "@m3[region]")[0].0, 3.);

    let b = Bench::new(
        "Vd d 0 0.3
Vg g 0 0.9
.model dut nmos level=1 vto=.4 kp=100u
M1 0 g d 0 dut w=10u l=1u
.save @m1[gm] @m1[gds]
.op",
    );
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    assert!((column(&raw, "@m1[gm]")[0].0 - 3e-4).abs() < 1e-11);
    assert!((column(&raw, "@m1[gds]")[0].0 - 2e-4).abs() < 1e-11);
}

#[test]
fn issue_1072_spectre_mos1_currents_match_spice_across_output_paths() {
    let b = Bench::new("");
    let native = include_str!("../../../../tests/fixtures/issues/1072/native.scs");
    let spice = native.replace(
        "M1 (out in 0 0) nm w=1u l=1u",
        "simulator lang=spice\nM1 out in 0 0 nm w=1u l=1u\nsimulator lang=spectre",
    );
    for (mode, card) in [
        ("op", "o1 dc"),
        ("dc", "o1 dc dev=V1 param=dc start=0 stop=1 step=0.5"),
        ("sim", "t1 tran step=1n stop=2n"),
    ] {
        let run = |deck: &str| {
            fs::write(b.0.join("dut.scs"), deck.replace("o1 dc", card)).unwrap();
            b.run(&["dut.scs", "-o", "out.csv"]);
            let csv = fs::read_to_string(b.0.join("out.csv")).unwrap();
            b.run(&[
                mode,
                "--netlist",
                "dut.scs",
                "--raw-out",
                "test.raw",
                "--raw-ascii",
            ]);
            (csv, b.raw())
        };
        let output = run(native);
        assert_eq!(output, run(&spice));
        let (csv, raw) = output;
        let header = csv.lines().next().unwrap();
        let drain = column(&raw, "i(@m1[id])");
        assert!(header.contains("i(@m1[id])"));
        assert!((drain.last().unwrap().0 - 12.5e-6).abs() < 2e-12);
        if mode == "dc" {
            assert_eq!(drain.len(), 3);
            assert_eq!(drain[0].0, 0.);
        }
        for pin in ["ig", "is", "ib"] {
            let label = format!("i(@m1[{pin}])");
            assert!(header.contains(&label));
            assert!(raw.contains(&label));
        }
    }
}

#[test]
fn issue_1072_spectre_terminal_selectors_distinguish_mos1_and_branch_currents() {
    let b = Bench::new("");
    let deck = include_str!("../../../../tests/fixtures/issues/1072/native.scs")
        .replace("opts options currents=all", "save M1:1 M1:d V1:1");
    fs::write(b.0.join("dut.scs"), deck).unwrap();
    b.run(&["dut.scs", "-o", "out.csv"]);
    let csv = fs::read_to_string(b.0.join("out.csv")).unwrap();
    assert_eq!(csv.lines().next(), Some("i(@m1[id]),i(v1)"));
    let row = csv.lines().nth(1).unwrap();
    let (id, supply) = row.split_once(',').unwrap();
    assert!((id.parse::<f64>().unwrap() + supply.parse::<f64>().unwrap()).abs() < 1e-14);
}

#[test]
fn issue_1072_spectre_mos1_binds_hierarchical_and_explicit_probes() {
    let b = Bench::new("");
    let deck = include_str!("../../../../tests/fixtures/issues/1072/native.scs")
        .replace(
            "opts options currents=all",
            "simulator lang=spice\n.options savecurrents\nsimulator lang=spectre",
        )
        .replace(
            "M1 (out in 0 0) nm w=1u l=1u",
            "subckt cell (d g)\nM1 (d g 0 0) nm w=1u l=1u m=2\nends cell\nX1 (out in) cell",
        );
    fs::write(b.0.join("dut.scs"), &deck).unwrap();
    let run = |args: &[&str]| {
        b.run(
            &[
                &["op", "dut.scs", "--raw-out", "test.raw", "--raw-ascii"][..],
                args,
            ]
            .concat(),
        );
        b.raw()
    };
    let raw = run(&[]);
    let id = column(&raw, "i(@m.x1.m1[id])");
    assert!((id[0].0 - 25e-6).abs() < 2e-12);
    assert_eq!(
        column(&run(&["--probe", "@x1.m1[id]"]), "i(@x1.m1[id])"),
        id
    );
    let pins = deck.replace(
        "o1 dc",
        "save X1.M1:d X1.M1:1 X1.M1:g X1.M1:s X1.M1:b\no1 dc",
    );
    fs::write(b.0.join("dut.scs"), pins).unwrap();
    b.run(&["dut.scs", "-o", "out.csv"]);
    let csv = fs::read_to_string(b.0.join("out.csv")).unwrap();
    assert_eq!(
        csv.lines().next(),
        Some("i(@m.x1.m1[id]),i(@m.x1.m1[ig]),i(@m.x1.m1[is]),i(@m.x1.m1[ib]),i(v1)")
    );
    let renamed = deck.replace("M1 (d", "Dut (d");
    fs::write(b.0.join("dut.scs"), renamed).unwrap();
    assert_eq!(column(&run(&[]), "i(@x1.dut[id])"), id);
}

#[test]
fn dc_regions_and_signed_terminal_currents_include_tied_source_and_bulk() {
    let b = Bench::new(&format!("{MOS}\nVd d 0 0.3\nVg g 0 0\n.dc vg 0 0.8 0.2"));
    b.run(&[
        "dc",
        "--netlist",
        "test.sp",
        "--raw-out",
        "test.raw",
        "--raw-ascii",
    ]);
    let raw = b.raw();
    let regions: Vec<_> = column(&raw, "@m.x1.m1[region]")
        .iter()
        .map(|v| v.0)
        .collect();
    assert_eq!(regions, [0., 3., 3., 2., 1.]);
    let currents = ["id", "ig", "is", "ib"].map(|p| column(&raw, &format!("i(@m.x1.m1[{p}])")));
    for (i, (vd, _)) in column(&raw, "i(vd)").iter().enumerate() {
        assert!((vd + currents[0][i].0).abs() < 1e-14);
        assert!(currents.iter().map(|v| v[i].0).sum::<f64>().abs() < 1e-14);
    }
    assert!(currents[0][4].0 > 7e-5 && currents[2][4].0 < 0.);
    assert!(!raw.contains("v(d)"));
}

#[test]
fn installed_sg13g2_routes_q_aliases_and_keeps_mos_only_installation_optional() {
    let b = Bench::new(
        "Vc c 0 1.2
Vb b 0 0.8
.model dut npn level=9
.subckt cell c b
Qnpn13g2 c b 0 0 dut
.ends
Xq1 c b cell
.save @q.xq1.qnpn13g2[current]
.op",
    );
    b.mock(Engine::Psp103);
    b.mock(Engine::Vbic);
    let output = b.run(&["pdk", "install", "sg13g2", "--from", "."]);
    assert_eq!(output.lines().count(), 1);
    assert!(output.trim().ends_with(Engine::Psp103.filename()));
    fs::remove_file(b.0.join(Engine::Vbic.filename())).unwrap();
    let report = b.run(&["pdk", "doctor", "--json"]);
    assert!(
        report.contains(r#""descriptor":"vbic13_4t","installed":true"#),
        "{report}"
    );
    let out = b.run(&["op", "--netlist", "test.sp"]);
    assert!(out.starts_with("@q.xq1.qnpn13g2[current]\n"), "{out}");
}

#[test]
fn doctor_lists_missing_berkeley_outputs_and_rebuild_command() {
    let b = Bench::new(".op");
    b.mock(Engine::Bsim4);
    b.run(&["pdk", "install", "bsim4-ecl", "--from", "."]);
    for flags in [&["pdk", "doctor"][..], &["pdk", "doctor", "--json"]] {
        let text = b.run(flags);
        for word in [
            "stale bsim4_ecl",
            "ng_cgso",
            "ng_cgdo",
            "python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py",
            "zams pdk install bsim4-ecl",
        ] {
            assert!(text.contains(word), "{text}");
        }
    }
}

#[cfg(unix)]
#[test]
fn launcher_and_opt_in_shim_accept_stock_argument_lists() {
    let b = Bench::new("V1 d 0 1\nR1 d 0 1k\n.op");
    fs::rename(b.0.join("test.sp"), b.0.join("my deck.sp")).unwrap();
    let link = b.0.join("linked ngspice");
    let copy = b.0.join("NGSPICE.EXE");
    let hard = b.0.join("zams-ngspice");
    // Keep the writable descriptor in the child so a concurrent fork
    // cannot inherit it and make exec fail with ETXTBSY.
    assert!(Command::new("cp")
        .arg(ZAMS)
        .arg(&copy)
        .status()
        .unwrap()
        .success());
    fs::hard_link(&copy, &hard).unwrap();
    std::os::unix::fs::symlink(&copy, &link).unwrap();
    for program in [copy, hard, link] {
        for args in [
            &["-b", "-r", "chosen file.raw", "my deck.sp"][..],
            &["--batch", "my deck.sp"],
            &["-b", "my deck.sp"],
            &["my deck.sp"],
        ] {
            let out = Command::new(&program)
                .env("ZAMS_BIN", ZAMS)
                .current_dir(&b.0)
                .args(args)
                .output()
                .unwrap();
            assert!(out.status.success(), "{out:?}");
            assert!(out.stderr.is_empty());
            if !args.contains(&"-r") {
                let file = b.0.join("my deck.raw");
                if args.len() == 1 {
                    assert!(!file.exists());
                } else {
                    assert!(fs::read(&file).unwrap().starts_with(b"Title: "));
                    fs::remove_file(file).unwrap();
                }
                assert!(String::from_utf8_lossy(&out.stdout).contains("op"));
                continue;
            }
            let file = b.0.join("chosen file.raw");
            assert!(fs::read(&file).unwrap().starts_with(b"Title: "));
            fs::remove_file(file).unwrap();
        }
    }
}

#[test]
fn real_vbic_matches_all_thirteen_ihp_menu_fields() {
    let path = osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !path.is_file() {
        assert!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
            "missing {}",
            path.display()
        );
        return;
    }
    let card = include_str!("../../../../tests/real_circuits/sg13g2_lna/npn13g2.inc")
        .replace("vbic13_4t", "npn level=9");
    // ngspice-47 level 9, typical Nx=1 core at 27 C, Vc=1.2 and Vb=0.8.
    let fields = [
        ("gm", 4.81026392e-3),
        ("go", -5.18018852e-7),
        ("gmu", 4.16203573e-8),
        ("gpi", 5.99270679e-6),
        ("gx", 1.48684146e-2),
        ("vbe", 0.796172864),
        ("vbc", -0.386184117),
        ("ib", 1.61860478e-7),
        ("ic", 1.33500965e-4),
        ("cbe", 3.74716399e-15),
        ("cbc", 3.59104412e-16),
        ("cbep", 8.34835760e-16),
        ("cbcp", 1.12084328e-15),
    ];
    let save = fields
        .map(|(p, _)| format!("@q.xq1.qnpn13g2[{p}]"))
        .join(" ");
    let circuit = format!(
        "Vc c 0 1.2
Vb b 0 0.8
{card}
.subckt cell c b
Qnpn13g2 c b 0 0 dut
.ends
Xq1 c b cell
.save {save}"
    );
    let b = Bench::new(&format!("{circuit}\n.op"));
    b.run(&[
        "-b",
        "-r",
        "test.raw",
        "test.sp",
        "--raw-ascii",
        "--osdi",
        path.to_str().unwrap(),
    ]);
    let raw = b.raw();
    for (p, expected) in fields {
        let key = format!("@q.xq1.qnpn13g2[{p}]");
        let name = match &p[..1] {
            "i" => format!("i({key})"),
            "v" => format!("v({key})"),
            _ => key,
        };
        let actual = column(&raw, &name)[0].0;
        assert!(
            (actual / expected - 1.).abs() < 0.01,
            "{name} = {actual}, expected {expected}"
        );
    }

    let extras = ["ie", "is", "vce", "beta", "cje", "cjc", "ft"]
        .map(|p| format!("@q.xq1.qnpn13g2[{p}]"))
        .join(" ");
    let sweep = Bench::new(&format!("{circuit}\n.save {extras}\n.dc vb 0.8 0.9 0.1"));
    sweep.run(&[
        "-b",
        "-r",
        "test.raw",
        "test.sp",
        "--raw-ascii",
        "--osdi",
        path.to_str().unwrap(),
    ]);
    let raw = sweep.raw();
    let get = |name| column(&raw, name)[1].0;
    assert!((get("@q.xq1.qnpn13g2[gmu]") / 2.680666069e-8 - 1.).abs() < 0.01);
    let beta = get("i(@q.xq1.qnpn13g2[ic])") / get("i(@q.xq1.qnpn13g2[ib])");
    assert!((get("@q.xq1.qnpn13g2[beta]") - beta).abs() < 1e-8);
    assert_eq!(get("@q.xq1.qnpn13g2[cje]"), get("@q.xq1.qnpn13g2[cbe]"));
    assert_eq!(get("@q.xq1.qnpn13g2[cjc]"), get("@q.xq1.qnpn13g2[cbc]"));
    assert!(get("@q.xq1.qnpn13g2[ft]") > 1e9);
    assert!(get("v(@q.xq1.qnpn13g2[vce])") > 1.);

    let ramp = circuit.replace("Vb b 0 0.8", "Vb b 0 pwl(0 0.7 3n 0.85)");
    let tran = Bench::new(&format!("{ramp}\n.tran 1n 3n"));
    tran.run(&[
        "sim",
        "--netlist",
        "test.sp",
        "--raw-out",
        "test.raw",
        "--raw-ascii",
        "--osdi",
        path.to_str().unwrap(),
    ]);
    let gm = column(&tran.raw(), "@q.xq1.qnpn13g2[gm]");
    assert!(gm[0].0 < gm[1].0 && gm[1].0 < gm[2].0);
}

#[test]
fn real_berkeley_pmos_region_and_savecurrents_follow_ngspice_polarity() {
    let path = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !path.is_file() {
        assert!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
            "missing {}",
            path.display()
        );
        return;
    }
    // Series resistance gives the DSO two private nodes. Sampling the
    // external currents must restore the compact mapping before reading gm.
    let b = Bench::new(
        "Vd d 0 -1.2
Vg g 0 -0.8
.model dut pmos level=54 vth0=-.45 rsh=1
M1 d g 0 0 dut w=10u l=1u nrd=1 nrs=1
.option savecurrents
.save @m1[region] @m1[gm]
.op",
    );
    b.run(&[
        "-b",
        "-r",
        "test.raw",
        "test.sp",
        "--raw-ascii",
        "--osdi",
        path.to_str().unwrap(),
    ]);
    let raw = b.raw();
    assert_eq!(column(&raw, "@m1[region]"), [(2., 0.)]);
    assert!(
        (column(&raw, "i(@m1[id])")[0].0 + 9.489645382627358e-5).abs() < 1e-10,
        "{raw}"
    );
    assert!((column(&raw, "@m1[gm]")[0].0 - 5.405946829136639e-4).abs() < 1e-10);
    assert!(column(&raw, "i(@m1[is])")[0].0 > 0.);
}

#[test]
fn issue_1717_saved_psp_small_signal_outputs_match_device_totals() {
    let path = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    if !path.is_file() {
        return;
    }
    let lib = path.to_str().unwrap();
    let b = Bench::new(
        ".model np psp103va type=1
Vd d 0 1.2
Vg g 0 1
M1 d g 0 0 np w=10u l=1u m=3
.save i(vd) @m1[id] @m1[gm] @m1[gds] @m1[cgg] @m1[vth]
.op",
    );
    let table = b.run(&["op", "test.sp", "--osdi", lib, "--devices"]);
    let row: Vec<_> = table.lines().nth(1).unwrap().split(',').collect();
    b.run(&[
        "op",
        "test.sp",
        "--osdi",
        lib,
        "--raw-out",
        "test.raw",
        "--raw-ascii",
    ]);
    let raw = b.raw();
    for (name, index) in [
        ("@m1[gm]", 1),
        ("@m1[gds]", 2),
        ("v(@m1[vth])", 3),
        ("@m1[cgg]", 5),
        ("i(@m1[id])", 7),
    ] {
        let total: f64 = row[index].parse().unwrap();
        assert_eq!(column(&raw, name)[0].0, total, "{name}");
    }
}

#[test]
fn issue_1124_psp_pin_currents_follow_interchange_without_changing_raw_outputs() {
    let path = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    if !path.is_file() {
        return;
    }
    let lib = path.to_str().unwrap();
    let b = Bench::new("");
    let read = |cmd, deck: &str| {
        fs::write(b.0.join("test.sp"), deck).unwrap();
        let [one, four] = ["1", "4"].map(|workers| {
            b.run(&[
                cmd,
                "test.sp",
                "--osdi",
                lib,
                "--threads",
                workers,
                "--raw-out",
                "test.raw",
                "--raw-ascii",
            ]);
            b.raw()
        });
        assert_eq!(one, four);
        one
    };
    let deck = include_str!("../../../../tests/fixtures/issues/1124/op.sp")
        .replace(".save all", ".save all @m1[ide] @m1[ise] @m1[sdint]");
    for polarity in [1., -1.] {
        for reversed in [false, true] {
            let vd = if reversed { -0.5 } else { 0.5 } * polarity;
            let source = deck
                .replace("type=1", &format!("type={polarity}"))
                .replace("0 -0.5", &format!("0 {vd}"))
                .replace("0 0.8", &format!("0 {}", 0.8 * polarity))
                .replace("0 -0.6", &format!("0 {}", -0.6 * polarity));
            let raw = read("op", &source);
            let at = |name| column(&raw, name)[0].0;
            let (id, is) = (at("i(@m1[id])"), at("i(@m1[is])"));
            let (ide, ise) = (at("i(@m1[ide])"), at("@m1[ise]"));
            assert_eq!(at("@m1[sdint]") < 0., reversed);
            assert_eq!(
                (id, is),
                if reversed {
                    (polarity * ise, polarity * ide)
                } else {
                    (polarity * ide, polarity * ise)
                }
            );
            // Saved MOS currents use the same polarity convention as MOS1.
            assert!((id + at("i(vd)")).abs() < 2e-12, "{raw}");
            let [one, four] = ["1", "4"].map(|threads| {
                b.run(&[
                    "op",
                    "test.sp",
                    "--osdi",
                    lib,
                    "--threads",
                    threads,
                    "--info",
                    "oppoint",
                ])
            });
            assert_eq!(one, four);
            assert!(one.contains(&format!("\"reversed\":{reversed}")), "{one}");
        }
    }
    let raw = read(
        "sim",
        include_str!("../../../../tests/fixtures/issues/1124/pass.sp"),
    );
    let id = column(&raw, "i(@m1[id])");
    let supply = column(&raw, "i(vin)");
    for k in [20, 220] {
        // The small difference is displacement current at the print point.
        assert!((id[k].0 + supply[k].0).abs() < 1e-6);
    }
    assert!(id[20].0 > 1e-4 && id[220].0 < -1e-4);
}

#[test]
fn real_psp_transient_uses_private_nodes_and_keeps_channel_and_terminal_names() {
    let path = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    if !path.is_file() {
        assert!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
            "missing {}",
            path.display()
        );
        return;
    }
    let b = Bench::new("Vd d 0 1.2
Vg g 0 pwl(0 0 4n 1.2)
.model dut psp103va
N1 d g 0 0 dut w=10u l=1u
.option savecurrents
.save @n1[gm] @n1[gds] @n1[vth] @n1[vds] @n1[ids] @n1[ide] @n1[vgs] @n1[vdss] @n1[cgg] @n1[cgsol] @n1[cgdol]
.tran 1n 4n");
    b.run(&[
        "sim",
        "--netlist",
        "test.sp",
        "--raw-out",
        "test.raw",
        "--raw-ascii",
        "--osdi",
        path.to_str().unwrap(),
    ]);
    let raw = b.raw();
    let gm = column(&raw, "@n1[gm]");
    // RAW includes the initial bias before the four print samples.
    assert_eq!(column(&raw, "time")[0].0, 0.);
    assert!(gm[4].0 > gm[1].0 && gm[4].0 > 0.);
    assert_eq!(column(&raw, "i(@n1[ide])").len(), 5);
    for (id, meter) in column(&raw, "i(@n1[id])").iter().zip(column(&raw, "i(vd)")) {
        assert!((id.0 + meter.0).abs() <= 1e-12, "{raw}");
    }
    assert_eq!(column(&raw, "i(@n1[ids])").len(), 5);
}

#[test]
fn sg13g2_keeps_psp_when_optional_vbic_is_unverified_or_invalid() {
    for fault in ["missing", "mismatch", "descriptor"] {
        let b = Bench::new(".op");
        b.mock(Engine::Psp103);
        b.mock(Engine::Vbic);
        let path = b.0.join(Engine::Vbic.filename());
        let checksum = path.with_added_extension("sha256");
        match fault {
            "missing" => fs::remove_file(checksum).unwrap(),
            "mismatch" => fs::write(checksum, "0".repeat(64)).unwrap(),
            _ => {
                fs::copy(b.0.join(Engine::Psp103.filename()), &path).unwrap();
                fs::write(checksum, sha256_file(&path).unwrap()).unwrap();
            }
        }
        let output = b.output(&["pdk", "install", "sg13g2", "--from", "."]);
        assert!(output.status.success(), "{fault}: {output:?}");
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(
            err.contains("warning") && err.contains("vbic_1p3.osdi"),
            "{fault}: {err}"
        );
        let out = String::from_utf8(output.stdout).unwrap();
        assert_eq!(out.lines().count(), 1);
        assert!(out.trim().ends_with(Engine::Psp103.filename()));
        fs::remove_file(b.0.join(Engine::Psp103.filename())).unwrap();
        let report = b.run(&["pdk", "doctor", "--json"]);
        assert!(report.contains(r#""sg13g2":{"descriptor":"PSP103VA","installed":true"#)
            || report.contains(r#""sg13g2":{"descriptor":"PSP103VA","installed":false,"status":"engine installed, model cards missing"#), "{report}");
        assert!(
            report.contains(r#""descriptor":"vbic13_4t","installed":false"#),
            "{report}"
        );
        assert!(!b
            .output(&["pdk", "install", "vbic", "--from", "."])
            .status
            .success());
    }
}

#[test]
fn real_vbic_saturation_and_pnp_junctions_match_ngspice() {
    let path = osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !path.is_file() {
        assert!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
            "missing {}",
            path.display()
        );
        return;
    }
    let card = include_str!("../../../../tests/real_circuits/sg13g2_lna/npn13g2.inc");
    let run = |kind, vc, vb, analysis| {
        let card = card.replace("vbic13_4t", kind);
        let b = Bench::new(&format!(
            "Vc c 0 {vc}
Vb b 0 {vb}
{card}
Q1 c b 0 0 dut
.option gmin=1e-15
.save @q1[gm] @q1[ft] @q1[vbe] @q1[vbc] @q1[gmu]
{analysis}"
        ));
        b.run(&[
            "-b",
            "-r",
            "test.raw",
            "test.sp",
            "--raw-ascii",
            "--osdi",
            path.to_str().unwrap(),
        ]);
        b.raw()
    };
    let raw = run("npn level=9", 0.1, 0.95, ".dc vc 0.1 0.3 0.2");
    // gm from ngspice 47. Estimate ft from its gm and four capacitances.
    for (name, reference) in [
        ("@q1[gm]", [0.158479743, 0.072703618]),
        ("@q1[ft]", [9.733506e10, 3.050505e11]),
    ] {
        let values = column(&raw, name);
        assert_eq!(values.len(), 2);
        for ((value, _), expected) in values.into_iter().zip(reference) {
            assert!(value > 0. && (value / expected - 1.).abs() < 0.01, "{raw}");
        }
    }
    let raw = run("pnp level=9", -1.2, -0.8, ".op");
    for (name, expected) in [
        ("v(@q1[vbe])", 0.796172864),
        ("v(@q1[vbc])", -0.386184117),
        ("@q1[gmu]", 4.16193584e-8),
    ] {
        assert!(
            (column(&raw, name)[0].0 / expected - 1.).abs() < 1e-4,
            "{raw}"
        );
    }
}

#[test]
fn real_berkeley_depletion_nmos_conducts_at_zero_gate_voltage() {
    let path = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !path.is_file() {
        assert!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
            "missing {}",
            path.display()
        );
        return;
    }
    let b = Bench::new(
        "Vd d 0 0.05
Vg g 0 0
.model dut nmos level=54 vth0=-0.3
M1 d g 0 0 dut w=10u l=1u
.save @m1[region] @m1[vth] @m1[id]
.dc vd 0.05 1.8 1.75",
    );
    b.run(&[
        "-b",
        "-r",
        "test.raw",
        "test.sp",
        "--raw-ascii",
        "--osdi",
        path.to_str().unwrap(),
    ]);
    let raw = b.raw();
    assert!(column(&raw, "v(@m1[vth])")[1].0 < -0.25);
    assert!(column(&raw, "i(@m1[id])")[1].0 > 2.8e-4);
    assert_eq!(column(&raw, "@m1[region]"), [(1., 0.), (2., 0.)]);
}

#[test]
fn control_print_samples_device_parameters_outside_the_save_list() {
    for (save, control_save) in [("", "save all"), (".save all", ""), (".save v(x)", "")] {
        let b = Bench::new(&format!(
            "Vd x 0 1.8
Vg g 0 1
.model dut nmos level=1 vto=0.4 kp=100u
M1 x g 0 0 dut w=10u l=1u
{save}
.control
{control_save}
op
print @m1[gm]
tran 1n 2n
print @m1[gm]
dc Vg 1 1.2 0.1
print @m1[gm]
set filetype=ascii
write test.raw all
.endc"
        ));
        let out = b.run(&["-b", "test.sp"]);
        let gm: Vec<f64> = out
            .lines()
            .filter_map(|line| line.strip_prefix("@m1[gm] = "))
            .map(|value| value.parse().unwrap())
            .collect();
        // In saturation gm = kp * (W/L) * (Vg - Vto). Only DC sweeps Vg.
        let expected = [6e-4, 6e-4, 6e-4, 6e-4, 6e-4, 7e-4, 8e-4];
        assert_eq!(gm.len(), expected.len(), "{out}");
        for (value, reference) in gm.iter().zip(expected) {
            assert!((value - reference).abs() < 1e-11, "{out}");
        }
        let raw = b.raw();
        assert!(raw.contains("v(x)") && !raw.contains("@m1[gm]"), "{raw}");
        if save == ".save v(x)" {
            assert!(!raw.contains("v(g)") && !raw.contains("i(vd)"), "{raw}");
        }
    }
}

#[test]
fn control_tran_captures_live_device_vectors_for_write_and_let() {
    let b = Bench::new(&PULSE.replace(
        ".tran 1n 4n",
        ".control
save all @m1[gm]
tran 1n 4n
let balance = i(vd) + @m1[id]
set filetype=ascii
write test.raw @m1[gm] balance
.endc",
    ));
    b.run(&["-b", "test.sp"]);
    let raw = b.raw();
    let gm = column(&raw, "@m1[gm]");
    assert_eq!(gm.len(), 5);
    assert_eq!(gm[1].0, 0.);
    assert!(gm[2].0 > 0.);
    assert!(column(&raw, "balance").iter().all(|v| v.0.abs() < 1e-14));
}

#[test]
fn batch_temperature_raw_has_physical_axis_and_rebound_models() {
    for control in [false, true] {
        let base = "V1 x 0 1\nR1 x 0 {1000+temper} tc1=0.01\n.option tnom=27";
        let dc = "dc temp -40 120 40";
        let b = if control {
            let b = Bench::new(&format!("{base}\n.control\nset temp=40\n{dc}\nlet amps=-i(v1)\nset filetype=ascii\nwrite test.raw i(v1) amps\n.endc"));
            b.run(&["-b", "test.sp"]);
            b
        } else {
            let b = Bench::new(&format!("{base}\n.{dc}"));
            b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
            b
        };
        let raw = b.raw();
        assert!(
            raw.contains("temp-sweep\ttemperature") && !raw.contains("v(v-sweep)"),
            "{raw}"
        );
        let axis = column(&raw, "temp-sweep");
        assert_eq!(axis.len(), 5);
        let current = column(&raw, "i(v1)");
        for (i, (t, _)) in axis.into_iter().enumerate() {
            assert_eq!(t, -40. + 40. * i as f64);
            let expected = 1. / ((1000. + t) * (1. + 0.01 * (t - 27.)));
            assert!((current[i].0 + expected).abs() < 1e-12, "{raw}");
            if control {
                assert!((column(&raw, "amps")[i].0 - expected).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn batch_transient_single_ramp_ignores_only_unreachable_cycle_overlap() {
    let base = "V1 x 0 pulse(0 1 0 10u 100p 1u 11u)\nR1 x 0 1k\n.tran 1u";
    let b = Bench::new(&format!("{base} 10u"));
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let samples = column(&b.raw(), "v(x)");
    assert_eq!(samples.len(), 11);
    for (i, (v, _)) in samples.iter().enumerate() {
        assert!((v - i as f64 / 10.).abs() < 1e-10);
    }
    // Once a second cycle is reachable, its explicit period must
    // restart the ramp even though the first fall would end later.
    let b = Bench::new(&format!("{base} 12u"));
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let samples = column(&b.raw(), "v(x)");
    assert_eq!(samples.len(), 13);
    for (i, (v, _)) in samples.iter().enumerate() {
        assert!((v - (i % 11) as f64 / 10.).abs() < 1e-10);
    }

    // Invalid periods remain errors even for a single ramp.
    let b = Bench::new(&format!("{} 12u", base.replace("11u)", "0)")));
    let out = b.output(&["-b", "test.sp"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("period"));
}

#[test]
fn batch_sp_exports_matched_port_and_admittance() {
    let b = Bench::new(
        "V1 x 0 dc 0 ac 1 portnum 1 z0 50
R1 x 0 50
.control
sp lin 2 1meg 2meg 0
let resistance=real(1/y_1_1)
set filetype=ascii
write test.raw
.endc",
    );
    b.run(&["-b", "test.sp"]);
    let raw = b.raw();
    assert!(
        raw.contains("s_1_1\ts-param") && raw.contains("y_1_1\tadmittance"),
        "{raw}"
    );
    assert_eq!(column(&raw, "frequency"), vec![(1e6, 0.), (2e6, 0.)]);
    for (name, value) in [
        ("s_1_1", 0.),
        ("y_1_1", 0.02),
        ("z_1_1", 50.),
        ("resistance", 50.),
    ] {
        for (re, im) in column(&raw, name) {
            assert!((re - value).abs() < 1e-12 && im.abs() < 1e-12);
        }
    }
}

#[test]
fn nested_saves_resolve_per_instance_on_a_plain_deck() {
    let b = Bench::new(
        ".subckt cell p
Vmeas p x 0
R1 x 0 1k
.save i(vmeas)
.ends
V1 d 0 1
V2 e 0 2
X1 d cell
X2 e cell
.tran 1n 2n",
    );
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    assert_eq!(column(&raw, "i(x1.vmeas)"), vec![(1e-3, 0.); 3]);
    assert_eq!(column(&raw, "i(x2.vmeas)"), vec![(2e-3, 0.); 3]);
}

#[test]
fn custom_plot_settype_wraps_current_and_voltage_for_xschem() {
    let b = Bench::new(
        "V1 x 0 1
R1 x 0 1k
.control
setplot new
let len=vector(3)
let curr=vector(3)*1m
let volts=vector(3)*2
let plain=vector(3)
setscale len
deftype v length L
settype length len
settype current curr
settype voltage volts
set filetype=ascii
write test.raw
settype voltage len
write named.raw curr volts
.endc",
    );
    b.run(&["-b", "test.sp"]);
    let raw = b.raw();
    assert!(
        raw.contains("len\tlength") && raw.contains("plain\tnotype"),
        "{raw}"
    );
    let named = fs::read_to_string(b.0.join("named.raw")).unwrap();
    assert!(named.contains("v(len)\tvoltage"), "{named}");
    for plot in [raw, named] {
        assert!(
            plot.contains("i(curr)\tcurrent") && plot.contains("v(volts)\tvoltage"),
            "{plot}"
        );
        assert_eq!(column(&plot, "i(curr)"), [(0., 0.), (1e-3, 0.), (2e-3, 0.)]);
        assert_eq!(column(&plot, "v(volts)"), [(0., 0.), (2., 0.), (4., 0.)]);
    }
}

#[test]
fn custom_plot_differentiates_on_its_nonuniform_scale() {
    let b = Bench::new(
        "V1 x 0 1
R1 x 0 1k
.control
op
setplot new
let len=vector(4)
let len[2]=2.5
setscale len
let slope=deriv(len*len)
deftype v width W
settype width len
setcs curplotname=\"Custom DC\"
setcs curplottitle=\"Device slope\"
set filetype=ascii
write test.raw slope
.endc",
    );
    b.run(&["-b", "test.sp"]);
    let raw = b.raw();
    assert!(raw.contains("Plotname: Custom DC") && raw.contains("len\twidth"));
    assert_eq!(
        column(&raw, "slope"),
        vec![(0., 0.), (2., 0.), (5., 0.), (6., 0.)]
    );
}

#[test]
fn temperature_list_preserves_order_and_recomputes_temper() {
    let b = Bench::new("V1 x 0 1\nR1 x 0 {1000+temper}\n.dc temp list -40 80 25");
    b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    assert_eq!(
        column(&raw, "temp-sweep"),
        vec![(-40., 0.), (80., 0.), (25., 0.)]
    );
    for ((i, _), r) in column(&raw, "i(v1)").into_iter().zip([960., 1080., 1025.]) {
        assert!((i + 1. / r).abs() < 1e-12);
    }
}

#[test]
fn issue_1614_hot_subcircuit_resistor_observables_include_parallel_copies() {
    let b = Bench::new(
        "V1 a 0 2
X1 a 0 cell m=2
.subckt cell a b
R1 a b 1k tc1=1m dtemp=10
.ends
.save @r.x1.r1[i] @r.x1.r1[p] @r.x1.r1[r] i(v1)
.op
.tran 1n 2n
.meas tran pk max i(r.x1.r1)",
    );
    let out = b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    let raw = b.raw();
    let r = 1010. / 2.;
    assert_eq!(raw.matches("Title: ").count(), 2);
    for plot in raw.split("Title: ").skip(1) {
        for (label, expected) in [
            ("i(@r.x1.r1[i])", 2. / r),
            ("@r.x1.r1[p]", 4. / r),
            ("@r.x1.r1[r]", r),
            ("i(v1)", -2. / r),
        ] {
            for (value, _) in column(plot, label) {
                assert!((value - expected).abs() < 1e-12, "{plot}");
            }
        }
    }
    let pk: f64 = out
        .split_once(".meas pk = ")
        .unwrap()
        .1
        .trim()
        .parse()
        .unwrap();
    assert!((pk - 2. / r).abs() < 1e-11, "{out}");
}

#[test]
fn issue_1264_resistor_observables_follow_the_effective_resistance() {
    for (params, r) in [
        ("dtemp=10", 1000.),
        ("tc1=1m dtemp=10", 1010.),
        ("tc1=1m temp=50", 1023.),
    ] {
        for analysis in [".op", ".dc v1 1 2 1", ".tran 1n 2n", ".ac lin 1 1 1"] {
            let ac = analysis.starts_with(".ac");
            let probes = if ac { "@r1[i]" } else { "@r1[i] @r1[p] @r1[r]" };
            let b = Bench::new(&format!(
                "V1 a 0 2 AC 2\nR1 a 0 1k {params}\n.save {probes}\n{analysis}"
            ));
            b.run(&["test.sp", "-o", "probes.csv"]);
            let csv = fs::read_to_string(b.0.join("probes.csv")).unwrap();
            let row: Vec<f64> = csv
                .lines()
                .last()
                .unwrap()
                .split(',')
                .map(|x| x.parse().unwrap())
                .collect();
            let values = &row[usize::from(analysis != ".op")..];
            assert!((values[0] - 2. / r).abs() < 1e-12, "{params}: {csv}");
            if !ac {
                assert!((values[1] - 4. / r).abs() < 1e-12, "{params}: {csv}");
                assert!((values[2] - r).abs() < 1e-9, "{params}: {csv}");
            }
        }
    }
}

#[test]
fn resistor_control_readback_and_saved_branch_share_one_solve() {
    let b = Bench::new(
        "V1 in 0 1 ac 1
R1 in 0 1k tc1=5m m=2
.temp 127
.save @r1[r] @r1[g]
.control
op
print @r1[r] @r1[g]
ac lin 2 1 10
print @r1[r] @r1[g]
.endc",
    );
    let out = b.run(&["-b", "-r", "test.raw", "test.sp", "--raw-ascii"]);
    for (name, nominal, effective) in [("@r1[r]", 1000., 750.), ("@r1[g]", 0.001, 1. / 750.)] {
        let values = out.lines().filter_map(|s| {
            let (label, value) = s.split_once(" = ")?;
            (label == name).then(|| value.split(',').next().unwrap().parse::<f64>().unwrap())
        });
        assert_eq!(values.collect::<Vec<_>>(), [nominal; 3]);
        let raw = b.raw();
        let saved: Vec<_> = raw
            .split("Title: ")
            .skip(1)
            .flat_map(|plot| column(plot, name))
            .collect();
        assert_eq!(saved, [(effective, 0.); 3]);
    }
}

#[test]
fn shared_resistor_saves_use_bias_for_ac_power_and_constants() {
    let b = Bench::new(
        "V1 in 0 DC 2 AC 1
R1 in out 1k
R2 out 0 3k
.save v(out) @r2[i] @r2[p] @r2[r] @r2[g] @r2[power] @r2[resistance] @r2[conductance]
.tran 0.1u 1u
.ac lin 2 1k 2k
.dc V1 1 2 1",
    );
    b.run(&["compat", "test.sp"]);
    for args in [
        &["-b", "-r", "test.raw", "test.sp", "--raw-ascii"][..],
        &["ac", "test.sp", "--raw-out", "test.raw", "--raw-ascii"],
    ] {
        b.run(args);
        let raw = b.raw();
        let plots: Vec<_> = raw.split("Title: ").skip(1).collect();
        let ac = if args[0] == "-b" {
            assert_eq!(plots.len(), 3);
            assert_eq!(column(plots[0], "@r2[p]").len(), 11);
            assert_eq!(column(plots[2], "v(out)"), [(0.75, 0.), (1.5, 0.)]);
            plots[1]
        } else {
            plots[0]
        };
        for (label, expected) in [
            ("v(out)", 0.75),
            ("i(@r2[i])", 0.25e-3),
            ("@r2[p]", 0.75e-3),
            ("@r2[power]", 0.75e-3),
            ("@r2[r]", 3000.),
            ("@r2[resistance]", 3000.),
            ("@r2[g]", 1. / 3000.),
            ("@r2[conductance]", 1. / 3000.),
        ] {
            let values = column(ac, label);
            assert_eq!(values.len(), 2);
            for (re, im) in values {
                assert!((re - expected).abs() < 1e-12 && im == 0., "{label}: {ac}");
            }
        }
    }
}

#[test]
fn ngspice_prefixed_h_and_b_current_probes_match_saved_branches() {
    let b = Bench::new(
        "V1 a 0 1
X1 a cell
.subckt cell p
E1 e 0 p 0 1
Re e 0 1k
H1 h 0 E1 100
Rh h 0 1k
B1 b 0 V=v(p)*1.5
Rb b 0 1k
.ends
.save i(h.x1.h1) i(b.x1.b1)
.op",
    );
    b.run(&["test.sp", "-o", "op.csv"]);
    let saved = fs::read_to_string(b.0.join("op.csv")).unwrap();
    let probes = b.run(&[
        "dc",
        "--netlist",
        "test.sp",
        "--probe",
        "i(H.X1.H1),i(B.X1.B1)",
    ]);
    for csv in [saved, probes] {
        let row = csv.lines().nth(1).unwrap();
        let (h, b) = row.split_once(',').unwrap();
        assert!((h.parse::<f64>().unwrap() - 1e-4).abs() < 1e-12, "{csv}");
        assert!((b.parse::<f64>().unwrap() + 1.5e-3).abs() < 1e-12, "{csv}");
    }
}

#[test]
fn ngspice_prefixed_resistor_inductor_and_vcvs_probes_bind_by_leaf_type() {
    let devices = "V1 in 0 1
X1 in cell
.subckt cell a
R1 a b 1k
Vs b c 0
L1 c 0 1u
E1 e 0 a 0 1
R2 e 0 1k
.ends";
    let b = Bench::new(&format!(
        "{devices}\n.save @r.x1.r1[i] @r.x1.r1[p] @l.x1.l1[i] i(L.X1.L1) i(e.x1.e1)\n.op"
    ));
    b.run(&["compat", "test.sp"]);
    b.run(&["test.sp", "-o", "op.csv"]);
    let csv = fs::read_to_string(b.0.join("op.csv")).unwrap();
    let values: Vec<f64> = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|x| x.parse().unwrap())
        .collect();
    assert_eq!(values, [1e-3, 1e-3, 1e-3, 1e-3, -1e-3]);
    let b = Bench::new(&format!(
        "{devices}\n.control\nop\nprint @r.x1.r1[i] i(l.x1.l1) i(e.x1.e1)\n.endc"
    ));
    let output = b.run(&["-b", "test.sp"]);
    for label in ["@r.x1.r1[i]", "i(l.x1.l1)", "i(e.x1.e1)"] {
        assert!(output.contains(&format!("{label} = ")), "{output}");
    }
    let b = Bench::new(&format!("{devices}\n.tran 1n 2n"));
    let data = b.run(&["sim", "test.sp", "--probe", "i(l.x1.l1)"]);
    assert_eq!(data.lines().count(), 3, "{data}");
    for row in data.lines().skip(1) {
        let current: f64 = row.split_once(',').unwrap().1.parse().unwrap();
        assert!((current - 1e-3).abs() < 1e-12, "{data}");
    }
    let bad = b.output(&["sim", "test.sp", "--probe", "i(e.x1.l1)"]);
    assert_eq!(bad.status.code(), Some(3), "{bad:?}");
}

#[test]
fn issue_2167_tran_fet_probes_normalize_all_pins_including_displacement() {
    for (device, model, polarity) in [
        (
            "M1 d g s b",
            "pmos vto=-.4 kp=40u tox=10n cgso=1n cgdo=1n cbd=12f cbs=8f",
            -1.,
        ),
        (
            "M1 d g s b",
            "nmos vto=.4 kp=40u tox=10n cgso=1n cgdo=1n cbd=12f cbs=8f",
            1.,
        ),
        ("J1 d g s", "pjf vto=-2 beta=1m cgd=10f cgs=10f", -1.),
        ("J1 d g s", "njf vto=-2 beta=1m cgd=10f cgs=10f", 1.),
    ] {
        let mos = device.starts_with('M');
        let name = if mos { "m1" } else { "j1" };
        let gate = if mos { polarity } else { -0.586 * polarity };
        let pins = if mos { "dgsb" } else { "dgs" };
        let b = Bench::new(&format!(
            "Vd d 0 PWL(0 {polarity} 10p {polarity} 50p {})
Vg g 0 PWL(0 {gate} 10p {gate} 50p {})
Vs s 0 0
Vb b 0 0
{device} dut
.model dut {model}
.tran 1p 60p 0 1p
.save {}",
            0.8 * polarity,
            0.7 * gate,
            pins.chars()
                .map(|p| format!("i(v{p}) @{name}[i{p}]"))
                .collect::<Vec<_>>()
                .join(" ")
        ));
        b.run(&[
            "sim",
            "test.sp",
            "--raw-out",
            "test.raw",
            "--raw-ascii",
            "--wave-grid",
            "accepted",
        ]);
        let raw = b.raw();
        for pin in pins.chars() {
            let currents = column(&raw, &format!("i(@{name}[i{pin}])"));
            let meter = column(&raw, &format!("i(v{pin})"));
            assert!(currents.iter().any(|i| i.0.abs() > 1e-8), "{model} {pin}");
            if pin == 'd' {
                assert!(currents[0].0 * polarity > 0.);
            }
            for (i, v) in currents.iter().zip(meter) {
                assert!((i.0 + v.0).abs() < 1e-11, "{model} {pin} {i:?} {v:?}");
            }
        }
    }
}

#[test]
fn pjfet_at_rest_matches_physical_op_pin_currents() {
    let b = Bench::new(
        "Vd d 0 -1
Vg g 0 0.5
Vs s 0 0
J1 d g s dut
.model dut pjf vto=-2 beta=1m cgd=10f cgs=10f
.save @j1[id] @j1[ig] @j1[is] i(vd) i(vg) i(vs)
.tran 1p 5p",
    );
    let raw = |command| {
        b.run(&[command, "test.sp", "--raw-out", "test.raw", "--raw-ascii"]);
        b.raw()
    };
    let op = raw("op");
    let tran = raw("sim");
    for pin in ['d', 'g', 's'] {
        let label = format!("i(@j1[i{pin}])");
        let bias = column(&op, &label)[0].0;
        if pin == 'd' {
            assert!(bias < -1e-4);
        }
        let meter = column(&tran, &format!("i(v{pin})"));
        let samples = column(&tran, &label);
        assert!(samples.len() > 1);
        for (i, v) in samples.iter().zip(meter) {
            assert!(
                (i.0 - bias).abs() < 1e-12 && (i.0 + v.0).abs() < 1e-12,
                "{pin} {bias} {i:?} {v:?}"
            );
        }
    }
}

// G-INV-3. Check each device independently, including tied source and bulk.
// Opposite errors on complementary devices must never cancel in this test.
#[test]
fn per_device_terminal_kcl_and_drain_orientation() {
    for (model, library) in [
        ("level=1 vto=SIGN0.4 kp=50u", None),
        ("level=54 version=4.8 toxe=2e-9 vth0=SIGN0.4", None),
        (
            "level=54 version=4.8 toxe=2e-9 vth0=SIGN0.4",
            Some("bsim4_ecl.osdi"),
        ),
        ("type=SIGN1", Some("psp103.osdi")),
    ] {
        let path = library.map(|name| osdi_dir::osdi_dir().join("osdi").join(name));
        if path.as_ref().is_some_and(|p| !p.is_file()) {
            continue;
        }
        let card = |kind, sign: &str| {
            let ty = if model.starts_with("type") {
                "psp103va"
            } else {
                kind
            };
            format!(".model {kind} {ty} {}", model.replace("SIGN", sign))
        };
        for analysis in [".op", ".dc vp 0.3 0.4 0.1", ".tran 1n 2n"] {
            let b = Bench::new(&format!(
                "{}
{}
Vdd vdd 0 1
Vn dn 0 0.7
Vp dp 0 0.3
Mn dn vdd 0 0 nmos w=2u l=0.13u
Mp dp 0 vdd vdd pmos w=2u l=0.13u
.option savecurrents
{analysis}",
                card("nmos", ""),
                card("pmos", "-")
            ));
            let mut args = vec!["-b", "-r", "test.raw", "test.sp", "--raw-ascii"];
            if let Some(path) = &path {
                args.extend(["--osdi", path.to_str().unwrap()]);
            }
            b.run(&args);
            let raw = b.raw();
            for (device, sign) in [("p", -1.), ("n", 1.)] {
                let pins = ["id", "ig", "is", "ib"]
                    .map(|pin| column(&raw, &format!("i(@m{device}[{pin}])")));
                for (i, (supply, _)) in column(&raw, &format!("i(v{device})"))
                    .into_iter()
                    .enumerate()
                {
                    let currents = pins.each_ref().map(|pin| pin[i].0);
                    let id = currents[0];
                    assert!(
                        sign * id > 1e-6 && (id + supply).abs() < 2e-11,
                        "{model} {analysis} {device} {currents:?} {supply}"
                    );
                    assert!(
                        currents.iter().sum::<f64>().abs() < 2e-11,
                        "{model} {analysis} {device} {currents:?}"
                    );
                }
            }
        }
    }
}
