use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
    time::{SystemTime, UNIX_EPOCH},
};

struct Deck(PathBuf);
impl Deck {
    fn new(src: &str) -> Self {
        let d = std::env::temp_dir().join(format!(
            "xezim-front-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&d).unwrap();
        let deck = Self(d);
        deck.write("test.sp", src);
        deck
    }
    fn write(&self, name: &str, s: &str) {
        fs::write(self.0.join(name), s).unwrap();
    }
    fn run(&self, cmd: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args([cmd, "--netlist", "test.sp"])
            .args(args)
            .output()
            .unwrap()
    }
}
impl Drop for Deck {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn output(run: Output) -> String {
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    String::from_utf8(run.stdout).unwrap()
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b}");
}

#[test]
fn nested_dc_runs_each_source_grid_and_measurement_at_each_temperature() {
    let deck = Deck::new(
        "grid
Vdrive in 0 5
Iload 0 out 3
Rpath in out {8+temp}
.temp 0 8
.dc Vdrive 1 2 1 Iload 2 0 -2
.meas dc first find v(out) at=1",
    );
    let run = deck.run("dc", &["--probe", "v(out)"]);
    let stderr = String::from_utf8_lossy(&run.stderr);
    let measured: Vec<f64> = stderr
        .lines()
        .filter_map(|s| s.strip_prefix("first = "))
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(
        output(run),
        "temp,outer_value,inner_value,v(out)\n\
        0,2,1,17\n0,2,2,18\n0,0,1,1\n0,0,2,2\n\
        8,2,1,33\n8,2,2,34\n8,0,1,1\n8,0,2,2\n"
    );
    assert_eq!(measured, [17., 1., 33., 1.]);

    let single = output(deck.run(
        "dc",
        &[
            "--source", "Vdrive", "--start", "1", "--stop", "1", "--step", "1", "--probe",
            "v(out)", "--format", "json",
        ],
    ));
    assert_eq!(
        single.trim(),
        "{\"schema_version\":1,\"columns\":[\"temp\",\"source_value\",\"v(out)\"],\"rows\":[[0,1,25]\n,[8,1,49]\n]}"
    );
}

#[test]
fn transfer_reports_signed_gain_and_both_resistances_for_each_card() {
    let deck = Deck::new(
        "divider
Vdrive in 0 3
R1 in out 8
R2 out 0 8
.control
tf V(0,out) Vdrive
.endc
.alter measure source current
.tf I(Vdrive) Vdrive",
    );
    let csv = output(deck.run("tf", &[]));
    assert_eq!(csv, "alter,gain,rin,rout\n0,-0.5,16,4\n1,-0.0625,16,16\n");
}

#[test]
fn open_transfer_ports_have_valid_csv_and_json_outputs() {
    let deck = Deck::new("open\nV1 in 0 1\n.tf I(V1) V1");
    assert_eq!(output(deck.run("tf", &[])), "gain,rin,rout\n0,inf,inf\n");
    assert_eq!(
        output(deck.run("tf", &["--format", "json"])).trim(),
        "{\"schema_version\":1,\"columns\":[\"gain\",\"rin\",\"rout\"],\"rows\":[[0,null,null]\n]}"
    );
}

#[test]
fn ledger_uses_the_same_temperature_adjusted_resistance_as_sim() {
    let deck = Deck::new(
        "temperature-dependent divider
V1 in 0 3
R1 in out 1k TC1=0.01
R2 out 0 1k
.options tnom=20 temp=120
.tran 1p 10p",
    );
    let args = ["--probe", "v(out)"];
    let csv = output(deck.run("sim", &args));
    let last = csv.lines().last().unwrap().split_once(',').unwrap().1;
    let voltage = last.parse().unwrap();
    close(voltage, 1., 1e-10);
    let report = output(deck.run("ledger", &args));
    let estimate = report
        .split_once(" = ")
        .unwrap()
        .1
        .split_once(" +- ")
        .unwrap()
        .0;
    close(estimate.parse().unwrap(), voltage, 1e-10);
    assert!(report.contains("r1 | "), "{report}");
}

#[test]
fn spectre_comma_terminals_work_without_other_card_rewrites() {
    let deck = Deck::new(
        "simulator lang=spectre
drive (in,0) vsource dc=3
top (in, out) resistor r=2k
bottom (out,0) resistor r=1k",
    );
    let csv = output(deck.run("dc", &["--probe", "v(out)"]));
    close(csv.lines().last().unwrap().parse().unwrap(), 1., 1e-10);
}

#[test]
fn spectre_comma_terminals_connect_devices_and_probes() {
    let deck = Deck::new(
        "simulator lang=spectre
drive (in,0) vsource dc=2
top (in, mid) resistor r=pow(10,3)
sense (mid,out) iprobe
bottom (out,0) resistor r=1k
run tran step=1p stop=10p",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out),i(sense)"]));
    let row = csv.lines().last().unwrap().split(',').collect::<Vec<_>>();
    close(row[1].parse().unwrap(), 1., 1e-10);
    close(row[2].parse().unwrap(), 1e-3, 1e-13);
}

#[test]
fn spectre_comma_terminals_preserve_port_and_line_order() {
    let src = "simulator lang=spectre
left (p1,0) port num=1
right (p2, 0) port num=2
wire (p1,0, p2,0) tline z0=50 td=1n
run sp start=1M stop=800M lin=4 donoise=no";
    let run = |src| output(Deck::new(src).run("sp", &[]));
    assert_eq!(run(src), run(&src.replace(',', " ")));
}

#[test]
fn mixed_language_dc_and_tf_resolve_both_source_names() {
    let deck = Deck::new(
        "simulator lang=spectre
drive (a 0) vsource dc=1 mag=2
bias (b 0) vsource dc=3 mag=4
load (a b) resistor r=8
simulator lang=spice
.control
dc drive 0 1 1 bias 2 3 1
tf I(drive) bias
.endc",
    );
    assert_eq!(output(deck.run("tf", &[])), "gain,rin,rout\n0.125,8,8\n");
    assert_eq!(
        output(deck.run("dc", &["--probe", "i(drive)"])),
        "outer_value,inner_value,i(drive)\n2,0,0.25\n2,1,0.125\n3,0,0.375\n3,1,0.25\n"
    );
}

#[test]
fn invalid_transfer_ports_and_outer_sources_fail_without_partial_tables() {
    for (cmd, card, args) in [
        ("tf", "", &[][..]),
        (
            "tf",
            ".tf V(in) V1\n.alter bad port\n.tf I(missing) V1",
            &[],
        ),
        ("dc", ".dc V1 0 1 1 missing 0 1 1", &["--probe", "v(in)"]),
    ] {
        let deck = Deck::new(&format!("bad\nV1 in 0 1\nR1 in 0 8\n{card}"));
        let run = deck.run(cmd, args);
        assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
    }
}

#[test]
fn native_sources_and_nodeset_with_forward_references() {
    let d=Deck::new("sources\nVbias in 0 2\nRbias in 0 1k\nEamp e 0 in 0 3\nGtrans 0 g in 0 1m\nRg g 0 1k\nFmirror f 0 Vbias 2\nRf f 0 1k\nHsense h 0 Vbias 1k\nBvoltage b 0 V=V(in)**2 + I(Vbias)*100\nBcurrent 0 c I=2m*V(in)\nRc c 0 1k\nHforward a 0 Eforward 1k\nEforward z 0 in 0 1\nRz z 0 1k\n.nodeset v(g)=7 v(c)=10\n.tran 1n 1n\n.end\n");
    let csv = output(d.run("sim", &["--probe", "v(e),v(g),v(f),v(h),v(b),v(c),v(a)"]));
    let row = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(row.len(), 8);
    for (v, x) in row[1..].iter().zip([6., 2., 4., -2., 3.8, 4., -2.]) {
        close(*v, x, 1e-10);
    }
}

#[test]
fn coupled_inductors_stamp_the_off_diagonal_flux() {
    // Open secondary. V2/V1 = M/L1, including the polarity of the dotted terminals.
    let d = Deck::new(
        "transformer\nVdrive p 0 AC 1\nR1 p a 1\nK1 Lp Ls -0.5\nLp a 0 1m\nLs b 0 4m\n.end\n",
    );
    let csv = output(d.run(
        "ac",
        &["--source", "Vdrive", "--start", "1000", "--probe", "v(b)"],
    ));
    let row: Vec<f64> = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let w = std::f64::consts::TAU;
    close(row[1], -w * w / (1. + w * w), 1e-12);
    close(row[2], -w / (1. + w * w), 1e-12);
}

#[test]
fn extracted_poly_pin_uses_the_second_control_pair() {
    let d = Deck::new(
        "POLY pins\nVa a 0 4\nVb b 0 3\nEout out 0 POLY(2) (a,0) (b,0) 0 1 -1\nRload b 0 1k\n",
    );
    d.write("pins.spef", "*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 KOHM\n*C_UNIT 1 FF\n*D_NET b 0\n*CONN\n*P b I\n*I Eout:5 I\n*I Rload:p I\n*RES\n1 b Eout:5 1\n2 Eout:5 Rload:p 1\n*END\n");
    let csv = output(d.run("dc", &["--probe", "v(out)", "--parasitics", "pins.spef"]));
    // 1 mA flows through the extraction ladder, so the second control sees 2 V.
    close(csv.lines().nth(1).unwrap().parse().unwrap(), 2., 1e-12);
}

#[test]
fn three_winding_groups_validate_before_analysis_and_report_singular_rank() {
    let cards = |couplings| {
        format!("three windings\nVdrive in 0 AC 1\nR1 in a 1\n{couplings}\nLa a 0 1m\nLb b 0 4m\nLc c 0 9m\nLd d 0 1p\nLe e 0 1k\nKde Ld Le 1\n.end")
    };
    let d = Deck::new(&cards("Kab La Lb 0.5\nKbc Lb Lc 0.125\nKac La Lc -0.25"));
    let ac = || {
        d.run(
            "ac",
            &["--source", "Vdrive", "--start", "1000", "--probe", "v(c)"],
        )
    };
    let run = ac();
    assert!(String::from_utf8_lossy(&run.stderr)
        .contains("[ld, le]: positive semidefinite inductance matrix (rank 1/2)"));
    let csv = output(run);
    let row = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|v| v.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    let w = std::f64::consts::TAU;
    // Open tertiary: Vc/Va = Kac * sqrt(Lc/La) = -0.75.
    close(row[1], -0.75 * w * w / (1. + w * w), 1e-12);
    close(row[2], -0.75 * w / (1. + w * w), 1e-12);

    d.write(
        "test.sp",
        &cards("Kbc Lb Lc -0.5\nKac La Lc -0.5\nKab La Lb -0.5"),
    );
    let run = ac();
    assert!(String::from_utf8_lossy(&run.stderr)
        .contains("[la, lb, lc]: positive semidefinite inductance matrix (rank 2/3)"));
    output(run);

    for bad in [
        "Kbc Lb Lc 0.9\nKab La Lb 0.9",                // Missing Kac is zero.
        "Kab La Lb 0.6\nKba Lb La 0.6\nKac La Lc 0.1", // Both stamps add.
    ] {
        d.write("test.sp", &cards(bad));
        let run = ac();
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(String::from_utf8_lossy(&run.stderr)
            .contains("indefinite inductance matrix for K group [la, lb, lc]"));
    }
}

#[test]
fn libraries_select_relative_sections_and_preserve_per_instance_conditions() {
    let d=Deck::new("sections\n.lib 'lib dir/first.lib' TYP\nX1 a cell gain=2\nX2 b cell gain=3\n.tran 1n 1n\n.end\n");
    fs::create_dir(d.0.join("lib dir")).unwrap();
    d.write("lib dir/first.lib",".lib wrong\n.include absent.lib\n.endl\n.lib typ\n.lib nested.lib values\n.include cell.inc\n.endl TYP\n");
    d.write("lib dir/nested.lib", ".lib values\n.param base=4\n.endl\n");
    d.write("lib dir/cell.inc",".subckt cell out gain=1\n.if (gain>2)\nB1 out 0 V={gain*base}\n.else\nV1 out 0 {base}\n.endif\n.ends\n");
    let csv = output(d.run("sim", &["--probe", "v(a),v(b)"]));
    let last: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(&last[1..], &[4., 12.]);
    d.write("lib dir/nested.lib", ".lib other\n.endl\n");
    let run = d.run("sim", &["--probe", "v(a)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("missing .lib section values"));
    d.write(
        "lib dir/nested.lib",
        ".lib values\n.lib first.lib typ\n.endl\n",
    );
    let run = d.run("sim", &["--probe", "v(a)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("cyclic"));
}

#[test]
fn unsupported_transients_reject_deck_noise() {
    let d = Deck::new("noisy decision\nVdd rail 0 1\nR1 pin out 1k\nR2 out 0 1k\n.tran 1p 20p\n.trannoise fmax=1g");
    for (cmd, args) in [
        (
            "margin",
            &[
                "--vdiff",
                "out,0",
                "--strobe",
                "1e-11",
                "--out-witness",
                "witness.sp",
            ][..],
        ),
        (
            "rerun",
            &[
                "--rail",
                "rail",
                "--inputs",
                "pin",
                "--output",
                "out",
                "--threshold",
                "0.5",
                "base.sv",
                "edit.sv",
            ],
        ),
        (
            "multiverse",
            &[
                "--load-node",
                "pin",
                "--vdiff",
                "out,0",
                "--fork",
                "0",
                "--phase-step",
                "1e-12",
                "--phases",
                "1",
                "--rise",
                "1e-12",
                "--max-load",
                "0.01",
                "--strobe",
                "1e-11",
            ],
        ),
        ("floquet", &["--period", "1e-11", "--seam", "pin,out"]),
    ] {
        let run = d.run(cmd, args);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success()
                && err.contains("does not support transient noise (trannoise_fmax)"),
            "{cmd}: {err}"
        );
    }
    assert!(!d.0.join("witness.sp").exists());
}

#[test]
fn measurements_include_the_settled_switch_at_tstop() {
    let d = Deck::new(
        "terminal switch\nV1 rail 0 1\nV2 gate 0 pwl(0 0 2 2)\n\
        S1 rail out gate 0 sw1\n.model sw1 sw(ron=1k roff=1meg vt=0.75 vh=0.25)\n\
        R1 out 0 1k\n.tran 0.125 1\n.meas tran incoming find v(out) at=1\n\
        .meas tran peak max v(out)\n.meas tran hit when v(out)=0.25 rise=1\n\
        .meas tran area integ v(out)",
    );
    for args in [["--save-state", "state"], ["--restart", "state"]] {
        let run = d.run("sim", &args);
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(run.status.success(), "{log}");
        for (key, expected) in [
            ("incoming", 1. / 1001.),
            ("peak", 0.5),
            ("hit", 1.),
            ("area", 1. / 1001.),
        ] {
            let prefix = format!("{key} = ");
            let value = log
                .lines()
                .find_map(|line| line.strip_prefix(&prefix))
                .unwrap();
            close(value.parse().unwrap(), expected, 1e-9);
        }
    }
}

#[test]
fn interpolated_crossings_and_clipped_measurement_windows() {
    let d=Deck::new("ramp\nV1 a 0 PWL(0 0 10n 10)\nV2 b 0 1\n.tran 4n 10n\n.meas tran at5 find v(a,b) at=5n\n.meas tran average avg v(a) from=2n to=7n\n.meas tran delay trig v(a) val=1 rise=1 targ v(a) val=6 rise=1\n.meas tran hit when v(a)=3 rise=1\n.end\n");
    let run = d.run("sim", &["--json-out", "-"]);
    let stderr = String::from_utf8_lossy(&run.stderr).into_owned();
    output(run);
    for (name, expected, tol) in [
        ("at5", 4., 1e-10),
        ("average", 4.5, 1e-10),
        ("delay", 5e-9, 1e-18),
        ("hit", 3e-9, 1e-18),
    ] {
        let value = stderr
            .lines()
            .filter_map(|l| l.split_once(" = "))
            .find(|(k, _)| *k == name)
            .unwrap()
            .1
            .parse()
            .unwrap();
        close(value, expected, tol);
    }
}

#[test]
fn rc_import_scales_units_resolves_names_and_stamps_the_circuit() {
    let d = Deck::new("parasitics\nV1 in 0 1\nRload out 0 1k\n.end\n");
    d.write("test.spef","*SPEF \"IEEE 1481-1998\"\n*R_UNIT 1 KOHM\n*C_UNIT 1 FF\n*NAME_MAP\n*1 in\n*2 out\n*D_NET *1 5\n*CAP\n1 *1 2\n2 *1 *2 3\n*RES\n1 *1 *2 0.9:1:1.1\n*END\n*D_NET *2 3\n*CAP\n1 *2 *1 3\n*END\n");
    d.write("test.dspf","*|DSPF 1.0\n.subckt extracted in out\n*|GROUND_NET VSS\nR1 in out 1k\nC1 in VSS 2f\nC2 in out 3f\n.ends\n");
    for path in ["test.spef", "test.dspf"] {
        let csv = output(d.run("dc", &["--probe", "v(out)", "--parasitics", path]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);
        let row = output(d.run(
            "ac",
            &[
                "--source",
                "V1",
                "--start",
                "1e11",
                "--probe",
                "v(out)",
                "--parasitics",
                path,
            ],
        ));
        let b = std::f64::consts::TAU * 1e11 * 3e-15;
        let re: f64 = row
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        close(re, (2e-6 + b * b) / (4e-6 + b * b), 1e-12);
    }
}

#[test]
#[ignore = "requires the unmodified IHP SG13G2 model bundle and ngspice-47"]
fn original_ihp_library() {
    let bundle = zams_cli::env_compat::osdi_dir(None)
        .unwrap()
        .canonicalize()
        .unwrap();
    let lib = bundle.join("ihp_sg13g2/models/cornerMOSlv.lib");
    let osdi = bundle.join("osdi/psp103.osdi");
    let d = Deck::new("");
    for corner in [
        "mos_tt",
        "mos_ff",
        "mos_ss",
        "mos_sf",
        "mos_fs",
        "mos_tt_stat",
        "mos_tt_mismatch",
        "mos_ss_mismatch",
        "mos_ff_mismatch",
        "mos_sf_mismatch",
        "mos_fs_mismatch",
    ] {
        d.write("test.sp",&format!("IHP inverter\n.lib '{}' {corner}\nVdd vdd 0 1.2\nVin in 0 pulse(0 1.2 100p 50p 50p 450p 1n)\nXp out in vdd vdd sg13_lv_pmos w=1u l=0.13u\nXn out in 0 0 sg13_lv_nmos w=0.5u l=0.13u\nCload out 0 10f\n.tran 10p 1.2n 0 0.5p\n.end\n",lib.display()));
        let mut args = vec![
            "--osdi",
            osdi.to_str().unwrap(),
            "--osdi-dir",
            bundle.to_str().unwrap(),
            "--probe",
            "v(out)",
        ];
        if corner == "mos_tt" {
            args.push("--verify-ngspice");
        }
        let csv = output(d.run("sim", &args));
        let values: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|l| l.split_once(',').unwrap().1.parse().unwrap())
            .collect();
        assert!(
            values.iter().any(|x| *x < 0.1) && values.iter().any(|x| *x > 1.1),
            "{corner}"
        );
    }
}

#[test]
fn measurements_use_the_requested_sweep_and_probe_component() {
    let d=Deck::new("sweeps\nVdrive in 0 0\nR1 in out 1k\nR2 out 0 1k\nC1 out 0 1u\n.dc Vdrive 1 -1 -0.25\n.meas dc gain find v(out) at=-0.5\n.meas ac amplitude find vm(out) at=1000\n.end\n");
    for (cmd, args, name, expected) in [
        ("dc", vec!["--probe", "v(out)"], "gain", -0.25),
        (
            "ac",
            vec!["--probe", "v(out)", "--source", "Vdrive", "--start", "1000"],
            "amplitude",
            1. / 2f64.hypot(std::f64::consts::TAU),
        ),
    ] {
        let run = d.run(cmd, &args);
        let err = String::from_utf8_lossy(&run.stderr).into_owned();
        output(run);
        let (key, val) = err.trim().split_once(" = ").unwrap();
        assert_eq!(key, name);
        close(val.parse().unwrap(), expected, 1e-12);
    }
}

#[test]
fn failed_recording_preserves_previous_waveform_and_library() {
    let d = Deck::new(
        "outputs\n.lib part.lib use\n.tran 1n 2n\n.meas tran late find v(x) at=3n\n.end\n",
    );
    let part = ".lib use\nV1 x 0 1\n.endl use\n";
    d.write("part.lib", part);
    d.write("run.wave", "prior");
    for path in ["part.lib", "run.wave"] {
        assert!(!d
            .run("sim", &["--probe", "v(x)", "--wave-out", path])
            .status
            .success());
    }
    assert_eq!(fs::read_to_string(d.0.join("part.lib")).unwrap(), part);
    assert_eq!(fs::read_to_string(d.0.join("run.wave")).unwrap(), "prior");
}

#[test]
fn nodeset_selects_either_stable_solution_without_clamping_it() {
    for seed in [0.8f64, -0.8] {
        let d = Deck::new(&format!(
            "latch\nB1 q 0 V=tanh(2*V(q))\n.nodeset V(q)={seed}\n.end\n"
        ));
        let csv = output(d.run("dc", &["--probe", "v(q)"]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            seed.signum() * 0.957504024,
            1e-8,
        );
    }
}

#[test]
fn dc_grid_applies_temperature_to_diode_and_preserves_descending_range() {
    let d=Deck::new("temperature and parameter sweep\n.model dmod d(is=1p)\nI1 0 out {bias}\nD1 out 0 dmod\n.step lin param bias 3m 1m -1m\n.temp -40 80\n.end");
    let csv = output(d.run("dc", &["--probe", "v(out)"]));
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("bias,temp,v(out)"));
    // Forward voltages from ngspice-47 at -40 and +80 C (model TNOM=27 C).
    for (current, voltages) in [
        (0.003, [0.701431347, 0.453237892]),
        (0.002, [0.693285024, 0.440898742]),
        (0.001, [0.679358792, 0.419804831]),
    ] {
        for (temp, voltage) in [-40., 80.].into_iter().zip(voltages) {
            let row: Vec<f64> = lines
                .next()
                .unwrap()
                .split(',')
                .map(|s| s.parse().unwrap())
                .collect();
            close(row[0], current, 1e-17);
            close(row[1], temp, 0.);
            close(row[2], voltage, 2e-6);
        }
    }
    assert!(lines.next().is_none());
}

#[test]
fn scope_and_conditionals_are_reelaborated_per_step() {
    let d=Deck::new("sweep conditionals\n.step param k list 1 2 1\n.param gain={2*k}\n.subckt cell out\n.if (gain>2)\nB1 out 0 V={gain}\n.else\nV1 out 0 0\n.endif\n.ends\nX1 out cell\n.end");
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "k,v(out)\n1,0\n2,4\n1,0\n"
    );
}

#[test]
fn swept_transient_matches_individually_elaborated_temperature_decks() {
    let template="independent runs\n.param k=1\nV1 in 0 {k}\nR1 in out 1k\nC1 out 0 1u\n.ic v(out)={temp/100}\n.tran .3m 1m\n.meas tran sample find v(out) at=1m\n.end";
    let d = Deck::new(&template.replace(".end", ".step param k list -1 2\n.temp -20 80\n.end"));
    let rows = output(d.run("sim", &["--probe", "v(out)"]));
    let mut swept = rows.lines().skip(1);
    for k in [-1, 2] {
        for temp in [-20, 80] {
            d.write(
                "test.sp",
                &template
                    .replace("k=1", &format!("k={k}"))
                    .replace(".end", &format!(".temp {temp}\n.end")),
            );
            let single = output(d.run("sim", &["--probe", "v(out)"]));
            for sample in single.lines().skip(1) {
                let row = swept.next().unwrap().splitn(3, ',').collect::<Vec<_>>();
                assert_eq!(row[0].parse::<f64>().unwrap(), f64::from(k));
                assert_eq!(row[1].parse::<f64>().unwrap(), f64::from(temp));
                assert_eq!(row[2], sample);
            }
        }
    }
    assert!(swept.next().is_none());
}

#[test]
fn analog_restart_reproduces_ten_random_waveform_suffixes() {
    let d = Deck::new("restart\nV1 in 0 SIN(0 1 1k)\nR1 in x 1k\nC1 x 0 100n\n.option method=gear\n.tran 7u 2m 0 3u\n.meas tran energy integ v(x) from=0 to=.002\n.end");
    let probes = "v(in),v(x),i(v1)";
    let baseline = output(d.run("sim", &["--probe", probes]));
    let mut seed = 0x5eed_u32;
    // Stratify ten seeded draws so even coarse accepted steps remain distinct.
    for i in 0..10 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let time = ((i as f64 + f64::from(seed) / 4294967296.) * 0.00019).to_string();
        let saved = d.run(
            "sim",
            &[
                "--probe",
                probes,
                "--save-at",
                &time,
                "--save-state",
                "state.bin",
            ],
        );
        let stderr = String::from_utf8(saved.stderr.clone()).unwrap();
        assert_eq!(output(saved), baseline);
        let endpoint: f64 = stderr
            .lines()
            .find_map(|s| s.strip_prefix("saved analog checkpoint at "))
            .unwrap()
            .strip_suffix(" s")
            .unwrap()
            .parse()
            .unwrap();
        let expected: Vec<_> = baseline
            .lines()
            .skip(1)
            .filter(|s| s.split(',').next().unwrap().parse::<f64>().unwrap() > endpoint)
            .collect();
        assert!(!expected.is_empty());
        let resumed = d.run("sim", &["--probe", probes, "--restart", "state.bin"]);
        let saved_measure = stderr.lines().find(|s| s.starts_with("energy = ")).unwrap();
        assert!(String::from_utf8_lossy(&resumed.stderr)
            .lines()
            .any(|s| s == saved_measure));
        let suffix = output(resumed);
        // The 18-significant-digit CSV uniquely round-trips every binary64.
        assert_eq!(suffix.lines().skip(1).collect::<Vec<_>>(), expected);
    }
    let mut corrupt = fs::read(d.0.join("state.bin")).unwrap();
    corrupt[80] ^= 1;
    fs::write(d.0.join("corrupt"), corrupt).unwrap();
    assert!(!d.run("sim", &["--restart", "corrupt"]).status.success());
    assert!(!d
        .run("sim", &["--restart", "state.bin", "--errpreset", "liberal"])
        .status
        .success());
}

#[test]
fn zoom_reads_compressed_sweep_runs() {
    let d = Deck::new("zoom\n.step param bias list 1 2\nV1 x 0 {bias}\n.tran 1n 10n\n.end");
    output(d.run("sim", &["--wave-out", "sweep.wave", "--probe", "v(x)"]));
    let image = fs::read(d.0.join("sweep.wave")).unwrap();
    assert!(image.starts_with(b"XEZIMWF2"));
    let slice = output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args([
                "wave",
                "slice",
                "sweep.wave",
                "--probe",
                "v(x)",
                "--run",
                "1",
            ])
            .output()
            .unwrap(),
    );
    assert!(slice.contains("v(x)"));
    output(d.run(
        "sim",
        &[
            "--wave-format",
            "xwf1",
            "--wave-out",
            "legacy.xwf2",
            "--probe",
            "v(x)",
        ],
    ));
    assert!(fs::read(d.0.join("legacy.xwf2"))
        .unwrap()
        .starts_with(b"XEZIMWF1"));
    let csv = output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args([
                "zoom",
                "--wave-in",
                "sweep.wave",
                "--probe",
                "v(x)",
                "--start",
                "2e-9",
                "--end",
                "5e-9",
                "--run",
                "1",
            ])
            .output()
            .unwrap(),
    );
    let row: Vec<f64> = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(row, [4., 2., 2.]);
}

#[test]
fn accepted_restart_emits_only_new_endpoints() {
    let d = Deck::new("restart\nV1 x 0 sin(0 1 1k)\nR1 x 0 1k\n.tran 7u 1m 0 3u\n.end");
    let flags = ["--probe", "v(x)", "--wave-grid", "accepted"];
    let saved = d.run(
        "sim",
        &[
            &flags[..],
            &[
                "--wave-out",
                "full.xwf2",
                "--save-at",
                "0.000123",
                "--save-state",
                "state",
            ],
        ]
        .concat(),
    );
    assert!(
        saved.status.success(),
        "{}",
        String::from_utf8_lossy(&saved.stderr)
    );
    let stderr = String::from_utf8_lossy(&saved.stderr);
    let checkpoint: f64 = stderr
        .lines()
        .find_map(|s| s.strip_prefix("saved analog checkpoint at "))
        .unwrap()
        .strip_suffix(" s")
        .unwrap()
        .parse()
        .unwrap();
    output(
        d.run(
            "sim",
            &[
                &flags[..],
                &["--wave-out", "resumed.xwf2", "--restart", "state"],
            ]
            .concat(),
        ),
    );
    let read = |name| {
        let mut reader =
            zams_cli::xwf2::Reader::open(fs::File::open(d.0.join(name)).unwrap()).unwrap();
        let rows = reader.run_rows(0).unwrap();
        let times = reader.samples(0, rows.clone()).unwrap();
        times
            .into_iter()
            .zip(reader.samples(1, rows).unwrap())
            .collect::<Vec<_>>()
    };
    let full = read("full.xwf2");
    let boundary = full.iter().position(|(t, _)| *t == checkpoint).unwrap();
    assert!(!full[boundary + 1..].is_empty());
    assert_eq!(read("resumed.xwf2"), full[boundary + 1..]);
}

#[test]
fn parasitics_bind_bjt_terminals_and_leave_model_and_area_intact() {
    let d = Deck::new(
        "bjt pins\nVc c 0 1\nVb b 0 .6\nVe e 0 0\nVs s 0 0\nQ1 (c,b,e,s) mod 2\n.model mod npn\n.end",
    );
    let mut spef =
        String::from("*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n");
    let mut extraction = String::new();
    for pin in ["c", "b", "e", "s"] {
        spef.push_str(&format!(
            "*D_NET {pin} 0\n*CONN\n*P {pin} I\n*I Q1:{pin} I\n*RES\n1 {pin} Q1:{pin} 100\n*END\n"
        ));
        extraction.push_str(&format!(
            "*|NET {pin} 0\n*|I (tap_{pin} Q1 {pin} I 0 0 0)\nRw{pin} {pin} tap_{pin} 100\n"
        ));
    }
    d.write("pins.dspf", &extraction);
    d.write("pins.spef", &spef);
    let expected = Deck::new("wired BJT\nVc c 0 1\nVb b 0 .6\nVe e 0 0\nVs s 0 0\nRc c tc 100\nRb b tb 100\nRe e te 100\nRs s ts 100\nQ1 tc tb te ts mod 2\n.model mod npn\n.end");
    let cur = |d: &Deck, extra: &[&str]| {
        output(d.run("dc", &[&["--probe", "i(vc)"][..], extra].concat()))
            .lines()
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    for path in ["pins.dspf", "pins.spef"] {
        close(cur(&d, &["--parasitics", path]), cur(&expected, &[]), 1e-12);
    }
    for card in [
        "Q1 c b e mod",
        "Q1 c b e mod 2",
        "Q1 c b e mod {area}",
        "Q1 c b e mod area={area}",
    ] {
        let d = Deck::new(&format!(
            "three pins\n.param area=2\n{card}\n.model mod npn\n.end"
        ));
        d.write(
            "pins.dspf",
            "*|NET mod 0\n*|I (wrong Q1 s I 0 0 0)\nRwire mod wrong 1k\n",
        );
        let r = d.run("dc", &["--probe", "v(wrong)", "--parasitics", "pins.dspf"]);
        assert!(
            !r.status.success()
                && String::from_utf8_lossy(&r.stderr).contains("unknown extraction pin"),
            "{r:?}"
        );
    }
}

#[test]
fn instance_pins_split_shared_net_and_survive_reduced_dspf_export() {
    let d=Deck::new("split\nVdrive metal 0 1\nXload metal 0 cell\nXother metal 0 cell\n.subckt cell A B\nRinside A B 1k\n.ends\n.end\n");
    // Two identical cells share the schematic net, but have different wire resistances.
    d.write("pins.spef","*SPEF \"IEEE 1481-1998\"\n*DELIMITER |\n*R_UNIT 1 KOHM\n*C_UNIT 1 FF\n*NAME_MAP\n*1 metal\n*2 Xload\n*3 Xother\n*PORTS\n*1 I\n*D_NET *1 1\n*CONN\n*P *1 I\n*I *2|A I\n*I *3|A I\n*CAP\n1 *1 1\n*RES\n1 *1 mid 0.5\n2 mid *2|A 0.5\n3 *1 *3|A 3\n*END\n");
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&d.0)
        .args([
            "rc",
            "--netlist",
            "pins.spef",
            "--reduce",
            "reduced.dspf",
            "--fmax",
            "1meg",
        ])
        .output()
        .unwrap();
    let report = output(result);
    assert_eq!(report.matches("relative_delta_y=").count(), 4);
    assert!(report.contains("eliminated=1"));
    for file in ["pins.spef", "reduced.dspf"] {
        let csv = output(d.run("dc", &["--probe", "i(vdrive)", "--parasitics", file]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            -0.00075,
            1e-12,
        );
    }
}

#[test]
fn primitive_pin_rebinding_validates_terminal_and_owner() {
    let d = Deck::new("split\nVdrive metal 0 1\nRload metal 0 1k\n.end\n");
    for (pin, owner, expected) in [
        ("1", "metal", ""),
        ("3", "metal", "unknown extraction pin"),
        ("p", "other", "deck connects metal"),
    ] {
        d.write(
            "pins.dspf",
            &format!(
                "*|NET {owner} 0\n*|I (load_end Rload {pin} I 0 0 0)\nRwire metal load_end 1k\n"
            ),
        );
        let run = d.run(
            "dc",
            &["--probe", "v(load_end)", "--parasitics", "pins.dspf"],
        );
        if expected.is_empty() {
            close(
                output(run).lines().nth(1).unwrap().parse().unwrap(),
                0.5,
                1e-12,
            );
        } else {
            assert!(!run.status.success());
            assert!(String::from_utf8_lossy(&run.stderr).contains(expected));
        }
    }
}

#[test]
fn reduction_preserves_formal_port_order_and_nonpassive_pivot() {
    let d = Deck::new("");
    d.write(
        "input.dspf",
        ".subckt extracted out\n+ in ; formal order\n*|NET aux 0\n*|I (pin X1 A B 0 0 0)\nRaux pin 0 1k\nR1 in mid 1\nR2 mid out 1\nC1 mid 0 1n\n.ends\n",
    );
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&d.0)
        .args([
            "rc",
            "--netlist",
            "input.dspf",
            "--reduce",
            "result.dspf",
            "--fmax",
            "1meg",
            "--rtol",
            "1e-5",
        ])
        .output()
        .unwrap();
    assert!(output(run).contains("eliminated=0"));
    assert!(fs::read_to_string(d.0.join("result.dspf"))
        .unwrap()
        .starts_with(".subckt extracted\n+ out in\n"));
}

#[test]
fn spectre_corner_includes_follow_the_declaring_file() {
    let d = Deck::new("// no SPICE title\nsimulator lang=spectre\ninclude \"pdk files/lib.scs\" section=tt\nsupply (in 0) vsource dc=3\nI0 (in out) cell factor=2\nload (out 0) resistor r=1k\nbias dc dev=supply param=dc start=0 stop=3 step=1\nrun tran stop=2n step=1n");
    fs::create_dir(d.0.join("pdk files")).unwrap();
    d.write("pdk files/lib.scs", "simulator lang=spectre\nlibrary foundry\nsection ss\ninclude \"absent.scs\"\nendsection ss\nsection tt\ninclude \"cell.scs\" // relative to this library\nendsection tt\nendlibrary foundry");
    d.write(
        "pdk files/cell.scs",
        "subckt cell (p q)\nparameters factor=1\nres (p q) resistor \\\n r=1k * factor\nends cell",
    );
    let csv = output(d.run("sim", &["--probe", "v(out),i(supply)"]));
    let row: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    close(row[1], 1., 1e-9);
    close(row[2], -1e-3, 1e-12);
    let dc = output(d.run("dc", &["--probe", "v(out)"]));
    let rows: Vec<_> = dc.lines().skip(1).collect();
    assert_eq!(rows.len(), 4);
    for (i, row) in rows.iter().enumerate() {
        close(
            row.split(',').next_back().unwrap().parse().unwrap(),
            i as f64 / 3.,
            1e-9,
        );
    }

    let parsed = zams_solve::parse_spice_file(d.0.join("test.sp")).unwrap();
    let resistor = parsed
        .elements()
        .iter()
        .find(|e| e.name == "i0.res")
        .unwrap();
    let origin = resistor.location.as_ref().unwrap();
    assert!(origin.file.ends_with("pdk files/cell.scs"));
    assert_eq!(origin.line, 3);
}

#[test]
fn spectre_errors_name_the_input_file_and_one_based_line() {
    let d = Deck::new("simulator lang=spectre\ninclude \"model.scs\" section=tt");
    for (body, diagnostic) in [
        ("ahdl_include \"amp.va\"", "ahdl_include"),
        ("simulator lang=veriloga", "simulator"),
        ("model nch bsim999", "bsim999"),
        ("model clamp diode rs99=1", "rs99"),
        ("X (p 0) mystery", "mystery"),
        ("r (a b) resistor r=1k tc99=2", "tc99"),
        ("r (a b c) resistor r=1k", "terminals"),
        ("parameters scale=missing", "missing"),
        ("parameters x=1furlong", "furlong"),
        ("v (p 0) vsource type=noise", "noise"),
        ("protect", "protect"),
        ("ends rogue", "ends"),
        ("endsection other", "endsection"),
        ("include \"missing.scs\"", "missing.scs"),
        ("include \"model.scs\" section=tt", "cyclic"),
        ("bad tran stop=-1", "transient window"),
        ("v (a 0) vsource dc=foo(3)", "foo"),
    ] {
        d.write(
            "model.scs",
            &format!("library lib\nsection tt\n// comment\n{body}\nendsection tt\nendlibrary"),
        );
        let out = d.run("sim", &["--probe", "v(a)"]);
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            !out.status.success() && err.contains("model.scs:4:") && err.contains(diagnostic),
            "{body}: {err}"
        );
    }
    d.write("model.scs", "section ss\nendsection ss");
    let out = d.run("sim", &["--probe", "v(a)"]);
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(
        err.contains("test.sp:2:") && err.contains("missing section tt"),
        "{err}"
    );
}

#[test]
fn resistance_and_charge_tables_reach_dc_and_ac_stamps() {
    let d = Deck::new("tables\n.param r=100\n.temp 26.85\nV1 p 0 DC 1 AC 1\nR1 p 0 TABLE (0 2) (290 310) ({r/2} 150 150 250)\nC1 p 0 TABLE (0 2) (300) (0 4n)");
    let dc = output(d.run("dc", &["--probe", "i(v1)"]));
    close(
        dc.lines().nth(1).unwrap().parse().unwrap(),
        -1. / 150.,
        1e-12,
    );
    let ac = output(d.run("ac", &["--probe", "i(v1)", "--start", "1000"]));
    let cols: Vec<_> = ac.lines().nth(1).unwrap().split(',').collect();
    close(
        cols[2].parse().unwrap(),
        -std::f64::consts::TAU * 1000. * 2e-9,
        1e-12,
    );
}

fn compile_mock_mos(lib: &Path) {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC", "-O2"])
        .arg(source)
        .args(["-lm", "-o"])
        .arg(lib)
        .status()
        .unwrap()
        .success());
}

#[test]
fn check_bin_elaborates_both_cards_and_noiseless_osdi_contributes_zero() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    let args = [
        "--axis",
        "l",
        "--length",
        "1u",
        "--width",
        "2u",
        "--step",
        "1p",
        "--instance",
        "m1",
        "--bias",
        "d=.2,di=.2,g=1",
    ];
    for rd in [0, 10] {
        d.write("test.sp", &format!("probe\npre_osdi mos.osdi\n.model bin mos4\n.if (l<1u)\nM1 d g 0 0 bin rd=0\n.else\nM1 d g 0 0 bin rd={rd}\n.endif"));
        let result = d.run("check-bin", &args);
        if rd == 0 {
            assert!(output(result).contains("passed=true"));
        } else {
            assert!(!result.status.success());
            assert!(
                String::from_utf8_lossy(&result.stderr).contains("gm"),
                "{}",
                String::from_utf8_lossy(&result.stderr)
            );
        }
    }
    d.write("test.sp", "noise\npre_osdi mos.osdi\n.model bin mos4\nM1 d g 0 0 bin rd=0\nVd d 0 .2\nVg g 0 1\n.noise V(d) Vd LIN 1 1k 1k");
    let noise = output(d.run("noise", &[]));
    let psd: Vec<f64> = noise
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|n| n.parse().unwrap())
        .collect();
    assert_eq!(&psd[1..], &[0., 0.]);
}

#[test]
fn spectre_frequency_analyses_match_native_cards() {
    let spectre = Deck::new(
        "simulator lang=spectre
parameters hi=1M
drive (in 0) vsource dc=1 mag=2 phase=90
sense (in p) iprobe
R1 (p out) resistor r=1k
R2 (out 0) resistor r=2k
C1 (out 0) capacitor c=1n
small ac start=1k stop=hi dec=2
deviceNoise (out 0) noise start=1k stop=hi dec=2 iprobe=drive
loop stb probe=sense start=1k stop=hi dec=2",
    );
    let spice = Deck::new(
        "equivalent deck
Vdrive in 0 DC 1 AC 2 90
Vsense in p 0
R1 p out 1k
R2 out 0 2k
C1 out 0 1n
.ac dec 2 1k 1meg
.noise v(out,0) Vdrive dec 2 1k 1meg
.stb Vsense dec 2 1k 1meg",
    );
    for (cmd, args) in [
        ("ac", &["--probe", "v(out)"][..]),
        ("noise", &[]),
        ("stb", &[]),
    ] {
        assert_eq!(output(spectre.run(cmd, args)), output(spice.run(cmd, args)));
    }
    let branch = output(spectre.run("ac", &["--probe", "i(drive)"]));
    assert_eq!(
        branch.replace("i(drive)", "i(vdrive)"),
        output(spice.run("ac", &["--probe", "i(vdrive)"]))
    );
}

#[test]
fn spectre_numbered_mos_family_resolves_in_subcircuit() {
    let src = "simulator lang=spectre
Vd (d 0) vsource dc=0.2
Vg (g 0) vsource dc=1
cell0 (d g) transistor
subckt transistor (dr gate)
  fet (dr gate 0 0) nch w=2u l=1u
  model nch.1 mos1 vto=0.4 kp=100u lmin=0 lmax=3u wmin=0 wmax=2u
  model nch.2 mos1 vto=0.4 kp=300u lmin=0 lmax=3u wmin=2u wmax=4u
ends transistor";
    let current = |src: &str| output(Deck::new(src).run("dc", &["--probe", "i(vd)"]));
    for (width, bin) in [("1u", "nch.1"), ("2u", "nch.2")] {
        let deck = src.replace("w=2u", &format!("w={width}"));
        let expected = current(&deck.replace("nch w=", &format!("{bin} w=")));
        assert_eq!(current(&deck), expected);
        assert_eq!(current(&format!("{deck}\nmodel nch mos1 kp=1m")), expected);
    }
}

#[test]
fn spectre_level_one_and_osdi_resolve_local_forward_models() {
    let d = Deck::new(
        "simulator lang=spectre
Vd (d 0) vsource dc=0.2
Vg (g 0) vsource dc=1
cell0 (d g) transistor
subckt transistor (dr gate)
  fet (dr gate 0 0) local w=2um l=1um
  model local mos1 type=n vto=0.4 kp=200u
ends transistor",
    );
    let drain_current = || {
        output(d.run("dc", &["--probe", "i(vd)"]))
            .lines()
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let current = drain_current();
    assert!(current < -1e-6);
    let base = fs::read_to_string(d.0.join("test.sp")).unwrap();
    let inherited = base.replace("cell0 (d g) transistor", "cell0 (d g) transistor m=3");
    for (src, copies) in [
        (base.replace("l=1um", "l=1um m=3"), 3.),
        (inherited.replace("l=1um", "l=1um m=2"), 6.),
        (inherited, 3.),
    ] {
        d.write("test.sp", &src);
        close(drain_current(), copies * current, 1e-12);
    }
    d.write("test.sp", &base.replace("l=1um", "l=1um m=2 $mfactor=4"));
    let duplicate = d.run("dc", &["--probe", "i(vd)"]);
    assert!(!duplicate.status.success());
    assert!(
        String::from_utf8_lossy(&duplicate.stderr).contains("duplicate MOS1 instance multiplier")
    );
    let lib = d.0.join("device.osdi");
    compile_mock_mos(&lib);
    d.write(
        "test.sp",
        "simulator lang=spectre
parameters rd0=10
Vd (d 0) vsource dc=0.2
Vg (g 0) vsource dc=1
cell0 (d g) transistor
include \"mos.scs\" section=tt",
    );
    d.write(
        "mos.scs",
        "section tt
subckt transistor (dr gate)
  fet (dr gate 0 0) local rd=rd0
  model local mos4
ends transistor
endsection tt",
    );
    let result = output(d.run(
        "op",
        &["--osdi", lib.to_str().unwrap(), "--instance", "cell0.fet"],
    ));
    assert!(result.contains("\"cell0.fet\""), "{result}");
    let golden = Deck::new(
        "native reference
Vd d 0 0.2
Vg g 0 1
.model local mos4
M1 d g 0 0 local rd=10",
    );
    assert_eq!(
        result.replace("cell0.fet", "m1"),
        output(golden.run("op", &["--osdi", lib.to_str().unwrap()]))
    );
}

#[test]
fn alter_rebuilds_independent_cases_and_retains_the_base_sweep() {
    let d = Deck::new(
        "altered divider
.param r=1k
.step param drive list 1 2
Vin in 0 {drive}
Xcell in out filter
.subckt filter a b
Rtop a b {r}
.ends
Rload out 0 1k
.tran 1n 1n
.alter change parameter
.param r=3k
.alter change load and topology
Rload out 0 2k
Rparallel out 0 2k",
    );
    let result = output(d.run("sim", &["--probe", "v(out)"]));
    let mut rows = result.lines();
    assert_eq!(rows.next(), Some("alter,drive,time_s,v(out)"));
    for (i, expected) in [0.5, 1., 0.25, 0.5, 0.5, 1.].into_iter().enumerate() {
        let row: Vec<f64> = rows
            .next()
            .unwrap()
            .split(',')
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(row[..2], [(i / 2) as f64, (i % 2 + 1) as f64]);
        close(row[3], expected, 1e-10);
    }
    assert_eq!(rows.next(), None);
}

#[test]
fn file_waveforms_follow_includes_and_protect_the_input() {
    let d = Deck::new("wave\n.include \"files/cell.inc\"\nX1 out cell\n.tran 0.5n 2n");
    fs::create_dir(d.0.join("files")).unwrap();
    let data = "# time and amplitude\n0, 0\n1n, 2 // peak\n2n, 0\n";
    d.write("files/Wave DATA.txt", data);
    d.write(
        "files/cell.inc",
        ".subckt cell out\nVwav out 0 PWL(FILE=\"Wave DATA.txt\") AC 3\n.ends",
    );
    let spice = output(d.run("sim", &["--probe", "v(out)"]));
    let samples: Vec<f64> = spice
        .lines()
        .skip(1)
        .map(|row| row.split(',').nth(1).unwrap().parse().unwrap())
        .collect();
    for (a, b) in samples.iter().zip([1., 2., 1., 0.]) {
        close(*a, b, 1e-7);
    }
    assert_eq!(samples.len(), 4);
    d.write("test.sp","simulator lang=spectre\ninclude \"files/cell.scs\"\ninst (out) cell\nrun tran step=0.5n stop=2n");
    d.write(
        "files/cell.scs",
        "subckt cell (out)\nwave (out 0) vsource type=pwl file=\"Wave DATA.txt\" mag=3\nends cell",
    );
    assert_eq!(spice, output(d.run("sim", &["--probe", "v(out)"])));
    assert!(output(d.run("ac", &["--probe", "v(out)", "--start", "1"])).contains(",3,0,3,0"));
    let collide = d.run(
        "sim",
        &["--probe", "v(out)", "--wave-out", "files/Wave DATA.txt"],
    );
    assert!(!collide.status.success());
    assert_eq!(
        fs::read_to_string(d.0.join("files/Wave DATA.txt")).unwrap(),
        data
    );
    for bad in ["1n NaN", "0 1", "2n 1 2"] {
        d.write("files/Wave DATA.txt", &format!("0 0\n{bad}"));
        let run = d.run("sim", &["--probe", "v(out)"]);
        assert!(
            !run.status.success()
                && String::from_utf8_lossy(&run.stderr).contains("Wave DATA.txt:2:")
        );
    }
}

#[test]
fn spectre_sweep_spacing_preserves_steps_and_explicit_frequencies() {
    let d = Deck::new("");
    for (card, grid) in [
        ("start=1k stop=3k lin=2", vec![1000., 2000., 3000.]),
        ("start=lo stop=100k log=2", vec![1000., 10000., 100000.]),
        ("values=[3k lo 2k]", vec![1000., 2000., 3000.]),
        (
            "start=1k stop=3.1k step=lo values=[1.5k 2k]",
            vec![1000., 1500., 2000., 3000.],
        ),
        ("freq=lo", vec![1000.]),
    ] {
        d.write("test.sp",&format!("simulator lang=spectre\nparameters lo=1k\nVtest(in 0) vsource mag=1\nscan ac {card} annotate=status"));
        let csv = output(d.run("ac", &["--probe", "v(in)"]));
        let rows: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|s| s.split(',').next().unwrap().parse().unwrap())
            .collect();
        assert_eq!(rows.len(), grid.len());
        for (freq, expected) in rows.into_iter().zip(grid) {
            close(freq, expected, 1e-9);
        }
    }
}

#[test]
fn large_file_current_source_matches_inline_and_is_rebuilt_for_alter() {
    use std::fmt::Write;
    let d=Deck::new("sampled current\nIwave 0 out PWL FILE='samples.csv'\nRload out 0 1k\n.tran 0.5n 1n\n.alter load\nRload out 0 2k");
    let mut points = String::new();
    for i in 0..100_000 {
        writeln!(points, "{i}e-9,{i}e-3").unwrap();
    }
    d.write("samples.csv", &points);
    let csv = output(d.run("sim", &["--probe", "v(out)"]));
    let reference=Deck::new("inline reference\nIwave 0 out PWL(0 0 1n 1m)\nRload out 0 1k\n.tran 0.5n 1n\n.alter load\nRload out 0 2k");
    assert_eq!(csv, output(reference.run("sim", &["--probe", "v(out)"])));
}

fn compile_resistor(d: &Deck) {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC", "-O2"])
        .arg(source)
        .args(["-lm", "-o"])
        .arg(d.0.join("fixture.osdi"))
        .status()
        .unwrap()
        .success());
}

#[test]
fn osdi_integer_model_expression_preserves_near_integer_ratio() {
    let d = Deck::new(
        "integer scale
pre_osdi fixture.osdi
.model load resistor resistance=1k scale={300u/100u}
Nload out 0 load
Vin out 0 0.1",
    );
    compile_resistor(&d);
    let run = |threads| output(d.run("dc", &["--probe", "i(vin)", "--threads", threads]));
    let csv = run("1");
    assert_eq!(csv, run("20"));
    close(csv.lines().nth(1).unwrap().parse().unwrap(), -300e-6, 1e-15);
}

#[test]
fn alter_model_cards_reconfigure_only_the_selected_case() {
    let d = Deck::new(
        "model variants
pre_osdi fixture.osdi
.model load resistor resistance=1k label=\"sample\"
Nload out 0 load
Vin out 0 1
.alter higher resistance
.model load resistor resistance=2k label=\"sample\"
.alter higher bias
Vin out 0 2",
    );
    compile_resistor(&d);
    let csv = output(d.run("dc", &["--probe", "i(vin)"]));
    let rows: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|s| s.split(',').nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(rows.len(), 3);
    for (i, expected) in rows.iter().zip([-1e-3, -0.5e-3, -2e-3]) {
        close(*i, expected, 1e-12);
    }
    d.write("test.sp","simulator lang=spectre\nmodel load osdi module=resistor\n+ resistance=1k label=\"Sample string\"\ncell (out 0) load\ndrive (out 0) vsource dc=1");
    let dc = output(d.run("dc", &["--probe", "i(drive)", "--osdi", "fixture.osdi"]));
    close(dc.lines().nth(1).unwrap().parse().unwrap(), -1e-3, 1e-12);
}

#[test]
fn translated_spectre_cards_keep_node_spelling_and_local_sweep_bindings() {
    let d=Deck::new("simulator lang=spectre\ndrive (Out 0) vsource mag=1\nload (out 0) resistor r=1k\na ac freq=1k");
    let err = d.run("ac", &["--probe", "v(out)"]);
    assert!(
        !err.status.success()
            && String::from_utf8_lossy(&err.stderr)
                .contains("test.sp:3: case-distinct Spectre nets")
    );
    d.write("test.sp","simulator lang=spectre\nparameters f=9M\nsubckt filter (out)\nparameters f=1k\nscan ac values=[f 2*f]\nends filter\ndrive (out 0) vsource mag=1\ninst (out) filter f=2k");
    let csv = output(d.run("ac", &["--probe", "v(out)"]));
    let hz: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|l| l.split(',').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(hz, [2000., 4000.]);
}

#[test]
fn hierarchical_ledger_and_diode_noise_match_flat_devices() {
    // "tap.v" needs component escaping in addition to the instance prefix.
    let d = Deck::new("internal terminals\n.subckt cell p\nR1 p tap.v 1k\nD1 tap.v 0 diode\n.model diode d(is=1p rs=470)\nC1 tap.v 0 1p\n.ends\nX1 in cell\nV1 in 0 0.5\n.tran 20p 1n");
    let ledger = output(d.run("ledger", &["--probe", "v(x1.tap%2ev)"]));
    assert!(
        ledger.contains("x1.r1") && ledger.contains("x1.d1"),
        "{ledger}"
    );
    let noise = |deck: &Deck, probe| {
        let csv = output(deck.run(
            "pnoise",
            &["--period", "1n", "--frequency", "1e6", "--probe", probe],
        ));
        csv.lines()
            .nth(1)
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
    };
    let flat = Deck::new("flat\nR1 in tap 1k\nRseries tap junction 470\nD1 junction 0 diode\n.model diode d(is=1p)\nC1 tap 0 1p\nV1 in 0 0.5\n.tran 20p 1n");
    let expected = noise(&flat, "v(tap)");
    assert!(expected > 0.);
    close(noise(&d, "v(x1.tap%2ev)") / expected, 1., 1e-6);
}

#[test]
fn coarse_soa_resolves_time_dependent_behavioral_source() {
    let d = Deck::new("behavioral sine\nB1 out 0 V=sin(2*pi*1000*time)\n.tran 1 1");
    let report = output(d.run("soa", &["--probe", "v(out)", "--limit", "0.9"]));
    assert!(report.contains("\"violated\":true"), "{report}");
    let peak = report
        .split_once("\"peak_abs\":")
        .unwrap()
        .1
        .split(',')
        .next()
        .unwrap()
        .parse()
        .unwrap();
    close(peak, 1., 1e-4);
}

#[test]
fn conditional_alter_and_file_sources_follow_each_sweep_point() {
    let d = Deck::new(
        "conditional replacements
.subckt unused p
Vunused p 0 PWL FILE=never-instantiated.txt
.ends
.if 0
Xunused a.b unused
.endif
.step param enabled list 0 1
.if enabled
Vin a.b 0 3
.else
Vin a.b 0 4
.endif
.tran 1n 1n
.alter conditional file
.if enabled
Vin a.b 0 PWL FILE=wave.txt
.else
.if 0
Vin a.b 0 PWL FILE=missing.txt
.endif
.endif",
    );
    d.write("wave.txt", "0 7\n1n 7");
    let csv = output(d.run("sim", &["--probe", "v(a.b)"]));
    let volts: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|l| l.rsplit(',').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(volts, [4., 3., 4., 7.]);
}

#[test]
fn spectre_current_aliases_in_sensitivity_and_soa() {
    let d = Deck::new("simulator lang=spectre\nsupply (out 0) vsource dc=1\nload (out 0) resistor r=1k\nrun tran step=1n stop=1n");
    let sens = output(d.run("sens", &["--probe", "i(supply)"]));
    assert!(
        sens.contains("\"load\"") && sens.contains("\"supply.dc\""),
        "{sens}"
    );
    let soa = output(d.run("soa", &["--probe", "i(supply)", "--limit", "0.0009"]));
    assert!(soa.contains("\"violated\":true"), "{soa}");
}

#[test]
fn ngspice47_hot_bjt_and_sidewall_diode_sweep_replays_across_workers() {
    let deck = Deck::new(
        "BJT and diode bias sweep
.options gmin=1e-30 reltol=1e-10 abstol=1e-20
.temp 125
Vx x 0 .55
Vc c 0 1
Q1 c x 0 qm
.model qm npn(is=1e-16 rb=100 trb1=-.002 trb2=5e-6 bf=100)
Va a 0 .15
D1 a 0 dm pj=2
.model dm D(is=0 jsw=3e-15 n=2 tnom=37 eg=.7 xti=3.5)
.dc Vx .55 .60 .002
.end",
    );
    // ngspice-47 OP at the first point. Allow for the different k/q
    // constants in the built-in BJT and diode exponential laws.
    for (probe, expected) in [
        ("i(vx)", -8.253171197170756e-7_f64),
        ("i(va)", -3.7106002408087326e-11),
    ] {
        let run = |threads| output(deck.run("dc", &["--probe", probe, "--threads", threads]));
        let csv = run("1");
        assert_eq!(csv, run("20"));
        let value = csv.lines().nth(1).unwrap().split_once(',').unwrap().1;
        close(value.parse().unwrap(), expected, 1e-5 * expected.abs());
    }
}

#[test]
fn diode_models_use_local_tnom_and_inherit_sidewall_emission() {
    let deck = Deck::new(
        "diode defaults
.options gmin=1e-30 tnom=27
.subckt cell p q ref=57
D1 p 0 local
D2 q 0 fixed
.model local D(is=1.64e-14)
.model fixed D(is=1.64e-14 TNOM=27)
.options tnom={ref}
.ends
X1 a b cell
Va a 0 .55
Vb b 0 .55
Vs s 0 .552
Ds s 0 side pj=2
.model side D(is=0 jsw=3.19e-14 n=1.6)
.dc Va .55 .60 .002",
    );
    // ngspice-47 at the initial bias with TNOM explicit on each model.
    for (probe, expected) in [
        ("i(va)", -4.286691855554776e-7_f64),
        ("i(vb)", -2.817233436642303e-5),
        ("i(vs)", -3.959774313492428e-8),
    ] {
        let run = |threads| output(deck.run("dc", &["--probe", probe, "--threads", threads]));
        let csv = run("1");
        assert_eq!(csv, run("20"));
        let value = csv.lines().nth(1).unwrap().split_once(',').unwrap().1;
        close(value.parse().unwrap(), expected, 1e-5 * expected.abs());
    }
}

#[test]
fn spectre_mos1_ngspice47_dc_and_ac_are_bit_exact_across_workers() {
    let check = |temp, vd, vg: f64, geometry, analysis, probe, column: usize, expected: f64| {
        let sweep = if analysis == "dc" {
            format!("run dc dev=gate start={vg} stop={} step=0.01", vg + 0.01)
        } else {
            "run ac freq=1M".to_string()
        };
        let deck = Deck::new(&format!(
            "simulator lang=spectre
simOpts options temp={temp} tnom=27 gmin=1e-30
supply (d 0) vsource dc={vd}
gate (g 0) vsource dc={vg} mag=1
model dev mos1 type=n kp=100u vto=.45 lambda=.02 tox=10n cgso=0 cgdo=0 cgbo=0 cj=0 js=.01
fet (d g 0 0) dev w=10u l=1u {geometry}
{sweep}"
        ));
        let run = |threads| output(deck.run(analysis, &["--probe", probe, "--threads", threads]));
        let csv = run("1");
        assert_eq!(csv, run("20"));
        let value = csv.lines().nth(1).unwrap().split(',').nth(column).unwrap();
        close(value.parse().unwrap(), expected, 1e-11 * expected.abs());
    };
    // ngspice-47 voltage source branch currents. AC gate drive is one volt.
    check(
        125,
        1.,
        1.2,
        "",
        "dc",
        "i(supply)",
        1,
        -2.4040652687862366e-4,
    );
    check(
        125,
        1.,
        1.2,
        "",
        "ac",
        "i(supply)",
        1,
        -5.665732660375006e-4,
    );
    check(27, 1., 0.44, "", "dc", "i(supply)", 1, -1e-14);
    check(
        125,
        -0.5,
        -1.,
        "ad=2p as=3p m=2",
        "dc",
        "i(supply)",
        1,
        8.05986142861391e-3,
    );
    let omega = std::f64::consts::TAU * 1e6;
    for (vd, vg, cgg) in [
        (0., -1., 3.45314379969e-14),
        (0., 0., 2.5898578497674993e-14),
        (1., 1.2, 2.30209586646e-14),
    ] {
        check(27, vd, vg, "", "ac", "i(gate)", 2, -omega * cgg);
    }
}

#[test]
fn spectre_mos1_gate_rc_in_accumulation_depletion_and_inversion() {
    // Ground drain, source and body so Cgg alone sets the RC pole.
    for (kind, sign) in [("n", 1.), ("p", -1.)] {
        for (bias, fraction) in [(-1., 1.), (0., 0.75), (1.2, 1.)] {
            let vg = sign * bias;
            let deck = Deck::new(&format!(
                "simulator lang=spectre
drive (in 0) vsource dc={vg} mag=1
res (in g) resistor r=1k
model dev mos1 type={kind} vth=.45 phi=.6 tox=10n cgso=0 cgdo=0 cgbo=0 cj=0
fet (0 g 0 0) dev w=1m l=10u
run ac freq=10M"
            ));
            let run = |threads| output(deck.run("ac", &["--probe", "v(g)", "--threads", threads]));
            let csv = run("1");
            assert_eq!(csv, run("20"));
            let mag = csv.lines().nth(1).unwrap().split(',').nth(3).unwrap();
            let cgg = fraction * 3.45314379969e-11;
            let expected = 1. / (1. + (std::f64::consts::TAU * 1e7 * 1e3 * cgg).powi(2)).sqrt();
            close(mag.parse().unwrap(), expected, 1e-11);
        }
    }
}

#[test]
fn spectre_mos1_pmos_pull_up_is_off_with_gate_at_supply() {
    for kind in ["pmos", "PMOS", "Pmos"] {
        let deck = Deck::new(&format!(
            "simulator lang=spectre
supply (vdd 0) vsource dc=1
model pullup {kind} level=1 kp=1m vto=-0.4
fet (out vdd vdd vdd) pullup w=1u l=1u
load (out 0) resistor r=1k
run tran step=1p stop=10p"
        ));
        let csv = output(deck.run("sim", &["--probe", "v(out)"]));
        let last = csv.lines().last().unwrap().split_once(',').unwrap().1;
        close(last.parse().unwrap(), 0., 1e-8);
    }
}

#[test]
fn spectre_mos1_supports_signed_depletion_thresholds() {
    for (polarity, drain, threshold) in [("n", "0.1", "-0.5"), ("p", "-0.1", "0.5")] {
        let text = format!("simulator lang=spectre\nsupply (d 0) vsource dc={drain}\nmodel dev mos1 type={polarity} kp=1m vto={threshold}\nfet (d 0 0 0) dev\nrun tran step=1n stop=1n");
        let d = Deck::new(&text);
        let csv = output(d.run("sim", &["--probe", "i(supply)"]));
        let current: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert!(current.abs() > 1e-5, "{csv}");

        let sign = if polarity == "p" { "-" } else { "" };
        let sweep = |parameter: &str| {
            d.write(
                "test.sp",
                &format!(
                    "simulator lang=spectre
supply (d 0) vsource dc={sign}1
gate (g 0) vsource dc=0
model dev mos1 type={polarity} kp=1m lambda=0.02 {parameter}
fet (d g 0 0) dev w=1u l=1u
run dc dev=gate start=0 stop={sign}0.2 step={sign}0.1"
                ),
            );
            let run =
                |threads| output(d.run("dc", &["--probe", "i(supply)", "--threads", threads]));
            let csv = run("1");
            assert_eq!(csv, run("20"));
            let values: Vec<f64> = csv
                .lines()
                .skip(1)
                .map(|row| row.split_once(',').unwrap().1.parse().unwrap())
                .collect();
            assert_eq!(values.len(), 3);
            values
        };
        let reference = sweep(&format!("vto={threshold}"));
        close(reference[0].abs(), 127.5e-6, 1e-8);
        for values in [sweep(&format!("vt0={threshold}")), sweep("vth=-0.5")] {
            for (actual, expected) in values.iter().zip(&reference) {
                close(*actual, *expected, 1e-12);
            }
        }
        for current in sweep("vth=0.5") {
            close(current, 0., 1e-10);
        }
        d.write("test.sp", &text.replace("kp=1m", "kp=1m vth=1"));
        let run = d.run("sim", &["--probe", "i(supply)"]);
        assert!(
            !run.status.success()
                && String::from_utf8_lossy(&run.stderr).contains("conflicting MOS1 threshold")
        );
    }
}

#[test]
fn shooting_checks_state_correction_for_slow_rc() {
    let d = Deck::new("slow forced RC\nV1 in 0 SIN(1 0.1 31250000)\nR1 in out 1k\nC1 out 0 1\n.ic v(out)=0\n.tran 1n 32n");
    for method in ["be", "trbdf2"] {
        let run = d.run(
            "pss",
            &["--period", "32n", "--probe", "v(out)", "--method", method],
        );
        assert!(!String::from_utf8_lossy(&run.stderr).contains("newton_iterations=0"));
        let csv = output(run);
        for row in csv.lines().skip(1) {
            let volts = row.split_once(',').unwrap().1.parse().unwrap();
            // T/tau is 3.2e-11. The ripple is tiny and the mean is the 1 V DC drive.
            close(volts, 1., 5e-4);
        }
    }
}

#[test]
fn periodic_analysis_rejects_nonperiodic_forcing_aliases_and_unstable_noise() {
    let args = ["--period", "1", "--probe", "v(out)"];
    for source in [
        "V1 out 0 sin(0 1 1.5)",
        "B1 out 0 V=sin(3*pi*time)",
        "V1 out 0 PWL(0 0 2 0 3 1)",
    ] {
        let d = Deck::new(&format!("incompatible drive\n{source}\n.tran .03125 1"));
        let run = d.run("pss", &args);
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("period"),
            "{run:?}"
        );
    }
    let d = Deck::new("alias\nV1 out 0 0 AC 1\n.tran .03125 1");
    let run = d.run(
        "pac",
        &[&args[..], &["--frequency", "0", "--sideband", "32"]].concat(),
    );
    assert!(!run.status.success() && String::from_utf8_lossy(&run.stderr).contains("Nyquist"));
    let d = Deck::new("unstable RC\nR1 out 0 1\nC1 out 0 1\nB1 out 0 I=-2*v(out)\n.tran .03125 1");
    let run = d.run("pnoise", &[&args[..], &["--frequency", "0.1"]].concat());
    assert!(
        !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("stable orbit"),
        "{run:?}"
    );
}

#[test]
fn inactive_global_include_and_pwl_do_not_bind() {
    let deck = Deck::new(
        "scopes
Vexternal mid 0 12
.if 0
.global mid
.include missing.inc
Vbad bad 0 PWL FILE=
.else
.include cell.inc
.endif
X1 out cell
.tran 1n 1n",
    );
    deck.write(
        "cell.inc",
        ".subckt cell out\nVlocal mid 0 3\nBcopy out 0 V=V(mid)\n.ends",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out)"]));
    assert_eq!(
        csv.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .next_back()
            .unwrap()
            .parse::<f64>()
            .unwrap(),
        3.
    );
}

#[test]
fn unresolved_narrow_behavioral_pulse_cannot_pass_soa() {
    let deck = Deck::new("pulse\nB1 out 0 V=exp(-((time-0.1234567)/1e-6)^2)\n.tran 1 1");
    let run = deck.run("soa", &["--probe", "v(out)", "--limit", "0.5"]);
    let warning = String::from_utf8_lossy(&run.stderr).contains("undecidable");
    let report = output(run);
    assert!(
        report.contains("\"violated\":true") || warning && report.contains("\"violated\":null"),
        "{report}"
    );
}

#[test]
fn dotted_initial_conditions_and_nodesets_resolve_in_their_instance() {
    let deck = Deck::new(
        "initial conditions
.subckt cell
R1 a.b 0 1k
C1 a.b 0 1n
.nodeset v(a.b)=8
.ic v(a.b)=3
.ends
X1 cell
.tran 1n 1n",
    );
    let csv = output(deck.run("sim", &["--probe", "v(x1.a.b)"]));
    let volts = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .next_back()
        .unwrap()
        .parse::<f64>()
        .unwrap();
    close(volts, 3. * (-1e-3_f64).exp(), 1e-8);
}

#[test]
fn pnoise_accepts_slow_decay_and_rejects_average_at_mesh_nyquist() {
    let deck = Deck::new("slow RC\nR1 out 0 1e14\nC1 out 0 1\n.tran .03125 1");
    let run = |hz| {
        deck.run(
            "pnoise",
            &[
                "--period",
                "1",
                "--method",
                "be",
                "--probe",
                "v(out)",
                "--frequency",
                hz,
                "--readout",
                "average",
            ],
        )
    };
    let critical = run("0.25");
    assert!(
        !critical.status.success()
            && String::from_utf8_lossy(&critical.stderr).contains("undecidable"),
        "{critical:?}"
    );
    deck.write(
        "test.sp",
        "slow stable RC\nR1 out 0 1e9\nC1 out 0 1\n.tran .03125 1",
    );
    output(run("0.25"));
    let alias = run("16");
    assert!(
        !alias.status.success() && String::from_utf8_lossy(&alias.stderr).contains("Nyquist"),
        "{alias:?}"
    );
}

#[test]
fn alter_subcircuit_replaces_a_selected_include() {
    let deck = Deck::new(
        "selected cell
.if 1
.include base.inc
.endif
X1 out cell
.alter direct replacement
.subckt cell p
V1 p 0 4
.ends
.alter included replacement
.if 1
.include other.inc
.endif
.alter unchanged",
    );
    deck.write("base.inc", ".subckt cell p\nV1 p 0 2\n.ends");
    deck.write("other.inc", ".subckt cell p\nV1 p 0 6\n.ends");
    for threads in ["1", "20"] {
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)", "--threads", threads])),
            "alter,v(out)\n0,2\n1,4\n2,6\n3,2\n"
        );
    }
}

#[test]
fn temperature_list_keeps_negative_corner_after_function() {
    let src = "rated corners
.param rated=125
.temp {min(rated,150)} -55
V1 out 0 {temper}";
    let deck = Deck::new(src);
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "temp,v(out)\n125,125\n-55,-55\n"
    );
    deck.write("test.sp", &src.replace("-55", "- 55"));
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "v(out)\n70\n"
    );
}

#[test]
fn temperature_list_in_selected_branch_sweeps_both_corners() {
    let src = "conditional corners
.param cold=1
.if cold
.temp -40 -20
.else
.temp 70 90
.endif
V1 out 0 {temper}";
    let deck = Deck::new(src);
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "temp,v(out)\n-40,-40\n-20,-20\n"
    );
    deck.write("test.sp", &src.replace("cold=1", "cold=0"));
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "temp,v(out)\n70,70\n90,90\n"
    );
    deck.write(
        "test.sp",
        &src.replace(".param cold=1", ".param cold=1\n.step param cold list 1 0"),
    );
    let run = deck.run("dc", &["--probe", "v(out)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("conditional .temp list changes"));
}

#[test]
fn temperature_list_uses_selected_parameter_declarations() {
    let source = "selected temperature list
.param a=3 b={a*2}
.temp {b} {b+5}
.if b==6
.param a=20
.else
.param a=10
.endif
V1 out 0 {a+temper}";
    for src in [
        source.to_owned(),
        source
            .replace(".temp", ".step param temp list")
            .replace(".param a=20", ".include hot.inc")
            .replace(".param a=10", ".include missing.inc"),
    ] {
        let deck = Deck::new(&src);
        deck.write("hot.inc", ".param a=20");
        for threads in ["1", "20"] {
            assert_eq!(
                output(deck.run("dc", &["--probe", "v(out)", "--threads", threads])),
                "temp,v(out)\n40,60\n45,65\n"
            );
        }
    }
}

#[test]
fn temperature_list_defers_unrelated_step_guards_and_checks_its_operands() {
    let src = "step guard
.param ambient=30
.temp {ambient} {ambient+10}
.step param enable list 0 1
.if enable
.param gain=2
.else
.param gain=1
.endif
V1 out 0 {temper*gain}";
    let deck = Deck::new(src);
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "temp,enable,v(out)\n30,0,30\n30,1,60\n40,0,40\n40,1,80\n"
    );
    let varying = Deck::new(&src.replace("gain=2", "gain=2 ambient=20"));
    let run = varying.run("dc", &["--probe", "v(out)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr)
        .contains("sweep axis depends on .step-selected temperature (ambient)"));
}

#[test]
fn selected_includes_supply_parameters_to_later_branches_and_alter() {
    let deck = Deck::new(
        "selected declarations
.param volts={level * 2}
.if 1
.include params.inc
.endif
.if level
.include source.inc
.else
.include missing.inc
.endif
.tran 1n 1n
.alter replace source
Vout out 0 9",
    );
    deck.write("params.inc", ".param level=3");
    deck.write("source.inc", "Vout out 0 {volts}");
    let csv = output(deck.run("sim", &["--probe", "v(out)"]));
    let values: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|row| row.rsplit(',').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(values, [6., 9.]);
}

#[test]
fn soa_does_not_certify_indirect_conditional_peaks() {
    let deck = Deck::new("narrow threshold\nB1 p 0 V=sin(2*pi*(time+0.1234567))\nB2 out 0 V=if(V(p)>0.9999999999,10,0)\n.tran 1 1");
    let observed = output(deck.run("soa", &["--probe", "v(out)", "--limit", "5"]));
    assert!(!observed.contains("\"violated\":false"), "{observed}");
    let run = deck.run("soa", &["--probe", "v(out)", "--limit", "11"]);
    assert!(String::from_utf8_lossy(&run.stderr).contains("undecidable"));
    assert!(output(run).contains("\"violated\":null"));
}

#[test]
fn dependent_sources_are_ineligible_transfer_and_sweep_drives() {
    for (name, device) in [
        ("E1", "E1 out 0 in 0 2"),
        ("H1", "H1 out 0 V1 1"),
        ("B1", "B1 out 0 V=V(in)"),
    ] {
        for (command, analysis) in [
            ("tf", format!(".tf V(out) {name}")),
            ("tf", format!(".tf I({name}) V1")),
            ("dc", format!(".dc V1 0 1 1 {name} 0 1 1")),
            ("dc", format!(".dc {name} 0 1 1 V1 0 1 1")),
        ] {
            let d = Deck::new(&format!(
                "controlled\nV1 in 0 1\n{device}\nR1 out 0 1k\n{analysis}"
            ));
            let args: &[&str] = if command == "dc" {
                &["--probe", "v(out)"]
            } else {
                &[]
            };
            let run = d.run(command, args);
            assert!(
                !run.status.success()
                    && String::from_utf8_lossy(&run.stderr).contains("independent"),
                "{run:?}"
            );
        }
    }
}

#[test]
fn mixed_inactive_files_and_conditional_parasitic_pins() {
    let deck = Deck::new("simulator lang=spectre\nload (out 0) resistor r=1k\nsimulator lang=spice\n.if 0\n.include absent.inc\nV1 out 0 PWL FILE=absent.txt\n.else\n.include drive.inc\n.endif");
    deck.write("drive.inc", "V1 out 0 PWL FILE=wave.txt");
    deck.write("wave.txt", "0 3\n1 3");
    close(
        output(deck.run("dc", &["--probe", "v(out)"]))
            .lines()
            .nth(1)
            .unwrap()
            .parse()
            .unwrap(),
        3.,
        1e-12,
    );
    deck.write(
        "test.sp",
        "extraction\nV1 metal 0 1\n.if 0\nRload wrong 0 1k\n.else\n.include load.inc\n.endif",
    );
    deck.write("load.inc", "Rload metal 0 1k");
    deck.write(
        "pins.dspf",
        "*|NET metal 0\n*|I (load_end Rload p I 0 0 0)\nRwire metal load_end 1k",
    );
    close(
        output(deck.run(
            "dc",
            &["--probe", "v(load_end)", "--parasitics", "pins.dspf"],
        ))
        .lines()
        .nth(1)
        .unwrap()
        .parse()
        .unwrap(),
        0.5,
        1e-12,
    );
}

#[test]
fn parallel_op_sweeps_native_instances() {
    let deck = Deck::new(
        "bias sweep
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0
Vd d 0 .2
Vg g 0 {bias}
.step param bias 0 1 .05
.op
.alter higher drain bias
Vd d 0 .4",
    );
    compile_mock_mos(&deck.0.join("mos.osdi"));
    for format in ["csv", "json"] {
        let run = |n| deck.run("op", &["--threads", n, "--format", format]);
        let serial = run("1");
        let parallel = run("20");
        assert_eq!(parallel.stderr, serial.stderr);
        assert_eq!(output(parallel), output(serial));
    }
}

#[test]
fn parallel_step_alter_matches_serial_tables_and_measurements() {
    let deck = Deck::new(
        "stepped filter
.step param r 1k 12k 1k
Vdrive in 0 DC 1 AC 2 90
Vsense in p 0
R1 p out {r}
R2 out 0 2k
C1 out 0 1n
.dc Vdrive 0 2 1
.ac lin 23 1k 23k
.noise v(out) Vdrive lin 23 1k 23k
.stb Vsense lin 23 1k 23k
.tf V(out) Vdrive
.meas dc bias find v(out) at=1
.meas ac amplitude find vm(out) at=1k
.alter second load
R2 out 0 500",
    );
    for (cmd, args) in [
        ("dc", &["--probe", "v(out)"][..]),
        ("ac", &["--probe", "v(out)"]),
        ("noise", &["--top-k", "2"]),
        ("stb", &[]),
        ("tf", &[]),
    ] {
        for format in ["csv", "json"] {
            let run = |n| deck.run(cmd, &[args, &["--format", format, "--threads", n]].concat());
            let serial = run("1");
            let parallel = run("20");
            assert_eq!(parallel.stderr, serial.stderr, "{cmd} {format}");
            assert_eq!(output(parallel), output(serial), "{cmd} {format}");
        }
    }
}

#[test]
fn parallel_sweep_commits_through_the_first_failing_point() {
    let deck = Deck::new(
        "missing output on the first alternate
.step param r 1 24 1
V1 in 0 1
R1 in out {r}
R2 out 0 1
.tf V(out) V1
.alter first failure
.tf I(missing_first) V1
.alter later failure
.tf I(missing_later) V1",
    );
    let serial = deck.run("tf", &["--threads", "1"]);
    let parallel = deck.run("tf", &["--threads", "20"]);
    assert!(!parallel.status.success() && !serial.status.success());
    assert!(parallel.stdout.is_empty() && serial.stdout.is_empty());
    assert_eq!(parallel.stderr, serial.stderr);
    let diagnostic = String::from_utf8(parallel.stderr).unwrap();
    assert!(diagnostic.contains(".tf current output requires an independent voltage source"));
    assert_eq!(diagnostic.matches("sweep ").count(), 25);
}

#[test]
fn accepted_grid_restart_at_tstop_writes_an_empty_run() {
    let d = Deck::new("restart at tstop\nV1 out 0 1\n.tran 1n 10n\n.end");
    output(d.run("sim", &["--save-state", "state"]));
    output(d.run(
        "sim",
        &[
            "--restart",
            "state",
            "--probe",
            "v(out)",
            "--wave-grid",
            "accepted",
            "--wave-out",
            "suffix.xwf2",
        ],
    ));
    let mut wave =
        zams_cli::xwf2::Reader::open(fs::File::open(d.0.join("suffix.xwf2")).unwrap()).unwrap();
    assert_eq!(wave.labels(), ["time_s", "v(out)"]);
    assert_eq!(wave.run_count(), 1);
    assert_eq!(wave.rows(), 0);
    assert_eq!(wave.run_rows(0).unwrap(), 0..0);
    assert_eq!(wave.time_window(0, 0., 1.).unwrap(), 0..0);
    assert_eq!(wave.min_max(1, 0..0).unwrap(), None);
    assert!(wave.run_rows(1).is_err());
}

#[test]
fn sky130_tt_reports_the_unbundled_cell_at_its_include_line() {
    let d = Deck::new("SKY130 TT\n.lib models/sky130.lib.spice tt\n.end");
    fs::create_dir(d.0.join("models")).unwrap();
    fs::create_dir_all(d.0.join("cells/nfet_01v8")).unwrap();
    // The first two includes and their line numbers are from the actual TT section.
    d.write(
        "models/sky130.lib.spice",
        include_str!("pdk/sky130.lib.spice"),
    );
    d.write(
        "cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice",
        "* bundled cell",
    );
    let run = d.run("dc", &["--probe", "v(in)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert_eq!(run.status.code(), Some(1), "{err}");
    assert!(run.stdout.is_empty());
    assert!(
        err.contains("sky130.lib.spice:21: cannot open include")
            && err.contains("nfet_01v8_lvt__tt.corner.spice")
            && err.contains("No such file"),
        "{err}"
    );
}

#[test]
fn pdk_includes_select_parameters_and_models_in_each_instance() {
    let d = Deck::new(
        "local PDK library
.include models/cells.lib
X1 a cell nx=1
X2 b cell nx=2
Vd1 p1 0 0.2
Vd2 p2 0 0.2
Xda p1 junction a=1
Xdb p2 junction a=3
.temp 27 37
.option tnom=27",
    );
    fs::create_dir(d.0.join("models")).unwrap();
    d.write(
        "models/cells.lib",
        ".subckt cell out nx=1
.include values.inc
Itest 0 out 1
R1 out 0 R = 'gain + 1' TC1={0.01} TC2=1m
.ends
.subckt junction pin a=1
.include diode.inc
D1 pin 0 local area={a}
.ends",
    );
    d.write(
        "models/values.inc",
        ".if (nx > 1 || nx == 0 && temper < 30)
.param gain=pow(nx, 3)
.else
.param gain={int(-2.9) + 4}
.endif
.if 0
.param gain={undefined}
.include missing.lib
.endif",
    );
    d.write(
        "models/diode.inc",
        ".model local d(is={1e-15 * (temper + 273) / 300})",
    );
    let probe = |probe| {
        let csv = output(d.run("dc", &["--probe", probe]));
        csv.lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let (v1, v2, i1, i2) = (
        probe("v(a)"),
        probe("v(b)"),
        probe("i(vd1)"),
        probe("i(vd2)"),
    );
    assert_eq!(v1.len(), 2);
    for (index, factor) in [1., 1.2].into_iter().enumerate() {
        close(v1[index], 3. * factor, 1e-10);
        close(v2[index], 9. * factor, 1e-10);
        // Only the junction current scales with area. Both shunts see 0.2 V.
        let shunt = 1e-12 * 0.2;
        close((i2[index] + shunt) / (i1[index] + shunt), 3., 1e-8);
    }
}

#[test]
fn named_capacitance_and_temperature_expressions_reach_the_solver() {
    let d = Deck::new(
        "capacitance
.param k={pow(2, int(2.8))}
V1 in 0 AC 1
R1 in out R=1
C1 out 0 C = {k / (2 * pi * temper)}
.option temp=40",
    );
    let csv = output(d.run(
        "ac",
        &["--source", "V1", "--start", "10", "--probe", "v(out)"],
    ));
    let row: Vec<f64> = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    close(row[1], 0.5, 1e-12);
    close(row[2], -0.5, 1e-12);
}

#[test]
fn conditional_params_refresh_guard_dependencies_and_preserve_instance_overrides() {
    let d = Deck::new(
        "guarded declarations
.subckt load p k=1
.param twice=2*k
.if twice==2
.param k=3
.endif
.if twice==6
.param r=pow(k,2)
.else
.param r=twice
.endif
R1 p 0 {r}
.ends
X1 a load
X2 b load k=5
I1 0 a pow(1, 2)
I2 0 b int(1.9)
Bdiff out 0 V=v(b)-v(a)",
    );
    assert_eq!(output(d.run("dc", &["--probe", "v(out)"])), "v(out)\n1\n");
}

#[test]
fn default_temper_and_hbt_expression_in_a_model_continuation() {
    let d = Deck::new(
        "HBT temperature law
V1 a 0 0.1
D1 a 0 scaled
.param scale=1
.model scaled d
+ is='2.08e-13 * ((temper+273)/300)**0.7 * scale'",
    );
    let csv = output(d.run("dc", &["--probe", "i(v1)"]));
    let current: f64 = csv.lines().nth(1).unwrap().parse().unwrap();
    let vt = 1.380649e-23 / 1.602176634e-19 * 300.15;
    close(
        current,
        -2.08e-13 * f64::exp_m1(0.1 / vt) - 1e-12 * 0.1,
        1e-17,
    );
}

#[test]
fn router_binds_loaded_descriptor_parameters_and_aliases() {
    let cli = Path::new(env!("CARGO_MANIFEST_DIR"));
    let deck = Deck::new("");
    for (descriptor, level, kind, polarity) in [
        ("bsim4_ecl", "54", "pmos", -1.),
        ("bsim4va", "54", "nmos", 1.),
        ("bsimbulk", "77", "nmos", 1.),
        ("vbic13_4t", "9", "pnp", -1.),
    ] {
        let library = format!("{descriptor}.osdi");
        let status = Command::new("cc")
            .args(["-shared", "-fPIC", "-O2", "-I"])
            .arg(cli.join("../zams-osdi/tests/osdi_mock"))
            .arg(format!("-DMODEL_NAME=\"{descriptor}\""))
            .arg(cli.join("tests/pdk/router_model.c"))
            .arg("-o")
            .arg(deck.0.join(&library))
            .status()
            .unwrap();
        assert!(status.success());
        let device = if kind == "pnp" {
            "Q1 d 0 0 0 bin.1"
        } else {
            "M1 d 0 0 0 bin.1"
        };
        let source = format!("routed {kind}\npre_osdi {library}\nVd d 0 1\n{device}\n.model bin.1 {kind}(level={level} version=1.2.3 binunit=1 vgs_max=3 vbe_max=88 lmin=2 lmax=4 wmin=1 wmax=4)");
        // The PDK can declare an unused family with a separate library.
        let source = format!("{source}\n.model unused nmos level=72");
        deck.write("test.sp", &source);
        let amps = |out: Output| output(out).lines().nth(1).unwrap().parse::<f64>().unwrap();
        let dc = || deck.run("dc", &["--probe", "i(vd)"]);
        if descriptor == "bsim4va" {
            for card in [
                &source,
                &format!(
                    "legacy\npre_osdi {library}\nVd d 0 1\nN1 d 0 0 0 dut\n.model dut bsim4va"
                ),
            ] {
                deck.write("test.sp", card);
                let out = dc();
                let error = String::from_utf8_lossy(&out.stderr);
                assert!(
                    !out.status.success()
                        && error.contains("legacy bsim4va")
                        && error.contains("bsim4_ecl.osdi"),
                    "{error}"
                );
            }
            continue;
        }
        close(amps(dc()), -(10. + polarity + 1. + 3. + 2.), 1e-10);
        deck.write(
            "test.sp",
            &source.replace("vgs_max=3", "vgs_max=3 soa_limit=5"),
        );
        close(amps(dc()), -(10. + polarity + 1. + 5. + 2.), 1e-10);
        if descriptor == "bsim4_ecl" {
            deck.write("test.sp", &source.replace("binunit=1", "binunit=2"));
            close(amps(dc()), -(10. + polarity + 2. + 3. + 2.), 1e-10);
            deck.write(
                "test.sp",
                &source.replace("binunit=1", "binunit=1 lintnoi=-1e-7"),
            );
            close(amps(dc()), -(10. + polarity + 1. + 3. + 2.), 1e-10);
            let commands: &[(&str, &[&str])] = &[
                ("dc", &["--probe", "i(vd)"]),
                ("op", &[]),
                ("gm-id", &["--instance", "m1"]),
                (
                    "mc",
                    &[
                        "--probe", "i(vd)", "--source", "Vd", "--mean", "1", "--sigma", ".1",
                        "--runs", "2",
                    ],
                ),
                ("sim", &["--probe", "i(vd)"]),
                ("ac", &["--probe", "i(vd)", "--source", "Vd"]),
                ("stb", &[]),
                ("tf", &[]),
                ("sens", &[]),
            ];
            let circuit = format!(
                "{source}
.dc Vd 1 2 1
.tran 1n 2n
.ac lin 1 1 1
.tf v(d) Vd
.sens v(d)
Rp p 0 1k
Rn n 0 2k
Cf p n 1u
Vprobe p n 0
.stb Vprobe dec 1 1 1g"
            );
            deck.write("test.sp", &circuit);
            let baseline: Vec<_> = commands
                .iter()
                .map(|(cmd, flags)| output(deck.run(cmd, flags)))
                .collect();
            deck.write(
                "test.sp",
                &circuit.replace("binunit=1", "binunit=1 lintnoi=-1e-7"),
            );
            for ((cmd, flags), expected) in commands.iter().zip(baseline) {
                assert_eq!(output(deck.run(cmd, flags)), expected, "{cmd}");
            }
            deck.write(
                "test.sp",
                &circuit.replace("binunit=1", "lintnoi_typo=-1e-7"),
            );
            let noise = deck.run("noise", &[]);
            assert!(
                !noise.status.success()
                    && String::from_utf8_lossy(&noise.stderr).contains("lintnoi_typo")
            );
            deck.write("map.json", r#"{"a2d":[{"port":"sense","node":"d"}]}"#);
            for (card, flags) in [
                ("", vec!["--noise-fmax", "1meg"]),
                (".trannoise fmax=1meg", vec![]),
            ] {
                deck.write(
                    "test.sp",
                    &format!(
                        "{}\n{card}",
                        circuit.replace("binunit=1", "binunit=1 lintnoi_typo=-1e-7")
                    ),
                );
                let out = deck.run("cosim", &[&["--connect", "map.json"][..], &flags].concat());
                assert!(
                    !out.status.success()
                        && String::from_utf8_lossy(&out.stderr).contains("lintnoi_typo"),
                    "{out:?}"
                );
            }
        }
        deck.write("test.sp", &source.replace("vbe_max", "typo_max"));
        let failure = dc();
        let err = String::from_utf8_lossy(&failure.stderr);
        assert!(
            !failure.status.success() && err.contains("test.sp:5") && err.contains("typo_max"),
            "{err}"
        );
        deck.write(
            "test.sp",
            &source.replace(&format!("pre_osdi {library}"), ""),
        );
        let failure = dc();
        let err = String::from_utf8_lossy(&failure.stderr);
        assert!(
            !failure.status.success()
                && err.contains("requires loaded OSDI descriptor")
                && err.contains(descriptor),
            "{err}"
        );
    }
}

#[test]
fn mc_resamples_deck_parameters_by_trial_and_replays_across_workers() {
    let deck = Deck::new("sampled supply\n.param die={agauss(2,1,1)}\nV1 out 0 {die}\nR1 out 0 1k");
    let run = |threads| {
        output(deck.run(
            "mc",
            &[
                "--probe",
                "v(out)",
                "--seed",
                "7",
                "--runs",
                "12",
                "--threads",
                threads,
            ],
        ))
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    let mut rows = serial.lines();
    assert_eq!(rows.next(), Some("run,v(out)"));
    let readings: Vec<_> = rows.map(|row| row.split_once(',').unwrap().1).collect();
    assert_eq!(readings.len(), 12);
    assert!(readings.windows(2).all(|p| p[0] != p[1]));
    let dc = output(deck.run("dc", &["--probe", "v(out)", "--param-seed", "7"]));
    assert_eq!(dc.lines().last().unwrap(), readings[0]);
}

#[test]
fn deferred_library_and_include_set_the_active_temperature() {
    let deck = Deck::new(
        "temperature from selected library
.step param hot list 0 1
R1 out 0 {temper} tc1=.1
I1 0 out 1
.if hot
.lib corners.lib hot
.else
.include cool.inc
.endif",
    );
    deck.write("corners.lib", ".lib hot\n.include hot.inc\n.endl hot");
    deck.write("hot.inc", ".options tnom=30 temp=40");
    deck.write("cool.inc", ".temp 20\n.option tnom=20");
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "hot,v(out)\n0,20\n1,80\n"
    );
}

#[test]
fn poly_coefficients_draw_independently_and_replay_by_seed() {
    let deck = Deck::new(
        "POLY draws
Vin in 0 -1
Eout out 0 POLY(1) in 0 {agauss(0,1,1)} {agauss(0,1,1)}",
    );
    // At -1 the output is P0 - P1, which vanishes if both draws share a key.
    let run = |seed| output(deck.run("dc", &["--probe", "v(out)", "--param-seed", seed]));
    let first = run("7");
    assert_ne!(first.lines().last().unwrap().parse::<f64>().unwrap(), 0.);
    assert_eq!(first, run("7"));
    assert_ne!(first, run("8"));
}

#[test]
fn pwl_ac_magnitude_and_phase_have_independent_repeatable_draws() {
    let deck =
        Deck::new("ac draws\nVwave out 0 PWL FILE=wave.txt AC {agauss(20,1,1)} {agauss(20,1,1)}");
    deck.write("wave.txt", "0 2\n1 3");
    let args = ["--probe", "v(out)", "--start", "1", "--param-seed", "73"];
    let ac = output(deck.run("ac", &args));
    assert_eq!(ac, output(deck.run("ac", &args)));
    let readings: Vec<f64> = ac
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let mag = readings[1].hypot(readings[2]);
    let phase = readings[2].atan2(readings[1]).to_degrees();
    assert!((mag - phase).abs() > 1e-10, "{ac}");
}

#[test]
fn mc_with_step_and_alter_replays_all_trials_under_one_thread_budget() {
    let deck = Deck::new("nested MC\n.step param gain list 1 2\n.param v={agauss(1,.1,1)}\nV1 out 0 {gain*v}\n.alter second\nV1 out 0 {2*gain*v}");
    let run = |threads| {
        deck.run(
            "mc",
            &["--probe", "v(out)", "--runs", "21", "--threads", threads],
        )
    };
    let serial = output(run("1"));
    assert_eq!(serial.lines().count(), 1 + 4 * 21);
    assert_eq!(serial, output(run("20")));
    assert!(String::from_utf8_lossy(&run("0").stderr).contains("--threads"));
}

#[test]
fn table_extraction_binds_sense_pins_and_preserves_parameters() {
    let d = Deck::new("");
    d.write("pins.spef", "*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 KOHM\n*C_UNIT 1 FF\n*D_NET b 0\n*CONN\n*P b I\n*I Eout:cn I\n*I Rload:p I\n*RES\n1 b Eout:cn 1\n2 Eout:cn Rload:p 1\n*END\n");
    for control in ["TABLE = { V(a, b) }", "TABLE 'V(a, b)'", "a b TABLE"] {
        let deck = format!(
            "table pins\n.param top=4\nVa a 0 4\nVb b 0 3\n\
             Eout out 0 {control} = ((0,0)({{top}},{{top + 2}})) INTERP = pChIp\nRload b 0 1k"
        );
        d.write("test.sp", &deck);
        let csv = output(d.run("dc", &["--probe", "v(out)", "--parasitics", "pins.spef"]));
        // The extracted return is at 2 V. The midpoint of this cubic is 3 V.
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 3., 1e-12);
    }
    for (law, expected) in [
        ("td = {2p + 1p} TABLE = { V(a, b) } = (0,0) (4,8)", 4.),
        ("TD=3p POLY(1) (a,b) 0 3", 6.),
        ("tD = 3p a b 4", 8.),
    ] {
        d.write(
            "test.sp",
            &format!("leading delay\nVa a 0 4\nVb b 0 3\nEout out 0 {law}\nRload b 0 1k"),
        );
        let csv = output(d.run("dc", &["--probe", "v(out)", "--parasitics", "pins.spef"]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            expected,
            1e-10,
        );
    }
    d.write(
        "test.sp",
        "table pins\nVa a 0 4\nVb b 0 3\nEout out 0 TABLE {2*v(a,b)} (0,0) (4,6)\nRload b 0 1k",
    );
    let run = d.run("dc", &["--probe", "v(out)", "--parasitics", "pins.spef"]);
    assert!(
        !run.status.success()
            && String::from_utf8_lossy(&run.stderr).contains("unknown extraction pin eout:cn")
    );
}

#[test]
fn extracted_transmission_line_binds_far_port_pins() {
    let d = Deck::new(
        "line pins\nV1 a 0 1\nT1 a 0 b ret z0=50 td=1n\nRload b ret 100\nVret ret 0 0\n.end",
    );
    d.write("line.dspf", "*|NET b 0\n*|I (tap_b T1 3 I 0 0 0)\nRwire b tap_b 100\n*|NET ret 0\n*|I (tap_ret T1 4 I 0 0 0)\nRreturn ret tap_ret 100\n");
    let csv = output(d.run("dc", &["--probe", "v(b)", "--parasitics", "line.dspf"]));
    close(csv.lines().nth(1).unwrap().parse().unwrap(), 1. / 3., 1e-10);
}

#[test]
fn xf_unit_drives_are_complex_differential_and_reproducible() {
    let spice = "XF\nVin in ref 0 AC 3 19\nIs out 0 0 AC 2 -31\nVref ref 0 1\nR1 in out 1k\nC1 out ref 1u\n.xf V(out, ref) lin 41 0 1000";
    let spectre = "simulator lang=spectre\nVin (in ref) vsource dc=0 mag=7\nIs (out 0) isource dc=0\nVref (ref 0) vsource dc=1\nR1 (in out) resistor r=1k\nC1 (out ref) capacitor c=1u\ntransfer (out ref) xf start=0 stop=1000 lin=40";
    let d = Deck::new(spice);
    let run = |threads, format| output(d.run("xf", &["--threads", threads, "--format", format]));
    for format in ["csv", "json"] {
        d.write("test.sp", spice);
        let expected = run("1", format);
        assert_eq!(expected, run("20", format));
        d.write(
            "test.sp",
            &spice
                .replace("AC 3 19", "AC 0")
                .replace("AC 2 -31", "AC 30 42"),
        );
        assert_eq!(expected, run("20", format));
        d.write("test.sp", spectre);
        assert_eq!(expected, run("1", format));
        assert_eq!(expected, run("20", format));
        if format == "csv" {
            let mut rows = expected.lines();
            assert_eq!(
                rows.next(),
                Some("frequency_hz,source,units,real,imag,magnitude,phase_deg")
            );
            for i in 0..=40 {
                let hz = f64::from(i) * 25.;
                let wrc = std::f64::consts::TAU * hz * 1e-3;
                for (name, unit, gain) in [
                    ("is", "V/A", -1000.),
                    ("vin", "V/V", 1.),
                    ("vref", "V/V", 0.),
                ] {
                    let row: Vec<_> = rows.next().unwrap().split(',').collect();
                    assert_eq!(
                        (row[1].trim_matches('"'), row[2].trim_matches('"')),
                        (name, unit)
                    );
                    let re = gain / (1. + wrc * wrc);
                    let im = -re * wrc;
                    close(row[0].parse().unwrap(), hz, 1e-10);
                    for (v, want) in row[3..6].iter().zip([re, im, re.hypot(im)]) {
                        close(v.parse().unwrap(), want, 1e-10);
                    }
                    if gain != 0. && i != 0 {
                        close(row[6].parse().unwrap(), im.atan2(re).to_degrees(), 1e-10);
                    }
                }
            }
            assert!(rows.next().is_none());
        }
    }
}

#[test]
fn extracted_ltra_binds_both_differential_ports() {
    let d = Deck::new("cable\nV1 a 0 1\nVref ret 0 0.2\nO1 (a 0 b ret) cable\n.model cable LTRA (r=10 l=250n c=100p len=1)\nRload b ret 100");
    d.write("cable.dspf", "*|NET a 0\n*|I (tap_a O1 1 I 0 0 0)\nR1 a tap_a 20\n*|NET b 0\n*|I (tap_b O1 3 I 0 0 0)\nR2 tap_b b 30\n*|NET ret 0\n*|I (tap_ret O1 4 I 0 0 0)\nR3 tap_ret ret 40\n");
    let csv = output(d.run("dc", &["--probe", "v(b)", "--parasitics", "cable.dspf"]));
    close(
        csv.lines().nth(1).unwrap().parse().unwrap(),
        0.2 + 100. / 200.,
        1e-10,
    );
}

#[test]
fn extracted_coupled_mtl_far_terminal_matches_explicit_wiring() {
    let deck = "coupled line
Vsrc s 0 AC 1
Rs s a 50
O1 (a 0 b 0 x 0 y 0) feed
R1 b 0 50
R2 x 0 50
R3 y 0 50
.model feed MTL(len=1 r11=10 r12=2 r22=14 l11=250n l12=40n l22=310n c11=110p c12=-8p c22=90p)
.ac lin 1 10meg 10meg";
    let d = Deck::new(deck);
    let probe = ["--probe", "v(x)"];
    let bare = output(d.run("ac", &probe));
    d.write(
        "taps.dspf",
        "*|NET x 0\n*|I (tap_x O1 5 I 0 0 0)\nR1 x tap_x 20\n",
    );
    let extracted = output(d.run("ac", &[probe, ["--parasitics", "taps.dspf"]].concat()));
    d.write(
        "test.sp",
        &(deck.replace("b 0 x 0", "b 0 tap_x 0") + "\nRtap x tap_x 20"),
    );
    assert_ne!(extracted, bare);
    assert_eq!(extracted, output(d.run("ac", &probe)));
}

#[test]
fn xf_uses_the_requested_ltra_fit_band() {
    let cable = "cable\nV1 a 0 DC 1 AC 1\nRsrc a near 50\nO1 near 0 far 0 line\n.model line LTRA (r=10 l=250n c=100p len=1)\nRload far 0 50";
    let d = Deck::new(&format!("{cable}\n.ac lin 1 600meg 600meg"));
    let ac = output(d.run("ac", &["--probe", "v(far)"]));
    let ac: Vec<_> = ac.lines().nth(1).unwrap().split(',').collect();
    // The XF override and the AC card both request the transfer at 600 MHz.
    d.write("test.sp", &format!("{cable}\n.xf v(far) lin 1 1meg 1meg"));
    let xf = output(d.run("xf", &["--start", "6e8"]));
    let xf: Vec<_> = xf.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(xf[0], ac[0]);
    for (unit_drive, transfer) in ac[1..3].iter().zip(&xf[3..5]) {
        close(
            unit_drive.parse().unwrap(),
            transfer.parse().unwrap(),
            1e-10,
        );
    }
}

#[test]
fn behavioral_resistor_noise_uses_bias_resistance_and_operating_temperature() {
    // A 0.5 mA bias gives the voltage-dependent R a 1 V drop. Its DC
    // resistance is 2 kΩ, but its small-signal resistance is 4 kΩ.
    for (value, resistance, differential) in [
        ("r='1k*(1+v(out,in))'", 2000., 4000.),
        ("r='1k*(1-1k*i(Vctrl))' tc1=0.01", 3600., 3600.),
        ("'1k*(1-1k*i(Vctrl))'", 3000., 3000.),
    ] {
        let d = Deck::new(&format!("noise\nVdrive in 0 dc 0 ac 1\nVctrl ctrl 0 2\nIctrl ctrl 0 2m\nIload 0 out 0.5m\nR1 out in {value}\n.temp 47\n.options tnom=27\n.noise v(out) Vdrive lin 1 1k 1k"));
        let expected = (4. * 1.380649e-23 * 320.15 / resistance) * differential * differential;
        for args in [&[][..], &["--top-k", "1"]] {
            let csv = output(d.run("noise", args));
            let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
            close(row[1].parse::<f64>().unwrap() / expected, 1., 1e-7);
        }
    }
}

#[test]
fn behavioral_resistor_converges_from_nonpositive_supply_guesses_silently() {
    for expr in ["1k*(v(ctrl)-1)", "500*v(ctrl)"] {
        let d = Deck::new(&format!(
            "gated resistor\nVctrl ctrl 0 2\nVdrive in 0 1\nR1 in out r='{expr}'\nRload out 0 1k"
        ));
        let run = d.run("dc", &["--probe", "v(out)"]);
        assert!(
            run.stderr.is_empty(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        close(
            output(run).lines().nth(1).unwrap().parse().unwrap(),
            0.5,
            1e-10,
        );
    }
}

#[test]
fn behavioral_resistor_rejects_late_negative_states() {
    for (cmd, source, analysis) in [
        ("dc", "1", ".dc Vctrl 1 -1 -2"),
        ("dc", "1", ".dc Vctrl 1 -1 -2 Vother 1 2 1"),
        ("sim", "pwl(0 1 1n -1)", ".tran 1n 2n"),
        ("hb", "sin(1 2 1k)", ".hb 1k 3"),
    ] {
        // Zero voltage across the resistor keeps the electrical solution exact
        // even when its independently driven resistance crosses zero.
        let d = Deck::new(&format!(
            "late invalid R\nVctrl ctrl 0 {source}\nVother out 0 1\nRbad out out r='1k*v(ctrl)'\n{analysis}"
        ));
        let run = d.run(cmd, &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success()
                && err.contains("rbad: behavioral resistance must be finite and positive"),
            "{cmd}: {err}"
        );
    }
}

#[test]
fn dc_failure_diagnoses_supply_control_after_a_valid_starting_guess() {
    let d = Deck::new(
        "cancelled load\nVctrl ctrl 0 2\nI1 0 out 1\nRbad out 0 r='1k*(1-v(ctrl))'\nRload out 0 1k",
    );
    let run = d.run("dc", &["--probe", "v(out)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && err.contains("at linearized DC bias")
            && err.contains("rbad: behavioral resistance must be finite and positive, got -1000"),
        "{err}"
    );
}

#[test]
fn dc_failure_includes_resistance_at_the_starting_guess() {
    let d = Deck::new(
        "singular\nVctrl ctrl 0 1\nI1 0 out 1\nRbad out 0 r='-1k+0*v(ctrl)'\nRload out 0 1k",
    );
    let run = d.run("dc", &["--probe", "v(out)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && err.contains("at DC starting guess")
            && err.contains("rbad: behavioral resistance must be finite and positive"),
        "{err}"
    );
}

#[test]
fn behavioral_resistors_reject_zero_and_negative_evaluated_resistance() {
    for expr in ["0*i(Vctrl)", "1-v(ctrl)"] {
        let d = Deck::new(&format!(
            "bad resistor\nVctrl ctrl 0 2\nVdrive in 0 1\nRbad out in r='{expr}'\nRload out 0 1k"
        ));
        let run = d.run("dc", &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success());
        assert!(
            err.contains("rbad: behavioral resistance must be finite and positive"),
            "{err}"
        );
    }
}

#[test]
fn diode_trailing_off_preserves_area_expression() {
    let deck = |instance: &str| {
        Deck::new(&format!(
            "diode area\n.param off=2\nV1 a 0 0.4\n.model dm d(is=1p)\nD1 a 0 dm {instance}"
        ))
    };
    let current = |instance| output(deck(instance).run("dc", &["--probe", "i(v1)"]));
    let expected = current("area=2");
    for instance in ["area=2 OFF", "area={1+1} off", "area= off", "area=0 + off"] {
        assert_eq!(current(instance), expected);
    }
}

#[test]
fn diode_off_preserves_surrounding_assignments() {
    let current = |instance| {
        let d = Deck::new(&format!(
            "diode geometry\nV1 a 0 0.4\n.model dm d(is=1p jsw=1u)\nD1 a 0 dm {instance}"
        ));
        output(d.run("dc", &["--probe", "i(v1)"]))
    };
    let expected = current("area=2 pj=10u");
    assert_ne!(expected, current("area=2"));
    assert_ne!(expected, current("pj=10u"));
    assert_eq!(current("area=2 off pj=10u"), expected);
}

#[test]
fn capacitor_model_applies_scaled_dimensions_and_preserves_zero_capacitance() {
    for (geometry, cap) in [
        ("l=3", 2. * 5. * 6. + 5. + 6.),
        ("l=3 w=5", 2. * 5. * 8. + 5. + 8.),
        ("l=3 m=0", 0.),
        ("l=0.5 w=1", 0.),
    ] {
        let d = Deck::new(&format!("geometry\n.model plate C(cj=2 cjsw=0.5 defw=8 short=1 narrow=2)\nV1 a 0 AC 1\nC1 a 0 plate {geometry}\n.options scale=2\n.ac lin 1 1 1"));
        let csv = output(d.run("ac", &["--probe", "i(v1)"]));
        let im: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(2)
            .unwrap()
            .parse()
            .unwrap();
        close(im, -std::f64::consts::TAU * cap, 1e-10);
    }
}

#[test]
fn capacitor_model_geometry_and_temperature_use_lexical_scope() {
    // The local definition shadows the root. Its parameters see the declaring
    // cell even when the child that uses it shadows density and temper varies.
    let d = Deck::new("geometry\n.model plate C(cj=2)\n.subckt cell p params: density=3\nX1 p leaf\n.model plate C(cj={density} cjsw=0.5 tc1=0.01 tnom=20)\n.subckt leaf p params: density=100\nC1 p 0 plate l=2 w=4 scale=3\n.ends\n.ends\n.subckt unused p\n.model broken C(cj={undefined})\nCbad p 0 broken\n.ends\nX1 a cell density=5\nVin a 0 AC 1\n.temp 30\n.options scale=2\n.ac lin 1 1 1");
    let csv = output(d.run("ac", &["--probe", "i(vin)"]));
    let im: f64 = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap()
        .parse()
        .unwrap();
    let cap = (5. * 4. * 8. + 4. + 8.) * 3. * 1.1;
    close(im, -std::f64::consts::TAU * cap, 1e-9);
}

#[test]
fn xf_reads_the_active_spectre_grid_and_all_terminated_ports() {
    let d = Deck::new("simulator lang=spectre\nsubckt meas (p n)\ngain (p n) xf values=[0 2 4]\nends meas\nsubckt unused (z)\nunselected (z 0) xf values=[1 3 5]\nends unused\na (in 0) port r=50 num=1\nb (out 0) port r=50 num=2\nlink (in out) resistor r=100\nsp1 sp freq=1k ports=[a]\nmeasure (out in) meas");
    let gains = output(d.run("xf", &[]));
    let expected: Vec<_> = [0, 2, 4]
        .into_iter()
        .flat_map(|hz| {
            [
                format!("{hz},\"a\",\"V/V\",-0.5,0,0.5,180"),
                format!("{hz},\"b\",\"V/V\",0.5,0,0.5,0"),
            ]
        })
        .collect();
    assert_eq!(gains.lines().skip(1).collect::<Vec<_>>(), expected);
    let reversed = output(d.run("xf", &["--start", "0", "--probe", "v(in,out)"]));
    assert_eq!(
        reversed.lines().skip(1).collect::<Vec<_>>(),
        [
            "0,\"a\",\"V/V\",0.5,0,0.5,0",
            "0,\"b\",\"V/V\",-0.5,0,0.5,180",
        ]
    );
}

#[test]
fn frequency_analyses_fit_the_same_five_ns_cable_on_the_actual_grid() {
    let line = "O1 near 0 far 0 wire\n.model wire LTRA (r=10 l=250n c=100p len=1)";
    let driven = format!(
        "* cable\n{line}\nV1 a 0 AC 1\nRsrc a near 50\nRload far 0 50\n.ac lin 1 1meg 1meg"
    );
    let d = Deck::new(&driven);
    let data = |command, args: &[&str]| {
        let table = output(d.run(command, args));
        let row = table.lines().find(|s| s.starts_with("600000000,")).unwrap();
        row.split(',').map(str::to_owned).collect::<Vec<_>>()
    };
    let xf = data("xf", &["--probe", "v(far)", "--start", "6e8"]);
    let number = |row: &[String], col: usize| row[col].parse::<f64>().unwrap();
    let (re, im) = (number(&xf, 3), number(&xf, 4));
    let ac = data("ac", &["--probe", "v(far)", "--start", "6e8"]);
    close(number(&ac, 1), re, 1e-9);
    close(number(&ac, 2), im, 1e-9);

    let range = ["--start", "1e6", "--stop", "6e8", "--points", "2"];
    let ac = data("ac", &[&range[..], &["--probe", "v(far)"]].concat());
    close(number(&ac, 1), re, 1e-9);
    close(number(&ac, 2), im, 1e-9);

    let sens = output(d.run("sens", &["--probe", "v(far)", "--start", "6e8"]));
    let derivative: Vec<_> = sens
        .lines()
        .find(|row| row.contains("\"v1.acmag\""))
        .unwrap()
        .split(',')
        .collect();
    close(derivative[3].parse().unwrap(), re, 1e-9);
    close(derivative[4].parse().unwrap(), im, 1e-9);

    // A 10 mS feedback current into the 50 ohm source termination
    // gives the loop half the gain of the voltage-driven reference.
    d.write("test.sp", &format!("* loop\n{line}\nRin near 0 50\nVprobe far p 0\nRload p 0 50\nGfeedback near 0 p 0 0.01\n.stb Vprobe lin 1 600meg 600meg"));
    let stb = data("stb", &[]);
    close(number(&stb, 1), 0.5 * re, 1e-9);
    close(number(&stb, 2), 0.5 * im, 1e-9);

    // Spectre's explicit last frequency lies outside the low-frequency AC card.
    // Compare the input-referred noise gain and both SP assembly paths to XF.
    let mixed = |circuit: &str, analysis: &str| {
        format!("simulator lang=spice\n{circuit}\nsimulator lang=spectre\n{analysis}")
    };
    d.write(
        "test.sp",
        &mixed(&driven, "n1 (far) noise iprobe=v1 values=[1M 600M]"),
    );
    for args in [&[][..], &["--top-k", "1"]] {
        let noise = data("noise", args);
        close(
            number(&noise, 1) / number(&noise, 2),
            re * re + im * im,
            1e-9,
        );
    }
    for noise in ["yes", "no"] {
        d.write(
            "test.sp",
            &mixed(
                line,
                &format!("p1 (near 0) port r=50\np2 (far 0) port r=50\ns1 sp donoise={noise} values=[600M 1M]"),
            ),
        );
        let sp = data("sp", &[]);
        close(number(&sp, 5), 2. * re, 1e-8);
        close(number(&sp, 6), 2. * im, 1e-8);
    }
}

#[test]
fn local_capacitor_model_shadows_outer_line_without_evaluating_unused_geometry() {
    let d = Deck::new("shadow\n.model wire LTRA (r=10 l=250n c=100p len=1)\n.subckt cell a b\nO1 a 0 b 0 wire\n.model wire C(cj={undefined})\n.ends\nX1 in out cell\nV1 in 0 1\nR1 out 0 50");
    let run = d.run("dc", &["--probe", "v(out)"]);
    assert!(!run.status.success());
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("requires an LTRA model"),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
}

#[test]
fn capacitor_geometry_rejects_individually_invalid_parameters_and_duplicate_names() {
    for (model, params, extra, diagnostic) in [
        ("cj=1", "l=-1 w=2 m=0", "", "l must"),
        ("cj=1", "w=0", "", "w must"),
        ("cj=1", "scale=0", "", "scale must"),
        ("cj=1", "m=-1", "", "m must"),
        ("cj=1 short=2", "l=1", "", "effective length"),
        ("cj=1 narrow=2", "w=1", "", "effective width"),
        ("cj=-1 cjsw=10", "l=1 w=1", "", "cj must"),
        ("cj=10 cjsw=-1", "l=1 w=1", "", "cjsw must"),
        ("cj=0 tnom=26 tc1=-1", "l=1", "", "temperature factor"),
        ("cj=1", "l=1", "c1 a 0 plate l=2", "duplicate capacitor"),
        ("cj=1", "l=1", "c1 a 0 1p", "duplicate capacitor"),
    ] {
        let d = Deck::new(&format!(
            "geometry\n.model plate C({model})\nV1 a 0 1\nC1 a 0 plate {params}\n{extra}"
        ));
        let run = d.run("dc", &["--probe", "v(a)"]);
        assert!(!run.status.success());
        assert!(
            String::from_utf8_lossy(&run.stderr).contains(diagnostic),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
    }
}

#[test]
fn spectre_bare_xf_and_noise_terminals_bind_and_xf_preserves_declared_ports() {
    let deck = "simulator lang=spectre\npa (a 0) port r=50\npb (b 0) port r=50\nlink (a b) resistor r=100\ns1 sp freq=1k ports=[pb]\ndrive (ref 0) vsource dc=0\nr (a ref) resistor r=200";
    let d = Deck::new(deck);
    for (cmd, options) in [("xf", ""), ("noise", "iprobe=drive")] {
        for nodes in ["a", "a ref"] {
            let run = |pins: &str| {
                d.write(
                    "test.sp",
                    &format!("{deck}\ntransfer {pins} {cmd} freq=1k {options}"),
                );
                output(d.run(cmd, &[]))
            };
            let bare = run(nodes);
            assert_eq!(bare, run(&format!("({nodes})")));
            if cmd == "xf" {
                assert!(
                    bare.find("\"pa\"").unwrap() < bare.find("\"pb\"").unwrap(),
                    "{bare}"
                );
            }
        }
    }
}

#[test]
fn voltage_dependent_resistance_uses_local_control_nodes_and_parameters() {
    let deck = Deck::new(
        "controlled resistance
.subckt cell in out control ref r0=1k
Rload (in out) r='r0*(1+v(control, ref))'
.ends
Vbias in 0 2
Vctrl c 0 1
Vref ref 0 0.5
X1 in out c ref cell r0=2k
R1 out 0 1k
.dc Vctrl 0.5 1.5 0.5",
    );
    let result = output(deck.run("dc", &["--probe", "v(out)"]));
    let rows: Vec<_> = result
        .lines()
        .skip(1)
        .map(|l| l.split_once(',').unwrap().1.parse::<f64>().unwrap())
        .collect();
    assert_eq!(rows.len(), 3);
    for (got, want) in rows.iter().zip([2. / 3., 0.5, 0.4]) {
        assert!((got - want).abs() < 1e-10);
    }
}

#[test]
fn bragg_limit_uses_the_harmonic_order_of_behavioral_sources() {
    let deck = Deck::new("");
    // The adaptive LTRA model resolves the second and fourth harmonics.
    // The sixteenth needs 640 sections (4 * 32 GHz * 5 ns), over its 512 limit.
    for (power, accepted) in [("^k", true), ("**(k+2)", true), ("**(k+14)", false)] {
        deck.write("test.sp", &format!("sine power\n.param k=2\nBdrive a 0 I=sin(2*pi*2G*time){power}\nRs a 0 50\nO1 a 0 b 0 wire\nRl b 0 50\n.model wire LTRA(len=1 r=10 l=250n c=100p)\n.tran 10p 50p"));
        let run = deck.run("sim", &["--probe", "v(b)"]);
        if accepted {
            output(run);
        } else {
            assert!(
                !run.status.success()
                    && String::from_utf8_lossy(&run.stderr)
                        .contains("source bandwidth 3.2e10 Hz within the section budget"),
                "{run:?}"
            );
        }
    }
}

#[test]
fn laplace_preserves_slashes_in_both_control_terminals() {
    for law in [
        "LAPLACE sense/2 ref/3",
        "LAPLACE sense/2,ref/3",
        "sense/2 ref/3 LAPLACE",
    ] {
        let deck = Deck::new(&format!(
            "hierarchical controls\nV1 sense/2 0 4\nV2 ref/3 0 1\nEf out 0 {law} ({{6 / 2}})/(2)"
        ));
        let csv = output(deck.run("dc", &["--probe", "v(out)"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 4.5, 1e-12);
    }
}

#[test]
fn xschem_control_matches_dot_cards_without_running_output_commands() {
    let body = "** sch_path: rc.sch
**.subckt rc
V1 in 0 PULSE(0 1 1n 1n 1n 5n 10n)
R1 in out 1k
C1 out 0 1p
**** begin user architecture code";
    let control = ".CONTROL
  save all
  set filetype=ascii
  set numdgt = 17
  set wr_singlescale
  TrAn 0.1n 8n
  write rc.raw
  let drop = v(in)-v(out)
  wrdata rc.dat drop
  plot v(out)
  print drop
  quit
.endc
**** end user architecture code
**.ends
.end";
    let dot = Deck::new(&format!("{body}\n.tran 0.1n 8n\n.end"));
    let schematic = Deck::new(&format!("{body}\n{control}"));
    for extra in [&[][..], &["--json-out", "-"][..]] {
        let run = |deck: &Deck, threads: &str| {
            output(deck.run(
                "sim",
                &[&["--threads", threads, "--probe", "v(out)"], extra].concat(),
            ))
        };
        let reference = run(&dot, "1");
        assert!(!reference.is_empty());
        assert_eq!(run(&dot, "20"), reference);
        for threads in ["1", "20"] {
            assert_eq!(run(&schematic, threads), reference);
        }
    }
    for path in ["rc.raw", "rc.dat"] {
        assert!(!schematic.0.join(path).exists());
    }
}

#[test]
fn control_rejects_state_changes_at_the_physical_line() {
    let deck = Deck::new("test\nV1 out 0 1\n.include controls.inc\n.end");
    for cmd in [
        "aLtEr V1=2",
        "altermod jd is=0",
        "alterparam a=1",
        "reset",
        "option reltol=1",
        "options temp=0",
        "set temp=37",
        "SET TEMP = 60",
        "set numdgt=17 temp=50",
        "while 1",
        "dowhile 1",
        "foreach a 1 2",
        "repeat 4",
        "if 1",
        "unknown_edit",
    ] {
        deck.write(
            "controls.inc",
            &format!(".control\n* comment\ntran 1p 2p\n  {cmd}\n.endc"),
        );
        let out = deck.run("sim", &["--probe", "v(out)"]);
        assert_eq!(out.status.code(), Some(1), "{cmd}");
        assert!(out.stdout.is_empty());
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            err.contains("controls.inc:4:")
                && err.contains(".control")
                && err.contains(&cmd.split_whitespace().next().unwrap().to_ascii_lowercase()),
            "{err}"
        );
    }
    let mixed = Deck::new("simulator lang=spectre\nsimulator lang=spice\nV1 out 0 1\n.control\ntran 1p 2p\nreset\n.endc");
    let out = mixed.run("sim", &["--probe", "v(out)"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(out.stdout.is_empty() && String::from_utf8_lossy(&out.stderr).contains("test.sp:6:"));
}

#[test]
fn port_gaussians_are_independent_and_replay_by_field() {
    // With a one amp sink the node voltage is DC - Z0.
    let make = |args: &str| format!("port draws\nP1 out 0 {args}\nI1 out 0 1");
    let draw = "{agauss(50,1,1)}";
    let deck = Deck::new(&make(&format!("Z0={draw} DC={draw}")));
    let run = |threads| {
        output(deck.run(
            "mc",
            &[
                "--probe",
                "v(out)",
                "--seed",
                "7",
                "--runs",
                "16",
                "--threads",
                threads,
            ],
        ))
    };
    let csv = run("1");
    assert_eq!(csv, run("4"));
    let voltages: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|row| row.split(',').next_back().unwrap().parse().unwrap())
        .collect();
    assert_eq!(voltages.len(), 16);
    assert!(voltages.iter().any(|v| v.abs() > 0.5), "{csv}");
    for args in [format!("dc={draw} r={draw}"), format!("1 {draw} {draw}")] {
        deck.write("test.sp", &make(&args));
        assert_eq!(csv, run("1"));
    }
}

#[test]
fn spice_mil_works_in_native_and_specialized_decks() {
    for expr in ["1MIL", "{dist}", "{max(dist, 1u)}"] {
        let deck = Deck::new(&format!("mil\n.param dist=1mil\nV1 out 0 {expr}"));
        let csv = output(deck.run("dc", &["--probe", "v(out)"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 25.4e-6, 1e-19);
    }
    let deck = Deck::new("simulator lang=spectre\nV1 (out 0) vsource dc=1mil");
    let bad = deck.run("dc", &["--probe", "v(out)"]);
    assert!(!bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("mil"));
}

#[test]
fn bound_parasitic_pins_share_literal_deck_nodes_across_reduction() {
    let deck = Deck::new("pins\nVdrive in 0 1\nRload in 0 1k");
    for (src, pin, canonical) in [
        ("pins.dspf", "Rload:1", "rload:1"),
        ("pins.dspf", "Rload.1", "rload%2e1"),
        ("pins.dspf", "tap%2e.1", "tap%252e%2e1"),
        ("pins.spef", "Rload.1", "rload%2e1"),
    ] {
        let text = if src.ends_with(".spef") {
            format!("*SPEF \"IEEE 1481-1998\"\n*DELIMITER .\n*R_UNIT 1 KOHM\n*D_NET in 0\n*CONN\n*P in I\n*I {pin} I\n*RES\n1 in {pin} 1\n*END\n")
        } else {
            format!(
                "*|NET in 0\n*|P (in I 0 0 0)\n*|I ({pin} Rload 1 I 0 0 0)\nRwire in {pin} 1k\n"
            )
        };
        deck.write(src, &text);
        let reduced = reduce_extraction(&deck, src, "out.dspf", "20");
        assert!(
            reduced.contains(&format!("*|I ({} rload 1 ", pin.to_ascii_lowercase())),
            "{reduced}"
        );
        for file in [src, "out.dspf"] {
            let read = |probe: &str| -> f64 {
                let csv = output(deck.run("dc", &["--probe", probe, "--parasitics", file]));
                csv.lines().nth(1).unwrap().parse().unwrap()
            };
            close(read("i(vdrive)"), -0.0005, 1e-12);
            close(read(&format!("v({pin})")), 0.5, 1e-12);
            close(read(&format!("v({canonical})")), 0.5, 1e-12);
        }
    }
    deck.write(
        "collision.dspf",
        "*|NET in 0\n*|I (Rload.1 Rload 1 I 0 0 0)\nRwire in Rload.1 1k\nRother Rload%2e1 0 1k",
    );
    let run = deck.run(
        "dc",
        &["--probe", "i(vdrive)", "--parasitics", "collision.dspf"],
    );
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("ambiguous extraction"));
}

#[test]
fn global_comments_do_not_capture_local_nodes_or_drop_continuations() {
    let deck = Deck::new("");
    for comment in ["$", ";"] {
        for specialized in [false, true] {
            let globals = format!(
                ".GLOBAL VDD {comment} bias supply\n+ spare aux {comment} bias\n+ rail$ref {comment} bias"
            );
            deck.write("rails.inc", &globals);
            let declaration = if specialized {
                ".if (1)\n.include rails.inc\n.else\n.global bias\n.endif"
            } else {
                &globals
            };
            deck.write(
                "test.sp",
                &format!(
                    "global nodes
Vdd vdd 0 3
Vbias bias 0 1
Vref rail$ref 0 4
Vaux aux 0 5
.subckt div out
R1 vdd bias 1k
R2 bias out 1k
R3 out 0 1k
R4 rail$ref copy 1k
R5 aux other 1k
.ends
X1 out div
{declaration}"
                ),
            );
            for (probe, expected) in [
                ("v(out)", 1.),
                ("v(x1.bias)", 2.),
                ("v(bias)", 1.),
                ("v(x1.copy)", 4.),
                ("v(x1.other)", 5.),
            ] {
                let csv = output(deck.run("dc", &["--probe", probe]));
                close(
                    csv.lines().nth(1).unwrap().parse().unwrap(),
                    expected,
                    1e-12,
                );
            }
        }
    }
}

#[test]
fn reduced_dspf_round_trips_dollar_names_and_pin_binding() {
    let deck = Deck::new("pins\nVdrive m$1 0 1\nR$load m$1 0 1k");
    deck.write("pins.spef", "*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET m$1 1\n*CONN\n*P m$1 I\n*I R$load:1 I\n*CAP\n1 m$1 1\n*RES\n1 m$1 R$load:1 1000\n*END\n");
    for (src, dest) in [("pins.spef", "once.dspf"), ("once.dspf", "twice.dspf")] {
        output(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&deck.0)
                .args(["rc", "--netlist", src, "--reduce", dest])
                .output()
                .unwrap(),
        );
        let reduced = fs::read_to_string(deck.0.join(dest)).unwrap();
        assert!(reduced.contains(r"+ m\$1 r\$load:1"), "{reduced}");
        assert!(reduced.contains(r"*|I (r\$load:1 r\$load 1"), "{reduced}");
        let csv = output(deck.run("dc", &["--probe", "i(vdrive)", "--parasitics", dest]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.0005, 1e-12);
    }
}

#[test]
fn specialized_calls_distinguish_instance_multiplicity_from_formal_m() {
    let deck = Deck::new(
        "replicated subcircuits
.param m=2
.subckt leaf p
.if (m == 2)
Rload p 0 {m*1k}
.else
Rload p 0 1k
.endif
.ends
.subckt wrapper p
Xinner p leaf m=3
.ends
.subckt formal p m=1
Rload p 0 {m*1k}
.ends
V1 out 0 1
Xouter out wrapper M={copies}
Xformal out formal m=4
.step param copies list 1 2
.op",
    );
    let csv = output(deck.run("dc", &["--probe", "i(v1)"]));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 2);
    for (row, copies) in rows.iter().zip([1., 2.]) {
        let current = row.rsplit(',').next().unwrap().parse().unwrap();
        close(current, -(3. * copies / 2000. + 1. / 4000.), 1e-12);
    }
}

#[test]
fn dcmatch_nested_bias_clamps_the_swept_draw_on_both_perturbations() {
    let deck = Deck::new(
        "swept source is fixed
.param level=agauss(4,1,1)
V1 x 0 {level}
V2 y 0 0
R1 x n 1k
R2 n y 1k
.dc V1 1 2 1 V2 3 4 1",
    );
    let csv = output(deck.run("dcmatch", &["--probe", "v(n)"]));
    assert_eq!(
        csv,
        "outer_value,inner_value,draw,nominal,variance,sigma,sensitivity,contribution
3,1,\"level.[0]\",2,0,0,0,0
3,2,\"level.[0]\",2.5,0,0,0,0
4,1,\"level.[0]\",2.5,0,0,0,0
4,2,\"level.[0]\",3,0,0,0,0
"
    );
}

#[test]
fn nested_m_scales_extracted_resistance_and_current_laws_once() {
    let deck = Deck::new(
        "parallel nonlinear loads
.subckt leaf p m=1
Rbeh p 0 r={m*1k*v(p)}
Bload p 0 i={v(p)*1m}
Gload p 0 p 0 1m
Rplain p 0 1k
.ends
.subckt unit p
Xleaf p leaf m=2
.ends
.subckt group p
Xunit p unit m=3
.ends
Vdrive out 0 1
Xgroup out group m={copies}
.step param copies list 1 2
.op",
    );
    let csv = output(deck.run("dc", &["--probe", "i(vdrive)"]));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 2);
    for (row, copies) in rows.iter().zip([1., 2.]) {
        let current = row.rsplit(',').next().unwrap().parse().unwrap();
        close(current, -3. * copies * 0.0035, 1e-12);
    }
}

#[test]
fn nested_m_uses_per_copy_branch_currents_in_controlled_sources() {
    let deck = Deck::new(
        "replicated current controls
.subckt cell p b f v h
Vsense p n 0
Rload n 0 1k
Bmirror 0 b I={1m+1k*I(Vsense)^2}
Fmirror 0 f Vsense 3
Bread v 0 V={1k*I(Vsense)}
Hread h 0 Vsense 2k
.ends
.subckt group p b f v h
Xcell p b f v h cell m=3
.ends
Vdrive p 0 1
Xgroup p b f v h group m=2
Rb b 0 1k
Rf f 0 1k
.op",
    );
    // Six copies each sense 1 mA, supply 2 and 3 mA, and read 1 and 2 V.
    for (probe, expected) in [
        ("i(vdrive)", -0.006),
        ("v(b)", 12.),
        ("v(f)", 18.),
        ("v(v)", 1.),
        ("v(h)", 2.),
    ] {
        let csv = output(deck.run("dc", &["--probe", probe]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            expected,
            1e-10,
        );
    }
}

#[test]
fn multiplied_file_and_laplace_currents_keep_their_waveform_and_gain() {
    for src in [
        "current laws
.subckt cell p
Ifile p 0 PWL FILE=wave.txt AC 1m
Gfilter p 0 LAPLACE p 0 2m / 1
.ends
Vdrive out 0 1 AC 1
Xdut out cell m=3",
        "simulator lang=spectre
subckt cell (p)
file (p 0) isource type=pwl file=\"wave.txt\" mag=1m
filter (p 0 p 0) svccs numer=[1] denom=[1] gain=2m
ends
Vdrive (out 0) vsource dc=1 mag=1
dut (out) cell m=3",
    ] {
        let deck = Deck::new(src);
        deck.write("wave.txt", "0 0.001\n1 0.002");
        let dc = output(deck.run("dc", &["--probe", "i(vdrive)"]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), -0.009, 1e-12);
        let ac = output(deck.run("ac", &["--probe", "i(vdrive)", "--start", "1"]));
        let real = ac.lines().nth(1).unwrap().split(',').nth(1).unwrap();
        close(real.parse().unwrap(), -0.009, 1e-12);
    }
}

#[test]
fn behavioral_comparisons_require_explicit_relational_grouping() {
    let deck = Deck::new(
        "comparison grouping
Vcmd cmd 0 1
Vsense sense 0 2
Beq eq 0 V=v(cmd)==v(sense)>0.5
Bne ne 0 V=v(cmd)!=v(sense)>0.5
Bgeq geq 0 V=v(cmd)==(v(sense)>0.5)
Bgne gne 0 V=v(cmd)!=(v(sense)>0.5)",
    );
    for (probe, expected) in [("v(eq)", 0.), ("v(ne)", 1.), ("v(geq)", 1.), ("v(gne)", 0.)] {
        let csv = output(deck.run("dc", &["--probe", probe]));
        assert_eq!(
            csv.lines().nth(1).unwrap().parse::<f64>().unwrap(),
            expected
        );
    }
}

fn reduce_extraction(deck: &Deck, src: &str, dest: &str, threads: &str) -> String {
    output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args([
                "rc",
                "--netlist",
                src,
                "--reduce",
                dest,
                "--threads",
                threads,
            ])
            .output()
            .unwrap(),
    );
    fs::read_to_string(deck.0.join(dest)).unwrap()
}

#[test]
fn reduction_preserves_named_formal_return_current() {
    let d = Deck::new("");
    let original = "*|GROUND_NET vSS
.subckt extracted in out
+ VsS ; positional return
*|NET VSS 0
*|P (vSs B 0 0 0)
*|I (VsS C1 2 B 0 0 0)
R1 in out 100
C1 out VSS 1p
.ends";
    let current = |extraction: &str| {
        d.write(
            "test.sp",
            &format!(
                "AC return
V1 in 0 AC 1
Vreturn ret 0 0
Xtest in out ret extracted
{extraction}
.end"
            ),
        );
        output(d.run(
            "ac",
            &["--source", "V1", "--start", "1e9", "--probe", "i(vreturn)"],
        ))
    };
    let expected = current(original);
    let magnitude = expected
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(3)
        .unwrap()
        .parse()
        .unwrap();
    close(
        magnitude,
        1. / 100_f64.hypot(1e3 / std::f64::consts::TAU),
        1e-14,
    );
    d.write("input.dspf", original);
    for (src, dest, threads) in [("input.dspf", "a.dspf", "1"), ("a.dspf", "b.dspf", "20")] {
        let reduced = reduce_extraction(&d, src, dest, threads);
        assert!(
            reduced.starts_with(".subckt extracted\n+ in out vss\n"),
            "{reduced}"
        );
        assert!(reduced.contains("*|GROUND_NET vss\n"));
        assert!(reduced.contains("*|I (vss c1 2 "));
        let cap = reduced.lines().find(|s| s.starts_with('C')).unwrap();
        assert!(
            cap.contains(" out vss ") || cap.contains(" vss out "),
            "{cap}"
        );
        assert_eq!(current(&reduced), expected);
    }

    // An explicit zero remains global even alongside the named return.
    let mixed = original.replace(".ends", "C2 in 0 1p\n.ends");
    d.write("mixed.dspf", &mixed);
    let reduced = reduce_extraction(&d, "mixed.dspf", "mixed-out.dspf", "20");
    assert!(reduced.contains(" in 0 ") || reduced.contains(" 0 in "));
    assert_eq!(current(&reduced), expected);
    let global = original.replace("+ VsS ; positional return", "");
    d.write("global.dspf", &global);
    let reduced = reduce_extraction(&d, "global.dspf", "global-out.dspf", "1");
    assert!(reduced.contains(" out 0 ") || reduced.contains(" 0 out "));
}

#[test]
fn lumped_spef_pins_share_the_owners_dc_and_ac_node() {
    let d = Deck::new("lumped\nV1 in 0 1\nRload in 0 1k");
    let check = |file: &str, capacitance: f64| {
        let args = ["--probe", "i(v1)", "--parasitics", file];
        let dc = output(d.run("dc", &args));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), -0.001, 1e-15);
        let ac = output(d.run(
            "ac",
            &[&args[..], &["--source", "V1", "--start", "1e9"]].concat(),
        ));
        let row: Vec<f64> = ac
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .map(|x| x.parse().unwrap())
            .collect();
        close(row[1], -0.001, 1e-15);
        close(row[2], -std::f64::consts::TAU * 1e9 * capacitance, 1e-15);
    };
    for (pin, node) in [
        ("", "in"),
        ("*I Rload:1 I", "in"),
        ("*I Rload:1 I", "Rload:1"),
    ] {
        d.write(
            "in.spef",
            &format!(
                "*SPEF \"IEEE 1481-1998\"
*C_UNIT 1 PF
*D_NET in 1
*CONN
*P in I
{pin}
*CAP
1 {node} 1
*END"
            ),
        );
        check("in.spef", 1e-12);
    }

    // The distributed net refers to the lumped pin before its definition.
    // Both 0.5 pF couplings are mirrored. The last capacitor shorts to itself.
    d.write(
        "test.sp",
        "mixed\nV1 in 0 1\nRload in 0 1k\nV2 aux 0 1\nRother aux 0 1k",
    );
    d.write(
        "mixed.spef",
        "*SPEF \"IEEE 1481-1998\"
*DELIMITER |
*R_UNIT 1 OHM
*C_UNIT 1 PF
*NAME_MAP
*1 IN
*2 Rload
*3 aux
*4 Rother
*D_NET *3 1
*CONN
*P *3 I
*I *4|1 I
*CAP
1 *3 *2|1 0.5
2 *3 *2|1 0.5
*RES
1 *3 *4|1 1000
*END
*D_NET *1 2
*CONN
*P *1 I
*I *2|1 I
*CAP
1 *2|1 1
2 *2|1 *3 0.5
3 *2|1 *3 0.5
4 *2|1 *1 9
*RES
*END",
    );
    for file in ["mixed.spef", "once.dspf", "twice.dspf"] {
        check(file, 2e-12);
        let dc = output(d.run("dc", &["--probe", "i(v2)", "--parasitics", file]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), -0.0005, 1e-15);
        if file != "twice.dspf" {
            let dest = if file == "mixed.spef" {
                "once.dspf"
            } else {
                "twice.dspf"
            };
            let reduced = reduce_extraction(&d, file, dest, "20");
            assert!(reduced.contains("*|I (in rload 1 "), "{reduced}");
            assert!(!reduced.contains("rload|1"));
            assert!(reduced.contains("*|I (rother|1 rother 1 "));
        }
    }
}

#[test]
fn nested_m_resistor_reads_per_copy_sense_current() {
    let cell = "parallel loads
.subckt cell p out
Vsense p n 0
Rload n 0 1k
Rbeh out 0 r={1k+1e9*i(Vsense)^2}
.ends
.subckt group p out
Xcell p out cell m=3
.ends
Vdrive p 0 1
Vtest out 0 2";
    let grouped = Deck::new(&format!("{cell}\nXgroup p out group m=2"));
    let explicit = Deck::new(&format!(
        "{cell}\n{}",
        (0..6)
            .map(|i| format!("X{i} p out cell\n"))
            .collect::<String>()
    ));
    for deck in [grouped, explicit] {
        let csv = output(deck.run("dc", &["--probe", "i(vtest)"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.006, 1e-12);
    }
}

#[test]
fn duplicate_elements_fail_before_native_or_separate_stamping() {
    for (src, name) in [
        ("native\nV1 n 0 1\nR1 n 0 1k\nr1 n 0 2k", "r1"),
        (
            "coupling\nV1 n 0 1\nR1 n a 1\nLp a 0 1m\nLs b 0 1m\nK12 Lp Ls .4\nK12 Lp Ls .4",
            "k12",
        ),
        (
            "conditional\nV1 n 0 1\nR1 n 0 1k\n.if 1\n.include more.inc\n.endif",
            "r1",
        ),
        ("source\nV1 n 0 DC 1 SIN(0 1 50)\nv1 n 0 1", "v1"),
        (
            "local\nV1 n 0 1\n.subckt cell p\nR1 p 0 1k\nR1 p 0 1k\n.ends\nX1 n cell",
            "r1",
        ),
    ] {
        let deck = Deck::new(src);
        deck.write("more.inc", "r1 n 0 3k");
        let run = deck.run("dc", &["--probe", "v(n)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty(), "{src}");
        assert!(
            err.contains(&format!("duplicate element {name}")) && err.contains("first defined at"),
            "{err}"
        );
    }
    let deck = Deck::new("distinct\nV1 n 0 1\n.subckt cell p\nR1 p 0 1k\n.ends\nX1 n cell\nX2 n cell\n.if 0\nR1 n 0 3k\n.else\nR1 n 0 2k\n.endif\n.alter swap\nR1 n 0 1k");
    let csv = output(deck.run("dc", &["--probe", "i(v1)"]));
    assert_eq!(csv, "alter,i(v1)\n0,-0.0025\n1,-0.003\n");

    let mixed = Deck::new("simulator lang=spectre\nV1 (n 0) vsource dc=1\nR1 n 0 resistor r=1k\nsimulator lang=spice\nr1 n 0 2k");
    let run = mixed.run("dc", &["--probe", "v(n)"]);
    assert!(!run.status.success() && run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("duplicate Spectre instance r1"));

    let direct = Deck::new("ledger\nV1 n 0 1\nR1 n 0 1k\nR1 n 0 1k\n.tran 1u 5u");
    let run = direct.run("ledger", &["--probe", "v(n)"]);
    assert!(!run.status.success() && run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("duplicate element r1"));
}

#[test]
fn unknown_options_fail_before_output_in_all_frontends() {
    for (src, key) in [
        ("plain\nV1 n 0 1\n.options rseries=10", "rseries"),
        ("specialized\nB1 n 0 v=1\n.OPTION temp=25 RelTolX=1u method=gear", "reltolx"),
        ("simulator lang=spectre\nV1 (n 0) vsource dc=1\nsimulator lang=spice\n.options reltol=1m unknownflag", "unknownflag"),
    ] {
        let run = Deck::new(src).run("dc", &["--probe", "v(n)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty(), "{src}");
        assert!(err.contains("unknown .options") && err.contains(key), "{err}");
    }
    let deck = Deck::new("selected\nV1 n 0 1\n.if 0\n.option bogus=2\n.endif\n.options TEMP=25 reltol=1e-5 abstol=1p vntol=1u method=trap");
    assert_eq!(output(deck.run("dc", &["--probe", "v(n)"])), "v(n)\n1\n");
}

#[test]
fn unknown_series_resistance_never_simulates_a_lossless_inductor() {
    let deck = Deck::new(
        "inductor\nV1 in 0 1\nR1 in out 10\nL1 out 0 1m\n.tran 1u 5u\n.options rseries=10",
    );
    for cmd in ["dc", "sim", "ledger"] {
        let run = deck.run(cmd, &["--probe", "v(out)"]);
        assert!(!run.status.success() && run.stdout.is_empty());
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            err.contains("unknown .options name rseries") && err.contains("resistor in series"),
            "{err}"
        );
    }
    let explicit = Deck::new("winding\nV1 in 0 1\nR1 in out 10\nRw out tap 10\nL1 tap 0 1m");
    assert_eq!(
        output(explicit.run("dc", &["--probe", "v(out)"])),
        "v(out)\n0.5\n"
    );
}

#[test]
fn model_names_are_unique_within_the_selected_lexical_scope() {
    let first = ".model DD d(is=1p)";
    let second = ".MODEL dd d(is=2p)";
    for declarations in [
        format!("{first}\n{second}"),
        format!(".subckt cell pin\n{first}\n{second}\n.ends\nX1 n cell"),
        format!("{first}\n.if 1\n{second}\n.endif"),
        format!("{first}\n.include more.inc"),
    ] {
        let d = Deck::new(&format!("duplicates\nV1 n 0 1\n{declarations}"));
        d.write("more.inc", second);
        let run = d.run("dc", &["--probe", "v(n)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(
            err.contains("duplicate .model dd") && err.contains("first defined at"),
            "{err}"
        );
    }
    let deck = Deck::new(&format!(
        "shadow\nV1 n 0 1\n{first}\n.subckt cell pin\n{second}\n.ends\nX1 n cell\nX2 n cell"
    ));
    assert_eq!(output(deck.run("dc", &["--probe", "v(n)"])), "v(n)\n1\n");
    let deck = Deck::new(&format!(
        "selection\nV1 n 0 1\n.if 1\n{first}\n.else\n{second}\n.endif\n.alter replace\n{second}"
    ));
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(n)"])),
        "alter,v(n)\n0,1\n1,1\n"
    );
}

#[test]
fn combined_sources_preserve_dc_ac_and_transient_components() {
    for (volts, amps) in [
        ("SIN(0 1 1k) DC 2 AC 3", "PULSE(0 3 1u 1u 1u 1m 3m) DC 4"),
        ("AC 3 SIN(0 1 1k) DC 2", "DC 4 PULSE(0 3 1u 1u 1u 1m 3m)"),
        ("DC 2 AC 3 SIN(0 1 1k)", "4 PULSE(0 3 1u 1u 1u 1m 3m)"),
        ("2 SIN(0 1 1k) AC 3", "DC 4 PULSE(0 3 1u 1u 1u 1m 3m)"),
        (
            "DC {bias} SIN(0 1 1k) AC 3",
            "{bias*2} pulse (0 3 1u 1u 1u 1m 3m)",
        ),
    ] {
        let make = |v: &str, i: &str| {
            Deck::new(&format!("sources\n.param bias=2\nV1 in 0 {v}\nI1 0 out {i}\nR1 out 0 1\n.tran 100u 1m\n.ac lin 1 10 10"))
        };
        let deck = make(volts, amps);
        for (probe, value) in [("v(in)", 2), ("v(out)", 4)] {
            assert_eq!(
                output(deck.run("dc", &["--probe", probe])),
                format!("{probe}\n{value}\n")
            );
        }
        let ac = output(deck.run("ac", &["--probe", "v(in)"]));
        assert!(ac.ends_with("10,3,0,3,0\n"), "{ac}");
        let reference = make("SIN(0 1 1k) AC 3", "PULSE(0 3 1u 1u 1u 1m 3m)");
        let args = ["--probe", "v(in),v(out)"];
        assert_eq!(
            output(deck.run("sim", &args)),
            output(reference.run("sim", &args))
        );
    }
}

#[test]
fn source_steps_rebind_every_point_without_stepping_same_named_parameters_or_locals() {
    for extra in ["", ".if 1\nR1 out 0 1k\n.endif"] {
        let d = Deck::new(&format!(
            "sources\nV2 out 0 DC 1 AC 4\n.step V2 list 1 2 1 -3\n{extra}\n.ac lin 1 10 10"
        ));
        assert_eq!(
            output(d.run("dc", &["--probe", "v(out)"])),
            "v2,v(out)\n1,1\n2,2\n1,1\n-3,-3\n"
        );
        let ac = output(d.run("ac", &["--probe", "v(out)"]));
        assert_eq!(
            ac.lines().filter(|s| s.ends_with(",10,4,0,4,0")).count(),
            4,
            "{ac}"
        );
    }
    let d = Deck::new(
        "local\n.subckt cell n\nV2 n 0 5\n.ends\nX1 out cell\nV2 other 0 0\n.step v2 list 1 2",
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "v2,v(out)\n1,5\n2,5\n"
    );
    let d = Deck::new(
        "param\nV2 n 0 9\nI1 0 out 1\nR1 out 0 2\n.step param V2 list 1 2\n.step lin I1 2 1 -1",
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(n)"])),
        "v2,i1,v(n)\n1,2,9\n1,1,9\n2,2,9\n2,1,9\n"
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "v2,i1,v(out)\n1,2,4\n1,1,2\n2,2,4\n2,1,2\n"
    );
}

#[test]
fn find_when_interpolates_the_requested_probe_at_the_selected_crossing() {
    let d = Deck::new(
        "find\nV1 trig 0 PWL(0 0 1m 2 2m 0 3m 2)\nV2 out 0 PWL(0 0 3m 12)
.tran 0.4m 3m
.meas tran first FIND v(out) WHEN v(trig)=1 rise=1
.measure tran falling find v(out) when v(trig) = 1 fall=last
.meas tran last find v(out,trig) when v(trig)=1 cross=last
.meas tran delayed find v(out) when v(trig)=1 td=1m",
    );
    let run = d.run("sim", &["--probe", "v(out)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    output(run);
    for (name, expected) in [
        ("first", 2.),
        ("falling", 6.),
        ("last", 9.),
        ("delayed", 6.),
    ] {
        let val = log
            .lines()
            .find_map(|l| l.strip_prefix(&format!("{name} = ")))
            .unwrap();
        close(val.parse().unwrap(), expected, 1e-10);
    }
    let d = Deck::new("divider\nV1 in 0 0\nR1 in out 1\nR2 out 0 1\n.dc V1 0 4 1\n.meas dc result FIND v(out) WHEN v(in)=1.25");
    let run = d.run("dc", &["--probe", "v(out)"]);
    assert!(String::from_utf8_lossy(&run.stderr).contains("result = 6.25000000000000000e-1"));
    output(run);
}

#[test]
fn inductor_ic_and_delayed_transient_measurements_replay_across_workers() {
    let deck = Deck::new(
        "delayed output
.param seed=2m
V1 in 0 PWL(0 0 1n 1 5n 1)
R1 in out 1k
L1 out 0 1u IC={-seed}
.tran .25n 5n 2n
.meas tran low MIN v(in)
.meas tran mean AVG v(in)
.meas tran early MIN v(in) FROM=0",
    );
    let run = |threads| {
        let result = deck.run("sim", &["--probe", "i(l1)", "--threads", threads]);
        let log = String::from_utf8_lossy(&result.stderr);
        let values = ["low", "mean", "early"].map(|name| {
            let prefix = format!("{name} = ");
            log.lines()
                .find_map(|line| line.strip_prefix(&prefix))
                .unwrap_or_else(|| panic!("{log}"))
                .parse::<f64>()
                .unwrap()
        });
        (output(result), values.map(f64::to_bits))
    };
    let serial = run("1");
    assert_eq!(serial, run("20"));
    assert_eq!(serial.1.map(f64::from_bits), [1., 1., 0.]);
}

#[test]
fn transient_measurements_default_to_the_output_start() {
    let d = Deck::new(
        "ramp
V1 in 0 PWL(0 0 10n 10)
R1 in 0 1k
.meas tran low min v(in)
.meas tran mean avg v(in) to=9n
.meas tran early min v(in) from=0
.meas tran full avg v(in) from=0
.meas tran power avg p(in,v1)
.tran 2n 10n 3n
.end",
    );
    let run = d.run("sim", &["--probe", "v(in)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    for (key, expected) in [
        ("low", 3.),
        ("mean", 6.),
        ("early", 0.),
        ("full", 5.),
        ("power", (1000. - 27.) / 21_000.),
    ] {
        let prefix = format!("{key} = ");
        let value = log
            .lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap();
        close(value.parse().unwrap(), expected, 1e-10);
    }
}

#[test]
fn dc_data_measures_each_operating_point_independently() {
    let deck = Deck::new(
        "bias points
.data corners bias
2
1
1
.enddata
V1 in 0 {bias}
R1 in 0 1k
.dc data=corners
.meas dc peak max v(in)
.meas dc bias_at_zero find v(in) at=0
.end",
    );
    let run = deck.run("dc", &["--probe", "v(in)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    assert_eq!(run.stdout, b"corners,bias,v(in)\n0,2,2\n1,1,1\n2,1,1\n");
    for name in ["peak", "bias_at_zero"] {
        let values: Vec<f64> = log
            .lines()
            .filter_map(|s| s.strip_prefix(&format!("{name} = ")))
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(values, [2., 1., 1.], "{log}");
    }
}

#[test]
fn dc_device_table_reports_the_same_measurements_and_failures_as_probe_mode() {
    let deck = Deck::new("");
    compile_mock_mos(&deck.0.join("mos.osdi"));
    let circuit = "bias sweep
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0
Vd d 0 0.2
Vg g 0 0";
    for sweep in [".dc Vg 0 1 0.5", ".dc Vg 0 1 0.5 Vd 0.2 0.4 0.2"] {
        deck.write(
            "test.sp",
            &format!(
                "{circuit}\n{sweep}
.meas dc gate when v(g)=0.75 rise=1
.meas dc id_on find i(Vd) at=1"
            ),
        );
        let probe = deck.run("dc", &["--probe", "v(g)"]);
        let table = deck.run("dc", &[]);
        let log = String::from_utf8_lossy(&table.stderr);
        assert!(
            log.contains("gate = 7.50000000000000000e-1") && log.contains("id_on = "),
            "{log}"
        );
        assert_eq!(table.stderr, probe.stderr);
        output(probe);
        assert!(output(table).contains("instance,gm_S"));
    }
    let data = circuit.replace("Vg g 0 0", "Vg g 0 {bias}");
    deck.write(
        "test.sp",
        &format!(
            "{data}
.data corners bias
0
1
.enddata
.dc data=corners
.meas dc peak max v(g)"
        ),
    );
    let table = deck.run("dc", &[]);
    let log = String::from_utf8_lossy(&table.stderr);
    assert!(
        log.contains("peak = 0.00000000000000000e0")
            && log.contains("peak = 1.00000000000000000e0"),
        "{log}"
    );
    output(table);

    deck.write(
        "test.sp",
        &format!("{circuit}\n.dc Vg 0 1 0.5\n.meas dc missing when v(g)=1.5"),
    );
    let failed = deck.run("dc", &[]);
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("measurement missing did not resolve"));
}

#[test]
fn ac_db_crossings_from_zero_magnitude_match_linear_magnitude() {
    let deck = Deck::new(
        "high pass
Vin in 0 dc 0 ac 1
C1 in out 1u
R1 out 0 1k
.ac lin 101 0 100
.meas ac f60 when vdb(out)=-60 rise=1
.meas ac f80 when vdb(out)=-80 rise=1
.meas ac mag60 when vm(out)=1m rise=1
.meas ac bandwidth trig vdb(out) val=-80 rise=1 targ vdb(out) val=-60 rise=1
.meas ac amps when idb(vin)=-120 rise=1
.meas ac magnitude find vm(out) when vdb(out)=-60
.meas ac decibels find vdb(out) when vm(out)=1m
.end",
    );
    let run = deck.run("ac", &["--probe", "v(out)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    let measured = |name: &str| -> f64 {
        log.lines()
            .find_map(|line| line.strip_prefix(&format!("{name} = ")))
            .unwrap()
            .parse()
            .unwrap()
    };
    let wc = std::f64::consts::TAU * 1e-3;
    let f60 = 1e-3 * wc.hypot(1.) / wc;
    for (name, expected) in [
        ("f60", f60),
        ("f80", f60 / 10.),
        ("mag60", f60),
        ("bandwidth", 0.9 * f60),
        ("amps", f60),
        ("magnitude", 1e-3),
        ("decibels", -60.),
    ] {
        close(measured(name), expected, 1e-12);
    }
}

#[test]
fn mos_only_nodes_work_as_load_and_replay_boundaries() {
    let inverter = "simulator lang=spectre
global 0
model nch mos1 type=n vto=0.5 kp=200u
model pch mos1 type=p vto=-0.5 kp=100u
vdd (vdd 0) vsource dc=1.8
mp (out pin vdd vdd) pch w=2u l=1u
mn (out pin 0 0) nch w=1u l=1u
tr tran stop=1n";
    let deck = Deck::new(inverter);
    let pins = [
        "--inputs",
        "pin",
        "--rail",
        "vdd",
        "--output",
        "out",
        "--threshold",
        "0.9",
    ];
    for (node, reason) in [
        ("missing", "unknown or ground boundary node"),
        ("gnd", "unknown or ground boundary node"),
        ("PIN", "duplicate boundary or rail node"),
    ] {
        let mut args = pins;
        args[5] = node;
        let rejected = deck.run("rerun", &[&args[..], &["base.sv", "base.sv"]].concat());
        let log = String::from_utf8_lossy(&rejected.stderr);
        assert!(!rejected.status.success() && log.contains(reason), "{log}");
    }
    deck.write(
        "base.sv",
        "`timescale 1ps/1ps
module top;
  ams_pins pins();
  logic cmp;
  initial begin
    pins.exchange(1'b0, cmp);
    #100 pins.exchange(1'b0, cmp);
    $display(\"cmp=%b\", cmp);
  end
endmodule",
    );
    let rerun = deck.run("rerun", &[&pins[..], &["base.sv", "base.sv"]].concat());
    assert!(output(rerun).contains("cmp=1"));
    deck.write(
        "check.sv",
        "`timescale 1ps/1ps
module top;
  ams_pins pins();
  logic cmp, por;
  initial begin
    pins.exchange(1'b0, cmp);
    #100 pins.sample(1'b0, 1, por);
    pins.result({cmp,por});
  end
endmodule",
    );
    let check = deck.run(
        "forall",
        &[
            &pins[..],
            &[
                "--sv",
                "check.sv",
                "--bits",
                "0",
                "--por",
                "OUT",
                "--por-window",
                "0.8,1",
            ],
        ]
        .concat(),
    );
    assert!(output(check).contains(",3,0"));
    // Tie the gate low for the standalone load sweep.
    deck.write(
        "test.sp",
        &format!("{inverter}\nvin (pin 0) vsource dc=0\n"),
    );
    let load = deck.run(
        "multiverse",
        &[
            "--load-node",
            "out",
            "--vdiff",
            "out,0",
            "--fork",
            "2e-10",
            "--strobe",
            "8e-10",
            "--phase-step",
            "1e-10",
            "--rise",
            "1e-10",
            "--max-load",
            "1e-3",
            "--loads",
            "2",
            "--phases",
            "1",
        ],
    );
    let volts: Vec<f64> = output(load)
        .lines()
        .skip(1)
        .map(|row| row.split(',').nth(3).unwrap().parse().unwrap())
        .collect();
    assert_eq!(volts.len(), 2);
    assert!(volts.iter().all(|&v| v > 0. && v < 1.8), "{volts:?}");
}

#[test]
fn dc_secant_keeps_the_continuous_behavioral_branch() {
    let d = Deck::new("feedback\nVin in 0 0\nR1 out 0 1\nB1 0 out I=min(1,1.25*v(in))+max(0,2*v(out)-3)\n.dc Vin 0 2 1");
    for threads in ["1", "20"] {
        assert_eq!(
            output(d.run("dc", &["--probe", "v(out)", "--threads", threads])),
            "source_value,v(out)\n0,0\n1,1\n2,1\n"
        );
    }
}

#[test]
fn dc_secant_propagates_native_fatal_evaluation() {
    let d = Deck::new("fatal prediction\npre_osdi fixture.osdi\n.model load resistor\nNload in 0 load\nVin in 0 0\n.dc Vin 0 2 1");
    let mock = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    // Only the damped prediction visits 1.99 V. A retry from 1 V would
    // reach the exact 2 V solution without triggering the fatal return.
    assert!(Command::new("cc")
        .current_dir(&d.0)
        .args(["-shared", "-fPIC", "-O2", "-DDC_PREDICTION_PROBE"])
        .arg(mock.join("mock_resistor.c"))
        .args(["-lm", "-o", "fixture.osdi"])
        .status()
        .unwrap()
        .success());
    for threads in ["1", "20"] {
        let run = d.run("dc", &["--probe", "v(in)", "--threads", threads]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
        assert!(
            err.contains("DC solve at vin=2") && err.contains("EvalFailed"),
            "{err}"
        );
    }
    // A singular prediction may retry, but only with the original instance.
    d.write("test.sp","retry\npre_osdi fixture.osdi\n.model load resistor resistance=1\nNload in 0 load\nI1 0 in 0\n.dc I1 0 2 1");
    for threads in ["1", "20"] {
        assert_eq!(
            output(d.run("dc", &["--probe", "v(in)", "--threads", threads])),
            "source_value,v(in)\n0,0\n1,1\n2,2\n"
        );
    }
}

#[test]
fn combined_source_dc_mode_for_sens_mc_and_why() {
    let make = |source: &str| {
        Deck::new(&format!(
            "bias\nV1 in 0 {source}\nV2 aux 0 0\nR1 in out 1\nR2 out 0 1\n.sens v(out)"
        ))
    };
    let combined = make("DC 2 AC 3 SIN(0 1 1k)");
    let bias = make("2");
    let sens = output(combined.run("sens", &[]));
    assert_eq!(sens, output(bias.run("sens", &[])));
    let args = [
        "--source", "V2", "--mean", "0", "--sigma", "0", "--runs", "1", "--probe", "v(in)",
    ];
    assert_eq!(
        output(combined.run("mc", &args)),
        "run,source_value,v(in)\n0,0,2\n"
    );
    let d = Deck::new("conflict\nV1 in 0 DC 2 AC 3 SIN(0 1 1k)\nV2 in 0 0");
    let args = ["--analysis", "dc"];
    let conflict = output(d.run("why", &args));
    d.write("test.sp", "conflict\nV1 in 0 2\nV2 in 0 0");
    assert_eq!(conflict, output(d.run("why", &args)));
}

#[test]
fn source_steps_preserve_current_multiplier() {
    let d = Deck::new("multiplier\nI1 0 out 9 m=3\nR1 out 0 1\n.step I1 list 1 2");
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "i1,v(out)\n1,3\n2,6\n"
    );
}

#[test]
fn sensitivity_includes_file_phasors_and_current_controlled_switches() {
    for formulation in ["branch", "conductance"] {
        for (control, r, active) in [(1, 4., "w1.ron"), (0, 12., "w1.roff")] {
            let deck = Deck::new(&format!(
                "file driven divider
.options switch={formulation}
V1 p 0 PWL FILE=wave.txt AC 2 450
I1 0 out PWL FILE=zero.txt AC 0 -90
I2 0 out PWL FILE=zero.txt
R1 p out 4
W1 out 0 Vs contact
Vs ctrl 0 0
Ic 0 ctrl {control}
.model contact CSW(ron=4 roff=12 it=.5)"
            ));
            deck.write("wave.txt", "0 2\n1 3");
            deck.write("zero.txt", "0 0\n1 0");
            let ac = output(deck.run("sens", &["--probe", "v(out)", "--start", "1000"]));
            let dc = output(deck.run("sens", &["--probe", "v(out)"]));
            assert!(!ac.contains("\"i2.") && !ac.contains("\"v1.dc\""));
            assert!(!dc.contains(".ac") && !dc.contains("\"v1.dc\""));
            let row = |csv: &str, label: &str| -> Vec<f64> {
                let key = format!("\"{label}\",");
                let values: Vec<_> = csv.lines().filter_map(|l| l.split_once(&key)).collect();
                assert_eq!(values.len(), 1, "{csv}");
                values[0].1.split(',').map(|v| v.parse().unwrap()).collect()
            };
            let gain = r / (4. + r);
            for (label, value, re, im) in [
                ("v1.acmag", 2., 0., gain),
                ("v1.acphase", 450., -2f64.to_radians() * gain, 0.),
                ("i1.acmag", 0., 0., -4. * gain),
                ("i1.acphase", -90., 0., 0.),
            ] {
                let a = row(&ac, label);
                assert_eq!(a[0], value);
                close(a[1], re, 1e-14);
                close(a[2], im, 1e-14);
            }
            for (name, nominal) in [("w1.ron", 4.), ("w1.roff", 12.)] {
                let d = if name == active {
                    8. / (4. + r).powi(2)
                } else {
                    0.
                };
                let a = row(&ac, name);
                assert_eq!(a[0], nominal);
                close(a[1], 0., 1e-14);
                close(a[2], d, 1e-14);
                close(row(&dc, name)[1], d, 1e-14);
            }
        }
    }
}

#[test]
fn spectre_file_sensitivity_keeps_declared_phase_at_zero_magnitude() {
    let deck = Deck::new(
        r#"simulator lang=spectre
drive (p 0) vsource type=pwl file="wave.txt" mag=0 phase=450
load (p 0) resistor r=4"#,
    );
    deck.write("wave.txt", "0 2\n1 3");
    let csv = output(deck.run("sens", &["--probe", "i(drive)", "--start", "1000"]));
    let row = csv
        .lines()
        .find(|line| line.contains("\"drive.acmag\",0,"))
        .unwrap();
    close(
        row.rsplit(',').next().unwrap().parse().unwrap(),
        -0.25,
        1e-14,
    );
    assert!(csv.contains("\"drive.acphase\",450,"));
}

#[test]
fn print_grid_preserves_behavioral_voltage_clamps() {
    let deck = Deck::new(
        "clamp\nB1 out 0 V=min(1,time/100n)\nB2 0 rev V=max(-1,-time/100n)\n\
        R1 out 0 1k\nR2 rev 0 1k\n.tran 3n 200n 0 40n\n.end",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out),v(rev)"]));
    assert_eq!(csv.lines().count(), 68);
    for row in csv.lines().skip(1) {
        let mut fields = row.split(',').map(|s| s.parse::<f64>().unwrap());
        let expected = (fields.next().unwrap() / 100e-9).min(1.);
        for value in fields {
            close(value, expected, 1e-13);
        }
    }
}

#[test]
fn mc_step_list_uses_each_trials_parameter_draw() {
    let deck = Deck::new(
        "random sweep\n.param base=agauss(1,0.1,1)\n\
        .step param supply list {base} {base+0.25}\nV1 out 0 {supply}\nV2 ref 0 {base}\nR1 out 0 1k\n.end",
    );
    let run = |threads, scalar| {
        let mut args = vec![
            "--runs",
            "4",
            "--seed",
            "27",
            "--threads",
            threads,
            "--probe",
            if scalar { "v(ref),v(out)" } else { "v(out)" },
        ];
        if scalar {
            args.extend(["--analysis", "dc"]);
        }
        output(deck.run("mc", &args))
    };
    for scalar in [false, true] {
        let csv = run("1", scalar);
        assert_eq!(csv, run("4", scalar));
        let mut draws = vec![];
        for (i, row) in csv.lines().skip(1).enumerate() {
            let fields: Vec<_> = row.split(',').collect();
            let supply = fields[0].parse::<f64>().unwrap();
            assert_eq!(fields[1], (i % 4).to_string());
            close(fields.last().unwrap().parse().unwrap(), supply, 1e-12);
            if scalar {
                assert_eq!(fields[2], "ok");
                let base = fields[3].parse::<f64>().unwrap();
                close(supply, base + (i / 4) as f64 * 0.25, 1e-12);
            }
            if i < 4 {
                draws.push(supply);
            } else {
                close(supply, draws[i - 4] + 0.25, 1e-12);
            }
        }
        assert_eq!(csv.lines().count(), 9);
        assert!(draws.windows(2).all(|pair| pair[0] != pair[1]));
    }
}

#[test]
fn delayed_carrier_print_samples_never_interpolate_across_td() {
    for td in [0.25, 0.250001] {
        let deck = Deck::new(&format!(
            "burst\nVfm fm 0 SFFM(0 1 5 0 1 {td} 0 90)\n\
             Iam 0 am AM(0 1 0 1 5 {td} 0 90)\nRfm fm 0 1\nRam am 0 1\n.tran .01 .3"
        ));
        let args = ["--probe", "v(fm),v(am)"];
        let csv = output(deck.run("sim", &args));
        for row in csv.lines().skip(1) {
            let mut values = row.split(',').map(|x| x.parse::<f64>().unwrap());
            let t = values.next().unwrap();
            for value in values {
                if t < td {
                    assert_eq!(value, 0., "{row}");
                } else {
                    close(value, (10. * std::f64::consts::PI * (t - td)).cos(), 2e-3);
                }
            }
        }
        if zams_cli::env_compat::osdi_dir(None)
            .unwrap()
            .join("local/bin/ngspice")
            .is_file()
        {
            assert_eq!(
                output(deck.run("sim", &[args[0], args[1], "--verify-ngspice"])),
                csv
            );
        }
    }
}

#[test]
fn delayed_carriers_gate_the_offset_until_each_source_starts() {
    let deck = Deck::new(
        "offsets\nVam a 0 AM(1 0 0 1 5 .25)\nVfm b 0 SFFM(1 0 5 0 1 .125)\n\
         R1 a 0 1\nR2 b 0 1\n.tran .0625 .375",
    );
    let mut args = vec!["--probe", "v(a),v(b)"];
    if zams_cli::env_compat::osdi_dir(None)
        .unwrap()
        .join("local/bin/ngspice")
        .is_file()
    {
        args.push("--verify-ngspice");
    }
    let csv = output(deck.run("sim", &args));
    let rows = csv.lines().skip(1).collect::<Vec<_>>();
    assert_eq!(rows.len(), 6);
    for row in rows {
        let mut values = row.split(',').map(|v| v.parse::<f64>().unwrap());
        let t = values.next().unwrap();
        for td in [0.25, 0.125] {
            assert_eq!(
                values.next().unwrap(),
                if t < td { 0. } else { 1. },
                "{row}"
            );
        }
    }
}

#[test]
fn delayed_carriers_integrate_with_both_limits_at_td() {
    let deck = Deck::new(
        "delayed carriers\nVfm fm 0 SFFM(0 1 5 0 1 0.25 0 90)\n\
        Iam 0 am AM(0 1 0 1 5 0.25 0 90)\nRfm fm 0 1\nRam am 0 1\n\
        .tran .01 .3\n.meas tran before_fm integ v(fm) from=0 to=.25\n\
        .meas tran before_am integ v(am) from=0 to=.25\n\
        .meas tran after_fm integ v(fm) from=.25 to=.3\n\
        .meas tran after_am integ v(am) from=.25 to=.3\n.end",
    );
    let run = deck.run("sim", &["--json-out", "-"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    output(run);
    for name in ["fm", "am"] {
        let area = |side: &str| {
            let prefix = format!("{side}_{name} = ");
            log.lines()
                .find_map(|s| s.strip_prefix(&prefix))
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        assert_eq!(area("before"), 0.);
        close(area("after"), 1. / (10. * std::f64::consts::PI), 2e-6);
    }
}

#[test]
fn subcircuit_globals_only_apply_when_instantiated() {
    for extra in ["", "Ecopy unused 0 supply 0 1"] {
        for (call, current) in [("", -500e-6), ("Xbind bind", -800e-6)] {
            let deck = Deck::new(&format!(
                "global scope
Vdd supply 0 1
Vbias mid 0 0.2
.subckt divider p
R1 p mid 1k
R2 mid 0 1k
.ends
Xload supply divider
.subckt bind
.GLOBAL MID
.ends
{call}
{extra}"
            ));
            let csv = output(deck.run("dc", &["--probe", "i(vdd)"]));
            close(csv.lines().nth(1).unwrap().parse().unwrap(), current, 1e-12);
        }
    }
}

#[test]
fn duplicate_subcircuits_keep_the_first_definition_for_all_calls() {
    for extra in ["", "Ecopy unused 0 supply 0 1"] {
        for duplicate in [
            ".subckt LOAD p\nR2 p 0 2k\n.ends",
            ".include other.inc",
            ".if 1\n.include other.inc\n.endif",
        ] {
            let deck = Deck::new(&format!(
                "duplicate definitions
Vdd supply 0 1
.subckt load p
R1 p 0 1k
.ends
Xbefore supply load
{duplicate}
Xafter supply load
{extra}"
            ));
            deck.write("other.inc", ".subckt LOAD p\nR2 p 0 2k\n.ends");
            let run = deck.run("dc", &["--probe", "i(vdd)"]);
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(
                err.contains("warning") && err.contains("duplicate .subckt load"),
                "{err}"
            );
            let csv = output(run);
            close(csv.lines().nth(1).unwrap().parse().unwrap(), -2e-3, 1e-12);
        }
    }
}

#[test]
fn subcircuit_names_can_be_reused_in_distinct_scopes_but_not_in_spectre() {
    let deck = Deck::new(
        "lexical scopes
Vdd supply 0 1
.subckt load p
R1 p 0 1k
.ends
.subckt container p
.subckt load p
R2 p 0 2k
.ends
Xinner p load
.ends
Xouter supply load
Xcontainer supply container",
    );
    let csv = output(deck.run("dc", &["--probe", "i(vdd)"]));
    close(csv.lines().nth(1).unwrap().parse().unwrap(), -1.5e-3, 1e-12);
    deck.write(
        "test.sp",
        "simulator lang=spectre
subckt load (p)
r1 (p 0) resistor r=1k
ends load
subckt load (p)
r2 (p 0) resistor r=2k
ends load
vdd (supply 0) vsource dc=1
x1 (supply) load",
    );
    let run = deck.run("dc", &["--probe", "i(vdd)"]);
    assert!(!run.status.success());
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("duplicate Spectre declaration load"),
        "{run:?}"
    );
}

#[test]
fn spectre_selects_subcircuit_globals_before_lowering_spice_cards() {
    for cell in [
        "subckt bind (p)\nglobal mid\nends bind",
        "simulator lang=spice\n.subckt bind p\n.GLOBAL MID\n.ends bind\nsimulator lang=spectre",
    ] {
        for (call, current) in [("", -500e-6), ("Xbind (supply) bind", -800e-6)] {
            let deck = Deck::new(&format!(
                "simulator lang=spectre
Vdd (supply 0) vsource dc=1
Vbias (mid 0) vsource dc=0.2
subckt divider (p)
R1 (p mid) resistor r=1k
R2 (mid 0) resistor r=1k
ends divider
Xload (supply) divider
{cell}
{call}"
            ));
            let csv = output(deck.run("dc", &["--probe", "i(vdd)"]));
            close(csv.lines().nth(1).unwrap().parse().unwrap(), current, 1e-12);
        }
    }
}

#[test]
fn ignored_subcircuit_body_cannot_declare_globals_or_nested_cells() {
    let deck = Deck::new(
        "duplicate body
Vdd supply 0 1
Vbias mid 0 0.2
.subckt divider p
R1 p mid 1k
R2 mid 0 1k
.ends
Xbefore supply divider
.subckt DIVIDER p
.global mid
.if 1
.subckt nested p
R3 p 0 2k
.ends nested
.endif
Xunused p nested
.ends DIVIDER
Xafter supply divider",
    );
    let run = deck.run("dc", &["--probe", "i(vdd)"]);
    let warning = String::from_utf8_lossy(&run.stderr);
    assert!(warning.contains("duplicate .subckt divider"), "{warning}");
    let csv = output(run);
    close(csv.lines().nth(1).unwrap().parse().unwrap(), -1e-3, 1e-12);
}

#[test]
fn extraction_rebinds_only_the_two_switch_terminals() {
    let d = Deck::new(
        "switch
Ictrl 0 ctrl 1m
Vctrl ctrl 0 0
Iload 0 load 1m
Wgate load 0 Vctrl gate ON
.model gate CSW(it=0.5m ih=0 ron=10 roff=1meg)
.end",
    );
    d.write(
        "switch.dspf",
        "*|NET load 0
*|P(load) // supply
*|I(tap Wgate p) // positive pin
Rwire load tap 90",
    );
    d.write(
        "switch.spef",
        "*SPEF \"IEEE 1481-1998\"
*DELIMITER :
*R_UNIT 1 OHM
*D_NET load 0
*CONN
*P load I
*I Wgate:1 B
*RES
1 load Wgate:1 90
*END",
    );
    for file in ["switch.dspf", "switch.spef"] {
        let csv = output(d.run("dc", &["--probe", "v(load)", "--parasitics", file]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.1, 1e-12);
    }
    d.write(
        "bad.dspf",
        "*|NET Vctrl 0\n*|I (tap Wgate 3) // control\nRwire load tap 90",
    );
    let bad = d.run("dc", &["--probe", "v(load)", "--parasitics", "bad.dspf"]);
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("unknown extraction pin wgate:3"));
}

#[test]
fn delayed_carriers_keep_both_limits_after_adjacent_pwl_breakpoint() {
    let deck = Deck::new(&format!(
        "adjacent breakpoint
Vfm fm 0 SFFM(0 1 5 0 1 .25 0 90)
Iam 0 am AM(0 1 0 1 5 .25 0 90)
Rfm fm 0 1
Ram am 0 1
Vother x 0 PWL(0 0 {} 1 .3 0)
Rx x 0 1
.tran .01 .3
.meas tran incoming_fm find v(fm) at=.25
.meas tran incoming_am find v(am) at=.25
.end",
        0.25_f64.next_down()
    ));
    let run = deck.run("sim", &["--probe", "v(fm),v(am)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    let csv = output(run);
    for name in ["incoming_fm", "incoming_am"] {
        let value = log
            .lines()
            .find_map(|l| l.strip_prefix(&format!("{name} = ")))
            .unwrap();
        assert_eq!(value.parse::<f64>().unwrap(), 0., "{log}");
    }
    let row = csv
        .lines()
        .skip(1)
        .find(|l| l.split(',').next().unwrap().parse::<f64>().unwrap() == 0.25)
        .unwrap();
    for v in row.split(',').skip(1) {
        close(v.parse().unwrap(), 1., 1e-12);
    }
}
