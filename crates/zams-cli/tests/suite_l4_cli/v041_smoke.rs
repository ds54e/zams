//! Small, self-contained v0.4.1 workflows through the CLI.
use std::{
    f64::consts::TAU,
    fs,
    path::PathBuf,
    process::{Command, Output},
};

#[cfg(unix)]
#[allow(unused_imports)]
use crate::executable;
#[allow(unused_imports)]
use crate::test_dir;

struct Bench(PathBuf);

impl Bench {
    fn new(deck: &str) -> Self {
        let bench = Self(test_dir::create("zams-v041"));
        bench.write("test.sp", deck);
        bench
    }

    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }

    // Compare exit status and both byte streams before parsing any numbers.
    #[track_caller]
    fn paired(&self, cmd: &str, args: &[&str]) -> Output {
        let run = |n| self.run(&[&[cmd, "--netlist", "test.sp", "--threads", n], args].concat());
        let one = run("1");
        assert_eq!(one, run("20"), "{cmd} {args:?}");
        one
    }

    #[track_caller]
    fn solve(&self, cmd: &str, args: &[&str]) -> (String, String) {
        let out = self.paired(cmd, args);
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{cmd} {args:?}: {log}");
        (String::from_utf8(out.stdout).unwrap(), log)
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[track_caller]
fn check_field(row: &str, column: usize, expected: f64, tolerance: f64) {
    let value: f64 = row.split(',').nth(column).unwrap().parse().unwrap();
    assert!(
        (value - expected).abs() <= tolerance,
        "expected {expected} in column {column} of {row}"
    );
}

#[track_caller]
fn rejected(out: Output, code: &str, detail: &str) {
    assert!(
        out.status.code().is_some() && !out.status.success() && out.stdout.is_empty(),
        "{out:?}"
    );
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(log.contains(code) && log.contains(detail), "{log}");
}

#[test]
fn sim_profiles_condensation_only_when_timed() {
    // The diode exercises Newton solves and the chain clears the 512-row threshold.
    let mut deck = String::from("RC chain\nR0 x0 0 1k\nD1 x0 0 dm\n.model dm D(Is=1e-14)\n");
    for i in 1..=600 {
        deck.push_str(&format!("R{i} x{} x{i} 1k\nC{i} x{i} 0 1p\n", i - 1));
    }
    deck.push_str(".tran 1n 1n\n.end");
    let bench = Bench::new(&deck);
    let run = |flags: &[&str]| {
        let args = ["sim", "--netlist", "test.sp", "--probe", "v(x0)"];
        let out = bench.run(&[&args[..], flags].concat());
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{log}");
        (out.stdout, log)
    };
    let (plain, quiet) = run(&["--preset", "ax"]);
    let (_, disabled) = run(&["--profile", "--preset", "cx"]);
    let (profiled, log) = run(&["--profile", "--preset", "ax"]);
    assert_eq!(plain, profiled);
    assert!(!quiet.contains("profile schur "), "{quiet}");
    assert!(!disabled.contains("profile schur "), "{disabled}");
    assert!(!log.contains("profile schur "), "{log}");

    // A capacitor-only node takes the timed Schur path in the full solver.
    bench.write(
        "test.sp",
        "Capacitive star
V1 in 0 PWL(0 1 1n 2 2n 1)
R1 in x0 1k
C1 in a 2p
C2 a 0 1p
C3 a x0 1p
C4 x0 0 1p
.tran 10p 2n
.end",
    );
    let (plain, quiet) = run(&["--preset", "cx"]);
    let (profiled, timed) = run(&["--profile", "--preset", "cx"]);
    assert_eq!(plain, profiled);
    assert!(!quiet.contains("profile schur "), "{quiet}");
    let seconds = |line: &str, field: &str| {
        let value = line
            .split_whitespace()
            .find_map(|s| s.strip_prefix(field))
            .unwrap_or_else(|| panic!("missing {field} in {line}"))
            .parse::<f64>()
            .unwrap();
        assert!(value.is_finite() && value >= 0., "{line}");
        value
    };
    let schur = timed
        .lines()
        .find(|line| line.starts_with("profile schur "))
        .unwrap_or_else(|| panic!("missing Schur timings in {timed}"));
    assert!(
        seconds(schur, "reduce_s=") + seconds(schur, "expand_s=") > 0.,
        "{schur}"
    );
    for profile in [disabled, log, timed] {
        assert!(profile.contains("profile solver step_ladder="), "{profile}");
        assert!(!profile.contains("condense="), "{profile}");
        let mut phases = 0;
        for line in profile.lines().filter(|s| s.starts_with("profile phase=")) {
            seconds(line, "wall_s=");
            phases += 1;
        }
        assert!(phases > 0);
    }
}

#[test]
fn mixed_scale_and_list_measurements() {
    let deck = "simulator lang=spice
.options scale=1u
simulator lang=spectre
parameters peak=4
drive (gate 0) vsource dc=1 mag=1
drain (d 0) vsource dc=0.2
top (gate out) resistor r=1k
bottom (out 0) resistor r=1k
model nch mos1 type=n vto=0.4 kp=200u cox=1 cgso=1m
fet (d gate 0 0) nch w=4 l=2
simulator lang=spice
.ac lin 2 1meg 2meg
.meas dc mean AVG v(out)
.meas dc effective RMS v(out)
.meas dc low MIN v(out)
.meas dc high MAX v(out)";
    let bench = Bench::new(deck);
    // Gate charge depends on absolute dimensions even when W/L is unchanged.
    let ac = || bench.solve("ac", &["--probe", "i(drive)"]).0;
    let scaled = ac();
    bench.write(
        "test.sp",
        &deck
            .replace(".options scale=1u", "")
            .replace("w=4 l=2", "w=4u l=2u"),
    );
    assert_eq!(scaled, ac());
    assert_eq!(scaled.lines().count(), 3);
    // The 4 um gate width contributes 4 nF of overlap capacitance.
    check_field(scaled.lines().nth(1).unwrap(), 2, -TAU * 1e6 * 4e-9, 1e-4);

    // Integrate Vout = x/2 along both legs. From -2 to 4 and back to 1,
    // length = 9, area = 6.75 and squared area = 11.25. The repeat adds zero.
    let uniform = "-2 0 2 {peak}";
    for (axis, rows, last, mean, rms) in [
        (uniform, "-2,-1\n0,0\n2,1\n4,2\n", 2., 0.5, 1.),
        (
            "-2 {peak} 1 1",
            "-2,-1\n4,2\n1,0.5\n1,0.5\n",
            0.5,
            0.75,
            1.25_f64.sqrt(),
        ),
    ] {
        bench.write("test.sp", &format!("{deck}\n.dc drive list {axis}"));
        let (csv, log) = bench.solve("dc", &["--probe", "v(out)"]);
        assert_eq!(csv, format!("source_value,v(out)\n{rows}"));
        assert_eq!(
            log,
            format!(
                "mean = {mean:.17e}\neffective = {rms:.17e}\nlow = {:.17e}\nhigh = {:.17e}\n",
                -1., 2.
            )
        );
        let (mc, _) = bench.solve(
            "mc",
            &["--analysis", "dc", "--runs", "20", "--probe", "v(out)"],
        );
        let mut expected = String::from("run,status,v(out),mean,effective,low,high\n");
        for i in 0..20 {
            expected.push_str(&format!("{i},ok,{last},{mean},{rms},-1,2\n"));
        }
        assert_eq!(mc, expected);
        if axis == uniform {
            bench.write("test.sp", &format!("{deck}\n.dc drive -2 4 2"));
            assert_eq!(bench.solve("dc", &["--probe", "v(out)"]), (csv, log));
        }
    }
}

#[test]
fn deferred_include_changes_only_the_bare_step_target() {
    // Tens digit reports the actual supply, units report the parameter alias.
    for (step, enabled) in [("param vdd", "1,1,71\n1,2,72"), ("vdd", "1,1,19\n1,2,29")] {
        let bench = Bench::new(&format!(
            "deferred source
.param vdd=9 copy={{vdd}}
.step param enable list 0 1 0
.step {step} list 1 2
.if enable
.include supply.inc
.else
Vfallback rail 0 5
.endif
Bsum out 0 V={{10*v(rail)+copy}}"
        ));
        bench.write("supply.inc", "VDD rail 0 7");
        let (csv, _) = bench.solve("dc", &["--probe", "v(out)"]);
        let disabled = "0,1,51\n0,2,52";
        assert_eq!(
            csv,
            format!("enable,vdd,v(out)\n{disabled}\n{enabled}\n{disabled}\n")
        );
    }
}

#[test]
fn spef_dotted_hierarchy_survives_rc_reduction() {
    let bench = Bench::new(
        "selected load and untouched sibling
Vsrc in 0 1
X1.a in cell
X2 in cell
.subckt cell entry
Rfeed entry tap.v 1k
R.load tap.v 0 1k
.ends",
    );
    let spef = "wire.spef";
    for (header, sep) in [("", "/"), ("*DIVIDER |", "|")] {
        bench.write(
            spef,
            &format!(
                r#"*SPEF "IEEE 1481-1998"
{header}
*DELIMITER :
*R_UNIT 1 KOHM
*D_NET X1.a{sep}tap.v 0
*CONN
*P X1.a{sep}tap.v I
*I X1.a{sep}R.load:p I
*RES
1 X1.a{sep}tap.v mid 1
2 mid X1.a{sep}R.load:p 2
*END"#
            ),
        );
        let reduce = |n, file| {
            let out = bench.run(&[
                "pdk",
                "rc",
                "--netlist",
                spef,
                "--reduce",
                file,
                "--threads",
                n,
            ]);
            assert!(out.status.success(), "{out:?}");
            (out, fs::read(bench.0.join(file)).unwrap())
        };
        let serial = reduce("1", "serial.dspf");
        assert_eq!(serial, reduce("20", "parallel.dspf"));
        assert!(String::from_utf8_lossy(&serial.0.stdout).contains("eliminated=1 resistors=1"));
        // The extra 3 kOhm raises only the selected tap from 1/2 to 4/5 V.
        for file in [spef, "parallel.dspf"] {
            for (probe, volts) in [("v(x1%2ea.tap%2ev)", 0.8), ("v(x2.tap%2ev)", 0.5)] {
                let (csv, _) = bench.solve("dc", &["--parasitics", file, "--probe", probe]);
                check_field(csv.lines().nth(1).unwrap(), 0, volts, 1e-12);
            }
        }
    }
}

#[test]
fn stb_unwraps_high_q_turn_between_cascaded_all_pass_samples() {
    let bench = Bench::new(
        "Q=10000 plus three first-order stages
Rp p 0 1k
Rn n 0 1k
Ebuf a 0 n 0 1
R1 a b 0.01
L1 b c 10m
C1 c 0 1u
Eres d a a b -2
Eap1 e 0 LAPLACE d 0 1,-25u / 1,25u
Eap2 f 0 LAPLACE e 0 1,-50u / 1,50u
Eap3 g 0 LAPLACE f 0 1,-100u / 1,100u
Gforward p 0 g 0 8m
Vprobe p n 0
.stb Vprobe lin 2 1k 4k",
    );
    let (csv, _) = bench.solve("stb", &[]);
    let mut rows = csv.lines().skip(1);
    for hz in [1000., 4000.] {
        let row = rows.next().unwrap();
        check_field(row, 0, hz, 0.);
        let w = TAU * hz;
        // Each all-pass numerator is the conjugate of its denominator.
        let resonator = (w * 1e-8).atan2(1. - w * w * 1e-8);
        let stages: f64 = [25e-6, 50e-6, 100e-6]
            .iter()
            .map(|tau| (w * tau).atan())
            .sum();
        let phase = -2. * (resonator + stages).to_degrees();
        check_field(row, 3, 4., 1e-8);
        check_field(row, 4, phase, 1e-7);
    }
    assert_eq!(rows.next(), None);
}

#[test]
fn monitor_preserves_l2e_and_only_reachable_cycles_fail() {
    let bench = Bench::new("monitor\nVbias din 0 1\n.tran 1n 2n");
    let source = "connectmodule drive(input logic d, output electrical a);
  parameter real vsup=1.8, rout=50;
endconnectmodule
connectrules z_first; connect drive #(.rout(25)) (logic,electrical); endconnectrules
connectrules a_last; connect drive #(.rout(40)) (logic,electrical); endconnectrules
module load(input electrical x); analog I(x) <+ V(x)/1000; endmodule
module tap(input logic x); endmodule
module top(input logic din);
  load u(din);
  tap monitor(din);
endmodule
module alpha; beta child(); endmodule
module beta; alpha back(); endmodule";
    let vams = "load.vams";
    bench.write(vams, source);

    let compile = |top| {
        let args = [
            "pdk",
            "compile",
            vams,
            "--top",
            top,
            "--cache-dir",
            "cache",
            "--openvaf-bin",
            "compiler",
        ];
        bench.run(&args)
    };
    #[cfg(unix)]
    {
        // Only stand in for OpenVAF. The CLI generates the manifest itself.
        executable::write(
            &bench.0.join("compiler"),
            "#!/bin/sh\ncat model.va > model.osdi\n",
        )
        .unwrap();
        let out = compile("top");
        assert!(out.status.success(), "{out:?}");
        let path = PathBuf::from(String::from_utf8(out.stdout).unwrap().trim());
        let toml = fs::read_to_string(path.with_file_name("ams.toml")).unwrap();
        let manifest = zams_api::AmsManifest::parse(&toml).unwrap();
        assert_eq!(manifest.boundaries.len(), 1);
        let b = &manifest.boundaries[0];
        assert_eq!(b.hier_path, "top.din");
        assert_eq!(b.direction, zams_api::Direction::L2e);
    }

    let typed = |top| ["--typed-vams", vams, "--top", top, "--probe", "i(vbias)"];
    let (csv, _) = bench.solve("sim", &typed("top"));
    assert_eq!(csv.lines().next(), Some("time_s,i(vbias)"));
    assert_eq!(csv.lines().count(), 3);
    for row in csv.lines().skip(1) {
        check_field(row, 1, -0.001, 1e-12);
    }
    for out in [compile("alpha"), bench.paired("sim", &typed("alpha"))] {
        rejected(out, "VAMS-ELAB009", "'back': alpha -> beta -> alpha");
    }

    // Only the selected rule is resolved. Sorting the blocks by name or
    // treating the monitor as a second driver would bypass this bad override.
    bench.write(vams, &source.replace("rout(25)", "rout(0)"));
    for out in [compile("top"), bench.paired("sim", &typed("top"))] {
        rejected(out, "VAMS-L004", "top.din (drive)");
    }
}
