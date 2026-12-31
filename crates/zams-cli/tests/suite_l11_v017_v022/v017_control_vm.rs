//! Exercise the real batch entry point in isolated CACE-style run directories.
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};
struct Bench(PathBuf);
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("control-vm"))
    }
    fn command(&self, deck: &str) -> Command {
        fs::write(self.0.join("bench.sp"), deck).unwrap();
        let mut c = Command::new(env!("CARGO_BIN_EXE_zams"));
        c.current_dir(&self.0).env_remove("ZAMS_NGSPICE_COMPAT");
        c
    }
    fn run(&self, deck: &str) -> String {
        success(
            self.command(deck)
                .args(["--batch", "bench.sp"])
                .output()
                .unwrap(),
        )
    }
    // The failed command may not publish its destination. Earlier completed
    // commands retain their outputs, marked incomplete for the whole deck.
    fn interrupted(&self, deck: &str, prior: Option<&str>) -> String {
        let out = self
            .command(deck)
            .args(["-b", "bench.sp", "--json"])
            .output()
            .unwrap();
        assert!(!out.status.success(), "{out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(report["schema"].string(), "zams.result/2");
        assert_eq!(
            report["exit_code"].number(),
            f64::from(out.status.code().unwrap())
        );
        let files = report["artifacts"].array();
        assert!(files
            .iter()
            .all(|a| matches!(a["complete"], json::Json::False)));
        if let Some(name) = prior {
            assert!(
                files
                    .iter()
                    .any(|a| std::path::Path::new(a["path"].string()).ends_with(name)),
                "{files:?}"
            );
        } else {
            assert!(files.is_empty());
        }
        String::from_utf8(out.stderr).unwrap()
    }
    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join(file)).unwrap()
    }
    fn numbers(&self, file: &str) -> Vec<f64> {
        self.read(file)
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect()
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn success(out: Output) -> String {
    assert!(out.status.success(), "{out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn check_measurements(deck: &str, batch: bool, expected: &[(usize, &str, f64)]) -> [json::Json; 3] {
    let b = Bench::new();
    let reports = ["1", "4", "8"].map(|workers| {
        let mut cmd = b.command(deck);
        if batch {
            cmd.arg("-b");
        }
        let out = cmd
            .env("RAYON_NUM_THREADS", workers)
            .args(["bench.sp", "--json", "--threads", workers])
            .output()
            .unwrap();
        json::parse(&success(out))
    });
    for &(run, name, reference) in expected {
        let [one, four, eight] = reports
            .each_ref()
            .map(|report| report["runs"].array()[run]["measurements"][name].number());
        assert_eq!(one.to_bits(), four.to_bits(), "{name}");
        assert_eq!(one.to_bits(), eight.to_bits(), "{name}");
        assert!(
            (one - reference).abs() <= 1e-12 * reference.abs().max(1.),
            "{name}: {one} vs {reference}"
        );
    }
    reports
}

#[test]
fn issue_1867_continuous_phase_is_unwrapped_once_across_many_turns() {
    for (batch, units, degree) in [
        (false, "", 1.),
        (false, "set units=radians", 1f64.to_radians()),
        (true, "", 1f64.to_radians()),
    ] {
        // A matched line has phase -360 * frequency * delay in degrees.
        let deck = format!(
            "matched delay
V1 in 0 dc 0 ac 1
T1 in 0 out 0 z0=50 td=1u
R1 out 0 50
.control
{units}
ac lin 501 1k 5meg
let p=cph(v(out))
meas ac mid find cph(v(out)) at=2.5meg
meas ac late find cph(v(out)) at=4.5meg
meas ac low min cph(v(out))
meas ac edge when cph(v(out))={} fall=1
meas ac saved find p at=2.5meg
meas ac wrapped find vp(out) at=2.5meg
.endc
.end",
            -900. * degree
        );
        check_measurements(
            &deck,
            batch,
            &[
                (0, "mid", -900. * degree),
                (0, "late", -1620. * degree),
                (0, "low", -1800. * degree),
                (0, "edge", 2.5e6),
                (0, "saved", -900. * degree),
                (0, "wrapped", -900. * degree),
            ],
        );
    }
}

#[test]
fn issue_1868_dc_prefers_the_latest_live_sweep_over_op() {
    let deck = |commands: &str| {
        format!(
            "divider
V1 in 0 dc 0.3 ac 1
R1 in out 1k
R2 out 0 1k
.control
{commands}
meas dc peak max v(out)
.endc
.end"
        )
    };
    let sweep = "dc v1 0 2 0.1";
    let after_op = deck(&format!("{sweep}\nop"));
    for batch in [false, true] {
        let input = after_op.replace(".endc", "meas op bias max v(out)\n.endc");
        check_measurements(&input, batch, &[(0, "peak", 1.), (1, "bias", 0.15)]);
    }
    let stepped = after_op.replace(
        "R2 out 0 1k",
        ".param load=1k\n.step param load list 1k 3k\nR2 out 0 {load}",
    );
    check_measurements(&stepped, false, &[(0, "peak", 1.), (1, "peak", 1.5)]);
    let mixed =
        deck(&format!("{sweep}\nrun")).replace(".control", ".op\n.ac lin 1 1k 1k\n.control");
    check_measurements(&mixed, false, &[(0, "peak", 1.)]);
    let two = format!("{sweep}\ndc v1 0 4 0.1\nop");
    check_measurements(&deck(&two), false, &[(1, "peak", 2.)]);
    for command in ["destroy dc2", "setplot dc1"] {
        check_measurements(
            &deck(&format!("{two}\n{command}")),
            false,
            &[(0, "peak", 1.)],
        );
    }
    check_measurements(&deck("op"), false, &[(0, "peak", 0.15)]);
    let err = Bench::new().fail(&deck(&format!("{sweep}\nac lin 1 1k 1k")));
    assert!(err.contains("active plot is ac"), "{err}");
}

#[test]
fn log_and_trigonometry_agree_in_direct_and_batch_runs() {
    let b = Bench::new();
    let log = include_str!("../../../../tests/fixtures/issues/0893/log.sp");
    let trig = include_str!("../../../../tests/fixtures/issues/0928/trig.sp");
    for batch in [false, true] {
        let run = |deck: &str| {
            let mut command = b.command(deck);
            if batch {
                command.arg("-b");
            }
            success(command.arg("bench.sp").output().unwrap())
        };
        let text = run(log);
        assert!(text.contains(".meas m1 = 4.60517019e0"), "{text}");
        let values = |output: &str| {
            output
                .lines()
                .filter(|line| !line.starts_with(' '))
                .filter_map(|line| line.split_once(" = "))
                .map(|(_, x)| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        assert_eq!(values(&text), [100_f64.ln(), 100_f64.ln(), 2.]);
        let text = run(&trig.replace(
            ".endc",
            "print cos(1) tan(1) asin(0.5) acos(0.5) ph(j)
set units=degrees
print sin(90) atan(1) ph(j)
set units=radians
print cos(pi) ph(j)
.endc",
        ));
        assert!(text.contains(".meas m_cos = -1.00000000e0"), "{text}");
        let half_pi = std::f64::consts::FRAC_PI_2;
        let expected = [
            1_f64.sin(),
            1_f64.atan(),
            1_f64.cos(),
            1_f64.tan(),
            0.5_f64.asin(),
            0.5_f64.acos(),
            if batch { half_pi } else { 90. },
            1.,
            45.,
            90.,
            -1.,
            half_pi,
        ];
        let actual = values(&text);
        assert_eq!(actual.len(), expected.len(), "{text}");
        for (a, e) in actual.iter().zip(expected) {
            assert!((a - e).abs() < 1e-12, "{a} vs {e} in {text}");
        }
    }
}

#[test]
fn nested_dc_measurements_restart_at_each_outer_bias() {
    let b = Bench::new();
    let direct = include_str!("../../../../tests/fixtures/issues/0895/nested.sp");
    let sweep = "dc V1 0 1 1 V2 0 10 10";
    let run = direct.replace(
        &format!(".control\n{sweep}"),
        &format!(".{sweep}\n.control\nrun"),
    );
    for deck in [direct, &run] {
        let out = b
            .command(deck)
            .args(["-b", "bench.sp", "--json"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(5), "{out:?}");
        let report = String::from_utf8(out.stdout).unwrap();
        let err = String::from_utf8(out.stderr).unwrap();
        for (bias, area) in [(0, "2.5e-1"), (10, "5.25e0")] {
            assert!(
                err.contains(&format!("v2={bias}: measurement crossing did not resolve")),
                "{err}"
            );
            assert!(
                report.contains(&format!("\"crossing@v2={bias}\":null")),
                "{report}"
            );
            assert!(
                report.contains(&format!("\"area@v2={bias}\":{area}")),
                "{report}"
            );
        }
        assert!(!report.contains("\"crossing\":"), "{report}");
    }
    let mixed = direct
        .replace("v(x)=3", "v(x)=0.25")
        .replace(".endc", "echo $&area[0] $&area[1] > areas\n.endc");
    let out = b.command(&mixed).arg("bench.sp").output().unwrap();
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(
        text.contains(".meas crossing@v2=0 = 5.00000000e-1"),
        "{text}"
    );
    assert!(!text.contains("crossing@v2=10"), "{text}");
    assert_eq!(b.numbers("areas"), [0.25, 5.25]);

    let derived = direct
        .replace("v(x)=3", "v(a)=0.5")
        .replace(".endc", "meas dc twice param='area*2'\n.endc");
    let text = b.run(&derived);
    assert!(text.contains("twice@v2=0 = 5.00000000e-1"), "{text}");
    assert!(text.contains("twice@v2=10 = 1.05000000e1"), "{text}");
}

#[test]
fn ota_5t_style_gain_bandwidth_and_margin() {
    let b = Bench::new();
    let dir = b.0.display();
    b.run(&format!(
        "* Ideal single-pole OTA
Vdd vdd 0 1.8
Ibias vdd 0 50u
Vin in 0 dc 0 ac 1
Gm 0 out in 0 1m
Rout out 0 1meg
Cload out 0 10p
.control
set num_threads=2
op
wrdata {dir}/current.dat -I(Vdd)
ac dec 20 1 100meg
let gain = db(v(out)/v(in))
meas ac A0 find gain at=1
meas ac UGF when gain=0 fall=1
meas ac PM find vp(out) when gain=0 fall=1
let PM = 180 + $&PM * 180/pi
echo $&A0 $&UGF $&PM > {dir}/ota.data
set units=degrees
meas ac PH find vp(out) when gain=0 fall=1
echo $&PH >> {dir}/ota.data
set units=radians
let phi = ph(v(out))
meas ac angle find phi at=$&UGF
echo $&angle >> {dir}/ota.data
write {dir}/ota.raw v(out)
quit
.endc
.end"
    ));
    let v = b.numbers("ota.data");
    assert_eq!(v.len(), 5);
    assert!((v[0] - 60.).abs() < 1e-5 && (v[1] - 1.5919e7).abs() < 1000.);
    assert!((v[2] - 90.0573).abs() < 1e-4);
    assert!((v[3] + 89.9427).abs() < 1e-4);
    assert!((v[4] - v[3].to_radians()).abs() < 1e-10);
    assert_eq!(b.numbers("current.dat"), [1.8, 50e-6]);
    assert!(b.0.join("ota.raw").is_file());
}

#[test]
fn launcher_and_batch_phase_are_radians_native_degrees() {
    let b = Bench::new();
    let input = "* RC
V1 x 0 ac 1
R1 x y 1k
C1 y 0 1u
.ac lin 2 100 200
.meas ac angle find vp(y) at=100
.meas ac twice param='2*angle'
.end";
    let rad = -(std::f64::consts::TAU * 0.1).atan();
    for mode in ["-b", "--batch", "launcher", "native"] {
        let mut c = b.command(input);
        match mode {
            "launcher" => {
                c.env("ZAMS_NGSPICE_COMPAT", "1").args(["sim", "--netlist"]);
            }
            "native" => {
                c.args(["ac", "--probe", "v(y)", "--netlist"]);
            }
            _ => {
                c.arg(mode);
            }
        }
        let out = c.arg("bench.sp").output().unwrap();
        let stderr = String::from_utf8(out.stderr.clone()).unwrap();
        let stdout = success(out);
        let text = if mode == "native" { stderr } else { stdout };
        for (name, k) in [("angle", 1.), ("twice", 2.)] {
            let value = text
                .split_once(&format!("{name} = "))
                .unwrap()
                .1
                .lines()
                .next()
                .unwrap()
                .parse::<f64>()
                .unwrap();
            let expected = if mode == "native" {
                rad.to_degrees()
            } else {
                rad
            };
            assert!((value - expected * k).abs() < 1e-7, "{mode}: {text}");
        }
    }
}

#[test]
fn noise_spectrum_total_and_index() {
    let b = Bench::new();
    for square in ["", "set sqrnoise"] {
        b.run(&format!(
            "* resistor
V1 x 0 dc 0 ac 1
R1 x y 1k
.control
{square}
noise v(y) V1 lin 3 1 101 1
echo $curplot $&onoise_total > total
setplot noise1
let a = onoise_spectrum[0]
echo $&a $&inoise_total $&onoise_total > noise.data
wrdata spectrum sqrt(onoise_spectrum * onoise_spectrum)
.endc
.end"
        ));
        assert!(b.read("total").starts_with("noise2 "));
        let v = b.numbers("noise.data");
        let (expected, ratio) = if square.is_empty() {
            (4.07137e-9, 10.)
        } else {
            (1.6576e-17, 100.)
        };
        assert!((v[0] / expected - 1.).abs() < 1e-3);
        assert!((v[1] / v[0] - ratio).abs() < 1e-8 && v[1] == v[2]);
        assert_eq!(b.numbers("spectrum").len(), 6);
    }
}

#[test]
fn alter_reset_and_control_flow() {
    let b = Bench::new();
    b.run(
        "* sweep
.param res=1k
V1 x 0 1
R1 x 0 {res}
.control
let n=0
foreach bias 1 2
alter V1 = $bias
op
let amps=-i(v1)
echo $curplot $&amps >> log
end
alterparam res=2k
reset
while n lt 2
alter V1 = n+1
op
let amps=-i(v1)
if n = 0
echo one $&amps >> log
else
echo two $&amps >> log
end
let n=n+1
end
dowhile n < 4
let n=n+1
end
echo $&n >> log
setplot op1
print v(x) > print.txt
.endc
.end",
    );
    assert_eq!(
        b.read("log"),
        "op1 0.001\nop2 0.002\none 0.0005\ntwo 0.001\n4\n"
    );
    assert!(b.read("print.txt").contains("v(x) = 1."));
}

#[test]
fn issue_1470_altermod_edits_only_the_selected_bin_until_reset() {
    let b = Bench::new();
    for (model, key) in [("level=54", "vth0"), ("level=1 kp=20u", "vto")] {
        let run = |threshold, commands| {
            let text = b.run(&format!(
                "binned MOS
Vd vd 0 1.2
Vg in 0 0.7
Rd vd y 10k
M1 y in 0 0 nx w=1u l=0.1u
.model nx.1 nmos lmin=0.05u lmax=0.2u wmin=0.5u wmax=20u
+ {key}={threshold} {model}
.model nx.2 nmos {model} {key}=0.5 lmin=0.2u lmax=20u wmin=0.5u wmax=20u
.control
op
print v(y)
{commands}
.endc
.end"
            ));
            text.lines()
                .filter_map(|s| s.strip_prefix("v(y) = "))
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let fresh = run(0.5, "")[0];
        let edited = run(0.2, "")[0];
        assert!((fresh - edited).abs() > 0.1);
        let commands = format!(
            "altermod nx.2 {key}=0.1
op
print v(y)
altermod NX.1 {key}=0.2
op
print v(y)
reset
op
print v(y)"
        );
        assert_eq!(
            run(0.5, &commands),
            [fresh, fresh, edited, fresh],
            "{model}"
        );
    }
}

#[test]
fn issue_1617_alter_captures_device_reads_only_on_the_right() {
    let b = Bench::new();
    for edit in [
        "alter v2 = @m1[id]*1k",
        "alterparam bias = @m1[id]*1k\nreset",
        "altermod nm vto = @m1[id]*1k",
    ] {
        let out = b.run(&format!(
            "device feedback
.param bias=1
V1 in 0 1
Rd in y 10k
M1 y in 0 0 nm w=10u l=1u
V2 q 0 {{bias}}
.model nm nmos vto=0.5 kp=100u
R9 y 0 1k
.control
op
{edit}
foreach n m1
alter @{{$n}}[w] = 10u
end
op
print v(q) v(y)
.endc
.end"
        ));
        if edit.starts_with("altermod") {
            assert!(printed(&out, "v(y)")[0] < 0.06, "{out}");
        } else {
            assert!((printed(&out, "v(q)")[0] - 0.029852).abs() < 1e-6, "{out}");
        }
    }
}

#[test]
fn issue_1507_altermod_matches_aliases_in_both_directions() {
    let mos = "MOS threshold
V1 in 0 2
V2 vcc 0 3
M1 d in 0 0 nm w=10u l=1u
R1 vcc d 100
.model nm nmos (VT0=0.25 + 0.25, kp=100u)
.control
EDIT
op
print v(d)
.endc
.end";
    let diode = "diode capacitance
V1 in 0 dc 2 ac 1
D1 0 a dm
R1 in a 1k
.model dm d is=1e-14 cjo=10p pb=0.6
.control
EDIT
ac lin 1 1meg 1meg
print vm(a)
.endc
.end";
    let b = Bench::new();
    for (deck, model, key, alias, value, probe, expected) in [
        (mos, "nm", "VT0", "vto", "1", "v(d)", 2.95),
        (diode, "dm", "cjo", "cj0", "50p", "vm(a)", 0.9888029),
        (diode, "dm", "pb", "vj", "0.9", "vm(a)", 0.9993880),
    ] {
        let run = |text: &str, target: &str| {
            let edit = format!("altermod {target}={value}");
            printed(&b.run(&text.replace("EDIT", &edit)), probe)
        };
        let control = run(deck, &format!("{model} {key}"));
        assert!((control[0] - expected).abs() < 1e-7);
        assert_eq!(run(deck, &format!("{model} {alias}")), control);
        assert_eq!(run(deck, &format!("@{model}[{alias}]")), control);
        assert_eq!(
            run(&deck.replace(key, alias), &format!("{model} {key}")),
            control
        );
    }
    for (deck, key, duplicate, edit, error) in [
        (
            mos,
            "VT0",
            "vto=0.3 VT0",
            "altermod nm vto=1",
            "conflicting MOS1 threshold",
        ),
        (
            diode,
            "cjo",
            "cj0=2p cjo",
            "altermod dm cj0=50p",
            "duplicate diode model parameter",
        ),
    ] {
        let err = b.fail(&deck.replace(key, duplicate).replace("EDIT", edit));
        assert!(err.contains(error), "{err}");
    }
}

#[test]
fn altermod_changes_model_then_reset_restores_it() {
    let b = Bench::new();
    b.run(
        "* diode
V1 x 0 0.4
D1 x 0 dm
.model dm d(is=1e-12)
.control
op
altermod dm is=1e-11
op
reset
op
let ratio=op2.i(v1)/op1.i(v1)
let restored=i(v1)/op1.i(v1)
echo $&ratio $&restored > check
.endc
.end",
    );
    let v = b.numbers("check");
    assert!((v[0] - 10.).abs() < 1e-3 && v[1] == 1.);
}

#[test]
fn dc_temp_recomputes_temperature_dependent_resistors() {
    let b = Bench::new();
    let base = "* temperature
V1 x 0 1
R1 x 0 1k tc1=0.01
.option tnom=27";
    b.run(&format!("{base}\n.control\nset temp=40\nop\nlet a=-i(v1)\necho $&a > first\ndc temp -40 120 40\nwrdata sweep -i(v1)\n.endc\n.end"));
    assert!((b.numbers("first")[0] - 1. / 1130.).abs() < 1e-12);
    let sweep = b.numbers("sweep");
    assert_eq!(sweep.len(), 10);
    for row in sweep.as_chunks::<2>().0 {
        assert!(
            (row[1] - 1. / (1000. + 10. * (row[0] - 27.))).abs() < 1e-12,
            "{sweep:?}"
        );
    }
    let deck = format!("{base}\n.dc temp -40 120 40\n.end");
    assert!(b.run(&deck).contains("5 points"));
    let native = success(
        b.command(&deck)
            .args(["dc", "--netlist", "bench.sp", "--probe", "i(V1)"])
            .output()
            .unwrap(),
    );
    assert_eq!(native.lines().count(), 6);
}

#[test]
fn escapes_shell_and_unknown_vectors_fail_with_provenance() {
    let b = Bench::new();
    let outside = Bench::new();
    let path = outside.0.join("bad");
    let mut commands = vec![
        "shell touch bad".into(),
        "echo hi > bench.sp".into(),
        "wrdata bad -I(missing)".into(),
        "echo fail >> ../escape".into(),
    ];
    for cmd in ["echo bad >", "write", "wrdata"] {
        commands.push(format!(
            "{cmd} {}{}",
            path.display(),
            if cmd == "wrdata" { " v(x)" } else { "" }
        ));
    }
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(&outside.0, b.0.join("escape")).unwrap();
        commands.push("echo test > escape/bad".into());
    }
    for cmd in commands {
        let input =
            format!("* invalid\nV1 x 0 1\n.control\nop\necho good > prior\n{cmd}\n.endc\n.end");
        let executed = !cmd.starts_with("shell ");
        let stderr = b.interrupted(&input, executed.then_some("prior"));
        assert!(stderr.contains("bench.sp:6:"), "{cmd}: {stderr}");
        assert!(!path.exists() && !b.0.join("bad").exists());
        assert_eq!(b.read("bench.sp"), input);
        if executed {
            assert_eq!(b.read("prior"), "good\n");
            fs::remove_file(b.0.join("prior")).unwrap();
        } else {
            assert!(!b.0.join("prior").exists());
        }
    }
}

#[test]
fn non_control_transient_matches_rc2_at_one_and_four_threads() {
    let b = Bench::new();
    let input = "* non-control RC
V1 in 0 1 ac 1 pulse(0 1 1n 1n 1n 10n 20n)
R1 in out 1k
C1 out 0 1p
.tran 1n 5n
.ac lin 3 1k 3k
.end";
    // Full binary64 round-trip output from c8785767.
    for threads in ["1", "4"] {
        let out = b
            .command(input)
            .args([
                "sim",
                "--netlist",
                "bench.sp",
                "--threads",
                threads,
                "--probe",
                "v(out)",
            ])
            .output()
            .unwrap();
        assert_eq!(
            success(out),
            "time_s,v(out)
1.00000000000000006e-9,0.00000000000000000e0
2.00000000000000012e-9,3.67164654826350800e-1
3.00000000000000039e-9,7.68221297959320815e-1
4.00000000000000025e-9,9.15126167247793498e-1
5.00000000000000010e-9,9.68922963934261139e-1
"
        );
    }
}

#[test]
fn named_plots_preserve_values_and_vector_measurements() {
    let b = Bench::new();
    b.run(
        "* named plots
V1 x 0 1
R1 x 0 1k
.control
let scale=2
op
set first=$curplot
tran 1n 3n
let scaled=const.scale*v(x)
meas tran peak max scaled
dc V1 0 1 0.25
let pwr=-v(x)*i(V1)
meas dc midpoint find pwr at=0.5
let saved=tran1.peak + op1.v(x)
echo $&saved $&midpoint > out
setplot $first
echo $curplot >> out
setplot tran1
set wr_vecnames wr_singlescale
wrdata results scaled v(x)
.endc
.end",
    );
    assert_eq!(b.read("out"), "3 0.00025\nop1\n");
    assert!(b.read("results").starts_with("time scaled v(x)\n"));
}

#[test]
fn control_failed_sweeps_publish_named_outputs_and_prior_wrdata() {
    for (law, sweep) in [
        ("ln(1-time*1e6)", "tran 0.1u 2u"),
        ("ln(1-v(in))", "dc V1 0 2 0.25"),
    ] {
        let b = Bench::new();
        let deck = format!(
            "interrupted sweep
V1 in 0 0
R1 in out 1k
C1 out 0 1n
B1 x 0 V={law}
R2 x 0 1k
.control
op
wrdata op.dat v(out)
{sweep}
.endc
.end"
        );
        fs::write(b.0.join("x.json"), r#"{"status":"COMPLETED"}"#).unwrap();
        let out = b
            .command(&deck)
            .args(["bench.sp", "-o", "x.json", "-o", "x.csv", "-r", "x.raw"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(4), "{out:?}");
        assert!(
            !String::from_utf8_lossy(&out.stderr).contains("missing output filename"),
            "{out:?}"
        );
        let report = json::parse(&b.read("x.json"));
        assert_eq!(report["status"].string(), "ERROR");
        assert_eq!(report["exit_code"].number(), 4.);
        assert_eq!(report["runs"].array().len(), 1);
        assert_eq!(report["runs"].array()[0]["analysis"].string(), "op");
        assert_eq!(report["artifacts"].array().len(), 3);
        assert!(report["artifacts"]
            .array()
            .iter()
            .all(|a| matches!(a["complete"], json::Json::False)));
        assert!(b.read("x.csv").lines().count() > 2);
        let raw = fs::read(b.0.join("x.raw")).unwrap();
        assert_eq!(
            String::from_utf8_lossy(&raw).matches("Plotname:").count(),
            2
        );
        assert_eq!(b.numbers("op.dat").last(), Some(&0.));
    }
}

#[test]
fn issue_1604_control_file_commands_write_or_report_each_omission() {
    let b = Bench::new();
    let deck = "files\nV1 x 0 1\nR1 x 0 1k\n.control\nop\ngnuplot gp v(x)\nhardcopy h.ps v(x)\nwrite\n.endc\n.end";
    let out = b.command(deck).arg("bench.sp").output().unwrap();
    assert!(out.status.success(), "{out:?}");
    let log = String::from_utf8(out.stderr).unwrap();
    for site in [
        "bench.sp:6: .control gnuplot",
        "bench.sp:7: .control hardcopy",
    ] {
        assert!(log.contains(site), "{log}");
    }
    let raw = fs::read(b.0.join("rawspice.raw")).unwrap();
    assert!(raw.starts_with(b"Title:"));
    let out = b
        .command(deck)
        .args(["compat", "bench.sp"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(3));
    let report = String::from_utf8(out.stdout).unwrap();
    for text in ["gnuplot gp v(x)", "hardcopy h.ps v(x)", "2 silent ignores"] {
        assert!(report.contains(text), "{report}");
    }
}

#[test]
fn control_errors_do_not_publish_partial_results() {
    for cmd in [
        "if 0\nop",
        "while 0\nelse\nend",
        "let bad=v(x)[1]",
        "setplot ac45",
        "let bad=missing+2",
        "echo $&unset > bad",
        "if 0\nshell touch bad\nend",
    ] {
        let b = Bench::new();
        let deck = format!("* error\nV1 x 0 1\n.control\nop\necho ok > staged\n{cmd}\n.endc\n.end");
        let executed = !cmd.starts_with("if ") && !cmd.starts_with("while ");
        let err = b.interrupted(&deck, executed.then_some("staged"));
        assert!(err.contains("bench.sp:"), "{cmd}: {err}");
        assert!(!b.0.join("bad").exists());
        if executed {
            assert_eq!(b.read("staged"), "ok\n");
        } else {
            assert!(!b.0.join("staged").exists());
        }
    }
}

#[test]
fn five_transistor_ota_cace_grid_matches_ngspice47() {
    // ngspice-47 --batch on this self-contained MOS1 deck, varying both
    // transconductance parameters together. No external PDK is needed.
    for (scale, t, vdd, gain, ugf, margin) in [
        (0.85, -40.0, 1.62, 51.0856, 28675000.0, 90.1602),
        (0.85, -40.0, 1.8, 51.1313, 28753900.0, 90.1591),
        (0.85, -40.0, 1.98, 51.1767, 28832400.0, 90.1585),
        (0.85, 27.0, 1.62, 47.659, 29114000.0, 90.2376),
        (0.85, 27.0, 1.8, 47.7045, 29192900.0, 90.2364),
        (0.85, 27.0, 1.98, 47.7498, 29271400.0, 90.2353),
        (0.85, 125.0, 1.62, 44.1676, 28422600.0, 90.3545),
        (0.85, 125.0, 1.8, 44.2131, 28501500.0, 90.3527),
        (0.85, 125.0, 1.98, 44.2583, 28580000.0, 90.351),
        (1.0, -40.0, 1.62, 51.0856, 33762100.0, 90.1602),
        (1.0, -40.0, 1.8, 51.1313, 33850700.0, 90.1591),
        (1.0, -40.0, 1.98, 51.1767, 33938700.0, 90.1585),
        (1.0, 27.0, 1.62, 47.659, 34254700.0, 90.2376),
        (1.0, 27.0, 1.8, 47.7046, 34343300.0, 90.2364),
        (1.0, 27.0, 1.98, 47.7499, 34431400.0, 90.2353),
        (1.0, 125.0, 1.62, 44.1677, 33478700.0, 90.355),
        (1.0, 125.0, 1.8, 44.2131, 33567300.0, 90.3533),
        (1.0, 125.0, 1.98, 44.2583, 33655400.0, 90.3516),
        (1.15, -40.0, 1.62, 51.0856, 38808000.0, 90.1602),
        (1.15, -40.0, 1.8, 51.1313, 38907400.0, 90.1591),
        (1.15, -40.0, 1.98, 51.1767, 39006200.0, 90.1585),
        (1.15, 27.0, 1.62, 47.659, 39360700.0, 90.2376),
        (1.15, 27.0, 1.8, 47.7046, 39460100.0, 90.2358),
        (1.15, 27.0, 1.98, 47.7499, 39558900.0, 90.2347),
        (1.15, 125.0, 1.62, 44.1677, 38489900.0, 90.355),
        (1.15, 125.0, 1.8, 44.2132, 38589300.0, 90.3533),
        (1.15, 125.0, 1.98, 44.2584, 38688200.0, 90.3516),
    ] {
        let b = Bench::new();
        let data = b.0.join("five.data");
        b.run(&format!(
            "* Five transistor OTA
.model n nmos level=1 vto=0.45 kp={kn}u lambda=0.03
.model p pmos level=1 vto=-0.45 kp={kp}u lambda=0.03
Vdd vdd 0 {vdd}
Vin in 0 0.9 ac 1
Vref ref 0 0.9
Vb bias 0 0.65
M1 a in s 0 n w=10u l=1u
M2 out ref s 0 n w=10u l=1u
M3 a a vdd vdd p w=20u l=1u
M4 out a vdd vdd p w=20u l=1u
M5 s bias 0 0 n w=10u l=1u
Cload out 0 1p
.temp {t}
.control
ac dec 20 1 1G
let gain = db(v(out))
meas ac A0 find gain at=1
meas ac UGF when gain=0 fall=1
meas ac PM find vp(out) when gain=0 fall=1
let PM = 180 + $&PM * 180/pi
echo $&A0 $&UGF $&PM > {file}
quit
.endc
.end",
            kn = 150. * scale,
            kp = 70. * scale,
            file = data.display()
        ));
        let v = b.numbers("five.data");
        assert_eq!(v.len(), 3);
        assert!(
            (v[0] - gain).abs() < 0.1
                && (v[1] / ugf - 1.).abs() < 0.01
                && (v[2] - margin).abs() < 1.,
            "scale={scale} t={t} vdd={vdd} {v:?}"
        );
    }
}

#[test]
fn issue_1620_foreach_device_and_parameter_probes_are_bound_before_analysis() {
    let b = Bench::new();
    let deck = "device table
Vd d 0 1.8
Vg g 0 0.9
Rd d x 1k
M1 x g 0 0 nm w=10u l=1u
M2 x g 0 0 nm w=20u l=1u
.model nm nmos level=1 vto=0.5 kp=100u lambda=0.05
.control
op
foreach n m1 m2
  foreach p id gm gds
    print @{$n}[$p]
  end
end
tran 1n 10n
foreach n m1 m2
  let i = @{$n}[id]
  print i[3]
end
.endc
.end";
    let out = b.run(deck);
    let currents = printed(&out, "i[3]");
    assert_eq!(currents.len(), 2);
    for (name, current) in ["m1", "m2"].into_iter().zip(currents) {
        let id = printed(&out, &format!("@{name}[id]"))[0];
        assert!((current - id).abs() < 1e-12, "{out}");
        assert!(printed(&out, &format!("@{name}[gm]"))[0] > id, "{out}");
        assert!(printed(&out, &format!("@{name}[gds]"))[0] > 0., "{out}");
    }
}

#[test]
fn device_asks_and_complex_expressions_share_the_evaluator() {
    let b = Bench::new();
    b.run(
        "* resistor
V1 x 0 1 ac 1
R1 x 0 1k
.control
op
let amps=@r1[i]
echo $&amps > checks
alter @R1[r]=2k
op
let amps=@r1[i]
echo $&amps >> checks
ac lin 2 1 2
let z = (1 + j*2) * v(x)
let norm=real(z*conj(z))
let imaginary=imag(mean(z))
echo $&norm[0] $&imaginary >> checks
.endc
.end",
    );
    assert_eq!(b.numbers("checks"), [0.001, 0.0005, 5., 2.]);
}

impl Bench {
    fn fail(&self, deck: &str) -> String {
        let out = self
            .command(deck)
            .args(["-b", "bench.sp"])
            .output()
            .unwrap();
        assert!(!out.status.success(), "{out:?}");
        String::from_utf8(out.stderr).unwrap()
    }
}

#[test]
fn parameters_are_fallbacks_after_nodes_branches_and_control_variables() {
    let b = Bench::new();
    b.run(
        "* shadowing
.param vdd=1.8 out=0.9 n=0 v1=11 extra=23
V1 vdd 0 1 ac 1
R1 vdd out 1k
C1 out 0 1u
.control
let n=0
let out=42
while n < 2
op
let n=n+1
end
ac dec 10 1 100
let diff=maximum(abs(db(out/vdd)-db(v(out)/v(vdd))))
let branch=maximum(abs(v1-i(v1)))
echo $&diff $&branch $&n $&extra > check
wrdata o out
.endc
.end",
    );
    assert_eq!(b.numbers("check"), [0., 0., 2., 23.]);
    let data = b.numbers("o");
    assert_eq!(data.len(), 21 * 3);
    assert!((data[1] - 1.).abs() < 1e-4);
}

#[test]
fn alterations_skip_local_device_and_model_definitions() {
    let b = Bench::new();
    b.run(
        "* scope
.subckt local a b
R1 a 0 5k
.model dm d(is=1e-13)
D1 b 0 dm
.ends local
V1 x 0 1
V2 y 0 0.4
V3 a 0 1
V4 b 0 0.4
X1 a b local
R1 x 0 1k
.model dm d(is=1e-12)
D1 y 0 dm
.control
op
alter R1=1meg
altermod dm is=1e-11
op
let ratio=i(v2)/op1.i(v2)
let localr=i(v3)/op1.i(v3)
let locald=i(v4)/op1.i(v4)
let amps=-i(v1)
echo $&amps $&ratio $&localr $&locald > check
.endc
.end",
    );
    let v = b.numbers("check");
    assert_eq!(v[0], 1e-6);
    assert!((v[1] - 10.).abs() < 1e-3);
    assert_eq!(v[2..], [1., 1.]);
}

#[test]
fn cross_plot_vectors_keep_their_axis_and_reject_mixed_scales() {
    let b = Bench::new();
    let prefix = "* scales
V1 x 0 1
R1 x 0 1k
.control
dc V1 0 1 0.5
dc V1 10 12 1";
    b.run(&format!(
        "{prefix}
wrdata o dc1.v(x)
let saved=dc1.v(x)*2
destroy dc1
wrdata t saved
.endc
.end"
    ));
    assert_eq!(b.numbers("o"), [0., 0., 0.5, 0.5, 1., 1.]);
    assert_eq!(b.numbers("t"), [0., 0., 0.5, 1., 1., 2.]);
    for cmd in [
        "wrdata bad dc1.v(x) v(x)",
        "wrdata bad dc1.v(x)+v(x)",
        "setplot dc1\nmeas dc q find dc2.v(x) at=0.5",
    ] {
        let err = b.fail(&format!("{prefix}\n{cmd}\n.endc\n.end"));
        assert!(err.contains("incompatible vector scales"), "{err}");
        assert!(!b.0.join("bad").exists());
    }
}

#[test]
fn compound_phase_measurements_do_not_wrap_or_convert_twice() {
    let b = Bench::new();
    b.run(
        "* phase
V1 x 0 ac 1
R1 x y 1k
C1 y 0 1u
.control
ac lin 3 100 200
let pd=vp(y)*180/pi
meas ac ref find pd at=130
meas ac deg find vp(y)*180/pi at=130
meas ac shifted find ph(v(y))+360 at=130
meas ac mixed find vp(y)+ph(v(y)) at=130
echo $&ref $&deg $&shifted $&mixed > result
.endc
.end",
    );
    let v = b.numbers("result");
    assert_eq!(v[0], v[1]);
    assert!((v[2] - 360. - v[0].to_radians()).abs() < 1e-12);
    assert!((v[3] - 2. * v[0].to_radians()).abs() < 1e-12);
}

#[test]
fn reset_redraws_parameters_once_and_replays_across_worker_counts() {
    let b = Bench::new();
    for draw in ["agauss(1k,100,1)", "gauss(1k,0.1,1)"] {
        let run = |threads| {
            b.run(&format!(
                "* Monte Carlo
.param rv={draw}
V1 x 0 1 ac 1
R1 x 0 {{rv}}
.control
set num_threads={threads}
let run=0
while run < 3
reset
op
let const.amps=-i(v1)
ac lin 4 1 4
let acamps=-real(i(v1)[0])
echo $&amps $&acamps $&rv >> mc{threads}
let run=run+1
end
.endc
.end"
            ));
            let path = format!("mc{threads}");
            let data = b.numbers(&path);
            fs::remove_file(b.0.join(path)).unwrap();
            data
        };
        let v = run(1);
        assert_eq!(v.len(), 9);
        assert_eq!(
            v.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            run(4).iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
        for row in v.as_chunks::<3>().0 {
            assert_eq!(row[0], row[1]);
            assert!((row[0] * row[2] - 1.).abs() < 1e-14);
        }
        assert!(v[0] != v[3] && v[3] != v[6]);
    }
}

#[test]
fn sqrnoise_raw_units_follow_the_stored_plot_after_unset() {
    let b = Bench::new();
    for (source, input) in [("V1", "voltage"), ("I1", "current")] {
        b.run(&format!(
            "* divider noise
{source} x 0 dc 0 ac 1
R1 x y 1k
R2 y 0 1k
.control
set filetype=ascii
set sqrnoise
noise v(y) {source} lin 2 1k 2k
unset sqrnoise
write total.raw
setplot noise1
write density.raw
write in.raw inoise_spectrum
noise v(y) {source} lin 2 1k 2k
set sqrnoise
write default.raw
.endc
.end"
        ));
        let total = b.read("total.raw");
        let density = b.read("density.raw");
        assert!(
            total.contains("Plotname: Integrated Noise - V^2 or A^2"),
            "{total}"
        );
        assert!(density.contains("Plotname: Noise Spectral Density Curves - (V^2 or A^2)/Hz"));
        assert!(total.contains("onoise_total\tvoltage^2"));
        assert!(total.contains(&format!("inoise_total\t{input}^2")));
        assert!(density.contains("onoise_spectrum\tvoltage^2-density"));
        for raw in [density, b.read("in.raw")] {
            assert!(raw.contains(&format!("inoise_spectrum\t{input}^2-density")));
        }
        let default = b.read("default.raw");
        assert!(
            default.contains(&format!("inoise_total\t{input}\n")),
            "{default}"
        );
    }
}

#[test]
fn noise_exports_spectrum_by_name_and_active_totals_to_raw() {
    let b = Bench::new();
    let noise = "noise v(y) V1 lin 3 1 101";
    for (card, cmd) in [(String::new(), noise), (format!(".{noise}"), "run")] {
        b.run(&format!(
            "* noise
V1 x 0 ac 1
R1 x y 1k
{card}
.control
set filetype=ascii
{cmd}
wrdata spec noise1.onoise_spectrum
write n.raw
echo $&onoise_total $&inoise_total > total
setplot noise1
write s.raw
.endc
.end"
        ));
        let spectrum = b.numbers("spec");
        assert_eq!(
            spectrum.iter().step_by(2).copied().collect::<Vec<_>>(),
            [1., 51., 101.]
        );
        let raw = b.read("n.raw");
        assert!(
            raw.contains("Integrated Noise")
                && raw.contains("onoise_total")
                && raw.contains("inoise_total")
        );
        assert_eq!(
            raw.split_once("Values:")
                .unwrap()
                .1
                .split_whitespace()
                .skip(1)
                .map(|s| s.parse::<f64>().unwrap())
                .collect::<Vec<_>>(),
            b.numbers("total")
        );
        assert!(b.read("s.raw").contains("onoise_spectrum"));
    }
}

#[test]
fn issue_1633_dc_only_voltage_port_saves_the_drive_current() {
    both_modes(
        "loaded DC port
V1 in 0 dc 1 portnum 1 z0 50
R1 in 0 50
.control
op
print i(v1)
.endc
.end",
        |_, out| assert_eq!(printed(out, "i(v1)"), [-0.01]),
    );
}

#[test]
fn issue_1633_voltage_ports_save_the_drive_current_by_default() {
    both_modes(
        "loaded port
V1 in 0 dc 1 ac 1 portnum 1 z0 50
R1 in 0 50
.control
op
print i(v1)
wrdata current.txt i(v1)
.endc
.end",
        |b, out| {
            assert_eq!(printed(out, "i(v1)"), [-0.01]);
            assert_eq!(b.numbers("current.txt").last(), Some(&-0.01));
        },
    );
}

#[test]
fn hierarchical_current_aliases_read_the_saved_branch_in_each_plot() {
    let b = Bench::new();
    let deck = "hierarchical source current
V1 a 0 1
X1 a b cell
R9 b 0 1k
.subckt cell p q
R1 p m 1k
R2 m q 1k
Vs m n 0
R3 n 0 1k
.ends
.control
op
print i(v.x1.vs) v.x1.vs#branch
let k=i(v.x1.vs)
print k
set filetype=ascii
write branch.raw i(v.x1.vs)
dc V1 0 1 0.5
meas dc im max i(v.x1.vs)
tran 1n 2n
wrdata branch.txt i(v.x1.vs)
.endc
.end";
    let out = b.run(deck);
    for label in ["i(v.x1.vs)", "v.x1.vs#branch", "k", ".meas im"] {
        let line = out
            .lines()
            .find(|line| line.trim().starts_with(label))
            .unwrap_or_else(|| panic!("{out}"));
        let value: f64 = line.split_once('=').unwrap().1.trim().parse().unwrap();
        assert!((value - 0.0004).abs() < 1e-16, "{line}");
    }
    let raw = b.read("branch.raw");
    assert!(raw.contains("\ti(v.x1.vs)\tcurrent"), "{raw}");
    let last: f64 = raw.split_whitespace().last().unwrap().parse().unwrap();
    assert!((last - 0.0004).abs() < 1e-16);
    assert_eq!(
        b.numbers("branch.txt"),
        [0., 0.0004, 1e-9, 0.0004, 2e-9, 0.0004]
    );
    let bad = deck.replace("let k=i(v.x1.vs)", "let k=i(i.x1.vs)");
    assert!(b.fail(&bad).contains("unknown vector i(i.x1.vs)"));
}

#[test]
fn raw_expressions_keep_their_names_and_match_let_vectors() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0921/gain.sp");
    b.run(deck);
    let binary = fs::read(b.0.join("gain.raw")).unwrap();
    let start = binary.len() - 3 * 3 * 16;
    let header = std::str::from_utf8(&binary[..start]).unwrap();
    assert!(
        header.ends_with("\t1\tvdb(out)\tnotype\n\t2\tvp(out)\tnotype\nBinary:\n"),
        "{header}"
    );
    for row in binary[start..].as_chunks::<48>().0 {
        let sample = |i: usize| f64::from_le_bytes(row[i..i + 8].try_into().unwrap());
        let wrc = std::f64::consts::TAU * sample(0) * 1e-6;
        assert!((sample(16) + 10. * (1. + wrc * wrc).log10()).abs() < 1e-12);
        assert!((sample(32) + wrc.atan()).abs() < 1e-12);
    }

    let names = "vdb(out) vp(out) vm(out) vr(out) vi(out) db(v(out)) mag(v(out)) v(out)*2 v(out)/v(in) v(out)-v(in) -v(out) i(v1)*2 -out -i(V1)";
    let mut commands = format!("set filetype=ascii\nwrite gain.raw {names}\n");
    let mut labels = Vec::new();
    for (i, name) in names.split_whitespace().enumerate() {
        commands.push_str(&format!("let expr{i}={name}\n"));
        labels.push(format!("expr{i}"));
    }
    commands.push_str(&format!("write ref.raw {}", labels.join(" ")));
    b.run(&deck.replace("write gain.raw vdb(out) vp(out)", &commands));
    let raw = b.read("gain.raw");
    assert!(raw.contains("\t0\tfrequency\tfrequency\n"), "{raw}");
    for (i, name) in names.to_ascii_lowercase().split_whitespace().enumerate() {
        assert!(
            raw.contains(&format!("\t{}\t{name}\tnotype\n", i + 1)),
            "{raw}"
        );
    }
    assert_eq!(
        raw.split_once("Values:").unwrap().1,
        b.read("ref.raw").split_once("Values:").unwrap().1
    );
    b.run("* transient\nV1 a 0 2\nV2 b 0 1\n.control\ntran 1n 2n\nset filetype=ascii\nwrite d.raw v(a) - v(b) v(a,b)\n.endc\n.end");
    let raw = b.read("d.raw");
    assert!(raw.contains("\tv(a)-v(b)\tnotype\n"), "{raw}");
    assert!(raw.contains("\tv(a,b)\tvoltage\n"), "{raw}");
    assert_eq!(
        raw.split_once("Values:")
            .unwrap()
            .1
            .matches("1.0000000000000000e0")
            .count(),
        6
    );
    let err = b.fail(&deck.replace("gain.raw vdb(out) vp(out)", "bad.raw v(out)/0"));
    assert!(err.contains("non-finite"), "{err}");
    assert!(!b.0.join("bad.raw").exists());
}

#[test]
fn invalid_raw_labels_are_located_and_all_outputs_stay_unpublished() {
    let b = Bench::new();
    fs::write(b.0.join("a.raw"), "old").unwrap();
    for expr in [
        "v(y)*2 V(Y)*2",
        "-y -y",
        "-i(V1) -i(v1)",
        "vdb(y) VDB(y)",
        "db(v(y)) db(v(y))",
        "v(y) y",
    ] {
        let err = b.interrupted(
            &format!(
                "* write
V1 y 0 ac 1
.control
ac lin 2 1 2
write a.raw
echo yes > staged
write z.raw {expr}
.endc
.end"
            ),
            Some("a.raw"),
        );
        assert!(err.contains("bench.sp:7:") && err.contains("RAW"), "{err}");
        assert!(fs::read(b.0.join("a.raw")).unwrap().starts_with(b"Title: "));
        assert_eq!(b.read("staged"), "yes\n");
        assert!(!b.0.join("z.raw").exists());
    }
}

#[test]
fn foreach_splits_top_level_commas_only() {
    let b = Bench::new();
    b.run(
        "divider
V1 a 0 1
R1 a b 1k
R2 b 0 3k
.control
op
foreach n a,b
print v($n) >> nodes
end
foreach p v(a,b),v(b)
print $p >> probes
end
foreach r 1k, 3k
alter r2 = $r
op
print v(b) >> values
end
.endc
.end",
    );
    let readings = |file| {
        b.read(file)
            .lines()
            .map(|line| {
                line.split_once('=')
                    .unwrap()
                    .1
                    .trim()
                    .parse::<f64>()
                    .unwrap()
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(readings("nodes"), [1., 0.75]);
    assert_eq!(readings("probes"), [0.25, 0.75]);
    assert_eq!(readings("values"), [0.5, 0.75]);
}

#[test]
fn issue_1622_set_removes_value_quotes_before_substitution() {
    let b = Bench::new();
    let out = b.run(
        r#"saved plot
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.control
op
set first = "$curplot" g = "$&v(out)"
alter r2 = 3k
op
let delta = v(out) - {$first}.v(out)
let twice = $g*2
print delta twice
setplot $first
print v(out)
wrdata {$first}_x.txt v(out)
.endc
.end"#,
    );
    assert_eq!(printed(&out, "delta"), [0.25]);
    assert_eq!(printed(&out, "twice"), [1.]);
    assert_eq!(printed(&out, "v(out)"), [0.5]);
    assert_eq!(b.numbers("op1_x.txt").last(), Some(&0.5));
}

#[test]
fn plot_variables_unitvec_and_foreach_filenames() {
    let b = Bench::new();
    b.run(
        "* variables
V1 y 0 1
.control
set curplot=new
set results=$curplot
let run=0
let samples=unitvec(3)
while run < 3
set run=$&run
let samples[$run]=samples[$run]+run
let run=run+1
echo $run $&run >> runs
end
op
foreach f a b
wrdata out_$f.dat $results.samples
end
.endc
.end",
    );
    assert_eq!(b.numbers("runs"), [0., 1., 1., 2., 2., 3.]);
    for f in ["a", "b"] {
        assert_eq!(b.numbers(&format!("out_{f}.dat")), [0., 1., 1., 2., 2., 3.]);
    }
    let outside = Bench::new();
    let err = b.fail(&format!(
        "* path\nV1 y 0 1\n.control\nop\nforeach f {}\nwrdata $f/bad v(y)\nend\n.endc\n.end",
        outside.0.display()
    ));
    assert!(
        err.contains("outside") && !outside.0.join("bad").exists(),
        "{err}"
    );
}

#[test]
fn issue_1621_ac_sensitivity_uses_frequency_for_expressions_and_wrdata() {
    let b = Bench::new();
    let out = b.run(
        "AC sensitivity
V1 in 0 dc 1 ac 1
R1 in out 1k
C1 out 0 1n
R2 out 0 3k
.control
sens v(out) ac lin 2 10k 20k
let khz = frequency/1k
print khz
set wr_vecnames
wrdata sens.txt r1
.endc
.end",
    );
    assert_eq!(printed(&out, "khz"), [10., 20.]);
    let data = b.read("sens.txt");
    let header = data.lines().next().unwrap();
    assert_eq!(
        header.split_whitespace().collect::<Vec<_>>(),
        ["frequency", "r1", "r1"]
    );
}

#[test]
fn continuous_phase_unwraps_and_echo_treats_parens_as_text() {
    let b = Bench::new();
    b.run(
        "* functions
V1 x 0 1
.control
$ a comment
echo foo( > file
dc V1 -1 1 1
set units=degrees
let angles=cph(-1-j*v(x))
let a=sgn(0)
let b=imag(sqrt(-4))
let c=avg(v(x))
echo $&angles[0] $&angles[2] $&a $&b $&c[1] > values
.endc
.end",
    );
    assert_eq!(b.read("file"), "foo(\n");
    assert_eq!(b.numbers("values"), [135., 225., 0., 2., -0.5]);
    assert!(b
        .fail("* bad\n.control\n$var command\n.endc\n.end")
        .contains("bench.sp:3:"));
}

#[test]
fn ac_phase_thresholds_use_the_selected_unit_even_in_diagnostics() {
    let b = Bench::new();
    let rc = "* phase\nV1 in 0 AC 1\nR1 in out 1k\nC1 out 0 159.15494309p";
    let cards =
        ".ac lin 3 0.5meg 1.5meg\n.meas ac p find vp(out) at=1meg\n.meas ac w when vp(out)=-45";
    let deck = format!("{rc}\n{cards}\n.end");
    let direct = success(b.command(&deck).arg("bench.sp").output().unwrap());
    assert!(
        direct.contains("p = -4.50000000e1") && direct.contains("w = 1.00000000e6"),
        "{direct}"
    );
    let batch = b.command(&deck).args(["-b", "bench.sp"]).output().unwrap();
    assert_eq!(batch.status.code(), Some(5));
    let err = String::from_utf8(batch.stderr).unwrap();
    assert!(err.contains("WHEN vp(out)=-45 rad"), "{err}");
    let rad = b.run(&deck.replace("-45", "-0.7853981633974483"));
    assert!(
        rad.contains("p = -7.85398163e-1") && rad.contains("w = 1.00000000e6"),
        "{rad}"
    );
    let commands = cards
        .lines()
        .map(|line| &line[1..])
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(
        b.run(&format!(
            "{rc}\n.control\nset units=degrees\n{commands}\n.endc\n.end"
        )),
        direct
    );
}

#[test]
fn control_sample_limit_precedes_large_transient_allocation() {
    let b = Bench::new();
    let err = b.fail("* limit\nV1 x 0 1\n.control\nwhile 1\ntran 1n 10m\nend\n.endc\n.end");
    assert!(
        err.contains("control sample limit exceeded") && err.contains("8000000"),
        "{err}"
    );
    let deck = "* limit\nV1 x 0 1\n.control\ntran 1n 10m\nmeas tran m max v(x)\n.endc\n.end";
    let err = b.interrupted(deck, None);
    assert!(
        err.contains("control output byte limit exceeded") && err.contains("134217728"),
        "{err}"
    );
    let report = b
        .command(deck)
        .args(["bench.sp", "-o", "full.json"])
        .output()
        .unwrap();
    assert_eq!(report.status.code(), Some(3));
    assert!(String::from_utf8(report.stderr)
        .unwrap()
        .contains("control sample limit exceeded"));
}

#[test]
fn issue_1624_bare_destroy_after_destroy_all_preserves_const() {
    both_modes(
        "constant plot
V1 in 0 1
.control
let kept=42
op
destroy all
destroy
echo $curplot
print kept
.endc
.end",
        |_, out| {
            assert!(out.lines().any(|line| line == "const"), "{out}");
            assert_eq!(printed(out, "kept"), [42.]);
        },
    );
}

#[test]
fn issue_1624_destroy_const_preserves_op_and_the_fallback_plot() {
    both_modes(
        "constant plot
V1 in 0 1
.control
let kept=42
op
destroy const
echo $curplot
print v(in)
destroy all
echo $curplot
print kept
.endc
.end",
        |_, out| {
            assert!(out.lines().any(|line| line == "op1"), "{out}");
            assert_eq!(printed(out, "v(in)"), [1.]);
            assert!(out.lines().any(|line| line == "const"), "{out}");
            assert_eq!(printed(out, "kept"), [42.]);
        },
    );
}

#[test]
fn issue_1624_destroy_selects_the_newest_remaining_plot() {
    both_modes(
        "divider
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.control
op
alter r2=3k
op
setplot new
destroy
print v(out)
destroy op2
print v(out)
wrdata prior.txt v(out)
destroy
echo $curplot
.endc
.end",
        |b, out| {
            assert_eq!(printed(out, "v(out)"), [0.75, 0.5]);
            assert_eq!(b.numbers("prior.txt").last(), Some(&0.5));
            assert!(out.lines().any(|line| line == "const"), "{out}");
        },
    );
}

#[test]
fn destroy_releases_live_vectors_but_preserves_batch_outputs() {
    let b = Bench::new();
    let out = b.run(
        "* bounded live data
V1 x 0 1
.control
let count=0
while count < 81
tran 1n 2n
let scratch=vector(100000)
destroy
let count=count+1
end
.endc
.end",
    );
    assert_eq!(out.matches("3 points").count(), 81);
    let raw = fs::read(b.0.join("bench.raw")).unwrap();
    assert_eq!(raw.windows(7).filter(|s| *s == b"Title: ").count(), 81);
}

#[test]
fn control_native_tran_readings_and_raw_match_deck_run() {
    let b = Bench::new();
    let rc = "* grid\nV1 a 0 sin(0 1 1k)\nR1 a b 1k\nC1 b 0 1n";
    let measure = "meas tran peak max v(b)";
    let expected = b.run(&format!("{rc}\n.tran 1n 10u\n.{measure}\n.end"));
    let raw = fs::read(b.0.join("bench.raw")).unwrap();
    for (card, cmd) in [("", "tran 1n 10u"), (".tran 1n 10u", "run")] {
        let deck = format!("{rc}\n{card}\n.control\n{cmd}\n{measure}\n.endc\n.end");
        assert_eq!(
            success(b.command(&deck).arg("bench.sp").output().unwrap()),
            expected
        );
        assert_eq!(b.run(&deck), expected);
        assert!(fs::read(b.0.join("bench.raw")).unwrap() == raw);
    }
}

#[test]
fn issue_1469_alter_respects_grouped_source_terminals() {
    let b = Bench::new();
    for (spec, edit, expected) in [
        ("AC 1 SIN(0 1 1meg)", "= 3", [1.5, 0.5]),
        ("1", "= 3", [1.5, 0.]),
        ("1 AC 1", "= 3", [1.5, 0.5]),
        ("AC 1", "ac = 3", [0., 1.5]),
    ] {
        b.run(&format!(
            "* grouped terminals
V1 (in 0) {spec}
Vref ref 0 AC 1
R1 in out 1k
R2 out 0 1k
.control
alter v1 {edit}
op
ac lin 1 1k 1k
let bias=op1.v(out)
let mag=vm(out)
echo $&bias $&mag[0] > source
.endc
.end"
        ));
        assert_eq!(b.numbers("source"), expected, "{spec}");
    }
}

#[test]
fn issue_1462_alter_preserves_bare_ac_neighbors_and_pat() {
    let b = Bench::new();
    for (spec, edit, expected) in [
        ("dc 0 ac sin(0 1 1meg)", "ac = 3", [0., 3., 2.]),
        ("AC SIN (0.2 1 1meg)", "ac = 3", [0.2, 3., 2.]),
        ("ac dc 1", "ac = 3", [1., 3., 0.]),
        ("dc 1 ac", "ac = 3", [1., 3., 0.]),
        ("dc 0 ac 1 sin(0 1 1meg)", "ac = 3", [0., 3., 2.]),
        ("PAT(1 0 0 1n 1n 0.1u b1010)", "= 0.3", [0.3, 0., 1.]),
    ] {
        b.run(&format!(
            "* source clauses
V1 x 0 {spec}
Vref ref 0 AC 1
R1 x 0 1k
.control
alter v1 {edit}
op
ac lin 1 1k 1k
let mag=vm(x)
tran 10n 4u
let bias=op1.v(x)
let swing=maximum(v(x))-minimum(v(x))
echo $&bias $&ac1.mag[0] $&swing > source
.endc
.end"
        ));
        assert_eq!(b.numbers("source"), expected, "{spec}");
    }
}

#[test]
fn issue_1462_alter_finds_clauses_after_source_options() {
    let b = Bench::new();
    fs::write(b.0.join("w.txt"), "0 0\n1n 1\n2n 0\n").unwrap();
    for (spec, edit, expected) in [
        ("PWL file=w.txt AC 1", "ac = 3", [0., 3., 1.]),
        ("PWL(0 0 1n 1) r=0 AC 1", "ac = 3", [0., 3., 1.]),
        ("SIN(0 1 250meg) Rser=1 DC 0.2", "= 3", [3., 0., 2.]),
        ("PWL file=w.txt", "= 3", [3., 0., 1.]),
        ("PWL file=w.txt", "ac = 3", [0., 3., 1.]),
    ] {
        // Defer FILE binding until the selected card has been edited.
        b.run(&format!(
            "* edit mixed source clauses
.if 1
V1 x 0 {spec}
.endif
Vref ref 0 AC 1
.control
alter v1 {edit}
op
ac lin 1 1k 1k
let mag=vm(x)
tran 0.1n 4n
let bias=op1.v(x)
let swing=maximum(v(x))-minimum(v(x))
echo $&bias $&ac1.mag[0] $&swing > source
.endc
.end"
        ));
        assert_eq!(b.numbers("source"), expected, "{spec}");
    }
}

#[test]
fn issue_1632_alter_keeps_source_clauses_before_port_options() {
    for spec in ["portnum 1 z0 50", "noise=off Z0=50 portnum=1", "portnum 1"] {
        both_modes(
            &format!(
                "loaded port
V1 in 0 {spec}
R1 in 0 50
.control
alter v1=2
op
print v(in)
alter @v1[ac]=2
ac lin 1 1k 1k
print vm(in)
alter @v1[z0]=150
op
print v(in)
.endc
.end"
            ),
            |_, out| {
                assert_eq!(printed(out, "v(in)"), [1., 0.5], "{spec}");
                assert_eq!(printed(out, "vm(in)"), [1.], "{spec}");
            },
        );
    }
}

#[test]
fn alter_preserves_source_clauses() {
    let b = Bench::new();
    for spec in ["dc=1", "ac 1 dc 5", "PULSE (0 1 1n 1n 1n 10n 20n)"] {
        b.run(&format!(
            "* source
V1 x 0 {spec}
R1 x 0 1k
.control
alter V1=3
op
alter V1 ac=2
ac lin 2 1 2
let dcval=op1.v(x)
let mag=vm(x)
echo $&dcval $&mag[0] > source
.endc
.end"
        ));
        assert_eq!(b.numbers("source"), [3., 2.], "{spec}");
    }
}

#[test]
fn raw_let_vectors_keep_their_own_names_and_types() {
    let b = Bench::new();
    b.run(
        "* derived
V1 x 0 ac 1
.control
set filetype=ascii
ac lin 2 1 2
let gain=db(v(x))
write f.raw gain v(x)
set appendwrite
write f.raw v(x)
.endc
.end",
    );
    let raw = b.read("f.raw");
    assert!(raw.contains("\tgain\tnotype\n") && !raw.contains("v(gain)"));
    assert_eq!(raw.matches("Plotname: AC Analysis").count(), 2);
}

#[test]
fn monte_carlo_braces_delimit_dynamic_names() {
    let b = Bench::new();
    b.run(
        "* MC
V1 x 0 1
.control
let run=0
op
set run=$&run
set dt=$curplot
let out{$run}={$dt}.v(x)
echo $&out0 > result
.endc
.end",
    );
    assert_eq!(b.numbers("result"), [1.]);
}

#[test]
fn operating_point_vectors_export_the_owning_bias() {
    let b = Bench::new();
    b.run(
        "* bias
V1 x 0 1
R1 x 0 1k
.control
op
alter V1=2
op
wrdata first op1.i(v1)
let ratio=i(v1)/op1.i(v1)
echo $&ratio > check
.endc
.end",
    );
    assert_eq!(b.numbers("first"), [1., -0.001]);
    assert_eq!(b.numbers("check"), [2.]);
}

#[test]
fn repeated_small_transients_hit_the_total_plot_limit() {
    let b = Bench::new();
    let err = b.interrupted(
        "* bounded\nV1 x 0 1\n.control\nwhile 1\ntran 1n 2n\nend\n.endc\n.end",
        Some("bench.raw"),
    );
    assert!(
        err.contains("control plot limit exceeded (4097 > 4096)"),
        "{err}"
    );
    assert!(fs::read(b.0.join("bench.raw"))
        .unwrap()
        .starts_with(b"Title: "));
}

fn printed(output: &str, name: &str) -> Vec<f64> {
    let values = output
        .lines()
        .filter_map(|line| line.trim().split_once(" = "))
        .filter(|(key, _)| *key == name)
        .flat_map(|(_, text)| text.split(','))
        .map(|s| s.parse().unwrap())
        .collect::<Vec<_>>();
    assert!(!values.is_empty(), "missing {name} in {output}");
    values
}

#[test]
fn issue_894_hyperbolic_functions_keep_both_ac_components() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0894/control.sp");
    for units in ["degrees", "radians"] {
        let out = b.run(&deck.replace("let z=", &format!("set units={units}\nlet z=")));
        for (builtin, reference) in [("s1", "s2"), ("c1", "c2"), ("t1", "t2")] {
            let actual = printed(&out, builtin);
            assert_eq!(actual.len(), 2);
            for (a, b) in actual.iter().zip(printed(&out, reference)) {
                assert!((a - b).abs() < 1e-14, "{out}");
            }
        }
        let large = printed(&out, "tanh(1000+j)");
        assert!((large[0] - 1.).abs() < 1e-14 && large[1].abs() < 1e-14);
    }
}

#[test]
fn issue_1396_only_reached_options_apply_to_each_control_program() {
    let divider = "divider\nV1 a 0 1\nR1 a b 1k\nR2 b 0 1k";
    for (script, expected) in [
        ("let q=0\nif q\noption rshunt=1k\nend", 0.5),
        (
            "let q=1\nif q<2\noption rshunt=100\nelse\noption rshunt=1k\nend",
            1. / 12.,
        ),
        ("let n=0\nwhile n>5\noption rshunt=500\nlet n=n+1\nend", 0.5),
    ] {
        let deck = format!("{divider}\n.control\n{script}\nop\nprint v(b)\n.endc\n.end");
        both_modes(&deck, |_, out| assert_eq!(printed(out, "v(b)"), [expected]));
    }
    let base = ".control\noption rshunt=100\nop\nprint v(b)\n.endc";
    let empty = format!("{divider}\n.op\n{base}\n.alter\nR2 b 0 3k\n.control\n.endc\n.end");
    both_modes(&empty, |_, out| {
        assert_eq!(printed(out, "v(b)"), [1. / 12.]);
        assert_eq!(out.matches("op  1 point").count(), 2, "{out}");
    });
    // An unreachable local block leaves both the base commands and their
    // 100 ohm shunt in force for the changed 3k load.
    let skipped = format!(
        "{divider}\n{base}\n.alter\nR2 b 0 3k\n.if 0\n.control\noption rshunt=1k\nop\nprint v(b)\n.endc\n.endif\n.end"
    );
    both_modes(&skipped, |_, out| {
        let values = printed(out, "v(b)");
        assert_eq!(values.len(), 2, "{out}");
        assert!((values[0] - 1. / 12.).abs() < 1e-14, "{out}");
        assert!((values[1] - 3. / 34.).abs() < 1e-14, "{out}");
    });
    for (options, expected) in [("", 0.75), ("option rshunt=1k", 3. / 7.)] {
        let local = format!(".control\n{options}\nop\nprint v(b)\n.endc");
        for block in [local.clone(), format!(".if 1\n{local}\n.endif")] {
            let deck = format!("{divider}\n{base}\n.alter\nR2 b 0 3k\n{block}\n.end");
            both_modes(&deck, |_, out| {
                let values = printed(out, "v(b)");
                assert_eq!(values.len(), 2, "{out}");
                assert!((values[0] - 1. / 12.).abs() < 1e-14, "{out}");
                assert!((values[1] - expected).abs() < 1e-14, "{out}");
            });
        }
    }
}

#[test]
fn issue_1398_guarded_scripts_follow_step_and_alter_order() {
    let deck = "guarded program
.param debug=0
V1 a 0 1
R1 a b 1k
R2 b 0 1k
.if (debug==1)
.control
alter r2=3k
op
print v(b)
.endc
.endif
.op";
    for axis in [".alter\n.param debug=1", ".step param debug list 0 1"] {
        both_modes(&format!("{deck}\n{axis}\n.end"), |_, out| {
            assert_eq!(printed(out, "v(b)"), [0.75]);
            assert_eq!(out.matches("op  1 point").count(), 2, "{out}");
        });
    }
    // The implicit point must see the original R2, even when revisiting
    // an earlier arm. Both visits must survive in the same output file.
    for (points, expected) in [
        ("1 0", vec![(1, 0.75), (0, 0.5)]),
        ("0 1 0", vec![(0, 0.5), (1, 0.75), (0, 0.5)]),
    ] {
        let b = Bench::new();
        success(
            b.command(&format!("{deck}\n.step param debug list {points}\n.end"))
                .args(["bench.sp", "-o", "points.csv"])
                .output()
                .unwrap(),
        );
        let csv = b.read("points.csv");
        let mut rows = csv.lines();
        assert_eq!(rows.next(), Some("debug,v(a),v(b),i(v1)"));
        let points = rows
            .map(|row| {
                let mut cells = row.split(',');
                (
                    cells.next().unwrap().parse::<i32>().unwrap(),
                    cells.nth(1).unwrap().parse::<f64>().unwrap(),
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(points, expected, "{csv}");
    }
    let arms = deck.replace(
        ".endif\n.op",
        ".else\n.control\nalter r2=9k\nop\nprint v(b)\n.endc\n.endif",
    );
    for axis in [
        ".step param debug list 0 1 0",
        ".alter\n.param debug=1\n.alter\n.param debug=0",
    ] {
        both_modes(&format!("{arms}\n{axis}\n.end"), |_, out| {
            assert_eq!(printed(out, "v(b)"), [0.9, 0.75, 0.9]);
        });
    }
}

#[test]
fn issue_1398_unscripted_points_use_the_original_model_after_altermod() {
    let deck = "guarded model edit
.param debug=0
V1 x 0 0.4
D1 x 0 dm
.model dm d(is=1e-12)
.if (debug==1)
.control
altermod dm is=1e-11
op
.endc
.endif
.op
.step param debug list 0 1 0
.end";
    let b = Bench::new();
    success(
        b.command(deck)
            .args(["bench.sp", "-o", "points.csv"])
            .output()
            .unwrap(),
    );
    let csv = b.read("points.csv");
    let mut rows = csv.lines();
    assert_eq!(rows.next(), Some("debug,v(x),i(v1)"));
    let currents: Vec<f64> = rows
        .map(|row| row.rsplit_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(currents.len(), 3, "{csv}");
    assert!((currents[1] / currents[0] - 10.).abs() < 1e-3, "{csv}");
    assert_eq!(currents[2], currents[0], "{csv}");
}

#[test]
fn issue_1399_guarded_analysis_cards_share_one_control_sweep() {
    for (kind, first, second, expected) in [
        ("dc", ".dc v1 0 1 0.5", ".dc v1 0 0.5 0.25", [0.75, 0.25]),
        ("tran", ".tran 1n 2n", ".tran 2n 4n", [0.75, 0.5]),
    ] {
        let deck = format!(
            "guarded {kind}
.param k=1
V1 a 0 1
R1 a b 1k
R2 b 0 {{3k/k}}
.step param k list 1 3
.if (k>2)
{second}
.else
{first}
.endif
.control
run
meas {kind} m max v(b)
print m
wrdata w.txt v(b)
.endc
.end"
        );
        both_modes(&deck, |b, out| {
            assert_eq!(printed(out, "m"), expected);
            assert_eq!(printed(out, ".meas m"), expected);
            let rows = b.numbers("w.txt");
            assert_eq!(rows.len(), 12);
            assert_eq!([rows[5], rows[11]], expected);
        });
        // Revisit the first arm, with a second same-kind card in each
        // selection. Only the last analysis of each point is current.
        let repeated = deck
            .replace("list 1 3", "list 1 3 1")
            .replace(".if (k>2)", &format!("{first}\n.if (k>2)"));
        both_modes(&repeated, |b, out| {
            assert_eq!(printed(out, "m"), [expected[0], expected[1], expected[0]]);
            assert_eq!(b.numbers("w.txt").len(), 18);
        });
    }
}

#[test]
fn issue_1399_shared_run_keeps_ac_current_when_only_one_arm_has_tran() {
    for (grid, expected) in [("1 3", [1.5, 1.5, 1., 1.]), ("3 1", [1., 1., 1.5, 1.5])] {
        let deck = format!(
            "unequal ac arms
.param k=1
V1 a 0 dc 1 ac 2
R1 a b 1k
R2 b 0 {{3k/k}}
.step param k list {grid}
.if (k>2)
.tran 2n 4n
.ac lin 2 300 400
.else
.ac lin 2 100 200
.endif
.control
run
meas tran peak max v(b)
print real(v(b))
.endc
.end"
        );
        both_modes(&deck, |_, out| {
            assert_eq!(printed(out, ".meas peak"), [0.5]);
            assert_eq!(printed(out, "real(v(b))"), expected);
        });
    }
}

#[test]
fn issue_1399_shared_run_pairs_the_last_tran_in_unequal_arms() {
    // The ramp reaches 0.5 V on the extra transient, 1.5 V and 2 V
    // on the two final transients. Only the latter belong to the sweep.
    for (grid, peaks, times) in [
        ("1 3", [1.5, 2.], [0., 1e-9, 2e-9, 0., 2e-9, 4e-9]),
        ("3 1", [2., 1.5], [0., 2e-9, 4e-9, 0., 1e-9, 2e-9]),
    ] {
        let deck = format!(
            "unequal tran arms
.param k=1
V1 a 0 pwl(0 0 4n 4)
R1 a b 1k
R2 b 0 {{3k/k}}
.step param k list {grid}
.if (k>2)
.tran 1n 1n
.tran 2n 4n
.else
.tran 1n 2n
.endif
.control
run
meas tran peak max v(b)
print time
.endc
.end"
        );
        both_modes(&deck, |_, out| {
            assert_eq!(printed(out, ".meas peak"), peaks);
            assert_eq!(printed(out, "time"), times);
        });
    }
}

#[test]
fn issue_1399_shared_run_keeps_the_transient_current_after_four() {
    let deck = "guarded Fourier analysis
.param k=1
V1 a 0 sin(0 1 1meg)
R1 a b 1k
R2 b 0 {3k/k}
.step param k list 1 3 1
.if (k>2)
.tran 25n 2u
.else
.tran 10n 2u
.endif
.four 1meg v(b)
.control
run
meas tran peak max v(b)
print time[1]
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "h1(v(b))"), [0.75, 0.5, 0.75]);
        assert_eq!(printed(out, ".meas peak"), [0.75, 0.5, 0.75]);
        assert_eq!(printed(out, "time[1]"), [10e-9, 25e-9, 10e-9]);
    });
}

#[test]
fn issue_1399_guarded_run_preserves_plot_and_raw_order_across_kinds() {
    let deck = "guarded tran and ac
.param k=1
V1 a 0 dc 1 ac 2
R1 a b 1k
R2 b 0 {3k/k}
.step param k list 1 3 1
.if (k>2)
.tran 2n 4n
.ac lin 2 300 400
.else
.tran 1n 2n
.ac lin 2 100 200
.endif
.control
run
meas tran peak max v(b)
print real(v(b))
setplot tran3
print v(b)
setplot ac2
print frequency
setplot tran2
print time
.endc
.end";
    both_modes(deck, |_, out| {
        // run leaves the last AC sweep current, including after meas tran.
        assert_eq!(printed(out, ".meas peak"), [0.75, 0.5, 0.75]);
        assert_eq!(printed(out, "real(v(b))"), [1.5, 1.5, 1., 1., 1.5, 1.5]);
        assert_eq!(printed(out, "v(b)"), [0.75; 3]);
        assert_eq!(printed(out, "frequency"), [300., 400.]);
        assert_eq!(printed(out, "time"), [0., 2e-9, 4e-9]);
    });
    let b = Bench::new();
    b.run(deck);
    let bytes = fs::read(b.0.join("bench.raw")).unwrap();
    let raw = String::from_utf8_lossy(&bytes);
    let kinds: Vec<_> = raw
        .lines()
        .filter_map(|line| line.strip_prefix("Plotname: "))
        .collect();
    assert_eq!(kinds, ["Transient Analysis", "AC Analysis"].repeat(3));
}

#[test]
fn issue_1623_option_values_expand_at_each_execution() {
    let b = Bench::new();
    let deck = "divider
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.control
foreach r 1k 2k
  option rshunt=$r
  op
  print v(out)
end
let g = 1k
options rshunt=$&g
op
print v(out)
reset
foreach mode trap gear
  foreach r 1e-3 1e-5
    option method=$mode reltol=$r
    tran 1u 10u
    meas tran m max v(out)
    print m
  end
end
.endc
.end";
    let out = b.run(deck);
    assert_eq!(printed(&out, "v(out)"), [1. / 3., 0.4, 1. / 3.]);
    assert_eq!(printed(&out, "m"), [0.5; 4]);
    let err = b.fail(&deck.replace("trap gear", "invalid"));
    assert!(
        err.contains("unsupported transient method invalid"),
        "{err}"
    );
}

#[test]
fn issue_909_reset_restores_deck_temperature_and_shunt() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0909/control.sp");
    for command in ["set temp=127", "option temp=127"] {
        for (base, expected) in [("", 1.), (".temp 77", 1.2)] {
            let out = b.run(
                &deck
                    .replace(".control", &format!("{base}\n.control"))
                    .replace("set temp=127", command),
            );
            let values = printed(&out, "v(out)");
            assert_eq!(values.len(), 3);
            assert!((values[0] - expected).abs() < 1e-14, "{out}");
            assert!((values[1] - 4. / 3.).abs() < 1e-14, "{out}");
            assert_eq!(values[0], values[2]);
        }
    }
    let deck = deck.replace("op\nprint v(out)\nset temp=127", "option rshunt=1k");
    for (base, expected) in [("", 1.), (".options rshunt=2k", 0.8)] {
        let out = b.run(&deck.replace(".control", &format!("{base}\n.control")));
        let values = printed(&out, "v(out)");
        assert_eq!(values.len(), 2);
        assert!((values[0] - 2. / 3.).abs() < 1e-14, "{out}");
        assert!((values[1] - expected).abs() < 1e-14, "{out}");
    }
}

#[test]
fn issue_926_nested_dc_keeps_inner_and_outer_axes_in_one_plot() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0926/control.sp");
    let original = "dc V1 1 2 1 R2 3k 1k -1k";
    for (command, axis, count, peak) in [
        (original, "res-outer", 6, 1.5),
        ("dc R2 1k 3k 1k V1 1 2 1", "v(v-outer)", 6, 1.5),
        ("dc V1 1 2 1 temp 27 127 100", "temp-outer", 4, 1.),
        ("dc R2 1k 3k 1k temp 27 127 100", "temp-outer", 6, 1.5),
    ] {
        let deck = deck.replace("R1 in out 1k", "R1 in out 1k tc1=0.01");
        for analysis in [
            format!(".control\n{command}"),
            format!(".{command}\n.control\nrun"),
        ] {
            let out = b.run(&deck.replace(&format!(".control\n{original}"), &analysis));
            assert_eq!(printed(&out, "length(v(out))"), [count as f64]);
            assert_eq!(printed(&out, "maximum(v(out))"), [peak]);
            assert!(out.contains(&format!("dc  {count} points")), "{out}");
            let raw = b.read("nested.raw");
            assert!(
                raw.contains(axis) && raw.contains(&format!("No. Points: {count}")),
                "{raw}"
            );
            assert_eq!(raw.matches("Plotname:").count(), 1);
            let rows = b.numbers("nested.dat");
            assert_eq!(rows.len(), 4 * count);
            if command == original {
                assert_eq!(
                    rows.iter().step_by(4).copied().collect::<Vec<_>>(),
                    [1., 2., 1., 2., 1., 2.]
                );
                assert_eq!(
                    rows[1..].iter().step_by(4).copied().collect::<Vec<_>>(),
                    [3000., 3000., 2000., 2000., 1000., 1000.]
                );
            }
        }
    }
    let stepped = deck.replace(".control", ".param k=1\n.step param k list 1 2\n.control");
    let out = success(
        b.command(&stepped)
            .args(["bench.sp", "--json"])
            .output()
            .unwrap(),
    );
    let report = json::parse(&out);
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 2);
    for (run, k) in runs.iter().zip([1., 2.]) {
        assert_eq!(run["coordinates"]["k"].number(), k);
        assert_eq!(run["points"].number(), 6.);
        assert_eq!(run["table"]["rows"].array().len(), 6);
    }
    assert_eq!(b.read("nested.raw").matches("Plotname:").count(), 2);
    // Implicit RAW output must replace the file on the first curve.
    success(
        b.command(deck)
            .args(["-b", "-r", "nested.raw", "bench.sp"])
            .output()
            .unwrap(),
    );
    assert_eq!(b.read("nested.raw").matches("Plotname:").count(), 1);
    b.run(&deck.replace(original, &format!("{original} monte=2")));
    let raw = b.read("nested.raw");
    for trial in 0..2 {
        assert!(raw.contains(&format!("Title: Zams run {trial} monte={trial}")));
    }
    assert_eq!(raw.matches("No. Points: 6").count(), 2);
}

#[test]
fn issue_952_tran_limits_follow_current_control_bindings() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0952/control.sp");
    let out = b.run(deck);
    for (name, value) in [
        ("t_copy", 2e-7),
        ("t_node", 2e-7),
        ("v_node", 0.1),
        ("lo", 0.1),
        ("again", 8e-7),
    ] {
        assert_eq!(printed(&out, &format!(".meas {name}")), [value], "{out}");
    }
}

#[test]
fn issue_954_all_includes_let_vectors_and_respects_saves() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0954/control.sp");
    for (save, signals, width) in [("", "v(a) i(v1) p", 4), (".save v(a)", "v(a) p", 3)] {
        let out = b.run(&deck.replace(".control", &format!("{save}\n.control")));
        assert_eq!(printed(&out, "time").len(), 3);
        assert_eq!(printed(&out, "v(a)").len(), 3);
        assert_eq!(printed(&out, "p").last(), Some(&2.));
        assert!(!out.contains("gone"));
        for file in ["o1.raw", "o2.raw", "o5.raw"] {
            let raw = b.read(file);
            assert!(raw.contains(&format!("No. Variables: {width}")), "{raw}");
            assert_eq!(raw.matches("\tp\tnotype").count(), 1);
            assert_eq!(raw.contains("i(v1)"), save.is_empty());
            assert!(!raw.contains("gone"));
        }
        let data = b.read("o4.txt");
        assert!(data.starts_with(&format!("time {signals}\n")), "{data}");
        assert_eq!(
            data.split_whitespace()
                .last()
                .unwrap()
                .parse::<f64>()
                .unwrap(),
            2.
        );
    }
}

fn both_modes(deck: &str, check: impl Fn(&Bench, &str)) {
    for flags in [&[][..], &["-b"]] {
        let b = Bench::new();
        let out = success(
            b.command(deck)
                .args(flags)
                .arg("bench.sp")
                .output()
                .unwrap(),
        );
        check(&b, &out);
    }
}

#[test]
fn issue_2126_repeated_measurements_keep_every_metric_in_order() {
    let b = Bench::new();
    for (times, code, expected) in [
        ("2u 1u 3u", 0, &[Some(2.), Some(1.), Some(3.)][..]),
        ("9u 3u", 5, &[None, Some(3.)][..]),
    ] {
        let deck = format!(
            "ramp
V1 x 0 pwl(0 0 4u 4)
.control
tran 10n 4u
foreach t {times}
meas tran g find v(x) at=$t
end
.endc
.end"
        );
        for flags in [&[][..], &["-b"]] {
            fs::write(b.0.join("out.json"), "stale").unwrap();
            let out = b
                .command(&deck)
                .args(flags)
                .args(["bench.sp", "--json", "-o", "out.json"])
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(code), "{out:?}");
            for text in [String::from_utf8(out.stdout).unwrap(), b.read("out.json")] {
                let report = json::parse(&text);
                assert_eq!(report["exit_code"].number(), f64::from(code));
                assert_eq!(report["diagnostics"].array().is_empty(), code == 0);
                let run = &report["runs"].array()[0];
                let metrics = run["metrics"].array();
                assert_eq!(metrics.len(), expected.len());
                for (metric, value) in metrics.iter().zip(expected) {
                    assert_eq!(metric["name"].string(), "g");
                    if let Some(value) = value {
                        assert!((metric["value"].number() - value).abs() < 1e-12);
                    } else {
                        assert!(matches!(metric["value"], json::Json::Null));
                    }
                }
                assert_eq!(
                    run["measurements"]["g"].number(),
                    metrics.last().unwrap()["value"].number()
                );
            }
        }
    }
}

#[test]
fn issue_2131_only_executed_saves_restrict_subsequent_plots() {
    let deck = "divider
V1 in 0 1
R1 in o 1k
R2 o 0 1k
.control
set filetype=ascii
let quick = 0
if quick > 0
  save i(v1)
end
op
print v(o)
save v(in)
op
write second.raw
save o
op
write third.raw
setplot op1
write first.raw
.endc
.end";
    both_modes(deck, |b, out| {
        assert_eq!(printed(out, "v(o)"), [0.5]);
        for (file, names) in [
            ("first.raw", "v(in) v(o) i(v1)"),
            ("second.raw", "v(in)"),
            ("third.raw", "v(in) v(o)"),
        ] {
            let raw = b.read(file);
            let (_, vars) = raw.split_once("\nVariables:\n").unwrap();
            let (vars, _) = vars.split_once("Values:").unwrap();
            let labels = vars
                .lines()
                .map(|line| line.split_whitespace().nth(1).unwrap())
                .collect::<Vec<_>>();
            assert_eq!(labels.join(" "), names, "{file}");
        }
    });
}

#[test]
fn issue_2131_implicit_run_uses_saves_before_the_first_output() {
    for (script, count) in [
        ("save v(in)\nwrite test.raw", 1),
        ("write test.raw\nsave v(in)", 3),
    ] {
        let deck = format!(
            "divider
V1 in 0 1
R1 in o 1k
R2 o 0 1k
.op
.control
set filetype=ascii
{script}
.endc
.end"
        );
        both_modes(&deck, |b, _| {
            assert!(b
                .read("test.raw")
                .contains(&format!("No. Variables: {count}\n")));
        });
    }
}

#[test]
fn issue_2132_measurement_limits_resolve_parameters_sharing_node_names() {
    let deck = "ramp
.param vdd=2
Vs vdd 0 {vdd}
V1 in 0 pwl(0 0 2u 2)
.control
tran 50n 2u
meas tran quoted when v(in)='vdd/2' rise=1
meas tran braced when v(in)={vdd/2}
meas tran voltage when v(in)='v(vdd)/2'
meas tran sample find v(in) at='vdd*0.75u'
let vdd=0.5
meas tran local when v(in)=vdd
.endc
.end";
    for batch in [false, true] {
        check_measurements(
            deck,
            batch,
            &[
                (0, "quoted", 1e-6),
                (0, "braced", 1e-6),
                (0, "voltage", 1e-6),
                (0, "sample", 1.5),
                (0, "local", 0.5e-6),
            ],
        );
    }
}

#[test]
fn issue_2133_write_expands_and_checks_foreach_destinations() {
    let deck = "divider
V1 in 0 1
R1 in o 1k
R2 o 0 1k
.control
set filetype=ascii
foreach r 1k 3k
  alter r2 = $r
  op
  write op_{$r}.raw v(o)
end
.endc
.end";
    both_modes(deck, |b, _| {
        for (file, expected) in [("op_1k.raw", 0.5), ("op_3k.raw", 0.75)] {
            let raw = b.read(file);
            let (header, data) = raw.split_once("Values:").unwrap();
            assert!(header.ends_with("\t0\tv(o)\tvoltage\n"));
            assert_eq!(
                data.split_whitespace()
                    .nth(1)
                    .unwrap()
                    .parse::<f64>()
                    .unwrap(),
                expected
            );
        }
    });
    let b = Bench::new();
    let err =
        b.fail("path\nV1 x 0 1\n.control\nop\nforeach f bench.sp\nwrite $f\nend\n.endc\n.end");
    assert!(err.contains("overwrite input"), "{err}");
}

#[test]
fn alter_aliases_follow_command_order_and_reset_together() {
    let deck = include_str!("../../../../tests/fixtures/issues/0951/order.sp");
    let deck = deck.replace(
        ".endc",
        "alter v1 dc = 7\nalter @v1[dc] = 9\nop\nprint v(b)\nreset\nop\nprint v(b)\n.endc",
    );
    both_modes(&deck, |_, out| {
        assert_eq!(printed(out, "v(b)"), [0.5, 1.5, 2.5, 3.75, 2.5, 4.5, 0.5]);
    });
    let cap = "capacitor aliases
V1 x 0 AC 1
C1 x 0 1u
.control
alter c1 capacitance=2u
ac lin 1 1k 1k
alter c1=4u
ac lin 1 1k 1k
let ratio=imag(i(v1))/imag(ac1.i(v1))
print ratio
.endc
.end";
    both_modes(cap, |_, out| assert_eq!(printed(out, "ratio"), [2.]));
}

#[test]
fn print_and_vector_echo_follow_sweep_order_until_plot_selection() {
    let deck = include_str!("../../../../tests/fixtures/issues/0953/steps.sp");
    let deck = deck.replace(".endc", "echo header\nprint p > vals\necho $curplot $&p > log\necho done >> log\nprint op1.p op2.p\necho first=$&op1.p\nsetplot op2\nprint p >> vals\n.endc");
    for (cases, expected) in [
        ("", vec![1., 4. / 3., 1.5]),
        (".alter load\n.param rv=3k", vec![1., 1.5]),
    ] {
        let input = if cases.is_empty() {
            deck.clone()
        } else {
            deck.replace(".step param rv list 1k 2k 3k", "")
                .replace(".end\n", &format!("{cases}\n.end\n"))
        };
        both_modes(&input, |b, out| {
            assert_eq!(printed(out, "p"), expected);
            assert_eq!(printed(out, "op1.p"), [1.]);
            assert_eq!(printed(out, "op2.p"), [expected[1]]);
            assert_eq!(out.matches("header\n").count(), 1);
            assert_eq!(out.matches("first=1\n").count(), 1);
            let mut log = String::new();
            for (i, p) in expected.iter().enumerate() {
                log.push_str(&format!("op{} {p}\n", i + 1));
                assert!(out.contains(&format!("p is {p}\n")), "{out}");
            }
            assert_eq!(b.read("log"), log + "done\n");
            let mut vals = expected.clone();
            vals.push(expected[1]);
            assert_eq!(printed(&b.read("vals"), "p"), vals);
        });
    }
}

#[test]
fn issue_956_alter_preserves_passive_models_and_temperature_coefficients() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0956/control.sp");
    for (r, c, param) in [
        ("rm", "cm", ""),
        ("rm 1k", "cm 1n", "r"),
        ("rm r=1k", "cm cap=1n", "resistance"),
        ("rm w=1u l=1u", "cm c=1n", ""),
        ("1k rm", "1n cm", ""),
    ] {
        let out = b.run(
            &deck
                .replace("b 0 rm", &format!("b 0 {r}"))
                .replace("c 0 cm", &format!("c 0 {c}"))
                .replace("alter r2 =", &format!("alter r2 {param} =")),
        );
        let voltage = printed(&out, "v(b)");
        assert_eq!(voltage.len(), 2);
        assert!((voltage[0] - 4. / 3.).abs() < 1e-14, "{out}");
        assert!((voltage[1] - 12. / 7.).abs() < 1e-14, "{out}");
        let gain = 1. / (std::f64::consts::TAU * 1e5 * 1e3 * 4e-9).hypot(1.);
        assert!(
            (printed(&out, "mag(v(c))")[0] - gain).abs() < 1e-14,
            "{out}"
        );
    }
}

#[test]
fn issue_1625_branch_substitutions_include_the_suffix_and_index() {
    both_modes(
        r#"divider
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.control
op
echo "i = $&v1#branch A"
if $&v1#branch < 0
let p = $&op1.v1#branch[0]*2
print p
end
.endc
.end"#,
        |_, out| {
            assert!(out.contains("i = -0.0005 A"), "{out}");
            assert_eq!(printed(out, "p"), [-1e-3]);
        },
    );
}

#[test]
fn echo_and_conditions_expand_complete_voltage_and_current_probes() {
    let deck = include_str!("../../../../tests/fixtures/issues/0955/echo.sp");
    let deck = deck.replace(
        ".endc",
        "if $&v(out) > 2\necho $&i(v1) {$&op1.v(in,out)[0]}V\nend\n.endc",
    );
    let shadowed = deck.replace(" in ", " v ").replace("v(in,out)", "v(v,out)");
    for input in [&deck, &shadowed] {
        both_modes(input, |_, out| {
            assert!(out.starts_with("vout = 2.5 V\n-0.0025 2.5V\n"), "{out}");
        });
    }
}

#[test]
fn zero_ac_phasor_has_finite_positive_powers() {
    let deck = include_str!("../../../../tests/fixtures/issues/0957/zero.cir");
    let deck = deck.replace(
        ".endc",
        "print v(q)**2 pow(v(q),2) v(q)^0.5\nlet pw=v(in)^2+v(q)^2\nprint real(pw)\n.endc",
    );
    both_modes(&deck, |_, out| {
        assert_eq!(
            out.matches(" = 0.0000000000000000e0,0.0000000000000000e0\n")
                .count(),
            5,
            "{out}"
        );
        assert_eq!(printed(out, "real(pw)"), [1.]);
    });
    let bad = deck.replace("v(q)^2", "v(q)^(-1)");
    assert!(Bench::new().fail(&bad).contains("non-finite"));
}

#[test]
fn issue_1506_alter_replaces_bjt_and_jfet_positional_area() {
    let deck = "alter area
Vb b 0 0.65
Vg g 0 0
Vc c 0 2
Vd d 0 5
DEVICE
.model qm npn is=1e-16 bf=100
.model jm njf vto=-2 beta=1m
.control
op
print i(SRC)
alter @DEV[area] = 6
op
print i(SRC)
.endc
.end";
    for (card, src, initial) in [
        ("Q1 c b 0 qm 2", "vc", -1.64095e-5),
        ("Q1 c b 0 0 qm 2", "vc", -1.64095e-5),
        ("Q1 c b 0 0 qm off 2", "vc", -1.64095e-5),
        ("Q1 (c b 0) qm {1+1} off m=2", "vc", -3.28190e-5),
        ("J1 d g 0 jm 2", "vd", -8e-3),
        ("J1 (d g 0) jm 2 off m=2", "vd", -16e-3),
    ] {
        let text = deck
            .replace("DEVICE", card)
            .replace("DEV", &card[..2])
            .replace("SRC", src);
        both_modes(&text, |_, out| {
            let currents = printed(out, &format!("i({src})"));
            assert_eq!(currents.len(), 2);
            assert!((currents[0] / initial - 1.).abs() < 1e-5, "{out}");
            assert!((currents[1] / currents[0] - 3.).abs() < 1e-6, "{out}");
        });
    }

    // Without an area, the fifth token is a model following a substrate.
    let text = deck
        .replace("DEVICE", "Q1 c b 0 0 qm")
        .replace("DEV", "q1")
        .replace("SRC", "vc");
    let out = Bench::new().run(&text);
    let currents = printed(&out, "i(vc)");
    assert!((currents[1] / currents[0] - 6.).abs() < 1e-5, "{out}");
}

#[test]
fn alter_replaces_positional_gain_and_diode_area() {
    let gain = include_str!("../../../../tests/fixtures/issues/0958/gain.cir");
    both_modes(gain, |_, out| assert_eq!(printed(out, "v(e)"), [2., 5.]));
    let grouped = gain.replace("e 0 b 0 2", "(e,0) (b,0) {1+1}");
    both_modes(&grouped, |_, out| {
        assert_eq!(printed(out, "v(e)"), [2., 5.])
    });
    let diode = include_str!("../../../../tests/fixtures/issues/0958/area.cir");
    for card in ["2", "area=2", "2 m=2"] {
        both_modes(&diode.replace("dm 2", &format!("dm {card}")), |_, out| {
            let i = printed(out, "i(v1)");
            assert_eq!(i.len(), 2);
            assert!(i[0] < 0. && (i[1] / i[0] - 2.).abs() < 1e-7, "{out}");
        });
    }
}

#[test]
fn issue_959_late_tran_windows_use_accepted_steps_without_changing_the_print_grid() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0959/control.sp");
    for deck in [
        deck.to_owned(),
        deck.replace("tran 1u 10u\nlet t1=2u", "let t1=2u\ntran 1u 10u"),
    ] {
        let out = b.run(&deck);
        assert_eq!(printed(&out, "length(v(in))"), [11.]);
        for (name, value) in [
            ("peak_lit", 1.),
            ("peak_let", 1.),
            ("area_lit", 1.01e-7),
            ("area_let", 1.01e-7),
            ("tr", 2.5005e-6),
            ("diff", 2.5005e-6),
            ("delay", 3e-8),
            ("low", -1e-3),
            ("pk", 1.),
            ("loop2u", 1.),
            ("loop3u", 0.),
        ] {
            assert_eq!(printed(&out, &format!(".meas {name}")), [value], "{out}");
        }
    }
}

#[test]
fn issue_2095_variable_crossing_counts_use_accepted_steps() {
    let deck = "pulse width on a coarse print grid
V1 in 0 PULSE(0 1 0.123u 10n 10n 50n 1u)
R1 in out 1k
C1 out 0 10p
.control
tran 45n 4u
foreach n 1 2 3
  meas tran w_$n trig v(out) val=0.5 rise=$n targ v(out) val=0.5 fall=$n
end
let k=2
meas tran width trig v(out) val=0.5 rise=$&k targ v(out) val=0.5 fall=$&k
meas tran edge when v(in)=0.5 cross = $&k
print length(v(out))
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "length(v(out))"), [90.]);
        for name in ["w_1", "w_2", "w_3", "width"] {
            let width = printed(out, &format!(".meas {name}"))[0];
            assert!((width - 59.967e-9).abs() < 1e-12, "{out}");
        }
        assert_eq!(printed(out, ".meas edge"), [188e-9]);
    });
    let err = Bench::new().fail(&deck.replace("let k=2", "let k=0"));
    assert!(err.contains("positive crossing count"), "{err}");
}

#[test]
fn late_find_when_replays_both_trigger_signals_between_print_samples() {
    // All print samples miss the pulse. At the rising crossing the two
    // trigger voltages are 0.75 V and 0.25 V and the output is twice Vin.
    let deck = "late crossing
Vin in 0 PULSE(0 1 2.5u 1n 1n 100n 100u)
Vref ref 0 PULSE(1 0 2.5u 1n 1n 100n 100u)
Eout out 0 in 0 2
Rout out 0 1k
.control
tran 1u 10u
let gap=0.5
meas tran sample find v(out) when v(in)=v(ref)+gap rise=1
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, ".meas sample"), [1.5], "{out}");
    });
}

#[test]
fn issue_1616_alter_preserves_bus_indices_in_device_and_instance_names() {
    let deck = "indexed dividers
V1 in 0 1
R1 in ref 1k
R1[3] in a 1k
.subckt cell p n
R1 p n 1k
.ends
X1[3] in b cell
R2 ref 0 1k
R3 a 0 1k
R4 b 0 1k
.control
alter r1[3] = 3k
alter r.x1[3].r1 = 3k
op
print v(ref) v(a) v(b)
alter r1[3] r = 1k
alter @r.x1[3].r1[r] = 1k
op
print v(ref) v(a) v(b)
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "v(ref)"), [0.5, 0.5]);
        for label in ["v(a)", "v(b)"] {
            assert_eq!(printed(out, label), [0.25, 0.5]);
        }
    });
}

#[test]
fn alter_l_selects_geometry_except_on_an_inductor() {
    let b = Bench::new();
    let out = b.run(
        "Lengths and inductance
.model nm nmos level=1 vto=0.5 kp=100u
.model rm r rsh=100
.model cm c cj=1
Vd d 0 2
Vg g 0 1.5
M1 d g 0 0 nm w=10u l=1u
V1 a 0 1
V2 b 0 1
R1 a 0 rm l=10u w=1u
R2 b 0 1k rm l=10u w=1u
V3 y 0 AC 1
C1 y 0 cm l=10u w=10u
V4 z 0 AC 1
L1 z x 1m
Rx x 0 1
.control
alter @m1[l]=2u
alter @r1[l]=20u
alter @r2[l]=20u
alter @c1[l]=20u
alter @l1[l]=2m
op
print i(vd) i(v1) i(v2)
alter m1 l = 1u
op
print i(vd)
ac lin 1 1k 1k
print mag(i(v3)) mag(i(v4))
.endc
.end",
    );
    let omega = std::f64::consts::TAU * 1e3;
    for (label, expected) in [
        ("i(v1)", -0.5e-3),
        ("i(v2)", -1e-3),
        ("mag(i(v3))", omega * 200e-12),
        ("mag(i(v4))", 1. / (omega * 2e-3).hypot(1.)),
    ] {
        assert!((printed(&out, label)[0] - expected).abs() < 1e-14, "{out}");
    }
    let drain = printed(&out, "i(vd)");
    assert!(
        (drain[0] + 0.25e-3).abs() < 1e-11 && (drain[1] + 0.5e-3).abs() < 1e-11,
        "{out}"
    );
}

#[test]
fn issue_1230_alter_selects_the_passive_value_by_name() {
    let b = Bench::new();
    for (card, edit, expected) in [
        ("R2 y 0 m=2 r=1k", "r2 = 3k", 0.6),
        ("R2 y 0 tc1=1m R=1k", "@r2[resistance] = 3k", 0.75),
        ("R2 y 0 1k m=2", "r2 resistance = 3k", 0.6),
        ("C2 y 0 m=2 c=1n", "c2 = 4n", 0.0198904),
        ("C2 y 0 ic=0 C=1n", "c2 capacitance = 4n", 0.0397573),
        ("L2 y 0 m=2 l=100u", "@l2[inductance] = 400u", 0.782479),
    ] {
        b.run(&format!(
            "* divider\nV1 a 0 AC 1\nR1 a y 1k\n{card}
.control
alter {edit}
ac lin 1 1meg 1meg
let gain=vm(y)
echo $&gain > gain
.endc
.end"
        ));
        let gain = b.numbers("gain")[0];
        assert!((gain - expected).abs() < 1e-6, "{card}: {gain}");
    }
    for (card, edit) in [
        ("C2 y 0 Q='1n*v(y)'", "c2 = 4n"),
        ("L2 y 0 flux='100u*x'", "l2 = 400u"),
    ] {
        let err = b.fail(&format!(
            "* law\nV1 a 0 AC 1\nR1 a y 1k\n{card}\n.control\nalter {edit}\nac lin 1 1meg 1meg\n.endc\n.end"
        ));
        assert!(err.contains("cannot alter") && err.contains("law"), "{err}");
    }
}

#[test]
fn issue_1303_im_takes_the_imaginary_part_of_an_expression() {
    let b = Bench::new();
    b.run(
        "* AC phasors
Vin vin 0 AC 2 30
R1 vin out 1k
C1 out 0 1n
.control
ac lin 1 159.154943k 159.154943k
let a=im(vin)
let b=imag(vin)
let c=im(v(out))
let d=im(vin#branch)
let e=mag(i(vin))
echo $&a $&b $&c $&d $&e > parts
.endc
.end",
    );
    let v = b.numbers("parts");
    assert_eq!(v[0], v[1]);
    assert!((v[0] - 1.).abs() < 1e-9);
    assert!((v[2] + 0.3660254).abs() < 1e-7);
    assert!((v[3] + 0.0013660254).abs() < 1e-9);
    assert!((v[4] - 0.0014142136).abs() < 1e-9);
}

#[test]
fn alter_is_scoped_to_the_selected_instance_and_reports_the_edit_site() {
    let deck = include_str!("../../../../tests/fixtures/issues/0958/sub.cir");
    both_modes(deck, |_, out| assert_eq!(printed(out, "v(o)"), [0.5, 0.25]));
    let nested = deck
        .replace(
            "X1 a o div",
            ".subckt outer a b\nXc a b div\n.ends\nX2 a p outer\nX1 a o outer\nR3 p 0 1k",
        )
        .replace("r.x1.r1", "@r.X1.Xc.R1[resistance]")
        .replace(".endc", "print v(p)\nreset\nop\nprint v(o)\n.endc");
    both_modes(&nested, |_, out| {
        assert_eq!(printed(out, "v(o)"), [0.5, 0.25, 0.5]);
        assert_eq!(printed(out, "v(p)"), [0.5]);
    });
    let error = Bench::new().fail(&deck.replace("r.x1.r1", "@r2[bogus]"));
    assert!(
        error.contains("bench.sp:11: .control alter @r2[bogus]") && error.contains("unsupported"),
        "{error}"
    );
    let error = Bench::new().fail(&deck.replace("r.x1.r1", "r.x3.r1"));
    assert!(
        error.contains("bench.sp:11: .control alter r.x3.r1")
            && error.contains("unknown alter target"),
        "{error}"
    );
    let gain = include_str!("../../../../tests/fixtures/issues/0958/gain.cir");
    let error = Bench::new().fail(&gain.replace("b 0 2", "value={2*v(b)}"));
    assert!(
        error.contains("bench.sp:8: .control alter @e1[gain]")
            && error.contains("unsupported alter target"),
        "{error}"
    );
}

#[test]
fn issue_1603_echo_no_newline_joins_console_and_redirected_fields() {
    let deck = r#"table
.control
echo -n "head "
echo "-n"
foreach r 1k 3k
  echo -n "$r " >> table
  echo -n "value " >> table
  echo " " >> table
end
.endc
.end"#;
    both_modes(deck, |b, out| {
        assert_eq!(out, "head -n\n");
        assert_eq!(b.read("table"), "1k value  \n3k value  \n");
    });
}

#[test]
fn echo_removes_paired_quotes_and_preserves_quoted_redirects() {
    let deck = include_str!("../../../../tests/fixtures/issues/0961/quotes.cir");
    let deck = deck.replace(
        ".endc",
        "echo 'x' y\necho \"a > b\" and 'say \"hi\"' >> o.txt\n.endc",
    );
    both_modes(&deck, |b, out| {
        assert_eq!(out, "a and b\nsay hi\nx y\n");
        assert_eq!(b.read("o.txt"), "1,two\na > b and say \"hi\"\n");
    });
}

#[test]
fn alter_control_runs_each_window_and_measurement_in_its_own_case() {
    let timing = include_str!("../../../../tests/fixtures/issues/0979/timing.sp");
    both_modes(timing, |_, out| {
        assert_eq!(printed(out, ".meas q"), [-5e-7, -7.5e-7, -1e-6]);
        assert_eq!(out.matches("tran  ").count(), 3);
    });
    let labels = include_str!("../../../../tests/fixtures/issues/0979/labels.sp");
    both_modes(labels, |_, out| {
        assert_eq!(printed(out, ".meas p1"), [0.333333333]);
        assert_eq!(printed(out, ".meas p2"), [0.25]);
        assert_eq!(out.matches("tran  ").count(), 3);
    });
    let mixed = timing.replace(".control\ntran 10u 5m\n.endc", "");
    both_modes(&mixed, |_, out| {
        assert_eq!(printed(out, ".meas q"), [-5e-7, -7.5e-7, -2e-7]);
    });
    let b = Bench::new();
    let text = success(
        b.command(&mixed)
            .args(["-b", "bench.sp", "--json"])
            .output()
            .unwrap(),
    );
    let report = json::parse(&text);
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 3);
    for (i, run) in runs.iter().enumerate() {
        assert_eq!(run["coordinates"]["alter"].number(), i as f64);
    }
    let raw = fs::read(b.0.join("bench.raw")).unwrap();
    assert_eq!(
        String::from_utf8_lossy(&raw).matches("Plotname:").count(),
        3
    );
}

#[test]
fn alter_local_runs_keep_their_own_steps_edits_and_quit() {
    let deck = "case-local dispatch
.param level=1
V1 x 0 {level}
R1 x 0 1k
.step param level list 1 2
.op
.control
run
print v(x)
quit
.endc
.alter first
R1 x 0 2k
.control
alter r1=4k
run
print i(v1)
quit
.endc
.alter inherits
V1 x 0 {level*3}
.alter last
V1 x 0 {level*4}
.control
op
print i(v1)
op
print v(x)
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "v(x)"), [1., 2., 3., 6., 4., 8.]);
        assert_eq!(printed(out, "i(v1)"), [-0.00025, -0.0005, -0.004, -0.008]);
        assert_eq!(out.matches("op  1 point").count(), 10);
    });
}

#[test]
fn alter_replays_an_included_control_block_per_case_on_warm_loads() {
    let b = Bench::new();
    fs::write(b.0.join("cmd.inc"), ".control\nop\nprint v(x)\n.endc\n").unwrap();
    let deck = "repeated control include
V1 x 0 1
R1 x 0 1k
.op
.alter a
V1 x 0 2
.include cmd.inc
.alter b
V1 x 0 3
.include cmd.inc
.alter c
V1 x 0 4
.end";
    for flags in [&[][..], &["-b"]] {
        let out = success(
            b.command(deck)
                .env("XDG_CACHE_HOME", &b.0)
                .args(flags)
                .arg("bench.sp")
                .output()
                .unwrap(),
        );
        assert_eq!(printed(&out, "v(x)"), [2., 3.]);
        assert_eq!(out.matches("op  1 point").count(), 4);
    }
}

#[test]
fn let_updates_the_visible_vector_before_a_same_named_constant() {
    let deck = "divider
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.op
.meas dc pk find v(out) at=0
.control
let out=0
let pk=0
run
let out=v(out)*2
let pk=pk*3
print out pk const.out const.pk
if out > 0.9
echo PASS
else
echo FAIL
end
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "out"), [1.]);
        assert_eq!(printed(out, "pk"), [1.5]);
        assert_eq!(printed(out, "const.out"), [0.]);
        assert_eq!(printed(out, "const.pk"), [0.]);
        assert!(out.contains("PASS") && !out.contains("FAIL"), "{out}");
    });
    let plots = "user vector
V1 out 0 0.5
.control
op
let gain=v(out)
setplot const
let gain=0
setplot op1
let gain=v(out)*10
print gain const.gain
.endc
.end";
    both_modes(plots, |_, out| {
        assert_eq!(printed(out, "gain"), [5.]);
        assert_eq!(printed(out, "const.gain"), [0.]);
    });
}

#[test]
fn let_updates_each_shadowing_plot_but_a_shared_counter_only_once() {
    let deck = "stepped
.param vs=1
V1 out 0 {vs}
.step param vs list 1 2
.control
let out=0
let count=0
op
let out=v(out)*2
let count=count+1
print out
echo count=$&count
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "out"), [2., 4.]);
        assert_eq!(out.matches("count=1\n").count(), 1, "{out}");
    });
}

#[test]
fn let_shadows_const_on_every_plot_when_only_one_measurement_resolves() {
    let deck = "uneven measurement
.param rr=9k
V1 in 0 1
R1 in out 1k
R2 out 0 {rr}
.step param rr list 9k 1k
.dc V1 0 1 0.5
.meas dc pk find v(in) when v(out)=0.9
.control
let pk=7
run
let pk=pk+1
print dc1.pk dc2.pk const.pk
.endc
.end";
    let measure = "meas dc pk find v(in) when v(out)=0.9";
    let control = deck
        .replace(&format!(".{measure}\n"), "")
        .replace("run\n", &format!("run\n{measure}\n"));
    for deck in [deck, &control] {
        for (order, expected) in [("9k 1k", [2., 8.]), ("1k 9k", [8., 2.])] {
            for flags in [&[][..], &["-b"]] {
                let b = Bench::new();
                let out = b
                    .command(&deck.replace("9k 1k", order))
                    .args(flags)
                    .arg("bench.sp")
                    .output()
                    .unwrap();
                assert_eq!(out.status.code(), Some(5), "{out:?}");
                let err = String::from_utf8(out.stderr).unwrap();
                assert_eq!(
                    err.matches("measurement pk did not resolve").count(),
                    1,
                    "{err}"
                );
                let text = String::from_utf8(out.stdout).unwrap();
                assert_eq!(printed(&text, "dc1.pk"), [expected[0]], "{text}");
                assert_eq!(printed(&text, "dc2.pk"), [expected[1]], "{text}");
                assert_eq!(printed(&text, "const.pk"), [7.], "{text}");
            }
        }
    }
}

#[test]
fn control_rejects_conflicting_sweep_decisions_before_branching_or_editing() {
    let deck = "limit
.param rr=9k
V1 in 0 1
R1 in out 1k
R2 out 0 {rr}
.step param rr list 9k 1k
.control
let flag=0
let x=0
let slots=vector(2)
op
COMMAND
.endc
.end";
    let cases = [
        deck.to_owned(),
        deck.replace("list 9k 1k", "list 1k 9k"),
        deck.replace(".step param rr list 9k 1k", "")
            .replace("\n.endc", "\n.endc\n.alter low\n.param rr=1k"),
    ];
    for case in cases {
        for command in [
            "if v(out) > 0.8\necho FAIL $&v(out)\nelse\necho PASS $&v(out)\nend",
            "let flag = v(out) > 0.8\nif flag\necho PASS\nelse\necho FAIL\nend",
            "let x=1/v(out)\nalter v1=x\nop\nprint v(out)",
            "let const.flag=$&v(out)\nif flag\necho PASS\nend",
            "let slots[v(out)>0.8]=1\nif slots[1]\necho PASS\nend",
            "set x=$&v(out)\nif $x > 0.8\necho PASS\nend",
            "meas op flag max v(out)\nif flag > 0.8\necho PASS\nend",
            "set temp=v(out)\nop",
            "option rshunt=$&v(out)\nop",
            "while $&v(out) > 0.8\nquit\nend",
            "dowhile v(out) > 0.8\nend",
            "foreach value $&v(out)\necho $value\nend",
            "alter v1 = 1/v(out)\nop\nprint v(out)",
            "alter v1 = 1/$&v(out)\nop\nprint v(out)",
        ] {
            for flags in [&[][..], &["-b"]] {
                let b = Bench::new();
                let out = b
                    .command(&case.replace("COMMAND", command))
                    .args(flags)
                    .arg("bench.sp")
                    .output()
                    .unwrap();
                assert_eq!(out.status.code(), Some(3), "{command}: {out:?}");
                let message = String::from_utf8(out.stderr).unwrap();
                assert!(
                    message.contains("differs across") && message.contains("setplot"),
                    "{message}"
                );
                assert!(!String::from_utf8_lossy(&out.stdout).contains("PASS"));
            }
        }
    }
}

#[test]
fn alter_errors_identify_the_expanded_foreach_command() {
    let deck = "bad target
V1 out 0 1
.control
foreach value 2k 3k
alter missing = $value
op
end
.endc
.end";
    for flags in [&[][..], &["-b"]] {
        let b = Bench::new();
        let out = b
            .command(deck)
            .args(flags)
            .arg("bench.sp")
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        let message = String::from_utf8(out.stderr).unwrap();
        assert!(
            message.contains(".control alter missing = 2k: unknown alter target"),
            "{message}"
        );
    }
}

#[test]
fn control_accepts_agreeing_sweep_decisions_and_explicit_plot_selection() {
    let deck = "limit
.param rr=9k
V1 in 0 1
R1 in out 1k
R2 out 0 {rr}
.step param rr list 9k 1k
.control
op
if v(out) > 0.4
print v(out)
end
alter v1=2*v(in)
op
print v(in)
setplot op2
if v(out) < 0.8
echo LOW
end
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "v(out)"), [0.9, 0.5]);
        assert_eq!(printed(out, "v(in)"), [2., 2.]);
        assert_eq!(out.matches("LOW\n").count(), 1);
    });
}

#[test]
fn shared_assignments_accept_equal_values_at_different_biases() {
    let deck = "agreeing assignments
.param drive=1
V1 out 0 {drive}
.step param drive list 1 2
.control
let flag=0
op
let flag=v(out)>0.4
set enabled=$&flag
if $enabled
alter v1=3+0*$&v(out)
op
print v(out)
end
setplot op1
let flag=v(out)>1.5
print const.flag
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "v(out)"), [3., 3.]);
        assert_eq!(printed(out, "const.flag"), [0.]);
    });
}

#[test]
fn issue_1386_plot_suffix_advances_on_name_collision_across_analyses() {
    let b = Bench::new();
    b.run(
        "mixed plots
v1 in 0 dc 1
r1 in out 1k
r2 out 0 1k
.control
op
alter r2 = 3k
op
dc v1 0 1 0.5
alter r2 = 9k
dc v1 0 1 0.5
let first = dc2.v(out)[2]
echo $&first > value
echo $curplot > names
set curplot=new
echo $curplot >> names
destroy all
dc v1 0 1 0.5
echo $curplot >> names
.endc
.end",
    );
    assert_eq!(b.numbers("value"), [0.75]);
    assert_eq!(
        b.read("names").lines().collect::<Vec<_>>(),
        ["dc3", "unknown3", "dc1"]
    );
}

#[test]
fn issue_1388_mixed_control_edits_apply_to_the_next_analysis() {
    let deck = "simulator lang=spectre
v1 (in 0) vsource dc=1
r1 (in out) resistor r=1k tc1=10m
r2 (out 0) resistor r=1k
simulator lang=spice
.control
op
print v(out)
alter r2 = 4k
op
print v(out)
reset
alter v1 = 4
op
print v(out)
reset
option temp=77
op
print v(out)
.endc";
    both_modes(deck, |_, out| {
        let values = printed(out, "v(out)");
        assert_eq!(values.len(), 4, "{out}");
        for (got, want) in values.into_iter().zip([0.5, 0.8, 2., 0.4]) {
            assert!((got - want).abs() < 1e-12, "{out}");
        }
    });
    let b = Bench::new();
    success(
        b.command(deck)
            .args(["compat", "bench.sp"])
            .output()
            .unwrap(),
    );
    let bad = b
        .command(&deck.replace("alter r2", "alter nosuch"))
        .arg("bench.sp")
        .output()
        .unwrap();
    assert_eq!(bad.status.code(), Some(3), "{bad:?}");
    assert!(String::from_utf8_lossy(&bad.stderr).contains("nosuch"));
}

#[test]
fn issue_1389_control_edits_override_case_and_conditional_cards() {
    let diode = "model edits
v1 in 0 dc 1
r1 in out 1k
d1 out 0 dm";
    for (model, commands, overlay) in [
        (
            ".model dm d is=1e-14",
            "",
            ".alter leaky\n.model dm d is=1e-12",
        ),
        (
            ".param hot=1\n.if (hot)\n.model dm d is=1e-12\n.else\n.model dm d is=1e-14\n.endif",
            "alterparam hot=0\nreset\naltermod dm is=1e-10\nop\nprint v(out)",
            "",
        ),
    ] {
        let deck = format!("{diode}\n{model}\n.control\naltermod dm is=1e-10\nop\nprint v(out)\n{commands}\n.endc\n{overlay}\n.end");
        both_modes(&deck, |_, out| {
            let bias = printed(out, "v(out)");
            assert_eq!(bias.len(), 2, "{out}");
            assert!((bias[0] - 0.403528).abs() < 1e-6, "{out}");
            assert_eq!(bias[0].to_bits(), bias[1].to_bits(), "{out}");
        });
    }
    for (command, card, expected) in [
        ("option temp=50", ".temp 85", 1.23 / 2.23),
        ("option rshunt=1k", ".options rshunt=500", 1. / 3.),
    ] {
        let deck = format!(
            "case options
v1 in 0 dc 1
r1 in out 1k
r2 out 0 1k tc1=10m
.control
{command}
op
print v(out)
.endc
.alter local
{card}
.end"
        );
        both_modes(&deck, |_, out| {
            let values = printed(out, "v(out)");
            assert_eq!(values.len(), 2, "{out}");
            assert!(values.iter().all(|v| (v - expected).abs() < 1e-12), "{out}");
        });
    }
}

#[test]
fn issue_1390_structural_control_binds_each_analysis_and_sweep_point() {
    let deck = |circuit, analyses, commands| {
        format!(
            "simulator lang=spectre
parameters rr=1k
{circuit}
r1 (in out) resistor r=rr
if (rr > 1500) {{ r9 (out 0) resistor r=1k }}
{analyses}
simulator lang=spice
.control
{commands}
.endc"
        )
    };
    let op = deck(
        "v1 (in 0) vsource type=sine dc=1 sinedc=0.2 ampl=0.5 freq=10k
r2 (out 0) resistor r=1k",
        "",
        "op\nprint v(out)",
    );
    both_modes(&op, |_, out| assert_eq!(printed(out, "v(out)"), [0.5]));
    let ac = deck(
        "v1 (in 0) vsource type=pulse dc=2 val0=0 val1=1 delay=1u period=10u width=5u mag=1
D1 (out 0) dd
model dd diode is=1e-14",
        "",
        "ac lin 1 1k 1k\nprint vm(out)",
    );
    both_modes(&ac, |_, out| {
        assert!((printed(out, "vm(out)")[0] - 0.01897).abs() < 1e-5, "{out}");
    });
    for analyses in [
        "s1 sweep param=rr values=[1k 2k] {\nd1 dc\n}",
        "s1 sweep param=rr values=[1k 2k] {\na1 ac start=1k stop=10k dec=1\nd1 dc\n}",
        "d1 dc\nal alter param=rr value=2k\nd2 dc",
    ] {
        let input = deck(
            "v1 (in 0) vsource dc=1 mag=1\nr2 (out 0) resistor r=1k",
            analyses,
            "run\nprint v(out)",
        );
        both_modes(&input, |_, out| {
            let values = printed(out, "v(out)");
            assert!((values.last().unwrap() - 0.2).abs() < 1e-12, "{out}");
            assert_eq!(out.matches("op  1 point").count(), 2, "{out}");
            if analyses.contains("a1 ac") {
                assert_eq!(out.matches("ac  2 points").count(), 2, "{out}");
            }
            if analyses.starts_with("s1") {
                assert_eq!(values.len(), 2, "{out}");
                assert_eq!(values[0], 0.5, "{out}");
            }
        });
    }
}

#[test]
fn issue_1391_inherited_control_files_keep_previous_cases() {
    let deck = "case output
.param rr=1k
v1 in 0 dc 1
r1 in out {rr}
r2 out 0 1k
.control
op
wrdata a.txt v(in)
write a.raw v(in)
echo replaced > e.txt
wrdata a.txt v(out)
write a.raw v(out)
echo v = $&v(out) > e.txt
print v(out) > p.txt
.endc
.alter one
.param rr=3k
.alter two
.param rr=9k
.control
op
echo own $&v(out)
.endc
.end";
    both_modes(deck, |b, out| {
        assert!(out.contains("own 0.1"), "{out}");
        assert_eq!(b.read("e.txt"), "v = 0.5\nv = 0.25\n");
        assert_eq!(printed(&b.read("p.txt"), "v(out)"), [0.5, 0.25]);
        assert_eq!(b.numbers("a.txt"), [1., 0.5, 1., 0.25]);
        let raw = fs::read(b.0.join("a.raw")).unwrap();
        assert_eq!(raw.windows(9).filter(|w| *w == b"Plotname:").count(), 2);
    });
}

#[test]
fn issue_1429_signed_exponents_match_live_sources_in_passives_par_and_let() {
    let b = Bench::new();
    let bias = "signed exponents\nVx x 0 -1.5\nR0 x 0 1k";
    let law = "2^-v(x)^2";
    let expected = 2f64.powf(-2.25);
    check_measurements(
        &format!(
            "{bias}
I1 0 out 1m
R1 out 0 R='1k*{law}'
.tran 1n 2n
.meas tran resistance find v(out) at=1n
.meas tran expression find par('{law}') at=1n
.end"
        ),
        false,
        &[(0, "resistance", expected), (0, "expression", expected)],
    );
    b.run(&format!(
        "{bias}\n.control\nop\nlet a={law}\necho $&a > result\n.endc\n.end"
    ));
    assert!((b.numbers("result")[0] - expected).abs() < 1e-12);
    let ac = |expr: &str| {
        let deck = format!(
            "{bias}
I1 0 c ac 1
R1 c 0 1g
C1 c 0 C='1p*{expr}'
I2 0 l ac 1
L1 l 0 L='1u*{expr}'
.ac lin 1 1meg 1meg
.print ac vm(c) vm(l)
.end"
        );
        success(
            b.command(&deck)
                .args(["bench.sp", "-o", "cl.csv"])
                .output()
                .unwrap(),
        );
        b.read("cl.csv")
    };
    assert_eq!(ac("2**-v(x)^2"), ac("2^(-(v(x)^2))"));
}

#[test]
fn issue_1454_control_device_measurements_match_accepted_card_readings() {
    let b = Bench::new();
    let circuit = "edge
V1 a 0 PULSE(0 5 1.03u 10n 10n 2u 5u)
V2 a b 0
R1 b c 100
C1 c 0 100p
M1 d c 0 0 nm W=10u L=1u
Vd dd 0 5
V3 dd d 0
.model nm NMOS(level=1 vto=0.6 kp=2e-4)
.save all @r1[i] @r1[p] @m1[id]
.tran 0.1u 5u";
    let commands = "meas tran peak max @r1[i]
meas tran charge integ @r1[i] from=0 to=2u
meas tran drain find @m1[id] at=1.045u
meas tran power max @r1[p]";
    let cards = b.run(&format!(
        "{circuit}\n{}\n.end",
        commands.replace("meas ", ".meas ")
    ));
    assert!(printed(&cards, ".meas peak")[0] > 0.031);
    both_modes(
        &format!("{circuit}\n.control\nrun\n{commands}\n.endc\n.end"),
        |_, out| {
            for name in ["peak", "charge", "drain", "power"] {
                let label = format!(".meas {name}");
                assert_eq!(printed(out, &label), printed(&cards, &label), "{out}");
            }
        },
    );
}

#[test]
fn issue_1454_named_and_inline_probes_see_pulses_between_print_samples() {
    let deck = "coarse grid
v1 in 0 pwl(0 0 1.03u 0 1.04u 5 1.06u 5 1.07u 0)
r1 in out1 1k
r2 out1 x 1k
v2 x 0 0
r3 in out2 1k
r4 out2 0 3k
r5 in out3 3k
r6 out3 0 1k
.control
tran 0.1u 5u
set target=out3
meas tran late max v($target)
foreach n out1 out2
  meas tran var_$n max v($n)
end
meas tran branch max v2#branch
meas tran bare max out1
meas tran quoted max 'v(out1)'
meas tran plot max tran1.v(out1)
meas tran diff max v(in)-v(out1)
let sampled=v(out1)
meas tran grid max sampled
.endc
.end";
    both_modes(deck, |_, out| {
        for (key, expected) in [
            ("late", 1.25),
            ("var_out1", 2.5),
            ("var_out2", 3.75),
            ("branch", 0.0025),
            ("bare", 2.5),
            ("quoted", 2.5),
            ("plot", 2.5),
            ("diff", 2.5),
            ("grid", 0.),
        ] {
            assert_eq!(printed(out, &format!(".meas {key}")), [expected], "{out}");
        }
    });
}

#[test]
fn issue_1454_scalar_let_and_const_broadcast_between_print_samples() {
    let deck = "narrow pulse
V1 in 0 pwl(0 0 1.03u 0 1.04u 5 1.06u 5 1.07u 0)
R1 in 0 1k
.control
let gain=3
tran 0.1u 5u
let k=2
meas tran pk max v(in)*k
meas tran scaled max gain*v(in)
meas tran qualified max v(in)*const.gain
let single=unitvec(1)
meas tran indexed max v(in)*single
let sampled=v(in)
meas tran grid max sampled*k
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, ".meas pk"), [10.], "{out}");
        assert_eq!(printed(out, ".meas scaled"), [15.], "{out}");
        assert_eq!(printed(out, ".meas qualified"), [15.], "{out}");
        assert_eq!(printed(out, ".meas indexed"), [5.], "{out}");
        assert_eq!(printed(out, ".meas grid"), [0.], "{out}");
    });
}

#[test]
fn issue_1454_accepted_expressions_start_at_tstart() {
    let deck = "exclude startup
V1 in 0 pwl(0 10 1m 10 1.5m 1)
R1 in 0 1k
.control
tran 1u 3m 2m
meas tran pk max v(in)*2
meas tran area integ v(in)*2
meas tran slope max deriv(v(in))
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, ".meas pk"), [2.], "{out}");
        assert_eq!(printed(out, ".meas area"), [0.002], "{out}");
        assert_eq!(printed(out, ".meas slope"), [0.], "{out}");
    });
}

#[test]
fn issue_1460_fourier_expands_foreach_probes_after_tran() {
    let deck = "choose a divider
V1 in 0 sin(0 1 1k)
R1 in out1 1k
R2 out1 0 1k
R3 in out2 1k
R4 out2 0 3k
.control
tran 1u 3m
foreach n out1 out2
  fourier 1k v($n)
end
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "h1(v(out1))"), [0.5], "{out}");
        assert_eq!(printed(out, "h1(v(out2))"), [0.75], "{out}");
    });
}

#[test]
fn issue_1460_fourier_uses_late_set_on_the_selected_plot() {
    let deck = "change the selection
V1 in 0 sin(0 1 1k)
R1 in out 1k
R2 out 0 1k
.control
set n=in
tran 1u 3m
alter r2=3k
tran 1u 3m
set n=out
set freq=1k
four $freq v($n)
setplot tran1
set ref=in
fourier 1k v($n) v($ref,$n)
meas tran pk max v(out)
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "h1(v(out))"), [0.75, 0.5], "{out}");
        assert_eq!(printed(out, "h1(v(in,out))"), [0.5], "{out}");
        assert_eq!(printed(out, ".meas pk"), [0.5], "{out}");
    });
}

#[test]
fn issue_1460_fourier_uses_the_measured_period_of_each_transient() {
    let deck = "measure the tone after a coarse print run
.param hz=1k
V1 in 0 sin(0 1 {hz})
R1 in out 1k
R2 out 0 1k
.step param hz list 1k 2k
.control
tran 1m 4m
meas tran per trig v(out) val=0 rise=1 targ v(out) val=0 rise=2
let f0 = 1/per
alter r2=3k
fourier $&f0 v(out)
print length(v(out))
.endc
.end";
    let cases = deck
        .replace(".step param hz list 1k 2k", "")
        .replace(".endc\n.end", ".endc\n.alter faster\n.param hz=2k\n.end");
    for input in [deck, &cases] {
        both_modes(input, |_, out| {
            assert_eq!(printed(out, "length(v(out))"), [5., 5.], "{out}");
            let periods = printed(out, ".meas per");
            let peaks = printed(out, "h1(v(out))");
            assert_eq!(periods.len(), 2, "{out}");
            assert_eq!(peaks.len(), 2, "{out}");
            for (i, period) in [0.001, 0.0005].into_iter().enumerate() {
                assert!((periods[i] - period).abs() < 1e-10, "{out}");
                assert!((peaks[i] - 0.5).abs() < 1e-6, "{out}");
            }
        });
    }
}

#[test]
fn issue_1460_late_frequencies_clip_the_dense_trace_to_the_final_period() {
    let deck = "two print samples, both at zero crossings
V1 in 0 sin(0 1 1k)
R1 in out 1k
R2 out 0 1k
.control
tran 1m 3m 2m
set n=out
foreach freq 1k 2k
  fourier $freq v($n) i(v1)
end
.endc
.end";
    both_modes(deck, |_, out| {
        // The second window covers only the negative half-cycle.
        let pi = std::f64::consts::PI;
        for (key, expected) in [
            ("h0(v(out))", [0., -1. / pi]),
            ("h1(v(out))", [0.5, 2. / (3. * pi)]),
            ("h1(i(v1))", [0.0005, 2e-3 / (3. * pi)]),
        ] {
            let actual = printed(out, key);
            assert_eq!(actual.len(), 2, "{out}");
            for (value, reference) in actual.into_iter().zip(expected) {
                assert!(
                    (value - reference).abs() < 1e-7 * expected[1].abs(),
                    "{out}"
                );
            }
        }
    });
    let err = Bench::new().fail(&deck.replace("freq 1k 2k", "freq 500"));
    assert!(err.contains("complete fundamental period"), "{err}");
}

#[test]
fn issue_1460_fourier_uses_selected_transient_after_edits_and_reset() {
    let deck = "stored divider
v1 in 0 sin(0 1 1k)
r1 in out 1k
r2 out 0 1k
.control
tran 1u 3m 0 1u
alter r2=3k
fourier 1k v(out)
meas tran pk max v(out)
tran 1u 3m 0 1u
reset
set temp=100
fourier 1k v(out)
setplot tran1
fourier 1k v(out)
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, ".meas pk"), [0.5]);
        assert_eq!(printed(out, "h1(v(out))"), [0.5, 0.75, 0.5], "{out}");
    });
}

#[test]
fn issue_1460_fourier_keeps_all_stepped_plots_for_later_commands() {
    let deck = "stepped divider
.param rr=1k
V1 in 0 sin(0 1 10k)
R1 in out {rr}
R2 out 0 1k
.step param rr list 1k 3k
.save v(out)
.control
tran 1u 200u
alter r2=3k
fourier 10k v(out)
meas tran pk max v(out)
let m=maximum(v(out))
print m
wrdata step.txt v(out)
.endc
.end";
    let cases = deck
        .replace(".step param rr list 1k 3k", "")
        .replace(".endc\n.end", ".endc\n.alter load\n.param rr=3k\n.end");
    for input in [deck, &cases] {
        both_modes(input, |b, out| {
            for key in [".meas pk", "m", "h1(v(out))"] {
                assert_eq!(printed(out, key), [0.5, 0.25], "{out}");
            }
            assert_eq!(b.read("step.txt").lines().count(), 402);
        });
    }
}

#[test]
fn issue_1461_source_alias_cannot_hide_a_supply_variable() {
    let deck = "voltage gain
vin in 0 dc 0.5
r1 in out 1k
r2 out 0 1k
.control
let vin = 2
alter vin = vin
op
let gain = v(out)/vin
print vin gain i(vin) vin#branch op1.vin
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "vin"), [2.], "{out}");
        assert_eq!(printed(out, "gain"), [0.5]);
        for branch in ["i(vin)", "vin#branch", "op1.vin"] {
            assert_eq!(printed(out, branch), [-1e-3]);
        }
    });
}

#[test]
fn issue_1461_supply_loop_advances_across_operating_points() {
    let deck = r#"supply loop
vdd vcc 0 dc 0
r1 vcc out 1k
r2 out 0 1k
.control
let vdd = 1
while vdd < 3.5
alter vdd = vdd
op
echo "vdd $&vdd vcc $&v(vcc)"
let vdd = vdd + 1
end
.endc
.end"#;
    both_modes(deck, |_, out| {
        let rows: Vec<_> = out.lines().filter(|s| s.starts_with("vdd ")).collect();
        assert_eq!(rows, ["vdd 1 vcc 1", "vdd 2 vcc 2", "vdd 3 vcc 3"]);
    });
}

#[test]
fn issue_1476_unset_units_restores_trig_and_mode_specific_phase() {
    let deck = "phase
V1 in 0 AC 1
R1 in out 1k
C1 out 0 1n
.control
ac lin 1 159154.943091895 159154.943091895
set units=degrees
print vp(out)
unset UNITS
let pf = cos(pi/3)
print pf
if pf < 0.8
echo LOW
end
print vp(out)
.endc
.end";
    let b = Bench::new();
    for (output, phase) in [
        (
            success(b.command(deck).arg("bench.sp").output().unwrap()),
            -45.,
        ),
        (b.run(deck), -std::f64::consts::FRAC_PI_4),
    ] {
        assert!((printed(&output, "pf")[0] - 0.5).abs() < 1e-12, "{output}");
        assert!(output.contains("LOW\n"), "{output}");
        let phases = printed(&output, "vp(out)");
        assert_eq!(phases.len(), 2);
        assert!((phases[0] + 45.).abs() < 1e-10 && (phases[1] - phase).abs() < 1e-10);
    }
}

#[test]
fn issue_1477_all_reads_hyphenated_sensitivities_literally() {
    let deck = "sensitivity
V1 in 0 1
R1 in out 1k
R1-2 out 0 1k
.control
sens v(out)
print all > values
wrdata table all
set filetype=ascii
write signals.raw all
let difference = r1-2
print difference
.endc
.end";
    both_modes(deck, |b, out| {
        let raw = b.read("signals.raw");
        let (header, data) = raw.split_once("Values:").unwrap();
        assert!(header.contains("\tr1-2\t"), "{header}");
        for value in [
            printed(&b.read("values"), "r1-2")[0],
            *b.numbers("table").last().unwrap(),
            data.split_whitespace().last().unwrap().parse().unwrap(),
        ] {
            assert!((value - 2.5e-4).abs() < 1e-15, "{value}");
        }
        assert!((printed(out, "difference")[0] + 2.00025).abs() < 1e-14);
    });
}

#[test]
fn issue_1477_parameter_sweep_axis_in_all_and_expressions() {
    let deck = "simulator lang=spectre
parameters rp=1k
v1 (in 0) vsource dc=1
r1 (in out) resistor r=rp
r2 (out 0) resistor r=1k
d1 dc param=rp start=1k stop=3k step=1k
simulator lang=spice
.control
run
print all > values
let g = v(out)*param-sweep
print g
.endc";
    both_modes(deck, |b, out| {
        assert_eq!(
            printed(&b.read("values"), "param-sweep"),
            [1000., 2000., 3000.]
        );
        let g = printed(out, "g");
        assert_eq!(g.len(), 3);
        for (value, expected) in g.iter().zip([500., 2000. / 3., 750.]) {
            assert!((value - expected).abs() < 1e-10, "{out}");
        }
    });
}

#[test]
fn issue_1478_setscale_and_unlet_apply_to_each_live_plot() {
    for cases in [".step param rr list 1k 3k", ".alter load\n.param rr=3k"] {
        let deck = format!(
            "divider
.param rr=1k
V1 in 0 1
R1 in out {{rr}}
R2 out 0 1k
.control
op
setscale out
wrdata currents i(v1)
dc v1 0 1 0.5
let tmp = v(out)*1000
let mv = tmp*2
unlet tmp
wrdata values all
.endc
{cases}
.end"
        );
        both_modes(&deck, |b, _| {
            assert_eq!(b.numbers("currents"), [0.5, -0.0005, 0.25, -0.00025]);
            let values = b.read("values");
            assert_eq!(values.lines().count(), 6);
            for (row, mv) in values.lines().zip([0., 500., 1000., 0., 250., 500.]) {
                let fields: Vec<_> = row.split_whitespace().collect();
                assert_eq!(fields.len(), 8, "{row}");
                assert_eq!(fields[7].parse::<f64>().unwrap(), mv);
            }
        });
    }
}

#[test]
fn issue_1478_destroy_respects_sweep_and_explicit_selection() {
    let deck = "divider
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.step R2 list 1k 3k
.control
op
destroy
setplot op1
print v(out)
.endc
.end";
    let err = Bench::new().fail(deck);
    assert!(err.contains("unknown plot op1"), "{err}");
    for command in ["destroy op2", "setplot op2\ndestroy"] {
        both_modes(&deck.replace("destroy", command), |_, out| {
            assert_eq!(printed(out, "v(out)"), [0.5]);
        });
    }
}

#[test]
fn issue_1481_measurement_thresholds_expand_on_the_measured_plot() {
    let deck = "half ramp
.param rr=1k
V1 in 0 pwl(0 0 10u 1)
R1 in out 1k
R2 out 0 {rr}
.step param rr list 1k 3k
.control
tran 0.1u 10u
let half = maximum(v(out))/2
meas tran t50 when v(out)=$&half
print t50
.endc
.end";
    both_modes(deck, |_, out| {
        let times = printed(out, "t50");
        assert_eq!(times.len(), 2);
        assert!(times.iter().all(|t| (t - 5e-6).abs() < 1e-15), "{out}");
    });
}

#[test]
fn issue_1481_output_substitutions_and_append_are_per_destination() {
    let deck = "one file per plot
.param rr=1k
V1 in 0 1
R1 in out 1k
R2 out 0 {rr}
.step param rr list 1k 3k
.control
op
let bias = v(out)
set filetype=ascii
wrdata w_op2.txt v(in)
write op2.raw v(in)
wrdata w_$curplot.txt v(out)+$&bias
write $curplot.raw v(out)+$&bias
wrdata shared.txt v(out)+$&bias
.endc
.end";
    both_modes(deck, |b, _| {
        assert_eq!(b.numbers("shared.txt"), [1., 1., 1., 1.5]);
        for (plot, value) in [("op1", 1.), ("op2", 1.5)] {
            assert_eq!(b.numbers(&format!("w_{plot}.txt")), [1., value]);
            let raw = b.read(&format!("{plot}.raw"));
            assert_eq!(raw.matches("Values:").count(), 1, "{raw}");
            assert_eq!(
                raw.split_whitespace()
                    .last()
                    .unwrap()
                    .parse::<f64>()
                    .unwrap(),
                value
            );
        }
    });
}

#[test]
fn issue_1482_alter_overrides_direct_element_steps_until_reset() {
    for (axis, edit, alias, swept, first, second) in [
        (
            "R2 list 1k 3k",
            "r2 = 9k",
            "@r2[resistance] = 4k",
            [0.5, 0.75],
            0.9,
            0.8,
        ),
        ("V1 list 1 2", "v1 = 10", "@v1[dc] = 4", [0.5, 1.], 5., 2.),
    ] {
        let deck = format!(
            "direct element step
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.step {axis}
.control
op
print v(out)
alter {edit}
op
print v(out)
alter {alias}
op
print v(out)
reset
op
print v(out)
.endc
.end"
        );
        both_modes(&deck, |_, out| {
            let [a, b] = swept;
            let expected = [a, b, first, first, second, second, a, b];
            let values = printed(out, "v(out)");
            assert_eq!(values.len(), expected.len(), "{out}");
            for (value, reference) in values.iter().zip(expected) {
                assert!((value - reference).abs() < 1e-14, "{out}");
            }
        });
    }
    // Editing the AC magnitude must leave the stepped DC bias intact.
    let deck = "separate source fields
V1 in 0 dc 1 ac 1
R1 in 0 1k
.step V1 list 1 2
.control
alter v1 ac = 3
op
print v(in)
.endc
.end";
    both_modes(deck, |_, out| assert_eq!(printed(out, "v(in)"), [1., 2.]));
}

#[test]
fn issue_1482_altermod_does_not_override_a_same_named_device_step() {
    let deck = "separate model and device edits
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.model r2 R r=2k
R3 in tap 1k
R4 tap 0 r2
.step R2 list 1k 3k
.control
altermod r2 r=4k
op
print v(out) v(tap)
alter r2=9k
altermod r2 r=1k
op
print v(out) v(tap)
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "v(out)"), [0.5, 0.75, 0.9, 0.9]);
        assert_eq!(printed(out, "v(tap)"), [0.8, 0.8, 0.5, 0.5]);
    });
}

#[test]
fn issue_1481_meas_expands_on_active_ac_before_reading_tran() {
    for commands in [
        ".control\ntran 0.1u 10u\nac lin 2 1 2",
        ".tran 0.1u 10u\n.ac lin 2 1 2\n.control\nrun",
        ".tran 0.1u 10u\n.ac lin 2 1 2\n.control",
    ] {
        for shadow in ["", "let tran1.thr = 0.1"] {
            let deck = format!(
                "active threshold
V1 in 0 dc 0 ac 1 pwl(0 0 10u 1)
R1 in 0 1k
{commands}
{shadow}
let thr = 0.5
meas tran t_$curplot when v(in)=$&thr
print t_ac1
echo $curplot
.endc
.end"
            );
            success(
                Bench::new()
                    .command(&deck)
                    .args(["compat", "bench.sp"])
                    .output()
                    .unwrap(),
            );
            both_modes(&deck, |_, out| {
                assert!(out.lines().any(|line| line == "ac1"), "{out}");
                assert!((printed(out, "t_ac1")[0] - 5e-6).abs() < 1e-15, "{out}");
            });
        }
    }
}

#[test]
fn issue_1481_let_updates_each_measured_value_before_const() {
    let deck = "scale crossing times to microseconds
.param level=1
V1 in 0 pwl(0 0 10u {level})
R1 in 0 1k
.control
let t1 = 0
tran 0.1u 10u
meas tran t1 when v(in)=0.5
let t1 = t1*1e6
print t1
print const.t1
.endc
.end";
    let stepped = deck.replace(".control", ".step param level list 1 2 4\n.control");
    for (input, expected) in [(deck, &[5.][..]), (stepped.as_str(), &[5., 2.5, 1.25][..])] {
        both_modes(input, |_, out| {
            let times = printed(out, "t1");
            assert_eq!(times.len(), expected.len(), "{out}");
            for (time, reference) in times.iter().zip(expected) {
                assert!((time - reference).abs() < 1e-12, "{out}");
            }
            assert_eq!(printed(out, "const.t1"), [0.]);
        });
    }
}

#[test]
fn issue_1481_cross_analysis_results_follow_original_sweep_points() {
    let deck = "one threshold per AC plot
.param level=0.2
.step param level list 0.2 0.5 0.8
V1 in 0 dc 0 ac 1 pwl(0 0 10u 1)
R1 in 0 1k
.control
tran 0.1u 10u
let thr = 0.1
ac lin 2 1 2
let thr = level
meas tran t1 when v(in)=$&thr
measure tran t2 find v(in) at=$&t1
print t1 t2
.endc
.end";
    for batch in [false, true] {
        check_measurements(
            deck,
            batch,
            &[
                (0, "t1", 2e-6),
                (0, "t2", 0.2),
                (1, "t1", 5e-6),
                (1, "t2", 0.5),
                (2, "t1", 8e-6),
                (2, "t2", 0.8),
            ],
        );
    }
    both_modes(deck, |_, out| {
        let times = printed(out, "t1");
        let levels = printed(out, "t2");
        assert_eq!((times.len(), levels.len()), (3, 3), "{out}");
        for (i, expected) in [0.2, 0.5, 0.8].into_iter().enumerate() {
            assert!((times[i] - expected * 1e-5).abs() < 1e-15, "{out}");
            assert!((levels[i] - expected).abs() < 1e-12, "{out}");
        }
    });
    // The first AC plot is gone and the second transient is gone. The
    // remaining third plots must still pair, even with holes on both sides.
    let sparse = deck
        .replace("meas tran", "destroy ac1\ndestroy tran2\nmeas tran")
        .replace("print t1 t2", "print ac3.t2");
    check_measurements(&sparse, true, &[(0, "t2", 0.1), (2, "t2", 0.8)]);
    let ac_only = deck.replace("let thr = 0.1\n", "");
    let selected = ac_only.replace("meas tran", "setplot ac2\nmeas tran");
    // A row present only in the transient never had an AC sibling.
    let rows = ac_only
        .replace(
            ".step param level list 0.2 0.5 0.8",
            ".data levels level\n0.5\n0.8\n0.2\n.enddata",
        )
        .replace("tran 0.1u 10u", "tran 0.1u 10u sweep data=levels")
        .replace("let thr = level", "let thr = 0.5");
    for (input, point, skipped) in [(&selected, 1, [0, 2]), (&rows, 0, [1, 2])] {
        for batch in [false, true] {
            for report in
                check_measurements(input, batch, &[(point, "t1", 5e-6), (point, "t2", 0.5)])
            {
                for run in skipped {
                    let measurements = &report["runs"].array()[run]["measurements"];
                    assert!(
                        matches!(measurements, json::Json::Object(m) if !m.contains_key("t1")),
                        "run {run}: {measurements:?}"
                    );
                }
            }
        }
    }
    let initialized = deck.replace(".control", ".control\nlet t1=0");
    check_measurements(
        &initialized,
        true,
        &[(0, "t2", 0.2), (1, "t2", 0.5), (2, "t2", 0.8)],
    );
    let cases = deck
        .replace(".step param level list 0.2 0.5 0.8", "")
        .replace(".endc", ".endc\n.alter high\n.param level=0.8");
    check_measurements(&cases, true, &[(0, "t2", 0.2), (1, "t2", 0.8)]);
}

#[test]
fn issue_1481_destroy_preserves_the_step_index_of_rebuilt_dc_curves() {
    let deck = "rebuilt dc and live op
.param pick=1k
.step param pick list 1k 2k 3k
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.control
dc R1 1k 3k 1k
let at_r = 3k
op
let at_r = pick
destroy op1
destroy dc3
meas dc sample find v(out) at=$&at_r
print op2.sample
.endc
.end";
    // DC1 falls back to its own 3k limit. DC2 must still find OP2's 2k.
    check_measurements(deck, true, &[(0, "sample", 0.25), (1, "sample", 1. / 3.)]);
}

#[test]
fn issue_1481_unresolved_result_clears_the_active_copy() {
    let deck = "stale measurement
V1 in 0 dc 0 ac 1 pwl(0 0 10u 1)
R1 in 0 1k
.control
tran 0.1u 10u
ac lin 2 1 2
meas tran t1 when v(in)=0.5
meas tran t1 when v(in)=2
echo $&t1 > stale
.endc
.end";
    let b = Bench::new();
    let err = b.fail(deck);
    assert!(err.contains("unknown vector t1 in ac1"), "{err}");
    assert!(!b.0.join("stale").exists());
}

#[test]
fn issue_1481_multiword_meas_prefix_keeps_per_point_substitutions() {
    // No print sample sees this pulse. The expanded prefix must bind the
    // native probe before solving, just like a literal "meas tran".
    let deck = r#"measurement prefix
.param level=0.2
.step param level list 0.2 0.5
V1 in 0 pwl(0 0 1u 0 2u 1 3u 0 10u 0)
R1 in 0 1k
.control
set cmd = "tran t50"
tran 5u 10u
meas $cmd when v(in)=$&level
.endc
.end"#;
    for batch in [false, true] {
        check_measurements(deck, batch, &[(0, "t50", 1.2e-6), (1, "t50", 1.5e-6)]);
    }
}

#[test]
fn issue_1481_failed_argument_expansion_is_an_input_error() {
    for command in [
        "meas $&missing t1 max v(in)",
        "meas tran t1 when v(in)=$&missing",
        "measure tran t1 when v(in)=$&first",
        "wrdata $&missing v(in)",
        "write bad.raw v(in)+$&first",
    ] {
        let deck = format!(
            "invalid substitution
.param level=0.2
.step param level list 0.2 0.5
V1 in 0 pwl(0 0 10u 1)
R1 in 0 1k
.control
tran 0.1u 10u
let tran1.first = 0.2
{command}
.endc
.end"
        );
        for flags in [&[][..], &["-b"]] {
            let b = Bench::new();
            let out = b
                .command(&deck)
                .args(flags)
                .args(["bench.sp", "--json"])
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(3), "{command}: {out:?}");
            let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert_eq!(report["exit_code"].number(), 3.);
            let err = String::from_utf8(out.stderr).unwrap();
            assert!(
                err.contains("unknown vector") && err.contains("bench.sp:9:"),
                "{err}"
            );
        }
    }
}

#[test]
fn issue_1644_savecurrents_keeps_mos_bias_and_projects_hb_branches() {
    let b = Bench::new();
    let deck = "common source
V1 g 0 DC 1.5 AC 1 SIN(1.5 .1 1meg)
Vdd vdd 0 5
Rd vdd d 5k
M1 d g 0 0 mn W=10u L=1u
.model mn nmos(level=1 vto=1 kp=100u)
.options savecurrents
.op
.hb 1meg 3
.end";
    let out = success(
        b.command(deck)
            .args(["bench.sp", "--json"])
            .output()
            .unwrap(),
    );
    assert!(out.contains("@m1[id]"), "{out}");
    let report = json::parse(&out);
    let hb = &report["runs"].array()[1];
    assert_eq!(hb["analysis"].string(), "hb");
    assert_eq!(hb["points"].number(), 20.);
    let rows = hb["table"]["rows"].array();
    assert!(rows.iter().any(|r| r.array()[0].string() == "i(vdd)"));
    let drain = rows
        .iter()
        .filter(|r| r.array()[0].string() == "v(d)")
        .map(|r| r.at(4))
        .collect::<Vec<_>>();
    assert_eq!(drain.len(), 4);
    for (actual, expected) in drain.iter().zip([4.3625, 0.25, 0.0125]) {
        assert!((actual - expected).abs() < 1e-7);
    }
    success(
        b.command(deck)
            .args(["compat", "bench.sp"])
            .output()
            .unwrap(),
    );
}

#[test]
fn issue_1642_control_setup_preserves_embedded_analysis_tables() {
    let b = Bench::new();
    for card in [
        ".hb 1meg 3",
        ".stb Vp dec 1 1k 1meg",
        ".xf v(b) dec 1 1k 1meg",
    ] {
        let deck = format!(
            "RC\nV1 a 0 DC 0 AC 1 SIN(0 1 1meg)\nVp a a1 0\nR1 a1 b 1k\nC1 b 0 100p\n{card}\n.end"
        );
        let setup = deck.replace(".end", ".control\nset noaskquit\n.endc\n.end");
        for flags in [vec!["bench.sp"], vec!["bench.sp", "--json"]] {
            let run = |text| success(b.command(text).args(&flags).output().unwrap());
            assert_eq!(run(&setup), run(&deck), "{card}");
        }
    }
}

#[test]
fn issue_1640_four_and_assertions_use_the_transient_data_rows() {
    let b = Bench::new();
    let deck = "divider
.param r1=1k
V1 a 0 DC 1 AC 1 SIN(0 1 1meg)
R1 a b {r1}
R2 b 0 1k
.data t r1
1k
3k
.enddata
.tran 10n 5u sweep data=t
.four 1meg v(b)
.end";
    let out = success(
        b.command(deck)
            .args(["bench.sp", "--json"])
            .output()
            .unwrap(),
    );
    let report = json::parse(&out);
    let mut four = report["runs"]
        .array()
        .iter()
        .filter(|r| r["analysis"].string() == "four");
    for expected in [0.5, 0.25] {
        let amplitude = four.next().unwrap()["results"]["h1(v(b))"].number();
        assert!((amplitude - expected).abs() < 1e-3, "{out}");
    }
    assert!(four.next().is_none());
    success(
        b.command(deck)
            .args(["compat", "bench.sp"])
            .output()
            .unwrap(),
    );

    let check = deck.replace(".four 1meg v(b)", ".assert v(b) max=5");
    success(b.command(&check).args(["op", "bench.sp"]).output().unwrap());
    let scans = check.replace(
        ".assert",
        ".ac lin 2 1k 2k\n.dc V1 0 1 1\n.noise v(b) V1 lin 2 1k 2k\n.assert",
    );
    for cmd in ["ac", "dc", "noise"] {
        let mut run = b.command(&scans);
        run.args([cmd, "bench.sp"]);
        if cmd != "noise" {
            run.args(["--probe", "v(b)"]);
        }
        success(run.output().unwrap());
    }
    let violation = check.replace("max=5", "max=0.4");
    let out = b
        .command(&violation)
        .args(["op", "bench.sp"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1), "{out:?}");
}

#[test]
fn issue_1637_write_uses_the_qualified_plot_without_switching_plots() {
    let b = Bench::new();
    let prefix = "RC
V1 in 0 dc 1 ac 1
R1 in out 1k
C1 out 0 1n
.control
set filetype=ascii
op
ac dec 1 1k 10k";
    b.run(&format!(
        "{prefix}
write op.raw op1.v(out)
echo $curplot > current
setplot op1
write reference.raw v(out)
.endc
.end"
    ));
    assert_eq!(b.read("op.raw"), b.read("reference.raw"));
    assert_eq!(b.read("current").trim(), "ac1");
    let err = b.fail(&format!(
        "{prefix}\nwrite bad.raw op1.v(out) v(in)\n.endc\n.end"
    ));
    assert!(err.contains("incompatible vector scales"), "{err}");
    assert!(!b.0.join("bad.raw").exists());
}

#[test]
fn issue_1639_wrdata_expressions_match_the_direct_run() {
    let b = Bench::new();
    for (cmd, analysis, expr) in [
        ("ac", "ac dec 1 10k 1meg", "vdb(out) vp(out) v(out)"),
        ("dc", "dc v1 0 2 1", "v(in)*i(v1)"),
        ("sim", "tran 1u 3u", "v(in) - v(out)"),
    ] {
        let deck = format!(
            "RC
V1 in 0 dc 0 ac 1 pwl(0 0 1u 1)
R1 in out 1k
C1 out 0 1n
.control
set wr_vecnames wr_singlescale
{analysis}
wrdata result {expr}
.endc
.end"
        );
        success(b.command(&deck).arg("bench.sp").output().unwrap());
        let expected = b.read("result");
        fs::remove_file(b.0.join("result")).unwrap();
        success(b.command(&deck).args([cmd, "bench.sp"]).output().unwrap());
        assert_eq!(b.read("result"), expected, "{cmd}");
    }
}

#[test]
fn issue_1638_noise_setplot_matches_direct_write_and_wrdata() {
    let b = Bench::new();
    let deck = "noise exports
V1 in 0 ac 1
R1 in out 1k
C1 out 0 1n
.control
set filetype=ascii
noise v(out) v1 lin 4 1k 4k
setplot noise1
write spectrum.raw
write selected.raw onoise_spectrum
wrdata spectrum.txt onoise_spectrum
setplot noise2
write total.raw
wrdata total.txt onoise_total
.endc
.end";
    success(b.command(deck).arg("bench.sp").output().unwrap());
    let files = [
        "spectrum.raw",
        "selected.raw",
        "spectrum.txt",
        "total.raw",
        "total.txt",
    ];
    let direct = files.map(|name| b.read(name));
    assert!(direct[0].contains("onoise_spectrum"));
    assert!(direct[1].contains("onoise_spectrum"));
    assert!(direct[3].contains("onoise_total"));
    for args in [
        vec!["noise", "bench.sp"],
        vec!["noise", "bench.sp", "--group-by", "instance"],
    ] {
        for name in files {
            fs::remove_file(b.0.join(name)).unwrap();
        }
        success(b.command(deck).args(&args).output().unwrap());
        for (name, expected) in files.into_iter().zip(&direct) {
            assert_eq!(&b.read(name), expected, "{args:?} {name}");
        }
        assert!(b.read("spectrum.raw").contains("No. Points: 4"));
        let data = b.numbers("spectrum.txt");
        assert_eq!(data.len(), 8);
        for (&[frequency, spectrum], hz) in data.as_chunks::<2>().0.iter().zip([1e3, 2e3, 3e3, 4e3])
        {
            assert_eq!(frequency, hz);
            assert!(spectrum > 0.);
        }
    }
}

#[test]
fn issue_1638_op_keeps_stdout_and_writes_only_its_own_plot() {
    for dc in ["", ".dc V1 0 2 0.5"] {
        for tran in ["tran 1n 3n", ".endc\n.control\ntran 1n 3n\n.endc\n.control"] {
            let b = Bench::new();
            let circuit = format!("mixed exports\nV1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n{dc}");
            let run =
                |deck: &str| success(b.command(deck).args(["op", "bench.sp"]).output().unwrap());
            let plain = run(&format!("{circuit}\n.end"));
            let deck = format!(
                "{circuit}
.control
set filetype=ascii
op
write op.raw v(out)
wrdata op.txt v(out)
{tran}
write tran.raw v(out)
wrdata tran.txt v(out)
.endc
.end"
            );
            assert_eq!(run(&deck), plain, "{deck}");
            assert!(b.read("op.raw").contains("Operating Point"));
            assert_eq!(b.numbers("op.txt"), [1., 0.5]);
            assert!(!b.0.join("tran.raw").exists());
            assert!(!b.0.join("tran.txt").exists());
        }
    }
}

#[test]
fn issue_1638_op_noise_and_sp_publish_control_files() {
    let b = Bench::new();
    for (cmd, circuit, analysis, signal, plot) in [
        (
            "op",
            "V1 in 0 1\nR1 in out 1k\nR2 out 0 1k",
            "op",
            "v(out)",
            "Operating Point",
        ),
        (
            "noise",
            "V1 in 0 ac 1\nR1 in out 1k\nC1 out 0 1n",
            "noise v(out) v1 dec 1 1k 10k",
            "onoise_total",
            "Integrated Noise",
        ),
        (
            "sp",
            "V1 in 0 ac 1 portnum 1 z0 50\nV2 out 0 ac 0 portnum 2 z0 50\nR1 in out 50",
            "sp dec 1 1meg 10meg",
            "s_2_1",
            "SP Analysis",
        ),
    ] {
        let selection = if cmd == "op" { " v(out)" } else { "" };
        let deck = format!(
            "exports\n{circuit}\n.control\nset filetype=ascii\n{analysis}\nwrite {cmd}.raw{selection}\nwrdata {cmd}.txt {signal}\n.endc\n.end"
        );
        success(b.command(&deck).args([cmd, "bench.sp"]).output().unwrap());
        let raw = b.read(&format!("{cmd}.raw"));
        assert!(raw.contains(plot) && raw.contains(signal), "{raw}");
        let values = b.numbers(&format!("{cmd}.txt"));
        match cmd {
            "op" => assert_eq!(values, [1., 0.5]),
            "noise" => assert!(values[1] > 0.),
            _ => assert!((values[1] - 2. / 3.).abs() < 1e-6),
        }
        // An explicit CLI destination supersedes both deck commands.
        fs::remove_file(b.0.join(format!("{cmd}.txt"))).unwrap();
        success(
            b.command(&deck)
                .args([cmd, "bench.sp", "--raw-out", "override.raw"])
                .output()
                .unwrap(),
        );
        assert!(!b.0.join(format!("{cmd}.txt")).exists());
    }
}

#[test]
fn issue_1521_run_shares_each_transient_measurement_with_its_dc_plot() {
    let deck = "two analyses per step
.param rr=1k
V1 in 0 dc 1 sin(0 1 10k)
R1 in out {rr}
R2 out 0 1k
.step param rr list 1k 3k
.tran 1u 200u
.dc V1 0 1 1
.control
run
meas tran pk max v(out)
print pk
let y = pk*2
print y
.endc
.end";
    both_modes(deck, |_, out| {
        assert_eq!(printed(out, "pk"), [0.5, 0.25], "{out}");
        assert_eq!(printed(out, "y"), [1., 0.5], "{out}");
    });
}
