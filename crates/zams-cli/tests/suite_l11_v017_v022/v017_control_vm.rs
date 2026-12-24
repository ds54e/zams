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
fn invalid_raw_labels_are_located_and_all_outputs_stay_unpublished() {
    let b = Bench::new();
    fs::write(b.0.join("a.raw"), "old").unwrap();
    for expr in ["v(y)*2", "-y", "-i(V1)", "vdb(y)", "db(v(y))", "v(y) y"] {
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
fn control_sample_limit_precedes_large_transient_allocation() {
    let b = Bench::new();
    let err = b.fail("* limit\nV1 x 0 1\n.control\nwhile 1\ntran 1n 10m\nend\n.endc\n.end");
    assert!(
        err.contains("control plot, sample or output limit"),
        "{err}"
    );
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
        err.contains("control plot, sample or output limit"),
        "{err}"
    );
    assert!(fs::read(b.0.join("bench.raw"))
        .unwrap()
        .starts_with(b"Title: "));
}
