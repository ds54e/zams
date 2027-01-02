//! Exercise the installed CLI boundaries, including separate compiler and solver processes.
#[path = "support/analysis_command.rs"]
mod analysis_command;
#[allow(dead_code)]
#[path = "support/oracle.rs"]
mod oracle;
#[path = "support/result.rs"]
mod result;
#[path = "workflow/vams_qualification.rs"]
mod vams_qualification;
use result::serial_provenance;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use zams_solve::{fnv1a, FNV_OFFSET};

#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;

#[path = "support/test_dir.rs"]
mod test_dir;

const MODEL: &str = "module load(inout electrical a, inout electrical b);
  analog begin I(a,b) <+ 1e-3 * V(a,b); end
endmodule";
const DECK: &str = "Conductance at 0.75 V
Vbias rail 0 0.75
.model dut load_analog
Nload rail 0 dut
.tran 1n 4n
.end
";
const SIM: &[&str] = &["sim", "--netlist", "bench.sp", "--probe", "i(vbias)"];

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let dir = test_dir::create("on w1");
        fs::write(dir.join("load.vams"), MODEL).unwrap();
        fs::write(dir.join("bench.sp"), DECK).unwrap();
        Self(dir)
    }
    fn command(&self, args: &[&str]) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.env("XDG_CACHE_HOME", self.0.join("cache"))
            .args(analysis_command::args(args[0]))
            .args(&args[1..])
            .current_dir(&self.0);
        cmd
    }
    fn run(&self, args: &[&str]) -> Output {
        self.command(args).output().unwrap()
    }
    fn success(&self, args: &[&str]) -> String {
        let run = self.run(args);
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        String::from_utf8(run.stdout).unwrap()
    }
}

fn log_field<'a>(log: &'a str, prefix: &str) -> &'a str {
    log.split_once(prefix)
        .unwrap()
        .1
        .split_whitespace()
        .next()
        .unwrap()
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Fixture {
    // The CSV numbers round-trip to binary64. Compare every print point
    // including signed zero, and retain the serial log for diagnostics.
    fn repeatable(&self, args: &[&str]) -> (String, String) {
        let [one, four] = ["1", "4"].map(|workers| {
            let run = self
                .command(args)
                .env("RAYON_NUM_THREADS", workers)
                .args(["--threads", workers])
                .output()
                .unwrap();
            assert!(run.status.success(), "{args:?} {run:?}");
            run
        });
        assert_eq!(
            std::str::from_utf8(&one.stdout).unwrap(),
            serial_provenance(std::str::from_utf8(&four.stdout).unwrap())
        );
        if !args.contains(&"--profile") {
            assert_eq!(one.stderr, four.stderr);
        } else if args[0] == "sim" {
            let logs = [&one, &four].map(|run| std::str::from_utf8(&run.stderr).unwrap());
            assert_eq!(
                log_field(logs[0], "trajectory_hash="),
                log_field(logs[1], "trajectory_hash=")
            );
        }
        (
            String::from_utf8(one.stdout).unwrap(),
            String::from_utf8(one.stderr).unwrap(),
        )
    }

    fn compile_osdi(&self, model: &str, source: &str) -> bool {
        let compiler = zams_cli::env_compat::OPENVAF_BIN.get();
        fs::write(self.0.join(format!("{model}.va")), source).unwrap();
        let run = Command::new(compiler.as_deref().unwrap_or("openvaf-r".as_ref()))
            .current_dir(&self.0)
            .arg(format!("{model}.va"))
            .arg("-o")
            .arg(format!("{model}.osdi"))
            .output();
        if compiler.is_none()
            && run
                .as_ref()
                .is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
        {
            eprintln!("optional openvaf-r unavailable");
            return false;
        }
        let run = run.unwrap();
        assert!(run.status.success(), "{run:?}");
        true
    }

    fn osdi_dc(&self, deck: &str, probe: &str) -> Vec<f64> {
        fs::write(self.0.join("bench.sp"), deck).unwrap();
        let csv = self.success(&["dc", "bench.sp", "--probe", probe, "--osdi", "dut.osdi"]);
        csv.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect()
    }
}

#[test]
fn osdi_direct_model_selectors_respect_declared_parameters() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "dut",
        r#"`include "disciplines.vams"
module plain(p,n); inout p,n; electrical p,n;
  parameter real r=1k;
  analog I(p,n) <+ V(p,n)/r;
endmodule
module declared(p,n); inout p,n; electrical p,n;
  parameter integer level=1;
  parameter real version=1;
  analog I(p,n) <+ level*version*V(p,n)/1k;
endmodule
module vbic13_4t(p,n,e,s); inout p,n,e,s; electrical p,n,e,s;
  parameter integer level=1;
  analog I(p,n) <+ level*V(p,n)/1k;
endmodule"#,
    ) {
        return;
    }
    for (card, expected) in [
        ("plain level=9", -1e-3),
        ("plain version=1.3", -1e-3),
        ("plain level=9 version=1.3 r=2k", -5e-4),
        ("declared level=2 version=1.5", -3e-3),
    ] {
        let deck = format!("selectors\n.model mm {card}\nN1 a 0 mm\nV1 a 0 1\n.op\n.end");
        let i = f.osdi_dc(&deck, "i(v1)")[0];
        assert!((i - expected).abs() < 1e-15, "{card} {i}");
    }
    let deck = "explicit VBIC\n.model mm vbic13_4t level=9\nN1 a 0 0 0 mm\nV1 a 0 1\n.op\n.end";
    assert!((f.osdi_dc(deck, "i(v1)")[0] + 9e-3).abs() < 1e-15);
}

#[test]
fn osdi_hicum_l0_thermal_pin_is_optional_with_and_without_self_heating() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "dut",
        r#"`include "disciplines.vams"
module hicumL0va(c,b,e,s,tnode);
  inout c,b,e,s,tnode; electrical c,b,e,s,tnode;
  parameter integer flsh=0;
  analog begin
    I(c,e) <+ 1m*V(b,e) + 1u*V(c,e);
    if (flsh==0) V(tnode) <+ 0;
    else I(tnode) <+ V(tnode)/500 - 1m*V(c,e)*V(b,e) + ddt(1n*V(tnode));
  end
endmodule"#,
    ) {
        return;
    }
    for (pin, heat) in [("t", 0), ("t", 1), ("", 0), ("", 1)] {
        let deck = format!(
            "HICUM L0\n.model mm hicumL0va flsh={heat}\nN1 d b 0 0 {pin} mm\n\
             Vdd vdd 0 2\nRl vdd d 200\nVb b 0 0.8\n.op\n.end"
        );
        let v = f.osdi_dc(&deck, "v(d)")[0];
        assert!((v - 1.84 / 1.0002).abs() < 1e-10, "{pin} {heat} {v}");
    }
}

#[test]
fn osdi_qualifies_noise_branch_current_and_preserves_its_gain() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "dut",
        r#"`include "disciplines.vams"
module cor(d,g,s); inout d,g,s; electrical d,g,s,n;
  branch (n) nn; branch (n) nr;
  parameter real k=0.3;
  analog begin
    I(nn) <+ white_noise(1e-20,"ind");
    I(nr) <+ V(nr);
    I(d,s) <+ 1m*(V(d,s)+V(g,s)) + k*I(nn) + white_noise(1e-22,"ch");
  end
endmodule"#,
    ) {
        return;
    }
    let deck = "correlation\n.model mm cor\nN1 d g 0 mm\nVin g 0 0.7 ac 1\n\
                .noise v(d) vin lin 2 1k 2k\n.end";
    assert!((f.osdi_dc(deck, "v(d)")[0] + 0.7).abs() < 1e-12);
    let csv = f.success(&["noise", "bench.sp", "--osdi", "dut.osdi"]);
    let psd: f64 = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    // The 1 kΩ output sees (0.3² * 1e-20 + 1e-22) A²/Hz.
    assert!((psd / 1e-15 - 1.).abs() < 1e-10, "{csv}");
}

#[test]
fn osdi_dc_excess_phase_is_independent_of_picosecond_delay() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "dut",
        r#"`include "disciplines.vams"
module lag(c,b,e); inout c,b,e; electrical c,b,e,n;
  parameter real td=1;
  real vt,fw,rev;
  analog begin
    vt=$temperature*8.617333e-5;
    fw=1e-16*(limexp(V(b,e)/vt)-1);
    rev=1e-16*(limexp(V(b,c)/vt)-1);
    V(n) : ddt(V(n)) == (fw-V(n))/td;
    I(c,e) <+ V(n)-rev;
    I(b,e) <+ fw/100;
    I(b,c) <+ rev;
  end
endmodule"#,
    ) {
        return;
    }
    let [slow, fast] = ["1n", "3p"].map(|td| {
        let deck = format!(
            "excess phase\n.model mm lag td={td}\nN1 d g 0 mm\nVdd vdd 0 3\n\
             Rl vdd d 500\nVin in 0 0.75\nRs in g 1k\n.op\n.end"
        );
        f.osdi_dc(&deck, "v(d)")[0]
    });
    assert!((slow - 2.828408).abs() < 1e-6);
    assert!((fast - slow).abs() < 1e-10);
}

#[test]
fn osdi_local_ground_has_no_unknown_but_a_floating_control_stays_singular() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "dut",
        r#"`include "disciplines.vams"
module grounded(p,n); inout p,n; electrical p,n,refnet; ground refnet;
  analog begin
    I(p,n) <+ V(p,n)/1k;
    I(p,refnet) <+ V(p,refnet)/1k;
  end
endmodule
module floating(p,n); inout p,n; electrical p,n,g;
  analog begin
    I(p,n) <+ V(p,n)/1k;
    I(p) <+ V(p,g)/1k;
  end
endmodule"#,
    ) {
        return;
    }
    let deck = "divider\nVin in 0 1\nR1 in o 1k\nN1 o x mm\nR2 x 0 1k\n\
                .model mm grounded\n.op\n.end";
    let v = f.osdi_dc(deck, "v(o),v(x)");
    assert!((v[0] - 0.4).abs() < 1e-12 && (v[1] - 0.2).abs() < 1e-12);

    fs::write(f.0.join("bench.sp"), deck.replace("grounded", "floating")).unwrap();
    let run = f.run(&["dc", "bench.sp", "--probe", "v(o)", "--osdi", "dut.osdi"]);
    assert_eq!(run.status.code(), Some(4), "{run:?}");
    assert!(String::from_utf8_lossy(&run.stderr).contains("structurally singular"));
}

#[test]
fn pss_osdi_smooth_mixer_matches_native_with_and_without_newton_limiting() {
    let f = Fixture::new();
    let deck = "resistive mixer
Vin in 0 dc 1 ac 1 sin(1 0.1 1meg)
R1 in o 1k
C1 o 0 20p
.tran 5n 4u 2u 5n";
    let modulation = "1m*(1+0.5*sin(6.283185307179586*1e6*time))";
    let run = |device: &str, library: &[&str]| {
        fs::write(f.0.join("bench.sp"), format!("{deck}\n{device}\n.end")).unwrap();
        ["pss", "pac", "pnoise"].map(|cmd| {
            let mut args = vec![
                cmd,
                "--netlist",
                "bench.sp",
                "--period",
                "1u",
                "--probe",
                "v(o)",
            ];
            if cmd != "pss" {
                args.extend(["--frequency", "10k"]);
            }
            args.extend_from_slice(library);
            f.success(&args)
        })
    };
    let reference = run(&format!("B1 o 0 I='{modulation}*v(o)'"), &[]);
    for voltage in ["V(p,n)", r#"$limit(V(p,n),"pnjlim",$vt,0.6)"#] {
        let model = format!(
            r#"`include "disciplines.vams"
module mixer(p,n); inout p,n; electrical p,n;
analog begin
  I(p,n) <+ {}*{voltage};
  $bound_step(10n);
end
endmodule"#,
            modulation.replace("time", "$abstime")
        );
        if !f.compile_osdi("mixer", &model) {
            return;
        }
        let actual = run("N1 o 0 e\n.model e mixer", &["--osdi", "mixer.osdi"]);
        for (csv, expected) in actual.iter().zip(&reference) {
            let values = |s: &str| {
                s.lines()
                    .skip(1)
                    .flat_map(|row| row.split(','))
                    .map(|x| x.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            };
            let (a, b) = (values(csv), values(expected));
            assert_eq!(a.len(), b.len());
            assert!(!a.is_empty());
            for (x, y) in a.iter().zip(b) {
                assert!((x - y).abs() <= 1e-8 * y.abs().max(1e-20), "{x} vs {y}");
            }
        }
    }
}

#[test]
fn osdi_jump_pnjlim_diode_has_the_same_resistive_right_limit() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "dlim",
        r#"`include "constants.vams"
`include "disciplines.vams"
module dlim(p,n); inout p,n; electrical p,n;
real vd;
analog begin
  vd = $limit(V(p,n), "pnjlim", $vt, 0.6);
  I(p,n) <+ 1e-14*(limexp(vd/$vt)-1) + V(p,n)*1e-12;
end
endmodule"#,
    ) {
        return;
    }
    for (drive, expected) in [
        ("V1 in 0 PWL(0 0 0.5u 0 0.5u 1)\nR1 in a 1k", 0.1267901832),
        (
            "V1 in 0 5
R1 in a 10k
Vc c 0 PULSE(0 1 0.5u 1n 1n 10u 20u)
S1 in a c 0 sm
.model sm sw ron=100 roff=1g vt=0.5",
            3.5841947633,
        ),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "resistive diode
{drive}
R2 b 0 500
N1 a b mo
.model mo dlim
.tran 10n 1u
.end"
            ),
        )
        .unwrap();
        let csv = f.success(&["sim", "bench.sp", "--osdi", "dlim.osdi", "--probe", "v(b)"]);
        // First print after the edge, with no settling time or added charge.
        let row = csv.lines().nth(51).unwrap();
        let value: f64 = row.split(',').nth(1).unwrap().parse().unwrap();
        assert!((value - expected).abs() < 1e-8, "{row}");
    }
}

#[test]
fn issue_1367_osdi_passive_names_cannot_drop_model_parameters() {
    let f = Fixture::new();
    let compiled = f.compile_osdi("names", r#"`include "disciplines.vams"
module r(p,n); inout p,n; electrical p,n; parameter real r=1k; analog I(p,n) <+ V(p,n)/r; endmodule
module c(p,n); inout p,n; electrical p,n; parameter real cj=1p; analog I(p,n) <+ ddt(cj*V(p,n)); endmodule"#);
    for card in ["r r=2k", "c cj=5p"] {
        let deck = format!("passive model name\nV1 a 0 1\nN1 a 0 mm\n.model mm {card}\n.op\n.end");
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let mut args = vec!["dc", "bench.sp", "--probe", "i(v1)"];
        if compiled {
            args.extend(["--osdi", "names.osdi"]);
        }
        let run = f.run(&args);
        let log = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(3), "{log}");
        assert!(
            log.contains("ambiguous .model mm") && log.contains("OSDI"),
            "{log}"
        );
    }
}

#[test]
fn two_terminal_osdi_only_deck_has_captab_but_no_transistor_margins() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "idle",
        r#"`include "disciplines.vams"
module idle(p,n); inout p,n; electrical p,n,x;
  parameter real en=0;
  analog begin
    V(x) <+ idt(en*(0.3-V(x))/1n, 0.3);
    I(p,n) <+ V(p,n)/1k;
  end
endmodule"#,
    ) {
        return;
    }
    let info = |kind| {
        json::parse(
            &f.repeatable(&["op", "bench.sp", "--osdi", "idle.osdi", "--info", kind])
                .0,
        )
    };
    for en in ["0", "1u"] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "integrator\nV1 a 0 0.5\nR1 a o 1k\nN1 o 0 q\n.model q idle en={en}\n.op\n.end"
            ),
        )
        .unwrap();
        assert!(info("oppoint")["rows"].array().is_empty());
        let caps = info("captab");
        let rows = caps["rows"].array();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0]["path"].string(), "n1");
        let matrix = rows[0]["caps"]["c"].array();
        assert_eq!(matrix.len(), 4);
        assert!(matrix.iter().all(|v| v.number() == 0.));
    }
}

#[test]
fn idle_integrator_has_no_terminal_capacitance_and_driven_rows_stay_singular() {
    let f = Fixture::new();
    // A separate control pin keeps this model eligible for both margin
    // and capacitance reports. Tie it to p for the original excitation.
    if !f.compile_osdi(
        "idle",
        r#"`include "disciplines.vams"
module idle(p,n,ctrl); inout p,n,ctrl; electrical p,n,ctrl,x;
  parameter real en=0, feed=0;
  analog begin
    V(x) <+ idt((feed*V(ctrl,n)+en*(0.3-V(x)))/1n, 0.3);
    I(p,n) <+ V(p,n)/1k;
  end
endmodule"#,
    ) {
        return;
    }
    let write = |params: &str, other: &str| {
        fs::write(
            f.0.join("bench.sp"),
            format!("integrator\nV1 a 0 0.5\nR1 a o 1k\nN1 o 0 o q\n.model q idle {params}\n{other}\n.op\n.end"),
        )
        .unwrap();
    };
    for kind in ["oppoint", "captab"] {
        let args = ["op", "bench.sp", "--osdi", "idle.osdi", "--info", kind];
        let [idle, weak] = ["en=0", "en=1u"].map(|params| {
            write(params, "");
            f.repeatable(&args)
        });
        assert_eq!(idle, weak);
        assert!(idle
            .0
            .contains(r#""c":[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]"#));

        write("feed=1", "");
        assert_eq!(f.run(&args).status.code(), Some(3));
        let mos = "M1 a o 0 0 nm\n.model nm nmos level=1 vto=0.1 kp=100u";
        write("feed=1", mos);
        let (report, warning) = f.repeatable(&args);
        assert!(report.contains(r#""path":"m1""#));
        assert!(report.contains(r#""omitted":["n1"]"#));
        assert!(warning.contains("omitted n1: singular internal conductance"));

        write(
            "feed={drive}",
            &format!("{mos}\n.param drive=0\n.step param drive list 0 1 0 1"),
        );
        let (sweep, warnings) = f.repeatable(&args);
        assert!(sweep.contains(r#""omitted":["n1"]"#));
        assert_eq!(
            sweep
                .matches(r#""reason":"singular internal conductance"#)
                .count(),
            2
        );
        for point in [0, 2] {
            assert!(sweep.contains(&format!(r#""point":{point},"time":null,"path":"n1""#)));
        }
        for point in [1, 3] {
            assert!(sweep.contains(&format!(
                r#""point":{point},"path":"n1","reason":"singular internal conductance"#
            )));
            assert!(warnings.contains(&format!("omitted n1 at point {point}:")));
        }
        eprintln!("verified {kind} with compiled idle.osdi and stepped drive");
    }
}

#[test]
fn issue_1016_static_coupled_losses_limit_the_step() {
    let f = Fixture::new();
    let deck = include_str!("../../../tests/fixtures/issues/1016/w.sp");
    // 4000 harmonics of the 200 ns trapezoid through the distributed
    // RLGC chain matrix exp([0, R+sL; G+sC, 0] * length), at 7.6 ns.
    for (loss, reference) in [
        ("Ro=6 0.5 9", 0.017894251337),
        ("Go=1m 0 1m", 0.018704229811),
    ] {
        fs::write(f.0.join("bench.sp"), deck.replace("Ro=6 0.5 9", loss)).unwrap();
        let (csv, log) = f.repeatable(&["sim", "bench.sp", "--probe", "v(b0),v(b1)", "--profile"]);
        let max: f64 = log_field(&log, "dt_max=").parse().unwrap();
        assert!(max <= 0.5e-9 / 128., "{loss} {max}");
        let mut row = csv.lines().nth(76).unwrap().split(',');
        let t: f64 = row.next().unwrap().parse().unwrap();
        let v: f64 = row.next().unwrap().parse().unwrap();
        assert!(
            (t - 7.6e-9).abs() < 1e-22 && (v - reference).abs() < 0.002,
            "{loss} {t} {v}"
        );
    }
}

#[test]
fn issue_1069_ladder_keeps_all_poles_and_checks_the_transfer() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        include_str!("../../../tests/fixtures/issues/1069/ladder.sp"),
    )
    .unwrap();
    let (csv, _) = f.repeatable(&["pz", "--netlist", "bench.sp"]);
    assert_eq!(csv.lines().count(), 401);
    // The loaded end imposes v[401] = (1 - R/Rload) v[400] on the
    // discrete sine modes. Each pi/400 interval contains one root.
    let width = std::f64::consts::PI / 400.;
    for (line, k) in csv.lines().skip(1).zip((0..400).rev()) {
        let fields: Vec<_> = line.split(',').collect();
        assert_eq!(fields[0], "\"pole\"");
        assert_eq!(fields[3], "0");
        assert!(fields[4].is_empty());
        assert!(fields[5].parse::<f64>().unwrap() <= 1e-6);
        let mut lo = f64::from(k) * width;
        let mut hi = lo + width;
        for _ in 0..55 {
            let t = (lo + hi) / 2.;
            let residual = (401. * t).sin() - 0.995 * (400. * t).sin();
            if (residual > 0.) == (k % 2 == 0) {
                lo = t;
            } else {
                hi = t;
            }
        }
        let pole = fields[2].parse::<f64>().unwrap();
        let expected = -4. * (lo / 2.).sin().powi(2) / (2.5 * 2.5e-12);
        assert!((pole / expected - 1.).abs() < 1e-10, "{line} vs {expected}");
    }
}

#[test]
fn issue_1965_submodule_ddx_uses_the_bound_node_voltage() {
    let src = "module sub(inout electrical x, out);
        analog I(out) <+ -ddx(V(x)*V(x), V(x));
    endmodule
    module m(inout electrical a, o);
        sub u(a, o);
    endmodule";
    let va = zams_vams::compile_vams_for_osdi(src, &Default::default())
        .unwrap()
        .analog_ir
        .emit_openvaf_va();
    assert!(va.contains("ddx((V(m_u_$b1) * V(m_u_$b1)), V(a))"), "{va}");

    let f = Fixture::new();
    if !f.compile_osdi("derivative", &va) {
        return;
    }
    fs::write(
        f.0.join("bench.sp"),
        "derivative as an output
.model mm m_analog
N1 a o mm
Va a 0 0.7
Ro o 0 1
.dc Va 0.7 0.7 1
.print dc v(o)
.end",
    )
    .unwrap();
    let (csv, _) = f.repeatable(&["dc", "bench.sp", "--osdi", "derivative.osdi"]);
    assert_eq!(csv, "source_value,v(o)\n0.7,1.4\n");
}

#[test]
fn issue_1967_positional_diode_area_replays_named_area_draws() {
    let f = Fixture::new();
    for fields in ["{agauss(1,0.05,1)} m=2", "{gauss(1,0.05,1)} off temp=50"] {
        let run = |prefix| {
            fs::write(
                f.0.join("bench.sp"),
                format!("diode area\nI1 0 a 1m\nD1 a 0 dm {prefix}{fields}\n.model dm d is=1e-14\n.op\n.end"),
            )
            .unwrap();
            let (op, _) = f.repeatable(&["op", "bench.sp"]);
            let (mc, _) = f.repeatable(&["mc", "bench.sp", "--probe", "v(a)", "--runs", "8"]);
            (op, mc)
        };
        let (op, mc) = run("");
        let values: Vec<_> = mc
            .lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1)
            .collect();
        assert_eq!(values.len(), 8);
        assert_eq!(op.lines().nth(1), Some(values[0]));
        assert!(values.iter().any(|&v| v != values[0]));
        assert_eq!((op, mc), run("area="), "{fields}");
    }
}

#[test]
fn issue_1903_logged_fatal_aborts_op_and_transient() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "fat",
        r#"`include "disciplines.vams"
module fat(p,n);
 inout p,n; electrical p,n;
 analog begin
  if (V(p,n) > 0.5) $fatal(1,"overvoltage %g",V(p,n));
  I(p,n) <+ V(p,n)*1m;
 end
endmodule"#,
    ) {
        return;
    }
    let deck = "voltage limit\n.model f fat\nV1 a 0 1\nR1 a b 100\nN1 b 0 f\n.op\n.print op v(b) i(v1)\n.end";
    let args = ["op", "bench.sp", "--osdi", "fat.osdi"];
    // Synthetic qualification biases exceed the limit even on this legal deck.
    fs::write(f.0.join("bench.sp"), deck.replace("a 0 1", "a 0 0.1")).unwrap();
    let (csv, log) = f.repeatable(&args);
    assert!(!log.contains("overvoltage"), "{log}");
    let (_, current) = csv.lines().nth(1).unwrap().split_once(',').unwrap();
    assert!((current.parse::<f64>().unwrap() + 0.1 / 1100.).abs() < 1e-14);

    for (analysis, cmd) in [
        (deck.to_owned(), args.as_slice()),
        (
            deck.replace("a 0 1", "a 0 PULSE(0 1 1n 1n 1n 5n 10n)")
                .replace(".op\n.print op", ".tran 1n 4n\n.print tran"),
            &["sim", "bench.sp", "--osdi", "fat.osdi"],
        ),
    ] {
        fs::write(f.0.join("bench.sp"), analysis).unwrap();
        for workers in ["1", "4"] {
            let run = f
                .command(cmd)
                .args(["--threads", workers, "--json"])
                .output()
                .unwrap();
            let json = String::from_utf8(run.stdout).unwrap();
            // The real bias fails at execution time, after qualification.
            assert_eq!(run.status.code(), Some(4), "{json}");
            assert!(json.contains(r#""status":"ERROR","exit_code":4"#), "{json}");
            assert!(json.contains("OSDI fatal: overvoltage"), "{json}");
            assert!(String::from_utf8_lossy(&run.stderr).contains("overvoltage"));
        }
    }
}

#[test]
fn idle_integral_keeps_history_at_unit_backward_euler_coefficient() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "hold",
        r#"`include "disciplines.vams"
module hold(inp,rst,out);
 inout inp,rst,out; electrical inp,rst,out;
 analog V(out) <+ idt(V(inp), 0.25, V(rst)>0.5);
endmodule"#,
    ) {
        return;
    }
    // A stopped ramp has F = 0 and dF + k*dQ = 1 at h = 1 s.
    // Its unit diagonal comes from storage, so keep the nonzero IC.
    let deck = "stopped integrator
.model f hold
Vin a 0 0
Vr r 0 0
N1 a r out f
R2 out 0 1k
.tran 1 32 0 1
.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let (csv, log) = f.repeatable(&[
        "sim",
        "bench.sp",
        "--osdi",
        "hold.osdi",
        "--method",
        "be",
        "--profile",
        "--probe",
        "v(out)",
    ]);
    assert_eq!(log_field(&log, "dt_max=").parse::<f64>().unwrap(), 1.);
    assert!(
        log_field(&log, "dt_hit_max_step=")
            .parse::<usize>()
            .unwrap()
            > 0
    );
    assert_eq!(csv.lines().count(), 33);
    for row in csv.lines().skip(1) {
        let (_, out) = row.split_once(',').unwrap();
        assert_eq!(out.parse::<f64>().unwrap(), 0.25);
    }
}

#[test]
fn issue_1904_integrator_reset_preserves_rc_charge() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "rint",
        r#"`include "disciplines.vams"
module rint(inp,rst,out);
 inout inp,rst,out; electrical inp,rst,out;
 parameter real ic=0;
 analog V(out) <+ idt(1e6*V(inp), ic, V(rst)>0.5);
endmodule
module rvolt(inp,rst,init,out);
 inout inp,rst,init,out; electrical inp,rst,init,out;
 analog V(out) <+ idt(1e6*V(inp), V(init), V(rst)>0.5);
endmodule"#,
    ) {
        return;
    }
    for method in ["trap", "gear", "trbdf2", "be"] {
        let run = |model: &str, reset: &str, supply: &str| {
            let pins = if model == "rvolt" {
                "a r init out"
            } else {
                "a r out"
            };
            let deck = format!(
                "reset through RC
.model f {model}
Vin a 0 1
Vr r 0 {reset}
Vref ref 0 {supply}
Rhi ref init 3k
Rlo init 0 1k
N1 {pins} f
R2 out o2 1k
C2 o2 0 10p
.tran 10n 11u
.end"
            );
            fs::write(f.0.join("bench.sp"), deck).unwrap();
            let (csv, _) = f.repeatable(&[
                "sim",
                "bench.sp",
                "--osdi",
                "rint.osdi",
                "--method",
                method,
                "--probe",
                "v(out),v(o2),v(init)",
            ]);
            let wave = csv
                .lines()
                .skip(1)
                .map(|line| {
                    let mut values = line.split(',').map(|s| s.parse::<f64>().unwrap());
                    std::array::from_fn(|_| values.next().unwrap())
                })
                .collect::<Vec<[f64; 4]>>();
            assert_eq!(wave.len(), 1100, "{model} {method}");
            wave
        };
        let pulse = "PULSE(0 1 2u 10n 10n 1u 3u)";
        let reference = run("rint ic=0.25", pulse, "1");
        let divider = run("rvolt", pulse, "1");
        for (&[t, out, load, init], &[_, expected, rc, _]) in divider.iter().zip(&reference) {
            assert!((init - 0.25).abs() < 1e-12);
            assert!(
                (out - expected).abs() < 1e-8 && (load - rc).abs() < 1e-8,
                "{method} {t}: {out} vs {expected}, RC {load} vs {rc}"
            );
        }
        // Hold reset from t=0. A ramp on the divider also exercises the
        // off-diagonal dF/dV(init) when the previous voltage is no longer exact.
        for [t, out, load, init] in run("rvolt", "1", "1") {
            assert!(
                [out, load, init].iter().all(|v| (v - 0.25).abs() < 1e-10),
                "{method} {t}: {out} {load} {init}"
            );
        }
        for [t, out, _, init] in run("rvolt", "1", "PWL(0 1 1u 1 2u 2)") {
            let expected = 0.25 * (t * 1e6).clamp(1., 2.);
            assert!(
                (init - expected).abs() < 1e-10 && (out - init).abs() < 1e-10,
                "{method} {t}: {out} {init} vs {expected}"
            );
        }
        for (ic, wave) in [(0., run("rint ic=0", pulse, "1")), (0.25, reference)] {
            let at = |index: usize| {
                let [_, out, load, _] = wave[index - 1];
                (out, load)
            };
            // 1 V/us, held from 2.005 to 3.015 us. Five ns into reset the
            // capacitor retains exp(-0.5) of the pre-reset 1.995 V excess.
            // Repeat across three periods to catch stale device stamps.
            for (index, expected) in [
                (190, 1.9),
                (250, 0.),
                (400, 0.985),
                (550, 0.),
                (700, 0.985),
                (850, 0.),
                (1000, 0.985),
            ] {
                let v = at(index).0;
                assert!(
                    (v - ic - expected).abs() < 2e-3,
                    "{method} {ic} {index} {v}"
                );
            }
            let (out, load) = at(201);
            assert!((out - ic).abs() < 1e-8, "{method} {ic} {out}");
            assert!(
                (load - ic - 1.995 * (-0.5_f64).exp()).abs() < 0.01,
                "{method} {ic} {load}"
            );
        }
    }
}

#[test]
fn issue_1912_curved_psp_terminal_still_allows_smaller_steps() {
    // Minimal noise transfer to select PSP qualification. At the first
    // bias the true slope is 0.1 S. The ordinary and 16x secants both
    // miss by more than 0.1%, but two smaller stencils resolve the slope.
    let f = Fixture::new();
    if !f.compile_osdi(
        "curved",
        r#"`include "disciplines.vams"
module PSP103VA(DI, SI, NOII);
 inout DI,SI,NOII; electrical DI,SI,NOII;
 (* units = "" *) real cigid,sdint,sid;
 analog begin
   cigid=1e-4; sdint=1.; sid=1e-12;
   I(NOII) <+ white_noise(1e-12, "igig");
   I(DI,SI) <+ 1e-4*I(NOII) + 1e-6*tanh(1e5*(V(DI,SI)-0.025));
 end
endmodule"#,
    ) {
        return;
    }
    fs::write(
        f.0.join("bench.sp"),
        "curved terminal law
.model f PSP103VA
Vd d 0 0.025
Vs s 0 0
Vn n 0 0
N1 d s n f
.op
.print op i(vd)
.end",
    )
    .unwrap();
    let (csv, _) = f.repeatable(&["op", "bench.sp", "--osdi", "curved.osdi"]);
    assert_eq!(csv.lines().nth(1).unwrap().parse::<f64>().unwrap(), 0.);
}

#[test]
fn issue_1912_psp103_cold_power_switch_matches_parallel_devices() {
    let f = Fixture::new();
    let lib = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    if !lib.is_file() {
        eprintln!("optional PSP103 library unavailable");
        return;
    }
    let current = |devices: &str, temp: i32| {
        let deck = format!(
            "power switch
.model mn psp103va type=1
Vd d 0 1.2
Vg g 0 1.2
Vs s 0 0
Vb b 0 0
{devices}
.temp {temp}
.op
.end"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let (csv, _) = f.repeatable(&[
            "dc",
            "--netlist",
            "bench.sp",
            "--osdi",
            lib.to_str().unwrap(),
            "--probe",
            "i(vd)",
        ]);
        csv.lines().nth(1).unwrap().parse::<f64>().unwrap()
    };
    for temp in [0, -40] {
        let single = current("N1 d g s b mn w=10u l=0.1u m=4000", temp);
        let parallel = current(
            "N1 d g s b mn w=10u l=0.1u m=2000\nN2 d g s b mn w=10u l=0.1u m=2000",
            temp,
        );
        assert!(
            (single - parallel).abs() < 1e-8,
            "{temp}: {single} {parallel}"
        );
        if temp == 0 {
            assert!((single + 47.7238).abs() < 1e-4, "{single}");
        }
    }
}

#[test]
fn issue_1914_coupled_amplifier_corner_is_independent_of_card_order() {
    let f = Fixture::new();
    let deck = "coupled amplifier
RL out 0 10k
Vin s 0 PULSE(0 10m 1u 0.1u 0.1u 2u 5u)
C1 s b 1u
R1 vcc b 47k
R2 b 0 10k
Vcc vcc 0 10
Rc vcc c 2k
Re e 0 1k
Q1 c b e qn
C2 c out 1u
.model qn npn(bf=100)
.tran 50n 20u
.meas tran vo find v(out) at=2.5u
.end";
    for (net, expected) in [
        (deck.to_owned(), -0.0160428),
        (
            deck.replace("PULSE(0 10m 1u 0.1u 0.1u 2u 5u)", "SIN(0 10m 100k)"),
            -0.0160407,
        ),
        (
            deck.replace("Q1 c b e qn", "M1 c b e 0 qn w=10u l=1u")
                .replace("npn(bf=100)", "nmos(level=1 vto=0.5 kp=100u)"),
            -0.0077795,
        ),
    ] {
        let reordered = net
            .replace("RL out 0 10k\n", "")
            .replace(".model", "RL out 0 10k\n.model");
        for input in [net, reordered] {
            fs::write(f.0.join("bench.sp"), &input).unwrap();
            let (_, log) = f.repeatable(&["sim", "bench.sp", "--probe", "v(out)"]);
            // Compare at 2.5 us with the ngspice reference to within 2 uV.
            let v = log_field(&log, "vo = ");
            assert!(
                (v.parse::<f64>().unwrap() - expected).abs() < 2e-6,
                "{input}\n{v}"
            );
        }
    }
}

#[test]
fn issue_1130_only_circuit_biases_emit_model_messages() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "wrn",
        include_str!("../../../tests/fixtures/issues/1130/wrn.va"),
    ) {
        return;
    }
    let deck = include_str!("../../../tests/fixtures/issues/1130/wrn.sp");
    let args = [
        "dc",
        "--netlist",
        "bench.sp",
        "--osdi",
        "wrn.osdi",
        "--probe",
        "v(a),i(V1)",
    ];
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let (csv, log) = f.repeatable(&args);
    assert!(
        csv.contains("0.1,-0.0001") && !log.contains("OSDI("),
        "{csv} {log}"
    );
    let inspect = f.run(&["pdk", "inspect", "--osdi", "wrn.osdi"]);
    assert!(
        inspect.status.success() && !String::from_utf8_lossy(&inspect.stderr).contains("OSDI("),
        "{inspect:?}"
    );
    fs::write(f.0.join("bench.sp"), deck.replace("0.1", "0.5")).unwrap();
    let (_, log) = f.repeatable(&args);
    let warning = "OSDI(warn): overvoltage: V=0.5 exceeds vmax=0.4";
    assert!(
        log.contains(warning)
            && log
                .lines()
                .filter(|l| l.contains("OSDI("))
                .all(|l| l.contains(warning)),
        "{log}"
    );
}

#[test]
fn issue_1108_switch_preserves_warm_osdi_storage() {
    let f = Fixture::new();
    let check = |deck: &str, library: &str, output: &str, expected: f64| {
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let (csv, _) = f.repeatable(&["sim", "bench.sp", "--osdi", library, "--probe", output]);
        assert_eq!(csv.lines().count(), 201);
        for row in csv.lines().skip(1) {
            let v: f64 = row.split_once(',').unwrap().1.parse().unwrap();
            assert!((v - expected).abs() < 1e-6, "{row}");
        }
    };
    if f.compile_osdi(
        "rth",
        include_str!("../../../tests/fixtures/issues/1108/rth.va"),
    ) {
        // KCL with the steady-state temperature rise 0.3 * v^2 K.
        check(
            include_str!("../../../tests/fixtures/issues/1108/sw.sp"),
            "rth.osdi",
            "v(out)",
            1.00015006754,
        );
        fs::write(
            f.0.join("bench.sp"),
            include_str!("../../../tests/fixtures/issues/1108/power.sp"),
        )
        .unwrap();
        let (csv, _) = f.repeatable(&["sim", "bench.sp", "--osdi", "rth.osdi", "--probe", "i(V1)"]);
        assert_eq!(csv.lines().count(), 2001);
        for (ns, row) in (1..).zip(csv.lines().skip(1)) {
            let current: f64 = row.split_once(',').unwrap().1.parse().unwrap();
            // Power quadruples at 1 us. Heat is continuous, then relaxes
            // to the new steady state with a 300 ns time constant.
            let (v, rise) = if ns < 1000 {
                (1., 0.3)
            } else {
                (2., 1.2 - 0.9 * (f64::from(1000 - ns) / 300.).exp())
            };
            assert!(
                (current + v * 1e-3 * (1. - 1e-3 * rise)).abs() < 1e-10,
                "{row}"
            );
        }
    }
    let vbic = osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if vbic.is_file() {
        let deck = include_str!("../../../tests/fixtures/issues/1108/vbic.sp");
        let library = vbic.to_str().unwrap();
        // ngspice-47 with the same four-terminal VBIC descriptor.
        check(deck, library, "v(c)", 1.134546028);
        let step = deck.replace("S1 vdd x ctrl 0 sm", "Istep vdd 0 PWL(0 0 50n 0 50n 1m)");
        check(&step, library, "v(c)", 1.134546028);
        let cold = deck.replace("sw_et=1 rth=300 cth=1n", "sw_et=0 rth=300");
        check(&cold, library, "v(c)", 1.136997876);

        let corner = osdi_dir::osdi_dir().join("pdk_models/ihp-sg13g2-models/models/cornerHBT.lib");
        if corner.is_file() {
            let hbt = include_str!("../../../tests/fixtures/issues/1108/hbt.sp")
                .replace("cornerHBT.lib", corner.to_str().unwrap());
            check(&hbt, library, "v(c)", 1.47587459013);
            // The first noise cell projects the warm state at time zero.
            for (method, seed) in [("trap", 1), ("be", 4)] {
                let noisy = hbt.replace(
                    "S1 vdd x ctrl 0 sm",
                    &format!(".trannoise fmax=100meg seed={seed} flicker=yes"),
                );
                fs::write(f.0.join("bench.sp"), noisy).unwrap();
                let (csv, _) = f.repeatable(&[
                    "sim", "bench.sp", "--osdi", library, "--method", method, "--probe", "v(c)",
                ]);
                assert_eq!(csv.lines().count(), 201);
                for row in csv.lines().skip(1) {
                    let v: f64 = row.split_once(',').unwrap().1.parse().unwrap();
                    assert!((v - 1.47587459013).abs() < 1e-3, "{row}");
                }
            }
        }
    }
}

#[test]
fn switch_jump_keeps_diode_charge_and_bipolar_kcl_on_sparse_retry() {
    use std::fmt::Write;

    // Three cells from a larger array. Cin stands in for the other input
    // loads, so the switch jump requires the differentiated source law.
    let mut deck = String::from(
        "Sparse switch jump
         Vdd vdd 0 1.8
         Vin in 0 pulse(0 1.8 1n .2n .2n 3n 8n)
         .model d1 d cjo=.1p rs=20 n=1.1
         .model qn npn br=2 rb=100 re=2 rc=20 cjc=.03p tf=10p xcjc=.6
         .model sw1 sw vt=.9 vh=.1 ron=100 roff=1meg
         Rb26 in b26 5k
         Q26 o26 b26 0 qn m=2
         R26 vdd o26 5k
         S6 vdd o6 in 0 sw1
         R6 o6 0 47k
         D13 in o13 d1 area=3
         R13 o13 0 5k
         C13 o13 0 10f
         Cin in 0 1f\n",
    );
    // Bring the 12 states just past the 64-state ordered fallback.
    for i in 0..53 {
        writeln!(deck, "Rz{i} z{i} 0 1k").unwrap();
    }
    deck.push_str(".options reltol=1e-5\n.tran 10p 1.15n 0 10p\n.end\n");
    let f = Fixture::new();
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let (csv, _) = f.repeatable(&[
        "sim",
        "bench.sp",
        "--method",
        "trap",
        "--probe",
        "v(o13),v(o26),v(o6)",
    ]);
    let last = csv.lines().last().unwrap();
    let values: Vec<f64> = last.split(',').map(|s| s.parse().unwrap()).collect();
    // Compare the diode and collector with the pre-regression Trap trace
    // after the 1 V crossing. The closed switch forms a resistive divider.
    assert_eq!(values.len(), 4);
    assert!((values[0] - 1.15e-9).abs() < 1e-22);
    assert!((values[1] - 1.245823845).abs() < 1e-6, "{last}");
    assert!((values[2] - 2.245790374).abs() < 1e-6, "{last}");
    assert!((values[3] - 1.8 * 470. / 471.).abs() < 1e-12, "{last}");
}

#[test]
fn issue_1458_coupled_osdi_flux_survives_steps_uic_and_switches() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "windings",
        r#"`include "disciplines.vams"
module windings(a,ar,b,br); inout a,ar,b,br; electrical a,ar,b,br;
  parameter real r=0;
  branch (a,ar) p1;
  branch (b,br) p2;
  analog begin
    V(p1) <+ ddt(20u*I(p1)+18u*I(p2))+r*I(p1);
    V(p2) <+ ddt(18u*I(p1)+20u*I(p2))+r*I(p2);
  end
endmodule"#,
    ) {
        return;
    }
    let run = |elements: &str, test: &str| {
        let deck = format!("windings\nR1 in a 1k\nR2 b 0 500\n{elements}\n{test}\n.end\n");
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let (_, log) = f.repeatable(&["sim", "bench.sp", "--osdi", "windings.osdi"]);
        let volts = |field| log_field(&log, field).parse::<f64>().unwrap();
        if test.contains("post_a") {
            // One femtosecond after the step both winding currents are
            // still within 1 nA of zero through the external resistors.
            assert!((volts("post_a = ") - 1.).abs() < 1e-6, "{log}");
            assert!(volts("post_b = ").abs() < 5e-7, "{log}");
        }
        volts("result = ")
    };
    let step = "V1 in 0 PWL(0 0 0.2u 0 0.2u 1)
.tran 1n 0.5u
.meas tran post_a find v(a) at=0.200000001u
.meas tran post_b find v(b) at=0.200000001u
.meas tran result find v(a) at=0.201u";
    let uic = "V1 in 0 1
C2 b 0 100p
C3 a 0 20p
.ic v(b)=0.3 v(a)=0.5 v(in)=1
.tran 10n 2u uic
.meas tran result find v(a) at=10n";
    let switch = "V1 in 0 SIN(0 1 1meg)
C1 a 0 100p
C2 b 0 100p
Vc c 0 PULSE(0 1 1.1u 1n 1n 10u 20u)
S1 b d c 0 sm
R3 d 0 1k
.model sm sw ron=1 roff=1g vt=0.5 vh=0
.tran 10n 3u
.meas tran result max v(b) from=1.2u to=3u";
    for (test, r, native) in [
        (step, 0, "L1 a 0 20u\nL2 b 0 20u"),
        (uic, 2, "Ra a a1 2\nRb b b1 2\nL1 a1 0 20u\nL2 b1 0 20u"),
        (switch, 0, "L1 a 0 20u\nL2 b 0 20u"),
    ] {
        let expected = run(&format!("{native}\nK1 L1 L2 0.9"), test);
        let value = run(&format!("N1 a 0 b 0 mo\n.model mo windings r={r}"), test);
        // The native and OSDI solvers choose different adaptive samples.
        assert!(
            (value / expected - 1.).abs() < 1e-3,
            "{test}: {value} vs {expected}"
        );
    }
}

#[test]
fn issue_1458_implicit_ddt_survives_an_unrelated_switch() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "caps",
        r#"`include "disciplines.vams"
module cv(p,n); inout p,n; electrical p,n; real v;
  analog begin v=V(p,n); I(p,n) <+ 200p*(1+0.2*v)*ddt(v); end
endmodule
module cq(p,n); inout p,n; electrical p,n; real v;
  analog begin v=V(p,n); I(p,n) <+ ddt(200p*(v+0.1*v*v)); end
endmodule"#,
    ) {
        return;
    }
    let sample = |model| {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "capacitor
V1 in 0 SIN(0.5 0.8 1meg)
R1 in a 1k
N1 a b mo
R2 b 0 500
.model mo {model}
Vc c 0 PULSE(0 1 0.5u 1n 1n 10u 20u)
S1 in z c 0 sm
R9 z 0 1k
.model sm sw ron=1 roff=1g vt=0.5 vh=0
.tran 10n 2u
.meas tran vb find v(b) at=1u
.end\n"
            ),
        )
        .unwrap();
        let (_, log) = f.repeatable(&["sim", "bench.sp", "--osdi", "caps.osdi"]);
        log_field(&log, "vb = ").parse::<f64>().unwrap()
    };
    let (actual, expected) = (sample("cv"), sample("cq"));
    assert!((actual - expected).abs() < 1e-6, "{actual} vs {expected}");
}

#[test]
fn issue_1108_inductor_flux_survives_cold_and_warm_steps() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "ind",
        include_str!("../../../tests/fixtures/issues/1108/ind.va"),
    ) {
        return;
    }
    let deck = include_str!("../../../tests/fixtures/issues/1108/step.sp");
    for step in ["0 1u 0 1u 1", "1 1u 1 1u 2"] {
        fs::write(f.0.join("bench.sp"), deck.replace("0 1u 0 1u 1", step)).unwrap();
        let (csv, _) = f.repeatable(&["sim", "bench.sp", "--osdi", "ind.osdi", "--probe", "v(o)"]);
        let v: f64 = csv
            .lines()
            .nth(2000)
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert!((v - (-1_f64).exp()).abs() < 1e-6, "{step} {v}");
    }
}

#[test]
fn issue_1139_uic_initializes_integrators_and_respects_explicit_state() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "integ",
        include_str!("../../../tests/fixtures/issues/1139/integ.va"),
    ) {
        return;
    }
    let deck = include_str!("../../../tests/fixtures/issues/1139/uic.sp");
    for (ic, initial) in [
        ("", 0.25),
        (".ic v(a)=1 v(o)=0.25", 0.25),
        (".ic v(n1.implicit_equation_0)=0.6", 0.6),
        (".ic v(n1.implicit_equation_0)=0", 0.),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            deck.replace(".tran", &format!("{ic}\n.tran")),
        )
        .unwrap();
        let (csv, log) =
            f.repeatable(&["sim", "bench.sp", "--osdi", "integ.osdi", "--probe", "v(o)"]);
        assert!(!log.contains("did not converge"), "{log}");
        assert_eq!(csv.lines().count(), 1001);
        for row in csv.lines().skip(1) {
            let (time, volts) = row.split_once(',').unwrap();
            let expected = initial + 1e6 * time.parse::<f64>().unwrap();
            assert!(
                (volts.parse::<f64>().unwrap() - expected).abs() < 1e-10,
                "{row}"
            );
        }
    }
    assert!(f.compile_osdi(
        "quad",
        include_str!("../../../tests/fixtures/issues/1139/quad.va")
    ));
    fs::write(
        f.0.join("bench.sp"),
        include_str!("../../../tests/fixtures/issues/1139/quad.sp"),
    )
    .unwrap();
    let (csv, _) = f.repeatable(&[
        "sim",
        "bench.sp",
        "--osdi",
        "quad.osdi",
        "--probe",
        "v(x),v(y)",
    ]);
    assert_eq!(csv.lines().count(), 1001);
    for row in csv.lines().skip(1) {
        let mut values = row.split(',').map(|s| s.parse::<f64>().unwrap());
        let angle = std::f64::consts::TAU * 1e6 * values.next().unwrap();
        for expected in [angle.cos(), angle.sin()] {
            assert!((values.next().unwrap() - expected).abs() < 5e-5, "{row}");
        }
    }
}

#[test]
fn issue_2068_scaled_idt_voltage_and_inductor_current() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "scaled",
        r#"`include "disciplines.vams"
module scaled(i,o);
  inout i,o; electrical i,o;
  analog V(o) <+ 1e9*idt(V(i), 0);
endmodule
module coil(p,n);
  inout p,n; electrical p,n;
  analog I(p,n) <+ idt(V(p,n), 0)/1e-9;
endmodule"#,
    ) {
        return;
    }
    // Run separately so each integral must control the step on its own.
    // At half a period the integral of sin(w*t) is 2/w. V1 supplies the coil.
    for (model, load, probe, sign) in [
        ("scaled", "N1 i o mm\nR1 o 0 1k", "v(o)", 1.),
        ("coil", "N1 i 0 mm", "i(V1)", -1.),
    ] {
        let deck = format!(
            "Scaled integral
V1 i 0 SIN(0 1 100meg)
{load}
.model mm {model}
.options reltol=1e-6 trtol=1
.tran 1.25n 5n 0 1.25n
.end"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        for method in ["trap", "gear"] {
            let (csv, log) = f.repeatable(&[
                "sim",
                "bench.sp",
                "--osdi",
                "scaled.osdi",
                "--method",
                method,
                "--probe",
                probe,
                "--profile",
            ]);
            let dt: f64 = log_field(&log, "dt_max=").parse().unwrap();
            let (_, last) = csv.lines().last().unwrap().split_once(',').unwrap();
            let value: f64 = last.parse().unwrap();
            let expected = sign * 2e9 / (std::f64::consts::TAU * 1e8);
            // Even the largest accepted step must be well below the 1.25 ns cap.
            assert!(dt < 0.25e-9, "{method} {model}: {dt}");
            assert!(
                (value / expected - 1.).abs() < 3e-4,
                "{method} {model}: {value}"
            );
        }
    }
}

#[test]
fn issue_2068_cascaded_laplace_with_dc_offset() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "lpf2",
        r#"`include "disciplines.vams"
module lpf2(i,o);
  inout i,o; electrical i,o;
  parameter real w = 1e9; parameter real q = 0.7;
  analog V(o) <+ laplace_nd(V(i), {1}, {1, 1/(q*w), 1/(w*w)});
endmodule"#,
    ) {
        return;
    }
    for (amplitude, w) in [(1., 1e9), (1e-3, 1e9), (1., 1e10)] {
        let deck = format!(
            "Cascaded filters
V1 i 0 SIN(0.4 {amplitude} 1meg)
N1 i a mb
N2 a b mb
R1 b 0 1k
.model mb lpf2 w={w} q=0.7
.tran 5n 1u
.meas tran x FIND v(b) AT=0.5u
.end"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        // At half a period the steady-state sine response is -Im(H²).
        let r = std::f64::consts::TAU * 1e6 / w;
        let (a, b) = (1. - r * r, r / 0.7);
        let expected = 2. * a * b / (a * a + b * b).powi(2);
        for method in ["trap", "gear"] {
            let (_, log) = f.repeatable(&[
                "sim",
                "bench.sp",
                "--osdi",
                "lpf2.osdi",
                "--method",
                method,
                "--probe",
                "v(a),v(b)",
                "--profile",
            ]);
            let steps: usize = log_field(&log, "accepted=").parse().unwrap();
            let x: f64 = log_field(&log, "x = ").parse().unwrap();
            assert!(steps < 1000, "{method} {amplitude} {w}: {steps}");
            assert!(
                ((x - 0.4) / amplitude - expected).abs() < 5e-6,
                "{method} {amplitude} {w}: {x}"
            );
        }
    }
}

#[test]
fn issue_2069_transition_comparator_resolves_output_edges() {
    use std::f64::consts::{PI, TAU};

    let f = Fixture::new();
    if !f.compile_osdi(
        "cmp",
        r#"`include "disciplines.vams"
module cmpt(i,o);
  inout i,o; electrical i,o;
  parameter real vt = 0.5; parameter real tr = 1n;
  analog V(o) <+ transition(V(i) > vt ? 1.8 : 0.0, 0, tr);
endmodule
module cload(p,n);
  inout p,n; electrical p,n;
  analog I(p,n) <+ ddt(1p*V(p,n));
endmodule"#,
    ) {
        return;
    }
    for (freq, vt, tr, load, pulses) in [
        (1e6, 0.5, "1n", "", 3.),
        (1.3e6, 0.6, "10n", "", 4.),
        (1e6, 0.5, "1n", "C1 o 0 1p", 3.),
        (1e6, 0.5, "1n", "Vsense o a 0\nC1 a 0 1p", 3.),
        (1e6, 0.5, "1n", "N2 o 0 mc", 3.),
        (1e6, 0.5, "1n", "Vsense o a 0\nN2 a 0 mc", 3.),
    ] {
        let metered = load.starts_with("Vsense");
        let (probe, charge) = if metered {
            // One complete rising edge, with the 1 kΩ load upstream of the meter.
            (
                "v(o),i(Vsense)",
                ".meas tran charge INTEG i(Vsense) FROM=0.75u TO=1.25u",
            )
        } else {
            ("v(o)", "")
        };
        let deck = format!(
            "Comparator
V1 i 0 SIN(0.5 0.5 {freq})
N1 i o mm
R1 o 0 1k
{load}
.model mm cmpt vt={vt} tr={tr}
.model mc cload
.tran 5n 3u
.meas tran q INTEG v(o) FROM=0 TO=3u
{charge}
.end"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        // Equal rise and fall times preserve the area of each pulse.
        let width = (PI - 2. * (2_f64 * vt - 1.).asin()) / (TAU * freq);
        let expected = 1.8 * pulses * width;
        for method in ["trap", "trbdf2", "gear", "be"] {
            let (_, log) = f.repeatable(&[
                "sim",
                "bench.sp",
                "--osdi",
                "cmp.osdi",
                "--method",
                method,
                "--probe",
                probe,
                "--profile",
            ]);
            let area: f64 = log_field(&log, "q = ").parse().unwrap();
            let steps: usize = log_field(&log, "accepted=").parse().unwrap();
            let limit = if method == "be" { 7000 } else { 2000 };
            assert!(steps < limit, "{method} {freq} {load}: {steps}");
            if metered {
                // INTEG uses endpoint trapezoids even for Gear and backward Euler.
                let coulombs: f64 = log_field(&log, "charge = ").parse().unwrap();
                let tolerance = match method {
                    "be" => 1e-2,
                    "gear" => 3e-3,
                    _ => 1e-3,
                };
                assert!(
                    (coulombs / (1e-12 * 1.8) - 1.).abs() < tolerance,
                    "{method} {load}: {coulombs}"
                );
            }
            assert!(
                (area / expected - 1.).abs() < 1e-3,
                "{method} {freq} {load}: {area}"
            );
        }
    }
}

#[test]
fn sim_checks_signed_capacitance_at_each_node() {
    let f = Fixture::new();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(a)"];
    let write = |caps: &str| {
        let deck = format!(
            "Signed capacitors\nV1 in 0 1\nR1 in a 1k\nR2 x 0 1k\n{caps}\n.tran 1n 2n\n.end\n"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
    };
    for caps in [
        "Cbig x 0 1\nCc x a 1f\nCneg a 0 -0.9p",
        "Cbig x 0 1m\nCc x a 0.1f\nCneg a 0 -0.9f",
    ] {
        write(caps);
        let run = f.run(&args);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success(), "{caps}");
        assert!(
            err.contains("cneg") && err.contains("node a (net capacitance"),
            "{err}"
        );
    }
    for caps in [
        "Cbig x a 1m\nCneg a 0 -0.9f",
        "Cbig x a 1\nCneg a 0 -0.9p",
        "C1 x y 1\nC2 y a 1\nCneg a 0 -0.9p\nR3 y 0 1k",
        "Cbig x a 1m\nCpos x 0 0.8f\nCneg a 0 -0.9f",
        "C1 x a 1\nC2 y b 1\nCneg a b -0.9p\nR3 y 0 1k\nR4 b 0 1k",
    ] {
        // The first deck previously exited successfully with v(a) ≈ -7.9e95 V.
        let deck = format!(
            "Series capacitors\nV1 in 0 PULSE(0 1 0 1p 1p 200p 400p)\n\
             R1 in a 1k\nR2 x 0 1k\n{caps}\n.tran 0.05p 100p\n.end\n"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let run = f.run(&args);
        let err = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(3), "{caps}: {err}");
        assert!(run.stdout.is_empty(), "{caps}");
        assert!(
            err.contains("cneg") && err.contains("positive semidefinite"),
            "{err}"
        );
    }
    write("Cbig x a 1m\nCpos x 0 1f\nCneg a 0 -0.9f");
    assert_eq!(f.success(&args).lines().count(), 3);
    write("C1 a 0 0.1f\nC2 a 0 0.7f\nC3 a 0 -0.8f");
    let samples = f.success(&args);
    assert_eq!(samples.lines().count(), 3);
    for row in samples.lines().skip(1) {
        let v = row.split_once(',').unwrap().1.parse::<f64>().unwrap();
        assert!((v - 1.).abs() < 1e-12, "{row}");
    }
}

#[cfg(unix)]
#[test]
fn osdi_source_warning_precedes_cached_descriptor_rejection() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical a,b);\nanalog I(a,b) <+ absdelay(V(a,b), 1p);\nendmodule",
    )
    .unwrap();
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_compat.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC", "-DABSDELAY"])
        .arg(source)
        .args(["-lm", "-o"])
        .arg(f.0.join("mock.osdi"))
        .status()
        .unwrap()
        .success());
    executable::write(
        &f.0.join("compiler"),
        "#!/bin/sh\ncp \"$(dirname \"$0\")/mock.osdi\" model.osdi\n",
    )
    .unwrap();
    let compiler = ["--openvaf-bin", "compiler"];
    let compiled = f.run(&[&["compile", "load.vams"][..], &compiler].concat());
    let warning = String::from_utf8(compiled.stderr).unwrap();
    assert!(
        compiled.status.success()
            && warning.contains("VAMS-OSDI001")
            && warning.contains("(2:")
            && warning.contains("absdelay"),
        "{warning}"
    );
    fs::remove_file(f.0.join("mock.osdi")).unwrap();
    let run = f.run(&[SIM, &["--vams", "load.vams"], &compiler].concat());
    let err = String::from_utf8(run.stderr).unwrap();
    assert!(!run.status.success() && run.stdout.is_empty());
    assert!(
        err.starts_with(&warning) && err.contains(r#""extension":"absdelay","action":"rejected""#),
        "{err}"
    );
}

fn openvaf_compiler() -> Option<PathBuf> {
    zams_cli::env_compat::OPENVAF_BIN
        .absolute_path()
        .unwrap()
        .or_else(|| {
            std::env::split_paths(&std::env::var_os("PATH")?)
                .filter(|p| p.is_absolute())
                .map(|p| p.join(format!("openvaf-r{}", std::env::consts::EXE_SUFFIX)))
                .find(|p| p.is_file())
        })
}

#[test]
fn issue_1869_typed_vams_and_compile_require_an_unambiguous_top() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "divider\nVa a 0 2\nRb b 0 1k\n.op\n.print op v(b) i(va)\n.end",
    )
    .unwrap();
    let one = "module res1k(inout electrical a,b); analog I(a,b) <+ V(a,b)/1k; endmodule";
    let three = one.replace("1k", "3k");
    let typed = ["op", "bench.sp", "--typed-vams", "load.vams"];
    let compiler = openvaf_compiler();
    for src in [format!("{one}\n{three}"), format!("{three}\n{one}")] {
        fs::write(f.0.join("load.vams"), src).unwrap();
        for args in [
            &typed[..],
            &["compile", "load.vams", "--openvaf-bin", "missing"],
        ] {
            let run = f.run(args);
            assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(
                err.contains("res1k, res3k") && err.contains("--top"),
                "{err}"
            );
        }
        for (name, row) in [("res1k", "1,-0.001"), ("res3k", "0.5,-0.0005")] {
            let (csv, _) = f.repeatable(&[&typed[..], &["--top", name]].concat());
            assert_eq!(csv.lines().nth(1), Some(row));
            if let Some(bin) = &compiler {
                let path = f.success(&[
                    "compile",
                    "load.vams",
                    "--openvaf-bin",
                    bin.to_str().unwrap(),
                    "--top",
                    name,
                ]);
                let va = fs::read_to_string(PathBuf::from(path.trim()).with_file_name("model.va"))
                    .unwrap();
                assert!(va.contains(&format!("module {name}_analog(")), "{va}");
            }
        }
    }
}

#[test]
fn issue_1870_typed_vams_and_compiled_integer_comparisons_agree() {
    let f = Fixture::new();
    let src = "module sel(inout electrical a,b,c,d,e,f);
        parameter integer N=7, two=2, mode=1;
        parameter real vt=0.5, vh=1;
        analog begin
            I(a) <+ -1m*(mode ? N : (vh>vt));
            I(b) <+ -1m*((mode==0) ? (vh>vt) : N);
            I(c) <+ -1m*(two == (vh>vt));
            I(d) <+ -1m*(mode ? N : 1);
            I(e) <+ -1m*((vh>vt) != two);
            I(f) <+ -1m*(mode ? N : (!(vh<vt) && mode));
        end
    endmodule";
    let deck = "integer comparisons
Ra a 0 1k
Rb b 0 1k
Rc c 0 1k
Rd d 0 1k
Re e 0 1k
Rf f 0 1k
.op
.print op v(a) v(b) v(c) v(d) v(e) v(f)
.end";
    fs::write(f.0.join("load.vams"), src).unwrap();
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let (typed, _) = f.repeatable(&["op", "bench.sp", "--typed-vams", "load.vams"]);
    assert_eq!(typed.lines().nth(1), Some("7,7,0,7,1,7"));

    // Check the emitted model even when the external compiler is absent.
    let va = zams_vams::compile_vams_for_osdi(src, &Default::default())
        .unwrap()
        .analog_ir
        .emit_openvaf_va();
    assert_eq!(va.matches("((vh > vt) ? 1 : 0)").count(), 4, "{va}");
    let Some(bin) = openvaf_compiler() else {
        eprintln!("optional openvaf-r unavailable");
        return;
    };
    let path = f.success(&[
        "compile",
        "load.vams",
        "--openvaf-bin",
        bin.to_str().unwrap(),
    ]);
    let compiled = deck.replace(".op", ".model mm sel_analog\nN1 a b c d e f mm\n.op");
    fs::write(f.0.join("bench.sp"), &compiled).unwrap();
    let args = ["op", "bench.sp", "--osdi", path.trim()];
    assert_eq!(f.repeatable(&args).0, typed);
    fs::write(
        f.0.join("bench.sp"),
        compiled.replace("sel_analog", "sel_analog mode=0"),
    )
    .unwrap();
    assert_eq!(f.repeatable(&args).0.lines().nth(1), Some("1,1,0,1,1,0"));
}

#[test]
fn recursive_vams_instances_report_the_cycle_in_both_cli_paths() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "cycle\nVbias rail 0 1\n.tran 1n 2n\n.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module a; b child(); endmodule
module b; a back(); endmodule
module top; a root(); endmodule",
    )
    .unwrap();
    for args in [
        vec!["compile", "load.vams"],
        [SIM, &["--typed-vams", "load.vams", "--top", "a"]].concat(),
    ] {
        let run = f.run(&args);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success() && run.status.code().is_some(),
            "{err}"
        );
        assert!(run.stdout.is_empty());
        assert!(
            err.contains("load.vams:2:") && err.contains("VAMS-ELAB009"),
            "{err}"
        );
        assert!(err.contains("a -> b -> a") && err.contains("back"), "{err}");
    }
}

#[test]
fn typed_rc_matches_builtin_transient_at_every_print_time() {
    let f = Fixture::new();
    let bench = "driven RC\nIport out 0 0\nVdrive vin 0 PWL(0 0 10n 1 100n 1 110n 0)\n.tran 2n 200n 0 1n\n.end";
    let native = bench.replace(".tran", "R1 vin out 1k\nR2 out 0 2k\nC1 out 0 50p\n.tran");
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(out)"];
    fs::write(f.0.join("bench.sp"), native).unwrap();
    let reference = f.success(&args);
    fs::write(f.0.join("bench.sp"), bench).unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module rc(inout electrical vin,out); analog begin
         I(vin,out) <+ V(vin,out)/1000;
         I(out,gnd) <+ V(out,0)/2000 + ddt(50e-12*V(out));
         end endmodule",
    )
    .unwrap();
    let actual = f.success(&[&args[..], &["--typed-vams", "load.vams", "--top", "rc"]].concat());
    assert_eq!(actual.lines().count(), 101);
    assert_eq!(actual.lines().count(), reference.lines().count());
    let mut peak = 0f64;
    for (actual, expected) in actual.lines().skip(1).zip(reference.lines().skip(1)) {
        let (t, v) = actual.split_once(',').unwrap();
        let (tr, vr) = expected.split_once(',').unwrap();
        assert_eq!(t, tr);
        let v = v.parse::<f64>().unwrap();
        peak = peak.max(v);
        assert!(
            (v - vr.parse::<f64>().unwrap()).abs() <= 1e-6,
            "{t}: {v} vs {vr}"
        );
    }
    assert!(peak > 0.5);
}

#[test]
fn typed_floating_three_terminal_vccs_matches_builtin_exactly() {
    let f = Fixture::new();
    let bench = "floating output\nVctrl ctrl 0 PWL(0 1.5 2n 2.5 4n 0.5)\nVref n 0 0.5\nRload p 0 2\n.tran 1n 4n\n.end";
    let args = [
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(p),i(vref),i(vctrl)",
    ];
    fs::write(
        f.0.join("bench.sp"),
        bench.replace(".tran", "Gm p n ctrl n 0.25\n.tran"),
    )
    .unwrap();
    let reference = f.success(&args);
    fs::write(f.0.join("bench.sp"), bench).unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module gm(inout electrical ctrl,n,p); analog I(p,n) <+ 0.25*V(ctrl,n); endmodule",
    )
    .unwrap();
    let actual = f.success(&[&args[..], &["--typed-vams", "load.vams"]].concat());
    assert_eq!(actual, reference);
    assert_eq!(actual.lines().count(), 5);
    assert_eq!(
        actual
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap(),
        -0.75
    );
}

#[test]
fn typed_child_ground_formal_requires_a_connection() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "bias\nVbias rail 0 1\n.tran 1n 2n\n.end",
    )
    .unwrap();
    let args = [SIM, &["--typed-vams", "load.vams"]].concat();
    for name in ["gnd", "GND", "refnode"] {
        let source = format!(
            "module leaf(inout electrical p,{name});
            analog I(p,{name}) <+ V(p,{name})/1000;
            endmodule
            module top(inout electrical rail); leaf u(.p(rail)); endmodule"
        );
        for omitted in [
            source.clone(),
            source.replace("analog", &format!("ground {name}; analog")),
        ] {
            fs::write(f.0.join("load.vams"), omitted).unwrap();
            let run = f.run(&args);
            let err = String::from_utf8(run.stderr).unwrap();
            assert!(
                !run.status.success() && err.contains("VAMS-TYPE001") && err.contains(name),
                "{err}"
            );
        }
        let connected = source.replace(".p(rail)", &format!(".p(rail),.{name}(gnd)"));
        fs::write(f.0.join("load.vams"), connected).unwrap();
        f.success(&args);
    }
}

#[test]
fn typed_sim_reports_unsupported_operator_at_its_source_line() {
    let f = Fixture::new();
    for (op, args, col) in [
        ("idt", "0", 3),
        ("ddx", "V(rail), I(rail)", 16),
        ("absdelay", "V(rail), V(rail)", 21),
    ] {
        fs::write(f.0.join("load.vams"), format!("module load(inout electrical rail);\nanalog I(rail) <+ V(rail) +\n  {op}({args});\nendmodule")).unwrap();
        let run = f.run(&[SIM, &["--typed-vams", "load.vams"]].concat());
        let err = String::from_utf8(run.stderr).unwrap();
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(
            err.contains(&format!("load.vams:3:{col}:")) && err.contains(op),
            "{err}"
        );
    }
}

#[test]
fn two_instance_delay_waveforms_and_disk_resume_are_bit_exact() {
    let f = Fixture::new();
    let base = "Transport delay
Vref ref 0 0.25
Va a ref PWL(0 0 40p 0 140p 1 240p 0)
Vb b ref PWL(0 0.5 40p 0.5 140p -1.5 240p 0.5)
Rfast fast 0 1
Rslow slow 0 1
.tran 2p 400p 0 8p
.end";
    let model = "module delaycell(inout electrical out,ctrl,ref);
        parameter real td=1p;
        parameter real gain=1;
        analog I(out) <+ -gain * absdelay(V(ctrl,ref), td);
        endmodule
        module top(inout electrical fast,slow,a,b,ref);
        delaycell #(.td(37p),.gain(2)) x(fast,a,ref);
        delaycell #(.td(113p),.gain(-0.5)) y(slow,b,ref);
        endmodule";
    let spice = base.replace(
        ".tran",
        ".param lag=113p\nEfast fast 0 a ref 2 TD=37p\nGslow slow 0 b ref 0.5 td = {lag}\n.tran",
    );
    let transfers = spice
        .replace("a ref 2 TD", "POLY(1) (a,ref) 0 2 TD")
        .replace("b ref 0.5 td", "TABLE {v(b,ref)} = (-2,-1) (1,0.5) td");
    for (typed, deck) in [(true, base), (false, spice.as_str()), (false, &transfers)] {
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        fs::write(f.0.join("load.vams"), model).unwrap();
        let mut args = vec![
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(fast),v(slow)",
            "--profile",
        ];
        if typed {
            args.extend(["--typed-vams", "load.vams", "--top", "top"]);
        }
        let mut reference = None;
        for workers in ["1", "20"] {
            let args = [&args[..], &["--threads", workers]].concat();
            let run = |flags: &[&str]| {
                let run = f.run(&[&args[..], flags].concat());
                let log = String::from_utf8(run.stderr).unwrap();
                assert!(run.status.success(), "{log}");
                let hash = log_field(&log, "trajectory_hash=").to_owned();
                (String::from_utf8(run.stdout).unwrap(), hash, log)
            };
            // Both taps contain in-flight samples at the checkpoint.
            let (trace, hash, log) = run(&["--save-at", "169e-12s", "--save-state", "state"]);
            assert_eq!(trace.lines().count(), 201);
            for row in trace.lines().skip(1) {
                let values: Vec<f64> = row.split(',').map(|v| v.parse().unwrap()).collect();
                let pulse = |ps: f64| (1. - ((values[0] * 1e12 - ps - 140.) / 100.).abs()).max(0.);
                assert!((values[1] - 2. * pulse(37.)).abs() < 1e-10, "{row}");
                assert!((values[2] - (pulse(113.) - 0.25)).abs() < 1e-10, "{row}");
            }
            let saved: f64 = log_field(&log, "saved analog checkpoint at ")
                .parse()
                .unwrap();
            let (suffix, resumed_hash, _) = run(&["--restart", "state"]);
            let expected = trace
                .lines()
                .skip(1)
                .filter(|s| s.split_once(',').unwrap().0.parse::<f64>().unwrap() > saved);
            assert!(suffix.lines().count() > 2);
            assert!(suffix.lines().skip(1).eq(expected));
            assert_eq!(hash, resumed_hash);
            if let Some((serial_trace, serial_hash)) = &reference {
                assert_eq!(&trace, serial_trace);
                assert_eq!(&hash, serial_hash);
            } else {
                reference = Some((trace, hash));
            }
        }
        // Preserve topology, solver configuration, and the minimum tap delay.
        if typed {
            fs::write(f.0.join("load.vams"), model.replace("113p", "114p")).unwrap();
        } else {
            fs::write(f.0.join("bench.sp"), deck.replace("113p", "114p")).unwrap();
        }
        let changed = f.run(&[&args[..], &["--threads", "20", "--restart", "state"]].concat());
        assert!(!changed.status.success() && changed.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&changed.stderr)
                .contains("checkpoint circuit or configuration mismatch"),
            "{}",
            String::from_utf8_lossy(&changed.stderr)
        );
    }
}

#[test]
fn eg_zero_delay_preserves_waveforms_and_invalid_delays_are_located() {
    let f = Fixture::new();
    let deck = "TD validation\nVin in 0 PWL(0 0 1n 1)\nE1 out 0 in 0 2\nG1 0 load out 0 1\nR1 load 0 1\n.tran 0.2n 2n";
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(out),v(load)"];
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let reference = f.success(&args);
    fs::write(
        f.0.join("bench.sp"),
        deck.replace("2\nG1", "2 TD=0\nG1")
            .replace("1\nR1", "1 TD=0\nR1"),
    )
    .unwrap();
    assert_eq!(f.success(&args), reference);
    for td in [
        "-1p",
        "1/0",
        "v(in)",
        "",
        "37p TD=113p",
        "1n * 2",
        "1n +2",
        "1n -2",
    ] {
        fs::write(
            f.0.join("bench.sp"),
            deck.replace("2\nG1", &format!("2 TD={td}\nG1")),
        )
        .unwrap();
        let output = f.run(&args);
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success() && output.stdout.is_empty());
        assert!(err.contains("bench.sp:3") && err.contains("TD"), "{err}");
    }
}

fn checkpoint_image(hex: &str) -> Vec<u8> {
    hex.lines()
        .flat_map(|line| {
            (0..line.len())
                .step_by(2)
                .map(move |i| u8::from_str_radix(&line[i..i + 2], 16).unwrap())
        })
        .collect()
}

fn check_legacy_restart(f: &Fixture, args: &[&str], hex: &str) {
    let path = f.0.join("state");
    let mut image = checkpoint_image(hex);
    fs::write(&path, &image).unwrap();
    let legacy = f.run(args);
    assert!(!legacy.status.success() && legacy.stdout.is_empty());
    assert!(String::from_utf8_lossy(&legacy.stderr).contains("expected ZAMSCKP"));

    // Exercise the historical payload and startup checks under the new header.
    let (body, checksum) = image.split_last_chunk_mut::<8>().unwrap();
    assert_eq!(*checksum, fnv1a(FNV_OFFSET, body).to_le_bytes());
    body[..8].copy_from_slice(b"ZAMSCKP\0");
    *checksum = fnv1a(FNV_OFFSET, body).to_le_bytes();
    fs::write(&path, &image).unwrap();
    let failed = f.run(args);
    let err = String::from_utf8_lossy(&failed.stderr);
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert_eq!(failed.status.code(), Some(3));
    assert!(err.contains("configuration mismatch"), "{err}");

    // Keep the historical solver state and fingerprint. Replace the empty
    // context with the known DC startup identity (no capacitor overrides).
    let mut identity = b"ZAMSSTART1".to_vec();
    identity.push(0);
    identity.extend(0_u64.to_le_bytes());
    assert_eq!(&image[image.len() - 16..image.len() - 8], &[0; 8]);
    image.truncate(image.len() - 16);
    image.extend((identity.len() as u64).to_le_bytes());
    image.extend(identity);
    image.extend(fnv1a(FNV_OFFSET, &image).to_le_bytes());
    fs::write(path, image).unwrap();
    let spoofed = f.run(args);
    assert_eq!(spoofed.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&spoofed.stderr).contains("configuration mismatch"));
}

#[test]
fn restart_accepts_v0152_time_zero_uic_checkpoint_and_checks_cli_mode() {
    let f = Fixture::new();
    let deck = "RC startup\nV1 in 0 1\nR1 in out 1k\nC1 out 0 1p\n.tran 1n 4n uic\n.end\n";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(out)"];
    let restart = [&args[..], &["--restart", "state"]].concat();
    // v0.15.2 (36573f10) with --save-state state --save-at 0 stored
    // the mode only in ZAMSSTART1, immediately after the context length.
    let image = checkpoint_image(include_str!("data/36573f10-uic-start.hex"));
    fs::write(f.0.join("state"), image).unwrap();
    assert_eq!(f.run(&restart).status.code(), Some(3));
    f.success(&[&args[..], &["--save-state", "state", "--save-at", "0s"]].concat());
    assert_eq!(f.success(&restart), f.success(&args));

    fs::write(f.0.join("bench.sp"), deck.replace(" uic", "")).unwrap();
    let failed = f.run(&restart);
    let err = String::from_utf8_lossy(&failed.stderr);
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert!(
        err.contains("startup mismatch (UIC or capacitor ic= binding)")
            || err.contains("configuration mismatch"),
        "{err}"
    );
}

#[test]
fn restart_accepts_v0152_running_psp103_and_vbic_checkpoints() {
    let f = Fixture::new();
    // Saved by 36573f10 with --save-state state --save-at 40p. The circuit
    // fingerprints bind these images to the exact OSDI libraries used.
    for (library, model, fingerprint, hex) in [
        (
            "psp103",
            "psp103va",
            0x5b00_515a_9aa0_55ba,
            include_str!("data/36573f10-psp103.hex"),
        ),
        (
            "vbic_1p3",
            "vbic13_4t",
            0x44b2_7c45_b482_8547,
            include_str!("data/36573f10-vbic_1p3.hex"),
        ),
    ] {
        let path = osdi_dir::osdi_dir().join(format!("osdi/{library}.osdi"));
        if !path.is_file() || fnv1a(FNV_OFFSET, &fs::read(&path).unwrap()) != fingerprint {
            eprintln!(
                "skipping {model}, need the matching build of {}",
                path.display()
            );
            continue;
        }
        let deck = format!(
            "Running checkpoint
.model dut {model}
N1 out b 0 0 dut
Vcc vcc 0 1.5
Rload vcc out 1k
Cload out 0 1p
Vbase b 0 SIN(0.743 0.055 5G)
.tran 10p 100p
.end"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let args = [
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(out)",
            "--osdi",
            path.to_str().unwrap(),
        ];
        fs::write(f.0.join("state"), checkpoint_image(hex)).unwrap();
        assert_eq!(
            f.run(&[&args[..], &["--restart", "state"]].concat())
                .status
                .code(),
            Some(3)
        );
        f.success(&[&args[..], &["--save-state", "state", "--save-at", "40ps"]].concat());
        let full = f.success(&args);
        let resumed = f.success(&[&args[..], &["--restart", "state"]].concat());
        // The first four samples through 40 ps precede both checkpoints.
        assert_eq!(resumed.lines().count(), 7, "{model}");
        assert!(resumed.lines().skip(1).eq(full.lines().skip(5)), "{model}");
    }
}

#[test]
fn restart_opens_legacy_segmented_and_pure_delay_lines_before_fresh_initialization() {
    let f = Fixture::new();
    // Saved with --save-at 1e-12, both transmitted waves still in flight.
    fs::write(
        f.0.join("bench.sp"),
        "Legacy mixed line restart
Vdrive a 0 PWL(0 0 1p 1)
Rz z 0 50
Rq q 0 50
O1 a 0 z 0 unbalanced
O2 a 0 q 0 matched
.model unbalanced LTRA(len=1 r=10 l=250n c=100p)
.model matched LTRA(len=1 r=10 l=250n c=100p g=0.004)
.tran 1n 8n
.end",
    )
    .unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(q)"];
    let fresh = f.run(&args);
    assert!(!fresh.status.success() && fresh.stdout.is_empty());
    assert!(String::from_utf8_lossy(&fresh.stderr).contains("out-of-band RLGC transient"));
    check_legacy_restart(
        &f,
        &[&args[..], &["--restart", "state"]].concat(),
        include_str!("data/ecc83ce-restart.hex"),
    );
    // Recreate both waves in flight at a source bandwidth the current
    // segmented model can verify. The matched line still delays them by 5 ns.
    let path = f.0.join("bench.sp");
    let deck = fs::read_to_string(&path).unwrap().replace("1p 1)", "1n 1)");
    fs::write(path, deck).unwrap();
    let full = f.success(&[&args[..], &["--save-state", "state", "--save-at", "1ps"]].concat());
    let suffix = f.success(&[&args[..], &["--restart", "state"]].concat());
    assert_eq!(full, suffix);
    let values: Vec<f64> = suffix
        .lines()
        .skip(1)
        .map(|r| r.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(values.len(), 8);
    assert_eq!(values[..5], [0.; 5]);
    for v in &values[5..] {
        assert!((v - (-0.2_f64).exp()).abs() < 1e-12);
    }
}

#[test]
fn restart_checks_legacy_typed_fingerprint_against_the_bound_law() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "Typed restart\nVbias a 0 1\nRret b 0 1000\n.tran 1n 4n\n.end",
    )
    .unwrap();
    let args = [
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(b)",
        "--typed-vams",
        "load.vams",
        "--restart",
        "state",
    ];
    // Legacy writer saved MODEL with --save-at 2e-9.
    check_legacy_restart(&f, &args, include_str!("data/9a094ef-restart.hex"));
    f.success(
        &[
            &args[..args.len() - 2],
            &["--save-state", "state", "--save-at", "2ns"],
        ]
        .concat(),
    );
    let suffix = f.success(&args);
    assert_eq!(suffix.lines().count(), 3);
    for row in suffix.lines().skip(1) {
        assert_eq!(row.split_once(',').unwrap().1.parse::<f64>().unwrap(), 0.5);
    }
    fs::write(f.0.join("load.vams"), MODEL.replace("1e-3", "2e-3")).unwrap();
    let mismatch = f.run(&args);
    assert!(!mismatch.status.success() && mismatch.stdout.is_empty());
    assert!(String::from_utf8_lossy(&mismatch.stderr).contains("configuration mismatch"));
}

#[test]
fn typed_sim_gates_tral_and_disk_checkpoint() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "bench\nVbias a 0 1\nRret b 0 1000\n.tran 1n 4n\n.end",
    )
    .unwrap();
    let args = [SIM, &["--typed-vams", "load.vams"]].concat();
    assert!(f
        .success(&[&args[..], &["--json"]].concat())
        .contains("\"tral_enabled\":false"));
    let run = f.run(&[&args[..], &["--tral", "on"]].concat());
    assert!(
        !run.status.success()
            && run.stdout.is_empty()
            && String::from_utf8_lossy(&run.stderr).contains("TRAL")
    );

    for law in [
        "if (V(a,b)>0) I(a,b) <+ V(a,b); else I(a,b) <+ 0;",
        "if (V(a,b)>0) I(a,b) <+ V(a,b); else I(a,b) <+ 0; I(a,b) <+ absdelay(V(a,b),1n);",
        "I(b) <+ idt(V(b)) + absdelay(V(a),1n);",
    ] {
        fs::write(
            f.0.join("load.vams"),
            format!("module m(inout electrical a,b); analog begin {law} end endmodule"),
        )
        .unwrap();
        for flag in ["--save-state", "--restart"] {
            let run = f.run(&[&args[..], &[flag, "state"]].concat());
            assert!(!run.status.success() && run.stdout.is_empty());
            assert!(
                String::from_utf8_lossy(&run.stderr)
                    .contains("requires typed device checkpoint support"),
                "{run:?}"
            );
        }
    }
    assert!(!f.0.join("state").exists());
}

#[test]
fn sg13g2_models_require_osdi_only_when_instantiated() {
    let f = Fixture::new();
    let deck = "SG13G2 optional models
Vbias rail 0 0.75
Rload rail 0 1k
.model unused_rf pspnqs103va
.model thermal psp103tva
.model resistor r3_cmc
.model varactor mosvar
.tran 1n 4n
.end
";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    f.success(SIM);

    fs::write(
        f.0.join("bench.sp"),
        deck.replace(".end", "Nrf rail rail 0 0 unused_rf\n.end"),
    )
    .unwrap();
    let run = f.run(SIM);
    assert!(!run.status.success());
    let error = String::from_utf8_lossy(&run.stderr);
    assert!(error.contains("unknown OSDI model pspnqs103va"), "{error}");
}

#[test]
fn missing_osdi_fails_closed() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        DECK.replace(".end", ".control\npre_osdi vanished.osdi\n.endc\n.end"),
    )
    .unwrap();
    let run = f.run(SIM);
    assert!(!run.status.success());
    assert!(run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("vanished.osdi"));

    fs::write(f.0.join("bench.sp"), DECK).unwrap();
    let run = f.run(SIM);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("unknown OSDI model"));
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn live_compiled_conductance_controls_solver_current() {
    let f = Fixture::new();
    let compile = ["compile", "load.vams"];
    let simulate = [SIM, &["--vams", "load.vams"]].concat();
    let mut hashes = Vec::new();
    let mut currents = Vec::new();
    for (source, g) in [
        (MODEL.to_owned(), 1e-3),
        (MODEL.replace("1e-3", "2e-3"), 2e-3),
    ] {
        fs::write(f.0.join("load.vams"), source).unwrap();
        // Start with sim so the single command must compile and bind its own model.
        let trace = f.success(&simulate);
        let path = PathBuf::from(f.success(&compile).trim());
        assert!(path.with_file_name("ams.toml").is_file());
        hashes.push(fnv1a(FNV_OFFSET, &fs::read(&path).unwrap()));
        let replay = f.success(&[SIM, &["--osdi", path.to_str().unwrap()]].concat());
        assert_eq!(trace, replay);
        let mut lines = trace.lines();
        assert_eq!(lines.next(), Some("time_s,i(vbias)"));
        let samples: Vec<f64> = lines
            .map(|line| line.split_once(',').unwrap().1.parse::<f64>().unwrap())
            .collect();
        assert_eq!(samples.len(), 4);
        for &i in &samples {
            assert!(
                (i + 0.75 * g).abs() < 1e-12,
                "source current {i:e} A at G={g:e} S"
            );
        }
        currents.push(samples[3]);
        if g == 2e-3 {
            fs::remove_file(&path).unwrap();
            let run = f.run(&[SIM, &["--osdi", path.to_str().unwrap()]].concat());
            assert!(!run.status.success());
            assert!(run.stdout.is_empty());
            assert!(String::from_utf8_lossy(&run.stderr).contains(path.to_str().unwrap()));
        }
    }
    assert_ne!(hashes[0], hashes[1]);
    assert!((currents[1] / currents[0] - 2.).abs() < 1e-9);

    // A model override must reach the reversed, single-ended child branch
    // through the parent's localparam without recompiling the model.
    fs::write(
        f.0.join("load.vams"),
        "module leg(inout electrical p,n);
        parameter real g=0.0;
        analog I(p,n) <+ g*V(p,n);
    endmodule
    module load(inout electrical a,b);
        ground gnd;
        parameter real r_load=1000.0;
        localparam real conductance=1.0/r_load;
        leg #(.g(conductance)) u(gnd,a);
    endmodule",
    )
    .unwrap();
    let path = f.success(&compile);
    for r in [1000., 2000.] {
        let deck = DECK.replace("load_analog", &format!("load_analog r_load={r}"));
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let trace = f.success(&[SIM, &["--osdi", path.trim()]].concat());
        let current: f64 = trace
            .lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert!((current + 0.75 / r).abs() < 1e-12, "{trace}");
    }
}

#[test]
fn pvt_matches_each_sim_and_propagates_corner_failure() {
    let f = Fixture::new();
    let deck = "corner\nVbias rail 0 1\nRload rail 0 1k\n.tran 1n 4n\n.end\n";
    fs::write(f.0.join("cold.sp"), deck).unwrap();
    fs::write(f.0.join("hot.sp"), deck.replace("1k", "2k")).unwrap();
    let sweep = [
        "study",
        "sim",
        "--jobs",
        "2",
        "--corner",
        "cold=cold.sp",
        "--corner",
        "hot=hot.sp",
        "--probe",
        "i(vbias)",
    ];
    let cold = f.success(&["sim", "--netlist", "cold.sp", "--probe", "i(vbias)"]);
    let hot = f.success(&["sim", "--netlist", "hot.sp", "--probe", "i(vbias)"]);
    assert_ne!(cold, hot);
    assert_eq!(f.success(&sweep), format!("[cold]\n{cold}[hot]\n{hot}"));
    let compare = || {
        let run = |threads| f.run(&[&sweep[..], &["--threads", threads]].concat());
        let serial = run("1");
        let parallel = run("20");
        assert_eq!(serial.status, parallel.status);
        assert_eq!(serial.stdout, parallel.stdout);
        assert_eq!(serial.stderr, parallel.stderr);
        serial
    };
    let run = compare();
    assert!(run.status.success(), "{run:?}");
    assert_eq!(run.stdout, format!("[cold]\n{cold}[hot]\n{hot}").as_bytes());
    fs::remove_file(f.0.join("hot.sp")).unwrap();
    let run = compare();
    assert_eq!(run.status.code(), Some(3));
    assert_eq!(run.stdout, format!("[cold]\n{cold}").as_bytes());
    assert!(String::from_utf8_lossy(&run.stderr)
        .lines()
        .any(|line| line.starts_with("zams: [hot] hot.sp: ")));
    assert!(run.stderr.ends_with(b"zams: failed corners: hot\n"));
}

#[path = "../../zams-solve/tests/support/archived_deck.rs"]
mod archived_deck;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

#[test]
#[ignore = "Tier 2: requires live openvaf-r, PSP103 oracle bundle and ngspice-47"]
fn compiled_load_on_psp103_inverter_matches_ngspice() {
    let f = Fixture::new();
    fs::write(f.0.join("load.vams"), MODEL.replace("1e-3", "1e-6")).unwrap();
    let inverter = osdi_dir::osdi_dir().join("oracle/decks/psp103_inv_tran_0p5ps.sp");
    let mixed = archived_deck::read_deck(&inverter)
        .replace(
            "wrdata /tmp/psp103_inv_tran_0p5ps.dat",
            "wrdata psp103_inv_tran_0p5ps.dat",
        )
        .replace(
            "Cload out",
            ".model dut load_analog\nNload out 0 dut\nCload out",
        );
    fs::write(f.0.join("bench.sp"), mixed).unwrap();
    let trace = f.success(&[
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(out)",
        "--vams",
        "load.vams",
        "--verify-ngspice",
    ]);
    let values: Vec<f64> = trace
        .lines()
        .skip(1)
        .map(|line| line.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(values.len(), 2400);
    assert!(values.iter().any(|&v| v < 0.1));
    assert!(values.iter().any(|&v| v > 1.1));
}

#[test]
fn sim_samples_delayed_print_window_and_final_partial_interval() {
    let f = Fixture::new();
    let deck = "transient ramp\nVramp x 0 PWL(0 0 10n 1)\n.tran 3n 10n 2n\n.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let csv = f.success(&["sim", "--netlist", "bench.sp", "--probe", "v(x)"]);
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 4);
    for (line, ns) in rows.iter().zip([2., 5., 8., 10.]) {
        let (t, v) = line.split_once(',').unwrap();
        assert!((t.parse::<f64>().unwrap() - ns * 1e-9).abs() < 1e-23);
        assert!((v.parse::<f64>().unwrap() - ns / 10.).abs() < 1e-10);
    }
}

fn ngspice_available() -> bool {
    oracle::ngspice().is_some()
}

const FOLLOWER: &str = "unity gain
Vin in 0 SIN(0 1 1meg)
Efollow out 0 in 0 1
Rload out 0 1k
.tran 100n 2u";

#[test]
fn issue_925_ngspice_checks_the_default_bsim4_bin_independently() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    let deck = "multi-finger bin
.model nch.1 nmos level=54 lmin=90n lmax=1u wmin=0.1u wmax=1u vth0=0.3 k1=.53 k2=-.0186
.model nch.2 nmos level=54 lmin=90n lmax=1u wmin=1u wmax=10u vth0=0.5 k1=.53 k2=-.0186
Vdd dd 0 1.2
Vin g 0 PWL(0 0 1n 1.2)
R1 dd out 1k
M1 out g 0 0 nch w=5u l=0.5u nf=10
.tran 10p 2n
.print tran v(out)
.end";
    let args = ["sim", "bench.sp", "--verify-ngspice"];
    let write = |text| fs::write(f.0.join("bench.sp"), text).unwrap();
    write(deck.to_owned());
    let run = f.run(&args);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && ["nch.1", "nch.2", "W/NF", "wnflag"]
                .iter()
                .all(|word| log.contains(word)),
        "{log}"
    );
    for (flag, expected) in [(0, 0.67825), (1, 0.42009)] {
        write(deck.replace(".tran", &format!(".option wnflag={flag}\n.tran")));
        let csv = f.success(&args);
        let last = csv.lines().last().unwrap().split_once(',').unwrap().1;
        assert!((last.parse::<f64>().unwrap() - expected).abs() < 1e-4);
    }
    write(deck.replace("nf=10", "nf=2"));
    f.success(&args);
    write(deck.replace("0 nch w=", "0 nch.1 w="));
    f.success(&args);
}

#[test]
fn issue_1225_ngspice_verifies_local_mos1_nominal_temperature() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    // Keep the same mesh for the temperature comparison by setting a
    // tighter TMAX than the verification limit of 5 ns / 16.
    let nmos = include_str!("../../../tests/fixtures/issues/1225/nmos.sp")
        .replace(".tran 5n 1u 0 1n", ".tran 5n 1u 0 250p");
    let pmos = nmos
        .replace("PULSE(0 1", "PULSE(2 1")
        .replace("R1 d o", "R1 0 o")
        .replace("M1 o g 0 0", "M1 o g d d")
        .replace("nmos", "pmos")
        .replace("vto=0.4", "vto=-0.4");
    for deck in [nmos, pmos] {
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let args = ["sim", "bench.sp", "--probe", "v(o)"];
        let (csv, log) = f.repeatable(&[&args[..], &["--verify-ngspice"]].concat());
        assert_eq!(log_field(&log, "TMAX=").parse::<f64>().unwrap(), 250e-12);
        assert_eq!(csv, f.success(&args));
    }
}

#[test]
fn issue_1238_ngspice_verifies_cmin_plus_existing_cshunt() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    let pulse = include_str!("../../../tests/fixtures/issues/1238/pulse.sp");
    let args = ["sim", "bench.sp", "--probe", "v(out)", "--verify-ngspice"];
    fs::write(
        f.0.join("bench.sp"),
        pulse.replace(".tran", "C2 in 0 20p\nC3 out 0 20p\n.tran"),
    )
    .unwrap();
    let expected = f.success(&args);
    for (options, cmin) in [("", "20p"), (".options cshunt=8p", "12p")] {
        fs::write(
            f.0.join("bench.sp"),
            pulse.replace(".tran", &format!("{options}\n.tran")),
        )
        .unwrap();
        let verified = f.success(&[&args[..], &["--cmin", cmin]].concat());
        let sample = |csv: &str| {
            csv.lines()
                .nth(101)
                .unwrap()
                .split_once(',')
                .unwrap()
                .1
                .parse::<f64>()
                .unwrap()
        };
        assert!((sample(&verified) - sample(&expected)).abs() < 1e-10);
    }
}

#[test]
fn issue_1248_ngspice_verifies_named_bjt_area() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    // Keep the load after both Q1 and X1.Q1 in assembly order so the
    // bitwise comparison isolates area syntax from summation order.
    let deck = "BJT follower
V1 in 0 SIN(0.8 0.1 1meg)
.subckt link a b
R1 a b 200
.ends
Xr in out link
C1 out 0 50p
Q1 out out 0 qm 2
.model qm NPN(bf=100)
.options reltol=1e-6
.tran 20n 2u
.print tran v(out)
.end";
    let simulate = |operands: &str| {
        fs::write(f.0.join("bench.sp"), deck.replace("qm 2", operands)).unwrap();
        f.success(&["sim", "bench.sp"])
    };
    let expected = simulate("qm 2");
    let unit = simulate("qm");
    let half = simulate("qm 0.5");
    let small = simulate("qm 0.01");
    let multiplied = simulate("qm 2 m=2");
    assert_ne!(expected, multiplied);
    for (card, reference) in [
        ("Q1 out out 0 qm area=2", &expected),
        ("Q1 out out 0 qm area=1", &unit),
        ("Q1 out out 0 qm area=0.5", &half),
        ("Q1 out out 0 qm area=1e-2", &small),
        ("Q1 out out 0 qm area=2 m=1", &expected),
        ("Q1 out out 0 qm area=2 off dtemp=0", &expected),
        ("Q1 out out 0 0 qm area=2", &expected),
        ("Q1 (out,out,0) qm area=2 m=1", &expected),
        ("Q1 (out out 0 0) qm area=1e-2 m=1", &small),
        ("Q1 out out 0 qm (1e-2)", &small),
        ("Q1 out out 0 qm 1e-2 off", &small),
        ("Q1 (out out 0) qm 1e-2 off", &small),
        (".param a=1e-2\nQ1 out out 0 qm {a} off", &small),
        ("Q1 out out 0 qm 2e0", &expected),
        ("Q1 out out 0 qm 2E-3k", &expected),
        ("Q1 out out 0 qm 500m", &half),
        ("Q1 out out 0 qm 2k", &simulate("qm 2000")),
        ("Q1 out out 0 0 1e2mod\n.model 1E2Mod NPN(bf=100)", &unit),
        ("Q1 (out out 0 0) qm 2E+0", &expected),
        (
            ".subckt cell o a=1\nQ1 o o 0 qm area={a}\n.ends\nX1 out cell a=2",
            &expected,
        ),
        (
            ".subckt cell o a=1\nQ1 (o o 0 0) qm area={a} m=1\n.ends\nX1 out cell a=1e-2",
            &small,
        ),
        (
            ".subckt cell o a=1\nQ1 o o 0 qm a m=1\n.ends\nX1 out cell a=1e-2",
            &small,
        ),
        (
            ".subckt cell o a=1\nQ1 o o 0 qm {a}\n.ends\nX1 out cell a=2",
            &expected,
        ),
        ("Q1 out out 0 qm area=2 m=2", &multiplied),
        (".param a=2\nQ1 out out 0 qm area={a} m=2", &multiplied),
        (".param a=2\nQ1 out out 0 qm {a} m=2", &multiplied),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            deck.replace("Q1 out out 0 qm 2", card),
        )
        .unwrap();
        let (csv, _) = f.repeatable(&["sim", "bench.sp", "--verify-ngspice"]);
        assert_eq!(&csv, reference, "{card}");
    }
}

#[test]
fn issue_1760_ngspice_solves_at_delayed_line_arrivals() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    for (line, arrival) in [
        ("T1 b 0 c 0 Z0=50 TD=100n", 200e-9),
        (
            "O1 b 0 c 0 lt\n.model lt ltra r=0.5 l=250n c=100p len=10",
            150e-9,
        ),
    ] {
        let deck = format!(
            "pulse through a transmission line
V1 a 0 PULSE(0 1 100n 10n 10n 600n 2u)
R1 a b 25
{line}
R2 c 0 100
.tran 10n 2u 0 2n
.end"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let csv = f.success(&["sim", "bench.sp", "--probe", "v(c)", "--verify-ngspice"]);
        let edge = csv
            .lines()
            .skip(1)
            .find_map(|row| {
                let (time, value) = row.split_once(',')?;
                ((time.parse::<f64>().ok()? - arrival).abs() < 1e-18).then_some(value)
            })
            .unwrap();
        assert!(edge.parse::<f64>().unwrap().abs() < 1e-9);
    }
}

#[test]
fn ngspice_verifies_rc_current_after_a_coarse_pulse_edge() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    let args = ["sim", "bench.sp", "--probe", "i(v1)"];
    for edge in [10., 40., 160.] {
        for cap in [100, 20] {
            let deck = format!(
                "Pulse into RC
V1 a 0 PULSE(0 1 0.1u {edge}n {edge}n 0.4u 1u)
R1 a o 1k
C1 o 0 {cap}p
.tran 10n 1u"
            );
            fs::write(f.0.join("bench.sp"), &deck).unwrap();
            let (csv, log) = f.repeatable(&[&args[..], &["--verify-ngspice"]].concat());
            assert_eq!(csv.lines().count(), 101);
            let tmax = log_field(&log, "TMAX=");
            assert_eq!(tmax.parse::<f64>().unwrap(), 10e-9 / 16.);
            fs::write(f.0.join("bench.sp"), format!("{deck} 0 {tmax}")).unwrap();
            assert_eq!(csv, f.success(&args));

            // Superpose the two ramp responses, including the decaying tails
            // where integration error can exceed the error just after the edge.
            let tau = f64::from(cap); // ns for 1 kOhm and C in pF
            let ramp = |ns: f64| {
                let rise = ns.clamp(0., edge);
                let decay = (ns - edge).max(0.);
                tau / edge * (-rise / tau).exp_m1() * (-decay / tau).exp() / 1000.
            };
            for line in csv.lines().skip(1) {
                let (time, current) = line.split_once(',').unwrap();
                let ns = time.parse::<f64>().unwrap() * 1e9;
                let expected = ramp(ns - 100.) - ramp(ns - 500. - edge);
                let error = (current.parse::<f64>().unwrap() - expected).abs();
                assert!(
                    error <= 1e-9 + 1e-3 * expected.abs(),
                    "{cap} pF, {edge} ns edge at {ns} ns: {error} A"
                );
            }
        }
    }
}

#[test]
fn ngspice_measurement_uses_the_solver_step_limit() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        format!("{FOLLOWER}\n.meas tran peak MAX v(out)"),
    )
    .unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(out)"];
    let csv = f.success(&[&args[..], &["--verify-ngspice"]].concat());
    assert_eq!(csv, f.success(&args));
    assert_eq!(csv.lines().count(), 21);
}

#[test]
fn ngspice_samples_the_accepted_follower_endpoints() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    fs::write(f.0.join("bench.sp"), FOLLOWER).unwrap();
    let args = [
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(out)",
        "--wave-grid",
        "accepted",
        "--wave-out",
        "trace.xwf",
    ];
    f.success(&args);
    let trace = fs::read(f.0.join("trace.xwf")).unwrap();
    f.success(
        &[
            &args[..],
            &["--verify-ngspice", "--atol", "1e-12", "--rtol", "0"],
        ]
        .concat(),
    );
    assert_eq!(fs::read(f.0.join("trace.xwf")).unwrap(), trace);
}

#[test]
fn ngspice_verifies_both_sides_of_an_accepted_switch_jump() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    for stop in [1, 2] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "switch
V1 rail 0 1
V2 gate 0 pwl(0 0 2 2)
S1 rail out gate 0 sw1
.model sw1 sw(ron=1k roff=1meg vt=0.75 vh=0.25)
R1 out 0 1k
.tran 0.125 {stop}"
            ),
        )
        .unwrap();
        let args = [
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(out)",
            "--wave-grid",
            "accepted",
            "--wave-out",
            "trace.zwf",
        ];
        f.success(&args);
        let trace = fs::read(f.0.join("trace.zwf")).unwrap();
        f.success(&[&args[..], &["--verify-ngspice"]].concat());
        assert_eq!(fs::read(f.0.join("trace.zwf")).unwrap(), trace);
    }
}

#[test]
fn ngspice_nested_resistor_uses_inherited_nominal_temperature() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "nested divider
.temp 77 127
.subckt leaf p n
Rtop p n 1k tc1=0.04
.ends
.subckt pair p out
.options tnom=77
Xtop p out leaf
Rbottom out 0 1k
.ends
Vin in 0 1
X1 in out pair
.tran 1n 2n",
    )
    .unwrap();
    let csv = f.success(&[
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(out)",
        "--verify-ngspice",
    ]);
    let values: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|line| line.rsplit_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(values, [0.25, 0.25, 1. / 6., 1. / 6.]);
}

#[test]
fn verify_ngspice_behavioral_capacitor_scales_the_live_law() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    // ngspice at 3 us with the same 6.25 ns step cap and explicit
    // capacitance prefactors of 2, 4, 2.5 and 5.01 nF.
    for (options, expected) in [
        ("m=1", 0.433065),
        ("m=2", 0.278281),
        ("tc1=5m", 0.381238),
        ("m=2 tc1=5m tc2=1u", 0.234916),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "voltage-dependent capacitor
V1 in 0 PULSE(0 1 1u 1u 1u 10u 40u)
R1 in b 1k
C1 b 0 C='2n*(1+0.2*v(b))' {options}
RL b 0 2k
.temp 77
.tran 0.1u 3u 0 6.25n
.end"
            ),
        )
        .unwrap();
        let csv = f.success(&["sim", "bench.sp", "--probe", "v(b)", "--verify-ngspice"]);
        let row = csv.lines().last().unwrap();
        let v = row.split_once(',').unwrap().1.parse::<f64>().unwrap();
        assert!((v - expected).abs() < 1e-5, "{options}: {v}");
    }
}

#[test]
fn ngspice_behavioral_resistor_uses_subcircuit_tnom() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "local nominal temperature
.options temp=127 tnom=27
.subckt cell p n
.options tnom=77
Rtop p n R={1k*v(p)} tc1=0.01
.ends
Vin in 0 1
X1 in out cell
Rbottom out 0 1k tc1=0.005
.tran 1n 2n",
    )
    .unwrap();
    let csv = f.success(&[
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(out)",
        "--verify-ngspice",
    ]);
    let (_, value) = csv.lines().last().unwrap().split_once(',').unwrap();
    assert!((value.parse::<f64>().unwrap() - 0.5).abs() < 1e-12);
}

#[test]
fn ngspice_signed_power_in_gain_and_behavioral_sources() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "odd power
.subckt amp a e b c params: av=2 stages=3
Eamp e 0 a 0 {av^stages}
Bdc b 0 V={av^stages}
Bsig c 0 V={av^stages*v(a)}
.ends
Vin in 0 PWL(0 0 2n 1)
X1 in e b c amp av=-2
.tran 1n 2n",
    )
    .unwrap();
    let csv = f.success(&[
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(e),v(b),v(c)",
        "--verify-ngspice",
    ]);
    assert_eq!(csv.lines().count(), 3);
    for (line, v) in csv.lines().skip(1).zip([-4., -8.]) {
        let values: Vec<f64> = line
            .split(',')
            .skip(1)
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(values.len(), 3);
        for (actual, expected) in values.iter().zip([v, -8., v]) {
            assert!((actual - expected).abs() < 1e-12, "{line}");
        }
    }
}

#[test]
fn verify_ngspice_multiplied_subcircuits_preserve_branch_currents() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    let sense = "Vs p s 0\nRs s 0 10k";
    for (body, expected) in [
        ("X2 p unit m=2".to_owned(), 0.2),
        (
            "M2 p in 0 0 nm w=2u l=1u m=2\n.model nm nmos(level=1 vto=0.5 kp=100u)".to_owned(),
            0.9,
        ),
        (format!("{sense}\nF1 p 0 Vs 0.5"), 1. / 1.3),
        (format!("{sense}\nB1 p 0 I='0.5*i(Vs)'"), 1. / 1.3),
        // The quadratic law must see half the total current before
        // summing its two outputs. Keep the braced coefficient symbolic.
        (
            format!("{sense}\n.param k=5k\nB1 p 0 I={{k}}*i(Vs)*i(Vs)"),
            0.782329983,
        ),
        (format!("{sense}\nRz p z 10k\nH1 z 0 Vs 5k"), 1. / 1.3),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "two parallel legs
V1 in 0 1
R1 in out 1k
X1 out in leg m=2
.subckt leg p in
{body}
.ends
.subckt unit p
R2 p 0 1k
.ends
C1 out 0 1p
.tran 1n 5n
.end"
            ),
        )
        .unwrap();
        let probe = if body.starts_with("Vs") {
            "v(out),i(x1.vs)"
        } else {
            "v(out)"
        };
        let csv = f.success(&["sim", "bench.sp", "--probe", probe, "--verify-ngspice"]);
        let mut row = csv.lines().last().unwrap().split(',').skip(1);
        let v = row.next().unwrap().parse::<f64>().unwrap();
        assert!((v - expected).abs() < 1e-7, "{body}: {v}");
        if body.starts_with("Vs") {
            let i = row.next().unwrap().parse::<f64>().unwrap();
            assert!((i - 2. * v / 1e4).abs() < 1e-12, "{body}: {i}");
        }
    }
}

#[test]
fn ngspice_verifies_mixed_hierarchical_and_escaped_probes() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    let deck = "sense and divider
.subckt sense p
Vsense p n 0
Rtop n m 1k
Rload m 0 1k
.ends
.subckt chain p
X2 p sense
.ends
X1 in sense
Xouter in chain
X1.X2 in sense
X%2e in sense
Vin in 0 2
.tran 1n 3n
.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let probes =
        "i(x1.vsense),v(x1%2ex2.m),i(xouter.x2.vsense),v(0),i(x%252e.vsense),v(x%252e.m),i(vin)";
    let args = ["sim", "--netlist", "bench.sp", "--probe", probes];
    let verified = f.success(&[&args[..], &["--verify-ngspice"]].concat());
    assert_eq!(verified, f.success(&args));
    let mut rows = verified.lines();
    assert_eq!(rows.next().unwrap(), format!("time_s,{probes}"));
    assert_eq!(rows.clone().count(), 3);
    for row in rows {
        let values: Vec<f64> = row.split(',').skip(1).map(|v| v.parse().unwrap()).collect();
        assert_eq!(values, [0.001, 1., 0.001, 0., 0.001, 1., -0.004]);
    }
}

#[cfg(unix)]
#[test]
fn ngspice_verification_rejects_an_interior_mismatch() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "flat\nVbias x 0 1\n.tran 1n 3n\n.end\n",
    )
    .unwrap();
    let bin = f.0.join("local/bin");
    fs::create_dir_all(&bin).unwrap();
    let ng = bin.join("ngspice");
    executable::write(
        &ng,
        "#!/bin/sh\nprintf '1e-9 1\\n2e-9 0\\n3e-9 1\\n' > wave.dat\n",
    )
    .unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .env("ZAMS_OSDI_DIR", &f.0)
        .args([
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(x)",
            "--verify-ngspice",
        ])
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("ngspice mismatch at 2e-9"));
}

#[test]
fn profile_reports_exclusive_stages_without_changing_samples() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "RC transient\nVbias rail 0 PWL(0 0 1n 1)\nR1 rail out 1k\nC1 out 0 1p\n.tran 1n 8n",
    )
    .unwrap();
    let plain = f.run(SIM);
    let profiled = f.run(&[SIM, &["--profile"]].concat());
    let log = String::from_utf8(profiled.stderr).unwrap();
    assert!(profiled.status.success() && plain.status.success(), "{log}");
    assert_eq!(plain.stdout, profiled.stdout);
    assert!(!String::from_utf8_lossy(&plain.stderr).contains("profile phase="));
    assert!(!String::from_utf8_lossy(&plain.stderr).contains("profile stage="));
    assert!(!String::from_utf8_lossy(&plain.stderr).contains("profile rejection_reasons"));
    assert!(!String::from_utf8_lossy(&plain.stderr).contains("profile dc "));
    assert!(!String::from_utf8_lossy(&plain.stderr).contains("profile ringing "));
    assert!(!String::from_utf8_lossy(&plain.stderr).contains("startup_timings="));
    let timings = json::parse(log_field(&log, "startup_timings="));
    assert_eq!(timings["osdi_load_ns"].number(), 0.);
    let mut solve_ns = 0.;
    let mut lines = log.lines();
    for phase in ["initialization", "transient"] {
        let line = lines
            .find(|l| l.starts_with(&format!("profile phase={phase} ")))
            .unwrap();
        let seconds = |name| log_field(line, name).parse::<f64>().unwrap();
        let mut accounted = 0.;
        for field in [
            "Eval_s=",
            "Scatter_s=",
            "Assembly_s=",
            "Factor_s=",
            "Refactor_s=",
            "Solve_s=",
            "Lte_s=",
            "Other_s=",
        ] {
            let elapsed = seconds(field);
            assert!(elapsed.is_finite() && elapsed >= 0.);
            accounted += elapsed;
        }
        let wall = seconds("wall_s=");
        solve_ns += (wall * 1e9).round();
        assert!(wall > 0. && accounted > 0.);
        assert!((wall - accounted - seconds("closure_error_s=")).abs() < 6e-9);
        let other = lines
            .next()
            .unwrap()
            .strip_prefix("profile stage=Other ")
            .unwrap();
        let misc = lines
            .next()
            .unwrap()
            .strip_prefix("profile stage=IntegrateMisc ")
            .unwrap();
        let partition = |line: &str, fields: &[&str], total: f64| {
            assert_eq!(line.split_whitespace().count(), fields.len(), "{line}");
            let mut sum = 0.;
            for field in fields {
                let elapsed = log_field(line, field).parse::<f64>().unwrap();
                assert!(elapsed.is_finite() && elapsed >= 0.);
                sum += elapsed;
            }
            assert!((total - sum).abs() < 1e-9, "{total} vs {line}");
        };
        partition(
            other,
            &[
                "inverse_norm_1_s=",
                "snapshot_restore_s=",
                "physical_flow_s=",
                "endpoint_copy_s=",
                "endpoint_sample_s=",
                "trajectory_hash_s=",
                "integrate_misc_s=",
            ],
            seconds("Other_s="),
        );
        partition(
            misc,
            &[
                "trial_setup_s=",
                "stage_history_s=",
                "newton_s=",
                "charge_crossings_s=",
                "ringing_s=",
                "events_s=",
                "commit_s=",
                "unscoped_s=",
            ],
            log_field(other, "integrate_misc_s=").parse().unwrap(),
        );
        let summary = lines.next().unwrap();
        if phase == "initialization" {
            let dc = summary.strip_prefix("profile dc ").unwrap();
            assert_eq!(log_field(dc, "stage="), "0");
            assert_eq!(log_field(dc, "portfolio_index="), "none");
            for name in ["iterations=", "init_factors=", "init_refactors="] {
                log_field(dc, name).parse::<u64>().unwrap();
            }
        } else {
            let ringing = summary.strip_prefix("profile ringing ").unwrap();
            for name in [
                "suspects=",
                "probe_pairs=",
                "direct_retries=",
                "damps=",
                "gear_lte_rejects=",
            ] {
                assert_eq!(log_field(ringing, name), "0");
            }
            log_field(ringing, "trap_lte_rejects=")
                .parse::<u64>()
                .unwrap();
            assert_eq!(
                wall,
                log_field(&log, "transient_s=").parse::<f64>().unwrap()
            );
            assert!(seconds("Lte_s=") > 0.);
        }
    }
    assert_eq!(timings["solve_ns"].number(), solve_ns);
    assert_eq!(log_field(&log, "trajectory_hash=").len(), 16);
    assert_eq!(log_field(&log, "damping_steps="), "0");
    let reasons = lines
        .find_map(|line| line.strip_prefix("profile rejection_reasons "))
        .unwrap();
    let total: u64 = ["newton=", "lte=", "bound_step=", "ringing=", "other="]
        .map(|field| log_field(reasons, field).parse::<u64>().unwrap())
        .into_iter()
        .sum();
    assert_eq!(total, log_field(&log, "rejected=").parse::<u64>().unwrap());
}

#[test]
fn sim_rejects_invalid_tral_value() {
    let f = Fixture::new();
    let run = f.run(&[SIM, &["--tral", "auto"]].concat());
    assert!(!run.status.success());
    assert!(run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("--tral requires off or on"));
}

#[test]
fn solver_options_fail_before_loading_the_deck() {
    let f = Fixture::new();
    let reject = |command: &str, options: &[&str], diagnostic: &str| {
        let run = f.run(&[&[command, "--netlist", "absent.sp"], options].concat());
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success() && run.stdout.is_empty() && log.contains(diagnostic),
            "{options:?}: {log}"
        );
    };
    for (command, flag) in [
        ("dc", "--parallel-dc"),
        ("sim", "--step-ladder"),
        ("sim", "--condense"),
        ("sim", "--tral-certify"),
    ] {
        reject(command, &[flag, "yes"], "replaced_by");
        reject(command, &[flag, flag, "off"], "replaced_by");
    }
    for flag in [
        "--chord-depth",
        "--batch-mode",
        "--profile-phase0",
        "--accuracy",
        "--rc-fmax",
    ] {
        reject("sim", &[flag], "replaced_by");
    }
    reject(
        "dc",
        &["--threads", "257"],
        "--threads requires an integer from 1 through 256 or auto",
    );
}

#[test]
fn parallel_dc_preserves_ordered_bias_history_and_limits_workers() {
    let f = Fixture::new();
    let deck = "switch
Vgate gate 0 0
Vrail rail 0 1
S1 rail out gate 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
R1 out 0 1k
.option savecurrents
.dc Vgate list 0 0.5 1 0.5 0";
    for (step, workers) in [
        ("", "deck_workers=1 solver_workers=20"),
        (".temp 25 50", "deck_workers=2 solver_workers=1"),
    ] {
        fs::write(f.0.join("bench.sp"), format!("{deck}\n{step}\n.end")).unwrap();
        for probe in [&["--probe", "v(out)"][..], &[]] {
            let base = [
                &["dc", "--netlist", "bench.sp", "--json", "--phase-counters"],
                probe,
            ]
            .concat();
            let serial = f.success(&[&base[..], &["--threads", "1"]].concat());
            let rows = json::parse(&serial);
            let rows = rows["runs"].array()[0]["table"]["rows"].array();
            assert_eq!(rows.len(), if step.is_empty() { 5 } else { 10 });
            // The same 0.5 V bias must retain different switch states on each leg.
            assert_ne!(
                rows[1].array().last().unwrap().number(),
                rows[3].array().last().unwrap().number()
            );
            for (threads, expected) in [("20", workers), ("1", "deck_workers=1 solver_workers=1")] {
                let run = f.run(&[&base[..], &["--threads", threads]].concat());
                let log = String::from_utf8_lossy(&run.stderr);
                assert!(run.status.success() && log.contains(expected), "{log}");
                assert_eq!(
                    serial_provenance(std::str::from_utf8(&run.stdout).unwrap()),
                    serial
                );
            }
        }
    }
}

#[test]
fn transient_solver_defaults_and_pvt_switches_are_visible_in_profile() {
    let f = restart_fixture();
    let plain = f.run(&[SIM, &["--profile"]].concat());
    let log = String::from_utf8_lossy(&plain.stderr);
    assert!(plain.status.success(), "{log}");
    assert!(
        log.contains(
            "profile solver step_ladder=false chord_depth=1 tral_enabled=false tral_certify=false"
        ),
        "{log}"
    );
    let defaults = ["--preset", "cx"];
    assert_eq!(
        plain.stdout,
        f.success(&[SIM, &defaults].concat()).as_bytes()
    );
    let flags = ["--preset", "ax", "--tral", "on"];
    let args = [
        "study",
        "sim",
        "--corner",
        "tt=bench.sp",
        "--probe",
        "i(vbias)",
    ];
    let run = f.run(&[&args[..], &flags, &["--profile", "--json"]].concat());
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    assert!(
        log.contains(
            "profile solver step_ladder=true chord_depth=3 tral_enabled=true tral_certify=true"
        ),
        "{log}"
    );
    assert_eq!(
        json::parse(&String::from_utf8(run.stdout).unwrap())["runs"].array()[0]["t_last"].number(),
        4e-9
    );
}

#[cfg(unix)]
fn build_mock_resistor(f: &Fixture) {
    build_mock_osdi(f, "resistor");
}

#[cfg(unix)]
fn build_mock_osdi(f: &Fixture, name: &str) {
    let mock = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(format!("../zams-osdi/tests/osdi_mock/mock_{name}.c"));
    assert!(Command::new("cc")
        .args(["-std=c11", "-fPIC", "-shared"])
        .arg(mock)
        .arg("-lm")
        .arg("-o")
        .arg(f.0.join(format!("{name}.osdi")))
        .status()
        .unwrap()
        .success());
}

#[cfg(unix)]
fn resistor_fixture() -> Fixture {
    let f = Fixture::new();
    build_mock_resistor(&f);
    fs::write(
        f.0.join("bench.sp"),
        DECK.replace("load_analog", "resistor"),
    )
    .unwrap();
    f
}

#[cfg(unix)]
#[test]
fn pvt_labels_the_error_after_startup_notes_and_osdi_receipts() {
    let f = resistor_fixture();
    fs::write(f.0.join(".spiceinit"), "osdi missing.osdi").unwrap();
    for probe in ["v(missing)", "v(rail)"] {
        let run = f.run(&[
            "study",
            "sim",
            "--corner",
            "ff=bench.sp",
            "--osdi",
            "resistor.osdi",
            "--preset",
            "cx",
            "--probe",
            probe,
        ]);
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(
            log.lines().any(|s| s.starts_with("note: ignored ")),
            "{log}"
        );
        assert!(
            log.lines().any(|s| s.starts_with("OSDI realpath=")),
            "{log}"
        );
        if probe == "v(missing)" {
            assert_eq!(run.status.code(), Some(3), "{log}");
            assert!(
                log.lines()
                    .any(|s| s == "zams: [ff] v(missing): unknown probe v(missing)"),
                "{log}"
            );
        } else {
            assert!(run.status.success(), "{log}");
        }
        assert!(
            !log.contains("[ff] note:") && !log.contains("[ff] OSDI"),
            "{log}"
        );
    }
}

#[cfg(unix)]
#[test]
fn check_and_cert_label_the_child_error_without_repeating_receipts() {
    let f = resistor_fixture();
    fs::write(f.0.join(".spiceinit"), "osdi missing.osdi").unwrap();
    fs::write(f.0.join("init"), "osdi resistor.osdi").unwrap();
    for (cmd, prefix) in [
        ("check", "sim with 1 thread(s) failed (exit status: 3)"),
        ("cert", "1-worker transient failed"),
    ] {
        let run = f.run(&[
            cmd,
            "bench.sp",
            "--probe",
            "v(missing)",
            "--spiceinit",
            "init",
        ]);
        let log = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(3), "{log}");
        assert!(
            log.contains(&format!("{prefix}: zams: v(missing): unknown probe")),
            "{log}"
        );
        assert_eq!(log.matches("OSDI realpath=").count(), 1, "{log}");
    }
}

#[cfg(unix)]
#[test]
fn osdi_receipt_keeps_control_characters_on_one_line() {
    let f = resistor_fixture();
    let name = "load\nOSDI realpath=forged\r\t\x1b.osdi";
    let run = |success| {
        let output = f.run(&[SIM, &["--osdi", name]].concat());
        let log = String::from_utf8(output.stderr).unwrap();
        assert_eq!(output.status.success(), success, "{log}");
        assert!(!log.contains("\nOSDI realpath=forged"), "{log}");
        assert!(!log.contains(['\r', '\t', '\x1b']), "{log}");
        log
    };
    run(false);
    fs::write(f.0.join(name), "invalid").unwrap();
    run(false);
    fs::rename(f.0.join("resistor.osdi"), f.0.join(name)).unwrap();
    let log = run(true);
    let mut receipts = log.lines().filter(|s| s.starts_with("OSDI realpath="));
    assert!(receipts.next().unwrap().contains(" SHA-256="), "{log}");
    assert!(receipts.next().is_none(), "{log}");
}

#[cfg(unix)]
fn phase_counter_fixture() -> Fixture {
    let f = Fixture::new();
    build_mock_resistor(&f);
    let mut deck = String::from(
        "Loaded transient\nVbias rail 0 PULSE(0 1 1n 10p 10p 1n 2n)\n.model load resistor\n",
    );
    for i in 0..36 {
        deck.push_str(&format!(
            "R{i} rail n{i} 1k\nN{i} n{i} 0 load\nC{i} n{i} 0 1p\n"
        ));
    }
    deck.push_str(".tran 50p 4n\n.end\n");
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    f
}

const STARTUP_FIELDS: [&str; 5] = [
    "parse_ns",
    "osdi_load_ns",
    "qualify_ns",
    "build_ns",
    "solve_ns",
];

// Remove only the exact timings emitted on stderr so every other byte can
// still be compared to the deterministic report.
fn without_startup_timings(report: &str, log: &str) -> String {
    let record = log_field(log, "startup_timings=");
    assert!(json::parse(report)["runs"].array()[0]["startup_timings"]["build_ns"].number() > 0.);
    report.replacen(&format!(r#","startup_timings":{record}"#), "", 1)
}

#[cfg(unix)]
#[test]
fn osdi_bypass_presets_and_overrides_reach_the_circuit() {
    let f = phase_counter_fixture();
    let run = |options: &[&str]| {
        let command = || {
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
            cmd.current_dir(&f.0)
                .args(SIM)
                .args(["--osdi", "resistor.osdi"])
                .args(options);
            cmd
        };
        let output = command()
            .env_remove("ZAMS_OSDI_BYPASS")
            .args(["--profile", "--save-state", "state", "--save-at", "2n"])
            .output()
            .unwrap();
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{options:?}: {log}");
        assert!(!log.contains("osdi_bypass="), "{log}");
        let requested = match options {
            ["--preset", "ax"] => Some("1e-6"),
            ["--preset", "mx"] => Some("1e-4"),
            _ => None,
        };
        assert_eq!(
            log.contains("requested_v_bypass="),
            requested.is_some(),
            "{log}"
        );
        if let Some(value) = requested {
            assert_eq!(log_field(&log, "requested_v_bypass="), value);
        }
        let mx = options == ["--preset", "mx"];
        assert_eq!(
            log_field(&log, "reltol="),
            if mx { "2.5e-4" } else { "1e-4" }
        );
        if log.contains("in_c_bypass_hits=") || log.contains("in_c_cutoff_hits=") {
            for key in ["in_c_bypass_hits=", "in_c_cutoff_hits="] {
                log_field(&log, key).parse::<u64>().unwrap();
            }
        }

        let resumed = command().args(["--restart", "state"]).output().unwrap();
        assert!(resumed.status.success(), "{resumed:?}");
        for value in ["0", "1"] {
            let removed = command()
                .env("ZAMS_OSDI_BYPASS", value)
                .args(["--restart", "state"])
                .output()
                .unwrap();
            assert_eq!(removed.status.code(), Some(2));
            assert!(String::from_utf8_lossy(&removed.stderr).contains("ZAMS_OSDI_BYPASS"));
        }
        (
            output.stdout,
            log_field(&log, "trajectory_hash=").to_owned(),
        )
    };
    assert_eq!(run(&["--preset", "cx"]), run(&[]));
    run(&["--preset", "ax"]);
    run(&["--preset", "mx"]);
}

#[test]
fn mx_overrides_strict_deck_options_and_respects_explicit_solver_flags() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "Strict transient
Vbias rail 0 1
R1 rail out 1k
C1 out 0 1p
.options reltol=1e-4 method=be errpreset=conservative
.tran 10p 4n 0 50p
.end
",
    )
    .unwrap();
    let run = |flags: &[&str]| {
        let output = f.run(&[SIM, &["--profile"], flags].concat());
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{flags:?} {log}");
        log
    };
    for (preset, depth) in [("cx", "1"), ("ax", "3")] {
        let log = run(&["--preset", preset]);
        assert_eq!(log_field(&log, "chord_depth="), depth);
        assert_eq!(log_field(&log, "method="), "BackwardEuler");
        assert_eq!(log_field(&log, "errpreset="), "Conservative");
        assert_eq!(log_field(&log, "reltol="), "1e-4");
        assert_eq!(log_field(&log, "max_step=").parse::<f64>().unwrap(), 50e-12);
    }
    let mx = run(&["--preset", "mx"]);
    assert_eq!(log_field(&mx, "chord_depth="), "1");
    assert_eq!(log_field(&mx, "method="), "BackwardEuler");
    assert_eq!(log_field(&mx, "errpreset="), "Conservative");
    assert_eq!(log_field(&mx, "reltol="), "1e-4");
    assert_eq!(log_field(&mx, "max_step=").parse::<f64>().unwrap(), 300e-12);
    assert_eq!(log_field(&mx, "tral_enabled="), "true");
    assert_eq!(log_field(&mx, "reduced_newton="), "true");

    let explicit = run(&[
        "--reltol",
        "1e-5",
        "--method",
        "gear",
        "--preset",
        "mx",
        "--reduced-newton",
        "off",
        "--errpreset",
        "moderate",
    ]);
    assert!(!explicit.contains("reduced_newton=true"));
    assert_eq!(log_field(&explicit, "method="), "Gear2");
    assert_eq!(log_field(&explicit, "errpreset="), "Moderate");
    assert_eq!(log_field(&explicit, "reltol="), "1e-5");
    assert_eq!(
        log_field(&explicit, "max_step=").parse::<f64>().unwrap(),
        300e-12
    );
}

#[test]
fn trbdf2_trtol_controls_rc_steps() {
    let f = Fixture::new();
    let run = |option: &str| {
        fs::write(f.0.join("bench.sp"), format!(
            "RC discharge\nR1 p 0 1k\nC1 p 0 1p\n.ic V(p)=1\n.options method=trbdf2 {option}\n.tran 1n 5n\n.end"
        )).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "sim",
                "--netlist",
                "bench.sp",
                "--probe",
                "v(p)",
                "--profile",
            ])
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{log}");
        (
            log_field(&log, "accepted=").parse::<u64>().unwrap(),
            log_field(&log, "trajectory_hash=").to_owned(),
        )
    };
    let default = run("");
    assert_eq!(default, run("trtol=1.0"));
    let tight = run("trtol=0.01");
    let loose = run("trtol=7");
    assert!(
        tight.0 > default.0 && default.0 > loose.0,
        "{tight:?} {default:?} {loose:?}"
    );
    assert_ne!(tight.1, default.1);
    assert_ne!(loose.1, default.1);
}

#[cfg(test)]
mod ringing {
    use super::*;

    fn simulate(f: &Fixture, preset: &[&str], threads: &str) -> (String, String) {
        let result = f
            .command(&["sim", "--netlist", "bench.sp", "--profile"])
            .args(preset)
            .args(["--threads", threads])
            .output()
            .unwrap();
        let log = String::from_utf8(result.stderr).unwrap();
        assert!(result.status.success(), "{log}");
        assert_eq!(log_field(&log, "threads="), threads);
        assert_eq!(log_field(&log, "method="), "SpiceTrap");
        (String::from_utf8(result.stdout).unwrap(), log)
    }

    // The CSV round-trips binary64. Check every printed bit as well as
    // the trajectory digest, which includes the internal adaptive grid.
    fn replay(f: &Fixture, preset: &[&str]) -> (String, String) {
        let (wave, log) = simulate(f, preset, "1");
        for threads in ["4", "8"] {
            let (other, trace) = simulate(f, preset, threads);
            assert_eq!(
                log_field(&trace, "trajectory_hash="),
                log_field(&log, "trajectory_hash=")
            );
            assert!(wave == other, "{preset:?} {threads}T waveform differs");
        }
        (wave, log)
    }

    #[test]
    fn default_and_cx_preserve_lossless_and_high_q_tanks() {
        use std::f64::consts::TAU;

        let f = Fixture::new();
        for (loss, q) in [("", f64::INFINITY), ("R1 tank 0 1k", 1000.)] {
            fs::write(
                f.0.join("bench.sp"),
                format!(
                    "Parallel tank
L1 tank 0 1n
C1 tank 0 1n
{loss}
.ic v(tank)=1
.print tran v(tank) i(l1)
.tran 10p 126n 0 10p UIC
.end"
                ),
            )
            .unwrap();
            // In ns and ohms, omega_0 = 1 and sqrt(L/C) = 1. The two
            // quadratures remove the physical exp(-alpha*t) envelope.
            let alpha = 0.5 / q;
            let omega = (1. - alpha * alpha).sqrt();
            for preset in [&[][..], &["--preset", "cx"]] {
                let (csv, log) = replay(&f, preset);
                for key in ["ringing=", "damps=", "damping_steps="] {
                    assert_eq!(log_field(&log, key), "0", "{log}");
                }
                let mut turns = 0;
                let mut prev = 0.;
                let mut end = (0., 0., 0.);
                let limit = if q.is_infinite() { 6e-9 } else { 2e-6 };
                for row in csv.lines().skip(1) {
                    let mut values = row.split(',').map(|s| s.parse::<f64>().unwrap());
                    let [t, v, i] = std::array::from_fn(|_| values.next().unwrap());
                    let t = t * 1e9;
                    let (c, s) = (v + alpha * i, omega * i);
                    let amplitude = c.hypot(s);
                    assert!(
                        (amplitude * (alpha * t).exp() - 1.).abs() < limit,
                        "{t} ns: {amplitude}"
                    );
                    if prev < 0. && s >= 0. {
                        turns += 1;
                    }
                    prev = s;
                    end = (t, amplitude, s.atan2(c));
                }
                assert_eq!(turns, 20);
                let (t, amplitude, phase) = end;
                let measured = (TAU * f64::from(turns) + phase) / t;
                assert!((measured / omega - 1.).abs() < 1e-5);
                if q.is_finite() {
                    let decay = -amplitude.ln() / t;
                    let measured_q = measured.hypot(decay) / (2. * decay);
                    assert!((measured_q / q - 1.).abs() < 3e-5, "{measured_q}");
                }
            }
        }
    }

    // A distributed wire in a two-inverter chain has poles far faster
    // than the 30 ps input slew. On rc/v0.70.0 each falling edge causes
    // one Trap rejection in both the default and explicit cx runs.
    const PEX: &str = "Stiff CMOS inverters with distributed wire and supply parasitics
.model n nmos(level=1 vto=0.45 kp=200u lambda=0.05)
.model p pmos(level=1 vto=-0.45 kp=90u lambda=0.05)
Vdd vdd 0 1.8
Vin in 0 PULSE(0 1.8 100p 30p 30p 170p 400p)
Rs vdd vi 0.5
Cs vi 0 150f
Mp0 d in vi vdd p w=10u l=0.18u
Mn0 d in 0 0 n w=5u l=0.18u
Rd d tap 3
Cd d 0 10f
Ct tap 0 5f
Rw tap gate 4
Cw gate 0 10f
Mp1 q gate vi vdd p w=10u l=0.18u
Mn1 q gate 0 0 n w=5u l=0.18u
Cq q 0 10f
Ro q out 2
Co out 0 20f
.print tran v(out)
.tran 1p 4n 0 5p
.end
";

    fn samples(wave: &str) -> Vec<(f64, f64)> {
        wave.lines()
            .skip(1)
            .map(|line| {
                let (time, voltage) = line.split_once(',').unwrap();
                (time.parse().unwrap(), voltage.parse().unwrap())
            })
            .collect()
    }

    fn edges(wave: &[(f64, f64)], level: f64) -> Vec<f64> {
        wave.windows(2)
            .filter_map(|pair| {
                let [(t, v), (u, w)] = [pair[0], pair[1]];
                ((v < level) != (w < level)).then(|| t + (u - t) * (level - v) / (w - v))
            })
            .collect()
    }

    #[test]
    fn default_and_cx_refine_colpitts_diffusion_without_gear() {
        // The BJT in the autonomous phase noise fixture needs current
        // refinement even after the tank reaches steady oscillation.
        let deck = "BJT Colpitts
Vcc vcc 0 5
L1 vcc tank 50n
Rp vcc tank 3k
C1 tank e 10p
C2 e 0 40p
Q1 tank b e qn
Vb b 0 1.6
Re e 0 1k
Ik 0 tank PWL(0 0 1n 1m 3n 1m 4n 0)
.model qn npn is=1e-16 bf=120 rb=30 re=1 rc=5 cje=0.2p cjc=0.1p tf=10p vaf=60
.print tran v(tank)
.tran 10p 80n 0 5p
.end";
        let f = Fixture::new();
        let path = f.0.join("bench.sp");
        let steady = |csv: &str| {
            let trace = samples(csv);
            let tail = &trace[4000..];
            let crossings = edges(tail, 5.);
            let hi = tail.iter().map(|p| p.1).reduce(f64::max).unwrap();
            let lo = tail.iter().map(|p| p.1).reduce(f64::min).unwrap();
            assert_eq!(crossings.len(), 20);
            (hi - lo, (crossings[18] - crossings[0]) / 9.)
        };
        fs::write(&path, deck.replace("0 5p\n.end", "0 0.5p\n.end")).unwrap();
        let (swing, period) = steady(&f.success(&["sim", "bench.sp"]));
        fs::write(path, deck).unwrap();
        for preset in [&[][..], &["--preset", "cx"]] {
            let (csv, log) = replay(&f, preset);
            assert_ne!(log_field(&log, "ringing="), "0");
            assert_eq!(log_field(&log, "damping_steps="), "0", "{log}");
            let (v, p) = steady(&csv);
            assert!((v / swing - 1.).abs() < 1e-5, "{v} vs {swing}");
            assert!((p / period - 1.).abs() < 1e-5, "{p} vs {period}");
        }
    }

    #[test]
    fn default_and_cx_leave_resolved_ring_oscillator_turns_undamped() {
        let f = Fixture::new();
        let path = f.0.join("bench.sp");
        // Free-running inverter loop. Both grids see a single current
        // reversal at a peak even when the endpoint currents differ.
        let deck = "CMOS ring
.model n nmos(level=1 vto=0.45 kp=200u lambda=0.05)
.model p pmos(level=1 vto=-0.45 kp=90u lambda=0.05)
Vdd vdd 0 1.8
Mp0 x z vdd vdd p w=10u l=0.18u
Mn0 x z 0 0 n w=5u l=0.18u
Cx x 0 100f
Mp1 y x vdd vdd p w=10u l=0.18u
Mn1 y x 0 0 n w=5u l=0.18u
Cy y 0 100f
Mp2 z y vdd vdd p w=10u l=0.18u
Mn2 z y 0 0 n w=5u l=0.18u
Cz z 0 100f
.ic v(x)=1.8 v(y)=0 v(z)=1.8
.print tran v(z)
.tran 1p 2n 0 1p UIC
.end";
        fs::write(&path, deck.replace("1p UIC", "50f UIC")).unwrap();
        let expected = edges(&samples(&f.success(&["sim", "bench.sp"])), 0.9);
        assert_eq!(expected.len(), 19);
        fs::write(path, deck).unwrap();
        for preset in [&[][..], &["--preset", "cx"]] {
            let (csv, log) = replay(&f, preset);
            assert_ne!(log_field(&log, "probe_pairs="), "0");
            assert_eq!(log_field(&log, "damping_steps="), "0", "{log}");
            let crossings = edges(&samples(&csv), 0.9);
            assert_eq!(crossings.len(), expected.len());
            for (t, u) in crossings.iter().zip(&expected) {
                assert!((t - u).abs() < 0.2e-12, "{t} vs {u}");
            }
        }
    }

    #[test]
    fn default_and_cx_damp_stiff_wires_without_moving_edges() {
        let f = Fixture::new();
        let path = f.0.join("bench.sp");
        // Independent L-stable method, 100x smaller maximum step and
        // 1000x tighter reltol. Compare both polarities and all samples.
        fs::write(&path, PEX.replace("0 5p\n.end", "0 50f\n.end")).unwrap();
        let reference =
            samples(&f.success(&["sim", "bench.sp", "--method", "trbdf2", "--reltol", "1e-7"]));
        let expected = edges(&reference, 0.9);
        assert_eq!(expected.len(), 20);
        fs::write(path, PEX).unwrap();
        for preset in [&[][..], &["--preset", "cx"]] {
            let (csv, log) = replay(&f, preset);
            let count = |key| log_field(&log, key).parse::<u64>().unwrap();
            assert!(5 * count("ringing=") <= 10, "{log}");
            assert!(count("damps=") >= 8, "{log}");
            // Do not simply exchange the 10 retries for LTE rejections.
            assert!(count("rejected=") < 330, "{log}");
            assert_eq!(
                count("damping_steps="),
                3 * (count("damps=") + count("ringing="))
            );
            let actual = samples(&csv);
            assert_eq!(actual.len(), reference.len());
            for (&(t, v), &(u, w)) in actual.iter().zip(&reference) {
                assert_eq!(t, u);
                assert!((v - w).abs() < 0.002, "{t}: {v} vs {w}");
            }
            let crossings = edges(&actual, 0.9);
            assert_eq!(crossings.len(), expected.len());
            for (t, u) in crossings.iter().zip(&expected) {
                assert!((t - u).abs() < 0.02e-12, "{t} vs {u}");
            }
        }
    }
}

#[test]
fn mx_ringing_retries_without_probes_and_replays_across_workers() {
    let f = Fixture::new();
    // The first coarse Trap step crosses zero on this free discharge.
    fs::write(
        f.0.join("bench.sp"),
        "Discharge\nR1 p 0 1k\nC1 p 0 1p\n.ic V(p)=1\n.options trtol=1e6\n.tran 300n 600n\n.end",
    )
    .unwrap();
    let run = |threads: &str, mode: Option<&str>| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&f.0)
            .args([
                "sim",
                "--netlist",
                "bench.sp",
                "--probe",
                "v(p)",
                "--profile",
                "--preset",
                "mx",
                "--threads",
                threads,
            ])
            .env_remove("ZAMS_MX_RING")
            .env_remove("ZAMS_MX_DAMP_STEPS")
            .env_remove("ZAMS_MX_GEAR_LTE");
        if let Some(lte) = mode {
            let rejected = cmd.env("ZAMS_MX_GEAR_LTE", lte).output().unwrap();
            assert_eq!(rejected.status.code(), Some(2));
            cmd.env_remove("ZAMS_MX_GEAR_LTE");
        }
        let output = cmd.output().unwrap();
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{log}");
        let count = |key| log_field(&log, key).parse::<u64>().unwrap();
        assert!(count("suspects=") > 0, "{log}");
        assert_eq!(count("probe_pairs="), 0, "{log}");
        assert!(count("direct_retries=") > 0, "{log}");
        (
            output.stdout,
            log_field(&log, "trajectory_hash=").to_owned(),
        )
    };
    let reference = run("1", None);
    for threads in ["1", "12", "20"] {
        assert_eq!(run(threads, Some("spice")), reference);
    }
    run("1", Some("strict"));
}

#[test]
fn mx_step_multiplier_is_guarded_and_respects_preset_selection() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "Quiet RC\nVbias in 0 1\nR1 in out 1k\nC1 out 0 1p\n.tran 1n 100n",
    )
    .unwrap();
    let command = |preset: &str| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&f.0)
            .args(SIM)
            .args(["--preset", preset, "--profile"])
            .env_remove("ZAMS_MX_MAX_STEP");
        cmd
    };
    let profile = |output: Output| {
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{log}");
        (
            log_field(&log, "max_step=").parse::<f64>().unwrap(),
            log_field(&log, "trajectory_hash=").to_owned(),
        )
    };
    let run = |preset: &str, multiplier: &str| {
        command(preset)
            .env("ZAMS_MX_MAX_STEP", multiplier)
            .output()
            .unwrap()
    };
    let default = profile(command("mx").output().unwrap());
    assert_eq!(default.0, 6e-9);
    for invalid in ["0", "4", "6", "8", "-1", "NaN", "inf", "invalid"] {
        let output = run("mx", invalid);
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(
            !output.status.success() && output.stdout.is_empty(),
            "{invalid}: {log}"
        );
        assert!(log.contains("ZAMS_MX_MAX_STEP"), "{log}");
    }
    for preset in ["cx", "ax"] {
        assert_eq!(profile(command(preset).output().unwrap()).0, 1e-9);
        assert_eq!(run(preset, "8").status.code(), Some(2));
    }
}

#[test]
fn inline_ticer_preserves_per_node_shunts_across_workers() {
    let f = Fixture::new();
    let ladder = include_str!("../../../tests/fixtures/issues/1332/r.sp");
    // At DC, work back from a unit output with an open end. Each 1k arm
    // adds the current through all downstream 20k shunts.
    let (mut v, mut drop) = (1., 0.);
    for _ in 0..10 {
        drop += v / 20.;
        v += drop;
    }
    let shunt = ".options rshunt=20k";
    // The 1 pF ladder reaches 0.47566 V at 40 ns (ngspice-47).
    for (option, extra, expected, tolerance) in [
        (shunt, &[][..], 1. / v, 1e-6),
        (".options cshunt=1p", &[], 0.47566, 5e-4),
        ("", &["--cmin", "1p"], 0.47566, 5e-4),
    ] {
        fs::write(f.0.join("bench.sp"), ladder.replace(shunt, option)).unwrap();
        let args = ["sim", "bench.sp", "--probe", "v(o)", "--profile"];
        for mode in [["--preset", "cx"], ["--preset", "mx"], ["--preset", "ax"]] {
            let run = |threads| {
                let result = f.run(&[&args[..], &mode, extra, &["--threads", threads]].concat());
                let log = String::from_utf8(result.stderr).unwrap();
                assert!(result.status.success(), "{mode:?} {log}");
                if !extra.is_empty() {
                    assert!(log.contains("on 11 named nodes"), "{log}");
                }
                let csv = String::from_utf8(result.stdout).unwrap();
                let (_, last) = csv.lines().last().unwrap().split_once(',').unwrap();
                let actual = last.parse::<f64>().unwrap();
                assert!(
                    (actual - expected).abs() < tolerance,
                    "{option} {extra:?} {mode:?} got {actual}, expected {expected}"
                );
                (csv, log_field(&log, "trajectory_hash=").to_owned())
            };
            assert_eq!(run("1"), run("4"));
        }
    }
}

#[test]
fn mx_cmin_reaches_capacitor_stubs_and_internal_plate_nodes() {
    let f = Fixture::new();
    let deck = include_str!("../../../tests/fixtures/issues/1332/stubs.sp");
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let run = |threads| {
        let result = f.run(&[
            "sim",
            "bench.sp",
            "--probe",
            "v(o)",
            "--preset",
            "mx",
            "--cmin",
            "1p",
            "--threads",
            threads,
        ]);
        let log = String::from_utf8(result.stderr).unwrap();
        assert!(result.status.success(), "{log}");
        // in, o, tap and two private plate nodes per instance.
        assert!(log.contains("on 7 named nodes"), "{log}");
        result.stdout
    };
    assert_eq!(run("1"), run("4"));
}

#[test]
fn mx_lumping_profile_respects_reduced_newton_and_probes() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "PEX zero edges
.model n nmos level=1
Vbias g 0 1
Ma a g 0 0 n l=150n
Mb b g 0 0 n l=150n
Ca a 0 98f
Cb b 0 98f
Czero a b 0
Cdust a b 2f
.tran 1p 10p
.end
",
    )
    .unwrap();
    let run = |probe: &str, flags: &[&str]| {
        let args = [
            "sim",
            "--profile",
            "--netlist",
            "bench.sp",
            "--probe",
            probe,
        ];
        let output = f.run(&[&args[..], flags].concat());
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{flags:?} {log}");
        log
    };
    let mx = ["--preset", "mx"];
    assert_eq!(log_field(&run("v(g)", &mx), "lumped_caps="), "1->0");
    assert_eq!(log_field(&run("v(a)", &mx), "lumped_caps="), "1->1");
    for flags in [
        ["--preset", "mx", "--reduced-newton", "off"],
        ["--preset", "ax", "--reduced-newton", "off"],
        ["--preset", "cx", "--reduced-newton", "off"],
    ] {
        assert!(!run("v(g)", &flags).contains("lumped_caps="));
    }
}

const NEGATIVE_PEX: &str = "Signed extraction
.subckt cell in out
R1 in out 1k
C1 out 0 20f
R2 out tap 2k
{card}
.ends
V1 in 0 PULSE(0 1 20p 20p 20p 300p 1n)
X1 in out cell
.tran 5p 200p
.end
";

fn negative_pex(f: &Fixture, card: &str) {
    fs::write(f.0.join("bench.sp"), NEGATIVE_PEX.replace("{card}", card)).unwrap();
}

#[test]
fn negative_cap_clamp_is_an_explicit_bounded_opt_in() {
    let f = Fixture::new();
    let args = ["sim", "bench.sp", "--probe", "v(out)"];
    let flag = "--allow-negative-cap-clamp";
    let fails = |extra: &[&str], code: i32, reason: &str| {
        let out = f.run(&[&args[..], extra].concat());
        let log = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.code(), Some(code), "{extra:?} {log}");
        assert!(log.contains(reason), "{extra:?} {log}");
        assert!(!log.contains("NEGATIVE_CAP_CLAMPED"), "{extra:?} {log}");
    };
    negative_pex(&f, "");
    let bare = f.success(&args);
    // Positive decks are bit-identical and silent with the flag.
    let out = f.run(&[&args[..], &[flag]].concat());
    assert!(out.status.success());
    assert_eq!(String::from_utf8(out.stdout).unwrap(), bare);
    assert!(!String::from_utf8(out.stderr).unwrap().contains("CLAMPED"));

    negative_pex(&f, "C6858 tap 0 -7.28e-19");
    fails(&[], 3, "positive semidefinite");
    fails(
        &["--allow-negative-cap-clamp=1e-19"],
        3,
        "exceeds the clamp bound",
    );
    for bad in ["1garbage", "1foo", "0", "-1f", "nan", "inf", ""] {
        fails(&[&format!("{flag}={bad}")], 2, flag);
    }
    fails(&[flag, flag], 2, flag);
    for accepted in [flag, "--allow-negative-cap-clamp=1f"] {
        let out = f.run(&[&args[..], &[accepted]].concat());
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{log}");
        assert_eq!(String::from_utf8(out.stdout).unwrap(), bare);
        for detail in [
            "warning: NEGATIVE_CAP_CLAMPED Clamped 1 negative capacitors",
            "not for signoff",
            "x1.c6858 between x1.tap and 0: -7.28e-19 F",
        ] {
            assert!(log.contains(detail), "{log}");
        }
    }

    let out = f.success(&[&args[..], &[flag, "--json"]].concat());
    let report = json::parse(&out);
    let clamp = &report["provenance"]["negative_cap_clamp"];
    assert!(matches!(clamp["signoff"], json::Json::False), "{out}");
    assert_eq!(clamp["count"].number(), 1.);
    assert_eq!(clamp["bound_f"].number(), 1e-15);
    assert_eq!(clamp["total_f"].number(), -7.28e-19);
    let instance = &clamp["instances"].array()[0];
    assert_eq!(instance["name"].string(), "x1.c6858");
    assert_eq!(instance["original_f"].number(), -7.28e-19);

    negative_pex(&f, "C6858 tap 0 -1p");
    fails(&[flag], 3, "exceeds the clamp bound");
    negative_pex(&f, "C6858 tap tap -1p");
    fails(&[flag], 3, "exceeds the clamp bound");
}

#[test]
fn negative_cap_clamp_keeps_overflowing_totals_valid_json() {
    let f = Fixture::new();
    negative_pex(&f, "C2 tap 0 -1e308\nC3 tap 0 -1e308");
    let out = f.success(&[
        "sim",
        "bench.sp",
        "--probe",
        "v(out)",
        "--json",
        "--allow-negative-cap-clamp=1e308",
    ]);
    let report = json::parse(&out);
    let clamp = &report["provenance"]["negative_cap_clamp"];
    assert!(matches!(clamp["total_f"], json::Json::Null), "{out}");
    assert_eq!(clamp["count"].number(), 2.);
    for cap in clamp["instances"].array() {
        assert_eq!(cap["original_f"].number(), -1e308);
    }
}

#[test]
fn negative_cap_clamp_ignores_ic_for_floating_island_charge_closure() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "Floating divider
V1 in 0 1
C1 in x 2p
C2 x 0 1p
Cneg x 0 -7.28e-19 ic=0.4
.tran 1p 20p
.end
",
    )
    .unwrap();
    let args = [
        "sim",
        "bench.sp",
        "--probe",
        "v(x)",
        "--allow-negative-cap-clamp",
    ];
    let out = f.run(
        &[
            &args[..],
            &["--json", "--save-state", "state", "--save-at", "5p"],
        ]
        .concat(),
    );
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{log}");
    assert!(log.contains("passive charge closure at x"), "{log}");
    assert!(log.contains("artificial shunt 0.0 S"), "{log}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(
        report["resolved_policy"]["permanent_shunt_siemens"]
            .number()
            .to_bits(),
        0.0_f64.to_bits()
    );
    let restart = f.run(&[&args[..], &["--profile", "--restart", "state"]].concat());
    let log = String::from_utf8(restart.stderr).unwrap();
    assert!(restart.status.success(), "{log}");
    assert_eq!(
        log_field(&log, "trajectory_hash="),
        report["determinism"]["trajectory_hash"].string()
    );
    // At neutral charge, 2p * (x - 1) + 1p * x = 0.
    let trace = String::from_utf8(restart.stdout).unwrap();
    assert!(trace.lines().count() > 1);
    for row in trace.lines().skip(1) {
        let x = row.split_once(',').unwrap().1.parse::<f64>().unwrap();
        assert!((x - 2. / 3.).abs() < 1e-14, "{row}");
    }
}

#[test]
fn negative_cap_clamp_reports_each_sweep_value_once() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "Swept artifact
.param cx=-1e-18
V1 in 0 1
R1 in a 1k
C1 a 0 1f
C2 a 0 {cx}
C3 a in -2e-18
.tran 1p 10p
.end
",
    )
    .unwrap();
    let out = f.run(&[
        "sim",
        "bench.sp",
        "--probe",
        "v(a)",
        "--set",
        "cx=-1e-18,-3e-18,1e-18",
        "--allow-negative-cap-clamp",
    ]);
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{log}");
    for line in [
        "c2 between a and 0: -1e-18 F",
        "c2 between a and 0: -3e-18 F",
        "c3 between a and in: -2e-18 F",
    ] {
        assert_eq!(log.matches(line).count(), 1, "{line}: {log}");
    }
}

#[test]
fn negative_cap_clamp_survives_mx_folding_and_coupling_lumping() {
    let f = Fixture::new();
    // Cdust lumps into shunts. Cneg sits in parallel with a positive
    // coupling that mx would otherwise fold or lump.
    let deck = "Signed couplings
.model n nmos level=1
Vbias g 0 1
Va in 0 PULSE(0 1 5p 5p 5p 1n 2n)
Ra in a 1k
Ma a g 0 0 n l=150n
Mb b g 0 0 n l=150n
Mc c g 0 0 n l=150n
Md d g 0 0 n l=150n
Ca a 0 98f
Cb b 0 98f
Cc c 0 98f
Cd d 0 98f
Cdust c d 2f
Cpos a b 2f
{card}
.tran 1p 50p
.end
";
    let invoke = |card: &str, extra: &[&str]| {
        fs::write(f.0.join("bench.sp"), deck.replace("{card}", card)).unwrap();
        let args = ["sim", "bench.sp", "--profile", "--probe", "v(in),v(a),v(b)"];
        f.run(&[&args[..], extra].concat())
    };
    let run = |card: &str, extra: &[&str]| {
        let out = invoke(card, extra);
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{extra:?} {log}");
        (String::from_utf8(out.stdout).unwrap(), log)
    };
    let flag = "--allow-negative-cap-clamp";
    let card = "Cneg a b -7.28e-19";
    for preset in ["cx", "ax", "mx"] {
        let base = [flag, "--preset", preset];
        let runs = ["1", "4", "8"].map(|n| {
            let mut args = [&base[..], &["--threads", n]].concat();
            if n == "1" {
                args.extend(["--save-state", "state", "--save-at", "17p"]);
            }
            run(card, &args)
        });
        let hash = |log: &str| log_field(log, "trajectory_hash=").to_owned();
        let (serial, first) = &runs[0];
        for (trace, log) in &runs {
            assert!(log.contains("Clamped 1 negative capacitors"), "{log}");
            assert!(
                log.contains("cneg between a and b: -7.28e-19 F"),
                "{preset}: {log}"
            );
            assert_eq!(trace, serial, "{preset}");
            assert_eq!(hash(log), hash(first), "{preset}");
        }
        let saved: f64 = log_field(first, "saved analog checkpoint at ")
            .parse()
            .unwrap();
        let restart = ["--preset", preset, "--threads", "8", "--restart", "state"];
        let (suffix, resumed) = run(
            card,
            &[&restart[..], &["--allow-negative-cap-clamp=1f"]].concat(),
        );
        let expected = serial
            .lines()
            .skip(1)
            .filter(|row| row.split_once(',').unwrap().0.parse::<f64>().unwrap() > saved);
        assert!(suffix.lines().count() > 2);
        assert!(suffix.lines().skip(1).eq(expected), "{preset}");
        assert_eq!(hash(first), hash(&resumed), "{preset}");

        for (other, flags) in [
            (card, &[][..]),
            (card, &["--allow-negative-cap-clamp=2f"]),
            ("", &[flag]),
            ("Cneg a b 0", &[flag]),
            ("Cneg a b -7.29e-19", &[flag]),
        ] {
            let rejected = invoke(other, &[&restart[..], flags].concat());
            let err = String::from_utf8(rejected.stderr).unwrap();
            assert_eq!(
                rejected.status.code(),
                Some(3),
                "{preset} {other} {flags:?}: {err}"
            );
            assert!(rejected.stdout.is_empty());
            assert!(
                err.contains("checkpoint circuit or configuration mismatch"),
                "{err}"
            );
        }
        if preset == "mx" {
            // Only the unsigned pair is lumped. Cneg never enters a shunt.
            assert_eq!(log_field(first, "lumped_caps="), "2->1");
        } else {
            // Same physical waveform, distinct provenance.
            for other in ["", "Cneg a b 0"] {
                let (trace, bare) = run(other, &base);
                assert_eq!(&trace, serial, "{preset}");
                assert_ne!(hash(first), hash(&bare), "{preset}");
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn startup_timings_and_phase_counters_have_separate_stderr_records() {
    let f = phase_counter_fixture();
    let args = [
        SIM,
        &["--osdi", "resistor.osdi", "--profile", "--phase-counters"],
    ]
    .concat();
    let run = f.run(&args);
    let log = String::from_utf8(run.stderr).unwrap();
    assert!(run.status.success(), "{log}");
    assert_eq!(log.matches("startup_timings=").count(), 1);
    let timings = json::parse(log_field(&log, "startup_timings="));
    for key in STARTUP_FIELDS {
        assert!(timings[key].number() > 0., "{key} in {log}");
    }
    let counters = zams_cli::phase_counters::PhaseCounters::from_stderr(&log).unwrap();
    assert_eq!(log_field(&log, "phase_counters="), counters.stderr_json());
}

#[test]
fn profile_reports_startup_timings_per_sweep_point_without_counters() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "RC\n.step param r list 1000 5000\nVbias rail 0 1\nR1 rail out {r}\nC1 out 0 1p\n.tran 1n 4n",
    )
    .unwrap();
    let args = [SIM, &["--json"]].concat();
    let plain = f.success(&args);
    assert!(!plain.contains("startup_timings"));
    let profiled = f.run(&[&args[..], &["--profile"]].concat());
    let log = String::from_utf8(profiled.stderr).unwrap();
    assert!(profiled.status.success(), "{log}");
    let report = String::from_utf8(profiled.stdout).unwrap();
    assert!(!report.contains("phase_counters"));
    let doc = json::parse(&report);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 2);
    let mut records = log
        .lines()
        .filter_map(|s| s.strip_prefix("startup_timings="));
    let mut stripped = report;
    for run in runs {
        let record = records.next().unwrap();
        let timings = json::parse(record);
        for key in STARTUP_FIELDS {
            assert_eq!(run["startup_timings"][key].number(), timings[key].number());
        }
        assert_eq!(timings["osdi_load_ns"].number(), 0.);
        stripped = stripped.replacen(&format!(r#","startup_timings":{record}"#), "", 1);
    }
    assert!(records.next().is_none());
    assert_eq!(stripped, plain);
}

#[cfg(unix)]
#[test]
fn phase_counters_match_profile_and_preserve_waveform() {
    let f = phase_counter_fixture();
    let base = [SIM, &["--osdi", "resistor.osdi"]].concat();
    let csv = f.success(&base);
    let args = [&base[..], &["--phase-counters"]].concat();
    let report = f.success(&[&args[..], &["--threads", "1", "--json", "-o", "trace.csv"]].concat());
    let profiled = f.run(
        &[
            &args[..],
            &[
                "--profile",
                "--threads",
                "20",
                "-o",
                "stats.json",
                "-o",
                "trace.csv",
            ],
        ]
        .concat(),
    );
    let log = String::from_utf8(profiled.stderr).unwrap();
    assert!(profiled.status.success(), "{log}");
    assert_eq!(csv.as_bytes(), fs::read(f.0.join("trace.csv")).unwrap());
    let stats = fs::read_to_string(f.0.join("stats.json")).unwrap();
    assert_eq!(
        report,
        serial_provenance(&without_startup_timings(&stats, &log))
    );
    let doc = json::parse(&report);
    let c = &doc["runs"].array()[0]["phase_counters"];
    for (key, label) in [
        ("newton_iterations", "newton_iterations="),
        ("lu_factorizations", "sparse_factors="),
        ("lu_refactorizations", "sparse_refactors="),
    ] {
        assert_eq!(
            c[key].number(),
            log_field(&log, label).parse::<f64>().unwrap()
        );
    }
    assert!(c["newton_iterations"].number() > 0.);
    assert!(c["lu_factorizations"].number() + c["lu_refactorizations"].number() > 0.);
    assert!(c["lte_rejections"].number() <= log_field(&log, "rejected=").parse::<f64>().unwrap());
    assert_eq!(
        c["fill_in"].number(),
        (c["factor_nnz"].number() - c["structural_nnz"].number()).max(0.)
    );
    let benchmark = f.run(&args);
    assert!(benchmark.status.success());
    assert_eq!(csv.as_bytes(), benchmark.stdout);
    let counters = zams_cli::phase_counters::PhaseCounters::from_stderr(
        &String::from_utf8(benchmark.stderr).unwrap(),
    )
    .unwrap();
    assert!(report.contains(&counters.json()));
}

#[cfg(unix)]
#[test]
fn phase_counters_match_between_single_runs_and_mc_tables() {
    let f = phase_counter_fixture();
    let common = &[
        "--netlist",
        "bench.sp",
        "--probe",
        "i(vbias)",
        "--osdi",
        "resistor.osdi",
    ][..];
    for (command, analysis, format) in [("dc", "dc", ["--json"]), ("sim", "tran", ["--json"])] {
        let single = f.success(&[&[command, "--phase-counters"][..], common, &format].concat());
        let reference = json::parse(&single);
        let one = &reference["runs"].array()[0]["phase_counters"];
        assert!(one["newton_iterations"].number() > 0.);
        assert!(one["lu_factorizations"].number() + one["lu_refactorizations"].number() > 0.);
        let mc = [
            &["mc", "--analysis", analysis, "--runs", "5", "--json"][..],
            common,
        ]
        .concat();
        let plain = f.success(&mc);
        assert!(!plain.contains("phase_counters"));
        let report =
            |threads| f.success(&[&mc[..], &["--threads", threads, "--phase-counters"]].concat());
        let serial = report("1");
        assert_eq!(serial, serial_provenance(&report("20")));
        assert_eq!(serial.matches(r#""phase_counters":"#).count(), 1);
        let data = json::parse(&serial);
        assert_eq!(data["runs"].array()[0]["table"]["rows"].array().len(), 5);
        let total = &data["runs"].array()[0]["phase_counters"];
        for key in [
            "newton_iterations",
            "lu_factorizations",
            "lu_refactorizations",
            "lte_rejections",
        ] {
            assert_eq!(
                total[key].number(),
                5. * one[key].number(),
                "{analysis} {key}"
            );
        }
        for key in ["factor_nnz", "structural_nnz", "fill_in"] {
            assert_eq!(total[key].number(), one[key].number(), "{analysis} {key}");
        }
    }
}

#[test]
fn phase_counters_preserve_dc_and_legacy_mc_tables_across_sweep_workers() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "divider
.step param r list 1k 2k 3k
V1 in 0 1
R1 in out {r}
R2 out 0 2k
.dc V1 0 1 .5
.end",
    )
    .unwrap();
    for (args, rows) in [
        (&["dc"][..], 9),
        (
            &[
                "mc", "--source", "V1", "--mean", "1", "--sigma", "0.1", "--runs", "7",
            ],
            21,
        ),
    ] {
        let base = [args, &["--netlist", "bench.sp", "--probe", "v(out)"]].concat();
        let plain = f.success(&[&base[..], &["--json"]].concat());
        let counted = [&base[..], &["--phase-counters"]].concat();
        let csv = f.run(&counted);
        assert!(csv.status.success());
        assert_eq!(csv.stdout, f.success(&base).as_bytes());
        let counts = zams_cli::phase_counters::PhaseCounters::from_stderr(
            &String::from_utf8(csv.stderr).unwrap(),
        )
        .unwrap();
        assert_eq!(counts.newton_iterations, rows);
        assert_eq!(counts.lte_rejections, 0);
        let field = format!(r#","phase_counters":{}"#, counts.json());
        for threads in ["1", "20"] {
            let report = f.success(&[&counted[..], &["--json", "--threads", threads]].concat());
            assert_eq!(report.matches(&field).count(), 1);
            assert_eq!(
                serial_provenance(&report.replace(&field, "")),
                serial_provenance(&plain)
            );
        }
    }
}

#[test]
fn phase_counters_are_local_to_each_sweep_point() {
    let f = Fixture::new();
    let deck = "RC\nVbias rail 0 PULSE(0 1 1n 10p 10p 1n 2n)\nR1 rail out {r}\nC1 out 0 1p\n.tran 50p 4n\n.end";
    let run = |params: &str| {
        fs::write(
            f.0.join("bench.sp"),
            deck.replace("Vbias", &format!("{params}\nVbias")),
        )
        .unwrap();
        f.success(&[SIM, &["--phase-counters", "--json"]].concat())
    };
    let sweep = json::parse(&run(".step param r list 1000 5000"));
    let points = sweep["runs"].array();
    assert_eq!(points.len(), 2);
    for (point, r) in points.iter().zip([1000, 5000]) {
        let single = json::parse(&run(&format!(".param r={r}")));
        let expected = single["runs"].array()[0]["phase_counters"]["lte_rejections"].number();
        assert!(expected > 0.);
        assert_eq!(point["phase_counters"]["lte_rejections"].number(), expected);
    }
}

fn restart_fixture() -> Fixture {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "RC restart
Vbias rail 0 PWL(0 0 2n 1)
R1 rail out 1k
C1 out 0 1p
.tran 1n 4n 0 100p
.end",
    )
    .unwrap();
    f
}

#[test]
fn restart_reproduces_the_uninterrupted_waveform_suffix() {
    let f = restart_fixture();
    let baseline = f.success(SIM);
    let saved = f.success(&[SIM, &["--save-state", "state", "--save-at", "1.5n"]].concat());
    assert_eq!(saved, baseline);
    assert!(fs::metadata(f.0.join("state")).unwrap().len() > 0);

    // The 100 ps step limit places the checkpoint between the 1 and 2 ns samples.
    let resumed = f.success(&[SIM, &["--restart", "state"]].concat());
    let mut expected = baseline.lines().collect::<Vec<_>>();
    assert_eq!(expected.len(), 5);
    expected.remove(1); // Keep the header and the 2, 3 and 4 ns samples.
    assert_eq!(resumed.lines().collect::<Vec<_>>(), expected);
}

#[test]
fn restart_rejects_invalid_checkpoint_without_emitting_samples() {
    let f = restart_fixture();
    fs::write(f.0.join("state"), b"invalid checkpoint").unwrap();
    let run = f.run(&[SIM, &["--restart", "state"]].concat());
    let err = String::from_utf8_lossy(&run.stderr);
    assert_eq!(run.status.code(), Some(3), "{err}");
    assert!(run.stdout.is_empty());
    assert!(err.contains("invalid analog disk checkpoint"), "{err}");
}

#[cfg(unix)]
#[test]
fn restart_binds_transient_solver_flags() {
    let f = phase_counter_fixture();
    let base = [SIM, &["--osdi", "resistor.osdi"]].concat();
    let flags: [&[&str]; 4] = [
        &["--sparse-lu-mode", "full"],
        &["--ordering-policy", "nd"],
        &["--reduced-newton", "on"],
        &["--tral", "on"],
    ];
    let save = ["--save-state", "state", "--save-at", "2n"];
    let saved = f.success(&[&base[..], &flags.concat(), &save].concat());
    let resume = [&base[..], &["--restart", "state"]].concat();
    let resumed = f.success(&[&resume[..], &flags.concat()].concat());
    let suffix = resumed.split_once('\n').unwrap().1;
    assert!(!suffix.is_empty() && saved.ends_with(suffix));

    // Each change must reach the solver's checkpoint compatibility check.
    for (index, option) in flags.iter().enumerate() {
        let flag = option[0];
        let mut changed = flags;
        changed[index] = &[];
        let run = f.run(&[&resume[..], &changed.concat()].concat());
        let err = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(3), "{flag}: {err}");
        assert!(err.contains("configuration mismatch"), "{flag}: {err}");
    }
}

#[test]
fn condense_notice_follows_effective_tral_once_per_sweep() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "RC\n.step param r list 1k 2k\nVbias rail 0 1\nR1 rail out {r}\nC1 out 0 1p\n.tran 1n 4n",
    )
    .unwrap();
    for (preset, tral, expected) in [("ax", "on", 0), ("ax", "off", 0), ("cx", "on", 0)] {
        let run = f.run(
            &[
                SIM,
                &["--preset", preset, "--tral", tral, "--phase-counters"],
            ]
            .concat(),
        );
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(run.status.success(), "{log}");
        let notices: Vec<_> = log.lines().filter(|l| l.contains("private OSDI")).collect();
        assert_eq!(notices.len(), expected, "{log}");
        for line in notices {
            assert!(line.contains("row condensation is inactive while TRAL is enabled"));
            assert!(line.contains("passive condensation remains active"));
        }
        let records: Vec<_> = log
            .lines()
            .filter(|l| l.starts_with("phase_counters="))
            .collect();
        assert_eq!(records.len(), 2, "{log}");
        for record in records {
            zams_cli::phase_counters::PhaseCounters::from_stderr(record).unwrap();
            assert_eq!(record.matches(':').count(), 7);
        }
    }
}

#[test]
fn tral_certification_rejects_delay_history_before_samples() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "Delay\nVbias rail 0 1\nT1 rail 0 out 0 z0=50 td=1n\nRload out 0 50\n.tran 10p 2n",
    )
    .unwrap();
    let base = [SIM, &["--preset", "cx"]].concat();
    let plain = f.run(&[&base[..], &["--verbose"]].concat());
    let log = String::from_utf8(plain.stderr).unwrap();
    assert!(
        plain.status.success() && log.contains("tral_enabled=false"),
        "{log}"
    );
    assert!(!log.contains("private OSDI"));
    let explicit = f.run(&[&base[..], &["--tral", "on", "--profile"]].concat());
    let log = String::from_utf8(explicit.stderr).unwrap();
    assert!(
        explicit.status.success() && log.contains("delay history disables TRAL"),
        "{log}"
    );
    assert!(
        log.contains("tral_enabled=false tral_certify=false"),
        "{log}"
    );
    assert_eq!(explicit.stdout, plain.stdout);
    let run = f.run(&[&base[..], &["--tral-certify", "on"]].concat());
    let err = String::from_utf8(run.stderr).unwrap();
    assert!(!run.status.success() && run.stdout.is_empty(), "{err}");
    assert!(
        err.contains("--tral-certify") && err.contains("replaced_by"),
        "{err}"
    );
}

#[test]
fn uic_implicit_supply_matches_declared_across_methods_and_presets() {
    let root = osdi_dir::osdi_dir();
    let f = Fixture::new();
    'deck: for (cards, probe, supply) in [
        (
            include_str!("../../zams-solve/tests/support/v0161/ihp_cap_uic.sp"),
            "v(n1)",
            " v(dd)=1.2",
        ),
        (
            include_str!("../../zams-solve/tests/support/v0161/sky_cap_uic.sp"),
            "v(n1)",
            " v(dd)=1.8",
        ),
        (
            include_str!("../../zams-solve/tests/support/v0161/sky_sram.sp"),
            "v(q)",
            " v(dd)=1.8",
        ),
    ] {
        let mut source = cards.to_owned();
        for line in cards.lines() {
            if let Some((kind @ ("pre_osdi" | ".include"), file)) = line.split_once(' ') {
                let path = root.join(file);
                if !path.is_file() {
                    eprintln!("skipping optional model, missing {}", path.display());
                    continue 'deck;
                }
                source = source.replace(
                    line,
                    &format!(
                        "{kind} \"{}\"",
                        zams_api::clean_canonicalize(&path).unwrap().display()
                    ),
                );
            }
        }
        let implicit = source.replace(supply, "");
        assert_ne!(source, implicit);
        fs::write(f.0.join("declared.sp"), source).unwrap();
        fs::write(f.0.join("implicit.sp"), implicit).unwrap();
        for [option, mode] in [
            ["--preset", "cx"],
            ["--preset", "ax"],
            ["--preset", "mx"],
            ["--method", "gear"],
            ["--method", "be"],
        ] {
            let run = |file| f.success(&["sim", file, "--probe", probe, option, mode]);
            let reference = run("declared.sp");
            assert!(reference.lines().count() > 1);
            assert_eq!(
                run("implicit.sp"),
                reference,
                "{} {mode}",
                cards.lines().next().unwrap()
            );
        }
    }
}

#[test]
fn time_zero_restart_preserves_sky130_uic_discharge_trajectory() {
    // Match c2_discharge_uic through the CLI, which extracts UIC and ic=
    // before passing the remaining cards to the solver.
    let root = osdi_dir::osdi_dir();
    let models = root.join("pdk_models/sky130-models");
    let library = root.join("osdi/bsim4_ecl.osdi");
    let lod = models.join("models/parameters/lod.spice");
    let tt = models.join("cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice");
    let mismatch = models.join("cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice");
    if let Some(path) = [&library, &lod, &tt, &mismatch]
        .iter()
        .find(|p| !p.is_file())
    {
        eprintln!(
            "skipping optional SKY130 discharge, missing {}",
            path.display()
        );
        return;
    }
    let f = Fixture::new();
    let deck = format!(
        "SKY130 discharge
.include \"{}\"
.include \"{}\"
.include \"{}\"
.option reltol=1e-4
Vdd dd 0 1.8
XA out g 0 0 sky130_fd_pr__nfet_01v8 w=1u l=0.15u
Vg g 0 1.8
Cl out 0 100f ic=1.8
.tran 10p 2n uic
.end",
        lod.display(),
        tt.display(),
        mismatch.display()
    );
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let run = |threads: &str, extra: &[&str]| {
        let args = [
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(out)",
            "--profile",
            "--osdi",
            library.to_str().unwrap(),
            "--threads",
            threads,
        ];
        let output = f.run(&[&args[..], extra].concat());
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{log}");
        // The digest covers every accepted time and state, including hidden nodes.
        let digest = u64::from_str_radix(log_field(&log, "trajectory_hash="), 16).unwrap();
        (digest, output.stdout)
    };
    let fresh = run("1", &[]);
    assert_eq!(
        run("1", &["--save-state", "state", "--save-at", "0s"]),
        fresh
    );
    for workers in ["1", "4", "8"] {
        assert_eq!(run(workers, &["--restart", "state"]), fresh, "{workers}T");
    }
}

#[cfg(unix)]
#[test]
fn osdi_node_ic_with_uic_warns_only_on_fresh_start() {
    let f = Fixture::new();
    build_mock_resistor(&f);
    fs::write(f.0.join("bench.sp"),
        "OSDI startup\n.model dut resistor\nN1 out 0 dut\nC1 out 0 1p\n.ic v(out)=0.1\n.tran 1p 4p\n.end\n",
    ).unwrap();
    let args = [
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(out)",
        "--osdi",
        "resistor.osdi",
        "--uic",
    ];
    for extra in [
        &["--save-state", "state", "--save-at", "0s"][..],
        &["--restart", "state"][..],
        &["--restart", "state"][..],
    ] {
        let run = f.run(&[&args[..], extra].concat());
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(run.status.success(), "{log}");
        assert!(!log.contains("node .ic with uic"), "{log}");
    }
}

#[cfg(unix)]
#[test]
fn osdi_transient_limits_warn_once_only_for_affected_setups() {
    let f = Fixture::new();
    build_mock_resistor(&f);
    let check = |load: &str, ic: &str, uic: &str, options: &str| {
        let deck = format!(
            "OSDI limits\n.model dut resistor\n{load}\nC1 out 0 1p\n{ic}\n.temp 25 30\n.tran 1p 4p {uic}\n.end\n"
        );
        fs::write(f.0.join("bench.sp"), &deck).unwrap();
        let mut args = vec![
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(out)",
            "--osdi",
            "resistor.osdi",
        ];
        args.extend(options.split_whitespace());
        let run = f.run(&args);
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(run.status.success(), "{deck} {options} {log}");
        for text in [
            "known v0.16.0 limit",
            "corner-jump charge targets",
            "node .ic with uic",
        ] {
            assert!(!log.contains(text), "{text}: {deck} {options} {log}");
        }
        assert!(!String::from_utf8(run.stdout).unwrap().contains("warning:"));
    };
    let native = "N1 out 0 dut";
    let ic = ".ic v(out)=0.1";
    check(native, "", "", "");
    check(native, "", "", "--method be --tral on");
    check(native, "", "", "--method trbdf2");
    check(native, "", "", "--method be --tral off");
    check(native, ic, "", "");
    check(native, "", "uic", "");
    check(native, ic, "uic", "");
    check(native, ic, "", "--uic --method be");
    // Delay history disables TRAL even when requested.
    let delay = "N1 out 0 dut\nT1 out 0 far 0 z0=50 td=1n\nR1 far 0 50";
    check(delay, "", "", "--method be --tral on");
    // Loading a library alone does not put an OSDI instance in the circuit.
    check("R1 out 0 1k", ic, "uic", "--method trbdf2");
}

#[cfg(unix)]
#[test]
fn batch_osdi_node_ic_with_uic_warns_once_on_stderr() {
    let f = Fixture::new();
    build_mock_resistor(&f);
    let deck = "OSDI startup\npre_osdi ./resistor.osdi\n.model dut resistor\nN1 out 0 dut\nC1 out 0 1p\n.ic v(out)=0.1\n.temp 25 30\n.tran 1p 4p uic\n.end\n";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let warning = |args: &[&str]| {
        let run = f.run(args);
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(run.status.success(), "{args:?} {log}");
        assert!(!String::from_utf8(run.stdout).unwrap().contains("warning:"));
        assert!(!log.contains("node .ic with uic"), "{args:?} {log}");
    };
    warning(&["sim", "bench.sp", "--probe", "v(out)"]);
    for args in [
        &["-b", "bench.sp"][..],
        &["bench.sp"],
        &["-b", "--json", "bench.sp"],
    ] {
        warning(args);
    }
}

#[cfg(unix)]
#[test]
fn uic_bias_failure_warns_for_the_affected_instance_once() {
    let f = Fixture::new();
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    assert!(Command::new("cc")
        .args(["-std=c11", "-fPIC", "-shared", "-DSINGULAR", "-I"])
        .arg(root.join("../zams-osdi/tests/osdi_mock"))
        .arg(root.join("../zams-solve/tests/support/mock_uic.c"))
        .arg("-lm")
        .arg("-o")
        .arg(f.0.join("bias.osdi"))
        .status()
        .unwrap()
        .success());
    fs::write(
        f.0.join("bench.sp"),
        "OSDI bias
pre_osdi ./bias.osdi
.model m bias
Nidle idle 0 m
R1 idle 0 1k
Nbiased p 0 m
V1 p 0 1
.ic v(p)=1
.temp 25 30
.tran 1p 5p uic
.end
",
    )
    .unwrap();
    for args in [
        &["sim", "bench.sp", "--probe", "v(p)"][..],
        &["-b", "--json", "bench.sp"],
    ] {
        let run = f.run(args);
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(run.status.success(), "{log}");
        assert_eq!(
            log.matches("OSDI nbiased (instance 1) uic internal bias did not converge")
                .count(),
            1,
            "{log}"
        );
        assert!(!log.contains("OSDI nidle"));
        assert!(!String::from_utf8(run.stdout).unwrap().contains("warning:"));
    }
}

#[test]
fn uic_vbic_retry_names_the_device() {
    let lib = osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !lib.is_file() {
        return;
    }
    let f = Fixture::new();
    // Forward-bias N1 enough to exercise the retry on Rev. 3.1. A quiet
    // N2 comes first in the source but follows N1 in the native arena.
    let deck = include_str!("../../zams-solve/tests/support/v0161/vbic4.sp")
        .replace("pre_osdi osdi/vbic_1p3.osdi\n", "")
        .replace("v(b)=0.8", "v(b)=0.85")
        .replace("N1 c b", "N2 0 0 0 0 dut\nN1 c b");
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let run = f.run(&[
        "sim",
        "bench.sp",
        "--probe",
        "v(c)",
        "--osdi",
        lib.to_str().unwrap(),
    ]);
    let log = String::from_utf8(run.stderr).unwrap();
    assert!(run.status.success(), "{log}");
    assert_eq!(
        log.matches("OSDI n1 (instance 1) uic jump failed").count(),
        1,
        "{log}"
    );
}

#[cfg(unix)]
#[test]
fn tral_modes_report_solver_work_and_exact_endpoint() {
    let f = Fixture::new();
    build_mock_resistor(&f);
    fs::write(
        f.0.join("bench.sp"),
        DECK.replace("load_analog", "resistor"),
    )
    .unwrap();
    let base = [SIM, &["--osdi", "resistor.osdi"]].concat();
    for (flags, enabled) in [
        (&["--tral", "on"][..], true),
        (&["--tral", "off"], false),
        (&[], false),
    ] {
        let dest = if enabled { "-" } else { "report.json" };
        let format = if dest == "-" {
            &["--json"][..]
        } else {
            &["-o", dest, "-o", "trace.csv"]
        };
        let run = f.run(&[&base[..], flags, &["--verbose"], format].concat());
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let summary = String::from_utf8(run.stderr).unwrap();
        let count = |prefix| {
            summary
                .split_whitespace()
                .find_map(|s| s.strip_prefix(prefix))
                .unwrap()
                .parse::<u64>()
                .unwrap()
        };
        let hits = count("latent_hits=");
        let active = count("active_evals=");
        assert!(active > 0);
        assert_eq!(hits > 0, enabled);
        assert!(summary.contains(&format!("tral_enabled={enabled}")));
        let stdout = String::from_utf8(run.stdout).unwrap();
        let json = if dest == "-" {
            stdout
        } else {
            let trace = fs::read_to_string(f.0.join("trace.csv")).unwrap();
            let last = trace.lines().last().unwrap().split_once(',').unwrap().0;
            assert_eq!(last.parse::<f64>().unwrap(), 4e-9);
            fs::read_to_string(f.0.join(dest)).unwrap()
        };
        let doc = json::parse(&json);
        let point = &doc["runs"].array()[0];
        assert_eq!(point["tstop"].number(), 4e-9);
        assert_eq!(point["t_last"].number(), 4e-9);
        assert_eq!(matches!(point["tral_enabled"], json::Json::True), enabled);
        assert_eq!(point["latent_hits"].number(), hits as f64);
        assert_eq!(point["active_evals"].number(), active as f64);
    }
}

#[test]
fn latin1_dspf_and_vec_comments_preserve_dc_values() {
    let f = Fixture::new();
    let top = include_str!("../../../tests/fixtures/issues/1323/top.sp");
    let cell = include_bytes!("../../../tests/fixtures/issues/1323/clean.dspf");
    fs::write(
        f.0.join("amp.dspf"),
        [b"* 25 \xb0C\n".as_slice(), cell].concat(),
    )
    .unwrap();
    fs::write(f.0.join("top.sp"), top).unwrap();
    let dc = ["dc", "top.sp", "--probe", "v(out)"];
    let result = f.success(&[&dc[..], &["--dspf", "amp.dspf"]].concat());
    assert!((result.lines().nth(1).unwrap().parse::<f64>().unwrap() - 0.19096289).abs() < 1e-8);
    fs::write(
        f.0.join("top.sp"),
        top.replace(".op", ".dspf_include \"amp.dspf\" cell=amp\n.op"),
    )
    .unwrap();
    assert_eq!(f.success(&dc), result);

    fs::write(
        f.0.join("in.vec"),
        b"; 25 \xb0C\nradix 1\nio i\nvname a\n0 1\n10 0\n",
    )
    .unwrap();
    fs::write(
        f.0.join("vec.sp"),
        "vector\n.vec \"in.vec\"\nR1 a 0 1k\n.op\n.end",
    )
    .unwrap();
    assert_eq!(
        f.success(&["dc", "vec.sp", "--probe", "v(a)"]).trim(),
        "v(a)\n1"
    );
}

#[cfg(all(target_os = "linux", target_env = "gnu"))]
#[test]
fn compile_isolates_the_compiler_from_ld_preload() {
    let f = Fixture::new();
    executable::write(
        &f.0.join("compiler"),
        r#"#!/bin/sh
test -z "${LD_PRELOAD+x}" || exit 1
printf '%s' "$COMPILER_MARKER" > model.osdi
"#,
    )
    .unwrap();
    // Start the CLI with a real, loadable library, without modifying the
    // environment of this test process or relying on a particular filename.
    let output = f
        .command(&["compile", "load.vams", "--openvaf-bin", "compiler"])
        .env("LD_PRELOAD", "libm.so.6")
        .env("COMPILER_MARKER", "inherited")
        .env("ZAMS_CACHE_DIR", f.0.join("cache"))
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let path = String::from_utf8(output.stdout).unwrap();
    assert_eq!(fs::read(path.trim()).unwrap(), b"inherited");
}

#[cfg(unix)]
#[test]
fn compile_accepts_latin1_verilog_comments() {
    let f = Fixture::new();
    executable::write(
        &f.0.join("compiler"),
        "#!/bin/sh\nprintf abc > model.osdi\n",
    )
    .unwrap();
    let args = ["compile", "load.vams", "--openvaf-bin", "compiler"];
    let plain = f.success(&args);
    fs::write(
        f.0.join("load.vams"),
        [b"// 25 \xb0C\n".as_slice(), MODEL.as_bytes()].concat(),
    )
    .unwrap();
    assert_eq!(f.success(&args), plain);
}

#[test]
fn compile_rejects_unsupported_directives_before_compiler_lookup() {
    let f = Fixture::new();
    for directive in [
        "`ifdef ALT",
        "`else",
        "`endif",
        "`define ALT 1",
        "`include \"user.va\"",
    ] {
        let src = format!("`timescale 1ns/1ps\n  {directive}\n{MODEL}");
        fs::write(f.0.join("load.vams"), src).unwrap();
        let run = f.run(&["compile", "load.vams", "--openvaf-bin", "missing"]);
        assert!(!run.status.success() && run.stdout.is_empty());
        let err = String::from_utf8(run.stderr).unwrap();
        assert!(
            err.contains("load.vams:2:3: unsupported preprocessor directive"),
            "{err}"
        );
        assert!(err.contains(directive), "{err}");
    }
    assert!(!f.0.join("cache").exists());
}

#[cfg(unix)]
#[test]
fn compile_verifies_cached_model_digest_before_reuse() {
    let f = Fixture::new();
    let compiler = f.0.join("compiler");
    executable::write(&compiler, "#!/bin/sh\nprintf abc > model.osdi\n").unwrap();
    fs::write(
        f.0.join("load.vams"),
        format!("`include \"disciplines.vams\" // standard\n`timescale 1ns/1ps\n{MODEL}"),
    )
    .unwrap();
    let args = ["compile", "load.vams", "--openvaf-bin", "compiler"];
    let built = f.success(&args);
    let path = PathBuf::from(built.trim());
    assert!(path.starts_with(f.0.join("cache")));
    assert_eq!(
        fs::read_to_string(path.with_file_name("model.osdi.sha256"))
            .unwrap()
            .trim(),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    assert_eq!(f.success(&args), built);
    fs::write(&path, b"abd").unwrap();
    for flags in [
        &["--openvaf-bin", "compiler", "--vams", "load.vams"][..],
        &["--osdi", path.to_str().unwrap()],
    ] {
        let run = f.run(&[SIM, flags].concat());
        assert!(!run.status.success());
        assert!(run.stdout.is_empty());
        assert!(String::from_utf8_lossy(&run.stderr).contains("OSDI SHA-256 mismatch"));
    }
}

#[cfg(unix)]
#[test]
fn compile_prefers_zams_compiler_and_cache_then_falls_back_to_legacy() {
    let f = Fixture::new();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&f.0).args(["pdk", "compile", "load.vams"]);
    let cache = f.0.join("ZAMS cache");
    let compiler = f.0.join("ZAMS compiler");
    executable::write(&compiler, "#!/bin/sh\necho ZAMS > model.osdi\n").unwrap();
    cmd.env("PATH", &f.0)
        .env("HOME", &f.0)
        .env("ZAMS_OSDI_DIR", f.0.join("missing-bundle"))
        .env_remove("ZAMS_OPENVAF_BIN")
        .env_remove("ZAMS_CACHE_DIR")
        .env("XEZIM_OPENVAF_BIN", &compiler)
        .env("XEZIM_CACHE_DIR", f.0.join("old-cache"));
    let legacy = cmd.output().unwrap();
    assert!(!legacy.status.success() && legacy.stdout.is_empty());
    assert!(!f.0.join("old-cache").exists());
    let run = cmd
        .env("ZAMS_OPENVAF_BIN", &compiler)
        .env("ZAMS_CACHE_DIR", &cache)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let path = PathBuf::from(String::from_utf8(run.stdout).unwrap().trim());
    assert!(path.starts_with(cache));
    assert_eq!(fs::read_to_string(path).unwrap().trim(), "ZAMS");
}

#[cfg(unix)]
#[test]
fn compiler_discovery_ignores_cwd_bundle_and_relative_path_entries() {
    let f = Fixture::new();
    let bin = f.0.join("third_party/osdi/bin");
    fs::create_dir_all(&bin).unwrap();
    let compiler = bin.join("openvaf-r");
    executable::write(&compiler, "#!/bin/sh\necho cwd-compiler >&2\nexit 1\n").unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .env_remove("ZAMS_OSDI_DIR")
        .env_remove("ZAMS_OPENVAF_BIN")
        .env("XEZIM_AMS_OSDI_DIR", f.0.join("third_party/osdi"))
        .env("XDG_CACHE_HOME", f.0.join("cache"))
        .env("PATH", "third_party/osdi/bin")
        .args(["pdk", "compile", "load.vams"])
        .output()
        .unwrap();
    assert!(!String::from_utf8_lossy(&run.stderr).contains("cwd-compiler"));
    assert!(fs::read_dir(&f.0).unwrap().all(|entry| {
        let entry = entry.unwrap();
        !entry.file_name().to_string_lossy().starts_with('.') || !entry.path().is_dir()
    }));
}

#[test]
fn sim_errpreset_overrides_the_deck_at_the_solver_boundary() {
    let f = Fixture::new();
    let deck = "Adaptive RC\nI1 0 x PWL(0 0 1 1)\nR1 x 0 1\nC1 x 0 1\n.option method=trbdf2 errpreset=moderate\n.tran 0.1 1\n.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(x)"];
    let moderate = f.success(&args);
    let liberal = f.success(&[&args[..], &["--errpreset", "liberal"]].concat());
    assert_ne!(liberal, moderate);
    fs::write(
        f.0.join("bench.sp"),
        deck.replace("moderate", "liberal reltol=2.5e-4"),
    )
    .unwrap();
    assert_eq!(liberal, f.success(&args));
    let invalid = f.run(&[&args[..], &["--errpreset", "bad"]].concat());
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("--errpreset requires"));
}

#[test]
fn typed_private_nodes_keep_their_case_scope_and_spice_isolation() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "bindings\nVa a 0 6\nVb b 0 12\nVmid mid 0 99\n.tran 1n 1n",
    )
    .unwrap();
    fs::write(f.0.join("load.vams"), "module child(inout electrical p); electrical vss;
        analog begin I(p,vss) <+ V(p,vss); I(vss) <+ V(vss); end endmodule
        module top(inout electrical a,b); electrical mid,MID;
        child c1(a); child c2(b);
        analog begin I(a,mid) <+ V(a,mid); I(mid,MID) <+ V(mid,MID); I(MID) <+ V(MID); end endmodule").unwrap();
    let actual = f.success(&[
        "sim",
        "--netlist",
        "bench.sp",
        "--typed-vams",
        "load.vams",
        "--probe",
        "i(va),i(vb),i(vmid)",
    ]);
    for row in actual.lines().skip(1) {
        let values: Vec<f64> = row.split(',').skip(1).map(|s| s.parse().unwrap()).collect();
        // Independent two-ohm child loads plus a three-ohm series path on a.
        for (measured, expected) in values.iter().zip([-5., -6., 0.]) {
            assert!((measured - expected).abs() < 1e-8, "{row}");
        }
    }
}

#[test]
fn typed_external_ports_must_bind_uniquely_and_source_is_protected() {
    let f = Fixture::new();
    fs::write(f.0.join("bench.sp"), "ports\nVbias rail 0 1\n.tran 1n 1n").unwrap();
    for (ports, error) in [("rail,unused", "undefined"), ("rail,RAIL", "collision")] {
        fs::write(
            f.0.join("load.vams"),
            format!("module m(inout electrical {ports}); analog I(rail) <+ V(rail); endmodule"),
        )
        .unwrap();
        let run = f.run(&[SIM, &["--typed-vams", "load.vams"]].concat());
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains(error),
            "{run:?}"
        );
    }
    let src = "module m(inout electrical rail); analog I(rail) <+ V(rail); endmodule";
    fs::write(f.0.join("load.json"), src).unwrap();
    for flag in ["--wave-out", "-o"] {
        let run = f.run(&[SIM, &["--typed-vams", "load.json", flag, "./load.json"]].concat());
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("overwrite")
        );
        assert_eq!(fs::read_to_string(f.0.join("load.json")).unwrap(), src);
    }
}

#[test]
fn typed_dc_ac_and_tf_use_each_temperature_and_bias_jacobian() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "divider
Vin in 0 DC -1 AC 1
Rseries in out 10
.temp 0 80
.dc Vin -1 1 1
.ac lin 1 1000 1000
.tf V(out) Vin
.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical out);
analog begin
    if (V(out) >= 0) I(out) <+ $vt * V(out);
    else I(out) <+ 2 * $vt * V(out);
    I(out) <+ ddt(1e-6*V(out));
end endmodule
module other(inout electrical absent); analog I(absent) <+ 1; endmodule",
    )
    .unwrap();
    let common = [
        "--netlist",
        "bench.sp",
        "--typed-vams",
        "load.vams",
        "--top",
        "load",
    ];
    let rows = |command, flags: &[&str]| -> Vec<Vec<f64>> {
        f.success(&[&[command][..], &common, flags].concat())
            .lines()
            .skip(1)
            .map(|s| s.split(',').map(|n| n.parse().unwrap()).collect())
            .collect()
    };
    let close =
        |got: f64, expected: f64| assert!((got - expected).abs() < 1e-8, "{got} vs {expected}");
    let dc = rows("dc", &["--probe", "v(out)"]);
    let ac = rows("ac", &["--probe", "v(out)"]);
    let tf = rows("tf", &[]);
    assert_eq!((dc.len(), ac.len(), tf.len()), (6, 2, 2));
    for (i, temp) in [0., 80.].into_iter().enumerate() {
        let vt = (273.15 + temp) * 1.380649e-23 / 1.602176634e-19;
        for (j, vin) in [-1., 0., 1.].into_iter().enumerate() {
            let row = &dc[3 * i + j];
            assert_eq!(&row[..2], [temp, vin]);
            let g = if vin >= 0. { vt } else { 2. * vt };
            close(row[2], vin / (1. + 10. * g));
        }
        // AC and TF linearize at Vin = -1. DC sweep overrides are local to dc.
        let g = 2. * vt;
        let re = 1. + 10. * g;
        let im = 10. * std::f64::consts::TAU * 1000. * 1e-6;
        assert_eq!(&ac[i][..2], [temp, 1000.]);
        close(ac[i][2], re / (re * re + im * im));
        close(ac[i][3], -im / (re * re + im * im));
        assert_eq!(tf[i][0], temp);
        close(tf[i][1], 1. / re);
        close(tf[i][2], 10. + 1. / g);
        close(tf[i][3], 10. / re);
    }
}

#[test]
fn typed_analyses_reject_conditional_ddt_at_the_call_site() {
    let f = Fixture::new();
    for body in [
        "if (V(a)) I(a) <+ 1; else I(a) <+\n  ddt(V(a));",
        "I(a) <+ 0 ?\n  ddt(V(a)) : 1;",
        "if (0) begin I(a) <+ 1 + sin(\n  ddt(V(a))); end",
    ] {
        fs::write(
            f.0.join("load.vams"),
            format!("module load(inout electrical a);\nanalog {body}\nendmodule"),
        )
        .unwrap();
        for command in ["dc", "ac", "tf"] {
            let run = f.run(&[
                command,
                "--netlist",
                "bench.sp",
                "--typed-vams",
                "load.vams",
            ]);
            let err = String::from_utf8(run.stderr).unwrap();
            assert!(!run.status.success() && run.stdout.is_empty());
            assert!(
                err.contains("load.vams:3:3:") && err.contains("ddt") && err.contains("branch"),
                "{err}"
            );
        }
    }
}

#[test]
fn closed_loop_idt_matches_exact_rc_ac_and_ramp_response() {
    let f = Fixture::new();
    // The feedback path crosses the VAMS/SPICE boundary through Eerror.
    fs::write(
        f.0.join("bench.sp"),
        "integrator RC
Vin vin 0 PWL(0 0.4 4u 1.4) AC 1
Eerror err 0 vin out 1
.ac dec 4 1000 1e7
.tran 100n 4u 0 5n
.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module rc(inout electrical err,out);
analog I(out) <+ V(out) - idt(V(err)/1e-6);
endmodule",
    )
    .unwrap();
    let rows = |analysis| -> Vec<Vec<f64>> {
        f.success(&[
            analysis,
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(out)",
        ])
        .lines()
        .skip(1)
        .map(|line| line.split(',').map(|v| v.parse().unwrap()).collect())
        .collect()
    };
    let ac = rows("ac");
    assert_eq!(ac.len(), 17);
    for row in ac {
        let w = std::f64::consts::TAU * row[0] * 1e-6;
        let re = 1. / (1. + w * w);
        let error = (row[1] - re).hypot(row[2] + w * re);
        assert!(error <= 1e-4, "AC at {} Hz: {error:e}", row[0]);
    }
    let tran = rows("sim");
    assert_eq!(tran.len(), 40);
    for row in tran {
        let t = row[0] / 1e-6;
        let expected = 0.4 + 0.25 * (t + (-t).exp_m1());
        assert!(
            (row[1] - expected).abs() <= 1e-4,
            "transient at {t} us: {} vs {expected}",
            row[1]
        );
    }
}

#[test]
fn idt_with_clamped_feedback_is_rejected_before_dc_ac_or_transient_output() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module m(inout electrical a);
analog I(a) <+ idt(V(a)); endmodule",
    )
    .unwrap();
    fs::write(
        f.0.join("bench.sp"),
        "clamped integrator
Vbias a 0 0 AC 1
.option gmin=1e-2
.ac lin 1 1000 1000
.tran 1n 2n
.end",
    )
    .unwrap();
    for analysis in ["dc", "ac", "sim"] {
        let run = f.run(&[
            analysis,
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(a)",
        ]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(
            err.contains("load.vams:2:16:") && err.contains("idt") && err.contains("DC-singular"),
            "{err}"
        );
    }
}

#[test]
fn typed_soa_resolves_a_narrow_peak_between_ramp_samples() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "ramp\nVin in 0 PWL(0 0 1 1)\nRout out 0 1k\n.tran 1 1\n.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module peak(inout electrical in,out);
         analog I(out) <+ -0.006 / (1 + 1e6*(V(in)-0.5)*(V(in)-0.5));
         endmodule",
    )
    .unwrap();
    let check = |limit, code| {
        let out = f.run(&[
            "soa",
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(out)",
            "--limit",
            limit,
        ]);
        assert_eq!(out.status.code(), Some(code), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let report = check("1", 1);
    let peak = json::parse(&report);
    assert!(matches!(peak["violated"], json::Json::True), "{report}");
    assert!((peak["peak_abs"].number() - 6.).abs() < 1e-5, "{report}");
    assert!((peak["time_s"].number() - 0.5).abs() < 1e-6);
    assert!(check("7", 5).contains("\"violated\":null"));
}

#[test]
fn bound_integrator_checks_cover_periodic_monitor_and_replay_commands() {
    let f = Fixture::new();
    for (drive, law) in [("Vbias a 0 0", "idt(V(a))"), ("Rbias a 0 50", "idt(V(b))")] {
        fs::write(f.0.join("bench.sp"), format!("integrator\n{drive}\nRfeedback b 0 50\nRin pad 0 50\nVdd rail 0 1\n.tran 1n 20n\n.end")).unwrap();
        fs::write(
            f.0.join("load.vams"),
            format!("module m(inout electrical a,b);\nanalog I(a) <+ {law}; endmodule"),
        )
        .unwrap();
        let common = ["--netlist", "bench.sp", "--typed-vams", "load.vams"];
        for args in [
            &["pss", "--period", "4n", "--probe", "v(a)"][..],
            &["pss", "--autonomous", "--probe", "v(a)"],
            &[
                "pac",
                "--period",
                "4n",
                "--probe",
                "v(a)",
                "--frequency",
                "1k",
            ],
            &[
                "pnoise",
                "--period",
                "4n",
                "--probe",
                "v(a)",
                "--frequency",
                "1k",
            ],
            &["soa", "--probe", "v(a)", "--limit", "1"],
            &["why"],
        ] {
            let run = f.run(&[args, &common].concat());
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(
                !run.status.success()
                    && run.stdout.is_empty()
                    && err.contains("load.vams:2:16:")
                    && err.contains("DC-singular"),
                "{args:?}: {run:?}"
            );
        }
    }
}

#[test]
fn idt_uses_the_swept_control_bias() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module m(inout electrical a,ctrl);\nanalog I(a) <+ V(ctrl) * idt(V(a)); endmodule",
    )
    .unwrap();
    let args = [
        "dc",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(a)",
        "--typed-vams",
        "load.vams",
    ];
    for (sweep, points) in [("Vctrl 1 2 1", 2), ("Ibias 1 2 1 Vctrl 1 2 1", 4)] {
        fs::write(
            f.0.join("bench.sp"),
            format!("swept gain\nVctrl ctrl 0 0\nIbias a 0 0\n.dc {sweep}\n.end"),
        )
        .unwrap();
        let result = f.success(&args);
        f.success(&[
            "why",
            "--live",
            "--analysis",
            "dc",
            "--typed-vams",
            "load.vams",
            "--netlist",
            "bench.sp",
        ]);
        assert_eq!(result.lines().skip(1).count(), points);
        for row in result.lines().skip(1) {
            assert!(
                row.rsplit(',')
                    .next()
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
                    .abs()
                    < 1e-9
            );
        }
    }
    // Autonomous startup should reach the oscillation check at the first
    // requested voltage. The nominal zero gain would leave the state free.
    fs::write(
        f.0.join("bench.sp"),
        "swept gain\nVctrl ctrl 0 0\nIbias a 0 0\n.tran 1n 10n\n.end",
    )
    .unwrap();
    let run = f.run(&[
        "study",
        "pss",
        "--corner",
        "TT=bench.sp",
        "--vctrl",
        "1,2",
        "--probe",
        "v(a)",
        "--typed-vams",
        "load.vams",
    ]);
    let error = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && error.contains("Vctrl=1 V")
            && error.contains("no resolved periodic"),
        "{run:?}"
    );
    fs::write(
        f.0.join("bench.sp"),
        "swept gain\nVctrl ctrl 0 1\nIbias a 0 0\n.dc Vctrl 1 0 -1\n.end",
    )
    .unwrap();
    let run = f.run(&args);
    assert_eq!(run.status.code(), Some(4));
    assert_eq!(run.stdout, b"source_value,v(a)\n1,0\n");
}

#[test]
fn periodic_time_options_require_finite_values() {
    let f = Fixture::new();
    for args in [
        &["pss", "--period", "NaN"][..],
        &["pss", "--period", "2n", "--start", "inf"],
        &["pss", "--autonomous", "--period", "1e308T"],
        &["pss", "--autonomous", "--start", "NaN"],
        &[
            "study",
            "pss",
            "--corner",
            "TT=bench.sp",
            "--vctrl",
            "1,2",
            "--period",
            "inf",
        ],
        &[
            "study",
            "pss",
            "--corner",
            "TT=bench.sp",
            "--vctrl",
            "1,2",
            "--start",
            "NaN",
        ],
    ] {
        let run = f.run(&[args, &["--probe", "v(a)"]].concat());
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("finite"),
            "{run:?}"
        );
    }
}

#[test]
fn why_live_dc_checks_idt_at_the_requested_time() {
    check_why_dc_idt_time(true);
}

#[test]
fn why_static_dc_checks_idt_at_the_requested_time() {
    check_why_dc_idt_time(false);
}

fn check_why_dc_idt_time(live: bool) {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module m(inout electrical a,ctrl);\nanalog I(a) <+ V(ctrl) * idt(V(a)); endmodule",
    )
    .unwrap();
    let mut args = vec![
        "why",
        "--analysis",
        "dc",
        "--netlist",
        "bench.sp",
        "--typed-vams",
        "load.vams",
        "--time",
        "1",
    ];
    if live {
        args.push("--live");
    }
    for (initial, final_gain) in [(0, 1), (1, 0)] {
        fs::write(
            f.0.join("bench.sp"),
            format!("timed gain\nVctrl ctrl 0 PWL(0 {initial} 1 {final_gain})\nIbias a 0 0\n.end"),
        )
        .unwrap();
        let run = f.run(&args);
        assert_eq!(run.status.success(), final_gain == 1, "{run:?}");
        if final_gain == 0 {
            assert!(
                String::from_utf8_lossy(&run.stderr).contains("closed-loop idt"),
                "{run:?}"
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn empty_xdg_cache_home_uses_home_cache() {
    let f = Fixture::new();
    let compiler = f.0.join("openvaf-r");
    executable::write(&compiler, "#!/bin/sh\necho compiled > model.osdi\n").unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args(["pdk", "compile", "load.vams", "--openvaf-bin"])
        .arg(&compiler)
        .env_remove("ZAMS_CACHE_DIR")
        .env_remove("XEZIM_CACHE_DIR")
        .env("XDG_CACHE_HOME", "")
        .env("HOME", &f.0)
        .output()
        .unwrap();
    assert!(run.status.success(), "{run:?}");
    let path = PathBuf::from(String::from_utf8(run.stdout).unwrap().trim());
    assert!(path.is_file() && path.starts_with(f.0.join(".cache/zams/osdi")));
}

#[test]
fn kt5b_bridge_resolves_offline_with_its_checked_in_lockfile() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let run = Command::new(env!("CARGO"))
        .current_dir(root.join("tests_icarus_vpi/solver_bridge"))
        .args(["tree", "--offline", "--locked"])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(!root.join("crates/zams-vams/Cargo.lock").exists());
}

#[test]
fn manually_dispatched_silicon_steps_select_the_zams_bundle() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../.github/workflows/ci.yml");
    let ci = match fs::read_to_string(&path) {
        Ok(ci) => ci,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("Skipping workflow check ({} absent)", path.display());
            return;
        }
        Err(e) => panic!("Cannot read {}: {e}", path.display()),
    };
    let triggers: Vec<_> = ci
        .lines()
        .skip_while(|line| *line != "on:")
        .skip(1)
        .take_while(|line| line.is_empty() || line.starts_with(' '))
        .filter(|line| {
            line.starts_with("  ") && !line.starts_with("   ") && !line.trim().is_empty()
        })
        .map(str::trim)
        .collect();
    assert_eq!(triggers, ["workflow_dispatch:"]);
    assert!(ci.contains("permissions:\n  contents: read\n"));
    assert!(ci.contains("CARGO_INCREMENTAL: \"0\""));
    for input in ["run_ubuntu:", "run_windows:", "run_tier2:"] {
        let block = ci
            .split_once(input)
            .unwrap_or_else(|| panic!("missing workflow_dispatch input {input}"))
            .1;
        let block_head: String = block.lines().take(5).collect::<Vec<_>>().join("\n");
        assert!(block_head.contains("default: false"), "{input}");
    }
    for (job, timeout) in [
        ("tier1-rust-and-valgrind:", "timeout-minutes: 30"),
        ("tier1-windows:", "timeout-minutes: 60"),
        ("tier2-silicon-and-icarus:", "timeout-minutes: 45"),
    ] {
        let section = ci
            .split_once(job)
            .unwrap_or_else(|| panic!("missing job {job}"))
            .1;
        let head: String = section.lines().take(8).collect::<Vec<_>>().join("\n");
        assert!(head.contains(timeout), "{job} missing {timeout}");
    }
    for line in ci.lines() {
        if let Some((_, uses)) = line.split_once("uses: ") {
            let (action, sha) = uses
                .split_whitespace()
                .next()
                .unwrap()
                .split_once('@')
                .unwrap_or_else(|| panic!("unpinned action in ci.yml: {uses}"));
            assert_eq!(sha.len(), 40, "ci.yml {action}");
            assert!(
                sha.bytes().all(|c| c.is_ascii_hexdigit()),
                "ci.yml {action}"
            );
        }
    }
    assert!(ci.contains("crates/zams-osdi/pdk/**"));
    for suite in [
        "--test silicon_corpus",
        "--test k1_lti --test k12_core",
        "cd crates/zams-solve",
    ] {
        let step = ci
            .split("      - ")
            .find(|step| step.contains(suite))
            .unwrap();
        assert!(
            step.lines().any(
                |line| line.trim() == "ZAMS_OSDI_DIR: ${{ github.workspace }}/third_party/osdi"
            ),
            "{suite}"
        );
    }
}

#[test]
fn public_ci_and_release_workflows_are_hermetic_and_pinned() {
    let public_ci = include_str!("../../../.github/workflows/public-ci.yml");
    assert!(public_ci.contains("CARGO_INCREMENTAL: \"0\""));
    assert!(!public_ci.contains("pull_request_target"));
    assert!(public_ci.contains("--offline --locked"));
    assert!(
        public_ci.contains("-fuse-ld=lld"),
        "public-ci.yml must use lld linker"
    );
    let linux_test = public_ci.split_once("\n  test:\n").unwrap().1;
    let strategy = linux_test.split_once("\n    steps:\n").unwrap().0;
    assert!(
        strategy.lines().any(|line| {
            line.trim()
                == "leg: [solve-a, solve-b, solve-c, solve-d, cli-0, cli-1, cli-2, cli-3, cli-4, cli-5, cli-6]"
        }),
        "public-ci.yml must run all eleven Linux test legs"
    );
    assert!(
        public_ci.contains("Add-MpPreference -ExclusionPath"),
        "public-ci.yml must exclude Defender"
    );
    for binary in [
        "target/debug/zams",
        "target/release/zams",
        r#""$(cygpath -m "$unpack/zams.exe")""#,
    ] {
        assert!(public_ci.contains(&format!(
            r#"scripts/archive_smoke.py --zams {binary} --expected-sha "$GITHUB_SHA""#
        )));
    }
    let py_pos = public_ci
        .find("C:\\hostedtoolcache\\windows\\Python\\3.*\\x64")
        .expect("public-ci.yml must expose hostedtoolcache Python on Windows");
    let msys_pos = public_ci
        .find("Install MSYS2 Icarus Verilog")
        .expect("public-ci.yml must have MSYS2 Icarus step");
    assert!(
        py_pos < msys_pos,
        "hostedtoolcache Python PATH must be configured unconditionally before MSYS2 step"
    );
    for line in public_ci.lines() {
        if let Some((_, uses)) = line.split_once("uses: ") {
            let (action, sha) = uses
                .split_whitespace()
                .next()
                .unwrap()
                .split_once('@')
                .unwrap_or_else(|| panic!("unpinned action in public-ci.yml: {uses}"));
            assert!(matches!(action, "actions/checkout" | "actions/cache"));
            assert_eq!(sha.len(), 40, "public-ci.yml {action}");
            assert!(
                sha.bytes().all(|c| c.is_ascii_hexdigit()),
                "public-ci.yml {action}"
            );
        }
    }
    let release = include_str!("../../../.github/workflows/release.yml");
    assert!(release.contains("CARGO_INCREMENTAL: \"0\""));
    for forbidden in ["sccache", "RUSTC_WRAPPER", "actions/cache"] {
        assert!(!release.contains(forbidden), "{forbidden}");
    }
}

#[test]
fn release_tarballs_include_libloading_isc_notice() {
    let workflow = include_str!("../../../.github/workflows/release.yml");
    let archive = workflow
        .split_once("tar -czf")
        .unwrap()
        .1
        .split_once("tar -xzf")
        .unwrap()
        .0;
    assert!(archive
        .split_whitespace()
        .any(|s| s == "THIRD_PARTY_NOTICES.md"));
    let notices = include_str!("../../../THIRD_PARTY_NOTICES.md");
    let isc = notices
        .split_once("`libloading`")
        .unwrap()
        .1
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ");
    assert!(isc.contains("Copyright © 2015, Simonas Kazlauskas"));
    assert!(isc.contains("Permission to use, copy, modify, and/or distribute"));
    assert!(isc.contains("this permission notice appear in all copies."));
    assert!(isc.contains("THE SOFTWARE IS PROVIDED \"AS IS\""));
    assert!(isc.contains("USE OR PERFORMANCE OF THIS SOFTWARE."));
}

#[test]
fn release_workflow_verifies_both_linux_archives_before_publication() {
    let release = include_str!("../../../.github/workflows/release.yml");
    let (before_publish, publish) = release.split_once("\n  publish:\n").unwrap();
    let (before_verify, verify) = before_publish.split_once("\n  verify:\n").unwrap();
    let (build, smoke) = before_verify.split_once("\n  linux-smoke:\n").unwrap();
    let (producers, package) = build.split_once("\n  package-cosim-runners:\n").unwrap();
    let (build, promote) = producers.split_once("\n  promote-fetch:\n").unwrap();
    assert!(build.contains("on:\n  workflow_dispatch:\n"));
    assert!(!release.contains("\n  push:") && !release.contains("github.event_name == 'push'"));
    assert!(build.contains("-e RELEASE_REQUIRE_GIT_SHA=1"));
    assert!(build.contains("RELEASE_REQUIRE_GIT_SHA: \"1\""));
    assert!(build.contains("github.repository == 'ds54e/zams'"));
    assert!(!before_publish.contains("contents: write"));
    assert!(!before_publish.contains("gh release"));
    assert!(!before_publish.contains("secrets."));
    assert!(verify.starts_with(concat!(
        "    needs: [preflight, package-cosim-runners, linux-smoke]\n",
        "    if: >-\n",
        "      !cancelled() && needs.preflight.result == 'success' &&\n",
        "      needs.package-cosim-runners.result == 'success' && needs.linux-smoke.result == 'success'\n"
    )));
    let (download, archive_checks) = verify.split_once("      - &verify-archives\n").unwrap();
    assert!(
        download.contains("      - &download-archives\n        uses: actions/download-artifact@")
    );
    let (_, assets) = archive_checks.split_once("assets=(").unwrap();
    let (assets, _) = assets.split_once(')').unwrap();
    let assets: Vec<_> = assets.split_whitespace().collect();
    assert_eq!(assets.len(), 7);
    assert!(assets.contains(&r#""zams-$RELEASE_TAG-macos-aarch64.tar.gz""#));
    for (os, arch, runner) in [
        ("linux", "x86_64", "ubuntu-24.04"),
        ("linux", "aarch64", "ubuntu-24.04-arm"),
        ("windows", "x86_64", "windows-latest"),
    ] {
        let platform = build
            .split_once(&format!("os: {os}\n            arch: {arch}\n"))
            .unwrap()
            .1;
        let mut lines = platform.lines().map(str::trim);
        if os == "linux" {
            let pin = format!("manylinux_image: quay.io/pypa/manylinux_2_28_{arch}@sha256:");
            let digest = lines.next().unwrap().strip_prefix(&pin).unwrap();
            assert_eq!(digest.len(), 64);
            assert!(digest.bytes().all(|c| c.is_ascii_hexdigit()));
        }
        assert_eq!(lines.next().unwrap(), format!("runner: {runner}"));
        let ext = if os == "windows" { "zip" } else { "tar.gz" };
        assert!(package.contains(&format!("- {{os: {os}, arch: {arch}, runner: {runner}}}")));
        for package in ["zams", "zams-cosim-runners"] {
            let asset = format!(r#""{package}-$RELEASE_TAG-{os}-{arch}.{ext}""#);
            assert!(assets.contains(&asset.as_str()), "{asset}");
        }
    }
    let mut actions = Vec::new();
    for line in release.lines() {
        if let Some((_, uses)) = line.split_once("uses: ") {
            let (action, sha) = uses
                .split_whitespace()
                .next()
                .unwrap()
                .split_once('@')
                .unwrap();
            assert_eq!(sha.len(), 40, "{action}");
            assert!(sha.bytes().all(|c| c.is_ascii_hexdigit()), "{action}");
            actions.push(action);
        }
    }
    let mut expected = vec!["actions/checkout", "actions/checkout"];
    expected.extend(["actions/upload-artifact"; 4]);
    expected.push("actions/checkout");
    // Promotion mirrors seven archives, four digests, two OSDI fixtures and five runner inputs.
    expected.extend(["actions/upload-artifact"; 18]);
    expected.push("actions/checkout");
    expected.extend(["actions/download-artifact"; 3]);
    expected.push("actions/upload-artifact");
    expected.extend(["actions/download-artifact"; 2]);
    expected.push("actions/checkout");
    expected.extend(["actions/download-artifact"; 2]);
    expected.push("actions/checkout");
    assert_eq!(actions, expected);
    assert!(build.contains("needs: preflight"));
    // Builds overlap CI. Promotion, verification and signing still require
    // both complete workflows on the selected commit.
    let gate = include_str!("../../../scripts/verify_release_ci.py");
    assert!(gate.contains("workflows/{workflow}/runs?head_sha={sha}"));
    for workflow in ["public-ci.yml", "windows-full.yml"] {
        assert!(gate.contains(&format!(r#""{workflow}": {{"#)));
    }
    assert!(download.contains("      - *require-ci\n"));
    assert!(build.contains("package: [cli, cosim-celox, cosim-xezim]"));
    assert!(build
        .contains("exclude:\n          - package: cosim-xezim\n            platform: *windows"));
    assert!(build.contains("if: inputs.promote_dry_run_id == ''"));
    assert!(promote.starts_with(concat!(
        "    needs: preflight\n",
        "    if: github.event_name == 'workflow_dispatch' && inputs.promote_dry_run_id != ''\n"
    )));
    let (before_upload, _) = promote
        .split_once("uses: actions/upload-artifact@")
        .unwrap();
    let (before_promotion, _) = before_upload
        .split_once("run: python3 scripts/verify_release_promotion.py")
        .unwrap();
    let (_, gate_step) = before_promotion
        .split_once("      - &require-ci\n")
        .unwrap();
    assert!(gate_step.contains("run: python3 scripts/verify_release_ci.py"));
    for job in [package, smoke] {
        assert!(job.contains("needs: [preflight, build, promote-fetch]"));
    }
    assert!(package.contains(concat!(
        "if: &inputs-ready >-\n",
        "      !cancelled() && needs.preflight.result == 'success' &&\n",
        "      ((needs.build.result == 'success' && needs.promote-fetch.result == 'skipped' && inputs.promote_dry_run_id == '') ||\n",
        "       (needs.build.result == 'skipped' && needs.promote-fetch.result == 'success' && inputs.promote_dry_run_id != ''))\n"
    )));
    assert!(package.contains("name: intermediate-cosim-celox-"));
    assert!(!release.contains("cosim-veryl"));
    for arch in ["x86_64", "aarch64"] {
        assert!(promote.contains(&format!("name: intermediate-cosim-xezim-linux-{arch},")));
    }
    assert!(package.contains(concat!(
        "if: matrix.platform.os == 'linux'\n",
        "        with:\n",
        "          name: intermediate-cosim-xezim-linux-${{ matrix.platform.arch }}\n",
        "          path: intermediate/cosim-xezim\n"
    )));
    assert!(package.contains("name: release-cosim-runners-"));
    assert!(package.contains("ZAMS_COSIM_RUNNER_V4"));
    assert!(package.contains("unpacked/zams-xezim -V"));
    assert!(package.contains("unpacked/zams-xezim -s inverter inverter.sv"));
    assert!(package.contains("diff -r bundle unpacked"));
    assert!(download.contains("pattern: cross-os-digest-*"));
    assert!(download.contains("pattern: release-*"));
    assert!(!release.contains("RELEASE_COSIM_RUNNERS"));
    assert!(build.contains("build --release --locked"));
    assert!(build.contains("+crt-static"));
    assert!(build.contains("zams-bench --verify"));
    assert!(build.contains("zams-bench.exe --verify"));
    assert!(build.contains("zams-$tag-linux-$ARCH.tar.gz"));
    assert!(build.contains("zams-$tag-windows-$ARCH.zip"));
    let (_, unpacked) = build.split_once("ExtractToFile").unwrap();
    let (checks, _) = unpacked.split_once("sha256sum ").unwrap();
    assert!(
        checks.contains(r#"scripts/archive_smoke.py --zams "$bin" --expected-sha "$GITHUB_SHA""#)
    );
    assert!(checks.contains(r#"--digest-target "$TARGET_OS-$ARCH""#));
    assert!(!checks.contains("jq ") && !checks.contains("divider.csv"));
    assert!(checks.contains("ZAMS_BIN=") && checks.contains("./scripts/check_docs.sh"));
    assert!(smoke.contains("if: *inputs-ready"));
    for image in ["almalinux:8", "ubuntu:22.04", "debian:12", "almalinux:9"] {
        assert!(smoke.contains(image));
    }
    assert!(smoke.contains("./zams pdk inspect --osdi ./resistor.osdi"));
    for job in [build, promote, package, smoke, verify, publish] {
        assert!(job.contains("RELEASE_TAG: ${{ needs.preflight.outputs.release_tag }}"));
    }
    for marker in [
        "set -euo pipefail",
        "shopt -s dotglob nullglob",
        r#"test "${#files[@]}" -eq 14"#,
        r#"sha256sum "${assets[@]}" > SHA256SUMS"#,
        r#"cat "${assets[@]/%/.sha256}" | cmp - SHA256SUMS"#,
        "sha256sum --check --strict SHA256SUMS",
    ] {
        assert!(
            archive_checks.lines().any(|line| line.trim() == marker),
            "{marker}"
        );
    }
    assert!(publish.starts_with(concat!(
        "    if: >-\n",
        "      !cancelled() && needs.preflight.result == 'success' && needs.verify.result == 'success' &&\n",
        "      github.event_name == 'workflow_dispatch' && inputs.promote_dry_run_id != '' && inputs.promote_tag != ''\n"
    )));
    assert!(publish.contains("needs: [preflight, verify]"));
    assert!(publish.contains("permissions:\n      contents: write"));
    let (before_upload, upload) = publish
        .split_once(r#"gh release create "$RELEASE_TAG""#)
        .unwrap();
    let (before_signing, _) = before_upload.split_once("secrets.").unwrap();
    assert!(before_signing.contains(concat!(
        "      - *download-archives\n",
        "      - *verify-archives\n",
        "      - *require-ci\n"
    )));
    assert!(before_upload.trim_end().ends_with("check_promotion_refs"));
    assert!(upload.contains("--draft --verify-tag --notes-file .github/release-notes/v${VER}.md"));
    assert!(!upload.contains("--generate-notes"));
    let (_, downloaded) = upload
        .split_once(r#"gh release download "$RELEASE_TAG""#)
        .unwrap();
    let (verified, publish) = downloaded
        .split_once(r#"gh release edit "$RELEASE_TAG""#)
        .unwrap();
    assert!(verified.contains(r#"cmp dist/SHA256SUMS "$downloaded/SHA256SUMS""#));
    assert!(verified.contains("sha256sum --check --strict SHA256SUMS"));
    assert!(verified.trim_end().ends_with("check_promotion_refs"));
    assert!(publish.contains("--draft=false"));
}

#[test]
fn setup_zams_requires_a_release_and_verifies_before_extraction() {
    let action = include_str!("../../../.github/actions/setup-zams/action.yml");
    let (inputs, steps) = action.split_once("runs:\n  using: composite").unwrap();
    assert!(inputs.contains("version:") && inputs.contains("required: true"));
    assert!(steps.contains("TAG: ${{ inputs.version }}"));
    let (download, verified) = steps.split_once("sha256sum --check").unwrap();
    for marker in [
        "set -euo pipefail",
        "Linux-X64)",
        "Linux-ARM64)",
        "Windows-X64)",
        "zams-$TAG-linux-x86_64.tar.gz",
        "zams-$TAG-linux-aarch64.tar.gz",
        "zams-$TAG-windows-x86_64.zip",
        "https://github.com/ds54e/zams/releases/download/$TAG",
        "$url/SHA256SUMS",
        "$url/$asset",
    ] {
        assert!(download.contains(marker), "{marker}");
    }
    assert!(
        !download.contains("tar -")
            && !download.contains("ExtractToFile")
            && !download.contains("GITHUB_PATH")
    );
    let (_, installed) = verified.split_once("ExtractToFile").unwrap();
    let (before_path, _) = installed.split_once("$GITHUB_PATH").unwrap();
    assert!(before_path.contains("--version"));
    assert!(before_path.contains(r#"expected_ver="${expected_ver%%-*}""#));
}

#[cfg(unix)]
#[test]
fn release_checks_verify_the_selected_osdi_bundle() {
    let f = Fixture::new();
    let scripts = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../scripts");
    let cargo = f.0.join("cargo");
    executable::write(
        &cargo,
        r#"#!/bin/sh
set -eu
test -z "${ZAMS_OSDI_DIR+x}"
case "$1" in
  metadata) echo '{"packages":[],"workspace_members":[]}' ;;
  run) exec "$ZAMS_TEST_CLI" --version ;;
esac
"#,
    )
    .unwrap();
    let preferred = f.0.join("preferred");
    fs::create_dir(&preferred).unwrap();

    for script in ["setup_osdi_toolchain.sh", "check_release.sh"] {
        let mut cmd = Command::new("bash");
        cmd.arg(scripts.join(script));
        if script == "setup_osdi_toolchain.sh" {
            cmd.arg("--check-only");
        }
        let run = cmd
            .env("ZAMS_TEST_CLI", env!("CARGO_BIN_EXE_zams"))
            .env("ZAMS_OSDI_DIR", &preferred)
            .env(
                "PATH",
                std::env::join_paths(
                    std::iter::once(f.0.clone())
                        .chain(std::env::split_paths(&std::env::var_os("PATH").unwrap())),
                )
                .unwrap(),
            )
            .output()
            .unwrap();
        assert!(!run.status.success());
        assert!(
            String::from_utf8_lossy(&run.stderr)
                .contains(&format!("MISSING: {}/bin/openvaf-r", preferred.display())),
            "{script}: {run:?}"
        );
    }
}

#[test]
fn issue_1441_tral_refreshes_nonlinear_flow_columns() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "br",
        r#"`include "disciplines.vams"
module satl(a,b); inout a,b; electrical a,b;
  analog V(a,b) <+ ddt(1n*tanh(I(a,b)/1m));
endmodule
module vres(a,b); inout a,b; electrical a,b;
  analog V(a,b) <+ 1k*I(a,b)*(1+1e12*I(a,b)*I(a,b));
endmodule"#,
    ) {
        return;
    }
    for (model, drive, measurement, expected) in [
        (
            "satl",
            "V1 i 0 SIN(0 10 1meg)\nR1 i a 5k",
            "MAX",
            4e-3 * std::f64::consts::PI,
        ),
        ("vres", "I1 0 a SIN(0 1u 1meg)", "RMS", 1.25e-3),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "flow\n{drive}\nN1 a 0 mm\n.model mm {model}
.tran 5n 3u
.meas tran value {measurement} v(a) FROM=1u TO=3u
.end\n"
            ),
        )
        .unwrap();
        let args = ["sim", "bench.sp", "--osdi", "br.osdi"];
        let (_, result) = f.repeatable(&args);
        let (_, exact) = f.repeatable(&[&args[..], &["--tral", "off"]].concat());
        assert_eq!(result, exact, "{model}");
        // Peak d(flux)/dt at zero current and RMS of 1 mV * (sin + sin^3).
        let value: f64 = log_field(&result, "value = ").parse().unwrap();
        assert!((value / expected - 1.).abs() < 1e-3, "{model} {value}");
    }
}

#[test]
fn issue_1432_saved_osdi_current_uses_the_analysis_of_each_row() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "load",
        r#"`include "disciplines.vams"
module load(p,n); inout p,n; electrical p,n;
  (* desc="own current" *) real cur;
  analog begin
    cur = V(p,n)*(analysis("tran") ? 2m : 1m);
    I(p,n) <+ cur;
  end
endmodule"#,
    ) {
        return;
    }
    for start in ["", " uic"] {
        fs::write(
            f.0.join("bench.sp"),
            format!("load\nV1 a 0 1\nN1 a 0 mm\n.model mm load\n.save i(v1) @n1[cur]\n.tran 50n 100n{start}\n.end\n"),
        )
        .unwrap();
        f.success(&["bench.sp", "--osdi", "load.osdi", "-o", "out.csv"]);
        let csv = fs::read_to_string(f.0.join("out.csv")).unwrap();
        assert_eq!(csv.lines().count(), 4, "{csv}");
        for (i, row) in csv.lines().skip(1).enumerate() {
            let mut fields = row.split(',').skip(1).map(|v| v.parse::<f64>().unwrap());
            let expected = if i == 0 && start.is_empty() {
                1e-3
            } else {
                2e-3
            };
            assert_eq!(fields.next(), Some(-expected), "{csv}");
            assert_eq!(fields.next(), Some(expected), "{csv}");
        }
        if !start.is_empty() {
            continue;
        }
        for cmd in ["op", "dc"] {
            let dc = f.success(&[cmd, "bench.sp", "--osdi", "load.osdi"]);
            assert!(dc.lines().last().unwrap().ends_with("-0.001,0.001"), "{dc}");
        }
    }
}

#[test]
fn issue_1423_noise_matrix_and_sources_use_the_same_analysis() {
    let f = Fixture::new();
    if !f.compile_osdi(
        "an",
        r#"`include "disciplines.vams"
module an(p,n); inout p,n; electrical p,n;
  parameter integer w=0;
  real g;
  analog begin
    g = (w==1 || (w==2 && analysis("noise"))) ? 2m : 1m;
    I(p,n) <+ g*V(p,n);
    I(p,n) <+ white_noise(4*1.380649e-23*300*g, "g");
  end
endmodule"#,
    ) {
        return;
    }
    let run = |w, args: &[&str]| {
        fs::write(
            f.0.join("bench.sp"),
            format!("noise\nV1 in 0 DC 1 AC 1\nR1 in a 1k noisy=0\nN1 a 0 mo\n.model mo an w={w}\n.noise v(a) V1 lin 1 1k 1k\n.ac lin 1 1k 1k\n.end\n"),
        )
        .unwrap();
        f.success(&[args, &["--netlist", "bench.sp", "--osdi", "an.osdi"]].concat())
    };
    for args in [&["noise"][..], &["noise", "--top-k", "1"]] {
        let csv = run(2, args);
        assert_eq!(csv, run(1, args));
        let psd: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        let expected = 4. * 1.380649e-23 * 300. * 2e-3 / (3e-3 * 3e-3);
        assert!((psd / expected - 1.).abs() < 1e-8, "{csv}");
    }
    let ac = &["ac", "--probe", "v(a)"];
    assert_eq!(run(2, ac), run(0, ac));
}

#[test]
fn typed_noise_ranks_combined_source_power_before_cutoff() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        r#"module load(inout electrical b);
           analog I(b) <+ V(b) + white_noise(6e-18, "thermal")
                         + white_noise(8e-18, "shot") + white_noise(5e-18, "thermal");
           endmodule"#,
    )
    .unwrap();
    fs::write(
        f.0.join("bench.sp"),
        "noise\nVin a 0 ac 1\nGm b 0 a 0 1\n.noise V(b) Vin lin 1 1k 1k",
    )
    .unwrap();
    for k in ["1", "3"] {
        let csv = f.success(&[
            "noise",
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--top-k",
            k,
        ]);
        let rows: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|l| l.split(',').collect::<Vec<_>>())
            .collect();
        assert_eq!(rows.len(), if k == "1" { 1 } else { 2 }, "{csv}");
        assert_eq!(&rows[0][3..5], ["1", "\"thermal\""]);
        assert!((rows[0][5].parse::<f64>().unwrap() / 11e-18 - 1.).abs() < 1e-10);
        assert!((rows[0][1].parse::<f64>().unwrap() / 19e-18 - 1.).abs() < 1e-10);
        if k == "3" {
            assert_eq!(&rows[1][3..5], ["2", "\"shot\""]);
        }
    }
}

#[test]
fn typed_resistor_matches_native_noise_spectra_and_two_port_noise_figure() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        r#"module load(inout electrical a,b);
           parameter real r=50;
           analog I(a,b) <+ V(a,b)/r + white_noise(4*1.380649e-23*$temperature/r, "thermal");
           endmodule"#,
    )
    .unwrap();
    for (cmd, circuit) in [
        (
            "noise",
            "Vin a 0 dc 1 ac 1\nGload b 0 b 0 .02\n.noise V(b) Vin lin 3 1k 3k",
        ),
        ("sp", "P1 a 0 z0=50\nP2 b 0 z0=50\n.sp lin 3 1k 3k 1"),
    ] {
        let args = [cmd, "--netlist", "bench.sp"];
        for celsius in [0., 80.] {
            let deck = format!("thermal resistor\n{circuit}\n.temp {celsius}\n");
            fs::write(f.0.join("bench.sp"), format!("{deck}Rtest a b 50\n.end")).unwrap();
            let reference = f.success(&args);
            fs::write(f.0.join("bench.sp"), format!("{deck}.end")).unwrap();
            let actual =
                f.success(&[&args[..], &["--typed-vams", "load.vams", "--top", "load"]].concat());
            if cmd == "noise" {
                let ranked = f
                    .success(&[&args[..], &["--typed-vams", "load.vams", "--top-k", "1"]].concat());
                assert!(
                    ranked
                        .lines()
                        .skip(1)
                        .all(|row| row.contains("\"thermal\"")),
                    "{ranked}"
                );
            }
            let rows = |s: &str| -> Vec<Vec<f64>> {
                s.lines()
                    .skip(1)
                    .map(|line| line.split(',').map(|v| v.parse().unwrap()).collect())
                    .collect()
            };
            let expected = rows(&reference);
            let actual = rows(&actual);
            assert_eq!(actual.len(), 3);
            assert_eq!(actual.len(), expected.len());
            for (actual, expected) in actual.iter().zip(expected) {
                assert!(expected[if cmd == "noise" { 1 } else { 9 }] > 0.);
                let count = if cmd == "noise" { 3 } else { 14 };
                for (&a, e) in actual[..count].iter().zip(&expected[..count]) {
                    assert!(
                        (a - e).abs() <= 1e-9 * e.abs().max(1e-30),
                        "{cmd}: {a} vs {e}"
                    );
                }
            }
        }
    }
}

#[test]
fn typed_diode_converges_from_five_volts_and_noise_leaves_transient_bit_identical() {
    let f = Fixture::new();
    let deck = "diode\nVd in 0 5\nRseries in out 1000\n.dc Vd 0 5 1\n.tran 1n 3n\n.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = [
        "--netlist",
        "bench.sp",
        "--typed-vams",
        "load.vams",
        "--probe",
        "v(out)",
    ];
    let model = "module load(inout electrical out); analog I(out) <+ 1e-12*(limexp(V(out)/$vt)-1)";
    fs::write(f.0.join("load.vams"), format!("{model}; endmodule")).unwrap();
    let run = |cmd| f.success(&[&[cmd][..], &args].concat());
    let tran = run("sim");
    let dc = run("dc");
    let last = dc
        .lines()
        .last()
        .unwrap()
        .split(',')
        .next_back()
        .unwrap()
        .parse::<f64>()
        .unwrap();
    let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    assert!(
        (last - vt * ((5. - last) / 1e-9 + 1.).ln()).abs() < 1e-9,
        "{last}"
    );
    // This PSD is undefined at the visited biases. Only a noise analysis may evaluate it.
    fs::write(
        f.0.join("load.vams"),
        format!("{model} + white_noise(ln(-1)); endmodule"),
    )
    .unwrap();
    assert_eq!(dc, run("dc"));
    assert_eq!(tran, run("sim"));
}

#[test]
fn issue_1285_periodic_noise_matches_spice_for_current_controlled_sources() {
    let f = Fixture::new();
    for (r1, sense, spice, spectre, ohms) in [
        (
            "1k",
            "0",
            "F1 o 0 vs 1000",
            "amp (o 0) cccs probe=vs gain=1000",
            1001.,
        ),
        (
            "1k",
            "0",
            "H1 o 0 vs 1000",
            "amp (o 0) ccvs probe=vs rm=1000",
            1000.,
        ),
        // With Vs feeding o directly, the CCCS cancels or doubles its current.
        // For two 1-ohm resistors the doubled path gives (2² + 1)/(2 + 1)².
        (
            "1",
            "o",
            "F1 o 0 vs 1",
            "amp (o 0) cccs probe=vs gain=1",
            1.,
        ),
        (
            "1",
            "o",
            "F1 0 o vs 1",
            "amp (0 o) cccs probe=vs gain=1",
            5. / 9.,
        ),
        // The CCVS sets v(o) = ±2 I(Vs), so R1's noise gain is ±2/(1 ± 2).
        (
            "1",
            "o",
            "H1 o 0 vs 2",
            "amp (o 0) ccvs probe=vs rm=2",
            4. / 9.,
        ),
        ("1", "o", "H1 0 o vs 2", "amp (0 o) ccvs probe=vs rm=2", 4.),
    ] {
        let sp = format!(
            "Current control
Vin a 0 sin(0 0.1 1meg)
R1 a s {r1}
Vs s {sense} 0
{spice}
R2 o 0 1
C2 o 0 1p
.tran 10n 2u
.end"
        );
        let scs = format!(
            "simulator lang=spectre
vin (a 0) vsource type=sine ampl=0.1 freq=1M
r1 (a s) resistor r={r1}
vs (s {sense}) vsource dc=0
{spectre}
r2 (o 0) resistor r=1
c2 (o 0) capacitor c=1p
t1 tran stop=2u step=10n"
        );
        let mixed = format!("simulator lang=spice\n{spice}\nsimulator lang=spectre");
        fs::write(f.0.join("bench.sp"), sp).unwrap();
        fs::write(f.0.join("bench.scs"), &scs).unwrap();
        fs::write(f.0.join("mixed.scs"), scs.replace(spectre, &mixed)).unwrap();
        for args in [
            &["pss", "--period", "1u"][..],
            &["hb", "--fund", "1meg", "--harmonics", "3"],
        ] {
            let run = |path| {
                let input = ["--netlist", path, "--probe", "v(o)"];
                let noise = ["--pnoise", "--frequency", "10k,20k", "--json"];
                f.repeatable(&[args, &input, &noise].concat()).0
            };
            let reference = run("bench.sp");
            for path in ["bench.scs", "mixed.scs"] {
                assert_eq!(run(path), reference, "{spice} {path} {args:?}");
            }
            let thermal = 4. * 1.380649e-23 * 300.15 * ohms;
            let reference_doc = json::parse(&reference);
            let report = &reference_doc["runs"].array()[0]["table"];
            assert_eq!(report["rows"].array().len(), 2);
            for row in report["rows"].array() {
                assert!((row.at(1) / thermal - 1.).abs() < 1e-12, "{reference}");
            }
        }
    }
}

#[test]
fn periodic_noise_uses_the_typed_branch_on_the_recorded_orbit() {
    let f = Fixture::new();
    let tank = include_str!("analysis/forced_tank.sp");
    fs::write(f.0.join("bench.sp"), tank).unwrap();
    let args = [
        "pnoise",
        "--netlist",
        "bench.sp",
        "--period",
        "1",
        "--probe",
        "v(out)",
        "--frequency",
        "0.47",
    ];
    let reference = f.success(&args);
    fs::write(f.0.join("bench.sp"), tank.replace("R1 in r 0.01", "")).unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical in,r);
        analog I(in,r) <+ V(in,r)/0.01 + white_noise(4*1.380649e-23*$temperature/0.01); endmodule",
    )
    .unwrap();
    let actual = f.success(&[&args[..], &["--typed-vams", "load.vams"]].concat());
    let power = |out: &str| {
        out.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    assert!(power(&reference) > 0.);
    assert!((power(&actual) / power(&reference) - 1.).abs() < 1e-8);
}

#[test]
fn typed_flicker_matches_power_law_in_noise_and_sp_over_four_decades() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        r#"module load(inout electrical b,ctrl);
        analog I(b) <+ V(b)/50 - flicker_noise(1e-16*V(ctrl), V(ctrl)-0.5, "excess")
                               + white_noise(1e-24, "floor");
        endmodule"#,
    )
    .unwrap();
    for (cmd, cards) in [
        ("noise", "Vin a 0 dc 0 ac 1\n.noise V(b) Vin dec 2 1 10k"),
        ("sp", "P1 a 0 z0=50\nP2 b 0 z0=50\n.sp dec 2 1 10k 1"),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!("flicker transfer\nVctrl ctrl 0 2\nGm b 0 a 0 .02\n{cards}\n.end"),
        )
        .unwrap();
        let args = [cmd, "--netlist", "bench.sp", "--typed-vams", "load.vams"];
        let csv = f.success(&args);
        let points: Vec<Vec<f64>> = csv
            .lines()
            .skip(1)
            .map(|row| row.split(',').map(|v| v.parse().unwrap()).collect())
            .collect();
        assert_eq!(points.len(), 9);
        assert_eq!(points[0][0], 1.);
        assert!((points[8][0] / 1e4 - 1.).abs() < 1e-12);
        for point in points {
            let expected = 2e-16 / point[0].powf(1.5) + 1e-24;
            // In .noise the output sees 50 ohms. In .sp the matched load
            // halves that impedance, and the forward power gain is unity.
            let density = if cmd == "noise" {
                point[1] / 50_f64.powi(2)
            } else {
                (10_f64.powf(point[9] / 10.) - 1.) * 1.380649e-23 * 290. * 50. / 25_f64.powi(2)
            };
            assert!(
                (density / expected - 1.).abs() <= 1e-6,
                "{cmd} {} Hz: {density:e} vs {expected:e}",
                point[0]
            );
        }
        if cmd == "noise" {
            let ranked = f.success(&[&args[..], &["--top-k", "2"]].concat());
            assert_eq!(ranked.matches("\"excess\"").count(), 9);
            assert_eq!(ranked.matches("\"floor\"").count(), 9);
        }
    }
}

#[test]
fn periodic_noise_rejects_active_typed_flicker() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical tank); analog I(tank) <+ flicker_noise(1e-18, 1); endmodule",
    )
    .unwrap();
    for (deck, mode) in [
        (
            "forced\nR1 tank 0 50\n.tran 1n 32n\n.end",
            ["--period", "32n"].as_slice(),
        ),
        (
            include_str!("analysis/leeson_rlc.sp"),
            &["--autonomous", "--top-k", "0"],
        ),
    ] {
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let args = [
            "pnoise",
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(tank)",
            "--frequency",
            "1meg",
        ];
        let run = f.run(&[&args[..], mode].concat());
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&run.stderr).contains("flicker"),
            "{run:?}"
        );
    }
}

#[test]
fn ihp_pnpmpa_noise_reaches_forced_and_autonomous_cli() {
    let f = Fixture::new();
    let model = include_str!("../../zams-solve/tests/support/pnpmpa.lib");
    let biased =
        format!("{model}\nXq c b 0 pnpMPA\nVdd dd 0 -1.5\nRload dd c 1.2k\nVb b 0 -.86 ac 1");
    fs::write(
        f.0.join("bench.sp"),
        format!("biased PNP\n{biased}\n.noise V(c) Vb lin 1 1 1\n.tran 1n 32n\n.end"),
    )
    .unwrap();
    let psd = |csv: String| {
        csv.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let stationary = psd(f.success(&["noise", "--netlist", "bench.sp"]));
    let forced = psd(f.success(&[
        "pnoise",
        "--netlist",
        "bench.sp",
        "--period",
        "32n",
        "--probe",
        "v(c)",
        "--frequency",
        "0",
        "--method",
        "be",
    ]));
    assert!((forced / stationary - 1.).abs() <= 1e-6);

    // Couple the biased collector's fluctuations into the oscillator.
    let tank = include_str!("analysis/leeson_rlc.sp");
    fs::write(
        f.0.join("bench.sp"),
        tank.replace(".end", &format!("{biased}\nGcouple tank 0 c 0 100u\n.end")),
    )
    .unwrap();
    let csv = f.success(&[
        "pnoise",
        "--autonomous",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(tank)",
        "--frequency",
        "1meg",
        "--top-k",
        "6",
    ]);
    let pnp: Vec<_> = csv
        .lines()
        .find(|row| row.contains("\"xq.qpnpmpa\""))
        .unwrap()
        .split(',')
        .collect();
    assert!(pnp[7].parse::<f64>().unwrap() > 0.);
    assert_eq!(pnp[8].parse::<f64>().unwrap(), 1.);
}

#[test]
fn typed_delay_checkpoint_ignores_source_locations_and_detects_law_changes() {
    let f = Fixture::new();
    let deck = "Delay checkpoint\nVin in 0 PWL(0 0 0.3n 1 1n -1)\nRload out 0 1\n.tran 10p 2n";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    for td in ["0", "37p"] {
        let model = format!("module m(inout electrical in,out); analog I(out) <+ -2*absdelay(V(in),{td}); endmodule");
        let run = |extra: &[&str]| {
            f.run(
                &[
                    &[
                        "sim",
                        "--netlist",
                        "bench.sp",
                        "--typed-vams",
                        "load.vams",
                        "--probe",
                        "v(out)",
                        "--profile",
                    ][..],
                    extra,
                ]
                .concat(),
            )
        };
        fs::write(f.0.join("load.vams"), &model).unwrap();
        let saved = run(&["--save-state", "state", "--save-at", "3.7e-10s"]);
        let log = String::from_utf8_lossy(&saved.stderr);
        assert!(saved.status.success(), "{log}");
        let saved_at: f64 = log_field(&log, "saved analog checkpoint at ")
            .parse()
            .unwrap();
        let trace = String::from_utf8(saved.stdout).unwrap();
        let expected: Vec<_> = trace
            .lines()
            .skip(1)
            .filter(|s| s.split_once(',').unwrap().0.parse::<f64>().unwrap() > saved_at)
            .collect();
        assert!(expected.len() > 2);
        fs::write(
            f.0.join("load.vams"),
            model.replace("analog", "\n  // source moved\nanalog\n  "),
        )
        .unwrap();
        let resumed = run(&["--restart", "state"]);
        let resumed_log = String::from_utf8_lossy(&resumed.stderr);
        assert!(resumed.status.success(), "{resumed_log}");
        assert!(String::from_utf8(resumed.stdout)
            .unwrap()
            .lines()
            .skip(1)
            .eq(expected));
        assert_eq!(
            log_field(&log, "trajectory_hash="),
            log_field(&resumed_log, "trajectory_hash=")
        );
        fs::write(f.0.join("load.vams"), model.replace("-2*", "-3*")).unwrap();
        let changed = run(&["--restart", "state"]);
        assert!(!changed.status.success() && changed.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&changed.stderr)
                .contains("checkpoint circuit or configuration mismatch"),
            "{changed:?}"
        );
    }
}

#[test]
fn eg_td_keeps_value_and_trailing_options_and_reports_effective_tral() {
    let f = Fixture::new();
    let deck = "Controlled sources
Vin in 0 PWL(0 0 1n 1)
Rload g 0 1
Ebad out 0 VALUE = {3} TD=1n
Etab tab 0 TABLE {v(in)} = (0,0) (1,2) TD=37p interp=pchip
Gtab 0 g TABLE {v(in)} = (0,0) (1,2) TD=37p m=2
Glin 0 g in 0 1 TD={30p + 7p} m=2
.tran 100p 2n";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = [
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(out),v(tab),v(g)",
        "--tral",
        "on",
        "--verbose",
    ];
    let result = f.run(&args);
    assert!(result.status.success(), "{result:?}");
    let src = String::from_utf8(result.stdout).unwrap();
    // At 0.5 ns the delayed ramp is 0.463 V. The two-knot PCHIP
    // has zero endpoint slopes; the G table is linear in the interior.
    let row: Vec<f64> = src
        .lines()
        .nth(5)
        .unwrap()
        .split(',')
        .map(|n| n.parse().unwrap())
        .collect();
    assert_eq!(row[0], 5e-10);
    assert_eq!(row[1], 3.);
    let x = 0.463;
    assert!(
        (row[2] - 2. * x * x * (3. - 2. * x)).abs() < 1e-5,
        "{row:?}"
    );
    assert!((row[3] - 6. * x).abs() < 1e-12, "{row:?}");
    let final_row: Vec<f64> = src
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|n| n.parse().unwrap())
        .collect();
    assert_eq!(final_row[2], 2.);
    assert!(String::from_utf8_lossy(&result.stderr).contains("tral_enabled=false"));
    assert!(f
        .success(&[&args[..], &["--json"]].concat())
        .contains("\"tral_enabled\":false"));
}

#[test]
fn verify_ngspice_rejects_eg_td_at_the_card() {
    let f = Fixture::new();
    for card in [
        "E1 out 0 in 0 3 TD=1n",
        "G1 out 0 in 0 3 td = 1n",
        "E1 out 0 VALUE = {3} TD=1n",
        "G1 out 0 POLY(1) (in,0) 0 1 TD=1n",
        "E1 out 0 TABLE {v(in)} = (0,0) (1,2) TD=37p interp=pchip",
        "G1 out 0 in 0 3 TD=0",
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!("Reference\nVin in 0 1\n{card}\nRload out 0 1\n.tran 100p 2n"),
        )
        .unwrap();
        let run = f.run(&[
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(out)",
            "--verify-ngspice",
        ]);
        assert!(
            !run.status.success() && run.stdout.is_empty(),
            "{card}: {run:?}"
        );
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            err.contains("bench.sp:3") && err.contains("ngspice-47 does not support E/G TD="),
            "{err}"
        );
    }
}

#[test]
fn laplace_butterworth_step_and_portable_restart() {
    use std::f64::consts::PI;
    use zams_solve::Complex64 as Z;
    let f = Fixture::new();
    let deck = "5th order Butterworth, cutoff 1 Mrad/s
Vin in 0 PWL(0 0 1p 1)
Ef out 0 LAPLACE in 0 1 / 1,3.23606797749979e-6,5.23606797749979e-12,
+ 5.23606797749979e-18,3.23606797749979e-24,1e-30
.tran 20n 12u 0 2n";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(out)"];
    let simulate = |flags: &[&str]| f.success(&[&args[..], flags].concat());
    let save = |workers| {
        simulate(&[
            "--threads",
            workers,
            "--save-at",
            "2.43e-6s",
            "--save-state",
            "state",
        ])
    };
    let serial = save("1");
    let resume = |workers| simulate(&["--threads", workers, "--restart", "state"]);
    let resumed = resume("1");
    assert!(fs::read(f.0.join("state"))
        .unwrap()
        .starts_with(b"ZAMSCKP\0"));
    assert_eq!(serial, save("20"));
    assert_eq!(resumed, resume("20"));
    let rest: Vec<_> = resumed.lines().skip(1).collect();
    assert!(rest.len() > 400 && serial.lines().collect::<Vec<_>>().ends_with(&rest));
    // Residues of 1/(s*D(s)) at the distinct unit Butterworth poles.
    let poles: Vec<_> = (0..5)
        .map(|k| {
            let theta = PI * f64::from(2 * k + 6) / 10.;
            Z::new(theta.cos(), theta.sin())
        })
        .collect();
    let mut worst = 0f64;
    for row in serial.lines().skip(1) {
        let (t, v) = row.split_once(',').unwrap();
        let time = t.parse::<f64>().unwrap() * 1e6;
        let mut expected = 1.;
        for &p in &poles {
            let denominator = poles
                .iter()
                .filter(|&&q| q != p)
                .fold(p, |r, &q| r * (p - q));
            let (sin, cos) = (p.im * time).sin_cos();
            expected += (Z::new(cos, sin) * (p.re * time).exp() / denominator).re;
        }
        worst = worst.max((v.parse::<f64>().unwrap() - expected).abs());
    }
    eprintln!("maximum Butterworth step error {worst:e}");
    assert!(worst < 1e-5, "max step error {worst:e}");
    fs::write(f.0.join("bench.sp"), deck.replace("1e-30", "1.1e-30")).unwrap();
    let changed = f.run(&[&args[..], &["--restart", "state", "--threads", "20"]].concat());
    assert!(
        !changed.status.success() && String::from_utf8_lossy(&changed.stderr).contains("mismatch")
    );
}

#[test]
fn laplace_origin_pole_in_unity_feedback_matches_closed_loop_ac() {
    let f = Fixture::new();
    let deck = "unity feedback\nV1 in 0 DC 1 AC 1\nEf out 0 LAPLACE in out 2 / 0,3,0.5\n.ac dec 4 0.01 100";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let csv = f.success(&["ac", "--netlist", "bench.sp", "--probe", "v(out)"]);
    assert_eq!(csv.lines().count(), 18);
    for row in csv.lines().skip(1) {
        use zams_solve::Complex64 as Z;
        let v: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
        let w = std::f64::consts::TAU * v[0];
        let expected = Z::new(2., 0.) / Z::new(2. - 0.5 * w * w, 3. * w);
        assert!((Z::new(v[1], v[2]) - expected).abs() < 1e-9, "{row}");
    }
}

#[test]
fn laplace_rejects_bad_laws_at_the_card_and_preserves_uic_diagnostic() {
    let f = Fixture::new();
    let deck = "invalid filter\nVd in 0 2\nEf y 0 LAPLACE in 0 LAW\n.tran 1n 3n";
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(y)"];
    for law in [
        "1 / 0,0,1",
        "0,1 / 0,1",
        "1 / 0,1,-1",
        "0 / 1,-1",
        "1 / 1,0,1",
        "1 / 1,1,1,1",
        "1,1 / 1",
        "1 / 1,2,0",
        "1 / 1,9,36,84,126,126,84,36,9,1",
        "1 /",
        "1 / 1 / 1",
    ] {
        fs::write(f.0.join("bench.sp"), deck.replace("LAW", law)).unwrap();
        let run = f.run(&args);
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success()
                && run.stdout.is_empty()
                && log.contains("bench.sp:3:")
                && log.contains("LAPLACE"),
            "{law}: {log}"
        );
    }
    let uic = |source| {
        fs::write(
            f.0.join("bench.sp"),
            format!("uic\nV1 in 0 2\nE1 y 0 {source}\n.tran 1n 3n uic"),
        )
        .unwrap();
        f.run(&args)
    };
    let baseline = uic("in 0 1");
    let filtered = uic("LAPLACE in 0 2 / 2");
    assert_eq!(baseline.status, filtered.status);
    assert_eq!(baseline.stdout, filtered.stdout);
    if !baseline.status.success() {
        assert_eq!(baseline.stderr, filtered.stderr);
    }
}

#[path = "../../zams-solve/tests/support/json.rs"]
#[allow(dead_code)]
mod json;

#[test]
fn issue_395_deriv_at_pulse_corner_uses_incoming_ramp() {
    let f = Fixture::new();
    for source in [
        "PULSE(0 1 15n 1n 1n 5n 20n)",
        "PWL(0 0 15n 0 16n 1 21n 1 22n 0)",
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "Ramp to plateau
V1 a 0 {source}
R1 a 0 1k
.tran 1n 20n 0 0.1n
.meas tran by_time DERIV v(a) AT=16n
.meas tran by_level DERIV v(a) WHEN v(a)=1 RISE=1
.end"
            ),
        )
        .unwrap();
        let report = f.success(&["sim", "--netlist", "bench.sp", "--json"]);
        let parsed = json::parse(&report);
        let values = &parsed["runs"].array()[0]["measurements"];
        let slope = values["by_time"].number();
        assert!((slope / 1e9 - 1.).abs() < 1e-10, "{source}: {report}");
        assert_eq!(slope, values["by_level"].number());
    }
}

#[test]
fn issue_395_deriv_at_ac_lin_uses_incoming_segment_at_30khz() {
    let f = Fixture::new();
    for grid in ["101 1k 101k", "3 29k 31k"] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "Series RLC near resonance
Vin in 0 AC 1
L1 in x 1m
C1 x out 28n
R1 out 0 1
.ac lin {grid}
.meas ac slope DERIV vm(out) AT=30k
.end"
            ),
        )
        .unwrap();
        let run = f.run(&["ac", "--netlist", "bench.sp", "--probe", "v(out)"]);
        let log = String::from_utf8(run.stderr).unwrap();
        assert!(run.status.success(), "{log}");
        let slope: f64 = log_field(&log, "slope = ").parse().unwrap();
        assert!((slope - 6.4381944967e-4).abs() < 1e-12, "{grid}: {log}");
    }
}

#[test]
fn issue_443_fft_8192_point_grid_rejects_folding_of_100khz_switching_ripple() {
    let f = Fixture::new();
    // The 82nd switching harmonic is bin 8200. On an 8192-point grid it
    // nearly cancels the independent 100 uV cosine at bin 8.
    fs::write(
        f.0.join("bench.sp"),
        "Switching ripple
Vin in 0 sin(0 10m 1k)
Vh mid in sin(0 100u 8k 0 0 90)
Vclk out mid pulse(0 1 0 1u 1u 3u 10u)
R1 out 0 10k
.tran 10n 1m 0 10n
.four 1k v(out)
.end",
    )
    .unwrap();
    let report = f.success(&["fft", "--netlist", "bench.sp", "--json"]);
    let parsed = json::parse(&report);
    let rows = parsed["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows.len(), 10);
    assert!((rows[1].at(4) - 0.01).abs() < 1e-9, "{report}");
    assert!(rows[4].at(4) < 1e-10, "{report}");
    assert_eq!(rows[8].at(3), 8000.);
    assert!((rows[8].at(4) - 100e-6).abs() < 1e-10, "{report}");
    assert!(rows[8].at(5).abs() < 1e-4, "{report}");
    assert!((rows[8].at(6) - 1.).abs() < 1e-6, "{report}");
}

#[test]
fn pvt_sim_forwards_noise_flicker_without_an_operand() {
    let f = Fixture::new();
    fs::write(
        f.0.join("corner.sp"),
        "corner\nV1 x 0 1\nR1 x 0 1k\n.tran 1n 4n",
    )
    .unwrap();
    let options = ["--noise-flicker", "--noise-fmax", "1g", "--probe", "v(x)"];
    let direct = f.success(&[&["sim", "--netlist", "corner.sp"][..], &options].concat());
    let sweep = f.success(&[&["study", "sim", "--corner", "TT=corner.sp"][..], &options].concat());
    assert_eq!(sweep, format!("[TT]\n{direct}"));
    let missing_fmax = f.run(&[
        "study",
        "sim",
        "--corner",
        "TT=corner.sp",
        "--probe",
        "v(x)",
        "--noise-flicker",
    ]);
    assert!(!missing_fmax.status.success());
    assert!(String::from_utf8_lossy(&missing_fmax.stderr).contains("require a noise fmax"));
}

#[test]
fn pvt_sim_checks_outputs_with_only_the_transient_sweep_selected() {
    let f = Fixture::new();
    fs::write(
        f.0.join("corner.scs"),
        "simulator lang=spectre
parameters bias=1
drive (out 0) vsource dc=bias
scan sweep param=bias values=[1 2] {
 op1 dc
}
timing sweep param=bias values=[3 4] {
 t tran stop=10n step=1n
}",
    )
    .unwrap();
    let report = f.success(&[
        "sim",
        "--netlist",
        "corner.scs",
        "--probe",
        "v(out)",
        "--json",
    ]);
    f.success(&[
        "study",
        "sim",
        "--corner",
        "TT=corner.scs",
        "--corner",
        "SS=corner.scs",
        "--probe",
        "v(out)",
        "--wave-out",
        "{corner}.zwf",
    ]);
    assert_eq!(json::parse(&report)["runs"].array().len(), 2);
    assert_eq!(
        fs::read(f.0.join("TT.zwf")).unwrap(),
        fs::read(f.0.join("SS.zwf")).unwrap()
    );
}

#[test]
fn pvt_sim_protects_other_corners_checkpoints_for_both_restart_flags() {
    let f = Fixture::new();
    fs::write(
        f.0.join("corner.sp"),
        "Checkpoint\nV1 out 0 1\n.tran 1n 5n\n.end",
    )
    .unwrap();
    f.success(&[
        "sim",
        "--netlist",
        "corner.sp",
        "--probe",
        "v(out)",
        "--save-at",
        "2n",
        "--save-state",
        "aa.chk",
    ]);
    let original = fs::read(f.0.join("aa.chk")).unwrap();
    fs::write(f.0.join("ba.chk"), &original).unwrap();
    let run = f.run(&[
        "study",
        "sim",
        "--jobs",
        "1",
        "--corner",
        "a=corner.sp",
        "--corner",
        "b=corner.sp",
        "--probe",
        "v(out)",
        "--restart",
        "{corner}a.chk",
        "--save-state",
        "b{corner}.chk",
    ]);
    assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("PVT output would overwrite input"),
        "{run:?}"
    );
    assert_eq!(fs::read(f.0.join("ba.chk")).unwrap(), original);
    assert!(!f.0.join("bb.chk").exists());
}

#[test]
fn pvt_sim_protects_pre_osdi_in_another_spectre_corner_before_launch() {
    let f = Fixture::new();
    fs::write(f.0.join("first.sp"), "first\nV1 x 0 1\n.tran 1n 4n").unwrap();
    fs::write(
        f.0.join("second.scs"),
        "simulator lang=spice\npre_osdi \"TT.osdi\"\nV1 x 0 2\n.tran 1n 4n",
    )
    .unwrap();
    let input = f.0.join("TT.osdi");
    fs::write(&input, b"library").unwrap();
    let run = f.run(&[
        "study",
        "sim",
        "--corner",
        "TT=first.sp",
        "--corner",
        "SS=second.scs",
        "--jobs",
        "1",
        "--probe",
        "v(x)",
        "--wave-out",
        "{corner}.osdi",
    ]);
    assert!(!run.status.success());
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("PVT output would overwrite input"),
        "{run:?}"
    );
    assert!(run.stdout.is_empty());
    assert_eq!(fs::read(input).unwrap(), b"library");
}

#[test]
fn pvt_sim_forwards_profile_and_keeps_json_stdout_parseable() {
    let f = Fixture::new();
    fs::write(f.0.join("corner.sp"), "corner\nV1 x 0 1\n.tran 1n 4n").unwrap();
    let base = [
        "study",
        "sim",
        "--corner",
        "slow=corner.sp",
        "--probe",
        "v(x)",
    ];
    let profile = f.run(&[&base[..], &["--profile"]].concat());
    assert!(profile.status.success());
    assert!(String::from_utf8_lossy(&profile.stderr).contains("trajectory_hash="));
    assert!(profile.stdout.starts_with(b"[slow]\n"));
    let args = [&base[..], &["--profile", "--json"]].concat();
    let run = f.run(&args);
    let log = String::from_utf8(run.stderr).unwrap();
    assert!(run.status.success(), "{log}");
    let one = String::from_utf8(run.stdout).unwrap();
    let direct =
        json::parse(&f.success(&["sim", "--netlist", "corner.sp", "--probe", "v(x)", "--json"]));
    let single = json::parse(&without_startup_timings(&one, &log));
    let point = &single["runs"].array()[0];
    assert_eq!(point["corner"].string(), "slow");
    for name in ["t_last", "tstop", "active_evals", "latent_hits"] {
        assert_eq!(
            point[name].number(),
            direct["runs"].array()[0][name].number()
        );
    }
    let both = f.success(&[&args[..], &["--corner", "fast=corner.sp", "--jobs", "1"]].concat());
    let report = json::parse(&both);
    assert_eq!(report["runs"].array().len(), 2);
    for (point, corner) in report["runs"].array().iter().zip(["slow", "fast"]) {
        assert_eq!(point["corner"].string(), corner);
        assert_eq!(point["t_last"].number(), 4e-9);
    }
}

#[cfg(unix)]
#[test]
fn compile_keeps_symbolic_model_parameters_and_implicit_ground() {
    let f = Fixture::new();
    let compiler = f.0.join("compiler");
    executable::write(&compiler, "#!/bin/sh\nprintf abc > model.osdi\n").unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module monitor(input logic d); endmodule
        module load(inout electrical a,b);
            electrical gnd;
            monitor u(gnd);
            parameter real r_base = 500.0;
            parameter real r_load = 2.0*r_base;
            analog begin
                I(0,a) <+ V(0,a)/r_load;
                I(b,gnd) <+ V(gnd,a)/r_base;
            end
        endmodule",
    )
    .unwrap();
    let path = f.success(&["compile", "load.vams", "--openvaf-bin", "compiler"]);
    let va = fs::read_to_string(PathBuf::from(path.trim()).with_file_name("model.va")).unwrap();
    for expected in [
        "module load_analog(a, b);",
        "parameter real r_base = 5e2;",
        "parameter real r_load = (2e0 * r_base);",
        "I(a) <+ -(((-V(a)) / r_load));",
        "I(b) <+ ((-V(a)) / r_base);",
    ] {
        assert!(va.contains(expected), "missing {expected} in {va}");
    }
    for bad in ["gnd", "I(0", "V(0", "load_r"] {
        assert!(!va.contains(bad), "{va}");
    }
}

#[test]
fn compile_reports_an_unresolved_parameter_before_invoking_openvaf() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical a);
            parameter real r_load = missing;
            analog I(a) <+ V(a)/r_load;
        endmodule",
    )
    .unwrap();
    let run = f.run(&["compile", "load.vams", "--openvaf-bin", "missing"]);
    assert!(!run.status.success());
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        err.contains("cannot resolve default for parameter 'r_load'"),
        "{err}"
    );
}

#[test]
fn typed_vams_negative_integer_power_matches_its_integer_quotient() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "integer power\nVbias rail 0 1\n.tran 1n 2n\n.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical rail);
            localparam integer k = 2 ** -1;
            analog I(rail) <+ k + (2 ** -1) + (2 ** -1) / 1;
        endmodule",
    )
    .unwrap();
    let trace = f.success(&[SIM, &["--typed-vams", "load.vams"]].concat());
    let (_, current) = trace.lines().nth(1).unwrap().split_once(',').unwrap();
    assert_eq!(current.parse::<f64>().unwrap(), 0.);
}

#[test]
fn typed_vams_power_chain_drives_the_left_associative_current() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "power chain\nVbias rail 0 1\n.tran 1n 2n\n.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical rail);
            analog I(rail) <+ 2.0 ** 3.0 ** 2.0;
        endmodule",
    )
    .unwrap();
    let trace = f.success(&[SIM, &["--typed-vams", "load.vams"]].concat());
    let (_, current) = trace.lines().nth(1).unwrap().split_once(',').unwrap();
    assert_eq!(current.parse::<f64>().unwrap(), -64.);
}

#[cfg(unix)]
#[test]
fn compile_repairs_corrupt_entries_and_accepts_input_among_flags() {
    let f = Fixture::new();
    executable::write(
        &f.0.join("compiler"),
        "#!/bin/sh\nprintf abc > model.osdi\n",
    )
    .unwrap();
    let args = [
        "compile",
        "--openvaf-bin",
        "compiler",
        "load.vams",
        "--top",
        "load",
    ];
    let built = f.success(&args);
    let path = PathBuf::from(built.trim());
    for file in ["model.osdi", "model.osdi.sha256", "model.va", "ams.toml"] {
        let entry = path.with_file_name(file);
        let original = fs::read(&entry).unwrap();
        fs::write(&entry, "broken").unwrap();
        assert_eq!(f.success(&args), built);
        assert_eq!(fs::read(entry).unwrap(), original);
    }
    fs::remove_file(path.with_added_extension("sha256")).unwrap();
    assert_eq!(
        f.success(&[
            "compile",
            "--top",
            "load",
            "--openvaf-bin",
            "compiler",
            "load.vams"
        ]),
        built
    );
    assert!(path.with_added_extension("sha256").is_file());
    assert!(!f
        .run(&[&args[..], &["--vams", "load.vams"]].concat())
        .status
        .success());
}

#[test]
fn why_live_dc_solves_each_temperature_with_fresh_parameters() {
    let f = Fixture::new();
    let args = ["why", "--live", "--netlist", "bench.sp"];
    let write = |sweep: &str| {
        fs::write(
            f.0.join("bench.sp"),
            format!("temperature sweep\nV1 in 0 1\nR1 in 0 1k\n.if temper > 80\nV2 in 0 2\n.endif\n.dc {sweep}\n.end"),
        ).unwrap();
    };
    for sweep in [
        "TeMp -40 60 50",
        "temp list 60 10 -40",
        "V1 0 1 1 temp 25 55 30",
    ] {
        write(sweep);
        assert!(f.success(&args).contains("Live Dc solve completed"));
    }
    write("temp 25 85 30");
    let out = f.run(&args);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && err.contains("ideal constraint conflict")
            && err.contains("bench.sp:5"),
        "{out:?}"
    );
    f.success(&[&args[..], &["--time", "0"]].concat());
}

#[test]
fn pvt_pss_expands_corner_in_model_and_parasitic_paths() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "oscillator\nVctrl a 0 1\nR1 b 0 1k\n.tran 1n 10n\n.end",
    )
    .unwrap();
    fs::write(f.0.join("SS.vams"), MODEL).unwrap();
    fs::write(
        f.0.join("SS.spef"),
        "*SPEF \"IEEE 1481-1998\"\n*C_UNIT 1 FF\n*R_UNIT 1 OHM\n*D_NET b 1\n*CAP\n1 b 1\n*END\n",
    )
    .unwrap();
    let args = [
        "study",
        "pss",
        "--corner",
        "SS=bench.sp",
        "--probe",
        "v(b)",
        "--vctrl",
        "1,2",
        "--parasitics",
        "{corner}.spef",
        "--typed-vams",
        "{corner}.vams",
    ];
    let out = f.run(&args);
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("no resolved periodic"),
        "{out:?}"
    );
    let out = f.run(&[&args[..], &["--osdi", "{corner}.osdi"]].concat());
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("OSDI library SS.osdi"),
        "{out:?}"
    );
}

#[cfg(unix)]
fn verification_deck(directives: &str, pvt: bool) -> String {
    verification_deck_with(directives, pvt, &[])
}

#[cfg(unix)]
fn verification_deck_with(directives: &str, pvt: bool, options: &[&str]) -> String {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        format!("reference\nV1 x 0 1\n{directives}\n.tran 1n 2n\n.end"),
    )
    .unwrap();
    let bin = f.0.join("local/bin");
    fs::create_dir_all(&bin).unwrap();
    executable::write(
        &bin.join("ngspice"),
        r#"#!/bin/sh
cp verify.sp "$(dirname "$0")/reference.sp"
printf '0 1\n1e-9 1\n2e-9 1\n' > wave.dat
"#,
    )
    .unwrap();
    let mut args = if pvt {
        vec!["study", "sim", "--corner", "TT=bench.sp"]
    } else {
        vec!["sim", "--netlist", "bench.sp"]
    };
    args.extend(["--probe", "v(x)", "--osdi-dir", ".", "--verify-ngspice"]);
    args.extend_from_slice(options);
    f.success(&args);
    fs::read_to_string(bin.join("reference.sp")).unwrap()
}

#[cfg(unix)]
#[test]
fn issue_1248_reference_keeps_bjt_area_named_and_preserves_other_operands() {
    let deck = verification_deck(
        ".model qm NPN(bf=100)
Vsub bulk 0 0
Q1 x 0 0 qm area=1
Q2 x 0 0 qm area=2
Q3 x 0 0 qm area=0.5
Q4 x 0 0 bulk qm area=2
Q5 x 0 0 qm 2
Q6 x 0 0 qm area=2 m=1
Q8 x 0 0 qm area=2 m=2
Q10 (x 0 0 bulk) qm 2E+0
Q11 x 0 0 bulk 1e2mod
Q12 x 0 0 qm area=1e-2
Q13 (x,0,0,bulk) qm area=1e-3 m=1
Q14 (x 0 0) qm 2 m=1
.MODEL 1E2Mod NPN
.subckt cell o a=1
Q7 o 0 0 qm area={a}
Q9 o 0 0 qm area={a} m=2
.ends
X1 x cell a=3",
        false,
    )
    .to_ascii_lowercase();
    for card in [
        "q1 x 0 0 qm area=1e0",
        "q2 x 0 0 qm area=2e0",
        "q3 x 0 0 qm area=5e-1",
        "q4 x 0 0 bulk qm area=2e0",
        "q5 x 0 0 qm 2",
        "q6 x 0 0 qm area=2 m=1",
        "q7 o 0 0 qm area=3e0",
        "q8 x 0 0 qm area=2 m=2",
        "q9 o 0 0 qm area=3e0 m=2",
        "q10 x 0 0 bulk qm area=2e+0",
        "q11 x 0 0 bulk 1e2mod",
        "q12 x 0 0 qm area=1e-2",
        "q13 x 0 0 bulk qm area=1e-3 m=1",
        "q14 x 0 0 qm 2 m=1",
    ] {
        assert!(deck.lines().any(|line| line == card), "{deck}");
    }
}

#[cfg(unix)]
#[test]
fn issue_1248_reference_names_positional_bjt_exponents() {
    for (operands, expected) in [
        ("2e0", "area=2e0"),
        ("500m", "area=500m"),
        ("2k", "area=2k"),
        ("(1e-2)", "area=(1e-2)"),
        ("1e-2 off", "area=1e-2 off"),
        ("{a} off", "area={a} off"),
        ("a m=1", "area=a m=1"),
        ("{a}", "area={a}"),
        ("{a} m=2", "area=2e0 m=2"),
    ] {
        let deck = verification_deck(
            &format!(".param a=2\n.model qm npn\nR1 x o 200\nQ1 o o 0 qm {operands}"),
            false,
        )
        .to_ascii_lowercase();
        let card = format!("q1 o o 0 qm {expected}");
        assert!(deck.lines().any(|line| line == card), "{deck}");
    }
}

#[cfg(unix)]
#[test]
fn issue_1238_reference_combines_cmin_with_one_effective_shunt() {
    for (cards, expected) in [
        ("", 20e-12),
        (".options cshunt=1p\n.option CSHUNT=5p reltol=1e-6", 25e-12),
    ] {
        let deck = verification_deck_with(cards, false, &["--cmin", "20p"]).to_ascii_lowercase();
        assert_eq!(deck.matches("cshunt").count(), 1, "{deck}");
        let value = deck
            .split_once("cshunt=")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap();
        assert!(
            (value.parse::<f64>().unwrap() - expected).abs() < 1e-26,
            "{deck}"
        );
    }
}

#[cfg(unix)]
#[test]
fn issue_1225_reference_materializes_mos1_defaults_and_keeps_model_overrides() {
    let cell = ".subckt stage p
.options tnom=120
.model n NMOS(level=1 vto=0.4)
.model p PMOS(vto=-0.4)
.model own NMOS(level=1 TNOM=45)
R1 p 0 1k
.ends
X1 x stage";
    let deck = verification_deck(cell, false).to_ascii_lowercase();
    assert!(
        deck.contains(".model n nmos level=1 vto=0.4 tnom=1.2e2"),
        "{deck}"
    );
    assert!(deck.contains(".model p pmos vto=-0.4 tnom=1.2e2"), "{deck}");
    assert!(deck.contains(".model own nmos level=1 tnom=45"), "{deck}");
    assert_eq!(deck.matches("tnom=").count(), 3, "{deck}");
}

#[cfg(unix)]
#[test]
fn ngspice_reference_refines_the_step_without_moving_the_print_grid() {
    for source in ["V2 a 0 PULSE(0 1 0 1n 1n 2n 6n)", "V2 a 0 PWL(0 0 16n 1)"] {
        let deck = verification_deck(source, false);
        let tran = deck.lines().find(|line| line.starts_with("tran ")).unwrap();
        let fields: Vec<_> = tran
            .split_whitespace()
            .skip(1)
            .map(|s| s.parse::<f64>().unwrap())
            .collect();
        assert_eq!(&fields[..3], &[1e-9, 2e-9, 0.]);
        assert_eq!(fields[3], fields[0] / 16., "{tran}");
    }
}

#[cfg(unix)]
#[test]
fn ngspice_verification_keeps_source_steps_out_of_parameters() {
    let deck = verification_deck(
        ".param vdd=9\nVdd rail 0 7\nVcopy copy 0 {vdd}\n.step Vdd list 1 2",
        false,
    )
    .to_ascii_lowercase();
    let params: Vec<_> = deck
        .lines()
        .filter(|l| l.starts_with(".param vdd="))
        .collect();
    assert_eq!(params, [".param vdd=9e0"], "{deck}");
    assert!(
        deck.lines()
            .any(|l| l.starts_with("vdd rail 0 ") && l.contains("2e0")),
        "{deck}"
    );
    let explicit = verification_deck(
        ".param vdd=9\nVdd rail 0 7\nVcopy copy 0 {vdd}\n.step param vdd list 1 2",
        false,
    );
    assert!(explicit.contains(".param vdd=2e0"), "{explicit}");
}

#[test]
fn issue_1755_gear_advances_past_bsim4_access_node_edges() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "CMOS inverter, gear, tnoimod=1
.model n nmos level=54 vth0=.45 tnoimod=1
.model p pmos level=54 vth0=-.45 u0=.01 tnoimod=1
vdd dd 0 1.8
va a 0 pulse(0 1.8 .5n 50p 50p 2n 4n)
mp y a dd dd p l=.18u w=1.8u ad=.72p as=.72p pd=4.4u ps=4.4u
mn y a 0 0 n l=.18u w=.9u ad=.36p as=.36p pd=2.6u ps=2.6u
cl y 0 5f
.options method=gear
.tran 5p 8n
.meas tran v1 find v(y) at=1.7n
.meas tran v2 find v(y) at=3.7n
.end",
    )
    .unwrap();
    let (csv, log) = f.repeatable(&["sim", "bench.sp", "--probe", "v(y)"]);
    for (name, expected, tolerance) in [("v1 = ", 1.0009e-9, 1e-11), ("v2 = ", 1.8, 1e-6)] {
        let value = log_field(&log, name).parse::<f64>().unwrap();
        assert!((value - expected).abs() < tolerance, "{log}");
    }
    let last = csv.lines().last().unwrap().split_once(',').unwrap().0;
    assert_eq!(last.parse::<f64>().unwrap(), 8e-9);
}

#[cfg(unix)]
#[test]
fn ngspice_verification_maps_be_to_first_order_gear() {
    for card in [
        ".options method=be reltol=1e-5",
        ".OPTION reltol=1e-5 METHOD = BE",
    ] {
        let deck = verification_deck(card, false)
            .to_ascii_lowercase()
            .replace(' ', "");
        assert!(
            deck.contains("method=gear")
                && deck.contains("maxord=1")
                && deck.contains("reltol=1e-5")
                && !deck.contains("method=be"),
            "{deck}"
        );
    }
}

#[cfg(unix)]
#[test]
fn ngspice_verification_emits_only_the_effective_maxord() {
    for order in [1, 2] {
        let deck = verification_deck(
            &format!(".options method=BdF maxord=2\n.option MAXORD={order}"),
            false,
        )
        .to_ascii_lowercase()
        .replace(' ', "");
        assert_eq!(deck.matches("maxord=").count(), 1, "{deck}");
        assert!(deck.contains(&format!("maxord={order}")), "{deck}");
        assert!(deck.contains("method=gear"), "{deck}");
    }
}

#[cfg(unix)]
#[test]
fn ngspice_verification_resolves_scalar_temperature_in_sim_and_pvt() {
    for pvt in [false, true] {
        let deck = verification_deck(".param hot=85\n.temp hot", pvt);
        let temps = deck
            .lines()
            .filter_map(|line| line.strip_prefix(".temp "))
            .collect::<Vec<_>>();
        assert_eq!(temps.len(), 1, "{deck}");
        assert_eq!(temps[0].parse::<f64>().unwrap(), 85., "{deck}");
    }
}

#[test]
fn issue_2097_single_analysis_writes_append_existing_files_and_honor_unset() {
    for (command, analysis, columns) in [
        ("sim", "tran 1u 2u", 4),
        ("ac", "ac dec 1 1k 10k", 6),
        ("dc", "dc V1 0 1 0.5", 4),
    ] {
        let f = Fixture::new();
        let deck = format!(
            "append then reset the output format
V1 in 0 DC 1 AC 1
R1 in o 1k
C1 o 0 1n
.control
set filetype=ascii wr_vecnames wr_singlescale appendwrite
{analysis}
wrdata log.txt v(in) v(o)
write log.raw v(o)
unset appendwrite
UnSeT WR_VECNAMES wr_singlescale filetype
wrdata last.txt v(in) v(o)
write last.raw v(o)
.endc
.end"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let run = |threads| {
            f.success(&[command, "bench.sp", "--threads", threads]);
            ["log.txt", "log.raw", "last.txt", "last.raw"].map(|p| fs::read(f.0.join(p)).unwrap())
        };
        let first = run("1");
        let second = run("4");
        for i in 0..2 {
            assert_eq!(second[i], first[i].repeat(2), "{command}");
        }
        assert_eq!(second[2..], first[2..], "{command}");
        let header = std::str::from_utf8(&first[0])
            .unwrap()
            .lines()
            .next()
            .unwrap();
        assert_eq!(header.split_whitespace().count(), columns - 1);
        assert!(header.contains("v(in)"));
        assert!(std::str::from_utf8(&first[1])
            .unwrap()
            .contains("\nValues:\n"));
        let row = std::str::from_utf8(&first[2])
            .unwrap()
            .lines()
            .next()
            .unwrap();
        assert_eq!(row.split_whitespace().count(), columns);
        assert!(row.split_whitespace().all(|v| v.parse::<f64>().is_ok()));
        assert!(first[3].windows(9).any(|s| s == b"\nBinary:\n"));
    }
}

#[test]
fn control_tran_measurements_use_the_preceding_run() {
    for header in ["two transients", "simulator lang=spice"] {
        let f = Fixture::new();
        for second in ["measure tran late MAX v(x)", ""] {
            let deck = format!(
                "{header}
V1 x 0 PWL(0 0 4n 4)
.control
tran 1n 2n
meas tran early MAX v(x)
TrAn 1n 4n
{second}
.endc
.end"
            );
            fs::write(f.0.join("bench.sp"), deck).unwrap();
            let report = f.success(&["sim", "--netlist", "bench.sp", "--json"]);
            let doc = json::parse(&report);
            let runs = doc["runs"].array();
            assert_eq!(runs.len(), 2);
            assert_eq!(runs[0]["tstop"].number(), 2e-9);
            assert_eq!(runs[0]["measurements"]["early"].number(), 2.);
            assert_eq!(runs[1]["tstop"].number(), 4e-9);
            assert_eq!(
                runs[1]["metrics"].array().len(),
                usize::from(!second.is_empty())
            );
            if !second.is_empty() {
                assert_eq!(runs[1]["measurements"]["late"].number(), 4.);
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn compile_rejects_damaged_staging_and_repairs_once_for_concurrent_callers() {
    let f = Fixture::new();
    executable::write(
        &f.0.join("compiler.vams"),
        r#"#!/bin/sh
set -e
fixture=${0%/*}
printf x >> "$fixture/calls"
cat model.va ams.toml > model.osdi
if test -f "$fixture/damage"; then printf bad > model.va; fi
"#,
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "
        module leaf(inout electrical p);
            parameter real gain=2;
            analog I(p) <+ gain*V(p) + 1p*ddt(V(p));
        endmodule
        module load(inout electrical a, input logic d);
            leaf #(.gain(3.5)) cell(a);
            leaf other(d);
        endmodule",
    )
    .unwrap();

    let build = |cache: &str, position: usize| {
        let mut args = vec![
            "compile",
            "--cache-dir",
            cache,
            "--openvaf-bin",
            "compiler.vams",
            "--top",
            "load",
        ];
        args.insert(position, "load.vams");
        PathBuf::from(f.success(&args).trim())
    };
    let cache = "cache dir.vams";
    let first = build(cache, 7);
    let read = |p: &std::path::Path| {
        ["model.va", "ams.toml", "model.osdi", "model.osdi.sha256"]
            .map(|file| fs::read(p.with_file_name(file)).unwrap())
    };
    let expected = read(&first);
    assert_eq!(expected[2], [&expected[0][..], &expected[1]].concat());
    assert!(String::from_utf8_lossy(&expected[1]).contains("[[boundary]]"));
    assert_eq!(
        first.parent().unwrap().metadata().unwrap().permissions(),
        f.0.join(cache).metadata().unwrap().permissions()
    );
    let root = &f.0;
    fs::write(&first, "corrupt").unwrap();
    fs::write(root.join("damage"), "").unwrap();
    let failed = f.run(&[
        "compile",
        "--openvaf-bin",
        "compiler.vams",
        "--cache-dir",
        cache,
        "load.vams",
    ]);
    assert!(
        !failed.status.success() && failed.stdout.is_empty(),
        "{failed:?}"
    );
    assert!(String::from_utf8_lossy(&failed.stderr).contains("inconsistent compile cache"));
    assert_eq!(fs::read(&first).unwrap(), b"corrupt");
    assert_eq!(
        fs::read(first.with_file_name("model.va")).unwrap(),
        expected[0]
    );
    fs::remove_file(root.join("damage")).unwrap();

    std::thread::scope(|s| {
        let workers: Vec<_> = [1, 3, 5, 7]
            .into_iter()
            .map(|pos| {
                let build = &build;
                s.spawn(move || build(cache, pos))
            })
            .collect();
        for worker in workers {
            assert_eq!(worker.join().unwrap(), first);
        }
    });
    assert_eq!(fs::read(root.join("calls")).unwrap(), b"xxx");
    assert_eq!(read(&first), expected);
    // A fresh cache exercises independent compilation rather than a cache hit.
    let fresh = build("second cache", 5);
    assert_eq!(
        first.parent().unwrap().file_name(),
        fresh.parent().unwrap().file_name()
    );
    assert_eq!(read(&fresh), expected);
    let duplicate = f.run(&[
        "compile",
        "--top",
        "load",
        "load.vams",
        "--cache-dir",
        cache,
        "another.vams",
    ]);
    assert!(!duplicate.status.success() && duplicate.stdout.is_empty());
    assert!(String::from_utf8_lossy(&duplicate.stderr).contains("repeated option --vams"));
}

#[test]
fn typed_vams_elaboration_errors_keep_the_source_location_before_binding() {
    let f = Fixture::new();
    fs::write(f.0.join("bench.sp"), "ports\nVbias rail 0 1\n.tran 1n 1n").unwrap();
    let args = [SIM, &["--typed-vams", "load.vams", "--top", "load"]].concat();
    for (src, location, code, reason) in [
        (
            "module load; endmodule\n  module load(input typo p); endmodule",
            "2:3",
            "VAMS-ELAB011",
            "duplicate module 'load'",
        ),
        (
            "module load(output electrical a, p);\n  input p; endmodule",
            "2:9",
            "VAMS-PAR002",
            "duplicate port direction for p (already output, redeclared input)",
        ),
        (
            "module load(inout electrical missing);
analog I(missing) <+ idt(V(missing)>0
  ? 1 : 0); endmodule",
            "3:3",
            "VAMS-TYPE004",
            "idt input",
        ),
    ] {
        fs::write(f.0.join("load.vams"), src).unwrap();
        let run = f.run(&args);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
        let prefix = format!("load.vams:{location}:");
        assert!(
            err.lines()
                .any(|line| line.contains(&prefix) && line.contains(reason) && line.contains(code)),
            "{err}"
        );
        assert!(!err.contains("undefined SPICE node"), "{err}");
    }
}

#[test]
fn typed_vams_reports_operator_and_contribution_errors_before_deck_binding() {
    let f = Fixture::new();
    fs::write(f.0.join("bench.sp"), "ports\nVbias rail 0 1\n.tran 1n 1n").unwrap();
    for (body, token, reason) in [
        ("I(p) <+ laplace_nd(V(p), {1}, {0});", "{0}", "denominator"),
        ("I(p) <+ absdelay(V(p), 1+sqrt(-2));", "sqrt", "absdelay"),
        ("I(p) <+ 1 / ddt(V(p));", "/", "ddt"),
        ("I(p) <+ idt(0);", "idt", "DC-singular"),
        ("V(p) <+ absdelay(V(p),1n);", "V(p)", "I(p,n) contribution"),
        ("I(p) <+ V(typo);", "V(typo)", "undeclared"),
    ] {
        let src = format!(
            "module leaf(inout electrical p);\nanalog begin\n  {body}\nend endmodule
            module load(inout electrical missing); leaf n(missing); endmodule"
        );
        fs::write(f.0.join("load.vams"), src).unwrap();
        let run = f.run(&[SIM, &["--typed-vams", "load.vams", "--top", "load"]].concat());
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
        let col = body.find(token).unwrap() + 3;
        assert!(
            err.contains(&format!("load.vams:3:{col}:")) && err.contains(reason),
            "{err}"
        );
    }
    fs::write(
        f.0.join("load.vams"),
        "module spare; endmodule\n  module load; endmodule",
    )
    .unwrap();
    let run = f.run(&[SIM, &["--typed-vams", "load.vams", "--top", "load"]].concat());
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(!run.status.success() && run.stdout.is_empty());
    assert!(
        err.contains("load.vams:2:3: expected a current contribution"),
        "{err}"
    );
}

#[test]
fn issue_1985_typed_cross_fires_once_at_an_unrelated_pulse_corner() {
    let f = Fixture::new();
    for (source, feedback) in [
        ("V1 clk 0", ""),
        ("Rs c0 clk 50\nV1 c0 0", "I(clk) <+ -1u * (n >= 64);"),
    ] {
        fs::write(
            f.0.join("load.vams"),
            format!(
                "module por(inout electrical clk, cnt, ready);
integer n;
analog begin
  @(initial_step) n = 0;
  @(cross(V(clk) - 0.5, 1)) n = n + 1;
  V(cnt) <+ n;
  V(ready) <+ n >= 64;
  {feedback}
end
endmodule"
            ),
        )
        .unwrap();
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "Count rising edges
{source} PULSE(0 1 1n 0.5n 0.5n 4.5n 10n)
R1 cnt 0 1k
R3 ready 0 1k
V2 x 0 PULSE(0 1 1.25n 0.5n 0.5n 4.5n 10n)
R2 x 0 1k
.tran 0.1n 1u
.meas tran nedge find v(cnt) at=1u
.meas tran tready when v(ready)=0.5 rise=1
.meas tran n5n find v(cnt) at=5n
.meas tran n15n find v(cnt) at=15n
.end"
            ),
        )
        .unwrap();
        let (_, report) = f.repeatable(&[
            "sim",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(cnt),v(ready)",
        ]);
        let value = |key| log_field(&report, key).parse::<f64>().unwrap();
        assert_eq!(value("n5n = "), 1.);
        assert_eq!(value("n15n = "), 2.);
        assert_eq!(value("nedge = "), 100.);
        assert!((value("tready = ") - 631.25e-9).abs() < 1e-15);
    }
}

#[test]
fn typed_vams_nested_aliases_and_stateful_operators_are_thread_independent() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "nested\nVbias rail 0 2\n.tran 1n 5n\n.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "
        module leaf #(parameter integer n=1)(inout electrical p,q);
            localparam real gain=(n/2)*1m;
            analog begin
                V(p,q) <+ 0;
                I(p) <+ laplace_nd(absdelay(V(q),1n), {gain}, {1}) + 1p*ddt(V(p));
            end
        endmodule
        module wrap #(parameter integer count=2)(inout a);
            leaf #(.n(count+1)) u(.p(a), .q(a));
        endmodule
        module load(inout electrical rail); wrap #(.count(4)) w(rail); endmodule
        module unused; endmodule",
    )
    .unwrap();
    let run = |threads| {
        f.success(
            &[
                SIM,
                &[
                    "--typed-vams",
                    "load.vams",
                    "--top",
                    "load",
                    "--threads",
                    threads,
                ],
            ]
            .concat(),
        )
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    assert_eq!(serial.lines().count(), 6);
    for row in serial.lines().skip(1) {
        let current: f64 = row.split_once(',').unwrap().1.parse().unwrap();
        assert!((current + 0.004).abs() < 1e-10, "{row}");
    }
}

#[cfg(unix)]
#[test]
fn ngspice_reference_resolves_global_tnom_and_preserves_model_defaults() {
    let cell = ".subckt load p
.option tnom=50
.model local D(is=1p)
.model fixed D(TNOM=33)
D1 p 0 local
.ends
X1 x load";
    for pvt in [false, true] {
        for (local, expr, expected) in [
            ("", "{nominal + 5}", 35_f64),
            (cell, "{nominal + 5}", 35.),
            ("", "-0.0", -0.0),
        ] {
            let directives = format!(
                ".option tnom=10 reltol=1e-6\n.param nominal=30\n.options TNOM = {expr}\n{local}"
            );
            let deck = verification_deck(&directives, pvt).to_ascii_lowercase();
            let options = deck
                .lines()
                .filter(|l| l.starts_with(".option"))
                .map(|l| l.replace(' ', ""))
                .collect::<Vec<_>>();
            let nominal: Vec<_> = options
                .iter()
                .filter_map(|l| l.split_once("tnom="))
                .map(|(_, v)| v.parse::<f64>().unwrap().to_bits())
                .collect();
            assert_eq!(nominal, [expected.to_bits()], "{deck}");
            assert!(options.iter().any(|l| l.contains("reltol=1e-6")), "{deck}");
            if !local.is_empty() {
                assert!(deck.contains(".model local d is=1p tnom=5e1"), "{deck}");
                assert!(deck.contains(".model fixed d tnom=33"), "{deck}");
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn ngspice_reference_has_one_effective_temperature_and_method() {
    for pvt in [false, true] {
        let deck = verification_deck(
            ".options temp=25 method=trap
.param hot=85
.temp {hot+5}
.option METHOD = BE reltol=1e-6 tnom=25
.subckt load p params: nominal=30
.options tnom={nominal}
Rtop p 0 1k tc1=.01
.ends
Xload x load nominal=50",
            pvt,
        );
        let compact = deck.to_ascii_lowercase().replace(' ', "");
        assert_eq!(compact.matches("method=").count(), 1, "{deck}");
        assert!(compact.contains("method=gearmaxord=1"), "{deck}");
        assert!(compact.contains("reltol=1e-6"), "{deck}");
        assert_eq!(compact.matches("tnom=").count(), 1, "{deck}");
        assert!(
            !compact.contains("optionstemp=") && !compact.contains("optiontemp="),
            "{deck}"
        );
        let temperatures: Vec<f64> = deck
            .lines()
            .filter_map(|l| l.strip_prefix(".temp "))
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(temperatures, [90.], "{deck}");
    }
}

#[test]
fn ngspice_scoped_divider_and_conditional_sources_match_sim_and_pvt() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "scoped divider
.param hot=85
.step param hot list 75 85
.temp {hot+5}
.options METHOD = BE reltol=1e-6 tnom=25
.subckt amp a r e b params: gain=1
Eread e 0 VALUE={if(v(r)>0,gain^3*v(r),0)}
Bcopy b 0 V={if(temper>50,if(v(a)>0,gain^3*v(r),0),sqrt(-1))}
.ends
.subckt leg p q params: nominal=30
.options tnom={nominal}
Rtop p q 1k tc1=.01
.ends
Xleg x y leg nominal=50
V1 x 0 1
Rbot y 0 1k tc1=.01
Xamp x y e b amp gain=-2
.tran 1n 2n",
    )
    .unwrap();
    let probes = ["--probe", "v(y),v(e),v(b),i(v1)"];
    let sim = ["sim", "--netlist", "bench.sp"];
    let plain = f.success(&[&sim[..], &probes].concat());
    let rows: Vec<_> = plain.lines().skip(1).collect();
    assert_eq!(rows.len(), 4);
    for (row, hot) in rows.iter().zip([75., 75., 85., 85.]) {
        let values: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
        assert_eq!(values[0], hot);
        let rtop = 1000. * (1. + 0.01 * (hot + 5. - 50.));
        let rbot = 1000. * (1. + 0.01 * (hot + 5. - 25.));
        let v = rbot / (rtop + rbot);
        for (got, expected) in values[2..]
            .iter()
            .zip([v, -8. * v, -8. * v, -1. / (rtop + rbot)])
        {
            assert!((got - expected).abs() < 1e-12, "{row}");
        }
    }
    for threads in ["1", "20"] {
        let verify = [
            "--threads",
            threads,
            "--verify-ngspice",
            "--atol",
            "1e-12",
            "--rtol",
            "0",
        ];
        assert_eq!(f.success(&[&sim[..], &probes, &verify].concat()), plain);
        let pvt = ["study", "sim", "--corner", "TT=bench.sp"];
        assert_eq!(
            f.success(&[&pvt[..], &probes, &verify].concat()),
            format!("[TT]\n{plain}")
        );
    }
}

#[test]
fn ngspice_evaluates_nonlinear_sources_at_each_print_time() {
    if !ngspice_available() {
        return;
    }
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "curved response
.options method=be
Vin in 0 PWL(0 0 4n 1)
Eread e 0 VALUE={if(v(in)>0,(-v(in))^3,0)}
Bcopy b 0 V={pow(-v(in),3)}
.tran 1n 4n",
    )
    .unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(e),v(b)"];
    let csv = f.success(&args);
    for threads in ["1", "20"] {
        assert_eq!(
            f.success(&[&args[..], &["--verify-ngspice", "--threads", threads]].concat()),
            csv
        );
    }
    assert_eq!(csv.lines().count(), 5);
    for row in csv.lines().skip(1) {
        let values: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
        let expected = -(values[0] / 4e-9).powi(3);
        for value in &values[1..] {
            assert!((value - expected).abs() < 1e-6, "{row}");
        }
    }
}

#[test]
fn chained_delay_checkpoints_match_uninterrupted_samples_across_thread_counts() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "Delay and dotted hierarchy
.subckt tap in
R1 in t.ap 120
C1 t.ap 0 200f
.ends
X.1 out tap
Vin in 0 PWL(0 0 0.3n 1 0.6n -1 1n 0.75)
Rload out 0 1
.tran 7p 1n 0 9p
.meas tran area integ v(x.1.t.ap)",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module m(inout electrical in,out);
analog I(out) <+ -2*absdelay(V(in),73p);
endmodule",
    )
    .unwrap();
    let run = |threads, extra: &[&str]| {
        let out = f.run(
            &[
                &[
                    "sim",
                    "--netlist",
                    "bench.sp",
                    "--typed-vams",
                    "load.vams",
                    "--probe",
                    "v(x.1.t.ap),v(out),i(vin)",
                    "--profile",
                    "--threads",
                    threads,
                ][..],
                extra,
            ]
            .concat(),
        );
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{log}");
        let bits = std::str::from_utf8(&out.stdout)
            .unwrap()
            .lines()
            .skip(1)
            .map(|line| {
                line.split(',')
                    .map(|x| x.parse::<f64>().unwrap().to_bits())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let cut = log
            .split_once("saved analog checkpoint at ")
            .map(|(_, s)| s.split_whitespace().next().unwrap().parse::<f64>().unwrap());
        (
            bits,
            log_field(&log, "trajectory_hash=").to_owned(),
            log_field(&log, "area = ").to_owned(),
            cut,
        )
    };
    let (cold, hash, area, _) = run("1", &[]);
    assert!(cold.len() > 100 && cold.windows(2).any(|w| w[0][1] != w[1][1]));
    let mut start = 0.;
    for (threads, options) in [
        (
            "20",
            &["--save-state", "first", "--save-at", "2.915e-10s"][..],
        ),
        (
            "1",
            &[
                "--restart",
                "first",
                "--save-state",
                "second",
                "--save-at",
                "6.115e-10s",
            ],
        ),
        ("20", &["--restart", "second", "--save-state", "last"]),
        ("1", &["--restart", "last"]),
    ] {
        let (rows, digest, integral, cut) = run(threads, options);
        let i = cold.partition_point(|row| f64::from_bits(row[0]) <= start);
        assert_eq!(rows, cold[i..]);
        assert_eq!(digest, hash);
        assert_eq!(integral, area);
        if let Some(t) = cut {
            assert!(t > start);
            start = t;
        }
    }
}

#[test]
fn issue_442_fft_sizes_grid_for_square_law_harmonics() {
    let f = Fixture::new();
    // The 4094th harmonic aliases onto H2 on the old 4096-point grid.
    fs::write(
        f.0.join("bench.sp"),
        "Square-law detector
B1 out 0 V=(1+sin(2*pi*1k*time)+sin(2*pi*2047k*time))^2
R1 out 0 1k
.tran 10n 1m
.four 1k v(out)
.end",
    )
    .unwrap();
    for (extra, count) in [(&[][..], 9), (&["--harmonics", "17"][..], 17)] {
        let args = ["fft", "--netlist", "bench.sp", "--json"];
        let report = f.success(&[&args[..], extra].concat());
        let parsed = json::parse(&report);
        let rows = parsed["runs"].array()[0]["table"]["rows"].array();
        assert_eq!(rows.len(), count + 1);
        assert!((rows[1].at(4) - 2.).abs() < 1e-6, "{report}");
        assert!((rows[2].at(4) - 0.5).abs() < 1e-6, "{report}");
        assert!((rows[2].at(5).abs() - 180.).abs() < 1e-3, "{report}");
        assert!((rows[2].at(6) - 25.).abs() < 1e-4, "{report}");
        assert!(rows[3..].iter().all(|row| row.at(4) < 1e-6), "{report}");
    }
}

#[test]
fn issue_540_cmrr_floor_includes_paired_laplace_and_analytic_draws() {
    let f = Fixture::new();
    for (negative, sigma) in [
        ("E2 outn 0 LAPLACE vn 0 1 / 1,1m", 0.),
        (
            ".param r2=agauss(1000,0.1,1)\nR2 vn outn {r2}\nC2 outn 0 1u",
            0.0001,
        ),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "Balanced low pass
.param tau1=agauss(1m,10u,1)
Vp vp 0 AC 1
Vn vn 0 AC 1
E1 outp 0 LAPLACE vp 0 1 / 1,{{tau1}}
{negative}
.ac lin 2 159.15494309189535 318.3098861837907
.end"
            ),
        )
        .unwrap();
        let report = f.success(&[
            "acmatch",
            "--netlist",
            "bench.sp",
            "--cmrr",
            "Vp,Vn",
            "--probe",
            "v(outp,outn)",
        ]);
        let mut lines = report.lines();
        let names: Vec<_> = lines.next().unwrap().split(',').collect();
        let column = |name| names.iter().position(|&n| n == name).unwrap();
        for x in [1_f64, 2.] {
            // At x = omega*tau, |dH/H| = x / sqrt(1+x^2) per fractional change.
            let rms = 0.01_f64.hypot(sigma) * x / x.hypot(1.);
            for _ in 0..if sigma == 0. { 1 } else { 2 } {
                let fields: Vec<_> = lines.next().unwrap().split(',').collect();
                let value = |name| fields[column(name)].parse::<f64>().unwrap();
                assert!((value("rms") - rms).abs() < 1e-10, "{report}");
                assert!(
                    (value("rejection_floor") - rms.recip()).abs() < 1e-6,
                    "{report}"
                );
            }
        }
        assert!(lines.next().is_none());
    }
}

#[test]
fn issue_540_cmrr_nonzero_leakage_uses_numerator_variance() {
    let f = Fixture::new();
    // Both paths scale together. The ratio is fixed, but leakage has sigma 0.5.
    fs::write(
        f.0.join("bench.sp"),
        "Shared gain
.param g=agauss(1,0.5,1)
Vp vp 0 AC 1
Vn vn 0 AC 1
E1 outp 0 LAPLACE vp 0 {2*g} / 1
E2 outn 0 LAPLACE vn 0 {g} / 1
.ac lin 1 1000 1000
.end",
    )
    .unwrap();
    let report = f.success(&[
        "acmatch",
        "--netlist",
        "bench.sp",
        "--cmrr",
        "Vp,Vn",
        "--probe",
        "v(outp,outn)",
        "--json",
    ]);
    let parsed = json::parse(&report);
    let row = &parsed["runs"].array()[0]["table"]["rows"].array()[0];
    assert!(row.at(10) < 1e-10, "{report}");
    assert!(
        (row.at(14) - 1.5 / 1_f64.hypot(0.5)).abs() < 1e-9,
        "{report}"
    );
}

#[test]
fn issue_2093_mismatch_and_transient_sens_check_behavioral_resistance() {
    let f = Fixture::new();
    let check = |args: &[&str], source: &str, analysis: &str, law: &str, valid: bool| {
        let rs = if args[0] == "sens" {
            "1k"
        } else {
            "agauss(1k,10,1)"
        };
        let deck = format!(
            "behavioral divider
.param rs={rs}
V1 in 0 {source}
R1 in out {{rs}}
R2 out 0 r='{law}'
C1 out 0 1n
{analysis}
.end"
        );
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        if valid {
            let (out, _) = f.repeatable(args);
            assert!(!out.is_empty());
            if args[0] == "dcmatch" {
                assert_eq!(out.lines().nth(1).unwrap().split(',').nth(1), Some("0.25"));
            }
        } else {
            let run = f.command(args).args(["--threads", "4"]).output().unwrap();
            assert_eq!(run.status.code(), Some(4), "{args:?} {run:?}");
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(
                err.contains("r2: behavioral resistance must be finite and positive"),
                "{args:?} {err}"
            );
        }
    };
    let law = "2k*(1-v(in))";
    let dc = ["dcmatch", "bench.sp", "--probe", "v(out)"];
    for (volts, valid) in [("0.5", true), ("2", false)] {
        let source = format!("DC {volts} AC 1");
        check(&dc, &source, ".op", law, valid);
        check(
            &["acmatch", "bench.sp", "--probe", "v(out)"],
            &source,
            ".ac lin 1 1k 1k",
            law,
            valid,
        );
        check(
            &["stbmatch", "bench.sp"],
            &source,
            "Vp p n 0\nG1 p 0 n 0 0.1\nR3 p out 10k\nC2 p 0 1n\n.stb Vp dec 20 100 1g",
            law,
            valid,
        );
        for args in [
            &["tranmatch", "bench.sp", "--probe", "v(out)"][..],
            &[
                "tranmatch",
                "bench.sp",
                "--probe",
                "v(out)",
                "--threshold",
                "0.1",
            ],
            &[
                "sens",
                "bench.sp",
                "--analysis",
                "tran",
                "--probe",
                "v(out)",
            ],
        ] {
            check(
                args,
                &format!("PWL(0 0 10u {volts})"),
                ".tran 10n 10u",
                law,
                valid,
            );
            if !valid {
                // Both endpoints are valid. A switch into an invalid resistance
                // must report the device even when it also ends the adjoint tape.
                let source = "PWL(0 0 5u 2 10u 0)";
                for switched in [
                    "if(v(in)>1,-2k,2k)",
                    "if(v(in)>1,0,2k)",
                    "if(v(in)>1,sqrt(-1),2k)",
                ] {
                    check(args, source, ".tran 10n 10u", switched, false);
                }
            }
        }
    }
    check(&dc, "1", ".op", law, false);
    check(&dc, "0.5", ".dc V1 0.5 2 1.5", law, false);
}

#[test]
fn issue_1153_dcmatch_follows_the_continued_dc_branch() {
    let f = Fixture::new();
    let schmitt = include_str!("../../../tests/fixtures/issues/1153/schmitt.sp");
    let tunnel = include_str!("../../../tests/fixtures/issues/1153/tunnel.sp");
    let check = |deck: &str, probe: &str, draws: usize, axes: usize| {
        let bench = f.0.join("bench.sp");
        fs::write(&bench, deck).unwrap();
        let args = ["--netlist", "bench.sp", "--probe", probe];
        let run = |threads| {
            f.success(&[&["dcmatch"][..], &args, &["--json", "--threads", threads]].concat())
        };
        let report = run("1");
        assert_eq!(report, serial_provenance(&run("20")));
        let data = json::parse(&report);
        let rows = data["runs"].array()[0]["table"]["rows"].array();
        let nominal = deck
            .replace("{agauss(10k,100,1)}", "10k")
            .replace("{agauss(20k,200,1)}", "20k")
            .replace("{agauss(5k,100,1)}", "5k");
        fs::write(bench, nominal).unwrap();
        let dc = f.success(&[&["dc"][..], &args].concat());
        assert_eq!(rows.len(), (dc.lines().count() - 1) * draws);
        for (line, point) in dc.lines().skip(1).zip(rows.chunks_exact(draws)) {
            let value: f64 = line.rsplit(',').next().unwrap().parse().unwrap();
            for row in point {
                assert!((row.at(axes + 1) - value).abs() < 1e-7, "{line}: {row:?}");
            }
        }
        rows.last().unwrap().at(axes + 3)
    };
    // At Vin = 1 V the feedback divider sees 0.8 V on the high branch
    // and 1 V on the low branch. Allow for the finite driver resistance.
    let spread = 2. / 9. * 0.01 * 2_f64.sqrt();
    let falling = check(schmitt, "v(x)", 2, 1);
    assert!((falling - 0.8 * spread).abs() < 1e-6, "{falling}");
    let rising = check(&schmitt.replace("1.8 1.0 -0.2", "0 1.0 0.2"), "v(x)", 2, 1);
    assert!((rising - spread).abs() < 1e-6, "{rising}");
    let nested = check(
        &schmitt.replace("-0.2", "-0.2 Vdd 1.8 1.7 -0.1"),
        "v(x)",
        2,
        2,
    );
    assert!((nested - 0.7 * spread).abs() < 1e-6, "{nested}");
    check(tunnel, "v(out)", 1, 1);
}

#[test]
fn dcmatch_single_sweep_preserves_hysteresis_for_analytic_and_paired_draws() {
    let f = Fixture::new();
    // Varying the swept source multiplier forces paired solves. In both
    // cases the load makes the switch history visible in the sensitivity.
    for multiplier in ["", "m={variation}"] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "Single switch history
.param variation=agauss(1,0.1,1)
Ictl 0 ctl 0 {multiplier}
Rctl ctl 0 1k
Iload 0 out {{variation*1m}}
S1 out 0 ctl 0 contact
.model contact sw(ron=2 roff=20 vt=0.5 vh=0.25)
.dc Ictl list 1m 0.5m 0 0.5m
.end"
            ),
        )
        .unwrap();
        let report = f.success(&[
            "dcmatch",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(out)",
            "--json",
        ]);
        let parsed = json::parse(&report);
        let rows = parsed["runs"].array()[0]["table"]["rows"].array();
        // The same 0.5 V control bias is ON after 1 V and OFF after 0 V.
        let expected = [0.002, 0.002, 0.02, 0.02];
        assert_eq!(rows.len(), expected.len());
        for (row, nominal) in rows.iter().zip(expected) {
            assert!((row.at(2) - nominal).abs() < 1e-12, "{report}");
            for field in [4, 5] {
                assert!((row.at(field) - nominal * 0.1).abs() < 1e-12, "{report}");
            }
        }
    }
}

fn nested_match_hysteresis(row: &str, column: &str, load: &str, scale: f64) {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        format!(
            "Nested switch history
.param variation=agauss(1,0.1,1)
Vrow row 0 {row}
Icol 0 ctl 0 {column}
Rctl ctl row 1k
Iload 0 out {load}
S1 out 0 ctl 0 contact
.model contact sw(ron=2 roff=20 vt=0.5 vh=0.25)
.dc Icol 0 -1m -0.5m Vrow 1 0 -0.5
.end"
        ),
    )
    .unwrap();
    let run = |threads| {
        f.success(&[
            "dcmatch",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(out)",
            "--json",
            "--threads",
            threads,
        ])
    };
    let report = run("1");
    assert_eq!(report, serial_provenance(&run("20")));
    let parsed = json::parse(&report);
    let rows = parsed["runs"].array()[0]["table"]["rows"].array();
    // At 0.5 V inside the deadband the switch retains its previous state.
    // The first row must end OFF to distinguish the next row's anchor.
    let expected = [0.002, 0.002, 0.02, 0.002, 0.02, 0.02, 0.02, 0.02, 0.02];
    assert_eq!(rows.len(), expected.len());
    for (i, (row, nominal)) in rows.iter().zip(expected).enumerate() {
        assert_eq!(row.at(0), 1. - (i / 3) as f64 * 0.5);
        assert_eq!(row.at(1), -((i % 3) as f64) * 0.0005);
        assert!((row.at(3) - nominal).abs() < 1e-12, "{report}");
        for field in [5, 6] {
            assert!((row.at(field) - nominal * scale).abs() < 1e-12, "{report}");
        }
    }
}

#[test]
fn dcmatch_nested_paired_draw_preserves_hysteresis_on_both_sides() {
    // Varying a swept current multiplier forces paired solves. The same
    // draw on the load makes their switch states visible in sensitivity.
    nested_match_hysteresis("0", "m={variation}", "1m m={variation}", 0.1);
}

#[test]
fn dcmatch_nested_empty_draws_preserve_hysteresis() {
    // Clamping Vrow removes the only statistical loading.
    nested_match_hysteresis("{variation}", "", "1m", 0.);
}

#[test]
fn dcmatch_nested_analytic_draw_preserves_hysteresis() {
    nested_match_hysteresis("0", "", "{variation*1m}", 0.1);
}

#[test]
fn issue_443_cancelled_sampled_h1_uses_dense_spectrum() {
    let f = Fixture::new();
    // The two triangles are half a period apart. Their discrete H1 sums
    // cancel on the 256-point FFT grid, but the second has half-tick corners.
    fs::write(
        f.0.join("bench.sp"),
        "Cancelled sampled fundamental
V1 out 0 PWL(0 0 54 0 64 1 74 0 181.5 0 192 0.9507753324258692 202.5 0 256 0)
R1 out 0 1k
.tran 0.0625 256 0 0.0625
.four 0.00390625 v(out)
.end",
    )
    .unwrap();
    let run = |cmd| f.success(&[cmd, "--netlist", "bench.sp", "--harmonics", "1", "--json"]);
    let fft = run("fft");
    assert_eq!(fft, run("four"));
    let parsed = json::parse(&fft);
    let h1 = &parsed["runs"].array()[0]["table"]["rows"].array()[1];
    assert!((h1.at(4) - 0.00017101299).abs() < 1e-10, "{fft}");
    assert!((h1.at(5) + 90.).abs() < 1e-8, "{fft}");
}

#[test]
fn utf8_bom_in_golden_csv_raw_and_toml_inputs() {
    let f = Fixture::new();
    let write = |path: &str, data: &str| fs::write(f.0.join(path), data).unwrap();
    write(
        "d.sp",
        "ramp\nV1 in 0 PWL(0 0 10n 1)\nR1 in out 1k\nR2 out 0 1k\n.tran 1n 10n\n.end",
    );
    let csv = f.success(&["sim", "d.sp", "--probe", "v(in),v(out)"]);
    write("g.csv", &format!("\u{feff}{csv}"));
    let check = f.success(&["check", "--netlist", "d.sp", "--golden-csv", "g.csv"]);
    assert!(check.starts_with("PASS"), "{check}");

    f.success(&[
        "sim",
        "d.sp",
        "--probe",
        "v(out)",
        "--raw-out",
        "w.raw",
        "--raw-ascii",
    ]);
    let raw = fs::read_to_string(f.0.join("w.raw")).unwrap();
    write("bom.raw", &format!("\u{feff}{raw}"));
    for input in ["w.raw", "bom.raw"] {
        f.success(&["wave", "import", input, "--out", &format!("{input}.zwf")]);
    }
    let read = |file: &str| fs::read(f.0.join(file)).unwrap();
    assert_eq!(read("w.raw.zwf"), read("bom.raw.zwf"));

    write(
        "wire.spef",
        "*R_UNIT 1 OHM\n*D_NET out 0\n*RES\n1 out out:1 10 W=2u L=1u layer=M1\n*END",
    );
    let run = |prefix: &str| {
        write(
            "cell.toml",
            &format!("{prefix}cell = \"INV\"\nslews_ps = [20]\nloads_ff = [10]\n"),
        );
        f.success(&["char", "--liberty", "cell.toml", "--out", "cell.lib"]);
        write(
            "limits.toml",
            &format!("{prefix}[M1]\navg=\"1 A/um\"\nrms=\"1 A/um\"\npeak=\"1 A/um\"\n"),
        );
        let report = f.success(&[
            "emir",
            "d.sp",
            "--pad",
            "out",
            "--spef",
            "wire.spef",
            "--limits",
            "limits.toml",
        ]);
        (read("cell.lib"), report)
    };
    assert_eq!(run(""), run("\u{feff}"));
}

#[test]
fn ngspice_hierarchical_sources_match_short_names_on_analysis_cards() {
    let f = Fixture::new();
    let deck = include_str!("../../../tests/fixtures/issues/1314/sources.sp");
    let write = |src: &str| fs::write(f.0.join("d.sp"), src).unwrap();
    for card in [
        ".dc v.x1.vm 0 1 1",
        ".dc V1 0 1 1 V.X1.VM 0 1 1",
        ".dc v.x1.vm list 0 1",
        ".dc i.x1.i2 0 1m 1m",
        ".tf v(out) v.x1.vm",
        ".tf i(v.x1.vm) V1",
        ".noise v(out) v.x1.vm lin 1 1k 1k",
        ".stb v.x1.vm dec 1 1k 10k",
        ".control\ndc v.x1.vm 0 1 1\n.endc",
    ] {
        let mut src = deck.replace("\n.end\n", &format!("\n{card}\n.end\n"));
        if card.starts_with(".stb") {
            src = src.replace("DC 0.5 AC 1", "0");
        }
        let short = src
            .replace("v.x1.", "x1.")
            .replace("V.X1.", "X1.")
            .replace("i.x1.", "x1.");
        write(&short);
        let reference = f.success(&["d.sp", "--json"]);
        write(&src);
        assert_eq!(f.success(&["d.sp", "--json"]), reference, "{card}");
    }
    write(deck);
    let sweep = |name: &str| {
        f.run(&[
            "dc", "d.sp", "--source", name, "--start", "0", "--stop", "1", "--step", "1",
            "--probe", "v(out)",
        ])
    };
    let output = sweep("V.X1.Vm");
    assert!(output.status.success(), "{output:?}");
    assert_eq!(output.stdout, sweep("x1.vm").stdout);
    for invalid in ["i.x1.vm", "v.x1.i2", "v.v1"] {
        assert_eq!(sweep(invalid).status.code(), Some(3), "{invalid}");
    }
    write(&deck.replace("X1", "X.1").replace("Vm", "V.m"));
    assert_eq!(sweep("v.x.1.v.m").stdout, output.stdout);
    // A literal source named V.X1.Vm takes precedence over the alias.
    write(&deck.replace("V1 in", "V.X1.Vm lit 0 0\nV1 in"));
    let literal = sweep("v.x1.vm");
    assert!(literal.status.success(), "{literal:?}");
    assert_ne!(literal.stdout, output.stdout);
    assert_eq!(literal.stdout, sweep("v%2ex1%2evm").stdout);
}

#[test]
fn dcmatch_rebuilt_curves_continue_nominal_and_paired_switch_states() {
    let f = Fixture::new();
    for (tc, sweep) in [
        ("tc1=0.01", "temp list 77 27 127 77 27 77 127"),
        ("", "Rc list 1.5k 1k 2k 1.5k 1k 1.5k 2k"),
    ] {
        // Varying the switch copy count forces paired forward solves.
        for (copies, load) in [
            ("", "Rl vdd out {agauss(1k,10,1)}"),
            ("m={agauss(1,0.01,1)}", "Iload 0 out 1m"),
        ] {
            fs::write(
                f.0.join("bench.sp"),
                format!(
                    "* switch memory
I1 0 c 1m
Rc c 0 1k {tc}
X1 out c contact {copies}
.subckt contact a b
S1 a 0 b 0 sm
.ends
.model sm sw vt=1.5 vh=0.3 ron=1 roff=1k
V1 vdd 0 1
{load}
.param corner=1
.step param corner list 1 2
.dc {sweep}
.end"
                ),
            )
            .unwrap();
            let run = |threads| {
                f.success(&[
                    "dcmatch",
                    "--netlist",
                    "bench.sp",
                    "--probe",
                    "v(out)",
                    "--json",
                    "--threads",
                    threads,
                ])
            };
            let report = run("1");
            for threads in ["4", "8"] {
                assert_eq!(report, serial_provenance(&run(threads)));
            }
            let parsed = json::parse(&report);
            let rows = parsed["runs"].array()[0]["table"]["rows"].array();
            // The same 1.5 V occurs after both ON and OFF. Each new
            // corner starts OFF even though the previous curve ended ON.
            let expected = [1000., 1000., 1., 1., 1000., 1000., 1.];
            assert_eq!(rows.len(), 2 * expected.len());
            for (row, r) in rows.iter().zip(expected.into_iter().cycle()) {
                let (v, sigma) = if copies.is_empty() {
                    (r / (1000. + r), 10. * r / ((1000. + r) * (1000. + r)))
                } else {
                    (r * 1e-3, r * 1e-5)
                };
                assert!((row.at(3) / v - 1.).abs() < 1e-7, "{sweep}: {report}");
                assert!((row.at(5) / sigma - 1.).abs() < 1e-7, "{sweep}: {report}");
            }
        }
    }
}

mod failure_forensics {
    use super::*;
    use zams_cli::cosim_config::reader::Json;

    const ARGS: &[&str] = &["sim", "--netlist", "bench.sp", "--probe", "v(out)"];
    // Both behavioral rows lose their root at the same instant. The RC and
    // integral exercise the numerical stencil and the CLI checkpoint context.
    const DECK: &str = "Discontinuous load
Vbias in 0 PWL(0 0 1n 0 2n 2 4n 2)
R1 in out 1k
C1 out 0 1p
B1 bad 0 I=if(v(in)>1,if(v(bad)>0,v(bad)+1,v(bad)-1),v(bad))
B2 tied 0 I=if(v(in)>1,if(v(tied)>0,v(tied)+1,v(tied)-1),v(tied))
R2 silent 0 1k
.meas tran charge INTEG v(out) from=0 to=3n
.tran 0.1n 4n
.end
";

    fn read_report(f: &Fixture) -> String {
        let path = f.0.join("failure.json");
        let text = fs::read_to_string(&path).unwrap();
        fs::remove_file(path).unwrap();
        let mut reader = Json::new(&text, "failure");
        reader.skip_value(8).unwrap();
        assert!(reader.rest().is_empty());
        text
    }

    fn fail(f: &Fixture, extra: &[&str]) -> Output {
        let run = f.command(ARGS).args(extra).output().unwrap();
        assert_eq!(
            run.status.code(),
            Some(4),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        run
    }

    #[test]
    fn newton_forensics_and_last_accepted_checkpoint_replay_exactly() {
        let f = Fixture::new();
        fs::write(f.0.join("bench.sp"), DECK).unwrap();
        let ordinary = fail(&f, &[]);
        // Original CSV and canonical-row postmortem bytes.
        assert_eq!(fnv1a(FNV_OFFSET, &ordinary.stdout), 0x94c6a4cc179b2a71);
        assert_eq!(fnv1a(FNV_OFFSET, &ordinary.stderr), 0xd259903ad114620e);
        let last = "0.0000000014999999999998492";
        let reference = fail(
            &f,
            &[
                "--save-state",
                "reference.ckp",
                "--save-at",
                &format!("{last}s"),
                "--wave-out",
                "reference.zwf",
                "--wave-grid",
                "accepted",
            ],
        );
        assert!(reference.stderr.ends_with(&ordinary.stderr));
        let bytes = |name| fs::read(f.0.join(name)).unwrap();
        let expected = bytes("reference.ckp");
        assert!(expected.starts_with(b"ZAMSCKP\0"));
        let reports = ["1", "4", "8"].map(|workers| {
            let run = fail(
                &f,
                &[
                    "--threads",
                    workers,
                    "--forensics-out",
                    "failure.json",
                    "--checkpoint-on-failure",
                    "last.ckp",
                ],
            );
            assert_eq!(run.stdout, ordinary.stdout);
            assert!(run.stderr.ends_with(&ordinary.stderr));
            assert!(
                String::from_utf8_lossy(&run.stderr).contains(&format!("solver_threads={workers}"))
            );
            if workers == "1" {
                assert_eq!(bytes("last.ckp"), expected);
            }
            read_report(&f)
        });
        let json = &reports[0];
        assert_eq!(json, &reports[1]);
        assert_eq!(json, &reports[2]);
        for field in [
            r#""phase":"transient""#,
            r#""exit_reason":"Newton iteration limit"#,
            r#""accepted_steps":62,"rejected_steps":61,"newton_iterations":100"#,
            r#""method":"trap","dc_stage":0"#,
            r#""checkpoint_written":true"#,
        ] {
            assert!(json.contains(field), "{json}");
        }
        assert!(json.contains(&format!(
            r#""t_accepted":{last},"dt":0.0000000000000000000010000613605766105"#
        )));
        assert!(json.ends_with(concat!(
            r#""residuals":[{"equation_index":4,"name":"bad","residual":-2,"dx":2,"ratio":2000000000000},"#,
            r#"{"equation_index":5,"name":"tied","residual":-2,"dx":2,"ratio":2000000000000},"#,
            r#"{"equation_index":0,"name":"in","residual":-0,"dx":0,"ratio":0},"#,
            r#"{"equation_index":1,"name":"out","residual":-0,"dx":0,"ratio":0},"#,
            r#"{"equation_index":2,"name":"silent","residual":-0,"dx":0,"ratio":0}]}"#,
            "\n"
        )), "{json}");

        // Restore the 8-worker failure image with one worker. The next
        // attempt fails immediately, without accepting the rejected trial.
        let restored = fail(
            &f,
            &[
                "--restart",
                "last.ckp",
                "--forensics-out",
                "failure.json",
                "--checkpoint-on-failure",
                "again.ckp",
            ],
        );
        assert_eq!(read_report(&f), *json);
        assert_eq!(bytes("again.ckp"), expected);
        assert!(restored.stderr.ends_with(&ordinary.stderr));

        // Replay nonempty history from an earlier ordinary mark. The full
        // accepted-grid suffix and the final disk image must be identical.
        fail(&f, &["--save-state", "early.ckp", "--save-at", "1.4e-9s"]);
        fail(
            &f,
            &[
                "--restart",
                "early.ckp",
                "--wave-out",
                "tail.zwf",
                "--wave-grid",
                "accepted",
                "--checkpoint-on-failure",
                "tail.ckp",
            ],
        );
        let query = |path| f.success(&["wave", "query", path, "--probe", "v(out)"]);
        let tail = query("tail.zwf");
        let (_, samples) = tail.split_once('\n').unwrap();
        assert!(samples.lines().count() > 5);
        assert!(query("reference.zwf").ends_with(samples));
        assert_eq!(bytes("tail.ckp"), expected);
    }

    #[test]
    fn two_failing_points_report_only_the_first_in_deck_order() {
        let f = Fixture::new();
        fs::write(
            f.0.join("bench.sp"),
            "Conflicting supplies\n.param level=1\n.step param level list 7 3\n\
             Vone out 0 1\nVtwo out 0 {level}\n.tran 1n 4n\n.op\n.end\n",
        )
        .unwrap();
        for args in [
            ARGS,
            &["op", "bench.sp"],
            &["dc", "bench.sp", "--probe", "v(out)"],
        ] {
            let reports = ["1", "4"].map(|workers| {
                let run = f
                    .command(args)
                    .args(["--threads", workers, "--forensics-out", "failure.json"])
                    .output()
                    .unwrap();
                let log = String::from_utf8_lossy(&run.stderr);
                assert_eq!(run.status.code(), Some(4), "{log}");
                assert_eq!(log.matches("forensics solver_threads=").count(), 1, "{log}");
                read_report(&f)
            });
            assert_eq!(reports[0], reports[1]);
            assert!(reports[0].contains(r#""dc_stage":0,"#));
            assert!(reports[0].contains(r#""name":"i(vtwo)","residual":-7,"#));
        }
    }

    #[test]
    fn singular_dc_and_first_step_do_not_publish_a_checkpoint() {
        let f = Fixture::new();
        let path = f.0.join("bench.sp");
        fs::write(
            &path,
            "Conflict\nVone out 0 1\nVtwo out 0 2\n.tran 1n 4n\n.op\n.end\n",
        )
        .unwrap();
        let flags = [
            "--forensics-out",
            "failure.json",
            "--checkpoint-on-failure",
            "last.ckp",
        ];
        let run = fail(&f, &flags);
        assert!(String::from_utf8_lossy(&run.stderr).contains("no accepted transient step"));
        assert!(!f.0.join("last.ckp").exists());
        let dc = read_report(&f);
        assert!(dc.contains(
            r#""checkpoint_written":false,"checkpoint_reason":"no accepted transient step""#
        ));
        assert!(dc.contains(r#""phase":"dc""#));
        assert!(dc.contains(r#""accepted_steps":0"#));
        assert!(dc.contains(r#""name":"i(vtwo)","residual":-2,"dx":null"#));
        for args in [
            &["op", "bench.sp"][..],
            &["dc", "bench.sp", "--probe", "v(out)"],
        ] {
            let run = f.command(args).args(&flags[..2]).output().unwrap();
            assert_eq!(run.status.code(), Some(4));
            assert!(read_report(&f).contains(r#""phase":"dc""#));
        }
        fs::write(
            &path,
            "First trial\nB1 out 0 I=if(time>0,1,v(out))\n.tran 1n 4n\n.end\n",
        )
        .unwrap();
        fs::write(f.0.join("last.ckp"), "prior").unwrap();
        fail(&f, &flags);
        let first = read_report(&f);
        assert!(first.contains(r#""phase":"transient""#));
        assert!(first.contains(r#""accepted_steps":0"#));
        assert!(first.contains(r#""checkpoint_written":false"#));
        assert_eq!(fs::read(f.0.join("last.ckp")).unwrap(), b"prior");
    }

    #[test]
    fn minimum_step_failure_replays_and_source_step_preflight_is_transient() {
        let f = Fixture::new();
        let deck = "Underflow
I1 0 out SIN(0 1 1e19)
R1 out 0 1
C1 out 0 1e-21
.tran 1e-21 4e-20
.end
";
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let flags = [
            "--forensics-out",
            "failure.json",
            "--checkpoint-on-failure",
            "last.ckp",
        ];
        fail(&f, &flags);
        let report = read_report(&f);
        assert!(report.contains("LTE tolerance at minimum step"));
        assert!(report.contains(r#""accepted_steps":2"#));
        assert!(report.contains(r#""name":"out","residual":"#));
        assert!(report.contains(r#""checkpoint_written":true"#));
        let mut restore = flags.to_vec();
        restore[3] = "again.ckp";
        restore.extend(["--restart", "last.ckp"]);
        fail(&f, &restore);
        assert_eq!(report, read_report(&f));
        let last = fs::read(f.0.join("last.ckp")).unwrap();
        assert_eq!(last, fs::read(f.0.join("again.ckp")).unwrap());

        fs::write(f.0.join("bench.sp"), deck.replace("1e19", "1e20")).unwrap();
        fail(&f, &flags);
        let preflight = read_report(&f);
        assert!(preflight.contains("below the configured minimum"));
        assert!(preflight.contains(r#""phase":"transient""#));
        assert!(preflight.contains(r#""dc_stage":null"#));
        assert!(preflight.contains(r#""checkpoint_written":false"#));
        assert_eq!(last, fs::read(f.0.join("last.ckp")).unwrap());
    }

    #[test]
    fn failure_destinations_are_reserved_and_success_leaves_them_untouched() {
        let f = Fixture::new();
        let path = f.0.join("bench.sp");
        let deck = "Stable\nV1 out 0 1\nR1 out 0 1k\n.tran 1n 3n\n.end\n";
        fs::write(&path, deck).unwrap();
        for args in [
            &["--checkpoint-on-failure", "bench.sp"][..],
            &["--checkpoint-on-failure", "missing/last.ckp"],
            &["--forensics-out", "."],
            &["--forensics-out", "same", "--checkpoint-on-failure", "same"],
            &["--save-state", "same", "--checkpoint-on-failure", "same"],
            &["--wave-out", "same", "--forensics-out", "same"],
        ] {
            let run = f.command(ARGS).args(args).output().unwrap();
            assert_eq!(run.status.code(), Some(6), "{args:?}");
        }
        assert_eq!(fs::read_to_string(path).unwrap(), deck);
        assert!(!f.0.join("same").exists());
        let run = f.run(&["op", "bench.sp", "--checkpoint-on-failure", "invalid"]);
        assert_eq!(run.status.code(), Some(2));
        let before = f.run(ARGS);
        let after = f
            .command(ARGS)
            .args([
                "--checkpoint-on-failure",
                "last.ckp",
                "--forensics-out",
                "failure.json",
            ])
            .output()
            .unwrap();
        assert!(before.status.success() && after.status.success());
        assert_eq!(before.stdout, after.stdout);
        assert_eq!(before.stderr, after.stderr);
        for name in ["last.ckp", "failure.json", "invalid"] {
            assert!(!f.0.join(name).exists());
        }
    }
}

#[test]
fn issue_1572_shunt_charge_excludes_par_observers() {
    let f = Fixture::new();
    for ac in ["", ".meas ac peak max par('-v(in)*i(v1)')"] {
        let run = |shunt: &str, extra: &[&str]| {
            fs::write(
                f.0.join("bench.sp"),
                format!(
                    "supply power
V1 in 0 PULSE(0 1.8 1n .1n .1n 5n 10n)
R1 in out 1k
C1 out 0 1p
{shunt}
.tran 10p 20n 0 10p
.meas tran q avg par('-v(in)*i(v1)') from=0 to=20n
{ac}
.end"
                ),
            )
            .unwrap();
            let out = f
                .command(&["sim", "bench.sp", "--probe", "v(out)"])
                .args(extra)
                .output()
                .unwrap();
            let log = String::from_utf8(out.stderr).unwrap();
            assert!(out.status.success(), "{log}");
            if !extra.is_empty() {
                assert!(log.contains("on 2 named nodes"), "{log}");
            }
            log_field(&log, "q = ").parse::<f64>().unwrap()
        };
        let cards = run("Ca in 0 1f\nCb out 0 1f", &[]);
        assert!((cards - 3.106e-4).abs() < 1e-7);
        assert_eq!(run(".options cshunt=1f", &[]), cards);
        assert_eq!(run("", &["--cmin", "1f"]), cards);
    }
}

// G-INV-2. Compare by physical device, independently of CSV row order.
fn sensitivity_row(csv: &str, key: &str) -> (f64, f64) {
    let prefix = format!("\"{key}\",");
    let mut fields = csv
        .lines()
        .find_map(|line| line.strip_prefix(&prefix))
        .unwrap_or_else(|| panic!("missing {key} in {csv}"))
        .split(',');
    (
        fields.next().unwrap().parse().unwrap(),
        fields.next().unwrap().parse().unwrap(),
    )
}

#[test]
fn card_invariance_transient_mos1_and_design_gradients() {
    let f = Fixture::new();
    let args = [
        "sens",
        "bench.sp",
        "--analysis",
        "tran",
        "--probe",
        "v(out)",
    ];
    for stacked in [false, true] {
        let mut baseline = None;
        for (top, bottom, reverse) in [
            ("mp", "mn", false),
            ("mp", "mn", true),
            ("m2", "m10", false),
            ("m10", "m2", false),
        ] {
            let (widths, mut cards, expected) = if stacked {
                (
                    "wp=2u wn=6u",
                    [
                        format!("{top} out in s 0 n w=wp l=0.18u"),
                        format!("{bottom} s dd 0 0 n w=wn l=0.18u"),
                    ],
                    [(2e-6, -186109.), (6e-6, -5159.)],
                )
            } else {
                (
                    "wp=4u wn=2u",
                    [
                        format!("{top} out in dd dd p w=wp l=0.18u"),
                        format!("{bottom} out in 0 0 n w=wn l=0.18u"),
                    ],
                    [(4e-6, 43290.), (2e-6, -93616.)],
                )
            };
            if reverse {
                cards.reverse();
            }
            let load = if stacked {
                "rl dd out 5k\ncs s 0 10f"
            } else {
                ""
            };
            fs::write(
                f.0.join("bench.sp"),
                format!(
                    "Transient width sensitivity
.param {widths}
.model n nmos vto=0.45 kp=200u
.model p pmos vto=-0.45 kp=80u
vdd dd 0 1.8
vin in 0 pulse(0 0.8 100p 50p 50p 10n 20n)
{}
{load}
cl out 0 50f
.tran 2p 400p
.end",
                    cards.join("\n")
                ),
            )
            .unwrap();
            let (csv, _) = f.repeatable(&args);
            let replay = f.success(&[&args[..], &["--checkpoints", "8"]].concat());
            assert_eq!(csv, replay);
            let (design, _) = f.repeatable(&[&args[..], &["--design", "wp,wn"]].concat());
            let doc = json::parse(&design);
            let parameters = doc["payload"]["parameters"].array();
            let mut bits = Vec::new();
            for (i, name) in [top, bottom].iter().enumerate() {
                let (width, derivative) = sensitivity_row(&csv, &format!("{name}.w"));
                let (nominal, reference) = expected[i];
                assert_eq!(width, nominal);
                assert!((derivative - reference).abs() < 1., "{csv}");
                let variable = &parameters[i];
                assert_eq!(variable["name"].string(), ["wp", "wn"][i]);
                assert_eq!(variable["method"].string(), "adjoint");
                let design = variable["derivatives"].at(0);
                assert!((design - derivative).abs() < 1e-6, "{doc:?}");
                bits.extend([derivative.to_bits(), design.to_bits()]);
            }
            if !stacked {
                assert_eq!(sensitivity_row(&csv, &format!("{top}.vto")).0, -0.45);
                assert_eq!(sensitivity_row(&csv, &format!("{bottom}.vto")).0, 0.45);
            }
            assert_eq!(&bits, baseline.get_or_insert_with(|| bits.clone()));
        }
    }
}

#[cfg(unix)]
#[test]
fn card_invariance_osdi_transient_and_compact_gradients() {
    let f = Fixture::new();
    build_mock_osdi(&f, "mos4");
    for extra in [&[][..], &["--compact", "osdi"]] {
        let mut baseline = None;
        for (other, active) in [("m9", "m10"), ("m10", "m9")] {
            fs::write(
                f.0.join("bench.sp"),
                format!(
                    "Independent native MOS loads
.model nm mos4
vdd dd 0 1.8
vg g 0 0.8
r1 dd out 10
r2 dd dummy 10
{other} dummy g 0 0 nm w=4u l=1u
{active} out g 0 0 nm w=2u l=1u
.tran 1m 4m
.end"
                ),
            )
            .unwrap();
            let args = [
                "sens",
                "bench.sp",
                "--analysis",
                "tran",
                "--probe",
                "v(out)",
                "--osdi",
                "mos4.osdi",
            ];
            let (csv, _) = f.repeatable(&[&args[..], extra].concat());
            assert_eq!(sensitivity_row(&csv, &format!("{other}.w")), (4e-6, 0.));
            let (width, derivative) = sensitivity_row(&csv, &format!("{active}.w"));
            assert_eq!(width, 2e-6);
            assert!((derivative + 8000.).abs() < 1e-5, "{csv}");
            assert_eq!(
                derivative.to_bits(),
                *baseline.get_or_insert(derivative.to_bits())
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn card_invariance_mismatch_uses_the_random_devices_own_slot() {
    let f = Fixture::new();
    build_mock_osdi(&f, "mos4");
    let mut baseline = None;
    for other in ["m9", "m1"] {
        fs::write(
            f.0.join("bench.sp"),
            format!(
                "Only the measured branch varies
.param dw=agauss(2u,0.1u,1)
.model nm mos4
vdd dd 0 1.8
vg g 0 0.8
r1 dd out 10
r2 dd dummy 10
{other} dummy g 0 0 nm w=4u l=1u
m10 out g 0 0 nm w={{dw}} l=1u
.end"
            ),
        )
        .unwrap();
        let (csv, _) = f.repeatable(&[
            "dcmatch",
            "bench.sp",
            "--probe",
            "v(out)",
            "--osdi",
            "mos4.osdi",
        ]);
        let row = csv.lines().nth(1).unwrap();
        let derivative: f64 = row.split(',').nth(4).unwrap().parse().unwrap();
        // -8000 V/m times the 0.1 um standard deviation.
        assert!((derivative + 8e-4).abs() < 1e-12, "{csv}");
        assert_eq!(&csv, baseline.get_or_insert_with(|| csv.clone()));
    }
}

#[test]
fn structural_loop_overrides_fail_for_vams_and_compiled_osdi() {
    let Ok(compiler) = std::env::var("ZAMS_OPENVAF_BIN") else {
        return;
    };
    let f = Fixture::new();
    let compiler = ["--openvaf-bin", compiler.as_str()];
    for body in [
        "integer i; analog for(i=0; i<N; i=i+1) I(a,b) <+ gu*V(a,b);",
        "for(genvar i=0; i<N; i=i+1) begin:lane analog I(a,b) <+ gu*V(a,b); end",
    ] {
        let src = format!(
            "module load(inout electrical a, inout electrical b);
            parameter integer M=1, N=2*M;
            parameter real gu=1m;
            {body}
        endmodule"
        );
        fs::write(f.0.join("load.vams"), src).unwrap();
        let lib = f.success(&[&["pdk", "compile", "load.vams"][..], &compiler].concat());
        for flags in [
            vec!["--osdi", lib.trim()],
            [&["--vams", "load.vams"][..], &compiler].concat(),
        ] {
            let args = [SIM, &flags].concat();
            for key in ["N=4", "m=2"] {
                fs::write(
                    f.0.join("bench.sp"),
                    DECK.replace("load_analog", &format!("load_analog {key}")),
                )
                .unwrap();
                let out = f.run(&[&args[..], &["--json"]].concat());
                let json = String::from_utf8(out.stdout).unwrap();
                assert_eq!(out.status.code(), Some(3), "{json}");
                assert!(
                    json.contains(r#""code":"VAMS_STRUCTURAL_PARAMETER""#),
                    "{json}"
                );
            }
            fs::write(
                f.0.join("bench.sp"),
                DECK.replace("load_analog", "load_analog gu=2m"),
            )
            .unwrap();
            let csv = f.success(&args);
            let current: f64 = csv
                .lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse()
                .unwrap();
            assert!((current + 0.003).abs() < 1e-14, "{csv}");
        }
    }
}

impl Fixture {
    // Compare round-trip output, including signed zeros, at each worker count.
    fn deterministic_output(&self, args: &[&str]) -> String {
        let [one, four, eight] = ["1", "4", "8"].map(|workers| {
            let mut command = self.command(args);
            let run = command.args(["--threads", workers]).output().unwrap();
            assert!(run.status.success(), "{args:?} {run:?}");
            serial_provenance(std::str::from_utf8(&run.stdout).unwrap())
        });
        assert_eq!(one, four);
        assert_eq!(one, eight);
        one
    }
}

#[test]
fn fom_uses_deck_nodesets_for_ldo_and_converter_bias() {
    let f = Fixture::new();
    let ldo = r#"Self-biased regulator
Vin in 0 3
MP1 nb pb in in p w=20u l=1u
MP2 pb pb in in p w=20u l=1u
MN1 nb nb 0 0 n w=10u l=1u
MN2 pb nb rs 0 n w=40u l=1u
Rs rs 0 5k
MP3 ref pb in in p w=20u l=1u
Rref ref 0 60k
M1 in ref out 0 n w=500u l=1u
Iload out 0 1u
Cout out 0 1n
.nodeset v(nb)=0.8 v(pb)=2
.model n nmos(level=1 vto=.5 kp=170u lambda=.05)
.model p pmos(level=1 vto=-.5 kp=60u lambda=.05)
.end
"#;
    let output = |deck: &str| {
        fs::write(f.0.join("ldo.sp"), deck).unwrap();
        let op = f.success(&["op", "ldo.sp"]);
        let (names, values) = op.trim().split_once('\n').unwrap();
        let (_, voltage) = names
            .split(',')
            .zip(values.split(','))
            .find(|(name, _)| *name == "v(out)")
            .unwrap();
        let report = f.deterministic_output(&["fom", "ldo", "ldo.sp", "--param", "Cout", "--json"]);
        let bias = report
            .split_once(r#""name":"v_out_dc","unit":"V","value":"#)
            .unwrap()
            .1
            .split(',')
            .next()
            .unwrap()
            .parse::<f64>()
            .unwrap();
        // OP selects its backend automatically, LDO explicitly uses sparse LU.
        assert!((bias - voltage.parse::<f64>().unwrap()).abs() < 1e-12);
        bias
    };
    assert!((output(ldo) - 0.4116325011).abs() < 1e-9);
    // Opposite hints must select opposite stable solutions.
    let latch = "bistable
Vin in 0 3
MP1 a b in in p w=20u l=1u
MP2 b a in in p w=20u l=1u
MN1 a b 0 0 n w=10u l=1u
MN2 b a 0 0 n w=10u l=1u
R1 a out 1k
Iload out 0 1u
Cout out 0 1n
.nodeset v(a)=3 v(b)=0
.model n nmos(level=1 vto=.5 kp=170u lambda=.05)
.model p pmos(level=1 vto=-.5 kp=60u lambda=.05)
.end
";
    assert!(output(latch) > 2.9);
    assert!(output(&latch.replace("v(a)=3 v(b)=0", "v(a)=0 v(b)=3")) < 0.);
    let dac = "One-bit DAC\nV0 b0 0 0\nR1 b0 out 1k\nR2 out 0 1k\n.nodeset v(out)=0.5\n.end\n";
    fs::write(f.0.join("dac.sp"), dac).unwrap();
    let args = ["fom", "converter", "dac.sp", "--json"];
    let report = f.deterministic_output(&args);
    assert!(report.contains(r#""name":"full_scale_v","unit":"V","value":5e-1,"#));
    for invalid in [
        dac.replace(".nodeset", ".ic"),
        dac.replace("v(out)", "v(missing)"),
    ] {
        fs::write(f.0.join("dac.sp"), invalid).unwrap();
        assert_eq!(f.run(&args).status.code(), Some(3));
    }
}

#[test]
fn direct_four_inherits_transient_startup_across_steps_and_cases() {
    let f = Fixture::new();
    let deck = "square wave into an RC low-pass, started with uic
V1 in 0 PULSE(0 1 0 1n 1n 499n 1u)
R1 in out 1k
C1 out 0 100p ic=0.5
.tran 1n 10u uic
.four 1meg v(out)
.end
";
    let path = f.0.join("four.sp");
    fs::write(&path, deck).unwrap();
    let report = f.deterministic_output(&["four.sp", "--json"]);
    assert!(report.contains(r#""thd_percent(v(out))":20.27"#));
    assert!(report.contains(r#""h1(v(out))":0.539"#));
    assert!(f.success(&["compat", "four.sp"]).contains("0 unsupported"));
    let batch = f.success(&["-b", "four.sp"]);
    assert!(batch.contains("h0(v(out)) = 5.00000000e-1"), "{batch}");

    // One period leaves a visible startup contribution in the spectrum.
    let short = deck.replace("10u uic", "1u uic");
    for variant in [
        short
            .replace("1k\nC1", "{r}\nC1")
            .replace(".end", ".step param r list 1k 2k\n.end"),
        short.replace(".end", ".alter dc\n.tran 1n 1u\n.end"),
    ] {
        fs::write(&path, variant).unwrap();
        let report = f.deterministic_output(&["four.sp", "--json"]);
        let dc: Vec<_> = report
            .split(r#""h0(v(out))":"#)
            .skip(1)
            .map(|s| s.split(',').next().unwrap())
            .collect();
        assert_eq!(dc.len(), 2);
        assert_ne!(dc[0], dc[1]);
    }
}

#[test]
fn study_resume_rebuilds_only_for_unsolved_mask_frequencies() {
    let f = Fixture::new();
    fs::write(
        f.0.join("rc.sp"),
        "RC noise
.subckt cell in out
R1 in out {agauss(1k,10,1)}
C1 out 0 1n
.ends
Vin in 0 dc 0 ac 1
Xdut in out cell
.noise v(out) Vin dec 2 1k 1meg
.end
",
    )
    .unwrap();
    let plan = |mask: &str| {
        let manifest = r#"{"schema":"zams.study/1","seed":1,"runs":4,"dut":"xdut","tests":[
 {"name":"n","netlist":"rc.sp","analysis":"noise",
  "capture":[{"name":"psd","kind":"psd","probe":"output_psd","unit":"V^2/Hz"}],
  "calc":[{"name":"m","op":"mask","input":"psd","unit":"V^2/Hz","mask":MASK}]}],
 "specs":[{"name":"mask","test":"n","calc":"m","min":0}]}"#;
        fs::write(f.0.join("s.json"), manifest.replace("MASK", mask)).unwrap();
    };
    let run = |out: &str, threads: &str, resume: bool, solved: usize| {
        let mut args = vec!["study", "run", "s.json", "--out", out, "--threads", threads];
        if resume {
            args.push("--resume");
        }
        let result = f.run(&args);
        assert!(result.status.success(), "{result:?}");
        assert!(
            String::from_utf8_lossy(&result.stderr).contains(&format!("solved_chunks={solved} ")),
            "{result:?}"
        );
        (
            result.stdout,
            fs::read(f.0.join(out).join("tests/n/trials.zlg")).unwrap(),
        )
    };
    plan("[[1000,-160],[1e6,-160]]");
    run("A", "1", false, 1);
    plan("[[1000,-160],[20000,-160],[1e6,-165]]");
    let report = f.run(&["study", "report", "A", "--specs", "s.json"]);
    assert!(String::from_utf8_lossy(&report.stderr).contains("unsolved breakpoint"));
    let rebuilt = run("A", "1", true, 1);
    assert!(String::from_utf8_lossy(&rebuilt.0).contains(r#""worst_margin":7.175"#));
    assert_eq!(rebuilt, run("A", "1", true, 0));
    assert_eq!(rebuilt, run("B", "4", false, 1));
    assert_eq!(rebuilt, run("C", "8", false, 1));
    plan("[[1000,-160],[1e6,-165]]");
    assert_eq!(rebuilt.1, run("A", "4", true, 0).1);
    plan("[[1000,-160],[20000,-161],[1e6,-165]]");
    assert_eq!(rebuilt.1, run("A", "8", true, 0).1);
    plan("[[1000,-160],[30000,-161],[1e6,-165]]");
    assert_eq!(run("A", "8", true, 1), run("D", "1", false, 1));
}

#[test]
fn wave_import_accepts_legacy_metadata_without_decoding_samples() {
    let f = Fixture::new();
    let header = b"Title: amplifier, CL = 1 \xb5F\nDate: Fri Jan  1 00:00:00  2027\nPlotname: Transient Analysis\nFlags: real\nNo. Variables: 2\nNo. Points: 2\nVariables:\n\t0\ttime\ttime\n\t1\tv(a)\tvoltage\n";
    let ascii = [
        header.as_slice(),
        b"Values:\n 0\t0\n\t0\n\n 1\t1e-6\n\t1\n\n",
    ]
    .concat();
    let mut binary = [
        b"\xef\xbb\xbfTitle: test\nCommand: temp 25\xb0C\n".as_slice(),
        &header[header.iter().position(|&b| b == b'\n').unwrap() + 1..],
        b"Binary:\n",
    ]
    .concat();
    for x in [0_f64, 0., 1e-6, 1.] {
        binary.extend(x.to_le_bytes());
    }
    let psf = b"HEADER\n\"design\" \"1 \xb5F\"\nTYPE\n\"real\" FLOAT DOUBLE\nSWEEP\n\"time_s\" \"real\"\nTRACE\n\"v(a)\" \"real\"\nVALUE\n\"time_s\" 0\n\"v(a)\" 0\n\"time_s\" 1e-6\n\"v(a)\" 1\nEND\n";
    let import = ["wave", "import", "input.raw", "--out", "out.zwf"];
    let utf8 = [
        b"Title: amplifier, CL = 1 \xc2\xb5F".as_slice(),
        &ascii[ascii.iter().position(|&b| b == b'\n').unwrap()..],
    ]
    .concat();
    fs::write(f.0.join("input.raw"), utf8).unwrap();
    f.success(&import);
    let expected = fs::read(f.0.join("out.zwf")).unwrap();
    for data in [&ascii[..], &binary[3..], &binary[..], psf] {
        fs::write(f.0.join("input.raw"), data).unwrap();
        // Import has no solver worker option. Compare every stored bit.
        f.success(&import);
        assert_eq!(fs::read(f.0.join("out.zwf")).unwrap(), expected);
        assert_eq!(
            f.success(&["wave", "find", "out.zwf", "--probe", "v(a)", "--cross", "0.5"]),
            "row,time_s,direction\n1,0.0000005,rise\n"
        );
    }
    let mut bad = ascii;
    let start = bad.windows(4).position(|w| w == b"v(a)").unwrap();
    bad[start + 2] = 0xb5;
    fs::write(f.0.join("input.raw"), bad).unwrap();
    assert_eq!(f.run(&import).status.code(), Some(3));
}

#[test]
fn wave_import_validates_full_metadata_lines_and_inline_properties() {
    let f = Fixture::new();
    let import = ["wave", "import", "input.raw", "--out", "out.zwf"];
    let check = |parts: &[&[u8]], code| {
        fs::write(f.0.join("input.raw"), parts.concat()).unwrap();
        let run = f.run(&import);
        assert_eq!(run.status.code(), Some(code), "{parts:?} {run:?}");
    };
    let raw = b"\nPlotname: Transient Analysis\nFlags: real\nNo. Variables: 2\nNo. Points: 1\nVariables:\n0 time time\n1 v(a) voltage\nValues:\n0 0\n1\n";
    check(&[b"Title: amplifier \xb5F", raw], 0);
    check(&[b"Title: test\r\nCommand: good\r", raw], 0);
    check(&[b"Title: bad\rtext", raw], 3);
    check(&[b"Title: test\nCommand: bad\rtext", raw], 3);
    for title in [
        b"amplifier\x00\xb5F".as_slice(),
        b"bad\r\r",
        b"test\x1b\xff",
        b"\xff\xfe\x00",
        b"bad\x7f",
        b"bad\xc2\x85",
        b"bad\xc2\x85\xb5",
        b"bad\x9f",
        b"bad\x0c",
    ] {
        check(&[b"Title: ", title, raw], 3);
    }
    let body = b"\nSWEEP\n\"time_s\" \"real\"\nTRACE\n\"v(a)\" \"real\"\nVALUE\n\"time_s\" 0\n\"v(a)\" 1\nEND\n";
    let ty = b"\nTYPE\n\"real\" FLOAT DOUBLE";
    for header in [
        b"\"design\" \"bad\x00\xb5\"".as_slice(),
        b"\"design\" \"bad\xc2\x9f\"",
        br#""design" "bad\u0000""#,
        b"\xff\xfe\x00",
        b"unquoted junk",
        b"\"design\" \"unterminated",
    ] {
        check(&[b"HEADER\n", header, ty, body], 3);
    }
    let start = b"HEADER\n\"design\" \"test\xb5\"";
    check(&[start, ty, b" PROP(\"units\" \"\xb5V\")", body], 0);
    check(&[start, ty, b" PROP(\n\"units\" \"\xb5V\"\n)", body], 0);
    for prop in [
        b" PROP(\"units\" \"bad\x1b\xff\")".as_slice(),
        br#" PROP("units" "bad\u000aV")"#,
        br#" PROP("units" "bad\u000dV")"#,
        b" PROP(\n\"units\" \"bad\x00\xb5\"\n)",
        b" PROP(\"units\")",
        b" PROP(\n\"units\" \"V\" junk\n)",
    ] {
        check(&[start, ty, prop, body], 3);
    }
}

#[test]
fn mixed_control_reset_rebinds_parameters_at_each_analysis() {
    let f = Fixture::new();
    let mixed = "simulator lang=spectre
v1 (in 0) vsource dc=2
simulator lang=spice
.param r=1k
r1 in o {r}
r2 o 0 1k
.control
alterparam r = 3k
reset
op
print v(o)
.endc
";
    let path = f.0.join("mixed.scs");
    fs::write(&path, mixed).unwrap();
    let levels = |s: &str| {
        s.lines()
            .filter_map(|line| line.strip_prefix("v(o) = "))
            .map(|v| v.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    assert_eq!(levels(&f.deterministic_output(&["mixed.scs"])), [0.5]);
    assert_eq!(levels(&f.success(&["-b", "mixed.scs"])), [0.5]);
    let repeated = mixed
        .replace("r1 in o {r}", ".param twice={r*2}\nr1 in o {twice/2}")
        .replace("reset", "op\nprint v(o)\nreset")
        .replace(".endc", "alterparam r=7k\nreset\nop\nprint v(o)\n.endc");
    fs::write(&path, repeated).unwrap();
    assert_eq!(
        levels(&f.deterministic_output(&["mixed.scs"])),
        [1., 0.5, 0.25]
    );
}

#[test]
fn mixed_control_reset_reselects_spice_guards() {
    let f = Fixture::new();
    let deck = "simulator lang=spectre
v1 (in 0) vsource dc=2
simulator lang=spice
.param sel=0
.if (sel==1)
r1 in o 3k
.else
r1 in o 1k
.endif
r2 o 0 1k
.control
op
print v(o)
alterparam sel=1
reset
op
print v(o)
.endc
";
    fs::write(f.0.join("active.sp"), "r1 in o 3k\n").unwrap();
    let parameters = deck.replace(
        "v1 (in 0) vsource dc=2\nsimulator lang=spice",
        "parameters supply=2\nsimulator lang=spice\nv1 in 0 {supply}",
    );
    for variant in [
        deck.to_owned(),
        parameters.replace("r1 in o 3k", ".temp 25\nr1 in o 3k"),
        parameters.replace("r1 in o 3k", ".include active.sp\n.meas tran peak max v(o)"),
        parameters,
        deck.replace("r1 in o 3k", ".temp 25\nr1 in o 3k"),
        deck.replace("r1 in o 3k", ".include active.sp"),
    ] {
        fs::write(f.0.join("conditional.scs"), variant).unwrap();
        let output = f.deterministic_output(&["conditional.scs"]);
        let levels: Vec<_> = output
            .lines()
            .filter_map(|line| line.strip_prefix("v(o) = "))
            .map(|v| v.parse::<f64>().unwrap())
            .collect();
        assert_eq!(levels, [1., 0.5]);
    }
    let conditional_program = deck
        .replace(".control", ".if (sel==0)\n.control")
        .replace(".endc", ".endc\n.endif");
    fs::write(f.0.join("conditional.scs"), conditional_program).unwrap();
    let rejected = f.run(&["conditional.scs"]);
    assert_eq!(rejected.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("cannot reselect"));
}

#[test]
fn mixed_guarded_control_rejects_reset_before_alterparam_in_foreach() {
    let f = Fixture::new();
    let deck = "simulator lang=spectre
v1 (in 0) vsource dc=2
simulator lang=spice
.param sel=0
.if (sel==1)
r1 in o 3k
.else
r1 in o 1k
.endif
r2 o 0 1k
.if (sel==0)
.control
foreach k 1 2
reset
op
print v(o)
alterparam sel=1
end
.endc
.endif
";
    fs::write(f.0.join("conditional.scs"), deck).unwrap();
    let rejected = f.run(&["conditional.scs"]);
    assert_eq!(rejected.status.code(), Some(3), "{rejected:?}");
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("cannot reselect"));
}

#[test]
fn mixed_control_reset_rejects_swapped_deck_and_control_transients() {
    let f = Fixture::new();
    let deck = "simulator lang=spectre
v1 (in 0) vsource dc=2
simulator lang=spice
r1 in 0 1k
.param sel=0
.if (sel==0)
.tran 1n 2n
.endif
.control
alterparam sel=1
reset
tran 1n 4n
.endc
.if (sel==1)
.tran 1n 6n
.endif
";
    fs::write(f.0.join("schedule.scs"), deck).unwrap();
    let rejected = f.run(&["schedule.scs"]);
    assert_eq!(rejected.status.code(), Some(3), "{rejected:?}");
    assert!(
        String::from_utf8_lossy(&rejected.stderr).contains("changes the analysis schedule"),
        "{rejected:?}"
    );
}

#[test]
fn mixed_alterparam_temp_requires_a_declaration_and_preserves_physical_steps() {
    let f = Fixture::new();
    let deck = "simulator lang=spectre
v1 (in 0) vsource dc=2
simulator lang=spice
.temp 42
r1 in o {temp}
r2 o 0 1k
.control
alterparam temp=5
reset
op
print v(o)
.endc
";
    let path = f.0.join("temperature.scs");
    for variant in [
        deck.to_owned(),
        deck.replace(
            ".temp 42",
            ".temp 42\n.if (temper==5)\n.param temp=3\n.endif",
        ),
    ] {
        fs::write(&path, variant).unwrap();
        let rejected = f.run(&["temperature.scs"]);
        assert_eq!(rejected.status.code(), Some(3));
        assert!(
            String::from_utf8_lossy(&rejected.stderr)
                .contains("alterparam temp requires a top-level .param temp"),
            "{rejected:?}"
        );
    }
    let grid = deck.replace(
        ".temp 42\nr1 in o {temp}\nr2 o 0 1k",
        ".param temp=3\n.step temp list 15 45\ni1 0 o 1\nr1 o 0 {temp+temper}",
    );
    for variant in [
        grid.clone(),
        grid.replace(".param temp=3", ".if (temper>0)\n.param temp=3\n.endif"),
    ] {
        fs::write(&path, variant).unwrap();
        let output = f.deterministic_output(&["temperature.scs"]);
        let levels: Vec<_> = output
            .lines()
            .filter_map(|line| line.strip_prefix("v(o) = "))
            .map(|v| v.parse::<f64>().unwrap())
            .collect();
        assert_eq!(levels, [20., 50.]);
    }
}

fn recorded_measure(f: &Fixture, body: &str) -> f64 {
    let card = format!(".meas tran m {body}");
    let args = ["wave", "meas", "cosim.zwf", "--meas", &card];
    let report = f.success(&args);
    assert_eq!(report, f.success(&[&args[..], &["--no-prune"]].concat()));
    report
        .split_once(r#""m":"#)
        .unwrap()
        .1
        .split('}')
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

#[test]
fn wave_meas_tracks_cosim_pin_jumps_and_analog_crossings() {
    let f = Fixture::new();
    fs::write(
        f.0.join("ramp.sp"),
        "ramp into an a2d pin; the threshold (2/3 V) is crossed at 500 ns
Vin in 0 PWL(0 0 750n 1)
Vdd vdd 0 1
R1 in 0 1k
.tran 100n 1u
.end
",
    )
    .unwrap();
    fs::write(
        f.0.join("d.sv"),
        "`timescale 1ps/1ps\nmodule dut(input wire cmp); endmodule\n",
    )
    .unwrap();
    fs::write(
        f.0.join("p.json"),
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},
 "ports":{"a2d":[{"port":"cmp","node":"in"}]}}}"#,
    )
    .unwrap();
    let results = ["1", "4", "8"].map(|workers| {
        f.success(&[
            "cosim",
            "ramp.sp",
            "d.sv",
            "--top",
            "dut",
            "--connect",
            "p.json",
            "--probe",
            "v(in)",
            "--threads",
            workers,
        ]);
        let values = [
            ("when d(cmp)=0.5 rise=1", 500e-9),
            ("avg d(cmp)", 0.5),
            ("max d(cmp)", 1.),
            (
                "trig d(cmp) val=0.5 rise=1 targ v(in) val=0.9 rise=1",
                175e-9,
            ),
            ("find v(in) when d(cmp)=0.5 rise=1", 2. / 3.),
            ("when v(in)=0.5 rise=1", 375e-9),
        ]
        .map(|(card, expected)| {
            let value = recorded_measure(&f, card);
            assert!(
                (value - expected).abs() <= 1e-12 * expected,
                "{card}: {value}"
            );
            value.to_bits()
        });
        (values, fs::read(f.0.join("cosim.zwf")).unwrap())
    });
    assert_eq!(results[0], results[1]);
    assert_eq!(results[0], results[2]);
}

#[test]
fn wave_meas_preserves_digital_bit_case_and_both_limits() {
    let f = Fixture::new();
    let mut wave = zams_cli::zwf::Writer::new(
        fs::File::create(f.0.join("cosim.zwf")).unwrap(),
        &["time_s".into(), "d(Bus[3])".into(), "v(in)".into()],
    )
    .unwrap();
    for row in [[0., 1., 0.5], [1., 1., 0.5], [1., 0., 0.5], [4., 0., 0.5]] {
        wave.row(&row).unwrap();
    }
    wave.finish().unwrap();
    assert_eq!(recorded_measure(&f, "avg d(Bus[3])"), 0.25);
    assert_eq!(recorded_measure(&f, "when D(Bus[3])=0.5 fall=1"), 1.);
    assert_eq!(recorded_measure(&f, "when v(in)=d(Bus[3]) rise=1"), 1.);
    assert_eq!(
        f.run(&[
            "wave",
            "meas",
            "cosim.zwf",
            "--meas",
            "tran x max d(bus[3])"
        ])
        .status
        .code(),
        Some(3)
    );
}

#[test]
fn noise_sensitivity_and_compat_locate_bipolar_refusals() {
    let f = Fixture::new();
    let bjt = "common-emitter stage
Vcc vcc 0 12
Vin in 0 dc 0 ac 1
Cin in b 10u
R1 vcc b 47k
R2 b 0 10k
Rc vcc c 4.7k
Re e 0 1k
Ce e 0 100u
Q1 c b e qn
.model qn npn(is=1e-14 bf=200 vaf=100)
.ac dec 5 10 10meg
.end
";
    let jfet = bjt.replace("Q1 c b e qn", "J1 c b e jn").replace(
        "qn npn(is=1e-14 bf=200 vaf=100)",
        "jn njf(vto=-2 beta=1m lambda=.01)",
    );
    for (deck, reason) in [
        (bjt.to_owned(), "BJT_UNSUPPORTED element=q1"),
        (
            bjt.replace("bf=200", "ptf=0 bf=200"),
            "BJT_UNSUPPORTED element=q1",
        ),
        (
            bjt.replace("bf=200", "ptf=5 tf=100p bf=200"),
            "BJT_PTF_UNSUPPORTED element=q1",
        ),
        (jfet, "JFET_UNSUPPORTED element=j1"),
    ] {
        fs::write(f.0.join("amp.sp"), deck).unwrap();
        let noise = [
            "noise", "amp.sp", "--source", "vin", "--probe", "v(c)", "--start", "10k",
        ];
        let expected = format!("amp.sp:10: {reason} analysis=noise-sens");
        let compat = f.run(&["compat", "amp.sp", "--analysis", "noise-sens"]);
        assert_eq!(compat.status.code(), Some(3));
        assert!(
            String::from_utf8_lossy(&compat.stdout).contains(&expected),
            "{compat:?}"
        );
        for threads in ["1", "4", "8"] {
            let refusal = f
                .command(&noise)
                .args(["--sens", "--threads", threads])
                .output()
                .unwrap();
            assert_eq!(refusal.status.code(), Some(3));
            assert!(
                String::from_utf8_lossy(&refusal.stderr).contains(&expected),
                "{refusal:?}"
            );
        }
        assert!(f.deterministic_output(&noise).contains("output_psd"));
    }
}

#[test]
fn diagnostics_distinguish_source_columns_from_unlocated_time_options() {
    let f = Fixture::new();
    fs::write(f.0.join("bad.va"), "`include \"disciplines.vams\"\nmodule r1(a,b); inout a,b; electrical a,b;\nparameter real r=1k;\nanalog I(a,b) <+ V(a,b)/r\nendmodule\n").unwrap();
    fs::write(f.0.join("rc.sp"), "RC\nV1 in 0 DC 1 AC 1\nR1 in out 1k\nC1 out 0 1n\n.ac dec 2 1k 1meg\n.tran 10n 30u\n.end\n").unwrap();
    // A numeric suffix can be a real filename on Unix, but here it is the line.
    #[cfg(unix)]
    fs::write(f.0.join("bad.va:5"), "unrelated").unwrap();
    let run = f.run(&[
        "op",
        "rc.sp",
        "--typed-vams",
        "bad.va",
        "--top",
        "r1",
        "--json",
    ]);
    assert_eq!(run.status.code(), Some(3));
    let report = json::parse(std::str::from_utf8(&run.stdout).unwrap());
    let d = &report["diagnostics"].array()[0];
    assert!(d["file"].string().ends_with("bad.va"));
    assert_eq!(d["line"].number(), 5.);
    let run = f.run(&[
        "sim",
        "rc.sp",
        "--probe",
        "v(out)",
        "--actimes",
        "4u,4u",
        "--json",
    ]);
    assert_eq!(run.status.code(), Some(3));
    let report = json::parse(std::str::from_utf8(&run.stdout).unwrap());
    let d = &report["diagnostics"].array()[0];
    assert_eq!(d["code"].string(), "ACTIMES_INVALID_RANGE");
    assert!(matches!(d["line"], json::Json::Null));
    assert!(!String::from_utf8_lossy(&run.stderr).contains(":0:"));
}

#[test]
fn unsupported_vams_event_reports_its_source_coordinate() {
    let f = Fixture::new();
    fs::write(f.0.join("op.sp"), "event\nV1 in 0 1\n.end\n").unwrap();
    fs::write(f.0.join("UNSUPPORTED_VAMS model.va"), "unrelated").unwrap();
    fs::write(
        f.0.join("model.va"),
        "module m(inout electrical in,out);
real x;
analog begin
  @(above(V(in)-0.5)) x=x+V(in);
  V(out)<+x;
end endmodule",
    )
    .unwrap();
    let out = f.run(&["op", "op.sp", "--typed-vams", "model.va", "--json"]);
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let d = &report["diagnostics"].array()[0];
    assert!(d["message"].string().contains("construct=above"), "{d:?}");
    assert_eq!(d["file"].string(), "model.va");
    assert_eq!(d["line"].number(), 4.);
}

fn verify_artifacts(f: &Fixture, output: &str, names: &[&str]) {
    let report = json::parse(output);
    let entries = report["artifacts"].array();
    assert_eq!(entries.len(), names.len(), "{entries:?}");
    for name in names {
        let path = zams_api::clean_canonicalize(&f.0.join(name)).unwrap();
        let entry = entries
            .iter()
            .find(|e| zams_api::clean_canonicalize(&f.0.join(e["path"].string())).unwrap() == path)
            .unwrap_or_else(|| panic!("missing {name} in {entries:?}"));
        assert_eq!(entry["format"].string(), path.extension().unwrap());
        assert_eq!(
            entry["bytes"].number(),
            path.metadata().unwrap().len() as f64
        );
        assert_eq!(
            entry["sha256"].string(),
            zams_cli::pdk_install::sha256_file(&path).unwrap()
        );
        assert!(matches!(entry["complete"], json::Json::True));
    }
}

#[test]
fn startup_failure_preserves_campaign_manifest() {
    let f = Fixture::new();
    fs::create_dir(f.0.join("camp")).unwrap();
    let manifest = "camp/campaign.json";
    fs::write(f.0.join(manifest), "original").unwrap();
    let out = f.run(&[
        "--spiceinit",
        "missing.init",
        "study",
        "mc",
        "--campaign",
        "camp",
        "--resume",
        "-o",
        manifest,
    ]);
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr).contains("--spiceinit missing.init"));
    assert_eq!(fs::read(f.0.join(manifest)).unwrap(), b"original");
}

#[test]
fn missing_spiceinit_operand_preserves_merge_manifest() {
    let f = Fixture::new();
    fs::create_dir(f.0.join("camp")).unwrap();
    let manifest = "camp/campaign.json";
    fs::write(f.0.join(manifest), "original").unwrap();
    let out = f.run(&[
        "--spiceinit",
        "--json",
        "study",
        "mc",
        "--merge-shards",
        "camp",
        "-o",
        manifest,
    ]);
    assert_eq!(fs::read(f.0.join(manifest)).unwrap(), b"original");
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["command"].string(), "study");
    let diagnostic = &report["diagnostics"].array()[0];
    assert_eq!(diagnostic["code"].string(), "USAGE");
    assert!(diagnostic["message"].string().contains("--spiceinit"));
}

#[test]
fn merge_shards_preserves_campaign_manifest() {
    let f = Fixture::new();
    fs::create_dir(f.0.join("camp")).unwrap();
    let manifest = "camp/campaign.json";
    fs::write(f.0.join(manifest), "original").unwrap();
    let out = f.run(&["study", "mc", "--merge-shards", "camp", "-o", manifest]);
    assert_eq!(fs::read(f.0.join(manifest)).unwrap(), b"original");
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr).contains("output would overwrite input"));
}

#[test]
fn merge_shards_protects_manifests_from_file_and_parent_operands() {
    let f = Fixture::new();
    fs::create_dir(f.0.join("camp")).unwrap();
    fs::write(f.0.join("camp/shard.json"), "{}").unwrap();
    let manifest = "camp/campaign.json";
    fs::write(f.0.join(manifest), "original").unwrap();
    for parts in [
        &["camp/shard.json", "-o", manifest][..],
        &[".", "-o", manifest],
        &["-o", manifest, "camp/shard.json"],
        &["missing", "camp/shard.json", "-o", manifest],
    ] {
        for prefix in [&[][..], &["--spiceinit", "missing.init"]] {
            let out = f.run(&[prefix, &["study", "mc", "--merge-shards"], parts].concat());
            assert_eq!(
                fs::read(f.0.join(manifest)).unwrap(),
                b"original",
                "{out:?}"
            );
            assert_eq!(out.status.code(), Some(2), "{out:?}");
            let cause = if prefix.is_empty() {
                "output would overwrite input"
            } else {
                "--spiceinit missing.init"
            };
            assert!(
                String::from_utf8_lossy(&out.stderr).contains(cause),
                "{out:?}"
            );
        }
    }
}

#[test]
fn op_profile_cannot_share_a_report_destination() {
    let f = Fixture::new();
    fs::write(f.0.join("op.sp"), "OP\nV1 in 0 1\nR1 in 0 1k\n.end\n").unwrap();
    for (profile, report) in [
        ("--profile=out.json", "out.json"),
        ("--profile=./out.csv", "out.csv"),
    ] {
        let out = f.run(&["op", "op.sp", profile, "-o", report, "--json"]);
        assert_eq!(out.status.code(), Some(6), "{out:?}");
        assert!(!f.0.join(report).exists());
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "OUTPUT");
        assert!(doc["artifacts"].array().is_empty());
    }
}

#[test]
fn campaign_and_profile_artifacts_match_published_files() {
    let f = Fixture::new();
    fs::write(
        f.0.join("rc.sp"),
        "RC\nV1 in 0 1\nR1 in out 1k\nC1 out 0 1n\n.tran 10n 2u\n.dc V1 0 1 0.5\n.end\n",
    )
    .unwrap();
    let mut args = vec![
        "study",
        "mc",
        "--netlist",
        "rc.sp",
        "--analysis",
        "dc",
        "--probe",
        "v(out)",
        "--runs",
        "4",
        "--seed",
        "1",
        "--campaign",
        "camp",
        "--json",
    ];
    for resume in [false, true] {
        if resume {
            args.push("--resume");
        }
        verify_artifacts(
            &f,
            &f.success(&args),
            &[
                "camp/campaign.json",
                "camp/trials.zlg",
                "camp/report.csv",
                "camp/report.json",
            ],
        );
    }
    // Even an early usage error can publish a JSON envelope.
    for name in ["campaign.json", "report.json", "shard.json"] {
        let path = format!("camp/./{name}");
        let before = fs::read(f.0.join(&path)).ok();
        for extra in [&[][..], &["--json"]] {
            let out = f
                .command(&args)
                .args(["-o", &path])
                .args(extra)
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(2), "{out:?}");
            assert_eq!(fs::read(f.0.join(&path)).ok(), before);
        }
    }
    f.success(&args);
    verify_artifacts(
        &f,
        &f.success(&[
            "sim",
            "rc.sp",
            "--profile=prof.json",
            "--raw-out",
            "z.raw",
            "--json",
        ]),
        &["prof.json", "z.raw"],
    );
}

#[test]
fn cosim_saved_checkpoint_has_its_own_digest() {
    if ["iverilog", "vvp"]
        .iter()
        .any(|tool| Command::new(tool).arg("-V").output().is_err())
    {
        return;
    }
    let f = Fixture::new();
    fs::write(
        f.0.join("dut.sp"),
        "plant\nVdd vdd 0 1\nRq q 0 1k\n.tran 1p 50p\n.end\n",
    )
    .unwrap();
    fs::write(f.0.join("dut.sv"), "`timescale 1ps/1ps\nmodule dut(output reg q); initial begin q = 0; #20 q = 1; end endmodule\n").unwrap();
    fs::write(f.0.join("map.json"), r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#).unwrap();
    let out = f.success(&[
        "cosim",
        "dut.sp",
        "dut.sv",
        "--top",
        "dut",
        "--connect",
        "map.json",
        "--digital-backend",
        "icarus",
        "--save-state",
        "co.ckp",
        "--save-at",
        "20ps",
        "--json",
    ]);
    verify_artifacts(&f, &out, &["cosim.zwf", "cosim.events", "co.ckp"]);
}

#[test]
fn study_equiv_reports_causes_and_continues_after_unreadable_corners() {
    let f = Fixture::new();
    fs::write(
        f.0.join("rc.sp"),
        "RC\nV1 in 0 1\nR1 in out 1k\nC1 out 0 1p\n.tran 1n 20n\n.end\n",
    )
    .unwrap();
    for (probe, file) in [("v(out)", "a.zwf"), ("v(out),v(in)", "two.zwf")] {
        f.success(&["sim", "rc.sp", "--probe", probe, "-o", file]);
    }
    fs::write(f.0.join("m.json"), r#"{"corners":[{"name":"ss","a":"a.zwf","b":"gone.zwf"},{"name":"tt","a":"a.zwf","b":"a.zwf"}]}"#).unwrap();
    let run = |args: &[&str]| {
        let out = f
            .command(&[
                "study",
                "equiv",
                "--epsilon-v",
                "1m",
                "--delta-t",
                "1p",
                "--glitch-min-width",
                "1p",
                "--glitch-min-amp",
                "1m",
            ])
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        out
    };
    for (args, cause) in [
        (&["--pvt", "gone.json"][..], "gone.json"),
        (&["--a", "a.zwf", "--b", "gone.zwf"], "gone.zwf"),
        (&["--rnm_side", "a"], "--rnm_side"),
        (&["--a", "a.zwf", "--b", "two.zwf"], "one voltage signal"),
        (
            &[
                "--a",
                "a.zwf",
                "--b",
                "a.zwf",
                "--autonomous",
                "metrics-only",
            ],
            "three rising",
        ),
        (&["--pvt", "m.json"], "corner ss: gone.zwf"),
    ] {
        let out = run(&[args, &["--json"]].concat());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(cause),
            "{out:?}"
        );
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert!(report["diagnostics"].array()[0]["message"]
            .string()
            .contains(cause));
        let study = &report["summary"]["study_equiv"];
        assert_eq!(study["reason_code"].string(), "TUBE_USAGE_INVALID");
        if args == ["--pvt", "m.json"] {
            assert_eq!(study["pvt_summary"]["inconclusive"].number(), 1.);
            assert_eq!(study["corners"].array()[1]["reason_code"].string(), "PASS");
        }
    }
    let out = run(&["--a", "a.zwf", "--b", "gone.zwf"]);
    assert!(String::from_utf8_lossy(&out.stderr).contains("gone.zwf"));
    assert!(String::from_utf8_lossy(&out.stdout).contains("TUBE_USAGE_INVALID"));
}

#[test]
fn check_transports_large_default_and_golden_probe_lists_without_argv_limits() {
    use std::fmt::Write as _;
    let f = Fixture::new();
    let mut deck = String::from("wide\nV1 in 0 1\n");
    let mut header = String::from("time_s");
    let mut row = String::from("1e-9");
    let prefix = "hierarchy.".repeat(18);
    for i in 0..750 {
        writeln!(deck, "R{i} in {prefix}{i} 1k").unwrap();
        write!(header, ",v({prefix}{i})").unwrap();
        row.push_str(",1");
    }
    assert!(header.len() > 131072);
    deck.push_str(".tran 1n 1n\n.end\n");
    fs::write(f.0.join("wide.sp"), deck).unwrap();
    fs::write(f.0.join("ref.csv"), format!("{header}\n{row}\n")).unwrap();
    let smoke = f.success(&["check", "--netlist", "wide.sp"]);
    assert!(smoke.starts_with("COMPLETED"), "{smoke}");
    let checked = f.success(&["check", "--netlist", "wide.sp", "--golden-csv", "ref.csv"]);
    assert!(checked.starts_with("PASS"), "{checked}");
}

#[test]
fn leading_spiceinit_preserves_study_json_corners() {
    let f = Fixture::new();
    fs::write(f.0.join("empty.init"), "").unwrap();
    fs::write(
        f.0.join("rc.sp"),
        "RC\nV1 in 0 1\nR1 in 0 1k\n.tran 1n 4n\n.end\n",
    )
    .unwrap();
    let output = f.success(&[
        "--spiceinit",
        "empty.init",
        "study",
        "sim",
        "--corner",
        "tt=rc.sp",
        "--probe",
        "v(in)",
        "--json",
    ]);
    let report = json::parse(&output);
    assert_eq!(report["command"].string(), "study");
    assert_eq!(report["runs"].array()[0]["corner"].string(), "tt");
}

#[test]
fn study_output_preflight_identifies_missing_corner_deck() {
    let f = Fixture::new();
    let out = f.run(&[
        "study",
        "sim",
        "--corner",
        "ss=missing.sp",
        "--raw-out",
        "ss.raw",
        "--json",
    ]);
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let diagnostic = &report["diagnostics"].array()[0];
    assert_eq!(diagnostic["code"].string(), "INPUT");
    assert_eq!(diagnostic["corner"].string(), "ss");
    assert!(diagnostic["message"].string().contains("missing.sp"));
    assert!(!f.0.join("ss.raw").exists());
}

#[test]
fn study_output_preflight_identifies_deferred_corner_errors() {
    let f = Fixture::new();
    for (cards, cause) in [
        (".if 1\nX1 in 0 missing_cell\n.endif", "missing_cell"),
        (
            ".subckt bad a a\n.ends\n.if 1\nR1 in 0 1k\n.endif",
            "duplicate formal pin",
        ),
    ] {
        fs::write(
            f.0.join("bad.sp"),
            format!("corner\nV1 in 0 1\n{cards}\n.tran 1n 4n\n.end\n"),
        )
        .unwrap();
        let out = f.run(&[
            "study",
            "sim",
            "--corner",
            "ss=bad.sp",
            "--raw-out",
            "ss.raw",
            "--json",
        ]);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let diagnostic = &report["diagnostics"].array()[0];
        assert_eq!(diagnostic["code"].string(), "INPUT");
        assert_eq!(diagnostic["corner"].string(), "ss");
        assert!(diagnostic["message"].string().contains(cause));
        assert!(!f.0.join("ss.raw").exists());
    }
}

#[test]
fn study_op_probe_errors_identify_the_corner_with_and_without_pruning() {
    let f = Fixture::new();
    fs::write(
        f.0.join("op.sp"),
        "divider\n.param supply=1\nV1 in 0 {supply}\nR1 in 0 1k\n.end\n",
    )
    .unwrap();
    for extra in [&["--set", "supply=1,2", "--prune"][..], &[]] {
        let out = f
            .command(&[
                "study",
                "sim",
                "--analysis",
                "op",
                "--corner",
                "a=op.sp",
                "--probe",
                "v(zz)",
                "--json",
            ])
            .args(extra)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let d = &report["diagnostics"].array()[0];
        assert_eq!(d["code"].string(), "INPUT");
        assert_eq!(d["corner"].string(), "a");
        assert!(d["message"].string().contains("zz"));
    }
}

#[test]
fn study_pss_unknown_probe_is_an_input_error() {
    let f = Fixture::new();
    fs::write(
        f.0.join("rc.sp"),
        "RC\nVctrl in 0 1\nR1 in out 1k\nC1 out 0 1n\n.tran 10n 2u\n.end\n",
    )
    .unwrap();
    let out = f.run(&[
        "study",
        "pss",
        "--corner",
        "tt=rc.sp",
        "--vctrl",
        "1,2",
        "--probe",
        "v(missing)",
        "--json",
    ]);
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let diagnostic = &report["diagnostics"].array()[0];
    assert_eq!(diagnostic["code"].string(), "INPUT");
    let message = diagnostic["message"].string();
    assert!(message.contains("corner tt") && message.contains("Vctrl=1 V"));
    assert!(message.contains("v(missing)"));
}

#[test]
fn autonomous_shooting_start_at_or_after_stop_is_usage() {
    let f = Fixture::new();
    fs::write(
        f.0.join("rc.sp"),
        "RC\nVctrl in 0 1\nR1 in out 1k\nC1 out 0 1n\n.tran 10n 2u\n.end\n",
    )
    .unwrap();
    for (args, start) in [
        (&["pss", "rc.sp", "--autonomous"][..], "2u"),
        (&["pss", "rc.sp", "--autonomous"], "3u"),
        (
            &["study", "pss", "--corner", "tt=rc.sp", "--vctrl", "1,2"],
            "2u",
        ),
    ] {
        let out = f.run(&[args, &["--probe", "v(out)", "--start", start, "--json"]].concat());
        assert_eq!(out.status.code(), Some(2), "{out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let diagnostic = &report["diagnostics"].array()[0];
        assert_eq!(diagnostic["code"].string(), "USAGE");
        assert!(diagnostic["message"].string().contains("--start"));
    }
}

#[test]
fn forced_shooting_invalid_newton_limit_is_usage() {
    let f = Fixture::new();
    fs::write(
        f.0.join("rc.sp"),
        "RC\nV1 in 0 1\nR1 in out 1k\nC1 out 0 1n\n.tran 10n 2u\n.end\n",
    )
    .unwrap();
    let out = f.run(&[
        "pss",
        "rc.sp",
        "--period",
        "1u",
        "--probe",
        "v(out)",
        "--max-newton",
        "invalid",
        "--json",
    ]);
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["diagnostics"].array()[0]["code"].string(), "USAGE");
}

#[test]
fn cli_input_errors_keep_their_class_across_analysis_boundaries() {
    let f = Fixture::new();
    let op = "divider\n.param rr=1k\nV1 in 0 DC 1 AC 1 PULSE(0 1 0 1n 1n 5u 10u)\nR1 in out {rr}\nC1 out 0 1n\nR2 out 0 1k\n";
    fs::write(f.0.join("op.sp"), format!("{op}.end\n")).unwrap();
    fs::write(f.0.join("rc.sp"), format!("{op}.tran 0.1u 10u\n.end\n")).unwrap();
    fs::write(
        f.0.join("bad.va"),
        "module r1(a,b); inout a,b; electrical a,b;\nanalog I(a,b) <+ V(a,b)\nendmodule\n",
    )
    .unwrap();
    for args in [
        &[
            "study",
            "sim",
            "--analysis",
            "op",
            "--corner",
            "a=op.sp",
            "--probe",
            "v(zz)",
        ][..],
        &[
            "study",
            "sim",
            "--analysis",
            "op",
            "--corner",
            "a=rc.sp",
            "--probe",
            "v(out)",
        ],
        &["osc", "rc.sp", "--probe", "v(zz)"],
        &[
            "yield", "op.sp", "--node", "zz", "--vary", "rr=50", "--lower", "0.4",
        ],
        &[
            "opt",
            "op.sp",
            "--param",
            "rr=500:3k",
            "--objective",
            "v(zz)=0.6",
        ],
        &["check", "--osdi-audit", "missing.sp"],
        &[
            "opt",
            "missing.sp",
            "--param",
            "rr=500:3k",
            "--objective",
            "v(out)=0.6",
        ],
        &["delta", "rc.sp", "missing.sp"],
        &["pss", "rc.sp", "--period", "10u", "--probe", "v(zz)"],
        &["pss", "op.sp", "--period", "10u", "--probe", "v(out)"],
        &[
            "pss",
            "rc.sp",
            "--period",
            "10u",
            "--probe",
            "v(out)",
            "--pac",
            "--source",
            "Vnope",
            "--frequency",
            "1k",
        ],
        &["pdk", "compile", "bad.va"],
    ] {
        let out = f.command(args).arg("--json").output().unwrap();
        assert_eq!(out.status.code(), Some(3), "{args:?} {out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(report["exit_code"].number(), 3.);
        assert_eq!(
            report["diagnostics"].array()[0]["code"].string(),
            "INPUT",
            "{args:?}"
        );
    }
}

#[test]
fn output_failures_in_cosim_setup_and_scope_are_exit_six() {
    let f = Fixture::new();
    let run = f.run(&["cosim", "--save-state", "bench.sp/state.ckp", "--json"]);
    assert_eq!(run.status.code(), Some(6), "{run:?}");
    let doc = json::parse(std::str::from_utf8(&run.stdout).unwrap());
    assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "OUTPUT");
    assert!(doc["artifacts"].array().is_empty());
    #[cfg(target_os = "linux")]
    {
        fs::write(f.0.join("rc.sp"), "RC\nV1 in 0 1\nR1 in 0 1k\n.end\n").unwrap();
        let full = fs::OpenOptions::new()
            .write(true)
            .open("/dev/full")
            .unwrap();
        let out = f
            .command(&["check", "scope", "rc.sp"])
            .stdout(full)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(6), "{out:?}");
    }
}

#[test]
fn ltspice_sine_matches_sin_for_voltage_and_current_sources() {
    let f = Fixture::new();
    let path = f.0.join("sine.net");
    let deck = "* LTspice netlist
.param freq=1k
.func twice(x) {2*x}
V1 sine 0 SINE(0 1 {twice(freq)}) AC 1
I1 0 out sInE (0 1m 1k)
R1 out 0 1k
.tran 10u 2m
.print tran v(sine) v(out)
.end
";
    let args = ["sim", "--netlist", "sine.net", "--threads", "1"];
    fs::write(&path, deck).unwrap();
    let waveform = f.success(&args);
    f.success(&["compat", "sine.net"]);
    fs::write(&path, deck.replace("SINE", "SIN").replace("sInE", "sin")).unwrap();
    assert_eq!(waveform, f.success(&args));
    fs::write(
        &path,
        deck.replace(".tran 10u 2m\n.print tran v(sine) v(out)", ".op"),
    )
    .unwrap();
    f.success(&["sine.net"]);
    fs::write(&path, deck.replace("0 1 {twice(freq)}", "0 1 1k 0 0 0 2")).unwrap();
    let bad = f.run(&args);
    assert_eq!(bad.status.code(), Some(3), "{bad:?}");
    assert!(
        String::from_utf8_lossy(&bad.stderr).contains("2 to 6 finite sin parameters"),
        "{bad:?}"
    );
}

#[test]
fn dc_sine_function_preserves_scalar_value() {
    let f = Fixture::new();
    for (definition, call) in [
        ("sine(a,b) {a+b}", "sine(2,3)"),
        ("sine(x) {x+4}", "sine(2 -1)"),
    ] {
        let deck = format!(
            "* scalar source
.func {definition}
V1 out 0 DC {call}
R1 out 0 1k
.tran 1n 2n
.end"
        );
        fs::write(f.0.join("sine.sp"), deck).unwrap();
        let csv = f.success(&["sim", "--netlist", "sine.sp", "--probe", "v(out)"]);
        let values: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap())
            .collect();
        assert_eq!(values, [5., 5.], "{call}");
    }
}

#[test]
fn ltspice_sine_matches_sin_after_frequency_function_expansion() {
    let f = Fixture::new();
    let simulate = |source: &str| {
        let deck = format!(
            "* computed frequency
{source}
R1 out 0 1k
.tran 250u 1m
.end"
        );
        fs::write(f.0.join("sine.sp"), deck).unwrap();
        f.success(&["sim", "--netlist", "sine.sp", "--probe", "v(out)"])
    };
    assert_eq!(
        simulate(".func add(a,b) {a+b}\nV1 out 0 SINE(0 1 {add(500,500)})"),
        simulate("V1 out 0 SIN(0 1 1000)")
    );
}

#[test]
fn ltspice_sine_matches_sin_after_bare_dc() {
    let f = Fixture::new();
    let simulate = |wave: &str| {
        let deck = format!(
            "* omitted DC value
V1 in 0 DC {wave}(0 1 1k)
R1 in 0 1k
.tran 250u 1m
.end"
        );
        fs::write(f.0.join("sine.sp"), deck).unwrap();
        f.success(&["sim", "--netlist", "sine.sp", "--probe", "v(in)"])
    };
    assert_eq!(simulate("SIN"), simulate("SINE"));
}

#[test]
fn erc_accepts_equal_differences_but_reports_real_excesses() {
    let f = Fixture::new();
    let check = |deck: &str, rule: &str, options: &[&str], exit| {
        fs::write(f.0.join("erc.sp"), deck).unwrap();
        let run = f
            .command(&["check", "--erc", "erc.sp", "--rules", rule])
            .args(options)
            .output()
            .unwrap();
        assert_eq!(run.status.code(), Some(exit), "{deck} {options:?} {run:?}");
    };
    for (vdd, input, threshold, exit) in [
        ("1.8", "1.4", "0.4", 0),
        ("1.8", "1.39999999", "0.4", 1),
        ("2", "1.5", "0.5", 0),
        ("2", "1.4999999999999964", "0.5", 1),
        // The rounded drop equals the limit, but TwoDiff retains the excess.
        ("1", "0.49999999999999994", "0.5", 1),
    ] {
        check(
            &format!(
                "low input high
.model n nmos level=1 vto=0.4 kp=200u
.model p pmos level=1 vto=-{threshold} kp=80u
vdd vdd 0 {vdd}
vin in 0 {input}
mp out in vdd vdd p w=1u l=1u
mn out in 0 0 n w=1u l=1u
.op
.end"
            ),
            "level_shifter",
            &[],
            exit,
        );
    }
    for (bulk, exit) in [("1.5", 0), ("1.50000001", 1)] {
        check(
            &format!(
                "body junction
.model n nmos level=1 vto=0.4 kp=200u
vdd vdd 0 1.8
vs s 0 1.2
vb b 0 {bulk}
vg g 0 0
mn vdd g s b n w=1u l=1u
.op
.end"
            ),
            "bulk_diode",
            &[],
            exit,
        );
    }
    let ramp = "linear ramp
v1 in 0 pulse(0 1.2 1n 2.5n 2.5n 30n 100n)
r1 in 0 1k
.tran 0.1n 80n
.end";
    check(ramp, "slew", &["--slew-min", "2n", "--slew-max", "2n"], 0);
    check(ramp, "slew", &["--slew-min", "2.0000001n"], 1);
    check(ramp, "slew", &["--slew-max", "1.9999999n"], 1);
    let jump = "instantaneous edge
V1 in 0 PWL(0 0 10 0 10 1 11 1)
R1 in 0 1k
.tran 1 11
.end";
    check(jump, "slew", &["--t-min", "1", "--slew-min", "0"], 0);
    check(jump, "slew", &["--t-min", "1", "--slew-min", "1f"], 1);
}

#[test]
fn driven_pnoise_switch_guidance_matches_compat_and_preserves_event_pss() {
    let f = Fixture::new();
    let path = f.0.join("switch.sp");
    let deck = "track and hold
Vin in 0 dc 0
Vck ck 0 PULSE(0 1 100n 20n 20n 400n 1u)
S1 in out ck 0 sw1
.model sw1 sw(ron=1k roff=1g vt=0.5)
C1 out 0 1p
.tran 1n 5u
.end";
    let pss = [
        "pss",
        "--netlist",
        "switch.sp",
        "--period",
        "1u",
        "--probe",
        "v(out)",
        "--threads",
        "1",
    ];
    let mut noise = pss.to_vec();
    noise.extend(["--pnoise", "--frequency", "10k", "--readout", "sampled"]);
    for (element, text) in [
        ("s1", deck.to_owned()),
        (
            "w1",
            deck.replace("S1 in out ck 0", "Vs ck c2 0\nRc c2 0 1meg\nW1 in out Vs")
                .replace(" sw(", " csw(")
                .replace("vt=0.5", "it=0.5u"),
        ),
    ] {
        fs::write(&path, text).unwrap();
        let run = f.run(&noise);
        assert_eq!(run.status.code(), Some(3), "{run:?}");
        let compat = f.run(&[
            "compat",
            "switch.sp",
            "--analysis",
            "pnoise",
            "--period",
            "1u",
        ]);
        assert!(!compat.status.success());
        for message in [&run.stderr, &compat.stdout] {
            let text = String::from_utf8_lossy(message);
            assert!(
                text.contains(&format!(
                    "SWITCH_UNSUPPORTED element={element} analysis=pnoise"
                )),
                "{text}"
            );
            assert!(
                text.contains("driven PNoise")
                    && text.contains("behavioral resistor")
                    && !text.contains("--poincare"),
                "{text}"
            );
        }
    }
    fs::write(&path, deck).unwrap();
    let run = f.run(&pss);
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("pss --poincare"),
        "{run:?}"
    );
    let invalid = f.command(&noise).arg("--poincare").output().unwrap();
    assert_eq!(invalid.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("driven PNoise"));
    let help = f.success(&["pss", "--pnoise", "--help"]);
    assert!(help.contains("Driven PNoise does not support S/W switches"));
}
