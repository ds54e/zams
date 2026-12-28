//! Stage B deck regressions. Run the workspace CLI through Cargo because the
//! solver crate cannot depend on its front end. Cargo selects the current
//! target directory and toolchain, even on a clean checkout.
use std::{fs, path::PathBuf, process::Command};

#[path = "../../../zams-cli/tests/support/test_dir.rs"]
mod test_dir;

struct Case(PathBuf);
impl Case {
    fn new(files: &[(&str, &str)]) -> Self {
        let dir = test_dir::create("zams-solve11");
        for (name, text) in files {
            fs::write(dir.join(name), text).unwrap();
        }
        Self(dir)
    }

    fn invoke(&self, args: &[&str]) -> std::process::Output {
        Command::new(env!("CARGO"))
            .current_dir(&self.0)
            .args(["run", "--quiet", "--offline", "--locked", "--manifest-path"])
            .arg(PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-cli/Cargo.toml"))
            .args(["--bin", "zams", "--"])
            .args(args)
            .output()
            .unwrap()
    }

    fn run(&self, args: &[&str]) -> (String, String) {
        let out = self.invoke(args);
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{args:?}: {err}");
        (String::from_utf8(out.stdout).unwrap(), err)
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn num(s: &str) -> f64 {
    s.parse().unwrap()
}

fn finite_difference(case: &Case, file: &str, sweep: &str, span: f64) -> f64 {
    let (text, _) = case.run(&["sim", file, "--set", sweep, "--probe", "v(out)"]);
    let endpoints: Vec<_> = text
        .lines()
        .skip(1)
        .filter_map(|row| {
            let mut fields = row.split(',').skip(1);
            (num(fields.next().unwrap()) == 1e-6).then(|| num(fields.next().unwrap()))
        })
        .collect();
    assert_eq!(endpoints.len(), 2);
    (endpoints[1] - endpoints[0]) / span
}

fn derivative(report: &str, axis: &str) -> f64 {
    let row = report.split_once(&format!("[\"{axis}\",")).unwrap().1;
    num(row.split(',').nth(1).unwrap())
}

#[test]
fn comparator_drives_capacitor_directly() {
    let case = Case::new(&[(
        "comparator.sp",
        "Comparator
Vc c 0 PULSE(0 1 1u 10n 10n 500n 2u)
B1 out 0 V={v(c)>0.5?2:0}
C1 out 0 100p
.tran 20n 2u
.end",
    )]);
    for method in ["trap", "gear", "be", "trbdf2"] {
        let run = |threads| {
            case.run(&[
                "sim",
                "comparator.sp",
                "--probe",
                "v(out)",
                "--method",
                method,
                "--threads",
                threads,
            ])
            .0
        };
        let csv = run("1");
        assert_eq!(csv, run("4"));
        let mut high = 0;
        for row in csv.lines().skip(1) {
            let (time, out) = row.split_once(',').unwrap();
            let on = (1.005e-6..1.515e-6).contains(&num(time));
            assert_eq!(num(out), if on { 2. } else { 0. }, "{method} {row}");
            high += usize::from(on);
        }
        assert_eq!(high, 25);
    }
}

#[test]
fn late_pwl_781() {
    let deck = r#"* RC test
.param rv=1k
V1 in 0 PWL(0 0 990n 0 1u 1)
R1 in out {rv}
C1 out 0 1n
.tran 100n 1u
.options reltol=1e-8 vntol=1e-10
.sens v(out)
.end
"#;
    // BE is first order and the perturbed decks choose slightly different
    // adaptive steps. Check both the rerun FD and the exact RC ramp limit.
    for (method, fd_tol, exact_tol) in [("trap", 2e-6, 1e-5), ("be", 1e-4, 2e-4)] {
        let deck = deck.replace(".options", &format!(".options method={method}"));
        let case = Case::new(&[("late.sp", &deck)]);
        let fd = finite_difference(&case, "late.sp", "rv=999,1001", 2.);
        for extra in [&[][..], &["--checkpoints", "5"]] {
            let mut args = vec!["sens", "late.sp", "--analysis", "tran", "--format", "json"];
            args.extend(extra);
            let d = derivative(&case.run(&args).0, "r1");
            assert!(
                (d / fd - 1.).abs() < fd_tol && (d / (-4.96679133e-6) - 1.).abs() < exact_tol,
                "{method} {extra:?}: {d} vs {fd}"
            );
        }
    }
}

#[test]
fn mos1_series_multiplier_783() {
    let deck = r#"* mos
.param mult=2
V1 in 0 PWL(0 0 1u 1)
V2 vdd 0 1
R1 vdd out 1k
C1 out 0 100p
M1 out in 0 0 nf w=10u l=1u m={mult}
.model nf nmos(level=1 vto=0.4 kp=100u rs=1000)
.tran 1u 1u 0 1n
.sens v(out)
.end
"#;
    for model in ["rs=1000", "rs=0", "rs=1000 rd=150 tox=10n cbd=1p cbs=2p"] {
        let case = Case::new(&[("multi.sp", &deck.replace("rs=1000", model))]);
        let fd = finite_difference(&case, "multi.sp", "mult=1.998,2.002", 0.004);
        let (report, _) = case.run(&[
            "sens",
            "multi.sp",
            "--analysis",
            "tran",
            "--checkpoints",
            "5",
            "--format",
            "json",
        ]);
        let d = derivative(&report, "m1.m");
        assert!((d / fd - 1.).abs() < 1e-5, "{model}: {d} vs {fd}");
    }
}

#[test]
fn zero_common_mode_786() {
    let case = Case::new(&[(
        "stb_diff_zero_cm.sp",
        r#"* Differential loop with DM gain = 100 and zero CM loop gain
Edm op_i on_i fbn fbp 100
Rdm1 op_i op 1k
Cdm1 op 0 1n
Rdm2 on_i on 1k
Cdm2 on 0 1n
Rcm on_i 0 1k
Vp op fbp DC 0
Vn on fbn DC 0
.stb Vp dec 5 1k 100k
.end
"#,
    )]);
    let (csv, _) = case.run(&[
        "stb",
        "--netlist",
        "stb_diff_zero_cm.sp",
        "--diff-probes",
        "Vp,Vn",
    ]);
    assert_eq!(csv.lines().count(), 12);
    for row in csv.lines().skip(1) {
        let v: Vec<_> = row.split(',').collect();
        assert!(num(v[3]) > 80. && num(v[11]) < 1e-15);
        assert_eq!(num(v[12]), 0.);
        assert_eq!(&v[13..17], [""; 4]);
    }
}

#[test]
fn escaped_spef_aggressor_787() {
    let case = Case::new(&[
        (
            "alias.sp",
            r#"* collision
.subckt tap i
R1 i out 1k
R2 out 0 1k
.ends
V1 in 0 1 ac 1
Xw in tap
R3 xw/out 0 1k
.sens v(xw.out) AC LIN 1 1meg 1meg
.end
"#,
        ),
        (
            "alias.spef",
            r#"*SPEF "IEEE 1481-1998"
*DESIGN "wire"
*DIVIDER /
*DELIMITER :
*BUS_DELIMITER [ ]
*T_UNIT 1 NS
*C_UNIT 1 PF
*R_UNIT 1 OHM
*L_UNIT 1 UH
*D_NET xw/out 100
*CAP
1 xw/out xw\/out 100
*END
*D_NET xw\/out 100
*CAP
1 xw\/out xw/out 100
*END
"#,
        ),
    ]);
    let (json, _) = case.run(&["sens", "alias.sp", "--spef", "--json"]);
    assert_eq!(json.matches(r#""kind":"C_cc""#).count(), 1);
    assert!(
        json.contains(r#""net":"xw/out""#) && json.contains(r#""aggressor_net":"xw\\/out""#),
        "{json}"
    );
    assert!(json.contains(r#""value":0.42972647"#) && json.contains(r#""nominal":0.0000000001"#));
}

#[test]
fn partial_decade_789() {
    let case = Case::new(&[
        (
            "decade.sp",
            r#"* wire
V1 in 0 dc 1 ac 1
R1 in out 1k
R2 out 0 1k
.sens v(out) AC DEC 2 1k 30k
.ac dec 2 1k 30k
.noise v(out) V1 dec 2 1k 30k
.end
"#,
        ),
        (
            "decade.spef",
            r#"*SPEF "IEEE 1481-1998"
*DESIGN "wire"
*DIVIDER /
*DELIMITER :
*BUS_DELIMITER [ ]
*T_UNIT 1 NS
*C_UNIT 1 PF
*R_UNIT 1 OHM
*L_UNIT 1 UH
*D_NET out 100
*CONN
*P out O
*CAP
1 out:1 100
*RES
1 out out:1 1000
*END
"#,
        ),
    ]);
    let (json, _) = case.run(&["sens", "decade.sp", "--spef", "--json", "--top", "1"]);
    let wires: Vec<_> = json
        .split("\"frequency_hz\":")
        .skip(1)
        .map(|s| num(s.split(',').next().unwrap()))
        .collect();
    let (plain, _) = case.run(&["sens", "decade.sp", "--format", "json", "--top-k", "1"]);
    let grid: Vec<_> = plain
        .split_once("\"rows\":")
        .unwrap()
        .1
        .split('[')
        .skip(2)
        .map(|s| num(s.split(',').next().unwrap()))
        .collect();
    assert_eq!(grid, wires);
    assert_eq!(grid.len(), 3);
    for (k, f) in grid.into_iter().enumerate() {
        assert!((f / (1e3 * 10f64.powf(k as f64 / 2.)) - 1.).abs() < 1e-14);
    }
}

#[test]
fn absdelay_noise_clock_794() {
    let case = Case::new(&[
        (
            "grid.sp",
            r#"* noisy delay
R1 src 0 1k
R2 out 0 1k
.tran 500n 5u
.print tran v(src) v(out)
.trannoise fmax=1meg seed=42
.meas tran s3 FIND v(src) AT=3u
.meas tran s35 FIND v(src) AT=3.5u
.end
"#,
        ),
        (
            "gain.va",
            r#"module delay(src, out);
input src;
output out;
electrical src, out;
analog begin
 I(out) <+ -0.001*absdelay(V(src), 500e-9);
end
endmodule
"#,
        ),
    ]);
    for ladder in ["sqrt2", "off"] {
        let args = [
            "sim",
            "grid.sp",
            "--step-ladder",
            ladder,
            "--probe",
            "v(src)",
        ];
        let (control, measure) = case.run(&args);
        let (delayed, other) = case.run(&[&args[..], &["--typed-vams", "gain.va"]].concat());
        assert_eq!(control.lines().count(), 11);
        assert_eq!(delayed, control);
        let samples = delayed.lines().skip(6);
        for (row, microvolts) in samples.zip([-1.261830972, 1.601845143, -1.313307174]) {
            let sample = num(row.split_once(',').unwrap().1);
            assert!((sample * 1e6 - microvolts).abs() < 1e-9);
        }
        for key in ["s3 = ", "s35 = "] {
            let reading = |s: &str| num(s.split_once(key).unwrap().1.lines().next().unwrap());
            assert_eq!(reading(&other), reading(&measure));
        }
    }
}

#[test]
fn exact_braced_seed_796() {
    let deck = |seed: &str| {
        format!(
            "* thermal
R1 o 0 1k
.tran 500n 1u
.trannoise fmax=1meg seed={seed}
.print tran v(o)
.end
"
        )
    };
    let mut streams = Vec::new();
    for seed in [
        9007199254740992,
        9007199254740993,
        9007199254740994,
        u64::MAX,
    ] {
        let case = Case::new(&[
            ("braced.sp", &deck(&format!("{{{seed}}}"))),
            ("literal.sp", &deck(&seed.to_string())),
        ]);
        let (samples, log) = case.run(&["sim", "braced.sp"]);
        assert!(log.contains(&format!("seed={seed} ")));
        assert_eq!(samples, case.run(&["sim", "literal.sp"]).0);
        assert!(!streams.contains(&samples));
        streams.push(samples);
    }
    let case = Case::new(&[("expr.sp", &deck("{9007199254740992+1}"))]);
    let out = case.invoke(&["sim", "expr.sp"]);
    assert!(!out.status.success());
    assert!(String::from_utf8(out.stderr)
        .unwrap()
        .contains("exactly representable"));
}

#[test]
fn cancelled_charge_798() {
    let case = Case::new(&[(
        "cancel.sp",
        r#"* Capacitive feedthrough
V1 in 0 SIN(1 1 250k 0 0 -90) AC 1
R1 in out 1k
Cneg in out -1n
Cload out 0 1n
.tran 100n 1u
.print tran v(out)
.ac lin 1 250k 250k
.end
"#,
    )]);
    for method in ["trap", "gear", "be", "trbdf2"] {
        for ladder in ["sqrt2", "off"] {
            let (csv, _) = case.run(&[
                "sim",
                "cancel.sp",
                "--method",
                method,
                "--step-ladder",
                ladder,
            ]);
            assert_eq!(csv.lines().count(), 11);
            let v = num(csv.lines().last().unwrap().split_once(',').unwrap().1);
            assert!(
                (v - (1. - std::f64::consts::FRAC_PI_2)).abs() < 1e-10,
                "{method} {ladder}: {v}"
            );
        }
    }
}

#[test]
fn mos1_power_attribution_801() {
    let case = Case::new(&[(
        "mos1_topk_noise.sp",
        r#"* MOS1 thermal and flicker noise --top-k attribution
.model NMOD NMOS(LEVEL=1 VTO=0.7 KP=100u LAMBDA=0.02 TOX=10n KF=1e-24 AF=1)
Vcc vcc 0 DC 5
Vgs vg 0 DC 1.5 AC 1
Rd vcc d 2k
M1 d vg 0 0 NMOD W=10u L=1u
.noise V(d) Vgs dec 2 1k 10k
.end
"#,
    )]);
    let (csv, _) = case.run(&[
        "noise",
        "--netlist",
        "mos1_topk_noise.sp",
        "--start",
        "1k",
        "--top-k",
        "5",
    ]);
    let rows: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|s| s.split(',').collect::<Vec<_>>())
        .collect();
    assert_eq!(rows.len(), 2);
    assert_eq!([rows[0][4], rows[1][4]], ["\"m1\"", "\"rd\""]);
    assert!(((num(rows[0][5]) + num(rows[1][5])) / num(rows[0][1]) - 1.).abs() < 1e-12);
}

// Closed-form power waves for the single line and the even/odd modes
// of the symmetric pair. The matched generator and load give Vout=S21/2.
use zams_solve::Complex64 as Z;
fn mode(f: f64, length: f64, l: f64, c: f64, skin: f64) -> (Z, Z) {
    let w = std::f64::consts::TAU * f;
    let loss = skin * f.sqrt();
    let z = Z::new(5. + loss, loss + w * l);
    let y = Z::new(1e-6, w * c);
    let sqrt = |a: Z| {
        let re = ((a.abs() + a.re) * 0.5).sqrt();
        if a.re >= 0. {
            Z::new(re, a.im / (2. * re))
        } else {
            let im = ((a.abs() - a.re) * 0.5).sqrt().copysign(a.im);
            Z::new(a.im / (2. * im), im)
        }
    };
    let g = sqrt(z * y) * length;
    let zc = sqrt(z / y);
    let (s, c) = g.im.sin_cos();
    let sinh = Z::new(g.re.sinh() * c, g.re.cosh() * s);
    let cosh = Z::new(g.re.cosh() * c, g.re.sinh() * s);
    let b = zc * sinh * (1. / 50.);
    let c = sinh / zc * 50.;
    let den = cosh * 2. + b + c;
    ((b - c) / den, Z::new(2., 0.) / den)
}

fn matrix(f: f64, length: f64, ports: usize) -> Vec<Z> {
    if ports == 2 {
        let (r, t) = mode(f, length, 300e-9, 120e-12, 1e-3);
        return vec![r, t, t, r];
    }
    let (re, te) = mode(f, length, 360e-9, 100e-12, 1.1e-3);
    let (ro, to) = mode(f, length, 240e-9, 140e-12, 0.9e-3);
    let [r, x, t, u] = [re + ro, re - ro, te + to, te - to].map(|a| a * 0.5);
    vec![r, x, t, u, x, r, u, t, t, u, r, x, u, t, x, r]
}

fn line_case(
    ports: usize,
    n: usize,
    length: f64,
    stop: f64,
    sweep: &str,
) -> (Case, &'static str, &'static str) {
    use std::fmt::Write;
    let (deck, netlist, file, probe) = if ports == 2 {
        (
            "line.sp",
            r#"* Lossy line from Touchstone
V1 in 0 AC 1
Rs in a 50
Y1 a 0 b 0 nport file="line.s2p"
Rl b 0 50
.ac SWEEP
.end
"#,
            "line.s2p",
            "v(b)",
        )
    } else {
        (
            "pair.sp",
            r#"* coupled pair from Touchstone
V1 in 0 AC 1
Rs in p1 50
Y1 p1 0 p2 0 p3 0 p4 0 nport file="pair.s4p"
R2 p2 0 50
R3 p3 0 50
R4 p4 0 50
.ac SWEEP
.end
"#,
            "pair.s4p",
            "v(p3)",
        )
    };
    let mut data = String::from("# GHz S RI R 50\n");
    for k in 0..n {
        let f = stop * k as f64 / (n - 1) as f64;
        write!(data, "{:.9e}", f / 1e9).unwrap();
        for (i, z) in matrix(f, length, ports).iter().enumerate() {
            if ports == 4 && i > 0 && i % 4 == 0 {
                data.push_str("\n ");
            }
            write!(data, " {:.11e} {:.11e}", z.re, z.im).unwrap();
        }
        data.push('\n');
    }
    let netlist = netlist.replace("SWEEP", sweep);
    let case = Case::new(&[(deck, &netlist), (file, &data)]);
    (case, deck, probe)
}

fn line(ports: usize, n: usize, length: f64, stop: f64) {
    let (case, deck, probe) = line_case(ports, n, length, stop, "lin 1 1g 1g");
    // The unmodified import gate checks both total and per-entry RMS
    // on the training and unseen samples before permitting the AC solve.
    let (csv, _) = case.run(&["ac", deck, "--probe", probe]);
    let mut fields = csv.lines().nth(1).unwrap().split(',').skip(1);
    let v = Z::new(num(fields.next().unwrap()), num(fields.next().unwrap()));
    let reference = matrix(1e9, length, ports)[ports / 2] * 0.5;
    assert!(
        (v - reference).abs() < if ports == 2 { 2e-5 } else { 1e-3 },
        "n={n}, length={length}, stop={stop}: {v:?} vs {reference:?}"
    );
}

#[test]
fn sparse_lossy_line_784() {
    let (case, deck, probe) = line_case(2, 51, 0.04, 40e9, "lin 51 0 40g");
    let (csv, _) = case.run(&["ac", deck, "--probe", probe]);
    assert_eq!(csv.lines().count(), 52);
    // Independently check S21 = 2 Vout against the analytic line, including
    // the frequencies excluded from the pole and residue solves.
    let mut error = 0.;
    let mut signal = 0.;
    for row in csv.lines().skip(1) {
        let mut fields = row.split(',').map(num);
        let hz = fields.next().unwrap();
        let v = Z::new(fields.next().unwrap(), fields.next().unwrap());
        let s21 = matrix(hz, 0.04, 2)[1];
        error += (v * 2. - s21).abs().powi(2);
        signal += s21.abs().powi(2);
    }
    let db = 10. * (error / signal).log10();
    assert!(db <= -60., "relative RMS {db} dB");
}

#[test]
fn lossy_line_sample_count_784() {
    for length in [0.01, 0.02] {
        for n in [51, 101, 201, 251, 301, 401, 801] {
            line(2, n, length, 20e9);
        }
    }
}
#[test]
fn coupled_pair_causal_fit_788() {
    line(4, 51, 0.025, 20e9);
    for (length, stop) in [(0.005, 20e9), (0.01, 20e9), (0.05, 20e9), (0.01, 10e9)] {
        for n in [51, 101, 201, 401] {
            line(4, n, length, stop);
        }
    }
}
