//! Black-box oscillator adjoint checks against independent waveform solves.
use super::json::{parse, Json};
use std::{
    f64::consts::TAU,
    fs,
    path::PathBuf,
    process::{Command, Output},
};

const TANK: &str = include_str!("../analysis/leeson_rlc.sp");

struct Deck(PathBuf);
impl Deck {
    fn new(text: &str) -> Self {
        let deck = Self(super::scratch("osc-ppv"));
        deck.write(text);
        deck
    }

    fn write(&self, text: &str) {
        fs::write(self.0.join("osc.sp"), text).unwrap();
    }

    fn run(&self, args: &[&str], ok: bool) -> Output {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.success(), ok, "{args:?} {out:?}");
        out
    }

    // Read a fresh, coarser PSS waveform without calling the PPV path or
    // using the adjoint's nominal frequency, period estimate or phase.
    fn pss(&self, probe: &str) -> Output {
        self.run(&["pss", "osc.sp", "--autonomous", "--probe", probe], true)
    }

    fn frequency(&self, probe: &str) -> f64 {
        let csv = String::from_utf8(self.pss(probe).stdout).unwrap();
        let mut times = csv
            .lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().0.parse::<f64>().unwrap());
        let start = times.next().unwrap();
        1. / (times.last().unwrap() - start)
    }

    // Independent time-domain oracle. Let the tank settle, then time twenty
    // cycles with the trapezoidal integrator and no periodic shooting.
    fn tank_frequency(&self, text: &str) -> f64 {
        self.write(&text.replace(
            ".tran 200p 400n",
            ".tran 40p 600n 0 40p\n.meas tran t1 WHEN v(tank)=0 RISE=8\n.meas tran t2 WHEN v(tank)=0 RISE=28",
        ));
        let out = self.run(&["sim", "osc.sp", "--method", "trap", "--json"], true);
        let doc = parse(std::str::from_utf8(&out.stdout).unwrap());
        let times = &doc["runs"].array()[0]["measurements"];
        20. / (times["t2"].number() - times["t1"].number())
    }
}
impl Drop for Deck {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn parameter<'a>(summary: &'a Json, name: &str) -> &'a Json {
    summary["sensitivities"]
        .array()
        .iter()
        .find(|row| row["parameter"].string().eq_ignore_ascii_case(name))
        .unwrap_or_else(|| panic!("missing {name} in {summary:?}"))
}

#[test]
fn nonlinear_lc_ppv_matches_central_differences_and_tank_scaling() {
    let deck = Deck::new(TANK);
    let adjoint = |threads| {
        deck.run(
            &[
                "osc",
                "osc.sp",
                "--sens",
                "--probe",
                "v(tank)",
                "--frequency",
                "10k,100k",
                "--threads",
                threads,
                "--json",
            ],
            true,
        )
        .stdout
    };
    let bytes = adjoint("1");
    assert_eq!(bytes, adjoint("4"));
    let doc = parse(std::str::from_utf8(&bytes).unwrap());
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["command"].string(), "osc");
    let summary = &doc["summary"];
    let hz = summary["f0_hz"].number();
    let theory = 1. / (TAU * (50e-9_f64 * 200e-12).sqrt());
    assert!((hz / theory - 1.).abs() < 1e-4);
    let cert = &summary["certificate"];
    assert!(matches!(cert["converged"], Json::True));
    assert!(cert["scaled_closure"].number() <= 1.);
    assert!(cert["mesh_relative_error"].number() <= 1e-3);
    assert!((cert["phase_multiplier"].number() - 1.).abs() <= 1e-6);
    assert!(cert["floquet_residual"].number() <= 1e-9);
    assert!(cert["normalization_error"].number() <= 1e-9);
    let c = summary["diffusion_s"].number();
    assert!(c > 0. && (summary["sigma_dT_s"].number().powi(2) * hz / c - 1.).abs() < 1e-12);
    let noise = summary["phase_noise"].array();
    assert_eq!(noise.len(), 2);
    // Two uncorrelated resistors in parallel and a 0.7 V peak sinusoid.
    for (row, offset) in noise.iter().zip([1e4, 1e5]) {
        let exact =
            10. * (1.380649e-23 * 300.15 / (4e3 * (200e-12 * 0.7 * TAU * offset).powi(2))).log10();
        assert_eq!(row["offset_hz"].number(), offset);
        assert!((row["l_dbc_per_hz"].number() - exact).abs() < 0.1);
    }
    let mut previous = f64::INFINITY;
    for (i, row) in summary["sensitivities"].array().iter().enumerate() {
        let norm = row["normalized"].number();
        assert_eq!(row["rank"].number(), (i + 1) as f64);
        assert!(norm.abs() <= previous);
        previous = norm.abs();
    }
    assert_eq!(parameter(summary, "Rloss")["nominal"].number(), 6000.);
    for (name, token, p) in [("C1", "200p", 200e-12), ("L1", "50n", 50e-9)] {
        let row = parameter(summary, name);
        let df = row["df0_dp"].number();
        let step = p * 1e-4;
        let solve = |value: f64| {
            deck.tank_frequency(&TANK.replace(&format!(" {token}\n"), &format!(" {value:e}\n")))
        };
        let fd = (solve(p + step) - solve(p - step)) / (2. * step);
        let scaling = -hz / (2. * p);
        eprintln!(
            "{name} df0_dp={df:e} fd={fd:e} scaling={scaling:e} rel_fd={:e}",
            (df / fd - 1.).abs()
        );
        assert!((row["nominal"].number() / p - 1.).abs() < 1e-12);
        assert!((df / fd - 1.).abs() <= 1e-3);
        assert!((df / scaling - 1.).abs() <= 1e-3);
        assert!((row["normalized"].number() - p * df / hz).abs() < 1e-12);
        assert!((row["dt_dp"].number() * hz * hz / df + 1.).abs() < 1e-12);
    }
}

#[test]
fn ppv_resolves_bias_inductors_with_roundoff_current() {
    let deck = Deck::new(
        "cross-coupled VCO with a bond wire on the tail gate
Vdd vdd 0 1.2
L1 vdd op 2n
L2 vdd on 2n
C1 op 0 1p
C2 on 0 1p
R1 op on 800
M1 op on s 0 n W=20u L=.18u
M2 on op s 0 n W=20u L=.18u
Vb bias 0 .75
Rw bias bw .1
Lw bw bg 1n
Cw bg 0 10p
M3 s bg 0 0 nt W=100u L=.5u
Ik op 0 PWL(0 0 20p 1m 100p 1m 120p 0)
.model n nmos(level=1 vto=.4 kp=200u lambda=.1 cox=8m cgso=.2n cgdo=.2n)
.model nt nmos(level=1 vto=.4 kp=200u lambda=.1)
.tran 4p 40n
.end",
    );
    let noise = |threads| {
        deck.run(
            &[
                "osc",
                "osc.sp",
                "--probe",
                "v(op)",
                "--sens",
                "Vb",
                "--frequency",
                "1meg",
                "--threads",
                threads,
                "--json",
            ],
            true,
        )
        .stdout
    };
    let level = || {
        let one = noise("1");
        assert_eq!(one, noise("4"));
        let doc = parse(std::str::from_utf8(&one).unwrap());
        doc["summary"]["phase_noise"].array()[0]["l_dbc_per_hz"].number()
    };
    // The unloaded gate sees essentially the same noise as a direct bias.
    let tail = level();
    assert!((tail + 120.744).abs() < 0.01, "{tail}");

    // Independent autonomous PNoise gives -127.0985 dBc/Hz for this
    // varactor with a noisy tuning line and no DC gate current.
    deck.write(
        "varactor
Vdd vdd 0 1.2
L1 vdd op 2n
R1 op vdd 250
B1 op vdd I='-5m*tanh(2*v(op,vdd))'
C1 op vdd Q='1p*v(op,vdd)*(1+0.2*(v(bg)-0.6))'
Vb bias 0 0.6
Rw bias bw 10
Lw bw bg 10n
Cw bg 0 2p
Ik op 0 PWL(0 0 20p 1m 100p 1m 120p 0)
.tran 4p 40n
.end",
    );
    let varactor = level();
    assert!((varactor + 127.0985).abs() < 0.01, "{varactor}");
}

#[test]
fn ppv_tank_capacitor_to_dc_supply_matches_ground() {
    let circuit = "Nonlinear LC oscillator
Vdd rail 0 1.8
R1 x 0 2k
L1 x 0 10n
C1 x 0 2p
C2 x rail 800f
B1 x 0 I='-0.0025*v(x)+0.0025*v(x)^3'
Ikick 0 x PWL(0 0 10p 0 20p 30m 100p 30m 110p 0)
.tran 5p 100n
.end
";
    let deck = Deck::new(circuit);
    let run = |threads| {
        deck.run(
            &[
                "osc",
                "osc.sp",
                "--probe",
                "v(x)",
                "--sens",
                "L1,C1,C2",
                "--threads",
                threads,
                "--json",
            ],
            true,
        )
        .stdout
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    assert_eq!(one, run("8"));
    let biased = parse(std::str::from_utf8(&one).unwrap());
    deck.write(&circuit.replace("C2 x rail", "C2 x 0"));
    let grounded = parse(std::str::from_utf8(&run("1")).unwrap());
    for name in ["L1", "C1", "C2"] {
        let df = |doc: &Json| parameter(&doc["summary"], name)["df0_dp"].number();
        assert!(df(&grounded) < 0.);
        assert!((df(&biased) / df(&grounded) - 1.).abs() < 1e-6);
    }
}

#[test]
fn issue_1550_autonomous_startup_accepts_only_settled_pulses() {
    let tank = "* LC oscillator
L1 t 0 10n
C1 t 0 10p
R1 t 0 200
B1 t 0 I=-(10m*v(t)-3m*v(t)*v(t)*v(t))
.tran 5p 60n";
    for (pulse, pwl) in [
        (
            "Ik 0 t PULSE(0 1m 0 10p 10p 90p)",
            "Ik 0 t PWL(0 0 10p 1m 100p 1m 110p 0)",
        ),
        (
            "Vdd s 0 PULSE(0 1 0 100p 100p 1)\nRb s t 100k",
            "Vdd s 0 PWL(0 0 100p 1)\nRb s t 100k",
        ),
    ] {
        let deck = Deck::new(&format!("{tank}\n{pwl}\n.end"));
        let reference = deck.frequency("v(t)");
        deck.write(&format!("{tank}\n{pulse}\n.end"));
        assert!((deck.frequency("v(t)") / reference - 1.).abs() < 1e-6);
    }
    // A flat segment at the shooting seam can hide a repeat or a later kick.
    for drive in [
        "Ik 0 t PULSE(0 1m 0 10p 10p 90p 2n)",
        "Ik 0 t PULSE(0 1m 0 10p 10p 90p)\nI2 0 t PULSE(0 1m 59.9n 10p 10p 50p)",
    ] {
        let deck = Deck::new(&format!("{tank}\n{drive}\n.end"));
        let out = deck.run(&["osc", "osc.sp", "--probe", "v(t)"], false);
        assert!(String::from_utf8_lossy(&out.stderr).contains("requires unforced"));
    }
}

#[test]
fn osc_preserves_autonomous_waveform_and_offers_human_ranking() {
    let deck = Deck::new(TANK);
    let pss = deck.pss("v(tank)");
    let osc = deck.run(&["osc", "osc.sp", "--probe", "v(tank)"], true);
    assert_eq!(osc.stdout, pss.stdout);
    assert_eq!(osc.stderr, pss.stderr);
    let output = deck.run(
        &[
            "osc",
            "--sens",
            "L1,C1",
            "--netlist",
            "osc.sp",
            "--probe",
            "v(tank)",
        ],
        true,
    );
    let text = String::from_utf8(output.stdout).unwrap();
    for field in [
        "f0_hz=",
        "PPV converged",
        "df0_dp",
        "normalized",
        "L1",
        "C1",
    ] {
        assert!(text.contains(field), "{text}");
    }
    assert!(!text.contains("rloss"));
}

#[test]
fn issue_2107_multiplied_outputs_recover_the_core_period() {
    let deck = Deck::new(
        "push-push core with a behavioural pair and a squarer
L1 p 0 5n
L2 n 0 5n
C1 p 0 5.066p
C2 n 0 5.066p
R1 p 0 300
R2 n 0 300
Bp 0 p I='-3m*tanh(8*(v(n)-v(p)))'
Bn 0 n I='3m*tanh(8*(v(n)-v(p)))'
Bo 0 out I='20m*(v(p)*v(p)+v(n)*v(n))'
Rl out 0 200
Co out 0 0.2p
Ik p n PWL(0 0 0.1n 5m 0.4n 5m 0.5n 0)
.tran 2p 60n 0 2p
.end",
    );
    let core = deck.frequency("v(p)");
    assert!((core * 1.00115e-9 - 1.).abs() < 1e-5);
    let osc = ["osc", "osc.sp", "--probe", "v(out)"];
    for extra in [&[][..], &["--period", "1.0011n"]] {
        let out = deck.run(&[&osc[..], extra].concat(), true);
        assert!(String::from_utf8_lossy(&out.stderr).contains("crossings=2"));
        let text = std::str::from_utf8(&out.stdout).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("time_s,v(out)"));
        let wave: Vec<(f64, f64)> = lines
            .map(|row| {
                let (t, v) = row.split_once(',').unwrap();
                (t.parse().unwrap(), v.parse().unwrap())
            })
            .collect();
        let period = wave.last().unwrap().0 - wave[0].0;
        assert!((period * core - 1.).abs() < 1e-5, "{period}");
        // The output crosses 5 V twice during one full core period.
        assert_eq!(
            wave.windows(2)
                .filter(|w| w[0].1 < 5. && w[1].1 >= 5.)
                .count(),
            2
        );
    }
    let sens = deck.run(&[&osc[..], &["--sens", "C1", "--json"]].concat(), true);
    let doc = parse(std::str::from_utf8(&sens.stdout).unwrap());
    assert!((doc["summary"]["period_s"].number() * core - 1.).abs() < 5e-5);
    assert_eq!(doc["summary"]["crossings"].number(), 2.);
    assert_eq!(
        doc["summary"]["probe_hz"].number(),
        2. * doc["summary"]["f0_hz"].number()
    );
    assert!(parameter(&doc["summary"], "C1")["df0_dp"].number() < 0.);
    let noise = |probe: &str, fundamental: f64| {
        let out = deck.run(
            &[
                "pss",
                "osc.sp",
                "--autonomous",
                "--probe",
                probe,
                "--pnoise",
                "--frequency",
                "100k",
            ],
            true,
        );
        let csv = String::from_utf8(out.stdout).unwrap();
        let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
        let f0 = row[2].parse::<f64>().unwrap();
        assert!((f0 / fundamental - 1.).abs() < 1e-5, "{csv}");
        row[1].parse::<f64>().unwrap()
    };
    // At offsets well outside the linewidth, multiplying phase by N
    // raises single-sideband noise by 20 log10(N) dB.
    let increase = noise("v(out)", core) - noise("v(p)", core);
    assert!((increase - 20. * 2_f64.log10()).abs() < 0.01, "{increase}");

    // The tank coordinates are in quadrature. cos(3a) = cos(a)^3 - 3 cos(a) sin(a)^2.
    deck.write(&TANK.replace(
        ".tran 200p 400n",
        "Btrip out 0 V=v(tank)*(v(tank)^2-750*i(Vsense)^2)\n.tran 40p 800n 0 40p",
    ));
    let tank = deck.frequency("v(tank)");
    assert!((deck.frequency("v(out)") / tank - 1.).abs() < 1e-5);
    let increase = noise("v(out)", tank) - noise("v(tank)", tank);
    assert!((increase - 20. * 3_f64.log10()).abs() < 0.01, "{increase}");
}

#[test]
fn osc_cubic_tank_starts_from_stored_charge() {
    let deck = Deck::new(
        "Cubic sustaining current
L1 tank 0 50n
C1 tank 0 200p
Rloss tank 0 4k
Blimit tank 0 I=-2.25m*v(tank)+2.6666666666666666m*v(tank)*v(tank)*v(tank)
.ic v(tank)=1
.tran 200p 4u uic
.end
",
    );
    let out = deck.run(
        &["osc", "--sens", "osc.sp", "--probe", "v(tank)", "--json"],
        true,
    );
    let doc = parse(std::str::from_utf8(&out.stdout).unwrap());
    for name in ["C1", "L1"] {
        let row = parameter(&doc["summary"], name);
        assert!((row["normalized"].number() + 0.5).abs() < 5e-4);
    }
}

#[test]
fn cross_coupled_mos_lc_tank_loss_and_bias() {
    let source = "Cross-coupled differential MOS1 LC oscillator
Vdd rail 0 1.5
Itail tail 0 100u
Rxy x y 8k
Lx x rail 100n
Ly y rail 100n
Cx x 0 10p
Cy y 0 10p
Rx x rail 20k
Ry y rail 20k
.model switch_n nmos level=1 vto=0.5 kp=200u lambda=0
Mx x y tail 0 switch_n w=5u l=1u
My y x tail 0 switch_n w=5u l=1u
Ikick y x PWL(0 0 10p 0 20p 20m 110p 20m 120p 0)
.tran 40p 800n
.end
";
    let deck = Deck::new(source);
    let out = deck.run(
        &[
            "osc", "osc.sp", "--probe", "v(x)", "--sens", "--period", "6.28n", "--start", "100n",
            "--json",
        ],
        true,
    );
    let result = parse(std::str::from_utf8(&out.stdout).unwrap());
    let result = &result["summary"];
    // Each side of the differential tank contributes half the LC elasticity.
    for name in ["Lx", "Ly", "Cx", "Cy"] {
        assert!((parameter(result, name)["normalized"].number() + 0.25).abs() < 1e-4);
    }
    for (name, nominal) in [
        ("Lx", 100e-9),
        ("Cx", 10e-12),
        ("Rxy", 8e3),
        ("Itail", 100e-6),
    ] {
        let card = source.lines().find(|line| line.starts_with(name)).unwrap();
        let (pins, _) = card.rsplit_once(' ').unwrap();
        let solve = |p: f64| {
            deck.write(&source.replace(card, &format!("{pins} {p:e}")));
            deck.frequency("v(x)")
        };
        let h = nominal * 1e-4;
        let fd = (solve(nominal + h) - solve(nominal - h)) / (2. * h);
        let df = parameter(result, name)["df0_dp"].number();
        assert!(
            (df / fd - 1.).abs() <= 1e-3,
            "{name} adjoint={df:e} fd={fd:e}"
        );
    }
}

#[test]
fn osc_mos1_ring_bias_and_geometry() {
    let ring = "CMOS ring with a finite startup impulse
Vdd rail 0 1.8
.model na nmos level=1 vto=0.43 kp=205u lambda=0.03 cox=1m cgdo=0.2n
.model pa pmos level=1 vto=-0.46 kp=103u lambda=0.04 cox=1m cgso=0.3n
.model nb nmos level=1 vto=0.45 kp=200u lambda=0.02 cox=1m
.model pb pmos level=1 vto=-0.45 kp=100u lambda=0.02 cox=1m
Mn1 x z 0 0 na w=2.1u l=1.05u
Mp1 x z rail rail pb w=4u l=1u
Mn2 y x 0 0 nb w=2u l=1u
Mp2 y x rail rail pa w=3.9u l=1u
Mn3 z y 0 0 nb w=2u l=1u
Mp3 z y rail rail pb w=4u l=1u
R1 x 0 22k
Cload x 0 80f
Cy y 0 75f
Cz z 0 85f
Ikick 0 x PWL(0 0 10p 0 20p 300u 100p 300u 110p 0)
.tran 10p 40n
.end
";
    let deck = Deck::new(ring);
    let coarse = deck.run(
        &[
            "osc",
            "osc.sp",
            "--sens",
            "--probe",
            "v(x)",
            "--intervals",
            "128",
        ],
        false,
    );
    assert!(String::from_utf8_lossy(&coarse.stderr).contains("phase multiplier"));
    assert!(coarse.stdout.is_empty());
    let output = deck.run(
        &[
            "osc",
            "--sens",
            "Vdd,Mn1.w,Mn1.l,Mp2.kp,Cload",
            "--netlist",
            "osc.sp",
            "--probe",
            "v(x)",
            "--json",
        ],
        true,
    );
    let result = parse(std::str::from_utf8(&output.stdout).unwrap());
    let result = &result["summary"];
    assert!(result["certificate"]["ppv_samples"].number() > 256.);
    assert_eq!(result["sensitivities"].array().len(), 5);
    for (name, p) in [
        ("Vdd", 1.8),
        ("Mn1.w", 2.1e-6),
        ("Mn1.l", 1.05e-6),
        ("Mp2.kp", 103e-6),
        ("Cload", 80e-15),
    ] {
        let row = parameter(result, name);
        assert!((row["nominal"].number() / p - 1.).abs() < 1e-10);
        assert!(row["normalized"].number().abs() > 0.001);
    }
    let h = 2.1e-6 * 1e-3;
    let solve = |w: f64| {
        deck.write(&ring.replace("w=2.1u", &format!("w={w:e}")));
        deck.frequency("v(x)")
    };
    let fd = (solve(2.1e-6 + h) - solve(2.1e-6 - h)) / (2. * h);
    let df = parameter(result, "Mn1.w")["df0_dp"].number();
    eprintln!(
        "Mn1.w df0_dp={df:e} fd={fd:e} rel_fd={:e}",
        (df / fd - 1.).abs()
    );
    assert!((df / fd - 1.).abs() < 1e-3);
}

#[test]
fn osc_rejects_dc_invalid_flags_and_unavailable_derivatives() {
    let deck = Deck::new("DC only\nVdc out 0 1\nR1 out 0 1k\n.tran 1n 100n\n.end\n");
    let fail = |args: &[&str], reason: &str| {
        let mut cmd = vec!["osc", "--netlist", "osc.sp", "--sens"];
        cmd.extend_from_slice(args);
        cmd.push("--json");
        let out = deck.run(&cmd, false);
        let doc = parse(std::str::from_utf8(&out.stdout).unwrap());
        assert!(doc["exit_code"].number() > 0.);
        assert!(
            doc["diagnostics"].array()[0]["message"]
                .string()
                .contains(reason),
            "{doc:?}"
        );
        assert!(doc["runs"].array().is_empty());
        assert!(!String::from_utf8_lossy(&out.stdout).contains("df0_dp"));
    };
    fail(&["--probe", "v(out)"], "no resolved periodic");
    fail(&["--probe", "v(out)", "--bogus"], "unknown option");
    fail(&["--probe", "v(out)", "--threads", "0"], "--threads");
    fail(&["--probe", "v(out)", "--intervals", "1"], "--intervals");
    fail(&["--probe", "v(out)", "--frequency", "-1"], "nonnegative");
    fail(&["R1,r1", "--probe", "v(out)"], "distinct");
    deck.write("Bias without transient\nVdc out 0 1\nR1 out 0 1k\n.end\n");
    fail(&["--probe", "v(out)"], "missing .tran");
    deck.write("Forced cycle\nV1 out 0 SIN(0 1 1meg)\nR1 out 0 1k\n.tran 10n 10u\n.end\n");
    fail(&["--probe", "v(out)"], "unforced");
    deck.write(TANK);
    fail(&["Cmissing", "--probe", "v(tank)"], "Cmissing");
}

#[test]
fn ring_refines_an_initial_orbit_disagreement_before_the_adjoint() {
    let mut ring = String::from("15-stage CMOS ring\nVdd vdd 0 1.8\n");
    for i in 0..15 {
        ring.push_str(&format!("X{i} n{i} n{} vdd inv\n", (i + 1) % 15));
    }
    ring.push_str(
        "Ik n0 0 PWL(0 0 1p 200u 100p 200u 110p 0)
.subckt inv a y vdd
Mp y a vdd vdd p W=2u L=.18u
Mn y a 0 0 n W=1u L=.18u
C1 y 0 5f
.ends
.model n nmos(level=1 vto=.4 kp=200u lambda=.1)
.model p pmos(level=1 vto=-.4 kp=80u lambda=.1)
.tran .2p 30n
.end
",
    );
    let deck = Deck::new(&ring);
    let args = ["osc", "osc.sp", "--probe", "v(n1)", "--sens", "X0.C1"];
    let fixed = deck.run(&[&args[..], &["--intervals", "128"]].concat(), false);
    assert!(String::from_utf8_lossy(&fixed.stderr).contains("autonomous N/2N mesh disagreement"));
    let out = deck.run(&[&args[..], &["--json"]].concat(), true);
    let result = parse(std::str::from_utf8(&out.stdout).unwrap());
    let result = &result["summary"];
    assert!(result["certificate"]["ppv_samples"].number() > 256.);
    // Scaling every capacitor scales the period. Symmetry gives each
    // of the fifteen equal loads the same share of the frequency change.
    let sensitivity = parameter(result, "X0.C1")["normalized"].number();
    assert!((15. * sensitivity + 1.).abs() < 1e-4, "{sensitivity}");
}

#[test]
fn issue_1571_meyer_gate_sensitivities_resolve_the_phase_mode() {
    // Central differences from independent, +/-1% plain oscillator runs.
    for (text, probe, axis, expected) in [
        (
            "cross-coupled LC oscillator
Vdd vdd 0 1.2
L1 vdd a 1n
L2 vdd b 1n
C1 a 0 1p
C2 b 0 1p
Rp1 a b 600
M1 a b t 0 nn W=10u L=.2u
M2 b a t 0 nn W=10u L=.2u
It t 0 3m
Ct t 0 0.2p
Ik a 0 PWL(0 0 10p 1m 60p 1m 70p 0)
.model nn nmos level=1 vto=.4 kp=300u lambda=.05 tox=4n cgso=.2n cgdo=.2n
.options reltol=1e-6
.tran 2p 12n 0 2p
.end
",
            "v(a)",
            "C1",
            -1.209835e21,
        ),
        (
            "three-stage CMOS ring oscillator
Vdd vdd 0 1.8
M1 b a 0 0 n W=2u L=.18u
M2 b a vdd vdd p W=4u L=.18u
M3 c b 0 0 n W=2u L=.18u
M4 c b vdd vdd p W=4u L=.18u
M5 a c 0 0 n W=2u L=.18u
M6 a c vdd vdd p W=4u L=.18u
C1 a 0 10f
C2 b 0 10f
C3 c 0 10f
Ik a 0 PWL(0 0 10p 100u 60p 100u 70p 0)
.model n nmos level=1 vto=.4 kp=300u lambda=.05 tox=4n cgso=.2n cgdo=.2n
.model p pmos level=1 vto=-.4 kp=100u lambda=.05 tox=4n cgso=.2n cgdo=.2n
.options reltol=1e-6
.tran 1p 5n 0 1p
.end
",
            "v(a)",
            "C1",
            -1.547875e23,
        ),
        (
            "Colpitts oscillator
Vdd vdd 0 2
L1 vdd d 10n
Rp vdd d 1k
C1 d s 2p
C2 s 0 4p
Is s 0 1m
Vg g 0 1.2
M1 d g s 0 n W=20u L=.35u
.model n nmos level=1 vto=.5 kp=200u lambda=.05 tox=7n cgso=.2n cgdo=.2n
Ik d 0 PWL(0 0 10p 1m 200p 1m 210p 0)
.options reltol=1e-6
.tran 5p 60n 0 5p
.end
",
            "v(d)",
            "Rp",
            -1.102096e4,
        ),
    ] {
        let deck = Deck::new(text);
        let out = deck.run(
            &["osc", "osc.sp", "--probe", probe, "--sens", axis, "--json"],
            true,
        );
        let report = parse(std::str::from_utf8(&out.stdout).unwrap());
        let report = &report["summary"];
        assert!((report["f0_hz"].number() / deck.frequency(probe) - 1.).abs() < 1e-3);
        assert!((report["certificate"]["phase_multiplier"].number() - 1.).abs() <= 1e-6);
        let df = parameter(report, axis)["df0_dp"].number();
        assert!((df / expected - 1.).abs() < 0.002, "{df} vs {expected}");
    }
}

impl Deck {
    fn repeatable_sens(&self, probe: &str, args: &[&str]) -> Json {
        let run = |workers| {
            self.run(
                &[
                    &[
                        "osc",
                        "osc.sp",
                        "--probe",
                        probe,
                        "--threads",
                        workers,
                        "--json",
                    ][..],
                    args,
                ]
                .concat(),
                true,
            )
            .stdout
        };
        let bytes = run("1");
        for workers in ["4", "8"] {
            assert_eq!(bytes, run(workers));
        }
        parse(std::str::from_utf8(&bytes).unwrap())
    }
}

fn meyer_ring(n: usize) -> String {
    let mut ring = format!(
        "{n}-stage CMOS inverter ring
.model n nmos level=1 vto=0.4 kp=300u lambda=0.1 cgso=3e-10 cgdo=3e-10 tox=2.5n
.model p pmos level=1 vto=-0.4 kp=100u lambda=0.1 cgso=3e-10 cgdo=3e-10 tox=2.5n
.subckt inv i o v
Mn o i 0 0 n w=1u l=0.13u
Mp o i v v p w=3u l=0.13u
Cl o 0 5f
.ends
Vdd vdd 0 1.2
"
    );
    for i in 0..n {
        ring.push_str(&format!("X{i} n{i} n{} vdd inv\n", (i + 1) % n));
    }
    ring.push_str(
        "Ik n0 0 PWL(0 0 10p 200u 50p 200u 60p 0)
.tran 1p 10n
.end",
    );
    ring
}

#[test]
fn osc_2250_refines_both_stage_newton_and_unresolved_ring_meshes() {
    for (n, hz, pushing) in [(7, 2.699844e9, 4.64408e9), (9, 2.099746e9, 3.61144e9)] {
        let ring = meyer_ring(n);
        let deck = Deck::new(&ring);
        let fixed = deck.run(
            &[
                "osc",
                "osc.sp",
                "--probe",
                "v(n0)",
                "--sens",
                "vdd",
                "--intervals",
                "128",
            ],
            false,
        );
        assert!(fixed.stdout.is_empty());
        let doc = deck.repeatable_sens("v(n0)", &["--sens", "vdd"]);
        let result = &doc["summary"];
        assert!((result["f0_hz"].number() / hz - 1.).abs() < 1e-4);
        assert!((result["certificate"]["phase_multiplier"].number() - 1.).abs() <= 1e-6);
        assert!((parameter(result, "vdd")["df0_dp"].number() / pushing - 1.).abs() < 1e-3);
    }
}

#[test]
fn osc_2278_negligible_supply_pushing_keeps_the_full_ranking() {
    let text = "NMOS cross-coupled LC oscillator with an ideal tail current
Vdd vdd 0 1.8
L1 vdd a 2n
L2 vdd b 2n
R1 vdd a 1.5k
R2 vdd b 1.5k
C1 a b 0.6p
M1 a b t 0 n w=20u l=0.2u
M2 b a t 0 n w=20u l=0.2u
Ct t 0 50f
It t 0 1m
Ik a 0 PULSE(0 1m 0 10p 10p 100p)
.model n nmos(level=1 vto=0.4 kp=200u lambda=0.1)
.tran 2p 20n
.end";
    for tail in ["1m", "0.5m", "2m"] {
        let deck = Deck::new(&text.replace("It t 0 1m", &format!("It t 0 {tail}")));
        let doc = deck.repeatable_sens("v(a)", &["--start", "15n", "--sens"]);
        let result = &doc["summary"];
        assert!(parameter(result, "vdd")["normalized"].number().abs() < 1e-6);
        if tail == "1m" {
            for (name, expected) in [("c1", -0.49499), ("l1", -0.25006), ("r1", -0.00323)] {
                assert!((parameter(result, name)["normalized"].number() - expected).abs() < 1e-4);
            }
        }
    }
}

#[test]
fn osc_2277_flicker_declarations_leave_tuning_available() {
    let text = "BJT Colpitts oscillator
Vcc vcc 0 5
Rb1 vcc b 20k
Rb2 b 0 10k
Cb b 0 10n
L1 vcc c 1u
Rp vcc c 2k
C1 c e 15p
C2 e 0 60p
Re e 0 2k
Q1 c b e qn
.model qn npn(is=1e-15 bf=100 vaf=80 cje=1p cjc=0.5p tf=50p rb=50)
Ikick 0 c PWL(0 0 1n 2m 5n 2m 6n 0)
.tran 0.1n 2u
.end";
    let deck = Deck::new(text);
    // Compare like meshes so different noise refinement demands do not
    // introduce a frequency shift between two identical deterministic laws.
    let args = ["--sens", "L1,C2,Vcc", "--intervals", "2048"];
    let white = deck.repeatable_sens("v(c)", &args);
    deck.write(&text.replace("rb=50)", "rb=50 kf=1e-14 af=1)"));
    let colored = deck.repeatable_sens("v(c)", &args);
    for name in ["L1", "C2", "Vcc"] {
        let df = |doc: &Json| parameter(&doc["summary"], name)["df0_dp"].number();
        assert_eq!(df(&white).to_bits(), df(&colored).to_bits());
    }
    let result = deck.repeatable_sens("v(c)", &["--sens", "L1,C2,Vcc"]);
    let result = &result["summary"];
    assert!((parameter(result, "Vcc")["df0_dp"].number() / (-2.480e4) - 1.).abs() < 0.001);
    assert!(matches!(result["diffusion_s"], Json::Null));
    assert!(matches!(result["sigma_dT_s"], Json::Null));
    let fail = deck.run(
        &[
            "osc",
            "osc.sp",
            "--probe",
            "v(c)",
            "--sens",
            "Vcc",
            "--frequency",
            "1k",
        ],
        false,
    );
    assert!(String::from_utf8_lossy(&fail.stderr).contains("white noise"));
}

#[test]
fn osc_2277_mos_flicker_preserves_ring_pushing() {
    let text = meyer_ring(3).replace("tox=2.5n", "tox=2.5n kf=1e-26 af=1");
    let doc = Deck::new(&text).repeatable_sens("v(n0)", &["--sens", "vdd"]);
    let result = &doc["summary"];
    assert!(matches!(result["diffusion_s"], Json::Null));
    assert!((parameter(result, "vdd")["df0_dp"].number() / 1.18614e10 - 1.).abs() < 0.001);
}

#[test]
fn osc_2285_meyer_buffer_resolves_the_transverse_mode() {
    for text in [
        "LC oscillator and MOS output buffer
L1 t 0 100n
C1 t 0 100p
R1 t 0 1k
B1 t 0 I={-3m*v(t)+1m*v(t)**3}
Ik 0 t PWL(0 0 1n 1m 10n 1m 11n 0)
Vdd vdd 0 3
Vb g1 t 1
Rg g1 g 50
M1 d g 0 0 nn w=20u l=0.3u
Lc vdd d 1u
Cb d out 100p
Rl out 0 50
.model nn nmos level=1 vto=0.6 kp=200u lambda=0.05 tox=10n cgso=0.3n cgdo=0.3n
.tran 0.1n 2u
.end",
        "LC oscillator and MOS output buffer
L1 t 0 100n
C1 t 0 100p
R1 t 0 1k
B1 t 0 I={-3m*v(t)+1m*v(t)**3}
Ik 0 t PWL(0 0 1n 1m 10n 1m 11n 0)
Vdd vdd 0 3
Vb g1 t 1
Rg g1 g 50
M1 d g 0 0 nn w=20u l=0.3u
Rc vdd d 2k
Cb d out 100p
Rl out 0 1k
.model nn nmos level=1 vto=0.6 kp=200u lambda=0.05 tox=10n cgso=0.3n cgdo=0.3n
.tran 0.1n 2u
.end",
    ] {
        let deck = Deck::new(text);
        let waveform = deck.pss("v(t)");
        for workers in ["1", "4", "8"] {
            let out = deck.run(
                &["osc", "osc.sp", "--probe", "v(t)", "--threads", workers],
                true,
            );
            assert_eq!(waveform.stdout, out.stdout);
            let log = String::from_utf8(out.stderr).unwrap();
            let freq: f64 = log
                .split("f0_hz=")
                .nth(1)
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .parse()
                .unwrap();
            assert!((freq / 50.31e6 - 1.).abs() < 0.001);
        }
    }
}
