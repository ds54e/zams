//! Stage B release regressions from v0.19.0.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../cosim/verilator.rs"]
mod verilator;

use std::{fs, path::PathBuf, process::Command};

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Bench {
    fn new(deck: &str) -> Self {
        let b = Self(test_dir::create("stage-b"));
        b.write("a.sp", deck);
        b
    }
    fn write(&self, file: &str, body: &str) {
        fs::write(self.0.join(file), body).unwrap();
    }
    fn run(&self, args: &[&str], code: i32) -> (String, String) {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args(args);
        if args.contains(&"verilator") {
            verilator::configure(&mut cmd);
        }
        let out = cmd.output().unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        (
            String::from_utf8(out.stdout).unwrap(),
            String::from_utf8(out.stderr).unwrap(),
        )
    }
    fn ok(&self, args: &[&str]) -> String {
        self.run(args, 0).0
    }
}

#[test]
fn issue_830_reactive_bias_adjoint_matches_analytic_and_rebiased_differences() {
    // At u=1, a=ωRC or ωL/R = 4π. The magnitudes are
    // 1/sqrt(1+(au)^2) and au/sqrt(1+(au)^2) respectively.
    let a = 4. * std::f64::consts::PI;
    for (law, magnetic) in [
        ("C1 out 0 Q={1n*x*x}", false),
        ("B1 out 0 I=1n*ddt(v(out)*v(out))", false),
        ("B1 out 0 I=2n*v(out)*ddt(v(out))", false),
        ("L1 out 0 flux={x*x}", true),
    ] {
        let (r, hz, mag, slope) = if magnetic {
            (1., "1", a, a)
        } else {
            (1000., "1meg", 1., -a * a)
        };
        let b = Bench::new(&format!(
            "bias\n.param u=1\nVin in 0 {{u}} ac 1\nR1 in out {r}\n{law}\n.end\n"
        ));
        let gain = mag / (1. + a * a).sqrt();
        let derivative = slope / (1. + a * a).powf(1.5);
        for analysis in ["ac", "noise"] {
            let expected = if analysis == "ac" {
                derivative
            } else {
                4. * 1.380649e-23 * 300.15 * r * 2. * gain * derivative
            };
            let mut first = None;
            for threads in ["1", "4", "12"] {
                let solve = |extra: &[&str]| {
                    let mut args = vec![
                        "sens",
                        "a.sp",
                        "--design",
                        "u",
                        "--probe",
                        "v(out)",
                        "--analysis",
                        analysis,
                        "--source",
                        "Vin",
                        "--start",
                        hz,
                        "--threads",
                        threads,
                    ];
                    args.extend(extra);
                    json::parse(&b.ok(&args))
                };
                let report = solve(&[]);
                let param = &report["payload"]["parameters"].array()[0];
                assert_eq!(param["method"].string(), "adjoint");
                let grad = param["derivatives"].at(0);
                assert!(
                    (grad / expected - 1.).abs() < 1e-10,
                    "{law} {analysis}: {grad} vs {expected}"
                );
                let val = |u| solve(&["--values", "--set", u])["payload"]["values"].at(0);
                let fd = (val("u=1.00001") - val("u=0.99999")) / 2e-5;
                assert!(
                    (grad / fd - 1.).abs() < 1e-7,
                    "{law} {analysis}: {grad} vs {fd}"
                );
                let bits = [
                    grad.to_bits(),
                    fd.to_bits(),
                    report["payload"]["values"].at(0).to_bits(),
                ];
                assert_eq!(*first.get_or_insert(bits), bits);
            }
        }
    }
}

#[test]
fn issue_831_norton_net_cannot_bypass_logic_masks() {
    if !verilator::available() {
        return;
    }
    let b = Bench::new(
        "z
Vdd vdd 0 1.2
R1 vdd p 1k
R3 pad 0 1k
.tran 1p 10p
.end
",
    );
    b.write(
        "dut.sv",
        "import zams_norton_pkg::*;
module z(output wire p, input wire q, inout norton_net pad);
  assign p = 1'bz;
  assign pad = norton_thv(1, 1.2, 200.0);
endmodule
",
    );
    for (pins, reason) in [
        (
            r#""d2a":[{"port":"p","node":"p","rz":"inf"}]"#,
            "drive_bval",
        ),
        (
            r#""d2a":[{"port":"p","node":"p","r_off":1000000}]"#,
            "drive_bval",
        ),
        (
            r#""a2d":[{"port":"q","node":"p","x_policy":"x"}]"#,
            "sense_four_state",
        ),
    ] {
        b.write("v.json",&format!(r#"{{"schema_version":3,"structure":{{"bindings":{{"unmapped":"open"}},"domains":{{"io":{{"vdd":"vdd","vss":"0"}}}},"ports":{{{pins},"io_udn":[{{"port":"pad","node":"pad"}}]}}}}}}"#));
        let (_, err) = b.run(
            &[
                "cosim",
                "a.sp",
                "dut.sv",
                "--top",
                "z",
                "--connect",
                "v.json",
                "--probe",
                "v(p)",
                "--no-wave",
                "--digital-backend",
                "verilator",
            ],
            3,
        );
        assert!(err.contains("two-state") && err.contains(reason), "{err}");
    }
}

#[test]
fn issue_832_parallel_windings_divide_flux() {
    let b = Bench::new("windings\nI1 0 a 3 AC 3\nL1 a 0 1m\nL2 a 0 2m\n.op\n.ac lin 2 0 1\n.end\n");
    assert_eq!(
        b.ok(&["dc", "a.sp", "--probe", "i(L2)"]).lines().last(),
        Some("1")
    );
    let ac = b.ok(&["ac", "a.sp", "--probe", "i(L2)"]);
    assert_eq!(ac.lines().nth(1), Some("0,1,0,1,0"));
}

#[test]
fn issue_833_gear_nand_corner() {
    let b = Bench::new(
        "CMOS NAND3 Gear Corner Repro
Vdd vdd 0 DC 1.8
V1 a 0 PULSE(0 1.8 1n 50p 50p 500p 1.2n)
V2 b 0 DC 1.8
V3 c 0 PULSE(1.8 0 1n 50p 50p 550p 1.1n)
.model nch nmos (level=1 vto=0.42 kp=180u lambda=0.04 tox=8e-9)
.model pch pmos (level=1 vto=-0.44 kp=70u lambda=0.05 tox=8e-9)
Mp1 out a vdd vdd pch W=12u L=0.5u
Mp2 out b vdd vdd pch W=12u L=0.5u
Mp3 out c vdd vdd pch W=12u L=0.5u
Mn1 out a n1  0   nch W=18u L=0.5u
Mn2 n1  b n2  0   nch W=18u L=0.5u
Mn3 n2  c 0   0   nch W=18u L=0.5u
Cl  out 0 15f
.options method=gear reltol=1e-7
.tran 10p 4n
.save v(out)
.meas tran v_final FIND v(out) AT=4n
.end
",
    );
    let result = json::parse(&b.ok(&["a.sp", "--json"]));
    let v = result["runs"].array()[0]["measurements"]["v_final"].number();
    // Within 1% of ngspice-47 Gear and the independent trap result.
    assert!((v - 0.012121).abs() < 0.00012, "{v}");
    for tral in ["on", "off"] {
        let mut reference = None;
        for t in ["1", "4", "12"] {
            let csv = b.ok(&[
                "sim",
                "a.sp",
                "--probe",
                "v(out)",
                "--method",
                "gear",
                "--threads",
                t,
                "--tral",
                tral,
            ]);
            assert_eq!(reference.get_or_insert_with(|| csv.clone()), &csv);
        }
    }
}

#[test]
fn issue_834_write_error_names_destination() {
    let b = Bench::new(
        "* gold.sp
V1 a 0 1
R1 a 0 1k
.tran 1n 2n
.end
",
    );
    for path in ["absent/file.raw", "absent/file.json", "absent/file.zwf"] {
        let (_, err) = b.run(&["a.sp", "-o", path], 6);
        assert!(err.contains(path), "{err}");
    }
}

#[test]
fn issue_835_noise_card_and_pdk_help() {
    let b = Bench::new(
        "* bias.sp
.param u=1
Vin in 0 {u} ac 1
R1 in out 1k
B1 out 0 I=1n*ddt(v(out)*v(out))
.noise v(out) Vin dec 10 1 1meg
.end
",
    );
    let args = [
        "sens",
        "a.sp",
        "--design",
        "u",
        "--analysis",
        "noise",
        "--start",
        "1meg",
        "--source",
        "Vin",
    ];
    let mut explicit = args.to_vec();
    explicit.extend(["--probe", "v(out)"]);
    assert_eq!(b.ok(&args), b.ok(&explicit));
    assert!(b
        .ok(&["pdk", "inspect", "--help"])
        .starts_with("Usage: zams pdk inspect"));
    let help = b.ok(&["pdk", "--help"]);
    for cmd in ["compile", "check-bin", "rc", "inspect"] {
        assert!(help.contains(&format!("zams pdk {cmd} ")));
    }
}

#[test]
fn issue_836_linear_flux_joins_parallel_constraint() {
    for law in ["1m*x", "x*1m", "x/1000", "0.5m*x+0.5m*x"] {
        let b = Bench::new(
            &"* flux.sp
I1 0 a 3
L1 a 0 flux={1m*x}
L2 a 0 2m
.op
.end
"
            .replace("1m*x", law),
        );
        for n in ["1", "4", "12"] {
            let csv = b.ok(&["dc", "a.sp", "--probe", "i(L1)", "--threads", n]);
            assert_eq!(csv.lines().last(), Some("2"));
        }
    }
}

#[test]
fn issue_837_differential_and_series_drive_aging() {
    for (deck, hci) in [
        (
            "* pmos_bti.sp
Vdd vdd 0 1.2
Vd  d   0 0
Vg  g   0 PULSE(1.2 0 1n 100p 100p 4n 10n)
M1  d g vdd vdd pch W=2u L=1u
.model pch pmos (level=1 vto=-0.4 kp=60u)
.assert v(g,vdd) 2.0
.tran 100p 10n
.end
",
            false,
        ),
        (
            "hci
Vdd vdd 0 1.2
Vsense vdd d 0
Vg g 0 pulse(0 1.2 1n 100p 100p 4n 10n)
M1 d g 0 0 nch W=2u L=1u
.model nch nmos (level=1 vto=0.4 kp=60u)
.assert v(d) 2
.tran 100p 10n
.end
",
            true,
        ),
    ] {
        for gate in [
            "PULSE(0 1.2 1n 100p 100p 4n 10n)",
            "PWL(0 0 1n 0 1.1n 1.2 5n 1.2 5.1n 0)",
        ] {
            let deck = if hci {
                deck.replace("pulse(0 1.2 1n 100p 100p 4n 10n)", gate)
            } else {
                deck.replace(
                    "PULSE(1.2 0 1n 100p 100p 4n 10n)",
                    if gate.starts_with("PWL") {
                        "PWL(0 1.2 1n 1.2 1.1n 0 5n 0 5.1n 1.2)"
                    } else {
                        "PULSE(1.2 0 1n 100p 100p 4n 10n)"
                    },
                )
            };
            let b = Bench::new(&deck);
            b.write(
                "die.csv",
                "device,time_s,temperature_K
M1,0,300
M1,1e-8,300
",
            );
            let law = "device=M1
mechanism=HCI
polarity=nmos
A=0.2 V/A/s^n
Ea=0.025851999786435 eV
gamma=1 1/V
n=0.5 1
Vmin=0 V
Vmax=2 V
Tmin=250 K
Tmax=400 K
lifetime=1 s
current=i(Vsense)
Imin=0 A
Imax=1 A
";
            let bti = law
                .split("current=")
                .next()
                .unwrap()
                .replace("HCI", "BTI")
                .replace("nmos", "pmos")
                .replace("V/A/s", "V/s");
            b.write("law", if hci { law } else { &bti });
            let args = ["sim", "--soa", "--netlist", "a.sp"];
            assert!(b.ok(&args).contains(r#""violated":false"#));
            let mut aged = args.to_vec();
            aged.extend(["--aging", "law", "--thermal-history", "die.csv"]);
            let report = json::parse(&b.ok(&aged));
            assert_eq!(report["status"].string(), "resolved");
            assert!(matches!(report["time_resolved"], json::Json::True));
            assert!(report["damage"].number() > 0.);
            if hci {
                // A second drain load invalidates the ammeter proof.
                b.write("a.sp", &deck.replace(".end", "Rload d 0 10k\n.end"));
                assert!(b.run(&aged, 5).0.contains(r#""time_resolved":false"#));
            }
        }
    }
}

#[test]
fn issue_838_round_trip_passive_ports_at_machine_precision() {
    for (deck, l) in [
        (
            "RC two-port
P1 in 0 port=1 z0=50 dc=0
P2 out 0 port=2 z0=50 dc=0
R1 in out 50
C1 out 0 2p
.sp DEC 10 1meg 10gig
.end
",
            0.,
        ),
        (
            "RC two-port
P1 in 0 port=1 z0=50 dc=0
P2 out 0 port=2 z0=50 dc=0
R1 in mid 50
L1 mid out 1n
C1 out 0 2p
.sp DEC 10 1meg 10gig
.end
",
            1e-9,
        ),
    ] {
        let b = Bench::new(deck);
        b.ok(&["sp", "a.sp", "--touchstone", "rc.s2p"]);
        b.write(
            "read.sp",
            r#"read back
V1 s 0 AC 1
RS s in 50
RL out 0 50
Y1 in 0 out 0 nport file="rc.s2p"
.ac DEC 10 1meg 10gig
.end
"#,
        );
        let transient = fs::read_to_string(b.0.join("read.sp"))
            .unwrap()
            .replace("AC 1", "DC 1")
            .replace(".ac DEC 10 1meg 10gig", ".tran 10p 1n");
        b.write("tran.sp", &transient);
        let file = b.0.join("rc.s2p");
        let raw = fs::read_to_string(&file).unwrap();
        if l > 0. {
            let mut noisy = String::new();
            for (i, line) in raw.lines().enumerate() {
                if line.starts_with('#') {
                    noisy.push_str(line);
                } else {
                    for (j, word) in line.split_whitespace().enumerate() {
                        let x = word.parse::<f64>().unwrap();
                        let sign = if (i * 7 + j * 3) % 5 < 2 { 1. } else { -1. };
                        noisy.push_str(&format!("{} ", if j == 0 { x } else { x + sign * 1e-15 }));
                    }
                }
                noisy.push('\n');
            }
            b.write("rc.s2p", &noisy);
        }
        let tran = b.ok(&["sim", "tran.sp", "--probe", "v(out)"]);
        let last = tran
            .lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap();
        assert!((last - 1. / 3.).abs() < 1e-10);
        let mut first = None;
        for n in ["1", "4", "12"] {
            let csv = b.ok(&["ac", "read.sp", "--probe", "v(out)", "--threads", n]);
            assert_eq!(first.get_or_insert_with(|| csv.clone()), &csv);
            let (mut err, mut power) = (0., 0.);
            for row in csv.lines().skip(1) {
                let v: Vec<_> = row.split(',').map(|x| x.parse::<f64>().unwrap()).collect();
                let w = std::f64::consts::TAU * v[0];
                // Matched source and load, H = 1/(2+Z/R+YR+ZY).
                let re = 3. - w * w * l * 2e-12;
                let im = w * (l / 50. + 100. * 2e-12);
                let norm = re * re + im * im;
                err += (v[1] - re / norm).powi(2) + (v[2] + im / norm).powi(2);
                power += 1. / norm;
            }
            assert!(
                err / power < 1e-9,
                "relative RMS {} dB",
                10. * (err / power).log10()
            );
        }
    }
}

#[test]
fn issue_839_static_element_refusals() {
    for (deck, analysis, name) in [
        (
            "* compat.sp
V1 a 0 0
T1 a 0 b 0 Z0=50 TD=1n
R1 b 0 50
.pz v(b) V1
.end
",
            "pz",
            "t1",
        ),
        (
            "* compat.sp
V1 a 0 0
T1 a 0 b 0 Z0=50 TD=1n
R1 b 0 50
.pz v(b) V1
.end
",
            "sens",
            "t1",
        ),
        (
            "sw
V1 a 0 1
S1 a b a 0 sw
.model sw sw (ron=1 roff=1meg vt=0.5)
R1 b 0 1k
.hb 1meg 3
.end
",
            "hb",
            "s1",
        ),
    ] {
        let b = Bench::new(deck);
        let (out, _) = b.run(&["compat", "a.sp", "--analysis", analysis, "--json"], 3);
        let j = json::parse(&out);
        assert_eq!(j["summary"]["status"].string(), "unsupported");
        assert_eq!(j["summary"]["unsupported_count"].number(), 1.);
        assert!(out.contains(&format!(r#""element":"{name}","analysis":"{analysis}""#)));
    }
}

#[test]
fn tline_initial_charge_requires_uic_and_discharges_into_a_matched_load() {
    let deck = "* charged line
T1 a 0 b 0 Z0=50 TD=5n IC=2,0,2,0
Rb b 0 1e9
Vg g 0 PULSE(0 1 10n 1p 1p 1u)
S1 a out g 0 sw1
.model sw1 sw vt=0.5 vh=0 ron=1u roff=1e9
RL out 0 50
.tran 0.1n 30n UIC
.meas tran during FIND v(out) AT=15n
.meas tran after FIND v(out) AT=25n
.end";
    let b = Bench::new(deck);
    b.ok(&["compat", "a.sp"]);
    let args = ["sim", "--netlist", "a.sp", "--probe", "v(out)"];
    let (samples, readings) = b.run(&args, 0);
    let value = |name| {
        readings
            .lines()
            .find_map(|s| s.strip_prefix(name))
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    assert!((value("during = ") - 1.).abs() < 1e-6);
    assert!(value("after = ").abs() < 1e-6);
    b.write("a.sp", &deck.replace(" UIC", ""));
    let (out, err) = b.run(&["a.sp"], 0);
    assert!(err.contains("IC is unused"), "{err}");
    assert!(out.contains("during = 0.00000000e0"), "{out}");
    assert_eq!(b.ok(&[&args[..], &["--uic"]].concat()), samples);
}

#[test]
fn mos1_flicker_default_depends_on_tox() {
    let b = Bench::new("");
    let spectrum = |oxide: &str, law: &str| {
        b.write(
            "a.sp",
            &format!(
                "* flicker
.model n nmos(level=1 vto=0.5 kp=1e-4 kf=1e-24 {oxide} {law})
Vg g 0 1.5 ac 1
Vo oo 0 2
Ro oo o 1k
M1 o g 0 0 n w=10u l=1u
.noise v(o) Vg lin 1 1 1
.end"
            ),
        );
        b.ok(&["noise", "--netlist", "a.sp"])
    };
    for (oxide, law) in [("tox=20n", "nlev=2"), ("cox=1.7265m", "nlev=0")] {
        assert_eq!(spectrum(oxide, ""), spectrum(oxide, law));
        assert_ne!(spectrum(oxide, "nlev=0"), spectrum(oxide, "nlev=2"));
    }
}

#[test]
fn unsupported_and_unreadable_decks_are_input_errors() {
    let b = Bench::new("* unsupported\nZ1 a 0 0 foo\n.model foo nmf\n.op\n.end");
    b.run(&["compat", "a.sp"], 3);
    b.run(&["compat", "missing.sp"], 3);
}

#[test]
fn transmission_line_support_for_sens_and_pz() {
    for (name, line) in [
        ("t1", "T1 a 0 b 0 Z0=50 TD=5n"),
        ("o1", "O1 a 0 b 0 wire\n.model wire LTRA(r=10 l=250n c=100p len=1)"),
        ("w1", "W1 N=1 a 0 b 0 RLGCMODEL=wire L=1\n.model wire W MODELTYPE=RLGC N=1 Ro=10 Lo=250n Co=100p"),
    ] {
        let b = Bench::new(&format!(
            "* cable\nV1 src 0 AC 1\nRsrc src a 50\n{line}\nRload b 0 50\n.end\n"
        ));
        let refused = |analysis: &str| {
            let (out, _) = b.run(&["compat", "a.sp", "--analysis", analysis, "--json"], 3);
            assert!(out.contains(&format!(
                r#""code":"TLINE_UNSUPPORTED","element":"{name}","analysis":"{analysis}""#
            )), "{out}");
        };
        refused("pz");
        let sens = ["sens", "a.sp", "--probe", "v(b)", "--start", "6e8"];
        if name == "t1" {
            refused("sens");
            let (_, err) = b.run(&sens, 3);
            assert!(err.contains("TLINE_UNSUPPORTED"), "{err}");
        } else {
            b.ok(&["compat", "a.sp", "--analysis", "sens"]);
            let table = b.ok(&sens);
            assert!(table.contains("\"v1.acmag\""), "{name}: {table}");
        }
    }
}

#[test]
fn issue_840_sine_exceeds_wire_limit() {
    let b = Bench::new(
        "t
Vpad vdd 0 1
Iload load 0 SIN(0 4m 100meg)
.tran 1n 10n
.end
",
    );
    b.write(
        "supply.spef",
        "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET vdd 0
*RES
1 vdd load 10 W=2u L=40u layer=M1
*END
",
    );
    b.write(
        "l.toml",
        r#"[M1]
avg = "5 mA/um"
rms = "5 mA/um"
peak = "1.9998 mA/um"
"#,
    );
    let mut first = None;
    for n in ["1", "4", "12"] {
        let (out, _) = b.run(
            &[
                "emir",
                "--netlist",
                "a.sp",
                "--parasitics",
                "supply.spef",
                "--pad",
                "vdd",
                "--limits",
                "l.toml",
                "--threads",
                n,
            ],
            1,
        );
        let j = json::parse(&out);
        assert_eq!(j["status"].string(), "FAIL");
        let peak = j["payload"]["segments"].array()[0]["i_peak_a"].number();
        assert!((peak - 0.004).abs() < 1e-9);
        assert_eq!(*first.get_or_insert(peak.to_bits()), peak.to_bits());
    }
}

#[test]
fn issue_841_unswept_dc_golden() {
    let b = Bench::new(
        "* gold.sp
V1 a 0 1
R1 a 0 1k
.op
.end
",
    );
    let csv = b.ok(&["dc", "a.sp", "--probe", "v(a)"]);
    let args = [
        "check",
        "--netlist",
        "a.sp",
        "--analysis",
        "dc",
        "--probe",
        "v(a)",
        "--golden-csv",
        "gold.csv",
        "--json",
    ];
    for (s, code, status) in [
        (csv.as_str(), 0, "PASS"),
        ("v(a)\n0\n", 1, "FAIL"),
        ("v(a)\n1\n1\n", 5, "INCONCLUSIVE"),
    ] {
        b.write("gold.csv", s);
        assert_eq!(
            json::parse(&b.run(&args, code).0)["summary"]["cases"].array()[0]["status"].string(),
            status
        );
    }
}

#[test]
fn issue_842_design_warns_when_skipping_assertions() {
    let deck = "* limit.sp
.param drive=1
V1 a 0 {drive}
R1 a 0 1k
.tran 1n 2n
.assert v(a) 0.9
.end
";
    let b = Bench::new(deck);
    let mut args = vec!["sens", "a.sp", "--analysis", "tran", "--probe", "v(a)"];
    assert!(b.run(&args, 1).1.contains(".assert violated"));
    args.extend(["--design", "drive"]);
    assert!(b.run(&args, 1).1.contains(".assert violated"));
    b.write("a.sp", &deck.replace("0.9", "1.9"));
    assert!(!b.run(&args, 0).1.contains(".assert violated"));
}

#[test]
fn issue_843_directed_stb_warns_on_reversed_probe() {
    let deck = "t
Rp p 0 1
G1 p 0 n 0 1000
Vp n p 0
.stb Vp lin 2 0 100
.end
";
    for (probe, warn) in [("Vp n p", true), ("Vp p n", false)] {
        let b = Bench::new(&deck.replace("Vp n p", probe));
        assert_eq!(
            b.run(&["stb", "a.sp"], 0).1.contains("reversed probe"),
            warn
        );
    }
}

// The standalone tests/version.rs targets also exercise both flags on
// each actual runner. The shared parser emits the runner-core version.
#[test]
fn issue_845_companion_versions_match_cli() {
    let b = Bench::new("");
    let out = b.ok(&["--version"]);
    let version = out.trim().strip_prefix("zams ").unwrap();
    let package = include_str!("../../../../VERSION");
    if let ("true", Some(sha)) = (env!("ZAMS_GIT_DIRTY"), option_env!("BUILD_GIT_SHA")) {
        assert_eq!(version, format!("{package} {sha}-dirty"));
    } else {
        assert_eq!(version, package);
    }
    for manifest in [
        include_str!("../../../../tools/zams-cosim-runner-core/Cargo.toml"),
        include_str!("../../../../tools/zams-cosim-celox/Cargo.toml"),
        include_str!("../../../../tools/zams-cosim-veryl/Cargo.toml"),
    ] {
        let declared = manifest
            .lines()
            .find_map(|line| line.strip_prefix("version = "))
            .unwrap();
        assert_eq!(declared.trim_matches('"'), env!("CARGO_PKG_VERSION"));
    }
}

#[test]
fn issue_846_thread_help_matches_limit() {
    let b = Bench::new("");
    for cmd in [
        &["check", "--help"][..],
        &["cosim", "--help"],
        &["study", "sim", "--help"],
    ] {
        let help = b.ok(cmd);
        assert!(help
            .lines()
            .any(|line| line.contains("--threads") && line.contains("1..256")));
    }
}
