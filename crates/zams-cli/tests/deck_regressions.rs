//! Exercise the full command path and compare round-trip output at each worker count.
#[path = "support/variation.rs"]
mod support;
use support::Fixture;

fn stable<T: PartialEq + std::fmt::Debug>(mut run: impl FnMut(&str) -> T) -> T {
    let one = run("1");
    for threads in ["4", "8"] {
        assert_eq!(one, run(threads), "{threads} workers");
    }
    one
}

#[test]
fn comma_joined_passive_pins_preserve_unit_values() {
    let op = |card: &str| {
        let f = Fixture::new(&format!("* title\nV1 in 0 1\n{card}\n.end\n"));
        stable(|n| f.run(&["op", "test.sp", "--threads", n], 0))
    };
    for card in ["R1 in,0 1kohm", "R1 in, 0 1kohm", "R1 in,0 r=1kohm"] {
        assert_eq!(op(card), "v(in),i(v1)\n1,-0.001\n");
    }
    assert_eq!(op("C1 in,0 1pF"), op("C1 in 0 1p"));
    // A capacitor is open at DC. Check the scale and both pins at frequency too.
    let ac = |card: &str| {
        let f = Fixture::new(&format!(
            "* filter\nV1 in 0 AC 1\nR1 in,out 2kohm\n{card}\n.ac lin 3 1meg 3meg\n.end\n"
        ));
        stable(|n| {
            f.run(
                &[
                    "ac",
                    "test.sp",
                    "--probe",
                    "v(out)",
                    "--threads",
                    n,
                    "-o",
                    "ac.csv",
                ],
                0,
            );
            f.bytes("ac.csv")
        })
    };
    let reference = ac("C1 out 0 25p");
    assert_ne!(reference, ac("C1 out 0 1p"));
    assert_eq!(ac("C1 out,0 25pF"), reference);
}

#[test]
fn compact_dc_keeps_noise_and_phase_out_of_bjt_axes() {
    for (model, sign) in [("npn", ""), ("pnp", "-")] {
        let run = |fields: &str, all: bool| {
            let f = Fixture::new(&format!(
                "common emitter stage, {fields}
Vc v 0 {sign}5
V1 b 0 {sign}0.7
R2 v o 500
Q1 o b 0 qm
.model qm {model}(is=1e-15 bf=80 rb=100 {fields})
.op
.end\n"
            ));
            stable(|n| {
                let mut args = vec![
                    "sens",
                    "test.sp",
                    "--compact",
                    "bjt",
                    "--probe",
                    "v(o)",
                    "--threads",
                    n,
                ];
                if !all {
                    args.extend(["--param", "qm.bf,q1.area"]);
                }
                f.run(&args, 0)
            })
        };
        let plain = run("", false);
        assert!(plain.contains("\"q1.area\",1,") && plain.contains("\"qm.bf\",80,"));
        for fields in ["kf=1e-15", "kf=0", "af=1", "ptf=20", "tf=1n cje=1p"] {
            assert_eq!(run(fields, false), plain);
        }
        assert_eq!(
            run("tf=1n KF=1e-14 AF=1.2 PTF=30", true),
            run("tf=1n", true)
        );
    }
}

#[test]
fn alterparam_temp_changes_only_the_declared_parameter_on_reset() {
    let deck = "alterparam on a parameter named temp
.param temp=3
i1 0 a 1
r1 a 0 {temp}
.control
op
print v(a)
alterparam temp=5
reset
op
print v(a)
.endc
.end\n";
    let run = |text: &str| {
        let f = Fixture::new(text);
        stable(|n| f.run(&["test.sp", "--threads", n], 0))
    };
    let expected =
        "v(a) = 3.0000000000000000e0\nv(a) = 5.0000000000000000e0\nop  1 point\nop  1 point\n";
    assert_eq!(run(deck), expected);
    assert_eq!(run(&deck.replace("temp", "tempx")), expected);
    let sibling = deck
        .replace(".param temp", ".temp 42\n.params TeMp")
        .replace("{temp}", "{temp+temper-42}")
        .replace("alterparam temp=5", "alterparam TEMP=4\nalterparam TeMp=5");
    assert_eq!(run(&sibling), expected);
    let grid = deck
        .replace(".param temp=3", ".param temp=3\n.step temp list 15 45")
        .replace("{temp}", "{temp+temper}");
    let voltages = run(&grid)
        .lines()
        .filter_map(|s| s.strip_prefix("v(a) = "))
        .map(|v| v.parse::<f64>().unwrap().to_bits())
        .collect::<Vec<_>>();
    assert_eq!(voltages, [18., 48., 20., 50.].map(f64::to_bits));
    let undeclared = Fixture::new(&deck.replace(".param temp=3", ".temp 3"));
    undeclared.run(&["test.sp"], 3);
}

#[test]
fn study_static_devices_match_cold_op_at_every_temperature() {
    use support::json::{parse, Json};
    for device in [
        "q1 a x 0 qn\n.model qn npn",
        "j1 a 0 x jn\n.model jn njf",
        "l1 x y 1n\nr3 y 0 1k",
        "e1 y 0 a 0 2\nr3 y 0 1k",
        "g1 x 0 a 0 0.1m",
        "f1 x 0 v1 0.1",
        "h1 y 0 v1 100\nr3 y 0 1k",
        "b1 x 0 i='0.1m*v(x)'",
        "b1 y 0 v='v(a)*v(x)'\nr3 x y 1k",
    ] {
        let f = Fixture::new(&format!(
            "divider\nv1 a 0 1\nr1 a x 1k\nr2 x 0 1k\n{device}\n.end\n"
        ));
        for sweep in [&[][..], &["--temp", "0,27,54"]] {
            let op = f.run(&[&["op", "test.sp"][..], sweep].concat(), 0);
            let mut rows = op.lines();
            let x = rows
                .next()
                .unwrap()
                .split(',')
                .position(|s| s == "v(x)")
                .unwrap();
            let values: Vec<_> = rows
                .map(|row| row.split(',').nth(x).unwrap().parse::<f64>().unwrap())
                .collect();
            assert_eq!(values.len(), if sweep.is_empty() { 1 } else { 3 });
            for prune in [false, true] {
                if prune && sweep.is_empty() {
                    continue;
                }
                let (bits, _) = stable(|n| {
                    let mut args = vec![
                        "study",
                        "sim",
                        "--analysis",
                        "op",
                        "--corner",
                        "TT=test.sp",
                        "--probe",
                        "v(x)",
                        "--threads",
                        n,
                        "--json",
                    ];
                    args.extend_from_slice(sweep);
                    if prune {
                        args.push("--prune");
                    }
                    let report = parse(&f.run(&args, 0));
                    let summary = &report["summary"];
                    assert_eq!(summary["evaluated_corners"].number(), values.len() as f64);
                    let worst = values.iter().copied().reduce(f64::max).unwrap();
                    assert_eq!(
                        summary["worst_value"].number().to_bits(),
                        worst.to_bits(),
                        "{device}"
                    );
                    let runs = report["runs"].array();
                    let slope = prune.then(|| runs[0]["source_derivative"].number().to_bits());
                    let samples = runs
                        .iter()
                        .map(|run| {
                            assert!(matches!(run["interval"], Json::Null));
                            run["value"].number().to_bits()
                        })
                        .collect::<Vec<_>>();
                    (samples, slope)
                });
                assert_eq!(
                    bits,
                    values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                    "{device}"
                );
            }
        }
    }
}

#[test]
fn study_screening_keeps_switches_and_dynamic_sources_out() {
    for device in [
        "s1 x 0 a 0 sw\n.model sw sw ron=10 roff=1Meg vt=.5",
        "g1 x 0 a 0 1m td=9n",
        "b1 x 0 i='0.1m*time'",
        "b1 x 0 i='1p*ddt(v(x))'",
    ] {
        let f = Fixture::new(&format!(
            "divider\nv1 a 0 1\nr1 a x 1k\nr2 x 0 1k\n{device}\n.end\n"
        ));
        let report = f.run(
            &[
                "study",
                "sim",
                "--corner",
                "TT=test.sp",
                "--probe",
                "v(x)",
                "--temp",
                "0,27,54",
                "--prune",
                "--json",
            ],
            3,
        );
        assert!(
            report.contains("requires a static built-in SPICE deck"),
            "{report}"
        );
    }
}

#[test]
fn transient_adjoints_locate_line_and_transport_history() {
    let deck = |device: &str, model: &str| {
        format!(
            "* delay
V1 in 0 DC 0.5 AC 1 PULSE(0.5 1 5n 10n 10n 1u 2u)
R9 in a 50
{device}
R3 b 0 300
C2 b 0 50p
{model}
.noise v(b) V1 lin 1 10meg 10meg
.tran 0.1n 40n
.end\n"
        )
    };
    let control = Fixture::new(&deck("R1 a b 60", ""));
    let table = stable(|n| {
        control.run(
            &[
                "sens",
                "--netlist",
                "test.sp",
                "--analysis",
                "tran",
                "--probe",
                "v(b)",
                "--threads",
                n,
            ],
            0,
        )
    });
    assert!(table.contains("\"r1\",60,"));
    for (device, model, name, code) in [
        ("T1 a 0 b 0 Z0=60 TD=9n", "", "t1", "TLINE_UNSUPPORTED"),
        (
            "O1 a 0 b 0 mm",
            ".model mm ltra r=10 l=300n c=100p len=1",
            "o1",
            "TLINE_UNSUPPORTED",
        ),
        (
            "E1 b2 0 a 0 2 TD=9n\nR4 b2 b 100",
            "",
            "e1",
            "TD_UNSUPPORTED",
        ),
        ("Gdelay b 0 a 0 1m td=3n", "", "gdelay", "TD_UNSUPPORTED"),
    ] {
        let text = deck(device, model);
        for (command, probe) in [
            (
                &["sens", "--netlist", "test.sp", "--analysis", "tran"][..],
                "v(b)",
            ),
            (&["sens", "test.sp"], "tran(v(b),checkpoints=3)"),
            (&["mismatch", "tran", "test.sp"], "v(b)"),
        ] {
            let mismatch = command[0] == "mismatch";
            let f = Fixture::new(&if mismatch {
                text.replace("0 300", "0 {agauss(300,1,1)}")
            } else {
                text.clone()
            });
            stable(|n| {
                let args = [command, &["--probe", probe, "--threads", n, "--json"]].concat();
                let json = f.run(&args, 3);
                let report = support::json::parse(&json);
                let [d] = report["diagnostics"].array() else {
                    panic!("{json}")
                };
                assert_eq!(d["code"].string(), code, "{json}");
                assert!(d["file"].string().ends_with("test.sp"));
                assert_eq!(d["line"].number(), 4.);
                assert_eq!(d["object"].string(), name);
                let mode = if mismatch { "tranmatch" } else { "tran-sens" };
                assert_eq!(
                    d["message"].string(),
                    format!("element={name} analysis={mode}")
                );
                d["hint"].string().to_owned()
            });
        }
    }
}

#[test]
fn spectre_first_terminal_saves_follow_device_orientation() {
    fn save(deck: &str, selectors: &str) -> String {
        let f = Fixture::new("");
        std::fs::write(f.0.join("s.scs"), format!("{deck}save {selectors}\n")).unwrap();
        stable(|n| {
            f.run(&["s.scs", "-o", "o.csv", "--threads", n], 0);
            String::from_utf8(f.bytes("o.csv")).unwrap()
        })
    }
    let base = "simulator lang=spectre
i1 (0 a) isource dc=1m
r1 (a b) resistor r=1k
v1 (b c) vsource dc=0
l1 (c e) inductor l=1n
d1 (e 0) dm
c1 (a 0) capacitor c=1p
x1 (a 0) cell
model dm diode is=1e-14
subckt cell (p q)
  ra (p q) resistor r=1M
ends cell
op1 dc\n";
    for selector in ["i1:p", "i1:1", "i1:p i1:1"] {
        assert_eq!(save(base, selector), "i(i1)\n0.001\n");
    }
    assert_eq!(save(base, "v1:p"), save(base, "v1:1"));
    assert_eq!(save(base, "r1:1"), save(base, "@r1[i]"));
    assert_eq!(save(base, "d1:1"), save(base, "@d1[id]"));
    assert_eq!(save(base, "c1:1"), "i(c1)\n0\n");
    // Compare current unknowns on equivalent circuits. Recomputing V/R
    // from a separately rounded OP is a different floating-point operation.
    let metered = base.replace("x1 (a 0)", "x1 (meter 0)") + "vsense (a meter) vsource dc=0\n";
    assert_eq!(
        save(base, "x1:1"),
        save(&metered, "vsense:p").replace("vsense", "x1")
    );
    assert_eq!(save(base, "l1:1"), save(base, "v1:p").replace("v1", "l1"));
    let sibling = "simulator lang=spectre
Feed (out 0) isource dc=-1m m=2
Load (out 0) resistor r=500
op1 dc\n";
    assert_eq!(
        save(sibling, "Feed:p Load:1"),
        "i(feed),i(@load[i])\n-0.002,0.002\n"
    );
    assert_eq!(save(sibling, "* Feed:1"), "v(out),i(feed)\n1,-0.002\n");
    let shunt = sibling.replace(
        "op1 dc",
        "simulator lang=spice\n.option rshunt=500\nsimulator lang=spectre\nop1 dc",
    );
    assert_eq!(save(&shunt, "* Feed:1"), "v(out),i(feed)\n0.5,-0.002\n");

    let transient = "simulator lang=spectre
drive (0 a) isource type=pulse val0=0 val1=1m rise=1n fall=1n delay=1n width=2n period=6n
load (a 0) resistor r=1k
store (a 0) capacitor c=1p
tr tran stop=3n step=1n\n";
    let measured = transient
        .replace("drive (0 a)", "drive (p a)")
        .replace("store (a 0)", "store (q 0)")
        + "supply (0 p) vsource dc=0\nsense (a q) vsource dc=0\n";
    let waveform = save(transient, "drive:p store:1 load:1");
    assert_eq!(
        waveform,
        save(&measured, "supply:p sense:1 @load[i]")
            .replace("supply", "drive")
            .replace("sense", "store")
    );
}
