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
