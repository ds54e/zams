#[path = "../support/wave_b.rs"]
mod support;
use support::{json, rows, Case};
const NET: &str = "hierarchy
.subckt foo in out
r1 in out 1k
r2 out 0 1k
.ends
v1 in 0 ac 1 sin(0 1 1meg)
xa in a foo
xb a b foo
.noise v(b) v1 dec 2 1 1k
.hb 1meg 5
.end";
#[test]
fn same_total_and_group_bits() {
    let c = Case::new(NET);
    c.write("rc.dspf", "*|NET b 0\nRw b b:1 1k\nCw b:1 0 1n");
    let base = ["noise", "d.sp", "--parasitics", "rc.dspf"];
    let plain = c.run(&base, 0);
    for (mode, labels) in [
        ("instance", &["xa", "xb", "parasitic.R0(b/b:1)"][..]),
        ("subckt", &["foo", "(top)"]),
        ("net", &["b", "(devices)"]),
    ] {
        let mut first = None;
        for threads in ["1", "4", "12"] {
            let out = c.run(
                &[
                    &base[..],
                    &["--threads", threads, "--group-by", mode, "-o", "all.json"],
                ]
                .concat(),
                0,
            );
            let full = json::parse(&std::fs::read_to_string(c.0.join("all.json")).unwrap());
            let bits = format!("{:?}", rows(&full));
            assert_eq!(first.get_or_insert_with(|| bits.clone()), &bits);
            let names = out["summary"]["groups"]
                .array()
                .iter()
                .map(|g| g["group"].string())
                .collect::<Vec<_>>();
            for label in labels {
                assert!(names.contains(label), "{names:?}");
            }
            assert_eq!(rows(&full).len(), rows(&plain).len() * labels.len());
            for (total, chunk) in rows(&plain).iter().zip(rows(&full).chunks(labels.len())) {
                let sum = chunk.iter().map(|g| g.at(5)).sum::<f64>();
                for g in chunk {
                    assert_eq!(g.at(1).to_bits(), total.at(1).to_bits());
                    assert!((sum + g.at(6) - g.at(1)).abs() <= g.at(1) * 1e-14);
                }
            }
        }
    }
}
#[test]
fn smooth_switch_noise_combines_both_conductances_before_ranking() {
    for (switch, model, name) in [
        ("S1 a 0 g 0 sm", "sw vt=0.5 vh=-0.1", "x1.s1"),
        (
            "W1 a 0 Vs sm\nVs x 0 0\nIc 0 x 1m",
            "csw it=0.5m ih=-0.1m",
            "x1.w1",
        ),
    ] {
        // Each half of the 500 ohm switch contributes less than R1
        // individually, but their sum must win even with --top-k 1.
        let c = Case::new(&format!(
            "smooth switch
V1 in 0 DC 1 AC 1
R1 in out 800
X1 out in cell
.subckt cell a g
{switch}
.ends
.model sm {model} ron=500 roff=1k
.noise v(out) V1 lin 1 1k 1k
.end"
        ));
        for (flag, arg, first, second) in [
            ("--top-k", "1", name, None),
            ("--top-k", "5", name, Some("r1")),
            ("--group-by", "instance", "x1", Some("r1")),
            ("--group-by", "subckt", "cell", Some("(top)")),
        ] {
            let report = c.run(&["noise", "d.sp", flag, arg], 0);
            let rows = rows(&report);
            assert_eq!(rows.len(), 1 + usize::from(second.is_some()));
            assert_eq!(rows[0].array()[4].string(), first);
            let total = rows[0].at(1);
            assert!(total > 0.);
            assert!((rows[0].at(5) / total - 8. / 13.).abs() < 1e-14);
            if let Some(other) = second {
                assert_eq!(rows[1].array()[4].string(), other);
                assert!((rows[1].at(5) / total - 5. / 13.).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn integrated_top_twenty_and_complete_file() {
    let mut deck = String::from("matrix\nv1 in 0 ac 1\n");
    for i in 1..=24 {
        deck.push_str(&format!("r{i} in out {i}k\n"));
    }
    deck.push_str(".noise v(out) v1 lin 2 1 1k\n.end");
    let c = Case::new(&deck);
    let out = c.run(
        &["noise", "d.sp", "--group-by", "instance", "-o", "full.csv"],
        0,
    );
    let groups = out["summary"]["groups"].array();
    assert_eq!(groups.len(), 20);
    assert_eq!(groups[0]["group"].string(), "r1");
    assert_eq!(
        std::fs::read_to_string(c.0.join("full.csv"))
            .unwrap()
            .lines()
            .count(),
        49
    );
}
#[test]
fn periodic_white_and_explicit_refusals() {
    let c = Case::new(NET);
    let hb = [
        "hb",
        "d.sp",
        "--probe",
        "v(b)",
        "--pnoise",
        "1k",
        "--group-by",
        "instance",
    ];
    let out = c.run(&hb, 0);
    assert_eq!(rows(&out).len(), 2);
    assert_eq!(rows(&out)[0].at(1), rows(&c.run(&hb[..6], 0))[0].at(1));
    for threads in ["1", "4", "12"] {
        let run = c.run(&[&hb[..], &["--threads", threads]].concat(), 0);
        assert_eq!(format!("{:?}", rows(&run)), format!("{:?}", rows(&out)));
    }
    for extra in [
        &["--flicker"][..],
        &["--autonomous"],
        &["--tones", "1meg,2meg"],
    ] {
        c.run(&[&hb, extra].concat(), 3);
    }
    let args = [
        "pss",
        "--pnoise",
        "--netlist",
        "d.sp",
        "--probe",
        "v(tank)",
        "--frequency",
        "100k",
        "--group-by",
        "instance",
    ];
    c.run(&args, 3);
    c.write("d.sp", include_str!("../analysis/leeson_rlc.sp"));
    let auto = c.run(&[&args[..], &["--autonomous"]].concat(), 0);
    assert_eq!(rows(&auto)[0].array()[7].string(), "rloss");
    for threads in ["1", "4", "12"] {
        let run = c.run(
            &[&args[..], &["--autonomous", "--threads", threads]].concat(),
            0,
        );
        assert_eq!(format!("{:?}", rows(&run)), format!("{:?}", rows(&auto)));
    }
}

#[test]
fn owner_ranges_follow_spef_aliases_and_stitched_cells() {
    let c = Case::new(NET);
    // The short on a removes its parallel resistor before b is stamped.
    c.write(
        "rc.spef",
        "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 F
*D_NET a 0
*RES
1 a a:1 0
2 a a:1 1
*END
*D_NET b 0
*CAP
1 b:1 1e-9
*RES
1 b b:1 1000
*END",
    );
    c.write(
        "foo.dspf",
        ".subckt foo in out
*|NET out 0
Rw out out:1 1k
Cw out:1 0 1n
* Instance Section
r1 in out 1k
r2 out 0 1k
.ends",
    );
    for (flag, path, owners) in [
        ("--parasitics", "rc.spef", &["b"][..]),
        ("--dspf", "foo.dspf", &["xa.out", "xb.out"]),
    ] {
        let out = c.run(&["noise", "d.sp", flag, path, "--group-by", "net"], 0);
        let groups = out["summary"]["groups"].array();
        assert_eq!(groups.len(), 1 + owners.len());
        assert_eq!(groups[0]["group"].string(), "(devices)");
        for &owner in owners {
            let group = groups
                .iter()
                .find(|g| g["group"].string() == owner)
                .unwrap();
            assert!(group["integrated_psd"].number() > 0.);
        }
    }
}

#[test]
fn sweep_summaries_and_complete_rows_match_scalar_runs_bit_for_bit() {
    let c = Case::new(
        &NET.replace(".subckt", ".param rr=1k\n.subckt")
            .replace("r1 in out 1k", "r1 in out {rr}"),
    );
    let base = ["noise", "d.sp", "--group-by", "instance", "--set"];
    let scalar: Vec<_> = ["7k", "20k", "70k", "700k"]
        .iter()
        .map(|value| {
            let run = c.run(&[&base[..], &[&format!("rr={value}")]].concat(), 0);
            format!("{:?}", run["summary"]["groups"])
        })
        .collect();
    assert_ne!(scalar[0], scalar[1]);
    let mut first = None;
    for threads in ["1", "4", "12"].repeat(3) {
        let out = c.run(
            &[
                &base[..],
                &["rr=7k,20k,70k,700k", "--threads", threads, "-o", "all.csv"],
            ]
            .concat(),
            0,
        );
        let points = out["summary"]["groups"].array();
        assert_eq!(points.len(), scalar.len());
        for (i, point) in points.iter().enumerate() {
            assert_eq!(point["index"].number(), i as f64);
            assert_eq!(format!("{:?}", point["groups"]), scalar[i]);
        }
        let all = std::fs::read(c.0.join("all.csv")).unwrap();
        assert_eq!(first.get_or_insert_with(|| all.clone()), &all);
    }
}

#[test]
fn two_stitches_keep_their_own_net_attribution() {
    let c = Case::new(&NET.replace(
        "xa in",
        ".dspf_include \"a.dspf\" inst=xa\n.dspf_include \"b.dspf\" inst=xb\nxa in",
    ));
    for (file, net, wire) in [("a.dspf", "out", "100"), ("b.dspf", "in", "1k")] {
        c.write(
            file,
            &format!(
                ".subckt foo in out
*|NET {net} 0
Rw {net} {net}:1 {wire}
Cw {net}:1 0 1u
* Instance Section
r1 in out 1k
r2 out 0 1k
.ends"
            ),
        );
    }
    let out = c.run(&["noise", "d.sp", "--group-by", "net"], 0);
    let groups = out["summary"]["groups"].array();
    assert_eq!(groups.len(), 3);
    for net in ["xb.in", "xa.out"] {
        let group = groups.iter().find(|g| g["group"].string() == net).unwrap();
        assert!(group["integrated_psd"].number() > 0.);
    }
    // Disconnect only xa's wire load. Its dangling series resistor makes
    // no contribution, while xb's shunt still produces measurable noise.
    let a = std::fs::read_to_string(c.0.join("a.dspf")).unwrap();
    c.write("a.dspf", &a.replace("Cw out:1 0 1u", ""));
    let isolated = c.run(&["noise", "d.sp", "--group-by", "net"], 0);
    for group in isolated["summary"]["groups"].array() {
        let power = group["integrated_psd"].number();
        match group["group"].string() {
            "xa.out" => assert_eq!(power, 0.),
            "xb.in" => assert!(power > 0.),
            _ => (),
        }
    }
    let public = c.run(&["noise", "d.sp", "--group-by", "subckt"], 0);
    let groups = public["summary"]["groups"].array();
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0]["group"].string(), "foo");
}

#[test]
fn repeated_stitched_net_names_keep_each_instances_noise() {
    let deck = include_str!("../../../../tests/fixtures/issues/1322/cells.sp");
    let c = Case::new(deck);
    c.write(
        "wire.dspf",
        include_str!("../../../../tests/fixtures/issues/1322/wire.dspf"),
    );
    let base = [
        "noise", "d.sp", "--probe", "v(out)", "--source", "v1", "--start", "1k",
    ];
    let total = rows(&c.run(&base, 0))[0].at(1);
    let grouped = [&base[..], &["--group-by", "net"]].concat();
    let check = |args: &[&str]| {
        let report = c.run(args, 0);
        let groups = rows(&report);
        assert_eq!(groups.len(), 5);
        assert!(groups.iter().all(|row| row.at(1) == total));
        let power = |net| {
            groups
                .iter()
                .find(|row| row.array()[4].string() == net)
                .unwrap()
                .at(5)
        };
        // The second output reaches the probe with 0.1 times the voltage gain.
        assert!((power("x1.b") / 1.55401e-18 - 1.).abs() < 1e-5);
        assert!((power("x1.b") / power("x2.b") - 100.).abs() < 1e-8);
        assert!((power("x1.a") / power("x2.a") - 100.).abs() < 1e-8);
        assert!((groups.iter().map(|g| g.at(5)).sum::<f64>() - total).abs() < total * 1e-14);
    };
    check(&grouped);
    let include = ".dspf_include \"wire.dspf\" cell=cell";
    c.write("d.sp", &deck.replace(include, ""));
    check(&[&grouped[..], &["--dspf", "wire.dspf"]].concat());
    c.write(
        "d.sp",
        &deck.replace(include, &format!("{include} inst=x1\n{include} inst=x2")),
    );
    check(&grouped);
    c.write("d.sp", &deck.replace("X1 in", "X.1 in"));
    let dotted = c.run(&grouped, 0);
    assert!(rows(&dotted)
        .iter()
        .any(|row| row.array()[4].string() == "x%2e1.b"));
}
