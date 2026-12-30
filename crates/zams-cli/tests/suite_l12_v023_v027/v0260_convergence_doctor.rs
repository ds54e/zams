//! Measured on 4b1ec3c9 with why --live --json: 20 execution failures,
//! 10/20 exact element and source-line matches in the first three causes.
#[path = "../support/wave_a.rs"]
mod wave_a;
use wave_a::{json::Json, Fixture};

#[test]
fn planted_device_and_line_in_top_three() {
    let faults = [
        // Behavioral laws
        "Bfault x 0 v=if(v(x)>0.5,0,1)",
        "Bfault x 0 v=1+v(x)*v(x)",
        "Bfault x 0 v=-1/(v(x)-0.5)",
        "Bfault x 0 v=ln(1+v(x))-1",
        "Bfault x 0 v=exp(v(x))",
        // Positive feedback with an erroneous device model or connection
        ".model bad nmos(level=1 vto=-1 kp=1m)\nVd rail d 0\nVg g 0 1\nH1 x g Vd 1k\nMfault d x 0 0 bad w=1u l=1u",
        ".model bad nmos(level=1 vto=0.4 kp=1m)\nVd rail d 0\nVg g 0 1\nH1 x g Vd 10\nMfault d x 0 0 bad w=1 l=1u",
        ".model bad nmos(level=1 vto=0.4 kp=1m)\nVd rail d 0\nVg g 0 1\nH1 x g Vd 1meg\nMfault 0 x d x bad w=1u l=1u",
        ".model bad npn(bf=1e8)\nVd rail d 0\nVg g 0 .7\nH1 x g Vd 1k\nQfault d x 0 bad",
        ".model bad nmos(level=1 vto=0.4 kp=1e20)\nVd rail d 0\nVg g 0 1\nH1 x g Vd 1\nMfault d x 0 0 bad w=1u l=1u",
        // Topology, including a cancelling conductance in place of a second ideal loop
        ".model m nmos(level=1 vto=0.4)\nMfault rail g 0 0 m w=1u l=1u",
        "C1 x 0 1p\nIfault x 0 1m",
        "V1 x 0 1\nVfault x 0 2",
        "R1 x 0 1k\nI1 x 0 1m\nGfault x 0 x 0 -1m",
        ".model m nmos(level=1 vto=0.4 is=0)\n.options gmin=0\nMfault rail rail 0 b m w=1u l=1u",
        // Transient
        "Bfault x 0 v=if(time>1n,if(v(x)>0.5,0,1),0)",
        "Bfault x 0 i=if(time>1n,exp(-v(x)),v(x))\nR1 x 0 1k",
        "Vfault x 0 pulse(0 1 1n 0 0 2n 4n)\nCcap x 0 Q={sqrt(1-v(x)*2)*1p}",
        ".model sw sw(ron=1 roff=1meg vt=0.5 vh=0.01)\nV1 in 0 pulse(0 1 1n 1p 1p 2n 4n)\nR1 in x 1k\nSfault x 0 x 0 sw",
        "Bfault x 0 v=1n/(time-1n)\nV1 y 0 pwl(0 0 1n 1 2n 0)",
    ];
    let mut score = 0;
    for (index, fault) in faults.iter().enumerate() {
        let mut deck = String::from("oracle\nVrail rail 0 1\nBsafe safe 0 v=v(rail)/2\n");
        for j in 0..10 {
            deck.push_str(&format!("Rok{j} rail 0 1k\n"));
        }
        deck.push_str(fault);
        deck.push_str(if index < 15 {
            "\n.op\n.end\n"
        } else {
            "\n.tran 10p 2n 0 10p\n.end\n"
        });
        let (line, name) = deck
            .lines()
            .enumerate()
            .find_map(|(i, s)| {
                s.split_whitespace()
                    .next()
                    .filter(|s| s.ends_with("fault"))
                    .map(|s| (i + 1, s.to_lowercase()))
            })
            .unwrap();
        let f = Fixture::new(&deck);
        f.run(
            &[if index < 15 { "op" } else { "sim" }, "test.sp", "--json"],
            4,
        );
        f.run(&["why", "convergence", "test.sp"], 4);
        let doc = f.deterministic(&["why", "convergence", "test.sp"], 4);
        let s = &doc["summary"];
        assert!(matches!(s["converged"], Json::False));
        let causes = s["causes"].array();
        let hit = causes.iter().take(3).any(|p| {
            p["name"].string() == name
                && p["line"].number() == line as f64
                && p["file"].string().ends_with("test.sp")
        });
        if hit {
            score += 1;
        } else {
            eprintln!("miss {index} {name} {line} {causes:?}");
        }
        for (p, d) in causes.iter().zip(doc["diagnostics"].array()) {
            assert_eq!(p["name"].string(), d["object"].string());
            assert_eq!(p["line"].number(), d["line"].number());
        }
        let rows = s["residuals"].array();
        assert!(rows.len() <= 5);
        assert!(rows
            .iter()
            .all(|r| !matches!(r["ratio"], Json::Number(v) if v < 1.)));
        for pair in rows.windows(2) {
            if let (Json::Number(a), Json::Number(b)) = (&pair[0]["ratio"], &pair[1]["ratio"]) {
                assert!(a >= b);
            }
        }
        if index == 0 {
            let b = &s["discontinuities"].array()[0];
            assert_eq!(b["control"].string(), "v(x)");
            assert_eq!(b["threshold"].number(), 0.5);
            assert_eq!(b["left"].number(), 1.);
            assert_eq!(b["right"].number(), 0.);
            assert_eq!(b["jump"].number(), 1.);
            // At the last accepted line-search bias V(x)=0.5, F=V(x)-1.
            assert_eq!(rows[0]["residual"].number(), -0.5);
        }
        if matches!(index, 2 | 3 | 19) {
            assert_eq!(
                s["discontinuities"].array()[0]["kind"].string(),
                if index == 3 { "domain_error" } else { "pole" }
            );
        }
    }
    println!("doctor top-three device and line score {score}/20");
    assert!(score >= 18);
}

#[test]
fn discard_speculative_lanes_after_verified_winner() {
    let f = Fixture::new("recover\nB1 x 0 i=v(x)*v(x)-1\n.op\n.end\n");
    let d = f.deterministic(&["why", "convergence", "test.sp"], 0);
    let a = d["summary"]["recovery"].array();
    assert_eq!(a.len(), 2);
    assert_eq!(a[1]["lane"].number(), 0.);
    assert_eq!(a[1]["outcome"].string(), "converged");
}

#[test]
fn hierarchical_location_and_equal_arms() {
    let f = Fixture::new("nested\n.include part.inc\nXin y bad\n.op\n.end\n");
    std::fs::write(f.0.join("part.inc"),".subckt bad x\nB1 x 0 v=if(v(x)>0.5,0,1)\nB2 z 0 v=if(v(x)>.5,v(x),.5)\nB3 w 0 v=if(v(x)>.5,v(x),v(x))\n.ends\n").unwrap();
    let d = f.deterministic(&["why", "convergence", "test.sp"], 4);
    let breaks = d["summary"]["discontinuities"].array();
    assert_eq!(breaks.len(), 2, "{breaks:?}");
    assert_eq!(breaks[0]["name"].string(), "xin.b1");
    assert_eq!(breaks[0]["line"].number(), 2.);
    assert!(breaks[0]["file"].string().ends_with("part.inc"));
    assert_eq!(breaks[1]["kind"].string(), "slope_break");
}
#[test]
fn capacitance_is_explicit_transient_only() {
    let f = Fixture::new("minimum C\nV1 in 0 1\nR1 in out 1k\n.tran 0.1n 1n\n.end\n");
    for cmd in ["op", "dc"] {
        let text = f.run(&[cmd, "test.sp", "--cmin", "1p", "--json"], 2);
        assert!(text.contains("capacitors carry no DC current"));
    }
    for cmd in [vec!["sim"], vec!["why", "convergence"]] {
        let mut args = cmd;
        args.extend(["test.sp", "--json"]);
        let base = f.run(&args, 0);
        assert!(!base.contains("CMIN_ADDED"));
        args.extend(["--cmin", "1p"]);
        let text = f.run(&args, 0);
        let doc = wave_a::json::parse(&text);
        let cap = &doc["provenance"]["cmin"];
        assert_eq!(cap["nodes"].number(), 2.);
        assert_eq!(cap["total_f"].number(), 2e-12);
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "CMIN_ADDED");
    }
}

#[cfg(unix)]
#[test]
fn private_drain_resolves_to_instance() {
    let f=wave_a::native("native\n.model mod mos4\nVdd rail 0 1\nVd rail d 0\nVg g 0 1\nH1 x g Vd 1meg\nMnative d x 0 0 mod rd=1\n.op\n.end\n");
    let args = ["why", "convergence", "test.sp", "--osdi", "./mos.osdi"];
    f.run(&args, 4);
    let d = f.deterministic(&args, 4);
    let first = &d["summary"]["residuals"].array()[0];
    assert_eq!(first["node"].string(), "mnative.di");
    let part = &first["devices"].array()[0];
    assert_eq!(part["name"].string(), "mnative");
    assert_eq!(part["line"].number(), 7.);
}

#[test]
fn continuous_curved_arms_are_not_jumps() {
    let f = Fixture::new(
        "curved arms
Va a 0 1
B2 b 0 v=if(v(a)>0.5,10*(v(a)-0.5)^2,0)
B3 c 0 v=if(v(a)>0.5,1e10*(v(a)-0.5)^3,0)
Bfrac d 0 v=if(v(a)>0.5,(v(a)-0.5)^1.5,0)
Broot e 0 v=if(v(a)>0.5,sqrt(v(a)-0.5),0)
Bsmall f 0 v=if(v(a)>0.5,(v(a)-0.5)^0.3,0)
Boffset g 0 v=if(v(a)>0.5,1m+(v(a)-0.5)^0.3,0)
Bfault x 0 v=if(v(x)>0.5,0,1)
.op
.end\n",
    );
    let d = f.deterministic(&["why", "convergence", "test.sp"], 4);
    let jumps: Vec<_> = d["summary"]["discontinuities"]
        .array()
        .iter()
        .filter(|b| b["kind"].string() == "jump")
        .map(|b| b["name"].string())
        .collect();
    assert_eq!(jumps, ["boffset", "bfault"]);
}

#[test]
fn transient_switch_failure_supersedes_recovered_dc() {
    let f = Fixture::new(
        "recovered
B1 y 0 i=v(y)*v(y)-1
.model sw sw(ron=1 roff=1meg vt=0.5 vh=0.01)
V1 in 0 pulse(0 1 1n 1p 1p 2n 4n)
R1 in x 1k
S1 x 0 x 0 sw
.tran 10p 2n 0 10p
.end\n",
    );
    let d = f.deterministic(&["why", "convergence", "test.sp"], 4);
    let summary = &d["summary"];
    assert_eq!(summary["recovery"].array()[0]["outcome"].string(), "failed");
    assert_eq!(summary["causes"].array()[0]["name"].string(), "s1");
    assert!(summary["residuals"].array().is_empty());
    assert!((1e-9..1.002e-9).contains(&d["diagnostics"].array()[0]["t_s"].number()));
}

#[test]
fn diagnostics_reject_multipoint_spectre_sweeps() {
    for analysis in [
        "tr tran stop=1u",
        "a ac start=1 stop=10 lin=2",
        "n (out 0) noise iprobe=v1 start=1 stop=10 lin=2",
    ] {
        let deck = format!(
            "// Only the second point has a supply conflict.
simulator lang=spectre
parameters sel=0
v1 (in 0) vsource dc=1 mag=1
r1 (in out) resistor r=1k
c1 (out 0) capacitor c=1n
if (sel==1) {{
v2 (in 0) vsource dc=2
}}
s1 sweep param=sel values=[0 1] {{
  {analysis}
}}
"
        );
        let f = Fixture::new(&deck);
        for args in [
            ["why", "test.sp", "--live", "--json"],
            ["why", "convergence", "test.sp", "--json"],
            ["check", "--erc", "test.sp", "--json"],
        ] {
            let text = f.run(&args, 3);
            assert!(
                text.contains("requires a single deck point"),
                "{analysis}: {text}"
            );
        }
        // A single row must bind its value and run the enclosed analysis.
        let live = ["why", "test.sp", "--live", "--json"];
        Fixture::new(&deck.replace("[0 1]", "[0]")).run(&live, 0);
        let bad = Fixture::new(&deck.replace("[0 1]", "[1]")).run(&live, 4);
        assert!(bad.contains("ideal constraint conflict"), "{bad}");
    }
}
