//! Build this file as a standalone test on 405dff43 and save the executable as `$base`.
//! Save the candidate suite built with `cargo test --release -p zams-solve
//! --test v0490_circuits_suite --no-run` as `$new`. On the benchmark host run
//! `NETLIST_BASELINE_EXE=$base flock -x /tmp/zams-bench.lock "$new"
//! v0490_netlist_turbo:: --ignored --nocapture`
use std::{fmt::Write, hint::black_box, time::Instant};
use zams_solve::{
    parse_netlist, parse_spice_str, Circuit, CircuitBuilder, Config, ConstraintAnalysis, Result,
    Simulator, SpiceTemplate, StructuralSingularity, GROUND,
};

fn ladder(n: usize, pex: bool) -> String {
    let label = if pex { "Xbank/Xarray:WordLine_" } else { "tap" };
    let mut deck = format!("* RC\nVdrive {label}0 0 pulse(0 1 0 1n 1n 5n 12n)\n");
    for i in 1..=n {
        writeln!(
            deck,
            "R{i} {label}{} {label}{i} {}.125",
            i - 1,
            100 + i % 29
        )
        .unwrap();
        writeln!(deck, "C{i} {label}{i} 0 {}.25f", 10 + i % 7).unwrap();
    }
    deck.push_str(".end\n");
    deck
}

fn mos_bank(n: usize) -> String {
    let mut deck = String::from("* NMOS\n.model nch nmos(level=1 vto=0.43 kp=110u lambda=0.02)\nVdd top 0 1.2\nVgate gate 0 pulse(0 1 0 1n 1n 5n 12n)\n");
    for i in 0..n {
        writeln!(
            deck,
            "R{i} top D{i} 1.25k\nC{i} d{i} Gnd 20f\nM{i} d{i} GATE 0 0 nch W={}u L=180n",
            1 + i % 4
        )
        .unwrap();
    }
    deck.push_str(".end\n");
    deck
}

// The general reader and parameter-point builder provide an independent
// lowering of the same title-free cards, including their literal suffixes.
fn reference(deck: &str) -> Result<Circuit> {
    let template = SpiceTemplate::from_stream(deck.lines().map(|line| (line, None)))?;
    let mut c = CircuitBuilder::new().build()?;
    c.apply_parameters(&template, 0, &[], &Default::default())?;
    Ok(c)
}

fn same_topology(a: &Circuit, b: &Circuit) {
    assert!(a.named_nodes().eq(b.named_nodes()));
    assert!(a.named_branches().eq(b.named_branches()));
    assert_eq!(a.fixed_capacitors(), b.fixed_capacitors());
    assert_eq!(
        a.passive_linear_decomposition(),
        b.passive_linear_decomposition()
    );
    assert!(a.transient_mos1_names().eq(b.transient_mos1_names()));
    for name in a.transient_mos1_names() {
        assert_eq!(a.mos1_instance(name), b.mos1_instance(name));
    }
}

fn trajectory(circuit: Circuit, osdi_workers: usize, stop: f64) -> Result<Vec<u64>> {
    let mut sim = Simulator::new(
        circuit,
        Config {
            osdi_workers,
            adaptive: false,
            initial_step: 1e-10,
            max_step: 1e-10,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let mut bits = Vec::new();
    // The portable checkpoint has a 100 KiB limit. Check its layout and
    // coefficients on the small fixtures, and every state on all sizes.
    if sim.x.len() <= 256 {
        let start = sim.checkpoint(&[])?;
        bits.extend([start.layout_hash(), start.static_params_hash()]);
    }
    bits.extend(sim.x.iter().map(|v| v.to_bits()));
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        bits.extend([step.start, step.middle, step.end].map(f64::to_bits));
        for x in step.stage.iter().chain(step.last.iter()) {
            assert!(x.is_finite());
            bits.push(x.to_bits());
        }
    }
    Ok(bits)
}

fn parity() -> Result<Vec<u64>> {
    let mut output = Vec::new();
    for (deck, stop) in [
        (ladder(24, false), 8e-9),
        (ladder(24, true), 8e-9),
        (mos_bank(16), 8e-9),
        (ladder(10_000, true), 4e-10),
    ] {
        let expected = reference(&deck)?;
        let bits = trajectory(expected.clone(), 1, stop)?;
        for workers in [1, 4, 8] {
            let actual = parse_netlist(&deck)?;
            same_topology(&expected, &actual);
            let got = trajectory(actual, workers, stop)?;
            assert_eq!(got.len(), bits.len());
            for (i, (a, b)) in bits.iter().zip(got).enumerate() {
                assert_eq!(*a, b, "{workers}T at word {i}");
            }
        }
        output.extend(bits);
    }
    Ok(output)
}

#[test]
fn topology_and_accepted_steps_are_bit_exact() -> Result<()> {
    parity()?;
    let large = mos_bank(256);
    same_topology(&reference(&large)?, &parse_netlist(&large)?);

    // Forward model references, a private drain row, two polarities,
    // repeated passive values, a jumper and a shorted capacitor.
    let flat = "V1 supply 0 1.8
                V2 gate gnd .7
                R1 supply OUT 1.1k
                C1 out 0 1.1p
                Mp OUT gate supply supply pch W=4 L=0.18
                R2 out drain -0
                Cskip drain DRAIN 1.1p
                Mn drain GATE 0 GND NCH w=2 l=0.18 ad=0.8 m=2
                R3 drain 0 1.1k
                C2 Drain 0 1.1p
                .model nch NMOS(level=1 vto=.42 kp=130u rd=2)
                .model PCH PMOS(level=1 vto=-.47 kp=55u)
                .options scale=1u temp=40";
    let expected = reference(flat)?;
    let continued = flat.replace(" ad=", "\n* diffusion\n+ ad=");
    for input in [flat, &continued] {
        let actual = parse_netlist(input)?;
        same_topology(&expected, &actual);
        assert_eq!(actual.mos1_instance("MN").unwrap().multiplier, 2.);
    }
    Ok(())
}

#[test]
fn edge_cards() -> Result<()> {
    for s in ["", "  \r\n* comment\n; comment\n$ trailing\n.end"] {
        assert!(parse_netlist(s)?.initial().is_empty());
    }
    assert!(parse_spice_str("title\n* comment", None)?
        .elements()
        .is_empty());
    let c = parse_netlist(
        "* header\r\n.control\n.end\n+ ignored\n.endc\nR1 (A,gnd) 1k\nr2\u{2002}a 0 2K $ alias\nC1 A a 1p\nC2 a GnD 2e-12\n.end\n+ ignored",
    )?;
    let a = c.node("a").unwrap();
    assert_eq!(c.node("A"), Some(a));
    assert_eq!(c.named_nodes().count(), 1);
    assert_eq!(c.passive_linear_decomposition().g_lin.len(), 2);
    assert_eq!(c.fixed_capacitors(), &[(a, GROUND, 2e-12)]);
    let witness = StructuralSingularity {
        unmatched: a.0,
        columns: vec![a.0],
        rows: vec![],
    };
    assert!(c
        .structural_origins(&witness, ConstraintAnalysis::Dc, 0.)
        .contains("terminal at <input>:6"));
    for card in [
        "+ 1k",
        "R1 x 0\n+ 1k",
        "R1 x 0 1\n+",
        "R1 (a,b 1k",
        "R1 x 0 inf",
        "C1 x 0 NaN",
        "C1 0 0 -inf",
        "V1 x 0 1e999",
        "V1 x 0 1\nv1 X 0 2",
        "R1 x 0 1k\nr1 x 0 2k",
        "R1 x 0 1k\n.ic V(X)=1 V(x)=2",
        ".model n nmos\nM1 x g 0 0 n W=1u w=2u",
        ".model n nmos\nM1 x g 0 0 n w=1e999",
        ".model n nmos\nM1 x g 0 0 n\n+ w=",
    ] {
        assert!(parse_netlist(card).is_err(), "{card}");
    }
    let err = parse_netlist("* header\n\n+ orphan")
        .unwrap_err()
        .to_string();
    assert!(err.contains("line 3: unexpected continuation"), "{err}");
    assert!(parse_spice_str("title\n* first\n+ orphan", None).is_err());
    Ok(())
}

const CASES: [&str; 3] = ["20k RC", "100k PEX", "60k R/C/MOS"];

fn sample() -> Result<[u128; 3]> {
    let mut ns = [0; 3];
    for (i, deck) in [
        ladder(10_000, false),
        ladder(50_000, true),
        mos_bank(20_000),
    ]
    .into_iter()
    .enumerate()
    {
        drop(parse_netlist(&deck)?);
        let t = Instant::now();
        let c = parse_netlist(black_box(&deck))?;
        ns[i] = t.elapsed().as_nanos();
        black_box(c);
    }
    Ok(ns)
}

#[test]
#[ignore = "paired release timings under /tmp/zams-bench.lock"]
fn paired_release() -> Result<()> {
    use std::{env, process::Command};
    // Children run both builds with the same warm-up and timing boundaries.
    let Some(base) = env::var_os("NETLIST_BASELINE_EXE") else {
        let times = sample()?;
        println!("\nsample {} {} {}", times[0], times[1], times[2]);
        for (case, ns) in CASES.into_iter().zip(times) {
            println!("{case} parse+build {:.6} ms", ns as f64 / 1e6);
        }
        if env::var_os("NETLIST_COMPARE_BITS").is_some() {
            println!("bits {:x?}", parity()?);
        }
        return Ok(());
    };
    let new = env::current_exe().unwrap();
    let mut timings: [[Vec<u128>; 3]; 2] = Default::default();
    let mut baseline = None;
    for round in 0..7 {
        for side in [round % 2, 1 - round % 2] {
            let mut cmd = Command::new([&base, new.as_os_str()][side]);
            cmd.env_remove("NETLIST_BASELINE_EXE");
            if round == 0 {
                cmd.env("NETLIST_COMPARE_BITS", "1");
            }
            let out = cmd
                .args(["--ignored", "--exact", "paired_release", "--nocapture"])
                .arg("v0490_netlist_turbo::paired_release")
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "{}",
                String::from_utf8_lossy(&out.stderr)
            );
            let stdout = String::from_utf8(out.stdout).unwrap();
            if round == 0 {
                let bits = stdout.lines().find(|l| l.starts_with("bits ")).unwrap();
                assert!(
                    baseline.get_or_insert_with(|| bits.to_owned()) == bits,
                    "release trajectory changed"
                );
            }
            let mut sample = stdout
                .lines()
                .find_map(|s| s.strip_prefix("sample "))
                .unwrap()
                .split_whitespace();
            for times in &mut timings[side] {
                times.push(sample.next().unwrap().parse::<u128>().unwrap());
            }
        }
    }
    for (i, case) in CASES.iter().enumerate() {
        let [base, new] = timings.each_mut().map(|cases| {
            cases[i].sort_unstable();
            cases[i][cases[i].len() / 2] as f64 / 1e6
        });
        println!("{case} median parse+build (7 pairs) baseline {base:.6} ms optimized {new:.6} ms {:.3}×",base/new);
    }
    Ok(())
}
