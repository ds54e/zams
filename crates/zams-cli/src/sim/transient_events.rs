//! Run complete transient decks through the CLI parser, solver and measurements.
use super::*;
use crate::machine::object;
use std::collections::BTreeMap;
use std::fmt::Write as _;

// Compare the binary time and probe samples as well as the full precision
// measurements (which can depend on steps between printed samples).
fn simulate(deck: &str, probes: &str, method: &str) -> Result<BTreeMap<String, f64>> {
    let dir = Scratch::new()?;
    let netlist = dir.0.join("event.sp");
    fs::write(&netlist, deck)?;
    let run = |threads: &str| -> Result<_> {
        let json = dir.0.join(format!("{threads}.json"));
        let wave = dir.0.join(format!("{threads}.zwf"));
        let mut args = vec![
            "--netlist".into(),
            netlist.display().to_string(),
            "--probe".into(),
            probes.into(),
            "--threads".into(),
            threads.into(),
            "--wave-out".into(),
            wave.display().to_string(),
            "--json".into(),
        ];
        if !method.is_empty() {
            args.extend(["--method".into(), method.into()]);
        }
        run_with_stats(args, || Ok(Box::new(io::sink())), Some(&json))?;
        Ok((fs::read_to_string(json)?, fs::read(wave)?))
    };
    let serial = run("1")?;
    assert!(serial == run("4")?, "thread-dependent result for {deck}");
    object(object(&serial.0)?["measurements"])?
        .into_iter()
        .map(|(name, value)| Ok((name.to_string(), value.parse()?)))
        .collect()
}

#[test]
fn uic_meyer_ring_and_latch_with_overlap() -> Result<()> {
    let ring = r#"3-stage CMOS ring oscillator, 10 fF loads
vdd vdd 0 1.8
mn0 n1 n0 0 0 nm w=1u l=0.2u
mp0 n1 n0 vdd vdd pm w=2.5u l=0.2u
mn1 n2 n1 0 0 nm w=1u l=0.2u
mp1 n2 n1 vdd vdd pm w=2.5u l=0.2u
mn2 n0 n2 0 0 nm w=1u l=0.2u
mp2 n0 n2 vdd vdd pm w=2.5u l=0.2u
c0 n0 0 10f
c1 n1 0 10f
c2 n2 0 10f
.model nm nmos(level=1 vto=0.5 kp=200u tox=5n cgso=0.3n cgdo=0.3n)
.model pm pmos(level=1 vto=-0.5 kp=80u tox=5n cgso=0.3n cgdo=0.3n)
.ic v(n0)=1.8
.tran 10p 20n uic
.meas tran t20 when v(n1)=0.9 rise=20
.meas tran t40 when v(n1)=0.9 rise=40
.end
"#;
    let latch = r#"cross-coupled inverters, both nodes in .ic
vdd vdd 0 1.8
mn0 q qb 0 0 nm w=1u l=0.2u
mp0 q qb vdd vdd pm w=2.5u l=0.2u
mn1 qb q 0 0 nm w=1u l=0.2u
mp1 qb q vdd vdd pm w=2.5u l=0.2u
c0 q 0 10f
c1 qb 0 10f
.model nm nmos(level=1 vto=0.5 kp=200u tox=5n cgso=0.3n cgdo=0.3n)
.model pm pmos(level=1 vto=-0.5 kp=80u tox=5n cgso=0.3n cgdo=0.3n)
.ic v(q)=1.8 v(qb)=0
.tran 10p 2n uic
.meas tran qend find v(q) at=2n
.end
"#;
    let ramp = ring.replace("vdd 0 1.8", "vdd 0 pwl(0 0 1n 1.8)");
    for deck in [ring, &ramp] {
        let times = simulate(deck, "v(n0),v(n1),v(n2)", "")?;
        let period = (times["t40"] - times["t20"]) / 20.;
        assert!((period - 234e-12).abs() < 3e-12, "{period}");
    }
    // Nine stages put even the state block beyond the small-system
    // ordering threshold. Check three periods after the first crossing.
    let mut large = String::from("nine stages\nvdd vdd 0 1.8\n");
    for i in 0..9 {
        let j = (i + 1) % 9;
        writeln!(large, "mn{i} n{j} n{i} 0 0 nm w=1u l=0.2u")?;
        writeln!(large, "mp{i} n{j} n{i} vdd vdd pm w=2.5u l=0.2u")?;
        writeln!(large, "c{i} n{i} 0 10f")?;
    }
    large.push_str(&ring[ring.find(".model").unwrap()..ring.find(".tran").unwrap()]);
    large.push_str(".tran 10p 5n uic\n.meas tran t2 when v(n1)=0.9 rise=2\n.meas tran t5 when v(n1)=0.9 rise=5\n.end\n");
    let times = simulate(&large, "v(n0),v(n1)", "")?;
    let period = (times["t5"] - times["t2"]) / 3.;
    assert!((period - 729e-12).abs() < 10e-12, "{period}");
    let q = simulate(latch, "v(q),v(qb)", "")?["qend"];
    assert!((q - 1.8).abs() < 1e-6, "{q}");
    Ok(())
}
