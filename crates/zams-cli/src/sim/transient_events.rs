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
    for threads in ["4", "8"] {
        assert!(
            serial == run(threads)?,
            "thread-dependent result at {threads}T for {deck}"
        );
    }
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

#[test]
fn charged_series_diodes_at_switch_events() -> Result<()> {
    let clamp = r#"inductive switch with a diode clamp to the supply rail
Vin in 0 100
Vg g 0 PULSE(0 10 0 30n 30n 2u 5u)
Lp in d 200u
Cd d 0 100p
S1 d 0 g 0 sm
Dc d cl db
Ccl cl in 100n
Rcl cl in 10k
.model sm sw(ron=0.1 roff=10meg vt=5 vh=0.5)
.model db d(is=1e-10 rs=20m cjo=50p)
.ic v(cl)=170
.tran 20n 30u 0 20n
.meas tran x max v(d)
.end
"#;
    let flyback = r#"24 V flyback, RCD clamp to the supply rail, no initial conditions
Vin in 0 24
Lp in d 50u
Ls 0 s 12.5u
K1 Lp Ls 0.98
S1 d 0 g 0 sm
Coss d 0 200p
Dcl d cl df
Ccl cl in 10n
Rcl cl in 2.2k
Do s out ds
Co out 0 100u
RL out 0 5
Vg g 0 PULSE(0 10 0 30n 30n 3.94u 10u)
.model sm sw(ron=20m roff=1meg vt=5 vh=0.5)
.model df d(is=1e-10 rs=5m cjo=50p)
.model ds d(is=1e-7 rs=10m cjo=500p)
.tran 20n 100u
.meas tran x avg v(out) from=50u to=100u
.end
"#;
    let hb = r#"400 V full bridge, 20 kHz PWM, 5 mH and 5 ohm load
vdc p 0 400
vtri tri 0 pulse(-1 1 0 25u 25u 1n 50.001u)
va ra 0 sin(0 0.8 50)
vb rb 0 sin(0 0.8 50 0 0 180)
.subckt leg r tri p a
bg g 0 v='v(r)>v(tri) ? 1 : 0'
bgn gn 0 v='1-v(g)'
s1 p a g 0 si
s2 a 0 gn 0 si
d1 a p dd
d2 0 a dd
.ends
xa ra tri p a leg
xb rb tri p b leg
la a x 5m
r1 x b 5
.model dd d(is=1e-12 rs=10m cjo=100p)
.model si sw(vt=0.5 vh=0.2 ron=10m roff=1meg)
.tran 2u 1m
.meas tran x rms i(la) from=0 to=1m
.end
"#;
    for (deck, probes, reference, tolerance) in [
        (clamp, "v(d),v(cl)", 229.2, 0.2),
        (flyback, "v(out),v(cl)", 4.907, 0.02),
        (hb, "v(a),v(b),i(la)", 3.4536, 0.005),
    ] {
        let x = simulate(deck, probes, "")?["x"];
        assert!((x - reference).abs() < tolerance, "{x}");
    }
    let peak = simulate(&clamp.replace("rs=20m", "rs=1m"), "v(d),v(cl)", "gear")?["x"];
    assert!((peak - 229.2).abs() < 0.2, "{peak}");
    Ok(())
}

#[test]
fn diffusion_charge_in_inductive_bridges() -> Result<()> {
    let bridge = r#"24 V supply: source inductance, 1N4007 bridge, reservoir capacitor
Vac a 0 SIN(0 34 50)
Ls a s 100u
D1 s p ds
D2 0 p ds
D3 n s ds
D4 n 0 ds
Co p n 1000u
RL p n 50
.model ds d(IS=14.11n N=1.984 RS=33.89m IKF=94.81 CJO=25.89p M=0.44 VJ=0.3245 TT=5.7u)
.tran 20u 2m
.meas tran vend find v(p,n) at=2m
.end
"#;
    let b4148 = r#"1 kHz bridge with 1N4148
Vac a 0 SIN(0 12 1k)
Ls a s 10u
D1 s p ds
D2 0 p ds
D3 n s ds
D4 n 0 ds
Co p n 10u
RL p n 1k
.model ds d(IS=4.35n N=1.906 RS=0.6458 IKF=0.04 CJO=7.048p VJ=0.869 M=0.03 TT=3.48n)
.tran 1u 2m
.meas tran vend find v(p,n) at=2m
.end
"#;
    for model in ["IKF=94.81", "IKF=1e6", "ISR=1n"] {
        let deck = bridge.replace("IKF=94.81", model);
        let v = simulate(&deck, "v(p,n),i(ls)", "")?["vend"];
        assert!((v - 18.60).abs() < 0.06, "{model} {v}");
    }
    // Continue through the first turn-off. A zero-volt meter isolates
    // D1's reverse peak from the other bridge leg. With a 250 ns step
    // cap the peak is -7.71 mA. Allow 0.1 mA on the adaptive mesh.
    let recovery = bridge.replace("D1 s p", "Vsense s x 0\nD1 x p").replace(
        ".tran 20u 2m",
        ".tran 20u 6m\n.meas tran ir min i(vsense) from=5m to=6m\n.meas tran iend find i(vsense) at=6m",
    );
    let currents = simulate(&recovery, "v(p,n),i(ls),i(vsense)", "")?;
    let peak = currents["ir"];
    assert!((peak + 7.71e-3).abs() < 0.1e-3, "{peak}");
    let tail = currents["iend"];
    assert!(tail.abs() < 1e-6, "{tail}");

    let v = simulate(b4148, "v(p,n),i(ls)", "")?["vend"];
    assert!((v - 10.03).abs() < 0.03, "{v}");
    Ok(())
}

#[test]
fn rounded_pulse_and_pwl_corners() -> Result<()> {
    let m = r#"two inverters, the PULSE rise ends where the PWL edge starts
.model n nmos(vto=0.35 kp=300u tox=3n cgso=2e-10 cgdo=2e-10)
.model p pmos(vto=-0.35 kp=100u tox=3n cgso=2e-10 cgdo=2e-10)
Vdd vdd 0 1.2
Va a0 0 PULSE(0 1.2 1.1n 0.5n 0.1n 2n 5n)
Ra a0 a 200
Vb b0 0 PWL(0 0 1.6n 0 1.8n 1.2)
Rb b0 b 200
M1 y a 0 0 n w=2u l=0.13u
M2 y a vdd vdd p w=4u l=0.13u
M3 z b 0 0 n w=2u l=0.13u
M4 z b vdd vdd p w=4u l=0.13u
Cy y 0 50f
Cz z 0 50f
.tran 5p 4n
.meas tran vz find v(z) at=1.7n
.end
"#;
    for (corner, expected) in [("1.6n", 1.1907), ("1.6e-9", 1.1907), ("1.601n", 1.1920)] {
        let v = simulate(&m.replace("1.6n", corner), "v(y),v(z)", "")?["vz"];
        assert!((v - expected).abs() < 0.0002, "{corner} {v}");
    }
    Ok(())
}

#[test]
fn shunt_comparator_switch_landing() -> Result<()> {
    let pk = r#"peak-current-mode buck, 10 mohm high-side current sense
Vin in 0 12
Rsns in in2 10m
S1 in2 sw g 0 smod
D1 0 sw dd
L1 sw o 22u
Vo o 0 5
* the clock sets the gate node, the comparator resets it
Vck ck 0 PULSE(0 1 0 10n 10n 100n 2u)
S2 vdd g ck 0 slx
S3 g 0 cr 0 slx
Cg g 0 10p
Bcmp cr 0 V='v(in,in2)*100>1.5 ? 1 : 0'
Vdd vdd 0 5
.model slx sw(vt=0.5 vh=0 ron=100 roff=1g)
.model smod sw(vt=2.5 vh=0.5 ron=0.05 roff=1meg)
.model dd d(is=1e-9 rs=0.02 cjo=100p)
.tran 20n 60u
.meas tran pk max i(L1) from=40u
.end
"#;
    let low = r#"peak-current-mode buck, 10 mohm high-side current sense
Vin in gs 12
Rsns gs 0 10m
Rw in in2 1m
S1 in2 sw g 0 smod
D1 0 sw dd
L1 sw o 22u
Vo o 0 5
* the clock sets the gate node, the comparator resets it
Vck ck 0 PULSE(0 1 0 10n 10n 100n 2u)
S2 vdd g ck 0 slx
S3 g 0 cr 0 slx
Cg g 0 10p
Bcmp cr 0 V='(-v(gs))*100>1.8 ? 1 : 0'
Vdd vdd 0 5
.model slx sw(vt=0.5 vh=0 ron=100 roff=1g)
.model smod sw(vt=2.5 vh=0.5 ron=0.05 roff=1meg)
.model dd d(is=1e-9 rs=0.02 cjo=100p)
.tran 20n 60u
.meas tran pk max i(L1) from=40u
.end
"#;
    for (deck, expected) in [(pk, 1.5003), (low, 1.8003)] {
        let peak = simulate(deck, "v(cr),v(g),i(l1)", "")?["pk"];
        assert!((peak - expected).abs() < 0.0002, "{peak}");
    }
    Ok(())
}
