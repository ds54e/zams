//! Exercise the full netlist, step controller and measurement path.
use super::{run_with_stats, Result, Scratch};
use crate::machine::object;
use crate::zwf::Reader;
use std::{fs, io};

fn transient(deck: &str, probes: &str, max_steps: u64) -> Result<f64> {
    Ok(transient_wave(deck, probes, max_steps)?.0)
}

fn transient_wave(deck: &str, probes: &str, max_steps: u64) -> Result<(f64, Vec<u8>)> {
    let dir = Scratch::new()?;
    let netlist = dir.0.join("circuit.sp");
    fs::write(&netlist, deck)?;
    let run = |threads: usize| -> Result<_> {
        let json = dir.0.join(format!("{threads}.json"));
        let wave = dir.0.join(format!("{threads}.zwf"));
        let args = vec![
            "--netlist".into(),
            netlist.display().to_string(),
            "--probe".into(),
            probes.into(),
            "--threads".into(),
            threads.to_string(),
            "--wave-grid".into(),
            "accepted".into(),
            "--wave-out".into(),
            wave.display().to_string(),
            "--json".into(),
        ];
        run_with_stats(args, || Ok(Box::new(io::sink())), Some(&json))?;
        let report = fs::read_to_string(json)?;
        let measures = object(object(&report)?["measurements"])?;
        assert_eq!(measures.len(), 1);
        let value = measures.values().next().unwrap().parse::<f64>()?;
        Ok((fs::read(wave)?, value.to_bits()))
    };
    let serial = run(1)?;
    // Lossless recording includes time zero and each accepted endpoint.
    let steps = Reader::open(io::Cursor::new(&serial.0))?.rows() - 1;
    assert!((1..=max_steps).contains(&steps), "{steps} steps for {deck}");
    assert!(serial == run(4)?, "1T and 4T differ for {deck}");
    Ok((f64::from_bits(serial.1), serial.0))
}

#[test]
fn issue_2273_local_rails_match_grounded_stages() -> Result<()> {
    // A three-terminal BJT defaults its substrate to global ground.
    // Keep the stage isolated by returning the substrate to vee or
    // disabling the junction conductances.
    let bjt = "V1 vcc vee 5
V2 i vee pulse(0 3 1u 0.1u 0.1u 2u 5u)
Rb i b 1k
Q1 c b vee q
Rc vcc c 1k
.model q npn";
    let local_substrate = bjt.replace("vee q", "vee vee q");
    let zero_gmin = format!("{bjt}\n.options gmin=0");
    for (stage, expected) in [
        (local_substrate.as_str(), 2.5871249905693774),
        (zero_gmin.as_str(), 2.587124995781999),
        (
            "V1 vcc vee 5
V2 g vee pulse(0 3 1u 0.1u 0.1u 2u 5u)
M1 c g vee vee nm w=10u l=1u
Rd vcc c 1k
.model nm nmos vto=0.7 kp=100u",
            3.7758877395125,
        ),
        (
            "V2 i vee pulse(0 3 1u 0.1u 0.1u 2u 5u)
R1 i c 1k
D1 c vee dm
.model dm d is=1e-14",
            0.33363923394636047,
        ),
    ] {
        let body = format!("{stage}\n.tran 20n 2u\n.meas tran a avg v(c,vee)\n.end\n");
        let control = format!("Grounded stage\n{}", body.replace("vee", "0"));
        let ground = transient(&control, "v(c)", 300)?;
        assert!((ground - expected).abs() < 1e-10);
        for rail in [-5, 0] {
            let deck = format!("Stage with local return\nVss vee 0 {rail}\n{body}");
            let value = transient(&deck, "v(c,vee),i(Vss)", 300)?;
            assert!(
                (value - ground).abs() < 1e-4 * ground,
                "{value} vs {ground}"
            );
        }
    }
    Ok(())
}

#[test]
fn issue_2308_ammeter_as_only_ground_tie() -> Result<()> {
    let amp = "common-source stage, all supplies referred to vee
.model nm nmos level=1 vto=0.5 kp=200u
Vcc vcc vee 5
Vin in vee sin(2.5 1 100k)
M2 d in vee vee nm w=10u l=1u
R2 vcc d 1k
Vss vee 0 0
.tran 20n 20u
.meas tran v avg v(d,vee)
.end";
    let control = amp.replace("Vss vee 0 0", "Rss vee 0 1m");
    let reference = transient(&control, "v(d,vee)", 1100)?;
    assert!((reference - 2.0153982246333744).abs() < 1e-10);
    let value = transient(amp, "v(d,vee),i(Vss)", 1100)?;
    assert!((value - reference).abs() < 1e-7, "{value}");

    for (stop, limit, volts) in [("1m", 400, 98.564744), ("10m", 1100, 306.827982)] {
        let deck = format!(
            "mains bridge, DC minus tied to ground through a 0 V source
V1 l n sin(0 325 50)
D1 l p d
D2 n p d
D3 m l d
D4 m n d
C1 p m 470u
R1 p m 200
Vm m 0 0
.model d d
.tran 20u {stop}
.meas tran v find v(p,m) at={stop}
.end"
        );
        let control = deck.replace("Vm m 0 0", "Rm m 0 1m");
        let reference = transient(&control, "v(p,m)", limit)?;
        assert!((reference - volts).abs() < 1e-6);
        let value = transient(&deck, "v(p,m),i(Vm)", limit)?;
        assert!((value - reference).abs() < 1e-6, "{value} vs {reference}");
    }
    Ok(())
}

#[test]
fn issue_2387_mains_bridge_releases_ringing_after_diode_recovery() -> Result<()> {
    use std::time::{Duration, Instant};

    let run = |tt: &str, limit| -> Result<_> {
        let deck = format!(
            "mains transformer with leakage, bridge
V1 a 0 SIN(0 325 50)
Rp a b 5
L1 b 0 10
L2 c e 50m
K1 L1 L2 0.995
D1 c p dm
D2 e p dm
D3 0 c dm
D4 0 e dm
Rg e 0 1meg
Co p 0 1000u
Rl p 0 100
.model dm D(is=1e-9 rs=0.03 cjo=50p n=1.7 {tt})
.tran 50u 9m
.save v(p)
.meas tran vp find v(p) at=9m
.end"
        );
        let start = Instant::now();
        let (vp, bytes) = transient_wave(&deck, "v(p),v(c,e),i(l2)", limit)?;
        Ok((vp, bytes, start.elapsed()))
    };
    let (control, _, baseline) = run("", 140_000)?;
    assert!((control - 22.71637).abs() < 1e-4);
    for (tt, output, recovery, swing) in [
        ("tt=1f", control, 0.000746, 4.65),
        ("tt=2u", 22.71514, 0.013763, 6.20),
    ] {
        let (vp, bytes, elapsed) = run(tt, 200_000)?;
        assert!((vp - output).abs() < 1e-4, "{tt}, {vp}");
        // Allow scheduling jitter alongside the deterministic step bounds.
        assert!(
            elapsed < 3 * baseline + Duration::from_secs(1),
            "{tt}, {elapsed:?} vs {baseline:?}"
        );
        let mut wave = Reader::open(io::Cursor::new(bytes))?;
        let n = wave.rows();
        let time = wave.samples(0, 0..n)?;
        let at = |t| time.partition_point(|&x| x < t);
        assert_eq!(time.last(), Some(&9e-3));
        let tail = time.len() - at(6e-3);
        assert!(tail < 1000, "{tt}, {tail} points after 6 ms");
        // Pre-change accepted-grid extrema. Check the reverse current
        // pulse and the envelope separately from the oscillation phase.
        let secondary = wave.samples(2, 0..n)?;
        let ring = &secondary[at(4.1e-3)..at(4.105e-3)];
        let high = ring.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let low = ring.iter().copied().fold(f64::INFINITY, f64::min);
        assert!((high - low - swing).abs() < 0.1, "{tt}, {low}..{high}");
        let current = wave.samples(3, 0..n)?;
        let peak = current[at(4.05e-3)..at(4.09e-3)]
            .iter()
            .copied()
            .fold(0., f64::max);
        assert!((peak - recovery).abs() < 0.02 * recovery, "{tt}, {peak}");
    }
    Ok(())
}

#[test]
fn issue_2388_capacitive_cable_resolves_the_edge_and_settles() -> Result<()> {
    use zams_solve::detmath::exp;

    let deck = "source-matched cable with 50 pF at both ends, one 20 ns edge
v1 s 0 pulse(0 24 0 20n 20n 100u 200u)
rs s a 75
ca a 0 50p
t1 a 0 b 0 z0=75 td=25n
cb b 0 50p
rl b 0 10k
.tran 50n 20u
.meas tran vb find v(b) at=20u
.end";
    let (vb, bytes) = transient_wave(deck, "v(b),v(a)", 5500)?;
    let mut wave = Reader::open(io::Cursor::new(bytes))?;
    let n = wave.rows();
    let time = wave.samples(0, 0..n)?;
    let far = wave.samples(1, 0..n)?;
    let at = |t| time.partition_point(|&x| x < t);
    let arrival = at(25e-9);
    assert_eq!(time[arrival], 25e-9);
    assert!(far[..=arrival].iter().all(|v| v.abs() < 1e-10));

    // Until 3 TD, the load sees the ramp filtered by two RC poles.
    // Time constants in ns are (Rs || Z0) Ca and (Rl || Z0) Cb.
    let gain = 10_000. / 10_075.;
    let (a, b) = (1.875, 3.75 * gain);
    let ramp = |t: f64| {
        if t <= 0. {
            return 0.;
        }
        t - a - b + (b * b * exp(-t / b) - a * a * exp(-t / a)) / (b - a)
    };
    for i in arrival..at(75e-9) {
        let t = time[i] * 1e9 - 25.;
        let expected = 1.2 * gain * (ramp(t) - ramp(t - 20.));
        assert!(
            (far[i] - expected).abs() < 0.01,
            "{t} ns, {} vs {expected}",
            far[i]
        );
    }
    // First two reflected extrema on the original fine accepted grid.
    let echo = &far[at(75e-9)..at(125e-9)];
    let low = echo.iter().copied().fold(f64::INFINITY, f64::min);
    let high = echo.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!((low - 21.49066).abs() < 0.005, "{low}");
    assert!((high - 24.06691).abs() < 0.005, "{high}");
    let tail = &far[at(5e-6)..];
    assert!(tail.len() < 1500, "{} settled samples", tail.len());
    assert!(tail.iter().all(|v| (v - 24. * gain).abs() < 1e-4));
    assert!((vb - 24. * gain).abs() < 1e-6, "{vb}");
    Ok(())
}

#[test]
fn issue_2388_biased_cable_preserves_delayed_pulses() -> Result<()> {
    // Each 1 ns increment is only 1/4096 V. Both triangles miss the
    // endpoints, midpoint and TR-BDF2 stage of the 1024..1280 ns trial.
    let points = [(32, 1.), (160, -1.)]
        .into_iter()
        .flat_map(|(start, sign)| {
            (0..=64).map(move |i| {
                let v = 1. + sign * f64::from(i.min(64 - i)) / 4096.;
                format!("{}n {v}", start + i)
            })
        })
        .collect::<Vec<_>>()
        .join(" ");
    let deck = format!(
        "biased line with a matched source and a 3 Z0 load
v1 s 0 pwl(0 1 {points} 1024n 1)
rs s a 64
t1 a 0 b 0 z0=64 td=1024n
rl b 0 192
.options reltol=1e-3 method=trbdf2
.tran 256n 1280n 0 256n
.meas tran peak max v(b)
.end"
    );
    let (peak, bytes) = transient_wave(&deck, "v(b),v(s)", 200)?;
    // With Rs = Z0 the launched V + Z0 I equals the source voltage.
    // The load sees 3/4 of that wave after one flight.
    assert!((peak - 0.75 * (1. + 1. / 128.)).abs() < 1e-12, "{peak}");
    let mut wave = Reader::open(io::Cursor::new(bytes))?;
    let n = wave.rows();
    let time = wave.samples(0, 0..n)?;
    let far = wave.samples(1, 0..n)?;
    let dip = far.iter().copied().fold(f64::INFINITY, f64::min);
    assert!((dip - 0.75 * (1. - 1. / 128.)).abs() < 1e-12, "{dip}");
    let triangle = |dt: f64| (32. - dt.abs()).max(0.) / 4096.;
    for (&t, &v) in time.iter().zip(&far) {
        let expected = 0.75 * (1. + triangle(t * 1e9 - 1088.) - triangle(t * 1e9 - 1216.));
        // The quadratic interpolant can round the last cell of a ramp.
        // Its u(1-u) correction is at most 1/4 of one load increment.
        assert!(
            (v - expected).abs() <= 0.75 / 4096. / 4.,
            "{t}: {v} vs {expected}"
        );
    }
    Ok(())
}

#[test]
fn issue_2389_smooth_capacitors_match_integrated_charge() -> Result<()> {
    use std::time::{Duration, Instant};

    let bridge = "400 V half bridge, Coss = 40p + 2n/sqrt(1+|v|/5)
vin in 0 400
vg1 g1 0 pulse(0 1 1u 10n 10n 3u 10u)
vg2 g2 0 pulse(0 1 5u 10n 10n 4u 10u)
s1 in sw g1 0 sm
s2 sw 0 g2 0 sm
ca in sw C='40p+2n/sqrt(1+abs(v(in,sw))/5)'
cb sw 0 C='40p+2n/sqrt(1+abs(v(sw))/5)'
db sw in db
dc 0 sw db
l1 sw o 50u
c1 o 0 10u ic=130
r1 o 0 50
.model db d(is=1e-12 n=1 rs=0.05)
.model sm sw(vt=0.5 vh=0.1 ron=0.1 roff=10meg)
.tran 10n 20u uic
.meas tran vo find v(o) at=20u
.end";
    let charge = "Q='40p*x+20n*(sqrt(1+abs(x)/5)-1)*sgn(x)'";
    let control = bridge
        .replace("C='40p+2n/sqrt(1+abs(v(in,sw))/5)'", charge)
        .replace("C='40p+2n/sqrt(1+abs(v(sw))/5)'", charge);
    let start = Instant::now();
    let reference = transient(&control, "v(o),v(sw)", 4200)?;
    let baseline = start.elapsed();
    let start = Instant::now();
    let value = transient(bridge, "v(o),v(sw)", 4200)?;
    let elapsed = start.elapsed();
    assert!((reference - 139.28554956447314).abs() < 1e-8);
    assert!((value - reference).abs() < 1e-9, "{value} vs {reference}");
    // Allow scheduling jitter alongside the deterministic panel-work test.
    assert!(
        elapsed < 8 * baseline + Duration::from_secs(1),
        "{elapsed:?} vs {baseline:?}"
    );

    let pulse = "one capacitor, one 400 V pulse
V1 a 0 PULSE(0 400 0 1u 1u 1u 10u)
R1 a b 100
C1 b 0 C='100p+1n*exp(-v(b)/50)'
.tran 5n 5u
.meas tran q integ i(V1) from=0 to=1.5u
.end";
    let control = pulse.replace("C='100p+1n*exp(-v(b)/50)'", "Q='100p*x+50n*(1-exp(-x/50))'");
    let reference = transient(&control, "v(b),i(V1)", 1100)?;
    let value = transient(pulse, "v(b),i(V1)", 1100)?;
    // Direct branch integration includes Trap's dense current curvature.
    assert!((reference + 8.998513093601653e-8).abs() < 1e-18);
    assert!((value - reference).abs() < 1e-18, "{value} vs {reference}");

    // An identity PAR samples the same current at accepted endpoints.
    // Retain the original chord integral as a separate regression.
    let chords = |deck: &str| {
        let deck = deck.replace("integ i(V1)", "integ par('i(V1)')");
        transient(&deck, "v(b),i(V1)", 1100)
    };
    let reference = chords(&control)?;
    let value = chords(pulse)?;
    assert!((reference + 8.998370219359893e-8).abs() < 1e-18);
    assert!((value - reference).abs() < 1e-18, "{value} vs {reference}");
    Ok(())
}
