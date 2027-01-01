//! Replay discontinuities through the netlist front end and compare every
//! accepted time and sample in the lossless waveform, including signed zeros.
use std::{fs, process::Command};

#[path = "support/test_dir.rs"]
mod test_dir;

fn transient(cards: &str, probes: &str, method: &str) -> String {
    let run = |threads: &str| {
        let dir = test_dir::create("jump");
        fs::write(dir.join("case.sp"), cards).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "sim",
                "case.sp",
                "--probe",
                probes,
                "--threads",
                threads,
                "--method",
                method,
                "--wave-grid",
                "accepted",
                "--wave-out",
                "run.zwf",
            ])
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{method} {threads}T {log}\n{cards}");
        let wave = fs::read(dir.join("run.zwf")).unwrap();
        fs::remove_dir_all(dir).unwrap();
        (log, wave)
    };
    // Some converters take millions of accepted steps. Run the independent
    // replays concurrently, each with its own waveform and working directory.
    std::thread::scope(|scope| {
        let four = scope.spawn(|| run("4"));
        let eight = scope.spawn(|| run("8"));
        let (log, wave) = run("1");
        assert!(!wave.is_empty());
        for (threads, replay) in [(4, four), (8, eight)] {
            let (other, bytes) = replay.join().unwrap();
            assert_eq!(log, other);
            assert!(wave == bytes, "{method} 1T vs {threads}T\n{cards}");
        }
        log
    })
}

fn measurement(log: &str, name: &str) -> f64 {
    log.lines()
        .find_map(|s| s.strip_prefix(&format!("{name} = ")))
        .unwrap_or_else(|| panic!("{log}"))
        .parse()
        .unwrap()
}

fn check(log: &str, name: &str, target: f64, tolerance: f64) {
    let value = measurement(log, name);
    assert!(
        (value - target).abs() <= tolerance,
        "{name} expected {target}, got {value}"
    );
}

#[test]
fn issue_2378_dependent_voltage_drives_charge_at_switch_edges() {
    for (law, high) in [
        ("E1 out 0 x out 1e5", 1000. / 1010. * 1e5 / 100001.),
        ("E1 out 0 x 0 1", 1000. / 1010.),
        ("B1 out 0 V=v(x)", 1000. / 1010.),
        ("Vs x x2 0\nRx x2 0 1k\nH1 out 0 Vs 1k", 500. / 510.),
        ("R1 x n 1k\nR2 n out 1k\nE1 out 0 0 n 1e5", -0.980373),
    ] {
        let cards = format!(
            "opamp
Vref ref 0 1
Vck ck 0 PULSE(0 5 5u 10n 10n 10u 20u)
S1 ref x ck 0 sw
Rpd x 0 1k
{law}
CL out 0 100p
.model sw sw(vt=2.5 vh=0.1 ron=10 roff=1g)
.tran 10n 30u
.meas tran v1 find v(out) at=4u
.meas tran v2 find v(out) at=10u
.meas tran v3 find v(out) at=19u
.end"
        );
        let log = transient(&cards, "v(x),v(out)", "trap");
        check(&log, "v1", 0., 1.1e-6);
        check(&log, "v2", high, 1e-6);
        check(&log, "v3", 0., 1.1e-6);
        if law == "E1 out 0 x 0 1" {
            let current = cards
                .replace(
                    "S1 ref x ck 0 sw",
                    "Vs ck sense 0\nRc sense 0 1k\nW1 ref x Vs sw",
                )
                .replace("sw(vt=2.5 vh=0.1", "csw(it=2.5m ih=0.1m");
            let log = transient(&current, "v(x),v(out)", "trap");
            check(&log, "v2", high, 1e-6);
            check(&log, "v3", 0., 1.1e-6);
        }
    }
}

#[test]
fn issue_2378_delayed_step_reaches_buffer_load() {
    for path in [
        "Rs i a 50\nT1 a 0 q 0 z0=50 td=2n",
        "G1 0 q i 0 0.02 TD=2n\nRs q 0 50",
    ] {
        let cards = format!(
            "line
V1 i 0 PWL(0 0 5.005n 0 5.005n 2)
{path}
Rl q 0 50
E1 z 0 q 0 1
C1 z 0 1p
.tran 10p 20n
.meas tran v1 find v(z) at=6.9n
.meas tran v2 find v(z) at=12n
.end"
        );
        let log = transient(&cards, "v(q),v(z)", "trap");
        check(&log, "v1", 0., 1e-10);
        check(&log, "v2", 1., 1e-10);
    }
}

#[test]
fn issue_2378_dependent_voltage_drives_meyer_gate() {
    let cards = "mosgate
Vref ref 0 1
Vck ck 0 PULSE(0 5 5u 10n 10n 10u 20u)
S1 ref x ck 0 sw
Rpd x 0 1k
E1 g 0 x 0 1
M1 out g 0 0 nm W=10u L=1u
Rd ref out 1k
.model nm nmos(level=1 vto=0.4 kp=200u tox=10n cgso=0.3n cgdo=0.3n)

.model sw sw(vt=2.5 vh=0.1 ron=10 roff=1g)
.tran 10n 30u
.meas tran v1 find v(out) at=4u
.meas tran v2 find v(out) at=10u
.meas tran v3 find v(out) at=19u
.end";
    let log = transient(cards, "v(g),v(out)", "trap");
    check(&log, "v1", 1., 1e-6);
    check(&log, "v2", 0.65167, 2e-4);
    check(&log, "v3", 1., 1e-6);
}

#[test]
fn issue_2381_switched_load_brackets_the_supply_current_jump() {
    let clock = "behavioral switch from a 1 V supply to 1 nF, closed by a clock edge at 1 us
Vc ck 0 PULSE(0 1 1u 10n 10n 1u 4u)
Rt ck t 100
Ct t 0 1p
Vs s 0 1
R9 s q R='v(t)>0.5 ? 1k : 1e9'
Cq q 0 1n
.ic v(q)=0
.tran 10n 2.2u
.meas tran x find v(q) at=1.5u
.meas tran closed WHEN i(vs)=-0.5m FALL=1
.meas tran opened WHEN i(vs)=-0.2m RISE=1
.end";
    let ramp = "the same switch, closed by a 10 us ramp at 6.95 us
Vt tri 0 PULSE(0 1 0 9.999u 1n 1p 10u)
Rt tri t 100
Ct t 0 1p
Vs s 0 1
R9 s q R='v(t)>0.695 ? 1k : 1e12'
Cq q 0 1n
.ic v(q)=0
.tran 0.1u 9.5u
.meas tran x find v(q) at=9u
.meas tran closed WHEN i(vs)=-0.5m FALL=1
.end";
    let current = clock.replace(
        "R9 s q R='v(t)>0.5 ? 1k : 1e9'",
        "B9 s q I='v(t)>0.5 ? v(s,q)/1k : v(s,q)/1e9'",
    );
    for method in ["trap", "gear", "be", "trbdf2"] {
        for (cards, sample, close) in [
            (clock, 1.5e-6, 1.0051e-6),
            (current.as_str(), 1.5e-6, 1.0051e-6),
            (ramp, 9e-6, 6.949405e-6),
        ] {
            let log = transient(cards, "v(t),v(q),i(vs)", method);
            // The control RC delays each linear ramp by 100 ps. Use the
            // supply current to locate the actual change of conductance.
            check(&log, "closed", close, 1e-12);
            if cards != ramp {
                check(&log, "opened", 2.0151e-6, 1e-12);
            }
            let elapsed = (sample - close) / 1e-6;
            // Time since closing in units of Ron*C. BE is first order.
            let tolerance = if method == "be" { 0.002 } else { 0.0007 };
            check(&log, "x", 1. - (-elapsed).exp(), tolerance);
        }
    }
}

fn dc(cards: &str, probes: &str) -> Vec<Vec<f64>> {
    let dir = test_dir::create("regulator");
    fs::write(dir.join("case.sp"), cards).unwrap();
    let run = |threads: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["dc", "case.sp", "--probe", probes, "--threads", threads])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{threads}T {}\n{cards}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout)
            .unwrap()
            .lines()
            .skip(1)
            .map(|line| {
                line.split(',')
                    .map(|v| v.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let one = run("1");
    let bits = |rows: &[Vec<f64>]| {
        rows.iter()
            .flatten()
            .map(|x| x.to_bits())
            .collect::<Vec<_>>()
    };
    for threads in ["4", "8"] {
        assert_eq!(bits(&one), bits(&run(threads)), "{threads}T");
    }
    fs::remove_dir_all(dir).unwrap();
    one
}

#[test]
fn issue_2380_regulator_reaches_the_linear_region_of_a_limited_amplifier() {
    let shunt =
        "5 V shunt regulator: op amp with 0 V to 5 V output range and a gain of 1e6 drives an NPN
.model qn npn is=5f bf=200 vaf=100
vin in 0 7
r0 in out 100
q1 out b 0 qn
e1 y 0 value={max(0,min(5,1e6*(v(fb)-2.5)))}
rb y b 1k
r1 out fb 10k
r2 fb 0 10k
.op
.end";
    for cards in [
        shunt.to_owned(),
        shunt.replace("e1 y 0 value=", "B1 y 0 V="),
        shunt.replace(
            "max(0,min(5,1e6*(v(fb)-2.5)))",
            "limit(1e7*(v(fb)-2.5),0,5)",
        ),
    ] {
        let rows = dc(&cards, "v(out),v(y),v(b)");
        let [out, amp, base] = rows[0][..] else {
            panic!()
        };
        let gain = if cards.contains("1e7") { 1e7 } else { 1e6 };
        assert!((out - 5. - 2. * amp / gain).abs() < 1e-10);
        assert!((amp - 0.844).abs() < 0.002 && (base - 0.749).abs() < 0.002);
    }
    let series = "10 ohm load, NPN pass device x10, NPN driver, limited error amplifier
.model qn npn is=5f bf=200 vaf=100 rb=20 rc=1 ikf=100m ise=1f ne=1.5
vin in 0 12
rl out 0 10
q1 in b out qn 10
q2 b2 x 0 qn
ro b2 b 100
rb in b 1k
e1 x 0 value={max(0,min(5,1e6*(v(fb)-2.5)))}
r1 out fb 10k
r2 fb 0 10k
.dc vin 0 30 0.3
.end";
    let sweep = dc(series, "v(out)");
    assert_eq!(sweep.len(), 101);
    for row in &sweep[32..] {
        assert!((row[1] - 5.000001).abs() < 2e-6, "{row:?}");
    }
}

#[test]
fn issue_2399_symmetric_coupled_bridge_charges_from_zero() {
    let bridge = "body diodes of an H-bridge, transformer primary between the legs, uic
V1 i 0 48
D1 a i dp
D2 0 a dp
D3 b i dp
D4 0 b dp
L1 a b 500u
L2 s 0 500u
K1 L1 L2 0.998
Rs s 0 20
.model dp d(is=1e-9 n=1.5 rs=30m cjo=100p)
.tran 50n 6u uic
.meas tran va FIND v(a) AT=5u
.end";
    for method in ["trap", "gear", "be", "trbdf2"] {
        for supply in [48., 5.] {
            let cards = if supply == 48. {
                bridge.to_owned()
            } else {
                bridge.replace("0 48", "0 5").replace(
                    ".end",
                    ".meas tran vb FIND v(b) AT=5u\n.meas tran ip FIND i(l1) AT=5u\n.end",
                )
            };
            let log = transient(&cards, "v(a),v(b),i(l1),i(l2)", method);
            check(&log, "va", supply / 2., 1e-6);
            if supply == 5. {
                check(&log, "vb", supply / 2., 1e-6);
                check(&log, "ip", 0., 1e-10);
            }
        }
    }
}

#[test]
fn issue_2383_rshunt_matches_physical_winding_returns() {
    let shunt = "shunt across winding cut
Vin in 0 PWL(0 0 1u 1)
D1 0 in dm
.model dm d(is=1e-14 cjo=1p)
L1 in p 25u
L2 p out 20u
RL out 0 5
.option rshunt=100
.tran 10n 3u
.meas tran vp find v(p) at=2u
.meas tran ia find i(l1) at=2u
.meas tran ib find i(l2) at=2u
.end";
    let resistors = shunt.replace(
        ".option rshunt=100",
        "Rin in 0 100\nRp p 0 100\nRo out 0 100",
    );
    for method in ["trap", "gear", "be", "trbdf2"] {
        let probes = "v(p),i(l1),i(l2)";
        let log = transient(shunt, probes, method);
        let reference = transient(&resistors, probes, method);
        for name in ["vp", "ia", "ib"] {
            check(&log, name, measurement(&reference, name), 1e-12);
        }
        let leakage = measurement(&log, "vp") / 100.;
        assert!(leakage > 0.004);
        assert!((measurement(&log, "ia") - measurement(&log, "ib") - leakage).abs() < 1e-12);
    }
}

fn check_winding(log: &str) {
    check(log, "kcl", 0., 1e-9);
    // Across 1 ps on either side of turn-off, even 200 V can change
    // the winding flux linkage by at most 4e-10 V s.
    let before = measurement(log, "before");
    let after = measurement(log, "after");
    assert!(
        before.abs() > 1e-6 && (after - before).abs() < 4e-10,
        "{log}"
    );
}

#[test]
fn issue_2383_buck_and_flyback_preserve_winding_constraints() {
    let buck = "half bridge with body diodes drives two inductors in series
Vin in 0 100
S1 in a g1 0 swh
Da a in dh
Db 0 a dh
Vg1 g1 0 PULSE(0 5 0 20n 20n 4.9u 10u)
L1 a p 25u
L2 p b 20u
R1 b 0 5
.model swh sw(vt=2.5 vh=0.1 ron=50m roff=1meg)
.model dh d(is=1e-9 n=1.5 rs=50m cjo=150p)
.tran 50n 20u
.meas tran x FIND i(l1) AT=20u
.meas tran kcl FIND PAR('i(l1)-i(l2)') AT=3u
.meas tran before FIND PAR('25u*i(l1)') AT=4930.399n
.meas tran after FIND PAR('25u*i(l1)') AT=4930.401n
.end";
    let flyback = "24 V flyback, leakage as a separate inductor, RCD clamp
Vin in 0 24
Lk in p 1u
Lm p sw 50u
Ls 0 s 12.5u
K1 Lm Ls 0.9999
S1 sw 0 g 0 swm
Coss sw 0 200p
Dc sw cl dm
Cc cl 0 22n
Rc cl 0 20k
D1 s o dm
C1 o 0 100u
RL o 0 10
Vg g 0 PULSE(0 5 1u 50n 50n 3u 10u)
.model swm sw(vt=2.5 vh=0.1 ron=50m roff=1meg)
.model dm d(is=1e-9 n=1.1 rs=50m cjo=200p)
.tran 50n 100u
.meas tran x FIND v(o) AT=100u
.meas tran kcl FIND PAR('i(lk)-i(lm)') AT=3u
.meas tran before FIND PAR('50u*i(lm)+24.9975u*i(ls)') AT=4075.999n
.meas tran after FIND PAR('50u*i(lm)+24.9975u*i(ls)') AT=4076.001n
.end";
    for method in ["trap", "gear", "be", "trbdf2"] {
        for (cards, probe, expected) in [
            (buck, "i(l1),i(l2),v(p)", 6.20483),
            (flyback, "v(o),v(p),i(lk),i(lm)", 5.5626),
        ] {
            let log = transient(cards, probe, method);
            check_winding(&log);
            check(&log, "x", expected, 0.02);
        }
    }
}

#[test]
fn issue_2382_ct_and_pp_preserve_winding_constraints() {
    let ct = "one-switch converter, center-tapped rectifier, output choke
Vin in 0 24
L1 in a 200u
L3 s1 0 800u
L4 0 s2 800u
K1 L1 L3 0.995
K2 L1 L4 0.995
K3 L3 L4 0.995
S1 a 0 g1 0 swm
Vg1 g1 0 PULSE(0 5 1u 20n 20n 4u 10u)
Rs1 a x1 100
Cs1 x1 0 1n
D1 s1 r dm
D2 s2 r dm
Lo r out 100u
Co out 0 47u
RL out 0 20
.model swm sw(vt=2.5 vh=0.1 ron=20m roff=1meg)
.model dm d(is=1e-9 n=1.1 rs=20m cjo=200p)
.tran 100n 60u
.meas tran vo FIND v(out) AT=60u
.meas tran kcl FIND PAR('i(l3)-i(l4)+i(lo)') AT=3u
.meas tran before FIND PAR('100u*i(lo)') AT=5030.399n
.meas tran after FIND PAR('100u*i(lo)') AT=5030.401n
.end";
    let pp = "push-pull converter, center-tapped rectifier, output choke
Vin in 0 24
L1 in a 200u
L2 b in 200u
L3 s1 0 800u
L4 0 s2 800u
K1 L1 L2 0.995
K2 L1 L3 0.995
K3 L1 L4 0.995
K4 L2 L3 0.995
K5 L2 L4 0.995
K6 L3 L4 0.995
S1 a 0 g1 0 swm
S2 b 0 g2 0 swm
Vg1 g1 0 PULSE(0 5 1u 20n 20n 4u 10u)
Vg2 g2 0 PULSE(0 5 6u 20n 20n 4u 10u)
Dz1 0 a dm
Dz2 0 b dm
Rs1 a x1 100
Cs1 x1 0 1n
Rs2 b x2 100
Cs2 x2 0 1n
D1 s1 r dm
D2 s2 r dm
Lo r out 100u
Co out 0 47u
RL out 0 20
.model swm sw(vt=2.5 vh=0.1 ron=20m roff=1meg)
.model dm d(is=1e-9 n=1.1 rs=20m cjo=200p)
.tran 100n 60u
.meas tran vo FIND v(out) AT=60u
.meas tran kcl FIND PAR('i(l3)-i(l4)+i(lo)') AT=3u
.meas tran before FIND PAR('100u*i(lo)') AT=5030.399n
.meas tran after FIND PAR('100u*i(lo)') AT=5030.401n
.end";
    // Float the entire secondary, including its load. Pinning a voltage
    // rate cannot supply the missing voltage reference, even with UIC.
    let island = ct
        .replace("s1 0 800u", "s1 ct 800u")
        .replace("0 s2 800u", "ct s2 800u")
        .replace("Co out 0", "Co out ct")
        .replace("RL out 0", "RL out ct");
    let dir = test_dir::create("island");
    fs::write(dir.join("case.sp"), island).unwrap();
    for (flag, reason) in [
        (None, "singular"),
        (Some("--uic"), "underdetermined jump state"),
    ] {
        for workers in ["1", "4", "8"] {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args(["sim", "case.sp", "--probe", "v(out)", "--threads", workers])
                .args(flag)
                .output()
                .unwrap();
            let log = String::from_utf8(out.stderr).unwrap();
            assert_eq!(out.status.code(), Some(4), "{log}");
            assert!(log.contains(reason), "{log}");
        }
    }
    fs::remove_dir_all(dir).unwrap();
    for method in ["trap", "gear", "be", "trbdf2"] {
        for (cards, probe, expected) in [(ct, "v(out),v(r)", 5.77385), (pp, "v(out),v(r)", 9.88529)]
        {
            let log = transient(cards, probe, method);
            check_winding(&log);
            check(&log, "vo", expected, 0.02);
        }
    }
}
