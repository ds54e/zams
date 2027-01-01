//! In-sample S0 replay. Each historical class counts once. Parent and fix
//! commits below identify the trigger within each broader regression test.
//! On snapshots predating result/3, replay the indicated case with the same
//! worker budgets and omit the unavailable resolved-policy metadata check.
#![forbid(unsafe_code)]

use zams_api::result_v3::VerificationVerdict as Verdict;
use zams_solve::{linear::Backend, parse_netlist, Circuit, Config, Method, Result, Simulator};

struct Replay {
    workers: usize,
    bits: Vec<u64>,
    witnesses: Vec<bool>,
    multiple_roots: bool,
    unresolved: bool,
}

impl Replay {
    fn new(workers: usize) -> Self {
        Self {
            workers,
            bits: vec![],
            witnesses: vec![],
            multiple_roots: false,
            unresolved: false,
        }
    }

    fn record(&mut self, values: &[f64]) {
        assert!(values.iter().all(|v| v.is_finite()), "{values:?}");
        self.bits.extend(values.iter().map(|v| v.to_bits()));
    }

    fn dc(&mut self, c: &Circuit) -> Result<Vec<f64>> {
        c.set_osdi_workers(self.workers);
        let x = c.dc(0., &Backend::Auto)?;
        self.record(&x);
        Ok(x)
    }

    fn start(&mut self, c: Circuit, method: Method, h: f64, adaptive: bool) -> Result<Simulator> {
        let config = Config {
            method,
            initial_step: h,
            max_step: h,
            adaptive,
            osdi_workers: self.workers,
            ..Config::default()
        };
        let policy = c.resolved_policy(&config)?;
        let shunt = policy.shunt_policy.rshunt.map_or(0.0, f64::recip);
        assert_eq!(shunt.to_bits(), 0.0_f64.to_bits(), "permanent shunt (S)");
        let sim = Simulator::new(c, config, vec![], true)?;
        self.record(&sim.x);
        Ok(sim)
    }

    fn step(&mut self, sim: &mut Simulator, stop: f64) -> Result<()> {
        let step = sim.step(stop)?.0;
        assert!(step.end > step.start && step.end <= stop);
        self.record(&[step.end]);
        self.record(&step.last);
        Ok(())
    }
}

fn close(got: f64, expected: f64, tolerance: f64) {
    assert!(
        (got - expected).abs() <= tolerance,
        "{got:e} vs {expected:e} ± {tolerance:e}"
    );
}

// 678285f57 -> 01918375c. TNOM follows the declaring scope.
fn temperature(r: &mut Replay) -> Result<()> {
    for (model, nominal) in [
        (".model rt r res=2k tc1=.004", 18.),
        (".model rt r res=2k tc1=.004 tnom=32", 32.),
    ] {
        let mut currents = vec![];
        for temp in [38, 78] {
            let c = parse_netlist(&format!(
                ".option tnom=18 temp={temp}
                 {model}
                 Vext a 0 1.2
                 Vlocal b 0 1.2
                 .subckt pair p q
                 .option tnom=48
                 Rext p 0 rt
                 Rlocal q 0 2k tc1=.004
                 .ends
                 X1 a b pair"
            ))?;
            let x = r.dc(&c)?;
            for (name, tnom) in [("vext", nominal), ("vlocal", 48.)] {
                let i = -x[c.branch(name).unwrap().0];
                close(
                    i,
                    1.2 / (2000. * (1. + 0.004 * (f64::from(temp) - tnom))),
                    2e-17,
                );
                currents.push(i);
            }
        }
        r.witnesses
            .push(currents[0] - currents[2] > 4e-5 && currents[1] - currents[3] > 4e-5);
    }
    // A junction's absolute TEMP suppresses DTEMP, in either card order.
    let mut junction = |temp, local: &str| -> Result<_> {
        let c = parse_netlist(&format!(
            ".option temp={temp} tnom=40\n.model j d(is=1e-14 tnom=25)\nVf p 0 .55\nD1 p 0 j {local}"
        ))?;
        Ok(-r.dc(&c)?[c.branch("vf").unwrap().0])
    };
    let cold = junction(25, "")?;
    let hot = junction(65, "")?;
    for local in ["dtemp=40", "temp=65 dtemp=9", "dtemp=-5 temp=65"] {
        close(junction(25, local)?, hot, hot.abs() * 1e-12);
    }
    r.witnesses.push(hot > 2. * cold && cold > 1e-7);
    Ok(())
}

// 678285f57 -> 01918375c. The final local M replaces an earlier one.
fn multiplier(r: &mut Replay) -> Result<()> {
    for n in [2, 3, 7] {
        let mut wave = |cards: &str| -> Result<Vec<f64>> {
            let c = parse_netlist(&format!(
                "* parallel load\nVin a 0 PWL(0 .5 8n 2.5)\n{cards}"
            ))?;
            let row = c.branch("vin").unwrap().0;
            let mut values = vec![-r.dc(&c)?[row]];
            let mut sim = r.start(c, Method::BackwardEuler, 1e-9, false)?;
            for _ in 0..4 {
                r.step(&mut sim, 6e-9)?;
                values.push(-sim.x[row]);
            }
            Ok(values)
        };
        let copies: String = (0..n).map(|k| format!("R{k} a 0 1024\n")).collect();
        let explicit = wave(&copies)?;
        let scaled = wave(&format!("R1 a 0 1024 m=5 M={n}"))?;
        for (k, (&x, &y)) in scaled.iter().zip(&explicit).enumerate() {
            close(x, y, 1e-16);
            close(x, (0.5 + 0.25 * k as f64) * f64::from(n) / 1024., 1e-16);
        }

        // Equal total width and per-finger W. Only the shared layout
        // changes the average distance to the isolation edges (KVTH0).
        let mos = |id, w, nf, m| {
            format!("M{id} a g 0 0 nch w={w}u l=.5u sa=.3u sb=.3u sd=.4u nf={nf} m={m}\n")
        };
        let mut bank = |devices: String, stress: &str| {
            wave(&format!(
                ".option gmin=0\n.model nch nmos level=54 vth0=.45 kvth0={stress}\nVg g 0 1.1\n{devices}"
            ))
        };
        let single = bank(mos(0, 2, 1, 1), "2e-8")?;
        let parallel = bank((0..n).map(|k| mos(k, 2, 1, 1)).collect(), "2e-8")?;
        let scaled_mos = bank(mos(0, 2, 1, n), "2e-8")?;
        let fingers = bank(mos(0, 2 * n, n, 1), "2e-8")?;
        let plain_m = bank(mos(0, 2, 1, n), "0")?;
        let plain_nf = bank(mos(0, 2 * n, n, 1), "0")?;
        // At fixed width per finger, disabling stress removes the DC shift.
        close(plain_m[0], plain_nf[0], 1e-10 * plain_m[0]);
        for (k, &i) in scaled_mos.iter().enumerate() {
            close(i, parallel[k], 2e-11 * i.abs());
            close(i, f64::from(n) * single[k], 2e-11 * i.abs());
        }
        r.witnesses.push(
            scaled[4] > 2. * scaled[0]
                && single[0] > 1e-6
                && (fingers[0] - scaled_mos[0]).abs() > 0.001 * scaled_mos[0],
        );
    }
    Ok(())
}

// d7f4289c8 -> d898e4421 (#1602). The old low-BV knee skipped the
// microamp root. Probe the actual F and Q stamps at each solved bias.
fn jacobian(r: &mut Replay) -> Result<()> {
    for (device, drive, scale) in [
        (
            "D1 0 d j\n.model j d(level=1 is=1e-14 bv=.2 ibv=1m cjo=.2p)",
            "I1 0 d PWL(0 1.5u 10n 6u)",
            6e-6,
        ),
        (
            "M1 d g 0 0 n w=4u l=.5u\n.model n nmos level=1 vto=.45 kp=100u lambda=.05",
            "Vg g 0 PWL(0 .8 10n 1.2)\nVdd v 0 1.5\nR1 v d 2k",
            1e-3,
        ),
        (
            "M1 d g 0 0 n w=4u l=.5u\n.model n nmos level=54 vth0=.45",
            "Vg g 0 PWL(0 .8 10n 1.2)\nVdd v 0 1.5\nR1 v d 2k",
            1e-3,
        ),
    ] {
        let c = parse_netlist(&format!(
            ".option gmin=0 reltol=1e-12 abstol=1e-18 vntol=1e-14\n{device}\n{drive}\nC1 d 0 1p"
        ))?;
        let d = c.node("d").unwrap().0;
        let gate = c.node("g").map(|n| n.0);
        let dc = r.dc(&c)?;
        let mut seed = dc.clone();
        seed[d] *= 0.8;
        let other = c.dc_op(0., &seed, &Backend::Auto)?;
        r.record(&other);
        r.multiple_roots |= (other[d] - dc[d]).abs() > 1e-8;
        let mut sim = r.start(c, Method::BackwardEuler, 1e-9, false)?;
        let mut q = sim.circuit.charges_at(0., &sim.x)?;
        for k in 0..=6 {
            let start = sim.time;
            if k != 0 {
                r.step(&mut sim, 10e-9)?;
            }
            let t = sim.time;
            let x = if k == 0 { dc.as_slice() } else { &sim.x };
            let c = &sim.circuit;
            let flow = |v: &[f64]| {
                if k == 0 {
                    c.dc_residual(t, v)
                } else {
                    c.flow(t, v)
                }
            };
            let (g, cap) = if k == 0 {
                c.jacobians(t, x)?
            } else {
                c.transient_jacobians(t, x)?
            };
            let next = c.charges_at(t, x)?;
            for (i, f) in flow(x)?.into_iter().enumerate() {
                let storage = if k == 0 {
                    0.
                } else {
                    (next[i] - q[i]) / (t - start)
                };
                // Backward Euler solves F(x_k) + (Q_k - Q_prev)/dt = 0.
                let residual = f + storage;
                r.record(&[residual]);
                let bound = 256. * f64::EPSILON * scale;
                assert!(
                    residual.abs() <= bound,
                    "{device} step {k} row {i}: {residual:e} > {bound:e}"
                );
            }
            q = next;
            // Resolve transconductance as well as output conductance.
            // Central differences use the same state, without a new solve.
            for j in [Some(d), gate].into_iter().flatten() {
                let h = 1e-6;
                let mut displaced = x.to_vec();
                displaced[j] += h;
                let fp = flow(&displaced)?[d];
                let qp = c.charges_at(t, &displaced)?[d];
                displaced[j] -= 2. * h;
                let fm = flow(&displaced)?[d];
                let qm = c.charges_at(t, &displaced)?[d];
                let slope = (fp - fm) / (2. * h);
                r.unresolved |= (fp - fm).abs() <= 64. * f64::EPSILON * scale;
                close(g.get(d, j), slope, 1e-6 * slope.abs());
                let dq = (qp - qm) / (2. * h);
                let roundoff = 8. * f64::EPSILON * qp.abs().max(qm.abs()) / h;
                close(cap.get(d, j), dq, 1e-6 * dq.abs() + roundoff);
                if j == d {
                    r.witnesses.push(dq > 9e-13);
                }
                r.record(&[g.get(d, j), cap.get(d, j)]);
            }
        }
        let swing = sim.x[d] - dc[d];
        r.witnesses.push(if gate.is_some() {
            swing < -0.01
        } else {
            dc[d] > 0.01 && dc[d] < 0.07 && swing > 0.001
        });
    }
    Ok(())
}

// f66325d65 -> 50c5e0d88 (#1719). Independent arithmetic for the
// same smooth corner used to leave a tiny step and corrupt C*dV/dt.
fn corners(r: &mut Replay) -> Result<()> {
    use zams_solve::{parse_spice_str, GROUND};
    for delayed in [false, true] {
        let clock = if delayed {
            ""
        } else {
            "Vrepeat b 0 PWL(0 0 8.5n 1 42.5n 1 51n 0 85n 0) R=0"
        };
        let deck = parse_spice_str(
            &format!(
                "triangle current
             Vtri t 0 PULSE(0 .8 0 42.5n 42.5n 0 85n)
             Vsense t load 0
             Cload load 0 21.25p
             Vclk a 0 PULSE(0 1 0 8.5n 8.5n 34n 85n)
             Ra a 0 2k
             {clock}
             Rb b 0 2k"
            ),
            None,
        )?;
        for method in [Method::SpiceTrap, Method::TrBdf2] {
            let mut b = deck.builtin_builder()?;
            if delayed {
                let input = b.node("a");
                let output = b.node("b");
                let tap = b.delay_tap(85. * 1e-9)?;
                b.vccs(tap.a, GROUND, input, GROUND, -1.);
                b.vccs(GROUND, output, tap.y, GROUND, 0.0005);
            }
            let c = b.build()?;
            let meter = c.branch("vsense").unwrap().0;
            let load = c.node("load").unwrap().0;
            let clock = c.node("b").unwrap().0;
            let mut sim = r.start(c, method, 1.7e-9, true)?;
            let mut reversals = 0;
            let mut rising = true;
            let mut clock_high = false;
            while sim.time < 850e-9 {
                let before = sim.time;
                let voltage = sim.x[load];
                r.step(&mut sim, 850e-9)?;
                assert!(
                    sim.time - before > 1e-16,
                    "{method:?} delayed={delayed} t={before:e} -> {:e}",
                    sim.time
                );
                let up = sim.x[load] > voltage;
                reversals += usize::from(up != rising);
                rising = up;
                clock_high |= sim.time > 85e-9 && sim.x[clock] > 0.99;
                close(sim.x[meter], if up { 4e-4 } else { -4e-4 }, 4e-11);
            }
            r.witnesses.push(clock_high && reversals == 19);
        }
    }
    Ok(())
}

// d37442771 -> 179e0a369. A gate stores intrinsic charge even with
// every other transistor terminal grounded. Project once, then release.
fn floating(r: &mut Replay) -> Result<()> {
    use zams_solve::{CircuitBuilder, FloatPolicy, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let gate = b.node("gate");
    b.voltage(rail, GROUND, Source::Dc(1.5));
    b.capacitor(gate, rail, 30e-15);
    b.capacitor(gate, GROUND, 20e-15);
    let mut mos = Mos1::new(MosType::Nmos, GROUND, gate, GROUND, GROUND);
    mos.cox = 4e-3;
    mos.vth = -0.15;
    b.mos1(mos);
    let mut c = b.build()?;
    c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
    let neutral = c.charges_at(0., &c.initial())?[gate.0];
    let mut sim = r.start(c, Method::BackwardEuler, 0.0625, false)?;
    let bias = sim.x[gate.0];
    let (conductance, _) = sim.circuit.transient_jacobians(0., &sim.x)?;
    assert_eq!(conductance.get(gate.0, gate.0), 0.0, "gate shunt (S)");
    loop {
        close(sim.x[gate.0], bias, 1e-12);
        let q = sim.circuit.charges_at(sim.time, &sim.x)?[gate.0];
        close(q, neutral, 1e-25);
        r.record(&[q]);
        if sim.time == 1.0 {
            break;
        }
        r.step(&mut sim, 1.0)?;
    }
    r.witnesses
        .push(neutral.abs() > 1e-18 && (0.1..0.89).contains(&bias));
    Ok(())
}

// d7e06a17f -> b4dad2ee9 (#1742). A finite short stores nothing.
// The same signed card on a free node must fail the energy check.
fn capacitance(r: &mut Replay) -> Result<()> {
    let source = "Vin in 0 PWL(0 0 2n 1)\nR1 in x 1k";
    let mut reference = None;
    for cards in [
        "Cload x 0 1p\nCextra x 0 .5p",
        "Cneg x X -2p\nCload x 0 1p\nCextra x 0 .5p",
        "Cextra x 0 .5p\nCload x 0 1p\nCneg x X -2p",
    ] {
        let c = parse_netlist(&format!("{source}\n{cards}"))?;
        let x = c.node("x").unwrap().0;
        let begin = r.bits.len();
        let mut sim = r.start(c, Method::BackwardEuler, 0.25e-9, false)?;
        while sim.time < 6e-9 {
            let previous = sim.x[x];
            let start = sim.time;
            r.step(&mut sim, 6e-9)?;
            // Each accepted step must see both live capacitors (RC = 1.5 ns).
            let ratio = (sim.time - start) / 1.5e-9;
            let input = (sim.time / 2e-9).min(1.);
            close(sim.x[x], (previous + ratio * input) / (1. + ratio), 1e-13);
        }
        r.witnesses.push((0.9..0.99).contains(&sim.x[x]));
        let trace = &r.bits[begin..];
        assert_eq!(
            trace,
            reference.get_or_insert_with(|| trace.to_vec()).as_slice()
        );
    }
    for cards in [
        "Cneg x 0 -2p",
        "Cload x 0 1p\nCneg x 0 -2p",
        "Cneg x 0 -2p\nCload x 0 1p",
    ] {
        let msg = parse_netlist(&format!("{source}\n{cards}"))
            .unwrap_err()
            .to_string();
        assert!(
            msg.contains("cneg") && msg.contains("positive semidefinite"),
            "{msg}"
        );
    }
    Ok(())
}

type Case = fn(&mut Replay) -> Result<()>;

fn classify(one: &Replay, four: &Replay) -> Verdict {
    if [one, four]
        .iter()
        .any(|r| r.bits.is_empty() || r.witnesses.is_empty())
    {
        Verdict::Incomplete
    } else if one.multiple_roots || four.multiple_roots {
        Verdict::Multistable
    } else if one.bits != four.bits || one.witnesses != four.witnesses {
        Verdict::Fail
    } else if one.unresolved || four.unresolved {
        Verdict::Unknown
    } else if one.witnesses.contains(&false) {
        Verdict::Vacuous
    } else {
        Verdict::Pass
    }
}

fn evaluate(case: Case) -> Verdict {
    // Collect all six outcomes even on a failed physical assertion.
    match std::panic::catch_unwind(|| -> Result<Verdict> {
        let mut one = Replay::new(1);
        let mut four = Replay::new(4);
        case(&mut one)?;
        case(&mut four)?;
        Ok(classify(&one, &four))
    }) {
        Ok(Ok(verdict)) => verdict,
        Ok(Err(err)) => {
            eprintln!("{err}");
            Verdict::Incomplete
        }
        Err(_) => Verdict::Fail,
    }
}

#[test]
fn historical_s0_in_sample() {
    let cases: [(&str, Case); 6] = [
        ("tnom", temperature),
        ("m", multiplier),
        ("jacobian", jacobian),
        ("#1719", corners),
        ("floating_gate", floating),
        ("negative_capacitance_and_order", capacitance),
    ];
    let summary = cases.map(|(name, case)| (name, evaluate(case)));
    let passed = summary.iter().filter(|(_, v)| v.is_pass()).count();
    let classes = summary
        .map(|(name, v)| format!(r#""{name}":"{}""#, v.as_str()))
        .join(",");
    eprintln!(
        r#"{{"gate":"S0","in_sample":true,"passed":{passed},"total":6,"classes":{{{classes}}}}}"#
    );
    assert_eq!(summary, cases.map(|(name, _)| (name, Verdict::Pass)));
}

// Classifier controls are outside the historical denominator.
#[test]
fn classification_requires_active_resolved_and_identical_evidence() {
    let mut one = Replay::new(1);
    let mut four = Replay::new(4);
    assert_eq!(classify(&one, &four), Verdict::Incomplete);
    for r in [&mut one, &mut four] {
        r.record(&[0.5]);
        r.witnesses.push(false);
    }
    assert_eq!(classify(&one, &four), Verdict::Vacuous);
    one.witnesses[0] = true;
    four.witnesses[0] = true;
    one.multiple_roots = true;
    assert_eq!(classify(&one, &four), Verdict::Multistable);
    one.multiple_roots = false;
    four.unresolved = true;
    assert_eq!(classify(&one, &four), Verdict::Unknown);
    four.unresolved = false;
    assert_eq!(classify(&one, &four), Verdict::Pass);
    four.bits[0] += 1;
    assert_eq!(classify(&one, &four), Verdict::Fail);
}
