use super::*;
use crate::{
    parse_netlist, Circuit, CircuitBuilder, Config, Method, PulseWaveform, Simulator, Source,
    GROUND,
};

const CARDS: [&str; 6] = [
    "Vi in g PULSE(0 1 1.1n 0.2n 0.2n 6n 14n)",
    "Rs in p 50",
    "Cx p g 1p",
    "Lg g 0 3n",
    "Lp p q 4n",
    "Rl q 0 50",
];

const METHODS: [Method; 4] = [
    Method::SpiceTrap,
    Method::Gear2,
    Method::BackwardEuler,
    Method::TrBdf2,
];

// RK4 references at 1.3 ns, integrating from rest at 1.1 ns in 0.01 ps
// steps. C v' = (vi - v)/50 - G v - i, (7 nH - 2 M) i' = v - (50 + R) i.
// For the original deck ngspice-47 at 1 ps gives 0.59180 V and 5.2005 mA.
fn check_package(
    c: &Circuit,
    method: Method,
    step: f64,
    expected: (f64, f64),
    series: f64,
    mutual: f64,
) -> Result<()> {
    let [p, g] = ["p", "g"].map(|s| c.node(s).unwrap());
    let [lp, lg] = ["lp", "lg"].map(|s| c.branch(s).unwrap());
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method,
            osdi_workers,
            max_step: step,
            initial_step: step / 100.,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        sim.advance(1.3e-9)?;
        let v = sim.voltage(p) - sim.voltage(g);
        let i = sim.voltage(lp);
        // Backward Euler has first-order truncation error even at 1 ps.
        let (vtol, itol) = match (method, step == 1e-12) {
            (Method::BackwardEuler, true) => (4.5e-4, 6e-6),
            (Method::BackwardEuler, false) => (1e-3, 8e-6),
            (_, true) => (4e-6, 1.2e-7),
            (_, false) => (3.5e-4, 1.2e-5),
        };
        assert!((v - expected.0).abs() < vtol, "{method:?} {v} V");
        assert!((i - expected.1).abs() < itol, "{method:?} {i} A");

        // Check the outgoing voltage independently of integration error.
        // Conservation of charge and flux alone leaves this offset free.
        let edge = sim.step(1.32e-9)?.0;
        let rate = (v - (50. + series) * i) / (7e-9 - 2. * mutual);
        let ground = -series * i - (3e-9 - mutual) * rate;
        assert!((edge.first[p.0] - edge.first[g.0] - v).abs() < 1e-12);
        assert!((edge.first[lp.0] - i).abs() < 1e-12);
        assert!((edge.first[lg.0] + i).abs() < 1e-12);
        assert!(
            (edge.first[g.0] - ground).abs() < 1e-10,
            "{method:?}: {:?} vs {ground}",
            edge.first
        );
        sim.advance(8e-9)?;
        let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        Ok((
            v.to_bits(),
            i.to_bits(),
            bits(&edge.first),
            bits(&sim.x),
            sim.trajectory_hash,
        ))
    };
    let single = run(1)?;
    for threads in [4, 8] {
        assert_eq!(single, run(threads)?, "{method:?} {threads}");
    }
    Ok(())
}

#[test]
fn series_return_keeps_the_outgoing_package_ground_voltage() -> Result<()> {
    let mut cards = CARDS;
    // The series element introduced by rser=0.1 on Lg.
    cards[3] = "Rser g t 0.1\nLg t 0 3n";
    let c = parse_netlist(&cards.join("\n"))?;
    for method in METHODS {
        check_package(&c, method, 20e-12, (0.591887428, 0.005197427), 0.1, 0.)?;
    }
    Ok(())
}

#[test]
fn split_package_matches_rk4_across_methods_and_threads() -> Result<()> {
    let c = parse_netlist(&CARDS.join("\n"))?;
    for method in METHODS {
        for step in [20e-12, 1e-12] {
            check_package(&c, method, step, (0.591800452, 0.005200556), 0., 0.)?;
        }
    }
    Ok(())
}

#[test]
fn package_outputs_keep_the_winding_balance_at_both_pulse_edges() -> Result<()> {
    let driver = "Rs1 in p1 16.6
                  L1 p1 q1 1.25n
                  R1 q1 0 50
                  Rs2 in p2 85.9
                  C2 p2 g 14.8p
                  Lg g 0 4.04n";
    let two_outputs = "Rs1 in p1 16.8
                       L1 p1 q1 2.73e-09
                       R1 q1 0 50
                       Rs2 in p2 38.3
                       L2 p2 q2 2.73e-09
                       R2 q2 0 50
                       Lg g 0 2.58e-09
                       Vs vdd 0 1.8
                       Cd vd g 1.63e-11
                       Lv vdd vd 1.39e-09";
    // ngspice-47, .tran 2p 5n. Check the return during the ramp and
    // the load after it. Backward Euler has first-order truncation error.
    for (cards, ground, output) in [
        (driver, -0.510049, 1.34636),
        (two_outputs, -0.243968, 1.15358),
    ] {
        let c = parse_netlist(&format!("Vi in g PULSE(0 1.8 1n 0.1n 0.1n 2n 6n)\n{cards}"))?;
        let [g, q] = ["g", "q1"].map(|s| c.node(s).unwrap());
        for method in METHODS {
            let cfg = Config {
                method,
                max_step: 2e-12,
                initial_step: 2e-14,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            let (gtol, qtol) = if method == Method::BackwardEuler {
                (5e-4, 1e-3)
            } else {
                (1e-4, 1e-5)
            };
            sim.advance(1.05e-9)?;
            let vg = sim.voltage(g);
            assert!((vg - ground).abs() < gtol, "{method:?} {vg} V");
            sim.advance(1.5e-9)?;
            let vq = sim.voltage(q);
            assert!((vq - output).abs() < qtol, "{method:?} {vq} V");
            // Exercise the falling edge at 3.1 ns as well.
            sim.advance(5e-9)?;
        }
    }
    Ok(())
}

#[test]
fn split_package_uses_the_outgoing_current_slope_at_both_pulse_corners() -> Result<()> {
    let c = parse_netlist(&format!(
        "{}\nIx 0 p PULSE(0 1m 1.1n 0.2n 0.2n 6n 14n)",
        CARDS.join("\n")
    ))?;
    let [p, g] = ["p", "g"].map(|s| c.node(s).unwrap().0);
    // The representative is g. The individual KCL at p still has zero
    // RHS on the rising edge, but the group derivative includes Ix'.
    assert_eq!(c.floating_charge_groups(), &[vec![g, p]]);
    let rise = c.next_break(0.).unwrap();
    let fall = c.next_break(6e-9).unwrap();
    assert!((rise - 1.1e-9).abs() < 1e-23 && (fall - 7.3e-9).abs() < 1e-23);
    for method in METHODS {
        let cfg = Config {
            method,
            max_step: 20e-12,
            initial_step: 0.2e-12,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        // At rest and again after settling, Vp - Vg = Vq. The winding
        // rates sum to Ix', so Vg = (3 nH || 4 nH) * Ix' = +/-8.571 mV.
        let expected = 3e-9 * 4. / 7. * (1e-3 / 0.2e-9);
        for (corner, sign) in [(rise, 1.), (fall, -1.)] {
            sim.advance(corner)?;
            let edge = sim.step(corner + 20e-12)?.0;
            let ground = edge.first[g];
            assert!(
                (ground - sign * expected).abs() < 1e-10,
                "{method:?} at {corner}: {ground} V"
            );
        }
        sim.advance(8e-9)?;
    }
    Ok(())
}

#[test]
fn coupled_package_uses_the_full_flux_matrix() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [input, g, p, q] = ["in", "g", "p", "q"].map(|s| b.node(s));
    b.voltage(
        input,
        g,
        Source::Pulse(PulseWaveform::from_spice(
            &[0., 1., 1.1e-9, 2e-10, 2e-10, 6e-9, 14e-9],
            20e-12,
            6e-9,
        )?),
    );
    b.resistor(input, p, 50.);
    b.capacitor(p, g, 1e-12);
    let lg = b.named_inductor("lg", g, GROUND, 3e-9)?;
    let lp = b.named_inductor("lp", p, q, 4e-9)?;
    b.resistor(q, GROUND, 50.);
    // K1 Lg Lp 0.3. The two outgoing currents have opposite signs.
    b.mutual_inductance("k1", (lg, lp), (3e-9, 4e-9), 0.3);
    let c = b.build()?;
    for method in METHODS {
        check_package(
            &c,
            method,
            20e-12,
            (0.55757289, 0.006136589),
            0.,
            0.3 * 12_f64.sqrt() * 1e-9,
        )?;
    }
    Ok(())
}

#[test]
fn floating_package_still_rejects_an_undetermined_absolute_voltage() -> Result<()> {
    let c = parse_netlist(
        &CARDS
            .join("\n")
            .replace("Lg g 0", "Lg g ret")
            .replace("Rl q 0", "Rl q ret"),
    )?;
    for threads in [1, 4, 8] {
        c.set_osdi_workers(threads);
        let e = c
            .solve_consistent_ic_at_jump(1.1e-9, &c.initial(), &Backend::Auto)
            .unwrap_err();
        assert_eq!(e, error("underdetermined jump state"));
    }
    Ok(())
}

#[test]
fn shunted_and_sinusoidal_packages_in_different_card_orders() -> Result<()> {
    for order in [
        [0, 1, 2, 3, 4, 5],
        [5, 4, 3, 2, 1, 0],
        [1, 4, 0, 3, 5, 2],
        [3, 0, 1, 5, 2, 4],
    ] {
        let deck = order.map(|i| CARDS[i]).join("\n");
        let shunt = parse_netlist(&format!("{deck}\nRpar p g 10k"))?;
        let sine = parse_netlist(&deck.replace(CARDS[0], "Vi in g SIN(0 1 1g 1.1n)"))?;
        for method in METHODS {
            check_package(&shunt, method, 20e-12, (0.59004187, 0.005186509), 0., 0.)?;
            check_package(&sine, method, 20e-12, (0.59538458, 0.005769894), 0., 0.)?;
        }
    }
    Ok(())
}

#[test]
fn independent_inductive_cutsets_keep_source_slope() -> Result<()> {
    // Two capacitor islands (a,b) and (c,d), connected by the middle of
    // three windings. The left return has a 1 ohm series resistor to e
    // and a current source with outgoing slope 6 A/s at e. A second
    // source at b starts at zero with outgoing slope s.
    let [a, b, c, d, x, y, z, e] = [0, 1, 2, 3, 4, 5, 6, 7];
    for n in [8, 33] {
        let row =
            |r: &[(usize, f64)], rhs| (r.iter().copied().collect::<BTreeMap<_, _>>(), rhs, 0.);
        let mut equations = vec![
            row(&[(a, 1.), (b, -1.)], 1.),
            row(&[(a, 1.), (e, -1.), (n + a, 1.), (n + b, -1.)], 0.),
            row(&[(b, 1.), (a, -1.)], -1.),
            row(&[(y, 1.), (n + b, 1.), (n + a, -1.)], 0.),
            row(&[(c, 1.), (d, -1.)], 2.),
            row(&[(y, -1.), (n + c, 1.), (n + d, -1.)], 0.),
            row(&[(d, 1.), (c, -1.)], -2.),
            row(&[(z, 1.), (n + d, 1.), (n + c, -1.)], 0.),
            row(&[(x, -1.)], 0.),
            row(&[(e, 1.), (n + x, -1.)], 0.),
            row(&[(y, -2.)], 0.),
            row(&[(b, 1.), (c, -1.), (n + y, -2.)], 0.),
            row(&[(z, -3.)], 0.),
            row(&[(d, 1.), (n + z, -3.)], 0.),
            row(&[(n + e, 1.), (n + a, -1.), (n + x, 1.)], 6.),
            row(&[(e, 1.), (a, -1.), (x, 1.)], 0.),
        ];
        for j in 8..n {
            equations.push(row(&[(n + j, 1.)], 0.));
            equations.push(row(&[(j, 1.)], 0.));
        }
        // Without the group derivatives, the individual plate currents
        // cannot distinguish any of the outgoing slopes below.
        assert_eq!(
            constrained_state_and_rates(equations.clone(), n, true).unwrap_err(),
            error("underdetermined jump state")
        );
        for mode in [JumpSolve::Strict, JumpSolve::Refined] {
            assert_eq!(
                jump_state_and_rates(equations.clone(), n, true, &[], 1e-12, 1e-6, mode)
                    .unwrap_err(),
                error("underdetermined jump state")
            );
        }
        // Mirror solve_jump_trial: replace one KCL per floating group
        // by the sum and append its derivative with the source slope.
        equations[2 * a + 1] = row(&[(a, 1.), (e, -1.), (y, 1.)], 0.);
        equations[2 * c + 1] = row(&[(y, -1.), (z, 1.)], 0.);
        for s in [0., 3., -1.] {
            let mut projected = equations.clone();
            projected.push(row(&[(n + a, 1.), (n + e, -1.), (n + y, 1.)], s));
            projected.push(row(&[(n + y, -1.), (n + z, 1.)], 0.));
            for mode in [JumpSolve::Strict, JumpSolve::Refined] {
                let v = jump_state_and_rates(projected.clone(), n, true, &[], 1e-12, 1e-6, mode)?;
                // x' + y' = 6 + s and z' = y'. The three KVL equations
                // then determine both common-mode potentials.
                assert!((v[n + x] + v[n + y] - (6. + s)).abs() < 1e-12);
                assert!((v[n + z] - v[n + y]).abs() < 1e-12);
                assert!((v[a] - (5.5 + 5. * s / 6.)).abs() < 1e-12, "s={s} {v:?}");
                assert!((v[d] - (1.5 + s / 2.)).abs() < 1e-12, "s={s} {v:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn unequal_resistor_star_retains_the_floating_island_cutset() -> Result<()> {
    // Each leaf connects to one winding. The three internal conductances
    // must cancel when the leaf laws are added to the star centre's KCL.
    let [ga, gb, gc] = [11., 29., 53.].map(|r| 1_f64 / r);
    let sum = ga + gb + gc;
    assert!((sum - ga - gb - gc).abs() > 2. * ROUND_OFF * gc);
    let winding = [false, false, false, false, true, true, true, false, false];
    let [a, b, c, t, x, y, z, pin, v] = std::array::from_fn(|i| winding.len() + i);
    let cuts = |shunt: f64| {
        let laws = vec![
            (vec![(a, ga), (t, -ga), (x, 1.)], 0., 0.),
            (vec![(b, gb), (t, -gb), (y, 1.)], 0., 0.),
            (vec![(c, gc), (t, -gc), (z, 1.)], 0., 0.),
            (
                vec![(a, -ga), (b, -gb), (c, -gc), (t, sum + shunt), (v, 1.)],
                0.,
                0.,
            ),
            // An unloaded voltage source at t adds a unit KVL coefficient.
            (vec![(t, 1.), (pin, -1.)], 0., 0.),
            (vec![(v, -1.)], 0., 0.),
        ];
        reduce_cutsets(laws, &winding)
    };
    assert_eq!(cuts(0.)?, [(vec![(x, 1.), (y, 1.), (z, 1.)], 0., 0.)]);
    assert!(cuts(1e-12)?.is_empty());
    Ok(())
}

#[test]
fn five_leg_star_keeps_the_cutset_but_not_a_resolved_shunt() -> Result<()> {
    // Stamping the four 1 kOhm legs onto the 1 S diagonal loses nearly
    // half an ulp on each addition. Elimination removes the 1 S leg first.
    let legs = [1., 0.001, 0.001, 0.001, 0.001];
    let sum = legs.iter().fold(0_f64, |s, g| s + g);
    let residue = legs.iter().fold(sum, |s, g| s - g);
    assert!(residue.abs() > ROUND_OFF * sum);
    let winding = [
        false, false, false, false, false, false, true, true, true, true, true,
    ];
    let n = winding.len();
    let t = n + 5;
    let cuts = |shunt: f64| {
        let mut laws = Vec::new();
        let mut centre = Vec::new();
        for (i, g) in legs.into_iter().enumerate() {
            laws.push((vec![(n + i, g), (t, -g), (t + 1 + i, 1.)], 0., 0.));
            centre.push((n + i, -g));
        }
        centre.push((t, sum + shunt));
        laws.push((centre, 0., 0.));
        reduce_cutsets(laws, &winding)
    };
    let rates = (1..=5).map(|i| (t + i, 1.)).collect();
    assert_eq!(cuts(0.)?, [(rates, 0., 0.)]);
    assert!(cuts(1e-12)?.is_empty());
    Ok(())
}

fn check_package_jump(c: &Circuit, text: &str, r: f64) -> Result<Vec<f64>> {
    let [p, g] = ["p", "g"].map(|s| c.node(s).unwrap().0);
    let mut initial = c.initial();
    initial[p] = 0.6;
    initial[c.branch("lg").unwrap().0] = -0.005;
    initial[c.branch("lp").unwrap().0] = 0.005;
    let x = c
        .solve_consistent_ic_at_jump(1.3e-9, &initial, &Backend::Auto)
        .unwrap_or_else(|e| panic!("{text} {e}"));
    // The two winding rates sum to zero. With no series return this
    // sets V(g) to -3/7 * (0.6 - 50 * 0.005) = -0.15 V.
    let ground = -r * 0.005 - 3. / 7. * (0.6 - (50. + r) * 0.005);
    assert!(
        (x[g] - ground).abs() < 1e-10,
        "{text} {x:?} expected {ground}"
    );
    assert!((x[p] - x[g] - 0.6).abs() < 1e-12, "{text} {x:?}");
    Ok(x)
}

fn check_resistive_cutset(text: &str) -> Result<()> {
    let c = parse_netlist(text)?;
    let n = c.initial().len();
    let rates = ["lg", "lp"].map(|s| (n + c.branch(s).unwrap().0, 1.));
    let expected = [(rates.to_vec(), 0., 0.)];
    let run = |threads| -> Result<_> {
        c.set_osdi_workers(threads);
        let x = check_package_jump(&c, text, 0.)?;
        // A retry can recover the voltage even if the cut was lost. Check
        // the winding equation itself using the same projected G and Q rows.
        assert_eq!(
            projected_package_cutsets(&c)?,
            expected,
            "{threads} threads"
        );
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let single = run(1)?;
    for threads in [4, 8] {
        assert_eq!(single, run(threads)?, "{threads} threads");
    }
    Ok(())
}

fn projected_package_cutsets(c: &Circuit) -> Result<Vec<ConstraintRow>> {
    let x = c.initial();
    let n = x.len();
    let (g, q) = c.transient_jacobians(1.3e-9, &x)?;
    let (projection, _) = c.jump_linearization(1.3e-9, &x)?;
    let plate = c.floating_charge_groups()[0][0];
    let entries = |a: &Matrix, i, offset| {
        a.row(i)
            .iter()
            .filter(|&&(_, v)| v != 0.)
            .map(|&(j, v)| (offset + j, v))
            .collect::<Vec<_>>()
    };
    let mut rows = Vec::new();
    for i in 0..n {
        let mut charge = entries(&q, i, 0);
        let mut kcl = entries(&g, i, 0);
        if charge.is_empty() {
            charge = entries(&g, i, n);
        } else if i == plate {
            kcl = entries(&projection, i, 0);
        } else {
            kcl.extend(entries(&q, i, n));
        }
        rows.push((charge, 0., 0.));
        rows.push((kcl, 0., 0.));
    }
    rows.push((entries(&projection, plate, n), 0., 0.));
    differentiated_cutsets(&rows, n)
}

#[test]
fn resistor_chain_preserves_the_inductive_cutset() -> Result<()> {
    let mut cards = CARDS;
    cards.swap(0, 1);
    // Eliminating p leaves (1 + 0.001) - 1 at a. The next multiplier
    // carries this cancellation into the millisiemens entries at b and c.
    check_resistive_cutset(&format!(
        "{}\nR1 p a 1\nR2 a b 1k\nR3 b c 1k\nR4 c g 1k",
        cards.join("\n")
    ))
}

fn resistor_chain(first: &str, sections: usize, legs: &[&str]) -> String {
    let mut cards = CARDS;
    cards.swap(0, 1);
    let mut text = format!("{}\nR1 p n1 {first}", cards.join("\n"));
    for (i, r) in (1..=sections).zip(legs.iter().cycle()) {
        let next = i + 1;
        let end = if i == sections {
            "g".to_owned()
        } else {
            format!("n{next}")
        };
        text.push_str(&format!("\nR{next} n{i} {end} {r}"));
    }
    text
}

#[test]
fn long_resistor_chain_keeps_the_ground_shunt() -> Result<()> {
    for sections in [40, 100] {
        let text = format!("{}\nRsh g 0 1MEG", resistor_chain("1", sections, &["1k"]));
        let c = parse_netlist(&text)?;
        assert!(projected_package_cutsets(&c)?.is_empty());

        let [p, g] = ["p", "g"].map(|s| c.node(s).unwrap().0);
        let mut initial = c.initial();
        initial[p] = 0.6;
        initial[c.branch("lg").unwrap().0] = -0.005;
        initial[c.branch("lp").unwrap().0] = 0.005;
        let x = c.solve_consistent_ic_at_jump(1.3e-9, &initial, &Backend::Auto)?;
        // The stored currents cancel, so the shunt carries zero current.
        // This fixes V(g) even though the winding rates no longer sum to zero.
        assert!(x[g].abs() < 1e-10, "V(g) = {}", x[g]);
        assert!((x[p] - x[g] - 0.6).abs() < 1e-12);
    }

    // At the high-conductance end a 1 pS shunt must remain distinguishable
    // from rounding of the 1 S stamp after all the internal pivots.
    let weak = format!("{}\nRsh p 0 1e12", resistor_chain("1", 100, &["1k"]));
    assert!(projected_package_cutsets(&parse_netlist(&weak)?)?.is_empty());
    Ok(())
}

#[test]
fn long_resistor_chain_preserves_the_inductive_cutset() -> Result<()> {
    for sections in [40, 63, 100] {
        for first in ["1", "1k"] {
            check_resistive_cutset(&resistor_chain(first, sections, &["1k"]))?;
        }
        check_resistive_cutset(&resistor_chain("1", sections, &["1k", "1"]))?;
    }
    Ok(())
}

#[test]
fn parallel_resistor_preserves_the_summed_plate_cutset() -> Result<()> {
    let mut cards = CARDS;
    cards[1] = "Rs in p 47";
    // The projected p coefficient (1 + 1/47) - 1 carries the rounding
    // error from the 1 S internal conductance.
    check_resistive_cutset(&format!("{}\nRpar p g 1", cards.join("\n")))
}

fn parallel_resistors(count: usize, leg: &str) -> String {
    (1..=count)
        .map(|i| format!("Rpar{i} {leg}"))
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn parallel_stamps_between_two_plates_preserve_the_cutset() -> Result<()> {
    let loads = parallel_resistors(10, "p g 3k");
    check_resistive_cutset(&format!("{}\n{loads}", CARDS.join("\n")))
}

#[test]
fn parallel_stamps_in_a_three_plate_sum_preserve_the_cutset() -> Result<()> {
    let loads = parallel_resistors(3, "t p 1k");
    check_resistive_cutset(&format!(
        "Ct t g 1p\nRt t g 1\n{loads}\n{}",
        CARDS.join("\n")
    ))
}

#[test]
fn parallel_stamps_on_an_internal_pivot_preserve_the_cutset() -> Result<()> {
    let loads = parallel_resistors(10, "t g 1k");
    check_resistive_cutset(&format!("{}\nR1 p t 1\n{loads}", CARDS.join("\n")))
}

#[test]
fn three_plate_sum_distinguishes_an_internal_leg_from_a_shunt() -> Result<()> {
    // In plate order t, g, p the t coefficient is (1 + .001) - 1 - .001.
    // Its residual is the only appearance of t' in the projected laws.
    let text = format!("Ct t g 1p\nRt t g 1\nRp t p 1k\n{}", CARDS.join("\n"));
    check_resistive_cutset(&text)?;
    let shunted = parse_netlist(&format!("{text}\nRsh t 0 1e12"))?;
    assert!(projected_package_cutsets(&shunted)?.is_empty());
    Ok(())
}

#[test]
fn package_jump_is_unique_for_all_card_permutations() -> Result<()> {
    // Visit all 6! orders at a fixed, nonzero storage state, so a rounded
    // pivot giving zero winding voltage cannot pass a startup-only check.
    for index in 0..720 {
        let mut cards = CARDS;
        let mut k = index;
        for i in 0..6 {
            cards.swap(i, i + k % (6 - i));
            k /= 6 - i;
        }
        let deck = cards.join("\n");
        for (text, r) in [
            (deck.clone(), 0.),
            (format!("{deck}\nRparallel p g 10k"), 0.),
            (deck.replace("Lg g 0 3n", "Rser g t .1\nLg t 0 3n"), 0.1),
            (
                deck.replace(CARDS[1], "Ra in t 11\nRb p t 29\nRc g t 53"),
                0.,
            ),
        ] {
            check_package_jump(&parse_netlist(&text)?, &text, r)?;
        }
    }
    Ok(())
}

#[test]
fn clocked_gate_pole_preserves_later_series_winding_cutset() -> Result<()> {
    let (mut b, _) = CircuitBuilder::with_gate_pole()?;
    let [drive, a, mid] = ["drive", "a", "mid"].map(|name| b.node(name));
    b.voltage(drive, GROUND, Source::Dc(1.));
    let first = b.inductor(drive, a, 1.);
    b.resistor(a, mid, 1.);
    let second = b.inductor(mid, GROUND, 3.);
    let c = b.build()?;
    let noi = c.osdi_node(0, "NOI").unwrap();
    let flow = c.osdi_node(0, "flow(NOII)").unwrap();
    assert!(first.0 > noi.0);
    c.require_clocked_declarations(Config::default().min_step)?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        c.capture_jump_equations();
        let x = c.solve_consistent_ic_at_jump(0., &c.initial(), &Backend::Auto)?;
        // A retry can recover the same voltages even if the winding
        // detector missed the series constraint. Check both outcomes.
        let n = x.len();
        let (rows, _) = compact_constraints(c.capture_jump_equations().unwrap(), 2 * n);
        let rate = &rows[2 * n].0;
        assert!(rate.iter().any(|&(j, _)| j == n + noi.0));
        assert!(rate.iter().any(|&(j, _)| j == n + flow.0));
        let cuts = differentiated_cutsets(&rows, n)?;
        assert_eq!(cuts.len(), 1);
        assert_eq!(cuts[0].0, [(n + first.0, -1.), (n + second.0, 1.)]);
        assert_eq!(cuts[0].1, 0.);
        for pin in [a, mid] {
            assert!((x[pin.0] - 0.75).abs() < 1e-12, "{x:?}");
        }
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}
