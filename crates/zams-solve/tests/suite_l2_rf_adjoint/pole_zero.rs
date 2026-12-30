#[path = "../support/libm.rs"]
mod libm;
use zams_solve::{
    linear::Backend, parse_netlist, Circuit, CircuitBuilder, Complex64 as Z, Node, PoleZero,
    Result, Source, XfSource, GROUND,
};

fn vin() -> XfSource {
    XfSource::Voltage("Vin".into())
}

fn compare(roots: &[Z], expected: &[Z]) {
    let mut found = roots.to_vec();
    assert_eq!(found.len(), expected.len(), "{roots:?}");
    for &r in expected {
        let distance = |z: &Z| (*z - r).abs();
        let (i, nearest) = found
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| distance(a).total_cmp(&distance(b)))
            .unwrap();
        assert!(
            distance(nearest) < 1e-9 * r.abs().max(1.),
            "{nearest:?} vs {r:?}"
        );
        found.swap_remove(i);
    }
}

fn bits(pz: &PoleZero) -> Vec<u64> {
    pz.poles
        .iter()
        .chain(&pz.zeros)
        .flat_map(|z| [z.re, z.im])
        .chain(pz.gain)
        .chain(pz.max_relative_error)
        .map(f64::to_bits)
        .collect()
}

fn checked_transfer(circuit: &Circuit, input: XfSource, output: (Node, Node)) -> Result<PoleZero> {
    let serial = circuit.pole_zero_with_workers(Some(input.clone()), output, 1)?;
    let four = circuit.pole_zero_with_workers(Some(input.clone()), output, 4)?;
    assert_eq!(serial.poles.len(), four.poles.len());
    assert_eq!(bits(&serial), bits(&four));
    let parallel = circuit.pole_zero_with_workers(Some(input), output, 20)?;
    assert_eq!(serial.poles.len(), parallel.poles.len());
    assert_eq!(bits(&serial), bits(&parallel));
    assert!(parallel.max_relative_error.unwrap() <= 1e-6);
    Ok(parallel)
}

fn checked_poles(circuit: &Circuit, output: (Node, Node)) -> Result<PoleZero> {
    let serial_only = circuit.pole_zero_with_workers(None, output, 1)?;
    let four_only = circuit.pole_zero_with_workers(None, output, 4)?;
    let poles_only = circuit.pole_zero(None, output)?;
    assert_eq!(bits(&serial_only), bits(&four_only));
    assert_eq!(bits(&serial_only), bits(&poles_only));
    assert!(poles_only.zeros.is_empty() && poles_only.gain.is_none());
    assert!(poles_only.max_relative_error.is_none());
    Ok(poles_only)
}

fn checked(circuit: &Circuit, input: XfSource, output: (Node, Node)) -> Result<PoleZero> {
    let parallel = checked_transfer(circuit, input, output)?;
    assert_eq!(checked_poles(circuit, output)?.poles, parallel.poles);
    Ok(parallel)
}

fn oracle(deck: &str, poles: &[Z], zeros: &[Z], gain: f64) -> Result<()> {
    let c = parse_netlist(&format!("Vin in 0 DC 0 AC 3 49\n{deck}"))?;
    let pz = checked(&c, vin(), (c.node("out").unwrap(), GROUND))?;
    compare(&pz.poles, poles);
    compare(&pz.zeros, zeros);
    assert!((pz.gain.unwrap() / gain - 1.).abs() < 1e-9, "{pz:?}");
    Ok(())
}

#[test]
fn purely_resistive_transfer_has_no_finite_roots() -> Result<()> {
    oracle("R1 in out 3k\nR2 out 0 1k", &[], &[], 0.25)?;
    let circuit = parse_netlist("Iin out 0 0\nR1 out 0 2k")?;
    let result = checked(
        &circuit,
        XfSource::Current("Iin".into()),
        (circuit.node("out").unwrap(), GROUND),
    )?;
    assert!(result.poles.is_empty() && result.zeros.is_empty());
    assert!((result.gain.unwrap() + 2000.).abs() < 1e-9);
    Ok(())
}

fn diagnostic(circuit: &Circuit, input: Option<XfSource>, output: (Node, Node)) -> String {
    let failure = |workers| {
        circuit
            .pole_zero_with_workers(input.clone(), output, workers)
            .unwrap_err()
    };
    let serial = failure(1);
    assert_eq!(serial, failure(4));
    assert_eq!(serial, circuit.pole_zero(input, output).unwrap_err());
    let zams_solve::api::AmsError::ProtocolViolation(detail) = serial else {
        panic!("unexpected pole-zero error {serial:?}");
    };
    detail
}

#[test]
fn floating_output_reports_missing_dc_reference() -> Result<()> {
    let circuit = parse_netlist("Vin in 0 0\nC1 in out 1u")?;
    let output = (circuit.node("out").unwrap(), GROUND);
    for input in [None, Some(vin())] {
        let detail = diagnostic(&circuit, input, output);
        assert!(
            detail.contains("pole-zero") && detail.contains("no DC path to ground at out"),
            "{detail}"
        );
    }
    Ok(())
}

#[test]
fn unstamped_output_reference_is_diagnosed_by_name() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    let input = builder.node("in");
    let reference = builder.node("ref");
    builder.named_voltage("Vin", input, GROUND, Source::Dc(0.), Z::default())?;
    let detail = diagnostic(&builder.build()?, Some(vin()), (input, reference));
    assert!(detail.contains("no DC path to ground at ref"), "{detail}");
    Ok(())
}

#[test]
fn disconnected_output_has_zero_transfer_but_retains_poles() -> Result<()> {
    for storage in ["", "C1 out 0 1u"] {
        let circuit = parse_netlist(&format!("Vin in 0 0\nR1 out 0 1k\n{storage}"))?;
        let output = (circuit.node("out").unwrap(), GROUND);
        let detail = diagnostic(&circuit, Some(vin()), output);
        assert!(
            detail.contains("singular pole-zero pencil") && detail.contains("zero transfer"),
            "{detail}"
        );
        let result = circuit.pole_zero(None, output)?;
        if storage.is_empty() {
            assert!(result.poles.is_empty());
        } else {
            compare(&result.poles, &[Z::new(-1000., 0.)]);
        }
    }
    Ok(())
}

#[test]
fn coincident_output_terminals_only_invalidate_transfer() -> Result<()> {
    let circuit = parse_netlist("Vin in 0 0\nR1 in out 1k\nC1 out 0 1u")?;
    for node in [GROUND, circuit.node("out").unwrap()] {
        let detail = diagnostic(&circuit, Some(vin()), (node, node));
        assert!(
            detail.contains("singular pole-zero pencil") && detail.contains("output"),
            "{detail}"
        );
        compare(
            &circuit.pole_zero(None, (node, node))?.poles,
            &[Z::new(-1000., 0.)],
        );
    }
    Ok(())
}

#[test]
fn redundant_voltage_constraints_report_singular_dc_matrix() -> Result<()> {
    // Both sources fix the same voltage, leaving their branch currents undetermined.
    let circuit = parse_netlist("Vin out 0 1\nV2 out 0 1\nR1 out 0 1k")?;
    let output = (circuit.node("out").unwrap(), GROUND);
    for input in [None, Some(vin())] {
        let detail = diagnostic(&circuit, input, output);
        assert!(
            detail.contains("pole-zero") && detail.contains("DC") && detail.contains("singular"),
            "{detail}"
        );
    }
    Ok(())
}

#[test]
fn rc_low_and_high_pass() -> Result<()> {
    let p = Z::new(-500., 0.);
    oracle("R1 in out 2k\nC1 out 0 1u", &[p], &[], 500.)?;
    oracle("C1 in out 1u\nR1 out 0 2k", &[p], &[Z::default()], 1.)
}

#[test]
fn underdamped_series_rlc() -> Result<()> {
    let p = Z::new(-5e5, 5e5 * 3_f64.sqrt());
    oracle(
        "R1 in a 1\nL1 a out 1u\nC1 out 0 1u",
        &[p, p.conj()],
        &[],
        1e12,
    )
}

#[test]
fn active_bandpass_biquad() -> Result<()> {
    // (s+1)x + y = u, sy = x.
    let p = Z::new(-0.5, 0.5 * 3_f64.sqrt());
    oracle(
        "R1 out 0 1\nC1 out 0 1\nC2 y 0 1\nG1 0 out in 0 1\nG2 out 0 y 0 1\nG3 0 y out 0 1",
        &[p, p.conj()],
        &[Z::default()],
        1.,
    )
}

#[test]
fn all_pass_and_miller_feedforward_rhp_zeros() -> Result<()> {
    oracle(
        "R1 in a 1k\nC1 a 0 1n\nE1 out in a in 2",
        &[Z::new(-1e6, 0.)],
        &[Z::new(1e6, 0.)],
        -1.,
    )?;
    // H = (s Cgd - gm) / (1/R + s (Cgd + CL)).
    oracle(
        "Gm out 0 in 0 2m\nR2 out 0 2k\nC1 in out 1n\nC2 out 0 3n",
        &[Z::new(-125000., 0.)],
        &[Z::new(2e6, 0.)],
        0.25,
    )
}

#[test]
fn coupled_ladder_against_ngspice_47() -> Result<()> {
    // ngspice-47, SPARSE 1.3. Replace Vin with the control commands
    // set numdgt=16, pz in 0 out 0 vol pz, print all.
    let z = Z::new(-2.083333333333333e5, 3.510895738823483e5);
    oracle(
        "R1 in a 1k\nR2 a b 2k\nR3 b out 3k\nR4 out 0 4k\n\
            C1 a 0 1n\nC2 b 0 2n\nC3 out 0 3n\nC4 a out 0.5n",
        &[
            -1.200176380136768e6,
            -3.391144758419637e5,
            -1.023758106879349e5,
        ]
        .map(|p| Z::new(p, 0.)),
        &[z, z.conj()],
        1e5,
    )
}

#[test]
fn floating_capacitor_current_and_rf_differential_drives() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(p, GROUND, 20.);
    b.resistor(n, GROUND, 30.);
    b.rf_port(p, n, 50., 0.)?;
    b.named_current("I1", p, n, Source::Dc(0.), Z::default())?;
    b.capacitor(p, n, 1e-6);
    let c = b.build()?;
    for (input, gain) in [
        (XfSource::Current("i1".into()), -1e6),
        (XfSource::RfPort(0), 2e4),
    ] {
        let pz = checked(&c, input, (p, n))?;
        compare(&pz.poles, &[Z::new(-4e4, 0.)]);
        assert!(pz.zeros.is_empty());
        assert!((pz.gain.unwrap() / gain - 1.).abs() < 1e-9);
    }
    Ok(())
}

#[test]
fn algebraic_feedthrough_and_hidden_modes() -> Result<()> {
    oracle("R1 in out 1k\nR2 out 0 1k\nC1 in 0 1p", &[], &[], 0.5)?;
    let p = Z::new(-1000., 0.);
    oracle(
        "R1 in out 1k\nC1 out 0 1u\nR2 a 0 1k\nC2 a 0 1u",
        &[p, p],
        &[p],
        1000.,
    )
}

#[test]
fn rejects_invalid_requests_and_non_affine_models() -> Result<()> {
    let c = parse_netlist("Vin in 0 0\nR1 out 0 1k\nC1 out 0 1n")?;
    let output = (c.node("out").unwrap(), GROUND);
    assert!(c.pole_zero(Some(vin()), output).is_err()); // zero transfer
    assert!(c
        .pole_zero(Some(XfSource::Current("vin".into())), output)
        .is_err());
    assert!(c.pole_zero(None, (Node(100), GROUND)).is_err());
    for n in [0, 21] {
        assert!(c.pole_zero_with_workers(None, output, n).is_err());
    }
    let mut b = CircuitBuilder::new();
    let tap = b.delay_tap(1e-9)?;
    let err = b.build()?.pole_zero(None, (tap.y, GROUND)).unwrap_err();
    assert!(err.to_string().contains("delays"));
    assert!(!err.to_string().contains("DC linearization"), "{err}");
    Ok(())
}

#[test]
fn twenty_worker_rc_ladder_matches_discrete_modes_bit_for_bit() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let mut last = b.node("in");
    b.named_voltage("vin", last, GROUND, Source::Dc(0.), Z::default())?;
    for i in 0..20 {
        let node = b.node(&format!("x{i}"));
        b.resistor(last, node, 1000.);
        b.capacitor(node, GROUND, 1e-9);
        last = node;
    }
    let pz = checked(&b.build()?, vin(), (last, GROUND))?;
    // Fixed input and open termination give odd quarter-wave modes.
    let poles: Vec<_> = (1..=20)
        .map(|k| {
            let theta = f64::from(2 * k - 1) * std::f64::consts::PI / 41.;
            Z::new(-2e6 * (1. - theta.cos()), 0.)
        })
        .collect();
    compare(&pz.poles, &poles);
    assert!(pz.zeros.is_empty());
    Ok(())
}

#[test]
fn highpass_ladder_has_double_origin_zero() -> Result<()> {
    let phi = 0.5 * (3. + 5_f64.sqrt());
    oracle(
        "C1 in a 1p\nC2 a out 1p\nR1 a 0 1k\nR2 out 0 1k",
        &[Z::new(-1e9 * phi, 0.), Z::new(-1e9 / phi, 0.)],
        &[Z::default(); 2],
        1.,
    )
}

#[test]
fn floating_capacitor_chain_has_only_two_finite_modes() -> Result<()> {
    // For unit shunts det(I+sC) = 1 + 2(1+c)s + 3cs². The common
    // voltage is algebraic even when 1+c rounds during stamping.
    let c = 1e-5_f64;
    let large = 1. + c + (1. - c + c * c).sqrt();
    oracle(
        "R1 in a 1\nR2 b 0 1\nR3 out 0 1\nC1 a b 1\nC2 b out 10u",
        &[Z::new(-1. / large, 0.), Z::new(-large / (3. * c), 0.)],
        &[Z::default(); 2],
        1. / 3.,
    )
}

#[test]
fn passive_lossless_lc_keeps_axis_poles() -> Result<()> {
    let circuit = parse_netlist("Vin in 0 0\nL1 in out 1u\nC1 out 0 1p")?;
    let pz = checked(&circuit, vin(), (circuit.node("out").unwrap(), GROUND))?;
    compare(&pz.poles, &[Z::new(0., 1e9), Z::new(0., -1e9)]);
    assert!(pz.poles.iter().all(|p| p.re <= 0.));
    assert!(pz.zeros.is_empty());
    assert!((pz.gain.unwrap() / 1e18 - 1.).abs() < 1e-9);
    Ok(())
}

#[test]
fn active_unstable_pole_is_retained() -> Result<()> {
    oracle(
        "R1 in out 1\nG1 0 out out 0 2\nC1 out 0 1",
        &[Z::new(1., 0.)],
        &[],
        1.,
    )
}

#[test]
fn passive_differential_output_can_have_rhp_zero() -> Result<()> {
    // High-pass minus low-pass gives (s-1)/(s+1), with a common factor.
    let circuit = parse_netlist("Vin in 0 0\nC1 in hi 1\nR1 hi 0 1\nR2 in lo 1\nC2 lo 0 1")?;
    let pz = checked(
        &circuit,
        vin(),
        (circuit.node("hi").unwrap(), circuit.node("lo").unwrap()),
    )?;
    compare(&pz.poles, &[Z::new(-1., 0.); 2]);
    compare(&pz.zeros, &[Z::new(-1., 0.), Z::new(1., 0.)]);
    Ok(())
}

#[test]
fn independent_tiny_capacitor_is_a_finite_mode() -> Result<()> {
    // The hidden fast mode is a common factor. It must survive even when
    // its storage stamp is below epsilon times the visible capacitance.
    let fast = Z::new(-1e18, 0.);
    oracle(
        "R1 in out 1\nC1 out 0 1\nR2 x 0 1\nC2 x 0 1e-18",
        &[Z::new(-1., 0.), fast],
        &[fast],
        1.,
    )
}

fn emitter_circuit(supply: f64, input: &str, stage: &str, model: &str) -> Result<Circuit> {
    let kind = if supply < 0. { "pnp" } else { "npn" };
    let bias = 0.7_f64.copysign(supply);
    parse_netlist(&format!(
        "Vcc cc 0 {supply}\nRc cc out 1k\nCl out 0 .3p\nVin in 0 DC {bias} AC 1\n\
         {input}\n{stage}\n.model x {kind}(is=1e-15 bf=80 cje=1p {model})"
    ))
}

fn common_emitter(supply: f64, stage: &str, model: &str) -> Result<PoleZero> {
    let c = emitter_circuit(supply, "Rb in b 2k", stage, model)?;
    checked(&c, vin(), (c.node("out").unwrap(), GROUND))
}

fn compare_transfer(pz: &PoleZero, reference: &PoleZero) {
    compare(&pz.poles, &reference.poles);
    compare(&pz.zeros, &reference.zeros);
    assert!((pz.gain.unwrap() / reference.gain.unwrap() - 1.).abs() < 1e-9);
}

fn coupled_stage(
    input: &str,
    emitter: &str,
    rc: usize,
    model: &str,
    load: &str,
) -> Result<Circuit> {
    parse_netlist(&format!(
        "* common-emitter stage\n\
         Vcc vcc 0 3\nVin in 0 DC 0 AC 1\nRs in a0 200\n{input}\n\
         Rb1 vcc b 36k\nRb2 b 0 20k\nRc vcc c {rc}\nRe e 0 2k\n\
         Q1 c b {emitter} qm\n.model qm npn {model}\n{load}\n.end"
    ))
}

fn coupled_bjt(input: &str, emitter: &str, model: &str) -> Result<PoleZero> {
    let c = coupled_stage(input, emitter, 590, model, "")?;
    checked(&c, vin(), (c.node("c").unwrap(), GROUND))
}

#[test]
fn coupling_capacitor_can_hide_reverse_charge_without_cbe() -> Result<()> {
    // ngspice-47 at 1 kHz, p = -ω Im(H) / Re(H). Allow 1 ppm for bias,
    // or 20 ppm with the emitter grounded and no degeneration.
    for (input, emitter, pole, tolerance) in [
        ("C1 a0 b 5n", "e", -16205.4982, 1e-6), // #1370
        ("C1 a0 b 5n", "0", -154219.602, 2e-5),
        ("C1 a0 c 5n", "e", -253164.558, 1e-6),
        // Negative conductance at a0 makes the slow pole unstable.
        ("C1 a0 b 5n\nG1 0 a0 a0 0 5.05m", "e", 25450.1183, 1e-6),
    ] {
        let reference = coupled_bjt(input, emitter, "tr=0")?;
        assert_eq!(reference.poles.len(), 1);
        assert_eq!(reference.zeros, [Z::default()]);
        let p = reference.poles[0];
        assert!(p.im == 0. && (p.re / pole - 1.).abs() < tolerance, "{p:?}");
        for model in ["tr=470p", "tr=1n"] {
            let pz = coupled_bjt(input, emitter, model)?;
            // The tiny junction gives a real fast pole and zero. Below
            // both, their ratio must recover the TR=0 midband gain.
            assert_eq!(pz.poles.len(), 2);
            let fast = pz.poles[0];
            assert!(fast.im == 0. && fast.re < -p.re.abs());
            compare(&pz.poles[1..], &reference.poles);
            assert_eq!(pz.zeros.len(), 2);
            assert!(pz.zeros.contains(&Z::default()));
            let zero = pz.zeros.iter().find(|z| z.re != 0.).unwrap();
            let gain = pz.gain.unwrap() * (zero.re / fast.re);
            assert!((gain / reference.gain.unwrap() - 1.).abs() < 1e-9);
        }
    }
    Ok(())
}

#[test]
fn coupled_bjt_keeps_resolvable_collector_capacitance() -> Result<()> {
    // Even 1 aF changes the assembled base diagonal. Check the fast pole
    // and feedforward zero against ngspice-47 to 1 ppm.
    for (model, scale) in [("tr=470p cjc=1f", 1.), ("tr=470p cjc=1e-18", 1e3)] {
        let pz = coupled_bjt("C1 a0 b 5n", "e", model)?;
        assert_eq!(pz.poles.len(), 2);
        assert_eq!(pz.zeros.len(), 2);
        assert!((pz.poles[0].re / (-1.795374e12 * scale) - 1.).abs() < 1e-6);
        assert!((pz.zeros[1].re / (6.913671e11 * scale) - 1.).abs() < 1e-6);
    }
    Ok(())
}

// At the fast pole, a resolved Cbe shorts b to e. Add those rows and
// columns of G, or eliminate the emitter if there is no B-E storage.
// Read J directly from the junction in either case.
fn stage_admittance(c: &Circuit, pins: [&str; 3], index: usize) -> Result<([f64; 4], f64)> {
    let [b, e, out] = pins.map(|s| c.node(s).unwrap());
    let bias = c.dc(0., &Backend::Auto)?;
    let cbc = -c.bjt_point(index, &bias)?.caps.c[1];
    let (g, caps) = c.jacobians(0., &bias)?;
    if caps.get(b.0, e.0) != 0. {
        let y = |i: Node| g.get(i.0, b.0) + g.get(i.0, e.0);
        let bc = g.get(b.0, out.0) + g.get(e.0, out.0);
        return Ok(([y(b) + y(e), bc, y(out), g.get(out.0, out.0)], cbc));
    }
    let y =
        |i: Node, j: Node| g.get(i.0, j.0) - g.get(i.0, e.0) * g.get(e.0, j.0) / g.get(e.0, e.0);
    Ok(([y(b, b), y(b, out), y(out, b), y(out, out)], cbc))
}

// The numerator is s C1 (s Cbc - Ycb), and the quadratic denominator
// never needs to recover Cbc by subtracting C1.
fn check_coupled_stage(c: &Circuit, c1: f64) -> Result<()> {
    let out = c.node("c").unwrap();
    let ([bb, bc, cb, cc], cbc) = stage_admittance(c, ["b", "e", "c"], 0)?;
    let rs = 200.;
    let sum = bb + bc + cb + cc;
    let det = bb * cc - bc * cb;
    let a = c1 * cbc * (1. + rs * sum);
    let b = c1 * (cc + rs * det) + cbc * sum;
    let q = -0.5 * (b + (b * b - 4. * a * det).sqrt());
    let pz = checked(c, vin(), (out, GROUND))?;
    assert_eq!(pz.poles.len(), 2);
    for (p, expected) in pz.poles.iter().zip([q / a, det / q]) {
        assert!(
            p.im == 0. && (p.re / expected - 1.).abs() < 1e-9,
            "{p:?} vs {expected}"
        );
    }
    compare(&pz.zeros, &[Z::default(), Z::new(cb / cbc, 0.)]);
    assert!((pz.gain.unwrap() * (1. + rs * sum) - 1.).abs() < 1e-9);
    Ok(())
}

#[test]
fn coupled_bjt_partial_rounding_sweep() -> Result<()> {
    // At 5 nF, Cbc sweeps from below half an ulp to thousands of ulps.
    for rc in (11500..=13500).step_by(100).chain([11810, 11920, 12160]) {
        for tr in ["470p", "1n"] {
            let c = coupled_stage("C1 a0 b 5n", "e", rc, &format!("tr={tr}"), "")?;
            check_coupled_stage(&c, 5e-9)?;
        }
    }
    Ok(())
}

// J is below half an ulp of 5 nF at 590 ohms and about 0.511 ulp
// at 11920 ohms. At the fast poles the coupling capacitors and even
// the 10 pF load are shorts to much better than the 1 ppb tolerance.
const LOAD_RESISTANCES: [usize; 2] = [590, 11920];

fn loaded_stage(load: &str, rc: usize) -> Result<Circuit> {
    coupled_stage("C1 a0 b 5n", "e", rc, "tr=470p", load)
}

fn check_fast_poles(c: &Circuit, output: &str, slow: usize, expected: &[f64]) -> Result<()> {
    let output = (c.node(output).unwrap(), GROUND);
    let pz = checked(c, vin(), output)?;
    assert_eq!(pz.poles.len(), slow + expected.len(), "{pz:?}");
    assert!(pz.poles.iter().all(|p| p.re < 0.), "{pz:?}");
    for (p, &fast) in pz.poles.iter().zip(expected) {
        assert!(
            (*p - Z::new(fast, 0.)).abs() < 1e-9 * fast.abs(),
            "{p:?} vs {fast}"
        );
    }
    Ok(())
}

#[test]
fn coupled_bjt_grounded_load_keeps_input_island() -> Result<()> {
    for rc in LOAD_RESISTANCES {
        let c = loaded_stage("CL c 0 10p", rc)?;
        let ([bb, ..], j) = stage_admittance(&c, ["b", "e", "c"], 0)?;
        // CL grounds the collector, so J sees the base and source in parallel.
        check_fast_poles(&c, "c", 2, &[-(bb + 1. / 200.) / j])?;
    }
    Ok(())
}

#[test]
fn collector_substrate_charge_keeps_the_reverse_transit_pole() -> Result<()> {
    let c = coupled_stage("C1 a0 b 5n", "e", 590, "tr=470p cjs=1p", "")?;
    let ([bb, ..], j) = stage_admittance(&c, ["b", "e", "c"], 0)?;
    // At the J pole the substrate junction shorts the collector to ground.
    check_fast_poles(&c, "c", 2, &[-(bb + 1. / 200.) / j])
}

#[test]
fn coupled_bjt_output_coupling_keeps_both_islands() -> Result<()> {
    for rc in LOAD_RESISTANCES {
        let c = loaded_stage("C2 c out 5n\nRL out 0 10k", rc)?;
        let ([bb, bc, cb, cc], j) = stage_admittance(&c, ["b", "e", "c"], 0)?;
        // det(Y + s J [1,-1;-1,1]) is linear in s.
        let a = bb + 1. / 200.;
        let d = cc + 1. / 10000.;
        let fast = -(a * d - bc * cb) / (j * (a + bc + cb + d));
        check_fast_poles(&c, "out", 2, &[fast])?;
    }
    Ok(())
}

#[test]
fn collector_coupling_keeps_reverse_charge_beside_base_emitter_storage() -> Result<()> {
    let load = "C2 c out 5n\nRL out 0 10k";
    for rc in LOAD_RESISTANCES {
        for model in ["tf=300p", "cje=1p"] {
            let stage =
                |tr: &str| coupled_stage("C1 a0 b 5n", "e", rc, &format!("{model} {tr}"), load);
            let c = stage("tr=470p")?;
            let ([bb, bc, cb, cc], j) = stage_admittance(&c, ["b", "e", "c"], 0)?;
            // Short C1, C2 and Cbe for the J pole. At the other three
            // poles J is negligible, so compare to the TR=0 pencil.
            let a = bb + 1. / 200.;
            let d = cc + 1. / 10000.;
            let fast = -(a * d - bc * cb) / (j * (a + bc + cb + d));
            let output = (c.node("out").unwrap(), GROUND);
            let pz = checked(&c, vin(), output)?;
            assert_eq!(pz.poles.len(), 4, "{pz:?}");
            compare(&pz.poles[..1], &[Z::new(fast, 0.)]);
            compare(
                &pz.poles[1..],
                &checked_poles(&stage("tr=0")?, output)?.poles,
            );
        }
    }
    Ok(())
}

#[test]
fn kilofarad_coupling_retains_both_intrinsic_junctions() -> Result<()> {
    let stage = |model| coupled_stage("C1 a0 b 1k", "e", 590, model, "");
    let c = stage("cje=1p tr=470p")?;
    let ([bb, bc, cb, cc], j) = stage_admittance(&c, ["b", "e", "c"], 0)?;
    let a = bb + 1. / 200.;
    let fast = -(a * cc - bc * cb) / (j * (a + bc + cb + cc));
    let output = (c.node("c").unwrap(), GROUND);
    let pz = checked(&c, vin(), output)?;
    assert_eq!(pz.poles.len(), 3, "{pz:?}");
    assert!(pz.poles.iter().all(|p| p.re < 0.), "{pz:?}");
    compare(&pz.poles[..1], &[Z::new(fast, 0.)]);
    compare(
        &pz.poles[1..],
        &checked_poles(&stage("cje=1p")?, output)?.poles,
    );
    Ok(())
}

#[test]
fn coupled_bjt_island_enclosing_both_junctions_has_no_common_mode_pole() -> Result<()> {
    for rc in LOAD_RESISTANCES {
        let stage = |model| {
            let c = coupled_stage("C1 a0 b 5n", "e", rc, model, "Cf b c 10p\nCbe b e 10p")?;
            checked(&c, vin(), (c.node("c").unwrap(), GROUND))
        };
        // Cbc is in parallel with Cf, far below the 1 ppb tolerance.
        let pz = stage("tf=300p tr=470p")?;
        assert_eq!(pz.poles.len(), 3, "{pz:?}");
        assert!(pz.poles.iter().all(|p| p.re < 0.), "{pz:?}");
        compare_transfer(&pz, &stage("tf=300p")?);
    }
    Ok(())
}

#[test]
fn coupled_bjt_island_enclosing_only_base_emitter_keeps_collector_charge() -> Result<()> {
    for rc in LOAD_RESISTANCES {
        // Exercise both an explicit plate and diffusion or depletion
        // alone. The reverse-charge retry must preserve the isolated J.
        for (model, load) in [
            ("tf=300p tr=470p", "Cbe b e 10p"),
            ("tf=300p tr=470p", ""),
            ("cje=1p tr=470p", ""),
        ] {
            let c = coupled_stage("C1 a0 b 5n", "e", rc, model, load)?;
            let ([bb, bc, cb, cc], j) = stage_admittance(&c, ["b", "e", "c"], 0)?;
            let a = bb + 1. / 200.;
            let fast = -(a * cc - bc * cb) / (j * (a + bc + cb + cc));
            check_fast_poles(&c, "c", 2, &[fast])?;
        }
    }
    Ok(())
}

// With the collectors shorted to the following bases, the conductance
// rows are [a,bc,0], [cb,m,bc2], [0,cb2,d]. Expand the determinant
// with junctions across adjacent nodes, then solve the quadratic.
fn cascade_roots([a, bc, cb, m, bc2, cb2, d]: [f64; 7], [j1, j2]: [f64; 2]) -> [f64; 2] {
    let q2 = j1 * j2 * (a + bc + cb + m + bc2 + cb2 + d);
    let q1 = j1 * ((a + bc + cb + m) * d - bc2 * cb2) + j2 * (a * (m + bc2 + cb2 + d) - bc * cb);
    let q0 = a * (m * d - bc2 * cb2) - bc * cb * d;
    let q = -0.5 * (q1 + (q1 * q1 - 4. * q2 * q0).sqrt());
    [q / q2, q0 / q]
}

#[test]
fn coupled_bjt_cascade_keeps_both_fast_poles() -> Result<()> {
    for (rc, rc2) in [(590, 590), (11920, 11920), (590, 11920), (11920, 590)] {
        let load = format!(
            "C2 c b2 5n\nRb3 vcc b2 36k\nRb4 b2 0 20k\n\
             Rc2 vcc c2 {rc2}\nRe2 e2 0 2k\nQ2 c2 b2 e2 qm"
        );
        for (model, slow) in [
            ("tr=470p", 2),
            ("tf=300p tr=470p", 4),
            ("cje=1p tr=470p", 4),
        ] {
            let c = coupled_stage("C1 a0 b 5n", "e", rc, model, &load)?;
            let ([bb, bc, cb, cc], j1) = stage_admittance(&c, ["b", "e", "c"], 0)?;
            let ([bb2, bc2, cb2, cc2], j2) = stage_admittance(&c, ["b2", "e2", "c2"], 1)?;
            if rc != rc2 {
                assert_eq!(j1 + j2, j1.max(j2));
            }
            let y = [bb + 1. / 200., bc, cb, cc + bb2, bc2, cb2, cc2];
            check_fast_poles(&c, "c2", slow, &cascade_roots(y, [j1, j2]))?;
        }
    }
    Ok(())
}

// The next four tests use bisection of det(G+sC) with 85 decimal digits
// as a reference. Stamp individual junctions at the DC solution before
// adding any plates (Vb = 1.05081117110804 V, Ve = 0.323922496525502 V,
// Vc = 2.90538897140328 V at 590 ohms).
#[test]
fn single_small_pivot_keeps_both_intrinsic_junctions() -> Result<()> {
    for (input, middle, slow) in [
        ("C1 a0 b 1m", -3.74255528263436e9, -0.0810274906308148),
        ("C1 a0 b 10u", -3.74255532588754e9, -8.102748969437),
    ] {
        let c = coupled_stage(input, "e", 590, "cje=1p tr=470p", "")?;
        check_fast_poles(&c, "c", 0, &[-9.87400035218042e51, middle, slow])?;
    }
    Ok(())
}

#[test]
fn middle_shift_keeps_all_six_cascade_poles() -> Result<()> {
    // At 10 kΩ the second reverse-transit pole is over 15 decades
    // above the B-E poles, all inside the gap between the two solves.
    for (rc2, poles) in [
        (
            "590",
            [
                -2.24016070275147e52,
                -5.79743252527685e51,
                -3.74255532558622e9,
                -3.21202375876633e9,
                -785.453132049119,
                -8.10274896944964,
            ],
        ),
        (
            "10k",
            [
                -1.26441347226580e52,
                -3.34996725549871e25,
                -3.74255532558624e9,
                -3.21202361365641e9,
                -785.453171121391,
                -8.10274896944964,
            ],
        ),
    ] {
        let load = format!(
            "C2 c b2 100n\nRb3 vcc b2 36k\nRb4 b2 0 20k\n\
             Rc2 vcc c2 {rc2}\nRe2 e2 0 2k\nQ2 c2 b2 e2 qm"
        );
        let c = coupled_stage("C1 a0 b 10u", "e", 590, "cje=1p tr=470p", &load)?;
        check_fast_poles(&c, "c2", 0, &poles)?;
    }
    Ok(())
}

#[test]
fn middle_shift_keeps_three_separated_transit_poles() -> Result<()> {
    let load = "C2 c b2 5n\nRb3 vcc b2 36k\nRb4 b2 0 20k\n\
                Rc2 vcc c2 5k\nRe2 e2 0 2k\nQ2 c2 b2 e2 qm\n\
                C3 c2 b3 5n\nRb5 vcc b3 36k\nRb6 b3 0 20k\n\
                Rc3 vcc c3 11920\nRe3 e3 0 2k\nQ3 c3 b3 e3 qm";
    let c = coupled_stage("C1 a0 b 5n", "e", 590, "tr=470p", load)?;
    // At the geometric mean of the two missing transit rates, one
    // scaled eigenvalue is within 2e-10 of zero and the other of one.
    let poles = [
        -1.37361617826420e52,
        -4.86104461557173e39,
        -6.79661867358274e19,
        -16205.4980488477,
        -15709.0798435338,
        -11667.5977765603,
    ];
    check_fast_poles(&c, "c3", 0, &poles)
}

#[test]
fn middle_shift_keeps_both_bypassed_emitters_without_transit_charge() -> Result<()> {
    let load = "C2 c b2 1k\nRb3 vcc b2 36k\nRb4 b2 0 20k\n\
                Rc2 vcc c2 590\nRe2 e2 0 2k\nQ2 c2 b2 e2 qm\n\
                Ce e 0 100u\nCe2 e2 0 100u";
    let c = coupled_stage("C1 a0 b 1k", "e", 590, "cje=1p cjc=1p", load)?;
    let poles = [
        -7.84446398690475e9,
        -2.29536618434744e9,
        -2.73557311260896e8,
        -66.8627724039001,
        -65.5021100893588,
        -8.10274901776509e-8,
        -7.85453996894804e-8,
    ];
    check_fast_poles(&c, "c2", 0, &poles)
}

#[test]
fn grounded_cascade_keeps_both_fast_poles() -> Result<()> {
    let load = "C2 c b2 5n\nRb3 vcc b2 36k\nRb4 b2 0 20k\n\
                Rc2 vcc c2 590\nRe2 e2 0 2k\nQ2 c2 b2 e2 qm\nCL c2 0 10p";
    for (model, slow) in [
        ("tr=470p", 3),
        ("tf=300p tr=470p", 5),
        ("cje=1p tr=470p", 5),
    ] {
        let c = coupled_stage("C1 a0 b 5n", "e", 11920, model, load)?;
        let ([bb, bc, cb, cc], j1) = stage_admittance(&c, ["b", "e", "c"], 0)?;
        let ([bb2, ..], j2) = stage_admittance(&c, ["b2", "e2", "c2"], 1)?;
        // CL shorts c2 to ground. J1 spans the two remaining nodes,
        // and J2 shunts the second one to ground.
        let a = bb + 1. / 200.;
        let m = cc + bb2;
        let q2 = j1 * j2;
        let q1 = j1 * (a + bc + cb + m) + j2 * a;
        let q0 = a * m - bc * cb;
        let q = -0.5 * (q1 + (q1 * q1 - 4. * q2 * q0).sqrt());
        check_fast_poles(&c, "c2", slow, &[q / q2, q0 / q])?;
    }
    Ok(())
}

#[test]
fn three_stage_cascade_keeps_each_junction_pole() -> Result<()> {
    for (outer, middle) in [(590, 11920), (11920, 590)] {
        let load = format!(
            "C2 c b2 5n\nRb3 vcc b2 36k\nRb4 b2 0 20k\n\
             Rc2 vcc c2 {middle}\nRe2 e2 0 2k\nQ2 c2 b2 e2 qm\n\
             C3 c2 b3 5n\nRb5 vcc b3 36k\nRb6 b3 0 20k\n\
             Rc3 vcc c3 {outer}\nRe3 e3 0 2k\nQ3 c3 b3 e3 qm"
        );
        let c = coupled_stage("C1 a0 b 5n", "e", outer, "tr=470p", &load)?;
        let ([bb, bc, cb, cc], j1) = stage_admittance(&c, ["b", "e", "c"], 0)?;
        let ([bb2, bc2, cb2, cc2], j2) = stage_admittance(&c, ["b2", "e2", "c2"], 1)?;
        let ([bb3, bc3, cb3, d], j3) = stage_admittance(&c, ["b3", "e3", "c3"], 2)?;
        let (a, m, n) = (bb + 1. / 200., cc + bb2, cc2 + bb3);
        // The two scales differ by over 30 decades. At each scale short
        // the larger junctions and open the smaller ones.
        let fast = if j1 < j2 {
            let y = [a, bc, cb, m + bc2 + cb2 + n, bc3, cb3, d];
            let [p, q] = cascade_roots(y, [j1, j3]);
            let left = m - bc * cb / a;
            let right = n - bc3 * cb3 / d;
            let r = -(left * right - bc2 * cb2) / (j2 * (left + bc2 + cb2 + right));
            [p, q, r]
        } else {
            let left = a + bc + cb + m;
            let right = n + bc3 + cb3 + d;
            let k = bc2 * cb2;
            let p = -(left * right - k) / (j2 * (left + bc2 + cb2 + right));
            let l = a * m - bc * cb;
            let r = n * d - bc3 * cb3;
            let q2 = j1 * j3 * (left * right - k);
            let q1 = j1 * (left * r - k * d) + j3 * (l * right - k * a);
            let q0 = l * r - k * a * d;
            let q = -0.5 * (q1 + (q1 * q1 - 4. * q2 * q0).sqrt());
            [p, q / q2, q0 / q]
        };
        check_fast_poles(&c, "c3", 3, &fast)?;
    }
    Ok(())
}

#[test]
fn direct_coupled_stages_keep_both_fast_poles() -> Result<()> {
    let load = "Rc2 vcc c2 590\nRe2 e2 0 2k\nQ2 c2 c e2 qm";
    let c = coupled_stage("C1 a0 b 5n", "e", 8000, "cje=1p tr=470p", load)?;
    let bias = c.dc(0., &Backend::Auto)?;
    let j1 = -c.bjt_point(0, &bias)?.caps.c[1];
    let j2 = -c.bjt_point(1, &bias)?.caps.c[1];
    let (g, _) = c.jacobians(0., &bias)?;
    // Both B-E capacitors short at the fast poles. The first collector
    // is the second base, so count its KCL equation just once.
    let [b, e, m, e2, o] = ["b", "e", "c", "e2", "c2"].map(|s| c.node(s).unwrap().0);
    let y = |i, j, k, l| g.get(i, k) + g.get(i, l) + g.get(j, k) + g.get(j, l);
    let a = y(b, e, b, e) + 1. / 200.;
    let bc = y(b, e, m, e2);
    let cb = y(m, e2, b, e);
    let mid = y(m, e2, m, e2);
    let bc2 = g.get(m, o) + g.get(e2, o);
    let cb2 = g.get(o, m) + g.get(o, e2);
    let cc2 = g.get(o, o);
    let y = [a, bc, cb, mid, bc2, cb2, cc2];
    check_fast_poles(&c, "c2", 3, &cascade_roots(y, [j1, j2]))
}

#[test]
fn darlington_shared_collector_keeps_one_reverse_charge_mode() -> Result<()> {
    let load = "Re2 e2 0 2k\nQ2 c e e2 qm";
    for rc in LOAD_RESISTANCES {
        for model in ["cje=1p tr=470p", "tf=300p tr=470p"] {
            let c = coupled_stage("C1 a0 b 5n", "e", rc, model, load)?;
            let collector = c.node("c").unwrap();
            let pz = checked(&c, vin(), (collector, GROUND))?;
            // Shorting the first B-E capacitor puts J1 and J2 in parallel.
            // Start with the second B-E capacitor shorted as well.
            let bias = c.dc(0., &Backend::Auto)?;
            let j1 = -c.bjt_point(0, &bias)?.caps.c[1];
            let q2 = c.bjt_point(1, &bias)?;
            let (j2, cbe2) = (-q2.caps.c[1], -q2.caps.c[6]);
            let (g, _) = c.jacobians(0., &bias)?;
            let island = ["b", "e", "e2"].map(|s| c.node(s).unwrap().0);
            let (e2, col) = (island[2], collector.0);
            let row = |i| island.iter().map(|&k| g.get(i, k)).sum::<f64>();
            let column = |k| island.iter().map(|&i| g.get(i, k)).sum::<f64>();
            let a = 1. / 200. + island.map(row).iter().sum::<f64>();
            let (bc, cb, cc) = (column(col), row(col), g.get(col, col));
            let pole = |[a, b, c, d]: [f64; 4]| -(a * d - b * c) / ((j1 + j2) * (a + b + c + d));
            // With TF alone Cbe2 is just 0.32 aF. Eliminate Ve2 - Ve at
            // the first estimate to include its 9 ppb correction at 11920 Ω.
            let d = g.get(e2, e2) + pole([a, bc, cb, cc]) * cbe2;
            let x = column(e2) / d;
            let y = g.get(col, e2) / d;
            let fast = pole([
                a - x * row(e2),
                bc - x * g.get(e2, col),
                cb - y * row(e2),
                cc - y * g.get(e2, col),
            ]);
            assert_eq!(pz.poles.len(), 4, "{pz:?}");
            compare(&pz.poles[..1], &[Z::new(fast, 0.)]);
            assert!(pz.poles.iter().all(|p| p.re < 0.), "{pz:?}");
            assert_eq!(pz.zeros.len(), 4, "{pz:?}");
            assert!(pz.zeros.contains(&Z::default()), "{pz:?}");
        }
    }
    Ok(())
}

#[test]
fn kilofarad_coupling_keeps_depletion_pole() -> Result<()> {
    // The biased 20 fF junction contributes less than half an ulp to
    // 1 kF. Its fast pole near -8.98e10 rad/s must survive with or without TR.
    for model in ["cjc=20f", "tr=470p cjc=20f"] {
        let c = coupled_stage("C1 a0 b 1k", "e", 590, model, "")?;
        check_coupled_stage(&c, 1e3)?;
    }
    Ok(())
}

fn check_coupled_junction(plate: &str, device: &str) -> Result<()> {
    let c = parse_netlist(&format!(
        "Vin in 0 0 AC 1\nVcc cc 0 1\nRs in a 200\n{plate}\n\
         Rb b 0 1k\nRc cc c 2k\n{device}"
    ))?;
    let (b, out) = (c.node("b").unwrap(), c.node("c").unwrap());
    let (_, caps) = c.jacobians(0., &c.dc(0., &Backend::Auto)?)?;
    let jb = -caps.get(out.0, b.0);
    let jc = caps.get(out.0, out.0);
    assert!(jb > 0. && jb < 2. * f64::EPSILON * 5e-6);
    let pz = checked(&c, vin(), (b, GROUND))?;
    assert_eq!(pz.poles.len(), 2);
    // With a shorted to b, Qb = Jb Vb - Jc Vc sees Rs || Rb at b
    // and Rc at c. TF with VAF gives Jb != Jc. At the slow pole the
    // junction is open. Allow 10 ppb for the junction conductances.
    let fast = -1. / (2000. * jc + 1000. / 6. * jb);
    let slow = -1. / (1200. * 5e-6);
    for (p, expected) in pz.poles.iter().zip([fast, slow]) {
        assert!(p.im == 0. && (p.re / expected - 1.).abs() < 1e-8, "{p:?}");
    }
    Ok(())
}

#[test]
fn coupled_cutoff_base_emitter_keeps_forward_transit_pole() -> Result<()> {
    check_coupled_junction("C1 a b 5u", "Q1 cc b c x\n.model x npn(tf=1n)")
}

#[test]
fn coupled_bjt_with_base_tied_to_emitter_keeps_reverse_transit_pole() -> Result<()> {
    check_coupled_junction("C1 a b 5u", "Q1 c b b x\n.model x npn(tr=1n)")
}

#[test]
fn coupled_reverse_biased_diode_keeps_transit_pole() -> Result<()> {
    check_coupled_junction("C1 a b 5u", "D1 b c x\n.model x d(tt=1n)")
}

#[test]
fn coupled_nonreciprocal_base_emitter_charge() -> Result<()> {
    check_coupled_junction("C1 a b 5u", "Q1 cc b c x\n.model x npn(tf=1n vaf=50)")
}

#[test]
fn diode_depletion_plate_keeps_small_transit_pole() -> Result<()> {
    check_coupled_junction(
        "D2 a b y\n.model y d(cjo=5u)",
        "D1 b c x\n.model x d(tt=1n)",
    )
}

#[test]
fn summed_kcl_preserves_current_drives() -> Result<()> {
    for terminals in ["a0 0", "a0 b", "a0 c"] {
        let input = format!("C1 a0 b 5n\nI1 {terminals} 0 AC 1");
        let c = coupled_stage(&input, "e", 590, "tr=470p", "")?;
        let pz = checked(
            &c,
            XfSource::Current("I1".into()),
            (c.node("c").unwrap(), GROUND),
        )?;
        assert_eq!(pz.poles.len(), 2);
    }
    Ok(())
}

#[test]
fn reverse_charge_alone_keeps_a_fast_unstable_pole() -> Result<()> {
    let c = parse_netlist(
        "Vin in 0 0 AC 1\nVcc vcc 0 3\nRb in b 200\nG1 vcc c c vcc 1m\n\
         Q1 c b 0 qm\n.model qm npn tr=470p",
    )?;
    // Cbc sees 200 - 1000 ohms. Allow for GMIN and the off-state BJT.
    let cbc = -c.bjt_point(0, &c.dc(0., &Backend::Auto)?)?.caps.c[1];
    let pz = checked(&c, vin(), (c.node("c").unwrap(), GROUND))?;
    assert_eq!(pz.poles.len(), 1);
    let p = pz.poles[0];
    assert!(p.im == 0. && (p.re * 800. * cbc - 1.).abs() < 1e-7, "{p:?}");
    Ok(())
}

const PARALLEL: &str = "Q1 out b e x\nQ2 out b e x\nQ3 out b e x\nRe e 0 100";

#[test]
fn reverse_biased_transit_charge_preserves_common_emitter_transfer() -> Result<()> {
    let q = "Q1 out b 0 x";
    for (supply, stage, model, tr) in [
        (5., q, "re=1", "1n"),
        (5., q, "re=1 rc=10", "1n"),
        (5., "Q1 out b e x\nRe e 0 100", "", "1n"),
        // Removing several contributions at the same terminals can leave roundoff.
        (5., PARALLEL, "", "1n"),
        // Cbc changes the rounded base diagonal but loses most of its bits.
        (1.2, q, "re=1", "1n"),
        (-1.2, q, "re=1", "1n"),
        (1.2, PARALLEL, "", "1n"),
        (3., q, "re=0.1", "1p"),
        (12., q, "re=10 tf=10p", "1n"),
        // Vbc controls Qbe without grounding the floating B-E pair.
        // Check both poles-only and driven results against TR=0.
        (1.2, "Q1 out b e x\nRe e 0 1", "tf=10p vaf=50", "1n"),
        (5., "Q1 out b e x\nRe e 0 1", "tf=10p vaf=50", "1n"),
        // A series probe alone provides no storage path to ground.
        (1.2, "Q1 out b e x\nVsense e tap 0\nRe tap 0 1", "", "1n"),
    ] {
        let reference = common_emitter(supply, stage, model)?;
        let pz = common_emitter(supply, stage, &format!("{model} tr={tr}"))?;
        assert_eq!(pz.poles.len(), 2);
        if supply == 5. && model == "re=1" {
            // ngspice-47, pz in 0 out 0 vol pz. Allow 3 ppm for the DC bias.
            let poles = [-3.3333333260207e9, -4.318121718118959e8];
            for (pole, expected) in pz.poles.iter().zip(poles) {
                assert!(pole.im == 0. && (pole.re / expected - 1.).abs() < 3e-6);
            }
        }
        compare_transfer(&pz, &reference);
    }
    Ok(())
}

#[test]
fn direct_coupled_collector_does_not_ground_the_next_base() -> Result<()> {
    // V(mid) controls Qbe1 through TF and VAF, but Q1 stores no charge
    // at its collector. Only Q2's B-E pair belongs to the floating island.
    for (first, poles) in [
        ("Q1 mid b 0 y", 3),
        ("Q1 mid b e1 y\nRe1 e1 0 1\nCe1 e1 0 1p", 4),
    ] {
        let stage = format!(
            "{first}\nRc1 cc mid 1.3k\nQ2 out mid e x\nRe e 0 1\n\
             .model y npn(is=1e-15 bf=80 cje=1p tf=10p vaf=50)"
        );
        let reference = common_emitter(1.2, &stage, "")?;
        let pz = common_emitter(1.2, &stage, "tr=1n")?;
        assert_eq!(pz.poles.len(), poles, "{pz:?}");
        compare_transfer(&pz, &reference);
    }
    Ok(())
}

#[test]
fn merged_base_row_keeps_the_reciprocal_emitter_link() -> Result<()> {
    let stage = "Q1 out b e x\nRe e 0 1";
    let mut circuit = emitter_circuit(1.2, "Rb in tap 2k", stage, "tr=1n")?;
    let [tap, b, out] = ["tap", "b", "out"].map(|name| circuit.node(name).unwrap());
    // The base charge moves to the tap row, but dQe/dVb stays in column b.
    circuit.close_contact_at_jump(0., tap, b, &circuit.initial(), &Backend::Auto)?;
    let pz = checked(&circuit, vin(), (out, GROUND))?;
    let reference = common_emitter(1.2, stage, "")?;
    compare_transfer(&pz, &reference);
    Ok(())
}

#[test]
fn floating_base_emitter_networks_preserve_the_transfer() -> Result<()> {
    let pair = "Q1 out b e x\nQ2 other ref e x\nVref ref 0 .7\nRe e 0 100\n\
                Rc2 cc other 1k\nCl2 other 0 .3p";
    // The buffer forces zero voltage across Ce. Only after applying
    // this constraint does the emitter float, requiring the XF retry.
    let buffered = "Q1 out b e x\nRe e 0 1\nCe e x 1p\nEx x 0 e 0 1\nCx x 0 1p";
    for (supply, stage, model) in [
        (5., PARALLEL, "re=1"),
        (5., PARALLEL, "rb=100"),
        (5., PARALLEL, "re=1 rb=100"),
        (1.2, PARALLEL, "re=1"),
        (1.2, PARALLEL, "rb=100"),
        (5., "Q1 b b 0 x\nQ2 out b 0 x", "re=1"),
        (5., pair, "rb=100"),
        (5., buffered, ""),
    ] {
        let reference = common_emitter(supply, stage, model)?;
        let pz = common_emitter(supply, stage, &format!("{model} tr=1n"))?;
        compare(&pz.poles, &reference.poles);
        let (fast, slow) = pz.zeros.split_last().unwrap();
        let (expected, others) = reference.zeros.split_last().unwrap();
        compare(slow, others);
        // The fast zero and gain depend on GMIN recovered by subtracting
        // two transconductances. Allow 1 ppm across the two DC solves.
        assert!((*fast - *expected).abs() < 1e-6 * expected.abs(), "{pz:?}");
        assert!((pz.gain.unwrap() / reference.gain.unwrap() - 1.).abs() < 1e-6);
    }
    Ok(())
}

#[test]
fn missed_cancellation_retries_after_pencil_error() -> Result<()> {
    // The pinned emitter leaves a zero at gm/Cbc outside binary64.
    // The undeflated pencil fails before it can reach the XF check.
    let stage = "Q1 out b e x\nVe e 0 0";
    let c = emitter_circuit(18.5, "Rb in b 2k", stage, "tr=1n")?;
    let q = c.bjt_point(0, &c.dc(0., &Backend::Auto)?)?;
    let cbc = -q.caps.c[1];
    assert!(cbc > 0. && (q.gm / cbc).is_infinite());
    let pz = checked(&c, vin(), (c.node("out").unwrap(), GROUND))?;
    let reference = common_emitter(18.5, stage, "")?;
    assert!(pz.zeros.is_empty());
    compare(&pz.poles, &reference.poles);
    assert!((pz.gain.unwrap() / reference.gain.unwrap() - 1.).abs() < 1e-9);
    Ok(())
}

#[test]
fn failed_deflation_preserves_the_full_pencil_diagnostic() -> Result<()> {
    // The storage walk sees a floating Q1 and a pinned Q2. The buffers
    // hold Q1's bias fixed, so both reduced pencils have zero transfer.
    // Only the full pencil has the out-of-range pole at -1/(Rc Cbc).
    for (tr, expected) in [("0", "zero transfer"), ("1n", "non-finite pole-zero root")] {
        let circuit = parse_netlist(&format!(
            "Vin in 0 1.2\nVcc cc 0 18.5\nRc cc out 1k\nVb vb 0 .7\nVe t 0 0\n\
             Eb b 0 vb 0 1\nEe e 0 t 0 1\nQ1 out b e x\nQ2 in vb t x\n\
             .model x npn(is=1e-15 bf=80 cje=1p tr={tr})"
        ))?;
        let output = (circuit.node("out").unwrap(), GROUND);
        assert!(checked_poles(&circuit, output)?.poles.is_empty());
        let error = diagnostic(&circuit, Some(vin()), output);
        assert!(error.contains(expected), "{error}");
    }
    Ok(())
}

#[test]
fn zero_bias_preserves_reverse_transit_zero() -> Result<()> {
    // At zero bias Cbc = TR * IS / VT. With x = s TR and u = 1 + GMIN VT / IS,
    // the output null satisfies (x+u)(1+0.001x)+0.001x = 0, neglecting
    // junction conductances below 2e-12 S against 1/Re. For GMIN=0, u=1.
    for (options, gmin) in [(".options gmin=0", 0.), ("", 1e-12)] {
        let c = parse_netlist(&format!(
            "{options}\nVcc cc 0 0\nRc cc out 1k\nCl out 0 .3p\nVin in 0 0\n\
             Rb in b 2k\nQ1 out b 0 x\n.model x npn(is=1e-15 bf=80 cje=1p re=1 tr=1n)"
        ))?;
        let output = (c.node("out").unwrap(), GROUND);
        let pz = checked_transfer(&c, vin(), output)?;
        assert_eq!(pz.poles.len(), 3);
        // Only the driven XF check reinstates Cbc and its fast pole.
        // Both analyses agree on the two slower poles to 1e-9 relative.
        let poles_only = checked_poles(&c, output)?;
        compare(&poles_only.poles, &pz.poles[1..]);
        let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
        let u = 1. + gmin * vt / 1e-15;
        let b: f64 = 1. + 0.001 * (1. + u);
        let q = 0.5 * (b + (b * b - 0.004 * u).sqrt());
        compare(
            &pz.zeros,
            &[Z::new(-1e12 * q, 0.), Z::new(-1e9 * u / q, 0.)],
        );
    }
    Ok(())
}

fn bypassed_emitter(supply: f64, input: &str, rail: &str) -> Result<(PoleZero, f64)> {
    let stage = format!("Q1 out b e x\nRe e 0 1\nCe e {rail} 1p");
    let c = emitter_circuit(supply, input, &stage, "tr=1n")?;
    let pz = checked(&c, vin(), (c.node("out").unwrap(), GROUND))?;
    // At the fast output null Ve/Vb approaches Cbe/(Cbe+Ce).
    // Read the off-diagonal C,B and B,E entries in C,B,E,S pin order.
    let q = c.bjt_point(0, &c.dc(0., &Backend::Auto)?)?;
    let (ce, cbc, cbe) = (1e-12, -q.caps.c[1], -q.caps.c[6]);
    Ok((pz, q.gm * ce / (cbc * (cbe + ce))))
}

#[test]
fn bypassed_emitter_retains_reverse_charge() -> Result<()> {
    // Ce keeps the B' pivot large. Without Cbc the zero near -1/(Re Ce)
    // still passes XF, but the fast right-half-plane zero disappears.
    for (supply, rail) in [(1.2, "0"), (5., "0"), (5., "cc")] {
        let (pz, fast) = bypassed_emitter(supply, "Rb in b 2k", rail)?;
        assert_eq!(pz.poles.len(), 3);
        assert_eq!(pz.zeros.len(), 2, "{pz:?}");
        compare(&pz.zeros[..1], &[Z::new(-1e12, 0.)]);
        assert!(
            pz.zeros[1].im == 0. && (pz.zeros[1].re / fast - 1.).abs() < 1e-9,
            "{pz:?}"
        );
    }
    Ok(())
}

#[test]
fn zero_volt_probe_preserves_emitter_bypass() -> Result<()> {
    let stage = "Q1 out b e x\nRe e 0 1\nVsense e tap 0\nCe tap 0 1p";
    for supply in [1.2, 5.] {
        let (direct, _) = bypassed_emitter(supply, "Rb in b 2k", "0")?;
        for monitor in ["", "F1 mon 0 Vsense 1\nRm mon 0 1k", "H1 mon 0 Vsense 1"] {
            let sensed = common_emitter(supply, &format!("{stage}\n{monitor}"), "tr=1n")?;
            assert_eq!(sensed.zeros.len(), 2, "{monitor}: {sensed:?}");
            compare_transfer(&sensed, &direct);
        }
    }
    Ok(())
}

#[test]
fn cascaded_bypassed_emitters() -> Result<()> {
    let input = "Rb1 in b1 2k\nQ1 mid b1 e1 x\nRe1 e1 0 1\nCe1 e1 0 1p\n\
                 Rc1 cc mid 1k\nCl1 mid 0 .3p\nCc mid b 1u\nVbias vb 0 .7\nRb2 vb b 2k";
    let stage = "Q2 out b e x\nRe2 e 0 2\nCe2 e 0 2p";
    let cascade = |model| {
        let c = emitter_circuit(5., input, stage, model)?;
        checked(&c, vin(), (c.node("out").unwrap(), GROUND))
    };
    // Two unresolved fast zeros leave the coupling zero and the two
    // -1/(Re Ce) zeros. Acceptance still requires all three XF checks.
    let reduced = cascade("tr=1n")?;
    assert_eq!(reduced.poles.len(), 6);
    compare(&reduced.zeros, &[-1e12, -2.5e11, 0.].map(|z| Z::new(z, 0.)));

    // With resolvable Cbc the cascade retains both stages' RHP zeros.
    let model = "tr=1n cjc=1e-18";
    let full = cascade(model)?;
    let mut expected = vec![Z::default()];
    for isolated in ["Q1 out b e x\nRe e 0 1\nCe e 0 1p", stage] {
        let pz = common_emitter(5., isolated, model)?;
        assert_eq!(pz.zeros.len(), 2);
        assert!(pz.zeros[1].re > 0.);
        expected.extend(pz.zeros);
    }
    compare(&full.zeros, &expected);
    Ok(())
}

#[test]
fn bypassed_emitter_with_input_coupling_retains_fast_zero() -> Result<()> {
    // Cin alone adds an origin zero. With Rb across it the zero moves
    // to -1/(Rb Cin), changing the parity of the nonzero root count.
    for (input, extra) in [
        ("Cin in b 1u\nVbias vb 0 .7\nRb vb b 2k", 0.),
        ("Cin in b 1p\nRb in b 2k", -5e8),
    ] {
        let (pz, fast) = bypassed_emitter(5., input, "0")?;
        compare(&pz.zeros, &[extra, -1e12, fast].map(|z| Z::new(z, 0.)));
    }
    Ok(())
}

#[test]
fn bypassed_emitter_with_hidden_modes() -> Result<()> {
    // Hidden LC and RC modes add a conjugate pair and drive det(C)
    // below the normal range without changing the transfer.
    let input = "Rb in b 2k\nLh h 0 1u\nCh h 0 1p\nRz z 0 1e190\nCz z 0 1e-200";
    let (pz, fast) = bypassed_emitter(5., input, "0")?;
    let z = Z::new(0., 1e9);
    compare(
        &pz.zeros,
        &[
            z,
            z.conj(),
            Z::new(-1e10, 0.),
            Z::new(-1e12, 0.),
            Z::new(fast, 0.),
        ],
    );
    Ok(())
}

#[test]
fn common_emitter_retains_resolvable_collector_storage() -> Result<()> {
    // Tiny depletion capacitance at 5 V, then forward-biased B-C
    // diffusion alone at 0.5 V. Both give a third finite pole.
    for (supply, model, fast) in [
        (5., "re=1 tr=1n cjc=1e-18", -1e18),
        (0.5, "re=1 tr=1n", -1e13),
    ] {
        let pz = common_emitter(supply, "Q1 out b 0 x", model)?;
        assert_eq!(pz.poles.len(), 3);
        assert_eq!(pz.zeros.len(), 2);
        assert!(pz.poles[0].re < fast, "{pz:?}");
    }
    Ok(())
}

#[test]
fn ac_coupled_stages_keep_fast_poles_and_repeated_zeros() -> Result<()> {
    // Reference poles from the tridiagonal determinant recurrence in high
    // precision. Each coupling capacitor adds an origin zero and each
    // gate-drain feedforward path adds a zero at gm / Cgd.
    for (coupling, poles, gain) in [
        (
            "10n",
            [
                -2.92233889419547e9,
                -4.82417348637653e8,
                -1.56462912433110e8,
                -9090.97745027301,
                -99.9799224955161,
                -99.8957199287328,
                -99.8347936398765,
            ],
            0.1999480107179012,
        ),
        (
            "12n",
            [
                -2.92233144732996e9,
                -4.82398075658661e8,
                -1.56453108347557e8,
                -7575.80504960617,
                -83.3194060706105,
                -83.2491752933093,
                -83.2025794367635,
            ],
            0.1999566741098965,
        ),
    ] {
        let mut deck = String::new();
        let mut input = "in".to_owned();
        for i in 1..=3 {
            deck.push_str(&format!(
                "C{i} {input} g{i} {coupling}\nRg{i} g{i} 0 1meg\nCgs{i} g{i} 0 1p\n\
                 Cgd{i} g{i} d{i} 1p\nG{i} d{i} 0 g{i} 0 1m\nR{i} d{i} 0 1k\n"
            ));
            input = format!("d{i}");
        }
        deck.push_str(&format!("C4 d3 out {coupling}\nRo out 0 10k"));
        let mut zeros = [Z::default(); 7];
        zeros[4..].fill(Z::new(1e9, 0.));
        oracle(&deck, &poles.map(|p| Z::new(p, 0.)), &zeros, gain)?;
    }
    for (coupling, poles, gain) in [
        (
            "10u",
            [-1.10000000111091e12, -9.09090909173722, -0.0999999998798989],
            0.9999999999,
        ),
        (
            "12u",
            [-1.10000000092576e12, -7.57575757633266, -0.0833333332499298],
            0.9999999999166667,
        ),
    ] {
        oracle(
            &format!(
                "C1 in g {coupling}\nRg g 0 1meg\nCgs g 0 1f\nCgd g d 1f\n\
                      G1 d 0 g 0 10m\nR1 d 0 1k\nC2 d out {coupling}\nRo out 0 10k"
            ),
            &poles.map(|p| Z::new(p, 0.)),
            &[Z::default(), Z::default(), Z::new(1e13, 0.)],
            gain,
        )?;
    }
    Ok(())
}

#[test]
fn amplifier_wire_keeps_fast_zeros_in_both_node_orders() -> Result<()> {
    // Roots of the system and bordered determinants with exact card values.
    // At high frequency the gain tends to -gm1 Rc / (1 - gm1 Rc).
    let poles = [-2.039989607831e18, -3.916586134171e11, -5.006391270433e8];
    let zeros = [-1.207313142101e19, -9.999999699000e8, 3.313142200573e16];
    for stage in [
        "G2 a 0 g2 0 1m\nRa a b 100\nCb b 0 5f",
        "Cb b 0 5f\nRa a b 100\nG2 a 0 g2 0 1m",
        // Split the same drive into gm (V(g2) - V(a)) + gm V(x), with
        // V(x) = V(a). Now the a and b coefficients are 9 and -10 mS.
        "G2 a 0 g2 a 1m\nG3 a 0 x 0 1m\nEbuf x 0 a 0 1\nRa a b 100\nCb b 0 5f",
        "Cb b 0 5f\nRa a b 100\nEbuf x 0 a 0 1\nG3 a 0 x 0 1m\nG2 a 0 g2 a 1m",
    ] {
        oracle(
            &format!(
                "G1 g2 0 in out 1m\nRz g2 z 2k\nCc z out 1p\n{stage}\n\
                 Rb b c 5m\nC2 c 0 0.1f\nRc c out 1m"
            ),
            &poles.map(|p| Z::new(p, 0.)),
            &zeros.map(|z| Z::new(z, 0.)),
            -1. / 999999.,
        )?;
    }
    Ok(())
}

#[test]
fn first_order_transfers_preserve_schema_v1_rounding() -> Result<()> {
    // Match the exact schema_v1 rows selected by the CLI contract test.
    let legacy = cfg!(all(
        target_os = "linux",
        target_env = "gnu",
        target_arch = "x86_64"
    )) && libm::legacy_hypot();
    let (rc_error, all_pass_error) = if legacy {
        (3.405024333224138e-16, 1.831026719408895e-15)
    } else {
        (4.386171382934437e-16, 1.8310267194088946e-15)
    };
    for (deck, expected) in [
        (
            "Vin in 0 1\nR1 in out 1k\nC1 out 0 1u",
            vec![-1000.0000000000002, 0., 999.9999999999998, rc_error],
        ),
        (
            "Vin in 0 1\nR1 in a 1k\nC1 a 0 1n\nE1 out in a in 2",
            vec![-1e6, 0., 999999.9999999999, 0., -1., all_pass_error],
        ),
    ] {
        let c = parse_netlist(deck)?;
        let pz = checked(&c, vin(), (c.node("out").unwrap(), GROUND))?;
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        assert_eq!(
            bits(&pz),
            expected.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            "{pz:?}"
        );
        #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
        {
            let got = bits(&pz);
            let want: Vec<_> = expected.into_iter().map(f64::to_bits).collect();
            assert_eq!(got.len(), want.len(), "{pz:?}");
            // Exact bits for all poles, zeros, and gain; bound max_relative_error (last element).
            assert_eq!(&got[..got.len() - 1], &want[..want.len() - 1], "{pz:?}");
            assert!(pz.max_relative_error.unwrap() <= 1e-14, "{pz:?}");
        }
    }
    Ok(())
}

#[test]
fn lossy_bandpass_retains_both_low_frequency_zeros() -> Result<()> {
    let c = parse_netlist(
        "Vin in 0 0
Rs in x 50
L1 x y 1u
C1 y out 10p
R1 y out 1G
L2 out m 1m
R2 m 0 50m
C2 out 0 10p
RL out 0 50",
    )?;
    let pz = checked(&c, vin(), (c.node("out").unwrap(), GROUND))?;
    compare(&pz.zeros, &[Z::new(-100., 0.), Z::new(-50., 0.)]);
    assert_eq!(pz.poles.len(), 4);
    let product = |roots: &[Z]| roots.iter().map(|z| z.abs()).product::<f64>();
    let dc = pz.gain.unwrap() * product(&pz.zeros) / product(&pz.poles);
    let load = 1. / (1. / 50. + 1. / 0.05);
    assert!((dc / (load / (50. + 1e9 + load)) - 1.).abs() < 1e-9, "{dc}");
    Ok(())
}

#[test]
fn clustered_allpass_stages_keep_real_poles_and_zeros() -> Result<()> {
    let mut deck = String::from("Vin b0 0 0\n");
    let mut poles = vec![];
    for i in 0..8 {
        let j = i + 1;
        deck.push_str(&format!(
            "R{j} b{i} a{j} 1k\nC{j} a{j} 0 {}p\nE{j} b{j} b{i} a{j} b{i} 2\n",
            1000 + 10 * i
        ));
        poles.push(Z::new(-1e6 / (1. + 0.01 * i as f64), 0.));
    }
    let c = parse_netlist(&deck)?;
    let pz = checked(&c, vin(), (c.node("b8").unwrap(), GROUND))?;
    compare(&pz.poles, &poles);
    compare(
        &pz.zeros,
        &poles.iter().map(|p| Z::new(-p.re, 0.)).collect::<Vec<_>>(),
    );
    Ok(())
}

#[test]
fn staggered_notches_keep_each_imaginary_zero_pair() -> Result<()> {
    let c = parse_netlist(
        "Vin in 0 0
Rs in a0 50
L1 a0 a1 100u
C1 a0 a1 100p
L2 a1 m2 1u
C2 m2 0 10100p
L3 a1 a3 100u
C3 a1 a3 102p
L4 a3 m4 1u
C4 m4 0 10300p
L5 a3 a5 100u
C5 a3 a5 104p
L6 a5 m6 1u
C6 m6 0 10500p
RL a5 0 50",
    )?;
    let pz = checked(&c, vin(), (c.node("a5").unwrap(), GROUND))?;
    let mut zeros = vec![];
    for i in 0..6 {
        let z = Z::new(0., 1e7 / (1. + 0.01 * i as f64).sqrt());
        zeros.extend([z, z.conj()]);
    }
    compare(&pz.zeros, &zeros);
    Ok(())
}
