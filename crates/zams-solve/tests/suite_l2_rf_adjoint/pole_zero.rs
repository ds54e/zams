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
