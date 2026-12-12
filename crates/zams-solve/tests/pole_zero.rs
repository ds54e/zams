use zams_solve::{
    parse_netlist, Circuit, CircuitBuilder, Complex64 as Z, Node, PoleZero, Result, Source,
    XfSource, GROUND,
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

fn checked(circuit: &Circuit, input: XfSource, output: (Node, Node)) -> Result<PoleZero> {
    let serial = circuit.pole_zero_with_workers(Some(input.clone()), output, 1)?;
    let parallel = circuit.pole_zero_with_workers(Some(input.clone()), output, 20)?;
    assert_eq!(serial.poles.len(), parallel.poles.len());
    assert_eq!(bits(&serial), bits(&parallel));
    assert!(parallel.max_relative_error.unwrap() <= 1e-6);
    let poles_only = circuit.pole_zero(None, output)?;
    assert_eq!(poles_only.poles, parallel.poles);
    assert!(poles_only.zeros.is_empty() && poles_only.gain.is_none());
    assert!(poles_only.max_relative_error.is_none());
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
