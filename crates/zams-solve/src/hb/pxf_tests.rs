use super::*;
use crate::{
    osdi_dir, AnalyticWaveform, CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp,
    Source, XfSource,
};

const F0: f64 = 1.;
const K: i32 = 2;
const SCALE: f64 = 0.1;

// A unilateral charge stamp Q_out = SCALE (p + p²)(u + 0.4 v_out).
// The self coupling makes conversion sensitive to truncation at either edge.
struct Mixer([Node; 3]);

impl DeviceEval for Mixer {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, point: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let p = point.x[0];
        let v = point.x[1] + 0.4 * point.x[2];
        let cap = SCALE * (p + p * p);
        s.q[2] = cap * v;
        s.jq[6] = SCALE * (1. + 2. * p) * v;
        s.jq[7] = cap;
        s.jq[8] = 0.4 * cap;
        EvalFlags::default()
    }
}

struct Fixture {
    circuit: Circuit,
    input: Node,
    out: Node,
    branch: Node,
}

fn mixer() -> Result<Fixture> {
    let mut b = CircuitBuilder::new();
    let [pump, stim, input, out] = ["p", "stim", "in", "out"].map(|n| b.node(n));
    // sin(ωt + 120°) = cos(ωt + 30°).
    let tone = AnalyticWaveform::parse("sin", &[0., 1., F0, 0., 0., 120.], 1e-3, 1.)?;
    b.voltage(pump, GROUND, Source::Analytic(tone));
    let branch = b.named_voltage("vdrive", stim, GROUND, Source::Dc(0.), Z::new(2., -3.))?;
    b.named_current("iprobe", out, input, Source::Dc(0.), Z::new(-0.2, 5.))?;
    b.rf_port(out, input, 7., 0.)?;
    b.resistor(stim, input, 0.8);
    b.resistor(out, GROUND, 1.3);
    // Keep the total incremental capacitance positive when p+p² < 0.
    // This DC diagonal does not affect the off-diagonal Fourier oracle.
    b.capacitor(out, GROUND, SCALE);
    b.device(Box::new(Mixer([pump, input, out])));
    Ok(Fixture {
        circuit: b.build()?,
        input,
        out,
        branch,
    })
}

#[test]
fn adjoint_charge_uses_signed_primal_row_frequency() -> Result<()> {
    let Fixture {
        circuit,
        input,
        out,
        ..
    } = mixer()?;
    let orbit = circuit.harmonic_balance(F0, K as usize)?;
    let fout = 0.25;
    let system = circuit.hb_conversion(&orbit, fout)?;
    let index = |h, node: Node| (h + K) as usize * system.dim + node.0;
    let v = Z::new(-0.4, 0.9);
    for h in -K..=K {
        let mut x = vec![Z::default(); system.bands.len() * system.dim];
        x[index(h, out)] = v;
        let actual = system.mixing_product(&x, Operator::Adjoint);
        let omega_h = TAU * (fout + f64::from(h) * F0);
        for l in -K..=K {
            let d = h - l;
            let amplitude = match d.abs() {
                1 => 0.5,
                2 => 0.25,
                _ => 0.,
            };
            // Only the off-diagonal product is under test. Independent Fourier
            // coefficients of p+p² give C_d = a exp(j d 30°).
            let (s, c) = (f64::from(d) * TAU / 12.).sin_cos();
            let cd = Z::new(c, s) * (amplitude * SCALE);
            let expected = Z::new(0., -omega_h) * cd.conj() * v;
            assert!(
                (actual[index(l, input)] - expected).abs() < 1e-13,
                "h={h}, l={l}"
            );
        }
    }
    Ok(())
}

#[test]
fn all_source_gains_match_forward_blocks_of_the_same_conversion() -> Result<()> {
    let Fixture {
        circuit,
        input,
        out,
        branch,
    } = mixer()?;
    let orbit = circuit.harmonic_balance(F0, K as usize)?;
    let (sources, drives) = circuit.xf_drives();
    assert_eq!(
        sources,
        [
            XfSource::Current("iprobe".into()),
            XfSource::Voltage("vdrive".into()),
            XfSource::RfPort(0)
        ]
    );
    let columns: [&[(Node, f64)]; 3] = [
        &[(input, 1.), (out, -1.)],
        &[(branch, 1.)],
        &[(out, 1. / 7.), (input, -1. / 7.)],
    ];
    let phase = Z::new(0.8, -0.6);
    let mut worst = 0_f64;
    for fout in [0.25, -1.25] {
        let system = circuit.hb_conversion(&orbit, fout)?;
        let n = system.dim;
        let mut c = vec![Z::default(); n];
        c[out.0] = Z::new(0.6, 0.8);
        c[input.0] = Z::new(-0.2, 0.3);
        let weighted = system.pxf(&c, &drives)?;
        let public = circuit.hb_pxf(&orbit, fout, (out, input))?;
        assert_eq!(public.sources, sources);
        assert_eq!(public.points.len(), (2 * K + 1) as usize);
        let peaks = |rows: &[crate::XfPoint]| {
            (0..columns.len())
                .map(|j| rows.iter().map(|r| r.gains[j].abs()).fold(0., f64::max))
                .collect::<Vec<_>>()
        };
        let output_peak = peaks(&public.points);
        let weighted_peak = peaks(&weighted);
        for (block, (row, weighted)) in public.points.iter().zip(weighted).enumerate() {
            let l = block as i32 - K;
            assert_eq!(row.frequency_hz, fout + f64::from(l) * F0);
            for (j, column) in columns.iter().copied().enumerate() {
                let mut b = vec![Z::default(); system.bands.len() * n];
                for &(node, scale) in column {
                    b[block * n + circuit.residual_row(node).0] += phase * scale;
                }
                let x = system.solve(b, Operator::Forward)?;
                let x0 = &x[K as usize * n..(K as usize + 1) * n];
                for (gain, peak, expected) in [
                    (row.gains[j], output_peak[j], x0[out.0] - x0[input.0]),
                    (
                        weighted.gains[j],
                        weighted_peak[j],
                        c[out.0].conj() * x0[out.0] + c[input.0].conj() * x0[input.0],
                    ),
                ] {
                    let expected = expected / phase;
                    let err = (gain - expected).abs();
                    worst = worst.max(err);
                    assert!(
                        err <= 1e-9 * peak,
                        "l={l}, source={j}, {gain:?} vs {expected:?}"
                    );
                }
            }
        }
    }
    eprintln!("all-source same-window forward check: max |ΔH| {worst:e}");
    Ok(())
}

#[test]
fn psp103_forward_columns() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("PSP103 forward comparison skipped because the model bundle is unavailable");
        return Ok(());
    }
    let mut deck = crate::parse_spice_str(
        include_str!("../../tests/support/hb-pxf/psp103.sp"),
        Some(&root),
    )?;
    deck.libraries.push(root.join("osdi/psp103.osdi"));
    let circuit = unsafe { deck.build_circuit()? };
    let out = circuit.node("out").unwrap();
    let k = 31;
    let orbit = circuit.harmonic_balance(16e6, k)?;
    let system = circuit.hb_conversion(&orbit, 20e6)?;
    let (sources, drives) = circuit.xf_drives();
    let table = system.pxf(&circuit.output_selector((out, GROUND))?, &drives)?;
    let mut worst = 0.0_f64;
    for (j, source) in sources.iter().enumerate() {
        let XfSource::Voltage(name) = source else {
            panic!("unexpected source {source:?}")
        };
        let drive = circuit.ac_rhs(Some(name))?;
        for (i, row) in table.iter().enumerate() {
            let mut rhs = vec![Z::default(); system.bands.len() * system.dim];
            rhs[i * system.dim..(i + 1) * system.dim].copy_from_slice(&drive);
            let x = system.solve(rhs, Operator::Forward)?;
            let expected = x[k * system.dim + out.0];
            let err = (row.gains[j] - expected).abs();
            worst = worst.max(err);
            assert!(
                err <= 1e-11 + 1e-8 * expected.abs(),
                "{source:?}, l={}, err={err:e}, H={expected:?}",
                i as i32 - k as i32
            );
        }
    }
    eprintln!("PSP103 all-source same-window forward check: max |ΔH| {worst:e}");
    Ok(())
}

#[test]
fn pac_and_pxf_four_way_zero_ulp() -> Result<()> {
    use super::parity::{bits, four_way, reference};
    four_way(|workers, baseline| {
        let Fixture {
            circuit,
            input,
            out,
            branch,
        } = mixer()?;
        circuit.set_osdi_workers(workers);
        let orbit = circuit.harmonic_balance(F0, 10)?;
        let mut rhs = vec![Z::new(-0., 0.); orbit.harmonics[0].len()];
        rhs[branch.0] = Z::new(-0.25, 0.75);
        rhs[input.0] = Z::new(0.1, -0.6);
        let probe = (out, input);
        let mut words = vec![];
        for hz in [0.25, -1.25] {
            let (response, points) = if baseline {
                let system = reference(&circuit, &orbit, hz)?;
                let (_, drives) = circuit.xf_drives();
                (
                    system.pac(&circuit, &rhs)?,
                    system.pxf(&circuit.output_selector(probe)?, &drives)?,
                )
            } else {
                (
                    circuit.hb_pac(&orbit, hz, &rhs)?,
                    circuit.hb_pxf(&orbit, hz, probe)?.points,
                )
            };
            assert_eq!(response.len(), 21);
            assert_eq!(points.len(), 21);
            words.extend(response.into_iter().flatten().flat_map(bits));
            for point in points {
                words.push(point.frequency_hz.to_bits());
                assert_eq!(point.gains.len(), 3);
                words.extend(point.gains.into_iter().flat_map(bits));
            }
        }
        Ok(words)
    })
}

#[test]
fn conversion_rejects_rounded_duplicate_bands_and_preserves_signed_symmetry() -> Result<()> {
    let Fixture {
        circuit,
        out,
        branch,
        ..
    } = mixer()?;
    let orbit = circuit.harmonic_balance(F0, K as usize)?;
    let mut rhs = vec![Z::default(); circuit.initial().len()];
    rhs[branch.0] = Z::new(1., 0.);
    let output = (out, GROUND);
    for hz in [2_f64.powi(60), -2_f64.powi(60)] {
        assert!(circuit.hb_pac(&orbit, hz, &rhs).is_err());
        assert!(circuit.hb_pxf(&orbit, hz, output).is_err());
    }
    let hz = 1e-12 * F0;
    let pos = circuit.hb_pac(&orbit, hz, &rhs)?;
    let neg = circuit.hb_pac(&orbit, -hz, &rhs)?;
    for (a, b) in pos.iter().zip(neg.iter().rev()) {
        assert!((a[out.0] - b[out.0].conj()).abs() < 1e-12);
    }
    let pos = circuit.hb_pxf(&orbit, hz, output)?;
    let neg = circuit.hb_pxf(&orbit, -hz, output)?;
    for (a, b) in pos.points.iter().zip(neg.points.iter().rev()) {
        assert_eq!(a.frequency_hz, -b.frequency_hz);
        for (&u, &v) in a.gains.iter().zip(&b.gains) {
            assert!((u - v.conj()).abs() < 1e-12);
        }
    }
    Ok(())
}
