use super::*;
use crate::{api::AmsError, parse_netlist};

#[test]
fn wide_log_grids_cross_overflowing_frequency_ratios() -> Result<()> {
    let sweep = AcSweep {
        scale: AcScale::Dec,
        points: 1,
        start: 1e-300,
        stop: 1e300,
    };
    let dec = sweep.frequencies()?;
    assert_eq!(dec.len(), 601);
    assert_eq!((dec[0], dec[600]), (sweep.start, sweep.stop));
    for k in [300, 309, 500] {
        let expected = 10_f64.powi(k as i32 - 300);
        assert!((dec[k] / expected - 1.).abs() < 3e-13);
    }
    let oct = AcSweep {
        scale: AcScale::Oct,
        points: 1,
        start: f64::MIN_POSITIVE,
        stop: 2_f64.powi(1023),
    }
    .frequencies()?;
    assert_eq!(oct.len(), 2046);
    assert!(oct.windows(2).all(|w| w[1] == 2. * w[0]));
    Ok(())
}

#[test]
fn ac_list_and_rf_ports_preserve_descending_repeated_samples() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let hz = [1e6, 1e3, 1e3, 1.];
    let c = parse_netlist("Vin in 0 AC 1\nR1 in out 1k\nC1 out 0 1u")?;
    let out = c.node("out").unwrap();
    let values = c.map_ac_frequencies_ref(&hz, None, 2, &Backend::Auto, |p| p.x[out.0])?;
    for (v, f) in values.iter().zip(hz) {
        let expected =
            Complex64::new(1., 0.) / Complex64::new(1., std::f64::consts::TAU * f * 1e-3);
        assert!((*v - expected).abs() < 1e-13);
    }
    for short in [true, false] {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.rf_port(a, GROUND, 50., 0.)?;
        if short {
            b.voltage(a, GROUND, Source::Dc(0.));
        }
        let ports = b.build()?.port_sweep(&hz, &Backend::Sparse)?;
        assert_eq!(ports.len(), hz.len());
        for (p, f) in ports.iter().zip(hz) {
            assert_eq!(p.frequency_hz, f);
            let reflection = if short { -1. } else { 1. };
            assert!((p.s[0][0] - Complex64::new(reflection, 0.)).abs() < 1e-14);
            assert_eq!(p.y.is_none(), short);
            assert_eq!(p.z.is_some(), short);
            assert_eq!(p.c_b[0][0], Complex64::default());
        }
    }
    Ok(())
}

#[test]
fn audit_tf_open_probe_in_driven_ladder() -> Result<()> {
    // The VCCS injects 2 A per volt, but presents no shunt admittance.
    let c = parse_netlist("Vin in 0 1\nVm a 0 0\nR1 a b 1k\nR2 b c 100\nG1 0 c in 0 2")?;
    let probe = SensOutput::Current("vm".into());
    let tf = c.dc_transfer_function(&probe, "vin", &Backend::Sparse)?;
    assert!((tf.gain - 2.).abs() < 1e-12, "{tf:?}");
    assert_eq!(tf.r_out, f64::INFINITY, "{tf:?}");
    Ok(())
}

fn command(text: &str) -> SpiceLine {
    SpiceLine {
        text: text.into(),
        source: None,
    }
}

#[test]
fn deferred_list_uses_the_active_mixed_deck_temperature() -> Result<()> {
    use std::path::Path;
    let template = crate::SpiceTemplate::spectre(
        "simulator lang=spectre
vin (a 0) vsource dc=0
simulator lang=spice
.temp -0 27 77",
        Path::new("corner.scs"),
        Path::new("."),
        &mut Default::default(),
    )?
    .unwrap();
    let card = command(".dc vin LIST {0.4+temper*1m} 0.5");
    for (i, temp) in [-0.0_f64, 27., 77.].into_iter().enumerate() {
        let mut deck = template.point(i)?;
        let mut direct = deck.clone();
        direct.bind_dc_sweep(&command(".dc vin LIST {temper}"))?;
        assert_eq!(direct.dc.unwrap().start.to_bits(), temp.to_bits());
        deck.bind_dc_sweep(&card)?;
        assert_eq!(
            deck.dc.unwrap().start.to_bits(),
            (0.4 + temp * 1e-3).to_bits()
        );
    }
    Ok(())
}

#[test]
fn deferred_dc_cannot_replace_a_measurement_grid() -> Result<()> {
    for first in ["dc V1 0 1 0.5", ".dc V1 LIST 0 1 0"] {
        let mut deck = SpiceDeck::default();
        deck.bind_dc_sweep(&command(first))?;
        for second in ["dc V2 0 1 0.5", ".dc V2 list 0 1 0"] {
            let err = deck.bind_dc_sweep(&command(second)).unwrap_err();
            assert!(err.to_string().contains("only one DC sweep"), "{err}");
        }
        assert_eq!(
            deck.dc
                .map(|s| s.source)
                .or_else(|| deck.dc_list.map(|s| s.0))
                .unwrap(),
            "v1"
        );
    }
    Ok(())
}

#[test]
fn deferred_comma_list_runs_all_loaded_divider_biases() -> Result<()> {
    let c = parse_netlist("Vin in 0 2\nR1 in out 1k\nR2 out 0 1k\nIload out 0 0.5m")?;
    let out = c.node("out").unwrap();
    let run = |card, workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let mut deck = SpiceDeck::default();
        deck.bind_dc_sweep(&command(card))?;
        let (name, values) = deck.dc_list.unwrap();
        let points = c.dc_sweep_values(&name, &values, &Backend::Auto)?;
        assert_eq!(points.len(), 3);
        for (point, v) in points.iter().zip([1., 0.5, 1.5]) {
            assert!((point.x[out.0] - v).abs() < 1e-14);
        }
        assert_eq!(points[0].value.to_bits(), (-0.0_f64).to_bits());
        Ok(points
            .into_iter()
            .flat_map(|p| std::iter::once(p.value).chain(p.x))
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    let reference = run(".dc Iload list -0 1m -1m", 1)?;
    for workers in [1, 20] {
        assert_eq!(run(".dc Iload LIST, -0, 1m, -1m", workers)?, reference);
    }
    Ok(())
}

fn voltage_transfer(c: &Circuit, output: &str, input: &str) -> Result<TransferFunction> {
    let probe = SensOutput::Voltage(output.into(), "0".into());
    c.dc_transfer_function(&probe, input, &Backend::Sparse)
}

#[test]
fn tf_loaded_inverting_amplifier() -> Result<()> {
    let c = parse_netlist(
        "Vin in 0 0.25\nRin in 0 10k\nEamp amp 0 in 0 -10\nRs amp out 1k\nRl out 0 4k",
    )?;
    let tf = voltage_transfer(&c, "out", "VIN")?;
    for (actual, expected) in [(tf.gain, -8.), (tf.r_in, 10000.), (tf.r_out, 800.)] {
        assert!((actual - expected).abs() < 1e-10, "{actual} vs {expected}");
    }
    Ok(())
}

#[test]
fn tf_missing_ports_identify_the_unknown_name() -> Result<()> {
    let c = parse_netlist("Vin in 0 1\nRin in 0 1k")?;
    for (output, input, detail) in [
        ("absent", "Vin", "unknown output node absent"),
        ("in", "Vlost", "unknown independent source 'Vlost'"),
    ] {
        let err = voltage_transfer(&c, output, input).unwrap_err();
        assert!(
            matches!(err, AmsError::ProtocolViolation(ref msg) if msg.contains(detail)),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn tf_floating_output_has_no_dc_reference() -> Result<()> {
    let c = parse_netlist("Vin in 0 1\nC1 in out 1u")?;
    let err = voltage_transfer(&c, "out", "Vin").unwrap_err();
    assert!(
        matches!(err, AmsError::ProtocolViolation(ref msg)
        if msg.contains("singular") && msg.contains("out")),
        "{err}"
    );
    Ok(())
}

#[test]
fn tf_singular_bias_is_an_error_even_for_an_isolated_load() -> Result<()> {
    let c = parse_netlist("Vin in 0 1\nVdup in 0 1\nRload out 0 1k")?;
    let err = voltage_transfer(&c, "out", "Vin").unwrap_err();
    assert!(
        matches!(err, AmsError::ProtocolViolation(ref msg)
        if msg.contains("singular")),
        "{err}"
    );
    Ok(())
}

#[test]
fn tf_capacitor_blocks_dc_gain_but_preserves_port_resistances() -> Result<()> {
    let c = parse_netlist("Vin in 0 1\nRin in 0 1k\nC1 in out 1u\nRout out 0 2k")?;
    let tf = voltage_transfer(&c, "out", "Vin")?;
    assert_eq!(tf.gain, 0.);
    assert!((tf.r_in - 1000.).abs() < 1e-10);
    assert!((tf.r_out - 2000.).abs() < 1e-10);
    Ok(())
}

#[test]
fn tf_open_ladder_draws_exactly_zero_current() -> Result<()> {
    let c =
        parse_netlist("Vin in 0 1\nR1 in mid 1k\nC1 mid 0 1p\nR2 mid out 100\nC2 out 0 1p")?;
    let voltage = voltage_transfer(&c, "out", "Vin")?;
    assert_eq!(voltage.gain, 1.);
    assert_eq!(voltage.r_in, f64::INFINITY);
    assert!((voltage.r_out - 1100.).abs() < 1e-10);
    let drop = SensOutput::Voltage("in".into(), "out".into());
    assert_eq!(
        c.dc_transfer_function(&drop, "Vin", &Backend::Sparse)?.gain,
        0.
    );

    let probe = SensOutput::Current("Vin".into());
    let tf = c.dc_transfer_function(&probe, "Vin", &Backend::Sparse)?;
    assert_eq!(tf.gain, 0.);
    assert_eq!(tf.r_in, f64::INFINITY);
    assert_eq!(tf.r_out, f64::INFINITY);
    Ok(())
}

#[test]
fn tf_open_probe_carries_the_injected_current() -> Result<()> {
    let c = parse_netlist("Vm 0 in 0\nR1 in mid 1k\nR2 mid out 100\nIin 0 out 0")?;
    let probe = SensOutput::Current("Vm".into());
    let tf = c.dc_transfer_function(&probe, "Iin", &Backend::Sparse)?;
    assert_eq!(tf.gain, -1.);
    assert!((tf.r_in - 1100.).abs() < 1e-10);
    assert_eq!(tf.r_out, f64::INFINITY);
    Ok(())
}

#[test]
fn tf_distinguishes_a_weak_load_from_resistance_overflow() -> Result<()> {
    let c = parse_netlist("Vin in 0 1\nRload in 0 1e18")?;
    let probe = SensOutput::Current("Vin".into());
    let tf = c.dc_transfer_function(&probe, "Vin", &Backend::Sparse)?;
    assert!((tf.gain + 1e-18).abs() < 1e-30);
    assert!((tf.r_in - 1e18).abs() < 256.);
    assert!((tf.r_out - 1e18).abs() < 256.);

    // This finite shunt conductance has no representable reciprocal.
    let c = parse_netlist("Vin in 0 0\nGload in 0 in 0 1e-310")?;
    let err = voltage_transfer(&c, "in", "Vin").unwrap_err();
    assert!(
        matches!(err, AmsError::ProtocolViolation(ref msg)
        if msg.contains("resistance overflow")),
        "{err}"
    );
    Ok(())
}

#[test]
fn secants_require_bounded_steps_in_the_same_direction() {
    for sign in [1., -1.] {
        assert_eq!(secant_ratio(0., sign, 1.5 * sign), Some(0.5));
        assert_eq!(secant_ratio(0., sign, 3. * sign), Some(2.));
        assert_eq!(secant_ratio(0., sign, 3.01 * sign), None);
        assert_eq!(secant_ratio(0., sign, 0.), None);
        assert_eq!(secant_ratio(0., sign, sign), None);
        assert_eq!(secant_ratio(sign, sign, 0.), None);
    }
    assert_eq!(secant_ratio(-1e308, 1e308, 1.1e308), None);
    assert_eq!(secant_ratio(0., f64::MIN_POSITIVE, f64::MAX), None);
}

#[test]
fn smooth_secants_follow_unequal_intervals_and_discard_stale_curvature() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.diode(p, GROUND, 1e-15, 0.025);
    let c = b.build()?;
    let mut predictor = DcPredictor::default();
    let mut predict = |points: [(f64, f64); 3], next| {
        let history = points
            .iter()
            .rev()
            .map(|(v, x)| (*v, std::slice::from_ref(x)));
        predictor.predict(&c, next, history).map(|x| x[0])
    };
    // x = v^2. Both directions have unequal steps.
    assert_eq!(predict([(4., 16.), (5., 25.), (7., 49.)], 7.5), Some(56.25));
    assert_eq!(predict([(8., 64.), (7., 49.), (5., 25.)], 4.), Some(16.));
    // The previous interval repeated, reversed, or was too small.
    // A sharp change in the response also keeps the two-point seed.
    for older in [(5., 25.), (6., 36.), (4.5, 20.25), (4., 26.), (4., 24.)] {
        assert_eq!(predict([older, (5., 25.), (7., 49.)], 8.), Some(61.));
    }
    // A longer next step can amplify even a moderate change of slope.
    assert_eq!(predict([(4., 17.5), (5., 25.), (7., 49.)], 11.), Some(97.));
    let points = [(4., 16.), (5., 25.), (7., 49.)];
    for next in [7., 6., 12.] {
        assert_eq!(predict(points, next), None);
    }
    assert_eq!(predict([(0., 1.), (1., 1.), (2., 1.)], 3.), None);
    assert_eq!(predict([(0., 0.), (1., 0.), (2., f64::MAX)], 3.), None);
    Ok(())
}

#[test]
fn diode_sweep_preserves_quadratic_curve_bits() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let q = b.node("q");
    b.diode(p, GROUND, 1e-15, 0.025);
    b.resistor(q, p, 100.);
    b.named_current("bias", GROUND, q, Source::Dc(0.), Default::default())?;
    let c = b.build()?;
    assert!(c.can_predict_dc());
    // Round-tripping samples from before scratch reuse. The smooth stretch
    // admits quadratic seeds, then a repeat and reversal discard them.
    let values = [1e-3, 1.02e-3, 1.04e-3, 1.06e-3, 1.08e-3, 1.08e-3, 1.01e-3];
    let expected = [
        [0.6907755278982387, 0.7907755278982386],
        [0.6912705935806427, 0.7932705935806427],
        [0.6917560457270698, 0.7957560457270698],
        [0.6922322506013368, 0.7982322506013367],
        [0.6926995539266401, 0.80069955392664],
        [0.6926995539266401, 0.80069955392664],
        [0.6910242861695677, 0.7920242861695677],
    ];
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let points = c.dc_sweep_values("bias", &values, &Backend::Auto)?;
        assert_eq!(points.len(), values.len());
        for ((point, value), voltages) in points.iter().zip(values).zip(expected) {
            assert_eq!(point.value.to_bits(), value.to_bits());
            let actual = [point.x[p.0], point.x[q.0]];
            assert_eq!(
                actual.map(f64::to_bits),
                voltages.map(f64::to_bits),
                "I={value}"
            );
        }
    }
    Ok(())
}

fn axis(source: &str, start: f64, stop: f64, step: f64) -> DcSweep {
    DcSweep {
        source: source.into(),
        start,
        stop,
        step,
    }
}

// Round-tripping output voltages from the original nested sweep. Check
// every MNA unknown and both axes, including the first point of each row.
fn check_surface<const N: usize>(
    c: &Circuit,
    inner: DcSweep,
    outer: DcSweep,
    outputs: [[f64; 4]; 4],
    solution: impl Fn(f64, f64) -> [f64; N],
) -> Result<()> {
    use crate::circuit::workspace_tests::ALLOCATIONS;

    let columns = inner.values()?;
    let rows = outer.values()?;
    assert_eq!((columns.len(), rows.len()), (4, 4));
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let points = c.dc_sweep_nested(&inner, &outer, &Backend::Auto)?;
        assert_eq!(points.len(), columns.len() * rows.len());
        for (i, point) in points.iter().enumerate() {
            let (row, col) = (i / columns.len(), i % columns.len());
            let x = columns[col];
            let y = rows[row];
            assert_eq!(point.inner.to_bits(), x.to_bits());
            assert_eq!(point.outer.to_bits(), y.to_bits());
            let expected = solution(outputs[row][col], x);
            assert_eq!(point.x.len(), N);
            for (j, (&actual, expected)) in point.x.iter().zip(expected).enumerate() {
                assert_eq!(
                    actual.to_bits(),
                    expected.to_bits(),
                    "workers={workers}, inner={x}, outer={y}, unknown={j}"
                );
            }
        }
    }

    // Extend every row after warming Newton. Each extra point owns one
    // solution vector, even when the bias needs multiple block solves.
    c.set_osdi_workers(1);
    let count = |axis: &DcSweep| -> Result<usize> {
        ALLOCATIONS.set(Some(0));
        let result = c.dc_sweep_nested(axis, &outer, &Backend::Auto);
        let allocations = ALLOCATIONS.take().unwrap();
        assert_eq!(result?.len(), axis.values()?.len() * rows.len());
        Ok(allocations)
    };
    let longer = DcSweep {
        stop: inner.step.mul_add(7., inner.start),
        ..inner.clone()
    };
    assert_eq!(count(&longer)?, count(&inner)? + 4 * rows.len());
    Ok(())
}

#[test]
fn nested_warm_sweep_restores_the_first_columns_switch_state() -> Result<()> {
    let run = |workers| -> Result<_> {
        let c = parse_netlist(
            "Vrow row 0 0
Vcol ctl row 0
I1 0 out 1m
S1 out 0 ctl 0 2 20 0.5 0.25
D1 out 0 1p 25m",
        )?;
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap().0;
        // Each row ends with the switch off. At 0.5 V the first column
        // must inherit the on state from 1 V, even inside the deadband.
        let columns = axis("vcol", -0., -32., -32.);
        let rows = axis("vrow", 1., -0., -0.5);
        let points = c.dc_sweep_nested(&columns, &rows, &Backend::Sparse)?;
        assert_eq!(points.len(), 6);
        // The last row stays off, so no switch re-solve masks the
        // subdivision of the 32 V jump beyond the warm Newton limit.
        let stats = c.dc_stats();
        assert_eq!(stats.stage, 2);
        assert_eq!(stats.steps.sources, 4);
        assert!(stats.portfolio_index.is_none());
        let mut bits = Vec::new();
        for (i, point) in points.iter().enumerate() {
            let inner = [-0.0_f64, -32.][i % 2];
            let outer = [1.0_f64, 0.5, -0.][i / 2];
            assert_eq!(point.inner.to_bits(), inner.to_bits());
            assert_eq!(point.outer.to_bits(), outer.to_bits());
            let expected = if i == 0 || i == 2 { 0.002 } else { 0.020 };
            assert!((point.x[out] - expected).abs() < 1e-9, "point {i}");
            bits.extend(point.x.iter().map(|v| v.to_bits()));
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn nested_warm_sweep_subdivides_only_the_moving_scaled_source() -> Result<()> {
    use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};
    let mut b = CircuitBuilder::new();
    let p = b.node("out");
    b.device(Box::new(TabulatedPassive::resistor(
        [p, GROUND],
        300.,
        &[0.5, 0.75],
        &[300.],
        &[1., 0.25],
    )?));
    b.named_current_scaled("drive", GROUND, p, Source::Dc(0.), Default::default(), 2.)?;
    b.named_current("offset", GROUND, p, Source::Dc(0.), Default::default())?;
    let c = b.build()?;
    // Net current goes from -1 to +1 A. Only the scaled quarter
    // steps hit the knee at 0.5 V before Newton starts cycling.
    let drive = axis("drive", -1., -0., 1.);
    let offset = axis("offset", 1., 1., 1.);
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        for (inner, outer, moving_inner) in [(&drive, &offset, true), (&offset, &drive, false)]
        {
            let points = c.dc_sweep_nested(inner, outer, &Backend::Sparse)?;
            assert_eq!(points.len(), 2);
            assert_eq!(c.dc_stats().stage, 2);
            assert_eq!(c.dc_stats().steps.sources, 4);
            for (point, (bias, voltage)) in points.iter().zip([(-1_f64, -1_f64), (-0., 0.625)])
            {
                let (x, y) = if moving_inner { (bias, 1.) } else { (1., bias) };
                assert_eq!(point.inner.to_bits(), x.to_bits());
                assert_eq!(point.outer.to_bits(), y.to_bits());
                assert_eq!(point.x[p.0].to_bits(), voltage.to_bits());
            }
        }
    }
    Ok(())
}

#[test]
fn nested_diode_surface_is_bit_exact() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.diode(p, GROUND, 1e-15, 0.025);
    for source in ["bias", "offset"] {
        b.named_current(source, GROUND, p, Source::Dc(0.), Default::default())?;
    }
    let c = b.build()?;
    assert!(c.can_predict_dc());
    check_surface(
        &c,
        axis("bias", 1e-3, 1.06e-3, 2e-5),
        axis("offset", 3e-5, 0., -1e-5),
        [
            [
                0.6915144979542767,
                0.6919952820024733,
                0.6924669941100825,
                0.692929970304263,
            ],
            [
                0.6912705935806428,
                0.6917560457270698,
                0.6922322506013366,
                0.6926995539266401,
            ],
            [
                0.6910242861695677,
                0.6915144979542766,
                0.6919952820024733,
                0.6924669941100825,
            ],
            [
                0.6907755278982388,
                0.6912705935806427,
                0.6917560457270698,
                0.6922322506013368,
            ],
        ],
        |voltage, _| [voltage],
    )
}

#[test]
fn nested_mos_surface_is_bit_exact() -> Result<()> {
    use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let g = b.node("g");
    b.mos1(Mos1::new(MosType::Nmos, d, g, GROUND, GROUND));
    b.resistor(d, GROUND, 1e3);
    b.named_voltage("vg", g, GROUND, Source::Dc(0.), Default::default())?;
    b.named_current("id", GROUND, d, Source::Dc(0.), Default::default())?;
    let c = b.build()?;
    assert!(!c.can_predict_dc());
    check_surface(
        &c,
        axis("vg", 0.4, 1.3, 0.3),
        axis("id", 0.5e-3, 1.1e-3, 0.2e-3),
        [
            [
                0.49999999949,
                0.46845721376294097,
                0.3649018536201263,
                0.2927868983188217,
            ],
            [
                0.69999999929,
                0.6683322916393931,
                0.5470992772593859,
                0.4262275031038944,
            ],
            [
                0.89999999909,
                0.8682073695158452,
                0.7464918613628854,
                0.5733219905954644,
            ],
            [
                1.0999999988900002,
                1.0680824473922974,
                0.9458886857696581,
                0.7395916122067494,
            ],
        ],
        |drain, gate| [drain, gate, 0.],
    )
}

fn npn_circuit() -> Result<Circuit> {
    parse_netlist("Vbias b 0 0\nVc c 0 1\nQ1 c b 0 qm\n.model qm npn(is=1e-16 bf=100)")
}

#[test]
fn transistor_sweep_matches_fresh_block_solves_bit_for_bit() -> Result<()> {
    let values = [0.48, 0.52, 0.56, 0.60, 0.64, 0.68, 0.72];
    let mut reference = npn_circuit()?;
    assert!(!reference.can_predict_dc());
    reference.set_osdi_workers(1);
    // Each operating_point gets fresh block and residual storage. Carry
    // only the last accepted solution, just as the sweep does for a BJT.
    let mut expected = Vec::new();
    for value in values {
        let guess = expected.last().map(Vec::as_slice);
        expected.push(reference.operating_point(
            guess,
            Some(("Vbias", value)),
            &Backend::Auto,
        )?);
    }
    for workers in [1, 20] {
        let c = npn_circuit()?;
        c.set_osdi_workers(workers);
        let points = c.dc_sweep_values("Vbias", &values, &Backend::Auto)?;
        assert_eq!(points.len(), values.len());
        for ((point, value), x) in points.iter().zip(values).zip(&expected) {
            assert_eq!(point.value.to_bits(), value.to_bits());
            assert_eq!(point.x.len(), x.len());
            for (row, (a, b)) in point.x.iter().zip(x).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "Vbias={value}, row={row}");
            }
        }
    }
    Ok(())
}

#[test]
fn settled_sweep_allocates_only_one_solution_per_extra_point() -> Result<()> {
    use crate::circuit::workspace_tests::ALLOCATIONS;

    let c = npn_circuit()?;
    c.set_osdi_workers(1);
    // Repeated biases still evaluate every block and check convergence,
    // but require no new block factors. Warm the sparse Newton workspace.
    let values = [0.60; 28];
    c.dc_sweep_values("Vbias", &values[..4], &Backend::Sparse)?;
    let count = |values: &[f64]| -> Result<usize> {
        ALLOCATIONS.set(Some(0));
        let result = c.dc_sweep_values("Vbias", values, &Backend::Sparse);
        let allocations = ALLOCATIONS.take().unwrap();
        assert_eq!(result?.len(), values.len());
        Ok(allocations)
    };
    let short = count(&values[..4])?;
    assert_eq!(count(&values)?, short + values.len() - 4);
    Ok(())
}

#[test]
fn adjacent_sparse_biases_share_one_analysis_and_reduce_newton_work() -> Result<()> {
    use crate::linear::SPARSE_ANALYSES;
    use crate::{CircuitBuilder, Source, GROUND};

    let build = || -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("out");
        b.diode(p, GROUND, 1e-15, 0.025);
        b.named_current("code", GROUND, p, Source::Dc(0.), Default::default())?;
        b.resistor(p, GROUND, 1e4);
        let mut previous = p;
        for _ in 1..48 {
            let next = b.private_node();
            b.resistor(previous, next, 10.);
            b.resistor(next, GROUND, 1e6);
            previous = next;
        }
        // A downstream block disables secants and would normally
        // trigger a separate sparse analysis of the ladder per bias.
        let sense = b.node("sense");
        b.vccs(sense, GROUND, previous, GROUND, 1e-4);
        b.resistor(sense, GROUND, 1e4);
        b.build()
    };
    let values: Vec<_> = (0..256).map(|i| 1e-6 * i as f64).collect();
    let mut cold = build()?;
    cold.set_osdi_workers(1);
    let mut cold_iterations = 0;
    for &value in &values {
        cold.operating_point(None, Some(("code", value)), &Backend::Sparse)?;
        cold_iterations += cold.dc_stats().iterations;
    }
    let run = |workers| -> Result<_> {
        let c = build()?;
        assert!(!c.can_predict_dc());
        c.set_osdi_workers(workers);
        let before = SPARSE_ANALYSES.get();
        let points = c.dc_sweep_values("code", &values, &Backend::Sparse)?;
        assert_eq!(points.len(), values.len());
        assert_eq!(SPARSE_ANALYSES.get() - before, 1);
        // At zero bias every block is already balanced. From there
        // each Newton iteration uses one full-system sparse solve.
        let (full, updates) = c.sparse_calls();
        assert_eq!(full, 1);
        assert!(updates >= values.len() as u64);
        assert!(
            full + updates < cold_iterations as u64,
            "{} warm iterations vs {cold_iterations} cold",
            full + updates
        );
        let mut bits = Vec::new();
        let source = c.sweep_source("code")?;
        for (point, &value) in points.iter().zip(&values) {
            assert_eq!(point.value.to_bits(), value.to_bits());
            let terms = DcTerms {
                swept: Some(source.swept(value)?),
                ..DcTerms::CLEAN
            };
            assert!(c.dc_balanced(0., &point.x, terms)?);
            bits.extend(point.x.iter().map(|x| x.to_bits()));
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn hysteretic_jump_restarts_cold_with_the_accepted_switch_state() -> Result<()> {
    let build = || {
        parse_netlist("Vctl ctl 0 0\nI1 0 out 1m\nS1 out 0 ctl 0 2 20 0.5 0.2\nD1 out 0 1p 25m")
    };
    let mut cold = build()?;
    cold.switch_mut(0).on = true;
    let expected = cold.operating_point(None, Some(("vctl", 0.5)), &Backend::Sparse)?;
    let run = |workers| -> Result<_> {
        let c = build()?;
        c.set_osdi_workers(workers);
        // The 15.5 V jump takes fifteen 1 V corrections, one half-volt
        // correction and a final convergence check on the warm path.
        // Resetting the switch in the deadband would change the branch.
        let points = c.dc_sweep_values("vctl", &[16., 0.5], &Backend::Sparse)?;
        assert_eq!(c.dc_stats().iterations, 17);
        assert_eq!(c.dc_stats().stage, 0);
        assert!(points[1]
            .x
            .iter()
            .zip(&expected)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        let cycle = c.dc_sweep_values("vctl", &[16., 0.5, -0., 0., 0.5], &Backend::Sparse)?;
        assert_eq!(cycle[2].value.to_bits(), (-0_f64).to_bits());
        assert_eq!(cycle[3].value.to_bits(), 0_f64.to_bits());
        let out = c.node("out").unwrap().0;
        assert!(cycle[1].x[out] < 0.003 && cycle[4].x[out] > 0.019);
        Ok(cycle
            .into_iter()
            .flat_map(|p| p.x)
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn smooth_diode_sweeps_reduce_newton_work_on_both_axes() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.diode(p, GROUND, 1e-15, 0.025);
        for source in ["bias", "offset"] {
            b.named_current(source, GROUND, p, Source::Dc(0.), Default::default())?;
        }
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let fixed = DcSweep {
            source: "offset".into(),
            start: 0.,
            stop: 0.,
            step: 1.,
        };
        let mut bits = Vec::new();
        for (start, stop, step) in [(1e-3, 1.06e-3, 2e-5), (1.06e-3, 1e-3, -2e-5)] {
            let sweep = DcSweep {
                source: "bias".into(),
                start,
                stop,
                step,
            };
            let values = sweep.values()?;
            // The shorter sweep reaches the same endpoint with only
            // two previous biases available for the final Newton solve.
            c.dc_sweep_values("bias", &values[1..], &Backend::Auto)?;
            let two_point = c.dc_stats().iterations;
            let points = c.dc_sweep(&sweep, &Backend::Auto)?;
            assert!(c.dc_stats().iterations < two_point);
            assert_eq!(points.len(), values.len());
            for (point, value) in points.iter().zip(values) {
                assert_eq!(point.value.to_bits(), value.to_bits());
                let expected = 0.025 * (point.value / 1e-15).ln_1p();
                assert!((point.x[p.0] - expected).abs() < 1e-12);
                bits.push((point.value.to_bits(), point.x[p.0].to_bits()));
            }
            for (inner, outer) in [(&fixed, &sweep), (&sweep, &fixed)] {
                let nested = c.dc_sweep_nested(inner, outer, &Backend::Auto)?;
                assert!(c.dc_stats().iterations < two_point);
                assert_eq!(points.len(), nested.len());
                for (point, sample) in points.iter().zip(nested) {
                    assert_eq!(point.x[p.0].to_bits(), sample.x[p.0].to_bits());
                }
            }
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn speculative_linear_failures_are_retryable() {
    for msg in [
        "singular dense matrix pivot",
        "singular sparse pivot at ordered column 0",
        "singular matrix: excessive row-scaled CSC residual",
        "non-finite linear solution",
        "non-finite CSC residual",
        "non-finite sparse factor entry at ordered column 17",
        "linear solve failed backward error check",
        "linear solve failed backward error check (eta=1e-3, estimated kappa_1=inf)",
        "CSC solve failed backward error check (eta=1e-1, estimated kappa_1=1e18)",
    ] {
        assert!(retryable_prediction_error(msg), "{msg}");
    }
    assert!(!retryable_prediction_error("invalid Schur border"));
    assert!(!retryable_prediction_error("OSDI: EvalFailed"));
}

#[test]
fn tabulated_negative_differential_resistance_disables_secants() -> Result<()> {
    use crate::{CircuitBuilder, TabulatedPassive, GROUND};
    for (resistances, allowed) in [([1., 1.5], true), ([1., 3.], false)] {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.device(Box::new(TabulatedPassive::resistor(
            [p, GROUND],
            300.,
            &[1., 2.],
            &[300.],
            &resistances,
        )?));
        assert_eq!(b.build()?.can_predict_dc(), allowed);
    }
    Ok(())
}

#[test]
fn secant_in_saturation_retries_from_last_bias() -> Result<()> {
    use crate::{
        CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node, Source, GROUND,
    };
    use std::sync::{atomic::Ordering, Arc};
    struct Load([Node; 2], Arc<AtomicBool>);
    impl DeviceEval for Load {
        // This fixture is monotone over the positive sweep range.
        fn allows_dc_prediction(&self) -> bool {
            true
        }
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let v = p.x[0] - p.x[1];
            let (i, g) = if v >= 2. {
                self.1.store(true, Ordering::Relaxed);
                (3., 0.)
            } else {
                (0.5 * v * (v + 1.), v + 0.5)
            };
            s.f.copy_from_slice(&[i, -i]);
            s.jf.copy_from_slice(&[g, -g, -g, g]);
            EvalFlags::default()
        }
    }
    // The first two solutions are 0 and 1 V. Their secant predicts
    // 2 V, where the Jacobian is singular. Starting at 1 V converges.
    let hit = Arc::new(AtomicBool::new(false));
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.device(Box::new(Load([p, GROUND], hit.clone())));
    b.named_current("i", GROUND, p, Source::Dc(0.), Complex64::default())?;
    let sweep = DcSweep {
        source: "i".into(),
        start: 0.,
        stop: 2.,
        step: 1.,
    };
    let c = b.build()?;
    let points = c.dc_sweep(&sweep, &Backend::Auto)?;
    assert!(hit.load(Ordering::Relaxed));
    assert_eq!(c.dc_stats().stage, 0);
    assert!((points[2].x[p.0] - (17_f64.sqrt() - 1.) / 2.).abs() < 1e-12);
    Ok(())
}

#[test]
fn explicit_biases_continue_switch_history_like_a_step_grid() -> Result<()> {
    let text = "simulator lang=spectre
Vctl (ctl 0) vsource dc=0
Vin (in 0) vsource dc=1
R1 (in out) resistor r=1k
simulator lang=spice
S1 out 0 ctl 0 sm
.model sm sw(ron=1k roff=1g vt=0.5 vh=0.2)
simulator lang=spectre
";
    let deck = crate::parse_spice_str(
        &format!(
            "{text}bias sweep dev=Vctl param=dc values=[1 0.75 0.5 0.25 0] {{
point dc
}}"
        ),
        None,
    )?;
    let grid = crate::parse_spice_str(
        &format!("{text}bias dc dev=Vctl start=1 stop=0 step=-0.25"),
        None,
    )?;
    let irregular = crate::parse_spice_str(
        &format!("{text}bias dc dev=Vctl values=[0.5 1 0.5 0.5 0 0.5]"),
        None,
    )?;
    let (source, values) = irregular.dc_list.as_ref().unwrap();
    let run = |workers| -> Result<_> {
        let c = unsafe { deck.build_circuit()? };
        c.set_osdi_workers(workers);
        let node = c.node("out").unwrap().0;
        let stepped = c.dc_sweep(grid.dc.as_ref().unwrap(), &Backend::Auto)?;
        let listed = c.dc_sweep(deck.dc.as_ref().unwrap(), &Backend::Auto)?;
        assert_eq!(listed.len(), 5);
        assert_eq!(listed[2].x[node], 0.5);
        assert!(listed[3].x[node] > 0.99);
        let bits = |points: Vec<DcPoint>| {
            points
                .into_iter()
                .flat_map(|p| p.x)
                .map(f64::to_bits)
                .collect::<Vec<_>>()
        };
        let result = bits(listed);
        assert_eq!(result, bits(stepped));
        let cycle = c.dc_sweep_values(source, values, &Backend::Auto)?;
        assert!(cycle[0].x[node] > 0.99 && cycle[5].x[node] > 0.99);
        assert_eq!(cycle[2].x[node], 0.5);
        assert_eq!(cycle[3].x[node], 0.5);
        Ok(result)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn dc_grid_supports_signed_steps_and_exact_decimal_endpoints() {
    let values = |start, stop, step| axis("v", start, stop, step).values();
    assert_eq!(values(0., 0.3, 0.1).unwrap(), [0., 0.1, 0.2, 0.3]);
    assert_eq!(values(1., 0., -0.3).unwrap().len(), 4);
    for step in [-1., 1.] {
        assert_eq!(values(3., 3., step).unwrap(), [3.]);
    }
    assert_eq!(values(-1e308, 1e308, 1e308).unwrap(), [-1e308, 0., 1e308]);
    assert!(values(1e16, 1e16 + 4., 1.).is_err());
}

fn assert_invalid_dc_grid(c: &Circuit, sweep: DcSweep, reason: &str) {
    let err = sweep.values().unwrap_err();
    let context = format!(
        "source={}, start={:?}, stop={:?}, step={:?}",
        sweep.source, sweep.start, sweep.stop, sweep.step
    );
    assert!(
        matches!(&err, AmsError::ProtocolViolation(msg)
            if msg.contains("invalid DC sweep") && msg.contains(reason) && msg.contains(&context)),
        "{sweep:?}: {err}"
    );
    assert_eq!(c.dc_sweep(&sweep, &Backend::Auto).unwrap_err(), err);
    let valid = axis("v2", 0., 1., 1.);
    for (inner, outer) in [(&sweep, &valid), (&valid, &sweep)] {
        assert_eq!(
            c.dc_sweep_nested(inner, outer, &Backend::Auto).unwrap_err(),
            err
        );
    }
}

#[test]
fn dc_rejects_zero_steps_even_at_equal_bounds() -> Result<()> {
    let c = parse_netlist("V1 x 0 0\nV2 y 0 0")?;
    for step in [0., -0.] {
        for stop in [1., 0., -1.] {
            assert_invalid_dc_grid(&c, axis("V1", 0., stop, step), "step must be nonzero");
        }
    }
    Ok(())
}

#[test]
fn dc_rejects_steps_away_from_stop_in_both_directions() -> Result<()> {
    let c = parse_netlist("V1 x 0 0\nV2 y 0 0")?;
    assert_invalid_dc_grid(&c, axis("V1", 0., 1., -0.1), "step must be positive");
    assert_invalid_dc_grid(&c, axis("V1", 1., 0., 0.1), "step must be negative");
    Ok(())
}

#[test]
fn dc_rejects_nonfinite_start_stop_and_step() -> Result<()> {
    let c = parse_netlist("V1 x 0 0\nV2 y 0 0")?;
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_invalid_dc_grid(&c, axis("V1", bad, 1., 1.), "start must be finite");
        assert_invalid_dc_grid(&c, axis("V1", 0., bad, 1.), "stop must be finite");
        assert_invalid_dc_grid(&c, axis("V1", 0., 0., bad), "step must be finite");
    }
    Ok(())
}

#[test]
fn nested_dc_rejects_duplicate_sources_case_insensitively() -> Result<()> {
    let c = parse_netlist("V1 x 0 0")?;
    let inner = axis("V1", 0., 1., 1.);
    for name in ["V1", "v1"] {
        let outer = axis(name, 1., 0., -1.);
        let err = c
            .dc_sweep_nested(&inner, &outer, &Backend::Auto)
            .unwrap_err();
        assert!(
            matches!(&err, AmsError::ProtocolViolation(msg)
                if msg.contains("duplicate source") && msg.contains("inner=V1")
                    && msg.contains(&format!("outer={name}"))),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn deferred_dc_and_linear_steps_share_zero_but_list_keeps_its_sign() -> Result<()> {
    let mut deck = SpiceDeck::default();
    deck.bind_dc_sweep(&command("dc V1 -0.009 0.009 0.001"))?;
    let values = deck.dc.unwrap().values()?;
    assert_eq!(values.len(), 19);
    assert_eq!(values[9].to_bits(), 0);
    let mut grid = crate::SweepGrid::default();
    grid.take_card(".step", "param p -0.009 0.009 0.001", |s| {
        Ok(s.parse::<f64>().unwrap())
    })?;
    assert_eq!(grid.coordinates(9)?["p"].to_bits(), 0);

    let mut list = SpiceDeck::default();
    list.bind_dc_sweep(&command(".dc V1 LIST -1 -0 1"))?;
    assert_eq!(list.dc_list.unwrap().1[1].to_bits(), (-0_f64).to_bits());
    Ok(())
}

#[test]
fn dc_zero_crossing_is_exact_only_for_aligned_grids() -> Result<()> {
    let c = parse_netlist("V1 x 0 0\nR1 x 0 1k")?;
    let x = c.node("x").unwrap().0;
    for step in [0.001_f64, -0.001] {
        let start = 0.009_f64.copysign(-step);
        let sweep = axis("v1", start, 12. * step, step);
        let grid = sweep.values()?;
        assert_eq!(grid[9].to_bits(), 0);
        for k in [8, 10] {
            assert_eq!(grid[k], step.mul_add(k as f64, start));
        }
        let off = start + step * 1e-10;
        assert_eq!(
            axis("v1", off, -start, step).values()?[9],
            step.mul_add(9., off)
        );
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let points = c.dc_sweep(&sweep, &Backend::Auto)?;
            assert_eq!(points[9].x[x], 0.);
            Ok(points
                .iter()
                .flat_map(|p| p.x.iter().map(|v| v.to_bits()))
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
    }
    assert_eq!(
        axis("v1", -0., 1., 1.).values()?[0].to_bits(),
        (-0_f64).to_bits()
    );
    assert_eq!(
        axis("v1", -1., -0., 1.).values()?[1].to_bits(),
        (-0_f64).to_bits()
    );
    Ok(())
}

#[test]
fn dc_decimal_grids_snap_only_roundoff_at_the_stop() -> Result<()> {
    let sweep = |start, stop, step| DcSweep {
        source: "v1".into(),
        start,
        stop,
        step,
    };
    for (a, b, h) in [
        (1.1, 1.2, 0.05),
        (1.2, 1.1, -0.05),
        (1e12 + 0.1, 1e12 + 0.2, 0.05),
    ] {
        let grid = sweep(a, b, h).values()?;
        assert_eq!(grid, [a, h.mul_add(1., a), b]);
        assert_eq!(sweep(a, a + h * 0.1, h).values()?, [a]);
        assert_eq!(sweep(a, a + h * 0.75, h).values()?, [a]);
    }
    for h in [0.05, -0.05] {
        let start = 1.1;
        let stop = start + 2. * h;
        let before = sweep(start, stop - h * 1e-10, h).values()?;
        assert_eq!(before.len(), 2);
        let after = sweep(start, stop + h * 1e-10, h).values()?;
        assert_eq!(after[2], stop);
    }
    assert_eq!(sweep(1e15, 1e15 + 1.75, 1.).values()?.len(), 2);
    let c = crate::parse_netlist("V1 x 0 0\nV2 y 0 0")?;
    let outer = DcSweep {
        source: "v2".into(),
        ..sweep(1.2, 1.1, -0.05)
    };
    let points = c.dc_sweep_nested(&sweep(1.1, 1.2, 0.05), &outer, &Backend::Auto)?;
    assert_eq!(points.len(), 9);
    assert_eq!((points[8].inner, points[8].outer), (1.2, 1.1));
    Ok(())
}

fn assert_invalid_ac_grid(sweep: AcSweep, reason: &str) {
    let err = sweep.frequencies().unwrap_err();
    assert!(
        matches!(&err, AmsError::ProtocolViolation(msg)
            if msg.contains("invalid AC frequency sweep")
                && msg.contains(sweep.scale.name()) && msg.contains(reason)
                && msg.contains(&format!("points={}", sweep.points))),
        "{sweep:?}: {err}"
    );
}

#[test]
fn ac_requires_points_even_for_equal_bounds() {
    for scale in [AcScale::Lin, AcScale::Dec, AcScale::Oct] {
        for stop in [1., 10.] {
            assert_invalid_ac_grid(
                AcSweep {
                    scale,
                    points: 0,
                    start: 1.,
                    stop,
                },
                "positive point count",
            );
        }
    }
}

#[test]
fn ac_rejects_invalid_bounds_before_single_point_shortcuts() {
    for scale in [AcScale::Lin, AcScale::Dec, AcScale::Oct] {
        for (start, stop, reason) in [
            (-1., 2., "start frequency"),
            (0., 0., "positive"),
            (2., 0., "stop frequency"),
            (2., -1., "stop frequency"),
            (2., 1., "below start"),
            (f64::NAN, 1., "start frequency must be finite"),
            (f64::INFINITY, 1., "start frequency must be finite"),
            (f64::NEG_INFINITY, 1., "start frequency must be finite"),
            (1., f64::NAN, "stop frequency must be finite"),
            (1., f64::INFINITY, "stop frequency must be finite"),
            (1., f64::NEG_INFINITY, "stop frequency must be finite"),
            (f64::INFINITY, f64::INFINITY, "finite"),
        ] {
            let sweep = AcSweep {
                scale,
                points: 1,
                start,
                stop,
            };
            assert_invalid_ac_grid(sweep, reason);
        }
    }
}

#[test]
fn ac_rejects_subnormal_bounds_and_linear_samples_but_accepts_min_normal() -> Result<()> {
    let min = f64::MIN_POSITIVE;
    for scale in [AcScale::Lin, AcScale::Dec, AcScale::Oct] {
        let sweep = |start, stop| AcSweep {
            scale,
            points: 1,
            start,
            stop,
        };
        for tiny in [f64::from_bits(1), min.next_down()] {
            assert_invalid_ac_grid(sweep(tiny, min), "start frequency is subnormal");
            assert_invalid_ac_grid(sweep(tiny, tiny), "subnormal");
            assert_invalid_ac_grid(sweep(min, tiny), "below start");
        }
        assert_eq!(sweep(min, min).frequencies()?, [min]);
    }
    let lin = |points, stop| AcSweep {
        scale: AcScale::Lin,
        points,
        start: 0.,
        stop,
    };
    assert_invalid_ac_grid(lin(1, min.next_down()), "stop frequency is subnormal");
    assert_invalid_ac_grid(lin(3, min), "first positive frequency is subnormal");
    assert_eq!(lin(2, min).frequencies()?, [0., min]);
    assert_eq!(lin(3, min * 2.).frequencies()?, [0., min, min * 2.]);
    Ok(())
}

#[test]
fn ac_grids_preserve_indexed_sample_and_endpoint_bits() -> Result<()> {
    use std::f64::consts::{LN_10, SQRT_2};
    for (scale, points, stop, expected) in [
        (AcScale::Lin, 4, 2., [1., 1. + 1. / 3., 1. + 2. / 3., 2.]),
        (
            AcScale::Dec,
            1,
            1000.,
            [1., LN_10.exp(), (2. * LN_10).exp(), 1000.],
        ),
        (AcScale::Oct, 2, 3., [1., SQRT_2, 2., 2. * SQRT_2]),
    ] {
        let sweep = AcSweep {
            scale,
            points,
            start: 1.,
            stop,
        };
        let actual: Vec<_> = sweep.frequencies()?.into_iter().map(f64::to_bits).collect();
        assert_eq!(actual, expected.map(f64::to_bits), "{scale:?}");
    }
    Ok(())
}

#[test]
fn ac_grids_follow_linear_counts_and_logarithmic_density() {
    let grid = |scale, points, start, stop| {
        AcSweep {
            scale,
            points,
            start,
            stop,
        }
        .frequencies()
    };
    assert_eq!(grid(AcScale::Lin, 3, 0., 4.).unwrap(), [0., 2., 4.]);
    assert_eq!(grid(AcScale::Lin, 1, 2., 4.).unwrap(), [2.]);
    assert_eq!(grid(AcScale::Dec, 5, 3., 3.).unwrap(), [3.]);
    let d = grid(AcScale::Dec, 2, 1., 101.).unwrap();
    assert_eq!(d.len(), 5);
    for (i, f) in d.iter().enumerate() {
        assert!((f / 101f64.powf(i as f64 / 4.) - 1.).abs() < 1e-14);
    }
    let oct = grid(AcScale::Oct, 1, 2., 16.).unwrap();
    assert_eq!(oct, [2., 4., 8., 16.]);
    assert!(grid(AcScale::Oct, 1, 0., 1.).is_err());
    assert!(grid(AcScale::Lin, 0, 0., 1.).is_err());
    assert!(grid(AcScale::Lin, 1, 3., 1.).is_err());
}

#[test]
fn frozen_state_ac_at_the_operating_point_is_bit_exact() -> Result<()> {
    use crate::{CircuitBuilder, Complex64, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let (a, d) = (b.node("a"), b.node("d"));
    b.named_voltage("v1", a, GROUND, Source::Dc(1.), Complex64::default())?;
    b.resistor(a, d, 1e3);
    b.diode(d, GROUND, 1e-14, 0.025);
    b.capacitor(d, GROUND, 1e-9);
    b.named_current("i1", GROUND, d, Source::Dc(0.), Complex64::new(1., 0.))?;
    let mut circuit = b.build()?;
    let sweep = &AcSweep {
        scale: AcScale::Dec,
        points: 3,
        start: 1e3,
        stop: 1e9,
    };
    let reference = circuit.ac_sweep(sweep, &Backend::Auto)?;
    let bias = circuit.operating_point(None, None, &Backend::Auto)?;
    let frozen = circuit.ac_sweep_at_state(sweep, 0., &bias, &Backend::Auto)?;
    assert_eq!(reference.len(), frozen.len());
    for (a, b) in reference.iter().zip(&frozen) {
        assert_eq!(a.frequency_hz.to_bits(), b.frequency_hz.to_bits());
        for (za, zb) in a.x.iter().zip(&b.x) {
            assert_eq!((za.re.to_bits(), za.im.to_bits()), (zb.re.to_bits(), zb.im.to_bits()));
        }
    }
    // A different frozen state linearizes a different small-signal circuit.
    let d = circuit.node("d").unwrap().0;
    let mut shifted = bias.clone();
    shifted[d] += 0.05;
    let moved = circuit.ac_sweep_at_state(sweep, 0., &shifted, &Backend::Auto)?;
    assert!(moved[0].x[d].abs() < 0.5 * reference[0].x[d].abs());
    // The state must match the circuit rows and be finite.
    assert!(circuit
        .ac_sweep_at_state(sweep, 0., &bias[1..], &Backend::Auto)
        .is_err());
    shifted[d] = f64::NAN;
    assert!(circuit
        .ac_sweep_at_state(sweep, 0., &shifted, &Backend::Auto)
        .is_err());
    Ok(())
}

#[test]
fn branch_rows_include_anonymous_kvl_line_and_switch_currents() -> Result<()> {
    use crate::{CircuitBuilder, Source, Switch, Tline, GROUND};
    let mut builder = CircuitBuilder::new();
    let input = builder.node("in");
    let out = builder.node("out");
    let source = builder.voltage(input, GROUND, Source::Dc(1.));
    let [near, far] = builder.tline(Tline {
        p1: input,
        n1: GROUND,
        p2: out,
        n2: GROUND,
        z0: 50.,
        td: 1e-9,
    })?;
    let (_, switch) = builder.branch_switch(Switch {
        p: out,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 1e6,
        threshold: 0.,
        hysteresis: 0.,
        on: true,
    });
    let circuit = builder.build()?;
    assert_eq!(
        circuit.branch_rows().collect::<Vec<_>>(),
        [source, near, far, switch]
    );
    Ok(())
}
