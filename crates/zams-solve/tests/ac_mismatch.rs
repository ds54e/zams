#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[path = "support/geometry_probe.rs"]
mod probe;

use std::f64::consts::{LN_10, TAU};
use zams_solve::{
    adjoint::{ParamScope, ScopedParam},
    linear::Backend,
    parse_netlist, parse_spice_str, AcMismatchParameter, AcMismatchPoint, Circuit, Complex64 as Z,
    Result, XfPath, XfSource, GROUND,
};

fn primitive(name: &str) -> AcMismatchParameter {
    AcMismatchParameter::Primitive(name.into())
}

fn scoped(instance: usize, scope: ParamScope, name: &str) -> AcMismatchParameter {
    ScopedParam {
        instance,
        scope,
        name: name.into(),
        step: 0.001,
    }
    .into()
}

fn close(got: f64, expected: f64) {
    assert!(
        (got - expected).abs() <= 2e-14 * expected.abs().max(1.),
        "{got:e} vs {expected:e}"
    );
}

#[test]
fn rc_pole_with_correlated_resistor_and_phase_draws() -> Result<()> {
    let c = parse_netlist("* lowpass\nVin in 0 DC 0 AC 1\nR1 in out 1024\nC1 out 0 1u")?;
    let hz = 1. / (TAU * 1024. * 1e-6);
    let r = [vec![1., 0.5], vec![0.5, 1.]];
    let table = c.ac_mismatch(
        &[hz, 0., hz],
        (c.node("out").unwrap(), GROUND),
        &["R1", "Vin.acphase"].map(primitive),
        &[[(0, 1024.)], [(1, 1_f64.to_degrees())]],
        Some(&r),
        &Backend::Sparse,
    )?;
    assert_eq!(
        table
            .points
            .iter()
            .map(|p| p.frequency_hz)
            .collect::<Vec<_>>(),
        [hz, 0., hz]
    );
    // Y = 1/(1+jwRC). At the pole, R dY/dR = -1/2 and dY/d(angle_rad) = jY.
    let p = &table.points[0];
    close(p.output.re, 0.5);
    close(p.output.im, -0.5);
    close(p.sensitivities[0].re, -0.5);
    close(p.sensitivities[0].im, 0.);
    close(p.sensitivities[1].re, 0.5);
    close(p.sensitivities[1].im, 0.5);
    close(p.covariance[0][0], 0.25);
    close(p.covariance[1][1], 0.25);
    close(p.covariance[0][1], 0.125);
    assert_eq!(p.covariance[0][1], p.covariance[1][0]);
    close(p.rms, 0.5_f64.sqrt());
    let polar = p.polar.as_ref().unwrap();
    close(polar.magnitude, 0.125_f64.sqrt());
    close(polar.db, 10. / LN_10);
    close(polar.phase_deg, 0.75_f64.sqrt().to_degrees());
    Ok(())
}

#[test]
fn transfer_null_keeps_cartesian_spread_and_exact_shared_draw_cancellation() -> Result<()> {
    let c = parse_netlist("* balanced differential drive\nV1 a 0 AC 1\nV2 b 0 AC 1")?;
    let out = (c.node("a").unwrap(), c.node("b").unwrap());
    let axes = ["V2.ACMAG", "v1.acmag", "v1.acphase"].map(primitive);
    // Both magnitude derivatives are exactly +/-1. The second column leaves a
    // real unit between two large cancelling terms. The third is imaginary.
    let draws = [
        vec![(0, 1.), (1, 1.)],
        vec![(0, 1e20), (1, 1.), (1, 1e20)],
        vec![(2, 2_f64.to_degrees())],
    ];
    let r = [vec![1., 0., 0.], vec![0., 1., -0.5], vec![0., -0.5, 1.]];
    let run = c.ac_mismatch(&[128.], out, &axes, &draws, Some(&r), &Backend::Sparse)?;
    let p = &run.points[0];
    assert_eq!(p.output, Z::default());
    assert!(p.polar.is_none());
    assert_eq!(
        p.sensitivities,
        [Z::default(), Z::new(1., 0.), Z::new(0., 2.)]
    );
    assert_eq!(p.covariance[0], [1., -1.]);
    close(p.covariance[1][1], 4.);
    close(p.rms, 5_f64.sqrt());
    let singular = c.ac_mismatch(
        &[0.],
        out,
        &axes,
        &[[(0, 2.)], [(1, 2.)]],
        Some(&[vec![1.; 2], vec![1.; 2]]),
        &Backend::Sparse,
    )?;
    assert_eq!(singular.points[0].covariance, [[0.; 2]; 2]);
    assert_eq!(singular.points[0].rms, 0.);
    Ok(())
}

#[test]
fn primitive_gradients_match_independently_rebiased_rlc_diode() -> Result<()> {
    let build = |[l, c, v, i, is, vt, cjo, vj, m]: [f64; 9]| {
        parse_netlist(&format!("* diode filter\nV1 in 0 DC {v} AC 0.9 31\nR1 in a 1400\nI1 a 0 DC {i} AC 0.0001 -20\nD1 a 0 dm\n.model dm D(IS={is} N={} CJO={cjo} VJ={vj} M={m})\nC1 a b {c}\nL1 a b {l}\nR2 b 0 700", vt / 0.02585))
    };
    let nominal = [0.012, 3e-7, 0.77, 4e-5, 1e-13, 0.026, 8e-8, 0.8, 0.45];
    let c = build(nominal)?;
    let branch = c.branch("l1").unwrap();
    let axes = [
        "L1", "C1", "v1", "I1.dc", "D1.is", "D1.VT", "d1.cjo", "d1.vj", "d1.m",
    ]
    .map(primitive);
    let grid = [12000.];
    let run = c.ac_mismatch(
        &grid,
        (branch, GROUND),
        &axes,
        &[[(0, 1.)]],
        None,
        &Backend::Sparse,
    )?;
    for (i, (_, nominal_value)) in run.parameters.iter().enumerate() {
        close(*nominal_value, nominal[i]);
        let step = 1e-4 * nominal[i];
        let solve = |delta| -> Result<Z> {
            let mut values = nominal;
            values[i] += delta;
            Ok(build(values)?
                .map_ac_frequencies(&grid, None, 1, &Backend::Sparse, |p| p.x[branch.0])?[0])
        };
        let fd = (solve(step)? - solve(-step)?) * (0.5 / step);
        let got = run.points[0].derivatives[i];
        assert!(
            (got - fd).abs() < 1e-6 * fd.abs(),
            "axis {i}: {got:?} vs {fd:?}"
        );
    }
    Ok(())
}

#[test]
fn tiny_nonzero_transfer_keeps_relative_polar_spread() -> Result<()> {
    let c = parse_netlist("* tiny drive\nV1 out 0 AC 1e-200 31")?;
    let result = c.ac_mismatch(
        &[10.],
        (c.node("out").unwrap(), GROUND),
        &[primitive("v1.acmag")],
        &[[(0, 1e-200)]],
        None,
        &Backend::Sparse,
    )?;
    let p = &result.points[0];
    assert_eq!(p.covariance, [[0.; 2]; 2]); // Squared output units underflow.
    close(p.rms / 1e-200, 1.);
    let polar = p.polar.as_ref().unwrap();
    close(polar.magnitude / 1e-200, 1.);
    close(polar.db, 20. / LN_10);
    close(polar.phase_deg, 0.);
    Ok(())
}

#[test]
fn nonlinear_osdi_shared_draw_matches_rebiased_ac_solves() -> Result<()> {
    let lib = probe::geometry_probe(Some("-DGEOMETRY_BATCH"));
    let build = |delta: f64| -> Result<Circuit> {
        let deck = parse_spice_str(&format!(
            "nonlinear shared draw\npre_osdi {}\n.model geom geometry_probe\nV1 in 0 DC 0.8 AC 1 30\nR1 in d {}\nN1 d 0 geom w={} l=1\n.option reltol=1e-12",
            lib.display(), 1. - delta, 1. + delta), None)?;
        unsafe { deck.build_circuit() }
    };
    let c = build(0.)?;
    let out = c.node("d").unwrap();
    let grid: Vec<_> = (0..43).map(|i| 1.25 * ((i * 3) % 17) as f64).collect();
    let run = |workers| {
        c.set_osdi_workers(workers);
        c.ac_mismatch(
            &grid,
            (out, GROUND),
            &[primitive("R1"), scoped(0, ParamScope::Instance, "w")],
            &[[(0, -1.), (1, 1.)]],
            None,
            &Backend::Sparse,
        )
    };
    let serial = run(1)?;
    for workers in [3, 20] {
        let parallel = run(workers)?;
        assert_eq!(parallel.points.len(), grid.len());
        for (a, b) in serial.points.iter().zip(&parallel.points) {
            assert_eq!(bits(a), bits(b));
        }
    }
    let solve = |d| build(d)?.map_ac_frequencies(&grid, None, 1, &Backend::Sparse, |p| p.x[out.0]);
    let h = 0.0001;
    let (plus, minus) = (solve(h)?, solve(-h)?);
    std::fs::remove_file(lib).unwrap();
    for ((point, hi), lo) in serial.points.iter().zip(plus).zip(minus) {
        let fd = (hi - lo) * (0.5 / h);
        let got = point.sensitivities[0];
        assert!((got - fd).abs() < 1e-6 * fd.abs(), "{got:?} vs {fd:?}");
    }
    Ok(())
}

fn bits(p: &AcMismatchPoint) -> Vec<u64> {
    let polar = p.polar.as_ref().unwrap();
    [
        p.frequency_hz,
        p.rms,
        polar.magnitude,
        polar.db,
        polar.phase_deg,
    ]
    .into_iter()
    .chain(p.covariance.into_iter().flatten())
    .chain(
        std::iter::once(&p.output)
            .chain(&p.derivatives)
            .chain(&p.sensitivities)
            .flat_map(|z| [z.re, z.im]),
    )
    .map(f64::to_bits)
    .collect()
}

#[test]
fn mixed_model_instance_and_primitive_draws_are_bit_exact_at_one_and_twenty_workers() -> Result<()>
{
    let lib = probe::geometry_probe(Some("-DCONVERTED_DEFAULT"));
    let mut deck = format!("scoped cards\npre_osdi {}\n.model geom geometry_probe gain=2\nV1 d 0 DC 1 AC 1\nR1 d 0 2\n", lib.display());
    // Twenty native scatter batches. Only the two named instances vary.
    for i in 0..1280 {
        deck.push_str(&format!("N{i} d 0 geom w=3\n"));
    }
    let c = unsafe { parse_spice_str(&deck, None)?.build_circuit()? };
    std::fs::remove_file(lib).unwrap();
    let worker = c.worker_clone()?;
    let axes = [
        scoped(1111, ParamScope::Model, "gain"),
        primitive("R1"),
        scoped(97, ParamScope::Instance, "width"),
    ];
    let run = |c: &Circuit, workers| {
        c.set_osdi_workers(workers);
        c.ac_mismatch(
            &[0., 1., 3.],
            (c.branch("v1").unwrap(), GROUND),
            &axes,
            &[vec![(0, 0.01), (2, 0.5)], vec![(1, 2.)]],
            None,
            &Backend::Sparse,
        )
    };
    let serial = run(&c, 1)?;
    let parallel = run(&worker, 20)?;
    assert_eq!(serial.parameters, parallel.parameters);
    for (p, q) in serial.points.iter().zip(&parallel.points) {
        assert_eq!(bits(p), bits(q));
        // Each probe stamps (10*gain)^2 + j*w_rad*(1+width).
        assert!((p.derivatives[0] - Z::new(-400., 0.)).abs() < 1e-9);
        close((p.derivatives[1] - Z::new(0.25, 0.)).abs(), 0.);
        assert!((p.derivatives[2] - Z::new(0., -TAU * p.frequency_hz)).abs() < 1e-10);
        assert!((p.sensitivities[0] - Z::new(-4., -0.5 * TAU * p.frequency_hz)).abs() < 1e-10);
    }
    Ok(())
}

#[test]
fn invalid_draws_axes_and_correlations_are_rejected() -> Result<()> {
    let c = parse_netlist("* invalid\nV1 a 0 AC 1\nR1 a 0 1")?;
    let eval = |name, col: Vec<_>, correlation: Option<&[Vec<f64>]>| {
        c.ac_mismatch(
            &[1.],
            (c.node("a").unwrap(), GROUND),
            &[primitive(name)],
            &[col],
            correlation,
            &Backend::Sparse,
        )
    };
    assert!(eval("missing", vec![(0, 0.)], None).is_err());
    assert!(eval("r1", vec![(0, f64::NAN)], None).is_err());
    assert!(eval("r1", vec![(1, 1.)], None).is_err());
    assert!(eval("r1", vec![(0, 1.)], Some(&[vec![0.5]])).is_err());
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi PSP103 and SG13G2 TT model cards"]
fn sg13g2_sensitivity_and_mismatch_worker_scaling() -> Result<()> {
    use std::time::Instant;

    let deck = parse_spice_str(
        "SG13G2 inverter
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
pre_osdi osdi/psp103.osdi
.option temp=27 tnom=27 reltol=1e-9 abstol=1e-15 vntol=1e-12
Mp out in rail rail sg13g2_lv_pmos_psp w=1u l=0.13u
Mn out in 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u
Vrail rail 0 1.2
Vgate in 0 DC 0.65 AC 1 23",
        Some(&osdi_dir::osdi_dir()),
    )?;
    let c = unsafe { deck.build_circuit()? };
    let out = (c.node("out").unwrap(), GROUND);
    // Interleaved frequencies exercise refactors within uneven canonical chunks.
    let grid: Vec<_> = (0..241)
        .map(|i| 1e6 + 4e7 * ((i * 37) % 241) as f64)
        .collect();
    let axes: Vec<_> = [0, 1]
        .into_iter()
        .flat_map(|instance| {
            ["w", "l"].map(|name| {
                ScopedParam {
                    instance,
                    scope: ParamScope::Instance,
                    name: name.into(),
                    step: 1e-10,
                }
                .into()
            })
        })
        .collect();
    let draws = [vec![(0, 1e-9), (2, -1e-9)], vec![(1, 2e-10), (3, 3e-10)]];
    let correlation = [vec![1., 0.3], vec![0.3, 1.]];
    for mismatch in [false, true] {
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let start = Instant::now();
            if mismatch {
                let result = c.ac_mismatch(
                    &grid,
                    out,
                    &axes,
                    &draws,
                    Some(&correlation),
                    &Backend::Sparse,
                )?;
                let elapsed = start.elapsed();
                Ok((
                    elapsed,
                    result.parameters,
                    result.points.iter().map(bits).collect::<Vec<_>>(),
                ))
            } else {
                let result = c.ac_sensitivity(&grid, out, &Backend::Sparse)?;
                let elapsed = start.elapsed();
                let rows = result
                    .points
                    .iter()
                    .map(|p| {
                        std::iter::once(p.frequency_hz.unwrap())
                            .chain(
                                std::iter::once(&p.output)
                                    .chain(&p.derivatives)
                                    .flat_map(|z| [z.re, z.im]),
                            )
                            .map(f64::to_bits)
                            .collect()
                    })
                    .collect();
                Ok((elapsed, result.parameters, rows))
            }
        };
        let nominal_bits = |parameters: Vec<(String, f64)>| {
            parameters
                .into_iter()
                .map(|(name, value)| (name, value.to_bits()))
                .collect::<Vec<_>>()
        };
        let (_, parameters, expected) = run(1)?;
        let parameters = nominal_bits(parameters);
        assert_eq!(parameters.len(), if mismatch { 4 } else { 8 });
        assert_eq!(expected.len(), grid.len());
        for (row, hz) in expected.iter().zip(&grid) {
            assert_eq!(row[0], hz.to_bits());
        }
        run(20)?;
        let mut times = [Vec::new(), Vec::new()];
        for rep in 0..5 {
            for index in [rep % 2, 1 - rep % 2] {
                let (elapsed, labels, rows) = run([1, 20][index])?;
                assert_eq!(nominal_bits(labels), parameters);
                for (row, reference) in rows.iter().zip(&expected) {
                    assert_eq!(row, reference);
                }
                assert_eq!(rows.len(), expected.len());
                times[index].push(elapsed);
            }
        }
        let [serial, parallel] = times.map(|mut samples| {
            samples.sort();
            samples[2]
        });
        let analysis = if mismatch {
            "ac_mismatch"
        } else {
            "ac_sensitivity"
        };
        println!(
            "{analysis}: {} parameters, {} frequencies, 1T {serial:?}, 20T {parallel:?}, {:.2}x",
            parameters.len(),
            grid.len(),
            serial.as_secs_f64() / parallel.as_secs_f64()
        );
        assert!(parallel < serial, "{analysis} did not speed up at 20T");
    }
    Ok(())
}

fn drive(source: &str, gain: f64) -> (XfSource, Z) {
    (XfSource::Voltage(source.into()), Z::new(gain, 0.))
}

#[test]
#[ignore = "requires third_party/osdi PSP103 and SG13G2 TT model cards"]
fn sg13g2_five_transistor_ota_ratios() -> Result<()> {
    let deck = parse_spice_str(
        "SG13G2 five-transistor OTA
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
pre_osdi osdi/psp103.osdi
.option temp=27 tnom=27 reltol=1e-11 abstol=1e-16 vntol=1e-13
Vdd dd 0 1.2
Vp p 0 0.7
Vn n 0 0.7
Vb b 0 0.55
Mn1 m p tail 0 sg13g2_lv_nmos_psp w=2u l=0.25u
Mn2 out n tail 0 sg13g2_lv_nmos_psp w=2u l=0.25u
Mp1 m m dd dd sg13g2_lv_pmos_psp w=4u l=0.25u
Mp2 out m dd dd sg13g2_lv_pmos_psp w=4u l=0.25u
Mt tail b 0 0 sg13g2_lv_nmos_psp w=2u l=0.5u
Cl out 0 2p",
        Some(&osdi_dir::osdi_dir()),
    )?;
    let c = unsafe { deck.build_circuit()? };
    let out = c.node("out").unwrap();
    let grid: Vec<_> = (0..43)
        .map(|i| 1e4 * 10_f64.powf((i * 7 % 41) as f64 / 9.))
        .collect();
    let output = (out, GROUND);
    let den = XfPath {
        output,
        excitation: &[drive("Vp", 0.5), drive("Vn", -0.5)],
    };
    let width = ScopedParam {
        instance: 0,
        scope: ParamScope::Instance,
        name: "w".into(),
        step: 1e-10,
    };
    let axes = [width.into()];
    for supply in [false, true] {
        let common = [drive("vp", 1.), drive("vn", 1.)];
        let rail = [drive("vdd", 1.)];
        let num = XfPath {
            output,
            excitation: if supply { &rail } else { &common },
        };
        let run = |c: &Circuit, workers| {
            c.set_osdi_workers(workers);
            c.ac_ratio_mismatch(
                &grid,
                [num, den],
                &axes,
                &[[(0, 1e-8)]],
                None,
                &Backend::Sparse,
            )
        };
        let single = run(&c, 1)?;
        let parallel = run(&c.worker_clone()?, 20)?;
        assert_eq!(single.parameters, parallel.parameters);
        assert_eq!(single.points.len(), grid.len());
        assert_eq!(parallel.points.len(), grid.len());
        for (a, b) in single.points.iter().zip(&parallel.points) {
            for p in [a, b] {
                let floor =
                    p.denominator.output.abs() / p.numerator.output.abs().hypot(p.numerator.rms);
                close(p.rejection_floor.unwrap(), floor);
            }
            let scalars = |p: &zams_solve::AcRatioMismatchPoint| {
                let iq = p.iq.as_ref().unwrap();
                [p.rejection_floor.unwrap(), iq.gain_db, iq.phase_error_deg].map(f64::to_bits)
            };
            assert_eq!(scalars(a), scalars(b));
            assert_eq!(bits(&a.numerator), bits(&b.numerator));
            assert_eq!(bits(&a.denominator), bits(&b.denominator));
            assert_eq!(bits(&a.ratio), bits(&b.ratio));
        }
        // Re-bias each perturbed card and superpose independent forward AC solves.
        let solve = |delta| -> Result<Vec<Z>> {
            let c = c.worker_clone_with_recipe(&[(0, "w", 2e-6 + delta)])?;
            let gain = |name| {
                c.map_ac_frequencies(&grid, Some(name), 1, &Backend::Sparse, |pt| pt.x[out.0])
            };
            let (p, n, v) = (gain("vp")?, gain("vn")?, gain("vdd")?);
            Ok((0..grid.len())
                .map(|i| {
                    let leakage = if supply { v[i] } else { p[i] + n[i] };
                    leakage / ((p[i] - n[i]) * 0.5)
                })
                .collect())
        };
        let h = 1e-10;
        let (hi, lo, hi2, lo2) = (solve(h)?, solve(-h)?, solve(2. * h)?, solve(-2. * h)?);
        let mut worst = 0_f64;
        for (i, p) in single.points.iter().enumerate() {
            let fd = ((hi[i] - lo[i]) * 8. - (hi2[i] - lo2[i])) * (1. / (12. * h));
            let rel = (p.ratio.derivatives[0] - fd).abs() / fd.abs();
            worst = worst.max(rel);
            assert!(
                rel < 1e-5,
                "supply={supply} {} Hz: {rel:e}, {:?} vs {fd:?}",
                grid[i],
                p.ratio.derivatives[0]
            );
        }
        eprintln!("supply={supply}, maximum relative ratio gradient error {worst:e}");
    }
    Ok(())
}

#[test]
fn balanced_pair_rejection_and_ten_thousand_gaussian_samples() -> Result<()> {
    let c = parse_netlist(
        "* gm pair with finite tail impedance
Vp p 0 AC 7 31
Vn n 0 0
Vdd dd 0 1
G1 l t p t 1
G2 r t n t 1
Rt t 0 0.5
Rl dd l 1
Rr dd r 1
C1 l 0 1
C2 r 0 1",
    )?;
    let output = (c.node("l").unwrap(), c.node("r").unwrap());
    let diff = XfPath {
        output,
        excitation: &[drive("Vp", 0.5), drive("Vn", -0.5)],
    };
    let common = XfPath {
        output,
        excitation: &[drive("vp", 1.), drive("vn", 1.)],
    };
    let rail = XfPath {
        output,
        excitation: &[drive("vdd", 1.)],
    };
    let run = |paths| {
        c.ac_ratio_mismatch(
            &[1. / TAU],
            paths,
            &["g1", "c1", "vp.acmag"].map(primitive),
            &[vec![(0, 0.002), (2, 1.)], vec![(1, 0.004)]],
            Some(&[vec![1., 0.5], vec![0.5, 1.]]),
            &Backend::Sparse,
        )
    };
    let cm = run([common, diff])?.points.remove(0);
    let ps = run([rail, diff])?.points.remove(0);
    for p in [&cm, &ps] {
        assert_eq!(p.numerator.output, Z::default());
        assert_eq!(p.denominator.output, Z::new(-0.5, 0.5));
        assert_eq!(p.ratio.output, Z::default());
        assert!(p.ratio.polar.is_none() && p.iq.is_none());
        assert_eq!(p.ratio.derivatives[2], Z::default());
    }
    assert!(run([diff, common]).is_err());
    // At omega=1, Zload=(1-j)/2. Qcm'=(dg - j Zload dC)/2, Qps'=j Zload dC.
    assert_eq!(
        cm.ratio.sensitivities,
        [Z::new(0.001, 0.), Z::new(-0.001, -0.001)]
    );
    assert_eq!(ps.ratio.sensitivities, [Z::default(), Z::new(0.002, 0.002)]);
    close(cm.ratio.covariance[0][0], 1e-6);
    close(cm.ratio.covariance[0][1], 5e-7);
    close(cm.ratio.covariance[1][1], 1e-6);
    close(cm.rejection_floor.unwrap(), 1. / 2e-6_f64.sqrt());
    close(ps.rejection_floor.unwrap(), 1. / 8e-6_f64.sqrt());

    // Sample the exact circuit equations, including the moving tail and load pole.
    let mut seed = 24_u64;
    let mut uniform = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 12) as f64 + 0.5) / (1_u64 << 52) as f64
    };
    let mut moments = [0.; 5];
    for _ in 0..10_000 {
        let radius = (-2. * uniform().ln()).sqrt();
        let (s, c) = (TAU * uniform()).sin_cos();
        let g = 1. + 0.002 * radius * c;
        let cap = 1. + 0.004 * radius * (0.5 * c + 0.75_f64.sqrt() * s);
        let output = |p, n, dd| {
            let t = (g * p + n) / (g + 3.);
            Z::new(dd - g * (p - t), 0.) / Z::new(1., cap)
                - Z::new(dd - (n - t), 0.) / Z::new(1., 1.)
        };
        let y = output(1., 1., 0.);
        let q = y / output(0.5, -0.5, 0.);
        let supply = output(0., 0., 1.);
        let sample = [
            q.re * q.re,
            q.re * q.im,
            q.im * q.im,
            y.abs().powi(2),
            supply.abs().powi(2),
        ];
        for (sum, value) in moments.iter_mut().zip(sample) {
            *sum += value / 10_000.;
        }
    }
    let [[xx, xy], [_, yy]] = cm.ratio.covariance;
    let expected = [
        xx,
        xy,
        yy,
        cm.numerator.rms.powi(2),
        ps.numerator.rms.powi(2),
    ];
    for (mc, prediction) in moments.into_iter().zip(expected) {
        assert!(
            (mc / prediction - 1.).abs() < 0.05,
            "{mc:e} vs {prediction:e}"
        );
    }
    Ok(())
}

#[test]
fn quadrature_highpass_over_lowpass_with_shared_resistor_draws() -> Result<()> {
    let c = parse_netlist(
        "* I/Q
Vi a 0 0
Vq b 0 0
Ri a i 1
Ci i 0 1
Cq b q 1
Rq q 0 1",
    )?;
    let i = XfPath {
        output: (c.node("i").unwrap(), GROUND),
        excitation: &[drive("vi", 1.)],
    };
    let q = XfPath {
        output: (c.node("q").unwrap(), GROUND),
        excitation: &[drive("vq", 2.)],
    };
    let run = |paths, grid: &[f64]| {
        c.ac_ratio_mismatch(
            grid,
            paths,
            &["ri", "rq"].map(primitive),
            &[[(0, 1.), (1, 1.)], [(0, 0.5), (1, -0.5)]],
            None,
            &Backend::Sparse,
        )
    };
    let hz = 1. / TAU;
    let p = run([q, i], &[hz])?.points.remove(0);
    assert_eq!(p.ratio.output, Z::new(0., 2.));
    assert_eq!(p.ratio.sensitivities, [Z::new(0., 2.), Z::new(-1., 0.)]);
    let iq = p.iq.unwrap();
    close(iq.gain_db, 20. * 2_f64.log10());
    close(iq.phase_error_deg, 0.);
    let sigma = p.ratio.polar.unwrap();
    close(sigma.db, 20. / LN_10);
    close(sigma.phase_deg, 0.5_f64.to_degrees());
    assert!(run([i, q], &[hz, 0.]).is_err());
    assert!(run(
        [
            XfPath {
                excitation: &[(XfSource::Current("vq".into()), Z::new(1., 0.))],
                ..q
            },
            i
        ],
        &[hz]
    )
    .is_err());
    Ok(())
}

#[test]
fn current_and_rf_port_preserve_a_tiny_complex_drive() -> Result<()> {
    use zams_solve::{CircuitBuilder, Source};
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let port = b.rf_port(p, GROUND, 8., 0.)?;
    b.named_current("i", GROUND, p, Source::Dc(0.), Z::new(2., 3.))?;
    let c = b.build()?;
    let output = (p, GROUND);
    let current = XfSource::Current("I".into());
    let num = XfPath {
        output,
        excitation: &[
            (current.clone(), Z::new(1., 1.)),
            (current.clone(), Z::new(-1e-200, 1e-200)),
            (current, Z::new(-1., -1.)),
        ],
    };
    let den = XfPath {
        output,
        excitation: &[(XfSource::RfPort(port), Z::new(8e-200, 0.))],
    };
    let p = c
        .ac_ratio_mismatch(
            &[0.],
            [num, den],
            &[primitive("i.acphase")],
            &[[(0, 1.)]],
            None,
            &Backend::Sparse,
        )?
        .points
        .remove(0);
    assert_eq!(p.ratio.output, Z::new(-1., 1.));
    assert_eq!(p.ratio.rms, 0.);
    close(p.iq.unwrap().phase_error_deg, 45.);
    close(p.rejection_floor.unwrap(), 0.5_f64.sqrt());
    Ok(())
}

#[test]
fn mismatch_resistance_axes_match_full_sensitivity_at_settled_bias() -> Result<()> {
    use zams_solve::DcMismatchParameter;
    for (device, axes) in [
        (
            "D1 in out dm\n.model dm D(IS=1e-14 RS=50 CJO=1p)",
            &["D1.RS"][..],
        ),
        (
            "Vctrl c 0 1\nS1 in out c 0 sw\n.model sw SW(VT=.5 RON=10 ROFF=1meg)",
            &["S1.RON", "s1.roff"],
        ),
        (
            "Vctrl c 0 0\nS1 in out c 0 sw\n.model sw SW(VT=.5 RON=10 ROFF=1meg)",
            &["s1.roff", "S1.RON"],
        ),
    ] {
        let c = parse_netlist(&format!("Vin in 0 DC 0.8 AC 1\nRload out 0 100\n{device}"))?;
        let out = (c.node("out").unwrap(), GROUND);
        let backend = &Backend::Sparse;
        let hz = [1e6, 2e6];
        let dc = c.dc_sensitivity(out, backend)?;
        let ac = c.ac_sensitivity(&hz, out, backend)?;
        let dc_axes: Vec<_> = axes
            .iter()
            .map(|&s| DcMismatchParameter::Primitive(s.into()))
            .collect();
        let ac_axes: Vec<_> = axes.iter().map(|&s| primitive(s)).collect();
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let d = c.dc_mismatch_projected(out, &dc_axes, &[[(0, 1.)]], None, backend)?;
            let a = c.ac_mismatch(&hz, out, &ac_axes, &[[(0, 1.)]], None, backend)?;
            for (j, axis) in axes.iter().enumerate() {
                let index = |params: &[(String, f64)]| {
                    params
                        .iter()
                        .position(|(s, _)| s.eq_ignore_ascii_case(axis))
                        .unwrap()
                };
                let i = index(&dc.parameters);
                assert_eq!(d.parameters[j].nominal, dc.parameters[i].1);
                assert_eq!(
                    d.parameters[j].derivative.to_bits(),
                    dc.points[0].derivatives[i].re.to_bits()
                );
                assert_eq!(d.parameters[j].derivative != 0., j == 0);
                let i = index(&ac.parameters);
                assert_eq!(a.parameters[j], ac.parameters[i]);
                for (p, reference) in a.points.iter().zip(&ac.points) {
                    assert_eq!(p.derivatives[j], reference.derivatives[i]);
                    assert_eq!(p.derivatives[j].abs() != 0., j == 0);
                }
            }
            Ok(a.points.iter().map(bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn mismatch_matches_uppercase_builder_gain_case_insensitively() -> Result<()> {
    use zams_solve::{CircuitBuilder, Source};
    let mut b = CircuitBuilder::new();
    let (input, out) = (b.node("in"), b.node("out"));
    b.named_voltage("v1", input, GROUND, Source::Dc(1.), Z::new(1., 0.))?;
    b.resistor(out, GROUND, 50.);
    b.vccs(GROUND, out, input, GROUND, 2.);
    b.record_sens_gain("G_UP", (GROUND, out), (input, GROUND), 2., false)?;
    let c = b.build()?;
    let a = c.ac_mismatch(
        &[1e6],
        (out, GROUND),
        &["G_UP", "g_up"].map(primitive),
        &[[(0, 1.), (1, -1.)]],
        None,
        &Backend::Sparse,
    )?;
    let d = c.dc_mismatch_projected(
        (out, GROUND),
        &[zams_solve::DcMismatchParameter::Primitive("g_up".into())],
        &[[(0, 1.)]],
        None,
        &Backend::Sparse,
    )?;
    assert_eq!(d.parameters[0].derivative, 50.);
    assert_eq!(a.points[0].derivatives, [Z::new(50., 0.); 2]);
    assert_eq!(a.points[0].rms, 0.);
    Ok(())
}

#[test]
fn mutual_axis_collects_both_windings_once() -> Result<()> {
    // At k=0 there is no mutual flux at nominal bias. With omega=1,
    // dVsecondary/dk = j sqrt(L1 L2) Iprimary = j / (1+j).
    let deck = parse_spice_str(
        "transformer\nV1 a 0 AC 1\nR1 a p 1\nL1 p 0 1\nL2 b 0 1",
        None,
    )?;
    let mut b = unsafe { deck.circuit_builder()? };
    let branches = (b.lookup_branch("l1")?, b.lookup_branch("l2")?);
    b.record_sens_mutual("K1", branches, (1., 1.), 0.);
    let c = b.build()?;
    let out = (c.node("b").unwrap(), GROUND);
    for axes in [
        vec![primitive("k1")],
        vec![primitive("K1"), primitive("L1")],
    ] {
        let a = c.ac_mismatch(
            &[1. / TAU],
            out,
            &axes,
            &[[(0, 1.)]],
            None,
            &Backend::Sparse,
        )?;
        assert_eq!(a.points[0].derivatives[0], Z::new(0.5, 0.5));
    }
    Ok(())
}

#[test]
fn psrr_accepts_a_pwl_supply_added_after_deck_parsing() -> Result<()> {
    // File-backed waveforms are registered by the front end on the builder,
    // so the parsed deck has no element for the supply.
    let deck = parse_spice_str("divider\nVin in 0 0\nR1 in out 1k\nR2 out dd 2k", None)?;
    let mut builder = unsafe { deck.circuit_builder()? };
    let dd = builder.node("dd");
    let out = builder.node("out");
    let wave = zams_solve::Source::Pwl(vec![(0., 1.), (1e-6, 1.2)]);
    builder.named_voltage("VDD", dd, GROUND, wave.clone(), Z::default())?;
    builder.record_sens_source("VDD", None)?;
    builder.named_current("Load", out, GROUND, wave, Z::default())?;
    let c = builder.build()?;
    assert_eq!(c.xf_source("LOAD")?, XfSource::Current("load".into()));
    assert!(c.xf_source("missing").is_err());
    let output = (out, GROUND);
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let grid = [1e3];
        let psrr = c.ac_ratio_mismatch(
            &grid,
            [
                XfPath {
                    output,
                    excitation: &[(c.xf_source("VdD")?, Z::new(1., 0.))],
                },
                XfPath {
                    output,
                    excitation: &[(c.xf_source("Vin")?, Z::new(1., 0.))],
                },
            ],
            &[primitive("r1")],
            &[[(0, 1.)]],
            None,
            &Backend::Auto,
        )?;
        let point = &psrr.points[0];
        let ac =
            c.map_ac_frequencies(&grid, Some("VDD"), workers, &Backend::Auto, |p| p.x[out.0])?;
        let xf = c.xf_sweep_with_workers(&grid, output, workers, &Backend::Auto)?;
        let supply = xf
            .sources
            .iter()
            .position(|s| matches!(s, XfSource::Voltage(name) if name == "vdd"))
            .unwrap();
        close(point.numerator.output.re, ac[0].re);
        close(point.numerator.output.re, xf.points[0].gains[supply].re);
        close(point.ratio.output.re, 0.5);
        Ok(bits(&point.ratio))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
