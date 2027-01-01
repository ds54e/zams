//! Exercise the public table and draw APIs, including the production LU adapters.
use super::*;
use crate::parse_netlist;

fn amplifier(gate: f64, loads: usize) -> Result<Circuit> {
    let mut deck = format!(
        "Vdd supply 0 0.6
Vg gate 0 DC {gate} AC 1 32
L1 supply rail 1u
R1 rail out 1k
C1 out 0 1p
D1 out 0 dd
.model dd D(IS=1e-14 CJO=2p VJ=0.8 M=0.4)
M1 out gate 0 0 nch w=2u l=1u
.model nch NMOS(level=1 vto=0.4 kp=100u lambda=0.02)
"
    );
    for i in 0..loads {
        deck.push_str(&format!("Rload{i} out 0 1e8\n"));
    }
    parse_netlist(&deck)
}

fn bits(z: Z) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

#[test]
fn dcmatch_projects_mixed_device_draws_on_real_workers() -> Result<()> {
    let c = amplifier(0.75, 4100)?;
    let output = (c.node("out").unwrap(), GROUND);
    let params = ["R1", "D1.is", "M1.vth0", "M1.kp", "Vg", "L1", "vg.dc"]
        .map(|name| DcMismatchParameter::Primitive(name.into()));
    let draws = [
        vec![(0, 10.), (1, 1e-16)],
        vec![(2, 0.01), (3, 1e-6)],
        vec![(4, 0.01)],
    ];
    let run = || c.dc_mismatch_projected(output, &params, &draws, None, &Backend::Auto);
    c.sens_trace().force_legacy = true;
    let legacy = run()?;
    c.sens_trace().force_legacy = false;
    assert!(legacy.variance > 0.);
    for workers in [1, 4, 8] {
        c.set_osdi_workers(workers);
        c.sens_trace().dc_threads = 0;
        let got = run()?;
        assert_eq!(c.sens_trace().dc_threads, workers);
        assert_eq!(got.output.to_bits(), legacy.output.to_bits());
        assert_eq!(got.variance.to_bits(), legacy.variance.to_bits());
        for (i, (p, reference)) in got.parameters.iter().zip(&legacy.parameters).enumerate() {
            assert_eq!(p.derivative.to_bits(), reference.derivative.to_bits());
            assert_eq!(p.derivative == 0., i == 5);
        }
        for (f, reference) in got.factors.iter().zip(&legacy.factors) {
            assert_ne!(f.sensitivity, 0.);
            assert_eq!(f.sensitivity.to_bits(), reference.sensitivity.to_bits());
            assert_eq!(f.contribution.to_bits(), reference.contribution.to_bits());
        }
    }
    Ok(())
}

#[test]
fn ac_table_and_draws_include_the_rebiased_junction_and_channel() -> Result<()> {
    let c = amplifier(0.75, 0)?;
    let output = (c.node("out").unwrap(), GROUND);
    let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e7).collect();
    let names = [
        "vg.dc",
        "vdd.dc",
        "r1",
        "c1",
        "l1",
        "d1.is",
        "d1.cjo",
        "m1.kp",
        "m1.vth0",
        "m1.lambda",
        "vg.acphase",
    ];
    let params = names.map(|name| AcMismatchParameter::Primitive(name.into()));
    let draws = [vec![(0, 0.01)], vec![(2, 10.), (5, 1e-16)], vec![(7, 1e-6)]];
    let table = || c.ac_sensitivity(&grid, output, &Backend::Auto);
    let mismatch = || c.ac_mismatch(&grid, output, &params, &draws, None, &Backend::Auto);
    c.sens_trace().force_legacy = true;
    let legacy = table()?;
    let reference = mismatch()?;
    c.sens_trace().force_legacy = false;
    let indices = names.map(|name| {
        legacy
            .parameters
            .iter()
            .position(|(n, _)| n == name)
            .unwrap()
    });
    // DC-only gate perturbation: no direct AC stamp. Rebuild and settle
    // both sides so a fixed-bias adjoint cannot pass by construction.
    let sample = |v| {
        let c = amplifier(v, 0)?;
        let out = c.node("out").unwrap().0;
        c.map_ac_frequencies_ref(&grid, None, 1, &Backend::Auto, |p| p.x[out])
    };
    let step = 1e-5;
    let (hi, lo) = (sample(0.75 + step)?, sample(0.75 - step)?);
    let mut baseline = Vec::new();
    for workers in [1, 4, 8] {
        c.set_osdi_workers(workers);
        let t = table()?;
        assert_eq!(c.sens_trace().ac_solves, (grid.len(), 1));
        c.sens_trace().ac_solves = (0, 0);
        let m = mismatch()?;
        assert_eq!(c.sens_trace().ac_solves, (grid.len(), 1));
        assert_eq!(t.parameters, legacy.parameters);
        let mut row = Vec::new();
        for (i, (p, q)) in t.points.iter().zip(&m.points).enumerate() {
            assert_eq!(bits(p.output), bits(q.output));
            row.extend(bits(p.output));
            for (&d, &want) in p.derivatives.iter().zip(&legacy.points[i].derivatives) {
                assert!((d - want).abs() <= 1e-8 * want.abs(), "{d:?} vs {want:?}");
                row.extend(bits(d));
            }
            for (j, &k) in indices.iter().enumerate() {
                let d = q.derivatives[j];
                assert!(d.abs() > 0., "{}", names[j]);
                assert_eq!(bits(d), bits(p.derivatives[k]));
                row.extend(bits(d));
            }
            let fd = (hi[i] - lo[i]) / (2. * step);
            assert!(
                (q.derivatives[0] - fd).abs() <= 1e-8 * fd.abs(),
                "{:?} vs {fd:?}",
                q.derivatives[0]
            );
            for (&draw, &want) in q
                .sensitivities
                .iter()
                .zip(&reference.points[i].sensitivities)
            {
                assert!((draw - want).abs() <= 1e-8 * want.abs());
                row.extend(bits(draw));
            }
            row.push(q.rms.to_bits());
            row.extend(q.covariance.into_iter().flatten().map(f64::to_bits));
        }
        if workers == 1 {
            baseline = row;
        } else {
            assert_eq!(row, baseline);
        }
    }
    Ok(())
}

#[test]
fn unsupported_fixed_device_and_unknown_axis_do_not_enter_dae() -> Result<()> {
    let c = parse_netlist("V1 a 0 1 AC 1\nR1 a out 1k\nS1 out 0 a 0 10 1e6 0.5 0")?;
    let output = (c.node("out").unwrap(), GROUND);
    let dc = [DcMismatchParameter::Primitive("r1".into())];
    let ac = [AcMismatchParameter::Primitive("r1".into())];
    let draws = [[(0, 1.)]];
    c.sens_trace().dc_threads = 0;
    c.dc_mismatch_projected(output, &dc, &draws, None, &Backend::Auto)?;
    assert_eq!(c.sens_trace().dc_threads, 0);
    c.ac_mismatch(&[1e6], output, &ac, &draws, None, &Backend::Auto)?;
    assert_eq!(c.sens_trace().ac_solves, (0, 0));
    let c = amplifier(0.75, 0)?;
    let bad = [
        dc[0].clone(),
        DcMismatchParameter::Primitive("m1.tox".into()),
    ];
    assert!(c
        .dc_mismatch_projected(
            (c.node("out").unwrap(), GROUND),
            &bad,
            &draws,
            None,
            &Backend::Auto
        )
        .is_err());
    assert_eq!(c.sens_trace().dc_threads, 0);
    Ok(())
}

#[test]
fn affine_ac_uses_only_the_frequency_factor() -> Result<()> {
    let c = parse_netlist("Vin in 0 DC 1 AC 1\nR1 in out 1k\nC1 out 0 1n")?;
    let output = (c.node("out").unwrap(), GROUND);
    let params = [AcMismatchParameter::Primitive("r1".into())];
    let hz = 1e6 / TAU;
    let m = c.ac_mismatch(&[hz], output, &params, &[[(0, 10.)]], None, &Backend::Auto)?;
    assert_eq!(c.sens_trace().ac_solves, (1, 0));
    // At the pole, d(1 / (1 + jωRC))/dR = -1 / (2R).
    assert!((m.points[0].sensitivities[0] - Z::new(-0.005, 0.)).abs() < 1e-16);
    Ok(())
}
