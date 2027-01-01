#[allow(unused_imports)]
use crate::osdi_dir;

use std::f64::consts::{LN_10, PI, TAU};
use zams_solve::{
    adjoint::{ParamScope, ScopedParam},
    linear::Backend,
    parse_netlist, parse_spice_str, AcMismatchParameter, Circuit, Complex64 as Z, Result,
    StbMismatch,
};

fn primitive(name: &str) -> AcMismatchParameter {
    AcMismatchParameter::Primitive(name.into())
}

fn bits(r: &StbMismatch) -> Vec<u64> {
    let mut v: Vec<_> = r.parameters.iter().map(|p| p.1).collect();
    for p in &r.points {
        v.push(p.frequency_hz);
        for z in [p.return_ratio, p.d_t_d_omega]
            .iter()
            .chain(&p.derivatives)
            .chain(&p.sensitivities)
        {
            v.extend([z.re, z.im]);
        }
    }
    v.extend(r.phase_crossing_hz);
    for m in [&r.unity_gain_hz, &r.phase_margin_deg, &r.gain_margin_db]
        .into_iter()
        .flatten()
    {
        v.extend([m.value, m.sigma]);
        v.extend(&m.derivatives);
        v.extend(&m.sensitivities);
    }
    v.into_iter().map(f64::to_bits).collect()
}

fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-9, "{x:e} vs {y:e}");
}

#[test]
fn diode_loop_resistances_match_rebiased_stb_sweeps() -> Result<()> {
    // Each resistance moves the diode bias as well as changing the AC stamp.
    let build = |[r, rs, ron, roff]: [f64; 4]| {
        parse_netlist(&format!(
            "* diode feedback
Vloop p n 0
Rp p 0 1k
G1 p 0 x ref 0.02
Vref ref 0 0.55
G2 0 x n 0 0.001
Vdd dd 0 0.85
Rbias dd a {r}
S1 a b dd 0 {ron} 1meg 0.5 0
S2 b x 0 dd 1 {roff} 0.5 0
D1 x 0 dm area=2
.model dm d(is=1e-13 rs={rs})
Cx x 0 1n
.option abstol=1e-16"
        ))
    };
    let nominal = [1000., 40., 50., 200.];
    let axes = ["rbias", "d1.rs", "s1.ron", "s2.roff"].map(primitive);
    let grid: Vec<_> = (0..25).map(|i| i as f64 * 250e3).collect();
    let c = build(nominal)?;
    let run = |workers| {
        c.set_osdi_workers(workers);
        c.stb_mismatch(
            &grid,
            "vloop",
            &axes,
            &[[(0, 1.)], [(1, 1.)], [(2, 1.)], [(3, 1.)]],
            None,
            &Backend::Sparse,
        )
    };
    let report = run(1)?;
    assert_eq!(bits(&report), bits(&run(20)?));
    for (j, value) in nominal.into_iter().enumerate() {
        let h = value * 1e-5;
        let sweep = |delta| {
            let mut params = nominal;
            params[j] += delta;
            build(params)?.stb_sweep(&grid, "vloop", &Backend::Sparse)
        };
        let (hi, lo) = (sweep(h)?, sweep(-h)?);
        for (i, p) in report.points.iter().enumerate() {
            let fd = (hi[i].return_ratio - lo[i].return_ratio) * (0.5 / h);
            assert_eq!(p.sensitivities[j], p.derivatives[j]);
            let rel = (p.derivatives[j] - fd).abs() / fd.abs();
            assert!(rel < 1e-6, "{:?} at {} Hz: {rel:e}", axes[j], grid[i]);
        }
    }
    Ok(())
}

#[test]
fn bandpass_dc_zero_brackets_first_unity_crossing() -> Result<()> {
    // T(s) = 4/(1+s) - 4/(1+s)^2. Both unity crossings are off grid.
    let c = parse_netlist(
        "Vloop p n 0
G1 0 x n 0 1
R1 x 0 1
C1 x 0 1
G2 0 y x 0 1
R2 y 0 1
C2 y 0 1
Ga p 0 x 0 4
Gb 0 p y 0 4
Rp p 0 1",
    )?;
    let grid: Vec<_> = (0..21).map(|i| f64::from(i) * 0.1).collect();
    let run = |workers| {
        c.set_osdi_workers(workers);
        c.stb_mismatch(
            &grid,
            "Vloop",
            &[primitive("ga")],
            &[[(0, 1.)]],
            None,
            &Backend::Sparse,
        )
    };
    let r = run(1)?;
    assert_eq!(bits(&r), bits(&run(20)?));
    assert_eq!(r.points[0].return_ratio, Z::default());
    let w = 2. - 3_f64.sqrt();
    close(r.unity_gain_hz.unwrap().value, w / TAU);
    // The first crossing is outward at +60 degrees. Differentiate
    // 180 - arg(T), including the motion of the crossing with Ga.
    let pm = r.phase_margin_deg.unwrap();
    close(pm.value, 120.);
    let slope = 1. / (4. * w) - w / (2. * (1. - w * w));
    close(pm.derivatives[0], slope.to_degrees());
    assert!(r.phase_crossing_hz.is_none());
    Ok(())
}

#[test]
fn two_poles_and_a_right_half_plane_zero() -> Result<()> {
    // T(s) = (a-b-bs)/(1+s)^2, a=3, b=1. Both crossings are off grid.
    let c = parse_netlist(
        "* two poles
Vloop p n DC 0 AC 3 27
G1 0 x n 0 1
R1 x 0 1
C1 x 0 1
G2 0 y x 0 1
R2 y 0 1
C2 y 0 1
Ga p 0 y 0 3
Gb 0 p x 0 1
Rp p 0 1",
    )?;
    let grid: Vec<_> = (0..53).map(|i| i as f64 * 0.071 / TAU).collect();
    let run = |workers| {
        c.set_osdi_workers(workers);
        c.stb_mismatch(
            &grid,
            "VLOOP",
            &["ga", "gb"].map(primitive),
            &[vec![(0, 0.1), (1, -0.2)], vec![(1, 0.3)]],
            Some(&[vec![1., 0.25], vec![0.25, 1.]]),
            &Backend::Sparse,
        )
    };
    let r = run(1)?;
    assert_eq!(bits(&r), bits(&run(20)?));
    for p in &r.points {
        let w = TAU * p.frequency_hz;
        let a = Z::new(1., w);
        let inv = Z::new(1., 0.) / (a * a);
        let t = Z::new(2., -w) * inv;
        let slope = Z::new(0., -1.) * (inv + t * 2. / a);
        close((p.return_ratio - t).abs(), 0.);
        close((p.d_t_d_omega - slope).abs(), 0.);
        close((p.derivatives[0] - inv).abs(), 0.);
        close((p.derivatives[1] + inv * a).abs(), 0.);
    }
    let u = (13_f64.sqrt() - 1.) / 2.;
    let w = u.sqrt();
    let pm = PI - (w / 2.).atan() - 2. * w.atan();
    let dw = |da: f64, db: f64| (4. * (da - db) + 2. * u * db) / (2. * u + 1.) / (2. * w);
    let dp = |da, db| {
        let d = dw(da, db);
        (-(2. * (db * w + d) - w * (da - db)) / (4. + u) - 2. * d / (1. + u)).to_degrees()
    };
    close(r.phase_crossing_hz.unwrap(), 5_f64.sqrt() / TAU);
    for (metric, value, da, db) in [
        (r.unity_gain_hz, w / TAU, dw(1., 0.) / TAU, dw(0., 1.) / TAU),
        (r.phase_margin_deg, pm.to_degrees(), dp(1., 0.), dp(0., 1.)),
        (r.gain_margin_db, 20. * 2_f64.log10(), 0., -20. / LN_10),
    ] {
        let m = metric.unwrap();
        close(m.value, value);
        close(m.derivatives[0], da);
        close(m.derivatives[1], db);
        let (x, y) = (0.1 * da - 0.2 * db, 0.3 * db);
        close(m.sigma, (x * x + y * y + 0.5 * x * y).sqrt());
    }
    Ok(())
}

#[test]
fn reciprocal_probe_and_missing_unity() -> Result<()> {
    for ports in ["p n", "n p"] {
        let c = parse_netlist(&format!(
            "* reciprocal bridge
Vloop {ports} 0
Ip p 0 0
Rp p 0 1
Rn n 0 2
Rpn p n 1
Cx p n 1"
        ))?;
        let grid = [0., 0.1, 1.];
        // With positive Ip flowing out of p, reciprocity gives C_p = -B.
        let response = |name, row: usize| {
            c.map_ac_frequencies(&grid, Some(name), 1, &Backend::Sparse, |s| s.x[row])
        };
        let b = response("vloop", c.node("p").unwrap().0)?;
        let cp = response("ip", c.branch("vloop").unwrap().0)?;
        for (x, y) in b.iter().zip(cp) {
            close((*x + y).abs(), 0.);
        }
        let r = c.stb_mismatch(
            &grid,
            "vloop",
            &[primitive("Cx")],
            &[[(0, 1.)]],
            None,
            &Backend::Sparse,
        )?;
        assert!(r.unity_gain_hz.is_none() && r.phase_margin_deg.is_none());
        for p in r.points {
            let w = TAU * p.frequency_hz;
            let d = Z::new(3.5, 2. * w);
            let slope = Z::new(0., -3.) / (d * d);
            close((p.return_ratio - Z::new(-2., -2. * w) / d).abs(), 0.);
            close((p.d_t_d_omega - slope).abs(), 0.);
            close((p.derivatives[0] - slope * w).abs(), 0.);
        }
    }
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi PSP103 and SG13G2 TT model cards"]
fn sg13g2_mirror_ota_rebiased_margins() -> Result<()> {
    let deck = parse_spice_str(
        "SG13G2 mirror OTA with an RC feedback ladder
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
pre_osdi osdi/psp103.osdi
.option temp=27 tnom=27 reltol=1e-11 abstol=1e-16 vntol=1e-13
Vdd dd 0 1.2
Vin in 0 0.7
Itail tail 0 25u
Mn1 m in tail 0 sg13g2_lv_nmos_psp w=2u l=0.25u
Mn2 out fb tail 0 sg13g2_lv_nmos_psp w=2u l=0.25u
Mp1 m m dd dd sg13g2_lv_pmos_psp w=4u l=0.25u
Mp2 out m dd dd sg13g2_lv_pmos_psp w=4u l=0.25u
Cl out 0 2p
R1 out b 1k
C1 b 0 2p
R2 b p 1k
C2 p 0 1p
Vloop p fb 0",
        Some(&osdi_dir::osdi_dir()),
    )?;
    let c = unsafe { deck.build_circuit()? };
    let grid: Vec<_> = (0..45).map(|i| 1e4 * 10_f64.powf(i as f64 / 8.)).collect();
    let run = |c: &Circuit, workers| {
        c.set_osdi_workers(workers);
        let axis = ScopedParam {
            instance: 0,
            scope: ParamScope::Instance,
            name: "w".into(),
            step: 1e-10,
        };
        c.stb_mismatch(
            &grid,
            "vloop",
            &[axis.into()],
            &[[(0, 1e-8)]],
            None,
            &Backend::Sparse,
        )
    };
    let r = run(&c, 1)?;
    assert_eq!(bits(&r), bits(&run(&c.worker_clone()?, 20)?));
    let ugf = r.unity_gain_hz.unwrap();
    let pm = r.phase_margin_deg.unwrap();
    let gm = r.gain_margin_db.unwrap();
    // Independent ordinary STB solves and bisection on each perturbed circuit.
    let solve = |delta| -> Result<_> {
        let c = c.worker_clone_with_recipe(&[(0, "w", 2e-6 + delta)])?;
        let at = |hz| -> Result<_> {
            Ok(c.stb_sweep(&[hz], "vloop", &Backend::Sparse)?[0].return_ratio)
        };
        let root = |center, above: fn(Z) -> bool| -> Result<_> {
            let (mut lo, mut hi) = (center * 0.9, center * 1.1);
            assert!(above(at(lo)?) && !above(at(hi)?));
            for _ in 0..48 {
                let mid = (lo + hi) * 0.5;
                if above(at(mid)?) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            Ok(lo)
        };
        let u = root(ugf.value, |t| t.abs() > 1.)?;
        let t = at(u)?;
        let g = root(r.phase_crossing_hz.unwrap(), |t| t.im < 0.)?;
        let curve = c.stb_sweep(&grid, "vloop", &Backend::Sparse)?;
        Ok((
            curve,
            [
                u,
                180. + t.im.atan2(t.re).to_degrees(),
                -20. * at(g)?.abs().log10(),
            ],
        ))
    };
    // Five-point stencil keeps the small high-frequency response above
    // roundoff while cancelling the leading curvature error.
    let h = 1e-8;
    let ((high, plus), (low, minus)) = (solve(h)?, solve(-h)?);
    let ((hi2, p2), (lo2, m2)) = (solve(2. * h)?, solve(-2. * h)?);
    for (i, p) in r.points.iter().enumerate() {
        let fd = ((high[i].return_ratio - low[i].return_ratio) * 8.
            - (hi2[i].return_ratio - lo2[i].return_ratio))
            * (1. / (12. * h));
        let rel = (p.derivatives[0] - fd).abs() / fd.abs();
        assert!(rel < 1e-6, "{} Hz: {rel:e}", p.frequency_hz);
    }
    for (i, m) in [ugf, pm, gm].iter().enumerate() {
        let fd = (8. * (plus[i] - minus[i]) - (p2[i] - m2[i])) / (12. * h);
        assert!((m.derivatives[0] / fd - 1.).abs() < 1e-6, "{m:?} vs {fd:e}");
        assert!((m.sigma / (fd.abs() * 1e-8) - 1.).abs() < 1e-6);
    }
    Ok(())
}

#[test]
fn margin_only_projection_matches_full_tian_columns_at_both_crossings() -> Result<()> {
    // The full fixed-frequency API still supplies every gradient. The
    // margin search can omit those columns even on the first bracket.
    let c = parse_netlist(
        "Vloop p n 0
G1 0 x n 0 1
R1 x 0 1
C1 x 0 1
G2 0 y x 0 1
R2 y 0 1
C2 y 0 1
Ga p 0 y 0 3
Gb 0 p x 0 1
Rp p 0 1",
    )?;
    let grid: Vec<_> = (0..53).map(|i| f64::from(i) * 0.071 / TAU).collect();
    let axes = ["ga", "gb"].map(primitive);
    let draws = [vec![(0, 0.1), (1, -0.2)], vec![(1, 0.3)]];
    let mut full = c.stb_mismatch(&grid, "vloop", &axes, &draws, None, &Backend::Sparse)?;
    for point in &mut full.points {
        assert_eq!(point.derivatives.len(), axes.len());
        assert_eq!(point.sensitivities.len(), draws.len());
        point.derivatives.clear();
        point.sensitivities.clear();
    }
    assert!(full.phase_margin_deg.is_some() && full.gain_margin_db.is_some());
    for workers in [1, 4, 8] {
        c.set_osdi_workers(workers);
        let margins =
            c.stb_refined_margins(&grid, "vloop", &axes, &draws, None, &Backend::Sparse)?;
        assert_eq!(bits(&margins), bits(&full));
    }
    Ok(())
}
