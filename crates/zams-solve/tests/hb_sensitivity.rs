#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[path = "support/geometry_probe.rs"]
mod probe;
use zams_solve::{
    parse_spice_str, Circuit, Complex64 as Z, HarmonicBalance, Node, Result, SensitivityPoint,
    SensitivityTable, GROUND,
};

fn bitwise(a: &SensitivityTable, b: &SensitivityTable) {
    assert_eq!(a.parameters, b.parameters);
    assert_eq!(a.points.len(), b.points.len());
    for (a, b) in a.points.iter().zip(&b.points) {
        bitwise_point(a, b);
    }
}

fn bitwise_point(a: &SensitivityPoint, b: &SensitivityPoint) {
    assert_eq!(a.frequency_hz, b.frequency_hz);
    assert_eq!(a.derivatives.len(), b.derivatives.len());
    for (a, b) in std::iter::once(&a.output)
        .chain(&a.derivatives)
        .zip(std::iter::once(&b.output).chain(&b.derivatives))
    {
        assert_eq!(a.re.to_bits(), b.re.to_bits());
        assert_eq!(a.im.to_bits(), b.im.to_bits());
    }
}

fn check(t: &SensitivityTable, name: &str, value: f64, fd: Z) {
    check_point(t, 0, name, value, fd);
}

fn check_point(t: &SensitivityTable, j: usize, name: &str, value: f64, fd: Z) {
    let i = t.parameters.iter().position(|(n, _)| n == name).unwrap();
    assert!((t.parameters[i].1 - value).abs() <= 2. * f64::EPSILON * value.abs());
    let adj = t.points[j].derivatives[i];
    let rel = (adj - fd).abs() / fd.abs();
    eprintln!(
        "{name} at {:?} Hz: adj={adj:?} fd={fd:?}, relative error {rel:.2e}",
        t.points[j].frequency_hz
    );
    assert!(rel < 1e-6);
}

fn batch_with_scalar_parity(
    c: &Circuit,
    orbit: &HarmonicBalance,
    hs: &[usize],
    output: (Node, Node),
) -> Result<SensitivityTable> {
    let batch = c.hb_sensitivities(orbit, hs, output)?;
    assert_eq!(batch.points.len(), hs.len());
    for (&h, pt) in hs.iter().zip(&batch.points) {
        let scalar = c.hb_sensitivity(orbit, h, output)?;
        assert_eq!(batch.parameters, scalar.parameters);
        bitwise_point(pt, &scalar.points[0]);
    }
    Ok(batch)
}

#[test]
fn rlc_and_drive_against_central_hb() -> Result<()> {
    let names = ["r1", "r2", "l1", "c1", "v1.amplitude", "v1.phase"];
    let nominal = [120., 470., 0.003, 0.12e-6, 0.7, 39.];
    let make = |[r1, r2, l, c, amp, deg]: [f64; 6]| -> Result<_> {
        let deck = parse_spice_str(&format!("RLC filter\nV1 in 0 SIN(0.3 {amp} 9000 0 0 {deg})\nR1 in a {r1}\nL1 a b {l}\nC1 b 0 {c}\nR2 b 0 {r2}"), None)?;
        unsafe { deck.build_circuit() }
    };
    let c = make(nominal)?;
    let a = c.node("a").unwrap();
    let b = c.node("b").unwrap();
    let output = (a, b);
    let dc_out = (b, GROUND);
    let solve = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(9000., 3)?;
        Ok((
            c.hb_sensitivity(&hb, 0, dc_out)?,
            c.hb_sensitivity(&hb, 1, output)?,
        ))
    };
    let (dc, ac) = solve(1)?;
    let (dc20, ac20) = solve(20)?;
    bitwise(&dc, &dc20);
    bitwise(&ac, &ac20);
    for (i, name) in names.iter().enumerate() {
        let delta = nominal[i] * 2e-5;
        let mut hi = nominal;
        let mut lo = nominal;
        hi[i] += delta;
        lo[i] -= delta;
        let hb = |p| make(p)?.harmonic_balance(9000., 3);
        let (plus, minus) = (hb(hi)?, hb(lo)?);
        let y = |hb: &HarmonicBalance| hb.harmonics[1][a.0] - hb.harmonics[1][b.0];
        let inv_span = 1. / (hi[i] - lo[i]);
        check(&ac, name, nominal[i], (y(&plus) - y(&minus)) * inv_span);
        if i < 2 {
            check(
                &dc,
                name,
                nominal[i],
                (plus.harmonics[0][b.0] - minus.harmonics[0][b.0]) * inv_span,
            );
        }
    }
    Ok(())
}

#[test]
fn pumped_psp103_width_and_length_against_central_hb() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.exists() {
        eprintln!("PSP103 HB sensitivity test skipped because the model bundle is unavailable");
        return Ok(());
    }
    let make = |[w, l]: [f64; 2]| -> Result<_> {
        let body = include_str!("support/hb-pxf/psp103.sp")
            .replace("w=0.5u l=0.13u", &format!("w={w} l={l}"));
        let mut deck = parse_spice_str(&body, Some(&root))?;
        deck.libraries.push(root.join("osdi/psp103.osdi"));
        unsafe { deck.build_circuit() }
    };
    let nominal = [0.5e-6, 0.13e-6];
    check_geometry_fd(make, nominal, 16e6, 31, |c| c.node("out").unwrap())
}

#[test]
fn synthetic_geometry_batches_at_five_six_and_seven_against_central_hb() -> Result<()> {
    let lib = probe::geometry_probe(Some("-DGEOMETRY_BATCH"));
    let make = |[w, l]: [f64; 2]| {
        let body = format!(
            "geometry flow and charge\npre_osdi {}\n.model geom geometry_probe\nV1 d 0 SIN(0.4 0.3 1 0 0 37)\nN1 d 0 geom w={w} l={l}",
            lib.display()
        );
        unsafe { parse_spice_str(&body, None)?.build_circuit() }
    };
    for k in [5, 6, 7] {
        check_geometry_fd(make, [2., 1.], 1., k, |c| c.branch("v1").unwrap())?;
    }
    // Start both measurements with fresh card qualification caches.
    let evaluations = |hs: &[usize]| -> Result<_> {
        let c = make([2., 1.])?;
        c.set_osdi_workers(1);
        let orbit = c.harmonic_balance(1., 7)?;
        let dc: Vec<_> = orbit.harmonics[0].iter().map(|z| z.re).collect();
        let count = || -> Result<_> { Ok(c.dc_opvars(0, &dc, ["evaluations"])?[0].unwrap()) };
        let start = count()?;
        c.hb_sensitivities(&orbit, hs, (c.branch("v1").unwrap(), GROUND))?;
        Ok(count()? - start)
    };
    let one = evaluations(&[0])?;
    let many = evaluations(&[2, 0, 1, 2])?;
    assert!(one > 0.);
    assert_eq!(
        one, many,
        "native evaluations must be independent of readout count"
    );
    std::fs::remove_file(lib).unwrap();
    Ok(())
}

fn check_geometry_fd(
    make: impl Fn([f64; 2]) -> Result<Circuit>,
    nominal: [f64; 2],
    f0: f64,
    k: usize,
    output_row: impl Fn(&Circuit) -> Node,
) -> Result<()> {
    let c = make(nominal)?;
    let out = output_row(&c);
    let harmonics = [2, 0, 1];
    let run = |workers| {
        c.set_osdi_workers(workers);
        batch_with_scalar_parity(&c, &c.harmonic_balance(f0, k)?, &harmonics, (out, GROUND))
    };
    let batch = run(1)?;
    bitwise(&batch, &run(20)?);
    eprintln!("geometry central differences at K={k}");
    for (i, name) in ["n1.w", "n1.l"].iter().enumerate() {
        let delta = nominal[i] * 2e-5;
        let mut hi = nominal;
        let mut lo = nominal;
        hi[i] += delta;
        lo[i] -= delta;
        let plus = make(hi)?.harmonic_balance(f0, k)?;
        let minus = make(lo)?.harmonic_balance(f0, k)?;
        for (j, &h) in harmonics.iter().enumerate() {
            let fd =
                (plus.harmonics[h][out.0] - minus.harmonics[h][out.0]) * (1. / (hi[i] - lo[i]));
            check_point(&batch, j, name, nominal[i], fd);
        }
    }
    Ok(())
}

#[test]
fn pumped_varactor_charge_partials_against_central_hb() -> Result<()> {
    let f0 = 1e6;
    let k = 20;
    // The resistor lets the orbit move with the capacitance. The two pumps
    // exercise the power/log law and its forward tangent respectively.
    for (bias, pump, m) in [(-0.24, 0.19, 1.), (0.32, 0.07, 0.45)] {
        let nominal = [2e-10, 0.8, m];
        let make = |[cjo, vj, m]: [f64; 3]| -> Result<_> {
            let deck = format!(
                "pumped varactor\nV1 in 0 SIN({bias} {pump} 1meg 0 0 28)\nR1 in out 470\n\
                 D1 out 0 dm\n.model dm D(IS=1e-16 CJO={cjo} VJ={vj} M={m} FC=0.25)"
            );
            unsafe { parse_spice_str(&deck, None)?.build_circuit() }
        };
        let c = make(nominal)?;
        let out = c.node("out").unwrap();
        let hs = [1, 2];
        let table = c.hb_sensitivities(&c.harmonic_balance(f0, k)?, &hs, (out, GROUND))?;
        for (i, name) in ["d1.cjo", "d1.vj", "d1.m"].iter().enumerate() {
            let step = nominal[i] * 2e-5;
            let mut hi = nominal;
            let mut lo = nominal;
            hi[i] += step;
            lo[i] -= step;
            let plus = make(hi)?.harmonic_balance(f0, k)?;
            let minus = make(lo)?.harmonic_balance(f0, k)?;
            for (j, &h) in hs.iter().enumerate() {
                let fd =
                    (plus.harmonics[h][out.0] - minus.harmonics[h][out.0]) * (1. / (hi[i] - lo[i]));
                check_point(&table, j, name, nominal[i], fd);
            }
        }
    }
    Ok(())
}

#[test]
fn diffusion_charge_at_second_harmonic_against_central_hb() -> Result<()> {
    // At 2 MHz the diffusion current exceeds the flow current. Read the
    // voltage-source branch to test both quadratures of its distorted current.
    let make = |isat: f64| -> Result<Circuit> {
        let body = format!(
            "driven diode\nV1 a 0 SIN(0.45 0.06 1meg)\nD1 a 0 dm\n.model dm D(IS={isat} TT=2e-7)"
        );
        unsafe { parse_spice_str(&body, None)?.build_circuit() }
    };
    let isat = 1e-12;
    let c = make(isat)?;
    let branch = c.branch("v1").unwrap();
    let hb = c.harmonic_balance(1e6, 20)?;
    let table = c.hb_sensitivity(&hb, 2, (branch, GROUND))?;
    let step = 1e-4 * isat;
    let y = |p| -> Result<Z> { Ok(make(p)?.harmonic_balance(1e6, 20)?.harmonics[2][branch.0]) };
    check(
        &table,
        "d1.is",
        isat,
        (y(isat + step)? - y(isat - step)?) * (1. / (2. * step)),
    );
    assert_eq!(table.points[0].output, hb.harmonics[2][branch.0]);
    let output = (branch, GROUND);
    batch_with_scalar_parity(&c, &hb, &[2, 0, 2], output)?;
    assert!(c.hb_sensitivities(&hb, &[], output).is_err());
    assert!(c
        .hb_sensitivities(&hb, &[1, 21], output)
        .unwrap_err()
        .to_string()
        .contains("--harmonics 21"));
    assert!(c
        .hb_sensitivity(&hb, 0, (Node(hb.harmonics[0].len()), GROUND))
        .is_err());
    Ok(())
}

#[test]
fn pumped_mixer_readout_at_harmonic_k_requires_the_adjoint_sideband() -> Result<()> {
    use zams_solve::{DeviceEval, EvalFlags, EvalPoint, LocalStamp};

    // Iout = Vlo * Vin. A readout at h=1 therefore needs input adjoint
    // components at h=0 and h=2 even though the primal orbit fits in K=1.
    struct Mixer([Node; 3]);
    impl DeviceEval for Mixer {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn hb_voltage_regions(&self, _: &mut Vec<f64>) -> Option<[Node; 2]> {
            Some([self.0[0], GROUND])
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.f[2] = p.x[0] * p.x[1];
            s.jf[6] = p.x[1];
            s.jf[7] = p.x[0];
            EvalFlags::default()
        }
    }
    let build = |vin| -> Result<_> {
        let deck = parse_spice_str(
            &format!("mixer\nVlo lo 0 SIN(0 1 1)\nVin in 0 {vin}\nR1 out 0 2"),
            None,
        )?;
        let mut b = unsafe { deck.circuit_builder()? };
        let pins = ["lo", "in", "out"].map(|s| b.node(s));
        b.device(Box::new(Mixer(pins)));
        Ok((b.build()?, pins[2]))
    };
    let (c, out) = build(0.5)?;
    let err = c
        .hb_sensitivities(&c.harmonic_balance(1., 1)?, &[0, 1], (out, GROUND))
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("adjoint harmonic truncation at K=1, unresolved harmonic 2"),
        "{err}"
    );
    assert!(
        err.to_string().contains("output harmonic 1") && err.to_string().contains("--harmonics 2"),
        "{err}"
    );
    let table = c.hb_sensitivity(&c.harmonic_balance(1., 2)?, 1, (out, GROUND))?;
    let y = |v| -> Result<Z> { Ok(build(v)?.0.harmonic_balance(1., 2)?.harmonics[1][out.0]) };
    check(&table, "vin.dc", 0.5, (y(0.501)? - y(0.499)?) * 500.);
    Ok(())
}
