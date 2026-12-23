//! Independent power-wave, cubic-reflection and charge-conversion oracles.
use std::f64::consts::TAU;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use zams_solve::{linear::Backend, Complex64 as Z, *};

const F0: f64 = 2.;
const K: usize = 4;
const G: f64 = -0.21;
const C: f64 = 0.43;

fn cis(radians: f64) -> Z {
    let (s, c) = radians.sin_cos();
    Z::new(c, s)
}

fn tone(a: Z) -> Result<Source> {
    let degrees = a.im.atan2(a.re).to_degrees() + 90.;
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[0., 2. * a.abs(), F0, 0., 0., degrees],
        1e-3,
        1.,
    )?))
}

fn close(actual: Z, want: Z, tol: f64) {
    assert!(
        (actual - want).abs() <= tol,
        "{actual:?} vs {want:?} (tol {tol:e})"
    );
}

fn reproducible(c: &Circuit, hb: &HarmonicBalance, k: usize, pump: Z) -> Result<Vec<HotPortPoint>> {
    c.set_osdi_workers(1);
    let serial = c.hb_hot_ports(hb, k, pump)?;
    c.set_osdi_workers(20);
    let parallel = c.hb_hot_ports(hb, k, pump)?;
    assert_eq!(serial.len(), hb.harmonics.len() - 1);
    assert_eq!(serial.len(), parallel.len());
    for (a, b) in serial.iter().zip(parallel) {
        for (left, right) in [(&a.s, b.s), (&a.t, b.t), (&a.s0, b.s0), (&a.t0, b.t0)] {
            for (x, y) in left.iter().flatten().zip(right.iter().flatten()) {
                assert_eq!(
                    [x.re.to_bits(), x.im.to_bits()],
                    [y.re.to_bits(), y.im.to_bits()]
                );
            }
        }
    }
    Ok(serial)
}

#[test]
fn differential_asymmetric_linear_two_port_matches_port_sweep() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, q, r] = ["p", "q", "return"].map(|n| b.node(n));
    b.rf_port(p, r, 25., 0.)?;
    b.rf_port(r, q, 75., 0.)?;
    b.resistor(r, GROUND, 11.);
    b.current(r, p, tone(Z::new(-0.03, 0.02))?);
    b.vccs(q, r, p, r, 0.018);
    b.capacitor(q, r, 7e-4);
    b.tline(Tline {
        p1: p,
        n1: r,
        p2: q,
        n2: r,
        z0: 49.,
        td: 0.053,
    })?;
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, K)?;
    let cold = c.port_sweep(&[F0, 3. * F0], &Backend::Sparse)?;
    for (k, cold) in [1, 3].into_iter().zip(cold) {
        assert!((cold.s[1][0] - cold.s[0][1]).abs() > 0.1);
        let points = reproducible(&c, &hb, k, Z::new(0.6, -0.2))?;
        for (idx, point) in points.iter().enumerate() {
            assert_eq!((point.output_harmonic, point.input_harmonic), (idx + 1, k));
            for p in 0..2 {
                for q in 0..2 {
                    let want = if idx + 1 == k {
                        cold.s[p][q]
                    } else {
                        Z::default()
                    };
                    close(point.s[p][q], want, 1e-9);
                    close(point.t[p][q], Z::default(), 1e-9);
                }
            }
        }
        close(points[k - 1].hot_s22(0.91)?, cold.s[1][1], 1e-9);
    }
    Ok(())
}

// Port KCL gives x = 2 Vport - y = Z0 Inorton, so y is the reflected
// wave in voltage units. Its constitutive equation gives y = gx + cx³,
// or y = gx + d(cx³)/dt for the charge fixture, even at finite drive.
struct Reflector {
    nodes: [Node; 2],
    charge: bool,
    evaluations: Arc<AtomicUsize>,
}

impl DeviceEval for Reflector {
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        !self.charge
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.charge
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, point: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        self.evaluations.fetch_add(1, Ordering::Relaxed);
        let x = 2. * point.x[0] - point.x[1];
        let (value, jac) = if self.charge {
            (&mut s.q, &mut s.jq)
        } else {
            (&mut s.f, &mut s.jf)
        };
        value[1] = -C * x.powi(3);
        jac[2] = -6. * C * x * x;
        jac[3] = 3. * C * x * x;
        EvalFlags::default()
    }
}

fn reflector(a: Z, charge: bool) -> Result<(Circuit, Node)> {
    counted_reflector(a, charge, Arc::default())
}

fn counted_reflector(a: Z, charge: bool, evaluations: Arc<AtomicUsize>) -> Result<(Circuit, Node)> {
    let mut b = CircuitBuilder::new();
    let [other, p, y] = ["port1", "port2", "reflected"].map(|n| b.node(n));
    b.rf_port(other, GROUND, 25., 0.)?;
    b.rf_port(p, GROUND, 75., 0.)?;
    b.vccs(p, GROUND, p, y, 1. / 75.);
    b.current(GROUND, p, tone(a * (1. / 75.))?);
    b.resistor(y, GROUND, 1.);
    b.vccs(y, GROUND, p, GROUND, -2. * G);
    b.vccs(y, GROUND, y, GROUND, G);
    b.device(Box::new(Reflector {
        nodes: [p, y],
        charge,
        evaluations,
    }));
    Ok((b.build()?, p))
}

#[test]
fn cubic_mixer_and_withheld_probe_phase() -> Result<()> {
    let phi = 37_f64.to_radians();
    for degrees in [-24_f64, 63.] {
        let unit = cis(degrees.to_radians());
        let a = unit * 0.35;
        let (c, port) = reflector(a, false)?;
        let hb = c.harmonic_balance(F0, K)?;
        let points = reproducible(&c, &hb, 1, a)?;
        let gain = Z::new(G + 6. * C * a.abs().powi(2), 0.);
        let mixing = a * a * (3. * C);
        close(points[0].s[1][1], gain, 1e-8);
        close(points[0].t[1][1], mixing, 1e-8);
        close(points[0].t0[1][1], Z::new(mixing.abs(), 0.), 1e-8);
        close(points[2].s[1][1], mixing, 1e-8);
        close(points[2].s0[1][1], Z::new(mixing.abs(), 0.), 1e-8);

        // Two fresh, fully driven HB solutions at an unused probe phase.
        // Extract the incremental reflected voltage from the terminal voltage.
        let delta = unit * cis(phi) * 1e-5;
        let voltage = |amp| -> Result<Z> {
            Ok(reflector(amp, false)?.0.harmonic_balance(F0, K)?.harmonics[1][port.0])
        };
        let reflected = (voltage(a + delta)? - voltage(a - delta)?) / delta - Z::new(1., 0.);
        close(points[0].hot_s22(phi)?, reflected, 1e-8);
    }
    Ok(())
}

#[test]
fn nonlinear_charge_mixing_uses_output_harmonic_frequency() -> Result<()> {
    let a = Z::new(0.17, -0.23);
    let (c, _) = reflector(a, true)?;
    let hb = c.harmonic_balance(F0, K)?;
    let points = reproducible(&c, &hb, 1, a)?;
    let jw = Z::new(0., TAU * F0);
    let mixing = a * a * (3. * C);
    close(points[0].t[1][1], jw * mixing, 1e-8);
    close(
        points[0].s[1][1],
        Z::new(G, 0.) + jw * (6. * C * a.abs().powi(2)),
        1e-8,
    );
    close(points[2].s[1][1], jw * 3. * mixing, 1e-8);
    close(points[2].t[1][1], Z::default(), 1e-8);
    // Exciting harmonic 3 also produces harmonic 5 in this cubic mixer.
    let err = c.hb_hot_ports(&hb, 3, a).unwrap_err();
    assert!(err.to_string().contains("tangent harmonic truncation"));
    let down = c.hb_hot_ports(&c.harmonic_balance(F0, 5)?, 3, a)?;
    close(down[0].s[1][1], jw * mixing.conj(), 1e-8);
    Ok(())
}

fn rc_two_port() -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [p, q] = ["p", "q"].map(|name| b.node(name));
    b.rf_port(p, GROUND, 25., 0.)?;
    b.rf_port(GROUND, q, 75., 0.)?;
    b.resistor(p, q, 51.);
    b.capacitor(q, GROUND, 1.7e-3);
    b.current(GROUND, p, tone(Z::new(0.01, 0.02))?);
    b.build()
}

#[test]
fn offset_rc_two_port_matches_both_signed_sweeps() -> Result<()> {
    let c = rc_two_port()?;
    let hb = c.harmonic_balance(F0, 1)?;
    let offset = 0.37;
    let frequencies = [F0 + offset, F0 - offset];
    let cold = c.port_sweep(&frequencies, &Backend::Sparse)?;
    let mut reference = None;
    for workers in [1, 3, 7, 13, 20] {
        c.set_osdi_workers(workers);
        let point = c.hb_sp(&hb, offset)?;
        assert_eq!([point.signal_hz, point.image_hz], frequencies);
        assert_eq!(point.s.len(), 4);
        for (r, row) in point.s.iter().enumerate() {
            assert_eq!(row.len(), 4);
            for (col, &v) in row.iter().enumerate() {
                let want = match (r / 2, col / 2) {
                    (0, 0) => cold[0].s[r][col],
                    (1, 1) => cold[1].s[r - 2][col - 2].conj(),
                    _ => Z::default(),
                };
                close(v, want, 1e-11);
            }
        }
        let bits: Vec<_> = point
            .s
            .iter()
            .flatten()
            .map(|z| [z.re.to_bits(), z.im.to_bits()])
            .collect();
        assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
    }
    for invalid in [0., -offset, f64::NAN, 0.5 * F0, F0] {
        assert!(c.hb_sp(&hb, invalid).is_err());
    }
    for unresolved in [f64::EPSILON * F0, (0.5 * F0).next_down()] {
        assert!(c
            .hb_sp(&hb, unresolved)
            .unwrap_err()
            .to_string()
            .contains("aliasing"));
    }
    Ok(())
}

#[test]
fn full_band_lti_limit_including_complex_baseband() -> Result<()> {
    let c = rc_two_port()?;
    let hb = c.harmonic_balance(F0, 2)?;
    let offset = 0.37;
    let indices = [2, -1, 0, -2, 1];
    let hz = indices.map(|m| f64::from(m) * F0 + offset);
    let cold = c.port_sweep(&hz.map(f64::abs), &Backend::Sparse)?;
    let point = c.hb_sp_full(&hb, offset, &indices)?;
    assert_eq!(point.bands.len(), indices.len());
    assert_eq!(point.s.len(), 2 * indices.len());
    assert!(cold[2].s[1][1].im.abs() > 0.01);
    let mut worst = 0.0_f64;
    for (i, band) in point.bands.iter().enumerate() {
        assert_eq!((band.m, band.signed_hz), (indices[i], hz[i]));
        for p in 0..2 {
            let row = &point.s[2 * i + p];
            assert_eq!(row.len(), 2 * indices.len());
            for (col, &gain) in row.iter().enumerate() {
                let s = cold[i].s[p][col % 2];
                let expected = if col / 2 != i {
                    Z::default()
                } else if indices[i] < 0 {
                    s.conj()
                } else {
                    s
                };
                close(gain, expected, 1e-9);
                worst = worst.max((gain - expected).abs());
            }
        }
    }
    eprintln!("Maximum full-band LTI error {worst:e}");
    for invalid in [
        &[][..],
        &[0, 0],
        &[1, 0, 1],
        &[3],
        &[-3],
        &[i32::MIN],
        &[i32::MAX],
    ] {
        assert!(c.hb_sp_full(&hb, offset, invalid).is_err(), "{invalid:?}");
    }
    Ok(())
}

#[test]
fn pumped_lossless_varactors_obey_manley_rowe() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("port");
    b.rf_port(p, GROUND, 1., 0.)?;
    // Opposite pump voltages cancel the large-signal current at the port.
    // Q(v) = C0*v + beta*v^3 gives an incremental capacitance with only
    // DC and +/-2 pump harmonics, so even sidebands mix only with even ones.
    for (name, sign) in [("pump+", 1.), ("pump-", -1.)] {
        let pump = b.node(name);
        b.voltage(pump, GROUND, tone(Z::new(0.4, 0.3) * sign)?);
        b.nonlinear_capacitor(NonlinearCapacitor::new(p, pump, 0.01, 0.02));
    }
    let offset = 0.37;
    // Lossless series-LC shunts short the first omitted even sidebands.
    // This closes {-2, 0, 2} for every input column, including the edge drives.
    for (name, m) in [("trap-", -4), ("trap+", 4)] {
        let tap = b.node(name);
        let omega = TAU * (f64::from(m) * F0 + offset);
        b.inductor(p, tap, 1.);
        b.capacitor(tap, GROUND, 1. / omega.powi(2));
    }
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 4)?;
    let indices = [-2, 0, 2];
    let point = c.hb_sp_full(&hb, offset, &indices)?;
    let plan = c.hb_sp_plan(&hb)?;
    let selected = plan.sweep_rows(&[offset], &indices, &[2, 0])?;
    for (row, expected) in selected[0].s.iter().zip([&point.s[2], &point.s[0]]) {
        for (&a, &b) in row.iter().zip(expected) {
            close(a, b, 1e-9);
        }
    }
    assert!(point.s[0][1].abs() > 0.01 && point.s[2][1].abs() > 0.01);
    // S^H W S = W, with signed photon-flux weights W_mm = 1/(df + m*f0).
    let weights = indices.map(|m| 1. / (offset + f64::from(m) * F0));
    let mut worst = 0.0_f64;
    for (i, &weight) in weights.iter().enumerate() {
        for j in 0..indices.len() {
            let mut flux = Z::default();
            for (row, w) in point.s.iter().zip(weights) {
                flux += row[i].conj() * row[j] * w;
            }
            let expected = Z::new(if i == j { weight } else { 0. }, 0.);
            close(flux, expected, 1e-9);
            worst = worst.max((flux - expected).abs());
        }
    }
    eprintln!("Maximum Manley-Rowe matrix residual {worst:e}");
    // Even when only the IF is requested, both converted bands load it.
    let baseband = c.hb_sp_full(&hb, offset, &[0])?;
    assert_eq!(baseband.s, vec![vec![point.s[1][1]]]);
    Ok(())
}

#[test]
fn offset_mixer_uses_pump_phase_and_signed_output_frequency() -> Result<()> {
    let a = Z::new(0.17, -0.23);
    let mixing = a * a * (3. * C);
    let direct = Z::new(6. * C * a.abs().powi(2), 0.);
    let offset = 0.41;
    for charge in [false, true] {
        let (c, _) = reflector(a, charge)?;
        let hb = c.harmonic_balance(F0, K)?;
        let point = c.hb_sp(&hb, offset)?;
        for (row, other, hz, cross) in [
            (1, 3, F0 + offset, mixing),
            (3, 1, offset - F0, mixing.conj()),
        ] {
            let weight = if charge {
                Z::new(0., TAU * hz)
            } else {
                Z::new(1., 0.)
            };
            close(point.s[row][row], Z::new(G, 0.) + weight * direct, 1e-8);
            close(point.s[row][other], weight * cross, 1e-8);
        }

        let indices = [0, -2, -1, 2, 1];
        let full = c.hb_sp_full(&hb, offset, &indices)?;
        // The two ports of +1 and then -1 in legacy order.
        let legacy_rows = [8, 9, 4, 5];
        for (i, &r) in legacy_rows.iter().enumerate() {
            for (j, &col) in legacy_rows.iter().enumerate() {
                let v = point.s[i][j];
                let w = full.s[r][col];
                assert_eq!(
                    [v.re.to_bits(), v.im.to_bits()],
                    [w.re.to_bits(), w.im.to_bits()]
                );
            }
        }
        for (i, &m) in indices.iter().enumerate() {
            let hz = f64::from(m) * F0 + offset;
            let weight = if charge {
                Z::new(0., TAU * hz)
            } else {
                Z::new(1., 0.)
            };
            for (j, &n) in indices.iter().enumerate() {
                let expected = match m - n {
                    0 => Z::new(G, 0.) + weight * direct,
                    2 => weight * mixing,
                    -2 => weight * mixing.conj(),
                    _ => Z::default(),
                };
                close(full.s[2 * i + 1][2 * j + 1], expected, 1e-9);
            }
        }
        // A drive at +3 also generates +5, outside this K=4 solve.
        let err = c.hb_sp_full(&hb, offset, &[3]).unwrap_err();
        assert!(
            err.to_string().contains("tangent harmonic truncation"),
            "{err}"
        );
    }
    Ok(())
}

fn matrix_bits(s: &[Vec<Z>]) -> Vec<Vec<[u64; 2]>> {
    s.iter()
        .map(|row| {
            row.iter()
                .map(|z| [z.re.to_bits(), z.im.to_bits()])
                .collect()
        })
        .collect()
}

#[test]
fn multi_offset_plan_reuses_one_preparation_with_bit_exact_scattering() -> Result<()> {
    let offsets = [0.41, 0.125, 0.73, 0.41];
    let sidebands = [0, -2, 1, -1];
    let evaluations = Arc::<AtomicUsize>::default();
    let (c, _) = counted_reflector(Z::new(0.17, -0.23), true, evaluations.clone())?;
    let mut serial = None;
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(F0, K)?;
        evaluations.store(0, Ordering::Relaxed);
        let plan = c.hb_sp_plan(&orbit)?;
        let preparation = evaluations.swap(0, Ordering::Relaxed);
        assert!(preparation > 0);
        let full = plan.sweep_full(&offsets, &sidebands)?;
        let pair = plan.sweep(&offsets)?;
        assert_eq!(evaluations.load(Ordering::Relaxed), 0);
        assert_eq!(full.len(), offsets.len());
        assert_eq!(pair.len(), offsets.len());
        let mut bits = Vec::new();
        for ((&hz, full), pair) in offsets.iter().zip(full).zip(pair) {
            let reference = c.hb_sp_full(&orbit, hz, &sidebands)?;
            assert_eq!(full.bands.len(), sidebands.len());
            for ((actual, expected), &m) in full.bands.iter().zip(reference.bands).zip(&sidebands) {
                assert_eq!(
                    (actual.m, actual.signed_hz.to_bits()),
                    (m, expected.signed_hz.to_bits())
                );
            }
            let full_bits = matrix_bits(&full.s);
            assert_eq!(full_bits, matrix_bits(&reference.s));
            let reference = c.hb_sp(&orbit, hz)?;
            assert_eq!(pair.signal_hz.to_bits(), reference.signal_hz.to_bits());
            assert_eq!(pair.image_hz.to_bits(), reference.image_hz.to_bits());
            let pair_bits = matrix_bits(&pair.s);
            assert_eq!(pair_bits, matrix_bits(&reference.s));
            bits.push((full_bits, pair_bits));
        }
        let repeated = evaluations.load(Ordering::Relaxed);
        assert_eq!(repeated, 2 * offsets.len() * preparation);
        eprintln!("{workers} workers: {preparation} device evaluations for the plan, {repeated} for the individual solves");
        assert_eq!(serial.get_or_insert_with(|| bits.clone()), &bits);
    }
    Ok(())
}

#[test]
fn plan_checks_offsets_selection_output_size_and_omitted_bands() -> Result<()> {
    let (c, _) = reflector(Z::new(0.17, -0.23), true)?;
    let orbit = c.harmonic_balance(F0, K)?;
    let plan = c.hb_sp_plan(&orbit)?;
    assert!(plan.sweep(&[])?.is_empty());
    for hz in [0., F0 / 2., f64::NAN, f64::EPSILON * F0] {
        let scalar = c.hb_sp(&orbit, hz).unwrap_err();
        assert_eq!(
            plan.sweep(&[0.2, hz]).unwrap_err().to_string(),
            scalar.to_string()
        );
    }
    for bands in [&[][..], &[0, 0], &[5], &[3]] {
        let scalar = c.hb_sp_full(&orbit, 0.2, bands).unwrap_err();
        assert_eq!(
            plan.sweep_full(&[0.2], bands).unwrap_err().to_string(),
            scalar.to_string()
        );
    }
    let err = plan
        .sweep_full(&vec![0.2; 100_000], &[-2, -1, 0, 1, 2])
        .unwrap_err();
    assert!(
        err.to_string().contains("output exceeds memory limit"),
        "{err}"
    );
    assert_eq!(plan.sweep(&[0.2])?.len(), 1);
    Ok(())
}

#[test]
fn narrow_switched_shunt_cannot_disappear_between_verification_grids() -> Result<()> {
    struct Shunt {
        nodes: [Node; 2],
        limits: [f64; 2],
        declared: bool,
    }
    impl DeviceEval for Shunt {
        fn nodes(&self) -> &[Node] {
            &self.nodes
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
        fn hb_voltage_regions(&self, knots: &mut Vec<f64>) -> Option<[Node; 2]> {
            if !self.declared {
                return None;
            }
            knots.extend(self.limits);
            Some([self.nodes[0], GROUND])
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            if self.limits[0] < p.x[0] && p.x[0] < self.limits[1] {
                s.f[1] = p.x[1];
                s.jf[3] = 1.;
            }
            EvalFlags::default()
        }
    }
    for (limits, declared) in [
        ([-1.1, -0.9995], false),
        ([-0.9998, -0.9996], true),
        ([-0.9998, -0.9996], false),
        ([2., 3.], true),
    ] {
        let mut b = CircuitBuilder::new();
        let [p, u] = ["pump", "probe"].map(|name| b.node(name));
        b.voltage(p, GROUND, tone(Z::new(0.5, 0.))?);
        b.rf_port(u, GROUND, 1., 0.)?;
        b.resistor(u, GROUND, 1.);
        b.device(Box::new(Shunt {
            nodes: [p, u],
            limits,
            declared,
        }));
        let c = b.build()?;
        let orbit = c.harmonic_balance(F0, 1)?;
        // The matched one-ohm load reflects -1/3 during conduction.
        // The diagonal signal coefficient is its phase average.
        let expected = (limits[1].clamp(-1., 1.).acos() - limits[0].clamp(-1., 1.).acos())
            / (3. * std::f64::consts::PI);
        if limits[0] > 1. {
            close(c.hb_sp(&orbit, F0 / 4.)?.s[0][0], Z::default(), 1e-8);
            continue;
        }
        assert!(expected < -1e-4);
        match c.hb_sp(&orbit, F0 / 4.) {
            Ok(point) => close(point.s[0][0], Z::new(expected, 0.), 1e-8),
            Err(e) => assert!(e.to_string().contains("unresolved HB tangent"), "{e}"),
        }
    }
    Ok(())
}
