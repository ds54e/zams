use super::{circuit, lti::prepare_sweep, Backend, Flags, LoadedDeck, Result, Table};
use crate::scaled::{scale, Scaled};
use crate::touchstone::Encoding;
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};
use zams_solve::{Complex64 as Z, Node, PortPoint, Source, GROUND};

pub(super) const HELP: &str = "Sweep differential power-wave ports at the deck's DC bias.
  --p1db or --ip3 F2 selects a large-signal power sweep (see zams rf --help).
  P1 p n [port=1] [z0=50] [dc=0]     SPICE port, numbered from 1
  .sp LIN|DEC|OCT count start stop [0|1]   Sweep, optional two-port noise reporting (default 1)
  P1 (p n) port num=1 r=50 dc=0       Spectre port
  analysis sp start=1M stop=1G dec=5  Spectre frequency sweep
  --start HZ [--stop HZ --points N --scale lin|log]  Override the card
  --mixed-mode          Include differential/common waves for adjacent pairs in port order
  --touchstone FILE.sNp               Write network data for a single deck point
  --touchstone-format RI|MA|DB        Rectangular (default), magnitude or dB with degrees
Two-port noise figures use port 1 as input, matched terminations and T0=290 K.
Rn is in ohms. Gamma_opt uses rectangular coordinates. Undefined values are NaN in CSV
and null in JSON. For a noiseless DUT with forward gain, Gamma_opt is reported as zero.";

const KT0: f64 = 1.380649e-23 * 290.0;

fn conj(v: Z) -> Z {
    Z::new(v.re, -v.im)
}
// a*b - |z|². Near cancellation, subtract the larger square first so
// the leading products cancel exactly, then restore their FMA residuals.
fn product_minus_norm(a: f64, b: f64, z: Z) -> f64 {
    let (x, y) = if z.re.abs() >= z.im.abs() {
        (z.re, z.im)
    } else {
        (z.im, z.re)
    };
    let (ab, xx, yy) = (a * b, x * x, y * y);
    let leading = (ab - xx) - yy;
    if !leading.is_finite() {
        return leading;
    }
    leading + ((a.mul_add(b, -ab) - x.mul_add(x, -xx)) - y.mul_add(y, -yy))
}

fn complement(z: Z) -> f64 {
    product_minus_norm(1., 1., z)
}

fn stability(p: &PortPoint) -> [f64; 4] {
    let (s11, s12, s21, s22) = (p.s[0][0], p.s[0][1], p.s[1][0], p.s[1][1]);
    let product = s12 * s21;
    let delta = s11 * s22 - product;
    let feedback = product.abs();
    let (in_margin, out_margin) = (complement(s11), complement(s22));
    // Expand |S11 S22 - S12 S21|² and factor the reflection terms
    // before rounding. Near unit reflection their product can be tiny.
    let (reverse, forward) = (s12.abs(), s21.abs());
    let k = if reverse == 0. || forward == 0. {
        in_margin * out_margin / 0.
    } else {
        // Preserve both the magnitude and direction of subnormal feedback.
        let magnitude = Scaled::new(reverse).mul(Scaled::new(forward));
        let unit_feedback =
            Z::new(s12.re / reverse, s12.im / reverse) * Z::new(s21.re / forward, s21.im / forward);
        let coupling = (s11 * s22 * conj(unit_feedback)).re;
        let margin = Scaled::new(in_margin).mul(Scaled::new(out_margin));
        margin.div(magnitude).mul(Scaled::new(0.5)).value() + (0.5 * magnitude.value() - coupling)
    };
    let stability_ratio = |margin: f64, residual: Z| {
        // Nonzero transmission in both directions makes the denominator positive,
        // even when the feedback product underflows at unit reflection.
        if margin == 0. && reverse != 0. && forward != 0. {
            0.
        } else {
            margin / (residual.abs() + feedback)
        }
    };
    let mu = stability_ratio(in_margin, s22 - conj(s11) * delta);
    let mu_prime = stability_ratio(out_margin, s11 - conj(s22) * delta);
    [k, delta.abs(), mu, mu_prime]
}

fn noise(p: &PortPoint, z0: f64) -> [f64; 5] {
    let (s11, s21) = (p.s[0][0], p.s[1][0]);
    if s21 == Z::default() {
        return [f64::NAN; 5];
    }
    // Refer the covariance to the input before optimizing. Keep a binary
    // exponent for each entry so even an unrepresentable forward power gain
    // cancels without losing the input-port noise.
    let kt = Scaled::new(KT0);
    let magnitude = s21.abs();
    let gain = Scaled::new(magnitude);
    let input = Scaled::new(p.c_b[0][0].re).div(kt);
    let matched = Scaled::new(p.c_b[1][1].re).div(kt).div(gain).div(gain);
    let c12 = p.c_b[0][1];
    let cross_re = Scaled::new(c12.re).div(kt).div(gain);
    let cross_im = Scaled::new(c12.im).div(kt).div(gain);
    let exponent = Scaled::common_exponent(&[input, matched, cross_re, cross_im]);
    let a = matched.relative_to(exponent);
    let unit = Z::new(s21.re / magnitude, s21.im / magnitude);
    let cross = unit
        * Z::new(
            cross_re.relative_to(exponent),
            cross_im.relative_to(exponent),
        );
    let b = cross - s11 * a;

    // The minimum excess noise is the nonnegative root of
    // f² - 2 h f - det(C) = 0. Compute h without subtracting the
    // nearly equal reflected and incident powers. The source reflection
    // transformation preserves det(C).
    let reflection = conj(s11) * unit;
    let projected = cross_re
        .mul(Scaled::new(reflection.re))
        .add(cross_im.mul(Scaled::new(-reflection.im)));
    // h and the determinant can be many orders smaller than the matched
    // noise at unit reflection. Normalize the quadratic independently.
    let h = matched
        .mul(Scaled::new(complement(s11)))
        .mul(Scaled::new(0.5))
        .add(projected)
        .add(input.mul(Scaled::new(-0.5)));
    let det = covariance_determinant(p)
        .div(kt)
        .div(kt)
        .div(gain)
        .div(gain);
    let root_det = Scaled {
        mantissa: scale(det.mantissa, det.exponent.rem_euclid(2)).sqrt(),
        exponent: det.exponent.div_euclid(2),
    };
    let root_exponent = Scaled::common_exponent(&[h, root_det]);
    let half_trace = h.relative_to(root_exponent);
    let radius = half_trace.hypot(root_det.relative_to(root_exponent));
    let large_root = Scaled::from_parts(half_trace.abs() + radius, root_exponent);
    let small_root = if large_root.mantissa == 0. {
        Scaled::default()
    } else {
        det.div(large_root)
    };
    let (min_excess, other_root) = if half_trace < 0. {
        (small_root, large_root)
    } else {
        (large_root, small_root)
    };
    let q = a + other_root.relative_to(exponent);
    let opt = if q > 0. {
        Z::new(-b.re / q, b.im / q)
    } else {
        Z::default()
    };

    let noise_db = |x: Scaled| {
        let ratio = x.value();
        let log = if ratio.is_infinite() {
            x.mantissa.ln() + f64::from(x.exponent) * std::f64::consts::LN_2
        } else {
            ratio.ln_1p()
        };
        (10. / std::f64::consts::LN_10) * log
    };
    // At g=-1 the resistance numerator is (|A*(1+S11)-B|² + det)/A.
    // Give this difference its own scale: 1+S11 can vanish while the
    // uncorrelated input noise still makes a finite contribution.
    let resistance = if matched.mantissa == 0. {
        input
    } else {
        let real = matched.mul(Scaled::new(1. + s11.re));
        let imag = matched.mul(Scaled::new(s11.im));
        let exponent = Scaled::common_exponent(&[real, imag, cross_re, cross_im]);
        let output = Z::new(real.relative_to(exponent), imag.relative_to(exponent));
        let coupled = unit
            * Z::new(
                cross_re.relative_to(exponent),
                cross_im.relative_to(exponent),
            );
        let difference = Scaled::from_parts((output - coupled).abs(), exponent);
        difference.mul(difference).add(det).div(matched)
    };
    let rn = resistance
        .mul(Scaled::new(z0))
        .mul(Scaled::new(0.25))
        .value();
    [noise_db(matched), noise_db(min_excess), rn, opt.re, opt.im]
}

// Scale the diagonal product and squared cross covariance together. Keep
// product residuals because a fully correlated pair has zero determinant.
fn covariance_determinant(p: &PortPoint) -> Scaled {
    let u = Scaled::new(p.c_b[0][0].re);
    let v = Scaled::new(p.c_b[1][1].re);
    if u.mantissa == 0. || v.mantissa == 0. {
        return Scaled::default();
    }
    let exponent = u.exponent + v.exponent;
    let half = exponent.div_euclid(2);
    let cross = p.c_b[0][1];
    let re = scale(cross.re, -half);
    let im = scale(cross.im, -half);
    let diag = scale(u.mantissa, exponent.rem_euclid(2));
    Scaled::from_parts(
        product_minus_norm(diag, v.mantissa, Z::new(re, im)).max(0.),
        2 * half,
    )
}

fn write_touchstone(
    mut out: impl Write,
    points: &[PortPoint],
    encoding: Encoding,
    z0: f64,
) -> Result<()> {
    writeln!(out, "# HZ S {} R {z0}", encoding.name())?;
    for p in points {
        write!(out, "{:e}", p.frequency_hz)?;
        if p.s.len() == 2 {
            // The legacy two-port exception is S11 S21 S12 S22.
            for z in [p.s[0][0], p.s[1][0], p.s[0][1], p.s[1][1]] {
                let (a, b) = encoding.pair(z);
                write!(out, " {a:e} {b:e}")?;
            }
            writeln!(out)?;
        } else {
            for row in &p.s {
                for chunk in row.chunks(4) {
                    for &z in chunk {
                        let (a, b) = encoding.pair(z);
                        write!(out, " {a:e} {b:e}")?;
                    }
                    writeln!(out)?;
                }
            }
        }
    }
    Ok(out.flush()?)
}

// A unit Norton test current drives each input in turn. The named AC drive
// suppresses all deck AC phasors and needs no noise models or noise adjoints.
fn scattering(deck: &LoadedDeck, grid: &[f64], workers: usize) -> Result<Vec<PortPoint>> {
    if grid.iter().any(|&hz| !hz.is_finite() || hz <= 0.) {
        return Err("SP requires positive finite frequencies".into());
    }
    let mut builder = deck.builder()?;
    let mut ports = Vec::new();
    for (i, port) in deck.rf.analyzed_ports().iter().enumerate() {
        let [p, n] = port.pins.each_ref().map(|s| builder.node(s));
        let name = format!(" SP drive {i}"); // Outside the netlist identifier grammar.
        builder.named_current(&name, n, p, Source::Dc(0.), Z::default())?;
        ports.push((name, p, n, port.z0.sqrt()));
    }
    let c = deck.finish_circuit(builder)?;
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    let mut points: Vec<_> = grid
        .iter()
        .map(|&frequency_hz| PortPoint {
            frequency_hz,
            s: vec![vec![Z::default(); ports.len()]; ports.len()],
            y: None,
            z: None,
            c_b: vec![],
            c_y: None,
        })
        .collect();
    for (j, (name, _, _, root)) in ports.iter().enumerate() {
        let column = c.map_ac_frequencies(grid, Some(name), workers, &Backend::Auto, |point| {
            let voltage = |node: Node| {
                if node == GROUND {
                    Z::default()
                } else {
                    point.x[node.0]
                }
            };
            ports
                .iter()
                .enumerate()
                .map(|(i, &(_, p, n, out_root))| {
                    let v = (voltage(p) - voltage(n)) * root.recip() * out_root.recip();
                    v - (Z::new(f64::from(i == j), 0.) - v)
                })
                .collect::<Vec<_>>()
        })?;
        for (point, column) in points.iter_mut().zip(column) {
            for (row, s) in point.s.iter_mut().zip(column) {
                if !s.is_finite() {
                    return Err(format!(
                        "non-finite RF port response at {} Hz",
                        point.frequency_hz
                    )
                    .into());
                }
                row[j] = s;
            }
        }
    }
    Ok(points)
}

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let grid = prepare_sweep(deck, "sp", flags)?;
    let ports = deck.rf.analyzed_ports();
    let first = ports.first().ok_or("SP requires at least one RF port")?;
    let path = flags.get("--touchstone").map(Path::new);
    let encoding = Encoding::parse(
        flags
            .get("--touchstone-format")
            .map(String::as_str)
            .unwrap_or("RI"),
    )?;
    if flags.contains_key("--touchstone-format") && path.is_none() {
        return Err("--touchstone-format requires --touchstone FILE.sNp".into());
    }
    let n = ports.len();
    if let Some(path) = path {
        let ext = format!("s{n}p");
        if !path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case(&ext))
        {
            return Err(format!("expected .{ext} output for {n} ports").into());
        }
        if ports.iter().any(|p| p.z0 != first.z0) {
            return Err("Touchstone v1 requires a common reference impedance".into());
        }
        if path.canonicalize().is_ok_and(|p| deck.inputs.contains(&p)) {
            return Err("Touchstone output is also a deck input".into());
        }
    }
    let mixed = deck.rf.mixed_mode || flags.contains_key("--mixed-mode");
    let (pairs, unpaired) = ports.as_chunks::<2>();
    if mixed && (!unpaired.is_empty() || pairs.iter().any(|[a, b]| a.z0 != b.z0)) {
        return Err("mixed-mode SP requires adjacent pairs with equal reference impedances within each pair".into());
    }
    let report_noise = n == 2 && deck.rf.noise.unwrap_or(true);
    let points = if report_noise {
        let c = circuit(deck)?;
        deck.resistances(&c)?.check_implicit_dc(&c)?;
        c.port_sweep_with_workers(&grid, workers, &Backend::Auto)?
    } else {
        scattering(deck, &grid, workers)?
    };
    let mut columns = vec!["frequency_hz".to_owned()];
    for i in 1..=n {
        for j in 1..=n {
            let name = if n > 9 {
                format!("s{i}_{j}")
            } else {
                format!("s{i}{j}")
            };
            columns.extend([format!("{name}_re"), format!("{name}_im")]);
        }
    }
    // Use the same row definitions for the M S M^T labels and values.
    // M has two entries per row, (1, sign)/sqrt(2).
    let mut modes = Vec::new();
    if mixed {
        for (label, sign) in [('d', -1.), ('c', 1.)] {
            for port in (0..n).step_by(2) {
                modes.push((port, label, sign));
            }
        }
    }
    for &(i, out, _) in &modes {
        for &(j, input, _) in &modes {
            let separator = if n / 2 > 9 { "_" } else { "" };
            let name = format!("s{out}{input}{}{separator}{}", i / 2 + 1, j / 2 + 1);
            columns.extend([format!("{name}_re"), format!("{name}_im")]);
        }
    }
    if report_noise {
        columns.extend(
            [
                "nf_db",
                "nfmin_db",
                "rn_ohm",
                "gamma_opt_re",
                "gamma_opt_im",
            ]
            .map(String::from),
        );
    }
    if n == 2 {
        columns.extend(["k", "delta_mag", "mu", "mu_prime"].map(String::from));
    }
    table.columns(columns)?;
    for point in &points {
        let mut row = vec![point.frequency_hz];
        for z in point.s.iter().flatten() {
            row.extend([z.re, z.im]);
        }
        for &(i, _, out) in &modes {
            for &(j, _, input) in &modes {
                let top = point.s[i][j] + point.s[i][j + 1] * input;
                let bottom = point.s[i + 1][j] + point.s[i + 1][j + 1] * input;
                let z = (top + bottom * out) * 0.5;
                row.extend([z.re, z.im]);
            }
        }
        if report_noise {
            row.extend(noise(point, first.z0));
        }
        if n == 2 {
            row.extend(stability(point));
        }
        table.row(
            &row.into_iter()
                .map(|v| {
                    if table.json && !v.is_finite() {
                        "null".into()
                    } else {
                        v.to_string()
                    }
                })
                .collect::<Vec<_>>()
                .join(","),
        );
    }
    if let Some(path) = path {
        let stage = crate::Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
        let tmp = stage.0.join("network");
        write_touchstone(
            BufWriter::new(File::create(&tmp)?),
            &points,
            encoding,
            first.z0,
        )?;
        std::fs::rename(tmp, path)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_port() -> PortPoint {
        PortPoint {
            frequency_hz: 1e6,
            s: vec![vec![Z::default(); 2]; 2],
            y: None,
            z: None,
            c_b: vec![vec![Z::default(); 2]; 2],
            c_y: None,
        }
    }

    #[test]
    fn unit_reflections_with_underflowed_feedback_have_zero_stability_factors() {
        let mut point = two_port();
        point.s[0][0].re = -1.;
        point.s[1][1].re = 1.;
        point.s[0][1].re = 1e-200;
        point.s[1][0].re = 1e-200;
        assert_eq!(stability(&point), [1., 1., 0., 0.]);

        point.s[0][1].re = 0.;
        let [_, _, mu, mu_prime] = stability(&point);
        assert!(mu.is_nan() && mu_prime.is_nan());
    }

    #[test]
    fn rollett_near_unit_reflections_retains_margin_product() {
        let mut p = two_port();
        let eps = 2_f64.powi(-30);
        let r = 1. - eps;
        p.s[0][0].re = r;
        p.s[1][1].im = r;
        p.s[1][0].re = 1.;
        p.s[0][1].re = eps * eps;
        // The reflection and feedback products are in quadrature.
        let expected = 0.5 * ((2. - eps).powi(2) + eps * eps);
        assert_eq!(stability(&p)[0], expected);
    }

    #[test]
    fn output_noise_near_unit_reflection_retains_minimum_figure() {
        let mut p = two_port();
        let eps = 2_f64.powi(-30);
        p.s[0][0].im = 1. - eps;
        p.s[1][0].re = 1.;
        p.c_b[1][1].re = KT0;
        let [_, min_db, _, re, im] = noise(&p, 50.);
        let expected = (10. / std::f64::consts::LN_10) * (eps * (2. - eps)).ln_1p();
        assert!((min_db / expected - 1.).abs() <= 2. * f64::EPSILON);
        assert_eq!((re, im), (0., -(1. - eps)));
    }

    #[test]
    fn deep_isolation_preserves_input_noise_and_correlated_optimum() {
        let mut p = two_port();
        p.s[1][0].re = 1e-200;
        p.c_b[0][0].re = KT0;
        assert_eq!(noise(&p, 50.), [0., 0., 12.5, 0., 0.]);

        p.s[0][0].re = -1.;
        p.c_b[1][1].re = KT0;
        assert_eq!(noise(&p, 50.)[2], 12.5);

        // Scale only the output wave (including the cross covariance).
        // This leaves every input-referred noise parameter invariant.
        p.s[1][0].re = 1.;
        p.s[0][0].re = -0.25;
        p.c_b[0][0].re = 2_f64.powi(100);
        p.c_b[0][1].im = 2_f64.powi(98);
        p.c_b[1][1].re = 2_f64.powi(100);
        let expected = noise(&p, 50.);
        p.s[1][0].re = 2_f64.powi(-550);
        p.c_b[0][1].im = 2_f64.powi(-452);
        p.c_b[1][1].re = 2_f64.powi(-1000);
        assert_eq!(noise(&p, 50.), expected);
    }

    #[test]
    fn deep_isolation_preserves_representable_noise_resistance() {
        let mut point = two_port();
        point.s[1][0].re = 1e-200;
        point.c_b[1][1].re = KT0;
        let [_, _, rn, _, _] = noise(&point, 1e-200);
        assert!((rn / 2.5e199 - 1.).abs() < 1e-12);
    }

    #[test]
    fn unit_reflection_preserves_minimum_noise_and_feedback_phase_at_deep_isolation() {
        let mut p = two_port();
        p.s[0][0].re = -1.;
        p.s[1][0].re = 1e-250;
        p.c_b[0][0].re = KT0 * 1e-200;
        p.c_b[1][1].re = KT0;
        // det = 1e300, h = -0.5e-200, so Fmin approaches 1e150.
        assert!((noise(&p, 50.)[1] - 1500.).abs() < 1e-10);

        p.s[0][0].re = 1.;
        p.s[1][1].re = 1.;
        p.s[0][1].re = 1e-200;
        p.s[1][0].re = 1e-200;
        assert_eq!(stability(&p)[0], -1.);
        p.s[0][1].re = -1e-200;
        assert_eq!(stability(&p)[0], 1.);
    }
}
