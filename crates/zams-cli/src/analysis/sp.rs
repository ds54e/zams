use super::network_file::NetworkFile;
use super::{circuit, lti::prepare_sweep, Backend, Flags, LoadedDeck, Result, Table};
use crate::front::located_at;
use crate::scaled::{scale, Scaled};
use crate::wave::raw::{self, Sample};
use zams_solve::{Complex64 as Z, PortPoint};

pub(super) const HELP: &str = "Sweep differential power-wave ports at the deck's DC bias.
  --p1db or --ip3 F2 selects a large-signal power sweep (see zams rf --help).
  P1 p n [port=1] [z0=50] [dc=0]     SPICE port, numbered from 1
  V1 p n DC 0 AC 1 portnum 1 z0 50    ngspice voltage port (default 50 ohms)
  .sp LIN|DEC|OCT count start stop [0|1] [mode=ss|mm]   Noise defaults on for two ports
  P1 (p n) port num=1 r=50 dc=0       Spectre port
  analysis sp start=1M stop=1G dec=5  Spectre frequency sweep
  --start HZ [--stop HZ --points N --scale lin|log]  Override the card
  --sens               Report complex Sij (output i, input j), magnitude and their
                       adjoint derivatives for flattened R, C, L, MOS1 W/L and other
                       supported parameters. Port impedances and biases stay fixed.
  --top-k N            With --sens, limit each entry and frequency to N parameters
                       ranked by absolute d|Sij|/dp in SI units. At zero magnitude
                       this derivative is null (empty in CSV) and rank uses |dSij/dp|.
                       Omit mixed mode, Touchstone and RAW output. Use --json
                       for all rows. --json records one solver worker per frequency.
  --mixed-mode          Include differential/common waves for adjacent pairs in port order
  --touchstone FILE.sNp               Write network data for a single deck point
  --touchstone-format RI|MA|DB        Rectangular (default), magnitude or dB with degrees
zams sp FILE.ts --passivity audit|project [--threads auto|N] [--json]
  Read Touchstone 2.0 S, Y or Z data (.ts or .s1p through .s256p, 256 MiB max).
  Audit reports the largest singular value of S at each sampled frequency and
  exits 1 if any exceeds unity by more than 1e-12. This checks samples only, without a causal fit.
  Project requires --touchstone OUT.ts (or OUT.sNp) and writes a separate Touchstone
  2.0 S RI file with the original references. The report grades the projected samples.
  --margin X           Clip singular values to 1-X, 0 <= X < 1 (default 0).
  --max-delta X        Bound the Frobenius change over the grid, X >= 0 (default unlimited).
Touchstone nport inputs read and causally fit .s1p through .s64p.
zams sp step FILE.sNp --stop S [OPTIONS] fits a regular Touchstone file (256 MiB max)
and writes time_s plus one entry's response as CSV, or zams.result/3 with --json.
  --entry OUT,IN        Scattering entry (default 2,1, or 1,1 for .s1p)
  --response step|ramp|pulse   Unit step (default), ramp of --rise S or pulse of --width S
  --points N            Uniform samples from 0 through --stop (default 1001)
  --out FILE.csv        Write the CSV instead of stdout. The input cannot be overwritten.
Touchstone nport inputs allow 5e-4 rounding above unity gain and up to 0.02 absolute
imaginary part at DC. A passivity error includes a JSON object on stderr with
frequency_hz, sigma_max and limit. A causal passive fit must meet -60 dB relative RMS.
Two-port noise figures use port 1 as input, matched terminations and T0=290 K.
Source and load port noise are excluded. Unselected ports terminate the DUT.
  --ngspice-compat     Default port thermal noise to off instead of on at 290 K.
Rn is in ohms. Gamma_opt uses rectangular coordinates. Undefined values are NaN in CSV
and null in JSON. For a noiseless DUT with forward gain, Gamma_opt is reported as zero.";

const KT0: f64 = 1.380649e-23 * zams_solve::RF_T0_K;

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

pub(super) fn complement(z: Z) -> f64 {
    product_minus_norm(1., 1., z)
}

pub(super) fn stability(p: &PortPoint, margins: [f64; 2]) -> [f64; 4] {
    let (s11, s12, s21, s22) = (p.s[0][0], p.s[0][1], p.s[1][0], p.s[1][1]);
    let product = s12 * s21;
    let delta = s11 * s22 - product;
    let feedback = product.abs();
    // With m_i = 1 - |Sii|² and t = S12 S21, the Rollett numerator is
    // m_1 m_2 + |t|² - 2 Re(S11 S22 conj(t)). Divide termwise by 2|t|
    // so the resolved powers survive even when |Sii| rounds to one.
    let (reverse, forward) = (s12.abs(), s21.abs());
    let unilateral = reverse == 0. || forward == 0.;
    // At total reflection even the refined voltage-current product can
    // retain a few ulps of incident power. Only a unilateral port has a
    // singular ratio here. Keep resolved tiny margins with any feedback.
    let [in_margin, out_margin] = margins.map(|m| {
        if unilateral && m.abs() <= 8. * f64::EPSILON {
            0.
        } else {
            m
        }
    });
    let k = if unilateral {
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
    // Expand the residual before rounding Delta. Both terms can be
    // much smaller than the reflected wave when transmission is weak.
    let mu = stability_ratio(in_margin, s22 * in_margin + conj(s11) * product);
    let mu_prime = stability_ratio(out_margin, s11 * out_margin + conj(s22) * product);
    [k, delta.abs(), mu, mu_prime]
}

// B1f = 1 + |S11|² - |S22|² - |Delta|². Expand Delta to keep the
// solver's reflection margins when a port is nearly open or shorted.
pub(super) fn b1f(p: &PortPoint, [input, output]: [f64; 2]) -> f64 {
    let coupling = p.s[0][1] * p.s[1][0];
    let cross = (p.s[0][0] * p.s[1][1] * conj(coupling)).re;
    output.mul_add(2. - input, product_minus_norm(2., cross, coupling))
}

pub(super) fn noise(p: &PortPoint, z0: f64, margin: f64) -> [f64; 5] {
    let (mut s11, s21) = (p.s[0][0], p.s[1][0]);
    if s21 == Z::default() {
        return [f64::NAN; 5];
    }
    // With nearly total reflection use the solver's power margin throughout.
    // Recover the smaller of 1 ± Re(S11) from their product. In particular,
    // Rn needs 1 + Re(S11) even if the printed real part rounded to -1.
    let mut one_plus = 1. + s11.re;
    if margin.abs() < 1e-5 && s11.re.abs() > 0.5 {
        let small = s11.im.mul_add(s11.im, margin) / (1. + s11.re.abs());
        if s11.re < 0. {
            one_plus = small;
            s11.re = small - 1.;
        } else {
            s11.re = 1. - small;
            one_plus = 2. - small;
        }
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
        .mul(Scaled::new(margin))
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
    // A fitted matched through can have roundoff-sized I - S S^H.
    // Normalizing that residue by its own exponent gives an arbitrary
    // optimum. Apply the noiseless convention only at a unit transmission
    // match, preserving resolved losses and the computed noise powers.
    let tol = 32. * f64::EPSILON;
    let noiseless_match = s11.abs() <= tol
        && p.s[1][1].abs() <= tol
        && complement(s21).abs() <= tol
        && complement(p.s[0][1]).abs() <= tol
        && p.c_b.iter().flatten().all(|z| z.abs() <= tol * KT0);
    let opt = if q > 0. && !noiseless_match {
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
        let real = matched.mul(Scaled::new(one_plus));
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

// A unit Norton test current drives each input in turn. The named AC drive
// suppresses all deck AC phasors and needs no noise models or noise adjoints.
#[cfg(test)]
fn scattering(deck: &LoadedDeck, grid: &[f64], workers: usize) -> Result<Vec<PortPoint>> {
    use zams_solve::Source;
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
        let column = c
            .map_ac_frequencies(grid, Some(name), workers, &Backend::Auto, |point| {
                ports
                    .iter()
                    .enumerate()
                    .map(|(i, &(_, p, n, out_root))| {
                        let v = crate::probe_core::ac_difference(&point, (p, n))
                            * root.recip()
                            * out_root.recip();
                        v - (Z::new(f64::from(i == j), 0.) - v)
                    })
                    .collect::<Vec<_>>()
            })
            .map_err(crate::outcome::execution)?;
        if column.len() != points.len() {
            return Err("incomplete SP frequency sweep".into());
        }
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

pub(super) fn two_port_sweep(
    deck: &LoadedDeck,
    grid: &[f64],
    workers: usize,
    report_noise: bool,
) -> Result<Vec<(PortPoint, [f64; 2])>> {
    let c = circuit(deck)?;
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    c.two_port_sweep(grid, workers, report_noise, &Backend::Auto)
        .map_err(crate::outcome::execution)
}

fn entry_name(i: usize, j: usize, ports: usize) -> String {
    let separator = if ports > 9 { "_" } else { "" };
    format!("s{i}{separator}{j}")
}

fn sensitivities(deck: &LoadedDeck, grid: &[f64], workers: usize, table: &mut Table) -> Result<()> {
    if deck.rf.mixed_mode {
        return Err("sp --sens does not support a mixed-mode sweep".into());
    }
    let c = circuit(deck)?;
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    let sweep = c
        .sparam_adjoint(grid, workers, &Backend::Auto)
        .map_err(crate::outcome::execution)?;
    let labels = table.rf_parameter_fields(deck, &sweep.parameters)?;
    table.columns(
        [
            "frequency_hz",
            "entry",
            "s_re",
            "s_im",
            "s_mag",
            "rank",
            "parameter",
            "nominal",
            "d_s_re",
            "d_s_im",
            "d_s_mag",
        ]
        .map(String::from),
    )?;
    for point in sweep.points {
        let hz = point.frequency_hz;
        for (i, row) in point.s.iter().enumerate() {
            for (j, &s) in row.iter().enumerate() {
                let entry = super::hb::quoted(&entry_name(i + 1, j + 1, point.s.len()), table.json);
                let mag = s.abs();
                if !mag.is_finite() {
                    return Err(format!("non-finite S magnitude at {hz} Hz").into());
                }
                // Project dS onto the unit phasor. Normalizing first avoids
                // squaring a tiny response or dividing by zero at a null.
                let unit = (mag != 0.).then(|| Z::new(s.re / mag, s.im / mag));
                let rows =
                    labels
                        .iter()
                        .zip(&point.derivatives[i][j])
                        .map(|((label, scale), &ds)| {
                            let ds = ds * *scale;
                            let dm = unit.map(|u| u.re.mul_add(ds.re, u.im * ds.im));
                            (label, ds, dm)
                        });
                let ranked = table.contributors(rows, |(_, ds, dm)| dm.unwrap_or_else(|| ds.abs()));
                for (rank, (label, ds, dm)) in ranked.enumerate() {
                    if dm.is_some_and(|v| !v.is_finite()) {
                        return Err(format!("non-finite S magnitude derivative at {hz} Hz").into());
                    }
                    table.screening_row(
                        format_args!("{hz},{entry},{},{},{mag},{},{label}", s.re, s.im, rank + 1),
                        [Some(ds.re), Some(ds.im), dm],
                    );
                }
            }
        }
    }
    Ok(())
}

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let origin = deck.rf.sweep_origin.as_ref();
    let grid = prepare_sweep(deck, "sp", flags).map_err(|e| {
        if super::lti::sweep_override(flags) {
            format!("SP frequency sweep override: {e}")
        } else {
            located_at(origin, format!("SP frequency sweep: {e}"))
        }
    })?;
    table.check_nport_band(deck, grid.iter().copied().fold(0., f64::max));
    let ports = deck.rf.analyzed_ports();
    let first = ports
        .first()
        .ok_or_else(|| located_at(origin, "SP requires at least one RF port"))?;
    let n = ports.len();
    if deck.rf.noise == Some(true) && n != 2 {
        return Err(located_at(
            origin,
            format!("SP noise requires exactly two analyzed RF ports, got {n}"),
        )
        .into());
    }
    if flags.contains_key("--sens") {
        return sensitivities(deck, &grid, workers, table);
    }
    let mixed = deck.rf.mixed_mode || flags.contains_key("--mixed-mode");
    let (pairs, unpaired) = ports.as_chunks::<2>();
    if mixed {
        let origin = origin.filter(|_| deck.rf.mixed_mode);
        if let Some(port) = unpaired.first() {
            return Err(located_at(
                origin,
                format!(
                    "mixed-mode SP requires adjacent pairs, port {} is unpaired",
                    port.name
                ),
            )
            .into());
        }
        if let Some([a, b]) = pairs.iter().find(|[a, b]| a.z0 != b.z0) {
            return Err(located_at(origin, format!("mixed-mode SP requires equal reference impedances within each pair ({} has {} ohms, {} has {} ohms)", a.name, a.z0, b.name, b.z0)).into());
        }
    }
    let file = NetworkFile::from_flags(deck, flags, n)?;
    let output = super::raw_output(deck, flags)?;
    let report_noise = n == 2 && deck.rf.noise.unwrap_or(true);
    let (points, margins): (Vec<_>, Vec<_>) = if n == 2 {
        two_port_sweep(deck, &grid, workers, report_noise)?
            .into_iter()
            .unzip()
    } else {
        let c = circuit(deck)?;
        deck.resistances(&c)?.check_implicit_dc(&c)?;
        let points = c
            .port_sweep_scattering(&grid, workers, &Backend::Auto)
            .map_err(crate::outcome::execution)?;
        (points, Vec::new())
    };
    if points.len() != grid.len() {
        return Err("incomplete SP frequency sweep".into());
    }
    let mut columns = vec!["frequency_hz".to_owned()];
    for i in 1..=n {
        for j in 1..=n {
            let name = entry_name(i, j, n);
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
    let mut row = Vec::with_capacity(columns.len());
    table.columns(columns)?;
    for (index, point) in points.iter().enumerate() {
        row.clear();
        row.push(point.frequency_hz);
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
        // Only the derived noise and stability metrics can be undefined.
        if row.iter().any(|v| !v.is_finite()) {
            return Err(format!("non-finite SP response at {} Hz", point.frequency_hz).into());
        }
        if report_noise {
            row.extend(noise(point, first.z0, margins[index][0]));
        }
        if n == 2 {
            row.extend(stability(point, margins[index]));
        }
        table.extended_row(&row);
    }
    if !table.requests.is_empty() {
        table.frequency_files = crate::batch_plan::FrequencyData::Ports(&points).encode(
            deck,
            table.run,
            &table.requests,
        )?;
    }
    if let Some(file) = file {
        file.write(
            |_| Ok(()),
            points.iter().map(|p| (p.frequency_hz, p.s.as_slice())),
        )?;
    }
    if let Some(file) = output {
        // Solver storage is S[output][input]. RAW varies output fastest.
        let samples: Vec<_> = points
            .iter()
            .map(|point| {
                let mut row = Vec::with_capacity(1 + n * n);
                row.push(Sample::Real(point.frequency_hz));
                for input in 0..n {
                    for output in &point.s {
                        let z = output[input];
                        row.push(Sample::Complex(z.re, z.im));
                    }
                }
                row
            })
            .collect();
        let rows: Vec<_> = samples.iter().map(Vec::as_slice).collect();
        let plot = raw::sp_plot("Zams S parameters", file.encoding, n, &rows);
        file.publish(|path| raw::write_raw_plots_atomic(path, &[plot]))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multiport_matches_independent_ac_drives() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("ports.sp");
        let network = "ports\nIac a 0 ac 42\nRa a b 41\nRb b c 89\nRc c d 17\nRd d 0 57\nC1 a d 1p";
        let ports = ["P1 a 0 z0=37", "P2 b 0", "P3 c 0 z0=75", "P4 d 0"];
        let flags = Flags::new();
        for n in [1, 3, 4] {
            let list = ports[..n].join("\n");
            std::fs::write(&path, format!("{network}\n{list}\n.sp lin 3 1meg 3meg"))?;
            let deck = crate::deck::load_deck(&path, &flags)?;
            let mut table = Table {
                waveform_rows: Some(Vec::new()),
                ..Table::default()
            };
            run(&deck, &flags, &mut table, 4)?;
            let mut values = table.waveform_rows.unwrap().into_iter().map(Option::unwrap);
            for p in scattering(&deck, &[1e6, 2e6, 3e6], 4)? {
                assert_eq!(values.next(), Some(p.frequency_hz));
                for s in p.s.into_iter().flatten() {
                    let actual = Z::new(values.next().unwrap(), values.next().unwrap());
                    assert!((actual - s).abs() <= 1e-12 * s.abs().max(1.));
                }
            }
            assert_eq!(values.next(), None);
        }
        Ok(())
    }

    fn noise(p: &PortPoint, z0: f64) -> [f64; 5] {
        super::noise(p, z0, complement(p.s[0][0]))
    }

    fn stability(p: &PortPoint) -> [f64; 4] {
        super::stability(p, [complement(p.s[0][0]), complement(p.s[1][1])])
    }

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
    fn b1f_tracks_the_determinant_and_resolved_output_margin() {
        let mut p = two_port();
        let (s11, s12) = (Z::new(0.3, -0.5), Z::new(0.1, 0.1));
        let (s21, s22) = (Z::new(-1.4, 2.), Z::new(0.7, 0.2));
        p.s[0] = vec![s11, s12];
        p.s[1] = vec![s21, s22];
        let delta = s11 * s22 - s12 * s21;
        let expected = 1. + s11.abs().powi(2) - s22.abs().powi(2) - delta.abs().powi(2);
        assert!((b1f(&p, [complement(s11), complement(s22)]) - expected).abs() < 1e-15);

        // The output reflection rounds to unity, but its power margin is resolved.
        p.s[0] = vec![Z::new(0.5, 0.), Z::default()];
        p.s[1][1] = Z::new(1., 0.);
        let margin = 2_f64.powi(-64);
        assert_eq!(b1f(&p, [0.75, margin]), 1.25 * margin);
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
