//! Fundamental power waves about a matched, single-tone HB operating point.
use super::super::hb::{differential, driven_error};
use super::{fixed_drive, load_pull::reflection, Flags, Result, Sweep, Table, Tone, Z};
use zams_solve::{hb_tangent_unresolved, AnalyticWaveform, HarmonicBalance, HotPortPoint, Source};

fn solve(tone: &Tone, sweep: &Sweep<'_>, k: usize) -> Result<HarmonicBalance> {
    tone.circuit.set_osdi_workers(sweep.workers);
    let hb = tone
        .circuit
        .harmonic_balance(sweep.f1, k)
        .map_err(driven_error)?;
    tone.resistances.check_hb(&hb)?;
    Ok(hb)
}

// RMS terminal voltage / sqrt(R) = a + b. HB returns the positive Fourier bin.
fn port_waves(tone: &Tone, hb: &HarmonicBalance, sweep: &Sweep<'_>) -> [Z; 2] {
    [(tone.input, sweep.rs), (tone.output, sweep.rl)]
        .map(|([p, n], r)| differential(&hb.harmonics[1], p, n) * (2_f64.sqrt() / r.sqrt()))
}

fn probed_waves(
    sweep: &Sweep<'_>,
    k: usize,
    peak: f64,
    port: usize,
    incident: Z,
) -> Result<([Z; 2], HarmonicBalance)> {
    let mut builder = sweep.deck.builder()?;
    let port = &sweep.deck.rf.analyzed_ports()[port];
    let [p, n] = port.pins.each_ref().map(|s| builder.node(s));
    // A Norton current 2*a/sqrt(R) RMS launches incident power wave a.
    let amplitude = (8_f64.sqrt() / port.z0.sqrt()) * incident.abs();
    let phase = incident.im.atan2(incident.re).to_degrees() + 90.;
    let period = sweep.f1.recip();
    let drive = AnalyticWaveform::parse(
        "sin",
        &[0., amplitude, sweep.f1, 0., 0., phase],
        period,
        period,
    )?;
    builder.current(n, p, Source::Analytic(drive));
    let mut tone = sweep.tone_with_builder(peak, None, builder)?;
    sweep.power_readout(&mut tone)?;
    let hb = solve(&tone, sweep, k)?;
    Ok((port_waves(&tone, &hb, sweep), hb))
}

// A compact model can have unresolved harmonics in an individual Jacobian
// entry, or in the response of an internal node, even when its fundamental port
// response is well resolved. Check both the probe step and harmonic order
// independently. At the public K limit compare with a smaller basis.
fn differenced_ports(
    sweep: &Sweep<'_>,
    tone: &Tone,
    pump: &HarmonicBalance,
    peak: f64,
    epsilon: f64,
) -> Result<HotPortPoint> {
    let k = pump.harmonics.len() - 1;
    let check_k = if k == 31 { 23 } else { (2 * k + 1).min(31) };
    let mut s = vec![vec![Z::default(); 2]; 2];
    let mut t = s.clone();
    let j = Z::new(0., 1.);
    for q in 0..2 {
        let derivative = |order, axis: Z, step: f64| -> Result<_> {
            let (plus, high) = probed_waves(sweep, order, peak, q, axis * step)?;
            let (minus, low) = probed_waves(sweep, order, peak, q, axis * -step)?;
            let waves: [Z; 2] = std::array::from_fn(|p| {
                (plus[p] - minus[p]) * (0.5 / step) - axis * f64::from(p == q)
            });
            Ok((waves, high, low))
        };
        let resolved = |axis| -> Result<[Z; 2]> {
            let (fine, high, low) = derivative(k, axis, epsilon * 0.5)?;
            tone.circuit
                .check_hb_hot_difference(pump, &high, &low, epsilon * 0.5)?;
            for (what, order, step) in [
                ("perturbation", k, epsilon),
                ("harmonic order", check_k, epsilon * 0.5),
            ] {
                let (other, _, _) = derivative(order, axis, step)?;
                for (c, f) in other.into_iter().zip(fine) {
                    if !f.is_finite() || !c.is_finite() || (f - c).abs() > 2e-5 + 1e-4 * f.abs() {
                        return Err(format!(
                            "unresolved Hot-S {what} at port {} (K={k}, check K={order})",
                            q + 1
                        )
                        .into());
                    }
                }
            }
            Ok(fine)
        };
        let x = resolved(Z::new(1., 0.))?;
        let y = resolved(j)?;
        for p in 0..2 {
            s[p][q] = (x[p] - j * y[p]) * 0.5;
            t[p][q] = (x[p] + j * y[p]) * 0.5;
        }
    }
    // At h=k=1 and pump P=-j, S0=S and T0=T/P²=-T.
    Ok(HotPortPoint {
        input_harmonic: 1,
        output_harmonic: 1,
        s0: s.clone(),
        t0: t
            .iter()
            .map(|r| r.iter().map(|&v| v * -1.).collect())
            .collect(),
        s,
        t,
    })
}

fn predict(
    sweep: &Sweep<'_>,
    k: usize,
    peak: f64,
    gamma: Z,
    matched: Z,
    point: &HotPortPoint,
) -> Result<(Z, Z)> {
    // With a2 = Gamma b2, solve A b - B conj(b) = b_matched.
    let a = Z::new(1., 0.) - point.s[1][1] * gamma;
    let b = point.t[1][1] * gamma.conj();
    let det = (a.abs() - b.abs()) * (a.abs() + b.abs());
    if !det.is_finite() || det == 0. {
        return Err("singular Hot-S load prediction".into());
    }
    let correction = |rhs: Z| (a.conj() * rhs + b * rhs.conj()) * det.recip();
    let predicted = correction(matched);
    let mut outgoing = predicted;
    // Close the same wave boundary on full nonlinear orbits. Only the incident
    // fundamental changes. This keeps the port's DC bias and its harmonic loads.
    for _ in 0..30 {
        let incident = gamma * outgoing;
        let (waves, _) = probed_waves(sweep, k, peak, 1, incident)?;
        let actual = waves[1] - incident;
        let residual = actual - outgoing;
        if residual.abs() <= 1e-10 * matched.abs().max(actual.abs()).max(1e-12) {
            return Ok((predicted, actual));
        }
        outgoing += correction(residual);
    }
    Err("full HB load-pull did not converge to a2 = Gamma b2".into())
}

pub(super) fn run(sweep: &Sweep<'_>, flags: &Flags, table: &mut Table) -> Result<()> {
    let phases = flags
        .get("--phase-deg")
        .map_or("0,90", String::as_str)
        .split(',')
        .map(|s| crate::number("--phase-deg", s.trim()))
        .collect::<Result<Vec<_>>>()?;
    let gamma = flags
        .get("--predict-gamma")
        .map(|s| reflection(s))
        .transpose()?;
    let k = sweep.hb_harmonics.ok_or("Hot-S requires an HB grid")?;
    let (pin, available, peak) = fixed_drive(flags, sweep.rs)?;
    let mut tone = sweep.tone(peak, None)?;
    sweep.power_readout(&mut tone)?;
    let hb = solve(&tone, sweep, k)?;
    let pump = Z::new(0., -1.); // positive-frequency phasor of the incident sine
    let point = match tone.circuit.hb_hot_ports(&hb, 1, pump) {
        Ok(points) => points
            .into_iter()
            .next()
            .ok_or("missing fundamental hot ports")?,
        // Either the Jacobian or the response itself can be unresolved.
        Err(e) if hb_tangent_unresolved(&e) => {
            differenced_ports(sweep, &tone, &hb, peak, available.sqrt() * 1e-3)
                .map_err(crate::outcome::execution)?
        }
        Err(e) => return Err(crate::outcome::execution(e)),
    };
    let mut columns = vec!["f1_hz".into(), "pin_dbm".into()];
    let mut values = vec![sweep.f1, pin];
    for (name, matrix) in [("s", &point.s), ("t", &point.t)] {
        for (i, row) in matrix.iter().enumerate() {
            for (j, z) in row.iter().enumerate() {
                let ij = format!("{name}{}{}", i + 1, j + 1);
                columns.extend([format!("{ij}_re"), format!("{ij}_im")]);
                values.extend([z.re, z.im]);
            }
        }
    }
    if let Some(gamma) = gamma {
        let matched = port_waves(&tone, &hb, sweep)[1];
        let (pred, actual) =
            predict(sweep, k, peak, gamma, matched, &point).map_err(crate::outcome::execution)?;
        let delivered = super::super::sp::complement(gamma);
        let power = |z: Z| delivered * z.abs().powi(2);
        columns.extend(
            [
                "gamma_re",
                "gamma_im",
                "b2_matched_re",
                "b2_matched_im",
                "b2_pred_re",
                "b2_pred_im",
                "b2_hb_re",
                "b2_hb_im",
                "b2_error_abs",
                "p_out_pred_w",
                "p_out_hb_w",
            ]
            .map(String::from),
        );
        values.extend([
            gamma.re,
            gamma.im,
            matched.re,
            matched.im,
            pred.re,
            pred.im,
            actual.re,
            actual.im,
            (pred - actual).abs(),
            power(pred),
            power(actual),
        ]);
    }
    if values.iter().any(|v| !v.is_finite()) {
        return Err("non-finite Hot-S result".into());
    }
    columns.extend(["phase_deg", "hot_s22_re", "hot_s22_im"].map(String::from));
    table.columns(columns)?;
    let mut fixed = String::new();
    super::super::write_numbers(&mut fixed, values.into_iter().map(Some), table.missing());
    for phase in phases {
        let hot = point.hot_s22((phase % 360.).to_radians())?;
        if !hot.is_finite() {
            return Err("non-finite phase-dependent Hot-S22".into());
        }
        table.row_fmt(format_args!("{fixed},{phase},{},{}", hot.re, hot.im));
    }
    Ok(())
}
