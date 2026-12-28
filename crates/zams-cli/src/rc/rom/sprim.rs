//! Multi-point SPRIM with a common real reference at all ports.
use super::{
    hex, outcome, publish, quoted, quoted_list, sha256_bytes, touchstone64, Matrix, PathBuf,
    Result, SIGMA_TOL,
};
use std::{f64::consts::TAU, fmt::Write as _, io::Write};
use zams_solve::sprim_rlc::{Rlc, SprimModel};

pub(super) struct Export<'a> {
    pub ports: &'a [&'a str],
    pub blocks: usize,
    pub hz: &'a [f64],
    pub z0: f64,
    pub rtol: f64,
    pub threads: usize,
}

impl Export<'_> {
    pub(super) fn run(
        self,
        (mut g, c, l, e): (Matrix, Matrix, Matrix, Matrix),
        dest: Option<PathBuf>,
        mut report: impl Write,
    ) -> Result<()> {
        let Self {
            ports,
            blocks,
            hz,
            z0,
            rtol,
            threads,
        } = self;
        let p = ports.len();
        let nodes = g.dim();
        let inductors = l.dim();
        // Two shifts, split voltage/current spaces and one extra DC voltage block.
        let width = (4 * blocks + 1) * p;
        if (nodes + inductors).saturating_mul(width * 6 * size_of::<f64>()) > 256 << 20 {
            return Err(outcome::input("SPRIM basis exceeds memory budget"));
        }
        // Unit current injections into matched terminations give the loaded
        // port impedance H, including for a network with DC-open ports.
        let mut b = vec![vec![0.; nodes]; p];
        for (i, port) in b.iter_mut().enumerate() {
            port[i] = 1.;
            g.add(i, i, z0.recip());
        }
        let full = Rlc::new(g, c, l, e, b).map_err(outcome::input)?;
        let fmax = hz[hz.len() - 1];
        let omega: Vec<_> = hz.iter().map(|f| TAU * f).collect();
        let shifts = [(0., blocks), (0.65 * TAU * fmax, blocks)];
        let model = full
            .reduce(&shifts, 1e-11, threads)
            .map_err(outcome::execution)?;
        let cert = model
            .certify(&full, &omega, SIGMA_TOL)
            .map_err(outcome::execution)?;
        let error = cert.max_relative_error;
        if !(0.0..=rtol).contains(&error) {
            return Err(outcome::execution(format!(
                "SPRIM sampled relative error {error:e} exceeds --rtol {rtol:e}"
            )));
        }
        let text = scattering(&model, hz, &omega, p, z0).map_err(outcome::execution)?;
        let data = touchstone64::parse_touchstone(&text, Some(p)).map_err(outcome::execution)?;
        let gain = touchstone64::check_passivity(&data, SIGMA_TOL);
        let symmetry = touchstone64::check_reciprocity(&data, SIGMA_TOL);
        let sigma = gain.max_sigma;
        if !gain.passive || !sigma.is_finite() {
            return Err(outcome::execution(format!(
                "SPRIM scattering passivity check failed at {:e} Hz (max sigma {sigma:e}, limit {:e})",
                gain.worst_freq_hz, 1. + SIGMA_TOL
            )));
        }
        if !symmetry.reciprocal {
            return Err(outcome::execution(format!(
                "SPRIM scattering reciprocity check failed at {:e} Hz (asymmetry {:e}, limit {SIGMA_TOL:e})",
                symmetry.worst_freq_hz, symmetry.max_asymmetry
            )));
        }
        if let Some(path) = dest {
            let digest = quoted(&hex(&sha256_bytes(text.as_bytes())));
            publish(std::iter::once((path, text))).map_err(outcome::output)?;
            outcome::field("touchstone_sha256", digest);
        }
        let states = full.states();
        let order = model.reduced().states();
        if outcome::json() {
            outcome::limit("max_relative_error", "accuracy", Some(error), rtol, false);
            outcome::limit("max_sigma", "passivity", Some(sigma), 1. + SIGMA_TOL, false);
            outcome::limit(
                "max_asymmetry",
                "reciprocity",
                Some(symmetry.max_asymmetry),
                SIGMA_TOL,
                false,
            );
            outcome::field("mode", quoted("sprim"));
            outcome::field("ports", format!("[{}]", quoted_list(ports)));
            outcome::field("nodes", nodes.to_string());
            outcome::field("inductors", inductors.to_string());
            outcome::field("full_states", states.to_string());
            outcome::field("order", order.to_string());
            outcome::field("blocks_per_shift", blocks.to_string());
            outcome::field("reference_ohm", z0.to_string());
            outcome::field("fmax_hz", fmax.to_string());
            outcome::field("samples", hz.len().to_string());
            outcome::field("rtol", rtol.to_string());
            outcome::field("max_relative_error", error.to_string());
            outcome::field(
                "min_passivity_margin",
                cert.min_passivity_margin.to_string(),
            );
            outcome::field("passive", gain.passive.to_string());
            outcome::field("reciprocal", symmetry.reciprocal.to_string());
            outcome::field("max_sigma", sigma.to_string());
            outcome::field("worst_freq_hz", gain.worst_freq_hz.to_string());
        } else {
            writeln!(
                report,
                "mode=sprim ports={} full_states={states} order={order} fmax_hz={fmax:e} \
                max_relative_error={error:e} passive=true max_sigma={sigma:e}",
                ports.join(",")
            )
            .map_err(outcome::output)?;
        }
        Ok(())
    }
}

fn scattering(model: &SprimModel, hz: &[f64], omega: &[f64], p: usize, z0: f64) -> Result<String> {
    let mut text = format!("# Hz S RI R {z0}\n");
    for (f, mut h) in hz.iter().zip(model.sweep(omega)?) {
        // S = 2H/Z0 - I. Touchstone 1.1 uses column order only for two ports.
        for (k, z) in h.iter_mut().enumerate() {
            *z = *z * (2. / z0);
            if k / p == k % p {
                z.re -= 1.;
            }
        }
        if p == 2 {
            h.swap(1, 2);
        }
        write!(text, "{f:e}")?;
        for row in h.chunks(if p == 2 { 4 } else { p }) {
            for chunk in row.chunks(4) {
                for z in chunk {
                    write!(text, " {:e} {:e}", z.re, z.im)?;
                }
                text.push('\n');
            }
        }
    }
    Ok(text)
}
