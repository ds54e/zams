//! Advance a complex drive in a fixed carrier reference frame.
mod phases;
use super::{scalar, LoadedDeck, Result, TAU, Z};
use crate::devices::Extra;
use zams_solve::{
    linear::{self, Backend, Matrix},
    Circuit, HarmonicBalance, Node, GROUND,
};

// A single change of fast-time origin preserves the entire BDF charge history.
// Use native HB and its balance check for any real waveform on a fixed IQ axis.
pub(super) fn real_gains(deck: &LoadedDeck, gains: &[Z]) -> Option<(Vec<f64>, f64)> {
    let Some(axis) = gains.iter().find(|z| z.im != 0.) else {
        return Some((gains.iter().map(|z| z.re).collect(), 0.));
    };
    // Behavioral sources need the IQ grid's extra checks at control extrema
    // and branch crossings, including pulses between verification samples.
    if deck
        .extra
        .iter()
        .any(|(e, _)| matches!(e, Extra::Behavior { .. }))
    {
        return None;
    }
    let angle = axis.im.atan2(axis.re);
    let undo = phases::root(-angle);
    let real = gains
        .iter()
        .map(|&gain| {
            let aligned = gain * undo;
            let magnitude = gain.abs();
            // Allow roundoff in the rotation, preserving reversals along the axis.
            (aligned.im.abs() <= 4. * f64::EPSILON * magnitude)
                .then(|| magnitude.copysign(aligned.re))
        })
        .collect::<Option<_>>()?;
    Some((real, angle))
}

pub(super) fn rotate(frame: &mut HarmonicBalance, angle: f64) {
    for (h, block) in frame.harmonics.iter_mut().enumerate().skip(1) {
        let phase = phases::root(h as f64 * angle);
        for z in block {
            *z = *z * phase;
        }
    }
}

// The native stationary solve has already validated the SIN frequencies, delays
// and damping. Keep the peak phasors separate from the DC-only flow evaluation.
pub(super) fn forcing(
    deck: &LoadedDeck,
    c: &Circuit,
    port: Option<(Node, Node, f64)>,
) -> Result<(Circuit, Vec<Z>)> {
    let mut base = deck.base.clone();
    let mut drive = vec![Z::default(); c.initial().len()];
    let mut stamp = |p: Node, n: Node, phasor: Z| {
        if p != GROUND {
            drive[p.0] += phasor;
        }
        if n != GROUND {
            drive[n.0] -= phasor;
        }
    };
    for e in deck.elements().iter().filter(|e| {
        matches!(e.kind, 'v' | 'i')
            && e.args
                .first()
                .is_some_and(|s| s.eq_ignore_ascii_case("sin"))
    }) {
        let offset = scalar(&e.args[1])?;
        let amplitude = scalar(&e.args[2])?;
        let phase = e.args.get(6).map(|s| scalar(s)).transpose()?.unwrap_or(0.);
        let (sin, cos) = (phase % 360.).to_radians().sin_cos();
        let phasor = Z::new(sin * amplitude, -cos * amplitude);
        if e.kind == 'v' {
            stamp(
                c.branch(&e.name).ok_or("unknown IQ voltage branch")?,
                GROUND,
                phasor,
            );
        } else {
            let node = |i: usize| c.node(&e.nodes[i]).ok_or("unknown IQ current terminal");
            stamp(node(1)?, node(0)?, phasor);
        }
        base.set_dc_source(&e.name, offset)?;
    }
    if let Some((p, n, amplitude)) = port {
        stamp(p, n, Z::new(0., -amplitude));
    }
    Ok((deck.finish_circuit(deck.builder_from(&base)?)?, drive))
}

pub(super) fn solve(
    deck: &LoadedDeck,
    c: &Circuit,
    drive: &[Z],
    mut initial: HarmonicBalance,
    dt: f64,
    gains: &[Z],
) -> Result<Vec<HarmonicBalance>> {
    let k = initial.harmonics.len() - 1;
    rotate(&mut initial, gains[0].im.atan2(gains[0].re));
    let m = initial.fft_size + 1;
    let bias: Vec<_> = initial.harmonics[0].iter().map(|z| z.re).collect();
    let (g, cap) = c.transient_jacobians(0., &bias)?;
    let entries = m.saturating_mul(g.nnz().saturating_add(m.saturating_mul(cap.nnz())));
    if entries > (256 << 20) / 32 {
        return Err("IQ envelope collocation matrix exceeds 256 MiB".into());
    }
    let grid = Grid::new(c, drive, initial.frequency_hz, m, dt);
    // Coprime phase counts distinguish even a harmonic that was constant at
    // every Newton point. BDF history must be sampled at these same phases.
    let controls = phases::Controls::bind(deck, c)?;
    let fine = Grid::new(c, drive, initial.frequency_hz, 2 * m + 1, dt);
    let mut fine_prev = fine.charges(&fine.synthesize(&initial))?;
    let mut fine_older = fine.verify(
        &controls,
        &initial,
        [&initial, &initial],
        [&fine_prev, &fine_prev],
        gains[0],
        None,
    )?;
    let mut state = grid.synthesize(&initial);
    let mut prev = grid.charges(&state)?;
    let mut older = prev.clone();
    let mut trace = vec![initial];
    let mut last_active = None;
    for (i, &gain) in gains.iter().enumerate().skip(1) {
        let magnitude = gains[i - 1].abs();
        if magnitude != 0. {
            last_active = Some((i - 1, magnitude));
        }
        let charge = grid
            .step(&mut state, &prev, &older, gain)
            .map_err(|e| format!("IQ envelope step {i}: {e}"))?;
        older = std::mem::replace(&mut prev, charge);
        let frame = grid.frame(&state, k)?;
        let charge = fine
            .verify(
                &controls,
                &frame,
                [&trace[i - 1], &trace[i.saturating_sub(2)]],
                [&fine_prev, &fine_older],
                gain,
                last_active.map(|(index, magnitude)| (&trace[index], magnitude)),
            )
            .map_err(|e| format!("IQ envelope step {i}: {e}"))?;
        c.check_envelope_stability(&frame)?;
        fine_older = std::mem::replace(&mut fine_prev, charge);
        trace.push(frame);
    }
    Ok(trace)
}

struct Grid<'a> {
    circuit: &'a Circuit,
    f: f64,
    // Odd Fourier grid avoids an ambiguous Nyquist derivative. Keep at
    // least twice the requested harmonics to monitor nonlinear truncation.
    roots: Vec<Z>,
    derivative: Vec<f64>,
    inv_two_dt: f64,
    drive: &'a [Z],
}

impl<'a> Grid<'a> {
    fn new(c: &'a Circuit, drive: &'a [Z], f: f64, m: usize, dt: f64) -> Self {
        let mut roots = Vec::new();
        let mut derivative = Vec::new();
        for j in 0..m {
            let angle = TAU * j as f64 / m as f64;
            let (s, co) = angle.sin_cos();
            roots.push(Z::new(co, s));
            // Fourier differentiation on an odd equispaced periodic grid.
            let sign = if j % 2 == 0 { 1. } else { -1. };
            derivative.push(if j == 0 {
                0.
            } else {
                0.5 * TAU * f * sign / (0.5 * angle).sin()
            });
        }
        Self {
            circuit: c,
            f,
            roots,
            derivative,
            inv_two_dt: 0.5 / dt,
            drive,
        }
    }

    fn synthesize(&self, frame: &HarmonicBalance) -> Vec<Vec<f64>> {
        let m = self.roots.len();
        (0..m)
            .map(|j| {
                let mut x: Vec<_> = frame.harmonics[0].iter().map(|z| z.re).collect();
                for (h, block) in frame.harmonics.iter().enumerate().skip(1) {
                    for (v, z) in x.iter_mut().zip(block) {
                        *v += 2. * (*z * self.roots[j * h % m]).re;
                    }
                }
                x
            })
            .collect()
    }

    fn charges(&self, x: &[Vec<f64>]) -> Result<Vec<Vec<f64>>> {
        x.iter().map(|v| Ok(self.circuit.charges(v)?)).collect()
    }

    // F(x) - drive + dQ/dt_fast + BDF2(Q)/dt_slow on this phase grid.
    fn balance(
        &self,
        j: usize,
        x: &[f64],
        q: &[Vec<f64>],
        prev: &[f64],
        older: &[f64],
        gain: Z,
    ) -> Result<Vec<f64>> {
        let m = self.roots.len();
        let mut residual = self.circuit.flow(0., x)?;
        for (r, value) in residual.iter_mut().enumerate() {
            *value -= (self.drive[r] * gain * self.roots[j]).re;
            *value += (3. * (q[j][r] - prev[r]) - (prev[r] - older[r])) * self.inv_two_dt;
        }
        for (l, sample) in q.iter().enumerate() {
            let d = self.derivative[(j + m - l) % m];
            for (r, value) in residual.iter_mut().enumerate() {
                *value += d * (sample[r] - q[0][r]);
            }
        }
        Ok(residual)
    }

    fn verify(
        &self,
        controls: &phases::Controls,
        frame: &HarmonicBalance,
        history: [&HarmonicBalance; 2],
        prior_q: [&[Vec<f64>]; 2],
        gain: Z,
        last_active: Option<(&HarmonicBalance, f64)>,
    ) -> Result<Vec<Vec<f64>>> {
        let peaks = |frame: &HarmonicBalance| {
            let mut swing = vec![0.; self.drive.len()];
            for block in &frame.harmonics[1..] {
                for (peak, z) in swing.iter_mut().zip(block) {
                    *peak += 2. * z.abs();
                }
            }
            swing
        };
        let swing = peaks(frame);
        let switched_off = last_active
            .filter(|_| gain == Z::default())
            .map(|(active, magnitude)| (peaks(active), magnitude));
        let rate = self.f * TAU * (frame.harmonics.len() - 1) as f64 + 4. * self.inv_two_dt;
        let check = |r: usize,
                     defect: f64,
                     state: &[f64],
                     jac: [&[(usize, f64)]; 2],
                     recent: f64,
                     previous: f64|
         -> Result<()> {
            let mut scale = (self.drive[r] * gain).abs()
                + self.inv_two_dt * (3. * recent.abs() + previous.abs());
            let mut roundoff = 0.;
            for (row, factor) in [(jac[0], 1.), (jac[1], rate)] {
                for &(col, v) in row {
                    scale += v.abs() * factor * swing[col];
                    roundoff += v.abs() * factor * state[col].abs();
                }
            }
            // An algebraic row can retain cancellation error from the last
            // active carrier, including through adjacent branch currents.
            // Storage rows must still resolve the entire BDF decay.
            if let Some((active, magnitude)) = &switched_off {
                if jac[1].iter().all(|&(_, c)| c == 0.) {
                    roundoff += self.drive[r].abs() * magnitude;
                    for &(col, v) in jac[0] {
                        roundoff += v.abs() * active[col];
                    }
                }
            }
            let tolerance = 1e-6 * scale + 64. * f64::EPSILON * roundoff;
            if !defect.is_finite() || !tolerance.is_finite() || defect.abs() > tolerance {
                return Err(format!(
                    "IQ envelope harmonic truncation at K={} (row {r}, residual {defect:e})",
                    frame.harmonics.len() - 1
                )
                .into());
            }
            Ok(())
        };
        let x = self.synthesize(frame);
        let q = self.charges(&x)?;
        for (j, state) in x.iter().enumerate() {
            let prev = &prior_q[0][j];
            let older = &prior_q[1][j];
            let residual = self.balance(j, state, &q, prev, older, gain)?;
            let (g, cap) = self.circuit.transient_jacobians(0., state)?;
            for (r, defect) in residual.into_iter().enumerate() {
                check(
                    r,
                    defect,
                    state,
                    [g.row(r), cap.row(r)],
                    q[j][r] - prev[r],
                    prev[r] - older[r],
                )?;
            }
        }
        for theta in controls.phases(
            frame,
            self.roots.len(),
            self.drive.iter().map(|z| *z * gain),
        )? {
            let (state, velocity) = phases::state_at(frame, theta);
            let q = self.circuit.charges(&state)?;
            let prior = |f| self.circuit.charges(&phases::state_at(f, theta).0);
            let prev = prior(history[0])?;
            let older = prior(history[1])?;
            let residual = self.circuit.flow(0., &state)?;
            let (g, cap) = self.circuit.transient_jacobians(0., &state)?;
            let carrier = gain * phases::root(theta);
            for (r, flow) in residual.into_iter().enumerate() {
                let recent = q[r] - prev[r];
                let previous = prev[r] - older[r];
                let fast: f64 = cap.row(r).iter().map(|&(col, c)| c * velocity[col]).sum();
                let defect = flow - (self.drive[r] * carrier).re
                    + fast
                    + self.inv_two_dt * (3. * recent - previous);
                check(r, defect, &state, [g.row(r), cap.row(r)], recent, previous)?;
            }
        }
        Ok(q)
    }

    fn step(
        &self,
        x: &mut [Vec<f64>],
        prev: &[Vec<f64>],
        older: &[Vec<f64>],
        gain: Z,
    ) -> Result<Vec<Vec<f64>>> {
        let m = x.len();
        let dim = x[0].len();
        let inv = self.inv_two_dt;
        for _ in 0..32 {
            let q = self.charges(x)?;
            let mut jac = Matrix::new(dim * m);
            let mut rhs = vec![0.; dim * m];
            for j in 0..m {
                let residual = self.balance(j, &x[j], &q, &prev[j], &older[j], gain)?;
                let (g, cap) = self.circuit.transient_jacobians(0., &x[j])?;
                for (r, value) in residual.into_iter().enumerate() {
                    let row = j * dim + r;
                    rhs[row] = -value;
                    for &(col, val) in g.row(r) {
                        jac.add(row, j * dim + col, val);
                    }
                    for l in 0..m {
                        let d = self.derivative[(l + m - j) % m];
                        let factor = if l == j { 3. * inv } else { d };
                        for &(col, val) in cap.row(r) {
                            jac.add(l * dim + r, j * dim + col, factor * val);
                        }
                    }
                }
            }
            let (update, _) = linear::solve(&jac, &rhs, &Backend::Sparse)?;
            let mut converged = true;
            for (v, d) in x.iter_mut().flatten().zip(update) {
                *v += d;
                if !v.is_finite() {
                    return Err("non-finite IQ state".into());
                }
                converged &= d.abs() <= 1e-13 + 1e-10 * v.abs();
            }
            if converged {
                return self.charges(x);
            }
        }
        Err("complex-drive charge iteration did not converge".into())
    }

    fn frame(&self, x: &[Vec<f64>], k: usize) -> Result<HarmonicBalance> {
        let m = x.len();
        let mut harmonics = vec![vec![Z::default(); x[0].len()]; k + 1];
        for r in 0..x[0].len() {
            let mut peak = 0_f64;
            for h in 0..=m / 2 {
                let mut z = Z::default();
                for (j, v) in x.iter().enumerate() {
                    z += self.roots[j * h % m].conj() * (v[r] - x[0][r]);
                }
                z = z * (1. / m as f64);
                if h == 0 {
                    z.re += x[0][r];
                } else if h <= k {
                    peak = peak.max(z.abs());
                }
                if let Some(block) = harmonics.get_mut(h) {
                    block[r] = z;
                } else if z.abs() > 1e-12 + 1e-6 * peak + 64. * f64::EPSILON * x[0][r].abs() {
                    return Err(
                        format!("IQ envelope harmonic truncation at K={k} (harmonic {h})").into(),
                    );
                }
            }
        }
        Ok(HarmonicBalance {
            frequency_hz: self.f,
            harmonics,
            fft_size: m,
        })
    }
}
