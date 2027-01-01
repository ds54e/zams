//! PSP103's private flow carries a normalized random draw. OpenVAF
//! differentiates G(V) * V_NOI but exports the correlated DI/SI gain
//! only as a small-signal coefficient, with no bias partials.
use super::*;

pub(super) struct Induced {
    noi: usize,
    flow: usize,
    dg: Vec<f64>,
    channel: Vec<Channel>,
}

struct Channel {
    slot: usize,
    gain: f64,
    gradient: Vec<f64>,
}

impl OsdiArena {
    pub(super) fn induced_transfer(
        &mut self,
        noi: usize,
        flow: usize,
        time: f64,
        flags: u32,
        bias: EvalBias,
    ) -> Result<Induced> {
        let v = self.storage.values(self.input())[..self.active_nodes()].to_vec();
        let image = self.snapshot();
        // These are read-only probes. Run the actual Newton evaluation last,
        // with its original input and history, also on residual-only passes.
        let map = self.scatter.clone();
        let mut probe = |x: &[f64]| -> Result<(Vec<f64>, f64)> {
            self.restore(&image)?;
            self.prepare_local(x)?;
            self.eval_prepared(time, flags, bias, EvalMode::NoiseSources)?;
            Ok((
                self.storage.values(self.model().layout.jac[0]).to_vec(),
                self.noi_conductance(noi)?.sqrt(),
            ))
        };
        let result = (|| {
            let mut dg = vec![0.; v.len()];
            let mut channel = Vec::new();
            // Thermal columns are absolute and cannot share a voltage offset.
            let mut cols = if map.has_thermal {
                vec![GROUND]
            } else {
                Vec::new()
            };
            for (slot, &(row, col)) in map.jacobian.iter().enumerate() {
                if col as usize == flow && row != GROUND && row != col && row as usize != noi {
                    channel.push(Channel {
                        slot,
                        gain: 0.,
                        gradient: vec![0.; v.len()],
                    });
                }
                if row as usize == noi
                    && col as usize != noi
                    && col as usize != flow
                    && !cols.contains(&col)
                {
                    cols.push(col);
                }
            }
            if v[flow] != 0. {
                // A unit NOI voltage exposes dG/dV even when the actual
                // iterate has zero NOI voltage. Sum collapsed columns.
                let mut unit = v.clone();
                unit[noi] = 1.;
                let (jr, _) = probe(&unit)?;
                for (&(row, col), g) in map.jacobian.iter().zip(jr) {
                    if row as usize == noi
                        && col != GROUND
                        && col as usize != noi
                        && col as usize != flow
                    {
                        dg[col as usize] += g;
                    }
                }
            }
            if !channel.is_empty() {
                channel_transfer(&v, cols, &mut channel, probe)?;
            }
            Ok(Induced {
                noi,
                flow,
                dg,
                channel,
            })
        })();
        self.restore(&image)?;
        self.prepare_local(&v)?;
        result
    }

    pub(super) fn stamp_induced_noise(&mut self, transfer: Induced) -> Result<()> {
        let Induced {
            noi,
            flow,
            dg,
            channel,
        } = transfer;
        let g = self.noi_conductance(noi)?;
        let scale = g.sqrt();
        let solve = self.prev_solve();
        let draw = self.storage.values(solve)[flow];
        let layout = &self.lib.models[self.id as usize].layout;
        // Rebuild F_NOI without subtracting the unnormalized draw. The
        // flow diagonal stays algebraic, including at a zero iterate.
        self.storage.values_mut(layout.residual[0])[noi] = g * self.storage.values(solve)[noi];
        let map = &self.scatter.jacobian;
        for (k, &(row, col)) in map.iter().enumerate() {
            if col as usize != flow || row == GROUND || row == col {
                continue;
            }
            let path = channel.iter().find(|p| p.slot == k);
            let native = self.storage.values(layout.jac[0])[k];
            let gain = path.map_or(native * scale, |p| p.gain);
            self.storage.values_mut(layout.jac[0])[k] = gain;
            self.storage.values_mut(layout.residual[0])[row as usize] += gain * draw;
            if draw == 0. {
                continue;
            }
            // NOI has a constant incidence times sqrt(G). The channel
            // polynomial already includes normalization at every knot.
            // Add once per compact pair, even if several entries collapse.
            for (c, &slope) in dg.iter().enumerate() {
                let derivative = path.map_or(native * slope / (2. * scale), |p| p.gradient[c]);
                if derivative != 0. {
                    let j = map
                        .iter()
                        .position(|&pair| pair == (row, c as u32))
                        .ok_or_else(|| invalid("missing PSP103 transfer Jacobian entry"))?;
                    self.storage.values_mut(layout.jac[0])[j] += draw * derivative;
                }
            }
        }
        if self.gate_step_exponent != 0 {
            let min_step = f64::from_bits(u64::from(self.gate_step_exponent) << 52);
            let cap = map
                .iter()
                .zip(self.storage.values(layout.jac[1]))
                .filter(|((row, _), _)| *row as usize == noi)
                .map(|(_, c)| c.abs())
                .sum::<f64>();
            if unresolved_pole(g, cap, min_step) {
                // With SWIGN off, G is constant and C/G is shorter than
                // the resolution of even the smallest implicit step.
                // Solve the private balance in volts. Keep the held draw
                // and all terminal displacement charges and derivatives.
                self.storage.values_mut(layout.residual[0])[noi] /= g;
                self.storage.values_mut(layout.residual[1])[noi] = 0.;
                for (k, &(row, _)) in map.iter().enumerate() {
                    if row as usize == noi {
                        self.storage.values_mut(layout.jac[0])[k] /= g;
                        self.storage.values_mut(layout.jac[1])[k] = 0.;
                    }
                }
            }
        }
        Ok(())
    }
}

// The largest integration coefficient is 2/(gamma*h) for TR-BDF2.
// Require even an upper bound on k*C to round away in G + k*C.
fn unresolved_pole(g: f64, cap: f64, min_step: f64) -> bool {
    g + 4. * cap / min_step == g
}

// Use the same continuous quadratic for the channel residual and its
// analytical derivative. A fixed grid is essential: moving the knots with
// the Newton iterate would introduce unknown derivatives of the samples.
// Only the intrinsic bias columns of the NOI row enter the channel law.
fn channel_transfer(
    v: &[f64],
    mut nodes: Vec<u32>,
    paths: &mut [Channel],
    mut probe: impl FnMut(&[f64]) -> Result<(Vec<f64>, f64)>,
) -> Result<()> {
    // A dyadic interval close to eps^(1/3) V balances roundoff in the
    // gradient with the O(H^2) truncation error of a quadratic's slope.
    const H: f64 = 1. / (1 << 18) as f64;
    // Electrical biases are differences. Use ground if available, or
    // an intrinsic pin as reference so a common-mode shift has zero gain.
    let reference = match nodes.iter().position(|&n| n == GROUND) {
        Some(i) => nodes.swap_remove(i),
        None => nodes.pop().unwrap_or(GROUND),
    };
    let origin = v.get(reference as usize).copied().unwrap_or(0.);
    let mut cols: Vec<_> = nodes.into_iter().map(|n| n as usize).collect();
    // Sort fractional coordinates to select a simplex in the bias cube.
    // Successive vertices differ along just one coordinate.
    let mut corner = v.to_vec();
    for &c in &cols {
        corner[c] = origin + ((v[c] - origin) / H).floor() * H;
    }
    let fraction = |c: usize| (v[c] - corner[c]) / H;
    cols.sort_by(|&a, &b| fraction(b).total_cmp(&fraction(a)));
    let mut weights = Vec::new();
    let mut last = 1.;
    for &c in &cols {
        weights.push(last - fraction(c));
        last = fraction(c);
    }
    weights.push(last);
    // Interpolate the normalized gain. Applying the present sqrt(G) to
    // raw gains from across cutoff would amplify them by up to 1e20.
    let mut sample = |x: &[f64], paths: &[Channel]| -> Result<Vec<f64>> {
        let (jr, scale) = probe(x)?;
        Ok(paths.iter().map(|p| jr[p.slot] * scale).collect())
    };
    let mut vertices = Vec::new();
    for i in 0..weights.len() {
        vertices.push(sample(&corner, paths)?);
        if let Some(&c) = cols.get(i) {
            corner[c] += H;
        }
    }
    // P = sum_i w_i a_i + 4 sum_{i<j} w_i w_j (a_ij - (a_i+a_j)/2).
    // The a_ij are edge midpoint samples. Accumulate dP/dw alongside P.
    for &c in &cols {
        corner[c] -= H;
    }
    let mut partials = vertices.clone();
    for (i, &wi) in weights.iter().enumerate() {
        for (k, p) in paths.iter_mut().enumerate() {
            p.gain += wi * vertices[i][k];
        }
        for j in i + 1..weights.len() {
            corner[cols[j - 1]] += H / 2.;
            let mid = sample(&corner, paths)?;
            for (k, p) in paths.iter_mut().enumerate() {
                let curve = 4. * (mid[k] - 0.5 * (vertices[i][k] + vertices[j][k]));
                p.gain += wi * weights[j] * curve;
                partials[i][k] += weights[j] * curve;
                partials[j][k] += wi * curve;
            }
        }
        for &c in &cols[i..] {
            corner[c] -= H / 2.;
        }
        if let Some(&c) = cols.get(i) {
            corner[c] += H;
        }
    }
    for (i, &c) in cols.iter().enumerate() {
        for (k, p) in paths.iter_mut().enumerate() {
            let slope = (partials[i + 1][k] - partials[i][k]) / H;
            p.gradient[c] = slope;
            if reference != GROUND {
                p.gradient[reference as usize] -= slope;
            }
        }
    }
    Ok(())
}
