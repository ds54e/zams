//! Two-dimensional, one-sided output noise. Fold independent stationary
//! inputs after modulation by both the device and the adjoint envelopes.
use super::super::{qp::Torus, stability, CertifiedQp, HbInputDiagnostic, QpHarmonicBalance};
use super::{
    error, Band, Circuit, ComplexSum, HbCrossNoisePoint, Node, NoiseSource, PowerLaw, Result,
    Trace, GROUND, Z,
};

struct NoiseGrid {
    grid: Torus,
    shifted: bool,
    sources: Vec<Vec<NoiseSource>>,
}

fn half(orbit: &QpHarmonicBalance, (a, b): (i32, i32)) -> bool {
    orbit.indices.binary_search(&(2 * a, 2 * b)).is_ok()
        || orbit.indices.binary_search(&(-2 * a, -2 * b)).is_ok()
}

impl NoiseGrid {
    fn sample(
        c: &Circuit,
        orbit: &QpHarmonicBalance,
        shifted: bool,
        flicker: bool,
    ) -> Result<Self> {
        let mut grid = orbit.conversion_grid(c.core.init.len())?;
        let mut harmonics = orbit.harmonics.clone();
        if shifted {
            grid.size = grid.size.map(|n| n + 1);
            for (&key, block) in orbit.indices.iter().zip(&mut harmonics) {
                let rotation = grid.rotation(key);
                for v in block {
                    *v = *v * rotation;
                }
            }
        }
        let sources = grid
            .synthesize(&harmonics)
            .iter()
            .map(|state| c.periodic_model_noise(0., state, flicker))
            .collect::<Result<_>>()?;
        Ok(Self {
            grid,
            shifted,
            sources,
        })
    }

    fn envelope(&self, orbit: &QpHarmonicBalance, adjoint: &[Z], limited: bool) -> Vec<Vec<Z>> {
        let dim = orbit.harmonics[0].len();
        let mut rows = vec![vec![Z::default(); self.sources.len()]; dim];
        for (key, block) in orbit.signed_indices().zip(adjoint.chunks_exact(dim)) {
            if limited && !half(orbit, key) {
                continue;
            }
            let bin = self.grid.slot(key.0, key.1);
            for (row, &z) in rows.iter_mut().zip(block) {
                row[bin] = if self.shifted {
                    z * self.grid.rotation(key)
                } else {
                    z
                };
            }
        }
        for row in &mut rows {
            self.grid.transform(row, true);
        }
        rows
    }

    fn project(
        &self,
        c: &Circuit,
        orbit: &QpHarmonicBalance,
        hz: f64,
        adjoints: &[Vec<Z>],
    ) -> Result<[Band; 2]> {
        let dim = c.core.init.len();
        let weights = [false, true].map(|limited| {
            adjoints
                .iter()
                .map(|v| self.envelope(orbit, v, limited))
                .collect::<Vec<_>>()
        });
        let mut bands: [Band; 2] = Default::default();
        let mut laws = Vec::new();
        let mut traces: Vec<Trace> = Vec::new();
        let mut pairs: Vec<Vec<[[crate::noise::PairGain; 2]; 2]>> = Vec::new();
        for (i, sources) in self.sources.iter().enumerate() {
            let mut index = 0;
            let mut pair_index = 0;
            let weight = |j: usize, a: usize, node: Node| -> ComplexSum {
                if node == GROUND {
                    ComplexSum::default()
                } else {
                    weights[j][a % adjoints.len()][node.0][i].into()
                }
            };
            for source in sources {
                if let Some(pair) = source.pair(dim)? {
                    if i == 0 {
                        pairs.push(Vec::new());
                    }
                    let gains = std::array::from_fn(|j| {
                        std::array::from_fn(|a| {
                            crate::noise::PairGain::new(pair, |r| {
                                weight(j, a, c.noise_tape_row(r)).conj()
                            })
                        })
                    });
                    pairs
                        .get_mut(pair_index)
                        .ok_or_else(|| error("QP noise drain/gate count changed"))?
                        .push(gains);
                    pair_index += 1;
                    continue;
                }
                let law = source.power_law(dim)?;
                let amplitude = if let Some(law) = law {
                    if i == 0 {
                        laws.push((law.exp, source.rows.iter().map(|r| r.0).collect::<Vec<_>>()));
                        traces.push(Trace::default());
                    }
                    if !laws.get(index).is_some_and(|(exp, nodes)| {
                        *exp == law.exp && nodes.iter().copied().eq(source.rows.iter().map(|r| r.0))
                    }) {
                        return Err(error("QP noise power law changed terminals or exponent"));
                    }
                    law.pwr.sqrt()
                } else {
                    source.white_density(dim)?.sqrt()
                };
                for (j, band) in bands.iter_mut().enumerate() {
                    let gains = std::array::from_fn(|a| {
                        let mut gain = ComplexSum::default();
                        let mut norm = 0.;
                        for &(node, w) in &source.rows {
                            let h = weight(j, a, c.residual_row(node));
                            gain.add_scaled(h, Z::new(w, 0.));
                            norm += h.value().abs() * w.abs();
                        }
                        band.floor[usize::from(law.is_some())][a] +=
                            (32. * f64::EPSILON * norm * amplitude).powi(2);
                        gain.value() * amplitude
                    });
                    if law.is_some() {
                        for (trace, z) in traces[index][j].iter_mut().zip(gains) {
                            trace.push(z);
                        }
                    } else {
                        band.white.add_mode(gains.map(Z::conj));
                    }
                }
                index += usize::from(law.is_some());
            }
            if index != laws.len() || pair_index != pairs.len() {
                return Err(error("QP noise source count changed"));
            }
        }
        let n = self.sources.len();
        for band in &mut bands {
            band.white.average(n);
            for x in band.floor.iter_mut().flatten() {
                *x /= n as f64;
            }
        }
        for trace in &mut traces {
            for row in trace.iter_mut().flatten() {
                self.grid.transform(row, false);
            }
        }
        let [n1, n2] = self.grid.size;
        let [f1, f2] = orbit.frequencies_hz;
        let range = |n: usize| {
            let k = (n / 2) as i32;
            -k..=k
        };
        for a in range(n1) {
            for b in range(n2) {
                let nyquist =
                    2 * a.unsigned_abs() as usize == n1 || 2 * b.unsigned_abs() as usize == n2;
                let bin = self.grid.slot(a, b);
                let (u, v) = (f64::from(a) * f1, f64::from(b) * f2);
                let f = hz + f64::from(a).mul_add(f1, v);
                let rotation = if self.shifted {
                    self.grid.rotation((a, b))
                } else {
                    Z::new(1., 0.)
                };
                for (j, band) in bands.iter_mut().enumerate() {
                    for (trace, (exp, _)) in traces.iter().zip(&laws) {
                        if nyquist {
                            band.modes.push([Z::default(); 2]);
                            continue;
                        }
                        if f.abs() <= 64. * f64::EPSILON * hz.max(u.abs()).max(v.abs()) {
                            return Err(HbInputDiagnostic::NoiseSingularity.error(format!(
                                "QP flicker sideband ({a},{b}) unresolved near zero Hz"
                            )));
                        }
                        let scale = PowerLaw {
                            pwr: 1.,
                            exp: exp * 0.5,
                        }
                        .density(f.abs())?;
                        let gains = trace[j]
                            .each_ref()
                            .map(|row| row[bin].conj() * scale * rotation);
                        band.colored.add_mode(gains);
                        band.modes.push(gains);
                    }
                    for pair in &pairs {
                        let mut gains = [ComplexSum::default(); 2];
                        if !nyquist {
                            for (i, sample) in pair.iter().enumerate() {
                                let angle = std::f64::consts::TAU
                                    * (f64::from(a) * (i / n2) as f64 / n1 as f64
                                        + f64::from(b) * (i % n2) as f64 / n2 as f64);
                                let phasor =
                                    super::super::phase(angle) * rotation * (1. / n as f64);
                                for (sum, p) in gains.iter_mut().zip(sample[j]) {
                                    sum.add_product(p.at(f), phasor);
                                }
                            }
                        }
                        let gains = gains.map(ComplexSum::value);
                        band.white.add_mode(gains);
                        band.pair_modes.push(gains);
                    }
                }
            }
        }
        Ok(bands)
    }
}

impl Circuit {
    /// Output PSD for two differential readouts. Only solver-owned,
    /// refinement-checked spectra can enter the stability and noise gates.
    pub fn hb_qpnoise_devices(
        &self,
        cert: &CertifiedQp,
        hz: f64,
        probes: [(Node, Node); 2],
    ) -> Result<HbCrossNoisePoint> {
        Ok(self.hb_qpnoise_sweep(cert, &[hz], probes)?.remove(0))
    }

    /// Reuse both Jacobian sampling grids and device noise samples across
    /// offsets. Frequency-dependent diagonal factors are refreshed per point.
    pub fn hb_qpnoise_sweep(
        &self,
        cert: &CertifiedQp,
        frequencies: &[f64],
        probes: [(Node, Node); 2],
    ) -> Result<Vec<HbCrossNoisePoint>> {
        self.hb_qpnoise_models(cert, frequencies, probes, true)
    }

    /// Select whether the QP spectrum includes model flicker.
    pub fn hb_qpnoise_models(
        &self,
        cert: &CertifiedQp,
        frequencies: &[f64],
        probes: [(Node, Node); 2],
        flicker: bool,
    ) -> Result<Vec<HbCrossNoisePoint>> {
        self.reject_bjt_ptf("HB QPNoise")?;
        let orbit = cert.orbit();
        cert.validate(self, orbit)?;
        if probes.contains(&(GROUND, GROUND))
            || frequencies.is_empty()
            || frequencies.iter().any(|f| !f.is_finite() || *f < 0.)
        {
            return Err(error("invalid QP noise probe or frequency"));
        }
        let mut selectors = vec![self.output_selector(probes[0])?];
        if probes[0] != probes[1] {
            selectors.push(self.output_selector(probes[1])?);
        }
        stability::check_qp(self, orbit)?;
        let plan = self.prepare_qp_conversion(orbit, None, 0)?;
        let grid = NoiseGrid::sample(self, orbit, false, flicker)?;
        let check = NoiseGrid::sample(self, orbit, true, flicker)?;
        let [f1, f2] = orbit.frequencies_hz;
        let dim = self.core.init.len();
        frequencies
            .iter()
            .map(|&hz| {
                let sidebands: Vec<_> = orbit
                    .signed_indices()
                    .map(|(a, b)| hz + f64::from(a).mul_add(f1, f64::from(b) * f2))
                    .collect();
                self.check_qp_bins(orbit.signed_indices().zip(sidebands.iter().copied()))?;
                let mut sorted = sidebands.clone();
                sorted.sort_unstable_by(f64::total_cmp);
                if sorted.windows(2).any(|p| p[0] == p[1]) {
                    return Err(error("QP noise signed sideband collision"));
                }
                let system = plan.factor(self, sidebands.into_iter())?;
                let adjoints = selectors
                    .iter()
                    .map(|s| system.readout_adjoint(s, &mut Default::default()))
                    .collect::<Result<Vec<_>>>()?;
                let mut bands = grid.project(self, orbit, hz, &adjoints)?;
                let verify = check.project(self, orbit, hz, &adjoints)?;
                if bands.iter().zip(&verify).any(|(a, b)| !a.agrees(b)) {
                    return Err(error("unresolved QP noise average on shifted torus"));
                }
                for (j, (key, fh)) in orbit.signed_indices().zip(system.frequencies()).enumerate() {
                    self.add_channel_noise(
                        fh,
                        half(orbit, key),
                        &mut bands,
                        None,
                        |gain, i, row, amplitude| {
                            let h = adjoints[i % adjoints.len()][j * dim + row.0];
                            gain.add_product(h.conj(), amplitude);
                        },
                    )?;
                }
                HbCrossNoisePoint::from_bands(&bands, "non-finite QP noise spectrum")
            })
            .collect()
    }
}
