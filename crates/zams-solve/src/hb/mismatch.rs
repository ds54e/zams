//! Project periodic adjoints onto the same real draws across all harmonics.
use super::*;
use crate::circuit::sens::{ac_projection, project_draws, statistics};
use crate::AcMismatchPolar;
use std::collections::BTreeMap;

/// HB shares physical coordinates with AC. SIN sources use the HB card labels.
pub use crate::AcMismatchParameter as HbMismatchParameter;

#[derive(Debug)]
pub struct HbMismatch {
    /// Flattened labels and nominal card values in requested axis order.
    pub parameters: Vec<(String, f64)>,
    pub points: Vec<HbMismatchPoint>,
}

#[derive(Clone, Debug)]
pub struct HbMismatchPoint {
    pub harmonic: usize,
    pub frequency_hz: f64,
    /// Normalized Fourier coefficient, including its sign at DC.
    pub output: Z,
    /// Absolute derivatives in physical parameter order.
    pub derivatives: Vec<Z>,
    /// Complex changes per standardized real draw.
    pub sensitivities: Vec<Z>,
    /// Real/imaginary covariance, B R Bᵀ.
    pub covariance: [[f64; 2]; 2],
    pub sigma_re: f64,
    pub sigma_im: f64,
    pub rms: f64,
    /// Magnitude, dB and phase standard deviations. Absent at DC and at a null.
    pub polar: Option<AcMismatchPolar>,
    /// `20 log10 |X[h]/X[1]|` for h >= 2, absent at zero output or an unresolved carrier.
    pub hd_dbc: Option<f64>,
    /// Standard deviation of hd_dbc, including shared carrier variation.
    pub sigma_dbc: Option<f64>,
}

impl HarmonicBalance {
    /// Fundamental coefficient for distortion ratios, if distinguishable
    /// from roundoff in the full AC spectrum of this differential output.
    pub fn resolved_carrier(&self, output: (Node, Node)) -> Option<Z> {
        let carrier = difference(self.harmonics.get(1)?, output);
        let peak = self.harmonics[1..]
            .iter()
            .map(|band| difference(band, output).abs())
            .fold(0., f64::max);
        (carrier.abs() > 64. * f64::EPSILON * peak).then_some(carrier)
    }
}

const DIODE_AXES: [&str; 5] = ["is", "vt", "cjo", "vj", "m"];

// With no selection, append in legacy hb_sensitivities order. Otherwise route
// primitive stamps into every requested occurrence of the physical coordinate.
#[derive(Default)]
pub(super) struct Columns<'a> {
    pub(super) axes: Option<&'a [HbMismatchParameter]>,
    pub(super) labels: Vec<(String, f64)>,
    requested: BTreeMap<String, Vec<usize>>,
}

impl<'a> Columns<'a> {
    fn selected(circuit: &Circuit, axes: &'a [HbMismatchParameter]) -> Self {
        let mut result = Self {
            axes: Some(axes),
            labels: vec![Default::default(); axes.len()],
            ..Self::default()
        };
        for (j, axis) in axes.iter().enumerate() {
            if let HbMismatchParameter::Primitive(name) = axis {
                let mut key = name.to_ascii_lowercase();
                if circuit.core.named_sources.contains_key(&key) {
                    key.push_str(".dc");
                }
                result.requested.entry(key).or_default().push(j);
            }
        }
        result
    }

    pub(super) fn wants_diode(&self, name: &str) -> bool {
        self.axes.is_none()
            || DIODE_AXES
                .iter()
                .any(|s| self.requested.contains_key(&format!("{name}.{s}")))
    }

    pub(super) fn register(&mut self, name: String, value: f64) -> Result<Vec<usize>> {
        if self.axes.is_none() {
            self.labels.push((name, value));
            return Ok(vec![self.labels.len() - 1]);
        }
        let name = name.to_ascii_lowercase();
        let targets = self.requested.get(&name).cloned().unwrap_or_default();
        for &j in &targets {
            if !self.labels[j].0.is_empty() {
                return Err(error(format!("ambiguous HB mismatch axis {name}")));
            }
            if !value.is_finite() {
                return Err(error(format!("non-finite HB mismatch axis {name}")));
            }
            self.labels[j] = (name.clone(), value);
        }
        Ok(targets)
    }
}

impl Circuit {
    /// Large-signal mismatch about a driven [HarmonicBalance] orbit. Harmonics
    /// follow request order including repeats. For distortion the fundamental
    /// is solved even when omitted. Output units follow [Self::hb_sensitivity].
    ///
    /// Use scoped instance/model parameters or case-insensitive HB primitive
    /// labels (including K, diode .is/.vt/.cjo/.vj/.m, DC .dc and SIN
    /// .offset/.amplitude/.phase in degrees). Each sparse draw lists signed
    /// (parameter index, loading) pairs in absolute card units, e.g. a Pelgrom
    /// sigma A/sqrt(area). Correlation is symmetric PSD in draw order, default
    /// identity. All quadratures and harmonics share these real draws.
    pub fn hb_mismatch(
        &self,
        orbit: &HarmonicBalance,
        harmonics: &[usize],
        output: (Node, Node),
        parameters: &[HbMismatchParameter],
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
    ) -> Result<HbMismatch> {
        let (mut unique, mut indices) = Self::hb_readouts(orbit, harmonics)?;
        // An exponential BJT junction can mix retained harmonics out to
        // their sums even when the orbit itself is already resolved. Keep
        // those sidebands in the adjoint, without changing the readout bins.
        let k = orbit.harmonics.len() - 1;
        let knees = ChargeKnees::new(self, &orbit.harmonics);
        let adjoint_order = if self.core.bjts.is_empty() {
            knees.adjoint_order(k)
        } else {
            (2 * k).min(MAX_HARMONICS)
        };
        let distortion = unique.iter().any(|&h| h >= 2);
        if distortion && indices[1] == usize::MAX {
            indices[1] = unique.len();
            unique.push(1);
        }
        // check_batch_bytes already charges a SensitivityPoint and its
        // derivative row per request. Add the larger header, draw rows,
        // carrier and statistics scratch, and the optional LDL workspace.
        let n = draws.len();
        let draw_bytes = n.saturating_mul(size_of::<Z>());
        let header = size_of::<HbMismatchPoint>() - size_of::<crate::SensitivityPoint>();
        let mut extra = harmonics
            .len()
            .saturating_mul(header.saturating_add(draw_bytes))
            .saturating_add(draw_bytes.saturating_mul(2 + usize::from(distortion)));
        if correlation.is_some() {
            extra = extra
                .saturating_add(n.saturating_mul(draw_bytes.saturating_add(size_of::<Vec<f64>>())));
        }
        // Bound the result before allocating the axis lookup. Only actual
        // selected nonlinear devices cause the two phase grids to be built.
        let preflight = |sampled: bool| {
            let bytes = check_batch_bytes(
                adjoint_order,
                self.core.init.len(),
                &unique,
                harmonics.len(),
                sampled.then(|| knees.projection_grid(adjoint_order)),
                parameters.len(),
            )?;
            check_budget(bytes.saturating_add(extra))
        };
        let osdi = parameters
            .iter()
            .any(|p| matches!(p, HbMismatchParameter::Osdi(_)));
        preflight(osdi)?;
        let mut columns = Columns::selected(self, parameters);
        if !osdi
            && self
                .core
                .sens_devices
                .iter()
                .any(|(name, d)| matches!(d, Device::Diode { .. }) && columns.wants_diode(name))
        {
            preflight(true)?;
        }
        let factor = ac_projection(parameters, draws, correlation)?;
        let rows =
            self.hb_derivatives(orbit, adjoint_order, &knees, &unique, output, &mut columns)?;
        let y = |h: usize| difference(&orbit.harmonics[h], output);
        if unique.iter().any(|&h| !y(h).is_finite())
            || rows.iter().flatten().any(|z| !z.is_finite())
        {
            return Err(error("non-finite HB mismatch result"));
        }
        let resolved = distortion && orbit.resolved_carrier(output).is_some();
        let carrier = if distortion {
            project_draws(&rows[indices[1]], draws)?
        } else {
            Vec::new()
        };
        let mut first = [usize::MAX; MAX_HARMONICS + 1];
        let mut points: Vec<HbMismatchPoint> = Vec::with_capacity(harmonics.len());
        for &h in harmonics {
            if first[h] != usize::MAX {
                points.push(points[first[h]].clone());
                continue;
            }
            first[h] = points.len();
            let derivatives = rows[indices[h]].clone();
            let output = y(h);
            let sensitivities = if h == 1 && distortion {
                carrier.clone()
            } else {
                project_draws(&derivatives, draws)?
            };
            let (covariance, [sigma_re, sigma_im], polar) =
                statistics(output, &sensitivities, factor.as_ref())?;
            let mut hd_dbc = None;
            let mut sigma_dbc = None;
            if h >= 2 && output != Z::default() && resolved {
                let log = |z: Z| {
                    let scale = z.re.abs().max(z.im.abs());
                    scale.log10() + (z.re / scale).hypot(z.im / scale).log10()
                };
                hd_dbc = Some(20. * (log(output) - log(y(1))));
                // d ln |X| = Re(dX/X). Subtract before taking the R norm.
                let delta: Vec<_> = sensitivities
                    .iter()
                    .zip(&carrier)
                    .map(|(&a, &b)| (a / output).re - (b / y(1)).re)
                    .collect();
                let norm = match &factor {
                    Some(f) => f.components(&delta).fold(0., f64::hypot),
                    None => delta.into_iter().fold(0., f64::hypot),
                };
                let sigma = norm * (20. / std::f64::consts::LN_10);
                sigma_dbc = sigma.is_finite().then_some(sigma);
            }
            points.push(HbMismatchPoint {
                harmonic: h,
                frequency_hz: h as f64 * orbit.frequency_hz,
                output,
                derivatives,
                sensitivities,
                covariance,
                sigma_re,
                sigma_im,
                rms: sigma_re.hypot(sigma_im),
                polar: if h == 0 { None } else { polar },
                hd_dbc,
                sigma_dbc,
            });
        }
        Ok(HbMismatch {
            parameters: columns.labels,
            points,
        })
    }
}
