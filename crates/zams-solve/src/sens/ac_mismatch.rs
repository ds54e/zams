//! Small-signal mismatch from physical parameter gradients and shared real draws.
use std::collections::{HashMap, HashSet};

use super::dc_mismatch::{compensated_sum, factor_correlation, CorrelationFactor};
use super::{Backend, Circuit, Device, Pair, Partials, SensitivityPoint, SourceBias, Stamp, Z};
use crate::{adjoint::ScopedParam, error, Result};

#[derive(Clone, Debug)]
pub enum AcMismatchParameter {
    /// Model or instance card parameter of one flattened OSDI instance.
    Osdi(ScopedParam),
    /// Case-insensitive flattened R, C, L, K or controlled gain name, switch
    /// .ron or .roff, source .dc, .acmag or .acphase (degrees), or diode
    /// .rs, .is, .vt, .cjo, .vj or .m. MOS1 accepts .w, .l, .vth0
    /// (signed), .kp, .lambda and .tox where present. A bare
    /// source name selects its DC value. Depletion axes require nonzero CJO.
    Primitive(String),
}

impl From<ScopedParam> for AcMismatchParameter {
    fn from(p: ScopedParam) -> Self {
        Self::Osdi(p)
    }
}

#[derive(Debug)]
pub struct AcMismatch {
    /// Names and nominal card values in requested parameter order.
    pub parameters: Vec<(String, f64)>,
    pub points: Vec<AcMismatchPoint>,
}

#[derive(Debug)]
pub struct AcMismatchPoint {
    pub frequency_hz: f64,
    pub output: Z,
    /// Complex output derivative per unit of each real card parameter.
    pub derivatives: Vec<Z>,
    /// Complex output change per standardized real draw, s = Aᵀ g.
    pub sensitivities: Vec<Z>,
    /// B R Bᵀ in squared output units, with B's rows ordered real, imaginary.
    pub covariance: [[f64; 2]; 2],
    /// RMS complex output error, sqrt(sᴴ R s).
    pub rms: f64,
    /// First-order polar standard deviations, absent at a null, within
    /// the cancellation floor of the AC drives, or on relative overflow.
    pub polar: Option<AcMismatchPolar>,
}

#[derive(Clone, Debug)]
pub struct AcMismatchPolar {
    pub magnitude: f64,
    pub db: f64,
    pub phase_deg: f64,
}

pub(in crate::circuit) fn ac_projection(
    parameters: &[AcMismatchParameter],
    draws: &[impl AsRef<[(usize, f64)]>],
    correlation: Option<&[Vec<f64>]>,
) -> Result<Option<CorrelationFactor>> {
    if parameters.is_empty() || draws.is_empty() {
        return Err(error("mismatch needs at least one parameter and draw"));
    }
    for &(i, a) in draws.iter().flat_map(|column| column.as_ref()) {
        if i >= parameters.len() || !a.is_finite() {
            return Err(error("invalid mismatch projection index or loading"));
        }
    }
    correlation
        .map(|r| factor_correlation(r, draws.len()))
        .transpose()
}

pub(in crate::circuit) fn project_draws(
    derivatives: &[Z],
    draws: &[impl AsRef<[(usize, f64)]>],
) -> Result<Vec<Z>> {
    let sensitivities = draws
        .iter()
        .map(|column| {
            let terms = column.as_ref().iter().map(|&(i, a)| derivatives[i] * a);
            Z::new(
                compensated_sum(terms.clone().map(|z| z.re)),
                compensated_sum(terms.map(|z| z.im)),
            )
        })
        .collect::<Vec<_>>();
    if sensitivities.iter().any(|z| !z.is_finite()) {
        return Err(error("non-finite mismatch draw sensitivity"));
    }

    Ok(sensitivities)
}

impl Circuit {
    /// Project AC voltage-difference or branch-current gradients onto real draws.
    /// Each column of A lists (parameter index, signed loading in card units)
    /// for one draw. Repeated entries add. R is a symmetric PSD correlation
    /// matrix in draw order, or identity when omitted. Frequencies are in Hz.
    pub fn ac_mismatch(
        &self,
        frequencies: &[f64],
        output: Pair,
        parameters: &[AcMismatchParameter],
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
        backend: &Backend,
    ) -> Result<AcMismatch> {
        let factor = ac_projection(parameters, draws, correlation)?;
        let path = self.ac_experiment(output, self.ac_rhs(None)?)?;
        let drives: Vec<_> = self
            .core
            .named_sources
            .values()
            .filter(|s| s.ac != Z::default())
            .map(|s| (self.source_rows(s.index), s.ac.abs()))
            .collect();
        let draws: Vec<_> = draws.iter().map(AsRef::as_ref).collect();
        let result = self.ac_experiments(
            frequencies,
            backend,
            |c, bias| c.ac_mismatch_partials(parameters, bias),
            |hz, point, adjoint| {
                let mut p = AcMismatchPoint::project(hz, point, &draws, factor.as_ref())?;
                // Refer each drive to the probe before comparing magnitudes.
                // This preserves real attenuation and ignores unrelated sources.
                let output = p.output.abs();
                if drives.len() > 1
                    && drives.iter().any(|&(rows, magnitude)| {
                        output <= 1e-12 * super::difference(adjoint, rows).abs() * magnitude
                    })
                {
                    p.polar = None;
                }
                Ok(p)
            },
            |solve| solve(&path),
        )?;
        Ok(AcMismatch {
            parameters: result.parameters,
            points: result.points,
        })
    }

    pub(super) fn ac_mismatch_partials(
        &self,
        parameters: &[AcMismatchParameter],
        bias: &[f64],
    ) -> Result<Partials> {
        let names: HashSet<_> = parameters
            .iter()
            .filter_map(|p| match p {
                AcMismatchParameter::Primitive(name) => Some(name.to_ascii_lowercase()),
                _ => None,
            })
            .collect();
        let owners: HashSet<_> = names
            .iter()
            .filter_map(|s| s.rsplit_once('.').map(|(n, _)| n))
            .collect();
        let source_requested = |name: &str| names.contains(name) || owners.contains(name);
        let mut recorded = HashSet::new();
        let primitives = self
            .core
            .sens_devices
            .iter()
            .filter(|(name, device)| {
                let name = name.to_ascii_lowercase();
                match device {
                    Device::Source { index: i, .. } => {
                        recorded.insert(*i);
                        source_requested(&name)
                    }
                    Device::Resistor(..)
                    | Device::DiodeSeries(..)
                    | Device::Mutual { .. }
                    | Device::Capacitor(_)
                    | Device::Inductor(_)
                    | Device::Gain { .. } => names.contains(&name),
                    Device::Diode { .. } | Device::FoundryDiode(_) | Device::Switch(_) => {
                        owners.contains(name.as_str())
                    }
                    Device::Mos1(..) => owners.contains(name.as_str()),
                    Device::Osdi(_) => false,
                }
            })
            .collect::<Vec<_>>();
        // Builder-created sources have a rectangular excitation and no SPICE polar card.
        let sources: Vec<_> = self
            .core
            .named_sources
            .iter()
            .filter(|(name, source)| !recorded.contains(&source.index) && source_requested(name))
            .map(|(name, source)| {
                let z = source.ac;
                let polar = Some((z.abs(), z.im.atan2(z.re).to_degrees()));
                (
                    name.clone(),
                    Device::Source {
                        index: source.index,
                        polar,
                        bias_axis: SourceBias::Independent,
                    },
                )
            })
            .collect();
        // Each K stamp needs both windings, and each winding derivative
        // includes its K stamps. Never stamp a requested L or K twice.
        let mut dependencies = Vec::new();
        if primitives
            .iter()
            .any(|(_, d)| matches!(d, Device::Inductor(_) | Device::Mutual { .. }))
        {
            dependencies.extend(self.core.sens_devices.iter().filter(|(name, d)| {
                matches!(d, Device::Inductor(_) | Device::Mutual { .. })
                    && !names.contains(&name.to_ascii_lowercase())
            }));
        }
        let devices = primitives
            .into_iter()
            .chain(&sources)
            .chain(dependencies.iter().copied());
        let primitives = self.collect_partials_with_diode_filter(bias, true, devices, |label| {
            names.contains(&label.to_ascii_lowercase())
        })?;
        // Each trailing L or K contributes one auxiliary label.
        let labels = &primitives.labels[..primitives.labels.len() - dependencies.len()];
        let mut lookup = HashMap::new();
        let mut register = |key, i| {
            lookup
                .entry(key)
                .and_modify(|entry| *entry = None)
                .or_insert(Some(i));
        };
        for (i, (name, _)) in labels.iter().enumerate() {
            let name = name.to_ascii_lowercase();
            if let Some(bare) = name.strip_suffix(".dc") {
                if self.core.named_sources.contains_key(bare) {
                    register(bare.to_owned(), i);
                }
            }
            register(name, i);
        }
        let mut parts = Partials::default();
        let mut selected = vec![Vec::new(); primitives.labels.len()];
        for p in parameters {
            match p {
                AcMismatchParameter::Primitive(name) => {
                    let Some(&index) = lookup.get(name.to_ascii_lowercase().as_str()) else {
                        return Err(error(format!(
                            "unknown or unsupported AC mismatch axis {name}"
                        )));
                    };
                    let i =
                        index.ok_or_else(|| error(format!("ambiguous AC mismatch axis {name}")))?;
                    let (label, value) = &primitives.labels[i];
                    if !value.is_finite() {
                        return Err(error(format!("non-finite AC mismatch parameter {name}")));
                    }
                    selected[i].push(parts.label(label, *value));
                }
                AcMismatchParameter::Osdi(axis) => {
                    let stencil = self.mismatch_stencil(axis)?;
                    self.osdi_partials(axis.instance, [stencil], bias, true, &mut parts)?;
                }
            }
        }
        parts.route_rows(self);
        // collect_partials already routed primitive rows. Replicate stamps for
        // repeated requests without combining the physical coordinates.
        for stamp in primitives.stamps {
            for &param in &selected[stamp.param] {
                parts.stamps.push(Stamp { param, ..stamp });
            }
        }
        Ok(parts)
    }
}

impl AcMismatchPoint {
    pub(super) fn project(
        hz: f64,
        point: SensitivityPoint,
        draws: &[impl AsRef<[(usize, f64)]>],
        factor: Option<&CorrelationFactor>,
    ) -> Result<Self> {
        let sensitivities = project_draws(&point.derivatives, draws)?;
        Self::from_draws(hz, point.output, point.derivatives, sensitivities, factor)
    }

    pub(super) fn from_draws(
        frequency_hz: f64,
        output: Z,
        derivatives: Vec<Z>,
        sensitivities: Vec<Z>,
        factor: Option<&CorrelationFactor>,
    ) -> Result<Self> {
        let (covariance, [re, im], polar) = statistics(output, &sensitivities, factor)?;
        Ok(Self {
            frequency_hz,
            output,
            derivatives,
            sensitivities,
            covariance,
            rms: re.hypot(im),
            polar,
        })
    }
}

type Covariance = [[f64; 2]; 2];

pub(in crate::circuit) fn statistics(
    y: Z,
    s: &[Z],
    factor: Option<&CorrelationFactor>,
) -> Result<(Covariance, [f64; 2], Option<AcMismatchPolar>)> {
    // The two transformed rows have Gram matrix B R Bᵀ. Keeping the rows
    // also avoids subtracting large covariance terms for a small polar spread.
    let transform = |row: Vec<f64>| match factor {
        Some(f) => f.components(&row).collect(),
        None => row,
    };
    let re = transform(s.iter().map(|z| z.re).collect());
    let im = transform(s.iter().map(|z| z.im).collect());
    let dot = |a: &[f64], b: &[f64]| compensated_sum(a.iter().zip(b).map(|(x, y)| x * y));
    let (xx, xy, yy) = (dot(&re, &re), dot(&re, &im), dot(&im, &im));
    let norm = |a: &[f64]| a.iter().copied().fold(0., f64::hypot);
    let sigma = [norm(&re), norm(&im)];
    if ![xx, xy, yy, sigma[0], sigma[1]]
        .iter()
        .all(|v| v.is_finite())
    {
        return Err(error("non-finite Cartesian mismatch"));
    }
    let scale = y.re.abs().max(y.im.abs());
    let polar = if scale == 0. {
        None
    } else {
        let (x, y) = (y.re / scale, y.im / scale);
        let length = x.hypot(y);
        let (u, v) = (x / length, y / length);
        let mut magnitude = 0_f64;
        let mut tangent = 0_f64;
        for (&a, &b) in re.iter().zip(&im) {
            magnitude = magnitude.hypot(u * a + v * b);
            tangent = tangent.hypot(u * b - v * a);
        }
        // A subnormal output can still have a finite proportional spread.
        // Check the numerators against the scaled limit before division.
        let db_scale = 20. / std::f64::consts::LN_10;
        let limit = f64::MAX * scale.min(1.);
        if magnitude / length > limit / db_scale || tangent / length > limit.to_radians() {
            None
        } else {
            let db = (magnitude / length / scale) * db_scale;
            let phase_deg = (tangent / length / scale).to_degrees();
            (db.is_finite() && phase_deg.is_finite()).then_some(AcMismatchPolar {
                magnitude,
                db,
                phase_deg,
            })
        }
    };
    Ok(([[xx, xy], [xy, yy]], sigma, polar))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positive_pivot_survives_ac_projection_at_one_and_twenty_workers() -> Result<()> {
        let c = crate::parse_netlist("* direct drive\nV1 out 0 AC 1")?;
        let b = 1_f64.next_down();
        let a = b * 2_f64.powi(-26);
        let r = [vec![1., 0., b], vec![0., 1., a], vec![b, a, 1.]];
        let run = |workers| -> Result<Vec<_>> {
            c.set_osdi_workers(workers);
            let result = c.ac_mismatch(
                &[1.; 21],
                (c.node("out").unwrap(), crate::GROUND),
                &[AcMismatchParameter::Primitive("v1.acmag".into())],
                &[[(0, -b)], [(0, -a)], [(0, 1.)]],
                Some(&r),
                &Backend::Sparse,
            )?;
            let expected = (3. * 2_f64.powi(-106) - 2_f64.powi(-158)).sqrt();
            let mut bits = Vec::new();
            for p in result.points {
                assert!((p.rms / expected - 1.).abs() <= f64::EPSILON);
                let polar = p.polar.unwrap();
                assert_eq!(polar.magnitude, p.rms);
                bits.push([p.covariance[0][0], p.rms, polar.db].map(f64::to_bits));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn subnormal_output_preserves_cartesian_and_representable_polar_spreads() -> Result<()> {
        let y = Z::new(1e-320, 0.);
        for draw in [Z::new(1., 0.), Z::new(0., 1.)] {
            let (cov, [re, im], polar) = statistics(y, &[draw], None)?;
            assert_eq!(cov[0][0] + cov[1][1], 1.);
            assert_eq!(re.hypot(im), 1.);
            assert!(polar.is_none());
        }
        let (_, _, polar) = statistics(y, &[y], None)?;
        let polar = polar.unwrap();
        assert_eq!(polar.magnitude, y.re);
        assert_eq!(polar.db, 20. / std::f64::consts::LN_10);
        assert_eq!(polar.phase_deg, 0.);
        Ok(())
    }
}
