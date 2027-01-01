//! First-order DC output mismatch in physical parameter and draw-site coordinates.
use std::collections::{hash_map::Entry, HashMap};

use super::{voltage, Backend, Circuit, Device, Pair, ParameterStencil, Partials};
use crate::{adjoint::ScopedParam, error, linear::two_sum, Result};

/// A physical parameter of one flattened device.
#[derive(Clone, Debug)]
pub enum DcMismatchParameter {
    Osdi(ScopedParam),
    /// Case-insensitive flattened R, L or controlled gain name, MOS1
    /// .w, .l, .vth0 (signed), .kp, .lambda, .tox, diode
    /// .rs, .is or .vt, switch .ron or .roff, source .dc, BJT .is, .bf,
    /// .br, active .vaf/.rb/.rc/.re, JFET .vto, .beta, .lambda or .is,
    /// or lossless line .z0 or .td (both zero at DC).
    /// An independent DC source also accepts its bare element name.
    Primitive(String),
}

impl From<ScopedParam> for DcMismatchParameter {
    fn from(p: ScopedParam) -> Self {
        Self::Osdi(p)
    }
}

/// One additive parameter variation with absolute sigma in native card units.
/// The default parameter type preserves existing OSDI axis declarations.
#[derive(Clone, Debug)]
pub struct DcMismatchAxis<P = ScopedParam> {
    pub parameter: P,
    pub sigma: f64,
}

/// Nominal card value and signed output derivative per unit parameter.
#[derive(Clone, Copy, Debug, Default)]
pub struct DcMismatchDerivative {
    pub nominal: f64,
    pub derivative: f64,
}

#[derive(Debug)]
pub struct DcMismatchFactor {
    /// Signed output change per standardized draw, (Aᵀ g)_k.
    pub sensitivity: f64,
    /// Signed share of total variance, s_k (R s)_k.
    pub contribution: f64,
}

#[derive(Debug)]
pub struct DcMismatchProjection {
    pub output: f64,
    pub variance: f64,
    /// Physical coordinates in request order.
    pub parameters: Vec<DcMismatchDerivative>,
    /// Draw-site coordinates in sparse column order.
    pub factors: Vec<DcMismatchFactor>,
}

#[derive(Debug)]
pub struct DcMismatchContribution {
    /// Nominal parameter value in card units.
    pub nominal: f64,
    /// Absolute derivative of the selected DC output per unit parameter.
    pub derivative: f64,
    /// Signed output change for a one-standard-deviation increase (s_k).
    pub sensitivity: f64,
    /// Signed share of the output variance, s_k (R s)_k.
    pub contribution: f64,
}

#[derive(Debug)]
pub struct DcMismatch {
    pub output: f64,
    /// Total output variance in squared output units.
    pub variance: f64,
    /// Request order, also the tie order for stable ranking by contribution magnitude.
    pub axes: Vec<DcMismatchContribution>,
}

impl Circuit {
    /// Linearize a voltage difference or branch current with one adjoint.
    /// Each axis has its own standardized draw. Use `DcMismatchParameter` to
    /// mix OSDI and built-in axes. Omit correlation for independent draws.
    pub fn dc_mismatch<P: Clone + Into<DcMismatchParameter>>(
        &self,
        output: Pair,
        axes: &[DcMismatchAxis<P>],
        correlation: Option<&[Vec<f64>]>,
        backend: &Backend,
    ) -> Result<DcMismatch> {
        let mut parameters = Vec::with_capacity(axes.len());
        let mut draws = Vec::with_capacity(axes.len());
        for (i, axis) in axes.iter().enumerate() {
            if !axis.sigma.is_finite() || axis.sigma < 0. {
                return Err(error("invalid DC mismatch sigma"));
            }
            parameters.push(axis.parameter.clone().into());
            draws.push([(i, axis.sigma)]);
        }
        let projection =
            self.dc_mismatch_projected(output, &parameters, &draws, correlation, backend)?;
        let axes = projection
            .parameters
            .into_iter()
            .zip(projection.factors)
            .map(|(p, f)| DcMismatchContribution {
                nominal: p.nominal,
                derivative: p.derivative,
                sensitivity: f.sensitivity,
                contribution: f.contribution,
            })
            .collect();
        Ok(DcMismatch {
            output: projection.output,
            variance: projection.variance,
            axes,
        })
    }

    /// Given δp = A z, project the physical gradient g onto standardized draws z.
    /// Each draw is one sparse column of (parameter index, signed loading) pairs,
    /// in absolute card units per standard deviation. Repeated entries add.
    /// For example, `vec![(0, 10.), (1, 10.)]` moves both resistor parameters
    /// by 10 ohms for the same draw. Their signed output changes add before squaring.
    /// Correlation is in draw order and must be symmetric PSD with unit diagonal.
    /// Pass `None` for independent draws.
    pub fn dc_mismatch_projected(
        &self,
        output: Pair,
        parameters: &[DcMismatchParameter],
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
        backend: &Backend,
    ) -> Result<DcMismatchProjection> {
        DcMismatchProjection::project(parameters.len(), draws, correlation, || {
            self.with_sweep_state(|c| {
                let ir = c.lower_sensitivity().filter(|_| c.dae_dc_axes(parameters));
                let (bias, lambda) = c.dc_adjoint(output, backend, ir)?;
                let output = voltage(&bias, output.0) - voltage(&bias, output.1);
                Ok((output, c.mismatch_derivatives(parameters, &bias, &lambda)?))
            })
        })
    }
}

impl DcMismatchProjection {
    pub(crate) fn project(
        parameter_count: usize,
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
        evaluate: impl FnOnce() -> Result<(f64, Vec<DcMismatchDerivative>)>,
    ) -> Result<DcMismatchProjection> {
        if parameter_count == 0 || draws.is_empty() {
            return Err(error("mismatch needs at least one parameter and draw"));
        }
        for &(i, weight) in draws.iter().flat_map(|col| col.as_ref()) {
            if i >= parameter_count || !weight.is_finite() {
                return Err(error("invalid mismatch projection index or loading"));
            }
        }
        let factor = correlation
            .map(|r| factor_correlation(r, draws.len()))
            .transpose()?;
        evaluate().and_then(|(output, parameters)| {
            let mut factors: Vec<_> = draws
                .iter()
                .map(|col| {
                    let sensitivity = compensated_sum(
                        col.as_ref()
                            .iter()
                            .map(|&(i, a)| a * parameters[i].derivative),
                    );
                    DcMismatchFactor {
                        sensitivity,
                        contribution: sensitivity * sensitivity,
                    }
                })
                .collect();
            let variance = if let Some((r, factor)) = correlation.zip(factor) {
                let s: Vec<_> = factors.iter().map(|f| f.sensitivity).collect();
                for (f, row) in factors.iter_mut().zip(r) {
                    let rs = compensated_sum(row.iter().zip(&s).map(|(rho, s)| rho * s));
                    f.contribution = f.sensitivity * rs;
                }
                factor.variance(&s)
            } else {
                factors.iter().map(|f| f.contribution).sum()
            };
            if factors.iter().any(|f| !f.contribution.is_finite()) {
                return Err(error("non-finite mismatch contribution"));
            }
            if !output.is_finite() || !variance.is_finite() {
                return Err(error("non-finite mismatch result"));
            }
            Ok(DcMismatchProjection {
                output,
                variance,
                parameters,
                factors,
            })
        })
    }
}

type PrimitivePoints = HashMap<String, Option<DcMismatchDerivative>>;

impl Circuit {
    // Require a signed branch column for every draw coordinate before
    // selecting the transpose. Sources also accept a bare name. Leave
    // unknown names and native stencils to the original diagnostics.
    fn dae_dc_axes(&self, parameters: &[DcMismatchParameter]) -> bool {
        let mut pending = std::collections::HashSet::new();
        for p in parameters {
            let DcMismatchParameter::Primitive(name) = p else {
                return false;
            };
            pending.insert(name.to_ascii_lowercase());
        }
        for (name, source) in &self.core.named_sources {
            if self.core.dc_bias(source.index).is_some() {
                pending.remove(name);
                pending.remove(&format!("{name}.dc"));
            }
        }
        for (name, dev) in &self.core.sens_devices {
            let name = name.to_ascii_lowercase();
            let suffixes: &[&str] = match dev {
                Device::Resistor(..)
                | Device::DiodeSeries(..)
                | Device::Gain { .. }
                | Device::Inductor(_) => &[""],
                Device::Mos1(_, None, _) => &[".w", ".l", ".vth0", ".kp", ".lambda"],
                Device::Diode { .. } => &[".is", ".vt"],
                _ => continue,
            };
            for suffix in suffixes {
                pending.remove(&format!("{name}{suffix}"));
            }
            if pending.is_empty() {
                break;
            }
        }
        pending.is_empty()
    }

    fn mismatch_derivatives(
        &self,
        parameters: &[DcMismatchParameter],
        bias: &[f64],
        lambda: &[f64],
    ) -> Result<Vec<DcMismatchDerivative>> {
        let mut names: PrimitivePoints = parameters
            .iter()
            .filter_map(|p| match p {
                DcMismatchParameter::Primitive(name) => Some((name.to_ascii_lowercase(), None)),
                _ => None,
            })
            .collect();
        self.mismatch_primitives(&mut names, bias, lambda)?;
        let mut osdi = HashMap::new();
        let mut parts = Partials::default();
        let mut key = String::new();
        parameters
            .iter()
            .map(|p| {
                let point = match p {
                    DcMismatchParameter::Primitive(name) => {
                        key.clone_from(name);
                        key.make_ascii_lowercase();
                        names[&key].ok_or_else(|| {
                            error(format!("unknown or unsupported DC mismatch axis {name}"))
                        })?
                    }
                    DcMismatchParameter::Osdi(p) => {
                        // Repeated coordinates share a stencil only at this bias and step.
                        let model = p.scope == zams_osdi::ParamScope::Model;
                        match osdi.entry((p.instance, model, &p.name, p.step.to_bits())) {
                            Entry::Occupied(e) => *e.get(),
                            Entry::Vacant(e) => {
                                let stencil = self.mismatch_stencil(p)?;
                                let nominal = stencil.value;
                                parts.labels.clear();
                                parts.stamps.clear();
                                self.osdi_partials(p.instance, [stencil], bias, false, &mut parts)?;
                                parts.route_rows(self);
                                *e.insert(DcMismatchDerivative {
                                    nominal,
                                    derivative: parts.dc_derivatives(lambda)?[0],
                                })
                            }
                        }
                    }
                };
                if !point.nominal.is_finite() || !point.derivative.is_finite() {
                    return Err(error("non-finite DC mismatch parameter"));
                }
                Ok(point)
            })
            .collect()
    }

    pub(in crate::circuit) fn mismatch_stencil<const EXTRAPOLATE: bool>(
        &self,
        p: &ScopedParam,
    ) -> Result<ParameterStencil<EXTRAPOLATE>> {
        let recipe = self
            .core
            .recipes
            .get(p.instance)
            .ok_or_else(|| error(format!("unknown OSDI instance {}", p.instance)))?;
        if !p.step.is_finite() || p.step <= 0. {
            return Err(error(format!("invalid mismatch step for {}", p.name)));
        }
        let w = self.workspace.lock().unwrap();
        let pool = w.native.as_ref().unwrap().pool.lock().unwrap();
        ParameterStencil::new(
            &recipe.0,
            &pool.devices[p.instance],
            p.scope,
            &p.name,
            format!("osdi[{}].{:?}.{}", p.instance, p.scope, p.name),
            Some(p.step),
            self.core.gmin,
        )
    }

    fn mismatch_primitives(
        &self,
        names: &mut PrimitivePoints,
        bias: &[f64],
        lambda: &[f64],
    ) -> Result<()> {
        if names.is_empty() {
            return Ok(());
        }

        // Use the same stamps (including temperature scaling and residual-row
        // routing) as dc_sensitivity. Only selected built-in devices participate.
        let mut key = String::new();
        let mut process = Partials::default();
        let mut stamp = crate::LocalStamp::default();
        let devices = self.core.sens_devices.iter().filter(|(name, dev)| {
            key.clone_from(name);
            key.make_ascii_lowercase();
            let mut wants = |suffix: &str| {
                key.truncate(name.len());
                key.push_str(suffix);
                names.contains_key(&key)
            };
            match dev {
                Device::Resistor(..)
                | Device::DiodeSeries(..)
                | Device::Gain { .. }
                | Device::Inductor(_) => names.contains_key(&key),
                Device::Mos1(m, gate, _) => {
                    if wants(".w") || wants(".l") || wants(".tox") {
                        return true;
                    }
                    // Pelgrom process axes need only the requested residuals. Cox
                    // affects charge derivatives, never process_stamp's DC rows.
                    let sign = if m.kind == crate::MosType::Nmos {
                        1.
                    } else {
                        -1.
                    };
                    for (axis, nominal) in
                        [("vth0", sign * m.vth), ("kp", m.kp), ("lambda", m.lambda)]
                    {
                        key.truncate(name.len());
                        key.push('.');
                        key.push_str(axis);
                        if !names.contains_key(&key) {
                            continue;
                        }
                        let j = process.label(&key, nominal);
                        let x = m.terminals.map(|node| voltage(bias, node));
                        if axis == "vth0" && m.cox != 0. {
                            let mut dc = (**m).clone();
                            dc.cox = 0.;
                            dc.process_stamp(&x, axis, &mut stamp);
                        } else {
                            m.process_stamp(&x, axis, &mut stamp);
                        }
                        process.device_stamp(j, &m.terminals, &stamp, false);
                        if let Some(gate) = gate.as_ref().filter(|_| axis == "vth0") {
                            gate.partial("vto", bias, &mut stamp);
                            process.device_stamp(j, &gate.nodes, &stamp, false);
                        }
                    }
                    false
                }
                Device::Switch(_) => wants(".ron") || wants(".roff"),
                Device::Diode { .. } | Device::FoundryDiode(_) => wants(".is") || wants(".vt"),
                _ => false,
            }
        });
        let mut parts = self.collect_partials_with_diode_filter(bias, false, devices, |label| {
            names.contains_key(&label.to_ascii_lowercase())
        })?;
        self.transistor_partials(bias, &mut parts, |label| {
            names.contains_key(&label.to_ascii_lowercase())
        })?;
        self.line_partials(&mut parts, false);
        process.route_rows(self);
        if names.keys().any(|name| self.thermal_axis(name).is_some()) {
            self.thermal_partials(bias, &mut parts)?;
        }
        let record = |names: &mut PrimitivePoints, name: &str, point| -> Result<()> {
            if names
                .get_mut(name)
                .is_some_and(|v| v.replace(point).is_some())
            {
                return Err(error(format!("ambiguous DC mismatch axis {name}")));
            }
            Ok(())
        };
        for mut parts in [parts, process] {
            let derivatives = parts.dc_derivatives(lambda)?;
            for ((name, nominal), derivative) in parts.labels.iter_mut().zip(derivatives) {
                name.make_ascii_lowercase();
                record(
                    names,
                    name,
                    DcMismatchDerivative {
                        nominal: *nominal,
                        derivative,
                    },
                )?;
            }
        }

        // The stored current-source row pair already includes its injection sign.
        for (name, source) in &self.core.named_sources {
            key.clone_from(name);
            key.push_str(".dc");
            if !names.contains_key(name) && !names.contains_key(&key) {
                continue;
            }
            let (p, n, _) = self.core.sources[source.index];
            let Some(nominal) = self.core.dc_bias(source.index) else {
                return Err(error(format!(
                    "unsupported DC mismatch axis {key} for time-varying source"
                )));
            };
            let derivative =
                voltage(lambda, self.residual_row(p)) - voltage(lambda, self.residual_row(n));
            let point = DcMismatchDerivative {
                nominal,
                derivative,
            };
            record(names, name, point)?;
            record(names, &key, point)?;
        }
        Ok(())
    }
}

// Neumaier summation retains a small coordinate between cancelling large ones.
pub(crate) fn compensated_sum(terms: impl Iterator<Item = f64>) -> f64 {
    let (mut sum, mut correction) = (0.0_f64, 0.);
    for x in terms {
        let next = sum + x;
        correction += if sum.abs() >= x.abs() {
            (sum - next) + x
        } else {
            (x - next) + sum
        };
        sum = next;
    }
    sum + correction
}

// An exact common-mode constraint permits dropping one coordinate. Verify
// cancellation with a floating-point expansion before taking that shortcut.
fn sums_to_zero(row: &[f64]) -> bool {
    let mut partials = Vec::new();
    for &term in row {
        let mut sum = term;
        partials.retain_mut(|p| {
            (sum, *p) = two_sum(sum, *p);
            *p != 0.
        });
        if sum != 0. {
            partials.push(sum);
        }
    }
    partials.is_empty()
}

// Carry a low word through the Schur complements. Binary64 alone cannot
// distinguish an accumulated rounding residual from a one-ulp positive mode.
#[derive(Clone, Copy)]
pub(super) struct Residual {
    pub(super) hi: f64,
    pub(super) lo: f64,
}

impl Residual {
    fn new(value: f64, correction: f64) -> Self {
        let (hi, lo) = two_sum(value, correction);
        Self { hi, lo }
    }

    pub(super) fn minus_product(self, a: Self, b: Self) -> Self {
        let product = a.hi * b.hi;
        let (diff, tail) = two_sum(self.hi, -product);
        let product_error = a.hi.mul_add(b.hi, -product);
        let correction = ((tail - product_error) + self.lo) - (a.hi * b.lo + a.lo * b.hi);
        Self::new(diff, correction)
    }

    pub(super) fn divided_by(self, pivot: Self) -> Self {
        let q = self.hi / pivot.hi;
        let remainder = self.minus_product(Self { hi: q, lo: 0. }, pivot);
        Self::new(q, remainder.hi / pivot.hi)
    }
}

pub(in crate::circuit) struct CorrelationFactor {
    ldl: Vec<Vec<f64>>,
    permutation: Vec<usize>,
    rank: usize,
    common_reference: Vec<Option<usize>>,
}

impl CorrelationFactor {
    fn variance(&self, s: &[f64]) -> f64 {
        self.components(s).map(|c| c * c).sum()
    }

    pub(in crate::circuit) fn components<'a>(
        &'a self,
        s: &'a [f64],
    ) -> impl Iterator<Item = f64> + 'a {
        (0..self.rank).map(move |k| {
            // The stored column is D[k] * L[:, k]. Sum before dividing
            // so a rounded multiplier cannot spoil cancellation.
            let column = (k..self.permutation.len()).flat_map(|i| {
                let j = self.permutation[i];
                let common = self.common_reference[j].map_or(0., |reference| s[reference]);
                let (hi, lo) = two_sum(s[j], -common);
                [self.ldl[i][k] * hi, self.ldl[i][k] * lo]
            });
            compensated_sum(column) / self.ldl[k][k].sqrt()
        })
    }
}

pub(super) fn factor_correlation(r: &[Vec<f64>], n: usize) -> Result<CorrelationFactor> {
    if r.len() != n || r.iter().any(|row| row.len() != n) {
        return Err(error(
            "mismatch correlation matrix must have one row and column per draw",
        ));
    }
    for (i, row) in r.iter().enumerate() {
        if row[i] != 1. || (0..i).any(|j| row[j] != r[j][i] || !(-1. ..=1.).contains(&row[j])) {
            return Err(error(
                "expected symmetric correlation coefficients in [-1, 1] with unit diagonal",
            ));
        }
    }

    // Each independent block with R 1 = 0 has its own exact null mode.
    // Eliminate one draw per such block before rounding any Schur complements.
    let mut common_reference = vec![None; n];
    let mut seen = vec![false; n];
    for root in (0..n).rev() {
        if seen[root] {
            continue;
        }
        seen[root] = true;
        let mut block = vec![root];
        let mut cursor = 0;
        while cursor < block.len() {
            for (j, &rho) in r[block[cursor]].iter().enumerate() {
                if rho != 0. && !seen[j] {
                    seen[j] = true;
                    block.push(j);
                }
            }
            cursor += 1;
        }
        if block.iter().all(|&i| sums_to_zero(&r[i])) {
            for i in block {
                common_reference[i] = Some(root);
            }
        }
    }
    let mut permutation: Vec<_> = (0..n).filter(|&i| common_reference[i] != Some(i)).collect();
    let n = permutation.len();
    let mut a: Vec<Vec<_>> = permutation
        .iter()
        .map(|&i| {
            permutation
                .iter()
                .map(|&j| Residual {
                    hi: r[i][j],
                    lo: 0.,
                })
                .collect()
        })
        .collect();
    let mut rank = n;
    let tol = 8. * n as f64 * f64::EPSILON;
    let invalid = || error("mismatch correlation matrix must be positive semidefinite");
    for k in 0..n {
        let p = (k..n)
            .rev()
            .max_by(|&i, &j| a[i][i].hi.total_cmp(&a[j][j].hi))
            .unwrap();
        let pivot = a[p][p];
        if pivot.hi <= tol {
            // A PSD residual with vanishing diagonals has zero off-diagonals.
            if !a[k..]
                .iter()
                .all(|row| row[k..].iter().all(|x| x.hi.abs() <= tol))
            {
                return Err(invalid());
            }
            // The tolerance bounds negative roundoff, not positive variance.
            if pivot.hi <= 0. {
                rank = k;
                break;
            }
        }
        if p != k {
            permutation.swap(k, p);
            a.swap(k, p);
            for row in &mut a {
                row.swap(k, p);
            }
        }
        for i in k + 1..n {
            // Disconnected blocks have an exactly zero multiplier. Keep the
            // pivot order and every nonzero low word, even for near-null modes.
            if a[i][k].hi == 0. && a[i][k].lo == 0. {
                continue;
            }
            let scale = a[i][k].divided_by(pivot);
            for j in k + 1..=i {
                let updated = a[i][j].minus_product(scale, a[j][k]);
                a[i][j] = updated;
                a[j][i] = updated;
            }
        }
    }
    Ok(CorrelationFactor {
        ldl: a
            .into_iter()
            .map(|row| row.into_iter().map(|x| x.hi).collect())
            .collect(),
        permutation,
        rank,
        common_reference,
    })
}

#[cfg(test)]
#[path = "../../tests/support/geometry_probe.rs"]
mod probe;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn omitted_converted_model_and_given_dependent_charge_reject_explicit_center() -> Result<()> {
        let lib = super::probe::geometry_probe(Some("-DCONVERTED_DEFAULT"));
        let circuit = |card, drive| {
            let deck = crate::parse_spice_str(&format!(
                "converted default\npre_osdi {}\n.model geom geometry_probe {card}\nV1 d 0 DC {drive} AC 1\nN1 d 0 geom",
                lib.display()
            ), None)?;
            unsafe { deck.build_circuit() }
        };
        let mut omitted = circuit("", 0.)?;
        let explicit = circuit("gain=2", 1.)?;
        let output = (omitted.branch("v1").unwrap(), crate::GROUND);
        let axis = [DcMismatchAxis {
            parameter: ScopedParam {
                instance: 0,
                scope: zams_osdi::ParamScope::Model,
                name: "gain".into(),
                step: 0.01,
            },
            sigma: 1.,
        }];
        let dc = |c: &mut Circuit| {
            c.operating_point(None, None, &Backend::Sparse)
                .map(|x| x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        let before = dc(&mut omitted)?;
        // At zero volts f agrees. Only the resistive Jacobian sees double conversion.
        let err = omitted
            .dc_mismatch(output, &axis, None, &Backend::Sparse)
            .unwrap_err();
        assert!(
            err.to_string().contains("changes nominal device behavior"),
            "{err}"
        );
        assert_eq!(before, dc(&mut omitted)?);
        let result = explicit.dc_mismatch(output, &axis, None, &Backend::Sparse)?;
        assert_eq!(result.axes[0].nominal, 2.);
        assert!((result.axes[0].derivative + 400.).abs() < 1e-9);
        let mut repeated = [axis[0].clone(), axis[0].clone()];
        repeated[1].sigma = 0.;
        let both = explicit.dc_mismatch(output, &repeated, None, &Backend::Sparse)?;
        assert_eq!(both.variance.to_bits(), result.variance.to_bits());
        assert_eq!(
            both.axes[1].derivative.to_bits(),
            result.axes[0].derivative.to_bits()
        );
        repeated[1].parameter.step = 0.;
        assert!(explicit
            .dc_mismatch(output, &repeated, None, &Backend::Sparse)
            .is_err());
        // Explicit width changes only charge. DC accepts it, AC must compare jq.
        explicit.dc_sensitivity(output, &Backend::Sparse)?;
        let err = explicit
            .ac_sensitivity(&[1.], output, &Backend::Sparse)
            .unwrap_err();
        assert!(
            err.to_string()
                .contains("n1.w changes nominal device behavior"),
            "{err}"
        );
        let mismatch = |c: &Circuit, p: ScopedParam| {
            c.ac_mismatch(
                &[1.],
                output,
                &[p.into()],
                &[[(0, 1.)]],
                None,
                &Backend::Sparse,
            )
        };
        let gain = axis[0].parameter.clone();
        // Unselected omitted width must not prevent an explicit gain derivative.
        let result = mismatch(&explicit, gain.clone())?;
        assert!((result.points[0].derivatives[0].re + 400.).abs() < 1e-9);
        let width = ScopedParam {
            scope: zams_osdi::ParamScope::Instance,
            name: "w".into(),
            ..gain.clone()
        };
        for (c, p) in [(&omitted, gain), (&explicit, width)] {
            let err = mismatch(c, p).unwrap_err();
            assert!(
                err.to_string().contains("changes nominal device behavior"),
                "{err}"
            );
        }
        assert_eq!(before, dc(&mut omitted)?);
        Ok(())
    }

    #[test]
    fn zero_row_sum_correlation_has_exact_common_mode_cancellation() -> Result<()> {
        let r = [
            vec![1., -0.875, -0.75, 0.625],
            vec![-0.875, 1., 0.625, -0.75],
            vec![-0.75, 0.625, 1., -0.875],
            vec![0.625, -0.75, -0.875, 1.],
        ];
        let factor = factor_correlation(&r, 4)?;
        assert_eq!(factor.rank, 3);
        assert_eq!(factor.variance(&[1.; 4]), 0.);
        assert_eq!(factor.variance(&[1., 0., 0., 0.]), 1.);
        // A one-ulp departure from the null direction has nonzero variance.
        let next = 1.0_f64.next_up();
        assert_eq!(factor.variance(&[next, 1., 1., 1.]), (next - 1.).powi(2));
        // Two independent copies have rank six and two distinct null modes.
        let mut blocks = vec![vec![0.; 8]; 8];
        for (i, row) in r.iter().enumerate() {
            blocks[i][..4].copy_from_slice(row);
            blocks[4 + i][4..].copy_from_slice(row);
        }
        let factor = factor_correlation(&blocks, 8)?;
        assert_eq!(factor.rank, 6);
        assert_eq!(factor.variance(&[1.; 8]), 0.);
        assert_eq!(factor.variance(&[1., 1., 1., 1., 0., 0., 0., 0.]), 0.);
        Ok(())
    }

    #[test]
    fn positive_schur_complement_below_epsilon_squared() -> Result<()> {
        let b = 1_f64.next_down();
        let a = b * 2_f64.powi(-26);
        let r = [vec![1., 0., b], vec![0., 1., a], vec![b, a, 1.]];
        // 1 - b² - a² = 3 * 2^-106 - 2^-158, about 3.7e-32.
        let variance = 3. * 2_f64.powi(-106) - 2_f64.powi(-158);
        let factor = factor_correlation(&r, 3)?;
        assert_eq!(factor.rank, 3);
        assert!((factor.variance(&[-b, -a, 1.]) / variance - 1.).abs() <= f64::EPSILON);
        Ok(())
    }

    #[test]
    fn singular_correlation_keeps_small_residual_in_any_axis_order() {
        let factor = factor_correlation(&[vec![1.; 3], vec![1.; 3], vec![1.; 3]], 3).unwrap();
        let small = 2f64.powi(-53);
        for s in [[1., small, -1.], [-1., 1., small], [small, -1., 1.]] {
            assert_eq!(factor.variance(&s), small * small);
        }
        let rho = 1. - small;
        let nearly_singular = factor_correlation(&[vec![1., rho], vec![rho, 1.]], 2).unwrap();
        assert!(
            (nearly_singular.variance(&[1., -1.]) - 2. * small).abs() <= small * f64::EPSILON * 2.
        );
    }
}
