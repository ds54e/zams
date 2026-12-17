//! Device-local contractions at the accepted transient stage biases.
use super::*;
use crate::adjoint::ScopedParam;

fn unique<T>(mut matches: impl Iterator<Item = T>, name: &str) -> Result<Option<T>> {
    let first = matches.next();
    if matches.next().is_some() {
        return Err(error(format!("ambiguous transient parameter {name}")));
    }
    Ok(first)
}

impl ParameterStencil<false> {
    pub(crate) fn rows(&self) -> &[u32] {
        &self.fine.plus.scatter().local_to_external
    }

    pub(crate) fn checked_partial(
        &mut self,
        local: &[f64],
        time: f64,
        flags: u32,
    ) -> Result<impl Iterator<Item = (f64, f64)> + '_> {
        self.check_center(local, time, flags)?;
        let pair = &mut self.fine;
        let p = pair
            .plus
            .eval_dae_with_gmin(local, time, flags, self.gmin, false)
            .map_err(crate::native_error)?;
        let m = pair
            .minus
            .eval_dae_with_gmin(local, time, flags, self.gmin, false)
            .map_err(crate::native_error)?;
        let span = pair.span;
        Ok((0..p.f.len()).map(move |i| ((p.f[i] - m.f[i]) / span, (p.q[i] - m.q[i]) / span)))
    }
}

impl Circuit {
    pub(crate) fn transient_stencil(&self, param: &ScopedParam) -> Result<ParameterStencil<false>> {
        let stencil = self.mismatch_stencil(param)?;
        if [&stencil.fine.plus, &stencil.fine.minus]
            .iter()
            .any(|a| !a.purity_report().periodic_memoryless())
        {
            return Err(error(
                "transient parameter probe requires memoryless devices",
            ));
        }
        Ok(stencil)
    }

    pub(crate) fn transient_derivative<'a>(
        &self,
        parameter: &DcMismatchParameter,
        samples: impl Iterator<Item = (f64, &'a [f64], u32, &'a [(f64, f64)])>,
    ) -> Result<DcMismatchDerivative> {
        let mut derivative = 0.;
        let weight = |w: &[(f64, f64)], row: Node| if row == GROUND { (0., 0.) } else { w[row.0] };
        let contract = |w: &[(f64, f64)], rows: Pair, df, dq| {
            let (fp, qp) = weight(w, rows.0);
            let (fn_, qn) = weight(w, rows.1);
            (fp - fn_) * df + (qp - qn) * dq
        };
        let nominal = match parameter {
            DcMismatchParameter::Osdi(param) => {
                let mut stencil = self.transient_stencil(param)?;
                let rows = stencil.rows().to_vec();
                let dest: Vec<_> = rows
                    .iter()
                    .map(|&i| self.residual_row(Node(i as usize)))
                    .collect();
                let mut local = vec![0.; rows.len()];
                for (t, x, flags, w) in samples {
                    for (v, &i) in local.iter_mut().zip(&rows) {
                        *v = x[i as usize];
                    }
                    for (&row, (df, dq)) in
                        dest.iter().zip(stencil.checked_partial(&local, t, flags)?)
                    {
                        let (wf, wq) = weight(w, row);
                        derivative += wf * df + wq * dq;
                    }
                }
                stencil.value
            }
            DcMismatchParameter::Primitive(name) => {
                let key = name.to_ascii_lowercase();
                let unknown =
                    || error(format!("unknown or unsupported transient parameter {name}"));
                let exact = self.core.named_sources.get(&key);
                let bare = key
                    .strip_suffix(".dc")
                    .and_then(|n| self.core.named_sources.get(n));
                if let Some(src) = unique(exact.into_iter().chain(bare), name)? {
                    let (p, n, ref src) = self.core.sources[src.index];
                    let Source::Dc(value) = *src else {
                        return Err(unknown());
                    };
                    let rows = (self.residual_row(p), self.residual_row(n));
                    for (_, _, _, w) in samples {
                        derivative += contract(w, rows, -1., 0.);
                    }
                    value
                } else if let Some((diode, cap, suffix)) = unique(
                    self.core.sens_devices.iter().filter_map(|(name, dev)| {
                        let Device::Diode { index, cap } = *dev else {
                            return None;
                        };
                        let (base, suffix) = key.rsplit_once('.')?;
                        (name == base && suffix != "rs")
                            .then(|| (&self.core.diodes[index], cap, suffix))
                    }),
                    name,
                )? {
                    let (idx, (_, value, _)) = diode_partials(diode, 0., cap)
                        .enumerate()
                        .find(|(_, p)| p.0 == suffix)
                        .ok_or_else(unknown)?;
                    let rows = (self.residual_row(diode.p), self.residual_row(diode.n));
                    for (_, x, _, w) in samples {
                        let dv = voltage(x, diode.p) - voltage(x, diode.n);
                        let (_, _, part) = diode_partials(diode, dv, cap).nth(idx).unwrap();
                        derivative += contract(w, rows, -part.rhs, part.q);
                    }
                    value
                } else {
                    // Include both windings in dM/dL for coupled inductors.
                    let devices = self.core.sens_devices.iter().filter(|(n, d)| match d {
                        Device::Inductor(_) | Device::Mutual { .. } => true,
                        Device::Resistor(_)
                        | Device::Capacitor(_)
                        | Device::DiodeSeries(..)
                        | Device::Gain { .. } => n.eq_ignore_ascii_case(&key),
                        _ => false,
                    });
                    let parts =
                        self.collect_partials(&vec![0.; self.core.init.len()], false, devices)?;
                    let indices = parts
                        .labels
                        .iter()
                        .enumerate()
                        .filter(|(_, p)| p.0.eq_ignore_ascii_case(&key));
                    let (index, (_, value)) = unique(indices, name)?.ok_or_else(unknown)?;
                    let stamps: Vec<_> = parts.stamps.iter().filter(|s| s.param == index).collect();
                    for (_, x, _, w) in samples {
                        for s in &stamps {
                            let v = voltage(x, s.control.0) - voltage(x, s.control.1);
                            derivative += contract(w, s.rows, s.g * v, s.c * v);
                        }
                    }
                    *value
                }
            }
        };
        if !nominal.is_finite() || !derivative.is_finite() {
            return Err(error("non-finite transient parameter gradient"));
        }
        Ok(DcMismatchDerivative {
            nominal,
            derivative,
        })
    }
}
