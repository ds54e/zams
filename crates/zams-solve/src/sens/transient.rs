//! Device-local contractions at the accepted transient stage biases.
use super::*;
use crate::adjoint::ScopedParam;

impl crate::Simulator {
    /// Differentiate the terminal voltage on the accepted grid using bounded
    /// checkpoint and replay windows. Scalar grid and event metadata still
    /// grow with the number of accepted steps. For an explicit window size
    /// use [crate::checkpointed_transient_sensitivity].
    pub fn transient_sensitivity(
        &mut self,
        stop: f64,
        output: Node,
        params: &[crate::adjoint::TransientParameter],
    ) -> Result<crate::CheckpointSensitivity> {
        // 1024 snapshots cover a million steps with one replay per window.
        // For wide circuits target 64 MiB for the snapshot and state vectors
        // counted by CheckpointSensitivity (ten per frame plus x, q, qdot).
        let bytes = size_of::<crate::SimSnapshot>()
            .saturating_add(size_of_val(self.x.as_ref()).saturating_mul(11))
            .saturating_add(size_of_val(self.accepted_charge()))
            .saturating_add(size_of_val(self.accepted_qdot()));
        let budget = (64 * 1024 * 1024 / bytes).clamp(1, 1024);
        let schedule = crate::CheckpointSchedule::new(budget)?;
        crate::checkpointed_transient_sensitivity(self, stop, output, params, schedule)
    }
}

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
    /// Start a mismatch trial at the explicit SIN operating biases. Restore
    /// the analytic drives and project onto the outgoing equations at fixed
    /// charge. The jump starts a fresh interval, so callers must differentiate
    /// the complete trial (including this initialization) with paired solves.
    pub fn start_sine_mismatch(mut self, config: crate::Config) -> Result<crate::Simulator> {
        let biases = self.core.source_bias.clone();
        let mut drives = Vec::new();
        for (i, (_, _, source)) in self.edit_sources().iter_mut().enumerate() {
            let Some(&Some(bias)) = biases.get(i) else {
                continue;
            };
            if matches!(source, Source::Analytic(w) if w.hb_sin_parameters(w.max_frequency()).is_some())
            {
                drives.push((i, std::mem::replace(source, Source::Dc(bias))));
            }
        }
        let mut sim = crate::Simulator::new(self, config, vec![], true)?;
        let sources = sim.circuit.edit_sources();
        for (i, source) in drives {
            sources[i].2 = source;
        }
        sim.jump()?;
        Ok(sim)
    }

    /// Private rows of one diode in assembly order, for pairing an isolated
    /// transient stamp with the same instance in a full circuit. Each series
    /// resistor introduces an intrinsic anode and, for a stiff link, a KVL
    /// current. A shared bottom/sidewall anode therefore appears only once.
    pub fn diode_internal_rows(&self, index: usize) -> impl Iterator<Item = Node> + '_ {
        use crate::circuit::DiodeInstance;
        let resistors = match &self.core.diode_instances[index] {
            DiodeInstance::Standard(i) => self.core.diodes[*i]
                .series_resistor
                .map_or(0..0, |r| r..r + 1),
            DiodeInstance::Foundry { resistors, .. } => resistors.clone(),
        };
        resistors.flat_map(|r| {
            let (_, anode, _) = self.core.resistors[r];
            std::iter::once(anode).chain(self.core.resistor_branches.get(&r).copied())
        })
    }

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
                    .or_else(|| key.strip_suffix(".offset"))
                    .and_then(|n| self.core.named_sources.get(n));
                if let Some(axis) = self.thermal_axis(&key) {
                    for (_, x, _, w) in samples {
                        derivative += contract(w, axis.rows, axis.residual(x), 0.);
                    }
                    axis.r
                } else if let Some(src) = unique(exact.into_iter().chain(bare), name)? {
                    let (p, n, ref source) = self.core.sources[src.index];
                    let offset = exact.is_none() && key.ends_with(".offset");
                    let value = match source {
                        Source::Dc(value) if !offset => *value,
                        Source::Analytic(w)
                            if offset || self.core.explicit_bias(src.index).is_none() =>
                        {
                            w.hb_sin_parameters(w.max_frequency())
                                .ok_or_else(unknown)?
                                .offset
                        }
                        _ => return Err(unknown()),
                    };
                    // VO shifts the whole waveform by one unit, including the
                    // initial bias when the waveform supplies it.
                    let rows = (self.residual_row(p), self.residual_row(n));
                    for (_, _, _, w) in samples {
                        derivative += contract(w, rows, -1., 0.);
                    }
                    value
                } else if let Some((device, axis)) = unique(
                    self.transistors().filter_map(|(name, device)| {
                        let (base, axis) = key.rsplit_once('.')?;
                        name.eq_ignore_ascii_case(base).then_some((device, axis))
                    }),
                    name,
                )? {
                    let (_, nominal) = device
                        .parameters()
                        .into_iter()
                        .find(|&(key, _)| key == axis)
                        .ok_or_else(unknown)?;
                    let nodes = device.nodes();
                    let mut local = vec![0.; nodes.len()];
                    let mut stamp = crate::LocalStamp::default();
                    for (i, (_, x, flags, w)) in samples.enumerate() {
                        // A projected inductive startup can prepend a rate
                        // probe. A nonlinear partial cannot be evaluated at dx/dt.
                        if i != 0 && flags & abi::ANALYSIS_DC != 0 {
                            return Err(error("unsupported transistor sensitivity through a startup slope projection"));
                        }
                        for (v, &node) in local.iter_mut().zip(nodes) {
                            *v = voltage(x, node);
                        }
                        device.partial(axis, &local, &mut stamp)?;
                        for (i, &node) in nodes.iter().enumerate() {
                            let (wf, wq) = weight(w, self.residual_row(node));
                            derivative += wf * stamp.f[i] + wq * stamp.q[i];
                        }
                    }
                    nominal
                } else if let Some((mos, gate, axis)) = unique(
                    self.core.sens_devices.iter().filter_map(|(name, dev)| {
                        let Device::Mos1(mos, gate, ..) = dev else {
                            return None;
                        };
                        let (base, axis) = key.rsplit_once('.')?;
                        (name.eq_ignore_ascii_case(base) && matches!(axis, "w" | "l"))
                            .then_some((mos, gate, axis))
                    }),
                    name,
                )? {
                    // Same local geometry and Meyer charges as the checkpointed path.
                    let partial =
                        crate::checkpoint_sens::MosPartial::new(mos, gate.as_deref(), axis, 1.)
                            .ok_or_else(unknown)?;
                    let mut stamp = crate::LocalStamp::default();
                    for (t, x, flags, w) in samples {
                        let mut add = |nodes: &[Node], stamp: &crate::LocalStamp| {
                            for (i, &node) in nodes.iter().enumerate() {
                                let (wf, wq) = weight(w, self.residual_row(node));
                                derivative += wf * stamp.f[i] + wq * stamp.q[i];
                            }
                        };
                        partial.evaluate(t, x, flags, &mut stamp);
                        add(&mos.terminals, &stamp);
                        if let Some(gate) = gate {
                            gate.partial(axis, x, &mut stamp);
                            add(&gate.nodes, &stamp);
                        }
                    }
                    partial.nominal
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
                        Device::Resistor(..)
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diffusion_diode_replays_bounded_windows_at_zero_ulp() -> Result<()> {
        use crate::{checkpointed_transient_sensitivity, CheckpointSchedule, Simulator};

        let cards = "V1 in 0 PULSE(0 5 100n 10n 10n 5u 10u)
R1 in b 10
C1 b 0 10n
L1 b out 1u
D1 out 0 dm
.model dm d(is=1e-12 cjo=100p tt=10n)
.temp 27
.options reltol=1e-6";
        let deck =
            crate::parse_spice_str(&format!("RLC filter\n{cards}\n.tran 10n 3.75u\n.end"), None)?;
        let stop = deck.tran.unwrap().1;
        let c = crate::parse_netlist(cards)?;
        let out = c.node("out").unwrap();
        let params = ["r1", "c1", "l1", "d1.is", "d1.vt"]
            .map(|name| DcMismatchParameter::Primitive(name.into()));
        let start = |threads| {
            let mut cfg = deck.transient_config()?;
            cfg.osdi_workers = threads;
            Simulator::new(c.clone(), cfg, vec![], true)
        };
        let full = checkpointed_transient_sensitivity(
            &mut start(1)?,
            stop,
            out,
            &params,
            CheckpointSchedule::new(usize::MAX)?,
        )?;
        assert_eq!(full.replayed_steps, 0);
        assert!((full.voltage - 0.692888).abs() < 5e-7);
        for threads in [1, 4] {
            let run = start(threads)?.transient_sensitivity(stop, out, &params)?;
            assert!(run.peak_checkpoints <= 1024 && run.peak_buffered_steps <= 1024);
            assert!(run.replayed_steps > 0);
            assert_eq!(run.forward_steps, full.forward_steps);
            assert_eq!(run.voltage.to_bits(), full.voltage.to_bits());
            assert_eq!(run.gradients.len(), params.len());
            for (g, reference) in run.gradients.iter().zip(&full.gradients) {
                assert_eq!(g.nominal.to_bits(), reference.nominal.to_bits());
                assert_eq!(g.derivative.to_bits(), reference.derivative.to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn diode_ledger_rows_cover_rsw_and_match_full_transient_stamp_at_zero_ulp() -> Result<()> {
        for (series, private) in [
            ("", 0),
            ("rs=20", 1),
            ("rsw=50", 1),
            ("rs=20 rsw=50", 2),
            ("rs=1n rsw=1p", 4),
        ] {
            let diode = format!(
                "D1 out 0 dfoundry\n.model dfoundry D(IS=1e-14 PJ=10u JSW=1e-9 CJO=0.2p CJSW=1e-10 {series})"
            );
            let local = crate::parse_netlist(&diode)?;
            let full = crate::parse_netlist(&format!(
                "V1 in 0 1.2\nR1 in out 1k\nC1 out 0 1p\nD0 0 in other\n.model other D(rs=5)\n{diode}"
            ))?;
            let mut rows = vec![None; local.initial().len()];
            rows[local.node("out").unwrap().0] = full.node("out");
            for (src, dst) in local
                .diode_internal_rows(0)
                .zip(full.diode_internal_rows(1))
            {
                assert!(rows[src.0].replace(dst).is_none());
            }
            let rows = rows.into_iter().collect::<Option<Vec<_>>>().unwrap();
            assert_eq!(rows.len(), private + 1, "{series}");
            let run = |workers| -> Result<_> {
                full.set_osdi_workers(workers);
                local.set_osdi_workers(workers);
                let bias = full.dc(0., &Backend::Sparse)?;
                let x = rows.iter().map(|r| bias[r.0]).collect::<Vec<_>>();
                let (g, c) = local.transient_jacobians(5e-9, &x)?;
                let (gf, cf) = full.transient_jacobians(5e-9, &bias)?;
                let mut bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
                for (i, a) in rows.iter().enumerate() {
                    for (j, b) in rows.iter().enumerate() {
                        // Only the external diagonal also contains R1 and C1.
                        if i != 0 || j != 0 {
                            for (local, full) in [(&g, &gf), (&c, &cf)] {
                                let entry = local.get(i, j).to_bits();
                                assert_eq!(entry, full.get(a.0, b.0).to_bits(), "{series}");
                                bits.push(entry);
                            }
                        }
                    }
                }
                Ok(bits)
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }
}
