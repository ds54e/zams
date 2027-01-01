//! Device-local contractions at the accepted transient stage biases.
use super::*;
use crate::adjoint::ScopedParam;

#[path = "terminal.rs"]
mod terminal;

impl crate::Simulator {
    /// Differentiate the terminal voltage on the accepted grid using bounded
    /// checkpoint and replay windows. Runs longer than one window return an
    /// empty `grid`. Use `forward_steps` for the accepted step count and
    /// [crate::checkpointed_transient_sensitivity] to retain every step
    /// for frozen-grid experiments.
    pub fn transient_sensitivity(
        &mut self,
        stop: f64,
        output: Node,
        params: &[crate::adjoint::TransientParameter],
    ) -> Result<crate::CheckpointSensitivity> {
        // Cap both checkpoint count and window length. For wide circuits
        // target 64 MiB for the snapshot headers and state vectors counted
        // by CheckpointSensitivity (ten per frame plus x, q, qdot).
        let bytes = size_of::<crate::SimSnapshot>()
            .saturating_add(size_of_val(self.x.as_ref()).saturating_mul(11))
            .saturating_add(size_of_val(self.accepted_charge()))
            .saturating_add(size_of_val(self.accepted_qdot()));
        let budget = (64 * 1024 * 1024 / bytes).clamp(1, 1024);
        terminal::solve(self, stop, output, params, budget)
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

    /// Additional transient axes determined by the assembled device stamps.
    /// A diode without a series branch has no independent resistance axis.
    pub fn transient_device_parameters(&self) -> Vec<String> {
        let mut axes = Vec::new();
        for (name, device) in self.core.sens_devices.ordinary() {
            match device {
                Device::DiodeSeries(..) => axes.push(name.clone()),
                Device::Switch(i) => {
                    axes.push(format!("{name}.ron"));
                    // An ideal open has no finite resistance to perturb.
                    if self.switches[*i].roff.is_finite() {
                        axes.push(format!("{name}.roff"));
                    }
                }
                _ => {}
            }
        }
        for (name, device) in self.transistors() {
            for (axis, _) in device.parameters() {
                axes.push(format!("{name}.{axis}"));
            }
        }
        axes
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
        self.accumulate_transient::<false>(parameter, samples, 0.)
    }

    // Continue the same sum across windows, including every individual row
    // of a multi-stamp parameter. Adding window subtotals changes rounding.
    fn accumulate_transient<'a, const TERMINAL: bool>(
        &self,
        parameter: &DcMismatchParameter,
        samples: impl Iterator<Item = (f64, &'a [f64], u32, &'a [(f64, f64)])>,
        mut derivative: f64,
    ) -> Result<DcMismatchDerivative> {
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
                } else if let Some((i, axis)) = key.rsplit_once('.').and_then(|(base, axis)| {
                    if !matches!(axis, "ron" | "roff") {
                        return None;
                    }
                    Some((self.switch_index(base)?, axis))
                }) {
                    let s = &self.switches[i];
                    let on = axis == "ron";
                    let r = if on { s.ron } else { s.roff };
                    if !r.is_finite() {
                        return Err(unknown());
                    }
                    let branch = self.core.switch_branches.get(&i).copied();
                    let rows = branch.map_or((s.p, s.n), |row| (row, GROUND));
                    let rows = (self.residual_row(rows.0), self.residual_row(rows.1));
                    // A discrete switch cannot change state on a smooth tape.
                    // Smooth contacts interpolate conductances at each stage.
                    if !(on && branch.is_some() && r < s.branch_ron()) {
                        for (_, x, _, w) in samples {
                            let dv = voltage(x, s.p) - voltage(x, s.n);
                            let df = if s.hysteresis < 0. {
                                let (p, n) = s.control.ok_or_else(unknown)?;
                                let (f, _) = crate::device::SmoothSwitch::fraction(
                                    voltage(x, p) - voltage(x, n),
                                    s.threshold,
                                    -s.hysteresis,
                                );
                                -dv * (if on { f } else { 1. - f }) / r / r
                            } else if s.on != on {
                                0.
                            } else if let Some(row) = branch.filter(|_| on) {
                                -voltage(x, row)
                            } else {
                                -dv / r / r
                            };
                            derivative += contract(w, rows, df, 0.);
                        }
                    }
                    r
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
                } else if let Some((mos, gate, stamps, axis)) = unique(
                    self.core.sens_devices.iter().filter_map(|(name, dev)| {
                        let Device::Mos1(mos, gate, stamps) = dev else {
                            return None;
                        };
                        let (base, axis) = key.rsplit_once('.')?;
                        (name.eq_ignore_ascii_case(base)
                            && ((TERMINAL && axis != "rs") || matches!(axis, "w" | "l")))
                        .then_some((mos, gate, stamps, axis))
                    }),
                    name,
                )? {
                    // Same local geometry and Meyer charges as the checkpointed path.
                    let axis = if axis == "vth0" { "vto" } else { axis };
                    let partial = crate::checkpoint_sens::MosPartial::new(
                        mos,
                        gate.as_deref(),
                        axis,
                        mos.multiplier,
                    )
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
                        if axis == "m" {
                            // The multiplier also scales extrinsic conductance
                            // (or the branch resistance) and junction charge.
                            let rows = |p, n| (self.residual_row(p), self.residual_row(n));
                            for index in stamps.series.clone() {
                                let (p, n, r) = self.core.resistors[index];
                                let (p, n, gain) = match self.core.resistor_branches.get(&index) {
                                    Some(&branch) => (branch, GROUND, r / partial.nominal),
                                    None => (p, n, r.recip() / partial.nominal),
                                };
                                let df = gain * (voltage(x, p) - voltage(x, n));
                                derivative += contract(w, rows(p, n), df, 0.);
                            }
                            let end = stamps.channel;
                            for d in &self.core.devices[end - stamps.junctions..end] {
                                let &[p, n] = d.0.nodes() else {
                                    return Err(unknown());
                                };
                                d.0.evaluate(
                                    &crate::EvalPoint {
                                        x: &[voltage(x, p), voltage(x, n)],
                                        time: t,
                                        init_lim: false,
                                        enable_lim: false,
                                        tran: flags & abi::ANALYSIS_TRAN != 0,
                                    },
                                    &mut stamp,
                                );
                                derivative +=
                                    contract(w, rows(p, n), 0., stamp.q[0] / partial.nominal);
                            }
                        }
                    }
                    partial.nominal
                } else if let Some((d, axis)) = unique(
                    self.core.sens_devices.iter().filter_map(|(name, dev)| {
                        let Device::FoundryDiode(d) = dev else {
                            return None;
                        };
                        let (base, axis) = key.rsplit_once('.')?;
                        name.eq_ignore_ascii_case(base).then_some((d, axis))
                    }),
                    name,
                )? {
                    let (value, laws) = d.model.foundry_partials(d.kelvin, axis)?;
                    for (_, x, _, w) in samples {
                        for (&(p, n), law) in d.junctions.iter().zip(&laws) {
                            let (di, _, dq, _) = law.evaluate(voltage(x, p) - voltage(x, n))?;
                            derivative +=
                                contract(w, (self.residual_row(p), self.residual_row(n)), di, dq);
                        }
                    }
                    value
                } else if let Some((diode, cap, suffix)) = unique(
                    self.core.sens_devices.iter().filter_map(|(name, dev)| {
                        let Device::Diode { index, cap } = *dev else {
                            return None;
                        };
                        let (base, suffix) = key.rsplit_once('.')?;
                        (name.eq_ignore_ascii_case(base) && suffix != "rs")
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

    use crate::{
        checkpointed_transient_sensitivity, CheckpointSchedule, CheckpointSensitivity, Method,
        Simulator,
    };

    #[test]
    fn diffusion_diode_replays_bounded_windows_at_zero_ulp() -> Result<()> {
        let deck =
            crate::parse_spice_str(&format!("RLC filter\n{DIODE}\n.tran 10n 3.75u\n.end"), None)?;
        let stop = deck.tran.unwrap().1;
        let c = crate::parse_netlist(DIODE)?;
        let out = c.node("out").unwrap();
        let params = diode_params();
        let start = |threads| {
            let mut cfg = deck.transient_config()?;
            cfg.osdi_workers = threads;
            Simulator::new(c.clone(), cfg, vec![], true)
        };
        let mut reference = start(1)?;
        let full = checkpointed_transient_sensitivity(
            &mut reference,
            stop,
            out,
            &params,
            CheckpointSchedule::new(usize::MAX)?,
        )?;
        assert_eq!(full.replayed_steps, 0);
        assert_eq!(full.gradients.len(), params.len());
        assert_eq!(full.grid.len(), full.forward_steps);
        assert!(full.grid.windows(2).any(|s| s[0].dt != s[1].dt));
        assert!(reference.stats.rejected > 0);
        assert!((full.voltage - 0.692888).abs() < 5e-7);
        for threads in [1, 4] {
            let mut sim = start(threads)?;
            let run = sim.transient_sensitivity(stop, out, &params)?;
            assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
            assert_eq!(sim.stats.rejected, reference.stats.rejected);
            assert_eq!(run.reverse_stages, full.reverse_stages);
            assert_bounded(&run, 1024);
            assert_same(&run, &full);
        }
        Ok(())
    }

    const DIODE: &str = "V1 in 0 PULSE(0 5 100n 10n 10n 5u 10u)
R1 in b 10
C1 b 0 10n
L1 b out 1u
D1 out 0 dm
.model dm d(is=1e-12 cjo=100p tt=10n)
.temp 27
.options reltol=1e-6";

    fn diode_params() -> [DcMismatchParameter; 5] {
        ["r1", "c1", "l1", "d1.is", "d1.vt"].map(|name| DcMismatchParameter::Primitive(name.into()))
    }

    fn assert_same(run: &CheckpointSensitivity, full: &CheckpointSensitivity) {
        assert_eq!(run.forward_steps, full.forward_steps);
        assert_eq!(run.voltage.to_bits(), full.voltage.to_bits());
        assert_eq!(run.gradients.len(), full.gradients.len());
        for (g, reference) in run.gradients.iter().zip(&full.gradients) {
            assert_eq!(g.nominal.to_bits(), reference.nominal.to_bits());
            assert_eq!(g.derivative.to_bits(), reference.derivative.to_bits());
        }
    }

    fn assert_bounded(run: &CheckpointSensitivity, budget: usize) {
        assert!(run.forward_steps > budget && run.replayed_steps > 0);
        assert!((1..=budget).contains(&run.peak_checkpoints));
        assert!((1..=budget).contains(&run.peak_buffered_steps));
        assert!((1..=budget).contains(&run.peak_replay_window));
        assert!(run.peak_boundaries <= 2 * budget);
        assert_eq!(run.grid.capacity(), 0);
    }

    #[test]
    fn terminal_rejects_unknown_axis_before_replay_setup() -> Result<()> {
        let c = crate::parse_netlist(DIODE)?;
        let params = ["v1.hi", "d1.unknown"].map(|s| DcMismatchParameter::Primitive(s.into()));
        assert_rejected_before_replay(c, &params, "unsupported transient parameter d1.unknown")
    }

    fn assert_rejected_before_samples(c: &Circuit, param: &DcMismatchParameter, expected: &str) {
        // Check both the empty preflight and an iterator that must never be polled.
        let unread = || std::iter::from_fn(|| panic!("read a sample for {param:?}"));
        for result in [
            c.accumulate_transient::<true>(param, std::iter::empty(), 0.),
            c.accumulate_transient::<true>(param, unread(), 0.),
            c.transient_derivative(param, std::iter::empty()),
            c.transient_derivative(param, unread()),
        ] {
            let err = result.unwrap_err();
            assert!(err.to_string().contains(expected), "{param:?}: {err}");
        }
    }

    #[test]
    fn transient_rejects_invalid_primitive_axes_before_sampling() -> Result<()> {
        let check = |c: &Circuit, valid: &str, invalid: &str| -> Result<()> {
            // Prove the device is registered before trying its invalid axis.
            let param = DcMismatchParameter::Primitive(valid.into());
            c.accumulate_transient::<true>(&param, std::iter::empty(), 0.)?;
            assert_rejected_before_samples(
                c,
                &DcMismatchParameter::Primitive(invalid.into()),
                &format!("unsupported transient parameter {invalid}"),
            );
            Ok(())
        };
        let c = crate::parse_netlist(
            "V1 in 0 1
I1 0 out DC 1u SIN(0 1u 1meg)
R1 in out 1k
C1 out 0 1p
G1 out 0 in 0 1m
D1 out 0 dm
M1 out in 0 0 nm W=4u L=1u
Q1 out in 0 0 np
J1 out in 0 nj
.model dm d(is=1e-12 rs=10)
.model nm nmos(level=1)
.model np npn(bf=100)
.model nj njf(beta=1m)",
        )?;
        for (valid, invalid) in [
            ("v1.dc", "v1.offset"),
            ("i1.offset", "i1.dc"),
            ("r1", "r1.unknown"),
            ("c1", "c1.unknown"),
            ("g1", "g1.unknown"),
            ("d1.is", "d1.unknown"),
            ("d1.rs", "d1.rs.unknown"),
            ("m1.w", "m1.unknown"),
            ("q1.bf", "q1.unknown"),
            ("j1.beta", "j1.unknown"),
        ] {
            check(&c, valid, invalid)?;
        }

        let mut b = CircuitBuilder::new();
        let t = b.thermal_node("die");
        b.rth(t, GROUND, 100.)?;
        let [a, d] = ["l1", "l2"].map(|name| {
            let p = b.node(name);
            let branch = b.inductor(p, GROUND, 1e-6);
            b.record_sens_primitive(name, 'l', None);
            branch
        });
        b.mutual_inductance("k1", (a, d), (1e-6, 1e-6), 0.5);
        let c = b.build()?;
        check(&c, "l1", "l1.unknown")?;
        check(&c, "k1", "k1.unknown")?;
        check(&c, "rth[0]", "rth[1]")?;
        check(&c, &format!("p_inj[{}]", t.0), &format!("p_inj[{}]", a.0))
    }

    fn assert_rejected_before_replay(
        c: Circuit,
        params: &[DcMismatchParameter],
        expected: &str,
    ) -> Result<()> {
        let out = c.node("out").unwrap();
        let config = crate::Config {
            chord_depth: 3,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let err = terminal::solve(&mut sim, 1e-6, out, params, 2).unwrap_err();
        assert!(err.to_string().contains(expected), "{err}");
        assert_eq!(sim.time, 0.);
        assert_eq!(sim.stats.accepted, 0);
        // Preparing even the lookahead would disable chord reuse.
        assert_eq!(sim.config.chord_depth, 3);
        Ok(())
    }

    #[test]
    fn unknown_osdi_parameter_is_rejected_before_sampling_or_replay() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let out = b.node("out");
        b.add_osdi_instance("resistor", &[], &[], &[], &[out, GROUND], 25.)?;
        let c = b.build()?;
        let expected = r#"UnknownParam("unknown")"#;
        for scope in [ParamScope::Model, ParamScope::Instance] {
            let param = DcMismatchParameter::Osdi(ScopedParam {
                instance: 0,
                name: "unknown".into(),
                scope,
                step: 1e-3,
            });
            assert_rejected_before_samples(&c, &param, expected);
            assert_rejected_before_replay(c.clone(), &[param], expected)?;
        }
        Ok(())
    }

    fn fixed_steps(h: f64, threads: usize) -> crate::Config {
        crate::Config {
            adaptive: false,
            initial_step: h,
            max_step: h,
            osdi_workers: threads,
            ..Default::default()
        }
    }

    #[test]
    fn rc_ladder_collects_partials_once_across_terminal_windows() -> Result<()> {
        let mut deck = String::from("V1 n0 0 sin(1 0.1 1meg)\n");
        let mut params = Vec::new();
        for i in 0..128 {
            let j = i + 1;
            deck.push_str(&format!("R{i} n{i} n{j} 1\nC{i} n{j} 0 1f\n"));
            for name in [format!("r{i}"), format!("c{i}")] {
                params.push(DcMismatchParameter::Primitive(name));
            }
        }
        let c = crate::parse_netlist(&(deck + "Rl n128 0 1k"))?;
        let out = c.node("n1").unwrap();
        let h = 2_f64.powi(-26);
        let stop = 24. * h;
        let start = |threads| Simulator::new(c.clone(), fixed_steps(h, threads), vec![], true);
        let reference = checkpointed_transient_sensitivity(
            &mut start(1)?,
            stop,
            out,
            &params,
            CheckpointSchedule::new(64)?,
        )?;
        for threads in [1, 4] {
            for width in [4, 64] {
                let mut sim = start(threads)?;
                let mut timings = crate::profiling::StageTimings::default();
                let run =
                    timings.measure(|| terminal::solve(&mut sim, stop, out, &params, width))?;
                // Count real full-vector preparations, including preflight.
                assert_eq!(timings.counters.partial_collections, 1);
                if width == 4 {
                    assert_bounded(&run, width);
                }
                assert_same(&run, &reference);
            }
        }
        Ok(())
    }

    #[test]
    fn two_and_three_checkpoints_fill_the_local_budget() -> Result<()> {
        let c = crate::parse_netlist("V1 in 0 PWL(0 0 1n 1)\nR1 in out 1k\nC1 out 0 1p")?;
        let out = c.node("out").unwrap();
        let params = ["r1", "c1"].map(|s| DcMismatchParameter::Primitive(s.into()));
        let h = 2_f64.powi(-34);
        let stop = 12. * h;
        let start = |threads| Simulator::new(c.clone(), fixed_steps(h, threads), vec![], true);
        let full = checkpointed_transient_sensitivity(
            &mut start(1)?,
            stop,
            out,
            &params,
            CheckpointSchedule::new(usize::MAX)?,
        )?;
        for width in [2, 3] {
            for threads in [1, 4] {
                let run = terminal::solve(&mut start(threads)?, stop, out, &params, width)?;
                assert_bounded(&run, width);
                assert_eq!(run.peak_checkpoints, width);
                assert_same(&run, &full);
            }
        }
        Ok(())
    }

    #[test]
    fn diode_replay_thins_and_refills_checkpoints_without_growing_the_grid() -> Result<()> {
        // Force repeated compaction with a small budget, even in a short CI run.
        let deck =
            crate::parse_spice_str(&format!("RLC filter\n{DIODE}\n.tran 10n 3.75u\n.end"), None)?;
        let c = crate::parse_netlist(DIODE)?;
        let out = c.node("out").unwrap();
        let params = diode_params();
        let width = 40;
        for stop in [0.5e-6, 3.756e-6] {
            let start = |threads| {
                let mut cfg = deck.transient_config()?;
                cfg.osdi_workers = threads;
                cfg.observe_trajectory_hash = false;
                // Include a sub-picosecond step independently of adaptive cutbacks.
                cfg.initial_step = 1e-13;
                Simulator::new(c.clone(), cfg, vec![], true)
            };
            let full = checkpointed_transient_sensitivity(
                &mut start(4)?,
                stop,
                out,
                &params,
                CheckpointSchedule::new(usize::MAX)?,
            )?;
            assert!(full.forward_steps > width * width);
            if stop > 3.75e-6 {
                assert!(full.grid.iter().any(|s| s.dt < 3e-13));
            }
            for threads in [1, 4] {
                let run = terminal::solve(&mut start(threads)?, stop, out, &params, width)?;
                assert_bounded(&run, width);
                assert!(run.replayed_steps <= 2 * run.forward_steps);
                assert_eq!(run.peak_boundaries, 0);
                assert_eq!(
                    run.window_bytes,
                    full.window_bytes / full.forward_steps * width
                );
                assert!(run.checkpoint_bytes <= full.checkpoint_bytes / full.forward_steps * width);
                assert_same(&run, &full);
            }
        }
        Ok(())
    }

    #[test]
    fn terminal_windows_preserve_gear_history_and_fixed_grid_order() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 in 0 PULSE(0 1 1n 1n 1n 5n 10n)
R1 in out 1k
C1 out 0 1p
D1 out 0 1e-12 0.026",
        )?;
        let out = c.node("out").unwrap();
        let params = ["r1", "c1", "d1.is", "v1.lo", "v1.hi"]
            .map(|s| DcMismatchParameter::Primitive(s.into()));
        for (method, adaptive) in [
            (Method::Gear2, true),
            (Method::Trapezoidal, true),
            (Method::TrBdf2, true),
            (Method::TrBdf2, false),
            (Method::BackwardEuler, true),
        ] {
            let start = |threads| -> Result<_> {
                let mut sim = Simulator::new(
                    c.clone(),
                    crate::Config {
                        method,
                        adaptive,
                        initial_step: 50e-12,
                        max_step: 50e-12,
                        osdi_workers: threads,
                        ..Default::default()
                    },
                    vec![],
                    true,
                )?;
                sim.advance(1.5e-9)?;
                Ok(sim)
            };
            let stop = 5.7e-9;
            let full = checkpointed_transient_sensitivity(
                &mut start(1)?,
                stop,
                out,
                &params,
                CheckpointSchedule::new(usize::MAX)?,
            )?;
            for threads in [1, 4] {
                let run = terminal::solve(&mut start(threads)?, stop, out, &params, 8)?;
                assert_bounded(&run, 8);
                assert_same(&run, &full);
            }
        }
        Ok(())
    }

    #[test]
    fn one_checkpoint_preserves_mos1_and_junction_contractions() -> Result<()> {
        let c = crate::parse_netlist(
            "Vdd dd 0 1.5
Vg in 0 PWL(0 .35 1n .85)
R1 dd out 4k
Mn out in 0 0 nch W=4u L=1u m=2 ad=2p pd=6u
.model nch nmos(level=1 vto=.42 kp=120u rd=10 rs=5 cox=3m cj=.002 cjsw=.2n)
Cload out 0 100f",
        )?;
        let out = c.node("out").unwrap();
        let params = ["mn.w", "mn.m", "mn.vto", "mn.kp", "mn.cox"]
            .map(|s| DcMismatchParameter::Primitive(s.into()));
        let start = || {
            Simulator::new(
                c.clone(),
                crate::Config {
                    adaptive: false,
                    initial_step: 62.5e-12,
                    max_step: 62.5e-12,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let full = checkpointed_transient_sensitivity(
            &mut start()?,
            1e-9,
            out,
            &params,
            CheckpointSchedule::new(usize::MAX)?,
        )?;
        let run = terminal::solve(&mut start()?, 1e-9, out, &params, 1)?;
        assert_bounded(&run, 1);
        assert_same(&run, &full);
        let short = start()?.transient_sensitivity(1e-9, out, &params)?;
        assert_eq!(short.grid.len(), short.forward_steps);
        assert_eq!(short.replayed_steps, 0);
        assert_same(&short, &full);
        Ok(())
    }

    #[test]
    fn mos1_multiplier_preserves_width_and_length_sensitivities() -> Result<()> {
        check_mos1_multiplier(0.5)
    }

    #[test]
    fn mos1_multiplier_crosses_from_cutoff_into_saturation() -> Result<()> {
        // Steps 6 and 7 straddle Vto outside the charge smoothing interval.
        check_mos1_multiplier(0.125)
    }

    fn check_mos1_multiplier(vg0: f64) -> Result<()> {
        use crate::checkpoint_sens::{checkpointed_transient_sensitivity_with_mos1, Mos1Instance};

        // In cutoff or saturation each copy has R*Id = u² and Qd = -Cload*u
        // for u = max(Vg - Vto, 0). With RC = h, backward Euler halves the
        // history weight. Binary fractions keep the accumulated 3:1 ratio exact.
        let h = 2_f64.powi(-36);
        let steps = 16;
        let stop = f64::from(steps) * h;
        let l = 2_f64.powi(-20);
        let w = 4. * l;
        let r = 4096.;
        let cap = h / r;
        let kp = 2. * l / (r * w);
        let cox = 15. * cap / (4. * w * l);
        let c = crate::parse_netlist(&format!(
            "Vdd dd 0 1.5
Vg in 0 PWL(0 {vg0} {stop} .75)
R1 dd out {r}
mn out in 0 0 nch W={w} L={l} m=3
.model nch nmos(level=1 vto=.375 kp={kp} cox={cox} is=0 gmin=0)
Cload out 0 {cap}"
        ))?;
        let out = c.node("out").unwrap();
        let params =
            ["mn.w", "mn.l", "mn.m", "r1"].map(|s| DcMismatchParameter::Primitive(s.into()));
        let start = |threads| {
            let mut cfg = fixed_steps(h, threads);
            cfg.method = Method::BackwardEuler;
            Simulator::new(c.clone(), cfg, vec![], true)
        };
        let schedule = CheckpointSchedule::new(usize::MAX)?;
        let mos = c.mos1_instance("mn").unwrap();
        let mut reference = start(1)?;
        assert_eq!(mos.overdrive(&reference.x), vg0 - 0.375);
        let full =
            checkpointed_transient_sensitivity(&mut reference, stop, out, &params, schedule)?;
        let end = mos.overdrive(&reference.x);
        assert!(end > 0. && full.voltage > end);
        // Keep the assembled m=3 stamp and pass the former copies=1
        // argument to MosPartial. Only the m axis should change.
        let legacy = checkpointed_transient_sensitivity_with_mos1(
            &mut start(1)?,
            stop,
            out,
            &params,
            schedule,
            &[("mn".into(), Mos1Instance::default())].into(),
        )?;
        for (old, new) in legacy.gradients[..2].iter().zip(&full.gradients) {
            assert_eq!(old.nominal.to_bits(), new.nominal.to_bits());
            assert_eq!(old.derivative.to_bits(), new.derivative.to_bits());
        }
        assert_eq!(legacy.gradients[2].nominal, 1.);
        assert_eq!(full.gradients[2].nominal, 3.);
        let dv = (0.75 - vg0) / f64::from(steps);
        let u = |i| (vg0 + f64::from(i) * dv - 0.375).max(0.);
        let expected = (1..=steps).fold(-u(0) * u(0), |previous, i| {
            let du = u(i) - u(i - 1);
            (previous + du - u(i) * u(i)) / 2.
        });
        assert_eq!(full.gradients[2].derivative.to_bits(), expected.to_bits());
        assert_eq!(
            legacy.gradients[2].derivative.to_bits(),
            (3. * expected).to_bits()
        );
        assert!(full.gradients[..3].iter().all(|g| g.derivative != 0.));
        for threads in [1, 4] {
            let run = terminal::solve(&mut start(threads)?, stop, out, &params, 3)?;
            assert_bounded(&run, 3);
            assert_same(&run, &full);
        }
        Ok(())
    }

    #[test]
    fn terminal_windows_reconstruct_native_anchors() -> Result<()> {
        let h = 1. / 131072.;
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let p = b.node("p");
        let out = b.voltage(
            p,
            GROUND,
            Source::Pwl(vec![(0., 0.), (h, 0.), (4. * h, 3. / 4096.)]),
        );
        b.add_osdi_instance(
            "resistor",
            &[("tnom".into(), 25.)],
            &[],
            &[],
            &[p, GROUND],
            25.,
        )?;
        let c = b.build()?;
        let params = [DcMismatchParameter::Osdi(ScopedParam {
            instance: 0,
            name: "tnom".into(),
            scope: ParamScope::Model,
            step: 1e-3,
        })];
        let start = || {
            Simulator::new(
                c.clone(),
                crate::Config {
                    method: Method::BackwardEuler,
                    initial_step: h,
                    max_step: h,
                    adaptive: false,
                    tral: Some(crate::TralConfig {
                        rho_v: 1. / 1024.,
                        ..Default::default()
                    }),
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let full = checkpointed_transient_sensitivity(
            &mut start()?,
            4. * h,
            out,
            &params,
            CheckpointSchedule::new(usize::MAX)?,
        )?;
        let mut sim = start()?;
        let run = terminal::solve(&mut sim, 4. * h, out, &params, 2)?;
        assert!(sim.tral_stats().latent_hits > 0);
        assert_bounded(&run, 2);
        assert_same(&run, &full);
        Ok(())
    }

    #[test]
    fn nonlinear_tral_anchor_crosses_terminal_windows_at_zero_ulp() -> Result<()> {
        use crate::checkpoint_sens::{AnchorAdjoints, TralTrace};
        use crate::circuit::workspace_tests::ALLOCATIONS;

        let h = 1. / 131072.;
        let stop = 8. * h;
        let q = 1. / 1048576.;
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let input = b.node("in");
        let out = b.node("out");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 1.), (stop, 1.01)]));
        b.resistor(input, out, 256.);
        b.record_sens_primitive("r1", 'r', None);
        b.resistor(out, GROUND, 256.);
        b.record_sens_primitive("r2", 'r', None);
        b.capacitor(out, GROUND, q / 4.);
        b.record_sens_primitive("c1", 'c', None);
        // Symmetric offsets distinguish every copy while preserving each branch's total q.
        const COPIES: usize = 64;
        let center = (COPIES - 1) as f64 / 2.;
        let qcoef = |i: usize| q / COPIES as f64 * (1. + (i as f64 - center) / 2048.);
        for pins in [[out, GROUND], [input, out]] {
            for i in 0..COPIES {
                let model = [("qcoef".into(), qcoef(i))];
                b.add_osdi_instance("quadratic", &model, &[], &[], &pins, 27.)?;
            }
        }
        let c = b.build()?;
        let axis = |instance| {
            DcMismatchParameter::Osdi(ScopedParam {
                instance,
                name: "qcoef".into(),
                scope: ParamScope::Model,
                step: qcoef(instance % COPIES) * 1e-5,
            })
        };
        let params = [
            axis(0),
            axis(COPIES),
            DcMismatchParameter::Primitive("r1".into()),
            DcMismatchParameter::Primitive("r2".into()),
            DcMismatchParameter::Primitive("c1".into()),
        ];
        let start = |threads| {
            let mut cfg = fixed_steps(h, threads);
            cfg.tral = Some(crate::TralConfig {
                // Keep the entire input ramp inside the second branch's radius.
                rho_v: 0.02,
                ..Default::default()
            });
            Simulator::new(c.clone(), cfg, vec![], true)
        };
        // A unit charge weight at step 3 must reach the native anchor
        // at step 1 in the previous window. Entry has no recorded origin.
        let mut sim = start(1)?;
        let mut trace = TralTrace::new(&sim)?;
        assert!(trace.advance(&mut sim, stop)?.2.end.is_empty());
        trace.advance(&mut sim, stop)?;
        let stage = trace.advance(&mut sim, stop)?.2.end;
        let mut anchors = AnchorAdjoints::default();
        let mut weights = vec![(0., 0.); sim.x.len()];
        weights[out.0].1 = 1.;
        stage.propagate(3, &weights, &mut anchors);
        let mut rhs = vec![0.; sim.x.len()];
        anchors.apply(0, &mut rhs);
        assert_eq!(rhs[out.0], 0.);
        assert_eq!(rhs[input.0], 0.);
        anchors.apply(1, &mut rhs);
        assert_ne!(rhs[out.0], 0.);
        assert_ne!(rhs[input.0], 0.);
        // The input-to-output branch alone would give equal and opposite entries.
        assert_ne!(rhs[out.0], -rhs[input.0]);

        let mut reference = start(1)?;
        let full = checkpointed_transient_sensitivity(
            &mut reference,
            stop,
            out,
            &params,
            CheckpointSchedule::new(usize::MAX)?,
        )?;
        assert!(full.gradients[0].derivative < 0.);
        assert!(full.gradients[1].derivative > 0.);
        // Sample the final bias at a fresh time to bypass the cached endpoint.
        // Truncation keeps each copy's charge in instance order before summation.
        let charges = reference
            .circuit
            .truncation_charges(stop + h, &reference.x)?;
        for threads in [1, 4] {
            let mut sim = start(threads)?;
            let run = terminal::solve(&mut sim, stop, out, &params, 2)?;
            assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
            let stats = sim.tral_arena_stats();
            assert_eq!(stats.len(), 2 * COPIES);
            assert!(stats
                .iter()
                .all(|s| s.active_evals > 0 && s.latent_hits > 0));
            assert_bounded(&run, 2);
            assert_same(&run, &full);

            // Only the native sample can start a fresh caller's pool. A four-thread
            // follow-up batch must allocate after 1T and reuse the pool after 4T.
            let actual = std::thread::spawn(move || -> Result<_> {
                let charges = sim.circuit.truncation_charges(stop + h, &sim.x)?;
                ALLOCATIONS.set(Some(0));
                crate::linear::parallel_jobs(0..4, 4, |_| Ok(()))?;
                let warmed = ALLOCATIONS.take().unwrap() == 0;
                assert_eq!(warmed, threads == 4, "{threads}T native evaluation");
                Ok(charges)
            })
            .join()
            .unwrap()?;
            assert!(crate::sparse_lu::same_stamp(&actual, &charges));
        }
        Ok(())
    }

    #[test]
    #[ignore = "multi-million-step #1048 stress run, run separately with ulimit -v 1500000"]
    fn diffusion_diode_four_microseconds_under_address_space_cap() -> Result<()> {
        // Cap the step at 1 ps so the memory test still covers millions of
        // accepted steps when the adaptive controller needs few cutbacks.
        let deck = crate::parse_spice_str(
            &format!("RLC filter\n{DIODE}\n.tran 10n 4u 0 1p\n.end"),
            None,
        )?;
        let c = crate::parse_netlist(DIODE)?;
        let out = c.node("out").unwrap();
        let mut sim = Simulator::new(c, deck.transient_config()?, vec![], true)?;
        let run = sim.transient_sensitivity(deck.tran.unwrap().1, out, &diode_params())?;
        assert!(run.forward_steps > 2_000_000);
        assert_bounded(&run, 1024);
        assert!((run.voltage - 0.692888).abs() < 5e-7);
        assert!(run.checkpoint_bytes + run.window_bytes + run.boundary_bytes < 64 << 20);
        // Include allocator and controller storage in the isolated Linux run.
        #[cfg(target_os = "linux")]
        {
            let status = std::fs::read_to_string("/proc/self/status").unwrap();
            let peak = status
                .lines()
                .find(|line| line.starts_with("VmPeak:"))
                .unwrap();
            let kib: usize = peak.split_whitespace().nth(1).unwrap().parse().unwrap();
            assert!(kib < 750_000, "{peak}");
        }
        eprintln!(
            "{} accepted steps, {} replayed",
            run.forward_steps, run.replayed_steps
        );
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
