//! Numerical qualification of the unlimited device equations before simulation.
use crate::abi::{
    ANALYSIS_DC, ANALYSIS_IC, ANALYSIS_STATIC, ANALYSIS_TRAN, GROUND, JACOBIAN_ENTRY_REACT,
    JACOBIAN_ENTRY_REACT_CONST, JACOBIAN_ENTRY_RESIST, JACOBIAN_ENTRY_RESIST_CONST,
};
use crate::library::{FlowResidual, invalid};
use crate::purity::{outside_probe_domain, refinement_pair};
use crate::{InstanceEvalOutput, OsdiArena, OsdiStateSnapshot, Result, SlotClass};
use std::collections::BTreeMap;

// OpenVAF represents idt(0, ic) by x - ic in DC and ddt(x) in
// transient. A disconnected copy has an arbitrary DC Fourier coefficient
// and a neutral shooting mode. Only its periodic correction needs a constraint.
pub(super) struct FixedIntegral {
    row: usize,
    diagonal: usize,
    initial: f64,
    // Resistive couplings of the private algebraic output at initialization.
    entries: Box<[(usize, f64)]>,
}

impl FixedIntegral {
    fn from_ic(node: usize, out: &InstanceEvalOutput<'_>) -> Option<Self> {
        let map = out.scatter;
        let slot = map.node_mapping[node];
        let row = slot as usize;
        if map.slot_class.get(row) != Some(&SlotClass::Internal)
            || map.node_mapping.iter().filter(|&&s| s == slot).count() != 1
        {
            return None;
        }
        let diagonal = map.jacobian.iter().position(|&p| p == (slot, slot))?;
        let initial = -out.f[row];
        if out.jr[diagonal] != 1. || !initial.is_finite() {
            return None;
        }

        // A state may drive a private voltage source and its branch current.
        // Follow nonzero gains through those algebraic rows. An observable
        // output, a second store or any input to the IC precludes a hold.
        let mut private = vec![slot];
        let mut cursor = 0;
        while let Some(&col) = private.get(cursor) {
            cursor += 1;
            for (i, &(r, c)) in map.jacobian.iter().enumerate() {
                if c == col && out.jr[i] != 0. && !private.contains(&r) {
                    if !matches!(
                        map.slot_class.get(r as usize),
                        Some(SlotClass::Internal | SlotClass::Flow)
                    ) {
                        return None;
                    }
                    private.push(r);
                }
            }
        }
        let mut entries = Vec::new();
        for (i, &(r, c)) in map.jacobian.iter().enumerate() {
            if i != diagonal && (r == slot || private.contains(&c)) {
                if (r == slot && out.jr[i] != 0.) || out.jq[i] != 0. {
                    return None;
                }
                entries.push((i, out.jr[i]));
            }
        }
        Some(Self {
            row,
            diagonal,
            initial,
            entries: entries.into(),
        })
    }

    fn matches(&self, out: &InstanceEvalOutput<'_>, x: f64, dynamic: bool) -> bool {
        let (f, q, g, c) = if dynamic {
            (0., x, 0., 1.)
        } else {
            (x - self.initial, self.initial, 1., 0.)
        };
        out.f[self.row] == f
            && out.q[self.row] == q
            && out.lim_rhs_resist[self.row] == 0.
            && out.lim_rhs_react[self.row] == 0.
            && out.jr[self.diagonal] == g
            && out.jq[self.diagonal] == c
            && self
                .entries
                .iter()
                .all(|&(i, value)| out.jr[i] == value && out.jq[i] == 0.)
    }
}

impl OsdiArena {
    /// Compact (equation, potential) slots for indirect ddt(V(n)) laws.
    /// Only a private dimensionless equation with one constant off-diagonal
    /// storage derivative can use the potential to bound rate roundoff.
    pub fn indirect_state_pairs(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let m = self.model();
        let map = self.scatter();
        m.implicit_states.iter().filter_map(move |&node| {
            let row = map.node_mapping[node];
            let mut storage = m
                .jac
                .iter()
                .filter(|j| j.nodes.node_1 as usize == node && j.react_ptr_off != u32::MAX);
            let entry = storage.next()?;
            let col = map.node_mapping[entry.nodes.node_2 as usize];
            (row != col
                && storage.next().is_none()
                && entry.flags & JACOBIAN_ENTRY_REACT_CONST != 0
                && map.slot_class.get(row as usize) == Some(&SlotClass::Internal)
                && map.slot_class.get(col as usize) == Some(&SlotClass::Internal)
                && map.node_mapping.iter().filter(|&&s| s == row).count() == 1)
                .then_some((row as usize, col as usize))
        })
    }

    /// Compact slots storing Q = x and their direct voltage and current gains.
    /// Probe each configured instance since identical layouts can have different gains.
    pub fn integrator_gains(&mut self) -> Result<Vec<(usize, [f64; 2])>> {
        let map = self.scatter();
        let mut states = Vec::new();
        for &node in &self.model().implicit_states {
            let slot = map.node_mapping[node];
            if map.slot_class.get(slot as usize) != Some(&SlotClass::Internal)
                || map.node_mapping.iter().filter(|&&s| s == slot).count() != 1
            {
                continue;
            }
            // OpenVAF includes derivatives of a bias-dependent idt initial
            // condition in the sparsity pattern. Require an isolated state
            // column and check the actual transient row at both biases.
            let mut storage = map
                .jacobian
                .iter()
                .zip(self.reactive_entries())
                .filter(|&(&(_, col), reactive)| reactive && col == slot);
            if let Some((&(r, c), _)) = storage.next()
                && (r, c) == (slot, slot)
                && storage.next().is_none()
            {
                states.push((slot as usize, [0_f64; 2]));
            }
        }
        if states.is_empty() {
            return Ok(states);
        }
        let start = self.snapshot();
        let lib = self.lib.clone();
        let model = &lib.models[self.id as usize];
        let mut bias = vec![0.; self.active_nodes()];
        for scale in [0., 0.75] {
            self.drive_probe(&mut bias, scale);
            for &(slot, _) in &states {
                bias[slot] = scale / (slot + 1) as f64;
            }
            let probe = self.with_probe(|arena| {
                let out = arena.eval_newton_with_gmin(&bias, 0., ANALYSIS_TRAN, arena.gmin)?;
                states.retain_mut(|(slot, gains)| {
                    if out.q[*slot] != bias[*slot] {
                        return false;
                    }
                    for k in out.scatter.active_jacobian_indices() {
                        let (row, col) = out.scatter.jacobian[k];
                        if row as usize == *slot && row != col && out.jq[k] != 0. {
                            return false;
                        }
                        if col as usize != *slot {
                            continue;
                        }
                        if row == col && out.jq[k] != 1. {
                            return false;
                        }
                        // Feedback into another state has units of a rate.
                        // Counting it as output gain would include pole frequencies.
                        let node = model.jac[k].nodes.node_1 as usize;
                        match model.flow_residual[node] {
                            FlowResidual::Voltage => gains[0] = gains[0].max(out.jr[k].abs()),
                            FlowResidual::Current => gains[1] = gains[1].max(out.jr[k].abs()),
                            FlowResidual::Ambiguous => (),
                        }
                    }
                    true
                });
                Ok(())
            });
            self.restore(&start)?;
            // A model can be undefined away from the solved operating point.
            // Leave ordinary charge control intact on an inconclusive probe.
            if probe.is_err() {
                return Ok(Vec::new());
            }
        }
        Ok(states)
    }

    pub(super) fn identify_fixed_integrals(&mut self) -> Result<()> {
        if self.model().implicit_states.is_empty()
            || self.model_uses_abstime()
            || !self.purity_report().periodic_memoryless()
        {
            return Ok(());
        }
        // Selection is per configured instance, even on a certificate hit.
        // An unsuccessful optional probe leaves the native equations intact.
        let start = self.snapshot();
        let found = self.with_probe(|arena| arena.probe_integrals(&start));
        self.restore(&start)?;
        if let Ok(states) = found
            && !states.is_empty()
        {
            match &mut self.transient {
                super::Transient::Osdi05(rt) => rt.fixed_integrals = states,
                super::Transient::Idle => self.transient = super::Transient::FixedIntegrals(states),
                _ => (),
            }
        }
        Ok(())
    }

    fn probe_integrals(&mut self, start: &OsdiStateSnapshot) -> Result<Box<[FixedIntegral]>> {
        let mut bias = vec![0.; self.active_nodes()];
        let lib = self.lib.clone();
        let model = &lib.models[self.id as usize];
        // A zero gain at a finite set of biases cannot rule out gated feedback.
        // PSP NQS shares one sparsity pattern across all nine collocation
        // points, but the configured point count disables the trailing inputs.
        let nqs = if model.name == "PSPNQS103VA" && model.implicit_states.len() == 9 {
            match self.get_int_param(crate::ParamScope::Model, "swnqs")? {
                n @ 0..=3 => n as usize,
                4..=6 => 5,
                _ => 9,
            }
        } else {
            usize::MAX
        };
        let out = self.eval(&bias, 0., ANALYSIS_TRAN | ANALYSIS_IC)?;
        let mut states: Vec<_> = model
            .implicit_states
            .iter()
            .enumerate()
            .filter_map(|(index, &node)| {
                let state = FixedIntegral::from_ic(node, &out)?;
                let constant = state.entries.iter().all(|&(i, _)| {
                    let flags = model.jac[i].flags;
                    flags & (JACOBIAN_ENTRY_RESIST | JACOBIAN_ENTRY_RESIST_CONST)
                        != JACOBIAN_ENTRY_RESIST
                        && flags & (JACOBIAN_ENTRY_REACT | JACOBIAN_ENTRY_REACT_CONST)
                            != JACOBIAN_ENTRY_REACT
                });
                (constant || index >= nqs).then_some(state)
            })
            .collect();
        // Exercise private feedback away from equilibrium. Even an arbitrarily
        // weak nonzero input or derivative disqualifies the integral.
        for scale in [0.75, -0.05] {
            for (i, v) in bias.iter_mut().enumerate() {
                *v = scale / (1 + i) as f64;
            }
            for flags in [ANALYSIS_DC | ANALYSIS_STATIC, ANALYSIS_TRAN] {
                self.restore(start)?;
                let out = self.eval_dae_with_gmin(&bias, 0., flags, self.gmin, true)?;
                states.retain(|s| s.matches(&out, bias[s.row], flags == ANALYSIS_TRAN));
            }
        }
        Ok(states.into())
    }

    /// Number of disconnected integrals with a fixed initial value at setup.
    pub fn num_fixed_integrals(&self) -> usize {
        self.transient.fixed_integrals().len()
    }

    /// Local rows to pin in a periodic linearization. Call immediately after
    /// an unlimited transient Newton stamp. Reject a contradicted declaration
    /// instead of switching equations partway through an orbit.
    pub fn fixed_integral_rows(&self) -> impl Iterator<Item = Result<usize>> + '_ {
        let out = self.stamp_output(super::EvalMode::Newton, 0, None, false);
        let x = self.storage.values(self.prev_solve());
        self.transient.fixed_integrals().iter().map(move |s| {
            if !self.combined && s.matches(&out, x[s.row], true) {
                Ok(s.row)
            } else {
                Err(invalid(format!(
                    "unexpected active integral in row {}",
                    s.row
                )))
            }
        })
    }
}

#[derive(Default, Clone)]
pub(super) struct ChargeRow {
    electrical: bool,
    other: bool,
    charge: f64,
}

struct FrozenRhs {
    resist: [Vec<f64>; 2],
    charge: Option<[Vec<f64>; 2]>,
}

// A unit column and its negation cancel the bias-dependent RHS offset.
fn frozen_rhs_pair(
    len: usize,
    col: usize,
    mut load: impl FnMut(&mut [f64], &mut [f64]),
) -> [Vec<f64>; 2] {
    let mut probe = vec![0.; len];
    [1., -1.].map(|sign| {
        probe[col] = sign;
        let mut rhs = vec![0.; len];
        load(&mut rhs, &mut probe);
        rhs
    })
}

const FLOORS: [f64; 2] = [1e-10, 1e-19];
const DERIVATIVES: [&str; 2] = ["dF/dV", "dQ/dV"];

fn derivative_matches(fd: f64, expected: f64, floor: f64, scale: f64, roundoff_span: f64) -> bool {
    let roundoff = 16. * f64::EPSILON * scale / roundoff_span;
    let tol = floor + 1e-3 * fd.abs().max(expected.abs()) + roundoff;
    fd.is_finite() && expected.is_finite() && (fd - expected).abs() <= tol
}

impl OsdiArena {
    /// Check static current and transient current/charge derivatives, including
    /// both polarities of MOS gate drive. Each finite-difference sample starts
    /// from the same snapshot, restored again on success and failure.
    /// Confirm non-voltage potentials at a second scale even when the first
    /// centered difference agrees with the stamp.
    /// The relative FD tolerance is 0.1%, with absolute floors of 1e-10 S and
    /// 1e-19 F and an allowance for cancellation in the residual difference.
    pub fn qualify(&mut self) -> Result<()> {
        let rating = if self.model().name.starts_with("hisimhv") {
            self.get_real_param(crate::ParamScope::Model, "vds_max")
                .unwrap_or(100.)
        } else {
            100.
        };
        self.qualify_with_hv_rating(rating)
    }

    /// Override the default HiSIM_HV drain test ceiling with the card rating.
    pub fn qualify_with_hv_rating(&mut self, hv_rating: f64) -> Result<()> {
        self.with_probe(|arena| arena.run_qualification(hv_rating))
    }

    fn run_qualification(&mut self, hv_rating: f64) -> Result<()> {
        if !hv_rating.is_finite() || hv_rating <= 0. {
            return Err(invalid("invalid HV rating"));
        }

        let start = self.snapshot();
        let n = self.active_nodes();
        let result: Result<()> = (|| {
            // With internal unknowns a forced terminal bias is not a solved
            // operating point. Use zero excitation for the noise measurement.
            self.check_noise(&vec![0.; n])?;
            let mut charge_rows = Vec::new();
            let biases = self.qualification_biases(hv_rating);
            let mut check = |bias: &[f64]| {
                self.restore(&start)?;
                let transfer = self.psp_noise_transfer(bias)?;
                for analysis in [ANALYSIS_DC | ANALYSIS_STATIC, ANALYSIS_TRAN] {
                    self.restore(&start)?;
                    self.check_jacobians(
                        bias,
                        &start,
                        analysis,
                        transfer.as_ref(),
                        &mut charge_rows,
                    )?;
                }
                if self.scatter().terminal_columns.len() == n && self.noise_bias_supported(bias) {
                    self.restore(&start)?;
                    self.check_noise(bias)?;
                }
                Ok(())
            };
            for bias in biases {
                // Only the explicit high-voltage probes exceed the synthetic
                // search range. A low-voltage retry cannot certify the rating.
                let peak = bias.iter().fold(0_f64, |max, v| max.max(v.abs()));
                if peak > 2. {
                    check(&bias)?;
                    continue;
                }
                crate::purity::retry_probe(check(&bias), |factor| {
                    let factor = if peak * factor.abs() > 2. {
                        factor.signum() * (2. / peak)
                    } else {
                        factor
                    };
                    check(&bias.iter().map(|v| v * factor).collect::<Vec<_>>())
                })?;
            }
            Ok(())
        })();
        self.restore(&start)?;
        result.map_err(|e| match e {
            crate::OsdiError::InvalidDescriptor(reason)
            | crate::OsdiError::NoiseDensity(reason) => crate::OsdiError::QualificationFailed {
                model: self.model().name.clone(),
                reason,
            },
            other => other,
        })
    }

    // The pinned CMG and IMG multiply the flicker density by sigvds.
    // Probe PSD in the forward orientation only. Both orientations still
    // undergo the full DAE checks. Noise analysis rejects any negative PSD.
    fn noise_bias_supported(&mut self, bias: &[f64]) -> bool {
        if !matches!(self.model().name.as_str(), "bsimcmg_va" | "bsimimg") {
            return true;
        }
        let sign = self
            .get_int_param(crate::ParamScope::Model, "type")
            .unwrap_or(1);
        let voltage = |pin: &str| {
            self.node_names()
                .iter()
                .position(|name| name == pin)
                .and_then(|i| bias.get(self.scatter().node_mapping[i] as usize))
                .copied()
                .unwrap_or(0.)
        };
        f64::from(sign) * (voltage("di") - voltage("si")) >= 0.
    }

    fn qualification_biases(&mut self, hv_rating: f64) -> Vec<Vec<f64>> {
        let n = self.active_nodes();
        let nqs_gate = (self.model().name == "PSPNQS103VA").then(|| {
            f64::from(
                self.get_int_param(crate::ParamScope::Model, "type")
                    .unwrap_or(1),
            )
        });
        let mut biases = Vec::new();
        for scale in [0.05, 0.75] {
            let mut bias = vec![0.; n];
            for &col in &self.scatter().terminal_columns {
                bias[col as usize] = scale / (1. + f64::from(col));
            }
            // Give internal contacts on collapsible branches distinct
            // potentials too. Equal intrinsic collector voltages put the
            // MEXTRAM epilayer exactly on its forward/reverse boundary.
            for pair in self.model().pairs.iter().filter(|p| p.node_2 != GROUND) {
                for node in [pair.node_1, pair.node_2] {
                    let slot = self.scatter().node_mapping[node as usize];
                    if self.scatter().slot_class.get(slot as usize) == Some(&SlotClass::Internal) {
                        bias[slot as usize] = scale / (1. + f64::from(slot));
                    }
                }
            }
            // In weak inversion the PSP NQS channel equations subtract
            // nearly equal terms. Bias the intrinsic gate like the MOS
            // probes below so the charge differences are resolvable.
            if let Some(gate) = nqs_gate {
                for (name, &slot) in self.node_names().iter().zip(&self.scatter().node_mapping) {
                    if matches!(name.as_str(), "G" | "GP") && slot != GROUND {
                        bias[slot as usize] = gate;
                    }
                }
            }
            biases.push(bias);
        }
        // For MOS descriptors drive the gate and drain relative to the
        // source/body. Include intrinsic nodes behind access resistances.
        let terminals = &self.node_names()[..self.model().terminals];
        if ["d", "s"]
            .iter()
            .all(|t| terminals.iter().any(|n| n.eq_ignore_ascii_case(t)))
            && terminals
                .iter()
                .any(|n| n.eq_ignore_ascii_case("g") || n.eq_ignore_ascii_case("fg"))
        {
            let nodes = self.node_names().iter().zip(&self.scatter().node_mapping);
            let drains: Vec<_> = nodes
                .clone()
                .filter(|(name, _)| {
                    name.eq_ignore_ascii_case("d") || name.eq_ignore_ascii_case("di")
                })
                .map(|(_, &slot)| slot)
                .collect();
            // With D grounded, probing S at zero straddles the MOS
            // forward/reverse boundary. Shift S and B together so the
            // second probe also works when they share a slot.
            let common = if drains.contains(&GROUND) { -0.025 } else { 0. };
            // A shared D/B slot used to take the bulk bias. Keep that
            // reverse VDS sample explicitly, including behind a drain
            // resistance, without overwriting either forward sample.
            let tied = nodes.clone().any(|(name, slot)| {
                matches!(
                    name.to_ascii_lowercase().as_str(),
                    "b" | "bi" | "sbulk" | "dbulk"
                ) && drains.contains(slot)
            });
            let mut samples = Vec::new();
            match self.model().name.to_ascii_lowercase().as_str() {
                "asmhemt" | "mvsg" | "mvsg_cmc" => {
                    for gate in [-8., 0., 2.] {
                        for drain in [0.1, 10., 100.] {
                            samples.push((gate, drain, 0., 0.));
                        }
                    }
                }
                "hisimhv_va" | "hisimhv_n4_va" | "hisimhv_n5_va" | "hisimhv" => {
                    for sign in [-1., 1.] {
                        for drain in [5_f64.min(hv_rating), hv_rating] {
                            samples.push((5. * sign, drain * sign, 0., 0.));
                        }
                    }
                }
                _ => (),
            }
            let reverse = tied.then_some((-0.05, 0.025, -0.05));
            for (drain, source, body) in [(0.75, 0.025, -0.05), (0.75, common, common)]
                .into_iter()
                .chain(reverse)
            {
                for polarity in [-1., 1.] {
                    samples.push((
                        polarity,
                        polarity * drain,
                        polarity * source,
                        polarity * body,
                    ));
                }
            }
            for (gate, drain, source, body) in samples {
                let mut bias = vec![0.; n];
                for (name, &slot) in nodes.clone() {
                    let volts = match name.to_ascii_lowercase().as_str() {
                        "g" | "fg" | "gp" | "gi" | "ge" | "gi1" | "gi2" => gate,
                        "d" | "di" | "dp" => drain,
                        "s" | "si" | "sp" => source,
                        // A bulk contact tied to D or DI must not pull
                        // the drain to the common source/body voltage.
                        "b" | "bi" | "sbulk" | "dbulk" | "bp" | "bg" | "e"
                            if !drains.contains(&slot) =>
                        {
                            body
                        }
                        _ => continue,
                    };
                    if slot != GROUND {
                        bias[slot as usize] = volts;
                    }
                }
                biases.push(bias);
            }
        }
        biases
    }

    fn check_noise(&mut self, bias: &[f64]) -> Result<()> {
        if self.model().noise_sources.is_empty() {
            return Ok(());
        }
        self.prepare_noise_sources(bias, 0.)?;
        let mut psd = vec![0.; self.model().noise_sources.len()];
        let mut log_density = Vec::new();
        for hz in [1., 1e6] {
            self.load_densities(hz, &mut psd, &mut log_density)?;
        }
        Ok(())
    }

    // The ABI residual loaders also accumulate the discarded ground row here.
    fn residual_with_ground(&self, reactive: bool) -> &[f64] {
        &self
            .storage
            .values(self.model().layout.residual[usize::from(reactive)])[..=self.active_nodes()]
    }

    // Read one unmerged charge from the evaluated descriptor. The loader
    // validated the alignment and extent of each present residual slot.
    fn descriptor_charge(&self, node: usize) -> f64 {
        let offset = self.model().charge_offsets[node];
        if offset == u32::MAX {
            return 0.;
        }
        self.storage.values(super::Buffer::<false> {
            off: offset as usize,
            len: 1,
        })[0]
    }

    pub(crate) fn isolated_charge(&self, diagonal: usize) -> f64 {
        self.descriptor_charge(self.model().jac[diagonal].nodes.node_1 as usize)
    }

    // Static Newton loads only Q. Its separate capacitance evaluation
    // supplies the same descriptor slots as an ordinary dynamic stamp.
    pub(crate) fn charge_balance(
        &self,
        bias: &[f64],
        static_jq: Option<&[f64]>,
        rel_tol: f64,
    ) -> (bool, f64, f64) {
        let jq = static_jq.unwrap_or_else(|| self.storage.values(self.model().layout.jac[1]));
        crate::purity::charge_balance(self, jq, bias, self.residual_with_ground(true), rel_tol)
    }

    // A tied/grounded row can also contain heat or an algebraic constraint.
    // In that case recover just its electrical contributions from the ABI's
    // declared reactive residual slots. Ordinary rows use the loaded residual.
    pub(super) fn check_total_charge(
        &self,
        rows: &mut Vec<ChargeRow>,
        ground_charge: f64,
    ) -> Result<()> {
        let n = self.active_nodes();
        rows.clear();
        rows.resize(n + 1, ChargeRow::default());
        for (&node, &is_electrical) in self
            .scatter()
            .node_mapping
            .iter()
            .zip(&self.model().electrical)
        {
            let row = if node == GROUND { n } else { node as usize };
            if is_electrical {
                rows[row].electrical = true;
            } else {
                rows[row].other = true;
            }
        }

        for (row, &value) in rows.iter_mut().zip(self.residual_with_ground(true)) {
            if !row.other {
                row.charge = value;
            }
        }
        let m = self.model();
        for (i, &slot) in self.scatter().node_mapping.iter().enumerate() {
            let row = if slot == GROUND {
                self.active_nodes()
            } else {
                slot as usize
            };
            if rows[row].other && m.electrical[i] {
                rows[row].charge += self.descriptor_charge(i);
            }
        }
        balance(
            rows.iter()
                .filter_map(|r| r.electrical.then_some(r.charge))
                .chain([ground_charge]),
            "charge",
        )
    }

    // OpenVAF can keep residual slots for a sensed noise current and its
    // terminating conductance even when their gains exist only in the
    // linearization. Require a private current equation driven solely by a
    // grounded noise source. An ordinary branch with noise still needs FD.
    fn noise_transfer_columns(&self) -> Vec<usize> {
        const CONSTANT_G: u32 = JACOBIAN_ENTRY_RESIST | JACOBIAN_ENTRY_RESIST_CONST;
        let m = self.model();
        let map = self.scatter();
        let private = |node: usize| {
            let slot = map.node_mapping[node];
            node >= m.terminals
                && slot != GROUND
                && map.node_mapping.iter().filter(|&&s| s == slot).count() == 1
        };
        let mut columns = Vec::new();
        for &node in &m.noise_nodes {
            let col = map.node_mapping[node] as usize;
            if map.slot_class.get(col) == Some(&SlotClass::SmallSignal) {
                columns.push(col);
                continue;
            }
            let flow = node as u32;
            if m.node_class[node] != SlotClass::Flow
                || m.flow_residual[node] != FlowResidual::Current
                || !private(node)
                || !m.noise_sources.iter().any(|(_, p)| {
                    (p.node_1 == flow && p.node_2 == GROUND)
                        || (p.node_2 == flow && p.node_1 == GROUND)
                })
            {
                continue;
            }
            let mut row = m.jac.iter().filter(|j| j.nodes.node_1 == flow);
            let Some(diagonal) = row.next() else { continue };
            if row.next().is_some()
                || diagonal.nodes.node_2 != flow
                || diagonal.flags & CONSTANT_G != CONSTANT_G
                || diagonal.react_ptr_off != u32::MAX
            {
                continue;
            }
            columns.push(col);
            // A parallel load sees just its own potential and the sensed
            // current. Never extend this rule to a terminal or a tied slot.
            for j in m.jac.iter().filter(|j| j.nodes.node_2 == flow) {
                let r = j.nodes.node_1;
                let i = r as usize;
                if m.node_class[i] == SlotClass::Internal
                    && private(i)
                    && j.flags & CONSTANT_G == CONSTANT_G
                    && m.jac.iter().all(|e| {
                        e.nodes.node_1 != r || e.nodes.node_2 == r || e.nodes.node_2 == flow
                    })
                {
                    columns.push(map.node_mapping[i] as usize);
                }
            }
        }
        columns
    }

    // With eval frozen, the DC RHS is affine in prev_solve with slope G.
    // The transient RHS has slope G + alpha*C. Subtract its alpha=0 load
    // from its alpha=1 load to isolate charge for implicit noise equations.
    fn noise_rhs_columns(&self, dynamic: bool) -> BTreeMap<usize, FrozenRhs> {
        let mut columns = BTreeMap::new();
        let m = self.model();
        let Some(dc) = m.spice_rhs_dc else {
            return columns;
        };
        let len = self.active_nodes() + 1; // ABI mapping includes ground.
        let (inst, model) = self.data();
        for col in self.noise_transfer_columns() {
            columns.entry(col).or_insert_with(|| {
                // SAFETY: The ABI loader belongs to this live model. Both disjoint slices span
                // the mapped rows plus ground.
                let resist = frozen_rhs_pair(len, col, |rhs, v| unsafe {
                    dc(inst, model, rhs.as_mut_ptr(), v.as_mut_ptr())
                });
                let charge = m.spice_rhs_tran.filter(|_| dynamic).map(|tran| {
                    frozen_rhs_pair(len, col, |rhs, v| {
                        let mut base = vec![0.; len];
                        // SAFETY: The transient loader receives distinct live input and output
                        // buffers covering all mapped rows plus ground.
                        unsafe {
                            tran(inst, model, base.as_mut_ptr(), v.as_mut_ptr(), 0.);
                            tran(inst, model, rhs.as_mut_ptr(), v.as_mut_ptr(), 1.);
                        }
                        for (value, base) in rhs.iter_mut().zip(base) {
                            *value -= base;
                        }
                    })
                });
                FrozenRhs { resist, charge }
            });
        }
        columns
    }

    // PSP's I(NOII) is a white_noise source. Its deterministic value is zero,
    // but its linearized drain/source transfer is sdint * sqrt(MULT) * migid.
    // The published noise outputs independently determine that gain:
    // cigid = migid * sqrt(S_igig) / sqid, sid = MULT * sqid^2.
    fn psp_noise_transfer(&mut self, bias: &[f64]) -> Result<Option<(usize, Vec<f64>)>> {
        let m = self.model();
        if !matches!(
            m.name.as_str(),
            "PSP103VA" | "PSP103TVA" | "PSPNQS103VA" | "PSP104VA"
        ) {
            return Ok(None);
        }
        let Some((source, (_, pair))) =
            m.noise_sources.iter().enumerate().find(|(_, (name, p))| {
                name == "igig"
                    && p.node_2 == GROUND
                    && m.nodes
                        .get(p.node_1 as usize)
                        .is_some_and(|n| n == "flow(NOII)")
            })
        else {
            return Ok(None);
        };
        let col = self.scatter().node_mapping[pair.node_1 as usize] as usize;
        if self.scatter().slot_class.get(col) != Some(&SlotClass::Flow) {
            return Ok(None);
        }
        let mut density = vec![0.; m.noise_sources.len()];
        self.prepare_noise_sources(bias, 0.)?;
        // Only igig enters this calculation. The forced internal voltages
        // need not be a solved operating point for other noise sources.
        self.load_native_densities(1., &mut density, &mut Vec::new())?;
        if !density[source].is_finite() || density[source] < 0. {
            return Err(invalid("invalid PSP igig noise density"));
        }
        let corr = self.get_opvar("cigid")?;
        let gain = if corr == 0. {
            0.
        } else {
            // OSDI $mfactor scales the loaded density and the stamped
            // Jacobian, but not PSP's own operating-point variables. Undo
            // the density scaling before deriving the per-instance gain.
            let copies = self.get_real_param(crate::ParamScope::Instance, "$mfactor")?;
            let igig = density[source] / copies;
            copies * self.get_opvar("sdint")? * corr * (self.get_opvar("sid")? / igig).sqrt()
        };
        let mut transfer = vec![0.; bias.len() + 1];
        for (name, sign) in [("DI", 1.), ("SI", -1.)] {
            let node = self
                .node_names()
                .iter()
                .position(|n| n.eq_ignore_ascii_case(name))
                .ok_or_else(|| invalid("missing PSP intrinsic noise terminal"))?;
            let slot = self.scatter().node_mapping[node];
            transfer[if slot == GROUND {
                bias.len()
            } else {
                slot as usize
            }] += sign * gain;
        }
        Ok(Some((col, transfer)))
    }

    // MVSG 3.2.0 can leave the unused trap network uncollapsed. A
    // disconnected equation passes FD (zero equals zero) but makes the
    // DC system singular. Check the actual stamp so corrected DSOs work.
    fn check_mvsg_traps(&mut self, columns: &[Vec<(usize, [f64; 2])>]) -> Result<()> {
        let Ok(selector @ (1 | 2)) = self.get_int_param(crate::ParamScope::Model, "trapselect")
        else {
            return Ok(());
        };
        for (name, &slot) in self.node_names().iter().zip(&self.scatter().node_mapping) {
            let inactive = match selector {
                1 => matches!(
                    name.as_str(),
                    "dtrapin2" | "dtrapin3" | "gtrapin2" | "gtrapin3"
                ),
                _ => matches!(name.as_str(), "tr" | "tr1"),
            };
            let row = slot as usize;
            if inactive
                && self.scatter().slot_class.get(row) == Some(&SlotClass::Internal)
                && !columns
                    .iter()
                    .flatten()
                    .any(|&(r, [g, _])| r == row && g != 0.)
            {
                return Err(invalid(format!(
                    "trapselect={selector}: singular DC Jacobian, empty internal row {row} ({name})"
                )));
            }
        }
        Ok(())
    }

    fn check_jacobians(
        &mut self,
        bias: &[f64],
        start: &OsdiStateSnapshot,
        analysis: u32,
        psp_transfer: Option<&(usize, Vec<f64>)>,
        charge_rows: &mut Vec<ChargeRow>,
    ) -> Result<()> {
        let n = bias.len();
        // The last row accumulates current and charge returned to circuit ground.
        let row_of = |r: u32| if r == GROUND { n } else { r as usize };
        // Static Newton requests G and Q but omits C. Recover only C
        // from a separate evaluation, then check the actual solver stamp
        // (including its Q) from the same native history.
        let dynamic = analysis & ANALYSIS_STATIC == 0;
        let reactive = if !dynamic && self.scatter().shunts.iter().any(|s| !s.coupling.is_empty()) {
            let jq = self
                .eval_newton_with_gmin(bias, 0., analysis, self.gmin)?
                .jq
                .to_vec();
            self.restore(start)?;
            Some(jq)
        } else {
            None
        };
        let out = self.eval_dae_with_gmin(bias, 0., analysis, self.gmin, true)?;
        let jq = reactive.as_deref().unwrap_or(out.jq);
        let mut columns = vec![Vec::new(); n];
        for ((&(r, c), &g), &cap) in out.scatter.jacobian.iter().zip(out.jr).zip(jq) {
            if !g.is_finite() || !cap.is_finite() {
                return Err(self.nonfinite_stamp(format!("nonfinite Jacobian slot ({r}, {c})")));
            }
            if c != GROUND {
                columns[c as usize].push((row_of(r), [g, cap]));
            }
        }
        // Static Newton without coupled storage supplies no C. Its backing
        // buffer may still hold an earlier transient stamp.
        let (conserved, max, ground) = if dynamic || reactive.is_some() {
            self.charge_balance(bias, reactive.as_deref(), 1e-9)
        } else {
            (true, 0., 0.)
        };
        if !conserved {
            return Err(invalid(format!(
                "nonconserving charge Jacobian column, max sum {max:e}"
            )));
        }
        let mvsg = self.model().name == "mvsg_cmc";
        if mvsg && analysis & ANALYSIS_STATIC != 0 {
            self.check_mvsg_traps(&columns)?;
        }
        let noise_rhs = self.noise_rhs_columns(dynamic);
        let nominal = [false, true].map(|reactive| self.residual_with_ground(reactive).to_vec());
        if nominal.iter().flatten().any(|v| !v.is_finite()) {
            return Err(self.nonfinite_stamp("nonfinite residual at qualification bias"));
        }
        self.check_total_charge(charge_rows, ground)?;
        let nqs = self.model().name == "PSPNQS103VA";
        let kinds = 1 + usize::from(dynamic);
        let mut trial = bias.to_vec();
        for (col, entries) in columns.iter().enumerate() {
            let mut jac = vec![[0.; 2]; n + 1];
            for &(row, values) in entries {
                jac[row][0] += values[0];
                jac[row][1] += values[1];
            }
            // MVSG evaluates absolute temperature from a temperature rise.
            // A microkelvin step loses precision in the cold channel current.
            // Use a millikelvin for this column only, with the same tolerances.
            let h = if mvsg && self.scatter().slot_class[col] == SlotClass::Thermal {
                1e-3
            } else {
                1e-6 * (1. + bias[col].abs())
            };
            let hi = bias[col] + h;
            let lo = bias[col] - h;
            // Every sample differentiates the solver's residual-only path
            // from the same native history as the Newton stamp.
            let mut sample = |arena: &mut Self, voltage| -> Result<()> {
                trial[col] = voltage;
                arena.restore(start)?;
                arena.eval_dae_with_gmin(&trial, 0., analysis, arena.gmin, false)?;
                Ok(())
            };
            sample(self, hi)?;
            let plus = [false, true].map(|reactive| self.residual_with_ground(reactive).to_vec());
            sample(self, lo)?;
            let mut cancelled = Vec::new();
            let mut mismatch = None;
            let mut min_step: Option<f64> = None;
            for (kind, (upper, floor)) in plus[..kinds].iter().zip(FLOORS).enumerate() {
                let lower = self.residual_with_ground(kind == 1);
                for row in 0..=n {
                    let (mut plus, mut minus, mut step) = (upper[row], lower[row], hi - lo);
                    // Only a flat noiseless residual can omit a noise transfer.
                    // A varying residual always supplies its own derivative.
                    let mut residual_fd = true;
                    let flat = plus == nominal[kind][row] && plus == minus;
                    if flat
                        && (row != col || plus == 0.)
                        && let Some(rhs) = noise_rhs.get(&col)
                    {
                        let samples = if kind == 0 {
                            Some(&rhs.resist)
                        } else {
                            rhs.charge.as_ref()
                        };
                        if let Some([hi_rhs, lo_rhs]) = samples {
                            residual_fd = false;
                            (plus, minus, step) = (hi_rhs[row], lo_rhs[row], 2.);
                        }
                    }
                    let mut fd = (plus - minus) / step;
                    if kind == 0
                        && flat
                        && row != col
                        && let Some((flow, gains)) = psp_transfer
                        && col == *flow
                    {
                        fd = gains[row];
                        residual_fd = false;
                    }
                    let expected = jac[row][kind];
                    let scale = plus.abs().max(minus.abs());
                    // On a large standing current the summed-row allowance
                    // can cover a real slope. Two rounded endpoints lose at
                    // most one ulp in their difference. Check both half spans
                    // for a resolved change in the same direction.
                    let monotone = kind == 0 && residual_fd && expected == 0. && {
                        let center = nominal[kind][row];
                        let ulp = scale - scale.next_down();
                        ((plus > center && center > minus) || (plus < center && center < minus))
                            && (plus - minus).abs() > ulp + floor * step
                    };
                    if monotone || !derivative_matches(fd, expected, floor, scale, step) {
                        let which = DERIVATIVES[kind];
                        let error = || {
                            let detail = format!(
                                "{which} row {row} col {col}: stamped {expected:e}, FD {fd:e}, samples {plus:e} and {minus:e} at bias {bias:?}"
                            );
                            if residual_fd && (!plus.is_finite() || !minus.is_finite()) {
                                self.nonfinite_stamp(detail)
                            } else {
                                invalid(detail)
                            }
                        };
                        if !residual_fd || !expected.is_finite() {
                            return Err(error());
                        }
                        if mismatch.as_ref().is_none_or(outside_probe_domain) {
                            mismatch = Some(error());
                        }
                        // Stop shrinking before rounding can hide the original
                        // discrepancy. An overflow off bias needs a smaller step.
                        let limit = if fd.is_finite() {
                            1000. * f64::EPSILON * scale / (fd - expected).abs()
                        } else {
                            0.
                        };
                        // PSP NQS subtracts large terms in its internal
                        // equations, so the final residual understates the
                        // cancellation even away from weak inversion.
                        let nqs_row =
                            nqs && self.scatter().slot_class.get(row) == Some(&SlotClass::Internal);
                        // PSP103 also cancels internal currents before scaling
                        // the terminal result by $mfactor. Shrinking the span
                        // amplifies that noise. Verify the wider secant below
                        // with the original absolute and relative tolerances.
                        let psp_terminal = psp_transfer.is_some()
                            && self.scatter().slot_class.get(row) == Some(&SlotClass::Terminal);
                        // Curvature alone can reduce the slope error at 2h.
                        // Require a flat stencil or a current difference error
                        // near the row's noise floor. Allow four times the
                        // usual 16 epsilon for summed currents.
                        let cancelled_current = step < limit
                            && (flat || (fd - expected).abs() * step <= 64. * f64::EPSILON * scale);
                        // A zero stamp has no small signal to recover by widening.
                        // The local change exceeds endpoint rounding. A wider
                        // secant could skip it entirely. Only refine inward.
                        if kind == 0
                            && expected != 0.
                            && fd.is_finite()
                            && (cancelled_current || nqs_row || psp_terminal)
                        {
                            let retry = (psp_terminal && step >= limit).then_some(limit);
                            // Quantized currents can give identical slopes at h
                            // and 2h. If one side repeats the center, check if
                            // the other sample also repeats at the next span.
                            let plateau = if !cancelled_current {
                                None
                            } else if plus == nominal[kind][row] {
                                Some(minus)
                            } else if minus == nominal[kind][row] {
                                Some(plus)
                            } else {
                                None
                            };
                            cancelled.push((row, expected, retry, fd - expected, plateau, false));
                        } else {
                            min_step = Some(min_step.unwrap_or(0.).max(limit));
                        }
                    }
                }
            }
            // A guard on a secondary probe cannot erase a finite mismatch
            // at this bias. Fatal and replay errors still take precedence.
            let preserve_mismatch = |err| {
                if outside_probe_domain(&err)
                    && let Some(original) = &mismatch
                {
                    original.clone()
                } else {
                    err
                }
            };
            if !cancelled.is_empty() {
                // Internal current cancellation can exceed the roundoff
                // estimated from the net row even at 16h. For unresolved
                // rows require agreement at two consecutive wider spans,
                // using the original tolerances at each actual span.
                for factor in [2., 16., 64., 256., 1024.] {
                    let (hi, lo) = (bias[col] + factor * h, bias[col] - factor * h);
                    sample(self, hi).map_err(preserve_mismatch)?;
                    let upper = self.residual_with_ground(false).to_vec();
                    sample(self, lo).map_err(preserve_mismatch)?;
                    let lower = self.residual_with_ground(false);
                    let mut resolved = true;
                    cancelled.retain_mut(
                        |&mut (row, expected, retry, initial, plateau, ref mut previous)| {
                            let (u, v) = (upper[row], lower[row]);
                            let fd = (u - v) / (hi - lo);
                            if factor == 2. {
                                // Roundoff in the current difference contributes
                                // half as much slope error at twice the span. Unless
                                // samples repeat, require at least half that
                                // improvement or a sign reversal.
                                // A coherent local slope must survive even if the
                                // response vanishes farther from the bias.
                                let error = fd - expected;
                                if error.is_finite()
                                    && (plateau == Some(u)
                                        || plateau == Some(v)
                                        || error.signum() != initial.signum()
                                        || error.abs() <= 0.75 * initial.abs())
                                {
                                    return true;
                                }
                                if let Some(limit) = retry {
                                    min_step = Some(min_step.unwrap_or(0.).max(limit));
                                } else {
                                    resolved = false;
                                }
                                return false;
                            }
                            let matched = derivative_matches(
                                fd,
                                expected,
                                FLOORS[0],
                                u.abs().max(v.abs()),
                                hi - lo,
                            );
                            let last = std::mem::replace(previous, matched);
                            if matched && (factor == 16. || last) {
                                return false;
                            }
                            if let Some(limit) = retry {
                                // Shrinking remains viable for curved PSP laws.
                                min_step = Some(min_step.unwrap_or(0.).max(limit));
                                return false;
                            }
                            true
                        },
                    );
                    if !resolved {
                        return Err(mismatch.unwrap());
                    }
                    if cancelled.is_empty() {
                        break;
                    }
                }
                if !cancelled.is_empty() {
                    return Err(mismatch.unwrap());
                }
            }
            // OSDI gives units but no per-node abstol. Even an exact match
            // at the voltage step can be a secant across a saturated branch.
            let confirm = mismatch.is_none()
                && matches!(
                    self.scatter().slot_class[col],
                    SlotClass::Internal | SlotClass::Terminal
                )
                && self
                    .model()
                    .non_voltage_potentials
                    .iter()
                    .any(|&node| self.scatter().node_mapping[node] as usize == col);
            if min_step.is_some() || confirm {
                match refine_column(bias[col], h, min_step, &nominal[..kinds], &jac, |x| {
                    sample(self, x).map_err(preserve_mismatch)?;
                    Ok([false, true].map(|reactive| self.residual_with_ground(reactive).to_vec()))
                })? {
                    Refinement::Matched => (),
                    Refinement::Unresolved => {
                        return Err(mismatch.unwrap_or_else(|| {
                            self.nonfinite_stamp(format!(
                                "no finite refinement for column {col} at bias {bias:?}"
                            ))
                        }));
                    }
                    Refinement::Mismatch { kind, row, fd } => {
                        // A pole at the original step must not turn a finite
                        // disagreement into a retry at a different bias.
                        let which = DERIVATIVES[kind];
                        let expected = jac[row][kind];
                        return Err(invalid(format!(
                            "{which} row {row} col {col}: stamped {expected:e}, refined FD {fd:e} at bias {bias:?}"
                        )));
                    }
                }
            }
            trial[col] = bias[col];
        }
        Ok(())
    }
}

enum Refinement {
    Matched,
    Unresolved,
    Mismatch { kind: usize, row: usize, fd: f64 },
}

// At a corner (including BSIM3 at Vbs=0), either branch can own equality.
// Require the same stencil to match twice, across the entire column including
// the ground return. A single secant can match by accident on a curved law.
fn refine_column(
    x: f64,
    mut h: f64,
    mismatch_limit: Option<f64>,
    center: &[Vec<f64>],
    jac: &[[f64; 2]],
    mut sample: impl FnMut(f64) -> Result<[Vec<f64>; 2]>,
) -> Result<Refinement> {
    // Measure each secant over its actual span, but do not increase the
    // roundoff allowance as the step shrinks, even on a flat branch.
    let original_span = (x + h) - (x - h);
    // Only a confirmation starts with a matching centered difference.
    let mut previous = [mismatch_limit.is_none(), false, false];
    let min_step = mismatch_limit.unwrap_or(0.);
    let mut failure = Refinement::Unresolved;
    // A small kink on a large standing charge can leave h/8 resolved
    // but h/64 below the roundoff limit. Halve in that case so two
    // one-sided checks can fit above the same limit. Otherwise keep
    // the eightfold reduction to reach 4.8e-13 from 1e-6 for 1 nm gaps.
    let reduction = if h / 64. <= min_step { 2. } else { 8. };
    for _ in 0..7 {
        h /= reduction;
        let (hi, lo) = (x + h, x - h);
        if hi - x <= min_step || x - lo <= min_step {
            break;
        }
        let has_mismatch = matches!(failure, Refinement::Mismatch { .. });
        let Some((upper, lower)) = refinement_pair(&mut sample, hi, lo, has_mismatch)? else {
            break;
        };
        if upper[..center.len()]
            .iter()
            .chain(&lower[..center.len()])
            .flatten()
            .any(|v| !v.is_finite())
        {
            previous = [false; 3];
            continue;
        }
        let stencils = [
            (&upper[..], &lower[..], hi - lo),
            (&upper[..], center, hi - x),
            (center, &lower[..], x - lo),
        ];
        for (index, (last, (a, b, span))) in previous.iter_mut().zip(stencils).enumerate() {
            let matches = (0..center.len()).all(|kind| {
                jac.iter().enumerate().all(|(row, expected)| {
                    let (u, v) = (a[kind][row], b[kind][row]);
                    let fd = (u - v) / span;
                    let matches = derivative_matches(
                        fd,
                        expected[kind],
                        FLOORS[kind],
                        u.abs().max(v.abs()),
                        original_span,
                    );
                    if index == 0 && !matches {
                        failure = Refinement::Mismatch { kind, row, fd };
                    }
                    matches
                })
            });
            if matches && *last {
                return Ok(Refinement::Matched);
            }
            *last = matches;
        }
    }
    Ok(failure)
}

#[test]
fn hisimhv_six_pin_currents_and_private_substrate() -> Result<()> {
    let dir = crate::mock::build_dir();
    crate::mock::compile(
        &dir,
        "mock_family.c",
        "mos4",
        &["-DFAMILY=3", "-DHV6"],
        true,
    );
    let lib = super::setup_tests::load_mos4(&dir);
    let roles = lib.mos_roles("hisimhv_va")?;
    assert_eq!(roles.dgsb, [0, 1, 2, 3]);
    assert_eq!(roles.substrate, Some(4));
    assert_eq!(roles.thermal, Some(5));
    assert!(lib.mos_terminal_order("hisimhv_va").is_err());
    let pins = [0, 1, GROUND, GROUND, 2, 3];
    for count in [4, 6] {
        let mut card = lib.instance("hisimhv_va")?;
        if count == 6 {
            card.set_param_numeric(crate::ParamScope::Model, "shmod", 1.)?;
        }
        let mut arena = card.setup(300.15, &pins[..count], 4)?;
        let mut bias = vec![0.; arena.active_nodes()];
        bias[..2].copy_from_slice(&[0.6, 0.7]);
        let [id, ig, is] = arena.dc_opvars(&bias, ["id", "ig", "is"])?;
        assert!(id.unwrap() > 0.);
        assert_eq!(ig, Some(0.));
        assert_eq!(id.unwrap(), -is.unwrap());
    }
    Ok(())
}

#[test]
fn mvsg_names_singular_trap_rows() -> Result<()> {
    let dir = crate::mock::build_dir();
    crate::mock::compile(
        &dir,
        "mock_family.c",
        "mos4",
        &["-DFAMILY=2", "-DTRAP_TEST"],
        true,
    );
    let lib = super::setup_tests::load_mos4(&dir);
    for (selector, node) in [(1, "dtrapin2"), (2, "tr")] {
        let mut card = lib.instance("mvsg_cmc")?;
        card.set_param_numeric(crate::ParamScope::Model, "trapselect", f64::from(selector))?;
        let Err(crate::OsdiError::QualificationFailed { model, reason }) =
            card.setup(233.15, &[0, 1, GROUND, 2], 3)
        else {
            panic!("expected named MVSG qualification failure");
        };
        assert_eq!(model, "mvsg_cmc");
        assert!(
            reason.contains(&format!("trapselect={selector}"))
                && reason.contains(&format!("({node})")),
            "{reason}"
        );
    }
    Ok(())
}

#[test]
fn cmg_thermal_currents_and_charge() -> Result<()> {
    let dir = crate::mock::build_dir();
    crate::mock::compile(&dir, "mock_family.c", "mos4", &[], true);
    let lib = super::setup_tests::load_mos4(&dir);
    for sh in [0., 1.] {
        for nqs in [0., 1.] {
            let mut card = lib.instance("bsimcmg_va")?;
            card.set_param_numeric(crate::ParamScope::Model, "shmod", sh)?;
            card.set_param_numeric(crate::ParamScope::Model, "nqsmod", nqs)?;
            let mut arena = card.setup(300.15, &[0, 1, GROUND, GROUND], 2)?;
            let mut bias = vec![0.; arena.active_nodes()];
            bias[0] = 0.6;
            bias[1] = 0.7;
            let [id, ig, is, ib] = arena.dc_opvars(&bias, ["id", "ig", "is", "ib"])?;
            assert_eq!(ig, Some(0.));
            assert_eq!(ib, Some(0.));
            assert!(id.unwrap() > 0.);
            assert_eq!(id.unwrap(), -is.unwrap());
            let stamp = arena.eval(&bias, 0., ANALYSIS_TRAN)?;
            assert_eq!(stamp.q[1], 0.7 * (1e-14 * (1. + nqs)));
            arena.check_total_charge(&mut Vec::new(), 0.)?;
            assert_eq!(arena.active_nodes(), if sh == 0. { 2 } else { 3 });
        }
    }
    Ok(())
}

#[test]
fn mos_qualification_biases_keep_drain_and_source_distinct() -> Result<()> {
    let dir = crate::mock::build_dir();
    crate::mock::compile(&dir, "mock_mos4.c", "mos4", &[], true);
    let lib = super::setup_tests::load_mos4(&dir);
    for pins in [
        [0, 1, 2, 0],
        [GROUND, 0, 1, 2],
        [GROUND, 0, 1, 1],
        [0, 1, 2, 2],
        [0, 1, GROUND, 0],
        [0, 1, GROUND, 2],
        [0, 1, GROUND, GROUND],
    ] {
        let mut card = lib.instance("mos4")?;
        // Keep DI separate so its assignment cannot mask a bulk write to D.
        card.set_real_param(crate::ParamScope::Instance, "rd", 1.)?;
        let mut arena = card.setup(300.15, &pins, 3)?;
        let biases = arena.qualification_biases(100.);
        let slots = &arena.scatter().node_mapping;
        assert_eq!(biases.len(), if pins[0] == pins[3] { 8 } else { 6 });
        for bias in biases {
            let voltage = |node: usize| bias.get(slots[node] as usize).copied().unwrap_or(0.);
            for drain in [0, 4] {
                assert_ne!(voltage(drain), voltage(2), "pins {pins:?}, bias {bias:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn tied_drain_bulk_probes_both_channel_directions_for_each_gate_polarity() -> Result<()> {
    let dir = crate::mock::build_dir();
    crate::mock::compile(&dir, "mock_mos4.c", "mos4", &[], true);
    let lib = super::setup_tests::load_mos4(&dir);
    for rd in [0., 1.] {
        for source in [2, GROUND] {
            let mut card = lib.instance("mos4")?;
            card.set_real_param(crate::ParamScope::Instance, "rd", rd)?;
            let mut arena = card.setup(300.15, &[0, 1, source, 0], 3)?;
            let biases = arena.qualification_biases(100.);
            let slots = &arena.scatter().node_mapping;
            for polarity in [-1., 1.] {
                for direction in [-1., 1.] {
                    assert!(biases.iter().any(|bias| {
                        let v = |i: usize| bias.get(slots[i] as usize).copied().unwrap_or(0.);
                        v(1) == polarity
                            && [0, 4]
                                .iter()
                                .all(|&i| direction * polarity * (v(i) - v(2)) > 0.)
                    }));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn bsim3_charge_kink_requires_a_consistent_column() {
    let check = |column: [f64; 3], limit| {
        let result = refine_column(
            0.,
            1e-6,
            Some(limit),
            &[vec![0.; 3], vec![0.; 3]],
            &column.map(|q| [0., q * 1e-15]),
            |x| {
                assert!(x.abs() > limit);
                let q = x * if x > 0. { 1e-15 } else { 2e-15 };
                Ok([vec![0.; 3], vec![q, 2. * q, -3. * q]])
            },
        )
        .unwrap();
        matches!(result, Refinement::Matched)
    };
    for limit in [0., 2e-8] {
        assert!(check([1., 2., -3.], limit));
        assert!(check([2., 4., -6.], limit));
        assert!(!check([1., 4., -3.], limit));
        assert!(!check([3., 6., -9.], limit));
    }
    // At most one halving fits. A single matching side cannot qualify.
    assert!(!check([1., 2., -3.], 3e-7));
}

#[cfg(test)]
fn check_refinement(x: f64, stamp: [f64; 2], law: impl Fn(f64) -> [f64; 2]) -> bool {
    let sample = |v| law(v).map(|y| vec![y, -y]);
    let result = refine_column(
        x,
        1e-6 * (1. + x.abs()),
        Some(0.),
        &sample(x),
        &[stamp, stamp.map(|v| -v)],
        |v| Ok(sample(v)),
    )
    .unwrap();
    matches!(result, Refinement::Matched)
}

#[test]
fn small_unit_columns_reject_wrong_tangents() -> Result<()> {
    let dir = crate::mock::build_dir();
    crate::mock::compile(&dir, "mock_actuator.c", "mos4", &[], true);
    let lib = super::setup_tests::load_mos4(&dir);
    for (gap, fault, derivative) in [
        (2e-6, 1, "dF/dV row 1 col 1"),
        (30e-6, 2, "dQ/dV row 0 col 1"),
        // At +/-1 uWb the secant is 1e3, but the tangent is 1e5.
        (2e-6, 3, "dF/dV row 2 col 2"),
        // At 30 um the coarse charge secant misses the tangent by 0.11%.
        (30e-6, 4, "dQ/dV row 0 col 1"),
        // The coarse displacement probe lands exactly on the pole.
        (1e-6, 2, "dQ/dV row 0 col 1"),
    ] {
        let mut card = lib.instance("actuator")?;
        card.set_real_param(crate::ParamScope::Model, "g0", gap)?;
        card.set_int_param(crate::ParamScope::Model, "fault", fault)?;
        let err = card.setup(300.15, &[0, GROUND], 1).err();
        assert!(
            matches!(&err, Some(crate::OsdiError::QualificationFailed { reason, .. })
                if reason.contains(derivative)),
            "gap {gap:e}, fault {fault}: {err:?}"
        );
    }
    Ok(())
}

#[test]
fn small_displacement_and_flux_require_the_local_tangent() {
    for gap in [1e-6, 2e-6, 30e-6] {
        let charge = |x| [0., 8.854e-19 * 0.025 / (gap - x)];
        let cap = charge(0.)[1] / gap;
        assert!(check_refinement(0., [0., cap], charge));
        assert!(!check_refinement(0., [0., 1.01 * cap], charge));
    }
    let gap = 1e-9;
    let force = |x: f64| {
        [
            x - 0.5 * 8.854e-19 / (gap - x).powi(2),
            8.854e-19 / (gap - x),
        ]
    };
    let dq = 8.854e-19 / (gap * gap);
    assert!(check_refinement(0., [1. - dq / gap, dq], force));
    let flux = |x: f64| [1e-3 * (x / 1e-9).sinh(), -x];
    assert!(flux(1e-6)[0].is_infinite());
    assert!(check_refinement(0., [1e6, -1.], flux));
    assert!(!check_refinement(0., [1.01e6, -1.], flux));
    assert!(!check_refinement(0., [1., 0.], |x| {
        [if x < 0. { f64::NAN } else { x }, 0.]
    }));
}

#[test]
fn current_and_charge_must_agree_on_the_side_of_a_corner() {
    let diode = |x: f64| {
        [
            (x - 0.05) / 100. + 1e-3 * x.max(0.),
            x * if x > 0. { 1e-12 } else { 2e-12 },
        ]
    };
    assert!(check_refinement(0., [0.010, 2e-12], diode));
    assert!(check_refinement(0., [0.011, 1e-12], diode));
    assert!(!check_refinement(0., [0.010, 1e-12], diode));
    assert!(!check_refinement(0., [0.012, 2e-12], diode));
    // The small nonzero stamp must never fit the flat side by shrinking h.
    assert!(!check_refinement(0., [1e-6, 0.], |x| [1. + x.max(0.), 0.]));
    let edge = |x| [x * if x > 0. { 2.5e8 } else { 5e8 }, 0.];
    assert!(check_refinement(0., [5e8, 0.], edge));
    let wrap = |x: f64| [x.rem_euclid(1.) - 0.025, 0.];
    assert!(check_refinement(0., [1., 0.], wrap));
    assert!(!check_refinement(0., [0., 0.], wrap));
    assert!(check_refinement(0.75, [0., 0.], |x| {
        [if x > 0.75 { -1e9 } else { 0. }, 0.]
    }));
}

fn balance(values: impl Iterator<Item = f64>, what: &str) -> Result<()> {
    let mut sum = 0.;
    let mut norm = 0.;
    for value in values {
        sum += value;
        norm += value.abs();
    }
    if !norm.is_finite() || sum.abs() > 1e-18 + 1e-9 * norm {
        Err(invalid(format!("nonconserving {what}, sum {sum:e}")))
    } else {
        Ok(())
    }
}
