//! Numerical qualification of the unlimited device equations before simulation.
use crate::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN, GROUND};
use crate::library::invalid;
use crate::{OsdiArena, OsdiStateSnapshot, Result, SlotClass};
use std::collections::BTreeMap;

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

fn derivative_matches(fd: f64, expected: f64, floor: f64, scale: f64, roundoff_span: f64) -> bool {
    let roundoff = 16. * f64::EPSILON * scale / roundoff_span;
    let tol = floor + 1e-3 * fd.abs().max(expected.abs()) + roundoff;
    fd.is_finite() && expected.is_finite() && (fd - expected).abs() <= tol
}

impl OsdiArena {
    /// Check static current and transient current/charge derivatives, including
    /// both polarities of MOS gate drive. Each finite-difference sample starts
    /// from the same snapshot, restored again on success and failure.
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
            for bias in self.qualification_biases(hv_rating) {
                self.restore(&start)?;
                let transfer = self.psp_noise_transfer(&bias)?;
                for analysis in [ANALYSIS_DC | ANALYSIS_STATIC, ANALYSIS_TRAN] {
                    self.restore(&start)?;
                    self.check_jacobians(
                        &bias,
                        &start,
                        analysis,
                        transfer.as_ref(),
                        &mut charge_rows,
                    )?;
                }
                if self.scatter().terminal_columns.len() == n && self.noise_bias_supported(&bias) {
                    self.restore(&start)?;
                    self.check_noise(&bias)?;
                }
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
    // A tied/grounded row can also contain heat or an algebraic constraint.
    // In that case recover just its electrical contributions from the ABI's
    // declared reactive residual slots. Ordinary rows use the loaded residual.
    pub(super) fn check_total_charge(&self, rows: &mut Vec<ChargeRow>) -> Result<()> {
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
            let offset = m.charge_offsets[i];
            if rows[row].other && m.electrical[i] && offset != u32::MAX {
                // SAFETY: Model::read checked the extent and alignment of this electrical charge
                // field in the evaluated instance.
                rows[row].charge += unsafe { self.storage.ptr::<f64>(offset as usize).read() };
            }
        }
        balance(
            rows.iter().filter_map(|r| r.electrical.then_some(r.charge)),
            "charge",
        )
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
        let map = self.scatter();
        let len = self.active_nodes() + 1; // ABI mapping includes ground.
        let (inst, model) = self.data();
        for &node in &m.noise_nodes {
            let col = map.node_mapping[node] as usize;
            if map.slot_class.get(col) != Some(&SlotClass::SmallSignal) {
                continue;
            }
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
        if !matches!(m.name.as_str(), "PSP103VA" | "PSP103TVA" | "PSPNQS103VA") {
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
                .position(|n| n == name)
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
        let out = self.eval_dae_with_gmin(bias, 0., analysis, self.gmin, true)?;
        let mut columns = vec![Vec::new(); n];
        for ((&(r, c), &g), &cap) in out.scatter.jacobian.iter().zip(out.jr).zip(out.jq) {
            if !g.is_finite() || !cap.is_finite() {
                return Err(self.nonfinite_stamp(format!("nonfinite Jacobian slot ({r}, {c})")));
            }
            if c != GROUND {
                columns[c as usize].push((row_of(r), [g, cap]));
            }
        }
        let (conserved, max) = crate::purity::conservation(out.scatter, out.jq, 1e-9);
        if !conserved {
            return Err(invalid(format!(
                "nonconserving charge Jacobian column, max sum {max:e}"
            )));
        }
        let mvsg = self.model().name == "mvsg_cmc";
        if mvsg && analysis & ANALYSIS_STATIC != 0 {
            self.check_mvsg_traps(&columns)?;
        }
        let dynamic = analysis & ANALYSIS_STATIC == 0;
        let noise_rhs = self.noise_rhs_columns(dynamic);
        let nominal = [false, true].map(|reactive| self.residual_with_ground(reactive).to_vec());
        if nominal.iter().flatten().any(|v| !v.is_finite()) {
            return Err(self.nonfinite_stamp("nonfinite residual at qualification bias"));
        }
        self.check_total_charge(charge_rows)?;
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
                    if !derivative_matches(fd, expected, floor, scale, step) {
                        let which = ["dF/dV", "dQ/dV"][kind];
                        let error = || {
                            invalid(format!(
                                "{which} row {row} col {col}: stamped {expected:e}, FD {fd:e}, samples {plus:e} and {minus:e} at bias {bias:?}"
                            ))
                        };
                        if !residual_fd || !expected.is_finite() {
                            return Err(error());
                        }
                        mismatch.get_or_insert_with(error);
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
                        if kind == 0 && fd.is_finite() && (step < limit || nqs_row) {
                            cancelled.push((row, expected));
                        } else {
                            min_step = Some(min_step.unwrap_or(0.).max(limit));
                        }
                    }
                }
            }
            if let Some(error) = mismatch {
                if let Some(min_step) = min_step
                    && !refined_column_matches(
                        bias[col],
                        h,
                        min_step,
                        &nominal[..kinds],
                        &jac,
                        |x| {
                            sample(self, x)?;
                            Ok([false, true]
                                .map(|reactive| self.residual_with_ground(reactive).to_vec()))
                        },
                    )?
                {
                    return Err(error);
                }
                if !cancelled.is_empty() {
                    // A small current change on top of a large junction
                    // current can require a wider span to resolve.
                    let (hi, lo) = (bias[col] + 16. * h, bias[col] - 16. * h);
                    sample(self, hi)?;
                    let upper = self.residual_with_ground(false).to_vec();
                    sample(self, lo)?;
                    let lower = self.residual_with_ground(false);
                    for (row, expected) in cancelled {
                        let (u, v) = (upper[row], lower[row]);
                        if !derivative_matches(
                            (u - v) / (hi - lo),
                            expected,
                            FLOORS[0],
                            u.abs().max(v.abs()),
                            hi - lo,
                        ) {
                            return Err(error);
                        }
                    }
                }
            }
            trial[col] = bias[col];
        }
        Ok(())
    }
}

// A displacement or flux can vary on a much smaller scale than a voltage.
// At a corner (including BSIM3 at Vbs=0), either branch can own equality.
// Require the same stencil to match twice, across the entire column including
// the ground return. A single secant can match by accident on a curved law.
fn refined_column_matches(
    x: f64,
    mut h: f64,
    min_step: f64,
    center: &[Vec<f64>],
    jac: &[[f64; 2]],
    mut sample: impl FnMut(f64) -> Result<[Vec<f64>; 2]>,
) -> Result<bool> {
    // Measure each secant over its actual span, but do not increase the
    // roundoff allowance as the step shrinks, even on a flat branch.
    let original_span = (x + h) - (x - h);
    let mut previous = [false; 3];
    for _ in 0..6 {
        h /= 8.;
        let (hi, lo) = (x + h, x - h);
        if hi - x <= min_step || x - lo <= min_step {
            break;
        }
        let upper = sample(hi)?;
        let lower = sample(lo)?;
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
        for (last, (a, b, span)) in previous.iter_mut().zip(stencils) {
            let matches = (0..center.len()).all(|kind| {
                jac.iter().enumerate().all(|(row, expected)| {
                    let (u, v) = (a[kind][row], b[kind][row]);
                    derivative_matches(
                        (u - v) / span,
                        expected[kind],
                        FLOORS[kind],
                        u.abs().max(v.abs()),
                        original_span,
                    )
                })
            });
            if matches && *last {
                return Ok(true);
            }
            *last = matches;
        }
    }
    Ok(false)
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
            arena.check_total_charge(&mut Vec::new())?;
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
    let check = |column: [f64; 3]| {
        refined_column_matches(
            0.,
            1e-6,
            0.,
            &[vec![0.; 3], vec![0.; 3]],
            &column.map(|q| [0., q * 1e-15]),
            |x| {
                let q = x * if x > 0. { 1e-15 } else { 2e-15 };
                Ok([vec![0.; 3], vec![q, 2. * q, -3. * q]])
            },
        )
        .unwrap()
    };
    assert!(check([1., 2., -3.]));
    assert!(check([2., 4., -6.]));
    assert!(!check([1., 4., -3.]));
    assert!(!check([3., 6., -9.]));
}

#[cfg(test)]
fn check_refinement(x: f64, stamp: [f64; 2], law: impl Fn(f64) -> [f64; 2]) -> bool {
    let sample = |v| law(v).map(|y| vec![y, -y]);
    refined_column_matches(
        x,
        1e-6 * (1. + x.abs()),
        0.,
        &sample(x),
        &[stamp, stamp.map(|v| -v)],
        |v| Ok(sample(v)),
    )
    .unwrap()
}

#[test]
fn small_displacement_and_flux_require_the_local_tangent() {
    for gap in [1e-6, 2e-6, 30e-6] {
        let charge = |x| [0., 8.854e-19 * 0.025 / (gap - x)];
        let cap = charge(0.)[1] / gap;
        assert!(check_refinement(0., [0., cap], charge));
        assert!(!check_refinement(0., [0., 1.01 * cap], charge));
    }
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
