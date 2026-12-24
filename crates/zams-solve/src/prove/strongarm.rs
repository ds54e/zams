//! Clocked StrongARM comparator driven by the Rust SAR controller.
use super::{run_experiment, Outcome, ProveConfig, ProveReport};
use crate::sar_zoom::{SarZoomBoundary, SarZoomConfig, SarZoomController};
use crate::vams::TransitionId;
use crate::{error, Node, Result, Simulator, GROUND};

impl ProveConfig {
    /// Build an unshifted StrongARM proposal after replaying a zero-offset
    /// failure. Both voltages must be from the same strobe and signed toward
    /// the expected bit. Two unresolved voltages can still disagree in polarity.
    pub fn for_nominal_failure(
        seed: u64,
        population: usize,
        sar: SarZoomConfig,
        resolution_v: f64,
        solver_signed_v: f64,
        oracle_signed_v: f64,
    ) -> Result<Self> {
        sar.validate()?;
        if !resolution_v.is_finite()
            || resolution_v < 0.
            || ![solver_signed_v, oracle_signed_v]
                .iter()
                .all(|v| v.is_finite() && *v <= resolution_v)
        {
            return Err(error("nominal failure did not reproduce at the strobe"));
        }
        if solver_signed_v.partial_cmp(&0.) != oracle_signed_v.partial_cmp(&0.) {
            return Err(error("nominal failure polarity mismatch"));
        }
        // The witness ends at the first failure. Noisy paths may pass that
        // strobe, so keep both apertures of every bit for every proposal.
        let bits = usize::from(sar.n_bits);
        Ok(Self {
            seed,
            population,
            shifts: vec![vec![0.; 2 * bits]; bits],
        })
    }
}

/// The supplied circuit starts in reset. Its clock repeats every `period_s`
/// for the full conversion (extend the deck transient horizon accordingly).
/// `split_s` and `strobe_s` are offsets from the beginning of each cycle.
/// Each bit receives two independent, input-referred Gaussian offsets held
/// until the next drive update, in addition to any enabled SpiceTrap white noise.
pub struct StrongArmSar {
    /// Positive and negative transition voltage sources. Drive the comparator
    /// pins through 1 / DEFAULT_NORTON_G_PUB ohms for the SAR boundary impedance.
    pub inputs: [TransitionId; 2],
    pub outputs: [Node; 2],
    pub period_s: f64,
    pub split_s: f64,
    pub strobe_s: f64,
    pub input_sigma_v: [f64; 2],
    /// Minimum signed output differential needed for a resolved bit.
    pub resolution_v: f64,
    /// At the split time, reserve half the next population for paths whose
    /// differential toward the expected bit is at or below this value.
    pub split_margin_v: f64,
}

impl StrongArmSar {
    /// Estimate P(unresolved strobe or conversion code != expected).
    /// Bit decisions always use simulated outputs. Provide two proposal
    /// coordinates per bit in chronological order (early and late aperture).
    pub fn prove(
        &self,
        sim: &Simulator,
        mut sar_config: SarZoomConfig,
        input_v: f64,
        expected: u16,
        config: &ProveConfig,
    ) -> Result<ProveReport> {
        sar_config.validate()?;
        let stages = 2 * usize::from(sar_config.n_bits);
        if !(0. < self.split_s
            && self.split_s < self.strobe_s
            && self.strobe_s < self.period_s
            && self.period_s.is_finite()
            && self.split_margin_v.is_finite())
            || !self
                .input_sigma_v
                .iter()
                .chain([&self.resolution_v])
                .all(|v| v.is_finite() && *v >= 0.)
            || u32::from(expected) >= (1 << sar_config.n_bits)
            || config.shifts.iter().any(|s| s.len() != stages)
            || self.inputs[0] == self.inputs[1]
            || self.outputs[0] == self.outputs[1]
            || self
                .outputs
                .iter()
                .any(|n| *n == GROUND || n.0 >= sim.x.len())
        {
            return Err(error(
                "invalid StrongARM ports, timing, code or prove configuration",
            ));
        }
        sar_config.always_zoom_lsb_bits = sar_config.n_bits;
        let sar = SarZoomController::new(sar_config, input_v)?;
        let start = sim.time;
        let deterministic = self.input_sigma_v == [0., 0.]
            && (sim.config.white_noise_seed.is_none() || sim.config.noise_scale == 0.);
        run_experiment(sim, &sar, config, deterministic, &|sim, sar, stage, z| {
            let (bit, _, differential) = sar
                .pending_trial()?
                .ok_or_else(|| error("completed SAR at prove stage"))?;
            let phase = stage % 2;
            let cycle = start + (stage / 2) as f64 * self.period_s;
            if phase == 0 && stage != 0 {
                sim.advance(cycle)?;
            }
            let boundary = SarZoomBoundary::from_differential(
                sar_config,
                differential + self.input_sigma_v[phase] * z,
            );
            let pos = boundary.j_pos_a / boundary.g_s;
            let neg = boundary.j_neg_a / boundary.g_s;
            if !(pos.is_finite() && neg.is_finite()) {
                return Err(error("non-finite StrongARM input drive"));
            }
            crate::integrate::apply_assignments(
                &mut sim.circuit,
                &[(self.inputs[0], pos), (self.inputs[1], neg)].map(|(id, target)| {
                    crate::vams::Assignment::Drive {
                        id,
                        target: crate::vams::Target::Constant(target),
                        source: None,
                    }
                }),
                &sim.x,
                sim.time,
                sim.config.min_step,
                false,
            )?;
            sim.advance(cycle + [self.split_s, self.strobe_s][phase])
                .map_err(|e| error(format!("StrongARM bit {bit} phase {phase} transient: {e}")))?;
            let out = sim.voltage(self.outputs[0]) - sim.voltage(self.outputs[1]);
            if !out.is_finite() {
                return Err(error("non-finite StrongARM differential"));
            }
            let expected_high = expected & (1 << bit) != 0;
            let signed = if expected_high { out } else { -out };
            if phase == 0 {
                return Ok(Outcome::Continue {
                    promising: signed <= self.split_margin_v,
                });
            }
            let decision = sar
                .step(|_| Ok(out > 0.))?
                .ok_or_else(|| error("missing SAR strobe"))?;
            // SAR never revises a retained/rejected higher bit.
            Ok(
                if out.abs() <= self.resolution_v || decision.bit != expected_high {
                    Outcome::Failed
                } else if bit == 0 {
                    Outcome::Safe
                } else {
                    Outcome::Continue { promising: false }
                },
            )
        })
    }
}
