//! Adaptive fidelity for an ideal charge-redistribution SAR with a clocked comparator.

use crate::{
    error, fnv1a, CircuitBuilder, Node, Result, Source, DEFAULT_NORTON_G_PUB, FNV_OFFSET, GROUND,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SarZoomConfig {
    pub zoom_window_v: f64,
    /// Additional differential magnitude required to leave SPICE.
    pub hysteresis_v: f64,
    /// Count of low bits always resolved by SPICE. Use n_bits for full SPICE.
    pub always_zoom_lsb_bits: u8,
    pub n_bits: u8,
    pub vref_v: f64,
    /// Comparator reset/settling time before each zoomed decision, in seconds.
    pub pre_roll_s: f64,
}

impl Default for SarZoomConfig {
    fn default() -> Self {
        Self {
            // About seven 10-bit LSBs at 1.2 V.
            zoom_window_v: 0.008,
            hysteresis_v: 0.002,
            always_zoom_lsb_bits: 3,
            n_bits: 10,
            vref_v: 1.2,
            pre_roll_s: 200e-12,
        }
    }
}

impl SarZoomConfig {
    pub fn validate(&self) -> Result<()> {
        if !(1..=16).contains(&self.n_bits) {
            return Err(error("SAR resolution must be between 1 and 16 bits"));
        }
        if !self.vref_v.is_finite() || self.vref_v <= 0. {
            return Err(error("SAR reference must be finite and positive"));
        }
        if [self.zoom_window_v, self.hysteresis_v, self.pre_roll_s]
            .iter()
            .any(|v| !v.is_finite() || *v < 0.)
            || !(self.zoom_window_v + self.hysteresis_v).is_finite()
        {
            return Err(error("invalid SAR zoom thresholds or pre-roll"));
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ZoomMode {
    FastRnm,
    SpiceZoom,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ZoomDecision {
    pub mode: ZoomMode,
    pub bit_index: u8,
    /// True if the comparator retained the trial bit.
    pub bit: bool,
    pub v_diff: f64,
    pub zoomed_spice: bool,
}

/// Matched Norton drives for a differential comparator biased at Vref/2.
/// Each pin receives current j - g*V. Hold both drives throughout pre-roll
/// (clock low) and evaluation. The open-circuit differential equals Vin - Vdac.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SarZoomBoundary {
    pub g_s: f64,
    pub j_pos_a: f64,
    pub j_neg_a: f64,
    pub pre_roll_s: f64,
}

impl SarZoomBoundary {
    pub(crate) fn from_differential(config: SarZoomConfig, v_diff: f64) -> Self {
        let common = 0.5 * config.vref_v;
        let half = 0.5 * v_diff;
        Self {
            g_s: DEFAULT_NORTON_G_PUB,
            j_pos_a: DEFAULT_NORTON_G_PUB * (common + half),
            j_neg_a: DEFAULT_NORTON_G_PUB * (common - half),
            pre_roll_s: config.pre_roll_s,
        }
    }

    /// Connect both held drives before initializing a fresh comparator transient.
    pub fn stamp(&self, circuit: &mut CircuitBuilder, pos: Node, neg: Node) {
        for (pin, j) in [(pos, self.j_pos_a), (neg, self.j_neg_a)] {
            circuit.resistor(pin, GROUND, self.g_s.recip());
            circuit.current(GROUND, pin, Source::Dc(j));
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SarZoomStats {
    pub total_decisions: u64,
    pub fast_rnm_decisions: u64,
    pub spice_zoom_decisions: u64,
    pub mode_switches: u64,
}

/// Complete state of one conversion, including the sampled input and hysteresis history.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SarZoomSnapshot {
    config: SarZoomConfig,
    v_in: f64,
    mode: ZoomMode,
    bits_left: u8,
    code: u16,
    stats: SarZoomStats,
    trace_hash: u64,
}

pub struct SarZoomController {
    state: SarZoomSnapshot,
}

impl SarZoomController {
    pub fn new(config: SarZoomConfig, v_in: f64) -> Result<Self> {
        config.validate()?;
        if !v_in.is_finite() {
            return Err(error("SAR sample must be finite"));
        }
        Ok(Self {
            state: SarZoomSnapshot {
                config,
                v_in,
                mode: ZoomMode::FastRnm,
                bits_left: config.n_bits,
                code: 0,
                stats: SarZoomStats::default(),
                trace_hash: FNV_OFFSET,
            },
        })
    }

    pub fn from_snapshot(state: SarZoomSnapshot) -> Self {
        Self { state }
    }

    pub fn snapshot(&self) -> SarZoomSnapshot {
        self.state
    }

    pub fn restore(&mut self, snapshot: SarZoomSnapshot) {
        self.state = snapshot;
    }

    pub(crate) fn pending_trial(&self) -> Result<Option<(u8, u16, f64)>> {
        let state = &self.state;
        let Some(bit_index) = state.bits_left.checked_sub(1) else {
            return Ok(None);
        };
        let config = state.config;
        let trial = state.code | (1u16 << bit_index);
        // Charge conservation with binary-weighted unit caps plus one dummy unit.
        let v_dac = config.vref_v * (f64::from(trial) / f64::from(1u32 << config.n_bits));
        let v_diff = state.v_in - v_dac;
        if !v_diff.is_finite() {
            return Err(error("SAR differential exceeds voltage range"));
        }
        Ok(Some((bit_index, trial, v_diff)))
    }

    /// Resolve one trial, MSB first. A zoom oracle starts from reset on each
    /// call and returns true for positive differential. For exact replay use
    /// a deterministic oracle or checkpoint its external state separately.
    /// A failed oracle leaves the trial pending.
    pub fn step(
        &mut self,
        mut oracle: impl FnMut(SarZoomBoundary) -> Result<bool>,
    ) -> Result<Option<ZoomDecision>> {
        let Some((bit_index, trial, v_diff)) = self.pending_trial()? else {
            return Ok(None);
        };
        let state = &mut self.state;
        let config = state.config;
        let window = match state.mode {
            ZoomMode::FastRnm => config.zoom_window_v,
            ZoomMode::SpiceZoom => config.zoom_window_v + config.hysteresis_v,
        };
        let zoomed_spice = bit_index < config.always_zoom_lsb_bits || v_diff.abs() <= window;
        let (mode, bit) = if zoomed_spice {
            let decision = oracle(SarZoomBoundary::from_differential(config, v_diff))?;
            (ZoomMode::SpiceZoom, decision)
        } else {
            (ZoomMode::FastRnm, v_diff >= 0.)
        };
        if bit {
            state.code = trial;
        }
        state.bits_left = bit_index;
        state.stats.total_decisions += 1;
        state.stats.mode_switches += u64::from(state.mode != mode);
        state.mode = mode;
        match mode {
            ZoomMode::SpiceZoom => state.stats.spice_zoom_decisions += 1,
            ZoomMode::FastRnm => state.stats.fast_rnm_decisions += 1,
        }
        state.trace_hash = fnv1a(state.trace_hash, &v_diff.to_le_bytes());
        state.trace_hash = fnv1a(
            state.trace_hash,
            &[bit_index, zoomed_spice.into(), bit.into()],
        );
        Ok(Some(ZoomDecision {
            mode,
            bit_index,
            bit,
            v_diff,
            zoomed_spice,
        }))
    }

    /// Run to completion from the current trial, returning the code, cumulative
    /// decision counts and an ordered hash of differential voltages, modes and bits.
    pub fn convert(
        &mut self,
        mut oracle: impl FnMut(SarZoomBoundary) -> Result<bool>,
    ) -> Result<(u16, SarZoomStats, u64)> {
        while self.step(&mut oracle)?.is_some() {}
        Ok((self.state.code, self.state.stats, self.state.trace_hash))
    }
}
