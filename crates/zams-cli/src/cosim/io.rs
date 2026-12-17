//! Convert one participant's digital intent to its two physical conductances.
use crate::Result;
use zams_api::{BoundaryChange, SvTick};
use zams_solve::Logic;

#[derive(Clone, Copy, Default)]
pub(super) enum DriveMode {
    #[default]
    PushPull,
    OpenDrain,
}

#[derive(Clone, Copy, Default)]
pub(super) enum XEnable {
    #[default]
    Uncertain,
    Drive,
    Release,
    Fatal,
}

#[derive(Clone, Copy, Default)]
pub(super) struct IoModel {
    /// The DUT exposes one wire. Its Z state supplies the enable.
    pub raw: bool,
    pub mode: DriveMode,
    pub active_low: bool,
    pub x_enable: XEnable,
}

impl IoModel {
    /// The scalar logic and strength consumed by ConnectModuleBridge.
    fn intent(self, out: Logic, oe: Logic) -> Result<(Logic, i8)> {
        use Logic::*;
        let strength = match oe {
            Low | High if (oe == Low) == self.active_low => 6,
            Low | High => 0,
            X | Z => match self.x_enable {
                XEnable::Uncertain => 3,
                XEnable::Drive => 6,
                XEnable::Release => 0,
                XEnable::Fatal => return Err("unknown output enable".into()),
            },
        };
        Ok(match (self.mode, out) {
            _ if strength == 0 => (Z, 0),
            (DriveMode::OpenDrain, High) => (Z, 0),
            (DriveMode::OpenDrain, Low) => (Low, strength),
            (DriveMode::OpenDrain, X | Z) => (Low, 3),
            (DriveMode::PushPull, X | Z) => (X, strength),
            (DriveMode::PushPull, value) => (value, strength),
        })
    }
}

pub(super) struct Participant {
    model: IoModel,
    pub out: usize,
    pub pad: usize,
    pub receiver: PadWatch,
    intent: (Logic, i8),
}

impl Participant {
    pub fn new(model: IoModel, out: usize, pad: usize, sense: usize) -> Self {
        Self {
            model,
            out,
            pad,
            receiver: PadWatch::new(sense),
            intent: (Logic::Z, 0),
        }
    }

    pub fn change(&mut self, drives: &[Option<Logic>]) -> Result<Option<BoundaryChange>> {
        let intent = self
            .model
            .intent(drives[self.out].unwrap(), drives[self.out + 1].unwrap())?;
        if self.intent == intent {
            return Ok(None);
        }
        self.intent = intent;
        let (value, strength) = intent;
        Ok(Some(BoundaryChange {
            slot: self.out.try_into()?,
            value: value.value(),
            strength: vec![(-strength, strength)],
            forced_bits: vec![],
        }))
    }
}

// Participants on one electrical node contribute to a single round trip.
#[derive(Default, Clone, Copy)]
pub(super) struct PadActivity {
    changed: bool,
    unattributed: bool,
}

impl PadActivity {
    pub fn drive_changed(&mut self, responded: bool) {
        self.changed = true;
        self.unattributed |= !responded;
    }
}

pub(super) struct PadWatch {
    pub sense: usize,
    pub(super) last_toggle: Option<(SvTick, Logic)>,
    pub(super) feedback_ticks: u64,
}

impl PadWatch {
    pub fn new(sense: usize) -> Self {
        Self {
            sense,
            last_toggle: None,
            feedback_ticks: 0,
        }
    }

    /// Only a sealed receiver flip can start the next round trip. Speculative
    /// predictions and changes of uncertain origin cannot extend it.
    pub fn sealed(
        &mut self,
        tick: SvTick,
        gap: &std::ops::RangeInclusive<u64>,
        activity: PadActivity,
        before: Logic,
        after: Logic,
    ) -> bool {
        let toggled = activity.changed
            && matches!(
                (before, after),
                (Logic::High, Logic::Low) | (Logic::Low, Logic::High)
            );
        // Accumulate elapsed simulation time. A fast 10 fs round trip is
        // adjacent too, but it contributes only 10 fs toward the 32 ps limit.
        let delta = self.last_toggle.and_then(|(last, level)| {
            tick.0
                .checked_sub(last.0)
                .filter(|&dt| level == before && gap.contains(&dt))
        });
        self.feedback_ticks = match delta {
            Some(dt) if toggled && !activity.unattributed => self.feedback_ticks + dt,
            _ => 0,
        };
        self.last_toggle = toggled.then_some((tick, after));
        self.feedback_ticks / gap.end() >= 32
    }
}
