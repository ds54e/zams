//! A single running clock makes the six phases mutually exclusive.
use std::time::{Duration, Instant};

#[derive(Clone, Copy)]
pub(super) enum Phase {
    CompilePrep,
    SvWaitIo,
    AnalogOpen,
    AnalogSettle,
    AnalogReserve,
    GridSealRecord,
}

pub(super) struct Profile {
    since: Option<Instant>,
    phase: Phase,
    elapsed: [Duration; 6],
}

impl Profile {
    pub fn new(enabled: bool) -> Self {
        Self {
            since: enabled.then(Instant::now),
            phase: Phase::CompilePrep,
            elapsed: [Duration::ZERO; 6],
        }
    }

    pub fn switch(&mut self, next: Phase) {
        if let Some(since) = &mut self.since {
            let now = Instant::now();
            self.elapsed[self.phase as usize] += now.duration_since(*since);
            *since = now;
            self.phase = next;
        }
    }

    pub fn report(
        mut self,
        out: &mut dyn std::io::Write,
        lte_rejections: u64,
    ) -> std::io::Result<()> {
        if self.since.is_some() {
            self.switch(Phase::GridSealRecord);
            writeln!(out, "lte_rejections={lte_rejections}")?;
            for (name, duration) in [
                "compile_prep_ms",
                "sv_wait_io_ms",
                "analog_open_ms",
                "analog_settle_ms",
                "analog_reserve_ms",
                "grid_seal_record_ms",
            ]
            .into_iter()
            .zip(self.elapsed)
            {
                writeln!(out, "{name}={:.6}", duration.as_secs_f64() * 1000.)?;
            }
        }
        Ok(())
    }
}
