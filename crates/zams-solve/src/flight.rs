//! Opt-in binary step trace for reproducibility diagnostics.
//!
//! The recorder observes accepted steps. It never feeds a value back into
//! the solver, and a failed write only stops the recording.
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

use crate::Result;

pub struct StepEntry {
    pub t_bits: u64,
    pub dt_bits: u64,
    pub method: u8,
    /// Trials rejected before this step was accepted, saturating at 255.
    pub rejected: u8,
    /// Newton iterations of the final stage, saturating at 65535.
    pub newton_iters: u16,
    /// Unknown with the largest |F + k Q - history| at the final stage.
    pub max_res_row: u32,
    /// Its magnitude: amperes on a KCL row, volts on a branch row.
    pub max_res_bits: u64,
    pub lte_bits: u64,
    pub state_hash: u64,
}

impl StepEntry {
    fn to_bytes(&self) -> [u8; 48] {
        let mut buf = [0u8; 48];
        buf[0..8].copy_from_slice(&self.t_bits.to_le_bytes());
        buf[8..16].copy_from_slice(&self.dt_bits.to_le_bytes());
        buf[16] = self.method;
        buf[17] = self.rejected;
        buf[18..20].copy_from_slice(&self.newton_iters.to_le_bytes());
        buf[20..24].copy_from_slice(&self.max_res_row.to_le_bytes());
        buf[24..32].copy_from_slice(&self.max_res_bits.to_le_bytes());
        buf[32..40].copy_from_slice(&self.lte_bits.to_le_bytes());
        buf[40..48].copy_from_slice(&self.state_hash.to_le_bytes());
        buf
    }
}

#[derive(Default)]
pub struct FlightRecord {
    pub(crate) warning: Option<String>,
    writer: Option<BufWriter<File>>,
}

impl std::fmt::Debug for FlightRecord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FlightRecord")
            .field("active", &self.writer.is_some())
            .finish()
    }
}

impl FlightRecord {
    pub fn new(path: Option<PathBuf>) -> Result<Self> {
        let writer = match path {
            Some(p) => Some(BufWriter::new(
                File::create(&p).map_err(|e| crate::error(format!("flight record: {e}")))?,
            )),
            None => None,
        };
        Ok(Self {
            writer,
            warning: None,
        })
    }

    pub fn disabled() -> Self {
        Self::default()
    }

    #[inline(always)]
    pub fn enabled(&self) -> bool {
        self.writer.is_some()
    }

    /// Stop recording after a failed write, without retrying buffered data.
    pub fn abandon(&mut self) {
        if let Some(w) = self.writer.take() {
            drop(w.into_parts());
        }
    }

    #[inline(always)]
    pub fn record_step(&mut self, entry: &StepEntry) -> Result<()> {
        if let Some(w) = &mut self.writer {
            w.write_all(&entry.to_bytes())
                .map_err(|e| crate::error(format!("flight record write: {e}")))?;
        }
        Ok(())
    }

    pub fn finish(&mut self) -> Result<()> {
        if let Some(w) = &mut self.writer {
            w.flush()
                .map_err(|e| crate::error(format!("flight record flush: {e}")))?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn step_entry_serializes_to_48_bytes() {
        let entry = StepEntry {
            t_bits: 1.0_f64.to_bits(),
            dt_bits: 0.001_f64.to_bits(),
            method: 2,
            rejected: 0,
            newton_iters: 5,
            max_res_row: 42,
            max_res_bits: 1e-12_f64.to_bits(),
            lte_bits: 1e-6_f64.to_bits(),
            state_hash: 0xDEAD_BEEF_CAFE_BABE,
        };
        let bytes = entry.to_bytes();
        assert_eq!(bytes.len(), 48);
        assert_eq!(
            u64::from_le_bytes(bytes[0..8].try_into().unwrap()),
            entry.t_bits
        );
        assert_eq!(
            u64::from_le_bytes(bytes[8..16].try_into().unwrap()),
            entry.dt_bits
        );
        assert_eq!(bytes[16], 2);
        assert_eq!(bytes[17], 0);
        assert_eq!(u16::from_le_bytes(bytes[18..20].try_into().unwrap()), 5);
        assert_eq!(u32::from_le_bytes(bytes[20..24].try_into().unwrap()), 42);
        assert_eq!(
            u64::from_le_bytes(bytes[40..48].try_into().unwrap()),
            entry.state_hash
        );
    }

    #[test]
    fn disabled_recorder_is_noop() {
        let mut rec = FlightRecord::disabled();
        let entry = StepEntry {
            t_bits: 0,
            dt_bits: 0,
            method: 0,
            rejected: 0,
            newton_iters: 0,
            max_res_row: 0,
            max_res_bits: 0,
            lte_bits: 0,
            state_hash: 0,
        };
        rec.record_step(&entry).unwrap();
        rec.finish().unwrap();
    }

    #[test]
    fn enabled_recorder_writes_aligned_records() -> Result<()> {
        let path = unique_path("test");
        let mut rec = FlightRecord::new(Some(path.clone()))?;
        for i in 0..10u64 {
            rec.record_step(&StepEntry {
                t_bits: i.wrapping_mul(100),
                dt_bits: 1,
                method: 1,
                rejected: 0,
                newton_iters: 3,
                max_res_row: 0,
                max_res_bits: 0,
                lte_bits: 0,
                state_hash: i,
            })?;
        }
        rec.finish()?;
        let data = std::fs::read(&path).map_err(|e| crate::error(e.to_string()))?;
        let _ = std::fs::remove_file(&path);
        assert_eq!(data.len(), 48 * 10);
        Ok(())
    }

    // Test binaries and threads can share one temporary directory.
    fn unique_path(name: &str) -> PathBuf {
        static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        crate::native::temp_dir().join(format!(
            "zams_flight_{name}-{}-{}.zfr",
            std::process::id(),
            NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        ))
    }

    fn rc(config: crate::Config) -> Result<crate::Simulator> {
        let deck = "V1 in 0 PWL(0 0 1n 1)\nR1 in out 1k\nC1 out 0 1p";
        crate::Simulator::new(crate::parse_netlist(deck)?, config, vec![], true)
    }

    fn word(record: &[u8], at: usize) -> u64 {
        u64::from_le_bytes(record[at..at + 8].try_into().unwrap())
    }

    #[test]
    fn records_real_defects_without_changing_any_method() -> Result<()> {
        use crate::Method::*;
        for method in [TrBdf2, BackwardEuler, Trapezoidal, SpiceTrap, Gear2] {
            let config = crate::Config {
                method,
                max_step: 1e-10,
                ..Default::default()
            };
            let path = unique_path("method");
            let mut plain = rc(config.clone())?;
            let mut sim = rc(crate::Config {
                flight_record_path: Some(path.clone()),
                ..config
            })?;
            // A copy of the running configuration cannot truncate the trace.
            assert!(sim.config.flight_record_path.is_none());
            let mut steps = Vec::new();
            while sim.time < 3e-9 {
                let (step, _) = sim.step(3e-9)?;
                plain.step(3e-9)?;
                assert_eq!(sim.trajectory_hash, plain.trajectory_hash);
                steps.push((step, sim.trajectory_hash));
            }
            sim.finish_flight_record();
            let data = std::fs::read(&path).unwrap();
            std::fs::remove_file(&path).unwrap();
            assert_eq!(data.len(), 48 * steps.len());
            let mut peak = 0_f64;
            for (record, (step, hash)) in data.as_chunks::<48>().0.iter().zip(&steps) {
                assert_eq!(word(record, 0), step.end.to_bits());
                assert_eq!(word(record, 8), (step.end - step.start).to_bits());
                assert_eq!(record[16], step.method as u8);
                assert_eq!(word(record, 40), *hash);
                let defect = f64::from_bits(word(record, 24));
                assert!(defect < 1e-14, "{method:?} {defect:e}");
                peak = peak.max(defect);
            }
            assert!(peak > 0., "{method:?}");
        }
        Ok(())
    }

    #[test]
    fn resumed_trace_hashes_states_without_a_checkpoint_digest() -> Result<()> {
        let mut source = rc(crate::Config {
            observe_trajectory_hash: false,
            ..Default::default()
        })?;
        source.step(1e-9)?;
        let mut image = Vec::new();
        source.save_analog(&mut image)?;
        let path = unique_path("unobserved");
        let mut resumed = rc(crate::Config {
            flight_record_path: Some(path.clone()),
            ..Default::default()
        })?;
        resumed.restart_analog(&image[..])?;
        let mut expected = Vec::new();
        for _ in 0..2 {
            resumed.step(1e-9)?;
            assert_eq!(resumed.trajectory_digest(), None);
            expected.push(crate::integrate::hash_state(
                crate::FNV_OFFSET,
                resumed.time,
                &resumed.x,
            ));
        }
        resumed.finish_flight_record();
        let data = std::fs::read(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_ne!(expected[0], expected[1]);
        assert_eq!([word(&data, 40), word(&data, 88)], expected[..]);
        Ok(())
    }

    #[test]
    fn checkpoint_and_snapshot_restores_keep_one_recorder() -> Result<()> {
        let path = unique_path("restore");
        let mut sim = rc(crate::Config {
            flight_record_path: Some(path.clone()),
            ..Default::default()
        })?;
        sim.step(1e-9)?;
        let cp = sim.checkpoint(&[])?;
        let mark = sim.snapshot()?;
        // An independent worker must not write to this trace.
        let mut worker = sim.worker_clone(&cp)?;
        assert!(!worker.flight_record.enabled());
        worker.step(1e-9)?;
        sim.step(1e-9)?;
        sim.resume(&cp)?;
        sim.step(1e-9)?;
        sim.restore(&mark)?;
        sim.step(1e-9)?;
        sim.finish_flight_record();
        let data = std::fs::read(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(data.len(), 4 * 48);
        assert_eq!(data[48..96], data[96..144]);
        assert_eq!(data[48..96], data[144..]);
        Ok(())
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn write_errors_stop_the_recorder_but_not_the_step() -> Result<()> {
        let mut plain = rc(Default::default())?;
        let mut sim = rc(crate::Config {
            flight_record_path: Some("/dev/full".into()),
            ..Default::default()
        })?;
        // The buffer first overflows in the middle of the run.
        sim.flight_record.writer = Some(BufWriter::with_capacity(
            100,
            File::create("/dev/full").unwrap(),
        ));
        for _ in 0..5 {
            sim.step(3e-9)?;
            plain.step(3e-9)?;
            assert_eq!(sim.trajectory_hash, plain.trajectory_hash);
        }
        assert!(!sim.flight_record.enabled());
        sim.finish_flight_record();
        Ok(())
    }
}
