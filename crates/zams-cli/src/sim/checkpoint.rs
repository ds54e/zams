use crate::{measure, number, Result, Scratch};
use std::{fs, path::Path};
use zams_solve::Simulator;

pub(super) struct Pending<'a>(Option<(&'a Path, f64)>);
impl<'a> Pending<'a> {
    pub(super) fn new(
        path: Option<&'a Path>,
        when: Option<&str>,
        start: f64,
        stop: f64,
    ) -> Result<Self> {
        let time = when
            .map(|s| number("--save-at", s))
            .transpose()?
            .unwrap_or(stop);
        if time < start || time > stop {
            return Err("--save-at is outside the remaining transient".into());
        }
        Ok(Self(path.map(|p| (p, time))))
    }
    pub(super) fn save(&mut self, sim: &Simulator, readings: &[measure::Reading]) -> Result<()> {
        let Some((path, _)) = self.0.filter(|&(_, time)| sim.time >= time) else {
            return Ok(());
        };
        let stage = Scratch::in_dir(path.parent().ok_or("missing checkpoint directory")?)?;
        let tmp = stage.0.join("state");
        sim.save_analog_with_context(
            fs::File::create(&tmp)?,
            &measure::checkpoint::encode(readings),
        )?;
        fs::rename(tmp, path)?;
        eprintln!("saved analog checkpoint at {:.17e} s", sim.time);
        self.0 = None;
        Ok(())
    }
}
