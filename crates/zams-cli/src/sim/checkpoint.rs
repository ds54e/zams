use crate::{deck::LoadedDeck, measure, number, Result, Scratch};
use std::io::Write as _;
use std::{fs, path::Path};
use zams_solve::{Circuit, Simulator, GROUND};

const STARTUP: &[u8] = b"ZAMSSTART2";
const STARTUP_V1: &[u8] = b"ZAMSSTART1";

impl LoadedDeck {
    // The circuit fingerprint can merge parallel stamps and does not bind
    // capacitor names to branches. Use the same resolved overrides as Q(0).
    fn startup_identity(&self, circuit: &Circuit) -> Result<Vec<u8>> {
        let overrides = circuit.capacitor_ics();
        if overrides.len() != self.capacitor_ic.len() {
            return Err("analog checkpoint has unresolved capacitor ic= bindings".into());
        }
        // V1 already identifies the mode completely when there are no overrides.
        let mut bytes = if overrides.is_empty() {
            STARTUP_V1
        } else {
            STARTUP
        }
        .to_vec();
        bytes.push(u8::from(self.uic));
        bytes.extend((overrides.len() as u64).to_le_bytes());
        for ic in overrides {
            bytes.extend((ic.name.len() as u64).to_le_bytes());
            bytes.extend(ic.name.as_bytes());
            bytes.extend(ic.volts.to_bits().to_le_bytes());
            bytes.extend((ic.ordinal as u64).to_le_bytes());
            for node in [ic.p, ic.n] {
                let index = if node == GROUND {
                    u64::MAX
                } else {
                    node.0 as u64
                };
                bytes.extend(index.to_le_bytes());
            }
            bytes.extend(ic.charge_law_fingerprint()?.to_le_bytes());
        }
        Ok(bytes)
    }

    pub(crate) fn restore_startup(
        &self,
        circuit: &Circuit,
        mut context: Vec<u8>,
    ) -> Result<Vec<u8>> {
        // A matching model fingerprint cannot establish the CLI startup mode.
        let identity = self.startup_identity(circuit)?;
        if !context.starts_with(&identity) {
            return Err("analog checkpoint startup mismatch (UIC or capacitor ic= binding)".into());
        }
        Ok(context.split_off(identity.len()))
    }
}

pub(super) struct Pending<'a>(Option<(&'a Path, f64, &'a LoadedDeck)>);
impl<'a> Pending<'a> {
    pub(super) fn new(
        deck: &'a LoadedDeck,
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
        Ok(Self(path.map(|p| (p, time, deck))))
    }
    pub(super) fn save(&mut self, sim: &Simulator, readings: &[measure::Reading]) -> Result<()> {
        let Some((path, _, deck)) = self.0.filter(|&(_, time, _)| sim.time >= time) else {
            return Ok(());
        };
        let stage = Scratch::in_dir(path.parent().ok_or("missing checkpoint directory")?)
            .map_err(crate::outcome::output)?;
        let tmp = stage.0.join("state");
        let mut context = deck.startup_identity(&sim.circuit)?;
        context.extend(measure::checkpoint::encode(readings)?);
        sim.save_analog_with_context(
            fs::File::create(&tmp).map_err(crate::outcome::output)?,
            &context,
        )?;
        zams_cli::publish::replace_regular(&tmp, path).map_err(crate::outcome::output)?;
        let _ = writeln!(
            std::io::stderr(),
            "saved analog checkpoint at {:.17e} s",
            sim.time
        );
        self.0 = None;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_untagged_typed_restart(measurement: &str) -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("bench.sp");
        let model = dir.0.join("load.vams");
        fs::write(
            &path,
            format!("Typed restart\nV1 a 0 1\nR1 b 0 1k\n{measurement}\n.tran 1n 4n\n.end"),
        )?;
        fs::write(
            &model,
            "module load(inout electrical a, inout electrical b);
             analog begin I(a,b) <+ 1e-3 * V(a,b); end
             endmodule",
        )?;
        let flags = [("--typed-vams".into(), model.display().to_string())].into();
        let deck = crate::deck::load_transient_deck(&path, &flags)?;
        // Write with the historical fingerprint and restart with the same bound law.
        let mut builder = deck.base_builder(&deck.base, None)?;
        deck.stamp_typed(&mut builder, false, true)?;
        let sim = Simulator::new(
            deck.finish_circuit(builder)?,
            Default::default(),
            vec![],
            true,
        )?;
        let mut readings = measure::start(&deck.measures, "tran", &sim.circuit)?;
        for reading in &mut readings {
            reading.sample(sim.time, |node| sim.voltage(node));
        }
        let context = measure::checkpoint::encode(&readings)?;
        assert_eq!(context.is_empty(), measurement.is_empty());
        let state = dir.0.join("state");
        sim.save_analog_with_context(fs::File::create(&state)?, &context)?;
        let Err(err) = deck.restart(deck.circuit()?, sim.config.clone(), &state) else {
            panic!("accepted a checkpoint without startup identity");
        };
        assert!(
            err.to_string().contains("checkpoint startup mismatch"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn matching_typed_fingerprint_rejects_empty_context() -> Result<()> {
        check_untagged_typed_restart("")
    }

    #[test]
    fn matching_typed_fingerprint_rejects_measurements_only() -> Result<()> {
        check_untagged_typed_restart(".meas tran initial find v(b) at=0")
    }
}
