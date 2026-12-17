//! The DAC is a 1 kOhm Thevenin source, initially settled at midscale.
//! Binary-weighted pin conductances slew together over 1% of a tick.
//! ngspice independently integrates the full RTL-driven voltage history.
#![forbid(unsafe_code)]

use super::Settings;
use crate::{difference, ng_readout, ng_voltage, replay_cards, terminal, Result};
use std::{
    collections::BTreeSet,
    fmt::Write as _,
    fs,
    path::{Path, PathBuf},
    sync::Arc,
};
use zams_cli::connect::LogicPin;
use zams_solve::{
    api::Coupling, Circuit, Config, Node, Simulator, Source, SpiceDeck, SsL2e, GROUND,
};
use zams_vams::connect::{LogicConnectModule, RailDrive};

pub(super) struct Plant {
    deck: SpiceDeck,
    config: Config,
    outputs: [String; 2],
    body: String,
    control: String,
    pub files: BTreeSet<PathBuf>,
}

impl Plant {
    pub fn load(path: &Path, s: &Settings) -> Result<Self> {
        let mut body = String::new();
        let mut files = BTreeSet::new();
        let deck = replay_cards(path, &mut files, &mut body)?;
        crate::sim::noise::reject_unsupported(&deck, "rescue")?;
        let cfg = deck.transient_config()?;
        if s.rise() < cfg.min_step {
            return Err("DAC slew (1% of a tick) is below the simulator minimum step".into());
        }
        if deck.tran.unwrap().1 < f64::from(s.bits + s.window) * s.tick {
            return Err("transient deck must cover the longest candidate conversion".into());
        }
        let pin = |name: &str| -> Result<String> {
            Ok(terminal(&deck, name)?
                .ok_or_else(|| format!("missing rescue pin {name}"))?
                .to_owned())
        };
        pin("vin")?;
        pin("dac")?;
        let outputs = [pin(&s.pos)?, pin(&s.neg)?];
        if outputs[0] == outputs[1] {
            return Err("--vdiff requires two distinct nodes".into());
        }
        if deck.elements().iter().any(|e| {
            e.name.starts_with("vx7_")
                || e.name == "rx7_drive"
                || e.nodes.iter().any(|n| n == "x7_drive")
        }) {
            return Err("reserved rescue source or node name in netlist".into());
        }
        let mut control = String::from(".control\n");
        for lib in &deck.libraries {
            let lib = lib.canonicalize()?;
            writeln!(control, "pre_osdi {}", crate::ngspice_path(&lib))?;
            files.insert(lib);
        }
        Ok(Self {
            deck,
            config: cfg,
            outputs,
            body,
            control,
            files,
        })
    }

    pub fn prepare(&self, s: &Settings, input: f64) -> Result<PreparedInput> {
        let mut b = crate::transient_builder(&self.deck, None)?;
        let vin = b.node("vin");
        let dac = b.node("dac");
        let supply = b.node("x7_drive");
        let nodes = (b.node(&self.outputs[0]), b.node(&self.outputs[1]));
        b.voltage(vin, GROUND, Source::Dc(input));
        b.voltage(supply, GROUND, Source::Dc(s.vref));
        // Binary weights plus the dummy LSB sum to a constant 1 mS.
        let unit_r = 1000. * f64::from(1u32 << s.bits);
        b.resistor(dac, GROUND, unit_r);
        let mut drivers = Vec::with_capacity(usize::from(s.bits));
        for bit in 0..s.bits {
            let r = unit_r / f64::from(1u32 << bit);
            let mut pin = SsL2e::new(supply, dac, GROUND, r, Coupling::Pin4);
            pin.transition = s.rise();
            let model = LogicConnectModule {
                rhi: r,
                rlo: r,
                rz: pin.rz,
                ..Default::default()
            };
            let initial = RailDrive::from_bit(bit == s.bits - 1, false, (6, 6));
            drivers.push(LogicPin::insert(&mut b, model, pin, initial));
        }
        Ok(PreparedInput {
            circuit: b.build()?,
            config: self.config.clone(),
            drivers: drivers.into(),
            nodes,
        })
    }

    pub fn measure(
        &self,
        binary: &Path,
        dir: &Path,
        s: &Settings,
        input: f64,
        trials: &[u16],
    ) -> Result<bool> {
        let mut text = self.body.clone();
        writeln!(
            text,
            "Vx7_input vin 0 {input:.17e}\nRx7_drive x7_drive dac 1k"
        )?;
        write!(text, "Vx7_dac x7_drive 0 PWL(0 {:.17e}", s.level(trials[0]))?;
        for (i, pair) in trials.windows(2).enumerate() {
            if pair[0] != pair[1] {
                let t = (i + 1) as f64 * s.tick;
                // Same linear transition as the binary-weighted digital pins.
                write!(
                    text,
                    " {t:.17e} {:.17e} {:.17e} {:.17e}",
                    s.level(pair[0]),
                    t + s.rise(),
                    s.level(pair[1])
                )?;
            }
        }
        writeln!(text, ")\n{}set numdgt=17", self.control)?;
        let stop = trials.len() as f64 * s.tick;
        let dt = self.deck.tran.unwrap().0.min(stop);
        let max_dt = self.config.max_step;
        let voltage = |node: &str| {
            if node == "0" {
                "0".into()
            } else {
                format!("{}[length(time)-1]", ng_voltage(node))
            }
        };
        writeln!(text, "tran {dt:e} {stop:e} 0 {max_dt:e}\nif abs(time[length(time)-1]-{stop:e}) <= {:e}\nlet rescue_diff = {} - {}\nprint rescue_diff\nend\nquit\n.endc\n.end", stop*1e-12, voltage(&self.outputs[0]), voltage(&self.outputs[1]))?;
        let path = dir.join("trial.sp");
        fs::write(&path, text)?;
        Ok(ng_readout(binary, dir, &path, "rescue_diff")? > 0.)
    }
}

// Keep the assembled circuit pristine, before the first DC solve. A worker
// shares topology and pin indices but has its own solver and model storage.
pub(super) struct PreparedInput {
    circuit: Circuit,
    config: Config,
    drivers: Arc<[LogicPin]>,
    nodes: (Node, Node),
}

impl PreparedInput {
    pub fn cold(&self) -> Result<Transient> {
        Self {
            circuit: self.circuit.worker_clone()?,
            config: self.config.clone(),
            drivers: self.drivers.clone(),
            nodes: self.nodes,
        }
        .into_transient()
    }

    // Single conversions can consume the original circuit directly.
    pub fn into_transient(self) -> Result<Transient> {
        Ok(Transient {
            sim: Simulator::new(self.circuit, self.config, vec![], true)?,
            drivers: self.drivers,
            nodes: self.nodes,
        })
    }
}

pub(super) struct Transient {
    pub sim: Simulator,
    drivers: Arc<[LogicPin]>,
    nodes: (Node, Node),
}
impl Transient {
    pub fn sample(&mut self, s: &Settings, trial: u16, ticks: u8) -> Result<bool> {
        for (bit, pin) in self.drivers.iter().enumerate() {
            let drive = RailDrive::from_bit(trial & (1 << bit) != 0, false, (6, 6));
            pin.drive(&mut self.sim.circuit, self.sim.time, drive);
        }
        // Resolve the short DAC edge even on decks with a coarser settling mesh.
        let rise = s.rise();
        let max_step = self.sim.config.max_step;
        self.sim.config.max_step = max_step.min((rise / 8.).max(self.sim.config.min_step));
        self.sim.advance(self.sim.time + rise)?;
        self.sim.config.max_step = max_step;
        self.sim.advance(f64::from(ticks) * s.tick)?;
        Ok(difference(&self.sim, self.nodes)? > 0.)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_same_state(baseline: &Transient, candidate: &Transient) -> Result<()> {
        assert_eq!(baseline.sim.time.to_bits(), candidate.sim.time.to_bits());
        assert_eq!(baseline.sim.x.len(), candidate.sim.x.len());
        for (i, (a, b)) in baseline
            .sim
            .x
            .iter()
            .zip(candidate.sim.x.iter())
            .enumerate()
        {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "row {i} at t={}",
                baseline.sim.time
            );
        }
        assert_eq!(
            difference(&baseline.sim, baseline.nodes)?.to_bits(),
            difference(&candidate.sim, candidate.nodes)?.to_bits()
        );
        // Also cover accepted solver steps between comparator samples.
        assert_eq!(baseline.sim.trajectory_hash, candidate.sim.trajectory_hash);
        Ok(())
    }

    fn check_prepared(plant: &Plant, input: f64, s: &Settings) -> Result<()> {
        let prepared = plant.prepare(s, input)?;
        for waits in 0u16..1 << s.window {
            // Baseline builds a new circuit and solves DC directly for every
            // trajectory, without worker cloning or a cached operating point.
            let fresh = plant.prepare(s, input)?;
            let mut baseline = Transient {
                sim: Simulator::new(fresh.circuit, plant.deck.transient_config()?, vec![], true)?,
                drivers: fresh.drivers,
                nodes: fresh.nodes,
            };
            let mut candidate = prepared.cold()?;
            assert_eq!(candidate.sim.time.to_bits(), 0_f64.to_bits());
            assert_same_state(&baseline, &candidate)?;
            let mut code = 0;
            let mut ticks = 0;
            for bit in (0..s.bits).rev() {
                let trial = code | (1 << bit);
                ticks += 1 + u8::from(waits & (1 << bit) != 0);
                let high = baseline.sample(s, trial, ticks)?;
                assert_eq!(high, candidate.sample(s, trial, ticks)?);
                assert_same_state(&baseline, &candidate)?;
                if high {
                    code = trial;
                }
            }
        }
        Ok(())
    }

    #[test]
    fn prepared_rc_matches_rebuilt_dc_and_samples_zero_ulp() -> Result<()> {
        let s = Settings::parse(&Default::default())?;
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/rescue_rc.sp");
        let plant = Plant::load(&path, &s)?;
        for input in [0.190625, 0.5, 0.621875] {
            check_prepared(&plant, input, &s)?;
        }
        Ok(())
    }

    #[test]
    fn prepared_nonlinear_plant_matches_rebuilt_dc_and_samples_zero_ulp() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("diode.sp");
        fs::write(
            &path,
            "Loaded DAC
Rin vin 0 1meg
Rpath dac settled 120
Cload settled 0 1p
D1 settled 0 clamp
.model clamp d(is=1p)
.tran 20p 20n
.end
",
        )?;
        let s = Settings {
            vref: 1.6,
            ..Settings::parse(&Default::default())?
        };
        check_prepared(&Plant::load(&path, &s)?, 0.49, &s)
    }
}
