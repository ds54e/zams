//! Replay the expected SAR prefix as SPICE PWL sources. Up to the first failing
//! strobe the expected and observed SAR decisions must agree in both engines.
use super::{Boundary, Settings};
use crate::{bracket, difference, inline_cards, simulator, Result};
use std::{collections::BTreeSet, fmt::Write as _, path::Path};
use zams_solve::{
    parse_spice_file, parse_spice_str,
    prove::{ProveConfig, ProveReport, StrongArmSar},
    sar_zoom::SarZoomController,
    Config, Method, Simulator, SpiceDeck, DEFAULT_NORTON_G_PUB, GROUND,
};

const DRIVE: [&str; 2] = ["prove_drive_p", "prove_drive_n"];

pub(super) struct Experiment<'a> {
    settings: &'a Settings,
    body: String,
    control: String,
    step: f64,
    max_step: f64,
    // Differential at each trial assuming the preceding bits met the contract.
    trials: Vec<f64>,
}

impl<'a> Experiment<'a> {
    pub fn load(path: &Path, s: &'a Settings, witness: &Path, json: Option<&Path>) -> Result<Self> {
        let deck = parse_spice_file(path)?;
        crate::sim::noise::reject_unsupported(&deck, "prove")?;
        let step = deck.tran.ok_or("prove requires a transient deck")?.0;
        let max_step = deck.transient_config()?.max_step;
        let mut cards = String::new();
        let mut files = BTreeSet::new();
        inline_cards(path, &mut files, &mut cards)?;
        let mut control = String::from(".control\n");
        for lib in &deck.libraries {
            let lib = lib.canonicalize()?;
            writeln!(control, "pre_osdi {}", lib.display())?;
            files.insert(lib);
        }
        for out in [Some(witness), json].into_iter().flatten() {
            if out.is_dir() || !files.insert(out.to_owned()) {
                return Err(format!("invalid or overlapping output path {}", out.display()).into());
            }
        }
        let mut pins = vec![];
        for src in &s.sources {
            let e = deck
                .elements()
                .iter()
                .find(|e| e.name == *src && e.kind == 'v')
                .ok_or_else(|| format!("missing input voltage source {src}"))?;
            if e.nodes[1] != "0" || e.nodes[0] == "0" {
                return Err(format!(
                    "{src} requires a positive input pin and grounded negative terminal"
                )
                .into());
            }
            pins.push(&e.nodes[0]);
        }
        if pins[0] == pins[1]
            || s.outputs.iter().any(|n| {
                n == "0" || n == "gnd" || !deck.elements().iter().any(|e| e.nodes.contains(n))
            })
        {
            return Err(
                "require two distinct input pins and two existing non-ground comparator outputs"
                    .into(),
            );
        }
        if deck.elements().iter().any(|e| {
            e.nodes.iter().any(|n| DRIVE.contains(&n.as_str()))
                || ["r_prove_0", "r_prove_1", "v_prove_0", "v_prove_1"].contains(&e.name.as_str())
        }) {
            return Err("prove drive name collision in deck".into());
        }
        let mut body = String::new();
        let mut depth = 0usize;
        let mut removed = [0; 2];
        let mut skipping = false;
        for (i, line) in cards.lines().enumerate() {
            let cmd = line
                .split_whitespace()
                .next()
                .unwrap_or("")
                .to_ascii_lowercase();
            if cmd.starts_with('+') && skipping {
                continue;
            }
            skipping = false;
            if i > 0 {
                if depth == 0 {
                    if let Some(k) = s.sources.iter().position(|source| *source == cmd) {
                        removed[k] += 1;
                        skipping = true;
                        continue;
                    }
                }
                match cmd.as_str() {
                    ".subckt" => depth += 1,
                    ".ends" => depth = depth.saturating_sub(1),
                    _ => (),
                }
            }
            writeln!(body, "{line}")?;
        }
        if removed != [1, 1] {
            return Err("--sources must identify unique top-level cards".into());
        }
        for (k, pin) in pins.into_iter().enumerate() {
            writeln!(
                body,
                "R_prove_{k} {} {pin} {:e}",
                DRIVE[k],
                DEFAULT_NORTON_G_PUB.recip()
            )?;
        }
        let mut sar = SarZoomController::new(s.sar, s.input)?;
        let mut trials = Vec::new();
        for cycle in 0..usize::from(s.sar.n_bits) {
            trials.push(
                sar.step(|_| Ok(s.high(cycle)))?
                    .ok_or("missing SAR trial")?
                    .v_diff,
            );
        }
        Ok(Self {
            settings: s,
            body,
            control,
            step,
            max_step,
            trials,
        })
    }

    pub fn offset(&self, cycle: usize, magnitude: f64) -> f64 {
        if self.settings.high(cycle) {
            -magnitude
        } else {
            magnitude
        }
    }

    fn analysis(&self, cycle: usize) -> String {
        format!(
            "{}set numdgt=17\ntran {:e} {:e} 0 {:e}\n",
            self.control,
            self.step,
            self.settings.time(cycle),
            self.max_step
        )
    }

    pub fn render(&self, cycle: usize, magnitude: f64) -> Result<String> {
        let s = self.settings;
        let mut text = self.body.clone();
        for (k, drive) in DRIVE.iter().enumerate() {
            let mut last = 0.5 * s.sar.vref_v;
            write!(text, "V_prove_{k} {drive} 0 PWL(0 {last:e}")?;
            for (i, nominal) in self.trials[..=cycle].iter().enumerate() {
                let start = i as f64 * s.period;
                let offset = if i == cycle {
                    self.offset(i, magnitude) * s.sigma
                } else {
                    0.
                };
                for (at, diff) in [(start, *nominal), (start + s.split, nominal + offset)] {
                    let half = 0.5 * diff;
                    let level = 0.5 * s.sar.vref_v + if k == 0 { half } else { -half };
                    // Match the Norton-to-Thevenin conversion in StrongArmSar.
                    let target = (DEFAULT_NORTON_G_PUB * level) / DEFAULT_NORTON_G_PUB;
                    if !target.is_finite() {
                        return Err("non-finite prove input drive".into());
                    }
                    if target != last {
                        if at > 0. {
                            write!(text, " {at:e} {last:e}")?;
                        }
                        write!(text, " {:e} {target:e}", at + s.rise)?;
                        last = target;
                    }
                }
            }
            writeln!(text, ")")?;
        }
        writeln!(
            text,
            "* zams prove: expected code {}, bit {}, adverse offset {:e} sigma",
            s.expected,
            usize::from(s.sar.n_bits) - 1 - cycle,
            self.offset(cycle, magnitude)
        )?;
        writeln!(
            text,
            "* Failure at {:e} s when prove_signed_v <= {:e} V",
            s.time(cycle),
            s.resolution
        )?;
        text.push_str(&self.analysis(cycle));
        let at = s.time(cycle);
        writeln!(
            text,
            "if abs(time[length(time)-1] - {at:e}) <= {:e}",
            at * 1e-12
        )?;
        writeln!(
            text,
            "let prove_diff = v({}) - v({})",
            s.outputs[0], s.outputs[1]
        )?;
        for i in 0..cycle {
            writeln!(
                text,
                "meas tran prove_prefix_{i} find prove_diff at={:e}",
                s.time(i)
            )?;
            let sign = if s.high(i) { 1 } else { -1 };
            writeln!(text, "if ({sign} * prove_prefix_{i}) > {:e}", s.resolution)?;
        }
        let sign = if s.high(cycle) { 1 } else { -1 };
        writeln!(
            text,
            "let prove_signed_v = {sign} * prove_diff[length(time)-1]\nprint prove_signed_v"
        )?;
        for _ in 0..=cycle {
            text.push_str("end\n");
        }
        text.push_str("quit\n.endc\n.end\n");
        Ok(text)
    }

    fn config(&self, deck: &SpiceDeck) -> Result<Config> {
        // Use the fixed integration mesh of the StrongARM prove experiment.
        // Device white current innovations require the SpiceTrap integrator.
        Ok(Config {
            adaptive: false,
            initial_step: self.max_step.min(self.step),
            method: Method::BackwardEuler,
            ..deck.transient_config()?
        })
    }

    pub fn sample(&self, text: &str, cycle: usize) -> Result<f64> {
        let s = self.settings;
        let deck = parse_spice_str(text, None)?;
        let mut sim = simulator(&deck, self.config(&deck)?, None)?;
        let [p, n] = &s.outputs;
        let nodes = (
            sim.circuit.node(p).ok_or("missing positive output")?,
            sim.circuit.node(n).ok_or("missing negative output")?,
        );
        for i in 0..=cycle {
            let start = i as f64 * s.period;
            if i > 0 {
                sim.advance(start)?;
            }
            sim.advance(start + s.split)?;
            sim.advance(s.time(i))?;
            let signed = difference(&sim, nodes)? * if s.high(i) { 1. } else { -1. };
            if i == cycle {
                return Ok(signed);
            }
            if signed <= s.resolution {
                return Err(format!("Xezim counterexample prefix diverged at cycle {i}").into());
            }
        }
        unreachable!()
    }

    pub fn boundaries(&self) -> Result<(Boundary, Vec<Vec<f64>>)> {
        let s = self.settings;
        let mut best: Option<Boundary> = None;
        let mut shifts = Vec::new();
        for (cycle, diff) in self.trials.iter().enumerate() {
            let fails = |z| -> Result<bool> {
                Ok(self.sample(&self.render(cycle, z)?, cycle)? <= s.resolution)
            };
            let mut shift = vec![0.; 2 * self.trials.len()];
            if fails(0.)? {
                shifts.push(shift);
                return Ok((
                    Boundary {
                        cycle,
                        pass: 0.,
                        fail: 0.,
                    },
                    shifts,
                ));
            }
            let (pass, fail) = bracket(1. + diff.abs() / s.sigma, fails)?;
            shift[2 * cycle + 1] = self.offset(cycle, fail);
            shifts.push(shift);
            if best.as_ref().is_none_or(|b| fail < b.fail) {
                best = Some(Boundary { cycle, pass, fail });
            }
        }
        Ok((best.ok_or("missing SAR bits")?, shifts))
    }

    pub fn probability(&self, cfg: &ProveConfig) -> Result<ProveReport> {
        let s = self.settings;
        let text = format!(
            "{}{}quit\n.endc\n.end\n",
            self.body,
            self.analysis(self.trials.len() - 1)
        );
        let deck = parse_spice_str(&text, None)?;
        let mut config = self.config(&deck)?;
        if s.white_seed.is_some() {
            config.method = Method::SpiceTrap;
            config.white_noise_seed = s.white_seed;
        }
        // The deck's pre_osdi cards select trusted native model libraries.
        let mut b = unsafe { deck.circuit_builder()? };
        let mut input = |name| {
            let n = b.node(name);
            b.transition_voltage(n, GROUND, 0.5 * s.sar.vref_v, 0., s.rise, s.rise)
        };
        let comparator = StrongArmSar {
            inputs: [input(DRIVE[0])?, input(DRIVE[1])?],
            outputs: [b.node(&s.outputs[0]), b.node(&s.outputs[1])],
            period_s: s.period,
            split_s: s.split,
            strobe_s: s.strobe,
            input_sigma_v: [0., s.sigma],
            resolution_v: s.resolution,
            split_margin_v: 0.,
        };
        let sim = Simulator::new(b.build()?, config, vec![], true)?;
        Ok(comparator.prove(&sim, s.sar, s.input, s.expected, cfg)?)
    }
}
