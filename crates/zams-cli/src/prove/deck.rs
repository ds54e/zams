//! Replay the expected SAR prefix as SPICE PWL sources. Up to the first failing
//! strobe the expected and observed SAR decisions must agree in both engines.
use super::{Boundary, Settings};
use crate::{bracket, difference, ng_voltage, replay_cards, simulator, terminal, Result};
use std::{collections::BTreeSet, fmt::Write as _, path::Path};
use zams_solve::{
    parse_spice_str,
    prove::{ProveConfig, ProveReport, StrongArmSar},
    sar_zoom::SarZoomController,
    Config, Method, Simulator, SpiceDeck, DEFAULT_NORTON_G_PUB, GROUND,
};

const DRIVE: [&str; 2] = ["prove_drive_p", "prove_drive_n"];

pub(super) struct Experiment<'a> {
    settings: &'a Settings,
    outputs: [String; 2],
    body: String,
    control: String,
    step: f64,
    max_step: f64,
    // Differential at each trial assuming the preceding bits met the contract.
    trials: Vec<f64>,
}

impl<'a> Experiment<'a> {
    pub fn load(path: &Path, s: &'a Settings, witness: &Path, json: Option<&Path>) -> Result<Self> {
        let mut cards = String::new();
        let mut files = BTreeSet::new();
        let deck = replay_cards(path, &mut files, &mut cards)?;
        crate::sim::noise::reject_unsupported(&deck, "prove")?;
        let step = deck.tran.ok_or("prove requires a transient deck")?.0;
        let max_step = deck.transient_config()?.max_step;
        let mut control = String::from(".control\n");
        for lib in &deck.libraries {
            let lib = lib.canonicalize()?;
            writeln!(control, "pre_osdi {}", crate::ngspice_path(&lib))?;
            files.insert(lib);
        }
        for out in [Some(witness), json].into_iter().flatten() {
            if out.is_dir() || !files.insert(out.to_owned()) {
                return Err(format!("invalid or overlapping output path {}", out.display()).into());
            }
        }
        let mut pins = vec![];
        let mut sources = Vec::new();
        for src in &s.sources {
            let top_level = || {
                deck.elements()
                    .iter()
                    .filter(|e| e.kind == 'v' && !e.name.contains('.'))
            };
            let name = crate::spice_name(top_level().map(|e| &e.name), src)?;
            let e = top_level()
                .find(|e| Some(e.name.as_str()) == name)
                .ok_or_else(|| format!("missing input voltage source {src}"))?;
            if e.nodes[1] != "0" || e.nodes[0] == "0" {
                return Err(format!(
                    "{src} requires a positive input pin and grounded negative terminal"
                )
                .into());
            }
            sources.push(crate::spice_spelling(&e.name));
            pins.push(&e.nodes[0]);
        }
        let output = |name: &str| -> Result<String> {
            Ok(terminal(&deck, name)?
                .filter(|&n| n != "0")
                .ok_or_else(|| format!("missing or grounded comparator output {name}"))?
                .to_owned())
        };
        let outputs = [output(&s.outputs[0])?, output(&s.outputs[1])?];
        if pins[0] == pins[1] || outputs[0] == outputs[1] {
            return Err(
                "require two distinct input pins and two distinct comparator outputs".into(),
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
                    if let Some(k) = sources.iter().position(|source| *source == cmd) {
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
            let pin = crate::spice_spelling(pin);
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
            outputs,
            body,
            control,
            step,
            max_step,
            trials,
        })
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

    pub fn render(&self, aperture: usize, offset_sigma: f64, cycle: usize) -> Result<String> {
        let s = self.settings;
        let mut text = self.body.clone();
        for (k, drive) in DRIVE.iter().enumerate() {
            let mut last = 0.5 * s.sar.vref_v;
            write!(text, "V_prove_{k} {drive} 0 PWL(0 {last:e}")?;
            for (i, nominal) in self.trials[..=cycle].iter().enumerate() {
                let start = i as f64 * s.period;
                let offset = if i == aperture {
                    offset_sigma * s.sigma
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
            "* zams prove: expected code {}, bit {}, adverse offset {:e} sigma at bit {}",
            s.expected,
            usize::from(s.sar.n_bits) - 1 - cycle,
            offset_sigma,
            usize::from(s.sar.n_bits) - 1 - aperture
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
            "let prove_diff = {} - {}",
            ng_voltage(&self.outputs[0]),
            ng_voltage(&self.outputs[1])
        )?;
        for i in 0..cycle {
            writeln!(
                text,
                "meas tran prove_prefix_{i} find prove_diff at={:e}",
                s.time(i)
            )?;
            let sign = s.sign(i);
            writeln!(text, "if ({sign} * prove_prefix_{i}) > {:e}", s.resolution)?;
        }
        let sign = s.sign(cycle);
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

    // Stop at the first failing strobe, while the expected SAR prefix is valid.
    pub fn sample(&self, aperture: usize, offset_sigma: f64, cycle: usize) -> Result<(usize, f64)> {
        let s = self.settings;
        let text = self.render(aperture, offset_sigma, cycle)?;
        let deck = parse_spice_str(&text, None)?;
        let mut sim = simulator(&deck, self.config(&deck)?, None)?;
        let [p, n] = &self.outputs;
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
            let signed = difference(&sim, nodes)? * f64::from(s.sign(i));
            if signed <= s.resolution || i == cycle {
                return Ok((i, signed));
            }
        }
        unreachable!()
    }

    pub fn boundaries(&self) -> Result<(Boundary, Vec<Vec<f64>>)> {
        let s = self.settings;
        let mut best: Option<Boundary> = None;
        let mut shifts = Vec::new();
        let last = self.trials.len() - 1;
        let (cycle, nominal) = self.sample(0, 0., last)?;
        if nominal <= s.resolution {
            shifts.push(vec![0.; 2 * self.trials.len()]);
            return Ok((
                Boundary {
                    aperture: cycle,
                    direction: 1.,
                    cycle,
                    pass: 0.,
                    fail: 0.,
                },
                shifts,
            ));
        }
        if s.sigma == 0. {
            return Err("nominal SAR conversion passes, no counterexample at --sigma 0".into());
        }
        for (aperture, diff) in self.trials.iter().enumerate() {
            // Check both polarities. Stored charge can affect a later bit,
            // and even the final readout may have inverted polarity.
            let adverse = if s.high(aperture) { -1. } else { 1. };
            let failure = |z: f64| -> Result<Option<(usize, f64)>> {
                if z == 0. {
                    return Ok(None);
                }
                for direction in [adverse, -adverse] {
                    let (cycle, signed) = self.sample(aperture, direction * z, last)?;
                    if signed <= s.resolution {
                        return Ok(Some((cycle, direction)));
                    }
                }
                Ok(None)
            };
            let (pass, fail) = bracket(1. + diff.abs() / s.sigma, |z| Ok(failure(z)?.is_some()))?;
            let (cycle, direction) = failure(fail)?.ok_or("lost failing SAR strobe")?;
            let mut shift = vec![0.; 2 * self.trials.len()];
            shift[2 * aperture + 1] = direction * fail;
            shifts.push(shift);
            if best.as_ref().is_none_or(|b| fail < b.fail) {
                best = Some(Boundary {
                    aperture,
                    direction,
                    cycle,
                    pass,
                    fail,
                });
            }
        }
        Ok((best.ok_or("missing SAR bits")?, shifts))
    }

    pub fn probability(&self, mut cfg: ProveConfig) -> Result<ProveReport> {
        let s = self.settings;
        // A well-resolved higher bit can put a proposal hundreds of sigma
        // away. Don't spend equal draws on such shifts or square them in
        // the likelihood. Beyond 8 sigma the one-sided mass is < 7e-16.
        // All bits still participate in every nominal conversion.
        cfg.shifts
            .retain(|shift| shift.iter().all(|z| z.abs() <= 8.));
        if cfg.shifts.is_empty() {
            cfg.shifts.push(vec![0.; 2 * self.trials.len()]);
        }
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
            outputs: [b.node(&self.outputs[0]), b.node(&self.outputs[1])],
            period_s: s.period,
            split_s: s.split,
            strobe_s: s.strobe,
            input_sigma_v: [0., s.sigma],
            resolution_v: s.resolution,
            split_margin_v: 0.,
        };
        let sim = Simulator::new(b.build()?, config, vec![], true)?;
        Ok(comparator.prove(&sim, s.sar, s.input, s.expected, &cfg)?)
    }
}

#[test]
fn earlier_aperture_can_fail_only_the_lsb_on_an_rc_sampler() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("rc.sp");
    std::fs::write(
        &path,
        "RC sampler\nVvip p 0 0\nVvin n 0 0\nCp p 0 2p\nCn n 0 2p\n.tran 10p 5n\n.end\n",
    )?;
    for input in ["0.91", "0.73"] {
        let s = Settings::parse(&std::collections::BTreeMap::from([
            ("--input".into(), input.into()),
            ("--vdiff".into(), "p,n".into()),
            ("--resolution".into(), "0".into()),
            ("--split".into(), "0.5n".into()),
            ("--strobe".into(), "1n".into()),
        ]))?;
        let ex = Experiment::load(&path, &s, &dir.0.join("witness.sp"), None)?;
        let (b, shifts) = ex.boundaries()?;
        assert_eq!((b.aperture, b.cycle), (0, 1), "{input}");
        assert_eq!(b.direction, if s.high(1) { -1. } else { 1. });
        assert_eq!(shifts[0], [0., b.direction * b.fail, 0., 0.]);
        assert!(b.fail < shifts[1][3].abs());
        assert!(ex.sample(0, b.direction * b.pass, 1)?.1 > 0.);
        assert!(ex.sample(0, b.direction * b.fail, 0)?.1 > 0.);
        assert!(ex.sample(0, b.direction * b.fail, 1)?.1 <= 0.);
        let witness = ex.render(0, b.direction * b.fail, 1)?;
        assert!(witness.contains("meas tran prove_prefix_0"));
    }
    Ok(())
}

#[test]
fn middle_offset_survives_two_passing_strobes_and_reverses_last_bit() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("rc.sp");
    std::fs::write(
        &path,
        "RC\nVvip p 0 0\nVvin n 0 0\nCp p 0 2p\nCn n 0 2p\n.tran 10p 8n\n.end",
    )?;
    for (input, direction) in [("910m", 1.), ("1.05", -1.)] {
        let s = Settings::parse(&std::collections::BTreeMap::from([
            ("--bits".into(), "3".into()),
            ("--input".into(), input.into()),
            ("--vdiff".into(), "p,n".into()),
            ("--resolution".into(), "0".into()),
            ("--split".into(), "0.5n".into()),
            ("--strobe".into(), "1n".into()),
        ]))?;
        let ex = Experiment::load(&path, &s, &dir.0.join("witness.sp"), None)?;
        let (b, shifts) = ex.boundaries()?;
        assert_eq!((b.aperture, b.cycle, b.direction), (1, 2, direction));
        assert_eq!(shifts.len(), 3);
        for (i, shift) in shifts.iter().enumerate() {
            let offset = shift[2 * i + 1];
            assert_eq!(shift.iter().filter(|&&x| x != 0.).count(), 1);
            assert!(offset.abs() >= b.fail);
            assert!(ex.sample(i, offset, 2)?.1 <= 0.);
        }
        assert!(ex.sample(1, direction * b.pass, 2)?.1 > 0.);
        let witness = ex.render(1, direction * b.fail, 2)?;
        assert_eq!(witness.matches("meas tran prove_prefix_").count(), 2);
    }
    Ok(())
}

#[test]
fn inverted_last_readout_checks_the_other_offset_polarity() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("inverted.sp");
    std::fs::write(
        &path,
        "Inverted\nVvip p 0 0\nVvin n 0 0\n.tran 10p 2n\n.end",
    )?;
    let s = Settings::parse(&std::collections::BTreeMap::from([
        ("--bits".into(), "1".into()),
        ("--input".into(), "601m".into()),
        ("--expected".into(), "0".into()),
        ("--vdiff".into(), "n,p".into()),
        ("--resolution".into(), "0".into()),
    ]))?;
    let ex = Experiment::load(&path, &s, &dir.0.join("witness.sp"), None)?;
    let (b, shifts) = ex.boundaries()?;
    assert_eq!((b.aperture, b.cycle, b.direction), (0, 0, -1.));
    assert!(b.pass <= 0.5 && b.fail >= 0.5);
    assert_eq!(shifts[0], [0., -b.fail]);
    Ok(())
}
