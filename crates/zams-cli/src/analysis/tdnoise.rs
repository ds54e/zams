//! Mesh-checked crossing and sampled noise, and the comparator decision boundary.
use super::*;
use crate::{outcome, Exit};
use zams_solve::adjoint::{AdjointTape, NoiseOptions, TransientNoise, TransientParameter};

fn agreement(a: f64, b: f64, what: &str) -> Result<f64> {
    let delta = if a == b { 0. } else { (a - b).abs() / b.abs() };
    if !delta.is_finite() || delta > 0.02 {
        return Err(
            Exit::Inconclusive.error(format!("{what} differs by more than 2% ({a:e}, {b:e})"))
        );
    }
    Ok(delta)
}

struct Estimate {
    noise: TransientNoise,
    gain: f64,
}

impl Estimate {
    fn sigma(&self) -> f64 {
        self.noise.sigma / self.gain.abs()
    }
}

fn on_meshes(
    sim: &mut zams_solve::Simulator,
    end: f64,
    evaluate: impl Fn(&AdjointTape) -> Result<Estimate>,
) -> Result<(Estimate, Estimate)> {
    let initial = sim.snapshot()?;
    let tape = AdjointTape::record_noise(sim, end)?;
    let coarse = evaluate(&tape)?;
    sim.restore(&initial)?;
    let fine = evaluate(&tape.refine_noise(sim)?)?;
    Ok((coarse, fine))
}

struct Trial<'a> {
    flags: &'a Flags,
    workers: usize,
    opts: NoiseOptions,
    stop: f64,
}

impl Trial<'_> {
    fn measure(
        &self,
        deck: &LoadedDeck,
        end: f64,
        source: Option<&str>,
    ) -> Result<(Estimate, Estimate)> {
        if !(end > 0. && end <= self.stop) {
            return Err("sample outside .tran interval".into());
        }
        let f = self.flags;
        let c = circuit(deck)?;
        let sampled_input = source.is_none() && f.contains_key("--comparator");
        let probe = required(
            f,
            if sampled_input {
                "--sample-probe"
            } else {
                "--probe"
            },
        )?;
        let (mut sim, _, _) = tranmatch::start(deck, c, self.workers)?;
        let opts = NoiseOptions {
            fmax: self.opts.fmax.or(Some(0.5 / sim.config.max_step)),
            ..self.opts
        };
        if !f.contains_key("--sample-phase") && source.is_none() {
            let (spec, trigger) = tranmatch::crossings(deck, &sim.circuit, probe, f)?;
            return on_meshes(&mut sim, end, |tape| {
                Ok(Estimate {
                    noise: tape.crossing_noise(&spec, trigger.as_ref(), opts)?,
                    gain: 1.,
                })
            });
        }
        let target = tranmatch::voltage_probe(deck, &sim.circuit, probe)?;
        let mut weights = vec![0.; sim.x.len()];
        for (n, w) in [(target.0, 1.), (target.1, -1.)] {
            if n != zams_solve::GROUND {
                weights[n.0] += w;
            }
        }
        on_meshes(&mut sim, end, |tape| {
            let gain = if let Some(source) = source {
                let mut rows = vec![vec![0.; weights.len()]; tape.samples().len()];
                rows.last_mut().unwrap().copy_from_slice(&weights);
                tape.stage_gradient(
                    &rows,
                    &[TransientParameter::Primitive(source.into())],
                    self.workers,
                )?[0]
                    .derivative
            } else {
                1.
            };
            if !gain.is_finite() || gain == 0. {
                return Err(Exit::Inconclusive.error("unresolved input gain"));
            }
            Ok(Estimate {
                noise: tape.terminal_noise(&weights, opts)?,
                gain,
            })
        })
    }

    fn kickback(&self, deck: &mut LoadedDeck, source: &str) -> Result<String> {
        let f = self.flags;
        let Some(clock) = f.get("--clock") else {
            return Ok(String::new());
        };
        let until = if f.contains_key("--next-sample") {
            scalar(f, "--next-sample")?
        } else {
            self.stop
        };
        if until > self.stop || until <= scalar(f, "--strobe")? {
            return Err("invalid next sample".into());
        }
        let c = circuit(deck)?;
        let (p, n) = tranmatch::voltage_probe(deck, &c, required(f, "--input")?)?;
        let branch = c.branch(source).ok_or("missing input voltage branch")?;
        let (mut active, _, _) = tranmatch::start(deck, c, self.workers)?;
        deck.base.hold_voltage(clock, scalar(f, "--held")?)?;
        let (mut held, _, _) = tranmatch::start(deck, circuit(deck)?, self.workers)?;
        let mut peak = 0f64;
        let mut residual = 0.;
        let mut charge = 0.;
        let mut last = active.x[branch.0] - held.x[branch.0];
        while active.time < until {
            let t = active.time;
            active.step(until)?;
            while held.time < active.time {
                held.step(active.time)?;
            }
            residual =
                (active.voltage(p) - active.voltage(n)) - (held.voltage(p) - held.voltage(n));
            peak = peak.max(residual.abs());
            let i = active.x[branch.0] - held.x[branch.0];
            charge += 0.5 * (i + last) * (active.time - t);
            last = i;
        }
        Ok(format!(
            r#","kickback_peak_v":{peak},"kickback_charge_c":{charge},"kickback_residual_v":{residual}"#
        ))
    }

    fn sample(&self, deck: &LoadedDeck, end: f64) -> Result<(TransientNoise, f64)> {
        let (coarse, fine) = self.measure(deck, end, None)?;
        Ok((fine.noise, agreement(coarse.sigma(), fine.sigma(), "mesh")?))
    }

    fn comparator(&self, mut deck: LoadedDeck) -> Result<()> {
        let f = self.flags;
        let source = deck.element_name(required(f, "--source")?)?.to_owned();
        let initial = deck
            .elements()
            .iter()
            .find(|e| e.kind == 'v' && e.name.eq_ignore_ascii_case(&source))
            .and_then(|e| crate::deck::dc_source_value(&e.args))
            .ok_or("comparator requires a DC voltage input")?;
        let strobe = scalar(f, "--strobe")?;
        let tau = scalar(f, "--regen-tau")?;
        if tau <= 0. || strobe + tau > self.stop || strobe + tau == strobe {
            return Err("need a second strobe one regeneration tau later".into());
        }
        let mut vin = initial;
        for _ in 0..16 {
            deck.set_dc_source(&source, vin)?;
            let (coarse, fine) = self.measure(&deck, strobe, Some(&source))?;
            let Estimate { noise: r, gain: g } = fine;
            if r.nominal.abs() <= 1e-8 && (r.nominal / g).abs() <= 1e-9 {
                let sigma = fine.sigma();
                let mesh = agreement(coarse.sigma(), sigma, "mesh")?;
                let (_, late) = self.measure(&deck, strobe + tau, Some(&source))?;
                let stability = agreement(late.sigma(), sigma, "regeneration strobes")?;
                let offset = vin
                    - f.get("--reference-v")
                        .map(|v| number("--reference-v", v))
                        .transpose()?
                        .unwrap_or(0.);
                let mut extra = String::new();
                if f.contains_key("--sample-phase") {
                    let sampled = self.sample(&deck, scalar(f, "--sample-phase")?)?;
                    write!(extra, r#","sample_sigma_v":{}"#, sampled.0.sigma)?;
                }
                extra.push_str(&self.kickback(&mut deck, &source)?);
                writeln!(
                    outcome::stdout(),
                    r#"{{{}"offset_v":{offset},"decision_voltage_v":{vin},"gain":{g},"input_sigma_v":{sigma},"output_sigma_v":{},"mesh_change":{mesh},"strobe_change":{stability}{extra}}}"#,
                    crate::JSON_V1_PREFIX,
                    r.sigma
                )?;
                return Ok(());
            }
            vin -= r.nominal / g;
            if !vin.is_finite() {
                break;
            }
        }
        Err(Exit::Inconclusive.error("comparator offset Newton iteration failed"))
    }
}

pub(super) fn run(deck: LoadedDeck, f: &Flags, workers: usize) -> Result<()> {
    crate::periodic::noise::validate_models(&deck)?;
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let opts = NoiseOptions {
        flicker: f.contains_key("--flicker"),
        fmax: f
            .get("--noise-fmax")
            .map(|v| number("--noise-fmax", v))
            .transpose()?,
    };
    let trial = Trial {
        flags: f,
        workers,
        opts,
        stop,
    };
    let has = |k: &str| f.contains_key(k);
    if has("--comparator") {
        // Input gain differentiates the DC source, including its startup bias.
        if deck.uic {
            return Err(
                "comparator input gain requires DC initialization and does not support UIC".into(),
            );
        }
        if has("--sample-phase") != has("--sample-probe") {
            return Err("select both --sample-phase and --sample-probe".into());
        }
        if has("--clock") != has("--input")
            || has("--clock") != has("--held")
            || has("--next-sample") && !has("--clock")
        {
            return Err("kickback requires --clock, --held and --input".into());
        }
        return trial.comparator(deck);
    }
    if has("--sample-phase")
        && f.keys().any(|k| {
            k.starts_with("--trigger")
                || matches!(
                    k.as_str(),
                    "--tdnoise" | "--threshold" | "--direction" | "--occurrence"
                )
        })
    {
        return Err("crossing options conflict with terminal sampling".into());
    }
    if !has("--trigger") && f.keys().any(|k| k.starts_with("--trigger-")) {
        return Err("trigger options require --trigger".into());
    }
    let sample = f
        .get("--sample-phase")
        .map(|s| number("--sample-phase", s))
        .transpose()?;
    let end = sample.unwrap_or(stop);
    let (b, mesh) = trial.sample(&deck, end)?;
    let key = if sample.is_some() {
        "sigma_v"
    } else {
        "jitter_s"
    };
    writeln!(
        outcome::stdout(),
        r#"{{{}"nominal":{},"{key}":{},"variance":{},"white_variance":{},"flicker_variance":{},"mesh_change":{mesh}}}"#,
        crate::JSON_V1_PREFIX,
        b.nominal,
        b.sigma,
        b.sigma * b.sigma,
        b.white_variance,
        b.flicker_variance
    )?;
    Ok(())
}
