//! Driven slow-time HB, with a common complex gain on the deck carrier.
mod iq;
mod linear;
mod metrics;
mod modulation;

use super::{hb, large_signal, required, Flags, LoadedDeck, Result, Table};
use crate::{expr::scalar, rf::EnvelopeCard};
use std::{f64::consts::TAU, io::Write};
use zams_solve::{AnalyticWaveform, Complex64 as Z, EnvelopeOptions, EnvelopeWork, Source};

pub(super) const FLAGS: &[&str] = &[
    "--fund",
    "--tones",
    "--fund2",
    "--f1",
    "--harmonics",
    "--dtau",
    "--adaptive",
    "--stop",
    "--min-step",
    "--max-step",
    "--atol",
    "--rtol",
    "--pwl",
    "--points",
    "--am",
    "--iq",
    "--pulse",
    "--probe",
    "--pin-dbm",
    "--rs",
    "--rl",
    "--report",
    "--skip",
    "--channel",
    "--max-evm",
    "--max-acpr",
];

pub(super) const HELP: &str = "Carrier envelopes: zams rf --engine envlp or zams hb --envelope
  --fund HZ --harmonics K    Carrier grid (also accepts .hb FUND K).
  --dtau SEC                 Uniform spacing (at least two periods), or initial adaptive step.
  --adaptive --stop SEC      Advance to the exact stop time with charge LTE control.
                             Defaults: dtau=2 carrier periods, min-step=1e-6*dtau,
                             max-step=16*dtau, atol=1e-15, rtol=1e-3.
  --min-step SEC --max-step SEC --atol X --rtol X   Override adaptive controls.
  --pwl 'T,G;T,G;...'        Real piecewise-linear gain, or --pwl @FILE (T,G rows).
                             Uniform PWL requires --points N. Adaptive steps land on corners.
  Spectre: NAME envlp fund=F harms=K stop=T [step=T minstep=T maxstep=T reltol=X abstol=X]
           selects adaptive mode with --engine envlp. CLI values override card parameters.
  --am DEPTH,FM[,DEG]             Gain 1 + DEPTH*sin(2*pi*FM*t + phase).
  --pulse TD,TR,TF,PW,PER              Repeating unit trapezoid with times in seconds.
  --iq 'I,Q;I,Q;...'         One complex gain per slow-time sample, starting at t=0.
                             --iq @FILE reads two comma-separated columns without a header.
PWL and IQ rows accept up to 64 KiB each, including any line ending.
Uniform AM, pulse and PWL take --points N. Use one modulation option.
The first gain sets the stationary carrier prehistory.
All deck SIN carriers share the gain I+jQ (unit sine becomes I*sin + Q*cos).
A two-port deck without a SIN drive uses port 1 at --pin-dbm P (default 0 dBm).
--rs and --rl override port impedances. --probe V(p[,n]) or I(branch) selects
the output (default port 2 voltage). Each time lists DC then peak cosine phasors
for harmonics 1..K in volts or amps. time_s is slow time in seconds.
  --report full|summary|am   Default full. Summary gives one row of modulation metrics per deck
                             point. Am lists input, output, gain and phase at each driven sample.
  --channel BW,OFFSET        Adjacent channel power (ACPR) in dBc. BW and OFFSET are in Hz and
                             must be multiples of 1/(N*dtau) for a power-of-two N samples.
                             A bin centered on a channel edge contributes half its power.
  --skip N                   Exclude the first N samples from every metric (default 0).
  --max-evm PCT --max-acpr DBC   Exit 1 above an RMS EVM or worst-side ACPR limit.
Metrics compare the probe's fundamental with the drive I+jQ on uniform samples. EVM removes
one fitted complex gain. Gain is in volts or amps per unit drive, with phase relative to a sine
carrier. am_am_db and am_pm_deg are peak-to-peak gain and phase variation. ACPR and 99 percent
occupied bandwidth treat the samples as one period, without a window or receive filter.
With --json, the summary contains envelope_metrics and limits appear in checks.";

enum Mesh {
    Uniform(f64),
    Adaptive(f64, EnvelopeOptions),
}

impl Mesh {
    fn read(flags: &Flags, fund: f64, card: Option<&EnvelopeCard>) -> Result<Self> {
        if !flags.contains_key("--adaptive") && card.is_none() {
            if ["--stop", "--min-step", "--max-step", "--atol", "--rtol"]
                .iter()
                .any(|s| flags.contains_key(*s))
            {
                return Err("envelope stop and step controls require --adaptive".into());
            }
            let dt = scalar(required(flags, "--dtau")?)?;
            if dt <= 0. || 0.5 / dt > fund / 4. {
                return Err("--dtau must span at least two carrier periods".into());
            }
            return Ok(Self::Uniform(dt));
        }
        if flags.contains_key("--points") || flags.contains_key("--iq") {
            return Err("--adaptive requires a continuous real gain and --stop; --points and --iq select uniform samples".into());
        }
        let option = |key: &str, default| -> Result<Option<f64>> {
            Ok(flags.get(key).map(|s| scalar(s)).transpose()?.or(default))
        };
        let stop =
            option("--stop", card.map(|c| c.stop))?.ok_or("adaptive envelope requires --stop")?;
        let max_step = option("--max-step", card.and_then(|c| c.max_step))?;
        let dt = option("--dtau", card.and_then(|c| c.step))?
            .unwrap_or((2. / fund).min(max_step.unwrap_or(f64::INFINITY)));
        Ok(Self::Adaptive(
            stop,
            EnvelopeOptions {
                initial_step: dt,
                // At a corner the first charge increment can be governed
                // entirely by atol. Allow six decades of step refinement.
                min_step: option("--min-step", card.and_then(|c| c.min_step))?.unwrap_or(dt * 1e-6),
                max_step: max_step.unwrap_or(16. * dt),
                atol: option("--atol", card.and_then(|c| c.atol))?.unwrap_or(1e-15),
                rtol: option("--rtol", card.and_then(|c| c.rtol))?.unwrap_or(1e-3),
            },
        ))
    }
}

pub(super) fn run(
    deck: &mut LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
    rows: &mut impl Write,
) -> Result<()> {
    let card = deck.rf.envlp.as_ref();
    if deck.rf.hb_autonomous
        || deck.rf.fund2.is_some()
        || flags.contains_key("--fund2")
        || flags.contains_key("--tones")
    {
        return Err("envelopes require a single driven carrier [hb_input reason=ToneCount]".into());
    }
    if let Some(card) = card {
        deck.rf.hb = Some(card.grid);
    }
    let (fund, k) = hb::prepare(deck, flags)?;
    // Flag conflicts are usage errors, so check them before the mesh values.
    let options = metrics::Options::read(flags)?;
    if options.is_some() && (flags.contains_key("--adaptive") || card.is_some()) {
        return Err(
            crate::Exit::Usage.error("envelope metrics require uniform samples, not --adaptive")
        );
    }
    let mesh = Mesh::read(flags, fund, card)?;
    let (dt, max_step) = match mesh {
        Mesh::Uniform(dt) => (dt, dt),
        Mesh::Adaptive(_, opt) => (opt.initial_step, opt.max_step),
    };
    let two_ports = deck.rf.analyzed_ports().len() == 2;
    if !two_ports
        && ["--rs", "--rl", "--pin-dbm"]
            .iter()
            .any(|s| flags.contains_key(*s))
    {
        return Err("port drive options require two analyzed RF ports".into());
    }
    for (port, key) in deck.rf.ports.iter_mut().zip(["--rs", "--rl"]) {
        if let Some(value) = flags.get(key) {
            port.z0 = scalar(value)?;
            if port.z0 <= 0. {
                return Err(format!("{key} must be positive").into());
            }
        }
    }
    let label = match flags.get("--probe") {
        Some(label) => label.to_ascii_lowercase(),
        None if two_ports => crate::rf::voltage_label(deck.rf.ports[1].pins.clone()),
        None => return Err("missing --probe".into()),
    };
    let mut b = deck.builder()?;
    let deck_carrier = deck.elements().iter().any(|e| {
        matches!(e.kind, 'i' | 'v') && e.args.iter().any(|s| s.eq_ignore_ascii_case("sin"))
    });
    if flags.contains_key("--pin-dbm") && deck_carrier {
        return Err("choose a deck SIN carrier or a port drive with --pin-dbm".into());
    }
    let port_drive = if two_ports && !deck_carrier {
        let port = &deck.rf.ports[0];
        let [p, n] = port.pins.each_ref().map(|s| b.node(s));
        let (_, _, peak) = large_signal::fixed_drive(flags, port.z0)?;
        let wave = AnalyticWaveform::parse("sin", &[0., peak / port.z0, fund], dt, dt)?;
        b.current(n, p, Source::Analytic(wave));
        Some((p, n, peak / port.z0))
    } else {
        None
    };
    let circuit = deck.finish_circuit(b)?;
    let (p, n) = hb::parse_signal(deck, &label)?.nodes(&circuit)?;
    circuit.set_osdi_workers(workers);
    let block_bytes = size_of::<Vec<Z>>() + size_of::<Z>() * circuit.initial().len();
    let bytes = (k + 1) * block_bytes + size_of::<zams_solve::HarmonicBalance>() + size_of::<Z>();
    let limit = (256 << 20) / bytes;
    let modulation = modulation::Drive::read(flags, max_step, limit)?;
    let (times, gains, trace, work) = if let Mesh::Adaptive(stop, opt) = mesh {
        let modulation::Drive::Real(source) = modulation else {
            return Err("--adaptive requires a real gain".into());
        };
        if opt.max_step > 0. && (stop / opt.max_step).ceil() >= limit as f64 {
            return Err("adaptive envelope trace exceeds 256 MiB even at maximum step".into());
        }
        let trace = circuit
            .hb_envelope_adaptive(fund, k, stop, &source, opt)
            .map_err(|mut cause| {
                if let zams_api::AmsError::ProtocolViolation(message) = &mut cause {
                    if message.starts_with("adaptive HB envelope LTE ") {
                        message.push_str(". Try decreasing --min-step or increasing --atol");
                    }
                }
                cause
            })?;
        let gains = trace
            .times
            .iter()
            .map(|&t| Z::new(source.value(t), 0.))
            .collect();
        (trace.times, gains, trace.points, Some(trace.work))
    } else {
        let gains = modulation.samples(flags, dt, limit)?;
        if let Some(options) = &options {
            options.check_record(gains.len(), dt)?;
        }
        let traits = circuit.traits();
        let (trace, work) = if !(traits.nl_charge || traits.nl_static || traits.osdi) {
            let (trace, work) = linear::solve(&circuit, fund, k, dt, &gains)?;
            (trace, Some(work))
        } else if let Some((real, angle)) = iq::real_gains(deck, &gains) {
            let (mut trace, work) = circuit.hb_envelope_with_work(fund, k, dt, &real)?;
            if angle != 0. {
                for frame in &mut trace {
                    iq::rotate(frame, angle);
                }
            }
            (trace, Some(work))
        } else {
            let initial = circuit
                .hb_envelope(fund, k, dt, &[gains[0].abs()])?
                .remove(0);
            let (bias, drive) = iq::forcing(deck, &circuit, port_drive)?;
            bias.set_osdi_workers(workers);
            (iq::solve(deck, &bias, &drive, initial, dt, &gains)?, None)
        };
        (
            (0..gains.len()).map(|i| i as f64 * dt).collect(),
            gains,
            trace,
            work,
        )
    };
    if let Some(EnvelopeWork {
        outer_steps,
        rejected_steps,
        hb_linear_solves,
    }) = work
    {
        writeln!(table.diagnostics, "envlp outer_steps={outer_steps} rejected_steps={rejected_steps} hb_linear_solves={hb_linear_solves}")?;
    }
    let resistances = deck.resistances(&circuit)?;
    let full = options
        .as_ref()
        .is_none_or(|o| o.report == metrics::Report::Full);
    if full {
        table.columns(
            [
                "time_s",
                "drive_i",
                "drive_q",
                "probe",
                "harmonic",
                "frequency_hz",
                "real",
                "imag",
                "amplitude",
                "phase_deg",
            ]
            .map(String::from),
        )?;
    }
    let probe = hb::quoted(&label, table.json);
    let mut first = true;
    let mut output = Vec::new();
    for ((frame, &gain), time) in trace.iter().zip(&gains).zip(times) {
        resistances.check_hb(frame)?;
        if options.is_some() {
            // A unit sine has the cosine phasor -j. Remove it to align with I+jQ.
            let z = hb::differential(&frame.harmonics[1], p, n) * 2.;
            output.push(Z::new(-z.im, z.re));
        }
        for (h, block) in frame.harmonics.iter().enumerate() {
            let z = hb::differential(block, p, n) * if h == 0 { 1. } else { 2. };
            let (amp, phase) = if h == 0 {
                (z.re, 0.)
            } else {
                (z.abs(), z.im.atan2(z.re).to_degrees())
            };
            if !amp.is_finite() {
                return Err("non-finite envelope readout".into());
            }
            if !full {
                continue;
            }
            let (open, close) = table.delimiters(first);
            writeln!(
                rows,
                "{open}{}{time},{},{},{probe},{h},{},{},{},{amp},{phase}{close}",
                table.prefix,
                gain.re,
                gain.im,
                h as f64 * fund,
                z.re,
                z.im
            )?;
            first = false;
        }
    }
    if let Some(options) = &options {
        options
            .measure(dt, &gains, &output)?
            .write(options, &probe, table, rows)?;
    }
    Ok(())
}
