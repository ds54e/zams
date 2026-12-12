//! Periodic shooting analyses on a SPICE transient deck.
pub(super) mod autonomous;
pub(crate) mod noise;
mod phase_noise;
use crate::{
    deck::{load_analysis_deck, LoadedDeck, Probe},
    devices::Extra,
    expr::scalar,
    parse_flags, Result,
};
use std::{collections::BTreeMap, path::Path};
use zams_solve::{
    floquet::{ForcedOrbit, NoiseReadout, Shooting},
    Circuit, Complex64, Config, Method, Node, Simulator, GROUND,
};

const HELP: &str = "zams pss --netlist FILE --period T --probe 'v(out)'
zams pss --autonomous --netlist FILE --probe 'v(out)' [--period GUESS] [--start SEC]
zams pss --autonomous --engine hb --netlist FILE --probe 'v(out)' --fund F --harmonics K [--cross-check]
HB returns one period starting at the positive cosine phase of the probe fundamental.
zams pac --netlist FILE --period T --probe 'v(out)' --frequency HZ [--source NAME] [--sideband K]
zams pnoise --netlist FILE --period T --probe 'v(out)' --frequency HZ [--readout average|sampled]

zams pnoise --autonomous --netlist FILE --probe 'v(out)' --frequency DF[,DF...] [--top-k K]
Autonomous PNoise reports SSB L(DF) in dBc/Hz at offsets in Hz, and full-band
one-period RMS jitter sigma_dT = sqrt(c*T) in seconds. Devices are ranked by
their contributions to the integrated period variance (default K=5). coverage
is the fraction of attributed variance shown. others_variance_s2 sums omitted
devices (the full variance for totals alone). Zero variance has full coverage.
Use --top-k 0 for totals alone. Nonzero diode KF or evaluated colored OSDI
noise is an error. Startup options are the same as for autonomous PSS.

For autonomous HB PNoise, add --engine hb and supply --fund HZ (or --period T)
and --harmonics K, or use an autonomous HB card. --frequency accepts a list
of offsets. --start/--stop select an offset sweep in this mode. --jitter-band
LO,HI sets the RMS timing jitter integration limits in Hz (default offset span).
--sens Vtune,Vdd adds signed df0/dp in Hz/V for tuning and supply voltages.
HB returns totals and rejects models declaring colored noise, even at zero power.

Use --osdi FILE to load a native model library, --parasitics FILE for extracted RC,
and --typed-vams FILE [--top MODULE] for a typed current law.

Autonomous PSS finds a rising mid-swing crossing before the .tran stop time,
then solves for the period using TR-BDF2. --start skips a startup prefix.
A --period guess guides startup sampling and is refined from measured cycles.
The waveform is CSV on stdout. Frequency, peak-to-peak swing and amplitude
(half the swing, in probe units) are on stderr.

For forced analyses use a smooth forced circuit, a .tran mesh, and --method be|trbdf2 (default TR-BDF2
unless the deck specifies a method). --start SEC advances the initial strobe past
startup. --max-newton N limits shooting corrections (default 10). PAC uses deck
AC phasors or a named unit source. The output sideband is HZ + K/T. PNoise uses
thermal, diode and BJT shot, and typed white OSDI sources. Sampled output folds to [0, 1/(2T)].
For native T and O lines, forced time-average PNoise uses single-tone HB at 1/T.
The HB card sets the order (default 9). --top-k ranks device/sideband pairs.";

fn node(c: &Circuit, name: &str) -> Result<Node> {
    c.probe_node(name)
        .ok_or_else(|| format!("unknown periodic analysis node {name}").into())
}

pub(super) struct PacDrive {
    pub rhs: Vec<Complex64>,
    pub active_sources: usize,
    // Reference amplitude when exactly one source is active.
    pub reference_magnitude: f64,
}

pub(super) fn drive(
    deck: &LoadedDeck,
    circuit: &Circuit,
    dim: usize,
    source: Option<&str>,
) -> Result<PacDrive> {
    let mut rhs = vec![Complex64::default(); dim];
    let selected = source.map(|s| deck.name(s));
    let mut found = false;
    let mut active = 0;
    let mut magnitude = 0.;
    let mut stamp = |name: &str, pins: &[String], is_voltage: bool, ac: Complex64| -> Result<()> {
        if selected.is_some_and(|s| !s.eq_ignore_ascii_case(name)) {
            return Ok(());
        }
        found = true;
        let amplitude = if selected.is_some() {
            Complex64::new(1., 0.)
        } else if deck.rf.pac_sources.is_empty() {
            ac
        } else {
            deck.rf.pac_sources.get(name).copied().unwrap_or_default()
        };
        if amplitude == Complex64::default() {
            return Ok(());
        }
        active += 1;
        magnitude = amplitude.abs();
        let (p, n) = if is_voltage {
            (
                circuit
                    .branch(name)
                    .ok_or("missing voltage source branch")?,
                GROUND,
            )
        } else {
            (node(circuit, &pins[1])?, node(circuit, &pins[0])?)
        };
        if p != GROUND {
            rhs[p.0] += amplitude;
        }
        if n != GROUND {
            rhs[n.0] -= amplitude;
        }
        Ok(())
    };
    for e in deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'v' | 'i'))
    {
        stamp(&e.name, &e.nodes, e.kind == 'v', e.ac.unwrap_or_default())?;
    }
    for (e, _) in &deck.extra {
        if let Extra::FileSource {
            name,
            pins,
            voltage,
            ac,
            ..
        } = e
        {
            stamp(name, pins, *voltage, *ac)?;
        }
    }
    if selected.is_some() && !found {
        return Err("unknown independent PAC source".into());
    }
    Ok(PacDrive {
        rhs,
        active_sources: active,
        reference_magnitude: magnitude,
    })
}

pub(super) fn run(cmd: &str, args: Vec<String>) -> Result<()> {
    let mut allowed = vec![
        "--netlist",
        "--typed-vams",
        "--top",
        "--osdi",
        "--parasitics",
        "--period",
        "--probe",
        "--method",
        "--start",
        "--max-newton",
    ];
    if matches!(cmd, "pss" | "pnoise") {
        allowed.extend([
            "--autonomous",
            "--engine",
            "--fund",
            "--harmonics",
            "--cross-check",
            "--initial-amplitude",
            "--threads",
        ]);
    }
    if cmd != "pss" {
        allowed.push("--frequency");
    }
    if cmd == "pac" {
        allowed.extend(["--source", "--sideband"]);
    }
    if cmd == "pnoise" {
        allowed.extend([
            "--readout",
            "--top-k",
            "--jitter-band",
            "--sens",
            "--format",
            "--stop",
            "--points",
            "--scale",
        ]);
    }
    let Some(mut flags) = parse_flags(args, &allowed)? else {
        println!("{HELP}");
        return Ok(());
    };
    let get = |k: &str| flags.get(k).ok_or_else(|| format!("missing {k}"));
    match flags.get("--engine").map(String::as_str) {
        Some("hb") if flags.contains_key("--autonomous") => {
            if flags.contains_key("--readout") {
                return Err("--readout is only supported for forced PNoise".into());
            }
            if ["--method", "--max-newton"]
                .iter()
                .any(|k| flags.contains_key(*k))
                || (cmd == "pss" && flags.contains_key("--start"))
            {
                return Err("autonomous HB does not take shooting startup options".into());
            }
            if cmd == "pnoise" {
                crate::analysis::hb::period_estimate(&mut flags)?;
                return crate::analysis::hb_pnoise(flags);
            }
            let deck = load_analysis_deck(Path::new(get("--netlist")?), &flags, false)?;
            return crate::analysis::hb::pss(&deck, flags);
        }
        Some("hb") => return Err("--engine hb requires --autonomous".into()),
        None | Some("shooting") => (),
        _ => return Err("--engine requires hb or shooting".into()),
    }
    if [
        "--jitter-band",
        "--sens",
        "--format",
        "--stop",
        "--points",
        "--scale",
        "--cross-check",
        "--initial-amplitude",
        "--fund",
        "--harmonics",
        "--threads",
    ]
    .iter()
    .any(|k| flags.contains_key(*k))
    {
        return Err("harmonic balance options require --autonomous --engine hb".into());
    }
    if flags.contains_key("--autonomous") {
        let options = autonomous::Options::parse(&flags)?;
        if cmd == "pnoise" {
            return phase_noise::run(&flags, &options, std::io::stdout().lock());
        }
        let deck = load_analysis_deck(Path::new(get("--netlist")?), &flags, false)?;
        let (orbit, output) = options.shoot(&deck)?;
        let swing = autonomous::swing(&orbit, output);
        eprintln!(
            "period_s={:.15e} f0_hz={:.15e} swing_pp={swing:.15e} amplitude={:.15e} newton_iterations={} scaled_closure={:.8e}",
            orbit.period, orbit.period.recip(), swing / 2., orbit.newton_iterations, orbit.closure_error
        );
        println!("time_s,{}", options.probe);
        for (t, x) in orbit.samples() {
            println!("{t:.15e},{:.15e}", x[output.0]);
        }
        return Ok(());
    }
    let period = forced_period(get("--period")?)?;
    let start = autonomous::start(&flags)?;
    let mut deck = load_analysis_deck(Path::new(get("--netlist")?), &flags, cmd == "pnoise")?;
    if cmd == "pnoise" && deck.elements().iter().any(|e| matches!(e.kind, 'o' | 't')) {
        if flags.get("--readout").is_some_and(|mode| mode != "average") {
            return Err("native-line PNoise supports the time-average HB readout".into());
        }
        if start != 0.
            || ["--method", "--max-newton"]
                .iter()
                .any(|k| flags.contains_key(*k))
        {
            return Err("native-line PNoise uses HB and cannot apply shooting options".into());
        }
        get("--frequency")?;
        deck.rf.hb_readouts.remove("hbnoise");
        deck.line_domain = crate::mtline::Domain::Frequency;
        return crate::analysis::line_pnoise(&deck, flags, period);
    }
    if flags.contains_key("--top-k") {
        return Err("--top-k requires autonomous or native-line PNoise".into());
    }
    let config = forced_config(&deck, period, &flags)?;
    let (circuit, typed_noise) = if cmd == "pnoise" {
        deck.noise_circuit()?
    } else {
        (deck.circuit()?, None)
    };
    let resistances = deck.resistances(&circuit)?;
    let mut sim = resistances.start(circuit, config, vec![])?;
    resistances.advance(&mut sim, start)?;
    let probe = Probe::parse(get("--probe")?)?;
    let output = deck.resolve(&probe, &sim.circuit)?;
    if output == GROUND {
        return Err("periodic analysis requires a non-ground probe".into());
    }
    let orbit = shoot(&sim, period, &flags, &resistances)?;
    eprintln!(
        "newton_iterations={} scaled_closure={:.8e}",
        orbit.newton_iterations(),
        orbit.closure_error()
    );
    if cmd == "pss" {
        println!("time_s,{probe}");
        for (t, x) in orbit.samples() {
            println!("{t:.15e},{:.15e}", x[output.0]);
        }
    } else {
        let hz = scalar(get("--frequency")?)?;
        if cmd == "pac" {
            let k = flags
                .get("--sideband")
                .map_or(Ok(0), |s| s.parse::<i32>())?;
            let drive = drive(
                &deck,
                &sim.circuit,
                sim.x.len(),
                flags.get("--source").map(String::as_str),
            )?;
            let response = orbit.pac(hz, &drive.rhs, output, k)?;
            println!("input_hz,sideband,output_hz,real,imag,strobe_real,strobe_imag");
            println!(
                "{hz:.15e},{k},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e}",
                hz + f64::from(k) / period,
                response.sideband.re,
                response.sideband.im,
                response.strobe.re,
                response.strobe.im
            );
        } else {
            let readout = match flags.get("--readout").map(String::as_str) {
                None | Some("average") => NoiseReadout::TimeAverage,
                Some("sampled") => NoiseReadout::Sampled,
                _ => return Err("PNoise readout must be average or sampled".into()),
            };
            noise::validate(&deck)?;
            let mut models = noise::load(&deck, &mut sim.circuit, typed_noise)?;
            let psd = orbit.pnoise(hz, output, readout, |t, x| {
                noise::at(&mut models, &sim.circuit, t, x)
            })?;
            println!("frequency_hz,output_psd");
            println!("{hz:.15e},{psd:.15e}");
        }
    }
    Ok(())
}

pub(super) fn forced_period(value: &str) -> Result<f64> {
    let period = scalar(value)?;
    if !period.is_finite() || period <= 0. {
        return Err("period must be positive and finite".into());
    }
    Ok(period)
}

pub(super) fn forced_config(
    deck: &LoadedDeck,
    period: f64,
    flags: &BTreeMap<String, String>,
) -> Result<Config> {
    let mut config = deck.transient_config()?;
    let method = flags.get("--method").or_else(|| deck.options.get("method"));
    config.method = match method.map(|m| m.to_ascii_lowercase()).as_deref() {
        None | Some("trbdf2") => Method::TrBdf2,
        Some("be") => Method::BackwardEuler,
        _ => return Err("forced shooting supports --method be or trbdf2".into()),
    };
    config.adaptive = false;
    config.max_step = config.max_step.min(period / 32.);
    config.initial_step = config.max_step;
    Ok(config)
}

pub(super) fn shoot(
    sim: &Simulator,
    period: f64,
    flags: &BTreeMap<String, String>,
    resistances: &crate::devices::resistance::Resistances,
) -> Result<ForcedOrbit> {
    let orbit = ForcedOrbit::shoot(
        sim,
        Shooting {
            period,
            max_newton: flags.get("--max-newton").map_or(Ok(10), |s| s.parse())?,
            atol: 1e-9,
            rtol: 1e-7,
        },
    )?;
    resistances.check_orbit(orbit.samples())?;
    Ok(orbit)
}
