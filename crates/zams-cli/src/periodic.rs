//! Periodic shooting analyses on a SPICE transient deck.
use std::io::Write as _;
pub(super) mod autonomous;
mod hybrid;
pub(crate) mod noise;
mod phase_noise;
use crate::probe_core::voltage_difference;
use crate::{
    deck::{load_deck, load_forced_deck, load_transient_deck, LoadedDeck},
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
zams pss --poincare --netlist FILE --period T [--probe 'v(out)' | --power-breakdown]
  Use a fixed BE or TR-BDF2 .tran mesh. Both grids must pass Floquet stability.
  For autonomous operation use --section INDEX,high or INDEX,low (zero-based
  switch index). T estimates the period. Search up to 4T for each landing.
  --power-breakdown reports signed electrical cycle energy (CSV or --json).
zams pss [--pnoise] --autonomous --poincare --netlist FILE --period GUESS [--section INDEX,high]
  Default section 0,high. Use --threshold-noise S1=VRMS@BWHZ,... for independent
  samples. PSS reports guard sensitivities without --probe. PNoise takes --frequency DF[,DF...].
  With threshold noise, sigma_dT_s includes independent samples at each end
  of the selected period. diffusion_s describes long-term timing variance.
zams pss --autonomous --netlist FILE --probe 'v(out)' [--period GUESS] [--start SEC]
zams pss --autonomous --engine hb --netlist FILE --probe 'v(out)' --fund F --harmonics K [--cross-check]
  Add --vswr S --load-port P --points N or --inject P,N --inject-amps A --inject-hz F
  for a load sweep or a weak fundamental injection spectrum.
HB returns one period starting at the positive cosine phase of the probe fundamental.
zams pss --pac --netlist FILE --period T --probe 'v(out)' --frequency HZ [--source NAME] [--sideband K]
zams pss --pnoise --netlist FILE --period T --probe 'v(out)' --frequency HZ[,HZ...] [--readout average|sampled]
  Sampled readout requires bandwidth limiting before sampling. Direct white noise
  feedthrough gives an unbounded alias sum. Use average for the unfolded spectrum.
  --flicker includes cyclostationary 1/f noise from diode KF, typed flicker_noise
  and pinned PSP103 (swgeo=1). Avoid frequencies that translate to DC.
  SPICE .pnoise V(out) LIN|DEC|OCT count start stop flicker=yes or Spectre
  pn (out 0) pnoise freq=HZ flicker=yes supplies the probe and frequencies.

For forced nport PSS, PAC and average PNoise the HB order is --harmonics K,
the .hb card order or 9. Shooting options are unavailable. The omitted drive
RMS must be at most 1% of its AC RMS.
All three commands accept --format csv | --json and --threads 1..256.
For autonomous PSS or PNoise, --engine hb selects harmonic balance.
Use --fund-band LO,HI to set the search band in Hz and --resonator Lm,Rm,Cm
to name the series motional elements across the voltage probe.

zams pss --pnoise --autonomous --netlist FILE --probe 'v(out)' --frequency DF[,DF...] [--top-k K]
Autonomous PNoise reports SSB L(DF) in dBc/Hz at offsets in Hz and estimates
one-period RMS jitter sigma_dT in seconds (sqrt(c*T) without threshold noise).
Smooth shooting and HB use zero-offset phase sensitivity. Both warn about bias
filtering and jitter error above the slowest transverse decay rate. Devices are ranked by
their contributions to the integrated period variance (default K=5). coverage
is the fraction of attributed variance shown. others_variance_s2 sums omitted
devices (the full variance for totals alone). Zero variance has full coverage.
Use --top-k 0 for totals alone. These diffusion results require white noise.
Use --group-by instance|subckt|net for white autonomous shooting or forced HB PNoise.
With --flicker both engines report linearized SSB and one-sided phase_psd
and flicker_phase_psd in rad^2/Hz at positive offsets. HB also supports
jitter and rankings with flicker. Startup options follow autonomous PSS.

For autonomous HB PNoise, add --engine hb and supply --fund HZ (or --period T)
and --harmonics K, or use an autonomous HB card. --frequency accepts a list
of offsets. --start/--stop select an offset sweep in this mode. --jitter-band
LO,HI sets the RMS timing jitter integration limits in Hz (default offset span).
--sens Vtune,Vdd adds signed df0/dp in Hz/V for tuning and supply voltages.
HB defaults to totals. Use --top-k K to rank white and flicker sidebands.
--flicker includes declared colored sources. Flicker jitter requires LO > 0.
--allan TAU,... reports Allan deviation for averaging times of at least ten periods.
--ppv-out FILE exports the HB timing adjoint. --band LO,HI sets the search band in Hz.

Use --osdi FILE to load a native model library, --parasitics FILE for extracted RC,
and --typed-vams FILE [--top MODULE] for a typed current law.

Autonomous PSS finds a rising mid-swing crossing before the .tran stop time,
then solves for the period using TR-BDF2. --start skips a startup prefix.
A --period guess guides startup sampling and is refined from measured cycles.
The .tran maximum step sizes the refined mesh (at least 256 intervals).
Shooting rejects growing transverse Floquet modes.
The waveform defaults to CSV on stdout. Frequency, peak-to-peak swing and amplitude
(half the swing, in probe units) are on stderr.

Forced probes accept v(p), v(p,n) or i(branch).
PAC automatically uses event shooting for discrete switches. --poincare selects
it explicitly. error_estimate is the absolute complex change under mesh refinement.
Driven PSS requires smooth forcing unless --poincare is selected.
Driven PNoise does not support S/W switches. Use a clock-controlled behavioral
resistor and resolve the shortest RC time constant in .tran. Event PNoise is
available only for autonomous oscillators.
Use a .tran mesh and --method be|trbdf2 (default TR-BDF2
unless the deck specifies a method). --start SEC advances the initial strobe past
startup. --max-newton N limits shooting corrections (default 10).
PAC --source NAME applies a unit phasor to that source alone. RF ports use
open-circuit volts, as in HB PXF. A matched load sees half the voltage (-6.02 dB).
Spectre ports accept pacmag in open-circuit volts and pacphase in degrees.
Without --source, any Spectre PAC declaration (even pacmag=0) selects PAC phasors
for the entire deck. Only decks without PAC declarations use AC phasors.
At least one drive must be nonzero.
The output sideband is HZ + K/T. PNoise uses
thermal, diode and BJT shot, and typed white OSDI sources. Sampled output folds to [0, 1/(2T)].
For T, O, W and Spectre mtline devices, forced time-average PNoise uses single-tone HB at 1/T.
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

// An independent inductor current can be translated or rescaled without
// changing other device laws. Exclude coupled windings, current controls
// and initial conditions, which would need the same transformation.
pub(super) fn independent_tank(deck: &LoadedDeck) -> bool {
    deck.extra.is_empty()
        && deck.typed.is_empty()
        && deck.ic.is_empty()
        && deck.elements().iter().all(|e| match e.kind {
            'r' | 'c' | 'i' | 'v' => true,
            'l' => e.args.len() == 1,
            _ => false,
        })
}

fn center_currents(deck: &LoadedDeck, sim: &mut Simulator, output: Node) -> Result<f64> {
    if !independent_tank(deck) {
        return Ok(0.);
    }
    let mut offset = 0.;
    let mut centered = None;
    for e in deck.elements().iter().filter(|e| e.kind == 'l') {
        let branch = sim
            .circuit
            .branch(&e.name)
            .ok_or("missing inductor branch")?;
        let bias = sim.x[branch.0];
        if bias == 0. {
            continue;
        }
        // Solve for ripple current. L di/dt is unchanged, and the parallel
        // DC source restores the bias in KCL without differencing large
        // fluxes on every shooting step.
        if centered.is_none() {
            centered = Some(deck.builder()?);
        }
        let b = centered.as_mut().unwrap();
        let p = b.node(&e.nodes[0]);
        let n = b.node(&e.nodes[1]);
        b.current(p, n, zams_solve::Source::Dc(bias));
        if output == branch {
            offset = bias;
        }
    }
    if let Some(b) = centered {
        *sim = Simulator::new(deck.finish_circuit(b)?, sim.config.clone(), vec![], true)?;
    }
    Ok(offset)
}

// On a driven orbit an ideal DC voltage constraint also fixes the voltage
// in the homogeneous variational equations. Eliminate it from load laws
// only for this analysis, and keep every possible small-signal drive live.
pub(super) fn bind_fixed_load_controls(
    deck: &mut LoadedDeck,
    flags: &BTreeMap<String, String>,
) -> Result<()> {
    use crate::front::is_spice_ground;

    if deck.extra.is_empty() {
        return Ok(());
    }
    let Ok(drives) = flags
        .get("--source")
        .into_iter()
        .chain(
            deck.rf
                .hb_readouts
                .values()
                .filter_map(|c| c.source.as_ref()),
        )
        .map(|s| deck.element_name(s))
        .collect::<Result<Vec<_>>>()
    else {
        // Let the selected readout diagnose any unresolved source name.
        return Ok(());
    };
    let mut fixed = BTreeMap::new();
    for e in deck.elements().iter().filter(|e| e.kind == 'v') {
        if drives.iter().any(|name| e.name.eq_ignore_ascii_case(name))
            || e.ac.unwrap_or_default() != Complex64::default()
            || deck.rf.pac_sources.contains_key(&e.name)
        {
            continue;
        }
        let Some(dc) = crate::deck::dc_source_value(&e.args) else {
            continue;
        };
        let [p, n] = e.nodes.as_slice() else { continue };
        if is_spice_ground(n) {
            fixed.insert(p.clone(), dc);
        } else if is_spice_ground(p) {
            fixed.insert(n.clone(), -dc);
        }
    }
    if fixed.is_empty() {
        return Ok(());
    }
    let voltage = |name: &str| {
        if is_spice_ground(name) {
            Some(0.)
        } else {
            fixed.get(name).copied()
        }
    };
    for (device, _) in &mut deck.extra {
        device.bind_fixed_load(voltage)?;
    }
    Ok(())
}

pub(super) const UNKNOWN_SOURCE: &str = "unknown independent PAC source";

pub(super) fn drive(
    analysis: &str,
    deck: &LoadedDeck,
    circuit: &Circuit,
    dim: usize,
    source: Option<&str>,
) -> Result<PacDrive> {
    let mut rhs = vec![Complex64::default(); dim];
    let selected = source.map(|s| deck.element_name(s)).transpose()?;
    let mut found = false;
    let mut active = 0;
    let mut magnitude = 0.;
    enum Drive {
        Voltage,
        Current,
        Port(f64),
    }
    let mut stamp = |name: &str, pins: &[String], kind: Drive, ac: Complex64| -> Result<()> {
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
                * deck.current_multiplier(name).unwrap_or(1.)
        };
        if amplitude == Complex64::default() {
            return Ok(());
        }
        active += 1;
        magnitude = amplitude.abs();
        let (p, n, injection) = match kind {
            Drive::Voltage => (
                circuit
                    .branch(name)
                    .ok_or("missing voltage source branch")?,
                GROUND,
                amplitude,
            ),
            Drive::Current => (
                node(circuit, &pins[1])?,
                node(circuit, &pins[0])?,
                amplitude,
            ),
            // Match XF/PXF: the reference is the open-circuit voltage.
            // The port already stamps its parallel conductance.
            Drive::Port(z0) => (
                node(circuit, &pins[0])?,
                node(circuit, &pins[1])?,
                amplitude * z0.recip(),
            ),
        };
        if p != GROUND {
            rhs[p.0] += injection;
        }
        if n != GROUND {
            rhs[n.0] -= injection;
        }
        Ok(())
    };
    for e in deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'v' | 'i'))
    {
        let kind = if e.kind == 'v' {
            Drive::Voltage
        } else {
            Drive::Current
        };
        stamp(&e.name, &e.nodes, kind, e.ac.unwrap_or_default())?;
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
            let kind = if *voltage {
                Drive::Voltage
            } else {
                Drive::Current
            };
            stamp(name, pins, kind, *ac)?;
        }
    }
    for port in &deck.rf.ports {
        // Voltage-source ports have a named branch behind the termination.
        let kind = if port.source_ac.is_some() {
            Drive::Voltage
        } else {
            Drive::Port(port.z0)
        };
        stamp(&port.name, &port.pins, kind, port.ac_phasor())?;
    }
    if selected.is_some() && !found {
        return Err(UNKNOWN_SOURCE.into());
    }
    if active == 0 {
        let hint = if deck.rf.pac_sources.is_empty() {
            ""
        } else {
            ". Spectre PAC declarations override AC drives. Set a nonzero pacmag."
        };
        return Err(
            format!("{analysis} requires a nonzero AC drive or --source NAME{hint}").into(),
        );
    }
    Ok(PacDrive {
        rhs,
        active_sources: active,
        reference_magnitude: magnitude,
    })
}

pub(super) fn require_dc_start(deck: &LoadedDeck, cmd: &str) -> Result<()> {
    if deck.uic {
        return Err(format!("{cmd} requires DC initialization and does not support UIC").into());
    }
    Ok(())
}

pub(super) fn run(cmd: &str, args: Vec<String>) -> Result<()> {
    let mut allowed = vec![
        "--netlist",
        "--format",
        "--threads",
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
            "--poincare",
            "--threshold-noise",
            "--section",
            "--engine",
            "--fund",
            "--fund-band",
            "--resonator",
            "--harmonics",
            "--cross-check",
            "--ppv-out",
            "--band",
            "--initial-amplitude",
        ]);
    }
    if cmd == "pss" {
        allowed.extend([
            "--power-breakdown",
            "--vswr",
            "--load-port",
            "--points",
            "--inject",
            "--inject-amps",
            "--inject-hz",
        ]);
    }
    if cmd != "pss" {
        allowed.push("--frequency");
    }
    if cmd == "pac" {
        allowed.extend([
            "--poincare",
            "--source",
            "--sideband",
            "--harmonics",
            "--engine",
        ]);
    }
    if cmd == "pnoise" {
        allowed.extend([
            "--readout",
            "--flicker",
            "--top-k",
            "--group-by",
            "--jitter-band",
            "--allan",
            "--sens",
            "--stop",
            "--points",
            "--scale",
        ]);
    }
    let Some(mut flags) = parse_flags(args, &allowed)? else {
        writeln!(
            crate::outcome::stdout(),
            "Usage: zams {} --netlist FILE [OPTIONS]\n\n{HELP}",
            crate::help::invocation(cmd)
        )?;
        return Ok(());
    };
    crate::analysis::groups::validate(&flags)?;
    if flags.contains_key("--group-by")
        && (flags.get("--engine").is_some_and(|s| s == "hb") == flags.contains_key("--autonomous"))
    {
        return Err(crate::outcome::input(
            "--group-by unsupported for forced shooting or autonomous HB PNoise",
        ));
    }
    let get = |k: &str| flags.get(k).ok_or_else(|| format!("missing {k}"));
    let auto = flags.contains_key("--autonomous");
    if cmd == "pnoise" && !auto && flags.contains_key("--poincare") {
        return Err("driven PNoise does not support event shooting. Omit --poincare and model S/W switches with clock-controlled behavioral resistors".into());
    }
    let hybrid = auto && flags.contains_key("--poincare");
    if (flags.contains_key("--threshold-noise")
        || cmd == "pnoise" && flags.contains_key("--poincare"))
        && (!hybrid || flags.contains_key("--power-breakdown"))
    {
        return Err("threshold noise and event PNoise require --autonomous --poincare without --power-breakdown".into());
    }
    if cmd == "pss"
        && [
            "--vswr",
            "--load-port",
            "--points",
            "--inject",
            "--inject-amps",
            "--inject-hz",
        ]
        .iter()
        .any(|k| flags.contains_key(*k))
        && (!auto || flags.get("--engine").is_none_or(|s| s != "hb"))
    {
        return Err("load and injection options require --autonomous --engine hb".into());
    }
    if (cmd == "pss" || cmd == "pnoise")
        && (flags.contains_key("--poincare") || flags.contains_key("--power-breakdown"))
    {
        return event_pss(&flags, cmd == "pnoise");
    }
    if flags.contains_key("--section") {
        return Err("--section requires --poincare".into());
    }
    match flags.get("--engine").map(String::as_str) {
        Some("hb") if flags.contains_key("--autonomous") || cmd == "pnoise" => {
            if flags.contains_key("--readout")
                && (flags.contains_key("--autonomous") || flags["--readout"] != "average")
            {
                return Err("HB supports only forced average PNoise readout".into());
            }
            if ["--method", "--max-newton"]
                .iter()
                .any(|k| flags.contains_key(*k))
                || (cmd == "pss" && flags.contains_key("--start"))
            {
                return Err("HB does not take shooting startup options".into());
            }
            if cmd == "pnoise" {
                crate::analysis::hb::period_estimate(&mut flags)?;
                return crate::analysis::hb_pnoise(flags);
            }
            let out = crate::result_output()?;
            let deck = load_deck(Path::new(get("--netlist")?), &flags)
                .map_err(crate::outcome::input_source)?;
            crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
            return crate::analysis::hb::pss(&deck, flags, out);
        }
        Some("hb") if cmd == "pss" && !flags.contains_key("--period") => {
            return Err("pss --engine hb requires --autonomous or a forced nport --period".into());
        }
        Some("hb") => (),
        None | Some("shooting") => (),
        _ => return Err("--engine requires hb or shooting".into()),
    }
    if [
        "--jitter-band",
        "--ppv-out",
        "--allan",
        "--band",
        "--sens",
        "--stop",
        "--points",
        "--scale",
        "--cross-check",
        "--initial-amplitude",
        "--fund",
        "--fund-band",
        "--resonator",
    ]
    .iter()
    .any(|k| flags.contains_key(*k))
        || (auto && flags.contains_key("--harmonics"))
    {
        if flags.get("--engine").is_some_and(|s| s == "hb") {
            return Err(
                "these harmonic balance options require --autonomous with --engine hb".into(),
            );
        }
        return Err("harmonic balance options require --engine hb".into());
    }
    let out = crate::result_output()?;
    if flags.contains_key("--autonomous") {
        if cmd == "pnoise" {
            return phase_noise::run(&flags, out);
        }
        let options = autonomous::Options::parse(&flags)?;
        let deck = load_transient_deck(Path::new(get("--netlist")?), &flags)
            .map_err(crate::outcome::input_source)?;
        require_dc_start(&deck, cmd)?;
        options.validated_stop(&deck)?;
        crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
        crate::outcome::phase(crate::Exit::Exec);
        let (orbit, output) = options.shoot(&deck)?;
        let swing = autonomous::swing(&orbit, output);
        writeln!(std::io::stderr(),
            "period_s={:.15e} f0_hz={:.15e} swing_pp={swing:.15e} amplitude={:.15e} newton_iterations={} scaled_closure={:.8e} crossings={} probe_hz={:.15e}",
            orbit.period, orbit.period.recip(), swing / 2., orbit.newton_iterations, orbit.closure_error,
            orbit.crossings, orbit.period.recip() * orbit.probe_harmonic as f64
        )?;
        return write_pss(
            out,
            &flags,
            options.probe.to_string(),
            orbit.samples().map(|(t, x)| (t, x[output.0])),
        );
    }
    let period = forced_period(get("--period")?)?;
    let start = autonomous::start(&flags)?;
    let mut deck = load_forced_deck(Path::new(get("--netlist")?), &flags, cmd)
        .map_err(crate::outcome::input_source)?;
    require_dc_start(&deck, cmd)?;
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
    bind_fixed_load_controls(&mut deck, &flags)?;
    if !deck.nports.is_empty() {
        let k = deck.rf.hb.map_or(9, |(_, k)| k);
        flags
            .entry("--harmonics".into())
            .or_insert_with(|| k.to_string());
    } else if flags.contains_key("--harmonics") || flags.get("--engine").is_some_and(|s| s == "hb")
    {
        return Err("forced --harmonics requires nport or --engine hb --autonomous".into());
    }
    let get = |k: &str| flags.get(k).ok_or_else(|| format!("missing {k}"));
    let card = deck.rf.hb_readouts.get("pnoise");
    let flicker = cmd == "pnoise" && noise::flicker(&deck, &flags, "pnoise", false)?;
    if cmd == "pnoise"
        && (!deck.rf.lines.is_empty()
            || deck.elements().iter().any(|e| matches!(e.kind, 'o' | 't')))
    {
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
        crate::analysis::promote_pnoise_card(&mut deck);
        deck.line_domain = crate::mtline::Domain::Frequency;
        deck.base.frequency_lines = true;
        return crate::analysis::line_pnoise(&deck, flags, period, out);
    }
    if flags.contains_key("--top-k") && !flicker {
        return Err("--top-k requires autonomous or native-line PNoise".into());
    }
    let mut config = forced_config(&deck, period, &flags)?;
    config.osdi_workers = shooting_workers(&flags)?;
    let options = forced_options(&config, period, &flags)?;
    let (circuit, typed_noise) = if cmd == "pnoise" {
        deck.noise_circuit().map_err(crate::outcome::input)?
    } else {
        (deck.circuit().map_err(crate::outcome::input)?, None)
    };
    let resistances = deck.resistances(&circuit)?;
    let mut sim = resistances
        .start(circuit, config, vec![])
        .map_err(crate::outcome::execution)?;
    let probe = flags
        .get("--probe")
        .or_else(|| {
            card.filter(|_| cmd == "pnoise")
                .and_then(|c| c.probe.as_ref())
        })
        .ok_or("missing --probe")?;
    let output @ (p, n) = deck
        .resolve_pair(probe, &sim.circuit)
        .map_err(crate::outcome::input)?;
    if output == (GROUND, GROUND) {
        return Err(crate::outcome::input(
            "periodic analysis requires a non-ground probe",
        ));
    }
    let offset = if cmd == "pss" {
        center_currents(&deck, &mut sim, p)?
    } else {
        0.
    };
    let pac = if cmd == "pac" {
        Some(
            drive(
                "PAC",
                &deck,
                &sim.circuit,
                sim.x.len(),
                flags.get("--source").map(String::as_str),
            )
            .map_err(crate::outcome::input)?,
        )
    } else {
        None
    };
    resistances
        .advance(&mut sim, start)
        .map_err(crate::outcome::execution)?;
    if let Some(drive) = pac
        .as_ref()
        .filter(|_| sim.circuit.has_discrete_switches() || flags.contains_key("--poincare"))
    {
        let hz = scalar(get("--frequency")?)?;
        let k = flags
            .get("--sideband")
            .map_or(Ok(0), |s| crate::integer::<i32>(s))?;
        let orbit = shoot_event(&sim, period, &flags, &resistances)?;
        let response = orbit.pac(hz, &drive.rhs, output, k).map_err(event_error)?;
        let mut table = crate::analysis::Table::for_flags(&flags)?;
        table.columns(
            [
                "input_hz",
                "sideband",
                "output_hz",
                "real",
                "imag",
                "strobe_real",
                "strobe_imag",
                "error_estimate",
            ]
            .map(String::from),
        )?;
        table.row_fmt(format_args!(
            "{hz:.15e},{k},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e}",
            hz + f64::from(k) / period,
            response.sideband.re,
            response.sideband.im,
            response.strobe.re,
            response.strobe.im,
            response.error_estimate
        ));
        return table.write(out);
    }
    let orbit = shoot_forced(&sim, options, &resistances).map_err(crate::outcome::execution)?;
    // On both PNoise grids the solver checks sampled white feedthrough
    // before requiring stability, even when the charge rank is ambiguous.
    if cmd != "pnoise" {
        orbit.require_stable()?;
    }
    if let Some((k, tail)) = orbit.hb_report() {
        writeln!(
            std::io::stderr(),
            "engine=hb harmonics={k} harmonic_tail={tail:.8e} newton_iterations={}",
            orbit.newton_iterations()
        )?;
    } else {
        writeln!(
            std::io::stderr(),
            "engine=shooting newton_iterations={} scaled_closure={:.8e}",
            orbit.newton_iterations(),
            orbit.closure_error()
        )?;
    }
    if cmd == "pss" {
        return write_pss(
            out,
            &flags,
            probe.trim().to_ascii_lowercase().replace(' ', ""),
            orbit
                .samples()
                .map(|(t, x)| (t, voltage_difference(x, (p, n)) + offset)),
        );
    }
    let mut table = crate::analysis::Table::for_flags(&flags)?;
    if let Some(drive) = pac {
        table.stable_orbit = true;
        let hz = scalar(get("--frequency")?)?;
        let k = flags
            .get("--sideband")
            .map_or(Ok(0), |s| crate::integer::<i32>(s))?;
        let response = orbit.pac(hz, &drive.rhs, output, k)?;
        table.columns(
            [
                "input_hz",
                "sideband",
                "output_hz",
                "real",
                "imag",
                "strobe_real",
                "strobe_imag",
            ]
            .map(String::from),
        )?;
        table.row_fmt(format_args!(
            "{hz:.15e},{k},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e}",
            hz + f64::from(k) / period,
            response.sideband.re,
            response.sideband.im,
            response.strobe.re,
            response.strobe.im
        ));
    } else {
        let readout = match flags.get("--readout").map(String::as_str) {
            None | Some("average") => NoiseReadout::TimeAverage,
            Some("sampled") => NoiseReadout::Sampled,
            _ => return Err("PNoise readout must be average or sampled".into()),
        };
        let mut devices = if noise::use_model_noise(&sim.circuit, flicker) {
            None
        } else {
            Some(noise::load(&deck, &mut sim.circuit, typed_noise)?)
        };
        table.columns(["frequency_hz", "output_psd"].map(String::from))?;
        let grid = noise_grid(&deck, &flags)?;
        let mut spectrum =
            |orbit: &ForcedOrbit, circuit: &Circuit| -> zams_solve::Result<Vec<f64>> {
                if let Some(devices) = &mut devices {
                    // Native probes reuse mutable device state in grid order.
                    grid.iter()
                        .map(|&hz| {
                            orbit.pnoise(hz, output, readout, |t, x| {
                                noise::at(devices, circuit, t, x)
                            })
                        })
                        .collect()
                } else {
                    orbit.model_noise_sweep(&grid, output, readout, flicker)
                }
            };
        let mut values = spectrum(&orbit, &sim.circuit)?;
        // Closure of the driven orbit says nothing about the bandwidth of
        // its noise. Re-shoot from the same strobe and check every bin before
        // publishing any. HB channels already check sideband truncation.
        if orbit.hb_report().is_none() {
            let mut mesh = shooting_mesh(&orbit);
            drop(orbit);
            let reference_step = mesh.1;
            // Refining across drive corners can give nonmonotone aliasing.
            // Require agreement on the requested mesh there. For smooth
            // drives, allow the mesh to catch up with fast device poles.
            let corners = sim
                .circuit
                .next_break(start)
                .is_some_and(|t| t < start + period);
            let mut near_limit = false;
            loop {
                // Preserve the requested half-step grid unless breakpoints
                // already enforce it. In that case halve the widest interval.
                sim.config.max_step *= 0.5;
                if sim.config.max_step >= mesh.1 {
                    sim.config.max_step = 0.5 * mesh.1;
                }
                sim.config.initial_step = sim.config.max_step;
                let mut refined =
                    shoot_forced(&sim, options, &resistances).map_err(crate::outcome::execution)?;
                if readout == NoiseReadout::Sampled {
                    refined.limit_sampled_flicker(reference_step)?;
                }
                let next = shooting_mesh(&refined);
                if next.0 <= mesh.0 || next.1 >= mesh.1 {
                    return Err(zams_api::AmsError::NoiseUnresolved(
                        "PNoise shooting mesh did not refine. Reduce the .tran maximum step".into(),
                    )
                    .into());
                }
                mesh = next;
                let fine = spectrum(&refined, &sim.circuit)?;
                let mut change = 0_f64;
                let mut unresolved = None;
                for ((hz, coarse), psd) in grid.iter().zip(&values).zip(&fine) {
                    let delta = (coarse - psd).abs();
                    if delta > 0.02 * psd && unresolved.is_none() {
                        unresolved = Some((hz, coarse, psd));
                    }
                    if delta > 0. {
                        change = change.max(delta / psd);
                    }
                }
                writeln!(
                    std::io::stderr(),
                    "pnoise_mesh_step_s={:.8e} max_relative_psd_change={change:.8e}",
                    sim.config.max_step
                )?;
                // Bound automatic retries on large or nonconvergent grids.
                let at_limit = mesh.0 >= 65_536;
                if let Some((hz, coarse, psd)) = unresolved {
                    if corners || at_limit {
                        return Err(zams_api::AmsError::NoiseUnresolved(format!(
                            "PNoise mesh differs by more than 2% at {hz:e} Hz ({coarse:e} vs {psd:e} with half step). Reduce the .tran maximum step"
                        )).into());
                    }
                } else if change <= 1e-12 {
                    // Retain the requested mesh's rounding for spectra that
                    // already agree to twelve significant digits.
                    break;
                }
                values = fine;
                if change <= 0.01 || (change <= 0.02 && (near_limit || at_limit)) {
                    break;
                }
                near_limit = change <= 0.02;
            }
        }
        for (hz, psd) in grid.into_iter().zip(values) {
            if flicker {
                table.row_fmt(format_args!("{hz},{psd}"));
            } else {
                table.row_fmt(format_args!("{hz:.17e},{psd:.17e}"));
            }
        }
    }
    table.write(out)
}

fn shooting_mesh(orbit: &ForcedOrbit) -> (usize, f64) {
    let mut times = orbit.samples().map(|(time, _)| time);
    let mut previous = times.next().expect("shooting orbit includes the strobe");
    let mut widest = 0_f64;
    let mut count = 0;
    for time in times {
        widest = widest.max(time - previous);
        previous = time;
        count += 1;
    }
    (count, widest)
}

pub(crate) fn write_pss(
    out: impl std::io::Write,
    flags: &BTreeMap<String, String>,
    label: String,
    samples: impl Iterator<Item = (f64, f64)>,
) -> Result<()> {
    let mut table = crate::analysis::Table::for_flags(flags)?;
    table.stable_orbit = !flags.contains_key("--autonomous");
    let label = if !table.json && label.contains(',') {
        format!(r#""{label}""#)
    } else {
        label
    };
    table.columns(["time_s".into(), label])?;
    for (time, value) in samples {
        table.row_fmt(format_args!("{time:.15e},{value:.15e}"));
    }
    table.write(out)
}

pub(super) fn shooting_workers(flags: &BTreeMap<String, String>) -> Result<usize> {
    if flags.contains_key("--threads") {
        crate::analysis::threads(flags)
    } else {
        Ok(1)
    }
}

fn noise_grid(deck: &LoadedDeck, flags: &BTreeMap<String, String>) -> Result<Vec<f64>> {
    if let Some(hz) = flags.get("--frequency") {
        hz.split(',').map(|s| scalar(s.trim())).collect()
    } else if deck.rf.hb_readouts.contains_key("pnoise") {
        // --start is a shooting time, never an offset override.
        crate::analysis::prepare_sweep(deck, "pnoise", &BTreeMap::new())
    } else {
        Err("missing --frequency or PNoise card".into())
    }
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
    let mut config = deck.transient_config().map_err(crate::outcome::input)?;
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

fn shooting_options(
    config: &Config,
    period: f64,
    flags: &BTreeMap<String, String>,
) -> Result<Shooting> {
    Ok(Shooting {
        period,
        max_newton: flags
            .get("--max-newton")
            .map_or(Ok(10), |s| crate::integer(s))
            .map_err(|e| crate::Exit::Usage.error(format!("invalid --max-newton: {e}")))?,
        // Pass tighter deck tolerances through to shooting. The solver
        // applies roundoff floors to closure without changing the replay.
        atol: config.atol.min(1e-9),
        rtol: config.rtol.min(1e-7),
    })
}

fn forced_options(
    config: &Config,
    period: f64,
    flags: &BTreeMap<String, String>,
) -> Result<(Shooting, usize)> {
    let shooting = shooting_options(config, period, flags)?;
    let harmonics = flags
        .get("--harmonics")
        .map_or(Ok(9), |s| crate::integer(s))
        .map_err(|e| crate::Exit::Usage.error(format!("invalid --harmonics: {e}")))?;
    if !(1..=31).contains(&harmonics) {
        return Err(crate::Exit::Usage.error("--harmonics requires 1 through 31"));
    }
    Ok((shooting, harmonics))
}

pub(super) fn shoot(
    sim: &Simulator,
    period: f64,
    flags: &BTreeMap<String, String>,
    resistances: &crate::devices::resistance::Resistances,
) -> Result<ForcedOrbit> {
    shoot_forced(
        sim,
        forced_options(&sim.config, period, flags)?,
        resistances,
    )
}

fn shoot_forced(
    sim: &Simulator,
    (shooting, harmonics): (Shooting, usize),
    resistances: &crate::devices::resistance::Resistances,
) -> Result<ForcedOrbit> {
    let orbit = ForcedOrbit::shoot_with_harmonics(sim, shooting, harmonics)?;
    resistances.check_orbit(orbit.samples())?;
    Ok(orbit)
}

pub(crate) fn shoot_event(
    sim: &Simulator,
    period: f64,
    flags: &BTreeMap<String, String>,
    resistances: &crate::devices::resistance::Resistances,
) -> Result<zams_solve::floquet::EventOrbit> {
    let orbit = zams_solve::floquet::PeriodicOrbit::shoot_events(
        sim,
        shooting_options(&sim.config, period, flags)?,
        None,
    )
    .map_err(event_error)?;
    for o in [&orbit.coarse, &orbit.refined] {
        resistances.check_orbit(o.samples())?;
    }
    lambda_check(orbit.refined_multipliers[0], crate::outcome::Exit::Ok);
    Ok(orbit)
}

fn lambda_check(v: Complex64, exit: crate::outcome::Exit) {
    let mut check = crate::outcome::Check::new("lambda", "floquet", exit);
    check.value = Some(v.abs());
    check.max = Some(1.);
    check.margin = Some(1. - v.abs());
    check.reason = Some(format!("lambda={:.15e}{:+.15e}i", v.re, v.im));
    crate::outcome::check(check);
}

pub(crate) fn event_error(e: zams_solve::adjoint::CellError) -> Box<dyn std::error::Error> {
    use crate::outcome::Exit;
    use zams_solve::adjoint::CellError::*;
    let exit = match &e {
        Unstable(v, _) => {
            lambda_check(*v, Exit::Fail);
            Exit::Fail
        }
        Undecidable(v, _) => {
            lambda_check(*v, Exit::Inconclusive);
            Exit::Inconclusive
        }
        AmbiguousTie(_)
        | Grazing(_)
        | PathChanged(_)
        | Solver(zams_api::AmsError::FloquetUnresolved(_)) => Exit::Inconclusive,
        _ => Exit::Exec,
    };
    let hint = matches!(e, AmbiguousTie(_)).then_some("Add dead time between switching events.");
    exit.error_with_hint(e, hint)
}

fn event_pss(flags: &BTreeMap<String, String>, pnoise: bool) -> Result<()> {
    use zams_solve::{adjoint::GuardId, floquet::PeriodicOrbit, Logic};
    if flags.get("--engine").is_some_and(|s| s != "shooting")
        || [
            "--harmonics",
            "--fund",
            "--band",
            "--fund-band",
            "--resonator",
            "--ppv-out",
            "--allan",
            "--initial-amplitude",
            "--cross-check",
        ]
        .iter()
        .any(|k| flags.contains_key(*k))
    {
        return Err("event shooting does not accept harmonic balance options".into());
    }
    let power = flags.contains_key("--power-breakdown");
    if power && flags.contains_key("--probe") {
        return Err("--probe and --power-breakdown select mutually exclusive outputs".into());
    }
    let section = if let Some(spec) = flags.get("--section") {
        let (index, level) = spec
            .split_once(',')
            .ok_or("expected --section INDEX,high|low")?;
        Some((
            GuardId::Switch(crate::integer(index)?),
            match level {
                "high" => Logic::High,
                "low" => Logic::Low,
                _ => return Err("expected high or low".into()),
            },
        ))
    } else {
        flags
            .contains_key("--autonomous")
            .then_some((GuardId::Switch(0), Logic::High))
    };
    let period = forced_period(flags.get("--period").ok_or("missing --period")?)?;
    let mut out = crate::result_output()?;
    let deck = load_transient_deck(
        Path::new(flags.get("--netlist").ok_or("missing --netlist")?),
        flags,
    )
    .map_err(crate::outcome::input)?;
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
    let mut config = forced_config(&deck, period, flags)?;
    // A hysteretic converter may have no DC switch word. The first
    // section landing establishes its post-jump state before shooting.
    let hybrid = flags.contains_key("--autonomous") && !power;
    if hybrid {
        config.max_step = config.max_step.min(period / 2048.);
        config.initial_step = config.max_step;
        config.atol = config.atol.min(1e-12);
        config.rtol = config.rtol.min(1e-9);
    }
    config.uic = deck.uic;
    config.osdi_workers = shooting_workers(flags)?;
    let options = shooting_options(&config, period, flags)?;
    let circuit = deck.circuit()?;
    let resistances = deck.resistances(&circuit)?;
    let mut sim = resistances
        .start(circuit, config, vec![])
        .map_err(crate::outcome::execution)?;
    resistances
        .advance(&mut sim, autonomous::start(flags)?)
        .map_err(crate::outcome::execution)?;
    if hybrid {
        return hybrid::run(out, &deck, flags, pnoise, &sim, options, section.unwrap());
    }
    let orbit = PeriodicOrbit::shoot_events(&sim, options, section).map_err(event_error)?;
    for o in [&orbit.coarse, &orbit.refined] {
        resistances.check_orbit(o.samples())?;
    }
    let v = orbit.multipliers[0];
    lambda_check(v, crate::outcome::Exit::Ok);
    eprintln!(
        "STABLE lambda={:.10e}{:+.10e}i period_s={:.15e} newton_iterations={} scaled_closure={:e}",
        v.re, v.im, orbit.coarse.period, orbit.newton_iterations, orbit.coarse.closure_error
    );
    if let Some(estimate) = orbit.remainder_estimate {
        eprintln!("deflated power-norm estimate={estimate:e}");
        crate::outcome::field("floquet_remainder_estimate", estimate.to_string());
    }
    if power {
        let (a, b) = orbit.power_breakdown()?;
        eprintln!(
            "residual={:e} refined_residual={:e}",
            a.residual, b.residual
        );
        let mut table = crate::analysis::Table::for_flags(flags)?;
        if !table.json {
            writeln!(out,"# positive into electrical terminals, flow_j=sum_k integral(v_k f_k dt), charge_j=sum_k integral(v_k dq_k), total_j=flow_j+charge_j, avg_w=total_j/period_s")?;
        }
        table.columns(["instance", "flow_j", "charge_j", "total_j", "avg_w"].map(String::from))?;
        for row in a.rows {
            let mut name = deck.display_name(&row.instance).to_owned();
            if table.json {
                name = crate::quoted(&name);
            } else if name.contains([',', '"']) {
                name = format!("\"{}\"", name.replace('"', "\"\""));
            }
            table.row_fmt(format_args!(
                "{name},{:.15e},{:.15e},{:.15e},{:.15e}",
                row.flow_j, row.charge_j, row.total_j, row.avg_w
            ));
        }
        table.write(out)
    } else {
        let probe = flags.get("--probe").ok_or("missing --probe")?;
        let pair = deck
            .resolve_pair(probe, &sim.circuit)
            .map_err(crate::outcome::input)?;
        let start = orbit.coarse.samples().next().unwrap().0;
        write_pss(
            out,
            flags,
            probe.clone(),
            orbit
                .coarse
                .samples()
                .map(|(t, x)| (t - start, voltage_difference(x, pair))),
        )
    }
}
