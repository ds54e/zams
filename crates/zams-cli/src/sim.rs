mod checkpoint;
pub(crate) mod noise;
use crate::deck::{DeckPlan, LoadedDeck, Probe};
use crate::{ngspice_binary, number, output_path, Result, Scratch};

use std::fmt::Write as _;
use std::fs;
use std::io::{self, BufRead, Write};
use std::path::Path;
use std::process::Command;
use std::time::{Duration, Instant};
use zams_solve::{voltage, Simulator, TralConfig, GROUND};
use zams_vams::typed::Capabilities;

const HELP: &str = "Usage: zams sim --netlist FILE.sp [--probe 'v(NODE)|i(BRANCH)'] [OPTIONS]
Run the deck's .tran and write samples at each print interval and tstop.
.step [param] NAME list VALUES or START STOP INCREMENT and .temp VALUES select
independent runs. Use .step LIN, DEC or OCT to select a grid.
.alter [title] starts another case based on the original circuit (alter=0).
Sweep axes precede time in waveform columns and label each JSON run.
.meas DERIV uses the slope between accepted samples bracketing AT or WHEN.
.four FREQ PROBE ... reports harmonics 0 through 9 and THD over the final period.
A .meas tran or .four deck can run without --probe. Results also appear in --json-out.
  --wave-out FILE      Write binary samples (default: compressed indexed XWF2)
  --wave-grid print|accepted   Record print samples (default) or initial bias and accepted endpoints
                       Accepted jumps keep both values at the same timestamp
  --wave-format FORMAT Select xwf1 or xwf2 (default)
  --save-state FILE    Save an analog checkpoint (single transient, defaults to tstop)
  --save-at SEC        Save at the first accepted endpoint at or after SEC
  --restart FILE       Resume an analog checkpoint and emit samples strictly after it
  --restore FILE       Alias for --restart
  --noise-fmax HZ      Hold one noise current per 1/(2*fmax) seconds (up to 1e7 cells)
  --noise-seed N       Unsigned 64-bit transient noise seed (default 0)
  --noise-scale K      Nonnegative current amplitude multiplier (default 1)
  .trannoise fmax=HZ [seed=N] [scale=K] or Spectre tran noisefmax=HZ [noiseseed=N] [noisescale=K]
  --noise-flicker      Include 1/f currents from causal Lorentzian banks (0 <= exponent < 2).
                       Use .trannoise flicker=yes or Spectre tran noiseflicker=yes with fmax.
                       Sources include diode KF, typed flicker_noise and pinned PSP103 (swgeo=1).
  --param-seed N       Seed for Gaussian deck parameters (default 0)
  --parasitics FILE    Stamp a DSPF or SPEF RC extraction into the circuit
  --vams FILE          Compile and load a module instantiated by the deck
  --typed-vams FILE    Bind the selected analog top to same-named deck nodes in process.
                       Supports ddt(q), closed-loop idt(u), and constant-duration absdelay(u, td).
                       Smooth current/charge laws support disk restart. TRAL defaults to off.
  --top MODULE         Select the top module when compiling
  --cache-dir DIR      Set the compilation cache directory
  --openvaf-bin FILE   Select the compiler when compiling --vams
  --osdi-dir DIR       Select the OpenVAF / ngspice toolchain bundle
  --errpreset PRESET   Override .option errpreset (liberal 4x, moderate 1x, conservative 0.25x LTE budget)
  --tral on|off        Enable transient device latency (default on)
  --threads N          Analog solver worker budget, 1..20 (default 1)
  --profile            Report initialization and transient stage times and trajectory hash on stderr
  --json-out FILE|-    Write run statistics as JSON (use - for JSON-only stdout)
  --osdi FILE          Load an already compiled model alongside deck libraries
  --verify-ngspice     Compare every emitted sample with ngspice
  --atol VALUE         Absolute verification tolerance (default 2e-3 V or 1e-9 A)
  --rtol VALUE         Relative verification tolerance (default 1e-3)
Native model paths in the deck and on the command line must point to trusted libraries.";

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(mut flags) = crate::parse_flags(
        args,
        &[
            "--netlist",
            "--probe",
            "--wave-out",
            "--wave-format",
            "--wave-grid",
            "--save-state",
            "--save-at",
            "--restart",
            "--restore",
            "--noise-fmax",
            "--noise-seed",
            "--noise-flicker",
            "--noise-scale",
            "--parasitics",
            "--param-seed",
            "--vams",
            "--typed-vams",
            "--top",
            "--cache-dir",
            "--osdi",
            "--openvaf-bin",
            "--osdi-dir",
            "--errpreset",
            "--tral",
            "--threads",
            "--profile",
            "--json-out",
            "--verify-ngspice",
            "--atol",
            "--rtol",
        ],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    if let Some(path) = flags.remove("--restore") {
        if flags.insert("--restart".into(), path).is_some() {
            return Err("specify only one of --restart and --restore".into());
        }
    }
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    let workers = if flags.contains_key("--threads") {
        crate::analysis::threads(&flags)?
    } else {
        1
    };
    let probes = flags
        .get("--probe")
        .into_iter()
        .flat_map(|s| s.split(','))
        .map(|s| Probe::parse(s.trim()))
        .collect::<Result<Vec<_>>>()?;
    let verify = flags.contains_key("--verify-ngspice");
    if !verify && (flags.contains_key("--atol") || flags.contains_key("--rtol")) {
        return Err("--atol and --rtol require --verify-ngspice".into());
    }
    let tolerance = |flag, default| -> Result<f64> {
        let v = flags
            .get(flag)
            .map(|s| number(flag, s))
            .transpose()?
            .unwrap_or(default);
        if v < 0. {
            return Err(format!("{flag} must be nonnegative").into());
        }
        Ok(v)
    };
    let atols = probes
        .iter()
        .map(|probe| {
            tolerance(
                "--atol",
                if matches!(probe, Probe::Voltage(_)) {
                    2e-3
                } else {
                    1e-9
                },
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let rtol = tolerance("--rtol", 1e-3)?;
    let json = flags.get("--json-out").map(String::as_str);
    let (cards, parasitics) = crate::deck::load_inputs(path, &flags, false, Some("tran"))?;
    let plan = DeckPlan::new(&cards, &flags, parasitics)?;
    let supports = |bit| {
        plan.typed_ir()
            .is_none_or(|ir| ir.capabilities().contains(bit))
    };
    let tral = match flags.get("--tral").map(String::as_str) {
        Some("on") if !supports(Capabilities::TRAL) => {
            return Err("--tral on requires typed device TRAL support".into())
        }
        Some("on") => Some(TralConfig::default()),
        Some("off") => None,
        None => supports(Capabilities::TRAL).then(TralConfig::default),
        Some(value) => return Err(format!("--tral requires on or off, got {value:?}").into()),
    };
    if plan
        .typed_ir()
        .is_some_and(|ir| !zams_cli::vams::TypedDevice::supports_checkpoint(ir))
        && (flags.contains_key("--save-state") || flags.contains_key("--restart"))
    {
        return Err("analog disk restart requires typed device checkpoint support".into());
    }
    if verify && plan.typed_ir().is_some() {
        return Err("--verify-ngspice cannot run the in-process --typed-vams device".into());
    }
    let axes: Vec<_> = plan.template.axes();
    if flags.contains_key("--save-at") && !flags.contains_key("--save-state") {
        return Err("--save-at requires --save-state".into());
    }
    if flags.contains_key("--wave-format") && !flags.contains_key("--wave-out") {
        return Err("--wave-format requires --wave-out".into());
    }
    if (flags.contains_key("--save-state") || flags.contains_key("--restart")) && !axes.is_empty() {
        return Err("analog disk restart requires a single sweep point".into());
    }
    let accepted_grid = match flags.get("--wave-grid").map(String::as_str) {
        Some(_) if !flags.contains_key("--wave-out") => {
            return Err("--wave-grid requires --wave-out".into())
        }
        None | Some("print") => false,
        Some("accepted") => true,
        _ => return Err("--wave-grid requires print or accepted".into()),
    };
    let mut labels = axes.clone();
    labels.push("time_s".into());
    labels.extend(probes.iter().map(ToString::to_string));
    let mut outputs = cards.inputs.clone();
    if let Some(path) = flags.get("--restart") {
        outputs.insert(fs::canonicalize(path)?);
    }
    let mut destinations = Vec::new();
    for src in flags
        .get("--vams")
        .into_iter()
        .chain(flags.get("--typed-vams"))
    {
        outputs.insert(fs::canonicalize(src)?);
    }
    let mut dest = |s: &str| -> Result<std::path::PathBuf> {
        let p = output_path(Path::new(s))?;
        if !outputs.insert(p.clone()) {
            return Err(format!(
                "output would overwrite input or other output {}",
                p.display()
            )
            .into());
        }
        destinations.push(p.clone());
        Ok(p)
    };
    if let Some(json) = json.filter(|&s| s != "-") {
        dest(json)?;
    }
    let checkpoint = flags.get("--save-state").map(|s| dest(s)).transpose()?;
    let mut recording = if let Some(output) = flags.get("--wave-out") {
        let path = dest(output)?;
        let stage = Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
        let file = fs::File::create(stage.0.join("wave"))?;
        let format = flags
            .get("--wave-format")
            .map(String::as_str)
            .unwrap_or("xwf2");
        Some((
            crate::wave::Recording::new(file, &labels, format)?,
            stage,
            path,
        ))
    } else {
        None
    };
    let mut csv = (json != Some("-") && recording.is_none() && !probes.is_empty())
        .then(|| io::BufWriter::new(io::stdout().lock()));
    let mut reports = Vec::new();
    let cache = crate::deck::ModelCache::default();
    for point in 0..plan.template.point_count() {
        let deck = plan.point(point, &cache)?;
        if let Some(p) = destinations.iter().find(|p| deck.inputs.contains(*p)) {
            return Err(format!("output would overwrite input {}", p.display()).into());
        }
        let coords: Vec<_> = axes
            .iter()
            .map(|k| deck.coordinates.get(k).copied().unwrap_or(f64::NAN))
            .collect();
        let coordinate_json = axes
            .iter()
            .zip(&coords)
            .filter(|(_, v)| v.is_finite())
            .map(|(k, v)| format!("{}:{v:e}", crate::quoted(k)))
            .collect::<Vec<_>>()
            .join(",");
        if !axes.is_empty() {
            eprintln!("sweep {point} {{{coordinate_json}}}");
        }
        if probes.is_empty()
            && ((!deck.measures.iter().any(|m| m.analysis == "tran")
                && deck.four.is_empty()
                && checkpoint.is_none()
                && !flags.contains_key("--restart"))
                || verify
                || flags.contains_key("--wave-out"))
        {
            return Err("missing --probe".into());
        }
        let (dt, stop) = deck.tran.ok_or("missing .tran")?;
        if !stop.is_finite() || !dt.is_finite() {
            return Err("expected a finite .tran interval and stop time".into());
        }
        let circuit = deck.circuit()?;
        let (mut config, mut four) = measurement_config(&deck, &circuit, &flags, stop)?;
        let flicker = deck.flicker_enabled(&flags)?;
        if let (Some(seed), Some(fmax)) = (config.white_noise_seed, config.noise_fmax) {
            let kind = if flicker { "white + flicker" } else { "white" };
            eprintln!(
                "transient {kind} noise seed={seed} fmax={fmax:e} delta={:e} scale={:e}",
                0.5 / fmax,
                config.noise_scale
            );
        }
        if verify && config.noise_fmax.is_some() {
            return Err("--verify-ngspice compares deterministic transient samples and requires noise to be off".into());
        }
        let reference_lines = verify
            .then(|| {
                plan.template
                    .reference_lines(point, &cards, &mut Default::default())
            })
            .transpose()?;
        if let Some(preset) = flags.get("--errpreset") {
            config.errpreset = preset.parse()?;
        }
        config.tral = tral;
        config.osdi_workers = workers;
        let resistances = deck.resistances(&circuit)?;
        let profile = flags.contains_key("--profile");
        let ((mut sim, saved), _) = timed(profile, "initialization", || {
            if let Some(path) = flags.get("--restart") {
                let (sim, context) = deck.restart(circuit, config, Path::new(path))?;
                Ok((sim, Some(context)))
            } else {
                Ok((resistances.start(circuit, config, vec![])?, None))
            }
        })?;
        let nodes = probes
            .iter()
            .map(|p| deck.resolve(p, &sim.circuit))
            .collect::<Result<Vec<_>>>()?;
        let mut measurements = crate::measure::start(&deck.measures, "tran", &sim.circuit)?;
        if let Some(saved) = saved {
            if sim.time > stop {
                return Err("checkpoint is after tstop".into());
            }
            resistances.check(sim.time, &sim.x)?;
            for r in &four {
                r.check_restart(sim.time)?;
            }
            crate::measure::checkpoint::restore(&mut measurements, &saved)?;
        } else {
            for m in &mut measurements {
                m.sample(0., |n| sim.voltage(n));
            }
        }
        let four_initial = (!four.is_empty()).then(|| sim.snapshot()).transpose()?;
        let mut pending = checkpoint::Pending::new(
            checkpoint.as_deref(),
            flags.get("--save-at").map(String::as_str),
            sim.time,
            stop,
        )?;
        pending.save(&sim, &measurements)?;
        let mut reference = if let Some(lines) = reference_lines {
            let expressions = probes
                .iter()
                .zip(&nodes)
                .map(|(p, &n)| {
                    if n == GROUND {
                        "0*time".into()
                    } else {
                        p.to_string()
                    }
                })
                .collect::<Vec<_>>();
            Some(ng_waveform(
                &deck,
                &cards,
                &lines,
                &expressions,
                flags.get("--osdi-dir").map(Path::new),
            )?)
        } else {
            None
        };
        if point == 0 {
            if let Some(csv) = &mut csv {
                writeln!(csv, "{}", labels.join(","))?;
            }
        }
        let mut row = vec![0.; labels.len()];
        row[..coords.len()].copy_from_slice(&coords);
        if let Some((writer, _, _)) = &mut recording {
            writer.start_run();
        }
        let mut emit = |row: &[f64]| -> Result<()> {
            let time = row[coords.len()];
            let expected = reference.as_mut().map(|r| r.sample(time)).transpose()?;
            for (i, &value) in row[coords.len() + 1..].iter().enumerate() {
                let probe = &probes[i];
                if !value.is_finite() {
                    return Err(format!("non-finite {probe} at {time:e} s").into());
                }
                if let Some(values) = expected {
                    let expected = values[i];
                    if !expected.is_finite()
                        || (value - expected).abs() > atols[i] + rtol * expected.abs()
                    {
                        return Err(format!("ngspice mismatch at {time:e} s: {probe} solver={value:e} ngspice={expected:e}").into());
                    }
                }
            }
            if let Some(csv) = &mut csv {
                write!(csv, "{:.17e}", row[0])?;
                for v in &row[1..] {
                    if v.is_nan() {
                        write!(csv, ",")?
                    } else {
                        write!(csv, ",{v:.17e}")?;
                    }
                }
                writeln!(csv)?;
            }
            if let Some((writer, _, _)) = &mut recording {
                writer.row(row)?;
            }
            Ok(())
        };
        let endpoint = |row: &mut [f64], time: f64, state: &[f64]| {
            let mut changed = row[coords.len()] != time;
            row[coords.len()] = time;
            for (value, &node) in row[coords.len() + 1..].iter_mut().zip(&nodes) {
                let next = voltage(state, node);
                changed |= *value != next;
                *value = next;
            }
            changed
        };
        // A restored endpoint belongs to the previous recording. At tstop it
        // already satisfies the endpoint check and the suffix has zero rows.
        let mut last_sample = flags.contains_key("--restart").then_some(sim.time);
        if accepted_grid {
            endpoint(&mut row, sim.time, &sim.x);
            if last_sample.is_none() {
                emit(&row)?;
            }
            last_sample = Some(sim.time);
        }
        // Sample the solver's accepted trajectory without forcing a Newton step at
        // each print time (which can fall just before a source breakpoint).
        let mut index = u64::from(deck.tran_start == 0.);
        if !accepted_grid && sim.time > 0. && sim.time >= deck.tran_start {
            // Locate the first unprinted point with the same multiply/add as the
            // uninterrupted writer, including when the endpoint is exactly on-grid.
            let (mut lo, mut hi) = (index, u64::MAX);
            while lo < hi {
                let m = lo + (hi - lo) / 2;
                if deck.tran_start + dt * m as f64 <= sim.time {
                    lo = m + 1;
                } else {
                    hi = m;
                }
            }
            index = lo;
        }
        let ((), transient) = timed(profile, "transient", || {
            advance(
                &mut sim,
                stop,
                &resistances,
                &mut measurements,
                |sim, step, measurements| {
                    for r in &mut four {
                        r.observe(step);
                    }
                    pending.save(sim, measurements)?;
                    if accepted_grid {
                        for (time, state) in crate::measure::accepted_samples(step, sim) {
                            if endpoint(&mut row, time, state) {
                                emit(&row)?;
                            }
                        }
                        last_sample = Some(step.end);
                        return Ok(());
                    }
                    loop {
                        let sample = deck.tran_start + dt * index as f64;
                        let time = if stop - sample <= 8. * f64::EPSILON * stop {
                            stop
                        } else {
                            sample
                        };
                        if time > step.end {
                            break;
                        }
                        if time <= step.start {
                            return Err("unrepresentable sample interval".into());
                        }
                        row[coords.len()] = time;
                        let u = (time - step.start) / (step.end - step.start);
                        for (value, &node) in row[coords.len() + 1..].iter_mut().zip(&nodes) {
                            *value = step.node_at(node, u);
                        }
                        emit(&row)?;
                        last_sample = Some(time);
                        if time == stop {
                            break;
                        }
                        index += 1;
                    }
                    Ok(())
                },
            )
        })?;
        if let Some(elapsed) = transient {
            eprintln!(
                "sim threads={workers} transient_s={:.9} trajectory_hash={:016x}",
                elapsed.as_secs_f64(),
                sim.trajectory_hash
            );
        }
        let t_last = verify_endpoint(last_sample, stop)?;

        let stats = sim.tral_stats();
        let tral_enabled = sim.config.tral.is_some();
        let latent_hits = stats.latent_hits;
        let active_evals = stats.active_evals;
        let mut results = Vec::new();
        for m in &measurements {
            let (name, v) = m.finish()?;
            eprintln!("{name} = {v:.17e}");
            results.push(format!("{}:{v:e}", crate::quoted(name)));
        }
        let measures = if results.is_empty() {
            String::new()
        } else {
            format!(",\"measurements\":{{{}}}", results.join(","))
        };
        let mut spectra = Vec::new();
        if let Some(initial) = four_initial {
            for r in four {
                let s = r.finish(&mut sim, &initial)?;
                eprintln!(".four {} at {} Hz, THD = {:.10}%", s.label, s.hz, s.thd);
                let mut harmonics = Vec::new();
                for (k, hz, amplitude, phase) in s.harmonics() {
                    eprintln!("  {k} {hz:e} Hz  {amplitude:e}  {phase:e} deg");
                    if json.is_some() {
                        harmonics.push(format!(r#"{{"harmonic":{k},"frequency_hz":{hz},"amplitude":{amplitude},"phase_deg":{phase}}}"#));
                    }
                }
                if json.is_some() {
                    spectra.push(format!(
                        r#"{{"probe":{},"fundamental_hz":{},"thd_percent":{},"harmonics":[{}]}}"#,
                        crate::quoted(&s.label),
                        s.hz,
                        s.thd,
                        harmonics.join(",")
                    ));
                }
            }
        }
        if json.is_some() {
            let four = if spectra.is_empty() {
                String::new()
            } else {
                format!(r#","four":[{}]"#, spectra.join(","))
            };
            let mut metadata = if axes.is_empty() {
                String::new()
            } else {
                format!(",\"step\":{point},\"parameters\":{{{coordinate_json}}}")
            };
            if flicker {
                write!(
                    metadata,
                    r#","trannoise":{{"flicker":true,"fmax_hz":{},"seed":{},"scale":{}}}"#,
                    sim.config.noise_fmax.unwrap(),
                    sim.config.white_noise_seed.unwrap(),
                    sim.config.noise_scale
                )?;
            }
            let schema = if axes.is_empty() {
                crate::JSON_V1_PREFIX
            } else {
                ""
            };
            reports.push(format!(
                "{{{schema}\"tstop\":{stop:e},\"t_last\":{t_last:e},\"tral_enabled\":{tral_enabled},\"latent_hits\":{latent_hits},\"active_evals\":{active_evals}{metadata}{measures}{four}}}"
            ));
        }
        eprintln!("sim tstop={stop:e} t_last={t_last:e} tral_enabled={tral_enabled} latent_hits={latent_hits} active_evals={active_evals}");
    }
    if let Some(mut csv) = csv {
        csv.flush()?;
    }
    if let Some((writer, stage, path)) = recording {
        writer.finish()?;
        fs::rename(stage.0.join("wave"), path)?;
    }
    if let Some(dest) = json {
        let report = if axes.is_empty() {
            format!("{}\n", reports[0])
        } else {
            format!(
                "{{{}\"runs\":[{}]}}\n",
                crate::JSON_V1_PREFIX,
                reports.join(",")
            )
        };
        if dest == "-" {
            io::stdout().lock().write_all(report.as_bytes())?;
        } else {
            let dest = output_path(Path::new(dest))?;
            let stage = Scratch::in_dir(dest.parent().ok_or("missing output directory")?)?;
            let report_path = stage.0.join("report.json");
            fs::write(&report_path, report)?;
            fs::rename(report_path, dest)?;
        }
    }
    Ok(())
}

pub(super) fn limit_measurement_step(
    config: &mut zams_solve::Config,
    circuit: &zams_solve::Circuit,
) {
    let step = (256. * circuit.max_source_frequency()).recip();
    config.max_step = config.max_step.min(step.max(config.min_step));
}

pub(super) fn measurement_config(
    deck: &LoadedDeck,
    circuit: &zams_solve::Circuit,
    flags: &std::collections::BTreeMap<String, String>,
    stop: f64,
) -> Result<(zams_solve::Config, Vec<crate::four::Reading>)> {
    let mut config = deck.noise_config(circuit, flags, stop)?;
    config.tral = Some(TralConfig::default());
    if deck.measures.iter().any(|m| m.analysis == "tran") {
        limit_measurement_step(&mut config, circuit);
    }
    let four = deck
        .four
        .iter()
        .map(|r| {
            crate::four::Reading::start(
                r,
                crate::four::DEFAULT_HARMONICS,
                false,
                deck.tran_start,
                stop,
                circuit,
                &mut config,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((config, four))
}

pub(super) fn advance(
    sim: &mut Simulator,
    stop: f64,
    resistances: &crate::devices::resistance::Resistances,
    readings: &mut [crate::measure::Reading],
    mut observe: impl FnMut(
        &Simulator,
        &zams_solve::DenseStep,
        &[crate::measure::Reading],
    ) -> Result<()>,
) -> Result<()> {
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        resistances.check_endpoint(sim, &step)?;
        for reading in &mut *readings {
            reading.sample_step(&step, sim);
        }
        observe(sim, &step, readings)?;
    }
    Ok(())
}

fn timed<T>(
    enabled: bool,
    phase: &str,
    run: impl FnOnce() -> Result<T>,
) -> Result<(T, Option<Duration>)> {
    use zams_solve::profiling::{Stage, StageTimings};
    if !enabled {
        return Ok((run()?, None));
    }
    let mut timings = StageTimings::default();
    let start = Instant::now();
    let result = timings.measure(run)?;
    let wall = start.elapsed();
    let mut accounted = Duration::ZERO;
    let mut fields = String::new();
    for stage in [
        Stage::Eval,
        Stage::Scatter,
        Stage::Assembly,
        Stage::Factor,
        Stage::Refactor,
        Stage::Solve,
        Stage::Lte,
        Stage::Other,
    ] {
        let elapsed = timings.elapsed(stage);
        accounted += elapsed;
        write!(fields, " {stage:?}_s={:.9}", elapsed.as_secs_f64()).unwrap();
    }
    eprintln!(
        "profile phase={phase} wall_s={:.9}{fields} closure_error_s={:.9}",
        wall.as_secs_f64(),
        wall.abs_diff(accounted).as_secs_f64()
    );
    Ok((result, Some(wall)))
}

fn verify_endpoint(last_sample: Option<f64>, stop: f64) -> Result<f64> {
    match last_sample {
        Some(t) if t == stop => Ok(t),
        Some(t) => {
            Err(format!("last waveform sample {t:e} s did not reach tstop {stop:e} s").into())
        }
        None => Err(format!("no waveform samples at tstop {stop:e} s").into()),
    }
}

fn ng_waveform(
    deck: &crate::deck::LoadedDeck,
    cards: &crate::cards::Cards,
    lines: &[zams_solve::SpiceLine],
    probes: &[String],
    osdi_dir: Option<&Path>,
) -> Result<Reference<io::BufReader<fs::File>>> {
    let probe = probes.join(" ");
    let scratch = Scratch::new()?;
    let mut body = String::new();
    writeln!(body, "{}", cards.title)?;
    for line in lines {
        let (cmd, _) = crate::cards::split(&line.text);
        let cmd = cmd.to_ascii_lowercase();
        if matches!(
            cmd.as_str(),
            ".step"
                | ".tran"
                | ".dc"
                | ".tf"
                | ".op"
                | ".ac"
                | ".sens"
                | ".noise"
                | ".stb"
                | ".four"
                | ".meas"
                | ".measure"
                | "pre_osdi"
        ) || (cmd == ".temp" && deck.coordinates.contains_key("temp"))
        {
            continue;
        }
        writeln!(body, "{}", cards.waves.render_reference(line)?)?;
    }
    for (name, v) in &deck.coordinates {
        if cards.rows.as_ref().and_then(|r| r.name.as_ref()) == Some(name) {
            continue;
        }
        if name == "alter"
            && cards.lines.iter().any(|l| {
                crate::cards::split(&l.text)
                    .0
                    .eq_ignore_ascii_case(".alter")
            })
        {
            continue;
        }
        writeln!(body, ".param {name}={v:e}")?;
        if name == "temp" {
            writeln!(body, ".temp {v:e}")?;
        }
    }
    if let Some(rc) = &deck.parasitics {
        let mut file = io::BufWriter::new(fs::File::create(scratch.0.join("parasitics.inc"))?);
        rc.write_spice(&mut file)?;
        file.flush()?;
        body.push_str(".include parasitics.inc\n");
    }
    body.push_str(".control\n");
    for (i, lib) in deck.libraries.iter().enumerate() {
        // pre_osdi tokenizes paths differently from .include. Give every
        // library a simple local name, including those under paths with spaces.
        let name = format!("library-{i}.osdi");
        #[cfg(unix)]
        std::os::unix::fs::symlink(lib, scratch.0.join(&name))?;
        #[cfg(not(unix))]
        fs::copy(lib, scratch.0.join(&name))?;
        writeln!(body, "pre_osdi ./{name}")?;
    }
    let (dt, stop) = deck.tran.ok_or("missing .tran")?;
    let max = deck.transient_config()?.max_step;
    writeln!(
        body,
        "set numdgt=17\nset wr_singlescale\ntran {dt:e} {stop:e} 0 {max:e}\nwrdata wave.dat {probe}\nquit\n.endc\n.end"
    )?;
    fs::write(scratch.0.join("verify.sp"), body)?;
    let binary = ngspice_binary(osdi_dir)?;
    let run = Command::new(&binary)
        .current_dir(&scratch.0)
        .args(["-b", "verify.sp"])
        .output()
        .map_err(|e| format!("running {}: {e}", binary.display()))?;
    let data = fs::File::open(scratch.0.join("wave.dat"));
    if !run.status.success() || data.is_err() {
        return Err(format!(
            "ngspice failed to measure {probe} ({})\n{}\n{}",
            run.status,
            String::from_utf8_lossy(&run.stdout),
            String::from_utf8_lossy(&run.stderr)
        )
        .into());
    }
    Ok(Reference::new(
        io::BufReader::new(data?),
        probes.len(),
        Some(scratch),
    ))
}

// Bracket the next print time with two oracle rows, even for a wide waveform.
struct Reference<R> {
    reader: R,
    previous: Vec<f64>,
    next: Vec<f64>,
    values: Vec<f64>,
    line: String,
    _scratch: Option<Scratch>,
}
impl<R: BufRead> Reference<R> {
    fn new(reader: R, width: usize, scratch: Option<Scratch>) -> Self {
        Self {
            reader,
            previous: Vec::new(),
            next: Vec::new(),
            values: vec![0.; width],
            line: String::new(),
            _scratch: scratch,
        }
    }
    fn sample(&mut self, time: f64) -> Result<&[f64]> {
        let tol = 32. * f64::EPSILON * time.abs();
        while self.next.is_empty() || self.next[0] < time - tol {
            self.line.clear();
            if self.reader.read_line(&mut self.line)? == 0 {
                return Err(format!("ngspice waveform does not cover {time:e} s").into());
            }
            std::mem::swap(&mut self.previous, &mut self.next);
            self.next.clear();
            for field in self.line.split_whitespace() {
                self.next.push(number("ngspice sample", field)?);
            }
            if self.next.len() != self.values.len() + 1
                || self.previous.first().is_some_and(|&t| self.next[0] <= t)
            {
                return Err("invalid ngspice waveform".into());
            }
        }
        if (time - self.next[0]).abs() <= tol {
            return Ok(&self.next[1..]);
        }
        let Some(&prev) = self.previous.first() else {
            return Err(format!("ngspice waveform does not cover {time:e} s").into());
        };
        let u = (time - prev) / (self.next[0] - prev);
        for (i, v) in self.values.iter_mut().enumerate() {
            let a = self.previous[i + 1];
            *v = a + u * (self.next[i + 1] - a);
        }
        Ok(&self.values)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ngspice_interpolation_uses_the_local_time_interval() {
        let mut wave = Reference::new(&b"1e-12 0\n3e-12 1\n9e-12 -1\n"[..], 1, None);
        for (time, expected) in [(2e-12, 0.5), (3e-12, 1.), (4.5e-12, 0.5), (7.5e-12, -0.5)] {
            assert!((wave.sample(time).unwrap()[0] - expected).abs() < 1e-14);
        }
    }

    #[test]
    fn ngspice_reference_must_cover_the_requested_sample() {
        let mut wave = Reference::new(&b"1e-12 0\n3e-12 1\n"[..], 1, None);
        assert!(wave.sample(0.5e-12).is_err());
        assert_eq!(wave.sample(3e-12_f64.next_up()).unwrap(), &[1.]);
        assert!(wave.sample(3.1e-12).is_err());
        assert!(Reference::new(&b""[..], 1, None).sample(2e-12).is_err());
    }

    #[test]
    fn endpoint_requires_a_sample_at_tstop() {
        let stop = 1e-12;
        assert_eq!(verify_endpoint(Some(stop), stop).unwrap(), stop);
        assert!(verify_endpoint(Some(stop.next_down()), stop).is_err());
        assert!(verify_endpoint(None, stop).is_err());
    }
}
