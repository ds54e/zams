use crate::deck::{DeckPlan, LoadedDeck, Probe};
use crate::{number, parse_flags, Result};
use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::io::Write;
use std::path::Path;
use zams_solve::linear::Backend;
use zams_solve::{voltage, Circuit, DcSweep};

mod acmatch;
mod dcmatch;
mod envelope;
mod grid;
pub(super) mod hb;
mod hbmatch;
mod large_signal;
mod lti;
pub(crate) use lti::fixed_grid;
pub(crate) use lti::prepare_sweep;
mod mc;
mod network_file;
mod op;
pub(crate) mod pz;
mod sens;
mod sp;
mod sweep;
mod tranmatch;

fn mismatch(command: &str) -> bool {
    matches!(
        command,
        "acmatch" | "dcmatch" | "hbmatch" | "stbmatch" | "tranmatch"
    )
}

type Flags = BTreeMap<String, String>;

const COMMON_HELP: &str =
    "  --netlist FILE        Input SPICE deck (native model libraries must be trusted)
  --param-seed N       Seed for Gaussian deck parameters (default 0)
  --parasitics FILE     Stamp a DSPF or SPEF RC extraction into the circuit
  --osdi FILE           Load an additional compiled model
  --format csv|json     Output on stdout (default csv). JSON contains columns and rows.";
const DC_HELP: &str = "Solve the deck's .dc sweep, or a single operating point if absent.
  --source NAME --start X --stop Y --step D   Override the deck sweep.
  --probe EXPR          v(node) or i(branch). Omit for a device table on a .op or .dc deck.
Sweep values are volts or amperes. The last point lies on the step grid.
For .dc SRC1 START STOP STEP SRC2 START STOP STEP, SRC1 varies fastest.
Nested tables list outer_value (SRC2), then inner_value (SRC1). Each .temp runs the full grid.";
const TF_HELP: &str = "Solve .tf V(out[,ref]) input or .tf I(Vsource) input at the deck's DC bias.
Report signed gain and input and output resistances in ohms. Infinite resistance is inf in CSV
and null in JSON.";
const OP_HELP: &str = "Tabulate native operating-point variables at the deck's DC bias.
  --instance NAME       Select one flattened instance (default all)";
const GM_ID_HELP: &str = "Tabulate gm/|Id| and operating-point variables over the deck's .dc sweep.
  --instance NAME       Select one flattened instance (default all)
  --source NAME --start X --stop Y --step D   Override the deck sweep.";
const AC_HELP: &str = "Linearize at the deck's DC operating point and solve its AC phasors.
  --probe EXPR          Required v(node) or i(branch)
  --source NAME         Apply a unit AC phasor (1 V or 1 A, zero phase)
  --start HZ            First frequency (alone for a single frequency)
  --stop HZ --points N  Last frequency and total number of samples, endpoints included
  --scale lin|log       Linear or logarithmic spacing (default log)
Without overrides, use the deck AC phasors and .ac frequency grid.";
const NOISE_HELP: &str =
    "Compute one-sided power spectra using .noise V(out[,ref]) input LIN|DEC|OCT count start stop.
  --probe V(out[,ref])  Override the output voltage (output PSD in V²/Hz)
  --top-k N            Report the N largest source contributions per frequency
  --source NAME        Refer input PSD to this source (V²/Hz or A²/Hz)
  --start HZ [--stop HZ --points N --scale lin|log]  Override the frequency grid.";
const STB_HELP: &str =
    "Measure directed double-injection loop gain using .stb Vprobe LIN|DEC|OCT count start stop.
  Single-probe stb uses directed gain (Y12-Y21)/(Y11+Y22+2Y21).
  --probe Vprobe       Select a zero-volt source inserted in series with the loop
  --periodic --period T  Shoot the forced orbit on the deck's .tran mesh (T in seconds).
                       Report bidirectional Tian sideband-0 margins and discrete closed-loop Floquet multipliers.
                       In the LTI limit Tian gain is (Y12+Y21)/(Y11+Y22), so reverse
                       transmission can give different margins from directed stb.
                       A scalar phase margin alone cannot establish LPTV stability.
                       Rows labeled tian_sideband_0 give the frequency sweep. Rows labeled
                       floquet_multiplier give complex multipliers in descending magnitude.
                       Shooting requires --method trbdf2 (default) and at most 64 MNA unknowns.
                       --max-newton N sets the shooting iteration limit.
  --diff-probes Vp,Vn  Measure bidirectional Tian DM and CM gains (opposite mode closed).
                       Both zero-volt probes point from return to drive. For each mode,
                       T=(Y12+Y21)/(Y11+Y22) of its effective two-port. Conversion is the
                       opposite-mode drive voltage per unit series voltage injection
                       in orthonormal DM/CM coordinates. Warn above 0.1 V/V.
  --start HZ [--stop HZ --points N --scale lin|log]  Override the frequency grid.
Insert Vprobe with its positive terminal on the return side and negative terminal on the drive side.
Positive DC gain denotes negative feedback. Each crossing is reported on the first row at or above
its frequency, with phase margin in degrees or gain margin in dB. Empty margins indicate no crossing.";
const MC_HELP: &str = "Sample independent realizations of the deck parameters.
  --analysis dc|tran|ac|stb|hb|cosim  Emit one status row per trial. Default (flag omitted): legacy DC-OP.
DC (OP or one .dc axis) and tran report final probes and/or all matching .meas cards. AC reports the
final probe magnitude and/or .meas ac. STB uses the deck injection probe and reports the first
phase_margin_deg by default. --probe can select unity_gain_hz, phase_crossing_hz, gain_margin_db,
phase_margin_deg, or a final magnitude, phase_deg, real(T) or imag(T).
HB takes one --probe v(p), v(p,n) or i(branch), --fund HZ and --harmonics K (or an HB card).
  --harmonic H,...      Distinct HB bins (default 1). Each gives normalized hN_real, hN_imag,
                       hN_mag and, for N >= 2, hN_hd_dbc relative to the fundamental.
An absent measurement or crossing gives unresolved; solver errors give failed. Missing scalars
are empty in CSV and null in JSON.
Cosim requires --sv FILE --top MODULE --connect MAP. Select v(node), d(port), r(port) with
--probe. Each row includes .meas tran values, optional connect-map adc_spectrum and jitter metrics,
and the committed trajectory and event log hashes.
Use --sv-backend, --sv-bin, --mode, --tick, --max-step and --errpreset as in cosim.
Transient and cosim MC accept --noise-fmax, --noise-seed, --noise-flicker and --noise-scale as in sim.
Optionally sample a source using --source, --mean and --sigma. The DC sweep axis must be distinct.
  --source NAME         Independent voltage or current source to vary
  --probe EXPR          v(node) or i(branch), comma-separated in explicit dc, tran or ac
  --mean X --sigma S    Mean and standard deviation in volts or amperes
  --runs N              Number of trials, numbered from zero
  --variation MODE      Spectre statistics to sample: all (default), process, or mismatch.
                       For SPICE Gaussian expressions, mismatch samples the keyed deck draws.
  --seed N              Seed for MC trials (default 0). --param-seed overrides the deck seed.
  --threads N           Independent trial workers, 1 through 20 (default 20)";

pub(super) fn run(command: &str, args: Vec<String>) -> Result<()> {
    let command = if command == "sp"
        && args
            .iter()
            .any(|a| matches!(a.as_str(), "--p1db" | "--ip3" | "--blocker"))
    {
        "rf"
    } else {
        command
    };
    let envelope = match command {
        "rf" => args.windows(2).any(|a| a == ["--engine", "envlp"]),
        "hb" => args.iter().any(|a| a == "--envelope"),
        _ => false,
    };
    let (help, specific): (_, &[&str]) = match command {
        "acmatch" => (
            acmatch::HELP,
            &[
                "--probe",
                "--h",
                "--start",
                "--stop",
                "--points",
                "--scale",
                "--cmrr",
                "--psrr",
                "--num-source",
                "--den-source",
            ],
        ),
        "hbmatch" => (hbmatch::HELP, &["--probe", "--h"]),
        "tranmatch" => (tranmatch::HELP, tranmatch::FLAGS),
        "stbmatch" => (
            acmatch::STB_HELP,
            &["--probe", "--h", "--start", "--stop", "--points", "--scale"],
        ),
        "dcmatch" => (dcmatch::HELP, &["--probe", "--h"]),
        "sens" => (
            "Tabulate absolute derivatives for .sens V(out[,ref]) or I(branch).
  Append AC LIN|DEC|OCT count start stop to the card for phasor derivatives.
  --probe EXPR overrides the readout; --start HZ [--stop HZ --points N --scale lin|log] selects AC.
  Parameters are flattened R/C/L, controlled gains, mutual couplings, diode Is/Vt, switch Ron/Roff,
  OSDI instance W/L (meters), source DC values and explicit AC magnitudes/phases (degrees).",
            &["--probe", "--start", "--stop", "--points", "--scale"],
        ),
        "op" => (OP_HELP, &["--instance"]),
        "tf" => (TF_HELP, &[]),
        "pz" => (pz::HELP, &["--source", "--probe", "--poles-only"]),
        "xf" => (
            "Sweep unit-source gains using .xf V(out[,ref]) LIN|DEC|OCT count start stop.
  --probe V(out[,ref])  Select the output voltage
  --start HZ [--stop HZ --points N --scale lin|log]  Override the frequency grid.
Each frequency lists complex gain, magnitude and phase in degrees for every source.",
            &["--probe", "--start", "--stop", "--points", "--scale"],
        ),
        "gm-id" => (
            GM_ID_HELP,
            &["--instance", "--source", "--start", "--stop", "--step"],
        ),
        "dc" => (
            DC_HELP,
            &["--probe", "--source", "--start", "--stop", "--step"],
        ),
        "four" | "fft" => (
            crate::four::HELP,
            &[
                "--fundamental",
                "--probe",
                "--harmonics",
                "--noise-fmax",
                "--noise-seed",
                "--noise-flicker",
                "--noise-scale",
            ],
        ),
        "noise" => (
            NOISE_HELP,
            &[
                "--probe", "--source", "--start", "--stop", "--points", "--scale", "--top-k",
            ],
        ),
        "hb" | "rf" if envelope => (envelope::HELP, envelope::FLAGS),
        "hb" => (hb::HELP, hb::FLAGS),
        "rf" => (large_signal::HELP, large_signal::FLAGS),
        "sp" => (
            sp::HELP,
            &[
                "--start",
                "--stop",
                "--points",
                "--scale",
                "--mixed-mode",
                "--touchstone",
                "--touchstone-format",
            ],
        ),
        "stb" => (
            STB_HELP,
            &[
                "--probe",
                "--diff-probes",
                "--periodic",
                "--period",
                "--method",
                "--max-newton",
                "--start",
                "--stop",
                "--points",
                "--scale",
            ],
        ),
        "ac" => (
            AC_HELP,
            &[
                "--probe", "--source", "--start", "--stop", "--points", "--scale",
            ],
        ),
        "mc" => (
            MC_HELP,
            &[
                "--probe",
                "--source",
                "--mean",
                "--sigma",
                "--runs",
                "--noise-fmax",
                "--noise-seed",
                "--noise-flicker",
                "--noise-scale",
                "--analysis",
                "--variation",
                "--seed",
                "--threads",
            ],
        ),
        _ => unreachable!(),
    };
    let sweep_analysis = mismatch(command)
        || matches!(
            command,
            "op" | "dc" | "ac" | "xf" | "pz" | "noise" | "stb" | "sp" | "tf" | "hb" | "rf"
        );
    let typed_analysis = matches!(
        command,
        "dc" | "ac" | "xf" | "pz" | "tf" | "noise" | "stb" | "sp" | "hb" | "rf"
    );
    let typed_flags: &[&str] = if typed_analysis {
        &["--typed-vams", "--top"]
    } else {
        &[]
    };
    let mc_cosim = command == "mc" && args.windows(2).any(|w| w == ["--analysis", "cosim"]);
    let allowed = [
        &[
            "--netlist",
            "--osdi",
            "--format",
            "--parasitics",
            "--param-seed",
        ][..],
        if sweep_analysis {
            &["--threads"][..]
        } else {
            &[]
        },
        if envelope && command == "rf" {
            &["--engine"][..]
        } else if envelope {
            &["--envelope"][..]
        } else {
            &[]
        },
        if mc_cosim {
            &[
                "--sv",
                "--top",
                "--connect",
                "--mode",
                "--sync",
                "--tick",
                "--max-step",
                "--errpreset",
                "--wave-grid",
            ][..]
        } else {
            &[]
        },
        if mc_cosim {
            crate::digital::SV_FLAGS
        } else {
            &[]
        },
        if command == "hbmatch"
            || (command == "mc" && args.windows(2).any(|w| w == ["--analysis", "hb"]))
        {
            &["--fund", "--harmonics", "--harmonic", "--sens-harmonics"][..]
        } else {
            &[]
        },
        specific,
        typed_flags,
    ]
    .concat();
    let Some(flags) = parse_flags(args, &allowed)? else {
        println!("Usage: zams {command} --netlist FILE [OPTIONS]\n{help}\n{COMMON_HELP}");
        if !envelope && matches!(command, "hb" | "rf") {
            println!("{}", envelope::HELP);
        }
        if mismatch(command) {
            println!("  --threads N           Workers, 1 through 20. Parallelize sweep points first, then draw sites.");
        } else if command == "pz" {
            println!("  --threads N           Workers for deck points or independent solves, 1 through 20 (default 20).");
        } else if sweep_analysis {
            println!("  --threads N           Sweep workers, 1 through 20 (default 20). Parallelize deck points first, then frequencies for a single point.");
        }
        if typed_analysis {
            println!(
                "  --typed-vams FILE     Bind a typed VAMS analog law to same-named deck nodes
  --top MODULE          Select the top module in the typed VAMS source"
            );
        }
        return Ok(());
    };
    if command == "stb" {
        if flags.contains_key("--periodic") {
            required(&flags, "--period")?;
            if flags.contains_key("--diff-probes") {
                return Err("--periodic requires a single series probe".into());
            }
        } else if ["--period", "--method", "--max-newton"]
            .iter()
            .any(|k| flags.contains_key(*k))
        {
            return Err("STB shooting options require --periodic".into());
        }
    }
    run_flags(
        if envelope { "envlp" } else { command },
        flags,
        sweep_analysis,
    )
}

pub(super) fn hb_pnoise(mut flags: Flags) -> Result<()> {
    flags.insert("--pnoise".into(), String::new());
    run_flags("hb", flags, true)
}

pub(super) fn cosim_sweep(flags: &Flags) -> Result<()> {
    mc::cosim::scalar_sweep(flags, json_format(flags)?)
}

fn json_format(flags: &Flags) -> Result<bool> {
    match flags.get("--format").map(String::as_str).unwrap_or("csv") {
        "csv" => Ok(false),
        "json" => Ok(true),
        _ => Err("--format requires csv or json".into()),
    }
}

fn run_flags(command: &str, mut flags: Flags, sweep_analysis: bool) -> Result<()> {
    if command == "mc" {
        if let Some(seed) = flags.get("--seed").cloned() {
            flags.entry("--param-seed".into()).or_insert(seed);
        }
    }
    let json = json_format(&flags)?;
    // The Spectre deck may select noise or PXF after elaboration. Keep
    // the meters available for noise and hide them in the PXF source table.
    let possible_hb_noise = command == "hb"
        && (!flags.contains_key("--sens") || flags.contains_key("--pnoise"))
        && !["--spectrum", "--pac", "--pxf", "--sp"]
            .iter()
            .any(|k| flags.contains_key(*k));
    let mc_analysis = flags.get("--analysis").map(String::as_str);
    if mc_analysis == Some("cosim") {
        return mc::cosim::run(&flags, json);
    }
    if mc_analysis.is_some_and(|a| !matches!(a, "dc" | "tran" | "ac" | "stb" | "hb")) {
        return Err("--analysis requires dc, tran, ac, stb, hb or cosim".into());
    }
    if command == "mc"
        && mc_analysis != Some("tran")
        && flags.keys().any(|k| k.starts_with("--noise-"))
    {
        return Err("MC transient noise flags require --analysis tran".into());
    }
    let (cards, parasitics) = crate::deck::load_inputs(
        Path::new(required(&flags, "--netlist")?),
        &flags,
        possible_hb_noise || (flags.contains_key("--nf") && flags.contains_key("--top-k")),
        match command {
            "mc" => mc_analysis,
            "op" | "gm-id" => Some("dc"),
            "acmatch" | "dcmatch" | "hbmatch" => Some(command),
            "tranmatch" | "four" | "fft" => Some("tran"),
            "stbmatch" => Some("stb"),
            "envlp" => Some("envlp"),
            "dc" | "ac" | "stb" | "sp" | "noise" | "tf" | "xf" | "pz" | "hb" => Some(command),
            _ => None,
        },
    )?;
    let grid = mismatch(command).then(crate::front::DrawLedger::default);
    let mut plan = DeckPlan::with_grid_ledger(&cards, &flags, parasitics, grid.as_ref())?;
    let shooting = command == "rf" && flags.get("--engine").is_none_or(|s| s == "shooting");
    if !matches!(command, "four" | "fft" | "tranmatch")
        && !shooting
        && !flags.contains_key("--periodic")
        && mc_analysis != Some("tran")
    {
        plan.line_domain = crate::mtline::Domain::Frequency;
    }
    if flags.contains_key("--touchstone") && plan.template.point_count() != 1 {
        return Err("a Touchstone file requires a single deck point".into());
    }
    // Preserve the default serial shooting sweep. HB can use the thread
    // budget for independent deck points or for harmonic factorizations.
    let serial_rf = shooting && !flags.contains_key("--threads");
    let budget = if (sweep_analysis && !serial_rf) || command == "mc" {
        threads(&flags)?
    } else {
        1
    };
    sweep::run(&plan, command, &flags, json, budget)
}

/// Use the shooting card's scoped probe and frequency grid for the HB engine.
pub(super) fn promote_pnoise_card(deck: &mut LoadedDeck) {
    deck.rf.hb_readouts.remove("hbnoise");
    deck.grids.remove("hbnoise");
    if let Some(card) = deck.rf.hb_readouts.remove("pnoise") {
        deck.rf.hb_readouts.insert("hbnoise".into(), card);
        if let Some(grid) = deck.grids.remove("pnoise") {
            deck.grids.insert("hbnoise".into(), grid);
        }
    }
}

/// Delay and distributed channel history cannot be carried on a shooting
/// orbit. Use the same frequency-domain fold as the HB readout for these decks.
pub(super) fn line_pnoise(deck: &LoadedDeck, mut flags: Flags, period: f64) -> Result<()> {
    // The shooting start time has already been checked. In HB this flag
    // would request a frequency sweep and conflict with --frequency.
    flags.remove("--start");
    flags.insert("--pnoise".into(), String::new());
    flags.insert("--fund".into(), period.recip().to_string());
    let mut table = Table::for_flags(&flags)?;
    hb::run(deck, &flags, &mut table, threads(&flags)?)?;
    table.write(std::io::stdout().lock())
}

fn run_point(
    command: &str,
    mut deck: LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    frequency_workers: usize,
) -> Result<()> {
    if matches!(command, "four" | "fft") {
        return four_table(deck, flags, table, command == "fft");
    }
    if command == "hb" {
        if flags.contains_key("--engine") && deck.rf.hb_readouts.contains_key("pnoise") {
            promote_pnoise_card(&mut deck);
        }
        return hb::run(&deck, flags, table, frequency_workers);
    }
    if command == "rf" {
        return large_signal::run(&mut deck, flags, table, frequency_workers);
    }
    if command == "sp" {
        return sp::run(&deck, flags, table, frequency_workers);
    }
    if command == "sens" {
        return sens::run(&deck, flags, table);
    }
    if command == "tf" {
        return transfer_function(&deck, table);
    }
    if command == "pz" {
        return pz::run(&deck, flags, table, frequency_workers);
    }
    if command == "xf" {
        return lti::xf(deck, flags, table, frequency_workers);
    }
    if matches!(command, "ac" | "noise" | "stb") {
        return lti::run(command, &deck, flags, table, frequency_workers);
    }
    if matches!(command, "op" | "gm-id") || (command == "dc" && !flags.contains_key("--probe")) {
        let sweep = if command == "op" {
            None
        } else {
            dc_sweep(&deck, flags)?
        };
        if command == "gm-id" && sweep.is_none() {
            return Err("gm-id requires a .dc card or source sweep options".into());
        }
        if command == "dc" && sweep.is_none() && !deck.op {
            return Err(
                "dc requires --probe or an operating-point analysis card (.op or .dc)".into(),
            );
        }
        if let Some(sweep) = &sweep {
            sweep.set_start(&mut deck)?;
        }
        return op::table(
            &deck,
            flags.get("--instance").map(String::as_str),
            sweep,
            table,
        );
    }
    let probe = Probe::parse(required(flags, "--probe")?)?;
    match command {
        "dc" => dc(deck, &probe, flags, table, frequency_workers),
        _ => unreachable!(),
    }
}

fn four_table(deck: LoadedDeck, flags: &Flags, table: &mut Table, fft: bool) -> Result<()> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let circuit = circuit(&deck)?;
    let mut config = deck.noise_config(&circuit, flags, stop)?;
    let harmonics = flags
        .get("--harmonics")
        .map(|v| v.parse::<usize>())
        .transpose()?
        .unwrap_or(crate::four::DEFAULT_HARMONICS);
    let override_request;
    let requests = if flags.contains_key("--fundamental") || flags.contains_key("--probe") {
        override_request = crate::four::Request::new(
            scalar(flags, "--fundamental")?,
            required(flags, "--probe")?,
            str::to_owned,
            str::to_owned,
        )?;
        std::slice::from_ref(&override_request)
    } else {
        &deck.four
    };
    if requests.is_empty() {
        return Err("expected a .four card or --fundamental and --probe".into());
    }
    let mut readings = requests
        .iter()
        .map(|r| {
            crate::four::Reading::start(
                r,
                harmonics,
                fft,
                deck.tran_start,
                stop,
                &circuit,
                &mut config,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let resistances = deck.resistances(&circuit)?;
    let mut sim = resistances.start(circuit, config, vec![])?;
    let initial = sim.snapshot()?;
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        resistances.check_endpoint(&sim, &step)?;
        for r in &mut readings {
            r.observe(&step);
        }
    }
    for r in readings {
        spectrum_table(r.finish(&mut sim, &initial)?, table)?;
    }
    Ok(())
}

fn spectrum_table(spectrum: crate::four::Spectrum, table: &mut Table) -> Result<()> {
    table.columns(
        [
            "probe",
            "fundamental_hz",
            "harmonic",
            "frequency_hz",
            "amplitude",
            "phase_deg",
            "thd_percent",
        ]
        .map(String::from),
    )?;
    let probe = if table.json {
        crate::quoted(&spectrum.label)
    } else {
        format!("\"{}\"", spectrum.label.replace('"', "\"\""))
    };
    for (k, hz, amplitude, phase) in spectrum.harmonics() {
        table.row(&format!(
            "{probe},{},{k},{hz},{amplitude},{phase},{}",
            spectrum.hz, spectrum.thd
        ));
    }
    Ok(())
}

fn required<'a>(flags: &'a Flags, key: &str) -> Result<&'a str> {
    flags
        .get(key)
        .map(String::as_str)
        .ok_or_else(|| format!("missing {key}").into())
}

fn scalar(flags: &Flags, key: &str) -> Result<f64> {
    number(key, required(flags, key)?)
}

fn count(flags: &Flags, key: &str) -> Result<u64> {
    required(flags, key)?
        .parse::<u64>()
        .ok()
        .filter(|&n| n > 0 && n <= 1 << 53)
        .ok_or_else(|| {
            format!("{key} requires a positive, exactly representable sample count").into()
        })
}

fn circuit(deck: &LoadedDeck) -> Result<Circuit> {
    // As for sim, deck libraries and --osdi name trusted native models.
    deck.circuit()
}

// Stage the table until every point succeeds, including a failed late corner.
#[derive(Default)]
pub(crate) struct Table {
    pub(crate) json: bool,
    diagnostics: Vec<u8>,
    // A changed schema fails at the original position among point diagnostics.
    columns_at: usize,
    prefix: String,
    columns: Vec<String>,
    rows: String,
    mc_files: Vec<std::path::PathBuf>,
}
impl Table {
    pub(crate) fn phase_spectrum(
        &mut self,
        f0: f64,
        offsets: &[f64],
        mut compute: impl FnMut(f64) -> zams_solve::Result<zams_solve::HbPhaseNoisePoint>,
    ) -> Result<()> {
        self.columns(
            [
                "offset_hz",
                "l_dbc_per_hz",
                "f0_hz",
                "phase_psd",
                "flicker_phase_psd",
            ]
            .map(String::from),
        )?;
        for &df in offsets {
            let p = compute(df)?;
            let db = if self.json && p.l_dbc_per_hz == f64::NEG_INFINITY {
                "null".into()
            } else {
                p.l_dbc_per_hz.to_string()
            };
            self.row(&format!(
                "{df},{db},{f0},{},{}",
                p.phase_psd, p.flicker_phase_psd
            ));
        }
        Ok(())
    }

    pub(crate) fn for_flags(flags: &Flags) -> Result<Self> {
        Ok(Self {
            json: json_format(flags)?,
            ..Self::default()
        })
    }

    pub(crate) fn columns(&mut self, columns: impl IntoIterator<Item = String>) -> Result<()> {
        let columns = columns.into_iter().collect::<Vec<_>>();
        if !self.columns.is_empty() && self.columns != columns {
            return Err("inconsistent sweep output columns".into());
        }
        self.columns_at = self.diagnostics.len();
        self.columns = columns;
        Ok(())
    }
    pub(crate) fn missing(&self) -> &'static str {
        if self.json {
            "null"
        } else {
            ""
        }
    }
    fn delimiters(&self, first: bool) -> (&'static str, &'static str) {
        match (self.json, first) {
            (false, _) => ("", ""),
            (true, true) => ("[", "]"),
            (true, false) => (",[", "]"),
        }
    }
    pub(crate) fn row(&mut self, fields: &str) {
        let (open, close) = self.delimiters(self.rows.is_empty());
        self.rows.push_str(open);
        self.rows.push_str(&self.prefix);
        self.rows.push_str(fields);
        self.rows.push_str(close);
        self.rows.push('\n');
    }
    fn numeric<const N: usize>(&mut self, columns: [String; N], rows: &[[f64; N]]) -> Result<()> {
        self.columns(columns)?;
        for row in rows {
            if row.iter().any(|v| !v.is_finite()) {
                return Err("non-finite analysis result".into());
            }
            self.row(
                &row.iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
            );
        }
        Ok(())
    }
}

fn transfer_function(deck: &LoadedDeck, table: &mut Table) -> Result<()> {
    let tf = deck.tf.as_ref().ok_or("tf requires a .tf card")?;
    let c = circuit(deck)?;
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    let result = c.dc_transfer_function(&tf.output, &tf.input, &Backend::Auto)?;
    table.columns(["gain", "rin", "rout"].map(String::from))?;
    let resistance = |r: f64| {
        if table.json && r.is_infinite() {
            "null".into()
        } else {
            r.to_string()
        }
    };
    table.row(&format!(
        "{},{},{}",
        result.gain,
        resistance(result.r_in),
        resistance(result.r_out)
    ));
    Ok(())
}

struct SourceSweep {
    inner: DcSweep,
    outer: Option<DcSweep>,
}

impl SourceSweep {
    fn set_start(&self, deck: &mut LoadedDeck) -> Result<()> {
        deck.set_dc_source(&self.inner.source, self.inner.start)?;
        if let Some(outer) = &self.outer {
            deck.set_dc_source(&outer.source, outer.start)?;
        }
        Ok(())
    }
}

const NESTED_COLUMNS: [&str; 2] = ["outer_value", "inner_value"];

fn dc_sweep(deck: &LoadedDeck, flags: &Flags) -> Result<Option<SourceSweep>> {
    if ["--source", "--start", "--stop", "--step"]
        .iter()
        .any(|k| flags.contains_key(*k))
    {
        return Ok(Some(SourceSweep {
            inner: DcSweep {
                source: deck.name(required(flags, "--source")?).into(),
                start: scalar(flags, "--start")?,
                stop: scalar(flags, "--stop")?,
                step: scalar(flags, "--step")?,
            },
            outer: None,
        }));
    }
    Ok(deck.dc.clone().map(|inner| SourceSweep {
        inner,
        outer: deck.dc2.clone(),
    }))
}

fn dc(
    mut deck: LoadedDeck,
    probe: &Probe,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let circuit = |deck: &LoadedDeck| -> Result<Circuit> {
        let c = deck.circuit()?;
        c.set_osdi_workers(workers);
        Ok(c)
    };
    let Some(sweep) = dc_sweep(&deck, flags)? else {
        let mut c = circuit(&deck)?;
        let x = deck
            .resistances(&c)?
            .operating_point(&mut c, 0., None, None)?;
        return table.numeric(
            [probe.to_string()],
            &[[voltage(&x, deck.resolve(probe, &c)?)]],
        );
    };
    sweep.set_start(&mut deck)?;
    if let Some(outer) = sweep.outer {
        let c = circuit(&deck)?;
        let node = deck.resolve(probe, &c)?;
        let resistances = deck.resistances(&c)?;
        let sweep_result = c.dc_sweep_nested(&sweep.inner, &outer, &Backend::Auto);
        let points = resistances.sweep_result(sweep_result, &c)?;
        table.columns(
            NESTED_COLUMNS
                .map(String::from)
                .into_iter()
                .chain([probe.to_string()]),
        )?;
        for row in points.chunk_by(|a, b| a.outer == b.outer) {
            let mut measures = crate::measure::start(&deck.measures, "dc", &c)?;
            for point in row {
                resistances.check(0., &point.x)?;
                deck.check_swept_bias(&c, &point.x)?;
                let value = voltage(&point.x, node);
                if !value.is_finite() {
                    return Err("non-finite analysis result".into());
                }
                table.row(&format!("{},{},{value}", point.outer, point.inner));
                for m in &mut measures {
                    m.sample(point.inner, |n| voltage(&point.x, n));
                }
            }
            if !measures.is_empty() {
                writeln!(table.diagnostics, "{}={}", outer.source, row[0].outer)?;
                crate::measure::report(&measures, &mut table.diagnostics)?;
            }
        }
        return Ok(());
    }
    let sweep = sweep.inner;
    let values = sweep.values()?;
    let source = sweep.source;
    let mut rows: Vec<[f64; 2]> = Vec::new();
    let mut previous: Option<Vec<f64>> = None;
    let mut c = circuit(&deck)?;
    let node = deck.resolve(probe, &c)?;
    let mut measurements = crate::measure::start(&deck.measures, "dc", &c)?;
    let resistances = deck.resistances(&c)?;
    for value in values {
        let x = resistances
            .operating_point(&mut c, 0., previous.as_deref(), Some((&source, value)))
            .map_err(|e| format!("DC solve at {source}={value}: {e}"))?;
        deck.check_swept_bias(&c, &x)?;
        rows.push([value, voltage(&x, node)]);
        for m in &mut measurements {
            m.sample(value, |n| voltage(&x, n));
        }
        previous = Some(x);
    }
    crate::measure::report(&measurements, &mut table.diagnostics)?;
    table.numeric(["source_value".into(), probe.to_string()], &rows)
}

const SPLITMIX_GAMMA: u64 = 0x9e3779b97f4a7c15;

// SplitMix64 finalizer.
pub(crate) fn splitmix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

// Midpoints on a 52-bit grid stay strictly inside (0, 1), even after
// conversion to f64, so Box-Muller never takes log(0).
pub(crate) fn uniform(state: &mut u64) -> f64 {
    *state = state.wrapping_add(SPLITMIX_GAMMA);
    ((splitmix64(*state) >> 12) as f64 + 0.5) / (1u64 << 52) as f64
}

pub(super) fn standard_normal(seed: &mut u64) -> f64 {
    (-2. * uniform(seed).ln()).sqrt() * (TAU * uniform(seed)).cos()
}

// Box–Muller uses two uniform counters for each normal variate.
pub(super) fn normal_at(key: u64, counter: u64) -> f64 {
    let mut state = key.wrapping_add(counter.wrapping_mul(2).wrapping_mul(SPLITMIX_GAMMA));
    standard_normal(&mut state)
}

pub(super) fn threads(flags: &Flags) -> Result<usize> {
    Ok(flags.get("--threads").map_or(Ok(20), |s| {
        s.parse::<usize>()
            .ok()
            .filter(|n| (1..=20).contains(n))
            .ok_or("--threads requires an integer from 1 through 20")
    })?)
}
