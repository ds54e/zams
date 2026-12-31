use crate::deck::{DeckPlan, LoadedDeck, Probe};
use crate::wave::raw;
use crate::{number, Result};
use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::fmt::Write as _;
use std::io::Write;
use std::path::Path;
use zams_cli::phase_counters::PhaseCounters;
use zams_solve::linear::Backend;
use zams_solve::{voltage, Circuit, DcSweep};

mod acmatch;
mod all_op;
#[path = "campaign/run.rs"]
pub(crate) mod campaign;
mod dcmatch;
mod envelope;
mod grid;
pub(crate) mod groups;
pub(super) mod hb;
mod hbmatch;
pub(crate) mod info;
mod large_signal;
mod loops;
mod lti;
mod lut;
pub(crate) use lti::{ac_columns, fixed_grid, phasor_row};
pub(crate) use lti::{noise_nodes, prepare_sweep, OsdiNoiseNames};
mod mc;
pub(super) use mc::scalar::mc_schema_runs;
mod network_file;
pub(super) mod op;
pub(crate) mod passive_step;
mod passivity;
pub(crate) mod pz;
mod screening;
pub(super) mod sens;
mod sp;
mod stb_eye;
mod sweep;
pub(super) use sweep::qualify_axes;
pub(crate) mod pex;
mod pll_noise;
mod tdnoise;
mod tranmatch;
pub(crate) mod wire;

fn mismatch(command: &str) -> bool {
    matches!(
        command,
        "acmatch" | "dcmatch" | "hbmatch" | "stbmatch" | "tranmatch"
    )
}

type Flags = BTreeMap<String, String>;

struct RawOutput<'a> {
    path: &'a Path,
    encoding: raw::Encoding,
}

impl RawOutput<'_> {
    fn publish(self, write: impl FnOnce(&Path) -> std::io::Result<()>) -> Result<()> {
        let path = crate::regular_output_path(self.path).map_err(crate::outcome::output)?;
        write(&path).map_err(crate::outcome::output)?;
        crate::outcome::artifact(&path, &path, true).map_err(crate::outcome::output)
    }
}

// These builders publish a complete file. Never let independent deck
// points race to replace the same destination.
fn raw_output<'a>(deck: &LoadedDeck, flags: &'a Flags) -> Result<Option<RawOutput<'a>>> {
    let path = match (flags.get("--raw-out"), flags.get("-o")) {
        (None, None) => return Ok(None),
        (Some(_), Some(_)) => return Err("choose either --raw-out or -o".into()),
        (Some(path), None) => Path::new(path),
        (None, Some(path)) => {
            let path = Path::new(path);
            if !path
                .extension()
                .is_some_and(|ext| ext.eq_ignore_ascii_case("raw"))
            {
                return Err("-o requires a .raw file".into());
            }
            path
        }
    };
    if !deck.coordinates.is_empty() {
        return Err("--raw-out requires a single deck point for this analysis".into());
    }
    let dest = zams_cli::publish::regular_output_path(path).map_err(crate::outcome::output)?;
    if deck.inputs.contains(&dest) {
        return Err(format!("output would overwrite input {}", path.display()).into());
    }
    if let Some(other) = flags.get("--touchstone") {
        if crate::output_path(Path::new(other)).map_err(crate::outcome::output)? == dest {
            return Err("duplicate RAW and Touchstone output".into());
        }
    }
    let encoding = if flags.contains_key("--raw-ascii") {
        raw::Encoding::Ascii
    } else {
        raw::Encoding::Binary
    };
    Ok(Some(RawOutput { path, encoding }))
}

// Sweep workers receive the CLI flags. This private prefix cannot be a CLI flag.
const CONTROL_DESTINATION: &str = "control destination ";

const COMMON_HELP: &str =
    "  --netlist FILE        Input SPICE deck (native model libraries must be trusted)
  --temp C[,C...]       Override SPICE operating temperatures in Celsius.
  --set NAME=VALUE      Override a SPICE parameter (repeat for other names, comma-list to sweep).
  --param-seed N       Seed for Gaussian deck parameters (default 0)
  --parasitics FILE     Stamp a DSPF or SPEF RC extraction into the circuit
  --dspf FILE          Replace one matching SPICE cell with its DSPF devices and RC
  --collapse-shorts    Collapse sub-microohm RC taps within a 1 microohm component budget
  --osdi FILE           Load model libraries in order (repeat or comma-separate)
  --spiceinit PATH      Select a startup file and trust its directory for relative osdi paths
  --format csv|json     Output on stdout (default csv). JSON contains columns and rows.";
const DC_HELP: &str = "Solve the deck's .dc sweep, or a single operating point if absent.
  --forensics-out FILE  Write zams.forensics/1 JSON on a DC solve failure. Worker count goes to stderr.
  --threads auto|N      Worker budget, 1 through 256 (default 20).
  --all-op              Search for distinct DC roots at one bias (non-exhaustive).
  --seeds N             Independent starts for --all-op (default 25).
  --max-ops N           Fail if more than N roots are found.
  --parallel-dc [on|off] Use workers for independent deck points or within one solve
                       (default on). Off limits the entire analysis to one worker.
                       Source biases stay in order to preserve continuation and hysteresis.
  --source NAME --start X --stop Y --step D   Override the deck sweep.
  --probe EXPR          Select v(node) or i(branch).
  --instance NAME       Select one flattened device for the operating-point table.
Choose either --probe or --instance. Without --probe or --raw-out, .op and .dc
decks default to the device table unless .option savecurrents adds branch currents to saved signals.
Sweep values are volts or amperes. Stepped sweeps stop on the step grid.
For .dc SRC LIST VALUE ..., points run in the order given, including repeats.
DC AVG, RMS and INTEG weight each segment by the absolute change in source value.
For .dc SRC1 START STOP STEP SRC2 START STOP STEP, SRC1 varies fastest.
Nested tables list outer_value (SRC2), then inner_value (SRC1). Each .temp runs the full grid.";
const TF_HELP: &str = "Solve .tf V(out[,ref]) input or .tf I(Vsource) input at the deck's DC bias.
Report signed gain and input and output resistances in ohms. Infinite resistance is inf in CSV
and null in JSON.";
const OP_HELP: &str = "Solve the DC bias. Accepts zams op FILE or --netlist FILE.
  --forensics-out FILE  Write zams.forensics/1 JSON on a DC solve failure. Worker count goes to stderr.
Show named node voltages and signed branch currents for ordinary circuits.
Native OSDI decks default to device variables. .option savecurrents adds branch currents to saved signals.
  --probe EXPR          Select signals for --raw-out.
  --devices             Select the native OSDI operating-point table.
  --instance NAME       Select one flattened native instance.";
const GM_ID_HELP: &str = "For pygmid export use -o FILE.mat|FILE.npy [--corner NAME=FILE ...]
  --lut-axes L=len,VGS=vg,VDS=vd,VSB=body   Map --set parameters and nested .dc sources
Tabulate gm/|Id| and operating-point variables over the deck's .dc sweep.
  --instance NAME       Select one flattened instance (default all)
  --source NAME --start X --stop Y --step D   Override the deck sweep.";
const AC_HELP: &str = "Linearize at the deck's DC operating point and solve its AC phasors.
  --probe EXPR          Select v(node) or i(branch) (required unless using --raw-out)
  --source NAME         Apply a unit AC phasor (1 V or 1 A, zero phase)
  --strict-dc-float     Require a conductive DC reference at every frequency.
  --recycle             Reuse LU factors and Krylov vectors across positive frequencies.
                        Requires a fixed G + jωC model without delays or scattering.
                        JSON reports LU counts, hits and row errors in summary.ac_recycling.
  --start HZ            First frequency (alone for a single frequency)
  --stop HZ --points N  Last frequency and total number of samples, endpoints included
  --scale lin|log       Linear or logarithmic spacing (default log)
Without overrides, use the deck AC phasors and .ac frequency grid.
With ngspice voltage ports and no .ac card, use the .sp grid.";
const NOISE_HELP: &str =
    "Compute one-sided power spectra using .noise V(out[,ref]) input LIN|DEC|OCT count start stop.
  --tdnoise --probe V(out) --threshold V [--direction rising|falling|either] [--occurrence N]
            [--trigger V(clk) --trigger-threshold V --trigger-direction EDGE --trigger-occurrence N]
  --sample-phase SEC --probe V(hold)   Sample terminal noise from a quiet initial state
  --comparator --source Vin --probe V(p,n) --strobe SEC --regen-tau SEC [--reference-v V]
            [--sample-phase SEC --sample-probe V(hold)]
            [--clock Vclk --held V --input V(in) --next-sample SEC]
  Transient modes use a .tran deck and accept --flicker [--noise-fmax HZ].
  --probe V(out[,ref])  Override the output voltage (output PSD in V²/Hz)
  --sens               Differentiate output PSD and noise figure (dB) at each frequency.
                       Rank flattened R, C, L, MOS1 W/L and other supported parameters
                       by absolute d(NF_dB)/dp in SI units. --top-k limits this ranking.
  --ngspice-compat     Default RF port thermal noise to off. Native .noise defaults to
                       noise=on noisetemp_k=290. A port setting overrides .options portnoise.
  --rs OHM|NAME        With --sens, use a fixed resistance or track a named resistor or
                       port. Ordinary V and I inputs default to 50 ohms at circuit
                       temperature. A fixed reference adds source noise to the noise
                       factor unless matching noisy resistance is in series with V
                       (one or both legs) or across I. A named noiseless resistor
                       sets the reference and adds its thermal noise to the factor.
                       Output PSD includes only deck noise. See summary.noise_reference
                       in JSON for the source noise selection (added or in_deck).
                       RF inputs default to their Z0 at 290 K. Noise figure
                       excludes the source port and the first other port across the
                       output nodes. Other terminations contribute to DUT noise.
                       Omit --group-by, --modal-cert and RAW output. Use --format json
                       for all rows. --json records one solver worker per frequency.
  --modal-cert         Use certified modal RC reduction for total frequency-domain noise.
                       Omit --group-by and --top-k. Ineligible circuits and uncertified
                       frequencies use full solves. --json reports modes, certified points,
                       retries and residuals per deck point in summary.modal_cert.
  --group-by instance|subckt|net   Aggregate source PSD by owner
  --top-k N            Report the N largest source contributions per frequency
  --source NAME        Refer input PSD to this source (V²/Hz or A²/Hz)
  --start HZ [--stop HZ --points N --scale lin|log]  Override the frequency grid.";
const STB_HELP: &str =
    "Measure directed double-injection loop gain using .stb Vprobe LIN|DEC|OCT count start stop.
  --loops              Find feedback paths and measure bidirectional Tian margins.
                       Report the lowest phase and gain margins independently,
                       each with its crossing frequency. Include extracted RC paths.
  --max-loops N        Limit automatic probes (default 32). Omitted loops exit 5.
  --tian               Use bidirectional gain with a manual probe.
  By default single-probe stb uses directed gain (Y12-Y21)/(Y11+Y22+2Y21).
  --sens NAME[,NAME...]  Rank adjoint derivatives of phase and gain margins and both
                       crossing frequencies instead of printing the sweep. Use flattened
                       card parameters such as Cc,Rload,M6.w on one manual probe.
                       Requires a stable loop and unique falling unity and -180 degree
                       crossings on a DEC or OCT sweep. Log overrides set minimum density.
                       Rank by absolute normalized impact (nominal times signed derivative).
                       Incompatible with --loops, --fra, --periodic, --diff-probes and RAW.
  --probe Vprobe       Select a zero-volt source inserted in series with the loop
  --fra                Single-tone closed-loop FRA. Probe points from return to drive.
  --ret-ref NODE --drv-ref NODE  Kelvin references for voltage ratio (both default 0)
  --fra-volts V --fra-amps A     Peak injection amplitudes (defaults 1m and 1u)
  --linearity-tol X    Relative complex change allowed at half drive (default 0.01)
                       Use --period T and .tran for switching, f = p/(qT) <= 0.45/T.
  --periodic --period T  Shoot the forced orbit on the deck's .tran mesh (T in seconds).
                       Report bidirectional Tian sideband-0 margins and discrete closed-loop Floquet multipliers.
                       In the LTI limit Tian gain is (Y12+Y21)/(Y11+Y22), so reverse
                       transmission can give different margins from directed stb.
                       A scalar phase margin alone cannot establish LPTV stability.
                       Rows labeled tian_sideband_0 give the frequency sweep. Rows labeled
                       floquet_multiplier give complex multipliers in descending magnitude.
                       Shooting requires --method trbdf2 (default). Above 64 MNA unknowns,
                       report eight leading multipliers with residuals. If Arnoldi fails,
                       retry with the full spectrum through 512 unknowns.
                       --max-newton N sets the shooting iteration limit.
  --startup SEC        Advance to the first shooting strobe for --periodic or
                       --fra with --period (default 0). --start still selects Hz.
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
  --analysis op|dc|tran|ac|stb|hb|cosim  Default op solves one bias without sweeping.
                       Use --analysis dc for .meas dc on a deck with a .dc sweep.
  --uic                 Skip DC initialization for --analysis tran, as in sim.
DC (OP or one .dc axis) and tran report final probes and/or all matching .meas cards. AC reports the
final probe magnitude and/or .meas ac. STB reports the lowest phase_margin_deg by default.
Each margin uses its own worst crossing and frequency. --probe can select unity_gain_hz,
phase_crossing_hz, gain_margin_db, phase_margin_deg, or a final magnitude, phase_deg, real(T) or imag(T).
HB takes one --probe v(p), v(p,n) or i(branch), --fund HZ and --harmonics K (or an HB card).
  --harmonic H,...      Distinct HB bins (default 1). Each gives normalized hN_real, hN_imag,
                       hN_mag and, for N >= 2, hN_hd_dbc relative to the fundamental.
                       HD is unresolved when the carrier is below numerical resolution.
                       Sampling a SIN or Spectre type=sine source changes only its offset.
                       HB rejects --source on other waveforms even with an explicit DC bias.
  --autonomous         Select free-running HB. Supply an HB card or --fund HZ,
                       --harmonics K and --probe V(node). Use --band LO,HI for the
                       accepted frequency range and --initial-amplitude V for startup.
  --max-swing V        Maximum allowed half peak-to-peak voltage. osc_state is
                       0 ok, 1 no_start, 2 wrong_mode, 3 overdrive or 4 squegging.
                       Only state 0 contributes measurements or passes specs.
                       Unresolved solves count as failed and cause a nonzero exit.
An absent measurement or crossing gives unresolved; solver errors give failed. Missing scalars
are empty in CSV and null in JSON.
Cosim requires --top MODULE --connect MAP and a design from --sv FILE, -f PROJECT.f or --veryl FILE.
Combine --veryl with --sv or -f for mixed Veryl/SV on Celox. Filelist sources precede --sv.
Select v(node[,ref]), d(port), r(port) with --probe. Each row includes .meas tran values, optional connect-map adc_spectrum and jitter metrics,
and the committed trajectory and event log hashes.
Use --digital-backend, --digital-bin, --mode, --tick, --max-step and --errpreset as in cosim.
Named islands have independent local draws and share Spectre process variation.
Binding cosim map checks can mark a row failed or unresolved independently of yield.
Transient and cosim MC accept --noise-fmax, --noise-fmin, --noise-seed, --noise-flicker and --noise-scale as in sim.
Each trial derives its noise seed from the base seed and run number. Run zero uses the base seed.
Optionally sample a source using --source, --mean and --sigma. The DC sweep axis must be distinct.
In tran and cosim, the draw replaces the selected waveform for the entire trial.
  --source NAME         Independent voltage or current source to vary
  --probe EXPR          v(node) or i(branch), comma-separated in op, dc, tran or ac
  --mean X --sigma S    Mean and standard deviation in volts or amperes
  --runs N              Number of trials (alias --numruns), numbered from zero
  --firstrun N          First ordinary scalar trial, one-based (default 1).
                       The run column and random streams start at N minus one.
  --method ais|sorm     Estimate rare failure at OP or the final DC bias (cold start).
                       Use gauss/agauss, Spectre statistics or --source with positive --sigma.
                       Require a strictly passing nominal and a probe spec, e.g. --spec 'v(out) > 0.4'.
                       AIS uses --runs N (N >= 2) for the union of failed specs. It reports p_fail,
                       sigma, approximate 95% limits, effective sample sizes and variance reduction.
                       SORM takes one spec. It reports FORM beta, Hohenbichler-Rackwitz probability
                       and sigma, curvatures and the MPP in independent standard-normal coordinates.
                       SORM needs no draws. Optional --runs N adds N draws per proposal for validation.
                       Both report total DC solves. Omit --method for ordinary Monte Carlo.
  --method qmc|mlmc     Estimate one mean at OP, the final cold DC bias or the end of a transient.
                       Select one --probe or a single .meas tran. Use Gaussian deck parameters,
                       Spectre statistics or --source with positive --sigma. Any failed draw aborts.
  --replicates R        QMC uses R independent scrambled Sobol nets (default 8, minimum 2).
                       Split --runs N evenly, with a power of two >= 2 points per net.
                       Reports replicate standard error, percentiles and variance reduction vs MC.
                       One optional --spec adds a failure probability and its standard error.
  --levels L            MLMC uses 2 to 6 levels (default 3). Each refinement divides the
                       transient maximum step or DC Newton tolerances by four to the deck limits.
  --pilot P             MLMC planning draws per level (default 8, minimum 4). --runs N budgets
                       N nominal fine solves including calibration and pilot. Actual work varies.
                       Reports level counts and variances, total SE, last correction and speedup.
                       QMC and MLMC produce summary rows only and exclude transient noise.
  --raw-out FILE.raw    Write one SPICE3 plot per trial for one deck point (except cosim).
  --variation MODE      Spectre statistics to sample: all (default), process, or mismatch.
                       For SPICE Gaussian expressions, mismatch samples the keyed deck draws.
  --seed N              Seed for MC trials (default 0). --param-seed overrides the deck seed.
  --report full|summary  Default full. Summary emits one row per corner with count, mean,
                       population std, interpolated p05/p50/p95 and finite_fraction per scalar.
                       Converged includes unresolved trials. Overall finite_fraction counts
                       trials with all scalars present. Solver failures exit nonzero.
                       Exact quantiles retain the samples in memory.
  --spec 'delay < 100p' Repeat for <, <=, > or >= limits on probes or measurements.
                       Selects summary. spec_1, spec_2, ... follow argument order.
                       Each yield and the joint yield divide passes by all requested trials.
  --min-yield PCT       Require joint yield >= PCT (0..100) at every corner. Requires --spec.
                       Reports min_yield_pct. Exit 1 below target, 2 for an invalid target.
  --threads auto|N      Worker budget, 1 through 256 (default 20). Auto uses up to 8 CPUs.
  --jobs auto|N         MC workers within the thread budget (alias --workers)";

pub(super) fn run(command: &str, args: Vec<String>) -> Result<()> {
    if command == "rf" && args.iter().any(|a| a == "--pll-noise") {
        return pll_noise::run(args);
    }
    if command == "sens"
        && args.iter().any(|a| a == "--design")
        && !args.iter().any(|a| matches!(a.as_str(), "-h" | "--help"))
    {
        return sens::design::run(args);
    }
    if command == "sens" && args.iter().any(|a| a == "--spef") {
        return wire::run(args);
    }
    let command = if command == "sp"
        && args
            .iter()
            .any(|a| matches!(a.as_str(), "--p1db" | "--ip3" | "--blocker"))
    {
        "rf"
    } else {
        command
    };
    if matches!(command, "hb" | "rf")
        && args.iter().any(|arg| {
            matches!(
                arg.as_str(),
                "--pll"
                    | "--fractional-n"
                    | "--fractional-spur"
                    | "--fractional-spurs"
                    | "--delta-sigma"
            )
        })
    {
        return Err("QPHB requires two driven phases and cannot model PLL, delta-sigma or fractional-N spurs [hb_input reason=ToneCount]".into());
    }
    let envelope = match command {
        "rf" => args.windows(2).any(|a| a == ["--engine", "envlp"]),
        "hb" => args.iter().any(|a| a == "--envelope"),
        _ => false,
    };
    let comparator = command == "noise" && args.iter().any(|a| a == "--comparator");
    let time_noise = command == "noise"
        && args
            .iter()
            .any(|a| matches!(a.as_str(), "--sample-phase" | "--tdnoise"));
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
  zams sens DECK --design PARAM[,PARAM...] --probe EXPR[;EXPR...] [--values] emits JSON.
  Omit the list before another flag to use top-level parameters except nf, m, nfin, temp and temper.
  --diffusion-depth METRES derives MOS junction geometry. --profile adds work timings.
  --analysis dc (default), ac (magnitude at --start HZ), noise (PSD at --start HZ --source NAME),
  tran (terminal voltage or rise(NODE,LEVEL)/fall(NODE,LEVEL)), stb (pm;ugbw;gm using .stb).
  STB reports the lowest phase margin (pm), its unity gain frequency in Hz (ugbw)
  and the lowest gain margin (gm).
  --values skips gradients. Use --set NAME=VALUE, --temp C, --threads N or --parasitics FILE.
  Append AC LIN|DEC|OCT count start stop to the card for phasor derivatives.
  zams sens DECK --spef [--parasitics FILE] [--json] [--top N] ranks extracted wires.
  Use --probe v(out), vm(out), vp(out) (degrees) or vdb(out). AC defaults to magnitude.
  --reduction none|schur|ticer selects wire reduction. --rc-fmax HZ selects TICER.
  Without --parasitics, use the matching .spef or .dspf beside DECK.
  --probe EXPR overrides the readout; --start HZ [--stop HZ --points N --scale lin|log] selects AC.
  Parameters are flattened R/C/L, controlled gains, mutual couplings, diode Is/Vt, switch Ron/Roff,
  OSDI instance W/L (meters), source DC values and explicit AC magnitudes/phases (degrees).
  --analysis noise selects output PSD derivatives using the .noise grid and probe.
  With .tran, use --probe 'tran(V(out))' or --analysis tran for final V(node) or I(branch).
  --checkpoints N or --probe 'tran(V(out),checkpoints=N)' bounds saved states (N >= 1).
  Transient axes include MOS1 W/L/M, VTO, KP and charge coefficients, and continuous
  OSDI instance geometry and multipliers. Use --preset cx or ax for smooth circuits.",
            &[
                "--probe",
                "--compact",
                "--param",
                "--start",
                "--stop",
                "--points",
                "--scale",
                "--checkpoints",
                "--top-k",
                "--emit-ngspice",
                "--analysis",
            ],
        ),
        "op" => (
            OP_HELP,
            &[
                "--forensics-out",
                "--devices",
                "--instance",
                "--op-info",
                "--probe",
                "--info",
                "--headroom-min",
                "--top-k",
            ],
        ),
        "tf" => (TF_HELP, &[]),
        "pz" => (
            pz::HELP,
            &["--source", "--probe", "--poles-only", "--doublet-tol"],
        ),
        "xf" => (
            "Sweep unit-source gains using .xf V(out[,ref]) LIN|DEC|OCT count start stop.
Without .xf, use the .ac frequency grid and any associated data sweep.
  --probe V(out[,ref])  Select the output voltage
  --start HZ [--stop HZ --points N --scale lin|log]  Override the frequency grid.
  --psrr VDD,VP,VN | --cmrr VP,VN   Summarize rejection in dB with --json
Each frequency lists complex gain, magnitude and phase in degrees for every source.",
            &[
                "--psrr", "--cmrr", "--probe", "--start", "--stop", "--points", "--scale",
            ],
        ),
        "gm-id" => (
            GM_ID_HELP,
            &[
                "-o",
                "--lut-axes",
                "--corner",
                "--instance",
                "--op-info",
                "--source",
                "--start",
                "--stop",
                "--step",
            ],
        ),
        "dc" => (
            DC_HELP,
            &[
                "--forensics-out",
                "--all-op",
                "--seeds",
                "--max-ops",
                "--parallel-dc",
                "--probe",
                "--instance",
                "--op-info",
                "--source",
                "--start",
                "--stop",
                "--step",
            ],
        ),
        "four" | "fft" => (
            crate::four::HELP,
            &[
                "--fundamental",
                "--probe",
                "--harmonics",
                "--noise-fmax",
                "--noise-fmin",
                "--noise-seed",
                "--noise-flicker",
                "--noise-scale",
            ],
        ),
        "noise" if comparator => (
            NOISE_HELP,
            &[
                "--comparator",
                "--modal-cert",
                "--source",
                "--probe",
                "--strobe",
                "--regen-tau",
                "--reference-v",
                "--sample-phase",
                "--sample-probe",
                "--clock",
                "--held",
                "--input",
                "--next-sample",
                "--flicker",
                "--noise-fmax",
            ],
        ),
        "noise" if time_noise => (
            NOISE_HELP,
            &[
                "--tdnoise",
                "--modal-cert",
                "--sample-phase",
                "--probe",
                "--threshold",
                "--direction",
                "--occurrence",
                "--trigger",
                "--trigger-threshold",
                "--trigger-direction",
                "--trigger-occurrence",
                "--flicker",
                "--noise-fmax",
            ],
        ),
        "noise" => (
            NOISE_HELP,
            &[
                "--sens",
                "--rs",
                "--modal-cert",
                "--probe",
                "--source",
                "--start",
                "--stop",
                "--points",
                "--scale",
                "--top-k",
                "--group-by",
            ],
        ),
        "hb" | "rf" if envelope => (envelope::HELP, envelope::FLAGS),
        "hb" => (hb::HELP, hb::FLAGS),
        "rf" => (large_signal::HELP, large_signal::FLAGS),
        "sp" => (
            sp::HELP,
            &[
                "--sens",
                "--top-k",
                "--start",
                "--stop",
                "--points",
                "--scale",
                "--mixed-mode",
                "--touchstone",
                "--touchstone-format",
            ],
        ),
        "eye" => (
            stb_eye::EYE_HELP,
            &[
                "--probe",
                "--ui",
                "--bits",
                "--sample-phase",
                "--threshold",
                "--sens",
            ],
        ),
        "stb" => (
            STB_HELP,
            &[
                "--probe",
                "--sens",
                "--diff-probes",
                "--loops",
                "--max-loops",
                "--tian",
                "--periodic",
                "--fra",
                "--fra-volts",
                "--fra-amps",
                "--ret-ref",
                "--drv-ref",
                "--linearity-tol",
                "--period",
                "--startup",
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
                "--probe",
                "--source",
                "--recycle",
                "--strict-dc-float",
                "--start",
                "--stop",
                "--points",
                "--scale",
            ],
        ),
        "mc" => (
            MC_HELP,
            &[
                "--autonomous",
                "--max-swing",
                "--band",
                "--initial-amplitude",
                "--uic",
                "--probe",
                "--source",
                "--mean",
                "--sigma",
                "--runs",
                "--numruns",
                "--firstrun",
                "--method",
                "--replicates",
                "--levels",
                "--pilot",
                "--noise-fmax",
                "--noise-fmin",
                "--noise-seed",
                "--noise-flicker",
                "--noise-scale",
                "--analysis",
                "--variation",
                "--report",
                "--spec",
                "--min-yield",
                "--jobs",
                "--workers",
                "--seed",
                "--threads",
            ],
        ),
        _ => unreachable!(),
    };
    let screening = mismatch(command) || command == "sens";
    let sweep_analysis = screening
        || matches!(
            command,
            "op" | "gm-id"
                | "dc"
                | "ac"
                | "xf"
                | "pz"
                | "noise"
                | "stb"
                | "eye"
                | "sp"
                | "tf"
                | "hb"
                | "rf"
        );
    let typed_analysis = matches!(
        command,
        "op" | "dc" | "ac" | "xf" | "pz" | "tf" | "noise" | "stb" | "sp" | "hb" | "rf" | "sens"
    ) || mismatch(command);
    let typed_flags: &[&str] = if typed_analysis {
        &["--typed-vams", "--top"]
    } else {
        &[]
    };
    let mc_cosim = command == "mc" && args.windows(2).any(|w| w == ["--analysis", "cosim"]);
    let supports_raw = !comparator
        && !time_noise
        && !envelope
        && !mc_cosim
        && matches!(
            command,
            "op" | "dc" | "ac" | "noise" | "stb" | "sp" | "hb" | "mc"
        );
    let mut allowed = [
        &[
            "--netlist",
            "--osdi",
            "--format",
            "--parasitics",
            "--param-seed",
            "--set",
            "--temp",
        ][..],
        if sweep_analysis {
            &["--threads"][..]
        } else {
            &[]
        },
        if matches!(command, "noise" | "sens" | "sp" | "rf" | "ac") {
            &["--ngspice-compat"][..]
        } else {
            &[]
        },
        if mismatch(command) {
            &["--top-k"][..]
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
                "-f",
                "--veryl",
                "--veryl-runner",
                "--top",
                "--connect",
                "--config",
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
            || (command == "mc"
                && (args.windows(2).any(|w| w == ["--analysis", "hb"])
                    || args.iter().any(|a| a == "--autonomous")))
        {
            &["--fund", "--harmonics", "--harmonic", "--sens-harmonics"][..]
        } else {
            &[]
        },
        if matches!(command, "dc" | "mc") {
            &["--phase-counters"][..]
        } else {
            &[]
        },
        if matches!(command, "op" | "dc" | "ac") {
            crate::solver_options::FLAGS
        } else {
            &[]
        },
        if supports_raw {
            &["--raw-out", "--raw-ascii"][..]
        } else {
            &[]
        },
        if command == "mc" && !mc_cosim {
            &["-o", zams_cli::mfmc_driver::BUDGET_FLAG][..]
        } else {
            &[]
        },
        specific,
        typed_flags,
    ]
    .concat();
    use crate::solver_options::{transient_flags, Surface};
    match command {
        "sens" => allowed.extend(transient_flags(Surface::Sens)),
        "tranmatch" => allowed.extend(transient_flags(Surface::MismatchTran)),
        "mc" if args.windows(2).any(|w| w == ["--analysis", "tran"]) => {
            allowed.extend(transient_flags(Surface::McTran));
        }
        _ => {}
    }
    let mut args = args;
    // These are switches only for the indicated commands. In particular,
    // --sens still takes an operand in the periodic analyses.
    let switch = match command {
        "op" => Some("--devices"),
        "sp" | "noise" => Some("--sens"),
        _ => None,
    };
    if let Some(switch) = switch {
        args = args
            .into_iter()
            .flat_map(|arg| {
                let on = (arg == switch).then(|| "on".to_owned());
                std::iter::once(arg).chain(on)
            })
            .collect();
    }
    let mut corners = Vec::new();
    let gated = command == "mc" && args.iter().any(|s| s == "--min-yield");
    let mut specs = Vec::new();
    // A standalone network has no deck, bias or frequency sweep options.
    let allowed = if command == "sp" && args.iter().any(|arg| arg == "--passivity") {
        passivity::FLAGS
    } else {
        &allowed
    };
    let Some(mut flags) = crate::parse_flags_with_inputs(
        args,
        allowed,
        |key, value| {
            if key == "--corner" {
                corners.push(value.to_owned());
                return true;
            }
            if key != "--spec" {
                return false;
            }
            specs.push(value.to_owned());
            true
        },
        |arg| {
            crate::DECK_GRAMMAR
                .positional(command, arg)
                .ok_or_else(|| format!("unknown option {arg}").into())
        },
    )
    .map_err(|e| if gated { crate::usage_error(e) } else { e })?
    else {
        let mut out = crate::outcome::stdout();
        // The wave dispatcher already printed both deck and recording usage.
        if !matches!(command, "four" | "fft") {
            let invocation = crate::help::invocation(command);
            writeln!(out, "Usage: zams {invocation} --netlist FILE [OPTIONS]")?;
        }
        writeln!(out, "{help}")?;
        if command == "sens" {
            writeln!(out, "{}", crate::help::COMPACT_SENS_HELP)?;
        }
        writeln!(out, "{COMMON_HELP}")?;
        if matches!(command, "op" | "dc" | "ac") {
            writeln!(out, "{}", crate::solver_options::HELP)?;
        }
        if command == "op" {
            writeln!(out,"  --info oppoint|captab  Write zams.info/1 JSON with device margins or terminal capacitances
  --headroom-min V     Flag margins below V (oppoint)
  --top-k N            Limit ranked margins or net pairs")?;
        }
        if matches!(command, "op" | "gm-id" | "dc") {
            writeln!(out, "  --op-info            Include model, descriptor, OSDI version, descriptor size and output count.
                       Selects the device table even with .option savecurrents.
                       Use zams pdk inspect --osdi FILE to list declared outputs.")?;
        }
        if matches!(command, "dc" | "mc") {
            writeln!(out, "  --phase-counters     Include aggregate phase_counters in JSON, or on stderr for CSV.
                       Counts DC iterations, HB corrections, transient OSDI Newton iterations and
                       cached sparse LU factors/refactors. LTE rejections and peak fill are transient only.
                       Nested DC exposes only the final bias iteration count for non-OSDI decks.")?;
        }
        if !envelope && matches!(command, "hb" | "rf") {
            writeln!(out, "{}", envelope::HELP)?;
        }
        if command == "sens" {
            writeln!(out, "{}", crate::help::SENS_SCREENING_HELP)?;
        } else if screening {
            writeln!(out, "  --top-k N             Show the N largest contributors per point in descending order.
                       Rank by absolute variance share for scalar mismatch, sensitivity
                       magnitude for complex mismatch, and derivative magnitude for sens.
                       Ties keep the original order. Totals include all draws.")?;
        }
        if mismatch(command) {
            writeln!(out, "  --threads auto|N      Workers, 1 through 256. Parallelize sweep points first, then draw sites.")?;
        } else if command == "eye" {
            writeln!(out, "  --threads auto|N      Workers for deck points or adjoint parameters, 1 through 256 (default 20).")?;
        } else if command == "pz" {
            writeln!(out, "  --threads auto|N      Workers for deck points or independent solves, 1 through 256 (default 20).")?;
        } else if sweep_analysis && command != "dc" {
            writeln!(out, "  --threads auto|N      Sweep workers, 1 through 256 (default 20). Parallelize deck points first, then frequencies for a single point.")?;
        }
        if typed_analysis {
            writeln!(
                out,
                "  --typed-vams FILE     Bind a typed VAMS analog law to same-named deck nodes
  --top MODULE          Select the top module in the typed VAMS source"
            )?;
        }
        if matches!(command, "dc" | "ac") {
            writeln!(out, "\n{}", crate::help::RAW_HELP)?;
            writeln!(out, "{}", crate::sim::control::HELP)?;
            if command == "dc" {
                writeln!(
                    out,
                    "--raw-out cannot be combined with --instance or --op-info."
                )?;
            } else {
                writeln!(
                    out,
                    "AC plots store real and imaginary pairs, including the frequency scale."
                )?;
            }
        } else if supports_raw {
            if !matches!(command, "hb" | "mc") {
                writeln!(
                    out,
                    "  --raw-out FILE.raw    Write a SPICE3 plot for a single deck point."
                )?;
            }
            writeln!(out, "{}", crate::help::RAW_ASCII_HELP)?;
        }
        return Ok(());
    };
    if flags.contains_key("--passivity") {
        return passivity::run(&flags);
    }
    if !specs.is_empty() {
        // A NUL cannot occur in an argv operand, including a quoted probe name.
        flags.insert("--spec".into(), specs.join("\0"));
    }
    if gated {
        mc::min_yield(&flags).map_err(crate::usage_error)?;
    }
    raw::validate_flags(&flags)?;
    if command == "op" {
        if flags.contains_key("--probe") && !flags.contains_key("--raw-out") {
            return Err("op --probe requires --raw-out".into());
        }
        if flags.contains_key("--devices") && flags.contains_key("--raw-out") {
            return Err("op --raw-out cannot be combined with --devices".into());
        }
    }
    if flags.contains_key("--raw-out")
        && (flags.contains_key("--instance") || flags.contains_key("--op-info"))
    {
        return Err("--raw-out cannot be combined with --instance or --op-info".into());
    }
    if command == "dc" && flags.contains_key("--probe") && flags.contains_key("--instance") {
        return Err("dc cannot combine --probe and --instance".into());
    }
    if command == "dc" && flags.contains_key("--probe") && flags.contains_key("--op-info") {
        return Err("dc cannot combine --probe and --op-info".into());
    }
    if flags.contains_key("--all-op") && flags.contains_key("--forensics-out") {
        return Err("--forensics-out cannot be combined with --all-op".into());
    }
    if !flags.contains_key("--all-op")
        && (flags.contains_key("--seeds") || flags.contains_key("--max-ops"))
    {
        return Err("--seeds and --max-ops require --all-op".into());
    }
    if command == "stb" {
        if flags.contains_key("--sens")
            && [
                "--loops",
                "--diff-probes",
                "--periodic",
                "--fra",
                "--raw-out",
            ]
            .iter()
            .any(|k| flags.contains_key(*k))
        {
            return Err(
                "stb --sens requires one manual small-signal probe and CSV or JSON output".into(),
            );
        }
        if flags.contains_key("--max-loops") && !flags.contains_key("--loops") {
            return Err("--max-loops requires --loops".into());
        }
        if flags.contains_key("--tian")
            && (flags.contains_key("--diff-probes") || flags.contains_key("--periodic"))
        {
            return Err("--tian requires a single probe".into());
        }
        let fra = flags.contains_key("--fra");
        if flags.contains_key("--startup")
            && !(flags.contains_key("--periodic") || fra && flags.contains_key("--period"))
        {
            return Err("--startup requires --periodic or --fra with --period".into());
        }
        if fra && (flags.contains_key("--periodic") || flags.contains_key("--loops")) {
            return Err("--fra cannot be combined with --periodic or --loops".into());
        }
        if !fra
            && [
                "--fra-volts",
                "--fra-amps",
                "--ret-ref",
                "--drv-ref",
                "--linearity-tol",
            ]
            .iter()
            .any(|k| flags.contains_key(*k))
        {
            return Err("FRA inputs require --fra".into());
        }
        if fra && (flags.contains_key("--diff-probes") || flags.contains_key("--raw-out")) {
            return Err("--fra requires one series probe and CSV or JSON output".into());
        }
        if flags.contains_key("--periodic") {
            required(&flags, "--period")?;
            if flags.contains_key("--diff-probes") {
                return Err("--periodic requires a single series probe".into());
            }
        } else if !fra
            && ["--period", "--method", "--max-newton"]
                .iter()
                .any(|k| flags.contains_key(*k))
        {
            return Err("STB shooting options require --periodic".into());
        }
    }
    if command == "gm-id"
        && (flags.contains_key("-o") || flags.contains_key("--lut-axes") || !corners.is_empty())
    {
        required(&flags, "--netlist")?;
        crate::outcome::phase(crate::Exit::Input);
        return lut::run(&flags, corners);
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

pub(super) fn cosim_sweep(flags: &Flags, include_dirs: &[std::path::PathBuf]) -> Result<()> {
    crate::outcome::phase(crate::Exit::Input);
    mc::cosim::scalar_sweep(flags, crate::outcome::json(), include_dirs)
}

fn json_format(flags: &Flags) -> Result<bool> {
    match flags.get("--format").map(String::as_str).unwrap_or("csv") {
        // CSV can stream directly to stdout. Captured results need the
        // structured table for both CSV publication and the JSON envelope.
        "csv" => Ok(crate::outcome::json()),
        "json" => Ok(true),
        _ => Err("--format requires csv or json".into()),
    }
}

fn run_flags(command: &str, mut flags: Flags, sweep_analysis: bool) -> Result<()> {
    let mut options = crate::solver_options::RunOptions::take(&mut flags)?;
    // Reject invalid solver names before loading any deck or native model.
    if command == "hb" {
        hb::preconditioner(&flags)?;
    }
    let rf_sens = matches!(command, "sp" | "noise") && flags.contains_key("--sens");
    if rf_sens {
        for flag in [
            "--mixed-mode",
            "--touchstone",
            "--touchstone-format",
            "--raw-out",
            "--modal-cert",
            "--group-by",
        ] {
            if flags.contains_key(flag) {
                return Err(format!("{command} --sens cannot be combined with {flag}").into());
            }
        }
    } else if command == "noise" && flags.contains_key("--rs") {
        return Err("noise --rs requires --sens".into());
    } else if command == "sp" && flags.contains_key("--top-k") {
        return Err("unknown option --top-k for an sp sweep (ranking requires --sens)".into());
    }
    if flags.contains_key("--modal-cert")
        && (flags.contains_key("--top-k") || flags.contains_key("--group-by"))
    {
        return Err("--modal-cert requires total noise without --top-k or --group-by".into());
    }
    groups::validate(&flags)?;
    let transient_noise = command == "noise"
        && ["--comparator", "--sample-phase", "--tdnoise"]
            .iter()
            .any(|k| flags.contains_key(*k));
    if transient_noise && flags.contains_key("--modal-cert") {
        return Err("--modal-cert requires frequency-domain noise".into());
    }
    let budget = threads(&flags)?;
    if crate::outcome::json() {
        // Trials, adjoint frequencies and IMD3 refinement grids run independently.
        // Each underlying solve uses a single worker.
        let independent =
            command == "mc" || rf_sens || (command == "hb" && flags.contains_key("--imd3"));
        crate::outcome::report().threads = Some(if independent { 1 } else { budget });
    }
    if command == "op" {
        flags.insert("info command".into(), "op".into());
    }
    let dc_workers = if command == "dc" {
        let parallel = crate::on_off(&flags, "--parallel-dc")?.unwrap_or(true);
        let budget = threads(&flags)?;
        Some(if parallel { budget } else { 1 })
    } else {
        None
    };
    if command == "mc" {
        if let Some(runs) = flags.remove("--numruns") {
            if flags.insert("--runs".into(), runs).is_some() {
                return Err("specify only one of --runs and --numruns".into());
            }
        }
        mc::check_budget(&flags, 1)?;
        let auto = flags.contains_key("--autonomous");
        let analysis = flags
            .entry("--analysis".into())
            .or_insert_with(|| if auto { "hb" } else { "op" }.into());
        if (auto && analysis != "hb")
            || (!auto
                && ["--max-swing", "--initial-amplitude", "--band"]
                    .iter()
                    .any(|k| flags.contains_key(*k)))
        {
            return Err("oscillator MC requires --autonomous and --analysis hb".into());
        }
        if let Some(seed) = flags.get("--seed").cloned() {
            flags.entry("--param-seed".into()).or_insert(seed);
        }
    }
    let json = json_format(&flags)?;
    // The Spectre deck may select noise or PXF after elaboration. Keep
    // the meters available for noise and hide them in the PXF source table.
    let possible_hb_noise = command == "hb"
        && (!flags.contains_key("--sens") || flags.contains_key("--pnoise"))
        && !["--spectrum", "--imd3", "--pac", "--pxf", "--sp"]
            .iter()
            .any(|k| flags.contains_key(*k));
    let sens_analysis = (command == "sens")
        .then(|| sens::validate_flags(&flags))
        .transpose()?;
    let transient_sens = sens_analysis == Some("tran");
    let mc_analysis = flags
        .get("--analysis")
        .filter(|_| command == "mc")
        .map(String::as_str);
    if flags.contains_key("--uic") && mc_analysis != Some("tran") {
        return Err("--uic requires --analysis tran".into());
    }
    if mc_analysis == Some("cosim") {
        return mc::cosim::run(&flags, json);
    }
    if mc_analysis.is_some_and(|a| !matches!(a, "op" | "dc" | "tran" | "ac" | "stb" | "hb")) {
        return Err("--analysis requires op, dc, tran, ac, stb, hb or cosim".into());
    }
    if command == "mc"
        && mc_analysis != Some("tran")
        && flags.keys().any(|k| k.starts_with("--noise-"))
    {
        return Err("MC transient noise flags require --analysis tran".into());
    }
    let path = Path::new(required(&flags, "--netlist")?);
    let analysis = match command {
        "mc" => Some(mc_analysis.unwrap_or("op")),
        "op" => Some("op"),
        "gm-id" => Some("dc"),
        "noise" if transient_noise => Some("tran"),
        "sens" => sens_analysis,
        "acmatch" | "dcmatch" | "hbmatch" => Some(command),
        "tranmatch" | "four" | "fft" | "eye" => Some("tran"),
        "stbmatch" => Some("stb"),
        "envlp" => Some("envlp"),
        "dc" | "ac" | "stb" | "sp" | "noise" | "tf" | "xf" | "pz" | "hb" | "rf" => Some(command),
        _ => None,
    };
    crate::outcome::phase(crate::Exit::Input);
    let meters = possible_hb_noise || (flags.contains_key("--nf") && flags.contains_key("--top-k"));
    let (mut cards, parasitics) =
        if let Some(file) = flags.get("--parasitics").filter(|_| transient_sens) {
            // The ordinary tran loader stamps anonymous RCs. Keep the extracted
            // branches as sensitivity parameters while elaborating transient drives.
            let extraction = zams_api::clean_canonicalize(Path::new(file)).map_err(|error| {
                crate::outcome::context(format!("--parasitics {file}"), Box::new(error))
            })?;
            let mut rc = crate::rc::Network::load_for_sens(&extraction)
                .map_err(|e| crate::outcome::context(format!("--parasitics {file}"), e))?;
            let sens_rc = crate::deck::SensRc::from_network(&extraction, &mut rc).map(Into::into);
            let mut cards = crate::cards::Cards {
                sens_rc,
                ..Default::default()
            }
            .load_with_options(path, meters, analysis, None, &[], false)?;
            crate::rc::stitch::substitute(&mut cards, &flags)?;
            rc.bind_ground(&extraction, &mut cards, &flags)?;
            rc.prepare_import(&extraction, &flags, &cards)?;
            if rc.needs_binding() {
                cards.spice_lines()?;
            }
            crate::deck::apply_overrides(&mut cards, &flags)?;
            cards.inputs.insert(extraction);
            (cards, Some(rc.into()))
        } else {
            let inputs = crate::deck::load_inputs(path, &flags, meters, analysis)?;
            if matches!(command, "dc" | "gm-id")
                && dc_override(&flags)
                && inputs
                    .0
                    .spectre
                    .iter()
                    .any(|t| t.rows.as_ref().is_some_and(|r| r.dc_parameter))
            {
                // A source override replaces the entire inline scan. Bind
                // structural guards at the nominal parameter value, which
                // need not occur anywhere in the requested sweep.
                let (mut nominal, rc) = crate::deck::load_inputs(path, &flags, meters, Some("op"))?;
                nominal.analysis = Some("dc".into());
                (nominal, rc)
            } else {
                inputs
            }
        };
    options.loaded();
    cards.invocation.command = match command {
        "dc" => Some("dc"),
        "gm-id" if !dc_override(&flags) => Some("dc"),
        "dcmatch" => Some("dcmatch"),
        "sens" => Some("sens"),
        "stb" | "eye" if flags.contains_key("--sens") => Some("sens"),
        "stbmatch" | "tranmatch" => Some("mismatch"),
        _ => None,
    };
    cards.scalar_dc = mc_analysis == Some("dc");
    if command == "mc" {
        mc::check_sweeps(&cards, &flags)?;
    }
    if matches!(command, "dc" | "gm-id") {
        // A standalone source list is the deck's DC sweep. Let dc_sweep
        // choose between it and a CLI override before iterating any values.
        for template in &mut cards.spectre {
            template.continue_dc_source();
        }
    }
    let mc_transient = mc_analysis == Some("tran");
    let control_outputs = match command {
        "dc" | "ac" => true,
        "op" => !["--info", "--devices", "--all-op"]
            .iter()
            .any(|k| flags.contains_key(*k)),
        "noise" | "sp" => !transient_noise && !rf_sens,
        _ => false,
    };
    let mut requests = if control_outputs {
        let outputs = crate::sim::control::requests(&cards, &flags)?;
        // Active destinations are already checked by sweep::run. Carry
        // existing, overridden declarations through guarded includes too.
        for (i, path) in outputs.declared.iter().enumerate() {
            if path.try_exists()? {
                flags.insert(
                    format!("{CONTROL_DESTINATION}{i}"),
                    path.to_str().ok_or("invalid .control output path")?.into(),
                );
            }
        }
        // Single OP, noise and SP already have dedicated --raw-out writers.
        // Still validate any declarations suppressed by that override.
        if matches!(command, "op" | "noise" | "sp") && flags.contains_key("--raw-out") {
            Vec::new()
        } else {
            outputs.requests
        }
    } else {
        Vec::new()
    };
    if let Some(path) = flags.get("--forensics-out") {
        let path = crate::sim::forensics::destination(path)?;
        let mut reserved = cards
            .inputs
            .iter()
            .map(|p| crate::sim::output_collision_key(p))
            .collect::<std::collections::BTreeSet<_>>();
        for other in requests
            .iter()
            .map(|r| r.file.as_path())
            .chain(flags.get("--raw-out").map(Path::new))
            .chain(flags.get("--typed-vams").map(Path::new))
            .chain(flags.get("--vams").map(Path::new))
            .chain(options.profile_path())
        {
            reserved.insert(crate::sim::output_collision_key(
                &crate::output_path(other).map_err(crate::outcome::output)?,
            ));
        }
        if crate::outcome::active() {
            let report = crate::outcome::report();
            for p in report.json_files.iter().chain(&report.csv_files) {
                reserved.insert(crate::sim::output_collision_key(p));
            }
        }
        crate::sim::check_destination(&path, &reserved)?;
    }
    if let Some(profile) = options.profile_path() {
        // A single OP writes its RAW file directly. Other plots can also
        // come from the deck's .control block.
        for path in requests
            .iter()
            .map(|r| r.file.as_path())
            .chain(flags.get("--raw-out").map(Path::new))
        {
            if crate::output_path(path).map_err(crate::outcome::output)? == profile {
                return Err(crate::outcome::output(format!(
                    "duplicate output {}",
                    path.display()
                )));
            }
        }
    }
    let grid = (mismatch(command) || (command == "mc" && flags.contains_key("--method")))
        .then(crate::front::DrawLedger::default);
    let mut plan = DeckPlan::with_grid_ledger(&cards, &flags, parasitics, grid.as_ref(), command)?;
    options.planned(plan.template.point_count());
    if flags.contains_key("--emit-ngspice") {
        sens::validate_export(&cards, plan.template.point_count())?;
    }
    if transient_noise {
        if plan.template.point_count() != 1 {
            return Err("transient noise adjoint requires a single deck point".into());
        }
        let deck = plan.point(0, &plan.models)?;
        // Check the whole transient before sampling or adjusting the comparator.
        crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
        return tdnoise::run(deck, &flags, budget);
    }
    // Route stepped OP plots through the same ordered staging as DC.
    if command == "op" && plan.template.point_count() > 1 {
        if let Some(path) = flags.get("--raw-out") {
            requests.push(raw::Request {
                file: path.into(),
                append: false,
                format: raw::Format::Raw(flags.contains_key("--raw-ascii")),
                vectors: Vec::new(),
                target: raw::Target::Op,
            });
        }
    }
    let shooting = command == "rf" && flags.get("--engine").is_none_or(|s| s == "shooting");
    if !matches!(command, "four" | "fft" | "tranmatch" | "eye")
        && !shooting
        && !flags.contains_key("--periodic")
        && !flags.contains_key("--fra")
        && !mc_transient
        && !transient_sens
    {
        plan.line_domain = crate::mtline::Domain::Frequency;
    }
    if flags.contains_key("--all-op") || flags.contains_key("--loops") {
        if plan.template.point_count() != 1 {
            return Err("search requires a single deck point".into());
        }
        let out = crate::result_output()?;
        let deck = plan.point(0, &plan.models)?;
        crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
        crate::outcome::phase(crate::Exit::Usage);
        if flags.contains_key("--all-op") {
            all_op::run(&deck, &flags, dc_workers.unwrap(), out)?;
            return options.finish(command);
        }
        return loops::run(deck, &flags, budget, out);
    }
    if flags.contains_key("--touchstone") && plan.template.point_count() != 1 {
        return Err("a Touchstone file requires a single deck point".into());
    }
    // Preserve the default serial shooting sweep. HB can use the thread
    // budget for independent deck points or for harmonic factorizations.
    let serial_rf = shooting && !flags.contains_key("--threads");
    let budget = if let Some(workers) = dc_workers {
        workers
    } else if command == "mc" {
        mc_workers(&flags)?
    } else if matches!(command, "acmatch" | "stbmatch") && plan.template.point_count() == 1 {
        // At a single corner these commands pass their budget directly to LTI.
        threads(&flags)?.min(FREQUENCY_CHUNKS)
    } else if sweep_analysis && !serial_rf {
        threads(&flags)?
    } else {
        1
    };
    sweep::run(&plan, command, &flags, json, budget, requests)?;
    options.finish(command)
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
pub(super) fn line_pnoise(
    deck: &LoadedDeck,
    mut flags: Flags,
    period: f64,
    out: impl Write,
) -> Result<()> {
    // The shooting start time has already been checked. In HB this flag
    // would request a frequency sweep and conflict with --frequency.
    flags.remove("--start");
    flags.insert("--pnoise".into(), String::new());
    flags.insert("--fund".into(), period.recip().to_string());
    let mut table = Table::for_flags(&flags)?;
    hb::run(deck, &flags, &mut table, threads(&flags)?)?;
    table.write(out)
}

fn check_control_destinations(deck: &LoadedDeck, flags: &Flags) -> Result<()> {
    for (key, path) in flags {
        if key.starts_with(CONTROL_DESTINATION) && deck.inputs.contains(Path::new(path)) {
            return Err(format!(".control output would overwrite input {path}").into());
        }
    }
    Ok(())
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
        if (flags.contains_key("--engine")
            || (flags.contains_key("--pnoise") && !deck.rf.hb_readouts.contains_key("hbnoise")))
            && deck.rf.hb_readouts.contains_key("pnoise")
        {
            promote_pnoise_card(&mut deck);
        }
        if !deck.rf.hb_autonomous
            && !deck.rf.hb_readouts.contains_key("hbxf")
            && !deck.rf.hb_readouts.contains_key("qpxf")
            && !["--autonomous", "--sens", "--pxf", "--drive-amplitudes"]
                .iter()
                .any(|key| flags.contains_key(*key))
        {
            crate::periodic::bind_fixed_load_controls(&mut deck, flags)?;
        }
        return hb::run(&deck, flags, table, frequency_workers);
    }
    if command == "rf" {
        return large_signal::run(&mut deck, flags, table, frequency_workers);
    }
    let grid_workers = frequency_workers.min(FREQUENCY_CHUNKS);
    if command == "stb" && flags.contains_key("--sens") {
        return stb_eye::stb(&deck, flags, table, grid_workers);
    }
    if command == "eye" {
        return stb_eye::eye(&deck, flags, table, frequency_workers);
    }
    if command == "sp" {
        return sp::run(&deck, flags, table, grid_workers);
    }
    if command == "sens" {
        // A CLI frequency grid selects AC even without a .sens AC card.
        if lti::sweep_override(flags) {
            deck.series_branch_mode = zams_solve::SeriesBranchMode::SmallSignal;
        }
        return sens::run(&mut deck, flags, table, frequency_workers);
    }
    if command == "tf" {
        return transfer_function(&deck, table);
    }
    if command == "pz" {
        return pz::run(&deck, flags, table, grid_workers);
    }
    if command == "xf" {
        return lti::xf(&deck, flags, table, grid_workers);
    }
    if matches!(command, "ac" | "noise" | "stb") {
        return lti::run(command, &deck, flags, table, grid_workers);
    }
    if command == "op" {
        if let Some(request) = info::op_request(&deck, flags)? {
            if !table.requests.is_empty() {
                return Err("info cannot be combined with .control waveform output".into());
            }
            return info::op(&deck, flags, table, request);
        }
    }
    if command == "op" && flags.contains_key("--raw-out") {
        if !table.requests.is_empty() {
            return dc(deck, flags, table, frequency_workers);
        }
        return op::write_raw(deck, command, flags, table, frequency_workers);
    }
    if command == "dc" && (flags.contains_key("--probe") || !table.requests.is_empty()) {
        return dc(deck, flags, table, frequency_workers);
    }
    if matches!(command, "op" | "gm-id" | "dc") {
        let sweep = if command == "op" {
            None
        } else {
            dc_sweep(&deck, flags)?
        };
        // Temperature and resistance axes already bound by the grid do
        // not leave a source sweep on the individual operating points.
        let unswept = sweep.is_none() && table.rebuilt_dc[1].is_none();
        if command == "gm-id" && unswept && !deck.standalone_dc_table {
            return Err("gm-id requires a .dc card or source sweep options".into());
        }
        if command == "dc"
            && unswept
            && !deck.op
            && !deck.save_currents()
            && !deck.saves.requested()
        {
            return Err(
                "dc requires --probe or an operating-point analysis card (.op or .dc)".into(),
            );
        }
        if let Some(sweep) = &sweep {
            sweep.set_start(&mut deck)?;
        }
        let mut circuit = table.dc_circuit(&deck, frequency_workers)?;
        let x;
        let bias = if command == "op" && !table.requests.is_empty() {
            // Sample the same bias for the requested files and the usual OP table.
            let probes = table.waveform_selection(&deck, &circuit, flags, raw::Analysis::Op)?;
            let labels = probes.iter().map(ToString::to_string).collect::<Vec<_>>();
            let names = labels.iter().map(String::as_str).collect::<Vec<_>>();
            let signals = op::Signals::bind(&deck, &circuit, &[], &names)?;
            x = table_dc_bias(&deck, &mut circuit, table)?;
            deck.check_swept_bias(&circuit, &x)?;
            let mut row = vec![0.; probes.len()];
            signals.sample(&circuit, &x, &mut row)?;
            table.raw.as_mut().ok_or("missing OP plot")?.row(&row)?;
            op::Bias::Solved(&x)
        } else {
            op::Bias::Solve(sweep)
        };
        return op::table(&deck, command, flags, bias, table, circuit);
    }
    unreachable!()
}

fn four_table(deck: LoadedDeck, flags: &Flags, table: &mut Table, fft: bool) -> Result<()> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let circuit = circuit(&deck)?;
    for spectrum in four_spectra(&deck, circuit, flags, fft, stop)? {
        spectrum.require_thd()?;
        spectrum_table(spectrum, table)?;
    }
    Ok(())
}

pub(super) fn four_spectra(
    deck: &LoadedDeck,
    circuit: Circuit,
    flags: &Flags,
    fft: bool,
    stop: f64,
) -> Result<Vec<crate::four::Spectrum>> {
    let mut config = deck.noise_config(&circuit, flags, stop)?;
    let harmonics = flags
        .get("--harmonics")
        .map(|v| crate::integer::<usize>(v))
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
    // Size the sampling grid separately from the transient noise clock.
    // Reading budgets eight samples per half-period of the specified band.
    // A polynomial source can generate sums up to degree * highest input.
    let mut sampling = config.clone();
    let mut behavioral = false;
    if fft {
        for (device, _) in &deck.extra {
            let crate::devices::Extra::Behavior { expr, .. } = device else {
                continue;
            };
            behavioral = true;
            let order = expr.forcing_harmonic_order();
            if order > 1 && order != usize::MAX {
                let mut tones = Vec::new();
                expr.forcing_tones(&mut tones);
                let band = tones.into_iter().fold(0., f64::max) * order as f64;
                if band > sampling.noise_fmax.unwrap_or(0.) {
                    sampling.noise_fmax = Some(band);
                }
            }
        }
    }
    // Explicit forcing tones cannot bound mixing through node voltages,
    // nonlinear device laws or switches. Check these against the dense
    // projection on the same accepted steps, as for PULSE/PWL corners.
    let traits = circuit.traits();
    let check_folding = fft
        && (behavioral
            || traits.nl_static
            || traits.nl_charge
            || circuit.has_discrete_switches()
            || circuit.min_source_interval().is_finite());
    let mut readings = requests
        .iter()
        .map(|r| {
            let mut start = |sampled| {
                crate::four::Reading::start(
                    r,
                    harmonics,
                    sampled,
                    deck,
                    stop,
                    &circuit,
                    &mut sampling,
                )
            };
            Ok((
                start(fft)?,
                check_folding.then(|| start(false)).transpose()?,
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    config.max_step = sampling.max_step;
    let resistances = deck.resistances(&circuit)?;
    let mut sim = crate::sim::start_transient(deck, circuit, config, &resistances)?;
    let jumps = crate::sim::prepare_transient(&mut sim, deck, &resistances)?;
    let initial = sim.snapshot()?;
    // Integrate up to the incoming limit at a delayed carrier edge, then
    // start the next interval from the settled value, just as sim does.
    crate::sim::advance(
        &mut sim,
        deck,
        stop,
        &jumps,
        &resistances,
        &mut [],
        |_, step, _, _| {
            for (r, check) in &mut readings {
                r.observe(step);
                if let Some(dense) = check {
                    dense.observe(step);
                }
            }
            Ok(())
        },
    )?;
    let mut spectra = Vec::new();
    for (r, check) in readings {
        let spectrum = match (r.finish(&mut sim, &initial), check) {
            (Ok(fft), Some(check)) => {
                let dense = check.finish(&mut sim, &initial)?;
                // Keep phases, amplitudes and THD from one projection.
                if fft.thd.is_nan() || fft_disagrees(&fft, &dense) {
                    dense
                } else {
                    fft
                }
            }
            (result, _) => result?,
        };
        spectra.push(spectrum);
    }
    Ok(spectra)
}

fn fft_disagrees(fft: &crate::four::Spectrum, dense: &crate::four::Spectrum) -> bool {
    // Compare phasors to one part per million per bin, allowing roundoff
    // relative to the largest AC component even for nominally empty bins.
    let peak = dense
        .harmonics()
        .skip(1)
        .map(|(_, _, a, _)| a)
        .fold(0., f64::max);
    let floor = 64. * f64::EPSILON * peak;
    fft.harmonics()
        .zip(dense.harmonics())
        .any(|((_, _, a, p), (_, _, b, q))| {
            let (sin, cos) = (p - q).to_radians().sin_cos();
            (a * cos - b).hypot(a * sin) > floor + 1e-6 * b.abs()
        })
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
    let thd = if spectrum.thd.is_finite() {
        spectrum.thd.to_string()
    } else if table.json {
        "null".into()
    } else {
        String::new()
    };
    for (k, hz, amplitude, phase) in spectrum.harmonics() {
        table.row_fmt(format_args!(
            "{probe},{},{k},{hz},{amplitude},{phase},{}",
            spectrum.hz, thd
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

pub(super) fn count(flags: &Flags, key: &str) -> Result<u64> {
    crate::integer::<u64>(required(flags, key)?)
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

// Check the public labels after parsing, before RAW layout or table assembly.
// Repeated vectors in a .control wrdata request are a separate file layout.
fn distinct_probes(flags: &Flags, probes: &[impl std::fmt::Display]) -> Result<()> {
    if probes.len() < 2 || !flags.contains_key("--probe") {
        return Ok(());
    }
    let mut seen = std::collections::BTreeSet::new();
    for probe in probes {
        let mut label = probe.to_string();
        // Design expressions retain user padding around terminals.
        label.retain(|c| c != ' ');
        label.make_ascii_lowercase();
        if !seen.insert(label) {
            let message = if flags.contains_key("--raw-out") {
                format!("ambiguous RAW variable name {:?}", probe.to_string())
            } else {
                format!("duplicate probe {probe}")
            };
            return Err(crate::outcome::input(message));
        }
    }
    Ok(())
}

// Stage one point at a time for ordered sweep publication.
// Some analyses retain complete rows within a failed point.
#[derive(Default)]
pub struct Table {
    forensics: Option<Box<crate::sim::forensics::Outputs>>,
    groups: Option<String>,
    pub(crate) stable_orbit: bool,
    summaries: Vec<(&'static str, String)>,
    info: Option<info::Report>,
    pub(crate) json: bool,
    orbit_cache: Option<zams_solve::OrbitCache>,
    hb_krylov: Option<zams_solve::HbKrylov>,
    screening_limit: Option<usize>,
    // Capture the final sweep point, the scalar used by MC probes.
    campaign_gradient: Option<Vec<f64>>,
    bias_gradient: Option<dcmatch::BiasGradient>,
    campaign_rank: Option<(
        screening::campaign_rank::RankSpec,
        Option<screening::campaign_rank::Ranking>,
    )>,
    counters: Option<PhaseCounters>,
    stb_warning: Option<String>,
    pub(crate) phase_warning: Option<String>,
    fra_checks: Vec<crate::outcome::Check>,
    diagnostics: Vec<u8>,
    measurements: Vec<crate::measure::Measurements>,
    osdi_warnings: Vec<String>,
    nport_warnings: Vec<String>,
    // A changed schema fails at the original position among point diagnostics.
    columns_at: usize,
    prefix: String,
    columns: Vec<String>,
    rows: String,
    row_count: usize,
    nonfinite: Vec<(usize, usize, f64)>,
    keep_partial_rows: bool,
    waveform_rows: Option<Vec<Option<f64>>>,
    run: usize,
    requests: std::sync::Arc<[raw::Request]>,
    raw: Option<raw::Plots<std::io::Cursor<Vec<u8>>>>,
    frequency_files: Vec<std::io::Cursor<Vec<u8>>>,
    op_requests: std::sync::Arc<[raw::Request]>,
    op_raw: Option<raw::Plots<std::io::Cursor<Vec<u8>>>>,
    mc_files: Vec<std::path::PathBuf>,
    dc_sample: Option<Box<DcSample>>,
    dc_raw: Option<Box<sweep::DcRaw>>,
    // Outer and inner DC coordinates already bound by deck elaboration.
    rebuilt_dc: [Option<f64>; 2],
    dc_continuation: Option<Box<DcContinuation>>,
}
impl Table {
    // Both RF adjoints keep the same parameter columns across their sweep.
    // Quote the label and preserve its nominal value once per column.
    fn rf_parameter_fields(
        &self,
        deck: &LoadedDeck,
        parameters: &[(String, f64)],
    ) -> Result<Vec<String>> {
        if parameters.is_empty() {
            return Err("--sens requires at least one differentiable device parameter".into());
        }
        let mut seen = std::collections::BTreeSet::new();
        parameters
            .iter()
            .map(|(name, nominal)| {
                let name = sens::parameter_label(deck, name);
                if !nominal.is_finite() || !seen.insert(name.to_ascii_lowercase()) {
                    return Err(format!("invalid or ambiguous RF parameter {name}").into());
                }
                Ok(format!("{},{nominal}", hb::quoted(&name, self.json)))
            })
            .collect()
    }

    fn measure(&mut self, readings: &[crate::measure::Reading]) -> Result<()> {
        if !readings.is_empty() {
            let mut outcomes = crate::measure::Measurements::default();
            outcomes.record(readings);
            outcomes.report(&mut self.diagnostics)?;
            self.measurements.push(outcomes);
        }
        Ok(())
    }

    fn waveform_requests(
        &self,
        deck: &LoadedDeck,
        c: &Circuit,
        flags: &Flags,
        analysis: raw::Analysis<'_>,
    ) -> Result<(Vec<Probe>, std::sync::Arc<[raw::Request]>)> {
        let selected =
            !flags.contains_key("--probe") && (deck.saves.requested() || deck.save_currents());
        let labels = if selected {
            deck.saves.selected(deck, c)
        } else {
            Vec::new()
        };
        let mut requests = self.requests.clone();
        // Native opvars require descriptor-backed bias samples. The stream
        // reconstructs the requested device values from the bias solution.
        let bias = matches!(analysis, raw::Analysis::Op | raw::Analysis::Dc(..));
        let bias_stream = bias && !requests.is_empty() && labels.iter().any(|s| s.starts_with('@'));
        let explicit = if bias_stream {
            for req in std::sync::Arc::make_mut(&mut requests) {
                if req.all() {
                    req.vectors.clone_from(&labels);
                }
            }
            Vec::new()
        } else if selected {
            labels
                .iter()
                .map(|label| Probe::waveform(label))
                .collect::<Result<Vec<_>>>()?
        } else {
            let list = if requests.is_empty() {
                Some(required(flags, "--probe")?)
            } else {
                flags.get("--probe").map(String::as_str)
            };
            match list {
                Some(list) => crate::deck::probe::list(list)
                    .map(Probe::waveform)
                    .collect::<Result<Vec<_>>>()?,
                // Leave native bias defaults to StreamOpvars so that they
                // retain device outputs alongside the extracted ports.
                None if deck.parasitics.is_some()
                    && requests.iter().any(raw::Request::all)
                    && !(bias && c.traits().osdi) =>
                {
                    deck.default_probes(c)
                }
                None => Vec::new(),
            }
        };
        distinct_probes(flags, &explicit)?;
        Ok((explicit, requests))
    }

    fn waveform_selection(
        &mut self,
        deck: &LoadedDeck,
        c: &Circuit,
        flags: &Flags,
        analysis: raw::Analysis<'_>,
    ) -> Result<Vec<Probe>> {
        let (explicit, requests) = self.waveform_requests(deck, c, flags, analysis)?;
        let probes = if requests.is_empty() {
            explicit
        } else {
            let (plots, probes) = raw::Plots::start(
                &requests,
                std::iter::repeat_with(|| std::io::Cursor::new(Vec::new())),
                self.run,
                deck,
                c,
                analysis,
                explicit,
            )?;
            self.raw = Some(plots);
            probes
        };
        if probes.is_empty() {
            return Err("no waveform signals selected".into());
        }
        Ok(probes)
    }

    fn waveform_probes(
        &mut self,
        deck: &LoadedDeck,
        c: &Circuit,
        flags: &Flags,
        analysis: raw::Analysis<'_>,
    ) -> Result<(Vec<Probe>, Vec<raw::BoundSignal>)> {
        let probes = self.waveform_selection(deck, c, flags, analysis)?;
        Self::bind_probes(deck, c, analysis, probes)
    }

    fn bind_probes(
        deck: &LoadedDeck,
        c: &Circuit,
        analysis: raw::Analysis<'_>,
        probes: Vec<Probe>,
    ) -> Result<(Vec<Probe>, Vec<raw::BoundSignal>)> {
        let bind = if matches!(analysis, raw::Analysis::Ac) {
            op::bind_ac_output
        } else {
            raw::bind_signal
        };
        let nodes = probes
            .iter()
            .map(|probe| {
                let label = probe.to_string();
                bind(deck, c, &label).map_err(|e| deck.saves.error(&label, e))
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        Ok((probes, nodes))
    }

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
            self.extended_row(&[df, p.l_dbc_per_hz, f0, p.phase_psd, p.flicker_phase_psd]);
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
        self.row_with(|out| out.push_str(fields));
    }
    pub(crate) fn row_fmt(&mut self, fields: std::fmt::Arguments<'_>) {
        self.row_with(|out| out.write_fmt(fields).unwrap());
    }
    fn numeric_row(&mut self, values: impl IntoIterator<Item = Option<f64>>) {
        if let Some(rows) = &mut self.waveform_rows {
            rows.extend(values);
            self.row_count += 1;
            return;
        }
        let missing = self.missing();
        self.row_with(|out| write_numbers(out, values, missing));
    }
    // Some derived metrics have well-defined CSV spellings even when JSON
    // cannot represent the number. Keep those distinct from missing samples.
    fn extended_fields<'a>(&mut self, values: &'a [f64]) -> impl Iterator<Item = Option<f64>> + 'a {
        let json = self.json;
        if json {
            for (column, &value) in values.iter().enumerate() {
                if !value.is_finite() {
                    self.nonfinite.push((self.row_count, column, value));
                }
            }
        }
        values
            .iter()
            .map(move |&v| (!json || v.is_finite()).then_some(v))
    }
    fn extended_row(&mut self, values: &[f64]) {
        let fields = self.extended_fields(values);
        self.numeric_row(fields);
    }
    fn extended_row_with(&mut self, values: &[f64], suffix: std::fmt::Arguments<'_>) {
        let fields = self.extended_fields(values);
        self.row_with(|out| {
            write_numbers(out, fields, "null");
            out.write_fmt(suffix).unwrap();
        });
    }
    fn row_with(&mut self, fields: impl FnOnce(&mut String)) {
        let (open, close) = self.delimiters(self.rows.is_empty());
        self.rows.push_str(open);
        self.rows.push_str(&self.prefix);
        fields(&mut self.rows);
        self.rows.push_str(close);
        self.rows.push('\n');
        self.row_count += 1;
    }
    fn numeric<const N: usize>(&mut self, columns: [String; N], rows: &[[f64; N]]) -> Result<()> {
        self.columns(columns)?;
        for row in rows {
            if row.iter().any(|v| !v.is_finite()) {
                return Err("non-finite analysis result".into());
            }
            self.numeric_row(row.iter().copied().map(Some));
        }
        Ok(())
    }
}

fn write_numbers(out: &mut String, values: impl IntoIterator<Item = Option<f64>>, missing: &str) {
    for (i, value) in values.into_iter().enumerate() {
        if i != 0 {
            out.push(',');
        }
        match value {
            Some(v) => write!(out, "{v}").unwrap(),
            None => out.push_str(missing),
        }
    }
}

// With no DC return path, KCL forces the voltage source current to zero.
// Prove this from connectivity before interpreting a tiny LU residual as a
// conductance. A magnitude cutoff would erase real high-impedance loads.
fn open_dc_port(deck: &LoadedDeck, c: &Circuit, source: &str) -> Option<bool> {
    // The builder stamps a return from every named node to ground. These
    // resistors are absent from the element cards traversed below.
    if deck.options.contains_key("rshunt") {
        return Some(false);
    }
    if !deck.typed.is_empty()
        || !deck.nports.is_empty()
        || !deck.rf.lines.is_empty()
        || !deck.rf.ports.is_empty()
        || !deck.extra.is_empty()
    {
        return None;
    }
    let mut graph = BTreeMap::<_, Vec<_>>::new();
    let mut connect = |a, b| {
        graph.entry(a).or_default().push(b);
        graph.entry(b).or_default().push(a);
    };
    let mut port = None;
    for e in deck.elements() {
        match e.kind {
            'c' | 'i' => continue,
            'r' | 'l' | 'v' => {
                let a = c.node(&e.nodes[0])?;
                let b = c.node(&e.nodes[1])?;
                if e.kind == 'v' && e.name.eq_ignore_ascii_case(source) {
                    port = Some((a, b));
                } else {
                    connect(a, b);
                }
            }
            _ => return None,
        }
    }
    if let Some(rc) = &deck.parasitics {
        for (a, b, _) in rc.resistances() {
            connect(c.node(a)?, c.node(b)?);
        }
    }
    let (start, end) = port?;
    let mut pending = vec![start];
    while let Some(node) = pending.pop() {
        if node == end {
            return Some(false);
        }
        if let Some(neighbors) = graph.remove(&node) {
            pending.extend(neighbors);
        }
    }
    Some(true)
}

pub(super) fn transfer(deck: &LoadedDeck, c: &Circuit) -> Result<zams_solve::TransferFunction> {
    let tf = deck.tf.as_ref().ok_or("tf requires a .tf card")?;
    deck.resistances(c)?.check_implicit_dc(c)?;
    let mut result = c
        .dc_transfer_function(&tf.output, &tf.input, &Backend::Auto)
        .map_err(crate::outcome::execution)?;
    if c.branch(&tf.input).is_some() && open_dc_port(deck, c, &tf.input) == Some(true) {
        result.r_in = f64::INFINITY;
        if matches!(&tf.output, zams_solve::SensOutput::Current(name) if name.eq_ignore_ascii_case(&tf.input))
        {
            result.gain = 0.;
            result.r_out = f64::INFINITY;
        }
    }
    Ok(result)
}

fn transfer_function(deck: &LoadedDeck, table: &mut Table) -> Result<()> {
    let result = transfer(deck, &circuit(deck)?)?;
    table.columns(["gain", "rin", "rout"].map(String::from))?;
    table.extended_row(&[result.gain, result.r_in, result.r_out]);
    Ok(())
}

enum SourceSweep {
    Single {
        source: String,
        label: String,
        values: Vec<f64>,
    },
    Nested {
        inner: DcSweep,
        outer: DcSweep,
    },
}

impl SourceSweep {
    fn stepped(axis: &DcSweep) -> Result<Self> {
        // A zero divisor would turn the size estimate into a point-limit error.
        if axis.step == 0. {
            return Err("invalid DC sweep: --step must be nonzero".into());
        }
        crate::limits::dc(axis, None)?;
        Ok(Self::Single {
            source: axis.source.clone(),
            label: "source_value".into(),
            values: axis.values()?,
        })
    }

    fn set_start(&self, deck: &mut LoadedDeck) -> Result<()> {
        match self {
            Self::Single { source, values, .. } => {
                deck.set_dc_source(source, *values.first().ok_or("empty DC source sweep")?)
            }
            Self::Nested { inner, outer } => {
                deck.set_dc_source(&inner.source, inner.start)?;
                deck.set_dc_source(&outer.source, outer.start)
            }
        }
    }
}

pub(crate) const NESTED_COLUMNS: [&str; 2] = ["outer_value", "inner_value"];

fn dc_override(flags: &Flags) -> bool {
    ["--source", "--start", "--stop", "--step"]
        .iter()
        .any(|k| flags.contains_key(*k))
}

fn dc_sweep(deck: &LoadedDeck, flags: &Flags) -> Result<Option<SourceSweep>> {
    if dc_override(flags) {
        return SourceSweep::stepped(&DcSweep {
            source: deck.element_name(required(flags, "--source")?)?.into(),
            start: scalar(flags, "--start")?,
            stop: scalar(flags, "--stop")?,
            step: scalar(flags, "--step")?,
        })
        .map(Some);
    }
    if let Some(axis) = &deck.dc_list {
        return Ok(Some(SourceSweep::Single {
            source: axis.source.clone(),
            label: axis.label.clone(),
            values: axis.values.clone(),
        }));
    }
    match (&deck.dc, &deck.dc2) {
        (Some(inner), Some(outer)) => {
            crate::limits::dc(inner, Some(outer))?;
            Ok(Some(SourceSweep::Nested {
                inner: inner.clone(),
                outer: outer.clone(),
            }))
        }
        (Some(inner), None) => SourceSweep::stepped(inner).map(Some),
        (None, _) => Ok(None),
    }
}

fn dc_prediction_damping(circuit: &Circuit) -> f64 {
    // Honor device opt-outs even for two-terminal laws. A non-monotone
    // I-V curve can admit several roots at the same sweep value.
    if !circuit.can_predict_dc() {
        return 0.;
    }
    // Back off from OSDI junction limiter boundaries.
    if circuit.traits().osdi {
        0.99
    } else {
        1.
    }
}

// Only accepted solutions enter the secant. Reuse the older vector for the
// speculative guess, leaving the last solution intact for a warm-start retry.
#[derive(Default)]
struct DcHistory {
    last: Option<(f64, Vec<f64>)>,
    older: Option<(f64, Vec<f64>)>,
}

impl DcHistory {
    // Only single-axis sweeps have a continuation interval. Keep the secant
    // in deck coordinates, but convert both endpoints to solver biases.
    fn single_step<'a>(
        &mut self,
        value: f64,
        damping: f64,
        source_bias: impl Fn(f64) -> (&'a str, f64),
        mut solve: impl FnMut(
            Option<&[f64]>,
            bool,
            (&'a str, f64),
            Option<f64>,
        ) -> Result<Option<Vec<f64>>>,
    ) -> Result<&[f64]> {
        let target = source_bias(value);
        let last = self.last.as_ref().map(|(v, _)| *v);
        self.step(value, damping, |guess, speculative| {
            // A prediction isn't a converged seed. Repeated biases retain
            // the settled switch state but have no interval to subdivide.
            let previous = last
                .filter(|_| !speculative)
                .map(|v| source_bias(v).1)
                .filter(|&v| v != target.1);
            solve(guess, speculative, target, previous)
        })
    }

    fn step(
        &mut self,
        value: f64,
        damping: f64,
        mut solve: impl FnMut(Option<&[f64]>, bool) -> Result<Option<Vec<f64>>>,
    ) -> Result<&[f64]> {
        let guess = self.last.as_ref().map(|(_, x)| x.as_slice());
        let predicted = match (&self.last, &mut self.older) {
            (Some((v1, x1)), Some((v2, x2))) => {
                let alpha = damping * ((value - *v1) / (*v1 - *v2));
                // A regular grid has alpha near one in either direction.
                if alpha > 0. && alpha <= 2. && x1.len() == x2.len() {
                    for (a, &b) in x2.iter_mut().zip(x1) {
                        *a = alpha.mul_add(b - *a, b);
                    }
                    x2.iter().all(|a| a.is_finite()).then_some(x2.as_slice())
                } else {
                    None
                }
            }
            _ => None,
        };
        // Only a rejected Newton prediction returns None. Evaluation and
        // validation errors are terminal, even on the speculative path.
        let trial = match predicted {
            Some(seed) => solve(Some(seed), true)?,
            None => None,
        };
        let x = match trial {
            Some(x) => x,
            None => solve(guess, false)?.ok_or("missing DC solution")?,
        };
        let previous = self.last.replace((value, x));
        self.older = if damping > 0. { previous } else { None };
        Ok(&self.last.as_ref().unwrap().1)
    }
}

struct DcSample {
    specs: Vec<crate::measure::Measure>,
    at: f64,
    values: Vec<[f64; 2]>,
    offset: usize,
    last: bool,
}

// A .dc data= row without an inner source sweep is a single operating
// point. Use the same zero coordinate as scalar DC in Monte Carlo.
fn measure_dc_bias(
    deck: &LoadedDeck,
    specs: &[crate::measure::Measure],
    c: &Circuit,
    x: &[f64],
    table: &mut Table,
) -> Result<()> {
    if let Some(sample) = &mut table.dc_sample {
        let readings = crate::measure::start_selected(&sample.specs, deck, "dc", c)?;
        sample.values = readings
            .iter()
            .map(|m| m.state_values(c, sample.at, x))
            .collect::<Result<_>>()?;
        return Ok(());
    }
    let mut readings = crate::measure::start_selected(specs, deck, "dc", c)?;
    crate::measure::sample_at(&mut readings, c, 0., x)?;
    table.measure(&readings)
}

// Wrap exactly one bias solve, including any implicit DC solve in a sweep.
// DC iterations reset with each solve, whereas sparse calls accumulate
// across a workspace (including clones reused by a linear MC worker).
fn counted_dc<T>(
    c: &mut Circuit,
    counters: &mut Option<PhaseCounters>,
    solve: impl FnOnce(&mut Circuit) -> T,
) -> T {
    let Some(counts) = counters else {
        return solve(c);
    };
    let (f0, r0) = c.sparse_calls();
    let result = solve(c);
    let (f, r) = c.sparse_calls();
    counts.merge(PhaseCounters {
        newton_iterations: c.dc_stats().iterations as u64,
        lu_factorizations: f - f0,
        lu_refactorizations: r - r0,
        ..Default::default()
    });
    result
}

// Each outer bias starts a new measurement interval in both output modes.
fn nested_dc(
    deck: &LoadedDeck,
    c: &Circuit,
    specs: &[crate::measure::Measure],
    inner: &DcSweep,
    outer: &DcSweep,
    table: &mut Table,
    mut emit: impl FnMut(&mut Table, &zams_solve::NestedDcPoint) -> Result<()>,
) -> Result<()> {
    let resistances = deck.resistances(c)?;
    let columns = deck.solver_axis(inner);
    let rows = deck.solver_axis(outer);
    let result = c.dc_sweep_nested(&columns, &rows, &Backend::Auto);
    let mut points = resistances
        .sweep_result(result, c)
        .map_err(crate::outcome::execution)?;
    // This fresh circuit runs the whole grid inside one solver call. Only
    // the OSDI histogram spans all biases in that call.
    if let Some(counts) = &mut table.counters {
        (counts.lu_factorizations, counts.lu_refactorizations) = c.sparse_calls();
        counts.newton_iterations = if c.traits().osdi {
            c.newton_timing().newton_iters_total()
        } else {
            c.dc_stats().iterations as u64
        };
    }
    // Measurements and table coordinates use the original grid. Recreate
    // it directly to avoid rounding the coordinates by scaling them back.
    if matches!(columns, std::borrow::Cow::Owned(_)) || matches!(rows, std::borrow::Cow::Owned(_)) {
        let columns = inner.values()?;
        let rows = outer.values()?;
        if columns.len().checked_mul(rows.len()) != Some(points.len()) {
            return Err("current multiplier changed the nested DC grid size".into());
        }
        for (row, y) in points.chunks_mut(columns.len()).zip(rows) {
            for (point, &x) in row.iter_mut().zip(&columns) {
                point.outer = y;
                point.inner = x;
            }
        }
    }
    for row in points.chunk_by(|a, b| a.outer == b.outer) {
        let mut measures = crate::measure::start_selected(specs, deck, "dc", c)?;
        for point in row {
            resistances.check(0., &point.x)?;
            deck.check_swept_bias(c, &point.x)?;
            emit(table, point)?;
            crate::measure::sample_at(&mut measures, c, point.inner, &point.x)?;
        }
        if !measures.is_empty() {
            writeln!(table.diagnostics, "{}={}", outer.source, row[0].outer)?;
            table.measure(&measures)?;
        }
    }
    Ok(())
}

pub(crate) fn temperature_axis(deck: &LoadedDeck) -> bool {
    deck.dc
        .as_ref()
        .is_some_and(|d| d.source.eq_ignore_ascii_case("temp"))
        || deck
            .dc_list
            .as_ref()
            .is_some_and(|d| d.source.eq_ignore_ascii_case("temp"))
}

// Keep the .dc metadata for batch plots while rebuilding devices for
// each resistance or temperature, including local model coefficients.
pub(crate) fn rebuild_grid(cards: &mut crate::cards::Cards) -> Result<Option<String>> {
    let Some(index) = cards.lines.iter().position(|line| {
        crate::cards::split(&line.text)
            .0
            .eq_ignore_ascii_case(".dc")
    }) else {
        return Ok(None);
    };
    let line = &cards.lines[index];
    let fields = crate::front::comma_fields(crate::cards::split(&line.text).1)?;
    // Lower the outer coordinate first, preserving the original inner
    // sweep card for the plot scale and the measurement engine.
    let outer = if crate::front::mixed_dc_axes(&fields) {
        if fields[4].starts_with(['r', 'R']) {
            cards.dc_resistor = Some(fields[4].to_ascii_lowercase());
        }
        let outer = zams_solve::SpiceLine {
            text: format!(".step {}", fields[4..].join(" ")),
            source: line.source.clone(),
        };
        cards.lines[index].text = format!(".dc {}", fields[..4].join(" "));
        Some(outer)
    } else {
        None
    };
    let line = &cards.lines[index];
    let args = crate::cards::split(&line.text).1;
    let fields = crate::front::comma_fields(args)?;
    let name = crate::cards::positional(args).0.to_ascii_lowercase();
    if name != "temp" && !name.starts_with('r') {
        if let Some(outer) = outer {
            cards.insert_base(outer);
        }
        return Ok(None);
    }
    if fields.len() != 4
        && !fields
            .get(1)
            .is_some_and(|s| s.eq_ignore_ascii_case("list"))
    {
        return Err(
            crate::front::located(line, format!("expected dc {name} START STOP STEP")).into(),
        );
    }
    let grid = zams_solve::SpiceLine {
        text: format!(".step {args}"),
        source: line.source.clone(),
    };
    if name == "temp" {
        cards
            .lines
            .retain(|l| !crate::cards::split(&l.text).0.eq_ignore_ascii_case(".temp"));
    } else if !cards
        .lines
        .iter()
        .any(|l| crate::cards::split(&l.text).0.eq_ignore_ascii_case(&name))
    {
        return Err(crate::front::located(line, format!("unknown .dc resistor {name}")).into());
    }
    if name != "temp" {
        cards.dc_resistor = Some(name.clone());
    }
    if let Some(outer) = outer {
        cards.insert_base(outer);
    }
    cards.insert_base(grid);
    Ok(Some(name))
}

fn same_switches(a: &LoadedDeck, b: &LoadedDeck) -> bool {
    fn switches(deck: &LoadedDeck) -> impl Iterator<Item = (char, &str, &[String], &[String])> {
        deck.elements()
            .iter()
            .filter(|e| matches!(e.kind, 's' | 'w'))
            .map(|e| {
                (
                    e.kind,
                    e.name.as_str(),
                    e.nodes.as_slice(),
                    e.args.as_slice(),
                )
            })
    }
    switches(a).eq(switches(b))
}

impl crate::front::ParameterCurve<'_> {
    // The row binder has already applied this value to every dependent
    // expression. Keep the coordinate for plots without sweeping a source.
    pub(crate) fn bind(&self, deck: &mut LoadedDeck) -> Result<()> {
        let at = deck
            .coordinates
            .remove(self.axis)
            .ok_or("missing DC coordinate")?;
        deck.dc_list = Some(crate::deck::DcList {
            source: self.axis.into(),
            label: self.axis.into(),
            values: vec![at],
            parameter: true,
        });
        Ok(())
    }

    pub(crate) fn run(
        &self,
        bound: (&LoadedDeck, Circuit),
        workers: usize,
        counters: &mut Option<PhaseCounters>,
        mut load: impl FnMut(usize) -> Result<LoadedDeck>,
        mut emit: impl FnMut(f64, &[f64], Circuit, &LoadedDeck) -> Result<()>,
    ) -> Result<()> {
        let (root, circuit) = bound;
        let capture = circuit.failure_capture().cloned();
        let mut bound_circuit = Some(circuit);
        let mut build = |index| -> Result<_> {
            if index == self.bound {
                return Ok((None, bound_circuit.take().ok_or("duplicate DC point")?));
            }
            let deck = load(index)?;
            let mut circuit = dc_circuit(&deck, workers)?;
            if let Some(capture) = &capture {
                circuit.set_failure_capture(capture);
            }
            Ok((Some(deck), circuit))
        };
        let mut points = self.points.clone();
        let mut index = points.next().ok_or("empty DC parameter curve")?;
        let (mut current, mut circuit) = build(index)?;
        let mut guess = None;
        loop {
            let deck = current.as_ref().unwrap_or(root);
            let value = deck
                .coordinates
                .get(self.axis)
                .copied()
                .or_else(|| deck.dc_list.as_ref()?.values.first().copied())
                .ok_or("missing DC coordinate")?;
            let resistances = deck.resistances(&circuit)?;
            let x = counted_dc(&mut circuit, counters, |c| {
                resistances.operating_point(c, 0., guess.as_deref(), None)
            })
            .map_err(|e| crate::outcome::execution(format!("dc {}={value}: {e}", self.axis)))?;
            deck.check_swept_bias(&circuit, &x)?;
            let switches = circuit.switch_state_snapshot();
            // Scalar MC replays earlier biases privately and reports only
            // the requested row. DC and batch report the entire curve.
            if index >= self.bound {
                emit(value, &x, circuit, deck)?;
            }
            let Some(i) = points.next() else { break };
            index = i;
            let (next, next_circuit) = build(i)?;
            let next_deck = next.as_ref().unwrap_or(root);
            circuit = next_circuit;
            // A guard may add or remove unrelated devices. The Newton
            // vector needs the same topology, switch bits only need the
            // same ordered switches and connections.
            let same = deck.same_sweep_topology(next_deck);
            if !switches.is_empty() && (same || same_switches(deck, next_deck)) {
                circuit.seed_switch_state(&switches)?;
            }
            guess = (same && x.len() == circuit.initial().len()).then_some(x);
            current = next;
        }
        Ok(())
    }

    fn table(
        &self,
        mut deck: LoadedDeck,
        (command, flags): (&str, &Flags),
        table: &mut Table,
        workers: usize,
        axes: &[String],
        load: impl FnMut(usize) -> Result<LoadedDeck>,
    ) -> Result<()> {
        check_control_destinations(&deck, flags)?;
        self.bind(&mut deck)?;
        let c = table.dc_circuit(&deck, workers)?;
        let mut readings = if command == "dc" {
            crate::measure::start_deck(&deck, "dc", &c)?
        } else {
            Vec::new()
        };
        let waveform = flags.contains_key("--probe") || !table.requests.is_empty();
        let mut labels = Vec::new();
        if waveform {
            let probes =
                table.waveform_selection(&deck, &c, flags, raw::Analysis::Dc(self.axis, None))?;
            labels.extend(probes.iter().map(ToString::to_string));
            table.columns(labels.iter().cloned())?;
        }
        let labels = labels.iter().map(String::as_str).collect::<Vec<_>>();
        let mut row = vec![0.; 1 + labels.len()];
        let mut counters = table.counters.take();
        self.run(
            (&deck, c),
            workers,
            &mut counters,
            load,
            |at, x, c, point| {
                for m in &mut readings {
                    m.sample_rebuilt(point, &c, at, x)
                        .map_err(crate::outcome::input_source)?;
                }
                if point.coordinates.contains_key(self.axis) {
                    table.prefix = table.coordinate_prefix(axes, &point.coordinates);
                }
                if !waveform {
                    return op::table(point, command, flags, op::Bias::Solved(x), table, c);
                }
                let signals = op::Signals::bind(point, &c, &[], &labels)?;
                row[0] = at;
                signals.sample(&c, x, &mut row[1..])?;
                table.numeric_row(row[1..].iter().copied().map(Some));
                if let Some(plot) = &mut table.raw {
                    plot.row(&row)?;
                }
                Ok(())
            },
        )?;
        table.counters = counters;
        table.measure(&readings)
    }
}

#[derive(Default)]
struct DcContinuation {
    nominal: RebuiltDc,
    // Each mismatch draw has independent minus and plus branches.
    paired: BTreeMap<u64, Box<[RebuiltDc; 2]>>,
}

// A temperature or resistance sweep restamps the circuit at every bias.
// Retain the accepted solution and settled switch bits for one curve only.
// Conditional cards can change row and switch order even at the same size.
#[derive(Default)]
pub(crate) struct RebuiltDc {
    solution: Vec<f64>,
    voltages: Vec<(String, zams_solve::Node)>,
    branches: Vec<(String, zams_solve::Node)>,
    switches: BTreeMap<String, bool>,
}

impl RebuiltDc {
    pub(crate) fn solve(
        &mut self,
        deck: &LoadedDeck,
        c: &mut Circuit,
        bias: Option<(&str, f64)>,
        counters: &mut Option<PhaseCounters>,
    ) -> Result<Vec<f64>> {
        let mut initial = c.initial();
        let same_rows = self.solution.len() == initial.len()
            && c.named_voltages()
                .eq(self.voltages.iter().map(|(s, n)| (s.as_str(), *n)))
            && c.named_branches()
                .eq(self.branches.iter().map(|(s, n)| (s.as_str(), *n)));
        if !same_rows {
            // New and private rows keep the freshly assembled initial values.
            let nodes = self.voltages.iter().map(|(name, old)| (c.node(name), old));
            let branches = self
                .branches
                .iter()
                .map(|(name, old)| (c.branch(name), old));
            for (row, &old) in nodes.chain(branches) {
                if let Some(node) = row.filter(|&n| n != zams_solve::GROUND) {
                    initial[node.0] = voltage(&self.solution, old);
                }
            }
            self.voltages = c.named_voltages().map(|(s, n)| (s.to_owned(), n)).collect();
            self.branches = c.named_branches().map(|(s, n)| (s.to_owned(), n)).collect();
        }
        let guess = if self.solution.is_empty() {
            None
        } else if same_rows {
            Some(self.solution.as_slice())
        } else {
            Some(initial.as_slice())
        };
        if !self.switches.is_empty() {
            let mut bits = c.switch_state_snapshot();
            for (name, &on) in &self.switches {
                if let Some(index) = c.switch_index(name) {
                    bits[index] = on;
                }
            }
            c.seed_switch_state(&bits)?;
        }
        let x = counted_dc(c, counters, |c| {
            deck.resistances(c)?.operating_point(c, 0., guess, bias)
        })?;
        self.solution.clone_from(&x);
        self.switches.clear();
        let bits = c.switch_state_snapshot();
        if !bits.is_empty() {
            let names = deck
                .elements()
                .iter()
                .filter(|e| matches!(e.kind, 's' | 'w'))
                .map(|e| &e.name)
                .chain(deck.extra.iter().filter_map(|(device, _)| match device {
                    crate::devices::Extra::CurrentSwitch { name, .. } => Some(name),
                    _ => None,
                }));
            for name in names {
                if let Some(index) = c.switch_index(name) {
                    self.switches.insert(name.clone(), bits[index]);
                }
            }
        }
        Ok(x)
    }
}

pub(crate) fn rebuild_dc(
    plan: &DeckPlan,
    axis: &str,
    points: std::ops::Range<usize>,
    trial: Option<u64>,
    workers: usize,
    mut emit: impl FnMut(f64, &[f64], &Circuit, &LoadedDeck) -> Result<()>,
) -> Result<()> {
    let mut history = RebuiltDc::default();
    for i in points {
        let deck = match trial {
            Some(run) => plan.point_for_run(i, run, &plan.models),
            None => plan.point(i, &plan.models),
        }
        .map_err(crate::outcome::input_source)?;
        let value = *deck.coordinates.get(axis).ok_or("missing DC coordinate")?;
        let mut c = dc_circuit(&deck, workers)?;
        let x = history
            .solve(&deck, &mut c, None, &mut None)
            .map_err(|e| format!("dc {axis}={value}: {e}"))?;
        emit(value, &x, &c, &deck)?;
    }
    Ok(())
}

impl Table {
    fn dc_circuit(&self, deck: &LoadedDeck, workers: usize) -> Result<Circuit> {
        let mut c = dc_circuit(deck, workers)?;
        if let Some(output) = &self.forensics {
            output.observe(&mut c);
        }
        Ok(c)
    }
}

fn dc_circuit(deck: &LoadedDeck, workers: usize) -> Result<Circuit> {
    let c = deck.circuit()?;
    c.set_osdi_workers(workers);
    Ok(c)
}

fn dc_bias(
    deck: &LoadedDeck,
    c: &mut Circuit,
    counters: &mut Option<PhaseCounters>,
) -> Result<Vec<f64>> {
    let resistances = deck.resistances(c)?;
    counted_dc(c, counters, |c| {
        resistances.operating_point(c, 0., None, None)
    })
    .map_err(crate::outcome::execution)
}

fn table_dc_bias(deck: &LoadedDeck, c: &mut Circuit, table: &mut Table) -> Result<Vec<f64>> {
    match &mut table.dc_continuation {
        Some(history) => history
            .nominal
            .solve(deck, c, None, &mut table.counters)
            .map_err(crate::outcome::execution),
        None => dc_bias(deck, c, &mut table.counters),
    }
}

fn dc(mut deck: LoadedDeck, flags: &Flags, table: &mut Table, workers: usize) -> Result<()> {
    let sweep = if table
        .requests
        .first()
        .is_some_and(|r| r.target == raw::Target::Op)
    {
        None
    } else {
        dc_sweep(&deck, flags)?
    };
    // An explicit control OP uses the original source biases. Keep its
    // probes and files separate from the sweep and its stdout table.
    if !table.op_requests.is_empty() {
        let mut op = Table {
            run: table.run,
            requests: table.op_requests.clone(),
            ..Default::default()
        };
        let mut c = table.dc_circuit(&deck, workers)?;
        let (_, nodes) = op.waveform_probes(&deck, &c, flags, raw::Analysis::Op)?;
        let x = dc_bias(&deck, &mut c, &mut table.counters)?;
        let row: Vec<_> = nodes.iter().map(|n| n.voltage(&x)).collect();
        if row.iter().any(|v| !v.is_finite()) {
            return Err("non-finite analysis result".into());
        }
        let mut plots = op.raw.ok_or("missing OP plot")?;
        plots.row(&row)?;
        table.op_raw = Some(plots);
    }
    if let Some(sweep) = &sweep {
        sweep.set_start(&mut deck)?;
    }
    let c = table.dc_circuit(&deck, workers)?;
    let (axes, analysis): (&[&str], _) = match &sweep {
        None => (&[], raw::Analysis::Op),
        Some(SourceSweep::Single { label, source, .. }) => {
            (&[label], raw::Analysis::Dc(source, None))
        }
        Some(SourceSweep::Nested { inner, outer }) => (
            &NESTED_COLUMNS,
            raw::Analysis::Dc(&inner.source, Some(&outer.source)),
        ),
    };
    let probes = table.waveform_selection(&deck, &c, flags, analysis)?;
    // Device currents such as MOS drain current need the full bias solution,
    // just as they do for a deck .save selection.
    let labels: Vec<_> = probes.iter().map(ToString::to_string).collect();
    let names: Vec<_> = labels.iter().map(String::as_str).collect();
    let signals = op::Signals::bind(&deck, &c, &[], &names)?;
    table.columns(axes.iter().copied().map(str::to_owned).chain(labels))?;
    let mut row = vec![0.; axes.len() + probes.len()];
    op::biases(
        &deck,
        c,
        &deck.measures,
        op::Bias::Solve(sweep),
        table,
        |table, circuit, x, coordinates| {
            let (prefix, values) = row.split_at_mut(coordinates.len());
            prefix.copy_from_slice(coordinates);
            signals.sample(circuit, x, values)?;
            table.numeric_row(row.iter().copied().map(Some));
            if let Some(plot) = &mut table.raw {
                // RAW puts the fast axis first. CSV lists the outer bias first.
                if coordinates.len() == 2 {
                    row.swap(0, 1);
                }
                plot.row(&row)?;
            }
            Ok(())
        },
    )
}

pub(super) fn single_dc(
    deck: &LoadedDeck,
    c: &mut Circuit,
    resistances: &crate::devices::resistance::Resistances,
    source: &str,
    values: &[f64],
    counters: &mut Option<PhaseCounters>,
    mut observe: impl FnMut(f64, &[f64], &Circuit) -> Result<()>,
) -> Result<()> {
    let mut history = DcHistory::default();
    let damping = dc_prediction_damping(c);
    for &value in values {
        let x = history
            .single_step(
                value,
                damping,
                |v| deck.source_bias(source, v),
                |guess, speculative, bias, previous| {
                    counted_dc(c, counters, |c| {
                        if speculative {
                            let trial =
                                c.try_dc_prediction(guess.unwrap(), bias, &Backend::Auto)?;
                            if let Some(x) = &trial {
                                resistances.check(0., x)?;
                            }
                            return Ok(trial);
                        }
                        debug_assert!(previous.is_none() || guess.is_some());
                        resistances
                            .operating_point_with_prev_bias(c, 0., guess, Some(bias), previous)
                            .map(Some)
                    })
                },
            )
            .map_err(|e| crate::outcome::execution(format!("DC solve at {source}={value}: {e}")))?;
        deck.check_swept_bias(c, x)?;
        observe(value, x, c)?;
    }
    Ok(())
}

pub(crate) const SPLITMIX_GAMMA: u64 = 0x9e3779b97f4a7c15;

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

const MAX_THREADS: usize = 256;
// The LTI solver partitions each grid into 20 fixed chunks. Larger budgets
// can still run more independent deck points or parameter draws.
const FREQUENCY_CHUNKS: usize = 20;

pub(super) fn worker_count(key: &str, value: &str) -> Result<usize> {
    if value == "auto" {
        return Ok(std::thread::available_parallelism().map_or(1, |n| n.get().min(8)));
    }
    crate::integer::<usize>(value)
        .ok()
        .filter(|n| (1..=MAX_THREADS).contains(n))
        .ok_or_else(|| {
            crate::Exit::Usage.error(format!(
                "{key} requires an integer from 1 through {MAX_THREADS} or auto"
            ))
        })
}

pub(super) fn threads(flags: &Flags) -> Result<usize> {
    flags
        .get("--threads")
        .map_or(Ok(20), |value| worker_count("--threads", value))
}

fn mc_workers(flags: &Flags) -> Result<usize> {
    let budget = threads(flags)?;
    let key = match (
        flags.contains_key("--jobs"),
        flags.contains_key("--workers"),
    ) {
        (true, true) => return Err("choose either --jobs or --workers".into()),
        (true, false) => "--jobs",
        (false, true) => "--workers",
        (false, false) => return Ok(budget),
    };
    let jobs = worker_count(key, &flags[key])?;
    Ok(if flags.contains_key("--threads") {
        jobs.min(budget)
    } else {
        jobs
    })
}

impl Table {
    // Collect at most one warning per instance on the actual analysis grid.
    // Publication happens in deck order, including for parallel sweeps.
    fn check_nport_band(&mut self, deck: &LoadedDeck, highest_hz: f64) {
        self.nport_warnings.extend(
            deck.nports
                .iter()
                .filter_map(|port| port.extrapolation_warning(highest_hz)),
        );
    }

    fn orbit(
        &mut self,
        c: &Circuit,
        fund: f64,
        k: usize,
    ) -> zams_solve::Result<zams_solve::HarmonicBalance> {
        if let Some(method) = self.hb_krylov {
            let (orbit, work) = c.harmonic_balance_krylov(fund, k, method)?;
            if self.json {
                let name = match method {
                    zams_solve::HbKrylov::Standard => "standard",
                    zams_solve::HbKrylov::GcroDr { .. } => "coupled-gcrodr",
                };
                self.summaries.push((
                    "hb_krylov",
                    format!(
                        r#"{{"point":{},"preconditioner":"{name}","corrections":{},"iterations":{},"matvecs":{},"recycled_vectors":{},"fallbacks":{}}}"#,
                        self.run,
                        work.len(),
                        work.iter().map(|w| w.iterations).sum::<usize>(),
                        work.iter().map(|w| w.matvecs).sum::<usize>(),
                        work.iter().map(|w| w.recycled).sum::<usize>(),
                        work.iter().filter(|w| w.fallback).count(),
                    ),
                ));
            }
            return Ok(orbit);
        }
        match &mut self.orbit_cache {
            Some(cache) => cache.solve(c, fund, k),
            None => c.harmonic_balance(fund, k),
        }
    }
    pub(crate) fn batch(json: bool) -> Self {
        Self {
            json,
            ..Default::default()
        }
    }
    pub(crate) fn result(&self) -> (&[String], &str) {
        (&self.columns, &self.rows)
    }
    pub(crate) fn sample(&mut self, values: impl IntoIterator<Item = f64>) {
        if self.json {
            self.numeric_row(values.into_iter().map(|v| v.is_finite().then_some(v)));
        }
    }
}
pub(crate) fn embedded(
    deck: &LoadedDeck,
    c: &Circuit,
    kind: crate::cards::Analysis,
    workers: usize,
    cache: &mut zams_solve::OrbitCache,
    table: &mut Table,
) -> Result<usize> {
    use crate::cards::Analysis::*;
    let mut flags = Flags::new();
    match kind {
        Stb => {
            lti::run("stb", deck, &flags, table, workers)?;
            // Embedded analyses have no standalone sweep commit.
            if let Some(warning) = table.stb_warning.take() {
                writeln!(std::io::stderr(), "{warning}")?;
            }
        }
        Xf => lti::xf(deck, &flags, table, workers)?,
        Hb | Pss | Pnoise | Hbxf => {
            table.orbit_cache = Some(std::mem::take(cache));
            let result = if matches!(kind, Hb | Pss) {
                flags.insert("--spectrum".into(), String::new());
                let labels = deck.saves.hb_probes(deck, c);
                if labels.is_empty() {
                    return Err("missing HB output".into());
                }
                // Each projection uses the same orbit and the standalone spectrum columns.
                labels.into_iter().try_for_each(|label| {
                    flags.insert("--probe".into(), label);
                    hb::run(deck, &flags, table, workers)
                })
            } else {
                hb::run(deck, &flags, table, workers)
            };
            *cache = table.orbit_cache.take().unwrap();
            result?;
            table.emit_phase_warning()?;
        }
        _ => unreachable!(),
    }
    Ok(table.rows.lines().count())
}

#[cfg(test)]
mod dc_tests {
    use super::*;

    #[test]
    fn ascending_and_descending_biases_follow_the_accepted_seed() -> Result<()> {
        for sign in [1., -1.] {
            let mut history = DcHistory::default();
            let scale = |v| ("I1", 3. * v);
            let mut calls = Vec::new();
            for value in [sign, 3. * sign, 4. * sign, 5. * sign] {
                history.single_step(value, 1., scale, |guess, speculative, bias, previous| {
                    assert_eq!(bias, scale(value));
                    calls.push((speculative, previous));
                    if let Some(prev) = previous {
                        assert_eq!(guess.unwrap(), [prev]);
                    }
                    // Accept one prediction, then retry from that solution.
                    Ok((!speculative || value == 4. * sign).then(|| vec![bias.1]))
                })?;
            }
            assert_eq!(
                calls,
                [
                    (false, None),
                    (false, Some(3. * sign)),
                    (true, None),
                    (true, None),
                    (false, Some(12. * sign)),
                ]
            );
        }
        Ok(())
    }

    #[test]
    fn same_bias_switch_settling_keeps_the_seed_without_subdivision() -> Result<()> {
        let cards = sweep_cards(
            "Vgate gate 0 0\nVrail rail 0 1\nS1 rail out gate 0 contact\n\
             .model contact sw(ron=1k roff=1meg vt=0.5 vh=0.2)\nR1 out 0 1k",
        );
        let deck = DeckPlan::new(&cards, &Flags::new(), None)?.point(0, &Default::default())?;
        let run = |workers| -> Result<_> {
            let mut circuit = deck.circuit()?;
            circuit.set_osdi_workers(workers);
            let damping = dc_prediction_damping(&circuit);
            assert_eq!(damping, 0.);
            let out = circuit.node("out").unwrap();
            let mut history = DcHistory::default();
            let mut bits = Vec::new();
            for (value, expected) in [(0., None), (1., Some(0.)), (1., None), (0.5, Some(1.))] {
                let x = history.single_step(
                    value,
                    damping,
                    |v| deck.source_bias("Vgate", v),
                    |guess, speculative, bias, previous| {
                        assert!(!speculative);
                        assert_eq!(previous, expected);
                        if value == 1. && previous.is_none() {
                            assert_eq!(voltage(guess.unwrap(), out), 0.5);
                        }
                        Ok(Some(circuit.operating_point(
                            guess,
                            Some(bias),
                            &Backend::Auto,
                        )?))
                    },
                )?;
                if value != 0. {
                    assert_eq!(voltage(x, out), 0.5);
                }
                bits.extend(x.iter().map(|v| v.to_bits()));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn secant_uses_actual_spacing_and_retries_last_solution() -> Result<()> {
        for sign in [1., -1.] {
            let mut history = DcHistory::default();
            history.step(0., 1., |guess, _| {
                assert!(guess.is_none());
                Ok(Some(vec![1., 2.]))
            })?;
            history.step(2. * sign, 1., |guess, _| {
                assert_eq!(guess.unwrap(), [1., 2.]);
                Ok(Some(vec![3., -2.]))
            })?;
            let mut calls = 0;
            history.step(3. * sign, 1., |guess, _| {
                calls += 1;
                if calls == 1 {
                    assert_eq!(guess.unwrap(), [4., -4.]);
                    return Ok(None);
                }
                assert_eq!(guess.unwrap(), [3., -2.]);
                Ok(Some(vec![4., 0.]))
            })?;
            assert_eq!(calls, 2);
            history.step(4. * sign, 1., |guess, _| {
                assert_eq!(guess.unwrap(), [5., 2.]);
                Ok(Some(vec![5., 2.]))
            })?;
        }
        Ok(())
    }

    #[test]
    fn unsafe_secants_revert_to_the_complete_previous_vector() -> Result<()> {
        for (v2, v, x2) in [
            (1., 2., vec![0., 1.]),
            (0., 0., vec![0., 1.]),
            (0., 4., vec![0., 1.]),
            (0., 2., vec![0., -f64::MAX]),
            (0., 2., vec![0.]),
        ] {
            let mut history = DcHistory {
                older: Some((v2, x2)),
                last: Some((1., vec![1., 1e308])),
            };
            history.step(v, 1., |guess, _| {
                assert_eq!(guess.unwrap(), [1., 1e308]);
                Ok(Some(vec![1., 1.]))
            })?;
        }
        Ok(())
    }

    fn sweep_cards(text: &str) -> crate::cards::Cards {
        crate::cards::Cards {
            lines: text
                .lines()
                .map(|text| zams_solve::SpiceLine {
                    text: text.into(),
                    source: None,
                })
                .collect(),
            ..Default::default()
        }
    }

    fn diode_sweep() -> crate::cards::Cards {
        sweep_cards("Vin in 0 0\nR1 in out 1k\nD1 out 0 is=1e-14 vt=0.026\n.dc Vin 0 1 0.025")
    }

    #[test]
    fn two_terminal_negative_differential_resistance_disables_secants() -> Result<()> {
        // From 0 and 1 V the secant would start at 2 V, beyond the
        // turning point at 1.8 V and on the wrong solution branch.
        let cards = sweep_cards(
            "I1 0 out 0\nR1 out 0 2\nB1 out 0 I=max(v(out)-0.5,0)-3*max(0,v(out)-1.8)\n.dc I1 0 2 1",
        );
        let flags = Flags::from([("--probe".into(), "v(out)".into())]);
        let deck = DeckPlan::new(&cards, &flags, None)?.point(0, &Default::default())?;
        assert_eq!(dc_prediction_damping(&deck.circuit()?), 0.);
        let mut table = Table::default();
        dc(deck, &flags, &mut table, 1)?;
        let last = table
            .rows
            .lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1;
        assert!((last.parse::<f64>()? - 5. / 3.).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn secant_reduces_newton_work_on_a_diode_sweep() -> Result<()> {
        let cards = diode_sweep();
        let flags = Flags::new();
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let iterations = |damping| -> Result<usize> {
            let deck = plan.point(0, &Default::default())?;
            let sweep = deck.dc.as_ref().unwrap();
            let mut circuit = deck.circuit()?;
            let mut history = DcHistory::default();
            let mut count = 0;
            for value in sweep.values()? {
                history.step(value, damping, |guess, _| {
                    let x = circuit.operating_point(
                        guess,
                        Some((&sweep.source, value)),
                        &Backend::Auto,
                    )?;
                    count += circuit.dc_stats().iterations;
                    Ok(Some(x))
                })?;
            }
            Ok(count)
        };
        let baseline = iterations(0.)?;
        let predicted = iterations(1.)?;
        assert!(predicted < baseline, "{predicted} vs {baseline}");
        Ok(())
    }

    #[test]
    fn phase_counters_cover_every_dc_bias_without_changing_rows() -> Result<()> {
        let cards = sweep_cards("V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.dc V1 LIST 0 1 1 2");
        let flags = Flags::from([("--probe".into(), "v(out)".into())]);
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let run = |counters| -> Result<Table> {
            let deck = plan.point(0, &Default::default())?;
            let mut table = Table {
                counters,
                ..Table::default()
            };
            dc(deck, &flags, &mut table, 1)?;
            Ok(table)
        };
        let plain = run(None)?;
        let counted = run(Some(PhaseCounters::default()))?;
        assert!(plain.counters.is_none());
        assert_eq!(plain.rows, counted.rows);
        assert_eq!(counted.rows.lines().count(), 4);
        assert_eq!(
            counted.counters.unwrap(),
            PhaseCounters {
                newton_iterations: 4,
                ..PhaseCounters::default()
            }
        );
        Ok(())
    }

    #[test]
    fn nonlinear_dc_sweep_agrees_bit_for_bit_across_worker_counts() -> Result<()> {
        let cards = diode_sweep();
        let flags = Flags::from([("--probe".into(), "v(out)".into())]);
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let run = |workers| -> Result<_> {
            let deck = plan.point(0, &Default::default())?;
            let mut table = Table::default();
            dc(deck, &flags, &mut table, workers)?;
            Ok(table.rows)
        };
        let rows = run(1)?;
        assert_eq!(rows, run(20)?);
        assert_eq!(rows.lines().count(), 41);
        for (i, row) in rows.lines().enumerate() {
            let (vin, out) = row.split_once(',').unwrap();
            let v = out.parse::<f64>()?;
            let vin = vin.parse::<f64>()?;
            assert_eq!(vin, i as f64 * 0.025);
            let residual = (vin - v) / 1000. - 1e-14 * ((v / 0.026).exp() - 1.);
            assert!(residual.abs() < 1e-9, "{row} residual {residual}");
        }
        Ok(())
    }
}
