//! Harmonic balance on the fully assembled deck.
pub(crate) mod autonomous;
mod conversion;
mod noise;
mod oscillator;
mod phase_noise;
mod sensitivity;
pub(super) use sensitivity::harmonics;
mod sp;
pub(super) mod summary;
use super::{Flags, LoadedDeck, RawOutput, Result, Table};
use crate::wave::raw::{self, Encoding::Binary, Sample};
use crate::{expr::scalar, four::Spectrum, probe_core::Signal};
pub(crate) use autonomous::period_estimate;
use conversion::Orbit;
use std::io::Write as _;
use std::path::Path;
use zams_solve::{Circuit, Complex64, HarmonicBalance, HbKrylov, Node, XfSource, GROUND};

pub(super) const FLAGS: &[&str] = &[
    "-o",
    "--hb-precond",
    "--sp",
    "--offsets",
    "--sidebands",
    "--touchstone",
    "--touchstone-format",
    "--autonomous",
    "--band",
    "--ppv-out",
    "--allan",
    "--sens",
    "--sens-harmonics",
    "--jitter-band",
    "--cross-check",
    "--initial-amplitude",
    "--probe",
    "--fund",
    "--fund-band",
    "--resonator",
    "--tones",
    "--fund2",
    "--harmonics",
    "--pac",
    "--pxf",
    "--pnoise",
    "--flicker",
    "--top-k",
    "--group-by",
    "--spectrum",
    "--report",
    "--frequency",
    "--noise-truncation-tol",
    "--source",
    "--sideband",
    "--start",
    "--stop",
    "--points",
    "--scale",
];

pub(super) const HELP: &str = "Solve harmonic balance for --probe V(p[,n]) or I(branch), or use --sp with RF ports.
  --hb-precond standard|coupled-gcrodr  Select the Newton linear solver for driven single-tone HB.
                  Standard is the default. Coupled GCRO-DR uses two neighboring bands
                  on each side, restart 32 and one recycled vector. With this flag,
                  --json reports hb_krylov work per deck point except for standard --sp,
                  which keeps the default output. Linear circuits use direct solves.
  --raw-out FILE, -o FILE.raw  Write normalized Fourier coefficients or autonomous phase noise
                  in SPICE3 format for one deck point.
  --sp            Compute the driven single-tone power-wave conversion matrix.
  --offsets DF,...  Offset frequencies in Hz, 0 < DF < FUND/2 (default FUND/4).
  --sidebands M,...  Ordered distinct indices in -K..K (default +1,-1).
                  At signed frequency M*FUND + DF, negative bands use conjugated
                  waves at the physical (absolute) frequency. Band 0 is the complex IF.
                  Each row gives one complex outgoing/incident coefficient.
  --touchstone FILE.sNp  Export N = bands times analyzed ports, with offset in Hz
                  on the frequency axis. Requires common Z0 and increasing offsets.
                  --touchstone-format RI|MA|DB selects the representation (default RI).
  --autonomous    Find a free-running oscillator with a DC supply and a voltage probe.
                  --fund estimates the frequency (search band 0.9 to 1.1 times FUND).
                  --band LO,HI overrides the resonance search range in Hz.
                  The probe fundamental has positive cosine phase at time zero.
  --ppv-out FILE  Write the timing PPV on a uniform phase grid (CSV). KCL rows use
                  s/C and rad/C. KVL rows use 1/V and rad/(V s).
  --autonomous --pxf FM[,FM...]  Carrier AM and PM per unit source at positive
                  modulation offsets below f0/2. Use --source NAME to select a drive.
                  .hb auto FUND K [V(p[,n])] or Spectre hb fund=F harms=K oscprobe=p
                  selects autonomous HB. CLI probe and grid options override card values.
  --fund-band LO,HI  Search this autonomous frequency interval in Hz. Without --fund,
                  use the geometric mean. An explicit --fund must lie in the band.
  --resonator Lm,Rm,Cm  Open a series motional arm across the autonomous probe.
                  Supply deck element names. Report detuning, current, startup,
                  pulling and the largest full-circuit transverse Floquet magnitude.
                  All readouts scan from the thermal seed to 64 times the first
                  crossing current. The scan can miss crossings beyond this
                  range or too close together for the adaptive grid to resolve.
                  Startup times measure 10% and 90% of peak arm current from the
                  thermal seed. Slow bias poles select coupled BDF2 automatically.
                  --spectrum returns the probe harmonics. --pnoise also checks
                  full-circuit transverse stability before computing phase noise.
  --autonomous --pnoise [DF[,DF...]]  SSB phase noise at offsets in Hz, with one-period
                  RMS jitter in seconds. Alternatively use --frequency or an offset sweep.
                  White diffusion is the default. With --flicker, report linearized phase
                  and flicker PSD (rad^2/Hz) at positive offsets.
  --top-k K       Rank autonomous phase PSD by source and signed sideband (default 0).
  --allan TAU,... Report fractional-frequency Allan deviation at averaging times
                  in seconds of at least ten periods. Includes folded noise.
  --jitter-band LO,HI  Integrate twice the linear SSB spectrum over this offset band in Hz,
                  divide the RMS phase by 2*pi*f0, and report seconds. Defaults to the
                  offset span. A lower limit below the oscillator linewidth emits a warning.
                  A single offset without a band leaves integrated jitter empty.
                  Flicker jitter requires an explicit band with LO > 0 and at most
                  0.1 rad^2 of integrated flicker phase variance.
  --sens SOURCE[,SOURCE...]  Report signed df0/dp for named DC sources (Hz/V or Hz/A).
                  Use alone with --autonomous or alongside its --pnoise readout.
  --sens V(n)|V(p,n)|I(vsrc)  For driven single-tone HB, differentiate the normalized
                  complex Fourier coefficient Y_h with respect to each named parameter.
                  A positive-h peak phasor is 2*Y_h. Derivatives are per parameter unit.
  --sens-harmonics H,...  Select retained harmonics in list order (default 1, DC is 0).
                  Level (dB) and phase (degrees) derivatives are empty (null in JSON)
                  when |Y_h| <= 64 * f64::EPSILON * max(|Y|) for this probe across
                  all harmonics including DC. For HDn in dBc subtract the fundamental's
                  dB derivative.
  --initial-amplitude V  Starting peak probe voltage for the HB amplitude search (default 20 mV).
  --cross-check   Verify autonomous HB frequency and harmonics by TR-BDF2 shooting
                  with Richardson and mesh limits min(0.001, 0.1/Q_eff), 1% in amplitude and 0.5 dB
                  for resolved higher harmonics. Report the phase multiplier and transverse radius.
  --fund HZ       Override the fundamental frequency in the HB card.
  --tones F1,F2   Two-tone spectrum on the |k1|+|k2| <= K lattice (default K=5).
                  --fund F1 --fund2 F2 is equivalent. An HB card may supply F1 and K (capped at 7 for two tones).
                  Report signed frequency and cosine-referenced peak phasors.
  --harmonics K   Highest single-tone harmonic, 1 through 31 (default 9 without a card).
  --harmonics K1,K2  Two-tone box with |k1| <= K1 and |k2| <= K2.
SPICE .hb FUND K and Spectre hb fund=F harms=K select the analysis grid.
For forced HB, drive the circuit with a SIN source at FUND. DC is signed, amplitudes are peak,
phases are cosine-referenced to source time zero, and THD is in percent.
  --pac HZ        Tabulate complex conversion at HZ + h*FUND for h=-K..K.
                  Also accepts --pac --frequency HZ or --pac --start HZ
                  [--stop HZ --points N --scale lin|log]. A Spectre hbac card
                  selects PAC and supplies its input frequency grid. With bare
                  --pac, an AC card can also supply the frequency grid.
  --pxf [HZ]      Unit-source gains from HZ + h*FUND to output HZ (Spectre hbxf).
  --pnoise [HZ]   Time-averaged single-sided output PSD (Spectre hbnoise).
                  --group-by instance|subckt|net groups forced white PNoise.
                  --source NAME refers noise to a unit input at --sideband H (default 0).
                  --top-k K ranks device and input sideband pairs, with omitted PSD.
                  An unreferenced --sideband filters the ranking, including FFT bins
                  beyond -K..K. Source and noise figure references require -K..K. Thermal
                  densities use the deck temperature. half_band_psd retains |h| <= floor(K/2)
                  before maxsideband filtering.
  --flicker       Include cyclostationary 1/f device noise in PNoise totals (no ranking
                  or sideband limits). Avoid singular DC translations. Also accepted as
                  flicker=yes on Spectre hbnoise or .hbnoise V(out) DEC count start stop.
  --noise-truncation-tol X  Maximum relative difference between the full and half-band PSD
                  folds (default 0.01). Increase --harmonics to resolve the noise.
  --spectrum      Report the HB spectrum and THD even when the deck contains hbac.
  --report full|summary  For a single-tone spectrum, summary gives one row per probe
                  with signed DC, fundamental peak and phase, THD (%) and HD2/HD3 (dBc).
                  Zero or unretained harmonics give empty dBc fields (null in JSON).
                  The default full report lists every retained harmonic.
  --source NAME   Apply a unit probe to this independent voltage or current source.
                  Without it, use Spectre pacmag/pacphase if present, else the AC phasors.
  --tones F1,F2 --pnoise HZ  Certified total output noise on a stable common period.
  --tones F1,F2 --pac FC | --pxf FC  Convert between FC and FC+k1*F1+k2*F2.
                  Spectre qpac and qpxf cards supply the center frequency grid.
                  Use --sideband K1,K2 to select a signed lattice point.
  --sideband H    Report a single signed sideband. Spectre maxsideband limits |h|.
The complex response uses the applied phasor. gain_db is 20 log10 of the
output/input magnitude ratio for a single source. Multiple active sources
leave gain_db empty (null in JSON).
PXF, input references and sideband rankings require non-overlapping positive
and negative probe grids. Total PNoise also supports DC and half harmonics.";

pub(super) fn fundamental(deck: &LoadedDeck, flags: &Flags) -> Result<f64> {
    if flags.contains_key("--fund") && flags.contains_key("--f1") {
        return Err("supply only one of --fund and --f1".into());
    }
    let fund = flags
        .get_key_value("--fund")
        .or_else(|| flags.get_key_value("--f1"))
        .map(|(key, value)| {
            scalar(value).map_err(|e| format!("{key} requires a finite number: {e}"))
        })
        .transpose()?
        .or(deck.rf.hb.map(|(fund, _)| fund))
        .ok_or("HB requires --fund or an HB analysis card")?;
    if !fund.is_finite() || fund <= 0. {
        return Err("HB requires a positive --fund".into());
    }
    Ok(fund)
}

fn harmonic_count(value: &str) -> Result<usize> {
    crate::integer(value)
        .map_err(|e| format!("--harmonics requires a whole number, got {value:?}: {e}").into())
}

pub(super) fn prepare(deck: &LoadedDeck, flags: &Flags) -> Result<(f64, usize)> {
    let fund = fundamental(deck, flags)?;
    let k = flags
        .get("--harmonics")
        .map(|s| harmonic_count(s))
        .transpose()?
        .unwrap_or_else(|| {
            deck.rf
                .hb
                .map_or(crate::four::DEFAULT_HARMONICS, |(_, k)| k)
        });
    if !(1..=31).contains(&k) {
        return Err("HB requires a positive --fund and 1 through 31 harmonics".into());
    }
    let stop = fund * k as f64;
    if !stop.is_finite() {
        return Err("harmonic frequency grid overflow".into());
    }
    Ok((fund, k))
}

pub(super) fn qp_lattice(deck: &LoadedDeck, flags: &Flags) -> Result<zams_solve::QpLattice> {
    use zams_solve::QpLattice;
    let Some(harmonics) = flags.get("--harmonics") else {
        if let Some(((_, k1_max), k2_max)) = deck.rf.hb.zip(deck.rf.harmonics2) {
            return Ok(QpLattice::Box { k1_max, k2_max });
        }
        // A single-tone card may exceed the 1024-sample two-tone torus.
        return Ok(QpLattice::Diamond {
            order: deck.rf.hb.map_or(
                5,
                |(_, k)| if deck.rf.fund2.is_some() { k } else { k.min(7) },
            ),
        });
    };
    if let Some((a, b)) = harmonics.split_once(',') {
        Ok(QpLattice::Box {
            k1_max: harmonic_count(a.trim())?,
            k2_max: harmonic_count(b.trim())?,
        })
    } else {
        Ok(QpLattice::Diamond {
            order: harmonic_count(harmonics)?,
        })
    }
}

// Verification grids and two-tone sample budgets are sized by the solver.
// Keep their input diagnostics distinct from failures of the actual solve.
fn driven_error(error: zams_api::AmsError) -> Box<dyn std::error::Error> {
    use zams_solve::HbInputDiagnostic as Reason;
    match Reason::from_error(&error) {
        Some(
            Reason::InvalidFrequency
            | Reason::InvalidHarmonics
            | Reason::InvalidOversampling
            | Reason::SampleLimit
            | Reason::ToneCount,
        ) => crate::outcome::input(error),
        _ => crate::outcome::execution(error),
    }
}

pub(super) fn differential(block: &[Complex64], p: Node, n: Node) -> Complex64 {
    let at = |node: Node| {
        if node == GROUND {
            Complex64::default()
        } else {
            block[node.0]
        }
    };
    at(p) - at(n)
}

pub(super) fn hd_dbc(amplitude: f64, carrier: f64) -> Option<f64> {
    (amplitude > 0. && carrier > 0.).then(|| 20. * (amplitude.log10() - carrier.log10()))
}

pub(super) fn preconditioner(flags: &Flags) -> Result<Option<HbKrylov>> {
    match flags.get("--hb-precond").map(String::as_str) {
        None => Ok(None),
        Some("standard") => Ok(Some(HbKrylov::Standard)),
        Some("coupled-gcrodr") => Ok(Some(HbKrylov::GcroDr {
            bandwidth: 2,
            restart: 32,
            recycle: 1,
        })),
        Some(_) => Err(crate::Exit::Usage.error("--hb-precond expects standard or coupled-gcrodr")),
    }
}

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let mut modes = ["--spectrum", "--pac", "--pxf", "--pnoise", "--sp"]
        .into_iter()
        .filter(|m| flags.contains_key(*m));
    let mode = modes.next();
    if modes.next().is_some() {
        return Err("choose either --spectrum or --pac, --pxf, --pnoise, --sp exclusively".into());
    }
    let mode = if flags.contains_key("--sens") {
        match mode {
            None => Some("--sens"),
            Some("--pnoise") => mode,
            _ => return Err("--sens can be used alone or with autonomous --pnoise".into()),
        }
    } else {
        mode
    };
    if flags
        .get("--tones")
        .is_some_and(|s| s.split(',').count() != 2)
    {
        return Err("--tones requires exactly two tones F1,F2 [hb_input reason=ToneCount]".into());
    }
    let qp =
        flags.contains_key("--tones") || flags.contains_key("--fund2") || deck.rf.fund2.is_some();
    let summary = summary::requested(flags)?;
    if summary && (qp || mode.is_some_and(|m| m != "--spectrum")) {
        return Err("--report summary requires a single-tone HB spectrum".into());
    }
    let mode = mode.or(summary.then_some("--spectrum"));
    let readouts = &deck.rf.hb_readouts;
    let pac_card = readouts.get("qpac");
    let xf_card = readouts.get(if qp { "qpxf" } else { "hbxf" });
    let noise_card = readouts.get("hbnoise");
    let cards = [
        ("--pac", deck.rf.hbac.is_some() || pac_card.is_some()),
        (
            "--pxf",
            readouts.contains_key("hbxf") || readouts.contains_key("qpxf"),
        ),
        ("--pnoise", noise_card.is_some()),
    ];
    let mut cards = cards.into_iter().filter(|v| v.1);
    let mode = if let Some(m) = mode {
        m
    } else {
        let first = cards.next();
        if cards.next().is_some() {
            return Err("multiple HB readouts: select --pac, --pxf or --pnoise".into());
        }
        first.map_or("--spectrum", |v| v.0)
    };
    let card = match mode {
        "--pac" if qp => pac_card,
        "--pxf" => xf_card,
        "--pnoise" => noise_card,
        _ => None,
    };
    if !qp
        && ((mode == "--pac" && pac_card.is_some() && deck.rf.hbac.is_none())
            || (mode == "--pxf" && readouts.contains_key("qpxf") && xf_card.is_none()))
    {
        return Err("QP conversion requires --tones F1,F2 or a two-tone HB card".into());
    }
    if qp && card.is_none() && !flags.contains_key(mode) && matches!(mode, "--pac" | "--pxf") {
        return Err("use a qpac or qpxf readout with two-tone HB".into());
    }
    let auto = flags.contains_key("--autonomous") || deck.rf.hb_autonomous;
    let method = preconditioner(flags)?;
    if method.is_some() && (auto || qp) {
        return Err(crate::Exit::Usage.error("--hb-precond requires driven single-tone HB"));
    }
    // Standard only needs instrumentation for an uncached JSON readout.
    // Keep the original scattering solve and batch orbit reuse intact.
    table.hb_krylov = method.filter(|solver| match solver {
        HbKrylov::Standard => mode != "--sp" && table.json && table.orbit_cache.is_none(),
        HbKrylov::GcroDr { .. } => true,
    });
    table.stable_orbit = !auto;
    if !auto && (flags.contains_key("--fund-band") || flags.contains_key("--resonator")) {
        return Err("--fund-band and --resonator require autonomous HB".into());
    }
    if flags.contains_key("--group-by") && (auto || qp || mode != "--pnoise") {
        return Err(crate::outcome::input("--group-by requires forced single-tone HB white PNoise; QP and autonomous HB unsupported"));
    }
    let output = super::raw_output(deck, flags)?;
    if output.is_some() && !(mode == "--spectrum" || (auto && mode == "--pnoise")) {
        return Err("--raw-out requires an HB spectrum or autonomous phase noise".into());
    }
    if flags.contains_key("--flicker") && mode != "--pnoise" {
        return Err("--flicker requires HB PNoise".into());
    }
    if !auto && (flags.contains_key("--ppv-out") || flags.contains_key("--band")) {
        return Err("--ppv-out and --band require autonomous HB".into());
    }
    if flags.contains_key("--allan") && !(auto && mode == "--pnoise") {
        return Err("--allan requires autonomous HB PNoise".into());
    }
    if mode == "--sp" {
        if auto || qp {
            return Err("--sp requires driven single-tone HB".into());
        }
        return sp::run(deck, flags, table, workers);
    }
    if let Some(key) = [
        "--offsets",
        "--sidebands",
        "--touchstone",
        "--touchstone-format",
    ]
    .iter()
    .find(|key| flags.contains_key(**key))
    {
        return Err(format!("{key} requires --sp for HB").into());
    }
    if flags.contains_key("--jitter-band") && !(auto && mode == "--pnoise") {
        return Err("--jitter-band requires autonomous HB PNoise".into());
    }
    if flags.contains_key("--sens-harmonics") && (auto || mode != "--sens" || qp) {
        return Err("--sens-harmonics requires driven single-tone HB --sens".into());
    }
    if flags.contains_key("--sens") && !auto {
        if qp || mode != "--sens" {
            return Err("driven --sens requires single-tone HB and its own readout".into());
        }
        if flags.contains_key("--probe") {
            return Err("specify the driven output with --sens alone".into());
        }
    }
    if auto && qp {
        return Err("two-tone HB is incompatible with autonomous single-tone HB [hb_input reason=ToneCount]".into());
    }
    if auto {
        if mode == "--pxf" {
            return autonomous::pxf(deck, flags, table, workers);
        }
        if matches!(mode, "--pnoise" | "--sens") {
            if mode == "--pnoise" && flags.contains_key("--ppv-out") {
                check_phase_grid_before_ppv(deck, flags)?;
            }
            let samples = phase_noise::run(deck, flags, table, workers, mode == "--pnoise")?;
            if let Some(output) = output {
                write_phase_noise(output, samples)?;
            }
            return Ok(());
        }
        if mode != "--spectrum"
            || super::lti::sweep_override(flags)
            || [
                "--top-k",
                "--frequency",
                "--source",
                "--sideband",
                "--noise-truncation-tol",
            ]
            .iter()
            .any(|key| flags.contains_key(*key))
        {
            return Err("these options are incompatible with autonomous single-tone HB".into());
        }
        if flags.contains_key("--resonator")
            && !flags.contains_key("--spectrum")
            && !summary
            && output.is_none()
        {
            return autonomous::report(deck, flags, workers, table);
        }
        let (label, hb, (p, n)) = autonomous::solve(
            deck,
            &deck.circuit()?,
            flags,
            workers,
            &mut table.diagnostics,
        )?;
        return spectrum(label, &hb, p, n, summary, table, output);
    }
    if flags.contains_key("--cross-check") || flags.contains_key("--initial-amplitude") {
        return Err("--cross-check and --initial-amplitude require autonomous HB".into());
    }
    let label = flags
        .get(if mode == "--sens" {
            "--sens"
        } else {
            "--probe"
        })
        .or_else(|| card.and_then(|c| c.probe.as_ref()))
        .ok_or("missing --probe")?
        .to_ascii_lowercase();
    if qp && mode == "--pnoise" {
        return noise::qp(deck, flags, table, workers, &label);
    }
    if mode == "--pnoise" {
        return noise::run(deck, flags, table, workers, &label, false);
    }
    if flags.contains_key("--noise-truncation-tol") {
        return Err("--noise-truncation-tol requires HB PNoise".into());
    }
    if flags.contains_key("--top-k") {
        return Err("--top-k requires HB PNoise".into());
    }
    if matches!(mode, "--spectrum" | "--sens")
        && (super::lti::sweep_override(flags)
            || ["--frequency", "--source", "--sideband"]
                .iter()
                .any(|key| flags.contains_key(*key)))
    {
        return Err(
            "HB probe frequency, source and sideband options require PAC or PXF output".into(),
        );
    }
    let circuit = deck.circuit()?;
    let (p, n) = parse_signal(deck, &label)?.nodes(&circuit)?;
    circuit.set_osdi_workers(workers);
    let orbit = if qp {
        let (first, second) = tones(deck, flags)?;
        let quasiperiodic = circuit
            .harmonic_balance_qp(first, second, qp_lattice(deck, flags)?)
            .map_err(driven_error)?;
        deck.resistances(&circuit)?.check_qp(&quasiperiodic)?;
        if mode == "--spectrum" {
            return qp_spectrum(&quasiperiodic, p, n, &label, table, output);
        }
        Orbit::Two(quasiperiodic)
    } else {
        let (fund, k) = prepare(deck, flags)?;
        let harmonics = (mode == "--sens")
            .then(|| {
                let key = "--sens-harmonics";
                harmonics(key, flags.get(key).map_or("1", String::as_str), k)
            })
            .transpose()?;
        let periodic = table.orbit(&circuit, fund, k).map_err(|e| {
            if harmonics.is_some() && e.to_string().contains("harmonic truncation") {
                crate::outcome::execution(format!("{e}, {}", sensitivity::order_hint(k + 1)))
            } else {
                driven_error(e)
            }
        })?;
        deck.resistances(&circuit)?.check_hb(&periodic)?;
        if mode == "--spectrum" {
            // DrivenSystem::checked_orbit has certified this orbit before publication.
            crate::outcome::field("stability", crate::quoted("STABLE"));
            crate::outcome::check(crate::outcome::Check::new(
                "driven HB",
                "stability",
                crate::Exit::Ok,
            ));
        }
        if let Some(harmonics) = harmonics {
            // Use normalized coefficients even for positive harmonics, as in Y_h.
            let reference = periodic
                .harmonics
                .iter()
                .map(|block| differential(block, p, n).abs())
                .fold(0., f64::max);
            let result = circuit.hb_sensitivities(&periodic, &harmonics, (p, n))?;
            let floor = 64. * f64::EPSILON * reference;
            return sensitivity::report(deck, &label, &harmonics, result, floor, table);
        }
        if mode == "--spectrum" {
            return spectrum(label, &periodic, p, n, summary, table, output);
        }
        Orbit::One(periodic)
    };
    if mode == "--pxf" {
        pxf_table(deck, flags, &circuit, orbit, (p, n), &label, table)
    } else {
        pac_table(deck, flags, &circuit, orbit, (p, n), table)
    }
}

// The solver emits one sample per offset before expanding the report
// by sensitivity source, averaging time and contributor.
fn write_phase_noise(output: RawOutput<'_>, samples: Vec<[f64; 3]>) -> Result<()> {
    let samples: Vec<_> = samples
        .into_iter()
        .map(|row| row.map(Sample::Real))
        .collect();
    let rows: Vec<_> = samples.iter().map(|row| row.as_slice()).collect();
    let plot = raw::pnoise_plot("Zams periodic phase noise", output.encoding, &rows);
    raw::write_raw_plots_atomic(output.path, &[plot]).map_err(crate::outcome::output)
}

pub(crate) fn pss(deck: &LoadedDeck, mut flags: Flags) -> Result<()> {
    if [
        "--vswr",
        "--load-port",
        "--points",
        "--inject",
        "--inject-amps",
        "--inject-hz",
    ]
    .iter()
    .any(|k| flags.contains_key(*k))
    {
        period_estimate(&mut flags)?;
        return oscillator::run(deck, &flags);
    }
    let Some(path) = super::raw_output(deck, &flags)?.map(|file| file.path.to_owned()) else {
        return autonomous::pss(deck, flags);
    };
    period_estimate(&mut flags)?;
    let (label, hb, (p, n)) = autonomous::solve(
        deck,
        &deck.circuit()?,
        &flags,
        crate::analysis::threads(&flags)?,
        &mut std::io::stderr().lock(),
    )?;
    let waveform = write_orbit(&path, &label, &hb, p, n)?;
    let swing = crate::probe_core::peak_to_peak(waveform.iter().map(|&(_, x)| x));
    let _ = writeln!(
        std::io::stderr(),
        "period_s={:.15e} f0_hz={:.15e} swing_pp={swing:.15e} amplitude={:.15e}",
        hb.frequency_hz.recip(),
        hb.frequency_hz,
        swing / 2.
    );
    crate::periodic::write_pss(&flags, label, waveform.into_iter())
}

fn write_orbit(
    path: &Path,
    label: &str,
    hb: &HarmonicBalance,
    p: Node,
    n: Node,
) -> Result<Vec<(f64, f64)>> {
    let bins: Vec<_> = hb
        .harmonics
        .iter()
        .map(|block| differential(block, p, n))
        .collect();
    let period = hb.frequency_hz.recip();
    let count = (16 * hb.fft_size).max(256);
    let mut waveform = Vec::with_capacity(count + 1);
    for i in 0..count {
        let phase = i as f64 / count as f64;
        let value = bins
            .iter()
            .enumerate()
            .skip(1)
            .fold(bins[0].re, |sum, (h, z)| {
                let (sin, cos) = (std::f64::consts::TAU * h as f64 * phase).sin_cos();
                sum + 2. * (cos * z.re - sin * z.im)
            });
        waveform.push((period * phase, value));
    }
    waveform.push((period, waveform[0].1));
    let samples: Vec<_> = waveform
        .iter()
        .map(|&(t, x)| [Sample::Real(t), Sample::Real(x)])
        .collect();
    let rows: Vec<_> = samples.iter().map(|row| row.as_slice()).collect();
    let label = label.replace(' ', "");
    let signals = [label.as_str()];
    let plot = raw::pss_plot("Zams periodic steady state", Binary, &signals, &rows);
    raw::write_raw_plots_atomic(path, &[plot]).map_err(crate::outcome::output)?;
    Ok(waveform)
}

fn write_spectrum(
    output: RawOutput<'_>,
    label: &str,
    bins: impl Iterator<Item = (f64, Complex64)>,
) -> Result<()> {
    // Use the original normalized coefficients, before positive-frequency
    // bins are doubled for the peak-amplitude table.
    let samples: Vec<_> = bins
        .map(|(hz, z)| [Sample::Real(hz), Sample::Complex(z.re, z.im)])
        .collect();
    let rows: Vec<_> = samples.iter().map(|row| row.as_slice()).collect();
    let label = label.replace(' ', "");
    let probes = [label.as_str()];
    let plot = raw::hb_plot("Zams harmonic balance", output.encoding, &probes, &rows);
    raw::write_raw_plots_atomic(output.path, &[plot]).map_err(crate::outcome::output)
}

fn spectrum(
    label: String,
    hb: &HarmonicBalance,
    p: Node,
    n: Node,
    summary: bool,
    table: &mut Table,
    output: Option<RawOutput<'_>>,
) -> Result<()> {
    // The autonomous solution can differ from the requested frequency.
    // Check the actual grid before indexing H1 or publishing RAW coefficients.
    if hb.harmonics.len() < 2
        || hb.frequency_hz <= 0.
        || !(hb.frequency_hz * (hb.harmonics.len() - 1) as f64).is_finite()
    {
        return Err("invalid HB spectrum frequency grid".into());
    }
    let bins: Vec<_> = hb
        .harmonics
        .iter()
        .enumerate()
        .map(|(h, block)| differential(block, p, n) * if h == 0 { 1. } else { 2. })
        .collect();
    let ac_peak = bins[1..].iter().map(|z| z.abs()).fold(0., f64::max);
    // A repeating PWL can occupy only multiples of the requested grid.
    // Preserve its nonzero bins even when THD relative to bin one is undefined.
    let spectrum = Spectrum::projected(label, hb.frequency_hz, bins, ac_peak)?;
    if summary {
        spectrum.require_thd()?;
    }
    if let Some(output) = output {
        write_spectrum(
            output,
            &spectrum.label,
            hb.harmonics
                .iter()
                .enumerate()
                .map(|(h, block)| (h as f64 * hb.frequency_hz, differential(block, p, n))),
        )?;
    }
    if summary {
        summary::distortion(table, &spectrum)
    } else {
        super::spectrum_table(spectrum, table)
    }
}

fn tones(deck: &LoadedDeck, flags: &Flags) -> Result<(f64, f64)> {
    if let Some(pair) = flags.get("--tones") {
        if flags.contains_key("--fund") || flags.contains_key("--fund2") {
            return Err("use --tones F1,F2 or --fund F1 --fund2 F2".into());
        }
        let (a, b) = pair.split_once(',').ok_or("--tones requires F1,F2")?;
        Ok((
            crate::number("--tones", a.trim())?,
            crate::number("--tones", b.trim())?,
        ))
    } else {
        let f2 = flags
            .get("--fund2")
            .map(|s| crate::number("--fund2", s))
            .transpose()?
            .or(deck.rf.fund2)
            .ok_or("missing second HB fundamental")?;
        Ok((fundamental(deck, flags)?, f2))
    }
}

fn qp_spectrum(
    orbit: &zams_solve::QpHarmonicBalance,
    p: Node,
    n: Node,
    label: &str,
    table: &mut Table,
    output: Option<RawOutput<'_>>,
) -> Result<()> {
    let [first, second] = orbit.frequencies_hz;
    table.columns(
        [
            "probe",
            "k1",
            "k2",
            "frequency_hz",
            "real",
            "imag",
            "amplitude",
            "phase_deg",
        ]
        .map(String::from),
    )?;
    let probe = quoted(label, table.json);
    let bins = orbit
        .indices
        .iter()
        .zip(&orbit.harmonics)
        .map(|(&(a, b), block)| {
            let hz = f64::from(a).mul_add(first, f64::from(b) * second);
            (a, b, hz, differential(block, p, n))
        });
    for (a, b, hz, coefficient) in bins.clone() {
        let dc = (a, b) == (0, 0);
        let z = coefficient * if dc { 1. } else { 2. };
        let amp = if dc { z.re } else { z.abs() };
        if !hz.is_finite() || !z.is_finite() || !amp.is_finite() {
            return Err("non-finite QP HB spectrum".into());
        }
        let phase = if dc {
            0.
        } else {
            z.im.atan2(z.re).to_degrees()
        };
        table.row(&format!(
            "{probe},{a},{b},{hz},{},{},{amp},{phase}",
            z.re, z.im
        ));
    }
    if let Some(output) = output {
        write_spectrum(output, label, bins.map(|(_, _, hz, z)| (hz, z)))?;
    }
    Ok(())
}

#[test]
fn explicit_pac_magnitude_scales_with_current_multiplier() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("pac.scs");
    let flags = Flags::from([
        ("--fund".into(), "1k".into()),
        ("--harmonics".into(), "1".into()),
        ("--pac".into(), "10".into()),
        ("--sideband".into(), "0".into()),
        ("--probe".into(), "v(out)".into()),
    ]);
    for source in [
        "drive (0 out) isource dc=0 mag=1m pacmag=1m m=3",
        "subckt cell (p)
drive (0 p) isource dc=0 mag=7m pacmag=0.5m m=2
ends cell
dut (out) cell m=3",
    ] {
        std::fs::write(
            &path,
            format!(
                "simulator lang=spectre
carrier (pump 0) vsource type=sine ampl=1 freq=1k
{source}
load (out 0) resistor r=1k"
            ),
        )?;
        let deck = crate::deck::load_deck(&path, &flags)?;
        let mut table = Table::default();
        run(&deck, &flags, &mut table, 1)?;
        let index = table.columns.iter().position(|k| k == "magnitude").unwrap();
        let magnitude: f64 = table.rows.trim().split(',').nth(index).unwrap().parse()?;
        assert!((magnitude - 3.).abs() < 1e-12, "{source}: {}", table.rows);
    }
    Ok(())
}

fn pac_table(
    deck: &LoadedDeck,
    flags: &Flags,
    circuit: &Circuit,
    orbit: Orbit,
    (p, n): (Node, Node),
    table: &mut Table,
) -> Result<()> {
    let analysis = if orbit.two_tone() { "qpac" } else { "hbac" };
    let frequencies = frequencies(deck, flags, "--pac", analysis)?;
    let card = deck.rf.hb_readouts.get(analysis);
    let drive = crate::periodic::drive(
        "HB PAC",
        deck,
        circuit,
        orbit.dimension(),
        flags
            .get("--source")
            .or_else(|| card.and_then(|c| c.source.as_ref()))
            .map(String::as_str),
    )?;
    // A scaled complex drive can have finite components but overflow hypot.
    if drive.active_sources == 1 && !drive.reference_magnitude.is_finite() {
        return Err("non-finite HB PAC reference magnitude".into());
    }
    let bands = orbit.bands(
        flags,
        card,
        if orbit.two_tone() {
            None
        } else {
            deck.rf.max_sideband
        },
    )?;
    orbit.columns(
        table,
        "input_hz",
        &[
            "output_hz",
            "real",
            "imag",
            "magnitude",
            "gain_db",
            "phase_deg",
        ],
    )?;
    let plan = match &orbit {
        Orbit::One(hb) => Some(circuit.hb_pac_plan(hb)?),
        Orbit::Two(_) => None,
    };
    for hz in frequencies {
        let blocks = match &orbit {
            Orbit::One(_) => plan.as_ref().unwrap().pac(hz, &drive.rhs)?,
            Orbit::Two(hb) => circuit.hb_qpac(hb, hz, &drive.rhs)?,
        };
        for &(index, a, b) in &bands {
            let h = orbit.fields(a, b);
            let output_hz = orbit.frequency(hz, a, b);
            let v = differential(&blocks[index], p, n);
            let magnitude = v.abs();
            if !output_hz.is_finite() || !magnitude.is_finite() {
                return Err("non-finite HB PAC response".into());
            }
            let db = if drive.active_sources == 1 && (magnitude > 0. || !table.json) {
                (20. * (magnitude.log10() - drive.reference_magnitude.log10())).to_string()
            } else if table.json {
                "null".to_owned()
            } else {
                String::new()
            };
            let phase = v.im.atan2(v.re).to_degrees();
            table.row(&format!(
                "{hz},{h},{output_hz},{},{},{magnitude},{db},{phase}",
                v.re, v.im
            ));
        }
    }
    Ok(())
}

pub(super) fn parse_signal(deck: &LoadedDeck, label: &str) -> Result<Signal> {
    let mut signal = Signal::parse(label, "tran", &str::to_owned, &str::to_owned)?;
    signal.bind_names(deck)?;
    Ok(signal)
}

fn frequencies(deck: &LoadedDeck, flags: &Flags, mode: &str, analysis: &str) -> Result<Vec<f64>> {
    let grid = match frequency_argument(flags, mode)? {
        Some(value) if matches!(mode, "--pnoise" | "--pxf") => value
            .split(',')
            .map(|v| crate::number(mode, v.trim()))
            .collect::<Result<Vec<_>>>()?,
        Some(value) => vec![crate::number(mode, value)?],
        None => super::lti::prepare_sweep(deck, analysis, flags)?,
    };
    // Validate the entire list before computing its first noise point. PAC
    // and PXF also accept signed centers, and total PNoise supports DC.
    if mode == "--pnoise" && grid.iter().any(|&hz| !hz.is_finite() || hz < 0.) {
        if flags.contains_key("--autonomous") || deck.rf.hb_autonomous {
            return Err("phase noise offsets must be nonnegative and finite".into());
        }
        return Err("HB PNoise frequency must be nonnegative and finite".into());
    }
    Ok(grid)
}

// The autonomous solve writes the PPV before the noise readout parses its
// grid. Check these inputs up front only when that file could be replaced.
fn check_phase_grid_before_ppv(deck: &LoadedDeck, flags: &Flags) -> Result<()> {
    let offsets = frequencies(deck, flags, "--pnoise", "hbnoise")?;
    let flicker = flags.contains_key("--flicker")
        || deck
            .rf
            .hb_readouts
            .get("hbnoise")
            .is_some_and(|card| card.flicker == Some(true));
    if flicker && offsets.contains(&0.) {
        return Err("expected positive HB phase noise offset".into());
    }
    if let Some(band) = flags.get("--jitter-band") {
        let (lo, hi) = band
            .split_once(',')
            .ok_or("--jitter-band requires LO,HI in Hz")?;
        let lo = crate::number("--jitter-band", lo.trim())?;
        let hi = crate::number("--jitter-band", hi.trim())?;
        if lo < 0. || hi <= lo {
            return Err("--jitter-band requires finite 0 <= LO < HI".into());
        }
        if flicker && lo == 0. {
            return Err("flicker --jitter-band requires LO > 0".into());
        }
    }
    Ok(())
}

fn frequency_argument<'a>(flags: &'a Flags, mode: &str) -> Result<Option<&'a str>> {
    let hz = flags.get(mode).filter(|s| !s.is_empty());
    let frequency = flags.get("--frequency");
    let sweep = super::lti::sweep_override(flags);
    if (hz.is_some() && frequency.is_some()) || ((hz.is_some() || frequency.is_some()) && sweep) {
        return Err("supply only one probe frequency or sweep grid".into());
    }
    Ok(hz.or(frequency).map(String::as_str))
}

pub(crate) fn quoted(value: &str, json: bool) -> String {
    if json {
        crate::quoted(value)
    } else {
        format!("\"{}\"", value.replace('"', "\"\""))
    }
}

fn source_matches(deck: &LoadedDeck, source: &XfSource, selected: &str) -> bool {
    let name = match source {
        XfSource::Voltage(name) | XfSource::Current(name) => name,
        XfSource::RfPort(i) => &deck.rf.ports[*i].name,
    };
    name.eq_ignore_ascii_case(selected)
}

fn source_name<'a>(deck: &'a LoadedDeck, source: &'a XfSource) -> (&'a str, &'static str) {
    use XfSource::*;
    match source {
        Voltage(s) => (deck.display_name(s), "V"),
        Current(s) => (deck.display_name(s), "A"),
        RfPort(i) => (&deck.rf.ports[*i].name, "V"),
    }
}

fn band(value: i32, k: usize) -> Result<usize> {
    if value.unsigned_abs() as usize > k {
        return Err(format!("reference sideband must be in -{k}..={k}").into());
    }
    Ok((value + k as i32) as usize)
}

fn pxf_table(
    deck: &LoadedDeck,
    flags: &Flags,
    circuit: &Circuit,
    orbit: Orbit,
    output: (Node, Node),
    probe: &str,
    table: &mut Table,
) -> Result<()> {
    let analysis = if orbit.two_tone() { "qpxf" } else { "hbxf" };
    let card = deck.rf.hb_readouts.get(analysis);
    let source = flags
        .get("--source")
        .or_else(|| card.and_then(|c| c.source.as_ref()))
        .map(|s| deck.element_name(s))
        .transpose()?;
    let bands = orbit.bands(flags, card, None)?;
    orbit.columns(
        table,
        "output_hz",
        &[
            "input_hz",
            "source",
            "units",
            "real",
            "imag",
            "magnitude",
            "phase_deg",
        ],
    )?;
    let plan = match &orbit {
        Orbit::One(hb) => Some(circuit.hb_pac_plan(hb)?),
        Orbit::Two(_) => None,
    };
    for hz in frequencies(deck, flags, "--pxf", analysis)? {
        let xf = match &orbit {
            Orbit::One(_) => plan.as_ref().unwrap().pxf(hz, output)?,
            Orbit::Two(hb) => circuit.hb_qpxf(hb, hz, output)?,
        };
        let mut labels: Vec<_> = xf
            .sources
            .iter()
            .enumerate()
            // Keep indices into the full gain vector, including noise probes.
            .filter(|(_, s)| {
                !matches!(s, XfSource::Voltage(name) if deck.rf.line_meter_sources.contains(name))
            })
            .filter(|(_, s)| source.is_none_or(|v| source_matches(deck, s, v)))
            .map(|(i, s)| (i, source_name(deck, s)))
            .collect();
        if source.is_some() && labels.is_empty() {
            return Err("unknown HB PXF source".into());
        }
        labels.sort_by_key(|&(_, (name, _))| name);
        for &(index, a, b) in &bands {
            let h = orbit.fields(a, b);
            let pt = &xf.points[index];
            for &(i, (name, input_unit)) in &labels {
                let v = pt.gains[i];
                let out_unit = if probe.starts_with("i(") { "A" } else { "V" };
                let mag = v.abs();
                if !pt.frequency_hz.is_finite() || !mag.is_finite() {
                    return Err("non-finite HB PXF magnitude".into());
                }
                table.row(&format!(
                    "{hz},{h},{},{},\"{out_unit}/{input_unit}\",{},{},{mag},{}",
                    pt.frequency_hz,
                    quoted(name, table.json),
                    v.re,
                    v.im,
                    v.im.atan2(v.re).to_degrees()
                ));
            }
        }
    }
    Ok(())
}

pub(super) fn rf_noise(
    deck: &mut LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    if flags.get("--engine").map(String::as_str) != Some("hb") {
        return Err("RF noise figure requires --engine hb".into());
    }
    if [
        "--ip3",
        "--p1db",
        "--samples",
        "--start-dbm",
        "--stop-dbm",
        "--step-db",
    ]
    .iter()
    .any(|s| flags.contains_key(*s))
    {
        return Err("RF noise figure is a separate extraction from a power sweep".into());
    }
    if deck.rf.analyzed_ports().len() != 2 {
        return Err("RF noise figure requires two analyzed ports".into());
    }
    for (port, key) in deck.rf.ports.iter_mut().zip(["--rs", "--rl"]) {
        if let Some(value) = flags.get(key) {
            port.z0 = scalar(value)?;
        }
    }
    let [p, n] = &deck.rf.ports[1].pins;
    let label = format!("v({p},{n})");
    noise::run(deck, flags, table, workers, &label, true)
}

#[test]
fn standard_preconditioner_reuses_the_batch_orbit() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let input = dir.0.join("sine.sp");
    std::fs::write(
        &input,
        "Sine\nV1 in 0 sin(0 1 1meg)\nR1 in 0 1k\n.hb 1meg 3\n.end\n",
    )?;
    let deck = crate::deck::load_deck(&input, &Flags::new())?;
    let mut flags = Flags::from([("--probe".into(), "v(in)".into())]);
    let mut table = Table::batch(true);
    table.orbit_cache = Some(Default::default());
    flags.insert("--hb-precond".into(), "standard".into());
    run(&deck, &flags, &mut table, 1)?;
    assert_eq!(table.orbit_cache.as_ref().unwrap().solves(), 1);
    flags.remove("--hb-precond");
    run(&deck, &flags, &mut table, 1)?;
    assert_eq!(table.orbit_cache.as_ref().unwrap().solves(), 1);
    Ok(())
}

#[test]
fn raw_pss_orbit_closes_on_the_first_sample() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let input = dir.0.join("lc.sp");
    std::fs::write(
        &input,
        "Parallel LC oscillator
L1 tank 0 50n
C1 tank 0 200p
Rloss tank 0 1meg
Blimit tank 0 I=-2u*v(tank)+1.3333333333333333u*v(tank)*v(tank)*v(tank)
.hb auto 50meg 15 v(tank)
.end",
    )?;
    let flags = Flags::new();
    let deck = crate::deck::load_deck(&input, &flags)?;
    let export = |workers| -> Result<_> {
        let path = dir.0.join(format!("orbit-{workers}.raw"));
        let (label, hb, (p, n)) =
            autonomous::solve(&deck, &deck.circuit()?, &flags, workers, &mut Vec::new())?;
        let wave = write_orbit(&path, &label, &hb, p, n)?;
        assert_eq!(wave[0].0, 0.);
        assert_eq!(wave.last().unwrap(), &(hb.frequency_hz.recip(), wave[0].1));
        assert!(wave[0].1 > 0.9);
        let bytes = std::fs::read(path)?;
        let (header, data) = bytes.split_at(bytes.len() - wave.len() * 16);
        let header = std::str::from_utf8(header)?;
        assert!(header.contains("Plotname: Periodic Steady State Analysis\nFlags: real\n"));
        assert!(header.ends_with("\t0\ttime\ttime\n\t1\tv(tank)\tvoltage\nBinary:\n"));
        for (point, (t, x)) in data.as_chunks::<16>().0.iter().zip(wave) {
            assert_eq!(point[..8], t.to_le_bytes());
            assert_eq!(point[8..], x.to_le_bytes());
        }
        Ok(bytes)
    };
    assert_eq!(export(1)?, export(4)?);
    Ok(())
}
