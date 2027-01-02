pub(crate) mod actimes;
mod checkpoint;
pub(crate) mod control;
pub(crate) mod dwr;
mod fixed_clock;
pub(crate) mod forensics;
pub(crate) mod noise;
#[cfg(test)]
mod sparse_lu_tests;
pub(crate) mod summary;
#[cfg(test)]
mod transient_cliffs;
#[cfg(test)]
mod transient_events;
mod windows;
use crate::deck::{DeckPlan, LoadedDeck, Probe};
use crate::measure::{Peaks, Projection};
use crate::probe_core::{voltage_difference, waveform_labels, PrintGrid, PrintSample};
#[cfg(test)]
use crate::solver_options::apply_preset;
use crate::solver_options::{resolve_preset, transient_flags, Preset, Surface, MODE};
use crate::wave::raw;
use crate::{ngspice_binary, number, output_path, Result, Scratch};

use std::fmt::Write as _;
use std::fs;
use std::io::{self, BufRead, Read, Write};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};
use zams_cli::error_bars::{self, LadderConfig};
use zams_cli::phase_counters::PhaseCounters;
use zams_cli::publish;
use zams_solve::incremental_cache::{
    verify_cold_equivalence, PrefixCacheKey, PrefixCacheStore, PrefixInputs,
};
use zams_solve::{OrderingPolicy, ReducedMode, Simulator, SparseLuMode, TralConfig};
use zams_vams::typed::Capabilities;

const HELP: &str = "Usage: zams sim --netlist FILE.sp [--probe 'v(NODE[,REF])|i(BRANCH)'] [OPTIONS]
Run the deck's .tran and write samples at each print interval and tstop.
.step [param] NAME list VALUES or START STOP INCREMENT and .temp VALUES select
independent runs. Use .step LIN, DEC or OCT to select a grid.
.alter [title] starts another case based on the original circuit (alter=0).
Sweep axes precede time in waveform columns and label each JSON run.
.meas FIND probe accepts AT=time or WHEN probe=value (first crossing by default).
.meas DERIV uses the slope between accepted samples bracketing AT or WHEN.
.four FREQ PROBE ... reports harmonics 0 through 9 and THD over the final period.
A .meas tran or .four deck can run without --probe. Results also appear in --json.
Without --probe, .print, .save and .probe select transient signals in deck order.
With .option savecurrents, named branch currents supplement default or requested voltages.
  --fixed-clock T      Follow a switching envelope for one --probe v(NODE). Use one
                       .tran from zero through a whole number of periods T (up to 1e6).
                       Omit .meas, .four, transient noise and behavioral resistors.
                       Each row gives the start, end and sampled voltage extrema
                       of one resolved cycle, numbered from zero. Skipped cycles have no row.
                       Use --method trbdf2 (default) or be, with steps at most T/32.
                       Envelope tolerances are 1e-5 absolute and 1e-3 relative.
  --max-skip-cycles N  Bound the envelope step (default 512). Use 1 for every cycle.
  --clock-period T     Try parallel .tran windows of positive duration T (e.g. 100n).
                       Use --threads for parallel windows, with one worker per solve.
                       Align clock stops with source breakpoints. Dense output and unsupported
                       history use serial stepping. See --verbose for certification and fallback.
                       Incompatible with --actimes, --stbtimes, --incremental, --restart,
                       --restart, --save-state and --flight-record.
  --actimes T1,T2,...  Frozen-state AC: land the transient on each time (up to 64, strictly
                       increasing, within [0, tstop]) and run the deck's .ac sweep linearized
                       at x(T). Requires .ac and --probe; prints one AC table per time.
                       Unsettled states exit 5 (ACTIMES_UNSETTLED) without an AC result;
                       invalid ranges exit 3 (ACTIMES_INVALID_RANGE).
                       Supports --threads, --uic, --set, --param-seed, --temp, --osdi and --osdi-dir.
  --stbtimes T1,T2,... Run the deck's .stb sweep at settled transient times using the same
                       time limits as --actimes. Use a single zero-volt probe in .stb or
                       override it with --probe NAME. Supports --threads. Unstable loops
                       exit 1. Unsettled states and unresolved stability exit 5.
  --uic                Skip DC initialization, as with .tran ... UIC or Spectre skipdc=yes.
                       Start from .ic and C/L ic= values, with unassigned storage at zero.
  --wave-out FILE      Write a compressed, indexed Zams waveform (.zwf)
  --wave-grid print|accepted   Record print samples (default) or initial bias and accepted endpoints
                       Recordings include the initial state when TSTART is zero.
                       Accepted-grid FIND and extrema use the recorded endpoints.
                       Both grids retain the two limits of delayed AM and SFFM jumps
  --save-state FILE    Save an analog checkpoint (single transient, defaults to tstop)
                       Use --profile to retain the trajectory hash for a profiled restart.
  --forensics-out FILE Write zams.forensics/1 JSON on DC initialization or transient failure.
                       Reports the five largest residuals. Worker count goes to stderr.
  --checkpoint-on-failure FILE
                       Save the last accepted transient endpoint for --restart on failure.
                       No checkpoint before the first accepted step. Use a single transient.
  --save-at TIME       Save at the first accepted endpoint at or after TIME (e.g. 2ns)
  --restart FILE       Resume an analog checkpoint and emit samples strictly after it
  --noise-fmax HZ|auto Hold one noise current per 1/(2*fmax) seconds (up to 1e7 cells).
                       auto uses 0.25 / TMAX Hz and requires an explicit TMAX on .tran.
  --noise-fmin HZ      Set the lowest flicker corner independently of stop time.
                       Requires flicker noise, 0 < fmin < fmax and fmax/fmin <= 1e18.
                       White noise is unchanged.
  --noise-seed N       Unsigned 64-bit transient noise seed (default 0)
  --noise-scale K      Nonnegative current amplitude multiplier (default 1)
  .trannoise fmax=HZ|auto [seed=N] [scale=K] or Spectre tran noisefmax=HZ [noiseseed=N] [noisescale=K]
  --noise-flicker      Include 1/f currents from causal Lorentzian banks (0 <= exponent < 2).
                       Use .trannoise flicker=yes or Spectre tran noiseflicker=yes with fmax.
                       White-only runs omit BJT and JFET model flicker.
                       Sources include diode KF, typed flicker_noise, pinned PSP103 (swgeo=1),
                       BSIM4 FNOIMOD=0 or 1 and fitted OSDI tables. TNOIMOD=2 requires
                       2 pi fmax tau <= 0.1. Use gate noise only through fmax/10.
  --temp C[,C...]       Override SPICE operating temperatures in Celsius.
  --set NAME=VALUE      Override a SPICE parameter (repeat for other names, comma-list to sweep).
  --param-seed N       Seed for Gaussian deck parameters (default 0)
  --parasitics FILE    Stamp a DSPF or SPEF RC extraction into the circuit
  --dspf FILE          Replace one matching SPICE cell with its DSPF devices and RC
  --collapse-shorts    Collapse sub-microohm RC taps within a 1 microohm component budget
  --vams FILE          Compile and load a module instantiated by the deck
  --typed-vams FILE    Bind the selected analog top to same-named deck nodes in process.
                       Supports ddt(q), closed-loop idt(u), and constant-duration absdelay(u, td).
                       Smooth current/charge laws support disk restart. TRAL defaults to off.
  --top MODULE         Select the top module when compiling
  --incremental        Resume the latest matching accepted step and save up to 8 checkpoints
                       Requires --cache-dir and is incompatible with --restart and --save-state
  --cache-dir DIR      Set the compilation or incremental checkpoint cache directory
  --verify-cold        Check the incremental trajectory and waveform against a fresh run at 0 ULP
  --openvaf-bin FILE   Select the compiler when compiling --vams
  --osdi-dir DIR       Select the OpenVAF / ngspice toolchain bundle
  --method METHOD      Override the transient method (trap, gear, be, trbdf2)
  --vntol VALUE        Voltage tolerance in volts.
  --abstol VALUE       Absolute current tolerance in amperes.
  --chgtol VALUE       Minimum charge tolerance in coulombs.
  --trtol VALUE        Local truncation error factor.
  --reltol VALUE       Override the relative tolerance for Newton and transient LTE
  --errpreset PRESET   Override .option errpreset (liberal 4x, moderate 1x, conservative 0.25x LTE budget)
  --strict-dc-float    Require a conductive DC reference at startup.
  --cmin F             Add F farads to ground per named node (transient only).
  --allow-negative-cap-clamp[=F]
                       Open negative capacitor cards of at most F farads (default 1f).
                       Reject larger ones. Report every card. Not for signoff.
  --threads auto|N     Analog solver worker budget, 1 through 256 (default 1). Auto uses up to 8 CPUs.
  --verbose            Report transient and reduction statistics on stderr
  --profile[=FILE]     Report solver settings, work counts and trajectory hash on stderr.
                       Write phase timings to a new FILE when supplied.
                       plus a startup_timings= JSON record in nanoseconds per run.
  --phase-counters     Include transient phase_counters per run in JSON, or on stderr without
                       --json. Counts OSDI Newton iterations, cached sparse LU factors and refactors,
                       last-step fill-in (extra factor nonzeros) and LTE rejections.
  --info-out FILE      Write zams.info/1 JSON for Spectre tran infotimes and infoname
  --json               Write run statistics as JSON. Use -o FILE.json for a full report.
  --osdi FILE          Load model libraries in order (repeat or comma-separate)
  --spiceinit PATH      Select a startup file and trust its directory for relative osdi paths
  --flight-record FILE Write a binary step trace (.zfr) for reproducibility diagnostics
  --error-bars 'NAME <= X[, ...]'
                       Grade .meas tran results against limits with numerical error bars.
                       Use NAME >= X or LO <= NAME <= HI for the other limits. Solve each
                       sweep point again on a ladder that halves reltol and the maximum step.
                       Exit 0 if all bars converge and meet their limits, 1 for a verified
                       miss, 5 for an incomplete ladder, lack of convergence or a bar that
                       straddles a limit, and 4 for a nonfinite measurement.
                       JSON error_bars list the rungs and a Richardson or bracket estimate.
                       Richardson requires successive changes in the same direction with
                       the last less than half the previous size. Otherwise the last two
                       values must agree within the numerical floor. Name each measure once.
                       Bars estimate the converged value, so the main run can lie outside them.
                       They exclude model error. Do not use them for free-running oscillators.
                       A deck with an autonomous HB card is rejected with exit 3.
                       TRAL is off for these runs, including the reported waveform.
                       Requires --preset cx without noise, restart or --incremental.
  --error-bars-depth N Solves per ladder, 2 through 7 (default 4)
  --verify-ngspice     Compare every emitted sample with ngspice
  --atol VALUE         Absolute verification tolerance (default 2e-3 V, 1e-9 A or 1e-9 W)
  --rtol VALUE         Relative verification tolerance (default 1e-3)
Native model paths in the deck and on the command line must point to trusted libraries.

Transient solver options
  --preset cx|ax|mx|vx     cx (default) retains the full deck and uses deck method or trap.
                           ax, mx and vx prune unobserved zero-current capacitor stubs,
                           fold parallel devices and enable reduced Newton.
                           mx and vx default to liberal LTE, reltol 2.5e-4 and TICER
                           at 10 GHz. They scale adaptive steps by 6 without noise.
                           Edge resolution retains the fourfold reference.
                           mx defaults to certified TRAL where supported, including
                           planar BSIM4. Native bypass on SKY130 or mixed OSDI
                           banks disables it. Chord depth is 2 with bsim4_ecl
                           devices and 1 otherwise.
                           vx honors an explicit .tran TMAX. Otherwise it uses
                           mx step scaling. It keeps mx tolerances and RC settings
                           with solver-managed OSDI dormancy.
                           Requires --tral off.
                           Excludes noise, checkpoints and clock windows.
                           Explicit command-line flags take precedence.
  --sparse-lu-mode cross-stage|full|stale-lu-gmres
                           Select the sparse Newton policy after --preset.
                           cross-stage reuses pivots (default). full factors each stage.
                           stale-lu-gmres uses the last LU to precondition GMRES.
                           Dense and reduced solves can bypass GMRES. In this mode
                           JSON includes transient LU and GMRES counts.
  --ordering-policy amd|auto-pex|nd
                           Select the sparse LU ordering (default amd).
                           nd requests nested dissection. On eligible patterns,
                           auto-pex uses it only if it reduces symbolic fill
                           by more than 10% compared with AMD. JSON reports
                           the requested policy for auto-pex and nd.
  --reduced-newton off|on   Reduce passive and private rows (default off for cx, on for ax/mx/vx).
  --tral off|on             Certified device latency (default on for mx only, unavailable with vx).
Delay history disables TRAL. With TRAL enabled, only passive rows can be condensed.
Use the same solver settings when restarting a checkpoint.";

/// Per-run wall times are separate from deterministic solver counters.
#[derive(Default)]
struct StartupTimings {
    parse: Duration,
    osdi_load: Duration,
    qualify: Duration,
    build: Duration,
    solve: Duration,
}

impl StartupTimings {
    fn json(&self) -> String {
        format!(
            r#"{{"parse_ns":{},"osdi_load_ns":{},"qualify_ns":{},"build_ns":{},"solve_ns":{}}}"#,
            self.parse.as_nanos(),
            self.osdi_load.as_nanos(),
            self.qualify.as_nanos(),
            self.build.as_nanos(),
            self.solve.as_nanos(),
        )
    }
}

/// Capture the baseline after initialization or restart. Solver workspace
/// counters are cumulative, while the linear metrics describe just one step.
pub(crate) struct TransientStart {
    iterations: u64,
    sparse: (u64, u64),
    lte: u64,
    damping: u64,
    residuals: u64,
    chords: u64,
}

impl TransientStart {
    pub(crate) fn capture(sim: &Simulator) -> Self {
        let timing = sim.circuit.newton_timing();
        Self {
            iterations: timing.newton_iters_total(),
            sparse: sim.circuit.sparse_calls(),
            lte: sim.stats.lte_rejected,
            damping: sim.stats.damping_steps,
            residuals: timing.osdi_residual_evals,
            chords: timing.chord_solves,
        }
    }

    pub(crate) fn counts(&self, sim: &Simulator) -> PhaseCounters {
        let end = Self::capture(sim);
        let linear = sim.stats.last_linear;
        PhaseCounters {
            newton_iterations: end.iterations.saturating_sub(self.iterations),
            lu_factorizations: end.sparse.0.saturating_sub(self.sparse.0),
            lu_refactorizations: end.sparse.1.saturating_sub(self.sparse.1),
            structural_nnz: linear.structural_nnz,
            factor_nnz: linear.factor_nnz,
            lte_rejections: end.lte.saturating_sub(self.lte),
        }
    }
}

fn parse_sim_flags(
    args: Vec<String>,
) -> Result<Option<std::collections::BTreeMap<String, String>>> {
    let fixed_clock = args.iter().any(|a| a == "--fixed-clock");
    // Both modes expand sim-local switches. The shared parser handles bare --uic.
    let args = args.into_iter().flat_map(|arg| {
        let switch = matches!(
            arg.as_str(),
            "--incremental" | "--verify-cold" | "--verbose"
        );
        std::iter::once(arg).chain(switch.then(|| "on".to_owned()))
    });
    if fixed_clock {
        return crate::parse_flags(
            args,
            &[fixed_clock::FLAGS, crate::solver_options::FLAGS].concat(),
        );
    }
    let mut allowed = vec![
        "--netlist",
        "--probe",
        crate::check::PROBE_FILE,
        "--actimes",
        "--stbtimes",
        "--uic",
        "--wave-out",
        "--raw-out",
        "--raw-ascii",
        "--strict-dc-float",
        "--ngspice-compat",
        "--wave-grid",
        "--csv-initial",
        "--save-state",
        "--forensics-out",
        "--checkpoint-on-failure",
        "--save-at",
        "--restart",
        "--noise-fmax",
        "--noise-fmin",
        "--noise-seed",
        "--noise-flicker",
        "--noise-scale",
        "--parasitics",
        "--param-seed",
        "--temp",
        "--set",
        "--vams",
        "--typed-vams",
        "--top",
        "--cache-dir",
        "--incremental",
        "--verify-cold",
        "--osdi",
        "--openvaf-bin",
        "--osdi-dir",
        "--cmin",
        NegativeCapClamp::FLAG,
        "--threads",
        "--profile",
        "--verbose",
        "--phase-counters",
        "--info-out",
        "--json",
        "--flight-record",
        "--verify-ngspice",
        "--atol",
        "--rtol",
        "--error-bars",
        "--error-bars-depth",
    ];
    allowed.extend_from_slice(crate::solver_options::FLAGS);
    allowed.extend(transient_flags(Surface::Sim));
    crate::parse_flags(args, &allowed)
}

const COLD_MISMATCH: &str = "--verify-cold mismatch: verify_cold_0_ulp=false";
struct SampleCursor {
    row: Vec<f64>,
    index: u64,
    last_sample: Option<f64>,
}

// Keep the row's role through incremental replay. Only a settled grid
// sample belongs to a print-grid CSV, even when a jump lands on the grid.
#[derive(Clone, Copy, PartialEq)]
enum SampleKind {
    Grid = 0,
    Incoming = 1,
    OffGrid = 2,
}

// Save the first settled endpoint crossing each interior target. The actual
// times depend on the adaptive mesh, so discover them from the row files
// instead of introducing artificial stops into the solver.
const CHECKPOINTS: usize = 8;
const MAX_PREFIX_BYTES: u64 = 256 * 1024 * 1024;

struct RollingCache<'a> {
    root: &'a Path,
    store: PrefixCacheStore,
    inputs: PrefixInputs<'a>,
    initial: zams_solve::Circuit,
    max_step: f64,
    stop: f64,
    next: usize,
    saved: usize,
}

impl<'a> RollingCache<'a> {
    fn new(
        root: &'a Path,
        deck: &LoadedDeck,
        extra: &'a [u8],
        stop: f64,
        sim: &Simulator,
    ) -> Result<Self> {
        let temperature = |key: &str| {
            deck.options
                .get(key)
                .map_or(Ok(27.), |s| crate::expr::scalar(s))
        };
        Ok(Self {
            root,
            store: PrefixCacheStore::new(root, CHECKPOINTS)?,
            initial: sim.circuit.clone(),
            max_step: sim.config.max_step,
            inputs: PrefixInputs {
                dc: !deck.uic,
                temperature: temperature("temp")?,
                tnom: temperature("tnom")?,
                extra,
                ..Default::default()
            },
            stop,
            next: 1,
            saved: 0,
        })
    }

    fn due(&mut self, time: f64) -> bool {
        let before = self.next;
        while self.next <= CHECKPOINTS
            && time >= self.stop * (self.next as f64 / (CHECKPOINTS + 1) as f64)
        {
            self.next += 1;
        }
        before != self.next && time < self.stop
    }

    // The controller can split the interval immediately preceding a corner.
    // A moved nearby edge can therefore invalidate the mesh even though the
    // source values through the stored time have not changed.
    // Query the same initial schedule on save and lookup. Delayed arrivals
    // queued by accepted steps belong to the checkpoint's line history.
    fn lookahead(&self, time: f64) -> f64 {
        self.initial
            .next_break(time)
            .filter(|&edge| edge <= time + self.max_step)
            .unwrap_or(f64::INFINITY)
    }

    fn candidates(&self) -> io::Result<Vec<(f64, std::path::PathBuf)>> {
        let mut candidates = Vec::new();
        for entry in fs::read_dir(self.root)? {
            let entry = entry?;
            let path = entry.path();
            let Some(hex) = path
                .file_name()
                .and_then(|n| n.to_str())
                .and_then(|n| n.strip_suffix(".zsim"))
            else {
                continue;
            };
            if hex.len() != 64
                || !hex.bytes().all(|b| b.is_ascii_hexdigit())
                || !entry.file_type()?.is_file()
            {
                continue;
            }
            if !path.with_extension("zprefix").try_exists()? {
                // Follow the store's eviction of the matching analog image.
                let _ = fs::remove_file(path);
                continue;
            }
            let mut bytes = [0; 8];
            if fs::File::open(&path)
                .and_then(|mut file| file.read_exact(&mut bytes))
                .is_ok()
            {
                let time = f64::from_le_bytes(bytes);
                if time > 0. && time < self.stop {
                    candidates.push((time, path));
                }
            }
        }
        candidates.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
        Ok(candidates)
    }

    fn resume(
        &mut self,
        sim: &mut Simulator,
        deck: &'a LoadedDeck,
        four: &[crate::four::Reading],
        readings: &mut Vec<crate::measure::Reading<'a>>,
        width: usize,
    ) -> Result<Vec<u8>> {
        let mut candidates = self.candidates()?.into_iter();
        while let Some((time, path)) = candidates.next() {
            if four.iter().any(|r| r.check_restart(time).is_err()) {
                continue;
            }
            let key = PrefixCacheKey::compute(sim, time, &self.inputs)?;
            if path != self.store.entry_path(&key).with_extension("zsim") {
                continue;
            }
            let Some((trajectory, state, rows)) =
                Self::load(&path, &key, time, self.lookahead(time), width)
            else {
                continue;
            };
            let mut restored = crate::measure::start_deck(deck, "tran", &sim.circuit)?;
            if crate::measure::checkpoint::restore(&mut restored, &state).is_err()
                || !self.store.resume(sim, time, &self.inputs)?
            {
                continue;
            }
            if sim.trajectory_digest() != Some(trajectory) {
                return Err("incremental checkpoint and waveform trajectories disagree".into());
            }
            *readings = restored;
            self.due(time);
            // When replacing a suffix, keep matching earlier checkpoints
            // newer in the store's LRU than the obsolete suffix. Otherwise a
            // late edit evicts the very cuts needed by the next early edit.
            if self.next <= CHECKPOINTS {
                for (earlier, path) in candidates {
                    let key = PrefixCacheKey::compute(sim, earlier, &self.inputs)?;
                    if path == self.store.entry_path(&key).with_extension("zsim") {
                        self.store.get(&key);
                    }
                }
            }
            return Ok(rows);
        }
        Ok(Vec::new())
    }

    // Time, nearby edge, trajectory, measurement length, measurements, rows,
    // solver key and SHA-256. Never use an unverified header to restore state.
    fn load(
        path: &Path,
        key: &PrefixCacheKey,
        time: f64,
        edge: f64,
        width: usize,
    ) -> Option<(u64, Vec<u8>, Vec<u8>)> {
        let meta = path.symlink_metadata().ok()?;
        if !meta.is_file() || meta.len() > MAX_PREFIX_BYTES {
            return None;
        }
        let mut bytes = Vec::new();
        fs::File::open(path)
            .ok()?
            .take(MAX_PREFIX_BYTES + 1)
            .read_to_end(&mut bytes)
            .ok()?;
        let (body, sha) = bytes.split_last_chunk::<64>()?;
        if bytes.len() as u64 != meta.len() || crate::compile::digest(body).ok()?.as_bytes() != sha
        {
            return None;
        }
        let mut data = body.strip_suffix(key.as_hex().as_bytes())?;
        let mut word = || Some(u64::from_le_bytes(data.split_off(..8)?.try_into().ok()?));
        if word()? != time.to_bits() || word()? != edge.to_bits() {
            return None;
        }
        let trajectory = word()?;
        let len = usize::try_from(word()?).ok()?;
        let state = data.split_off(..len)?;
        if !data.len().is_multiple_of(width) {
            return None;
        }
        Some((trajectory, state.to_vec(), data.to_vec()))
    }

    fn observe(
        &mut self,
        sim: &Simulator,
        landing: Landing,
        readings: &[crate::measure::Reading],
        four: &[crate::four::Reading],
        rows: &[u8],
    ) -> Result<()> {
        if landing == Landing::Replay
            || !self.due(sim.time)
            || four.iter().any(|r| r.check_restart(sim.time).is_err())
        {
            return Ok(());
        }
        let state = crate::measure::checkpoint::encode(readings)?;
        if (rows.len() + state.len() + 160) as u64 > MAX_PREFIX_BYTES {
            return Err("incremental waveform prefix exceeds 256 MiB".into());
        }
        let key = self.store.save(sim, &self.inputs)?;
        let mut bytes = Vec::with_capacity(rows.len() + state.len() + 160);
        bytes.extend(sim.time.to_le_bytes());
        bytes.extend(self.lookahead(sim.time).to_le_bytes());
        bytes.extend(
            sim.trajectory_digest()
                .ok_or("missing trajectory digest")?
                .to_le_bytes(),
        );
        bytes.extend((state.len() as u64).to_le_bytes());
        bytes.extend(state);
        bytes.extend(rows);
        bytes.extend(key.as_hex().as_bytes());
        bytes.extend(crate::compile::digest(bytes.as_slice())?.as_bytes());
        let stage = Scratch::in_dir(self.root)?;
        let tmp = stage.0.join("rows");
        fs::write(&tmp, bytes)?;
        fs::rename(tmp, self.store.entry_path(&key).with_extension("zsim"))?;
        self.saved += 1;
        Ok(())
    }
}

fn differential(probe: &Probe) -> Option<(&str, &str)> {
    match probe {
        Probe::Voltage(pair) => pair.split_once(','),
        Probe::Current(_) | Probe::Device(_) => None,
    }
}

// New destinations have no canonical final spelling yet. Fold only the
// comparison key, keeping the resolved path intact for staging and publication.
fn case_insensitive_key(path: &Path) -> PathBuf {
    if let Some(name) = path.to_str() {
        let name = if cfg!(windows) {
            zams_api::verbatim_drive(name).unwrap_or(name)
        } else {
            name
        };
        return name.to_lowercase().into();
    }
    let mut key = path.to_owned();
    key.as_mut_os_str().make_ascii_lowercase();
    key
}

const FOLD_OUTPUT_CASE: bool = cfg!(any(windows, target_os = "macos"));

pub(crate) fn output_collision_key(path: &Path) -> PathBuf {
    if FOLD_OUTPUT_CASE {
        case_insensitive_key(path)
    } else {
        path.to_owned()
    }
}

// Canonical paths resolve symlinks, but two distinct names can still refer
// to one inode. Only scan the reserved paths for an existing hard link.
pub(crate) fn check_destination(
    path: &Path,
    reserved: &std::collections::BTreeSet<PathBuf>,
) -> Result<()> {
    let collision = reserved.contains(&output_collision_key(path));
    #[cfg(unix)]
    let collision = collision || {
        use std::os::unix::fs::MetadataExt;
        path.metadata().is_ok_and(|file| {
            file.nlink() > 1
                && reserved.iter().any(|other| {
                    other
                        .metadata()
                        .is_ok_and(|m| m.dev() == file.dev() && m.ino() == file.ino())
                })
        })
    };
    if collision {
        return Err(crate::outcome::output(format!(
            "output would overwrite input or other output {}",
            path.display()
        )));
    }
    Ok(())
}

/// Limits and depth from `--error-bars`. The run supplies the base tolerances.
struct ErrorBars {
    specs: Vec<error_bars::Spec>,
    depth: usize,
}

impl ErrorBars {
    fn take(
        flags: &mut std::collections::BTreeMap<String, String>,
        preset: Preset,
    ) -> Result<Option<Self>> {
        let depth = flags.remove("--error-bars-depth");
        let Some(text) = flags.remove("--error-bars") else {
            if depth.is_some() {
                return Err("--error-bars-depth requires --error-bars".into());
            }
            return Ok(None);
        };
        let specs =
            error_bars::Spec::parse_list(&text, |s| crate::expr::measurement_scalar(s).ok())?;
        let depth = match depth {
            None => error_bars::DEFAULT_DEPTH,
            Some(s) => crate::integer::<usize>(&s)
                .ok()
                .filter(|n| (error_bars::MIN_DEPTH..=error_bars::MAX_DEPTH).contains(n))
                .ok_or_else(|| {
                    format!(
                        "--error-bars-depth requires an integer from {} through {}, got {s:?}",
                        error_bars::MIN_DEPTH,
                        error_bars::MAX_DEPTH
                    )
                })?,
        };
        // Reduced models and approximate bypass leave errors that the ladder
        // cannot see. A resumed prefix would keep the original tolerances.
        if preset != Preset::Cx {
            return Err("--error-bars requires --preset cx".into());
        }
        for flag in ["--restart", "--incremental"] {
            if flags.contains_key(flag) {
                return Err(format!("--error-bars cannot be combined with {flag}").into());
            }
        }
        // The latency radius is fixed, so its error would not shrink either.
        if crate::on_off(flags, "--tral")? == Some(true) {
            return Err("--error-bars requires --tral off".into());
        }
        flags.insert("--tral".into(), "off".into());
        Ok(Some(Self { specs, depth }))
    }

    fn check_names(&self, deck: &LoadedDeck) -> Result<()> {
        for spec in &self.specs {
            if !deck
                .measures
                .iter()
                .any(|m| m.analysis == "tran" && m.name.eq_ignore_ascii_case(&spec.name))
            {
                return Err(crate::Exit::Usage
                    .error(format!("--error-bars: no .meas tran named {:?}", spec.name)));
            }
        }
        Ok(())
    }

    /// Solve the ladder for one sweep point, record its checks and return the
    /// JSON entries. Rung 0 repeats the configuration of the main run, and
    /// `accepted_grid` makes every rung measure on the main run's samples.
    fn grade(
        &self,
        deck: &mut LoadedDeck,
        base: &zams_solve::Config,
        cmin: Option<&String>,
        stop: f64,
        accepted_grid: bool,
        point: Option<usize>,
    ) -> Result<String> {
        // Phase drift makes the rungs of an oscillator incomparable, so the
        // grader rejects such decks. Do not solve a ladder for them.
        let autonomous = deck.rf.hb_autonomous;
        let rungs = if autonomous { 0 } else { self.depth };
        let mut ladder = LadderConfig {
            depth: self.depth,
            reltol0: base.rtol,
            max_step0: base.max_step,
            ..Default::default()
        };
        let mut values = vec![Vec::new(); self.specs.len()];
        let mut resolved = vec![true; self.specs.len()];
        for k in 0..rungs {
            let mut config = base.clone();
            config.rtol = ladder.reltol_at(k);
            config.max_step = ladder.max_step_at(k);
            // A fixed-step deck has equal bounds, so refine both.
            config.min_step = config.min_step.min(config.max_step);
            match solve_rung(deck, config, cmin, stop, accepted_grid) {
                Ok((readings, max_step)) => {
                    if k == 0 {
                        // Periodic sources can lower the configured ceiling.
                        // Halve the step that was actually in effect.
                        ladder.max_step0 = max_step;
                    }
                    for ((spec, values), resolved) in
                        self.specs.iter().zip(&mut values).zip(&mut resolved)
                    {
                        let value = readings
                            .iter()
                            .find(|(name, _)| name.eq_ignore_ascii_case(&spec.name))
                            .and_then(|(_, value)| *value);
                        match value {
                            // The grader reports non-finite values as divergence.
                            Some(v) if *resolved => values.push(v),
                            // Later values cannot fill a gap in the ladder.
                            _ => *resolved = false,
                        }
                    }
                }
                Err(e) if k == 0 => return Err(e),
                Err(e) => {
                    let message = format!("--error-bars stopped at rung {k}: {e}");
                    writeln!(io::stderr(), "warning: {message}")?;
                    if crate::outcome::active() {
                        crate::outcome::report().diagnostic(
                            "ERROR_BARS_TRUNCATED",
                            "warning",
                            &message,
                        );
                    }
                    break;
                }
            }
        }
        let mut entries = Vec::new();
        for (spec, values) in self.specs.iter().zip(&values) {
            let grade = if values.is_empty() && !autonomous {
                error_bars::GradeOutcome {
                    exit_code: crate::Exit::Inconclusive as i32,
                    reason_code: "MEASUREMENT_UNRESOLVED",
                    status: None,
                    spread: None,
                }
            } else {
                error_bars::grade_bilateral(values, &ladder, &spec.limit, autonomous)
            };
            let exit = crate::Exit::from_code(Some(grade.exit_code));
            let mut check = crate::outcome::Check::new(&spec.name, "error_bars", exit);
            check.value = values.last().copied();
            (check.min, check.max) = spec.limit.bounds();
            check.margin = grade.margin(&spec.limit);
            check.point = point;
            check.reason = Some(grade.reason_code.into());
            crate::outcome::check(check);
            let bar = grade
                .spread
                .filter(|s| s.lo.is_finite() && s.hi.is_finite());
            let bar = bar.map_or_else(String::new, |s| {
                format!(" value in [{:e}, {:e}]", s.lo, s.hi)
            });
            writeln!(
                io::stderr(),
                "error_bars {}: {} {}{bar} depth={}/{}",
                spec.name,
                exit.status(true),
                grade.status.map_or(grade.reason_code, |s| s.slug()),
                values.len(),
                self.depth
            )?;
            entries.push(grade.json(spec, &ladder, values));
        }
        Ok(entries.join(","))
    }
}

/// Measurement names with their values, or `None` where unresolved.
type RungValues = Vec<(String, Option<f64>)>;

/// Run one error-bar rung and return its readings and effective step ceiling.
fn solve_rung(
    deck: &mut LoadedDeck,
    config: zams_solve::Config,
    cmin: Option<&String>,
    stop: f64,
    accepted_grid: bool,
) -> Result<(RungValues, f64)> {
    // Rebuild so native Newton bypass and transient LTE share this tolerance.
    deck.options
        .insert("reltol".into(), format!("{:e}", config.rtol));
    let mut builder = deck.builder()?;
    stamp_cmin(&mut builder, cmin)?;
    let mut circuit = deck.finish_circuit(builder)?;
    circuit.set_adapter_mode(zams_api::AdapterMode::Off)?;
    let resistances = deck.resistances(&circuit)?;
    let mut sim = start_transient(deck, circuit, config, &resistances)?;
    let max_step = sim.config.max_step;
    let mut readings = crate::measure::start_deck(deck, "tran", &sim.circuit)?;
    sim.track_terminal_currents(&crate::measure::terminal_probes(&readings).collect::<Vec<_>>())?;
    crate::measure::sample_at(&mut readings, &sim.circuit, 0., &sim.x)?;
    let jumps = prepare_transient(&mut sim, deck, &resistances)?;
    let projection = if accepted_grid {
        Projection::Accepted
    } else {
        measurement_projection(deck, &sim)
    };
    sim.with_mx_defect_governor(|sim| {
        advance_with_projection(
            sim,
            &projection,
            stop,
            &jumps,
            &resistances,
            &mut readings,
            |_, _, _, _| Ok(()),
        )
    })?;
    let values = crate::measure::graded_values(&readings)
        .into_iter()
        .map(|(name, value)| (name.to_owned(), value))
        .collect();
    Ok((values, max_step))
}

mod rc_startup {
    use crate::cards::{lowercase, split, Cards};
    use crate::front;
    use std::collections::{BTreeMap, HashSet};
    use zams_solve::{expr, SpiceLine};

    fn literal(value: &str) -> bool {
        matches!(expr::parse_scale(value), Ok(expr::ParsedScale::Scaled(n, power, 1))
            if n.len() + expr::scale_len(power) == value.len())
    }

    // A flat, literal network needs a topology pass only for parallel
    // capacitors or capacitor leaves. Keep the compact streaming template
    // when neither is possible. Count only R/C terminals, a lower bound
    // on actual degree. Extra connections can only make a leaf less likely.
    pub(super) fn unchanged_flat(cards: &Cards, fold: bool) -> bool {
        for line in &cards.lines {
            let (cmd, args) = split(&line.text);
            match lowercase(cmd).as_ref() {
                ".tran" if args.split_whitespace().all(literal) => (),
                c if c.starts_with(['v', 'i', 'r', 'c']) => {
                    let mut fields = args.split_whitespace();
                    let Some(value) = fields.nth(2) else {
                        return false;
                    };
                    if fields.next().is_some()
                        || c.contains(['.', '%'])
                        || args.contains(['=', ',', '(', ')', '{', '}', '\'', '"'])
                        || !literal(value)
                    {
                        return false;
                    }
                }
                _ => return false,
            }
        }
        let estimate = cards
            .rc_runs
            .values()
            .map(|(_, r)| r.len() / 32)
            .sum::<usize>();
        let mut nodes = zams_solve::NameArena::default();
        let mut lone_cap = Vec::with_capacity(estimate);
        let mut pairs = HashSet::with_capacity(if fold { estimate / 2 } else { 0 });
        let mut scratch = String::new();
        for line in &cards.lines {
            if !line.text.starts_with(['R', 'r', 'C', 'c']) {
                continue;
            }
            // The input reader has already checked the syntax and scales
            // of every literal in the span. Never reparse or round its value.
            for (text, _) in cards.stream_line(line) {
                let mut fields = text.split_whitespace();
                let cap = text.starts_with(['C', 'c']);
                let mut pin = |name: &str| {
                    if front::is_spice_ground(name) {
                        return Some(u32::MAX);
                    }
                    let name = if name.bytes().any(|b| b.is_ascii_uppercase()) {
                        scratch.clear();
                        scratch.push_str(name);
                        scratch.make_ascii_lowercase();
                        &scratch
                    } else {
                        name
                    };
                    let id = nodes.intern(name).ok()?;
                    if id as usize == lone_cap.len() {
                        lone_cap.push(cap);
                    } else {
                        lone_cap[id as usize] = false;
                    }
                    Some(id)
                };
                let Some(a) = fields.nth(1).and_then(&mut pin) else {
                    return false;
                };
                let Some(b) = fields.next().and_then(pin) else {
                    return false;
                };
                if fold && cap && !pairs.insert((a.min(b), a.max(b))) {
                    return false;
                }
            }
        }
        !lone_cap.contains(&true)
    }

    pub(super) fn point(
        plan: &super::DeckPlan<'_>,
        index: usize,
        streamed: bool,
    ) -> crate::Result<super::LoadedDeck> {
        let mut deck = plan.point(index, &plan.models)?;
        if streamed {
            // Expansion::render publishes the implicit root temperature.
            // There are no declarations or overrides in a literal network.
            deck.parameters.insert("temper".into(), 27.);
        }
        Ok(deck)
    }

    // A PEX array often consists of thousands of calls to the same passive
    // cell with the same arguments. Bind the scalar body once instead of
    // emitting and resolving all its private .params for every instance in
    // both topology passes. Keep X names, order, local pins and origins.
    // The full elaborator still owns qualification, folding and stamping.
    pub(super) fn bind_array(cards: &mut Cards) -> Option<()> {
        const MIN_CALLS: usize = 128;
        if cards.lines.len() < MIN_CALLS || cards.has_deferred_cards() || cards.has_spice_draws() {
            return None;
        }
        let lines = &cards.lines;
        let mut definitions = BTreeMap::new();
        let mut calls = BTreeMap::<_, Vec<_>>::new();
        let mut scope = None;
        let mut globals = Vec::new();
        for (i, line) in lines.iter().enumerate() {
            let (cmd, args) = split(&line.text);
            match lowercase(cmd).as_ref() {
                ".subckt" if scope.is_none() => scope = Some(i),
                ".subckt" | ".step" | ".alter" | ".control" | ".data" | ".params" => return None,
                ".ends" => {
                    let start = scope.take()?;
                    let name = front::subckt_name(split(&lines[start].text).1);
                    definitions.insert(lowercase(name), start..=i);
                }
                c if c.starts_with('x') => {
                    let fields = front::comma_fields(args).ok()?;
                    let (pos, _) = front::parameters::split_assignments(&fields);
                    let master = pos
                        .iter()
                        .filter(|s| !s.eq_ignore_ascii_case("params:"))
                        .flat_map(|s| front::terminal_fields(s))
                        .last()?;
                    calls.entry(lowercase(master)).or_default().push((i, scope));
                }
                ".param" if scope.is_none() => globals.push(line),
                ".temp" if scope.is_none() && literal(args) => globals.push(line),
                ".temp" => return None,
                ".option" | ".options" => {
                    if front::comma_fields(args)
                        .ok()?
                        .iter()
                        .any(|key| matches!(lowercase(key).as_ref(), "temp" | "tnom" | "parhier"))
                    {
                        return None;
                    }
                }
                // A quoted expression or a generated number must never
                // acquire a model binding in the surrounding hierarchy.
                ".model" if !split(args).0.starts_with(|c: char| c.is_ascii_alphabetic()) => {
                    return None
                }
                _ => (),
            }
        }
        // Only amortize a separate evaluation for a large array. Use the
        // largest one so the number of replays of the root table is bounded.
        let (master, sites) = calls
            .iter()
            .filter(|(name, sites)| {
                sites.len() >= MIN_CALLS
                    && definitions.get(*name).is_some_and(|range| {
                        lines[range.clone()]
                            .iter()
                            .any(|l| l.text.starts_with(['c', 'C', 'r', 'R']))
                    })
            })
            .max_by_key(|(_, sites)| sites.len())?;
        let (first, parent) = sites[0];
        // Moving one call into the sample's root is valid only through a
        // parameter-free parent with no local declarations or multiplier.
        if let Some(start) = parent {
            let name = lowercase(front::subckt_name(split(&lines[start].text).1));
            if lines[start].text.contains('=')
                || lines[definitions.get(&name)?.clone()]
                    .iter()
                    .skip(1)
                    .any(|l| {
                        l.text.starts_with('.') && !split(&l.text).0.eq_ignore_ascii_case(".ends")
                    })
                || calls
                    .get(&name)?
                    .iter()
                    .any(|&(i, outer)| outer.is_some() || lines[i].text.contains('='))
            {
                return None;
            }
        }
        let signature = |i: usize| {
            let (p, rest) = split(split(&lines[i].text).1);
            let (n, tail) = split(rest);
            let plain = |pin: &str| {
                !pin.contains(['(', ')', ',', '=']) && !pin.eq_ignore_ascii_case("params:")
            };
            (plain(p) && plain(n) && split(tail).0.eq_ignore_ascii_case(master)).then_some(tail)
        };
        let args = signature(first)?;
        for &(i, scope) in sites {
            if parent != scope || signature(i)? != args {
                return None;
            }
        }
        let range = definitions.get(master)?.clone();
        let cell = &lines[range.clone()];
        let replacement = bind_cell(globals, cell, &lines[first])?;
        // Everything above is speculative. Commit only after the whole
        // body and every call succeeded, with no partially rewritten deck.
        let suffix = args.len() - master.len();
        let key = master.clone();
        for (i, _) in calls.remove(&key)? {
            let text = &mut cards.lines[i].text;
            text.truncate(text.trim_end().len() - suffix);
        }
        cards.lines.splice(range, replacement);
        cards.full_lines.take();
        Some(())
    }

    fn bind_cell(
        globals: Vec<&SpiceLine>,
        cell: &[SpiceLine],
        call: &SpiceLine,
    ) -> Option<Vec<SpiceLine>> {
        let [open, body @ .., close] = cell else {
            return None;
        };
        let args = split(&open.text).1;
        let name = front::subckt_name(args);
        let (ports, mut locals) = front::header(&args[name.len()..]).ok()?;
        let [p, n] = ports.as_slice() else {
            return None;
        };
        let mut replacement = vec![SpiceLine {
            text: format!(".subckt {name} {p} {n}"),
            source: open.source.clone(),
        }];
        for line in body {
            let (cmd, args) = split(&line.text);
            match lowercase(cmd).as_ref() {
                ".param" => locals.extend(front::param_defs(args).ok()?),
                c if c.starts_with(['r', 'c']) => {
                    let fields = front::tokens(args).ok()?;
                    let [p, n, value, tail @ ..] = fields.as_slice() else {
                        return None;
                    };
                    // Coefficient assignments force scalar rendering in
                    // Expansion::passive. Leave raw expression cards alone
                    // so their eligibility for folding cannot change.
                    if !matches!(tail, [_, "=", ..])
                        || !value.starts_with(['\'', '{'])
                        || p.contains(['(', ')', ','])
                        || n.contains(['(', ')', ','])
                    {
                        return None;
                    }
                    // No IC, multiplier, device temperature, or side stamps.
                    if front::parameters::assignment_keys(tail).any(|(_, key)| {
                        !key.eq_ignore_ascii_case("tc1") && !key.eq_ignore_ascii_case("tc2")
                    }) {
                        return None;
                    }
                    replacement.push(SpiceLine {
                        text: format!("{c} {p} {n} "),
                        source: line.source.clone(),
                    });
                }
                _ => return None,
            }
        }
        let (_, overrides) = front::checked_header(split(&call.text).1).ok()?;
        if overrides.keys().any(|k| !locals.contains_key(k))
            || ["m", "mult", "mc_mm_switch", "temp", "temper"]
                .iter()
                .any(|&k| locals.contains_key(k))
            || cell.iter().any(|line| {
                line.text
                    .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                    .any(|w| w.eq_ignore_ascii_case("m") || w.eq_ignore_ascii_case("mult"))
            })
        {
            return None;
        }
        // Use the ordinary expression and temperature machinery. Suppress
        // speculative shadow warnings and leave collisions to the full pass.
        let mut sample = Cards {
            analysis: Some("tran".into()),
            lines: globals.into_iter().cloned().collect(),
            ..Default::default()
        };
        sample.lines.push(SpiceLine {
            text: ".option parhier=local".into(),
            source: None,
        });
        sample.lines.extend_from_slice(cell);
        sample.lines.push(call.clone());
        let template = front::Template::new(&sample, 0).ok()?;
        if template.point_count() != 1 {
            return None;
        }
        let (deck, extra, _, _, _, _, rf, _, _, _, startup) =
            template.elaborate(0, &mut Default::default()).ok()?;
        if !extra.is_empty()
            || !rf.resistor_kelvin.is_empty()
            || !rf.resistor_nominals.is_empty()
            || !rf.resistor_noise.is_empty()
            || !startup.capacitors.is_empty()
            || !deck.capacitor_ic.is_empty()
            || locals.keys().any(|key| deck.parameters.contains_key(key))
            || deck.elements().len() + 1 != replacement.len()
        {
            return None;
        }
        for (line, e) in replacement[1..].iter_mut().zip(deck.elements()) {
            let [value] = e.args.as_slice() else {
                return None;
            };
            // Reuse the reader's decimal spelling, never rescale the stamp.
            if !crate::expr::scalar(value).is_ok_and(|v| v > 0.) {
                return None;
            }
            line.text.push_str(value);
        }
        replacement.push(close.clone());
        Some(replacement)
    }
}

pub(crate) fn deck_policy_inputs(deck: &LoadedDeck) -> Result<zams_solve::PolicyInputs> {
    let option = |key: &str| {
        deck.options
            .get(key)
            .map(|v| crate::expr::scalar(v))
            .transpose()
    };
    Ok(zams_solve::PolicyInputs {
        v_bypass: option("v_bypass")?.unwrap_or(0.),
        shunt_policy: zams_api::solvpol2::ShuntPolicy {
            rshunt: option("rshunt")?,
            cshunt: option("cshunt")?,
        },
        ..Default::default()
    })
}

// Shared study points must expose the same policy fields as standalone
// transients. Build the per-run metadata without touching process output.
pub(crate) fn append_run_policy(
    metadata: &mut String,
    sim: &Simulator,
    customized: bool,
    stats_pruned: usize,
) -> Result<zams_api::result_v3::ResolvedPolicy> {
    let policy = sim.circuit.resolved_policy(&sim.config)?;
    let report = report_policy(&policy, customized, stats_pruned)?;
    let digest = report
        .solvpol2_sha256
        .as_deref()
        .ok_or("missing policy digest")?;
    let c = &sim.config;
    let rc_fmax = policy
        .rc_fmax
        .map_or_else(|| "null".to_owned(), |hz| format!("{hz:e}"));
    write!(
        metadata,
        r#","abstol":{:e},"fold":{},"prune_stubs":{},"rc_fmax":{rc_fmax},"step_ladder":{},"chord_depth":{}"#,
        policy.abstol, policy.fold, policy.prune_stubs, c.step_ladder, c.chord_depth
    )?;
    // GMRES emits its mode with its diagnostic counters.
    metadata.push_str(match c.sparse_lu_mode {
        SparseLuMode::FullFactorPerStage => r#","sparse_lu_mode":"full""#,
        SparseLuMode::CrossStageRefactor => r#","sparse_lu_mode":"cross-stage""#,
        SparseLuMode::StaleLuGmres => "",
    });
    write!(
        metadata,
        r#","solvpol2_sha256":"{digest}","customized":{},"pruned_floating_stubs":{},"reltol":{:e},"vntol":{:e},"chgtol":{},"trtol":{},"method":"{:?}","errpreset":"{:?}","reduced_newton":{},"mx_step_policy":{},"tral_certify":{}"#,
        customized,
        stats_pruned,
        c.rtol,
        c.atol,
        c.chgtol
            .map_or_else(|| "null".to_owned(), |v| format!("{v:e}")),
        c.trtol
            .map_or_else(|| "null".to_owned(), |v| format!("{v:e}")),
        c.method,
        c.errpreset,
        c.reduced_newton,
        c.mx_step_policy.unwrap_or(false),
        c.tral.is_some_and(|t| t.certify)
    )?;
    Ok(report)
}

pub(crate) fn report_policy(
    policy: &zams_api::ResolvedSolverPolicy,
    customized: bool,
    stats_pruned: usize,
) -> Result<zams_api::result_v3::ResolvedPolicy> {
    use zams_cli::pdk_install::hex;
    Ok(zams_api::result_v3::ResolvedPolicy {
        preset: format!("{:?}", policy.preset).to_lowercase(),
        customized,
        solvpol2_sha256: Some(hex(&policy.digest()?)),
        topology_digest: Some(hex(&policy.topology_digest)),
        artifact_digest: Some(hex(&policy.artifact_digest)),
        pruned_floating_stubs: stats_pruned as u64,
        permanent_shunt_siemens: policy
            .shunt_policy
            .rshunt
            .filter(|r| *r > 0.)
            .map_or(0., f64::recip),
    })
}

pub(crate) fn determinism(sim: &Simulator) -> zams_api::result_v3::Determinism {
    zams_api::result_v3::Determinism {
        thread_count: Some(sim.config.osdi_workers),
        trajectory_hash: sim.trajectory_digest().map(|hash| format!("{hash:016x}")),
        fp_control_word_ok: zams_solve::determinism_cert::fp_control_word_ok(),
    }
}

pub(crate) fn observe_run(sim: &Simulator, pruned: usize) -> Result<()> {
    if crate::outcome::json() {
        let policy = report_policy(&sim.circuit.resolved_policy(&sim.config)?, false, pruned)?;
        crate::outcome::report().observe(Some(policy), determinism(sim));
    }
    Ok(())
}

pub(crate) fn append_ordering(metadata: &mut String, sim: &Simulator) {
    metadata.push_str(match sim.config.ordering_policy {
        OrderingPolicy::AmdDefault if crate::outcome::json() => r#","ordering_policy":"amd""#,
        OrderingPolicy::AmdDefault => "",
        OrderingPolicy::AutoPex => r#","ordering_policy":"auto-pex""#,
        OrderingPolicy::NestedDissection => r#","ordering_policy":"nd""#,
    });
}

pub fn run(mut args: Vec<String>) -> Result<()> {
    if let Some(i) = args.iter().position(|a| a == "--dwr-audit") {
        args.remove(i);
        return dwr::run(args, "--json");
    }
    run_with_output(args, crate::result_output)
}

fn run_with_output(
    args: Vec<String>,
    open_output: impl FnOnce() -> io::Result<Box<dyn Write>>,
) -> Result<()> {
    run_with_stats(args, open_output, None)
}

fn run_with_stats(
    mut args: Vec<String>,
    open_output: impl FnOnce() -> io::Result<Box<dyn Write>>,
    stats_output: Option<&Path>,
) -> Result<()> {
    let clock_period = windows::take_period(&mut args)?;
    let Some(mut flags) = parse_sim_flags(args)? else {
        writeln!(
            io::stdout(),
            "{HELP}\n{}\n\n{}",
            crate::solver_options::HELP,
            crate::help::RAW_HELP
        )?;
        writeln!(io::stdout(), "{}", control::HELP)?;
        writeln!(
            io::stdout(),
            "--wave-grid selects the samples for both --raw-out and --wave-out.\n\n{}",
            crate::help::DWR_HELP
        )?;
        return Ok(());
    };
    crate::check::load_probes(&mut flags)?;
    let mut options = crate::solver_options::RunOptions::take(&mut flags)?;
    let mut cap_clamp = NegativeCapClamp::new(&flags)?;
    let failure_checkpoint = flags.contains_key("--checkpoint-on-failure");
    if failure_checkpoint || flags.contains_key("--forensics-out") {
        for flag in ["--actimes", "--stbtimes", "--incremental"] {
            if flags.contains_key(flag) {
                return Err(format!("failure outputs cannot be combined with {flag}").into());
            }
        }
    }
    let solver_env = &zams_api::ZamsEnv::default();
    if flags.get("--preset").is_some_and(|p| p == "vx")
        && (clock_period.is_some()
            || ["--fixed-clock", "--actimes", "--stbtimes"]
                .iter()
                .any(|k| flags.contains_key(*k)))
    {
        return Err(
            "--preset vx requires a serial transient without clock windows or snapshots".into(),
        );
    }
    if flags.contains_key("--fixed-clock") {
        if clock_period.is_some() {
            return Err("--fixed-clock cannot be combined with --clock-period".into());
        }
        fixed_clock::run(&flags)?;
        return options.finish("sim");
    }
    if flags.contains_key("--actimes") {
        actimes::run(flags)?;
        return options.finish("sim");
    }
    if flags.contains_key("--stbtimes") {
        actimes::run_stbtimes(flags)?;
        return options.finish("sim");
    }
    flags.insert("info command".into(), "sim".into());
    let mut solver = resolve_preset(MODE, Surface::Sim, &mut flags)?;
    if let Some(time) = flags.get("--save-at") {
        crate::numeric::checkpoint_time(time)?;
        if !flags.contains_key("--save-state") {
            return Err(crate::Exit::Usage.error("--save-at requires --save-state"));
        }
    }
    let preset = solver.preset;
    let fmax = solver.rc_fmax;
    let error_bars = ErrorBars::take(&mut flags, preset)?;
    let fold = solver.fold;
    raw::validate_flags(&flags)?;
    let verify_cold = flags.contains_key("--verify-cold");
    let cache_dir = if flags.contains_key("--incremental") {
        if flags.contains_key("--restart") || flags.contains_key("--save-state") {
            return Err("--incremental cannot be combined with --restart or --save-state".into());
        }
        // The deck loader also uses --cache-dir for OpenVAF compilation.
        let dir = if flags.contains_key("--vams") {
            flags.get("--cache-dir").cloned()
        } else {
            flags.remove("--cache-dir")
        };
        Some(dir.ok_or("--incremental requires --cache-dir DIR")?)
    } else {
        if verify_cold {
            return Err("--verify-cold requires --incremental".into());
        }
        None
    };
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    let workers = if flags.contains_key("--threads") {
        crate::analysis::threads(&flags)?
    } else {
        1
    };
    // As in MC, the budget is shared across independent single-worker solves.
    let solver_workers = if clock_period.is_some() { 1 } else { workers };
    if crate::outcome::json() {
        crate::outcome::report().threads = Some(solver_workers);
    }
    // Validate explicit options before loading any deck or native model.
    solver.finish_sim(&flags)?;
    let reduced_mode = solver.reduced_mode;
    let requested_tral = solver.requested_tral;
    let cli_probes = flags
        .get("--probe")
        .into_iter()
        .flat_map(|s| crate::deck::probe::list(s))
        .map(Probe::waveform)
        .collect::<Result<Vec<_>>>()?;
    let explicit_probes = !cli_probes.is_empty();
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
    let voltage_atol = tolerance("--atol", 2e-3)?;
    let current_atol = tolerance("--atol", 1e-9)?;
    let power_atol = tolerance("--atol", 1e-9)?;
    let rtol = tolerance("--rtol", 1e-3)?;
    let json = flags.contains_key("--json").then_some("-");
    let writer = open_output()?;
    let mut result = io::BufWriter::with_capacity(crate::wave::WRITE_BUFFER_BYTES, writer);
    let profile = flags.contains_key("--profile");
    let verbose = profile || flags.contains_key("--verbose");
    let load_start = profile.then(Instant::now);
    crate::outcome::phase(crate::Exit::Input);
    let (mut cards, parasitics) = crate::deck::load_inputs(path, &flags, false, Some("tran"))?;
    options.loaded();
    let static_rc = solver.prune_stubs
        && !verify
        && parasitics.is_none()
        && !flags.contains_key("--temp")
        && !flags.contains_key("--typed-vams")
        && !flags.contains_key("--noise-fmax")
        && !flags.contains_key("--noise-fmin")
        && !cards.rc_runs.is_empty()
        && !cards.control.present
        && cards.sets.is_empty()
        && cards.rows.is_none()
        && cards.cosim_config.is_none()
        && cards.statistics.is_none()
        && cards.spectre.is_empty();
    let unchanged = static_rc && fmax.is_none() && rc_startup::unchanged_flat(&cards, fold);
    if static_rc && !unchanged {
        rc_startup::bind_array(&mut cards);
    }
    let card_outputs = cards.saves_for("tran");
    let card_probes = card_outputs
        .labels
        .iter()
        .map(|s| Probe::waveform(s))
        .collect::<Result<Vec<_>>>()?;
    // DeckPlan only passes annotated extractions to the pin binder.
    // Inline TICER also needs the ordinary DSPF/SPEF branches.
    // Keep the streaming parser unless a topology pass was requested.
    let optimize = !unchanged && solver.optimize;
    let optimizations = optimize
        .then(|| crate::front::TransientOptions::new(fold, fmax, workers, parasitics.clone()));
    let mut plan = DeckPlan::new(&cards, &flags, parasitics)?;
    options.planned(plan.template.point_count());
    let mut shared_parse = load_start.map(|start| start.elapsed());
    let supports_tral = plan
        .typed_ir()
        .is_none_or(|ir| ir.capabilities().contains(Capabilities::TRAL));
    if requested_tral == Some(true) && !supports_tral {
        return Err("--tral on requires typed device TRAL support".into());
    }
    if plan
        .typed_ir()
        .is_some_and(|ir| !zams_cli::vams::TypedDevice::supports_checkpoint(ir))
        && (failure_checkpoint
            || flags.contains_key("--save-state")
            || flags.contains_key("--restart")
            || cache_dir.is_some())
    {
        return Err("analog disk restart requires typed device checkpoint support".into());
    }
    if verify && plan.typed_ir().is_some() {
        return Err("--verify-ngspice cannot run the in-process --typed-vams device".into());
    }
    let axes: Vec<_> = plan.template.axes();
    if (failure_checkpoint || flags.contains_key("--save-state") || flags.contains_key("--restart"))
        && !axes.is_empty()
    {
        return Err("analog disk restart requires a single sweep point".into());
    }
    let control::Outputs {
        requests,
        declared: mut destinations,
    } = control::transient_requests(&cards, &flags, &plan.template)?;
    let multiple_plots = requests
        .iter()
        .any(|r| matches!(r.target, raw::Target::Transient(_)));
    let implicit_waveform = !explicit_probes
        && !card_outputs.requested()
        && requests.is_empty()
        && crate::outcome::json()
        && (flags.contains_key("--wave-out")
            || (crate::outcome::active() && !crate::outcome::report().csv_files.is_empty()));
    if let Some(mut options) = optimizations {
        // Strict DC must see the original conductive graph.
        if flags.contains_key("--strict-dc-float") {
            options.preserve_all();
        }
        options.prune_stubs = solver.prune_stubs
            && !flags.contains_key("--strict-dc-float")
            && cards.statistics.is_none();
        options.has_cmin = flags.contains_key("--cmin");
        if preset.mx_defaults() {
            // Only lump when reduced Newton is enabled on this preset.
            options.enable_mx_lumping(reduced_mode == ReducedMode::On, profile);
        }
        let mut protected = Vec::new();
        for probe in cli_probes.iter().chain(&card_probes) {
            if let Some((p, n)) = differential(probe) {
                protected.extend([Probe::Voltage(p.into()), Probe::Voltage(n.into())]);
            } else {
                protected.push(probe.clone());
            }
        }
        for (_, name, _) in &cards.control.bindings {
            protected.push(Probe::Voltage(name.clone()));
        }
        options.protect_outputs(
            &protected,
            card_outputs.has_wildcards()
                || implicit_waveform
                || (!requests.is_empty() && !explicit_probes),
        );
        options.configure_noise(&flags);
        if plan.typed_ir().is_some() {
            options.preserve_all();
        }
        plan.template.enable_optimizations(options)?;
    }
    // check requests the direct-deck CSV convention for a strict reference
    // beginning at zero. Recording a RAW or ZWF alone leaves CSV unchanged.
    let csv_initial = crate::on_off(&flags, "--csv-initial")?.unwrap_or(false);
    let accepted_grid = match flags.get("--wave-grid").map(String::as_str) {
        Some(_) if !flags.contains_key("--wave-out") && requests.is_empty() => {
            return Err("--wave-grid requires --wave-out or --raw-out".into())
        }
        None | Some("print") => false,
        Some("accepted") => true,
        _ => return Err("--wave-grid requires print or accepted".into()),
    };
    let mut labels = waveform_labels(&axes);
    let mut outputs: std::collections::BTreeSet<_> = cards
        .inputs
        .iter()
        .map(|p| output_collision_key(p))
        .collect();
    if let Some(path) = flags.get("--restart") {
        // Reserve even a missing leaf so an error report cannot create it.
        let input = output_path(Path::new(path))
            .map_err(|e| crate::outcome::input(format!("analog checkpoint {path}: {e}")))?;
        outputs.insert(output_collision_key(&input));
    }
    for src in flags
        .get("--vams")
        .into_iter()
        .chain(flags.get("--typed-vams"))
    {
        outputs.insert(output_collision_key(&zams_api::clean_canonicalize(
            Path::new(src),
        )?));
    }
    if crate::outcome::active() {
        for path in &crate::outcome::report().json_files {
            check_destination(path, &outputs)?;
            outputs.insert(output_collision_key(path));
        }
    }
    let mut dest = |p: PathBuf| -> Result<_> {
        check_destination(&p, &outputs)?;
        outputs.insert(output_collision_key(&p));
        destinations.push(p.clone());
        Ok(p)
    };
    crate::outcome::phase(crate::Exit::Output);
    if let Some(path) = options.profile_path() {
        dest(path.to_owned())?;
    }

    let info_path = flags
        .get("--info-out")
        .map(|s| dest(publish::regular_output_path(Path::new(s))?))
        .transpose()?;
    let mut info_report: Option<crate::analysis::info::Report> = None;
    let save_state = flags
        .get("--save-state")
        .map(|s| dest(publish::regular_output_path(Path::new(s))?))
        .transpose()?;
    let forensics_path = flags
        .get("--forensics-out")
        .map(|s| dest(forensics::destination(s)?))
        .transpose()?;
    let failure_path = flags
        .get("--checkpoint-on-failure")
        .map(|s| dest(forensics::destination(s)?))
        .transpose()?;
    let mut raw = requests
        .iter()
        .map(|request| {
            raw::Destination::with_append(dest(output_path(&request.file)?)?, request.append)
        })
        .collect::<Result<Vec<_>>>()?;
    let mut destination = if let Some(output) = flags.get("--wave-out") {
        let path = dest(publish::regular_output_path(Path::new(output))?)?;
        let stage = Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
        let file = fs::File::create(stage.0.join("wave"))?;
        Some((file, stage, path))
    } else {
        None
    };
    let mut probes = Vec::new();
    let mut recording = None;
    let mut record_temperature = false;
    let csv_paths = if crate::outcome::active() {
        std::mem::take(&mut crate::outcome::report().csv_files)
    } else {
        Vec::new()
    };
    let mut csv_files = csv_paths
        .iter()
        .map(|p| raw::Destination::new(dest(publish::regular_output_path(p)?)?))
        .collect::<Result<Vec<_>>>()?;
    let mut csv_outputs = csv_files
        .iter_mut()
        .map(|d| TransientCsv::new(&mut d.file))
        .collect::<Vec<_>>();
    let mut csv = ((json.is_none() || stats_output.is_some())
        && destination.is_none()
        && raw.is_empty()
        && csv_outputs.is_empty())
    .then(|| TransientCsv::new(&mut result));
    let mut coordinate_json = String::new();
    let mut current_point = 0;
    let mut reports = Vec::new();
    let mut unresolved = false;
    let mut osdi_warnings = std::collections::BTreeSet::new();
    let mut bandwidth_warned = false;
    let mut delay_notice_emitted = false;
    let mut recorded = false;
    let execution: Result<()> = (|| {
        for point in 0..plan.template.point_count() {
            crate::outcome::phase(crate::Exit::Input);
            current_point = point;
            coordinate_json.clear();
            let mut timings = StartupTimings::default();
            let point_start = profile.then(Instant::now);
            let mut deck = rc_startup::point(&plan, point, unchanged)?;
            let coords: Vec<_> = axes
                .iter()
                .map(|k| deck.coordinates.get(k).copied().unwrap_or(f64::NAN))
                .collect();
            for (key, value) in axes.iter().zip(&coords).filter(|(_, v)| v.is_finite()) {
                if !coordinate_json.is_empty() {
                    coordinate_json.push(',');
                }
                zams_cli::append_json_string(&mut coordinate_json, key);
                write!(coordinate_json, ":{value:e}")?;
            }
            if deck.info.is_some() != info_path.is_some() {
                return Err(
                    "Spectre info with tran infotimes requires --info-out and vice versa".into(),
                );
            }
            if deck
                .info
                .as_ref()
                .is_some_and(|r| r.kind == crate::analysis::info::Kind::Captab)
                && (preset.mx_defaults() || fmax.is_some())
            {
                return Err("captab cannot use mx or vx".into());
            }
            if let Some(bars) = &error_bars {
                bars.check_names(&deck)?;
            }
            if preset == Preset::Vx {
                noise::reject_unsupported(&deck, "--preset vx")?;
            }
            solver.configure_deck(&mut deck, &flags)?;
            deck.negative_cap_clamp = cap_clamp.bound;
            let mut reduced_fmax = None;
            let stats = if optimize {
                plan.template.take_optimizations(point)?
            } else {
                Default::default()
            };
            let stats_pruned = stats.floating_stubs;
            let pruned = stats_pruned != 0;
            let noise_ticer = stats.noise.as_ref().map(|n| (n, stats.eliminated));
            if fold && verbose {
                writeln!(io::stderr(),
                "fold_count={} cap_mim={}->{} mos_fold_count={} parallel_caps={} floating_stubs={}",
                stats.caps + stats.mos + stats.parallel_caps,
                stats.cap_count,
                stats.cap_count - stats.caps,
                stats.mos,
                stats.parallel_caps,
                stats.floating_stubs
            )?;
            }
            if let Some(hz) = stats.noise.as_ref().map(|n| n.noise_f_cut).or(fmax) {
                if stats.eliminated > 0 {
                    reduced_fmax = Some(hz);
                }
                if let Some(rc) = stats.network {
                    deck.parasitics = Some(std::sync::Arc::new(rc));
                }
                if verbose {
                    writeln!(
                        io::stderr(),
                        "ticer fmax={hz:e} reduction_count={} rc_branches={}->{}",
                        stats.eliminated,
                        stats.branches.0,
                        stats.branches.1
                    )?;
                    if let Some(n) = &stats.noise {
                        writeln!(
                            io::stderr(),
                            "ticer noise_guard={} noise_f_cut={:e} protected_temperature={} protected_noise={} protected_disabled={} protected_flicker={} protected_nominal={} rejected_clamps={}",
                            n.noise_guard, n.noise_f_cut, n.protected_temperature, n.protected_noise,
                            n.protected_disabled, n.protected_flicker, n.protected_nominal, n.rejected_clamps
                        )?;
                    }
                }
            }
            for warning in deck.osdi_warnings(true) {
                if osdi_warnings.insert(warning.clone()) {
                    writeln!(io::stderr(), "{warning}")?;
                }
            }
            if let Some(start) = point_start {
                // Charge shared input and plan work only to the first sweep point.
                timings.osdi_load = deck.osdi_load;
                timings.parse = shared_parse.take().unwrap_or_default()
                    + start.elapsed().saturating_sub(deck.osdi_load);
            }
            // The solver opens the trace directly. Check the actual per-point
            // name before initialization can truncate a checkpoint or deck.
            let flight = flags
                .get("--flight-record")
                .map(|path| -> Result<_> {
                    let name = flight_record_path(path, point, plan.template.point_count())?;
                    let path =
                        publish::regular_output_path(&name).map_err(crate::outcome::output)?;
                    check_destination(&path, &outputs)?;
                    Ok(path)
                })
                .transpose()?;
            if let Some(p) = destinations.iter().chain(&flight).find(|p| {
                if FOLD_OUTPUT_CASE {
                    let key = output_collision_key(p);
                    deck.inputs
                        .iter()
                        .any(|input| output_collision_key(input) == key)
                } else {
                    deck.inputs.contains(*p)
                }
            }) {
                return Err(format!("output would overwrite input {}", p.display()).into());
            }
            let mut drives = std::collections::BTreeMap::new();
            // Stamping sets up and qualifies model instances before the final build.
            let qualify_start = profile.then(Instant::now);
            let mut builder = deck.builder_with_drives(&mut drives)?;
            cap_clamp.report(&builder.clamped_capacitors())?;
            stamp_cmin(&mut builder, flags.get("--cmin"))?;
            if let Some(start) = qualify_start {
                timings.qualify = start.elapsed();
            }
            let build_start = profile.then(Instant::now);
            let mut circuit = deck.finish_circuit(builder)?;
            let (dt, stop) = deck.tran.ok_or("missing .tran")?;
            if !stop.is_finite() || !dt.is_finite() {
                return Err("expected a finite .tran interval and stop time".into());
            }
            let clock = clock_period
                .map(|period| windows::plan(period, stop, workers))
                .transpose()?;
            // Warn at the first affected sweep point, before initialization can fail.
            if let Some(hz) = reduced_fmax.filter(|_| !bandwidth_warned) {
                let min_edge = circuit.min_source_edge_time_before(stop);
                let bandwidth = 0.35 / min_edge;
                if bandwidth > hz {
                    writeln!(io::stderr(), "warning: minimum PULSE/PWL rise/fall time t_edge={min_edge:.6e} s implies bandwidth {bandwidth:.6e} Hz (0.35 / t_edge), above TICER fmax={hz:.6e} Hz")?;
                    bandwidth_warned = true;
                }
            }
            if preset.mx_defaults() {
                circuit.tighten_initial_dc();
            }
            if let Some(start) = build_start {
                timings.build = start.elapsed();
            }
            // Replay on the same assembled circuit, including --cmin, with
            // private solver state only when a mandatory monitor is present.
            let assertion = crate::soa::assess_on(&deck, crate::soa::Scope::Point(point), || {
                Ok(circuit.worker_clone()?)
            })?;
            control::check_bindings(&cards, &deck, &circuit)?;
            let stage = raw.first().map(|dest| dest.stage.0.clone());
            // A sweep shares one CSV/XWF header. RAW computes its defaults from
            // each point independently and can add fields for named writes.
            let mut signals = if explicit_probes {
                let mut selected = cli_probes.clone();
                for (probe, _) in deck.saved_currents(&circuit) {
                    if matches!(probe, Probe::Current(_)) && !cli_probes.contains(&probe) {
                        selected.push(probe);
                    }
                }
                selected
            } else if card_outputs.requested() || deck.save_currents() {
                card_outputs
                    .selected(&deck, &circuit)
                    .iter()
                    .map(|s| Probe::waveform(s))
                    .collect::<Result<_>>()?
            } else if implicit_waveform
                || deck.parasitics.is_some() && requests.iter().any(raw::Request::all)
            {
                deck.default_probes(&circuit)
            } else {
                Vec::new()
            };
            let mut plot = None;
            if !raw.is_empty() {
                let (plots, selected) = raw::Plots::start(
                    &requests,
                    raw.iter_mut().map(|dest| &mut dest.file),
                    point,
                    &deck,
                    &circuit,
                    raw::Analysis::Tran(
                        multiple_plots
                            .then(|| plan.template.transient_output_plot(point))
                            .transpose()?,
                    ),
                    signals,
                )?;
                signals = selected;
                plot = Some(plots);
            }
            if point > 0 && (plot.is_none() || recording.is_some()) && probes != signals {
                return Err("inconsistent sweep output columns".into());
            }
            probes = signals;
            let bind_outputs = |deck: &LoadedDeck, circuit: &zams_solve::Circuit| -> Result<_> {
                let live_pins = probes
                    .iter()
                    .any(|probe| crate::analysis::op::live_current(deck, circuit, probe));
                let mut devices = crate::analysis::op::Signals::default();
                let mut device_columns = Vec::new();
                let mut transforms = Vec::with_capacity(probes.len());
                let nodes = probes
                    .iter()
                    .map(|probe| {
                        let label = probe.to_string();
                        if live_pins
                            && (matches!(probe, Probe::Device(_))
                                || deck.saves.first_terminal(&label).is_some())
                            && raw::bind_static(deck, circuit, &label).is_err()
                        {
                            devices
                                .bind_label(deck, circuit, &label)
                                .map_err(|e| card_outputs.error(&label, e))?;
                            device_columns.push(transforms.len());
                            transforms.push(None);
                            return Ok((zams_solve::GROUND, zams_solve::GROUND));
                        }
                        let raw::BoundSignal(p, n, law) =
                            raw::bind_signal(deck, circuit, &label)
                                .map_err(|e| card_outputs.error(&label, e))?;
                        transforms.push(Some(law));
                        Ok((p, n))
                    })
                    .collect::<Result<Vec<_>>>()?;
                Ok((nodes, devices, device_columns, transforms, live_pins))
            };
            let (mut nodes, mut devices, mut device_columns, mut transforms, mut live_pins) =
                bind_outputs(&deck, &circuit)?;
            let mut drives = crate::devices::retain_explicit_drives(
                drives,
                &circuit,
                nodes.iter().flat_map(|&(p, n)| [p, n]),
            );
            let has_drives = !drives.is_empty();
            if point == 0 {
                labels.extend(probes.iter().map(ToString::to_string));
                if probes.is_empty() {
                    csv = None;
                }
            }
            if let Some((file, stage, path)) = destination.take() {
                // The recording has no deck alias table. Persist the same public
                // branch names that online .four reports while the mapping is available.
                for (label, probe) in labels[axes.len() + 1..].iter_mut().zip(&probes) {
                    if let Probe::Current(name) = probe {
                        *label = format!("i({})", deck.waveform_branch(deck.element_name(name)?));
                    }
                }
                // Add a recording coordinate without changing the CSV schema
                // or promoting a fixed temperature to a simulation sweep.
                record_temperature =
                    !axes.iter().any(|k| k == "temp") && deck.wave_temperature()?.is_some();
                let mut columns = labels.clone();
                if record_temperature {
                    columns.insert(0, "temp".into());
                }
                recording = Some((zams_cli::zwf::Writer::new(file, &columns)?, stage, path));
            }
            if !axes.is_empty() && (verbose || !deck.measures.is_empty() || !deck.four.is_empty()) {
                writeln!(io::stderr(), "sweep {point} {{{coordinate_json}}}")?;
            }
            if probes.is_empty()
                && ((!plan.template.has_control_output()
                    && !cards.control.display
                    && !crate::outcome::json()
                    && !deck.measures.iter().any(|m| m.analysis == "tran")
                    && deck.four.is_empty()
                    && info_path.is_none()
                    && save_state.is_none()
                    && !flags.contains_key("--restart"))
                    || verify
                    || flags.contains_key("--wave-out")
                    || plot.is_some())
            {
                if deck.save_currents() {
                    return Err(".option savecurrents: no named branch currents available".into());
                }
                return Err(crate::Exit::Usage.error("missing --probe"));
            }
            let mut config = deck.noise_config(&circuit, &flags, stop)?;
            circuit.set_adapter_mode(preset.adapter_mode())?;
            config.reduced_newton = reduced_mode.resolve(&circuit);
            solver.configure_policy(&mut config);
            config.policy_inputs = zams_solve::PolicyInputs {
                preset: config.policy_inputs.preset,
                cmin: flags
                    .get("--cmin")
                    .map(|v| number("--cmin", v))
                    .transpose()?
                    .unwrap_or(0.),
                tighten_initial_dc: preset.mx_defaults(),
                mx_lumping: stats.lumped_caps > 0,
                fold: fold && !flags.contains_key("--strict-dc-float") && plan.typed_ir().is_none(),
                prune_stubs: solver.prune_stubs
                    && !flags.contains_key("--strict-dc-float")
                    && cards.statistics.is_none()
                    && plan.typed_ir().is_none(),
                rc_fmax: if flags.contains_key("--strict-dc-float") || plan.typed_ir().is_some() {
                    None
                } else {
                    fmax
                },
                ngspice_compat: flags.contains_key("--ngspice-compat"),
                strict_dc_float: flags.contains_key("--strict-dc-float"),
                ..deck_policy_inputs(&deck)?
            };
            circuit.set_reduced_preset(preset.configure_steps(
                &mut config,
                deck.tran_max_step(),
                solver_env,
            ));
            let mut four = configure_measurements(&deck, &circuit, stop, &mut config)?;
            let flicker = config.noise_flicker;
            if let (Some(seed), Some(fmax)) = (config.white_noise_seed, config.noise_fmax) {
                let kind = if flicker { "white + flicker" } else { "white" };
                let floor = config
                    .noise_fmin
                    .map(|hz| format!(" fmin={hz:e}"))
                    .unwrap_or_default();
                writeln!(
                    io::stderr(),
                    "transient {kind} noise seed={seed} fmax={fmax:e}{floor} delta={:e} scale={:e}",
                    0.5 / fmax,
                    config.noise_scale
                )?;
            }
            if verify && config.noise_fmax.is_some() {
                return Err("--verify-ngspice compares deterministic transient samples and requires noise to be off".into());
            }
            if verify && !accepted_grid && circuit.min_source_edge_time_before(stop).is_finite() {
                // Both integrators can accumulate current error in the decay
                // after even a slow ramp. Keep at least 16 steps per print
                // interval, subject to the solver floor and any tighter cap.
                config.max_step = config.max_step.min((dt / 16.).max(config.min_step));
            }
            let reference_lines = verify
                .then(|| {
                    plan.template
                        .reference_lines(point, &cards, &mut Default::default())
                })
                .transpose()?;
            config.step_ladder = solver.step_ladder;
            // Chord depth follows the assembled adapter independently of latency.
            let bsim4_mx = preset.mx_defaults() && circuit.has_bsim4_ecl();
            config.chord_depth =
                solver
                    .chord_depth
                    .unwrap_or(if bsim4_mx { 2 } else { config.chord_depth });
            let adapter_bypass = preset == Preset::Mx
                && bsim4_mx
                && circuit
                    .uses_mx_bypass(&deck, |device| crate::deck::osdi_instance(&deck, device))?;
            let default_tral = supports_tral && solver.default_tral && !adapter_bypass;
            let tral_defaults = solver.tral_defaults;
            config.tral = requested_tral
                .unwrap_or(default_tral)
                .then_some(TralConfig {
                    certify: true,
                    ..tral_defaults
                });
            circuit.set_explicit_ax_static_qr(
                preset == Preset::Ax
                    && reduced_mode == ReducedMode::On
                    && config.reduced_newton
                    && config.tral.is_none(),
            );
            // The CLI extracts UIC before parsing the solver deck. A time-zero
            // restart still needs its first-step policy, just like a fresh worker.
            config.uic = deck.uic;
            config.osdi_workers = solver_workers;
            // Checkpoints already mark an unobserved prefix as incomplete.
            config.observe_trajectory_hash = profile
                || crate::outcome::json()
                || verify
                || cache_dir.is_some()
                || flags.contains_key("--flight-record");
            if let Some(request) = &deck.info {
                // AX can fold both the devices and the extraction. Preserve
                // the main simulation and inspect the original physical pins.
                let load = |extracted| -> Result<LoadedDeck> {
                    let mut reference =
                        crate::analysis::info::reference(&flags, point, true, extracted)?;
                    solver.configure_deck(&mut reference, &flags)?;
                    reference.negative_cap_clamp = cap_clamp.bound;
                    Ok(reference)
                };
                let full = (fold || pruned).then(|| load(true)).transpose()?;
                let schematic = (request.kind == crate::analysis::info::Kind::Captab
                    && flags.contains_key("--parasitics"))
                .then(|| load(false))
                .transpose()?;
                let worker = match &full {
                    Some(d) => {
                        let mut builder = d.builder()?;
                        stamp_cmin(&mut builder, flags.get("--cmin"))?;
                        d.finish_circuit(builder)?
                    }
                    None => circuit.worker_clone()?,
                };
                let report = crate::analysis::info::transient(
                    full.as_ref().unwrap_or(&deck),
                    point,
                    request,
                    worker,
                    config.clone(),
                    stop,
                    schematic.as_ref(),
                )?;
                if let Some(out) = &mut info_report {
                    out.merge(report)?;
                } else {
                    info_report = Some(report);
                }
            }
            deck.plan_floats(
                &mut circuit,
                crate::cards::Analysis::Tran,
                &flags,
                requests.iter(),
            )?;
            let cold_worker = verify_cold
                .then(|| circuit.worker_clone().map(|c| (c, config.clone())))
                .transpose()?;
            let ladder_config = error_bars.as_ref().map(|_| config.clone());
            if ladder_config
                .as_ref()
                .is_some_and(|c| c.noise_fmax.is_some() || c.white_noise_seed.is_some())
            {
                return Err(
                    crate::Exit::Usage.error("--error-bars requires transient noise to be off")
                );
            }
            // Only the main simulation records. The infotimes, ladder and cold
            // workers above copied the configuration without a path.
            // Opening a trace truncates it. During a restart leave any old
            // trace intact until the image and measurement context are valid.
            let staged_trace = if flags.contains_key("--restart") {
                flight
                    .as_ref()
                    .map(|path| -> Result<_> {
                        let stage =
                            Scratch::in_dir(path.parent().ok_or("missing trace directory")?)
                                .map_err(crate::outcome::output)?;
                        config.flight_record_path = Some(stage.0.join("trace"));
                        Ok((stage, path))
                    })
                    .transpose()?
            } else {
                config.flight_record_path = flight.clone();
                None
            };
            let resistances = deck.resistances(&circuit)?;
            if point == 0 {
                if let Some(start) = load_start {
                    writeln!(
                        io::stderr(),
                        "profile deck_s={:.9}",
                        start.elapsed().as_secs_f64()
                    )?;
                }
            }
            crate::outcome::phase(crate::Exit::Exec);
            let mut failure = forensics::Outputs::new(
                forensics_path.clone(),
                failure_path.clone(),
                solver_workers,
            );
            let ((mut sim, saved), initialization) = timed(profile, "initialization", || {
                // The solver opens the trace inside initialization and reports
                // creation failures as protocol errors, including on restart.
                let init_error = |err: Box<dyn std::error::Error>| match err.downcast_ref() {
                    Some(zams_api::AmsError::ProtocolViolation(msg))
                        if msg.starts_with("flight record: ") =>
                    {
                        crate::outcome::output(err)
                    }
                    _ if flags.contains_key("--restart") => crate::outcome::input(err),
                    _ => err,
                };
                if let Some(path) = flags.get("--restart") {
                    let path = Path::new(path);
                    let (mut sim, context) =
                        deck.restart(circuit, config, path).map_err(init_error)?;
                    // A legacy image can restore a different row layout.
                    // Bind the requested labels to the validated state.
                    (nodes, devices, device_columns, transforms, live_pins) =
                        bind_outputs(&deck, &sim.circuit)?;
                    if let Some(output) = &failure {
                        output.observe(&mut sim.circuit);
                    }
                    Ok((sim, Some(context)))
                } else {
                    if let Some(output) = &failure {
                        output.observe(&mut circuit);
                    }
                    let method = deck.uic.then_some(config.method);
                    let sim = start_transient(&deck, circuit, config, &resistances)
                        .map_err(init_error)
                        .map_err(|e| match &failure {
                            Some(output) => output.failure(e, None, method),
                            None => e,
                        })?;
                    Ok((sim, None))
                }
            })?;
            if let Some(output) = &failure {
                output.success();
            }
            if profile {
                let uic = sim.circuit.uic_stats();
                if uic.u1_used + uic.u1_fallback > 0 {
                    writeln!(
                        io::stderr(),
                        "profile uic u1_used={} u1_fallback={} u1_factorizations={}",
                        uic.u1_used,
                        uic.u1_fallback,
                        uic.u1_factorizations
                    )?;
                }
                let dc = sim.circuit.dc_stats();
                let portfolio = dc
                    .portfolio_index
                    .map_or_else(|| "none".to_owned(), |i| i.to_string());
                let (factors, refactors) = sim.circuit.sparse_calls();
                writeln!(io::stderr(),
                "profile dc stage={} portfolio_index={portfolio} iterations={} gmin_steps={} cutbacks={} iters={} init_factors={factors} init_refactors={refactors}",
                dc.stage, dc.iterations, dc.steps.gmin, dc.steps.cutbacks, dc.iterations,
            )?;
            }
            // Initialization can disable TRAL for an individual sweep point.
            let tral_enabled = sim.config.tral.is_some();
            if requested_tral == Some(true) && !tral_enabled && !delay_notice_emitted {
                writeln!(
                    io::stderr(),
                    "--tral on requested, but delay history disables TRAL for this circuit"
                )?;
                delay_notice_emitted = true;
            }
            let solve_print_rows =
                !accepted_grid && !nodes.is_empty() && project_algebraic(&deck, &sim);
            let projection = if accepted_grid {
                Projection::Accepted
            } else if solve_print_rows {
                Projection::Writer
            } else {
                measurement_projection(&deck, &sim)
            };
            let recording_wave = recording.is_some() || plot.is_some();
            let identity;
            let mut cache = if let Some(root) = cache_dir.as_deref() {
                let grid_suffix = if csv_initial { " initial" } else { "" };
                identity = format!(
                    "zams/sim/v4 {:?} {:?} {probes:?} {nodes:?} {coords:?} {accepted_grid} {recording_wave} {solve_print_rows} {:?}{grid_suffix}",
                    deck.tran, deck.tran_start, deck.measures
                );
                Some(RollingCache::new(
                    Path::new(root),
                    &deck,
                    identity.as_bytes(),
                    stop,
                    &sim,
                )?)
            } else {
                None
            };
            let mut measurements = crate::measure::start_deck(&deck, "tran", &sim.circuit)
                .map_err(crate::outcome::input_source)?;
            let terminals = devices
                .terminals()
                .chain(crate::measure::terminal_probes(&measurements))
                .collect::<Vec<_>>();
            sim.track_terminal_currents(&terminals)
                .map_err(crate::outcome::input)?;
            let width = 1 + 8 * (1 + probes.len());
            let mut rows = Vec::new();
            if let Some(cache) = &mut cache {
                rows = cache.resume(&mut sim, &deck, &four, &mut measurements, width)?;
            }
            let hit = cache.is_some() && sim.time > 0.;
            if hit {
                resistances.check(sim.time, &sim.x)?;
            } else if let Some(saved) = saved {
                if sim.time > stop {
                    return Err(crate::outcome::input("checkpoint is after tstop"));
                }
                resistances.check(sim.time, &sim.x)?;
                for r in &four {
                    r.check_restart(sim.time).map_err(crate::outcome::input)?;
                }
                crate::measure::checkpoint::restore(&mut measurements, &saved)
                    .map_err(crate::outcome::input)?;
            } else {
                crate::measure::sample_at(&mut measurements, &sim.circuit, 0., &sim.x)?;
            }
            let mut pending = checkpoint::Pending::new(
                &deck,
                save_state.as_deref(),
                flags.get("--save-at").map(String::as_str),
                sim.time,
                stop,
            )
            .map_err(crate::outcome::input)?;
            pending.save(&sim, &measurements)?;
            if let Some(output) = &mut failure {
                output.accept(&sim, &deck, &measurements);
            }
            if let Some((stage, path)) = staged_trace {
                publish::replace_regular(&stage.0.join("trace"), path)
                    .map_err(crate::outcome::output)?;
            }
            let run_reference =
                |sim: &Simulator, lines: &[zams_solve::SpiceLine], times: &[(f64, bool)]| {
                    let hierarchy = crate::front::ReferenceHierarchy::new(lines)?;
                    let expressions = probes
                        .iter()
                        .zip(&nodes)
                        .map(|(probe, &(p, n))| {
                            if let Some((pos, neg)) = differential(probe) {
                                let a = Probe::Voltage(pos.into())
                                    .ngspice_expression(&deck, p, &hierarchy)?;
                                let b = Probe::Voltage(neg.into())
                                    .ngspice_expression(&deck, n, &hierarchy)?;
                                Ok(format!("({a}-{b})"))
                            } else {
                                probe.ngspice_expression(&deck, p, &hierarchy)
                            }
                        })
                        .collect::<Result<Vec<_>>>()?;
                    ng_waveform(&deck, sim, &cards, lines, &expressions, &flags, times)
                };
            let compare = |time: f64, values: &[f64], expected: &[f64]| -> Result<()> {
                for ((&value, &expected), probe) in values.iter().zip(expected).zip(&probes) {
                    let atol = match probe {
                        Probe::Voltage(_) => voltage_atol,
                        Probe::Current(_) => current_atol,
                        Probe::Device(label) if label.starts_with("i(") => current_atol,
                        Probe::Device(label) if label.ends_with("[p]") => power_atol,
                        Probe::Device(_) => voltage_atol,
                    };
                    if !expected.is_finite()
                        || (value - expected).abs() > atol + rtol * expected.abs()
                    {
                        return Err(format!("ngspice mismatch at {time:e} s: {probe} solver={value:e} ngspice={expected:e}").into());
                    }
                }
                Ok(())
            };
            // Adaptive endpoints are known only after the run. Keep their times for
            // ngspice breakpoints and spool the (potentially wide) rows beside the
            // staged recording. Print-grid verification can still stream directly.
            let mut times = Vec::new();
            let mut staged = None;
            let mut reference = None;
            if let Some(lines) = &reference_lines {
                writeln!(
                    io::stderr(),
                    "--verify-ngspice TMAX={:e} s",
                    sim.config.max_step
                )?;
                if accepted_grid {
                    let stage = recording
                        .as_ref()
                        .map(|(_, stage, _)| &stage.0)
                        .or(stage.as_ref())
                        .ok_or("missing waveform destination")?;
                    let path = stage.join("accepted");
                    staged = Some((io::BufWriter::new(fs::File::create(&path)?), path));
                } else {
                    reference = Some(run_reference(&sim, lines, &[])?);
                }
            }
            for output in &mut csv_outputs {
                output
                    .start_run(&labels, &coords)
                    .map_err(crate::outcome::output)?
            }
            let mut csv_started = false;
            if !verify_cold {
                if let Some(csv) = &mut csv {
                    csv.start_run(&labels, &coords)?;
                    csv_started = true;
                }
            }
            if let Some((writer, _, _)) = &mut recording {
                writer.start_run();
            }
            let mut wave_row = if record_temperature {
                vec![deck.wave_temperature()?.unwrap_or(27.)]
            } else {
                Vec::new()
            };
            let mut pending_raw = Vec::<f64>::new();
            let trajectory: Result<()> = (|| {
                let mut output = |row: &[f64], kind: SampleKind| -> Result<()> {
                    let incoming = kind == SampleKind::Incoming;
                    let time = row[coords.len()];
                    let values = &row[coords.len() + 1..];
                    for (probe, value) in probes.iter().zip(values) {
                        if !value.is_finite() {
                            return Err(format!("non-finite {probe} at {time:e} s").into());
                        }
                    }
                    if let Some(r) = &mut reference {
                        // ngspice starts UIC output at its first positive step.
                        // Keep our initial state in the recording even in this mode.
                        if time != 0. || !deck.uic {
                            compare(time, values, r.sample_side(time, incoming)?)?;
                        }
                    } else if let Some((file, _)) = &mut staged {
                        // Accepted rows at a discontinuity are emitted in order:
                        // incoming first, then the settled value at the same time.
                        if let Some((previous, side)) = times.last_mut() {
                            if *previous == time && time > 0. {
                                *side = true;
                            }
                        }
                        times.push((time, incoming));
                        for value in values {
                            file.write_all(&value.to_le_bytes())?;
                        }
                    }
                    if let Some(csv) = &mut csv {
                        if !csv_started {
                            csv.start_run(&labels, &coords)?;
                            csv_started = true;
                        }
                        csv.sample(&row[coords.len()..])?;
                    }
                    if let Some((writer, _, _)) = &mut recording {
                        let samples = if record_temperature {
                            wave_row.truncate(1);
                            wave_row.extend_from_slice(row);
                            &wave_row[..]
                        } else {
                            row
                        };
                        writer.row(samples).map_err(crate::outcome::output)?;
                    }
                    if let Some(plot) = &mut plot {
                        let sample = &row[coords.len()..];
                        if accepted_grid {
                            // Native waveforms retain both limits. SPICE3 readers
                            // need one settled value per accepted timestamp.
                            if pending_raw
                                .first()
                                .is_some_and(|&previous| previous != time)
                            {
                                plot.row(&pending_raw).map_err(crate::outcome::output)?;
                            }
                            pending_raw.clear();
                            pending_raw.extend_from_slice(sample);
                        } else {
                            plot.row(sample).map_err(crate::outcome::output)?;
                        }
                    }
                    recorded = true;
                    if accepted_grid || kind == SampleKind::Grid || (csv_initial && time == 0.) {
                        for output in &mut csv_outputs {
                            output
                                .sample(&row[coords.len()..])
                                .map_err(crate::outcome::output)?;
                        }
                    }
                    Ok(())
                };
                let device_row = |row: &mut [f64],
                                  c: &zams_solve::Circuit,
                                  time,
                                  x: &[f64],
                                  incoming|
                 -> Result<bool> {
                    let mut values = vec![0.; device_columns.len()];
                    devices.sample_transient(c, x, time, incoming, &mut values)?;
                    let mut changed = false;
                    for (&column, value) in device_columns.iter().zip(values) {
                        let slot = &mut row[coords.len() + 1 + column];
                        changed |= *slot != value;
                        *slot = value;
                    }
                    Ok(changed)
                };
                let endpoint = |row: &mut [f64],
                                time: f64,
                                state: &[f64],
                                circuit: Option<&zams_solve::Circuit>,
                                incoming|
                 -> Result<bool> {
                    let mut changed = row[coords.len()] != time;
                    row[coords.len()] = time;
                    for ((value, &(p, n)), law) in row[coords.len() + 1..]
                        .iter_mut()
                        .zip(&nodes)
                        .zip(&transforms)
                    {
                        let Some(law) = law else { continue };
                        let next = law.value(voltage_difference(state, (p, n)));
                        changed |= *value != next;
                        *value = next;
                    }
                    if live_pins {
                        changed |= device_row(
                            row,
                            circuit.ok_or("missing live circuit")?,
                            time,
                            state,
                            incoming,
                        )?;
                    }
                    Ok(changed)
                };
                let grid = PrintGrid::new(deck.tran_start, dt, stop);
                let cursor = || {
                    let mut row = vec![0.; coords.len() + 1 + probes.len()];
                    row[..coords.len()].copy_from_slice(&coords);
                    SampleCursor {
                        row,
                        index: grid.first_index(),
                        last_sample: None,
                    }
                };
                let mut actual = cursor();
                let output_rows = |rows: &[u8],
                                   row: &mut [f64],
                                   output: &mut dyn FnMut(&[f64], SampleKind) -> Result<()>|
                 -> Result<()> {
                    for record in rows.chunks_exact(width) {
                        for (value, bytes) in row[coords.len()..]
                            .iter_mut()
                            .zip(record[1..].as_chunks::<8>().0)
                        {
                            *value = f64::from_le_bytes(*bytes);
                        }
                        let kind = match record[0] {
                            0 => SampleKind::Grid,
                            1 => SampleKind::Incoming,
                            2 => SampleKind::OffGrid,
                            _ => return Err("invalid incremental sample kind".into()),
                        };
                        output(row, kind)?;
                    }
                    Ok(())
                };
                let capture = |rows: &mut Vec<u8>, row: &[f64], kind: SampleKind| -> Result<()> {
                    if (rows.len() + width) as u64 > MAX_PREFIX_BYTES {
                        return Err("incremental waveform exceeds 256 MiB".into());
                    }
                    rows.push(kind as u8);
                    for value in &row[coords.len()..] {
                        rows.extend(value.to_le_bytes());
                    }
                    Ok(())
                };
                // Manual restart emits only the suffix. Automatic resume replays
                // the saved rows, including both limits of a modulation jump.
                if hit && !verify_cold {
                    output_rows(&rows, &mut actual.row, &mut output)?;
                }
                let mut emit = |rows: &mut Vec<u8>, row: &[f64], kind| -> Result<()> {
                    if cache_dir.is_some() {
                        capture(rows, row, kind)?;
                    }
                    if !verify_cold {
                        output(row, kind)?;
                    }
                    Ok(())
                };
                let restart_time = flags.contains_key("--restart").then_some(sim.time);
                if hit || restart_time.is_some() {
                    actual.last_sample = Some(sim.time);
                }
                // Keep the initial state for interpolation, but record it only
                // when the output window starts at zero. Standalone queries
                // keep their requested print times, as used by zams check.
                let include_initial =
                    (accepted_grid || recording_wave || csv_initial) && deck.tran_start == 0.;
                if accepted_grid || include_initial {
                    // Initialization precedes a vertical PWL edge at zero.
                    endpoint(
                        &mut actual.row,
                        sim.time,
                        &sim.x,
                        Some(&sim.circuit),
                        sim.time == 0.,
                    )?;
                    if include_initial && actual.last_sample.is_none() {
                        emit(&mut rows, &actual.row, SampleKind::OffGrid)?;
                    }
                    actual.last_sample = Some(sim.time);
                }
                // Keep the preceding endpoint private until TSTART. Clip a
                // straddling chord in probe space just like .meas FIND AT,
                // without changing solver steps or merging limits at a jump.
                let emit_endpoint = |row: &mut [f64],
                                     time: f64,
                                     state: &[f64],
                                     source: Option<(&zams_solve::Circuit, bool)>,
                                     kind: SampleKind,
                                     emit: &mut dyn FnMut(&[f64], SampleKind) -> Result<()>|
                 -> Result<()> {
                    let start = deck.tran_start;
                    let previous = row[coords.len()];
                    let cut =
                        (accepted_grid && previous < start && start < time).then(|| row.to_vec());
                    let changed = endpoint(
                        row,
                        time,
                        state,
                        source.map(|(c, _)| c),
                        source.is_some_and(|(_, incoming)| incoming),
                    )?;
                    if let Some(mut cut) = cut {
                        cut[coords.len()] = start;
                        let first = coords.len() + 1;
                        for (value, &next) in cut[first..].iter_mut().zip(&row[first..]) {
                            *value = crate::probe_core::crossing_coordinate(
                                *value, next, previous, time, start,
                            );
                        }
                        emit(&cut, SampleKind::OffGrid)?;
                    }
                    if !accepted_grid || (changed && time >= start) {
                        emit(row, kind)?;
                    }
                    Ok(())
                };
                let jumps =
                    prepare_transient(&mut sim, &deck, &resistances).map_err(
                        |e| match &failure {
                            Some(output) => output.failure(e, Some(&sim), Some(sim.config.method)),
                            None => e,
                        },
                    )?;
                let four_initial = (!four.is_empty()).then(|| sim.snapshot()).transpose()?;
                let print_time = |index, sim: &Simulator| grid.time(index, &sim.config, &jumps);
                let print_stop = grid.end(&sim.config);
                if !accepted_grid && sim.time == print_stop && print_stop < stop {
                    endpoint(&mut actual.row, stop, &sim.x, Some(&sim.circuit), false)?;
                    emit(&mut rows, &actual.row, SampleKind::Grid)?;
                    actual.last_sample = Some(stop);
                }
                if !accepted_grid && sim.time > 0. && sim.time >= print_time(actual.index, &sim) {
                    // Locate the first unprinted point using the writer's exact arithmetic.
                    let (mut lo, mut hi) = (actual.index, u64::MAX);
                    while lo < hi {
                        let m = lo + (hi - lo) / 2;
                        if print_time(m, &sim) <= sim.time {
                            lo = m + 1;
                        } else {
                            hi = m;
                        }
                    }
                    actual.index = lo;
                }
                let mut sample = |sim: &Simulator,
                                  step: &zams_solve::DenseStep,
                                  landing: Landing,
                                  readings: &mut [crate::measure::Reading],
                                  cursor: &mut SampleCursor,
                                  emit: &mut dyn FnMut(&[f64], SampleKind) -> Result<()>|
                 -> Result<()> {
                    let SampleCursor {
                        row,
                        index,
                        last_sample,
                    } = cursor;
                    if accepted_grid {
                        for (time, state) in crate::measure::accepted_samples(step, sim) {
                            // At a source corner step.first can be a new current
                            // at the cut itself. A manual restart excludes both
                            // limits there. Before TSTART keep the outgoing
                            // value for clipping the first recorded chord.
                            if restart_time == Some(time) && time >= deck.tran_start {
                                continue;
                            }
                            let incoming = time == step.end && std::ptr::eq(state, &*step.last);
                            let kind = if landing == Landing::ModulationJump && incoming {
                                SampleKind::Incoming
                            } else {
                                SampleKind::Grid
                            };
                            emit_endpoint(
                                row,
                                time,
                                state,
                                Some((&sim.circuit, incoming)),
                                kind,
                                emit,
                            )?;
                        }
                        *last_sample = Some(step.end);
                        return Ok(());
                    }
                    let mut peaks = solve_print_rows
                        .then(|| Peaks::start(readings, step, &sim.circuit))
                        .transpose()?;
                    // CSV is a point query on the requested grid. Wave files
                    // also describe the segments between those points.
                    let record_jump = recording_wave
                        && landing == Landing::ModulationJump
                        && step.end >= deck.tran_start
                        && nodes.iter().any(|&(p, n)| {
                            voltage_difference(&step.last, (p, n))
                                != voltage_difference(&sim.x, (p, n))
                        });
                    while *last_sample != Some(stop) {
                        let (time, label) = grid.sample(*index, &sim.config, &jumps);
                        if record_jump && time >= step.end {
                            endpoint(row, step.end, &step.last, Some(&sim.circuit), true)?;
                            emit(row, SampleKind::Incoming)?;
                            endpoint(row, step.end, &sim.x, Some(&sim.circuit), false)?;
                            *last_sample = Some(step.end);
                            // The right limit replaces a coincident print sample.
                            if time == step.end {
                                emit(row, SampleKind::Grid)?;
                                *index += 1;
                            } else {
                                emit(row, SampleKind::OffGrid)?;
                            }
                            break;
                        }
                        if time > step.end {
                            break;
                        }
                        let sample = PrintSample::at(
                            sim,
                            step,
                            time,
                            landing == Landing::ModulationJump,
                            solve_print_rows.then_some(&resistances),
                        )?;
                        if let (Some(peaks), PrintSample::State(state)) = (&mut peaks, &sample) {
                            if time != step.end {
                                peaks.sample(&sim.circuit, time, state)?;
                            }
                        }
                        row[coords.len()] = label;
                        sample.sample_drives(&mut drives);
                        let read = |node| sample.node(node, drives.get(node));
                        for ((value, &(p, n)), law) in row[coords.len() + 1..]
                            .iter_mut()
                            .zip(&nodes)
                            .zip(&transforms)
                        {
                            if let Some(law) = law {
                                *value = law.value(read(p) - read(n));
                            }
                        }
                        if live_pins {
                            let state = if devices.only_tracked_pins() {
                                Vec::new()
                            } else {
                                (0..sim.x.len())
                                    .map(|i| read(zams_solve::Node(i)))
                                    .collect()
                            };
                            device_row(row, &sim.circuit, time, &state, false)?;
                        }
                        emit(row, SampleKind::Grid)?;
                        *last_sample = Some(label);
                        if label == stop {
                            break;
                        }
                        *index += 1;
                    }
                    if let Some(peaks) = peaks {
                        peaks.finish(step, sim)?;
                    }
                    Ok(())
                };
                let export_counters = flags.contains_key("--phase-counters");
                let initial_lu = (json.is_some()
                    && sim.config.sparse_lu_mode == SparseLuMode::StaleLuGmres)
                    .then(|| sim.circuit.sparse_lu_stats());
                let initial_counts = (profile || export_counters).then(|| {
                    (
                        TransientStart::capture(&sim),
                        sim.stats.accepted,
                        sim.stats.rejected,
                        sim.stats.rejection_reasons,
                    )
                });
                let start_time = sim.time;
                let mut previous_time = start_time;
                let (mut dt_min, mut dt_max, mut lte_peak) = (f64::INFINITY, 0_f64, 0_f64);
                let mut dt_hit_max_step = 0_u64;
                let solve = |sim: &mut Simulator| {
                    if let Some(clock) = clock {
                        let output = windows::Output {
                            grid: &grid,
                            accepted: accepted_grid,
                            probes: !nodes.is_empty(),
                            live: profile
                                || live_pins
                                || measurements
                                    .iter()
                                    .any(crate::measure::Reading::needs_circuit)
                                || export_counters
                                || initial_lu.is_some()
                                || !four.is_empty()
                                || !jumps.is_empty()
                                || !resistances.is_empty()
                                || has_drives
                                || !matches!(projection, Projection::Accepted),
                            verbose,
                        };
                        output.advance(sim, clock, &deck, &mut measurements, |time, state| {
                            emit_endpoint(
                                &mut actual.row,
                                time,
                                state,
                                None,
                                SampleKind::Grid,
                                &mut |row, kind| emit(&mut rows, row, kind),
                            )?;
                            actual.last_sample = Some(time);
                            actual.index += 1;
                            Ok(())
                        })?;
                    }
                    advance_with_projection(
                        sim,
                        &projection,
                        stop,
                        &jumps,
                        &resistances,
                        &mut measurements,
                        |sim, step, measurements, landing| {
                            for r in &mut four {
                                r.observe(step);
                            }
                            if landing != Landing::Replay && profile {
                                // A modulation landing can replace the observed
                                // dense segment with the tail of a replay.
                                let h = sim.time - previous_time;
                                dt_hit_max_step += u64::from(hit_max_step(
                                    previous_time,
                                    sim.time,
                                    sim.config.max_step,
                                ));
                                previous_time = sim.time;
                                dt_min = dt_min.min(h);
                                dt_max = dt_max.max(h);
                                lte_peak = lte_peak.max(sim.stats.last_lte);
                            }
                            sample(
                                sim,
                                step,
                                landing,
                                measurements,
                                &mut actual,
                                &mut |row, kind| emit(&mut rows, row, kind),
                            )?;
                            if landing != Landing::Replay {
                                pending.save(sim, measurements)?;
                                if let Some(output) = &mut failure {
                                    output.accept(sim, &deck, measurements);
                                }
                            }
                            if let Some(cache) = cache.as_mut().filter(|_| !verify_cold) {
                                cache.observe(sim, landing, measurements, &four, &rows)?;
                            }
                            Ok(())
                        },
                    )
                };
                let ((), transient) =
                    timed(profile, "transient", || sim.with_mx_defect_governor(solve)).map_err(
                        |e| match &failure {
                            Some(output) => output.failure(e, Some(&sim), Some(sim.config.method)),
                            None => e,
                        },
                    )?;
                let SampleCursor {
                    mut row,
                    last_sample,
                    ..
                } = actual;
                if let Some((circuit, config)) = cold_worker {
                    let mut cold = start_transient(&deck, circuit, config, &resistances)?;
                    let mut readings = crate::measure::start_deck(&deck, "tran", &cold.circuit)?;
                    cold.track_terminal_currents(&terminals)?;
                    crate::measure::sample_at(&mut readings, &cold.circuit, 0., &cold.x)?;
                    // Publish only from this independent run when verifying. A bad
                    // restored sample or solver state must never seed later entries.
                    let mut compared = 0;
                    let mut buffer = Vec::with_capacity(width);
                    let mut compare_row =
                        |compared: &mut usize, row: &[f64], kind: SampleKind| -> Result<()> {
                            buffer.clear();
                            capture(&mut buffer, row, kind)?;
                            if !rows[*compared..].starts_with(&buffer) {
                                return Err(COLD_MISMATCH.into());
                            }
                            *compared += width;
                            Ok(())
                        };
                    let mut expected = cursor();
                    if include_initial {
                        endpoint(
                            &mut expected.row,
                            cold.time,
                            &cold.x,
                            Some(&cold.circuit),
                            cold.time == 0.,
                        )?;
                        compare_row(&mut compared, &expected.row, SampleKind::OffGrid)?;
                    }
                    let cold_jumps = prepare_transient(&mut cold, &deck, &resistances)?;
                    cold.with_mx_defect_governor(|cold| {
                        advance_with_projection(
                            cold,
                            &projection,
                            stop,
                            &cold_jumps,
                            &resistances,
                            &mut readings,
                            |sim, step, readings, landing| {
                                sample(
                                    sim,
                                    step,
                                    landing,
                                    readings,
                                    &mut expected,
                                    &mut |row, kind| compare_row(&mut compared, row, kind),
                                )?;
                                if let Some(cache) = &mut cache {
                                    cache.observe(
                                        sim,
                                        landing,
                                        readings,
                                        &four,
                                        &rows[..compared],
                                    )?;
                                }
                                Ok(())
                            },
                        )
                    })?;
                    if compared != rows.len()
                        || verify_cold_equivalence(&cold, &sim).is_err()
                        || crate::measure::checkpoint::encode(&readings)?
                            != crate::measure::checkpoint::encode(&measurements)?
                    {
                        return Err(COLD_MISMATCH.into());
                    }
                    output_rows(&rows, &mut row, &mut output)?;
                }
                if profile {
                    let r = sim.ringing_profile();
                    writeln!(io::stderr(),
                "profile ringing suspects={} probe_pairs={} direct_retries={} damps={} gear_lte_rejects={} trap_lte_rejects={}",
                r.suspects, r.probe_pairs, r.direct_retries, r.damps, r.gear_lte_rejects, r.trap_lte_rejects,
            )?;
                    writeln!(io::stderr(),
                "profile ringing_reasons ring_high_lte_only={} ring_significant_crossing={} ring_charge_defect={} ring_crossing_and_defect={} ring_diffusion={} ring_first_after_gear={} ring_repeat_same_row={} ring_retry_h_ratio={} ring_retry_newton_iters={} ring_retry_refactors={} predicted_gear={} ring_seeded={}",
                r.ring_high_lte_only, r.ring_significant_crossing, r.ring_charge_defect,
                r.ring_crossing_and_defect, r.ring_diffusion, r.ring_first_after_gear,
                r.ring_repeat_same_row, r.ring_retry_h_ratio_sum / r.ring_gear_retries.max(1) as f64,
                r.ring_retry_newton_iters, r.ring_retry_refactors, r.predicted_gear, r.ring_seeded,
            )?;
                    if preset.mx_defaults() {
                        let [le1, to4, to16, to64, gt64] = r.ring_arrivals;
                        writeln!(io::stderr(),
                    "profile mx_crossings ring_arrival_le1={le1} ring_arrival_1_4={to4} ring_arrival_4_16={to16} ring_arrival_16_64={to64} ring_arrival_gt64={gt64} ring_soft_damps={}",
                    r.ring_soft_damps,
                )?;
                    }
                }
                let mut diagnostics = String::new();
                if let Some(start) = initial_lu {
                    let end = sim.circuit.sparse_lu_stats();
                    write!(
                        diagnostics,
                        r#","sparse_lu_mode":"stale-lu-gmres","gmres_hits":{},"gmres_iters":{},"gmres_fallbacks":{},"factor_calls":{}"#,
                        end.gmres_hits.saturating_sub(start.gmres_hits),
                        end.gmres_iters.saturating_sub(start.gmres_iters),
                        end.gmres_fallbacks.saturating_sub(start.gmres_fallbacks),
                        end.factor_calls.saturating_sub(start.factor_calls),
                    )?;
                }
                if let Some(cache) = cache {
                    if cache.saved > 0 {
                        cache.candidates()?;
                    }
                    let saved = cache.saved;
                    let verified = if verify_cold { "true" } else { "null" };
                    writeln!(io::stderr(), "incremental cache_hit={hit} prefix_time={start_time:e} checkpoints_saved={saved} verify_cold_0_ulp={verified}")?;
                    write!(
                        diagnostics,
                        r#","cache_hit":{hit},"prefix_time":{start_time:e},"checkpoints_saved":{saved},"verify_cold_0_ulp":{verified}"#
                    )?;
                }
                if let Some((init, accepted, rejected, initial_reasons)) = initial_counts {
                    let counts = init.counts(&sim);
                    if export_counters {
                        if json.is_some() {
                            write!(diagnostics, r#","phase_counters":{}"#, counts.json())?;
                        } else {
                            writeln!(io::stderr(), "phase_counters={}", counts.stderr_json())?;
                        }
                    }
                    if let Some(elapsed) = transient {
                        timings.solve = initialization.unwrap_or_default() + elapsed;
                        let record = timings.json();
                        writeln!(io::stderr(), "startup_timings={record}")?;
                        if json.is_some() {
                            write!(diagnostics, r#","startup_timings":{record}"#)?;
                        }
                        // Native backends publish their own in_c_bypass_hits and
                        // in_c_cutoff_hits on the timing read when available.
                        let stats = sim.circuit.newton_timing();
                        if preset.v_bypass() != 0. {
                            writeln!(
                                io::stderr(),
                                "profile requested_v_bypass={:e}",
                                preset.v_bypass()
                            )?;
                        }
                        let latency = sim.tral_stats();
                        if preset == Preset::Vx {
                            writeln!(
                                io::stderr(),
                                "profile vx dormant_evals={} wake_events={}",
                                latency.latent_hits,
                                latency.wake_events
                            )?;
                        }
                        let reduced = if sim.config.reduced_newton {
                            " reduced_newton=true"
                        } else {
                            ""
                        };
                        writeln!(io::stderr(),
                    "profile solver step_ladder={} chord_depth={} tral_enabled={tral_enabled} tral_certify={} condensed_rows={} condense_fallbacks={} certify_evals={} defect_wakes={}{reduced}",
                    if sim.config.step_ladder_policy == zams_solve::StepLadder::Sqrt2 {
                        "sqrt2"
                    } else if sim.config.step_ladder { "true" } else { "false" },
                    sim.config.chord_depth,
                    sim.config.tral.is_some_and(|t| t.certify),
                    stats.condensed_rows,
                    stats.condense_fallbacks,
                    latency.certify_evals,
                    latency.defect_wakes,
                )?;
                        if stats.condense_reduce_time > Duration::ZERO
                            || stats.condense_expand_time > Duration::ZERO
                        {
                            writeln!(
                                io::stderr(),
                                "profile schur reduce_s={:.9} expand_s={:.9}",
                                stats.condense_reduce_time.as_secs_f64(),
                                stats.condense_expand_time.as_secs_f64(),
                            )?;
                        }
                        writeln!(io::stderr(),
                    "profile accepted={} rejected={} newton_iterations={} osdi_residual_passes={} chord_solves={} sparse_factors={} sparse_refactors={}",
                    sim.stats.accepted - accepted,
                    sim.stats.rejected - rejected,
                    counts.newton_iterations,
                    stats.osdi_residual_evals - init.residuals,
                    stats.chord_solves - init.chords,
                    counts.lu_factorizations,
                    counts.lu_refactorizations,
                )?;
                        // Match the rejected count above even when resuming a checkpoint.
                        let mut reasons = sim.stats.rejection_reasons;
                        reasons.newton -= initial_reasons.newton;
                        reasons.lte -= initial_reasons.lte;
                        reasons.bound_step -= initial_reasons.bound_step;
                        reasons.ringing -= initial_reasons.ringing;
                        reasons.other -= initial_reasons.other;
                        writeln!(io::stderr(), "profile rejection_reasons {reasons}")?;
                        let steps = sim.stats.accepted - accepted;
                        let dt_mean = (sim.time - start_time) / steps.max(1) as f64;
                        writeln!(io::stderr(),
                    "profile dt_min={:.6e} dt_mean={dt_mean:.6e} dt_max={dt_max:.6e} max_step={:.6e} dt_hit_max_step={dt_hit_max_step} lte_peak={lte_peak:.6e} lte_rejected={} damping_steps={} reltol={:e} method={:?} errpreset={:?}",
                    dt_min.min(dt_max), sim.config.max_step, reasons.lte, sim.stats.damping_steps - init.damping, sim.config.rtol,
                    sim.config.method, sim.config.errpreset,
                )?;
                        let digest = sim.trajectory_digest().map_or_else(
                            || "unavailable".to_owned(),
                            |hash| format!("{hash:016x}"),
                        );
                        writeln!(
                            io::stderr(),
                            "sim threads={solver_workers} transient_s={:.9} trajectory_hash={digest}",
                            elapsed.as_secs_f64()
                        )?;
                    }
                }
                let t_last = verify_endpoint(last_sample, stop)?;

                if let (Some((mut file, path)), Some(lines)) = (staged, &reference_lines) {
                    file.flush()?;
                    drop(file);
                    let mut reader = io::BufReader::new(fs::File::open(path)?);
                    let mut reference = run_reference(&sim, lines, &times)?;
                    let values = &mut row[coords.len() + 1..];
                    for (time, incoming) in times {
                        for value in &mut *values {
                            let mut bytes = [0; 8];
                            reader.read_exact(&mut bytes)?;
                            *value = f64::from_le_bytes(bytes);
                        }
                        compare(time, values, reference.sample_side(time, incoming)?)?;
                    }
                }
                let stats = sim.tral_stats();
                let latent_hits = stats.latent_hits;
                let active_evals = stats.active_evals;
                let mut outcomes = crate::measure::Measurements::default();
                outcomes.record(&measurements);
                outcomes.report(io::stderr().lock())?;
                for reason in outcomes.diagnostics() {
                    if crate::outcome::json() {
                        let message = crate::result_envelope::measurement_diagnostic(
                            point,
                            &deck.coordinates,
                            reason,
                        );
                        crate::outcome::report().record(crate::Exit::Inconclusive, &message);
                    } else {
                        unresolved = true;
                    }
                }
                let measures = outcomes.fields();
                let mut spectra = Vec::new();
                if let Some(initial) = four_initial {
                    for r in four {
                        let s = sim.with_mx_defect_governor(|sim| r.finish(sim, &initial))?;
                        if let Some(result) = s.report(json.is_some())? {
                            spectra.push(result);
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
                    if crate::outcome::json() {
                        let policy = append_run_policy(
                            &mut metadata,
                            &sim,
                            solver.customized,
                            stats_pruned,
                        )?;
                        crate::outcome::report().observe(Some(policy), determinism(&sim));
                    }
                    append_ordering(&mut metadata, &sim);
                    if let Some((resolved, soa)) = &assertion {
                        write!(
                            metadata,
                            r#","assertion_failure":{{"resolved":{resolved},"soa":{soa}}}"#
                        )?;
                    }
                    if let Some(fmax) = sim.config.noise_fmax {
                        let source = if deck.auto_noise_fmax(&flags) {
                            "auto"
                        } else {
                            "explicit"
                        };
                        let floor = sim
                            .config
                            .noise_fmin
                            .map(|hz| format!(r#","fmin_hz":{hz}"#))
                            .unwrap_or_default();
                        write!(
                            metadata,
                            r#","trannoise":{{"flicker":{flicker},"fmax_hz":{fmax}{floor},"seed":{},"scale":{}}},"noise_fmax_source":"{source}","cell_limited_steps":{}"#,
                            sim.config.white_noise_seed.unwrap(),
                            sim.config.noise_scale,
                            sim.stats.cell_limited_steps
                        )?;
                    }
                    if let Some((n, count)) = noise_ticer {
                        write!(
                            metadata,
                            r#","ticer":{{"reduction_count":{count},"noise_guard":"{}","noise_f_cut":{},"protected_temperature":{},"protected_noise":{},"protected_disabled":{},"protected_flicker":{},"protected_nominal":{},"rejected_clamps":{}}}"#,
                            n.noise_guard,
                            n.noise_f_cut,
                            n.protected_temperature,
                            n.protected_noise,
                            n.protected_disabled,
                            n.protected_flicker,
                            n.protected_nominal,
                            n.rejected_clamps
                        )?;
                    }
                    let schema = if axes.is_empty() {
                        crate::JSON_V1_PREFIX
                    } else {
                        ""
                    };
                    reports.push(format!(
                "{{{schema}\"tstop\":{stop:e},\"t_last\":{t_last:e},\"tral_enabled\":{tral_enabled},\"latent_hits\":{latent_hits},\"active_evals\":{active_evals}{metadata}{diagnostics}{measures}{four}}}"
            ));
                }
                if verbose {
                    writeln!(io::stderr(), "sim tstop={stop:e} t_last={t_last:e} tral_enabled={tral_enabled} latent_hits={latent_hits} active_evals={active_evals}")?;
                }
                Ok(())
            })();
            if let Some(path) = flight {
                sim.finish_flight_record();
                let warning = sim.flight_record_warning();
                if let Some(message) = warning.filter(|_| crate::outcome::json()) {
                    crate::outcome::report().diagnostic_at(
                        "FLIGHT_RECORD_INCOMPLETE",
                        "warning",
                        crate::outcome::Located {
                            file: Some(&path),
                            ..Default::default()
                        },
                        message,
                    );
                }
                crate::outcome::artifact(&path, &path, trajectory.is_ok() && warning.is_none())
                    .map_err(crate::outcome::output)?;
            }
            if let Some(mut plot) = plot {
                if !pending_raw.is_empty() {
                    plot.row(&pending_raw).map_err(crate::outcome::output)?;
                }
                plot.finish().map_err(crate::outcome::output)?;
            }
            trajectory?;
            if let (Some(bars), Some(config)) = (&error_bars, &ladder_config) {
                let index = (!axes.is_empty()).then_some(point);
                let entries = bars.grade(
                    &mut deck,
                    config,
                    flags.get("--cmin"),
                    stop,
                    accepted_grid,
                    index,
                )?;
                if let Some(report) = reports.last_mut().filter(|_| json.is_some()) {
                    // Append to the object that this point just completed.
                    report.truncate(report.len() - 1);
                    write!(report, r#","error_bars":[{entries}]}}"#)?;
                }
            }
        }
        Ok(())
    })();
    let complete = execution.is_ok();
    let error = execution.err().map(|mut e| {
        // A point may still fail while finalizing its plots or error bars.
        reports.truncate(current_point);
        // Keep the source and time available to the JSON diagnostic.
        if let Some(zams_api::AmsError::ComparatorChatter { details, .. }) = e.downcast_mut() {
            if !axes.is_empty() {
                write!(details, "\nsweep {current_point} {{{coordinate_json}}}").unwrap();
            }
            return e;
        }
        let exit = crate::outcome::classify(e.as_ref());
        // Preserve structured model diagnostics across the output phase.
        if e.is::<crate::outcome::CodedError>() {
            if axes.is_empty() {
                e
            } else {
                crate::outcome::context(format!("sweep {current_point} {{{coordinate_json}}}"), e)
            }
        } else if axes.is_empty() {
            exit.error(e)
        } else {
            exit.error(format!("sweep {current_point} {{{coordinate_json}}}: {e}"))
        }
    });
    crate::outcome::phase(crate::Exit::Output);
    if let Some(csv) = csv {
        csv.out.flush()?;
    }
    if complete
        || (recorded
            && !verify_cold
            && error
                .as_ref()
                .is_some_and(|e| crate::outcome::classify(e.as_ref()) == crate::Exit::Exec))
    {
        if let Some((writer, stage, path)) = recording {
            writer.finish()?;
            publish::replace_regular(&stage.0.join("wave"), &path)?;
            crate::outcome::artifact(&path, &path, complete)?;
        }
        raw.extend(csv_files);
        raw::Destination::publish_prefix(raw, complete)?;
    }
    if let (true, Some(path), Some(report)) = (complete, info_path, info_report) {
        let stage = Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
        let file = stage.0.join("info.json");
        report.write(fs::File::create(&file)?)?;
        publish::replace_regular(&file, &path)?;
    }
    if json.is_some() && !reports.is_empty() {
        let report = if axes.is_empty() {
            format!("{}\n", reports[0])
        } else {
            format!(
                "{{{}\"runs\":[{}]}}\n",
                crate::JSON_V1_PREFIX,
                reports.join(",")
            )
        };
        if let Some(dest) = stats_output {
            fs::write(dest, report)?;
        } else {
            result.write_all(report.as_bytes())?;
            result.flush()?;
        }
    }
    if let Some(err) = error {
        return Err(err);
    }
    crate::measure::status(unresolved)?;
    options.finish("sim")
}

pub(super) fn write_csv_header(out: &mut impl Write, labels: &[String]) -> io::Result<()> {
    for (i, label) in labels.iter().enumerate() {
        if i != 0 {
            out.write_all(b",")?;
        }
        if label.contains([',', '"', '\r', '\n']) {
            write!(out, "\"{}\"", label.replace('"', "\"\""))?;
        } else {
            out.write_all(label.as_bytes())?;
        }
    }
    out.write_all(b"\n")
}

struct TransientCsv<W> {
    out: W,
    line: String,
    prefix_len: usize,
    wrote_header: bool,
}

impl<W: Write> TransientCsv<W> {
    fn new(out: W) -> Self {
        Self {
            out,
            line: String::new(),
            prefix_len: 0,
            wrote_header: false,
        }
    }

    fn start_run(&mut self, labels: &[String], coords: &[f64]) -> io::Result<()> {
        if !self.wrote_header {
            write_csv_header(&mut self.out, labels)?;
            self.wrote_header = true;
        }
        // Sweep coordinates are identical for every sample in this run.
        self.line.clear();
        append_csv_fields(&mut self.line, coords);
        self.prefix_len = self.line.len();
        Ok(())
    }

    fn sample(&mut self, values: &[f64]) -> io::Result<()> {
        self.line.truncate(self.prefix_len);
        append_csv_fields(&mut self.line, values);
        self.line.push('\n');
        self.out.write_all(self.line.as_bytes())
    }
}

// Common voltages and time coordinates fit an exact fixed-width conversion.
// With 53 significand bits, m * 5^k fits in u128 through k = 32. The
// remaining power of two gives one round-to-nearest-even operation. Leave
// exceptional values and exponents outside this window to the formatter.
fn append_scientific(line: &mut String, value: f64) {
    const POW5: [u128; 33] = {
        let mut a = [1; 33];
        let mut i = 1;
        while i < a.len() {
            a[i] = a[i - 1] * 5;
            i += 1;
        }
        a
    };
    let bits = value.abs().to_bits();
    let e = (bits >> 52) as i32 - 1023;
    if !(-49..=48).contains(&e) {
        write!(line, "{value:.17e}").unwrap();
        return;
    }
    let m = (bits & ((1 << 52) - 1)) | (1 << 52);
    // floor(e log10(2)) for this exponent range. The significand
    // can lift the decimal exponent by one.
    let mut exp = (e * 78913) >> 18;
    let scaled = |exp: i32| {
        let k = 17 - exp;
        (u128::from(m) * POW5[k as usize], 52 - e - k)
    };
    let (mut num, mut shift) = scaled(exp);
    if num >> shift >= 1_000_000_000_000_000_000 {
        exp += 1;
        (num, shift) = scaled(exp);
    }
    let high = (num >> shift) as u64;
    let half = 1u128 << (shift - 1);
    let low = num & (2 * half - 1);
    let mut digits = high + u64::from(low > half || (low == half && high & 1 == 1));
    if digits == 1_000_000_000_000_000_000 {
        digits /= 10;
        exp += 1;
    }
    let mut out = [b'0'; 23];
    for d in out[2..19].iter_mut().rev() {
        *d += (digits % 10) as u8;
        digits /= 10;
    }
    out[0] += digits as u8;
    out[1] = b'.';
    out[19] = b'e';
    let mut n = 20;
    if exp < 0 {
        out[n] = b'-';
        n += 1;
        exp = -exp;
    }
    if exp >= 10 {
        out[n] = b'1';
        n += 1;
        exp -= 10;
    }
    out[n] += exp as u8;
    if value.is_sign_negative() {
        line.push('-');
    }
    line.push_str(std::str::from_utf8(&out[..=n]).unwrap());
}

pub(super) fn append_csv_fields(line: &mut String, values: &[f64]) {
    for value in values {
        // The first field is always printed, even for a missing coordinate.
        if !line.is_empty() {
            line.push(',');
            if value.is_nan() {
                continue;
            }
        }
        append_scientific(line, *value);
    }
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
    let four = configure_measurements(deck, circuit, stop, &mut config)?;
    Ok((config, four))
}

pub(super) fn configure_measurements(
    deck: &LoadedDeck,
    circuit: &zams_solve::Circuit,
    stop: f64,
    config: &mut zams_solve::Config,
) -> Result<Vec<crate::four::Reading>> {
    if deck.measures.iter().any(|m| m.analysis == "tran") {
        limit_measurement_step(config, circuit);
        // Dense integration resolves the curvature of switch currents between
        // restarts. Trap controls a cubic local charge defect, but accumulated
        // charge error is second order. Target h ~ sqrt(rtol) for these pulses.
        if config.method == zams_solve::Method::SpiceTrap
            && config.trtol.is_none()
            && circuit.has_discrete_switches()
            && deck
                .measures
                .iter()
                .any(|m| m.analysis == "tran" && m.integrated_current().is_some())
        {
            config.trtol = Some(config.rtol.sqrt());
        }
    }
    deck.four
        .iter()
        .map(|r| {
            crate::four::Reading::start(
                r,
                crate::four::DEFAULT_HARMONICS,
                false,
                deck,
                stop,
                circuit,
                config,
            )
        })
        .collect()
}

#[derive(PartialEq, Clone, Copy)]
pub enum Landing {
    Regular,
    Replay,
    ModulationJump,
}

// One trace per sweep point, as in run.p0.zfr and run.p1.zfr. A single run
// writes exactly the requested file.
fn flight_record_path(path: &str, point: usize, points: usize) -> Result<std::path::PathBuf> {
    let path = Path::new(path);
    let stem = path
        .file_stem()
        .ok_or("--flight-record requires a file name")?;
    if points <= 1 {
        return Ok(path.into());
    }
    let mut name = stem.to_owned();
    name.push(format!(".p{point}"));
    if let Some(extension) = path.extension() {
        name.push(".");
        name.push(extension);
    }
    Ok(path.with_file_name(name))
}

pub fn start_transient(
    deck: &LoadedDeck,
    circuit: zams_solve::Circuit,
    mut config: zams_solve::Config,
    resistances: &crate::devices::resistance::Resistances,
) -> Result<Simulator> {
    config.uic = deck.uic;
    if !deck.uic {
        return resistances.start(circuit, config, vec![]);
    }

    // The circuit includes the per-element charge overrides. Project once,
    // before initializing hysteretic switches and transient histories.
    let sim = Simulator::new(circuit, config, vec![], false)?;
    if !sim.uic_warnings.is_empty() {
        // Batch, verification and sweep points share one command.
        // Report each instance and reason once, only on fresh starts.
        static NOTICES: std::sync::Mutex<std::collections::BTreeSet<String>> =
            std::sync::Mutex::new(std::collections::BTreeSet::new());
        let mut osdi_warnings = NOTICES.lock().unwrap();
        // The warning index follows assembly order. The displayed instance
        // number counts only OSDI cards, in declaration order.
        let mut ordinals = vec![None; deck.elements().len()];
        for (index, (slot, _)) in deck
            .elements()
            .iter()
            .enumerate()
            .filter(|(_, e)| crate::deck::osdi_instance(deck, e))
            .enumerate()
        {
            ordinals[slot] = Some(index);
        }
        let names: Vec<_> = deck
            .assembly_order()
            .into_iter()
            .filter_map(|(slot, e)| Some((ordinals[slot]?, e.name.as_str())))
            .collect();
        for &(index, message) in &sim.uic_warnings {
            let (index, name) = names.get(index).copied().unwrap_or((index, "unnamed"));
            let warning = format!("warning: OSDI {name} (instance {index}) {message}");
            if osdi_warnings.insert(warning.clone()) {
                writeln!(io::stderr(), "{warning}")?;
            }
        }
    }
    resistances.check(sim.time, &sim.x)?;
    Ok(sim)
}

pub fn prepare_transient(
    sim: &mut Simulator,
    deck: &LoadedDeck,
    resistances: &crate::devices::resistance::Resistances,
) -> Result<Vec<f64>> {
    // The initial measurement and accepted-grid row retain the clamped DC
    // bias. Prepare the release before the first dense step or Fourier replay.
    if sim.time == 0. && !deck.uic && !deck.ic.is_empty() {
        sim.release_initial_clamps()?;
        resistances.check(sim.time, &sim.x)?;
    }
    crate::measure::modulation_jumps(deck)
}

pub(super) fn measurement_projection(deck: &LoadedDeck, sim: &Simulator) -> Projection {
    deck.tran
        .filter(|_| {
            let curved = curved_waveforms(sim);
            deck.measures.iter().any(|m| m.needs_projection(curved))
                && can_project_algebraic(deck, sim)
        })
        .map_or(Projection::Accepted, |(dt, stop)| {
            Projection::Measurements(PrintGrid::new(deck.tran_start, dt, stop))
        })
}

pub fn advance(
    sim: &mut Simulator,
    deck: &LoadedDeck,
    stop: f64,
    jumps: &[f64],
    resistances: &crate::devices::resistance::Resistances,
    readings: &mut [crate::measure::Reading],
    observe: impl FnMut(
        &Simulator,
        &zams_solve::DenseStep,
        &mut [crate::measure::Reading],
        Landing,
    ) -> Result<()>,
) -> Result<()> {
    let projection = measurement_projection(deck, sim);
    advance_with_projection(
        sim,
        &projection,
        stop,
        jumps,
        resistances,
        readings,
        observe,
    )
}

fn advance_with_projection(
    sim: &mut Simulator,
    projection: &Projection,
    stop: f64,
    jumps: &[f64],
    resistances: &crate::devices::resistance::Resistances,
    readings: &mut [crate::measure::Reading],
    mut observe: impl FnMut(
        &Simulator,
        &zams_solve::DenseStep,
        &mut [crate::measure::Reading],
        Landing,
    ) -> Result<()>,
) -> Result<()> {
    while sim.time < stop {
        let (step, jump) = crate::measure::transient_step(
            sim,
            stop,
            jumps,
            projection,
            readings,
            |sim, part, readings| {
                resistances.check_endpoint(sim, part)?;
                observe(sim, part, readings, Landing::Replay)
            },
        )?;
        resistances.check_endpoint(sim, &step)?;
        observe(
            sim,
            &step,
            readings,
            if jump {
                Landing::ModulationJump
            } else {
                Landing::Regular
            },
        )?;
        sim.recycle_step(step);
    }
    sim.finish_transient()?;
    Ok(())
}

// Match Simulator::trial_target when adding the ceiling rounds up and
// the last legal endpoint is one representable instant earlier.
fn hit_max_step(start: f64, end: f64, max_step: f64) -> bool {
    let horizon = start + max_step;
    end == if horizon - start > max_step {
        horizon.next_down()
    } else {
        horizon
    }
}

fn timed<T>(
    enabled: bool,
    phase: &str,
    run: impl FnOnce() -> Result<T>,
) -> Result<(T, Option<Duration>)> {
    use zams_solve::profiling::{Integrate, Other, Stage, StageTimings};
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
    writeln!(
        io::stderr(),
        "profile phase={phase} wall_s={:.9}{fields} closure_error_s={:.9}",
        wall.as_secs_f64(),
        wall.abs_diff(accounted).as_secs_f64()
    )?;
    // These sub-timers partition Other and are already included in the sum.
    let [inverse, snapshot, flow, copy, sample, hash, misc] = [
        Other::InverseNorm1,
        Other::SnapshotRestore,
        Other::PhysicalFlow,
        Other::EndpointCopy,
        Other::EndpointSample,
        Other::TrajectoryHash,
        Other::IntegrateMisc,
    ]
    .map(|other| timings.other_elapsed(other).as_secs_f64());
    writeln!(io::stderr(),
        "profile stage=Other inverse_norm_1_s={inverse:.9} snapshot_restore_s={snapshot:.9} physical_flow_s={flow:.9} endpoint_copy_s={copy:.9} endpoint_sample_s={sample:.9} trajectory_hash_s={hash:.9} integrate_misc_s={misc:.9}"
    )?;
    let [setup, history, newton, crossings, ringing, events, commit, unscoped] = [
        Integrate::TrialSetup,
        Integrate::StageHistory,
        Integrate::Newton,
        Integrate::ChargeCrossings,
        Integrate::Ringing,
        Integrate::Events,
        Integrate::Commit,
        Integrate::Unscoped,
    ]
    .map(|part| timings.integrate_elapsed(part).as_secs_f64());
    writeln!(io::stderr(),
        "profile stage=IntegrateMisc trial_setup_s={setup:.9} stage_history_s={history:.9} newton_s={newton:.9} charge_crossings_s={crossings:.9} ringing_s={ringing:.9} events_s={events:.9} commit_s={commit:.9} unscoped_s={unscoped:.9}"
    )?;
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

pub(super) fn project_algebraic(deck: &LoadedDeck, sim: &Simulator) -> bool {
    curved_waveforms(sim) && can_project_algebraic(deck, sim)
}

fn curved_waveforms(sim: &Simulator) -> bool {
    sim.circuit.traits().nl_static || sim.circuit.max_source_frequency() > 0.
}

// Only resample networks known to have no charge, flux, delay or switch
// history. Zero charge at one endpoint alone does not establish this.
fn can_project_algebraic(deck: &LoadedDeck, sim: &Simulator) -> bool {
    use crate::devices::{Control, Extra};
    sim.config.white_noise_seed.is_none()
        && !sim.circuit.traits().nl_charge
        && !sim.circuit.has_storage()
        && deck.parasitics.is_none()
        && deck.typed.is_empty()
        && deck.rf.lines.is_empty()
        && deck.nports.is_empty()
        && sim.circuit.can_project_osdi()
        && deck
            .element_kinds()
            .all(|kind| matches!(kind, 'r' | 'v' | 'i' | 'n'))
        && deck.extra.iter().all(|(device, _)| {
            matches!(
                device,
                Extra::Behavior { td: None, .. }
                    | Extra::Linear {
                        control: Control::Current(_) | Control::Voltage { td: None, .. },
                        ..
                    }
                    | Extra::Resistor(..)
                    | Extra::Nodeset(..)
                    | Extra::FileSource { .. }
            )
        })
}

// EXP is continuous at both delays, so it needs ordinary breakpoints,
// not the paired left/right samples used for modulation jumps. Use the
// bound source arguments, including the SPICE defaults for omitted delays.
fn ng_exp_corners(deck: &zams_solve::SpiceDeck, step: f64, stop: f64) -> Result<Vec<f64>> {
    let mut corners = Vec::new();
    for (_, args, _) in deck.source_cards() {
        let args = match args {
            [dc, _, rest @ ..] if dc == "dc" => rest,
            args => args,
        };
        let [wave, _, _, timing @ ..] = args else {
            continue;
        };
        if wave != "exp" {
            continue;
        }
        let delay = |index: usize, default: f64| -> Result<f64> {
            Ok(timing
                .get(index)
                .map(|s| crate::expr::scalar(s))
                .transpose()?
                .filter(|&t| t != 0.)
                .unwrap_or(default))
        };
        let rise = delay(0, step)?;
        let fall = delay(2, rise + step)?;
        corners.extend([rise, fall].into_iter().filter(|&t| t < stop));
    }
    Ok(corners)
}

fn ng_waveform(
    deck: &crate::deck::LoadedDeck,
    sim: &Simulator,
    cards: &crate::cards::Cards,
    lines: &[zams_solve::SpiceLine],
    probes: &[String],
    flags: &std::collections::BTreeMap<String, String>,
    accepted: &[(f64, bool)],
) -> Result<Reference<io::BufReader<fs::File>>> {
    let probe = probes.join(" ");
    let scratch = Scratch::new()?;
    let mut body = String::new();
    // CMIN and CSHUNT both add capacitance to each named voltage node.
    // ngspice takes just one effective CSHUNT, even across option cards.
    let cmin = flags
        .get("--cmin")
        .map(|v| crate::number("--cmin", v))
        .transpose()?;
    let mut overrides = vec!["method", "maxord", "temp", "tnom"];
    if cmin.is_some() {
        overrides.push("cshunt");
    }
    writeln!(body, "{}", cards.title)?;
    for line in lines {
        let (cmd, args) = crate::cards::split(&line.text);
        let cmd = cmd.to_ascii_lowercase();
        if matches!(
            cmd.as_str(),
            ".step"
                | ".temp"
                | ".tran"
                | "tran"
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
                | ".assert"
                | ".soa"
                | ".biaschk"
                | "pre_osdi"
        ) {
            continue;
        }
        if matches!(cmd.as_str(), ".option" | ".options") {
            // Emit the selected point's global temperatures once. Local
            // nominal temperatures are already on the specialized models.
            let (selected, rest) = crate::front::take_options(args, &overrides)?;
            if !selected.is_empty() {
                if !rest.is_empty() {
                    writeln!(body, "{cmd} {rest}")?;
                }
                continue;
            }
        }
        writeln!(body, "{}", cards.waves.render_reference(line)?)?;
    }
    // Emit the effective method and order once. ngspice spells backward Euler as
    // first-order Gear and silently falls back to trap for method=be.
    let method = deck.options.get("method");
    if method.is_some_and(|m| m.eq_ignore_ascii_case("be")) {
        writeln!(body, ".options method=gear maxord=1")?;
    } else {
        if let Some(method) = method {
            writeln!(body, ".options method={method}")?;
        }
        if let Some(order) = deck.options.get("maxord") {
            writeln!(body, ".options maxord={order}")?;
        }
    }
    // A scalar .temp may depend on parameters at this sweep point.
    if let Some(temp) = deck.options.get("temp") {
        writeln!(body, ".temp {temp}")?;
    }
    if let Some(tnom) = deck.options.get("tnom") {
        writeln!(body, ".options tnom={}", crate::expr::scalar(tnom)?)?;
    }
    if let Some(cmin) = cmin {
        let shunt = deck
            .options
            .get("cshunt")
            .map_or(Ok(0.), |v| crate::expr::scalar(v))?;
        let total = cmin + shunt;
        if !total.is_finite() {
            return Err("combined --cmin and cshunt capacitance overflow".into());
        }
        writeln!(body, ".options cshunt={total:e}")?;
    }
    if let Some(rc) = &deck.parasitics {
        let mut file = io::BufWriter::new(fs::File::create(scratch.0.join("parasitics.inc"))?);
        rc.write_spice(&mut file)?;
        file.flush()?;
        body.push_str(".include parasitics.inc\n");
    }
    let (dt, mut stop) = deck.tran.ok_or("missing .tran")?;
    // Include the effective .meas and .four limits as well as explicit TMAX.
    let mut config = sim.config.clone();
    let mut jumps = crate::measure::modulation_jumps(deck)?;
    // The DC solution still contains .ic clamps. Request a solved first
    // print sample after release instead of interpolating across startup.
    let release = (!deck.uic && !deck.ic.is_empty()).then(|| {
        let grid = PrintGrid::new(deck.tran_start, dt, stop);
        grid.sample(grid.first_index(), &config, &jumps).0
    });
    // Switches and line arrivals are known only after the accepted run.
    jumps.extend(
        accepted
            .iter()
            .filter_map(|&(t, incoming)| incoming.then_some(t)),
    );
    jumps.sort_by(f64::total_cmp);
    jumps.dedup();
    let mut edges = Vec::new();
    if !jumps.is_empty() {
        limit_measurement_step(&mut config, &sim.circuit);
        // ngspice can step across TD and reports the left limit at TD itself.
        let gap = (dt.min(config.max_step) * 1e-6).max(128. * f64::EPSILON * stop);
        let mut prev = 0.;
        for (i, &td) in jumps.iter().enumerate() {
            let next = jumps.get(i + 1).copied().unwrap_or(f64::INFINITY);
            let delta = gap.min((td - prev).min(next - td) * 0.25);
            let left = td - delta;
            let right = td + delta;
            edges.push((left, td, right));
            stop = stop.max(right);
            prev = td;
        }
    }
    // A zero-current PWL between ground terminals asks ngspice to solve at
    // each accepted endpoint instead of interpolating a chord across it.
    // At a jump schedule only the two limits used by sample_side.
    let mut breaks = edges
        .iter()
        .flat_map(|&(l, _, r)| [l, r])
        .collect::<Vec<_>>();
    let corners = ng_exp_corners(deck, dt, stop)?;
    let exp = !corners.is_empty();
    for time in accepted
        .iter()
        .map(|&(t, _)| t)
        .chain(release)
        .chain(corners)
    {
        let i = edges.partition_point(|&(_, _, right)| right < time);
        if time > 0. && time < stop && edges.get(i).is_none_or(|&(left, _, _)| time < left) {
            breaks.push(time);
        }
    }
    // Linear interpolation of ngspice's adaptive output can miss curved
    // waveforms even when both simulators agree at every step.
    // A repeating zero PWL marks the print grid in constant space.
    let behavioral = deck.extra.iter().any(|(device, _)| {
        matches!(device, crate::devices::Extra::Behavior { expr, .. } if !expr.independent(false))
    });
    // Both EXP and delayed line arrivals can change slope between two
    // reference steps. Keep the grid even if another source jumps, since
    // sample_side still reads the two bracketing limits at such a jump.
    let print_grid = accepted.is_empty()
        && (exp
            || sim.circuit.has_delay_history()
            || (edges.is_empty() && (behavioral || project_algebraic(deck, sim))));
    if print_grid || !breaks.is_empty() {
        let mut name = "i__zams_breaks".to_owned();
        let lower = body.to_ascii_lowercase();
        while lower.contains(&name) {
            name.push('_');
        }
        if print_grid {
            writeln!(
                body,
                "{name} 0 0 PWL(0 0 {dt:e} 0) r=0 td={:e}",
                deck.tran_start
            )?;
            name.push('_');
        }
        if !breaks.is_empty() {
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
            write!(body, "{name} 0 0 PWL(0 0")?;
            for time in breaks {
                write!(body, " {time:e} 0")?;
            }
            body.push_str(")\n");
        }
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
    // Without an explicit save, ngspice repeats the final device value
    // across every wrdata row. Keep the default node and branch vectors too.
    let devices: Vec<_> = probes.iter().filter(|s| s.starts_with('@')).collect();
    if !devices.is_empty() {
        body.push_str("save all");
        for device in devices {
            write!(body, " {device}")?;
        }
        body.push('\n');
    }
    let max = config.max_step;
    let startup = if deck.uic { " uic" } else { "" };
    writeln!(
        body,
        "set numdgt=17\nset wr_singlescale\ntran {dt:e} {stop:e} 0 {max:e}{startup}\nwrdata wave.dat {probe}\nquit\n.endc\n.end"
    )?;
    fs::write(scratch.0.join("verify.sp"), body)?;
    let binary = ngspice_binary(flags.get("--osdi-dir").map(Path::new))?;
    let run = crate::env_compat::child_command(&binary)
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
    let mut reference = Reference::new(io::BufReader::new(data?), probes.len(), Some(scratch));
    reference.edges = edges;
    Ok(reference)
}

// Bracket the next print time with two oracle rows, even for a wide waveform.
struct Reference<R> {
    reader: R,
    edges: Vec<(f64, f64, f64)>,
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
            edges: Vec::new(),
            previous: Vec::new(),
            next: Vec::new(),
            values: vec![0.; width],
            line: String::new(),
            _scratch: scratch,
        }
    }
    fn sample_side(&mut self, time: f64, incoming: bool) -> Result<&[f64]> {
        let index = self.edges.partition_point(|&(_, _, right)| right < time);
        if let Some(&(left, td, right)) = self.edges.get(index) {
            if time >= left {
                return self.sample(if time < td || incoming { left } else { right });
            }
        }
        self.sample(time)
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
                self.next
                    .push(crate::sample_number("ngspice sample", field)?);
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

pub(crate) fn stamp_cmin(
    builder: &mut zams_solve::CircuitBuilder,
    value: Option<&String>,
) -> Result<()> {
    let Some(value) = value else { return Ok(()) };
    let f = crate::number("--cmin", value).map_err(crate::usage_error)?;
    if f == 0. {
        return Ok(());
    }
    if f < 0. || !f.is_finite() {
        return Err(crate::Exit::Usage.error("--cmin requires nonnegative finite farads"));
    }
    let nodes = builder.add_cmin(f);
    let total = f * nodes as f64;
    if !total.is_finite() {
        return Err(crate::Exit::Usage.error("--cmin total capacitance overflow"));
    }
    let msg = format!("Added {f:e} F to ground on {nodes} named nodes ({total:e} F total)");
    let mut r = crate::outcome::report();
    if r.provenance.contains_key("cmin") {
        return Ok(());
    }
    writeln!(std::io::stderr(), "warning: CMIN_ADDED {msg}")?;
    r.diagnostic("CMIN_ADDED", "warning", &msg);
    r.provenance.insert(
        "cmin".into(),
        format!(r#"{{"f_per_node":{f:e},"nodes":{nodes},"total_f":{total:e}}}"#),
    );
    Ok(())
}

/// Opt-in removal of tiny negative extraction artifacts. Sweep points
/// share one report, which lists each card and value once.
struct NegativeCapClamp {
    bound: Option<f64>,
    seen: std::collections::BTreeSet<(String, [String; 2], u64)>,
    instances: String,
    total: Option<f64>,
}

impl NegativeCapClamp {
    const FLAG: &str = "--allow-negative-cap-clamp";
    // Extraction roundoff is attofarads. 1 fF is already a real wire load.
    const DEFAULT_BOUND: f64 = 1e-15;

    fn parse_bound(text: &str) -> Result<f64> {
        use zams_solve::expr::{parse_scale, scale_decimal, scale_len, ParsedScale};
        let invalid = || {
            crate::Exit::Usage.error(format!(
                "{} requires a positive finite bound in farads",
                Self::FLAG
            ))
        };
        let text = text.trim();
        let number = text.trim_end_matches(|c: char| c.is_ascii_alphabetic());
        let suffix = text[number.len()..].to_ascii_lowercase();
        // A lone F means femto in SPICE. Only a second F or the full
        // word farad can follow a scale. Here A unambiguously means atto.
        let scale = match suffix.as_str() {
            "f" => "f",
            s => s
                .strip_suffix("farad")
                .or_else(|| s.strip_suffix('f'))
                .unwrap_or(s),
        };
        let literal = &text[..number.len() + scale.len()];
        let power = match parse_scale(literal) {
            Ok(ParsedScale::AmbiguousA(_)) => -18,
            Ok(ParsedScale::Scaled(_, power, 1)) if scale_len(power) == scale.len() => power,
            _ => return Err(invalid()),
        };
        scale_decimal(number, power as i32)
            .ok()
            .filter(|v| v.is_finite() && *v > 0.)
            .ok_or_else(invalid)
    }

    fn new(flags: &std::collections::BTreeMap<String, String>) -> Result<Self> {
        let bound = match flags.get(Self::FLAG).map(String::as_str) {
            None => None,
            Some("") => Some(Self::DEFAULT_BOUND),
            Some(text) => Some(Self::parse_bound(text)?),
        };
        Ok(Self {
            bound,
            seen: Default::default(),
            instances: String::new(),
            total: Some(0.),
        })
    }

    fn report(&mut self, clamped: &[zams_solve::ClampedCapacitor]) -> Result<()> {
        let Some(bound) = self.bound else {
            return Ok(());
        };
        let mut fresh = Vec::new();
        for cap in clamped {
            let key = (cap.name.clone(), cap.nodes.clone(), cap.farads.to_bits());
            if self.seen.insert(key) {
                fresh.push(cap);
            }
        }
        if fresh.is_empty() {
            return Ok(());
        }
        let mut lines = String::new();
        for cap in &fresh {
            let [p, n] = &cap.nodes;
            write!(
                lines,
                "\n  {} between {p} and {n}: {:e} F",
                cap.name, cap.farads
            )?;
            if !self.instances.is_empty() {
                self.instances.push(',');
            }
            self.instances.push_str(r#"{"name":"#);
            zams_cli::append_json_string(&mut self.instances, &cap.name);
            self.instances.push_str(r#","nodes":["#);
            zams_cli::append_json_string(&mut self.instances, p);
            self.instances.push(',');
            zams_cli::append_json_string(&mut self.instances, n);
            write!(self.instances, r#"],"original_f":{:e}}}"#, cap.farads)?;
            // All terms are negative. Once out of range the total cannot
            // recover, but every individual card is still representable.
            self.total = self.total.map(|t| t + cap.farads).filter(|t| t.is_finite());
        }
        let msg = format!(
            "Clamped {} negative capacitors to 0 F (bound {bound:e} F). \
             Results are not for signoff{lines}",
            fresh.len()
        );
        writeln!(io::stderr(), "warning: NEGATIVE_CAP_CLAMPED {msg}")?;
        let mut r = crate::outcome::report();
        r.diagnostic("NEGATIVE_CAP_CLAMPED", "warning", &msg);
        r.provenance.insert(
            "negative_cap_clamp".into(),
            format!(
                r#"{{"signoff":false,"bound_f":{bound:e},"count":{},"total_f":{},"instances":[{}]}}"#,
                self.seen.len(),
                crate::json_number(self.total),
                self.instances
            ),
        );
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn start_deck(
        path: &Path,
        flags: &std::collections::BTreeMap<String, String>,
        workers: usize,
    ) -> Result<(Simulator, f64)> {
        let mut deck = crate::deck::load_transient_deck(path, flags)?;
        let solver = Surface::Sim.resolve(flags)?;
        solver.configure_deck(&mut deck, flags)?;
        let mut circuit = deck.circuit()?;
        let mut config = control::transient_config(&deck, &mut circuit, 0, &solver)?;
        config.osdi_workers = workers;
        config.observe_trajectory_hash = true;
        let resistances = deck.resistances(&circuit)?;
        let sim = start_transient(&deck, circuit, config, &resistances)?;
        Ok((sim, deck.tran.unwrap().1))
    }

    fn record_step(sim: &mut Simulator, stop: f64, trace: &mut Vec<u64>) -> zams_solve::Result<()> {
        let step = sim.step(stop)?.0;
        trace.push(step.end.to_bits());
        trace.extend(
            step.stage
                .iter()
                .chain(step.last.iter())
                .map(|v| v.to_bits()),
        );
        Ok(())
    }

    #[test]
    fn ideal_rc_comparator_reports_chatter_at_the_first_crossing() -> Result<()> {
        use zams_api::AmsError;
        let dir = Scratch::new()?;
        let path = dir.0.join("reg.sp");
        let text = "bang-bang regulator without hysteresis
V1 a 0 1
R1 a c 1k
C1 c 0 1n
B1 c 0 I=v(c)>0.5 ? 1m : 0
.ic v(c)=0
.tran 10n 1.7u
.meas tran vc find v(c) at=1.6u
.end";
        fs::write(&path, text)?;
        for method in ["trap", "gear", "be", "trbdf2"] {
            let run = |workers| -> Result<_> {
                let flags = [("--method".into(), method.into())].into();
                let (mut sim, stop) = start_deck(&path, &flags, workers)?;
                let node = sim.circuit.node("c").unwrap();
                let mut trace = Vec::new();
                loop {
                    assert!(sim.stats.accepted < 512 && sim.time < stop, "{method}");
                    let before = sim.time;
                    if let Err(err) = record_step(&mut sim, stop, &mut trace) {
                        assert!(matches!(err, AmsError::ComparatorChatter { .. }), "{err}");
                        let msg = err.to_string();
                        assert!(
                            msg.contains("comparator chatter")
                                && msg.contains("b1")
                                && msg.contains("t="),
                            "{msg}"
                        );
                        assert_eq!(sim.time, before);
                        assert!((sim.time - 1e-6 * std::f64::consts::LN_2).abs() < 3e-9);
                        assert!((sim.voltage(node) - 0.5).abs() < 1e-9);
                        return Ok((trace, msg));
                    }
                }
            };
            assert_eq!(run(1)?, run(4)?, "{method}");
        }

        let err = run_with_output(
            vec![
                "--netlist".into(),
                path.display().to_string(),
                "--probe".into(),
                "v(c)".into(),
            ],
            || Ok(Box::new(io::sink())),
        )
        .unwrap_err();
        let mut report = crate::outcome::Outcome::default();
        report.record_error(err.as_ref());
        assert_eq!(report.exit, crate::Exit::Exec);
        let diagnostic = &report.diagnostics[0];
        assert!(diagnostic.contains(r#""code":"COMPARATOR_CHATTER""#));
        assert!(diagnostic.contains(r#""object":"b1""#));
        assert!(!diagnostic.contains(r#""t_s":null"#));

        // A smaller current leaves the slope positive on both sides.
        fs::write(&path, text.replace("? 1m", "? 0.1m"))?;
        let (mut sim, stop) = start_deck(&path, &Default::default(), 1)?;
        sim.advance(stop)?;
        assert!(sim.voltage(sim.circuit.node("c").unwrap()) > 0.7);
        Ok(())
    }

    #[test]
    fn comparator_chatter_identifies_feedback_after_feedforward_monitors() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("monitored.sp");
        fs::write(
            &path,
            "regulator with two isolated monitors
V1 a 0 1
R1 a c 1k
C1 c 0 1n
Bwatch watch 0 V=v(c)>0.5 ? 1 : 0
Rwatch watch 0 1k
Bmeter meter 0 I=v(c)>0.5 ? 1m : 0
Rmeter meter 0 1k
Bfeedback c 0 I=v(c)>0.5 ? 1m : 0
.ic v(c)=0
.tran 10n 1.7u
.end",
        )?;
        for method in ["trap", "gear", "be", "trbdf2"] {
            let flags = [("--method".into(), method.into())].into();
            let (mut sim, stop) = start_deck(&path, &flags, 1)?;
            let err = sim.advance(stop).unwrap_err();
            let zams_api::AmsError::ComparatorChatter {
                source, details, ..
            } = err
            else {
                panic!("{err}");
            };
            assert_eq!(source.rsplit(": ").next(), Some("bfeedback"));
            assert!(sim.stats.rejection_reasons.newton > 0);
            for label in [
                "transient failure postmortem",
                "Newton t=",
                "residual Top-5",
                "Newton sign-flip oscillation",
                "step rejection histogram",
            ] {
                assert!(details.contains(label), "{details}");
            }
        }
        Ok(())
    }

    #[test]
    fn sg13g2_psp103_dc_cascode_at_one_femtoamp() -> Result<()> {
        let bundle = crate::env_compat::osdi_dir(None)?;
        let psp = bundle.join("osdi/psp103.osdi");
        let models = bundle.join("pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib");
        if !psp.is_file() || !models.is_file() {
            eprintln!("optional SG13G2 test skipped, missing PSP103 or cornerMOSlv.lib");
            return Ok(());
        }
        let dir = Scratch::new()?;
        let path = dir.0.join("casc.sp");
        fs::write(
            &path,
            format!(
                r#"SG13G2 cascode, DC sources only
.lib "{}" mos_tt
Vdd vdd 0 1.2
Vg g 0 0.5
Vc vc 0 0.9
Vb bp 0 0.72
X1 m g 0 0 sg13_lv_nmos w=10u l=0.3u ng=1 m=2
X2 o vc m 0 sg13_lv_nmos w=10u l=0.2u ng=1 m=1
X3 o bp vdd vdd sg13_lv_pmos w=20u l=0.5u ng=1 m=2
Rl o q 20k
Vq q 0 0.6
Cl o 0 100f
.tran 20p 1n
.options reltol=1e-6 abstol=1e-15
.end"#,
                models.display()
            ),
        )?;
        let flags = [("--osdi".into(), psp.to_str().unwrap().into())].into();
        let run = |workers| -> Result<_> {
            let (mut sim, stop) = start_deck(&path, &flags, workers)?;
            let [rel, abs, _] = sim.circuit.newton_tolerances();
            assert_eq!((rel, abs), (1e-6, 1e-15));
            let out = sim.circuit.node("o").unwrap();
            let bp = sim.circuit.node("bp").unwrap();
            let dc = sim.voltage(out);
            assert!((dc - 0.02408555).abs() < 5e-9);
            let mut trace = Vec::new();
            while sim.time < stop {
                assert!(sim.stats.accepted < 56);
                record_step(&mut sim, stop, &mut trace)?;
                assert_eq!(sim.stats.rejected, 0);
                assert!((sim.voltage(out) - dc).abs() < 1e-12);
            }
            assert_eq!(sim.stats.accepted, 56);
            // The external gate has no stored charge. Re-sample its
            // physical KCL independently of Newton's convergence test.
            assert!(sim.circuit.flow(stop, &sim.x)?[bp.0].abs() <= abs);
            Ok(trace)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn negative_cap_clamp_requires_a_complete_positive_capacitance() {
        for bad in [
            "1garbage", "1foo", "-1f", "0", "nan", "inf", "1e999", "1e-999", "1megmore", "1pFx",
            "1mil", "1V", "1e+f", "1 f", " ", "1.2.3",
        ] {
            assert!(NegativeCapClamp::parse_bound(bad).is_err(), "{bad}");
        }
        for (text, expected) in [
            ("  +.5E-14  ", 5e-15),
            ("1a", 1e-18),
            ("1aF", 1e-18),
            ("1F", 1e-15),
            ("1fF", 1e-15),
            ("1pF", 1e-12),
            ("1nfarad", 1e-9),
            ("1u", 1e-6),
            ("1M", 1e-3),
            ("1k", 1e3),
            ("1MegF", 1e6),
            ("1g", 1e9),
            ("1t", 1e12),
            ("1farad", 1.),
        ] {
            assert_eq!(
                NegativeCapClamp::parse_bound(text).unwrap(),
                expected,
                "{text}"
            );
        }
    }

    #[test]
    fn ax_static_qr_singular_small_step_matches_full_newton() -> Result<()> {
        use zams_solve::{Config, Method, ReducedPreset, Source, GROUND};
        let dir = Scratch::new()?;
        let path = dir.0.join("fold.sp");
        let z = "((v(v)-1)+(1-v(u))/1024)";
        fs::write(
            &path,
            format!(
                "Singular endpoint
Ru u 0 1
Rv v 0 R='1+{z}+{z}^2'
Rx u x 1
Cx x 0 1
.end"
            ),
        )?;
        let deck = crate::deck::load_deck(&path, &Default::default())?;
        let mut b = deck.builder()?;
        let [v, u, x] = ["v", "u", "x"].map(|name| b.node(name));
        // z starts at exactly zero. The first, small Newton correction lands
        // at (1,1), where d(v/R)/dv vanishes despite a nonsingular start.
        let eps = 2f64.powi(-30);
        b.current(GROUND, v, Source::Pwl(vec![(0., 1. + eps), (1., 1.)]));
        b.current(
            GROUND,
            u,
            Source::Pwl(vec![(0., 1. + 2048. * eps), (1., 1.)]),
        );
        b.ic(v, 1. + eps);
        b.ic(u, 1. + 1024. * eps);
        b.ic(x, 1.);
        b.set_newton_tolerances(1e-4, 1e-12, 1e-5)?;
        let circuit = b.build()?;
        let slope =
            |bias: &[f64]| -> Result<_> { Ok(circuit.jacobians(1., bias)?.0.get(v.0, v.0)) };
        assert_eq!(slope(&circuit.initial())?, -eps);
        assert_eq!(slope(&[1.; 3])?, 0.);
        let run = |enabled: bool| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_reduced_preset(enabled.then_some(ReducedPreset::Ax));
            c.set_explicit_ax_static_qr(enabled);
            let cfg = Config {
                reduced_newton: enabled,
                chord_depth: 3,
                method: Method::BackwardEuler,
                initial_step: 1.,
                min_step: 1.,
                max_step: 1.,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, cfg, vec![], false)?;
            assert_eq!(sim.voltage(v), 1. + eps);
            assert_eq!(sim.voltage(u), 1. + 1024. * eps);
            let err = sim.step(1.).unwrap_err();
            assert_eq!(sim.time, 0.);
            // AX must have tried reduction and returned the singular stage
            // to full Newton. A deck rejected at admission would miss this.
            let timing = sim.circuit.newton_timing();
            assert_eq!(timing.condense_fallbacks, u64::from(enabled));
            assert_eq!(timing.chord_solves, 0);
            Ok(err.to_string())
        };
        let full = run(false)?;
        assert!(full.contains("singular"), "{full}");
        assert_eq!(run(true)?, full);
        Ok(())
    }

    #[test]
    fn resistance_checks_solved_stage_and_replay_before_observation() -> Result<()> {
        use zams_solve::{Config, Method, ReducedPreset};
        let dir = Scratch::new()?;
        let path = dir.0.join("stage.sp");
        for replay in [false, true] {
            // The first complete step is valid in the replay case. Its left
            // limit sees the current pulse, forcing a shorter replay part.
            let (law, load) = if replay {
                (
                    "(v(ctl)-0.25)^2-0.06",
                    "B1 0 out I='if(v(ctl)>0.8 && v(ctl)<1,1,0)'",
                )
            } else {
                ("max(0,(v(ctl)-0.55)^2-0.01)", "R2 out mid 1\nC2 mid 0 1")
            };
            fs::write(
                &path,
                format!(
                    "Intermediate resistance
V1 ctl 0 PWL(0 0 1 1)
R1 out 0 1
Rbad out out R='{law}'
{load}
.end"
                ),
            )?;
            let deck = crate::deck::load_deck(&path, &Default::default())?;
            let mut c = deck.circuit()?;
            c.set_reduced_preset(Some(ReducedPreset::Ax));
            c.set_explicit_ax_static_qr(true);
            let checks = deck.resistances(&c)?;
            let cfg = Config {
                method: Method::TrBdf2,
                reduced_newton: true,
                adaptive: replay,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            let mut sim = checks.start(c, cfg, vec![])?;
            if !replay {
                // Fixed Euler only interpolates this midpoint. A zero there
                // must not invalidate two positive solved endpoint values.
                let mut cfg = sim.config.clone();
                cfg.method = Method::BackwardEuler;
                let mut euler = checks.start(sim.circuit.worker_clone()?, cfg, vec![])?;
                let (step, _) = euler.step(1.)?;
                assert!(checks.check(0.5, &step.stage).is_err());
                checks.check_endpoint(&euler, &step)?;
            }
            let before = sim.snapshot()?;
            let (step, _) = sim.step(1.)?;
            assert_eq!(step.end, 1.);
            if !replay {
                assert_eq!(sim.circuit.newton_timing().condensed_rows, 1);
            }
            checks.check(sim.time, &sim.x)?;
            assert_eq!(checks.check_endpoint(&sim, &step).is_ok(), replay);
            sim.restore(&before)?;
            let err = advance_with_projection(
                &mut sim,
                &Projection::Accepted,
                1.,
                if replay { &[1.] } else { &[] },
                &checks,
                &mut [],
                |_, _, _, _| panic!("published invalid state"),
            )
            .unwrap_err();
            let Some(zams_api::AmsError::ProtocolViolation(msg)) = err.downcast_ref() else {
                panic!("{err}");
            };
            assert!(msg.contains("rbad: behavioral resistance must be finite and positive"));
            if !replay {
                assert!(msg.contains("got 0 at t="), "{msg}");
            }
            assert_eq!(sim.time < 1., replay);
        }
        Ok(())
    }

    #[test]
    fn invalid_ordering_policy_is_usage_before_deck_load() -> Result<()> {
        let flag = "--ordering-policy";
        for (args, reason) in [
            (vec![flag, "unknown"], "requires amd, auto-pex or nd"),
            (vec![flag, "AMD"], "requires amd, auto-pex or nd"),
            (vec![flag], "missing value"),
            (vec![flag, ""], "missing value"),
            (vec![flag, "nd", flag, "amd"], "repeated option"),
            (vec![flag, "amd", flag, "amd"], "repeated option"),
        ] {
            let err = run(args.into_iter().map(str::to_owned).collect())
                .err()
                .ok_or("accepted invalid ordering policy")?;
            assert_eq!(crate::outcome::classify(&*err), crate::Exit::Usage);
            let message = err.to_string();
            assert!(
                message.contains(flag) && message.contains(reason),
                "{message}"
            );
        }
        Ok(())
    }

    #[test]
    fn omitted_ordering_preserves_amd_csv_and_json() -> Result<()> {
        let dir = Scratch::new()?;
        let netlist = dir.0.join("rc.sp");
        fs::write(
            &netlist,
            "RC\nVin in 0 1\nR1 in out 1k\nC1 out 0 1p\n.tran 100p 1n uic\n.end\n",
        )?;
        let simulate = |options: &str| -> Result<_> {
            let csv = dir.0.join("run.csv");
            let json = dir.0.join("run.json");
            let mut args = vec![
                "--netlist".into(),
                netlist.display().to_string(),
                "--probe".into(),
                "v(out)".into(),
                "--json".into(),
            ];
            args.extend(options.split_whitespace().map(str::to_owned));
            run_with_stats(args, || Ok(Box::new(fs::File::create(&csv)?)), Some(&json))?;
            Ok((fs::read(csv)?, fs::read_to_string(json)?))
        };
        for mode in ["", "--sparse-lu-mode stale-lu-gmres"] {
            let default = simulate(mode)?;
            assert!(default.0.starts_with(b"time_s,v(out)\n"));
            assert!(!crate::machine::object(&default.1)?.contains_key("ordering_policy"));
            assert_eq!(default, simulate(&format!("{mode} --ordering-policy amd"))?);
        }
        Ok(())
    }

    fn mos_pex_mesh() -> Result<(String, String)> {
        const W: usize = 16;
        let mut deck = String::from(
            "MOS drivers on a coupled RC mesh\n\
             Rg gate 0 100\nIg 0 gate PWL(0 6m 1.2n 11.5m 2.4n 5m)\n\
             .model nch nmos level=1 vto=0.45 kp=100u lambda=0.02 cgdo=1e-10\n",
        );
        let mut probes = String::from("v(gate)");
        // Each crossing connects horizontal and vertical wires through a via.
        for i in 0..W * W {
            write!(probes, ",v(x{i}),v(y{i})")?;
            writeln!(deck, "Cx{i} x{i} 0 1f\nCy{i} y{i} 0 1f\nRv{i} x{i} y{i} 4")?;
            if i % W != 0 {
                let j = i - 1;
                writeln!(
                    deck,
                    "Rx{i} x{i} x{j} 23\nCxa{i} x{i} y{j} 0.4f\nCxb{i} y{i} x{j} 0.4f"
                )?;
            }
            if i >= W {
                let j = i - W;
                writeln!(
                    deck,
                    "Ry{i} y{i} y{j} 37\nCya{i} x{i} y{j} 0.4f\nCyb{i} y{i} x{j} 0.4f"
                )?;
            }
            if i % (2 * W) == 0 {
                writeln!(
                    deck,
                    "Rl{i} x{i} 0 4k\nIl{i} 0 x{i} 225u\nM{i} x{i} gate 0 0 nch w=10u l=1u"
                )?;
            }
        }
        Ok((deck + ".tran 100p 2.4n 0 20p\n.end\n", probes))
    }

    #[test]
    fn auto_pex_mos_mesh_matches_amd_and_is_bit_exact_across_threads() -> Result<()> {
        use crate::machine::object;
        use zams_cli::zwf::Reader;

        let (deck, probes) = mos_pex_mesh()?;
        let simulate = |options: &str, threads: usize| -> Result<_> {
            let dir = Scratch::new()?;
            let netlist = dir.0.join("mesh.sp");
            let json = dir.0.join("run.json");
            let wave = dir.0.join("mesh.zwf");
            fs::write(&netlist, &deck)?;
            let mut args = vec![
                "--netlist".into(),
                netlist.display().to_string(),
                "--probe".into(),
                probes.clone(),
                "--phase-counters".into(),
                "--threads".into(),
                threads.to_string(),
                "--wave-out".into(),
                wave.display().to_string(),
                "--json".into(),
            ];
            args.extend(options.split_whitespace().map(str::to_owned));
            run_with_stats(args, || Ok(Box::new(io::sink())), Some(&json))?;
            Ok((fs::read_to_string(json)?, fs::read(wave)?))
        };
        let amd = simulate("", 1)?;
        for threads in [1, 4, 8] {
            assert!(
                amd == simulate("--ordering-policy amd", threads)?,
                "amd {threads}T"
            );
        }
        let counts = object(object(&amd.0)?["phase_counters"])?;
        let fill = counts["fill_in"].parse::<usize>()?;
        let calls = counts["lu_factorizations"].parse::<u64>()?
            + counts["lu_refactorizations"].parse::<u64>()?;
        let mut reference = Reader::open(io::Cursor::new(&amd.1))?;
        let rows = reference.rows();
        let last = probes.split(',').count();
        assert_eq!(rows, 25);
        assert_eq!(reference.labels().len(), last + 1);
        let far = reference.samples(last, 0..rows)?;
        assert!(far[0] - far[12] > 0.1);
        for mode in ["", "--sparse-lu-mode stale-lu-gmres"] {
            let options = format!("--ordering-policy auto-pex {mode}");
            let serial = simulate(&options, 1)?;
            let report = object(&serial.0)?;
            assert_eq!(report["ordering_policy"], r#""auto-pex""#);
            let ordered = object(report["phase_counters"])?;
            assert!(ordered["fill_in"].parse::<usize>()? < fill);
            if !mode.is_empty() {
                assert_eq!(report["sparse_lu_mode"], r#""stale-lu-gmres""#);
                assert!(report["gmres_hits"].parse::<u64>()? > 0);
                let factors = report["factor_calls"].parse::<u64>()?;
                assert!(factors > 0 && factors < calls);
            }
            let mut wave = Reader::open(io::Cursor::new(&serial.1))?;
            assert_eq!(wave.labels(), reference.labels());
            assert_eq!(wave.rows(), rows);
            assert_eq!(wave.samples(0, 0..rows)?, reference.samples(0, 0..rows)?);
            for col in 1..wave.labels().len() {
                let expected = reference.samples(col, 0..rows)?;
                for (x, y) in wave.samples(col, 0..rows)?.iter().zip(expected) {
                    assert!((x - y).abs() < 1e-11, "{mode} column {col}: {x} vs {y}");
                }
            }
            let nd = simulate(&format!("{mode} --ordering-policy nd"), 1)?;
            assert_eq!(object(&nd.0)?["ordering_policy"], r#""nd""#);
            assert!(serial.1 == nd.1);
            for threads in [4, 8] {
                assert!(
                    serial == simulate(&options, threads)?,
                    "{options} {threads}T"
                );
            }
        }
        Ok(())
    }

    fn rc_cards(dir: &Scratch, text: &str) -> Result<crate::cards::Cards> {
        let path = dir.0.join("rc.sp");
        fs::write(&path, format!("RC\n{text}\n.tran 1n 2n\n.end\n"))?;
        crate::cards::Cards::load_for_analysis(&path, false, Some("tran"), false, None)
    }

    fn rc_point(cards: &crate::cards::Cards, optimize: bool) -> Result<LoadedDeck> {
        let flags = Default::default();
        let mut plan = DeckPlan::new(cards, &flags, None)?;
        if optimize {
            plan.template
                .enable_optimizations(crate::front::TransientOptions::new(true, None, 1, None))?;
        }
        rc_startup::point(&plan, 0, !optimize)
    }

    fn same_rc_deck(a: &LoadedDeck, b: &LoadedDeck) {
        assert!(a.base.same_non_element_state(&b.base));
        assert_eq!(a.instance_cells, b.instance_cells);
        assert_eq!(a.parameters, b.parameters);
        assert_eq!(a.elements().len(), b.elements().len());
        for (x, y) in a.elements().iter().zip(b.elements()) {
            assert_eq!(x.name, y.name);
            assert_eq!(x.kind, y.kind);
            assert_eq!(x.nodes, y.nodes);
            assert_eq!(x.args, y.args);
            assert_eq!(x.location, y.location);
            assert_eq!(x.multiplier.to_bits(), y.multiplier.to_bits());
        }
    }

    #[test]
    fn literal_rc_stream_preserves_order_origins_and_suffix_rounding() -> Result<()> {
        let dir = Scratch::new()?;
        let mut net = String::from("Vin in 0 1\n");
        for i in 0..64 {
            writeln!(net, "R{i} in X.{i} 3.125k\nC{i} x.{i} 0 0.04262f ; PEX")?;
        }
        let cards = rc_cards(&dir, &net)?;
        assert!(!cards.rc_runs.is_empty());
        assert!(rc_startup::unchanged_flat(&cards, true));
        same_rc_deck(&rc_point(&cards, true)?, &rc_point(&cards, false)?);
        let duplicate = rc_cards(&dir, &format!("{net}Cextra GND X.2 1p"))?;
        assert!(!rc_startup::unchanged_flat(&duplicate, true));
        assert!(rc_startup::unchanged_flat(&duplicate, false));
        for extra in ["Cstub floating 0 2p", "Cic in 0 1p ic=1", "Cexpr in 0 {1p}"] {
            let cards = rc_cards(&dir, &format!("{net}{extra}"))?;
            assert!(!rc_startup::unchanged_flat(&cards, false), "{extra}");
        }
        Ok(())
    }

    fn rc_array() -> Result<String> {
        let mut net = String::from(
            ".param base=0.04262f\n.subckt cap_mim p n w=1\n.param area='w*w'\n\
             C1 p mid 'area*base' tc1=0 tc2=0\nR1 mid n {2/w} tc1=1m\n.ends\n\
             .subckt bank a b\n",
        );
        for i in 0..128 {
            writeln!(net, "X{i} n{i} b cap_mim w=3")?;
        }
        for i in 0..128 {
            writeln!(net, "R{i} a n{i} 1.25")?;
        }
        net.push_str(".ends\n.temp 27\nV1 in 0 1\nXbank in 0 bank");
        Ok(net)
    }

    #[test]
    fn specialized_rc_spans_match_materialized_cards_in_each_scope() -> Result<()> {
        let dir = Scratch::new()?;
        let mut net = String::from(".option scale=1u\n.model sheet r rsh=100\n.subckt bank p\n");
        for i in 0..64 {
            writeln!(net, "R{i} p n.{i} 3.125k\nC{i} n.{i} 0 0.04262f ; PEX")?;
        }
        net.push_str(".ends\nX1 in bank\nX2 out bank\nVin in 0 1");
        for text in [
            net.clone(),
            net.replace("X1 in bank", "X1 in bank m=3"),
            net.replace("n.15", "temper"),
        ] {
            let mut cards = rc_cards(&dir, &text)?;
            assert!(!cards.rc_runs.is_empty());
            let streamed = rc_point(&cards, true)?;
            cards.materialize_runs();
            let plain = rc_point(&cards, true)?;
            same_rc_deck(&streamed, &plain);
            assert_eq!(streamed.rf.resistor_nominals, plain.rf.resistor_nominals);
        }
        Ok(())
    }

    #[test]
    fn repeated_passive_cell_preserves_each_binding_and_private_node() -> Result<()> {
        let dir = Scratch::new()?;
        let net = rc_array()?;
        // Test distinct ports, a parallel pair, and a shorted dummy.
        for text in [
            net.clone(),
            net.replace("X1 n1 b", "X1 n0 b"),
            net.replace("X1 n1 b", "X1 b b"),
        ] {
            let mut cards = rc_cards(&dir, &text)?;
            assert!(!cards.rc_runs.is_empty());
            let reference = rc_point(&cards, true)?;
            assert!(rc_startup::bind_array(&mut cards).is_some());
            same_rc_deck(&reference, &rc_point(&cards, true)?);
        }
        Ok(())
    }

    #[test]
    fn passive_array_fallback_leaves_input_intact() -> Result<()> {
        let dir = Scratch::new()?;
        let net = rc_array()?;
        for changed in [
            net.replacen("w=3", "w=4", 1),
            net.replace("w=3", "w=3 m=2"),
            net.replace("bank a b", "bank a b base=1f"),
            net.replace("Xbank in 0 bank", "Xbank in 0 bank m=2"),
            net.replace(".param base=", ".param area=2 base="),
            net.replace(".temp 27", ".options tnom=20"),
            net.replace("tc1=0", "ic=0 tc1=0"),
            net.replace(" tc1=0 tc2=0", ""),
            net.replace("w*w", "gauss(w,0.1,3)"),
            net.replace(".temp 27", ".temp 50"),
            net.replace(".temp 27", ".temp 27 50"),
        ] {
            let mut cards = rc_cards(&dir, &changed)?;
            let original = cards.lines.clone();
            assert!(rc_startup::bind_array(&mut cards).is_none());
            assert!(original
                .iter()
                .map(|l| &l.text)
                .eq(cards.lines.iter().map(|l| &l.text)));
        }
        Ok(())
    }

    #[test]
    fn flight_paths_require_a_file_name() -> Result<()> {
        for path in ["", ".", "..", "/", "dir/.."] {
            assert!(flight_record_path(path, 0, 2).is_err());
        }
        assert_eq!(
            flight_record_path("run.zfr", 1, 2)?,
            Path::new("run.p1.zfr")
        );
        assert_eq!(flight_record_path("run", 0, 1)?, Path::new("run"));
        Ok(())
    }

    #[test]
    fn case_insensitive_keys_cover_input_and_output_collisions() {
        for (a, b) in [("INPUT.SP", "input.sp"), ("out.x", "OUT.X")] {
            let (a, b) = (Path::new(a), Path::new(b));
            assert_eq!(case_insensitive_key(a), case_insensitive_key(b));
            assert_eq!(
                output_collision_key(a) == output_collision_key(b),
                cfg!(any(windows, target_os = "macos"))
            );
        }
    }

    #[test]
    fn native_bypass_preset_requests_are_independent_of_reltol() -> Result<()> {
        let original = zams_solve::parse_spice_str(
            "bypass\nR1 a 0 1k\n.option reltol=1e-4\n.tran 10p 1u\n.end\n",
            None,
        )?;
        for (preset, expected) in [
            (Preset::Cx, 0.),
            (Preset::Ax, 1e-6),
            (Preset::Mx, 1e-4),
            (Preset::Vx, 1e-4),
        ] {
            let mut deck = original.clone();
            preset.configure_deck(&mut deck, &Default::default())?;
            if preset == Preset::Cx {
                assert_eq!(deck.options, original.options);
            }
            let requested = deck
                .options
                .get("v_bypass")
                .map(|s| s.parse::<f64>())
                .transpose()?;
            assert_eq!(requested.unwrap_or(0.), expected);
            let rtol = 1e-4;
            assert_eq!(deck.transient_config()?.rtol, rtol);
        }
        Ok(())
    }

    #[test]
    fn mx_transient_defaults_and_deck_overrides() -> Result<()> {
        use zams_solve::{ErrPreset, Method};
        let config = |args: &str, options: &str| -> Result<_> {
            let mut flags =
                parse_sim_flags(args.split_whitespace().map(str::to_owned).collect())?.unwrap();
            let solver = resolve_preset(MODE, Surface::Sim, &mut flags)?;
            let preset = solver.preset;
            let mut deck = zams_solve::parse_spice_str(
                &format!("defaults\nR1 a 0 1k\n{options}\n.tran 10p 1u\n.end\n"),
                None,
            )?;
            preset.configure_deck(&mut deck, &flags)?;
            let mut config = deck.transient_config()?;
            solver.configure_analysis(&mut config);
            preset.configure_steps(&mut config, deck.tran_max_step(), &Default::default());
            Ok((
                config.method,
                config.errpreset,
                config.rtol,
                config.max_step,
            ))
        };
        for preset in ["--preset cx", "--preset ax"] {
            assert_eq!(
                config(preset, "")?,
                (Method::SpiceTrap, ErrPreset::Moderate, 1e-4, 10e-12)
            );
        }
        assert_eq!(
            config("--preset mx", "")?,
            (Method::SpiceTrap, ErrPreset::Liberal, 2.5e-4, 60e-12)
        );
        let options = ".option method=be errpreset=conservative reltol=1e-5";
        assert_eq!(
            config("--preset mx", options)?,
            (Method::BackwardEuler, ErrPreset::Conservative, 1e-5, 60e-12)
        );
        assert_eq!(
            config("--preset ax", options)?,
            (Method::BackwardEuler, ErrPreset::Conservative, 1e-5, 10e-12)
        );
        assert_eq!(
            config("--preset mx", ".options reltol=1e-3")?,
            (Method::SpiceTrap, ErrPreset::Liberal, 1e-3, 60e-12)
        );
        assert!(config("--preset mx", ".options reltol=-1").is_err());
        Ok(())
    }

    #[test]
    fn only_reduced_mx_relaxes_tight_deck_step_limits() -> Result<()> {
        for tran in ["1p 4n", "10p 4n 0 1p", "1p 4n 0 10p"] {
            let deck = zams_solve::parse_spice_str(
                &format!("step policy\nR1 a 0 1k\n.option reltol=1e-4\n.tran {tran}\n.end\n"),
                None,
            )?;
            let base = deck.transient_config()?;
            for args in [
                "",
                "--preset cx",
                "--preset cx --reduced-newton on",
                "--preset ax",
                "--preset ax --tral on",
                "--preset mx --reduced-newton off",
                "--preset mx --tral off",
                "--preset mx",
            ] {
                let mut flags =
                    parse_sim_flags(args.split_whitespace().map(str::to_owned).collect())?.unwrap();
                let solver = resolve_preset(MODE, Surface::Sim, &mut flags)?;
                let preset = solver.preset;
                let mut point = deck.clone();
                preset.configure_deck(&mut point, &flags)?;
                let mut config = point.transient_config()?;
                solver.configure_analysis(&mut config);
                preset.configure_steps(&mut config, point.tran_max_step(), &Default::default());
                assert_eq!(config.reduced_step_control, preset != Preset::Cx);
                let relax = preset == Preset::Mx;
                let expected = if relax {
                    6. * base.max_step
                } else {
                    base.max_step
                };
                assert_eq!(config.max_step, expected, "{args} .tran {tran}");
                assert_eq!(config.initial_step.to_bits(), base.initial_step.to_bits());
                assert_eq!(config.rtol, 1e-4);
            }
        }
        Ok(())
    }

    #[test]
    fn vx_only_relaxes_the_tstep_fallback() -> Result<()> {
        for tran in ["1p 4n", "10p 4n 0 1p", "1p 4n 0 10p"] {
            let deck = zams_solve::parse_spice_str(
                &format!("step policy\nR1 a 0 1k\n.tran {tran}\n.end\n"),
                None,
            )?;
            let base = deck.transient_config()?;
            for multiplier in [0.5, 6., 8.] {
                let env = zams_api::env::ZamsEnv {
                    max_step: multiplier,
                    ..Default::default()
                };
                let mut config = base.clone();
                config.reduced_newton = true;
                let policy = Preset::Vx.configure_steps(&mut config, deck.tran_max_step(), &env);
                let Some(zams_solve::ReducedPreset::Mx { reference_max_step }) = policy else {
                    panic!("missing VX reduced step policy");
                };
                assert!(config.reduced_step_control);
                assert_eq!(config.initial_step, base.initial_step);
                let cap = deck.tran_max_step().unwrap_or(f64::INFINITY);
                assert_eq!(config.max_step, (base.max_step * multiplier).min(cap));
                assert_eq!(reference_max_step, (base.max_step * 4.).min(cap));
            }
        }
        Ok(())
    }

    fn accepted_waveform(deck: &str, probes: &str, options: &str) -> Result<Vec<u8>> {
        let dir = Scratch::new()?;
        let path = dir.0.join("switch.sp");
        let wave = dir.0.join("switch.zwf");
        fs::write(&path, deck)?;
        let mut args = vec![
            "--netlist".into(),
            path.display().to_string(),
            "--probe".into(),
            probes.into(),
            "--wave-grid".into(),
            "accepted".into(),
            "--wave-out".into(),
            wave.display().to_string(),
        ];
        args.extend(options.split_whitespace().map(str::to_owned));
        run_with_output(args, || Ok(Box::new(io::sink())))?;
        Ok(fs::read(wave)?)
    }

    // The accepted grid records lossless f64 times and probe samples.
    fn convergence_waveform(deck: &str, probes: &str, method: &str) -> Result<Vec<u8>> {
        let run = |threads| {
            accepted_waveform(
                deck,
                probes,
                &format!("--method {method} --threads {threads}"),
            )
        };
        let serial = run(1)?;
        assert!(serial == run(4)?, "{method} differs at 4T");
        assert!(serial == run(8)?, "{method} differs at 8T");
        Ok(serial)
    }

    #[test]
    fn issue_2244_floating_pulse_rectifier() -> Result<()> {
        let deck = "rectifier on a floating pulse source, return tied to ground by Ri
V1 a b pulse(0 5 1u 10n 10n 5u 10u)
D1 a d dr
C2 d b 1u
R2 d b 1k
Ri b 0 1k
.model dr d is=1e-9
.tran 0.1u 30u
.meas tran vmax max v(d,b)
.end";
        for (ri, ohms) in [("1k", 1e3), ("1m", 1e-3), ("1g", 1e9)] {
            let deck = deck.replace("Ri b 0 1k", &format!("Ri b 0 {ri}"));
            for method in ["trap", "gear", "be", "trbdf2"] {
                let bytes = convergence_waveform(&deck, "v(d),v(b)", method)?;
                let mut wave = zams_cli::zwf::Reader::open(io::Cursor::new(bytes))?;
                let d = wave.samples(1, 0..wave.rows())?;
                let b = wave.samples(2, 0..wave.rows())?;
                let peak = d.iter().zip(&b).map(|(d, b)| d - b).fold(0., f64::max);
                assert!((peak - 4.59422).abs() < 1e-3, "{ri} {method} {peak}");
                // Ri is the sole return. Convert the default KCL tolerance
                // to volts across Ri before adding the voltage tolerance.
                for v in b {
                    assert!(v.abs() < 1e-6 + ohms * 1e-12, "{ri} {method} {v}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn issue_2255_algebraic_mos_folds() -> Result<()> {
        let schmitt = "CMOS Schmitt trigger, 10 us ramps
.model nm nmos (vto=1 kp=50u lambda=0.02)
.model pm pmos (vto=-1 kp=20u lambda=0.02)
vdd vdd 0 5
vi a 0 pulse(0 5 1u 10u 10u 5u 30u)
m1 n1 a 0 0 nm w=10u l=1u
m2 o a n1 0 nm w=10u l=1u
m3 vdd o n1 0 nm w=10u l=1u
m4 p1 a vdd vdd pm w=25u l=1u
m5 o a p1 vdd pm w=25u l=1u
m6 0 o p1 vdd pm w=25u l=1u
.tran 10n 60u
.meas tran tfall when v(o)=2.5 fall=1
.meas tran trise when v(o)=2.5 rise=1
.end";
        let sram = "6T SRAM cell, write 0, then write 1
.model nm nmos (vto=0.4 kp=200u lambda=0.05)
.model pm pmos (vto=-0.4 kp=80u lambda=0.05)
vdd vdd 0 1.2
vw wl 0 pulse(0 1.2 1n 50p 50p 1n 4n)
vb bl 0 pwl(0 0 3n 0 3.1n 1.2)
vbb blb 0 pwl(0 1.2 3n 1.2 3.1n 0)
mpu1 q qb vdd vdd pm w=0.2u l=0.1u
mpd1 q qb 0 0 nm w=0.4u l=0.1u
mpu2 qb q vdd vdd pm w=0.2u l=0.1u
mpd2 qb q 0 0 nm w=0.4u l=0.1u
max1 bl wl q 0 nm w=0.3u l=0.1u
max2 blb wl qb 0 nm w=0.3u l=0.1u
.nodeset v(q)=1.2 v(qb)=0
.tran 10p 8n
.meas tran q3 find v(q) at=3n
.meas tran q7 find v(q) at=7.5n
.end";
        // A second cross-coupled pair shares VDD but has no write port.
        // Its opposite stored value must survive both writes to the first cell.
        let two_latches = sram.replace(
            ".nodeset",
            "mph1 h hb vdd vdd pm w=0.2u l=0.1u
mnh1 h hb 0 0 nm w=0.4u l=0.1u
mph2 hb h vdd vdd pm w=0.2u l=0.1u
mnh2 hb h 0 0 nm w=0.4u l=0.1u
.nodeset v(h)=0 v(hb)=1.2",
        );
        let bytes = convergence_waveform(&two_latches, "v(q),v(h),v(hb)", "trbdf2")?;
        let mut wave = zams_cli::zwf::Reader::open(io::Cursor::new(bytes))?;
        let written = wave.samples(1, 0..wave.rows())?;
        assert!(
            written[0] > 1.19
                && written.iter().any(|&v| v < 0.01)
                && *written.last().unwrap() > 1.19
        );
        for (index, expected) in [(2, 0.), (3, 1.2)] {
            let held = wave.samples(index, 0..wave.rows())?;
            assert!(held.iter().all(|v| (v - expected).abs() < 3e-8));
        }

        for method in ["trap", "gear", "be", "trbdf2"] {
            // The same trip voltages must track a change in ramp slope.
            for (deck, ramp) in [
                (schmitt.to_string(), 10e-6),
                (schmitt.replace("10u 10u", "5u 5u"), 5e-6),
            ] {
                let bytes = convergence_waveform(&deck, "v(o)", method)?;
                let mut wave = zams_cli::zwf::Reader::open(io::Cursor::new(bytes))?;
                let times = wave.samples(0, 0..wave.rows())?;
                let volts = wave.samples(1, 0..wave.rows())?;
                let edges: Vec<_> = times
                    .windows(2)
                    .zip(volts.windows(2))
                    .filter(|(_, v)| (v[0] > 2.5) != (v[1] > 2.5))
                    .map(|(t, v)| {
                        crate::probe_core::crossing_coordinate(t[0], t[1], v[0], v[1], 2.5)
                    })
                    .collect();
                assert_eq!(edges.len(), 4, "{method} {edges:?}");
                // The unloaded fold is 3.14032 V into each 5 V ramp.
                let fall = 1e-6 + ramp * (3.14032 / 5.);
                let rise = fall + ramp + 5e-6;
                for (&time, expected) in edges.iter().zip([fall, rise, fall + 30e-6, rise + 30e-6])
                {
                    assert!((time - expected).abs() < 2e-9, "{method} {edges:?}");
                }
            }

            let bytes = convergence_waveform(sram, "v(q),v(qb)", method)?;
            let mut wave = zams_cli::zwf::Reader::open(io::Cursor::new(bytes))?;
            let times = wave.samples(0, 0..wave.rows())?;
            let q = wave.samples(1, 0..wave.rows())?;
            let qb = wave.samples(2, 0..wave.rows())?;
            for (time, value) in [(0., 1.2), (3e-9, 0.), (7.5e-9, 1.2)] {
                let i = times.partition_point(|&t| t < time);
                assert!((q[i] - value).abs() < 3e-8, "{method} {time} {}", q[i]);
                assert!((qb[i] - (1.2 - value)).abs() < 3e-8);
            }
        }
        Ok(())
    }

    #[test]
    fn issue_2259_high_voltage_precharge() -> Result<()> {
        let boost = "325 V boost stage, output capacitor precharged to 400 V
Vin in 0 325
L1 in d 500u
D1 d out dm
Cout out 0 220u
RL out 0 320
Vg g 0 PULSE(0 10 1u 50n 50n 2u 10u)
S1 d 0 g 0 sm
.model sm sw(ron=50m roff=10meg vt=5 vh=0.5)
.model dm d(is=1e-9 rs=20m cjo=100p)
.ic v(out)=400
.tran 50n 100u
.meas tran x avg v(out)
.end";
        let blocking = "blocking diode between a source and a precharged capacitor
Vin in 0 325
R1 in d 1
D1 d out dm
Cout out 0 1u
.model dm d
.ic v(out)=400
.tran 20n 1u
.meas tran x find v(out) at=1u
.end";
        for (deck, start, mean) in [
            (boost.to_string(), 400., 399.91),
            (blocking.to_string(), 400., 400.),
            (
                blocking.replace("325", "600").replace("400", "675"),
                675.,
                675.,
            ),
        ] {
            let bytes = convergence_waveform(&deck, "v(out)", "trap")?;
            let mut wave = zams_cli::zwf::Reader::open(io::Cursor::new(bytes))?;
            let times = wave.samples(0, 0..wave.rows())?;
            let volts = wave.samples(1, 0..wave.rows())?;
            assert_eq!(volts[0], start);
            let area: f64 = times
                .windows(2)
                .zip(volts.windows(2))
                .map(|(t, v)| (t[1] - t[0]) * (v[0] + v[1]) * 0.5)
                .sum();
            let avg = area / times.last().unwrap();
            assert!((avg - mean).abs() < 1e-3, "{avg}");
        }
        Ok(())
    }

    #[test]
    fn vx_honors_tmax_and_tracks_tight_reference_edges() -> Result<()> {
        use crate::probe_core::crossing_coordinate;
        use zams_cli::zwf::Reader;

        // A 20 ps print grid would hide the accepted steps and bias the edges.
        let edges = |options: &str, cap: f64| -> Result<_> {
            let deck = format!(
                "Clock driving an RC load
Vin in 0 PULSE(0 1 50p 8p 8p 180p 400p)
R1 in out 1k
C1 out 0 30f
.tran 20p 800p 0 {cap:e}
.end"
            );
            let bytes = accepted_waveform(&deck, "v(out)", options)?;
            let mut wave = Reader::open(io::Cursor::new(bytes))?;
            let times = wave.samples(0, 0..wave.rows())?;
            let volts = wave.samples(1, 0..wave.rows())?;
            assert_eq!(times.first(), Some(&0.));
            assert_eq!(times.last(), Some(&800e-12));
            let mut crossings = Vec::new();
            for (t, v) in times.windows(2).zip(volts.windows(2)) {
                let h = t[1] - t[0];
                assert!(h > 0. && h <= cap, "{options}: {h:e} vs {cap:e}");
                if (v[0] >= 0.5) != (v[1] >= 0.5) {
                    crossings.push(crossing_coordinate(t[0], t[1], v[0], v[1], 0.5));
                }
            }
            assert_eq!(crossings.len(), 4);
            Ok(crossings)
        };
        let reference = edges(
            "--preset cx --reltol 1e-7 --errpreset conservative",
            0.125e-12,
        )?;
        for (actual, expected) in edges("--preset vx", 2e-12)?.into_iter().zip(reference) {
            assert!(
                (actual - expected).abs() < 0.05e-12,
                "{actual:e} vs {expected:e}"
            );
        }
        Ok(())
    }

    #[test]
    fn vx_capped_steps_preserve_charge_on_a_weakly_grounded_plate() -> Result<()> {
        // Isolate the passive row of the clocked BSIM4 array. The bleed
        // transfers less than 1e-32 C over the entire transient.
        let deck = "Clocked capacitor plates
Va a 0 PULSE(0 1.2 200p 200p 200p 450p 1400p)
Vb b 0 PULSE(1.2 0 650p 200p 200p 300p 1500p)
C0 b top 80f
C1 a top 40f
Cpar top 0 120f
Roff top 0 1e24
.tran 5p 2.8n 0 0.5p
.end";
        let bytes = accepted_waveform(deck, "v(b),v(a),v(top)", "--preset vx")?;
        let mut wave = zams_cli::zwf::Reader::open(io::Cursor::new(bytes))?;
        let n = wave.rows();
        assert!(n > 5600);
        let b = wave.samples(1, 0..n)?;
        let a = wave.samples(2, 0..n)?;
        let top = wave.samples(3, 0..n)?;
        let charge = |i: usize| (240. * top[i] - 80. * b[i] - 40. * a[i]) * 1e-15;
        let initial = charge(0);
        assert!(initial.abs() > 90e-15);
        for i in 1..n as usize {
            assert!((charge(i) - initial).abs() <= 128. * f64::EPSILON * initial.abs());
        }
        Ok(())
    }

    #[test]
    fn vx_tmax_mos_mesh_accepted_states_are_zero_ulp_across_workers() -> Result<()> {
        let (deck, probes) = mos_pex_mesh()?;
        let run = |threads| {
            accepted_waveform(&deck, &probes, &format!("--preset vx --threads {threads}"))
        };
        // The lossless recording includes time and every mesh voltage, including signed zeros.
        let serial = run(1)?;
        let mut wave = zams_cli::zwf::Reader::open(io::Cursor::new(&serial))?;
        assert_eq!(wave.labels().len(), probes.split(',').count() + 1);
        let times = wave.samples(0, 0..wave.rows())?;
        assert_eq!(times.last(), Some(&2.4e-9));
        assert!(times.windows(2).all(|t| t[1] - t[0] <= 20e-12));
        for threads in [4, 8] {
            assert!(serial == run(threads)?, "VX differs at {threads}T");
        }
        Ok(())
    }

    #[test]
    fn mx_fourfold_ceiling_keeps_at_least_1024_intervals() {
        use zams_solve::Config;
        let base = Config {
            max_step: 1.,
            reduced_newton: true,
            ..Default::default()
        };
        for rtol in [1e-4, 2.5e-4, 5e-4, 1e-3] {
            for preset in [Preset::Cx, Preset::Ax, Preset::Mx] {
                let mut config = base.clone();
                config.rtol = rtol;
                let policy = preset.configure_steps(&mut config, None, &Default::default());
                assert_eq!(config.max_step, if preset == Preset::Mx { 6. } else { 1. });
                if preset == Preset::Mx {
                    // Edge resolution still uses the fourfold reference,
                    // even when quiet intervals take sixfold steps.
                    let Some(zams_solve::ReducedPreset::Mx { reference_max_step }) = policy else {
                        panic!("missing MX step policy");
                    };
                    assert_eq!(reference_max_step, 4.);
                    assert_eq!(4096. / reference_max_step, 1024.);
                }
            }
        }
        for mut config in [
            Config {
                adaptive: false,
                ..base.clone()
            },
            Config {
                reduced_newton: false,
                ..base.clone()
            },
            Config {
                white_noise_seed: Some(42),
                ..base.clone()
            },
            Config {
                noise_fmax: Some(1.),
                ..base
            },
        ] {
            Preset::Mx.configure_steps(&mut config, None, &Default::default());
            assert_eq!(config.max_step, 1.);
        }
    }

    #[test]
    fn profile_counts_rounded_ceiling_but_excludes_shortened_steps() {
        assert!(hit_max_step(0., 1., 1.));
        assert!(!hit_max_step(0., 1_f64.next_down(), 1.));
        let start = 2f64.powi(38);
        let ceiling = 0.9999847412109375;
        let horizon = start + ceiling;
        assert!(horizon - start > ceiling);
        assert!(hit_max_step(start, horizon.next_down(), ceiling));
        assert!(!hit_max_step(
            start,
            horizon.next_down().next_down(),
            ceiling
        ));
        assert!(!hit_max_step(start, horizon, ceiling));
    }

    #[test]
    fn transient_preset_defaults_and_explicit_overrides() -> Result<()> {
        let parse = |args: &str| -> Result<_> {
            let mut flags =
                parse_sim_flags(args.split_whitespace().map(str::to_owned).collect())?.unwrap();
            let solver = resolve_preset(MODE, Surface::Sim, &mut flags)?;
            let (preset, fmax) = (solver.preset, solver.rc_fmax);
            Ok((
                (preset != Preset::Cx, fmax),
                (solver.reduced_mode == ReducedMode::On, solver.step_ladder),
                crate::on_off(&flags, "--tral")?,
            ))
        };
        assert_eq!(parse("")?, ((false, None), (false, false), None));
        assert_eq!(parse("--preset cx")?, parse("")?);
        assert_eq!(parse("--preset ax")?, ((true, None), (true, true), None));
        assert_eq!(
            parse("--preset mx")?,
            ((true, Some(1e10)), (true, true), None)
        );
        assert_eq!(
            parse("--preset mx --tral on")?,
            ((true, Some(1e10)), (true, true), Some(true))
        );
        assert_eq!(
            parse("--tral off --preset mx --reduced-newton off")?,
            ((true, Some(1e10)), (false, true), Some(false))
        );
        assert_eq!(
            parse("--preset ax --tral on")?,
            ((true, None), (true, true), Some(true))
        );
        for invalid in [
            "--preset other",
            "--rc-fmax 0",
            "--rc-fmax -1",
            "--preset mx --rc-fmax NaN",
        ] {
            assert!(parse(invalid).is_err(), "{invalid}");
        }
        Ok(())
    }

    #[test]
    fn preset_cx_and_reduced_newton_off_preserve_transient_zero_ulp() -> Result<()> {
        use zams_solve::{CircuitBuilder, Config, Source, GROUND};
        let run = |args: &str, workers| -> Result<Vec<u64>> {
            let args = format!("{args} --threads {workers}");
            let mut flags =
                parse_sim_flags(args.split_whitespace().map(str::to_owned).collect())?.unwrap();
            let solver = resolve_preset(MODE, Surface::Sim, &mut flags)?;
            let (preset, fmax) = (solver.preset, solver.rc_fmax);
            assert!(preset == Preset::Cx && fmax.is_none() && !flags.contains_key("--chord-depth"));
            let (reduced_newton, step_ladder) =
                (solver.reduced_mode == ReducedMode::On, solver.step_ladder);
            assert!(!reduced_newton && !step_ladder);
            let h = 2f64.powi(-30);
            let mut b = CircuitBuilder::new();
            let pin = b.node("pin");
            let mid = b.node("mid");
            b.current(GROUND, pin, Source::Pwl(vec![(0., 0.), (8. * h, 1e-4)]));
            b.diode(pin, GROUND, 1e-6, 0.026);
            b.resistor(pin, mid, 100.);
            b.resistor(mid, GROUND, 100.);
            b.capacitor(mid, GROUND, 1e-12);
            let config = Config {
                reduced_newton,
                step_ladder,
                initial_step: h,
                max_step: h,
                adaptive: false,
                osdi_workers: crate::analysis::threads(&flags)?,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
            let mut trace = Vec::new();
            while sim.time < 8. * h {
                let step = sim.step(8. * h)?.0;
                trace.push(step.end.to_bits());
                trace.extend(
                    step.stage
                        .iter()
                        .chain(step.last.iter())
                        .map(|v| v.to_bits()),
                );
            }
            Ok(trace)
        };
        let baseline = run("", 1)?;
        for workers in [1, 4, 8, 12, 20] {
            for args in ["", "--preset cx", "--reduced-newton off"] {
                assert_eq!(run(args, workers)?, baseline, "{args} --threads {workers}");
            }
        }
        Ok(())
    }

    #[test]
    fn osdi_bypass_preset_defaults_respect_explicit_switches() -> Result<()> {
        let parse = |args: &str| -> Result<_> {
            let mut flags =
                parse_sim_flags(args.split_whitespace().map(str::to_owned).collect())?.unwrap();
            apply_preset(&mut flags)?;
            crate::on_off(&flags, "--osdi-bypass")
        };
        assert_eq!(parse("")?, None);
        // Reduced Newton must not implicitly opt the circuit into OSDI bypass.
        for preset in ["cx", "ax", "mx"] {
            assert_eq!(parse(&format!("--preset {preset}"))?, None);
            assert_eq!(
                parse(&format!("--preset {preset} --reduced-newton on"))?,
                None
            );
            assert_eq!(
                parse(&format!("--reduced-newton off --preset {preset}"))?,
                None
            );
        }
        Ok(())
    }

    #[test]
    fn preset_chord_depth_and_tral_radius_respect_overrides() -> Result<()> {
        let parse = |args: &str| -> Result<_> {
            let mut flags =
                parse_sim_flags(args.split_whitespace().map(str::to_owned).collect())?.unwrap();
            let solver = resolve_preset(MODE, Surface::Sim, &mut flags)?;
            Ok((
                solver.chord_depth,
                solver.tral_defaults.rho_v,
                solver.tral_defaults.certify,
            ))
        };
        let radius = TralConfig::default().rho_v;
        assert_eq!(parse("")?, (None, radius, true));
        assert_eq!(parse("--preset cx")?, parse("")?);
        assert_eq!(parse("--preset ax")?, (Some(3), radius, true));
        assert_eq!(parse("--preset mx")?, (None, 2.5e-4, true));
        for removed in [
            "--tral-certify off",
            "--chord-depth 1",
            "--chord-depth 4 --preset ax",
        ] {
            assert!(parse(removed).is_err());
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_switch_defaults_off_and_accepts_bare_or_explicit_values() -> Result<()> {
        let parse = |args: &[&str]| -> Result<bool> {
            let mut flags = parse_sim_flags(args.iter().map(|&s| s.to_owned()).collect())?.unwrap();
            Ok(resolve_preset(MODE, Surface::Sim, &mut flags)?.reduced_mode == ReducedMode::On)
        };
        assert!(!parse(&[])?);
        assert!(parse(&["--reduced-newton", "--profile"]).is_err());
        assert!(parse(&["--reduced-newton", "on"])?);
        assert!(!parse(&["--reduced-newton", "off"])?);
        assert!(parse(&["--reduced-newton", "yes"]).is_err());
        Ok(())
    }

    #[test]
    fn reduced_newton_auto_is_explicit_and_keeps_preset_defaults() -> Result<()> {
        let parse = |args: &str| {
            let mut flags =
                parse_sim_flags(args.split_whitespace().map(str::to_owned).collect())?.unwrap();
            Ok::<_, Box<dyn std::error::Error>>(
                resolve_preset(MODE, Surface::Sim, &mut flags)?.reduced_mode,
            )
        };
        for (args, expected) in [
            ("", ReducedMode::Off),
            ("--preset cx", ReducedMode::Off),
            ("--preset ax", ReducedMode::On),
            ("--preset mx", ReducedMode::On),
            ("--reduced-newton on", ReducedMode::On),
            ("--preset ax --reduced-newton off", ReducedMode::Off),
        ] {
            assert_eq!(parse(args)?, expected, "{args}");
        }
        for args in [
            "--reduced-newton auto",
            "--preset mx --reduced-newton auto",
            "--reduced-newton Auto",
            "--reduced-newton yes",
        ] {
            let error = parse(args).unwrap_err().to_string();
            assert!(error.contains("requires off or on"), "{error}");
        }
        Ok(())
    }

    #[test]
    fn step_ladder_follows_reduced_newton_unless_explicitly_set() -> Result<()> {
        for (preset, ladder) in [("cx", false), ("ax", true), ("mx", true), ("vx", true)] {
            for mode in ["off", "on"] {
                let mut flags = parse_sim_flags(
                    ["--preset", preset, "--reduced-newton", mode]
                        .map(str::to_owned)
                        .into(),
                )?
                .unwrap();
                let solver = resolve_preset(MODE, Surface::Sim, &mut flags)?;
                assert_eq!(solver.step_ladder, ladder);
                assert_eq!(solver.reduced_mode == ReducedMode::On, mode == "on");
            }
        }
        for mode in ["off", "on", "sqrt2", "yes"] {
            assert!(parse_sim_flags(vec!["--step-ladder".into(), mode.into()]).is_err());
        }
        Ok(())
    }

    #[test]
    fn startup_timings_preserve_integer_nanoseconds() {
        let timings = StartupTimings {
            parse: Duration::from_nanos(1),
            osdi_load: Duration::ZERO,
            qualify: Duration::from_micros(2),
            build: Duration::from_nanos(3),
            solve: Duration::from_nanos((1 << 53) + 1),
        };
        assert_eq!(
            timings.json(),
            r#"{"parse_ns":1,"osdi_load_ns":0,"qualify_ns":2000,"build_ns":3,"solve_ns":9007199254740993}"#
        );
    }

    #[test]
    fn sweep_time_labels_reserve_later_axes_and_keep_sample_time_unique() {
        assert_eq!(
            waveform_labels(&["time_s".into()]),
            ["sweep_time_s", "time_s"]
        );
        let axes = ["time_s", "sweep_time_s_2", "sweep_time_s"].map(String::from);
        let labels = waveform_labels(&axes);
        assert_eq!(axes[0], "time_s");
        assert_eq!(
            labels,
            ["sweep_time_s_3", "sweep_time_s_2", "sweep_time_s", "time_s"]
        );
    }

    #[test]
    fn scientific_csv_matches_exact_rounding() {
        let check = |value: f64| {
            let mut line = String::new();
            append_scientific(&mut line, value);
            assert_eq!(line, format!("{value:.17e}"), "{:x}", value.to_bits());
        };
        let mut state = 0x7d3b_a123_8ad1_f352_u64;
        for e in -51..=51 {
            let base = ((1023 + e) as u64) << 52;
            check(f64::from_bits(base));
            check(f64::from_bits(base - 1));
            for _ in 0..256 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                check(f64::from_bits(base | (state & 0x800f_ffff_ffff_ffff)));
            }
        }
        for e in -17..=17 {
            let value = 10_f64.powi(e);
            check(value.next_down());
            check(value);
            check(value.next_up());
        }
        for value in [
            0.,
            -0.,
            f64::INFINITY,
            f64::NAN,
            f64::MAX,
            f64::MIN_POSITIVE,
        ] {
            check(value);
        }
    }

    #[test]
    fn transient_csv_bytes() -> io::Result<()> {
        let mut csv = TransientCsv::new(Vec::new());
        csv.start_run(&["time_s", "v(a,b)"].map(String::from), &[])?;
        csv.sample(&[0., -0.])?;
        csv.sample(&[0.25, 0.])?;
        assert_eq!(
            csv.out,
            b"time_s,\"v(a,b)\"\n\
              0.00000000000000000e0,-0.00000000000000000e0\n\
              2.50000000000000000e-1,0.00000000000000000e0\n"
        );

        let mut csv = TransientCsv::new(Vec::new());
        let labels = ["step", "temp", "time_s", "i(src)"].map(String::from);
        csv.start_run(&labels, &[-0., f64::NAN])?;
        csv.sample(&[0., 1.])?;
        csv.sample(&[1., -0.])?;
        csv.start_run(&labels, &[0., 25.])?;
        csv.sample(&[0., 0.])?;
        assert_eq!(
            csv.out,
            b"step,temp,time_s,i(src)\n\
              -0.00000000000000000e0,,0.00000000000000000e0,1.00000000000000000e0\n\
              -0.00000000000000000e0,,1.00000000000000000e0,-0.00000000000000000e0\n\
              0.00000000000000000e0,2.50000000000000000e1,0.00000000000000000e0,0.00000000000000000e0\n"
        );
        Ok(())
    }

    #[test]
    fn transient_csv_reuses_sweep_prefix_and_preserves_missing_coordinates() {
        let mut line = String::new();
        append_csv_fields(&mut line, &[f64::NAN, 2., f64::NAN]);
        let prefix = line.len();
        for sample in [[-0., f64::MAX], [1., 0.]] {
            line.truncate(prefix);
            append_csv_fields(&mut line, &sample);
            assert_eq!(
                line,
                format!(
                    "NaN,2.00000000000000000e0,,{:.17e},{:.17e}",
                    sample[0], sample[1]
                )
            );
        }
        line.clear();
        append_csv_fields(&mut line, &[0., -1.]);
        assert_eq!(line, "0.00000000000000000e0,-1.00000000000000000e0");
    }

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
