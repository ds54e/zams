//! Ordered qualification using the same CSV bytes as the simulation commands.
use crate::probe_core::{phase_near, waveform_labels, PrintGrid, PrintSample};
use crate::sim::append_csv_fields;
use crate::solver_options::{resolve_preset, Preset, SolverOptions, Surface, MODE};
use crate::wave::raw;
use crate::{
    compile,
    deck::{self, LoadedDeck},
    measure, parse_flags, quoted, sample_number, sim, Result, Scratch, JSON_V1_PREFIX,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;
use zams_cli::cosim_config::reader::Json;
use zams_solve::{
    incremental_cache::{PrefixCacheKey, PrefixCacheStore, PrefixInputs},
    Node, Simulator,
};

mod erc;
mod osdi_audit;
mod si;
mod si_channel;
mod si_run;
mod sta_paths;
mod stat_scope;

pub(super) fn scope_mode(args: &[String]) -> bool {
    args.first().is_some_and(|s| s == "scope")
        && (!Path::new("scope").is_file()
            || args.get(1).is_some_and(|s| !s.starts_with('-'))
            || args
                .iter()
                .any(|s| matches!(s.as_str(), "--variation" | "--seed")))
}

const HELP: &str = r#"Usage: zams check --manifest FILE [--threads N] [--thread-set 1,4] [--json] [--osdi PATH]
       zams check --netlist FILE [--analysis tran|dc|ac|noise] [--probe EXPR] [--golden-csv FILE]
                  [--grid-mode strict|pwl] [--max-abs-v VOLTS] [--max-abs-a AMPS]
                  [--thread-set 1,4] [--preset cx|ax] [--json] [--osdi PATH]

The two modes above accept --incremental --cache-dir DIR [--prefix-time SEC] [--verify-cold].

       zams check --osdi-audit DECK [--osdi FILE] [--instance NAME] [--vdd V]
                  [--temps -40,27,125] [--threads 1|4] [--json]
  Isolate one four-terminal OSDI MOS (D G S B) from a SPICE deck. Use --instance
  for multiple devices. Supply a trusted OSDI library here or in the deck.
  Sweep 25 gate, drain, reverse and body biases per temperature (default VDD 1.2 V).
  Give three increasing Celsius values. --threads selects which run is compared
  first. Both 1 and 4 workers run and must agree bit for bit.
  Require finite currents, charges and Jacobians, DC residual <= 1e-12, continuous
  bias and temperature trends and D/S symmetry. Compare terminal gm/gds/gmb with
  central differences (10 uV, 1 pS absolute + 0.1% relative). Check gds from both
  common-mode invariance and the direct drain derivative. Exit 1 on audit failure.

       zams check scope DECK [--variation process|mismatch|both] [--seed N] [--json]
  Audit active element values and sibling draw sharing without solving the circuit.
  Check both families by default (seed 0). Global SPICE parameters count as process,
  local draws as mismatch. Exit 1 for silent draws or broken instance scoping.

       zams check --erc DECK [--rules LIST] [--threads N] [--json] [--osdi PATH]
  --rules LIST  Comma-separated floating_gate,level_shifter,bulk_diode,dyn_highz,
                dyn_dcpath,dyn_floatdcpath,dyn_nodecap,slew (default these eight).
                Opt in to disconnected_port,isolated_rail or both with pex_ports.
                Check any declared port (e.g. VCTRL.t2), including signal nets.
  --ignore-port GLOB  Waive both port rules by local name (* and ?, repeatable).
  --g-min S     Minimum equivalent DC conductance G_th to clamped drives (1n).
                dyn_highz fails below g_min * (1 - 1e-9) for at least --t-min.
                Uses passive branches and small-signal gds, excluding GMIN and
                capacitors. Ideal voltage sources and inductors are DC shorts.
                Waive nodes relying on active gm + gmb feedback or charge transfer
                (source followers, switched-capacitor virtual grounds).
                Exact elimination covers up to 256 free nodes per component.
                Unresolved conductance bounds are INCONCLUSIVE (exit 5).
  --i-min A     Current limit (1m).
  --t-min SEC   Minimum duration (1n). The solver takes steps at most half this long.
  --cap-min F --cap-max F      Node capacitance limits (0 to 1n).
  --slew-min SEC --slew-max SEC  10–90% transition limits (0 to 10n).
  --vdd V       Full swing for slew (default highest source level).
  --node NAME   Limit high impedance, capacitance and slew checks to this node.
  --parasitics FILE  Include SPEF or DSPF wiring in ERC connectivity and simulation.
       zams check --sta-paths FILE.json [--min-paths N] [--sdf FILE] [--threads N]
                  [--max-step SEC] [--stop SEC] [--json] [--osdi PATH]
  Compare frozen OpenSTA paths with standalone ngspice. Emit zams.sta_paths/1.
  Defaults require 100 distinct endpoints, a 1 ps maximum step and a 4 ns stop.
  --preset is incompatible with coupled SPEF signoff.
       zams check si FILE.json [--json]
  Grade measured signal-integrity intervals against masks. Runs no simulation.
  {"schema_version":1,"measurements":[
    {"name":"rx","metric":"eye_height","interval":[0.21,0.24],"mask":{"lower":0.2}}]}
  metric        passivity (largest singular value), tdr or zmask (ohm),
                eye_height (V) or eye_width (s). name defaults to metric.
  interval      Measured [lo,hi] including tolerance. mask takes lower and/or upper.
  PASS needs the whole interval inside the inclusive mask, FAIL the whole interval
  outside. An interval straddling an edge is INCONCLUSIVE (exit 5).
       zams check si SPEC.json [--channel FILE.sNp] [--json]
  Fit a Touchstone channel (1 to 64 ports) and grade the model against masks.
  {"schema_version":1,"channel":"link.s4p","thru":[2,1],"aggressors":[[2,3]],
   "bit_rate_hz":1e10,"rise_s":1e-11,"masks":{"il_nyquist_db":{"upper":6},
   "rl_db":[{"hz":2e9,"lower":10}],"eye_height_v":{"lower":0.4}}}
  channel       Path relative to SPEC.json. --channel overrides it.
  thru          [out,in] ports, default [2,1]. aggressors lists further [out,in] pairs.
  bit_rate_hz   Or ui_s. rise_s is the linear launch edge (default 0).
  masks         Or limits. il, rl and xtalk take NAME_nyquist_db, or NAME_db with an
                array of hz points. pulse_peak_v and eye_height_v assume a 1 V launch.
                Eye height is the main cursor minus all ISI and crosstalk cursors.
  Intervals carry the fit error over the measured band. Bad channels exit 3.

Qualify SPICE or Spectre decks in manifest order. Use schema_version 2.
Each case needs a unique name and a netlist. Paths are relative to the manifest.
Use --osdi for trusted model libraries shared by all cases (repeatable).

Example JSON manifest
  {"schema_version":2,"cases":[
    {"name":"step","netlist":"step.sp","analysis":"tran","grid_mode":"pwl",
     "golden_csv":"ref.csv","meas":[{"name":"delay","min":0,"max":1e-9},
       {"name":"level","target":1,"abs_tol":0.001,"rel_tol":0.01}]}
  ]}
  analysis       tran (default), dc, ac or noise. Use the corresponding command's
                 CSV columns. For AC, supply a probe and magnitude or magnitude_db
                 and/or phase_deg, or the full ac CSV. Noise uses PSD columns.
  grid_mode      strict (default) or interpolate (alias pwl). The reference must
                 cover every candidate sample. Both grids contribute breakpoints.
  meas           Check each matching .meas result (tran, dc, ac) at every point.
                 Target error limit is abs_tol + rel_tol * abs(target).
  Tolerances     max_abs_v defaults to 0.002 V (maximum). Current error uses
                 max(1 nA, 1% of reference), optionally capped by max_abs_a.
                 AC limits are max_abs_db 0.1 and max_abs_deg 1 (wrapped).
                 Noise uses max_noise_pct 1 (percent).
                 Explicit limits may only tighten these tolerances.
                 Mixed units are reported separately in max_error_by_unit.

  --probe EXPR             Comma-separated sim probes, e.g. v(in),v(out).
                           Defaults to golden probes or all named sim signals.
  --golden-csv FILE        Match CSV by signal name on the selected analysis grid.
  --max-abs-v VOLTS        Maximum voltage error (default 0.002 V, zero allowed).
  --max-abs-a AMPS         Additional absolute current error cap.
  --threads N              Solver workers per run (1..256, default 1).
  --thread-set    Run at 1 and each distinct additional worker count,
                           including --threads if supplied.
                           Require identical waveform CSV SHA-256 (0 ULP).
  --incremental            Save or resume a checkpoint for each sweep point.
                           cache_hit is true when every point and worker count
                           resumed. Hits include speedup_vs_cold in the report.
  --cache-dir DIR          Required with --incremental. Holds up to 128 checkpoints.
  --prefix-time SEC        Stop strictly inside the transient (e.g. 5e-9).
                           Overrides prefix_time in seconds set per case or
                           for the whole manifest. Defaults to tstop/2.
  --verify-cold            Also simulate from zero with the same prefix stop.
                           Require identical full CSV SHA-256 (0 ULP).
                           Speedup uses measured times with this flag. Otherwise
                           it uses the saved prefix solve time to estimate cold time.
  --json                   Print a schema v1 summary. Unmeasured gates are null.
COMPLETED (exit 0) means a clean smoke run without assertions. PASS (exit 0)
requires a successful golden, meas bound, determinism or cold check.
Exit 1 for any FAIL, 2 for usage errors, 5 for INCONCLUSIVE (missing evidence)."#;

#[derive(Default)]
struct Case {
    name: String,
    netlist: PathBuf,
    probe: Option<String>,
    golden_csv: Option<PathBuf>,
    preset: Option<String>,
    prefix_time: Option<f64>,
    checks: Checks,
}

#[derive(Default, Clone, Copy, PartialEq)]
enum Analysis {
    #[default]
    Tran,
    Dc,
    Ac,
    Noise,
}

impl Analysis {
    fn parse(value: &str) -> Result<Self> {
        match value.to_ascii_lowercase().as_str() {
            "tran" | ".tran" => Ok(Self::Tran),
            "dc" | ".dc" => Ok(Self::Dc),
            "ac" | ".ac" => Ok(Self::Ac),
            "noise" | ".noise" => Ok(Self::Noise),
            _ => Err("analysis requires tran, dc, ac or noise".into()),
        }
    }

    fn command(self) -> &'static str {
        match self {
            Self::Tran => "sim",
            Self::Dc => "dc",
            Self::Ac => "ac",
            Self::Noise => "noise",
        }
    }
}

const MAX_ABS_V: f64 = 0.002;
const MAX_ABS_DB: f64 = 0.1;
const MAX_ABS_DEG: f64 = 1.;
const MAX_NOISE_PCT: f64 = 1.;

#[derive(Default)]
struct Checks {
    analysis: Analysis,
    interpolate: Option<bool>,
    meas: Vec<Bound>,
    max_abs_v: Option<f64>,
    max_abs_a: Option<f64>,
    max_abs_db: Option<f64>,
    max_abs_deg: Option<f64>,
    max_noise_pct: Option<f64>,
}

fn grid_mode(value: &str) -> Result<bool> {
    match value {
        "strict" | "exact" => Ok(false),
        "interpolate" | "pwl" => Ok(true),
        _ => Err("grid_mode requires strict, interpolate or pwl".into()),
    }
}

struct Bound {
    name: String,
    requirement: Requirement,
}

#[derive(Clone, Copy)]
enum Requirement {
    Range { min: f64, max: f64 },
    Target { target: f64, limit: f64 },
}

impl Bound {
    fn parse(json: &mut Json<'_>) -> Result<Self> {
        let mut name = String::new();
        let (mut min, mut max, mut target, mut abs, mut rel) = (None, None, None, None, None);
        json.object(|key, j| {
            match key {
                "name" => name = j.string()?.to_ascii_lowercase(),
                "min" => min = Some(j.finite()?),
                "max" => max = Some(j.finite()?),
                "target" => target = Some(j.finite()?),
                "abs_tol" => abs = Some(j.nonnegative()?),
                "rel_tol" => rel = Some(j.nonnegative()?),
                _ => return Err(format!("unknown meas field {key:?}").into()),
            }
            Ok(())
        })?;
        if name.is_empty() || name.contains(char::is_whitespace) {
            return Err("expected a .meas name".into());
        }
        let range = min.is_some() || max.is_some();
        let tolerance = abs.is_some() || rel.is_some();
        let requirement = match target {
            None if range && !tolerance => {
                let min = min.unwrap_or(f64::MIN);
                let max = max.unwrap_or(f64::MAX);
                if min > max {
                    return Err(format!("invalid .meas bounds for {name}").into());
                }
                Requirement::Range { min, max }
            }
            Some(target) if !range && tolerance => {
                let limit = abs.unwrap_or(0.) + rel.unwrap_or(0.) * target.abs();
                if !limit.is_finite() {
                    return Err(format!("invalid .meas bounds for {name}").into());
                }
                Requirement::Target { target, limit }
            }
            _ => return Err("meas requires min/max or target with abs_tol and/or rel_tol".into()),
        };
        Ok(Self { name, requirement })
    }
}

fn input(path: &Path) -> io::Result<File> {
    if !path.is_file() {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!(
                "missing input file or not a regular file: {}",
                path.display()
            ),
        ));
    }
    File::open(path)
        .map_err(|e| io::Error::new(e.kind(), format!("cannot open {}: {e}", path.display())))
}

/// Read a manifest or measurement file of at most 64 MiB.
fn input_text(path: &Path) -> io::Result<String> {
    use io::ErrorKind::{InvalidInput, NotADirectory, NotFound};
    crate::source_text::read_bounded_regular_string(path, crate::source_text::MAX_CONFIG_BYTES)
        .map_err(|e| {
            let file = path.display();
            let reason = match e.kind() {
                NotFound | NotADirectory | InvalidInput => {
                    format!("missing input file or not a regular file: {file}")
                }
                _ => format!("cannot read {file}: {e}"),
            };
            io::Error::new(e.kind(), reason)
        })
}

fn prefix_seconds(time: f64) -> Result<f64> {
    if !time.is_finite() || time <= 0. {
        return Err("prefix_time must be finite and positive".into());
    }
    Ok(time)
}

fn manifest_case(json: &mut Json<'_>, base: &Path) -> Result<Case> {
    let mut case = Case::default();
    let checks = &mut case.checks;
    json.object(|key, j| {
        match key {
            "name" => case.name = j.string()?,
            "netlist" => case.netlist = base.join(j.string()?),
            "probe" => case.probe = Some(j.string()?),
            "golden_csv" => case.golden_csv = Some(base.join(j.string()?)),
            "analysis" => checks.analysis = Analysis::parse(&j.string()?)?,
            "grid_mode" => checks.interpolate = Some(grid_mode(&j.string()?)?),
            "meas" | "meas_checks" | "meas_bounds" => checks.meas.extend(j.array(Bound::parse)?),
            "max_abs_v" => checks.max_abs_v = Some(sample_number(key, j.number()?)?),
            "max_abs_a" => checks.max_abs_a = Some(sample_number(key, j.number()?)?),
            "max_abs_db" => checks.max_abs_db = Some(sample_number(key, j.number()?)?),
            "max_abs_deg" => checks.max_abs_deg = Some(sample_number(key, j.number()?)?),
            "max_noise_pct" => checks.max_noise_pct = Some(sample_number(key, j.number()?)?),
            "prefix_time" => {
                case.prefix_time = Some(prefix_seconds(sample_number("prefix_time", j.number()?)?)?)
            }
            "preset" => case.preset = Some(j.string()?),
            _ => return Err(format!("unknown manifest case key {key:?}").into()),
        }
        Ok(())
    })?;
    Ok(case)
}

fn manifest(path: &Path) -> Result<Vec<Case>> {
    let base = path.parent().unwrap_or(Path::new("."));
    let text = input_text(path)?;
    let mut json = Json::new(&text, "check manifest");
    let mut cases = Vec::new();
    let mut prefix_time = None;
    let mut v2 = false;
    let mut interpolate = None;
    json.object(|key, j| {
        match key {
            "schema_version" => match j.number() {
                Ok("1") => return Err("legacy v1 check manifest: migrate to schema_version 2 and use unit-specific tolerances".into()),
                Ok("2") => v2 = true,
                _ => return Err("unsupported manifest schema_version (expected 2)".into()),
            },
            "grid_mode" => interpolate = Some(grid_mode(&j.string()?)?),
            "prefix_time" => {
                prefix_time = Some(prefix_seconds(sample_number("prefix_time", j.number()?)?)?)
            }
            "cases" => cases = j.array(|j| manifest_case(j, base))?,
            _ => return Err(format!("unknown manifest key {key:?}").into()),
        }
        Ok(())
    })?;
    if !v2 {
        return Err("missing manifest schema_version: migrate to schema_version 2".into());
    }
    if !json.rest().is_empty() || cases.is_empty() {
        return Err("expected one manifest with a nonempty cases array".into());
    }
    for case in &mut cases {
        case.prefix_time = case.prefix_time.or(prefix_time);
        case.checks.interpolate = case.checks.interpolate.or(interpolate);
    }
    Ok(cases)
}

fn validate(cases: &[Case]) -> Result<()> {
    let mut names = BTreeSet::new();
    for case in cases {
        if case.name.trim().is_empty() || case.name.contains(char::is_control) {
            return Err("missing or invalid case name".into());
        }
        if !names.insert(&case.name) {
            return Err(format!("duplicate case name {:?}", case.name).into());
        }
        if case.netlist.as_os_str().is_empty() {
            return Err(format!("missing netlist for {:?}", case.name).into());
        }
        Preset::parse(MODE, Surface::Check, case.preset.as_deref())
            .map_err(|_| "preset requires cx or ax")?;
        let checks = &case.checks;
        for (field, value, maximum) in [
            ("max_abs_v", checks.max_abs_v, MAX_ABS_V),
            ("max_abs_a", checks.max_abs_a, f64::MAX),
            ("max_abs_db", checks.max_abs_db, MAX_ABS_DB),
            ("max_abs_deg", checks.max_abs_deg, MAX_ABS_DEG),
            ("max_noise_pct", checks.max_noise_pct, MAX_NOISE_PCT),
        ] {
            if let Some(value) = value {
                if case.golden_csv.is_none() {
                    return Err(format!("{field} requires a golden CSV").into());
                }
                if value < 0. {
                    return Err(format!("{field} must be nonnegative").into());
                }
                if value > maximum {
                    return Err(format!("{field} cannot exceed {maximum}").into());
                }
            }
        }
        if (checks.analysis != Analysis::Ac
            && (checks.max_abs_db.is_some() || checks.max_abs_deg.is_some()))
            || (checks.analysis != Analysis::Noise && checks.max_noise_pct.is_some())
            || (matches!(checks.analysis, Analysis::Ac | Analysis::Noise)
                && (checks.max_abs_v.is_some() || checks.max_abs_a.is_some()))
            || (checks.analysis != Analysis::Tran && case.preset.is_some())
        {
            return Err(format!("incompatible tolerance or preset for {:?}", case.name).into());
        }
        if let Some(selection) = &case.probe {
            if checks.analysis == Analysis::Noise {
                crate::rf::voltage_nodes(selection)?;
                continue;
            }
            let mut unique = BTreeSet::new();
            for label in deck::probe::list(selection) {
                if !unique.insert(deck::Probe::waveform(label)?.to_string()) {
                    return Err(format!("duplicate probe {label:?}").into());
                }
            }
        }
    }
    Ok(())
}

fn thread_counts(flags: &BTreeMap<String, String>) -> Result<Vec<usize>> {
    let mut counts = Vec::new();
    if let Some(list) = flags.get("--thread-set") {
        for token in list.split(',') {
            let n = crate::analysis::worker_count("--thread-set", token.trim())?;
            if counts.contains(&n) {
                return Err("--thread-set requires distinct counts in 1..256".into());
            }
            counts.push(n);
        }
        if counts.len() < 2 || counts[0] != 1 {
            return Err("expected --thread-set 1,N with N > 1".into());
        }
    }
    if flags.contains_key("--threads") {
        let workers = crate::analysis::threads(flags)?;
        if !counts.contains(&workers) {
            counts.push(workers);
        }
    } else if counts.is_empty() {
        counts.push(1);
    }
    Ok(counts)
}

// Signal names occupy one CSV record. Decode quoted commas and doubled
// quotes before interpreting probe syntax or checking for duplicate names.
fn header_fields(line: &str) -> Result<Vec<String>> {
    let mut fields = Vec::new();
    let mut chars = line.trim().chars().peekable();
    loop {
        let mut field = String::new();
        while chars.next_if(|ch| ch.is_whitespace()).is_some() {}
        if chars.next_if_eq(&'"').is_some() {
            loop {
                let ch = chars.next().ok_or("unterminated quoted CSV header")?;
                if ch == '"' && chars.next_if_eq(&'"').is_none() {
                    break;
                }
                field.push(ch);
            }
            while chars.next_if(|ch| ch.is_whitespace()).is_some() {}
            if chars.peek().is_some_and(|&ch| ch != ',') {
                return Err("unexpected text after quoted CSV header".into());
            }
        } else {
            while let Some(ch) = chars.next_if(|&ch| ch != ',') {
                if ch == '"' {
                    return Err("unexpected quote in CSV header".into());
                }
                field.push(ch);
            }
        }
        fields.push(field.trim().to_ascii_lowercase());
        if chars.next().is_none() {
            return Ok(fields);
        }
    }
}

// A sweep prefix (if present) identifies independent curves. Never form
// a segment between points from different parameter values or outer biases.
const OPERATING_POINT: &str = "#op";

struct Header {
    axes: Vec<String>,
    signals: Vec<String>,
}

impl Header {
    fn read(csv: &mut impl BufRead, analysis: Analysis) -> Result<Self> {
        let mut line = String::new();
        csv.read_line(&mut line)?;
        let mut axes = header_fields(crate::strip_bom(&line))?;
        if analysis == Analysis::Dc && axes.iter().any(|s| s == OPERATING_POINT) {
            return Err("reserved operating point coordinate in CSV".into());
        }
        let axis = match analysis {
            Analysis::Tran => axes
                .iter()
                .rposition(|s| matches!(s.as_str(), "time_s" | "time")),
            // Rebuilt DC sweeps and stepped operating points use the actual
            // sweep names. The last coordinate before the probes varies fastest.
            Analysis::Dc => axes
                .iter()
                .take_while(|s| !s.starts_with("v(") && !s.starts_with("i(") && !s.starts_with('@'))
                .count()
                .checked_sub(1),
            Analysis::Ac | Analysis::Noise => axes
                .iter()
                .rposition(|s| matches!(s.as_str(), "frequency_hz" | "freq_hz" | "frequency")),
        };
        // An unswept DC operating point has no source column. Give
        // both readers a single internal coordinate for comparison.
        let axis = match axis {
            Some(i) => i,
            None if analysis == Analysis::Dc => {
                axes.insert(0, OPERATING_POINT.into());
                0
            }
            None => return Err("missing analysis axis in CSV".into()),
        };
        match analysis {
            Analysis::Tran => axes[axis] = "time_s".into(),
            Analysis::Dc if matches!(axes[axis].as_str(), "sweep" | "sweep_v") => {
                axes[axis] = "source_value".into();
            }
            Analysis::Dc => (),
            Analysis::Ac | Analysis::Noise => axes[axis] = "frequency_hz".into(),
        }
        if axis + 1 == axes.len()
            || axes.iter().any(String::is_empty)
            || axes.iter().collect::<BTreeSet<_>>().len() != axes.len()
        {
            return Err("expected distinct CSV columns and at least one signal".into());
        }
        let signals = axes.split_off(axis + 1);
        Ok(Self { axes, signals })
    }

    fn selection(&self, analysis: Analysis) -> Result<Option<String>> {
        match analysis {
            Analysis::Tran | Analysis::Dc => Ok(Some(self.signals.join(","))),
            Analysis::Ac => {
                let mut probes = Vec::new();
                for signal in &self.signals {
                    if let Some((_, probe)) = signal.split_once('(') {
                        let probe = probe.strip_suffix(')').ok_or("invalid AC probe suffix")?;
                        if !probes.contains(&probe) {
                            probes.push(probe);
                        }
                    }
                }
                if probes.is_empty() {
                    return Err("specify probe for an AC magnitude/phase reference".into());
                }
                Ok(Some(probes.join(",")))
            }
            Analysis::Noise => Ok(None), // Use the .noise card's output.
        }
    }
}

#[derive(Clone, Copy)]
enum Metric {
    Voltage,
    Current,
    Exact(&'static str),
    Magnitude,
    Db,
    Phase,
    Noise,
}

const CURRENT_FLOOR: f64 = 1e-9;
const CURRENT_REL: f64 = 0.01;

impl Metric {
    fn waveform(label: &str) -> Result<Self> {
        let observable = raw::Observable::parse(label)?;
        Ok(match (observable.kind(), observable) {
            (raw::RawType::Voltage, _) => Self::Voltage,
            (raw::RawType::Current, _) => Self::Current,
            // No tolerance is defined for other device quantities. Compare
            // the round-trippable values exactly in their own units.
            (raw::RawType::Conductance, _) => Self::Exact("S"),
            (raw::RawType::Capacitance, _) => Self::Exact("F"),
            (_, raw::Observable::Device { param, .. }) => Self::Exact(match param.as_str() {
                "p" | "power" => "W",
                "r" | "resistance" | "rout" => "ohm",
                "g" | "conductance" => "S",
                "ft" => "Hz",
                _ => "device",
            }),
            _ => return Err(format!("unsupported waveform column {label}").into()),
        })
    }

    fn error(self, actual: f64, reference: f64) -> Result<f64> {
        let error = match self {
            Self::Magnitude if actual == reference => 0.,
            Self::Magnitude => 20. * (actual.log10() - reference.log10()),
            Self::Phase => phase_near((actual - reference) % 360., 0.),
            Self::Noise if actual == reference => 0.,
            Self::Noise => 100. * ((actual - reference) / reference),
            _ => actual - reference,
        };
        if error.is_nan() {
            return Err("undefined waveform error".into());
        }
        Ok(error.abs())
    }

    fn limit(self, reference: f64, checks: &Checks) -> (f64, &'static str) {
        match self {
            Self::Voltage => (checks.max_abs_v.unwrap_or(MAX_ABS_V), "V"),
            Self::Exact(unit) => (0., unit),
            Self::Current => {
                let limit = (CURRENT_REL * reference.abs()).max(CURRENT_FLOOR);
                (limit.min(checks.max_abs_a.unwrap_or(limit)), "A")
            }
            Self::Magnitude | Self::Db => (checks.max_abs_db.unwrap_or(MAX_ABS_DB), "dB"),
            Self::Phase => (checks.max_abs_deg.unwrap_or(MAX_ABS_DEG), "deg"),
            Self::Noise => (checks.max_noise_pct.unwrap_or(MAX_NOISE_PCT), "%"),
        }
    }
}

struct Channel {
    actual: usize,
    metric: Metric,
}

// Align by signal name. A native AC table includes both the complex and
// polar representation. Check both pairs in dB and degrees.
fn channels(actual: &Header, reference: &Header, analysis: Analysis) -> Result<Vec<Channel>> {
    if actual.axes != reference.axes
        || (matches!(analysis, Analysis::Tran | Analysis::Dc)
            && actual.signals.len() != reference.signals.len())
    {
        return Err("golden CSV columns do not match the waveform".into());
    }
    reference
        .signals
        .iter()
        .map(|name| {
            let (label, metric) = match analysis {
                Analysis::Tran | Analysis::Dc => (name.as_str(), Metric::waveform(name)?),
                Analysis::Noise if matches!(name.as_str(), "output_psd" | "input_psd") => {
                    (name.as_str(), Metric::Noise)
                }
                Analysis::Ac => match name.as_str() {
                    "magnitude" => ("magnitude", Metric::Magnitude),
                    "magnitude_db" | "gain_db" | "db" => ("magnitude", Metric::Db),
                    "phase_deg" => ("phase_deg", Metric::Phase),
                    s if s.starts_with("real(") || s.starts_with("magnitude(") => {
                        (s, Metric::Magnitude)
                    }
                    s if s.starts_with("imag(") || s.starts_with("phase_deg(") => {
                        (s, Metric::Phase)
                    }
                    _ => return Err(format!("unsupported AC column {name}").into()),
                },
                _ => return Err(format!("unsupported noise column {name}").into()),
            };
            let actual = actual
                .signals
                .iter()
                .position(|s| s == label)
                .ok_or_else(|| format!("missing waveform column {label}"))?;
            Ok(Channel { actual, metric })
        })
        .collect()
}

struct CurveReader<R> {
    csv: R,
    line: String,
    header: Header,
    pending: Option<Vec<f64>>,
    complex: Vec<(usize, usize)>,
    analysis: Analysis,
}

impl<R: BufRead> CurveReader<R> {
    fn new(mut csv: R, analysis: Analysis) -> Result<Self> {
        let header = Header::read(&mut csv, analysis)?;
        let mut complex = Vec::new();
        if analysis == Analysis::Ac {
            let mut pairs = BTreeMap::new();
            for (i, label) in header.signals.iter().enumerate() {
                let index = Some(i + header.axes.len());
                if let Some(probe) = label.strip_prefix("real(") {
                    pairs.entry(probe).or_insert((None, None)).0 = index;
                } else if let Some(probe) = label.strip_prefix("imag(") {
                    pairs.entry(probe).or_insert((None, None)).1 = index;
                }
            }
            for (re, im) in pairs.into_values() {
                complex.push(re.zip(im).ok_or(
                    "AC reference requires both real and imaginary components for each probe",
                )?);
            }
        }
        Ok(Self {
            csv,
            line: String::new(),
            header,
            pending: None,
            complex,
            analysis,
        })
    }

    fn read(&mut self) -> Result<Option<Vec<f64>>> {
        self.line.clear();
        if self.csv.read_line(&mut self.line)? == 0 {
            return Ok(None);
        }
        let mut row = self
            .line
            .trim_end()
            .split(',')
            .enumerate()
            .map(|(i, s)| {
                // Only optional sweep coordinates may be absent in an
                // alternate. Infinity is reserved here, never parsed from CSV.
                if s.is_empty()
                    && i + 1 < self.header.axes.len()
                    && self.header.axes[0] == "alter"
                    && i != 0
                {
                    Ok(f64::INFINITY)
                } else {
                    sample_number("CSV", s.trim())
                }
            })
            .collect::<Result<Vec<_>>>()?;
        if self.analysis == Analysis::Dc && self.header.axes[0] == OPERATING_POINT {
            row.insert(0, 0.);
        }
        let n = self.header.axes.len();
        if row.len() != n + self.header.signals.len() {
            return Err("wrong CSV field count".into());
        }
        for &(re, im) in &self.complex {
            let (x, y) = (row[re], row[im]);
            row[re] = x.hypot(y);
            row[im] = if row[re] == 0. {
                0.
            } else {
                y.atan2(x).to_degrees()
            };
            if !row[re].is_finite() {
                return Err("AC magnitude overflow".into());
            }
        }
        if matches!(self.analysis, Analysis::Ac | Analysis::Noise) {
            for (label, value) in self.header.signals.iter().zip(&row[n..]) {
                if (self.analysis == Analysis::Noise
                    || label == "magnitude"
                    || label.starts_with("magnitude("))
                    && *value < 0.
                {
                    return Err(format!("negative {label}").into());
                }
            }
        }
        Ok(Some(row))
    }

    fn curve(&mut self, interpolate: bool) -> Result<Vec<Vec<f64>>> {
        let axis = self.header.axes.len() - 1;
        let mut rows = Vec::new();
        if let Some(first) = self.pending.take() {
            rows.push(first);
        }
        while let Some(row) = self.read()? {
            if rows.last().is_some_and(|prev| prev[..axis] != row[..axis]) {
                self.pending = Some(row);
                break;
            }
            if self.analysis == Analysis::Dc
                && self.header.axes[0] == OPERATING_POINT
                && !rows.is_empty()
            {
                return Err("unswept DC CSV requires exactly one sample".into());
            }
            rows.push(row);
        }
        // Strict DC grids are ordered visits. LIST can repeat a bias or
        // change direction, and reversing just one side would mask a mismatch.
        if self.analysis == Analysis::Dc && !interpolate {
            return Ok(rows);
        }
        if self.analysis == Analysis::Dc && rows.len() > 1 && rows[0][axis] > rows[1][axis] {
            rows.reverse();
        }
        if rows.windows(2).any(|pair| pair[0][axis] >= pair[1][axis]) {
            return Err("CSV grid must be strictly monotonic".into());
        }
        Ok(rows)
    }
}

fn same_coordinate(a: f64, b: f64) -> bool {
    (a - b).abs() <= 32. * f64::EPSILON * a.abs().max(b.abs())
}

struct Segment<'a> {
    left: &'a [f64],
    right: &'a [f64],
    fraction: f64,
}

impl<'a> Segment<'a> {
    fn point(row: &'a [f64], axis: usize) -> Self {
        let values = &row[axis + 1..];
        Self {
            left: values,
            right: values,
            fraction: 0.,
        }
    }

    fn at(rows: &mut &'a [Vec<f64>], axis: usize, x: f64) -> Result<Self> {
        while rows.len() > 1 && rows[1][axis] <= x {
            *rows = &rows[1..];
        }
        let left = &rows[0];
        let right = rows.get(1).unwrap_or(left);
        let a = left[axis];
        let b = right[axis];
        let fraction = if same_coordinate(x, a) {
            0.
        } else if same_coordinate(x, b) {
            1.
        } else if x > a && x < b && (b - a).is_finite() {
            (x - a) / (b - a)
        } else {
            return Err(format!("grid has no overlap or requires extrapolation at {x:e}").into());
        };
        Ok(Self {
            left: &left[axis + 1..],
            right: &right[axis + 1..],
            fraction,
        })
    }

    fn value(&self, i: usize, metric: Metric, actual: bool) -> Result<f64> {
        let convert = |v: f64| {
            if actual && matches!(metric, Metric::Db) {
                20. * v.log10()
            } else {
                v
            }
        };
        let a = convert(self.left[i]);
        let b = convert(self.right[i]);
        let f = self.fraction;
        let value = if f == 0. || a == b {
            a
        } else if f == 1. {
            b
        } else if matches!(metric, Metric::Phase) {
            a + f * phase_near((b - a) % 360., 0.)
        } else {
            (1. - f) * a + f * b
        };
        if !value.is_finite() {
            return Err("non-finite interpolated value".into());
        }
        Ok(value)
    }
}

#[derive(Default)]
struct Comparison {
    peaks: BTreeMap<&'static str, f64>,
    failure: Option<String>,
}

fn compare_v2(csv: impl BufRead, path: &Path, checks: &Checks) -> Result<Comparison> {
    let mut actual = CurveReader::new(csv, checks.analysis)?;
    let mut golden = CurveReader::new(BufReader::new(input(path)?), checks.analysis)?;
    let channels = channels(&actual.header, &golden.header, checks.analysis)?;
    // The complex pair also uses a wrapped angle for the AC tolerance.
    // Only an explicit phase reference requires a defined angle at a null.
    let phase_magnitudes = |header: &Header, pairs: &[(usize, usize)]| {
        pairs
            .iter()
            .filter_map(|&(mag, _)| {
                let probe = header.signals[mag - header.axes.len()].strip_prefix("real")?;
                golden
                    .header
                    .signals
                    .iter()
                    .any(|label| {
                        label == "phase_deg" || label.strip_prefix("phase_deg") == Some(probe)
                    })
                    .then_some(mag)
            })
            .collect::<Vec<_>>()
    };
    let actual_phase = phase_magnitudes(&actual.header, &actual.complex);
    let golden_phase = phase_magnitudes(&golden.header, &golden.complex);
    let axis = actual.header.axes.len() - 1;
    let mut result = Comparison::default();
    let interpolate = checks.interpolate.unwrap_or(false);
    loop {
        let a = actual.curve(interpolate)?;
        let g = golden.curve(interpolate)?;
        if a.is_empty() && g.is_empty() && !result.peaks.is_empty() {
            return Ok(result);
        }
        if a.is_empty() || g.is_empty() || a[0][..axis] != g[0][..axis] {
            return Err("missing samples or mismatched sweep coordinates".into());
        }
        // The native CSV also prints atan2(0, 0). Check the phasor
        // magnitude before interpolating or comparing any phase channel.
        for (magnitudes, rows) in [(&actual_phase, &a), (&golden_phase, &g)] {
            for &mag in magnitudes {
                if let Some(row) = rows.iter().find(|row| row[mag] == 0.) {
                    return Err(format!(
                        "undefined phase at zero AC magnitude at {} Hz",
                        row[axis]
                    )
                    .into());
                }
            }
        }
        let mut previous = vec![None::<(f64, f64, f64)>; channels.len()];
        let mut compare_sample = |x: f64, sample: Segment, reference: Segment| -> Result<()> {
            for (i, channel) in channels.iter().enumerate() {
                let metric = channel.metric;
                let value = sample.value(channel.actual, metric, true)?;
                let expected = reference.value(i, metric, false)?;
                let mut compare = |x: f64, error: f64, expected: f64| {
                    let (limit, unit) = metric.limit(expected, checks);
                    let peak = result.peaks.entry(unit).or_default();
                    *peak = peak.max(error);
                    if error > limit && result.failure.is_none() {
                        let label = &golden.header.signals[i];
                        result.failure = Some(format!(
                            "{label} at {x:e}: error {error:e} {unit} exceeds {limit:e} {unit}"
                        ));
                    }
                };
                compare(x, metric.error(value, expected)?, expected);
                if interpolate && matches!(metric, Metric::Phase) {
                    // Opposite shortest arcs can agree at both knots yet
                    // cross a half-turn of relative phase in between.
                    if let Some((x0, a0, r0)) = previous[i] {
                        let turn = |d: f64| phase_near(d % 360., 0.);
                        let start = turn(a0 - r0);
                        let sweep = turn(value - a0) - turn(expected - r0);
                        let end = start + sweep;
                        if end.abs() > 180. {
                            let f = (180_f64.copysign(end) - start) / sweep;
                            compare((1. - f) * x0 + f * x, 180., expected);
                        }
                    }
                    previous[i] = Some((x, value, expected));
                }
                if interpolate && matches!(metric, Metric::Current) {
                    // Between merged knots the signed error is linear. Check
                    // where the reference crosses the absolute floor too.
                    // A fixed max_abs_a cap is already covered by the knots.
                    let residual = value - expected;
                    if let Some((x0, e0, r0)) = previous[i] {
                        let knee = CURRENT_FLOOR / CURRENT_REL;
                        for level in [0., -knee, knee] {
                            if (r0 < level && level < expected) || (expected < level && level < r0)
                            {
                                let f = (level - r0) / (expected - r0);
                                // Interpolate the residual directly to preserve
                                // an exact match across large opposing currents.
                                compare(
                                    (1. - f) * x0 + f * x,
                                    ((1. - f) * e0 + f * residual).abs(),
                                    level,
                                );
                            }
                        }
                    }
                    previous[i] = Some((x, residual, expected));
                }
            }
            Ok(())
        };
        if !interpolate {
            if a.len() != g.len()
                || a.iter()
                    .zip(&g)
                    .any(|(a, g)| !same_coordinate(a[axis], g[axis]))
            {
                return Err("golden CSV grid mismatch".into());
            }
            // Adjacent knots can both be within the coordinate tolerance.
            // Strict mode must consume each corresponding row exactly once.
            for (row, reference) in a.iter().zip(&g) {
                compare_sample(
                    row[axis],
                    Segment::point(row, axis),
                    Segment::point(reference, axis),
                )?;
            }
            continue;
        }
        // Merge the knots in linear time. A reference-only extremum between
        // candidate samples must be checked too. Extra reference coverage
        // outside the candidate span is validated but never extrapolated.
        let start = a[0][axis];
        let end = a.last().unwrap()[axis];
        let mut knots = g
            .iter()
            .map(|row| row[axis])
            .filter(|&x| x > start && x < end)
            .peekable();
        let (mut actual_rows, mut golden_rows) = (&a[..], &g[..]);
        for row in &a {
            loop {
                let x = match knots.next_if(|&x| x <= row[axis]) {
                    Some(x) => x,
                    None => row[axis],
                };
                let sample = Segment::at(&mut actual_rows, axis, x)?;
                let reference = Segment::at(&mut golden_rows, axis, x)?;
                compare_sample(x, sample, reference)?;
                if x == row[axis] {
                    break;
                }
            }
        }
    }
}

// An explicit selection makes sim emit CSV and suppresses .control file writes.
// For a bare deck, use the same named signals as the simulator's RAW output.
fn default_probes(path: &Path, osdi: Option<&str>, analysis: Analysis) -> Result<String> {
    let mut flags = BTreeMap::new();
    if let Some(paths) = osdi {
        flags.insert("--osdi".into(), paths.into());
    }
    let mode = if analysis == Analysis::Tran {
        "tran"
    } else {
        analysis.command()
    };
    let (cards, parasitics) = deck::load_inputs(path, &flags, false, Some(mode))?;
    let plan = deck::DeckPlan::new(&cards, &flags, parasitics)?;
    let deck = plan.point(0, &plan.models)?;
    let probes = crate::wave::raw::defaults(&deck, &deck.circuit()?);
    if probes.is_empty() {
        return Err("no named signals to check".into());
    }
    if analysis != Analysis::Tran {
        return Ok(probes[0].to_string());
    }
    Ok(probes
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(","))
}

impl Case {
    // Direct deck CSV includes the initial bias, while sim normally starts
    // at the first print step. Request exactly the reference's convention.
    // Leave malformed rows to compare_v2 so determinism is still reported.
    fn initial_row(&self) -> bool {
        let Some(path) = &self.golden_csv else {
            return false;
        };
        if self.checks.analysis != Analysis::Tran || self.checks.interpolate == Some(true) {
            return false;
        }
        let first_time = || -> Result<Option<f64>> {
            let mut csv = CurveReader::new(BufReader::new(input(path)?), Analysis::Tran)?;
            Ok(csv.read()?.map(|row| row[csv.header.axes.len() - 1]))
        };
        matches!(first_time(), Ok(Some(0.)))
    }

    fn selection(&self, analysis: Analysis, osdi: Option<&str>) -> Result<Option<String>> {
        if let (None, Some(path)) = (&self.probe, &self.golden_csv) {
            let header = Header::read(&mut BufReader::new(input(path)?), analysis)?;
            return header.selection(analysis);
        }
        match &self.probe {
            Some(probe) => Ok(Some(probe.clone())),
            None if analysis == Analysis::Noise => Ok(None),
            None => Ok(Some(
                default_probes(&self.netlist, osdi, analysis)
                    .map_err(crate::outcome::input_source)?,
            )),
        }
    }
}

#[derive(Default)]
struct Measurements {
    missing_measurement: bool,
    points: usize,
    assertion_failure: Option<(bool, String)>,
    unresolved: BTreeSet<String>,
    values: BTreeMap<String, Vec<f64>>,
}

// Match analysis::sweep_location in full. A measurement named sweep
// uses the ordinary "NAME = VALUE" record instead.
fn sweep_header(line: &str) -> bool {
    let Some((index, coordinates)) = line.strip_prefix("sweep ").and_then(|s| s.split_once(' '))
    else {
        return false;
    };
    if index.parse::<usize>().is_err() || !index.bytes().all(|b| b.is_ascii_digit()) {
        return false;
    }
    let mut json = Json::new(coordinates, "sweep coordinates");
    json.object(|_, value| value.finite().map(drop)).is_ok() && json.rest().is_empty()
}

#[test]
fn indexed_sweep_headers_require_complete_numeric_coordinates() {
    assert!(sweep_header(r#"sweep 7 {"temp":-4e1,"gain":1.5e+2}"#));
    for line in [
        "sweep 7 {garbage}",
        r#"sweep 7 {"temp":"cold"}"#,
        r#"sweep 7 {"temp":1} trailing"#,
        r#"sweep x {"temp":1}"#,
        "sweep = 1.00000000000000000e0",
    ] {
        assert!(!sweep_header(line), "{line}");
    }
}

impl Measurements {
    fn record(&mut self, name: &str, value: f64) {
        self.values.entry(name.to_owned()).or_default().push(value);
    }

    // Read sim --json so scalar results are independent of the selected
    // waveform probes, print grid and diagnostic text.
    fn transient(&mut self, text: &str) -> Result<()> {
        let summary = sim::summary::read(text, |j| {
            j.object(|name, j| {
                if j.rest().starts_with("null") {
                    j.skip_value(1)?;
                    self.unresolved.insert(name.to_owned());
                } else {
                    self.record(name, j.finite()?);
                }
                Ok(())
            })
        })?;
        self.assertion_failure = summary.assertion_failure;
        self.points += summary.points;
        Ok(())
    }

    // DC and AC publish measurements only via measure::report. Accept its
    // complete round-trip decimal records, never a substring of a warning.
    fn sweep(&mut self, diagnostics: &[u8], analysis: Analysis) -> Result<()> {
        let mut outer = 0;
        for line in std::str::from_utf8(diagnostics)?.lines() {
            if sweep_header(line) {
                self.points += 1;
            } else if let Some((name, _)) = line
                .strip_prefix("measurement ")
                .and_then(|s| s.split_once(" did not resolve"))
            {
                self.unresolved.insert(name.to_owned());
            } else if let Some((name, text)) = line.split_once(" = ") {
                if !name.contains(char::is_whitespace) {
                    let value = sample_number(".meas", text)?;
                    if text == format!("{value:.17e}") {
                        self.record(name, value);
                    }
                }
            } else if analysis == Analysis::Dc
                && !line.contains(char::is_whitespace)
                && line
                    .split_once('=')
                    .is_some_and(|(_, value)| value.parse::<f64>().is_ok())
            {
                // Nested DC prints one outer bias before each set of readings.
                outer += 1;
            }
        }
        self.points = self.points.max(outer).max(1);
        Ok(())
    }

    fn check(&self, bounds: &[Bound], report: &mut Report) {
        if let Some((violated, soa)) = &self.assertion_failure {
            if *violated {
                report.failure = Some(".assert violated".into());
                report.soa = Some(soa.clone());
            } else {
                report.inconclusive = Some(".assert UNKNOWN".into());
                report.soa.get_or_insert_with(|| soa.clone());
            }
        }
        if let Some(name) = self.unresolved.first() {
            report
                .inconclusive
                .get_or_insert_with(|| format!("measurement {name} did not resolve"));
        }
        for Bound { name, requirement } in bounds {
            if self.unresolved.contains(name) {
                report.failure = Some(format!("gated measurement {name} did not resolve"));
                continue;
            }
            let Some(values) = self.values.get(name) else {
                report
                    .inconclusive
                    .get_or_insert_with(|| format!("missing .meas result {name}"));
                continue;
            };
            if self.points == 0 || values.len() != self.points {
                report.inconclusive.get_or_insert_with(|| {
                    format!("expected one .meas {name} result per sweep point")
                });
                continue;
            }
            for &value in values {
                if !value.is_finite() {
                    report
                        .inconclusive
                        .get_or_insert_with(|| format!("non-finite .meas {name}"));
                    continue;
                }
                report.meas_checked = true;
                let reason = match *requirement {
                    Requirement::Range { min, max } if value < min || value > max => {
                        format!("outside [{min:e}, {max:e}]")
                    }
                    Requirement::Target { target, limit } => {
                        // Allow conversion roundoff at decimal boundaries. Cap
                        // it relative to the requested tolerance so zero and
                        // sub-ulp limits on large integers stay meaningful.
                        let scale = value.abs().max(target.abs());
                        let slack = (4. * f64::EPSILON * scale).min(limit * f64::EPSILON.sqrt());
                        if (value - target).abs() - limit <= slack {
                            continue;
                        }
                        format!("differs from target {target:e} by more than {limit:e}")
                    }
                    _ => continue,
                };
                if report.failure.is_none() {
                    report.failure = Some(format!(".meas {name} = {value:e} {reason}"));
                    report.failed_measurement = Some((name.clone(), value, *requirement));
                }
            }
        }
    }
}

// The solver store owns the analog state. Bind the corresponding print rows,
// next grid index and .meas accumulators to both the key and the accepted
// trajectory. Either half missing or damaged is a miss.
struct PrefixOutput {
    rows: Vec<u8>,
    measurements: Vec<u8>,
    next: u64,
    seconds: f64,
    trajectory: u64,
}

const MAX_OUTPUT: u64 = 256 * 1024 * 1024;

impl PrefixOutput {
    fn load(path: &Path, key: &PrefixCacheKey) -> Option<Self> {
        let meta = path.symlink_metadata().ok()?;
        if !meta.is_file() || meta.len() > MAX_OUTPUT {
            return None;
        }
        let mut bytes = Vec::new();
        File::open(path)
            .ok()?
            .take(MAX_OUTPUT + 1)
            .read_to_end(&mut bytes)
            .ok()?;
        let (body, sha) = bytes.split_last_chunk::<64>()?;
        if bytes.len() as u64 != meta.len() || compile::digest(body).ok()?.as_bytes() != sha {
            return None;
        }
        let (data, trailer) = body
            .strip_suffix(key.as_hex().as_bytes())?
            .split_last_chunk::<32>()?;
        let len = usize::try_from(u64::from_le_bytes(trailer[..8].try_into().ok()?)).ok()?;
        let next = u64::from_le_bytes(trailer[8..16].try_into().ok()?);
        let seconds = f64::from_le_bytes(trailer[16..24].try_into().ok()?);
        let trajectory = u64::from_le_bytes(trailer[24..].try_into().ok()?);
        if len > data.len() || !seconds.is_finite() || seconds < 0. {
            return None;
        }
        bytes.truncate(data.len());
        let measurements = bytes.split_off(len);
        Some(Self {
            rows: bytes,
            measurements,
            next,
            seconds,
            trajectory,
        })
    }

    // CSV | .meas | CSV length | next index | seconds | trajectory | key | SHA-256
    fn save(self, path: &Path, key: &PrefixCacheKey) -> Result<()> {
        let mut bytes = self.rows;
        let len = bytes.len() as u64;
        bytes.extend(self.measurements);
        bytes.extend(len.to_le_bytes());
        bytes.extend(self.next.to_le_bytes());
        bytes.extend(self.seconds.to_le_bytes());
        bytes.extend(self.trajectory.to_le_bytes());
        bytes.extend(key.as_hex().as_bytes());
        if bytes.len() as u64 + 64 > MAX_OUTPUT {
            return Err("prefix output exceeds 256 MiB".into());
        }
        bytes.extend(compile::digest(bytes.as_slice())?.as_bytes());
        let root = path.parent().ok_or("missing cache directory")?;
        let stage = Scratch::in_dir(root)?;
        let tmp = stage.0.join("output");
        let mut file = File::create(&tmp)?;
        file.write_all(&bytes)?;
        file.sync_all()?;
        drop(file);
        fs::rename(tmp, path)?;
        // Follow PrefixCacheStore's LRU evictions in our own namespace.
        for item in fs::read_dir(root)? {
            let item = item?;
            let name = item.file_name();
            if let Some(hex) = name.to_str().and_then(|n| n.strip_suffix(".zcheck")) {
                if hex.len() == 64
                    && hex
                        .bytes()
                        .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
                    && item.file_type()?.is_file()
                    && !item.path().with_extension("zprefix").try_exists()?
                {
                    let _ = fs::remove_file(item.path());
                }
            }
        }
        Ok(())
    }
}

struct Run<'a> {
    store: Option<&'a PrefixCacheStore>, // None for independent cold verification.
    time: Option<f64>,
    hit: bool,
    saved_s: f64,
    results: Measurements,
}

impl<'a> Run<'a> {
    fn new(store: Option<&'a PrefixCacheStore>, time: Option<f64>) -> Self {
        Self {
            store,
            time,
            hit: true,
            saved_s: 0.,
            results: Measurements::default(),
        }
    }

    fn simulate(&mut self, flags: &BTreeMap<String, String>, path: &Path) -> Result<()> {
        let workers = crate::analysis::threads(flags)?;
        let mut inputs = BTreeMap::new();
        if let Some(value) = flags.get("--preset") {
            inputs.insert("--preset".into(), value.clone());
        }
        let solver = resolve_preset(MODE, Surface::Check, &mut inputs)?;
        let mx = solver.preset.mx_defaults();
        let probes = deck::probe::list(&flags["--probe"])
            .map(deck::Probe::waveform)
            .collect::<Result<Vec<_>>>()?;
        let (cards, parasitics) =
            deck::load_inputs(Path::new(&flags["--netlist"]), flags, false, Some("tran"))?;
        sim::control::requests(&cards, flags)?;
        let mut plan = deck::DeckPlan::new(&cards, flags, parasitics.clone())?;
        if solver.optimize {
            let mut options = crate::front::TransientOptions::new(
                solver.fold,
                solver.rc_fmax,
                workers,
                parasitics,
            );
            if mx {
                options.enable_mx_lumping(true, false);
            }
            options.protect_outputs(&probes, false);
            plan.template.enable_optimizations(options)?;
        }
        let axes = plan.template.axes();
        let mut labels = waveform_labels(&axes);
        labels.extend(probes.iter().map(ToString::to_string));
        let mut csv =
            BufWriter::with_capacity(crate::wave::WRITE_BUFFER_BYTES, File::create(path)?);
        sim::write_csv_header(&mut csv, &labels)?;
        for point in 0..plan.template.point_count() {
            let mut deck = plan.point(point, &plan.models)?;
            let mut pruned = 0;
            if solver.optimize {
                let stats = plan.template.take_optimizations(point)?;
                pruned = stats.floating_stubs;
                if mx {
                    if let Some(network) = stats.network {
                        deck.parasitics = Some(network.into());
                    }
                }
            }
            solver.configure_deck(&mut deck, &inputs)?;
            for warning in deck.osdi_warnings(true) {
                writeln!(io::stderr(), "{warning}")?;
            }
            let coords: Vec<_> = axes
                .iter()
                .map(|k| deck.coordinates.get(k).copied().unwrap_or(f64::NAN))
                .collect();
            if let Some((violated, soa)) =
                crate::soa::assess(&deck, crate::soa::Scope::Point(point))?
            {
                if violated || self.results.assertion_failure.is_none() {
                    self.results.assertion_failure = Some((violated, soa));
                }
            }
            self.point(&deck, flags, (&solver, pruned), &probes, &coords, &mut csv)?;
        }
        csv.flush()?;
        Ok(())
    }

    fn point(
        &mut self,
        deck: &deck::LoadedDeck,
        flags: &BTreeMap<String, String>,
        (solver, pruned): (&SolverOptions, usize),
        probes: &[deck::Probe],
        coords: &[f64],
        csv: &mut dyn Write,
    ) -> Result<()> {
        let (dt, stop) = deck.tran.ok_or("missing .tran")?;
        let time = self.time.unwrap_or(stop * 0.5);
        if !stop.is_finite() || !dt.is_finite() || !(time > 0. && time < stop) {
            return Err(
                format!("prefix time must be strictly between 0 and tstop ({stop:e} s)").into(),
            );
        }
        let mut drives = BTreeMap::new();
        let mut circuit = deck.finish_circuit(deck.builder_with_drives(&mut drives)?)?;
        let nodes = probes
            .iter()
            .map(|probe| {
                let raw::BoundSignal(p, n, law) =
                    raw::bind_signal(deck, &circuit, &probe.to_string())?;
                Ok((p, n, law))
            })
            .collect::<Result<Vec<_>>>()?;
        let drives = crate::devices::retain_explicit_drives(
            drives,
            &circuit,
            nodes.iter().flat_map(|&(p, n, _)| [p, n]),
        );
        let (config, mut four) = transient_config(deck, &mut circuit, flags, solver, stop)?;
        let resistances = deck.resistances(&circuit)?;
        let mut sim = sim::start_transient(deck, circuit, config, &resistances)?;
        // The cached prefix contains only positive print times. Emit the
        // initial state before a resume or the release of startup clamps.
        if flags.contains_key("--csv-initial") && deck.tran_start == 0. {
            let mut line = String::new();
            append_csv_fields(&mut line, coords);
            append_csv_fields(&mut line, &[0.]);
            for &(p, n, law) in &nodes {
                append_csv_fields(&mut line, &[law.value(sim.voltage(p) - sim.voltage(n))]);
            }
            writeln!(csv, "{line}")?;
        }
        let mut measurements = measure::start_deck(deck, "tran", &sim.circuit)?;
        measure::track_terminals(&mut sim, &measurements)?;
        for reading in &four {
            reading.check_restart(time)?;
        }
        let grid = PrintGrid::new(deck.tran_start, dt, stop);
        let resample = sim::project_algebraic(deck, &sim);
        let mut next = grid.first_index();
        let mut capture = None;
        let extra;
        if let Some(store) = self.store {
            let start = Instant::now();
            extra = identity(deck, probes, coords, &nodes, resample)?;
            let inputs = inputs(deck, &extra)?;
            let key = PrefixCacheKey::compute(&sim, time, &inputs)?;
            let path = store.entry_path(&key).with_extension("zcheck");
            let output = PrefixOutput::load(&path, &key);
            let resumed = output.is_some() && store.resume(&mut sim, time, &inputs)?;
            if let Some(output) = output.filter(|_| resumed) {
                if Some(output.trajectory) != sim.trajectory_digest() {
                    return Err("prefix output and checkpoint trajectories disagree".into());
                }
                resistances.check(sim.time, &sim.x)?;
                measure::checkpoint::restore(&mut measurements, &output.measurements)?;
                csv.write_all(&output.rows)?;
                next = output.next;
                self.saved_s += output.seconds - start.elapsed().as_secs_f64();
            } else {
                self.hit = false;
                capture = Some((store, inputs, key, path));
            }
        }
        if sim.time == 0. {
            crate::measure::sample_at(&mut measurements, &sim.circuit, 0., &sim.x)?;
        }
        let jumps = sim::prepare_transient(&mut sim, deck, &resistances)?;
        let initial = (!four.is_empty()).then(|| sim.snapshot()).transpose()?;
        let mut line = String::new();
        append_csv_fields(&mut line, coords);
        let mut sampler = Sampler {
            resistances: &resistances,
            probes: &nodes,
            drives,
            resample,
            prefix_len: line.len(),
            line,
        };
        let mut solve = |sim: &mut Simulator,
                         end,
                         next: &mut u64,
                         readings: &mut [measure::Reading],
                         mut capture: Option<&mut Vec<u8>>| {
            sim::advance(
                sim,
                deck,
                end,
                &jumps,
                &resistances,
                readings,
                |sim, step, _, landing| {
                    for reading in &mut four {
                        reading.observe(step);
                    }
                    while *next != u64::MAX {
                        let (at, label) = grid.sample(*next, &sim.config, &jumps);
                        if at > step.end {
                            break;
                        }
                        let row = sampler.row(
                            sim,
                            step,
                            landing == sim::Landing::ModulationJump,
                            at,
                            label,
                        )?;
                        if let Some(rows) = &mut capture {
                            if (rows.len() + row.len()) as u64 > MAX_OUTPUT {
                                return Err("prefix output exceeds 256 MiB".into());
                            }
                            rows.extend_from_slice(row);
                        }
                        csv.write_all(row)?;
                        *next = if label == stop { u64::MAX } else { *next + 1 };
                    }
                    Ok(())
                },
            )
        };
        // An explicit stop affects the adaptive mesh. Both cold and cached
        // runs must use that same stop, including for off-grid cuts.
        sim.with_mx_defect_governor(|sim| -> Result<()> {
            if let Some((store, inputs, key, path)) = capture {
                let start = Instant::now();
                let mut rows = Vec::new();
                solve(sim, time, &mut next, &mut measurements, Some(&mut rows))?;
                let output = PrefixOutput {
                    seconds: start.elapsed().as_secs_f64(),
                    rows,
                    measurements: measure::checkpoint::encode(&measurements)?,
                    next,
                    trajectory: sim.trajectory_digest().ok_or("missing trajectory digest")?,
                };
                if store.save(sim, &inputs)? != key {
                    return Err("prefix identity changed during simulation".into());
                }
                output.save(&path, &key)?;
            } else if sim.time < time {
                solve(sim, time, &mut next, &mut measurements, None)?;
            }
            solve(sim, stop, &mut next, &mut measurements, None)
        })?;
        if next != u64::MAX {
            return Err("waveform did not reach tstop".into());
        }
        sim::observe_run(&sim, pruned)?;
        self.results.points += 1;
        for reading in measurements {
            if let Ok((name, value)) = reading.finish() {
                self.results.record(name, value);
            } else {
                self.results.unresolved.insert(reading.name().to_owned());
            }
        }
        if let Some(initial) = initial {
            for reading in four {
                sim.with_mx_defect_governor(|sim| reading.finish(sim, &initial))?;
            }
        }
        Ok(())
    }
}

fn transient_config(
    deck: &LoadedDeck,
    circuit: &mut zams_solve::Circuit,
    flags: &BTreeMap<String, String>,
    solver: &SolverOptions,
    stop: f64,
) -> Result<(zams_solve::Config, Vec<crate::four::Reading>)> {
    let mut config = deck.noise_config(circuit, flags, stop)?;
    config.policy_inputs = zams_solve::PolicyInputs {
        fold: solver.fold,
        prune_stubs: solver.prune_stubs,
        rc_fmax: solver.rc_fmax,
        ..sim::deck_policy_inputs(deck)?
    };
    solver.configure_analysis(&mut config);
    if solver.preset != Preset::Cx {
        config.step_ladder = solver.step_ladder;
        config.chord_depth = solver.chord_depth.unwrap_or(2);
        circuit.set_adapter_mode(if solver.preset == Preset::Ax {
            zams_api::AdapterMode::Ax
        } else {
            zams_api::AdapterMode::Mx
        })?;
        if solver.preset.mx_defaults() {
            circuit.tighten_initial_dc();
        }
        circuit.set_reduced_preset(solver.preset.configure_steps(
            &mut config,
            deck.tran_max_step(),
            zams_api::ZamsEnv::from_env()?,
        ));
    }
    let four = sim::configure_measurements(deck, circuit, stop, &mut config)?;
    config.osdi_workers = crate::analysis::threads(flags)?;
    config.observe_trajectory_hash = true;
    Ok((config, four))
}

// Bind everything needed to interpret the saved output in addition to the
// solver's canonical circuit, source prefix, native receipts and configuration.
fn identity(
    deck: &LoadedDeck,
    labels: &[deck::Probe],
    coords: &[f64],
    nodes: &[(Node, Node, raw::SampleLaw)],
    resample: bool,
) -> Result<Vec<u8>> {
    let mut extra = format!(
        "zams/check/csv/v1 {:?} {:?} {labels:?} {coords:?} {nodes:?} {resample} {:?}",
        deck.tran, deck.tran_start, deck.measures
    )
    .into_bytes();
    for library in &deck.osdi_libraries {
        extra.extend(library.sha256().ok_or("missing OSDI SHA-256")?.as_bytes());
    }
    Ok(extra)
}

fn inputs<'a>(deck: &LoadedDeck, extra: &'a [u8]) -> Result<PrefixInputs<'a>> {
    let temperature = |key: &str| {
        deck.options
            .get(key)
            .map_or(Ok(27.), |s| crate::expr::scalar(s))
    };
    Ok(PrefixInputs {
        dc: !deck.uic,
        temperature: temperature("temp")?,
        tnom: temperature("tnom")?,
        extra,
        ..Default::default()
    })
}

struct Sampler<'a> {
    resistances: &'a crate::devices::resistance::Resistances,
    probes: &'a [(Node, Node, raw::SampleLaw)],
    drives: crate::devices::VoltageDrives,
    resample: bool,
    prefix_len: usize,
    line: String,
}

impl Sampler<'_> {
    fn row(
        &mut self,
        sim: &Simulator,
        step: &zams_solve::DenseStep,
        jump: bool,
        at: f64,
        label: f64,
    ) -> Result<&[u8]> {
        let sample = PrintSample::at(
            sim,
            step,
            at,
            jump,
            self.resample.then_some(self.resistances),
        )?;
        self.line.truncate(self.prefix_len);
        append_csv_fields(&mut self.line, &[label]);
        sample.sample_drives(&mut self.drives);
        let read = |node| sample.node(node, self.drives.get(node));
        for &(p, n, law) in self.probes {
            let value = law.value(read(p) - read(n));
            if !value.is_finite() {
                return Err(format!("non-finite waveform at {label:e} s").into());
            }
            write!(self.line, ",{value:.17e}")?;
        }
        self.line.push('\n');
        Ok(self.line.as_bytes())
    }
}

// Private child transport. A generated selection can exceed both the
// per-argument and total command line limits, even for a short deck path.
// Decode only after parsing so probe text can never become CLI switches.
pub(crate) const PROBE_FILE: &str = "--check-probes-file";

pub(crate) fn load_probes(flags: &mut BTreeMap<String, String>) -> Result<()> {
    if let Some(path) = flags.remove(PROBE_FILE) {
        if flags.contains_key("--probe") {
            return Err(crate::Exit::Usage.error("duplicate probe selection"));
        }
        let selection = crate::source_text::read_regular_string(Path::new(&path))
            .map_err(|e| crate::outcome::input(format!("{path}: {e}")))?;
        if selection.trim().is_empty() {
            return Err(crate::outcome::input("empty probe selection"));
        }
        flags.insert("--probe".into(), selection);
    }
    Ok(())
}

fn simulate(
    analysis: Analysis,
    flags: &BTreeMap<String, String>,
    path: &Path,
    measure: bool,
) -> Result<Measurements> {
    let command = analysis.command();
    let mut sim = crate::env_compat::child_command(std::env::current_exe()?);
    sim.arg(command).args(crate::cards::startup_args());
    for (key, value) in flags {
        if key == "--probe" {
            let probes = path.with_extension("probes");
            fs::write(&probes, value).map_err(crate::outcome::output)?;
            sim.arg(PROBE_FILE).arg(probes);
        } else {
            sim.args([key, value]);
        }
    }
    let mut results = Measurements::default();
    // Qualification always reads the complete file, even when the JSON
    // preview omits rows. Preserve the formatted grid used by sim.
    if analysis == Analysis::Tran {
        sim.arg("-o")
            .arg(path)
            .arg("-o")
            .arg(path.with_extension("json"));
    } else {
        sim.stdout(File::create(path)?);
    }
    let output = sim.output()?;
    let diagnostics = crate::outcome::child_diagnostics(&output.stderr);
    io::stderr().write_all(diagnostics)?;
    if analysis == Analysis::Tran && matches!(output.status.code(), Some(0 | 1 | 5)) {
        let text = fs::read_to_string(path.with_extension("json"))?;
        results.transient(&text)?;
        if crate::outcome::json() {
            crate::outcome::report()
                .observe_child(&text, Some(crate::analysis::threads(flags)?))?;
        }
    }
    if !output.status.success()
        && output.status.code() != Some(5)
        && results.assertion_failure.is_none()
    {
        // An explicit probe or golden selection skips default_probes. On an
        // input failure recover structured deck diagnostics before falling
        // back to the child's text, without reloading successful runs.
        if output.status.code() == Some(crate::Exit::Input as i32) {
            let mode = if analysis == Analysis::Tran {
                "tran"
            } else {
                command
            };
            if let Err(e) =
                deck::load_inputs(Path::new(&flags["--netlist"]), flags, false, Some(mode))
            {
                if e.is::<crate::outcome::CodedError>() {
                    return Err(e);
                }
            }
        }
        let workers = &flags["--threads"];
        let diagnostic = String::from_utf8_lossy(diagnostics);
        return Err(crate::Exit::from_code(output.status.code()).error(format!(
            "{command} with {workers} thread(s) failed ({}): {}",
            output.status,
            diagnostic.trim()
        )));
    }
    results.missing_measurement = output.status.code() == Some(5);
    if measure && analysis != Analysis::Tran {
        results.sweep(diagnostics, analysis)?;
    }
    Ok(results)
}

// In a batch, a known failure takes precedence over missing evidence.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Status {
    Completed,
    Pass,
    Inconclusive,
    Fail,
}

impl Status {
    fn label(self) -> &'static str {
        use zams_cli::json_envelope::Status as Outcome;
        match self {
            Self::Completed => return "COMPLETED",
            Self::Pass => Outcome::Pass,
            Self::Inconclusive => Outcome::Inconclusive,
            Self::Fail => Outcome::Fail,
        }
        .label()
    }
}

#[derive(Default)]
struct Report {
    soa: Option<String>,
    meas_checked: bool,
    inconclusive: Option<String>,
    csv_sha256: Option<String>,
    determinism_0_ulp: Option<bool>,
    max_error_by_unit: BTreeMap<&'static str, f64>,
    cache_hit: Option<bool>,
    speedup_vs_cold: Option<f64>,
    verify_cold_0_ulp: Option<bool>,
    failure: Option<String>,
    failed_measurement: Option<(String, f64, Requirement)>,
}

impl Report {
    fn evaluate(
        &mut self,
        case: &Case,
        threads: &[usize],
        osdi: Option<&str>,
        store: Option<&PrefixCacheStore>,
        verify_cold: bool,
    ) -> Result<()> {
        let analysis = case.checks.analysis;
        let bounds = &case.checks.meas;
        input(&case.netlist).map_err(crate::outcome::input)?;
        let probe = case.selection(analysis, osdi)?;
        let initial_row = case.initial_row();
        let scratch = Scratch::new()?;
        let path = scratch.0.join("wave.csv");
        let mut identical = true;
        let mut run = Run::new(store, case.prefix_time);
        let mut incremental_s = 0.;
        let mut cold_s = 0.;
        let mut cold_identical = true;
        for &workers in threads {
            if analysis != Analysis::Tran && crate::outcome::json() {
                crate::outcome::report().observe(
                    None,
                    zams_api::result_v3::Determinism {
                        thread_count: Some(workers),
                        trajectory_hash: None,
                        fp_control_word_ok: zams_solve::determinism_cert::fp_control_word_ok(),
                    },
                );
            }
            let mut flags = BTreeMap::from([
                (
                    "--netlist".into(),
                    case.netlist
                        .to_str()
                        .ok_or("invalid netlist path")?
                        .to_owned(),
                ),
                ("--threads".into(), workers.to_string()),
            ]);
            if initial_row {
                flags.insert("--csv-initial".into(), "on".into());
            }
            if let Some(probe) = &probe {
                flags.insert("--probe".into(), probe.clone());
            }
            if let Some(preset) = &case.preset {
                flags.insert("--preset".into(), preset.clone());
            }
            if let Some(paths) = osdi {
                flags.insert("--osdi".into(), paths.to_owned());
            }
            if store.is_some() {
                run.results = Measurements::default();
                let start = Instant::now();
                run.simulate(&flags, &path)?;
                incremental_s += start.elapsed().as_secs_f64();
                self.cache_hit = Some(run.hit);
            } else {
                run.results = simulate(analysis, &flags, &path, !bounds.is_empty())?;
            }
            if run.results.missing_measurement {
                self.inconclusive = Some("one or more measurements did not resolve".into());
            }
            run.results.check(bounds, self);
            let mut csv = BufReader::new(File::open(&path)?);
            csv.skip_until(b'\n')?;
            if csv.fill_buf()?.is_empty() {
                return Err("simulation produced no waveform samples".into());
            }
            csv.rewind()?;
            let hash = compile::digest(&mut csv)?;
            if verify_cold {
                let mut cold = Run::new(None, case.prefix_time);
                let cold_path = scratch.0.join("cold.csv");
                let start = Instant::now();
                cold.simulate(&flags, &cold_path)?;
                cold.results.check(bounds, self);
                cold_s += start.elapsed().as_secs_f64();
                cold_identical &= compile::digest(BufReader::new(File::open(cold_path)?))? == hash;
            }
            if let Some(first) = &self.csv_sha256 {
                identical &= *first == hash;
            } else {
                self.csv_sha256 = Some(hash);
                // A malformed reference must not suppress the independent
                // determinism result for an otherwise valid simulation.
                if let Some(golden) = &case.golden_csv {
                    csv.rewind()?;
                    match compare_v2(csv, golden, &case.checks) {
                        Ok(result) => {
                            self.failure = self.failure.take().or(result.failure);
                            self.max_error_by_unit = result.peaks;
                        }
                        Err(e) => self.inconclusive = Some(e.to_string()),
                    }
                }
            }
        }
        if verify_cold {
            self.verify_cold_0_ulp = Some(cold_identical);
        }
        if self.cache_hit == Some(true) && incremental_s > 0. {
            let baseline = if verify_cold {
                cold_s
            } else {
                incremental_s + run.saved_s
            };
            let speedup = baseline / incremental_s;
            if speedup.is_finite() && speedup > 0. {
                self.speedup_vs_cold = Some(speedup);
            }
        }
        if threads.len() > 1 {
            self.determinism_0_ulp = Some(identical);
        }
        Ok(())
    }

    fn outcome(&self, threads: &[usize]) -> (Status, Option<String>) {
        if self.verify_cold_0_ulp == Some(false) {
            (
                Status::Fail,
                Some("0 ULP check failed against cold CSV SHA-256".into()),
            )
        } else if self.determinism_0_ulp == Some(false) {
            (
                Status::Fail,
                Some(format!("0 ULP check failed across threads {threads:?}")),
            )
        } else if self.failure.is_some() {
            (Status::Fail, self.failure.clone())
        } else if self.inconclusive.is_some() {
            (Status::Inconclusive, self.inconclusive.clone())
        } else if self.meas_checked
            || !self.max_error_by_unit.is_empty()
            || self.determinism_0_ulp == Some(true)
            || self.verify_cold_0_ulp == Some(true)
        {
            (Status::Pass, None)
        } else {
            (Status::Completed, None)
        }
    }

    fn json(&self, name: &str, status: &str, wall_s: f64, reason: Option<&str>) -> String {
        let diagnostics = reason.map_or_else(String::new, |s| {
            format!(r#","diagnostics":[{}]"#, quoted(s))
        });
        let soa = self
            .soa
            .as_ref()
            .map_or_else(String::new, |s| format!(r#","soa":{s}"#));
        let measurement = self.failed_measurement.as_ref().map_or_else(
            String::new,
            |(name, value, requirement)| {
                let limits = match requirement {
                    Requirement::Range { min, max } => format!(r#""min":{min:e},"max":{max:e}"#),
                    Requirement::Target { target, limit } => {
                        format!(r#""target":{target:e},"limit":{limit:e}"#)
                    }
                };
                format!(
                    r#","failed_measurement":{{"name":{},"value":{value:e},{limits}}}"#,
                    quoted(name)
                )
            },
        );
        // A single maximum across different units has no physical meaning.
        let max_abs_error = self
            .max_error_by_unit
            .values()
            .next()
            .filter(|v| self.max_error_by_unit.len() == 1 && v.is_finite());
        let mut units = String::new();
        if !self.max_error_by_unit.is_empty() {
            let fields = self
                .max_error_by_unit
                .iter()
                .map(|(unit, v)| {
                    let value = if v.is_finite() {
                        format!("{v:e}")
                    } else {
                        "null".into()
                    };
                    format!(r#""{unit}":{value}"#)
                })
                .collect::<Vec<_>>()
                .join(",");
            units = format!(r#","max_error_by_unit":{{{fields}}}"#);
        }
        let incremental = self.cache_hit.map_or_else(String::new, |hit| {
            format!(
                r#","cache_hit":{hit},"speedup_vs_cold":{},"verify_cold_0_ulp":{}"#,
                self.speedup_vs_cold
                    .map_or("null".into(), |v| v.to_string()),
                self.verify_cold_0_ulp
                    .map_or("null".into(), |v| v.to_string()),
            )
        });
        format!(
            r#"{{"name":{},"status":"{status}","max_abs_error":{},"determinism_0_ulp":{},"csv_sha256":{},"wall_s":{wall_s}{units}{incremental}{diagnostics}{measurement}{soa}}}"#,
            quoted(name),
            max_abs_error.map_or("null".into(), |v| format!("{v:e}")),
            self.determinism_0_ulp
                .map_or("null".into(), |v| v.to_string()),
            self.csv_sha256.as_deref().map_or("null".into(), quoted),
        )
    }
}

struct Plan {
    cases: Vec<Case>,
    threads: Vec<usize>,
    osdi: Option<String>,
    store: Option<PrefixCacheStore>,
    verify_cold: bool,
    json: bool,
}

fn parse(args: Vec<String>) -> Result<Option<Plan>> {
    // Supply implicit values for check-local switches to the common parser.
    let args = args.into_iter().flat_map(|arg| {
        let switch = matches!(arg.as_str(), "--incremental" | "--verify-cold");
        std::iter::once(arg).chain(switch.then(|| "on".to_owned()))
    });
    let mut allowed = vec![
        "--manifest",
        "--netlist",
        "--probe",
        "--golden-csv",
        "--analysis",
        "--grid-mode",
        "--max-abs-v",
        "--max-abs-a",
        "--threads",
        "--thread-set",
        "--osdi",
        "--json",
        "--incremental",
        "--cache-dir",
        "--prefix-time",
        "--verify-cold",
    ];
    allowed.extend(crate::solver_options::transient_flags(Surface::Check));
    let Some(flags) = parse_flags(args, &allowed)? else {
        return Ok(None);
    };
    let incremental = flags.contains_key("--incremental");
    let verify_cold = flags.contains_key("--verify-cold");
    if !incremental
        && (verify_cold || flags.contains_key("--prefix-time") || flags.contains_key("--cache-dir"))
    {
        return Err("--cache-dir, --prefix-time and --verify-cold require --incremental".into());
    }
    let prefix_time = flags
        .get("--prefix-time")
        .map(|s| prefix_seconds(crate::number("--prefix-time", s)?))
        .transpose()?;
    let mut cases = match (flags.get("--manifest"), flags.get("--netlist")) {
        (Some(path), None) => {
            for key in [
                "--probe",
                "--golden-csv",
                "--analysis",
                "--grid-mode",
                "--max-abs-v",
                "--max-abs-a",
                "--preset",
            ] {
                if flags.contains_key(key) {
                    return Err(format!("{key} must be set per case with --manifest").into());
                }
            }
            manifest(Path::new(path)).map_err(crate::outcome::input)?
        }
        (None, Some(path)) => vec![Case {
            name: Path::new(path)
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or(path)
                .into(),
            netlist: path.into(),
            probe: flags.get("--probe").cloned(),
            golden_csv: flags.get("--golden-csv").map(PathBuf::from),
            preset: flags.get("--preset").cloned(),
            prefix_time: None,
            checks: Checks {
                analysis: flags
                    .get("--analysis")
                    .map(|s| Analysis::parse(s))
                    .transpose()?
                    .unwrap_or_default(),
                interpolate: flags.get("--grid-mode").map(|s| grid_mode(s)).transpose()?,
                max_abs_v: flags
                    .get("--max-abs-v")
                    .map(|s| sample_number("--max-abs-v", s))
                    .transpose()?,
                max_abs_a: flags
                    .get("--max-abs-a")
                    .map(|s| sample_number("--max-abs-a", s))
                    .transpose()?,
                ..Checks::default()
            },
        }],
        _ => return Err("specify exactly one of --manifest and --netlist".into()),
    };
    let threads = thread_counts(&flags)?;
    let osdi = flags.get("--osdi").map(String::as_str);
    if let Some(paths) = osdi {
        for path in crate::osdi_paths(paths) {
            input(Path::new(path))?;
        }
    }
    for case in &mut cases {
        if incremental && case.checks.analysis != Analysis::Tran {
            return Err("--incremental requires a transient analysis".into());
        }
        case.prefix_time = prefix_time.or(case.prefix_time);
    }
    if flags.contains_key("--manifest") {
        validate(&cases).map_err(crate::outcome::input)?;
    } else {
        validate(&cases)?;
    }
    let store = if incremental {
        let dir = flags
            .get("--cache-dir")
            .ok_or("--incremental requires --cache-dir DIR")?;
        Some(PrefixCacheStore::new(dir, 128)?)
    } else {
        None
    };

    Ok(Some(Plan {
        cases,
        threads,
        osdi: osdi.map(str::to_owned),
        store,
        verify_cold,
        json: flags.contains_key("--json"),
    }))
}

fn execute(plan: Plan) -> Result<Status> {
    let Plan {
        cases,
        threads,
        osdi,
        store,
        verify_cold,
        json,
    } = plan;
    let mut out = crate::result_output()?;
    let mut reports = Vec::new();
    let mut overall = Status::Completed;
    let mut failed = 0;
    let mut completed = 0;
    let total = cases.len();
    for case in cases {
        let start = Instant::now();
        let mut report = Report::default();
        if let Err(e) = report.evaluate(
            &case,
            &threads,
            osdi.as_deref(),
            store.as_ref(),
            verify_cold,
        ) {
            // Preserve each case's explanation and continue the manifest.
            // A child error still takes precedence over any verdict.
            if e.is::<crate::outcome::CliError>() || e.is::<crate::outcome::CodedError>() {
                crate::outcome::report().record_error(e.as_ref());
            }
            report.inconclusive = Some(e.to_string());
        }
        let wall_s = start.elapsed().as_secs_f64();
        let name = &case.name;
        let (status, reason) = report.outcome(&threads);
        if let Some(reason) = &reason {
            writeln!(io::stderr(), "{name}: {reason}")?;
        }
        overall = overall.max(status);
        match status {
            Status::Completed => completed += 1,
            Status::Pass => (),
            // Retain the summary's count of unsuccessful cases.
            Status::Fail | Status::Inconclusive => failed += 1,
        }
        if status != Status::Completed {
            let exit = match status {
                Status::Fail => crate::Exit::Fail,
                Status::Inconclusive => crate::Exit::Inconclusive,
                _ => crate::Exit::Ok,
            };
            let mut check = crate::outcome::Check::new(name, "qualification", exit);
            check.reason = reason.clone();
            crate::outcome::check(check);
        }
        let status = status.label();
        if json {
            reports.push(report.json(name, status, wall_s, reason.as_deref()));
        } else {
            write!(out, "{status} {name}")?;
            for (unit, error) in &report.max_error_by_unit {
                write!(out, " max_abs_error={error:e}{unit}")?;
            }
            if let Some(same) = report.determinism_0_ulp {
                write!(out, " 0 ULP={same}")?;
            }
            if let Some(hit) = report.cache_hit {
                write!(out, " cache_hit={hit}")?;
            }
            if let Some(speedup) = report.speedup_vs_cold {
                write!(out, " speedup_vs_cold={speedup:.3}")?;
            }
            if let Some(same) = report.verify_cold_0_ulp {
                write!(out, " cold 0 ULP={same}")?;
            }
            if let Some(hash) = report.csv_sha256 {
                write!(out, " csv_sha256={hash}")?;
            }
            writeln!(out, " wall_s={wall_s:.6}")?;
        }
    }
    let passed = overall == Status::Pass;
    if json {
        writeln!(
            out,
            r#"{{{JSON_V1_PREFIX}"passed":{passed},"total":{total},"failed":{failed},"completed":{completed},"cases":[{}]}}"#,
            reports.join(",")
        )?;
    } else if completed == total {
        writeln!(out, "{completed} of {total} completed")?;
    } else if completed == 0 {
        writeln!(out, "{} of {total} passed", total - failed)?;
    } else {
        writeln!(
            out,
            "{completed} completed, {} passed, {failed} unsuccessful",
            total - failed - completed
        )?;
    }
    out.flush()?;
    Ok(overall)
}

// Keep check-specific exit codes here,
// after execute has flushed the report and dropped all scratch/cache state.
pub(super) fn run(mut args: Vec<String>) -> Result<()> {
    if let Some(i) = args.iter().position(|a| a == "--dwr") {
        args.remove(i);
        return sim::dwr::run(args, "--json");
    }
    if args.first().is_some_and(|s| s == "scope") {
        return stat_scope::run(args.into_iter().skip(1));
    }
    let json = args.iter().any(|a| a == "--json");
    if args.first().is_some_and(|a| a == "si") {
        return si_run::run(args[1..].to_vec());
    }
    if let Some(i) = args.iter().position(|a| a == "--osdi-audit") {
        let mut args = args;
        args.remove(i);
        return osdi_audit::run(args);
    }
    if args.iter().any(|a| a == "--erc") {
        return erc::run(args);
    }
    if args.iter().any(|a| a == "--sta-paths") {
        return sta_paths::run(args);
    }
    let plan = match parse(args) {
        Ok(Some(plan)) => plan,
        Ok(None) => {
            writeln!(io::stdout(), "{HELP}\n\n{}", crate::help::DWR_HELP)?;
            return Ok(());
        }
        Err(e) if e.is::<io::Error>() => return crate::input_error("check", e, json),
        Err(e) => return Err(crate::usage_error(e)),
    };
    match execute(plan)? {
        Status::Completed | Status::Pass => Ok(()),
        Status::Fail => Err(crate::Exit::Fail.error("one or more qualification assertions failed")),
        Status::Inconclusive => Ok(()),
    }
}
