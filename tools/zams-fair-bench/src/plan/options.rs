use super::Published;
use crate::{pex_mesh::Tier, MeasurementOrigin, Provenance, Result};

pub const HELP: &str = "\
zams-fair-bench [--netlist DECK] ADAPTER... [OPTIONS]

  --suite core|commercial|v0430-engines|all|pex_mesh|k7a|k7b|k7c
                              Core input (default), five commercial decks,
                              three engine decks, all nine, seeded RC meshes,
                              four-port SP, two-port LNA noise or CMOS transient
  --mesh-tiers LIST           smoke,schematic,medium,large (K7 default smoke,
                              pex_mesh default schematic,medium,large)
  --k7c-modes LIST            noiseless (default),wiener,clocked. See README for
                              the solver command for seeded MOS1 transient noise
  --seed N                    Unsigned 64-bit mesh seed (default 44)
  --reltol R --abstol A       Matched mesh tolerances (default 1e-5 and 1e-13)
  --zams EXE                  Run Zams sim with --wave-grid accepted, or sp for K7a/b
  --zams-commit SHA           Optional full Zams git commit
  --zams-sparse-lu-mode cross-stage|full|stale-lu-gmres
                              Pass --sparse-lu-mode to every Zams run
  --presets cx,ax,mx          Zams presets (default all)
  --threads 1,4,8,16          Worker counts for each preset and ngspice (default 1,4,8)
  --osdi-override FILE        Pass a trusted library to Zams as --osdi
  --profile                   Include Zams startup timings inside each timed run
  --ngspice EXE               Batch transient, default solver and KLU
  --ngspice-47 EXE            Legacy ngspice-47, can run alongside pre48
  --ngspice-pre48 EXE         Upstream pre-master-48, requires a pinned commit
  --ngspice-pre48-commit SHA  Full 40-digit git SHA
  --ngspice-pre48-patch FILE  Hash one applied C patch (repeat in application order)
  --ngspice-modes default,klu Select one or both modes
  --ngspice-threads N         Override the ngspice worker count
  --command NAME THREADS EXE  Run EXE DECK OUTPUT THREADS, writing CSV or RAW
  --csv NAME THREADS FILE     Import CSV or RAW for accuracy only, never timed
  --published NAME WORKLOAD SOLVE_S E2E_S SOURCE NOTE
                              Report-only quote, '-' for unknown seconds (repeatable)

  --reference NAME            Paired reference (default cx-1t, or first selected cx)
  --runs N                    Runs per pair, alternating AB then BA (default 4)
  --probe NAME                Voltage column (default v(out)), time in seconds
  --threshold-v V             Interpolated crossing level (default 0.5 V)
  --code COLUMN               Compare integer codes on matching sample grids
  --bits MSB,...,LSB          Decode bit voltages at rising probe crossings
  --max-mv MV                 Peak absolute error limit (default 0)
  --rms-mv MV                 Time-weighted RMS error limit (default 0)
  --max-ps PS                 Peak absolute crossing shift limit (default 0)
                              Explicit limit requires at least one crossing
  --baseline-json FILE        Compare against a previous zams.fair-bench/1 report
  --max-regression-pct PCT    Fail if any median wall time increases by more than
                              PCT (finite, nonnegative, requires --baseline-json)
  --json FILE                 JSON destination (default stdout)
  --markdown-out FILE         Markdown leaderboard (alias --markdown, default stderr)

Commands and imports are repeatable. Timed core cases require --netlist.
K7a/b require --zams, use sp-1t etc. and compare all 200 RF rows bit for bit.
K7c defaults to cx with --zams. Noise arguments follow THREADS for --command.
Built-in transients use v(out) and deck-specific levels. Include v(bounce) for
power_grid_emir_mesh. Multi-deck --csv paths must include {workload}.
Case names include worker counts, e.g. cx-1t, mx-8t, ngspice-klu-4t.
Every e2e_s includes setup, parsing, model load, solve, output and teardown.
solve_only_s uses reported phases only. Use --profile for Zams.
pex_mesh requires --zams and grades against a separate tight cx trace.
Mesh limits default to 1 mV peak, 0.017 mV RMS and 1 ps.
See README.md for the accuracy contract and external adapter protocol.";

pub(super) fn number(value: &str, flag: &str) -> Result<f64> {
    let n: f64 = value.parse()?;
    if !n.is_finite() || (flag != "--threshold-v" && n < 0.0) {
        return Err(format!("invalid {flag} {value}").into());
    }
    Ok(n)
}

pub(super) fn positive(value: &str, flag: &str) -> Result<f64> {
    let n = number(value, flag)?;
    if n == 0. {
        return Err(format!("{flag} requires a positive value").into());
    }
    Ok(n)
}

pub(super) fn tiers(value: &str) -> Result<Vec<Tier>> {
    let mut tiers = Vec::new();
    for label in value.split(',') {
        let tier = match label {
            "smoke" => Tier::Smoke,
            "schematic" => Tier::Schematic,
            "medium" => Tier::Medium,
            "large" => Tier::Large,
            _ => return Err(format!("invalid mesh tier {label}").into()),
        };
        if tiers.contains(&tier) {
            return Err(format!("duplicate mesh tier {label}").into());
        }
        tiers.push(tier);
    }
    Ok(tiers)
}

pub(super) fn published(
    mut next: impl FnMut() -> std::result::Result<String, String>,
) -> Result<Published> {
    let name = next()?;
    let workload = next()?;
    if name.trim().is_empty() || workload.trim().is_empty() {
        return Err("--published requires a name and workload".into());
    }
    let seconds = |value: String| {
        (value != "-")
            .then(|| positive(&value, "--published"))
            .transpose()
    };
    let solve_only_s = seconds(next()?)?;
    let e2e_s = seconds(next()?)?;
    if solve_only_s.is_none() && e2e_s.is_none() {
        return Err("--published requires at least one timing".into());
    }
    let provenance = Provenance {
        engine_version: None,
        engine_commit: None,
        applied_patches: Vec::new(),
        origin: MeasurementOrigin::PublishedQuoted {
            source: next()?,
            note: next()?,
        },
    };
    provenance.validate()?;
    Ok(Published {
        name,
        workload,
        solve_only_s,
        e2e_s,
        provenance,
    })
}

pub(super) fn count(value: &str) -> Result<usize> {
    let n = value.parse()?;
    if n == 0 {
        return Err("counts must be positive".into());
    }
    Ok(n)
}

pub(super) fn selection(value: &str, allowed: &[&str]) -> Result<Vec<String>> {
    let mut selected = Vec::new();
    for item in value.split(',') {
        if !allowed.contains(&item) || selected.iter().any(|x| x == item) {
            return Err(format!("choose distinct entries from {}", allowed.join(",")).into());
        }
        selected.push(item.to_owned());
    }
    Ok(selected)
}
