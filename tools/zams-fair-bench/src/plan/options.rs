use crate::Result;

pub const HELP: &str = "\
zams-fair-bench [--netlist DECK] ADAPTER... [OPTIONS]

  --suite core|commercial|v0430-engines|all
                              Core input (default), five commercial decks,
                              three engine decks (3D RC, EMIR, RF), or all nine
  --zams EXE                  Run Zams sim with --wave-grid accepted
  --zams-sparse-lu-mode cross-stage|full|stale-lu-gmres
                              Pass --sparse-lu-mode to every Zams run
  --presets cx,ax,mx          Zams presets (default all)
  --threads 1,4,8             Worker counts for each preset and ngspice (default all)
  --osdi-override FILE        Pass a trusted library to Zams as --osdi
  --profile                   Include Zams startup timings inside each timed run
  --ngspice EXE               Batch transient, default solver and KLU
  --ngspice-modes default,klu Select one or both modes
  --ngspice-threads N         Override the ngspice worker count
  --command NAME THREADS EXE  Run EXE DECK OUTPUT THREADS, writing CSV or RAW
  --csv NAME THREADS FILE     Import CSV or RAW for accuracy only, never timed

  --reference NAME            Golden case (default cx-1t, or first selected cx)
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
Built-in decks use v(out) and deck-specific levels. Include v(bounce) for
power_grid_emir_mesh. Multi-deck --csv paths must include {workload}.
Case names include worker counts, e.g. cx-1t, mx-8t, ngspice-klu-4t.
Every timed process includes setup, parsing, model load, solve and output.
See README.md for the accuracy contract and external adapter protocol.";

pub(super) fn number(value: &str, flag: &str) -> Result<f64> {
    let n: f64 = value.parse()?;
    if !n.is_finite() || (flag != "--threshold-v" && n < 0.0) {
        return Err(format!("invalid {flag} {value}").into());
    }
    Ok(n)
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
