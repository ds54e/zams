//! One closed trajectory of the unit cell supplies every wave-number sector.
mod clock_loop;
mod ring;

use crate::{
    deck::load_deck,
    digital::{DigitalBackend, SV_FLAGS},
    expr::scalar,
    parse_flags, Result,
};
use std::{collections::BTreeMap, f64::consts::TAU, path::Path};
use zams_solve::{
    floquet::{BlochEntry, Boundary, PeriodicOrbit, WarmStart},
    Complex64, Method, GROUND,
};

const HELP: &str =
    "Usage: zams floquet --netlist CELL.sp --period SEC --seam LAST,FIRST [--cells N] [--typed-vams FILE [--top MODULE]]
       zams floquet ring [--osdi-dir DIR]
       zams floquet cp-pll|dll [--current-range LOW,HIGH]
       zams floquet --demo [--osdi-dir DIR]

--seam names the endpoints of a reciprocal inter-cell link in the closed cell.
All cross-stamps at these two matrix entries must belong to that link.
--cells is the number of cell repetitions around the ring (default 4).
Supply periodic forcing and a .tran step. Floquet uses fixed-step TR-BDF2.
Each sector reports up to eight leading multipliers using at most 32 Arnoldi vectors.
Rates are ln(|multiplier|)/period in 1/s, k is in radians per cell.

ring checks four PSP103 tiles against a sixteen-tile ngspice-47 transient.
cp-pll and dll sweep charge-pump current in microamps (default 50,250)
and compare the Floquet crossing with an independent multi-cycle SV transient.
Select --sv-backend icarus (default) and --sv-bin PATH to override iverilog. The runtime is vvp beside the compiler or on PATH. --demo runs all three benchmarks.";

struct Sector {
    k: f64,
    multipliers: Vec<Complex64>,
}

struct BlochCell {
    orbit: PeriodicOrbit,
    seam: [BlochEntry; 2],
}

impl BlochCell {
    fn load(deck: &crate::deck::LoadedDeck, period: f64, last: &str, first: &str) -> Result<Self> {
        let mut config = deck.transient_config()?;
        config.method = Method::TrBdf2;
        config.adaptive = false;
        config.max_step = config.max_step.min(period / 32.);
        config.initial_step = config.max_step;
        let circuit = deck.circuit()?;
        let resistances = deck.resistances(&circuit)?;
        let mut sim = resistances.start(circuit, config, vec![])?;
        let node = |name: &str| {
            sim.circuit
                .probe_node(name.trim())
                .filter(|n| *n != GROUND)
                .ok_or_else(|| format!("unknown or ground seam node {name:?}"))
        };
        let (last, first) = (node(last)?, node(first)?);
        if last == first {
            return Err("--seam requires distinct endpoints".into());
        }
        let seam = [
            BlochEntry {
                row: last,
                column: first,
                offset: 1,
            },
            BlochEntry {
                row: first,
                column: last,
                offset: -1,
            },
        ];
        let orbit = PeriodicOrbit::settle(
            &mut sim,
            WarmStart {
                period,
                max_periods: 400,
                atol: 2e-8,
                rtol: 2e-7,
            },
        )?;
        resistances.check(sim.time, &sim.x)?;
        // Bloch phases multiply these exact Jacobian entries. A path via
        // another node (or a branch unknown) does not couple the sectors.
        // A switched link may be open at the period boundary.
        let end = sim.time + period;
        loop {
            let (flow, charge) = sim.circuit.transient_jacobians(sim.time, &sim.x)?;
            if seam.iter().all(|e| {
                flow.get(e.row.0, e.column.0) != 0. || charge.get(e.row.0, e.column.0) != 0.
            }) {
                break;
            }
            if sim.time >= end {
                return Err(
                    "--seam requires a direct reciprocal coupling between its endpoints".into(),
                );
            }
            sim.step(end)?;
        }
        Ok(Self { orbit, seam })
    }

    fn sector(&self, j: usize, cells: usize) -> Result<Sector> {
        let k = TAU * j as f64 / cells as f64;
        let map = self.orbit.monodromy(Boundary::Bloch {
            k,
            entries: &self.seam,
        })?;
        Ok(Sector {
            k,
            multipliers: map.top_multipliers(32)?,
        })
    }
}

fn deck_spectrum(flags: &BTreeMap<String, String>) -> Result<()> {
    let get = |key: &str| flags.get(key).ok_or_else(|| format!("missing {key}"));
    let period = scalar(get("--period")?)?;
    let (last, first) = get("--seam")?
        .split_once(',')
        .ok_or("--seam requires LAST,FIRST")?;
    let cells = flags.get("--cells").map_or(Ok(4), |v| v.parse::<usize>())?;
    if cells == 0 || !period.is_finite() || period <= 0. {
        return Err("period and number of cells must be positive".into());
    }
    let deck = load_deck(Path::new(get("--netlist")?), flags)?;
    let cell = BlochCell::load(&deck, period, last, first)?;
    println!("sector,k_rad_per_cell,rank,mu_re,mu_im,growth_per_s");
    for j in 0..cells {
        let s = cell.sector(j, cells)?;
        for (i, mu) in s.multipliers.iter().enumerate() {
            println!(
                "{j},{:.12e},{},{:.12e},{:.12e},{:.12e}",
                s.k,
                i + 1,
                mu.re,
                mu.im,
                mu.abs().ln() / period
            );
        }
    }
    Ok(())
}

pub(super) fn run(mut args: Vec<String>) -> Result<()> {
    let mode = if args.first().is_some_and(|s| !s.starts_with('-')) {
        args.remove(0)
    } else if args.iter().any(|s| s == "--demo") {
        "demo".to_owned()
    } else {
        "deck".to_owned()
    };
    let allowed: &[&str] = match mode.as_str() {
        "deck" => &[
            "--netlist",
            "--period",
            "--seam",
            "--cells",
            "--typed-vams",
            "--top",
        ],
        "ring" => &["--osdi-dir"],
        "demo" => &["--demo", "--osdi-dir"],
        "cp-pll" | "dll" => &["--current-range"],
        _ => return Err(format!("unknown floquet mode {mode:?} (see --help)").into()),
    };
    let Some(flags) = parse_flags(args, &[allowed, SV_FLAGS].concat())? else {
        println!("{HELP}");
        return Ok(());
    };
    let dir = flags.get("--osdi-dir").map(Path::new);
    match mode.as_str() {
        "deck" => deck_spectrum(&flags),
        "ring" => ring::verify(dir),
        "demo" => {
            let backend = DigitalBackend::from_flags(&flags, Some("floquet"))?;
            ring::verify(dir)?;
            clock_loop::verify(&backend, clock_loop::Kind::Pll, None)?;
            clock_loop::verify(&backend, clock_loop::Kind::Dll, None)
        }
        _ => clock_loop::verify(
            &DigitalBackend::from_flags(&flags, Some("floquet"))?,
            if mode == "dll" {
                clock_loop::Kind::Dll
            } else {
                clock_loop::Kind::Pll
            },
            flags.get("--current-range").map(String::as_str),
        ),
    }
}
