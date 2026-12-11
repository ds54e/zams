//! Branch a transient at an accepted time and sweep a ramped shunt load.
use crate::{
    deck::load_deck, inline_cards, ng_readouts, ngspice47, number, osdi_dir, parse_flags, Result,
    Scratch,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    fs,
    io::{self, Write},
    path::{Path, PathBuf},
};
use zams_solve::{
    api::{AmsError, Coupling},
    BranchPool, Logic, SpiceDeck, SsL2e, GROUND,
};

const HELP: &str = "\
Usage: zams multiverse --demo [--workers N] [--osdi-dir DIR]
       zams multiverse --netlist FILE --load-node NODE --vdiff P,N
           --fork SEC --strobe SEC --phase-step SEC --rise SEC --max-load SIEMENS
           [--typed-vams FILE [--top MODULE]] [--loads N] [--phases N] [--workers N] [--verify-ngspice] [--osdi-dir DIR]

Run the prefix once, then ramp a load to ground for each (load, onset) pair.
Load k (starting at 1) reaches k * max-load / loads. Phase j starts at
fork + j * phase-step. The load starts at 1 pS. Read voltages at the strobe within the deck's transient interval.
Defaults: 16 loads, 32 phases, up to 20 available workers. Times are seconds.
stdout is CSV in completion order. Branch ID = zero-based load index * phases + j.
--verify-ngspice checks up to 16 evenly spaced IDs against cold ngspice-47 runs
(decision sign and absolute load-node and differential voltage errors <= 0.5 mV).
--demo runs and verifies the 512-branch KT-5 LDO/SAR sweep using ZAMS_OSDI_DIR.";

const DEMO: &str = include_str!("../examples/multiverse_ldo_sar.sp");
const OPEN_G: f64 = 1e-12;
const TOLERANCE: f64 = 5e-4;

struct Sweep {
    load: String,
    p: String,
    n: String,
    fork: f64,
    strobe: f64,
    step: f64,
    rise: f64,
    max_load: f64,
    loads: usize,
    phases: usize,
}

impl Sweep {
    fn demo() -> Self {
        Self {
            load: "rail".into(),
            p: "cmp_out".into(),
            n: "cmp_outn".into(),
            fork: 8e-9,
            strobe: 17e-9,
            step: 50e-12,
            rise: 50e-12,
            max_load: 0.025,
            loads: 16,
            phases: 32,
        }
    }

    fn parse(flags: &BTreeMap<String, String>) -> Result<Self> {
        let required = |key: &str| flags.get(key).ok_or_else(|| format!("missing {key}"));
        let num = |key: &str| number(key, required(key)?);
        let (p, n) = required("--vdiff")?
            .split_once(',')
            .ok_or("--vdiff requires P,N")?;
        let node = |s: &str| -> Result<String> {
            let s = s.trim().to_ascii_lowercase();
            if s.is_empty()
                || !s
                    .chars()
                    .all(|c| c.is_ascii_alphanumeric() || "_.$:#-".contains(c))
            {
                return Err(format!("invalid node name {s:?}").into());
            }
            Ok(if s == "gnd" { "0".into() } else { s })
        };
        let sweep = Self {
            load: node(required("--load-node")?)?,
            p: node(p)?,
            n: node(n)?,
            fork: num("--fork")?,
            strobe: num("--strobe")?,
            step: num("--phase-step")?,
            rise: num("--rise")?,
            max_load: num("--max-load")?,
            loads: count(flags, "--loads", 16)?,
            phases: count(flags, "--phases", 32)?,
        };
        if sweep.load == "0" || sweep.p == sweep.n {
            return Err("require a non-ground load node and distinct --vdiff nodes".into());
        }
        let last = sweep
            .loads
            .checked_mul(sweep.phases)
            .ok_or("branch count overflow")?
            - 1;
        let (_, onset) = sweep.stimulus(last);
        if sweep.fork < 0.
            || sweep.step < 0.
            || (sweep.phases > 1 && sweep.fork + sweep.step <= sweep.fork)
            || sweep.rise <= 0.
            || onset + sweep.rise <= onset
            || onset + sweep.rise > sweep.strobe
            || sweep.max_load <= 0.
            || !sweep.stimulus(0).0.recip().is_finite()
        {
            return Err("require positive load and rise, distinct phases, and all ramps between fork and strobe".into());
        }
        Ok(sweep)
    }

    fn stimulus(&self, id: usize) -> (f64, f64) {
        let fraction = (id / self.phases + 1) as f64 / self.loads as f64;
        (
            self.max_load * fraction,
            self.fork + self.step * (id % self.phases) as f64,
        )
    }
}

fn count(flags: &BTreeMap<String, String>, key: &str, default: usize) -> Result<usize> {
    flags.get(key).map_or(Ok(default), |s| {
        s.parse::<usize>()
            .ok()
            .filter(|n| *n > 0)
            .ok_or_else(|| format!("{key} requires a positive integer").into())
    })
}

#[derive(Clone, Copy)]
struct Reading {
    rail: f64,
    diff: f64,
}

fn branch_sweep(
    deck: &crate::deck::LoadedDeck,
    sweep: &Sweep,
    workers: usize,
    emit: impl FnMut(usize, Reading) -> zams_solve::Result<()>,
) -> Result<()> {
    if !deck
        .elements()
        .iter()
        .any(|e| e.nodes.contains(&sweep.load))
    {
        return Err(format!("unknown load node {}", sweep.load).into());
    }
    let cfg = deck.transient_config()?;
    if sweep.strobe > deck.tran.ok_or("missing .tran")?.1 {
        return Err("--strobe exceeds the deck's transient stop time".into());
    }
    // As for sim, load_deck resolves the user-supplied native model libraries.
    let mut builder = deck.builder()?;
    let rail = builder.node(&sweep.load);
    let mut shunt = SsL2e::new(GROUND, rail, GROUND, 1., Coupling::Pin4);
    shunt.rz = OPEN_G.recip();
    shunt.transition = sweep.rise;
    let driver = builder.l2e(shunt);
    let circuit = deck.finish_circuit(builder)?;
    let node = |s: &str| {
        circuit
            .probe_node(s)
            .ok_or_else(|| format!("unknown --vdiff node {s}"))
    };
    let (p, n) = (node(&sweep.p)?, node(&sweep.n)?);
    let resistances = deck.resistances(&circuit)?;
    let mut template = resistances.start(circuit, cfg, vec![])?;
    resistances
        .advance(&mut template, sweep.fork)
        .map_err(|e| format!("shared prefix at {:e} s: {e}", template.time))?;
    let root = template.checkpoint(&[])?;
    let branches = sweep.loads * sweep.phases;
    let mut pool = BranchPool::new(&template, &root, workers.min(branches))?;
    pool.run(
        &root,
        0..branches,
        |sim, id| {
            let (g, onset) = sweep.stimulus(id);
            let load = sim.circuit.driver_mut(driver);
            load.resistance = g.recip();
            load.drive(onset, Logic::Low, 6, 6);
            resistances.advance(sim, sweep.strobe).map_err(|e| {
                AmsError::ProtocolViolation(format!("branch {id} at {:e} s: {e}", sim.time))
            })?;
            let value = Reading {
                rail: sim.voltage(rail),
                diff: sim.voltage(p) - sim.voltage(n),
            };
            if !value.rail.is_finite() || !value.diff.is_finite() {
                return Err(AmsError::ProtocolViolation(format!(
                    "non-finite voltage on branch {id}"
                )));
            }
            Ok(value)
        },
        emit,
    )?;
    Ok(())
}

// Preselect IDs independent of voltages and worker completion order, including both ends.
fn sample_ids(branches: usize) -> Vec<usize> {
    let n = branches.min(16);
    (0..n)
        .map(|i| ((i as u128 * (branches - 1) as u128) / (n - 1).max(1) as u128) as usize)
        .collect()
}

fn cold_replays(
    binary: &Path,
    netlist: &Path,
    deck: &SpiceDeck,
    sweep: &Sweep,
    samples: &BTreeMap<usize, Reading>,
    scratch: &Scratch,
) -> Result<()> {
    let mut body = String::new();
    inline_cards(netlist, &mut BTreeSet::new(), &mut body)?;
    if deck.elements().iter().any(|e| {
        e.name == "vx5_load" || e.name == "bx5_load" || e.nodes.iter().any(|n| n == "x5_load_g")
    }) {
        return Err("cold replay requires unused names Vx5_load, Bx5_load and x5_load_g".into());
    }
    let mut control = String::from(".control\n");
    for lib in &deck.libraries {
        writeln!(control, "pre_osdi {}", lib.display())?;
    }
    let stop = sweep.strobe;
    let (dt, _) = deck.tran.ok_or("missing .tran")?;
    let max_dt = deck.transient_config()?.max_step;
    let endpoint = "length(time)-1";
    let voltage = |n: &str| {
        if n == "0" {
            "0".into()
        } else {
            format!("v({n})[{endpoint}]")
        }
    };
    writeln!(control, "set numdgt=17\ntran {dt:e} {stop:e} 0 {max_dt:e}")?;
    writeln!(
        control,
        "if abs(time[{endpoint}]-{stop:e}) <= {:e}",
        stop * 1e-12
    )?;
    writeln!(
        control,
        "let x5_diff = {} - {}\nlet x5_rail = {}",
        voltage(&sweep.p),
        voltage(&sweep.n),
        voltage(&sweep.load)
    )?;
    control.push_str("print x5_diff\nprint x5_rail\nend\nquit\n.endc\n.end\n");
    let path = scratch.0.join("cold.sp");
    let mut max_errors = [0.0_f64; 2];
    let mut high = 0;
    for (&id, result) in samples {
        let (g, onset) = sweep.stimulus(id);
        let prefix = if onset == 0. {
            String::new()
        } else {
            format!("0 {OPEN_G:e} ")
        };
        let text = format!("{body}Vx5_load x5_load_g 0 PWL({prefix}{onset:e} {OPEN_G:e} {:e} {g:e})\nBx5_load {} 0 I=v(x5_load_g)*v({})\n{control}", onset + sweep.rise, sweep.load, sweep.load);
        fs::write(&path, text)?;
        let [rail, diff] = ng_readouts(binary, &scratch.0, &path, ["x5_rail", "x5_diff"])
            .map_err(|e| format!("cold branch {id}: {e}"))?;
        let errs = [(result.rail - rail).abs(), (result.diff - diff).abs()];
        if (result.diff > 0.) != (diff > 0.) || errs.iter().any(|e| *e > TOLERANCE) {
            return Err(format!("branch {id} mismatch: xezim rail={:e} diff={:e}, cold ngspice-47 rail={rail:e} diff={diff:e}", result.rail, result.diff).into());
        }
        eprintln!(
            "cold branch={id} decision={} load_v={rail:.9e} vdiff_v={diff:.9e}",
            u8::from(diff > 0.)
        );
        high += usize::from(diff > 0.);
        for (max, err) in max_errors.iter_mut().zip(errs) {
            *max = max.max(err);
        }
    }
    eprintln!("cold ngspice-47 matched {}/{} sampled branches (high={high}, low={}), max errors: load={:.6e} V, vdiff={:.6e} V", samples.len(), samples.len(), samples.len()-high, max_errors[0], max_errors[1]);
    Ok(())
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = parse_flags(
        args,
        &[
            "--demo",
            "--workers",
            "--osdi-dir",
            "--netlist",
            "--typed-vams",
            "--top",
            "--load-node",
            "--vdiff",
            "--fork",
            "--strobe",
            "--phase-step",
            "--rise",
            "--max-load",
            "--loads",
            "--phases",
            "--verify-ngspice",
        ],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    let workers = count(
        &flags,
        "--workers",
        std::thread::available_parallelism().map_or(1, |n| n.get().min(20)),
    )?;
    let dir = flags.get("--osdi-dir").map(Path::new);
    let demo = flags.contains_key("--demo");
    let scratch = Scratch::new()?;
    let (netlist, sweep) = if demo {
        if flags.keys().any(|k| {
            !matches!(
                k.as_str(),
                "--demo" | "--workers" | "--osdi-dir" | "--verify-ngspice"
            )
        }) {
            return Err("--demo uses a fixed netlist and sweep".into());
        }
        let bundle = osdi_dir(dir)?.canonicalize()?;
        let path = scratch.0.join("ldo_sar.sp");
        fs::write(
            &path,
            DEMO.replace("@OSDI_DIR@", bundle.to_str().ok_or("non-UTF8 bundle path")?),
        )?;
        (path, Sweep::demo())
    } else {
        (
            PathBuf::from(
                flags
                    .get("--netlist")
                    .ok_or("expected --demo or --netlist FILE")?,
            ),
            Sweep::parse(&flags)?,
        )
    };
    let deck = load_deck(&netlist, &flags)?;
    if demo
        && deck
            .elements()
            .iter()
            .filter(|e| matches!(e.kind, 'm' | 'n'))
            .count()
            != 61
    {
        return Err("demo requires the 61-MOS KT-5 front end".into());
    }
    let verify = demo || flags.contains_key("--verify-ngspice");
    if verify && flags.contains_key("--typed-vams") {
        return Err("ngspice verification requires a self-contained SPICE deck".into());
    }
    let binary = verify.then(|| ngspice47(dir)).transpose()?;
    let ids = sample_ids(sweep.loads * sweep.phases);
    let mut samples = BTreeMap::new();
    let mut out = io::BufWriter::new(io::stdout().lock());
    let mut header = true;
    branch_sweep(&deck, &sweep, workers, |id, result| {
        let (g, onset) = sweep.stimulus(id);
        if header {
            writeln!(out, "branch,load_s,onset_s,load_v,vdiff_v,decision")
                .map_err(|e| AmsError::ProtocolViolation(e.to_string()))?;
            header = false;
        }
        writeln!(
            out,
            "{id},{g:e},{onset:e},{:e},{:e},{}",
            result.rail,
            result.diff,
            u8::from(result.diff > 0.)
        )
        .map_err(|e| AmsError::ProtocolViolation(e.to_string()))?;
        if verify && ids.binary_search(&id).is_ok() {
            samples.insert(id, result);
        }
        Ok(())
    })?;
    out.flush()?;
    if let Some(binary) = binary {
        if samples.len() != ids.len() {
            return Err("missing sampled branch".into());
        }
        cold_replays(&binary, &netlist, &deck, &sweep, &samples, &scratch)?;
    }
    Ok(())
}
