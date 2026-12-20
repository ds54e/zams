//! Bounded SAR rescue using a binary observation tree and independent pin-level replay.
mod plant;
mod replay;
mod search;

use crate::{
    digital::{DigitalBackend, SV_FLAGS},
    ngspice47, number, output_path, parse_flags, quoted, Result, Scratch,
};
use plant::Plant;
use std::{collections::BTreeMap, fs, path::Path};

const HELP: &str = "\
Usage: zams rescue (--demo | --netlist FILE --inputs V,...) --out-rtl FILE [OPTIONS]

Synthesize an MSB-first SAR controller using only sampled comparator bits.
In the last W decisions, each observation history selects sample or wait one tick
then sample. Search all policies for <= 1 LSB error and the smallest worst-case
latency on the input grid. Ties select the smallest breadth-first policy word.

  --bits N               SAR width, 1..16 (default 4)
  --window N             Number of low bits in the rescue window, 1..3
                         (default min(3,bits))
  --max-extra-ticks N    Deadline beyond one tick per bit, 0..2 (default 2)
  --tick SEC             Sampling clock period (default 1e-9)
  --vref VOLTS           Full-scale reference (default 1)
  --vdiff P,N            Positive/negative comparator nodes (default vin,settled)
  --inputs V,...         Training input voltages (required with --netlist)
  --validation-inputs V,...  Additional proof inputs, excluded from search
  --out-rtl FILE         Write verified synthesizable module zams_rescue
  --digital-backend icarus    Only supported digital replay backend (default icarus)
  --digital-bin PATH          Icarus compiler (default iverilog)
  --osdi-dir DIR         Toolchain bundle for ngspice-47

Provide a transient plant with undriven vin and dac pins. The command drives vin
with the held input and dac through 1 kOhm, initially settled at midscale.
The comparator pin is 1 for V(P)>V(N). Input codes are floor(Vin/Vref * 2^bits),
saturated at full scale. The demo uses a settling-limited RC DAC, 16 training
inputs and 200 held-out inputs. For the baseline and selected policy, rescue
compares the code and per-bit waits from ngspice-47 and Icarus replay against
an internal cold-start reference. JSON on stdout describes the finite grid.
An infeasible grid returns a no-policy report and leaves the RTL destination alone.";

struct Settings {
    bits: u8,
    window: u8,
    budget: u8,
    vref: f64,
    tick: f64,
    pos: String,
    neg: String,
}
impl Settings {
    fn parse(flags: &BTreeMap<String, String>) -> Result<Self> {
        let integer = |key: &str, default| -> Result<u8> {
            Ok(flags.get(key).map_or(Ok(default), |v| crate::integer(v))?)
        };
        let scalar = |key: &str, default| flags.get(key).map_or(Ok(default), |v| number(key, v));
        let bits = integer("--bits", 4)?;
        let (pos, neg) = flags
            .get("--vdiff")
            .map(String::as_str)
            .unwrap_or("vin,settled")
            .split_once(',')
            .ok_or("--vdiff requires two nodes")?;
        let s = Self {
            bits,
            window: integer("--window", bits.min(3))?,
            budget: integer("--max-extra-ticks", 2)?,
            tick: scalar("--tick", 1e-9)?,
            vref: scalar("--vref", 1.)?,
            pos: pos.trim().to_ascii_lowercase(),
            neg: neg.trim().to_ascii_lowercase(),
        };
        if !(1..=16).contains(&s.bits)
            || !(1..=3.min(s.bits)).contains(&s.window)
            || s.budget > 2
            || s.vref <= 0.
            || s.tick <= 0.
            || !(s.tick * f64::from(bits + s.window)).is_finite()
        {
            return Err(
                "invalid rescue width, window, tick, budget or reference (see rescue --help)"
                    .into(),
            );
        }
        if s.pos == s.neg
            || [&s.pos, &s.neg].iter().any(|n| {
                n.is_empty()
                    || !n
                        .chars()
                        .all(|c| c.is_ascii_alphanumeric() || "_.%".contains(c))
            })
        {
            return Err("--vdiff requires two distinct node names".into());
        }
        Ok(s)
    }

    fn rise(&self) -> f64 {
        self.tick * 0.01
    }

    fn level(&self, code: u16) -> f64 {
        self.vref * (f64::from(code) / f64::from(1u32 << self.bits))
    }
    fn ideal(&self, input: f64) -> u16 {
        crate::ideal_sar_code(input, self.vref, self.bits)
    }
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let allowed: &[&str] = &[
        "--netlist",
        "--demo",
        "--inputs",
        "--validation-inputs",
        "--bits",
        "--window",
        "--max-extra-ticks",
        "--vref",
        "--tick",
        "--vdiff",
        "--out-rtl",
        "--osdi-dir",
    ];
    let Some(flags) = parse_flags(args, &[allowed, SV_FLAGS].concat())? else {
        println!("{HELP}");
        return Ok(());
    };
    let input = match (flags.contains_key("--demo"), flags.get("--netlist")) {
        (true, None) => None,
        (false, Some(v)) => Some(Path::new(v)),
        _ => return Err("specify exactly one of --netlist and --demo".into()),
    };
    let demo = input.is_none();
    let backend = DigitalBackend::from_flags(&flags, Some("rescue"))?;
    let s = Settings::parse(&flags)?;
    let out = output_path(Path::new(
        flags.get("--out-rtl").ok_or("missing --out-rtl")?,
    ))?;
    if out.is_dir() {
        return Err("--out-rtl names a directory".into());
    }
    let dir = Scratch::in_dir(out.parent().ok_or("missing RTL directory")?)?;
    let path = if let Some(input) = input {
        input.to_owned()
    } else {
        let p = dir.0.join("plant.sp");
        fs::write(&p, include_str!("../examples/rescue_rc.sp"))?;
        p
    };
    let plant = Plant::load(&path, &s)?;
    if plant.files.contains(&out) {
        return Err("RTL destination overlaps the input deck or model".into());
    }
    let grid = |key: &str| -> Result<Option<Vec<f64>>> {
        flags
            .get(key)
            .map(|v| {
                v.split(',')
                    .map(|x| {
                        let val = number(key, x.trim())?;
                        if !(0. ..=s.vref).contains(&val) {
                            return Err(format!("{key} requires voltages within [0,vref]").into());
                        }
                        Ok(val)
                    })
                    .collect()
            })
            .transpose()
    };
    let train = match grid("--inputs")? {
        Some(inputs) => inputs,
        None if demo => [3, 4, 5, 6, 9, 10, 11, 12]
            .into_iter()
            .flat_map(|i| [0.05, 0.95].map(|f| ((f64::from(i) + f) / 16.) * s.vref))
            .collect(),
        None => return Err("custom netlist requires --inputs".into()),
    };
    let validation = grid("--validation-inputs")?.unwrap_or_else(|| {
        if demo {
            (0..200)
                .map(|i| ((f64::from(i) + 0.5) / 200.) * s.vref)
                .collect()
        } else {
            vec![]
        }
    });
    let scores = search::evaluate(&s, &plant, &train)?;
    let feasible: Vec<_> = scores
        .iter()
        .enumerate()
        .filter(|(_, score)| score.feasible(&s))
        .collect();
    let best = feasible
        .iter()
        .min_by_key(|(word, score)| (score.worst_ticks, *word));
    let table = scores
        .iter()
        .map(|score| format!("[{},{}]", score.max_error, score.worst_ticks))
        .collect::<Vec<_>>()
        .join(",");
    let netlist = if demo {
        "builtin:rescue_rc.sp".to_owned()
    } else {
        path.canonicalize()?.display().to_string()
    };
    let header = format!(
        r#"{}"netlist":{},"vdiff":[{},{}],"bits":{},"window":{},"max_extra_ticks":{},"tick_s":{:e},"vref_v":{:e},"training_inputs_v":{train:?},"validation_inputs_v":{validation:?},"policies":{},"cold_start_conversions":{},"feasible_policies":{},"policy_scores_error_lsb_and_ticks":[{table}]"#,
        crate::JSON_V1_PREFIX,
        quoted(&netlist),
        quoted(&s.pos),
        quoted(&s.neg),
        s.bits,
        s.window,
        s.budget,
        s.tick,
        s.vref,
        scores.len(),
        scores.len() * train.len(),
        feasible.len()
    );
    let Some(&(policy, _)) = best else {
        println!(r#"{{{header},"status":"no_policy_on_grid","rtl":null}}"#);
        return Ok(());
    };
    let ng = ngspice47(flags.get("--osdi-dir").map(Path::new))?;
    if ng.canonicalize()? == out {
        return Err("RTL destination overlaps the oracle".into());
    }
    let all = [train, validation].concat();
    let baseline = replay::verify(&backend, &dir.0, &ng, &plant, &s, &all, 0)?;
    let proof = if policy == 0 {
        baseline
    } else {
        replay::verify(&backend, &dir.0, &ng, &plant, &s, &all, policy as u8)?
    };
    if !proof.feasible(&s) {
        return Err(format!(
            "independent replay failed: worst error {} LSB, worst latency {} ticks",
            proof.max_error, proof.worst_ticks
        )
        .into());
    }
    fs::rename(dir.0.join("rescue.sv"), &out)?;
    println!(
        r#"{{{header},"status":"verified","policy":{policy},"rtl":{},"proof":{{"engines":["ngspice-47","Icarus"],"inputs":{},"baseline_max_error_lsb":{},"baseline_worst_ticks":{},"max_error_lsb":{},"worst_ticks":{}}}}}"#,
        quoted(&out.to_string_lossy()),
        all.len(),
        baseline.max_error,
        baseline.worst_ticks,
        proof.max_error,
        proof.worst_ticks
    );
    Ok(())
}

#[test]
fn rescue_ideal_preserves_decimal_code_edges() -> Result<()> {
    let s = Settings::parse(&BTreeMap::from([("--vref".into(), "1.6".into())]))?;
    assert_eq!(s.ideal(0.3), 3);
    assert_eq!(s.ideal(0.3_f64.next_down()), 2);
    assert_eq!(s.ideal(1.6), 15);
    assert_eq!(s.ideal(0.), 0);
    Ok(())
}
