use crate::deck::{load_deck, LoadedDeck, Probe};
use crate::{number, parse_flags_with, quoted, Result};
use std::path::Path;
use zams_solve::{Circuit, Node, SoaPeak, GROUND};

fn terminals(deck: &LoadedDeck, label: &str, c: &Circuit) -> Result<(Node, Node)> {
    let label = label.to_ascii_lowercase();
    if let Some((p, n)) = label
        .strip_prefix("v(")
        .and_then(|s| s.strip_suffix(')'))
        .and_then(|s| s.split_once(','))
    {
        let node = |s: &str| deck.resolve(&Probe::Voltage(s.trim().into()), c);
        Ok((node(p)?, node(n)?))
    } else {
        Ok((deck.resolve(&Probe::parse(&label)?, c)?, GROUND))
    }
}

pub(super) struct Monitor {
    probe: String,
    limit: f64,
}

impl Monitor {
    pub fn new(probe: String, limit: f64) -> Result<Self> {
        if !limit.is_finite() || limit < 0. {
            return Err("SOA limit must be finite and nonnegative".into());
        }
        Ok(Self { probe, limit })
    }
    fn report(&self, peak: SoaPeak) -> String {
        let verdict = if peak.value.abs() > self.limit {
            "true"
        } else if peak.time_resolved {
            "false"
        } else {
            "null"
        };
        if verdict == "null" {
            eprintln!("warning: SOA for {} is undecidable because the time dependence has no known resolution bound", self.probe);
        }
        format!(
            "{{{}\"probe\":{},\"time_s\":{},\"value\":{},\"peak_abs\":{},\"limit\":{},\"violated\":{}}}",
            crate::JSON_V1_PREFIX, quoted(&self.probe), peak.time, peak.value, peak.value.abs(), self.limit,
            verdict
        )
    }
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let mut probes = Vec::new();
    let mut limits = Vec::new();
    let Some(flags) = parse_flags_with(
        args,
        &[
            "--netlist",
            "--probe",
            "--limit",
            "--typed-vams",
            "--top",
            "--osdi",
            "--param-seed",
            "--parasitics",
        ],
        |flag, value| {
            match flag {
                "--probe" => probes.push(value.to_owned()),
                "--limit" => limits.push(value.to_owned()),
                _ => return false,
            }
            true
        },
    )?
    else {
        println!(
            "Usage: zams soa --netlist FILE [--probe EXPR --limit X]... [--typed-vams FILE [--top MODULE]]
Use .soa EXPR LIMIT cards or override them with command-line pairs in order.
EXPR is v(p,n), v(p) or i(branch). Each limit applies to the absolute peak
over .tran in volts or amperes. Only a peak strictly above its limit violates.
One monitor prints a JSON object. Multiple monitors print an ordered JSON array."
        );
        return Ok(());
    };
    if probes.len() != limits.len() {
        return Err("soa requires one --limit per --probe".into());
    }
    let deck = load_deck(
        Path::new(flags.get("--netlist").ok_or("missing --netlist")?),
        &flags,
    )?;
    crate::sim::noise::reject_unsupported(&deck, "soa")?;
    let requested = probes
        .into_iter()
        .zip(limits)
        .map(|(p, l)| Monitor::new(p, number("--limit", &l)?))
        .collect::<Result<Vec<_>>>()?;
    let monitors = if requested.is_empty() {
        &deck.soa
    } else {
        &requested
    };
    if monitors.is_empty() {
        return Err("expected a .soa card or --probe and --limit".into());
    }
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let c = deck.circuit()?;
    let pairs = monitors
        .iter()
        .map(|m| terminals(&deck, &m.probe, &c))
        .collect::<Result<Vec<_>>>()?;
    let resistances = deck.resistances(&c)?;
    let mut sim = resistances.start(c, deck.transient_config()?, vec![])?;
    // The solver owns the SOA step loop. Check its underlying trajectory
    // before reporting peaks, then replay from the same initial state.
    if !resistances.is_empty() {
        let initial = sim.snapshot()?;
        resistances.advance(&mut sim, stop)?;
        sim.restore(&initial)?;
    }
    let peaks = sim.peak_soa_batch(&pairs, stop)?;
    let reports: Vec<_> = monitors
        .iter()
        .zip(peaks)
        .map(|(m, peak)| m.report(peak))
        .collect();
    if reports.len() == 1 {
        println!("{}", reports[0]);
    } else {
        println!("[{}]", reports.join(","));
    }
    Ok(())
}
