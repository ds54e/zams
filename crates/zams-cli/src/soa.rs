use crate::deck::load_transient_deck;
use crate::deck::LoadedDeck;
use crate::{number, parse_flags_with, quoted, Result};
use std::io::Write as _;
use std::path::Path;
use zams_solve::{Circuit, SoaPeak};
mod aging;

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Absolute,
    Max,
    Min,
}

#[derive(Clone, PartialEq)]
pub(super) struct Monitor {
    probe: String,
    limit: f64,
    assertion: bool,
    kind: Kind,
}

impl Monitor {
    pub fn new(probe: String, limit: f64) -> Result<Self> {
        Self::card(probe, limit, false, "limit")
    }
    pub fn card(probe: String, limit: f64, assertion: bool, kind: &str) -> Result<Self> {
        let kind = match kind.to_ascii_lowercase().as_str() {
            "min" => Kind::Min,
            "max" => Kind::Max,
            _ => Kind::Absolute,
        };
        if !limit.is_finite() || (kind == Kind::Absolute && limit < 0.) {
            return Err("SOA limit must be finite and nonnegative".into());
        }
        Ok(Self {
            probe,
            limit,
            assertion,
            kind,
        })
    }
    fn exceeds(&self, v: f64) -> bool {
        match self.kind {
            Kind::Absolute => v.abs() > self.limit,
            Kind::Max => v > self.limit,
            Kind::Min => v < self.limit,
        }
    }
    fn report(&self, peak: SoaPeak) -> String {
        let verdict = if self.exceeds(peak.value) {
            "true"
        } else if peak.time_resolved {
            "false"
        } else {
            "null"
        };
        if verdict == "null" {
            let _ = writeln!(std::io::stderr(), "warning: SOA for {} is undecidable because the time dependence has no known resolution bound", self.probe);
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
            "--aging",
            "--thermal-history",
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
        writeln!(std::io::stdout(),
            "Usage: zams soa --netlist FILE [--probe EXPR --limit X]... [--typed-vams FILE [--top MODULE]]
Use .assert EXPR LIMIT for mandatory checks (also max=V or min=V).
--aging FILE --thermal-history FILE compares fresh and aged stresses.
BTI recovery is unmodeled. See docs/reliability.md for parameters and units.
Use .soa EXPR LIMIT cards or override them with command-line pairs in order.
EXPR is v(p,n), v(p) or i(branch). Each limit applies to the absolute peak
over .tran in volts or amperes. Only a peak strictly above its limit violates.
One monitor prints a JSON object. Multiple monitors print an ordered JSON array."
        )?;
        return Ok(());
    };
    if probes.len() != limits.len() {
        return Err("soa requires one --limit per --probe".into());
    }
    let deck = load_transient_deck(
        Path::new(flags.get("--netlist").ok_or("missing --netlist")?),
        &flags,
    )?;
    crate::sim::noise::reject_unsupported(&deck, "soa")?;
    let mut requested = probes
        .into_iter()
        .zip(limits)
        .map(|(p, l)| Monitor::new(p, number("--limit", &l)?))
        .collect::<Result<Vec<_>>>()?;
    if requested.is_empty() {
        requested.clone_from(&deck.soa);
    } else {
        requested.extend(deck.soa.iter().filter(|m| m.assertion).cloned());
    }
    if let Some(path) = flags.get("--aging") {
        return aging::run(
            deck,
            &requested,
            path,
            flags
                .get("--thermal-history")
                .ok_or("missing --thermal-history")?,
        );
    }
    if flags.contains_key("--thermal-history") {
        return Err("--thermal-history requires --aging".into());
    }
    if requested.is_empty() {
        return Err("expected .soa, .assert or --probe and --limit".into());
    }
    let (report, failed) = evaluate(&deck, deck.circuit()?, &requested, None)?;
    writeln!(std::io::stdout(), "{report}")?;
    verdict(failed)
}

fn verdict(failed: bool) -> Result<()> {
    if failed {
        return Err(".assert violated or UNKNOWN".into());
    }
    Ok(())
}

pub(super) fn check_assertions(deck: &LoadedDeck) -> Result<()> {
    if deck.soa.iter().any(|m| m.assertion) {
        crate::sim::noise::reject_unsupported(deck, ".assert")?;
        let (report, failed) = evaluate(deck, deck.circuit()?, &deck.soa, None)?;
        if failed {
            let _ = writeln!(std::io::stderr(), "{report}");
        }
        verdict(failed)?;
    }
    Ok(())
}

fn evaluate(
    deck: &LoadedDeck,
    c: Circuit,
    monitors: &[Monitor],
    mut aging: Option<&mut aging::Exposure>,
) -> Result<(String, bool)> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let mut pairs = monitors
        .iter()
        .map(|m| {
            let (p, n) = deck.resolve_pair(&m.probe, &c)?;
            Ok(if m.kind == Kind::Min {
                (n, p, true)
            } else {
                (p, n, m.kind == Kind::Max)
            })
        })
        .collect::<Result<Vec<_>>>()?;
    // Resolution belongs to the stress trajectory even without .assert.
    // Keep this internal peak out of the requested monitor reports.
    if let Some(a) = &aging {
        pairs.push((a.voltage.0, a.voltage.1, false));
    }
    let resistances = deck.resistances(&c)?;
    let mut sim = crate::sim::start_transient(deck, c, deck.transient_config()?, &resistances)?;
    // The solver owns the SOA step loop. Check its underlying trajectory
    // before reporting peaks, then replay from the same initial state.
    if !resistances.is_empty() {
        let initial = sim.snapshot()?;
        resistances.advance(&mut sim, stop)?;
        sim.restore(&initial)?;
    }
    let peaks = if aging.is_none() && pairs.iter().all(|p| !p.2) {
        sim.peak_soa_batch(
            &pairs.iter().map(|&(p, n, _)| (p, n)).collect::<Vec<_>>(),
            stop,
        )?
    } else {
        sim.peak_soa_with(&pairs, stop, |step| {
            if let Some(a) = aging.as_mut() {
                a.accept(step)?;
            }
            Ok(())
        })?
    };
    if let Some(a) = aging {
        a.time_resolved = peaks.last().is_some_and(|p| p.time_resolved);
    }
    let mut failed = false;
    let reports = monitors
        .iter()
        .zip(peaks)
        .map(|(m, mut peak)| {
            if m.kind == Kind::Min {
                peak.value = -peak.value;
            }
            failed |= m.assertion && (!peak.time_resolved || m.exceeds(peak.value));
            m.report(peak)
        })
        .collect::<Vec<_>>();
    Ok((
        if reports.len() == 1 {
            reports[0].clone()
        } else {
            format!("[{}]", reports.join(","))
        },
        failed,
    ))
}
