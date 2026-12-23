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
    pub probe: String,
    pub origin: Option<zams_solve::SourceLine>,
    limit: f64,
    pub assertion: bool,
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
            origin: None,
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
    fn report(&self, peak: SoaPeak, bounded: bool) -> String {
        let verdict = if self.exceeds(peak.value) {
            "true"
        } else if peak.time_resolved || bounded {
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
    failed.check()
}

#[derive(Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Verdict {
    #[default]
    Pass,
    Unknown,
    Violated,
}

#[derive(Debug)]
pub(super) struct AssertionError(&'static str);

impl std::fmt::Display for AssertionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.0)
    }
}

impl std::error::Error for AssertionError {}

impl Verdict {
    pub fn check(self) -> Result<()> {
        match self {
            Self::Pass => Ok(()),
            Self::Unknown => Err(AssertionError(".assert UNKNOWN").into()),
            Self::Violated => Err(AssertionError(".assert violated").into()),
        }
    }
}

pub(super) fn assess(deck: &LoadedDeck, advisory: bool) -> Result<(String, Verdict)> {
    if deck.soa.iter().any(|m| advisory || m.assertion) {
        crate::sim::noise::reject_unsupported(deck, ".assert/.soa")?;
        evaluate(deck, deck.circuit()?, &deck.soa, None)
    } else {
        Ok((String::new(), Verdict::Pass))
    }
}

pub(super) fn check_assertions(deck: &LoadedDeck) -> Result<()> {
    let (report, verdict) = assess(deck, false)?;
    if verdict != Verdict::Pass {
        let _ = writeln!(std::io::stderr(), "{report}");
    }
    verdict.check()
}

fn evaluate(
    deck: &LoadedDeck,
    c: Circuit,
    monitors: &[Monitor],
    mut aging: Option<&mut aging::Exposure>,
) -> Result<(String, Verdict)> {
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
    // Keep these internal peaks out of the requested monitor reports.
    if let Some(a) = &aging {
        pairs.push((a.voltage.0, a.voltage.1, false));
        if let Some((p, n)) = a.current {
            pairs.push((p, n, false));
        }
    }
    let resistances = deck.resistances(&c)?;
    let dc_start = !deck.uic && resistances.is_empty();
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
        a.time_resolved = peaks[monitors.len()..].iter().all(|p| p.time_resolved);
    }
    let mut failed = Verdict::Pass;
    let reports = monitors
        .iter()
        .zip(peaks)
        .zip(pairs)
        .map(|((m, mut peak), (p, n, _))| {
            // A rail bound can settle a loose limit without claiming that the
            // sampled peak itself is resolved (e.g. for aging calculations).
            let bounded = !peak.time_resolved
                && dc_start
                && sim
                    .circuit
                    .soa_voltage_bound(p, n)
                    .is_some_and(|v| !m.exceeds(v) && !m.exceeds(-v));
            if m.kind == Kind::Min {
                peak.value = -peak.value;
            }
            if m.assertion {
                if m.exceeds(peak.value) {
                    failed = Verdict::Violated;
                } else if !peak.time_resolved && !bounded {
                    failed = failed.max(Verdict::Unknown);
                }
            }
            m.report(peak, bounded)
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
