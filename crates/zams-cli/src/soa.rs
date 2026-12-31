use crate::deck::load_transient_deck;
use crate::deck::LoadedDeck;
use crate::{number, parse_flags_with, quoted, Exit, Result};
use std::collections::BTreeMap;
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
    pub(super) probe: String,
    limit: f64,
    pub(super) assertion: bool,
    pub(super) origin: Option<zams_solve::SourceLine>,
    kind: Kind,
}

pub(crate) fn stress(
    deck: &LoadedDeck,
    c: &Circuit,
    probe: &str,
    limit: f64,
) -> Result<zams_solve::SoaStress> {
    let (a, times) = if let Some((v, i)) = probe.split_once('*') {
        if !v.to_ascii_lowercase().starts_with("v(") || !i.to_ascii_lowercase().starts_with("i(") {
            return Err("power stress requires v(p,n)*i(branch)".into());
        }
        (v, Some(deck.resolve_pair(i, c)?))
    } else {
        (probe, None)
    };
    Ok(zams_solve::SoaStress {
        pair: deck.resolve_pair(a, c)?,
        times,
        limit,
        signed: false,
    })
}

impl Monitor {
    pub fn new(probe: String, limit: f64) -> Result<Self> {
        Self::card(probe, limit, false, "limit")
    }
    pub fn card(probe: String, limit: f64, assertion: bool, kind: &str) -> Result<Self> {
        let kind = match kind.to_ascii_lowercase().as_str() {
            "min" => Kind::Min,
            "max" => Kind::Max,
            "limit" => Kind::Absolute,
            _ => return Err(format!("unknown SOA limit kind {kind}").into()),
        };
        if !limit.is_finite() || (kind == Kind::Absolute && limit < 0.) {
            return Err("SOA limit must be finite and nonnegative".into());
        }
        Ok(Self {
            probe,
            limit,
            assertion,
            origin: None,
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
            "--cmin",
            "--probe",
            "--limit",
            "--aging",
            "--thermal-history",
            "--typed-vams",
            "--top",
            "--osdi",
            "--param-seed",
            "--parasitics",
            "--threads",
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
        writeln!(crate::outcome::stdout(),
            "Usage: zams sim --soa --netlist FILE [--probe EXPR --limit X]... [--typed-vams FILE [--top MODULE]]
Use --threads N to set the solver worker budget.
Use .assert EXPR LIMIT for mandatory checks (also max=V or min=V).
--aging FILE --thermal-history FILE compares fresh and aged stresses.
BTI supports optional recovery. Use HCI or hci_lucky for drain stress.
See docs/reliability.md for parameters and units.
Use .soa EXPR LIMIT cards or override them with command-line pairs in order.
EXPR is v(p,n), v(p), i(branch) or v(p,n)*i(branch). Limits apply to the absolute
peak in V, A or W. --json checks include peak t_s and dwell_s above the limit. Only a peak strictly above its limit violates.
One monitor prints a JSON object. Multiple monitors print an ordered JSON array."
        )?;
        return Ok(());
    };
    if probes.len() != limits.len() {
        return Err("soa requires one --limit per --probe".into());
    }
    let workers = flags
        .contains_key("--threads")
        .then(|| crate::analysis::threads(&flags))
        .transpose()?;
    crate::outcome::phase(crate::Exit::Input);
    let mut out = crate::result_output()?;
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
            flags.get("--cmin"),
            workers,
            out,
        );
    }
    if flags.contains_key("--thermal-history") {
        return Err("--thermal-history requires --aging".into());
    }
    if requested.is_empty() {
        return Err("expected .soa, .assert or --probe and --limit".into());
    }
    let mut builder = deck.builder()?;
    crate::sim::stamp_cmin(&mut builder, flags.get("--cmin"))?;
    let (report, failed) = evaluate(
        &deck,
        deck.finish_circuit(builder)?,
        &requested,
        None,
        workers,
        Scope::Explicit(0),
    )?;
    writeln!(out, "{report}")?;
    verdict(failed)
}

fn verdict(failed: Option<(&Monitor, Exit)>) -> Result<()> {
    if let Some((assertion, exit)) = failed {
        return Err(exit.error(crate::front::located_at(
            assertion.origin.as_ref(),
            ".assert violated or UNKNOWN",
        )));
    }
    Ok(())
}

#[derive(Clone, Copy)]
pub(super) enum Scope {
    Point(usize),
    // Only an explicit sim --soa request grades advisory monitors.
    Explicit(usize),
    Session,
    Trial(usize),
    // Campaign workers also solve padding, pilot and spot-check trials.
    // Only the ordered ledger reduction may publish their verdicts.
    Campaign,
}

pub(super) fn validate_assertions(
    deck: &LoadedDeck,
    circuit: &Circuit,
    has_tran: bool,
) -> Result<()> {
    bind(
        deck,
        circuit,
        // Direct transient runs also publish advisory peaks. Bind their
        // probes during the compatibility dry run, before any solve.
        deck.soa
            .iter()
            .filter(|m| m.assertion || deck.tran.is_some()),
        has_tran,
    )
    .map(drop)
}

// Intersect signed bounds on the resolved quantity before negating minima.
// Equivalent spellings such as v(out) and v(out,0) share bounds. Keep each
// original monitor in order for its own peak, dwell and diagnostic.
pub(super) fn bind<'a>(
    deck: &LoadedDeck,
    circuit: &Circuit,
    monitors: impl Iterator<Item = &'a Monitor>,
    has_tran: bool,
) -> Result<Vec<zams_solve::SoaStress>> {
    let mut bounds = BTreeMap::new();
    monitors
        .map(|m| {
            let origin = m.origin.as_ref();
            if m.assertion && !has_tran {
                return Err(
                    crate::front::located_at(origin, ".assert or .biaschk requires .tran").into(),
                );
            }
            let mut spec = stress(deck, circuit, &m.probe, m.limit).map_err(|e| {
                let cmd = if m.assertion { ".assert" } else { ".soa" };
                crate::front::located_at(origin, format!("{cmd}: {e}"))
            })?;
            if m.kind != Kind::Absolute {
                let (lo, hi) = bounds
                    .entry((spec.pair, spec.times))
                    .or_insert((f64::NEG_INFINITY, f64::INFINITY));
                spec.signed = true;
                if m.kind == Kind::Min {
                    *lo = lo.max(m.limit);
                    spec.pair = (spec.pair.1, spec.pair.0);
                    spec.limit = -m.limit;
                } else {
                    *hi = hi.min(m.limit);
                }
                if *lo > *hi {
                    return Err(Exit::Input.error(crate::front::located_at(
                        origin,
                        format!(".assert {} min={lo} exceeds max={hi}", m.probe),
                    )));
                }
            }
            Ok(spec)
        })
        .collect()
}

pub(super) fn reject_cosim_assertions(deck: &LoadedDeck) -> Result<()> {
    // A standalone transient would omit feedback from the digital engine.
    if let Some(monitor) = deck.soa.first() {
        let card = if monitor.assertion {
            ".assert or .biaschk"
        } else {
            ".soa"
        };
        return Err(Exit::Input.error(crate::front::located_at(
            monitor.origin.as_ref(),
            format!("{card} is unsupported in cosim on coupled waveforms"),
        )));
    }
    Ok(())
}

pub(super) fn check_assertions(deck: &LoadedDeck, scope: Scope) -> Result<()> {
    assess(deck, scope).map(drop)
}

pub(super) fn assess(deck: &LoadedDeck, scope: Scope) -> Result<Option<(bool, String)>> {
    assess_on(deck, scope, || deck.assertion_circuit())
}

pub(super) fn assess_on(
    deck: &LoadedDeck,
    scope: Scope,
    circuit: impl FnOnce() -> Result<Circuit>,
) -> Result<Option<(bool, String)>> {
    if deck.soa.iter().any(|m| m.assertion) {
        let circuit = circuit()?;
        validate_assertions(deck, &circuit, deck.tran.is_some())?;
        crate::sim::noise::reject_unsupported(deck, ".assert")?;
        let (report, failed) = evaluate(deck, circuit, &deck.soa, None, None, scope)?;
        if let Err(error) = verdict(failed) {
            match scope {
                // Direct analyses keep collecting outputs and all binding checks.
                Scope::Point(_) | Scope::Explicit(_) => {
                    let _ = writeln!(std::io::stderr(), "{error}\n{report}");
                    return Ok(Some((failed.unwrap().1 == Exit::Fail, report)));
                }
                // The trial writer emits diagnostics in trial order.
                Scope::Trial(_) => {
                    let exit = crate::outcome::classify(error.as_ref());
                    return Err(exit.error(format!("{error}\n{report}")));
                }
                Scope::Campaign | Scope::Session => return Err(error),
            }
        }
    }
    Ok(None)
}

pub(super) fn batch(deck: &LoadedDeck, point: Option<usize>) -> Result<String> {
    crate::sim::noise::reject_unsupported(deck, ".soa")?;
    let (report, failed) = evaluate(
        deck,
        deck.circuit()?,
        &deck.soa,
        None,
        None,
        point.map_or(Scope::Session, Scope::Point),
    )?;
    if let Err(error) = verdict(failed) {
        if point.is_none() {
            return Err(error);
        }
        let _ = writeln!(std::io::stderr(), "{error}\n{report}");
    }
    Ok(report)
}

fn evaluate<'a>(
    deck: &LoadedDeck,
    c: Circuit,
    monitors: &'a [Monitor],
    mut aging: Option<&mut aging::Exposure>,
    workers: Option<usize>,
    scope: Scope,
) -> Result<(String, Option<(&'a Monitor, Exit)>)> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let mut pairs = bind(deck, &c, monitors.iter(), true)?;
    let resistances = deck.resistances(&c)?;
    let dc_start = !deck.uic && resistances.is_empty();
    // Resolution belongs to the stress trajectory even without .assert.
    // Keep these internal peaks out of the requested monitor reports.
    if let Some(a) = &aging {
        for pair in a.voltage.resolution_pairs(&c, dc_start).chain(a.current) {
            pairs.push(zams_solve::SoaStress {
                pair,
                times: None,
                limit: f64::INFINITY,
                signed: false,
            });
        }
    }
    // soa_stresses observes every accepted endpoint, both sides of jumps,
    // and verified interior extrema. Give it the measurement trajectory,
    // including the source-frequency and Fourier limits used by .meas MAX.
    let (mut config, _) = crate::sim::measurement_config(deck, &c, &Default::default(), stop)?;
    if !deck.measures.iter().any(|m| m.analysis == "tran") {
        // A standalone monitor still needs the resolution of a MAX card.
        crate::sim::limit_measurement_step(&mut config, &c);
    }
    if let Some(n) = workers {
        config.osdi_workers = n;
    }
    let mut sim = crate::sim::start_transient(deck, c, config, &resistances)
        .map_err(crate::outcome::execution)?;
    // The solver owns the SOA step loop. Check its underlying trajectory
    // before reporting peaks, then replay from the same initial state.
    if !resistances.is_empty() {
        let initial = sim.snapshot()?;
        resistances
            .advance(&mut sim, stop)
            .map_err(crate::outcome::execution)?;
        sim.restore(&initial)?;
    }
    let peaks = sim
        .soa_stresses(&pairs, stop, |step| {
            if let Some(a) = aging.as_mut() {
                a.accept(step)?;
            }
            Ok(())
        })
        .map_err(crate::outcome::execution)?;
    if let Some(a) = aging {
        a.time_resolved = peaks[monitors.len()..].iter().all(|p| p.peak.time_resolved);
    }
    let mut failed = None;
    let reports = monitors
        .iter()
        .zip(peaks)
        .zip(pairs)
        .filter_map(|((m, reading), spec)| {
            let mut peak = reading.peak;
            let (p, n) = spec.pair;
            // A rail bound can settle a loose limit without claiming that the
            // sampled peak itself is resolved (e.g. for aging calculations).
            let bounded = !peak.time_resolved
                && spec.times.is_none()
                && dc_start
                && sim
                    .circuit
                    .soa_voltage_bound(p, n)
                    .is_some_and(|v| !m.exceeds(v) && !m.exceeds(-v));
            if m.kind == Kind::Min {
                peak.value = -peak.value;
            }
            let exit = if m.exceeds(peak.value) {
                crate::Exit::Fail
            } else if (!peak.time_resolved && !bounded) || !peak.value.is_finite() {
                crate::Exit::Inconclusive
            } else {
                crate::Exit::Ok
            };
            if m.assertion && exit != Exit::Ok && (failed.is_none() || exit == Exit::Fail) {
                failed = Some((m, exit));
            }
            // Sessions return the verdict to the caller without publishing
            // CLI checks or writing resolution warnings to the host's stderr.
            if matches!(scope, Scope::Session) {
                return None;
            }
            let mut check = crate::outcome::Check::new(
                &m.probe,
                if m.assertion { "assert" } else { "soa" },
                exit,
            );
            check.binding = m.assertion || matches!(scope, Scope::Explicit(_));
            check.t_s = Some(peak.time);
            check.dwell = Some(reading.dwell_s);
            check.object = Some(m.probe.clone());
            check.unit = Some(if m.probe.contains('*') {
                "W"
            } else if m.probe.to_ascii_lowercase().starts_with('i') {
                "A"
            } else {
                "V"
            });
            check.value = Some(peak.value);
            match m.kind {
                Kind::Absolute => {
                    check.min = Some(-m.limit);
                    check.max = Some(m.limit);
                    check.margin = Some(m.limit - peak.value.abs());
                }
                Kind::Max => {
                    check.max = Some(m.limit);
                    check.margin = Some(m.limit - peak.value);
                }
                Kind::Min => {
                    check.min = Some(m.limit);
                    check.margin = Some(peak.value - m.limit);
                }
            }
            if let Scope::Point(i) | Scope::Explicit(i) | Scope::Trial(i) = scope {
                check.point = Some(i);
                crate::outcome::check(check);
            }
            Some(m.report(peak, bounded))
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
