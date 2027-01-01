//! Translate live-solve failures into deterministic, located diagnostics.
use super::LoadedDeck;
use crate::{
    devices::{BehaviorChecks, Control, Extra},
    quoted, Result,
};
use std::{io::Write, path::PathBuf};
use zams_cli::json_envelope::v1_header;
use zams_solve::SourceLine;

#[derive(Default)]
pub(super) struct Report {
    pub enabled: bool,
    pub doctor: bool,
    pub stubs: Vec<crate::front::PrunedStub>,
    pub circuit: Option<zams_solve::Circuit>,
    pub netlist: PathBuf,
    pub lines: Vec<zams_solve::SpiceLine>,
    pub behaviors: BehaviorChecks,
    floating_gate: bool,
    sites: Vec<Site>,
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    // Reserve the result stream before loading any native models.
    let mut out = crate::result_output()?;
    let mut report = Report {
        enabled: true,
        ..Report::default()
    };
    let result = super::execute(args, &mut report);
    let (status, causes) = match &result {
        Ok(()) => ("pass", String::new()),
        Err(err) => report.failure(&err.to_string()),
    };
    let header = v1_header(Some("zams.why/1"), status);
    let mapping = report
        .stubs
        .iter()
        .map(|stub| {
            format!(
                r#"{{"node":{},"neighbor":{},"capacitor":{}}}"#,
                quoted(&stub.leaf),
                quoted(&stub.neighbor),
                quoted(&stub.capacitor)
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    writeln!(
        out,
        r#"{{{header},"causes":[{causes}],"pruned_floating_stubs":{},"stub_mapping":[{mapping}]}}"#,
        report.stubs.len()
    )?;
    result
}

const FLOATING: (&str, &str) = (
    "floating_node",
    "Connect the floating network to node 0 through a DC path.",
);

const INCLUDE: (&str, &str) = (
    "include",
    "Check the include path relative to the declaring file.",
);

// Prefer an explicit conflict or missing DC reference over the consequent
// factorization failure. Never infer success from a lack of known patterns.
fn diagnosis(message: &str) -> (&'static str, &'static str) {
    let has = |words: &[&str]| words.iter().any(|w| message.contains(w));
    if message.starts_with("cannot open include ") {
        INCLUDE
    } else if has(&[
        "unknown probe",
        "unknown noise output node",
        "unknown measurement node",
    ]) {
        (
            "output",
            "Check the output node or branch against the elaborated circuit.",
        )
    } else if has(&["initial condition", "initial voltage", ".ic "]) {
        (
            "initial_condition",
            "Reconcile initial conditions with the driven node voltages.",
        )
    } else if has(&["ideal constraint conflict", "voltage-source loop"]) {
        (
            "voltage_conflict",
            "Check the named voltage laws and remove the conflicting drive or add series resistance.",
        )
    } else if has(&["no dc path"]) {
        FLOATING
    } else if has(&[
        "non-finite",
        "nonfinite",
        "division by zero",
        "invalid initial device stamp",
        "invalid helix-lu input values",
    ]) {
        (
            "nonfinite",
            "Check expression domains and denominators at the failing bias or time.",
        )
    } else if !has(&["structurally singular matrix"])
        && has(&[
            "dc portfolio exhausted",
            "converg",
            "newton",
            "timestep",
            "time step",
        ])
    {
        (
            "convergence",
            "Check the last bias, model limits and discontinuities near the failure.",
        )
    } else if has(&["singular", "ill-conditioned"]) {
        (
            "singular_matrix",
            "Break redundant ideal loops and check independent paths to ground.",
        )
    } else if has(&["undefined parameter", "unknown parameter"]) {
        (
            "undefined_parameter",
            "Define the parameter in the active scope or correct its name.",
        )
    } else if has(&["unknown subcircuit", "unknown subckt"]) {
        (
            "missing_subcircuit",
            "Include the subcircuit definition and check the instance name and pins.",
        )
    } else if has(&["model", "diode", "bjt", "invalid circuit data"]) {
        (
            "model",
            "Check the model name, active library section and parameter values.",
        )
    } else if has(&["resistance", "resistor", "capacitance", "inductance"]) {
        (
            "invalid_passive",
            "Check the passive value and units and supply a positive finite value.",
        )
    } else if has(&["unknown independent source", "unknown controlling branch"]) {
        (
            "missing_source",
            "Check the branch or independent source name against the active devices.",
        )
    } else if has(&["include", "no such file"]) {
        INCLUDE
    } else {
        (
            "syntax",
            "Check the indicated card, terminal count, units and expression syntax.",
        )
    }
}

struct Site {
    file: PathBuf,
    line: usize,
    name: String,
    confidence: u8,
}

impl Report {
    pub(super) fn add(&mut self, loc: Option<&SourceLine>, name: &str, confidence: u8) {
        if let Some(loc) = loc {
            self.sites.push(Site {
                file: loc.file.to_path_buf(),
                line: loc.line,
                name: name.to_owned(),
                confidence,
            });
        }
    }

    // A gate can occur in a structural witness just because a supply drives
    // it. Only trust named floating nodes or gates with no DC terminal at
    // all. The latter also covers a jump failure after an IC clamp releases.
    fn locate_gates(&mut self, deck: &LoadedDeck, floating: &[&str]) {
        let mut gates = std::collections::BTreeMap::new();
        for e in deck.elements().iter().filter(|e| e.kind == 'm') {
            if let Some(gate) = e.nodes.get(1) {
                gates.entry(gate.as_str()).or_insert(e.location.as_ref());
            }
        }
        for (extra, loc) in &deck.extra {
            if let Extra::Mos1(pins, ..) = extra {
                gates.entry(&pins[1]).or_insert(loc.as_ref());
            }
        }
        if gates.is_empty() {
            return;
        }
        gates.remove("0");
        let mut connected = |node: &str| {
            if !floating.contains(&node) {
                gates.remove(node);
            }
        };
        for e in deck.elements() {
            if !matches!(e.kind, 'c' | 'i') {
                for (i, node) in e.nodes.iter().enumerate() {
                    if !(e.kind == 'm' && i == 1) {
                        connected(node);
                    }
                }
            }
        }
        for (extra, _) in &deck.extra {
            match extra {
                Extra::Mos1([d, _, s, b], ..) => {
                    connected(d);
                    connected(s);
                    connected(b);
                }
                Extra::Linear { p, n, .. }
                | Extra::Laplace { p, n, .. }
                | Extra::Behavior { p, n, .. }
                | Extra::Resistor(_, [p, n], _)
                | Extra::CurrentSwitch { pins: [p, n], .. }
                | Extra::FileSource { pins: [p, n], .. } => {
                    connected(p);
                    connected(n);
                }
                Extra::Mutual(..) | Extra::Nodeset(..) => {}
            }
        }
        for (gate, loc) in gates {
            self.add(loc, gate, 100);
            self.floating_gate = true;
        }
    }

    // Some solver errors identify only an unknown, or the matrix entry
    // stamped by a passive. Use the actual elaborated point, including
    // parameter expansion and hierarchy, to recover its physical origin.
    pub(super) fn locate(&mut self, deck: &LoadedDeck, message: &str) {
        let lower = message.to_ascii_lowercase();
        let floating = [
            "no dc path to ground at ",
            "floating or weakly grounded at ",
        ]
        .iter()
        .find_map(|s| {
            lower
                .split_once(s)
                .map(|(_, tail)| tail.split(';').next().unwrap())
        })
        .into_iter()
        .flat_map(|nodes| nodes.split(", "))
        .collect::<Vec<_>>();
        let (category, singular, gate_check) = classify(&lower);
        if gate_check {
            self.locate_gates(deck, &floating);
            if self.floating_gate {
                return;
            }
        }
        if category == "nonfinite" {
            for (index, bad) in std::mem::take(&mut self.behaviors) {
                if bad.load(std::sync::atomic::Ordering::Relaxed) {
                    let (extra, loc) = &deck.extra[index];
                    if let Extra::Behavior { name, .. } = extra {
                        self.add(loc.as_ref(), name, 100);
                    }
                }
            }
        }
        let mut device = |name: &str, loc: Option<&SourceLine>| {
            if lower.contains(&format!("* {name} [row ")) {
                self.add(loc, name, 99);
            } else if lower.contains(&format!("i({name}) at "))
                || lower.contains(&format!(": {name}: "))
            {
                self.add(loc, name, 95);
            }
        };
        for (extra, loc) in &deck.extra {
            if let Some(name) = extra.branch_name() {
                device(name, loc.as_ref());
            }
        }
        for element in deck.elements() {
            device(&element.name, element.location.as_ref());
        }
        // A numeric pivot may have no branch name. Prefer sources whose
        // output or control occurs in the witness over other candidates.
        if singular {
            let implicated = |n: &str| {
                floating.contains(&n)
                    || lower.contains(&format!("[{n} (terminal at "))
                    || lower.contains(&format!(", {n} (terminal at "))
            };
            for (extra, loc) in &deck.extra {
                if let Extra::Linear {
                    name,
                    p,
                    n,
                    control,
                    ..
                } = extra
                {
                    let linked = implicated(p)
                        || implicated(n)
                        || match control {
                            Control::Voltage { p, n, .. } => implicated(p) || implicated(n),
                            Control::Current(branch) => lower.contains(&format!("i({branch})")),
                        };
                    self.add(loc.as_ref(), name, if linked { 98 } else { 60 });
                }
            }
            for e in deck.elements() {
                if matches!(e.kind, 'e' | 'g' | 'h' | 'f') {
                    let linked = e.nodes.iter().any(|n| implicated(n));
                    self.add(e.location.as_ref(), &e.name, if linked { 98 } else { 60 });
                }
            }
        }
        // A failed Jacobian can name only the pivot. A weak grounding
        // warning at one Newton iterate does not prove a floating network.
        let numerical = matches!(category, "nonfinite" | "convergence");
        if numerical && self.sites.is_empty() {
            for (extra, loc) in &deck.extra {
                if let Extra::Behavior { name, p, n, .. } = extra {
                    let implicated =
                        floating.contains(&p.as_str()) || floating.contains(&n.as_str());
                    self.add(loc.as_ref(), name, if implicated { 80 } else { 55 });
                }
            }
        }
        for element in deck.elements() {
            let loc = element.location.as_ref();
            if let Some(node) = element
                .nodes
                .iter()
                .find(|n| floating.contains(&n.as_str()))
            {
                self.add(loc, node, if category == "nonfinite" { 65 } else { 97 });
            }
            if lower.contains("invalid device parameter")
                && matches!(element.kind, 'l' | 'c')
                && element
                    .args
                    .first()
                    .and_then(|v| crate::expr::scalar(v).ok())
                    .is_some_and(|x| x < 0. || (x == 0. && element.kind == 'l'))
            {
                self.add(loc, &element.name, 99);
            }
            if lower.contains("invalid circuit data")
                && matches!(element.kind, 'd' | 'q' | 'j' | 'm')
            {
                self.add(loc, &element.name, 60);
            }
        }
    }

    // Front-end diagnostics can have nested file:line prefixes. Use the
    // original cards for names, without reopening paths from diagnostics.
    fn frontend<'a>(&mut self, mut detail: &'a str) -> &'a str {
        if detail.starts_with("DC solve at temp=") {
            if let Some((_, rest)) = detail.split_once(": ") {
                detail = rest;
            }
        }
        while let Some((prefix, rest)) = detail.split_once(": ") {
            let Some((file, line)) = prefix.rsplit_once(':') else {
                break;
            };
            let Ok(line) = line.parse::<usize>() else {
                break;
            };
            detail = rest;
            let include = rest
                .strip_prefix("cannot open include ")
                .and_then(|tail| tail.split_once(": "))
                .map(|(file, _)| file);
            let name = self
                .lines
                .iter()
                .find(|card| {
                    card.source.as_ref().is_some_and(|loc| {
                        loc.line == line && loc.file.as_ref() == std::path::Path::new(file)
                    })
                })
                .map(|card| crate::cards::split(&card.text).0)
                .or_else(|| {
                    rest.starts_with("unknown noise output node ")
                        .then_some(".noise")
                })
                .or_else(|| {
                    // Deferred includes can exist only in the error context.
                    let (card, _) = rest.split_once(": ")?;
                    if card.contains(['/', '\\']) {
                        return None;
                    }
                    card.split_whitespace().next()
                })
                .unwrap_or_default()
                .to_ascii_lowercase();
            self.sites.push(Site {
                file: file.into(),
                line,
                name: include.map_or(name, str::to_owned),
                confidence: 98,
            });
        }
        detail
    }

    fn failure(&mut self, message: &str) -> (&'static str, String) {
        let lower = self.frontend(message).to_ascii_lowercase();
        let refusal = self.netlist.as_os_str().is_empty()
            || !self.netlist.is_file()
            || lower.contains("no circuit elements")
            || lower.starts_with("--")
            || lower.contains("requires a single deck point")
            || lower.contains("does not support")
            || lower.contains("point limit");
        let (category, fix) = if refusal {
            (
                "input",
                "Check the command options, readable inputs and supported analysis.",
            )
        } else if self.floating_gate {
            FLOATING
        } else {
            diagnosis(&lower)
        };
        // Builder diagnostics without an attached location.
        let control = lower.strip_prefix("unknown controlling branch ");
        for card in std::mem::take(&mut self.lines) {
            let (head, args) = crate::cards::split(&card.text);
            if head.eq_ignore_ascii_case(".ac") && lower.contains("ac sweep requires") {
                self.add(card.source.as_ref(), ".ac", 90);
            } else if head.eq_ignore_ascii_case(".model") && lower.contains("invalid circuit data")
            {
                self.add(card.source.as_ref(), ".model", 70);
            } else if head.eq_ignore_ascii_case(".ic") && lower.contains("unknown .ic node") {
                self.add(card.source.as_ref(), ".ic", 80);
            } else if control.is_some_and(|name| {
                args.split_whitespace()
                    .any(|arg| arg.eq_ignore_ascii_case(name))
            }) {
                self.add(card.source.as_ref(), &head.to_ascii_lowercase(), 80);
            }
        }
        if self.sites.is_empty() {
            self.sites.push(Site {
                file: self.netlist.clone(),
                line: 0,
                name: String::new(),
                confidence: 40,
            });
        }
        self.sites.sort_by_key(|s| std::cmp::Reverse(s.confidence));
        let mut seen = std::collections::BTreeSet::new();
        let causes = self
            .sites
            .iter()
            .filter(|s| seen.insert((&s.file, s.line)))
            .take(3)
            .enumerate()
            .map(|(i, site)| site.json(i + 1, category, message, fix))
            .collect::<Vec<_>>()
            .join(",");
        (if refusal { "refusal" } else { "fail" }, causes)
    }
}

// Strip nested `file:line: ` prefixes, as `Report::frontend` does, so that
// keywords inside a deck path never steer the diagnosis.
fn strip_located(mut detail: &str) -> &str {
    if detail.starts_with("dc solve at temp=") || detail.starts_with("DC solve at temp=") {
        if let Some((_, rest)) = detail.split_once(": ") {
            detail = rest;
        }
    }
    while let Some((prefix, rest)) = detail.split_once(": ") {
        match prefix.rsplit_once(':') {
            Some((_, line)) if line.parse::<usize>().is_ok() => detail = rest,
            _ => break,
        }
    }
    detail
}

// Category of a lowercased live-solve error, whether it reports a singular
// matrix and whether it warrants the floating-gate check. Only the
// diagnostic text after any location counts.
fn classify(lower: &str) -> (&'static str, bool, bool) {
    let detail = strip_located(lower);
    let category = diagnosis(detail).0;
    let singular = detail.contains("singular") || detail.contains("ill-conditioned");
    let gate_check = (singular && matches!(category, "singular_matrix" | "convergence"))
        || detail.contains("underdetermined jump state");
    (category, singular, gate_check)
}

impl Site {
    fn json(&self, rank: usize, category: &str, message: &str, fix: &str) -> String {
        let confidence = f64::from(self.confidence) / 100.;
        let summary = if rank == 1 || self.name.is_empty() {
            message.to_owned()
        } else {
            format!(
                "Check {} at {}:{} for the same fault.",
                self.name,
                self.file.display(),
                self.line
            )
        };
        format!(
            r#"{{"category":"{category}","confidence":{confidence},"location":{{"file":{},"line":{}}},"node_or_device":{},"rank":{rank},"suggested_fix":{},"summary":{}}}"#,
            quoted(&self.file.to_string_lossy()),
            self.line,
            quoted(&self.name),
            quoted(fix),
            quoted(&summary)
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deck_path_keywords_do_not_steer_live_diagnosis() {
        for (message, category) in [
            (
                "/tmp/singular_test/foo.sp:12: unknown parameter x",
                "undefined_parameter",
            ),
            (
                "/tmp/gmin_timestep_failed/a.sp:3: /tmp/newton/b.sp:7: unknown subcircuit amp",
                "missing_subcircuit",
            ),
            (
                r"c:\singular\nonfinite\deck.sp:4: resistance must be positive",
                "invalid_passive",
            ),
            (
                "dc solve at temp=27: /tmp/ill-conditioned/x.sp:9: unknown parameter w",
                "undefined_parameter",
            ),
        ] {
            assert_eq!(classify(message), (category, false, false), "{message}");
        }
        // Genuine diagnostics after a location still classify and gate-check.
        assert_eq!(
            classify("/tmp/ok/foo.sp:12: singular matrix at row 3"),
            ("singular_matrix", true, true)
        );
        assert_eq!(
            classify("structurally singular matrix"),
            ("singular_matrix", true, true)
        );
        assert_eq!(
            classify("timestep too small"),
            ("convergence", false, false)
        );
    }
}
