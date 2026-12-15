//! Check selected startup directives before duplicate node assignments are lost.
use super::*;

pub(super) fn has_uic(args: &str) -> bool {
    comma_fields(args).is_ok_and(|fields| fields.iter().any(|s| s.eq_ignore_ascii_case("uic")))
}

pub(crate) fn startup_directive(cmd: &str, args: &str) -> bool {
    cmd.eq_ignore_ascii_case(".ic")
        || cmd.eq_ignore_ascii_case(".nodeset")
        || ((cmd.eq_ignore_ascii_case(".tran") || cmd.eq_ignore_ascii_case("tran"))
            && has_uic(args))
}

fn valid_node(node: &str) -> bool {
    if node.is_empty()
        || node.contains([',', '=', '{', '}', '\'', '"'])
        || node.contains(char::is_whitespace)
    {
        return false;
    }
    // Parenthesized bit indices (e.g. bus[0](4)) belong to the terminal
    // name. Reject nested probes and extra groups such as V((x)) or V(x)(y).
    match node.split_once('(') {
        None => !node.contains(')'),
        Some((base, tail)) => {
            !base.is_empty()
                && !base.contains(')')
                && tail.strip_suffix(')').is_some_and(|index| {
                    !index.is_empty() && index.bytes().all(|b| b.is_ascii_digit())
                })
        }
    }
}

// Commas inside expressions are grouped by scan_fields. A bare parameter
// named v can also start a value or follow an operator.
fn value_end(fields: &[&str]) -> usize {
    for (i, field) in fields.iter().enumerate() {
        if *field == "," {
            return i;
        }
        if field.eq_ignore_ascii_case("v") {
            let operand = i == 0
                || fields[i - 1]
                    .ends_with(['+', '-', '*', '/', '^', '?', ':', '<', '>', '=', '&', '|']);
            if !operand || fields.get(i + 1).is_some_and(|pin| pin.starts_with('(')) {
                return i;
            }
        }
    }
    fields.len()
}

// Keep every assignment, including repeated targets on the same card. The
// native .ic grammar also accepts bare nodes and an omitted '='.
pub(super) fn assignments(
    cmd: &str,
    args: &str,
    env: &Env,
    key: DrawKey,
    mut visit: impl FnMut(&str, f64) -> Result<()>,
) -> Result<()> {
    let expected = format!("expected {cmd} V(node)=value");
    // Split V(node) into V and (node) just as the solver reader does.
    let fields = scan_fields(args, Fields::Initial).map_err(|e| format!("{expected}: {e}"))?;
    let mut rest = fields.as_slice();
    loop {
        let [kind, pin, tail @ ..] = rest else {
            return Err(expected.into());
        };
        if !kind.eq_ignore_ascii_case("v") {
            return Err(format!("{expected}, found {kind:?}").into());
        }
        let node = match pin.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
            Some(node) => node.trim(),
            None if cmd == ".ic" => pin,
            None => return Err(format!("{expected}, found {kind} {pin}").into()),
        };
        if !valid_node(node) {
            return Err(format!("{expected}, invalid single-node target {kind}{pin}").into());
        }
        let node = node.to_ascii_lowercase();
        let tail = match tail.strip_prefix(&["="]) {
            Some(rhs) => rhs,
            None if cmd == ".ic" => tail,
            None => return Err(format!("{expected}, missing '=' after V({node})").into()),
        };
        let end = value_end(tail);
        if end == 0 {
            return Err(format!("{expected}, missing value for V({node})").into());
        }
        if tail[..end].contains(&"=") {
            return Err(format!("{expected}, unexpected '=' in value for V({node})").into());
        }
        let draw = key.named(&format!("v({node})"));
        let rhs = tail[..end].join(" ");
        // Keep the existing per-group statistical draw keys for .ic.
        let volts = if cmd == ".ic" && statistical_expression(&rhs) {
            group_values(&rhs, env, draw).and_then(|s| value(&s, env, draw))
        } else {
            value(&rhs, env, draw)
        }
        .map_err(|e| format!("invalid {cmd} value for V({node}): {e}"))?;
        visit(&node, volts)?;
        rest = &tail[end..];
        if rest.is_empty() {
            return Ok(());
        }
        if let [",", next @ ..] = rest {
            if next.is_empty() || next[0] == "," {
                return Err(format!("{expected} after ','").into());
            }
            rest = next;
        }
    }
}

struct Setting {
    volts: f64,
    source: Option<SourceLine>,
}

#[derive(Default)]
struct NodeSettings {
    ic: Vec<Setting>,
    nodeset: Vec<Setting>,
}

#[derive(Default)]
pub(super) struct Voltages(BTreeMap<String, NodeSettings>);

impl Voltages {
    pub(super) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    // Emit only the first setting. Retain the first disagreement for the
    // ordered diagnostic pass after global and port resolution.
    pub(super) fn record(
        &mut self,
        name: &str,
        cmd: &str,
        volts: f64,
        source: Option<SourceLine>,
    ) -> bool {
        let node = self.0.entry(name.to_owned()).or_default();
        let settings = if cmd == ".ic" {
            &mut node.ic
        } else {
            &mut node.nodeset
        };
        let first = settings.is_empty();
        if first || (settings.len() == 1 && settings[0].volts != volts) {
            settings.push(Setting { volts, source });
        }
        first
    }

    // Resolve globals and port bindings before diagnosing conflicts. A failed
    // point emits no partial warnings, even if a later node has the error.
    fn warnings(&self) -> Result<Vec<String>> {
        let mut warnings = Vec::new();
        for (name, node) in &self.0 {
            for (cmd, settings) in [(".ic", &node.ic), (".nodeset", &node.nodeset)] {
                if let [first, other] = settings.as_slice() {
                    let mut message = format!(
                        "conflicting {cmd} values for V({name}): {} and {}",
                        first.volts, other.volts
                    );
                    if let Some(origin) = &first.source {
                        write!(message, " (first defined at {origin})")?;
                    }
                    return Err(located_at(other.source.as_ref(), message).into());
                }
            }
            if let (Some(ic), Some(guess)) = (node.ic.first(), node.nodeset.first()) {
                if ic.volts != guess.volts {
                    let mut message = format!(
                        "conflicting .ic and .nodeset for V({name}): .ic={} overrides .nodeset={}",
                        ic.volts, guess.volts
                    );
                    if let Some(origin) = &ic.source {
                        write!(message, " (.ic at {origin})")?;
                    }
                    warnings.push(located_at(guess.source.as_ref(), message));
                }
            }
        }
        Ok(warnings)
    }

    pub(super) fn report(&self, emit_warnings: bool) -> Result<()> {
        let warnings = self.warnings()?;
        if emit_warnings {
            for warning in warnings {
                eprintln!("warning: {warning}");
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cards(body: &str) -> Cards {
        Cards {
            lines: body
                .lines()
                .enumerate()
                .map(|(i, text)| SpiceLine {
                    text: text.into(),
                    source: Some(SourceLine {
                        file: Path::new("init.sp").into(),
                        line: i + 2,
                    }),
                })
                .collect(),
            ..Default::default()
        }
    }

    fn elaborate(src: &str) -> Result<SpiceDeck> {
        Ok(Template::new(&cards(src), 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0)
    }

    fn warnings(src: &str) -> Result<Vec<String>> {
        let cards = cards(src);
        let block = Block::read(&mut cards.lines.iter(), None)?;
        let mut expansion = Expansion::default();
        expansion.render_point(&block, &Env::new(), None, false, &mut Vec::new())?;
        expansion.initial.warnings()
    }

    #[test]
    fn uic_is_a_located_error_on_selected_transient_cards() -> Result<()> {
        for card in [
            ".TRAN 1n 4n UiC",
            "tran 1n 4n 0 1n, UIC",
            ".tran 1n 4n uic uic",
        ] {
            let src = format!("R1 out 0 1k\n{card}");
            let expected =
                "init.sp:3: unsupported .tran UIC: Zams requires DC operating-point initialization";
            for result in [elaborate(&src), parse_spice_cards(&cards(&src))] {
                assert_eq!(result.unwrap_err().to_string(), expected);
            }
        }
        let deck =
            elaborate(".param uic=4n\n.if 0\n.tran 1n 4n uic\n.endif\n.tran 1n {uic} 2n 1n")?;
        assert_eq!(deck.tran, Some((1e-9, 4e-9)));
        assert_eq!(deck.tran_start, 2e-9);
        assert!(!has_uic("1n {1 + uic } 'uic' uic_step"));
        Ok(())
    }

    #[test]
    fn spice_readers_agree_on_control_runs_and_conflicting_nodes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("startup.sp");
        for header in [
            "title",
            "simulator lang=spice",
            "simulator lang=spectre\nR2 (x 0) resistor r=1k\nsimulator lang=spice",
        ] {
            let line = header.lines().count() + 3;
            for (body, reason) in [
                (
                    ".control\ntran 1n 2n\n+ UIC ; comment\n.endc",
                    "unsupported .tran UIC",
                ),
                (".ic V(x)=1\n.ic v(X)=0", "conflicting .ic values for V(x)"),
                (
                    ".nodeset V(x)=1\n.nodeset v(X)=0",
                    "conflicting .nodeset values for V(x)",
                ),
            ] {
                std::fs::write(&path, format!("{header}\nR1 x 0 1k\n{body}\n.end"))?;
                let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
                let err = Template::new(&cards, 0)?
                    .elaborate(0, &mut BTreeSet::new())
                    .err()
                    .expect("invalid startup")
                    .to_string();
                assert!(
                    err.contains(&format!("startup.sp:{line}:"))
                        && (err.contains(reason)
                            || (reason.contains(".ic")
                                && err.contains("conflicting initial conditions for x"))),
                    "{err}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn mixed_case_targets_keep_parameter_expressions_and_voltage_bits() -> Result<()> {
        let src = cards(
            ".param Bias=1.0000000000000002 v=2
.iC V ( OuT ) = {max(BIAS, v / 2)}, v(Bus[0](4)) = 'bias / 3'
.NoDeSeT v ( Out ) = 1 < V && v ? bias : 0 V(BUS[0](4))={min(v, bias) / 3}",
        );
        let (deck, extra, ..) = Template::new(&src, 0)?.elaborate(0, &mut BTreeSet::new())?;
        let bias = 1.0000000000000002_f64;
        assert_eq!(extra.len(), 2);
        for ((device, _), (name, expected)) in
            extra.iter().zip([("out", bias), ("bus[0](4)", bias / 3.)])
        {
            let Extra::Nodeset(node, value) = device else {
                panic!("expected a nodeset");
            };
            assert_eq!(node, name);
            assert_eq!(value.to_bits(), expected.to_bits());
            assert_eq!(deck.ic[name].to_bits(), expected.to_bits());
        }
        assert_eq!(parse_spice_cards(&src)?.ic, deck.ic);
        Ok(())
    }

    #[test]
    fn equivalent_settings_emit_once_and_keep_the_first_source_and_signed_zero() -> Result<()> {
        let src = cards(
            ".param zero=0
.ic V(X)={-zero} v(x)=0
.IC v(x)=0
.nodeset v(x)=-0, V(X)={zero}
.NODESET V(x)=0",
        );
        let template = Template::new(&src, 0)?;
        let (deck, extra, ..) = template.elaborate(0, &mut BTreeSet::new())?;
        assert_eq!(deck.ic["x"].to_bits(), (-0.0f64).to_bits());
        let lines = template.reference_at(0, &src, &mut BTreeSet::new(), None)?;
        let startup: Vec<_> = lines
            .iter()
            .filter(|line| matches!(split(&line.text).0, ".ic" | ".nodeset"))
            .map(|line| (line.text.as_str(), line.source.as_ref().unwrap().line))
            .collect();
        assert_eq!(startup, [(".ic v(x)=-0e0", 3), (".nodeset v(x)=-0e0", 5)]);
        let [(Extra::Nodeset(node, value), Some(origin))] = extra.as_slice() else {
            panic!("expected exactly one nodeset");
        };
        assert_eq!(node, "x");
        assert_eq!(value.to_bits(), (-0.0f64).to_bits());
        assert_eq!(origin.line, 5);
        Ok(())
    }

    #[test]
    fn repeated_parameter_values_report_first_conflict_in_node_order() {
        for cmd in [".ic", ".nodeset"] {
            let src = format!(
                ".param level=1
{cmd} v(Z)=0 v(A)={{level}}
{cmd} V(z)=1 V(a)=1000m
{cmd} V(A)={{level + 1}} v(a)=3"
            );
            let expected = format!("init.sp:5: conflicting {cmd} values for V(a): 1 and 2 (first defined at init.sp:3)");
            assert_eq!(elaborate(&src).unwrap_err().to_string(), expected);
            let input = cards(&src);
            let reference =
                Template::new(&input, 0)
                    .unwrap()
                    .reference_lines(0, &input, &mut BTreeSet::new());
            assert_eq!(reference.unwrap_err().to_string(), expected);
        }
    }

    #[test]
    fn only_ic_accepts_bare_nodes_and_omitted_equals() -> Result<()> {
        let deck = elaborate(".iC v x 250m V(y) -1")?;
        assert_eq!((deck.ic["x"], deck.ic["y"]), (0.25, -1.));
        for (args, reason) in [
            ("v x=1", "found v x"),
            ("V(y) -1", "missing '=' after V(y)"),
        ] {
            let err = elaborate(&format!(".NodeSet {args}")).unwrap_err();
            assert_eq!(
                err.to_string(),
                format!("init.sp:2: expected .nodeset V(node)=value, {reason}")
            );
        }
        Ok(())
    }

    #[test]
    fn malformed_targets_and_values_have_located_directive_errors() {
        for cmd in [".ic", ".nodeset"] {
            let expected = format!("expected {cmd} V(node)=value");
            for (args, detail) in [
                ("", ""),
                ("I(x)=1", ", found \"I\""),
                ("V()=1", ", invalid single-node target V()"),
                ("V(a,b)=1", ", invalid single-node target V(a,b)"),
                ("V(a b)=1", ", invalid single-node target V(a b)"),
                ("V((a))=1", ", invalid single-node target V((a))"),
                ("V(a)(b)=1", ", invalid single-node target V(a)(b)"),
                ("V({a})=1", ", invalid single-node target V({a})"),
                ("V(x=1", ": unclosed expression"),
                ("V(x))=1", ": unmatched expression delimiter"),
                ("V(x)=", ", missing value for V(x)"),
                ("V(x)= V(y)=2", ", missing value for V(x)"),
                ("V(x)=,1", ", missing value for V(x)"),
                ("V(x)=1 = 2", ", unexpected '=' in value for V(x)"),
                ("V(x)=1,", " after ','"),
                ("V(x)=1,,V(y)=2", " after ','"),
            ] {
                let src = format!("R1 x 0 1k\n{cmd} {args}");
                for result in [elaborate(&src), parse_spice_cards(&cards(&src))] {
                    assert_eq!(
                        result.unwrap_err().to_string(),
                        format!("init.sp:3: {expected}{detail}"),
                        "{src}"
                    );
                }
            }
            let bad = format!("{cmd} V(Out)={{missing + 1}}");
            assert_eq!(
                elaborate(&bad).unwrap_err().to_string(),
                format!("init.sp:2: invalid {cmd} value for V(out): undefined parameter missing")
            );
        }
    }

    #[test]
    fn conflicting_values_are_errors_on_one_or_multiple_cards() {
        for cmd in [".ic", ".nodeset"] {
            for sep in [", ".to_owned(), format!("\n{cmd} ")] {
                let src = format!("{cmd} V(Out)=1{sep}v(out)=2");
                let line = if sep.starts_with('\n') { 3 } else { 2 };
                let expected = format!("init.sp:{line}: conflicting {cmd} values for V(out): 1 and 2 (first defined at init.sp:2)");
                for result in [elaborate(&src), parse_spice_cards(&cards(&src))] {
                    assert_eq!(result.unwrap_err().to_string(), expected);
                }
            }
        }
    }

    #[test]
    fn mixed_conflicts_warn_once_per_node_in_name_order_and_ic_wins() -> Result<()> {
        let src = ".param seed=2\n.NODESET V(z)=0 v(a)=1 v(A)=1 v(equal)=1\n.IC v(z)=3 V ( A ) = {seed} v(equal) 1000m";
        assert_eq!(
            warnings(src)?,
            [
                "init.sp:3: conflicting .ic and .nodeset for V(a): .ic=2 overrides .nodeset=1 (.ic at init.sp:4)",
                "init.sp:3: conflicting .ic and .nodeset for V(z): .ic=3 overrides .nodeset=0 (.ic at init.sp:4)",
            ]
        );
        let deck = elaborate(src)?;
        assert_eq!(deck.ic["a"], 2.);
        assert_eq!(deck.ic["z"], 3.);
        let same = ".ic V(x)={1+1} v(X)=2\n.nodeset v(x)=2";
        assert!(warnings(same)?.is_empty());
        assert_eq!(elaborate(same)?.ic["x"], 2.);
        let bare = ".param v=1\n.ic v x 1 + v V(y)=max(2, 3)";
        assert_eq!(elaborate(bare)?.ic["x"], 2.);
        Ok(())
    }

    #[test]
    fn conflicts_use_active_instance_ports_and_late_globals() -> Result<()> {
        let src = ".subckt cell p level=1
.ic v(local)={level} v(p)=1
.nodeset v(rail)=0
.ends
X1 a cell
X2 b cell level=2
.global rail
.ic V(rail)=2
.nodeset v(B)=3
.if 0
.ic v(a)=4
.endif";
        let messages = warnings(src)?;
        assert_eq!(messages.len(), 2);
        assert!(messages[0].contains("V(b)"), "{messages:?}");
        assert!(messages[1].contains("V(rail)"), "{messages:?}");
        let deck = elaborate(src)?;
        assert_eq!((deck.ic["x1.local"], deck.ic["x2.local"]), (1., 2.));
        let bad = format!("{src}\n.ic v(a)=2");
        assert!(elaborate(&bad)
            .unwrap_err()
            .to_string()
            .contains("conflicting .ic values for V(a)"));
        Ok(())
    }
}
