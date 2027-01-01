//! Bind initial conditions on selected devices and check startup directives.
use super::*;

pub(super) fn has_uic(args: &str) -> bool {
    comma_fields(args).is_ok_and(|fields| fields.iter().any(|s| s.eq_ignore_ascii_case("uic")))
}

pub(crate) fn startup_directive(cmd: &str, args: &str) -> bool {
    cmd.eq_ignore_ascii_case(".ic")
        || cmd.eq_ignore_ascii_case(".nodeset")
        || (SpiceTemplate::spice_card_name(cmd, args).eq_ignore_ascii_case(".tran")
            && has_uic(args))
}

// The direct SPICE reader also needs the instance scope to evaluate IC.
// Leave syntax checks to the selected card, including unbalanced groups.
pub(crate) fn has_inline_ic(cmd: &str, args: &str) -> bool {
    cmd.starts_with(['c', 'C', 'l', 'L'])
        && args.match_indices('=').any(|(i, _)| {
            args[..i]
                .split_whitespace()
                .next_back()
                .is_some_and(|key| key.eq_ignore_ascii_case("ic"))
        })
}

// Split off the whole expression before binding either a scalar or a model.
// Grouped expressions stay intact, including comparisons and function calls.
pub(crate) fn passive_fields<'a>(
    cmd: &str,
    args: &'a str,
) -> Result<(Vec<&'a str>, Option<String>)> {
    let mut fields = comma_fields(args).map_err(|e| {
        if has_inline_ic(cmd, args) {
            format!("{cmd}: invalid ic assignment: {e}")
        } else {
            e.to_string()
        }
    })?;
    if !cmd.starts_with(['c', 'C', 'l', 'L']) {
        return Ok((fields, None));
    }
    let Some(range) = parameters::unique_assignment(&fields, &["ic"], || {
        format!("{cmd}: duplicate ic assignment")
    })?
    else {
        return Ok((fields, None));
    };
    let (i, end) = (range.start, range.end);
    if fields.get(i + 2) == Some(&"=") {
        return Err(format!("{cmd}: unexpected '=' in ic value").into());
    }
    if end <= i + 2 {
        return Err(format!("{cmd}: missing ic value").into());
    }
    let rhs = fields[i + 2..end].join(" ");
    fields.drain(i..end);
    Ok((fields, Some(rhs)))
}

fn initial_parameter(env: &ScopedEnv, name: &str) -> Result<f64> {
    // The expression lexer treats NaN and infinity as identifiers.
    // A declared parameter of the same name still takes precedence.
    if matches!(name, "nan" | "inf" | "infinity") && !env.contains_key(name) {
        return Err(format!("non-finite value {name}").into());
    }
    lookup(env, name)
}

pub(super) fn inline_value(rhs: &str, scope: &Scope, key: DrawKey) -> Result<f64> {
    let expr = scope.expressions.parse(rhs, key.named("ic"))?;
    eval_constant(expr, rhs, &mut |name| initial_parameter(&scope.env, name))
}

// Keep the startup choice with the selected numeric window. Only an
// explicit Spectre skipdc=no rules out --uic on an otherwise ordinary run.
#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Default,
    Dc,
    Uic,
}

#[derive(Clone, Default)]
pub(crate) struct Startup {
    option: Option<(Mode, Option<SourceLine>)>,
    pub capacitors: Env,
}

impl Startup {
    fn select(&mut self, mode: Mode, source: Option<&SourceLine>) -> Result<()> {
        if let Some((previous, first)) = &self.option {
            if (*previous == Mode::Uic) != (mode == Mode::Uic) {
                let mut reason = "conflicting transient startup options (UIC/skipdc)".to_owned();
                if let Some(first) = first {
                    write!(reason, " (first at {first})")?;
                }
                return Err(reason.into());
            }
            if mode == Mode::Default || *previous == mode {
                return Ok(());
            }
        }
        self.option = Some((mode, source.cloned()));
        Ok(())
    }

    pub fn spectre(&mut self, skipdc: Option<&str>, source: &SourceLine) -> Result<()> {
        let mode = match skipdc.map(str::to_ascii_lowercase).as_deref() {
            None => Mode::Default,
            Some("yes" | "1" | "on") => Mode::Uic,
            Some("no" | "0" | "off") => Mode::Dc,
            Some(value) => return Err(format!("skipdc requires yes or no, got {value}").into()),
        };
        self.select(mode, Some(source))
    }

    pub fn spice<'s>(&mut self, args: &'s str, source: Option<&SourceLine>) -> Result<&'s str> {
        let fields = comma_fields(args)?;
        let mut keywords = fields
            .iter()
            .enumerate()
            .filter(|(_, s)| s.eq_ignore_ascii_case("uic"));
        let Some((i, keyword)) = keywords.next() else {
            self.select(Mode::Default, source)?;
            return Ok(args);
        };
        if keywords.next().is_some() {
            return Err("duplicate .tran UIC".into());
        }
        if i < 2 || i + 1 != fields.len() {
            return Err("expected .tran TSTEP TSTOP [TSTART [TMAX]] [UIC]".into());
        }
        self.select(Mode::Uic, source)?;
        let separator = |c: char| c == ',' || c.is_whitespace();
        Ok(args
            .trim_end_matches(separator)
            .strip_suffix(keyword)
            .ok_or("expected trailing .tran UIC")?
            .trim_end_matches(separator))
    }

    pub fn check_dc_fallback(&self) -> Result<()> {
        if let Some((Mode::Uic, source)) = &self.option {
            return Err(located_at(
                source.as_ref(),
                "implicit DC initialization conflicts with .tran UIC or Spectre skipdc=yes",
            )
            .into());
        }
        Ok(())
    }

    pub fn resolve(
        &self,
        flags: &BTreeMap<String, String>,
        transient: bool,
        deferred: bool,
    ) -> Result<bool> {
        let flag = flags.contains_key("--uic");
        // A deck may describe several analyses. Only its transient window
        // selects a startup mode, while a CLI override targets this run.
        if !transient && flag {
            return Err("this analysis does not support --uic".into());
        }
        if !transient && !deferred {
            return Ok(false);
        }
        let (mode, origin) = self
            .option
            .as_ref()
            .map_or((Mode::Default, None), |(mode, line)| (*mode, line.as_ref()));
        if mode == Mode::Dc && flag {
            return Err(located_at(origin, "--uic conflicts with Spectre skipdc=no").into());
        }
        let uic = flag || mode == Mode::Uic;
        // ngspice's first UIC sample is at positive time. A fresh accepted
        // recording includes t=0 and verification must cover every row.
        if uic
            && flags.contains_key("--verify-ngspice")
            && flags
                .get("--wave-grid")
                .is_some_and(|grid| grid == "accepted")
            && !flags.contains_key("--restart")
        {
            return Err(located_at(origin, "--verify-ngspice cannot verify --wave-grid accepted at t=0 with UIC, use --wave-grid print").into());
        }
        Ok(uic)
    }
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
                || fields[i - 1].ends_with([
                    '+', '-', '*', '/', '%', '!', '^', '?', ':', '<', '>', '=', '&', '|',
                ]);
            if !operand || fields.get(i + 1).is_some_and(|pin| pin.starts_with('(')) {
                return i;
            }
        }
    }
    fields.len()
}

// Substituting a draw as scientific notation can turn adjacent operands
// into a different number, e.g. 1{...} into 11e0 or {...}2 into 1e02.
fn check_draw_groups(mut rhs: &str) -> Result<()> {
    while let Some(i) = rhs.find(['{', '\'', '"']) {
        let (before, group) = rhs.split_at(i);
        let end = group_end(group).ok_or("unclosed expression or string")?;
        rhs = group[end..].trim_start();
        if before
            .trim_end()
            .ends_with(|c: char| c.is_ascii_alphanumeric() || matches!(c, '_' | '.' | ')'))
            || rhs.starts_with(|c: char| c.is_ascii_digit() || matches!(c, '.' | '{' | '\''))
        {
            return Err("missing operator next to grouped value".into());
        }
    }
    Ok(())
}

// Keep every assignment, including repeated targets on the same card. The
// native .ic grammar also accepts bare nodes and an omitted '='.
pub(super) fn assignments(
    cmd: &str,
    args: &str,
    env: &ScopedEnv,
    key: DrawKey,
    mut visit: impl FnMut(&str, f64) -> Result<()>,
) -> Result<()> {
    targets(cmd, args, |node, rhs| {
        let draw = key.named(&format!("v({node})"));
        let eval = |s: &str, key| constant(s, Some(key), &mut |name| initial_parameter(env, name));
        // Keep the existing per-group statistical draw keys for .ic.
        let volts = if cmd == ".ic" && statistical_expression(&rhs) {
            check_draw_groups(&rhs)
                .and_then(|()| group_values_with(&rhs, draw, eval))
                .and_then(|s| eval(&s, draw))
        } else {
            eval(&rhs, draw)
        }
        .map_err(|e| format!("invalid {cmd} value for V({node}): {e}"))?;
        visit(node, volts)
    })
}

pub(super) fn targets(
    cmd: &str,
    args: &str,
    mut visit: impl FnMut(&str, String) -> Result<()>,
) -> Result<()> {
    let expected = format!("expected {cmd} V(node)=value");
    // Split V(node) into V and (node) just as the solver reader does.
    let fields = scan_fields(args, Fields::Assignments).map_err(|e| format!("{expected}: {e}"))?;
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
        visit(&node, tail[..end].join(" "))?;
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
            // UIC discards Newton hints before the circuit checks them.
            // Check the resolved target here, including grounded formals.
            if let Some(guess) = node.nodeset.first().filter(|_| is_spice_ground(name)) {
                return Err(located_at(guess.source.as_ref(), "cannot seed ground").into());
            }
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
                let _ = writeln!(std::io::stderr(), "warning: {warning}");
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
    fn inline_ic_binds_per_element_in_the_instance_scope() -> Result<()> {
        let input = cards(
            ".model plate C(cj=1)
.param bias=7
.subckt cell p params: bias=1
Cs p 0 C=1n iC = {max(BIAS, 0) + 0.25} m=2
cM p 0 plate l=1 Ic= '-Bias / 2' w=1
Ls p 0 1m m=2 IC = -bias * 1m
.ends
X1 a cell BIAS=2
X2 b cell
Czero a 0 1n ic=-0
Cplain b 0 1n
lTop a 0 L=1u iC=3m",
        );
        let template = Template::new(&input, 0)?;
        let (deck, .., startup) = template.elaborate(0, &mut BTreeSet::new())?;
        assert_eq!(startup.capacitors.len(), 5);
        assert_eq!(startup.capacitors["x1.cs"], 2.25);
        assert_eq!(startup.capacitors["x2.cs"], 1.25);
        assert_eq!(startup.capacitors["x1.cm"], -1.);
        assert_eq!(startup.capacitors["x2.cm"], -0.5);
        assert_eq!(startup.capacitors["czero"].to_bits(), (-0.0_f64).to_bits());
        for deck in [deck, parse_spice_cards(&input)?] {
            let circuit = unsafe { deck.build_circuit()? };
            // IC binds in the instance scope before parallel currents add.
            for (branch, copies, per_winding) in [
                ("x1.ls", 2., -0.002),
                ("x2.ls", 2., -0.001),
                ("ltop", 1., 0.003),
            ] {
                assert_eq!(
                    circuit.initial()[circuit.branch(branch).unwrap().0],
                    copies * per_winding
                );
            }
        }
        Ok(())
    }

    fn check_inline_error(option: &str, reason: &str) {
        for (name, value) in [("C1", "1n"), ("L1", "1m"), ("Cm", "plate l=1 w=1")] {
            let src = format!(".model plate C(cj=1)\n{name} p 0 {value} {option}");
            for result in [elaborate(&src), parse_spice_cards(&cards(&src))] {
                let err = result.unwrap_err().to_string();
                assert!(err.starts_with("init.sp:3: "), "{src}: {err}");
                assert!(err.contains(&name.to_ascii_lowercase()), "{src}: {err}");
                assert!(err.contains("ic") && err.contains(reason), "{src}: {err}");
            }
        }
    }

    #[test]
    fn inline_ic_rejects_duplicate_assignments_even_when_equal() {
        for option in ["ic=1 IC=1", "Ic={1 + 2} m=2 iC = -3", "ic=1 IC={missing}"] {
            check_inline_error(option, "duplicate");
        }
    }

    #[test]
    fn inline_ic_locates_bad_syntax_and_unbound_expressions() {
        for (option, reason) in [
            ("IC =", "missing"),
            ("ic= m=2", "missing"),
            ("ic= =2", "unexpected"),
            ("ic={}", "expected expression"),
            ("ic={1 + }", "expected expression"),
            ("ic={1 + 2", "unclosed expression"),
            ("ic=1}", "unmatched expression"),
            ("ic=1 extra", "unexpected expression"),
            ("ic={missing + 1}", "undefined parameter missing"),
            ("ic={V(p)}", "constant expression"),
        ] {
            check_inline_error(option, reason);
        }
    }

    #[test]
    fn inline_ic_locates_non_finite_literals_and_results() {
        for rhs in [
            "NaN",
            "-iNF",
            "{+Infinity}",
            "1e999",
            "{1/0}",
            "{0/0}",
            "{1e308 * 10}",
        ] {
            check_inline_error(&format!("iC={rhs}"), "non-finite");
        }
    }

    #[test]
    fn inline_ic_distinguishes_parameter_names_and_inactive_cards() -> Result<()> {
        let input = cards(
            ".param ic=2 inf=3
.if 0
Cbad p 0 1n ic=Nan IC=2
Lbad p 0 1m ic=
.endif
C1 ic 0 1n Ic = ic == 2 ? inf : 0
L1 p 0 1m ic={-IC * 1m}",
        );
        let (deck, .., startup) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
        assert_eq!(startup.capacitors["c1"], 3.);
        let circuit = unsafe { deck.build_circuit()? };
        assert_eq!(circuit.initial()[circuit.branch("l1").unwrap().0], -0.002);
        Ok(())
    }

    #[test]
    fn inline_ic_in_embedded_spice_keeps_expressions_and_card_locations() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("initial.scs");
        let run = |body: &str| -> Result<ParsedDeck> {
            std::fs::write(
                &path,
                format!(
                    "simulator lang=spectre
parameters bias=2
R1 (p 0) resistor r=1k
simulator lang=spice
{body}
.tran 1n 2n uic"
                ),
            )?;
            let input = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
            Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())
        };
        let (deck, .., startup) = run("C1 p 0 c=1n Ic = BIAS + 1\nL1 q 0 l=1m iC={-bias * 1m}")?;
        assert_eq!(startup.capacitors["c1"], 3.);
        let circuit = unsafe { deck.build_circuit()? };
        assert_eq!(circuit.initial()[circuit.branch("l1").unwrap().0], -0.002);
        for device in ["C1 p 0 1n", "L1 q 0 1m"] {
            for (option, reason) in [
                ("ic=1 IC=2", "duplicate ic"),
                ("ic=", "missing ic"),
                ("ic={1e308 * 10}", "non-finite"),
            ] {
                let err = run(&format!("{device} {option}"))
                    .err()
                    .expect("invalid ic")
                    .to_string();
                assert!(
                    err.contains("initial.scs:5:") && err.contains(reason),
                    "{err}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn uic_is_a_located_error_on_selected_transient_cards() -> Result<()> {
        for card in [".TRAN 1n 4n UiC", "tran 1n 4n 0 1n, UIC"] {
            let src = format!("R1 out 0 1k\n{card}");
            for deck in [elaborate(&src)?, parse_spice_cards(&cards(&src))?] {
                assert_eq!(deck.tran, Some((1e-9, 4e-9)));
            }
        }
        for (card, reason) in [
            (".tran 1n 4n uic uic", "duplicate .tran UIC"),
            (".tran 1n uic 4n", "expected .tran"),
        ] {
            let src = format!("R1 out 0 1k\n{card}");
            for result in [elaborate(&src), parse_spice_cards(&cards(&src))] {
                let err = result.unwrap_err().to_string();
                assert!(err.starts_with(&format!("init.sp:3: {reason}")), "{err}");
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
                    ".control\ntran 1n 2n uic\n+ UIC ; comment\n.endc",
                    "duplicate .tran UIC",
                ),
                (".ic V(x)=1\n.ic v(X)=0", "conflicting .ic values for V(x)"),
                (
                    ".nodeset V(x)=1\n.nodeset v(X)=0",
                    "conflicting .nodeset values for V(x)",
                ),
            ] {
                std::fs::write(&path, format!("{header}\nR1 x 0 1k\n{body}\n.end"))?;
                let err = Cards::load_for_analysis(&path, false, Some("tran"), false, None)
                    .and_then(|cards| Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new()))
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
