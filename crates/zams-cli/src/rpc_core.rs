//! Stateful, line-delimited JSON-RPC 2.0 for inline SPICE decks.
//!
//! Use named parameters. A minimal conversation starts with
//! `session.open` (optional `workers`, default 1), then `session.load_deck`
//! with the returned integer `session` and a `deck` string. Use a comment
//! for the title, omit it or pass `titled:true` for a free-form first line.
//! All subsequent calls take `session`.
//!
//! * `sim.run` selects `analysis` in order of preference tran, dc, op.
//!   The SHA-256 input is the sequence of accepted time or sweep coordinates
//!   (zero for op) and complete MNA rows as little-endian binary64 values.
//! * `sens.gradient` and `evaluate_with_grad_and_culprits`
//!   take e.g. `{"session":1,"objective":"v(out)","parameters":["r1","m1.w"],
//!   "checkpoints":16}`. Gradients are signed terminal voltage partials on
//!   the accepted mesh or operating point partials for `analysis:"op"`.
//!   The evaluation endpoint accepts `top_k`, independent standard deviations
//!   and a failure `limit`. Use `sigma:{"r1":10}` for absolute card units or
//!   `sigma:0.01` for 1% of each nominal magnitude. Draws bind to top-level
//!   scalar R/C/L, DC sources, bare diode Is/Vt and explicit MOS W/L/M.
//!   Set `direction:"below"` for failure at or below the limit, or
//!   `direction:"above"` for failure at or above it. The nominal objective
//!   must be strictly safe. Omitting `direction` assumes the nominal is safe.
//!   Without a limit the boundary is six linearized standard deviations in
//!   the requested direction (default toward zero). The MPP search re-solves
//!   the circuit at every probe.
//! * `snap.capture` takes an optional `time` in seconds (default zero) and
//!   either a `node` for an external shunt or `load:"R1"` to make an
//!   existing top-level resistor switchable. Pass the returned `snapshot` to
//!   `snap.fork_eval` with e.g. `stimulus:{"resistance":1000,"current":1e-4}`.
//!   Positive current injects into the node at the fork. An optional
//!   `release` time restores the initial load. For a cold reference give
//!   `sim.run` the same time, port and stimulus. Both include the
//!   shared prefix and use the right limit at the fork.
//! * `sim.run`, sensitivity calls and `snap.capture` accept absolute root
//!   `.param` values in `overrides` and optional `fixed_step` in seconds.
//!   Static changes require a fresh startup. Reloading a deck invalidates its
//!   snapshots. `session.close` releases the entire session.
//!
//! Server errors distinguish solver failures (-32000), unknown sessions
//! (-32001), missing decks (-32002), invalid decks (-32003), unknown
//! snapshots (-32004) and unsupported operations (-32005).

use crate::{cards, cosim_config::reader::Json, front, pdk_install, quote_json};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::{self, BufRead, Write};
use std::sync::Arc;
use zams_solve::{
    adjoint::{danskin_mpp, TransientObjective, TransientParameter},
    api::AmsError,
    checkpoint_sens::checkpointed_objective_sensitivity,
    linear::Backend,
    snap_fork::CanonicalSnapshot,
    AnalogSolverBridge, CheckpointSchedule, Circuit, CircuitBuilder, Config, DcDrive,
    DcMismatchDerivative, DcSweep, DenseStep, Node, NortonPortId, Simulator, SpiceLine,
    SpiceTemplate, GROUND,
};

#[derive(Debug)]
struct Fault(i32, String);
type Result<T> = std::result::Result<T, Fault>;
const INVALID_DECK: i32 = -32003;

fn bad_deck(error: impl std::fmt::Display) -> Fault {
    Fault(INVALID_DECK, error.to_string())
}

fn invalid(detail: impl Into<String>) -> Fault {
    Fault(-32602, detail.into())
}

fn unsupported(detail: impl Into<String>) -> Fault {
    Fault(-32005, detail.into())
}

impl From<AmsError> for Fault {
    fn from(error: AmsError) -> Self {
        Self(-32000, error.to_string())
    }
}

fn failure(id: &str, Fault(code, detail): Fault) -> String {
    let message = match code {
        -32700 => "Parse error",
        -32600 => "Invalid Request",
        -32601 => "Method not found",
        -32602 => "Invalid params",
        -32001 => "Unknown session",
        -32002 => "No deck loaded",
        INVALID_DECK => "Invalid deck",
        -32004 => "Unknown snapshot",
        -32005 => "Unsupported operation",
        _ => "Solver error",
    };
    format!(
        r#"{{"jsonrpc":"2.0","id":{id},"error":{{"code":{code},"message":"{message}","data":{}}}}}"#,
        quote_json(&detail)
    )
}

// Keep validated fragments of the request. In particular a numeric id must
// never round-trip through a float. The shared reader also checks duplicates,
// Unicode escapes, number grammar and the recursion bound for unknown fields.
fn raw<'a>(reader: &mut Json<'a>) -> std::result::Result<&'a str, Box<dyn std::error::Error>> {
    let start = reader.rest();
    reader.skip_value(48)?;
    Ok(start[..start.len() - reader.rest().len()].trim_end())
}

struct Fields<'a>(BTreeMap<String, &'a str>);

impl<'a> Fields<'a> {
    fn parse(src: &'a str) -> Result<Self> {
        let mut fields = BTreeMap::new();
        Json::new(src, "object")
            .object(|key, j| {
                fields.insert(key.to_owned(), raw(j)?);
                Ok(())
            })
            .map_err(|_| invalid("expected named parameters"))?;
        Ok(Self(fields))
    }

    fn only(&self, allowed: &[&str]) -> Result<()> {
        if let Some(key) = self.0.keys().find(|k| !allowed.contains(&k.as_str())) {
            return Err(invalid(format!("unknown field {key}")));
        }
        Ok(())
    }

    fn get(&self, key: &str) -> Option<&'a str> {
        self.0.get(key).copied()
    }

    fn require(&self, key: &str) -> Result<&'a str> {
        self.get(key)
            .ok_or_else(|| invalid(format!("missing {key}")))
    }

    fn string(&self, key: &str) -> Result<String> {
        Json::new(self.require(key)?, "string")
            .string()
            .map_err(|_| invalid(format!("expected string {key}")))
    }

    fn positive(&self, key: &str, default: Option<usize>) -> Result<usize> {
        match self.get(key) {
            Some(s) => s.parse().ok().filter(|&n| n > 0),
            None => default,
        }
        .ok_or_else(|| invalid(format!("expected positive integer {key}")))
    }

    fn number(&self, key: &str) -> Result<Option<f64>> {
        self.get(key).map(|s| finite(key, s)).transpose()
    }

    fn values(&self, key: &str) -> Result<BTreeMap<String, f64>> {
        let mut values = BTreeMap::new();
        for (name, value) in Self::parse(self.get(key).unwrap_or("{}"))?.0 {
            let v = finite(&name, value)?;
            if name.is_empty() || values.insert(name.to_ascii_lowercase(), v).is_some() {
                return Err(invalid(format!("empty or repeated {key} name {name}")));
            }
        }
        Ok(values)
    }
}

fn finite(key: &str, s: &str) -> Result<f64> {
    Json::new(s, "number")
        .finite()
        .map_err(|_| invalid(format!("expected finite number for {key}")))
}

struct Session {
    workers: usize,
    deck: Option<Box<Deck>>,
    invalid_deck: bool,
    snapshots: BTreeMap<usize, Snapshot>,
}

/// One server owns the handles of a single connection. Batches execute in
/// input order, including notifications with side effects.
#[derive(Default)]
pub struct RpcServer {
    sessions: BTreeMap<usize, Session>,
    default_workers: Option<usize>,
    last_session: usize,
    last_snapshot: usize,
    closed_with_invalid_deck: bool,
}

impl RpcServer {
    pub fn new() -> Self {
        Self::default()
    }

    /// Use this worker count when session.open omits its workers parameter.
    pub fn with_default_workers(workers: usize) -> Self {
        Self {
            default_workers: Some(workers),
            ..Self::default()
        }
    }

    /// A successful replacement clears a rejected load in that session.
    /// Closing a session without correcting the input preserves the failure.
    pub fn has_invalid_deck(&self) -> bool {
        self.closed_with_invalid_deck || self.sessions.values().any(|s| s.invalid_deck)
    }

    /// Process one complete line, returning no output for notifications.
    /// Validate the entire frame before changing any session state.
    pub fn handle_line(&mut self, line: &str) -> Option<String> {
        let mut j = Json::new(line, "JSON-RPC");
        let batch = j.rest().starts_with('[');
        let requests = if batch {
            j.array(raw)
        } else {
            raw(&mut j).map(|s| vec![s])
        };
        let requests = match requests {
            Ok(items) if j.rest().is_empty() => items,
            _ => return Some(failure("null", Fault(-32700, "invalid JSON".into()))),
        };
        if requests.is_empty() {
            return Some(failure("null", Fault(-32600, "empty batch".into())));
        }
        if !batch {
            return self.request(requests[0]);
        }
        let replies: Vec<_> = requests
            .into_iter()
            .filter_map(|s| self.request(s))
            .collect();
        (!replies.is_empty()).then(|| format!("[{}]", replies.join(",")))
    }

    fn request(&mut self, input: &str) -> Option<String> {
        let bad = || {
            Some(failure(
                "null",
                Fault(-32600, "invalid request envelope".into()),
            ))
        };
        let Ok(request) = Fields::parse(input) else {
            return bad();
        };
        let Ok(method) = request.string("method") else {
            return bad();
        };
        let id = request.get("id");
        if request.string("jsonrpc").as_deref().ok() != Some("2.0")
            || id.is_some_and(|s| {
                s != "null" && !s.starts_with(['"', '-']) && !s.as_bytes()[0].is_ascii_digit()
            })
        {
            return bad();
        }
        let params = request.get("params").unwrap_or("{}");
        if !params.starts_with(['{', '[']) {
            return bad();
        }
        let result = Fields::parse(params).and_then(|fields| self.dispatch(&method, &fields));
        let id = id?;
        Some(match result {
            Ok(body) => format!(r#"{{"jsonrpc":"2.0","id":{id},"result":{body}}}"#),
            Err(error) => failure(id, error),
        })
    }

    fn dispatch(&mut self, method: &str, p: &Fields<'_>) -> Result<String> {
        let fields: &[&str] = match method {
            "session.open" => {
                p.only(&["workers"])?;
                let workers = p.positive("workers", self.default_workers.or(Some(1)))?;
                if !(1..=256).contains(&workers) {
                    return Err(invalid("workers must be in 1..=256"));
                }
                self.last_session += 1;
                let id = self.last_session;
                self.sessions.insert(
                    id,
                    Session {
                        workers,
                        deck: None,
                        invalid_deck: false,
                        snapshots: BTreeMap::new(),
                    },
                );
                return Ok(format!(r#"{{"session":{id}}}"#));
            }
            "session.close" => &["session"],
            "session.load_deck" => &["session", "deck", "titled"],
            "sim.run" => &[
                "session",
                "analysis",
                "overrides",
                "fixed_step",
                "time",
                "node",
                "load",
                "stimulus",
            ],
            "snap.capture" => &["session", "overrides", "fixed_step", "time", "node", "load"],
            "snap.fork" | "snap.fork_eval" => &["session", "snapshot", "stimulus"],
            "sens.gradient" => &[
                "session",
                "analysis",
                "overrides",
                "fixed_step",
                "objective",
                "parameters",
                "checkpoints",
            ],
            "evaluate_with_grad_and_culprits" => &[
                "session",
                "analysis",
                "overrides",
                "fixed_step",
                "objective",
                "parameters",
                "checkpoints",
                "top_k",
                "sigma",
                "uncertainty",
                "limit",
                "direction",
            ],
            _ => return Err(Fault(-32601, method.into())),
        };
        p.only(fields)?;
        let id = p.positive("session", None)?;
        let session = self
            .sessions
            .get_mut(&id)
            .ok_or_else(|| Fault(-32001, id.to_string()))?;
        match method {
            "session.close" => {
                self.closed_with_invalid_deck |= session.invalid_deck;
                self.sessions.remove(&id);
                Ok(r#"{"closed":true}"#.into())
            }
            "session.load_deck" => {
                let src = p.string("deck")?;
                let deck = Deck::load(match p.get("titled") {
                    None | Some("false") => &src,
                    // Keep the newline so diagnostics count the title.
                    Some("true") => src.find('\n').map_or("", |i| &src[i..]),
                    _ => return Err(invalid("expected boolean titled")),
                })
                .inspect_err(|fault| session.invalid_deck |= fault.0 == INVALID_DECK)?;
                session.invalid_deck = false;
                session.deck = Some(Box::new(deck));
                session.snapshots.clear();
                Ok(r#"{"loaded":true}"#.into())
            }
            "snap.fork" | "snap.fork_eval" => {
                let key = p.positive("snapshot", None)?;
                let snap = session
                    .snapshots
                    .get(&key)
                    .ok_or_else(|| Fault(-32004, key.to_string()))?;
                transient(
                    snap.mark.fork()?,
                    snap.stop,
                    snap.port,
                    snap.prefix.clone(),
                    p,
                )
            }
            _ => {
                let deck = session
                    .deck
                    .as_ref()
                    .ok_or_else(|| Fault(-32002, "call session.load_deck".into()))?;
                let overrides = p.values("overrides")?;
                // A root override can select a different circuit. Use the same
                // active cards for the solve, load edits and sensitivity draws.
                let rebound = if !overrides.is_empty() && !deck.conditional.is_empty() {
                    let active = select_cards(&deck.conditional, &overrides)?;
                    Some(Deck::compile(active, &overrides)?)
                } else {
                    None
                };
                let deck = rebound.as_ref().unwrap_or(deck);
                let point = deck.point(&overrides, p, rebound.is_some())?;
                match method {
                    "snap.capture" => {
                        let snap = point.capture(p, session.workers)?;
                        self.last_snapshot += 1;
                        let key = self.last_snapshot;
                        let result = format!(
                            r#"{{"snapshot":{key},"time":{:?},"prefix_steps":{}}}"#,
                            snap.mark.time(),
                            snap.mark.prefix_steps()
                        );
                        session.snapshots.insert(key, snap);
                        Ok(result)
                    }
                    "sim.run" => point.run(p, session.workers),
                    _ => evaluate(
                        deck,
                        &point,
                        &overrides,
                        p,
                        session.workers,
                        method != "sens.gradient",
                    ),
                }
            }
        }
    }

    /// Serve through EOF, flushing each response before reading another line.
    pub fn serve(&mut self, input: impl BufRead, mut output: impl Write) -> io::Result<()> {
        for line in input.split(b'\n') {
            let bytes = line?;
            let reply = match std::str::from_utf8(&bytes) {
                Ok(s) => self.handle_line(s),
                Err(_) => Some(failure("null", Fault(-32700, "invalid UTF-8".into()))),
            };
            if let Some(s) = reply {
                writeln!(output, "{s}")?;
                output.flush()?;
            }
        }
        Ok(())
    }
}

/// Entry point for the CLI's stdio transport.
pub fn run_stdio() -> io::Result<()> {
    RpcServer::new().serve(io::stdin().lock(), io::stdout().lock())
}

type Values = BTreeMap<String, f64>;

struct Deck {
    conditional: Vec<SpiceLine>,
    cards: Vec<String>,
    template: SpiceTemplate,
    base: Point,
}

fn parse_cards(cards: &[String]) -> zams_solve::Result<SpiceTemplate> {
    SpiceTemplate::from_stream(cards.iter().map(|line| (line, None)))
        .map(SpiceTemplate::with_meyer_mos1)
}

// Restrict card edits to unambiguous top-level elements. A local definition
// in a subcircuit may have many different physical instances.
fn card_index(cards: &[String], name: &str) -> Result<usize> {
    let mut depth = 0_usize;
    let mut found = None;
    for (i, card) in cards.iter().enumerate() {
        let cmd = card.split_whitespace().next().unwrap();
        if cmd.eq_ignore_ascii_case(".subckt") {
            depth += 1;
        } else if cmd.eq_ignore_ascii_case(".ends") {
            depth = depth.saturating_sub(1);
        } else if depth == 0 && cmd.eq_ignore_ascii_case(name) && found.replace(i).is_some() {
            return Err(unsupported(format!("ambiguous element {name}")));
        }
    }
    found.ok_or_else(|| unsupported(format!("expected a top-level element {name}")))
}

fn bindings(values: &Values) -> Vec<(&str, f64)> {
    values.iter().map(|(k, &v)| (k.as_str(), v)).collect()
}

// Select a single inline circuit without resolving files or evaluating
// device expressions. Keep the symbolic cards for sensitivities and edits.
fn select_cards(lines: &[SpiceLine], overrides: &Values) -> Result<Vec<SpiceLine>> {
    let (mut defs, mut temperature) = front::root_parameters(lines).map_err(bad_deck)?;
    let temperature_overridden = overrides.contains_key("temp") || overrides.contains_key("temper");
    // Both override spellings set the ambient temperature. A declared
    // parameter named temp keeps its own binding, as in the template.
    defs.entry("temp".into()).or_insert_with(|| "temper".into());
    for (name, value) in overrides {
        let key = if name == "temp" { "temper" } else { name };
        defs.insert(key.into(), value.to_string());
    }
    let mut depth = cards::SpiceDepth::default();
    let mut conditions = zams_solve::SpiceConditions::default();
    let mut guard_depth = 0usize;
    let mut shadowed = BTreeSet::new();
    let mut selected = Vec::new();
    for line in lines {
        let (cmd, args) = cards::split(&line.text);
        let cmd = cards::lowercase(cmd);
        let at_root = depth.at_root(&cmd);
        let mut instance_dependent = false;
        let active = conditions
            .select(&cmd, || -> crate::Result<f64> {
                if at_root {
                    return front::sweep_value(args, &defs);
                }
                let predicate = crate::expr::Expr::parse(args)?;
                instance_dependent = !predicate.independent(false);
                predicate.constant_value()
            })
            .map_err(|e| {
                if instance_dependent {
                    unsupported(front::located(
                        line,
                        "RPC requires constant conditions inside subcircuits",
                    ))
                } else {
                    bad_deck(front::located(line, e))
                }
            })?;
        match cmd.as_ref() {
            ".if" => guard_depth += 1,
            ".endif" => guard_depth -= 1,
            _ => {}
        }
        if active {
            // As in sim, replay a hoisted name only after a selected
            // conditional declaration has shadowed its final default.
            if at_root && cmd == ".param" && (guard_depth > 0 || !shadowed.is_empty()) {
                let declarations =
                    front::param_defs(args).map_err(|e| bad_deck(front::located(line, e)))?;
                for (name, rhs) in declarations {
                    if (name != "temp" && overrides.contains_key(&name))
                        || (name == "temper" && overrides.contains_key("temp"))
                    {
                        continue;
                    }
                    if guard_depth > 0 {
                        shadowed.insert(name.clone());
                    } else if !shadowed.contains(&name) {
                        continue;
                    }
                    if name != "temper" || temperature.declare_temper(&rhs) {
                        defs.insert(name, rhs);
                    }
                }
            } else if at_root
                && !temperature_overridden
                && matches!(cmd.as_ref(), ".temp" | ".option" | ".options")
            {
                if let Some(temp) = front::operating_temperature(&cmd, args)
                    .map_err(|e| bad_deck(front::located(line, e)))?
                {
                    temperature.bind(&mut defs, &cmd, temp, false);
                }
            }
            selected.push(line.clone());
        }
    }
    conditions.finish().map_err(bad_deck)?;
    Ok(selected)
}

fn check_inline_element(line: &SpiceLine) -> Result<()> {
    let (name, args) = cards::split(&line.text);
    let kind = name.as_bytes()[0].to_ascii_lowercase();
    let reason = match kind {
        b'k' if !cards::positional_pair(args).2.is_empty() => "mutual inductance",
        b'b' if args.contains('=') => "behavioral sources",
        b'e' | b'g'
            if front::source_prefix(args)
                .is_ok_and(|(_, tail)| crate::devices::eg_value(tail).is_some()) =>
        {
            "behavioral sources"
        }
        b'r' if front::source_prefix(args)
            .is_ok_and(|(_, tail)| front::behavioral_resistance(tail)) =>
        {
            "behavioral resistors"
        }
        _ => return Ok(()),
    };
    Err(unsupported(front::located(
        line,
        format!("{name}: RPC does not support {reason}"),
    )))
}

impl Deck {
    fn load(src: &str) -> Result<Self> {
        const SPICE_ONLY: &str = "use a self-contained SPICE deck with built-in models";
        let file: Arc<std::path::Path> = std::path::Path::new("<rpc>").into();
        // Diagnose Spectre syntax at its source before a SPICE reader can
        // mistake the language header for a switch. Never resolve includes.
        if SpiceTemplate::spectre_inline(src, &file)
            .map_err(bad_deck)?
            .is_some()
        {
            return Err(unsupported(SPICE_ONLY));
        }
        // The template accepts title-free, continuation-folded cards. Screen
        // file directives before it has an opportunity to resolve any path.
        let mut lines = Vec::<SpiceLine>::new();
        let mut comments = zams_solve::SpiceComments::default();
        for (i, line) in src.lines().enumerate() {
            let text = comments.card(line, false);
            if text.is_empty() || text.starts_with('*') {
                continue;
            }
            if let Some(rest) = text.strip_prefix('+') {
                let last = lines
                    .last_mut()
                    .ok_or_else(|| invalid("orphan continuation"))?;
                cards::append_continuation(&mut last.text, rest);
                continue;
            }
            if cards::split(text).0.eq_ignore_ascii_case(".end") {
                break;
            }
            lines.push(SpiceLine {
                text: text.to_owned(),
                source: Some(zams_solve::SourceLine {
                    file: file.clone(),
                    line: i + 1,
                }),
            });
        }
        // Filter after folding so a continued output cannot modify a device.
        let mut functions = false;
        lines.retain(|line| {
            let cmd = cards::split(&line.text).0;
            functions |= cmd.eq_ignore_ascii_case(".func");
            !matches!(
                cards::lowercase(cmd).as_ref(),
                ".title" | ".print" | ".save" | ".probe"
            ) && !cards::study_output(line)
        });
        let mut conditional = false;
        for line in &mut lines {
            let (cmd, args) = cards::split(&line.text);
            if SpiceTemplate::is_include(cmd, args)
                || cmd.eq_ignore_ascii_case("pre_osdi")
                || cmd.eq_ignore_ascii_case(".control")
            {
                return Err(unsupported(front::located(line, SPICE_ONLY)));
            }
            conditional |= matches!(
                cards::lowercase(cmd).as_ref(),
                ".if" | ".elseif" | ".else" | ".endif"
            );
            if cmd.eq_ignore_ascii_case(".params") {
                line.text = format!(".param {args}");
            }
            if !functions || !front::possible_sine_function(&line.text) {
                cards::normalize_spice_header(&mut line.text);
            }
        }
        if functions {
            front::expand_card_functions(&mut lines, None).map_err(bad_deck)?;
            lines.retain_mut(|line| {
                if front::possible_sine_function(&line.text) {
                    front::normalize_sine_source(&mut line.text);
                }
                !line.text.is_empty()
            });
        }
        let nominal = Values::new();
        if conditional {
            let active = select_cards(&lines, &nominal)?;
            let mut deck = Self::compile(active, &nominal)?;
            deck.conditional = lines;
            return Ok(deck);
        }
        Self::compile(lines, &nominal)
    }

    fn compile(lines: Vec<SpiceLine>, overrides: &Values) -> Result<Self> {
        for line in &lines {
            check_inline_element(line)?;
        }
        let template =
            SpiceTemplate::from_stream(lines.iter().map(|l| (&l.text, l.source.clone())))
                .map_err(bad_deck)?
                .with_meyer_mos1();
        if template.grid().point_count() != 1 {
            return Err(unsupported("use one deck point per request"));
        }
        let base = Point::build(&template, overrides, None).map_err(bad_deck)?;
        if base.circuit.named_voltages().next().is_none() {
            return Err(Fault(INVALID_DECK, "empty circuit".into()));
        }
        Ok(Self {
            conditional: Vec::new(),
            cards: lines.into_iter().map(|l| l.text).collect(),
            template,
            base,
        })
    }

    fn point(&self, overrides: &Values, p: &Fields<'_>, rebound: bool) -> Result<Cow<'_, Point>> {
        let node = p.get("node").map(|_| p.string("node")).transpose()?;
        if p.get("load").is_some() {
            if node.is_some() {
                return Err(invalid("choose either node or load"));
            }
            return self
                .switchable_load(&p.string("load")?, overrides)
                .map(Cow::Owned);
        }
        if (overrides.is_empty() || rebound) && node.is_none() {
            return Ok(Cow::Borrowed(&self.base));
        }
        Point::build(
            &self.template,
            overrides,
            node.as_deref().map(PortSpec::Node),
        )
        .map(Cow::Owned)
        .map_err(|e| invalid(e.to_string()))
    }

    fn switchable_load(&self, name: &str, overrides: &Values) -> Result<Point> {
        // Move the entire resistor to a two-terminal Norton port before DC.
        // Subtracting a baseline conductance at the fork would prevent going
        // to a higher resistance and could change cancellation roundoff.
        let index = card_index(&self.cards, name)?;
        let deck = self
            .template
            .point_with_parameters(0, &bindings(overrides))?;
        let load = deck
            .elements()
            .iter()
            .find(|e| e.kind == 'r' && e.name.eq_ignore_ascii_case(name))
            .ok_or_else(|| invalid("load must name a resistor"))?;
        let ([a, b], [r]) = (load.nodes.as_slice(), load.args.as_slice()) else {
            return Err(unsupported("expected a scalar load resistor"));
        };
        let r = zams_solve::expr::scalar(r).map_err(unsupported)?;
        if !r.is_finite() || r <= 0. || !r.recip().is_finite() {
            return Err(invalid("load must have a positive finite resistance"));
        }
        let template = SpiceTemplate::from_stream(
            self.cards
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != index)
                .map(|(_, card)| (card, None)),
        )?
        .with_meyer_mos1();
        Ok(Point::build(
            &template,
            overrides,
            Some(PortSpec::Resistor(a, b, r)),
        )?)
    }
}

enum PortSpec<'a> {
    Node(&'a str),
    Resistor(&'a str, &'a str, f64),
}

#[derive(Clone, Copy)]
struct Port {
    id: NortonPortId,
    dc_g: f64,
}

#[derive(Clone, Default)]
struct Plan {
    tran: Option<(Config, f64)>,
    dc: Option<DcSweep>,
    dc_list: Option<(String, Vec<f64>)>,
    nested: bool,
    port: Option<Port>,
}

#[derive(Clone)]
struct Point {
    axes: BTreeMap<String, (f64, f64)>,
    multipliers: BTreeMap<String, f64>,
    circuit: Circuit,
    plan: Plan,
}

#[derive(Clone, Copy, PartialEq)]
enum Analysis {
    Tran,
    Dc,
    Op,
}

impl Point {
    fn build(
        template: &SpiceTemplate,
        overrides: &Values,
        port: Option<PortSpec<'_>>,
    ) -> zams_solve::Result<Self> {
        let mut circuit = CircuitBuilder::new().build()?;
        let mut plan = Plan::default();
        let mut axes = BTreeMap::new();
        let mut multipliers = BTreeMap::new();
        circuit.apply_parameters_with(
            template,
            0,
            &bindings(overrides),
            &Default::default(),
            |deck, builder| {
                // R derivatives already include the card scale in the circuit.
                for e in deck.elements().iter().filter(|e| e.kind != 'r') {
                    if let Some(axis) = deck.sensitivity_axis(e)? {
                        axes.insert(e.name.clone(), axis);
                    } else if matches!(e.kind, 'i' | 's' | 'w') && e.multiplier != 1. {
                        // Waveform and switch fields have distinct solver nominals.
                        multipliers.insert(e.name.clone(), e.multiplier);
                    }
                }
                if let Some((_, stop)) = deck.tran {
                    plan.tran = Some((deck.transient_config()?, stop));
                }
                plan.dc.clone_from(&deck.dc);
                plan.dc_list.clone_from(&deck.dc_list);
                plan.nested = deck.dc2.is_some();
                if let Some(spec) = port {
                    let (p, n, dc_g) = match spec {
                        PortSpec::Node(name) => {
                            let pin = builder.probe_node(name).ok_or_else(|| {
                                AmsError::ProtocolViolation(format!("unknown stimulus node {name}"))
                            })?;
                            (pin, GROUND, 0.)
                        }
                        PortSpec::Resistor(a, b, r) => {
                            let (a, b) = (builder.node(a), builder.node(b));
                            if a == GROUND {
                                (b, a, r.recip())
                            } else {
                                (a, b, r.recip())
                            }
                        }
                    };
                    let id = builder.norton_port_between(p, n, None, 1e-3, 0.)?;
                    plan.port = Some(Port { id, dc_g });
                }
                Ok(())
            },
        )?;
        if let Some(Port { id, dc_g }) = plan.port {
            AnalogSolverBridge::register_dc_drive(
                &mut circuit,
                id,
                DcDrive::Norton { dc_g, dc_j: 0. },
            )?;
        }
        Ok(Self {
            circuit,
            plan,
            axes,
            multipliers,
        })
    }

    fn analysis(&self, p: &Fields<'_>) -> Result<Analysis> {
        if p.get("analysis").is_some() {
            return match p.string("analysis")?.as_str() {
                "tran" | "transient" => Ok(Analysis::Tran),
                "dc" => Ok(Analysis::Dc),
                "op" => Ok(Analysis::Op),
                _ => Err(unsupported("expected tran, dc or op")),
            };
        }
        Ok(if self.plan.tran.is_some() {
            Analysis::Tran
        } else if self.plan.dc.is_some() || self.plan.dc_list.is_some() {
            Analysis::Dc
        } else {
            Analysis::Op
        })
    }

    fn config(&self, p: &Fields<'_>, workers: usize) -> Result<(Config, f64)> {
        let (mut cfg, stop) = self
            .plan
            .tran
            .clone()
            .ok_or_else(|| unsupported("missing .tran"))?;
        cfg.osdi_workers = workers;
        if let Some(h) = p.number("fixed_step")? {
            if h < cfg.min_step || h > stop {
                return Err(invalid("fixed_step outside the transient interval"));
            }
            cfg.adaptive = false;
            cfg.initial_step = h;
            cfg.max_step = h;
        }
        Ok((cfg, stop))
    }

    fn start(&self, p: &Fields<'_>, workers: usize) -> Result<Startup> {
        let (cfg, stop) = self.config(p, workers)?;
        let time = p.number("time")?.unwrap_or(0.);
        if !(0. ..=stop).contains(&time) {
            return Err(invalid("time outside the transient interval"));
        }
        let mut sim = Simulator::new(self.circuit.worker_clone()?, cfg, vec![], true)?;
        let mut prefix = Vec::new();
        let last = advance(&mut sim, time, &mut prefix)?;
        Ok(Startup {
            sim,
            stop,
            last,
            prefix,
        })
    }

    fn capture(&self, p: &Fields<'_>, workers: usize) -> Result<Snapshot> {
        let start = self.start(p, workers)?;
        let mark = CanonicalSnapshot::capture(&start.sim, start.last.as_ref())?;
        Ok(Snapshot {
            mark,
            stop: start.stop,
            port: self.plan.port,
            prefix: start.prefix,
        })
    }

    fn run(&self, p: &Fields<'_>, workers: usize) -> Result<String> {
        let analysis = self.analysis(p)?;
        if analysis == Analysis::Tran {
            let start = self.start(p, workers)?;
            return transient(start.sim, start.stop, self.plan.port, start.prefix, p);
        }
        p.only(&["session", "analysis", "overrides"])?;
        let mut c = self.circuit.worker_clone()?;
        c.set_osdi_workers(workers);
        let points = match (analysis, &self.plan.dc_list, &self.plan.dc) {
            (Analysis::Dc, ..) if self.plan.nested => return Err(unsupported("nested DC sweep")),
            (Analysis::Dc, Some((source, values)), _) => {
                c.dc_sweep_values(source, values, &Backend::Auto)?
            }
            (Analysis::Dc, _, Some(sweep)) => c.dc_sweep(sweep, &Backend::Auto)?,
            _ => {
                let label = if analysis == Analysis::Dc { "dc" } else { "op" };
                let bias = c.operating_point(None, None, &Backend::Auto)?;
                return waveform(&c, label, &[(0., bias.into())]);
            }
        };
        let samples: Vec<_> = points
            .into_iter()
            .map(|pt| (pt.value, pt.x.into()))
            .collect();
        waveform(&c, "dc", &samples)
    }
}

type Samples = Vec<(f64, Arc<[f64]>)>;

struct Startup {
    sim: Simulator,
    stop: f64,
    last: Option<DenseStep>,
    prefix: Samples,
}

struct Snapshot {
    mark: Arc<CanonicalSnapshot>,
    stop: f64,
    port: Option<Port>,
    prefix: Samples,
}

// Leave the endpoint for the next interval. At a drive change the reported
// solution must be the charge-conserving right limit, once and only once.
fn advance(sim: &mut Simulator, end: f64, samples: &mut Samples) -> Result<Option<DenseStep>> {
    let mut last = None;
    while sim.time < end {
        samples.push((sim.time, sim.x.clone()));
        if let Some(step) = last.take() {
            sim.recycle_step(step);
        }
        last = Some(sim.step(end)?.0);
    }
    if sim.time != end {
        return Err(AmsError::InvalidTime("transient missed the requested end time").into());
    }
    Ok(last)
}

fn transient(
    mut sim: Simulator,
    stop: f64,
    port: Option<Port>,
    mut samples: Samples,
    p: &Fields<'_>,
) -> Result<String> {
    if let Some(input) = p.get("stimulus") {
        let port = port.ok_or_else(|| invalid("specify node or load at startup for a stimulus"))?;
        let drive = Fields::parse(input)?;
        drive.only(&["conductance", "resistance", "current", "release"])?;
        let g = match (drive.number("conductance")?, drive.number("resistance")?) {
            (None, Some(r)) if r > 0. && r.recip().is_finite() => r.recip(),
            (Some(g), None) if g >= 0. => g,
            (None, None) if drive.get("current").is_some() => port.dc_g,
            _ => {
                return Err(invalid(
                    "expected current, nonnegative conductance or positive resistance",
                ))
            }
        };
        let current = drive.number("current")?.unwrap_or(0.);
        sim.set_norton_drive(port.id, g, current)?;
        if let Some(end) = drive.number("release")? {
            if end <= sim.time || end > stop {
                return Err(invalid(
                    "release must be after the fork and at or before stop",
                ));
            }
            advance(&mut sim, end, &mut samples)?;
            sim.set_norton_drive(port.id, port.dc_g, 0.)?;
        }
    }
    advance(&mut sim, stop, &mut samples)?;
    sim.finish_transient()?;
    samples.push((sim.time, sim.x.clone()));
    waveform(&sim.circuit, "tran", &samples)
}

fn checked(x: f64) -> Result<f64> {
    x.is_finite()
        .then_some(x)
        .ok_or_else(|| Fault(-32000, "non-finite result".into()))
}

fn waveform(c: &Circuit, analysis: &str, samples: &[(f64, Arc<[f64]>)]) -> Result<String> {
    let (_, last) = samples
        .last()
        .ok_or_else(|| Fault(-32000, "no samples".into()))?;
    let mut trajectory = Vec::new();
    for (coordinate, state) in samples {
        for &value in std::iter::once(coordinate).chain(state.iter()) {
            trajectory.extend_from_slice(&checked(value)?.to_le_bytes());
        }
    }
    let digest = pdk_install::hex(&pdk_install::sha256_bytes(&trajectory));
    drop(trajectory);
    let probes: BTreeMap<_, _> = c
        .named_voltages()
        .map(|(name, n)| (format!("v({name})"), n))
        .chain(
            c.named_branches()
                .map(|(name, n)| (format!("i({name})"), n)),
        )
        .filter(|&(_, n)| n != GROUND)
        .collect();
    let mut waves = String::new();
    let mut metrics = String::new();
    if analysis != "op" {
        let axis = if analysis == "tran" { "time" } else { "sweep" };
        write!(waves, r#""{axis}":["#).unwrap();
        for (i, (x, _)) in samples.iter().enumerate() {
            if i != 0 {
                waves.push(',');
            }
            write!(waves, "{x:?}").unwrap();
        }
        waves.push(']');
    }
    for (name, Node(row)) in probes {
        let key = quote_json(&name);
        if !waves.is_empty() {
            waves.push(',');
        }
        write!(waves, "{key}:[").unwrap();
        for (i, (_, state)) in samples.iter().enumerate() {
            if i != 0 {
                waves.push(',');
            }
            write!(waves, "{:?}", state[row]).unwrap();
        }
        waves.push(']');
        if !metrics.is_empty() {
            metrics.push(',');
        }
        write!(metrics, "{key}:{:?}", last[row]).unwrap();
    }
    Ok(format!(
        r#"{{"analysis":"{analysis}","trajectory_sha256":"{digest}","metrics":{{"samples":{},"final":{{{metrics}}}}},"waveforms":{{{waves}}}}}"#,
        samples.len()
    ))
}

struct Objective {
    node: String,
    names: Vec<String>,
    tran: Option<(Config, f64, CheckpointSchedule)>,
}

struct Evaluation {
    value: f64,
    partials: Vec<DcMismatchDerivative>,
    checkpoints: String,
}

impl Objective {
    fn parse(point: &Point, p: &Fields<'_>, workers: usize) -> Result<Self> {
        let names = Json::new(p.require("parameters")?, "parameters")
            .array(|j| j.string())
            .map_err(|_| invalid("expected an array of parameter names"))?;
        let mut seen = BTreeSet::new();
        if names.is_empty()
            || names
                .iter()
                .any(|name| name.trim().is_empty() || !seen.insert(name.to_ascii_lowercase()))
        {
            return Err(invalid("expected distinct, nonempty parameters"));
        }
        let target = p.string("objective")?;
        let node = target
            .strip_prefix(['v', 'V'])
            .and_then(|s| s.strip_prefix('('))
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or(&target)
            .trim()
            .to_owned();
        if point.circuit.probe_node(&node).is_none_or(|n| n == GROUND) {
            return Err(invalid(format!("unknown objective node {node}")));
        }
        let tran = match point.analysis(p)? {
            Analysis::Tran => {
                let (cfg, stop) = point.config(p, workers)?;
                let budget = p.positive("checkpoints", Some(32))?;
                Some((cfg, stop, CheckpointSchedule::new(budget)?))
            }
            Analysis::Dc if point.plan.dc.is_some() || point.plan.dc_list.is_some() => {
                return Err(unsupported("select op for the unswept DC gradient"));
            }
            _ => {
                if p.get("checkpoints").is_some() || p.get("fixed_step").is_some() {
                    return Err(invalid("checkpoints and fixed_step require tran"));
                }
                None
            }
        };
        Ok(Self { node, names, tran })
    }

    fn solve(&self, point: &Point, workers: usize) -> zams_solve::Result<Evaluation> {
        let pullback = |mut partials: Vec<DcMismatchDerivative>| {
            for (name, g) in self.names.iter().zip(&mut partials) {
                let key = name.to_ascii_lowercase();
                if let Some((card, scale)) =
                    crate::analysis::sens::card_axis(&point.axes, &key, g.nominal, |device| {
                        point.multipliers.get(device).copied()
                    })
                {
                    g.nominal = card;
                    g.derivative *= scale;
                }
            }
            partials
        };
        let c = point.circuit.worker_clone()?;
        let out = c
            .probe_node(&self.node)
            .ok_or_else(|| AmsError::ProtocolViolation("objective node disappeared".into()))?;
        if let Some((config, stop, schedule)) = &self.tran {
            let axes: Vec<_> = self
                .names
                .iter()
                .cloned()
                .map(TransientParameter::Primitive)
                .collect();
            let mut cfg = config.clone();
            cfg.osdi_workers = workers;
            let mut sim = Simulator::new(c, cfg, vec![], true)?;
            let r = checkpointed_objective_sensitivity(
                &mut sim,
                *stop,
                TransientObjective::Terminal(out),
                &axes,
                *schedule,
            )?;
            let checkpoints = format!(
                concat!(
                    r#"{{"budget":{},"forward_steps":{},"reverse_stages":{},"replayed_steps":{},"#,
                    r#""peak_checkpoints":{},"peak_buffered_steps":{},"checkpoint_bytes":{}}}"#
                ),
                schedule.max_checkpoints(),
                r.forward_steps,
                r.reverse_stages,
                r.replayed_steps,
                r.peak_checkpoints,
                r.peak_buffered_steps,
                r.checkpoint_bytes
            );
            return Ok(Evaluation {
                value: r.value(),
                partials: pullback(r.gradients),
                checkpoints,
            });
        }
        c.set_osdi_workers(workers);
        let table = c.dc_sensitivity((out, GROUND), &Backend::Auto)?;
        let result = &table.points[0];
        let mut partials = Vec::new();
        for name in &self.names {
            let i = table
                .parameters
                .iter()
                .position(|(key, _)| key.eq_ignore_ascii_case(name))
                .ok_or_else(|| {
                    AmsError::ProtocolViolation(format!("unknown DC parameter {name}"))
                })?;
            partials.push(DcMismatchDerivative {
                nominal: table.parameters[i].1,
                derivative: result.derivatives[i].re,
            });
        }
        Ok(Evaluation {
            value: result.output.re,
            partials: pullback(partials),
            checkpoints: "null".into(),
        })
    }
}

fn number_map(names: &[String], values: impl IntoIterator<Item = f64>) -> Result<String> {
    let mut fields = String::new();
    for (name, value) in names.iter().zip(values) {
        if !fields.is_empty() {
            fields.push(',');
        }
        write!(fields, "{}:{:?}", quote_json(name), checked(value)?).unwrap();
    }
    Ok(format!("{{{fields}}}"))
}

fn culprits(names: &[String], scores: &[danskin_mpp::Culprit], count: usize) -> Result<String> {
    let mut list = Vec::new();
    for score in scores.iter().take(count) {
        let name = &names[score.parameter_index];
        let device = name
            .rsplit_once('.')
            // In X1.R1 the final component is the resistor itself.
            .filter(|(path, _)| !path.rsplit('.').next().unwrap().starts_with(['x', 'X']))
            .map_or(name.as_str(), |(device, _)| device);
        list.push(format!(
            r#"{{"parameter":{},"device":{},"score":{:?}}}"#,
            quote_json(name),
            quote_json(device),
            checked(score.score)?
        ));
    }
    Ok(format!("[{}]", list.join(",")))
}

fn evaluate(
    deck: &Deck,
    point: &Point,
    overrides: &Values,
    p: &Fields<'_>,
    workers: usize,
    rank: bool,
) -> Result<String> {
    let objective = Objective::parse(point, p, workers)?;
    let names = &objective.names;
    let count = p.positive("top_k", Some(names.len()))?;
    let limit = p.number("limit")?;
    // The limit state is positive on the safe side of the boundary.
    let failure_sign = if p.get("direction").is_some() {
        Some(match p.string("direction")?.as_str() {
            "below" => 1.,
            "above" => -1.,
            _ => return Err(invalid("direction must be below or above")),
        })
    } else {
        None
    };
    let uncertainty = match (p.get("sigma"), p.get("uncertainty")) {
        (Some(_), Some(_)) => return Err(invalid("supply sigma only once")),
        (Some(s), None) if !s.starts_with('{') => {
            let fraction = finite("sigma", s)?;
            if fraction <= 0. {
                return Err(invalid("sigma must be positive"));
            }
            Some(Sigma::Relative(fraction))
        }
        (Some(_), None) => Some(Sigma::Absolute(p.values("sigma")?)),
        (None, Some(_)) => Some(Sigma::Absolute(p.values("uncertainty")?)),
        _ if limit.is_some() => return Err(invalid("limit requires sigma")),
        _ if failure_sign.is_some() => return Err(invalid("direction requires sigma")),
        _ => None,
    };
    let r = objective.solve(point, workers)?;
    let nominal: Vec<_> = r.partials.iter().map(|axis| axis.nominal).collect();
    let mut result = format!(
        r#"{{"objective":{:?},"gradients":{},"nominal":{},"checkpoints":{}"#,
        checked(r.value)?,
        number_map(names, r.partials.iter().map(|axis| axis.derivative))?,
        number_map(names, nominal.iter().copied())?,
        r.checkpoints
    );
    if rank {
        let mut scores = Vec::new();
        for (parameter_index, axis) in r.partials.iter().enumerate() {
            scores.push(danskin_mpp::Culprit {
                parameter_index,
                score: checked(axis.nominal * axis.derivative)?.abs(),
            });
        }
        scores.sort_by(|a, b| {
            b.score
                .total_cmp(&a.score)
                .then_with(|| names[a.parameter_index].cmp(&names[b.parameter_index]))
        });
        write!(
            result,
            r#","culprits":{}"#,
            culprits(names, &scores, count)?
        )
        .unwrap();
        if let Some(sigma) = uncertainty {
            let search = Search::new(deck, &objective, &r, sigma, limit, failure_sign)?;
            let report = search.run(&nominal, overrides, workers)?;
            let gradients = match report.grad_beta_wrt_p {
                Some(g) => number_map(names, g)?,
                None => "null".into(),
            };
            write!(
                result,
                concat!(
                    r#","mpp":{{"limit":{:?},"beta":{:?},"pf_form":{:?},"recommend_mfis":{},"#,
                    r#""u_star":{},"grad_beta_wrt_p":{},"culprits":{}}}"#
                ),
                search.limit,
                checked(report.beta)?,
                checked(report.pf_form)?,
                report.recommend_mfis,
                number_map(&search.draw_names, report.u_star)?,
                gradients,
                culprits(names, &report.culprits, count)?
            )
            .unwrap();
        }
    }
    result.push('}');
    Ok(result)
}

enum Sigma {
    Absolute(Values),
    Relative(f64),
}

// Each independent normal draw perturbs one physical card coordinate.
// Bind it once in the solver template, keeping all other uses of shared
// .param expressions fixed. Never edit a shared model or guess a binding.
struct Draw {
    axis: usize,
    sigma: f64,
    sigma_slope: f64,
    binding: String,
}

struct Search<'a> {
    objective: &'a Objective,
    template: SpiceTemplate,
    draws: Vec<Draw>,
    draw_names: Vec<String>,
    nominal_value: f64,
    limit: f64,
    sign: f64,
}

impl<'a> Search<'a> {
    fn new(
        deck: &Deck,
        objective: &'a Objective,
        r: &Evaluation,
        sigma: Sigma,
        limit: Option<f64>,
        failure_sign: Option<f64>,
    ) -> Result<Self> {
        let mut cards = deck.cards.clone();
        let mut draws = Vec::new();
        let mut draw_names = Vec::new();
        let mut spread = 0_f64;
        for (axis, name) in objective.names.iter().enumerate() {
            let name = name.to_ascii_lowercase();
            let partial = r.partials[axis];
            let (sigma, sigma_slope) = match &sigma {
                Sigma::Absolute(map) => {
                    let Some(&v) = map.get(&name) else { continue };
                    (v, 0.)
                }
                Sigma::Relative(fraction) => {
                    if partial.nominal == 0. {
                        continue;
                    }
                    (
                        fraction * partial.nominal.abs(),
                        fraction.copysign(partial.nominal),
                    )
                }
            };
            if !sigma.is_finite() || sigma <= 0. {
                return Err(invalid("sigma must be finite and positive"));
            }
            let binding = format!("rpc_draw_{axis}_");
            bind_draw(&mut cards, &name, &binding)?;
            spread = spread.hypot(sigma * partial.derivative);
            draws.push(Draw {
                axis,
                sigma,
                sigma_slope,
                binding,
            });
            draw_names.push(objective.names[axis].clone());
        }
        if matches!(&sigma, Sigma::Absolute(map) if map.len() != draws.len()) {
            return Err(invalid("sigma includes an unrequested parameter"));
        }
        let sign = failure_sign.unwrap_or_else(|| (r.value - limit.unwrap_or(0.)).signum());
        let limit = limit.unwrap_or(r.value - sign * (6. * spread));
        if draws.is_empty() || !limit.is_finite() {
            return Err(invalid(
                "expected nonempty sigma and a finite failure limit",
            ));
        }
        if sign * (r.value - limit) <= 0. {
            return Err(invalid("MPP requires a strictly safe nominal objective"));
        }
        let template = parse_cards(&cards)?;
        Ok(Self {
            objective,
            template,
            draws,
            draw_names,
            nominal_value: r.value,
            limit,
            sign,
        })
    }

    fn run(
        &self,
        nominal: &[f64],
        overrides: &Values,
        workers: usize,
    ) -> Result<danskin_mpp::MppReport> {
        let cfg = danskin_mpp::MppConfig {
            workers,
            ..Default::default()
        };
        Ok(danskin_mpp::evaluate_with_grad_and_culprits(
            nominal,
            self.draws.len(),
            &cfg,
            |u, design| {
                let mut values = overrides.clone();
                for (draw, &z) in self.draws.iter().zip(u) {
                    values.insert(draw.binding.clone(), design[draw.axis] + draw.sigma * z);
                }
                // Independent starts own the worker budget. Each trial has its
                // own reassembled circuit, initial bias and exact adjoint.
                let point = Point::build(&self.template, &values, None)?;
                let r = self.objective.solve(&point, 1)?;
                if u.iter().all(|&z| z == 0.) && r.value.to_bits() != self.nominal_value.to_bits() {
                    return Err(AmsError::ProtocolViolation(
                        "sigma binding changed the nominal objective".into(),
                    ));
                }
                let mut grad_p: Vec<_> = r
                    .partials
                    .iter()
                    .map(|a| self.sign * a.derivative)
                    .collect();
                let mut grad_u = Vec::new();
                for (draw, &z) in self.draws.iter().zip(u) {
                    let axis = &r.partials[draw.axis];
                    if axis.nominal != values[&draw.binding] {
                        return Err(AmsError::ProtocolViolation(
                            "scaled or non-independent sigma axis".into(),
                        ));
                    }
                    grad_u.push(grad_p[draw.axis] * draw.sigma);
                    // At fixed draw z the realized coordinate is p + sigma(p) z.
                    grad_p[draw.axis] *= 1. + draw.sigma_slope * z;
                }
                Ok(danskin_mpp::LimitState {
                    g: self.sign * (r.value - self.limit),
                    grad_u,
                    grad_p,
                })
            },
        )?)
    }
}

// A whitespace field may also be a waveform, a model name or several
// comma-separated assignments. Only replace a single complete value.
fn is_draw_value(tok: &str) -> bool {
    match tok.as_bytes() {
        [b'\'', inner @ .., b'\''] => !inner.is_empty() && !inner.contains(&b'\''),
        [b'{', inner @ .., b'}'] => {
            let mut depth = 0_usize;
            for byte in inner {
                match byte {
                    b'{' => depth += 1,
                    b'}' if depth == 0 => return false,
                    b'}' => depth -= 1,
                    _ => {}
                }
            }
            !inner.is_empty() && depth == 0
        }
        _ => zams_solve::expr::scalar(tok).is_ok(),
    }
}

fn bind_draw(cards: &mut Vec<String>, name: &str, binding: &str) -> Result<()> {
    let (device, axis) = name.rsplit_once('.').unwrap_or((name, ""));
    let unsupported_axis = || unsupported(format!("cannot independently vary {name} on this deck"));
    if cards
        .iter()
        .any(|card| card.to_ascii_lowercase().contains(binding))
    {
        return Err(unsupported_axis());
    }
    let index = card_index(cards, device)?;
    let mut fields: Vec<_> = cards[index].split_whitespace().map(str::to_owned).collect();
    let value = format!("{{{binding}}}");
    match (device.as_bytes()[0], axis, fields.len()) {
        (b'r' | b'l' | b'c', "", 4) | (b'v' | b'i', "" | "dc", 4) if is_draw_value(&fields[3]) => {
            fields[3] = value;
        }
        (b'v' | b'i', "" | "dc", 5)
            if fields[3].eq_ignore_ascii_case("dc") && is_draw_value(&fields[4]) =>
        {
            fields[4] = value;
        }
        (b'd', "is" | "vt", 5) if is_draw_value(&fields[3]) && is_draw_value(&fields[4]) => {
            fields[if axis == "is" { 3 } else { 4 }] = value;
        }
        (b'm', "w" | "l" | "m", _) => {
            let field = fields
                .iter_mut()
                .skip(6)
                .find(|s| {
                    s.split_once('=')
                        .is_some_and(|(k, tok)| k.eq_ignore_ascii_case(axis) && is_draw_value(tok))
                })
                .ok_or_else(unsupported_axis)?;
            *field = format!("{axis}={value}");
        }
        _ => return Err(unsupported_axis()),
    }
    cards[index] = fields.join(" ");
    cards.push(format!(".param {binding}=0"));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::BufReader;

    const NOMINAL: [f64; 4] = [2000., 5e-13, 8e-6, 1e-14];
    const AXES: [&str; 4] = ["R1", "C1", "M1.w", "D1.is"];
    const GRAD: &str =
        r#""objective":"v(out)","parameters":["R1","C1","M1.w","D1.is"],"checkpoints":8"#;
    const EVAL: &str = "evaluate_with_grad_and_culprits";

    fn nonlinear([r, c, w, is]: [f64; 4]) -> String {
        format!(
            "* loaded common source
Vdd dd 0 1.2
Vg g 0 PWL(0 0.52 0.6n 0.61 2n 1.1)
M1 out g 0 0 n W={w:e} L=1e-6
.model n NMOS(level=1 kp=110u vto=0.4 lambda=0.04 cox=3m)
R1 dd out {r:e}
D1 out 0 {is:e} 0.026
C1 out 0 {c:e}
.option method=trbdf2 reltol=1e-8 abstol=1e-16 vntol=1e-12
.tran 40p 2n
.end"
        )
    }

    fn request(id: usize, method: &str, params: &str) -> String {
        format!(r#"{{"jsonrpc":"2.0","id":{id},"method":"{method}","params":{{{params}}}}}"#)
    }

    fn field<'a>(s: &'a str, key: &str) -> &'a str {
        Fields::parse(s)
            .unwrap()
            .get(key)
            .unwrap_or_else(|| panic!("missing {key} in {s}"))
    }

    fn number(s: &str, key: &str) -> f64 {
        finite(key, field(s, key)).unwrap()
    }

    fn items(s: &str) -> Vec<&str> {
        Json::new(s, "items").array(raw).unwrap()
    }

    fn result(response: &str) -> &str {
        let mut reader = Json::new(response, "response");
        reader.skip_value(48).unwrap();
        assert_eq!(reader.rest(), "");
        assert_eq!(field(response, "jsonrpc"), r#""2.0""#);
        field(response, "result")
    }

    fn call(server: &mut RpcServer, method: &str, params: &str) -> String {
        let response = server.handle_line(&request(1, method, params)).unwrap();
        result(&response).into()
    }

    fn load(deck: &str) -> String {
        format!(r#""session":1,"deck":{}"#, quote_json(deck))
    }

    fn loaded(deck: &str, workers: usize) -> RpcServer {
        let mut server = RpcServer::new();
        call(
            &mut server,
            "session.open",
            &format!(r#""workers":{workers}"#),
        );
        call(&mut server, "session.load_deck", &load(deck));
        server
    }

    #[test]
    fn issue_1419_dollar_comments_preserve_mos_multiplier() {
        let voltage = |multiplier| {
            let deck = format!(
                "V1 d 0 1
Vg g 0 1
R1 d out 1k
M1 out g 0 0 nch w=1u l=1u {multiplier} $ m=1
.model nch nmos level=1 vto=0.5 kp=200u
.options temp=27 $ temp=125"
            );
            let mut server = loaded(&deck, 1);
            let op = call(&mut server, "sim.run", r#""session":1,"analysis":"op""#);
            number(field(field(&op, "metrics"), "final"), "v(out)")
        };
        let reference = voltage("m=4");
        assert!((reference - 0.9).abs() < 1e-9);
        for field in ["$mfactor=4", "\n+ $mfactor=4"] {
            assert_eq!(voltage(field), reference, "{field}");
        }
    }

    #[test]
    fn stdio_nonlinear_session_is_bit_exact_across_workers() {
        let conversation = |workers| {
            let grad = format!(r#""session":1,{GRAD}"#);
            let input = [
                request(1, "session.open", &format!(r#""workers":{workers}"#)),
                request(2, "session.load_deck", &load(&nonlinear(NOMINAL))),
                request(3, "sim.run", r#""session":1"#),
                request(4, "sens.gradient", &grad),
                request(5, EVAL, &grad),
                request(6, "session.close", r#""session":1"#),
            ]
            .join("\r\n");
            let mut out = Vec::new();
            RpcServer::new()
                .serve(BufReader::new(input.as_bytes()), &mut out)
                .unwrap();
            String::from_utf8(out).unwrap()
        };
        let one = conversation(1);
        assert_eq!(one, conversation(4));
        let replies: Vec<_> = one
            .lines()
            .enumerate()
            .map(|(i, s)| {
                assert_eq!(field(s, "id"), (i + 1).to_string());
                result(s)
            })
            .collect();
        assert_eq!(replies.len(), 6);
        assert_eq!(field(replies[0], "session"), "1");
        assert_eq!(field(replies[1], "loaded"), "true");
        let hash = Fields::parse(replies[2])
            .unwrap()
            .string("trajectory_sha256")
            .unwrap();
        assert!(hash.len() == 64 && hash.bytes().all(|b| b.is_ascii_hexdigit()));
        let wave = field(replies[2], "waveforms");
        let volts = items(field(wave, "v(out)"));
        assert_eq!(volts.len(), items(field(wave, "time")).len());
        assert_eq!(*volts.last().unwrap(), field(replies[3], "objective"));
        let meta = field(replies[3], "checkpoints");
        assert_eq!(number(meta, "forward_steps") as usize + 1, volts.len());
        assert!(number(meta, "peak_checkpoints") <= 8.);
        assert!(number(meta, "replayed_steps") > 0.);
        for key in ["objective", "gradients", "checkpoints"] {
            assert_eq!(field(replies[3], key), field(replies[4], key));
        }
        assert_eq!(items(field(replies[4], "culprits")).len(), AXES.len());
        assert_eq!(field(replies[5], "closed"), "true");
    }

    #[test]
    fn independent_rebiased_central_differences_and_top_culprit() {
        // Reparse both perturbations outside RPC. No adjoint or checkpoint
        // replay enters the oracle. Fix the mesh for discrete derivatives.
        let measure = |values| {
            let c = zams_solve::parse_netlist(&nonlinear(values)).unwrap();
            let out = c.node("out").unwrap();
            let cfg = Config {
                method: zams_solve::Method::TrBdf2,
                adaptive: false,
                initial_step: 2e-11,
                max_step: 2e-11,
                rtol: 1e-8,
                atol: 1e-12,
                ..Config::default()
            };
            let mut sim = Simulator::new(c, cfg, vec![], true).unwrap();
            sim.advance(2e-9).unwrap();
            sim.voltage(out)
        };
        let mut server = loaded(&nonlinear(NOMINAL), 1);
        let reply = call(
            &mut server,
            EVAL,
            &format!(r#""session":1,{GRAD},"fixed_step":2e-11"#),
        );
        let gradients = field(&reply, "gradients");
        let mut truth = Vec::new();
        for (i, name) in AXES.iter().enumerate() {
            let (mut hi, mut lo) = (NOMINAL, NOMINAL);
            hi[i] *= 1.00002;
            lo[i] *= 0.99998;
            let fd = (measure(hi) - measure(lo)) / (hi[i] - lo[i]);
            let got = number(gradients, name);
            let rel = ((got - fd) / fd).abs();
            eprintln!("{name} adjoint={got:e}, FD={fd:e}, relative error={rel:e}");
            assert!(rel <= 1e-5);
            truth.push((*name, (NOMINAL[i] * fd).abs()));
        }
        truth.sort_by(|a, b| b.1.total_cmp(&a.1));
        let ranked = items(field(&reply, "culprits"));
        assert_eq!(field(ranked[0], "parameter"), quote_json(truth[0].0));
        for (row, (name, score)) in ranked.iter().zip(truth) {
            assert_eq!(field(row, "parameter"), quote_json(name));
            assert!((number(row, "score") / score - 1.).abs() <= 1e-5);
        }
    }

    #[test]
    fn advance_rejects_a_missed_horizon_even_by_one_ulp() {
        let c = zams_solve::parse_netlist("V1 in 0 1\nR1 in 0 1k").unwrap();
        let mut sim = Simulator::new(c, Config::default(), vec![], true).unwrap();
        let mut samples = Vec::new();
        let end = 1e-9_f64;
        advance(&mut sim, end, &mut samples).unwrap();
        assert!(advance(&mut sim, end.next_down(), &mut samples).is_err());
    }

    #[test]
    fn forks_match_every_cold_sample_including_drive_and_release() {
        let mut server = loaded(&nonlinear(NOMINAL), 4);
        let startup = r#""session":1,"node":"out","time":7e-10"#;
        let snapshot = call(&mut server, "snap.capture", startup);
        assert!(number(&snapshot, "prefix_steps") > 0.);
        let mut hashes = BTreeSet::new();
        for change in [
            "",
            r#","stimulus":{"resistance":4000}"#,
            r#","stimulus":{"current":0.00003,"conductance":0.0001,"release":1.5e-9}"#,
        ] {
            let cold = call(&mut server, "sim.run", &format!("{startup}{change}"));
            let fork = call(
                &mut server,
                "snap.fork_eval",
                &format!(r#""session":1,"snapshot":1{change}"#),
            );
            assert_eq!(
                field(&fork, "trajectory_sha256"),
                field(&cold, "trajectory_sha256")
            );
            assert_eq!(fork, cold);
            assert!(hashes.insert(field(&fork, "trajectory_sha256").to_owned()));
        }
    }

    #[test]
    fn parameter_forks_switch_a_named_load_after_startup() {
        let deck = "* divider\n.param r=1k\nV1 in 0 1\nR1 in out {r}\nR2 out 0 1k\nC1 out 0 0.1p\n.tran 50p 4n";
        let mut s = loaded(deck, 4);
        let startup = r#""session":1,"load":"R1","time":1e-9"#;
        call(&mut s, "snap.capture", startup);
        for r in [500., 3000.] {
            let scenario = format!(r#""stimulus":{{"resistance":{r}}}"#);
            let cold = call(&mut s, "sim.run", &format!("{startup},{scenario}"));
            let fork = call(
                &mut s,
                "snap.fork_eval",
                &format!(r#""session":1,"snapshot":1,{scenario}"#),
            );
            assert_eq!(cold, fork);
            let wave = items(field(field(&fork, "waveforms"), "v(out)"));
            assert!((finite("initial", wave[0]).unwrap() - 0.5).abs() < 1e-12);
            assert!(
                (finite("final", wave.last().unwrap()).unwrap() - 1000. / (1000. + r)).abs() < 1e-6
            );
        }
    }

    fn error(server: &mut RpcServer, line: &str, expected: i32) {
        let reply = server.handle_line(line).unwrap();
        assert_eq!(
            field(field(&reply, "error"), "code"),
            expected.to_string(),
            "{reply}"
        );
        assert!(!reply.contains(r#""result":"#));
    }

    #[test]
    fn session_workers_override_the_server_default() {
        let mut server = RpcServer::with_default_workers(4);
        let batch = r#"[{"jsonrpc":"2.0","method":"session.open","id":9007199254740993},
            {"jsonrpc":"2.0","params":{},"method":"session\u002eopen"},
            {"jsonrpc":"2.0","method":"session.open","params":{"workers":2}}]"#;
        let reply = server.handle_line(batch).unwrap();
        assert!(reply.contains(r#""id":9007199254740993"#));
        assert_eq!(server.sessions[&1].workers, 4);
        assert_eq!(server.sessions[&2].workers, 4);
        assert_eq!(server.sessions[&3].workers, 2);
    }

    #[test]
    fn strict_protocol_notifications_and_atomic_batches() {
        let mut server = RpcServer::new();
        for bad in [
            "",
            "{",
            "null true",
            r#"{"id":1,"id":2}"#,
            r#"{"jsonrpc":"2.0","method":"session.open","id":"\ud800"}"#,
            r#"[{"jsonrpc":"2.0","method":"session.open"},]"#,
        ] {
            error(&mut server, bad, -32700);
        }
        for bad in [
            "null",
            "[]",
            "true",
            "{}",
            r#"{"jsonrpc":"2.0","method":1}"#,
            r#"{"jsonrpc":"1.0","method":"session.open","id":4}"#,
            r#"{"jsonrpc":"2.0","method":"session.open","id":false}"#,
        ] {
            error(&mut server, bad, -32600);
        }
        for bad in ["NaN", "Infinity", "-Inf"] {
            error(
                &mut server,
                &request(3, "session.open", &format!(r#""workers":{bad}"#)),
                -32700,
            );
        }
        for bad in ["0", "257", "1.5", "1e999", r#""NaN""#, r#""Inf""#, "null"] {
            error(
                &mut server,
                &request(3, "session.open", &format!(r#""workers":{bad}"#)),
                -32602,
            );
        }
        error(&mut server, &request(4, "unknown", ""), -32601);
        error(&mut server, &request(5, "sim.run", ""), -32602);
        error(
            &mut server,
            &request(6, "sim.run", r#""session":1"#),
            -32001,
        );
        assert!(server
            .handle_line(r#"{"jsonrpc":"2.0","method":"unknown"}"#)
            .is_none());
        assert!(server
            .handle_line(r#"{"jsonrpc":"2.0","method":"session.open"}"#)
            .is_none());
        assert_eq!(server.sessions[&1].workers, 1);
        error(
            &mut server,
            &request(6, "sim.run", r#""session":1"#),
            -32002,
        );
        let batch = r#"[{"jsonrpc":"2.0","method":"session.open","id":9007199254740993},
            {"jsonrpc":"2.0","method":"session.close","params":{"session":1}},
            {"jsonrpc":"2.0","method":"bogus","id":"\uD83C\uDF1F"},false,
            {"jsonrpc":"2.0","method":"session.open","id":null}]"#;
        let reply = server.handle_line(batch).unwrap();
        let replies = items(&reply);
        assert_eq!(replies.len(), 4);
        assert_eq!(field(replies[0], "id"), "9007199254740993");
        assert_eq!(field(result(replies[0]), "session"), "2");
        assert_eq!(
            Fields::parse(replies[1]).unwrap().string("id").unwrap(),
            "🌟"
        );
        assert_eq!(field(field(replies[2], "error"), "code"), "-32600");
        assert_eq!(field(replies[3], "id"), "null");
        error(
            &mut server,
            &request(7, "session.close", r#""session":1"#),
            -32001,
        );
        assert!(server
            .handle_line(r#"[{"jsonrpc":"2.0","method":"bogus"}]"#)
            .is_none());
    }

    #[test]
    fn spectre_diagnostics_do_not_enable_file_access_or_simulation() {
        let deck = "simulator lang=spectre\nV1 (in 0) vsource dc=1\nR1 (in 0) resistor r=1k";
        let err = Deck::load(deck).err().unwrap();
        assert_eq!(err.0, -32005);
        for include in [
            "include \"models.scs\"",
            "simulator lang=spice\n.inc models.sp",
        ] {
            let err = Deck::load(&format!("{deck}\n{include}")).err().unwrap();
            assert_eq!(err.0, INVALID_DECK);
            assert!(err.1.contains("includes are not allowed"), "{err:?}");
        }
    }

    #[test]
    fn failed_load_preserves_state_and_handles_are_scoped() {
        let mut server = loaded(&nonlinear(NOMINAL), 1);
        call(&mut server, "snap.capture", r#""session":1"#);
        call(&mut server, "session.open", "");
        let fork = r#""session":1,"snapshot":1"#;
        error(
            &mut server,
            &request(1, "snap.fork_eval", r#""session":2,"snapshot":1"#),
            -32004,
        );
        error(
            &mut server,
            &request(1, "session.load_deck", &load("R1 bad")),
            -32003,
        );
        error(
            &mut server,
            &request(1, "session.load_deck", &load(".INCLUDE nowhere")),
            -32005,
        );
        for bad in ["1e999", r#""NaN""#, r#""-Inf""#] {
            error(
                &mut server,
                &request(1, "sim.run", &format!(r#""session":1,"time":{bad}"#)),
                -32602,
            );
            error(
                &mut server,
                &request(
                    1,
                    EVAL,
                    &format!(r#""session":1,{GRAD},"sigma":{{"R1":{bad}}}"#),
                ),
                -32602,
            );
        }
        error(
            &mut server,
            &request(
                1,
                "sens.gradient",
                r#""session":1,"objective":"out","parameters":["missing"]"#,
            ),
            -32000,
        );
        let cold = call(&mut server, "sim.run", r#""session":1"#);
        assert_eq!(call(&mut server, "snap.fork_eval", fork), cold);
        assert!(server.has_invalid_deck());
        call(
            &mut server,
            "session.load_deck",
            &load("V1 x 0 1\nR1 x 0 1k"),
        );
        assert!(!server.has_invalid_deck());
        error(&mut server, &request(1, "snap.fork_eval", fork), -32004);
        call(&mut server, "session.close", r#""session":1"#);
        error(
            &mut server,
            &request(1, "sim.run", r#""session":1"#),
            -32001,
        );
    }

    #[test]
    fn mpp_rejects_compact_pulse_as_dc_draw() {
        let deck = "V1 in 0 PULSE(0,1.2,0,1n,1n,5n,10n)\nR1 in 0 1k\n.tran 100p 10n";
        let params = r#""session":1,"analysis":"op","objective":"in","parameters":["V1.dc"],"sigma":{"V1.dc":0.01},"limit":0.06"#;
        error(&mut loaded(deck, 1), &request(1, EVAL, params), -32005);
    }

    #[test]
    fn mpp_rejects_diode_model_as_saturation_current_draw() {
        let deck = "V1 a 0 -2\nD1 a k dmod 2\nR1 k 0 1k\n.model dmod D(IS=1e-8)";
        let params = r#""session":1,"objective":"k","parameters":["d1.is"],"sigma":{"d1.is":1e-9},"limit":-2.1e-5"#;
        error(&mut loaded(deck, 1), &request(1, EVAL, params), -32005);
    }

    #[test]
    fn mos_draw_cannot_replace_multiple_assignments() {
        for pair in ["W={w},L={l}", "W='w',L='l'"] {
            let mut cards = vec![format!("M1 d g s b n {pair}")];
            assert!(matches!(
                bind_draw(&mut cards, "m1.w", "draw"),
                Err(Fault(-32005, _))
            ));
        }
    }

    #[test]
    fn mpp_requires_bit_exact_nominal_objective() {
        let deck = Deck::load("V1 in 0 DC 1\nR1 in 0 1k").unwrap();
        let params = Fields::parse(r#"{"objective":"in","parameters":["V1.dc"]}"#).unwrap();
        let objective = Objective::parse(&deck.base, &params, 1).unwrap();
        let r = objective.solve(&deck.base, 1).unwrap();
        let search = Search::new(&deck, &objective, &r, Sigma::Relative(0.01), None, None).unwrap();
        // Simulate a rewrite that changes the source by just one ULP.
        let changed = [r.partials[0].nominal.next_up()];
        let fault = search.run(&changed, &Values::new(), 1).unwrap_err();
        assert!(fault.1.contains("nominal objective"), "{fault:?}");
    }

    #[test]
    fn mpp_honors_the_requested_failure_side() {
        let mut server = loaded(".param v=1\nV1 in 0 'v'\nR1 in 0 1k", 1);
        let base = r#""session":1,"objective":"in","parameters":["V1.dc"]"#;
        for bad in [
            r#""direction":"below""#,
            r#""sigma":0.01,"direction":"either""#,
        ] {
            error(
                &mut server,
                &request(1, EVAL, &format!("{base},{bad}")),
                -32602,
            );
        }
        for (direction, safe_limit, violated_limit, shift) in
            [("below", 0.94, 1.06, -6.), ("above", 1.06, 0.94, 6.)]
        {
            let params = format!(r#"{base},"sigma":0.01,"direction":"{direction}""#);
            for limit in [violated_limit, 1.] {
                let bad = format!(r#"{params},"limit":{limit}"#);
                error(&mut server, &request(1, EVAL, &bad), -32602);
            }
            for good in [format!(r#"{params},"limit":{safe_limit}"#), params] {
                let reply = call(&mut server, EVAL, &good);
                let mpp = field(&reply, "mpp");
                assert!((number(field(mpp, "u_star"), "V1.dc") - shift).abs() < 1e-10);
            }
        }
    }

    #[test]
    fn transient_mpp_reaches_the_actual_nonlinear_failure_limit() {
        let deck = nonlinear(NOMINAL);
        let params = format!(
            r#""session":1,{GRAD},"fixed_step":2e-11,"sigma":{{"R1":8,"M1.w":2e-8}},"top_k":2"#
        );
        let one = call(&mut loaded(&deck, 1), EVAL, &params);
        let four = call(&mut loaded(&deck, 4), EVAL, &params);
        assert_eq!(one, four);
        let mpp = field(&one, "mpp");
        let shifts = field(mpp, "u_star");
        let mut failure = NOMINAL;
        failure[0] += 8. * number(shifts, "R1");
        failure[2] += 2e-8 * number(shifts, "M1.w");
        let mut cold = loaded(&nonlinear(failure), 1);
        let run = call(&mut cold, "sim.run", r#""session":1,"fixed_step":2e-11"#);
        let terminal = number(field(field(&run, "metrics"), "final"), "v(out)");
        assert!((terminal - number(mpp, "limit")).abs() < 1e-10);
        assert!((number(mpp, "beta") - 6.).abs() < 0.5);
        assert_eq!(items(field(mpp, "culprits")).len(), 2);
        assert_eq!(items(field(&one, "culprits")).len(), 2);
    }

    #[test]
    fn dc_sweep_parameter_override_and_analytic_six_sigma_boundary() {
        let divider =
            "* divider\n.param rh=1k\nV1 dd 0 1\nR1 dd out {rh}\nR2 out 0 1k\n.dc V1 0 1 0.25";
        let mut server = loaded(divider, 1);
        let dc = call(&mut server, "sim.run", r#""session":1"#);
        let waves = field(&dc, "waveforms");
        assert_eq!(field(waves, "sweep"), "[0.0,0.25,0.5,0.75,1.0]");
        let v = items(field(waves, "v(out)"));
        assert_eq!(v.len(), 5);
        for (i, s) in v.iter().enumerate() {
            assert!((finite("v", s).unwrap() - i as f64 / 8.).abs() < 1e-12);
        }
        let op = call(
            &mut server,
            "sim.run",
            r#""session":1,"analysis":"op","overrides":{"rh":3000}"#,
        );
        assert!((number(field(field(&op, "metrics"), "final"), "v(out)") - 0.25).abs() < 1e-12);

        // A divider fails below 1000/2060 exactly when R1 >= 1.06 R2.
        // Its boundary is a plane in draw space even though V(out) is nonlinear.
        let params = format!(
            r#""session":1,"analysis":"op","objective":"out","parameters":["R1","R2"],"sigma":{{"R1":10}},"limit":{:?}"#,
            1000. / 2060.
        );
        let reply = call(&mut server, EVAL, &params);
        assert_eq!(reply, call(&mut loaded(divider, 4), EVAL, &params));
        let mpp = field(&reply, "mpp");
        assert!((number(mpp, "beta") - 6.).abs() < 1e-8);
        assert!((number(field(mpp, "u_star"), "R1") - 6.).abs() < 1e-8);
        assert!((number(field(mpp, "grad_beta_wrt_p"), "R2") - 0.106).abs() < 1e-10);
        assert_eq!(
            field(items(field(mpp, "culprits"))[0], "parameter"),
            r#""R2""#
        );
        assert_eq!(number(&reply, "objective"), 0.5);

        // With relative sigma, scaling both resistors leaves beta unchanged.
        let relative = call(&mut server, EVAL, &params.replace(r#"{"R1":10}"#, "0.01"));
        let mpp = field(&relative, "mpp");
        let grad = field(mpp, "grad_beta_wrt_p");
        assert!((number(mpp, "beta") - 60. / 10_f64.hypot(10.6)).abs() < 1e-8);
        assert!((number(grad, "R1") + number(grad, "R2")).abs() < 1e-10);
    }
}
