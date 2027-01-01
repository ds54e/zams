//! Inventory the original logical cards, retaining include locations. Acceptance
//! requires the normal frontend and circuit builder for every selected point.
mod inventory;
use crate::{
    cards::{physical_card, split, IncludeSite, SourceMode},
    deck, front, quoted,
    source_text::SourceText,
    Result,
};
pub(crate) use inventory::check_dialect;
use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet},
    io::{self, Write},
    path::Path,
    process::ExitCode,
    rc::Rc,
};
use zams_cli::json_envelope::v1_header;
use zams_solve::{SourceLine, SpiceLine};

const HELP: &str =
    "Usage: zams compat DECK [--json] [--analysis MODE] [--typed-vams FILE] [--top MODULE]
Use --analysis to select one analysis, with --fund, --period, --start, --harmonics or --method as needed.
Detect the dialect and check every sweep point without solving.
Use trusted decks only. Native model libraries may be loaded.
Exit 0 for supported decks, 1 for unsupported input, 2 for unreadable decks.";

fn uses_temper(card: &str) -> bool {
    let (cmd, args) = split(card);
    if !args
        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
        .any(|word| word == "temper")
    {
        return false;
    }
    let declared = match cmd {
        ".param" | ".params" => {
            front::param_defs(args).is_ok_and(|defs| defs.contains_key("temper"))
        }
        ".step" => front::step_name(args) == Some("temper"),
        _ => false,
    };
    declared || front::card_references(card, "temper")
}

// A dotted SPICE title cannot select a dialect, start a control block,
// request a transient or terminate the inventory at a leading .end.
fn source_lines(src: &str) -> impl Iterator<Item = (usize, &str)> {
    let first = split(src.lines().next().unwrap_or_default()).0;
    let title = first.starts_with('.') && !crate::cards::is_root_directive(first);
    src.lines().enumerate().skip(usize::from(title))
}

// Infer the dialect once, from the reader's logical cards. The reader has
// already selected library sections, folded continuations and expanded
// unconditional includes. Do not open deferred files just to guess a dialect.
pub(crate) fn dialect(path: &Path, title: &str, lines: &[SpiceLine]) -> &'static str {
    let ext = path
        .extension()
        .unwrap_or_default()
        .to_string_lossy()
        .to_ascii_lowercase();
    let title = title.to_ascii_lowercase();
    let mut lt = matches!(ext.as_str(), "net" | "asc" | "ltspice") || title.contains("ltspice");
    let mut hs = matches!(ext.as_str(), "hsp" | "hspice") || title.contains("hspice");
    let mut quoted_param = false;
    let mut global_gnd = false;
    // Use the reader's constant folding. Sweep- or instance-dependent
    // arms cannot safely select a single dialect for the entire deck.
    let mut conditions = front::MixedConditions::default();
    for line in lines {
        let (cmd, args) = split(&line.text);
        let cmd = crate::cards::lowercase(cmd);
        if !matches!(conditions.select(&cmd, args), Ok(front::MixedCard::Keep))
            || conditions.deferred()
        {
            continue;
        }
        match cmd.as_ref() {
            ".option" | ".options" => {
                for word in args.split(|c: char| c.is_whitespace() || c == ',') {
                    let key = word.split('=').next().unwrap_or_default();
                    hs |= matches!(
                        crate::cards::lowercase(key).as_ref(),
                        "post" | "accurate" | "ingold"
                    );
                    lt |= key.eq_ignore_ascii_case("plotwinsize");
                }
            }
            ".alter" | ".protect" | ".prot" | ".unprotect" => hs = true,
            ".param" => quoted_param |= args.contains('\''),
            ".global" => {
                global_gnd |= args
                    .split(|c: char| c.is_whitespace() || c == ',')
                    .any(|pin| pin.eq_ignore_ascii_case("gnd!"))
            }
            _ if cmd.starts_with(['e', 'g']) && args.contains('=') => {
                let keyword = if cmd.starts_with('e') { "vol" } else { "cur" };
                hs |= front::source_prefix(args).is_ok_and(|(_, law)| {
                    law.split_once('=')
                        .is_some_and(|(key, _)| key.trim().eq_ignore_ascii_case(keyword))
                });
            }
            _ if cmd.starts_with(['v', 'c', 'l']) && args.contains('=') => {
                let text = line.text.to_ascii_lowercase();
                lt |= crate::cards::parasitics::candidate(&text)
                    || cmd.starts_with('l')
                        && text
                            .split_whitespace()
                            .collect::<String>()
                            .contains("flux=");
            }
            _ => (),
        }
    }
    // Quoted expressions are shared syntax. Treat them as corroboration
    // only when the deck also explicitly declares the global GND! rail.
    if ext == "scs" {
        "spectre"
    } else if lt {
        "ltspice"
    } else if hs || (quoted_param && global_gnd) {
        "hspice"
    } else {
        "spice"
    }
}

pub(crate) struct Card {
    pub line: SpiceLine,
    pub spice: bool,
}

fn spectre_group(field: &str) -> Option<Vec<&str>> {
    let body = field.strip_prefix('(')?.strip_suffix(')')?;
    front::grouped_fields(body, true).ok()
}

struct Entry {
    origin: SourceLine,
    card: String,
    issue: Option<String>,
}
impl Entry {
    fn suggestion(&self) -> &'static str {
        match self.issue.as_deref() {
            Some(s) if s.contains("protect") => {
                "Request a plaintext deck without protection markers."
            }
            Some(s) if s.contains("NPORT_NON_PASSIVE") => {
                "Check port references and replace the active network with passive data."
            }
            Some(s) if s.contains("missing diode node") => {
                "Supply both diode terminals before the model name, for example D1 out 0 dm."
            }
            Some(s) if s.contains("does not support transient noise (trannoise_") => {
                if self.card.to_ascii_lowercase().contains("trannoise") {
                    "Remove transient noise settings for periodic analysis."
                } else {
                    "Use .meas or zams wave soa to check limits on a noisy waveform."
                }
            }
            Some(s) if s.contains("model") || s.contains("OSDI") => {
                "Check the model type and parameters or install the matching OSDI provider."
            }
            Some(s) if s.contains("option") => {
                "Remove the unsupported setting or use a documented solver option."
            }
            Some(_) => {
                "Correct the indicated syntax or replace the card with supported primitives."
            }
            None => "No change required.",
        }
    }

    fn emit(
        &self,
        out: &mut impl Write,
        json: bool,
        passivity: Option<&crate::touchstone::NonPassive>,
    ) -> io::Result<()> {
        let status = if self.issue.is_some() {
            "unsupported"
        } else {
            "supported"
        };
        let reason = self.issue.as_deref().unwrap_or_default();
        if json {
            let mut details = String::new();
            if let Some((before, after)) = reason.split_once(" element=") {
                if let Some((name, rest)) = after.split_once(" analysis=") {
                    let code = before.split_whitespace().last().unwrap_or_default();
                    let analysis = rest.split_whitespace().next().unwrap_or_default();
                    details = format!(
                        r#""code":{},"element":{},"analysis":{},"#,
                        quoted(code),
                        quoted(name),
                        quoted(analysis)
                    );
                }
            }
            if let Some(sample) = passivity.filter(|s| s.origin == self.origin) {
                let gain = if sample.sigma_max.is_finite() {
                    sample.sigma_max.to_string()
                } else {
                    "null".into()
                };
                details = format!(
                    r#""code":"NPORT_NON_PASSIVE","data_file":{},"frequency_hz":{},"sigma_max":{gain},"#,
                    quoted(&sample.path.to_string_lossy()),
                    sample.frequency_hz
                );
            }
            write!(
                out,
                r#"{{{details}"file":{},"line":{},"card":{},"status":"{status}","diagnostic":{},"suggestion":{}}}"#,
                quoted(&self.origin.file.to_string_lossy()),
                self.origin.line,
                quoted(&self.card),
                quoted(reason),
                quoted(self.suggestion())
            )?;
        } else {
            writeln!(out, "{} {status} {}", self.origin, self.card)?;
            if self.issue.is_some() {
                writeln!(out, "  {reason}\n  {}", self.suggestion())?;
            }
        }
        Ok(())
    }
}

fn check_models(entries: &mut [Entry], dialect: &str, known: impl Fn(&str) -> bool) {
    // Inactive declarations have no bound parameter values.
    // Check their type against the same providers as active cards.
    for entry in entries.iter_mut().filter(|e| e.issue.is_none()) {
        let (cmd, args) = split(&entry.card);
        if !cmd.eq_ignore_ascii_case(".model") && !(cmd == "model" && dialect == "spectre") {
            continue;
        }
        let ty = front::model_parts(args).0.to_ascii_lowercase();
        if cmd == "model"
            && matches!(
                ty.as_str(),
                "resistor"
                    | "capacitor"
                    | "diode"
                    | "mos1"
                    | "osdi"
                    | "psp103"
                    | "pspnqs103"
                    | "bsimcmg"
            )
        {
            continue;
        }
        if !matches!(ty.as_str(), "w" | "nmos" | "pmos" | "njf" | "pjf")
            && !known(&ty)
            && !zams_cli::pdk_install::Engine::recognizes(&ty, &[])
        {
            entry.issue = Some(format!("{}: unsupported model type {ty}", entry.origin));
        }
    }
}

fn validate_outputs(
    cmd: &str,
    args: &str,
    point: &deck::LoadedDeck,
    circuit: &zams_solve::Circuit,
) -> Result<()> {
    if cmd == "save" {
        for node in args.split_whitespace() {
            if node == "*" {
                continue;
            }
            if let Some(name) = node.strip_suffix(":p").or_else(|| node.strip_suffix(":1")) {
                point.resolve(&deck::Probe::Current(name.to_ascii_lowercase()), circuit)?;
            } else {
                point.resolve(&deck::Probe::Voltage(node.to_ascii_lowercase()), circuit)?;
            }
        }
        return Ok(());
    }
    let mut devices = Vec::new();
    let signals = crate::cards::parse_signals(cmd, args, None, |label| {
        if let Some((device, _)) = label.strip_prefix('@').and_then(|s| s.rsplit_once('[')) {
            devices.push(device.to_ascii_lowercase());
        }
    })?;
    for device in devices {
        let name = point.element_name(&device)?;
        // The OP index includes ngspice's type-prefixed device names.
        // Extra branch devices can also be present outside that index.
        if crate::analysis::op::DeviceIndex::get(point, circuit, name).is_none()
            && !point.element_names().any(|n| n == name)
        {
            return Err(format!("unknown probe device {device}").into());
        }
    }
    for mut signal in signals {
        signal.bind_names(point)?;
        signal.nodes(circuit)?;
    }
    Ok(())
}

// Reconcile the original logical cards with the final report.
// Generated devices may share one source location (e.g. LTspice ESR).
type Sites = BTreeSet<IncludeSite>;
// The batch planner owns the checks. Share only the first diagnostic per
// source card with the report, across all instances and sweep points.
type NoiseIssues = Rc<RefCell<BTreeMap<IncludeSite, String>>>;

#[derive(Default)]
struct Inventory {
    entries: Vec<Entry>,
    sites: Sites,
    ignored_outputs: Sites,
    noise: NoiseIssues,
}

// Batch validation calls this hook after binding each scheduled point.
pub(crate) struct ControlChecks {
    program: Option<ControlProgram>,
    monitors: BTreeMap<IncludeSite, String>,
    noise: NoiseIssues,
}

impl ControlChecks {
    pub(crate) fn check(
        &self,
        deck: &deck::LoadedDeck,
        circuit: &zams_solve::Circuit,
    ) -> Result<()> {
        if let Some(program) = &self.program {
            program.check(deck, circuit)?;
        }
        let Some((_, stop)) = deck.tran else {
            return Ok(());
        };
        let Some(first) = deck.options.keys().find(|k| k.starts_with("trannoise_")) else {
            return Ok(());
        };
        // Keep the bound deck intact. Removing a bad fmax during card recovery
        // would make valid settings on other cards appear to lack an fmax.
        let mut issues = self.noise.borrow_mut();
        let mut unlocated = Ok(());
        for monitor in &deck.soa {
            let Some(origin) = &monitor.origin else {
                unlocated = crate::sim::noise::reject_unsupported(deck, "limit monitor");
                continue;
            };
            let site = (origin.file.clone(), origin.line);
            if issues.contains_key(&site) {
                continue;
            }
            // Lowering turns .biaschk into .assert. Deferred includes may
            // only become visible during elaboration.
            let name = self.monitors.get(&site).cloned().unwrap_or_else(|| {
                source_card(origin)
                    .split_whitespace()
                    .next()
                    .unwrap_or("limit monitor")
                    .to_ascii_lowercase()
            });
            if let Err(e) = crate::sim::noise::reject_unsupported(deck, &name) {
                issues.insert(site, format!("{origin}: {e}"));
            }
        }

        let mut flags = BTreeMap::new();
        let mut result = deck.noise_config(circuit, &flags, stop);
        if result.is_ok() {
            return unlocated;
        }

        let mut record = |origin: Option<&SourceLine>, reason: String| {
            let Some(origin) = origin else {
                if unlocated.is_ok() {
                    unlocated = Err(reason.into());
                }
                return;
            };
            issues
                .entry((origin.file.clone(), origin.line))
                .or_insert_with(|| noise_message(deck, origin, &reason));
        };

        // Both batch and single-analysis checks borrow the point. Recover only
        // in the noise validator, leaving the circuit and its probes intact.
        let mut retry = noise_inputs(deck)?;
        let has_fmax = deck.options.contains_key("trannoise_fmax");
        let mut duration = stop;
        while let Err(e) = result {
            let reason = e.to_string();
            // Look up name-only errors in the original deck so a repeated
            // rejection still identifies the device after its removal.
            let origin = diagnostic_origin(&reason).or_else(|| {
                let (name, _) = reason.split_once(": ")?;
                deck.elements()
                    .iter()
                    .find(|e| e.name == name)?
                    .location
                    .clone()
            });
            if let Some(origin) = origin {
                record(Some(&origin), reason);
                // One source card can expand into several bound devices.
                let before = retry.extra.len();
                retry
                    .extra
                    .retain(|(_, site)| site.as_ref() != Some(&origin));
                let names: Vec<_> = retry
                    .elements()
                    .iter()
                    .filter(|e| e.location.as_ref() == Some(&origin))
                    .map(|e| e.name.as_str())
                    .collect();
                if !names.is_empty() {
                    retry.base = retry.without_elements(&names);
                } else if before == retry.extra.len() {
                    break;
                }
            } else {
                // A rejected value can itself spell another option's name.
                let cause = reason
                    .split_once(':')
                    .map_or(reason.as_str(), |(head, _)| head);
                let key = deck.options.keys().find(|k| {
                    k.strip_prefix("trannoise_")
                        .is_some_and(|name| cause.contains(name))
                });
                let failed = key.unwrap_or(first);
                record(deck.option_origins.get(failed), reason);
                // Removing invalid flicker selects the white-noise default.
                if retry.options.remove(failed).is_none() {
                    break;
                }
                // Validate other settings against the simulator's own limits
                // without attributing a missing bandwidth to a valid card.
                if !retry.options.contains_key("trannoise_fmax") {
                    flags.insert("--noise-fmax".into(), "1".into());
                    duration = stop.min(1.);
                }
            }
            result = if has_fmax {
                retry.noise_config(circuit, &flags, duration)
            } else {
                // The placeholder fmax is only for checking settings.
                retry.transient_noise_settings(&flags, duration)
            };
        }
        unlocated
    }
}

fn is_model_noise_refusal(reason: &str) -> bool {
    // Model validation reports "<source>: <device>: <refusal>".
    reason
        .rsplit_once(": ")
        .is_some_and(|(_, refusal)| refusal.contains("noise"))
}

// A built-in MOS can fail DeckPlan::validate_models before either planner
// reaches ControlChecks. Check the transient points independently in that case.
fn model_noise_issues(
    path: &Path,
    flags: &BTreeMap<String, String>,
) -> Result<BTreeMap<IncludeSite, String>> {
    let (cards, network) = deck::load_inputs(path, flags, false, Some("tran"))?;
    let plan = deck::DeckPlan::new(&cards, flags, network)?;
    let checks = ControlChecks {
        program: None,
        monitors: BTreeMap::new(),
        noise: NoiseIssues::default(),
    };
    for i in 0..plan.template.point_count() {
        let point = plan.point(i, &plan.models)?;
        if point.tran.is_some() && point.options.contains_key("trannoise_fmax") {
            checks.check(&point, &point.circuit()?)?;
        }
    }
    Ok(checks.noise.take())
}

// Copy just the bound inputs read by noise_config after a failure. The
// behavioral resistors and Spectre MOS1 instances live outside SpiceDeck.
fn noise_inputs(deck: &deck::LoadedDeck) -> Result<deck::LoadedDeck> {
    use crate::devices::{BehaviorKind, Extra, SpectreMos1};
    let mut retry = deck::DeckPlan::new(&Default::default(), &BTreeMap::new(), None)?
        .point(0, &Default::default())?;
    retry.base = deck.base.clone();
    retry.osdi_libraries.clone_from(&deck.osdi_libraries);
    retry.rf.resistor_noise.clone_from(&deck.rf.resistor_noise);
    retry.typed.clone_from(&deck.typed);
    for (device, origin) in &deck.extra {
        let copy = match device {
            Extra::Mos1(pins, mos, name, model) => Extra::Mos1(
                pins.clone(),
                Box::new(SpectreMos1 {
                    model: mos.model.clone(),
                    junctions: mos.junctions,
                }),
                name.clone(),
                model.clone(),
            ),
            Extra::Behavior {
                name,
                p,
                n,
                expr,
                td,
                kind: BehaviorKind::Resistance { noise, kelvin },
            } => Extra::Behavior {
                name: name.clone(),
                p: p.clone(),
                n: n.clone(),
                expr: expr.clone(),
                td: *td,
                kind: BehaviorKind::Resistance {
                    noise: *noise,
                    kelvin: *kelvin,
                },
            },
            Extra::FileSource { .. }
            | Extra::CurrentSwitch { .. }
            | Extra::Resistor(..)
            | Extra::Nodeset(..)
            | Extra::Linear { .. }
            | Extra::Behavior { .. }
            | Extra::Laplace { .. }
            | Extra::Mutual(..) => continue,
        };
        retry.extra.push((copy, origin.clone()));
    }
    Ok(retry)
}

fn noise_message(deck: &deck::LoadedDeck, origin: &SourceLine, reason: &str) -> String {
    let reason = reason
        .strip_prefix(&format!("{origin}: "))
        .unwrap_or(reason);
    if deck.coordinates.is_empty() {
        return format!("{origin}: {reason}");
    }
    let point = deck
        .coordinates
        .iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join(", ");
    format!("{origin}: {reason} (sweep point {point})")
}

// A scripted HSPICE sweep can bind its control vectors only after the
// planner has expanded table rows and lowered the analysis modifiers.
struct ControlProgram {
    declarations: inventory::Declarations,
    program: Vec<(SourceLine, String)>,
    scheduled: Vec<crate::cards::Analysis>,
}

impl ControlProgram {
    fn check(&self, deck: &deck::LoadedDeck, circuit: &zams_solve::Circuit) -> Result<()> {
        self.declarations
            .check_control(&self.program, &self.scheduled, deck, circuit)
    }
}

fn evaluate(
    path: &Path,
    src: &str,
    detected: &mut &'static str,
    report: &mut Inventory,
    flags: &BTreeMap<String, String>,
    frequency: Option<f64>,
) -> Result<()> {
    let Inventory {
        entries,
        sites,
        ignored_outputs,
        noise,
    } = report;
    let tran = source_lines(src).any(|(_, line)| {
        let (cmd, args) = split(physical_card(line, None));
        cmd.eq_ignore_ascii_case(".tran") || split(args).0 == "tran"
    });
    // A native template can fail during loading, after branch selection.
    // Keep the original inventory available for independent diagnostics.
    let batch = flags.is_empty();
    // Select the same sweep rows and source waveforms as the named command.
    // The support check still needs the original, more specific mode.
    let mode = flags.get("--analysis").map(String::as_str);
    let analysis = match mode {
        Some("pss" | "pac" | "pnoise" | "trannoise" | "tranmatch") => Some("tran"),
        Some("pstb" | "stbmatch") => Some("stb"),
        Some("noise-sens") => Some("sens"),
        Some(k) => Some(k),
        None => (tran || batch).then_some("tran"),
    };
    let mut cards = crate::cards::Cards {
        stream_rc: true,
        analysis: analysis.map(str::to_owned),
        source_override: (mode == Some("pstb")).then_some(SourceMode::Waveform),
        ..Default::default()
    };
    cards.invocation.command = Some("compat");
    cards.invocation.sequential = batch;
    let read = crate::cards::Cards::load_root(&mut cards, path, analysis, None);
    if !cards.preloaded.dialect().is_empty() {
        *detected = cards.preloaded.dialect();
    }
    let dialect = *detected;
    for line in &cards.lines {
        if let Some(origin) = &line.source {
            sites.insert((origin.file.clone(), origin.line));
        }
    }
    // Both passes see every original site. Keep only the report's copy
    // of each literal card while the solver builds the packed hierarchy.
    let inventory = || {
        cards.original_cards.iter().flat_map(|card| {
            cards
                .stream_line(&card.line)
                .map(move |(text, source)| (card.spice, text, source))
        })
    };
    let declarations = inventory::Declarations::new(inventory(), &cards.preloaded);
    let mut outputs = Vec::new();
    let mut parasitics = Sites::new();
    let mut monitors = BTreeMap::new();
    let mut language = None;
    let mut in_table = false;
    for (index, (spice, text, source)) in inventory().enumerate() {
        // An inactive .if arm cannot select the deck dialect. Honor its
        // local language markers for the inventory so Spectre statements
        // don't turn into SPICE elements when the reader skips that arm.
        if split(text).0 == "simulator" {
            language = match split(text).1.replace(' ', "").as_str() {
                "lang=spectre" => Some(false),
                "lang=spice" => Some(true),
                _ => None,
            };
        }
        let spice = if spice && !text.starts_with('.') {
            language.unwrap_or(spice)
        } else {
            spice
        };
        let mut card = Card {
            spice,
            line: SpiceLine {
                text: text.into(),
                source,
            },
        };
        // Check model positions on the same terminal layout as elaboration,
        // while reporting the user's original spelling.
        let normalized = spice && crate::cards::normalize_spice_header(&mut card.line.text);
        let line = &card.line;
        let Some(origin) = &line.source else { continue };
        sites.insert((origin.file.clone(), origin.line));
        if text.is_empty() {
            continue;
        }
        let (cmd, args) = split(text);
        let cmd = cmd.to_ascii_lowercase();
        if matches!(cmd.as_str(), ".assert" | ".biaschk" | ".soa") {
            monitors.insert((origin.file.clone(), origin.line), cmd.clone());
        }
        if declarations.scope_at[index] == 0
            && (matches!(cmd.as_str(), ".save" | ".probe" | ".print")
                || (!card.spice && cmd == "save"))
        {
            outputs.push(entries.len());
        }
        let ltspice = card.spice && dialect == "ltspice";
        if ltspice && cmd.starts_with(['c', 'l', 'v']) && args.contains('=') {
            parasitics.insert((origin.file.clone(), origin.line));
        }
        // The sweep reader validates column names and row values. They
        // are data, even when a value happens to spell a device master.
        let table_row = in_table;
        in_table = match (card.spice, in_table) {
            (true, false) => cmd == ".data",
            (true, true) => cmd != ".enddata",
            (false, false) => crate::cards::vocabulary::table_header(text),
            (false, true) => text.trim() != "}",
        };
        let mut issue = match cmd.as_str() {
            _ if table_row => None,
            ".probe" | ".save" | ".print" | ".ic" | ".nodeset" | ".four" | ".meas" | ".measure" => {
                declarations
                    .check_references(index, &cmd, args)
                    .err()
                    .map(|e| front::located(line, e))
            }
            ".option" | ".options" => front::check_option_names(line).err().map(|e| e.to_string()),
            ".model" if split(split(args).1).0.eq_ignore_ascii_case("opt") => None,
            ".model" => front::validate_model(line, args)
                .err()
                .map(|e| e.to_string()),
            _ if cmd.strip_prefix('.').is_some_and(|s| {
                crate::cards::vocabulary::spice(s, crate::cards::vocabulary::Scope::Card).is_some()
            }) =>
            {
                None
            }
            _ if cmd.starts_with('.')
                && cmd.as_bytes().get(1).is_some_and(u8::is_ascii_alphabetic) =>
            {
                Some(format!("{origin}: unsupported directive {cmd}"))
            }
            _ => declarations
                .check(index, &card, ltspice)
                .err()
                .map(|e| front::located(line, e)),
        };
        if ltspice && issue.is_none() {
            issue = inventory::ltspice_expressions(&cmd, args)
                .err()
                .map(|e| front::located(line, e));
        }
        if read.is_err() && !card.spice && !table_row && issue.is_none() {
            issue = declarations
                .check_statement(index, text, origin)
                .err()
                .map(|e| e.to_string());
        }
        entries.push(Entry {
            origin: origin.clone(),
            card: if normalized {
                text.into()
            } else {
                card.line.text
            },
            issue,
        });
    }
    let controls = (!cards.control.program.is_empty()).then_some(declarations);
    if let Err(e) = read {
        check_models(entries, dialect, deck::LoadedDeck::builtin_model_type);
        return Err(e);
    }
    crate::rc::stitch::substitute(&mut cards, flags)?;
    if controls.is_some() {
        crate::batch_plan::select_control(&mut cards)?;
    }
    for (origin, text) in &cards.control.program {
        if let Some(reason) = crate::cards::ControlBlock::ignored_output(split(text).0) {
            if ignored_outputs.insert((origin.file.clone(), origin.line)) {
                entries.push(Entry {
                    origin: origin.clone(),
                    card: text.clone(),
                    issue: Some(reason.into()),
                });
            }
        }
    }
    use crate::cards::{Analysis, Directive};
    let controls = controls.map(|declarations| ControlProgram {
        declarations,
        program: cards.control.program.clone(),
        scheduled: cards.spectre_batch.iter().map(|a| a.kind).collect(),
    });
    let mut checks = ControlChecks {
        program: None,
        monitors,
        noise: Rc::clone(noise),
    };
    if batch && cards.lines.iter().any(|line| has_batch_sweep(&line.text)) {
        checks.program = controls;
        return crate::batch_plan::validate(cards, path, Some(checks));
    }
    // A flat deck can be checked at the original card sites before the
    // batch planner filters outputs by analysis. Multi-analysis decks need
    // the planner to separate their independent requests first.
    let mut flat_analysis = None;
    let needs_plan = !cards.spectre_batch.is_empty()
        || cards
            .lines
            .iter()
            .any(|line| match Directive::line(&line.text) {
                Directive::Execute(Analysis::Four) => false,
                Directive::Execute(_) if language.is_some() => true,
                Directive::Execute(kind) => flat_analysis.replace(kind).is_some(),
                Directive::Run | Directive::Reject => true,
                _ => matches!(
                    crate::cards::lowercase(split(&line.text).0).as_ref(),
                    ".assert" | ".biaschk"
                ),
            });
    if batch && needs_plan {
        // The flat reader has one slot per noise, TF, sensitivity and SP
        // analysis. Check repeated commands in their own batch steps. Leave
        // repeated declarations together for the reader's duplicate checks
        // after guard and .alter selection.
        let commands: BTreeSet<_> = cards
            .control
            .program
            .iter()
            .map(|(s, _)| (&s.file, s.line))
            .collect();
        let mut scheduled = Vec::new();
        let mut declared = BTreeSet::new();
        let mut separate = commands.is_empty();
        let mut top = crate::cards::top_level();
        for line in &cards.lines {
            if !top(split(&line.text).0) {
                continue;
            }
            let Directive::Execute(kind) = Directive::line(&line.text) else {
                continue;
            };
            if matches!(
                kind,
                Analysis::Noise | Analysis::Tf | Analysis::Sens | Analysis::Sp
            ) {
                let command = line
                    .source
                    .as_ref()
                    .is_some_and(|s| commands.contains(&(&s.file, s.line)));
                if !command && !declared.insert(kind.measurement_analysis()) {
                    separate = false;
                    break;
                }
                separate |= scheduled.contains(&kind);
            }
            if !scheduled.contains(&kind) {
                scheduled.push(kind);
            }
        }
        if separate {
            checks.program = controls.map(|mut program| {
                program.scheduled.extend(scheduled);
                program
            });
            return crate::batch_plan::validate(cards, path, Some(checks));
        }
    }
    if batch {
        // The batch reader starts in transient mode to retain all directives.
        // Bind sources for the selected analysis (including implicit OP), as
        // the planner does when it executes the individual steps below.
        let kind = flat_analysis.unwrap_or(Analysis::Op);
        cards.analysis = Some(kind.measurement_analysis().into());
    }
    // Collect independent errors from flat SPICE decks. Recovery uses only
    // this in-memory inventory. Never run or publish a repaired deck.
    loop {
        let mut validate = || -> Result<()> {
            // Mixed programs keep the circuit in the individual analysis
            // templates. Use one for the inventory checks before walking
            // the complete dispatch table below.
            let circuit_cards = cards
                .spectre_batch
                .iter()
                .find_map(|a| a.point.map(|index| &cards.spectre_templates[index]))
                .unwrap_or(&cards);
            let plan = deck::DeckPlan::with_grid_ledger(
                circuit_cards,
                flags,
                None,
                None,
                circuit_cards.analysis.as_deref().unwrap_or("tran"),
            )?;
            for i in 0..plan.template.point_count() {
                let point = plan.point(i, &plan.models)?;
                if let Some(analysis) = mode {
                    plan.check_projection(&point, i, analysis)?;
                }
                if let Some(periodic @ ("pss" | "pac" | "pnoise")) = mode {
                    // Report the same settings refused by transient_config,
                    // once per active card even across multiple sweep points.
                    for (key, reason) in crate::sim::noise::unsupported_options(&point, periodic) {
                        let Some(origin) = point.option_origins.get(key) else {
                            return Err(reason.into());
                        };
                        noise
                            .borrow_mut()
                            .entry((origin.file.clone(), origin.line))
                            .or_insert_with(|| noise_message(&point, origin, &reason));
                    }
                }
                if i == 0 {
                    check_models(entries, dialect, |ty| point.known_model_type(ty));
                }
                if !parasitics.is_empty() {
                    for (site, name, value) in point.resistor_values(|site| {
                        parasitics.contains(&(site.file.clone(), site.line))
                    }) {
                        crate::cards::parasitics::check_resistance(name, value)
                            .map_err(|e| format!("{site}: {e}"))?;
                    }
                }
                plan.validate_models(i, &point)?;
                let circuit = point.circuit()?;
                if let Some(checks) = &controls {
                    checks.check(&point, &circuit)?;
                }
                let channel =
                    !point.nports.is_empty() && matches!(mode, Some("pss" | "pac" | "pnoise"));
                if channel
                    || (point.rf.fund2.is_none()
                        && (matches!(mode, Some("hb" | "hbmatch"))
                            || flags.contains_key("--harmonics")))
                {
                    if flags.get("--harmonics").is_some_and(|s| s.contains(',')) {
                        return Err("--harmonics K1,K2 requires a two-tone HB card".into());
                    }
                    let k = flags
                        .get("--harmonics")
                        .map_or(Ok(point.rf.hb.map_or(9, |x| x.1)), |s| crate::integer(s))?;
                    if let Some(f0) = frequency.or(point.rf.hb.map(|x| x.0)) {
                        if !(f0 * k as f64).is_finite() {
                            return Err("harmonic frequency grid overflow".into());
                        }
                        if channel {
                            circuit.check_channel_drive(f0, k)?;
                        }
                    }
                }
                for &index in &outputs {
                    let entry = &mut entries[index];
                    if entry.issue.is_none() {
                        let (cmd, args) = split(&entry.card);
                        if let Err(e) =
                            validate_outputs(&cmd.to_ascii_lowercase(), args, &point, &circuit)
                        {
                            entry.issue = Some(format!("{}: {cmd}: {e}", entry.origin));
                        }
                    }
                }
                crate::soa::bind(&point, &circuit, point.soa.iter(), point.tran.is_some())?;
                if !batch && matches!(mode, None | Some("tran" | "trannoise")) {
                    checks.check(&point, &circuit)?;
                }
                for name in point
                    .dc
                    .iter()
                    .chain(&point.dc2)
                    .map(|s| &s.source)
                    .chain(point.dc_list.iter().map(|s| &s.source))
                {
                    // Temperature and resistor sweeps rebuild the deck.
                    if name != "temp"
                        && !point
                            .elements()
                            .iter()
                            .any(|e| e.kind == 'r' && e.name == *name)
                        && !point.has_dc_source(name)?
                    {
                        return Err(front::located_at(
                            point.dc_origin.as_ref(),
                            format!(".dc: unknown independent source '{name}'"),
                        )
                        .into());
                    }
                }
                if point.tf.is_some() {
                    point.check_tf(&circuit).map_err(|e| {
                        let origin = cards
                            .lines
                            .iter()
                            .find(|l| split(&l.text).0.eq_ignore_ascii_case(".tf"))
                            .and_then(|l| l.source.as_ref());
                        front::located_at(origin, format!(".tf: {e}"))
                    })?;
                }
                for request in &point.four {
                    if point.tran.is_none() {
                        return Err(front::located_at(
                            request.origin.as_ref(),
                            ".four requires a .tran analysis",
                        )
                        .into());
                    }
                    request.resolve(&point, &circuit).map_err(|e| {
                        front::located_at(request.origin.as_ref(), format!(".four: {e}"))
                    })?;
                }
                for measure in &point.measures {
                    measure.start_in_deck(&point, &circuit).map_err(|e| {
                        front::located_at(
                            measure.origin.as_ref(),
                            format!(".meas {}: {e}", measure.name),
                        )
                    })?;
                }
                for (label, origin) in &point.saves.origins {
                    // Top-level cards are checked individually, including duplicate
                    // requests. Only scoped saves need the bound instance path.
                    if !plan.saves.origins.contains_key(label)
                        && (label.starts_with("v(") || label.starts_with("i("))
                    {
                        point
                            .resolve_pair(label, &circuit)
                            .map_err(|e| format!("{origin}: {e}"))?;
                    }
                }
            }
            Ok(())
        };
        let Err(error) = validate() else {
            break;
        };
        let issue = failure(path, &error.to_string());
        let Some(index) = entries.iter().position(|e| e.origin == issue.origin) else {
            return Err(error);
        };
        let cmd = split(&entries[index].card).0.to_ascii_lowercase();
        // Parasitics now expand in the selected scope, so a single input
        // card can still own the whole failing group at this site.
        let expanded = crate::cards::parasitics::candidate(&entries[index].card)
            || cards
                .lines
                .iter()
                .filter(|l| l.source.as_ref() == Some(&issue.origin))
                .nth(1)
                .is_some();
        if !cards.spectre.is_empty()
            || (!cmd.starts_with('.') && !expanded)
            || matches!(
                cmd.as_str(),
                ".if" | ".else" | ".endif" | ".subckt" | ".ends" | ".param" | ".step" | ".alter"
            )
        {
            return Err(error);
        }
        cards.full_lines.take();
        let before = cards.lines.len();
        cards
            .lines
            .retain(|line| line.source.as_ref() != Some(&issue.origin));
        if before == cards.lines.len() {
            return Err(error);
        }
        if entries[index].issue.is_none() {
            entries[index].issue = issue.issue;
        }
    }
    // Keep the per-card diagnostics above for programs and implicit OP
    // decks, then require the same schedulable plan as direct execution.
    if batch {
        crate::batch_plan::validate(cards, path, Some(checks))?;
    }
    Ok(())
}

fn has_batch_sweep(text: &str) -> bool {
    let (cmd, args) = split(text);
    cmd.eq_ignore_ascii_case(".data")
        || (args.contains('=')
            && matches!(
                crate::cards::Directive::line(text),
                crate::cards::Directive::Execute(_)
            )
            && front::comma_fields(args).is_ok_and(|fields| {
                front::parameters::assignment_keys(&fields).any(|(_, key)| {
                    key.eq_ignore_ascii_case("monte") || key.eq_ignore_ascii_case("optimize")
                })
            }))
}

fn diagnostic_origin(reason: &str) -> Option<SourceLine> {
    for (i, _) in reason.rmatch_indices(':') {
        let Some((number, _)) = reason[i + 1..].split_once(':') else {
            continue;
        };
        let Ok(line) = number.parse() else { continue };
        let file = reason[..i]
            .rsplit_once('\n')
            .map_or(&reason[..i], |(_, s)| s);
        let file = file.rsplit(": ").next().unwrap_or(file);
        let file = file.find('/').map_or(file, |n| &file[n..]);
        if Path::new(file).is_file() {
            return Some(SourceLine {
                file: Path::new(file).into(),
                line,
            });
        }
    }
    None
}

fn source_card(origin: &SourceLine) -> String {
    SourceText::load(&origin.file)
        .and_then(SourceText::text)
        .ok()
        .and_then(|s| {
            s.lines()
                .nth(origin.line.saturating_sub(1))
                .map(|l| l.trim().to_owned())
        })
        .unwrap_or_default()
}

// The frontend also reports errors that arise before a Cards object exists,
// e.g. a bad language header or an include that failed to open.
fn failure(root: &Path, reason: &str) -> Entry {
    let origin = diagnostic_origin(reason).unwrap_or_else(|| SourceLine {
        file: root.into(),
        line: 1,
    });
    Entry {
        card: source_card(&origin),
        origin,
        issue: Some(reason.into()),
    }
}

fn idioms(card: &str, spectre: bool, set: &mut BTreeSet<String>) {
    let text = card.to_ascii_lowercase();
    let (cmd, args) = split(&text);
    if cmd.starts_with('.')
        || matches!(
            cmd,
            "global" | "parameters" | "subckt" | "ic" | "nodeset" | "save" | "simulator" | "model"
        )
    {
        set.insert(cmd.into());
    }
    let fields = front::comma_fields(args).unwrap_or_default();
    for word in &fields {
        if matches!(
            *word,
            "dc" | "ac"
                | "tran"
                | "stb"
                | "noise"
                | "alter"
                | "altergroup"
                | "vsource"
                | "isource"
                | "resistor"
                | "capacitor"
                | "diode"
                | "inductor"
                | "nport"
                | "mos1"
                | "bsimcmg"
                | "bsim4"
                | "bsim3v3"
                | "post"
                | "probe"
                | "accurate"
                | "plotwinsize"
                | "ingold"
                | "uic"
                | "temp"
                | "tnom"
                | "poly(1)"
                | "poly(2)"
        ) {
            set.insert((*word).into());
        }
    }
    for (_, key) in front::parameters::assignment_keys(&fields) {
        if matches!(
            key,
            "m" | "q" | "flux" | "vol" | "cur" | "rser" | "rpar" | "cpar"
        ) {
            set.insert(format!("{key}="));
        }
    }
    if cmd == "inline" && split(args).0 == "subckt" {
        set.insert("inline subckt".into());
    }
    if cmd == ".step" && split(args).0 == "param" {
        set.insert(".step param".into());
    }
    if split(args).0 == "dc" && fields.contains(&"param") {
        set.insert("dc param=".into());
    }
    if uses_temper(&text) {
        set.insert("temper".into());
    }
    if !spectre {
        let primitive = match cmd.as_bytes().first() {
            Some(b'k') => "coupled inductors",
            Some(b'b') => "behavioral source",
            Some(b'r') => "resistor",
            Some(b'c') => "capacitor",
            Some(b'l') => "inductor",
            Some(b'v') => "voltage source",
            Some(b'i') => "current source",
            Some(b'x') => "subcircuit instance",
            Some(b'd') => "diode",
            Some(b'm') => "MOS",
            Some(b'q') => "BJT",
            Some(b'j') => "JFET",
            _ => return,
        };
        set.insert(primitive.into());
    }
}

// Device support checks only consult some operands (e.g. harmonics for an
// nport). Validate the CLI values even if no device needs them.
fn validate_options(flags: &mut BTreeMap<String, String>) -> Result<Option<f64>> {
    let mode = flags.get("--analysis").map(String::as_str);
    if flags.contains_key("--fund") && flags.contains_key("--period") {
        return Err("supply only one of --fund and --period".into());
    }
    if let Some(key) = ["--fund", "--period", "--harmonics"]
        .into_iter()
        .find(|k| flags.contains_key(*k))
    {
        if !matches!(
            mode,
            None | Some("hb" | "hbmatch" | "pss" | "pac" | "pnoise" | "pstb")
        ) {
            return Err(format!("{key} requires a periodic analysis").into());
        }
    }
    if let Some(value) = flags.get("--start") {
        if crate::number("--start", value)? < 0. && mode != Some("dc") {
            return Err("--start must be nonnegative".into());
        }
    }
    if let Some(value) = flags.get("--harmonics") {
        let valid =
            |s: &str, max| crate::integer::<usize>(s.trim()).is_ok_and(|k| (1..=max).contains(&k));
        let ok = match value.split_once(',') {
            Some((a, b)) => matches!(mode, None | Some("hb")) && valid(a, 1024) && valid(b, 1024),
            None => valid(value, 31),
        };
        if !ok {
            return Err("invalid --harmonics count".into());
        }
    }
    if let Some(value) = flags.get("--method") {
        let method = value.to_ascii_lowercase();
        let valid = match mode {
            Some("pstb") => method == "trbdf2",
            Some("pss" | "pac" | "pnoise") => matches!(method.as_str(), "be" | "trbdf2"),
            None | Some("tran" | "trannoise" | "tranmatch") => {
                matches!(method.as_str(), "be" | "trbdf2" | "trap" | "gear")
            }
            _ => false,
        };
        if !valid {
            return Err(format!("unsupported --method {value} for compat analysis").into());
        }
    }
    if let Some(value) = flags.get("--period") {
        let frequency = crate::periodic::forced_period(value)?.recip();
        if !frequency.is_finite() {
            return Err("--period implies a non-finite frequency".into());
        }
        return Ok(Some(frequency));
    }
    if let Some(value) = flags.get("--fund") {
        let fund = crate::number("--fund", value)?;
        if fund <= 0. || !fund.recip().is_finite() {
            return Err("--fund must be positive with a finite period".into());
        }
        // Shooting checks repeatability in seconds. HB uses the supplied Hz.
        if matches!(mode, Some("pss" | "pac" | "pnoise" | "pstb")) {
            flags.insert("--period".into(), format!("{:e}", fund.recip()));
        }
        return Ok(Some(fund));
    }
    Ok(None)
}

pub(super) fn run(args: &[String]) -> Result<ExitCode> {
    run_with_output(args, crate::outcome::stdout())
}

fn run_with_output(args: &[String], mut out: impl Write) -> Result<ExitCode> {
    let Some(mut flags) = crate::parse_flags_with_inputs(
        args.iter().cloned(),
        &[
            "--analysis",
            "--typed-vams",
            "--top",
            "--fund",
            "--period",
            "--start",
            "--method",
            "--harmonics",
            "--json",
        ],
        |_, _| false,
        |_| Ok("deck"),
    )?
    else {
        writeln!(out, "{HELP}")?;
        return Ok(ExitCode::SUCCESS);
    };
    let file = flags.remove("deck").ok_or(HELP)?;
    let json = flags.remove("--json").is_some();
    if flags.get("--analysis").is_some_and(|s| {
        !matches!(
            s.as_str(),
            "op" | "dc"
                | "ac"
                | "noise"
                | "tran"
                | "tf"
                | "xf"
                | "sp"
                | "pz"
                | "sens"
                | "stb"
                | "hb"
                | "pac"
                | "pss"
                | "pnoise"
                | "pstb"
                | "dcmatch"
                | "acmatch"
                | "tranmatch"
                | "stbmatch"
                | "noise-sens"
                | "trannoise"
                | "hbmatch"
        )
    }) {
        return Err("unsupported compat analysis".into());
    }
    let frequency = validate_options(&mut flags)?;
    let read = || -> io::Result<_> {
        let path = zams_api::clean_canonicalize(Path::new(&file))?;
        let src = SourceText::load(&path)?.text()?;
        Ok((path, src))
    };
    let (path, src) = match read() {
        Ok(input) => input,
        Err(e) => return crate::input_error("compat", format!("{file}: {e}").into(), json),
    };
    let mut dialect = dialect(&path, src.lines().next().unwrap_or_default(), &[]);
    let mut report = Inventory::default();
    let result = evaluate(&path, &src, &mut dialect, &mut report, &flags, frequency);
    let Inventory {
        mut entries,
        mut sites,
        ignored_outputs,
        noise,
    } = report;
    for (i, raw) in source_lines(&src) {
        let line = physical_card(raw, None);
        let cmd = split(line).0.to_ascii_lowercase();
        if cmd == ".end" {
            break;
        }
        if matches!(
            cmd.as_str(),
            "simulator" | ".include" | ".inc" | "include" | "inline"
        ) {
            let origin = SourceLine {
                file: path.as_path().into(),
                line: i + 1,
            };
            if let Some(entry) = entries.iter_mut().find(|e| e.origin == origin) {
                entry.card = line.into();
            } else {
                entries.push(Entry {
                    origin,
                    card: line.into(),
                    issue: None,
                });
            }
        }
    }
    let passivity = result
        .as_ref()
        .err()
        .and_then(|e| e.downcast_ref::<crate::touchstone::NonPassive>());
    let mut noise = noise.take();
    if let Err(e) = &result {
        if e.is::<crate::outcome::CodedError>() {
            crate::outcome::report().record_error(e.as_ref());
        }
        let reason = e.to_string();
        let mut issue = failure(&path, &reason);
        if matches!(
            flags.get("--analysis").map(String::as_str),
            None | Some("tran" | "trannoise")
        ) && e.is::<crate::outcome::CliError>()
            && is_model_noise_refusal(&reason)
        {
            if let Ok(mut recovered) = model_noise_issues(&path, &flags) {
                // Only merge a replay that reproduces the original refusal.
                let site = (issue.origin.file.clone(), issue.origin.line);
                if let Some(detail) = recovered.remove(&site).filter(|s| s.starts_with(&reason)) {
                    issue.issue = Some(detail);
                    for (site, message) in recovered {
                        noise.entry(site).or_insert(message);
                    }
                }
            }
        }
        if let Some(entry) = entries
            .iter_mut()
            .find(|entry| entry.origin == issue.origin)
        {
            // Keep the logical card and any independent dialect warning.
            match &mut entry.issue {
                Some(first) if first != &reason => first.push_str(&format!("\n  {reason}")),
                Some(_) => (),
                None => entry.issue = issue.issue,
            }
        } else {
            entries.push(issue);
        }
    }
    if !noise.is_empty() {
        for entry in &mut entries {
            if let Some(reason) = noise.remove(&(entry.origin.file.clone(), entry.origin.line)) {
                entry.issue.get_or_insert(reason);
            }
        }
        for ((file, line), reason) in noise {
            let origin = SourceLine { file, line };
            entries.push(Entry {
                card: source_card(&origin),
                origin,
                issue: Some(reason),
            });
        }
    }
    entries.sort_by(|a, b| (&a.origin.file, a.origin.line).cmp(&(&b.origin.file, b.origin.line)));
    let mut supported = BTreeSet::new();
    for entry in &entries {
        if entry.issue.is_none() {
            idioms(&entry.card, dialect == "spectre", &mut supported);
        }
    }
    for entry in &entries {
        sites.remove(&(entry.origin.file.clone(), entry.origin.line));
    }
    let silent = sites.len() + ignored_outputs.len();
    for (file, line) in sites {
        entries.push(Entry {
            origin: SourceLine { file, line },
            card: String::new(),
            issue: Some("Unclassified input after lowering".into()),
        });
    }
    let count = entries.iter().filter(|e| e.issue.is_some()).count();
    let status = if count == 0 && silent == 0 {
        "supported"
    } else {
        "unsupported"
    };
    let mut out = io::BufWriter::new(out);
    if json {
        let list = crate::quoted_list(&supported);
        let header = v1_header(None, status);
        write!(
            out,
            r#"{{{header},"dialect":"{dialect}","silent_ignores":{silent},"unsupported_count":{count},"supported_idioms":[{list}],"cards":["#
        )?;
    } else {
        writeln!(
            out,
            "Dialect {dialect} ({status})\nRecognized {}",
            supported.into_iter().collect::<Vec<_>>().join(", ")
        )?;
    }
    for (i, entry) in entries.iter().enumerate() {
        if json && i != 0 {
            write!(out, ",")?;
        }
        entry.emit(&mut out, json, passivity)?;
    }
    if json {
        writeln!(out, "]}}")?;
    } else {
        writeln!(out, "{count} unsupported, {silent} silent ignores")?;
    }
    out.flush()?;
    Ok(if count == 0 && silent == 0 {
        ExitCode::SUCCESS
    } else {
        crate::outcome::Exit::Input.code()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{machine::object, Scratch};

    fn check(cards: &str, args: &[&str], issue: Option<&str>) -> Result<()> {
        check_tail(cards, args, issue.as_slice())
    }

    fn check_tail(cards: &str, args: &[&str], issues: &[&str]) -> Result<()> {
        check_tail_in("noise.sp", cards, args, issues)
    }

    fn check_tail_in(file: &str, cards: &str, args: &[&str], issues: &[&str]) -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join(file);
        let src = format!("* RC\nR1 out 0 1k\nC1 out 0 1p\n.tran 1n 1u\n{cards}");
        std::fs::write(&path, format!("{src}\n.end\n"))?;
        let mut flags = vec![path.display().to_string(), "--json".into()];
        flags.extend(args.iter().map(|s| s.to_string()));
        let mut out = Vec::new();
        let code = run_with_output(&flags, &mut out)?;
        let text = String::from_utf8(out)?;
        let report = object(&text)?;
        assert_eq!(report["silent_ignores"], "0", "{text}");
        assert_eq!(
            report["unsupported_count"],
            issues.len().to_string(),
            "{text}"
        );
        if issues.is_empty() {
            assert_eq!(code, ExitCode::SUCCESS, "{text}");
            return Ok(());
        }
        assert_eq!(code, ExitCode::from(3), "{text}");
        let rows = crate::machine::array(report["cards"])?;
        for (offset, &reason) in issues.iter().rev().enumerate() {
            let row = object(rows[rows.len() - 1 - offset])?;
            let line = src.lines().count() - offset;
            assert_eq!(row["status"], r#""unsupported""#, "{text}");
            assert_eq!(row["card"], quoted(src.lines().nth(line - 1).unwrap()));
            assert_eq!(row["file"], quoted(&path.to_string_lossy()));
            assert_eq!(row["line"], line.to_string());
            assert!(row["diagnostic"].contains(reason), "{text}");
        }
        Ok(())
    }

    #[test]
    fn bipolar_models_follow_three_to_five_terminals() -> Result<()> {
        // An unused wrapper exercises the inventory without a native provider.
        check(
            ".subckt hbt c b e s t
Q1 c b e qm 2
Q2 c b e s qm 2
Q3 c b e s t qm
Q4 c b e s t QM dtemp=0 m=1
Q5 (c b e s t) qm 2
Q6 c b e s t qm 2 m=1
Q7 (c b e) s qm
Q8 (c b e) s t qm
.model qm npn level=9
.ends",
            &[],
            None,
        )?;
        for args in [
            "c b 0 0 t absent m=1",
            "c b 0 0 absent 2",
            "c b 0 absent off",
        ] {
            check(
                &format!("Qbad {args}"),
                &[],
                Some("unknown model absent in qbad"),
            )?;
        }
        Ok(())
    }

    #[test]
    fn subcircuit_models_follow_relative_includes_and_selected_sections() -> Result<()> {
        let dir = Scratch::new()?;
        std::fs::write(
            dir.0.join("models.inc"),
            ".model NM nmos level=1 vto=0.5 kp=20u\n.model dm d\n.model rm r rsh=100",
        )?;
        std::fs::write(
            dir.0.join("corners.lib"),
            ".lib tt\n.include models.inc\n.endl tt",
        )?;
        let wrapper = dir.0.join("cells.inc");
        for include in [
            ".include models.inc",
            ".inc models.inc",
            ".lib \"corners.lib\" TT",
        ] {
            std::fs::write(
                &wrapper,
                format!(
                    ".subckt cell a b
M1 a a b b nm w=1u l=1u
D1 a b dm
R1 a b rm w=1u l=1u
{include}
.ends"
                ),
            )?;
            check(
                &format!(".include \"{}\"\nX1 out 0 cell", wrapper.display()),
                &[],
                None,
            )?;
        }
        Ok(())
    }

    #[test]
    fn included_models_stay_in_their_lexical_scope() -> Result<()> {
        let dir = Scratch::new()?;
        std::fs::write(
            dir.0.join("models.lib"),
            ".lib tt\n.model local d\n.subckt inner p\n.model private d\n.ends\n.endl tt\n\
             .lib ss\n.model slow d\n.endl ss",
        )?;
        let path = dir.0.join("cells.sp");
        std::fs::write(
            &path,
            "* unused cells
V1 x 0 1
.subckt cell p
.lib models.lib tt
D1 p 0 local
D2 p 0 private
D3 p 0 slow
.ends
.subckt sibling p
D4 p 0 local
.ends
.op
.end",
        )?;
        let mut out = Vec::new();
        let code = run_with_output(&[path.display().to_string()], &mut out)?;
        let text = String::from_utf8(out)?;
        assert_eq!(code, ExitCode::from(3), "{text}");
        for reason in ["private in d2", "slow in d3", "local in d4"] {
            assert!(text.contains(&format!("unknown model {reason}")), "{text}");
        }
        assert!(
            text.ends_with("3 unsupported, 0 silent ignores\n"),
            "{text}"
        );
        Ok(())
    }

    #[test]
    fn trannoise_conflicts_name_the_original_monitor() -> Result<()> {
        for monitor in [".assert v(out) 1", ".soa v(out) 1", ".biaschk v(out) max=1"] {
            let cards = format!(".trannoise fmax=1g\n{monitor}");
            let reason = format!("{} does not support transient noise", split(monitor).0);
            check(&cards, &[], Some(&reason))?;
            check(&cards, &["--analysis", "tran"], Some(&reason))?;
            check(monitor, &[], None)?;
        }
        Ok(())
    }

    #[test]
    fn trannoise_reports_each_active_card_once_across_sweep_points() -> Result<()> {
        check_noise_sweep("1g 0")
    }

    #[test]
    fn trannoise_bad_first_point_keeps_later_conflicts() -> Result<()> {
        check_noise_sweep("0 1g")
    }

    fn check_noise_sweep(points: &str) -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("sweep.sp");
        std::fs::write(dir.0.join("limits.inc"), "* limits\n.biaschk v(p) max=3\n")?;
        std::fs::write(
            &path,
            format!(
                "* RC
R1 out 0 1k
C1 out 0 1p
.tran 1n 1u
.step param bw list {points}
.trannoise fmax={{bw}}
.assert v(out) 1
.if (bw)
.soa v(out) 2
.else
X1 out cell
.endif
.subckt cell p
.include limits.inc
.ends
.if 0
.assert v(out) 4
.endif
.end"
            ),
        )?;
        for mode in [None, Some("tran"), Some("trannoise")] {
            let mut args = vec![path.display().to_string()];
            if let Some(name) = mode {
                args.extend(["--analysis".into(), name.into()]);
            }
            let mut out = Vec::new();
            let code = run_with_output(&args, &mut out)?;
            let text = String::from_utf8(out)?;
            assert_eq!(code, ExitCode::from(3), "{text}");
            for expected in [
                "sweep.sp:6 unsupported .trannoise fmax={bw}",
                "finite positive cell width (sweep point bw=0)",
                "sweep.sp:7 unsupported .assert v(out) 1",
                "sweep.sp:9 unsupported .soa v(out) 2",
                "limits.inc:2: .biaschk does not support transient noise",
            ] {
                assert!(text.contains(expected), "{text}");
            }
            assert!(
                text.ends_with("\n4 unsupported, 0 silent ignores\n"),
                "{text}"
            );
        }
        Ok(())
    }

    #[test]
    fn trannoise_reports_separate_bad_settings_and_device() -> Result<()> {
        let cards = ".trannoise fmax=0\n.options trannoise_scale=-1";
        let fmax = "finite positive cell width";
        let scale = "noise scale must be nonnegative";
        let resistor = "requires explicit flicker noise selection";
        let flicker = "flicker requires yes or no";
        for args in [
            &[][..],
            &["--analysis", "tran"],
            &["--analysis", "trannoise"],
        ] {
            check_tail(cards, args, &[fmax, scale])?;
            check_tail(
                &format!(".model rm r(kf=1e-14)\n{cards}\nR2 out 0 rm 1k"),
                args,
                &[fmax, scale, resistor],
            )?;
            check_tail(
                ".model rm r(kf=1e-14)\n.trannoise fmax=1g\nR2 out 0 rm 1k\nR3 out 0 rm 1k",
                args,
                &[resistor, resistor],
            )?;
            check_tail(
                ".model dm d(kf=1e-24)\n.trannoise fmax=1g\n\
                 .options trannoise_flicker=maybe\nD1 out 0 dm",
                args,
                &[flicker, "noise.sp:8: d1: non-white 1/f diode"],
            )?;
            check_tail(
                ".op\n.model mon nmos(level=1)\n.trannoise fmax=1g flicker=yes\n\
                 M1 out out 0 0 mon\nM2 out out 0 0 mon",
                args,
                &["m1: built-in level-1 MOS", "m2: built-in level-1 MOS"],
            )?;
        }
        check_tail(
            ".step param k list 0 1 2\n.model rm r(kf={k*1e-14})\n.model dm d(kf={k*1e-24})\n\
             .trannoise fmax=1g\nR2 out 0 rm r='1k+abs(v(out))'\nD1 out 0 dm",
            &[],
            &[
                "explicit flicker noise selection (sweep point k=1)",
                "explicit flicker selection (sweep point k=1)",
            ],
        )?;
        check_tail(
            ".options trannoise_seed=-1\n.options trannoise_scale=-1",
            &[],
            &["--noise-seed", scale],
        )?;
        check_tail(
            &format!("{cards}\n.options trannoise_seed=-1\n.options trannoise_flicker=maybe"),
            &[],
            &[fmax, scale, "--noise-seed", flicker],
        )?;
        check_tail(
            &format!(".model dm d(kf=1e-24)\n{cards}\nD1 out 0 dm"),
            &[],
            &[fmax, scale, "non-white 1/f diode"],
        )?;
        check(
            ".trannoise fmax=1g\n.options trannoise_scale=fmax",
            &[],
            Some("--noise-scale: invalid scalar fmax"),
        )?;
        check(".trannoise fmax=0 scale=-1", &[], Some(fmax))
    }

    #[test]
    fn trannoise_checks_flicker_after_bad_seed_without_fmax() -> Result<()> {
        check_tail(
            ".model dm d(kf=1e-24)\nD1 out 0 dm\n\
             .options trannoise_seed=-1\n.options trannoise_flicker=maybe",
            &[],
            &["--noise-seed", "flicker requires yes or no"],
        )
    }

    #[test]
    fn trannoise_mos_refusals_do_not_depend_on_the_filename() -> Result<()> {
        assert!(!is_model_noise_refusal("noise.sp:8: m1: unknown model"));
        let refusal = "built-in level-1 MOS (MOS1) does not support periodic or transient noise";
        check_tail_in(
            "mos_check.sp",
            ".model mn nmos(level=1)\n.model mp pmos(level=1)\n.trannoise fmax=1g\n\
             M1 out out 0 0 mn\nM2 out out 0 0 mp",
            &[],
            &[&format!("m1: {refusal}"), &format!("m2: {refusal}")],
        )
    }

    #[test]
    fn trannoise_unlocated_monitor_keeps_other_diagnostics() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("limits.sp");
        std::fs::write(
            &path,
            "* RC\nR1 out 0 1k\n.tran 1n 1u\n.trannoise fmax=0\n.soa v(out) 1\n.end",
        )?;
        let mut deck = deck::load_transient_deck(&path, &BTreeMap::new())?;
        let circuit = deck.circuit()?;
        deck.soa[0].origin.as_mut().unwrap().line = 99;
        deck.soa
            .insert(0, crate::soa::Monitor::new("v(out)".into(), 2.)?);
        let checks = ControlChecks {
            program: None,
            monitors: BTreeMap::new(),
            noise: NoiseIssues::default(),
        };
        let err = checks.check(&deck, &circuit).unwrap_err();
        let reason = "limit monitor does not support transient noise";
        assert!(err.to_string().contains(reason), "{err}");
        let issues = checks.noise.take();
        assert_eq!(issues.len(), 2, "{issues:?}");
        assert!(issues[&(path.as_path().into(), 99)].contains(reason));
        assert!(issues[&(path.as_path().into(), 4)].contains("finite positive cell width"));
        Ok(())
    }

    #[test]
    fn trannoise_checks_settings_at_each_selected_point() -> Result<()> {
        for (settings, reason) in [
            ("seed=2", "require a noise fmax"),
            ("fmax=0", "finite positive cell width"),
            ("fmax=1g scale=-1", "noise scale must be nonnegative"),
            ("fmax=1e15", "limit of 1e7 cells"),
            ("fmax=auto", "requires an explicit .tran tmax"),
        ] {
            let cards = format!(".trannoise {settings}");
            check(&cards, &[], Some(reason))?;
            check(&cards, &["--analysis", "trannoise"], Some(reason))?;
        }
        check(
            ".op\n.step param bw list 1g 0\n.trannoise fmax={bw}",
            &[],
            Some("finite positive cell width"),
        )?;
        check(
            ".trannoise fmax=1g\n.options trannoise_scale=-1",
            &[],
            Some("noise scale must be nonnegative"),
        )?;
        check(
            ".trannoise seed=2\n.options trannoise_fmax=0",
            &["--analysis", "tran"],
            Some("finite positive cell width"),
        )?;
        check(
            ".model rm r(kf=1e-14)\n.trannoise fmax=1g\nR2 out 0 rm 1k",
            &[],
            Some("requires explicit flicker noise selection"),
        )?;
        check(".trannoise fmax=1g", &[], None)?;
        check(
            ".if 0\n.assert v(out) 1\n.endif\n.trannoise fmax=1g scale=0",
            &[],
            None,
        )?;
        check(".op\n.trannoise fmax=0", &["--analysis", "op"], None)
    }
}
