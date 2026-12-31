mod lower;
#[cfg(test)]
mod mux_tests;

use super::{Input, Trigger, VerylBackend};
use std::collections::{BTreeSet, HashSet};
use std::fmt::Write;
use std::fs;
use std::path::{Path, PathBuf};
use veryl_analyzer::ir::{Component, Declaration, Ir, Module, TypeKind, VarId, VarKind};
use veryl_analyzer::{Analyzer, AnalyzerError, Context};
use veryl_metadata::{ClockType, Metadata, ResetType};
use veryl_parser::veryl_grammar_trait::{Attribute, EmbedDeclaration, IncludeDeclaration};
use veryl_parser::veryl_token::VerylToken;
use veryl_parser::veryl_walker::VerylWalker;
use veryl_parser::{resource_table, Parser, ParserError};
use veryl_simulator::ir::{build_ir, Event};
use veryl_simulator::{Config, Simulator};
use zams_cosim_runner_core::{Design, Language, Port, Result};

fn read(path: &Path, identity: &mut String) -> Result<String> {
    let mut text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    if text.starts_with('\u{feff}') {
        text.remove(0);
    }
    // The runner core hashes this length-framed identity into each journal.
    write!(identity, "{}:{text}", text.len())?;
    Ok(text)
}

fn sources(path: &Path, identity: &mut String) -> Result<(Metadata, Vec<PathBuf>)> {
    if path.is_file() && path.extension().is_some_and(|ext| ext == "veryl") {
        return Ok((Metadata::create_default("zams")?, vec![path.to_owned()]));
    }
    let manifest = if path.is_dir() {
        path.join("Veryl.toml")
    } else if path.ends_with("Veryl.toml") {
        path.to_owned()
    } else {
        return Err(format!(
            "expected a .veryl file or Veryl project at {}",
            path.display()
        )
        .into());
    };
    // Metadata::load and Metadata::paths create build directories. Only
    // read local sources, without changing the project or resolving packages.
    let metadata: Metadata = read(&manifest, identity)?.parse()?;
    metadata.check()?;
    if !metadata.dependencies.is_empty() {
        return Err("external Veryl dependencies are unsupported".into());
    }
    let manifest = zams_cosim_runner_core::clean_canonicalize(&manifest)?;
    let root = manifest.parent().ok_or("missing Veryl project directory")?;
    let dirs = if metadata.build.source.as_os_str().is_empty() {
        metadata.build.sources.as_slice()
    } else {
        std::slice::from_ref(&metadata.build.source)
    };
    let mut files = Vec::new();
    for dir in dirs {
        files.extend(veryl_path::gather_files_with_extension(
            root.join(dir),
            "veryl",
            false,
        )?);
    }
    files.sort();
    files.dedup();
    if files.is_empty() {
        return Err("no Veryl sources in project".into());
    }
    Ok((metadata, files))
}

fn check(errors: Vec<AnalyzerError>) -> Result<()> {
    if let Some(error) = errors.into_iter().find(AnalyzerError::is_error) {
        return Err(format!("Veryl analysis failed: {error}").into());
    }
    Ok(())
}

// Embedded SV has no declaration in the analyzer IR. Catch it while the
// syntax tree still distinguishes declarations from comments and strings.
#[derive(Default)]
struct InlineSv {
    line: Option<u32>,
    test: bool,
}

impl VerylWalker for InlineSv {
    // An embed can also carry its own test attribute inside an RTL module.
    // Attributes apply only to the immediately following item.
    fn attribute(&mut self, node: &Attribute) {
        self.test |= node.identifier.text().to_string() == "test";
    }

    fn veryl_token(&mut self, _: &VerylToken) {
        self.test = false;
    }

    fn embed_declaration(&mut self, node: &EmbedDeclaration) {
        if !std::mem::take(&mut self.test)
            && node.identifier.text().to_string() == "inline"
            && node.identifier0.text().to_string() == "sv"
        {
            self.line.get_or_insert(node.embed.embed_token.token.line);
        }
    }

    fn include_declaration(&mut self, node: &IncludeDeclaration) {
        if !std::mem::take(&mut self.test) && node.identifier.text().to_string() == "inline" {
            self.line
                .get_or_insert(node.include.include_token.token.line);
        }
    }
}

fn analyze(
    analyzer: &Analyzer,
    project: &str,
    files: &[PathBuf],
    identity: &mut String,
) -> Result<Ir> {
    let mut parsers = Vec::new();
    for file in files {
        let text = read(file, identity)?;
        let mut parser = Parser::parse(&text, file).map_err(|e| {
            let path = file.display();
            if let ParserError::SyntaxError(err) = &e {
                let line = 1 + text
                    .bytes()
                    .take(err.error_location.offset())
                    .filter(|b| *b == b'\n')
                    .count();
                format!("{path}:{line}: {e}")
            } else {
                format!("{path}: {e}")
            }
        })?;
        // Test descriptions belong to the testbench, outside the RTL design.
        parser
            .veryl
            .veryl_list
            .retain(|item| !veryl_analyzer::attribute::has_test_attribute(&item.description_group));
        let mut inline = InlineSv::default();
        inline.veryl(&parser.veryl);
        if let Some(line) = inline.line {
            return Err(format!(
                "{}:{line}: unsupported Veryl embed (inline) sv block",
                file.display()
            )
            .into());
        }
        check(analyzer.analyze_pass1(project, &parser.veryl))?;
        parsers.push(parser);
    }
    check(Analyzer::analyze_post_pass1())?;
    let mut context = Context::default();
    let mut ir = Ir::default();
    for parser in &parsers {
        check(analyzer.analyze_pass2(&parser.veryl, &mut context, Some(&mut ir)))?;
    }
    check(Analyzer::analyze_post_pass2(&ir))?;
    Ok(ir)
}

fn has_clocked_child(decl: &Declaration) -> bool {
    let Declaration::Inst(inst) = decl else {
        return false;
    };
    match inst.component.as_ref() {
        Component::Module(child) => child
            .declarations
            .iter()
            .any(|d| matches!(d, Declaration::Ff(_)) || has_clocked_child(d)),
        _ => true,
    }
}

// Veryl exposes the data arm only through a whole clock event. Prove
// that every block it will fire has this reset. Keep any error deferred
// until an X/Z assertion actually needs that arm.
fn reset_clocks(
    module: &Module,
    ir: &veryl_simulator::ir::Ir,
    reset: VarId,
) -> std::result::Result<Vec<Event>, String> {
    let mut associated = BTreeSet::new();
    let mut unrelated = HashSet::new();
    for decl in &module.declarations {
        match decl {
            Declaration::Ff(ff) if ff.reset.as_ref().is_some_and(|r| r.id == reset) => {
                associated.insert(ff.clock.id);
            }
            Declaration::Ff(ff) => {
                // The simulator can fold an internal alias into a reset clock event.
                let id = ff.clock.id;
                let clock = module.variables.get(&id).ok_or("unresolved clock")?;
                let path = &clock.path;
                if clock.kind != VarKind::Input || module.ports.get(path) != Some(&id) {
                    return Err(format!("clock {path} is not a direct top-level input"));
                }
                unrelated.insert(id);
            }
            // The simulator merges child handlers into parent events, but
            // the top-level declarations alone cannot prove their sensitivity.
            _ if has_clocked_child(decl) => {
                return Err("cannot verify clock membership across instances".into())
            }
            _ => {}
        }
    }
    if associated.is_empty() {
        return Err("no associated clock found".into());
    }
    let mut clocks = Vec::new();
    for id in associated {
        let clock = &module.variables.get(&id).ok_or("unresolved clock")?.path;
        if unrelated.contains(&id) {
            return Err(format!(
                "clock {clock} also drives registers without this reset"
            ));
        }
        let port = ir
            .ports
            .get(clock)
            .ok_or_else(|| format!("unresolved clock {clock}"))?;
        clocks.push(Event::clock(*port));
    }
    Ok(clocks)
}

// The simulator represents an instance array with a single child. Match
// declarations by token before the analyzer releases its symbol table.
fn instance_arrays(top: &Module) -> HashSet<String> {
    fn visit(
        module: &Module,
        prefix: &str,
        arrays: &HashSet<resource_table::TokenId>,
        paths: &mut HashSet<String>,
    ) {
        for decl in &module.declarations {
            let Declaration::Inst(inst) = decl else {
                continue;
            };
            let path = format!("{prefix}{}.", inst.name);
            if arrays.contains(&inst.token.beg.id) {
                paths.insert(path);
            } else if let Component::Module(child) = inst.component.as_ref() {
                visit(child, &path, arrays, paths);
            }
        }
    }
    let arrays: HashSet<_> = veryl_analyzer::symbol_table::get_all()
        .into_iter()
        .filter_map(|s| match s.kind {
            veryl_analyzer::symbol::SymbolKind::Instance(prop) if !prop.array.is_empty() => {
                Some(s.token.id)
            }
            _ => None,
        })
        .collect();
    let mut paths = HashSet::new();
    if !arrays.is_empty() {
        visit(top, "", &arrays, &mut paths);
    }
    paths
}

const JIT_SUPPORTED: bool = cfg!(all(
    target_arch = "x86_64",
    any(target_os = "linux", target_os = "windows")
));

pub fn load(design: &Design) -> Result<VerylBackend> {
    let use_jit = design.engine.use_jit(JIT_SUPPORTED)?;
    if design.lang != Language::Veryl {
        return Err("zams-cosim-veryl requires --lang veryl".into());
    }
    let [path] = design.sources.as_slice() else {
        return Err("expected one .veryl file, Veryl.toml or project directory".into());
    };
    let mut identity = format!(
        "zams-cosim-veryl/{} simulator/0.23.0 {}\n",
        env!("CARGO_PKG_VERSION"),
        design.top
    );
    let (metadata, files) = sources(path, &mut identity)?;
    let analyzer = Analyzer::new_without_components(&metadata);
    let mut air = analyze(&analyzer, &metadata.project.name, &files, &mut identity)?;
    let top = design.top.as_str().into();
    let reset = metadata.build.reset_type;
    lower::prepare(&mut air, top, reset, &mut identity);
    let module = air
        .components
        .iter()
        .find_map(|c| match c {
            Component::Module(m) if m.name == top => Some(m),
            _ => None,
        })
        .ok_or_else(|| format!("missing Veryl top {}", design.top))?;
    let config = Config {
        use_4state: true,
        use_jit,
        abstract_reset_active_high: matches!(reset, ResetType::AsyncHigh | ResetType::SyncHigh),
        abstract_reset_sync: matches!(reset, ResetType::SyncHigh | ResetType::SyncLow),
        ..Default::default()
    };
    let instance_arrays = instance_arrays(module);
    let ir = build_ir(&air, top, &config)?;
    // A restore loads the design again on this thread. Release both the
    // per-file parse trees and the analyzer's symbol registrations.
    for file in &files {
        if let Some(path) = resource_table::get_path_id(file) {
            Analyzer::drop_file(path, None);
        }
    }
    analyzer.clear();
    if !ir.external_components.is_empty()
        || ir
            .event_statements
            .keys()
            .any(|event| event.is_initial() || *event == Event::Final)
    {
        return Err("expected RTL without external components or testbench processes".into());
    }

    // Both IR port tables are maps. Source offsets give the wire order,
    // including outputs interleaved with clock, reset and data inputs.
    let mut vars = module
        .ports
        .values()
        .map(|id| module.variables.get(id).ok_or("unsupported Veryl port"))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    vars.sort_by_key(|v| v.token.beg.pos);
    let mut ports = Vec::new();
    let mut inputs = Vec::new();
    for var in vars {
        // The analyzer also lists function arguments (including those of
        // imported package functions) as ports of the enclosing module.
        if var.affiliation == veryl_analyzer::symbol::Affiliation::Function {
            continue;
        }
        let name = var.path.to_string();
        let ty = &var.r#type;
        if var.path.0.len() != 1 || !ty.array.is_empty() || !ty.kind.is_bit_sized() {
            return Err(format!("expected a packed bit-vector port: {name}").into());
        }
        let width = ty
            .total_width()
            .filter(|w| (1..=1_048_576).contains(w))
            .ok_or_else(|| format!("port {name} requires 1..=1048576 bits"))?
            as u32;
        let id = *ir
            .ports
            .get(&var.path)
            .ok_or_else(|| format!("missing simulator port {name}"))?;
        match var.kind {
            VarKind::Input => {
                let trigger = match ty.kind {
                    TypeKind::ClockNegedge => Some(Trigger::Falling),
                    TypeKind::Clock if metadata.build.clock_type == ClockType::NegEdge => {
                        Some(Trigger::Falling)
                    }
                    TypeKind::Clock | TypeKind::ClockPosedge => Some(Trigger::Rising),
                    _ if ty.is_reset() && ir.event_statements.contains_key(&Event::reset(id)) => {
                        Some(Trigger::AsyncReset {
                            active_high: !ir.reset_active_low(&id),
                            clocks: reset_clocks(module, &ir, var.id),
                        })
                    }
                    _ => None,
                };
                if trigger.is_some() && width != 1 {
                    return Err(format!(
                        "clock/reset trigger port {name} must be scalar (1 bit), got {width} bits"
                    )
                    .into());
                }
                inputs.push(Input {
                    index: ports.len(),
                    id,
                    trigger,
                    four_state: ty.is_4state(),
                });
                ports.push(Port::input(name, width));
            }
            VarKind::Output => ports.push(Port::output(name, width)),
            _ => return Err(format!("unsupported Veryl port direction for {name}").into()),
        }
    }

    // Commit can only dispatch these exact events, including kind and element.
    let triggers: HashSet<_> = inputs.iter().filter_map(Input::event).collect();
    if !ir.derived_clock_schedule.is_empty()
        || ir
            .event_statements
            .keys()
            .any(|event| !triggers.contains(event))
    {
        return Err("unsupported internal/derived clock or reset domain. \
                    Use explicit top-level clock/reset input ports or --digital-backend celox"
            .into());
    }
    Ok(VerylBackend {
        instance_arrays,
        identity,
        outputs: vec![zams_cosim_runner_core::LogicVector::new(1, vec![0], vec![0])?; ports.len()],
        ports,
        inputs,
        simulator: Simulator::new(ir, None),
        events: Vec::new(),
    })
}
