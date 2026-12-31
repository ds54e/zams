//! Instance bindings override cell bindings, then the nearest enclosing liblist
//! and finally the default liblist. A use rule applies only to its own call.
//! A liblist searches sibling views in order. Explicit spice ends the search.
//! IE fields cascade down case-sensitive instance paths.
//! A decimal index in a path such as Xlane[0].Xbit[03] is part of the
//! literal call name. No range expansion or numeric normalization is done.
//! In an IEEE `use [library.]view` rule only the cell selects the view.
//! An alternate implementation is a sibling subcircuit with the same ordered
//! pins and a __osdi, __svrnm, __rtl or __veryl suffix. The adapter supplies the device
//! or bridge. Missing adapters are errors unless a binding explicitly permits
//! SPICE fallback, e.g. `config inst=X1 view=rtl fallback=spice` in amsd or
//! `{"views":{"X1":{"view":"rtl","fallback":"spice"}}}` in native JSON.
//!
//! A Veryl binding can name a project directory or its manifest and an
//! optional top, e.g. `config inst=X1 project="rtl/Veryl.toml" top=Ctrl`.
//! An IE card can bind a VAMS library before applying scoped overrides,
//! e.g. `ie scope=X1 source="io.vams" connectmodule=drive tr=5ps`.
use crate::Result;
use std::collections::{btree_map::Entry, BTreeMap, BTreeSet};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use zams_cli::cosim_config::{
    reader::{identifier, IeOverrides, Json},
    IeCard, Supply,
};
use zams_vams::{
    connect::{LogicConnectModule, SenseEvent},
    tokenize, AnalogEvent, AnalogStmt, Diagnostic, TokenKind, VerylCompilationPlan, VerylProject,
    VerylRunnerContract,
};

/// Front-end adapter choices include Veryl independently of the standalone
/// co-simulation JSON schema.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) enum View {
    #[default]
    Spice,
    Osdi,
    SvRnm,
    Rtl,
    Veryl,
}

#[derive(Clone, Default)]
struct VerylBinding {
    project: Option<PathBuf>,
    top: Option<String>,
}

#[derive(Clone)]
struct CellBinding {
    views: Vec<View>,
    inherit: bool,
}

/// Keep the IEEE design name for hierarchy matching. Plain netlists have
/// an anonymous root, conventionally qualified as `top`.
#[derive(Clone, Default)]
pub(crate) struct Config {
    design: Option<String>,
    // Only present on a deferred Spectre layout after pin lowering.
    pub(crate) ground_alias: Option<String>,
    pub views: BTreeMap<String, View>,
    veryl: BTreeMap<String, VerylBinding>,
    default_project: Option<VerylBinding>,
    instance_lists: BTreeMap<String, Vec<View>>,
    cells: BTreeMap<String, CellBinding>,
    default_list: Vec<View>,
    pub(crate) fallback: BTreeSet<String>,
    pub default_ie: IeCard,
    pub ie_cards: BTreeMap<String, IeCard>,
    // A deck can add a parent or a child of a standalone card. Keep
    // explicit fields so either direction can be resolved after merging.
    overrides: BTreeMap<String, Overrides>,
}

impl std::fmt::Debug for Config {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Config")
            .field("design", &self.design)
            .field("views", &self.views)
            .field("default_ie", &self.default_ie)
            .field("ie_cards", &self.ie_cards)
            .finish_non_exhaustive()
    }
}

impl Config {
    fn searches_cells(&self) -> bool {
        !self.cells.is_empty() || !self.default_list.is_empty()
    }

    pub(crate) fn needs_hierarchy(&self) -> bool {
        self.searches_cells()
            || !self.instance_lists.is_empty()
            || !self.views.is_empty()
            || !self.ie_cards.is_empty()
    }

    pub(crate) fn has_binding_at_or_under(&self, path: &str) -> bool {
        let matches_path = |key: &str| {
            let normalized = self.relative(key).unwrap_or(key);
            normalized == path
                || normalized
                    .strip_prefix(path)
                    .is_some_and(|rest| rest.starts_with('.'))
        };
        self.views
            .iter()
            .any(|(key, view)| *view != View::Spice && matches_path(key))
            || self.instance_lists.iter().any(|(key, list)| {
                list.iter().any(|view| *view != View::Spice) && matches_path(key)
            })
    }

    fn root(&self) -> &str {
        self.design.as_deref().unwrap_or("top")
    }

    // Keep the source spelling for diagnostics, but treat a path starting
    // at a top-level call the same as one qualified by the design name.
    fn relative<'a>(&self, path: &'a str) -> Option<&'a str> {
        path.strip_prefix(self.root())?.strip_prefix('.')
    }

    /// Compare IE scopes relative to the design, with the root as the empty path.
    pub(crate) fn relative_scope<'a>(&self, path: &'a str) -> &'a str {
        if path == self.root() {
            ""
        } else {
            self.relative(path).unwrap_or(path)
        }
    }

    fn lookup<'a, T>(
        &self,
        map: &'a BTreeMap<String, T>,
        path: &str,
    ) -> Option<(&'a String, &'a T)> {
        if let Some(value) = map.get_key_value(path) {
            return Some(value);
        }
        if let Some(relative) = self.relative(path) {
            // A child named like the root must be explicitly qualified.
            if relative == self.root() || self.relative(relative).is_some() {
                return None;
            }
            map.get_key_value(relative)
        } else if path != self.root() {
            map.get_key_value(&format!("{}.{path}", self.root()))
        } else {
            None
        }
    }

    pub fn view_for(&self, path: &str) -> View {
        self.lookup(&self.views, path)
            .map(|(_, view)| *view)
            .unwrap_or_default()
    }

    pub fn ie_for(&self, path: &str) -> IeCard {
        self.ie_with_scope(path).1
    }

    fn ie_with_scope(&self, mut path: &str) -> (&str, IeCard) {
        loop {
            if let Some((scope, card)) = self.lookup(&self.ie_cards, path) {
                return (scope, *card);
            }
            let Some((parent, _)) = path.rsplit_once('.') else {
                return self
                    .ie_cards
                    .get_key_value(self.root())
                    .map_or(("*", self.default_ie), |(scope, card)| {
                        (scope.as_str(), *card)
                    });
            };
            path = parent;
        }
    }

    // Check aliases in declaration order, before sorting for inheritance.
    pub(crate) fn insert_ie(&mut self, scope: &str, card: Overrides) -> Result<()> {
        if let Some((first, previous)) = self.lookup(&self.overrides, scope) {
            let location = previous
                .span
                .map_or_else(String::new, |s| format!(" at amsd {s}"));
            return Err(
                format!("duplicate IE card {scope} (first defined as {first}{location})").into(),
            );
        }
        self.overrides.insert(scope.to_owned(), card);
        Ok(())
    }

    pub fn with_embedded(self, src: &str) -> Result<Self> {
        self.with_embedded_in(src, Path::new("."))
    }

    pub(crate) fn with_embedded_at(self, src: &str, origin_file: &Path) -> Result<Self> {
        match origin_file.parent() {
            Some(dir) => self.with_embedded_in(src, dir),
            None => self.with_embedded(src),
        }
    }

    fn with_embedded_in(self, src: &str, dir: &Path) -> Result<Self> {
        let tokens = tokenize(src).map_err(diagnostics)?;
        amsd(self, src, &tokens, dir)
    }

    pub(crate) fn module_inputs(&self) -> impl Iterator<Item = &PathBuf> {
        self.overrides
            .values()
            .filter_map(|o| o.module.as_ref().map(|(path, _)| path))
    }

    pub(crate) fn set_fallback(&mut self, path: &str, name: &str) -> Result<()> {
        if name != "spice" {
            return Err(format!("{path}: expected fallback=spice, got {name:?}").into());
        }
        self.fallback.insert(path.into());
        Ok(())
    }

    fn insert_view(&mut self, path: String, view: View) -> Result<()> {
        if self.lookup(&self.views, &path).is_some()
            || self.lookup(&self.instance_lists, &path).is_some()
        {
            return Err(format!("duplicate view for {path:?}").into());
        }
        self.views.insert(path, view);
        Ok(())
    }
}

fn diagnostics(errors: Vec<Diagnostic>) -> String {
    errors
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join("\n")
}

pub(crate) fn parse(src: &str) -> Result<Config> {
    parse_at(src, Path::new("."))
}

pub(crate) fn parse_file(src: &str, file: &Path) -> Result<Config> {
    if file.file_name().is_some_and(|n| n == "Veryl.toml") {
        zams_vams::VerylManifest::parse(src)?;
        return Ok(Config {
            default_project: Some(VerylBinding {
                project: Some(file.to_owned()),
                top: None,
            }),
            default_list: vec![View::Veryl, View::Spice],
            ..Default::default()
        });
    }
    parse_at(src, file.parent().unwrap_or(Path::new(".")))
}

pub(crate) fn parse_at(src: &str, dir: &Path) -> Result<Config> {
    let start = src.strip_prefix('\u{feff}').unwrap_or(src).trim_start();
    if start.starts_with('{') {
        return native(src, dir);
    }
    let tokens = tokenize(src).map_err(diagnostics)?;
    match tokens.first().map(|t| &t.kind) {
        Some(TokenKind::Ident(s)) if s == "amsd" => amsd(Config::default(), src, &tokens, dir),
        Some(TokenKind::Ident(s)) if s == "config" => {
            let decl = zams_vams::parse_config(src).map_err(diagnostics)?;
            let mut config = Config {
                design: decl.design.rsplit('.').next().map(str::to_owned),
                ..Default::default()
            };
            // The netlist has a single logical library, named by design.
            let library = decl.design.split_once('.').map_or("work", |(lib, _)| lib);
            for rule in decl.rules {
                use zams_vams::{ConfigAction, ConfigSelector};
                let selector = match &rule.selector {
                    ConfigSelector::Default => "default",
                    ConfigSelector::Instance(path) | ConfigSelector::Cell(path) => path,
                };
                let parse = |name: &str| {
                    parse_view(selector, name).map_err(|e| format!("{}: {e}", rule.span))
                };
                let inherit = matches!(rule.action, ConfigAction::Liblist(_));
                let views = match rule.action {
                    ConfigAction::Use(target) => {
                        let view = parse(target.rsplit('.').next().unwrap())?;
                        if let ConfigSelector::Instance(path) = rule.selector {
                            instance_path(&path)?;
                            config.insert_view(path, view)?;
                            continue;
                        }
                        vec![view]
                    }
                    ConfigAction::Liblist(names) => names
                        .iter()
                        .map(|name| parse(name))
                        .collect::<std::result::Result<_, _>>()?,
                };
                match rule.selector {
                    ConfigSelector::Default => config.default_list = views,
                    ConfigSelector::Instance(path) => {
                        instance_path(&path)?;
                        config.instance_lists.insert(path, views);
                    }
                    ConfigSelector::Cell(cell) => {
                        let (lib, master) = cell.split_once('.').unwrap_or((library, &cell));
                        if lib != library {
                            return Err(format!(
                                "{}: unknown library {lib:?} for cell {cell}",
                                rule.span
                            )
                            .into());
                        }
                        if config
                            .cells
                            .insert(master.to_ascii_lowercase(), CellBinding { views, inherit })
                            .is_some()
                        {
                            return Err(format!("{}: duplicate cell {cell}", rule.span).into());
                        }
                    }
                }
            }
            Ok(config)
        }
        _ => Err("expected a native JSON object, amsd block or IEEE config".into()),
    }
}

pub(crate) fn instance_path(path: &str) -> Result<()> {
    for part in path.split('.') {
        let mut fields = part.split('[');
        identifier(fields.next().unwrap())
            .map_err(|e| format!("invalid instance path {path:?}: {e}"))?;
        for index in fields {
            if !index
                .strip_suffix(']')
                .is_some_and(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()))
            {
                return Err(format!(
                    "invalid instance path {path:?}: expected a decimal instance index in brackets"
                )
                .into());
            }
        }
    }
    Ok(())
}

pub(crate) fn bind(config: &mut Config, path: String, name: &str) -> Result<()> {
    instance_path(&path)?;
    let view = parse_view(&path, name)?;
    config.insert_view(path, view)
}

pub(crate) fn bind_project(
    config: &mut Config,
    path: &str,
    name: &str,
    project: Option<&str>,
    top: Option<&str>,
    dir: &Path,
) -> Result<()> {
    instance_path(path)?;
    let view = parse_view(path, name)?;
    if project.is_some() || top.is_some() {
        if view != View::Veryl {
            return Err(format!("{path}: project and top require view=veryl").into());
        }
        if project.is_some_and(|p| p.trim().is_empty()) {
            return Err(format!("{path}: empty Veryl project path").into());
        }
        if let Some(top) = top {
            if identifier(top).is_err() || top.contains('$') {
                return Err(format!("{path}: invalid Veryl top {top:?}").into());
            }
        }
        config.veryl.insert(
            path.into(),
            VerylBinding {
                project: project
                    .map(|p| dir.join(p))
                    .or_else(|| config.default_project.as_ref()?.project.clone()),
                top: top.map(str::to_owned),
            },
        );
    }
    config.insert_view(path.into(), view)
}

fn parse_view(path: &str, name: &str) -> Result<View> {
    Ok(match name {
        "spice" => View::Spice,
        "osdi" => View::Osdi,
        "svrnm" => View::SvRnm,
        "rtl" => View::Rtl,
        "veryl" => View::Veryl,
        _ => {
            return Err(format!(
                "unknown view {name:?} for {path:?}, expected spice, osdi, svrnm, rtl or veryl"
            )
            .into())
        }
    })
}

// Keep explicit fields until all ancestors are known. A flattened native
// IeCard cannot distinguish an omitted field from an explicit reset to a
// default value (including vsup=auto).
#[derive(Clone, Default)]
pub(crate) struct Overrides {
    pub span: Option<zams_vams::Span>,
    pub vsup: Option<Supply>,
    pub params: IeOverrides,
    pub module: Option<(PathBuf, LogicConnectModule)>,
    pub vlo: Option<f64>,
    pub vhi: Option<f64>,
}

impl Overrides {
    pub(crate) fn native_field(&mut self, field: &str, j: &mut Json<'_>) -> Result<()> {
        if field != "vsup" {
            return self.params.field(field, j);
        }
        self.vsup = Some(if j.rest().starts_with('"') {
            if j.string()? != "auto" {
                return Err("vsup requires auto or a positive voltage".into());
            }
            Supply::Auto
        } else {
            let volts = j.finite()?;
            if volts <= 0. {
                return Err("vsup requires auto or a positive voltage".into());
            }
            Supply::Volts(volts)
        });
        Ok(())
    }
}

// Keep ordinary cards in the Spectre reader. Consume statements with
// project/library references here, before IE inheritance is resolved.
fn amsd(mut config: Config, src: &str, tokens: &[zams_vams::Token], dir: &Path) -> Result<Config> {
    use crate::spectre::amsd::parse;
    let Some(end) = tokens.iter().position(|t| t.kind == TokenKind::RBrace) else {
        return parse(config, src, tokens);
    };
    if end < 2
        || tokens[1].kind != TokenKind::LBrace
        || tokens[2..end].iter().any(|t| t.kind == TokenKind::LBrace)
    {
        return parse(config, src, tokens);
    }
    let extended = |pair: &[zams_vams::Token]| {
        pair[1].kind == TokenKind::Eq
            && matches!(
                &src[pair[0].span.start..pair[0].span.end],
                "project"
                    | "top"
                    | "source"
                    | "connectmodule"
                    | "tr"
                    | "tf"
                    | "r_on"
                    | "r_off"
                    | "vlo"
                    | "vhi"
            )
    };
    if !tokens[2..end].windows(2).any(extended) {
        return parse(config, src, tokens);
    }
    let mut ordinary = tokens[..2].to_vec();
    for line in tokens[2..end].chunk_by(|a, b| a.span.line == b.span.line) {
        for statement in line.split_inclusive(|t| t.kind == TokenKind::Semi) {
            let body = if statement.last().unwrap().kind == TokenKind::Semi {
                &statement[..statement.len() - 1]
            } else {
                statement
            };
            if body.windows(2).any(extended) {
                crate::spectre::amsd::parse_statement(src, body, &mut config, Some(dir))
                    .map_err(|e| format!("amsd {}: {e}", body[0].span))?;
            } else {
                ordinary.extend_from_slice(statement);
            }
        }
    }
    ordinary.extend_from_slice(&tokens[end..]);
    parse(config, src, &ordinary)
}

fn amsd_scalar(key: &str, value: &str) -> Result<f64> {
    let unit = match key {
        "vsup" | "vss" | "vdd" | "vlo" | "vhi" | "vtlo" | "vthi" | "min_span_v" => "V",
        "tr" | "tf" | "tr_ps" | "trise_ps" | "tfall_ps" | "tx_ps" | "tx_x_ps" => "s",
        "r_on" | "r_off" | "rhi" | "rlo" | "rz" | "rout" => "Ohm",
        _ => "",
    };
    if ["Ohm", "Hz", "V", "A", "F", "H", "s"]
        .iter()
        .any(|&u| value.ends_with(u) && u != unit)
    {
        return Err(format!("unexpected unit in {value:?} for {key}").into());
    }
    crate::spectre::number(value)
}

// Lowering also uses Cross as a default for drivers and continuous
// comparisons. Only an explicit cross guard suppresses the initial sample.
fn has_cross_guard(stmt: &AnalogStmt) -> bool {
    match stmt {
        AnalogStmt::Block { stmts, .. } => stmts.iter().any(has_cross_guard),
        AnalogStmt::Event { event, .. } => matches!(event, AnalogEvent::Cross { .. }),
        _ => false,
    }
}

impl Overrides {
    pub(crate) fn library_fields(
        &mut self,
        mut fields: BTreeMap<&str, &str>,
        dir: &Path,
    ) -> Result<()> {
        match (fields.remove("source"), fields.remove("connectmodule")) {
            (None, None) => {}
            (Some(file), Some(name)) if !file.trim().is_empty() && !name.is_empty() => {
                let path = dir.join(file);
                let path = zams_api::clean_canonicalize(&path)
                    .map_err(|e| format!("{}: {e}", path.display()))?;
                if !path.is_file() {
                    return Err(format!("{}: expected a regular VAMS file", path.display()).into());
                }
                let text = crate::source_text::read_bounded_regular_string(
                    &path,
                    crate::source_text::MAX_CONFIG_BYTES,
                )
                .map_err(|e| format!("{}: {e}", path.display()))?;
                let ast = zams_vams::parse_vams(&text)
                    .map_err(|d| format!("{}: {}", path.display(), diagnostics(d)))?;
                // Fold declared overrides first, including any dependent defaults.
                let mut overrides = BTreeMap::new();
                let mut cross_guard = false;
                for item in &ast.items {
                    let zams_vams::TopItem::ConnectModule(cm) = item else {
                        continue;
                    };
                    if cm.name != name {
                        continue;
                    }
                    cross_guard = cm.analog_blocks.iter().any(|b| has_cross_guard(&b.body));
                    for p in &cm.params {
                        let key = p.name.as_str();
                        if key == "vsup" && fields.get(key) == Some(&"auto") {
                            continue;
                        }
                        if let Some(value) = fields.remove(key) {
                            let v = amsd_scalar(key, value)
                                .map_err(|e| format!("{name}.{key}: {e}"))?;
                            overrides.insert(p.name.clone(), v);
                        }
                    }
                }
                let model = ast
                    .logic_connectmodule(name, &overrides)
                    .map_err(|d| format!("{}: {d}", path.display()))?;
                let unsupported =
                    |reason: &str| format!("{}: connectmodule {name}: {reason}", path.display());
                if model.drive_ratios != [0., 1.] {
                    return Err(
                        unsupported("amsd IE requires full-rail drive_ratios [0, 1]").into(),
                    );
                }
                if fields.get("vsup") != Some(&"auto") {
                    check_fixed_supply(&model, None).map_err(unsupported)?;
                }
                if model.events.contains(&SenseEvent::Disabled) {
                    return Err(unsupported(
                        "amsd IE requires both falling and rising sense events",
                    )
                    .into());
                }
                if model.events.contains(&SenseEvent::Cross) && cross_guard {
                    return Err(unsupported(
                        "amsd IE cannot suppress the initial sample for cross events",
                    )
                    .into());
                }
                // At either trip voltage neither above guard fires. The IE
                // receiver would publish Low at vlo and High at vhi.
                if model.events == [SenseEvent::Above; 2] {
                    return Err(unsupported(
                        "amsd IE cannot represent strict above guards at equality with either threshold",
                    )
                    .into());
                }
                self.module = Some((path, model));
            }
            _ => return Err("expected source and connectmodule on IE card".into()),
        }
        for (alias, keys) in [
            ("r_on", &["rhi", "rlo"][..]),
            ("r_off", &["rz"]),
            ("vlo", &["low_ratio"]),
            ("vhi", &["high_ratio"]),
            ("tr", &["trise_ps"]),
            ("tf", &["tfall_ps"]),
        ] {
            if fields.contains_key(alias) && keys.iter().any(|key| fields.contains_key(key)) {
                return Err(format!("conflicting IE fields for {alias}").into());
            }
        }
        for (key, value) in fields {
            if key == "x_policy" || (key == "vsup" && value == "auto") {
                self.native_field(
                    key,
                    &mut Json::new(&zams_cli::quote_json(value), "amsd IE card"),
                )?;
                continue;
            }
            let v = amsd_scalar(key, value)?;
            let mut set = |field, number: f64| {
                self.native_field(field, &mut Json::new(&number.to_string(), "amsd IE card"))
            };
            match key {
                "vlo" => self.vlo = Some(v),
                "vhi" => self.vhi = Some(v),
                "r_on" => {
                    set("rhi", v)?;
                    set("rlo", v)?;
                }
                "r_off" => set("rz", v)?,
                "tr" => set("trise_ps", v * 1e12)?,
                "tf" => set("tfall_ps", v * 1e12)?,
                _ if key.ends_with("_ps") && value.ends_with('s') => set(key, v * 1e12)?,
                _ => set(key, v)?,
            }
        }
        Ok(())
    }
}

fn native(src: &str, dir: &Path) -> Result<Config> {
    let mut json = Json::new(src, "co-simulation config");
    let mut config = Config::default();
    json.object(|key, j| match key {
        "views" => j.object(|path, j| {
            if !j.rest().starts_with('{') {
                return bind(&mut config, path.into(), &j.string()?);
            }
            let (mut view, mut project, mut top) = (None, None, None);
            j.object(|field, j| match field {
                "view" => {
                    view = Some(j.string()?);
                    Ok(())
                }
                "project" => {
                    project = Some(j.string()?);
                    Ok(())
                }
                "top" => {
                    top = Some(j.string()?);
                    Ok(())
                }
                "fallback" => config.set_fallback(path, &j.string()?),
                _ => Err(format!("unknown view field {field} for {path}").into()),
            })?;
            bind_project(
                &mut config,
                path,
                view.as_deref()
                    .or(project.as_ref().map(|_| "veryl"))
                    .ok_or_else(|| format!("{path}: missing view"))?,
                project.as_deref(),
                top.as_deref(),
                dir,
            )
        }),
        "ie_cards" => j.object(|scope, j| {
            if scope != "*" {
                instance_path(scope)?;
            }
            let mut card = Overrides::default();
            j.object(|field, j| {
                card.native_field(field, j)
                    .map_err(|e| format!("{field}: {e}").into())
            })
            .map_err(|e| format!("IE card {scope:?}: {e}"))?;
            config.insert_ie(scope, card)
        }),
        _ => Err(format!("unknown co-simulation config field {key:?}").into()),
    })?;
    if !json.rest().is_empty() {
        return Err("trailing data after co-simulation config".into());
    }
    resolve(config)
}

pub(crate) fn same_ie_settings(a: Option<&Config>, b: Option<&Config>) -> bool {
    a.map(|c| (c.default_ie, &c.ie_cards)) == b.map(|c| (c.default_ie, &c.ie_cards))
}

// The card specifies nominal rails. A mapped pin can additionally name a
// local return. Adding its voltage to adjacent limits can round both to the
// trip voltage, where the inclusive high guard wins.
pub(crate) fn check_fixed_supply(
    model: &LogicConnectModule,
    local_return: Option<&str>,
) -> std::result::Result<(), &'static str> {
    if model.continuous.is_some_and(|cmp| !cmp.inclusive)
        && (model.vss != 0. || local_return.is_some_and(|ss| !super::is_spice_ground(ss)))
    {
        return Err("strict comparator equality requires a grounded local return (vss=0)");
    }
    if model.vss != 0. {
        return Err("fixed supply requires vss=0");
    }
    Ok(())
}

fn order_thresholds(model: &mut LogicConnectModule, supply: Supply, scope: &str) -> Result<()> {
    let vdd = match supply {
        Supply::Volts(span) => model.vss + span,
        Supply::Auto if model.continuous.is_some() => {
            return Err(
                format!("IE card {scope}: comparator equality requires a fixed vsup").into(),
            );
        }
        Supply::Auto => model.vsup,
    };
    // The receiver switches low at <= low and high at >= high. Keep
    // the trip point on the side that owns equality.
    if let Some(cmp) = model.continuous_at(vdd, model.vss) {
        // Adjacent ratios can round to the same voltage. Split in volts
        // and require both limits to survive conversion to supply ratios.
        let span = vdd - model.vss;
        let limits = if cmp.inclusive {
            [cmp.level.next_down(), cmp.level]
        } else {
            [cmp.level, cmp.level.next_up()]
        };
        let ratios = limits.map(|v| (v - model.vss) / span);
        if ratios[0] < 0. || ratios[1] > 1. || ratios.map(|r| model.vss + r * span) != limits {
            return Err(format!(
                "IE card {scope}: cannot represent comparator equality at {} V with ordered supply ratios",
                cmp.level
            ).into());
        }
        [model.low_ratio, model.high_ratio] = ratios;
    }
    Ok(())
}

pub(crate) fn resolve(mut config: Config) -> Result<Config> {
    // Resolve the global and root cards first, then parents before children
    // even when only one of them includes the root qualifier.
    config.default_ie = IeCard::default();
    config.ie_cards.clear();
    let mut cards: Vec<_> = config.overrides.iter().collect();
    cards.sort_by_key(|(scope, _)| match scope.as_str() {
        "*" => 0,
        s if s == config.root() => 1,
        s => 2 + config.relative(s).unwrap_or(s).matches('.').count(),
    });
    // IeCard stores ratios. Keep the original voltage of each absolute
    // threshold across scopes so a new supply can rebase it independently.
    let mut voltages: BTreeMap<&str, [Option<f64>; 2]> = BTreeMap::new();
    for (scope, fields) in cards {
        let (parent, mut base) = config.ie_with_scope(scope);
        let [mut vlo, mut vhi] = voltages.get(parent).copied().unwrap_or_default();
        if let Some((_, model)) = fields.module {
            [vlo, vhi] = [None, None];
            base.vsup = Supply::Volts(model.vsup);
            // The IE layer owns timing after binding. A descendant may
            // explicitly reset either edge to zero.
            base.params.rise = model.tr.unwrap_or(base.params.rise);
            base.params.fall = model.tf.unwrap_or(base.params.fall);
            base.params.model = model;
        }
        let vsup = fields.vsup.unwrap_or(base.vsup);
        // A descendant can replace an ancestor's live rails with a fixed supply.
        if matches!(vsup, Supply::Volts(_)) {
            check_fixed_supply(&base.params.model, None)
                .map_err(|e| format!("IE card {scope}: {e} (inherits from {parent})"))?;
        }
        order_thresholds(&mut base.params.model, vsup, scope)?;
        let mut params = fields.params.clone();
        let [low, high] = params.threshold_ratios();
        vlo = fields.vlo.or(vlo.filter(|_| low.is_none()));
        vhi = fields.vhi.or(vhi.filter(|_| high.is_none()));
        voltages.insert(scope.as_str(), [vlo, vhi]);
        if vlo.is_some() || vhi.is_some() {
            let model = &base.params.model;
            let rail = match vsup {
                Supply::Volts(v) => v + model.vss,
                Supply::Auto => {
                    return Err(format!(
                        "IE card {scope}: vlo and vhi require a fixed vsup. Use low_ratio and high_ratio for live rails"
                    )
                    .into());
                }
            };
            if rail <= model.vss {
                return Err(format!("IE card {scope}: require vsup above vss").into());
            }
            for (key, voltage) in [("low_ratio", vlo), ("high_ratio", vhi)] {
                if let Some(v) = voltage {
                    let ratio = (v - model.vss) / (rail - model.vss);
                    params.field(key, &mut Json::new(&ratio.to_string(), "amsd voltage"))?;
                }
            }
        }
        let mut card = IeCard {
            vsup,
            params: params.apply(base.params).map_err(|e| {
                let ancestor = config.overrides.get(parent).filter(|_| scope != parent);
                let location = fields
                    .span
                    .or_else(|| ancestor.and_then(|a| a.span))
                    .map_or_else(String::new, |span| format!("amsd {span}: "));
                let inherited =
                    ancestor.map_or_else(String::new, |_| format!(" (inherits from {parent})"));
                format!("{location}IE card {scope}: {e}{inherited}")
            })?,
        };
        // Explicit IE thresholds replace the comparator for descendant cards.
        let resolved = &mut card.params.model;
        if (resolved.low_ratio, resolved.high_ratio)
            != (base.params.model.low_ratio, base.params.model.high_ratio)
        {
            resolved.continuous = None;
        }
        if scope == "*" {
            config.default_ie = card;
        } else {
            config.ie_cards.insert(scope.clone(), card);
        }
    }
    Ok(config)
}

/// Keep project inputs with the selected adapters across hierarchy expansion.
pub(crate) type Swaps = Arc<Plan>;

// Selectors use dots only between components. Keep the original case while
// escaping literal dots and percent signs in netlist instance names.
pub(super) fn child_path(parent: &str, instance: &str) -> String {
    let part = zams_solve::escape_spice_name(instance);
    if parent.is_empty() {
        part.into_owned()
    } else {
        format!("{parent}.{part}")
    }
}

#[derive(Default, Debug)]
pub(crate) struct Plan {
    swaps: BTreeMap<String, String>,
    // Spectre keeps loading the layout for config inspection even when
    // execution is blocked. These calls must never expand their SPICE body.
    blocked: BTreeSet<String>,
    // Same relative instance keys as swaps. Adapter-only calls have no project.
    veryl: BTreeMap<String, VerylRunnerContract>,
    pub(crate) unavailable: Vec<String>,
    pub(crate) warnings: Vec<String>,
}

impl Plan {
    // Checkpoint identity must cover the selected projects, including when
    // the specialized Spectre hierarchy is discarded after lowering.
    pub(super) fn record_inputs(&self, inputs: &mut BTreeSet<PathBuf>) {
        let mut seen = BTreeSet::new();
        for contract in self.veryl.values() {
            let project = &contract.inputs;
            let manifest = &project.project.manifest_path;
            if seen.insert(manifest) {
                inputs.insert(manifest.clone());
                inputs.extend(project.sources.iter().cloned());
            }
        }
    }

    pub(super) fn selection(&self, path: &str) -> Selection<'_> {
        match self.swaps.get(path) {
            Some(name) => Selection::Adapter(name),
            None if self.blocked.contains(path) => Selection::Unavailable,
            None => Selection::Spice,
        }
    }

    pub(super) fn has_path_or_descendant(&self, path: &str) -> bool {
        self.swaps.keys().any(|key| {
            key == path
                || key
                    .strip_prefix(path)
                    .is_some_and(|rest| rest.starts_with('.'))
        })
    }

    pub(super) fn warn(&mut self) {
        for warning in self.warnings.drain(..) {
            let _ = writeln!(std::io::stderr(), "warning: {warning}");
        }
    }

    pub(crate) fn into_swaps(mut self) -> Option<Swaps> {
        self.warn();
        (!self.swaps.is_empty() || !self.blocked.is_empty()).then(|| Swaps::new(self))
    }

    pub(super) fn require_available(&self) -> Result<()> {
        if self.unavailable.is_empty() {
            Ok(())
        } else {
            Err(self.unavailable.join("\n").into())
        }
    }
}

fn suffix(view: View) -> Option<&'static str> {
    match view {
        View::Spice => None,
        View::Osdi => Some("osdi"),
        View::SvRnm => Some("svrnm"),
        View::Rtl => Some("rtl"),
        View::Veryl => Some("veryl"),
    }
}

pub(super) fn check_spice(config: &Config, lines: &[zams_solve::SpiceLine]) -> Result<Plan> {
    check_paths(config, &super::Block::read(&mut lines.iter(), None)?, false)
}

pub(crate) fn check_spectre(
    config: &Config,
    layout: &crate::spectre::sampling::Hierarchy,
) -> Result<Plan> {
    let root = super::Block::read(&mut layout.lines.iter(), None)?;
    check_paths(config, &root, true)
}

// Cache negative lookups as well. Different include directories may share
// a manifest, so inventory sources once per project per hierarchy walk.
#[derive(Default)]
struct VerylProjects {
    dirs: BTreeMap<PathBuf, Option<Arc<VerylCompilationPlan>>>,
    explicit: BTreeMap<PathBuf, Arc<VerylCompilationPlan>>,
    projects: BTreeMap<PathBuf, Arc<VerylCompilationPlan>>,
}

impl VerylProjects {
    fn elaborate(
        &mut self,
        line: &zams_solve::SpiceLine,
        master: &str,
        pins: &[String],
        ground_alias: Option<&str>,
        binding: Option<&VerylBinding>,
    ) -> Result<Option<VerylRunnerContract>> {
        let top = binding.and_then(|b| b.top.as_deref()).unwrap_or(master);
        let inputs = if let Some(path) = binding.and_then(|b| b.project.as_ref()) {
            if let Some(plan) = self.explicit.get(path) {
                plan.clone()
            } else {
                let plan = self.plan(VerylProject::open(path)?)?;
                self.explicit.insert(path.clone(), plan.clone());
                plan
            }
        } else if let Some(inputs) = self.resolve(line)? {
            inputs
        } else if binding.is_some() {
            return Err(format!("no Veryl.toml found for Veryl module {top}").into());
        } else {
            return Ok(None);
        };
        // The runner binds the public terminal names, even when SPICE
        // needs a private name to distinguish a Spectre GND pin from 0.
        let mut pins = std::borrow::Cow::Borrowed(pins);
        if let Some(i) = ground_alias.and_then(|alias| pins.iter().position(|pin| pin == alias)) {
            pins.to_mut()[i] = "gnd".into();
        }
        Ok(Some(if binding.is_some() {
            inputs.elaborate_native(top, &pins)?
        } else {
            inputs.elaborate(top, &pins)?
        }))
    }

    fn resolve(
        &mut self,
        line: &zams_solve::SpiceLine,
    ) -> Result<Option<Arc<VerylCompilationPlan>>> {
        let Some(dir) = line.source.as_ref().and_then(|s| s.file.parent()) else {
            return Ok(None);
        };
        let dir = if dir.as_os_str().is_empty() {
            Path::new(".")
        } else {
            dir
        };
        if let Some(found) = self.dirs.get(dir) {
            return Ok(found.clone());
        }
        let found = VerylProject::discover(dir)?
            .map(|project| self.plan(project))
            .transpose()?;
        self.dirs.insert(dir.to_owned(), found.clone());
        Ok(found)
    }

    fn plan(&mut self, project: VerylProject) -> Result<Arc<VerylCompilationPlan>> {
        Ok(match self.projects.entry(project.manifest_path.clone()) {
            Entry::Occupied(entry) => entry.get().clone(),
            Entry::Vacant(entry) => {
                let plan = project
                    .compilation_plan()
                    .map_err(|e| format!("{}: {e}", entry.key().display()))?;
                entry.insert(Arc::new(plan)).clone()
            }
        })
    }
}

// A static hierarchy can be checked once. Guarded SPICE calls instead feed
// the same resolver as each selected block is expanded at a point.
#[derive(Default)]
pub(super) struct Resolver {
    missing: BTreeMap<String, String>,
    // Key by actual call path, since two calls of the same master may
    // inherit different search orders, even after selecting an adapter.
    lists: BTreeMap<String, Vec<View>>,
    // A shared config can match one island and miss a child in another.
    // Keep the enclosing call site for paths that require descent.
    parents: BTreeMap<String, Option<zams_solve::SourceLine>>,
    projects: VerylProjects,
    plan: Plan,
}

struct Request<'a> {
    config: &'a Config,
    prefix: &'a str,
    path: String,
}

// An unavailable strict view has no body. Walking the original SPICE
// dependencies would let unrelated errors mask the missing implementation.
pub(super) enum Selection<'a> {
    Spice,
    Adapter(&'a str),
    Unavailable,
}

fn enclosing_list<'a>(
    lists: &'a BTreeMap<String, Vec<View>>,
    mut prefix: &str,
) -> Option<&'a [View]> {
    while !lists.is_empty() && !prefix.is_empty() {
        prefix = prefix.rsplit_once('.').map_or("", |(parent, _)| parent);
        if let Some(list) = lists.get(prefix) {
            return Some(list);
        }
    }
    None
}

impl Resolver {
    pub(super) fn new(config: &Config) -> Result<Self> {
        // Keep the sparse walk for exact paths. Broad rules require visiting all
        // reachable calls, including descendants of a selected implementation.
        let mut missing = BTreeMap::new();
        for path in config
            .ie_cards
            .keys()
            .chain(config.views.keys())
            .chain(config.instance_lists.keys())
        {
            if path == config.root() {
                let view = match config.instance_lists.get(path) {
                    Some(list) => *list.first().ok_or("empty liblist")?,
                    None => config.view_for(path),
                };
                if let Some(view) = suffix(view) {
                    return Err(format!(
                        "{path}: {view} requires a subcircuit instance, not the design root"
                    )
                    .into());
                }
                continue;
            }
            let relative = config.relative(path).unwrap_or(path);
            if relative.split('.').nth(super::MAX_INSTANCE_DEPTH).is_some() {
                return Err(super::instance_depth_error().into());
            }
            missing.insert(relative.to_owned(), path.clone());
        }
        Ok(Self {
            missing,
            lists: config
                .instance_lists
                .get(config.root())
                .map(|list| (String::new(), list.clone()))
                .into_iter()
                .collect(),
            ..Default::default()
        })
    }

    fn request<'a>(&mut self, config: &'a Config, prefix: &'a str) -> Option<Request<'a>> {
        let request = self.missing.remove(prefix);
        // Store only full selectors. Copying every prefix and its full
        // selector up front takes quadratic space for a single deep path.
        // All descendants form one consecutive range beginning at "prefix.".
        if !self.missing.is_empty()
            && self
                .missing
                .range(format!("{prefix}.")..)
                .next()
                .is_some_and(|(key, _)| {
                    key.strip_prefix(prefix).is_some_and(|s| s.starts_with('.'))
                })
        {
            self.parents.insert(prefix.to_owned(), None);
        } else if request.is_none()
            && !config.searches_cells()
            && enclosing_list(&self.lists, prefix).is_none()
        {
            return None;
        }
        let path = request.unwrap_or_else(|| format!("{}.{prefix}", config.root()));
        Some(Request {
            config,
            prefix,
            path,
        })
    }

    pub(super) fn active_adapter(
        &mut self,
        config: &Config,
        prefix: &str,
        line: &zams_solve::SpiceLine,
        master: &str,
        pins: usize,
        owner: &super::Block<'_>,
    ) -> Result<Selection<'_>> {
        let Some(request) = self.request(config, prefix) else {
            return Ok(Selection::Spice);
        };
        self.select(request, line, master, pins, owner)
    }

    fn select(
        &mut self,
        request: Request<'_>,
        line: &zams_solve::SpiceLine,
        master: &str,
        pins: usize,
        owner: &super::Block<'_>,
    ) -> Result<Selection<'_>> {
        let Request {
            config,
            prefix,
            path,
        } = request;
        if let Some(origin) = self.parents.get_mut(prefix) {
            origin.clone_from(&line.source);
        }
        let path = path.as_str();
        let child = &owner.children[master];
        let choices = if let Some(view) = config.views.get(path) {
            std::slice::from_ref(view)
        } else if let Some(list) = config.instance_lists.get(path) {
            self.lists.insert(prefix.to_owned(), list.clone());
            list.as_slice()
        } else if let Some(cell) = config.cells.get(master) {
            if cell.inherit {
                self.lists.insert(prefix.to_owned(), cell.views.clone());
            }
            cell.views.as_slice()
        } else {
            enclosing_list(&self.lists, prefix).unwrap_or(&config.default_list)
        };
        for (i, &choice) in choices.iter().enumerate() {
            let Some(view) = suffix(choice) else { break };
            child
                .check_port_count(path, master, pins)
                .map_err(|e| super::located(line, e))?;
            let target = format!("{master}__{view}");
            if let Some(adapter) = owner.children.get(&target) {
                if adapter.ports != child.ports {
                    let message = format!(
                        "{path}: {view} view {target} pin mismatch: expected {:?}, got {:?}",
                        child.ports, adapter.ports
                    );
                    return Err(super::located(line, message).into());
                }
                if choice == View::Veryl {
                    if let Some(contract) = self
                        .projects
                        .elaborate(
                            line,
                            master,
                            &child.ports,
                            config.ground_alias.as_deref(),
                            config.veryl.get(path).or(config.default_project.as_ref()),
                        )
                        .map_err(|e| {
                            super::located(line, format!("{path}: veryl view {target}: {e}"))
                        })?
                    {
                        self.plan.veryl.insert(prefix.to_owned(), contract);
                    }
                }
                let name = self.plan.swaps.entry(prefix.to_owned()).or_insert(target);
                return Ok(Selection::Adapter(name));
            }
            if i + 1 == choices.len() {
                let reason = if choices.len() == 1 {
                    format!("{path}: {view} view unavailable for {master}: missing sibling subcircuit {target}")
                } else {
                    let targets = choices
                        .iter()
                        .filter_map(|&v| suffix(v))
                        .map(|v| format!("{master}__{v}"))
                        .collect::<Vec<_>>();
                    format!(
                        "{path}: liblist exhausted for {master}: missing sibling subcircuits {}",
                        targets.join(", ")
                    )
                };
                if config.fallback.contains(path) {
                    self.plan.warnings.push(super::located(
                        line,
                        format!("{reason}; falling back to spice"),
                    ));
                } else {
                    self.plan.blocked.insert(prefix.to_owned());
                    self.plan.unavailable.push(super::located(
                        line,
                        format!("{reason}; no implicit spice fallback"),
                    ));
                    return Ok(Selection::Unavailable);
                }
            }
        }
        Ok(Selection::Spice)
    }

    pub(super) fn finish(self) -> Result<Plan> {
        if let Some((prefix, path)) = self.missing.first_key_value() {
            // A missing parent implementation also hides all its descendants.
            self.plan.require_available()?;
            let mut part = prefix.as_str();
            let origin = loop {
                let Some((parent, child)) = part.rsplit_once('.') else {
                    break None;
                };
                if let Some(site) = self.parents.get(parent) {
                    part = child;
                    break site.as_ref();
                }
                part = parent;
            };
            let message = format!(
                "unmatched instance path {path:?} at {part:?}, instance names are case-sensitive"
            );
            return Err(super::located_at(origin, message).into());
        }
        Ok(self.plan)
    }
}

pub(super) fn check_paths(config: &Config, root: &super::Block<'_>, spectre: bool) -> Result<Plan> {
    use super::{parse_header, split, Block};

    let mut resolver = Resolver::new(config)?;
    let mut pending = vec![(String::new(), vec![root], 0)];
    let mut active = Vec::new();
    let mut instances = 0;
    while let Some((parent, frames, depth)) = pending.pop() {
        let mut seen = BTreeMap::new();
        let block = *frames.last().unwrap();
        // Lexical frames lose callers on sibling calls. Keep the actual
        // selected definitions on the depth-first path for cycle detection.
        active.truncate(depth);
        active.push(block);
        let merged;
        let lines = if block.changes.is_empty() {
            &block.lines
        } else {
            merged = Block::merge(block.lines.clone(), block.changes.clone());
            &merged
        };
        for &line in lines {
            let (cmd, args) = split(&line.text);
            // Spectre adds one synthetic x, including on mixed SPICE calls.
            let part = if spectre {
                let Some(name) = cmd.strip_prefix('x') else {
                    continue;
                };
                name
            } else if cmd.starts_with(['x', 'X']) {
                cmd
            } else {
                continue;
            };
            let prefix = child_path(&parent, part);
            if let Some(first) = seen.get(part) {
                let mut message = format!("ambiguous instance path {prefix:?} at {part:?}");
                if let Some(origin) = first {
                    message.push_str(&format!(", first call at {origin}"));
                }
                return Err(super::located(line, message).into());
            }
            let Some(request) = resolver.request(config, &prefix) else {
                continue;
            };
            seen.insert(part, line.source.as_ref());
            let path = &request.path;
            if depth >= super::MAX_INSTANCE_DEPTH {
                return Err(super::located(
                    line,
                    format!("{path}: {}", super::instance_depth_error()),
                )
                .into());
            }
            let args = if spectre {
                args.strip_prefix(".spectre_call ")
                    .map_or(args, |a| split(a).1)
            } else {
                args
            };
            let (mut pins, _) = parse_header(args, str::to_ascii_lowercase, false)
                .map_err(|e| super::located(line, format!("{path}: {e}")))?;
            let master = pins
                .pop()
                .ok_or_else(|| super::located(line, format!("{path}: missing subcircuit name")))?;
            let (index, child) = frames
                .iter()
                .enumerate()
                .rev()
                .find_map(|(i, frame)| frame.children.get(&master).map(|b| (i, b.as_ref())))
                .ok_or_else(|| {
                    super::located(line, format!("{path}: unknown subcircuit {master:?}"))
                })?;
            let selected =
                match resolver.select(request, line, &master, pins.len(), frames[index])? {
                    Selection::Spice => child,
                    Selection::Adapter(name) => frames[index].children[name].as_ref(),
                    Selection::Unavailable => continue,
                };
            if let Some(start) = active.iter().position(|&b| std::ptr::eq(b, selected)) {
                let names = active[start..].iter().map(|b| b.name.as_str());
                let reason = super::subcircuits::cycle(names, &selected.name);
                return Err(super::located(line, format!("{prefix}: {reason}")).into());
            }
            if config.searches_cells()
                || resolver.parents.contains_key(&prefix)
                || resolver.lists.contains_key(&prefix)
                || enclosing_list(&resolver.lists, &prefix).is_some()
            {
                instances += 1;
                if instances > super::MAX_INSTANCES {
                    return Err(super::located(
                        line,
                        format!("{prefix}: {}", super::instance_limit_error()),
                    )
                    .into());
                }
                // Siblings see their declaring scope, not the caller's private definitions.
                let mut next = frames[..=index].to_vec();
                next.push(selected);
                pending.push((prefix, next, depth + 1));
            }
        }
    }
    resolver.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_solve::SpiceLine;

    fn spice(src: &str) -> Vec<SpiceLine> {
        src.lines()
            .map(|text| SpiceLine {
                text: text.into(),
                source: None,
            })
            .collect()
    }

    fn resistances(cards: &crate::cards::Cards) -> Result<BTreeMap<String, f64>> {
        let deck = crate::front::Template::new(cards, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        deck.elements()
            .iter()
            .filter(|e| e.kind == 'r')
            .map(|e| Ok((e.nodes[0].clone(), crate::expr::scalar(&e.args[0])?)))
            .collect()
    }

    #[test]
    fn exponential_trees_with_view_bindings_are_rejected() -> Result<()> {
        let mut src = String::from(".subckt c0 p\nR1 p 0 10\n.ends\n");
        for i in 1..=30 {
            let c = i - 1;
            src += &format!(".subckt c{i} p\nX1 p c{c}\nX2 p c{c}\n.ends\n");
        }
        let cards = crate::cards::Cards {
            lines: spice(&(src + "X0 a c30")),
            cosim_config: Some(parse(
                "config c; design chip; cell c0 liblist rtl spice; endconfig",
            )?),
            ..Default::default()
        };
        let walk = check_spice(cards.cosim_config.as_ref().unwrap(), &cards.lines);
        for error in [walk.err().unwrap(), resistances(&cards).unwrap_err()] {
            assert!(
                error.to_string().contains("expansion limit of 1048576"),
                "{error}"
            );
        }
        Ok(())
    }

    #[test]
    fn ieee_descendants_inherit_only_liblist_rules() -> Result<()> {
        let mut cards = crate::cards::Cards {
            lines: spice(
                ".subckt leaf p
R1 p 0 10
.ends
.subckt leaf__osdi p
R1 p 0 30
.ends
.subckt middle p
Xu p leaf
.ends
.subckt stage p
Xm p middle
.ends
Xa a stage
Xb b stage",
            ),
            ..Default::default()
        };
        for (rules, a, b) in [
            ("instance top.Xa liblist osdi spice;", 30., 10.),
            (
                "default liblist spice; cell stage liblist osdi spice;",
                30.,
                30.,
            ),
            (
                "cell stage liblist osdi spice; instance top.Xa.Xm liblist spice;",
                10.,
                30.,
            ),
            (
                "cell stage liblist osdi spice; cell middle use spice;",
                30.,
                30.,
            ),
            (
                "cell stage liblist osdi spice; cell leaf use spice;",
                10.,
                10.,
            ),
        ] {
            cards.cosim_config = Some(parse(&format!(
                "config c; design work.top; {rules} endconfig"
            ))?);
            assert_eq!(
                resistances(&cards)?,
                BTreeMap::from([("a".into(), a), ("b".into(), b)]),
                "{rules}"
            );
        }
        Ok(())
    }

    #[test]
    fn ieee_liblist_search_stays_in_the_masters_declaring_scope() -> Result<()> {
        let cards = crate::cards::Cards {
            lines: spice(
                ".subckt leaf p
R1 p 0 10
.ends
.subckt leaf__rtl p
R1 p 0 20
.ends
.subckt stage p
.subckt leaf p
R1 p 0 30
.ends
.subckt leaf__osdi p
R1 p 0 40
.ends
Xu p leaf
.ends
Xa a stage
Xb b leaf
Xc c leaf",
            ),
            cosim_config: Some(parse(
                "config c; design chip;
                cell leaf liblist rtl osdi spice;
                instance chip.Xc liblist osdi spice rtl;
                endconfig",
            )?),
            ..Default::default()
        };
        // The local leaf has no local RTL adapter. Xc stops at spice before RTL.
        assert_eq!(
            resistances(&cards)?,
            BTreeMap::from([("a".into(), 40.), ("b".into(), 20.), ("c".into(), 10.)])
        );
        Ok(())
    }

    #[test]
    fn amsd_fallback_is_local_to_one_call_of_a_shared_master() -> Result<()> {
        let lines = spice(".subckt leaf p\n.ends\nXa a leaf\nXb b leaf");
        let cfg = parse(
            "amsd { config inst=Xa view=rtl fallback=spice;
                     config inst=Xb view=rtl }",
        )?;
        let plan = check_spice(&cfg, &lines)?;
        assert_eq!(plan.warnings.len(), 1);
        assert!(plan.warnings[0].contains("Xa: rtl view unavailable"));
        assert_eq!(plan.unavailable.len(), 1);
        let err = plan.require_available().unwrap_err().to_string();
        assert!(err.contains("Xb: rtl view unavailable"), "{err}");
        assert!(!err.contains("Xa"), "{err}");
        Ok(())
    }

    #[test]
    fn indexed_calls_match_exactly_in_static_and_guarded_hierarchies() -> Result<()> {
        let src = ".subckt tap p
R1 p 0 10
.ends
.subckt tap__rtl p
R1 p 0 20
.ends
.subckt lane p q
Xtap[03] p tap
Xtap[3] q tap
.ends
Xlane[1][0] a b lane
Xlane[1][1] c d lane";
        for config in [
            "amsd { config inst=Xlane[1][0].Xtap[03] view=rtl
                    config inst=top.Xlane[1][1].Xtap[3] view=osdi fallback=spice
                    ie scope=top.Xlane[1][0] rhi=75 }",
            "config c; design lib.Chip;
             instance Chip.Xlane[1][0].Xtap[03] use work.rtl;
             instance Chip.Xlane[1][1].Xtap[3] liblist osdi spice;
             endconfig",
            r#"{"views":{"Xlane[1][0].Xtap[03]":"rtl",
                         "Xlane[1][1].Xtap[3]":{"view":"osdi","fallback":"spice"}}}"#,
        ] {
            let cfg = parse(config)?;
            if config.starts_with("amsd") {
                assert_eq!(cfg.ie_for("Xlane[1][0].Xtap[03]").params.model.rhi, 75.);
                assert_eq!(cfg.ie_for("Xlane[1][1]"), cfg.default_ie);
            }
            for lines in [
                spice(src),
                spice(&src.replace("Xtap[03] p tap", ".if 1\nXtap[03] p tap\n.endif")),
            ] {
                let cards = crate::cards::Cards {
                    lines,
                    cosim_config: Some(cfg.clone()),
                    ..Default::default()
                };
                assert_eq!(
                    resistances(&cards)?,
                    BTreeMap::from([
                        ("a".into(), 20.),
                        ("b".into(), 10.),
                        ("c".into(), 10.),
                        ("d".into(), 10.)
                    ])
                );
            }
        }
        Ok(())
    }

    #[test]
    fn indexed_fallback_still_requires_an_exact_call() -> Result<()> {
        for invalid in ["X[]", "X[1:0]", "X[-1]", "X[1]tail", "X[1][a]", "X[1"] {
            let err = parse(&format!("amsd {{ config inst={invalid} view=rtl }}"))
                .unwrap_err()
                .to_string();
            assert!(err.contains("invalid instance path"), "{err}");
        }
        let cfg = parse("amsd { config inst=X[1] view=rtl fallback=spice }")?;
        let lines = spice(".subckt tap p\n.ends\nX[10] a tap");
        let err = check_spice(&cfg, &lines).unwrap_err().to_string();
        assert!(err.contains("unmatched instance path \"X[1]\""), "{err}");
        Ok(())
    }

    #[test]
    fn ieee_instance_over_cell_over_default_in_either_order() -> Result<()> {
        let lines = spice(
            ".subckt leaf p
R1 p 0 10
.ends
.subckt leaf__rtl p
R1 p 0 20
.ends
.subckt leaf__osdi p
R1 p 0 30
.ends
.subckt other p
R1 p 0 40
.ends
.subckt other__rtl p
R1 p 0 50
.ends
.subckt stage p
Xu p leaf
.ends
Xa a stage
Xb b stage
Xc c LEAF
Xd d other",
        );
        let mut rules = [
            "default liblist svrnm rtl spice;",
            "cell work.leaf liblist osdi rtl;",
            "instance chip.Xa.Xu use spice;",
            "instance chip.Xc liblist svrnm rtl osdi;",
        ];
        for _ in 0..2 {
            let cards = crate::cards::Cards {
                lines: lines.clone(),
                cosim_config: Some(parse(&format!(
                    "config c; design work.chip; {} endconfig",
                    rules.join(" ")
                ))?),
                ..Default::default()
            };
            assert_eq!(
                resistances(&cards)?,
                BTreeMap::from([
                    ("a".into(), 10.),
                    ("b".into(), 30.),
                    ("c".into(), 20.),
                    ("d".into(), 50.)
                ])
            );
            rules.reverse();
        }
        Ok(())
    }

    #[test]
    fn ieee_spectre_cell_rules_follow_replaced_parent() -> Result<()> {
        let src = "simulator lang=spectre
subckt leaf (p)
R1 (p 0) resistor r=1
ends leaf
subckt leaf__rtl (p)
R1 (p 0) resistor r=42
ends leaf__rtl
subckt stage (p)
R2 (p 0) resistor r=2
ends stage
subckt stage__osdi (p)
u (p) leaf
ends stage__osdi
inst (a) stage
";
        let mut cards = crate::cards::Cards {
            cosim_config: Some(parse(
                "config c; design chip;
                cell stage use work.osdi; default liblist rtl spice; endconfig",
            )?),
            ..Default::default()
        };
        crate::spectre::Template::read(src, Path::new("views.scs"), Path::new("."), &mut cards)?;
        assert_eq!(resistances(&cards)?, BTreeMap::from([("a".into(), 42.)]));
        Ok(())
    }

    #[test]
    fn ieee_binding_diagnostics_keep_selector_and_location() -> Result<()> {
        for (rule, expected) in [
            (
                "cell leaf use bad;",
                "unknown view \"bad\" for \"leaf\", expected spice, osdi, svrnm, rtl or veryl",
            ),
            ("default liblist rtl bad;", "unknown view"),
            ("cell other.leaf use rtl;", "unknown library"),
            (
                "cell leaf use rtl; cell work.LEAF use spice;",
                "duplicate cell",
            ),
        ] {
            let err = parse(&format!("config c; design work.t;\n{rule} endconfig"))
                .unwrap_err()
                .to_string();
            assert!(err.contains("2:") && err.contains(expected), "{err}");
        }
        let lines = spice(".subckt leaf p q\n.ends\nX1 a b leaf");
        let cfg = parse(
            "config c; design t; default liblist spice;
            cell leaf use spice; instance t.X1 liblist osdi rtl; endconfig",
        )?;
        let err = check_spice(&cfg, &lines)?
            .require_available()
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("t.X1")
                && err.contains("leaf__osdi, leaf__rtl")
                && err.contains("no implicit spice fallback"),
            "{err}"
        );
        let mut invalid = lines;
        invalid.extend(spice(".subckt leaf__rtl q p\n.ends"));
        let cfg = parse("config c; design t; cell leaf liblist rtl spice; endconfig")?;
        let err = check_spice(&cfg, &invalid).unwrap_err().to_string();
        assert!(
            err.contains("t.X1") && err.contains("pin mismatch"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn binding_errors_identify_the_call_site_and_instance() -> Result<()> {
        let cfg = parse("amsd { config inst=top.X1 view=rtl }")?;
        for (call, reason) in [
            ("X1", "top.X1: missing subcircuit name"),
            ("X1 a absent", "top.X1: unknown subcircuit \"absent\""),
            (
                "X1 a leaf\nX1 b leaf",
                "ambiguous instance path \"X1\" at \"X1\", first call at calls.sp:16",
            ),
        ] {
            let mut lines = spice(&format!(".subckt leaf p\n.ends\n{call}"));
            for (i, line) in lines.iter_mut().rev().enumerate() {
                line.source = Some(zams_solve::SourceLine {
                    file: Path::new("calls.sp").to_owned().into(),
                    line: 17 - i,
                });
            }
            let err = check_spice(&cfg, &lines).unwrap_err().to_string();
            assert!(err.contains("calls.sp:17") && err.contains(reason), "{err}");
        }
        let err = check_spice(&cfg, &spice("x1 a leaf"))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("top.X1") && err.contains("case-sensitive"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn alter_views_follow_each_replacement_master() -> Result<()> {
        let src = format!(
            "{VIEW_MASTERS}X1 a first
.alter
X1 a second
.alter"
        );
        let mut cards = crate::cards::Cards {
            lines: spice(&src),
            cosim_config: Some(parse(r#"{"views":{"X1":"rtl"}}"#)?),
            ..Default::default()
        };
        let template = crate::front::Template::new(&cards, 0)?;
        for (epoch, expected) in [10., 20., 10.].into_iter().enumerate() {
            let deck = template.elaborate(epoch, &mut BTreeSet::new())?.0;
            assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, expected);
        }
        cards.lines = spice(&src.replace("second__rtl", "other"));
        let err = resistances(&cards).unwrap_err().to_string();
        assert!(
            err.contains("missing sibling subcircuit second__rtl"),
            "{err}"
        );
        Ok(())
    }

    const VIEW_MASTERS: &str = ".subckt first p
R1 p 0 1
.ends
.subckt first__rtl p
R1 p 0 10
.ends
.subckt second p
R1 p 0 2
.ends
.subckt second__rtl p
R1 p 0 20
.ends
";

    #[test]
    fn inactive_alter_replacement_keeps_active_master_view() -> Result<()> {
        let mut cards = crate::cards::Cards {
            lines: spice(&format!(
                "{VIEW_MASTERS}X1 a first
.alter
.if 0
X1 a second
.endif"
            )),
            cosim_config: Some(parse(r#"{"views":{"X1":"rtl"}}"#)?),
            ..Default::default()
        };
        let template = crate::front::Template::new(&cards, 0)?;
        for epoch in 0..2 {
            let deck = template.elaborate(epoch, &mut BTreeSet::new())?.0;
            assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, 10.);
        }
        cards.lines = spice(&format!(
            "{VIEW_MASTERS}.step param pick list 0 1
X1 a first
.alter
.if pick
X1 a second
.endif"
        ));
        let template = crate::front::Template::new(&cards, 0)?;
        for (point, expected) in [10., 10., 10., 20.].into_iter().enumerate() {
            let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
            assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, expected);
        }
        Ok(())
    }

    #[test]
    fn guarded_nested_views_follow_each_instances_parameters() -> Result<()> {
        let src = format!(
            "{VIEW_MASTERS}.subckt stage p pick=0
.if pick
X1 p second
.else
X1 p first
.endif
.ends
Xa a stage pick=0
Xb b stage pick=1"
        );
        let mut cards = crate::cards::Cards {
            lines: spice(&src),
            cosim_config: Some(parse(r#"{"views":{"Xa.X1":"rtl","top.Xb.X1":"rtl"}}"#)?),
            ..Default::default()
        };
        assert_eq!(
            resistances(&cards)?,
            BTreeMap::from([("a".into(), 10.), ("b".into(), 20.)])
        );
        let missing = src.replace("second__rtl", "other");
        cards.lines = spice(&missing.replace("pick=1", "pick=0"));
        assert_eq!(resistances(&cards)?["b"], 10.);
        cards.lines = spice(&missing);
        let err = resistances(&cards).unwrap_err().to_string();
        assert!(
            err.contains("top.Xb.X1") && err.contains("second__rtl"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn dotted_instance_does_not_consume_or_inherit_nested_view() -> Result<()> {
        let src = ".subckt leaf p
R1 p 0 10
.ends
.subckt leaf__rtl p
R1 p 0 20
.ends
.subckt stage p
X2 p leaf
.ends
X1.X2 literal leaf
X1 nested stage";
        let mut cards = crate::cards::Cards {
            lines: spice(src),
            cosim_config: Some(parse(r#"{"views":{"X1.X2":"rtl"}}"#)?),
            ..Default::default()
        };
        assert_eq!(
            resistances(&cards)?,
            BTreeMap::from([("literal".into(), 10.), ("nested".into(), 20.)])
        );
        cards.lines = spice(&src.replace("X2 p leaf", "X3 p leaf"));
        let err = resistances(&cards).unwrap_err().to_string();
        assert!(err.contains("unmatched instance path \"X1.X2\""), "{err}");
        Ok(())
    }

    #[test]
    fn nested_swaps_are_per_call_even_when_parent_is_shared() -> Result<()> {
        let lines = spice(
            ".subckt leaf p
R1 p 0 10
.ends
.subckt leaf__osdi p
R1 p 0 20
.ends
.subckt leaf__svrnm p
R1 p 0 30
.ends
.subckt leaf__rtl p
R1 p 0 40
.ends
.subckt stage q
Xinner q leaf
.ends
Xa a stage
Xb b stage
Xc c stage
Xd d stage
Xe e stage",
        );
        let cards = crate::cards::Cards {
            lines,
            cosim_config: Some(parse(
                r#"{"views":{"top.Xa.Xinner":"spice","Xb.Xinner":"osdi",
                "Xc.Xinner":"svrnm","top.Xd.Xinner":"rtl"}}"#,
            )?),
            ..Default::default()
        };
        assert_eq!(
            resistances(&cards)?,
            BTreeMap::from([
                ("a".into(), 10.),
                ("b".into(), 20.),
                ("c".into(), 30.),
                ("d".into(), 40.),
                ("e".into(), 10.)
            ])
        );
        Ok(())
    }

    #[test]
    fn spectre_swaps_follow_the_selected_parent_and_keep_call_parameters() -> Result<()> {
        let src = "simulator lang=spectre
subckt leaf (p)
parameters val=10
R1 (p 0) resistor r=10
ends leaf
subckt leaf__rtl (p)
parameters val=20
R1 (p 0) resistor r=val
ends leaf__rtl
subckt stage (q)
R2 (q 0) resistor r=1
ends stage
subckt stage__svrnm (q)
u (q) leaf val=42
ends stage__svrnm
inst (a) stage
other (b) stage
amsd { config inst=inst.u view=rtl; config inst=top.inst view=svrnm }
";
        let mut cards = crate::cards::Cards::default();
        crate::spectre::Template::read(src, Path::new("swap.scs"), Path::new("."), &mut cards)?;
        assert_eq!(
            resistances(&cards)?,
            BTreeMap::from([("a".into(), 42.), ("b".into(), 1.)])
        );
        Ok(())
    }

    #[test]
    fn replacing_a_cell_skips_its_unavailable_spice_dependencies() -> Result<()> {
        let cards = crate::cards::Cards {
            lines: spice(
                ".subckt cell p
Xmissing p unavailable
.ends
.subckt cell__rtl p
R1 p 0 15
.ends
X1 a cell",
            ),
            cosim_config: Some(parse(
                "config c; design chip; instance chip.X1 use work.rtl; endconfig",
            )?),
            ..Default::default()
        };
        assert_eq!(resistances(&cards)?, BTreeMap::from([("a".into(), 15.)]));
        Ok(())
    }

    #[test]
    fn veryl_compilation_inputs_follow_selected_instances() -> Result<()> {
        use std::fs;
        let root = std::env::temp_dir().join(format!("zams-veryl-bindings-{}", std::process::id()));
        fs::create_dir(&root)?;
        let root = zams_api::clean_canonicalize(&root)?;
        fs::create_dir(root.join("decks"))?;
        fs::write(
            root.join("Veryl.toml"),
            "[project]\nname='ctrl'\nversion='0.6.1'",
        )?;
        fs::write(
            root.join("ctrl.veryl"),
            "pub module Cell (P: input logic,) {}",
        )?;
        let mut lines = spice(
            "Xb p cell\nXa p cell\nXc p cell\n.subckt cell p\n.ends\n.subckt cell__veryl p\n.ends",
        );
        for (index, file) in ["one.sp", "decks/two.sp", "one.sp"].iter().enumerate() {
            lines[index].source = Some(zams_solve::SourceLine {
                file: root.join(file).into(),
                line: index + 1,
            });
        }
        let config = parse("config c; design top; instance top.Xc use work.spice; default liblist veryl; endconfig")?;
        let plan = check_spice(&config, &lines)?.into_swaps().unwrap();
        assert_eq!(plan.veryl.len(), 2);
        assert!(Arc::ptr_eq(
            &plan.veryl["Xa"].inputs,
            &plan.veryl["Xb"].inputs
        ));
        assert_eq!(plan.veryl["Xa"].inputs.project.manifest.name, "ctrl");
        assert_eq!(plan.veryl["Xa"].inputs.sources, [root.join("ctrl.veryl")]);
        let top = plan.veryl["Xa"].top.as_ref().unwrap();
        assert_eq!(top.name, "Cell");
        assert_eq!(top.ports[0].name, "P");
        assert!(Arc::ptr_eq(top, plan.veryl["Xb"].top.as_ref().unwrap()));
        assert!(!plan.swaps.contains_key("Xc"));
        fs::remove_dir_all(root)?;
        Ok(())
    }

    #[test]
    fn veryl_project_validation_follows_selected_view_in_both_frontends() -> Result<()> {
        use crate::cards::Cards;
        use std::fs;
        let root = std::env::temp_dir().join(format!("zams-veryl-views-{}", std::process::id()));
        fs::create_dir(&root)?;
        let root = zams_api::clean_canonicalize(&root)?;
        let dir = root.join("decks");
        fs::create_dir(&dir)?;
        let manifest = root.join("Veryl.toml");
        let spice = dir.join("controller.sp");
        let spectre = dir.join("controller.scs");
        fs::write(
            &spice,
            "controller
.subckt cell p
R1 p 0 1
.ends
.subckt cell__veryl p
R1 p 0 42
.ends
X1 a cell
.end",
        )?;
        fs::write(
            &spectre,
            r#"simulator lang=spectre
subckt cell (p)
R1 (p 0) resistor r=1
ends cell
subckt cell__veryl (p)
R1 (p 0) resistor r=42
ends cell__veryl
X1 (a) cell
amsd { config inst=X1 view = "veryl" }"#,
        )?;
        let run = |file: &Path| -> Result<f64> {
            let mut cards = Cards::load(file)?;
            if file == spice {
                cards.cosim_config = Some(parse(r#"{"views":{"X1":"veryl"}}"#)?);
            }
            Ok(resistances(&cards)?["a"])
        };
        fs::write(&manifest, "[project]\nname='ctrl'\nversion='0.6.1'")?;
        for file in [&spice, &spectre] {
            assert_eq!(run(file)?, 42.);
        }
        let source = root.join("broken.veryl");
        fs::write(&source, "module cell (p: input bit) {}")?;
        for file in [&spice, &spectre] {
            assert_eq!(run(file)?, 42.);
        }
        fs::write(&source, "module cell (wrong: input bit) {}")?;
        for file in [&spice, &spectre] {
            let err = run(file).unwrap_err().to_string();
            for expected in [
                "X1",
                "cell__veryl",
                "broken.veryl:1",
                "pin mismatch",
                "wrong",
            ] {
                assert!(err.contains(expected), "{err}");
            }
        }
        fs::write(&source, [0xff])?;
        for file in [&spice, &spectre] {
            let err = run(file).unwrap_err().to_string();
            for expected in [
                "X1",
                "cell__veryl",
                "broken.veryl",
                &file.display().to_string(),
            ] {
                assert!(err.contains(expected), "{err}");
            }
        }
        fs::remove_file(source)?;
        fs::write(&manifest, "[project]\nname='ctrl'\nversion='bad'")?;
        for file in [&spice, &spectre] {
            let err = run(file).unwrap_err().to_string();
            for expected in ["X1", "Veryl.toml", "line 3", "project.version"] {
                assert!(err.contains(expected), "{err}");
            }
        }
        let mut cards = Cards::load(&spice)?;
        cards.cosim_config = Some(parse(
            "config c; design top; default liblist spice veryl; endconfig",
        )?);
        assert_eq!(resistances(&cards)?["a"], 1.);
        fs::remove_dir_all(root)?;
        Ok(())
    }

    #[test]
    fn veryl_selects_its_own_adapter_across_formats() -> Result<()> {
        let lines = spice(".subckt cell p\n.ends\n.subckt cell__rtl p\n.ends\nX1 a cell");
        for src in [
            r#"amsd { config inst=X1 view = "veryl" }"#,
            r#"{"views":{"X1":"veryl"}}"#,
            r#"{"views":{"X1":{"view":"veryl"}}}"#,
            "config c; design top; instance top.X1 use work.veryl; endconfig",
        ] {
            let config = parse(src)?;
            assert_eq!(config.view_for("top.X1"), View::Veryl);
            let plan = check_spice(&config, &lines)?;
            let error = plan.require_available().unwrap_err().to_string();
            assert!(error.contains("cell__veryl"), "{error}");
            let mut available = lines.clone();
            available.extend(spice(".subckt cell__veryl p\n.ends"));
            let plan = check_spice(&config, &available)?;
            plan.require_available()?;
            assert_eq!(plan.swaps["X1"], "cell__veryl");
        }
        Ok(())
    }

    #[test]
    fn veryl_validates_bindings_and_adapter_pins() -> Result<()> {
        for src in [
            r#"amsd { config inst=X1 view="Veryl" }"#,
            r#"{"views":{"X1":"veryl","top.X1":"rtl"}}"#,
            r#"{"views":{"X1":{"view":"veryl","fallback":"rtl"}}}"#,
        ] {
            assert!(parse(src).is_err(), "{src}");
        }
        let config = parse("amsd { config inst=X1 view=veryl fallback=spice }")?;
        let mut lines = spice(".subckt cell p n\n.ends\nX1 a 0 cell");
        let plan = check_spice(&config, &lines)?;
        plan.require_available()?;
        assert_eq!(plan.warnings.len(), 1);
        lines.extend(spice(".subckt cell__veryl n p\n.ends"));
        let error = check_spice(&config, &lines).unwrap_err().to_string();
        assert!(error.contains("pin mismatch") && error.contains("cell__veryl"));
        Ok(())
    }

    #[test]
    fn only_explicit_fallback_accepts_an_unavailable_view() -> Result<()> {
        let lines = spice(".subckt cell a b\nR1 a b 10\n.ends\nX1 p 0 cell");
        let strict = parse("config c; design chip; instance chip.X1 use work.rtl; endconfig")?;
        let plan = check_spice(&strict, &lines)?;
        let err = plan.require_available().unwrap_err().to_string();
        assert!(
            err.contains("chip.X1")
                && err.contains("cell__rtl")
                && err.contains("no implicit spice fallback"),
            "{err}"
        );
        for src in [
            "amsd { config inst=X1 view=rtl fallback=spice }",
            r#"{"views":{"X1":{"fallback":"spice","view":"rtl"}}}"#,
        ] {
            let config = parse(src)?;
            let plan = check_spice(&config, &lines)?;
            plan.require_available()?;
            assert!(plan.swaps.is_empty());
            assert_eq!(plan.warnings.len(), 1);
            assert!(
                plan.warnings[0].contains("X1")
                    && plan.warnings[0].contains("falling back to spice")
            );
            let mut invalid = lines.clone();
            invalid.extend(spice(".subckt cell__rtl b a\n.ends"));
            let err = check_spice(&config, &invalid).unwrap_err().to_string();
            assert!(err.contains("pin mismatch") && err.contains("X1"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn strict_comparator_needs_ground_even_with_zero_nominal_vss() -> Result<()> {
        let mut model = zams_vams::parse_vams(
            "connectmodule rx(input electrical a, output logic q);
                parameter real vsup=2;
                assign q = V(a) > 1;
            endconnectmodule",
        )
        .unwrap()
        .logic_connectmodule("rx", &Default::default())
        .unwrap();
        order_thresholds(&mut model, Supply::Volts(2.), "U")?;
        // A 1 V return collapses both ordered thresholds onto the 2 V trip.
        assert_eq!(model.initial_event(2., 3., 1.), Some(false));
        assert_eq!(1. + 2. * model.low_ratio, 2.);
        assert_eq!(1. + 2. * model.high_ratio, 2.);
        for ground in ["0", "GND"] {
            check_fixed_supply(&model, Some(ground))?;
        }
        let error = check_fixed_supply(&model, Some("ss")).unwrap_err();
        assert!(error.contains("grounded local return"), "{error}");
        model.continuous.as_mut().unwrap().inclusive = true;
        check_fixed_supply(&model, Some("ss"))?;
        Ok(())
    }

    #[test]
    fn inherited_voltages_and_ratio_overrides_follow_their_own_units() -> Result<()> {
        let config = parse(
            "amsd {
            ie scope=top.io.pad vsup=2
            ie scope=top.io low_ratio=0.25
            ie scope=* vsup=1.2 vlo=0.4 vhi=0.8
            ie scope=top.core vsup=1.8
            ie scope=top.core.pad high_ratio=0.75
            ie scope=top.core.pad.rx vsup=2
        }",
        )?;
        let limits = |scope| {
            let model = config.ie_for(scope).params.model;
            [model.low_ratio, model.high_ratio]
        };
        assert_eq!(limits("core"), [0.4 / 1.8, 0.8 / 1.8]);
        assert_eq!(limits("io.pad"), [0.25, 0.4]);
        assert_eq!(limits("core.pad.rx"), [0.2, 0.75]);
        assert!(parse("amsd { ie vsup=1.2 vlo=0.4 vhi=0.8; ie scope=io vsup=0.7 }").is_err());
        Ok(())
    }

    #[test]
    fn nested_cards_inherit_fields_before_validation() -> Result<()> {
        let native = parse(
            r#"{
            "views":{"t.a.b.c.u":"rtl","t.ab":"osdi","t.A":"spice"},
            "ie_cards":{"t.a.b.c":{"low_ratio":0.8,"vsup":"auto","trise_ps":2},
                        "t.a":{"high_ratio":0.9,"vsup":1.8,"rhi":80},
                        "*":{"tr_ps":5,"rhi":100}}
        }"#,
        )?;
        let spectre = parse(
            "amsd {
            ie tr_ps=5 rhi=100
            ie inst=t.a high_ratio=.9 vsup=1.8 rhi=80
            ie scope=t.a.b.c low_ratio=.8 vsup=auto trise_ps=2
            config inst=t.a.b.c.u view=rtl
            config inst=t.ab view=osdi
            config inst=t.A view=spice
        }",
        )?;
        assert_eq!(native.ie_cards, spectre.ie_cards);
        let card = native.ie_for("t.a.b.c.u");
        assert_eq!(card.vsup, Supply::Auto);
        assert_eq!(native.ie_for("t.a.b.c.other"), card);
        assert_eq!(native.ie_for("t.a.b").vsup, Supply::Volts(1.8));
        assert_eq!(card.params.model.rhi, 80.);
        assert_eq!(card.params.model.high_ratio, 0.9);
        assert_eq!(card.params.rise, 2e-12);
        assert_eq!(card.params.fall, 5e-12);
        assert_eq!(native.ie_for("t.A"), native.default_ie);
        assert_eq!(native.ie_for("t.ab"), native.default_ie);
        assert_eq!(native.view_for("t.a.b.c.u.child"), View::Spice);
        Ok(())
    }

    #[test]
    fn relative_and_qualified_scopes_share_one_hierarchy() -> Result<()> {
        for src in [
            r#"{"views":{"X1.u":"rtl"},"ie_cards":{"X1.u":{"low_ratio":0.8},
                "top.X1":{"high_ratio":0.9},"top":{"rhi":81},"*":{"rhi":70}}}"#,
            "amsd { config inst=top.X1.u view=rtl; ie scope=top.X1.u low_ratio=.8;
                ie scope=X1 high_ratio=.9; ie scope=top rhi=81; ie rhi=70 }",
        ] {
            let cfg = parse(src)?;
            assert_eq!(cfg.view_for("top.X1.u"), View::Rtl);
            assert_eq!(cfg.view_for("X1.u"), View::Rtl);
            assert_eq!(cfg.ie_for("top.X1.u.child"), cfg.ie_for("X1.u"));
            let model = cfg.ie_for("X1.u").params.model;
            assert_eq!(
                (model.low_ratio, model.high_ratio, model.rhi),
                (0.8, 0.9, 81.)
            );
            assert_eq!(cfg.ie_for("X2").params.model.rhi, 81.);
            assert_eq!(cfg.default_ie.params.model.rhi, 70.);
        }
        for src in [
            r#"{"views":{"top.X1":"rtl","X1":"spice"}}"#,
            "amsd { ie scope=X1 rhi=100; ie scope=top.X1 rhi=90 }",
        ] {
            let err = parse(src).unwrap_err().to_string();
            assert!(err.contains("duplicate") && err.contains("X1"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn embedded_cards_resolve_with_standalone_ancestors_and_descendants() -> Result<()> {
        let src = r#"{"ie_cards":{"*":{"high_ratio":0.9,"vsup":1.8},
            "top.X1.u":{"vsup":"auto","trise_ps":3}}}"#;
        let cfg = parse(src)?.with_embedded("amsd { ie scope=X1 low_ratio=.8 tr_ps=5 }")?;
        let card = cfg.ie_for("X1.u");
        assert_eq!(card.params.model.low_ratio, 0.8);
        assert_eq!((card.params.rise, card.params.fall), (3e-12, 5e-12));
        assert_eq!(card.vsup, Supply::Auto);
        assert_eq!(cfg.ie_for("X1.v").vsup, Supply::Volts(1.8));
        for block in ["amsd { ie vsup=1 }", "amsd { ie scope=X1.u rhi=90 }"] {
            let err = parse(src)?.with_embedded(block).unwrap_err().to_string();
            assert!(err.contains("duplicate IE card"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn inherited_threshold_conflict_names_child() {
        for src in [
            r#"{"ie_cards":{"t.a":{"low_ratio":0.55},"t.a.b":{"high_ratio":0.5}}}"#,
            "amsd { ie scope=t.a.b high_ratio=.5; ie scope=t.a low_ratio=.55 }",
        ] {
            let err = parse(src).unwrap_err().to_string();
            assert!(err.contains("t.a.b") && err.contains("low_ratio"), "{err}");
        }
    }

    #[test]
    fn spice_paths_follow_calls_and_lexical_declarations() -> Result<()> {
        let lines: Vec<_> = [
            ".subckt leaf p",
            ".ends",
            ".subckt parent p",
            ".subckt inner q",
            "Xdeep q leaf",
            ".ends",
            "Xsub p inner",
            ".ends",
            "Xone a PARENT",
            "Xtwo b leaf",
        ]
        .into_iter()
        .map(|text| SpiceLine {
            text: text.into(),
            source: None,
        })
        .collect();
        for src in [
            "config c; design lib.chip; instance chip.Xone.Xsub.Xdeep use lib.rtl; endconfig",
            "amsd { ie scope=top.Xone.Xsub rhi=90 }",
            r#"{"views":{"top.Xone.Xsub":"svrnm"}}"#,
        ] {
            check_spice(&parse(src)?, &lines)?;
        }
        for path in [
            "top.Xtwo.Xsub",
            "top.Xone.xsub",
            "top.Xone.Xsu",
            "top.parent",
        ] {
            let cfg = parse(&format!("amsd {{ ie scope={path} rhi=10 }}"))?;
            let err = check_spice(&cfg, &lines).unwrap_err().to_string();
            assert!(err.contains(path), "{err}");
        }
        Ok(())
    }

    #[test]
    fn ieee_view_uses_embedded_ie_on_spectre_parent() -> Result<()> {
        let src = "simulator lang=spectre
subckt leaf (p)
R (p 0) resistor r=1k
ends leaf
subckt stage (p)
u (p) leaf
ends stage
X1 (a) stage
amsd { ie scope=top.X1 vsup=1.2 }
";
        let mut cards = crate::cards::Cards {
            cosim_config: Some(parse(
                "config c; design top; instance top.X1.u use rtl; endconfig",
            )?),
            ..Default::default()
        };
        crate::spectre::Template::read(src, Path::new("deck.scs"), Path::new("."), &mut cards)?;
        let cfg = cards.cosim_config.unwrap();
        assert_eq!(cfg.view_for("top.X1.u"), View::Rtl);
        assert_eq!(cfg.ie_for("top.X1.u").vsup, Supply::Volts(1.2));
        let err = crate::spectre::Template::read(
            &src.replace("top.X1", "top.x1"),
            Path::new("deck.scs"),
            Path::new("."),
            &mut Default::default(),
        )
        .unwrap_err();
        assert!(err.to_string().contains("top.x1"), "{err}");
        Ok(())
    }

    mod swap_matrix {
        use super::*;
        use crate::{cards::Cards, front::Template};

        // Only the replacement stage exposes Xmid. Both selected stages share
        // the same wrapper, but only one of their leaves should change.
        const SPICE: &str = ".param scale=1
.subckt wrapper p
Xinner p leaf
.ends
.subckt stage p
Rbase p 0 99
.ends
.subckt stage__rtl p
Xmid p wrapper
.ends
Xa a stage
Xb b stage
Xc c stage
.alter doubled
.param scale=2
.ALTER restored";

        const SPECTRE: &str = "subckt wrapper (p)
Xinner (p) leaf
ends wrapper
subckt stage (p)
Rbase (p 0) resistor r=99
ends stage
subckt stage__rtl (p)
Xmid (p) wrapper
ends stage__rtl
Xa (a) stage
Xb (b) stage
Xc (c) stage
base dc
doubleScale alter param=scale value=2
doubled dc
resetScale alter param=scale value=1
restored dc
";

        #[test]
        fn nested_views_across_decks_bindings_and_alters() -> Result<()> {
            let mut spice = String::new();
            let mut spectre = String::from("simulator lang=spectre\nparameters scale=1\n");
            let implementations = [
                ("spice", 10),
                ("osdi", 20),
                ("svrnm", 30),
                ("rtl", 40),
                ("veryl", 50),
            ];
            for (view, value) in implementations {
                let master = if view == "spice" {
                    "leaf".to_owned()
                } else {
                    format!("leaf__{view}")
                };
                spice.push_str(&format!(
                    ".subckt {master} p\nR1 p 0 {{{value}*scale}}\n.ends\n"
                ));
                spectre.push_str(&format!(
                    "subckt {master} (p)\nR1 (p 0) resistor r={value}*scale\nends {master}\n"
                ));
            }
            spice.push_str(SPICE);
            spectre.push_str(SPECTRE);
            for (view, value) in implementations {
                let amsd = format!(
                    r#"amsd {{
                    config scope="Xa.Xmid.Xinner" use={view}
                    config inst=top.Xa view=rtl; config instance=Xb view=rtl
                }}"#
                );
                let ieee = format!(
                    "config c; design work.chip;
                instance chip.Xa.Xmid.Xinner use models.{view};
                cell work.stage liblist osdi rtl;
                cell wrapper liblist spice;
                instance chip.Xc use spice;
                default liblist spice veryl;
                endconfig : c"
                );
                for config in [&amsd, &ieee] {
                    let spice_cards = Cards {
                        lines: super::spice(&spice),
                        cosim_config: Some(parse(config)?),
                        ..Default::default()
                    };
                    check_epochs(&spice_cards, value, "SPICE", config)?;

                    let mut cards = Cards::default();
                    let mut src = spectre.clone();
                    if config == &amsd {
                        src.push_str(config);
                    } else {
                        cards.cosim_config = Some(parse(config)?);
                    }
                    assert!(crate::spectre::Template::read(
                        &src,
                        Path::new("matrix.scs"),
                        Path::new("."),
                        &mut cards
                    )?);
                    check_epochs(&cards, value, "Spectre", config)?;
                }
            }
            Ok(())
        }

        fn check_epochs(cards: &Cards, value: i32, format: &str, config: &str) -> Result<()> {
            let template = Template::new(cards, 0)?;
            assert_eq!(template.axes(), ["alter"], "{format} {config}");
            assert_eq!(template.point_count(), 3, "{format} {config}");
            for (index, scale) in [(0, 1), (1, 2), (2, 1)] {
                let (deck, point) = template.elaborate_sample(
                    index,
                    template.draw_key(0),
                    &mut BTreeSet::new(),
                    None,
                    None,
                )?;
                assert_eq!(point["alter"], index as f64, "{format} {config}");
                let mut actual = BTreeMap::new();
                for e in deck.0.elements().iter().filter(|e| e.kind == 'r') {
                    let resistance = crate::expr::scalar(&e.args[0])?;
                    assert!(actual.insert(e.nodes[0].clone(), resistance).is_none());
                }
                assert_eq!(
                    actual,
                    BTreeMap::from([
                        ("a".into(), f64::from(value * scale)),
                        ("b".into(), f64::from(10 * scale)),
                        ("c".into(), 99.),
                    ]),
                    "{format} epoch {index} {config}"
                );
            }
            Ok(())
        }

        #[test]
        fn nested_failures_do_not_silently_select_spice() -> Result<()> {
            let lines = spice(
                ".subckt leaf p n
R1 p n 10
.ends
.subckt stage p
Xinner p 0 leaf
.ends
Xa a stage",
            );
            for view in ["osdi", "svrnm", "rtl", "veryl"] {
                let mut reversed = lines.clone();
                reversed.extend(spice(&format!(".subckt leaf__{view} n p\n.ends")));
                let amsd = format!("amsd {{ config inst=top.Xa.Xinner view={view} }}");
                let ieee = format!(
                    "config c; design top; instance top.Xa.Xinner use lib.{view}; endconfig"
                );
                let fallback =
                    format!("amsd {{ config inst=top.Xa.Xinner view={view} fallback=spice }}");
                for src in [&amsd, &ieee, &fallback] {
                    let config = parse(src)?;
                    let plan = check_spice(&config, &lines)?;
                    let message = if src == &fallback {
                        plan.require_available()?;
                        assert!(plan.swaps.is_empty());
                        assert_eq!(plan.warnings.len(), 1);
                        assert!(plan.warnings[0].contains("falling back to spice"));
                        plan.warnings[0].clone()
                    } else {
                        plan.require_available().unwrap_err().to_string()
                    };
                    let mismatch = check_spice(&config, &reversed).unwrap_err().to_string();
                    assert!(mismatch.contains("pin mismatch"), "{src}: {mismatch}");
                    for diagnostic in [message, mismatch] {
                        assert!(
                            diagnostic.contains("top.Xa.Xinner")
                                && diagnostic.contains(&format!("leaf__{view}")),
                            "{src}: {diagnostic}"
                        );
                    }
                }
            }
            Ok(())
        }

        #[test]
        fn replaced_parent_hides_original_children() -> Result<()> {
            let lines = spice(
                ".subckt leaf p
R1 p 0 10
.ends
.subckt stage p
Xold p leaf
.ends
.subckt stage__rtl p
Xnew p leaf
.ends
Xa a stage",
            );
            for child in ["Xold", "xnew"] {
                for src in [
                format!("amsd {{ config inst=Xa view=rtl; config inst=top.Xa.{child} view=spice }}"),
                format!("config c; design top; cell stage use rtl; instance top.Xa.{child} liblist spice; endconfig"),
            ] {
                let err = check_spice(&parse(&src)?, &lines).unwrap_err().to_string();
                assert!(err.contains("unmatched instance path") && err.contains(&format!("top.Xa.{child}")), "{src}: {err}");
            }
            }
            Ok(())
        }
    }
}
