//! Schema-directed JSON reader for the pin map. The schema has bounded nesting.
mod acmi;
mod behavior;
#[path = "config.rs"]
mod config;
pub(super) mod schema;
pub(super) use behavior::Transfer;
mod v4;
mod vams;
use super::io::{DriveMode, IoModel, XEnable};
use crate::{
    front::views::{self, Config},
    Result,
};
use std::collections::{BTreeMap, BTreeSet};
pub(super) use zams_cli::cosim_config::reader::identifier;
use zams_cli::cosim_config::{
    reader::{IeOverrides, Json},
    IeParams, Supply,
};
use zams_solve::NortonDirection;

// A qualified port is relative to --top. Each component becomes a literal
// SV identifier in a hierarchical reference in the generated harness.
fn port_path(name: &str) -> Result<()> {
    name.split('.').try_for_each(identifier)
}

fn node_name(j: &mut Json<'_>) -> Result<String> {
    let node = j.string()?;
    if node.trim().is_empty() {
        return Err(format!("empty node name at {}", j.pointer()).into());
    }
    Ok(node)
}

// Match the whole terminal only. In particular, neither a hierarchy suffix
// nor a bare decimal suffix ("data0") is a bus alias.
fn match_key(name: &str) -> String {
    let folded = name.to_ascii_lowercase();
    if let Some((base, bit)) = folded.rsplit_once('_') {
        if !base.is_empty() && !bit.is_empty() && bit.bytes().all(|b| b.is_ascii_digit()) {
            return format!("{base}[{bit}]");
        }
    }
    folded
}

/// Map previously discovered top ports (0 = scalar, otherwise bus width) to
/// ordered nodes. Keep SV spelling and return all problems before committing
/// any pins. Explicit bindings have already been removed by the caller.
pub(crate) fn synthesize_auto_connect<'a>(
    ports: &mut BTreeMap<String, usize>,
    nodes: impl IntoIterator<Item = &'a str>,
    width_only: bool,
) -> Result<BTreeMap<String, Vec<String>>> {
    use zams_cli::quote_json;

    let ground = |key: &str| matches!(key, "0" | "gnd" | "vss");
    let mut index = BTreeMap::<_, BTreeSet<_>>::new();
    for node in nodes {
        let key = match_key(node);
        if !ground(&key) {
            index.entry(key).or_default().insert(node);
        }
    }
    let mut result = BTreeMap::new();
    let mut issues = Vec::new();
    let mut claimed = BTreeMap::<&str, String>::new();
    for (name, width) in ports {
        let scalar = match_key(name);
        if ground(&scalar) {
            continue;
        }
        // Celox and Veryl emit [0:0] for both shapes. Prefer a scalar
        // match (including an ambiguity) before trying the indexed aliases.
        if width_only && *width == 1 && index.contains_key(&scalar) {
            *width = 0;
        }
        let width = *width;
        let mut bits = Vec::new();
        for i in 0..width.max(1) {
            let port = if width == 0 {
                name.clone()
            } else {
                format!("{name}[{i}]")
            };
            let key = match_key(&port);
            let candidates = index.get(&key);
            if let Some(set) = candidates.filter(|set| set.len() == 1) {
                let node = *set.first().unwrap();
                if let Some(first) = claimed.get(node) {
                    issues.push(format!(
                        r#"{{"code":"ambiguous","port":{},"node":{},"also_claimed_by":{}}}"#,
                        quote_json(&port),
                        quote_json(node),
                        quote_json(first)
                    ));
                } else {
                    claimed.insert(node, port);
                    bits.push(node.to_owned());
                }
                continue;
            }
            let code = if candidates.is_some() {
                "ambiguous"
            } else {
                "unmatched"
            };
            let names = candidates
                .into_iter()
                .flatten()
                .map(|n| quote_json(n))
                .collect::<Vec<_>>();
            issues.push(format!(
                r#"{{"code":"{code}","port":{},"candidates":[{}]}}"#,
                quote_json(&port),
                names.join(",")
            ));
        }
        result.insert(name.clone(), bits);
    }
    if !issues.is_empty() {
        return Err(format!("COSIM-AUTO-CONNECT: [{}]", issues.join(",")).into());
    }
    Ok(result)
}

type Domains = BTreeMap<String, Domain>;

struct Domain {
    rails: [String; 2],
    volts: Option<f64>,
    params: Parameters,
}

impl Domain {
    fn parse(j: &mut Json<'_>) -> Result<Settings> {
        let mut settings = Settings::default();
        j.object(|key, j| match key {
            "vdd" | "vss" | "vdd_node" | "vss_node" => settings.field(key, j),
            _ => settings.parameter(key, j),
        })?;
        Ok(settings)
    }

    fn finish(settings: Settings, extended_ie: bool) -> Result<Self> {
        Ok(Self {
            rails: [
                settings.vdd.ok_or("domain requires vdd")?,
                settings
                    .vss
                    .or_else(|| extended_ie.then(|| "0".into()))
                    .ok_or("domain requires vss")?,
            ],
            volts: settings.volts,
            params: settings.params,
        })
    }

    fn apply(&self, e: &mut Electrical) -> Result<()> {
        e.set_vdd(&self.rails[0], self.volts);
        e.fixed_return = 0.;
        e.rails[1].clone_from(&self.rails[1]);
        self.params.apply(e, true)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mode {
    Auto,
    Logic,
    Real,
    Norton,
}

// The short time keys are SI seconds. Keep them separate from the v1
// picosecond overrides so no round trip through scaled units is needed.
#[derive(Default, Clone)]
struct Parameters {
    ie: IeOverrides,
    on: Option<f64>,
    off: Option<f64>,
    rise: Option<f64>,
    fall: Option<f64>,
    mode: Option<Mode>,
}

impl Parameters {
    fn driver_setting(&self) -> Option<&'static str> {
        self.ie
            .driver_setting()
            .or(self.on.map(|_| "r_on"))
            .or(self.off.map(|_| "r_off"))
            .or(self.rise.map(|_| "t_rise"))
            .or(self.fall.map(|_| "t_fall"))
    }

    fn apply(&self, e: &mut Electrical, extended_ie: bool) -> Result<()> {
        if let Some(r) = self.on {
            e.ie.model.rhi = r;
            e.ie.model.rlo = r;
        }
        if let Some(r) = self.off {
            e.ie.r_off = Some(r);
            // In v1 this field was independent of logic Z. The extended shorthand
            // sets a finite release unless this layer supplies a specific rz.
            if extended_ie {
                e.ie.model.rz = r;
            }
        }
        e.explicit_rz |= self.ie.sets_rz();
        e.ie = self.ie.apply(e.ie)?;
        e.ie.rise = self.rise.unwrap_or(e.ie.rise);
        e.ie.fall = self.fall.unwrap_or(e.ie.fall);
        e.mode = self.mode.unwrap_or(e.mode);
        Ok(())
    }
}

#[derive(Clone)]
pub(super) struct Electrical {
    pub rails: [String; 2],
    pub domain: Option<String>,
    mode: Mode,
    // A packed bus shares IE parameters but its bits can use distinct live rails.
    bit_rails: Vec<[String; 2]>,
    bit_domains: Vec<Option<String>>,
    // An explicit "vdd" or "0" must survive auto inference just like any other name.
    mapped: [bool; 2],
    pub ie: IeParams,
    explicit_rz: bool,
    pub strict_thresholds: bool,
    pub mixed_thresholds: bool,
    pub transfer: Transfer,
    pub module: Option<String>,
    pub supply: Option<Supply>,
    // Both fixed rail voltages are relative to the named return. Overriding
    // either rail must leave the other voltage unchanged.
    pub fixed_return: f64,
    differential: Differential,
}

impl Default for Electrical {
    fn default() -> Self {
        Self {
            rails: ["vdd".into(), "0".into()],
            domain: None,
            mode: Mode::Auto,
            bit_rails: Vec::new(),
            bit_domains: Vec::new(),
            mapped: [false; 2],
            ie: IeParams::default(),
            explicit_rz: false,
            strict_thresholds: false,
            mixed_thresholds: false,
            transfer: Transfer::default(),
            module: None,
            supply: None,
            fixed_return: 0.,
            differential: Differential::default(),
        }
    }
}

impl Electrical {
    pub(super) fn requires_release(&self) -> bool {
        self.explicit_rz
            || self.ie.r_off.is_some()
            || self.ie.model.rz != IeParams::default().model.rz
    }

    pub fn rails_for(&self, bit: usize) -> &[String; 2] {
        self.bit_rails.get(bit).unwrap_or(&self.rails)
    }

    pub fn domain_for(&self, bit: usize) -> Option<&str> {
        self.bit_domains.get(bit).unwrap_or(&self.domain).as_deref()
    }

    // A numeric map supply has no named high rail. A subsequent named vdd
    // replaces it, while v1 rail names keep a fixed IE card's supply.
    fn set_vdd(&mut self, name: &str, volts: Option<f64>) {
        if let Some(volts) = volts {
            self.supply = Some(Supply::Volts(volts));
        } else if self.rails[0].is_empty() {
            self.supply = Some(Supply::Auto);
        }
        name.clone_into(&mut self.rails[0]);
    }

    fn declared_rails(&self) -> [Option<String>; 2] {
        let mut rails = std::array::from_fn(|i| self.mapped[i].then(|| self.rails[i].clone()));
        if matches!(self.supply, Some(Supply::Volts(_))) && self.rails[0].is_empty() {
            rails[0] = None;
        }
        rails
    }
}

#[derive(Default, Clone)]
struct Differential {
    reference: Option<String>,
    low: Option<f64>,
    high: Option<f64>,
}

#[derive(Default, Clone)]
struct Settings {
    extended_syntax: bool,
    module: Option<String>,
    domain: Option<String>,
    vdd: Option<String>,
    vss: Option<String>,
    params: Parameters,
    volts: Option<f64>,
    differential: Differential,
}

impl Settings {
    fn field(&mut self, key: &str, j: &mut Json<'_>) -> Result<()> {
        match key {
            "connectmodule" => self.module = Some(j.string()?),
            "ref_node" => self.differential.reference = Some(node_name(j)?),
            "vdiff_low" => self.differential.low = Some(j.finite()?),
            "vdiff_high" => self.differential.high = Some(j.finite()?),
            "domain" => self.domain = Some(j.string()?),
            "vdd" if !j.rest().starts_with('"') => {
                self.extended_syntax = true;
                let volts = j.finite()?;
                if volts <= 0. || self.vdd.replace(String::new()).is_some() {
                    return Err("vdd requires one positive voltage or rail name".into());
                }
                self.volts = Some(volts);
            }
            "vss" if !j.rest().starts_with('"') => {
                self.extended_syntax = true;
                if j.finite()? != 0. || self.vss.replace("0".into()).is_some() {
                    return Err("vss requires ground (0) or a rail name".into());
                }
            }
            "vdd" | "vdd_node" | "vss" | "vss_node" => {
                let rail = if key.starts_with("vdd") {
                    &mut self.vdd
                } else {
                    &mut self.vss
                };
                j.rail(rail)?;
                if rail.as_ref().is_some_and(|name| name.trim().is_empty()) {
                    return Err("empty supply rail name".into());
                }
            }
            _ => return self.parameter(key, j),
        }
        Ok(())
    }

    fn parameter(&mut self, key: &str, j: &mut Json<'_>) -> Result<()> {
        match key {
            "r_on" => self.params.on = Some(j.resistance()?),
            "r_off" => self.params.off = Some(j.resistance()?),
            "t_rise" => self.params.rise = Some(j.nonnegative()?),
            "t_fall" => self.params.fall = Some(j.nonnegative()?),
            "mode" | "norton_net" => {
                let mode = if key == "norton_net" {
                    if j.boolean()? {
                        Mode::Norton
                    } else {
                        Mode::Logic
                    }
                } else {
                    match j.string()?.as_str() {
                        "auto" => Mode::Auto,
                        "logic" => Mode::Logic,
                        "real" => Mode::Real,
                        "norton_net" | "norton" => Mode::Norton,
                        _ => return Err("mode requires auto, logic, real or norton_net".into()),
                    }
                };
                if self.params.mode.replace(mode).is_some() {
                    return Err("choose one of mode or norton_net".into());
                }
            }
            _ => {
                self.extended_syntax |= key == "rz" && j.rest().starts_with('"');
                return self.params.ie.field(key, j);
            }
        }
        self.extended_syntax = true;
        Ok(())
    }

    fn apply(&self, mut e: Electrical, domains: &Domains, extended_ie: bool) -> Result<Electrical> {
        if let Some(name) = &self.domain {
            let domain = domains
                .get(name)
                .ok_or_else(|| format!("unknown domain {name:?}"))?;
            e.domain = Some(name.clone());
            domain.apply(&mut e)?;
            e.mapped = [true; 2];
        }
        if let Some(dd) = &self.vdd {
            e.set_vdd(dd, self.volts);
            e.mapped[0] = true;
        }
        if let Some(ss) = &self.vss {
            e.fixed_return = 0.;
            e.rails[1].clone_from(ss);
            e.mapped[1] = true;
        }
        self.params.apply(&mut e, extended_ie)?;
        if let Some(name) = &self.differential.reference {
            e.differential.reference = Some(name.clone());
        }
        e.differential.low = self.differential.low.or(e.differential.low);
        e.differential.high = self.differential.high.or(e.differential.high);
        Ok(e)
    }
}

#[derive(Default, Clone, Copy)]
pub(super) struct Load {
    pub cap: Option<f64>,
    pub up: Option<f64>,
    pub down: Option<f64>,
}

#[derive(Default, Clone)]
struct Binding {
    instance: Option<String>,
    island: Option<String>,
    rule: Option<String>,
    settings: Settings,
    load: Load,
}

impl Binding {
    fn scope_pin(&mut self, scope: &str, name: &str) {
        if self.instance.is_none() {
            let parent = name.rsplit_once('.').map(|(parent, _)| parent);
            self.instance = match (scope, parent) {
                ("*", parent) => parent.map(str::to_owned),
                (_, Some(parent)) => Some(format!("{scope}.{parent}")),
                (_, None) => Some(scope.to_owned()),
            };
        }
    }

    fn field(&mut self, key: &str, j: &mut Json<'_>) -> Result<()> {
        match key {
            "island" => self.island = Some(j.string()?),
            "instance" => self.instance = Some(acmi::instance(j)?),
            "rule" => self.rule = Some(j.string()?),
            "c_pad_f" => self.load.cap = Some(j.nonnegative()?),
            "pull_up_ohm" => self.load.up = Some(j.resistance()?),
            "pull_down_ohm" => self.load.down = Some(j.resistance()?),
            _ => return self.settings.field(key, j),
        }
        Ok(())
    }
}

pub(super) struct DeckBinding {
    pub config: Option<Config>,
    pub projects: Vec<std::path::PathBuf>,
    pub has_node: Option<super::NodeProbe>,
}

pub(super) struct Port {
    pub name: String,
    pub nodes: Vec<String>,
    binding: Binding,
    pub electrical: Electrical,
    pub differential: Option<(String, f64, f64)>,
    pub ie_owners: Vec<String>,
}

impl Port {
    fn check_fixed_returns(&self, islands: &BTreeMap<String, String>) -> Result<()> {
        if matches!(self.electrical.supply, Some(Supply::Volts(_))) {
            for bit in 0..self.nodes.len() {
                let ss = &self.electrical.rails_for(bit)[1];
                let local_ss = acmi::qualified_rail(ss, islands).map_or(ss.as_str(), |(_, s)| s);
                views::check_fixed_supply(&self.electrical.ie.model, Some(local_ss))
                    .map_err(|err| format!("{}[{bit}] vss={ss}: {err}", self.name))?;
                if self.electrical.mixed_thresholds && !crate::front::is_spice_ground(local_ss) {
                    return Err(format!(
                        "{}[{bit}] vss={ss}: mixed comparator equality requires a grounded local return (vss=0)",
                        self.name
                    ).into());
                }
            }
        }
        Ok(())
    }

    pub fn island(&self) -> Option<&str> {
        self.binding.island.as_deref()
    }

    pub fn instance(&self) -> Option<&str> {
        self.binding.instance.as_deref()
    }

    pub fn load(&self) -> Load {
        self.binding.load
    }
}

#[derive(Clone)]
pub(super) enum Source {
    Voltage {
        port: String,
        resistance: f64,
    },
    Thevenin {
        port: String,
        r_port: String,
    },
    Norton {
        g_port: String,
        j_port: String,
    },
    Ee {
        names: [String; 5],
        cap: f64,
        vdd: Option<String>,
        reads_pad_voltage: bool,
        passive_receivers: std::sync::Arc<BTreeSet<String>>,
    },
}

impl Source {
    pub fn ports(&self) -> impl Iterator<Item = &String> {
        let mut pins = [None; 5];
        match self {
            Self::Voltage { port, .. } => pins[0] = Some(port),
            Self::Thevenin { port, r_port } => {
                pins[0] = Some(port);
                pins[1] = Some(r_port);
            }
            Self::Norton { g_port, j_port } => {
                pins[0] = Some(g_port);
                pins[1] = Some(j_port);
            }
            Self::Ee { names, .. } => pins = names.each_ref().map(Some),
        }
        pins.into_iter().flatten()
    }
}

#[derive(Clone)]
pub(super) struct RealDrive {
    settings: Settings,
    pub island: Option<String>,
    pub node: String,
    pub return_node: Option<String>,
    pub source: Source,
    pub dc: Option<(f64, f64)>,
    pub transition: f64,
    pub ie_owner: Option<String>,
    pub instance: Option<String>,
}

fn check_island(islands: &BTreeMap<String, String>, island: Option<&str>) -> Result<()> {
    if let Some(island) = island {
        if !islands.contains_key(island) {
            return Err(format!("unknown island {island:?}").into());
        }
    }
    Ok(())
}

impl RealDrive {
    fn parse(j: &mut Json<'_>, mut receiver: Option<&mut SenseFields>, udn: bool) -> Result<Self> {
        let mut settings = Settings::default();
        let (mut port, mut r_port, mut g_port, mut j_port, mut r) = Default::default();
        let mut node = None;
        let (mut dc_v, mut dc_r, mut dc_g, mut dc_j) = Default::default();
        let mut transition = 0.;
        let mut return_node = None;
        let mut island = None;
        j.object(|key, j| {
            match (key, receiver.as_deref_mut()) {
                ("port", Some(sense)) if udn => {
                    j.pin_name(&mut sense.port)?;
                }
                ("port", _) | ("v_out", Some(_)) if !udn => j.pin_name(&mut port)?,
                ("r_port", _) | ("r_out", Some(_)) if !udn => j.pin_name(&mut r_port)?,
                ("g_port", _) | ("g_out", Some(_)) => j.pin_name(&mut g_port)?,
                ("j_port", _) | ("j_out", Some(_)) => j.pin_name(&mut j_port)?,
                ("island", _) => island = Some(j.string()?),
                ("node", _) if node.is_none() => node = Some(j.string()?),
                ("nodes", Some(sense)) if udn && node.is_none() => {
                    let nodes = j.array(Json::string)?;
                    if !(1..=256).contains(&nodes.len()) {
                        return Err("COSIM-UDN-PORT: nodes requires 1..256 elements".into());
                    }
                    node = Some(nodes[0].clone());
                    sense.nodes = Some(nodes);
                }
                ("node" | "nodes", _) if udn => {
                    return Err("COSIM-UDN-PORT: choose node or nodes".into())
                }
                ("domain" | "vdd" | "vss", _) if udn => settings.field(key, j)?,
                ("return", _) => return_node = Some(node_name(j)?),
                ("r_ohm", _) if !udn => r = Some(j.resistance()?),
                ("dc_v", _) => dc_v = Some(j.finite()?),
                ("dc_r_ohm", _) => dc_r = Some(j.resistance()?),
                ("dc_g", _) => dc_g = Some(j.nonnegative()?),
                ("dc_j", _) => dc_j = Some(j.finite()?),
                ("tr_ps", _) => transition = j.nonnegative()? * crate::PS,
                ("v_in" | "sense_port", Some(sense)) if !udn => j.pin_name(&mut sense.port)?,
                (_, Some(sense)) => sense.observer_field(key, j)?,
                (_, None) => return Err(format!("unknown d2a_real field {key:?}").into()),
            }
            Ok(())
        })?;
        if let Some(sense) = receiver.filter(|_| udn) {
            // V4 can carry a resolved Norton pair directly. A separate
            // input for the sensed voltage is optional for drive-only RTL.
            if let Some((g, j)) = sense.port.as_deref().and_then(|s| s.split_once(',')) {
                if g_port.is_some() || j_port.is_some() {
                    return Err("duplicate io_udn carrier names".into());
                }
                g_port = Some(g.trim().into());
                j_port = Some(j.trim().into());
                sense.port = None;
            }
            if g_port.is_some() || j_port.is_some() {
                if g_port.is_none() || j_port.is_none() || sense.nodes.is_some() {
                    return Err("io_udn carriers require g_port, j_port and a single node".into());
                }
                if sense.port.is_none() && sense.observer {
                    return Err("io_udn observation requires a voltage input port".into());
                }
                sense.carriers = true;
            } else {
                let name = sense.port.as_ref().ok_or("io_udn requires port")?;
                g_port = Some(format!("{name}__g"));
                j_port = Some(format!("{name}__j"));
            }
        }
        let source = match (port, r, r_port, g_port, j_port) {
            (Some(port), Some(resistance), None, None, None) => {
                Source::Voltage { port, resistance }
            }
            (Some(port), None, Some(r_port), None, None) => Source::Thevenin { port, r_port },
            (None, None, None, Some(g_port), Some(j_port)) => Source::Norton { g_port, j_port },
            _ => {
                return Err(
                    "d2a_real requires port with r_ohm or r_port, or g_port and j_port".into(),
                )
            }
        };
        let dc = match (dc_v, dc_r, dc_g, dc_j) {
            (None, None, None, None) => None,
            (Some(v), resistance, None, None) => {
                let r = resistance
                    .or(r)
                    .ok_or("dc_v requires dc_r_ohm or fixed r_ohm")?;
                let j = v / r;
                if !j.is_finite() {
                    return Err("nonfinite d2a_real DC current".into());
                }
                Some((r.recip(), j))
            }
            (None, None, Some(g), Some(j)) => Some((g, j)),
            _ => return Err("specify dc_v with resistance, or both dc_g and dc_j".into()),
        };
        Ok(Self {
            island,
            settings,
            node: node
                .filter(|n| !n.trim().is_empty())
                .ok_or("d2a_real requires node")?,
            return_node,
            source,
            dc,
            transition,
            ie_owner: None,
            instance: None,
        })
    }
}

pub(super) struct RealSense {
    pub instance: Option<String>,
    pub island: Option<String>,
    pub port: String,
    pub node: String,
    pub delta_abs: f64,
    pub delta_rel: f64,
    pub reference: Option<String>,
    pub levels: Vec<f64>,
    pub direction: NortonDirection,
    pub slope: Option<f64>,
}

#[derive(Default, Clone)]
struct SenseFields {
    carriers: bool,
    observer: bool,
    instance: Option<String>,
    nodes: Option<Vec<String>>,
    port: Option<String>,
    delta_abs: Option<f64>,
    delta_rel: f64,
    reference: Option<String>,
    levels: Vec<f64>,
    direction: Option<NortonDirection>,
    slope: Option<f64>,
}

impl SenseFields {
    fn observer_field(&mut self, key: &str, j: &mut Json<'_>) -> Result<()> {
        self.observer = true;
        match key {
            "delta_abs" => self.delta_abs = Some(j.nonnegative()?),
            "delta_rel" => self.delta_rel = j.nonnegative()?,
            "ref_node" => self.reference = Some(node_name(j)?),
            "levels" => {
                self.levels = j.array(Json::finite)?;
                if self.levels.windows(2).any(|p| p[0] >= p[1]) {
                    return Err("real receiver levels must be strictly increasing".into());
                }
            }
            "direction" => {
                self.direction = Some(match j.string()?.as_str() {
                    "both" => NortonDirection::Both,
                    "rise" => NortonDirection::Rise,
                    "fall" => NortonDirection::Fall,
                    _ => return Err("real receiver direction requires rise, fall or both".into()),
                })
            }
            "slope" => self.slope = Some(j.finite()?),
            _ => return Err(format!("unknown real receiver field {key:?}").into()),
        }
        Ok(())
    }

    fn finish(self, node: String, island: Option<String>) -> Result<RealSense> {
        if node.trim().is_empty() {
            return Err("real receiver requires a nonempty node".into());
        }
        let explicit = !self.levels.is_empty() || self.slope.is_some();
        let default_abs = if explicit && self.delta_rel == 0. {
            f64::MAX
        } else {
            1e-3
        };
        Ok(RealSense {
            instance: self.instance,
            port: self.port.ok_or("missing real receiver port")?,
            node,
            island,
            delta_abs: self.delta_abs.unwrap_or(default_abs),
            delta_rel: self.delta_rel,
            reference: self.reference,
            levels: self.levels,
            direction: self.direction.unwrap_or(NortonDirection::Both),
            slope: self.slope,
        })
    }
}

impl RealSense {
    fn parse(j: &mut Json<'_>) -> Result<Self> {
        let mut fields = SenseFields::default();
        let (mut node, mut island) = (None, None);
        j.object(|key, j| {
            match key {
                "port" => fields.port = Some(j.string()?),
                "island" => island = Some(j.string()?),
                "node" => node = Some(j.string()?),
                _ => fields.observer_field(key, j)?,
            }
            Ok(())
        })?;
        fields.finish(node.ok_or("a2d_real requires node")?, island)
    }
}

fn parse_pair(j: &mut Json<'_>, udn: bool) -> Result<(RealDrive, SenseFields)> {
    let mut fields = SenseFields::default();
    let drive = RealDrive::parse(j, Some(&mut fields), udn)?;
    Ok((drive, fields))
}

fn pair_nodes(drive: RealDrive, mut fields: SenseFields) -> Result<Vec<(RealDrive, RealSense)>> {
    if fields.reference.is_none() {
        fields.reference.clone_from(&drive.return_node);
    }
    if let Some(nodes) = fields.nodes.take() {
        let base = fields.port.take().ok_or("io_udn requires port")?;
        identifier(&base)?;
        return nodes
            .into_iter()
            .enumerate()
            .map(|(i, node)| {
                let name = format!("{base}[{i}]");
                let mut pin = drive.clone();
                pin.node.clone_from(&node);
                pin.source = Source::Norton {
                    g_port: format!("{name}__g"),
                    j_port: format!("{name}__j"),
                };
                let mut sense = fields.clone();
                sense.port = Some(name);
                Ok((pin, sense.finish(node, drive.island.clone())?))
            })
            .collect();
    }
    let sense = fields.finish(drive.node.clone(), drive.island.clone())?;
    Ok(vec![(drive, sense)])
}

pub(super) struct Capture {
    pub strobe: String,
    pub code: String,
}
pub(crate) struct Map {
    pub(super) controller_ranges: BTreeMap<String, (i128, i128)>,
    pub(super) design: std::sync::OnceLock<super::SvDesign>,
    pub(super) capture: Option<Capture>,
    pub(super) rtl: Vec<(String, String)>,
    pub(super) timing_max_step: Option<f64>,
    pub(super) worst: usize,
    pub(super) observe_sha256: String,
    pub(super) structure_sha256: String,
    pub(super) controller: Option<super::controller::Controller>,
    vams: Vec<vams::Binding>,
    pub(super) source: String,
    pub(super) extended_ie: bool,
    pub(super) auto_ports: BTreeSet<String>,
    pub(super) islands: BTreeMap<String, String>,
    pub(super) multi_island: bool,
    pub(super) island_parasitics: BTreeMap<String, std::path::PathBuf>,
    // Each scalar UDN occupies one trailing Norton drive and voltage sense.
    pub(super) udn: usize,
    pub(super) portable_udn: bool,
    // Zero denotes a scalar. A one-element array retains its subscript.
    pub(super) udn_shapes: BTreeMap<String, usize>,
    pub(super) d2a_real: Vec<RealDrive>,
    pub(super) report_only: bool,
    pub(super) rnm_drift: BTreeMap<String, f64>,
    pub(super) a2d_real: Vec<RealSense>,
    pub(super) declared_rails: Vec<[Option<String>; 2]>,
    // Only the root MAP v4 declarations opt a supply into power checks.
    pub(super) power_domains: Vec<zams_cli::map_v4::PowerDomainDecl>,
    pub(super) sample_ps: u64,
    pub(super) probes: Vec<String>,
    pub(super) jitter: Option<super::jitter::Request>,
    pub(super) adc_width: u32,
    pub(super) adc: Option<super::adc::Request>,
    pub(super) power_rails: Vec<PowerRail>,
    snapshots: Vec<zams_cli::map_v4::SnapshotPoint>,
    pub(super) timing: Vec<super::timing::Request>,
    pub(super) d2a: Vec<Port>,
    pub(super) host: Vec<super::dtl::HostPort>,
    pub(super) a2d: Vec<Port>,
    /// Split entries occupy the tails of d2a (out, oe) and a2d (in).
    pub(super) io: Vec<IoModel>,
}

pub(super) struct PowerRail {
    name: String,
    pub(super) node: String,
    pub(super) reference: String,
    branch: String,
    island: Option<String>,
}

/// Trial-local position in the ordered transient readings. A deck .meas
/// with a similar column name must never become a power sample.
pub(super) struct Snapshot {
    pub group: usize,
    pub reading: usize,
    pub time_s: f64,
}

impl PowerRail {
    pub(super) fn owner<'a>(
        &self,
        mut names: impl ExactSizeIterator<Item = &'a str>,
    ) -> Result<usize> {
        match &self.island {
            Some(name) => names.position(|n| n == name),
            None => (names.len() == 1 || names.next() == Some("")).then_some(0),
        }
        .ok_or_else(|| format!("unknown or ambiguous island for power rail {:?}", self.name).into())
    }

    fn parse(j: &mut Json<'_>) -> Result<Self> {
        let (mut name, mut node, mut branch, mut island) = (None, None, None, None);
        let mut reference = "0".to_string();
        j.object(|key, j| {
            match key {
                "name" => name = Some(j.string()?),
                "node" => node = Some(node_name(j)?),
                "ref_node" => reference = node_name(j)?,
                "branch" => branch = Some(j.string()?),
                "island" => island = Some(j.string()?),
                _ => return Err(format!("unknown power_rails field {key:?}").into()),
            }
            Ok(())
        })?;
        let name = name.ok_or("power rail requires name")?;
        identifier(&name)?;
        Ok(Self {
            name,
            node: node.ok_or("power rail requires node")?,
            reference,
            branch: branch.ok_or("power rail requires branch")?,
            island,
        })
    }
}

impl Map {
    pub(super) fn check_activity(&self, monitoring: bool) -> Result<()> {
        if self.sample_ps == 0
            || !monitoring
                && self.d2a.is_empty()
                && self.host.is_empty()
                && self.a2d.is_empty()
                && self.d2a_real.is_empty()
                && self.a2d_real.is_empty()
                && self.capture.is_none()
                && self.jitter.is_none()
                && self.power_rails.is_empty()
                && self.snapshots.is_empty()
        {
            return Err(
                "require positive sample_ps and at least one mapped port or measurement".into(),
            );
        }
        Ok(())
    }

    pub(super) fn io_ports(&self) -> impl Iterator<Item = (&[Port; 2], &Port, &IoModel)> {
        let outputs = &self.d2a[self.d2a.len() - 2 * self.io.len()..];
        let inputs = &self.a2d[self.a2d.len() - self.io.len()..];
        outputs
            .as_chunks::<2>()
            .0
            .iter()
            .zip(inputs)
            .zip(&self.io)
            .map(|((pair, input), model)| (pair, input, model))
    }

    pub(super) fn udn_ports(&self) -> &[RealSense] {
        &self.a2d_real[self.a2d_real.len() - self.udn..]
    }

    pub(super) fn packed_senses(&self) -> &[RealSense] {
        &self.a2d_real[..self.a2d_real.len() - self.udn]
    }

    pub(super) fn packed_drives(&self) -> impl Iterator<Item = &String> {
        self.d2a_real[..self.d2a_real.len() - self.udn]
            .iter()
            .flat_map(|p| p.source.ports())
    }

    pub(super) fn adc_fom(&self) -> bool {
        self.adc.is_some() && !self.power_rails.is_empty()
    }

    /// Lower the supply meters and v4 snapshots to transient measurements.
    pub(super) fn add_rail_measures(
        &self,
        decks: &mut [(String, super::LoadedDeck)],
    ) -> Result<Vec<Snapshot>> {
        for rail in &self.power_rails {
            let owner = rail.owner(decks.iter().map(|(name, _)| name.as_str()))?;
            let deck = &mut decks[owner].1;
            // Spectre instance aliases apply only to the branch, even when
            // a rail or reference node shares the source's name.
            for m in crate::measure::Measure::rail(
                &rail.name,
                deck.node_name(&rail.node)?,
                deck.node_name(&rail.reference)?,
                deck.element_name(&rail.branch)?,
            ) {
                if deck
                    .measures
                    .iter()
                    .any(|other| other.analysis == "tran" && other.name == m.name)
                {
                    return Err(format!("duplicate cosim output column {:?}", m.name).into());
                }
                deck.measures.push(m);
            }
        }
        self.add_snapshot_measures(decks)
    }

    #[cfg(test)]
    pub fn parse(src: &str) -> Result<Self> {
        Self::parse_at(src, std::path::Path::new("."))
    }

    #[cfg(test)]
    pub(super) fn parse_at(src: &str, dir: &std::path::Path) -> Result<Self> {
        Self::elaborate(src, dir, None, &super::Flags::new(), &[])
    }

    #[cfg(test)]
    pub(super) fn elaborate(
        src: &str,
        dir: &std::path::Path,
        config_src: Option<&str>,
        flags: &super::Flags,
        includes: &[std::path::PathBuf],
    ) -> Result<Self> {
        Self::elaborate_with(src, dir, config_src, None, flags, includes, |_, _| {
            Ok(BTreeMap::new())
        })
    }

    pub(super) fn elaborate_with(
        src: &str,
        dir: &std::path::Path,
        config_src: Option<&str>,
        config_path: Option<&std::path::Path>,
        flags: &super::Flags,
        includes: &[std::path::PathBuf],
        load: impl FnOnce(&Map, bool) -> Result<BTreeMap<String, DeckBinding>>,
    ) -> Result<Self> {
        let mut instance = None;
        let mut automatic = Vec::new();
        let mut auto_connect = None;
        let mut declarations = Vec::new();
        let mut files = Vec::new();
        let doc = schema::parse(src)?;
        let mut report_only = false;
        let mut map = Self {
            controller_ranges: BTreeMap::new(),
            design: Default::default(),
            capture: None,
            rtl: vec![],
            timing_max_step: None,
            worst: 5,
            observe_sha256: super::layout_digest(&format!("zams.observe/1\0{}", doc.observe)),
            structure_sha256: String::new(),
            controller: None,
            source: format!("zams.structure/1\0{}", doc.structure),
            extended_ie: false,
            auto_ports: BTreeSet::new(),
            vams: vec![],
            islands: BTreeMap::new(),
            multi_island: false,
            island_parasitics: BTreeMap::new(),
            udn: 0,
            portable_udn: false,
            udn_shapes: BTreeMap::new(),
            d2a_real: vec![],
            report_only: false,
            rnm_drift: BTreeMap::new(),
            a2d_real: vec![],
            declared_rails: Vec::new(),
            power_domains: Vec::new(),
            sample_ps: 1,
            probes: vec![],
            jitter: None,
            adc_width: 1,
            adc: None,
            power_rails: vec![],
            snapshots: vec![],
            timing: vec![],
            d2a: vec![],
            host: vec![],
            a2d: vec![],
            io: vec![],
        };
        let mut defaults = Settings::default();
        let mut domains = BTreeMap::new();
        let mut rules = BTreeMap::new();
        let mut split = Vec::new();
        let mut wires = Vec::new();
        let mut real_entries = Vec::new();
        let mut udn_entries = Vec::new();
        for (key, value) in doc.fields {
            let j = &mut Json::new(value, "connect map");
            let key = key.as_str();
            match key {
                "timing_max_step_ps" => {
                    let step = j.finite()? * crate::PS;
                    if step <= 0. {
                        return Err("timing_max_step_ps must be positive".into());
                    }
                    map.timing_max_step = Some(step);
                }
                "worst" => {
                    map.worst = j.number()?.parse()?;
                    if map.worst > 5 {
                        return Err("report.worst must be at most 5".into());
                    }
                }
                "report_only" => report_only = j.boolean()?,
                "rtl" => {
                    let mut names = BTreeSet::new();
                    map.rtl = j.array(|j| {
                        let (mut name, mut path) = (None, None);
                        j.object(|k, j| match k {
                            "name" => j.pin_name(&mut name),
                            "path" => j.pin_name(&mut path),
                            _ => Err(format!("unknown rtl field {k}").into()),
                        })?;
                        let name = name.ok_or("missing observe name")?;
                        let path = path.ok_or("missing observe path")?;
                        identifier(&name)?;
                        port_path(&path)?;
                        if !names.insert(name.clone()) {
                            return Err(format!("duplicate observe name {name}").into());
                        }
                        Ok((name, path))
                    })?;
                }
                "adc" => {
                    let (mut code, mut strobe) = (None, None);
                    j.object(|k, j| match k {
                        "code" => j.pin_name(&mut code),
                        "strobe" => j.pin_name(&mut strobe),
                        _ => Err(format!("unknown adc capture field {k}").into()),
                    })?;
                    let capture = Capture {
                        code: code.ok_or("adc requires code")?,
                        strobe: strobe.ok_or("adc requires strobe")?,
                    };
                    port_path(&capture.code)?;
                    port_path(&capture.strobe)?;
                    map.capture = Some(capture);
                }
                "auto_connect" => auto_connect = Some(j.boolean()?),
                "instance" => instance = Some(acmi::instance(j)?),
                "acmi" => automatic = j.array(acmi::Pin::parse)?,
                "connectmodules" => files = j.array(Json::string)?,
                "vams" => declarations = j.array(vams::Declaration::parse)?,
                "islands" => {
                    j.object(|name, j| {
                        identifier(name)?;
                        let path = if j.rest().starts_with('{') {
                            let mut deck = None;
                            j.object(|key, j| {
                                match key {
                                    "deck" => deck = Some(j.string()?),
                                    "parasitics" => {
                                        let file = j.string()?;
                                        if file.trim().is_empty() {
                                            return Err(format!(
                                                "empty parasitics path for island {name:?}"
                                            )
                                            .into());
                                        }
                                        map.island_parasitics.insert(name.into(), dir.join(file));
                                    }
                                    _ => {
                                        return Err(format!(
                                            "unknown island {name:?} field {key:?}"
                                        )
                                        .into())
                                    }
                                }
                                Ok(())
                            })?;
                            deck.ok_or_else(|| format!("missing deck for island {name:?}"))?
                        } else {
                            j.string()?
                        };
                        if path.trim().is_empty() {
                            return Err(format!("empty deck path for island {name:?}").into());
                        }
                        map.islands.insert(name.to_owned(), path);
                        Ok(())
                    })?;
                }
                "domains" => j.object(|name, j| {
                    domains.insert(name.to_owned(), Domain::parse(j)?);
                    Ok(())
                })?,
                "rules" => j.object(|name, j| {
                    let mut settings = Settings::default();
                    j.object(|k, j| settings.field(k, j))?;
                    rules.insert(name.to_owned(), settings);
                    Ok(())
                })?,
                "sample_ps" => map.sample_ps = j.number()?.parse()?,
                "rnm_drift" => {
                    for (port, limit) in j.array(super::drift::request)? {
                        if map.rnm_drift.insert(port, limit).is_some() {
                            return Err("duplicate rnm_drift port".into());
                        }
                    }
                }
                "setup_hold" | "pulse" | "non_overlap" => {
                    map.timing.extend(j.array(|j| timing_check(j, key))?)
                }
                "jitter" => map.jitter = Some(jitter(j)?),
                "adc_spectrum" => {
                    map.adc = Some(adc_spectrum(
                        j,
                        map.capture
                            .as_ref()
                            .ok_or("adc_spectrum requires structure.captures.adc")?,
                    )?)
                }
                "power_rails" => map.power_rails = j.array(PowerRail::parse)?,
                "snapshots" => map.snapshots = v4::snapshots(j)?,
                "power_domains" => {
                    map.power_domains = v4::power_domains(j)?;
                    map.declared_rails.extend(
                        map.power_domains
                            .iter()
                            .map(|d| [Some(d.rail.clone()), None]),
                    );
                }
                "probes" => map.probes = j.array(node_name)?,
                "d2a" => map.d2a = j.array(Port::parse)?,
                "a2d_real" => map.a2d_real = j.array(RealSense::parse)?,
                "d2a_real" => map.d2a_real = j.array(|j| RealDrive::parse(j, None, false))?,
                "io_real" => real_entries = j.array(|j| parse_pair(j, false))?,
                "portable_udn" => map.portable_udn = j.boolean()?,
                "io_udn" => udn_entries = j.array(|j| parse_pair(j, true))?,
                "io" => split = j.array(|j| Split::parse(j, false))?,
                "inout" => wires = j.array(|j| Split::parse(j, true))?,
                "host" => map.host = j.array(super::dtl::HostPort::parse)?,
                "a2d" => map.a2d = j.array(Port::parse)?,
                _ => defaults.field(key, j)?,
            }
            if !j.rest().is_empty() {
                return Err(format!("trailing data in {key}").into());
            }
        }
        map.report_only = report_only;
        for req in &mut map.timing {
            req.report_only |= report_only;
        }
        let mut udn_pairs = Vec::new();
        let mut real_pairs = Vec::new();
        for (drive, sense) in real_entries {
            real_pairs.extend(pair_nodes(drive, sense)?);
        }
        for (drive, sense) in udn_entries {
            if sense.carriers && sense.port.is_none() {
                map.d2a_real.push(drive);
            } else if sense.carriers {
                real_pairs.extend(pair_nodes(drive, sense)?);
            } else {
                udn_pairs.extend(pair_nodes(drive, sense)?);
            }
        }
        // Preserve array order within io, then inout, then inferred pads.
        split.extend(wires);
        let explicit = !split.is_empty()
            || !map.d2a.is_empty()
            || !map.a2d.is_empty()
            || !map.host.is_empty()
            || !map.d2a_real.is_empty()
            || !map.a2d_real.is_empty()
            || !real_pairs.is_empty()
            || !udn_pairs.is_empty();
        // Implicit supplies and release semantics apply to maps using extended IE settings.
        map.extended_ie = auto_connect.is_some()
            || domains
                .values()
                .any(|d| d.vss.is_none() || d.extended_syntax)
            || std::iter::once(&defaults)
                .chain(rules.values())
                .chain(map.d2a.iter().chain(&map.a2d).map(|p| &p.binding.settings))
                .chain(split.iter().map(|p| &p.binding.settings))
                .chain(automatic.iter().map(acmi::Pin::settings))
                .any(|s| s.extended_syntax);
        let auto_connect = auto_connect.unwrap_or(false);
        let domains = domains
            .into_iter()
            .map(|(name, settings)| Ok((name, Domain::finish(settings, map.extended_ie)?)))
            .collect::<Result<Domains>>()?;
        map.vams = declarations
            .into_iter()
            .map(|d| d.load(&map, dir))
            .collect::<Result<_>>()?;
        // The island list determines which decks to load. Wait for their
        // merged IE cards before resolving any logic or inferred crossing.
        let needs_ie = auto_connect
            || !automatic.is_empty()
            || !split.is_empty()
            || !map.d2a.is_empty()
            || !map.a2d.is_empty();
        let decks = load(&map, needs_ie)?;
        // An explicitly mapped second deck opts the host into V4 bit 4,
        // independently of the worker count (including an extra --netlist).
        map.multi_island = decks.len() > 1 || map.islands.len() > 1;
        map.controller = super::controller::resolve(
            flags,
            includes,
            decks.values().flat_map(|deck| &deck.projects),
        )?;
        if let Some(source) = config_src {
            map.source.push('\0');
            map.source.push_str(source);
        }
        let external;
        let config = if decks.len() == 1 && needs_ie {
            decks.first_key_value().unwrap().1.config.as_ref()
        } else if let Some(src) = config_src {
            external = match config_path {
                Some(path) => {
                    views::parse_file(src, path).map_err(|e| format!("{}: {e}", path.display()))?
                }
                None => views::parse(src)?,
            };
            // The single-deck loader already tracks these as deck inputs.
            for path in external.module_inputs() {
                let hash = crate::compile::file_digest(path)?;
                map.source.push('\0');
                map.source.push_str(&hash);
            }
            Some(&external)
        } else {
            None
        };
        let scope = instance
            .as_deref()
            .or_else(|| flags.get("--top").map(String::as_str))
            .unwrap_or("*");
        // --top can select a different inherited card with identical file contents.
        if config.is_some() || decks.values().any(|deck| deck.config.is_some()) {
            map.source.push('\0');
            map.source.push_str(scope);
        }
        let modules = behavior::load(dir, files, &mut map.source)?;
        let cards = acmi::Cards {
            modules: &modules,
            config,
            decks: &decks,
            scope,
            defaults: &defaults,
            rules: &rules,
            domains: &domains,
            extended_ie: map.extended_ie,
        };
        if auto_connect {
            let mut ports = acmi::discover(flags, includes, map.controller.as_ref())?;
            // Exclude every explicit formal before checking for collisions.
            for name in map
                .d2a
                .iter()
                .chain(&map.a2d)
                .map(|p| p.name.as_str())
                .chain(map.host.iter().map(|p| p.name.as_str()))
                .chain(
                    split
                        .iter()
                        .flat_map(|p| [p.out.as_str(), p.oe.as_str(), p.input.as_str()]),
                )
                .chain(
                    automatic
                        .iter()
                        .flat_map(acmi::Pin::ports)
                        .map(|(name, _)| name),
                )
                .chain(map.packed_drives().map(String::as_str))
                .chain(map.packed_senses().iter().map(|p| p.port.as_str()))
                .chain(
                    real_pairs
                        .iter()
                        .flat_map(|(d, s)| d.source.ports().chain([&s.port]))
                        .map(String::as_str),
                )
                .chain(
                    udn_pairs
                        .iter()
                        .map(|(_, s)| s.port.split('[').next().unwrap()),
                )
            {
                ports.remove(name);
            }
            let deck_flags = super::deck_flags(flags);
            let paths = super::islands::paths(flags.get("--netlist"), dir, &map, &deck_flags)?;
            let [(_, path)] = paths.as_slice() else {
                return Err(
                    "COSIM-AUTO-CONNECT: multiple decks require explicit island mappings".into(),
                );
            };
            // The project loader exposes node membership only for multi-deck
            // maps. Use its same elaboration path for the standalone node list.
            let deck = crate::deck::load_cosim_deck(path, &deck_flags)?;
            let nodes = deck
                .elements()
                .iter()
                .flat_map(|e| &e.nodes)
                .map(String::as_str);
            let width_only = map.controller.as_ref().is_some_and(|c| c.companion);
            let matches = synthesize_auto_connect(&mut ports, nodes, width_only)?;
            for (name, nodes) in matches {
                map.source.push_str(&format!("\0{name}={nodes:?}"));
                map.auto_ports.insert(name.clone());
                automatic.push(acmi::Pin::synthesized(ports[&name] != 0, name, nodes));
            }
        }
        if !automatic.is_empty() {
            let pins = automatic.iter().flat_map(acmi::Pin::ports);
            let inferred = super::ports::infer(flags, includes, map.controller.as_ref(), pins)?;
            for pin in automatic {
                pin.insert(&inferred, &mut split, &cards, &mut map, &mut udn_pairs)?;
            }
        }
        let base = cards.base(scope)?;
        // An override inherits the other declared rail, including its island
        // qualifier. Implicit vdd/0 defaults only apply to actual pins.
        map.declared_rails.push(base.declared_rails());
        for domain in domains.values() {
            let mut e = Electrical::default();
            domain.apply(&mut e)?;
            e.mapped = [true; 2];
            map.declared_rails.push(e.declared_rails());
        }
        for settings in rules.values() {
            let rule = settings.apply(base.clone(), &domains, map.extended_ie)?;
            if settings.vdd.is_some() || settings.vss.is_some() {
                map.declared_rails.push(rule.declared_rails());
            }
        }
        // Both harnesses and checkpoint replay consume the same directional lists.
        // Append split pins after standalone pins regardless of JSON key order.
        // Validate before using any part of a map name in generated SV.
        for (_, sense) in &udn_pairs {
            let name = &sense.port;
            if let Some((base, index)) = name.split_once('[') {
                identifier(base)?;
                if map.udn_shapes.get(base) == Some(&0) {
                    return Err(format!("COSIM-UDN-PORT: mixed scalar and array {base}").into());
                }
                let size = map.udn_shapes.entry(base.into()).or_insert(0);
                if *size == 256 || index != format!("{size}]") {
                    return Err(format!(
                        "COSIM-UDN-PORT: expected ascending {base}[0:N-1], N <= 256, got {name}"
                    )
                    .into());
                }
                *size += 1;
            } else {
                identifier(name)?;
                if map.udn_shapes.insert(name.clone(), 0).is_some() {
                    return Err(format!("COSIM-UDN-PORT: duplicate {name}").into());
                }
            }
        }
        // V4 carries widths only. Recover literal SV declarations from
        // the selected top when the controller owns the compilation.
        if map.controller.is_some()
            && !flags.contains_key("--veryl")
            && map.d2a.iter().chain(&map.a2d).any(|p| p.nodes.len() > 1)
        {
            for path in super::sv_files(flags, includes)?.sources {
                let src = super::read_sv(&path)?;
                let words = super::ports::tokens(&src);
                if let Ok(top) =
                    super::ports::inventory::extract(&words, flags.get("--top").map(String::as_str))
                {
                    for (name, port) in top.ports {
                        if let Some(range) = port.bounds {
                            map.controller_ranges.insert(name, range);
                        }
                    }
                }
            }
            for pin in map.d2a.iter().chain(&map.a2d) {
                if let Some(&range) = map.controller_ranges.get(&pin.name) {
                    super::ports::check_labels(range, pin.nodes.len())?;
                }
            }
        }
        if let Some(adc) = &map.capture {
            for source in super::sv_files(flags, includes)?.sources {
                let src = super::read_sv(&source)?;
                let words = super::ports::tokens(&src);
                for w in words.windows(6) {
                    if let ["[", msb, ":", lsb, "]", name] = w {
                        if *name == adc.code {
                            if let (Ok(hi), Ok(lo)) = (msb.parse::<u32>(), lsb.parse::<u32>()) {
                                map.adc_width =
                                    hi.abs_diff(lo).checked_add(1).ok_or("invalid ADC width")?;
                            }
                        }
                    }
                }
            }
        }
        map.udn = udn_pairs.len();
        if map.udn > 0 {
            let mut pads = super::ports::electrical(flags, includes, &map.udn_shapes)?;
            for (drive, sense) in &mut udn_pairs {
                let name = sense.port.split('[').next().unwrap();
                let pad = pads.remove(&sense.port);
                let binding = Binding {
                    settings: drive.settings.clone(),
                    instance: drive.instance.clone(),
                    island: drive.island.clone(),
                    ..Default::default()
                };
                let mut e = cards.settings(&binding, name, Electrical::default())?;
                if !domains.is_empty() && e.mapped != [true; 2] {
                    let owner =
                        cards.owner_of(drive.island.as_deref(), &drive.node, &map.islands)?;
                    let (_, domain) = cards.auto_domain(
                        name,
                        binding.instance.as_deref(),
                        &e,
                        owner,
                        &map.islands,
                    )?;
                    let mut base = Electrical::default();
                    domain.apply(&mut base)?;
                    e = cards.settings(&binding, name, base)?;
                }
                let [dd, ss] = e.rails;
                if pad.is_none() && !domains.is_empty() {
                    drive.return_node.get_or_insert(ss.clone());
                }
                let Some(pad) = pad else {
                    continue;
                };
                if pad.relative && (dd.is_empty() || dd == ss) {
                    return Err("EEnet requires distinct physical supply rails".into());
                }
                drive.return_node.get_or_insert(ss);
                drive.source = Source::Ee {
                    names: ["up", "down", "g", "j", "c"]
                        .map(|suffix| format!("{}__{suffix}", sense.port)),
                    cap: pad.cap,
                    vdd: pad.relative.then_some(dd),
                    reads_pad_voltage: pad.reads_pad_voltage,
                    passive_receivers: pad.passive_receivers,
                };
            }
        }
        map.portable_udn &= map.udn != 0;
        for (drive, sense) in real_pairs.into_iter().chain(udn_pairs) {
            map.d2a_real.push(drive);
            map.a2d_real.push(sense);
        }
        // Check only pin-local overrides, after ACMI direction inference and
        // before splitting pads whose binding configures both directions.
        for port in &map.d2a {
            if let Some(key) = port.binding.settings.params.ie.receiver_setting() {
                return Err(
                    format!("d2a port {}: {key} requires an a2d receiver", port.name).into(),
                );
            }
        }
        for port in &map.a2d {
            if let Some(key) = port.binding.settings.params.driver_setting() {
                return Err(format!("a2d port {}: {key} requires a d2a driver", port.name).into());
            }
        }
        for pin in split {
            let scalar = |name, load| {
                let mut binding = pin.binding.clone();
                binding.load = load;
                Port {
                    name,
                    nodes: vec![pin.node.clone()],
                    binding,
                    electrical: Electrical::default(),
                    differential: None,
                    ie_owners: Vec::new(),
                }
            };
            map.d2a.extend([
                scalar(pin.out, pin.binding.load),
                scalar(pin.oe, Load::default()),
            ]);
            map.a2d.push(scalar(pin.input, Load::default()));
            map.io.push(pin.model);
        }
        for (port, sense) in map
            .d2a
            .iter_mut()
            .map(|p| (p, false))
            .chain(map.a2d.iter_mut().map(|p| (p, true)))
        {
            check_island(&map.islands, port.island())?;
            port.binding.scope_pin(scope, &port.name);
            let (electrical, ie_owners) = cards.resolve_logic(port, sense, &map.islands)?;
            port.electrical = electrical;
            port.ie_owners = ie_owners;
            port.check_fixed_returns(&map.islands)?;
            let diff = &port.electrical.differential;
            port.differential = match (&diff.reference, diff.low, diff.high) {
                (None, None, None) => None,
                _ if !sense => return Err("differential sensing requires an a2d port".into()),
                _ if port.electrical.ie.min_span > 0. => {
                    return Err("min_span_v requires a ratiometric receiver".into())
                }
                (Some(r), Some(l), Some(h)) if l < h => Some((r.clone(), l, h)),
                _ => {
                    return Err(
                        "differential a2d requires ref_node and vdiff_low < vdiff_high".into(),
                    )
                }
            };
        }
        for island in map
            .d2a_real
            .iter()
            .map(|p| &p.island)
            .chain(map.a2d_real.iter().map(|p| &p.island))
        {
            check_island(&map.islands, island.as_deref())?;
        }
        if let Some(config) = config {
            config::check_ie_scopes(&map, config)?;
        }
        // A domain can be the sole measurement. Recheck once the deck
        // parameters establish whether a monitor is actually bound.
        map.check_activity(!map.power_domains.is_empty())?;
        for name in map
            .packed_drives()
            .chain(map.packed_senses().iter().map(|s| &s.port))
            .chain(map.d2a.iter().chain(&map.a2d).map(|p| &p.name))
            .chain(map.host.iter().map(|p| &p.name))
        {
            port_path(name)?;
            if map.udn_shapes.contains_key(name) {
                return Err(format!("duplicate SV port {name:?}").into());
            }
        }
        let mut outputs = BTreeSet::new();
        for name in map
            .d2a
            .iter()
            .map(|p| &p.name)
            .chain(map.d2a_real.iter().flat_map(|p| p.source.ports()))
        {
            if !outputs.insert(name) {
                return Err(format!("duplicate SV port {name:?}").into());
            }
        }
        let mut seen = BTreeSet::new();
        for name in map
            .a2d
            .iter()
            .map(|p| &p.name)
            .chain(map.host.iter().map(|p| &p.name))
            .chain(map.a2d_real.iter().map(|p| &p.port))
        {
            if outputs.contains(name) {
                return Err(format!("{INOUT}: {name:?}").into());
            }
            if !seen.insert(name) {
                return Err(format!("duplicate SV port {name:?}").into());
            }
        }
        // Pins may share a node, but only one may supply its pad load. Catch
        // exact repeats even without a deck. Circuit::new resolves aliases.
        let mut loads = BTreeSet::new();
        for port in map.d2a.iter().chain(&map.a2d) {
            let load = port.load();
            if load.cap.is_some() || load.up.is_some() || load.down.is_some() {
                for node in &port.nodes {
                    if !loads.insert((port.island(), node)) {
                        return Err(format!("duplicate map load owner for pad {node:?}").into());
                    }
                }
            }
        }
        if explicit && decks.is_empty() && map.controller.is_none() {
            super::ports::check_report(&map, flags, includes)?;
        }
        for file in map
            .islands
            .values()
            .map(|f| dir.join(f))
            .chain(map.island_parasitics.values().cloned())
        {
            if file.is_file() {
                map.source.push_str(&crate::compile::file_digest(&file)?);
            }
        }
        map.include_vams_identity()?;
        map.structure_sha256 = super::layout_digest(&map.source);
        Ok(map)
    }
}

fn timing_check(j: &mut Json<'_>, kind: &str) -> Result<super::timing::Request> {
    use super::timing::Kind;
    let kind = match kind {
        "pulse" => Kind::Pulse,
        "non_overlap" => Kind::NonOverlap,
        _ => Kind::SetupHold,
    };
    let (mut name, mut data, mut clock) = (None, None, None);
    let (mut setup, mut hold) = (None, None);
    let mut report_only = false;
    let (mut data_edge, mut clock_edge) = (None, Some(true));
    j.object(|key, j| {
        match key {
            "name" => name = Some(j.string()?),
            "a" if kind == Kind::NonOverlap => data = Some(j.string()?),
            "b" if kind == Kind::NonOverlap => clock = Some(j.string()?),
            "non_overlap_ps" if kind == Kind::NonOverlap => {
                setup = Some(j.nonnegative()?);
                hold = setup;
            }
            "signal" | "pin" | "port" if kind == Kind::Pulse => {
                if data.replace(j.string()?).is_some() {
                    return Err("duplicate pulse signal".into());
                }
            }
            "high_ps" | "min_high_ps" | "low_ps" | "min_low_ps" if kind == Kind::Pulse => {
                let limit = if key.ends_with("high_ps") {
                    &mut setup
                } else {
                    &mut hold
                };
                if limit.replace(j.nonnegative()?).is_some() {
                    return Err(format!("duplicate pulse limit {key}").into());
                }
            }
            "data" if kind == Kind::SetupHold => data = Some(j.string()?),
            "clock" if kind == Kind::SetupHold => clock = Some(j.string()?),
            "setup_ps" if kind == Kind::SetupHold => setup = Some(j.nonnegative()?),
            "hold_ps" if kind == Kind::SetupHold => hold = Some(j.nonnegative()?),
            "report_only" => report_only = j.boolean()?,
            "clock_edge" | "data_edge" if kind == Kind::SetupHold => {
                let dir = match j.string()?.as_str() {
                    "rising" => Some(true),
                    "falling" => Some(false),
                    "both" => None,
                    _ => return Err("timing edge requires rising, falling or both".into()),
                };
                if key == "clock_edge" {
                    clock_edge = dir;
                } else {
                    data_edge = dir;
                }
            }
            _ => return Err(format!("unknown timing check field {key:?}").into()),
        }
        Ok(())
    })?;
    let name = name.ok_or("timing check requires name")?;
    identifier(&name)?;
    if kind != Kind::SetupHold {
        if setup.is_none() && hold.is_none() {
            return Err("missing timing limit".into());
        }
        clock_edge = None;
        if kind == Kind::Pulse {
            clock.clone_from(&data)
        }
    }
    Ok(super::timing::Request {
        kind,
        name,
        pins: [
            data.ok_or("timing check requires data")?,
            clock.ok_or("timing check requires clock")?,
        ],
        edges: [data_edge, clock_edge],
        limits_ps: [setup, hold],
        report_only,
    })
}

fn jitter(j: &mut Json<'_>) -> Result<super::jitter::Request> {
    let (mut node, mut reference, mut period) = (None, None, None);
    let (mut start, mut stop, mut threshold, mut rising) = (0., None, 0., true);
    j.object(|key, j| {
        match key {
            "node" => node = Some(node_name(j)?),
            "ref_node" => reference = Some(node_name(j)?),
            "threshold_v" => threshold = j.finite()?,
            "edge" => {
                rising = match j.string()?.as_str() {
                    "rising" => true,
                    "falling" => false,
                    _ => return Err("jitter edge must be rising or falling".into()),
                }
            }
            "period_ps" => period = Some(j.nonnegative()? * crate::PS),
            "start_ps" => start = j.nonnegative()?,
            "stop_ps" => stop = Some(j.nonnegative()?),
            _ => return Err(format!("unknown jitter field {key:?}").into()),
        }
        Ok(())
    })?;
    let period = period
        .filter(|p| *p > 0.)
        .ok_or("jitter requires positive period_ps")?;
    if stop.is_some_and(|s| s <= start) {
        return Err("jitter stop_ps must exceed start_ps".into());
    }
    Ok(super::jitter::Request {
        node: node.ok_or("jitter requires node")?,
        reference,
        threshold,
        rising,
        period,
        start_ps: start,
        stop_ps: stop,
    })
}

fn adc_spectrum(j: &mut Json<'_>, capture: &Capture) -> Result<super::adc::Request> {
    let (mut samples, mut bin) = (None, None);
    let mut harmonics = 5;
    let (mut signed, mut osr, mut hann) = (false, 1, None);
    j.object(|key, j| {
        match key {
            "samples" => samples = Some(j.number()?.parse()?),
            "bin" => bin = Some(j.number()?.parse()?),
            "harmonics" => harmonics = j.number()?.parse()?,
            "signed" => signed = j.boolean()?,
            "osr" => osr = j.number()?.parse()?,
            "window" => {
                hann = Some(match j.string()?.as_str() {
                    "hann" => true,
                    "rectangular" => false,
                    _ => return Err("adc_spectrum window requires rectangular or hann".into()),
                })
            }
            _ => return Err(format!("unknown adc_spectrum field {key:?}").into()),
        }
        Ok(())
    })?;
    let request = super::adc::Request {
        code: capture.code.clone(),
        strobe: capture.strobe.clone(),
        samples: samples.ok_or("adc_spectrum requires samples")?,
        bin: bin.ok_or("adc_spectrum requires bin")?,
        harmonics,
        osr,
        signed,
        hann: hann.unwrap_or(osr > 1),
    };
    request.validate()?;
    Ok(request)
}

impl Port {
    fn parse(j: &mut Json<'_>) -> Result<Self> {
        let mut binding = Binding::default();
        let mut name = None;
        let mut nodes = None;
        j.object(|key, j| {
            match key {
                "inout" => return Err(INOUT.into()),
                "port" => name = Some(j.string()?),
                "node" | "nodes" if nodes.is_some() => {
                    return Err("choose one of node or nodes".into())
                }
                "node" => nodes = Some(vec![j.string()?]),
                "nodes" => nodes = Some(j.array(|j| j.string())?),
                _ => binding.field(key, j)?,
            }
            Ok(())
        })?;
        let name = name.ok_or("missing port")?;
        port_path(&name)?;
        let nodes = nodes
            .filter(|v| !v.is_empty() && v.iter().all(|s| !s.trim().is_empty()))
            .ok_or("port requires node or nonempty nodes")?;
        Ok(Self {
            name,
            nodes,
            binding,
            electrical: Electrical::default(),
            differential: None,
            ie_owners: Vec::new(),
        })
    }
}

pub(super) const INOUT: &str =
    "COSIM-INOUT: use a scalar inout wire with port and node or separate out, oe and in ports in io";

#[derive(Default)]
struct PadOptions {
    model: IoModel,
    enable_policy: bool,
    specified: bool,
}

impl PadOptions {
    fn field(&mut self, key: &str, j: &mut Json<'_>) -> Result<bool> {
        match key {
            "drive" => {
                self.model.mode = match j.string()?.as_str() {
                    "push_pull" => DriveMode::PushPull,
                    "open_drain" => DriveMode::OpenDrain,
                    _ => return Err("io drive requires push_pull or open_drain".into()),
                }
            }
            "oe_polarity" => {
                self.enable_policy = true;
                self.model.active_low = match j.string()?.as_str() {
                    "high" => false,
                    "low" => true,
                    _ => return Err("io oe_polarity requires high or low".into()),
                }
            }
            "x_enable" => {
                self.enable_policy = true;
                self.model.x_enable = match j.string()?.as_str() {
                    "uncertain" => XEnable::Uncertain,
                    "drive" => XEnable::Drive,
                    "release" => XEnable::Release,
                    "fatal" => XEnable::Fatal,
                    _ => {
                        return Err("io x_enable requires uncertain, drive, release or fatal".into())
                    }
                }
            }
            _ => return Ok(false),
        }
        self.specified = true;
        Ok(true)
    }
}

struct Split {
    out: String,
    oe: String,
    input: String,
    node: String,
    model: IoModel,
    binding: Binding,
}

impl Split {
    fn wire(input: String, node: String, binding: Binding, mut model: IoModel) -> Result<Self> {
        identifier(&input)?;
        model.raw = true;
        Ok(Self {
            out: format!("{input}__out"),
            oe: format!("{input}__oe"),
            input,
            node,
            model,
            binding,
        })
    }

    fn parse(j: &mut Json<'_>, raw_only: bool) -> Result<Self> {
        let mut port = None;
        let mut options = PadOptions::default();
        let (mut out, mut oe, mut input, mut node) = (None, None, None, None);
        let mut binding = Binding::default();
        j.object(|key, j| {
            match key {
                "port" => port = Some(j.string()?),
                "out" => out = Some(j.string()?),
                "oe" => oe = Some(j.string()?),
                "in" => input = Some(j.string()?),
                "node" => node = Some(j.string()?),
                _ if options.field(key, j)? => (),
                _ => binding.field(key, j)?,
            }
            Ok(())
        })?;
        let node = node
            .filter(|s| !s.trim().is_empty())
            .ok_or("io requires node")?;
        let PadOptions {
            model,
            enable_policy,
            ..
        } = options;
        if let Some(name) = port {
            if out.is_some() || oe.is_some() || input.is_some() || enable_policy {
                return Err(INOUT.into());
            }
            return Self::wire(name, node, binding, model);
        }
        if raw_only {
            return Err(INOUT.into());
        }
        let (out, oe, input) = (out.ok_or(INOUT)?, oe.ok_or(INOUT)?, input.ok_or(INOUT)?);
        for name in [&out, &oe, &input] {
            identifier(name)?;
        }
        if out == oe || out == input || oe == input {
            return Err(INOUT.into());
        }
        Ok(Self {
            out,
            oe,
            input,
            node,
            model,
            binding,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schema_two_requires_an_explicit_feature_regardless_of_key_order() -> Result<()> {
        let legacy = r#""vdd":"vdd","d2a":[{"port":"p","node":"auto_connect"}]"#;
        for src in [
            format!(r#"{{"schema_version":2,{legacy}}}"#),
            format!(r#"{{{legacy},"schema_version":2}}"#),
        ] {
            let error = Map::parse(&src)
                .err()
                .expect("accepted relabeled legacy map");
            assert!(error.to_string().contains("schema_version"));
        }
        for fields in [
            r#""auto_connect":false,"d2a":[{"port":"p","node":"n"}]"#,
            r#""vdd":1.2,"d2a":[{"port":"p","node":"n"}]"#,
            r#""d2a":[{"port":"p","node":"n","rz":"inf"}]"#,
            r#""rules":{"out":{"r_off":10}},"d2a":[{"port":"p","node":"n","rule":"out"}]"#,
            r#""inout":[{"port":"p","node":"n","r_on":20}]"#,
        ] {
            assert!(Map::parse(&format!(r#"{{{fields},"schema_version":2}}"#)).is_err());
        }
        Ok(())
    }

    #[test]
    fn released_conductance_uses_explicit_rz_then_domain_off_resistance() -> Result<()> {
        use zams_vams::connect::RailDrive;
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"domains":{"io":{"vdd":"dd","vss":"0","r_off":2000,"r_on":31}},"settings":{
            "domain":"io"},"ports":{
            "d2a":[{"port":"hi_z","node":"a","rz":"inf"},
                   {"port":"finite","node":"b"},
                   {"port":"override_r","node":"c","r_off":9,"rz":1000}]}}}"#,
        )?;
        for (pin, expected) in map.d2a.iter().zip([0_f64, 0.0005, 0.001]) {
            let model = &pin.electrical.ie.model;
            let [up, down] = RailDrive::Released.conductances(model);
            assert_eq!(up.to_bits(), 0);
            assert_eq!(down.to_bits(), expected.to_bits());
            assert_eq!((model.rhi, model.rlo), (31., 31.));
        }
        Ok(())
    }

    #[test]
    fn width_only_ports_prefer_scalars_and_reject_ambiguous_aliases() -> Result<()> {
        let ports = BTreeMap::from([("a".into(), 1)]);
        let mut runner = ports.clone();
        let nodes = ["A", "a_0"];
        assert_eq!(
            synthesize_auto_connect(&mut runner, nodes, true)?["a"],
            ["A"]
        );
        assert_eq!(runner["a"], 0);
        assert_eq!(
            synthesize_auto_connect(&mut ports.clone(), nodes, false)?["a"],
            ["a_0"]
        );
        for aliases in [["a_0", "a[0]"], ["a", "A"]] {
            let error = synthesize_auto_connect(&mut ports.clone(), aliases, true).unwrap_err();
            assert!(error.to_string().contains("ambiguous"));
        }
        Ok(())
    }

    #[test]
    fn auto_connect_skips_ground_and_never_guesses_aliases() -> Result<()> {
        let mut ports = BTreeMap::from([
            ("0".into(), 0),
            ("gNd".into(), 0),
            ("VSS".into(), 0),
            ("Din_0".into(), 0),
            ("Q".into(), 2),
        ]);
        let nodes = [
            "0",
            "GND",
            "vss",
            "DIN[0]",
            "q_1",
            "q[0]",
            "q[0]",
            "sub.Din_0",
        ];
        let bindings = synthesize_auto_connect(&mut ports, nodes, false)?;
        assert_eq!(bindings.len(), 2);
        assert_eq!(bindings["Din_0"], ["DIN[0]"]);
        assert_eq!(bindings["Q"], ["q[0]", "q_1"]);
        for nodes in [["DIN[0]", "Din_0"], ["din_0", "DIN_0"]] {
            let mut err = |ns: [&str; 2]| {
                synthesize_auto_connect(&mut ports, ns, false)
                    .unwrap_err()
                    .to_string()
            };
            let diagnostic = err(nodes);
            assert_eq!(diagnostic, err([nodes[1], nodes[0]]));
            assert!(diagnostic.contains("ambiguous") && diagnostic.contains("unmatched"));
        }
        let mut overlap = BTreeMap::from([("data".into(), 1), ("DATA_0".into(), 0)]);
        assert!(synthesize_auto_connect(&mut overlap, ["data_0"], false)
            .unwrap_err()
            .to_string()
            .contains("also_claimed_by"));
        Ok(())
    }

    #[test]
    fn external_library_contents_contribute_to_map_identity() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("views.cfg");
        let module = dir.0.join("io.vams");
        let src = "connectmodule tx(input logic d, output electrical a);
                   parameter real vsup=1.8; endconnectmodule";
        let config = r#"amsd { ie source="io.vams" connectmodule=tx }"#;
        let map = r#"{"schema_version":3,"structure":{"islands":{"a":"a.sp","b":"b.sp"},"ports":{
                      "d2a":[{"port":"d","node":"pad","island":"a"}]}}}"#;
        std::fs::write(module, src)?;
        let digest = crate::compile::digest(src.as_bytes())?;
        let flags = crate::cosim::Flags::new();
        for loaded in [false, true] {
            let load = |map: &Map, _: bool| {
                let mut decks = BTreeMap::new();
                if loaded {
                    for name in map.islands.keys() {
                        let deck = DeckBinding {
                            config: None,
                            projects: vec![],
                            has_node: None,
                        };
                        decks.insert(name.clone(), deck);
                    }
                }
                Ok(decks)
            };
            let result =
                Map::elaborate_with(map, &dir.0, Some(config), Some(&path), &flags, &[], load)?;
            assert!(result.source.contains(&digest));
        }
        Ok(())
    }

    #[test]
    fn connect_map_keeps_legacy_defaults_and_rule_priority() -> Result<()> {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","node":"n"}]}}}"#,
        )?;
        let pin = &map.d2a[0].electrical;
        assert_eq!(pin.rails, ["vdd", "0"]);
        assert_eq!(pin.ie, IeParams::default());

        let map = Map::parse(
            r#"{"schema_version":3,"structure":{
            "rules":{"output":{"rhi":75,"trise_ps":12,"tfall_ps":5}},"settings":{
            "rhi":100, "rlo":80, "tr_ps":10},"ports":{
            "d2a":[{"port":"d","node":"n","rule":"output","rhi":60,"tfall_ps":2}]
        }}}"#,
        )?;
        let p = map.d2a[0].electrical.ie;
        assert_eq!((p.model.rhi, p.model.rlo), (60., 80.));
        assert_eq!((p.rise, p.fall), (12. * crate::PS, 2. * crate::PS));
        Ok(())
    }

    #[test]
    fn native_configuration_fields_remain_invalid_in_connect_maps() {
        for field in [r#""views":{}"#, r#""ie_cards":{}"#, r#""vsup":"auto""#] {
            let src = format!(
                r#"{{"schema_version":3,"structure":{{"ports":{{"d2a":[{{"port":"d","node":"n"}}]}},"settings":{{{field}}}}}}}"#
            );
            let error = Map::parse(&src).err().expect("unexpected map extension");
            assert!(error.to_string().contains("unknown connect field"));
        }
    }

    #[test]
    fn floating_io_real_senses_against_its_return_unless_overridden() -> Result<()> {
        for (reference, expected) in [("", "n"), (r#","ref_node":"0""#, "0")] {
            let map = Map::parse(&format!(
                r#"{{"schema_version":3,"structure":{{"ports":{{"io_real":[{{"node":"p","v_in":"sense","v_out":"drive","r_ohm":50{reference},"return":"n"}}]}}}}}}"#
            ))?;
            assert_eq!(map.a2d_real[0].reference.as_deref(), Some(expected));
            assert_eq!(map.d2a_real[0].return_node.as_deref(), Some("n"));
        }
        Ok(())
    }

    #[test]
    fn reject_invalid_real_ports_and_observers() {
        for pin in [
            r#""io_real":[{"node":"n","v_out":"v","r_ohm":2}]"#,
            r#""io_real":[{"node":"n","v_out":"v","r_ohm":2,"v_in":"v"}]"#,
            r#""io_real":[{"node":"n","port":"v","v_out":"w","r_ohm":2,"v_in":"s"}]"#,
            r#""d2a_real":[{"node":"n","port":"v","r_ohm":1,"tr_ps":-1}]"#,
            r#""a2d_real":[{"node":"n","port":"v","levels":[1,0]}]"#,
            r#""a2d_real":[{"node":"n","port":"v","levels":[0,0]}]"#,
            r#""a2d_real":[{"node":"n","port":"v","slope":1e999}]"#,
        ] {
            assert!(Map::parse(&format!("{{{pin}}}")).is_err(), "{pin}");
        }
    }

    #[test]
    fn reject_incomplete_mixed_or_nonphysical_dc_stamps() {
        for fields in [
            r#""dc_v":1"#, // No fixed r_ohm to inherit.
            r#""dc_r_ohm":1"#,
            r#""dc_g":0"#,
            r#""dc_j":0"#,
            r#""dc_g":1,"dc_j":0,"dc_v":0"#,
            r#""dc_v":0,"dc_r_ohm":0"#,
            r#""dc_v":1e308,"dc_r_ohm":1e-308"#,
            r#""dc_g":-1,"dc_j":0"#,
            r#""dc_g":1,"dc_j":1e400"#,
        ] {
            let json = format!(
                r#"{{"schema_version":3,"structure":{{"ports":{{"d2a_real":[{{"node":"pad","port":"v","r_port":"r",{fields}}}]}}}}}}"#
            );
            assert!(Map::parse(&json).is_err(), "{fields}");
        }
    }

    #[test]
    fn real_and_udn_maps_reject_blank_nodes_including_later_elements() {
        for json in [
            r#"{"schema_version":3,"structure":{"ports":{"d2a_real":[{"port":"p","node":" ","r_ohm":10}]}}}"#,
            r#"{"schema_version":3,"structure":{"ports":{"a2d_real":[{"port":"q","node":""}]}}}"#,
            r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"p","nodes":["p"," "]}]}}}"#,
        ] {
            let err = Map::parse(json).err().unwrap();
            assert!(err.to_string().contains("node"), "{err}");
        }
    }

    #[test]
    fn controller_width_limit_is_per_port_and_specific_to_controllers() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let core = dir.0.join("dut.veryl");
        std::fs::write(&core, "")?;
        let flags = super::super::Flags::from([
            ("--top".into(), "dut".into()),
            ("--veryl".into(), core.to_string_lossy().into_owned()),
            ("--veryl-runner".into(), "unused".into()),
        ]);
        for width in [0, 64, 65] {
            let nodes = vec![r#""n""#; width].join(",");
            let src = format!(
                r#"{{"schema_version":3,"structure":{{"ports":{{"d2a":[{{"port":"bus","nodes":[{nodes}]}},{{"port":"q","node":"n"}}]}}}}}}"#
            );
            let result = Map::elaborate(&src, &dir.0, None, &flags, &[]);
            match width {
                0 => assert!(result.is_err()),
                _ => assert_eq!(result?.d2a[0].nodes.len(), width),
            }
        }
        Ok(())
    }
}
