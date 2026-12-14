//! Schema-directed JSON reader for the pin map. The schema has bounded nesting.
mod vams;
use super::io::{DriveMode, IoModel, XEnable};
use crate::Result;
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{GuardPolicy, NortonDirection};
use zams_vams::connect::LogicConnectModule;

type Domains = BTreeMap<String, [String; 2]>;

#[derive(Clone)]
pub(super) struct Electrical {
    pub rails: [String; 2],
    pub model: LogicConnectModule,
    pub rise: f64,
    pub fall: f64,
    pub tx: f64,
    pub tx_x: f64,
    pub min_span: f64,
    pub policy: GuardPolicy,
    differential: Differential,
}

impl Default for Electrical {
    fn default() -> Self {
        Self {
            rails: ["vdd".into(), "0".into()],
            model: LogicConnectModule::default(),
            rise: 0.,
            fall: 0.,
            tx: 0.,
            tx_x: 0.,
            min_span: 0.,
            policy: GuardPolicy::Snap,
            differential: Differential::default(),
        }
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
    domain: Option<String>,
    vdd: Option<String>,
    vss: Option<String>,
    rhi: Option<f64>,
    rlo: Option<f64>,
    rz: Option<f64>,
    low: Option<f64>,
    high: Option<f64>,
    rise: Option<f64>,
    fall: Option<f64>,
    tr: Option<f64>,
    tx: Option<f64>,
    tx_x: Option<f64>,
    span: Option<f64>,
    policy: Option<GuardPolicy>,
    differential: Differential,
}

impl Settings {
    fn field(&mut self, key: &str, j: &mut Json<'_>) -> Result<()> {
        match key {
            "ref_node" => self.differential.reference = Some(j.string()?),
            "vdiff_low" => self.differential.low = Some(j.finite()?),
            "vdiff_high" => self.differential.high = Some(j.finite()?),
            "domain" => self.domain = Some(j.string()?),
            "vdd" | "vdd_node" => j.rail(&mut self.vdd)?,
            "vss" | "vss_node" => j.rail(&mut self.vss)?,
            "rhi" => self.rhi = Some(j.resistance()?),
            "rlo" => self.rlo = Some(j.resistance()?),
            "rz" => self.rz = Some(j.resistance()?),
            "low_ratio" => self.low = Some(j.finite()?),
            "high_ratio" => self.high = Some(j.finite()?),
            "tr_ps" => self.tr = Some(j.nonnegative()? * crate::PS),
            "trise_ps" => self.rise = Some(j.nonnegative()? * crate::PS),
            "tfall_ps" => self.fall = Some(j.nonnegative()? * crate::PS),
            "tx_ps" => self.tx = Some(j.nonnegative()? * crate::PS),
            "tx_x_ps" => self.tx_x = Some(j.nonnegative()? * crate::PS),
            "min_span_v" => self.span = Some(j.nonnegative()?),
            "x_policy" => {
                self.policy = Some(match j.string()?.as_str() {
                    "snap" => GuardPolicy::Snap,
                    "x" => GuardPolicy::X,
                    _ => return Err("x_policy requires snap or x".into()),
                })
            }
            _ => return Err(format!("unknown connect field {key:?}").into()),
        }
        Ok(())
    }

    fn apply(&self, mut e: Electrical, domains: &Domains) -> Result<Electrical> {
        if let Some(name) = &self.domain {
            e.rails = domains
                .get(name)
                .ok_or_else(|| format!("unknown domain {name:?}"))?
                .clone();
        }
        if let Some(dd) = &self.vdd {
            e.rails[0].clone_from(dd);
        }
        if let Some(ss) = &self.vss {
            e.rails[1].clone_from(ss);
        }
        let m = &mut e.model;
        m.rhi = self.rhi.unwrap_or(m.rhi);
        m.rlo = self.rlo.unwrap_or(m.rlo);
        m.rz = self.rz.unwrap_or(m.rz);
        m.low_ratio = self.low.unwrap_or(m.low_ratio);
        m.high_ratio = self.high.unwrap_or(m.high_ratio);
        if !(0. <= m.low_ratio && m.low_ratio < m.high_ratio && m.high_ratio <= 1.) {
            return Err("require 0 <= low_ratio < high_ratio <= 1".into());
        }
        e.rise = self.rise.or(self.tr).unwrap_or(e.rise);
        e.fall = self.fall.or(self.tr).unwrap_or(e.fall);
        e.tx = self.tx.unwrap_or(e.tx);
        e.tx_x = self.tx_x.unwrap_or(e.tx_x);
        e.min_span = self.span.unwrap_or(e.min_span);
        e.policy = self.policy.unwrap_or(e.policy);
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
    island: Option<String>,
    rule: Option<String>,
    settings: Settings,
    load: Load,
}

impl Binding {
    fn field(&mut self, key: &str, j: &mut Json<'_>) -> Result<()> {
        match key {
            "island" => self.island = Some(j.string()?),
            "rule" => self.rule = Some(j.string()?),
            "c_pad_f" => self.load.cap = Some(j.nonnegative()?),
            "pull_up_ohm" => self.load.up = Some(j.resistance()?),
            "pull_down_ohm" => self.load.down = Some(j.resistance()?),
            _ => return self.settings.field(key, j),
        }
        Ok(())
    }
}

pub(super) struct Port {
    pub name: String,
    pub nodes: Vec<String>,
    binding: Binding,
    pub electrical: Electrical,
    pub differential: Option<(String, f64, f64)>,
}

impl Port {
    pub fn island(&self) -> Option<&str> {
        self.binding.island.as_deref()
    }

    pub fn load(&self) -> Load {
        self.binding.load
    }
}

#[derive(Clone)]
pub(super) enum Source {
    Voltage { port: String, resistance: f64 },
    Thevenin { port: String, r_port: String },
    Norton { g_port: String, j_port: String },
}

impl Source {
    pub fn ports(&self) -> impl Iterator<Item = &String> {
        let (first, second) = match self {
            Self::Voltage { port, .. } => (port, None),
            Self::Thevenin { port, r_port } => (port, Some(r_port)),
            Self::Norton { g_port, j_port } => (g_port, Some(j_port)),
        };
        std::iter::once(first).chain(second)
    }
}

#[derive(Clone)]
pub(super) struct RealDrive {
    pub island: Option<String>,
    pub node: String,
    pub return_node: Option<String>,
    pub source: Source,
    pub dc: Option<(f64, f64)>,
    pub transition: f64,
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
        let (mut port, mut r_port, mut g_port, mut j_port, mut r) = Default::default();
        let mut node = None;
        let (mut dc_v, mut dc_r, mut dc_g, mut dc_j) = Default::default();
        let mut transition = 0.;
        let mut return_node = None;
        let mut island = None;
        j.object(|key, j| {
            match (key, receiver.as_deref_mut()) {
                ("port", Some(sense)) if udn => {
                    let name = j.string()?;
                    g_port = Some(format!("{name}__g"));
                    j_port = Some(format!("{name}__j"));
                    sense.port = Some(name);
                }
                ("port", _) | ("v_out", Some(_)) if !udn => j.pin_name(&mut port)?,
                ("r_port", _) | ("r_out", Some(_)) if !udn => j.pin_name(&mut r_port)?,
                ("g_port", _) | ("g_out", Some(_)) if !udn => j.pin_name(&mut g_port)?,
                ("j_port", _) | ("j_out", Some(_)) if !udn => j.pin_name(&mut j_port)?,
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
                ("return", _) => return_node = Some(j.string()?),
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
        if udn && g_port.is_none() {
            return Err("io_udn requires port".into());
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
            node: node.ok_or("d2a_real requires node")?,
            return_node,
            source,
            dc,
            transition,
        })
    }
}

pub(super) struct RealSense {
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
        match key {
            "delta_abs" => self.delta_abs = Some(j.nonnegative()?),
            "delta_rel" => self.delta_rel = j.nonnegative()?,
            "ref_node" => self.reference = Some(j.string()?),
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
        let explicit = !self.levels.is_empty() || self.slope.is_some();
        let default_abs = if explicit && self.delta_rel == 0. {
            f64::MAX
        } else {
            1e-3
        };
        Ok(RealSense {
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

fn parse_pairs(j: &mut Json<'_>, udn: bool) -> Result<Vec<(RealDrive, RealSense)>> {
    Ok(j.array(|j| expand_pair(j, udn))?
        .into_iter()
        .flatten()
        .collect())
}

fn expand_pair(j: &mut Json<'_>, udn: bool) -> Result<Vec<(RealDrive, RealSense)>> {
    let mut fields = SenseFields::default();
    let drive = RealDrive::parse(j, Some(&mut fields), udn)?;
    if fields.reference.is_none() {
        fields.reference.clone_from(&drive.return_node);
    }
    if let Some(nodes) = fields.nodes.take() {
        let base = fields.port.take().unwrap();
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

pub(crate) struct Map {
    vams: Vec<vams::Binding>,
    pub(super) source: String,
    pub(super) islands: BTreeMap<String, String>,
    // Each scalar UDN occupies one trailing Norton drive and voltage sense.
    pub(super) udn: usize,
    // Zero denotes a scalar. A one-element array retains its subscript.
    pub(super) udn_shapes: BTreeMap<String, usize>,
    pub(super) d2a_real: Vec<RealDrive>,
    pub(super) a2d_real: Vec<RealSense>,
    pub(super) declared_rails: Vec<[Option<String>; 2]>,
    pub(super) sample_ps: u64,
    pub(super) probes: Vec<String>,
    pub(super) jitter: Option<super::jitter::Request>,
    pub(super) adc: Option<super::adc::Request>,
    pub(super) power_rails: Vec<PowerRail>,
    pub(super) timing: Vec<super::timing::Request>,
    pub(super) d2a: Vec<Port>,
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
                "node" => node = Some(j.string()?),
                "ref_node" => reference = j.string()?,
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

pub(super) fn identifier(s: &str) -> Result<()> {
    let mut bytes = s.bytes();
    if !bytes
        .next()
        .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_')
        || !bytes.all(|b| b.is_ascii_alphanumeric() || b"_$".contains(&b))
    {
        return Err(format!("expected a simple SV identifier, got {s:?}").into());
    }
    Ok(())
}

impl Map {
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

    pub(super) fn add_rail_measures(
        &self,
        decks: &mut [(String, super::LoadedDeck)],
    ) -> Result<()> {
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
        Ok(())
    }

    #[cfg(test)]
    pub fn parse(src: &str) -> Result<Self> {
        Self::parse_at(src, std::path::Path::new("."))
    }

    pub(super) fn parse_at(src: &str, dir: &std::path::Path) -> Result<Self> {
        let mut declarations = Vec::new();
        let mut map = Self {
            source: src.into(),
            vams: vec![],
            islands: BTreeMap::new(),
            udn: 0,
            udn_shapes: BTreeMap::new(),
            d2a_real: vec![],
            a2d_real: vec![],
            declared_rails: Vec::new(),
            sample_ps: 1,
            probes: vec![],
            jitter: None,
            adc: None,
            power_rails: vec![],
            timing: vec![],
            d2a: vec![],
            a2d: vec![],
            io: vec![],
        };
        let mut defaults = Settings::default();
        let mut domains = Domains::new();
        let mut rules = BTreeMap::new();
        let mut split = Vec::new();
        let mut real_pairs = Vec::new();
        let mut udn_pairs = Vec::new();
        let mut json = Json(src.strip_prefix('\u{feff}').unwrap_or(src));
        json.object(|key, j| {
            match key {
                // v0.2.0 maps omitted this field. Match the integer token
                // exactly so a rounded decimal cannot select a schema.
                "schema_version" => {
                    if !matches!(j.number(), Ok("1")) {
                        return Err(
                            "unsupported connect map schema_version (expected integer 1)".into(),
                        );
                    }
                }
                "vams" => declarations = j.array(vams::Declaration::parse)?,
                "islands" => {
                    j.object(|name, j| {
                        identifier(name)?;
                        let path = j.string()?;
                        if path.is_empty() {
                            return Err(format!("empty deck path for island {name:?}").into());
                        }
                        map.islands.insert(name.to_owned(), path);
                        Ok(())
                    })?;
                    if map.islands.is_empty() {
                        return Err("islands requires at least one named deck".into());
                    }
                }
                "domains" => j.object(|name, j| {
                    let mut rails = [None, None];
                    j.object(|key, j| {
                        let index = match key {
                            "vdd" | "vdd_node" => 0,
                            "vss" | "vss_node" => 1,
                            _ => return Err(format!("unknown domain field {key:?}").into()),
                        };
                        j.rail(&mut rails[index])
                    })?;
                    let [dd, ss] = rails;
                    domains.insert(
                        name.to_owned(),
                        [
                            dd.ok_or("domain requires vdd")?,
                            ss.ok_or("domain requires vss")?,
                        ],
                    );
                    Ok(())
                })?,
                "rules" => j.object(|name, j| {
                    let mut settings = Settings::default();
                    j.object(|k, j| settings.field(k, j))?;
                    rules.insert(name.to_owned(), settings);
                    Ok(())
                })?,
                "sample_ps" => map.sample_ps = j.number()?.parse()?,
                "timing_checks" => map.timing = j.array(timing_check)?,
                "jitter" => map.jitter = Some(jitter(j)?),
                "adc_spectrum" => map.adc = Some(adc_spectrum(j)?),
                "power_rails" => map.power_rails = j.array(PowerRail::parse)?,
                "probes" => map.probes = j.array(|j| j.string())?,
                "d2a" => map.d2a = j.array(Port::parse)?,
                "a2d_real" => map.a2d_real = j.array(RealSense::parse)?,
                "d2a_real" => map.d2a_real = j.array(|j| RealDrive::parse(j, None, false))?,
                "io_real" => real_pairs = parse_pairs(j, false)?,
                "io_udn" => udn_pairs = parse_pairs(j, true)?,
                "inout" => return Err(INOUT.into()),
                "io" => split = j.array(Split::parse)?,
                "a2d" => map.a2d = j.array(Port::parse)?,
                _ => defaults.field(key, j)?,
            }
            Ok(())
        })?;
        if !json.rest().is_empty() {
            return Err("trailing data after connect map".into());
        }
        map.vams = declarations
            .into_iter()
            .map(|d| d.load(&map, dir))
            .collect::<Result<_>>()?;
        let base = defaults.apply(Electrical::default(), &domains)?;
        // An override inherits the other declared rail, including its island
        // qualifier. Implicit vdd/0 defaults only apply to actual pins.
        let declared = if defaults.domain.is_some() {
            base.rails.clone().map(Some)
        } else {
            [defaults.vdd, defaults.vss]
        };
        map.declared_rails.push(declared.clone());
        map.declared_rails
            .extend(domains.values().cloned().map(|pair| pair.map(Some)));
        let mut resolved = BTreeMap::new();
        for (name, settings) in rules {
            let rule = settings.apply(base.clone(), &domains)?;
            if settings.vdd.is_some() || settings.vss.is_some() {
                let pair = if settings.domain.is_some() {
                    rule.rails.clone().map(Some)
                } else {
                    [
                        settings.vdd.or_else(|| declared[0].clone()),
                        settings.vss.or_else(|| declared[1].clone()),
                    ]
                };
                map.declared_rails.push(pair);
            }
            resolved.insert(name, rule);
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
        map.udn = udn_pairs.len();
        for (drive, sense) in real_pairs.into_iter().chain(udn_pairs) {
            map.d2a_real.push(drive);
            map.a2d_real.push(sense);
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
            let rule = match &port.binding.rule {
                Some(name) => resolved
                    .get(name)
                    .ok_or_else(|| format!("unknown rule {name:?} on {}", port.name))?,
                None => &base,
            };
            port.electrical = port.binding.settings.apply(rule.clone(), &domains)?;
            let diff = &port.electrical.differential;
            port.differential = match (&diff.reference, diff.low, diff.high) {
                (None, None, None) => None,
                _ if !sense => return Err("differential sensing requires an a2d port".into()),
                _ if port.electrical.min_span > 0. => {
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
        if map.sample_ps == 0
            || map.d2a.is_empty()
                && map.a2d.is_empty()
                && map.d2a_real.is_empty()
                && map.a2d_real.is_empty()
                && map.adc.is_none()
                && map.jitter.is_none()
                && map.power_rails.is_empty()
        {
            return Err(
                "require positive sample_ps and at least one mapped port or measurement".into(),
            );
        }
        for name in map
            .packed_drives()
            .chain(map.packed_senses().iter().map(|s| &s.port))
            .chain(map.d2a.iter().chain(&map.a2d).map(|p| &p.name))
        {
            identifier(name)?;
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
            .chain(map.a2d_real.iter().map(|p| &p.port))
        {
            if outputs.contains(name) {
                return Err(format!("{INOUT}: {name:?}").into());
            }
            if !seen.insert(name) {
                return Err(format!("duplicate SV port {name:?}").into());
            }
        }
        Ok(map)
    }
}

fn timing_check(j: &mut Json<'_>) -> Result<super::timing::Request> {
    let (mut name, mut data, mut clock) = (None, None, None);
    let (mut setup, mut hold) = (0., 0.);
    let (mut data_edge, mut clock_edge) = (None, Some(true));
    j.object(|key, j| {
        match key {
            "name" => name = Some(j.string()?),
            "data" => data = Some(j.string()?),
            "clock" => clock = Some(j.string()?),
            "setup_ps" => setup = j.nonnegative()?,
            "hold_ps" => hold = j.nonnegative()?,
            "clock_edge" | "data_edge" => {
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
            _ => return Err(format!("unknown timing_checks field {key:?}").into()),
        }
        Ok(())
    })?;
    let name = name.ok_or("timing check requires name")?;
    identifier(&name)?;
    Ok(super::timing::Request {
        name,
        pins: [
            data.ok_or("timing check requires data")?,
            clock.ok_or("timing check requires clock")?,
        ],
        edges: [data_edge, clock_edge],
        limits_ps: [setup, hold],
    })
}

fn jitter(j: &mut Json<'_>) -> Result<super::jitter::Request> {
    let (mut node, mut reference, mut period) = (None, None, None);
    let (mut start, mut stop, mut threshold, mut rising) = (0., None, 0., true);
    j.object(|key, j| {
        match key {
            "node" => node = Some(j.string()?),
            "ref_node" => reference = Some(j.string()?),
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

fn adc_spectrum(j: &mut Json<'_>) -> Result<super::adc::Request> {
    let (mut code, mut strobe, mut samples, mut bin) = (None, None, None, None);
    let mut harmonics = 5;
    let (mut signed, mut osr, mut hann) = (false, 1, None);
    j.object(|key, j| {
        match key {
            "code" => code = Some(j.string()?),
            "strobe" => strobe = Some(j.string()?),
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
        code: code.ok_or("adc_spectrum requires code")?,
        strobe: strobe.ok_or("adc_spectrum requires strobe")?,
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
        identifier(&name)?;
        let nodes = nodes
            .filter(|v| !v.is_empty())
            .ok_or("port requires node or nonempty nodes")?;
        Ok(Self {
            name,
            nodes,
            binding,
            electrical: Electrical::default(),
            differential: None,
        })
    }
}

pub(super) const INOUT: &str =
    "COSIM-INOUT: raw inout mapping requires separate out, oe and in ports in io";

struct Split {
    out: String,
    oe: String,
    input: String,
    node: String,
    model: IoModel,
    binding: Binding,
}

impl Split {
    fn parse(j: &mut Json<'_>) -> Result<Self> {
        let (mut out, mut oe, mut input, mut node) = (None, None, None, None);
        let mut model = IoModel::default();
        let mut binding = Binding::default();
        j.object(|key, j| {
            match key {
                "port" | "inout" => return Err(INOUT.into()),
                "out" => out = Some(j.string()?),
                "oe" => oe = Some(j.string()?),
                "in" => input = Some(j.string()?),
                "node" => node = Some(j.string()?),
                "drive" => {
                    model.mode = match j.string()?.as_str() {
                        "push_pull" => DriveMode::PushPull,
                        "open_drain" => DriveMode::OpenDrain,
                        _ => return Err("io drive requires push_pull or open_drain".into()),
                    }
                }
                "oe_polarity" => {
                    model.active_low = match j.string()?.as_str() {
                        "high" => false,
                        "low" => true,
                        _ => return Err("io oe_polarity requires high or low".into()),
                    }
                }
                "x_enable" => {
                    model.x_enable = match j.string()?.as_str() {
                        "uncertain" => XEnable::Uncertain,
                        "drive" => XEnable::Drive,
                        "release" => XEnable::Release,
                        "fatal" => XEnable::Fatal,
                        _ => {
                            return Err(
                                "io x_enable requires uncertain, drive, release or fatal".into()
                            )
                        }
                    }
                }
                _ => binding.field(key, j)?,
            }
            Ok(())
        })?;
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
            node: node
                .filter(|s| !s.trim().is_empty())
                .ok_or("io requires node")?,
            model,
            binding,
        })
    }
}

struct Json<'a>(&'a str);
impl<'a> Json<'a> {
    fn rest(&mut self) -> &'a str {
        self.0 = self.0.trim_start_matches([' ', '\t', '\r', '\n']);
        self.0
    }
    fn eat(&mut self, ch: char) -> bool {
        if let Some(rest) = self.rest().strip_prefix(ch) {
            self.0 = rest;
            true
        } else {
            false
        }
    }
    fn expect(&mut self, ch: char) -> Result<()> {
        if !self.eat(ch) {
            return Err(format!("expected {ch:?} in connect map").into());
        }
        Ok(())
    }
    fn object(&mut self, mut field: impl FnMut(&str, &mut Self) -> Result<()>) -> Result<()> {
        self.expect('{')?;
        let mut keys = BTreeSet::new();
        if !self.eat('}') {
            loop {
                let key = self.string()?;
                self.expect(':')?;
                if keys.contains(&key) {
                    return Err(format!("duplicate connect map field {key:?}").into());
                }
                field(&key, self)?;
                keys.insert(key);
                if self.eat('}') {
                    break;
                }
                self.expect(',')?;
            }
        }
        Ok(())
    }
    fn array<T>(&mut self, mut item: impl FnMut(&mut Self) -> Result<T>) -> Result<Vec<T>> {
        self.expect('[')?;
        let mut values = vec![];
        if !self.eat(']') {
            loop {
                values.push(item(self)?);
                if self.eat(']') {
                    break;
                }
                self.expect(',')?;
            }
        }
        Ok(values)
    }
    fn next(&mut self) -> Result<char> {
        let c = self.0.chars().next().ok_or("unterminated JSON string")?;
        self.0 = &self.0[c.len_utf8()..];
        Ok(c)
    }
    fn hex(&mut self) -> Result<u16> {
        let mut v = 0;
        for _ in 0..4 {
            v = (v << 4) | self.next()?.to_digit(16).ok_or("invalid Unicode escape")? as u16;
        }
        Ok(v)
    }
    fn string(&mut self) -> Result<String> {
        self.expect('"')?;
        let mut s = String::new();
        loop {
            s.push(match self.next()? {
                '"' => return Ok(s),
                '\\' => match self.next()? {
                    c @ ('"' | '/' | '\\') => c,
                    'r' => '\r',
                    'n' => '\n',
                    't' => '\t',
                    'b' => '\x08',
                    'f' => '\x0c',
                    'u' => {
                        let a = self.hex()?;
                        let point = if (0xd800..=0xdbff).contains(&a) {
                            self.0 = self.0.strip_prefix("\\u").ok_or("missing low surrogate")?;
                            let b = self.hex()?;
                            if !(0xdc00..=0xdfff).contains(&b) {
                                return Err("invalid low surrogate".into());
                            }
                            0x10000 + (u32::from(a - 0xd800) << 10) + u32::from(b - 0xdc00)
                        } else {
                            u32::from(a)
                        };
                        char::from_u32(point).ok_or("invalid Unicode escape")?
                    }
                    _ => return Err("invalid JSON string escape".into()),
                },
                c if c >= ' ' => c,
                _ => return Err("control character in JSON string".into()),
            });
        }
    }
    fn pin_name(&mut self, dest: &mut Option<String>) -> Result<()> {
        if dest.replace(self.string()?).is_some() {
            return Err("duplicate real port declaration".into());
        }
        Ok(())
    }
    fn rail(&mut self, dest: &mut Option<String>) -> Result<()> {
        if dest.replace(self.string()?).is_some() {
            return Err("duplicate supply rail declaration".into());
        }
        Ok(())
    }
    fn finite(&mut self) -> Result<f64> {
        let value: f64 = self.number()?.parse()?;
        if !value.is_finite() {
            return Err("expected finite connect parameter".into());
        }
        Ok(value)
    }
    fn boolean(&mut self) -> Result<bool> {
        for (literal, value) in [("true", true), ("false", false)] {
            if let Some(rest) = self.rest().strip_prefix(literal) {
                self.0 = rest;
                return Ok(value);
            }
        }
        Err("expected boolean in connect map".into())
    }
    fn nonnegative(&mut self) -> Result<f64> {
        let v = self.finite()?;
        if v < 0. {
            return Err("expected nonnegative connect parameter".into());
        }
        Ok(v)
    }
    fn resistance(&mut self) -> Result<f64> {
        let v = self.finite()?;
        if v <= 0. || !v.recip().is_finite() {
            return Err("require positive finite resistance".into());
        }
        Ok(v)
    }
    fn number(&mut self) -> Result<&'a str> {
        let start = self.rest();
        let mut rest = start.strip_prefix('-').unwrap_or(start);
        fn digits(s: &str) -> Result<&str> {
            let rest = s.trim_start_matches(|c: char| c.is_ascii_digit());
            if rest.len() == s.len() {
                return Err("expected digits in JSON number".into());
            }
            Ok(rest)
        }
        rest = if let Some(s) = rest.strip_prefix('0') {
            s
        } else {
            digits(rest)?
        };
        if let Some(s) = rest.strip_prefix('.') {
            rest = digits(s)?;
        }
        if let Some(s) = rest.strip_prefix(['e', 'E']) {
            rest = digits(s.strip_prefix(['-', '+']).unwrap_or(s))?;
        }
        self.0 = rest;
        Ok(&start[..start.len() - rest.len()])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn floating_io_real_senses_against_its_return_unless_overridden() -> Result<()> {
        for (reference, expected) in [("", "n"), (r#","ref_node":"0""#, "0")] {
            let map = Map::parse(&format!(
                r#"{{"io_real":[{{"node":"p","v_in":"sense","v_out":"drive","r_ohm":50{reference},"return":"n"}}]}}"#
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
            let json =
                format!(r#"{{"d2a_real":[{{"node":"pad","port":"v","r_port":"r",{fields}}}]}}"#);
            assert!(Map::parse(&json).is_err(), "{fields}");
        }
    }
}
