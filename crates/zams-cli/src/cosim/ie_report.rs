//! Dry-run inspection of standalone cards or the elaborated simulation map.
use super::{
    io::{DriveMode, IoModel, XEnable},
    map::{Port, RealDrive, RealSense, Source},
    read_map, Map, Result,
};
use crate::front::views::{self, Config, View};
use std::{collections::BTreeSet, io::Write, path::Path};
use zams_cli::cosim_config::{IeParams, Supply};
use zams_cli::{quote_json, JSON_V1_PREFIX};
use zams_solve::GuardPolicy;

#[derive(Clone, Copy, PartialEq)]
enum Format {
    Table,
    Json,
}

pub(super) fn run(args: &[String], out: &mut impl Write) -> Result<()> {
    let mut flags = super::Flags::new();
    let mut includes = Vec::new();
    let mut definitions = Vec::new();
    let mut iter = args.iter().map(String::as_str);
    let mut report = false;
    let mut config_path = None;
    let mut format = None;
    while let Some(key) = iter.next() {
        match key {
            "--ie-report" if !report => report = true,
            "--format" if format.is_none() => {
                format = Some(match iter.next() {
                    Some("json") => Format::Json,
                    Some("table") => Format::Table,
                    _ => return Err("--ie-report requires --format table or json".into()),
                });
            }
            "--connect" | "--netlist" | "--config" | "--top" | "--sv" | "--veryl" | "vhdl"
            | "--digital-backend" | "--digital-engine" | "--digital-bin" | "-f" | "-I"
            | "--include-dir" | "--sv-include" | "-D" | "--define" => {
                let value = iter
                    .next()
                    .filter(|p| !p.is_empty() && !p.starts_with('-'))
                    .ok_or_else(|| format!("missing path for {key}"))?;
                if matches!(key, "-I" | "--include-dir" | "--sv-include") {
                    includes.push(value.into());
                } else if matches!(key, "-D" | "--define") {
                    definitions.push(value.to_owned());
                } else if flags.insert(key.into(), value.into()).is_some() {
                    return Err(format!("duplicate {key}").into());
                }
            }
            path if report
                && config_path.is_none()
                && !path.is_empty()
                && !path.starts_with('-') =>
            {
                config_path = Some(path);
            }
            _ => {
                return Err(
                    crate::Exit::Usage.error(format!("unexpected --ie-report argument {key}"))
                )
            }
        }
    }
    super::add_defines(&mut flags, definitions)?;
    super::controller::validate(&flags)?;
    let format = format.unwrap_or(Format::Table);
    match config_path {
        Some(path) if flags.is_empty() && includes.is_empty() => {
            let src = crate::source_text::read_bounded_regular_string(
                Path::new(path),
                crate::source_text::MAX_CONFIG_BYTES,
            )
            .map_err(|e| format!("{path}: {e}"))?;
            let config =
                views::parse_file(&src, Path::new(path)).map_err(|e| format!("{path}: {e}"))?;
            write_config(out, &config, format)
        }
        None if report && flags.contains_key("--connect") => {
            // A map-only report also accepts a hierarchical scope. Its spelling
            // goes straight into an unquoted table field without SV inspection.
            if let Some(top) = flags.get("--top") {
                views::instance_path(top).map_err(|e| format!("--top: {e}"))?;
            }
            // A map alone remains inspectable without deck files. With a
            // netlist, use the same merged cards and node probes as a run.
            let mut map = if flags.contains_key("--netlist") {
                super::standalone(&flags, &includes)?.0
            } else {
                read_map(&flags, &includes, |_, _, _| Ok(Default::default()))
                    .map_err(|e| format!("--connect: {e}"))?
            };
            if flags.get("--digital-backend").is_some_and(|b| b == "xezim") {
                map.sv_backend(&flags)?;
            }
            if map.controller.is_none() {
                map.fallback_ranges = super::ports::check_report(&map, &flags, &includes)?;
            }
            // Explicit io_udn mappings bypass ACMI inference. When a DUT is
            // supplied, check its declarations before reporting N2E rows.
            if map.udn != 0
                && flags.contains_key("--top")
                && (flags.contains_key("--sv") || flags.contains_key("-f"))
            {
                let pins = map.udn_shapes.iter().map(|(name, &n)| (name.as_str(), n));
                super::ports::infer(&flags, &includes, &map, pins)?;
            }
            check_bindings(&map)?;
            let plan = boundary_table(&map);
            let summary = (map.extended_ie || !map.auto_ports.is_empty())
                .then(|| plan.iter().filter(|pin| pin.automatic(&map)).count());
            write_rows(
                out,
                format,
                "boundaries",
                plan.len(),
                summary,
                plan,
                |row, boundary| {
                    boundary.write(row, &map)?;
                    if summary.is_some() {
                        boundary.summary(row, &map)?;
                    }
                    Ok(())
                },
            )
        }
        _ => Err("--ie-report expects CONFIG or --connect MAP.json".into()),
    }
}

// Circuit binding normally checks these terminals against the deck. Catch
// unambiguous errors in a dry run before emitting even the report header.
fn check_bindings(map: &Map) -> Result<()> {
    let mut loads = BTreeSet::new();
    for pin in map.d2a.iter().chain(&map.a2d) {
        if let Some((name, _, _)) = &pin.differential {
            if name.trim().is_empty() {
                return Err(format!("empty ref_node on {}", pin.name).into());
            }
        }
        let load = pin.load();
        for (bit, node) in pin.nodes.iter().enumerate() {
            let [dd, ss] = pin.electrical.rails_for(bit);
            if !matches!(pin.electrical.supply, Some(Supply::Volts(_))) && dd == ss {
                return Err(format!("supply rails must be distinct on {}", pin.name).into());
            }
            // Multiple receivers may share a node, but only one pin owns
            // its load. Leave resolution of aliases to the deck.
            if (load.cap.is_some() || load.up.is_some() || load.down.is_some())
                && !loads.insert((pin.island(), node))
            {
                return Err(format!("duplicate map load owner for pad {node:?}").into());
            }
        }
    }
    for drive in &map.d2a_real {
        if drive
            .return_node
            .as_ref()
            .is_some_and(|s| s.trim().is_empty())
        {
            return Err(format!("empty return on {}", drive.node).into());
        }
    }
    for sense in &map.a2d_real {
        if sense
            .reference
            .as_ref()
            .is_some_and(|s| s.trim().is_empty())
        {
            return Err(format!("empty ref_node on {}", sense.port).into());
        }
    }
    Ok(())
}

// Emit each field once for both formats. Only identifiers and enum values
// appear unquoted in the table. Analog names can contain arbitrary text.
struct Row<'a> {
    out: &'a mut dyn Write,
    format: Format,
}

impl Row<'_> {
    fn start(&mut self, key: &str, value: &str) -> Result<()> {
        match self.format {
            Format::Json => write!(self.out, "{{\"{key}\":{}", quote_json(value))?,
            Format::Table if key == "kind" => write!(self.out, "{value}")?,
            Format::Table => write!(self.out, "{key}={value}")?,
        }
        Ok(())
    }

    fn field(&mut self, key: &str, value: impl std::fmt::Display) -> Result<()> {
        match self.format {
            Format::Json => write!(self.out, ",\"{key}\":{value}")?,
            Format::Table => write!(self.out, " {key}={value}")?,
        }
        Ok(())
    }

    fn word(&mut self, key: &str, value: &str) -> Result<()> {
        match self.format {
            Format::Json => self.field(key, quote_json(value)),
            Format::Table => self.field(key, value),
        }
    }

    fn node(&mut self, key: &str, value: &str) -> Result<()> {
        match self.format {
            Format::Json => self.field(key, quote_json(value)),
            Format::Table => self.field(key, format_args!("{value:?}")),
        }
    }

    fn supply(&mut self, supply: Supply) -> Result<()> {
        match supply {
            Supply::Auto => self.word("vsup", "auto"),
            Supply::Volts(v) => self.field("vsup", v),
        }
    }

    fn params(&mut self, p: &IeParams) -> Result<()> {
        let m = p.model;
        self.field("rhi", m.rhi)?;
        self.field("rlo", m.rlo)?;
        if m.rz == f64::INFINITY {
            self.word("rz", "inf")?;
        } else {
            self.field("rz", m.rz)?;
        }
        if let Some(r) = p.r_off {
            self.field("r_off", r)?;
        }
        self.field("low_ratio", m.low_ratio)?;
        self.field("high_ratio", m.high_ratio)?;
        self.field("trise_s", format_args!("{:e}", p.rise))?;
        self.field("tfall_s", format_args!("{:e}", p.fall))?;
        self.field("tx_s", format_args!("{:e}", p.tx))?;
        self.field("tx_x_s", format_args!("{:e}", p.tx_x))?;
        self.field("min_span_v", p.min_span)?;
        self.word(
            "x_policy",
            match p.policy {
                GuardPolicy::Snap => "snap",
                GuardPolicy::X => "x",
            },
        )
    }

    fn pad(&mut self, model: &IoModel) -> Result<()> {
        self.word(
            "drive",
            match model.mode {
                DriveMode::PushPull => "push_pull",
                DriveMode::OpenDrain => "open_drain",
            },
        )?;
        if !model.raw {
            self.word("oe_polarity", if model.active_low { "low" } else { "high" })?;
            self.word(
                "x_enable",
                match model.x_enable {
                    XEnable::Uncertain => "uncertain",
                    XEnable::Drive => "drive",
                    XEnable::Release => "release",
                    XEnable::Fatal => "fatal",
                },
            )?;
        }
        Ok(())
    }

    fn driver(&mut self, drive: &RealDrive) -> Result<()> {
        if let Some((g, j)) = drive.dc {
            self.field("dc_g", g)?;
            self.field("dc_j", j)?;
        }
        if drive.transition != 0. {
            self.field("tr_s", format_args!("{:e}", drive.transition))?;
        }
        if let Some(scope) = &drive.instance {
            self.word("instance", scope)?;
        }
        Ok(())
    }

    fn observer(&mut self, sense: &RealSense) -> Result<()> {
        use zams_solve::NortonDirection;
        self.node("ref_node", sense.reference.as_deref().unwrap_or("0"))?;
        if sense.delta_abs != 1e-3 || sense.delta_rel != 0. {
            self.field("delta_abs", sense.delta_abs)?;
            self.field("delta_rel", sense.delta_rel)?;
        }
        if !sense.levels.is_empty() {
            let levels = sense.levels.iter().map(f64::to_string).collect::<Vec<_>>();
            self.field("levels", format_args!("[{}]", levels.join(",")))?;
        }
        if let Some(slope) = sense.slope {
            self.field("slope", slope)?;
        }
        if let Some(scope) = &sense.instance {
            self.word("instance", scope)?;
        }
        match sense.direction {
            NortonDirection::Rise => self.word("direction", "rise"),
            NortonDirection::Fall => self.word("direction", "fall"),
            NortonDirection::Both => Ok(()),
        }
    }

    fn address(&mut self, island: Option<&str>, node: &str) -> Result<()> {
        if let Some(name) = island {
            self.word("island", name)?;
        }
        self.node("node", node)
    }
}

fn write_rows<T>(
    out: &mut impl Write,
    format: Format,
    key: &str,
    count: usize,
    auto: Option<usize>,
    rows: impl IntoIterator<Item = T>,
    write_row: impl Fn(&mut Row<'_>, T) -> Result<()>,
) -> Result<()> {
    match format {
        Format::Json => {
            write!(out, "{{{JSON_V1_PREFIX}")?;
            if let Some(auto) = auto {
                write!(
                    out,
                    r#""connect_summary":{{"auto_connected":{auto},"explicit":{}}},"#,
                    count - auto
                )?;
            }
            write!(out, "\"{key}\":[")?;
        }
        Format::Table => {
            let title = if key == "instances" { "IE" } else { "ACMI" };
            write!(out, "{title} dry-run {key}={count}")?;
            if let Some(auto) = auto {
                write!(out, " auto_connected={auto} explicit={}", count - auto)?;
            }
            writeln!(out)?;
        }
    }
    for (i, item) in rows.into_iter().enumerate() {
        if format == Format::Json && i > 0 {
            write!(out, ",")?;
        }
        write_row(&mut Row { out, format }, item)?;
        match format {
            Format::Json => write!(out, "}}")?,
            Format::Table => writeln!(out)?,
        }
    }
    if format == Format::Json {
        writeln!(out, "]}}")?;
    }
    Ok(())
}

fn write_config(out: &mut impl Write, config: &Config, format: Format) -> Result<()> {
    // Include card-only scopes and view-only instances exactly once.
    let instances: BTreeSet<_> = config
        .views
        .keys()
        .chain(config.ie_cards.keys())
        .map(String::as_str)
        .collect();
    let paths = std::iter::once("*").chain(instances.iter().copied());
    write_rows(
        out,
        format,
        "instances",
        instances.len(),
        None,
        paths,
        |row, path| {
            let view = match config.view_for(path) {
                View::Spice => "spice",
                View::Osdi => "osdi",
                View::SvRnm => "svrnm",
                View::Rtl => "rtl",
                View::Veryl => "veryl",
            };
            let card = super::ie_for_scope(config, path);
            row.start("instance", path)?;
            row.word("view", view)?;
            row.supply(card.vsup)?;
            row.params(&card.params)
        },
    )
}

enum Boundary<'a> {
    L2E(&'a Port, usize),
    E2L(&'a Port, usize),
    Bidir {
        model: &'a IoModel,
        out: &'a Port,
        oe: &'a Port,
        input: &'a Port,
    },
    R2E(&'a RealDrive),
    E2R(&'a RealSense),
    N2E(&'a RealDrive, &'a RealSense),
}

/// Keep map order within each direction, LSB first. A split pad's enable
/// controls its driver, and a norton_net pair represents a single physical pad.
fn boundary_table(map: &Map) -> Vec<Boundary<'_>> {
    let drives = &map.d2a[..map.d2a.len() - 2 * map.io.len()];
    let senses = &map.a2d[..map.a2d.len() - map.io.len()];
    let mut rows = Vec::new();
    for port in drives {
        rows.extend((0..port.nodes.len()).map(|bit| Boundary::L2E(port, bit)));
    }
    for port in senses {
        rows.extend((0..port.nodes.len()).map(|bit| Boundary::E2L(port, bit)));
    }
    for ([out, oe], input, model) in map.io_ports() {
        rows.push(Boundary::Bidir {
            out,
            oe,
            input,
            model,
        });
    }
    rows.extend(
        map.d2a_real[..map.d2a_real.len() - map.udn]
            .iter()
            .map(Boundary::R2E),
    );
    rows.extend(map.packed_senses().iter().map(Boundary::E2R));
    rows.extend(
        map.d2a_real[map.d2a_real.len() - map.udn..]
            .iter()
            .zip(map.udn_ports())
            .map(|(drive, sense)| Boundary::N2E(drive, sense)),
    );
    rows
}

impl Boundary<'_> {
    fn kind(&self) -> &'static str {
        match self {
            Self::L2E(..) => "L2E",
            Self::E2L(..) => "E2L",
            Self::Bidir { .. } => "Bidir",
            Self::R2E(_) => "R2E",
            Self::E2R(_) => "E2R",
            Self::N2E(..) => "N2E",
        }
    }

    fn automatic(&self, map: &Map) -> bool {
        let port = match self {
            Self::L2E(p, _) | Self::E2L(p, _) => &p.name,
            Self::Bidir { input, .. } => &input.name,
            Self::R2E(drive) => drive.source.ports().next().unwrap(),
            Self::E2R(sense) | Self::N2E(_, sense) => &sense.port,
        };
        map.auto_ports.contains(port.split('[').next().unwrap())
    }

    fn summary(&self, row: &mut Row<'_>, map: &Map) -> Result<()> {
        row.word(
            "connection",
            if self.automatic(map) {
                "auto"
            } else {
                "explicit"
            },
        )?;
        // "direction" is already used for a real observer's crossing edge.
        row.word(
            "port_direction",
            match self {
                Self::L2E(..) | Self::R2E(_) => "output",
                Self::E2L(..) | Self::E2R(_) => "input",
                Self::Bidir { .. } | Self::N2E(..) => "inout",
            },
        )?;
        let (pin, bit) = match *self {
            Self::L2E(p, bit) | Self::E2L(p, bit) => (p, bit),
            Self::Bidir { out, .. } => (out, 0),
            Self::R2E(drive) => {
                if let Source::Voltage { resistance, .. } = drive.source {
                    row.field("r_on", resistance)?;
                }
                return Ok(());
            }
            Self::N2E(drive, _) => {
                return row.word(
                    "mode",
                    if matches!(drive.source, Source::Ee { .. }) {
                        "EEnet"
                    } else {
                        "norton_net"
                    },
                )
            }
            Self::E2R(_) => return Ok(()),
        };
        let e = &pin.electrical;
        if let Some(name) = e.domain_for(bit) {
            row.node("domain", name)?;
        }
        if let Some(Supply::Volts(volts)) = e.supply {
            row.field("vdd", volts)?;
        }
        let model = e.ie.model;
        if model.rhi == model.rlo {
            row.field("r_on", model.rhi)?;
        }
        Ok(())
    }

    fn write(&self, row: &mut Row<'_>, map: &Map) -> Result<()> {
        row.start("kind", self.kind())?;
        let (port, bit) = match *self {
            Self::L2E(p, bit) | Self::E2L(p, bit) => {
                row.word("port", &map.logic_label(p, bit))?;
                (p, bit)
            }
            Self::Bidir {
                out,
                oe,
                input,
                model,
            } => {
                if model.raw {
                    row.word("port", &input.name)?;
                } else {
                    row.word("out", &out.name)?;
                    row.word("oe", &oe.name)?;
                    row.word("in", &input.name)?;
                }
                (out, 0)
            }
            Self::R2E(drive) => {
                let ports = drive.source.ports().map(String::as_str).collect::<Vec<_>>();
                row.word("port", &ports.join(","))?;
                row.address(drive.island.as_deref(), &drive.node)?;
                row.node("return", drive.return_node.as_deref().unwrap_or("0"))?;
                match &drive.source {
                    Source::Voltage { resistance, .. } => row.field("r_ohm", resistance)?,
                    Source::Norton { g_port, j_port } => {
                        row.word("g_port", g_port)?;
                        row.word("j_port", j_port)?;
                    }
                    Source::Ee { cap, .. } => row.field("cap_f", cap)?,
                    Source::Thevenin { .. } => (),
                }
                return row.driver(drive);
            }
            Self::E2R(sense) | Self::N2E(_, sense) => {
                row.word("port", &sense.port)?;
                row.address(sense.island.as_deref(), &sense.node)?;
                row.observer(sense)?;
                if let Self::N2E(drive, _) = self {
                    if let Source::Ee { cap, vdd, .. } = &drive.source {
                        row.field("cap_f", cap)?;
                        if let Some(dd) = vdd {
                            row.node("vdd", dd)?;
                        }
                        row.node("vss", drive.return_node.as_deref().unwrap_or("0"))?;
                    }
                    if let Some(node) = &drive.return_node {
                        row.node("return", node)?;
                    }
                    row.driver(drive)?;
                }
                return Ok(());
            }
        };
        row.address(port.island(), &port.nodes[bit])?;
        if let Some(module) = &port.electrical.module {
            row.word("connectmodule", module)?;
        }
        let [dd, ss] = port.electrical.rails_for(bit);
        if let Some(fixed @ Supply::Volts(_)) = port.electrical.supply {
            row.supply(fixed)?;
        } else {
            row.node("vdd", dd)?;
        }
        if port.electrical.fixed_return != 0. {
            row.field("vss", port.electrical.fixed_return)?;
        } else {
            row.node("vss", ss)?;
        }
        if let Some(auto @ Supply::Auto) = port.electrical.supply {
            row.supply(auto)?;
        }
        if let Some((reference, low, high)) = &port.differential {
            row.node("ref_node", reference)?;
            row.field("vdiff_low", low)?;
            row.field("vdiff_high", high)?;
        }
        let mut params = port.electrical.ie;
        if matches!(self, Self::L2E(..)) {
            // Shared cards can carry receiver delays. Report only the
            // effective delays at this boundary, retaining the v1 fields.
            params.tx = 0.;
            params.tx_x = 0.;
        }
        row.params(&params)?;
        if let Some(scope) = port.instance() {
            row.word("instance", scope)?;
        }
        let load = port.load();
        for (key, value) in [
            ("c_pad_f", load.cap),
            ("pull_up_ohm", load.up),
            ("pull_down_ohm", load.down),
        ] {
            if let Some(value) = value {
                row.field(key, value)?;
            }
        }
        if let Self::Bidir { model, .. } = self {
            row.pad(model)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Scratch;
    use std::collections::BTreeMap;
    use std::fs;
    use zams_cli::cosim_config::reader::Json;

    // Read back the complete document, including string escapes and numeric
    // types. The reader rejects duplicate keys and trailing commas.
    fn json_rows(bytes: &[u8], key: &str) -> Result<Vec<BTreeMap<String, String>>> {
        let mut json = Json::new(std::str::from_utf8(bytes)?, "IE report");
        let mut rows = None;
        let mut version = None;
        json.object(|name, j| {
            if name == "schema_version" {
                version = Some(j.number()?);
            } else {
                assert_eq!(name, key);
                rows = Some(j.array(|j| {
                    let mut row = BTreeMap::new();
                    j.object(|field, j| {
                        let value = match field {
                            "kind" | "port" | "island" | "out" | "in" | "oe" | "node" | "vdd"
                            | "vss" | "ref_node" | "return" | "instance" | "view" | "x_policy"
                            | "drive" | "x_enable" | "oe_polarity" | "direction" | "g_port"
                            | "j_port" => j.string()?,
                            "levels" => format!("{:?}", j.array(Json::finite)?),
                            "vsup" if j.rest().starts_with('"') => {
                                let value = j.string()?;
                                assert_eq!(value, "auto");
                                value
                            }
                            _ => j.number()?.to_owned(),
                        };
                        row.insert(field.to_owned(), value);
                        Ok(())
                    })?;
                    Ok(row)
                })?);
            }
            Ok(())
        })?;
        assert_eq!(version, Some("1"));
        assert!(json.rest().is_empty());
        Ok(rows.expect("missing report rows"))
    }

    #[test]
    fn report_formats_agree_on_inferred_rails_bit_order_and_fixed_supply() -> Result<()> {
        let dir = Scratch::new()?;
        let path = |name: &str| dir.0.join(name).to_string_lossy().into_owned();
        fs::write(
            path("ie.json"),
            r#"{"ie_cards":{
            "*":{"vsup":"auto","tr_ps":2},"fixed":{"vsup":1.2}}}"#,
        )?;
        fs::write(
            path("map.json"),
            r#"{"schema_version":3,"structure":{
            "domains":{"top.io":{"vdd":"io\"dd","vss":"ret"},"top.core":{"vdd":"vc","vss":"0"}},
            "rules":{"rx":{"domain":"top.io","rhi":65,"tx_ps":1}},"ports":{
            "d2a":[{"port":"d","nodes":["b\\0","b\n1"]}],
            "a2d":[{"port":"s","node":"n","rule":"rx","tx_ps":2},
                   {"port":"f","node":"p","instance":"fixed","vss":"ret"}],
            "io":[{"out":"o","oe":"en","in":"i","node":"pad","instance":"top.io.pad"}]
        }}}"#,
        )?;
        let mut args = vec![
            "--connect".into(),
            path("map.json"),
            "--ie-report".into(),
            "--top".into(),
            "top.core.u".into(),
            "--config".into(),
            path("ie.json"),
            "--format".into(),
            "table".into(),
        ];
        let mut table = Vec::new();
        run(&args, &mut table)?;
        let text = String::from_utf8(table)?;
        let lines: Vec<_> = text.lines().collect();
        assert_eq!(lines.len(), 6);
        assert_eq!(lines[0], "ACMI dry-run boundaries=5");
        *args.last_mut().unwrap() = "json".into();
        let mut bytes = Vec::new();
        run(&args, &mut bytes)?;
        let rows = json_rows(&bytes, "boundaries")?;
        assert_eq!(rows.len(), 5);
        for ((row, line), (kind, port, node, dd, ss, rhi)) in rows.iter().zip(&lines[1..]).zip([
            ("L2E", "d[0]", "b\\0", "vc", "0", "50"),
            ("L2E", "d[1]", "b\n1", "vc", "0", "50"),
            ("E2L", "s", "n", "io\"dd", "ret", "65"),
            ("E2L", "f", "p", "", "ret", "50"),
            ("Bidir", "o", "pad", "io\"dd", "ret", "50"),
        ]) {
            assert_eq!(row["kind"], kind);
            let ports = if kind == "Bidir" {
                assert_eq!(row["out"], port);
                assert_eq!(row["oe"], "en");
                assert_eq!(row["in"], "i");
                "out=o oe=en in=i".to_string()
            } else {
                assert_eq!(row["port"], port);
                format!("port={port}")
            };
            assert_eq!(row["node"], node);
            assert_eq!(row["vss"], ss);
            assert_eq!(row["rhi"], rhi);
            if port == "s" {
                assert_eq!(row["tx_s"], "2e-12");
                assert!(line.contains(" tx_s=2e-12 "), "{line}");
            }
            assert_eq!(row["trise_s"], "2e-12");
            let rails = if dd.is_empty() {
                assert!(!row.contains_key("vdd"));
                assert_eq!(row["vsup"], "1.2");
                format!("vsup=1.2 vss={ss:?}")
            } else {
                assert_eq!(row["vdd"], dd);
                assert_eq!(row["vsup"], "auto");
                format!("vdd={dd:?} vss={ss:?} vsup=auto")
            };
            assert!(
                line.starts_with(&format!("{kind} {ports} node={node:?} {rails} rhi={rhi} ")),
                "{line}"
            );
        }
        Ok(())
    }

    #[test]
    fn ambiguous_auto_fails_before_either_report_writes_rows() -> Result<()> {
        let dir = Scratch::new()?;
        let path = |name: &str| dir.0.join(name).to_string_lossy().into_owned();
        fs::write(path("ie.json"), r#"{"ie_cards":{"*":{"vsup":"auto"}}}"#)?;
        fs::write(
            path("map.json"),
            r#"{"schema_version":3,"structure":{
            "domains":{"top.io":{"vdd":"vi","vss":"0"},"core":{"vdd":"vc","vss":"0"}},"ports":{
            "a2d":[{"port":"ok","node":"n","domain":"core"},
                   {"port":"bad","node":"p","instance":"top.io2","vss":"0"}]
        }}}"#,
        )?;
        for format in ["json", "table"] {
            let mut bytes = Vec::new();
            let err = run(
                &[
                    "--ie-report".into(),
                    "--connect".into(),
                    path("map.json"),
                    "--config".into(),
                    path("ie.json"),
                    "--format".into(),
                    format.into(),
                ],
                &mut bytes,
            )
            .unwrap_err()
            .to_string();
            assert!(
                err.contains("ambiguous vsup=auto")
                    && err.contains("bad")
                    && err.contains("top.io2"),
                "{err}"
            );
            assert!(bytes.is_empty());
        }
        Ok(())
    }

    #[test]
    fn acmi_mixed_plan_pairs_each_split_pad_and_keeps_receiver_bit_order() -> Result<()> {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{
            "io_udn":[{"port":"ee","node":"net"}],
            "io":[
                {"out":"oz","oe":"ez","in":"iz","node":"pad_z"},
                {"out":"oa","oe":"ea","in":"ia","node":"pad_a"}
            ],
            "a2d_real":[{"port":"monitor","node":"probe"}],
            "d2a_real":[{"port":"bias","node":"b","r_ohm":10}],
            "a2d":[{"port":"rx","nodes":["nz","na"]}],
            "d2a":[{"port":"tx","node":"d"}]
        }}}"#,
        )?;
        let plan = boundary_table(&map);
        assert_eq!(
            plan.iter().map(Boundary::kind).collect::<Vec<_>>(),
            ["L2E", "E2L", "E2L", "Bidir", "Bidir", "R2E", "E2R", "N2E"]
        );
        for (row, expected) in plan[1..5].iter().zip([
            r#"E2L port=rx[0] node="nz" "#,
            r#"E2L port=rx[1] node="na" "#,
            r#"Bidir out=oz oe=ez in=iz node="pad_z" "#,
            r#"Bidir out=oa oe=ea in=ia node="pad_a" "#,
        ]) {
            let mut bytes = vec![];
            row.write(
                &mut Row {
                    out: &mut bytes,
                    format: Format::Table,
                },
                &map,
            )?;
            writeln!(bytes)?;
            let line = String::from_utf8(bytes)?;
            assert!(line.starts_with(expected), "{line}");
        }
        Ok(())
    }

    #[test]
    fn native_report_resolves_exact_cards_and_explicit_timing_resets() -> Result<()> {
        let config = views::parse(
            r#"{
            "views":{"top.P.child":"rtl","top.p":"rtl"},
            "ie_cards":{
                "top.P":{"tfall_ps":0,"tr_ps":2,"tx_ps":0,"x_policy":"snap"},
                "*":{"trise_ps":4,"tfall_ps":8,"tx_ps":1,"tx_x_ps":2,"x_policy":"x"}
            }
        }"#,
        )?;
        let mut bytes = vec![];
        write_config(&mut bytes, &config, Format::Table)?;
        let text = String::from_utf8(bytes)?;
        let rows: Vec<_> = text.lines().collect();
        assert_eq!(rows.len(), 5);
        assert_eq!(rows[0], "IE dry-run instances=3");
        let inherited =
            "trise_s=4e-12 tfall_s=8e-12 tx_s=1e-12 tx_x_s=2e-12 min_span_v=0 x_policy=x";
        assert!(rows[1].ends_with(inherited));
        assert!(rows[2].starts_with("instance=top.P view=spice "));
        let reset = "trise_s=2e-12 tfall_s=0e0 tx_s=0e0 tx_x_s=2e-12 min_span_v=0 x_policy=snap";
        assert!(rows[2].ends_with(reset));
        assert!(rows[3].starts_with("instance=top.P.child view=rtl "));
        assert!(rows[3].ends_with(reset));
        assert!(rows[4].starts_with("instance=top.p view=rtl "));
        assert!(rows[4].ends_with(inherited));
        Ok(())
    }

    #[test]
    fn amsd_report_and_map_share_ancestor_fields_and_global_defaults() -> Result<()> {
        let dir = Scratch::new()?;
        let config = dir.0.join("views.amsd");
        let map = dir.0.join("map.json");
        fs::write(
            &config,
            "amsd {
                config inst=top.X1.pad.rx view=veryl fallback=spice
                ie scope=top.X1.pad low_ratio=.8
                ie scope=X1 high_ratio=.9 vsup=1.2
                ie scope=top rhi=75
                ie rhi=100
            }",
        )?;
        fs::write(
            &map,
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"rx","node":"a","instance":"top.X1.pad.rx"},
                       {"port":"other","node":"b"}]}}}"#,
        )?;
        let mut args = vec![
            "--ie-report".into(),
            config.display().to_string(),
            "--format".into(),
            "json".into(),
        ];
        let mut bytes = vec![];
        run(&args, &mut bytes)?;
        let rows = json_rows(&bytes, "instances")?;
        assert_eq!(rows[0]["instance"], "*");
        assert_eq!(rows[0]["rhi"], "100");
        let rx = rows.last().unwrap();
        assert_eq!(rx["instance"], "top.X1.pad.rx");
        assert_eq!(rx["view"], "veryl");
        assert_eq!(rx["rhi"], "75");
        assert_eq!(rx["vsup"], "1.2");
        assert_eq!(rx["low_ratio"], "0.8");
        assert_eq!(rx["high_ratio"], "0.9");

        args.insert(1, "--config".into());
        args.extend(["--connect".into(), map.display().to_string()]);
        bytes.clear();
        run(&args, &mut bytes)?;
        let pins = json_rows(&bytes, "boundaries")?;
        for field in ["rhi", "vsup", "low_ratio", "high_ratio"] {
            assert_eq!(pins[0][field], rx[field]);
        }
        assert_eq!(pins[1]["rhi"], "100");
        Ok(())
    }

    #[test]
    fn ieee_report_lists_explicit_instance_views() -> Result<()> {
        let dir = Scratch::new()?;
        let file = dir.0.join("views.cfg");
        fs::write(
            &file,
            "config c; design work.chip; instance chip.X1 use work.rtl; endconfig",
        )?;
        let mut bytes = vec![];
        run(
            &["--ie-report".into(), file.display().to_string()],
            &mut bytes,
        )?;
        assert!(String::from_utf8(bytes)?.contains("instance=chip.X1 view=rtl "));
        Ok(())
    }

    #[test]
    fn connect_report_prints_effective_differential_rule_in_either_flag_order() -> Result<()> {
        let dir = Scratch::new()?;
        let file = dir.0.join("map.json");
        fs::write(
            &file,
            r#"{"schema_version":3,"structure":{
            "rules":{"diff":{"rhi":60,"vdd":"avdd","vss":"agnd","ref_node":"neg",
                             "vdiff_low":-0.1,"vdiff_high":0.1,"tx_ps":2}},"settings":{
            "rhi":100,"rlo":75,"low_ratio":0.2,"high_ratio":0.8},"ports":{
            "a2d":[{"port":"cmp","node":"pos","rule":"diff","vdiff_high":0.25}]
        }}}"#,
        )?;
        let path = file.to_string_lossy().into_owned();
        for args in [
            ["--ie-report".into(), "--connect".into(), path.clone()],
            ["--connect".into(), path, "--ie-report".into()],
        ] {
            let mut bytes = vec![];
            run(&args, &mut bytes)?;
            assert_eq!(
                String::from_utf8(bytes)?,
                concat!(
                    "ACMI dry-run boundaries=1\n",
                    "E2L port=cmp node=\"pos\" vdd=\"avdd\" vss=\"agnd\" ",
                    "ref_node=\"neg\" vdiff_low=-0.1 vdiff_high=0.25 ",
                    "rhi=60 rlo=75 rz=1000000000 low_ratio=0.2 high_ratio=0.8 ",
                    "trise_s=0e0 tfall_s=0e0 tx_s=2e-12 tx_x_s=0e0 min_span_v=0 x_policy=snap\n"
                )
            );
            let mut args = args.to_vec();
            args.extend(["--format".into(), "json".into()]);
            let mut bytes = Vec::new();
            run(&args, &mut bytes)?;
            let rows = json_rows(&bytes, "boundaries")?;
            assert_eq!(rows.len(), 1);
            let row = &rows[0];
            assert!(!row.contains_key("vsup"));
            assert_eq!(row["ref_node"], "neg");
            assert_eq!(row["vdiff_low"], "-0.1");
            assert_eq!(row["vdiff_high"], "0.25");
            assert_eq!(row["rhi"], "60");
            assert_eq!(row["tx_s"], "2e-12");
        }
        Ok(())
    }

    #[test]
    fn native_report_orders_scopes_and_prints_effective_values() -> Result<()> {
        let dir = Scratch::new()?;
        let file = dir.0.join("views.json");
        fs::write(
            &file,
            r#"{
            "views":{"top.Z":"svrnm","top.B":"rtl","top.A":"osdi"},
            "ie_cards":{
                "top.B":{"vsup":"auto","trise_ps":4,"x_policy":"x"},
                "top.C":{"rhi":40},
                "*":{"vsup":1.8,"rhi":80,"low_ratio":0.25,"high_ratio":0.75,"tr_ps":2}
            }
        }"#,
        )?;
        let mut bytes = vec![];
        run(
            &["--ie-report".into(), file.to_string_lossy().into_owned()],
            &mut bytes,
        )?;
        let text = String::from_utf8(bytes)?;
        let rows: Vec<_> = text.lines().collect();
        assert_eq!(rows.len(), 6);
        assert_eq!(rows[0], "IE dry-run instances=4");
        assert!(rows[1].starts_with("instance=* view=spice vsup=1.8 rhi=80 "));
        assert!(rows[2].starts_with("instance=top.A view=osdi vsup=1.8 rhi=80 "));
        assert_eq!(rows[3], "instance=top.B view=rtl vsup=auto rhi=80 rlo=50 rz=1000000000 low_ratio=0.25 high_ratio=0.75 trise_s=4e-12 tfall_s=2e-12 tx_s=0e0 tx_x_s=0e0 min_span_v=0 x_policy=x");
        assert!(rows[4].starts_with("instance=top.C view=spice vsup=1.8 rhi=40 "));
        assert!(rows[5].starts_with("instance=top.Z view=svrnm vsup=1.8 rhi=80 "));
        let mut bytes = Vec::new();
        run(
            &[
                "--format".into(),
                "json".into(),
                "--ie-report".into(),
                file.to_string_lossy().into_owned(),
            ],
            &mut bytes,
        )?;
        let json = json_rows(&bytes, "instances")?;
        assert_eq!(
            json.iter()
                .map(|row| row["instance"].as_str())
                .collect::<Vec<_>>(),
            ["*", "top.A", "top.B", "top.C", "top.Z"]
        );
        assert_eq!(json[1]["vsup"], "1.8");
        assert_eq!(json[2]["vsup"], "auto");
        assert_eq!(json[2]["view"], "rtl");
        assert_eq!(json[2]["trise_s"], "4e-12");
        assert_eq!(json[2]["tfall_s"], "2e-12");
        assert_eq!(json[2]["x_policy"], "x");
        assert_eq!(json[3]["rhi"], "40");
        Ok(())
    }

    #[test]
    fn acmi_plan_preserves_bit_order_and_groups_split_pins() -> Result<()> {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{
            "io":[{"out":"o","oe":"enable","in":"i","node":"pad"}],
            "a2d":[{"port":"sense","node":"cmp"}],
            "d2a":[{"port":"bus","nodes":["z","a"]}]
        }}}"#,
        )?;
        let plan = boundary_table(&map);
        let [Boundary::L2E(lo, 0), Boundary::L2E(hi, 1), Boundary::E2L(sense, 0), Boundary::Bidir { out, oe, input, .. }] =
            plan.as_slice()
        else {
            panic!("expected two drivers, one receiver and one split pad");
        };
        assert_eq!(
            [&lo.nodes[0], &hi.nodes[1], &sense.nodes[0], &out.nodes[0]].map(String::as_str),
            ["z", "a", "cmp", "pad"]
        );
        assert_eq!(
            [&out.name, &oe.name, &input.name].map(String::as_str),
            ["o", "enable", "i"]
        );
        Ok(())
    }

    #[test]
    fn acmi_real_pairs_and_eenet_arrays_keep_physical_boundaries() -> Result<()> {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{
            "io_udn":[{"port":"ee","nodes":["p0","p1"]}],
            "io_real":[{"v_out":"v","r_out":"r","v_in":"sense","node":"p","return":"n"}]
        }}}"#,
        )?;
        let mut bytes = vec![];
        for row in boundary_table(&map) {
            row.write(
                &mut Row {
                    out: &mut bytes,
                    format: Format::Table,
                },
                &map,
            )?;
            writeln!(bytes)?;
        }
        assert_eq!(
            String::from_utf8(bytes)?,
            concat!(
                "R2E port=v,r node=\"p\" return=\"n\"\n",
                "E2R port=sense node=\"p\" ref_node=\"n\"\n",
                "N2E port=ee[0] node=\"p0\" ref_node=\"0\"\n",
                "N2E port=ee[1] node=\"p1\" ref_node=\"0\"\n",
            )
        );
        Ok(())
    }

    #[test]
    fn dry_run_requires_only_a_map_and_rejects_simulation_options() -> Result<()> {
        let dir = Scratch::new()?;
        let file = dir.0.join("map.json");
        fs::write(
            &file,
            r#"{"schema_version":3,"structure":{
            "islands":{"die":"missing.sp"},
            "rules":{"rx":{"vdd":"dd","tx_ps":2}},"ports":{
            "a2d":[{"port":"sense","node":"cmp","island":"die","rule":"rx"}]
        }}}"#,
        )?;
        let path = file.to_string_lossy().into_owned();
        let mut bytes = vec![];
        run(
            &["--ie-report".into(), "--connect".into(), path.clone()],
            &mut bytes,
        )?;
        let text = String::from_utf8(bytes)?;
        assert!(text.starts_with("ACMI dry-run boundaries=1\nE2L port=sense island=die node=\"cmp\" vdd=\"dd\" vss=\"0\" "));
        assert!(text.contains(" tx_s=2e-12 "));
        for suffix in [
            &["--format"][..],
            &["--format", "csv"],
            &["--format", "json", "--format", "table"],
        ] {
            let mut args = vec!["--ie-report".into(), "--connect".into(), path.clone()];
            args.extend(suffix.iter().map(|s| s.to_string()));
            let mut bytes = Vec::new();
            assert!(run(&args, &mut bytes).is_err());
            assert!(bytes.is_empty());
        }
        for args in [
            vec!["--ie-report".into()],
            vec!["--ie-report".into(), path.clone()],
            vec!["--ie-report".into(), "--ie-report".into()],
            vec!["--connect".into(), "--ie-report".into(), path.clone()],
            vec![
                "--connect".into(),
                path,
                "--ie-report".into(),
                "--sweep".into(),
            ],
        ] {
            let mut bytes = vec![];
            assert!(run(&args, &mut bytes).is_err());
            assert!(bytes.is_empty());
        }
        Ok(())
    }

    #[test]
    fn acmi_dry_run_infers_all_crossings_from_sv() -> Result<()> {
        let dir = Scratch::new()?;
        let path = |name: &str| dir.0.join(name).to_string_lossy().into_owned();
        fs::write(path("dut.sv"),"module dut(output logic [1:0] d, input logic s, output logic o, en, input logic i, output real bias, input real sample, inout norton_net ee [0:1]); endmodule")?;
        fs::write(
            path("config.json"),
            r#"{"ie_cards":{"dut":{"vsup":"auto","rhi":75}}}"#,
        )?;
        fs::write(
            path("map.json"),
            r#"{"schema_version":3,"structure":{
        "domains":{"core":{"vdd":"dd","vss":"ret"}},"ports":{
        "acmi":[{"port":"d","nodes":["d0","d1"]},{"port":"s","node":"sense"},
        {"out":"o","oe":"en","in":"i","node":"pad"},
        {"port":"bias","node":"b","r_ohm":30},{"port":"sample","node":"a"},
        {"port":"ee","nodes":["x","y"]}]}}}"#,
        )?;
        let mut args = vec![
            "--ie-report".into(),
            "--connect".into(),
            path("map.json"),
            "--config".into(),
            path("config.json"),
            "--sv".into(),
            path("dut.sv"),
            "--top".into(),
            "dut".into(),
        ];
        let mut bytes = Vec::new();
        run(&args, &mut bytes)?;
        let text = String::from_utf8(bytes)?;
        let lines = text.lines().collect::<Vec<_>>();
        assert_eq!(lines[0], "ACMI dry-run boundaries=8");
        assert!(
            lines[1].starts_with(r#"L2E port=d[0] node="d0" vdd="dd" vss="ret" vsup=auto rhi=75 "#)
        );
        assert!(lines[2].starts_with("L2E port=d[1]"));
        assert!(lines[3].starts_with("E2L port=s "));
        assert!(lines[4].starts_with("Bidir out=o oe=en in=i "));
        assert!(lines[5].starts_with("R2E port=bias "));
        assert!(lines[6].starts_with("E2R port=sample "));
        assert!(lines[7].starts_with("N2E port=ee[0] "));
        assert!(lines[8].starts_with("N2E port=ee[1] "));

        // N2E pads select the return rail even for absolute Norton sources.
        fs::write(
            path("map.json"),
            r#"{"schema_version":3,"structure":{
            "domains":{"core":{"vdd":"vc","vss":"gc"},"io":{"vdd":"vi","vss":"0"}},"ports":{
            "acmi":[{"port":"d","nodes":["d0","d1"],"instance":"dut.core"},
                    {"port":"s","node":"sense","instance":"dut.io"},
                    {"out":"o","oe":"en","in":"i","node":"pad","domain":"io"},
                    {"port":"bias","node":"b"},{"port":"sample","node":"a"},
                    {"port":"ee","domain":"io","nodes":["x","y"]}]}}}"#,
        )?;
        args.extend(["--format".into(), "json".into()]);
        let mut bytes = Vec::new();
        run(&args, &mut bytes)?;
        let rows = json_rows(&bytes, "boundaries")?;
        assert_eq!(rows.len(), 8);
        for (row, line) in rows.iter().zip(&lines[1..]) {
            assert_eq!(row["kind"], line.split_whitespace().next().unwrap());
        }
        for (row, vdd) in rows.iter().zip(["vc", "vc", "vi", "vi"]) {
            assert_eq!(row["vdd"], vdd);
            assert_eq!(row["vsup"], "auto");
        }
        for row in &rows[4..] {
            assert!(
                !row.contains_key("vsup") && !row.contains_key("vdd") && !row.contains_key("vss")
            );
        }
        Ok(())
    }
}
