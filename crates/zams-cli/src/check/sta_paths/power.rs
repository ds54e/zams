//! Liberty supply names refer to voltage_map entries. Signal associations
//! refer to the cell's physical pg_pin, which may have a different name.
use super::{BTreeMap, BTreeSet, Result};
use std::fmt::Write as _;

#[derive(Clone)]
pub struct Rail {
    pub node: String,
    pub volts: f64,
}

#[derive(Default)]
struct CellPower {
    voltage_names: BTreeMap<String, String>,
    types: BTreeMap<String, String>,
    related: BTreeMap<String, String>,
    internal: BTreeSet<String>,
    buses: BTreeSet<String>,
    bundles: BTreeMap<String, Vec<String>>,
}

#[derive(Default)]
pub struct Power {
    rails: BTreeMap<String, Rail>,
    cells: BTreeMap<String, CellPower>,
}

pub struct Supplies {
    pub nodes: BTreeMap<String, String>,
    primary: BTreeMap<String, Rail>,
    related: BTreeMap<String, String>,
}

fn name(s: &str) -> &str {
    s.trim().trim_matches('"')
}

impl Power {
    // The caller has stripped comments. Keep quoted values opaque, including
    // escaped quotes, and only accept attributes in their enclosing group.
    pub fn parse(lib: &str) -> Result<Self> {
        let mut power = Self::default();
        let mut groups = Vec::new();
        let mut start = 0;
        let mut word = None;
        let mut power_attr = None;
        let mut quoted = false;
        let mut chars = lib.char_indices();
        while let Some((i, c)) = chars.next() {
            if !quoted && (c.is_ascii_alphanumeric() || c == '_') {
                word.get_or_insert(i);
                continue;
            }
            // A missing semicolon can hide a power attribute in the
            // preceding statement or turn it into the next group header.
            if let Some(begin) = word.take() {
                let key = &lib[begin..i];
                if matches!(
                    key,
                    "voltage_map" | "voltage_name" | "pg_type" | "related_power_pin"
                ) {
                    if !lib[start..begin].trim().is_empty() {
                        return Err(format!("missing semicolon before Liberty {key}").into());
                    }
                    power_attr = Some(key);
                }
            }
            match c {
                '\\' if quoted => {
                    chars.next();
                    continue;
                }
                '"' => {
                    quoted = !quoted;
                    continue;
                }
                ';' | '{' | '}' if !quoted => (),
                _ => continue,
            }
            let statement = lib[start..i].trim();
            start = i + 1;
            if c == '{' {
                if let Some(key) = power_attr {
                    return Err(format!("missing semicolon after Liberty {key}").into());
                }
                let (kind, args) = statement.split_once('(').unwrap_or((statement, ""));
                groups.push((kind.trim(), name(args.trim_end_matches(')'))));
            } else {
                power_attr = None;
                // A final attribute before '}' need not have a semicolon.
                power.attribute(&groups, statement)?;
                if c == '}' {
                    groups.pop().ok_or("unbalanced Liberty group")?;
                }
            }
        }
        if quoted || !groups.is_empty() {
            return Err("unterminated Liberty group or string".into());
        }
        Ok(power)
    }

    fn attribute(&mut self, groups: &[(&str, &str)], statement: &str) -> Result<()> {
        if let Some((kind, args)) = statement.split_once('(') {
            match (groups, kind.trim()) {
                ([("library", _)], "voltage_map") => {
                    let (rail, value) = args
                        .strip_suffix(')')
                        .and_then(|s| s.split_once(','))
                        .ok_or("invalid Liberty voltage_map")?;
                    let rail = name(rail).to_ascii_lowercase();
                    let volts = name(value).parse::<f64>()?;
                    if rail.is_empty() || !volts.is_finite() || volts < 0. {
                        return Err("invalid Liberty voltage_map".into());
                    }
                    // Use internal node IDs, never insert Liberty names into SPICE.
                    let node = format!("rail{}", self.rails.len());
                    if self
                        .rails
                        .insert(rail.clone(), Rail { node, volts })
                        .is_some()
                    {
                        return Err(format!("duplicate Liberty voltage_map for {rail}").into());
                    }
                    return Ok(());
                }
                ([("library", _), ("cell", cell), ("bundle", bundle)], "members") => {
                    let members = args
                        .strip_suffix(')')
                        .ok_or("invalid bundle members")?
                        .split(',')
                        .map(|s| name(s).to_ascii_lowercase())
                        .collect();
                    self.cells
                        .entry(cell.to_ascii_lowercase())
                        .or_default()
                        .bundles
                        .insert(bundle.to_ascii_lowercase(), members);
                    return Ok(());
                }
                _ => (),
            }
        }
        let Some((attr, value)) = statement.split_once(':') else {
            return Ok(());
        };
        let attr = attr.trim();
        if attr == "direction" && name(value).eq_ignore_ascii_case("internal") {
            if let [("library", _), ("cell", cell), .., ("pin", pin)] = groups {
                self.cells
                    .entry(cell.to_ascii_lowercase())
                    .or_default()
                    .internal
                    .insert(pin.to_ascii_lowercase());
            }
            return Ok(());
        }
        if !matches!(attr, "voltage_name" | "pg_type" | "related_power_pin") {
            return Ok(());
        }
        let [("library", _), ("cell", cell), path @ ..] = groups else {
            return Err(format!("misplaced Liberty {attr}").into());
        };
        let info = self.cells.entry(cell.to_ascii_lowercase()).or_default();
        let (map, pin) = match (path, attr) {
            ([("pg_pin", pin)], "voltage_name") => (&mut info.voltage_names, pin),
            ([("pg_pin", pin)], "pg_type") => (&mut info.types, pin),
            ([("pin", pin)] | [("bus" | "bundle", _), ("pin", pin)], "related_power_pin") => {
                (&mut info.related, pin)
            }
            ([(group @ ("bus" | "bundle"), pin)], "related_power_pin") => {
                if *group == "bus" {
                    info.buses.insert(pin.to_ascii_lowercase());
                } else {
                    info.bundles.entry(pin.to_ascii_lowercase()).or_default();
                }
                (&mut info.related, pin)
            }
            _ => return Err(format!("misplaced Liberty {attr} in {cell}").into()),
        };
        if pin.is_empty() || pin.contains(',') || name(value).is_empty() {
            return Err(format!("invalid {attr} on {cell}/{pin}").into());
        }
        if map
            .insert(pin.to_ascii_lowercase(), name(value).to_ascii_lowercase())
            .is_some()
        {
            return Err(format!("duplicate {attr} on {cell}/{pin}").into());
        }
        Ok(())
    }

    pub fn stamp(&self, header: &mut String) -> Result<()> {
        for Rail { node, volts } in self.rails.values() {
            if *volts > 0. {
                writeln!(header, "V{node} {node} 0 {volts:e}")?;
            }
        }
        Ok(())
    }

    pub fn multi_rail(&self, nominal: f64) -> bool {
        self.rails
            .values()
            .any(|r| r.volts > 0. && r.volts != nominal)
    }

    pub fn bind(
        &self,
        cell: &str,
        formals: &[String],
        signals: &[&str],
        nominal: f64,
    ) -> Result<Supplies> {
        let empty = CellPower::default();
        let info = self.cells.get(&cell.to_ascii_lowercase()).unwrap_or(&empty);
        let pins: BTreeSet<_> = formals.iter().map(|s| s.to_ascii_lowercase()).collect();
        if pins.len() != formals.len() {
            return Err("duplicate formal port".into());
        }
        for signal in signals {
            if !pins.contains(&signal.to_ascii_lowercase()) {
                return Err(format!("missing formal {signal}").into());
            }
        }
        for (pin, voltage) in &info.voltage_names {
            if !self.rails.contains_key(voltage) {
                return Err(format!("missing Liberty voltage_map for {cell}/{pin}").into());
            }
        }
        for (pin, kind) in &info.types {
            if kind == "primary_power" && !pins.contains(pin) {
                return Err(format!("missing primary supply {cell}/{pin}").into());
            }
        }
        let default = Rail {
            node: "vdd".into(),
            volts: nominal,
        };
        let mut nodes = BTreeMap::new();
        let mut primary = BTreeMap::new();
        let mut positive_wells = Vec::new();
        let mut mapped = true;
        for pin in &pins {
            if signals.iter().any(|s| s.eq_ignore_ascii_case(pin)) {
                continue;
            }
            let kind = info.types.get(pin).map(String::as_str);
            let rail = self.rails.get(info.voltage_names.get(pin).unwrap_or(pin));
            let well = match kind {
                Some("nwell" | "deepnwell") => Some(true),
                Some("pwell" | "deeppwell") => Some(false),
                None if pin == "vpb" || pin == "vnw" => Some(true),
                None if pin == "vnb" || pin == "vpw" => Some(false),
                _ => None,
            };
            if let Some(positive) = well {
                // SKY130 labels VNB nwell and VPB pwell. A mapped bias
                // voltage takes precedence over either naming convention.
                match rail {
                    Some(r) if r.volts > 0. => {
                        nodes.insert(pin.clone(), r.node.clone());
                    }
                    None if positive => positive_wells.push(pin),
                    _ => {
                        nodes.insert(pin.clone(), "0".into());
                    }
                }
                continue;
            }
            let positive = kind == Some("primary_power")
                || matches!(
                    pin.as_str(),
                    "vdd" | "vcc" | "vpwr" | "vdd!" | "vddio" | "vddcore"
                );
            let ground = kind == Some("primary_ground")
                || matches!(
                    pin.as_str(),
                    "vss" | "gnd" | "vgnd" | "vss!" | "vssio" | "vsscore"
                );
            if rail.is_some_and(|r| (r.volts == 0. && positive) || (r.volts > 0. && ground)) {
                return Err(format!("invalid supply on {cell}/{pin}").into());
            }
            if ground || rail.is_some_and(|r| r.volts == 0.) {
                nodes.insert(pin.clone(), "0".into());
            } else if positive || rail.is_some() {
                let supply = rail.unwrap_or(&default);
                nodes.insert(pin.clone(), supply.node.clone());
                mapped &= rail.is_some();
                primary.insert(pin.clone(), supply.clone());
            }
        }
        if (primary.is_empty() || !mapped) && (primary.len() > 1 || self.multi_rail(nominal)) {
            return Err(format!("missing Liberty voltage_map for {cell} primary supplies").into());
        }
        if !positive_wells.is_empty() {
            let supply = primary.values().next().unwrap_or(&default);
            if primary.values().any(|r| r.volts != supply.volts) {
                return Err(
                    format!("ambiguous well supply for {cell}, specify voltage_map").into(),
                );
            }
            for pin in positive_wells {
                nodes.insert(pin.clone(), supply.node.clone());
            }
        }
        let mut related = BTreeMap::new();
        for (signal, pg) in &info.related {
            if info.internal.contains(signal) {
                continue;
            }
            let members = if info.buses.contains(signal) {
                let prefix = format!("{signal}[");
                pins.iter()
                    .filter(|p| *p == signal || p.starts_with(&prefix))
                    .cloned()
                    .collect()
            } else if let Some(members) = info.bundles.get(signal) {
                members.clone()
            } else {
                vec![signal.clone()]
            };
            if members.is_empty() || !primary.contains_key(pg) {
                return Err(format!("unresolved related_power_pin {pg} on {cell}/{signal}").into());
            }
            for pin in members {
                if info.internal.contains(&pin) {
                    continue;
                }
                if !pins.contains(&pin)
                    || nodes.contains_key(&pin)
                    || related
                        .insert(pin.clone(), pg.clone())
                        .is_some_and(|prev| prev != *pg)
                {
                    return Err(format!("invalid related_power_pin on {cell}/{pin}").into());
                }
            }
        }
        if primary.is_empty() {
            primary.insert("vdd".into(), default);
        }
        Ok(Supplies {
            nodes,
            primary,
            related,
        })
    }
}

impl Supplies {
    pub fn signal(&self, cell: &str, pin: &str, output: bool) -> Result<Rail> {
        if let Some(pg) = self.related.get(&pin.to_ascii_lowercase()) {
            return Ok(self.primary[pg].clone());
        }
        let first = self.primary.values().next().ok_or("missing supply")?;
        if self.primary.len() == 1 {
            return Ok(first.clone());
        }
        if self.related.is_empty() {
            if self.primary.values().all(|rail| rail.volts == first.volts) {
                return Ok(first.clone());
            }
            if self.primary.len() == 2
                && self.primary.contains_key("vddio")
                && self.primary.contains_key("vddcore")
            {
                return Ok(self.primary[if output { "vddcore" } else { "vddio" }].clone());
            }
        }
        Err(format!("ambiguous supply for {cell}/{pin}, specify related_power_pin").into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bind(maps: &str, body: &str, pins: &[&str]) -> Result<Supplies> {
        let lib = format!("library(test) {{ {maps} cell(LS) {{ {body} }} }}");
        Power::parse(&lib)?.bind(
            "LS",
            &pins.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            &[],
            3.3,
        )
    }

    #[test]
    fn primary_supplies_need_maps_but_bias_pins_do_not() {
        for pins in [&["VDD"][..], &[]] {
            assert!(bind("voltage_map(VDDIO, 1.2);", "", pins).is_err());
        }
        for maps in ["", "voltage_map(VDDIO, 3.3);"] {
            assert!(bind(maps, "", &["VDD", "VDDIO"]).is_err());
            assert!(bind(
                maps,
                "pg_pin(other) {pg_type: primary_power;}",
                &["other", "VDDIO"]
            )
            .is_err());
        }
        assert!(bind(
            "voltage_map(VDD, 3.3);",
            "pg_pin(VDD) {voltage_name: absent}",
            &["VDD"]
        )
        .is_err());
        let supply = bind("", "", &["VDD", "VPB", "VNB", "VSS"]).unwrap();
        assert_eq!(supply.signal("LS", "A", false).unwrap().volts, 3.3);
        assert_eq!(supply.nodes["vpb"], "vdd");
        assert_eq!(supply.nodes["vnb"], "0");
    }

    #[test]
    fn unmapped_positive_wells_follow_the_cell_supply() {
        let supply = bind("voltage_map(VDD, 1.2);", "", &["VDD", "VPB", "VNB", "VSS"]).unwrap();
        assert_eq!(supply.signal("LS", "A", false).unwrap().volts, 1.2);
        assert_eq!(supply.nodes["vpb"], supply.nodes["vdd"]);
        assert_eq!(supply.nodes["vnb"], "0");

        let pins = ["VDDCORE", "VDDIO", "BIAS"];
        let body = "pg_pin(BIAS) {pg_type: nwell;}";
        let maps = "voltage_map(VDDCORE, 1.2); voltage_map(VDDIO, 3.3);";
        assert!(bind(maps, body, &pins).is_err());
        let same = bind(&maps.replace("3.3", "1.2"), body, &pins).unwrap();
        assert_eq!(same.nodes["bias"], same.nodes["vddcore"]);
    }

    #[test]
    fn sky130_well_voltages_override_pg_types() {
        // sky130_fd_sc_hd__tt_025C_1v80.lib maps VNB to ground and VPB
        // to the positive rail despite the nwell/pwell type labels.
        let maps = "voltage_map(VGND, 0); voltage_map(VNB, 0);
                    voltage_map(VPB, 1.8); voltage_map(VPWR, 1.8);";
        let body = r#"pg_pin(VGND) {pg_type: "primary_ground"; voltage_name: "VGND";}
                      pg_pin(VNB) {pg_type: "nwell"; voltage_name: "VNB";}
                      pg_pin(VPB) {pg_type: "pwell"; voltage_name: "VPB";}
                      pg_pin(VPWR) {pg_type: "primary_power"; voltage_name: "VPWR";}"#;
        let pins = ["VGND", "VNB", "VPB", "VPWR"];
        let supply = bind(maps, body, &pins).unwrap();
        assert_eq!(supply.nodes["vnb"], "0");
        assert_eq!(supply.nodes["vpb"], "rail2");
        assert_eq!(supply.signal("LS", "A", false).unwrap().volts, 1.8);
        assert!(bind(&maps.replace("VPWR, 1.8", "VPWR, 0"), body, &pins).is_err());
        assert!(bind(&maps.replace("VGND, 0", "VGND, 1.8"), body, &pins).is_err());
    }

    #[test]
    fn internal_clock_gate_pins_need_no_spice_port() {
        for body in [
            "pin(M0) {direction : internal; related_power_pin : VDD;}",
            r#"pin(M0) {related_power_pin : "VDD"; direction : "internal";}"#,
        ] {
            let supply = bind("", body, &["CLK", "GATE", "GCLK", "VDD"]).unwrap();
            assert!(supply.related.is_empty());
        }
    }

    #[test]
    fn unterminated_attribute_cannot_hide_a_voltage_map() {
        for prefix in ["nom_voltage : 3.3\n", "voltage_unit : \"1V\"", "other(1) "] {
            let maps = format!("{prefix}voltage_map (VDD, 1.2);");
            assert!(bind(&maps, "", &["VDD"]).is_err());
        }
        let maps = r#"comment : "ignore voltage_map (VDD, 1.2)"; voltage_map(VDD, 3.3);"#;
        assert!(bind(maps, "", &["VDD"]).is_ok());
        assert!(bind("voltage_map(VDD, 1.2)", "", &["VDD"]).is_err());
    }

    #[test]
    fn missing_separators_cannot_hide_power_attributes() {
        let maps = "voltage_map(VDDCORE, 1.2); voltage_map(VDDIO, 3.3);";
        let pins = ["A", "VDDCORE", "VDDIO"];
        for body in [
            "pin(A) {direction : input related_power_pin : VDDCORE;}",
            "pg_pin(VDDCORE) {other : 1 voltage_name : VDDIO;}",
            "pg_pin(VDDIO) {other : 1 pg_type : primary_power;}",
            "pin(A) {related_power_pin : VDDCORE timing() {}}",
        ] {
            assert!(bind(maps, body, &pins).is_err(), "{body}");
        }
        let body = r#"pin(A) {comment : "ignore \"related_power_pin\" and pg_type";
                              direction : input; related_power_pin : VDDCORE;}"#;
        let supply = bind(maps, body, &pins).unwrap();
        assert_eq!(supply.signal("LS", "A", false).unwrap().volts, 1.2);
    }

    #[test]
    fn partial_and_nested_power_associations_do_not_guess_a_direction() {
        let maps = "voltage_map(VDDCORE, 1.2); voltage_map(VDDIO, 3.3);";
        let pins = ["A[0]", "Y", "VDDCORE", "VDDIO"];
        for group in [
            "pin(A[0]) {related_power_pin: VDDCORE}",
            "bus(A) {related_power_pin: VDDCORE;}",
            "bus(A) {pin(A[0]) {related_power_pin: VDDCORE}}",
            "bundle(B) {members(A[0]); related_power_pin: VDDCORE}",
            "bundle(B) {pin(A[0]) {related_power_pin: VDDCORE;}}",
        ] {
            let supplies = bind(maps, group, &pins).unwrap();
            assert_eq!(supplies.signal("LS", "A[0]", false).unwrap().volts, 1.2);
            assert!(supplies.signal("LS", "Y", true).is_err());
            let both = format!("{group} pin(Y) {{related_power_pin: VDDIO}}");
            assert_eq!(
                bind(maps, &both, &pins)
                    .unwrap()
                    .signal("LS", "Y", true)
                    .unwrap()
                    .volts,
                3.3
            );
        }
        for group in [
            "timing() {related_power_pin: VDDIO;}",
            "bundle(B) {related_power_pin: VDDIO;}",
            "pin(unknown) {related_power_pin: VDDIO;}",
        ] {
            assert!(bind(maps, group, &pins).is_err());
        }
    }
}
