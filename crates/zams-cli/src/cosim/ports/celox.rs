//! Celox V4 binds unidirectional top-level ports. Adapt literal ANSI tops
//! in a scratch copy, keeping the original map names in reports and recordings.
use super::{
    boundary, check_ports, hierarchy, lower, tokens, BTreeMap, BTreeSet, Map, Mappings, Result,
};
use std::fmt::Write;

const STUB: &str = "COSIM-ACMI-BACKEND: Celox requires direct empty ANSI stubs with scalar named connections in one SV file. Use top-level ports or Xezim/Icarus for other hierarchies";
const UDN: &str = "COSIM-UDN-BACKEND: Celox supports a single direct scalar Norton or EEnet assignment per pad. Use io_real with v_in, g_out and j_out for resolved carriers";

pub(in crate::cosim) fn lower_source(
    src: &str,
    top: &str,
    map: &Map,
    aliases: &mut BTreeMap<String, String>,
) -> Result<Option<String>> {
    let words = tokens(src);
    let stubs: Mappings<'_> = map
        .d2a
        .iter()
        .map(|p| (p, "output"))
        .chain(map.a2d.iter().map(|p| (p, "input")))
        .filter(|(p, _)| p.name.contains('.'))
        .map(|(p, dir)| {
            (
                p.name.as_str(),
                (
                    if dir == "output" { "d2a" } else { "a2d" },
                    dir,
                    p.nodes.len(),
                ),
            )
        })
        .collect();
    let udn = map.udn != 0 && (words.contains(&"norton_net") || words.contains(&"EEnet"));
    if stubs.is_empty() && !udn {
        return Ok(None);
    }
    let unsupported = if udn { UDN } else { STUB };
    if words.windows(2).any(|w| w[0] == "`" && w[1] != "timescale") {
        return Err(unsupported.into());
    }
    let modules = hierarchy::modules(&words);
    let module = modules.get(top).copied().flatten().ok_or(unsupported)?;
    let (header, close, body) = match module {
        ["module", _, close @ ";", body @ ..] => (&[][..], *close, body),
        ["module", _, "(", tail @ ..] => {
            let end = boundary(tail, &[")"]);
            let Some([close @ ")", ";", body @ ..]) = tail.get(end..) else {
                return Err(unsupported.into());
            };
            (&tail[..end], *close, body)
        }
        _ => return Err(unsupported.into()),
    };
    let mut edits = Vec::new();
    if !stubs.is_empty() {
        // The ordinary hierarchy checker verifies directions, connections
        // and that the selected leaf has no digital implementation.
        check_ports(&words, top, &stubs, &BTreeMap::new(), false)?;
        let mut ports = String::new();
        let mut instances = BTreeSet::new();
        for (&path, &(_, dir, width)) in &stubs {
            let (instance, _) = path.split_once('.').unwrap();
            if width != 1 || path.matches('.').count() != 1 {
                return Err(STUB.into());
            }
            instances.insert(instance);
            let alias = format!("__zams_acmi_{}", aliases.len());
            if words.contains(&alias.as_str()) {
                return Err(STUB.into());
            }
            if !header.is_empty() || !ports.is_empty() {
                ports.push_str(", ");
            }
            write!(ports, "{dir} logic {alias}")?;
            aliases.insert(path.into(), alias);
        }
        let replacement = if close == ";" {
            format!("({ports});")
        } else {
            format!("{ports})")
        };
        edits.push((close, replacement));
        for instance in instances {
            let mut declarations = body
                .windows(3)
                .enumerate()
                .filter(|(_, w)| w[1] == instance && w[2] == "(" && modules.contains_key(w[0]));
            let (start, _) = declarations.next().ok_or(STUB)?;
            if declarations.next().is_some() {
                return Err(STUB.into());
            }
            let args = &body[start + 3..];
            let end = boundary(args, &[")"]);
            if !args[end..].starts_with(&[")", ";"]) {
                return Err(STUB.into());
            }
            let mut assignments = String::new();
            let mut rest = &args[..end];
            while !rest.is_empty() {
                let [".", pin, "(", net, ")", tail @ ..] = rest else {
                    return Err(STUB.into());
                };
                let key = format!("{instance}.{pin}");
                let alias = aliases.get(&key).ok_or(STUB)?;
                match stubs[key.as_str()].1 {
                    "output" => writeln!(assignments, "assign {alias} = {net};")?,
                    _ => writeln!(assignments, "assign {net} = {alias};")?,
                }
                rest = tail.strip_prefix(&[","]).unwrap_or(tail);
            }
            lower::replace(&mut edits, &body[start..start + 3 + end + 2], assignments);
        }
    }
    if udn {
        // Consume only the package import and the selected top's direct
        // contributions. Keep unrelated digital logic in the original scope.
        for w in words.windows(6) {
            if w == ["import", "zams_norton_pkg", ":", ":", "*", ";"] {
                lower::replace(&mut edits, w, String::new());
            }
        }
        for (name, &size) in &map.udn_shapes {
            if size != 0
                || ["__g", "__j", "__up", "__down", "__c"]
                    .iter()
                    .any(|suffix| words.contains(&format!("{name}{suffix}").as_str()))
            {
                return Err(UDN.into());
            }
            let decl = header
                .windows(3)
                .find(|w| *w == ["inout", "norton_net", name] || *w == ["inout", "EEnet", name])
                .ok_or(UDN)?;
            let ee = decl[1] == "EEnet";
            let extra = if ee {
                format!(", output real {name}__up, output real {name}__down, output real {name}__c")
            } else {
                String::new()
            };
            lower::replace(
                &mut edits,
                decl,
                format!("input real {name}, output real {name}__g, output real {name}__j{extra}"),
            );
            let en = format!("__zams_{name}_en");
            if words.contains(&en.as_str()) {
                return Err(UDN.into());
            }
            lower_driver(src, body, name, &en, ee, &mut edits)?;
        }
    }
    super::apply_edits(src, edits).map(Some)
}

fn lower_driver<'a>(
    src: &str,
    body: &[&'a str],
    name: &str,
    en: &str,
    ee: bool,
    edits: &mut Vec<(&'a str, String)>,
) -> Result<()> {
    let mut driven = false;
    for (i, &word) in body.iter().enumerate() {
        if word != name {
            continue;
        }
        if body[i + 1..].starts_with(&[".", "V"]) {
            lower::replace(edits, &body[i..i + 3], name.to_owned());
            continue;
        }
        if driven
            || !body[..i].ends_with(&["assign"])
            || !hierarchy::module_items(body).any(|start| start == i - 1)
        {
            return Err(UDN.into());
        }
        let ["=", ctor, "(", args @ ..] = &body[i + 1..] else {
            return Err(UDN.into());
        };
        let end = boundary(args, &[")"]);
        if !args[end..].starts_with(&[")", ";"]) {
            return Err(UDN.into());
        }
        // Replacing the whole assignment would swallow a second edit
        // for a pad read. Feedback must go through a separate wire.
        if args[..end].windows(2).any(|w| w == [".", "V"]) {
            return Err(UDN.into());
        }
        let fields = arguments(src, &args[..end])?;
        let mut extra = String::new();
        if ee {
            let (up, down, cap) = match (*ctor, fields.as_slice()) {
                ("ee_supply", [_, a, r, c]) => (
                    format!("(1.0 * ({a})) / ({r})"),
                    format!("(1.0 - ({a})) / ({r})"),
                    *c,
                ),
                ("ee_abs", [_, _, _, c]) => ("0.0".into(), "0.0".into(), *c),
                _ => ("0.0".into(), "0.0".into(), "0.0"),
            };
            extra = format!(
                "assign {name}__up = ({en} === 1'b1) ? {up} : 0.0;\n\
                 assign {name}__down = ({en} === 1'b1) ? {down} : 0.0;\n\
                 assign {name}__c = {cap};"
            );
        }
        let (enable, g, j) = match (*ctor, fields.as_slice()) {
            ("ee_supply", [en, _, _, _]) => (*en, "0.0".into(), "0.0".into()),
            ("ee_abs", [en, v, r, _]) | ("norton_thv", [en, v, r]) => (
                *en,
                format!("1.0 / ({r})"),
                format!("(1.0 * ({v})) / ({r})"),
            ),
            ("norton_isrc", [en, j]) => (*en, "0.0".into(), format!("({j})")),
            _ => return Err(UDN.into()),
        };
        // Match the one-bit formal. An unknown enable must fail the
        // runner's nonnegative conductance check, never release a pad.
        let text = format!(
            "wire {en} = ({enable}); {extra}\n\
                     assign {name}__g = ({en} === 1'b1) ? {g} : ({en} === 1'b0) ? 0.0 : -1.0;\n\
                     assign {name}__j = ({en} === 1'b1) ? {j} : 0.0"
        );
        lower::replace(edits, &body[i - 1..i + 5 + end], text);
        driven = true;
    }
    if !driven {
        return Err(UDN.into());
    }

    Ok(())
}

// Keep expressions in their original scope and preserve literal punctuation.
fn arguments<'a>(src: &'a str, mut args: &[&str]) -> Result<Vec<&'a str>> {
    let mut fields = Vec::new();
    while !args.is_empty() {
        let n = boundary(args, &[","]);
        if n == 0 {
            return Err(UDN.into());
        }
        let start = args[0].as_ptr() as usize - src.as_ptr() as usize;
        let stop = args[n - 1].as_ptr() as usize - src.as_ptr() as usize + args[n - 1].len();
        fields.push(&src[start..stop]);
        args = args.get(n + 1..).unwrap_or_default();
    }

    Ok(fields)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_direct_norton_drivers_without_inline_pad_reads_are_lowered() -> Result<()> {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#,
        )?;
        let lower = |body: &str| {
            let src = format!("module d(inout norton_net pad); {body} endmodule");
            lower_source(&src, "d", &map, &mut BTreeMap::new())
        };
        for driver in [
            "assign pad = norton_thv(1, pad.V, 200.0);",
            "generate if (0) begin assign pad = norton_thv(1, 1.2, 200.0); end endgenerate",
            "if (0) assign pad = norton_isrc(1, 0.01);",
        ] {
            assert_eq!(lower(driver).unwrap_err().to_string(), UDN);
        }
        let text =
            lower("real v; assign v = pad.V; assign pad = norton_thv(1, v, 200.0);")?.unwrap();
        assert!(text.contains("assign v = pad;"));
        Ok(())
    }

    #[test]
    fn portless_stub_top_gets_a_new_port_list() -> Result<()> {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"u.vin","node":"in"}]}}}"#,
        )?;
        for top in ["module d;", "module d();"] {
            let src = format!(
                "module stub(input logic vin); endmodule
                {top} logic s; stub u(.vin(s)); endmodule"
            );
            let text = lower_source(&src, "d", &map, &mut BTreeMap::new())?.unwrap();
            assert!(
                text.contains("module d(output logic __zams_acmi_0);"),
                "{text}"
            );
        }
        Ok(())
    }
}
