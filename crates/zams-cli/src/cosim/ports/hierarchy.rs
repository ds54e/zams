//! Resolve only the instance paths requested by the map. Keep the actual
//! expressions in SV, including concatenations, selects and parameter overrides.
use super::{
    after_header_imports_and_parameters, after_parameters, boundary, check_module, sv_name,
    BTreeMap, Checked, Mappings, Result,
};

type Words<'a> = &'a [&'a str];

pub(super) struct Leaf<'a> {
    module: &'a str,
    actuals: Words<'a>,
    pub overridden: bool,
}

impl Leaf<'_> {
    // Directions in the map are from the digital side. Reverse the
    // declaration for inference and the expectation for explicit pins.
    pub fn directions<'a>(
        &self,
        name: &str,
        actual: &'a str,
        expected: &'a str,
    ) -> Result<(&'a str, &'a str)> {
        let reverse = |direction| match direction {
            "input" => Ok("output"),
            "output" => Ok("input"),
            _ => Err(format!(
                "expected input or output on analog port {}.{name}",
                self.module
            )),
        };
        if expected.is_empty() {
            Ok((reverse(actual)?, expected))
        } else {
            Ok((actual, reverse(expected)?))
        }
    }

    pub fn check_connection(&self, name: &str, position: usize) -> Result<()> {
        let mut args = self.actuals;
        let mut index = 0;
        let mut connected = None;
        let mut wildcard = false;
        let named = args.starts_with(&["."]);
        while !args.is_empty() {
            let comma = boundary(args, &[","]);
            let arg = &args[..comma];
            if arg.starts_with(&["."]) != named {
                return Err(format!("mixed named and positional connections for {name}").into());
            }
            match arg {
                [".", "*"] if wildcard => return Err("duplicate wildcard connection".into()),
                [".", "*"] => wildcard = true,
                [".", pin, tail @ ..] if sv_name(pin) == name => {
                    let present = match tail {
                        [] => true, // implicit .pin
                        ["(", expr @ .., ")"] => !expr.is_empty(),
                        _ => return Err(format!("invalid connection for {name}").into()),
                    };
                    if connected.replace(present).is_some() {
                        return Err(format!("duplicate connection for {name}").into());
                    }
                }
                [".", ..] => (),
                _ if index == position => connected = Some(!arg.is_empty()),
                _ => (),
            }
            index += 1;
            args = args.get(comma + 1..).unwrap_or_default();
        }
        if !connected.unwrap_or(wildcard) {
            return Err(format!("unconnected analog port {name}").into());
        }
        Ok(())
    }
}

// A duplicate definition is ambiguous even if its first header happens to fit.
pub(super) fn modules(mut words: Words<'_>) -> BTreeMap<&str, Option<Words<'_>>> {
    let mut modules = BTreeMap::new();
    while let Some(start) = words
        .iter()
        .position(|w| matches!(*w, "module" | "macromodule"))
    {
        words = &words[start..];
        let Some(end) = words.iter().position(|w| *w == "endmodule") else {
            break;
        };
        let decl = &words[..=end];
        let name = match decl {
            [_, "static" | "automatic", name, ..] | [_, name, ..] => *name,
            _ => break,
        };
        modules
            .entry(sv_name(name))
            .and_modify(|m| *m = None)
            .or_insert(Some(decl));
        words = &words[end + 1..];
    }
    modules
}

// Only unconditional module items can be lowered without elaborating SV.
pub(super) fn module_items(body: Words<'_>) -> impl Iterator<Item = usize> + '_ {
    let mut depth = 0usize;
    (0..body.len()).filter(move |&i| {
        match body[i] {
            "begin" | "generate" | "case" | "casez" | "casex" | "fork" => depth += 1,
            "end" | "endgenerate" | "endcase" | "join" | "join_any" | "join_none" => {
                depth = depth.saturating_sub(1)
            }
            _ => (),
        }
        depth == 0
            && matches!(
                &body[..i],
                [] | [
                    ..,
                    ";" | "end"
                        | "endcase"
                        | "endgenerate"
                        | "endfunction"
                        | "endtask"
                        | "join"
                        | "join_none"
                        | "join_any"
                ] | [.., "end", ":", _]
            )
    })
}

// Only unconditional module-scope instances have a simple, stable path.
// Do not mistake a procedure, an inactive generate arm or an array for one.
fn child<'a>(
    decl: Words<'a>,
    name: &str,
    modules: &BTreeMap<&str, Option<Words<'a>>>,
) -> Result<Leaf<'a>> {
    let header = match decl {
        [_, "static" | "automatic", _, tail @ ..] | [_, _, tail @ ..] => tail,
        _ => return Err("invalid module declaration".into()),
    };
    let header = after_header_imports_and_parameters(header);
    let body = &header[boundary(header, &[";"])..];
    let mut found = None;
    for i in module_items(body) {
        let word = body[i];
        if !modules.contains_key(sv_name(word)) {
            continue;
        }
        let rest = &body[i + 1..];
        let mut instances = after_parameters(rest);
        while let [instance, "(", args @ ..] = instances {
            let end = boundary(args, &[")"]);
            let Some([delimiter @ ("," | ";"), tail @ ..]) = args.get(end + 1..) else {
                break;
            };
            if sv_name(instance) == name {
                let leaf = Leaf {
                    module: sv_name(word),
                    actuals: &args[..end],
                    overridden: rest.starts_with(&["#"]),
                };
                if found.replace(leaf).is_some() {
                    return Err(format!("ambiguous instance {name}").into());
                }
            }
            if *delimiter == ";" {
                break;
            }
            instances = tail;
        }
    }
    found.ok_or_else(|| format!("missing or unsupported module instance {name}").into())
}

pub(super) fn check_ports<'a>(
    words: &[&'a str],
    top: &str,
    mapped: &Mappings<'_>,
    udn: &BTreeMap<String, usize>,
    portable: bool,
) -> Result<Checked<'a>> {
    if !mapped.keys().any(|name| name.contains('.')) {
        return check_module(words, top, mapped, udn, portable, None);
    }
    let mut root = Mappings::new();
    let mut paths = BTreeMap::<_, Mappings>::new();
    for (&name, &entry) in mapped {
        if let Some((path, pin)) = name.rsplit_once('.') {
            paths.entry(path).or_default().insert(pin, entry);
        } else {
            root.insert(name, entry);
        }
    }
    let mut checked = check_module(words, top, &root, udn, portable, None)?;
    let modules = modules(words);
    let definition = |name: &str| {
        modules
            .get(name)
            .copied()
            .flatten()
            .ok_or_else(|| format!("missing or ambiguous module {name}"))
    };
    for (path, pins) in paths {
        let resolve = || -> Result<_> {
            let mut segments = path.split('.');
            let mut leaf = child(definition(top)?, segments.next().unwrap(), &modules)?;
            for instance in segments {
                leaf = child(definition(leaf.module)?, instance, &modules)?;
            }
            let checked = check_module(
                definition(leaf.module)?,
                leaf.module,
                &pins,
                &BTreeMap::new(),
                false,
                Some(&leaf),
            )?;
            Ok((checked.inferred, checked.real, checked.ranges))
        };
        let (inferred, real, ranges) =
            resolve().map_err(|e| format!("COSIM-SV-TOP: {top}.{path}: {e}"))?;
        for (pin, bounds) in ranges {
            checked.ranges.insert(format!("{path}.{pin}"), bounds);
        }
        for (pin, kind) in inferred {
            checked.inferred.insert(format!("{path}.{pin}"), kind);
        }
        checked
            .real
            .extend(real.into_iter().map(|pin| format!("{path}.{pin}")));
    }
    Ok(checked)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cosim::ports::{tokens, Crossing};

    #[test]
    fn sv_top_resolves_repeated_cells_and_preserves_top_directions() -> Result<()> {
        let words = tokens(
            r#"
            module model #(parameter N=4)(input [N-1:0] d, output real y); endmodule
            module other; model u(); endmodule
            module top(input clk, output q);
                // model a();
                initial $display("model b();");
                model #(.N(2)) a(.y(va), .d({clk, q})), b({q, clk}, vb);
            endmodule"#,
        );
        let mapped = Mappings::from([
            ("a.d", ("acmi", "", 2)),
            ("b.d", ("acmi", "", 2)),
            ("a.y", ("acmi", "", 1)),
            ("b.y", ("a2d_real", "input", 64)),
            ("clk", ("acmi", "", 1)),
            ("q", ("acmi", "", 1)),
        ]);
        let plan = check_ports(&words, "top", &mapped, &BTreeMap::new(), false)?;
        assert_eq!(plan.inferred["clk"], Crossing::E2L);
        assert_eq!(plan.inferred["q"], Crossing::L2E);
        assert_eq!(plan.inferred["a.d"], Crossing::L2E);
        assert_eq!(plan.inferred["b.d"], Crossing::L2E);
        assert_eq!(plan.inferred["a.y"], Crossing::E2R);
        assert!(plan.real.contains("b.y"));
        Ok(())
    }

    #[test]
    fn sv_top_rejects_unresolved_or_unsafe_leaf_bindings() {
        let mapped = Mappings::from([("u.p", ("a2d", "input", 1))]);
        for (decl, body, expected) in [
            ("output p", "m U(x);", "instance u"),
            ("output p", "if (0) m u(x);", "instance u"),
            (
                "output p",
                "generate if (1) begin : g m u(x); end endgenerate",
                "instance u",
            ),
            ("output p", "m u(x), u(y);", "ambiguous"),
            ("output p", "m u(.p());", "unconnected"),
            ("output p", "m u(.p(x),.p(y));", "duplicate"),
            ("output other", "m u(x);", "missing mapped port"),
            ("input p", "m u(x);", "COSIM-DIRECTION"),
            ("output [1:0] p", "m u(x);", "COSIM-WIDTH"),
            ("output real p", "m u(x);", "COSIM-WIDTH"),
            ("inout wire p", "m u(x);", "COSIM-INOUT"),
            ("output p = 1", "m u(x);", "empty ANSI"),
        ] {
            let src = format!("module top; {body} endmodule module m({decl}); endmodule");
            let error = check_ports(&tokens(&src), "top", &mapped, &BTreeMap::new(), false)
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("top.u") && error.contains(expected),
                "{src}: {error}"
            );
        }
    }

    #[test]
    fn escaped_hierarchy_resolves_only_complete_connections() -> Result<()> {
        let mapped = Mappings::from([("u.p", ("a2d", "input", 1))]);
        let check = |args: &str| -> Result<()> {
            let src =
                format!(r"module \top ; \m \u ({args}); endmodule module m(output \p ); endmodule");
            check_ports(&tokens(&src), "top", &mapped, &BTreeMap::new(), false)?;
            Ok(())
        };
        check(r".\p (x)")?;
        check(".p")?;
        for bad in [
            ".p(), .*",
            ".p x",
            ".q(y), x",
            "x, .q(y)",
            ".*, .*",
            r".p(x), .\p (y)",
        ] {
            assert!(check(bad).is_err(), "{bad}");
        }
        Ok(())
    }
}
