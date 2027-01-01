//! Static inventory of a preprocessed SystemVerilog design. No elaboration or
//! execution of initial blocks is needed to identify literal memory inputs.
use super::{boundary, inspect_module, instance_follows, sv_name, Ranges, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::PathBuf,
};

#[derive(Debug, PartialEq, Eq)]
pub(crate) enum Direction {
    Input,
    Output,
    Inout,
}

#[derive(Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Logic,
    Real,
    NortonNet,
    Interconnect,
}

#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Port {
    pub direction: Direction,
    pub kind: Kind,
    // Plain four-state terminals preserve X/Z. A bit, implicit pull
    // (tri0/tri1) or user-defined net type cannot establish that property.
    pub(super) plain_four_state: bool,
    /// Original [msb:lsb] in source order. Even [0:0] differs from a scalar.
    pub bounds: Option<(i128, i128)>,
}

pub(super) fn plain_four_state(ty: &[&str]) -> bool {
    super::logic_kind(ty) && !ty.contains(&"bit")
}

#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Inventory {
    pub top: String,
    pub ports: BTreeMap<String, Port>,
    pub readmem: BTreeSet<PathBuf>,
}

impl Inventory {
    // Called by the same declaration walk as validation, after inheritance
    // and non-ANSI external names have been resolved.
    pub(super) fn record(
        &mut self,
        name: &str,
        direction: &str,
        ty: &[&str],
        unpacked: &[&str],
        ranges: &Ranges<'_>,
    ) -> Result<()> {
        let dir = match direction {
            "input" => Direction::Input,
            "output" => Direction::Output,
            "inout" | "interconnect" => Direction::Inout,
            _ => {
                return Err(
                    format!("unsupported direction {direction} on {}.{name}", self.top).into(),
                )
            }
        };
        let (base, packed) = ty.split_at(boundary(ty, &["["]));
        let kind = match base.last() {
            _ if direction == "interconnect" || base.starts_with(&["interconnect"]) => {
                Kind::Interconnect
            }
            Some(&"norton_net" | &"EEnet") => Kind::NortonNet,
            Some(&"real" | &"realtime") => Kind::Real,
            _ => Kind::Logic,
        };
        let bounds = match (packed, unpacked) {
            ([], []) => None,
            (dim, []) | ([], dim) => Some(ranges.bounds(dim).ok_or_else(|| {
                format!(
                    "COSIM-WIDTH: unresolved range {} on {}.{name}",
                    dim.join(""),
                    self.top
                )
            })?),
            _ => {
                return Err(
                    format!("COSIM-WIDTH: multiple dimensions on {}.{name}", self.top).into(),
                )
            }
        };
        self.ports.insert(
            name.to_owned(),
            Port {
                direction: dir,
                plain_four_state: kind == Kind::Logic && plain_four_state(base),
                kind,
                bounds,
            },
        );
        Ok(())
    }
}

/// Find structural roots independently of declaration order. Scan all branches
/// of generate constructs, since this pass runs before HDL elaboration.
pub(crate) fn infer_single_top<'a>(words: &[&'a str]) -> Result<&'a str> {
    let mut roots = BTreeSet::new();
    for (i, word) in words.iter().enumerate() {
        if matches!(*word, "module" | "macromodule") && !words[..i].ends_with(&["extern"]) {
            let name = match &words[i + 1..] {
                ["automatic" | "static", name, ..] | [name, ..] => sv_name(name),
                [] => continue,
            };
            roots.insert(name);
        }
    }
    for (i, word) in words.iter().enumerate() {
        let name = sv_name(word);
        if roots.contains(name) && instance_follows(&words[i + 1..]) {
            roots.remove(name);
        }
    }
    if roots.len() == 1 {
        return Ok(roots.pop_first().unwrap());
    }
    let candidates = if roots.is_empty() {
        "(none)".to_owned()
    } else {
        roots.into_iter().collect::<Vec<_>>().join(", ")
    };
    Err(format!(
        "COSIM-AMBIGUOUS-TOP: expected one root module. Candidate roots: {candidates}. Specify --top MODULE"
    ).into())
}

pub(in crate::cosim) fn literal_path(token: &str) -> Option<PathBuf> {
    literal_string(token).map(PathBuf::from)
}

pub(super) fn literal_string(token: &str) -> Option<String> {
    let mut chars = token
        .strip_prefix('"')?
        .strip_suffix('"')?
        .chars()
        .peekable();
    let mut value = String::new();
    while let Some(c) = chars.next() {
        if c != '\\' {
            value.push(c);
            continue;
        }
        value.push(match chars.next()? {
            '\n' => continue,
            'n' => '\n',
            't' => '\t',
            'r' => '\r',
            c @ ('0'..='7' | 'x') => {
                let radix = if c == 'x' { 16 } else { 8 };
                let mut value = c.to_digit(radix).unwrap_or_default();
                for _ in 0..2 {
                    let Some(digit) = chars.peek().and_then(|c| c.to_digit(radix)) else {
                        break;
                    };
                    chars.next();
                    value = value * radix + digit;
                }
                char::from_u32(value)?
            }
            c => c,
        });
    }
    Some(value)
}

// Use the same declaration walk for inventories and auto-connect. The
// latter needs the literal dimensions before parameter evaluation.
fn visit(words: &[&str], top: &str, visitor: &mut super::PortVisitor<'_>) -> Result<()> {
    inspect_module(
        words,
        top,
        &BTreeMap::new(),
        &BTreeMap::new(),
        false,
        None,
        Some(visitor),
    )?;
    Ok(())
}

// Only discover names and shapes here. The normal ACMI pass still validates
// the selected top, widths, directions, wire pads and Norton declarations.
pub(in crate::cosim) fn top_ports(
    words: &[&str],
    top: &str,
) -> Result<Option<BTreeMap<String, usize>>> {
    if super::top_port_list(words, top)?.is_none() {
        return Ok(None);
    }
    let mut ports = BTreeMap::new();
    visit(words, top, &mut |name, _, ty, unpacked, _| {
        crate::cosim::map::identifier(name)?;
        let error =
            || format!("COSIM-AUTO-CONNECT: expected a literal zero-based range on {top}.{name}");
        let packed = &ty[boundary(ty, &["["])..];
        let width = match (packed, unpacked) {
            ([], []) => 0,
            (["[", n, ":", "0", "]"], []) | ([], ["[", "0", ":", n, "]"]) => {
                n.parse::<usize>()
                    .ok()
                    .filter(|&n| n < 65536)
                    .ok_or_else(error)?
                    + 1
            }
            _ => return Err(error().into()),
        };
        if ports.insert(name.to_owned(), width).is_some() {
            return Err(format!("COSIM-AUTO-CONNECT: ambiguous port {top}.{name}").into());
        }
        Ok(())
    })?;
    Ok(Some(ports))
}

/// The port map is limited to the selected top. Protect literal inputs across
/// the entire compilation, including memories initialized in child modules.
pub(crate) fn extract(words: &[&str], top: Option<&str>) -> Result<Inventory> {
    let top = match top {
        Some(name) => name,
        None => infer_single_top(words)?,
    };
    let readmem = words
        .windows(4)
        .filter_map(|call| match call {
            ["$readmemh" | "$readmemb", "(", literal, ","] => literal_path(literal),
            _ => None,
        })
        .collect();
    let mut inventory = Inventory {
        top: top.to_owned(),
        ports: BTreeMap::new(),
        readmem,
    };
    visit(words, top, &mut |name, direction, ty, unpacked, ranges| {
        inventory.record(name, direction, ty, unpacked, ranges)
    })?;
    Ok(inventory)
}

#[cfg(test)]
mod tests {
    use super::super::tokens;
    use super::*;

    #[test]
    fn preserves_declared_bounds_kinds_and_directions() -> Result<()> {
        let words = tokens(
            "module child(input other); endmodule
             module dut #(parameter int N=8) (
                input clk, input logic [7:0] a, b,
                output wire [0:7] ascending, output reg [3:1] shifted,
                input [N-1:0] sized, output logic [0:0] one, input [-1:2] offset,
                input wire real analog, inout zams_norton_pkg::norton_net pin,
                interconnect bus[0:N-1]);
             child c(clk); endmodule",
        );
        let inventory = extract(&words, None)?;
        assert_eq!(inventory.top, "dut");
        use Direction::*;
        use Kind::*;
        let expected = [
            ("clk", Input, Logic, None),
            ("a", Input, Logic, Some((7, 0))),
            ("b", Input, Logic, Some((7, 0))),
            ("ascending", Output, Logic, Some((0, 7))),
            ("shifted", Output, Logic, Some((3, 1))),
            ("sized", Input, Logic, Some((7, 0))),
            ("one", Output, Logic, Some((0, 0))),
            ("offset", Input, Logic, Some((-1, 2))),
            ("analog", Input, Real, None),
            ("pin", Inout, NortonNet, None),
            ("bus", Inout, Interconnect, Some((0, 7))),
        ];
        assert_eq!(inventory.ports.len(), expected.len());
        for (name, direction, kind, bounds) in expected {
            assert_eq!(
                inventory.ports[name],
                Port {
                    direction,
                    plain_four_state: kind == Logic,
                    kind,
                    bounds
                },
                "{name}"
            );
        }
        Ok(())
    }

    #[test]
    fn explicit_selection_and_non_ansi_declarations() -> Result<()> {
        let words = tokens(
            "module other(input q); endmodule
            module dut(.q(data), y); output [3:1] data; input real y; endmodule",
        );
        let inventory = extract(&words, Some("dut"))?;
        assert_eq!(inventory.ports["q"].bounds, Some((3, 1)));
        assert_eq!(inventory.ports["q"].direction, Direction::Output);
        assert_eq!(inventory.ports["y"].kind, Kind::Real);
        assert!(!inventory.ports.contains_key("data"));
        Ok(())
    }

    #[test]
    fn unresolved_bounds_cannot_silently_become_scalar() {
        let words = tokens("module dut(input [pkg::W-1:0] bus); endmodule");
        assert!(extract(&words, None)
            .unwrap_err()
            .to_string()
            .contains("COSIM-WIDTH"));
    }

    #[test]
    fn readmem_inputs_are_literal_sorted_and_unique_across_modules() -> Result<()> {
        let words = tokens(
            r#"module dut;
            child u();
            initial begin
                $readmemh /* gap */ ("rom data.hex", mem);
                $readmemh("rom data.hex", mem, 0, 1);
                $readmemh(filename, mem);
                // $readmemb("comment.bin", mem);
                /* $readmemh("ignored.hex", mem); */
                $display("$readmemh(\"decoy.hex\", mem); module fake;");
            end
        endmodule
        module child;
            initial $readmemb("assets/rom\x2ebin", mem);
        endmodule"#,
        );
        let inventory = extract(&words, None)?;
        assert_eq!(
            inventory.readmem,
            BTreeSet::from([
                PathBuf::from("assets/rom.bin"),
                PathBuf::from("rom data.hex")
            ])
        );
        Ok(())
    }

    #[test]
    fn single_root_handles_forward_references_overrides_and_arrays() -> Result<()> {
        let words = tokens(
            r#"module automatic Top;
            leaf #(.N(f(1,2))) u [1:0] ();
            // Top false_instance();
            initial $display("Top another();");
        endmodule
        macromodule leaf #(parameter N=1); sub s(); endmodule
        module sub; endmodule"#,
        );
        assert_eq!(infer_single_top(&words)?, "Top");
        Ok(())
    }

    #[test]
    fn acmi_infers_after_preprocessing_and_honors_explicit_top() -> Result<()> {
        use super::super::{infer, Crossing};
        use crate::{cosim::Flags, Scratch};

        let dir = Scratch::new()?;
        let path = dir.0.join("design.sv");
        std::fs::write(
            &path,
            "`define CHILD leaf
             module top(output q); `CHILD u(q); endmodule
             module leaf(input q); endmodule
             `ifdef OMITTED
             module other; endmodule
             `endif",
        )?;
        let mut flags = Flags::from([
            ("--sv".into(), path.display().to_string()),
            ("--digital-backend".into(), "icarus".into()),
            ("--digital-bin".into(), "iverilog".into()),
        ]);
        let map = super::super::Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
        )?;
        let crossing = |flags: &Flags| -> Result<_> {
            Ok(infer(flags, &[], &map, std::iter::once(("q", 1)))?["q"])
        };
        assert_eq!(crossing(&flags)?, Crossing::L2E);
        flags.insert("--top".into(), "leaf".into());
        assert_eq!(crossing(&flags)?, Crossing::E2L);
        Ok(())
    }

    #[test]
    fn ambiguous_top_lists_only_roots_in_stable_order() {
        for src in [
            "module z; child c(); endmodule module a; endmodule module child; endmodule",
            "module a; endmodule module child; endmodule module z; child c(); endmodule",
        ] {
            let err = infer_single_top(&tokens(src)).unwrap_err().to_string();
            assert!(
                err.contains("COSIM-AMBIGUOUS-TOP") && err.contains("a, z"),
                "{err}"
            );
            assert!(!err.contains("child"));
        }
    }

    #[test]
    fn no_roots_is_ambiguous_even_for_a_cycle() {
        for src in ["", "module a; b u(); endmodule module b; a v(); endmodule"] {
            let err = infer_single_top(&tokens(src)).unwrap_err().to_string();
            assert!(
                err.contains("COSIM-AMBIGUOUS-TOP") && err.contains("(none)"),
                "{err}"
            );
        }
    }
}
