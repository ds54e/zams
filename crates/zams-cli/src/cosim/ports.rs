//! Inspect the selected DUT and analog sub-instance ports before connecting them.
pub(super) mod celox;
mod elaboration;
mod electrical;
mod hierarchy;
pub(super) mod host;
mod includes;
pub(crate) mod inventory;
mod legacy;
pub(super) use electrical::electrical;
mod lower;
mod power;
pub(super) mod readmem;
mod sky130;
pub(super) mod timing;
use super::{
    project::{Bindings, TopRef},
    read_sv, Backend, BackendId, DigitalBackend, HdlProject, Language, Map, Result,
};
use hierarchy::check_ports;
use host::Ranges;
use std::{
    collections::{BTreeMap, BTreeSet},
    ffi::OsString,
    path::{Path, PathBuf},
};

fn ident(c: char) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, '_' | '$')
}

// Only the first backslash introduces an escaped identifier. Any
// subsequent backslashes are part of its case-sensitive name.
fn sv_name(word: &str) -> &str {
    word.strip_prefix('\\').unwrap_or(word)
}

// Keep punctuation and identifiers, skipping trivia and attribute instances.
// Escaped identifiers terminate at whitespace, including inside declarations.
pub(crate) fn tokens(mut src: &str) -> Vec<&str> {
    let mut words = Vec::new();
    let mut attribute = false;
    while !src.is_empty() {
        src = src.trim_start();
        if src.is_empty() {
            break;
        }
        if src.starts_with("//") {
            src = src.split_once('\n').map_or("", |(_, rest)| rest);
        } else if let Some(comment) = src.strip_prefix("/*") {
            src = comment.split_once("*/").map_or("", |(_, rest)| rest);
        } else if src.starts_with("(*") && words.last() != Some(&"@") {
            attribute = true;
            src = &src[2..];
        } else if attribute && src.starts_with("*)") {
            attribute = false;
            src = &src[2..];
        } else if let Some(string) = src.strip_prefix('"') {
            let mut chars = string.chars();
            while let Some(c) = chars.next() {
                match c {
                    '\\' => {
                        chars.next();
                    }
                    '"' => break,
                    _ => (),
                }
            }
            // Keep the literal opaque so $readmem* paths survive preprocessing
            // without treating anything inside the quotes as SV syntax.
            let rest = chars.as_str();
            if !attribute {
                words.push(&src[..src.len() - rest.len()]);
            }
            src = rest;
        } else {
            let len = if src.starts_with('\\') {
                src.find(char::is_whitespace).unwrap_or(src.len())
            } else if src.starts_with(ident) {
                src.find(|c| !ident(c)).unwrap_or(src.len())
            } else {
                src.chars().next().unwrap().len_utf8()
            };
            let (word, rest) = src.split_at(len);
            if !attribute {
                words.push(word);
            }
            src = rest;
        }
    }
    words
}

// Find a delimiter outside dimensions, parameter expressions and concatenations.
pub(super) fn boundary(words: &[&str], stops: &[&str]) -> usize {
    let mut depth = 0usize;
    words
        .iter()
        .position(|w| {
            if depth == 0 && stops.contains(w) {
                return true;
            }
            match *w {
                "(" | "[" | "{" => depth += 1,
                ")" | "]" | "}" => depth = depth.saturating_sub(1),
                _ => (),
            }
            false
        })
        .unwrap_or(words.len())
}

fn declared_name<'a>(words: &[&'a str]) -> Option<&'a str> {
    declared_index(words).map(|i| sv_name(words[i]))
}

// Keep the actual name position. The same identifier may occur earlier
// in a type or range, or later in an initializer.
fn declared_index(mut words: &[&str]) -> Option<usize> {
    let len = words.len();
    let mut name = None;
    while let Some((&word, rest)) = words.split_first() {
        words = rest;
        match word {
            "=" => break,
            "[" | "{" | "(" => {
                let end = match word {
                    "[" => "]",
                    "{" => "}",
                    _ => ")",
                };
                words = rest.get(boundary(rest, &[end]) + 1..).unwrap_or_default();
            }
            w if w.starts_with(ident) || w.starts_with('\\') => name = Some(len - rest.len() - 1),
            _ => (),
        }
    }
    name
}

fn after_parameters<'a, 's>(words: &'a [&'s str]) -> &'a [&'s str] {
    match words {
        ["#", "(", params @ ..] => params
            .get(boundary(params, &[")"]) + 1..)
            .unwrap_or_default(),
        // A delay or parameter override can also be a bare number or identifier.
        ["#", value, rest @ ..] if value.starts_with(ident) || value.starts_with('\\') => rest,
        _ => words,
    }
}

fn after_header_imports_and_parameters<'a, 's>(mut words: &'a [&'s str]) -> &'a [&'s str] {
    while words.starts_with(&["import"]) {
        words = words.get(boundary(words, &[";"]) + 1..).unwrap_or_default();
    }
    after_parameters(words)
}

// A semicolon can end a header import just before the parameter port list.
fn scope_header<'a, 's>(words: &'a [&'s str]) -> Option<(&'s str, &'a [&'s str])> {
    match words {
        ["static" | "automatic", name, rest @ ..] | [name, rest @ ..] => {
            Some((sv_name(name), after_header_imports_and_parameters(rest)))
        }
        [] => None,
    }
}

// An instance array still requires a connection list after all dimensions.
// In particular, a declaration such as 'wire child [3:0]' is not an instance.
fn instance_follows(words: &[&str]) -> bool {
    let Some((&name, mut tail)) = after_parameters(words).split_first() else {
        return false;
    };
    if !name.starts_with(ident) && !name.starts_with('\\') {
        return false;
    }
    while let ["[", rest @ ..] = tail {
        let Some(next) = rest.get(boundary(rest, &["]"]) + 1..) else {
            return false;
        };
        tail = next;
    }
    tail.starts_with(&["("])
}

// Built-in net declarations can put a data type and packed dimensions
// between the net keyword and its delay.
fn net_delay_prefix(mut prefix: &[&str]) -> bool {
    let mut data_type = false;
    while let Some((word, rest)) = prefix.split_last() {
        match *word {
            "wire" | "wor" | "wand" | "uwire" | "tri" | "tri0" | "tri1" | "trior" | "triand"
            | "trireg" | "supply0" | "supply1" => return true,
            "signed" | "unsigned" | "logic" | "bit" | "reg" => prefix = rest,
            // An optional drive or charge strength immediately follows the net kind.
            ")" => {
                prefix = match rest {
                    [head @ .., "(", _, ",", _]
                    | [head @ .., "(", "small" | "medium" | "large"] => head,
                    _ => return false,
                };
            }
            "]" => {
                let mut depth = 1;
                let Some(open) = rest.iter().rposition(|&w| {
                    match w {
                        "]" => depth += 1,
                        "[" => depth -= 1,
                        _ => (),
                    }
                    depth == 0
                }) else {
                    return false;
                };
                prefix = &rest[..open];
            }
            w if !data_type && (w.starts_with(ident) || w.starts_with('\\')) => {
                data_type = true;
                prefix = rest;
                // A typedef may be qualified by its package.
                while let [head @ .., _, ":", ":"] = prefix {
                    prefix = head;
                }
            }
            _ => return false,
        }
    }
    false
}

// UDP declarations may follow their uses. Their instances take delays
// in the same position as module parameter overrides.
fn primitive_names<'a>(words: &[&'a str]) -> BTreeSet<&'a str> {
    words
        .windows(2)
        .filter(|pair| pair[0] == "primitive")
        .map(|pair| sv_name(pair[1]))
        .collect()
}

// Recognize timing controls in the preprocessed design. A hash on a type,
// module declaration or parameterized instance is not a delay.
fn delay_value<'a, 's>(
    words: &'a [&'s str],
    i: usize,
    primitives: &BTreeSet<&str>,
) -> Option<&'a [&'s str]> {
    let prev = i.checked_sub(1).and_then(|n| words.get(n)).copied();
    if prev == Some("#") {
        return None; // cycle delay (##)
    }
    let tail = &words[i + 1..];
    const DELAY_PREFIX: &[&str] = &[
        "initial",
        "always",
        "begin",
        "end",
        "else",
        "forever",
        "fork",
        "assign",
        "and",
        "nand",
        "or",
        "nor",
        "xor",
        "xnor",
        "buf",
        "not",
        "bufif0",
        "bufif1",
        "notif0",
        "notif1",
        "nmos",
        "pmos",
        "cmos",
        "rnmos",
        "rpmos",
        "rcmos",
        "tran",
        "rtran",
        "tranif0",
        "tranif1",
        "rtranif0",
        "rtranif1",
        "join",
        "join_any",
        "join_none",
        "endcase",
        "do",
        "=",
        ";",
        ":",
        ")",
    ];
    let after_label = matches!(
        &words[..i],
        [
            ..,
            "begin" | "end" | "fork" | "join" | "join_any" | "join_none",
            ":",
            _
        ]
    );
    let delay_prefix = after_label
        || prev.is_some_and(|w| DELAY_PREFIX.contains(&w) || primitives.contains(sv_name(w)))
        || net_delay_prefix(&words[..i]);
    let value = match tail {
        ["(", rest @ ..] if delay_prefix => &rest[..boundary(rest, &[")"])],
        ["(", ..] | ["#", ..] | [] => return None,
        _ => {
            let mut end = match tail {
                [_, ":", ":", _, ..] => 4, // package-qualified parameter
                [_, ".", _, ..] => 3,
                _ => 1,
            };
            if tail[0].starts_with(|c: char| c.is_ascii_digit())
                && tail[end - 1].ends_with(['e', 'E'])
                && matches!(&tail[end..], ["+" | "-", _, ..])
            {
                end += 2;
            }
            // A shorthand override such as "foo #2.5 u(...)" must stay constant.
            if !delay_prefix
                && prev.is_some_and(|w| w.starts_with(ident) || w.starts_with('\\'))
                && instance_follows(&tail[end..])
            {
                return None;
            }
            &tail[..end]
        }
    };
    Some(value)
}

#[derive(PartialEq)]
enum Delay {
    Zero,
    WithUnit,
    UnitDependent,
}

fn delay_kind(value: &[&str]) -> Delay {
    // Keep identifiers such as _0 distinct from numeric literals.
    if !value
        .first()
        .is_some_and(|s| s.starts_with(|c: char| c.is_ascii_digit()))
    {
        return Delay::UnitDependent;
    }
    let literal = value.concat().replace('_', "");
    let number = ["fs", "ps", "ns", "us", "ms", "s", "step"]
        .iter()
        .find_map(|unit| literal.strip_suffix(unit));
    match number.unwrap_or(&literal).parse::<f64>() {
        Ok(0.) => Delay::Zero,
        Ok(_) if number.is_some() => Delay::WithUnit,
        _ => Delay::UnitDependent,
    }
}

// Only path declarations (=> or *>) carry propagation delays. Ignore
// literal-zero placeholders, including SDF rise/fall and min:typ:max lists.
// Even explicit path delays can round to zero at Icarus's default precision.
fn has_specify_delay(words: &[&str]) -> bool {
    let end = words
        .iter()
        .position(|&w| w == "endspecify")
        .unwrap_or(words.len());
    words[..end].split(|&w| w == ";").any(|stmt| {
        let Some(arrow) = stmt.windows(2).position(|w| matches!(w, ["=" | "*", ">"])) else {
            return false;
        };
        let tail = &stmt[arrow + 2..];
        let Some(eq) = tail.iter().position(|&w| w == "=") else {
            return true;
        };
        let values = match &tail[eq + 1..] {
            ["(", values @ .., ")"] => values,
            values => values,
        };
        values
            .split(|&w| matches!(w, "," | ":"))
            .any(|v| delay_kind(v) != Delay::Zero)
    })
}

// Clocking skews must stay constant. A reference such as `default clocking cb;`
// or a modport's `clocking cb` has no event and opens no block.
fn clocking_block_len(words: &[&str]) -> Option<usize> {
    if matches!(words, ["clocking", "@", ..] | ["clocking", _, "@", ..]) {
        return Some(words.iter().position(|&w| w == "endclocking")? + 1);
    }
    None
}

// Skip only a literal-false branch with a known end. Unknown expressions and
// unrecognized generate items remain in the conservative reachability scan.
fn inactive_branch_len(words: &[&str], is_module: impl Fn(&str) -> bool) -> Option<usize> {
    let branch = words
        .strip_prefix(&["if", "(", "0", ")"])
        .or_else(|| words.strip_prefix(&["if", "(", "1", "'", "b0", ")"]))
        .or_else(|| words.strip_prefix(&["if", "(", "'", "0", ")"]))?;
    let (first, rest) = branch.split_first()?;
    let prefix = words.len() - rest.len();
    if *first == "begin" {
        let mut nested = 0;
        for (i, token) in rest.iter().enumerate() {
            match *token {
                "begin" => nested += 1,
                "end" if nested == 0 => return Some(prefix + i + 1),
                "end" => nested -= 1,
                _ => (),
            }
        }
    } else if is_module(sv_name(first)) && instance_follows(rest) {
        let end = boundary(rest, &[";"]);
        return (end < rest.len()).then_some(prefix + end + 1);
    }
    None
}

#[derive(Default)]
struct InstanceTree<'a> {
    reachable: BTreeSet<&'a str>,
    delayed: BTreeSet<&'a str>,
    specify_path: Option<&'a str>,
    rise_fall: Option<&'a str>,
}

fn instance_tree<'a>(mut words: &[&'a str], top: &'a str) -> InstanceTree<'a> {
    let mut tree = InstanceTree::default();
    let mut modules = BTreeMap::new();
    let primitives = primitive_names(words);
    let mut directive = false;
    let mut unit = false;
    while let Some((&word, rest)) = words.split_first() {
        words = rest;
        match word {
            "`" if rest.starts_with(&["timescale"]) => directive = true,
            "`" if rest.starts_with(&["resetall"]) => directive = false,
            "timeunit" => unit = true, // compilation-unit declaration
            "module" | "macromodule" | "interface" | "program" | "package" => {
                let end = match word {
                    "interface" => "endinterface",
                    "program" => "endprogram",
                    "package" => "endpackage",
                    _ => "endmodule",
                };
                let n = rest.iter().position(|&w| w == end).unwrap_or(rest.len());
                words = rest.get(n + 1..).unwrap_or_default();
                if let Some((name, body)) = scope_header(&rest[..n]) {
                    modules.insert(
                        name,
                        (directive || unit || body.contains(&"timeunit"), body),
                    );
                }
            }
            _ => (),
        }
    }
    let mut todo = vec![top];
    while let Some(name) = todo.pop() {
        let Some(&(timed, body)) = modules.get(name) else {
            continue;
        };
        if !tree.reachable.insert(name) {
            continue;
        }
        let mut i = 0;
        while i < body.len() {
            let w = body[i];
            if let Some(n) = clocking_block_len(&body[i..]) {
                i += n;
                continue;
            }
            if w == "if" {
                if let Some(n) = inactive_branch_len(&body[i..], |name| modules.contains_key(name))
                {
                    i += n;
                    continue;
                }
            }
            if w == "#" {
                if let Some(value) = delay_value(body, i, &primitives) {
                    if !timed && delay_kind(value) == Delay::UnitDependent {
                        tree.delayed.insert(name);
                    }
                    // Commas inside calls or concatenations are not edge delays.
                    if boundary(value, &[","]) < value.len() {
                        tree.rise_fall.get_or_insert(name);
                    }
                }
            }
            if w == "specify" && has_specify_delay(&body[i + 1..]) {
                tree.specify_path.get_or_insert(name);
                if !timed {
                    tree.delayed.insert(name);
                }
            }
            let child = sv_name(w);
            if modules.contains_key(child) && instance_follows(&body[i + 1..]) {
                todo.push(child);
            }
            i += 1;
        }
    }
    tree
}

// The harness instantiates the selected top without parameter overrides.
// Fold only decimal literals and simple integer defaults from its parameter list.
fn last_index(expr: &[&str], header: &[&str]) -> Option<usize> {
    let (n, offset) = match expr {
        [n] => (n, 0),
        [n, "-", "1"] => (n, 1),
        _ => return None,
    };
    if let Ok(n) = n.parse::<usize>() {
        return n.checked_sub(offset);
    }
    let mut params = header.strip_suffix(&[")"])?;
    let open = params.windows(2).position(|w| w == ["#", "("])?;
    params = &params[open + 2..];
    while !params.is_empty() {
        let comma = boundary(params, &[","]);
        let decl = &params[..comma];
        let decl = decl.strip_prefix(&["parameter"]).unwrap_or(decl);
        match decl {
            [name, "=", value]
            | ["int" | "integer", name, "=", value]
            | ["int" | "integer", "unsigned" | "signed", name, "=", value]
                if name == n =>
            {
                return value.parse::<usize>().ok()?.checked_sub(offset);
            }
            _ => (),
        }
        params = params.get(comma + 1..).unwrap_or_default();
    }
    None
}

fn matches_shape(dim: &[&str], size: usize, header: &[&str]) -> bool {
    match dim {
        [] => size == 0,
        ["[", "0", ":", last @ .., "]"] if size > 0 => last_index(last, header) == Some(size - 1),
        _ => false,
    }
}

// Xezim 0.12.0 still resolves unpacked norton_net inouts in the parent but
// returns NaNs on child reads. Resolve locally and pass host voltage bits.
fn array_inputs(name: &str, size: usize, words: &[&str], locals: &mut String) -> Result<String> {
    use std::fmt::Write;
    writeln!(
        locals,
        "zams_norton_pkg::norton_net {name}[0:{}];",
        size - 1
    )
    .unwrap();
    let mut inputs = String::from("input wire [63:0] ");
    for k in 0..size {
        let pin = format!("__zams_{name}_{k}");
        if words.iter().any(|w| sv_name(w) == pin) {
            return Err(format!("COSIM-UDN-PORT: generated input {pin} already exists").into());
        }
        if k != 0 {
            inputs.push(',');
        }
        inputs.push_str(&pin);
        writeln!(
            locals,
            "assign {name}[{k}] = zams_norton_pkg::norton_host($bitstoreal({pin}));"
        )
        .unwrap();
    }
    Ok(inputs)
}

struct PortRef<'w, 'a> {
    external: &'a str,
    select: &'w [&'a str],
    single: bool,
}

// A non-ANSI .external({a[bit], b}) refers to a and b. Keep selects
// with their net, without treating identifiers inside them as ports.
fn record_port_refs<'w, 'a>(
    internal: &mut BTreeMap<&'a str, Vec<PortRef<'w, 'a>>>,
    name: &'a str,
    port: &'w [&'a str],
) -> bool {
    let expression = match port {
        [".", _, "(", expression @ .., ")"] => expression,
        _ => port,
    };
    let mut found = false;
    let mut expr = expression;
    while let Some((&token, rest)) = expr.split_first() {
        expr = rest;
        if token == "[" {
            expr = rest.get(boundary(rest, &["]"]) + 1..).unwrap_or_default();
        } else if token.starts_with(ident) || token.starts_with('\\') {
            found = true;
            let select = match rest {
                ["[", tail @ ..] => rest.get(..boundary(tail, &["]"]) + 2).unwrap_or_default(),
                _ => &[],
            };
            internal.entry(sv_name(token)).or_default().push(PortRef {
                external: name,
                select,
                single: expression.len() == 1 + select.len(),
            });
        }
    }
    found
}

fn literal_index(expr: &[&str]) -> Option<i128> {
    match expr {
        [value] => value.parse().ok(),
        ["-", value] => format!("-{value}").parse().ok(),
        _ => None,
    }
}

fn oversized_index(expr: &[&str]) -> bool {
    matches!(expr, [word] | ["-", word] if word.bytes().all(|c| c.is_ascii_digit())
        && literal_index(expr).is_none())
}

fn parse_range(dim: &[&str], index: impl Fn(&[&str]) -> Option<i128>) -> Option<(i128, i128)> {
    let ["[", range @ .., "]"] = dim else {
        return None;
    };
    let colon = range.iter().position(|w| *w == ":")?;
    Some((index(&range[..colon])?, index(&range[colon + 1..])?))
}

fn range_bounds(dim: &[&str], header: &[&str]) -> Option<(i128, i128)> {
    parse_range(dim, |expr| {
        literal_index(expr).or_else(|| i128::try_from(last_index(expr, header)?).ok())
    })
}

fn range_width(dim: &[&str], ranges: &Ranges<'_>) -> Option<usize> {
    let (left, right) = ranges.bounds(dim)?;
    usize::try_from(left.abs_diff(right)).ok()?.checked_add(1)
}

// Labels start at the right bound. Controllers and typedefs can supply
// a width independently of the range visible in the source.
fn check_labels((left, right): (i128, i128), width: usize) -> Result<()> {
    let offset = width.saturating_sub(1) as i128;
    right
        .checked_add(if left < right { -offset } else { offset })
        .ok_or("COSIM-WIDTH: packed bit index overflow")?;
    Ok(())
}

impl PortRef<'_, '_> {
    // Check resolved selects against the declaration, including ascending
    // and shifted buses. Leave unresolved expressions to SV elaboration.
    fn check_select(
        &self,
        kind: &[&str],
        ranges: &Ranges<'_>,
        width: usize,
        top: &str,
    ) -> Result<()> {
        let ["[", expr @ .., "]"] = self.select else {
            return Ok(());
        };
        let invalid = || {
            format!(
                "COSIM-WIDTH: invalid select {} on {top}.{}",
                self.select.concat(),
                self.external
            )
        };
        let (base, dim) = kind.split_at(boundary(kind, &["["]));
        let Some((msb, lsb)) = ranges.bounds(dim) else {
            return Ok(());
        };
        if expr.split(|&w| w == ":").any(oversized_index) {
            return Err(invalid().into());
        }
        let (left, right) = if let Some(bit) = literal_index(expr) {
            (bit, bit)
        } else if let [start @ .., op @ ("+" | "-"), ":", count] = expr {
            let (Some(start), Ok(count)) = (literal_index(start), count.parse::<i128>()) else {
                return Ok(());
            };
            if count <= 0 {
                return Err(invalid().into());
            }
            let delta = if *op == "+" { count - 1 } else { 1 - count };
            let end = start.checked_add(delta).ok_or_else(invalid)?;
            if (start < end) == (msb < lsb) {
                (start, end)
            } else {
                (end, start)
            }
        } else if let Some(range) = ranges.bounds(self.select) {
            range
        } else if expr.is_empty() || expr.starts_with(&[":"]) || expr.ends_with(&[":"]) {
            return Err(invalid().into());
        } else {
            return Ok(());
        };
        let valid = msb.min(lsb)..=msb.max(lsb);
        if !valid.contains(&left)
            || !valid.contains(&right)
            || (left != right && (left < right) != (msb < lsb))
            || self.single
                && logic_kind(base)
                && left.abs_diff(right) != width.saturating_sub(1) as u128
        {
            return Err(invalid().into());
        }
        Ok(())
    }
}

fn logic_kind(kind: &[&str]) -> bool {
    kind.iter().all(|w| {
        matches!(
            *w,
            "wire" | "reg" | "logic" | "bit" | "signed" | "unsigned" | "tri" | "var"
        )
    })
}

// Even when the element type or other dimensions are unknown, a
// multi-bit final dimension alone rules out a scalar connection.
fn packed_width(kind: &[&str], ranges: &Ranges<'_>, scalar: bool) -> Option<usize> {
    let open = kind.iter().rposition(|w| *w == "[")?;
    if !scalar && !logic_kind(&kind[..open]) {
        return None;
    }
    range_width(&kind[open..], ranges)
}

// Do not confuse an overflowing literal span with an unknown parameter.
// Each resolved packed dimension contributes to the total bit count.
fn mapped_width(kind: &[&str], ranges: &Ranges<'_>, scalar: bool) -> Result<Option<usize>> {
    let (base, mut dims) = kind.split_at(boundary(kind, &["["]));
    if dims.is_empty() || !logic_kind(base) {
        return Ok(packed_width(kind, ranges, scalar));
    }
    let invalid = "COSIM-WIDTH: invalid or overflowing packed range";
    let mut bits = 1usize;
    let mut known = true;
    while let ["[", tail @ ..] = dims {
        let end = boundary(tail, &["]"]);
        let (dim, rest) = dims.split_at_checked(end + 2).ok_or(invalid)?;
        let range = &tail[..end];
        if !range.contains(&":") || range.starts_with(&[":"]) || range.ends_with(&[":"]) {
            return Err(invalid.into());
        }
        if let Some(width) = range_width(dim, ranges) {
            bits = bits.checked_mul(width).ok_or(invalid)?;
        } else if ranges.bounds(dim).is_some() || range.split(|&w| w == ":").any(oversized_index) {
            return Err(invalid.into());
        } else {
            known = false;
        }
        dims = rest;
    }
    Ok((dims.is_empty() && (known || (scalar && bits > 1))).then_some(bits))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Crossing {
    L2E,
    E2L,
    Bidir,
    R2E,
    E2R,
    N2E,
}

#[derive(Default, Debug)]
struct Checked<'a> {
    inputs: BTreeSet<&'a str>,
    input_defaults: BTreeSet<&'a str>,
    initializers: Vec<&'a str>,
    body_defaults: bool,
    inferred: BTreeMap<String, Crossing>,
    ranges: BTreeMap<String, (i128, i128)>,
    lower: Vec<(&'a str, String)>,
    real: BTreeSet<String>,
}

// Partial walks for range discovery and ACMI do not yet know all connections.
fn connected<'a>(mapped: &Mappings<'a>, runner: Option<&'a str>) -> Result<BTreeSet<&'a str>> {
    let Some(specs) = runner else {
        return Ok(mapped
            .iter()
            .filter_map(|(&name, m)| (m.1 == "input").then_some(name))
            .collect());
    };
    let mut names = BTreeSet::new();
    for spec in specs.split_ascii_whitespace() {
        if let Some((pins, _)) = spec.split_once(':') {
            for pin in pins.split(',') {
                if !names.insert(pin) {
                    return Err(
                        format!("COSIM-INPUT-DUPLICATE: multiple bindings for {pin}").into(),
                    );
                }
            }
        }
    }
    Ok(names)
}

type Mappings<'a> = BTreeMap<&'a str, (&'a str, &'a str, usize)>;

fn check_module<'a>(
    words: &[&'a str],
    top: &str,
    mapped: &Mappings<'_>,
    udn: &BTreeMap<String, usize>,
    portable: bool,
    leaf: Option<&hierarchy::Leaf<'_>>,
) -> Result<Checked<'a>> {
    inspect_module(words, top, mapped, udn, portable, leaf, None)
}

fn inspect_module<'a>(
    words: &[&'a str],
    top: &str,
    mapped: &Mappings<'_>,
    udn: &BTreeMap<String, usize>,
    portable: bool,
    leaf: Option<&hierarchy::Leaf<'_>>,
    mut inventory: Option<&mut inventory::Inventory>,
) -> Result<Checked<'a>> {
    legacy::package(words)?;
    let check_legacy_port = |name: &str, kind: &[&str]| -> Result<()> {
        if udn.contains_key(name) || mapped.get(name).is_some_and(|m| m.0 == "acmi") {
            legacy::port(top, name, kind)?;
        }
        Ok(())
    };
    let mut checked = Checked::default();
    let lower = &mut checked.lower;
    let mut found = BTreeSet::new();
    let mut rest = words;
    let mut validate_direction =
        |name: &str, actual: &str, kind: Option<&[&str]>, ranges: &mut Ranges<'_>| -> Result<()> {
            let Some(&(mapping, expected, width)) = mapped.get(name) else {
                return Ok(());
            };
            let (actual, expected) = match leaf {
                Some(leaf) => leaf.directions(name, actual, expected)?,
                None => (actual, expected),
            };
            // A non-ANSI select does not inherit the type or packed width
            // of the whole net. The harness checks its elaborated width.
            let scalar = kind.is_some_and(logic_kind);
            let kind = kind.unwrap_or_default();
            if mapping == "host" && width > 1 && !scalar {
                let bounds = ranges.resolve(name, kind, width)?;
                checked.ranges.insert(name.to_owned(), bounds);
            }
            let bits = mapped_width(kind, ranges, width <= 1)?;
            if mapping == "acmi" {
                // A scalar node and a singleton nodes array both carry one
                // logic bit. norton_net preserves that distinction in its shape.
                let width = width.max(1);
                let crossing = match (actual, kind.last().copied()) {
                    ("inout", Some("wire")) if kind == ["wire"] => Crossing::Bidir,
                    ("inout", Some("norton_net" | "EEnet" | "interconnect")) => Crossing::N2E,
                    ("input" | "output", Some("norton_net" | "EEnet")) => {
                        return Err(format!("norton_net requires inout on {top}.{name}").into())
                    }
                    ("input", Some("real" | "realtime")) => Crossing::E2R,
                    ("output", Some("real" | "realtime")) => Crossing::R2E,
                    ("input", _) => Crossing::E2L,
                    ("output", _) => Crossing::L2E,
                    _ => return Err(format!("{}: {top}.{name}", super::map::INOUT).into()),
                };
                if matches!(crossing, Crossing::L2E | Crossing::E2L)
                    && ((width != 1 && scalar) || bits.is_some_and(|bits| bits != width))
                {
                    return Err(format!(
                        "COSIM-WIDTH: {top}.{name} does not match {width} ACMI nodes"
                    )
                    .into());
                }
                if checked.inferred.insert(name.into(), crossing).is_some() {
                    return Err(format!("ambiguous ACMI port {top}.{name}").into());
                }
                return Ok(());
            }
            if matches!(actual, "inout" | "interconnect") {
                return Err(format!("{}: {top}.{name}", super::map::INOUT).into());
            }
            if actual != expected {
                return Err(format!(
                    "COSIM-DIRECTION: {top}.{name} is {actual}, expected {expected} for {mapping}"
                )
                .into());
            }
            if matches!(kind.last(), Some(&"real" | &"realtime")) {
                if !matches!(mapping, "d2a_real" | "a2d_real") {
                    return Err(format!(
                        "COSIM-WIDTH: {top}.{name} is real, incompatible with {mapping}"
                    )
                    .into());
                }
                checked.real.insert(name.to_owned());
            } else if scalar && width > 1 {
                return Err(format!(
                    "COSIM-WIDTH: {top}.{name} is scalar, expected {width} bits for {mapping}"
                )
                .into());
            } else if let Some(bits) = bits.filter(|&bits| bits != width) {
                if width == 1 {
                    return Err(
                        format!("COSIM-WIDTH: {top}.{name} must be scalar for {mapping}").into(),
                    );
                }
                return Err(format!(
                    "COSIM-WIDTH: {top}.{name} is {bits} bits, expected {width} for {mapping}"
                )
                .into());
            }
            if matches!(mapping, "a2d" | "d2a") {
                // A default can help diagnose a width mismatch, but an
                // override can shift or reverse indices at the same width.
                let dimension = &kind[boundary(kind, &["["])..];
                // A scalar split I/O pin has no bit labels to reorder.
                if let Some(bounds) = parse_range(dimension, literal_index) {
                    check_labels(bounds, width)?;
                    checked.ranges.insert(name.to_owned(), bounds);
                } else if width > 1 && (!dimension.is_empty() || kind.contains(&"`")) {
                    return Err(format!(
                        "COSIM-WIDTH: cannot resolve packed indices of {top}.{name}: \
                         use literal integer bounds"
                    )
                    .into());
                }
            }
            Ok(())
        };
    while let Some(i) = rest
        .iter()
        .position(|&w| w == "module" || w == "macromodule")
    {
        rest = &rest[i + 1..];
        if matches!(rest.first(), Some(&"static" | &"automatic")) {
            rest = &rest[1..];
        }
        if rest.first().map(|s| sv_name(s)) != Some(top) {
            continue;
        }
        let module = rest[1..]
            .split_inclusive(|w| *w == "endmodule")
            .next()
            .filter(|decl| decl.last() == Some(&"endmodule"))
            .ok_or_else(|| format!("COSIM-DIRECTION: missing endmodule for {top}"))?;
        if hierarchy::modules(&rest[1 + module.len()..]).contains_key(top) {
            return Err(format!("COSIM-DIRECTION: duplicate module {top}").into());
        }
        rest = after_header_imports_and_parameters(module);
        if !matches!(rest.first(), Some(&"(" | &";")) {
            return Err(format!("COSIM-DIRECTION: malformed module header for {top}").into());
        }
        // Instance overrides may change parameterized widths. The harness
        // checks $bits on the actual instance after simulator elaboration.
        let parameters = if leaf.is_some_and(|l| l.overridden) {
            &[][..]
        } else {
            &module[..module.len() - rest.len()]
        };

        let mut internal = BTreeMap::new();
        let mut unbound = BTreeMap::new();
        let mut declared = BTreeSet::new();
        if let Some(header) = rest.strip_prefix(&["("]) {
            let end = boundary(header, &[")"]);
            let mut ports = &header[..end];
            rest = header
                .get(end + 1..)
                .filter(|tail| tail.first() == Some(&";"))
                .ok_or_else(|| format!("COSIM-DIRECTION: expected ); after ports of {top}"))?;
            let ansi = ports
                .iter()
                .any(|w| matches!(*w, "input" | "output" | "inout" | "ref"))
                || {
                    let first = &ports[..boundary(ports, &[","])];
                    !first.starts_with(&["."])
                        && !first.starts_with(&["{"])
                        && declared_name(first)
                            .is_some_and(|name| first.first().is_some_and(|w| sv_name(w) != name))
                };
            let body = rest
                .strip_suffix(&["endmodule"])
                .ok_or("missing endmodule")?;
            if leaf.is_some() && (!ansi || body != [";"] || ports.contains(&"=")) {
                return Err(format!("expected an empty ANSI analog stub for {top}").into());
            }
            let mut ranges = Ranges::new(words, top, parameters, &[]);
            let mut position = 0;
            let mut direction = "inout"; // Default direction of the first ANSI port.
            let mut kind = &[][..];
            let mut lowered = false;
            let mut locals = String::new();
            while !ports.is_empty() {
                let comma = boundary(ports, &[","]);
                let port = &ports[..comma];
                ports = ports.get(comma + 1..).unwrap_or_default();
                if let Some(index) = declared_index(port) {
                    let name = sv_name(port[index]);
                    if !declared.insert(name) {
                        return Err(format!("COSIM-DIRECTION: duplicate port {top}.{name}").into());
                    }
                    if ansi
                        && mapped.contains_key(name)
                        && matches!(port, [".", _, "(", ")"] | [_, ".", _, "(", ")"])
                    {
                        return Err(format!("COSIM-DIRECTION: empty alias {top}.{name}").into());
                    }
                    if !ansi {
                        if inventory.is_some()
                            || mapped.contains_key(name)
                            || udn.contains_key(name)
                        {
                            if !record_port_refs(&mut internal, name, port) {
                                return Err(
                                    format!("COSIM-DIRECTION: empty alias {top}.{name}").into()
                                );
                            }
                        } else {
                            // Even an unused alias can refer to an input with a default.
                            record_port_refs(&mut unbound, name, port);
                        }
                        continue;
                    }
                    let tail = match port {
                        ["input" | "inout" | "output" | "ref", tail @ ..] => {
                            direction = port[0];
                            tail
                        }
                        ["interconnect", ..] => {
                            direction = "inout";
                            port
                        }
                        _ => port,
                    };
                    let pos = index
                        .checked_sub(port.len() - tail.len())
                        .ok_or_else(|| format!("COSIM-DIRECTION: missing port name in {top}"))?;
                    let inherited = pos == 0 && port == tail;
                    if !inherited {
                        kind = &tail[..pos];
                        lowered = false;
                    }
                    let ic = kind.first() == Some(&"interconnect");
                    let suffix = &tail[pos + 1..];
                    let (dimension, initializer) = suffix.split_at(boundary(suffix, &["="]));
                    if direction == "input" && leaf.is_none() {
                        checked.inputs.insert(name);
                    }
                    if direction == "input" && !initializer.is_empty() && leaf.is_none() {
                        checked.input_defaults.insert(name);
                        checked.initializers.extend_from_slice(initializer);
                    }
                    if let Some(ports) = &mut inventory {
                        ports.record(name, direction, kind, dimension, &ranges)?;
                        continue;
                    }
                    let mapping = mapped.get(name).map(|m| m.0);
                    check_legacy_port(name, kind)?;
                    if let Some(leaf) = leaf.filter(|_| mapping.is_some()) {
                        if !dimension.is_empty() {
                            return Err(format!(
                                "unsupported analog port declaration {top}.{name}"
                            )
                            .into());
                        }
                        leaf.check_connection(name, position)?;
                    }
                    position += 1;
                    // Check the same declaration and array bounds for dry-run
                    // inference and backend lowering. Only the latter edits SV.
                    let inferred_udn = mapping == Some("acmi")
                        && (ic || matches!(kind.last(), Some(&"norton_net" | &"EEnet")));
                    let size = udn
                        .get(name)
                        .copied()
                        .or_else(|| inferred_udn.then(|| mapped[name].2));
                    if mapping == Some("inout")
                        || (mapping == Some("acmi") && direction == "inout" && kind == ["wire"])
                    {
                        if direction != "inout" || kind != ["wire"] || !dimension.is_empty() {
                            return Err(format!("{}: {top}.{name}", super::map::INOUT).into());
                        }
                        if mapping == Some("acmi") {
                            validate_direction(name, direction, Some(kind), &mut ranges)?;
                        } else {
                            let decl = lower::wire(name, body, module, lower, &mut locals)?;
                            lower::replace(lower, port, decl);
                            lowered = true;
                        }
                    } else if let Some(size) = size {
                        if direction != "inout"
                            || !matches_shape(dimension, size, parameters)
                            || !matches!(
                                kind,
                                ["norton_net" | "EEnet"]
                                    | ["zams_norton_pkg", ":", ":", "norton_net" | "EEnet"]
                                    | ["interconnect"]
                            )
                            || !found.insert(name)
                        {
                            return Err(format!("COSIM-UDN-PORT: {top}.{name} requires matching inout norton_net or interconnect (scalar or [0:N-1])").into());
                        }
                        if inferred_udn {
                            validate_direction(name, direction, Some(kind), &mut ranges)?;
                        } else if portable || size > 0 {
                            let inputs = if portable {
                                lower::norton_net(
                                    name,
                                    size,
                                    kind.last() == Some(&"EEnet"),
                                    body,
                                    module,
                                    lower,
                                    &mut locals,
                                )?
                            } else {
                                array_inputs(name, size, module, &mut locals)?
                            };
                            lower::replace(lower, port, inputs);
                            lowered = true;
                        } else if inherited && (ic || lowered) {
                            lower.push((
                                port[0],
                                format!("inout zams_norton_pkg::norton_net {name}"),
                            ));
                            lowered = true;
                        } else if ic {
                            let direction = if port == tail { "inout " } else { "" };
                            lower
                                .push((kind[0], format!("{direction}zams_norton_pkg::norton_net")));
                            lowered = true;
                        }
                    } else {
                        if mapping.is_some() && dimension.starts_with(&["["]) {
                            return Err(format!(
                                "COSIM-WIDTH: unpacked port {top}.{name} requires norton_net"
                            )
                            .into());
                        }
                        validate_direction(
                            name,
                            if ic { "interconnect" } else { direction },
                            Some(kind),
                            &mut ranges,
                        )?;
                        if lowered {
                            lower.push((port[0], format!("inout {} {}", kind.join(""), port[0])));
                            lowered = false;
                        }
                    }
                }
            }
            if !locals.is_empty() {
                // Module time declarations must precede all other items.
                let mut insertion = rest;
                while let [";", "timeunit" | "timeprecision", tail @ ..] = insertion {
                    insertion = &tail[boundary(tail, &[";"])..];
                }
                let semi = insertion
                    .first()
                    .filter(|s| **s == ";")
                    .ok_or("COSIM-UDN-PORT: expected ;")?;
                lower.push((*semi, format!(";\n{locals}")));
            }
        }
        if let Some(name) = mapped.keys().find(|name| !declared.contains(**name)) {
            let code = match mapped[name].0 {
                "inout" => "COSIM-INOUT",
                "host" => "COSIM-WIDTH",
                _ => "COSIM-DIRECTION",
            };
            let hint = declared
                .iter()
                .find(|port| port.eq_ignore_ascii_case(name))
                .map(|port| format!(" (SV names are case-sensitive, found {port})"))
                .unwrap_or_default();
            return Err(format!("{code}: missing mapped port {top}.{name}{hint}").into());
        }
        // Only module-scope port declarations count. Task/function formals
        // may reuse a DUT port's name with a different direction.
        // Non-ANSI ports can split the direction and data declarations
        // (output y; real y;). Resolve both before choosing the adapter.
        let mut rest = if internal.is_empty() && unbound.is_empty() {
            &[][..]
        } else {
            rest
        };
        let mut ranges = Ranges::new(words, top, parameters, rest);
        let mut directions = BTreeMap::new();
        let mut real_data = BTreeSet::new();
        let mut block_depth = 0usize;
        while let Some((&word, tail)) = rest.split_first() {
            rest = tail;
            match word {
                "endmodule" => break,
                "disable" | "wait" if rest.first() == Some(&"fork") => rest = &rest[1..],
                "begin" | "fork" | "generate" => block_depth += 1,
                "end" | "join" | "join_any" | "join_none" | "endgenerate" => {
                    block_depth = block_depth.saturating_sub(1);
                }
                "extern" | "import" | "export" | "typedef" => {
                    rest = rest.get(boundary(rest, &[";"]) + 1..).unwrap_or_default();
                }
                // A default clocking reference has no block body.
                "clocking" if rest.get(1) == Some(&";") => (),
                "function" | "task" | "class" | "module" | "clocking" | "covergroup" => {
                    let end = match word {
                        "function" => "endfunction",
                        "task" => "endtask",
                        "class" => "endclass",
                        "clocking" => "endclocking",
                        "covergroup" => "endgroup",
                        _ => "endmodule",
                    };
                    rest = rest
                        .iter()
                        .position(|&w| w == end)
                        .map_or(&[][..], |i| &rest[i + 1..]);
                }
                // Ignore block locals, casts and parameter types.
                "real" | "realtime"
                    if block_depth != 0
                        || !matches!(
                            module.get(module.len() - rest.len() - 2),
                            Some(&";" | &"wire" | &"var" | &"end" | &"endfunction" | &"endtask")
                        ) =>
                {
                    continue;
                }
                "input" | "output" | "inout" | "interconnect" | "ref" | "real" | "realtime" => {
                    let mut kind = &[][..];
                    loop {
                        let i = boundary(rest, &[",", ";"]);
                        let decl = &rest[..i];
                        if let Some(pos) = declared_index(decl) {
                            let name = sv_name(decl[pos]);
                            // A default initializer or unpacked dimension is
                            // not part of the type inherited by the next port.
                            if pos > 0 {
                                kind = &decl[..pos];
                            }
                            if word == "input" {
                                for pin in internal
                                    .get(name)
                                    .into_iter()
                                    .chain(unbound.get(name))
                                    .flatten()
                                {
                                    checked.inputs.insert(pin.external);
                                }
                            }
                            let suffix = &decl[pos + 1..];
                            let initializer = &suffix[boundary(suffix, &["="])..];
                            if word == "input" && !initializer.is_empty() {
                                let pins = internal.get(name).into_iter().chain(unbound.get(name));
                                for pin in pins.flatten() {
                                    checked.input_defaults.insert(pin.external);
                                }
                                checked.initializers.extend_from_slice(initializer);
                                checked.body_defaults = true;
                            }
                            if let Some(externals) = internal.get(name) {
                                for pin in externals {
                                    check_legacy_port(pin.external, kind)?;
                                }
                                if decl.get(pos + 1) == Some(&"[") {
                                    return Err(format!(
                                        "COSIM-WIDTH: unsupported unpacked port {top}.{name}"
                                    )
                                    .into());
                                }
                            }
                            if matches!(word, "real" | "realtime") {
                                real_data.insert(name);
                            } else if internal.contains_key(name)
                                && directions.insert(name, (word, kind)).is_some()
                            {
                                return Err(format!(
                                    "COSIM-DIRECTION: duplicate direction for {top}.{name}"
                                )
                                .into());
                            }
                        }
                        let more = rest.get(i) == Some(&",");
                        rest = rest.get(i + 1..).unwrap_or_default();
                        if !more {
                            break;
                        }
                    }
                }
                _ => (),
            }
        }
        if let Some(name) = udn.keys().find(|name| !found.contains(name.as_str())) {
            return Err(format!("COSIM-UDN-PORT: missing ANSI port {top}.{name}").into());
        }
        for (name, externals) in internal {
            let Some(&(direction, kind)) = directions.get(name) else {
                return Err(format!(
                    "COSIM-DIRECTION: missing direction for {top}.{} ({name})",
                    externals[0].external
                )
                .into());
            };
            for pin in externals {
                let external = pin.external;
                if let Some(&(_, _, width)) = mapped.get(external) {
                    pin.check_select(kind, &ranges, width, top)?;
                }
                // Only a whole-net alias inherits its declared type.
                let kind = if !pin.single || !pin.select.is_empty() {
                    None
                } else if kind.is_empty() && real_data.contains(name) {
                    Some(&["real"][..])
                } else {
                    Some(kind)
                };
                if let Some(ports) = &mut inventory {
                    let kind = kind
                        .ok_or_else(|| format!("unsupported port expression {top}.{external}"))?;
                    ports.record(external, direction, kind, &[], &ranges)?;
                    continue;
                }
                let mapping = mapped[external].0;
                if mapping == "inout"
                    || (mapping == "acmi" && matches!(direction, "inout" | "interconnect"))
                {
                    return Err(format!(
                        "{}: {top}.{external} requires an ANSI declaration",
                        super::map::INOUT
                    )
                    .into());
                }
                validate_direction(external, direction, kind, &mut ranges)?;
            }
        }
        return Ok(checked);
    }
    Err(format!("could not find SV port declarations for top module {top}").into())
}

// Stop at the matching colon or the end of this operand, ignoring package
// qualifiers, nested conditionals and punctuation inside calls or selects.
fn branch_end(words: &[&str]) -> usize {
    let mut i = 0;
    let mut nested = 0;
    while i < words.len() {
        i += boundary(&words[i..], &["?", ":", ",", ";", ")", "]", "}"]);
        match &words[i..] {
            [":", ":", ..] => i += 2,
            ["?", ..] => {
                nested += 1;
                i += 1;
            }
            [":", ..] if nested > 0 => {
                nested -= 1;
                i += 1;
            }
            _ => break,
        }
    }
    i
}

// Include typed variables, nets and struct-returning functions, even when
// the constructors occur in separate statements from the selection.
fn struct_names<'a>(words: &[&'a str]) -> BTreeSet<&'a str> {
    let mut types = BTreeSet::from(["norton_t", "norton_net", "interconnect"]);
    let mut names = BTreeSet::from(["norton_thv", "norton_isrc", "norton_host", "norton_resolve"]);
    for (i, word) in words.iter().enumerate() {
        if !types.contains(word) {
            continue;
        }
        let mut tail = &words[i + 1..];
        let prefix = &words[..i];
        if matches!(
            prefix,
            [.., "typedef" | "nettype"] | [.., "typedef" | "nettype", _, ":", ":"]
        ) {
            if let Some(&alias) = tail.first() {
                types.insert(alias);
            }
            continue;
        }
        while let [name, rest @ ..] = tail {
            if !name.starts_with(ident) && !name.starts_with('\\') {
                break;
            }
            names.insert(sv_name(name));
            let end = boundary(rest, &[",", ";", ")"]);
            let [",", more @ ..] = &rest[end..] else {
                break;
            };
            if matches!(more, ["input" | "output" | "inout" | "ref", ..]) {
                break;
            }
            tail = more;
        }
    }
    names.extend(types);
    // A let or untyped parameter can hide the constructor behind an
    // identifier. Split only at declaration commas, never at call arguments.
    for (i, word) in words.iter().enumerate() {
        if !matches!(*word, "let" | "parameter" | "localparam") {
            continue;
        }
        let mut tail = &words[i + 1..];
        loop {
            let (decl, rest) = tail.split_at(boundary(tail, &[",", ";", ")"]));
            let eq = boundary(decl, &["="]);
            if let (Some(name), Some(rhs)) = (declared_name(decl), decl.get(eq + 1..)) {
                if contains_driver(rhs, &names) {
                    names.insert(name);
                }
            }
            let [",", more @ ..] = rest else { break };
            if matches!(more, ["parameter" | "localparam", ..]) {
                break;
            }
            tail = more;
        }
    }
    names
}

fn contains_driver(branch: &[&str], names: &BTreeSet<&str>) -> bool {
    branch.iter().enumerate().any(|(i, word)| {
        if branch[i..].starts_with(&["'", "{"]) {
            return true;
        }
        if !names.contains(sv_name(word)) {
            return false;
        }
        // Reading a field such as pad[k].V yields a scalar.
        let mut tail = &branch[i + 1..];
        while let ["[", rest @ ..] = tail {
            tail = rest.get(boundary(rest, &["]"]) + 1..).unwrap_or_default();
        }
        !tail.starts_with(&["."])
    })
}

// Native UDN elaboration can discard extra positional arguments. Count
// top-level arguments on the preprocessed tokens before backend dispatch.
fn check_norton_calls(words: &[&str]) -> Result<()> {
    for (i, &name) in words.iter().enumerate() {
        let expected = match name {
            "ee_abs" | "ee_supply" => 4,
            "norton_isrc" => 2,
            "norton_thv" => 3,
            _ => continue,
        };
        let Some(args) = words[i + 1..].strip_prefix(&["("]) else {
            continue;
        };
        let end = boundary(args, &[")"]);
        let mut rest = &args[..end];
        let mut count = 0;
        while !rest.is_empty() {
            let n = boundary(rest, &[","]);
            if n == 0 || n + 1 == rest.len() {
                return Err(
                    format!("COSIM-UDN-DRIVER: {name} requires {expected} arguments").into(),
                );
            }
            count += 1;
            rest = rest.get(n + 1..).unwrap_or_default();
        }
        if count != expected {
            return Err(format!(
                "COSIM-UDN-DRIVER: {name} expects {expected} arguments, got {count}"
            )
            .into());
        }
    }
    Ok(())
}

// Portable lowering can only decompose direct driver calls.
fn reject_struct_conditionals(words: &[&str]) -> Result<()> {
    if !words.contains(&"?") {
        return Ok(());
    }
    let names = struct_names(words);
    for (i, &word) in words.iter().enumerate() {
        if word != "?" {
            continue;
        }
        let tail = &words[i + 1..];
        let (yes, rest) = tail.split_at(branch_end(tail));
        let no = rest.strip_prefix(&[":"]).unwrap_or_default();
        if contains_driver(yes, &names) || contains_driver(&no[..branch_end(no)], &names) {
            return Err("COSIM-UDN-TERNARY: pass enable to norton_thv or norton_isrc instead of selecting struct drivers with ?:".into());
        }
    }
    Ok(())
}

pub(super) struct Sky130 {
    // The selected POR ports can change between trials of the same image.
    pub scalar_ports: BTreeSet<String>,
    pub masked: bool,
}

struct PinnedHeaders {
    scratch: crate::Scratch,
    names: Vec<String>,
}

pub(super) struct Validated {
    bindings: Bindings,
    pub(super) vhdl: Vec<(usize, PathBuf)>,
    pub power: Option<power::PowerPorts>,
    pub sky130: Option<std::result::Result<Sky130, String>>,
    pub ranges: BTreeMap<String, (i128, i128)>,
    pub check_timescales: Vec<String>,
    lowered: BTreeMap<usize, String>,
    sources: Vec<PathBuf>,
    // Pinned includes must remain available for every build of this design.
    headers: Option<PinnedHeaders>,
    pub dpi_timing: bool,
    pub real: BTreeSet<String>,
}

// Includes and macros can supply the module itself or change port directions.
pub(super) fn needs_preprocessing(words: &[&str]) -> bool {
    words.windows(2).any(|w| {
        w[0] == "`"
            && !matches!(
                w[1],
                "timescale"
                    | "default_nettype"
                    | "celldefine"
                    | "endcelldefine"
                    | "resetall"
                    | "line"
            )
    })
}

pub(super) fn read_sources(sources: &[PathBuf]) -> std::io::Result<Vec<String>> {
    sources.iter().map(|path| read_sv(path)).collect()
}

pub(super) struct SourceText<'a> {
    inputs: &'a [String],
    files: Vec<PathBuf>,
    headers: Option<PinnedHeaders>,
    include_args: Vec<OsString>,
}

impl Validated {
    // Both elaboration and harness compilation need the same package and
    // lowered DUT files in compilation order, with their original directives.
    pub(super) fn dut_sources(
        &self,
        dir: &Path,
        map: &Map,
        verilator: bool,
    ) -> Result<Vec<PathBuf>> {
        let mut files = self.sources.clone();
        // A lowered DUT moves into a fresh directory. Keep the whole header
        // tree next to it for preprocessors that search siblings first.
        if let Some(headers) = &self.headers {
            for name in &headers.names {
                std::fs::copy(headers.scratch.0.join(name), dir.join(name))?;
            }
        }
        for (&index, text) in &self.lowered {
            files[index] = dir.join(format!("dut-{index}.sv"));
            std::fs::write(&files[index], text)?;
        }
        for (index, path) in &self.vhdl {
            files.insert(*index, path.clone());
        }
        if map.udn != 0 && !verilator {
            let package = dir.join("zams_norton_pkg.sv");
            let source = if map.portable_udn {
                include_str!("portable_norton.sv")
            } else {
                include_str!("zams_norton_pkg.sv")
            };
            std::fs::write(&package, source)?;
            files.insert(0, package);
        }
        Ok(files)
    }
}

fn preprocess(
    files: &[PathBuf],
    backend: &Backend,
    include_args: &[OsString],
    dir: &Path,
) -> Result<String> {
    let preprocessed = dir.join("preprocessed.sv");
    let is_icarus = matches!(backend, Backend::Sv(DigitalBackend::Icarus(_)));
    let mut cpp = match backend {
        Backend::Sv(DigitalBackend::Icarus(bin)) => {
            let mut cmd = crate::env_compat::child_command(bin);
            cmd.args(["-g2012", "-E", "-o"])
                .arg(crate::digital::sv_path(&preprocessed, true));
            cmd
        }
        Backend::Verilator(bin) => {
            let mut cmd = crate::env_compat::child_command(bin);
            // Match the DPI build: separate headers may redefine a macro.
            cmd.args(super::dpi::SV_FLAGS).args(["-E", "-P"]);
            cmd
        }
        Backend::Sv(DigitalBackend::Xezim(bin)) => {
            let mut cmd = crate::env_compat::child_command(bin);
            cmd.arg("--preprocess")
                .env("XEZIM_CACHE_DIR", dir.join("cache"));
            cmd
        }
        Backend::Sv(DigitalBackend::Cmd(_)) => {
            return Err("SV port validation under --digital-backend sv-cmd requires preprocessed --sv input for sources with macros, includes or conditional directives".into());
        }
    };
    zams_cli::env_compat::set_child_temp_dir(&mut cpp, crate::compile::tool_path(dir).as_ref());
    if matches!(backend, Backend::Sv(DigitalBackend::Xezim(_))) {
        // Xezim peers expect defines before include paths. Keep user defines
        // before the harness defines, as in the actual compilation.
        let dirs = include_args
            .as_chunks::<2>()
            .0
            .iter()
            .take_while(|pair| pair[0] == "-I")
            .count();
        let (includes, defines) = include_args.split_at(2 * dirs);
        cpp.args(defines)
            .args(crate::digital::XEZIM_HARNESS_DEFINES)
            .args(includes);
    } else {
        cpp.args(include_args);
    }
    let output = cpp
        .args(files.iter().map(|s| crate::digital::sv_path(s, is_icarus)))
        .output()
        .map_err(|e| crate::digital::start_error(Path::new(cpp.get_program()), e))?;
    if !output.status.success() {
        return Err(format!(
            "preprocessing SV port declarations: {}",
            String::from_utf8_lossy(&output.stderr)
        )
        .into());
    }
    Ok(if is_icarus {
        read_sv(&preprocessed)?
    } else {
        String::from_utf8(output.stdout)?
    })
}

pub(super) fn inspect_sources<T>(
    project: &HdlProject,
    backend: &Backend,
    mut include_args: Vec<OsString>,
    inspect: impl FnOnce(SourceText<'_>, &[&str], bool) -> Result<T>,
) -> Result<T> {
    let mut files = project.paths(Language::Sv);
    let mut inputs = read_sources(&files)?;
    let words: Vec<_> = inputs.iter().flat_map(|src| tokens(src)).collect();
    if !needs_preprocessing(&words) {
        return inspect(
            SourceText {
                inputs: &inputs,
                files,
                headers: None,
                include_args,
            },
            &words,
            false,
        );
    }
    // Xezim consumes active timescale directives during preprocessing.
    let confirm_scales = matches!(backend, Backend::Sv(DigitalBackend::Xezim(_)))
        && words
            .windows(2)
            .any(|w| w[0] == "`" && matches!(w[1], "include" | "timescale"));
    let scratch = crate::Scratch::new()?;
    let names = includes::pin(&mut files, &mut inputs, &project.includes, &scratch.0)?;
    if !names.is_empty() && !matches!(backend, Backend::Sv(DigitalBackend::Cmd(_))) {
        // Regenerate the Icarus -grelative-include prefix with the first -I.
        // This keeps Xezim's -I pairs contiguous and Verilator's -Idir intact.
        let prefix = usize::from(matches!(backend, Backend::Sv(DigitalBackend::Icarus(_))));
        include_args.splice(
            ..prefix,
            backend.include_args(std::slice::from_ref(&scratch.0))?,
        );
    }
    let expanded = preprocess(&files, backend, &include_args, &scratch.0)?;
    inspect(
        SourceText {
            inputs: &inputs,
            files,
            headers: (!names.is_empty()).then_some(PinnedHeaders { scratch, names }),
            include_args,
        },
        &tokens(&expanded),
        confirm_scales,
    )
}

// Discovery and direction inference must see the same active compilation unit.
pub(super) fn inspect_project<T>(
    flags: &super::Flags,
    includes: &[PathBuf],
    map: &Map,
    inspect: impl FnOnce(&[&str]) -> Result<T>,
) -> Result<T> {
    let backend = map.sv_backend(flags)?;
    let (project, args) = super::compile_project(flags, includes, &backend)?;
    inspect_sources(&project, &backend, args, |_, words, _| inspect(words))
}

pub(super) fn top_port_list<'a>(words: &'a [&'a str], top: &str) -> Result<Option<&'a [&'a str]>> {
    let modules = hierarchy::modules(words);
    let Some(decl) = modules.get(top) else {
        return Ok(None);
    };
    let decl = decl.ok_or_else(|| format!("COSIM-AUTO-CONNECT: ambiguous top {top}"))?;
    let (_, ports, _) = hierarchy::module_parts(decl)?;
    Ok(Some(ports))
}

pub(super) fn infer<'a>(
    flags: &super::Flags,
    includes: &[PathBuf],
    map: &Map,
    names: impl Iterator<Item = (&'a str, usize)>,
) -> Result<BTreeMap<String, Crossing>> {
    let mut mapped = Mappings::new();
    for (name, size) in names {
        if mapped.insert(name, ("acmi", "", size)).is_some() {
            return Err(format!("duplicate SV port {name:?}").into());
        }
    }
    // Foreign inouts must fail with the original source location before
    // a simulator preprocessor or runner can reject their declarations.
    if flags.contains_key("--sv") || flags.contains_key("-f") {
        electrical::screen_foreign(flags, includes, &mapped)?;
    }
    let infer = |words: &[&str]| -> Result<_> {
        let inferred;
        let top = if let Some(top) = flags.get("--top") {
            top
        } else {
            inferred = inventory::extract(words, None)?;
            &inferred.top
        };
        Ok(check_ports(words, top, &mapped, &BTreeMap::new(), false)?.inferred)
    };
    if let Some(controller) = &map.controller {
        if controller.companion && mapped.keys().any(|name| name.contains('.')) {
            let path = controller.celox_source().ok_or("COSIM-ACMI-BACKEND: Celox and Veryl runners require top-level ports or a direct Celox SV stub in one file")?;
            return infer(&tokens(&read_sv(path)?));
        }
        return infer(&tokens(&controller.interface()?));
    }
    inspect_project(flags, includes, map, infer)
}

pub(super) fn validate(
    project: &mut HdlProject,
    top: &str,
    map: &Map,
    backend: &Backend,
    include_args: Vec<OsString>,
) -> Result<(Validated, Vec<OsString>)> {
    let (mut validated, args) = inspect_sources(
        project,
        backend,
        include_args,
        |source, words, confirm_scales| {
            if !map.udn_shapes.is_empty() {
                check_norton_calls(words)?;
                if map.portable_udn {
                    reject_struct_conditionals(words)?;
                }
            }
            let mut validated =
                validate_ports(source.inputs, words, confirm_scales, top, map, backend)?;
            validated.vhdl = project
                .units
                .iter()
                .enumerate()
                .filter(|(_, u)| u.language == Language::Vhdl)
                .map(|(i, u)| (i, u.path.clone()))
                .collect();
            validated.sources = source.files;
            validated.headers = source.headers;
            elaboration::check(backend, top, &validated, map, &source.include_args, words)?;
            hierarchy::observe(words, top, &map.rtl, &mut validated.real)?;
            if map.power_domains.iter().any(|d| d.requires_four_state())
                && !matches!(backend, Backend::Sv(DigitalBackend::Cmd(_)))
            {
                validated.power = Some(
                    power::PowerPorts::inspect(words, top, map, backend).map_err(|e| {
                        crate::outcome::input(format!("BACKEND_LACKS_4STATE_POWER: {e}"))
                    })?,
                );
            }
            if let Some(index) = map
                .d2a
                .iter()
                .position(|p| p.name == super::power::CANARY)
                .filter(|_| {
                    !map.power_domains.is_empty()
                        && !matches!(backend, Backend::Sv(DigitalBackend::Cmd(_)))
                })
            {
                let mask = matches!(backend, Backend::Verilator(_))
                    .then(|| (super::width(&map.d2a), super::width(&map.d2a[..index])));
                validated.sky130 =
                    Some(sky130::validate(words, top, mask).map_err(|e| format!("SKY130: {e}")));
            }
            if matches!(backend, Backend::Verilator(_)) {
                // Reinspect rewritten pads in the actual compilation unit.
                validated.dpi_timing =
                    !validated.lowered.is_empty() || timing::needs_lowering(words)?;
                // A two-state pin carries only aval. The explicit DPI adapter
                // assigns the matching mask in the selected, preprocessed top.
                let modules = hierarchy::modules(words);
                let assigns = |mask| {
                    modules.get(top).copied().flatten().is_some_and(|module| {
                        module
                            .windows(6)
                            .any(|w| w == ["assign", "zams_dpi", ":", ":", mask, "="])
                    })
                };
                if map.d2a.iter().any(|p| p.electrical.requires_release()) && !assigns("drive_bval")
                {
                    return Err("Verilator DPI two-state outputs cannot represent X/Z for rz or r_off. Assign zams_dpi::drive_bval in the top or use a four-state backend".into());
                }
                if map
                    .a2d
                    .iter()
                    .any(|p| p.electrical.ie.policy == zams_solve::GuardPolicy::X)
                    && !assigns("sense_four_state")
                {
                    return Err("Verilator DPI two-state inputs cannot represent x_policy=x. Assign zams_dpi::sense_four_state and consume sense_bval or use a four-state backend".into());
                }
            }
            Ok((validated, source.include_args))
        },
    )?;
    project.bindings = std::mem::take(&mut validated.bindings);
    Ok((validated, args))
}

fn apply_edits(src: &str, mut original: Vec<(&str, String)>) -> Result<String> {
    original.sort_unstable_by_key(|(token, _)| token.as_ptr());
    let mut text = src.to_owned();
    let mut limit = src.len();
    for (token, replacement) in original.into_iter().rev() {
        let offset = token.as_ptr() as usize - src.as_ptr() as usize;
        if offset + token.len() > limit {
            return Err("overlapping SV port edits".into());
        }
        text.replace_range(offset..offset + token.len(), &replacement);
        limit = offset;
    }
    Ok(text)
}

pub(super) fn mappings(map: &Map) -> Mappings<'_> {
    // Split io ports have already been expanded into the digital lists.
    let mut mapped = BTreeMap::new();
    for pin in &map.d2a {
        mapped.insert(pin.name.as_str(), ("d2a", "output", pin.nodes.len()));
    }
    for p in &map.host {
        mapped.insert(p.name.as_str(), ("host", "input", p.init.len()));
    }
    for pin in &map.a2d {
        mapped.insert(pin.name.as_str(), ("a2d", "input", pin.nodes.len()));
    }
    for ([out, oe], input, model) in map.io_ports() {
        if model.raw {
            mapped.remove(out.name.as_str());
            mapped.remove(oe.name.as_str());
            mapped.insert(input.name.as_str(), ("inout", "inout", 1));
        }
    }
    for name in map.packed_drives() {
        mapped.insert(name.as_str(), ("d2a_real", "output", 64));
    }
    for pin in map.packed_senses() {
        mapped.insert(pin.port.as_str(), ("a2d_real", "input", 64));
    }
    mapped
}

// A literal ANSI header gives us the formals without launching a controller.
// In particular, macros in an instance or memory initializer do not require
// --emit-ports. Non-ANSI declarations can live inside the module body.
fn controller_needs_interface(words: &[&str], top: &str) -> bool {
    if !needs_preprocessing(words) {
        return false;
    }
    let Ok(Some(ports)) = top_port_list(words, top) else {
        return true;
    };
    needs_preprocessing(ports)
        || (!ports.is_empty()
            && !ports
                .iter()
                .any(|w| matches!(*w, "input" | "output" | "inout" | "ref")))
}

// V4 only carries widths. Validate the mapped SV buses using the same
// declaration walk as a native harness, ignoring unrelated port shapes.
pub(super) fn controller_ranges(
    map: &mut Map,
    flags: &super::Flags,
    includes: &[PathBuf],
) -> Result<BTreeMap<String, (i128, i128)>> {
    let mapped = mappings(map);
    let mut buses = mapped.clone();
    buses.retain(|name, (kind, _, width)| {
        let option = match *kind {
            "a2d" => "--runner-a2d",
            "d2a" => "--runner-d2a",
            _ => return false,
        };
        // Explicit runner bindings can regroup several map entries into
        // one SV port. Only direct bindings have a corresponding declaration.
        *width > 1
            && flags.get(option).is_none_or(|specs| {
                specs
                    .split_ascii_whitespace()
                    .any(|spec| spec.split_once(':').is_some_and(|(pin, _)| pin == *name))
            })
    });
    let project;
    let (project, backend) = if let Some(controller) = &map.controller {
        (&controller.project, controller.backend)
    } else {
        project = HdlProject::read(flags, includes)?;
        (&project, BackendId::Celox)
    };
    let top = &project.top;
    let names = connected(&mapped, flags.get("--runner-a2d").map(String::as_str))?;
    let sources = match map.controller.as_ref().and_then(|c| c.veryl_manifest()) {
        Some(path) if top.language == Language::Veryl => {
            zams_vams::VerylProject::source_files(&path)?
        }
        _ => project.paths(top.language),
    };
    let mut inputs = read_sources(&sources)?;
    if top.language == Language::Vhdl {
        for text in &mut inputs {
            *text = text
                .lines()
                .map(|line| line.split("--").next().unwrap())
                .collect::<Vec<_>>()
                .join("\n");
        }
    }
    let mut words: Vec<_> = inputs.iter().flat_map(|src| tokens(src)).collect();
    // A controller that preprocesses the design owns the active interface.
    // Do not bind inputs from an inactive branch of a conditional header.
    let interface;
    if top.language == Language::Sv && controller_needs_interface(&words, &top.name) {
        if let Some(ctrl) = &map.controller {
            interface = ctrl.interface()?;
            words = tokens(&interface);
            if top_port_list(&words, &top.name)?.is_none() {
                return Err(format!(
                    "COSIM-HDL-TOP: missing controller interface for {}",
                    top.name
                )
                .into());
            }
        }
    }
    let checked = if top.language == Language::Vhdl {
        vhdl_inputs(&words, &top.name)?
    } else if top.language == Language::Veryl {
        let mut checked = Checked::default();
        if let Some(i) = words.windows(2).position(|w| w == ["module", &top.name]) {
            let header = &words[i + 2..];
            let header = &header[..boundary(header, &["{"])];
            for (i, field) in header.windows(3).enumerate() {
                if let [name, ":", "input"] = field {
                    checked.inputs.insert(name);
                    let tail = &header[i + 3..];
                    if tail[..boundary(tail, &[",", ")"])].contains(&"=") {
                        checked.input_defaults.insert(name);
                    }
                }
            }
        } else {
            checked.inputs.clone_from(&names);
        }
        checked
    } else if hierarchy::modules(&words).contains_key(top.name.as_str()) || !buses.is_empty() {
        check_ports(&words, &top.name, &buses, &BTreeMap::new(), false)?
    } else {
        // An external adapter can own the complete design behind its V4 interface.
        Checked {
            inputs: names.clone(),
            ..Default::default()
        }
    };
    let bindings = map.input_policy.resolve(
        top,
        &checked.inputs,
        &checked.input_defaults,
        &names,
        backend,
    )?;
    let ranges = checked.ranges;
    if let Some(ctrl) = &mut map.controller {
        ctrl.project.bindings = bindings;
    }
    Ok(ranges)
}

fn vhdl_inputs<'a>(words: &[&'a str], top: &str) -> Result<Checked<'a>> {
    let mut checked = Checked::default();
    let i = words
        .windows(3)
        .position(|w| {
            w[0].eq_ignore_ascii_case("entity")
                && w[1].eq_ignore_ascii_case(top)
                && w[2].eq_ignore_ascii_case("is")
        })
        .ok_or_else(|| format!("COSIM-HDL-TOP: missing VHDL entity {top}"))?;
    let body = &words[i + 3..];
    let Some(i) = body
        .windows(2)
        .take_while(|w| !w[0].eq_ignore_ascii_case("end"))
        .position(|w| w[0].eq_ignore_ascii_case("port") && w[1] == "(")
    else {
        return Ok(checked);
    };
    let ports = &body[i + 2..];
    for decl in ports[..boundary(ports, &[")"])].split(|w| *w == ";") {
        let Some(colon) = decl.iter().position(|w| *w == ":") else {
            continue;
        };
        let tail = &decl[colon + 1..];
        if tail.first().is_some_and(|w| {
            matches!(
                w.to_ascii_lowercase().as_str(),
                "out" | "inout" | "buffer" | "linkage"
            )
        }) {
            continue;
        }
        for name in decl[..colon]
            .split(|w| *w == ",")
            .filter_map(|part| part.last())
        {
            checked.inputs.insert(name);
            if tail.windows(2).any(|w| w == [":", "="]) {
                checked.input_defaults.insert(name);
            }
        }
    }
    Ok(checked)
}

// A dry run has no later harness validation. Inspect literal declarations
// offline and expand directives before choosing the active top.
pub(super) fn check_report(
    map: &Map,
    flags: &super::Flags,
    includes: &[PathBuf],
) -> Result<BTreeMap<String, (i128, i128)>> {
    let project = HdlProject::read(flags, includes)?;
    if project.has(Language::Vhdl) {
        project.validate(map.sv_backend(flags)?.id())?;
    }
    let inputs = read_sources(&project.paths(Language::Sv))?;
    if inputs.is_empty() {
        return Ok(BTreeMap::new());
    }
    let words: Vec<_> = inputs.iter().flat_map(|src| tokens(src)).collect();
    let expand = needs_preprocessing(&words);
    let check = |words: &[&str]| -> Result<_> {
        let top = match flags.get("--top") {
            Some(top) => top.as_str(),
            None => inventory::infer_single_top(words)?,
        };
        // Deck-only reports can name a hierarchical scope without a DUT.
        if !map.has_logic_bus() && !hierarchy::modules(words).contains_key(top) {
            return Ok(BTreeMap::new());
        }
        let mapped = mappings(map);
        let checked = check_ports(words, top, &mapped, &map.udn_shapes, false)?;
        map.input_policy.resolve(
            &TopRef {
                language: Language::Sv,
                name: top.into(),
            },
            &checked.inputs,
            &checked.input_defaults,
            &connected(&mapped, None)?,
            if checked.input_defaults.is_empty() {
                BackendId::Icarus
            } else {
                map.sv_backend(flags)?.id()
            },
        )?;
        Ok(checked.ranges)
    };
    if expand {
        inspect_project(flags, includes, map, check)
    } else {
        check(&words)
    }
}

fn validate_ports(
    inputs: &[String],
    words: &[&str],
    confirm_scales: bool,
    top: &str,
    map: &Map,
    backend: &Backend,
) -> Result<Validated> {
    let mut mapped = mappings(map);
    let udn = &map.udn_shapes;
    let checked = check_ports(words, top, &mapped, udn, map.portable_udn)?;
    let bindings = map.input_policy.resolve(
        &TopRef {
            language: Language::Sv,
            name: top.into(),
        },
        &checked.inputs,
        &checked.input_defaults,
        &connected(&mapped, None)?,
        backend.id(),
    )?;
    let Checked {
        lower,
        real,
        ranges,
        input_defaults,
        body_defaults,
        ..
    } = checked;
    // Verilator rejects input defaults and Icarus rejects them in non-ANSI
    // declarations. Remove only mapped initializers in the scratch copy.
    let strip_defaults = !input_defaults.is_empty()
        && match backend {
            Backend::Verilator(_) => true,
            Backend::Sv(DigitalBackend::Icarus(_)) => body_defaults,
            _ => false,
        };
    if strip_defaults
        && bindings
            .0
            .values()
            .any(|b| matches!(b, super::InputBinding::UseDefault))
    {
        return Err("COSIM-INPUT-DEFAULT: backend cannot preserve non-ANSI input defaults".into());
    }
    // Lower mapped drivers in a scratch copy of the selected top.
    // Keep original directives (preprocessing consumes timescales).
    let mut lowered = BTreeMap::new();
    if !lower.is_empty() || strip_defaults {
        // Only locate edits here. Directions were checked after preprocessing.
        mapped.retain(|_, entry| entry.0 == "inout");
        let (index, original) = inputs
            .iter()
            .enumerate()
            .find_map(|(index, src)| {
                let original = check_ports(&tokens(src), top, &mapped, udn, map.portable_udn).ok()?;
                if original.lower != lower {
                    return None;
                }
                let mut edits = original.lower;
                if strip_defaults {
                    if original.input_defaults != input_defaults {
                        return None;
                    }
                    lower::replace(&mut edits, &original.initializers, String::new());
                }
                Some((index, edits))
            })
            .ok_or_else(|| {
                if strip_defaults && lower.is_empty() {
                    return "input default lowering requires literal declarations in the top source".to_owned();
                }
                let code = if mapped.is_empty() { "COSIM-UDN-PORT" } else { "COSIM-INOUT" };
                format!("{code}: lowering requires literal pad declarations and drivers in the top source")
            })?;
        // Body edits and declarations may be interleaved across several pads.
        let text = apply_edits(&inputs[index], original)?;
        lowered.insert(index, text);
    }
    let tree = instance_tree(words, top);
    // Some Verilator versions accept the syntax without RISEFALLDLY
    // but fail to deliver the delayed transitions to the harness.
    if let (Backend::Verilator(_), Some(name)) = (backend, tree.rise_fall) {
        return Err(format!(
            "Verilator RISEFALLDLY: separate edge delays in module {name} require Icarus or Xezim"
        )
        .into());
    }
    if let (Backend::Verilator(_), Some(name)) = (backend, tree.specify_path) {
        return Err(format!(
            "Verilator ignores specify path delays in module {name}. Use Icarus or Xezim for this design"
        )
        .into());
    }
    if matches!(backend, Backend::Sv(DigitalBackend::Icarus(_))) && !udn.is_empty() {
        for (index, input) in inputs.iter().enumerate() {
            let src = lowered.get(&index).unwrap_or(input);
            if let Some(text) = lower::unused_norton_ports(src, &tree.reachable)? {
                lowered.insert(index, text);
            }
        }
    }
    if !confirm_scales {
        if let Some(name) = tree.delayed.first() {
            return Err(crate::digital::untimed_delay(name).into());
        }
    }
    Ok(Validated {
        bindings,
        vhdl: Vec::new(),
        sources: Vec::new(),
        headers: None,
        sky130: None,
        power: None,
        ranges,
        check_timescales: tree.delayed.into_iter().map(str::to_owned).collect(),
        lowered,
        dpi_timing: false,
        real,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn untimed_delays<'a>(words: &[&'a str], top: &'a str) -> BTreeSet<&'a str> {
        instance_tree(words, top).delayed
    }

    fn check<'a>(
        words: &[&'a str],
        top: &str,
        mapped: &BTreeMap<&str, (&str, &str, usize)>,
        udn: &BTreeMap<String, usize>,
    ) -> Result<Checked<'a>> {
        check_ports(words, top, mapped, udn, false)
    }

    #[test]
    fn packed_ranges_fold_only_known_integer_defaults() {
        let params = tokens("#(parameter int unsigned N=8, M=1, parameter P=other(2,3))");
        let ranges = Ranges::new(&[], "dut", &params, &[]);
        assert_eq!(
            packed_width(&tokens("word_t [1:0]"), &ranges, true),
            Some(2)
        );
        for (kind, expected) in [
            ("logic signed [N-1:0]", Some(8)),
            ("wire [0:N-1]", Some(8)),
            ("[N:1]", Some(8)),
            ("[M:N]", Some(8)),
            ("[M-1:0]", Some(1)),
            ("[64 - 1 : 0]", Some(64)),
            ("[7:4]", Some(4)),
            ("[-2:1]", Some(4)),
            ("[P-1:0]", None),
            ("[0-1:0]", None),
            ("[N-1:0][1:0]", None),
            ("[18446744073709551615:0]", None),
        ] {
            assert_eq!(
                packed_width(&tokens(kind), &ranges, false),
                expected,
                "{kind}"
            );
        }
    }

    #[test]
    fn packed_width_checks_the_span_of_large_indices() {
        let max = usize::MAX;
        let ranges = Ranges::new(&[], "dut", &[], &[]);
        let width = |range: &str| packed_width(&tokens(range), &ranges, false);
        assert_eq!(width(&format!("[{max}:{max}]")), Some(1));
        assert_eq!(width(&format!("[{max}:1]")), Some(max));
        assert_eq!(width(&format!("[{max}:0]")), None);
        assert_eq!(width(&format!("[-1:{max}]")), None);
    }

    #[test]
    fn controller_inspects_only_macros_that_can_change_the_port_list() {
        let needs = |src| controller_needs_interface(&tokens(src), "dut");
        assert!(!needs("module dut(output d); rom #(`CFG) u(d); endmodule"));
        assert!(needs("module dut(input a, `EXTRA output d); endmodule"));
        assert!(needs("module dut(a,d); `FORMALS endmodule"));
        assert!(needs("`include \"dut.svh\""));
    }

    #[test]
    fn controller_bus_ranges_ignore_unmapped_dimensions() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("design.sv");
        std::fs::write(
            &path,
            "module dut #(parameter W=4)(input [1:0][3:0] dbg,
             input [0:2] spare, a, output [4:2] b, output [2*W-1:0] trace);
             endmodule",
        )?;
        let flags = super::super::Flags::from([
            ("--sv".into(), path.display().to_string()),
            ("--top".into(), "dut".into()),
        ]);
        let mut map = Map::parse(
            r#"{"schema_version":3,"structure":{"bindings":{"open":["dbg","spare"]},"ports":{
            "a2d":[{"port":"a","nodes":["a0","a1","a2"]}],
            "d2a":[{"port":"b","nodes":["b0","b1","b2"]}]}}}"#,
        )?;
        assert_eq!(
            controller_ranges(&mut map, &flags, &[])?,
            BTreeMap::from([("a".into(), (0, 2)), ("b".into(), (4, 2))])
        );
        std::fs::write(
            &path,
            "`define RANGE [0:2]\nmodule dut(input `RANGE a, output [4:2] b); endmodule",
        )?;
        assert!(controller_ranges(&mut map, &flags, &[])
            .unwrap_err()
            .to_string()
            .contains("COSIM-WIDTH"));
        Ok(())
    }

    #[test]
    fn inherited_bus_width_is_checked_before_launch() {
        let mapped = BTreeMap::from([("b", ("d2a", "output", 3))]);
        for ports in [
            "(output logic [N-1:0] a, b);",
            "(a,b); output [N-1:0] a, b;",
            "(a,b); localparam W=N; output [W-1:0] a, b;",
        ] {
            let src = format!("module dut #(parameter N=4) {ports} endmodule");
            let err = check(&tokens(&src), "dut", &mapped, &BTreeMap::new()).unwrap_err();
            assert!(err.to_string().contains("dut.b is 4 bits, expected 3"));
        }
    }

    #[test]
    fn non_ansi_body_parameters_size_host_and_output_ports() -> Result<()> {
        let mapped = Mappings::from([("sel", ("host", "input", 4))]);
        for decl in [
            "#(parameter W=4) (input [1:W] sel, output [W-1:0] y);",
            "(sel, y); parameter W=4; input [1:W] sel; output [W-1:0] y;",
            "#(parameter N=2) (sel, y); localparam integer W=2*N;
             input [1:W] sel; output [W-1:0] y;",
        ] {
            let src = format!(
                "package p; parameter W=8; endpackage
                 module dut import p::*; {decl}
                    function integer f; localparam W=1; f=W; endfunction
                    if (1) begin : g localparam X=0; localparam W=1; end
                    assign y = sel;
                 endmodule
                 module other; parameter W=16; endmodule"
            );
            let words = tokens(&src);
            let checked = check(&words, "dut", &mapped, &BTreeMap::new())?;
            assert_eq!(checked.ranges["sel"], (1, 4), "{decl}");
            let ports = inventory::extract(&words, Some("dut"))?.ports;
            assert_eq!(ports["y"].bounds, Some((3, 0)), "{decl}");
        }
        Ok(())
    }

    #[test]
    fn non_ansi_body_imports_override_compilation_unit_imports() -> Result<()> {
        for (package, body, expected) in [
            ("", "import p::*;", (3, 0)),
            ("package r; import p::*; endpackage", "", (7, 0)),
        ] {
            let src = format!(
                "package p; parameter W=4; endpackage
                 package q; parameter W=8; endpackage
                 {package}
                 import q::*;
                 module dut(y); {body} output [W-1:0] y; endmodule"
            );
            let ports = inventory::extract(&tokens(&src), Some("dut"))?.ports;
            assert_eq!(ports["y"].bounds, Some(expected), "{src}");
        }
        Ok(())
    }

    #[test]
    fn non_ansi_select_checks_explicit_packed_bounds() -> Result<()> {
        let mapped = Mappings::from([("y", ("d2a", "output", 1))]);
        for src in [
            "module dut(.y(b[3])); output integer b; endmodule",
            "typedef logic [3:0] word_t; module dut(.y(b[3])); output word_t b; endmodule",
        ] {
            check(&tokens(src), "dut", &mapped, &BTreeMap::new())?;
        }

        // Match the select width so only the out-of-range index can fail.
        let mapped = Mappings::from([("y", ("d2a", "output", 5))]);
        let src = "module dut(.y(b[W:0])); parameter W=4; output [W-1:0] b; endmodule";
        let err = check(&tokens(src), "dut", &mapped, &BTreeMap::new()).unwrap_err();
        assert!(err
            .to_string()
            .contains("COSIM-WIDTH: invalid select [W:0]"));
        Ok(())
    }

    #[test]
    fn native_real_ports_are_selected_by_type_and_mapping() -> Result<()> {
        let mapped = BTreeMap::from([
            ("x", ("a2d_real", "input", 64)),
            ("y", ("d2a_real", "output", 64)),
            ("bits", ("d2a_real", "output", 64)),
        ]);
        for ports in [
            "(input real other, x, output wire real y, output [63:0] bits);",
            "(x,y,bits); input real x; output real y; output [63:0] bits;",
            "(.x(a),.y(b),.bits(c[63:0])); input real a; output real b; output [95:0] c;",
            "(.x(a),.y(b),bits); input real a; output b; real unused, b; output [63:0] bits; initial begin real bits; end",
        ] {
            let src = format!("module dut {ports} endmodule");
            let checked = check(&tokens(&src), "dut", &mapped, &BTreeMap::new())?;
            assert_eq!(checked.real, BTreeSet::from(["x".into(), "y".into()]));
        }
        let logic = BTreeMap::from([("x", ("a2d", "input", 1))]);
        let src = tokens("module dut(input real x); endmodule");
        assert!(check(&src, "dut", &logic, &BTreeMap::new()).is_err());
        Ok(())
    }

    #[test]
    fn real_wrapper_keeps_mixed_norton_words_in_map_order() -> Result<()> {
        use super::super::{harness, Mode, SvTick, Tick};

        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{
                "a2d_real":[{"port":"raw","node":"a"},{"port":"feedback","node":"b"}],
                "d2a_real":[{"g_port":"g","j_port":"j","node":"c"}]
            }}}"#,
        )?;
        let src = "module model(output real j, input real feedback,
                                output [63:0] g, input [63:0] raw); endmodule";
        let backend = Backend::Verilator("verilator".into());
        let ports = validate_ports(&[], &tokens(src), false, "model", &map, &backend)?;
        for mode in [Mode::Event, Mode::Sampled] {
            let sv = harness(
                &map,
                "model",
                &ports.real,
                SvTick(10),
                mode.template(),
                Tick::Ps,
                1,
            );
            assert!(sv.contains(".raw(real_sense_0), .feedback(native_sense_1)"));
            assert!(sv.contains(".g(real_drive_0), .j(native_drive_1)"));
            assert!(sv.contains("real native_sense_1;"));
            assert!(sv.contains("real native_drive_1;"));
            assert!(sv.contains("assign native_sense_1 = $bitstoreal(real_sense_1);"));
            assert!(sv.contains("assign real_drive_1 = $realtobits(native_drive_1);"));
            assert!(sv.contains("watched = {real_drive_0, real_drive_1, drives}"));
            assert!(sv.contains("reply, real_reply_0, real_reply_1"));
            assert!(sv.contains("1'b0, real_drive_0, real_drive_1"));
            assert!(sv.contains("$bits(dut.raw) != 64"));
            assert!(sv.contains("$bits(dut.g) != 64"));
            assert!(!sv.contains("$bits(dut.feedback)"));
            assert!(!sv.contains("$bits(dut.j)"));
        }
        Ok(())
    }

    #[test]
    fn packed_real_wrapper_needs_no_conversion() -> Result<()> {
        use super::super::{harness, Mode, SvTick, Tick};

        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{
                "a2d_real":[{"port":"x","node":"a"}],
                "d2a_real":[{"port":"y","r_ohm":10,"node":"b"}]
            }}}"#,
        )?;
        let defaulted =
            "module model(input [63:0] x = {32'd2,32'd3}, output [63:0] y = 0); endmodule";
        let backend = Backend::Verilator("verilator".into());
        let ports = validate_ports(
            &[defaulted.into()],
            &tokens(defaulted),
            false,
            "model",
            &map,
            &backend,
        )?;
        assert_eq!(
            tokens(&ports.lowered[&0]),
            tokens("module model(input [63:0] x, output [63:0] y = 0); endmodule")
        );
        let non_ansi = "module model(x,y); input [63:0] x=0; output [63:0] y; endmodule";
        let ports = validate_ports(
            &[non_ansi.into()],
            &tokens(non_ansi),
            false,
            "model",
            &map,
            &backend,
        )?;
        assert_eq!(
            tokens(&ports.lowered[&0]),
            tokens(&non_ansi.replace("x=0", "x"))
        );
        for extra in ["rst = 1", "input logic rst = 1'b0", "input real rst = 1.0"] {
            let src = format!("module model(input [63:0] x, {extra}, output [63:0] y); endmodule");
            let err = validate_ports(&[], &tokens(&src), false, "model", &map, &backend)
                .err()
                .unwrap();
            assert!(
                err.to_string()
                    .contains("COSIM-INPUT-UNBOUND: explicitly bind input model.rst"),
                "{err}"
            );
        }
        let src = "module model(input [63:0] x, output [63:0] y); endmodule";
        let backend = Backend::Verilator("verilator".into());
        let ports = validate_ports(&[], &tokens(src), false, "model", &map, &backend)?;
        let sv = harness(
            &map,
            "model",
            &ports.real,
            SvTick(10),
            Mode::Event.template(),
            Tick::Ps,
            1,
        );
        assert!(sv.contains(".y(real_drive_0), .x(real_sense_0)"));
        assert!(!sv.contains("$bitstoreal"));
        assert!(!sv.contains("$realtobits"));
        Ok(())
    }

    #[test]
    fn xezim_release_requires_a_complete_numeric_banner() {
        use crate::digital::parse_xezim_version;
        assert_eq!(
            parse_xezim_version("xezim version 0.12.0\ngit aeb82d3\ntag 0.12.0\n"),
            Some((0, 12, 0))
        );
        assert_eq!(
            parse_xezim_version("xezim version 0.12.10"),
            Some((0, 12, 10))
        );
        assert_eq!(
            parse_xezim_version("xezim version 0.11.7"),
            Some((0, 11, 7))
        );
        for banner in [
            "",
            "other version 1.0.0",
            "xezim version unknown\ntag 0.12.0",
            "xezim version 0.12",
            "xezim version 0.12.0-rc1",
            "xezim version 0.12.0.1",
        ] {
            assert_eq!(parse_xezim_version(banner), None, "{banner}");
        }
    }

    #[test]
    fn struct_conditionals_are_checked_in_each_expression() {
        for src in [
            "generate if (N == 1) assign p = (en ? norton_thv(1,v,r) : norton_isrc(0,i));",
            "norton_t a=norton_thv(1,v,r), b=norton_isrc(1,i); assign p = en ? a : b;",
            "let a = norton_thv(1,v,r); let b = norton_isrc(1,i); assign pad = en ? a : b;",
            "localparam a = norton_thv(1,v,r), b = norton_isrc(1,i); assign pad = en ? a : b;",
            "typedef zams_norton_pkg::norton_t driver; driver a, b; assign p = en ? (a) : b;",
            "function automatic norton_t f(); return en ? norton_isrc(1,i) : norton_host(v); endfunction",
            "assign x = a ? b : c, p = wrap((en ? zams_norton_pkg::norton_thv(1,v,r) : other));",
            "assign p = sel ? a ? b : c : zams_norton_pkg::norton_isrc(1, i);",
            "assign p = f(3, a ? b[7:0] : (en ? norton_host(v) : c), 4);",
        ] {
            let err = reject_struct_conditionals(&tokens(src)).unwrap_err();
            assert!(err.to_string().contains("COSIM-UDN-TERNARY"), "{src}");
        }
        for src in [
            "localparam a=1, b=0; assign p = norton_thv(en ? a : b, v, r);",
            "assign x = sel ? a : b, p = norton_isrc(1, a ? i : j);",
            "norton_net p[0:1]; assign p[0] = norton_host(sel ? p[1].V : f(a, b));",
            "assign p = f(a ? b : c, norton_thv(1,v,r));",
        ] {
            reject_struct_conditionals(&tokens(src)).unwrap();
        }
    }

    #[test]
    fn bare_interconnect_starts_a_new_inout_declaration() {
        let udn = BTreeMap::from([("p".to_owned(), 0), ("q".to_owned(), 0)]);
        for dir in ["input", "output"] {
            let src = format!("module dut({dir} x, interconnect p, q); endmodule");
            let edits = check(&tokens(&src), "dut", &BTreeMap::new(), &udn)
                .unwrap()
                .lower;
            assert_eq!(
                edits,
                [
                    ("interconnect", "inout zams_norton_pkg::norton_net".into()),
                    ("q", "inout zams_norton_pkg::norton_net q".into()),
                ]
            );
            let src = format!("module dut({dir} interconnect p, q); endmodule");
            assert!(check(&tokens(&src), "dut", &BTreeMap::new(), &udn).is_err());
        }
    }

    #[test]
    fn singleton_udn_keeps_subscript_and_floating_return() -> Result<()> {
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"p","nodes":["out"],"return":"ss","tr_ps":20}]}}}"#,
        )?;
        let pin = &map.udn_ports()[0];
        assert_eq!(pin.port, "p[0]");
        assert_eq!(pin.reference.as_deref(), Some("ss"));
        assert_eq!(map.d2a_real[0].transition, 20. * crate::PS);
        let mapped = BTreeMap::new();
        let scalar = tokens("module dut(inout norton_net p); endmodule");
        assert!(check(&scalar, "dut", &mapped, &map.udn_shapes).is_err());
        let array = tokens("module dut(inout norton_net p[0:0]); timeunit 1ps; endmodule");
        let edits = check(&array, "dut", &mapped, &map.udn_shapes)?.lower;
        let (semi, body) = edits.last().unwrap();
        assert!(std::ptr::eq(*semi, array[array.len() - 2]));
        assert!(body.contains("assign p[0] = zams_norton_pkg::norton_host"));
        Ok(())
    }

    #[test]
    fn unit_dependent_delays_after_labels_and_statement_boundaries() {
        for statement in [
            "initial begin : setup #(D) q=1; end",
            "initial begin begin : setup q=0; end : setup #(D) q=1; end",
            "initial begin fork q=0; join #(D) q=1; end",
            "initial begin fork q=0; join_any #(D) q=1; end",
            "initial begin fork q=0; join_none #(D) q=1; end",
            "initial begin case(q) 0: q=1; endcase #(D) q=1; end",
            "initial do #(D) q=1; while (!q);",
            "bufif1 #(D) b(out, q, en);",
        ] {
            let source = format!("module dut; parameter D=2; {statement} endmodule");
            assert_eq!(
                untimed_delays(&tokens(&source), "dut"),
                BTreeSet::from(["dut"]),
                "{statement}"
            );
            for fixed in ["0", "2ns"] {
                assert!(untimed_delays(
                    &tokens(&source.replace("#(D)", &format!("#({fixed})"))),
                    "dut"
                )
                .is_empty());
            }
        }
    }

    #[test]
    fn net_declaration_delays_require_effective_units() {
        for kind in [
            "wor",
            "wand [1:0]",
            "triand logic signed [3:0][1:0]",
            "wire (strong1, pull0) logic",
            "trireg (medium) logic",
            "wire bit_t",
            "wire pkg::bit_t [1:0]",
        ] {
            let source = format!("module dut(input clk); {kind} #(2) delayed = clk; endmodule");
            assert_eq!(
                untimed_delays(&tokens(&source), "dut"),
                BTreeSet::from(["dut"])
            );
            for timed in [
                format!("`timescale 1ns/1ps\n{source}"),
                source.replace("#(2)", "#(2ns)"),
                source.replace("#(2)", "#(0)"),
            ] {
                assert!(untimed_delays(&tokens(&timed), "dut").is_empty(), "{timed}");
            }
        }
    }

    #[test]
    fn udp_delays_require_units_but_module_overrides_do_not() {
        let src = "module dut; my_udp #1 u(y, x); endmodule
            primitive my_udp(y, x); output y; input x; table 0:0; 1:1; endtable endprimitive";
        for delay in ["#1", "#(1)", "#1.5"] {
            assert_eq!(
                untimed_delays(&tokens(&src.replace("#1", delay)), "dut"),
                BTreeSet::from(["dut"]),
                "{delay}"
            );
        }
        for timed in [
            format!("`timescale 1ns/1ps\n{src}"),
            src.replace("#1", "#1ns"),
            src.replace("#1", "#0"),
            "module dut; child #1 u(y, x); endmodule module child #(W = 1) (y, x); endmodule"
                .into(),
        ] {
            assert!(untimed_delays(&tokens(&timed), "dut").is_empty(), "{timed}");
        }
    }

    #[test]
    fn specify_paths_require_effective_units_except_for_literal_zero_2117() {
        for delay in ["0.9", "T", "(0, 900)", "(0:1:0, 0:0:0)"] {
            let src = format!(
                "module dut(input a, output q); specify specparam T=2;
                 (a => q) = 0; (a *> q) = {delay}; endspecify endmodule"
            );
            assert_eq!(
                untimed_delays(&tokens(&src), "dut"),
                BTreeSet::from(["dut"]),
                "{delay}"
            );
            let timed = format!("`timescale 1ns/1ps\n{src}");
            assert!(untimed_delays(&tokens(&timed), "dut").is_empty());
        }
        for delay in ["0", "0ps", "(0.0)", "(0:0:0, 0:0:0)"] {
            let src = format!(
                "module dut(input a, output q); specify (a => q) = {delay}; endspecify endmodule"
            );
            let tree = instance_tree(&tokens(&src), "dut");
            assert!(tree.delayed.is_empty(), "{delay}");
            assert_eq!(tree.specify_path, None, "{delay}");
        }
    }

    #[test]
    fn specify_paths_only_count_in_reachable_cells_2117() {
        let src = r#"module delay(input a, output q);
                specify (a *> q) = (100, 900); endspecify
            endmodule
            module dut(input a, output q);
                // specify (a => q) = 1; endspecify
                initial $display("specify (a *> q) = 2; endspecify");
                specify specparam t=1; endspecify
                if (0) delay u(a, q);
            endmodule"#;
        assert_eq!(instance_tree(&tokens(src), "dut").specify_path, None);
        assert!(untimed_delays(&tokens(src), "dut").is_empty());
        let active = src.replace("if (0)", "if (1)");
        assert_eq!(
            untimed_delays(&tokens(&active), "dut"),
            BTreeSet::from(["delay"])
        );
        assert_eq!(
            instance_tree(&tokens(&active), "dut").specify_path,
            Some("delay")
        );
    }

    #[test]
    fn only_reachable_top_level_delay_lists_count_as_edge_delays_2104() {
        let src = "module lib(input a, output q); buf #(100,900) (q, a); endmodule
                   module dut(input a, output q);
                       assign #(f(100, 900)) q = a;
                       if (0) lib u(a,q);
                   endmodule";
        assert_eq!(instance_tree(&tokens(src), "dut").rise_fall, None);
        let active = src.replace("if (0)", "if (1)");
        assert_eq!(
            instance_tree(&tokens(&active), "dut").rise_fall,
            Some("lib")
        );
    }

    #[test]
    fn header_imports_and_dead_generate_children_do_not_require_units() {
        let header = "package pkg; parameter N=2; endpackage
            module child #(parameter W=1); initial #(W) $finish; endmodule
            module dut import pkg::*; #(parameter W=8) (output logic q);";
        for item in [
            "child #(W) c();",
            "begin : unused begin : inner child c(); end end",
        ] {
            let source =
                format!("{header} generate if (0) {item} else assign q=0; endgenerate endmodule");
            assert!(
                untimed_delays(&tokens(&source), "dut").is_empty(),
                "{source}"
            );
            for active in [
                source.replace("if (0)", "if (1)"),
                source.replace("assign q=0;", "child used();"),
            ] {
                assert_eq!(
                    untimed_delays(&tokens(&active), "dut"),
                    BTreeSet::from(["child"])
                );
            }
        }
    }

    #[test]
    fn non_ansi_clocking_and_covergroup_declarations_are_local() {
        let mapped = BTreeMap::from([("data", ("d2a", "output", 1))]);
        let scope = "localparam T = 1;
                     clocking cb @(posedge clk); default input #0.5 output #T; inout data; endclocking
                     default clocking cb;
                     covergroup cg with function sample(bit data); endgroup";
        for direction in ["output", "inout"] {
            let src =
                format!("module dut(data,clk); input clk; {scope} {direction} data; endmodule");
            assert!(untimed_delays(&tokens(&src), "dut").is_empty());
            let result = check(&tokens(&src), "dut", &mapped, &BTreeMap::new());
            if direction == "output" {
                result.unwrap();
            } else {
                assert!(result.unwrap_err().to_string().contains("COSIM-INOUT"));
            }
        }
    }

    #[test]
    fn malformed_module_headers_and_unterminated_bodies_are_errors() {
        let mapped = Mappings::from([("q", ("d2a", "output", 1))]);
        for src in [
            "module dut(output q);",
            "module dut(output q); /* endmodule",
            "module dut(output q); initial $display(\"endmodule",
            "module dut(output q; endmodule",
            "module dut #(parameter N=2 (output q); endmodule",
            "module dut(output q, input); endmodule",
            "module dut(output q, input q); endmodule",
        ] {
            assert!(
                check(&tokens(src), "dut", &mapped, &BTreeMap::new()).is_err(),
                "{src}"
            );
        }
    }

    #[test]
    fn escaped_sv_names_preserve_case_and_literal_backslashes() -> Result<()> {
        let mapped = Mappings::from([("Pad", ("d2a", "output", 1))]);
        check(
            &tokens(r"module dut(output \Pad ); endmodule"),
            "dut",
            &mapped,
            &BTreeMap::new(),
        )?;
        let err = check(
            &tokens("module dut(output pad); endmodule"),
            "dut",
            &mapped,
            &BTreeMap::new(),
        )
        .unwrap_err();
        assert!(err.to_string().contains("case-sensitive, found pad"));
        assert!(check(
            &tokens(r"module dut(output \\Pad ); endmodule"),
            "dut",
            &mapped,
            &BTreeMap::new()
        )
        .is_err());
        Ok(())
    }

    #[test]
    fn type_and_port_may_share_a_name_in_separate_scopes() -> Result<()> {
        let mapped = Mappings::from([("p", ("d2a", "output", 2))]);
        check(
            &tokens("typedef logic [1:0] p; module dut(output p p); endmodule"),
            "dut",
            &mapped,
            &BTreeMap::new(),
        )?;
        Ok(())
    }
}
