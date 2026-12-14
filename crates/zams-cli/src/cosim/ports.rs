//! Inspect the external port declarations of the selected DUT before connecting it.
use super::{DigitalBackend, Map, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
    process::Command,
};

fn ident(c: char) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, '_' | '$')
}

// Keep punctuation and identifiers, skipping trivia and attribute instances.
// Escaped identifiers terminate at whitespace, including inside declarations.
fn tokens(mut src: &str) -> Vec<&str> {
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
            src = chars.as_str();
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
fn boundary(words: &[&str], stops: &[&str]) -> usize {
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

fn declared_name<'a>(mut words: &[&'a str]) -> Option<&'a str> {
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
            w if w.starts_with(ident) || w.starts_with('\\') => {
                name = Some(w.trim_start_matches('\\'))
            }
            _ => (),
        }
    }
    name
}

fn after_parameters<'a, 's>(words: &'a [&'s str]) -> &'a [&'s str] {
    match words.strip_prefix(&["#", "("]) {
        Some(params) => params
            .get(boundary(params, &[")"]) + 1..)
            .unwrap_or_default(),
        None => words,
    }
}

fn after_header_imports_and_parameters<'a, 's>(mut words: &'a [&'s str]) -> &'a [&'s str] {
    while words.starts_with(&["import"]) {
        words = words.get(boundary(words, &[";"]) + 1..).unwrap_or_default();
    }
    after_parameters(words)
}

fn instance_follows(words: &[&str]) -> bool {
    matches!(after_parameters(words), [instance, "(" | "[", ..] if instance.starts_with(ident) || instance.starts_with('\\'))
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

// Recognize timing controls in the preprocessed design. A hash on a type,
// module declaration or parameterized instance is not a parenthesized delay.
fn timing_delay(words: &[&str], i: usize) -> bool {
    let prev = i.checked_sub(1).and_then(|n| words.get(n)).copied();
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
    let value = match tail {
        ["(", rest @ ..]
            if after_label
                || prev.is_some_and(|w| DELAY_PREFIX.contains(&w))
                || net_delay_prefix(&words[..i]) =>
        {
            &rest[..boundary(rest, &[")"])]
        }
        ["(", ..] | ["#", ..] | [] => return false,
        [_, ".", _, ..] => &tail[..3],
        _ => &tail[..1],
    };
    if prev == Some("#") {
        return false; // cycle delay (##)
    }
    let literal = value.concat().replace('_', "");
    if literal.starts_with(|c: char| c.is_ascii_digit())
        && ["fs", "ps", "ns", "us", "ms", "s", "step"].iter().any(|u| {
            literal
                .strip_suffix(u)
                .is_some_and(|n| n.parse::<f64>().is_ok())
        })
    {
        return false;
    }
    literal.parse::<f64>() != Ok(0.)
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
    } else if is_module(first.trim_start_matches('\\')) && instance_follows(rest) {
        let end = boundary(rest, &[";"]);
        return (end < rest.len()).then_some(prefix + end + 1);
    }
    None
}

fn untimed_delays<'a>(mut words: &[&'a str], top: &'a str) -> BTreeSet<&'a str> {
    let mut delayed = BTreeSet::new();
    let mut modules = BTreeMap::new();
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
                let mut body = &rest[..n];
                words = rest.get(n + 1..).unwrap_or_default();
                if matches!(body.first(), Some(&"static" | &"automatic")) {
                    body = &body[1..];
                }
                if let Some((&name, body)) = body.split_first() {
                    modules.insert(
                        name.trim_start_matches('\\'),
                        (
                            directive || unit || body.contains(&"timeunit"),
                            after_header_imports_and_parameters(body),
                        ),
                    );
                }
            }
            _ => (),
        }
    }
    let mut todo = vec![top];
    let mut checked = BTreeSet::new();
    while let Some(name) = todo.pop() {
        let Some(&(timed, body)) = modules.get(name) else {
            continue;
        };
        if !checked.insert(name) {
            continue;
        }
        let mut i = 0;
        while i < body.len() {
            let w = body[i];
            if w == "if" {
                if let Some(n) = inactive_branch_len(&body[i..], |name| modules.contains_key(name))
                {
                    i += n;
                    continue;
                }
            }
            if !timed && w == "#" && timing_delay(body, i) {
                delayed.insert(name);
            }
            let child = w.trim_start_matches('\\');
            if modules.contains_key(child) && instance_follows(&body[i + 1..]) {
                todo.push(child);
            }
            i += 1;
        }
    }
    delayed
}

// Only accept statically verifiable dimensions. The harness instantiates
// the top without parameter overrides, so a literal N default is fixed.
fn matches_shape(dim: &[&str], size: usize, header: &[&str]) -> bool {
    match dim {
        [] => size == 0,
        ["[", "0", ":", last, "]"] => size > 0 && last.parse::<usize>() == Ok(size - 1),
        ["[", "0", ":", n, "-", "1", "]"] if size > 0 => {
            let matches = |s: &str| s.parse::<usize>() == Ok(size);
            matches(n)
                || header
                    .split(|w| matches!(*w, "(" | "," | ")"))
                    .any(|param| {
                        let decl = param.strip_prefix(&["parameter"]).unwrap_or(param);
                        match decl {
                            [name, "=", value]
                            | ["int" | "integer", name, "=", value]
                            | ["int" | "integer", "unsigned", name, "=", value] => {
                                name == n && matches(value)
                            }
                            _ => false,
                        }
                    })
        }
        _ => false,
    }
}

// Xezim 0.11.7 resolves unpacked inouts in the parent
// but returns NaNs on child reads. Resolve locally,
// passing just the host voltage bits through inputs.
fn array_inputs(name: &str, size: usize, words: &[&str], locals: &mut String) -> Result<String> {
    use std::fmt::Write;
    writeln!(locals, "zams_ee_pkg::EEnet {name}[0:{}];", size - 1).unwrap();
    let mut inputs = String::from("input wire [63:0] ");
    for k in 0..size {
        let pin = format!("__zams_{name}_{k}");
        if words.contains(&pin.as_str()) {
            return Err(format!("COSIM-UDN-PORT: generated input {pin} already exists").into());
        }
        if k != 0 {
            inputs.push(',');
        }
        inputs.push_str(&pin);
        writeln!(
            locals,
            "assign {name}[{k}] = zams_ee_pkg::ee_host($bitstoreal({pin}));"
        )
        .unwrap();
    }
    Ok(inputs)
}

// A non-ANSI .external({a[bit], b}) refers to a and b. Identifiers
// inside selects are not port references. Several aliases may share a net.
fn record_port_refs<'a>(
    internal: &mut BTreeMap<&'a str, Vec<&'a str>>,
    name: &'a str,
    port: &[&'a str],
) -> bool {
    let [".", _, "(", expression @ .., ")"] = port else {
        internal.entry(name).or_default().push(name);
        return true;
    };
    let mut found = false;
    let mut expr = expression;
    while let Some((&token, rest)) = expr.split_first() {
        expr = rest;
        if token == "[" {
            expr = rest.get(boundary(rest, &["]"]) + 1..).unwrap_or_default();
        } else if token.starts_with(ident) || token.starts_with('\\') {
            found = true;
            internal
                .entry(token.trim_start_matches('\\'))
                .or_default()
                .push(name);
        }
    }
    found
}

// Catch explicit vector-to-scalar connections even when a command peer
// skips elaboration. Leave parameter expressions to the harness's $bits.
fn has_vector_range(kind: &[&str]) -> bool {
    let [.., "[", left, ":", right, "]"] = kind else {
        return false;
    };
    matches!((left.parse::<u64>(), right.parse::<u64>()), (Ok(a), Ok(b)) if a != b)
}

fn check<'a>(
    words: &[&'a str],
    top: &str,
    mapped: &BTreeMap<&str, (&str, &str, usize)>,
    udn: &BTreeMap<String, usize>,
) -> Result<Vec<(&'a str, String)>> {
    let mut lower = Vec::new();
    let mut found = BTreeSet::new();
    let mut rest = words;
    let validate_direction = |name: &str, actual: &str, vector: bool| -> Result<()> {
        let Some(&(mapping, expected, width)) = mapped.get(name) else {
            return Ok(());
        };
        if matches!(actual, "inout" | "interconnect") {
            return Err(format!("{}: {top}.{name}", super::map::INOUT).into());
        }
        if actual != expected {
            return Err(format!(
                "COSIM-DIRECTION: {top}.{name} is {actual}, expected {expected} for {mapping}"
            )
            .into());
        }
        if vector && width == 1 {
            return Err(format!("COSIM-WIDTH: {top}.{name} must be scalar for {mapping}").into());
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
        if rest.first().map(|s| s.trim_start_matches('\\')) != Some(top) {
            continue;
        }
        let header = &rest[1..];
        rest = after_header_imports_and_parameters(header);
        let parameters = &header[..header.len() - rest.len()];

        let mut internal = BTreeMap::new();
        let mut declared = BTreeSet::new();
        let mut direct = BTreeSet::new();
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
                        && declared_name(first).is_some_and(|name| {
                            first
                                .first()
                                .is_some_and(|w| w.trim_start_matches('\\') != name)
                        })
                };
            let mut direction = "inout"; // Default direction of the first ANSI port.
            let mut kind = &[][..];
            let mut lowered = false;
            let mut locals = String::new();
            while !ports.is_empty() {
                let comma = boundary(ports, &[","]);
                let port = &ports[..comma];
                ports = ports.get(comma + 1..).unwrap_or_default();
                if let Some(name) = declared_name(port) {
                    if mapped.contains_key(name) && !declared.insert(name) {
                        return Err(format!("COSIM-DIRECTION: duplicate port {top}.{name}").into());
                    }
                    if !ansi {
                        if port.len() == 1 {
                            direct.insert(name);
                        }
                        if mapped.contains_key(name) && !record_port_refs(&mut internal, name, port)
                        {
                            return Err(format!("COSIM-DIRECTION: empty alias {top}.{name}").into());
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
                    let pos = tail
                        .iter()
                        .position(|w| w.trim_start_matches('\\') == name)
                        .unwrap_or(tail.len());
                    let inherited = pos == 0 && port == tail;
                    if !inherited {
                        kind = &tail[..pos];
                        lowered = false;
                    }
                    let ic = kind.first() == Some(&"interconnect");
                    if let Some(&size) = udn.get(name) {
                        let dimension = tail.get(pos + 1..).unwrap_or_default();
                        if direction != "inout"
                            || !matches_shape(dimension, size, parameters)
                            || tail.get(pos) != Some(&name)
                            || !matches!(
                                kind,
                                ["EEnet"] | ["zams_ee_pkg", ":", ":", "EEnet"] | ["interconnect"]
                            )
                            || !found.insert(name)
                        {
                            return Err(format!("COSIM-UDN-PORT: {top}.{name} requires matching inout EEnet or interconnect (scalar or [0:N-1])").into());
                        }
                        if size > 0 {
                            let inputs = array_inputs(name, size, words, &mut locals)?;
                            lower.push((port[0], inputs));
                            lower.extend(port[1..].iter().map(|&token| (token, String::new())));
                            lowered = true;
                        } else if inherited && (ic || lowered) {
                            lower.push((port[0], format!("inout zams_ee_pkg::EEnet {name}")));
                            lowered = true;
                        } else if ic {
                            let direction = if port == tail { "inout " } else { "" };
                            lower.push((kind[0], format!("{direction}zams_ee_pkg::EEnet")));
                            lowered = true;
                        }
                    } else {
                        validate_direction(
                            name,
                            if ic { "interconnect" } else { direction },
                            has_vector_range(kind),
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
        if let Some(name) = udn.keys().find(|name| !found.contains(name.as_str())) {
            return Err(format!("COSIM-UDN-PORT: missing ANSI port {top}.{name}").into());
        }
        if let Some(name) = mapped.keys().find(|name| !declared.contains(**name)) {
            return Err(format!("COSIM-DIRECTION: missing mapped port {top}.{name}").into());
        }
        if internal.is_empty() {
            return Ok(lower);
        }
        // Only module-scope port declarations count. Task/function formals
        // may reuse a DUT port's name with a different direction.
        let mut directions = BTreeSet::new();
        while let Some((&word, tail)) = rest.split_first() {
            rest = tail;
            match word {
                "endmodule" => break,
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
                "input" | "output" | "inout" | "interconnect" | "ref" => {
                    let mut vector = false;
                    loop {
                        let i = boundary(rest, &[",", ";"]);
                        if let Some((_, kind)) = rest[..i].split_last() {
                            vector |= has_vector_range(kind);
                        }
                        if let Some(name) = declared_name(&rest[..i]) {
                            if let Some(externals) = internal.get(name) {
                                for &external in externals {
                                    // An alias may be a bit select from a wider net.
                                    validate_direction(
                                        external,
                                        word,
                                        vector && direct.contains(external),
                                    )?;
                                }
                                if !directions.insert(name) {
                                    return Err(format!(
                                        "COSIM-DIRECTION: duplicate direction for {top}.{name}"
                                    )
                                    .into());
                                }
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
        for (name, external) in internal {
            if let Some(port) = external.first().filter(|_| !directions.contains(name)) {
                return Err(format!(
                    "COSIM-DIRECTION: missing direction for {top}.{port} ({name})"
                )
                .into());
            }
        }
        return Ok(lower);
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
    let mut types = BTreeSet::from(["EEstruct", "EEnet", "interconnect"]);
    let mut names = BTreeSet::from(["ee_thv", "ee_isrc", "ee_host", "EEresolv"]);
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
            names.insert(name.trim_start_matches('\\'));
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
        if !names.contains(word.trim_start_matches('\\')) {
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

// Xezim 0.11.7 can collapse a conditional between struct drivers to
// all-zero (a legal HIZ). Allow conditionals inside scalar arguments.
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
            return Err("COSIM-UDN-TERNARY: pass enable to ee_thv or ee_isrc instead of selecting struct drivers with ?:".into());
        }
    }
    Ok(())
}

pub(super) fn validate(
    source: &Path,
    top: &str,
    map: &Map,
    backend: &DigitalBackend,
    include_args: &[std::ffi::OsString],
) -> Result<(Vec<String>, Option<String>)> {
    let src = fs::read_to_string(source)?;
    let mut words = tokens(&src);
    let expanded;
    let mut confirm_scales = false;
    // Includes and macros can supply the module itself or change port directions.
    // Use preprocessing only (no elaboration, DUT execution or harness launch).
    if words.windows(2).any(|w| {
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
    }) {
        let mut cpp = match backend {
            DigitalBackend::Icarus(bin) => {
                let mut cmd = Command::new(bin);
                cmd.args(["-g2012", "-E", "-o", "-"]);
                cmd
            }
            DigitalBackend::Xezim(bin) => {
                // --preprocess consumes active timescale directives, including
                // those from includes. Confirm ambiguous cases with this backend.
                if words
                    .windows(2)
                    .any(|w| w[0] == "`" && matches!(w[1], "include" | "timescale"))
                {
                    confirm_scales = true;
                }
                let mut cmd = Command::new(bin);
                cmd.arg("--preprocess")
                    .args(crate::digital::XEZIM_HARNESS_DEFINES);
                cmd
            }
            DigitalBackend::Cmd(_) => {
                return Err("SV port validation under --sv-backend cmd requires preprocessed --sv input for sources with macros, includes or conditional directives".into());
            }
        };
        let output = cpp
            .args(include_args)
            .arg(source)
            .output()
            .map_err(|e| format!("preprocessing SV port declarations: {e}"))?;
        if !output.status.success() {
            return Err(format!(
                "preprocessing SV port declarations: {}",
                String::from_utf8_lossy(&output.stderr)
            )
            .into());
        }
        expanded = String::from_utf8(output.stdout)?;
        words = tokens(&expanded);
    }
    // Split io ports have already been expanded into the digital lists.
    let mut mapped = BTreeMap::new();
    for pin in &map.d2a {
        mapped.insert(pin.name.as_str(), ("d2a", "output", pin.nodes.len()));
    }
    for pin in &map.a2d {
        mapped.insert(pin.name.as_str(), ("a2d", "input", pin.nodes.len()));
    }
    for name in map.packed_drives() {
        mapped.insert(name.as_str(), ("d2a_real", "output", 64));
    }
    for pin in map.packed_senses() {
        mapped.insert(pin.port.as_str(), ("a2d_real", "input", 64));
    }
    let udn = &map.udn_shapes;
    let lower = check(&words, top, &mapped, udn)?;
    if !udn.is_empty() {
        reject_struct_conditionals(&words)?;
    }
    // Xezim 0.11.7 loses struct drivers through an untyped interconnect.
    // Rewrite only the selected top's mapped declarations in a scratch copy.
    // Keep original directives (preprocessing consumes timescales).
    let lowered = if lower.is_empty() {
        None
    } else {
        // Only locate edits here. Directions were checked after preprocessing.
        let original = check(&tokens(&src), top, &BTreeMap::new(), udn)?;
        if original != lower {
            return Err("io_udn requires literal array and interconnect declarations".into());
        }
        let mut text = src.clone();
        for (token, replacement) in original.into_iter().rev() {
            let offset = token.as_ptr() as usize - src.as_ptr() as usize;
            text.replace_range(offset..offset + token.len(), &replacement);
        }
        Some(text)
    };
    let delayed = untimed_delays(&words, top);
    if !confirm_scales {
        if let Some(name) = delayed.first() {
            return Err(crate::digital::untimed_delay(name).into());
        }
    }
    Ok((delayed.into_iter().map(str::to_owned).collect(), lowered))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn struct_conditionals_are_checked_in_each_expression() {
        for src in [
            "generate if (N == 1) assign p = (en ? ee_thv(1,v,r) : ee_isrc(0,i));",
            "EEstruct a=ee_thv(1,v,r), b=ee_isrc(1,i); assign p = en ? a : b;",
            "let a = ee_thv(1,v,r); let b = ee_isrc(1,i); assign pad = en ? a : b;",
            "localparam a = ee_thv(1,v,r), b = ee_isrc(1,i); assign pad = en ? a : b;",
            "typedef zams_ee_pkg::EEstruct driver; driver a, b; assign p = en ? (a) : b;",
            "function automatic EEstruct f(); return en ? ee_isrc(1,i) : ee_host(v); endfunction",
            "assign x = a ? b : c, p = wrap((en ? zams_ee_pkg::ee_thv(1,v,r) : other));",
            "assign p = sel ? a ? b : c : zams_ee_pkg::ee_isrc(1, i);",
            "assign p = f(3, a ? b[7:0] : (en ? ee_host(v) : c), 4);",
        ] {
            let err = reject_struct_conditionals(&tokens(src)).unwrap_err();
            assert!(err.to_string().contains("COSIM-UDN-TERNARY"), "{src}");
        }
        for src in [
            "localparam a=1, b=0; assign p = ee_thv(en ? a : b, v, r);",
            "assign x = sel ? a : b, p = ee_isrc(1, a ? i : j);",
            "EEnet p[0:1]; assign p[0] = ee_host(sel ? p[1].V : f(a, b));",
            "assign p = f(a ? b : c, ee_thv(1,v,r));",
        ] {
            reject_struct_conditionals(&tokens(src)).unwrap();
        }
    }

    #[test]
    fn bare_interconnect_starts_a_new_inout_declaration() {
        let udn = BTreeMap::from([("p".to_owned(), 0), ("q".to_owned(), 0)]);
        for dir in ["input", "output"] {
            let src = format!("module dut({dir} x, interconnect p, q); endmodule");
            let edits = check(&tokens(&src), "dut", &BTreeMap::new(), &udn).unwrap();
            assert_eq!(
                edits,
                [
                    ("interconnect", "inout zams_ee_pkg::EEnet".into()),
                    ("q", "inout zams_ee_pkg::EEnet q".into()),
                ]
            );
            let src = format!("module dut({dir} interconnect p, q); endmodule");
            assert!(check(&tokens(&src), "dut", &BTreeMap::new(), &udn).is_err());
        }
    }

    #[test]
    fn singleton_udn_keeps_subscript_and_floating_return() -> Result<()> {
        let map =
            Map::parse(r#"{"io_udn":[{"port":"p","nodes":["out"],"return":"ss","tr_ps":20}]}"#)?;
        let pin = &map.udn_ports()[0];
        assert_eq!(pin.port, "p[0]");
        assert_eq!(pin.reference.as_deref(), Some("ss"));
        assert_eq!(map.d2a_real[0].transition, 20. * crate::PS);
        let mapped = BTreeMap::new();
        let scalar = tokens("module dut(inout EEnet p); endmodule");
        assert!(check(&scalar, "dut", &mapped, &map.udn_shapes).is_err());
        let array = tokens("module dut(inout EEnet p[0:0]); timeunit 1ps; endmodule");
        let edits = check(&array, "dut", &mapped, &map.udn_shapes)?;
        let (semi, body) = edits.last().unwrap();
        assert!(std::ptr::eq(*semi, array[array.len() - 2]));
        assert!(body.contains("assign p[0] = zams_ee_pkg::ee_host"));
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
        let scope = "clocking cb @(posedge clk); inout data; endclocking
                     default clocking cb;
                     covergroup cg with function sample(bit data); endgroup";
        for direction in ["output", "inout"] {
            let src =
                format!("module dut(data,clk); input clk; {scope} {direction} data; endmodule");
            let result = check(&tokens(&src), "dut", &mapped, &BTreeMap::new());
            if direction == "output" {
                result.unwrap();
            } else {
                assert!(result.unwrap_err().to_string().contains("COSIM-INOUT"));
            }
        }
    }
}
