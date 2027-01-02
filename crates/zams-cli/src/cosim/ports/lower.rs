//! Token edits for portable pads. Keep expressions in the DUT
//! so parameter values, delay controls and event scheduling stay in its scope.
use super::{boundary, sv_name, Result};
use std::fmt::Write;

type Edits<'a> = Vec<(&'a str, String)>;

pub(super) fn replace<'a>(edits: &mut Edits<'a>, tokens: &[&'a str], text: String) {
    edits.push((tokens[0], text));
    edits.extend(tokens[1..].iter().map(|&token| (token, String::new())));
}

// Icarus parses uninstantiated library modules too. Substitute a plain net
// only in unreachable modules. Active pads need real driver resolution.
pub(super) fn unused_norton_ports(
    src: &str,
    reachable: &super::BTreeSet<&str>,
) -> Result<Option<String>> {
    let tokens = super::tokens(src);
    let mut edits = Vec::new();
    for (name, module) in super::hierarchy::modules(&tokens) {
        if reachable.contains(name) {
            continue;
        }
        let Some(module) = module else { continue };
        for i in 0..module.len() {
            let width = match &module[i..] {
                ["inout", "norton_net" | "EEnet", ..] => 1,
                ["inout", "zams_norton_pkg", ":", ":", "norton_net" | "EEnet", ..] => 4,
                _ => continue,
            };
            replace(&mut edits, &module[i + 1..=i + width], "wire".into());
        }
    }
    (!edits.is_empty())
        .then(|| super::apply_edits(src, edits))
        .transpose()
}

// Only direct continuous assignments can be redirected to the drive net.
// The child's port direction may be in another source, and some simulators
// do not enforce the single-driver rule on the generated uwire.
fn connects_pad(item: &[&str], name: &str) -> bool {
    if !item.ends_with(&[")"]) {
        return false;
    }
    // Look past generate conditions and labels. A declaration can contain
    // several instances, including arrays and anonymous gate instances.
    for (i, &kind) in item.iter().enumerate() {
        // A block label or delay before a call is not a module type.
        if matches!(
            &item[..i],
            [.., "begin" | "end" | "join" | "join_any" | "join_none", ":"] | [.., "#"]
        ) {
            continue;
        }
        let tail = &item[i + 1..];
        match kind {
            // A semicolon inside a procedure leaves the next statement on
            // its own. "unique case (" and "return f (" both look like
            // "type instance (", and an event control can contain "or".
            "assign" | "initial" | "always" | "always_comb" | "always_ff" | "always_latch"
            | "final" | "function" | "task" | "assert" | "assume" | "cover" | "restrict"
            | "expect" | "unique" | "unique0" | "priority" | "return" | "casez" | "casex"
            | "do" | "forever" | "fork" | "disable" | "@" => return false,
            // A generate branch or the end of a block can precede a real instance.
            "begin" | "end" | "generate" | "endgenerate" | "if" | "else" | "for" | "case"
            | "default" | "endcase" | "endfunction" | "endtask" | "join" | "join_any"
            | "join_none" => continue,
            "and" | "nand" | "or" | "nor" | "xor" | "xnor" | "buf" | "not" | "bufif0"
            | "bufif1" | "notif0" | "notif1" | "nmos" | "pmos" | "cmos" | "rnmos" | "rpmos"
            | "rcmos" | "tran" | "rtran" | "tranif0" | "tranif1" | "rtranif0" | "rtranif1"
            | "pullup" | "pulldown" => {}
            _ if (kind.starts_with(super::ident) || kind.starts_with('\\'))
                && super::instance_follows(tail) => {}
            _ => continue,
        }
        let instances = super::after_parameters(tail);
        let args = &instances[boundary(instances, &["("])..];
        return args.iter().enumerate().any(|(j, &word)| {
            // Only a dot at the start of an argument can introduce .p
            // or .*. Ignore a formal in .p(other) and a member in cfg.p.
            match &args[..j] {
                [.., "(" | ",", "."] => {
                    word == "*" || (sv_name(word) == name && args.get(j + 1) != Some(&"("))
                }
                [.., "."] => false,
                _ => sv_name(word) == name,
            }
        });
    }
    false
}

// Separate the drive net from the receiver. In particular the analog reply
// must never participate in resolution of the DUT's drive or enable.
pub(super) fn wire<'a>(
    name: &str,
    body: &[&'a str],
    words: &[&str],
    edits: &mut Edits<'a>,
    locals: &mut String,
) -> Result<String> {
    let out = format!("{name}__out");
    let oe = format!("{name}__oe");
    for pin in [&out, &oe] {
        if words.iter().any(|w| sv_name(w) == pin) {
            return Err(format!("COSIM-INOUT: generated port {pin} already exists").into());
        }
    }
    let body = super::hierarchy::visible_to_port(body, name);
    if body
        .split(|w| *w == ";")
        .any(|item| connects_pad(item, name))
    {
        return Err(format!(
            "COSIM-INOUT: child or gate connection to {name}. Use assign {name} = ... for wire drivers \
             and pass a local wire (wire sense = {name}) for read-only connections"
        ).into());
    }
    for (i, &word) in body.iter().enumerate() {
        if sv_name(word) != name || body[..i].ends_with(&["."]) {
            continue;
        }
        let tail = &body[i + 1..];
        if body[..i].ends_with(&["assign"]) && tail.starts_with(&["="]) {
            edits.push((word, out.clone()));
        } else if matches!(tail, ["=", next, ..] if !matches!(*next, "=" | "?"))
            || matches!(&body[..i], [.., "force" | "release" | "deassign"])
        {
            return Err(format!("COSIM-INOUT: use assign {name} = ... for wire drivers").into());
        }
    }
    writeln!(locals, "assign {oe} = ({out} !== 1'bz);").unwrap();
    // Keep the harness as the only driver on backends that enforce uwire.
    Ok(format!("input uwire {name}, output wire {out}, {oe}"))
}

// A loop body is a single generate item. Unbraced conditionals can
// include an else, and semicolons in nested for headers are not item ends.
fn inside_generate_item(mut prefix: &[&str]) -> bool {
    let mut pending_else = 0;
    loop {
        while let [keyword @ ("if" | "for"), "(", rest @ ..] = prefix {
            pending_else += usize::from(*keyword == "if");
            let Some(tail) = rest.get(boundary(rest, &[")"]) + 1..) else {
                return false;
            };
            prefix = tail;
        }
        let end = match prefix.first() {
            Some(&open @ ("begin" | "case")) => {
                let close = if open == "begin" { "end" } else { "endcase" };
                let mut depth = 0;
                prefix
                    .iter()
                    .position(|&word| {
                        if word == open || (open == "case" && matches!(word, "casex" | "casez")) {
                            depth += 1;
                        } else if word == close {
                            depth -= 1;
                        }
                        depth == 0
                    })
                    .unwrap_or(prefix.len())
            }
            _ => boundary(prefix, &[";"]),
        };
        let Some(tail) = prefix.get(end + 1..) else {
            return true;
        };
        let tail = match tail {
            [":", _, rest @ ..] => rest,
            _ => tail,
        };
        let ["else", rest @ ..] = tail else {
            return false;
        };
        if pending_else == 0 {
            return false;
        }
        pending_else -= 1;
        prefix = rest;
    }
}

#[derive(Default)]
struct LoopScope {
    capture: bool,
    keep_slot: bool,
}

// Only unqualified identifiers can bind to a genvar or a scoped import.
// The lexer splits 8'shFF into 8, ', shFF. The digits can also follow
// the base as a separate token, as in 8'sh FF.
fn loop_identifier<'a>(header: &[&'a str], i: usize) -> Option<&'a str> {
    let token = header[i];
    let before = &header[..i];
    if !token.starts_with(|c: char| c.is_ascii_alphabetic() || matches!(c, '_' | '\\'))
        || matches!(before, [.., "'" | "."] | [.., ":", ":"])
        || header[i + 1..].starts_with(&[":", ":"])
        || matches!(before, [.., "'", base] if matches!(
            base.strip_prefix(['s', 'S']).unwrap_or(base),
            "d" | "D" | "h" | "H" | "o" | "O" | "b" | "B"
        ))
    {
        return None;
    }
    Some(sv_name(token))
}

fn check_loop_scope(
    body: &[&str],
    loop_body: usize,
    assignment: usize,
    header: &[&str],
) -> Result<LoopScope> {
    // A block can shadow a name even with a declaration after the loop.
    use super::hierarchy::{block_ends, scope_tokens, Scope};
    let mut scope = LoopScope::default();
    for (start, end) in block_ends(body) {
        if !(start < assignment && assignment < end) {
            continue;
        }
        // The slot function replays the header at module scope. Inside
        // the loop only the genvar needs to reach the slot call unchanged.
        let names = if start < loop_body {
            header
        } else {
            &header[..1]
        };
        let block = &body[start + 1..end];
        for i in scope_tokens(block, Scope::Observe) {
            let rest = &block[i + 1..];
            let (kind, decl) = match block[i] {
                "parameter" | "localparam" => ("parameter", &rest[..boundary(rest, &[";"])]),
                "const" | "typedef" | "wire" | "logic" | "reg" | "bit" | "int" | "integer"
                | "real" | "byte" | "shortint" | "longint" | "tri" | "uwire" => {
                    ("declaration", &rest[..boundary(rest, &[";"])])
                }
                "import" => ("import", &rest[..boundary(rest, &[";"])]),
                // The enum members enter this scope alongside the type name.
                "enum" => {
                    let ["{", members @ ..] = &rest[boundary(rest, &["{", ";"])..] else {
                        continue;
                    };
                    ("enum member", &members[..boundary(members, &["}"])])
                }
                _ => continue,
            };
            scope.keep_slot |= start >= loop_body
                && matches!(
                    block[i],
                    "parameter" | "localparam" | "const" | "typedef" | "import" | "enum"
                );
            for field in super::sky130::fields(decl) {
                let wildcard = block[i] == "import" && field.ends_with(&["*"]);
                let Some(name) = super::declared_name(field) else {
                    continue;
                };
                // N[2] declares N0 and N1. Match any decimal suffix so the
                // compiler remains responsible for evaluating the range.
                let ranged = block[i] == "enum" && matches!(field, [_, "[", ..]);
                if let Some(name) = (0..names.len())
                    .filter_map(|j| loop_identifier(names, j))
                    .find(|&word| {
                        if wildcard {
                            // Only a nested scope can hide the loop's own genvar.
                            return start > loop_body || word != sv_name(header[0]);
                        }
                        word == name
                            || (ranged
                                && word.strip_prefix(name).is_some_and(|suffix| {
                                    suffix.bytes().all(|b| b.is_ascii_digit())
                                }))
                    })
                {
                    if start > loop_body {
                        scope.keep_slot = true;
                        scope.capture = true;
                        continue;
                    }
                    return Err(
                        format!("COSIM-UDN-DRIVER: scoped {kind} {name} in generate loop").into(),
                    );
                }
            }
        }
    }
    Ok(scope)
}

pub(super) struct GenerateLoop<'a, 's> {
    header: &'a [&'s str],
    capture: Option<&'s str>,
    keep_slot: bool,
    guarded: bool,
}

// A generate loop elaborates one driver per iteration, even if the pad
// itself is scalar. Keep the loop in SV so the compiler evaluates bounds,
// steps and constructor arguments using the same parameters as the DUT.
pub(super) fn slot_loops<'a, 's>(
    body: &'a [&'s str],
    assignment: usize,
    index: &str,
) -> Result<Vec<GenerateLoop<'a, 's>>> {
    use super::hierarchy::{scope_tokens, Scope};
    let mut loops = Vec::new();
    let mut guards = Vec::new();
    for i in scope_tokens(body, Scope::Elaboration).take_while(|&i| i < assignment) {
        // A literal if (1) is also used to introduce a declaration scope.
        // Check the else arm independently, even for that condition.
        match body[i] {
            "if" if !body[i..].starts_with(&["if", "(", "1", ")"]) => guards.push(i),
            "else" => guards.push(i + 1),
            "case" => guards.push(i),
            _ => (),
        }
        let ["for", "(", rest @ ..] = &body[i..] else {
            continue;
        };
        let end = boundary(rest, &[")"]);
        let Some(item) = rest.get(end + 1..) else {
            continue;
        };
        let start = body.len() - item.len();
        if start > assignment {
            continue;
        }
        if inside_generate_item(&body[start..assignment]) {
            let header = &rest[..end];
            let header = header.strip_prefix(&["genvar"]).unwrap_or(header);
            let [var, "=", ..] = header else {
                return Err("COSIM-UDN-DRIVER: expected genvar initialization".into());
            };
            // Capture the iteration before a nested declaration hides it.
            // The pad select itself must still use the inner binding.
            let scope = check_loop_scope(body, start, assignment, header)?;
            let capture = if scope.capture {
                let anchor = match item {
                    ["begin", ":", label, ..] => label,
                    ["begin", ..] => &item[0],
                    _ => {
                        return Err(format!(
                            "COSIM-UDN-DRIVER: shadowed genvar {var} needs a loop block"
                        )
                        .into());
                    }
                };
                Some(&anchor[anchor.len()..])
            } else {
                None
            };
            loops.push(GenerateLoop {
                header,
                capture,
                keep_slot: scope.keep_slot,
                guarded: guards.iter().any(|&g| inside_generate_item(&body[g..i])),
            });
        }
    }
    // A single visible genvar already separates drivers by pad index.
    // In a nest even an independent inner step may rely on an outer guard.
    if matches!(loops.as_slice(), [g] if !g.keep_slot && g.header[0] == index) {
        loops.clear();
    }
    Ok(loops)
}

// Return the lvalue and the number of packed contributions. A constant
// function enumerates the genvar tuples in elaboration order, so sparse,
// descending and nested loops need no assumptions about their indices.
fn driver_slots<'s>(
    locals: &mut String,
    edits: &mut Edits<'s>,
    driver: &str,
    bits: usize,
    loops: &[GenerateLoop<'_, 's>],
    array: Option<(&str, usize)>,
) -> Result<(String, Option<String>)> {
    // Keep the assign target unresolved. Only a completely undriven
    // slot (an inactive branch or empty loop) contributes zero.
    let raw = format!("{driver}_raw");
    if loops.is_empty() {
        writeln!(locals, "uwire [{}:0] {raw};", bits - 1)?;
        writeln!(
            locals,
            "wire [{}:0] {driver} = {raw} === 'z ? {bits}'b0 : {raw};",
            bits - 1
        )?;
        return Ok((raw, None));
    }
    let slot = format!("{driver}_slot");
    let count = format!("{driver}_count");
    let mut variables = Vec::new();
    let mut args = Vec::new();
    let mut tests = Vec::new();
    write!(
        locals,
        "function automatic integer {slot}(input bit {driver}_all"
    )?;
    for (i, generate) in loops.iter().enumerate() {
        // Replaying an inactive loop can turn a legal step into zero.
        if generate.guarded {
            return Err(
                "COSIM-UDN-DRIVER: conditional generate loop cannot be replayed for driver slots"
                    .into(),
            );
        }
        let var = format!("{driver}_gv{i}");
        write!(locals, ", input integer {driver}_idx{i}")?;
        let name = generate.header[0];
        args.push(if let Some(anchor) = generate.capture {
            let alias = format!("{driver}_gen{i}");
            edits.push((anchor, format!(" localparam integer {alias} = {name} ;")));
            alias
        } else if name.starts_with('\\') {
            format!("{name} ")
        } else {
            name.to_owned()
        });
        tests.push(format!("{var} == {driver}_idx{i}"));
        variables.push(var);
    }
    writeln!(locals, ");\ninteger {};\n{slot} = 0;", variables.join(","))?;
    // Introduce each binding only at its own header. A later genvar may
    // have the same spelling as a parameter used by an earlier loop.
    let mut bindings = super::BTreeMap::new();
    for (generate, var) in loops.iter().zip(&variables) {
        let header = generate.header;
        bindings.insert(sv_name(header[0]), var.as_str());
        locals.push_str("for (");
        for (i, &token) in header.iter().enumerate() {
            if token.starts_with('$') {
                return Err(
                    format!("COSIM-UDN-DRIVER: system function {token} in generate loop").into(),
                );
            }
            let word = loop_identifier(header, i)
                .and_then(|name| bindings.get(name).copied())
                .unwrap_or(token);
            locals.push_str(word);
            // Tokens borrow the source. Preserve gaps (including skipped
            // comments) so - - stays distinct while -- and :: stay intact.
            if word.starts_with('\\')
                || header
                    .get(i + 1)
                    .is_some_and(|next| token.as_bytes().as_ptr_range().end != next.as_ptr())
            {
                locals.push(' ');
            }
        }
        locals.push_str(")\n");
    }
    writeln!(
        locals,
        "begin\nif (!{driver}_all && {}) return {slot};\n{slot} = {slot}+1;\nend\nendfunction",
        tests.join(" && ")
    )?;
    writeln!(
        locals,
        "localparam integer {driver}_n = {slot}(1{});",
        ",0".repeat(loops.len())
    )?;
    writeln!(
        locals,
        "localparam integer {count} = {driver}_n > 0 ? {driver}_n : 1;"
    )?;
    // Separate words let both simulators enforce one driver per slot.
    // Xezim cannot prove disjoint packed selects through a function call.
    let select = format!("{slot}(0,{})", args.join(","));
    let (total, select) = if let Some((index, size)) = array {
        // Each element owns a contiguous range of slots in the flat vector.
        (
            format!("{size}*{count}"),
            format!("{index} *{count}+{select}"),
        )
    } else {
        (count.clone(), select)
    };
    writeln!(locals, "uwire [{}:0] {raw}[0:{total}-1];", bits - 1)?;
    writeln!(locals, "wire [{bits}*{total}-1:0] {driver};")?;
    let k = format!("{driver}_k");
    writeln!(locals, "for (genvar {k}=0; {k}<{total}; {k}={k}+1) assign {driver}[{bits}*{k} +: {bits}] = {raw}[{k}] === 'z ? {bits}'b0 : {raw}[{k}];")?;
    Ok((format!("{raw}[{select}]"), Some(count)))
}

pub(super) fn norton_net<'a>(
    name: &str,
    size: usize,
    ee: bool,
    body: &[&'a str],
    words: &[&str],
    edits: &mut Edits<'a>,
    locals: &mut String,
) -> Result<String> {
    let prefix = format!("__zams_norton_{name}_");
    if words.iter().any(|w| sv_name(w).starts_with(&prefix)) {
        return Err(format!("COSIM-UDN-PORT: generated prefix {prefix} already in use").into());
    }
    let msb = if ee { 319 } else { 127 };
    let mut next_driver = 0;
    let mut drivers = vec![Vec::new(); size.max(1)];
    let mut counts = vec![Vec::new(); size.max(1)];
    let dim = if size == 0 {
        String::new()
    } else {
        format!("[0:{}]", size - 1)
    };
    for field in ["V", "G", "J"] {
        writeln!(locals, "real {prefix}{field}{dim};").unwrap();
    }
    for (i, &word) in body.iter().enumerate() {
        if sv_name(word) != name || body[..i].ends_with(&["."]) {
            continue;
        }
        let tail = &body[i + 1..];
        let (index, rest) = if size == 0 {
            (None, tail)
        } else {
            let ["[", expr @ ..] = tail else {
                return Err(format!("COSIM-UDN-PORT: expected index on {name}").into());
            };
            let end = boundary(expr, &["]"]);
            let rest = expr
                .get(end + 1..)
                .ok_or("COSIM-UDN-PORT: unterminated index")?;
            (Some(&expr[..end]), rest)
        };
        if let [dot @ ".", field @ ("V" | "G" | "J"), ..] = rest {
            // Leave an array select intact, including dynamic read indices.
            edits.push((word, format!("{prefix}{field}")));
            edits.push((dot, String::new()));
            edits.push((field, String::new()));
            continue;
        }
        let unsupported = || {
            format!("COSIM-UDN-DRIVER: {name}: portable lowering requires direct assign to norton_thv or norton_isrc and .V, .G or .J reads")
        };
        if !body[..i].ends_with(&["assign"]) {
            return Err(unsupported().into());
        }
        let rhs = rest.strip_prefix(&["="]).ok_or_else(unsupported)?;
        let call = rhs
            .strip_prefix(&["zams_norton_pkg", ":", ":"])
            .unwrap_or(rhs);
        let [ctor @ ("norton_thv" | "norton_isrc" | "norton_pair" | "ee_abs" | "ee_supply"), "(", args @ ..] =
            call
        else {
            return Err(unsupported().into());
        };
        if !args[boundary(args, &[")"])..].starts_with(&[")", ";"]) {
            return Err(unsupported().into());
        }
        // Icarus does not import compilation-unit functions into this scope.
        let function = match (*ctor, ee) {
            ("norton_isrc", true) => "electrical_isrc",
            ("norton_thv", true) => "electrical_thv",
            _ => ctor,
        };
        edits.push((
            ctor,
            if rhs == call {
                format!("zams_norton_pkg::{function}")
            } else {
                function.into()
            },
        ));
        // Number only contributions. Preprocessing can change token offsets.
        let driver = format!("{prefix}d{next_driver}");
        next_driver += 1;
        let target = &body[i..i + 1 + tail.len() - rest.len()];
        let index = match index {
            None => "0",
            Some([k]) => *k,
            _ => return Err(unsupported().into()),
        };
        let loops = slot_loops(body, i - 1, index)?;
        if let Ok(k) = index.parse::<usize>() {
            let (lhs, count) = driver_slots(locals, edits, &driver, msb + 1, &loops, None)?;
            drivers.get_mut(k).ok_or_else(unsupported)?.push(driver);
            counts[k].extend(count);
            replace(edits, target, lhs);
        } else {
            if !loops.is_empty() {
                let bits = msb + 1;
                let (lhs, count) =
                    driver_slots(locals, edits, &driver, bits, &loops, Some((index, size)))?;
                let count = count.expect("nonempty loops have a slot count");
                replace(edits, target, lhs);
                for (k, terms) in drivers.iter_mut().enumerate() {
                    terms.push(format!("{driver}[{k}*{bits}*{count} +: {bits}*{count}]"));
                    counts[k].push(count.clone());
                }
                continue;
            }
            // Preserve the single-driver check on each element. Only an
            // entirely undriven contribution gets the additive identity.
            writeln!(locals, "uwire [{msb}:0] {driver}{dim};")?;
            edits.push((word, driver.clone()));
            for (k, terms) in drivers.iter_mut().enumerate() {
                terms.push(format!(
                    "({driver}[{k}] === 'z ? {}'b0 : {driver}[{k}])",
                    msb + 1
                ));
            }
        }
    }
    let mut ports = Vec::new();
    for (k, terms) in drivers.iter().enumerate() {
        let pin = format!("{prefix}{k}");
        let sub = if size == 0 {
            String::new()
        } else {
            format!("[{k}]")
        };
        ports.push(format!(
            "input wire [63:0] {pin}_v, output wire [63:0] {pin}_g, {pin}_j"
        ));
        for field in ["V", "G", "J"] {
            writeln!(
                locals,
                "assign {prefix}{field}{sub} = $bitstoreal({pin}_{});",
                field.to_ascii_lowercase()
            )
            .unwrap();
        }
        let mut count = (terms.len().max(1) - counts[k].len()).to_string();
        for slots in &counts[k] {
            write!(count, "+{slots}")?;
        }
        if ee {
            ports.push(format!("output wire [63:0] {pin}_up, {pin}_down, {pin}_c"));
            let inputs = if terms.is_empty() {
                "320'b0".into()
            } else {
                terms.join(",")
            };
            writeln!(locals,"__zams_ee_resolve #({}) {pin}_sum({{{inputs}}}, {pin}_up,{pin}_down,{pin}_g,{pin}_j,{pin}_c);",count).unwrap();
        } else if terms.is_empty() {
            writeln!(locals, "assign {pin}_g = 0; assign {pin}_j = 0;").unwrap();
        } else {
            writeln!(
                locals,
                "__zams_norton_resolve #({}) {pin}_sum({{{}}}, {pin}_g, {pin}_j);",
                count,
                terms.join(",")
            )
            .unwrap();
        }
    }
    Ok(ports.join(", "))
}

#[cfg(test)]
mod tests {
    use super::super::{tokens, validate_ports, DigitalBackend, Map, Result};

    fn lower(src: &str, map: &str) -> Result<String> {
        let mut map = Map::parse(map)?;
        map.portable_udn = Some(true);
        let backend = DigitalBackend::Icarus("iverilog".into());
        let mut validated =
            validate_ports(&[src.into()], &tokens(src), false, "dut", &map, &backend)?;
        Ok(validated.lowered.remove(&0).unwrap())
    }

    #[test]
    fn inout_wire_only_redirects_dut_drivers() -> Result<()> {
        let src = r#"module other(inout wire p); assign p = 0; endmodule
module dut(inout wire p, spare, output wire seen);
    timeunit 1ps;
    // assign p = 1;
    initial $display("assign p = 0;");
    assign p = spare ? 1'b0 : 1'bz;
    assign p = 1'bz;
    assign seen = p;
endmodule"#;
        let text = lower(
            src,
            r#"{"schema_version":3,"structure":{"ports":{"io":[{"port":"p","node":"pad"}]}}}"#,
        )?;
        assert!(text.starts_with("module other(inout wire p); assign p = 0; endmodule"));
        assert!(text.contains("inout wire spare, output wire seen"));
        assert!(text.contains("timeunit 1ps;\nassign p__oe = (p__out !== 1'bz);"));
        assert_eq!(text.matches("assign p__out =").count(), 2);
        assert!(text.contains("assign seen = p;"));
        assert!(text.contains(r#"$display("assign p = 0;")"#));
        Ok(())
    }

    #[test]
    fn generate_pad_declarations_inherit_enclosing_typedefs() -> Result<()> {
        let map =
            r#"{"schema_version":3,"structure":{"ports":{"io":[{"port":"pad","node":"p"}]}}}"#;
        let src = "module dut(inout wire pad);
            typedef logic pad_t;
            if (1) begin : outer
                typedef pad_t nested_t;
                if (1) begin : inner
                    nested_t pad;
                    assign pad = a;
                end
            end
            if (1) begin : sibling
                pad_t pad;
                assign pad = b;
            end
            assign pad = c;
            endmodule";
        let text = lower(src, map)?;
        for expected in ["assign pad = a;", "assign pad = b;", "assign pad__out = c;"] {
            assert!(text.contains(expected), "{text}");
        }
        Ok(())
    }

    #[test]
    fn inout_shadowing_is_lexical_and_specific_to_each_pad() -> Result<()> {
        let map = r#"{"schema_version":3,"structure":{"ports":{"io":[
            {"port":"pad","node":"p"},{"port":"q","node":"q"}]}}}"#;
        for decl in [r"wire sense = f(q, pad), \pad ;", "tri pad;", "logic pad;"] {
            let src = format!(
                "module dut(inout wire pad, q);
                generate for (genvar i=0; i<1; i++) begin : outer
                    {decl}
                    if (1) begin
                        assign pad = a;
                        assign q = pad;
                        child u(.p(pad));
                    end
                end : outer
                if (1) begin : sibling
                    wire sense = pad;
                    assign pad = b;
                end endgenerate
                assign pad = c;
                endmodule"
            );
            let text = lower(&src, map)?;
            for expected in [
                "assign pad = a;",
                "assign q__out = pad;",
                "assign pad__out = b;",
                "assign pad__out = c;",
            ] {
                assert!(text.contains(expected), "{text}");
            }
        }
        Ok(())
    }

    #[test]
    fn raw_pad_reads_in_procedural_statements_are_not_instances() {
        // These are the fragments left after a preceding statement's semicolon.
        for qualifier in ["unique", "unique0", "priority"] {
            for branch in [
                "case (pad) 1: q=f(1)",
                "casez (pad) 1: q=f(1)",
                "casex (pad) 1: q=f(1)",
                "if (pad) q=f(1)",
            ] {
                let item = format!("{qualifier} {branch}");
                assert!(!super::connects_pad(&tokens(&item), "pad"), "{item}");
            }
        }
        for item in [
            "return f(pad)",
            "assert (f(pad)) else report(pad)",
            "else if (pad) q=f(1)",
            "endcase if (pad) q=f(1)",
            "forever sample(pad)",
            "#1 sample(pad)",
            "join : lbl sample(pad)",
            "join_any : lbl sample(pad)",
            "join_none : lbl sample(pad)",
            "default disable iff (pad)",
            "@(posedge clk or negedge rst) sample(pad)",
        ] {
            assert!(!super::connects_pad(&tokens(item), "pad"), "{item}");
        }
    }

    #[test]
    fn inout_wire_rejects_structural_drivers_before_simulator_launch() -> Result<()> {
        let map =
            r#"{"schema_version":3,"structure":{"ports":{"io":[{"port":"p","node":"pad"}]}}}"#;
        for driver in [
            "child u(p);",
            "child #5 u(p);",
            "child #W u(p);",
            "myudp #5 g(p, a, b);",
            "child u(.pad(p));",
            "child #(.W(1)) u[0:0](.p);",
            "child u(.d(other), .p);",
            "child x(other), y(.*);",
            r"child u(.pad(\p ));",
            "generate if (EN) begin: io child u({p}); end endgenerate",
            "generate begin : g if (EN) child u(.p); end endgenerate",
            "if (EN) child x(other); else if (ALT) child y(p);",
            r"\return u(p);",
            "or (q, p, other);",
            "bufif1 (p, data, en);",
            "bufif1 #(1) b(p, data, en);",
            "tranif0 t(other, p, en);",
            "pullup (p);",
        ] {
            let src = format!("module dut(inout wire p); {driver} endmodule");
            let err = lower(&src, map).unwrap_err();
            assert!(
                err.to_string()
                    .contains("COSIM-INOUT: child or gate connection to p"),
                "{driver}: {err}"
            );
        }
        let src = r#"module dut(inout wire p);
            child u(.p(other));
            bufif1 b(other, data, en);
            assign p = en ? data : 1'bz;
            assign seen = read_value(p);
            always @(p) $display("%b", p);
        endmodule"#;
        assert!(lower(src, map)?.contains("assign p__out = en"));
        Ok(())
    }

    #[test]
    fn inout_wire_accepts_member_reads_labeled_assignments_and_properties() -> Result<()> {
        let map =
            r#"{"schema_version":3,"structure":{"ports":{"io":[{"port":"pad","node":"pad"}]}}}"#;
        for item in [
            "child u(.d(cfg.pad));",
            "generate begin : g if (X) assign pad = (en ? d : 1'bz); end endgenerate",
            "assert property (@(posedge clk) pad);",
        ] {
            let src = format!("module dut(inout wire pad); {item} endmodule");
            let text = lower(&src, map)?;
            assert!(
                text.contains(&item.replace("assign pad =", "assign pad__out =")),
                "{text}"
            );
        }
        let src = "module dut(inout wire pad); assign pad = d; child u(.d(pad)); endmodule";
        let err = lower(src, map).unwrap_err().to_string();
        assert!(
            err.contains("local wire") && err.contains("read-only"),
            "{err}"
        );
        let via_wire = src.replace("child u(.d(pad))", "wire sense = pad; child u(.d(sense))");
        assert!(lower(&via_wire, map)?.contains("wire sense = pad;"));
        Ok(())
    }

    #[test]
    fn equivalent_inout_nets_preserve_inherited_ports() -> Result<()> {
        for kind in ["", "wire", "logic", "wire logic", "tri", "tri logic"] {
            let src = format!("module dut(inout {kind} p, spare); assign p = spare; endmodule");
            let text = lower(
                &src,
                r#"{"schema_version":3,"structure":{"ports":{"io":[{"port":"p","node":"pad"}]}}}"#,
            )?;
            assert!(text.contains("inout wire spare"), "{text}");
            assert!(text.contains("assign p__out = spare;"), "{text}");
        }
        Ok(())
    }

    #[test]
    fn inout_wire_rejects_shape_direction_and_generated_port_conflicts() {
        for decl in [
            "input wire p",
            "inout var logic p",
            "inout tri0 p",
            "inout wand p",
            "inout logic [1:0] p",
            "inout wire [1:0] p",
            "inout wire p[0:1]",
            "inout wire p, output p__oe",
        ] {
            let src = format!("module dut({decl}); endmodule");
            let err = lower(&src, r#"{"schema_version":3,"structure":{"ports":{"inout":[{"port":"p","node":"pad"}]}}}"#).unwrap_err();
            assert!(err.to_string().contains("COSIM-INOUT"), "{err}");
        }
    }

    #[test]
    fn raw_inout_initializers_are_rejected_before_lowering() {
        let map =
            r#"{"schema_version":3,"structure":{"ports":{"io":[{"port":"pad","node":"pad"}]}}}"#;
        for decl in [
            "inout logic pad = ",
            "inout wire pad = 1'b0",
            "inout tri p, pad = 1",
        ] {
            let src = format!("module dut({decl}); endmodule");
            let err = lower(&src, map).unwrap_err();
            assert!(err.to_string().contains("COSIM-INOUT"), "{err}");
        }
    }

    #[test]
    fn portable_array_keeps_the_empty_outer_loop_around_a_zero_step() -> Result<()> {
        let map = r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","nodes":["p","q"]}]}}}"#;
        let src = "module dut #(parameter N=0)(inout norton_net pad[0:1]);
            for (genvar i=0; i<N; i++)
                for (genvar j=0; j<2; j=j+N)
                    assign pad[i] = norton_thv(1, 1.2, 600.0);
            endmodule";
        // Inspect the replay without asking a simulator to run an unguarded loop.
        let text = lower(src, map)?;
        let replay = text.split_once("endfunction").unwrap().0;
        assert_eq!(replay.matches("for (").count(), 2, "{text}");
        assert!(text.contains("_slot(0,i,j)"), "{text}");
        Ok(())
    }

    #[test]
    fn portable_slot_terminates_escaped_arguments_before_punctuation() -> Result<()> {
        let map =
            r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"p"}]}}}"#;
        let src = r"module dut(inout norton_net pad);
            for (genvar \idx.x =0; \idx.x <2; \idx.x ++)
                for (genvar \idx.y =0; \idx.y <2; \idx.y ++)
                    assign pad = norton_thv(1, 1.2, 600.0);
            endmodule";
        let text = lower(src, map)?;
        assert!(text.contains(r"_slot(0,\idx.x ,\idx.y )"), "{text}");
        Ok(())
    }

    #[test]
    fn portable_slot_preserves_operator_boundaries_in_loop_headers() -> Result<()> {
        let map =
            r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"p"}]}}}"#;
        let src = "module dut(inout norton_net pad);
            for (genvar i = 0; i <= (cfg::N << 1); i = i - -1)
                for (genvar j=2; j>=0; j--)
                    assign pad = norton_thv(1, 1.2, 600.0);
            endmodule";
        let text = lower(src, map)?;
        let replay = text.split_once("endfunction").unwrap().0;
        for fragment in ["_gv0 <= (cfg::N << 1)", "_gv0 - -1", "_gv1>=0", "_gv1--"] {
            assert!(replay.contains(fragment), "{text}");
        }
        Ok(())
    }

    #[test]
    fn portable_norton_rejects_conditional_slot_loops_before_elaboration() {
        let map = r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#;
        for (guard, end) in [
            ("if (i>0)", ""),
            ("if (i==0) begin end else begin : active", "end"),
            ("case (i) 1:", "endcase"),
        ] {
            let src = format!(
                "module dut(inout norton_net pad);
                    for (genvar i=0; i<2; i++)
                        {guard} for (genvar j=0; j<2; j=j+i)
                            assign pad = norton_thv(1, 1.2, 600.0);
                        {end}
                endmodule"
            );
            let err = lower(&src, map).unwrap_err().to_string();
            assert!(
                err.contains("COSIM-UDN-DRIVER: conditional generate loop"),
                "{guard}: {err}"
            );
        }
    }

    #[test]
    fn portable_norton_rejects_shadowed_generate_bounds() {
        let map = r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#;
        let src = "module dut #(parameter N=0)(inout norton_net pad);
            if (1) begin : bank
                localparam integer N=2;
                for (genvar i=0; i<N; i=i+1)
                    assign pad = norton_thv(1, 1.2, 600.0);
            end
            endmodule";
        let late = src
            .replace("localparam integer N=2;", "")
            .replace("end\n", "localparam integer M=1, N=2; end\n");
        for source in [src, &late] {
            let err = lower(source, map).unwrap_err();
            assert!(err.to_string().contains("scoped parameter N"), "{err}");
        }
        let sibling = src.replace("N=2;", "N=2; end if (1) begin : other");
        let text = lower(&sibling, map).unwrap();
        assert!(
            text.contains("uwire [127:0] __zams_norton_pad_d0_raw["),
            "{text}"
        );
    }

    #[test]
    fn portable_norton_rejects_enum_shadowed_generate_bound() {
        let map = r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#;
        let src = "module dut #(parameter N=1)(inout norton_net pad);
            if (1) begin : bank
                typedef enum int { N=2 } lanes_t;
                for (genvar i=0; i<N; i++)
                    assign pad = norton_thv(1, 1.2, 600.0);
            end
            endmodule";
        let err = lower(src, map).unwrap_err().to_string();
        assert!(
            err.contains("COSIM-UDN-DRIVER: scoped enum member N "),
            "{err}"
        );
        lower(&src.replace("N=2", "M=2"), map).unwrap();
    }

    #[test]
    fn portable_norton_rejects_ranged_enum_shadowed_generate_bounds() {
        let map = r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#;
        let src = "module dut #(parameter N0=1, N1=1)(inout norton_net pad);
            if (1) begin : bank
                typedef enum int { N[2]=2 } lanes_t;
                for (genvar i=0; i<N0; i++)
                    assign pad = norton_thv(1, 1.2, 600.0);
            end
            endmodule";
        for bound in ["N0", "N1"] {
            let err = lower(&src.replace("<N0", &format!("<{bound}")), map).unwrap_err();
            assert!(
                err.to_string()
                    .contains(&format!("scoped enum member {bound} ")),
                "{err}"
            );
        }
        lower(&src.replace("N[2]", "M[2]"), map).unwrap();
    }

    #[test]
    fn portable_scalar_keeps_nested_arguments_and_excludes_the_host() -> Result<()> {
        let src = "module dut(inout zams_norton_pkg::norton_net p, q);
            assign p = norton_thv(en, f(a,b), en ? r : 0.0);
            assign p = norton_isrc(1, q.V);
            endmodule";
        let map = r#"{"schema_version":3,"structure":{"ports":{"io_udn":[{"port":"q","node":"n"},{"port":"p","node":"m"}]}}}"#;
        let text = lower(src, map)?;
        assert!(!text.contains("norton_net"));
        assert!(text.contains("zams_norton_pkg::norton_thv(en, f(a,b), en ? r : 0.0)"));
        assert!(text.contains("zams_norton_pkg::norton_isrc(1, __zams_norton_q_V)"));
        assert!(text.contains("__zams_norton_resolve #(2)"));
        assert!(text.contains("assign __zams_norton_q_0_g = 0; assign __zams_norton_q_0_j = 0;"));
        Ok(())
    }

    #[test]
    fn raw_pad_redirects_escaped_drivers_and_checks_local_conflicts() -> Result<()> {
        let map =
            r#"{"schema_version":3,"structure":{"ports":{"inout":[{"port":"pad","node":"p"}]}}}"#;
        let text = lower(
            r"module other(output pad__oe); endmodule
            module dut(inout wire \pad ); assign \pad = 1'bz; endmodule",
            map,
        )?;
        assert!(text.contains("assign pad__out = 1'bz"));
        assert!(text.contains("assign pad__oe = (pad__out !== 1'bz)"));
        let collision = r"module dut(inout wire pad, output \pad__oe ); endmodule";
        assert!(lower(collision, map)
            .unwrap_err()
            .to_string()
            .contains("pad__oe already exists"));
        Ok(())
    }
}
