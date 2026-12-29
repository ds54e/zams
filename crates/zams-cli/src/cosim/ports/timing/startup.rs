//! Apply the first OPEN as an edge only at receivers of the sense bus.
use super::super::{
    after_parameters, boundary, declared_index, declared_name,
    hierarchy::{definition, module_items, module_parts, modules, Words},
    literal_index,
    sky130::fields,
    sv_name, BTreeMap, BTreeSet, Result,
};
use std::fmt::Write;

// None denotes a whole signal. A mapped bus supplies every bit, but a
// continuous assignment to one bit says nothing about its neighbours.
type Signal<'a> = (&'a str, Option<i128>);
type Signals<'a> = BTreeSet<Signal<'a>>;

fn covers(signals: &Signals<'_>, signal: Signal<'_>) -> bool {
    signals.contains(&signal) || signal.1.is_some() && signals.contains(&(signal.0, None))
}

fn references(expr: Words<'_>) -> impl Iterator<Item = Signal<'_>> {
    expr.iter().enumerate().filter_map(move |(i, &word)| {
        // Skip numeric literals, including the base and digits in 1'b1.
        if !word.starts_with(|c: char| c.is_ascii_alphabetic() || matches!(c, '_' | '\\' | '$'))
            || expr[..i].ends_with(&["'"])
        {
            return None;
        }
        let bit = match &expr[i + 1..] {
            ["[", rest @ ..] => literal_index(&rest[..boundary(rest, &["]"])]),
            _ => None,
        };
        Some((sv_name(word), bit))
    })
}

// Require at least one sense and no other signal. In particular a clock
// gated by a register must wait for a real transition of the gate output.
fn driven(expr: Words<'_>, inputs: &Signals<'_>) -> bool {
    let mut refs = references(expr).peekable();
    refs.peek().is_some() && refs.all(|signal| covers(inputs, signal))
}

// A net declaration assignment is continuous. A variable initializer
// (including one on an output logic) or a procedural assignment is not.
fn derived_nets<'a>(body: Words<'a>, inputs: &mut Signals<'a>) {
    let mut users = BTreeMap::<_, Vec<_>>::new();
    let mut drivers = BTreeMap::<_, Vec<_>>::new();
    let mut delayed = Signals::new();
    for i in module_items(body) {
        let item = &body[i..];
        let tail = match item {
            ["wire" | "tri" | "wand" | "wor" | "uwire" | "assign", tail @ ..]
            | ["output", "wire", tail @ ..] => tail,
            _ => continue,
        };
        let tail = &tail[..boundary(tail, &[";"])];
        let delay = tail.contains(&"#");
        for field in fields(tail) {
            let eq = boundary(field, &["="]);
            let Some(i) = declared_index(&field[..eq]) else {
                continue;
            };
            // bus.clk does not drive the local clk. A decimal point in
            // an earlier delay (wire #1.5 clk) still describes a local net.
            if field[..i].ends_with(&["."]) {
                continue;
            }
            let bit = match &field[i + 1..eq] {
                [] => None,
                ["[", select @ .., "]"] if let Some(bit) = literal_index(select) => Some(bit),
                _ => continue,
            };
            let net = (sv_name(field[i]), bit);
            if delay {
                delayed.insert(net);
            } else if let Some(expr) = field.get(eq + 1..) {
                for source in references(expr) {
                    drivers.entry(net).or_default().push(source);
                    users.entry(source).or_default().push(net);
                    if source.1.is_some() {
                        users.entry((source.0, None)).or_default().push(net);
                    }
                }
            }
        }
    }
    let mut pending = inputs.iter().copied().collect::<Vec<_>>();
    // Revisit a net when any of its sources becomes known. All drivers,
    // even those in separate assignments, must be ready at OPEN.
    while let Some(source) = pending.pop() {
        for net in users.remove(&source).unwrap_or_default() {
            if !covers(&delayed, net)
                && drivers[&net].iter().all(|&d| covers(inputs, d))
                && inputs.insert(net)
            {
                pending.push(net);
            }
        }
    }
}

// Use the actual connections, never an "input" token in the body (which
// might be a function, task or clocking block). The header also gives the
// order of non-ANSI ports for positional instances.
fn connected<'a>(ports: Words<'a>, args: Words<'a>, inputs: &Signals<'_>) -> Signals<'a> {
    let mut names = Signals::new();
    let mut explicit = BTreeSet::new();
    let mut wildcard = false;
    let mut positional = fields(ports);
    for arg in fields(args) {
        let (pin, expr) = match arg {
            [".", "*"] => {
                wildcard = true;
                continue;
            }
            [".", pin, "(", expr @ .., ")"] => (sv_name(pin), expr),
            [".", pin] => (sv_name(pin), &arg[1..]),
            expr => {
                let Some(pin) = positional.next().and_then(declared_name) else {
                    continue;
                };
                (pin, expr)
            }
        };
        explicit.insert(pin);
        if driven(expr, inputs) {
            names.insert((pin, None));
        }
    }
    if wildcard {
        names.extend(
            fields(ports)
                .filter_map(declared_name)
                .filter(|pin| inputs.contains(&(pin, None)) && !explicit.contains(pin))
                .map(|pin| (pin, None)),
        );
    }
    names
}

fn falling_edges<'a>(body: Words<'a>, inputs: &Signals<'_>) -> Vec<Words<'a>> {
    let mut edges = Vec::new();
    for i in module_items(body) {
        let ["always" | "always_ff", "@", "(", events @ ..] = &body[i..] else {
            continue;
        };
        let mut events = events;
        while !events.is_empty() {
            let n = boundary(events, &["or", ",", ")"]);
            if let ["negedge", rest @ ..] = &events[..n] {
                let expr = &rest[..boundary(rest, &["iff"])];
                if driven(expr, inputs) {
                    edges.push(expr);
                }
            }
            if !matches!(events.get(n), Some(&"or" | &",")) {
                break;
            }
            events = &events[n + 1..];
        }
    }
    edges
}

// The idle eval sees zero on two-state inputs. Hold their falling-edge
// expressions high until OPEN supplies the first frame. A bit local to
// each instance defaults to zero. Only the paths fed by senses have that
// bit connected, even when two stages of a ripple divider share a module.
// Verilator's global --x-initial-edge also fires unrelated clocks and can
// resume pending delays early on 5.020.
pub(super) fn arm<'a>(
    src: &'a str,
    words: Words<'_>,
    harness: &str,
    edits: &mut Vec<(&'a str, String)>,
) -> Result<()> {
    let modules = modules(words);
    let mut pending = vec![(
        harness,
        String::new(),
        Signals::from([("senses", None)]),
        BTreeSet::new(),
    )];
    let mut marked = BTreeSet::new();
    let mut additions = BTreeMap::<_, String>::new();
    while let Some((owner, path, mut inputs, mut ancestors)) = pending.pop() {
        if !ancestors.insert(owner) {
            continue;
        }
        let (_, _, body) = module_parts(definition(&modules, owner)?)?;
        derived_nets(body, &mut inputs);
        for expr in falling_edges(body, &inputs) {
            let signal = super::span(src, expr);
            let offset = signal.as_ptr() as usize - src.as_ptr() as usize;
            let flag = format!("__zams_arm_{offset}");
            if marked.insert(offset) {
                write!(additions.entry(owner).or_default(), "bit {flag}; ").unwrap();
                edits.push((signal, format!("({flag} | ({signal} ))")));
            }
            write!(
                additions.entry(harness).or_default(),
                "assign {path}{flag} = zams_dpi::before_open; "
            )
            .unwrap();
        }
        // Only unconditional module items have a known path. Verilator
        // resolves generated scopes such as g[i].u during elaboration.
        for i in module_items(body) {
            let child = sv_name(body[i]);
            let Some(Some(decl)) = modules.get(child) else {
                continue;
            };
            let (_, ports, _) = module_parts(decl)?;
            let instances = after_parameters(&body[i + 1..]);
            for instance in fields(&instances[..boundary(instances, &[";"])]) {
                let [name, "(", args @ .., ")"] = instance else {
                    continue;
                };
                let pins = connected(ports, args, &inputs);
                if !pins.is_empty() {
                    let dot = if name.starts_with('\\') { " ." } else { "." };
                    pending.push((child, format!("{path}{name}{dot}"), pins, ancestors.clone()));
                }
            }
        }
    }
    for (owner, extra) in additions {
        let decl = definition(&modules, owner)?;
        let end = super::span(src, &decl[decl.len() - 1..]);
        edits.push((end, format!("{extra}endmodule")));
    }
    Ok(())
}
