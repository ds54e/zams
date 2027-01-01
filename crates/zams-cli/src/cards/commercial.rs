//! Normalize commercial cards while the physical source site is available.
use super::{split, take_scalar_option, Cards};
use crate::{
    devices::poly,
    front::{self, located},
    Result,
};

// Read only after conditional includes and alter overlays have been selected.
pub(crate) fn hierarchy_option(cmd: &str, args: &str) -> bool {
    (cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options"))
        && args
            .split(|c: char| c.is_whitespace() || c == ',' || c == '=')
            .any(|field| field.eq_ignore_ascii_case("parhier"))
}

pub(crate) fn global_precedence(args: &str) -> Result<bool> {
    let (_, mode) = take_scalar_option(args, "parhier")?;
    match mode.map(str::to_ascii_lowercase).as_deref() {
        Some("local") => Ok(false),
        Some("global") => Ok(true),
        _ => Err("expected parhier=local or global".into()),
    }
}

// Keep model names and scalar operands out of node alias handling. Return
// slices so that a rewrite preserves the spelling of every other field.
fn node_names(text: &str) -> Vec<&str> {
    let (cmd, args) = split(text);
    let cmd = super::lowercase(cmd);
    let fields = front::comma_fields(args).unwrap_or_default();
    let (pos, _) = front::parameters::split_assignments(&fields);
    let mut pins = pos
        .iter()
        .flat_map(|s| front::terminal_fields(s))
        .collect::<Vec<_>>();
    let count = match cmd.as_ref() {
        ".global" => pins.len(),
        ".subckt" if !pins.is_empty() => {
            pins.remove(0);
            pins.len()
        }
        _ if cmd.starts_with(['x', 'o', 'm', 'n']) => {
            if pins
                .last()
                .is_some_and(|s| s.eq_ignore_ascii_case("params:"))
            {
                pins.pop();
            }
            pins.len().saturating_sub(1)
        }
        _ if cmd.starts_with(['e', 'g']) => {
            // POLY controls can mix grouped and ungrouped node pairs.
            // Stop before the coefficients, even when they are names.
            if let Some(card) = front::source_prefix(args)
                .ok()
                .and_then(|(_, law)| poly::arguments(law))
                .and_then(|args| poly::parse(args).ok())
            {
                pins.truncate(2);
                pins.extend(card.controls.into_iter().flatten());
                pins.len()
            } else {
                4
            }
        }
        _ if cmd.starts_with(['s', 't']) => 4,
        _ if cmd.starts_with('q') && pos.first().is_some_and(|s| s.starts_with('(')) => {
            front::terminal_fields(pos[0]).count()
        }
        _ if cmd.starts_with('q') => {
            // Q c b e [substrate] model [area] [off]. A three-pin
            // device's model can itself be named GROUND.
            let pos = match pos {
                [rest @ .., flag] if flag.eq_ignore_ascii_case("off") => rest,
                _ => pos,
            };
            match pos {
                [_, _, _, _, area]
                    if area.starts_with(['{', '\'', '(']) || crate::expr::scalar(area).is_ok() =>
                {
                    3
                }
                [_, _, _, _, _, ..] => 4,
                _ => 3,
            }
        }
        _ if cmd.starts_with('j') => 3,
        _ if cmd.starts_with(['r', 'c', 'l', 'd', 'v', 'i', 'b', 'h', 'f', 'w', 'p', 'y']) => 2,
        _ => 0,
    };
    pins.truncate(count);
    // Voltage references can name ground even without a device connected to it.
    for (name, rest) in front::function_sites(args) {
        if matches!(
            super::lowercase(name).as_ref(),
            "v" | "vm" | "vdb" | "vp" | "vi" | "vr"
        ) {
            if let Some((nodes, _)) = rest.split_once(')') {
                pins.extend(front::terminal_fields(nodes));
            }
        }
    }
    pins
}

pub(crate) fn hspice_ground(name: &str) -> bool {
    GroundPorts::default().is_ground(name)
}

// A formal pin takes its connection from the caller. Only that spelling
// shadows the alias, and only in this cell and its included cards.
#[derive(Clone, Copy, Default, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct GroundPorts {
    gnd_bang: bool,
    ground: bool,
}

impl GroundPorts {
    pub(crate) fn new(has_port: impl Fn(&str) -> bool) -> Self {
        Self {
            gnd_bang: has_port("gnd!"),
            ground: has_port("ground"),
        }
    }

    fn header(args: &str) -> Self {
        let name = front::subckt_name(args);
        let fields = front::comma_fields(&args[name.len()..]).unwrap_or_default();
        let (pos, _) = front::parameters::split_assignments(&fields);
        Self::new(|alias| {
            pos.iter()
                .flat_map(|s| front::terminal_fields(s))
                .any(|p| p.eq_ignore_ascii_case(alias))
        })
    }

    fn is_ground(self, pin: &str) -> bool {
        (!self.gnd_bang && pin.eq_ignore_ascii_case("gnd!"))
            || (!self.ground && pin.eq_ignore_ascii_case("ground"))
    }
}

#[test]
fn issue_1466_hspice_bjt_substrate_is_a_terminal() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("q.sp");
    std::fs::write(
        &path,
        "* BJT\n.option post
.model np npn
.model ground npn
Q1 c b e gnd! np
Q2 c b e GROUND np 2
Q3 (c b e ground) np
Q4 c b e ground 2
.end",
    )?;
    let cards = Cards::load(&path)?;
    let deck = crate::front::Template::new(&cards, 0)?
        .elaborate(0, &mut Default::default())?
        .0;
    assert_eq!(deck.elements().len(), 4);
    for q in deck.elements() {
        assert_eq!(q.nodes[3], "0");
    }
    assert_eq!(deck.elements()[3].args[0], "ground");
    Ok(())
}

// The linear E/G readers expect a control pair followed by a gain. Only
// discard the optional keyword if both are present after it. VCVS and
// VCCS are legal control node names as well.
fn without_source_keyword(cmd: &str, args: &str) -> Option<String> {
    let keyword = match cmd.as_bytes().first()?.to_ascii_lowercase() {
        b'e' => "vcvs",
        b'g' => "vccs",
        _ => return None,
    };
    let ([p, n], law) = front::source_prefix(args).ok()?;
    let (word, rest) = super::positional(law);
    if !word.eq_ignore_ascii_case(keyword) {
        return None;
    }
    let (_, gain) = front::source_prefix(rest).ok()?;
    let fields = front::comma_fields(gain).ok()?;
    let (pos, _) = front::parameters::split_assignments(&fields);
    if pos.is_empty() || matches!(pos[0], "+" | "-" | "*" | "/" | "^") {
        return None;
    }
    Some(format!("{cmd} {p} {n} {rest}"))
}

fn bind_hspice_ground(cards: &mut Cards, mut ports: GroundPorts) {
    let mut scopes = Vec::new();
    for line in &mut cards.lines {
        let text = &mut line.text;
        let (cmd, args) = split(text);
        if cmd.eq_ignore_ascii_case(".subckt") {
            scopes.push(ports);
            ports = GroundPorts::header(args);
            continue;
        }
        if cmd.eq_ignore_ascii_case(".ends") {
            ports = scopes.pop().unwrap_or_default();
            continue;
        }
        if let Some(card) = without_source_keyword(cmd, args) {
            *text = card;
        }
        if !text
            .split(|c: char| c.is_whitespace() || matches!(c, '(' | ')' | ','))
            .any(hspice_ground)
        {
            continue;
        }
        let mut ranges = node_names(text)
            .into_iter()
            .filter(|pin| ports.is_ground(pin))
            .filter_map(|pin| text.substr_range(pin))
            .collect::<Vec<_>>();
        ranges.sort_unstable_by_key(|r| r.start);
        ranges.dedup();
        for range in ranges.into_iter().rev() {
            text.replace_range(range, "0");
        }
    }
}

// Feed implicit supplies through the ordinary global binding path so the
// native hierarchy and the CLI's scoped elaborator see the same names.
fn bind_ltspice_globals(cards: &mut Cards) {
    let globals = cards
        .lines
        .iter()
        .flat_map(|line| cards.stream_line(line))
        .filter(|(text, _)| text.contains('$'))
        .flat_map(|(text, _)| node_names(text))
        .filter(|pin| zams_solve::SpiceComments::ltspice_global(pin))
        .map(str::to_ascii_lowercase)
        .collect::<std::collections::BTreeSet<_>>();
    if globals.is_empty() {
        return;
    }
    // The declaration belongs to the base deck, before any .alter cases.
    let names = globals.into_iter().collect::<Vec<_>>().join(" ");
    cards.lines.insert(
        0,
        zams_solve::SpiceLine {
            text: format!(".global {names}"),
            source: None,
        },
    );
    for (offset, _) in &mut cards.control_blocks {
        *offset += 1;
    }
}

pub(super) fn lower(cards: &mut Cards, dialect: &str, ports: GroundPorts) -> Result<()> {
    if dialect == "hspice" {
        bind_hspice_ground(cards, ports);
    } else if dialect == "ltspice" {
        bind_ltspice_globals(cards);
    }
    cards.waves.ltspice = dialect == "ltspice";
    if matches!(dialect, "ltspice" | "hspice") {
        for line in &cards.lines {
            if let Some(warning) =
                crate::compat::check_dialect(dialect, &line.text).map_err(|e| located(line, e))?
            {
                let message = located(line, warning);
                if cards.invocation.command == Some("compat") {
                    return Err(message.into());
                }
                crate::front::warn_option_once(cards, message);
            }
        }
    }
    let ac = cards.lines.iter().find_map(|line| {
        let (cmd, args) = split(&line.text);
        cmd.eq_ignore_ascii_case(".ac").then(|| args.to_string())
    });
    let mut vectors = vec![];
    for (i, line) in cards.lines.iter_mut().enumerate() {
        if let Some(sources) = lower_card(line, ac.as_deref(), &mut cards.inputs)? {
            vectors.push((i, sources));
        }
    }
    for (i, sources) in vectors.into_iter().rev() {
        cards.lines.splice(i..=i, sources);
    }
    Ok(())
}

pub(crate) fn lower_card(
    line: &mut zams_solve::SpiceLine,
    ac: Option<&str>,
    inputs: &mut std::collections::BTreeSet<std::path::PathBuf>,
) -> Result<Option<Vec<zams_solve::SpiceLine>>> {
    let (cmd, args) = split(&line.text);
    match cmd.to_ascii_lowercase().as_str() {
        name if name.starts_with(['r', 'c', 'l']) && args.contains('/') => {
            if let Ok((_, operands)) = front::source_prefix(args) {
                crate::expr::check_passive_rating(operands).map_err(|e| located(line, e))?;
            }
        }
        // A title is free text, even when it follows electrical cards.
        ".title" => return Ok(Some(Vec::new())),
        ".model" if args.is_empty() => return Err(located(line, "missing model name").into()),
        ".vec" => {
            let (name, rest) = super::file_arg(args)?;
            if !rest.is_empty() {
                return Err(located(line, "unsupported .vec arguments").into());
            }
            let origin = line.source.as_ref().ok_or("missing .vec input site")?;
            let path = origin
                .file
                .parent()
                .unwrap_or(std::path::Path::new("."))
                .join(name);
            let path =
                crate::source_text::canonicalize_input(&path).map_err(|e| located(line, e))?;
            let mut sources = vector(&path).map_err(|e| located(line, e))?;
            for card in &mut sources {
                card.source.clone_from(&line.source);
            }
            inputs.insert(path);
            return Ok(Some(sources));
        }
        ".biaschk" => line.text = format!(".assert {args}"),
        ".lstb" => {
            let (args, mode) = take_scalar_option(args, "mode")?;
            let (args, source) = take_scalar_option(&args, "vsource")?;
            let mut words = source.into_iter().chain(args.split_whitespace());
            let probe = words
                .next()
                .ok_or_else(|| located(line, "missing .lstb probe"))?;
            let mut rest = words.collect::<Vec<_>>();
            let pair = if rest.first().is_some_and(|s| s.starts_with(['v', 'V'])) {
                format!("{probe} {}", rest.remove(0))
            } else {
                probe.into()
            };
            if let Some(mode) = mode {
                let mode = mode.to_ascii_lowercase();
                if !(mode.starts_with("sin") && !pair.contains(' ')
                    || mode.starts_with("dif") && pair.contains(' '))
                {
                    return Err(located(
                        line,
                        ".lstb requires mode=single or differential with matching voltage sources",
                    )
                    .into());
                }
            }
            let grid = if rest.is_empty() {
                ac.map(str::to_owned)
                    .ok_or_else(|| located(line, ".lstb requires an AC grid"))?
            } else {
                rest.join(" ")
            };
            line.text = format!(".stb {pair} {grid}");
        }
        _ => {}
    }
    Ok(None)
}

pub(super) fn mos_signal(label: &str) -> Result<Option<String>> {
    let Some((index, name)) = label.strip_suffix(')').and_then(|s| s.split_once('(')) else {
        return Ok(None);
    };
    let key = match index.to_ascii_lowercase().as_str() {
        "lx1" => "vbs",
        "lx2" => "vgs",
        "lx3" => "vds",
        "lx4" => "id",
        "lx7" => "gm",
        "lx8" => "gds",
        "lv9" => "vth",
        "lv10" => "vdsat",
        s if s.starts_with("lx") || s.starts_with("lv") => {
            return Err(format!("unsupported MOS output {label}").into())
        }
        _ => return Ok(None),
    };
    Ok(Some(format!("@{name}[{key}]")))
}

// Spectre PRBS starts each edge at the boundary. HSPICE PAT centres it there.
pub(crate) fn pattern(
    bits: &[u8],
    levels: [f64; 2],
    delay: f64,
    period: f64,
    rise: f64,
    fall: f64,
    repeat: bool,
) -> Result<String> {
    use std::fmt::Write;
    if repeat && (!delay.is_finite() || delay < 0.) {
        return Err("invalid binary pattern or timing".into());
    }
    let points = if repeat {
        zams_solve::Source::pattern_points(bits, levels, 0., period, rise, fall)?
    } else {
        zams_solve::Source::pat_points(bits, levels, delay, period, rise, fall)?
    };
    let first = points[0].1;
    let mut wave = format!("PWL(0 {first}");
    // With a finite wrap edge, start the repeating suffix just after
    // that edge. The first cycle starts directly at the initial level.
    let wrap = if repeat && bits.first() != bits.last() {
        if bits[0] == b'1' {
            rise
        } else {
            fall
        }
    } else {
        0.
    };
    if wrap > 0. {
        write!(wave, " {wrap} {first}")?;
    }
    for &(t, value) in &points[1..] {
        write!(wave, " {t} {value}")?;
    }
    if wrap > 0. {
        let stop = bits.len() as f64 * period;
        write!(wave, " {} {first}", stop + wrap)?;
    }
    wave.push(')');
    if repeat {
        write!(wave, " r={wrap} td={delay}")?;
    }
    Ok(wave)
}

fn vector(path: &std::path::Path) -> Result<Vec<zams_solve::SpiceLine>> {
    use crate::expr::scalar;
    use std::fmt::Write;
    let text = crate::source_text::SourceKind::Vector.read_input(path)?;
    let mut names = vec![];
    let mut io = vec![];
    let mut radix = vec![];
    let mut times = vec![];
    let mut units = 1e-9;
    let mut levels = [0., 1.];
    let mut edges = [0., 0.];
    let mut period = None;
    for (i, raw) in text.lines().enumerate() {
        let line = raw.split(';').next().unwrap().trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        let (cmd, args) = split(line);
        let at = format!("{}:{}", path.display(), i + 1);
        let args = args.trim();
        match cmd.to_ascii_lowercase().as_str() {
            "vname" => names = args.split_whitespace().collect(),
            "io" => {
                io = args.split_whitespace().collect();
                if io.iter().any(|d| !d.eq_ignore_ascii_case("i")) {
                    return Err(format!("{at}: unsupported .vec compare column").into());
                }
            }
            "radix" => radix = args.split_whitespace().collect(),
            "tunit" => {
                units = match args.to_ascii_lowercase().as_str() {
                    "fs" => 1e-15,
                    "ps" => 1e-12,
                    "ns" => 1e-9,
                    "us" => 1e-6,
                    "ms" => 1e-3,
                    "s" => 1.,
                    _ => return Err(format!("{at}: unsupported tunit").into()),
                }
            }
            "vih" => levels[1] = scalar(args)?,
            "vil" => levels[0] = scalar(args)?,
            "trise" => edges[1] = scalar(args)?,
            "tfall" => edges[0] = scalar(args)?,
            "period" => period = Some(scalar(args)?),
            _ => {
                let (time, bits) = match period {
                    Some(dt) => (dt * times.len() as f64, line),
                    None => (scalar(cmd)?, args),
                };
                let bits = bits.split_whitespace().collect::<String>();
                if names.is_empty()
                    || bits.len() != names.len()
                    || !bits.bytes().all(|b| matches!(b, b'0' | b'1'))
                    || time < 0.
                    || times.last().is_some_and(|(t, _)| time <= *t)
                {
                    return Err(format!("{at}: invalid binary .vec row").into());
                }
                crate::limits::points(
                    ".vec PWL",
                    (times.len() + 1)
                        .saturating_mul(names.len())
                        .saturating_mul(2),
                )?;
                times.push((time, bits));
            }
        }
    }
    if times.is_empty()
        || io.len() != names.len()
        || radix.len() != names.len()
        || radix.iter().any(|&r| r != "1")
        || edges.iter().any(|x| *x < 0.)
    {
        return Err("expected binary .vec input columns with radix, io, vname and samples".into());
    }
    names
        .into_iter()
        .enumerate()
        .map(|(i, name)| {
            let mut wave = format!("Vvec_{name} {name} 0 PWL(");
            let mut last = None;
            let mut end = 0.;
            for (t, row) in &times {
                let bit = (row.as_bytes()[i] - b'0') as usize;
                let v = levels[bit];
                if let Some(old) = last {
                    if old == v {
                        continue;
                    }
                    if *t < end {
                        return Err("overlapping vector edges".into());
                    }
                    write!(wave, " {} {old}", t * units)?;
                    end = t + edges[bit];
                }
                write!(wave, " {} {v}", end * units)?;
                last = Some(v);
            }
            write!(
                wave,
                " {} {})",
                (end.max(times.last().unwrap().0) + 1.) * units,
                last.unwrap()
            )?;
            Ok(zams_solve::SpiceLine {
                text: wave,
                source: Some(zams_solve::SourceLine {
                    file: path.into(),
                    line: 1,
                }),
            })
        })
        .collect()
}
