//! Expand LTspice two-terminal parasitics before hierarchy specialization.
//! The principal element retains its name for branch probes and coupling.
use super::*;

pub(super) fn candidate(line: &SpiceLine) -> bool {
    has_parasitics(&line.text)
}

fn has_parasitics(text: &str) -> bool {
    let (cmd, args) = split(text);
    cmd.starts_with(['c', 'C', 'l', 'L', 'v', 'V'])
        && args.contains('=')
        && args.split('=').any(|s| {
            s.trim_end()
                .rsplit(|c: char| c == ',' || c.is_whitespace())
                .next()
                .is_some_and(|key| matches!(lowercase(key).as_ref(), "rser" | "rpar" | "cpar"))
        })
}

pub(super) fn lower(lines: &mut Vec<SpiceLine>) -> Result<()> {
    expand(
        lines,
        |line| (&line.text, true, line.source.as_ref()),
        |line, text| SpiceLine {
            text,
            source: line.source.clone(),
        },
    )?;
    Ok(())
}

// The generated names must also avoid native Spectre nets and devices.
pub(crate) fn expand<T>(
    lines: &mut Vec<T>,
    read: impl Fn(&T) -> (&str, bool, Option<&SourceLine>),
    make: impl Fn(&T, String) -> T,
) -> Result<bool> {
    let selected = |line: &T| {
        let (text, spice, _) = read(line);
        spice && has_parasitics(text)
    };
    if !lines.iter().any(selected) {
        return Ok(false);
    }
    let mut tag = "__lt_".to_owned();
    while lines
        .iter()
        .any(|line| read(line).0.to_ascii_lowercase().contains(&tag))
    {
        tag.push('_');
    }
    let mut owners = BTreeMap::new();
    for (index, line) in std::mem::take(lines).into_iter().enumerate() {
        if !selected(&line) {
            lines.push(line);
            continue;
        }
        let (text, _, source) = read(&line);
        let (cmd, args) = split(text);
        // Keep private series nodes stable across edits of the same element.
        let index = *owners.entry(cmd.to_ascii_lowercase()).or_insert(index);
        let at = |e| crate::front::located_at(source, e);
        let ([p, n], tail) = crate::front::source_prefix(args).map_err(at)?;
        let (tail, series) = take_scalar_option(tail, "rser").map_err(at)?;
        let (tail, parallel) = take_scalar_option(&tail, "rpar").map_err(at)?;
        let (tail, cap) = take_scalar_option(&tail, "cpar").map_err(at)?;
        let m = scalar_option(&tail, "m")
            .map_err(at)?
            .map(|(_, m, _)| format!(" m={m}"))
            .unwrap_or_default();
        let mut emit = |text| lines.push(make(&line, text));
        let pin = if let Some(r) = series.filter(|v| v.parse::<f64>() != Ok(0.)) {
            let pin = format!("{tag}{index}");
            emit(format!("R{pin} {p} {pin} {r}{m}"));
            pin
        } else {
            p.into()
        };
        emit(format!("{cmd} {pin} {n} {tail}"));
        if let Some(r) = parallel {
            emit(format!("Rp{tag}{index} {p} {n} {r}{m}"));
        }
        if let Some(c) = cap {
            emit(format!("Cp{tag}{index} {p} {n} {c}{m}"));
        }
    }
    Ok(true)
}

// Only called for resistors at a lowered C, L or V site. An expression can
// become the same ideal series connection as literal Rser=0 after binding.
pub(crate) fn check_resistance(name: &str, value: f64) -> Result<()> {
    let local = name.rsplit('.').next().unwrap();
    if local.starts_with("r__lt_") {
        if value < 0. {
            return Err("Rser requires a nonnegative resistance".into());
        }
    } else if value <= 0. {
        return Err("Rpar requires a positive resistance".into());
    }
    Ok(())
}

// Under UIC the private plate starts at the declared terminal voltage.
// Match the pair emitted by expand after port binding, so .ic can live in
// either the caller or the cell. An explicit C ic= still sets its own charge.
pub(crate) fn seed_series_capacitors(deck: &mut zams_solve::SpiceDeck) {
    if deck.ic.is_empty() {
        return;
    }
    let seeds: Vec<_> = deck
        .elements()
        .array_windows()
        .filter_map(|[r, c]| {
            if r.kind != 'r'
                || c.kind != 'c'
                || r.location.as_ref()? != c.location.as_ref()?
                || !r.name.rsplit('.').next()?.starts_with("r__lt_")
            {
                return None;
            }
            let [terminal, plate] = r.nodes.as_slice() else {
                return None;
            };
            let volts = *deck.ic.get(terminal)?;
            (c.nodes.first()? == plate).then(|| (plate.clone(), volts))
        })
        .collect();
    for (plate, volts) in seeds {
        deck.ic.entry(plate).or_insert(volts);
    }
}

// All parts of one lowered card are adjacent and retain its physical origin.
// Only group the generated elements, never a user's similarly named resistor.
pub(crate) fn principal<'a>(group: &[&'a SpiceLine]) -> Option<&'a SpiceLine> {
    if group.len() < 2 {
        return None;
    }
    let mut principal = None;
    for &line in group {
        let cmd = split(&line.text).0;
        if ["R__lt_", "Rp__lt_", "Cp__lt_"]
            .iter()
            .any(|tag| cmd.starts_with(tag))
        {
            continue;
        }
        if !cmd.starts_with(['c', 'C', 'l', 'L', 'v', 'V']) || principal.replace(line).is_some() {
            return None;
        }
    }
    principal
}
