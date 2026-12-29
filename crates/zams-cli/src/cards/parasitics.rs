//! Expand LTspice two-terminal parasitics in the selected scope.
//! The principal element retains its name for branch probes and coupling.
use super::*;

pub(crate) const PRIVATE_TAG: &str = "__lt_";

pub(crate) fn candidate(text: &str) -> bool {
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

// Keep each SPICE card intact through include selection, .alter replacement
// and pin binding. Only then do all its parts share the correct external
// terminals and the same namespace as the rest of the selected instance.
pub(crate) fn scoped<'a>(
    lines: &'a [&'a SpiceLine],
    reserved: &dyn Fn(&str) -> bool,
    bind: &mut dyn FnMut(&SpiceLine) -> Result<Option<SpiceLine>>,
) -> Result<impl Iterator<Item = Cow<'a, SpiceLine>>> {
    let mut originals = lines;
    let mut expanded = Vec::new();
    if lines.iter().any(|line| candidate(&line.text)) {
        originals = &[];
        for &line in lines {
            let bound = if candidate(&line.text) {
                bind(line)?
            } else {
                None
            };
            expanded.push(bound.map_or(Cow::Borrowed(line), Cow::Owned));
        }
        expand(&mut expanded, reserved)?;
    }
    Ok(originals.iter().copied().map(Cow::Borrowed).chain(expanded))
}

fn expand(lines: &mut Vec<Cow<'_, SpiceLine>>, reserved: &dyn Fn(&str) -> bool) -> Result<()> {
    let mut tag = PRIVATE_TAG.to_owned();
    while reserved(&tag)
        || lines
            .iter()
            .any(|line| line.text.to_ascii_lowercase().contains(&tag))
    {
        tag.push('_');
    }
    let mut owners = BTreeMap::new();
    for (index, line) in std::mem::take(lines).into_iter().enumerate() {
        if !candidate(&line.text) {
            lines.push(line);
            continue;
        }
        let (cmd, args) = split(&line.text);
        // Keep private series nodes stable across edits of the same element.
        let index = *owners.entry(cmd.to_ascii_lowercase()).or_insert(index);
        let at = |e| crate::front::located_at(line.source.as_ref(), e);
        let ([p, n], tail) = crate::front::source_prefix(args).map_err(at)?;
        let (tail, series) = take_scalar_option(tail, "rser").map_err(at)?;
        let (tail, parallel) = take_scalar_option(&tail, "rpar").map_err(at)?;
        let (tail, cap) = take_scalar_option(&tail, "cpar").map_err(at)?;
        let m = scalar_option(&tail, "m")
            .map_err(at)?
            .map(|(_, m, _)| format!(" m={m}"))
            .unwrap_or_default();
        let mut emit = |mut text: String| {
            normalize_dc_voltage_unit(&mut text);
            lines.push(Cow::Owned(SpiceLine {
                text,
                source: line.source.clone(),
            }));
        };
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
    Ok(())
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

// A series resistor shares its local name with the private pin apart
// from the R designator. Parallel losses have no private pin.
pub(crate) fn loss_parameter(r: &zams_solve::SpiceElement) -> Option<&'static str> {
    let name = r.name.rsplit('.').next()?;
    if name.starts_with("rp__lt_") {
        Some("rpar")
    } else {
        (name.starts_with("r__lt_")
            && name.strip_prefix('r')? == r.nodes.get(1)?.rsplit('.').next()?)
        .then_some("rser")
    }
}
