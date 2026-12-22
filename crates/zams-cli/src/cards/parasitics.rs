//! Expand LTspice two-terminal parasitics before hierarchy specialization.
//! The principal element retains its name for branch probes and coupling.
use super::*;

pub(super) fn lower(lines: &mut Vec<SpiceLine>) -> Result<()> {
    let candidate = |line: &SpiceLine| {
        let (cmd, args) = split(&line.text);
        cmd.starts_with(['c', 'C', 'l', 'L', 'v', 'V'])
            && args.contains('=')
            && args.split('=').any(|s| {
                s.split_whitespace()
                    .next_back()
                    .is_some_and(|key| matches!(lowercase(key).as_ref(), "rser" | "rpar" | "cpar"))
            })
    };
    if !lines.iter().any(candidate) {
        return Ok(());
    }
    let mut tag = "__lt_".to_owned();
    while lines
        .iter()
        .any(|line| line.text.to_ascii_lowercase().contains(&tag))
    {
        tag.push('_');
    }
    for (index, line) in std::mem::take(lines).into_iter().enumerate() {
        if !candidate(&line) {
            lines.push(line);
            continue;
        }
        let (cmd, args) = split(&line.text);
        let (p, n, tail) = positional_pair(args);
        let at = |e| crate::front::located(&line, e);
        let (tail, series) = take_scalar_option(tail, "rser").map_err(at)?;
        let (tail, parallel) = take_scalar_option(&tail, "rpar").map_err(at)?;
        let (tail, cap) = take_scalar_option(&tail, "cpar").map_err(at)?;
        let m = scalar_option(&tail, "m")
            .map_err(at)?
            .map(|(_, m, _)| format!(" m={m}"))
            .unwrap_or_default();
        let mut emit = |text| {
            lines.push(SpiceLine {
                text,
                source: line.source.clone(),
            })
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
