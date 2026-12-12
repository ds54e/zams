use super::{circuit, lti, Backend, Flags, LoadedDeck, Probe, Result, Table};
use zams_solve::{SensOutput, GROUND};

pub(super) fn parameter_label(deck: &LoadedDeck, name: &str) -> String {
    let label = deck.display_name(name);
    if label == name {
        if let Some((device, parameter)) = name.rsplit_once('.') {
            return format!("{}.{parameter}", deck.display_name(device));
        }
    }
    label.to_owned()
}

pub(super) fn run(deck: &LoadedDeck, flags: &Flags, table: &mut Table) -> Result<()> {
    let ac = deck.sens.as_ref().and_then(|s| s.sweep).is_some() || lti::sweep_override(flags);
    let grid = ac
        .then(|| lti::prepare_sweep(deck, "sens", flags))
        .transpose()?;
    let c = circuit(deck)?;
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    let card = deck.sens.as_ref();
    let output = if let Some(expr) = flags.get("--probe") {
        let expr = expr.to_ascii_lowercase();
        if let Some((p, n)) = expr
            .strip_prefix("v(")
            .and_then(|v| v.strip_suffix(')'))
            .and_then(|v| v.split_once(','))
        {
            SensOutput::Voltage(p.trim().into(), n.trim().into()).resolve(&c)?
        } else {
            (deck.resolve(&Probe::parse(&expr)?, &c)?, GROUND)
        }
    } else {
        match &card.ok_or("sens requires a .sens card or --probe")?.output {
            SensOutput::Current(b) => (deck.resolve(&Probe::Current(b.clone()), &c)?, GROUND),
            v => v.resolve(&c)?,
        }
    };
    let result = if let Some(grid) = grid {
        c.ac_sensitivity(&grid, output, &Backend::Auto)?
    } else {
        c.dc_sensitivity(output, &Backend::Auto)?
    };
    let cols: &[&str] = if ac {
        &[
            "frequency_hz",
            "parameter",
            "value",
            "derivative_real",
            "derivative_imag",
        ]
    } else {
        &["parameter", "value", "derivative"]
    };
    table.columns(cols.iter().map(|s| s.to_string()))?;
    for point in result.points {
        for ((name, value), d) in result.parameters.iter().zip(point.derivatives) {
            let label = parameter_label(deck, name);
            let name = if table.json {
                crate::quoted(&label)
            } else {
                format!("\"{}\"", label.replace('"', "\"\""))
            };
            if let Some(hz) = point.frequency_hz {
                table.row(&format!("{hz},{name},{value},{},{}", d.re, d.im));
            } else {
                table.row(&format!("{name},{value},{}", d.re));
            }
        }
    }
    Ok(())
}
