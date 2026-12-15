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
        deck.resolve_pair(expr, &c)?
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
    let json = table.json;
    let number = |x: f64| {
        if json && !x.is_finite() {
            "null".into()
        } else {
            x.to_string()
        }
    };
    for point in result.points {
        for ((name, value), d) in result.parameters.iter().zip(point.derivatives) {
            let label = parameter_label(deck, name);
            let name = if json {
                crate::quoted(&label)
            } else {
                format!("\"{}\"", label.replace('"', "\"\""))
            };
            let value = number(*value);
            let real = number(d.re);
            if let Some(hz) = point.frequency_hz {
                table.row(&format!(
                    "{},{name},{value},{real},{}",
                    number(hz),
                    number(d.im)
                ));
            } else {
                table.row(&format!("{name},{value},{real}"));
            }
        }
    }
    Ok(())
}

#[test]
fn on_switch_with_infinite_roff_reports_json_null() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("switch.sp");
    std::fs::write(
        &path,
        "ON switch
V1 in 0 2
S1 in out in 0 contact
R1 out 0 1
.model contact sw(ron=1 vt=0.5)
.sens V(out) DC
.end",
    )?;
    let flags = Flags::from([("--format".into(), "json".into())]);
    let mut deck = crate::deck::load_deck(&path, &flags)?;
    // The SPICE expression parser only accepts finite literals.
    deck.base
        .models
        .get_mut("contact")
        .unwrap()
        .numeric
        .push(("roff".into(), f64::INFINITY));
    let mut table = Table::for_flags(&flags)?;
    run(&deck, &flags, &mut table)?;
    let mut output = Vec::new();
    table.write(&mut output)?;
    assert_eq!(
        String::from_utf8(output)?.trim(),
        r#"{"schema_version":1,"columns":["parameter","value","derivative"],"rows":[["v1.dc",2,0.5]
,["s1.ron",1,-0.5]
,["s1.roff",null,0]
,["r1",1,0.5]
]}"#
    );
    Ok(())
}
