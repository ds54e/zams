//! Deck adjoints for switching power and DC aging. Keep the existing
//! study and SOA entry points in charge of their non-sensitivity reports.
mod aging;
mod pmic;

use crate::{analysis, deck, number, outcome, parse_flags_with_inputs, quoted, Exit, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use std::process::ExitCode;

type Flags = BTreeMap<String, String>;

pub(super) fn run(command: &str, args: &[String]) -> Result<ExitCode> {
    let converter = command == "pmic";
    if args.iter().any(|a| crate::help::is_help(a)) {
        let help = if converter { pmic::HELP } else { aging::HELP };
        writeln!(outcome::stdout(), "{help}")?;
        return Ok(ExitCode::SUCCESS);
    }
    let mut args = args.to_vec();
    let Some(index) = args.iter().position(|a| a == "--sens") else {
        if converter {
            if args.first().is_none_or(|a| a.starts_with('-')) {
                return Err("expected a PMIC manifest or --sens with a SPICE deck".into());
            }
            args.insert(0, "pmic".into());
            return analysis::campaign::study::run(&args);
        }
        if !args.iter().any(|a| a == "--aging") {
            return Err("expected --aging with --thermal-history or --sens".into());
        }
        if args.first().is_some_and(|s| !s.starts_with('-')) {
            args.insert(0, "--netlist".into());
        }
        crate::soa::run(args)?;
        return Ok(ExitCode::SUCCESS);
    };
    // Other commands take a value after --sens. Only these two use a switch.
    args.remove(index);
    // One trajectory per bias. Workers distribute independent contractions,
    // with the same ordering of contributions within each derivative.
    outcome::report().threads = Some(1);
    let mut allowed = vec![
        "--netlist",
        "--threads",
        "--param",
        "--metric",
        "--temp",
        "--set",
    ];
    allowed.extend_from_slice(if converter {
        pmic::OPTIONS
    } else {
        aging::OPTIONS
    });
    let mut params = Vec::new();
    let flags = parse_flags_with_inputs(
        args,
        &allowed,
        |key, value| {
            if key != "--param" {
                return false;
            }
            params.extend(value.split(',').map(|s| s.trim().to_ascii_lowercase()));
            true
        },
        |_| Ok("--netlist"),
    )?
    .ok_or("missing options")?;
    let mut names = BTreeSet::new();
    for p in &params {
        if p.is_empty() || !names.insert(p) {
            return Err(format!("empty or repeated --param {p:?}").into());
        }
    }
    let path = Path::new(flags.get("--netlist").ok_or("missing SPICE deck")?);
    let workers = flags
        .get("--threads")
        .map_or(Ok(1), |s| analysis::worker_count("--threads", s))?;
    if converter {
        pmic::run(path, &flags, params, workers)?;
    } else {
        aging::run(path, &flags, params, workers)?;
    }
    Ok(ExitCode::SUCCESS)
}

fn scalar(flags: &Flags, key: &str, default: f64) -> Result<f64> {
    flags.get(key).map_or(Ok(default), |s| number(key, s))
}

fn load(path: &Path, flags: &Flags, analysis: Option<&str>) -> Result<deck::LoadedDeck> {
    outcome::phase(Exit::Input);
    let deck = deck::load_single_deck(path, flags, false, analysis)?;
    if deck.soa.iter().any(|monitor| monitor.assertion) {
        return Err("cannot enforce .assert with --sens. Run zams sim --soa separately".into());
    }
    if deck.uic || deck.tran_uic || !deck.ic.is_empty() || !deck.capacitor_ic.is_empty() {
        return Err("--sens requires DC startup without UIC or initial conditions".into());
    }
    Ok(deck)
}

struct Row<const N: usize> {
    parameter: String,
    nominal: f64,
    derivatives: [f64; N],
}

fn metric(flags: &Flags, labels: &[&str]) -> Result<usize> {
    let name = flags.get("--metric").map_or(labels[0], String::as_str);
    labels
        .iter()
        .position(|&s| s == name)
        .ok_or_else(|| format!("--metric must be one of {}", labels.join(", ")).into())
}

fn report<const N: usize>(
    labels: [&str; N],
    values: [f64; N],
    selected: usize,
    mut rows: Vec<Row<N>>,
) -> Result<()> {
    let label = labels[selected];
    let value = values[selected];
    let score = |r: &Row<N>| r.nominal * r.derivatives[selected];
    if rows.is_empty()
        || rows
            .iter()
            .any(|r| !score(r).is_finite() || (value != 0. && !(score(r) / value).is_finite()))
    {
        return Err("missing or non-finite sensitivity ranking".into());
    }
    // A stable sort preserves request order at exact ties. The ranking
    // remains meaningful at zero even though normalization is undefined.
    rows.sort_by(|a, b| score(b).abs().total_cmp(&score(a).abs()));
    let mut out = outcome::stdout();
    if outcome::json() {
        let mut data = String::from("[");
        for (i, row) in rows.iter().enumerate() {
            if i != 0 {
                data.push(',');
            }
            write!(
                data,
                r#"{{"parameter":{},"nominal":{},"sensitivity":{},"normalized":{}"#,
                quoted(&row.parameter),
                row.nominal,
                row.derivatives[selected],
                crate::json_number((value != 0.).then(|| score(row) / value))
            )?;
            for (name, d) in labels.iter().zip(row.derivatives) {
                write!(data, r#","d_{name}":{d}"#)?;
            }
            data.push('}');
        }
        data.push(']');
        outcome::field("metric", quoted(label));
        outcome::field("nominal", value.to_string());
        for (name, v) in labels.iter().zip(values) {
            outcome::field(name, v.to_string());
        }
        outcome::field("sensitivities", data);
    } else {
        for (i, (name, v)) in labels.iter().zip(values).enumerate() {
            let sep = if i == 0 { "" } else { "  " };
            write!(out, "{sep}{name}={v:.9e}")?;
        }
        writeln!(out, "\nRanked by |p d({label})/dp|")?;
        write!(out, "parameter  nominal  sensitivity  normalized")?;
        for name in labels.iter().filter(|&&s| s != label) {
            write!(out, "  d_{name}")?;
        }
        writeln!(out)?;
        for row in &rows {
            let normalized = if value == 0. {
                "n/a".into()
            } else {
                format!("{:.9e}", score(row) / value)
            };
            write!(
                out,
                "{}  {:.9e}  {:.9e}  {normalized}",
                row.parameter, row.nominal, row.derivatives[selected]
            )?;
            for (i, d) in row.derivatives.iter().enumerate() {
                if i != selected {
                    write!(out, "  {d:.9e}")?;
                }
            }
            writeln!(out)?;
        }
    }
    Ok(())
}
