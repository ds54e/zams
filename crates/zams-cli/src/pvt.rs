mod tuning;
use crate::{output_path, Result};
use std::collections::BTreeSet;
use std::io::{self, Write};
use std::path::Path;
use std::process::Command;
use std::{env, thread};

const HELP: &str = "Usage: zams pvt sim|upset --corner NAME=FILE.sp [--corner NAME=FILE.sp ...] [--jobs N] [OPTIONS]
       zams pvt pss --corner TT=tt.sp [--corner SS=ss.sp --corner FF=ff.sp]
           --probe 'v(out)' --vctrl V1,V2,... [--source Vctrl] [--period GUESS]
           [--start SEC] [--max-newton N] [--jobs N] [--threads N] [--osdi FILE] [--parasitics FILE]
           [--typed-vams FILE [--top MODULE]]
For pvt pss, {corner} in flag values and deck paths expands to the corner name.
--threads (1..20) controls solver workers per job.
pvt pss runs autonomous shooting at each voltage of the named DC voltage source
(default Vctrl). Supply distinct, monotone voltages in volts. The output CSV
includes peak-to-peak swing, half-swing amplitude and signed df/dV in Hz/V.
K_VCO uses a local three-voltage quadratic fit (one-sided at the endpoints),
or the secant for a two-voltage sweep.
Each corner deck sets its model cards, supply and temperature. Remaining options
are passed to the analysis. Results are grouped in the supplied corner order.
With sim --json-out -, one corner prints the sim report directly. Multiple
corners print a JSON object keyed by corner name, with null for failed runs.
For multi-corner upset output files, include {corner} in each output pathname.";

pub(super) fn run(args: Vec<String>) -> Result<()> {
    if matches!(args.first().map(String::as_str), Some("--help" | "-h")) {
        println!("{HELP}");
        return Ok(());
    }
    let mut args = args.into_iter();
    let analysis = args
        .next()
        .filter(|s| matches!(s.as_str(), "sim" | "upset" | "pss"))
        .ok_or("pvt requires sim, upset or pss")?;
    if matches!(
        args.as_slice().first().map(String::as_str),
        Some("--help" | "-h")
    ) {
        println!("{HELP}");
        return Ok(());
    }
    let mut jobs = None;
    let mut corners = Vec::new();
    let mut names = BTreeSet::new();
    let mut common = Vec::new();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--corner" => {
                let val = args.next().ok_or("missing --corner NAME=FILE.sp")?;
                let (name, file) = val
                    .split_once('=')
                    .ok_or("expected --corner NAME=FILE.sp")?;
                if name.is_empty()
                    || !name
                        .chars()
                        .all(|c| c.is_ascii_alphanumeric() || "_-.".contains(c))
                    || matches!(name, "." | "..")
                    || file.is_empty()
                    || !names.insert(name.to_owned())
                {
                    return Err(format!("invalid or duplicate corner {val:?}").into());
                }
                corners.push((name.to_owned(), file.to_owned()));
            }
            "--jobs" if jobs.is_none() => {
                jobs = Some(
                    args.next()
                        .and_then(|s| crate::integer::<usize>(&s).ok())
                        .filter(|&n| n > 0)
                        .ok_or("--jobs requires a positive integer")?,
                );
            }
            "--jobs" | "--netlist" => return Err(format!("unexpected {arg} in pvt").into()),
            "--autonomous" if analysis == "pss" => common.push(arg),
            flag if analysis == "sim"
                && crate::sim::is_switch(flag)
                && args
                    .as_slice()
                    .first()
                    .is_none_or(|s| s.starts_with("--") || s == "-h") =>
            {
                common.push(arg)
            }
            "--profile" | "--phase-counters" | "--noise-flicker" | "--uic" if analysis == "sim" => {
                common.push(arg)
            }
            "--verify-ngspice" => common.push(arg),
            _ => {
                let val = args
                    .next()
                    .filter(|s| !s.starts_with("--"))
                    .ok_or_else(|| format!("missing value for {arg}"))?;
                common.extend([arg, val]);
            }
        }
    }
    if corners.is_empty() {
        return Err("pvt requires at least one --corner".into());
    }
    let jobs = jobs.unwrap_or_else(|| thread::available_parallelism().map_or(1, usize::from));
    if analysis == "pss" {
        return tuning::run(&common, &corners, jobs);
    }
    check_output_paths(&analysis, &common, &corners)?;
    let executable = env::current_exe()?;
    let execute = |(name, file): &(String, String)| {
        Command::new(&executable)
            .args([&analysis, "--netlist", file])
            .args(common.iter().map(|s| s.replace("{corner}", name)))
            .output()
    };
    let json = analysis == "sim" && common.windows(2).any(|p| p == ["--json-out", "-"]);
    // Preserve sim's report for a single corner. Group multiple reports by
    // corner name so the stream still contains exactly one JSON document.
    let grouped = json && corners.len() > 1;
    if grouped {
        print!("{{");
    }
    let mut failed = Vec::new();
    for batch in corners.chunks(jobs) {
        thread::scope(|scope| -> Result<()> {
            let runs: Vec<_> = batch
                .iter()
                .map(|corner| scope.spawn(move || execute(corner)))
                .collect();
            for ((name, _), run) in batch.iter().zip(runs) {
                let output = run.join().map_err(|_| "corner worker panicked")??;
                if grouped {
                    let separator = if name == &corners[0].0 { "" } else { "," };
                    print!("{separator}{}:", crate::quoted(name));
                } else if !json && (output.status.success() || !output.stdout.is_empty()) {
                    println!("[{name}]");
                }
                if grouped && !output.status.success() {
                    print!("null");
                } else {
                    io::stdout().write_all(&output.stdout)?;
                }
                if !output.stderr.is_empty() {
                    let message = String::from_utf8_lossy(&output.stderr);
                    if output.status.success() {
                        eprintln!("[{name}] {message}");
                    } else {
                        let detail = message.strip_prefix("zams: ").unwrap_or(&message);
                        eprintln!("zams: [{name}] {}", detail.trim_end());
                    }
                }
                if !output.status.success() {
                    failed.push(name.clone());
                }
            }
            Ok(())
        })?;
    }
    if grouped {
        println!("}}");
    }
    if failed.is_empty() {
        Ok(())
    } else {
        Err(format!("failed corners: {}", failed.join(", ")).into())
    }
}

// Check the whole sweep before any child writes a witness or report. Even
// different templates can expand to the same file in different corners.
fn check_output_paths(analysis: &str, args: &[String], corners: &[(String, String)]) -> Result<()> {
    let templates: Vec<_> = args
        .windows(2)
        .filter(|p| {
            matches!(
                p[0].as_str(),
                "--json-out" | "--out-witness" | "--wave-out" | "--save-state"
            )
        })
        .filter(|p| !(analysis == "sim" && p[0] == "--json-out" && p[1] == "-"))
        .map(|p| &p[1])
        .collect();
    if templates.is_empty() || corners.len() == 1 {
        return Ok(());
    }
    let mut outputs = BTreeSet::new();
    let mut inputs = BTreeSet::new();
    for (name, file) in corners {
        for template in &templates {
            let path = output_path(Path::new(&template.replace("{corner}", name)))?;
            if !outputs.insert(path.clone()) {
                return Err(format!(
                    "duplicate PVT output {} (use {{corner}} in output paths)",
                    path.display()
                )
                .into());
            }
        }
        // Inspect the same sweeps as the child. Other Spectre analyses
        // can have independent axes in the same corner file.
        let cards = crate::cards::Cards::load_with_line_meters(
            Path::new(file),
            false,
            Some("tran"),
            false,
        )?;
        inputs.extend(cards.inputs.iter().cloned());
        // Spectre keeps embedded SPICE cards in its templates, outside cards.lines.
        if cards.has_deferred_cards() || !cards.spectre.is_empty() {
            let seed = args
                .windows(2)
                .find(|p| p[0] == "--param-seed")
                .map(|p| crate::integer(&p[1].replace("{corner}", name)))
                .transpose()?
                .unwrap_or(0);
            let template = crate::front::Template::new(&cards, seed)?;
            for index in 0..template.point_count() {
                let (deck, ..) = template.elaborate(index, &mut inputs)?;
                for path in deck.libraries {
                    inputs.insert(path.canonicalize()?);
                }
            }
        } else {
            for (cmd, path) in cards.lines.iter().map(|l| crate::cards::split(&l.text)) {
                if cmd.eq_ignore_ascii_case("pre_osdi") {
                    inputs.insert(Path::new(path).canonicalize()?);
                }
            }
        }
        for pair in args.windows(2).filter(|p| {
            matches!(
                p[0].as_str(),
                "--parasitics" | "--vams" | "--typed-vams" | "--osdi" | "--restart" | "--restore"
            )
        }) {
            let value = pair[1].replace("{corner}", name);
            if pair[0] == "--osdi" {
                for path in value.split(',') {
                    inputs.insert(Path::new(path.trim()).canonicalize()?);
                }
            } else {
                inputs.insert(Path::new(&value).canonicalize()?);
            }
        }
    }
    if let Some(path) = outputs.intersection(&inputs).next() {
        return Err(format!("PVT output would overwrite input {}", path.display()).into());
    }
    Ok(())
}
