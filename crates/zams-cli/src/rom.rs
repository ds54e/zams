//! Opt-in SPICE reductions. The existing extraction and export parsers retain
//! ownership of every invocation without a method.
mod pod;
mod prima;

use crate::{deck, help, outcome, quoted, BTreeMap, Path, Result};
use std::io::Write;

struct Request {
    order: usize,
    workers: usize,
    rtol: f64,
}

impl Request {
    fn check_order(&self, dimension: usize) -> Result<()> {
        if self.order > dimension {
            return Err(outcome::input(format!(
                "--order {} exceeds circuit dimension {dimension}",
                self.order
            )));
        }
        Ok(())
    }

    fn summary(&self, method: &str, n: usize, q: usize) -> String {
        let ratio = n as f64 / q as f64;
        outcome::field("method", quoted(method));
        outcome::field("original_order", n.to_string());
        outcome::field("requested_order", self.order.to_string());
        outcome::field("reduced_order", q.to_string());
        outcome::field("compression_ratio", ratio.to_string());
        outcome::field("rtol", self.rtol.to_string());
        let status = outcome::report().exit.status(true);
        format!("method={method} status={status} original_order={n} reduced_order={q} compression_ratio={ratio} rtol={:e}", self.rtol)
    }
}

pub fn run(args: Vec<String>) -> Result<()> {
    if !args.iter().any(|a| a == "--method") {
        let help = args.iter().any(|a| help::is_help(a));
        crate::rc::run(args)?;
        if help {
            writeln!(outcome::stdout(), "\n{}", help::ROM)?;
        }
        return Ok(());
    }

    // Like the RC exporter, each individual solve uses one worker. The
    // budget only partitions independent Arnoldi, AC and Gram matrix jobs.
    if outcome::json() {
        outcome::report().threads = Some(1);
    }
    let Some(flags) = crate::parse_flags_with_inputs(
        args,
        &[
            "--netlist",
            "--method",
            "--order",
            "--ports",
            "--fmax",
            "--rtol",
            "--threads",
        ],
        |_, _| false,
        |_| Ok("--netlist"),
    )?
    else {
        return Ok(());
    };
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    let passive = match flags["--method"].as_str() {
        "prima" => true,
        "pod-deim" => false,
        _ => return Err("--method requires prima or pod-deim".into()),
    };
    let order = flags
        .get("--order")
        .and_then(|s| crate::integer::<usize>(s).ok())
        .filter(|&q| q > 0)
        .ok_or("--order requires a positive integer")?;
    let workers = flags
        .get("--threads")
        .map_or(Some(1), |s| crate::integer(s).ok())
        .filter(|w| (1..=20).contains(w))
        .ok_or("--threads requires an integer from 1 through 20")?;
    let rtol = flags
        .get("--rtol")
        .map(|s| crate::number("--rtol", s))
        .transpose()?
        .unwrap_or(if passive { 1e-4 } else { 0.05 });
    if !(rtol > 0. && rtol < 1.) || passive && rtol > 1e-4 {
        return Err("--rtol must be positive, below 1 and at most 1e-4 for PRIMA".into());
    }
    let request = Request {
        order,
        workers,
        rtol,
    };
    if !passive && (flags.contains_key("--ports") || flags.contains_key("--fmax")) {
        return Err("--ports and --fmax require --method prima".into());
    }
    let deck = deck::load_single_deck(path, &BTreeMap::new(), false, (!passive).then_some("tran"))
        .map_err(outcome::input_source)?;
    if !deck.typed.is_empty()
        || !deck.nports.is_empty()
        || !deck.rf.ports.is_empty()
        || !deck.rf.lines.is_empty()
        || deck.parasitics.is_some()
        || !deck.osdi_libraries.is_empty()
    {
        return Err(outcome::input("unsupported circuit for SPICE reduction"));
    }
    if passive {
        let ports = flags.get("--ports").ok_or("PRIMA requires --ports")?;
        let fmax = flags
            .get("--fmax")
            .map(|s| crate::number("--fmax", s))
            .transpose()?
            .unwrap_or_else(|| deck.ac.as_ref().map_or(1e9, |ac| ac.stop));
        prima::run(&deck, &request, ports, fmax)
    } else {
        crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
        pod::run(&deck, &request)
    }
}
