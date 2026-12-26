//! Sampled Touchstone 2.0 audit and spectral projection, independent of nport fitting.
use super::{passive_step, threads, Flags, Result, Table};
use crate::{number, outcome, quoted, source_text, Exit};
use std::io::{self, Write};
use std::path::Path;
use zams_solve::wide_touchstone::{
    audit_passivity, enforce_passivity, parse_touchstone, PassivityReport, Touchstone,
    MAX_WIDE_PORTS,
};

pub(super) const FLAGS: &[&str] = &[
    "--netlist",
    "--passivity",
    "--touchstone",
    "--margin",
    "--max-delta",
    "--threads",
    "--format",
];

fn expected_ports(path: &Path) -> Result<Option<usize>> {
    if path
        .extension()
        .is_some_and(|s| s.eq_ignore_ascii_case("ts"))
    {
        return Ok(None);
    }
    crate::touchstone::extension_ports_up_to(path, MAX_WIDE_PORTS)
        .map(Some)
        .ok_or_else(|| format!("{}: expected .ts or .s1p through .s256p", path.display()).into())
}

fn write_network(out: &mut impl Write, network: &Touchstone) -> io::Result<()> {
    let n = network.ports();
    writeln!(out, "[Version] 2.0")?;
    writeln!(out, "# Hz S RI R {:e}", network.references()[0])?;
    writeln!(out, "[Number of Ports] {n}")?;
    if n == 2 {
        writeln!(out, "[Two-Port Data Order] 12_21")?;
    }
    writeln!(out, "[Number of Frequencies] {}", network.samples().len())?;
    write!(out, "[Reference]")?;
    for r in network.references() {
        write!(out, " {r:e}")?;
    }
    writeln!(out, "\n[Matrix Format] Full\n[Network Data]")?;
    for sample in network.samples() {
        write!(out, "{:e}", sample.freq_hz)?;
        for row in sample.s.chunks(if n == 2 { 4 } else { n }) {
            for z in row {
                write!(out, " {:e} {:e}", z.re, z.im)?;
            }
            writeln!(out)?;
        }
    }
    writeln!(out, "[End]")
}

fn publish(dest: &Path, network: &Touchstone) -> Result<()> {
    let mut staged = crate::wave::raw::Destination::new(dest.to_owned())?;
    write_network(&mut staged.file, network)?;
    staged.file.flush()?;
    let file = staged.file.get_ref();
    source_text::check_data_size("projected Touchstone", file.metadata()?.len().try_into()?)?;
    file.sync_all()?;
    staged.commit()?;
    outcome::artifact(dest, dest, true)
}

#[expect(
    clippy::neg_cmp_op_on_partial_ord,
    reason = "NaN must fail the gain limit"
)]
fn audit(network: &Touchstone, workers: usize, cap: f64) -> Result<PassivityReport> {
    let mut report = audit_passivity(network, workers)?;
    // The engine counts strictly above unity. Grade both audits and projections
    // against their requested cap with the same relative allowance for SVD roundoff.
    const SIGMA_TOL: f64 = 1e-12;
    let limit = cap * (1. + SIGMA_TOL);
    report.violation_count = report
        .samples
        .iter()
        .filter(|s| !(s.max_sigma <= limit))
        .count();
    Ok(report)
}

pub(super) fn run(flags: &Flags) -> Result<()> {
    let mut table = Table::for_flags(flags)?;
    if outcome::json() && !table.json {
        return Err("--format csv conflicts with JSON or file output".into());
    }
    let workers = threads(flags)?;
    outcome::report().threads = Some(workers);
    let mode = flags["--passivity"].as_str();
    let out = match mode {
        "audit" => {
            for key in ["--touchstone", "--margin", "--max-delta"] {
                if flags.contains_key(key) {
                    return Err(format!("{key} requires --passivity project").into());
                }
            }
            None
        }
        "project" => Some(Path::new(
            flags
                .get("--touchstone")
                .ok_or("--passivity project requires --touchstone OUT.ts")?,
        )),
        _ => return Err("--passivity expects audit or project".into()),
    };
    let option = |key| flags.get(key).map(|s| number(key, s)).transpose();
    let margin = option("--margin")?.unwrap_or(0.);
    let budget = option("--max-delta")?.unwrap_or(f64::MAX);
    if !(0.0..1.0).contains(&margin) {
        return Err("--margin requires 0 <= X < 1".into());
    }
    if !budget.is_finite() || budget < 0. {
        return Err("--max-delta requires a finite nonnegative number".into());
    }
    let path = Path::new(
        flags
            .get("--netlist")
            .ok_or("--passivity requires a Touchstone file")?,
    );
    let input_ports = expected_ports(path)?;
    let output_ports = out.map(expected_ports).transpose()?.flatten();
    outcome::phase(Exit::Input);
    let canonical = source_text::canonicalize_input(path)
        .map_err(|e| outcome::input(format!("{}: {e}", path.display())))?;
    let text = source_text::read_input_text(&canonical, source_text::MAX_DATA_BYTES)?;
    let network = parse_touchstone(&text, input_ports)
        .map_err(|e| outcome::input(format!("{}: {e}", path.display())))?;
    drop(text);
    let ports = network.ports();
    if output_ports.is_some_and(|n| n != ports) {
        return Err(Exit::Usage.error(format!(
            "expected .ts or .s{ports}p output for {ports} ports"
        )));
    }
    let dest = out
        .map(|p| {
            passive_step::protect_input(p, &canonical, "--touchstone")?;
            crate::regular_output_path(p).map_err(outcome::output)
        })
        .transpose()?;
    outcome::phase(Exit::Exec);
    let input = audit(&network, workers, 1.)?;
    if let Some(dest) = dest {
        let cap = 1. - margin;
        let projection = enforce_passivity(&network, margin, budget, workers)?;
        let projected = audit(&projection.network, workers, cap)?;
        if projected.violation_count != 0 {
            return Err("projected Touchstone exceeds requested gain limit".into());
        }
        publish(&dest, &projection.network).map_err(outcome::output)?;
        outcome::field("frobenius_delta", projection.frobenius_delta.to_string());
        outcome::field("input_max_sigma", input.max_sigma.to_string());
        outcome::field("input_violation_count", input.violation_count.to_string());
        report(&mut table, &projected, Some(&input), cap)?;
    } else {
        report(&mut table, &input, None, 1.)?;
    }
    outcome::field("input", quoted(&path.to_string_lossy()));
    outcome::field("passivity", quoted(mode));
    outcome::field("ports", ports.to_string());
    outcome::phase(Exit::Output);
    table.write(crate::result_output()?)
}

fn report(
    table: &mut Table,
    data: &PassivityReport,
    original: Option<&PassivityReport>,
    cap: f64,
) -> Result<()> {
    let pass = data.violation_count == 0;
    let exit = if pass { Exit::Ok } else { Exit::Fail };
    let mut check = outcome::Check::new("Touchstone sampled gain", "passivity", exit);
    check.value = Some(data.max_sigma);
    check.max = Some(cap);
    let margin = cap - data.max_sigma;
    check.margin = Some(if pass { margin.max(0.) } else { margin });
    check.point = data
        .samples
        .iter()
        .position(|sample| sample.freq_hz == data.worst_freq_hz);
    outcome::check(check);
    outcome::field("max_sigma", data.max_sigma.to_string());
    outcome::field("worst_freq_hz", data.worst_freq_hz.to_string());
    outcome::field("violation_count", data.violation_count.to_string());
    outcome::field(
        "max_reciprocity_defect",
        data.max_reciprocity_defect.to_string(),
    );
    let columns = ["frequency_hz", "sigma_max", "reciprocity_defect"];
    table.columns(
        columns
            .into_iter()
            .chain(original.map(|_| "input_sigma_max"))
            .map(String::from),
    )?;
    for (i, sample) in data.samples.iter().enumerate() {
        let row = [sample.freq_hz, sample.max_sigma, sample.reciprocity_defect];
        table.numeric_row(
            row.into_iter()
                .chain(original.map(|r| r.samples[i].max_sigma))
                .map(Some),
        );
    }
    Ok(())
}
