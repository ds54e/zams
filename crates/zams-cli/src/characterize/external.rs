use super::{
    liberty,
    verify::{Probe, Timing},
    Result, Spec,
};
use std::fmt::Write;
use std::io::Write as _;
use std::{fs, process::Command};

// Check exactly the bytes to be published, including the IBIS basename.
// Never interpolate a caller path into Tcl.
pub fn validate(text: &str, ibis: bool, name: &str, strict: bool) -> Result<&'static str> {
    let stage = crate::Scratch::new()?;
    fs::write(stage.0.join(if ibis { name } else { "cell.lib" }), text)?;
    if !ibis {
        fs::write(
            stage.0.join("read.tcl"),
            "read_liberty cell.lib\nputs ZAMSCHAR_LOADED\nexit\n",
        )?;
    }
    let programs = if ibis {
        &["ibischk5"][..]
    } else {
        &["sta", "opensta"][..]
    };
    for &program in programs {
        let mut cmd = Command::new(program);
        cmd.current_dir(&stage.0);
        if ibis {
            cmd.arg(name);
        } else {
            cmd.env("HOME", &stage.0).args(["-exit", "read.tcl"]);
        }
        let output = match cmd.output() {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
            result => result?,
        };
        let log = format!(
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let diagnostic = log.lines().any(|line| {
            let line = line.to_ascii_lowercase();
            let line = line.trim();
            (line.contains("warning") || line.contains("error"))
                && !matches!(line, "errors : 0" | "warnings : 0" | "errors  : 0")
        });
        if !output.status.success()
            || diagnostic
            || !log.contains(if ibis {
                "File Passed"
            } else {
                "ZAMSCHAR_LOADED"
            })
        {
            return Err(format!("{program} rejected output\n{log}").into());
        }
        return Ok(program);
    }
    let missing = if ibis {
        "ibischk5"
    } else {
        "OpenSTA (sta or opensta)"
    };
    if strict {
        return Err(format!("required validator {missing} not found").into());
    }
    let _ = writeln!(
        std::io::stderr(),
        "char: {missing} unavailable, external validation skipped"
    );
    Ok("unavailable")
}

pub(super) fn finite(token: &str) -> Result<f64> {
    token
        .parse::<f64>()
        .ok()
        .filter(|n| n.is_finite())
        .ok_or_else(|| format!("invalid measurement {token}").into())
}

pub(super) fn run(stage: &crate::Scratch, tool: &str, args: &[&str]) -> Result<String> {
    // Some launchers already supply -no_init. Isolate the startup directory
    // instead of passing the option twice (which prints usage on 3.1).
    let output = Command::new(tool)
        .current_dir(&stage.0)
        .env("HOME", &stage.0)
        .args(args)
        .output()
        .map_err(|e| std::io::Error::new(e.kind(), format!("cannot run {tool}: {e}")))?;
    let log = format!(
        "{}\n{}",
        String::from_utf8(output.stdout)?,
        String::from_utf8(output.stderr)?
    );
    let diagnostics = log.lines().any(|line| {
        if tool == "ngspice" && line == "Warning: can't find the initialization file spinit." {
            return false;
        }
        let line = line.to_ascii_lowercase();
        line.contains("warning")
            || line.contains("error")
            || line.contains("fatal")
            || line
                .split_whitespace()
                .any(|word| matches!(word, "nan" | "-nan" | "inf" | "-inf"))
    });
    if !output.status.success() || diagnostics || (tool != "iverilog" && log.trim().is_empty()) {
        return Err(format!("{tool} rejected view ({})\n{log}", output.status).into());
    }
    Ok(log)
}

const SPEF: &str = r#"*SPEF "IEEE 1481-1998"
*DESIGN "top"
*DATE "today"
*VENDOR "zams"
*PROGRAM "zams"
*VERSION "1"
*DESIGN_FLOW "NAME_SCOPE LOCAL"
*DIVIDER /
*DELIMITER :
*BUS_DELIMITER [ ]
*T_UNIT 1 NS
*C_UNIT 1 PF
*R_UNIT 1 OHM
*L_UNIT 1 HENRY
"#;

pub(super) struct Sta {
    pub times: Vec<Timing>,
    pub caps: Vec<f64>,
}

pub(super) enum Mode {
    Rail,
    Consumption { ccs: bool, pi: bool },
}

// Use a separate instance for each condition. Propagated constants and
// parasitics then never leak from one measurement to the next.
pub(super) fn time_arcs(s: &Spec, lib: &str, probes: &[Probe], mode: Mode) -> Result<Sta> {
    let (calc, pi, need_slew) = match mode {
        Mode::Rail => ("dmp_ceff_elmore", false, true),
        Mode::Consumption { ccs: true, pi } => ("ccs_ceff", pi, false),
        Mode::Consumption { ccs: false, pi } => ("dmp_ceff_elmore", pi, false),
    };
    let stage = crate::Scratch::new()?;
    let c = s.cells[0];
    let mut ports = Vec::new();
    let mut instances = String::new();
    let mut spef = SPEF.to_owned();
    let mut tcl = format!(
        "set sta_report_default_digits 10
read_liberty cell.lib
read_verilog top.v
link_design top
report_lib_cell {}
set_delay_calculator {calc}\n",
        c.name
    );
    for (i, p) in probes.iter().enumerate() {
        let mut connections = Vec::new();
        for (j, pin) in c.pins.iter().enumerate() {
            ports.push(format!("input {pin}{i}"));
            connections.push(format!(".{pin}({pin}{i})"));
            if j == p.arc.pin {
                writeln!(
                    tcl,
                    "set_input_transition {} [get_ports {pin}{i}]",
                    p.slew * 1e9
                )?;
            } else {
                writeln!(
                    tcl,
                    "set_case_analysis {} [get_ports {pin}{i}]",
                    (p.arc.mask >> j) & 1
                )?;
            }
        }
        ports.push(format!("output y{i}"));
        writeln!(
            instances,
            "{} u{i}({},.y(y{i}));",
            c.name,
            connections.join(",")
        )?;
        let cap = p.load * 1e12;
        if pi {
            let load = p.pi_load(s);
            writeln!(
                spef,
                "*D_NET y{i} {cap}
*CONN
*I u{i}:y O
*P y{i} O
*CAP
1 u{i}:y {}
2 y{i} {}
*RES
1 u{i}:y y{i} {}
*END",
                load.near * 1e12,
                load.far * 1e12,
                load.ohms
            )?;
        } else {
            writeln!(tcl, "set_load {cap} [get_ports y{i}]")?;
        }
    }
    if pi {
        tcl.push_str("read_spef cell.spef\n");
    }
    for (i, p) in probes.iter().enumerate() {
        let pin = c.pins[p.arc.pin];
        writeln!(tcl,"report_checks -unconstrained -from {pin}{i} -{}_to y{i} -fields {{slew input_pin}} -digits 6 -no_line_splits",p.edge())?;
        // Consumption compares only sensitized path increments. report_dcalc
        // also lists inactive conditions and can crash with ccs_ceff on 3.1.
        if need_slew {
            writeln!(
                tcl,
                "report_dcalc -from u{i}/{pin} -to u{i}/y -digits 6 -max"
            )?;
        }
    }
    tcl.push_str("puts TIMING_COMPLETE\nexit\n");
    fs::write(stage.0.join("cell.lib"), lib)?;
    fs::write(stage.0.join("cell.spef"), spef)?;
    fs::write(
        stage.0.join("top.v"),
        format!("module top({});\n{instances}endmodule\n", ports.join(",")),
    )?;
    fs::write(stage.0.join("time.tcl"), tcl)?;
    let log = run(&stage, "sta", &["-exit", "time.tcl"])?;
    parse_sta(s, probes, &log, need_slew)
}

fn parse_sta(s: &Spec, probes: &[Probe], log: &str, need_slew: bool) -> Result<Sta> {
    let c = s.cells[0];
    let mut sections = log.split("Startpoint: ");
    let header = sections.next().unwrap();
    let mut caps = Vec::new();
    for pin in c.pins {
        let line = header
            .lines()
            .find(|line| line.split_whitespace().next() == Some(pin))
            .ok_or_else(|| format!("pin.name lib {} {pin}", c.name))?;
        let mut fields = line.split_whitespace().skip(1);
        if fields.next() != Some("input") {
            return Err(format!("pin.direction lib {} {pin}", c.name).into());
        }
        caps.push(finite(fields.next().ok_or("missing pin.cap")?)? * 1000.);
    }
    let output = header
        .lines()
        .find(|line| line.trim_start().starts_with("y "))
        .ok_or_else(|| format!("pin.name lib {} y", c.name))?;
    if !output.trim_start().starts_with("y output ") {
        return Err(format!("pin.direction lib {} y", c.name).into());
    }
    let normalize = |f: &str| f.replace(' ', "").replace('*', "&").replace('+', "|");
    if output.split_once("function=").map(|(_, f)| normalize(f)) != Some(normalize(c.function)) {
        return Err(format!("pin.function lib {} y: {output}", c.name).into());
    }
    let (_, arcs) = header
        .split_once("Timing arcs")
        .ok_or("missing OpenSTA arc list")?;
    let mut conditions = Vec::new();
    let mut pin = None;
    for line in arcs.lines().map(str::trim) {
        if let Some(name) = line.strip_suffix(" -> y") {
            pin = Some(name);
        } else if let Some(cond) = line.strip_prefix("when ") {
            conditions.push((pin.take(), normalize(cond)));
        } else if line.contains(" -> ") && pin.is_some() {
            conditions.push((pin.take(), String::new()));
        }
    }
    let mut expected = liberty::arcs(c)
        .into_iter()
        .map(|arc| {
            (
                Some(c.pins[arc.pin]),
                normalize(&liberty::when(c, arc.mask, Some(arc.pin))),
            )
        })
        .collect::<Vec<_>>();
    conditions.sort();
    expected.sort();
    if conditions != expected {
        return Err(format!("unequal STA arc sets {conditions:?} vs {expected:?}").into());
    }
    let mut times = Vec::new();
    for (i, p) in probes.iter().enumerate() {
        let pin = c.pins[p.arc.pin];
        let key = p.key(s);
        let section = sections
            .next()
            .ok_or_else(|| format!("missing STA arc {key}"))?;
        let edge = |rise| if rise { "^" } else { "v" };
        let input = edge(p.input_rise());
        let out = edge(p.rise);
        if !section.starts_with(&format!("{pin}{i} (input port)"))
            || !section.contains(&format!("Endpoint: y{i} (output port)"))
            || !section.contains(&format!("{input} u{i}/{pin} ({})", c.name))
        {
            return Err(format!("STA condition or edge mismatch {key}").into());
        }
        let suffix = format!("{out} u{i}/y ({})", c.name);
        let mut rows = section
            .lines()
            .filter_map(|line| line.trim_end().strip_suffix(&suffix));
        let row = rows
            .next()
            .ok_or_else(|| format!("missing STA timing {key}"))?;
        let values = row
            .split_whitespace()
            .map(finite)
            .collect::<Result<Vec<_>>>()?;
        let [slew, delay, _] = values[..] else {
            return Err(format!("invalid STA timing {key}").into());
        };
        if rows.next().is_some() {
            return Err(format!("duplicate STA arc report {key}").into());
        }
        // Vertex slew is the worst across conditions even with case
        // analysis. Select the dcalc edge by polarity and the sensitized
        // path delay. Refuse ambiguous matches instead of guessing.
        let slew = if need_slew {
            let arrow = format!("{pin} {input} -> y {out}");
            let mut selected = None;
            for block in section.split(".............................................") {
                if !block.lines().any(|l| l == arrow) {
                    continue;
                }
                let value = |prefix: &str| -> Result<f64> {
                    finite(
                        block
                            .lines()
                            .find_map(|l| l.strip_prefix(prefix))
                            .ok_or_else(|| format!("incomplete STA dcalc {key}"))?
                            .trim(),
                    )
                };
                let d = value("Delay = ")?;
                let tr = value("Slew = ")?;
                if (d - delay).abs() < 1.1e-6 && selected.replace(tr).is_some() {
                    return Err(format!("ambiguous STA dcalc {key}").into());
                }
            }
            selected.ok_or_else(|| format!("missing STA dcalc {key}"))?
        } else {
            slew
        };
        times.push(Timing {
            delay: delay * 1000.,
            slew: slew * 1000.,
        });
    }
    if times.is_empty()
        || sections.next().is_some()
        || log.lines().filter(|l| *l == "TIMING_COMPLETE").count() != 1
    {
        return Err("incomplete or duplicate OpenSTA reports".into());
    }
    Ok(Sta { times, caps })
}

// Edit the serialized, charge-checked vectors, preserving every other byte.
// The negative control edits cell delay only, leaving slew and current alone.
fn perturb(lib: &str, current: bool) -> Result<String> {
    let mut result = String::new();
    let mut reference = None;
    let mut inside = false;
    let mut table = false;
    let mut count = 0;
    for line in lib.split_inclusive('\n') {
        let field = line.trim_start();
        if field.starts_with("output_current_rise (") || field.starts_with("output_current_fall (")
        {
            inside = true;
        } else if field.starts_with("cell_rise (") || field.starts_with("cell_fall (") {
            inside = false;
            table = true;
        }
        if let Some(value) = field.strip_prefix("reference_time : ") {
            reference = Some(finite(value.trim().trim_end_matches(';'))?);
        }
        let time = field.starts_with("index_3 (");
        let change = if current {
            inside && (time || field.starts_with("values ("))
        } else {
            table
        };
        if line.contains("); }") {
            table = false;
        }
        if change {
            let (prefix, rest) = line.split_once('"').ok_or("missing perturbation row")?;
            let (row, suffix) = rest
                .split_once('"')
                .ok_or("unterminated perturbation row")?;
            write!(result, "{prefix}\"")?;
            for (i, value) in row.split(',').enumerate() {
                let x = finite(value.trim())?;
                let x = if time {
                    let t = reference.ok_or("missing reference time")?;
                    t + 0.9 * (x - t)
                } else if current {
                    x / 0.9
                } else {
                    x * 1.1
                };
                if i != 0 {
                    result.push_str(", ")
                }
                write!(result, "{x:.14e}")?;
            }
            write!(result, "\"{suffix}")?;
            count += 1;
        } else {
            result.push_str(line);
        }
    }
    if count == 0 {
        return Err("no perturbable timing data".into());
    }
    Ok(result)
}

pub(super) fn consumption(
    s: &Spec,
    lib: &str,
    probes: &[Probe],
    pi_reference: Option<&[Timing]>,
) -> Result<(&'static str, String)> {
    let edit = perturb(lib, true)?;
    let table = perturb(lib, false)?;
    let pi = pi_reference.is_some();
    let measure = |text: &str, ccs| time_arcs(s, text, probes, Mode::Consumption { ccs, pi });
    let base_run = measure(lib, true)?;
    let current_run = measure(&edit, true)?;
    let control_run = measure(lib, false)?;
    let untouched = measure(&edit, false)?;
    let table_run = measure(&table, false)?;
    let mut evidence = Vec::new();
    let mut status = "CONSUMED";
    for (i, p) in probes.iter().enumerate() {
        let base = base_run.times[i].delay;
        let moved = current_run.times[i].delay;
        let control = control_run.times[i].delay;
        let unchanged = untouched.times[i].delay;
        let changed = table_run.times[i].delay;
        let key = p.key(s);
        if control != unchanged || (changed - control).abs() < 0.001 {
            return Err(format!("invalid CCS perturbation controls {key}").into());
        }
        let verdict = if moved == base {
            status = "FALLBACK_NLDM";
            "FALLBACK_NLDM"
        } else if let Some(reference) =
            pi_reference.filter(|_| (0.85..0.95).contains(&(moved / base)))
        {
            let expected = reference[i].delay;
            if (base - expected).abs() > 0.01 * expected.abs() {
                return Err(format!("delay spice/ccs {key} {expected} vs {base}").into());
            }
            "CONSUMED"
        } else {
            return Err(format!("unexpected CCS response {key} {base} -> {moved}").into());
        };
        let network = if let Some(reference) = pi_reference {
            let load = p.pi_load(s);
            format!(
                r#""r_ohm":{},"near_ff":{},"far_ff":{},"spice_ps":{},"#,
                load.ohms,
                load.near * 1e15,
                load.far * 1e15,
                reference[i].delay
            )
        } else {
            String::new()
        };
        evidence.push(format!(r#"{{"key":"{key}","ccs":"{verdict}",{network}"base_ps":{base},"current_edit_ps":{moved},"dmp_ps":{control},"dmp_current_edit_ps":{unchanged},"dmp_table_edit_ps":{changed}}}"#));
    }
    let report = format!(r#"{{"ccs":"{status}","probes":[{}]}}"#, evidence.join(","));
    Ok((status, report))
}
