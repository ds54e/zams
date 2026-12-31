use super::{
    liberty,
    verify::{Probe, Timing},
    Result, Spec,
};
use std::fmt::Write;
use std::fs;
use std::io::Write as _;

const STA_VERSION: &str = "3.1.0";

// PATH lookup can report EACCES instead of ENOENT when a directory
// could not be searched and no later entry supplied the program.
fn unavailable(error: &std::io::Error) -> bool {
    use std::io::ErrorKind;
    matches!(
        error.kind(),
        ErrorKind::NotFound | ErrorKind::PermissionDenied
    )
}

fn sta_version(stage: &crate::Scratch, program: &str) -> std::io::Result<bool> {
    let v = crate::env_compat::child_command(program)
        .current_dir(&stage.0)
        .env("HOME", &stage.0)
        .arg("-version")
        .output()?;
    Ok(v.status.success()
        && String::from_utf8_lossy(&v.stdout).trim() == STA_VERSION
        && v.stderr.is_empty())
}

// View verification invokes sta by name, including on replay. Check that
// exact executable before giving it a library or running a calculator.
pub(super) fn require_sta() -> Result<()> {
    if !sta_version(&crate::Scratch::new()?, "sta")? {
        return Err(
            format!("sta rejected: CCS receiver ERROR, required OpenSTA {STA_VERSION}").into(),
        );
    }
    Ok(())
}

// Check exactly the bytes to be published, including the IBIS basename.
// Never interpolate a caller path into Tcl.
pub fn validate(text: &str, ibis: bool, name: &str, strict: bool) -> Result<&'static str> {
    let stage = crate::Scratch::new()?;
    fs::write(stage.0.join(if ibis { name } else { "cell.lib" }), text)?;
    if !ibis {
        fs::write(
            stage.0.join("read.tcl"),
            "read_liberty cell.lib\nputs \"ZAMSCHAR_LOADED [get_name [get_libs *]] [llength [get_lib_cells */*]]\"\nexit\n",
        )?;
    }
    let programs = if ibis {
        &["ibischk5"][..]
    } else {
        &["sta", "opensta"][..]
    };
    for &program in programs {
        if !ibis {
            match sta_version(&stage, program) {
                Err(e) if unavailable(&e) => continue,
                Ok(true) => {}
                _ => {
                    return Err(
                        crate::Exit::Inconclusive.error("required validator must be OpenSTA 3.1.0")
                    )
                }
            }
        }
        let mut cmd = crate::env_compat::child_command(program);
        cmd.current_dir(&stage.0);
        if ibis {
            cmd.arg(name);
        } else {
            cmd.env("HOME", &stage.0).args(["-exit", "read.tcl"]);
        }
        let output = match cmd.output() {
            Err(e) if unavailable(&e) => continue,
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
            || if ibis {
                !log.contains("File Passed")
            } else {
                let expected = format!("ZAMSCHAR_LOADED zams {}", text.matches("  cell (").count());
                !log.lines().any(|line| line == expected)
            }
        {
            return Err(crate::Exit::Exec.error(format!("{program} rejected output\n{log}")));
        }
        return Ok(program);
    }
    let missing = if ibis {
        "ibischk5"
    } else {
        "OpenSTA (sta or opensta)"
    };
    if strict {
        return Err(
            crate::Exit::Inconclusive.error(format!("required validator {missing} not found"))
        );
    }
    let _ = writeln!(
        std::io::stderr(),
        "char: {missing} unavailable, NOT_CHECKED"
    );
    Ok("NOT_CHECKED")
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
    let output = crate::env_compat::child_command(tool)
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

// OpenSTA capability probe. User grids can be narrower than the required
// receiver fraction (even the minimum near C may exceed 70% of max load).
// Use a reproducible pair of characterized inverters for the tool test and
// check the submitted nominal view's own receiver charges separately.
pub(super) mod receiver {
    use super::{
        finite, fs, interpolate, liberty, perturb, run, Probe, Result, Spec, Timing, SPEF,
        STA_VERSION,
    };
    use crate::characterize::{
        engine::{self, Fixture},
        oracle,
    };
    use crate::Scratch;
    use std::fmt::Write;
    use zams_solve::Source;

    const INV: &str = "* CCS receiver
.model n nmos level=1 vto=0.32 kp=200u tox=5n cgso=0.7n
.model p pmos level=1 vto=-0.32 kp=200u tox=5n cgso=0.7n
.subckt inv a y vdd
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=1u l=0.1u
.ends
";
    const NEAR_FF: f64 = 4.;
    const FAR_FF: f64 = 1.;
    const OHMS: f64 = 125.;
    const SLEW_PS: f64 = 60.;
    const LOAD_FF: f64 = 32.;
    const RESOLUTION_PS: f64 = 0.0001; // seven decimal places in ns
    const TABLES: [&str; 4] = [
        "receiver_capacitance1_rise",
        "receiver_capacitance1_fall",
        "receiver_capacitance2_rise",
        "receiver_capacitance2_fall",
    ];
    // Arrival from the driver input and local slew at near, far and output.
    type Path = [Timing; 3];
    type Edges = [Path; 2]; // rising, falling at the receiver input

    fn fixture(stage: &Scratch, threads: usize) -> Result<Spec> {
        fs::write(
            stage.0.join("inv.sp"),
            format!("{INV}x1 a y vdd inv\n.end\n"),
        )?;
        let mut spec = Spec::parse(
            r#"cell="INV"
netlist="inv.sp"
slews_ps=[15,25,55,65]
loads_ff=[3,7,9,30,34]
max_step_ps=0.125
settle_ps=400"#,
            &stage.0.join("inv.toml"),
            false,
        )?;
        spec.threads = threads;
        fs::write(
            stage.0.join("top.v"),
            "module top(input a, output y);
wire link;
INV u_drv(.a(a),.y(link));
RX u_rx(.a(link),.y(y));
endmodule\n",
        )?;
        // SPEF carries only wire C. OpenSTA must add the real pin once.
        fs::write(
            stage.0.join("link.spef"),
            format!(
                "{SPEF}*D_NET link {}
*CONN
*I u_drv:y O
*I u_rx:a I
*CAP
1 u_drv:y {}
2 u_rx:a {}
*RES
1 u_drv:y u_rx:a {OHMS}
*END\n",
                (NEAR_FF + FAR_FF) * 1e-3,
                NEAR_FF * 1e-3,
                FAR_FF * 1e-3
            ),
        )?;
        Ok(spec)
    }

    fn spice(stage: &Scratch, spec: &Spec) -> Result<Edges> {
        let mut chain = spec.clone();
        let deck = stage.0.join("chain.sp");
        fs::write(
            &deck,
            format!(
                "{INV}xdrv a near vdd inv
cn near 0 {NEAR_FF}f
rw near far {OHMS}
cf far 0 {FAR_FF}f
xrx far y vdd inv
.end\n"
            ),
        )?;
        chain.deck = Some(deck);
        let ramp = spec.ramp(SLEW_PS * 1e-12);
        let window = engine::Window::ramp(spec, ramp, 0);
        let (paths, _) = engine::sweep(&chain, spec.cells[0], &[true, false], |b, &rise| {
            let inputs = [Source::Pwl(b.edge(ramp, ramp, 1., !rise))];
            let circuit = b.circuit(1., &inputs, Fixture::Load(LOAD_FF * 1e-15))?;
            let mut sim = b.simulator(circuit, window.step)?;
            let nodes = ["near", "far", "y"].map(|name| sim.circuit.node(name).unwrap());
            let mut waves = nodes.map(|node| vec![(sim.time, sim.voltage(node))]);
            while sim.time < window.stop {
                let (step, _) = sim.step(window.stop)?;
                sim.recycle_step(step);
                for (wave, node) in waves.iter_mut().zip(nodes) {
                    wave.push((sim.time, sim.voltage(node)));
                }
            }
            sim.finish_transient()?;
            let timing = |i: usize, up| -> Result<Timing> {
                let at =
                    |v| oracle::crossing(&waves[i], v, up).ok_or("missing receiver SPICE crossing");
                Ok(Timing {
                    delay: (at(0.5)? - ramp) * 1e12,
                    slew: (at(spec.hi)? - at(spec.lo)?).abs() / spec.derate * 1e12,
                })
            };
            Ok([timing(0, rise)?, timing(1, rise)?, timing(2, !rise)?])
        })?;
        paths
            .try_into()
            .map_err(|_| "missing receiver SPICE path".into())
    }

    // Only the generated timing group syntax is accepted. A missing,
    // duplicated or empty edit target cannot establish non-consumption.
    fn table<'a>(s: &Spec, block: &'a str, name: &str) -> Result<(&'a str, Vec<f64>)> {
        let prefix = format!("{name} (delay) {{ values (");
        let mut parts = block.split(&prefix);
        parts.next();
        let raw = parts
            .next()
            .and_then(|b| b.split_once("); }"))
            .ok_or_else(|| format!("missing {name}"))?
            .0;
        let mut values = Vec::new();
        for row in raw.split(", \\\n          ") {
            let row = row
                .strip_prefix('"')
                .and_then(|r| r.strip_suffix('"'))
                .ok_or("invalid receiver row")?;
            let start = values.len();
            for token in row.split(',') {
                values.push(finite(token.trim())?);
            }
            if values.len() - start != s.loads.len() {
                return Err(format!("invalid {name} column count").into());
            }
        }
        if parts.next().is_some()
            || values.len() != s.slews.len() * s.loads.len()
            || values.iter().any(|&v| v < 0.)
        {
            return Err(format!("invalid or duplicate {name}").into());
        }
        Ok((raw, values))
    }

    fn edit(s: &Spec, rx: &str, name: &str) -> Result<(String, Vec<f64>)> {
        let (raw, values) = table(s, rx, name)?;
        if values.iter().any(|&v| v <= 0.) {
            return Err(format!("inactive {name}").into());
        }
        let mut replacement = String::new();
        liberty::table(
            &mut replacement,
            name,
            "delay",
            s.loads.len(),
            values.iter().map(|x| x * 1.2),
        );
        let target = format!("{name} (delay) {{ values ({raw}); }}");
        let changed = rx.replacen(&target, replacement.trim(), 1);
        if changed == rx {
            return Err(format!("unchanged {name}").into());
        }
        Ok((changed, values))
    }

    fn percent(value: f64, reference: f64) -> Result<f64> {
        if !value.is_finite() || !reference.is_finite() || reference <= 0. {
            return Err("invalid CCS receiver measurement".into());
        }
        Ok((value - reference).abs() / reference * 100.)
    }

    // Match each serialized C1/C2 entry to a fresh half-step SPICE solve.
    // Probe order is output polarity; the Liberty suffix is input polarity.
    fn verify_view(s: &Spec, lib: &str, grid: &[Probe]) -> Result<String> {
        let caps = liberty::receiver_caps(s, grid)?;
        let size = s.slews.len() * s.loads.len();
        let mut groups = lib.split("      timing () { ").skip(1);
        let mut worst = [0_f64; 4];
        for (arc, points) in grid.chunks_exact(2 * size).enumerate() {
            let block = groups.next().ok_or("missing receiver arc")?;
            for (edge, probes) in points.chunks_exact(size).enumerate() {
                let offset = (arc * 2 + edge) * size;
                let polarity = usize::from(!probes[0].input_rise());
                for (half, i) in [polarity, polarity + 2].into_iter().enumerate() {
                    let name = TABLES[i];
                    let (_, values) = table(s, block, name)?;
                    for (j, value) in values.iter().enumerate() {
                        let reference = caps[offset + j][half] * 1e12;
                        if *value == 0. && reference == 0. {
                            continue;
                        }
                        let error = percent(*value, reference)?;
                        if error > 2. {
                            return Err(format!(
                                "{name} SPICE mismatch {}: {error}%",
                                probes[j].key(s)
                            )
                            .into());
                        }
                        worst[i] = worst[i].max(error);
                    }
                }
            }
        }
        if grid.is_empty() || !grid.len().is_multiple_of(2 * size) || groups.next().is_some() {
            return Err("unequal receiver arc sets".into());
        }
        let errors = TABLES
            .iter()
            .zip(worst)
            .map(|(name, max)| format!(r#""{name}":{max}"#))
            .collect::<Vec<_>>();
        Ok(format!(
            r#"{{"cell":"{}","rail_v":{},"samples":{},"max_error_pct":{{{}}}}}"#,
            s.cells[0].name,
            s.rails[0],
            caps.len() * 2,
            errors.join(",")
        ))
    }

    fn measure(stage: &Scratch, driver: &str, rx: &str, pin_ff: f64, ccs: bool) -> Result<Edges> {
        let calc = if ccs { "ccs_ceff" } else { "dmp_ceff_elmore" };
        fs::write(stage.0.join("pair.lib"), format!("{driver}{rx}"))?;
        let mut tcl = format!(
            "read_liberty pair.lib
read_verilog top.v
link_design top
set_delay_calculator {calc}
set_input_transition {} [get_ports a]
set_load {} [get_ports y]
read_spef link.spef
report_net -digits 9 link\n",
            SLEW_PS * 1e-3,
            LOAD_FF * 1e-3
        );
        for edge in ["rise", "fall"] {
            writeln!(tcl, "report_checks -unconstrained -from a -{edge}_through u_rx/a -to y -fields {{slew input_pin}} -digits 7 -no_line_splits")?;
        }
        tcl.push_str("puts RECEIVER_COMPLETE\nexit\n");
        fs::write(stage.0.join("receiver.tcl"), tcl)?;
        let log = run(stage, "sta", &["-exit", "receiver.tcl"])?;
        parse(&log, pin_ff)
    }

    fn parse(log: &str, pin_ff: f64) -> Result<Edges> {
        let mut sections = log.split("Startpoint: ");
        let header = sections.next().unwrap();
        let cap = |prefix| -> Result<f64> {
            let value = header
                .lines()
                .find_map(|line| line.trim().strip_prefix(prefix))
                .ok_or("missing receiver net capacitance")?;
            Ok(finite(value)? * 1000.)
        };
        let pin = cap("Pin capacitance: ")?;
        let wire = cap("Wire capacitance: ")?;
        let total = cap("Total capacitance: ")?;
        if (pin - pin_ff).abs() > 2e-6
            || (wire - NEAR_FF - FAR_FF).abs() > 2e-6
            || (total - pin - wire).abs() > 2e-6
            || pin < 0.30 * total
        {
            return Err("wrong SPEF or receiver load fraction below 30%".into());
        }

        let mut path = |input, edge| -> Result<Path> {
            let section = sections.next().ok_or("missing STA receiver path")?;
            if !section.starts_with("a (input port)\nEndpoint: y (output port)\n") {
                return Err("wrong STA receiver endpoints".into());
            }
            let mut rows = section
                .lines()
                .filter(|l| l.contains(" u_drv/") || l.contains(" u_rx/"));
            let mut arrival = 0.;
            let mut read = |suffix: &str| -> Result<Timing> {
                let row = rows
                    .next()
                    .and_then(|line| line.trim_end().strip_suffix(suffix))
                    .ok_or_else(|| format!("missing or out-of-order STA receiver pin {suffix}"))?;
                let mut fields = row.split_whitespace();
                let mut next = || -> Result<f64> {
                    let token = fields.next().ok_or("short receiver report row")?;
                    if !token
                        .split_once('.')
                        .is_some_and(|(_, digits)| digits.len() == 7)
                    {
                        return Err("insufficient STA receiver resolution".into());
                    }
                    Ok(finite(token)? * 1000.)
                };
                // The second column is just the increment on this row. At
                // u_rx/a we need the third (driver plus interconnect delay).
                let (slew, increment, delay) = (next()?, next()?, next()?);
                if fields.next().is_some()
                    || slew <= 0.
                    || (arrival + increment - delay).abs() > 2. * RESOLUTION_PS
                {
                    return Err(format!("invalid STA receiver timing {suffix}").into());
                }
                arrival = delay;
                Ok(Timing { delay, slew })
            };
            let start = read(&format!("{input} u_drv/a (INV)"))?;
            let near = read(&format!("{edge} u_drv/y (INV)"))?;
            let far = read(&format!("{edge} u_rx/a (RX)"))?;
            let end = read(&format!("{input} u_rx/y (RX)"))?;
            if start.delay != 0.
                || (start.slew - SLEW_PS).abs() > RESOLUTION_PS
                || near.delay <= 0.
                || far.delay <= near.delay
                || end.delay <= far.delay
                || rows.next().is_some()
            {
                return Err("invalid or duplicate STA receiver path".into());
            }
            Ok([near, far, end])
        };
        let edges = [path("v", "^")?, path("^", "v")?];
        if sections.next().is_some()
            || log.lines().filter(|&l| l == "RECEIVER_COMPLETE").count() != 1
        {
            return Err("incomplete or duplicate STA receiver reports".into());
        }
        Ok(edges)
    }

    #[derive(Debug, PartialEq, Clone, Copy)]
    enum Verdict {
        Consumed,
        NotConsumed,
        Error,
    }

    impl Verdict {
        fn status(self) -> &'static str {
            match self {
                Self::Consumed => "CONSUMED",
                Self::NotConsumed => "NOT_CONSUMED",
                Self::Error => "ERROR",
            }
        }
    }

    // Subtract in integer report units: 10 ticks is exactly 1 fs, even
    // when the two printed decimals round in opposite directions in f64.
    fn delta(before: Timing, after: Timing) -> Timing {
        let diff = |a: f64, b: f64| ((b - a) / RESOLUTION_PS).round() * RESOLUTION_PS;
        Timing {
            delay: diff(before.delay, after.delay),
            slew: diff(before.slew, after.slew),
        }
    }

    fn classify(
        base: &Edges,
        edited: &Edges,
        dmp: &Edges,
        control: &Edges,
        edge: usize,
    ) -> Verdict {
        if dmp != control || base[1 - edge] != edited[1 - edge] {
            return Verdict::Error;
        }
        if base == edited {
            return Verdict::NotConsumed;
        }
        let change = delta(base[edge][1], edited[edge][1]);
        // Strictly above 1 fs, inclusive at three report quanta.
        let minimum_ps = 0.001_f64.next_up().max(3. * RESOLUTION_PS);
        if change.delay >= minimum_ps
            && change.slew >= minimum_ps
            && base[edge]
                .iter()
                .zip(edited[edge])
                .all(|(a, b)| b.delay >= a.delay && b.slew >= a.slew)
        {
            Verdict::Consumed
        } else {
            Verdict::Error
        }
    }

    fn timing(t: Timing) -> String {
        format!(r#"{{"delay":{},"slew":{}}}"#, t.delay, t.slew)
    }

    fn baseline(ccs: &Edges, dmp: &Edges, spice: &Edges, positive: &Edges) -> Result<String> {
        let mut reports = Vec::new();
        for (i, edge) in ["rise", "fall"].iter().enumerate() {
            // A flat C1/C2 result is only informative on an active CCS path.
            let ratio = positive[i][0].delay / ccs[i][0].delay;
            if !(0.85..0.95).contains(&ratio) {
                return Err(format!("inactive CCS driver on receiver path {edge}").into());
            }
            for (j, pin) in ["u_drv/y", "u_rx/a", "u_rx/y"].iter().enumerate() {
                let (a, b) = (ccs[i][j], spice[i][j]);
                let delay = percent(a.delay, b.delay)?;
                let slew = percent(a.slew, b.slew)?;
                if delay > 1. || slew > 2. {
                    return Err(format!(
                        "receiver {edge} {pin} SPICE error: delay {delay}%, slew {slew}%"
                    )
                    .into());
                }
                reports.push(format!(r#"{{"edge":"{edge}","pin":"{pin}","ccs_ceff_ps":{},"spice_ps":{},"dmp_ceff_elmore_ps":{},"current_edit_ps":{},"delay_error_pct":{delay},"slew_error_pct":{slew}}}"#,
                    timing(a),timing(b),timing(dmp[i][j]),timing(positive[i][j])));
            }
        }
        Ok(reports.join(","))
    }

    fn qualify(stage: &Scratch, s: &Spec, view: &str) -> Result<(&'static str, String)> {
        let lib = liberty::generate(s)?.text;
        let (_, cell) = lib.split_once("  cell (INV)").ok_or("missing INV")?;
        let rx = format!("  cell (RX){cell}");
        let driver = lib.strip_suffix("}\n").ok_or("unterminated library")?;
        let pin_ff = finite(
            cell.split_once("capacitance : ")
                .and_then(|(_, v)| v.split_once(';'))
                .ok_or("missing receiver scalar cap")?
                .0,
        )? * 1000.;
        let run_pair = |drv: &str, receiver: &str| -> Result<_> {
            Ok((
                measure(stage, drv, receiver, pin_ff, true)?,
                measure(stage, drv, receiver, pin_ff, false)?,
            ))
        };
        let (base, dmp) = run_pair(driver, &rx)?;
        // Establish that the observed floor is just report quantization.
        // A non-reproducible path cannot demonstrate an exact zero shift.
        if run_pair(driver, &rx)? != (base, dmp) {
            return Err("unstable receiver baseline".into());
        }
        let (positive, unchanged) = run_pair(&perturb(driver, true)?, &rx)?;
        if unchanged != dmp {
            return Err("DMP moved on receiver path driver control".into());
        }
        let baseline = baseline(&base, &dmp, &spice(stage, s)?, &positive)?;

        // Independently integrate Q/(VDD/2) at the measured input slews and
        // actual output load. These are held-out points in both dimensions.
        let probes = [0, 1].map(|i| Probe {
            arc: liberty::arcs(s.cells[0])[0],
            rise: i == 1, // RX inverts the link transition
            slew: base[i][1].slew * 1e-12,
            load: LOAD_FF * 1e-15,
            grid: false,
        });
        let caps = liberty::receiver_caps(s, &probes)?;
        let mut edits = Vec::new();
        let mut status = None;
        for (i, name) in TABLES.iter().enumerate() {
            let edge = i % 2;
            let p = probes[edge];
            let (edited, values) = edit(s, &rx, name)?;
            if !(s.slews[0]..=s.slews[s.slews.len() - 1]).contains(&p.slew) {
                return Err("receiver slew outside CCS grid".into());
            }
            let table_ff = interpolate(&s.slews, p.slew, |r| {
                interpolate(&s.loads, p.load, |c| values[r * s.loads.len() + c])
            }) * 1e3;
            let spice_ff = caps[edge][i / 2] * 1e15;
            let error = percent(table_ff, spice_ff)?;
            if error > 2. {
                return Err(format!("{name} receiver SPICE charge error {error}%").into());
            }
            let (ccs, control) = run_pair(driver, &edited)?;
            let shift = delta(base[edge][1], ccs[edge][1]);
            let negative = delta(dmp[edge][1], control[edge][1]);
            let verdict = classify(&base, &ccs, &dmp, &control, edge);
            if verdict == Verdict::Error || status.is_some_and(|v| v != verdict) {
                return Err(format!(
                    "receiver {name} inconsistent response: CCS {shift:?}, DMP {negative:?}"
                )
                .into());
            }
            status = Some(verdict);
            edits.push(format!(r#"{{"table":"{name}","receiver_edit_ps":{},"dmp_receiver_edit_ps":{},"table_ff":{table_ff},"spice_ff":{spice_ff},"cap_error_pct":{error}}}"#,
                timing(shift),timing(negative)));
        }
        let verdict = status.ok_or("no receiver edits")?;
        Ok((
            verdict.status(),
            report(verdict, pin_ff, &baseline, &edits.join(","), view),
        ))
    }

    fn report(verdict: Verdict, pin_ff: f64, baseline: &str, edits: &str, view: &str) -> String {
        let status = verdict.status();
        let fraction = pin_ff / (pin_ff + NEAR_FF + FAR_FF);
        format!(
            r#"{{"status":"{status}","opensta":"{STA_VERSION}","fixture":"INV-INV","pin":"u_rx/a","input_slew_ps":{SLEW_PS},"output_load_ff":{LOAD_FF},"r_ohm":{OHMS},"near_ff":{NEAR_FF},"far_ff":{FAR_FF},"pin_ff":{pin_ff},"receiver_fraction":{fraction},"noise_floor_ps":{RESOLUTION_PS},"edit_pct":20,"baseline":[{baseline}],"perturbations":[{edits}],"view_spice":{view}}}"#
        )
    }

    pub(in crate::characterize) fn check(
        spec: &Spec,
        lib: &str,
        grid: &[Probe],
    ) -> Result<(&'static str, String)> {
        let stage = Scratch::new()?;
        let s = fixture(&stage, spec.threads)?;
        verify_view(spec, lib, grid)
            .and_then(|view| qualify(&stage, &s, &view))
            .map_err(|e| format!("CCS receiver {}: {e}", Verdict::Error.status()).into())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        const BASE: Edges = [[Timing {
            delay: 10.,
            slew: 20.,
        }; 3]; 2];

        #[cfg(unix)]
        #[test]
        fn receiver_requires_clean_opensta_310_version() -> Result<()> {
            use std::os::unix::fs::PermissionsExt;
            let stage = Scratch::new()?;
            let exe = stage.0.join("sta");
            let program = exe.to_str().unwrap();
            assert!(super::super::sta_version(&stage, program).is_err());
            for (script, valid) in [
                ("echo 3.1.1", false),
                ("echo 3.1.0; exit 1", false),
                ("echo 3.1.0; echo Warning >&2", false),
                ("echo 3.1.0", true),
            ] {
                fs::write(
                    &exe,
                    format!("#!/bin/sh\n[ \"$1\" = -version ] || exit 1\n{script}\n"),
                )?;
                fs::set_permissions(&exe, fs::Permissions::from_mode(0o755))?;
                assert_eq!(super::super::sta_version(&stage, program)?, valid);
            }
            Ok(())
        }

        #[test]
        fn dmp_movement_is_an_error_even_when_ccs_moves() {
            let mut edited = BASE;
            edited[0][1].delay += 0.1;
            edited[0][1].slew += 0.02;
            assert_eq!(classify(&BASE, &edited, &BASE, &BASE, 0), Verdict::Consumed);
            let mut control = BASE;
            control[0][1].slew += RESOLUTION_PS;
            for ccs in [BASE, edited] {
                assert_eq!(classify(&BASE, &ccs, &BASE, &control, 0), Verdict::Error);
            }
            control = BASE;
            control[1][0].delay -= RESOLUTION_PS;
            assert_eq!(classify(&BASE, &edited, &BASE, &control, 0), Verdict::Error);
        }

        #[test]
        fn receiver_rejects_wrong_polarity_sign_and_one_fs() {
            for change in [-0.01, 0.0001, 0.001, 0.0011] {
                let mut edited = BASE;
                edited[0][1].delay += change;
                edited[0][1].slew += 0.1;
                let expected = if change > 0.001 {
                    Verdict::Consumed
                } else {
                    Verdict::Error
                };
                assert_eq!(classify(&BASE, &edited, &BASE, &BASE, 0), expected);
                assert_eq!(classify(&BASE, &edited, &BASE, &BASE, 1), Verdict::Error);
            }
        }

        #[test]
        fn flat_receiver_is_never_serialized_as_pass() {
            let verdict = classify(&BASE, &BASE, &BASE, &BASE, 0);
            let evidence = report(verdict, 2.5, "", "", "{}");
            assert!(evidence.contains(r#""status":"NOT_CONSUMED""#));
            assert!(!evidence.contains("PASS"));
        }

        #[test]
        fn receiver_requires_active_driver_and_both_spice_bounds() {
            let mut positive = BASE;
            for path in &mut positive {
                path[0].delay *= 0.9;
            }
            assert!(baseline(&BASE, &BASE, &BASE, &BASE).is_err());
            assert!(baseline(&BASE, &BASE, &BASE, &positive).is_ok());
            let mut ccs = BASE;
            ccs[1][1].delay *= 1.011;
            assert!(baseline(&ccs, &BASE, &BASE, &positive).is_err());
            ccs = BASE;
            ccs[0][2].slew *= 0.979;
            assert!(baseline(&ccs, &BASE, &BASE, &positive).is_err());
        }

        #[test]
        fn only_selected_receiver_table_changes_by_twenty_percent() -> Result<()> {
            let stage = Scratch::new()?;
            let s = fixture(&stage, 1)?;
            let mut rx = String::from("      capacitance : 0.0025;\n");
            let size = s.slews.len() * s.loads.len();
            for name in TABLES.into_iter().chain(["cell_rise", "fall_transition"]) {
                liberty::table(
                    &mut rx,
                    name,
                    "delay",
                    s.loads.len(),
                    (1..=size).map(|i| i as f64 * 1e-4),
                );
            }
            rx.push_str("        output_current_rise () { vector (ccs) { values (\"1, 2\"); } }\n");
            for name in TABLES {
                let (edited, _) = edit(&s, &rx, name)?;
                let (old, before) = table(&s, &rx, name)?;
                let (new, after) = table(&s, &edited, name)?;
                // Other tables deliberately contain the very same values.
                assert_eq!(edited.replacen(new, old, 1), rx);
                for (a, b) in before.iter().zip(after) {
                    assert!((b / a - 1.2).abs() < 1e-12);
                }
                assert!(edit(&s, &rx.repeat(2), name).is_err());
                assert!(edit(&s, "", name).is_err());
            }
            Ok(())
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct Context {
    slew: f64,
    load: f64,
    arrival: f64,
    pub required: Option<f64>,
}
impl Context {
    pub fn parse(src: &str, s: &Spec) -> Result<Self> {
        let mut j = zams_cli::cosim_config::reader::Json::new(src, "STA context");
        let (mut slew, mut load, mut arrival, mut required) = (None, None, None, None);
        j.object(|key, j| {
            let dest = match key {
                "slew_ps" => &mut slew,
                "load_ff" => &mut load,
                "arrival_ps" => &mut arrival,
                "required_ps" => &mut required,
                _ => return Err(format!("unknown context field {key}").into()),
            };
            *dest = Some(j.finite()?);
            Ok(())
        })?;
        let slew = slew.ok_or("missing slew_ps")? * 1e-12;
        let load = load.ok_or("missing load_ff")? * 1e-15;
        let outside = |axis: &[f64], x| axis.iter().all(|&v| v > x) || axis.iter().all(|&v| v < x);
        if !j.rest().is_empty()
            || outside(&s.slews, slew)
            || outside(&s.loads, load)
            || s.mac.as_ref().is_none_or(|m| m.arcs.is_empty())
        {
            return Err("invalid or out-of-range STA context".into());
        }
        Ok(Self {
            slew,
            load,
            arrival: arrival.ok_or("missing arrival_ps")?,
            required,
        })
    }
}

fn interpolate(axis: &[f64], x: f64, f: impl Fn(usize) -> f64) -> f64 {
    let b = axis.partition_point(|&v| v < x);
    if b == 0 || x == axis[b] {
        return f(b);
    }
    let a = b - 1;
    f(a) + (x - axis[a]) / (axis[b] - axis[a]) * (f(b) - f(a))
}

fn instance_power(log: &str) -> Result<(f64, f64)> {
    let power_row = log
        .lines()
        .find(|l| l.ends_with(" u"))
        .ok_or("missing STA power")?;
    let values = power_row
        .split_whitespace()
        .take(4)
        .map(finite)
        .collect::<Result<Vec<_>>>()?;
    if values.len() != 4 {
        return Err("short STA power row".into());
    }
    let (power, leakage) = (values[0], values[2]);
    Ok((power, leakage))
}

fn sta_point(stage: &crate::Scratch, tool: &str, mut tcl: String) -> Result<String> {
    tcl.push_str("report_power -instances u -digits 12\nputs ROUNDTRIP_COMPLETE\nexit\n");
    fs::write(stage.0.join("point.tcl"), tcl)?;
    let log = run(stage, tool, &["-exit", "point.tcl"])?;
    if !log.lines().any(|l| l == "ROUNDTRIP_COMPLETE") {
        return Err("STA roundtrip incomplete".into());
    }
    Ok(log)
}

pub(super) fn recompute(
    s: &Spec,
    m: &super::macro_cell::MacroSpec,
    report: &mut super::Report,
    tool: &str,
    context: Option<Context>,
) -> Result<()> {
    let point = context.unwrap_or(Context {
        slew: s.slews[0],
        load: s.loads[0],
        arrival: 0.,
        required: None,
    });
    let stage = crate::Scratch::new()?;
    fs::write(stage.0.join("cell.lib"), &report.text)?;
    let mut ports = vec![];
    let mut connections = vec![];
    for (i, p) in m.pins.iter().enumerate() {
        ports.push(format!(
            "{} p{i}",
            if p.output { "output" } else { "input" }
        ));
        connections.push(format!(".{}(p{i})", p.name));
    }
    fs::write(
        stage.0.join("top.v"),
        format!(
            "module top({}); {} u({}); endmodule\n",
            ports.join(","),
            m.name,
            connections.join(",")
        ),
    )?;
    const LINK: &str = "read_liberty cell.lib\nread_verilog top.v\nlink_design top\n";
    // Static-only macros have no timing path. Exercise their state tables
    // directly with zero transition density, including supply-only cells.
    if report.models.is_empty() {
        for (state, &watts) in m.states.iter().zip(&report.leakage) {
            let mut tcl = LINK.to_owned();
            for (i, duty) in state.chars().enumerate() {
                writeln!(
                    tcl,
                    "set_power_activity -input_ports [get_ports p{i}] -density 0 -duty {duty}"
                )?;
            }
            let (_, actual) = instance_power(&sta_point(&stage, tool, tcl)?)?;
            if (actual - watts).abs() > 1e-12_f64.max(watts.abs() * 2e-5) {
                return Err(format!("STA leakage mismatch {actual:e} vs {watts:e}").into());
            }
            report
                .sta
                .push(format!(r#"{{"state":"{state}","static_w":{actual:?}}}"#));
        }
    }
    for model in &report.models {
        let a = model.arc;
        let mut tcl = LINK.to_owned();
        for (i, bit) in m.states[a.before].bytes().enumerate() {
            if i == a.input {
                writeln!(tcl,"set_input_transition {} p{i}\nset_power_activity -input_ports [get_ports p{i}] -density 0.1 -duty 0.5",point.slew*1e9)?;
            } else {
                let duty = bit - b'0';
                writeln!(tcl,"set_case_analysis {duty} p{i}\nset_power_activity -input_ports [get_ports p{i}] -density 0 -duty {duty}")?;
            }
        }
        writeln!(tcl, "set_load {} p{}", point.load * 1e12, a.output)?;
        if !model.hidden {
            for edge in ["rise", "fall"] {
                writeln!(tcl,"report_checks -unconstrained -from p{} -{edge}_to p{} -fields {{slew input_pin capacitance}} -digits 15 -no_line_splits",a.input,a.output)?;
            }
        }
        let log = sta_point(&stage, tool, tcl)?;
        // The text report exposes more digits than report_checks -format json.
        let mut paths = log
            .lines()
            .filter(|l| l.contains(&format!(" u/{} (", m.pins[a.output].name)));
        let mut expected = 0.;
        let mut arrivals = vec![];
        let check = |got: f64, want: f64, tol: f64| -> Result<()> {
            if !got.is_finite()
                || !want.is_finite()
                || (got - want).abs() > tol.max(want.abs() * 2e-5)
            {
                return Err(format!("STA mismatch {got:e} vs {want:e}").into());
            }
            Ok(())
        };
        for grid in &model.samples {
            let read = |field: fn(&super::macro_cell::Sample) -> f64| {
                interpolate(&s.slews, point.slew, |i| {
                    if model.hidden {
                        field(&grid[i])
                    } else {
                        interpolate(&s.loads, point.load, |j| {
                            field(&grid[i * s.loads.len() + j])
                        })
                    }
                })
            };
            expected += read(|p| p.energy) * 0.5e8;
            if !model.hidden {
                let line = paths.next().ok_or("missing STA path")?;
                let row = line
                    .split_whitespace()
                    .take(4)
                    .map(finite)
                    .collect::<Result<Vec<_>>>()?;
                if row.len() != 4 {
                    return Err("short STA path".into());
                }
                check(row[0], point.load * 1e12, 1e-9)?;
                check(row[1], read(|p| p.slew) * 1e9, 1e-8)?;
                check(row[2], read(|p| p.delay) * 1e9, 1e-8)?;
                check(row[3], row[2], 1e-8)?;
                let arrival = point.arrival + row[3] * 1e3;
                arrivals.push(arrival);
                if let Some(required) = point.required {
                    report.checks.limit(
                        s.min_slack.map(|t| -t),
                        arrival - required,
                        row[3].abs() * 1e3 * f64::from(f32::EPSILON),
                        "negative slack ps",
                    );
                }
            }
        }
        let (power, leakage) = instance_power(&log)?;
        check(leakage, model.leakage, 1e-12)?;
        check(power, expected, 1e-12)?;
        report.sta.push(format!(r#"{{"input":"{}","output":"{}","slew_ps":{:?},"load_ff":{:?},"arrival_ps":{arrivals:?},"leakage_w":{leakage:?},"internal_w":{power:?},"expected_w":{expected:?}}}"#,m.pins[a.input].name,m.pins[a.output].name,point.slew*1e12,point.load*1e15));
    }
    Ok(())
}
