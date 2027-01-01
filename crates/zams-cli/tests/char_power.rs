//! Rebuild the CMOS fixtures independently of the characterization bench.
//! Compare the published Liberty values, DC solutions and dense-step integrals.
#[path = "../src/characterize/cells.rs"]
mod cells;
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[allow(dead_code)]
#[path = "support/oracle.rs"]
mod oracle;
#[path = "support/char28.rs"]
mod support;

use cells::Cell;
use std::{env, fmt::Write, fs, path::PathBuf, process::Command};
use support::Case;
use zams_cli::pdk_install::{hex, sha256_bytes};
use zams_solve::{
    linear::Backend, voltage, Circuit, CircuitBuilder, Config, Method, Node, Simulator, Source,
    GROUND,
};

const SPEC: &str = r#"cells = ["INV", "NAND2"]
vdd = 1.1
slews_ps = [20, 80]
loads_ff = [5, 15, 30]
"#;
const VDD: f64 = 1.1;
const SLEWS: [f64; 2] = [20., 80.];
const LOADS: [f64; 3] = [5., 15., 30.];

fn digest(text: &str) -> String {
    hex(&sha256_bytes(text.as_bytes()))
}

fn close(got: f64, expected: f64, tolerance: f64) {
    assert!(
        (got - expected).abs() <= tolerance * expected.abs(),
        "got {got:e}, expected {expected:e} within {tolerance:e} relative"
    );
}

fn scalar(block: &str, key: &str) -> f64 {
    block
        .split_once(key)
        .unwrap()
        .1
        .split_once(';')
        .unwrap()
        .0
        .parse()
        .unwrap()
}

fn table(arc: &str, edge: &str) -> Vec<f64> {
    let key = format!("{edge}_power (energy) {{ values (");
    let values = arc.split_once(&key).unwrap().1.split_once(");").unwrap().0;
    let joules: Vec<_> = values
        .split([',', '"', '\\', ' ', '\n'])
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<f64>().unwrap() * 1e-12)
        .collect();
    assert_eq!(joules.len(), SLEWS.len() * LOADS.len());
    joules
}

fn fixture(cell: Cell, load: f64, drive: impl Fn(usize) -> Source) -> (Circuit, Node) {
    let mut b = CircuitBuilder::new();
    cells::stamp(&mut b, cell);
    let vdd = b.node("vdd");
    let rail = b.voltage(vdd, GROUND, Source::Dc(VDD));
    for (i, name) in cell.pins.iter().enumerate() {
        let pin = b.node(name);
        b.voltage(pin, GROUND, drive(i));
    }
    let y = b.node(cell.output());
    let cap = b.private_node();
    b.voltage(y, cap, Source::Dc(0.));
    b.capacitor(cap, GROUND, load);
    (b.build().unwrap(), rail)
}

fn dc_states(cell: Cell, block: &str, conditions: &[&str]) -> Vec<f64> {
    assert!(block.contains(&format!("function : \"{}\";", cell.function)));
    assert_eq!(
        block.matches("leakage_power ()").count(),
        1 << cell.pins.len()
    );
    let mut powers = Vec::new();
    for (mask, condition) in conditions.iter().enumerate() {
        let (mut c, rail) = fixture(cell, 1e-15, |i| {
            Source::Dc(if mask & (1 << i) == 0 { 0. } else { VDD })
        });
        let x = c.operating_point(None, None, &Backend::Sparse).unwrap();
        assert_eq!(
            voltage(&x, c.node("y").unwrap()) > VDD / 2.,
            (cell.logic)(mask)
        );
        let expected = -VDD * voltage(&x, rail);
        let key = format!("leakage_power () {{ when : \"{condition}\"; value : ");
        let actual = scalar(block, &key) * 1e-9;
        assert!(actual.is_finite() && actual >= 0.);
        close(actual, expected, 1e-12);
        powers.push(expected);
    }
    close(
        scalar(block, "cell_leakage_power : ") * 1e-9,
        powers.iter().sum::<f64>() / powers.len() as f64,
        1e-12,
    );
    powers
}

// Both gates invert with all other inputs high. Simpson's rule integrates
// the quadratic branch current exactly on each accepted step at fixed VDD.
// This uses neither the CLI energy meter nor its leakage subtraction.
fn supply(cell: Cell, pin: usize, rise: bool, ramp: f64, load: f64) -> f64 {
    let (c, rail) = fixture(cell, load, |i| {
        if i != pin {
            return Source::Dc(VDD);
        }
        let mut levels = [0., 0.2, 0.5, 0.8, 1.];
        if rise {
            levels.reverse();
        }
        Source::Pwl(
            levels
                .into_iter()
                .map(|f| {
                    let time = ramp + (if rise { 0.5 - f } else { f - 0.5 }) * ramp;
                    (time, VDD * f)
                })
                .collect(),
        )
    });
    let config = Config {
        backend: Backend::Sparse,
        method: Method::TrBdf2,
        reduced_newton: true,
        max_step: 1e-12,
        initial_step: 1e-12 / 8.,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], true).unwrap();
    let stop = 1.5 * ramp + 600e-12;
    let mut energy = 0.;
    while sim.time < stop {
        let (step, _) = sim.step(stop).unwrap();
        let p = |u| -VDD * step.node_at(rail, u);
        energy += (step.end - step.start) * (p(0.) + 4. * p(0.5) + p(1.)) / 6.;
    }
    sim.finish_transient().unwrap();
    energy
}

struct StaPoint {
    cell: Cell,
    mask: usize,
    active: Option<usize>,
    slew_ps: f64,
    load_ff: f64,
    watts: [f64; 3],
}

fn check_arc(cell: Cell, pin: usize, arc: &str, dc: &[f64], points: &mut Vec<StaPoint>) {
    let high = dc.len() - 1;
    let low = high ^ (1 << pin);
    let [rise, fall] = ["rise", "fall"].map(|edge| table(arc, edge));
    let mut worst = 0_f64;
    for (row, slew) in SLEWS.into_iter().enumerate() {
        let ramp = slew * 1e-12 / (0.8 - 0.2);
        let tail = 0.5 * ramp + 600e-12;
        let mut previous = 0.;
        for (col, ff) in LOADS.into_iter().enumerate() {
            let k = row * LOADS.len() + col;
            let load = ff * 1e-15;
            let er = supply(cell, pin, true, ramp, load) - (dc[high] * ramp + dc[low] * tail);
            let ef = supply(cell, pin, false, ramp, load) - (dc[low] * ramp + dc[high] * tail);
            close(rise[k], er - load * VDD * VDD, 1e-8);
            close(fall[k], ef, 1e-8);
            let total = er + ef;
            let internal = rise[k] + fall[k];
            assert!(total > 0. && internal > 0.);
            // 0.1 transitions/ns at 50% duty gives 5e7 full cycles/s.
            points.push(StaPoint {
                cell,
                mask: high,
                active: Some(pin),
                slew_ps: slew,
                load_ff: ff,
                watts: [
                    internal * 5e7,
                    load * VDD * VDD * 5e7,
                    (dc[high] + dc[low]) / 2.,
                ],
            });
            let error = (total - (load * VDD * VDD + internal)).abs() / total;
            assert!(error <= 1e-6, "{} pin {pin} grid {k}: {error:e}", cell.name);
            worst = worst.max(error);
            assert!(er > previous, "rising supply energy vs load");
            previous = er;
            if row > 0 {
                let fast = k - LOADS.len();
                assert!(rise[k] > rise[fast] && fall[k] > fall[fast]);
                assert!(
                    internal > rise[fast] + fall[fast],
                    "cycle internal energy vs slew"
                );
            }
        }
    }
    println!(
        "{} {} max relative cycle error {worst:e}",
        cell.name, cell.pins[pin]
    );
}

fn report_power(dir: &Case, points: &[StaPoint]) {
    assert_eq!(points.len(), 6 + 3 * SLEWS.len() * LOADS.len());
    let installed = env::var_os("HOME")
        .map(|home| PathBuf::from(home).join("tools/zpdk45-m2/bin/sta"))
        .filter(|path| path.is_file());
    let Some(sta) = installed.or_else(oracle::sta) else {
        return;
    };
    let version = Command::new(&sta).arg("-version").output().unwrap();
    assert!(version.status.success() && version.stderr.is_empty());
    assert_eq!(String::from_utf8(version.stdout).unwrap().trim(), "3.1.0");
    // Isolate loads and activity in separate instances. Repeated reports
    // after changing loads can reuse an earlier power result in OpenSTA 3.1.
    let mut ports = vec![];
    let mut instances = String::new();
    let mut tcl = String::from("read_liberty cell.lib\nread_verilog top.v\nlink_design top\n");
    for (i, p) in points.iter().enumerate() {
        ports.push(format!("output y{i}"));
        write!(instances, "{} u{i}(.y(y{i})", p.cell.name).unwrap();
        writeln!(tcl, "set_load {} y{i}", p.load_ff * 1e-3).unwrap();
        for (j, pin) in p.cell.pins.iter().enumerate() {
            let port = format!("{pin}{i}");
            ports.push(format!("input {port}"));
            write!(instances, ",.{pin}({port})").unwrap();
            let (density, duty) = if p.active == Some(j) {
                (0.1, 0.5)
            } else {
                let bit = (p.mask >> j) & 1;
                writeln!(tcl, "set_case_analysis {bit} {port}").unwrap();
                (0., bit as f64)
            };
            writeln!(tcl, "set_input_transition {} {port}", p.slew_ps * 1e-3).unwrap();
            writeln!(tcl, "set_power_activity -input_ports [get_ports {port}] -density {density} -duty {duty}").unwrap();
        }
        instances.push_str(");\n");
    }
    let top = format!("module top({});\n{instances}endmodule\n", ports.join(","));
    fs::write(dir.0.join("top.v"), top).unwrap();
    tcl.push_str("report_power -instances [get_cells *] -digits 12\nputs POWER_COMPLETE\nexit\n");
    fs::write(dir.0.join("report.tcl"), tcl).unwrap();
    let result = Command::new(sta)
        .current_dir(&dir.0)
        .env("HOME", &dir.0)
        .args(["-exit", "report.tcl"])
        .output()
        .unwrap();
    assert!(
        result.stderr.is_empty(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let log = String::from_utf8(result.stdout).unwrap();
    println!("{log}");
    assert!(result.status.success() && log.lines().any(|l| l == "POWER_COMPLETE"));
    let lower = log.to_ascii_lowercase();
    assert!(!["warning", "error", "fatal"]
        .iter()
        .any(|s| lower.contains(s)));
    for (i, p) in points.iter().enumerate() {
        let name = format!("u{i}");
        let row = log
            .lines()
            .find(|l| l.split_whitespace().last() == Some(&name))
            .unwrap();
        let mut fields = row.split_whitespace();
        for want in p.watts {
            let got = fields.next().unwrap().parse::<f64>().unwrap();
            assert!(
                got.is_finite() && (p.active.is_none() || got > 0.),
                "{name} {row}"
            );
            close(got, want, 2e-5);
        }
        close(
            fields.next().unwrap().parse().unwrap(),
            p.watts.iter().sum(),
            2e-5,
        );
    }
}

#[test]
fn characterize_cmos_energy_leakage_and_opensta_report_power() {
    let dir = Case::new();
    let (legacy, _) = dir.run(SPEC, &[]);
    // Pin the legacy-mode Liberty output with deterministic step control.
    // Check the default temperature separately from the normalized digest.
    let voltage = "  nom_voltage : 1.1;\n";
    let corner = format!("{voltage}  nom_temperature : 27;\n");
    assert!(legacy.contains(&corner));
    assert_eq!(
        digest(&legacy.replacen(&corner, voltage, 1)),
        "2b5b34d17a425ba6063dc5a221555e3a781caa338a2064edfa69b19f06f14390"
    );
    let (library, report) = dir.run(SPEC, &["--power"]);
    assert!(library.contains("  nom_temperature : 27;"));
    let report = json::parse(&report);
    assert!(report["summary"]["max_cycle_relative_error"].number() <= 1e-6);
    assert!(library.contains("leakage_power_unit : \"1nW\";"));
    assert!(library.contains("power_lut_template (energy)"));
    assert!(library.contains("default_operating_conditions : nominal;"));
    let mut points = Vec::new();
    for (name, conditions) in [
        ("INV", &["!a", "a"][..]),
        ("NAND2", &["!a & !b", "a & !b", "!a & b", "a & b"][..]),
    ] {
        let cell = cells::cell(name).unwrap();
        let block = library
            .split_once(&format!("  cell ({name})"))
            .unwrap()
            .1
            .split("  cell (")
            .next()
            .unwrap();
        let dc = dc_states(cell, block, conditions);
        for (mask, &leakage) in dc.iter().enumerate() {
            points.push(StaPoint {
                cell,
                mask,
                active: None,
                slew_ps: SLEWS[0],
                load_ff: LOADS[0],
                watts: [0., 0., leakage],
            });
        }
        let output = block.split_once("pin (y)").unwrap().1;
        assert_eq!(output.matches("internal_power ()").count(), cell.pins.len());
        for (i, pin) in cell.pins.iter().enumerate() {
            let key = format!("internal_power () {{ related_pin : \"{pin}\";");
            let arc = output
                .split_once(&key)
                .unwrap()
                .1
                .split("      timing ()")
                .next()
                .unwrap();
            if name == "NAND2" {
                assert!(arc.starts_with(&format!(" when : \"{}\";", cell.pins[1 - i])));
            }
            check_arc(cell, i, arc, &dc, &mut points);
        }
    }
    report_power(&dir, &points);
}

#[test]
fn characterize_power_is_bit_exact_across_workers() {
    let dir = Case::new();
    let run = |threads| dir.run(SPEC, &["--power", "--threads", threads]);
    let (one, a) = run("1");
    let (four, b) = run("4");
    assert!(one == four, "library changed across worker counts");
    assert!(
        a.split_once("\"summary\":").unwrap().1 == b.split_once("\"summary\":").unwrap().1,
        "audit payload changed across worker counts"
    );
    let sha = digest(&one);
    for report in [a, b] {
        assert_eq!(
            json::parse(&report)["summary"]["liberty_sha256"].string(),
            sha
        );
    }
    println!("1 and 4 workers Liberty SHA-256 {sha}");
}

#[test]
fn characterize_power_rejects_invalid_inputs_before_publication() {
    let dir = Case::new();
    let path = dir.0.join("cell.lib");
    fs::write(&path, "prior library").unwrap();
    let reject = |spec, args: &[&str], code, message: &str| {
        let o = dir.command(spec).args(args).output().unwrap();
        let out = String::from_utf8(o.stdout).unwrap();
        let err = String::from_utf8(o.stderr).unwrap();
        assert_eq!(o.status.code(), Some(code), "{out} {err}");
        assert!(
            out.contains(message) || err.contains(message),
            "{out} {err}"
        );
        assert!(!err.contains("panicked"));
        assert_eq!(fs::read_to_string(&path).unwrap(), "prior library");
    };
    reject(SPEC, &["--power", "--power-unit", "1fJ"], 3, "--power-unit");
    reject(SPEC, &["--power-unit", "1uW"], 2, "requires --power");
    reject("cell=\"INV\" # vdd=1", &["--power"], 3, "missing vdd");
    for spec in ["vdd=inf", "vdd=NaN", "vdd=-inf"] {
        reject(spec, &["--power"], 3, "non-finite");
    }
    // At 160 ps the output crosses 99% but the tail is still charging.
    reject(
        "vdd=1.1\nslews_ps=[20]\nloads_ff=[30]\nsettle_ps=160",
        &["--power"],
        5,
        "unsettled power measurement",
    );
    let spec = "cell=\"INV\"\nvdd=1.1\nnetlist=\"inv.sp\"";
    fs::write(
        dir.0.join("inv.sp"),
        "* no rail\nRin a 0 1k\nRout y 0 1k\n.end\n",
    )
    .unwrap();
    reject(spec, &["--power"], 4, "missing cell terminal vdd");
    fs::write(
        dir.0.join("inv.sp"),
        "* backfeed\nRin a 0 1k\nRout y 0 1k\nI1 0 vdd 1m\n.end\n",
    )
    .unwrap();
    reject(spec, &["--power"], 4, "invalid VDD leakage");
}

#[test]
fn issue_2082_switching_energy_requires_a_settled_rail_even_after_output_settles() {
    let dir = Case::new();
    // Y = A or D. The weak PMOS charges the slow copy D long after Y rises.
    fs::write(
        dir.0.join("sbuf.sp"),
        "* Slow internal node
.subckt SBUF a y vdd vss
MP1 n1 a vdd vdd p w=2u l=0.1u
MN1 n1 a vss vss n w=1u l=0.1u
MP2 d n1 vdd vdd p w=0.2u l=2u
MN2 d n1 vss vss n w=2u l=0.1u
Cd d vss 20f
MP3 s a vdd vdd p w=8u l=0.1u
MP4 m d s vdd p w=8u l=0.1u
MN3 m a vss vss n w=2u l=0.1u
MN4 m d vss vss n w=2u l=0.1u
MP5 y m vdd vdd p w=4u l=0.1u
MN5 y m vss vss n w=2u l=0.1u
C1 n1 vss 1f
C2 a vss 1f
C3 m vss 2f
C4 s vss 1f
.ends
.model n nmos level=1 vto=0.3 kp=300u lambda=0.1
.model p pmos level=1 vto=-0.3 kp=120u lambda=0.1
",
    )
    .unwrap();
    let spec = "subckt=\"SBUF\"\nnetlist=\"sbuf.sp\"\nvdd=1\nslews_ps=[20]\nloads_ff=[5]";
    let path = dir.0.join("cell.lib");
    fs::write(&path, "prior library").unwrap();
    for args in [&[][..], &["--power"]] {
        let run = dir.command(spec).args(args).output().unwrap();
        assert_eq!(run.status.code(), Some(5), "{run:?}");
        assert!(
            String::from_utf8_lossy(&run.stdout).contains("increase settle_ps")
                || String::from_utf8_lossy(&run.stderr).contains("increase settle_ps"),
            "{run:?}"
        );
        assert_eq!(fs::read_to_string(&path).unwrap(), "prior library");
    }
    // Independent 30 ns transient draws 25.64 fC at 1 V, including the 5 fF load.
    let (lib, _) = dir.run(&format!("{spec}\nsettle_ps=30000"), &[]);
    let rise = lib
        .split_once("rise_power (energy) { values (\"")
        .unwrap()
        .1;
    let pj = rise.split_once('"').unwrap().0.parse::<f64>().unwrap();
    close(pj * 1e3, 20.64, 1e-3);
}

#[test]
fn characterize_power_excludes_input_shunt_and_scales_leakage_only() {
    let dir = Case::new();
    fs::write(
        dir.0.join("inv.sp"),
        r#"* CMOS with independent input and supply shunts
.model n nmos level=1 vto=0.32 kp=200u tox=5n
.model p pmos level=1 vto=-0.32 kp=200u tox=5n
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=1u l=0.1u
rin a 0 1meg
rrail vdd 0 1meg
.end
"#,
    )
    .unwrap();
    let spec = "vdd=1.1\nnetlist=\"inv.sp\"\nslews_ps=[30]\nloads_ff=[5]\nmax_leakage_w=1.3e-6";
    let (nw, _) = dir.run(spec, &["--power"]);
    let (uw, report) = dir.run(spec, &["--power", "--power-unit", "1uW"]);
    assert!(uw.contains("leakage_power_unit : \"1uW\";"));
    for state in ["!a", "a"] {
        let key = format!("when : \"{state}\"; value : ");
        let power = scalar(&uw, &key);
        close(power, VDD * VDD, 2e-6);
        close(power * 1e3, scalar(&nw, &key), 1e-12);
    }
    assert!(nw.split_once("pin (a)").unwrap().1 == uw.split_once("pin (a)").unwrap().1);
    let parsed = json::parse(&report);
    for point in parsed["summary"]["measurements"].array() {
        let raw = &point["raw"];
        let leak = scalar(&uw, "cell_leakage_power : ") * 1e-6 * (1.5 * raw.at(2) + 600e-12);
        close(raw.at(7), leak, 1e-12);
        let load = if matches!(point["rise"], json::Json::True) {
            raw.at(1) * VDD * VDD
        } else {
            0.
        };
        close(raw.at(5), raw.at(6) - leak - load, 1e-12);
    }
}
