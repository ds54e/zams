//! Exercise the published Liberty on a clocked path and simulate the same
//! transistors as one connected SPICE deck, independent of the char bench.
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[allow(dead_code)]
#[path = "support/oracle.rs"]
mod oracle;
#[path = "support/result.rs"]
mod result;
#[path = "support/char28.rs"]
mod support;

use json::Json;
use std::{fs, path::Path, process::Command, sync::LazyLock};
use support::Case;
use zams_cli::pdk_install::{hex, sha256_bytes};

const VDD: f64 = 1.1;
const SLEWS_NS: [f64; 2] = [0.015, 0.035];
const LOADS_PF: [f64; 3] = [0.009, 0.012, 0.014];
const SPEC: &str = r#"cells = ["INV", "NAND2", "NOR2", "BUF", "DFF"]
vdd = 1.1
slews_ps = [15, 35]
loads_ff = [9, 12, 14]
settle_ps = 200
"#;

// Share only immutable bytes. The two worker counts use independent directories
// and processes, and the costly DFF setup/hold sweep runs once per count.
static FOUR: LazyLock<(String, String)> =
    LazyLock::new(|| Case::new().run(SPEC, &["--power", "--threads", "4"]));

fn close(label: &str, got: f64, expected: f64, relative: f64) {
    assert!(
        got.is_finite()
            && expected.is_finite()
            && (got - expected).abs() <= relative * expected.abs(),
        "{label}: got {got:e}, expected {expected:e} within {relative:e} relative"
    );
}

fn cell_block<'a>(lib: &'a str, name: &str) -> &'a str {
    let (_, body) = lib.split_once(&format!("  cell ({name}) {{")).unwrap();
    body.split("  cell (").next().unwrap()
}

fn scalar(block: &str, key: &str) -> f64 {
    let (_, value) = block.split_once(key).unwrap();
    value.split_once(';').unwrap().0.parse().unwrap()
}

// Parse the quoted rows separately so a transposed or ragged LUT cannot pass
// by having the right total number of entries.
fn row<const N: usize>(s: &str) -> [f64; N] {
    let values = s
        .trim()
        .strip_prefix('"')
        .unwrap()
        .strip_suffix('"')
        .unwrap();
    let values: Vec<_> = values
        .split(',')
        .map(|x| x.trim().parse::<f64>().unwrap())
        .collect();
    assert!(values.iter().all(|x| x.is_finite()), "{s}");
    values.try_into().unwrap()
}

fn table<const R: usize, const C: usize>(block: &str, key: &str) -> [[f64; C]; R] {
    let (_, values) = block
        .split_once(&format!("{key} {{ values ("))
        .unwrap_or_else(|| panic!("missing {key}"));
    let (values, _) = values.split_once("); }").unwrap();
    values
        .split(", \\\n")
        .map(row)
        .collect::<Vec<_>>()
        .try_into()
        .unwrap()
}

fn check_arc(arc: &str, cell: &str, pin: &str, audit: &[Json]) {
    let mut internal = [[0.; 3]; 2];
    for edge in ["rise", "fall"] {
        let delay = table::<2, 3>(arc, &format!("cell_{edge} (delay)"));
        let slew = table::<2, 3>(arc, &format!("{edge}_transition (delay)"));
        let energy = table::<2, 3>(arc, &format!("{edge}_power (energy)"));
        let label = format!("{cell}/{pin} {edge}");
        for values in [delay, slew] {
            for line in values {
                assert!(
                    line[0] > 0. && line.windows(2).all(|p| p[0] < p[1]),
                    "{label} vs load: {line:?}"
                );
            }
        }
        let mut points = audit.iter().filter(|p| {
            p["cell"].string() == cell
                && p["pin"].string() == pin
                && matches!(p["rise"], Json::True) == (edge == "rise")
        });
        for (i, ns) in SLEWS_NS.into_iter().enumerate() {
            for (j, pf) in LOADS_PF.into_iter().enumerate() {
                let raw = &points.next().unwrap()["raw"];
                close("input slew", raw.at(0), ns * 1e-9, 1e-12);
                close("load", raw.at(1), pf * 1e-12, 1e-12);
                close(&label, delay[i][j] * 1e-9, raw.at(3), 1e-12);
                close(&label, slew[i][j] * 1e-9, raw.at(4), 1e-12);
                close(&label, energy[i][j] * 1e-12, raw.at(5), 1e-12);
                internal[i][j] += energy[i][j];
            }
        }
        assert!(points.next().is_none());
        for j in 0..3 {
            assert!(delay[1][j] > delay[0][j], "{label} delay vs slew");
            assert!(energy[1][j] > energy[0][j], "{label} energy vs slew");
        }
    }
    // Individual edge energies can be negative from feedthrough. It is the
    // complete supply work (pJ), including the external load, that grows with C.
    for cycle in internal {
        let mut previous = 0.;
        for (energy, pf) in cycle.into_iter().zip(LOADS_PF) {
            let supply = energy + pf * VDD * VDD;
            assert!(energy > 0. && supply > previous, "{cell}/{pin}: {cycle:?}");
            previous = supply;
        }
    }
}

fn check_library(lib: &str, payload: &Json) {
    assert!(lib.starts_with("library (zams) {") && lib.ends_with("}\n"));
    for attr in [
        "delay_model : table_lookup;",
        "time_unit : \"1ns\";",
        "capacitive_load_unit (1,pf);",
        "leakage_power_unit : \"1nW\";",
        "operating_conditions (nominal) { voltage : 1.1; }",
        "default_operating_conditions : nominal;",
    ] {
        assert!(lib.contains(attr), "missing {attr}");
    }
    for template in ["lu_table_template (delay)", "power_lut_template (energy)"] {
        let body = lib
            .split_once(template)
            .unwrap()
            .1
            .split_once('}')
            .unwrap()
            .0;
        let index = |name| body.split_once(name).unwrap().1.split_once(");").unwrap().0;
        assert_eq!(row(index("index_1 (")), SLEWS_NS);
        assert_eq!(row(index("index_2 (")), LOADS_PF);
    }
    assert_eq!(payload["energy_unit"].string(), "J");
    assert!(payload["max_cycle_relative_error"].number() <= 1e-6);
    let audit = payload["measurements"].array();
    assert_eq!(audit.len(), 7 * 2 * 2 * 3);
    assert_eq!(lib.matches("  cell (").count(), 5);
    for (name, function, states, pins) in [
        ("INV", "!a", 2, &[("a", "")][..]),
        ("NAND2", "!(a & b)", 4, &[("a", "b"), ("b", "a")]),
        ("NOR2", "!(a | b)", 4, &[("a", "!b"), ("b", "!a")]),
        ("BUF", "a", 2, &[("a", "")]),
        ("DFF", "iq", 8, &[("clk", "")]),
    ] {
        let cell = cell_block(lib, name);
        let leakage: Vec<_> = cell
            .split("leakage_power () { when : ")
            .skip(1)
            .map(|s| scalar(s, "; value : "))
            .collect();
        assert_eq!(leakage.len(), states);
        assert!(leakage.iter().all(|p| p.is_finite() && *p > 0.));
        close(
            name,
            scalar(cell, "cell_leakage_power : "),
            leakage.iter().sum::<f64>() / states as f64,
            1e-12,
        );
        if name == "DFF" {
            assert!(cell.contains(r#"ff (iq, iqn) { clocked_on : "clk"; next_state : "d"; }"#));
            assert!(cell.contains("timing_type : rising_edge;"));
            for kind in ["setup_rising", "hold_rising"] {
                let check = cell
                    .split_once(&format!("timing_type : {kind};"))
                    .unwrap()
                    .1
                    .split("      }")
                    .next()
                    .unwrap();
                for edge in ["rise", "fall"] {
                    table::<2, 2>(check, &format!("{edge}_constraint (check)"));
                }
            }
        }
        let output = cell
            .split_once(&format!("direction : output; function : \"{function}\";"))
            .unwrap()
            .1;
        assert_eq!(output.matches("internal_power ()").count(), pins.len());
        let mut arcs = output.split("timing () { ").skip(1);
        for &(pin, when) in pins {
            let arc = arcs.next().unwrap();
            let mut related = format!("related_pin : \"{pin}\";");
            if !when.is_empty() {
                related.push_str(&format!(" when : \"{when}\";"));
            }
            let sense = match name {
                "DFF" => "non_unate",
                "BUF" => "positive_unate",
                _ => "negative_unate",
            };
            assert!(arc.starts_with(&format!("{related} timing_sense : {sense};")));
            assert!(arc.contains(&format!("internal_power () {{ {related}")));
            check_arc(arc, name, pin, audit);
        }
        assert!(arcs.next().is_none());
    }
}

// MOS1 defaults and sizing of the built-in cells. A 1 um² diffusion at
// CJ=2e-4 F/m² gives 0.2 fF per junction. Series devices are twice as wide.
const CMOS: &str = r#"* 1.1 V CMOS
.model n nmos level=1 vto=0.32 kp=200u lambda=0.02 cox=3m cgso=1e-10 cgdo=1e-10 cgbo=1e-10 gmin=1e-16 cj=2e-4
.model p pmos level=1 vto=-0.32 kp=200u lambda=0.02 cox=3m cgso=1e-10 cgdo=1e-10 cgbo=1e-10 gmin=1e-16 cj=2e-4
.subckt inv a y vdd
mn y a 0 0 n w=1u l=0.1u ad=1p as=1p
mp y a vdd vdd p w=1u l=0.1u ad=1p as=1p
.ends
"#;

const PATH_SPICE: &str = r#".subckt pass a y en bar vdd
mn y en a 0 n w=1u l=0.1u ad=1p as=1p
mp y bar a vdd p w=1u l=0.1u ad=1p as=1p
.ends
.subckt latch d q en bar vdd
x1 d x en bar vdd pass
x2 x xb vdd inv
x3 xb q vdd inv
x4 q x bar en vdd pass
c1 x 0 1f
.ends
.subckt dff d clk q vdd
x1 clk bar vdd inv
x2 d mid bar clk vdd latch
x3 mid q clk bar vdd latch
.ends
.subckt nand2 a b y vdd
mn1 y a mid 0 n w=2u l=0.1u ad=2p as=2p
mn2 mid b 0 0 n w=2u l=0.1u ad=2p as=2p
mp1 y a vdd vdd p w=1u l=0.1u ad=1p as=1p
mp2 y b vdd vdd p w=1u l=0.1u ad=1p as=1p
.ends
.subckt nor2 a b y vdd
mp1 y a mid vdd p w=2u l=0.1u ad=2p as=2p
mp2 mid b vdd vdd p w=2u l=0.1u ad=2p as=2p
mn1 y a 0 0 n w=1u l=0.1u ad=1p as=1p
mn2 y b 0 0 n w=1u l=0.1u ad=1p as=1p
.ends
vdd vdd 0 1.1
vhi hi 0 1.1
vlo lo 0 0
vclk clk 0 pulse(0 1.1 80p 40p 40p 460p 1n)
vd d 0 pulse(0 1.1 580p 40p 40p 960p 2n)
xlaunch d clk qo vdd dff
x1 q n1o vdd inv
x2 n1 hi n2o vdd nand2
x3 n2 lo n3o vdd nor2
x4a n3 b vdd inv
x4b b yo vdd inv
cq q 0 11f
c1 n1 0 11f
c2 n2 0 11f
c3 n3 0 11f
cl y 0 12f
vsq qo q 0
vsn1 n1o n1 0
vsn2 n2o n2 0
vsn3 n3o n3 0
vsy yo y 0
.tran 1p 3n 0 0.5p
* Clock once to establish Q=0. Measure the next two launches, including
* both falling clock edges, over a complete 2 ns period of data.
.meas tran fall trig v(clk) val=0.55 rise=2 targ v(y) val=0.55 fall=1 td=1n
.meas tran rise trig v(clk) val=0.55 rise=3 targ v(y) val=0.55 rise=1 td=2n
.meas tran fslew trig v(y) val=0.88 fall=1 td=1n targ v(y) val=0.22 fall=1 td=1n
.meas tran rslew trig v(y) val=0.22 rise=1 td=2n targ v(y) val=0.88 rise=1 td=2n
.meas tran charge integ i(vdd) from=1n to=3n
.meas tran leak0 find i(vdd) at=1n
.meas tran leak1 find i(vdd) at=1.5n
.meas tran leak2 find i(vdd) at=2n
.meas tran leak3 find i(vdd) at=2.5n
* Zero-volt meters include the wire and the receiving transistor gates.
* Each net makes one rising transition per data period.
.meas tran swq integ i(vsq) from=1n to=1.5n
.meas tran swn1 integ i(vsn1) from=2n to=2.5n
.meas tran swn2 integ i(vsn2) from=1n to=1.5n
.meas tran swn3 integ i(vsn3) from=2n to=2.5n
.meas tran swy integ i(vsy) from=2n to=2.5n
.end
"#;

fn simulate(dir: &Case, body: &str, method: &str) -> Json {
    fs::write(dir.0.join("direct.sp"), format!("{CMOS}{body}")).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir.0)
        .args([
            "sim",
            "--netlist",
            "direct.sp",
            "--method",
            method,
            "--json",
        ])
        .output()
        .unwrap();
    let report = String::from_utf8(out.stdout).unwrap();
    assert!(
        out.status.success(),
        "{report} {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report = json::parse(&report);
    assert_eq!(report["status"].string(), "COMPLETED");
    assert_eq!(report["runs"].array().len(), 1);
    report
}

const VERILOG: &str = r#"module top(input d, input clk, input hi, input lo, output y);
wire q,n1,n2,n3;
DFF launch(.d(d),.clk(clk),.q(q));
INV u1(.a(q),.y(n1));
NAND2 u2(.a(n1),.b(hi),.y(n2));
NOR2 u3(.a(n2),.b(lo),.y(n3));
BUF u4(.a(n3),.y(y));
endmodule
"#;

// The 20–80% interval of a 40 ps ramp is 24 ps. D and Q alternate on
// successive cycles, with one transition/ns and equal high and low times.
const TCL: &str = r#"read_liberty cell.lib
read_verilog top.v
link_design top
create_clock -name ck -period 1 clk
set_clock_transition 0.024 [get_clocks ck]
set_input_transition 0.024 [all_inputs]
set_case_analysis 1 hi
set_case_analysis 0 lo
set_input_delay -clock ck 0.5 d
set_output_delay -clock ck 0.1 y
set_load 0.012 y
set_load 0.011 [get_nets {q n1 n2 n3}]
set_power_activity -input_ports [get_ports hi] -density 0 -duty 1
set_power_activity -input_ports [get_ports lo] -density 0 -duty 0
set_power_activity -input_ports [get_ports d] -density 1 -duty 0.5
set_power_activity -pins [get_pins launch/q] -density 1 -duty 0.5
report_checks -rise_to y -format json > rise.json
report_checks -fall_to y -format json > fall.json
report_checks -from d -to launch/d -path_delay min_max -format json > constraints.json
report_power -format json -digits 10 > power.json
puts SIGNOFF_COMPLETE
exit
"#;

fn run_opensta(dir: &Case, sta: &Path, lib: &str) {
    let version = Command::new(sta).arg("-version").output().unwrap();
    assert!(version.status.success() && version.stderr.is_empty());
    assert_eq!(String::from_utf8(version.stdout).unwrap().trim(), "3.1.0");
    fs::write(dir.0.join("cell.lib"), lib).unwrap();
    fs::write(dir.0.join("top.v"), VERILOG).unwrap();
    fs::write(dir.0.join("run.tcl"), TCL).unwrap();
    let out = Command::new(sta)
        .current_dir(&dir.0)
        .env("HOME", &dir.0)
        .args(["-no_splash", "-exit", "run.tcl"])
        .output()
        .unwrap();
    let log = String::from_utf8(out.stdout).unwrap();
    let lower = log.to_ascii_lowercase();
    assert!(
        out.status.success()
            && out.stderr.is_empty()
            && log.lines().any(|s| s == "SIGNOFF_COMPLETE")
            && !["warning", "error", "fatal"]
                .iter()
                .any(|s| lower.contains(s)),
        "{log} {}",
        String::from_utf8_lossy(&out.stderr)
    );
}

fn sta_report(dir: &Case, name: &str) -> Json {
    json::parse(&fs::read_to_string(dir.0.join(name)).unwrap())
}

fn check_timing(dir: &Case, measures: &Json) {
    let read = |key: &str| measures[key].number();
    let constraints = sta_report(dir, "constraints.json");
    let checks = constraints["checks"].array();
    assert_eq!(checks.len(), 2);
    for kind in ["min", "max"] {
        let path = checks
            .iter()
            .find(|p| p["path_type"].string() == kind)
            .unwrap();
        assert_eq!(path["startpoint"].string(), "d");
        assert_eq!(path["endpoint"].string(), "launch/d");
        assert_ne!(path["margin"].number(), 0.);
        assert!(path["slack"].number() > 0.);
    }
    for (edge, slew) in [("rise", "rslew"), ("fall", "fslew")] {
        let paths = sta_report(dir, &format!("{edge}.json"));
        let [path] = paths["checks"].array() else {
            panic!("expected one {edge} path")
        };
        assert_eq!(path["startpoint"].string(), "launch/q");
        assert_eq!(path["endpoint"].string(), "y");
        assert!(path["slack"].number() > 0.);
        let points = path["source_path"].array();
        // Each pair is a driver and its receiver (or the final port).
        // Keep all propagation arcs inside the characterized grid.
        let cells = ["DFF", "INV", "NAND2", "NOR2", "BUF"];
        assert_eq!(points.len(), 2 * cells.len());
        let mut input_slew = path["source_clock_path"].array().last().unwrap()["slew"].number();
        let mut previous = 0.;
        for ([driver, receiver], cell) in points.as_chunks::<2>().0.iter().zip(cells) {
            assert_eq!(driver["cell"].string(), cell);
            assert!((SLEWS_NS[0]..=SLEWS_NS[1]).contains(&(input_slew * 1e9)));
            let pf = driver["capacitance"].number() * 1e12;
            assert!((LOADS_PF[0]..=LOADS_PF[2]).contains(&pf), "{cell}: {pf} pF");
            assert!(driver["arrival"].number() > previous);
            previous = driver["arrival"].number();
            input_slew = receiver["slew"].number();
        }
        let arrival = path["data_arrival_time"].number();
        let transition = input_slew;
        println!(
            "{edge} arrival/slew (s): OpenSTA {arrival:e}/{transition:e}, SPICE {:e}/{:e}",
            read(edge),
            read(slew)
        );
        // NLDM propagates scalar slews through four nonlinear receivers.
        // The connected transient retains each waveform and Miller coupling.
        close(edge, arrival, read(edge), 0.08);
        close(slew, transition, read(slew), 0.02);
    }
}

#[test]
fn clocked_cmos_path_matches_opensta_timing_and_power() {
    let dir = Case::new();
    let (lib, report) = &*FOUR;
    let report = json::parse(report);
    assert_eq!(report["schema"].string(), "zams.result/3");
    assert_eq!(report["status"].string(), "COMPLETED");
    check_library(lib, &report["summary"]);

    let sim = simulate(&dir, PATH_SPICE, "gear");
    let measures = &sim["runs"].array()[0]["measurements"];
    let read = |key: &str| measures[key].number();
    let total = -VDD * read("charge") / 2e-9;
    let mut switched = read("swy");
    close("output charge", switched, 12e-15 * VDD, 0.002);
    for (meter, receiver) in [
        ("swq", "INV"),
        ("swn1", "NAND2"),
        ("swn2", "NOR2"),
        ("swn3", "BUF"),
    ] {
        let pin = cell_block(lib, receiver).split_once("pin (a)").unwrap().1;
        let gate = scalar(pin, "capacitance : ") * 1e-12;
        close(meter, read(meter), (11e-15 + gate) * VDD, 0.002);
        switched += read(meter);
    }
    let switching = VDD * switched / 2e-9;
    let leakage = -VDD
        * ["leak0", "leak1", "leak2", "leak3"]
            .map(read)
            .iter()
            .sum::<f64>()
        / 4.;
    let internal = total - switching - leakage;
    let watts = [
        ("internal", internal, 0.02),
        ("switching", switching, 0.002),
        ("leakage", leakage, 0.005),
        ("total", total, 0.01),
    ];
    for (name, value, _) in watts {
        assert!(value.is_finite() && value > 0., "SPICE {name}: {value:e}");
    }
    for key in ["rise", "fall", "rslew", "fslew"] {
        let value = read(key);
        assert!(value > 0. && value < 0.5e-9, "SPICE {key}: {value:e}");
    }

    let validator = report["summary"]["external_check"].string();
    let Some(sta) = oracle::sta() else {
        assert_eq!(validator, "NOT_CHECKED");
        return;
    };
    assert_eq!(validator, sta.to_str().unwrap());
    run_opensta(&dir, &sta, lib);
    check_timing(&dir, measures);
    let power = sta_report(&dir, "power.json");
    for (name, expected, tolerance) in watts {
        let actual = power["Total"][name].number();
        println!("{name} (W): OpenSTA {actual:e}, SPICE {expected:e}");
        close(name, actual, expected, tolerance);
        let seq = power["Sequential"][name].number();
        let comb = power["Combinational"][name].number();
        assert!(seq > 0. && comb > 0.);
        close(name, seq + comb, actual, 1e-6);
    }
}

#[test]
fn liberty_and_audit_bytes_match_across_worker_counts() {
    let (one, serial) = Case::new().run(SPEC, &["--power", "--threads", "1"]);
    let (four, parallel) = &*FOUR;
    assert!(one == *four, "Liberty differs between one and four workers");
    let sha = hex(&sha256_bytes(one.as_bytes()));
    assert_eq!(
        json::parse(&serial)["summary"]["liberty_sha256"].string(),
        sha
    );

    let audit = |text: &str, threads| {
        let doc = json::parse(text);
        assert_eq!(doc["provenance"]["threads"].number(), threads);
        assert_eq!(doc["determinism"]["thread_count"].number(), threads);
        let [artifact] = doc["artifacts"].array() else {
            panic!("expected exactly one Liberty artifact");
        };
        assert_eq!(artifact["sha256"].string(), sha);
        assert_eq!(artifact["bytes"].number(), one.len() as f64);
        let path = artifact["path"].string();
        assert_eq!(std::path::Path::new(path).file_name().unwrap(), "cell.lib");
        // Each run owns a different temporary output directory.
        result::serial_provenance(text).replace(&path.replace('\\', "\\\\"), "cell.lib")
    };
    assert!(
        audit(&serial, 1.) == audit(parallel, 4.),
        "audit differs across workers"
    );
    let payload1 = serial.split_once(r#""summary":"#).unwrap().1;
    println!(
        "1T/4T Liberty SHA-256 {sha}, {} identical audit bytes",
        payload1.len()
    );
}

#[test]
fn inverter_energy_conservation_and_invalid_deck_guards() {
    let dir = Case::new();
    let spec = r#"cell = "INV"
netlist = "inv.sp"
vdd = 1.1
slews_ps = [30]
loads_ff = [12]
max_step_ps = 0.1
settle_ps = 250
"#;
    // The shunt makes static energy appreciable. Characterize isolated
    // edges, then integrate a continuous pulse at half the maximum step.
    let cell = "x1 a y vdd inv\nrleak vdd 0 1meg\n";
    let deck = dir.0.join("inv.sp");
    fs::write(&deck, format!("{CMOS}{cell}.end\n")).unwrap();
    let (lib, _) = dir.run(spec, &["--power"]);
    let transient = format!(
        r#"{cell}vdd vdd 0 1.1
va a 0 pulse(0 1.1 75p 50p 50p 450p 1n)
cl y 0 12f
.tran 1p 1n 0 0.05p
.meas tran fall integ i(vdd) from=0 to=500p
.meas tran rise integ i(vdd) from=500p to=1n
.meas tran leak find i(vdd) at=0
.end
"#
    );
    let sim = simulate(&dir, &transient, "trbdf2");
    let m = &sim["runs"].array()[0]["measurements"];
    let work = |edge: &str| -VDD * (m[edge].number() - m["leak"].number() * 500e-12);
    let [rise, fall] = ["rise", "fall"]
        .map(|edge| table::<1, 1>(&lib, &format!("{edge}_power (energy)"))[0][0] * 1e-12);
    let load = 12e-15 * VDD * VDD;
    // The rail supplies CV² on rise and zero load energy on fall. Averaged
    // over both transitions the external term is ½ CV² per edge.
    close("rise energy", rise, work("rise") - load, 5e-5);
    close("fall energy", fall, work("fall"), 5e-5);
    let mean = (work("rise") + work("fall")) / 2. - 0.5 * load;
    let published = (rise + fall) / 2.;
    println!("mean internal energy (J): Liberty {published:e}, SPICE {mean:e}");
    close("mean internal energy", published, mean, 5e-5);

    for (bad, expected) in [
        ("M1 y a vdd vdd broken w=1u l=0.1u", "missing model"),
        ("R1 y 0 1k\nR2 vdd 0 1k", "missing cell terminal a"),
        (
            "R1 a 0 1k\nR2 y 0 1k\nR3 vdd 0 1k",
            "incomplete output swing",
        ),
        (
            "R1 a 0 1k\nR2 y 0 1k\nI1 0 vdd 1m",
            "invalid VDD leakage power",
        ),
    ] {
        fs::write(&deck, format!("* invalid cell\n{bad}\n.end\n")).unwrap();
        let out = dir.command(spec).arg("--power").output().unwrap();
        let err = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.code(), Some(4), "{err}");
        assert!(!err.contains("panicked"), "{err}");
        let report = json::parse(&String::from_utf8(out.stdout).unwrap());
        assert_eq!(report["status"].string(), "ERROR");
        assert!(
            report["summary"]["error"].string().contains(expected),
            "{err}"
        );
        assert!(
            fs::read_to_string(dir.0.join("cell.lib")).unwrap() == lib,
            "{expected} replaced the good library"
        );
    }
}
