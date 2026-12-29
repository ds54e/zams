//! Exercise the public Liberty path including process selection and publication.
#[allow(dead_code)]
#[path = "support/oracle.rs"]
mod oracle;

#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{collections::BTreeSet, fmt::Write, fs, path::PathBuf, process::Command};

const CELLS: &[(&str, usize)] = &[
    ("AND2", 2),
    ("AND3", 3),
    ("AOI21", 3),
    ("AOI22", 4),
    ("BUF", 1),
    ("INVX4", 1),
    ("MAJ3", 3),
    ("MUX2", 3),
    ("NAND3", 3),
    ("NAND4", 4),
    ("NOR3", 3),
    ("NOR4", 4),
    ("OAI21", 3),
    ("OAI22", 4),
    ("OR2", 2),
    ("OR3", 3),
    ("XNOR2", 2),
    ("XOR2", 2),
];
const PVT: [(&str, f64, i32); 3] = [("SS", 0.9, 125), ("TT", 1., 25), ("FF", 1.1, -40)];
const PINS: [&str; 4] = ["A", "B", "C", "D"];

fn expected(name: &str, m: usize) -> bool {
    let [a, b, c, d] = [1, 2, 4, 8].map(|bit| m & bit != 0);
    match name {
        "AND2" => a && b,
        "AND3" => a && b && c,
        "AOI21" => !(a && b || c),
        "AOI22" => !(a && b || c && d),
        "BUF" => a,
        "INVX4" => !a,
        "MAJ3" => (m & 7).count_ones() >= 2,
        "MUX2" => {
            if c {
                b
            } else {
                a
            }
        }
        "NAND3" => !(a && b && c),
        "NAND4" => !(a && b && c && d),
        "NOR3" => !(a || b || c),
        "NOR4" => !(a || b || c || d),
        "OAI21" => !((a || b) && c),
        "OAI22" => !((a || b) && (c || d)),
        "OR2" => a || b,
        "OR3" => a || b || c,
        "XNOR2" => a == b,
        "XOR2" => a != b,
        _ => panic!("unexpected cell {name}"),
    }
}

struct Fixture(PathBuf);
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Fixture {
    fn new() -> Self {
        let dir = test_dir::create("char-subckt");
        fs::write(
            dir.join("cells.sp"),
            include_str!("characterize_subckt/cells.sp"),
        )
        .unwrap();
        fs::write(
            dir.join("models.sp"),
            include_str!("characterize_subckt/models.sp"),
        )
        .unwrap();
        Self(dir)
    }

    fn run(&self, spec: &str, threads: usize, code: i32) -> String {
        fs::write(self.0.join("spec.toml"), spec).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args([
                "char",
                "--liberty",
                "spec.toml",
                "--out",
                "std.lib",
                "--format",
                "json",
                "--threads",
                &threads.to_string(),
            ])
            .output()
            .unwrap();
        let result = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            out.status.code(),
            Some(code),
            "{result} {}",
            String::from_utf8_lossy(&out.stderr)
        );
        result
    }

    // One ngspice operating point covers the whole cell bank. If the
    // external executable is absent we still require the native SPICE
    // operating points, the Boolean oracle and all serialized Liberty checks.
    fn spice(&self, corner: &str, vdd: f64, temp: i32) {
        let mut deck = format!("* truth oracle\n.lib models.sp {corner}\n.include cells.sp\n.temp {temp}\nVrail vdd 0 {vdd}\n");
        for pin in PINS {
            writeln!(deck, "V{pin} {pin} 0 0").unwrap();
        }
        for (i, &(name, n)) in CELLS.iter().enumerate() {
            writeln!(deck, "X{i} {} z{i} vdd 0 {name}", PINS[..n].join(" ")).unwrap();
        }
        deck.push_str(".control\n");
        for m in 0..16 {
            for (i, pin) in PINS.iter().enumerate() {
                writeln!(
                    deck,
                    "alter V{pin} = {}",
                    if m & (1 << i) == 0 { 0. } else { vdd }
                )
                .unwrap();
            }
            deck.push_str("op\n");
            for i in 0..CELLS.len() {
                writeln!(deck, "print v(z{i})").unwrap();
            }
        }
        deck.push_str("quit\n.endc\n.end\n");
        fs::write(self.0.join("dc.sp"), deck).unwrap();
        let Some(ngspice) = oracle::ngspice() else {
            eprintln!("ngspice unavailable, using native DC checks");
            return;
        };
        let out = Command::new(ngspice)
            .current_dir(&self.0)
            .args(["-n", "-b", "dc.sp"])
            .output()
            .unwrap();
        let log = String::from_utf8(out.stdout).unwrap();
        assert!(
            out.status.success(),
            "{log} {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let mut rows = log.lines().filter(|l| l.starts_with("v(z"));
        for m in 0..16 {
            for (i, &(name, _)) in CELLS.iter().enumerate() {
                let v: f64 = rows
                    .next()
                    .unwrap()
                    .strip_prefix(&format!("v(z{i}) ="))
                    .unwrap()
                    .trim()
                    .parse()
                    .unwrap();
                assert!(
                    (v / vdd - f64::from(expected(name, m))).abs() < 0.01,
                    "ngspice {corner} {name} {m}: {v}"
                );
            }
        }
        assert!(rows.next().is_none());
    }
}

// Independent evaluation of the serialized, parenthesized expression.
fn function(text: &str, mask: usize) -> bool {
    fn term(tokens: &mut impl Iterator<Item = u8>, m: usize) -> bool {
        match tokens.next().unwrap() {
            b'!' => !term(tokens, m),
            b'(' => {
                let a = term(tokens, m);
                let op = tokens.next().unwrap();
                let b = term(tokens, m);
                assert_eq!(tokens.next(), Some(b')'));
                match op {
                    b'&' => a && b,
                    b'|' => a || b,
                    _ => panic!("unknown operator"),
                }
            }
            pin @ b'A'..=b'F' => m & (1 << (pin - b'A')) != 0,
            _ => panic!("unknown terminal"),
        }
    }
    let mut tokens = text.bytes().filter(|b| !b.is_ascii_whitespace());
    let result = term(&mut tokens, mask);
    assert_eq!(tokens.next(), None);
    result
}

fn arc_headers(name: &str, n: usize) -> BTreeSet<String> {
    let mut headers = BTreeSet::new();
    for (i, pin) in PINS[..n].iter().enumerate() {
        for mask in 0..1 << n {
            let up = expected(name, mask | (1 << i));
            if up == expected(name, mask) {
                continue;
            }
            let mut attr = format!("related_pin : \"{pin}\";");
            if n > 1 {
                let condition = PINS[..n]
                    .iter()
                    .enumerate()
                    .filter(|&(k, _)| k != i)
                    .map(|(k, p)| format!("{}{p}", if mask & (1 << k) == 0 { "!" } else { "" }))
                    .collect::<Vec<_>>()
                    .join(" & ");
                write!(attr, " when : \"{condition}\";").unwrap();
            }
            let sense = if up { "positive" } else { "negative" };
            headers.insert(format!("{attr} timing_sense : {sense}_unate;"));
        }
    }
    headers
}

fn certify(lib: &str, corner: &json::Json, vdd: f64) -> Vec<f64> {
    let mut delays = vec![];
    let extracted = corner["extracted"].array();
    assert_eq!(extracted.len(), CELLS.len());
    let blocks: Vec<_> = lib.split("  cell (").skip(1).collect();
    assert_eq!(blocks.len(), CELLS.len());
    for ((&(name, n), block), cell) in CELLS.iter().zip(blocks).zip(extracted) {
        assert!(block.starts_with(&format!("{name}) {{")));
        assert_eq!(cell["cell"].string(), name);
        assert_eq!(cell["truth"].array().len(), 1 << n);
        assert_eq!(cell["dc_v"].array().len(), 1 << n);
        assert!(cell["inputs"]
            .array()
            .iter()
            .map(json::Json::string)
            .eq(PINS[..n].iter().copied()));
        let expr = block
            .split_once("pin (Z) { direction : output; function : \"")
            .unwrap()
            .1
            .split('"')
            .next()
            .unwrap();
        assert_eq!(expr, cell["function"].string());
        for m in 0..1 << n {
            let want = expected(name, m);
            assert_eq!(function(expr, m), want, "{name} {m}: {expr}");
            assert_eq!(cell["truth"].at(m), f64::from(want));
            assert!((cell["dc_v"].at(m) / vdd - f64::from(want)).abs() < 0.01);
        }
        let mut headers = arc_headers(name, n);
        assert_eq!(cell["timing_groups"].number(), headers.len() as f64);
        for arc in block.split("timing () { ").skip(1) {
            let header = arc.lines().next().unwrap();
            assert!(headers.remove(header), "unexpected {name} {header}");
            for kind in [
                "cell_rise",
                "cell_fall",
                "rise_transition",
                "fall_transition",
            ] {
                let raw = arc
                    .split_once(&format!("{kind} (delay) {{ values ("))
                    .unwrap()
                    .1
                    .split_once(");")
                    .unwrap()
                    .0;
                let values: Vec<f64> = raw
                    .split([',', '"', '\\', ' ', '\n'])
                    .filter(|s| !s.is_empty())
                    .map(|v| v.parse().unwrap())
                    .collect();
                assert_eq!(values.len(), 4);
                assert!(
                    values.iter().all(|v| v.is_finite() && *v > 0.),
                    "{name} {header} {kind} {values:?}"
                );
                assert!(
                    values.as_chunks::<2>().0.iter().all(|row| row[1] > row[0])
                        && values[2] > values[0]
                        && values[3] > values[1],
                    "{name} {header} {kind} {values:?}"
                );
                if kind.starts_with("cell") {
                    delays.extend(values);
                }
            }
        }
        assert!(headers.is_empty(), "missing {name} arcs {headers:?}");
    }
    assert_eq!(corner["timing_points"].number(), delays.len() as f64);
    delays
}

#[test]
fn characterize_static_cmos_truth_arcs_three_corners_and_worker_determinism() {
    let f = Fixture::new();
    let config = include_str!("characterize_subckt/library.toml");
    let serial = f.run(config, 1, 0);
    let summary = json::parse(&serial);
    let points = summary["payload"]["corners"].array();
    assert_eq!(points.len(), PVT.len());
    let mut previous: Option<Vec<f64>> = None;
    let mut models = vec![];
    for ((name, vdd, temp), corner) in PVT.into_iter().zip(points) {
        f.spice(name, vdd, temp);
        let file = format!("std.{name}.lib");
        assert_eq!(corner["name"].string(), name);
        assert_eq!(corner["artifact"].string(), file);
        let lib = fs::read_to_string(f.0.join(&file)).unwrap();
        assert!(lib.contains(&format!("default_operating_conditions : {name};")));
        assert!(lib.contains(&format!("nom_temperature : {temp};")));
        assert!(lib.contains(&format!("nom_voltage : {vdd};")));
        let delays = certify(&lib, corner, vdd);
        if let Some(slower) = previous {
            assert_eq!(slower.len(), delays.len());
            for (idx, (&a, &b)) in slower.iter().zip(&delays).enumerate() {
                assert!(a > b, "{name} delay {idx}: {a} <= {b}");
            }
        }
        previous = Some(delays);
        models.push((file, lib));
    }
    let parallel = f.run(config, 4, 0);
    assert_eq!(serial.replace("\"threads\":1", "\"threads\":4"), parallel);
    for (file, before) in models {
        assert!(
            fs::read_to_string(f.0.join(&file)).unwrap() == before,
            "worker mismatch in {file}"
        );
    }
}

#[test]
fn routed_mos_polarity_drives_subcircuit_truth_and_timing() {
    let f = Fixture::new();
    let cells = "* inverter
.subckt inv1 a y vdd vss
MP y a vdd vdd pch w=2u l=0.1u
MN y a vss vss nch w=1u l=0.1u
.ends
";
    fs::write(
        f.0.join("models.sp"),
        ".lib bsim4
.model nch nmos level=54 vth0=0.42 k1=0.45 k2=-0.0186 u0=0.035 toxe=2.2n
.model pch pmos level=54 vth0=-0.42 k1=0.45 k2=-0.0186 u0=0.012 toxe=2.2n
.endl
.lib psp
.model nch psp103va type=1
.model pch psp103va type=-1
.endl
",
    )
    .unwrap();
    for (section, select) in [("bsim4", "subckts=[\"inv1\"]"), ("psp", "subckt=\"inv1\"")] {
        let mut deck = cells.to_owned();
        if section == "psp" {
            let dir = zams_cli::env_compat::osdi_dir(None).unwrap();
            let Some(lib) = [dir.join("osdi/psp103.osdi"), dir.join("psp103.osdi")]
                .into_iter()
                .find(|path| path.is_file())
            else {
                eprintln!(
                    "skipping PSP characterization, missing psp103.osdi in {}",
                    dir.display()
                );
                continue;
            };
            writeln!(deck, "pre_osdi \"{}\"", lib.display()).unwrap();
        }
        fs::write(f.0.join("cells.sp"), deck).unwrap();
        let spec = format!(
            r#"netlist="cells.sp"
{select}
slews_ps=[30,80]
loads_ff=[5,20]
[[corners]]
name="TT"
vdd=1.2
temp_c=27
model="models.sp"
section="{section}"
"#
        );
        let run = |threads| {
            let report = f.run(&spec, threads, 0);
            let lib = fs::read_to_string(f.0.join("std.TT.lib")).unwrap();
            assert!(lib.contains("function : \"!a\""));
            assert!(lib.contains("cell_rise (delay)") && lib.contains("cell_fall (delay)"));
            (report.replace("\"threads\":1", "\"threads\":4"), lib)
        };
        assert_eq!(run(1), run(4));
        eprintln!("verified {section} characterization at one and four threads");
    }
}

#[test]
fn characterize_rejects_nonstatic_drivers_and_feedback_before_publication() {
    let f = Fixture::new();
    let spec = "cell=\"Mystery\"\nnetlist=\"bad.sp\"";
    let dest = f.0.join("std.lib");
    fs::write(&dest, "previous").unwrap();
    for (pins, devices, code, cause) in [
        ("A Z", "M1 Z A VSS VSS dn", "CHAR_FLOATING", "input mask 0"),
        (
            "A B Z",
            "M1 Z A VSS VSS dn\nM2 Z B VDD VDD up",
            "CHAR_CONTENTION",
            "input mask 1",
        ),
        (
            "A Z",
            "X1 Z A mid VDD VSS nd\nX2 mid Z VDD VSS inv1",
            "CHAR_CYCLE",
            "cyclic combinational loop",
        ),
        (
            "A B Z",
            "X1 B bn VDD VSS inv1\nM1 Z B A VSS dn\nM2 Z bn A VDD up",
            "CHAR_TOPOLOGY",
            "transmission",
        ),
        (
            "A Z",
            "M1 Z missing VSS VSS dn\nM2 Z A VDD VDD up",
            "CHAR_FLOATING",
            "floating gate",
        ),
        (
            "A Z",
            "X1 A Z VDD VSS inv1\nR1 Z VSS 100",
            "CHAR_TOPOLOGY",
            "unsupported device",
        ),
    ] {
        let deck = format!(".lib models.sp tt\n.include cells.sp\n.subckt Mystery {pins} VDD VSS\n{devices}\n.ends\n.end\n");
        fs::write(f.0.join("bad.sp"), deck).unwrap();
        let report = json::parse(&f.run(spec, 4, 3));
        assert_eq!(report["status"].string(), "ERROR");
        let p = &report["payload"];
        assert!(p["error"].string().contains(cause), "{p:?}");
        assert_eq!(p["code"].string(), code);
        assert_eq!(p["object"].string(), "Mystery");
        assert_eq!(fs::read_to_string(&dest).unwrap(), "previous");
    }
}

#[test]
fn characterize_corner_selection_is_physical_and_preserves_old_files_on_error() {
    let f = Fixture::new();
    // At fixed VDD the threshold shift can dominate for a lightly loaded
    // inverter. Use a load where the mobility reduction slows the output.
    let mut config =
        "cell=\"INVX4\"\nnetlist=\"cells.sp\"\nslews_ps=[15]\nloads_ff=[50]\nsettle_ps=250\n"
            .to_string();
    for (name, section, temp) in [("low", "ss", 25), ("high", "ff", 25), ("hot", "ff", 125)] {
        writeln!(config, "[[corners]]\nname=\"{name}\"\nvdd=1\ntemp_c={temp}\nmodel=\"models.sp\"\nsection=\"{section}\"").unwrap();
    }
    let report = json::parse(&f.run(&config, 4, 0));
    let points = report["payload"]["corners"].array();
    let delay = |i: usize| points[i]["max_delay_ps"].number();
    assert!(delay(0) > delay(1) && delay(2) > delay(1));
    let path = f.0.join("std.low.lib");
    fs::write(&path, "original").unwrap();
    for bad in [
        config.replace("name=\"hot\"", "name=\"LOW\""),
        config.replace("temp_c=125", "temp_c=-300"),
        config.replace("name=\"high\"", "name=\"../high\""),
        config.replace("section=\"ff\"", "section=\"absent\""),
    ] {
        assert_eq!(json::parse(&f.run(&bad, 1, 3))["status"].string(), "ERROR");
        assert_eq!(fs::read_to_string(&path).unwrap(), "original");
    }
}

#[test]
fn characterize_six_input_boundary_and_pin_order() {
    let f = Fixture::new();
    let spec =
        "subckt=\"renamed\"\nnetlist=\"stack.sp\"\nslews_ps=[25]\nloads_ff=[5]\nsettle_ps=250";
    for n in [6, 7] {
        let pins = ["A", "B", "C", "D", "E", "F", "G"];
        let mut deck = format!(
            ".lib models.sp tt\n.subckt renamed VGND Out {} VPWR\n",
            pins[..n].join(" ")
        );
        let mut node = "Out".to_owned();
        for (i, pin) in pins[..n].iter().enumerate() {
            let next = if i + 1 == n {
                "VGND".to_owned()
            } else {
                format!("n{i}")
            };
            writeln!(deck,"Mn{i} {node} {pin} {next} VGND dn w=6u l=0.1u\nMp{i} Out {pin} VPWR VPWR up w=1u l=0.1u").unwrap();
            node = next;
        }
        deck.push_str(".ends\n");
        fs::write(f.0.join("stack.sp"), deck).unwrap();
        let report = json::parse(&f.run(spec, 4, if n == 6 { 0 } else { 3 }));
        let p = &report["payload"];
        if n == 7 {
            assert!(p["error"].string().contains("six gate inputs"));
        } else {
            let cell = &p["extracted"].array()[0];
            assert_eq!(cell["output"].string(), "Out");
            assert_eq!(cell["truth"].array().len(), 64);
            for mask in 0..64 {
                assert_eq!(cell["truth"].at(mask), f64::from(mask != 63));
                assert_eq!(function(cell["function"].string(), mask), mask != 63);
            }
            assert_eq!(cell["timing_groups"].number(), 6.);
            assert_eq!(p["warnings"].array().len(), 6);
        }
    }
}

#[test]
fn characterize_definition_takes_precedence_over_a_matching_template_name() {
    // Despite the master and pin names, this is a combinational buffer.
    // The first stage also reverses the order of its channel terminals.
    let f = Fixture::new();
    fs::write(
        f.0.join("override.sp"),
        r#".temp 65
.SUBCKT INV VPWR clk Out VGND PARAMS: width=1u
M1 VGND clk mid VGND dn w={width} l=0.1u
M2 VPWR clk mid VPWR up w={width} l=0.1u
M3 Out mid VGND VGND dn w=1u l=0.1u
M4 Out mid VPWR VPWR up w=1u l=0.1u
Cnode mid VGND 0.6f
Cgate clk VGND 0.6f
.ENDS
.end
"#,
    )
    .unwrap();
    let models = include_str!("characterize_subckt/models.sp");
    let tt = models
        .split_once(".lib tt\n")
        .unwrap()
        .1
        .split_once(".endl tt")
        .unwrap()
        .0;
    fs::write(f.0.join("standalone.sp"), tt).unwrap();
    f.run(
        r#"cell="INV"
netlist="override.sp"
loads_ff=[5,8]
slews_ps=[25]
settle_ps=165
[[corners]]
name="whole"
vdd=1
temp_c=25
model="standalone.sp"
"#,
        4,
        0,
    );
    let lib = fs::read_to_string(f.0.join("std.whole.lib")).unwrap();
    assert!(lib.contains("nom_temperature : 25;"));
    assert!(lib.contains("pin (Out) { direction : output; function : \"clk\";"));
    assert!(lib.contains("related_pin : \"clk\"; timing_sense : positive_unate;"));
    assert!(!lib.contains("clock : true;"));
}
