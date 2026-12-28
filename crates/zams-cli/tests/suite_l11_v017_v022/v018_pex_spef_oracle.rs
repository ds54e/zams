// SPDX-License-Identifier: Apache-2.0
//! Black-box SPEF import, DSPF reimport and coupled MOS waveform checks.
#![forbid(unsafe_code)]

#[allow(dead_code)] // Shared test reader also supports numeric arrays.
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    fs,
    path::{Path, PathBuf},
    process::Command,
};

struct Bench(PathBuf);

impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn run(cmd: &mut Command) -> String {
    let output = cmd.output().unwrap();
    assert!(
        output.status.success(),
        "{cmd:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

impl Bench {
    fn new(spef: &str) -> Self {
        let dir = test_dir::create("spef-oracle");
        fs::write(dir.join("route.spef"), spef).unwrap();
        Self(dir)
    }

    fn oracle(&self, spice: bool) -> String {
        let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/spef_oracle.py");
        let mut cmd = Command::new("python3");
        cmd.current_dir(&self.0).arg(script).arg("route.spef");
        if spice {
            cmd.arg("--emit-spice");
        }
        run(&mut cmd)
    }

    fn cli(&self, args: &[&str]) -> String {
        run(Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args))
    }

    fn export(&self, src: &str, dst: &str) -> String {
        let report = self.cli(&[
            "pdk",
            "rc",
            "--netlist",
            src,
            "--reduce",
            dst,
            "--rtol",
            "0",
            "--threads",
            "1",
        ]);
        assert!(report.contains("eliminated=0 "), "{report}");
        fs::read_to_string(self.0.join(dst)).unwrap()
    }
}

#[test]
fn parasitic_branches_reach_undeclared_internal_nets() {
    let b = Bench::new("");
    fs::write(
        b.0.join("host.sp"),
        "partial extraction
V1 in 0 dc 1 ac 1
R0 in 0 1k
X1 out cell
R2 out 0 1k
.subckt cell o
R1 mid o 1k
R3 mid 0 1k
.ends
.ac lin 1 1g 1g
.op
.end",
    )
    .unwrap();
    for (file, header, capacitor, resistor, declaration) in [
        (
            "route.spef",
            "*DIVIDER /\n*DELIMITER :\n*C_UNIT 1 PF\n*R_UNIT 1 OHM\n*D_NET in 1\n",
            "*CAP\n1 in:1 x1/mid 1\n*RES\n1 in in:1 10\n*END\n",
            "*RES\n1 in in:1 10\n2 in:1 x1/mid 10\n*END\n",
            "*D_NET x1/mid 0\n*END\n",
        ),
        (
            "route.dspf",
            "*|DIVIDER /\n*|NET in 0\nR0 in in:1 10\n",
            "C1 in:1 x1/mid 1p\n",
            "R1 in:1 x1/mid 10\n",
            "*|NET x1/mid 0\n",
        ),
    ] {
        for (branch, args) in [
            (
                capacitor,
                &["ac", "host.sp", "--probe", "v(out)", "--parasitics", file][..],
            ),
            (resistor, &["op", "host.sp", "--parasitics", file][..]),
        ] {
            let run = |extra: &str| {
                fs::write(b.0.join(file), format!("{header}{branch}{extra}")).unwrap();
                b.cli(args)
            };
            let actual = run("");
            assert_eq!(actual, run(declaration));
            if args[0] == "op" {
                let v: f64 = actual
                    .lines()
                    .nth(1)
                    .unwrap()
                    .split(',')
                    .nth(1)
                    .unwrap()
                    .parse()
                    .unwrap();
                assert!((v - 50. / 103.).abs() < 1e-12, "{actual}");
            }
        }
    }
}

// One mapped bus bit per net. Each has a parallel via pair, distributed
// ground capacitance and mirrored coupling to the next bit at an inner tap.
fn routed(bits: usize, taps: usize, kilo: bool) -> String {
    let (cu, ru, r) = if kilo {
        ("PF", "KOHM", "0.128")
    } else {
        ("FF", "OHM", "128")
    };
    let cap = |ff: usize| {
        if kilo {
            format!("{ff}e-3")
        } else {
            ff.to_string()
        }
    };
    let mut s = format!(
        r#"*SPEF "IEEE 1481-1998"
*DESIGN "bus // routing"
*DIVIDER /
*DELIMITER :
*BUS_DELIMITER [ ]
*T_UNIT 1 NS
*C_UNIT 1 {cu}
*R_UNIT 1 {ru}
*L_UNIT 1 HENRY
/* extractor
   mapping */
*NAME_MAP
*999 G
"#
    );
    for i in 0..bits {
        writeln!(s, "*{} data\\[{i}\\]\n*{} M{i}", i + 1, 1000 + i).unwrap();
    }
    s.push_str("*PORTS\n");
    for i in 1..=bits {
        writeln!(s, "*{i} I *C {i} 0").unwrap();
    }
    for i in 1..=bits {
        let pin = format!("*{}:*999", 999 + i);
        let count = taps + 2;
        let neighbours = (i - 1..=i + 1).filter(|&j| j != 0 && j != i && j <= bits);
        let total = count * (i + 1) + neighbours.clone().count() * 3;
        writeln!(
            s,
            "*D_NET *{i} {}\n*CONN\n*P *{i} I *C {i} 0\n*I {pin} I *D nfet\n*CAP",
            cap(total)
        )
        .unwrap();
        let nodes: Vec<_> = std::iter::once(format!("*{i}"))
            .chain((1..=taps).map(|j| format!("*{i}:{j}")))
            .chain([pin])
            .collect();
        for (j, a) in nodes.iter().enumerate() {
            writeln!(s, "{} {a} {} // shunt", j + 1, cap(i + 1)).unwrap();
        }
        for (j, k) in neighbours.enumerate() {
            writeln!(s, "{} *{i}:1 *{k}:1 {}", count + j + 1, cap(3)).unwrap();
        }
        s.push_str("*RES\n");
        for (j, pair) in nodes.windows(2).enumerate() {
            writeln!(s, "{} {} {} {r}", j + 1, pair[0], pair[1]).unwrap();
        }
        writeln!(s, "{count} *{i}:1 *{i} {r}\n*END").unwrap();
    }
    s
}

// Compare undirected edges in SI. Exact structural export combines
// parallel conductances, so check the unmerged counts separately.
type Edges = BTreeMap<(char, String, String), f64>;

fn edges(text: &str) -> Edges {
    let mut graph = Edges::new();
    for line in text.lines().filter(|l| l.starts_with(['R', 'C'])) {
        let mut fields = line.split_whitespace();
        let kind = fields.next().unwrap().chars().next().unwrap();
        let mut nodes = [fields.next().unwrap(), fields.next().unwrap()];
        nodes.sort();
        let x: f64 = fields.next().unwrap().parse().unwrap();
        assert!(fields.next().is_none() && x.is_finite() && x > 0.);
        *graph
            .entry((kind, nodes[0].into(), nodes[1].into()))
            .or_default() += if kind == 'R' { x.recip() } else { x };
    }
    graph
}

fn verify_ingest(bench: &Bench, node_count: usize) {
    let summary = json::parse(&bench.oracle(false));
    let count = |k: &str| summary[k].number() as usize;
    assert_eq!(count("node_count"), node_count);
    let inspect = bench.cli(&["pdk", "rc", "--netlist", "route.spef"]);
    assert_eq!(
        inspect.trim(),
        format!(
            "nodes={} resistors={} capacitors={}",
            count("node_count"),
            count("res_count"),
            count("grounded_cap_count") + count("coupling_cap_count")
        )
    );
    let dspf = bench.export("route.spef", "route.dspf");
    let graph = edges(&dspf);
    let flat = bench.oracle(true);
    assert_eq!(graph, edges(&flat));
    assert_eq!(
        flat.lines().filter(|l| l.starts_with('R')).count(),
        count("res_count")
    );
    let pins: BTreeSet<_> = dspf
        .lines()
        .filter_map(|s| s.strip_prefix("+ "))
        .flat_map(str::split_whitespace)
        .collect();
    assert_eq!(pins.len(), count("pin_count"));
    assert!(pins
        .iter()
        .copied()
        .eq(summary["pins"].array().iter().map(Json::string)));

    // Follow resistive connectivity from the DSPF instance annotations.
    // NET header capacitances are metadata and can be zero on export.
    let mut links = BTreeMap::<&str, Vec<&str>>::new();
    for (kind, a, b) in graph.keys() {
        if *kind == 'R' {
            links.entry(a).or_default().push(b);
            links.entry(b).or_default().push(a);
        }
    }
    let mut owner = "";
    let mut owners = BTreeMap::new();
    let mut totals = BTreeMap::new();
    for line in dspf.lines() {
        if let Some(fields) = line.strip_prefix("*|NET ") {
            owner = fields.split_whitespace().next().unwrap();
            totals.insert(owner, 0.);
        }
        if let Some(fields) = line.strip_prefix("*|I (") {
            let mut visit = vec![fields.split_whitespace().next().unwrap()];
            while let Some(node) = visit.pop() {
                if let Some(prev) = owners.insert(node, owner) {
                    assert_eq!(prev, owner);
                } else {
                    visit.extend(&links[node]);
                }
            }
        }
    }
    let mut grounded = 0;
    let mut mutual = 0;
    for ((kind, a, b), c) in &graph {
        if *kind == 'C' {
            if a == "0" {
                grounded += 1;
            } else {
                mutual += 1;
            }
            for node in [a, b].into_iter().filter(|n| n.as_str() != "0") {
                *totals.get_mut(owners[node.as_str()]).unwrap() += c;
            }
        }
    }
    assert_eq!(grounded, count("grounded_cap_count"));
    assert_eq!(mutual, count("coupling_cap_count"));
    assert_eq!(totals.len(), count("net_count"));
    for (net, actual) in totals {
        let expected = &summary["nets"][net];
        let net_pins: Vec<_> = pins.iter().copied().filter(|p| owners[p] == net).collect();
        assert_eq!(net_pins.len(), expected["pin_count"].number() as usize);
        assert!(net_pins
            .into_iter()
            .eq(expected["pins"].array().iter().map(Json::string)));
        let c = expected["total_c_farads"].number();
        assert!((actual - c).abs() <= 1e-9 * c, "{net}: {actual} vs {c}");
        assert!((expected["declared_c_farads"].number() - c).abs() <= 1e-9 * c);
    }
}

#[test]
fn g1_route_and_openlane_bus() {
    verify_ingest(&Bench::new(include_str!("../../examples/route.spef")), 2);
    for kilo in [false, true] {
        verify_ingest(&Bench::new(&routed(8, 12, kilo)), 113);
    }
}

#[test]
fn g1_mapped_hierarchy_and_typical_corner() {
    let bench = Bench::new(
        r#"*SPEF "IEEE 1481-1998"
*DIVIDER /
*DELIMITER |
*BUS_DELIMITER < >
*C_UNIT 1 FF
*R_UNIT 1 KOHM
*NAME_MAP
*1 Xtop
*2 Xcell
*3 A\|B
*4 din\<5\>
*PORTS
*4 I *C 0 0
*D_NET *4 1:5:9
*CONN
*P *4 I
*I *1/*2|*3 I *L 0
*CAP
1 *4 1:2:3
2 *1/*2|*3 3
*RES
1 *4 *1/*2|*3 0.1:0.25:0.5
*END
"#,
    );
    let report = bench.oracle(false);
    assert_eq!(report, bench.oracle(false));
    let parsed = json::parse(&report);
    assert_eq!(parsed["total_r_ohms"].number(), 250.);
    assert!((parsed["total_c_farads"].number() - 5e-15).abs() < 1e-29);
    assert_eq!(parsed["pins"].array()[1].string(), "xtop/xcell|a|b");
    verify_ingest(&bench, 3);
}

#[test]
fn g1_fifty_thousand_signal_nodes() {
    verify_ingest(&Bench::new(&routed(50, 998, false)), 50_001);
}

// The extracted imports bind M0:G etc. themselves. The independent flat
// deck connects the gates explicitly. Gate bleeds keep DC sensitive to R.
fn mos_host(bits: usize, flat: bool) -> String {
    let mut deck = String::from("Coupled bus receivers\n.model nfet nmos level=1 vto=0.42 kp=90u lambda=0.03\nVdd dd 0 1.8\n");
    for i in 0..bits {
        let gate = if flat {
            format!("m{i}:g")
        } else {
            format!("data[{i}]")
        };
        let (lo, hi) = if i % 2 == 0 {
            ("1.2", "0.1")
        } else {
            ("0.1", "1.2")
        };
        writeln!(
            deck,
            "V{i} data[{i}] 0 pulse({lo} {hi} {}p 10p 10p 200p 500p)
Rbias{i} m{i}:g 0 8k
Rload{i} dd out{i} 4k
M{i} out{i} {gate} 0 0 nfet w=4u l=0.5u
Cload{i} out{i} 0 20f",
            50 + 5 * i
        )
        .unwrap();
    }
    if flat {
        deck.push_str(".include flat.inc\n");
    }
    deck.push_str(".tran 5p 1n\n.end\n");
    deck
}

fn waveform(bench: &Bench, file: Option<&str>, mode: &str, threads: &str, bits: usize) -> Vec<u8> {
    let mut probes = String::from("v(dd),i(vdd)");
    for i in 0..bits {
        write!(
            probes,
            ",v(data[{i}]),v(data[{i}]:1),v(m{i}:g),v(out{i}),i(v{i})"
        )
        .unwrap();
    }
    fs::write(bench.0.join("dut.sp"), mos_host(bits, file.is_none())).unwrap();
    let mut args = vec![
        mode,
        "--netlist",
        "dut.sp",
        "--threads",
        threads,
        "--probe",
        &probes,
        "--raw-out",
        "trace.raw",
    ];
    if let Some(rc) = file {
        args.extend(["--parasitics", rc]);
    }
    if mode == "dc" {
        args.extend([
            "--source", "v0", "--start", "0", "--stop", "1.5", "--step", "0.025",
        ]);
    }
    let raw = bench.0.join("trace.raw");
    if raw.exists() {
        fs::remove_file(&raw).unwrap();
    }
    bench.cli(&args);
    let bytes = fs::read(raw).unwrap();
    let tag = b"Binary:\n";
    let offset = bytes.windows(tag.len()).position(|s| s == tag).unwrap() + tag.len();
    let data = &bytes[offset..];
    let row = 8 * (2 + 5 * bits + usize::from(mode != "op"));
    assert_eq!(data.len() % row, 0);
    assert!(data
        .as_chunks::<8>()
        .0
        .iter()
        .all(|&x| f64::from_le_bytes(x).is_finite()));
    if mode != "op" {
        assert!(data.len() >= 50 * row);
        // The first column holds the sweep coordinate or time.
        let column = 1 + probes.split(',').position(|p| p == "v(out0)").unwrap();
        let mut out = data
            .chunks_exact(row)
            .map(|s| f64::from_le_bytes(s.as_chunks::<8>().0[column]));
        let start = out.next().unwrap();
        assert!(out.any(|v| (v - start).abs() > 0.5));
    } else {
        assert_eq!(data.len(), row);
    }
    bytes
}

#[test]
fn g6_dspf_reimport_and_independent_spice_op() {
    let bench = Bench::new(&routed(4, 1, true));
    let flat = bench.oracle(true);
    fs::write(bench.0.join("flat.inc"), &flat).unwrap();
    let first = bench.export("route.spef", "route.dspf");
    let second = bench.export("route.dspf", "again.dspf");
    assert_eq!(edges(&first), edges(&flat));
    assert_eq!(edges(&second), edges(&first));
    let terminals = |text: &str| {
        text.lines()
            .filter(|l| l.starts_with("+ ") || l.starts_with("*|I ") || l.starts_with("*|NET "))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    assert_eq!(terminals(&second), terminals(&first));
    let direct = waveform(&bench, Some("route.spef"), "op", "1", 4);
    for file in [Some("route.dspf"), None] {
        assert!(
            direct == waveform(&bench, file, "op", "1", 4),
            "DC mismatch for {file:?}"
        );
    }
}

#[test]
fn g5_coupled_mos_zero_ulp_across_workers() {
    let bench = Bench::new(&routed(16, 1, false));
    for mode in ["op", "dc", "sim"] {
        let trace = |threads| waveform(&bench, Some("route.spef"), mode, threads, 16);
        let serial = trace("1");
        for threads in ["4", "8"] {
            assert!(serial == trace(threads), "{mode} changed at {threads}T");
        }
    }
}
