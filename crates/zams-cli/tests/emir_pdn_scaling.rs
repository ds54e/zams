//! Exercise the full EMIR path on unreduced SPEF meshes. Explicit PDN modes
//! solve one right-hand side and use the thread budget for the residual check.
#[path = "support/variation.rs"]
#[allow(dead_code)]
mod support;

use std::{fmt::Write, fs, process::Command};
use support::{
    json::{parse, Json},
    Fixture,
};

struct Grid {
    deck: Fixture,
    nodes: usize,
    edges: Vec<(usize, usize, f64)>,
    transient: bool,
}

fn load_ua(i: usize) -> usize {
    5 + i * 37 % 23
}

fn mesh(width: usize, height: usize, transient: bool) -> Grid {
    let nodes = width * height;
    let mut spice = String::from("Distributed PDN\nVpad vdd 0 1\n");
    let total_ff = if transient { 2 * nodes } else { 0 };
    let mut spef = format!("*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET vdd {total_ff}\n");
    if transient {
        spef.push_str("*CAP\n");
        for i in 0..nodes {
            writeln!(spef, "{} n{i} 2", i + 1).unwrap();
        }
    }
    spef.push_str("*RES\n");
    // One pad contact per 25 x 25 cells. The pad is outside the free rows.
    let mut edges = Vec::with_capacity(2 * nodes);
    for i in 0..nodes {
        writeln!(spice, "I{i} n{i} 0 {}u", load_ua(i)).unwrap();
        let (x, y) = (i % width, i / width);
        let mut wire = |from, r| {
            edges.push((from, i, r));
            let p = if from == nodes {
                "vdd".into()
            } else {
                format!("n{from}")
            };
            writeln!(spef, "{} {p} n{i} {r} W=1u L=10u layer=M1", edges.len()).unwrap();
        };
        if x % 25 == 12 && y % 25 == 12 {
            wire(nodes, 0.0625);
        }
        if x > 0 {
            wire(i - 1, 0.125);
        }
        if y > 0 {
            wire(i - width, 0.25);
        }
    }
    assert_eq!(edges.len(), 2 * nodes - width - height + nodes / (25 * 25));
    spef.push_str("*END\n");
    spice.push_str(if transient {
        ".tran 100p 1n\n.end\n"
    } else {
        ".op\n.end\n"
    });
    let deck = Fixture::new(&spice);
    fs::write(deck.0.join("grid.spef"), spef).unwrap();
    fs::write(
        deck.0.join("metal.toml"),
        "[M1]\navg=\"20 mA/um\"\nrms=\"20 mA/um\"\npeak=\"20 mA/um\"\n",
    )
    .unwrap();
    Grid {
        deck,
        nodes,
        edges,
        transient,
    }
}

impl Grid {
    fn run(&self, solver: &str, threads: &str) -> String {
        // Bound the entire Linux child, including extraction and JSON. Leave
        // room for the executable and allocator arenas plus 8 KiB/free node.
        let exe = env!("CARGO_BIN_EXE_zams");
        let mut cmd = if cfg!(target_os = "linux") {
            let bytes = (512 << 20) + self.nodes * 8192;
            let mut cmd = Command::new("prlimit");
            cmd.arg(format!("--as={bytes}")).args(["--", exe]);
            cmd
        } else {
            Command::new(exe)
        };
        let out = cmd
            .current_dir(&self.deck.0)
            .args([
                "emir",
                "--netlist",
                "test.sp",
                "--spef",
                "grid.spef",
                "--pad",
                "vdd",
                "--limits",
                "metal.toml",
                "--json",
                "--pdn-solver",
                solver,
                "--threads",
                threads,
            ])
            .output()
            .unwrap();
        let text = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            out.status.code(),
            Some(if self.transient { 0 } else { 5 }),
            "{solver} {threads}T {} nodes, stderr {} {text:.1024}",
            self.nodes,
            String::from_utf8_lossy(&out.stderr),
        );
        // Bound the serialized report on every platform, including Windows.
        assert!(text.len() <= 4096 + self.edges.len() * 384);
        text
    }

    fn certify(&self, solver: &str) -> Vec<(f64, f64)> {
        let one = self.run(solver, "1");
        assert!(
            one == self.run(solver, "4"),
            "{solver} JSON changed with thread count on {} nodes, transient={}",
            self.nodes,
            self.transient
        );
        let doc = parse(&one);
        drop(one);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(
            doc["status"].string(),
            if self.transient {
                "PASS"
            } else {
                "INCONCLUSIVE"
            }
        );
        let s = &doc["summary"];
        assert_eq!(s["pdn_solver"].string(), solver);
        assert!(matches!(s["certified"], Json::True));
        let residual = s["residual"].number();
        assert!(
            (0. ..=1e-12).contains(&residual),
            "{solver} residual {residual:e}"
        );
        let iterations = s["iterations"].number();
        assert!(iterations >= if solver == "amg" { 2. } else { 1. });
        eprintln!(
            "{} nodes, transient={}, {solver}, {iterations} iterations, residual {residual:e}",
            self.nodes, self.transient
        );
        assert!(matches!(
            (&s["time_resolved"], self.transient),
            (Json::True, true) | (Json::False, false)
        ));

        let wires = s["segments"].array();
        assert_eq!(wires.len(), self.edges.len());
        let mut incoming = vec![0.; self.nodes + 1];
        let mut drops = vec![None; self.nodes + 1];
        drops[self.nodes] = Some(0.);
        let mut result = Vec::with_capacity(wires.len());
        for (k, (wire, &(p, n, r))) in wires.iter().zip(&self.edges).enumerate() {
            assert_eq!(wire["segment_id"].string(), (k + 1).to_string());
            assert_eq!(wire["net"].string(), "vdd");
            assert_eq!(wire["r_ohm"].number(), r);
            let current = wire["i_avg_a"].number();
            let drop = wire["v_drop_v"].number();
            assert!(drop > 0. && drop < 1.);
            if self.transient {
                // Constant drives leave every capacitor at its DC voltage.
                assert_eq!(wire["status"].string(), "PASS");
                assert_eq!(wire["i_rms_a"].number(), current.abs());
                assert_eq!(wire["i_peak_a"].number(), current.abs());
            } else {
                assert_eq!(wire["status"].string(), "UNKNOWN");
                assert!(matches!(wire["i_rms_a"], Json::Null));
                assert!(matches!(wire["i_peak_a"], Json::Null));
            }
            // The reported drop is the larger endpoint drop. Recover both
            // from signed I*R and check all paths to each node agree.
            for (node, dv) in [(p, current * r), (n, -current * r)] {
                let inferred = drop - dv.max(0.);
                close(
                    "node drop",
                    node,
                    *drops[node].get_or_insert(inferred),
                    inferred,
                );
            }
            incoming[p] -= current;
            incoming[n] += current;
            result.push((current, drop));
        }
        // Independent KCL at every node, including the total pad current.
        for (i, &amps) in incoming[..self.nodes].iter().enumerate() {
            close("node current", i, amps, load_ua(i) as f64 * 1e-6);
        }
        close(
            "pad current",
            self.nodes,
            -incoming[self.nodes],
            (0..self.nodes).map(load_ua).sum::<usize>() as f64 * 1e-6,
        );
        result
    }
}

fn close(metric: &str, index: usize, a: f64, b: f64) {
    assert!(
        (a - b).abs() <= 1e-12,
        "{metric} {index} differs by {:e} ({a:e} vs {b:e})",
        (a - b).abs()
    );
}

#[test]
fn emir_pdn_scaling_40k_and_100k() {
    // Serialize the large cases and keep only compact per-wire reference data.
    for (width, height) in [(200, 200), (400, 250)] {
        let dc = mesh(width, height, false);
        let reference = dc.certify("ldlt");
        let rc = mesh(width, height, true);
        for (grid, solver) in [(&dc, "amg"), (&rc, "ldlt"), (&rc, "amg")] {
            let actual = grid.certify(solver);
            assert_eq!(actual.len(), reference.len());
            for (k, (&(i, v), &(expected_i, expected_v))) in
                actual.iter().zip(&reference).enumerate()
            {
                close("segment current", k + 1, i, expected_i);
                close("segment drop", k + 1, v, expected_v);
            }
        }
    }
}
