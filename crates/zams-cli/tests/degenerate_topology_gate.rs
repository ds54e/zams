//! CLI topology checks, including input (3) and solve (4) failures.
use std::{
    fmt::Write as _,
    fs,
    path::PathBuf,
    process::{Command, Stdio},
    time::{Duration, Instant},
};

#[path = "support/test_dir.rs"]
mod test_dir;

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn run_deck(cards: &str, args: &[&str], code: i32) -> (String, String) {
    // Both invocations must see the same path, including in source locations.
    let dir = Scratch(test_dir::create("degenerate"));
    fs::write(
        dir.0.join("case.sp"),
        format!("* topology\n{cards}\n.end\n"),
    )
    .unwrap();
    let run = |threads: &str| {
        // A long recursion diagnostic must not fill a pipe while we poll.
        let stdout = dir.0.join("stdout");
        let stderr = dir.0.join("stderr");
        let mut child = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir.0)
            .args(args)
            .args(["--threads", threads])
            .stdin(Stdio::null())
            .stdout(fs::File::create(&stdout).unwrap())
            .stderr(fs::File::create(&stderr).unwrap())
            .spawn()
            .unwrap();
        let deadline = Instant::now() + Duration::from_secs(10);
        let status = loop {
            if let Some(status) = child.try_wait().unwrap() {
                break status;
            }
            if Instant::now() >= deadline {
                child.kill().unwrap();
                child.wait().unwrap();
                panic!("{threads}T timed out on\n{cards}");
            }
            std::thread::sleep(Duration::from_millis(1));
        };
        let err = fs::read_to_string(stderr).unwrap();
        assert_eq!(status.code(), Some(code), "{threads}T {status}: {err}");
        (fs::read_to_string(stdout).unwrap(), err)
    };
    let serial = run("1");
    assert_eq!(serial, run("4"), "output changed with thread count");
    serial
}

fn rejects(cards: &str, code: i32, expected: &[&str]) {
    let (out, err) = run_deck(cards, &["case.sp"], code);
    assert!(out.is_empty(), "{err}");
    assert!(err.contains("zams: "), "missing diagnostic: {err}");
    assert!(
        !err.contains("panicked at") && !err.contains("stack backtrace:"),
        "{err}"
    );
    for shunt in err.split("artificial shunt ").skip(1) {
        assert!(shunt.starts_with("0.0 S"), "{err}");
    }
    for &part in expected {
        assert!(err.contains(part), "missing {part:?}: {err}");
    }
}

#[test]
fn conflicting_parallel_voltage_sources() {
    rejects(
        "V1 out 0 1\nV2 out 0 2\n.op",
        4,
        &["ideal constraint conflict", "v1 [row", "v2 [row"],
    );
}

#[test]
fn voltage_source_shorted_by_inductor_at_dc() {
    rejects(
        "Vdrive flux 0 1\nLshort flux 0 1m\n.op",
        3,
        &[
            "VOLTAGE_INDUCTOR_LOOP",
            "element=lshort",
            "ideal constraint conflict",
        ],
    );
}

#[test]
fn current_source_only_cutset() {
    rejects("Ionly 0 sink 1m\n.op", 4, &["no DC path to ground at sink"]);
}

#[test]
fn disconnected_subcircuit_island() {
    rejects(
        ".subckt island p n
Riso p n 1k
.ends island
Vref ref 0 1
Xiso left right island
.tran 1n 2n",
        4,
        &["no DC path to ground at left, right"],
    );
}

#[test]
fn floating_capacitor_loop_with_conflicting_initial_voltages() {
    let cards = "C1 left mid 1p ic=1
C2 mid right 1p ic=2
C3 right left 1p ic=3
.tran 1n 2n";
    // The ICs sum to 6 V around the loop. DC warns that it ignores them.
    // UIC redistributes charge but cannot determine the common mode.
    rejects(
        cards,
        4,
        &[
            "c1: capacitor ic=1e0 is unused",
            "c2: capacitor ic=2e0 is unused",
            "c3: capacitor ic=3e0 is unused",
            "no DC path to ground at left, mid, right",
        ],
    );
    rejects(&format!("{cards} UIC"), 4, &["underdetermined jump state"]);
}

#[test]
fn negative_net_capacitance_on_free_node() {
    rejects(
        "Rbias store 0 1k\nCpos store 0 1p\nCneg store 0 -2p\n.tran 1n 2n",
        3,
        &[
            "cneg",
            "not positive semidefinite at node store",
            "net capacitance -1e-12 F",
        ],
    );
}

#[test]
fn nonfinite_resistance() {
    // Zero is a jumper and negative R is an active conductance in Zams.
    rejects(
        "Rbad node 0 NaN\n.op",
        3,
        &["rbad", "non-finite parameter expression"],
    );
}

#[test]
fn recursive_subcircuit_instance() {
    rejects(
        ".subckt recurse port\nXself port recurse\n.ends recurse\nXtop pin recurse\n.op",
        3,
        &["xself", "recursive subcircuit cycle", "recurse -> recurse"],
    );
}

#[test]
fn self_including_deck() {
    rejects(
        ".include \"case.sp\"\n.op",
        3,
        &["cyclic include", "case.sp -> case.sp"],
    );
}

#[test]
fn missing_subcircuit_definition() {
    rejects(
        "Xbad in 0 missing_cell\n.op",
        3,
        &["xbad", "unknown subcircuit missing_cell"],
    );
}

#[test]
fn duplicate_element_in_same_scope() {
    rejects(
        "Rdup out 0 1k\nRdup out 0 2k\n.op",
        3,
        &[
            "case.sp:3",
            "duplicate element rdup in the same scope",
            "first defined at",
            "case.sp:2",
        ],
    );
}

#[test]
fn unity_loop_gain_controlled_sources() {
    // The sparsity pattern is full rank. Only numeric factorization detects
    // the dependent equations, and the text CLI reports the pivot column.
    rejects(
        "E1 a 0 b 0 2\nE2 b 0 a 0 0.5\n.op",
        4,
        &["singular sparse pivot at ordered column 1"],
    );
}

#[test]
fn unequal_series_current_sources() {
    rejects(
        "Vrail rail 0 1\nI1 rail mid 1m\nI2 mid 0 2m\n.op",
        4,
        &["no DC path to ground at mid"],
    );
}

#[test]
fn mutual_coupling_out_of_range() {
    // Perfect coupling (|k| = 1) is accepted as positive semidefinite.
    rejects(
        "L1 p 0 1m\nL2 s 0 1m\nKbad L1 L2 1.1\n.op",
        3,
        &["kbad", "coupling coefficient", "[-1, 1]", "got 1.1"],
    );
}

fn winding_chain(n: usize, coupling: impl Fn(usize) -> f64) -> String {
    let mut cards = String::from("V1 n0 0 PULSE(0 1 0 1p 1p 1n 2n)\n");
    for i in 0..n {
        writeln!(cards, "L{i} n0 b{i} 1n\nR{i} b{i} 0 1").unwrap();
    }
    for i in 0..n - 1 {
        writeln!(cards, "K{i} L{i} L{} {}", i + 1, coupling(i)).unwrap();
    }
    cards.push_str(".tran 1p 10p");
    cards
}

#[test]
fn issue_2355_sparse_passive_chain_completes_with_identical_waveforms() {
    // At this size the old dense factorization exceeds the per-run deadline.
    let cards = winding_chain(4096, |_| 0.1);
    let (out, err) = run_deck(
        &cards,
        &["sim", "--netlist", "case.sp", "--probe", "v(b0)"],
        0,
    );
    assert!(!err.contains("rank"), "{err}");
    let mut lines = out.lines();
    assert_eq!(lines.next(), Some("time_s,v(b0)"));
    let samples: Vec<_> = lines.collect();
    assert_eq!(samples.len(), 10);
    let (time, voltage) = samples[9].split_once(',').unwrap();
    assert_eq!(time.parse::<f64>().unwrap(), 10e-12);
    assert!((0.008..0.009).contains(&voltage.parse::<f64>().unwrap()));
}

#[test]
fn issue_2355_indefinite_sparse_chain_rejected_before_analysis() {
    // Every pair is legal. For k=0.5 the alternating tent vector with
    // magnitudes 1,...,1024,1024,...,1 has quadratic form 1024. Raising
    // just the middle coupling subtracts 0.02 * 1024^2, making it negative.
    let cards = winding_chain(2048, |i| if i == 1023 { 0.51 } else { 0.5 });
    rejects(
        &cards,
        3,
        &["case.sp:4099: k0: indefinite inductance matrix for K group [l0, l1, "],
    );
}

#[test]
fn dangling_control_terminal_without_conduction_or_storage() {
    // The pad can start by conserving charge. The open control pin cannot.
    rejects(
        "Ebuf out 0 dangling 0 1\nCload out pad 1p\n.tran 1n 2n",
        4,
        &[
            "passive charge closure at pad",
            "artificial shunt 0.0 S",
            "dangling has no capacitance or algebraic equation",
        ],
    );
}

#[test]
fn zero_transient_stop_time() {
    rejects(
        "R1 out 0 1k\n.tran 1n 0",
        3,
        &[
            "invalid transient window",
            ".tran tstop must be positive and finite",
            "tstop=0e0",
        ],
    );
}
