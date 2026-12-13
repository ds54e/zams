//! Exercise the installed CLI boundaries, including separate compiler and solver processes.
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::time::{SystemTime, UNIX_EPOCH};
use zams_solve::{fnv1a, FNV_OFFSET};

const MODEL: &str = "module load(inout electrical a, inout electrical b);
  analog begin I(a,b) <+ 1e-3 * V(a,b); end
endmodule";
const DECK: &str = "Conductance at 0.75 V
Vbias rail 0 0.75
.model dut load_analog
Nload rail 0 dut
.tran 1n 4n
.end
";
const SIM: &[&str] = &["sim", "--netlist", "bench.sp", "--probe", "i(vbias)"];

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!("on w1-{}-{stamp}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        fs::write(dir.join("load.vams"), MODEL).unwrap();
        fs::write(dir.join("bench.sp"), DECK).unwrap();
        Self(dir)
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .env("XDG_CACHE_HOME", self.0.join("cache"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap()
    }
    fn success(&self, args: &[&str]) -> String {
        let run = self.run(args);
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        String::from_utf8(run.stdout).unwrap()
    }
}

fn log_field<'a>(log: &'a str, prefix: &str) -> &'a str {
    log.split_once(prefix)
        .unwrap()
        .1
        .split_whitespace()
        .next()
        .unwrap()
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn typed_rc_matches_builtin_transient_at_every_print_time() {
    let f = Fixture::new();
    let bench = "driven RC\nIport out 0 0\nVdrive vin 0 PWL(0 0 10n 1 100n 1 110n 0)\n.tran 2n 200n 0 1n\n.end";
    let native = bench.replace(".tran", "R1 vin out 1k\nR2 out 0 2k\nC1 out 0 50p\n.tran");
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(out)"];
    fs::write(f.0.join("bench.sp"), native).unwrap();
    let reference = f.success(&args);
    fs::write(f.0.join("bench.sp"), bench).unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module rc(inout electrical vin,out); analog begin
         I(vin,out) <+ V(vin,out)/1000;
         I(out,gnd) <+ V(out,0)/2000 + ddt(50e-12*V(out));
         end endmodule",
    )
    .unwrap();
    let actual = f.success(&[&args[..], &["--typed-vams", "load.vams", "--top", "rc"]].concat());
    assert_eq!(actual.lines().count(), 101);
    assert_eq!(actual.lines().count(), reference.lines().count());
    let mut peak = 0f64;
    for (actual, expected) in actual.lines().skip(1).zip(reference.lines().skip(1)) {
        let (t, v) = actual.split_once(',').unwrap();
        let (tr, vr) = expected.split_once(',').unwrap();
        assert_eq!(t, tr);
        let v = v.parse::<f64>().unwrap();
        peak = peak.max(v);
        assert!(
            (v - vr.parse::<f64>().unwrap()).abs() <= 1e-6,
            "{t}: {v} vs {vr}"
        );
    }
    assert!(peak > 0.5);
}

#[test]
fn typed_floating_three_terminal_vccs_matches_builtin_exactly() {
    let f = Fixture::new();
    let bench = "floating output\nVctrl ctrl 0 PWL(0 1.5 2n 2.5 4n 0.5)\nVref n 0 0.5\nRload p 0 2\n.tran 1n 4n\n.end";
    let args = [
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(p),i(vref),i(vctrl)",
    ];
    fs::write(
        f.0.join("bench.sp"),
        bench.replace(".tran", "Gm p n ctrl n 0.25\n.tran"),
    )
    .unwrap();
    let reference = f.success(&args);
    fs::write(f.0.join("bench.sp"), bench).unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module gm(inout electrical ctrl,n,p); analog I(p,n) <+ 0.25*V(ctrl,n); endmodule",
    )
    .unwrap();
    let actual = f.success(&[&args[..], &["--typed-vams", "load.vams"]].concat());
    assert_eq!(actual, reference);
    assert_eq!(actual.lines().count(), 5);
    assert_eq!(
        actual
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap(),
        -0.75
    );
}

#[test]
fn typed_sim_reports_unsupported_operator_at_its_source_line() {
    let f = Fixture::new();
    for (op, args, col) in [
        ("idt", "0", 3),
        ("ddx", "V(rail), I(rail)", 16),
        ("absdelay", "V(rail), V(rail)", 21),
    ] {
        fs::write(f.0.join("load.vams"), format!("module load(inout electrical rail);\nanalog I(rail) <+ V(rail) +\n  {op}({args});\nendmodule")).unwrap();
        let run = f.run(&[SIM, &["--typed-vams", "load.vams"]].concat());
        let err = String::from_utf8(run.stderr).unwrap();
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(
            err.contains(&format!("load.vams:3:{col}:")) && err.contains(op),
            "{err}"
        );
    }
}

#[test]
fn two_instance_delay_waveforms_and_disk_resume_are_bit_exact() {
    let f = Fixture::new();
    let base = "Transport delay
Vref ref 0 0.25
Va a ref PWL(0 0 40p 0 140p 1 240p 0)
Vb b ref PWL(0 0.5 40p 0.5 140p -1.5 240p 0.5)
Rfast fast 0 1
Rslow slow 0 1
.tran 2p 400p 0 8p
.end";
    let model = "module delaycell(inout electrical out,ctrl,ref);
        parameter real td=1p;
        parameter real gain=1;
        analog I(out) <+ -gain * absdelay(V(ctrl,ref), td);
        endmodule
        module top(inout electrical fast,slow,a,b,ref);
        delaycell #(.td(37p),.gain(2)) x(fast,a,ref);
        delaycell #(.td(113p),.gain(-0.5)) y(slow,b,ref);
        endmodule";
    let spice = base.replace(
        ".tran",
        ".param lag=113p\nEfast fast 0 a ref 2 TD=37p\nGslow slow 0 b ref 0.5 td = {lag}\n.tran",
    );
    let transfers = spice
        .replace("a ref 2 TD", "POLY(1) (a,ref) 0 2 TD")
        .replace("b ref 0.5 td", "TABLE {v(b,ref)} = (-2,-1) (1,0.5) td");
    for (typed, deck) in [(true, base), (false, spice.as_str()), (false, &transfers)] {
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        fs::write(f.0.join("load.vams"), model).unwrap();
        let mut args = vec![
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(fast),v(slow)",
            "--profile",
        ];
        if typed {
            args.extend(["--typed-vams", "load.vams", "--top", "top"]);
        }
        let mut reference = None;
        for workers in ["1", "20"] {
            let args = [&args[..], &["--threads", workers]].concat();
            let run = |flags: &[&str]| {
                let run = f.run(&[&args[..], flags].concat());
                let log = String::from_utf8(run.stderr).unwrap();
                assert!(run.status.success(), "{log}");
                let hash = log_field(&log, "trajectory_hash=").to_owned();
                (String::from_utf8(run.stdout).unwrap(), hash, log)
            };
            // Both taps contain in-flight samples at the checkpoint.
            let (trace, hash, log) = run(&["--save-at", "169e-12", "--save-state", "state"]);
            assert_eq!(trace.lines().count(), 201);
            for row in trace.lines().skip(1) {
                let values: Vec<f64> = row.split(',').map(|v| v.parse().unwrap()).collect();
                let pulse = |ps: f64| (1. - ((values[0] * 1e12 - ps - 140.) / 100.).abs()).max(0.);
                assert!((values[1] - 2. * pulse(37.)).abs() < 1e-10, "{row}");
                assert!((values[2] - (pulse(113.) - 0.25)).abs() < 1e-10, "{row}");
            }
            let saved: f64 = log_field(&log, "saved analog checkpoint at ")
                .parse()
                .unwrap();
            let (suffix, resumed_hash, _) = run(&["--restart", "state"]);
            let expected = trace
                .lines()
                .skip(1)
                .filter(|s| s.split_once(',').unwrap().0.parse::<f64>().unwrap() > saved);
            assert!(suffix.lines().count() > 2);
            assert!(suffix.lines().skip(1).eq(expected));
            assert_eq!(hash, resumed_hash);
            if let Some((serial_trace, serial_hash)) = &reference {
                assert_eq!(&trace, serial_trace);
                assert_eq!(&hash, serial_hash);
            } else {
                reference = Some((trace, hash));
            }
        }
        // Preserve topology, solver configuration, and the minimum tap delay.
        if typed {
            fs::write(f.0.join("load.vams"), model.replace("113p", "114p")).unwrap();
        } else {
            fs::write(f.0.join("bench.sp"), deck.replace("113p", "114p")).unwrap();
        }
        let changed = f.run(&[&args[..], &["--threads", "20", "--restart", "state"]].concat());
        assert!(!changed.status.success() && changed.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&changed.stderr)
                .contains("checkpoint circuit or configuration mismatch"),
            "{}",
            String::from_utf8_lossy(&changed.stderr)
        );
    }
}

#[test]
fn eg_zero_delay_preserves_waveforms_and_invalid_delays_are_located() {
    let f = Fixture::new();
    let deck = "TD validation\nVin in 0 PWL(0 0 1n 1)\nE1 out 0 in 0 2\nG1 0 load out 0 1\nR1 load 0 1\n.tran 0.2n 2n";
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(out),v(load)"];
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let reference = f.success(&args);
    fs::write(
        f.0.join("bench.sp"),
        deck.replace("2\nG1", "2 TD=0\nG1")
            .replace("1\nR1", "1 TD=0\nR1"),
    )
    .unwrap();
    assert_eq!(f.success(&args), reference);
    for td in [
        "-1p",
        "1/0",
        "v(in)",
        "",
        "37p TD=113p",
        "1n * 2",
        "1n +2",
        "1n -2",
    ] {
        fs::write(
            f.0.join("bench.sp"),
            deck.replace("2\nG1", &format!("2 TD={td}\nG1")),
        )
        .unwrap();
        let output = f.run(&args);
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success() && output.stdout.is_empty());
        assert!(err.contains("bench.sp:3") && err.contains("TD"), "{err}");
    }
}

fn checkpoint_image(hex: &str) -> Vec<u8> {
    hex.lines()
        .flat_map(|line| {
            (0..line.len())
                .step_by(2)
                .map(move |i| u8::from_str_radix(&line[i..i + 2], 16).unwrap())
        })
        .collect()
}

#[test]
fn restart_opens_legacy_segmented_and_pure_delay_lines_before_fresh_initialization() {
    let f = Fixture::new();
    // ecc83ce, --save-at 1e-12, both transmitted waves still in flight.
    fs::write(
        f.0.join("bench.sp"),
        "Legacy mixed line restart
Vdrive a 0 PWL(0 0 1p 1)
Rz z 0 50
Rq q 0 50
O1 a 0 z 0 unbalanced
O2 a 0 q 0 matched
.model unbalanced LTRA(len=1 r=10 l=250n c=100p)
.model matched LTRA(len=1 r=10 l=250n c=100p g=0.004)
.tran 1n 8n
.end",
    )
    .unwrap();
    fs::write(
        f.0.join("state"),
        checkpoint_image(include_str!("data/ecc83ce-restart.hex")),
    )
    .unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(q)"];
    let fresh = f.run(&args);
    assert!(!fresh.status.success() && fresh.stdout.is_empty());
    assert!(String::from_utf8_lossy(&fresh.stderr).contains("out-of-band RLGC transient"));
    let suffix = f.success(&[&args[..], &["--restart", "state"]].concat());
    let values: Vec<f64> = suffix
        .lines()
        .skip(1)
        .map(|r| r.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(values.len(), 8);
    assert_eq!(values[..5], [0.; 5]);
    for v in &values[5..] {
        assert!((v - (-0.2_f64).exp()).abs() < 1e-12);
    }
}

#[test]
fn restart_checks_legacy_typed_fingerprint_against_the_bound_law() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "Typed restart\nVbias a 0 1\nRret b 0 1000\n.tran 1n 4n\n.end",
    )
    .unwrap();
    // 9a094ef saved MODEL with --save-at 2e-9.
    fs::write(
        f.0.join("state"),
        checkpoint_image(include_str!("data/9a094ef-restart.hex")),
    )
    .unwrap();
    let args = [
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(b)",
        "--typed-vams",
        "load.vams",
        "--restart",
        "state",
    ];
    let suffix = f.success(&args);
    assert_eq!(suffix.lines().count(), 3);
    for row in suffix.lines().skip(1) {
        assert_eq!(row.split_once(',').unwrap().1.parse::<f64>().unwrap(), 0.5);
    }
    fs::write(f.0.join("load.vams"), MODEL.replace("1e-3", "2e-3")).unwrap();
    let mismatch = f.run(&args);
    assert!(!mismatch.status.success() && mismatch.stdout.is_empty());
    assert!(String::from_utf8_lossy(&mismatch.stderr).contains("configuration mismatch"));
}

#[test]
fn typed_sim_gates_tral_and_disk_checkpoint() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "bench\nVbias a 0 1\nRret b 0 1000\n.tran 1n 4n\n.end",
    )
    .unwrap();
    let args = [SIM, &["--typed-vams", "load.vams"]].concat();
    assert!(f
        .success(&[&args[..], &["--json-out", "-"]].concat())
        .contains("\"tral_enabled\":false"));
    let run = f.run(&[&args[..], &["--tral", "on"]].concat());
    assert!(
        !run.status.success()
            && run.stdout.is_empty()
            && String::from_utf8_lossy(&run.stderr).contains("TRAL")
    );

    for law in [
        "if (V(a,b)>0) I(a,b) <+ V(a,b); else I(a,b) <+ 0;",
        "if (V(a,b)>0) I(a,b) <+ V(a,b); else I(a,b) <+ 0; I(a,b) <+ absdelay(V(a,b),1n);",
        "I(b) <+ idt(V(b)) + absdelay(V(a),1n);",
    ] {
        fs::write(
            f.0.join("load.vams"),
            format!("module m(inout electrical a,b); analog begin {law} end endmodule"),
        )
        .unwrap();
        for flag in ["--save-state", "--restart"] {
            let run = f.run(&[&args[..], &[flag, "state"]].concat());
            assert!(!run.status.success() && run.stdout.is_empty());
            assert!(
                String::from_utf8_lossy(&run.stderr)
                    .contains("requires typed device checkpoint support"),
                "{run:?}"
            );
        }
    }
    assert!(!f.0.join("state").exists());
}

#[test]
fn missing_osdi_fails_closed() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        DECK.replace(".end", ".control\npre_osdi vanished.osdi\n.endc\n.end"),
    )
    .unwrap();
    let run = f.run(SIM);
    assert!(!run.status.success());
    assert!(run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("vanished.osdi"));

    fs::write(f.0.join("bench.sp"), DECK).unwrap();
    let run = f.run(SIM);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("unknown OSDI model"));
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn live_compiled_conductance_controls_solver_current() {
    let f = Fixture::new();
    let compile = ["compile", "load.vams"];
    let simulate = [SIM, &["--vams", "load.vams"]].concat();
    let mut hashes = Vec::new();
    let mut currents = Vec::new();
    for (source, g) in [
        (MODEL.to_owned(), 1e-3),
        (MODEL.replace("1e-3", "2e-3"), 2e-3),
    ] {
        fs::write(f.0.join("load.vams"), source).unwrap();
        // Start with sim so the single command must compile and bind its own model.
        let trace = f.success(&simulate);
        let path = PathBuf::from(f.success(&compile).trim());
        assert!(path.with_file_name("ams.toml").is_file());
        hashes.push(fnv1a(FNV_OFFSET, &fs::read(&path).unwrap()));
        let replay = f.success(&[SIM, &["--osdi", path.to_str().unwrap()]].concat());
        assert_eq!(trace, replay);
        let mut lines = trace.lines();
        assert_eq!(lines.next(), Some("time_s,i(vbias)"));
        let samples: Vec<f64> = lines
            .map(|line| line.split_once(',').unwrap().1.parse::<f64>().unwrap())
            .collect();
        assert_eq!(samples.len(), 4);
        for &i in &samples {
            assert!(
                (i + 0.75 * g).abs() < 1e-12,
                "source current {i:e} A at G={g:e} S"
            );
        }
        currents.push(samples[3]);
        if g == 2e-3 {
            fs::remove_file(&path).unwrap();
            let run = f.run(&[SIM, &["--osdi", path.to_str().unwrap()]].concat());
            assert!(!run.status.success());
            assert!(run.stdout.is_empty());
            assert!(String::from_utf8_lossy(&run.stderr).contains(path.to_str().unwrap()));
        }
    }
    assert_ne!(hashes[0], hashes[1]);
    assert!((currents[1] / currents[0] - 2.).abs() < 1e-9);

    // A model override must reach the reversed, single-ended child branch
    // through the parent's localparam without recompiling the model.
    fs::write(
        f.0.join("load.vams"),
        "module leg(inout electrical p,n);
        parameter real g=0.0;
        analog I(p,n) <+ g*V(p,n);
    endmodule
    module load(inout electrical a,b);
        ground gnd;
        parameter real r_load=1000.0;
        localparam real conductance=1.0/r_load;
        leg #(.g(conductance)) u(gnd,a);
    endmodule",
    )
    .unwrap();
    let path = f.success(&compile);
    for r in [1000., 2000.] {
        let deck = DECK.replace("load_analog", &format!("load_analog r_load={r}"));
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let trace = f.success(&[SIM, &["--osdi", path.trim()]].concat());
        let current: f64 = trace
            .lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert!((current + 0.75 / r).abs() < 1e-12, "{trace}");
    }
}

#[test]
fn pvt_matches_each_sim_and_propagates_corner_failure() {
    let f = Fixture::new();
    let deck = "corner\nVbias rail 0 1\nRload rail 0 1k\n.tran 1n 4n\n.end\n";
    fs::write(f.0.join("cold.sp"), deck).unwrap();
    fs::write(f.0.join("hot.sp"), deck.replace("1k", "2k")).unwrap();
    let sweep = [
        "pvt",
        "sim",
        "--jobs",
        "2",
        "--corner",
        "cold=cold.sp",
        "--corner",
        "hot=hot.sp",
        "--probe",
        "i(vbias)",
    ];
    let cold = f.success(&["sim", "--netlist", "cold.sp", "--probe", "i(vbias)"]);
    let hot = f.success(&["sim", "--netlist", "hot.sp", "--probe", "i(vbias)"]);
    assert_ne!(cold, hot);
    assert_eq!(f.success(&sweep), format!("[cold]\n{cold}[hot]\n{hot}"));
    fs::remove_file(f.0.join("hot.sp")).unwrap();
    let run = f.run(&sweep);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("failed corners: hot"));
}

#[path = "../../zams-solve/tests/support/archived_deck.rs"]
mod archived_deck;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

#[test]
#[ignore = "Tier 2: requires live openvaf-r, PSP103 oracle bundle and ngspice-47"]
fn compiled_load_on_psp103_inverter_matches_ngspice() {
    let f = Fixture::new();
    fs::write(f.0.join("load.vams"), MODEL.replace("1e-3", "1e-6")).unwrap();
    let inverter = osdi_dir::osdi_dir().join("oracle/decks/psp103_inv_tran_0p5ps.sp");
    let mixed = archived_deck::read_deck(&inverter).replace(
        "Cload out",
        ".model dut load_analog\nNload out 0 dut\nCload out",
    );
    fs::write(f.0.join("bench.sp"), mixed).unwrap();
    let trace = f.success(&[
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(out)",
        "--vams",
        "load.vams",
        "--verify-ngspice",
    ]);
    let values: Vec<f64> = trace
        .lines()
        .skip(1)
        .map(|line| line.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(values.len(), 2400);
    assert!(values.iter().any(|&v| v < 0.1));
    assert!(values.iter().any(|&v| v > 1.1));
}

#[test]
fn sim_samples_delayed_print_window_and_final_partial_interval() {
    let f = Fixture::new();
    let deck = "transient ramp\nVramp x 0 PWL(0 0 10n 1)\n.tran 3n 10n 2n\n.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let csv = f.success(&["sim", "--netlist", "bench.sp", "--probe", "v(x)"]);
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 4);
    for (line, ns) in rows.iter().zip([2., 5., 8., 10.]) {
        let (t, v) = line.split_once(',').unwrap();
        assert!((t.parse::<f64>().unwrap() - ns * 1e-9).abs() < 1e-23);
        assert!((v.parse::<f64>().unwrap() - ns / 10.).abs() < 1e-10);
    }
}

#[test]
fn ngspice_verifies_mixed_hierarchical_and_escaped_probes() {
    if !osdi_dir::osdi_dir().join("local/bin/ngspice").is_file()
        && Command::new("ngspice").arg("--version").output().is_err()
    {
        eprintln!("ngspice unavailable");
        return;
    }
    let f = Fixture::new();
    let deck = "sense and divider
.subckt sense p
Vsense p n 0
Rtop n m 1k
Rload m 0 1k
.ends
.subckt chain p
X2 p sense
.ends
X1 in sense
Xouter in chain
X1.X2 in sense
X%2e in sense
Vin in 0 2
.tran 1n 3n
.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let probes =
        "i(x1.vsense),v(x1%2ex2.m),i(xouter.x2.vsense),v(0),i(x%252e.vsense),v(x%252e.m),i(vin)";
    let args = ["sim", "--netlist", "bench.sp", "--probe", probes];
    let verified = f.success(&[&args[..], &["--verify-ngspice"]].concat());
    assert_eq!(verified, f.success(&args));
    let mut rows = verified.lines();
    assert_eq!(rows.next().unwrap(), format!("time_s,{probes}"));
    assert_eq!(rows.clone().count(), 3);
    for row in rows {
        let values: Vec<f64> = row.split(',').skip(1).map(|v| v.parse().unwrap()).collect();
        assert_eq!(values, [0.001, 1., 0.001, 0., 0.001, 1., -0.004]);
    }
}

#[cfg(unix)]
#[test]
fn ngspice_verification_rejects_an_interior_mismatch() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "flat\nVbias x 0 1\n.tran 1n 3n\n.end\n",
    )
    .unwrap();
    let bin = f.0.join("local/bin");
    fs::create_dir_all(&bin).unwrap();
    let ng = bin.join("ngspice");
    fs::write(
        &ng,
        "#!/bin/sh\nprintf '1e-9 1\\n2e-9 0\\n3e-9 1\\n' > wave.dat\n",
    )
    .unwrap();
    fs::set_permissions(&ng, fs::Permissions::from_mode(0o700)).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .env("ZAMS_OSDI_DIR", &f.0)
        .args([
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(x)",
            "--verify-ngspice",
        ])
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("ngspice mismatch at 2e-9"));
}

#[test]
fn profile_reports_exclusive_stages_without_changing_samples() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "RC transient\nVbias rail 0 PWL(0 0 1n 1)\nR1 rail out 1k\nC1 out 0 1p\n.tran 1n 8n",
    )
    .unwrap();
    let plain = f.run(SIM);
    let profiled = f.run(&[SIM, &["--profile"]].concat());
    let log = String::from_utf8(profiled.stderr).unwrap();
    assert!(profiled.status.success() && plain.status.success(), "{log}");
    assert_eq!(plain.stdout, profiled.stdout);
    assert!(!String::from_utf8_lossy(&plain.stderr).contains("profile phase="));
    for phase in ["initialization", "transient"] {
        let line = log
            .lines()
            .find(|l| l.starts_with(&format!("profile phase={phase} ")))
            .unwrap();
        let seconds = |name| log_field(line, name).parse::<f64>().unwrap();
        let mut accounted = 0.;
        for field in [
            "Eval_s=",
            "Scatter_s=",
            "Assembly_s=",
            "Factor_s=",
            "Refactor_s=",
            "Solve_s=",
            "Lte_s=",
            "Other_s=",
        ] {
            let elapsed = seconds(field);
            assert!(elapsed.is_finite() && elapsed >= 0.);
            accounted += elapsed;
        }
        let wall = seconds("wall_s=");
        assert!(wall > 0. && accounted > 0.);
        assert!((wall - accounted - seconds("closure_error_s=")).abs() < 6e-9);
        if phase == "transient" {
            assert_eq!(
                wall,
                log_field(&log, "transient_s=").parse::<f64>().unwrap()
            );
            assert!(seconds("Lte_s=") > 0.);
        }
    }
    assert_eq!(log_field(&log, "trajectory_hash=").len(), 16);
}

#[test]
fn sim_rejects_invalid_tral_value() {
    let f = Fixture::new();
    let run = f.run(&[SIM, &["--tral", "auto"]].concat());
    assert!(!run.status.success());
    assert!(run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("--tral requires on or off"));
}

#[test]
fn tral_modes_report_solver_work_and_exact_endpoint() {
    let f = Fixture::new();
    let mock = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    assert!(Command::new("cc")
        .args(["-std=c11", "-fPIC", "-shared"])
        .arg(mock)
        .arg("-lm")
        .arg("-o")
        .arg(f.0.join("resistor.osdi"))
        .status()
        .unwrap()
        .success());
    fs::write(
        f.0.join("bench.sp"),
        DECK.replace("load_analog", "resistor"),
    )
    .unwrap();
    let base = [SIM, &["--osdi", "resistor.osdi"]].concat();
    for (flags, enabled) in [
        (&["--tral", "on"][..], true),
        (&["--tral", "off"], false),
        (&[], true),
    ] {
        let dest = if enabled { "-" } else { "report.json" };
        let run = f.run(&[&base[..], flags, &["--json-out", dest]].concat());
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let summary = String::from_utf8(run.stderr).unwrap();
        let count = |prefix| {
            summary
                .split_whitespace()
                .find_map(|s| s.strip_prefix(prefix))
                .unwrap()
                .parse::<u64>()
                .unwrap()
        };
        let hits = count("latent_hits=");
        let active = count("active_evals=");
        assert!(active > 0);
        assert_eq!(hits > 0, enabled);
        assert!(summary.contains(&format!("tral_enabled={enabled}")));
        let stdout = String::from_utf8(run.stdout).unwrap();
        let json = if dest == "-" {
            stdout
        } else {
            let last = stdout.lines().last().unwrap().split_once(',').unwrap().0;
            assert_eq!(last.parse::<f64>().unwrap(), 4e-9);
            fs::read_to_string(f.0.join(dest)).unwrap()
        };
        assert_eq!(
            json.trim(),
            format!(
                r#"{{"schema_version":1,"tstop":4e-9,"t_last":4e-9,"tral_enabled":{enabled},"latent_hits":{hits},"active_evals":{active}}}"#
            )
        );
    }
}

#[test]
fn compile_rejects_unsupported_directives_before_compiler_lookup() {
    let f = Fixture::new();
    for directive in [
        "`ifdef ALT",
        "`else",
        "`endif",
        "`define ALT 1",
        "`include \"user.va\"",
    ] {
        let src = format!("`timescale 1ns/1ps\n  {directive}\n{MODEL}");
        fs::write(f.0.join("load.vams"), src).unwrap();
        let run = f.run(&["compile", "load.vams", "--openvaf-bin", "missing"]);
        assert!(!run.status.success() && run.stdout.is_empty());
        let err = String::from_utf8(run.stderr).unwrap();
        assert!(
            err.contains("load.vams:2:3: unsupported preprocessor directive"),
            "{err}"
        );
        assert!(err.contains(directive), "{err}");
    }
    assert!(!f.0.join("cache").exists());
}

#[cfg(unix)]
#[test]
fn compile_verifies_cached_model_digest_before_reuse() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::new();
    let compiler = f.0.join("compiler");
    fs::write(&compiler, "#!/bin/sh\nprintf abc > model.osdi\n").unwrap();
    fs::set_permissions(&compiler, fs::Permissions::from_mode(0o700)).unwrap();
    fs::write(
        f.0.join("load.vams"),
        format!("`include \"disciplines.vams\" // standard\n`timescale 1ns/1ps\n{MODEL}"),
    )
    .unwrap();
    let args = ["compile", "load.vams", "--openvaf-bin", "compiler"];
    let built = f.success(&args);
    let path = PathBuf::from(built.trim());
    assert!(path.starts_with(f.0.join("cache")));
    assert_eq!(
        fs::read_to_string(path.with_file_name("model.osdi.sha256"))
            .unwrap()
            .trim(),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    assert_eq!(f.success(&args), built);
    fs::write(&path, b"abd").unwrap();
    for flags in [
        &["--openvaf-bin", "compiler", "--vams", "load.vams"][..],
        &["--osdi", path.to_str().unwrap()],
    ] {
        let run = f.run(&[SIM, flags].concat());
        assert!(!run.status.success());
        assert!(run.stdout.is_empty());
        assert!(String::from_utf8_lossy(&run.stderr).contains("OSDI SHA-256 mismatch"));
    }
}

#[cfg(unix)]
#[test]
fn compile_prefers_zams_compiler_and_cache_then_falls_back_to_legacy() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::new();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&f.0).args(["compile", "load.vams"]);
    let cache = f.0.join("ZAMS cache");
    let compiler = f.0.join("ZAMS compiler");
    fs::write(&compiler, "#!/bin/sh\necho ZAMS > model.osdi\n").unwrap();
    fs::set_permissions(&compiler, fs::Permissions::from_mode(0o700)).unwrap();
    cmd.env("PATH", &f.0)
        .env("HOME", &f.0)
        .env("ZAMS_OSDI_DIR", f.0.join("missing-bundle"))
        .env_remove("ZAMS_OPENVAF_BIN")
        .env("XEZIM_OPENVAF_BIN", &compiler)
        .env("XEZIM_CACHE_DIR", f.0.join("old-cache"));
    assert!(!cmd.output().unwrap().status.success());
    let run = cmd
        .env("ZAMS_OPENVAF_BIN", &compiler)
        .env("ZAMS_CACHE_DIR", &cache)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let path = PathBuf::from(String::from_utf8(run.stdout).unwrap().trim());
    assert!(path.starts_with(cache));
    assert_eq!(fs::read_to_string(path).unwrap().trim(), "ZAMS");
}

#[cfg(unix)]
#[test]
fn compiler_discovery_ignores_cwd_bundle_and_relative_path_entries() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::new();
    let bin = f.0.join("third_party/osdi/bin");
    fs::create_dir_all(&bin).unwrap();
    let compiler = bin.join("openvaf-r");
    fs::write(&compiler, "#!/bin/sh\necho cwd-compiler >&2\nexit 1\n").unwrap();
    fs::set_permissions(&compiler, fs::Permissions::from_mode(0o700)).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .env_remove("ZAMS_OSDI_DIR")
        .env_remove("ZAMS_OPENVAF_BIN")
        .env_remove("XEZIM_OPENVAF_BIN")
        .env_remove("XEZIM_AMS_OSDI_DIR")
        .env("XDG_CACHE_HOME", f.0.join("cache"))
        .env("PATH", "third_party/osdi/bin")
        .args(["compile", "load.vams"])
        .output()
        .unwrap();
    assert!(!String::from_utf8_lossy(&run.stderr).contains("cwd-compiler"));
    assert!(fs::read_dir(&f.0).unwrap().all(|entry| {
        let entry = entry.unwrap();
        !entry.file_name().to_string_lossy().starts_with('.') || !entry.path().is_dir()
    }));
}

#[test]
fn sim_errpreset_overrides_the_deck_at_the_solver_boundary() {
    let f = Fixture::new();
    let deck = "Adaptive RC\nI1 0 x PWL(0 0 1 1)\nR1 x 0 1\nC1 x 0 1\n.option method=trbdf2 errpreset=moderate\n.tran 0.1 1\n.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(x)"];
    let moderate = f.success(&args);
    let liberal = f.success(&[&args[..], &["--errpreset", "liberal"]].concat());
    assert_ne!(liberal, moderate);
    fs::write(f.0.join("bench.sp"), deck.replace("moderate", "liberal")).unwrap();
    assert_eq!(liberal, f.success(&args));
    let invalid = f.run(&[&args[..], &["--errpreset", "bad"]].concat());
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("invalid errpreset"));
}

#[test]
fn typed_private_nodes_keep_their_case_scope_and_spice_isolation() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "bindings\nVa a 0 6\nVb b 0 12\nVmid mid 0 99\n.tran 1n 1n",
    )
    .unwrap();
    fs::write(f.0.join("load.vams"), "module child(inout electrical p); electrical vss;
        analog begin I(p,vss) <+ V(p,vss); I(vss) <+ V(vss); end endmodule
        module top(inout electrical a,b); electrical mid,MID;
        child c1(a); child c2(b);
        analog begin I(a,mid) <+ V(a,mid); I(mid,MID) <+ V(mid,MID); I(MID) <+ V(MID); end endmodule").unwrap();
    let actual = f.success(&[
        "sim",
        "--netlist",
        "bench.sp",
        "--typed-vams",
        "load.vams",
        "--probe",
        "i(va),i(vb),i(vmid)",
    ]);
    for row in actual.lines().skip(1) {
        let values: Vec<f64> = row.split(',').skip(1).map(|s| s.parse().unwrap()).collect();
        // Independent two-ohm child loads plus a three-ohm series path on a.
        for (measured, expected) in values.iter().zip([-5., -6., 0.]) {
            assert!((measured - expected).abs() < 1e-8, "{row}");
        }
    }
}

#[test]
fn typed_external_ports_must_bind_uniquely_and_source_is_protected() {
    let f = Fixture::new();
    fs::write(f.0.join("bench.sp"), "ports\nVbias rail 0 1\n.tran 1n 1n").unwrap();
    for (ports, error) in [("rail,unused", "undefined"), ("rail,RAIL", "collision")] {
        fs::write(
            f.0.join("load.vams"),
            format!("module m(inout electrical {ports}); analog I(rail) <+ V(rail); endmodule"),
        )
        .unwrap();
        let run = f.run(&[SIM, &["--typed-vams", "load.vams"]].concat());
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains(error),
            "{run:?}"
        );
    }
    let src = "module m(inout electrical rail); analog I(rail) <+ V(rail); endmodule";
    fs::write(f.0.join("load.vams"), src).unwrap();
    for flag in ["--wave-out", "--json-out"] {
        let run = f.run(&[SIM, &["--typed-vams", "load.vams", flag, "./load.vams"]].concat());
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("overwrite")
        );
        assert_eq!(fs::read_to_string(f.0.join("load.vams")).unwrap(), src);
    }
}

#[test]
fn typed_dc_ac_and_tf_use_each_temperature_and_bias_jacobian() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "divider
Vin in 0 DC -1 AC 1
Rseries in out 10
.temp 0 80
.dc Vin -1 1 1
.ac lin 1 1000 1000
.tf V(out) Vin
.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical out);
analog begin
    if (V(out) >= 0) I(out) <+ $vt * V(out);
    else I(out) <+ 2 * $vt * V(out);
    I(out) <+ ddt(1e-6*V(out));
end endmodule
module other(inout electrical absent); analog I(absent) <+ 1; endmodule",
    )
    .unwrap();
    let common = [
        "--netlist",
        "bench.sp",
        "--typed-vams",
        "load.vams",
        "--top",
        "load",
    ];
    let rows = |command, flags: &[&str]| -> Vec<Vec<f64>> {
        f.success(&[&[command][..], &common, flags].concat())
            .lines()
            .skip(1)
            .map(|s| s.split(',').map(|n| n.parse().unwrap()).collect())
            .collect()
    };
    let close =
        |got: f64, expected: f64| assert!((got - expected).abs() < 1e-8, "{got} vs {expected}");
    let dc = rows("dc", &["--probe", "v(out)"]);
    let ac = rows("ac", &["--probe", "v(out)"]);
    let tf = rows("tf", &[]);
    assert_eq!((dc.len(), ac.len(), tf.len()), (6, 2, 2));
    for (i, temp) in [0., 80.].into_iter().enumerate() {
        let vt = (273.15 + temp) * 1.380649e-23 / 1.602176634e-19;
        for (j, vin) in [-1., 0., 1.].into_iter().enumerate() {
            let row = &dc[3 * i + j];
            assert_eq!(&row[..2], [temp, vin]);
            let g = if vin >= 0. { vt } else { 2. * vt };
            close(row[2], vin / (1. + 10. * g));
        }
        // AC and TF linearize at Vin = -1. DC sweep overrides are local to dc.
        let g = 2. * vt;
        let re = 1. + 10. * g;
        let im = 10. * std::f64::consts::TAU * 1000. * 1e-6;
        assert_eq!(&ac[i][..2], [temp, 1000.]);
        close(ac[i][2], re / (re * re + im * im));
        close(ac[i][3], -im / (re * re + im * im));
        assert_eq!(tf[i][0], temp);
        close(tf[i][1], 1. / re);
        close(tf[i][2], 10. + 1. / g);
        close(tf[i][3], 10. / re);
    }
}

#[test]
fn typed_analyses_reject_conditional_ddt_at_the_call_site() {
    let f = Fixture::new();
    for body in [
        "if (V(a)) I(a) <+ 1; else I(a) <+\n  ddt(V(a));",
        "I(a) <+ 0 ?\n  ddt(V(a)) : 1;",
        "if (0) begin I(a) <+ 1 + sin(\n  ddt(V(a))); end",
    ] {
        fs::write(
            f.0.join("load.vams"),
            format!("module load(inout electrical a);\nanalog {body}\nendmodule"),
        )
        .unwrap();
        for command in ["dc", "ac", "tf"] {
            let run = f.run(&[
                command,
                "--netlist",
                "bench.sp",
                "--typed-vams",
                "load.vams",
            ]);
            let err = String::from_utf8(run.stderr).unwrap();
            assert!(!run.status.success() && run.stdout.is_empty());
            assert!(
                err.contains("load.vams:3:3:") && err.contains("ddt") && err.contains("branch"),
                "{err}"
            );
        }
    }
}

#[test]
fn closed_loop_idt_matches_exact_rc_ac_and_ramp_response() {
    let f = Fixture::new();
    // The feedback path crosses the VAMS/SPICE boundary through Eerror.
    fs::write(
        f.0.join("bench.sp"),
        "integrator RC
Vin vin 0 PWL(0 0.4 4u 1.4) AC 1
Eerror err 0 vin out 1
.ac dec 4 1000 1e7
.tran 100n 4u 0 5n
.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module rc(inout electrical err,out);
analog I(out) <+ V(out) - idt(V(err)/1e-6);
endmodule",
    )
    .unwrap();
    let rows = |analysis| -> Vec<Vec<f64>> {
        f.success(&[
            analysis,
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(out)",
        ])
        .lines()
        .skip(1)
        .map(|line| line.split(',').map(|v| v.parse().unwrap()).collect())
        .collect()
    };
    let ac = rows("ac");
    assert_eq!(ac.len(), 17);
    for row in ac {
        let w = std::f64::consts::TAU * row[0] * 1e-6;
        let re = 1. / (1. + w * w);
        let error = (row[1] - re).hypot(row[2] + w * re);
        assert!(error <= 1e-4, "AC at {} Hz: {error:e}", row[0]);
    }
    let tran = rows("sim");
    assert_eq!(tran.len(), 40);
    for row in tran {
        let t = row[0] / 1e-6;
        let expected = 0.4 + 0.25 * (t + (-t).exp_m1());
        assert!(
            (row[1] - expected).abs() <= 1e-4,
            "transient at {t} us: {} vs {expected}",
            row[1]
        );
    }
}

#[test]
fn idt_with_clamped_feedback_is_rejected_before_dc_ac_or_transient_output() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module m(inout electrical a);
analog I(a) <+ idt(V(a)); endmodule",
    )
    .unwrap();
    fs::write(
        f.0.join("bench.sp"),
        "clamped integrator
Vbias a 0 0 AC 1
.option gmin=1e-2
.ac lin 1 1000 1000
.tran 1n 2n
.end",
    )
    .unwrap();
    for analysis in ["dc", "ac", "sim"] {
        let run = f.run(&[
            analysis,
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(a)",
        ]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(
            err.contains("load.vams:2:16:") && err.contains("idt") && err.contains("DC-singular"),
            "{err}"
        );
    }
}

#[test]
fn bound_integrator_checks_cover_periodic_monitor_and_replay_commands() {
    let f = Fixture::new();
    for (drive, law) in [("Vbias a 0 0", "idt(V(a))"), ("Rbias a 0 50", "idt(V(b))")] {
        fs::write(f.0.join("bench.sp"), format!("integrator\n{drive}\nRfeedback b 0 50\nRin pad 0 50\nVdd rail 0 1\n.tran 1n 20n\n.end")).unwrap();
        fs::write(
            f.0.join("load.vams"),
            format!("module m(inout electrical a,b);\nanalog I(a) <+ {law}; endmodule"),
        )
        .unwrap();
        let common = ["--netlist", "bench.sp", "--typed-vams", "load.vams"];
        for args in [
            &["pss", "--period", "4n", "--probe", "v(a)"][..],
            &["pss", "--autonomous", "--probe", "v(a)"],
            &[
                "pac",
                "--period",
                "4n",
                "--probe",
                "v(a)",
                "--frequency",
                "1k",
            ],
            &[
                "pnoise",
                "--period",
                "4n",
                "--probe",
                "v(a)",
                "--frequency",
                "1k",
            ],
            &["floquet", "--period", "4n", "--seam", "a,b"],
            &["soa", "--probe", "v(a)", "--limit", "1"],
            &["why"],
            &[
                "rerun",
                "--inputs",
                "pad",
                "--rail",
                "rail",
                "--output",
                "b",
                "--threshold",
                "0.5",
                "base.sv",
                "edit.sv",
            ],
            &[
                "multiverse",
                "--load-node",
                "b",
                "--vdiff",
                "a,b",
                "--fork",
                "1e-9",
                "--strobe",
                "8e-9",
                "--phase-step",
                "0",
                "--phases",
                "1",
                "--loads",
                "1",
                "--rise",
                "1e-9",
                "--max-load",
                "0.01",
            ],
        ] {
            let run = f.run(&[args, &common].concat());
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(
                !run.status.success()
                    && run.stdout.is_empty()
                    && err.contains("load.vams:2:16:")
                    && err.contains("DC-singular"),
                "{args:?}: {run:?}"
            );
        }
    }
}

#[test]
fn idt_uses_the_swept_control_bias() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module m(inout electrical a,ctrl);\nanalog I(a) <+ V(ctrl) * idt(V(a)); endmodule",
    )
    .unwrap();
    let args = [
        "dc",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(a)",
        "--typed-vams",
        "load.vams",
    ];
    for (sweep, points) in [("Vctrl 1 2 1", 2), ("Ibias 1 2 1 Vctrl 1 2 1", 4)] {
        fs::write(
            f.0.join("bench.sp"),
            format!("swept gain\nVctrl ctrl 0 0\nIbias a 0 0\n.dc {sweep}\n.end"),
        )
        .unwrap();
        let result = f.success(&args);
        f.success(&[
            "why",
            "--live",
            "--analysis",
            "dc",
            "--typed-vams",
            "load.vams",
            "--netlist",
            "bench.sp",
        ]);
        assert_eq!(result.lines().skip(1).count(), points);
        for row in result.lines().skip(1) {
            assert!(
                row.rsplit(',')
                    .next()
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
                    .abs()
                    < 1e-9
            );
        }
    }
    // Autonomous startup should reach the oscillation check at the first
    // requested voltage. The nominal zero gain would leave the state free.
    fs::write(
        f.0.join("bench.sp"),
        "swept gain\nVctrl ctrl 0 0\nIbias a 0 0\n.tran 1n 10n\n.end",
    )
    .unwrap();
    let run = f.run(&[
        "pvt",
        "pss",
        "--corner",
        "TT=bench.sp",
        "--vctrl",
        "1,2",
        "--probe",
        "v(a)",
        "--typed-vams",
        "load.vams",
    ]);
    let error = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && error.contains("Vctrl=1 V")
            && error.contains("no resolved periodic"),
        "{run:?}"
    );
    fs::write(
        f.0.join("bench.sp"),
        "swept gain\nVctrl ctrl 0 1\nIbias a 0 0\n.dc Vctrl 1 0 -1\n.end",
    )
    .unwrap();
    let run = f.run(&args);
    assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
}

#[test]
fn periodic_time_options_require_finite_values() {
    let f = Fixture::new();
    for args in [
        &["pss", "--period", "NaN"][..],
        &["pss", "--period", "2n", "--start", "inf"],
        &["pss", "--autonomous", "--period", "1e308T"],
        &["pss", "--autonomous", "--start", "NaN"],
        &[
            "pvt",
            "pss",
            "--corner",
            "TT=bench.sp",
            "--vctrl",
            "1,2",
            "--period",
            "inf",
        ],
        &[
            "pvt",
            "pss",
            "--corner",
            "TT=bench.sp",
            "--vctrl",
            "1,2",
            "--start",
            "NaN",
        ],
    ] {
        let run = f.run(&[args, &["--probe", "v(a)"]].concat());
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("finite"),
            "{run:?}"
        );
    }
}

#[test]
fn why_live_dc_checks_idt_at_the_requested_time() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module m(inout electrical a,ctrl);\nanalog I(a) <+ V(ctrl) * idt(V(a)); endmodule",
    )
    .unwrap();
    let args = [
        "why",
        "--live",
        "--analysis",
        "dc",
        "--netlist",
        "bench.sp",
        "--typed-vams",
        "load.vams",
        "--time",
        "1",
    ];
    for (initial, final_gain) in [(0, 1), (1, 0)] {
        fs::write(
            f.0.join("bench.sp"),
            format!("timed gain\nVctrl ctrl 0 PWL(0 {initial} 1 {final_gain})\nIbias a 0 0\n.end"),
        )
        .unwrap();
        let run = f.run(&args);
        assert_eq!(run.status.success(), final_gain == 1, "{run:?}");
        if final_gain == 0 {
            assert!(
                String::from_utf8_lossy(&run.stderr).contains("closed-loop idt"),
                "{run:?}"
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn empty_xdg_cache_home_uses_home_cache() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::new();
    let compiler = f.0.join("openvaf-r");
    fs::write(&compiler, "#!/bin/sh\necho compiled > model.osdi\n").unwrap();
    fs::set_permissions(&compiler, fs::Permissions::from_mode(0o700)).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args(["compile", "load.vams", "--openvaf-bin"])
        .arg(&compiler)
        .env_remove("ZAMS_CACHE_DIR")
        .env_remove("XEZIM_CACHE_DIR")
        .env("XDG_CACHE_HOME", "")
        .env("HOME", &f.0)
        .output()
        .unwrap();
    assert!(run.status.success(), "{run:?}");
    let path = PathBuf::from(String::from_utf8(run.stdout).unwrap().trim());
    assert!(path.is_file() && path.starts_with(f.0.join(".cache/zams/osdi")));
}

#[test]
fn kt5b_bridge_resolves_offline_with_its_checked_in_lockfile() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let run = Command::new(env!("CARGO"))
        .current_dir(root.join("tests_icarus_vpi/solver_bridge"))
        .args(["tree", "--offline", "--locked"])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(!root.join("crates/zams-vams/Cargo.lock").exists());
}

#[test]
fn manually_dispatched_silicon_steps_select_the_zams_bundle() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../.github/workflows/ci.yml");
    let ci = match fs::read_to_string(&path) {
        Ok(ci) => ci,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("Skipping workflow check ({} absent)", path.display());
            return;
        }
        Err(e) => panic!("Cannot read {}: {e}", path.display()),
    };
    let triggers: Vec<_> = ci
        .lines()
        .skip_while(|line| *line != "on:")
        .skip(1)
        .take_while(|line| line.is_empty() || line.starts_with(' '))
        .filter(|line| !line.trim().is_empty())
        .map(str::trim)
        .collect();
    assert_eq!(triggers, ["workflow_dispatch:"]);
    for suite in [
        "--test silicon_corpus",
        "--test dbeta",
        "cd crates/zams-solve",
    ] {
        let step = ci
            .split("      - ")
            .find(|step| step.contains(suite))
            .unwrap();
        assert!(
            step.lines().any(
                |line| line.trim() == "ZAMS_OSDI_DIR: ${{ github.workspace }}/third_party/osdi"
            ),
            "{suite}"
        );
    }
}

#[test]
fn release_tarballs_include_libloading_isc_notice() {
    let workflow = include_str!("../../../.github/workflows/release.yml");
    let archive = workflow
        .split_once("tar -czf")
        .unwrap()
        .1
        .split_once("tar -xzf")
        .unwrap()
        .0;
    assert!(archive
        .split_whitespace()
        .any(|s| s == "THIRD_PARTY_NOTICES.md"));
    let notices = include_str!("../../../THIRD_PARTY_NOTICES.md");
    let isc = notices
        .split_once("`libloading`")
        .unwrap()
        .1
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ");
    assert!(isc.contains("Copyright © 2015, Simonas Kazlauskas"));
    assert!(isc.contains("Permission to use, copy, modify, and/or distribute"));
    assert!(isc.contains("this permission notice appear in all copies."));
    assert!(isc.contains("THE SOFTWARE IS PROVIDED \"AS IS\""));
    assert!(isc.contains("USE OR PERFORMANCE OF THIS SOFTWARE."));
}

#[test]
fn release_workflow_verifies_both_linux_archives_before_publication() {
    let release = include_str!("../../../.github/workflows/release.yml");
    let (build, publish) = release.split_once("\n  publish:\n").unwrap();
    assert!(build.contains("on:\n  push:\n    tags: ['v*']\n"));
    assert!(build.contains("github.repository == 'ds54e/zams'"));
    assert!(!build.contains("contents: write"));
    for (arch, runner) in [("x86_64", "ubuntu-24.04"), ("aarch64", "ubuntu-24.04-arm")] {
        assert!(build.contains(&format!("arch: {arch}\n            runner: {runner}\n")));
        assert!(publish.contains(arch));
    }
    let mut actions = Vec::new();
    for line in release.lines() {
        if let Some((_, uses)) = line.split_once("uses: ") {
            let (action, sha) = uses
                .split_whitespace()
                .next()
                .unwrap()
                .split_once('@')
                .unwrap();
            assert_eq!(sha.len(), 40, "{action}");
            assert!(sha.bytes().all(|c| c.is_ascii_hexdigit()), "{action}");
            actions.push(action);
        }
    }
    assert_eq!(
        actions,
        [
            "actions/checkout",
            "actions/upload-artifact",
            "actions/download-artifact"
        ]
    );
    assert!(build.contains("build --release --locked"));
    assert!(build.contains("zams-bench --verify"));
    assert!(build.contains("zams-$tag-linux-$ARCH.tar.gz"));
    let (_, unpacked) = build.split_once("tar -xzf").unwrap();
    let (checks, _) = unpacked.split_once("sha256sum ").unwrap();
    assert!(checks.contains("--version") && checks.contains("floquet"));
    assert!(publish.contains("needs: build") && publish.contains("contents: write"));
    let (verify, upload) = publish.split_once("gh release create").unwrap();
    assert!(verify.contains("sha256sum --check --strict SHA256SUMS"));
    assert!(upload.contains("--verify-tag") && upload.contains("SHA256SUMS"));
}

#[test]
fn setup_zams_requires_a_release_and_verifies_before_extraction() {
    let action = include_str!("../../../.github/actions/setup-zams/action.yml");
    let (inputs, steps) = action.split_once("runs:\n  using: composite").unwrap();
    assert!(inputs.contains("version:") && inputs.contains("required: true"));
    assert!(steps.contains("TAG: ${{ inputs.version }}"));
    let (download, verified) = steps.split_once("sha256sum --check").unwrap();
    for marker in [
        "set -euo pipefail",
        "Linux-X64) arch=x86_64",
        "Linux-ARM64) arch=aarch64",
        "zams-$TAG-linux-$arch.tar.gz",
        "https://github.com/ds54e/zams/releases/download/$TAG",
        "$url/SHA256SUMS",
        "$url/$asset",
    ] {
        assert!(download.contains(marker), "{marker}");
    }
    assert!(!download.contains("tar -") && !download.contains("GITHUB_PATH"));
    let (_, installed) = verified.split_once("tar -xzf").unwrap();
    let (before_path, _) = installed.split_once("$GITHUB_PATH").unwrap();
    assert!(before_path.contains("zams --version"));
}

#[cfg(unix)]
#[test]
fn release_checks_verify_the_selected_osdi_bundle() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::new();
    let scripts = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../scripts");
    let cargo = f.0.join("cargo");
    fs::write(
        &cargo,
        r#"#!/bin/sh
set -eu
test -z "${ZAMS_OSDI_DIR+x}"
case "$1" in
  metadata) echo '{"packages":[],"workspace_members":[]}' ;;
  run) exec "$ZAMS_TEST_CLI" --version ;;
esac
"#,
    )
    .unwrap();
    fs::set_permissions(cargo, fs::Permissions::from_mode(0o700)).unwrap();
    let preferred = f.0.join("preferred");
    fs::create_dir(&preferred).unwrap();

    for script in ["setup_osdi_toolchain.sh", "check_release.sh"] {
        let mut cmd = Command::new("bash");
        cmd.arg(scripts.join(script));
        if script == "setup_osdi_toolchain.sh" {
            cmd.arg("--check-only");
        }
        let run = cmd
            .env("ZAMS_TEST_CLI", env!("CARGO_BIN_EXE_zams"))
            .env("ZAMS_OSDI_DIR", &preferred)
            .env(
                "PATH",
                std::env::join_paths(
                    std::iter::once(f.0.clone())
                        .chain(std::env::split_paths(&std::env::var_os("PATH").unwrap())),
                )
                .unwrap(),
            )
            .output()
            .unwrap();
        assert!(!run.status.success());
        assert!(
            String::from_utf8_lossy(&run.stderr)
                .contains(&format!("MISSING: {}/bin/openvaf-r", preferred.display())),
            "{script}: {run:?}"
        );
    }
}

#[test]
fn typed_noise_ranks_combined_source_power_before_cutoff() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        r#"module load(inout electrical b);
           analog I(b) <+ V(b) + white_noise(6e-18, "thermal")
                         + white_noise(8e-18, "shot") + white_noise(5e-18, "thermal");
           endmodule"#,
    )
    .unwrap();
    fs::write(
        f.0.join("bench.sp"),
        "noise\nVin a 0 ac 1\nGm b 0 a 0 1\n.noise V(b) Vin lin 1 1k 1k",
    )
    .unwrap();
    for k in ["1", "3"] {
        let csv = f.success(&[
            "noise",
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--top-k",
            k,
        ]);
        let rows: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|l| l.split(',').collect::<Vec<_>>())
            .collect();
        assert_eq!(rows.len(), if k == "1" { 1 } else { 2 }, "{csv}");
        assert_eq!(&rows[0][3..5], ["1", "\"thermal\""]);
        assert!((rows[0][5].parse::<f64>().unwrap() / 11e-18 - 1.).abs() < 1e-10);
        assert!((rows[0][1].parse::<f64>().unwrap() / 19e-18 - 1.).abs() < 1e-10);
        if k == "3" {
            assert_eq!(&rows[1][3..5], ["2", "\"shot\""]);
        }
    }
}

#[test]
fn typed_resistor_matches_native_noise_spectra_and_two_port_noise_figure() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        r#"module load(inout electrical a,b);
           parameter real r=50;
           analog I(a,b) <+ V(a,b)/r + white_noise(4*1.380649e-23*$temperature/r, "thermal");
           endmodule"#,
    )
    .unwrap();
    for (cmd, circuit) in [
        (
            "noise",
            "Vin a 0 dc 1 ac 1\nGload b 0 b 0 .02\n.noise V(b) Vin lin 3 1k 3k",
        ),
        ("sp", "P1 a 0 z0=50\nP2 b 0 z0=50\n.sp lin 3 1k 3k 1"),
    ] {
        let args = [cmd, "--netlist", "bench.sp"];
        for celsius in [0., 80.] {
            let deck = format!("thermal resistor\n{circuit}\n.temp {celsius}\n");
            fs::write(f.0.join("bench.sp"), format!("{deck}Rtest a b 50\n.end")).unwrap();
            let reference = f.success(&args);
            fs::write(f.0.join("bench.sp"), format!("{deck}.end")).unwrap();
            let actual =
                f.success(&[&args[..], &["--typed-vams", "load.vams", "--top", "load"]].concat());
            if cmd == "noise" {
                let ranked = f
                    .success(&[&args[..], &["--typed-vams", "load.vams", "--top-k", "1"]].concat());
                assert!(
                    ranked
                        .lines()
                        .skip(1)
                        .all(|row| row.contains("\"thermal\"")),
                    "{ranked}"
                );
            }
            let rows = |s: &str| -> Vec<Vec<f64>> {
                s.lines()
                    .skip(1)
                    .map(|line| line.split(',').map(|v| v.parse().unwrap()).collect())
                    .collect()
            };
            let expected = rows(&reference);
            let actual = rows(&actual);
            assert_eq!(actual.len(), 3);
            assert_eq!(actual.len(), expected.len());
            for (actual, expected) in actual.iter().zip(expected) {
                assert!(expected[if cmd == "noise" { 1 } else { 9 }] > 0.);
                let count = if cmd == "noise" { 3 } else { 14 };
                for (&a, e) in actual[..count].iter().zip(&expected[..count]) {
                    assert!(
                        (a - e).abs() <= 1e-9 * e.abs().max(1e-30),
                        "{cmd}: {a} vs {e}"
                    );
                }
            }
        }
    }
}

#[test]
fn typed_diode_converges_from_five_volts_and_noise_leaves_transient_bit_identical() {
    let f = Fixture::new();
    let deck = "diode\nVd in 0 5\nRseries in out 1000\n.dc Vd 0 5 1\n.tran 1n 3n\n.end";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = [
        "--netlist",
        "bench.sp",
        "--typed-vams",
        "load.vams",
        "--probe",
        "v(out)",
    ];
    let model = "module load(inout electrical out); analog I(out) <+ 1e-12*(limexp(V(out)/$vt)-1)";
    fs::write(f.0.join("load.vams"), format!("{model}; endmodule")).unwrap();
    let run = |cmd| f.success(&[&[cmd][..], &args].concat());
    let tran = run("sim");
    let dc = run("dc");
    let last = dc
        .lines()
        .last()
        .unwrap()
        .split(',')
        .next_back()
        .unwrap()
        .parse::<f64>()
        .unwrap();
    let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    assert!(
        (last - vt * ((5. - last) / 1e-9 + 1.).ln()).abs() < 1e-9,
        "{last}"
    );
    // This PSD is undefined at the visited biases. Only a noise analysis may evaluate it.
    fs::write(
        f.0.join("load.vams"),
        format!("{model} + white_noise(ln(-1)); endmodule"),
    )
    .unwrap();
    assert_eq!(dc, run("dc"));
    assert_eq!(tran, run("sim"));
}

#[test]
fn periodic_noise_uses_the_typed_branch_on_the_recorded_orbit() {
    let f = Fixture::new();
    let tank = include_str!("analysis/forced_tank.sp");
    fs::write(f.0.join("bench.sp"), tank).unwrap();
    let args = [
        "pnoise",
        "--netlist",
        "bench.sp",
        "--period",
        "1",
        "--probe",
        "v(out)",
        "--frequency",
        "0.47",
    ];
    let reference = f.success(&args);
    fs::write(f.0.join("bench.sp"), tank.replace("R1 in r 0.01", "")).unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical in,r);
        analog I(in,r) <+ V(in,r)/0.01 + white_noise(4*1.380649e-23*$temperature/0.01); endmodule",
    )
    .unwrap();
    let actual = f.success(&[&args[..], &["--typed-vams", "load.vams"]].concat());
    let power = |out: &str| {
        out.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    assert!(power(&reference) > 0.);
    assert!((power(&actual) / power(&reference) - 1.).abs() < 1e-8);
}

#[test]
fn typed_flicker_matches_power_law_in_noise_and_sp_over_four_decades() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        r#"module load(inout electrical b,ctrl);
        analog I(b) <+ V(b)/50 - flicker_noise(1e-16*V(ctrl), V(ctrl)-0.5, "excess")
                               + white_noise(1e-24, "floor");
        endmodule"#,
    )
    .unwrap();
    for (cmd, cards) in [
        ("noise", "Vin a 0 dc 0 ac 1\n.noise V(b) Vin dec 2 1 10k"),
        ("sp", "P1 a 0 z0=50\nP2 b 0 z0=50\n.sp dec 2 1 10k 1"),
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!("flicker transfer\nVctrl ctrl 0 2\nGm b 0 a 0 .02\n{cards}\n.end"),
        )
        .unwrap();
        let args = [cmd, "--netlist", "bench.sp", "--typed-vams", "load.vams"];
        let csv = f.success(&args);
        let points: Vec<Vec<f64>> = csv
            .lines()
            .skip(1)
            .map(|row| row.split(',').map(|v| v.parse().unwrap()).collect())
            .collect();
        assert_eq!(points.len(), 9);
        assert_eq!(points[0][0], 1.);
        assert!((points[8][0] / 1e4 - 1.).abs() < 1e-12);
        for point in points {
            let expected = 2e-16 / point[0].powf(1.5) + 1e-24;
            // In .noise the output sees 50 ohms. In .sp the matched load
            // halves that impedance, and the forward power gain is unity.
            let density = if cmd == "noise" {
                point[1] / 50_f64.powi(2)
            } else {
                (10_f64.powf(point[9] / 10.) - 1.) * 1.380649e-23 * 290. * 50. / 25_f64.powi(2)
            };
            assert!(
                (density / expected - 1.).abs() <= 1e-6,
                "{cmd} {} Hz: {density:e} vs {expected:e}",
                point[0]
            );
        }
        if cmd == "noise" {
            let ranked = f.success(&[&args[..], &["--top-k", "2"]].concat());
            assert_eq!(ranked.matches("\"excess\"").count(), 9);
            assert_eq!(ranked.matches("\"floor\"").count(), 9);
        }
    }
}

#[test]
fn periodic_noise_rejects_active_typed_flicker() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical tank); analog I(tank) <+ flicker_noise(1e-18, 1); endmodule",
    )
    .unwrap();
    for (deck, mode) in [
        (
            "forced\nR1 tank 0 50\n.tran 1n 32n\n.end",
            ["--period", "32n"].as_slice(),
        ),
        (
            include_str!("analysis/leeson_rlc.sp"),
            &["--autonomous", "--top-k", "0"],
        ),
    ] {
        fs::write(f.0.join("bench.sp"), deck).unwrap();
        let args = [
            "pnoise",
            "--netlist",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(tank)",
            "--frequency",
            "1meg",
        ];
        let run = f.run(&[&args[..], mode].concat());
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&run.stderr).contains("flicker"),
            "{run:?}"
        );
    }
}

#[test]
fn ihp_pnpmpa_noise_reaches_forced_and_autonomous_cli() {
    let f = Fixture::new();
    let model = include_str!("../../zams-solve/tests/support/pnpmpa.lib");
    let biased =
        format!("{model}\nXq c b 0 pnpMPA\nVdd dd 0 -1.5\nRload dd c 1.2k\nVb b 0 -.86 ac 1");
    fs::write(
        f.0.join("bench.sp"),
        format!("biased PNP\n{biased}\n.noise V(c) Vb lin 1 1 1\n.tran 1n 32n\n.end"),
    )
    .unwrap();
    let psd = |csv: String| {
        csv.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let stationary = psd(f.success(&["noise", "--netlist", "bench.sp"]));
    let forced = psd(f.success(&[
        "pnoise",
        "--netlist",
        "bench.sp",
        "--period",
        "32n",
        "--probe",
        "v(c)",
        "--frequency",
        "0",
        "--method",
        "be",
    ]));
    assert!((forced / stationary - 1.).abs() <= 1e-6);

    // Couple the biased collector's fluctuations into the oscillator.
    let tank = include_str!("analysis/leeson_rlc.sp");
    fs::write(
        f.0.join("bench.sp"),
        tank.replace(".end", &format!("{biased}\nGcouple tank 0 c 0 100u\n.end")),
    )
    .unwrap();
    let csv = f.success(&[
        "pnoise",
        "--autonomous",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(tank)",
        "--frequency",
        "1meg",
        "--top-k",
        "6",
    ]);
    let pnp: Vec<_> = csv
        .lines()
        .find(|row| row.contains("\"xq.qpnpmpa\""))
        .unwrap()
        .split(',')
        .collect();
    assert!(pnp[7].parse::<f64>().unwrap() > 0.);
    assert_eq!(pnp[8].parse::<f64>().unwrap(), 1.);
}

#[test]
fn typed_delay_checkpoint_ignores_source_locations_and_detects_law_changes() {
    let f = Fixture::new();
    let deck = "Delay checkpoint\nVin in 0 PWL(0 0 0.3n 1 1n -1)\nRload out 0 1\n.tran 10p 2n";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    for td in ["0", "37p"] {
        let model = format!("module m(inout electrical in,out); analog I(out) <+ -2*absdelay(V(in),{td}); endmodule");
        let run = |extra: &[&str]| {
            f.run(
                &[
                    &[
                        "sim",
                        "--netlist",
                        "bench.sp",
                        "--typed-vams",
                        "load.vams",
                        "--probe",
                        "v(out)",
                        "--profile",
                    ][..],
                    extra,
                ]
                .concat(),
            )
        };
        fs::write(f.0.join("load.vams"), &model).unwrap();
        let saved = run(&["--save-state", "state", "--save-at", "3.7e-10"]);
        let log = String::from_utf8_lossy(&saved.stderr);
        assert!(saved.status.success(), "{log}");
        let saved_at: f64 = log_field(&log, "saved analog checkpoint at ")
            .parse()
            .unwrap();
        let trace = String::from_utf8(saved.stdout).unwrap();
        let expected: Vec<_> = trace
            .lines()
            .skip(1)
            .filter(|s| s.split_once(',').unwrap().0.parse::<f64>().unwrap() > saved_at)
            .collect();
        assert!(expected.len() > 2);
        fs::write(
            f.0.join("load.vams"),
            model.replace("analog", "\n  // source moved\nanalog\n  "),
        )
        .unwrap();
        let resumed = run(&["--restart", "state"]);
        let resumed_log = String::from_utf8_lossy(&resumed.stderr);
        assert!(resumed.status.success(), "{resumed_log}");
        assert!(String::from_utf8(resumed.stdout)
            .unwrap()
            .lines()
            .skip(1)
            .eq(expected));
        assert_eq!(
            log_field(&log, "trajectory_hash="),
            log_field(&resumed_log, "trajectory_hash=")
        );
        fs::write(f.0.join("load.vams"), model.replace("-2*", "-3*")).unwrap();
        let changed = run(&["--restart", "state"]);
        assert!(!changed.status.success() && changed.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&changed.stderr)
                .contains("checkpoint circuit or configuration mismatch"),
            "{changed:?}"
        );
    }
}

#[test]
fn eg_td_keeps_value_and_trailing_options_and_reports_effective_tral() {
    let f = Fixture::new();
    let deck = "Controlled sources
Vin in 0 PWL(0 0 1n 1)
Rload g 0 1
Ebad out 0 VALUE = {3} TD=1n
Etab tab 0 TABLE {v(in)} = (0,0) (1,2) TD=37p interp=pchip
Gtab 0 g TABLE {v(in)} = (0,0) (1,2) TD=37p m=2
Glin 0 g in 0 1 TD={30p + 7p} m=2
.tran 100p 2n";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = [
        "sim",
        "--netlist",
        "bench.sp",
        "--probe",
        "v(out),v(tab),v(g)",
        "--tral",
        "on",
    ];
    let result = f.run(&args);
    assert!(result.status.success(), "{result:?}");
    let src = String::from_utf8(result.stdout).unwrap();
    // At 0.5 ns the delayed ramp is 0.463 V. The two-knot PCHIP
    // has zero endpoint slopes; the G table is linear in the interior.
    let row: Vec<f64> = src
        .lines()
        .nth(5)
        .unwrap()
        .split(',')
        .map(|n| n.parse().unwrap())
        .collect();
    assert_eq!(row[0], 5e-10);
    assert_eq!(row[1], 3.);
    let x = 0.463;
    assert!(
        (row[2] - 2. * x * x * (3. - 2. * x)).abs() < 1e-5,
        "{row:?}"
    );
    assert!((row[3] - 6. * x).abs() < 1e-12, "{row:?}");
    let final_row: Vec<f64> = src
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|n| n.parse().unwrap())
        .collect();
    assert_eq!(final_row[2], 2.);
    assert!(String::from_utf8_lossy(&result.stderr).contains("tral_enabled=false"));
    assert!(f
        .success(&[&args[..], &["--json-out", "-"]].concat())
        .contains("\"tral_enabled\":false"));
}

#[test]
fn verify_ngspice_rejects_eg_td_at_the_card() {
    let f = Fixture::new();
    for card in [
        "E1 out 0 in 0 3 TD=1n",
        "G1 out 0 in 0 3 td = 1n",
        "E1 out 0 VALUE = {3} TD=1n",
        "G1 out 0 POLY(1) (in,0) 0 1 TD=1n",
        "E1 out 0 TABLE {v(in)} = (0,0) (1,2) TD=37p interp=pchip",
        "G1 out 0 in 0 3 TD=0",
    ] {
        fs::write(
            f.0.join("bench.sp"),
            format!("Reference\nVin in 0 1\n{card}\nRload out 0 1\n.tran 100p 2n"),
        )
        .unwrap();
        let run = f.run(&[
            "sim",
            "--netlist",
            "bench.sp",
            "--probe",
            "v(out)",
            "--verify-ngspice",
        ]);
        assert!(
            !run.status.success() && run.stdout.is_empty(),
            "{card}: {run:?}"
        );
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            err.contains("bench.sp:3") && err.contains("ngspice-47 does not support E/G TD="),
            "{err}"
        );
    }
}

#[test]
fn laplace_butterworth_step_and_portable_restart() {
    use std::f64::consts::PI;
    use zams_solve::Complex64 as Z;
    let f = Fixture::new();
    let deck = "5th order Butterworth, cutoff 1 Mrad/s
Vin in 0 PWL(0 0 1p 1)
Ef out 0 LAPLACE in 0 1 / 1,3.23606797749979e-6,5.23606797749979e-12,
+ 5.23606797749979e-18,3.23606797749979e-24,1e-30
.tran 20n 12u 0 2n";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(out)"];
    let simulate = |flags: &[&str]| f.success(&[&args[..], flags].concat());
    let save = |workers| {
        simulate(&[
            "--threads",
            workers,
            "--save-at",
            "2.43e-6",
            "--save-state",
            "state",
        ])
    };
    let serial = save("1");
    let resume = |workers| simulate(&["--threads", workers, "--restart", "state"]);
    let resumed = resume("1");
    assert!(fs::read(f.0.join("state"))
        .unwrap()
        .starts_with(b"XAMSCKP2"));
    assert_eq!(serial, save("20"));
    assert_eq!(resumed, resume("20"));
    let rest: Vec<_> = resumed.lines().skip(1).collect();
    assert!(rest.len() > 400 && serial.lines().collect::<Vec<_>>().ends_with(&rest));
    // Residues of 1/(s*D(s)) at the distinct unit Butterworth poles.
    let poles: Vec<_> = (0..5)
        .map(|k| {
            let theta = PI * f64::from(2 * k + 6) / 10.;
            Z::new(theta.cos(), theta.sin())
        })
        .collect();
    let mut worst = 0f64;
    for row in serial.lines().skip(1) {
        let (t, v) = row.split_once(',').unwrap();
        let time = t.parse::<f64>().unwrap() * 1e6;
        let mut expected = 1.;
        for &p in &poles {
            let denominator = poles
                .iter()
                .filter(|&&q| q != p)
                .fold(p, |r, &q| r * (p - q));
            let (sin, cos) = (p.im * time).sin_cos();
            expected += (Z::new(cos, sin) * (p.re * time).exp() / denominator).re;
        }
        worst = worst.max((v.parse::<f64>().unwrap() - expected).abs());
    }
    eprintln!("maximum Butterworth step error {worst:e}");
    assert!(worst < 1e-5, "max step error {worst:e}");
    fs::write(f.0.join("bench.sp"), deck.replace("1e-30", "1.1e-30")).unwrap();
    let changed = f.run(&[&args[..], &["--restart", "state", "--threads", "20"]].concat());
    assert!(
        !changed.status.success() && String::from_utf8_lossy(&changed.stderr).contains("mismatch")
    );
}

#[test]
fn laplace_origin_pole_in_unity_feedback_matches_closed_loop_ac() {
    let f = Fixture::new();
    let deck = "unity feedback\nV1 in 0 DC 1 AC 1\nEf out 0 LAPLACE in out 2 / 0,3,0.5\n.ac dec 4 0.01 100";
    fs::write(f.0.join("bench.sp"), deck).unwrap();
    let csv = f.success(&["ac", "--netlist", "bench.sp", "--probe", "v(out)"]);
    assert_eq!(csv.lines().count(), 18);
    for row in csv.lines().skip(1) {
        use zams_solve::Complex64 as Z;
        let v: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
        let w = std::f64::consts::TAU * v[0];
        let expected = Z::new(2., 0.) / Z::new(2. - 0.5 * w * w, 3. * w);
        assert!((Z::new(v[1], v[2]) - expected).abs() < 1e-9, "{row}");
    }
}

#[test]
fn laplace_rejects_bad_laws_at_the_card_and_preserves_uic_diagnostic() {
    let f = Fixture::new();
    let deck = "invalid filter\nVd in 0 2\nEf y 0 LAPLACE in 0 LAW\n.tran 1n 3n";
    let args = ["sim", "--netlist", "bench.sp", "--probe", "v(y)"];
    for law in [
        "1 / 0,0,1",
        "0,1 / 0,1",
        "1 / 0,1,-1",
        "0 / 1,-1",
        "1 / 1,0,1",
        "1 / 1,1,1,1",
        "1,1 / 1",
        "1 / 1,2,0",
        "1 / 1,9,36,84,126,126,84,36,9,1",
        "1 /",
        "1 / 1 / 1",
    ] {
        fs::write(f.0.join("bench.sp"), deck.replace("LAW", law)).unwrap();
        let run = f.run(&args);
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success()
                && run.stdout.is_empty()
                && log.contains("bench.sp:3:")
                && log.contains("LAPLACE"),
            "{law}: {log}"
        );
    }
    let uic = |source| {
        fs::write(
            f.0.join("bench.sp"),
            format!("uic\nV1 in 0 2\nE1 y 0 {source}\n.tran 1n 3n uic"),
        )
        .unwrap();
        f.run(&args)
    };
    let baseline = uic("in 0 1");
    let filtered = uic("LAPLACE in 0 2 / 2");
    assert_eq!(baseline.status, filtered.status);
    assert_eq!(baseline.stdout, filtered.stdout);
    if !baseline.status.success() {
        assert_eq!(baseline.stderr, filtered.stderr);
    }
}

#[path = "../../zams-solve/tests/support/json.rs"]
#[allow(dead_code)]
mod json;

#[test]
fn pvt_sim_forwards_profile_and_keeps_json_stdout_parseable() {
    let f = Fixture::new();
    fs::write(f.0.join("corner.sp"), "corner\nV1 x 0 1\n.tran 1n 4n").unwrap();
    let base = [
        "pvt",
        "sim",
        "--corner",
        "slow=corner.sp",
        "--probe",
        "v(x)",
    ];
    let profile = f.run(&[&base[..], &["--profile"]].concat());
    assert!(profile.status.success());
    assert!(String::from_utf8_lossy(&profile.stderr).contains("trajectory_hash="));
    assert!(profile.stdout.starts_with(b"[slow]\n"));
    let args = [&base[..], &["--profile", "--json-out", "-"]].concat();
    let one = f.success(&args);
    assert_eq!(
        one,
        f.success(&[
            "sim",
            "--netlist",
            "corner.sp",
            "--probe",
            "v(x)",
            "--json-out",
            "-"
        ])
    );
    assert_eq!(json::parse(&one)["t_last"].number(), 4e-9);
    let both = f.success(&[&args[..], &["--corner", "fast=corner.sp", "--jobs", "1"]].concat());
    let report = json::parse(&both);
    for corner in ["slow", "fast"] {
        assert_eq!(report[corner]["t_last"].number(), 4e-9);
    }
}

#[cfg(unix)]
#[test]
fn compile_keeps_symbolic_model_parameters_and_implicit_ground() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::new();
    let compiler = f.0.join("compiler");
    fs::write(&compiler, "#!/bin/sh\nprintf abc > model.osdi\n").unwrap();
    fs::set_permissions(&compiler, fs::Permissions::from_mode(0o700)).unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module monitor(input logic d); endmodule
        module load(inout electrical a,b);
            electrical gnd;
            monitor u(gnd);
            parameter real r_base = 500.0;
            parameter real r_load = 2.0*r_base;
            analog begin
                I(0,a) <+ V(0,a)/r_load;
                I(b,gnd) <+ V(gnd,a)/r_base;
            end
        endmodule",
    )
    .unwrap();
    let path = f.success(&["compile", "load.vams", "--openvaf-bin", "compiler"]);
    let va = fs::read_to_string(PathBuf::from(path.trim()).with_file_name("model.va")).unwrap();
    for expected in [
        "module load_analog(a, b);",
        "parameter real r_base = 5e2;",
        "parameter real r_load = (2e0 * r_base);",
        "I(a) <+ -(((-V(a)) / r_load));",
        "I(b) <+ ((-V(a)) / r_base);",
    ] {
        assert!(va.contains(expected), "missing {expected} in {va}");
    }
    for bad in ["gnd", "I(0", "V(0", "load_r"] {
        assert!(!va.contains(bad), "{va}");
    }
}

#[test]
fn compile_reports_an_unresolved_parameter_before_invoking_openvaf() {
    let f = Fixture::new();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical a);
            parameter real r_load = missing;
            analog I(a) <+ V(a)/r_load;
        endmodule",
    )
    .unwrap();
    let run = f.run(&["compile", "load.vams", "--openvaf-bin", "missing"]);
    assert!(!run.status.success());
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        err.contains("cannot resolve default for parameter 'r_load'"),
        "{err}"
    );
}

#[test]
fn typed_vams_power_chain_drives_the_left_associative_current() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "power chain\nVbias rail 0 1\n.tran 1n 2n\n.end",
    )
    .unwrap();
    fs::write(
        f.0.join("load.vams"),
        "module load(inout electrical rail);
            analog I(rail) <+ 2.0 ** 3.0 ** 2.0;
        endmodule",
    )
    .unwrap();
    let trace = f.success(&[SIM, &["--typed-vams", "load.vams"]].concat());
    let (_, current) = trace.lines().nth(1).unwrap().split_once(',').unwrap();
    assert_eq!(current.parse::<f64>().unwrap(), -64.);
}
