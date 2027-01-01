//! Compare complete study reports, accepted stages and all MNA unknowns.
//! Run the timing case separately in release mode with --ignored --nocapture.
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/result.rs"]
mod result;
#[path = "support/test_dir.rs"]
mod test_dir;

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::time::Instant;
use zams_solve::{linear::Backend, parse_netlist, BranchPool, Circuit, Config, Result, Simulator};

const WORKERS: [usize; 4] = [1, 4, 8, 20];
const CMOS: &str = "CMOS interconnect
.param vcc=1.2 scale_r=1
.model nch nmos level=1 vto=0.36 kp=190u lambda=.035
.model pch pmos level=1 vto=-0.38 kp=96u lambda=.03
Vdd dd 0 {vcc}
Vin in 0 pulse(0 1.2 2p 5p 5p 20p 60p)
Mp q in dd dd pch W=1u L=180n
Mn q in 0 0 nch W=500n L=180n
R1 q out {scale_r*1000}
C1 out 0 10f
.tran 1p 50p
.meas tran vfinal find v(out) at=50p
.end
";

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let dir = test_dir::create("shared-tape-mc");
        fs::write(dir.join("tt.sp"), CMOS).unwrap();
        fs::write(
            dir.join("mc.sp"),
            CMOS.replace("scale_r=1", "scale_r={agauss(1,0.12,3)}"),
        )
        .unwrap();
        Self(dir)
    }

    fn zams(&self) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0);
        cmd
    }

    fn study(&self, args: &[&str], jobs: usize, cold: bool) -> (String, String) {
        let mut cmd = self.zams();
        cmd.args(["study", "sim", "--probe", "v(out)", "-o", "points.json"])
            .args(args)
            .arg("--jobs")
            .arg(jobs.to_string());
        // Explicit cx selects the independent child process path. It must
        // reproduce the omitted preset on the shared in-process tape.
        if cold {
            cmd.args(["--preset", "cx"]);
        }
        let output = cmd.output().unwrap();
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{log}");
        let text = fs::read_to_string(self.0.join("points.json")).unwrap();
        assert!(!text.contains(r#""truncated":true"#));
        (result::serial_provenance(&text), log)
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn seeds() -> Vec<String> {
    (0..32)
        .flat_map(|i| ["--corner".into(), format!("{i}=mc.sp")])
        .chain(["--param-seed".into(), "{corner}".into()])
        .collect()
}

#[test]
fn pvt_and_gaussian_parameter_draws_match_independent_json_and_measurements() {
    let dir = Fixture::new();
    let seeds = seeds();
    let draws = seeds.iter().map(String::as_str).collect::<Vec<_>>();
    let axes = [
        "--temp",
        "-40,27,85,125",
        "--set",
        "vcc=1,1.05,1.15,1.2,1.25,1.3,1.35,1.4",
    ];
    let mut grid = vec!["--corner", "tt=tt.sp"];
    grid.extend(axes);
    for args in [grid, draws] {
        let reference = dir.study(&args, 1, true);
        assert_eq!(reference.0.matches("\"measurements\"").count(), 32);
        assert_eq!(reference.1.matches("vfinal = ").count(), 32);
        let unique: std::collections::BTreeSet<_> = reference
            .1
            .lines()
            .filter_map(|line| line.split_once("vfinal = ").map(|(_, v)| v))
            .collect();
        assert_eq!(unique.len(), 32);
        for workers in WORKERS {
            assert_eq!(
                dir.study(&args, workers, false),
                reference,
                "{workers} jobs"
            );
        }
    }
}

#[test]
fn print_grid_csv_and_untruncated_machine_report_match_child_processes() {
    let dir = Fixture::new();
    for json in [false, true] {
        let run = |jobs: usize, cold: bool| {
            let mut cmd = dir.zams();
            cmd.args([
                "study",
                "sim",
                "--corner",
                "ff=tt.sp",
                "--corner",
                "ss=mc.sp",
                "--set",
                "vcc=1,1.05,1.1,1.2",
                "--temp",
                "-40,27,125",
                "--probe",
                "v(out),v(q,out),i(vdd)",
                "--jobs",
            ])
            .arg(jobs.to_string());
            if json {
                cmd.args(["--json", "-o", "full.json"]);
            }
            if cold {
                cmd.args(["--preset", "cx"]);
            }
            let output = cmd.output().unwrap();
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            let complete = if json {
                let report = fs::read_to_string(dir.0.join("full.json")).unwrap();
                assert_eq!(report.matches("\"measurements\"").count(), 24);
                report
            } else {
                let csv = std::str::from_utf8(&output.stdout).unwrap();
                assert_eq!(csv.lines().count(), 2 * (2 + 12 * 50));
                assert!(csv.contains("\"v(q,out)\""));
                String::new()
            };
            (complete, output.stdout, output.stderr)
        };
        let reference = run(1, true);
        for workers in WORKERS {
            assert!(
                reference == run(workers, false),
                "different report at {workers} workers (json={json})"
            );
        }
    }
}

#[test]
fn changed_connectivity_and_device_count_use_independent_layouts() {
    let dir = Fixture::new();
    fs::write(
        dir.0.join("rewired.sp"),
        CMOS.replace("R1 q out", "R1 dd out"),
    )
    .unwrap();
    fs::write(
        dir.0.join("extra.sp"),
        CMOS.replace(".tran", "R2 out aux 400\nC2 aux 0 2f\n.tran"),
    )
    .unwrap();
    let args = [
        "--corner",
        "tt=tt.sp",
        "--corner",
        "rewired=rewired.sp",
        "--corner",
        "extra=extra.sp",
        "--corner",
        "repeat=tt.sp",
    ];
    let reference = dir.study(&args, 1, true);
    let readings: Vec<_> = reference
        .1
        .lines()
        .filter_map(|line| line.split_once("vfinal = ").map(|(_, v)| v))
        .collect();
    assert_eq!(readings.len(), 4);
    assert_ne!(readings[0], readings[1]);
    assert_ne!(readings[0], readings[2]);
    assert_eq!(readings[0], readings[3]);
    for workers in WORKERS {
        assert_eq!(dir.study(&args, workers, false), reference);
    }
}

#[test]
fn alter_replacement_and_additions_never_reuse_the_preceding_layout() {
    let dir = Fixture::new();
    let altered = CMOS.replace(
        ".end",
        ".alter changed
R1 dd out 1k
.alter loaded
Rload out aux 5k
Caux aux 0 30f
.alter nominal
.param vcc=1.1
.end",
    );
    fs::write(dir.0.join("alter.sp"), altered).unwrap();
    let args = ["--corner", "alt=alter.sp"];
    let independent = dir.study(&args, 1, true);
    assert_eq!(independent.1.matches("vfinal = ").count(), 4);
    for workers in WORKERS {
        assert_eq!(dir.study(&args, workers, false), independent);
    }
}

#[test]
fn native_series_resistance_can_collapse_and_reopen_a_private_node() {
    let dir = Fixture(native::build_dir());
    let source =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    native::compile(&source, &dir.0.join("mos4.osdi"), &[]);
    // mock_mos4 stamps 2 mF and 3 mF gate capacitors. Millisecond
    // pulses resolve the drain response for both layouts on the cx mesh.
    let mut deck = String::from(
        "CMOS mismatch
.param series=40
.model nch mos4
Vdd dd 0 1.2
Vin in 0 pulse(0 1.2 2m 5m 5m 20m 60m)
Rl dd out 1k
N1 out in 0 0 nch rd={series} w=1u l=500n
C1 out 0 10f
",
    );
    // Exercise the sparse solver and multi-device scatter schedules.
    for i in 2..=40 {
        writeln!(
            deck,
            "R{i} dd p{i} {}\nN{i} p{i} in 0 0 nch rd={{series}} w=1u l=500n\nC{i} p{i} 0 12f",
            850 + i
        )
        .unwrap();
    }
    deck.push_str(".tran 1m 50m\n.meas tran vfinal find v(out) at=50m\n.end\n");
    fs::write(dir.0.join("native.sp"), deck).unwrap();
    // rd=0 collapses the internal drain. The identity and number of
    // external terminals stay fixed throughout this sequence.
    let args = [
        "--corner",
        "tt=native.sp",
        "--osdi",
        "mos4.osdi",
        "--temp",
        "-25,85",
        "--set",
        "series=40,20,0,50,40,0,20,40",
    ];
    let reference = dir.study(&args, 1, true);
    assert_eq!(reference.1.matches("vfinal = ").count(), 16);
    assert_eq!(reference.0.matches(r#""tral_enabled":false"#).count(), 16);
    assert_eq!(reference.0.matches(r#""active_evals":"#).count(), 16);
    assert!(!reference.0.contains(r#""active_evals":0"#));
    let active = dir.study(&[&args[..], &["--tral", "on"]].concat(), 1, true);
    assert_eq!(active.0.matches(r#""tral_enabled":true"#).count(), 16);
    assert_eq!(active.0.matches(r#""active_evals":"#).count(), 16);
    assert!(!active.0.contains(r#""active_evals":0"#));
    for workers in WORKERS {
        assert_eq!(dir.study(&args, workers, false), reference);
        let threads = workers.to_string();
        let mut solver_args = args.to_vec();
        solver_args.extend(["--threads", threads.as_str()]);
        assert_eq!(dir.study(&solver_args, 1, false), reference);
    }
}

#[test]
fn standalone_mc_keeps_all_32_rows_at_every_thread_budget() {
    let dir = Fixture::new();
    let report = |threads: usize| {
        let file = format!("trials-{threads}.json");
        let output = dir
            .zams()
            .args([
                "mc",
                "--netlist",
                "mc.sp",
                "--analysis",
                "tran",
                "--runs",
                "32",
                "--seed",
                "19",
                "--probe",
                "v(out)",
                "--json",
                "-o",
                &file,
                "--threads",
            ])
            .arg(threads.to_string())
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        fs::read_to_string(dir.0.join(file)).unwrap()
    };
    let reference = report(1);
    assert_eq!(reference.matches("\"ok\"").count(), 32);
    for workers in [4, 8, 20] {
        assert_eq!(report(workers), reference);
    }
}

#[test]
fn study_mc_yield_reports_keep_the_seed_and_metric_order() {
    let dir = Fixture::new();
    let reports = |workers: usize| {
        let campaign = format!("ledger-{workers}");
        let result = dir
            .zams()
            .args([
                "study",
                "mc",
                "--netlist",
                "mc.sp",
                "--analysis",
                "tran",
                "--runs",
                "32",
                "--seed",
                "19",
                "--probe",
                "v(out)",
                "--spec",
                "vfinal > 0.952",
                "--campaign",
                &campaign,
                "--json",
                "--threads",
            ])
            .arg(workers.to_string())
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        // The study envelope records the actual requested --threads value.
        // Compare both complete campaign artifacts byte for byte.
        let stdout = std::str::from_utf8(&result.stdout).unwrap();
        assert!(stdout.contains(&format!("\"threads\":{workers}")));
        assert!(stdout.contains("\"trials\":32"));
        ["report.json", "report.csv"]
            .map(|file| fs::read(dir.0.join(&campaign).join(file)).unwrap())
    };
    let expected = reports(1);
    for workers in [4, 8, 20] {
        assert!(
            expected == reports(workers),
            "campaign changed with {workers} workers"
        );
    }
}

// One random supply per absolute draw. Use the same decimal card images in
// independent builds, with no chance to continue from a neighboring sample.
fn draws() -> Vec<f64> {
    let mut state = 0x5280_7bea_19d4_fa37u64;
    (0..32)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            1.05 + 0.3 * (state >> 11) as f64 / (1u64 << 53) as f64
        })
        .collect()
}

fn ladder(vdd: f64, cells: usize) -> String {
    let mut text = CMOS
        .split_once('\n')
        .unwrap()
        .1
        .split_once(".tran")
        .unwrap()
        .0
        .replace("{vcc}", &vdd.to_string());
    let mut prev = String::from("out");
    for i in 0..cells {
        writeln!(text, "Rw{i} {prev} x{i} {}\nCw{i} x{i} 0 4f", 10 + i).unwrap();
        prev = format!("x{i}");
    }
    text
}

fn trace(circuit: Circuit) -> Result<Vec<u64>> {
    let out = circuit.node("out").unwrap();
    let config = Config {
        initial_step: 1e-12,
        max_step: 2e-12,
        ..Default::default()
    };
    let mut sim = Simulator::new(circuit, config, Vec::new(), true)?;
    let mut bits = sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let stop = 5e-11;
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        bits.extend(
            [step.start, step.middle, step.end, step.node_at(out, 0.375)].map(f64::to_bits),
        );
        for values in [&*step.first, &step.stage, &*step.last] {
            bits.extend(values.iter().map(|x| x.to_bits()));
        }
        sim.recycle_step(step);
    }
    Ok(bits)
}

#[test]
fn dense_output_and_every_newton_stage_match_cold_circuits() -> Result<()> {
    let values = draws();
    let reference = values
        .iter()
        .map(|&v| trace(parse_netlist(&ladder(v, 4))?))
        .collect::<Result<Vec<_>>>()?;
    let template = parse_netlist(&ladder(1.2, 4))?;
    for workers in WORKERS {
        let result = BranchPool::map_sweep(
            values.len(),
            workers,
            || Ok(()),
            |_, i| trace(template.sweep_worker(&[("vdd", values[i])], &[])?),
        )?;
        for (i, (wave, expected)) in result.iter().zip(&reference).enumerate() {
            assert!(
                wave == expected,
                "different sample at draw {i}, {workers} workers"
            );
        }
    }
    Ok(())
}

fn bias_decks(values: &[f64]) -> Vec<String> {
    // Bias near the inverter trip point so both MOS devices conduct. The
    // far-end load draws DC through all 64 interconnect segments.
    values
        .iter()
        .map(|&v| {
            let mut deck = ladder(v, 64).replace("pulse(0 1.2 2p 5p 5p 20p 60p)", "0.58");
            deck.push_str("Rload x63 0 30k\n");
            deck
        })
        .collect()
}

fn biases(values: &[f64], decks: &[String], workers: usize, cold: bool) -> Result<Vec<Vec<u64>>> {
    let rows = if cold {
        BranchPool::map_sweep(
            values.len(),
            workers,
            || Ok(()),
            |_, i| parse_netlist(&decks[i])?.operating_point(None, None, &Backend::Auto),
        )?
    } else {
        let template = parse_netlist(&decks[0])?;
        BranchPool::dc_draws(&template, "vdd", values, workers, &Backend::Auto)?
    };
    Ok(rows
        .into_iter()
        .map(|v| v.into_iter().map(f64::to_bits).collect())
        .collect())
}

#[test]
fn sparse_cmos_bias_draws_match_all_cold_unknowns() -> Result<()> {
    let values = draws();
    let decks = bias_decks(&values);
    let cold = biases(&values, &decks, 1, true)?;
    for workers in WORKERS {
        assert_eq!(biases(&values, &decks, workers, false)?, cold);
    }
    Ok(())
}

fn timed<T: PartialEq>(name: &str, workers: usize, run: impl Fn(bool) -> T) {
    let reference = run(true);
    assert!(reference == run(false));
    let mut samples = [Vec::new(), Vec::new()];
    for trial in 0..5 {
        for lane in [trial % 2, 1 - trial % 2] {
            let start = Instant::now();
            let result = run(lane == 0);
            samples[lane].push(start.elapsed());
            assert!(reference == result);
        }
    }
    for sample in &mut samples {
        sample.sort();
    }
    let [cold, shared] = samples.map(|row| row[2].as_secs_f64() * 1000.);
    eprintln!(
        "{name}  {workers:2} workers  cold {cold:.3} ms  shared {shared:.3} ms  {:.2}x",
        cold / shared
    );
    if workers == 1 {
        assert!(
            cold >= 1.5 * shared,
            "less than 1.5x at matched serial budget"
        );
    }
}

#[test]
#[ignore = "release wall-clock benchmark; run alone on an idle machine"]
fn startup_and_solve_32_points() {
    let dir = Fixture::new();
    let seeds = seeds();
    let mut pvt = seeds.iter().map(String::as_str).collect::<Vec<_>>();
    pvt.extend(["--temp", "-25,85", "--set", "vcc=1.05,1.25"]);
    let values = draws();
    let decks = bias_decks(&values);
    for workers in WORKERS {
        timed("32 CMOS + RC draws", workers, |cold| {
            biases(&values, &decks, workers, cold).unwrap()
        });
        timed("32 Gaussian transient draws", workers, |cold| {
            dir.study(&pvt[..seeds.len()], workers, cold)
        });
        timed("32 seeded corners x 4 PVT points", workers, |cold| {
            dir.study(&pvt, workers, cold)
        });
    }
}
