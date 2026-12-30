//! Closed-loop PSP103 co-simulation with a separate cold ngspice PWL replay.
use super::{column, edges, success, Bench};
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

struct Fixture<'a> {
    b: &'a Bench,
    name: &'a str,
    fixtures: PathBuf,
    bundle: PathBuf,
}

#[path = "psp103/island_loop.rs"]
mod island_loop;
#[cfg(unix)]
#[path = "psp103/silicon.rs"]
mod silicon;

fn render_deck(b: &Bench, bundle: &Path, name: &str, dest: &str) {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let models = bundle.join("decks/ihp_sg13g2_lv_flat.mod");
    b.put(
        dest,
        &fs::read_to_string(tests.join(format!("cosim/psp103/{name}.sp")))
            .unwrap()
            .replace("@MODELS@", models.to_str().unwrap())
            .replace(
                "@DEVICES@",
                tests.join("silicon_corpus/devices.inc").to_str().unwrap(),
            ),
    );
}

impl<'a> Fixture<'a> {
    fn new(b: &'a Bench, name: &'a str) -> Self {
        let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
        let fixtures = tests.join("cosim/psp103");
        let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
        for path in [
            bundle.join("osdi/psp103.osdi"),
            bundle.join("decks/ihp_sg13g2_lv_flat.mod"),
            zams_cli::env_compat::bundled_ngspice(&bundle),
        ] {
            assert!(
                path.is_file(),
                "missing PSP103 {name} fixture {}",
                path.display()
            );
        }
        let bundle = zams_api::clean_canonicalize(&bundle).unwrap();
        render_deck(b, &bundle, name, "dut.sp");
        Self {
            b,
            name,
            fixtures,
            bundle,
        }
    }

    fn run(&self, threads: &str, mode: &str, grid: &str, prefix: &str) -> String {
        success(
            self.b.run(&[
                "cosim",
                "--sv-backend",
                "icarus",
                "--mode",
                mode,
                "--threads",
                threads,
                "--netlist",
                "dut.sp",
                "--osdi",
                self.bundle.join("osdi/psp103.osdi").to_str().unwrap(),
                "--sv",
                self.fixtures
                    .join(format!("{}.sv", self.name))
                    .to_str()
                    .unwrap(),
                "--top",
                self.name,
                "--connect",
                self.fixtures
                    .join(format!("{}.json", self.name))
                    .to_str()
                    .unwrap(),
                "--wave-grid",
                grid,
                "--wave-out",
                &format!("{prefix}.xwf2"),
                "--event-log",
                &format!("{prefix}.events"),
            ]),
        )
    }
}

fn proof(name: &str, stop: usize) {
    let b = Bench::new();
    let fixture = Fixture::new(&b, name);
    let mut baseline = None;
    for threads in ["1", "20"] {
        let mut fixed = 0;
        for mode in ["sampled", "event"] {
            let prefix = format!("{mode}-{threads}");
            let wave = format!("{prefix}.xwf2");
            let events = format!("{prefix}.events");
            let stdout = fixture.run(threads, mode, "uniform", &prefix);
            let metric = |key: &str| {
                stdout
                    .lines()
                    .find_map(|s| s.strip_prefix(key))
                    .unwrap_or_else(|| panic!("missing {key}"))
                    .parse::<usize>()
                    .unwrap()
            };
            let exchanges = metric("ipc_exchanges=");
            if mode == "sampled" {
                assert_eq!(exchanges, stop + 1);
                fixed = exchanges;
            } else {
                assert!(
                    exchanges >= 2 && fixed >= 20 * exchanges,
                    "{fixed} / {exchanges}"
                );
                let rollbacks = metric("rollback_count=");
                let wasted = metric("wasted_steps=");
                let max_rollbacks = if name == "sar" { 16 } else { 96 };
                assert!(rollbacks <= max_rollbacks, "{name}: {rollbacks} rollbacks");
                assert!(wasted <= rollbacks * 257, "{name}: {wasted} wasted steps");
                println!(
                    "{name} {threads}T rollbacks={rollbacks} wasted={wasted} IPC_fixed={fixed} IPC_event={exchanges} ratio={:.2}x",
                    fixed as f64 / exchanges as f64
                );
            }

            let log = b.bytes(&events);
            let mut reader = b.wave(&wave);
            assert_eq!(reader.rows(), (stop + 1) as u64);
            for (ps, at) in column(&mut reader, "time_s").into_iter().enumerate() {
                assert_eq!(at, ps as f64 * 1e-12);
            }
            if name == "sar" {
                let reports: Vec<_> = stdout
                    .lines()
                    .filter(|s| s.starts_with("SAR code "))
                    .collect();
                assert_eq!(reports, ["SAR code 101", "SAR code 110"]);
                for (bit, label) in ["d(trial[0])", "d(trial[1])", "d(trial[2])"]
                    .iter()
                    .enumerate()
                {
                    let values = column(&mut reader, label);
                    assert_eq!(values[3250], ((5 >> bit) & 1) as f64);
                    assert_eq!(values[6550], ((6 >> bit) & 1) as f64);
                }
            } else {
                check_pfd(&log, &mut reader);
            }

            // XWF2 is lossless. Byte equality covers every voltage and digital
            // sample, including the sign bit of zero, across modes and budgets.
            let trace = (log, b.bytes(&wave));
            let expected = baseline.get_or_insert_with(|| trace.clone());
            assert!(
                expected.0 == trace.0,
                "{mode} {threads}T: different event log"
            );
            assert!(expected.1 == trace.1, "{mode} {threads}T: different XWF2");
        }
        let prefix = format!("adaptive-{threads}");
        let stdout = fixture.run(threads, "event", "adaptive", &prefix);
        let log = b.bytes(&format!("{prefix}.events"));
        assert_eq!(log, b.bytes("event-1.events"));
        let hash = zams_solve::fnv1a(zams_solve::FNV_OFFSET, &log);
        assert!(stdout
            .lines()
            .any(|l| l == format!("event_log_hash={hash:016x}")));
        compare_grids(&b, &format!("{prefix}.xwf2"), stop);
        assert!(b.bytes(&format!("{prefix}.xwf2")) == b.bytes("adaptive-1.xwf2"));
    }
    let result = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .current_dir(&b.0)
        .arg("-I")
        .arg(fixture.fixtures.join("replay.py"))
        .arg(&fixture.bundle)
        .arg("dut.sp")
        .arg(fixture.fixtures.join(format!("{name}.json")))
        .arg("event-1.events")
        .output()
        .unwrap();
    print!("{}", success(result));
}

fn check_pfd(log: &[u8], wave: &mut zams_cli::xwf2::Reader<fs::File>) {
    // Each VCO rising edge must clock DOWN, and each reference edge must
    // clock UP. Both stay asserted until the trailing edge plus reset delay.
    let rises: Vec<_> = edges(log, "feedback")
        .into_iter()
        .filter(|&(_, level)| level == 1)
        .map(|(t, _)| t.ceil() as usize)
        .collect();
    let up = column(wave, "d(up)");
    let down = column(wave, "d(down)");
    let references: Vec<_> = (210..up.len()).step_by(420).collect();
    assert_eq!(rises.len(), references.len());
    assert!(rises.len() >= 10);
    let mut expect_up = vec![0.; up.len()];
    let mut expect_down = vec![0.; up.len()];
    for (&feedback, &reference) in rises.iter().zip(&references) {
        let reset = reference.max(feedback) + 2;
        expect_up[reference..reset].fill(1.);
        expect_down[feedback..reset].fill(1.);
    }
    assert!(
        up == expect_up && down == expect_down,
        "incorrect PFD waveform"
    );
    assert!(rises.iter().zip(&references).any(|(f, r)| f < r));
    assert!(rises.iter().zip(&references).any(|(f, r)| f > r));
    // Track the 420 ps reference to within 1% over the final four periods.
    for pair in rises.windows(2).rev().take(4) {
        assert!((pair[1] - pair[0]).abs_diff(420) <= 4, "{pair:?}");
    }
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103 and ngspice-47"]
fn psp103_comparator_sar() {
    proof("sar", 6650);
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103 and ngspice-47"]
fn psp103_cp_pll() {
    proof("pll", 7000);
}

fn compare_grids(b: &Bench, adaptive: &str, stop: usize) {
    let mut mesh = b.wave(adaptive);
    let mut uniform = b.wave("event-1.xwf2");
    assert_eq!(mesh.labels(), uniform.labels());
    let times = column(&mut mesh, "time_s");
    assert_eq!(times.first(), Some(&0.));
    assert_eq!(times.last(), Some(&(stop as f64 * 1e-12)));
    assert!(times.windows(2).all(|pair| pair[0] <= pair[1]));
    assert!(times.windows(3).all(|triple| triple[0] < triple[2]));
    let common: Vec<_> = times
        .iter()
        .enumerate()
        .filter_map(|(i, &t)| {
            let ps = (t / 1e-12).round() as usize;
            // The uniform grid samples the settled side of a drive edge.
            (ps as f64 * 1e-12 == t && times.get(i + 1) != Some(&t)).then_some((i, ps))
        })
        .collect();
    assert!(common.len() > 2 && common.len() < times.len());
    for label in mesh.labels().to_vec() {
        let a = column(&mut mesh, &label);
        let u = column(&mut uniform, &label);
        for &(i, ps) in &common {
            assert_eq!(a[i].to_bits(), u[ps].to_bits(), "{label} at {ps} ps");
        }
    }
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103 and ngspice-47"]
fn psp103_level_shifter_and_ldo_droop() {
    let b = Bench::new();
    let fixture = Fixture::new(&b, "domains");
    let report = fixture.run("1", "event", "uniform", "cosim");
    let threaded = fixture.run("20", "event", "uniform", "20");
    let scalars = |report: &str| {
        report
            .lines()
            .filter(|s| s.contains(" = "))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(scalars(&report), scalars(&threaded));
    b.put("power.txt", &scalars(&report));
    for ext in ["events", "xwf2"] {
        assert!(b.bytes(&format!("cosim.{ext}")) == b.bytes(&format!("20.{ext}")));
    }
    success(b.run(&[
        "wave",
        "export",
        "cosim.xwf2",
        "--format",
        "csv",
        "--out",
        "samples.csv",
    ]));
    let result = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .arg(fixture.fixtures.join("domains_replay.py"))
        .arg(fixture.bundle)
        .current_dir(&b.0)
        .output()
        .unwrap();
    print!("{}", success(result));
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103 and ngspice-47"]
fn psp103_rnm_pll_ngspice47() {
    let b = Bench::new();
    let mut fixture = Fixture::new(&b, "pll");
    fixture.name = "pll_rnm";
    for threads in ["1", "20"] {
        fixture.run(threads, "event", "uniform", threads);
    }
    for ext in ["events", "xwf2"] {
        assert!(b.bytes(&format!("1.{ext}")) == b.bytes(&format!("20.{ext}")));
    }
    success(b.run(&[
        "wave",
        "export",
        "1.xwf2",
        "--format",
        "csv",
        "--out",
        "samples.csv",
    ]));
    let result = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .arg(fixture.fixtures.join("pll_rnm_replay.py"))
        .arg(fixture.bundle)
        .current_dir(&b.0)
        .output()
        .unwrap();
    print!("{}", success(result));
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103, ngspice-47 and Xezim"]
fn psp103_sar_signed_offset_calibration_mc_yield() {
    let b = Bench::new();
    let fixture = Fixture::new(&b, "sar_yield");
    let xezim = super::xezim::binary().expect("set XEZIM_BIN for SAR yield signoff");
    let result = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .current_dir(&b.0)
        .args(["-B", "-E", "-s"])
        .arg(fixture.fixtures.join("sar_yield.py"))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(fixture.bundle)
        .arg(xezim)
        .output()
        .unwrap();
    print!("{}", success(result));
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103 and Xezim"]
fn psp103_adc_spectrum_sar() {
    let b = Bench::new();
    let fixture = Fixture::new(&b, "sar_yield");
    let xezim = super::xezim::binary().expect("set XEZIM_BIN for ADC spectrum signoff");
    print!(
        "{}",
        success(
            Command::new(if cfg!(windows) { "python" } else { "python3" })
                .current_dir(&b.0)
                .args(["-B", "-E", "-s"])
                .arg(fixture.fixtures.join("sar_spectrum.py"))
                .arg(env!("CARGO_BIN_EXE_zams"))
                .arg(fixture.bundle)
                .arg(xezim)
                .output()
                .unwrap()
        )
    );
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103, ngspice-47 and Xezim"]
fn psp103_ctdsm_signoff() {
    let b = Bench::new();
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let example = root.join("examples/ctdsm");
    let bundle =
        zams_api::clean_canonicalize(&zams_cli::env_compat::osdi_dir(None).unwrap()).unwrap();
    let xezim = super::xezim::binary().expect("set XEZIM_BIN for CTDSM signoff");
    let output = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .current_dir(&b.0)
        .args(["-B", "-E", "-s"])
        .arg(root.join("tests/cosim/psp103/ctdsm.py"))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(example)
        .arg(bundle)
        .arg(xezim)
        .output()
        .unwrap();
    print!("{}", success(output));
}
