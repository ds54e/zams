//! Linux release gate using GNU time or Python resource and the IHP PSP103 bundle.
//! Set `ZAMS_OSDI_DIR` to the bundle root and run the scaling tests on an idle 20-thread host.
//! `cargo test --release -p zams-cli --test rc_mismatch_scaling -- --ignored --nocapture --test-threads=1`
#![cfg(target_os = "linux")]

#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

use std::{fmt::Write, fs, path::PathBuf, process::Command};

struct Fixture {
    dir: PathBuf,
    mos: usize,
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

impl Fixture {
    fn new(mos: usize) -> Self {
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir =
            std::env::temp_dir().join(format!("rc-mismatch-{}-{mos}-{stamp}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let fixture = Self { dir, mos };
        let models = osdi_dir::osdi_dir().join("oracle/models/ihp_sg13g2_lv_flat_tt.mod");
        let mut spice = format!(
            "* Extracted PSP103 clock loads\n.include \"{}\"\n\
             .option temp=27 tnom=27 method=trap reltol=1e-4\n\
             Vdd vdd 0 PWL(0 0 20p 1.2)\nVclk clk 0 PULSE(0 1.2 60p 50p 50p 1n 2n)\n",
            models.display()
        );
        let clock_cap_ff = 3.4 * (mos / 2) as f64;
        let mut dspf = format!("*|DSPF 1.0\n*|GROUND_NET 0\n*|NET clk {clock_cap_ff}f\n");
        let mut seed = 0x5a17_f00d_u32;
        for i in 0..mos / 2 {
            for (kind, rail, width) in [("p", "vdd", "1u"), ("n", "0", "0.5u")] {
                // Full-period LCG. Each instance gets a distinct numeric shift in ±20 mV.
                seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                let delvto = 0.04 * (f64::from(seed) / (1u64 << 32) as f64 - 0.5);
                writeln!(
                    spice,
                    "N{kind}{i} out{i} clk {rail} {rail} sg13g2_lv_{kind}mos_psp \
                     w={width} l=0.13u delvto={delvto:.17e}"
                )
                .unwrap();
                writeln!(dspf, "*|I (gate{i} N{kind}{i} g I 0 0 0)").unwrap();
            }
            writeln!(
                dspf,
                "Ra{i} clk mid{i} 100\nRb{i} mid{i} gate{i} 100\n\
                 Ca{i} mid{i} 0 1.6f\nCb{i} gate{i} 0 1.6f"
            )
            .unwrap();
        }
        for i in 0..mos / 2 {
            writeln!(
                dspf,
                "*|NET out{i} 5.2f\nCl{i} out{i} 0 5f\nCc{i} out{i} mid{i} 0.2f"
            )
            .unwrap();
        }
        spice.push_str(".tran 2p 160p 0 4p\n.end\n");
        fs::write(fixture.dir.join("clock.sp"), spice).unwrap();
        fs::write(fixture.dir.join("clock.dspf"), dspf).unwrap();
        fixture
    }

    fn run(&self, threads: usize) -> Run {
        let mos = self.mos;
        // GNU time gets the child's Linux peak RSS via wait4, including setup/DC.
        // Each run execs a fresh zams so the high-water marks are independent.
        let mut timer = if std::path::Path::new("/usr/bin/time").is_file() {
            let mut cmd = Command::new("/usr/bin/time");
            cmd.args(["-f", "peak_kib=%M"]);
            cmd
        } else {
            // A fresh interpreter has just one child, so RUSAGE_CHILDREN
            // reports the same peak RSS in KiB on minimal Linux images.
            let mut cmd = Command::new("python3");
            cmd.args([
                "-I",
                "-B",
                "-c",
                r#"import resource, subprocess, sys
status = subprocess.call(sys.argv[1:])
print("peak_kib=", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss, sep="", file=sys.stderr)
sys.exit(status)"#,
            ]);
            cmd
        };
        let result = timer
            .args([env!("CARGO_BIN_EXE_zams"), "sim"])
            .current_dir(&self.dir)
            .args([
                "--netlist",
                "clock.sp",
                "--parasitics",
                "clock.dspf",
                "--osdi",
            ])
            .arg(osdi_dir::osdi_dir().join("osdi/psp103.osdi"))
            .args(["--tral", "off", "--profile", "--threads"])
            .arg(threads.to_string())
            .args(["--probe", "v(clk),v(gate0),v(out0),v(out1)"])
            .output()
            .unwrap();
        let log = String::from_utf8(result.stderr).unwrap();
        assert!(result.status.success(), "{mos} MOS {threads}T: {log}");
        let field = |key| {
            log.split_whitespace()
                .find_map(|s| s.strip_prefix(key))
                .unwrap()
        };
        assert_eq!(field("tral_enabled="), "false");
        assert_eq!(field("latent_hits="), "0");
        assert_eq!(field("threads=").parse::<usize>().unwrap(), threads);
        assert!(field("active_evals=").parse::<usize>().unwrap() >= mos);

        let transient = field("transient_s=").parse::<f64>().unwrap();
        let peak = field("peak_kib=").parse::<u64>().unwrap();
        let hash = u64::from_str_radix(field("trajectory_hash="), 16).unwrap();
        assert!(transient.is_finite() && transient > 0. && peak > 0);
        eprintln!("{mos} MOS {threads}T transient={transient:.3}s VmHWM={peak} KiB trajectory={hash:016x}");

        let csv = String::from_utf8(result.stdout).unwrap();
        let mut lines = csv.lines();
        assert_eq!(lines.next(), Some("time_s,v(clk),v(gate0),v(out0),v(out1)"));
        let rows: Vec<[f64; 5]> = lines
            .map(|line| {
                let fields: Vec<_> = line.split(',').map(|s| s.parse::<f64>().unwrap()).collect();
                fields.try_into().unwrap()
            })
            .collect();
        assert_eq!(rows.len(), 80);
        assert!(rows.iter().flatten().all(|v| v.is_finite()));
        assert!(rows.iter().any(|r| r[3] > 1.) && rows.last().unwrap()[3] < 0.2);
        // RC branch delay and distinct inverter responses during the clock edge.
        assert!(rows.iter().any(|r| r[1] - r[2] > 0.001));
        assert!(rows.iter().any(|r| (r[3] - r[4]).abs() > 0.001));
        Run {
            rows,
            hash,
            transient,
            peak,
        }
    }
}

struct Run {
    rows: Vec<[f64; 5]>,
    hash: u64,
    transient: f64,
    peak: u64,
}

fn scale(mos: usize) {
    let fixture = Fixture::new(mos);
    let serial = fixture.run(1);
    for threads in [4, 20] {
        let parallel = fixture.run(threads);
        // The CLI's scientific notation round-trips every f64, including signed zero.
        for (expected, actual) in serial.rows.iter().zip(&parallel.rows) {
            assert_eq!(
                expected.map(f64::to_bits),
                actual.map(f64::to_bits),
                "{mos} MOS {threads}T at {} s: {expected:?} vs {actual:?}",
                expected[0]
            );
        }
        assert_eq!(
            serial.hash, parallel.hash,
            "{mos} MOS {threads}T accepted states"
        );
        let memory = parallel.peak as f64 / serial.peak as f64;
        assert!(memory <= 1.3, "{mos} MOS {threads}T/1T VmHWM={memory:.3}x");
        if threads == 20 {
            let speedup = serial.transient / parallel.transient;
            eprintln!("{mos} MOS 20T/1T: speedup={speedup:.3}x VmHWM={memory:.3}x");
            assert!(speedup >= 2., "{mos} MOS 20T/1T speedup={speedup:.3}x");
        }
    }
}

// The bare metal still has an RC delay if pin rebinding breaks. Compare to
// explicitly wired MOS gates so an electrically detached extraction cannot pass.
#[test]
fn dspf_pins_match_explicit_gate_connections() {
    if std::env::var_os("ZAMS_OSDI_DIR").is_none() && !osdi_dir::osdi_dir().exists() {
        eprintln!("skipping PSP103 fixture check: no OSDI bundle installed");
        return;
    }
    let fixture = Fixture::new(4);
    let extracted = fixture.run(1);
    let spice = fixture.dir.join("clock.sp");
    let explicit = fs::read_to_string(&spice)
        .unwrap()
        .replace("out0 clk", "out0 gate0")
        .replace("out1 clk", "out1 gate1");
    fs::write(spice, explicit).unwrap();
    let dspf = fixture.dir.join("clock.dspf");
    let rc = fs::read_to_string(&dspf).unwrap();
    fs::write(
        dspf,
        rc.lines()
            .filter(|l| !l.starts_with("*|I "))
            .collect::<Vec<_>>()
            .join("\n"),
    )
    .unwrap();
    assert_eq!(fixture.run(1).rows, extracted.rows);
}

#[test]
#[ignore = "Tier 2: requires third_party/osdi with the IHP PSP103 bundle and a release build for timing"]
fn rc_mismatch_10k_and_20k() {
    for mos in [10_000, 20_000] {
        scale(mos);
    }
}

#[test]
#[ignore = "Tier 2: requires third_party/osdi with the IHP PSP103 bundle for the 50k MOS release gate"]
fn rc_mismatch_50k() {
    scale(50_000);
}
