//! Transient latency policy on a switching three-stage CMOS chain.
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

use std::{fmt::Write, fs, path::Path, process::Command};

const MOS1: &str = ".model n nmos(level=1 vto=0.5 kp=200u lambda=0.05)
.model p pmos(level=1 vto=-0.5 kp=80u lambda=0.05)";

fn chain(models: &str, wires: bool) -> String {
    let mut deck = format!(
        "Planar CMOS chain
{models}
Vdd vdd 0 1.8
Vin in 0 PWL(0 0 0.5n 0 0.8n 1.8 2.5n 1.8 2.8n 0)
"
    );
    for (i, gate) in ["in", "o0", "o1"].iter().enumerate() {
        let drain = if wires { "d" } else { "o" };
        writeln!(deck, "Mp{i} {drain}{i} {gate} vdd vdd p w=2u l=0.18u").unwrap();
        writeln!(deck, "Mn{i} {drain}{i} {gate} 0 0 n w=1u l=0.18u").unwrap();
        if wires {
            writeln!(deck, "N{i} d{i} 0 o{i} 0 wire w=1u l=1u").unwrap();
        }
        writeln!(deck, "C{i} o{i} 0 35f").unwrap();
    }
    deck.push_str(".tran 10p 5n 0 300f\n.end\n");
    deck
}

struct Run {
    csv: String,
    log: String,
}

impl Run {
    fn field(&self, name: &str) -> &str {
        self.log
            .split_whitespace()
            .rev()
            .find_map(|s| s.strip_prefix(name))
            .unwrap_or_else(|| panic!("missing {name} in {}", self.log))
    }

    fn identical(&self, other: &Self) {
        assert_eq!(
            self.field("trajectory_hash="),
            other.field("trajectory_hash=")
        );
        assert_ne!(self.field("trajectory_hash="), "unavailable");
        assert_eq!(self.csv, other.csv);
    }
}

fn run(dir: &Path, preset: &str, threads: &str, extra: &[&str]) -> Run {
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .env("XDG_CACHE_HOME", dir.join("cache"))
        .args([
            "sim",
            "--netlist",
            "dut.sp",
            "--probe",
            "v(o0),v(o1),v(o2)",
            "--profile",
        ])
        .args(["--preset", preset, "--threads", threads])
        .args(extra)
        .output()
        .unwrap();
    let log = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{preset} {extra:?} {log}");
    let run = Run {
        csv: String::from_utf8(out.stdout).unwrap(),
        log,
    };
    assert_eq!(run.field("threads="), threads);
    run
}

fn check_workers(dir: &Path) -> Run {
    let mx = run(dir, "mx", "1", &[]);
    let parallel = run(dir, "mx", "4", &[]);
    for result in [&mx, &parallel] {
        assert_eq!(result.field("tral_enabled="), "true");
        assert_eq!(result.field("tral_certify="), "true");
        for key in ["latent_hits=", "certify_evals="] {
            assert!(
                result.field(key).parse::<u64>().unwrap() > 0,
                "{}",
                result.log
            );
        }
    }
    mx.identical(&parallel);
    mx
}

fn check_latency(dir: &Path) -> Run {
    let mx = check_workers(dir);
    let ax = run(dir, "ax", "1", &[]);
    assert_eq!(ax.field("tral_enabled="), "false");
    ax.identical(&run(dir, "ax", "1", &["--tral", "off"]));
    let cx = run(dir, "cx", "1", &[]);
    assert_eq!(cx.field("tral_enabled="), "false");
    cx.identical(&run(dir, "cx", "1", &["--tral", "off"]));

    let rows = |run: &Run| {
        let mut lines = run.csv.lines();
        assert_eq!(lines.next(), Some("time_s,v(o0),v(o1),v(o2)"));
        let samples: Vec<[f64; 4]> = lines
            .map(|line| {
                let mut fields = line.split(',');
                let row = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
                assert!(fields.next().is_none());
                row
            })
            .collect();
        assert_eq!(samples.len(), 500);
        samples
    };
    let mut low = false;
    let mut high = false;
    for (row, reference) in rows(&mx).iter().zip(rows(&ax)) {
        assert_eq!(row[0].to_bits(), reference[0].to_bits());
        for i in 1..=3 {
            let error = (row[i] - reference[i]).abs();
            assert!(
                error < 2.5e-4,
                "stage {i} at {} s differs by {error} V",
                row[0]
            );
        }
        low |= row[3] < 0.1;
        high |= row[3] > 1.7;
    }
    assert!(low && high);
    mx
}

#[test]
fn mx_uses_certified_latency_without_a_native_bypass() {
    let dir = native::build_dir();
    // The portable four-terminal fixture stamps a 1 ohm wire. Its descriptor
    // has the Berkeley name but supplies no native bypass. MOS1 drives each wire.
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_bsim.c"),
        &dir.join("load.osdi"),
        &["-DMODEL_NAME=\"bsim4_ecl\"", "-DREAL_VERSION"],
    );
    let models = format!("pre_osdi ./load.osdi\n{MOS1}\n.model wire bsim4_ecl type=1");
    fs::write(dir.join("dut.sp"), chain(&models, true)).unwrap();
    check_latency(&dir);
    let disabled = run(&dir, "mx", "1", &["--tral", "off"]);
    assert_eq!(disabled.field("tral_enabled="), "false");
    assert_eq!(disabled.field("latent_hits="), "0");
    let unchecked = run(&dir, "mx", "1", &["--tral-certify", "off"]);
    assert_eq!(unchecked.field("tral_enabled="), "true");
    assert_eq!(unchecked.field("tral_certify="), "false");
}

#[test]
fn ax_and_cx_keep_the_native_cmos_baseline_at_zero_ulp() {
    let dir = native::build_dir();
    fs::write(dir.join("dut.sp"), chain(MOS1, false)).unwrap();
    assert_eq!(run(&dir, "mx", "1", &[]).field("tral_enabled="), "true");
    // CSV bytes from 5d5b0e288382 after MOS1 reverse-clamp smoothing,
    // with one worker on x86-64 Linux/glibc.
    for (preset, digest) in [("ax", 0xab80b1083cb2eaee), ("cx", 0xe872de40562280ee)] {
        let default = run(&dir, preset, "1", &[]);
        assert_eq!(default.field("tral_enabled="), "false");
        default.identical(&run(&dir, preset, "1", &["--tral", "off"]));
        if cfg!(all(
            target_os = "linux",
            target_arch = "x86_64",
            target_env = "gnu"
        )) {
            assert_eq!(
                zams_solve::fnv1a(zams_solve::FNV_OFFSET, default.csv.as_bytes()),
                digest
            );
        }
    }
}

#[test]
fn mx_selects_latency_per_bsim4_card() {
    let library = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !library.is_file() {
        eprintln!("optional Berkeley adapter missing at {}", library.display());
        return;
    }
    let dir = native::build_dir();
    let deck = |selectors: &str| {
        let cards = format!(
            "pre_osdi \"{}\"\n.model n nmos(level=54 {selectors})\n.model p pmos(level=54 {selectors})",
            library.to_string_lossy().replace('\\', "/")
        );
        chain(&cards, false)
    };
    let path = dir.join("dut.sp");
    let chain = deck("rbodymod=0");
    fs::write(&path, &chain).unwrap();
    let planar = check_latency(&dir);
    assert!(planar.field("defect_wakes=").parse::<u64>().unwrap() > 0);

    // eval_workers keeps fewer than 8 batches of 16 devices on one worker.
    // Drive 61 more inverters through the first edge, for 128 BSIM4 devices.
    let mut bank = chain.split_once(".tran").unwrap().0.to_owned();
    for i in 0..61 {
        writeln!(bank, "Mp_load{i} y{i} in vdd vdd p w=2u l=0.18u").unwrap();
        writeln!(bank, "Mn_load{i} y{i} in 0 0 n w=1u l=0.18u").unwrap();
        writeln!(bank, "Cl{i} y{i} 0 35f").unwrap();
    }
    bank.push_str(".tran 10p 1.5n 0 1p\n.end\n");
    fs::write(&path, bank).unwrap();
    check_workers(&dir);

    fs::write(&path, deck("rbodymod=1 mobmod=1")).unwrap();
    assert_eq!(run(&dir, "mx", "1", &[]).field("tral_enabled="), "true");

    let body = deck("rbodymod=1");
    fs::write(&path, &body).unwrap();
    let sky = run(&dir, "mx", "1", &[]);
    assert_eq!(sky.field("tral_enabled="), "false");
    assert_eq!(sky.field("chord_depth="), "2");
    sky.identical(&run(
        &dir,
        "mx",
        "1",
        &["--tral", "off", "--chord-depth", "2"],
    ));

    // Re-evaluate the instance overrides after substitution at each point.
    let sweep = body
        .replace("Vdd vdd", ".step param body list 0 1\nVdd vdd")
        .replace("l=0.18u", "l=0.18u rbodymod={body}");
    fs::write(path, sweep).unwrap();
    let sweep = run(&dir, "mx", "1", &[]);
    let hashes: Vec<_> = sweep
        .log
        .split_whitespace()
        .filter_map(|s| s.strip_prefix("trajectory_hash="))
        .collect();
    assert_eq!(
        hashes,
        [
            planar.field("trajectory_hash="),
            sky.field("trajectory_hash=")
        ]
    );
}

const BSIM4_CARDS: &str = ".model bn nmos(level=54 toxe=2.2n toxp=2n toxm=2.2n vth0=0.38 u0=0.04 eu=1.67 ua=1e-9 ub=1e-18 uc=0 vsat=1e5
+ k1=0.5 k2=0 ndep=2e17 xj=5e-8 cgso=0.2n cgdo=0.2n cgbo=0 cjs=1m cjsws=0.1n cjswgs=0.1n rdsw=150 pclm=1.2 agidl=0)
.model bp pmos(level=54 toxe=2.2n toxp=2n toxm=2.2n vth0=-0.38 u0=0.012 eu=1.67 ua=1e-9 ub=1e-18 uc=0 vsat=1e5
+ k1=0.5 k2=0 ndep=2e17 xj=5e-8 cgso=0.2n cgdo=0.2n cgbo=0 cjs=1m cjsws=0.1n cjswgs=0.1n rdsw=150 pclm=1.2 agidl=0)";

#[test]
fn tral_bsim4_comparator_with_source_ammeter_survives_charge_wakes() {
    let library = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !library.is_file() {
        eprintln!("optional Berkeley adapter missing at {}", library.display());
        return;
    }
    let dir = native::build_dir();
    let deck = format!(
        "StrongARM with a source current probe
{BSIM4_CARDS}
vdd vdd 0 DC 1.8
vck ck 0 PULSE(0 1.8 1n 50p 50p 2n 4n)
vip ip 0 DC 0.95 SIN(0.9 0.05 60meg)
vim im 0 DC 0.9
mt t ck 0 0 bn w=3.45u l=0.18u
m1 x ip t 0 bn w=13.4u l=0.18u
m2 y im t 0 bn w=11u l=0.18u
m3 op om x 0 bn w=3.41u l=0.18u
m4 om op y2 0 bn w=5.94u l=0.18u
va y y2 DC 0
m5 op om vdd vdd bp w=5.34u l=0.18u
m6 om op vdd vdd bp w=8.51u l=0.18u
m7 op ck vdd vdd bp w=7.78u l=0.18u
m8 om ck vdd vdd bp w=1.57u l=0.18u
c1 op 0 3.38f
c2 om 0 21.7f
m9 q op vdd vdd bp w=3.43u l=0.18u
m10 q op 0 0 bn w=3.66u l=0.18u
cq q 0 1.59f
.tran 20p 20n
.meas tran vom FIND v(om) AT=12.5n
.end"
    );
    fs::write(dir.join("comp.sp"), deck).unwrap();
    for method in [&[][..], &["--method", "be"]] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["sim", "comp.sp", "--osdi"])
            .arg(&library)
            .args(method)
            .args(["--profile", "-o", "out.csv"])
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(
            out.status.success() && log.contains("tral_enabled=true"),
            "{log}"
        );
        let vom = log.lines().find_map(|s| s.strip_prefix("vom = ")).unwrap();
        // Both methods with latency disabled agree within 12 uV.
        assert!(
            (vom.parse::<f64>().unwrap() - 1.79923).abs() < 5e-5,
            "{log}"
        );
    }
}

#[test]
fn dc_bsim4_inverter_with_series_esd_clamps_recovers_weak_gate_bias() {
    let library = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !library.is_file() {
        eprintln!("optional Berkeley adapter missing at {}", library.display());
        return;
    }
    let dir = native::build_dir();
    for rs in [0.568, 1., 5.] {
        let deck = format!(
            "ESD clamps on an undriven CMOS input
{BSIM4_CARDS}
Vdd vdd 0 1.8
D1 q vdd esd
D2 0 q esd
MP o q vdd vdd bp W=5u L=0.18u
MN o q 0 0 bn W=2u L=0.18u
.model esd D(IS=2.52n RS={rs} N=1.752 CJO=4p M=0.4 TT=20n BV=100 IBV=100u)
.op
.end"
        );
        fs::write(dir.join("pad.sp"), deck).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["dc", "pad.sp", "--probe", "v(q),v(o)", "--osdi"])
            .arg(&library)
            .output()
            .unwrap();
        assert!(out.status.success(), "rs={rs}: {out:?}");
        let csv = String::from_utf8(out.stdout).unwrap();
        let (gate, output) = csv.lines().nth(1).unwrap().split_once(',').unwrap();
        // Matched clamps set midrail. Explicit series resistors give 0.532226 V.
        assert!((gate.parse::<f64>().unwrap() - 0.9).abs() < 1e-6, "{csv}");
        assert!(
            (output.parse::<f64>().unwrap() - 0.532226).abs() < 1e-5,
            "{csv}"
        );
    }
}
