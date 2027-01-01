#![cfg(unix)]

//! Mandatory live runs over VPI and the SystemVerilog pipe. A timed RTL clock can preempt an analog
//! reservation, even when no receiver crossing was predicted at that edge.
#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../support/xezim.rs"]
mod xezim;

use std::{fs, io::Cursor, path::PathBuf, process::Command};
use zams_cli::zwf::Reader;

struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

struct Recording {
    wave: Vec<u8>,
    events: Vec<u8>,
    trajectory: String,
}

fn run(name: &str, backend: &str, sync: &str, args: &[&str]) -> Recording {
    let dir = Dir(test_dir::create(name));
    let design = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/real_ams")
        .join(name);
    let execute = |restore: bool| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&dir.0)
            .arg("cosim")
            .arg(design.with_extension("sp"))
            .arg(design.with_extension("sv"))
            .args(["--top", name, "--connect"])
            .arg(design.with_extension("json"))
            .args([
                "--digital-backend",
                backend,
                "--sync",
                sync,
                "--wave-grid",
                "uniform",
                "--profile",
                "--incremental",
            ])
            .args(args);
        if restore {
            // The CLI replays the journal into a fresh simulator and checks
            // the restored suffix against another independent cold run.
            cmd.arg("--verify-cold");
        }
        let out = cmd.output().unwrap();
        let log = String::from_utf8(out.stdout).unwrap();
        let status = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{name} {backend}\n{log}\n{status}");
        let field = |key: &str| {
            log.lines()
                .filter_map(|line| line.split_once('='))
                .find(|(k, _)| *k == key)
                .unwrap_or_else(|| panic!("missing {key} in {log}"))
                .1
        };
        let count = |key| field(key).parse::<u64>().unwrap();
        for key in ["lte_rejections", "rollback_count", "wasted_steps"] {
            assert!(count(key) > 0, "{name} {backend} {log}");
        }
        if restore {
            assert!(
                status.contains("cache_hit=true") && status.contains("verify_cold_0_ulp=true"),
                "{status}"
            );
            assert!(count("exchanges_replay") > 0, "{log}");
        } else {
            assert!(status.contains("checkpoints_saved=1"), "{status}");
        }
        Recording {
            wave: fs::read(dir.0.join("cosim.zwf")).unwrap(),
            events: fs::read(dir.0.join("cosim.events")).unwrap(),
            trajectory: field("committed_trajectory_hash").to_owned(),
        }
    };
    let cold = execute(false);
    let replay = execute(true);
    cold.check(&replay, backend);
    cold
}

impl Recording {
    fn check(&self, other: &Self, context: &str) {
        assert_eq!(
            self.trajectory, other.trajectory,
            "{context} adaptive trajectory"
        );
        assert!(self.events == other.events, "{context} event log differs");
        assert!(self.wave == other.wave, "{context} XWF2 differs");
    }
}

struct Wave(Reader<Cursor<Vec<u8>>>);

impl Wave {
    fn coupled(name: &str, rows: u64) -> Self {
        Self::coupled_with_args(name, rows, &[])
    }

    fn coupled_with_args(name: &str, rows: u64, args: &[&str]) -> Self {
        let vpi = run(name, "icarus", "vpi", args);
        let pipe = run(name, "icarus", "sv", args);
        vpi.check(&pipe, name);
        if let Some(bin) = xezim::binary() {
            let args = [args, &["--digital-bin", bin.to_str().unwrap()]].concat();
            vpi.check(&run(name, "xezim", "sv", &args), name);
        }
        let reader = Reader::open(Cursor::new(vpi.wave)).unwrap();
        assert_eq!(reader.rows(), rows);
        Self(reader)
    }

    fn column(&mut self, label: &str) -> Vec<f64> {
        let i = self
            .0
            .labels()
            .iter()
            .position(|s| s == label)
            .unwrap_or_else(|| panic!("missing {label} in {:?}", self.0.labels()));
        self.0.samples(i, 0..self.0.rows()).unwrap()
    }

    fn bus(&mut self, name: &str, width: usize) -> Vec<u8> {
        let mut codes = vec![0; self.0.rows() as usize];
        for bit in 0..width {
            for (code, v) in codes
                .iter_mut()
                .zip(self.column(&format!("d({name}[{bit}])")))
            {
                assert!(v == 0. || v == 1., "{name}[{bit}] unknown: {v}");
                *code |= (v as u8) << bit;
            }
        }
        codes
    }
}

#[test]
fn sar_adc() {
    // 50 ps grid. Each 20 ns frame tracks from 1 to 3 ns and makes
    // eight decisions on the rising clock edges at 5, 7, ..., 19 ns.
    let mut wave = Wave::coupled("sar_ctrl", 2401);
    let codes = wave.bus("dac_code", 8);
    let held = wave.column("v(hold)");
    let vin = wave.column("v(in)");
    let dac = wave.column("v(dac)");
    let cmp = wave.column("d(comp_out)");
    let inputs = [0.06, 1.73, 0.51, 1.19, 0.89, 0.91];
    for (frame, input) in inputs.into_iter().enumerate() {
        let start = frame * 400;
        assert!((vin[start + 50] - input).abs() < 1e-6);
        let mut accepted = 0;
        for bit in (0..8).rev() {
            let trial = accepted | (1 << bit);
            let i = start + 99 + (7 - bit) * 40;
            assert_eq!(codes[i], trial, "Vin={input} bit {bit}");
            assert!(
                (held[i] - input).abs() < 1e-5,
                "Vin={input} hold={}",
                held[i]
            );
            assert!((dac[i] - 1.8 * f64::from(trial) / 255.).abs() < 1e-4);
            assert!(cmp[i] == 0. || cmp[i] == 1.);
            if cmp[i] == 1. {
                accepted = trial;
            }
        }
        let code = codes[start + 390];
        let expected = (input / 1.8 * 255.).round() as u8;
        assert_eq!(code, accepted);
        assert!(
            code.abs_diff(expected) <= 1,
            "Vin={input} code={code} expected={expected}"
        );
    }
}

fn pll_cycle_means(ctrl: &[f64]) -> Vec<f64> {
    // 10 ps grid, 250 MHz reference. Average over whole reference
    // periods to separate acquisition from periodic pump ripple.
    let means: Vec<_> = ctrl
        .as_chunks::<400>()
        .0
        .iter()
        .map(|p| p.iter().sum::<f64>() / 400.)
        .collect();
    assert!(
        means[14..].iter().all(|v| (v - means[19]).abs() < 0.0001),
        "{means:?}"
    );
    means
}

#[test]
fn integer_n_pll() {
    let mut wave = Wave::coupled("pll", 8001);
    let means = pll_cycle_means(&wave.column("v(vctrl)"));
    assert!(means[0] - means[19] > 0.015, "{means:?}");
    assert!(means.windows(2).all(|p| p[1] < p[0]), "{means:?}");
    let up = wave.column("d(up)");
    let dn = wave.column("d(dn)");
    assert!(up.contains(&1.) && dn.contains(&1.));
    assert!(up.iter().zip(&dn).all(|(u, d)| u + d <= 1.));

    // At lock, the divided edge leads the reference. Each fourth VCO
    // edge starts a DN pulse and the reference at +2 ns clears it.
    let vco = wave.column("d(vco)");
    let mut rising = 0;
    for i in 5600..8000 {
        if vco[i - 1] == 0. && vco[i] == 1. {
            rising += 1;
            assert_eq!(dn[i + 1] == 1., rising % 4 == 2, "VCO edge {rising}");
        }
        if i % 400 == 200 {
            assert_eq!((dn[i - 1], dn[i + 1]), (1., 0.));
        }
    }
    assert_eq!(rising, 24);
    let start_ghz = check_ring_lock(&wave.column("v(y)"));
    assert!(
        start_ghz > 300. / 290.,
        "expected a fast ring: {start_ghz} GHz"
    );
}

#[test]
fn integer_n_pll_slow_start() {
    let mut wave = Wave::coupled_with_args("pll", 8001, &["--set", "rbias_value=7.4k"]);
    let ctrl = wave.column("v(vctrl)");
    let means = pll_cycle_means(&ctrl);
    assert!(means[19] - means[0] > 0.007, "{means:?}");
    assert!(means[..4].windows(2).all(|p| p[1] > p[0]), "{means:?}");

    // The reference leads feedback. Each UP pulse charges the filter
    // from the reference edge until the third VCO edge of the cycle.
    let up = wave.column("d(up)");
    let vco = wave.column("d(vco)");
    assert!(wave.column("d(dn)").iter().all(|&d| d == 0.));
    for base in (0..8000).step_by(400) {
        let reference = base + 200;
        let feedback = (base + 1..base + 400)
            .filter(|&i| vco[i - 1] == 0. && vco[i] == 1.)
            .nth(2)
            .expect("missing divided edge");
        assert!(feedback > reference, "feedback at sample {feedback}");
        assert_eq!((up[reference - 1], up[feedback + 1]), (0., 0.));
        assert!(up[reference + 1..feedback].iter().all(|&u| u == 1.));
        let rise = ctrl[feedback] - ctrl[reference];
        assert!(
            rise > 0.020,
            "UP at sample {reference} raised Vctrl by {rise} V"
        );
    }
    let start_ghz = check_ring_lock(&wave.column("v(y)"));
    assert!(
        (0.96..0.98).contains(&start_ghz),
        "slow start: {start_ghz} GHz"
    );
}

fn check_ring_lock(osc: &[f64]) -> f64 {
    // Measure the ring itself, independently of the RTL divider.
    let edges: Vec<_> = osc
        .windows(2)
        .enumerate()
        .filter(|(_, p)| p[0] < 0.9 && p[1] >= 0.9)
        .map(|(i, p)| i as f64 + (0.9 - p[0]) / (p[1] - p[0]))
        .collect();
    let locked: Vec<_> = edges.iter().copied().filter(|&t| t >= 5600.).collect();
    assert_eq!(locked.len(), 24, "{locked:?}");
    // Each group of four VCO periods must track one reference period.
    for p in locked.windows(5) {
        let hz = 4.0 / ((p[4] - p[0]) * 1e-11);
        assert!((hz / (4. * 250e6) - 1.).abs() < 0.002, "{hz} Hz");
    }
    // Initial frequency in GHz over the first three periods (10 ps grid).
    300. / (edges[3] - edges[0])
}

#[test]
fn digital_trim_ldo() {
    let mut wave = Wave::coupled("ldo_trim", 6001);
    let trim = wave.bus("trim", 4);
    let out = wave.column("v(out)");
    let gate = wave.column("v(gate)");
    let reference = wave.column("v(ref)");
    assert!(out[0] < 1.1);
    // 50 ps grid. Check the settled value before each 20 ns trim clock.
    for code in 0..=8 {
        let i = 180 + code * 400;
        assert_eq!(usize::from(trim[i]), code);
        if code > 0 {
            assert!(reference[i] > reference[i - 400]);
            assert!(out[i] > out[i - 400], "trim={code} out={}", out[i]);
        }
    }
    // From the first rising edge to just before the load step, also
    // catch transient reversals between clock samples.
    assert!(trim[..4800]
        .windows(2)
        .all(|p| p[0] <= p[1] && p[1] <= p[0] + 1));
    assert!(out[200..4000].windows(2).all(|p| p[1] >= p[0] - 1e-9));
    assert!(trim[3200..5000].iter().all(|&code| code == 8));
    // Include the entire 500 uA load step at 200 ns and the recovery.
    for (i, v) in out.iter().enumerate().skip(3200) {
        assert!((v - 1.2).abs() <= 0.03 * 1.2, "sample {i} out={v}");
    }
    assert!(
        gate[3980] - gate[4600] > 0.05,
        "pass device did not respond"
    );
    assert!(out[4000..4800].iter().any(|v| *v < out[3980] - 0.001));
    // At 240 ns a reference offset trips the upper threshold. Expect
    // one decrement at 250 ns, then regulation at the heavier load.
    assert!(out[4980] > 1.22);
    assert!(trim[5001..].iter().all(|&code| code == 7));
    assert!((out[6000] - out[4600]).abs() < 0.001);
}
