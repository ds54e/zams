//! M50 release gates. Only the two SG13G2 checks may skip an absent
//! default bundle. An explicit bundle or a missing oracle must fail loudly.
#[cfg(unix)]
#[path = "../support/executable.rs"]
mod executable;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};
use zams_cli::xwf2::Reader;

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn success(o: Output) -> String {
    assert!(o.status.success(), "{o:?}");
    String::from_utf8(o.stdout).unwrap()
}
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("m50"))
    }
    fn put(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }
    fn bytes(&self, file: &str) -> Vec<u8> {
        fs::read(self.0.join(file)).unwrap()
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args([
                "cosim",
                "--sv",
                "dut.sv",
                "--connect",
                "map.json",
                "--top",
                "dut",
            ])
            .args(args)
            .output()
            .unwrap()
    }
    fn trace(&self) -> [Vec<u8>; 2] {
        ["cosim.zwf", "cosim.events"].map(|p| self.bytes(p))
    }
    fn edges(&self, port: &str) -> Vec<f64> {
        String::from_utf8(self.bytes("cosim.events"))
            .unwrap()
            .lines()
            .filter_map(|s| {
                let mut fields = s.split('\t');
                let (t, f) = fields.next()?.split_once('.')?;
                (fields.next()? == "a2d" && fields.next()? == port).then(|| {
                    t.parse::<f64>().unwrap()
                        + u64::from_str_radix(f, 16).unwrap() as f64 / 2f64.powi(64)
                })
            })
            .collect()
    }
    fn column(&self, label: &str) -> Vec<u64> {
        let mut r = Reader::open(fs::File::open(self.0.join("cosim.zwf")).unwrap()).unwrap();
        let col = r.labels().iter().position(|l| l == label).unwrap();
        r.samples(col, 0..r.rows())
            .unwrap()
            .into_iter()
            .map(f64::to_bits)
            .collect()
    }
}

fn resolve_bundle(path: &Path, explicit: bool) -> std::io::Result<Option<PathBuf>> {
    match zams_api::clean_canonicalize(path) {
        Err(e) if !explicit && e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        result => result.map(Some),
    }
}

fn bundle() -> Option<PathBuf> {
    use zams_cli::env_compat::{osdi_dir, OSDI_DIR};
    let path = osdi_dir(None).unwrap();
    let bundle = resolve_bundle(&path, OSDI_DIR.get().is_some())
        .unwrap_or_else(|e| panic!("SG13G2 bundle {}: {e}", path.display()));
    if bundle.is_none() {
        eprintln!(
            "skipping SG13G2 check, no default bundle at {}",
            path.display()
        );
    }
    bundle
}

#[test]
fn only_an_absent_default_bundle_is_optional() {
    let b = Bench::new();
    let missing = b.0.join("missing");
    assert_eq!(resolve_bundle(&missing, false).unwrap(), None);
    assert!(resolve_bundle(&missing, true).is_err());
    assert!(resolve_bundle(&b.0, false).unwrap().is_some());
}

#[test]
fn parallel_islands_match_serial_bytes() {
    let Some(bundle) = bundle() else { return };
    check_island_bytes(Some(&bundle));
}

#[test]
fn small_rc_islands_match_serial_bytes_without_models() {
    check_island_bytes(None);
}

fn check_island_bytes(bundle: Option<&Path>) {
    let b = Bench::new();
    let osdi = bundle.map(|dir| dir.join("osdi/psp103.osdi"));
    let mut map = Vec::new();
    let mut drives = Vec::new();
    let mut senses = Vec::new();
    let mut ports = Vec::new();
    let mut logic = String::new();
    for i in 0..8 {
        let mut body = format!(
            "noisy island {i}\nVdd vdd 0 1.2\nR1 pad out {}\nC1 out 0 20f\n",
            450 + 70 * i
        );
        if let Some(dir) = bundle.filter(|_| i % 2 == 1) {
            let models = dir.join("decks/ihp_sg13g2_lv_flat.mod");
            body.push_str(&format!(".include \"{}\"\nN1 tap out 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u\nRtap vdd tap 8k\n",models.display()));
        }
        if bundle.is_some() && i % 4 >= 2 {
            for j in 0..36 {
                body.push_str(&format!("Rx{j} out x{j} 10k\nCx{j} x{j} 0 1f\n"));
            }
        }
        body.push_str(&format!(".tran {}p 180p\n.end\n", 1 + i));
        b.put(&format!("i{i}.sp"), &body);
        map.push(format!(r#""i{i}":"i{i}.sp""#));
        drives.push(format!(r#"{{"port":"d{i}","node":"i{i}.pad"}}"#));
        senses.push(format!(r#"{{"port":"s{i}","node":"i{i}.out"}}"#));
        ports.push(format!("input s{i},output d{i}"));
        logic.push_str(&format!(
            "assign d{i} = (s{} !== 1'b1) ^ clk;\n",
            (i + 1) % 8
        ));
    }
    b.put("dut.sv",&format!("`timescale 1ps/1fs\nmodule dut({}); reg clk=0; always #17 clk=~clk;\n{logic}endmodule\n",ports.join(",")));
    b.put(
        "map.json",
        &format!(
            r#"{{"schema_version":3,"structure":{{"islands":{{{}}},"ports":{{"d2a":[{}],"a2d":[{}]}}}}}}"#,
            map.join(","),
            drives.join(","),
            senses.join(",")
        ),
    );
    // Capture every byte sent to vvp, including private renewal ACKs.
    #[cfg(unix)]
    {
        executable::write(&b.0.join("iverilog"), "#!/bin/sh\nexec iverilog \"$@\"\n").unwrap();
        executable::write(
            &b.0.join("vvp"),
            &format!(
                "#!/bin/sh\ntee '{}' | vvp \"$@\"\n",
                b.0.join("acks").display()
            ),
        )
        .unwrap();
    }
    let mut baseline = None;
    for n in ["1", "2", "3", "4", "8", "12", "20"] {
        let mut args = vec!["--threads", n, "--digital-backend", "icarus"];
        if let Some(osdi) = &osdi {
            args.extend([
                "--noise-flicker",
                "--noise-seed",
                "731",
                "--noise-fmax",
                "2e11",
                "--osdi",
                osdi.to_str().unwrap(),
            ]);
        }
        if cfg!(unix) {
            args.extend(["--digital-bin", "./iverilog"]);
        }
        let report = success(b.run(&args));
        for key in [
            "committed_trajectory_hash=",
            "event_log_hash=",
            "island[i7].accepted_steps=",
            "rollback_count=",
            "ipc_exchanges=",
        ] {
            assert!(report.contains(key), "{report}");
        }
        let acks = if cfg!(unix) {
            let data = b.bytes("acks");
            assert!(data.len() > 80);
            data
        } else {
            vec![]
        };
        let run = (report, b.trace(), acks);
        let reference = baseline.get_or_insert_with(|| run.clone());
        assert_eq!(reference.0, run.0, "T={n}");
        assert!(reference.1 == run.1, "recordings T={n}");
        assert_eq!(reference.2, run.2, "ACKs T={n}");
    }
}

#[test]
fn closed_loop_rc_matches_analytic_period() {
    let b = Bench::new();
    // The 50-ohm pad and 950-ohm resistor give RC = 1000 ps.
    b.put(
        "deck.sp",
        "rc\nVdd vdd 0 1\nR1 pad out 950\nC1 out 0 1p\n.tran 1p 6n 0 1p\n.end\n",
    );
    b.put("map.json",r#"{"schema_version":3,"structure":{"islands":{"a":"deck.sp","b":"deck.sp"},"settings":{"low_ratio":0.3,"high_ratio":0.7},"ports":{"d2a":[{"port":"d","node":"a.pad"},{"port":"e","node":"b.pad"}],"a2d":[{"port":"s","node":"a.out"},{"port":"t","node":"b.out"}]}}}"#);
    b.put("dut.sv","`timescale 1ps/1fs\nmodule dut(input s,t,output d,e); assign d = s !== 1'b1; assign e=t !== 1'b1; endmodule\n");
    let expected = 2000. * (0.7_f64 / 0.3).ln();
    let mut last = f64::INFINITY;
    for (tick, ps) in [("1ps", 1.), ("100fs", 0.1), ("10fs", 0.01)] {
        let o = b.run(&["--threads", "2", "--tick", tick]);
        assert!(!String::from_utf8_lossy(&o.stderr).contains("COSIM-OSC"));
        success(o);
        let edges = b.edges("s");
        assert_eq!(edges, b.edges("t"));
        assert!(edges.len() >= 7);
        let error = edges[1..]
            .windows(3)
            .map(|w| ((w[2] - w[0]) * ps - expected).abs())
            .fold(0., f64::max);
        assert!(
            error <= 4. * ps + 0.001 * expected && error <= last,
            "{tick}: {error} ps vs {last}"
        );
        last = error;
    }
}

#[test]
fn per_island_pex_matches_analytic_delay() {
    let b = Bench::new();
    fs::create_dir(b.0.join("inputs")).unwrap();
    b.put("inputs/d.sp","step\nVdd vdd 0 1\nVsrc in 0 PWL(0 0 1p 0 1.01p 1)\nR1 in out 1k\nC1 out 0 1p\n.tran 1p 2n 0 1p\n.end\n");
    let spef="*SPEF \"IEEE 1481-1998\"\n*DIVIDER /\n*DELIMITER :\n*C_UNIT 1 PF\n*R_UNIT 1 OHM\n*D_NET out 1\n*CAP\n1 out 1\n*END\n";
    b.put("inputs/x.spef", spef);
    let map = r#"{"schema_version":3,"structure":{"islands":{"a":"d.sp","b":{"deck":"d.sp","parasitics":"x.spef"}},"settings":{"low_ratio":0.49,"high_ratio":0.5},"ports":{"a2d":[{"port":"s","node":"a.out"},{"port":"t","node":"b.out"}]}}}"#;
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args([
                "cosim",
                "--sv",
                "dut.sv",
                "--connect",
                "inputs/map.json",
                "--top",
                "dut",
                "--wave-grid",
                "uniform",
                "--threads",
                "2",
            ])
            .args(args)
            .output()
            .unwrap()
    };
    b.put("dut.sv", "module dut(input s,t); endmodule\n");
    b.put("inputs/map.json", map);
    success(run(&["--save-at", "50ps", "--save-state", "checkpoint"]));
    for (pin, rc) in [("s", 1000.), ("t", 2000.)] {
        let delay = b.edges(pin)[1] - 1.005;
        let expected = rc * std::f64::consts::LN_2;
        assert!(
            (delay - expected).abs() <= 1. + expected * 0.001,
            "{pin}: {delay} ps"
        );
    }
    let plain = b.column("v(a.out)");
    assert!(!run(&["--wave-out", "inputs/x.spef"]).status.success());
    assert_eq!(b.bytes("inputs/x.spef"), spef.as_bytes());
    b.put("inputs/x.spef", &spef.replace("1 out 1", "1 out 2"));
    assert!(!run(&["--restart", "checkpoint"]).status.success());
    b.put("inputs/x.spef", spef);
    let solo = map
        .replace(r#","b":{"deck":"d.sp","parasitics":"x.spef"}"#, "")
        .replace(r#",{"port":"t","node":"b.out"}"#, "");
    b.put("inputs/map.json", &solo);
    b.put("dut.sv", "module dut(input s); endmodule\n");
    success(run(&[]));
    assert_eq!(plain, b.column("v(a.out)"));
    for file in ["cosim.events", "cosim.zwf"] {
        fs::remove_file(b.0.join(file)).unwrap();
    }
    let extracted = solo.replace("\"d.sp\"", r#"{"deck":"d.sp","parasitics":"x.spef"}"#);
    let global = &["--parasitics", "inputs/x.spef"][..];
    b.put("inputs/wrong.spef", &spef.replace("out", "foreign"));
    b.put(
        "inputs/detached.dspf",
        "*|DSPF 1.0\n*|GROUND_NET 0\nCx foreign 0 1p\n",
    );
    for (json, args, expected) in [
        (map.to_string(), global, "single analog deck"),
        (extracted.clone(), global, "cannot combine"),
        (
            extracted.replace("parasitics", "speff"),
            &[],
            "unknown island",
        ),
        (extracted.replace("x.spef", ""), &[], "empty parasitics"),
        (extracted.replace("d.sp", ""), &[], "empty deck"),
        (
            extracted.replace("\"deck\":\"d.sp\",", ""),
            &[],
            "missing deck",
        ),
        (
            extracted.replace("x.spef", "wrong.spef"),
            &[],
            "unbound extraction",
        ),
        (
            extracted.replace("x.spef", "detached.dspf"),
            &[],
            "unbound extraction",
        ),
    ] {
        b.put("inputs/map.json", &json);
        let o = run(args);
        assert!(
            !o.status.success() && String::from_utf8_lossy(&o.stderr).contains(expected),
            "{json}: {o:?}"
        );
        for file in ["cosim.events", "cosim.zwf"] {
            assert!(!b.0.join(file).exists());
        }
    }
}

#[test]
fn checkpoint_crosses_the_scheduler_change() {
    let b = Bench::new();
    // Captured at 1 ps with the unsplit four-worker mainline (446b60ff).
    b.put("d.sp","legacy RC\nVdd vdd 0 1\nVsrc in 0 PWL(0 0 200p 1)\nR1 in out 100\nC1 out 0 100f\n.tran 1p 200p\n.end\n");
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(input s,t); endmodule\n",
    );
    b.put("map.json",r#"{"schema_version":3,"structure":{"islands":{"a":"d.sp","b":"d.sp"},"ports":{"a2d":[{"port":"s","node":"a.out"},{"port":"t","node":"b.out"}]}}}"#);
    fs::write(b.0.join("old"), include_bytes!("../m50/mainline.ckpt")).unwrap();
    let run = |args: &[&str]| {
        success(b.run(&[&["--mode", "sampled", "--threads", "4"][..], args].concat()));
        b.trace()
    };
    // The pre-MAP3 image binds the obsolete raw map bytes.
    assert!(!b
        .run(&["--mode", "sampled", "--restart", "old"])
        .status
        .success());
    let full = run(&["--save-at", "1ps", "--save-state", "first"]);
    assert!(
        full == run(&[
            "--restart",
            "first",
            "--save-at",
            "85ps",
            "--save-state",
            "next"
        ])
    );
    assert!(full == run(&["--restart", "next"]));
}

#[test]
fn loop_detector_separates_loops_from_clocks() {
    let b = Bench::new();
    b.put(
        "d.sp",
        "pad\nVdd vdd 0 1\nRp pad 0 100k\n.tran 1p 120p\n.end\n",
    );
    b.put("map.json",r#"{"schema_version":3,"structure":{"islands":{"a":"d.sp"},"sample_ps":1,"ports":{"io_udn":[{"port":"pad","node":"a.pad","delta_abs":0.00001}]}}}"#);
    let run = |expr: &str| {
        b.put("dut.sv",&format!("`timescale 1ps/1fs\nimport zams_norton_pkg::*;\nmodule dut(inout EEnet pad);\nassign pad=ee_abs(1, {expr}, 10.0, 0.0);\nendmodule\n"));
        b.run(&["--mode", "sampled"])
    };
    let o = run("pad.V < 0.25 ? 0.5 : pad.V < 0.75 ? 1.0 : 0.0");
    assert!(
        !o.status.success()
            && String::from_utf8_lossy(&o.stderr)
                .contains("COSIM-OSC: sustained pad feedback, period-3"),
        "{o:?}"
    );
    success(run("1.0 + 0.9*(1.0-pad.V)"));
    b.put("map.json",r#"{"schema_version":3,"structure":{"islands":{"a":"d.sp"},"ports":{"d2a":[{"port":"d","node":"a.pad"}],"a2d":[{"port":"s","node":"a.pad"}]}}}"#);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(input s,output reg d=0); always #0.5 d=~d; endmodule\n",
    );
    let o = b.run(&["--tick", "100fs"]);
    assert_eq!(
        String::from_utf8_lossy(&o.stderr)
            .matches("warning: COSIM-OSC")
            .count(),
        1,
        "{o:?}"
    );
    success(o);
}

#[test]
fn real_macros_match_ngspice() {
    let Some(bundle) = bundle() else { return };
    let b = Bench::new();
    let script = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/m50/oracle.py");
    print!(
        "{}",
        success(
            Command::new("python3")
                .current_dir(&b.0)
                .arg("-B")
                .arg(script)
                .arg(env!("CARGO_BIN_EXE_zams"))
                .arg(bundle)
                .output()
                .unwrap()
        )
    );
}

#[test]
#[cfg(unix)]
fn capability_mismatch_stops_before_sense() {
    let b = Bench::new();
    b.put("d.sp", "V4\nVdd vdd 0 1\nR1 pad 0 1k\n.tran 1p 3p\n.end\n");
    b.put("dut.sv", "module dut(input s,output d); endmodule\n");
    executable::write(
        &b.0.join("peer"),
        r#"#!/usr/bin/env python3
from pathlib import Path
import hashlib,sys,struct
v="ZAMS_COSIM_RUNNER_V4"
if "--protocol" in sys.argv:
    print(v)
    sys.exit(0)
if "--emit-ports" in sys.argv:
    print("module dut(input s,output d); endmodule")
    sys.exit(0)
Path("opt").write_text(str(int("--multi-island" in sys.argv)))
mask=Path("mask").read_text()
if mask=="reject" and "--multi-island" in sys.argv:
    sys.exit("unknown option: --multi-island")
offer=f"{v} {mask} 1000 0 s:I:L:1:0000000000000000 d:O:L:1:0000000000000000"
print(offer,flush=True)
digest=sys.stdin.readline().strip()
if not digest:
    sys.exit(0)
Path("digest").write_text(digest)
assert digest==hashlib.sha256(offer.encode()).hexdigest()
print(digest,flush=True)
for t in (0,3):
    body=struct.pack(">QI",t,1)+b"L"+struct.pack(">IQQ",1,1,0)
    assert input()==v+" 53"+body.hex()
    print(v+" 44"+body.hex(),flush=True)
"#,
    )
    .unwrap();
    for (multi, mask) in [
        (true, "reject"),
        (false, "17"),
        (true, "07"),
        (false, "07"),
        (true, "17"),
    ] {
        let extra = if multi { r#","b":"d.sp""# } else { "" };
        b.put("map.json",&format!(r#"{{"schema_version":3,"structure":{{"islands":{{"a":"d.sp"{extra}}},"ports":{{"a2d":[{{"port":"s","node":"a.vdd"}}],"d2a":[{{"port":"d","node":"a.pad"}}]}}}}}}"#));
        b.put("mask", mask);
        let o = b.run(&["--digital-backend", "celox", "--digital-bin", "./peer"]);
        assert_eq!(b.bytes("opt"), if multi { b"1" } else { b"0" });
        if multi == (mask == "17") {
            success(o);
        } else {
            assert!(
                !o.status.success()
                    && String::from_utf8_lossy(&o.stderr).contains("protocol mismatch"),
                "{o:?}"
            );
            if multi {
                let err = String::from_utf8_lossy(&o.stderr);
                assert!(
                    err.contains("multi-island requires a v0.24+ V4 runner"),
                    "{err}"
                );
                assert!(!err.contains("EOF awaiting V4 layout"), "{err}");
            }
            assert!(!b.0.join("digest").exists());
            assert!(!b.0.join("cosim.zwf").exists());
        }
    }
}
