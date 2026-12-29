//! Exercise the public CLI with real OpenSTA path objects and two independent
//! integrations. The small, linear cell library is local to these tests.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
use json::Json;
use std::{fs, path::PathBuf, process::Command};

struct Fixture(PathBuf);
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
impl Fixture {
    fn new() -> Option<Self> {
        for tool in ["sta", "ngspice"] {
            if Command::new(tool).arg("-version").output().is_err() {
                eprintln!("skipping live M43 fixture without {tool}");
                return None;
            }
        }
        let f = Self(test_dir::create("m43"));
        let src = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/m43");
        for file in fs::read_dir(src).unwrap() {
            let file = file.unwrap();
            fs::copy(file.path(), f.0.join(file.file_name())).unwrap();
        }
        Some(f)
    }
    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap()
    }
    fn write(&self, name: &str, data: &str) {
        fs::write(self.0.join(name), data).unwrap();
    }
    fn replace(&self, name: &str, old: &str, new: &str) {
        let s = self.read(name);
        assert!(s.contains(old), "{old}");
        self.write(name, &s.replace(old, new));
    }
    fn sta(&self, script: &str) -> String {
        self.write("run.tcl", script);
        let out = Command::new("sta")
            .args(["-exit", "run.tcl"])
            .current_dir(&self.0)
            .output()
            .unwrap();
        let log = format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(out.status.success() && !log.contains("Error"), "{log}");
        log
    }
    fn dump(&self, mode: &str) {
        self.dump_with_launch(mode, "");
    }
    fn dump_with_launch(&self, mode: &str, launch: &str) {
        self.sta(&format!(
            "source {{{}/../../scripts/dump_paths.tcl}}\n\
             m43::dump paths.json top {{liberty cells.lib verilog top.v sdc top.sdc \
             cells cells.sp models models.lib spef top.spef}} tt {mode} 100 {{{launch}}}\n",
            env!("CARGO_MANIFEST_DIR")
        ));
        let raw = self.read("paths.json");
        assert!(raw.contains("\"unannotated\":0"), "{raw}");
        self.write("original.json", &raw);
    }
    fn edit(&self, code: &str) {
        let script = format!(
            r#"import json, hashlib, pathlib
d=json.load(open("original.json"))
p=d["paths"][0]
points=p["points"]
ag=next((x for x in d["pins"] if x["pin"]=="ag"),None)
def rehash(key):
    d["hashes"][key]=hashlib.sha256(pathlib.Path(d["files"][key]).read_bytes()).hexdigest()
{code}
json.dump(d,open("paths.json","w"))
"#
        );
        assert!(Command::new("python3")
            .args(["-c", &script])
            .current_dir(&self.0)
            .status()
            .unwrap()
            .success());
    }
    fn command(&self) -> Command {
        let mut c = Command::new(env!("CARGO_BIN_EXE_zams"));
        c.current_dir(&self.0)
            .env_remove("ZAMS_OSDI_DIR")
            .env_remove("XEZIM_AMS_OSDI_DIR")
            .args([
                "check",
                "--sta-paths",
                "paths.json",
                "--stop",
                "1e-9",
                "--sdf",
                "out.sdf",
            ]);
        c
    }
    fn output(&self, cmd: &mut Command, code: i32) -> String {
        let out = cmd.output().unwrap();
        let raw = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            out.status.code(),
            Some(code),
            "{raw} {}",
            String::from_utf8_lossy(&out.stderr)
        );
        raw
    }
    fn check(&self, code: i32) -> Json {
        let r = json::parse(&self.output(self.command().args(["--min-paths", "1"]), code));
        assert_eq!(r["schema"].string(), "zams.sta_paths/1");
        assert_eq!(
            r["payload"]["total"].number(),
            r["payload"]["paths"].array().len() as f64
        );
        r
    }
    fn ground(&self) {
        self.replace("top.spef", "2 u2:A u3:A 4", "2 u2:A 4");
        self.replace("top.spef", "2 u3:A u2:A 4", "2 u3:A 4");
    }
}
fn first(r: &Json) -> &Json {
    &r["payload"]["paths"].array()[0]
}
fn delay(r: &Json, which: &str) -> f64 {
    first(r)[which]["zams_delay"].number()
}
fn near(a: f64, b: f64, eps: f64) {
    assert!((a - b).abs() <= eps, "{a:e} vs {b:e}, limit {eps:e}")
}

#[test]
fn ideal_input_edges_drive_both_the_path_and_its_neighbour() {
    let Some(f) = Fixture::new() else { return };
    let sdc = f.read("top.sdc");
    for port in ["a", "ag"] {
        f.write("top.sdc", &sdc);
        f.replace(
            "top.sdc",
            &format!("set_input_transition 0.02 [get_ports {port}]"),
            "",
        );
        f.dump("max");
        if port == "ag" {
            // A late ideal aggressor drives u2/A back across the threshold.
            // Preserve that real ambiguity, then restrict the window to
            // offsets before the first crossing.
            let report = f.check(5);
            assert_eq!(first(&report)["quiet"]["status"].string(), "PASS");
            assert!(first(&report)["aligned"]["reason"]
                .string()
                .contains("ambiguous crossing"));
            f.replace("top.sdc", "0.22", "0.15");
            f.dump("max");
        }
        let run = |threads: &str| {
            f.output(
                f.command().env("RAYON_NUM_THREADS", threads).args([
                    "--min-paths",
                    "1",
                    "--threads",
                    threads,
                ]),
                0,
            )
        };
        let serial = run("1");
        assert_eq!(serial, run("4"));
        let report = json::parse(&serial);
        for case in ["quiet", "aligned"] {
            assert_eq!(first(&report)[case]["status"].string(), "PASS");
            near(
                delay(&report, case),
                first(&report)[case]["ngspice_delay"].number(),
                0.1e-12,
            );
        }
        assert!(delay(&report, "aligned") > delay(&report, "quiet"));
    }
}

#[test]
fn coupling_alignment() {
    let Some(f) = Fixture::new() else { return };
    for mode in ["max", "min"] {
        f.dump(mode);
        if mode == "min" {
            // Both arrivals violate hold even when the simulators agree.
            f.edit("p['required'] = 250e-12");
        }
        let r = f.check(0);
        let quiet = delay(&r, "quiet");
        let aligned = delay(&r, "aligned");
        let sign = if mode == "max" { 1. } else { -1. };
        assert!(sign * (aligned - quiet) > 1e-12, "{r:?}");
        let row = first(&r);
        let launch = row["launch_arrival"].number();
        let required = row["required"].number();
        let expected = |d: f64| {
            if mode == "max" {
                required - (launch + d)
            } else {
                (launch + d) - required
            }
        };
        let quiet_slack = expected(quiet);
        let slack = expected(aligned);
        near(row["quiet_slack"].number(), quiet_slack, 1e-15);
        near(row["slack"].number(), slack, 1e-15);
        if mode == "min" {
            assert!(row["quiet_slack"].number() < 0.);
            assert!(row["slack"].number() < 0.);
            assert!(matches!(row["timing_met"], Json::False));
        } else {
            assert!(matches!(
                (&row["timing_met"], slack >= 0.),
                (Json::True, true) | (Json::False, false)
            ));
        }
        let driver = &first(&r)["aggressors"].array()[0];
        let lo = driver["min"].number();
        let hi = driver["max"].number();
        assert!((lo..=hi).contains(&driver["offset"].number()));
        let dump = json::parse(&f.read("paths.json"));
        let edge = dump["paths"].array()[0]["points"].array()[0]["edge"].string();
        let (a, b) = if edge == "rise" { (0, 1) } else { (1, 0) };
        let (x, y) = if mode == "max" { (b, a) } else { (a, b) };
        // Independent, unsliced brute-force deck with exactly one physical Cc.
        let mut best = f64::NEG_INFINITY;
        for ps in (lo * 1e12).ceil() as i32..=(hi * 1e12).floor() as i32 {
            f.write(
                "scan.sp",
                &format!(
                    r#"scan
.include cells.sp
.temp 25
Vdd vdd 0 1
Va a 0 PWL(0 {a} 233.333333p {a} 266.666667p {b})
Vag ag 0 PWL(0 {x} {}p {x} {}p {y})
Ra a ai 10
Ca ai 0 1f
X1 n vdd ai 0 BUF
Rn n ni 2k
Cn ni 0 15f
Cc ni gi 4f
Rg ag gi 20
Cg gi 0 3f
X2 o vdd ni 0 BUF
Ry o y 20
Cy y 0 35f
.tran 1p 1n 0 0.5p
.meas tran delay TRIG v(a) VAL=0.5 {edge}=1 TARG v(y) VAL=0.5 {edge}=1
.end
"#,
                    233.333333 + ps as f64,
                    266.666667 + ps as f64
                ),
            );
            let out = Command::new("ngspice")
                .args(["-n", "-b", "scan.sp"])
                .current_dir(&f.0)
                .output()
                .unwrap();
            let log = String::from_utf8(out.stdout).unwrap();
            let t = log
                .lines()
                .find(|l| l.starts_with("delay "))
                .unwrap_or_else(|| panic!("{log}"))
                .split_whitespace()
                .nth(2)
                .unwrap()
                .parse::<f64>()
                .unwrap();
            best = best.max(sign * t);
        }
        assert!(best - sign * aligned <= 0.5e-12, "{best:e} vs {aligned:e}");
    }
    f.edit("ag['rise']=ag['rise'][:1]");
    let unbounded = f.check(0);
    assert_eq!(
        first(&unbounded)["aggressors"].array()[0]["window"].string(),
        "unbounded"
    );
    f.replace("top.spef", "2 u3:A u2:A 4", "2 u3:A u2:A 4.00001");
    f.edit("rehash('spef')");
    assert!(first(&f.check(5))["reason"].string().contains("mirrored"));
}

#[test]
fn unbounded_aggressor_reaches_slow_wire_receiver() {
    let Some(f) = Fixture::new() else { return };
    f.replace("top.spef", "n 19", "n 101");
    f.replace("top.spef", "u2:A 15", "u2:A 100");
    f.replace("top.spef", "u1:Y u2:A 2000", "u1:Y u2:A 4000");
    f.replace("top.spef", "ag 6", "ag 3");
    f.replace("top.spef", "u2:A u3:A 4", "u2:A u3:A 1");
    f.replace("top.spef", "u3:A u2:A 4", "u3:A u2:A 1");
    f.replace("cells.sp", "C2 A VSS 1f\n", "");
    f.replace("top.sdc", "set_load 0.03", "set_load 0");
    f.write(
        "top.sdc",
        &(f.read("top.sdc") + "set_false_path -from [get_ports ag]\n"),
    );
    for (mode, limit, sign) in [("max", 354, 1.), ("min", 342, -1.)] {
        f.dump(mode);
        let required = format!("p['required'] = p['window_origin'] + {limit}e-12");
        f.edit(&required);
        let free = f.check(0);
        let ag = &first(&free)["aggressors"].array()[0];
        assert_eq!(ag["window"].string(), "unbounded");
        let at = ag["offset"].number();
        assert!(ag["min"].number() < at && at < ag["max"].number(), "{ag:?}");
        assert!(matches!(first(&free)["timing_met"], Json::False));
        // A known feasible offset on the same wire bounds the worst delay.
        f.edit(&format!(
            "{required}\nfor edge in ['rise','fall']: ag[edge][1:] = [p['window_origin'] + 280e-12] * 2"
        ));
        let control = f.check(0);
        assert!(sign * (delay(&free, "aligned") - delay(&control, "aligned")) >= 0.);
    }

    // Stronger coupling pushes the receiver beyond the quiet search
    // interval even though the best offset is inside it.
    f.replace("top.spef", "n 101", "n 105");
    f.replace("top.spef", "ag 3", "ag 7");
    f.replace("top.spef", "u2:A u3:A 1", "u2:A u3:A 5");
    f.replace("top.spef", "u3:A u2:A 1", "u3:A u2:A 5");
    f.dump("max");
    let r = f.check(5);
    assert!(matches!(first(&r)["timing_met"], Json::Null));
    assert!(first(&r)["aligned"]["reason"]
        .string()
        .contains("outside unbounded"));

    // With less output filtering the optimum itself hits the limit.
    f.replace("cells.sp", "R1 b Y 800", "R1 b Y 100");
    f.dump("max");
    let r = f.check(5);
    assert!(matches!(first(&r)["timing_met"], Json::Null));
    assert!(first(&r)["aligned"]["reason"]
        .string()
        .contains("search limit"));

    // Just beyond that cut-off the receiver crosses twice in the
    // requested direction. Neither crossing may certify setup timing.
    f.edit("for edge in ['rise','fall']: ag[edge][1:] = [p['window_origin'] + 320e-12] * 2");
    let r = f.check(5);
    assert!(matches!(first(&r)["timing_met"], Json::Null));
    assert!(first(&r)["aligned"]["reason"]
        .string()
        .contains("ambiguous crossing"));
}

#[test]
fn shared_aggressor_must_clear_the_losing_victims_search_limit() {
    let Some(f) = Fixture::new() else { return };
    // Two inverting stages separate the adverse edges. A falling aggressor
    // peaks near 50 ps on a, a rising one at the far end of slow wire n.
    f.replace("cells.lib", r#"function : "A""#, r#"function : "!A""#);
    f.replace("cells.lib", "positive_unate", "negative_unate");
    f.replace(
        "cells.sp",
        "E1 b VSS A VSS 1",
        "B1 b VSS V=0.5*(1-tanh(10*(v(A)-0.5)))",
    );
    f.replace("cells.sp", "R1 b Y 800", "R1 b Y 20");
    f.replace("cells.sp", "C2 A VSS 1f\n", "");
    f.replace("top.sdc", "set_load 0.03", "set_load 0");
    f.replace(
        "top.sdc",
        "set_input_transition 0.02 [get_ports ag]",
        "set_input_transition -rise 0.006 [get_ports ag]\n\
         set_input_transition -fall 0.03 [get_ports ag]\n\
         set_false_path -from [get_ports ag]\n\
         set_false_path -fall_to [get_ports y]",
    );
    f.replace("top.spef", "*D_NET a 1", "*D_NET a 26");
    f.replace("top.spef", "1 u1:A 1", "1 u1:A 20\n2 u1:A u3:A 6");
    f.replace("top.spef", "1 a u1:A 10", "1 a u1:A 3000");
    f.replace("top.spef", "n 19", "n 101.5");
    f.replace("top.spef", "u2:A 15", "u2:A 100");
    f.replace("top.spef", "u2:A 2000", "u2:A 4000");
    f.replace("top.spef", "u2:A u3:A 4", "u2:A u3:A 1.5");
    f.replace("top.spef", "ag 6", "ag 9.5");
    f.replace("top.spef", "u3:A u2:A 4", "u3:A u2:A 1.5\n3 u3:A u1:A 6");
    f.dump("max");

    // Pin the rising edge near the late peak to verify the early edge wins.
    f.edit("ag['rise'][1:] = [p['window_origin'] + 344e-12] * 2");
    let control = f.check(0);
    let winner = &first(&control)["aggressors"].array()[0];
    assert_eq!(winner["edge"].string(), "fall");
    near(winner["offset"].number(), 50e-12, 1e-12);
    f.edit("");
    let r = f.check(5);
    assert!(matches!(first(&r)["timing_met"], Json::Null));
    assert!(
        first(&r)["aligned"]["reason"]
            .string()
            .contains("search limit on n"),
        "{r:?}"
    );
    assert!(!f.read("out.sdf").contains("IOPATH"));
}

#[test]
fn aggressor_uses_fast_slew_even_for_setup() {
    let Some(f) = Fixture::new() else { return };
    f.replace("top.sdc", "set_input_transition 0.02 [get_ports ag]",
        "set_input_transition -min 0.0255 [get_ports ag]\nset_input_transition -max 0.0727 [get_ports ag]");
    f.replace("top.sdc", "set_input_transition 0.02 [get_ports a]",
        "set_input_transition -min 0.01 [get_ports a]\nset_input_transition -max 0.02 [get_ports a]");
    for (mode, slew) in [("max", 20e-12), ("min", 10e-12)] {
        f.dump(mode);
        let d = json::parse(&f.read("paths.json"));
        let ag = d["pins"]
            .array()
            .iter()
            .find(|pin| pin["pin"].string() == "ag")
            .unwrap();
        for edge in ["rise", "fall"] {
            near(ag[edge].array()[0].number(), 25.5e-12, 1e-17);
        }
        let launch = &d["paths"].array()[0]["points"].array()[0];
        near(launch["slew"].number(), slew, 1e-17);
        if mode == "max" {
            f.edit("del d['window_version']");
            f.output(f.command().args(["--min-paths", "1"]), 3);
            // The slow edge gives 88.4 ps. The fast edge gives 91.4 ps.
            f.edit("p['required'] = p['window_origin'] + 90e-12");
            assert!(matches!(first(&f.check(0))["timing_met"], Json::False));
        } else {
            f.check(0);
        }
    }
}

fn side_input(f: &Fixture, net: &str) {
    f.replace("top.v", "BUF u2(.A(n)", &format!("SIDE u2(.B({net}),.A(n)"));
    let lib = f.read("cells.lib");
    let (_, buf) = include_str!("../m43/cells.lib")
        .split_once(" cell (BUF)")
        .unwrap();
    let side = buf
        .replace(
            "pin (A)",
            "pin (B) {direction : input; capacitance : 0.001;}\n pin (A)",
        )
        .replace("function : \"A\"", "function : \"A & !B\"");
    f.write(
        "cells.lib",
        &format!(
            "{} cell (SIDE){side}",
            lib.trim_end().strip_suffix('}').unwrap()
        ),
    );
    let side = include_str!("../m43/cells.sp")
        .replace(" b ", " mid ")
        .replace("BUF Y", "SIDE Y B")
        .replace("VSS A VSS 1", "VSS A B 1");
    f.write("cells.sp", &(f.read("cells.sp") + &side));
}

#[test]
fn side_input_reconverges_through_two_buffers() {
    let Some(f) = Fixture::new() else { return };
    f.ground();
    // Give u2 a side input driven by u3, initially independent of the path.
    side_input(&f, "z");
    f.replace("top.spef", "*P z O", "*P z O\n*I u2:B I");
    f.replace("top.spef", "1 u3:Y z 20", "1 u3:Y z 20\n2 u3:Y u2:B 20");
    f.dump("max");
    assert!(matches!(first(&f.check(0))["vector"]["z"], Json::False));
    f.edit("ag['driver'] = 0");
    assert!(first(&f.check(5))["reason"]
        .string()
        .contains("no driver for ag"));

    // Reconnect as a -> u4 -> ag -> u3 -> z -> u2/B.
    f.replace("top.v", "input ag,", "");
    f.replace("top.v", "wire n;", "wire n,ag; BUF u4(.A(a),.Y(ag));");
    f.write(
        "top.sdc",
        &f.read("top.sdc")
            .lines()
            .filter(|s| !s.contains("ports ag"))
            .collect::<Vec<_>>()
            .join("\n"),
    );
    f.replace("top.spef", "\nag I\n", "\n");
    f.replace("top.spef", "*I u1:A I", "*I u1:A I\n*I u4:A I");
    f.replace("top.spef", "1 a u1:A 10", "1 a u1:A 10\n2 a u4:A 10");
    f.replace("top.spef", "*P ag I", "*I u4:Y O");
    f.replace("top.spef", "1 ag u3:A", "1 u4:Y u3:A");
    for mode in ["max", "min"] {
        f.dump(mode);
        let r = f.check(5);
        assert!(first(&r)["reason"].string().contains("reconvergence"));
        assert!(matches!(first(&r)["timing_met"], Json::Null));
        assert!(!f.read("out.sdf").contains("IOPATH"));
    }
}

#[test]
fn static_side_input_cannot_also_switch_as_an_aggressor() {
    let Some(f) = Fixture::new() else { return };
    side_input(&f, "ag");
    f.replace("top.spef", "*P ag I", "*P ag I\n*I u2:B I");
    f.replace("top.spef", "1 ag u3:A 20", "1 ag u3:A 20\n2 ag u2:B 20");
    f.dump("max");
    let r = f.check(5);
    assert!(first(&r)["reason"]
        .string()
        .contains("side-input aggressor"));
    assert!(matches!(first(&r)["timing_met"], Json::Null));
}

#[test]
fn shared_aggressor_tracks_worst_endpoint_in_both_spef_orders() {
    let Some(f) = Fixture::new() else { return };
    f.replace("cells.lib", r#"function : "A""#, r#"function : "!A""#);
    f.replace("cells.lib", "positive_unate", "negative_unate");
    f.replace("cells.sp", "E1 b VSS A VSS 1", "E1 b VSS VDD A 1");
    f.replace("cells.sp", "R1 b Y 800", "R1 b Y 3000");
    f.replace("top.sdc", "0.22", "0.40");
    f.replace("top.spef", "n 19", "n 15.01");
    f.replace("top.spef", "2 u2:A u3:A 4", "2 u2:A u3:A 0.01");
    f.replace("top.spef", "*D_NET y 5", "*D_NET y 8");
    f.replace("top.spef", "1 y 5", "1 y 5\n2 y u3:A 3");
    f.replace("top.spef", "ag 6", "ag 5.01");
    f.replace("top.spef", "2 u3:A u2:A 4", "2 u3:A u2:A 0.01\n3 u3:A y 3");
    let original = f.read("top.spef");
    let mut sections: Vec<_> = original.split("*D_NET ").collect();
    sections.swap(2, 3); // n and y
    let reversed = sections.join("*D_NET ");
    // Pin the Zams extrema to 1 fs. An independent ngspice sweep at
    // 1 ps offsets found 211.00 ps (fall) and 167.65 ps (rise).
    for (mode, edge, expected_ps) in [("max", "fall", 211.0155), ("min", "rise", 167.6095)] {
        let run = |spef| {
            f.write("top.spef", spef);
            f.dump(mode);
            let r = f.check(0);
            let drivers = first(&r)["aggressors"].array();
            assert_eq!(drivers.len(), 1);
            assert_eq!(drivers[0]["edge"].string(), edge);
            near(delay(&r, "quiet"), 188.4314e-12, 1e-15);
            near(delay(&r, "aligned"), expected_ps * 1e-12, 1e-15);
            r
        };
        let a = run(&original);
        let b = run(&reversed);
        for case in ["quiet", "aligned"] {
            assert_eq!(delay(&a, case).to_bits(), delay(&b, case).to_bits());
            assert_eq!(
                first(&a)[case]["deck_sha256"].string(),
                first(&b)[case]["deck_sha256"].string()
            );
        }
        // Remove the bounds for the edge adverse to y. The interval for n
        // cannot reach the setup peak, so y must seed its own scan.
        f.edit(&format!("ag['{edge}'] = ag['{edge}'][:1]"));
        let unbounded = f.check(0);
        let driver = &first(&unbounded)["aggressors"].array()[0];
        assert_eq!(driver["window"].string(), "unbounded");
        assert_eq!(driver["edge"].string(), edge);
        near(delay(&unbounded, "aligned"), expected_ps * 1e-12, 0.01e-12);

        // The opposite polarity is adverse to n. Its weak coupling is
        // dominated by y and its best offset sits at the search limit.
        f.edit("for edge in ['rise', 'fall']: ag[edge] = ag[edge][:1]");
        let r = f.check(5);
        assert!(first(&r)["aligned"]["reason"]
            .string()
            .contains("search limit on n"));
        assert!(matches!(first(&r)["timing_met"], Json::Null));
    }
}

#[test]
#[cfg(unix)]
fn gate_ignores_sta() {
    use std::os::unix::fs::PermissionsExt;
    let Some(f) = Fixture::new() else { return };
    f.dump("max");
    let baseline = f.check(0);
    for scale in [0.7, 1.3] {
        f.edit(&format!("for x in points: x['arrival']*={scale}"));
        let r = f.check(0);
        for case in ["quiet", "aligned"] {
            assert_eq!(delay(&baseline, case).to_bits(), delay(&r, case).to_bits());
            assert_eq!(
                first(&baseline)[case]["status"].string(),
                first(&r)[case]["status"].string()
            );
        }
    }
    // Interpose only on the independent executable, after Zams has run.
    f.edit(&format!(
        "points[-1]['arrival']=points[0]['arrival']+{:e}",
        delay(&baseline, "quiet")
    ));
    let real = Command::new("sh")
        .args(["-c", "command -v ngspice"])
        .output()
        .unwrap();
    f.write("ngspice",&format!("#!/bin/sh\nsed -i '/^R__zams_parasitic_/s/ 2e3$/ 3e3/' reference.sp\nexec '{}' \"$@\"\n",String::from_utf8(real.stdout).unwrap().trim()));
    fs::set_permissions(f.0.join("ngspice"), fs::Permissions::from_mode(0o755)).unwrap();
    let env = format!("{}:{}", f.0.display(), std::env::var("PATH").unwrap());
    let run = |code| {
        json::parse(&f.output(
            f.command().args(["--min-paths", "1"]).env("PATH", &env),
            code,
        ))
    };
    let r = run(1);
    near(first(&r)["sta_gap"].number(), 0., 1e-20);
    assert_eq!(first(&r)["quiet"]["status"].string(), "FAIL");
    // Perturb only the half-step replay. Its disagreement invalidates
    // the oracle, even though the nominal reference still matches.
    f.replace(
        "ngspice",
        "sed -i",
        "grep -q '^.tran .* 5e-13$' reference.sp && sed -i",
    );
    let unstable = run(5);
    for mode in ["quiet", "aligned"] {
        let gate = &first(&unstable)[mode];
        assert_eq!(gate["status"].string(), "INCONCLUSIVE");
        assert!(
            (gate["ngspice_delay"].number() - gate["half_step_delay"].number()).abs()
                > gate["tolerance"].number() / 2.
        );
    }
}

#[test]
fn attribution_injection() {
    let Some(f) = Fixture::new() else { return };
    f.dump("max");
    // Fix the aggressor at an early, settled offset for isolated substitutions.
    let early = "ag['rise'][1:]=[1e-12,1e-12]";
    f.edit(early);
    let base = f.check(0);
    let compare = |base: &Json, r: &Json, stage: usize, bucket: &str| {
        let stages = |x: &Json| {
            first(x)["stages"]
                .array()
                .iter()
                .map(|s| ["table", "wire", "slew", "coupling"].map(|k| s[k].number()))
                .collect::<Vec<_>>()
        };
        let before = stages(base);
        let after = stages(r);
        near(
            after.iter().flatten().sum(),
            first(r)["aligned_gap"].number(),
            1e-15,
        );
        for (i, key) in ["table", "wire", "slew", "coupling"].iter().enumerate() {
            let diff = (after[stage][i] - before[stage][i]).abs();
            if *key == bucket {
                assert!(diff > 1e-12, "{bucket} {diff:e}")
            } else {
                assert!(diff < 0.1e-12, "{bucket} leaked into {key}: {diff:e}")
            }
        }
    };
    f.edit(&format!(
        "{early}\nfor point in points[2:]: point['arrival']+=20e-12"
    ));
    compare(&base, &f.check(0), 1, "table");
    f.edit("ag['rise'][1:]=[1.6e-10,1.6e-10]");
    compare(&base, &f.check(0), 1, "coupling");
    f.ground();
    f.dump("max");
    let grounded = f.check(0);
    f.replace("top.spef", "u1:Y u2:A 2000", "u1:Y u2:A 4000");
    f.edit(&format!("{early}\nrehash('spef')"));
    let wire = f.check(0);
    compare(&grounded, &wire, 1, "wire");
    // The following cell has unchanged slew/load tables and output RC.
    // The upstream wire changes only its actual input waveform.
    compare(&grounded, &wire, 2, "slew");
}

#[test]
fn fail_closed() {
    let Some(f) = Fixture::new() else { return };
    f.dump("max");
    for edit in [
        "points[2]['net']='absent'",
        "points[1]['pin']='u1/Y'",
        "d['corner']['nom_temperature']=27",
    ] {
        f.edit(edit);
        let r = f.check(5);
        assert_eq!(r["payload"]["total"].number(), 1.);
        assert_eq!(first(&r)["status"].string(), "INCONCLUSIVE");
    }
    f.replace("cells.sp", "E1 b VSS A VSS 1", "E1 b VSS A VSS 0.1");
    f.edit("rehash('cells')");
    assert!(first(&f.check(5))["reason"]
        .string()
        .contains("sensitizing"));
    f.edit("d['paths']=[dict(p,endpoint=str(i)) for i in range(99)]");
    let r = json::parse(&f.output(&mut f.command(), 5));
    assert_eq!(r["payload"]["paths"].array().len(), 99);
    assert!(first(&r)["reason"].string().contains("minimum 100"));
    f.output(f.command().args(["--preset", "mx"]), 2);
}

#[test]
fn side_inputs_match_spice_formals_case_insensitively() {
    let Some(f) = Fixture::new() else { return };
    // Non-positional formal mapping and a genuine side input. Only
    // B=0 passes the two DC operating points of this subcircuit.
    f.ground();
    f.replace("top.v", "input a,", "input a,input side,");
    f.replace("top.v", "(.A(", "(.B(side),.A(");
    f.replace(
        "cells.lib",
        "pin (A)",
        "pin (B) { direction : input; capacitance : 0.001; }\n pin (A)",
    );
    f.replace("cells.sp", "Y VDD A VSS", "Y VDD B A VSS");
    f.replace("cells.sp", "E1 b VSS A VSS 1", "E1 mid VSS A B 1");
    f.replace("cells.sp", "R1 b Y", "R1 mid Y");
    f.replace("top.spef", "*PORTS", "*PORTS\nside I");
    f.write(
        "top.spef",
        &(f.read("top.spef")
            + r#"*D_NET side 1
*CONN
*P side I
*I u1:B I
*I u2:B I
*I u3:B I
*CAP
1 side 1
*RES
1 side u1:B 10
2 side u2:B 10
3 side u3:B 10
*END
"#),
    );
    f.dump("max");
    let upper = f.check(0);
    assert!(matches!(first(&upper)["vector"]["side"], Json::False));
    f.replace("cells.sp", "Y VDD B A VSS", "y vdd b a vss");
    f.edit("rehash('cells')");
    let check = |threads| {
        f.output(
            f.command().env("RAYON_NUM_THREADS", threads).args([
                "--min-paths",
                "1",
                "--threads",
                threads,
            ]),
            0,
        )
    };
    let one = check("1");
    assert_eq!(one, check("4"));
    let lower = json::parse(&one);
    assert!(matches!(first(&lower)["vector"]["side"], Json::False));
    assert_eq!(delay(&upper, "aligned"), delay(&lower, "aligned"));
    f.replace("top.spef", "u1:B", "absent:B");
    f.edit("rehash('cells')\nrehash('spef')");
    assert!(first(&f.check(5))["reason"]
        .string()
        .contains("unmatched SPEF"));
}

#[test]
fn corner_comments_and_input_protection() {
    let Some(f) = Fixture::new() else { return };
    f.ground();
    f.replace(
        "cells.lib",
        "nom_voltage : 1;",
        "/* old corner\n nom_temperature : 125; */\n // nom_voltage : 5;\n nom_voltage : 1;",
    );
    f.dump("max");
    let r = f.check(0);
    assert_eq!(r["payload"]["corner"]["nom_voltage"].number(), 1.);
    assert_eq!(r["payload"]["corner"]["nom_temperature"].number(), 25.);
    f.edit("d['corner']['nom_voltage']=5");
    assert!(first(&f.check(5))["reason"]
        .string()
        .contains("wrong Liberty corner"));
    f.write("out.sdf", "model input");
    f.output(
        f.command()
            .args(["--osdi", "first.osdi", "--osdi", "other.osdi,./out.sdf"]),
        2,
    );
    assert_eq!(f.read("out.sdf"), "model input");
}

#[test]
fn inconclusive_diagnostics_are_reproducible() {
    let Some(f) = Fixture::new() else { return };
    f.replace("cells.sp", "E1 b VSS A VSS 1", "E1 b VSS A VSS bad");
    f.dump("max");
    let run = || f.output(f.command().args(["--min-paths", "1"]), 5);
    let first_run = run();
    assert_eq!(first_run, run());
    let r = json::parse(&first_run);
    let reason = first(&r)["reason"].string();
    assert!(
        reason.contains("op.sp") && reason.contains("undefined parameter bad"),
        "{reason}"
    );
}

#[test]
fn escaped_names_roundtrip() {
    let Some(f) = Fixture::new() else { return };
    f.ground();
    f.replace("top.v", "u1(", r"\u[0] (");
    f.replace("top.v", "u2(", r"\u1[0]$_DFF_P_ (");
    f.replace("top.spef", "u1:", r"u\[0\]:");
    f.replace("top.spef", "u2:", r"u1\[0\]\$_DFF_P_:");
    f.dump("max");
    let r = f.check(0);
    let log = f.sta(
        r#"read_liberty cells.lib
read_verilog top.v
link_design top
read_sdc top.sdc
read_spef top.spef
read_sdf out.sdf
set end [lindex [find_timing_paths -fall_to y] 0]
puts "arrival [$end data_arrival_time]"
"#,
    );
    assert!(!log.to_lowercase().contains("warning"), "{log}");
    let arrival = log
        .lines()
        .find_map(|s| s.strip_prefix("arrival "))
        .unwrap()
        .parse::<f64>()
        .unwrap();
    near(
        arrival,
        first(&r)["launch_arrival"].number() + delay(&r, "aligned"),
        1e-15,
    );
}

#[test]
fn sdf_roundtrip() {
    let Some(f) = Fixture::new() else { return };
    f.replace("top.v", "input ag,", "");
    f.replace("top.v", ".A(ag)", ".A(n)");
    f.write(
        "top.sdc",
        &f.read("top.sdc")
            .lines()
            .take(5)
            .collect::<Vec<_>>()
            .join("\n")
            .replace("ports y", "ports {y z}"),
    );
    let s = f.read("top.spef");
    f.write(
        "top.spef",
        &s.replace(
            &s[s.find("*D_NET ag").unwrap()..s.find("*D_NET z").unwrap()],
            "",
        )
        .replace("ag I\n", "")
        .replace("D_NET n 19", "D_NET n 30")
        .replace("*I u2:A I", "*I u2:A I\n*I u3:A I")
        .replace("2 u2:A u3:A 4", "2 u3:A 15")
        .replace("u1:Y u2:A 2000", "u1:Y u2:A 2000\n2 u1:Y u3:A 400"),
    );
    f.replace(
        "cells.lib",
        "input_threshold_pct_fall : 50",
        "input_threshold_pct_fall : 30",
    );
    f.replace(
        "cells.lib",
        "output_threshold_pct_fall : 50",
        "output_threshold_pct_fall : 70",
    );
    f.dump("max");
    let run = |n| f.output(f.command().args(["--min-paths", "2", "--threads", n]), 0);
    let one = run("1");
    assert_eq!(one, run("4"));
    let r = json::parse(&one);
    // Give the shared cell two materially different measured delays in
    // a separate run. Keep the unmodified dump for exact replay below.
    f.edit("d['paths'][1]['points'][0]['slew'] *= 1.8");
    let changed = json::parse(&run("1"));
    let conflicts = changed["payload"]["sdf_conflicts"].array();
    assert!(conflicts
        .iter()
        .any(|arc| (arc["candidate"].number() - arc["previous"].number()).abs() > 1e-12));
    for arc in conflicts {
        assert_eq!(
            arc["kept"].number(),
            arc["previous"].number().max(arc["candidate"].number())
        );
    }
    f.edit("");
    run("1");
    let sdf = f.read("out.sdf");
    assert!(sdf.contains("(-"), "{sdf}");
    assert_eq!(sdf.matches("INSTANCE u1)").count(), 1);
    let log = f.sta(
        r#"read_liberty cells.lib
read_verilog top.v
link_design top
read_sdc top.sdc
read_spef top.spef
read_sdf out.sdf
foreach pin {y z} {
    set end [lindex [find_timing_paths -fall_to $pin] 0]
    puts "arrival $pin [$end data_arrival_time]"
}"#,
    );
    for path in r["payload"]["paths"].array() {
        let prefix = format!("arrival {} ", path["endpoint"].string());
        let t = log
            .lines()
            .find_map(|s| s.strip_prefix(&prefix))
            .unwrap()
            .parse::<f64>()
            .unwrap();
        near(
            t,
            path["launch_arrival"].number() + path["aligned"]["zams_delay"].number(),
            1e-15,
        );
    }

    replay_launch_clock();
}

fn launch_clock_fixture() -> Option<Fixture> {
    let f = Fixture::new()?;
    f.ground();
    f.replace("top.v", "input a,", "input a,input d,");
    f.replace("top.v", "BUF u1(.A(a),.Y(n))", "FF u1(.CK(a),.D(d),.Q(n))");
    f.write(
        "top.sdc",
        r#"create_clock -name v -period 2 [get_ports a]
set_clock_transition 0.02 [get_clocks v]
set_output_delay -clock v 0.2 [get_ports y]
set_load 0.03 [get_ports y]
"#,
    );
    f.replace("top.spef", "u1:A", "u1:CK");
    f.replace("top.spef", "u1:Y", "u1:Q");
    f.replace("top.spef", "*PORTS", "*PORTS\nd I");
    f.write(
        "top.spef",
        &(f.read("top.spef")
            + r#"*D_NET d 1
*CONN
*P d I
*I u1:D I
*CAP
1 u1:D 1
*RES
1 d u1:D 10
*END
"#),
    );
    f.write(
        "cells.lib",
        &(f.read("cells.lib")
            .trim_end()
            .strip_suffix('}')
            .unwrap()
            .to_owned()
            + r#"
 cell (FF) {
  ff(IQ, IQN) {clocked_on : "CK"; next_state : "D";}
  pin(CK) { direction : input; clock : true; capacitance : 0.001;}
  pin(D) {direction : input; capacitance : 0.001;}
  pin(Q) {direction : output; function : "IQ";
     timing() {related_pin : "CK"; timing_sense : non_unate; timing_type : rising_edge;
      cell_rise(scalar) {values ("0.05");}
      cell_fall(scalar) {values ("0.03");}
      rise_transition(scalar) {values ("0.02");}
      fall_transition(scalar) {values ("0.02");}
     }
  }
 }
}
"#),
    );
    f.write(
        "cells.sp",
        &(f.read("cells.sp")
            + r#".subckt FF CK VDD D VSS Q
S1 D Q CK 0 pass
C1 Q 0 5f
R1 Q 0 1g
.model pass sw(ron=100 roff=1e12 vt=0.5 vh=0)
.ends
"#),
    );
    Some(f)
}

// OpenSTA's points list begins at Q. Check that the extractor recovers
// CK and that SDF carries the measured clock-to-Q delay after priming.
fn replay_launch_clock() {
    let f = launch_clock_fixture().unwrap();
    f.dump_with_launch("max", "FF D");
    let result = f.check(0);
    assert!(f.read("out.sdf").contains("IOPATH CK Q"));
    let log = f.sta(
        r#"read_liberty cells.lib
read_verilog top.v
link_design top
read_sdc top.sdc
read_spef top.spef
read_sdf out.sdf
set end [lindex [find_timing_paths -rise_from u1/CK -rise_to y] 0]
puts "arrival [$end data_arrival_time]"
"#,
    );
    let arrival = log
        .lines()
        .find_map(|s| s.strip_prefix("arrival "))
        .unwrap()
        .parse::<f64>()
        .unwrap();
    near(arrival, delay(&result, "aligned"), 1e-15);
}

#[test]
fn launch_sibling_output_and_clock_fanin_cannot_drive_static_sides() {
    let Some(f) = launch_clock_fixture() else {
        return;
    };
    side_input(&f, "qn");
    f.replace("top.v", "wire n;", "wire n,qn;");
    f.replace("top.v", ".Q(n)", ".Q(n),.QN(qn)");
    f.replace(
        "cells.lib",
        "pin(Q)",
        r#"pin(QN) {direction : output; function : "IQN";}
  pin(Q)"#,
    );
    f.replace("cells.sp", "VSS Q\n", "VSS Q QN\nE2 QN VSS VDD Q 1\n");
    f.write(
        "top.spef",
        &(f.read("top.spef")
            + r#"*D_NET qn 1
*CONN
*I u1:QN O
*I u2:B I
*CAP
1 u2:B 1
*RES
1 u1:QN u2:B 20
*END
"#),
    );
    let check = |f: &Fixture, net| {
        f.dump_with_launch("max", "FF D");
        let r = f.check(5);
        assert!(
            first(&r)["reason"]
                .string()
                .contains(&format!("reconvergence on {net}")),
            "{r:?}"
        );
        assert!(matches!(first(&r)["timing_met"], Json::Null));
        assert!(!f.read("out.sdf").contains("IOPATH"));
    };
    check(&f, "qn");

    // The branch at a precedes the buffer driving CK. Neither the launch
    // pin's net nor any data path net is directly connected to B.
    let f = launch_clock_fixture().unwrap();
    side_input(&f, "a");
    f.replace("top.v", "wire n;", "wire n,ck; BUF bufck(.A(a),.Y(ck));");
    f.replace("top.v", ".CK(a)", ".CK(ck)");
    f.replace("top.spef", "u1:CK", "bufck:A");
    f.replace("top.spef", "*P a I", "*P a I\n*I u2:B I");
    f.replace("top.spef", "1 a bufck:A 10", "1 a bufck:A 10\n2 a u2:B 20");
    f.write(
        "top.spef",
        &(f.read("top.spef")
            + r#"*D_NET ck 1
*CONN
*I bufck:Y O
*I u1:CK I
*CAP
1 u1:CK 1
*RES
1 bufck:Y u1:CK 10
*END
"#),
    );
    check(&f, "a");
}

#[test]
fn launch_data_feedback_is_sampled_before_the_edge() {
    let Some(f) = launch_clock_fixture() else {
        return;
    };
    // Q -> u2 -> D is a register feedback loop, not a static side input.
    f.replace("top.v", "input d,", "");
    f.replace("top.v", ".D(d)", ".D(y)");
    let spef = f.read("top.spef");
    f.write("top.spef", spef.split_once("*D_NET d ").unwrap().0);
    f.replace("top.spef", "\nd I\n", "\n");
    f.replace("top.spef", "*P y O", "*P y O\n*I u1:D I");
    f.replace("top.spef", "1 u2:Y y 20", "1 u2:Y y 20\n2 u2:Y u1:D 20");
    f.dump_with_launch("max", "FF D");
    let r = f.check(0);
    assert!(matches!(first(&r)["timing_met"], Json::True));
    assert!(f.read("out.sdf").contains("IOPATH CK Q"));
}

#[test]
fn launch_clock_cannot_also_be_an_independent_aggressor() {
    let Some(f) = launch_clock_fixture() else {
        return;
    };
    // The primed ideal source at CK would clamp a second source on net a.
    f.replace("top.sdc", "period 2", "period 0.6");
    f.write(
        "top.sdc",
        &(f.read("top.sdc")
            + "set_input_transition 0.02 [get_ports a]\nset_propagated_clock [get_clocks v]\n"),
    );
    f.replace("top.spef", "*D_NET a 1", "*D_NET a 5");
    f.replace("top.spef", "1 u1:CK 1", "1 u1:CK 1\n2 u1:CK u2:A 4");
    f.replace("top.spef", "2 u2:A 4", "2 u2:A u1:CK 4");
    f.dump_with_launch("max", "FF D");
    let r = f.check(5);
    assert_eq!(first(&r)["quiet"]["status"].string(), "PASS");
    assert!(matches!(first(&r)["timing_met"], Json::Null));
    assert!(first(&r)["aligned"]["reason"]
        .string()
        .contains("launch clock"));
    assert!(!f.read("out.sdf").contains("IOPATH"));
}
