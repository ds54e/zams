//! Exercise the real CLI and independently edit its published bytes.
#![cfg(unix)]
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    collections::BTreeSet,
    env, fs,
    os::unix::fs::PermissionsExt,
    path::PathBuf,
    process::{Command, Output},
};

fn live() -> bool {
    for name in ["sta", "ngspice", "iverilog", "vvp"] {
        if !env::split_paths(&env::var_os("PATH").unwrap_or_default())
            .any(|p| p.join(name).is_file())
        {
            eprintln!("skipping live M42 verification: missing {name}");
            return false;
        }
    }
    true
}

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Bench {
    fn new(cell: &str) -> Self {
        Self::with_grid(cell, "[18,22]", "[14,16]")
    }

    fn with_grid(cell: &str, slews: &str, loads: &str) -> Self {
        let dir = test_dir::create("m42 views");
        let mut deck=String::from("* CMOS\n.model n nmos level=1 vto=0.32 kp=200u tox=5n\n.model p pmos level=1 vto=-0.32 kp=200u tox=5n\n");
        let mut nand = |id: &str, a: &str, b: &str, y: &str| {
            deck += &format!(
                "mn{id}1 {y} {a} z{id} 0 n w=2u l=0.1u
mn{id}2 z{id} {b} 0 0 n w=2u l=0.1u
mp{id}1 {y} {a} vdd vdd p w=1u l=0.1u
mp{id}2 {y} {b} vdd vdd p w=1u l=0.1u
cz{id} z{id} 0 1f\n"
            )
        };
        match cell {
            "INV" => deck += "mn y a 0 0 n w=1u l=0.1u\nmp y a vdd vdd p w=1u l=0.1u\n",
            "NAND2" => nand("a", "a", "b", "y"),
            "AOI21" | "OAI21" => {
                // Dual gates with three same-polarity conditions on c.
                let (x, y, low, high) = if cell == "AOI21" {
                    ("n", "p", "0", "vdd")
                } else {
                    ("p", "n", "vdd", "0")
                };
                deck += &format!(
                    "m1 y a z {low} {x} w=2u l=0.1u
m2 z b {low} {low} {x} w=2u l=0.1u
m3 y c {low} {low} {x} w=1u l=0.1u
m4 w a {high} {high} {y} w=2u l=0.1u
m5 w b {high} {high} {y} w=2u l=0.1u
m6 y c w {high} {y} w=2u l=0.1u
cz z 0 1f
cw w 0 1f\n"
                );
            }
            "XOR2" => {
                nand("a", "a", "b", "n1");
                nand("b", "a", "n1", "n2");
                nand("c", "n1", "b", "n3");
                nand("d", "n2", "n3", "y");
                deck += "c1 n1 0 3f\nc2 n2 0 3f\nc3 n3 0 3f\n";
            }
            _ => unreachable!(),
        }
        fs::write(dir.join("cell.sp"), deck + ".end\n").unwrap();
        fs::write(
            dir.join("cell.toml"),
            format!(
                r#"cell="{cell}"
netlist="cell.sp"
slews_ps={slews}
loads_ff={loads}
max_step_ps=0.25
settle_ps={}
"#,
                if cell == "INV" { 180 } else { 350 }
            ),
        )
        .unwrap();
        Self(dir)
    }
    fn command(&self, threads: &str) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args([
            "char",
            "--verify-views",
            "cell.toml",
            "--threads",
            threads,
            "--views",
            "views",
            "--out",
            "report.json",
            "--json",
        ]);
        cmd
    }
    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join(file)).unwrap()
    }
    fn pass(&self, threads: &str) -> String {
        let o = self.command(threads).output().unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        assert!(
            o.stderr.is_empty(),
            "{}",
            String::from_utf8_lossy(&o.stderr)
        );
        let result = self.read("report.json");
        assert_eq!(json::parse(&result)["status"].string(), "PASS");
        assert!(matches!(
            json::parse(&result)["timing_met"],
            json::Json::True
        ));
        result
    }
    fn fails(&self, out: Output, status: &str) -> String {
        assert!(!out.status.success());
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(report["status"].string(), "ERROR");
        assert_eq!(out.status.code(), Some(3));
        assert_eq!(report["exit_code"].number(), 3.);
        assert_eq!(report["summary"]["ccs"].string(), "ERROR");
        let message = report["summary"]["error"].string();
        assert_eq!(
            report["diagnostics"].array()[0]["message"].string(),
            message
        );
        // Missing validators are distinguishable from tools that actually ran.
        let missing = message.contains("os error 2") || message.contains("os error 13");
        assert_eq!(missing, status == "INCONCLUSIVE", "{message}");
        message.to_owned()
    }
}

#[test]
fn ccs_only_perturbation_moves_ccs_ceff_but_not_dmp() {
    if !live() {
        return;
    }
    let b = Bench::with_grid("INV", "[18,22]", "[10,14,16]");
    let report = json::parse(&b.pass("8"));
    assert_eq!(report["ccs_rail"].string(), "nominal");
    assert_eq!(report["pi"]["probes"].array().len(), 4);
    let lumped = report["lumped"]["probes"].array();
    assert_eq!(lumped.len(), 4);
    for (pi, lump) in report["pi"]["probes"].array().iter().zip(lumped) {
        assert_eq!(pi["key"].string(), lump["key"].string());
        assert!(pi["r_ohm"].number() >= 200.);
        let far = pi["far_ff"].number();
        let total = far + pi["near_ff"].number();
        assert!((0.14..=0.26).contains(&(far / total)));
        // Shielding reduces the driver delay at the same total capacitance.
        assert!(pi["dmp_ps"].number() < lump["dmp_ps"].number() - 0.01);
        assert!((pi["base_ps"].number() / pi["spice_ps"].number() - 1.).abs() <= 0.01);
        assert_eq!(pi["ccs"].string(), "CONSUMED");
        assert!((pi["current_edit_ps"].number() / pi["base_ps"].number() - 0.9).abs() < 0.002);
        assert_eq!(pi["dmp_ps"].number(), pi["dmp_current_edit_ps"].number());
        assert!(pi["dmp_table_edit_ps"].number() > pi["dmp_ps"].number());
        assert_eq!(lump["ccs"].string(), "FALLBACK_NLDM");
        assert_eq!(lump["base_ps"].number(), lump["current_edit_ps"].number());
    }
}

#[test]
fn external_opensta_ccs_receiver_310() {
    if !live() {
        return;
    }
    let b = Bench::new("INV");
    let out = b
        .command("4")
        .arg("--strict-external-check")
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stdout)
    );
    let prior = b.read("report.json");
    let report = json::parse(&prior);
    let rx = &report["ccs_receiver"];
    assert_eq!(rx["opensta"].string(), "3.1.0");
    assert_eq!(rx["pin"].string(), "u_rx/a");
    let pin = rx["pin_ff"].number();
    let wire = rx["near_ff"].number() + rx["far_ff"].number();
    assert!(rx["r_ohm"].number() > 0. && pin / (wire + pin) >= 0.3);
    assert_eq!(rx["edit_pct"].number(), 20.);
    assert_eq!(rx["noise_floor_ps"].number(), 0.0001);
    assert_eq!(rx["view_spice"]["samples"].number(), 16.);
    let baseline = rx["baseline"].array();
    assert_eq!(baseline.len(), 6);
    for row in baseline {
        let delay = row["delay_error_pct"].number();
        let slew = row["slew_error_pct"].number();
        assert!(delay <= 1. && slew <= 2.);
        let ccs = &row["ccs_ceff_ps"];
        for (field, error) in [("delay", delay), ("slew", slew)] {
            let reference = row["spice_ps"][field].number();
            let actual = 100. * (ccs[field].number() / reference - 1.).abs();
            assert!((actual - error).abs() < 1e-10);
        }
        if row["pin"].string() == "u_drv/y" {
            let ratio = row["current_edit_ps"]["delay"].number() / ccs["delay"].number();
            assert!((0.85..0.95).contains(&ratio));
        }
        println!(
            "{} {} CCS delay {:.4} ps slew {:.4} ps, SPICE error {:.5}% / {:.5}%",
            row["edge"].string(),
            row["pin"].string(),
            ccs["delay"].number(),
            ccs["slew"].number(),
            delay,
            slew
        );
    }
    let status = rx["status"].string();
    let edits = rx["perturbations"].array();
    assert_eq!(edits.len(), 4);
    for (row, name) in edits.iter().zip([
        "receiver_capacitance1_rise",
        "receiver_capacitance1_fall",
        "receiver_capacitance2_rise",
        "receiver_capacitance2_fall",
    ]) {
        assert_eq!(row["table"].string(), name);
        assert!(row["cap_error_pct"].number() <= 2.);
        let moved = &row["receiver_edit_ps"];
        let dmp = &row["dmp_receiver_edit_ps"];
        println!(
            "{name} +20% receiver_edit_ps (delay/slew) {:+.4}/{:+.4} ps, DMP {:.4}/{:.4} ps, direct SPICE {:.6} fF",
            moved["delay"].number(), moved["slew"].number(), dmp["delay"].number(), dmp["slew"].number(), row["spice_ff"].number()
        );
        for field in ["delay", "slew"] {
            assert_eq!(dmp[field].number(), 0.);
            match status {
                "CONSUMED" => assert!(moved[field].number() > 0.001),
                "NOT_CONSUMED" => assert_eq!(moved[field].number(), 0.),
                _ => panic!("invalid receiver verdict {status}"),
            }
        }
    }
    println!(
        "OpenSTA 3.1.0 CCS receiver {status}, {:.3}% receiver load",
        100. * pin / (wire + pin)
    );

    // Seed a serialized receiver-only fault. The driver timing and
    // scalar pin capacitance checks cannot catch this on a fallback.
    let file = b.0.join("views/cell-100.lib");
    let mut lib = fs::read_to_string(&file).unwrap();
    let field = "receiver_capacitance2_fall (delay) { values (\"";
    let start = lib.find(field).unwrap() + field.len();
    let end = start + lib[start..].find(',').unwrap();
    let value = lib[start..end].parse::<f64>().unwrap();
    lib.replace_range(start..end, &format!("{:.14e}", value * 1.2));
    fs::write(file, lib).unwrap();
    let error = b.fails(b.command("4").output().unwrap(), "FAIL");
    assert!(
        error.contains("receiver_capacitance2_fall SPICE mismatch"),
        "{error}"
    );
    assert_eq!(prior, b.read("report.json"));
}

#[test]
fn external_receiver_strict_version_fails_closed() {
    let b = Bench::new("INV");
    fs::write(b.0.join("report.json"), "prior").unwrap();
    let strict = || {
        b.command("1")
            .arg("--strict-external-check")
            .env("PATH", &b.0)
            .output()
            .unwrap()
    };
    b.fails(strict(), "INCONCLUSIVE");
    let shim = b.0.join("sta");
    fs::write(&shim, "#!/bin/sh\necho 3.0.0\n").unwrap();
    fs::set_permissions(&shim, fs::Permissions::from_mode(0o755)).unwrap();
    let wrong = strict();
    let json = json::parse(std::str::from_utf8(&wrong.stdout).unwrap());
    assert_eq!(json["summary"]["ccs"].string(), "ERROR");
    assert!(b.fails(wrong, "FAIL").contains("required OpenSTA 3.1.0"));
    assert_eq!(b.read("report.json"), "prior");
    assert!(!b.0.join("views").exists());
}

#[test]
fn xor2_ccs_tail_at_15ps_18ff() {
    if !live() {
        return;
    }
    let b = Bench::with_grid("XOR2", "[15,20,25]", "[12,15,18]");
    let report = json::parse(&b.pass("8"));
    assert_eq!(report["ccs"].string(), "CONSUMED");
    assert_eq!(report["pi"]["probes"].array().len(), 4 * 2 * 4);
    assert!(report["measurements"]
        .array()
        .iter()
        .any(|row| row["key"].string()
            == "XOR2/a/!b/fall/15.000000000ps/18.000000000fF/1.000000000V"));
}

#[test]
fn opensta_arcs_within_1pct_of_ngspice() {
    if !live() {
        return;
    }
    for (cell, arcs) in [
        ("INV", &["a/"][..]),
        ("NAND2", &["a/b", "b/a"][..]),
        ("XOR2", &["a/!b", "a/b", "b/!a", "b/a"][..]),
        (
            "AOI21",
            &["a/b & !c", "b/a & !c", "c/!a & !b", "c/a & !b", "c/!a & b"][..],
        ),
        (
            "OAI21",
            &["a/!b & c", "b/!a & c", "c/a & !b", "c/!a & b", "c/a & b"][..],
        ),
    ] {
        let b = Bench::new(cell);
        let report = json::parse(&b.pass("8"));
        assert_eq!(report["pi"]["ccs"].string(), "CONSUMED");
        assert_eq!(report["pi"]["probes"].array().len(), arcs.len() * 2);
        let mut keys = BTreeSet::new();
        for row in report["measurements"].array() {
            assert!(keys.insert(row["key"].string()));
            for quantity in ["delay_ps", "slew_ps"] {
                let reference = row["spice"][quantity].number();
                assert!((row["lib"][quantity].number() / reference - 1.).abs() <= 0.01);
            }
        }
        for pin in report["pin_cap"].array() {
            assert_eq!(pin["sv"].string(), "N/A");
        }
        assert_eq!(keys.len(), arcs.len() * 2 * 5 * 3);
        for &arc in arcs {
            for edge in ["rise", "fall"] {
                for (slew, load) in [(18, 14), (18, 16), (22, 14), (22, 16), (20, 15)] {
                    for v in [1., 0.95, 0.9] {
                        let key = format!(
                            "{cell}/{arc}/{edge}/{slew}.000000000ps/{load}.000000000fF/{v:.9}V"
                        );
                        assert!(keys.contains(key.as_str()), "{key}");
                    }
                }
            }
        }
    }
}

// Change one scalar in one serialized file. SV arguments end with delay and
// slew in ps. Liberty stores the corresponding table rows in ns.
fn seed(text: &str, sv: bool, kind: &str, index: usize, droop: bool) -> String {
    let mut result = text.to_owned();
    let (begin, end) = if sv {
        let line = text
            .lines()
            .filter(|l| l.trim_start().starts_with("point("))
            .nth(index)
            .unwrap();
        let end = if kind == "delay" {
            line.rfind(", ").unwrap()
        } else {
            line.find(");").unwrap()
        };
        let begin = line[..end].rfind(", ").unwrap() + 2;
        let offset = text.find(line).unwrap();
        (offset + begin, offset + end)
    } else if kind == "cap" {
        let prefix = "      capacitance : ";
        let start = text.find(prefix).unwrap() + prefix.len();
        (start, start + text[start..].find(';').unwrap())
    } else {
        let edge = if index < 4 { "rise" } else { "fall" };
        let name = if kind == "delay" {
            format!("cell_{edge}")
        } else {
            format!("{edge}_transition")
        };
        let prefix = format!("{name} (delay) {{ values (");
        let offset = text.find(&prefix).unwrap() + prefix.len();
        let row = text[offset..]
            .split('"')
            .nth(1 + 2 * ((index % 4) / 2))
            .unwrap();
        let token = row.split(", ").nth(index % 2).unwrap();
        let start = offset + text[offset..].find(token).unwrap();
        (start, start + token.len())
    };
    let value = text[begin..end].parse::<f64>().unwrap();
    let tolerance = if droop {
        if sv {
            0.1
        } else {
            0.0001
        }
    } else if kind == "cap" {
        0.02 * value
    } else {
        0.01 * value
    };
    result.replace_range(begin..end, &format!("{:.16e}", value + 1.5 * tolerance));
    result
}

#[test]
fn twenty_seeded_mismatches_all_caught() {
    if !live() {
        return;
    }
    let b = Bench::new("INV");
    let clean = b.pass("1");
    fs::rename(b.0.join("views"), b.0.join("original")).unwrap();
    assert_eq!(clean, b.pass("8"));
    let mut caught = 0;
    for group in ["pin", "delay", "slew", "droop"] {
        for j in 0..5 {
            let sv = if group == "pin" { j >= 3 } else { j % 2 == 1 };
            let droop = group == "droop";
            let rail = if droop {
                [95, 90][j % 2]
            } else if group == "pin" {
                [100, 95, 90, 100, 100][j]
            } else {
                100
            };
            let file = b.0.join(format!(
                "views/cell-{rail}.{}",
                if sv { "sv" } else { "lib" }
            ));
            let original = fs::read_to_string(&file).unwrap();
            let vdd = rail as f64 / 100.;
            let (edit, expected) = if group == "pin" {
                match j {
                    // The isolated output must settle within 1 microvolt of
                    // each truth-table rail. Seed the high and low levels.
                    3 | 4 => {
                        let expr = if j == 3 {
                            "vdd-1.5e-6 : 0.0"
                        } else {
                            "vdd : 1.5e-6"
                        };
                        (
                            original.replacen("vdd : 0.0", expr, 1),
                            format!("pin.function sv INV/y/{vdd:.9}V mask {}", j - 3),
                        )
                    }
                    _ => (
                        seed(&original, false, "cap", 0, false),
                        format!("pin.cap spice/lib INV/a/{vdd:.9}V"),
                    ),
                }
            } else {
                let kind = if droop {
                    ["delay", "slew", "slew", "delay", "delay"][j]
                } else {
                    group
                };
                let id = if droop {
                    format!("droop.{kind}")
                } else {
                    kind.to_owned()
                };
                let pair = if sv { "spice/sv" } else { "spice/lib" };
                let edge = if j < 4 { "rise" } else { "fall" };
                let slew = [18, 18, 22, 22, 18][j];
                let load = [14, 16][j % 2];
                (
                    seed(&original, sv, kind, j, droop),
                    format!(
                        "{id} {pair} INV/a//{edge}/{slew}.000000000ps/{load}.000000000fF/{vdd:.9}V"
                    ),
                )
            };
            assert_ne!(edit, original);
            fs::write(&file, edit).unwrap();
            let error = b.fails(b.command("8").output().unwrap(), "FAIL");
            assert!(error.contains(&expected), "{expected} missing in {error}");
            assert_eq!(clean, b.read("report.json"));
            fs::write(file, original).unwrap();
            caught += 1;
        }
    }
    assert_eq!(caught, 20);

    // Categorical checks have no numerical tolerance.
    let path = b.0.join("views/cell-100.sv");
    let sv = fs::read_to_string(&path).unwrap();
    for (replacement, id) in [
        ("input wire wrong,", "pin.name"),
        ("output wire a,", "pin.direction"),
    ] {
        fs::write(&path, sv.replace("input wire a,", replacement)).unwrap();
        let err = b.fails(b.command("8").output().unwrap(), "FAIL");
        assert!(
            err.contains(&format!("{id} sv INV/a/1.000000000V")),
            "{err}"
        );
    }
}

#[test]
fn droop_lib_swap_is_caught() {
    if !live() {
        return;
    }
    let b = Bench::new("INV");
    let clean = b.pass("8");
    fs::copy(
        b.0.join("views/cell-100.lib"),
        b.0.join("views/cell-90.lib"),
    )
    .unwrap();
    let error = b.fails(b.command("1").output().unwrap(), "FAIL");
    for id in ["droop.delay", "droop.slew"] {
        assert!(
            error.contains(&format!(
                "{id} spice/lib INV/a//rise/18.000000000ps/14.000000000fF/0.900000000V"
            )),
            "{error}"
        );
    }
    assert!(!error.contains("/1.000000000V"));
    assert_eq!(clean, b.read("report.json"));
}

#[test]
fn missing_or_lying_tools_never_pass() {
    let b = Bench::new("INV");
    fs::write(b.0.join("report.json"), "prior").unwrap();
    let missing = b.command("1").env("PATH", &b.0).output().unwrap();
    b.fails(missing, "INCONCLUSIVE");
    assert_eq!(b.read("report.json"), "prior");
    if !live() {
        return;
    }
    let prior = b.pass("8");
    let real = env::split_paths(&env::var_os("PATH").unwrap())
        .map(|p| p.join("sta"))
        .find(|p| p.is_file())
        .unwrap();
    let shim = b.0.join("sta");
    // Mutate otherwise valid output, so that rejecting a missing banner or
    // missing completion marker alone cannot satisfy these cases.
    for (script, expected) in [
        (
            "echo 'Warning: suspect' >&2; exec \"$real\" \"$@\"",
            "sta rejected",
        ),
        ("exit 0", "sta rejected"),
        (
            "\"$real\" \"$@\" | sed '/ u0\\/y (INV)/s/[^ ]\\{1,\\}/NaN/'",
            "sta rejected",
        ),
        (
            "\"$real\" \"$@\" | sed '/ u0\\/y (INV)/d'",
            "missing STA timing",
        ),
    ] {
        fs::write(&shim, format!("#!/bin/sh\n{script}\n")).unwrap();
        fs::set_permissions(&shim, fs::Permissions::from_mode(0o755)).unwrap();
        let path = env::join_paths(
            std::iter::once(b.0.clone()).chain(env::split_paths(&env::var_os("PATH").unwrap())),
        )
        .unwrap();
        let out = b
            .command("8")
            .env("PATH", path)
            .env("real", &real)
            .output()
            .unwrap();
        let error = b.fails(out, "FAIL");
        assert!(error.contains(expected), "{expected} missing in {error}");
        assert_eq!(prior, b.read("report.json"));
    }
}
