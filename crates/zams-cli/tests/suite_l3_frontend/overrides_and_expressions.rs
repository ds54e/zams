//! Exercise option consumption through the public CLI and check solved values.
use std::{fs, path::PathBuf, process::Command};

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        Self(crate::test_dir::create("frontend"))
    }

    fn write(&self, name: &str, body: &str) {
        fs::write(self.0.join(name), body).unwrap();
    }

    fn run(&self, args: &[&str], code: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        let text = format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(out.status.code(), Some(code), "{args:?} {text}");
        text
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

const DIVIDER: &str = "divider with a temperature sweep
.param rs=1k code=0
v1 in 0 1
r1 in out {rs+code} tc1=10m
r2 out 0 1k";

#[test]
fn scalar_temperature_consumes_only_the_dc_temperature_axis() {
    let c = Case::new();
    for axis in [
        "temp 0 50 25",
        "temp list 10 20",
        "v1 1 1 1 temp 0 50 25",
        "temp 0 50 25 v1 1 1 1",
    ] {
        c.write("d.sp", &format!("{DIVIDER}\n.dc {axis}\n.end"));
        for (t, expected) in [("125", 1. / 2.98), ("-40", 1. / 1.33)] {
            let run = |n| {
                c.run(
                    &[
                        "dc",
                        "d.sp",
                        "--temp",
                        t,
                        "--probe",
                        "v(out)",
                        "--threads",
                        n,
                    ],
                    0,
                )
            };
            let out = run("1");
            assert_eq!(out, run("4"));
            let rows: Vec<_> = out
                .lines()
                .skip(1)
                .take_while(|line| line.contains(','))
                .collect();
            assert_eq!(rows.len(), 1, "{out}");
            let value: f64 = rows[0].rsplit(',').next().unwrap().parse().unwrap();
            assert!((value - expected).abs() < 1e-12, "{out}");
        }
    }
    c.write("d.sp", &format!("{DIVIDER}\n.dc temp 0 50 25\n.end"));
    assert!(c
        .run(&["dc", "d.sp", "--temp", "125,150", "--probe", "v(out)"], 3)
        .contains("duplicate sweep axis temp"));

    c.write("d.sp", &format!("{DIVIDER}\n.include sweep.inc\n.end"));
    c.write("sweep.inc", ".dc v1 0 2 1 temp 0 50 25");
    let out = c.run(&["dc", "d.sp", "--temp", "27", "--probe", "v(out)"], 0);
    assert!(out.contains("\n0,0\n1,0.5\n2,1\n"), "{out}");
}

#[test]
fn center_and_trim_grade_the_requested_temperature_corners() {
    let c = Case::new();
    c.write("d.sp", &format!("{DIVIDER}\n.dc temp 0 50 25\n.end"));
    c.write("t.json", r#"{"deck":"d.sp","analysis":"dc","corners":[{"name":"cold","temp_c":-40},{"name":"tt","temp_c":27},{"name":"hot","temp_c":125}],"specs":[{"metric":"v(out)","min":0.42,"max":0.58}]}"#);
    c.write("center.json",r#"{"schema":"zams.center/1","design_axes":["rs"],"initial":[1000],"bounds":[[900,1100]],"grid_step":[0],"radius":0.25,"radius_min":0.001,"max_steps":16,"max_evals":512,"surfaces":[{"spec_name":"deck:t.json","surface_id":0,"beta":0,"gradient":[0]}]}"#);
    let center = c.run(&["study", "center", "center.json"], 1);
    assert!(center.contains("SPECS_NOT_MET"), "{center}");
    c.write("d.sp", &format!("{DIVIDER}\n.dc temp 50 50 1\n.end"));
    c.write("trim.json",r#"{"deck":"d.sp","analysis":"dc","probe":"v(out)","code_param":"code","code_min":0,"code_max":2,"target":0.45,"tol":0.02,"search":"exhaustive","corners":[{"name":"cold","temp_c":-40},{"name":"hot","temp_c":125}]}"#);
    let trim = c.run(&["study", "trim", "trim.json"], 1);
    assert!(trim.contains("0.751") && trim.contains("0.335"), "{trim}");
}

#[test]
fn emir_uses_the_entire_annotated_layer_for_limit_selection() {
    let c = Case::new();
    c.write(
        "wire.sp",
        "one wire with 1.5 mA\nVpad vdd 0 1\nI1 load 0 1.5m\n.tran 1n 10n\n.end",
    );
    let loose = "avg = \"1 mA/um\"\nrms = \"2 mA/um\"\npeak = \"5 mA/um\"";
    for layer in ["M1_thin", "M1-thin", "M1.thin"] {
        c.write("both.toml",&format!("[M1]\n{loose}\n[{layer}]\navg = \"0.1 mA/um\"\nrms = \"0.2 mA/um\"\npeak = \"0.5 mA/um\""));
        c.write("thin.toml", &format!("[{layer}]\n{loose}"));
        for prefix in ["layer=", "$layer=", "$ layer=", "// layer="] {
            let path = if prefix.starts_with("//") {
                c.write("wire.spef",&format!("*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET vdd 0\n*RES\n1 vdd load 10 W=2u L=40u {prefix}{layer}\n*END\n"));
                "wire.spef"
            } else {
                c.write(
                    "wire.dspf",
                    &format!(
                        "*|DSPF 1.3\n*|NET vdd 0\nR1 vdd load 10 W=2u L=40u {prefix}{layer}\n"
                    ),
                );
                "wire.dspf"
            };
            for (file, code, status) in [("both.toml", 1, "FAIL"), ("thin.toml", 0, "PASS")] {
                let out = c.run(
                    &[
                        "emir",
                        "wire.sp",
                        "--parasitics",
                        path,
                        "--pad",
                        "vdd",
                        "--limits",
                        file,
                    ],
                    code,
                );
                assert!(
                    out.contains(&format!(r#""layer":"{layer}""#))
                        && out.contains(&format!(r#""status":"{status}""#)),
                    "{out}"
                );
            }
        }
    }
}
