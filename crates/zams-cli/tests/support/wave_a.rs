#![allow(dead_code)]
#[path = "json.rs"]
pub mod json;
#[path = "result.rs"]
pub mod result;
#[path = "test_dir.rs"]
mod test_dir;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};
pub const MAP: &str = r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"a","node":"a"}],"d2a":[{"port":"q","node":"q"}]}}}"#;
pub const OBS: &str = r#""observe":{"rtl":[{"name":"state","path":"state"}]}"#;
pub const CHECK: &str =
    r#""checks":{"setup_hold":[{"name":"edge","data":"q","clock":"a","hold_ps":2}]}"#;
pub fn extended(fields: &str) -> String {
    format!("{},{fields}}}", MAP.strip_suffix('}').unwrap())
}
pub fn installed(binary: &str) -> bool {
    Command::new(binary).arg("-V").output().is_ok()
}
pub struct Bench(pub PathBuf);
impl Bench {
    pub fn new() -> Self {
        let b = Self(test_dir::create("wave-a"));
        b.put("d.sp","Observe\nVdd vdd 0 1\nV1 a 0 PWL(0 0 4p 0 5p 1 11p 1 12p 0)\nR1 q 0 1k\n.tran 1p 20p\n.end\n");
        b.put("dut.sv","`timescale 1ps/1fs\nmodule dut(input wire a,output wire q);wire state;assign state=a;assign q=state;endmodule\n");
        b.put("dut.veryl","module dut (a: input logic, q: output logic,){let state: logic = a; assign q = state;}\n");
        b
    }
    pub fn put(&self, file: &str, s: &str) {
        fs::write(self.0.join(file), s).unwrap()
    }
    pub fn read(&self, file: &str) -> Vec<u8> {
        fs::read(self.0.join(file)).unwrap()
    }
    pub fn run(&self, args: &[&str], code: i32) -> Output {
        let o = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(o.status.code(), Some(code), "{args:?} {o:?}");
        o
    }
    pub fn cosim(&self, map: &str, backend: &str, extra: &[&str], code: i32) -> json::Json {
        self.put("map.json", map);
        let (backend, src) = if backend == "celox-veryl" {
            ("auto", "dut.veryl")
        } else {
            (backend, "dut.sv")
        };
        let args = [
            &[
                "cosim",
                "d.sp",
                src,
                "--top",
                "dut",
                "--connect",
                "map.json",
                "--digital-backend",
                backend,
                "--json",
            ][..],
            extra,
        ]
        .concat();
        let o = self.run(&args, code);
        json::parse(std::str::from_utf8(&o.stdout).unwrap())
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub struct Fixture(pub PathBuf);
impl Fixture {
    pub fn new(deck: &str) -> Self {
        let dir = test_dir::create("wave-a");
        fs::write(dir.join("test.sp"), deck).unwrap();
        Self(dir)
    }
    pub fn run(&self, args: &[&str], exit: i32) -> String {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        if let Some([_, n]) = args.windows(2).find(|pair| pair[0] == "--threads") {
            command.env("RAYON_NUM_THREADS", n);
        }
        let r = command.args(args).current_dir(&self.0).output().unwrap();
        let err = String::from_utf8_lossy(&r.stderr);
        let out = String::from_utf8(r.stdout).unwrap();
        assert_eq!(r.status.code(), Some(exit), "{args:?} {err} {out}");
        assert!(
            !err.contains("osdi[") && !out.contains("osdi["),
            "{args:?} {err} {out}"
        );
        out
    }
    pub fn full_report(&self, args: &[&str]) -> String {
        let name = "full-report.json";
        self.run(&[args, &["-o", name]].concat(), 0);
        let text = fs::read_to_string(self.0.join(name)).unwrap();
        let doc = json::parse(&text);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert!(matches!(doc["truncated"], json::Json::False));
        for point in doc["runs"].array() {
            assert!(matches!(point["table"]["truncated"], json::Json::False));
        }
        result::serial_provenance(&text)
    }

    pub fn deterministic(&self, args: &[&str], exit: i32) -> json::Json {
        let mut baseline = None;
        for n in ["1", "4", "12"] {
            let mut argv = args.to_vec();
            argv.extend(["--threads", n, "--json"]);
            let text = self.run(&argv, exit);
            let doc = json::parse(&text);
            assert_eq!(doc["exit_code"].number(), exit as f64);
            assert_eq!(
                doc["provenance"]["threads"].number(),
                n.parse::<f64>().unwrap()
            );
            // Compare every byte except the worker count in provenance (see docs/contract.md).
            assert_eq!(
                doc["determinism"]["thread_count"].number(),
                n.parse::<f64>().unwrap()
            );
            let text = result::serial_provenance(&text);
            if let Some(first) = &baseline {
                assert_eq!(first, &text, "{argv:?}");
            } else {
                baseline = Some(text)
            }
        }
        json::parse(&baseline.unwrap())
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[cfg(unix)]
pub fn native(body: &str) -> Fixture {
    let f = Fixture::new(body);
    let src = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC"])
        .arg(src)
        .args(["-lm", "-o"])
        .arg(f.0.join("mos.osdi"))
        .status()
        .unwrap()
        .success());
    f
}

/// Hash the original IE rows in their versioned framing. Build identity
/// and result/3 metadata are outside the frozen IE byte contract.
pub fn ie_bytes(output: &[u8]) -> Vec<u8> {
    if !output.starts_with(b"{") {
        return output.to_vec();
    }
    let text = std::str::from_utf8(output).unwrap();
    assert_eq!(json::parse(text)["schema"].string(), "zams.result/3");
    let summary = text
        .split_once(r#""summary":{"#)
        .unwrap()
        .1
        .split_once(r#"},"runs":"#)
        .unwrap()
        .0;
    // Machine output sorts summary keys. The original framing put
    // connect_summary before boundaries and retained each row verbatim.
    let summary = if let Some((rows, counts)) = summary.split_once(r#","connect_summary":"#) {
        format!(r#""connect_summary":{counts},{rows}"#)
    } else {
        summary.to_owned()
    };
    format!("{{\"schema_version\":1,{summary}}}\n").into_bytes()
}
