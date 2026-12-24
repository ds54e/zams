#![allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
pub mod json;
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
        let src = if backend == "veryl" {
            "dut.veryl"
        } else {
            "dut.sv"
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
