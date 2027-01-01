#![allow(dead_code)]
#[path = "test_dir.rs"]
mod test_dir;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

// SAR deck: d2a `trial[0..2]`, a2d `cmp`, `ready`. Timescale 1ps, stop 48p.
pub const SAR_CIR: &str = include_str!("../cosim/sar.cir");
pub const SAR_SV: &str = include_str!("../cosim/sar.sv");
pub const SAR_MAP: &str = include_str!("../cosim/map.json");

pub struct Bench(pub PathBuf);
impl Bench {
    pub fn new() -> Self {
        let b = Self(test_dir::create("dtl271"));
        b.put("dut.sp", SAR_CIR);
        b.put("dut.sv", SAR_SV);
        b.put("map.json", SAR_MAP);
        b
    }
    pub fn empty() -> Self {
        Self(test_dir::create("dtl271"))
    }
    pub fn put(&self, file: &str, data: impl AsRef<[u8]>) {
        fs::write(self.0.join(file), data).unwrap();
    }
    pub fn bytes(&self, file: &str) -> Vec<u8> {
        fs::read(self.0.join(file)).unwrap()
    }
    pub fn exists(&self, file: &str) -> bool {
        self.0.join(file).exists()
    }
    pub fn cosim(&self, name: &str, extra: &[&str]) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args([
            "cosim",
            "--sync",
            "sv",
            "--connect",
            "map.json",
            "--top",
            "sar",
            "--sv",
            "dut.sv",
            "--netlist",
            "dut.sp",
            "--wave-out",
            &format!("{name}.zwf"),
            "--event-log",
            &format!("{name}.events"),
            "--fst-out",
            &format!("{name}.fst"),
        ]);
        if !extra.contains(&"--digital-backend") {
            cmd.args(["--digital-backend", "icarus"]);
        }
        cmd.args(extra).output().unwrap()
    }
    pub fn cosim_ok(&self, name: &str, extra: &[&str]) -> String {
        let o = self.cosim(name, extra);
        assert!(
            o.status.success(),
            "args={:?} stderr={} stdout={}",
            extra,
            String::from_utf8_lossy(&o.stderr),
            String::from_utf8_lossy(&o.stdout)
        );
        String::from_utf8(o.stdout).unwrap()
    }
    pub fn study(&self, mode: &str, args: &[&str]) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args(["study", mode]);
        cmd.args(args).output().unwrap()
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

// Write a DTL stimulus file. `tick_fs` picks the tick granularity;
// `edges` is a slice of `(tick, port, bits)` triples.
pub fn dtl(tick_fs: u64, edges: &[(u64, &str, &str)]) -> String {
    let mut s = format!("#zams.dtl/1 tick_fs={tick_fs}\n");
    for (t, p, v) in edges {
        s.push_str(&format!("{t} {p} {v}\n"));
    }
    s
}

// Pick the `branch.peer_sha256=` key emitted on stdout.
pub fn peer_sha(stdout: &str) -> Option<&str> {
    stdout
        .lines()
        .find_map(|line| line.strip_prefix("branch.peer_sha256="))
}

// Pick the `branch.t_actual=` key emitted on stdout as a u64.
pub fn t_actual(stdout: &str) -> Option<u64> {
    stdout
        .lines()
        .find_map(|line| line.strip_prefix("branch.t_actual="))
        .and_then(|v| v.parse().ok())
}
