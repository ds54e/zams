#[path = "test_dir.rs"]
mod test_dir;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};
pub struct Bench(pub PathBuf);
impl Bench {
    pub fn new() -> Self {
        Self(test_dir::create("ckp4"))
    }
    pub fn put(&self, file: &str, data: impl AsRef<[u8]>) {
        fs::write(self.0.join(file), data).unwrap();
    }
    pub fn bytes(&self, file: &str) -> Vec<u8> {
        fs::read(self.0.join(file)).unwrap()
    }
    pub fn run(&self, name: &str, extra: &[&str]) -> Output {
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
        if self.0.join("dut.sp").exists() {
            cmd.args(["--netlist", "dut.sp"]);
        }
        cmd.args(extra).output().unwrap()
    }
    pub fn ok(&self, name: &str, extra: &[&str]) -> String {
        let o = self.run(name, extra);
        assert!(
            o.status.success(),
            "{:?}: {}",
            extra,
            String::from_utf8_lossy(&o.stderr)
        );
        String::from_utf8(o.stdout).unwrap()
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
