use std::{fs, path::PathBuf, process::Command};
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
pub mod json;
#[path = "test_dir.rs"]
mod test_dir;
pub struct Case(pub PathBuf);
impl Case {
    pub fn new(deck: &str) -> Self {
        let c = Self(test_dir::create("wave-b"));
        c.write("d.sp", deck);
        c
    }
    pub fn write(&self, file: &str, data: &str) {
        fs::write(self.0.join(file), data).unwrap();
    }
    pub fn run(&self, args: &[&str], status: i32) -> json::Json {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .arg("--json")
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(status), "{args:?} {out:?}");
        let j = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(j["exit_code"].number(), f64::from(status));
        j
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
#[allow(dead_code)]
pub fn rows(report: &json::Json) -> &[json::Json] {
    report["runs"].array()[0]["table"]["rows"].array()
}
