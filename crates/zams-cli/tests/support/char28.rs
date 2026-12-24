#[path = "test_dir.rs"]
mod test_dir;
use std::{fs, path::PathBuf, process::Command};

pub struct Case(pub PathBuf);
impl Case {
    pub fn new() -> Self {
        Self(test_dir::create("char28"))
    }
    pub fn command(&self, s: &str) -> Command {
        fs::write(self.0.join("spec.toml"), s).unwrap();
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args([
            "char",
            "--liberty",
            "spec.toml",
            "--out",
            "cell.lib",
            "--format",
            "json",
            "--audit",
        ]);
        cmd
    }
    pub fn run(&self, s: &str, args: &[&str]) -> (String, String) {
        let o = self.command(s).args(args).output().unwrap();
        assert!(
            o.status.success(),
            "{} {}",
            String::from_utf8_lossy(&o.stderr),
            String::from_utf8_lossy(&o.stdout)
        );
        (
            fs::read_to_string(self.0.join("cell.lib")).unwrap(),
            String::from_utf8(o.stdout).unwrap(),
        )
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
