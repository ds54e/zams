#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{path::PathBuf, process::Command};

pub struct Bench(pub PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}
impl Bench {
    pub fn new() -> Self {
        Self(test_dir::create("v0300"))
    }
    pub fn run(&self, args: &[&str], code: i32) -> String {
        let result = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(code), "{args:?}: {result:?}");
        String::from_utf8(result.stdout).unwrap()
    }
    #[allow(dead_code)]
    pub fn write(&self, file: &str, data: &str) {
        std::fs::write(self.0.join(file), data).unwrap();
    }
}
pub fn value(text: &str, name: &str) -> f64 {
    text.split_once(&format!("\"{name}\":"))
        .unwrap_or_else(|| panic!("{name}: {text}"))
        .1
        .split([',', '}'])
        .next()
        .unwrap()
        .parse()
        .unwrap()
}
