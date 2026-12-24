#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
pub mod json;
#[path = "test_dir.rs"]
mod test_dir;
use std::{fs, path::PathBuf, process::Command};

pub struct Fixture(pub PathBuf);
impl Fixture {
    pub fn new(deck: &str) -> Self {
        let dir = test_dir::create("variation");
        fs::write(dir.join("test.sp"), deck).unwrap();
        Self(dir)
    }
    pub fn run(&self, args: &[&str], code: i32) -> String {
        let result = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(code), "{args:?} {result:?}");
        String::from_utf8(result.stdout).unwrap()
    }
    pub fn bytes(&self, path: &str) -> Vec<u8> {
        fs::read(self.0.join(path)).unwrap()
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
