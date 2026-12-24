#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
pub mod json;
#[path = "test_dir.rs"]
mod test_dir;
use std::{fs, path::PathBuf, process::Command};

pub struct Case(pub PathBuf);
impl Case {
    pub fn new(deck: &str) -> Self {
        let path = test_dir::create("wave-b");
        fs::write(path.join("test.sp"), deck).unwrap();
        Self(path)
    }
    pub fn cli(&self, args: &[&str], exit: i32) -> String {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(exit), "{output:?}");
        String::from_utf8(output.stdout).unwrap()
    }
    pub fn report(&self, args: &[&str], exit: i32) -> json::Json {
        let mut cmd = args.to_vec();
        cmd.extend(["--netlist", "test.sp", "--json"]);
        let text = self.cli(&cmd, exit);
        let report = json::parse(&text);
        assert_eq!(report["schema"].string(), "zams.result/2");
        assert_eq!(report["exit_code"].number(), exit as f64);
        report
    }
    pub fn identical(&self, args: &[&str], exit: i32) -> json::Json {
        let [one, four, twelve] = ["1", "4", "12"].map(|workers| {
            let mut cmd = args.to_vec();
            cmd.extend(["--netlist", "test.sp", "--json", "--threads", workers]);
            self.cli(&cmd, exit)
                .replacen(&format!(r#""threads":{workers}"#), r#""threads":1"#, 1)
        });
        assert_eq!(one, four);
        assert_eq!(one, twelve);
        json::parse(&one)
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
