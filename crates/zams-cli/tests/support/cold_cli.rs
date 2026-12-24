//! A private working directory and empty data roots for each black-box test.
#[path = "analysis_command.rs"]
mod analysis_command;
mod test_dir;
use std::{
    env, fs,
    path::PathBuf,
    process::{Command, Output},
};

pub struct Bench(pub PathBuf);

impl Bench {
    pub fn new() -> Self {
        let root = test_dir::create("cold-zams");
        for dir in ["home", "data", "cache", "config"] {
            fs::create_dir(root.join(dir)).unwrap();
        }
        Self(root)
    }

    pub fn command(&self, args: &[&str]) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .args(analysis_command::args(args[0]))
            .args(&args[1..])
            .env_clear();
        // Retain tool discovery and Windows runtime paths only.
        for key in ["PATH", "SystemRoot", "PATHEXT", "TEMP", "TMP"] {
            if let Some(value) = env::var_os(key) {
                cmd.env(key, value);
            }
        }
        cmd.env("HOME", self.0.join("home"))
            .env("XDG_DATA_HOME", self.0.join("data"))
            .env("XDG_CACHE_HOME", self.0.join("cache"))
            .env("XDG_CONFIG_HOME", self.0.join("config"));
        cmd
    }

    pub fn run(&self, args: &[&str], ok: bool) -> Output {
        let out = self.command(args).output().unwrap();
        assert_eq!(out.status.success(), ok, "{args:?}: {out:?}");
        out
    }

    pub fn ok(&self, args: &[&str]) -> String {
        String::from_utf8(self.run(args, true).stdout).unwrap()
    }

    pub fn error(&self, args: &[&str]) -> String {
        String::from_utf8(self.run(args, false).stderr).unwrap()
    }

    pub fn deck(&self, body: &str) {
        fs::write(self.0.join("case.sp"), format!("fixture\n{body}\n.end\n")).unwrap();
    }

    pub fn text(&self, file: &str) -> String {
        fs::read_to_string(self.0.join(file)).unwrap()
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
