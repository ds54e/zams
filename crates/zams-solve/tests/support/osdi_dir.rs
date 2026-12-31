#![allow(dead_code)]
use std::ffi::OsString;
use std::path::PathBuf;

pub fn test_input(name: &str) -> Option<OsString> {
    std::env::var_os(name)
}

pub fn configured_dir() -> Option<PathBuf> {
    select_dir(test_input)
}

pub fn select_dir(mut read: impl FnMut(&str) -> Option<OsString>) -> Option<PathBuf> {
    read("ZAMS_OSDI_DIR")
        .filter(|value| !value.is_empty())
        .map(PathBuf::from)
}

pub fn osdi_dir() -> PathBuf {
    configured_dir()
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi"))
}
