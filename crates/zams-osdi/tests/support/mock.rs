use std::path::{Path, PathBuf};
use std::process::Command;

pub fn build_dir() -> PathBuf {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("target/osdi-mock-build");
    std::fs::create_dir_all(&root).unwrap();
    // An exclusive directory also works across simultaneous container PID namespaces.
    (0..)
        .find_map(|suffix| {
            let dir = root.join(format!("{}-{suffix}", std::process::id()));
            match std::fs::create_dir(&dir) {
                Ok(()) => Some(dir),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => None,
                Err(e) => panic!("fixture directory: {e}"),
            }
        })
        .unwrap()
}

pub fn gcc(dir: &Path, source: &str, out: &str, flags: &[&str], shared: bool) {
    let mut cmd = Command::new("gcc");
    cmd.env("TMPDIR", dir)
        .args(["-std=c11", "-O2", "-Wall", "-Wextra", "-Werror"]);
    if shared {
        cmd.args(["-shared", "-fPIC"]);
    }
    let status = cmd
        .args(flags)
        .arg(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/osdi_mock")
                .join(source),
        )
        .arg("-lm")
        .arg("-o")
        .arg(if shared {
            dir.join(format!("{out}.osdi"))
        } else {
            dir.join(out)
        })
        .status()
        .unwrap();
    assert!(status.success(), "gcc {source} {flags:?}");
}

pub fn fingerprint(out: super::InstanceEvalOutput<'_>) -> Vec<u64> {
    [
        out.f,
        out.q,
        out.jr,
        out.jq,
        out.lim_rhs_resist,
        out.lim_rhs_react,
    ]
    .into_iter()
    .flatten()
    .map(|v| v.to_bits())
    .chain([
        out.limited as u64,
        out.bound_step.map_or(u64::MAX, f64::to_bits),
    ])
    .collect()
}
