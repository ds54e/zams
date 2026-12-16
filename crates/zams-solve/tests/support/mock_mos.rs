use std::{
    path::{Path, PathBuf},
    process::Command,
    sync::{
        atomic::{AtomicUsize, Ordering},
        OnceLock,
    },
};

pub fn mock_mos() -> &'static Path {
    static DSO: OnceLock<PathBuf> = OnceLock::new();
    DSO.get_or_init(|| compile_mock("mos4"))
}

pub fn compile_mock(model: &str) -> PathBuf {
    // Parallel tests may load the same model while another linker is running.
    static BUILD_ID: AtomicUsize = AtomicUsize::new(0);
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let target = root.join("target");
    std::fs::create_dir_all(&target).unwrap();
    let build = BUILD_ID.fetch_add(1, Ordering::Relaxed);
    let output = target.join(format!("mock_{model}-{}-{build}.osdi", std::process::id()));
    let mut cc = Command::new("cc");
    let source = match model {
        "tnom" => root.join("tests/support/mock_tnom.c"),
        "quadratic" => root.join("tests/support/mock_quadratic.c"),
        "series2" | "series7" | "series9" => {
            cc.arg(format!("-DINTERIOR={}", &model["series".len()..]));
            root.join("tests/support/mock_series.c")
        }
        _ => root.join(format!("../zams-osdi/tests/osdi_mock/mock_{model}.c")),
    };
    assert!(cc
        .args(["-O2", "-fPIC", "-shared"])
        .arg(source)
        .arg("-lm")
        .arg("-o")
        .arg(&output)
        .status()
        .unwrap()
        .success());
    output
}
