pub fn geometry_probe(flag: Option<&str>) -> std::path::PathBuf {
    use std::{path::Path, process::Command};
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let lib = std::env::temp_dir().join(format!(
        "geometry_probe-{}-{}.osdi",
        std::process::id(),
        std::thread::current().name().unwrap()
    ));
    let mut cc = Command::new("cc");
    if let Some(flag) = flag {
        cc.arg(flag);
    }
    assert!(cc
        .args(["-fPIC", "-shared", "-I"])
        .arg(root.join("../zams-osdi/tests/osdi_mock"))
        .arg(root.join("tests/support/geometry_probe.c"))
        .arg("-lm")
        .arg("-o")
        .arg(&lib)
        .status()
        .unwrap()
        .success());
    lib
}
