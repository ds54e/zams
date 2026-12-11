use std::path::Path;

pub fn library(transient_charge_only: bool) -> &'static Path {
    static PROBES: [std::sync::OnceLock<std::path::PathBuf>; 2] =
        [const { std::sync::OnceLock::new() }; 2];
    PROBES[usize::from(transient_charge_only)].get_or_init(|| {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        std::fs::create_dir_all(root.join("target")).unwrap();
        let so = root.join("target").join(format!(
            "control_probe-{}-{transient_charge_only}.osdi",
            std::process::id()
        ));
        let mut cc = std::process::Command::new("cc");
        if transient_charge_only {
            cc.arg("-DTRANSIENT_CHARGE_ONLY");
        }
        assert!(cc
            .args(["-O2", "-fPIC", "-shared", "-I"])
            .arg(root.join("../zams-osdi/tests/osdi_mock"))
            .arg(root.join("tests/support/control_probe.c"))
            .args(["-lm", "-o"])
            .arg(&so)
            .status()
            .unwrap()
            .success());
        so
    })
}
