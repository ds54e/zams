use crate::native;
use std::path::Path;

pub fn library(transient_charge_only: bool) -> &'static Path {
    static PROBES: [std::sync::OnceLock<std::path::PathBuf>; 2] =
        [const { std::sync::OnceLock::new() }; 2];
    PROBES[usize::from(transient_charge_only)].get_or_init(|| {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        let so = native::build_dir().join("control_probe.osdi");
        let flags = if transient_charge_only {
            &["-DTRANSIENT_CHARGE_ONLY"][..]
        } else {
            &[]
        };
        native::compile(&root.join("tests/support/control_probe.c"), &so, flags);
        so
    })
}
