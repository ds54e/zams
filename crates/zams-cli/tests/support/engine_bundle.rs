//! Real loadable engines for tests that exercise the native archive CLI.
use super::native;
use std::{
    env, fs,
    path::{Path, PathBuf},
    sync::OnceLock,
};
use zams_cli::pdk_install::Engine;

pub fn license(name: &str) -> &'static str {
    match name {
        "bsim4_ecl.osdi" => "ECL-2.0",
        "bsim3v3.osdi" => "LicenseRef-BSIM3v3",
        "psp103.osdi" => "LicenseRef-Si2-CMC",
        _ => panic!("unexpected model"),
    }
}

pub fn host() -> String {
    if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
        "aarch64-apple-darwin".into()
    } else {
        format!("{}-{}", env::consts::OS, env::consts::ARCH)
    }
}

pub fn populate(dir: &Path) {
    static MODELS: OnceLock<PathBuf> = OnceLock::new();
    let models = MODELS.get_or_init(|| {
        let models = native::build_dir();
        for engine in [Engine::Bsim4, Engine::Psp103, Engine::Bsim3] {
            native::compile(
                &Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/pdk/router_model.c"),
                &models.join(engine.filename()),
                &[
                    "-DMOCK_BATCH",
                    &format!(r#"-DMODEL_NAME="{}""#, engine.descriptor()),
                ],
            );
        }
        models
    });
    for engine in [Engine::Bsim4, Engine::Psp103, Engine::Bsim3] {
        let name = engine.filename();
        fs::copy(models.join(name), dir.join(name)).unwrap();
    }
}
