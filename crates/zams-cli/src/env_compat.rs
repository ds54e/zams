//! CLI configuration names in lookup order. Empty values fall through.
pub use crate::paths::{setting, ZamsPaths};
use crate::pdk_install::ModelStore;
use std::{
    env,
    ffi::OsString,
    path::{Path, PathBuf},
};

pub(crate) const PREFIX: &str = "ZAMS_";

// Exact suffixes from the startup manifest, including named TEST_* and
// REQUIRE_* harness settings. Retired solver overrides are excluded.
pub(crate) const STARTUP_ALLOWLIST: &[&str] = &[
    // class_a_locator
    "CACHE_DIR",
    "DIGITAL_BIN",
    "OPENVAF_BIN",
    "OSDI_DIR",
    "SKY130_MODELS",
    // class_b_passthrough
    "BIN",
    "BUILD_SHA",
    "CELOX_RUNNER",
    "DEST",
    "ENTRY",
    "FST_INSPECT",
    "GIT_DIRTY", // Cargo forwards build metadata to run/test. Never read it at runtime.
    "INSTALL_DIR",
    "REFERENCE_HOST_TIMEOUT",
    "REQUIRE_B01_PROFILE",
    "REQUIRE_CELOX",
    "REQUIRE_FSTAPI",
    "REQUIRE_FST_ORACLE",
    "REQUIRE_NGSPICE",
    "REQUIRE_OPENSTA",
    "REQUIRE_OSDI",
    "REQUIRE_PDK_BUNDLES",
    "REQUIRE_STA",
    "REQUIRE_VALGRIND",
    "REQUIRE_VERILATOR",
    "REQUIRE_VERYL",
    "REQUIRE_XEZIM",
    "TEST_CLI",
    "TEST_OBJCACHE",
    "TEST_OBJECTS",
    "TIER3_DIR",
    "VPI_MUTE_STDOUT",
    "VPI_SOCK",
    "VPI_STDOUT_FD",
    "ZIP",
    "ZLIB_INCLUDE",
];

/// Inspect names only. Do not copy environment values into diagnostics.
pub(crate) fn validate_startup(names: impl IntoIterator<Item = OsString>) -> crate::Result<()> {
    for name in names {
        if let Some(suffix) = name.as_encoded_bytes().strip_prefix(PREFIX.as_bytes()) {
            if !STARTUP_ALLOWLIST
                .iter()
                .any(|allowed| suffix == allowed.as_bytes())
            {
                return Err(
                    crate::Exit::Usage.error(format!("unsupported environment variable {name:?}"))
                );
            }
        }
    }
    Ok(())
}

/// Reject malformed arguments before either binary can act on a partial command.
pub fn arguments() -> Result<Vec<String>, String> {
    // Even commands that only hit an in-memory cache must reject relative
    // Zams paths before dispatching or starting a child.
    ZamsPaths::from_env()?;
    env::args_os()
        .skip(1)
        .map(|arg| {
            let value = arg
                .into_string()
                .map_err(|_| "arguments must be valid UTF-8")?;
            if value.trim().is_empty() {
                return Err("empty argument".into());
            }
            Ok(value)
        })
        .collect()
}

/// File probes and canonicalization need the native suffix before Command runs.
/// Keep explicit extensions (including .exe and custom launchers) intact.
pub fn executable_path(path: impl Into<PathBuf>) -> PathBuf {
    let mut path = path.into();
    if path.extension().is_none() && !env::consts::EXE_EXTENSION.is_empty() {
        path.set_extension(env::consts::EXE_EXTENSION);
    }
    path
}

pub fn bundled_ngspice(bundle: &Path) -> PathBuf {
    executable_path(bundle.join("local").join("bin").join("ngspice"))
}

/// Keep the host's Linux math interposer out of independent tools, even
/// when it was preloaded under a different filename or through a symlink.
/// Only change the child environment. Other simulation threads may be live.
#[doc(hidden)]
pub fn child_command(program: impl AsRef<std::ffi::OsStr>) -> std::process::Command {
    let mut command = std::process::Command::new(program);
    if cfg!(target_os = "linux") {
        command.env_remove("LD_PRELOAD");
    }
    command
}

/// Keep child scratch files in the run directory for both POSIX tools
/// and native Windows programs using GetTempPath.
pub fn set_child_temp_dir(command: &mut std::process::Command, dir: &Path) {
    command.env("TMPDIR", dir);
    #[cfg(windows)]
    command.env("TMP", dir).env("TEMP", dir);
}

pub struct Setting(&'static [&'static str]);

pub const OSDI_DIR: Setting = Setting(&["ZAMS_OSDI_DIR"]);
pub const OPENVAF_BIN: Setting = Setting(&["ZAMS_OPENVAF_BIN"]);
pub const SKY130_MODELS: Setting = Setting(&["ZAMS_SKY130_MODELS"]);
pub const DIGITAL_BIN: Setting = Setting(&["ZAMS_DIGITAL_BIN"]);
pub const CACHE_DIR: Setting = Setting(&["ZAMS_CACHE_DIR"]);

impl Setting {
    pub fn primary_name(&self) -> &'static str {
        self.0[0]
    }

    fn lookup(
        &self,
        mut read: impl FnMut(&str) -> Option<OsString>,
    ) -> Option<(&'static str, OsString)> {
        self.0.iter().find_map(|&name| {
            let value = read(name)?;
            (!value.is_empty()).then_some((name, value))
        })
    }

    pub fn selected(&self) -> Option<(&'static str, OsString)> {
        self.lookup(|name| env::var_os(name))
    }

    pub fn get(&self) -> Option<OsString> {
        self.selected().map(|(_, value)| value)
    }

    pub fn absolute_path(&self) -> Result<Option<PathBuf>, String> {
        self.selected()
            .map(|(name, value)| absolute(name, value))
            .transpose()
    }
}

fn absolute(name: &str, value: OsString) -> Result<PathBuf, String> {
    let path = PathBuf::from(value);
    if !path.is_absolute() {
        return Err(format!("{name} must be an absolute path"));
    }
    Ok(path)
}

pub fn is_source_root(path: &Path) -> bool {
    path.join("Cargo.toml").is_file() && path.join("crates/zams-cli/Cargo.toml").is_file()
}

pub fn osdi_dir(explicit: Option<&Path>) -> Result<PathBuf, String> {
    ModelStore::open(explicit)
        .map(|store| store.bundle().to_owned())
        .map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn native_executables_preserve_directories_and_explicit_extensions() {
        let dir = Path::new("tool kit").join("v1.0");
        let name = format!("ngspice{}", env::consts::EXE_SUFFIX);
        assert_eq!(executable_path(dir.join("ngspice")), dir.join(name));
        for explicit in ["tool.exe", "tool.EXE", "tool.cmd"] {
            let path = dir.join(explicit);
            assert_eq!(executable_path(&path), path);
        }
    }

    #[test]
    fn absolute_settings_require_a_fully_qualified_native_path() {
        for value in [r"C:\Program Files\ZAMS", r"\\server\share\model kit"] {
            let path = absolute("ZAMS_OSDI_DIR", value.into());
            if cfg!(windows) {
                assert_eq!(path.unwrap().as_os_str(), value);
            } else {
                assert!(path.is_err());
            }
        }
        for value in [r"C:models", r"\models", "models"] {
            assert_eq!(
                absolute("ZAMS_OSDI_DIR", value.into()).unwrap_err(),
                "ZAMS_OSDI_DIR must be an absolute path"
            );
        }
    }

    #[test]
    fn child_preload_policy_is_linux_only_and_leaves_the_parent_unchanged() {
        let parent = env::var_os("LD_PRELOAD");
        let command = child_command("ngspice");
        let mut changes = command.get_envs();
        if cfg!(target_os = "linux") {
            assert_eq!(
                changes.next(),
                Some((std::ffi::OsStr::new("LD_PRELOAD"), None))
            );
        }
        assert_eq!(changes.next(), None);
        assert_eq!(env::var_os("LD_PRELOAD"), parent);
    }

    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    #[test]
    fn external_tools_do_not_inherit_the_math_interposer() {
        let output = child_command("sh")
            .args(["-c", r#"test -z "${LD_PRELOAD+x}""#])
            .output()
            .unwrap();
        assert!(output.status.success());

        if let Some(bundle) = OSDI_DIR.get() {
            let binary = bundled_ngspice(Path::new(&bundle));
            if binary.is_file() {
                let output = child_command(binary)
                    .env("LD_DEBUG", "libs")
                    .arg("-v")
                    .output()
                    .unwrap();
                assert!(output.status.success());
                let trace = String::from_utf8_lossy(&output.stderr);
                assert!(trace.contains("calling init:"));
                assert!(!trace.contains("libzams_detmath"));
            }
        }
    }

    #[test]
    fn child_temp_settings_use_the_same_run_directory() {
        let dir = Path::new(r"C:\Users\テスト\run 1");
        let mut command = std::process::Command::new("ngspice");
        set_child_temp_dir(&mut command, dir);
        for name in ["TMPDIR", "TMP", "TEMP"] {
            let value = command
                .get_envs()
                .find(|(key, _)| *key == name)
                .and_then(|(_, value)| value);
            let required = name == "TMPDIR" || cfg!(windows);
            assert_eq!(value, required.then_some(dir.as_os_str()), "{name}");
        }
    }

    #[test]
    fn preferred_name_wins_and_empty_or_missing_values_fall_back() {
        for setting in [OSDI_DIR, OPENVAF_BIN, SKY130_MODELS, DIGITAL_BIN, CACHE_DIR] {
            assert!(setting.0[0].starts_with(PREFIX));
            assert_eq!(setting.0.len(), 1);
            for (i, &name) in setting.0.iter().enumerate() {
                for missing in [None, Some(OsString::new())] {
                    let selected = setting.lookup(|key| {
                        if setting.0[..i].contains(&key) {
                            missing.clone()
                        } else {
                            Some(key.into())
                        }
                    });
                    assert_eq!(selected, Some((name, name.into())));
                }
            }
            assert_eq!(setting.lookup(|_| None), None);
        }
    }
}
