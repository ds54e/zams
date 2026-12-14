//! CLI configuration names in lookup order. Empty values fall through.
use std::{
    env,
    ffi::OsString,
    path::{Path, PathBuf},
};

/// Reject malformed arguments before either binary can act on a partial command.
pub fn arguments() -> Result<Vec<String>, &'static str> {
    env::args_os()
        .skip(1)
        .map(|arg| {
            let value = arg
                .into_string()
                .map_err(|_| "arguments must be valid UTF-8")?;
            if value.trim().is_empty() {
                return Err("empty argument");
            }
            Ok(value)
        })
        .collect()
}

pub struct Setting(&'static [&'static str]);

pub const OSDI_DIR: Setting = Setting(&["ZAMS_OSDI_DIR"]);
pub const OPENVAF_BIN: Setting = Setting(&["ZAMS_OPENVAF_BIN"]);
pub const SKY130_MODELS: Setting = Setting(&["ZAMS_SKY130_MODELS"]);
pub const SV_BACKEND: Setting = Setting(&["ZAMS_SV_BACKEND"]);
pub const SV_BIN: Setting = Setting(&["ZAMS_SV_BIN", "XEZIM_BIN"]);
pub const CACHE_DIR: Setting = Setting(&["ZAMS_CACHE_DIR"]);

impl Setting {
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

pub fn absolute_env_path(name: &str) -> Result<Option<PathBuf>, String> {
    env::var_os(name)
        .filter(|value| !value.is_empty())
        .map(|value| absolute(name, value))
        .transpose()
}

pub fn is_source_root(path: &Path) -> bool {
    path.join("Cargo.toml").is_file() && path.join("crates/zams-cli/Cargo.toml").is_file()
}

pub fn osdi_dir(explicit: Option<&Path>) -> Result<PathBuf, String> {
    if let Some(path) = explicit {
        return Ok(path.to_owned());
    }
    if let Some(path) = OSDI_DIR.absolute_path()? {
        return Ok(path);
    }
    // Never discover a compiler from the caller's working directory.
    let exe = env::current_exe().map_err(|e| format!("locating executable: {e}"))?;
    let bin = exe.parent().ok_or("missing executable directory")?;
    let root = bin
        .ancestors()
        .find(|p| p.ends_with("target"))
        .and_then(Path::parent)
        .filter(|p| is_source_root(p))
        .unwrap_or(bin);
    Ok(root.join("third_party/osdi"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preferred_name_wins_and_empty_or_missing_values_fall_back() {
        for setting in [
            OSDI_DIR,
            OPENVAF_BIN,
            SKY130_MODELS,
            SV_BACKEND,
            SV_BIN,
            CACHE_DIR,
        ] {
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
