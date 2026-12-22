//! XDG homes are hints. Explicit Zams paths must be absolute before any
//! consumer (including an installer subprocess) can use them.
use crate::env_compat::{self, CACHE_DIR, OPENVAF_BIN, OSDI_DIR, SKY130_MODELS};
use std::{
    env,
    path::{Path, PathBuf},
};

pub fn setting(name: &str) -> Option<PathBuf> {
    env::var_os(name)
        .filter(|v| !v.is_empty())
        .map(PathBuf::from)
}

fn xdg(value: Option<PathBuf>, home: Option<&Path>, default: &str) -> Option<PathBuf> {
    value
        .filter(|p| p.is_absolute())
        .or_else(|| home.map(|p| p.join(default)))
}

pub struct ZamsPaths {
    home: Option<PathBuf>,
    pub data_home: Option<PathBuf>,
    pub config_home: Option<PathBuf>,
    pub cache_home: Option<PathBuf>,
    pub(crate) osdi: Option<PathBuf>,
    cache: Option<PathBuf>,
    pub(crate) openvaf: Option<PathBuf>,
}

impl ZamsPaths {
    pub fn from_env() -> Result<Self, String> {
        let home = setting("HOME")
            .or_else(env::home_dir)
            .filter(|p| p.is_absolute());
        let base = |name, default| xdg(setting(name), home.as_deref(), default);
        let cache_home = base("XDG_CACHE_HOME", ".cache")
            .or_else(|| setting("LOCALAPPDATA").filter(|p| cfg!(windows) && p.is_absolute()));
        SKY130_MODELS.absolute_path()?;
        Ok(Self {
            data_home: base("XDG_DATA_HOME", ".local/share"),
            config_home: base("XDG_CONFIG_HOME", ".config"),
            cache_home,
            home,
            osdi: OSDI_DIR.absolute_path()?,
            cache: CACHE_DIR.absolute_path()?,
            openvaf: OPENVAF_BIN.absolute_path()?,
        })
    }

    pub fn cache_dir(&self, explicit: Option<&Path>) -> Result<PathBuf, String> {
        explicit
            .or(self.cache.as_deref())
            .map(Path::to_owned)
            .or_else(|| self.cache_home.as_ref().map(|p| p.join("zams/osdi")))
            .ok_or_else(|| "set --cache-dir or XDG_CACHE_HOME".into())
    }

    pub fn install_root(&self, explicit: Option<&Path>) -> Result<PathBuf, String> {
        explicit
            .or(self.osdi.as_deref())
            .map(Path::to_owned)
            .or_else(|| self.data_home.as_ref().map(|p| p.join("zams/osdi")))
            .ok_or_else(|| "set --dest or XDG_DATA_HOME".into())
    }

    pub(crate) fn packaged_bundle() -> Result<PathBuf, String> {
        // Never discover a compiler from the caller's working directory.
        let exe = env::current_exe().map_err(|e| format!("locating executable: {e}"))?;
        let bin = exe.parent().ok_or("missing executable directory")?;
        let root = bin
            .ancestors()
            .find(|p| p.ends_with("target"))
            .and_then(Path::parent)
            .filter(|p| env_compat::is_source_root(p))
            .unwrap_or(bin);
        Ok(root.join("third_party/osdi"))
    }

    pub(crate) fn compiler(&self, bundle: &Path, archive: bool) -> PathBuf {
        if let Some(path) = &self.openvaf {
            return env_compat::executable_path(path);
        }
        let bin = env_compat::executable_path("openvaf-r");
        let bundled = bundle.join("bin").join(&bin);
        if !archive || bundled.is_file() {
            return bundled;
        }
        // Model-only archives ship no compiler. Keep the packaged tool usable
        // after activation, then consider only absolute system search paths.
        Self::packaged_bundle()
            .ok()
            .map(|p| p.join("bin"))
            .into_iter()
            .chain(
                env::split_paths(&env::var_os("PATH").unwrap_or_default())
                    .filter(|p| p.is_absolute()),
            )
            .map(|dir| dir.join(&bin))
            .find(|path| path.is_file())
            .unwrap_or(bundled)
    }

    pub fn pdk_roots(&self) -> Vec<PathBuf> {
        let mut roots: Vec<_> = ["VOLARE_HOME", "CIEL_HOME", "IHP_PDK_ROOT", "IHP_OPEN_PDK"]
            .into_iter()
            .filter_map(setting)
            .filter(|p| p.is_absolute())
            .collect();
        if let Some(home) = &self.home {
            roots.extend([home.join(".volare"), home.join(".ciel")]);
        }
        roots.extend(self.data_home.as_ref().map(|p| p.join("ciel")));
        if let Some(home) = &self.home {
            roots.extend([home.join("ciel"), home.join("IHP-Open-PDK")]);
        }
        roots.extend(
            [
                "/usr/local/share/pdk",
                "/usr/share/pdk",
                "/opt/pdk",
                "/opt/IHP-Open-PDK",
                "/foss/pdks",
            ]
            .map(PathBuf::from),
        );
        roots
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn xdg_ignores_empty_and_relative_values() {
        let home = env::current_dir().unwrap();
        for default in [".local/share", ".cache", ".config"] {
            for hint in [None, Some(PathBuf::new()), Some("relative".into())] {
                assert_eq!(xdg(hint, Some(&home), default), Some(home.join(default)));
            }
            let explicit = home.join("elsewhere");
            assert_eq!(
                xdg(Some(explicit.clone()), Some(&home), default),
                Some(explicit)
            );
        }
    }
}
