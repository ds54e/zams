//! Keep the build directory until the test's circuits have unloaded the DLL.
use std::path::{Path, PathBuf};

pub struct TempLibrary(PathBuf);

impl TempLibrary {
    pub fn new(name: &str) -> Self {
        assert_eq!(Path::new(name).file_name(), Some(name.as_ref()));
        Self(super::native::build_dir().join(format!("{name}.osdi")))
    }
}

impl std::ops::Deref for TempLibrary {
    type Target = Path;
    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for TempLibrary {
    fn as_ref(&self) -> &Path {
        self
    }
}

impl Drop for TempLibrary {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(self.0.parent().unwrap());
    }
}
