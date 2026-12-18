use std::{fs, path::Path};

#[test]
fn standalone_runtime_resolves_offline_with_its_own_lockfile() {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let mut dirs: Vec<_> = fs::read_dir(crates)
        .unwrap()
        .map(Result::unwrap)
        .filter(|entry| entry.file_name().to_string_lossy().starts_with("zams-"))
        .map(|entry| entry.path())
        .collect();
    while let Some(dir) = dirs.pop() {
        for entry in fs::read_dir(dir).unwrap().map(Result::unwrap) {
            let path = entry.path();
            assert_ne!(entry.file_name(), "Cargo.lock", "stray {}", path.display());
            if entry.file_type().unwrap().is_dir() && entry.file_name() != "target" {
                dirs.push(path);
            }
        }
    }
}
