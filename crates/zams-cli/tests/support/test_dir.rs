use std::{
    fs,
    hash::{DefaultHasher, Hash, Hasher},
    io::ErrorKind,
    path::PathBuf,
    sync::atomic::{AtomicU32, Ordering},
};

pub fn create(label: &str) -> PathBuf {
    // Each copy of this module in an overlay has its own counter. Keep the
    // component short for MAX_PATH and retain coverage for paths with spaces.
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let mut hash = DefaultHasher::new();
    (module_path!(), label).hash(&mut hash);
    let tag = hash.finish() as u32;
    let space = if label.contains(' ') { " " } else { "" };
    let pid = std::process::id();
    let parent = std::env::temp_dir();
    loop {
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = parent.join(format!("z{space}{pid:x}-{id:x}-{tag:08x}"));
        // Atomic creation also covers hash collisions and stale PID reuse.
        match fs::create_dir(&path) {
            Ok(()) => return path,
            Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
            Err(e) => panic!("cannot create {}: {e}", path.display()),
        }
    }
}
