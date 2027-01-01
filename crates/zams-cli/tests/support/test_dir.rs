use std::{
    fs,
    hash::{DefaultHasher, Hash, Hasher},
    io::ErrorKind,
    path::PathBuf,
    sync::atomic::{AtomicU32, Ordering},
};

pub fn create(label: &str) -> PathBuf {
    // Folded modules have separate counters. Include libtest's thread name
    // when available, but never put a long test name or label in the path.
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let thread = std::thread::current();
    let scope = (module_path!(), thread.name(), label, std::process::id());
    let space = if label.contains(' ') { " " } else { "" };
    let mut denied = 0_u32;
    loop {
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let mut hash = DefaultHasher::new();
        (scope, id).hash(&mut hash);
        // At most 18 ASCII characters for MAX_PATH, including an optional space.
        let leaf = format!("z{space}{:016x}", hash.finish());
        let path = std::env::temp_dir().join(leaf);
        // Atomic creation also covers hash collisions and stale PID reuse.
        match fs::create_dir(&path) {
            Ok(()) => return path,
            Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
            // Windows can report access denied for a delete-pending directory.
            Err(e) if cfg!(windows) && e.kind() == ErrorKind::PermissionDenied && denied < 1024 => {
                denied += 1;
            }
            Err(e) => panic!("cannot create {}: {e}", path.display()),
        }
    }
}
