//! Compile the test's GTKWave reader in its private fixture directory.
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::Command,
};

pub fn build(dir: &Path, source: &str) -> PathBuf {
    let dir = std::path::absolute(dir).unwrap();
    let reader = dir.join("reader");
    // Mutations of a trace in this fixture share the same executable.
    if reader.is_file() {
        return reader;
    }
    fs::write(dir.join("reader.c"), source).unwrap();
    let mut cc = Command::new("cc");
    cc.current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/support/gtkwave"))
        .args(["-I.", r#"-DFST_CONFIG_INCLUDE="fst_config.h""#])
        .arg(dir.join("reader.c"))
        .args(["fstapi.c", "fastlz.c", "lz4.c"]);
    if let Some(include) = env::var_os("ZAMS_ZLIB_INCLUDE").filter(|p| !p.is_empty()) {
        cc.arg("-idirafter").arg(include);
    }
    if cfg!(target_os = "linux") {
        // Prefer installed headers, but support runtime-only libz.so.1 hosts.
        fs::write(dir.join("zlib.h"), ZLIB_H).unwrap();
        cc.arg("-idirafter").arg(&dir).arg("-l:libz.so.1");
    } else {
        cc.arg("-lz");
    }
    assert!(cc.arg("-o").arg(&reader).status().unwrap().success());
    reader
}

const ZLIB_H: &str = r#"
#ifndef ZAMS_ZLIB_H
#define ZAMS_ZLIB_H
#define Z_OK 0
#define Z_DATA_ERROR (-3)
typedef struct gzFile_s *gzFile;
gzFile gzopen(const char *, const char *);
gzFile gzdopen(int, const char *);
int gzread(gzFile, void *, unsigned);
int gzwrite(gzFile, const void *, unsigned);
int gzclose(gzFile);
unsigned long compressBound(unsigned long);
int compress2(unsigned char *, unsigned long *,
              const unsigned char *, unsigned long, int);
int uncompress(unsigned char *, unsigned long *,
               const unsigned char *, unsigned long);
#endif
"#;
