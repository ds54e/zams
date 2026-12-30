//! Select a paired BSIM4 image before hashing, registry lookup or dlopen.
use std::io;
use std::path::{Path, PathBuf};

#[cfg(not(all(target_arch = "x86_64", target_os = "linux")))]
pub(super) fn resolve(path: &Path, _: Option<&str>) -> io::Result<(PathBuf, Option<String>)> {
    Ok((crate::canonical::clean_canonicalize(path)?, None))
}

#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
pub(super) use x86::resolve;

#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
mod x86 {
    use super::*;
    use std::arch::x86_64::__cpuid;
    use std::fs::File;
    use std::os::unix::fs::FileExt;

    const TAG: &[u8] = b"\0bsim4-ecl-x86-64-v3:";

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Cpu {
        Base,
        V2,
        V3,
    }

    fn host() -> Cpu {
        // LAHF/SAHF in long mode is extended CPUID leaf 1, ECX bit 0.
        if __cpuid(0x8000_0000).eax < 0x8000_0001
            || __cpuid(0x8000_0001).ecx & 1 == 0
            || !is_x86_feature_detected!("cmpxchg16b")
            || !is_x86_feature_detected!("popcnt")
            || !is_x86_feature_detected!("sse3")
            || !is_x86_feature_detected!("ssse3")
            || !is_x86_feature_detected!("sse4.1")
            || !is_x86_feature_detected!("sse4.2")
        {
            return Cpu::Base;
        }
        // Rust's AVX detection checks OSXSAVE and enabled XMM/YMM state.
        // FMA is a v3 prerequisite even though contraction is disabled.
        if is_x86_feature_detected!("avx")
            && is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("fma")
            && is_x86_feature_detected!("bmi1")
            && is_x86_feature_detected!("bmi2")
            && is_x86_feature_detected!("f16c")
            && is_x86_feature_detected!("lzcnt")
            && is_x86_feature_detected!("movbe")
            && is_x86_feature_detected!("xsave")
        {
            Cpu::V3
        } else {
            Cpu::V2
        }
    }

    pub(crate) fn resolve(
        path: &Path,
        expected: Option<&str>,
    ) -> io::Result<(PathBuf, Option<String>)> {
        let path = crate::canonical::clean_canonicalize(path)?;
        if path.extension().is_none_or(|ext| ext != "osdi") {
            return Ok((path, None));
        }
        select(path, expected, host())
    }

    fn select(
        path: PathBuf,
        expected: Option<&str>,
        cpu: Cpu,
    ) -> io::Result<(PathBuf, Option<String>)> {
        // An adjacent library alone must never redirect an arbitrary OSDI
        // load. Only the builder's exact trailer authorizes a companion.
        let file = File::open(&path)?;
        let mut trailer = [0; TAG.len() + 64];
        let Some(offset) = file.metadata()?.len().checked_sub(trailer.len() as u64) else {
            return Ok((path, None));
        };
        file.read_exact_at(&mut trailer, offset)?;
        let Some(bytes) = trailer.strip_prefix(TAG) else {
            return Ok((path, None));
        };
        if cpu == Cpu::Base {
            return Err(io::Error::other("this BSIM4 build requires x86-64-v2"));
        }
        // Existing receipts describe the named bytes. Keep the v2 image
        // when installed with a sidecar or pinned directly by a caller.
        if cpu == Cpu::V2
            || expected.is_some_and(|pin| pin.as_bytes() != bytes)
            || path.with_added_extension("sha256").try_exists()?
            || path.with_added_extension("lifecycle").try_exists()?
        {
            return Ok((path, None));
        }
        let fast = path.with_extension("x86-64-v3.osdi");
        if !fast.try_exists()? {
            return Ok((path, None));
        }
        let digest = std::str::from_utf8(bytes).map_err(io::Error::other)?;
        Ok((
            crate::canonical::clean_canonicalize(&fast)?,
            Some(digest.to_owned()),
        ))
    }

    #[test]
    fn paired_image_selects_v3_only_with_cpu_support_and_matching_receipt() -> io::Result<()> {
        let dir = crate::canonical::clean_canonicalize(&crate::mock::build_dir())?;
        let path = dir.join("model.osdi");
        let fast = path.with_extension("x86-64-v3.osdi");
        let digest = "a".repeat(64);
        std::fs::write(&path, [TAG, digest.as_bytes()].concat())?;
        let fallback = (path.clone(), None);
        assert_eq!(select(path.clone(), None, Cpu::V3)?, fallback);
        std::fs::write(&fast, b"companion")?;
        assert_eq!(select(path.clone(), None, Cpu::V2)?, fallback);
        assert!(select(path.clone(), None, Cpu::Base).is_err());
        assert_eq!(select(path.clone(), Some("other"), Cpu::V3)?, fallback);
        for expected in [None, Some(digest.as_str())] {
            assert_eq!(
                select(path.clone(), expected, Cpu::V3)?,
                (fast.clone(), Some(digest.clone()))
            );
        }
        for extension in ["sha256", "lifecycle"] {
            let sidecar = path.with_added_extension(extension);
            std::fs::write(&sidecar, b"receipt")?;
            assert_eq!(select(path.clone(), None, Cpu::V3)?, fallback);
            std::fs::remove_file(sidecar)?;
        }
        // A legacy or single-target image ignores even a same-named sibling.
        std::fs::write(&path, [0; 128])?;
        assert_eq!(select(path, None, Cpu::V3)?, fallback);
        std::fs::remove_dir_all(dir)
    }

    #[test]
    fn fingerprint_tracks_cpu_dispatch_and_checks_the_companion() -> io::Result<()> {
        use crate::OsdiLibrary;

        let dir = crate::mock::build_dir();
        let path = dir.join("model.osdi");
        let fast = path.with_extension("x86-64-v3.osdi");
        std::fs::write(&fast, b"companion")?;
        let digest = OsdiLibrary::file_sha256(&fast)?;
        std::fs::write(&path, [TAG, digest.as_bytes()].concat())?;
        let selected = OsdiLibrary::file_sha256(&path);
        std::fs::write(&fast, b"changed")?;
        match host() {
            Cpu::Base => assert!(selected.is_err()),
            Cpu::V2 => assert_eq!(selected?, OsdiLibrary::file_sha256(&path)?),
            Cpu::V3 => {
                assert_eq!(selected?, digest);
                assert!(OsdiLibrary::file_sha256(&path).is_err());
            }
        }
        std::fs::remove_dir_all(dir)
    }
}
