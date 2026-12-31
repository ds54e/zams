//! Authenticate immutable snapshots before downloading or invoking tar.
use super::{check_digest, copy_archive, fs, run_tool, Path, Result, Stage};
use std::collections::BTreeSet;

const RING: &str = include_str!("../../../../scripts/osdi-release.gpg.hex");
const FINGERPRINT: &str = include_str!("../../../../scripts/osdi-release.fingerprint");

pub(super) struct SignedRelease {
    pub stage: Stage,
    pub name: String,
    pub digest: String,
}

impl SignedRelease {
    pub fn verify(
        dest: &Path,
        source: Option<&str>,
        files: Option<(&str, &str)>,
        cache: Option<&Path>,
    ) -> Result<Self> {
        let target = if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
            "aarch64-apple-darwin".into()
        } else {
            format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH)
        };
        let name = format!(
            "zams-osdi-bundle-v{}-{target}.tar.gz",
            crate::json_envelope::PACKAGE_VERSION
        );
        Self::verify_named(name, dest, source, files, cache)
    }

    fn verify_named(
        name: String,
        dest: &Path,
        source: Option<&str>,
        files: Option<(&str, &str)>,
        cache: Option<&Path>,
    ) -> Result<Self> {
        if source.is_some_and(|s| s.rsplit(['/', '\\']).next() != Some(name.as_str())) {
            return Err(format!("OSDI_RELEASE_MISMATCH: expected {name}").into());
        }
        let stage = Stage::new(dest)?;
        for (i, suffix) in ["sums", "sig"].iter().enumerate() {
            let path = match files {
                Some((s, t)) => Path::new([s, t][i]).to_owned(),
                None => cache
                    .ok_or("offline cache unavailable")?
                    .join(format!("{name}.{suffix}")),
            };
            copy_archive(&path, &stage.0.join(suffix))?;
        }
        let ring = stage.0.join("release.gpg");
        let hex = RING.trim();
        if !hex.is_ascii() || !hex.len().is_multiple_of(2) {
            return Err("invalid embedded OSDI public keyring".into());
        }
        let bytes = (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        fs::write(&ring, bytes)?;
        let status = run_tool(
            crate::env_compat::child_command("gpgv")
                .current_dir(&stage.0)
                .args([
                    "--status-fd",
                    "1",
                    "--homedir",
                    ".",
                    "--keyring",
                    "./release.gpg",
                    "sig",
                    "sums",
                ]),
        )?;
        let status = std::str::from_utf8(&status)?;
        let mut valid = status
            .lines()
            .filter_map(|s| s.strip_prefix("[GNUPG:] VALIDSIG "));
        if valid.next().and_then(|s| s.split_ascii_whitespace().next()) != Some(FINGERPRINT.trim())
            || valid.next().is_some()
        {
            return Err("OSDI_BAD_SIGNATURE: expected exactly one pinned VALIDSIG".into());
        }
        let text = fs::read_to_string(stage.0.join("sums"))?;
        let mut seen = BTreeSet::new();
        let mut found = None;
        for line in text.lines() {
            let (digest, file) = line.split_once("  ").ok_or("invalid SHA256SUMS row")?;
            check_digest(digest)?;
            if file.is_empty()
                || file.contains(['/', '\\'])
                || file.contains(char::is_whitespace)
                || !seen.insert(file)
            {
                return Err("duplicate or invalid SHA256SUMS filename".into());
            }
            if file == name {
                found = Some(digest.to_ascii_lowercase());
            }
        }
        let digest =
            found.ok_or_else(|| format!("OSDI_RELEASE_MISMATCH: missing signed row for {name}"))?;
        Ok(Self {
            stage,
            name,
            digest,
        })
    }
}

#[test]
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
fn authenticated_historical_fixture_reaches_extraction() -> Result<()> {
    if crate::env_compat::child_command("gpgv")
        .arg("--version")
        .output()
        .is_err()
    {
        return Ok(());
    }
    // The pinned fixture is immutable. Only the CLI's actual package version
    // can be installed through verify(), even when an older signature is valid.
    let dir = Stage::new(&std::env::temp_dir())?;
    let name = "zams-osdi-bundle-v0.16.0-linux-x86_64.tar.gz";
    let signed = SignedRelease::verify_named(
        name.into(),
        &dir.0,
        Some(name),
        Some(("tests/fixtures/m38/sums", "tests/fixtures/m38/sums.asc")),
        None,
    )?;
    let err = super::install(
        &dir.0,
        &signed.digest,
        super::InstallMode::Native {
            kit: None,
            explicit_dest: true,
            cache: None,
            signed: Some(&signed),
        },
        |path| Ok(fs::write(path, "fixture")?),
    )
    .unwrap_err();
    assert!(err.to_string().contains("tar failed"), "{err}");
    Ok(())
}
