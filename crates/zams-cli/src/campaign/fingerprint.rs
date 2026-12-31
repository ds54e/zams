//! Simulation identity. Scheduling, destinations, spec limits and requested
//! run count are deliberately absent from both levels.
use super::{CampaignError, Result};
use crate::{
    pdk_install::{hex, sha256_bytes, sha256_file},
    quote_json,
};
use std::{
    collections::BTreeMap,
    io,
    path::{Path, PathBuf},
    sync::OnceLock,
};

fn hash_file(path: &Path) -> io::Result<String> {
    sha256_file(path).map_err(|e| io::Error::other(format!("hashing {}: {e}", path.display())))
}

pub(super) fn verify_input(path: &Path, expected: &str) -> Result<()> {
    let actual = hash_file(path);
    // The verification open itself can race an NTFS replacement. Retry once
    // only for already tracked inputs, leaving initial discovery untouched.
    #[cfg(windows)]
    let actual = actual.or_else(|_| {
        std::thread::sleep(std::time::Duration::from_millis(1));
        hash_file(path)
    });
    if actual? != expected {
        return Err(CampaignError::InputChanged(path.to_owned()));
    }
    Ok(())
}

/// Match the solver prefix cache, including same-version development builds.
pub fn binary_identity() -> Result<&'static str> {
    let build = zams_solve::incremental_cache::PrefixInputs::default();
    if build.build_fingerprint != build.solver_version {
        return Ok(build.build_fingerprint);
    }
    // The default package version alone cannot distinguish local builds.
    static IMAGE: OnceLock<io::Result<String>> = OnceLock::new();
    IMAGE
        .get_or_init(|| {
            #[cfg(target_os = "linux")]
            let path = PathBuf::from("/proc/self/exe");
            #[cfg(not(target_os = "linux"))]
            let path = std::env::current_exe()?;
            hash_file(&path)
        })
        .as_deref()
        .map_err(|e| CampaignError::Io(io::Error::other(e.to_string())))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StartMode {
    Cold,
    Anchor,
}

impl StartMode {
    pub(super) fn name(self) -> &'static str {
        match self {
            Self::Cold => "cold",
            Self::Anchor => "anchor",
        }
    }
}

/// Pass only settings that affect the simulation. Metric order is also
/// the order of the raw binary64 values in each successful trial.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CampaignFingerprint {
    pub binary_identity: String,
    pub analysis_kind: String,
    pub solver_flags: BTreeMap<String, String>,
    pub settings: BTreeMap<String, String>,
    pub base_seed: u64,
    pub variation_mode: String,
    pub metric_names: Vec<String>,
    pub start_mode: StartMode,
}

impl CampaignFingerprint {
    pub(super) fn json(&self) -> String {
        fn map(values: &BTreeMap<String, String>) -> String {
            let entries = values
                .iter()
                .map(|(k, v)| format!("{}:{}", quote_json(k), quote_json(v)))
                .collect::<Vec<_>>();
            format!("{{{}}}", entries.join(","))
        }
        let metrics = self
            .metric_names
            .iter()
            .map(|m| quote_json(m))
            .collect::<Vec<_>>();
        format!(
            concat!(
                r#"{{"binary_identity":{},"analysis_kind":{},"solver_flags":{},"settings":{},"#,
                r#""base_seed":{},"variation_mode":{},"metric_names":[{}],"start_mode":"{}"}}"#
            ),
            quote_json(&self.binary_identity),
            quote_json(&self.analysis_kind),
            map(&self.solver_flags),
            map(&self.settings),
            self.base_seed,
            quote_json(&self.variation_mode),
            metrics.join(","),
            self.start_mode.name()
        )
    }

    pub fn digest(&self) -> [u8; 32] {
        sha256_bytes(self.json().as_bytes())
    }
}

/// The manifest and ledger persist only the digest. Keep the original paths
/// in memory so publication can check the same inputs, including symlinks.
#[derive(Clone, Debug)]
pub struct PointFingerprint {
    digest: [u8; 32],
    inputs: Vec<(PathBuf, String)>,
}

impl PointFingerprint {
    /// Merging completed shards never opens the original deck or native models.
    pub(crate) fn from_snapshot(hex: &str) -> Result<Self> {
        if hex.len() != 64 || !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(CampaignError::Manifest("invalid point SHA-256".into()));
        }
        let digest =
            std::array::from_fn(|i| u8::from_str_radix(&hex[2 * i..2 * i + 2], 16).unwrap());
        Ok(Self {
            digest,
            inputs: Vec::new(),
        })
    }

    /// Supply the complete dependency list in load order, separately for
    /// deck inputs and libraries. Paths and file timestamps are not hashed.
    pub fn compute(
        inputs: &[PathBuf],
        osdi: &[PathBuf],
        corner: &str,
        temperature: f64,
        overrides: &BTreeMap<String, String>,
    ) -> Result<Self> {
        fn string(bytes: &mut Vec<u8>, value: &str) {
            bytes.extend((value.len() as u64).to_le_bytes());
            bytes.extend(value.as_bytes());
        }
        let mut bytes = b"zams/point/1".to_vec();
        let mut files = Vec::new();
        for group in [inputs, osdi] {
            bytes.extend((group.len() as u64).to_le_bytes());
            for path in group {
                let digest = hash_file(path)?;
                bytes.extend(digest.as_bytes());
                files.push((path.clone(), digest));
            }
        }
        string(&mut bytes, corner);
        bytes.extend(temperature.to_bits().to_le_bytes());
        for (key, value) in overrides {
            string(&mut bytes, key);
            string(&mut bytes, value);
        }
        Ok(Self {
            digest: sha256_bytes(&bytes),
            inputs: files,
        })
    }

    pub fn digest(&self) -> [u8; 32] {
        self.digest
    }

    pub(super) fn hex(&self) -> String {
        hex(&self.digest)
    }

    /// Original paths and byte hashes used for this point's identity.
    pub fn input_hashes(&self) -> &[(PathBuf, String)] {
        &self.inputs
    }

    pub fn verify_inputs_unchanged(&self) -> Result<()> {
        for (path, expected) in &self.inputs {
            verify_input(path, expected)?;
        }
        Ok(())
    }
}
