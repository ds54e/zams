use super::{array, json::Json, object, optional, quote};
use crate::{sha256, Result};
use std::{fs, path::Path};

pub(crate) const QUOTED: &str = "published, not measured";

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MeasurementOrigin {
    MeasuredLocal,
    PublishedQuoted { source: String, note: String },
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PatchProvenance {
    pub name: String,
    pub sha256: String,
}

impl PatchProvenance {
    pub fn from_file(path: &Path) -> Result<Self> {
        let name = path
            .file_name()
            .and_then(|s| s.to_str())
            .ok_or("invalid patch name")?;
        let bytes = fs::read(path).map_err(|e| format!("reading patch {}: {e}", path.display()))?;
        if bytes.is_empty() {
            return Err(format!("empty patch {name}").into());
        }
        Ok(Self {
            name: name.into(),
            sha256: sha256::digest(&bytes),
        })
    }
}

/// Source pins and patch order are declarations about the binary. The harness
/// hashes the executable and each patch independently.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Provenance {
    pub engine_version: Option<String>,
    pub engine_commit: Option<String>,
    pub applied_patches: Vec<PatchProvenance>,
    pub origin: MeasurementOrigin,
}

pub(crate) fn check_commit(sha: &str) -> Result<()> {
    if sha.len() != 40
        || !sha.bytes().all(|b| b.is_ascii_hexdigit())
        || sha.bytes().all(|b| b == b'0')
    {
        return Err("expected a full 40-hex git commit SHA".into());
    }
    Ok(())
}

impl Provenance {
    pub(crate) fn validate(&self) -> Result<()> {
        if let Some(sha) = &self.engine_commit {
            check_commit(sha)?;
        }
        if self.origin == MeasurementOrigin::MeasuredLocal
            && self
                .engine_version
                .as_deref()
                .is_some_and(|s| s.contains("pre-master-48"))
            && self.engine_commit.is_none()
        {
            return Err("pre-master-48 requires a git commit SHA".into());
        }
        if self
            .engine_version
            .as_ref()
            .is_some_and(|s| s.trim().is_empty())
        {
            return Err("empty engine version".into());
        }
        for patch in &self.applied_patches {
            if patch.name.trim().is_empty()
                || patch.sha256.len() != 64
                || !patch.sha256.bytes().all(|b| b.is_ascii_hexdigit())
            {
                return Err("expected patch name and SHA-256".into());
            }
        }
        if let MeasurementOrigin::PublishedQuoted { source, note } = &self.origin {
            if source.trim().is_empty() || note.trim().is_empty() {
                return Err("published quotes require a source and note".into());
            }
        }
        Ok(())
    }

    pub fn to_json(&self) -> Result<String> {
        self.validate()?;
        Ok(self.json())
    }

    pub(super) fn json(&self) -> String {
        let origin = match &self.origin {
            MeasurementOrigin::MeasuredLocal => object(&[("kind", quote("measured_local"))]),
            MeasurementOrigin::PublishedQuoted { source, note } => object(&[
                ("kind", quote("published_quoted")),
                ("label", quote(QUOTED)),
                ("source", quote(source)),
                ("note", quote(note)),
            ]),
        };
        let patches = self
            .applied_patches
            .iter()
            .map(|p| object(&[("name", quote(&p.name)), ("sha256", quote(&p.sha256))]));
        object(&[
            (
                "engine_version",
                optional(self.engine_version.as_deref().map(quote)),
            ),
            (
                "engine_commit",
                optional(self.engine_commit.as_deref().map(quote)),
            ),
            ("applied_patches", array(patches)),
            ("origin", origin),
        ])
    }

    pub fn from_json(text: &str) -> Result<Self> {
        Self::read(&Json::parse(text)?)
    }

    pub(super) fn read(value: &Json) -> Result<Self> {
        let nullable = |key| -> Result<Option<String>> {
            match value.get(key)? {
                Json::Null => Ok(None),
                Json::String(s) => Ok(Some(s.clone())),
                _ => Err(format!("invalid {key}").into()),
            }
        };
        let Json::Array(patches) = value.get("applied_patches")? else {
            return Err("expected applied_patches array".into());
        };
        let mut applied_patches = Vec::new();
        for patch in patches {
            applied_patches.push(PatchProvenance {
                name: patch.string("name")?.into(),
                sha256: patch.string("sha256")?.into(),
            });
        }
        let origin = value.get("origin")?;
        let origin = match origin.string("kind")? {
            "measured_local" if origin.get("label").is_err() => MeasurementOrigin::MeasuredLocal,
            "published_quoted" if origin.string("label")? == QUOTED => {
                MeasurementOrigin::PublishedQuoted {
                    source: origin.string("source")?.into(),
                    note: origin.string("note")?.into(),
                }
            }
            _ => return Err("invalid measurement origin".into()),
        };
        let record = Self {
            engine_version: nullable("engine_version")?,
            engine_commit: nullable("engine_commit")?,
            applied_patches,
            origin,
        };
        record.validate()?;
        Ok(record)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn published_pre48_and_local_metadata_round_trip_with_patch_order() {
        let mut p = Provenance {
            engine_version: Some("ngspice pre-master-48".into()),
            engine_commit: Some("0123456789abcdef0123456789abcdef01234567".into()),
            applied_patches: (1..=5)
                .map(|i| PatchProvenance {
                    name: format!("C patch {i}.diff"),
                    sha256: sha256::digest(&[i]),
                })
                .collect(),
            origin: MeasurementOrigin::PublishedQuoted {
                source: "Paper \"A\" §2".into(),
                note: "GPU\nsolve only".into(),
            },
        };
        let json = p.to_json().unwrap();
        assert_eq!(Provenance::from_json(&json).unwrap(), p);
        assert!(json.contains(QUOTED));
        assert!(Provenance::from_json(&json.replace(QUOTED, "measured")).is_err());
        assert!(
            Provenance::from_json(&json.replace(&p.applied_patches[0].sha256, "short")).is_err()
        );
        p.origin = MeasurementOrigin::MeasuredLocal;
        assert_eq!(Provenance::from_json(&p.to_json().unwrap()).unwrap(), p);
        p.engine_commit = Some("unversioned".into());
        assert!(p.to_json().is_err());
    }
}
