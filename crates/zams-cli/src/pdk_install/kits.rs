//! Named kits are compiled into the CLI. A checkout can supply bytes, never
//! additional URLs, engine requirements, digests or code to execute.
use super::{check_dir_path, download, require_file, sha256_file, Engine, Result};
use std::{fs, path::Path};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kit {
    Bsim4Ecl,
    Sky130,
    Gf180,
    Sg13,
    Vbic,
    Asap7,
    Tr1um,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Provenance {
    SiliconCorrelated,
    ShuttleUnverified,
    Predictive,
}

impl Provenance {
    pub fn label(self) -> &'static str {
        match self {
            Self::SiliconCorrelated => "silicon-correlated",
            Self::ShuttleUnverified => "shuttle-unverified",
            Self::Predictive => "predictive",
        }
    }
}

#[derive(Clone, Copy)]
pub struct Pin {
    pub path: &'static str,
    pub sha256: &'static str,
}

const fn pin(path: &'static str, sha256: &'static str) -> Pin {
    Pin { path, sha256 }
}

pub enum Source {
    // Prebuilt engines are host-specific. These pins identify the source
    // inputs, while the host archive or sidecar authenticates the binary.
    Engine,
    // These kits also accept custom local trees and trusted archive digests.
    Archive {
        directories: &'static [&'static str],
        profiles: &'static [&'static str],
    },
    Asap7,
    Github(&'static str),
}

#[derive(Clone, Copy)]
pub enum Entry {
    Lib(&'static str, &'static [&'static str]),
    Include(&'static str),
}

pub struct KitSpec {
    pub kit: Kit,
    pub name: &'static str,
    pub aliases: &'static [&'static str],
    pub upstream: &'static str,
    pub revision: &'static str,
    pub source: Source,
    pub files: &'static [Pin],
    pub license: Pin,
    pub spdx: &'static str,
    pub required: &'static [Engine],
    pub optional: &'static [Engine],
    pub entry: Option<Entry>,
    pub provenance: Provenance,
}

const APACHE: Pin = pin(
    "LICENSE",
    "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30",
);
const IHP: &str = "IHP-GmbH/IHP-Open-PDK";
const IHP_REF: &str = "e73adb4045731ddec21634146d536380057f6a26";

// Order also defines cached-provider priority. A model's presence in a
// foundry tree alone does not establish correlation to measured silicon.
pub static KITS: &[KitSpec] = &[
    KitSpec {
        kit: Kit::Bsim4Ecl,
        name: "bsim4-ecl",
        aliases: &["bsim4_ecl"],
        upstream: "ngspice",
        revision: "ngspice-47",
        source: Source::Engine,
        files: &[pin(
            "tarballs/ngspice-47.tar.gz",
            "894e649651f1838a14095e5a5439e7d3aa63e87ede14d283173fda4fcdef675f",
        )],
        license: pin(
            "LICENSES/ECL-2.0.txt",
            "c7aa253dd91ae85a501b0c26f7a163b9633bb91dd381c4f6949c5877a42ade92",
        ),
        spdx: "ECL-2.0",
        required: &[Engine::Bsim4],
        optional: &[],
        entry: None,
        provenance: Provenance::ShuttleUnverified,
    },
    KitSpec {
        kit: Kit::Sky130,
        name: "sky130",
        aliases: &["sky130A", "sky130B"],
        upstream: "google/skywater-pdk-libs-sky130_fd_pr",
        revision: "f62031a1be9aefe902d6d54cddd6f59b57627436",
        source: Source::Archive {
            directories: &["pdk_models/sky130-models", "", "libs.tech/ngspice"],
            profiles: &[
                "sky130B", "sky130b", "SKY130B", "sky130A", "sky130a", "SKY130A",
            ],
        },
        files: &[pin(
            "zams-pdk-sky130.tar.gz",
            "956e3af7f42b2400007f6a8f814df2849de8a73bdc3c829421be137f1dc05792",
        )],
        license: APACHE,
        spdx: "Apache-2.0",
        required: &[Engine::Bsim4],
        optional: &[Engine::Bsim3v32],
        entry: Some(Entry::Lib(
            Kit::SKY_INDEX,
            &[
                "sky130.lib.spice",
                "sky130A.lib.spice",
                "sky130a.lib.spice",
                "SKY130A.lib.spice",
                "sky130B.lib.spice",
                "sky130b.lib.spice",
                "SKY130B.lib.spice",
            ],
        )),
        provenance: Provenance::ShuttleUnverified,
    },
    KitSpec {
        kit: Kit::Gf180,
        name: "gf180mcu",
        aliases: &["gf180mcuD", "gf180mcu-D", "WaferSpace", "wafer.space"],
        upstream: "google/globalfoundries-pdk-libs-gf180mcu_fd_pr",
        revision: "9f992d5a9186d1f7820c58f039c484ad35b2edea",
        source: Source::Archive {
            directories: &[
                "pdk_models/gf180mcu-models/models/ngspice",
                "pdk_models/gf180mcu-models/models",
                "pdk_models/gf180mcu-models",
                "gf180mcu/models",
                "libs.tech/ngspice",
                "models/ngspice",
                "models",
                "",
            ],
            profiles: &[
                "gf180mcuD",
                "gf180mcu-D",
                "gf180mcud",
                "gf180mcu-d",
                "GF180MCU-D",
                "WaferSpace",
                "waferspace",
                "wafer.space",
                "WaferSpace/gf180mcuD",
                "waferspace/gf180mcuD",
                "wafer.space/gf180mcuD",
            ],
        },
        files: &[pin(
            "zams-pdk-gf180mcu.tar.gz",
            "4f3b7d38fb64ed357a460a2a70ff7bce8787b41149b4b50f5837d7019848cef3",
        )],
        license: APACHE,
        spdx: "Apache-2.0",
        required: &[Engine::Bsim4],
        optional: &[],
        entry: Some(Entry::Lib(
            Kit::GF_INDEX,
            &[
                "gf180mcu.lib.spice",
                "gf180mcu.lib",
                "gf180mcuD.lib.spice",
                "gf180mcu-D.lib.spice",
                "GF180MCU-D.lib.spice",
                "gf180mcuD.lib",
                "gf180mcu-D.lib",
                "WaferSpace.lib.spice",
                "waferspace.lib.spice",
                "waferspace.lib",
            ],
        )),
        provenance: Provenance::ShuttleUnverified,
    },
    KitSpec {
        kit: Kit::Sg13,
        name: "sg13g2",
        aliases: &["ihp-sg13g2"],
        upstream: IHP,
        revision: IHP_REF,
        source: Source::Archive {
            directories: &[
                "pdk_models/ihp-sg13g2-models/models",
                "ihp_sg13g2/models",
                "libs.tech/ngspice/models",
                "models",
                "",
            ],
            profiles: &["ihp-sg13g2"],
        },
        files: &[pin(
            "zams-pdk-sg13g2.tar.gz",
            "03e24d64e62199385c8fe204caaaf4741b01a2e0b0cdc868ebcb9f66442d92b4",
        )],
        license: pin(
            "LICENSE",
            "c71d239df91726fc519c6eb72d318ec65820627232b2f796219e87dcf35d0ab4",
        ),
        spdx: "Apache-2.0",
        required: &[Engine::Psp103],
        optional: &[Engine::Vbic],
        entry: Some(Entry::Lib("cornerMOSlv.lib", &[])),
        provenance: Provenance::ShuttleUnverified,
    },
    KitSpec {
        kit: Kit::Vbic,
        name: "vbic",
        aliases: &["vbic_1p3"],
        upstream: IHP,
        revision: IHP_REF,
        source: Source::Engine,
        files: &[pin(
            "verilog-a/vbic_1p3/vbic_1p3.va",
            "93f2e9a73e74e89a30445fa43e11e34351c51c5e6898e0e8e3efb4bd25f96121",
        )],
        license: pin(
            "verilog-a/vbic_1p3/LICENSE.txt",
            "f8303e68f99ec4056b4833dd3626ea661adf443bf0b8fbbebea0856898230db4",
        ),
        spdx: "ECL-2.0",
        required: &[Engine::Vbic],
        optional: &[],
        entry: None,
        provenance: Provenance::ShuttleUnverified,
    },
    KitSpec {
        kit: Kit::Asap7,
        name: "asap7",
        aliases: &[],
        upstream: "The-OpenROAD-Project/asap7_pdk_r1p7",
        revision: "58d72c9d291e186a77468586ab0c43d8a21eda6a",
        source: Source::Asap7,
        files: &[
            pin(
                "models/hspice/7nm_FF_160803.pm",
                "cdb1f67e81cbfb49cd9f570c276dcdbab860cd1f06deb1878d0e1137911c5b56",
            ),
            pin(
                "models/hspice/7nm_SS_160803.pm",
                "ae06193a1a31e72d759a852dabda5b4c02b631068a34a02731e7285fa7e7b302",
            ),
            pin(
                "models/hspice/7nm_TT_160803.pm",
                "684708eec0f7d5960be1df6a045de811c8dd2d6b0e1ed7d0f805a3f697f262fc",
            ),
        ],
        license: pin(
            "LICENSE",
            "df0c04b7633a00c037310e9b7ee66d77edeb9c5be23879a3bad449f5bec140f6",
        ),
        spdx: "BSD-3-Clause",
        required: &[Engine::BsimCmg],
        optional: &[],
        entry: Some(Entry::Lib("asap7.lib", &[])),
        provenance: Provenance::Predictive,
    },
    KitSpec {
        kit: Kit::Tr1um,
        name: "tr1um",
        aliases: &["tr-1um", "opensusi-tr-1um"],
        upstream: "OpenSUSI/TR-1um",
        revision: "79d27a16af76cb7105583babac93e848db430d0b",
        source: Source::Github("https://raw.githubusercontent.com"),
        files: &[
            pin(
                "libs.tech/ngspice/.spiceinit",
                "ecc551b05434ca3fa60598c00be66717bb89663544d764b23f48904103a97360",
            ),
            pin(
                "libs.tech/ngspice/models/ip62_models",
                "d735406d95e4cdd15938c496a77fa764c79545b6de48dccd16369768d3ebe193",
            ),
            pin(
                "libs.tech/ngspice/models/models_IP62_cap_v5p1.lib",
                "1b41e4a56ee3e65b7900a267e0597ae2a75175748b5d876eb7d38d653ac1c25c",
            ),
            pin(
                "libs.tech/ngspice/models/models_IP62_diode_v2.lib",
                "103e727159beb3fbc3c8b0335869dd590e10e98d64aed2a337697e33f6580c32",
            ),
            pin(
                "libs.tech/ngspice/models/models_IP62_mos_v2.lib",
                "1377d1f8407e9231d0ae85f708bd20ce764a126ba5d4acc593e67710563e2818",
            ),
            pin(
                "libs.tech/ngspice/models/models_IP62_res_v5.lib",
                "c369e96edffdd02bdc07606e75b4b6526c9134ca63a49b12d49fb5d0f0f6d53e",
            ),
        ],
        license: pin(
            "LICENSE",
            "6863509ccf02291e916f566f36f0e0ed5d218d55a0c08d8abadad6f55aa9540d",
        ),
        spdx: "Apache-2.0",
        // NMOS, PMOS and MNE use 3.3. MPE uses 3.2.
        required: &[Engine::Bsim3, Engine::Bsim3v32],
        optional: &[],
        entry: Some(Entry::Include("libs.tech/ngspice/models/ip62_models")),
        provenance: Provenance::ShuttleUnverified,
    },
];

impl Kit {
    pub const ALL: [Kit; KITS.len()] = {
        let mut kits = [Self::Bsim4Ecl; KITS.len()];
        let mut i = 0;
        while i < kits.len() {
            assert!(KITS[i].kit as usize == i);
            kits[i] = KITS[i].kit;
            i += 1;
        }
        kits
    };
    pub const SKY_INDEX: &str = "models/sky130.lib.spice";
    pub const GF_INDEX: &str = "sm141064.ngspice";

    pub fn spec(self) -> &'static KitSpec {
        &KITS[self as usize]
    }

    pub fn named(name: &str) -> Option<Self> {
        KITS.iter().find(|k| k.matches(name)).map(|k| k.kit)
    }

    pub fn library(name: &str, section: bool) -> Option<Self> {
        KITS.iter()
            .find(|k| match k.entry {
                Some(Entry::Lib(index, aliases)) if section => {
                    k.matches(name)
                        || index.eq_ignore_ascii_case(name)
                        || aliases.iter().any(|a| a.eq_ignore_ascii_case(name))
                }
                Some(Entry::Include(index)) if !section => {
                    k.matches(name) || index.rsplit('/').next().unwrap().eq_ignore_ascii_case(name)
                }
                _ => false,
            })
            .map(|k| k.kit)
    }

    pub fn name(self) -> &'static str {
        self.spec().name
    }

    /// Primary descriptor retained for single-engine callers and doctor v1.
    pub fn engine(self) -> Engine {
        self.spec().required[0]
    }

    // open_pdks corner files may reach from libs.tech into libs.ref.
    // Keep that whole layout relative to the selected variant root.
    pub fn open_pdks_index(self) -> Option<&'static str> {
        match self {
            Self::Sky130 => Some("libs.tech/ngspice/sky130.lib.spice"),
            Self::Gf180 => Some("libs.tech/ngspice/sm141064.ngspice"),
            _ => None,
        }
    }

    pub fn installed_index(self, cards: &Path) -> Result<&'static str> {
        let index = self.index().ok_or("kit has no index")?;
        let Some(nested) = self.open_pdks_index() else {
            return Ok(index);
        };
        let path = cards.join(index);
        check_dir_path(cards, path.parent().unwrap())?;
        if super::regular_file(&path)? {
            return Ok(index);
        }
        check_dir_path(cards, cards.join(nested).parent().unwrap())?;
        Ok(nested)
    }

    pub fn index(self) -> Option<&'static str> {
        match self.spec().entry? {
            Entry::Lib(index, _) | Entry::Include(index) => Some(index),
        }
    }
}

impl Pin {
    // Older local trees and prebuilt bundles may omit upstream sources
    // and licenses. Check any that are supplied against the registry.
    pub fn verify_if_present(&self, root: &Path) -> Result<bool> {
        let path = root.join(self.path);
        check_dir_path(root, path.parent().unwrap())?;
        if !super::regular_file(&path)? {
            return Ok(false);
        }
        self.verify(&path)?;
        Ok(true)
    }

    fn verify(&self, path: &Path) -> Result<()> {
        self.verify_from(path, std::path::absolute(path)?.display())
    }

    // Hash the staged bytes, but identify the input the user can replace.
    fn verify_from(&self, path: &Path, source: impl std::fmt::Display) -> Result<()> {
        require_file(path)?;
        if sha256_file(path)? != self.sha256 {
            return Err(format!("{source}: SHA-256 mismatch").into());
        }
        Ok(())
    }

    pub fn copy_verified(&self, src: &Path, dest: &Path) -> Result<()> {
        require_file(src)?;
        fs::copy(src, dest)?;
        self.verify_from(dest, std::path::absolute(src)?.display())
    }
}

impl KitSpec {
    fn matches(&self, name: &str) -> bool {
        self.name.eq_ignore_ascii_case(name)
            || self.aliases.iter().any(|s| s.eq_ignore_ascii_case(name))
    }

    pub fn archive(&self) -> Option<Pin> {
        matches!(self.source, Source::Archive { .. }).then(|| self.files[0])
    }

    pub fn pins(&self) -> impl Iterator<Item = Pin> + '_ {
        std::iter::once(self.license).chain(self.files.iter().copied())
    }

    pub fn verify_snapshot(&self, cards: &Path) -> Result<()> {
        super::require_dir(cards)?;
        for pin in self.pins() {
            let path = cards.join(pin.path);
            check_dir_path(cards, path.parent().unwrap())?;
            pin.verify(&path)?;
        }
        Ok(())
    }

    /// The checkout is data only. Do not copy its manifest, execute startup
    /// scripts or discover native libraries next to untrusted model cards.
    pub fn stage_snapshot(&self, root: Option<&Path>, cards: &Path) -> Result<()> {
        let Source::Github(base) = self.source else {
            return Err("kit has no upstream snapshot".into());
        };
        for pin in self.pins() {
            let dest = cards.join(pin.path);
            fs::create_dir_all(dest.parent().unwrap())?;
            if let Some(root) = root {
                let src = root.join(pin.path);
                check_dir_path(root, src.parent().unwrap())?;
                pin.copy_verified(&src, &dest)?;
            } else {
                let url = format!("{base}/{}/{}/{}", self.upstream, self.revision, pin.path);
                download(&url, &dest)?;
                pin.verify_from(&dest, url)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdk_install::{check_digest, check_relative};
    use std::collections::BTreeSet;

    #[test]
    fn registry_names_and_pins_are_unique_and_match_release_locks() -> Result<()> {
        let mut names = BTreeSet::new();
        for spec in KITS {
            assert!(std::ptr::eq(spec.kit.spec(), spec));
            for name in std::iter::once(&spec.name).chain(spec.aliases) {
                assert!(names.insert(name.to_ascii_lowercase()));
                assert_eq!(Kit::named(name), Some(spec.kit));
            }
            let mut engines = BTreeSet::new();
            assert!(!spec.required.is_empty());
            for e in spec.required.iter().chain(spec.optional) {
                assert!(engines.insert(e));
            }
            let mut files = BTreeSet::new();
            for pin in spec.pins() {
                check_relative(pin.path)?;
                check_digest(pin.sha256)?;
                assert!(files.insert(pin.path.to_ascii_lowercase()));
                if spec.kit == Kit::Asap7 {
                    assert!(include_str!("../../pdk/asap7.sha256")
                        .lines()
                        .any(|line| line == format!("{}  asap7/{}", pin.sha256, pin.path)));
                }
            }
            if let Some(archive) = spec.archive() {
                assert!(include_str!("../../pdk/archives.lock")
                    .lines()
                    .any(|line| line == format!("{} {}", archive.sha256, archive.path)));
            }
        }
        Ok(())
    }

    #[test]
    fn tr1um_snapshot_checks_missing_and_changed_model_after_valid_license() -> Result<()> {
        const MODEL: Pin = pin(
            "models/test.lib",
            "24ceacfec0386d403536182e5aeba259041d8d06b4de6f8af3dbb8c5b5d4c77c",
        );
        let spec = KitSpec {
            source: Source::Github("unused"),
            license: pin(
                "LICENSE",
                "3a427a45a5dd0b6ae06b4dd1937bb357971ffe18ccbfc81f0c49eb55ae27458e",
            ),
            files: &[MODEL],
            ..*Kit::Tr1um.spec()
        };
        let root = crate::test_dir::create("tr1um");
        let cards = root.join("cards");
        fs::create_dir(root.join("models"))?;
        fs::write(root.join("LICENSE"), "test license\n")?;
        let model = root.join(MODEL.path);
        fs::write(&model, "* model\n")?;
        spec.stage_snapshot(Some(&root), &cards)?;
        spec.verify_snapshot(&cards)?;

        fs::write(&model, "* changed\n")?;
        let err = spec.stage_snapshot(Some(&root), &cards).unwrap_err();
        assert_eq!(
            err.to_string(),
            format!(
                "{}: SHA-256 mismatch",
                std::path::absolute(&model)?.display()
            )
        );
        let err = spec.verify_snapshot(&cards).unwrap_err();
        assert!(err.to_string().contains("test.lib: SHA-256 mismatch"));
        fs::remove_file(cards.join(MODEL.path))?;
        let err = spec.verify_snapshot(&cards).unwrap_err();
        assert!(err.to_string().contains("test.lib"));
        fs::remove_dir_all(root)?;
        Ok(())
    }

    #[test]
    fn tr1um_is_an_include_with_two_required_revisions() {
        let spec = Kit::Tr1um.spec();
        assert_eq!(spec.provenance, Provenance::ShuttleUnverified);
        assert_eq!(spec.spdx, "Apache-2.0");
        assert_eq!(spec.license.path, "LICENSE");
        assert_eq!(spec.files.len(), 6);
        assert!(spec
            .files
            .iter()
            .any(|file| Some(file.path) == spec.kit.index()));
        assert!(spec.required == [Engine::Bsim3, Engine::Bsim3v32]);
        assert_eq!(Kit::library("tr1um", false), Some(Kit::Tr1um));
        assert_eq!(Kit::library("ip62_models", false), Some(Kit::Tr1um));
        assert_eq!(Kit::library("tr1um", true), None);
        assert_eq!(Kit::library("sky130B", false), None);
    }
}
