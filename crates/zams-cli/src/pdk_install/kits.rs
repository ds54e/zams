//! Named kits are compiled into the CLI. A checkout can supply bytes, never
//! additional URLs, engine requirements, digests or code to execute.
use super::{check_dir_path, download, require_file, sha256_file, Engine, Result};
use std::{
    fs,
    path::{Path, PathBuf},
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kit {
    Bsim4Ecl,
    Sky130,
    Gf180,
    Sg13,
    Sg13Cmos5l,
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
    // Git stores the target text for shared models. The installed bytes
    // must always match sha256, even when the checkout has a real link.
    pub link_sha256: Option<&'static str>,
}

const fn pin(path: &'static str, sha256: &'static str) -> Pin {
    Pin {
        path,
        sha256,
        link_sha256: None,
    }
}

const fn shared_model(path: &'static str, link_sha256: &'static str, sha256: &'static str) -> Pin {
    Pin {
        path,
        sha256,
        link_sha256: Some(link_sha256),
    }
}

#[derive(Clone, Copy)]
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
    // The first directory is the upstream location, followed by local layouts.
    Github {
        directories: &'static [&'static str],
    },
}

#[derive(Clone, Copy)]
pub enum Entry {
    Lib(&'static str, &'static [&'static str]),
    Include(&'static str),
    LibWithDefault {
        index: &'static str,
        section: &'static str,
    },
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
const IHP_LICENSE: Pin = pin(
    "LICENSE",
    "c71d239df91726fc519c6eb72d318ec65820627232b2f796219e87dcf35d0ab4",
);
const CMOS_MODELS: &str = "ihp-sg13cmos5l/libs.tech/ngspice/models";
const G2_MODELS: &str = "ihp-sg13g2/libs.tech/ngspice/models";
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
        license: IHP_LICENSE,
        spdx: "Apache-2.0",
        required: &[Engine::Psp103],
        optional: &[Engine::Vbic],
        entry: Some(Entry::Lib("cornerMOSlv.lib", &[])),
        provenance: Provenance::ShuttleUnverified,
    },
    KitSpec {
        kit: Kit::Sg13Cmos5l,
        name: "sg13cmos5l",
        aliases: &["ihp-sg13cmos5l"],
        upstream: IHP,
        revision: IHP_REF,
        source: Source::Github {
            directories: &[CMOS_MODELS, "libs.tech/ngspice/models", "models", ""],
        },
        files: &[
            pin(
                "cap_cmomf.lib",
                "4704625f619ad55a0728ccd0b7c902155a974805833d1874901bd2262c642a5e",
            ),
            pin(
                "cap_cmomi.lib",
                "ea8e1e2b2efcb072c0b516138f4ef1900691d217b7f1d8a7e810efe2de5d5e9a",
            ),
            pin(
                "cornerCAP.lib",
                "6813c423f6669bf03f0e7fddda5f032ba6ec7e94b6ed1c4bf117311ed0cdb1d1",
            ),
            pin(
                "cornerDIO.lib",
                "52556bd7acaf9c004540747b6e2bcd94c4bb2fb54ad59d2a42953902412eda5e",
            ),
            shared_model(
                "cornerMOSCAP.lib",
                "7f16cd326bdf1119986b9ab6c55910e5916a9927edc2522aaffe80fcf07536d7",
                "68f3fc5450d6185cc45360662a0ca9d2640a31db3a082bc2af7ec589d2bfd807",
            ),
            shared_model(
                "cornerMOShv.lib",
                "0f249c640d714bc328aa65ac9285d1581b43cd278bdbee9b6b059fad7321c00a",
                "5a1f862dc304fdfe2fb9758b15d54809a688d83c3ce981dad2e8473b3e93481a",
            ),
            shared_model(
                "cornerMOSlv.lib",
                "cc1006640cd69609ddbc9a79dfadfb9ea7866b6381429b6e28a862cd397375d2",
                "03d505847c880d233b341be115a1e5460edf4d8e9b3e8a7df791a52fa4455d67",
            ),
            pin(
                "cornerPNP.lib",
                "c47c8ae5550bab99885ec179c6e583bfcbd1853be788a2fc7cbc822a3e02e9d4",
            ),
            shared_model(
                "cornerRES.lib",
                "09f5638e07f1db6399257f4ab8c39a79862d9c33ca38a8724019ad4ab0d5d4bd",
                "e0432415be26b0e530ea1acea44000c42d65904b406955464e4a7f97e95bfa2c",
            ),
            pin(
                "diodes.lib",
                "1674bd548fb948f066b9ee16d524e67e132ecaa2a6ad070859880b3b17068d54",
            ),
            shared_model(
                "resistors_mod.lib",
                "ae831a7bc5f0273667a93fd0cae07d8c55e92ec6f2d0c4b51b31182c472d1ac1",
                "b79812f31c7b757013a872fe419ad8c1cea3416f77f82826ac3ba34a4506e60d",
            ),
            shared_model(
                "resistors_stat.lib",
                "86e0f721b8eb5c1841bc5dbbe5007eb7eec72a84c6560fca42ab1fe7de88d8fc",
                "15b87c1af76d3a010ec28bf56f9a6f2f0c2874f95bc8f42dafba91f580380b02",
            ),
            pin(
                "sg13cmos5l_pnpMPA_mod.lib",
                "0283ad85c094dd1e1be635c5b405c4d4c96ac053423781f25e702bdfbcadaeaa",
            ),
            pin(
                "sg13cmos5l_pnpMPA_stat.lib",
                "f8ec3f58c793d065028823248f2fee95cec2d69aceca1fb7dae0203bdc0680ad",
            ),
            shared_model(
                "sg13g2_bondpad.lib",
                "c3a201bcb2ada9131939231ba3deabd23ccd9b7b418fa023e4eee051c9cfc164",
                "19b3edd62d507bfaf03633b3dc3e89b4ab4d43187a309e8fc665cc5af28a0a4f",
            ),
            shared_model(
                "sg13g2_esd.lib",
                "95b03678fff6a9b5424dd230b97551fa205595bf86ccb03d5f937728396bc169",
                "4a4fb26a87f64bc6ed807f161cc7b3afaeb8d5ca7230b08ebba728e805caa925",
            ),
            shared_model(
                "sg13g2_moscap_mismatch.lib",
                "5a7e6b2ceeb51c0095b74bd3b4189a0dfb015c8a3e23b0e8c5186c19fefc8c81",
                "347786491f820dc1b74720f543dea2ec2d84ee0c3c8bafd8bb334563bd4487da",
            ),
            shared_model(
                "sg13g2_moscap_mod.lib",
                "6c9b2da2a7954c0c1b988a05d0eff685822baa5defdb512f529f73ce15087bc8",
                "4873c91eb09fbd167d3239683535d7cb72c6a66ff7419a08ef2817e80c4d2f8d",
            ),
            shared_model(
                "sg13g2_moscap_mod_mismatch.lib",
                "669ef580f78dc951bdee83051847f03137d1fce49a2bc1e53af0a543831ae777",
                "a8f5c79bb5327569e6fb7fdc3c4e64995f817fbdbc00931f4e3b19151d0cf112",
            ),
            shared_model(
                "sg13g2_moscap_parm.lib",
                "7ae9c9d371a198db7d3b0b474a38d033de74ef7bd7879f4d6e976dfcaab96d95",
                "52e62c52e7097b3da032ba44127dd478821ee5263b065621f5cf45fc7ffc0490",
            ),
            shared_model(
                "sg13g2_moscap_stat.lib",
                "0018f33dd54d2ab9a7706b50b03c7fdead2dcb328bcfdc5ec8649435da6b3131",
                "38bb882ac751c3e33da6deeb55d00a7526f2057ad3baab9b4f91945361dff817",
            ),
            shared_model(
                "sg13g2_moshv_mismatch.lib",
                "d3d63ecd8215adb9f25dc52586de7bc14ee97d72dab8ab75f459a8d8c08c64a2",
                "2e9612bdb8252c281f422511039dc9b3ea983892aec89f8ef3361592e68fed09",
            ),
            shared_model(
                "sg13g2_moshv_mod.lib",
                "643edd41d32b300f1f7b04c0804abfd057ccbcfdfa53688b0127f525a8a25971",
                "58ce3084c253f2d3753c3b95386e8f4b81dcadfed4f4503dce56862a556c3328",
            ),
            shared_model(
                "sg13g2_moshv_mod_mismatch.lib",
                "af32612402b6cf0cbd815e33fd141de39e9a0bdc5f643b157bba5ad62a6a3f64",
                "75c30f6975aad4cfe95af7c80fcea142ab0df6c9d7667c09120c7d0c9b814801",
            ),
            shared_model(
                "sg13g2_moshv_parm.lib",
                "d60c8b199485a7b5ac482a929a4bf204d03da0f5053ed541dfbfd0fc3c91cd96",
                "eea5bbed39184cb1e2654ae29425a9ed6ee2f2341d6cb76c472591c75237bd35",
            ),
            shared_model(
                "sg13g2_moshv_stat.lib",
                "be6a0b53f7c10b975a62e67b56d33294739c0778b9c36a0c1d825aacc459318d",
                "cd30f22637e41fdbbaba506ebe0f17746b8438027e4651a7a87b241a39d68903",
            ),
            shared_model(
                "sg13g2_moslv_mismatch.lib",
                "0e2afac3506159ec0105648a9216c7b07e93d656bb058eb1ccfa3a88f06ea340",
                "2d3251e2d42eadb0f8af152a4915fdc60a68bceb95a2d17a52f90cfb34b7e63e",
            ),
            shared_model(
                "sg13g2_moslv_mod.lib",
                "913b750b1c9137d14406101ccfb390ddac565c82be3ced513d30b40d7cc183b6",
                "84ec57080b9dd4666417f05db6f7b34c8dd3f12118929f9b308018613bece16e",
            ),
            shared_model(
                "sg13g2_moslv_mod_mismatch.lib",
                "ade06af7a605584202c33f572a8781de725c133347e9e2d64196a5eae2ea018c",
                "fac66b4344da4e31dece9a95c32d7af5aac7b40a60b4e029201e1904fb4e8acd",
            ),
            shared_model(
                "sg13g2_moslv_parm.lib",
                "637280ee112702c9a600e944c89ec6d6b00fc64cbdb7410b1da23ebf47977fe0",
                "cbf10b8453a18bb70b8ad0d6e40faa0937338e699b5460947a94900db6c92a6e",
            ),
            shared_model(
                "sg13g2_moslv_stat.lib",
                "7c6279d73ea3dcf0b1661004e81c1ed266f25b9bddcb2edd911d2f1574bb3b1e",
                "8d807e0ae41be381e655bf51f0eecf72269c8eaa022a2da59a1c90b0772e229a",
            ),
            shared_model(
                "sg13g2_svaricaphv_mod.lib",
                "5509c86f431c4e7df3ce1ed922d2f6f500a1b168a4af5b573331aeaf5bdc7607",
                "b6ae39c7334c75c222ecdee9d6b04c9be48657e91351429aebac47d1192a9abb",
            ),
            shared_model(
                "sg13g2_svaricaphv_mod_mismatch.lib",
                "c999a3e8c46be92714d0a5bd6088412dac10d1da94d1fb958ae2291edc8aa4e5",
                "064e1c751508149f2674914c1791c418195c55fff7d82236d20c2c79f49030fe",
            ),
        ],
        license: IHP_LICENSE,
        spdx: "Apache-2.0",
        required: &[Engine::Psp103],
        optional: &[],
        entry: Some(Entry::LibWithDefault {
            index: "cornerMOSlv.lib",
            section: "mos_tt",
        }),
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
        source: Source::Github { directories: &[""] },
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
                // Keep the bare cornerMOSlv.lib spelling with SG13G2.
                Some(Entry::LibWithDefault { .. }) => k.matches(name),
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
            Entry::Lib(index, _) | Entry::Include(index) | Entry::LibWithDefault { index, .. } => {
                Some(index)
            }
        }
    }
}

impl Pin {
    fn copy(&self, root: &Path, dest: &Path) -> Result<String> {
        let src = root.join(self.path);
        check_dir_path(root, src.parent().unwrap())?;
        if self.link_sha256.is_some() && src.is_symlink() {
            // Read the Git blob without ever following a checkout symlink.
            let link = fs::read_link(&src)?;
            fs::write(dest, link.as_os_str().as_encoded_bytes())?;
        } else {
            require_file(&src)?;
            fs::copy(&src, dest)?;
        }
        Ok(std::path::absolute(&src)?.display().to_string())
    }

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
        let Source::Github { directories } = self.source else {
            return Err("kit has no upstream snapshot".into());
        };
        let local = root
            .map(|root| snapshot_layout(root, directories))
            .transpose()?;
        let fetch = |dir: &str, pin: Pin, dest: &Path| -> Result<String> {
            let prefix = if dir.is_empty() {
                String::new()
            } else {
                format!("{dir}/")
            };
            let url = format!(
                "https://raw.githubusercontent.com/{}/{}/{prefix}{}",
                self.upstream, self.revision, pin.path
            );
            download(&url, dest)?;
            Ok(url)
        };
        for pin in self.pins() {
            let dest = cards.join(pin.path);
            fs::create_dir_all(dest.parent().unwrap())?;
            let license = pin.path == self.license.path;
            let mut source = if let Some((root, models)) = &local {
                pin.copy(if license { root } else { models }, &dest)?
            } else {
                fetch(if license { "" } else { directories[0] }, pin, &dest)?
            };
            // Raw GitHub and checkouts with symlinks disabled supply link
            // text. Only the exact pinned blob authorizes a shared file.
            if matches!(pin.link_sha256, Some(link) if sha256_file(&dest)? == link) {
                if let Some((_, models)) = &local {
                    let repo = checkout_root(models, CMOS_MODELS).ok_or_else(|| {
                        format!("{} requires the IHP checkout or a resolved model", pin.path)
                    })?;
                    let shared = repo.join(G2_MODELS);
                    check_dir_path(repo, &shared)?;
                    pin.copy_verified(&shared.join(pin.path), &dest)?;
                    continue;
                }
                source = fetch(G2_MODELS, pin, &dest)?;
            }
            pin.verify_from(&dest, source)?;
        }
        Ok(())
    }
}

fn checkout_root<'a>(dir: &'a Path, suffix: &str) -> Option<&'a Path> {
    dir.ancestors()
        .nth(Path::new(suffix).components().count())
        .filter(|_| dir.ends_with(suffix))
}

// Select one layout before inspecting any model. A missing file in that
// layout must never be filled from another variant or a flatter directory.
fn snapshot_layout(root: &Path, directories: &[&str]) -> Result<(PathBuf, PathBuf)> {
    let root = std::path::absolute(root)?;
    super::require_root(&root)?;
    let mut models = root.clone();
    for dir in directories {
        let candidate = root.join(dir);
        check_dir_path(&root, &candidate)?;
        if candidate.try_exists()? {
            super::require_dir(&candidate)?;
            models = candidate;
            break;
        }
    }
    let mut license = root.as_path();
    if directories[0] == CMOS_MODELS && !super::regular_file(&license.join("LICENSE"))? {
        // A direct --from models/ may still be inside a checkout.
        if let Some(parent) = checkout_root(license, "libs.tech/ngspice/models")
            .or_else(|| checkout_root(license, "models"))
        {
            license = parent;
        }
        if let Some(repo) = checkout_root(license, "ihp-sg13cmos5l") {
            if !super::regular_file(&license.join("LICENSE"))? {
                license = repo;
            }
        }
    }
    Ok((license.to_owned(), models))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdk_install::{check_digest, check_relative, hex, sha256_bytes};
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
    fn sg13cmos5l_has_distinct_names_and_pinned_shared_models() {
        let kit = Kit::Sg13Cmos5l;
        let spec = kit.spec();
        for name in ["sg13cmos5l", "ihp-sg13cmos5l", "IHP-SG13CMOS5L"] {
            assert_eq!(Kit::named(name), Some(kit));
            assert_eq!(Kit::library(name, true), Some(kit));
            assert_eq!(Kit::library(name, false), Some(kit));
        }
        assert_eq!(Kit::library("cornerMOSlv.lib", true), Some(Kit::Sg13));
        assert_eq!(Kit::library("ihp-sg13g2", false), None);
        assert_eq!(spec.provenance, Provenance::ShuttleUnverified);
        assert!(spec.required == [Engine::Psp103]);
        assert!(spec.optional.is_empty());
        assert_eq!(spec.spdx, "Apache-2.0");
        assert_eq!(spec.files.len(), 33);
        let mut shared = 0;
        for pin in spec.files {
            if let Some(link) = pin.link_sha256 {
                let target = format!("../../../../{G2_MODELS}/{}", pin.path);
                assert_eq!(link, hex(&sha256_bytes(target.as_bytes())));
                shared += 1;
            }
        }
        assert_eq!(shared, 25);
    }

    #[test]
    fn sg13cmos5l_resolves_only_pinned_links_and_checks_the_target() -> Result<()> {
        const MODEL: Pin = shared_model(
            "cornerMOSlv.lib",
            "cc1006640cd69609ddbc9a79dfadfb9ea7866b6381429b6e28a862cd397375d2",
            "24ceacfec0386d403536182e5aeba259041d8d06b4de6f8af3dbb8c5b5d4c77c",
        );
        let spec = KitSpec {
            license: pin(
                "LICENSE",
                "3a427a45a5dd0b6ae06b4dd1937bb357971ffe18ccbfc81f0c49eb55ae27458e",
            ),
            files: &[MODEL],
            ..*Kit::Sg13Cmos5l.spec()
        };
        let root = crate::test_dir::create("sg13cmos5l");
        let cards = root.join("cards");
        let models = root.join(CMOS_MODELS);
        let shared = root.join(G2_MODELS);
        fs::create_dir_all(&models)?;
        fs::create_dir_all(&shared)?;
        fs::write(root.join("LICENSE"), "test license\n")?;
        let model = models.join(MODEL.path);
        let target = shared.join(MODEL.path);
        fs::write(&target, "* model\n")?;
        let stage = || spec.stage_snapshot(Some(&root), &cards);
        assert!(stage().is_err()); // No fallback to a same-named sibling.
        fs::write(&model, "* changed\n")?;
        assert_eq!(
            stage().unwrap_err().to_string(),
            format!(
                "{}: SHA-256 mismatch",
                std::path::absolute(&model)?.display()
            )
        );
        let link = format!("../../../../{G2_MODELS}/{}", MODEL.path);
        fs::write(&model, &link)?;
        stage()?;
        assert_eq!(fs::read(cards.join(MODEL.path))?, b"* model\n");
        #[cfg(unix)]
        {
            fs::remove_file(&model)?;
            std::os::unix::fs::symlink(&target, &model)?;
            assert!(stage().is_err());
            fs::remove_file(&model)?;
            std::os::unix::fs::symlink(&link, &model)?;
            stage()?;
            assert!(!cards.join(MODEL.path).is_symlink());
        }
        fs::write(&target, "* changed\n")?;
        assert_eq!(
            stage().unwrap_err().to_string(),
            format!(
                "{}: SHA-256 mismatch",
                std::path::absolute(&target)?.display()
            )
        );
        fs::remove_file(&model)?;
        fs::write(&model, "* model\n")?;
        for dir in [&root, &root.join("ihp-sg13cmos5l"), &models] {
            spec.stage_snapshot(Some(dir), &cards)?;
            spec.verify_snapshot(&cards)?;
        }
        fs::remove_dir_all(root)?;
        Ok(())
    }

    #[test]
    fn tr1um_snapshot_checks_missing_and_changed_model_after_valid_license() -> Result<()> {
        const MODEL: Pin = pin(
            "models/test.lib",
            "24ceacfec0386d403536182e5aeba259041d8d06b4de6f8af3dbb8c5b5d4c77c",
        );
        let spec = KitSpec {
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
