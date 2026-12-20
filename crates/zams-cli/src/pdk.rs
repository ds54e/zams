//! Offline PDK installation. A kit receipt is the last file replaced on update.
use crate::compile::tool_path;
use crate::deck::LibraryRequest;
use crate::{compile, env_compat, osdi_dir, quoted, Result, Scratch, SpiceDeck};
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
    process::Command,
};
use zams_osdi::OsdiLibrary;

const HELP: &str = "Usage: zams pdk doctor [--format json]
       zams pdk inspect --osdi FILE [--format csv|json]
       zams pdk install {sg13g2,sky130,gf180mcu,bsim4-ecl} [--from DIR]

Inspect loads trusted native libraries and lists their operating-point outputs
in descriptor order. Repeat --osdi to inspect multiple libraries.
Install from a trusted offline bundle (default ZAMS_OSDI_DIR). Python 3 stages
prebuilt OSDI (requires pdk_manifest.json or .osdi.sha256) or builds PSP103
with pinned OpenVAF-R and Berkeley BSIM4 with a C compiler.
The cache uses ZAMS_CACHE_DIR or zams/osdi under XDG_CACHE_HOME, Windows LOCALAPPDATA or ~/.cache.
Use .lib sg13g2 mos_tt, .lib sky130 tt or .lib gf180mcu typical with model cards.
Standalone SKY130 and GF180MCU cards can reuse an installed bsim4-ecl engine.
Explicit --osdi and pre_osdi libraries take precedence.";

const KITS: [&str; 4] = ["sg13g2", "sky130", "gf180mcu", "bsim4-ecl"];
const GF_INDEX: &str = "sm141064.ngspice";
const STAGE: &str = include_str!("../pdk/stage.py");
pub(super) const SKY_INDEX: &str = "models/sky130.lib.spice";

fn python_bin() -> &'static str {
    if cfg!(windows) {
        "python"
    } else {
        "python3"
    }
}

fn card_index(kit: &str) -> &'static str {
    match kit {
        "sg13g2" => "cornerMOSlv.lib",
        "gf180mcu" => GF_INDEX,
        _ => SKY_INDEX,
    }
}

fn model(kit: &str) -> (&'static str, &'static str) {
    if kit == "sg13g2" {
        ("psp103.osdi", "PSP103VA")
    } else {
        ("bsim4_ecl.osdi", "bsim4_ecl")
    }
}

fn cache() -> Result<PathBuf> {
    Ok(compile::cache_dir(&Default::default())?.join("pdk"))
}

struct Installed {
    path: PathBuf,
    digest: String,
    cards: Option<PathBuf>,
}

fn installed(base: &Path, kit: &str) -> Result<Option<Installed>> {
    let file = base.join(kit);
    let text = match fs::read_to_string(&file) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        other => other?,
    };
    let valid = |s: &str| s.len() == 64 && s.bytes().all(|c| c.is_ascii_hexdigit());
    let (digest, cards) = text
        .trim()
        .split_once(' ')
        .filter(|(d, c)| valid(d) && (*c == "-" || valid(c)))
        .ok_or_else(|| format!("invalid PDK receipt {}", file.display()))?;
    Ok(Some(Installed {
        path: base.join(digest).join(model(kit).0),
        digest: digest.into(),
        cards: (cards != "-").then(|| base.join(cards)),
    }))
}

pub(super) fn library(file: &str) -> Result<Option<PathBuf>> {
    let kit = match file.to_ascii_lowercase().as_str() {
        "sg13g2" | "cornermoslv.lib" => "sg13g2",
        "sky130" | "sky130.lib.spice" => "sky130",
        "gf180mcu" | "gf180mcu.lib.spice" | "gf180mcu.lib" | GF_INDEX => "gf180mcu",
        _ => return Ok(None),
    };
    let cards = installed(&cache()?, kit)?.and_then(|entry| entry.cards);
    if cards.is_none() {
        return Err(format!(
            "cannot open include {file}: run zams pdk install {kit} --from DIR with model cards"
        )
        .into());
    }
    Ok(cards.map(|dir| dir.join(card_index(kit))))
}

// While large corner files are being hashed, prime the OSDI reader's
// byte-for-byte receipt for the installed engine. This never loads code or
// marks a path verified. bind() still selects the provider, checks the
// sidecar and receipt, and the reader rechecks every byte before reuse.
pub(super) fn prefetch_engine(index: &Path) -> Option<()> {
    let base = cache().ok()?;
    let kit = installed(&base, "sky130").ok()??;
    if kit.cards?.join(SKY_INDEX) != index {
        return None;
    }
    let path = installed(&base, "bsim4-ecl")
        .ok()?
        .map_or(kit.path, |entry| entry.path);
    compile::osdi_sha256(&path).ok()?;
    Some(())
}

fn check_sidecar(path: &Path, digest: &str) -> Result<()> {
    let recorded = fs::read_to_string(path.with_added_extension("sha256"))
        .map_err(|e| format!("cannot verify SHA-256 for {}: {e}", path.display()))?;
    // A sidecar may end in LF or CRLF. Only the digest belongs in the cache path.
    if !recorded.lines().eq([digest]) {
        return Err(format!("PDK SHA-256 mismatch for {}", path.display()).into());
    }
    Ok(())
}

fn checked_digest(path: &Path) -> Result<String> {
    let digest = compile::osdi_sha256(path)?;
    check_sidecar(path, &digest)?;
    Ok(digest)
}

fn verify(path: &Path, digest: &str) -> Result<()> {
    if checked_digest(path)? != digest {
        return Err(format!("PDK SHA-256 mismatch for {}", path.display()).into());
    }
    Ok(())
}

// Resolve after the active corner, hierarchy and geometry bins have been selected.
pub(super) fn bind(
    deck: &SpiceDeck,
    explicit: &[std::sync::Arc<zams_osdi::OsdiLibrary>],
) -> Result<Vec<LibraryRequest>> {
    let mut providers = Vec::new();
    let mut needed = BTreeSet::new();
    for e in deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'm' | 'n'))
    {
        if let Some(card) = deck.models.get(&e.args[0]) {
            if card.model_type.eq_ignore_ascii_case("psp103va") {
                needed.insert("sg13g2");
            } else if card.model_type.eq_ignore_ascii_case("bsim4_ecl") {
                needed.insert("bsim4-ecl");
            }
            if needed.len() == 2 {
                break;
            }
        }
    }
    for kit in needed {
        // An explicit provider takes precedence only for its own descriptors.
        if explicit.iter().any(|lib| {
            lib.model_names()
                .any(|name| name.eq_ignore_ascii_case(model(kit).1))
        }) {
            continue;
        }
        let base = cache()?;
        let mut entry = installed(&base, kit)?;
        if kit == "bsim4-ecl" && entry.is_none() {
            entry = installed(&base, "sky130")?;
            if entry.is_none() {
                entry = installed(&base, "gf180mcu")?;
            }
        }
        if let Some(entry) = entry {
            // Match the installed receipt before handing its digest to the loader.
            check_sidecar(&entry.path, &entry.digest)?;
            providers.push(LibraryRequest {
                path: entry.path.canonicalize()?,
                expected: Some(entry.digest),
            });
        }
    }
    Ok(providers)
}

fn stale_warning(path: &Path, lib: &OsdiLibrary) -> Option<String> {
    if lib.has_time_independent_stamp()
        || !lib
            .model_names()
            .any(|name| name.eq_ignore_ascii_case("bsim4_ecl"))
    {
        return None;
    }
    Some(format!(
        "warning: {} does not export ZAMS_OSDI_TIME_INDEPENDENT_STAMP=1. \
         Transient optimizations (pure_osdi_transient) may be disabled. \
         Run `zams pdk install bsim4-ecl` with an updated bundle.",
        path.display()
    ))
}

pub(super) fn warn_if_stale(path: &Path, lib: &OsdiLibrary) {
    if let Some(warning) = stale_warning(path, lib) {
        eprintln!("{warning}");
    }
}

fn check_descriptor(path: &Path, kit: &str, digest: &str) -> Result<()> {
    let request = LibraryRequest {
        path: path.to_owned(),
        expected: Some(digest.into()),
    };
    let libraries =
        crate::front::ModelRouter::load_libraries(&[request], &Default::default(), |_, _| {})?;
    let lib = &libraries[0];
    let expected = model(kit).1;
    if !lib.model_names().any(|s| s.eq_ignore_ascii_case(expected)) {
        return Err(format!("{}: expected OSDI descriptor {expected}", path.display()).into());
    }
    warn_if_stale(path, lib);
    Ok(())
}

fn publish(stage: &Path, dest: &Path, value: &str) -> Result<()> {
    if fs::read_to_string(dest).as_deref().ok() != Some(value) {
        let tmp = stage.join("record");
        fs::write(&tmp, value)?;
        fs::rename(tmp, dest)?;
    }
    Ok(())
}

fn copy_gf180_models(src: &Path, cards: &Path, index: &Path) -> Result<()> {
    // The cache can itself be under a standalone bundle. Do not descend
    // into it and recursively copy the staging directory into itself.
    let cache = cards.parent().and_then(Path::parent);
    let mut pending = vec![src.to_owned()];
    while let Some(dir) = pending.pop() {
        for entry in fs::read_dir(&dir)? {
            let entry = entry?;
            let path = entry.path();
            let kind = entry.file_type()?; // Does not follow symlinks.
            if kind.is_dir() {
                if Some(path.as_path()) != cache {
                    pending.push(path);
                }
            } else if kind.is_file() && path != index {
                let ext = path
                    .extension()
                    .and_then(|s| s.to_str())
                    .unwrap_or_default();
                if matches!(
                    ext.to_ascii_lowercase().as_str(),
                    "ngspice" | "spice" | "inc" | "lib" | "sp" | "mod" | "model" | "corner"
                ) {
                    let dest = cards.join(path.strip_prefix(src)?);
                    fs::create_dir_all(dest.parent().unwrap())?;
                    fs::copy(path, dest)?;
                }
            }
        }
    }
    Ok(())
}

// Stage the foundry index and its relative model includes before the embedded
// builder fingerprints and publishes the cards. Never import native code from
// the model directory. The engine goes through the usual checksum/ABI checks.
fn stage_gf180(root: &Path, cards: &Path) -> Result<bool> {
    let dirs = [
        "pdk_models/gf180mcu-models/models/ngspice",
        "pdk_models/gf180mcu-models/models",
        "pdk_models/gf180mcu-models",
        "gf180mcu/models",
        "libs.tech/ngspice",
        "models/ngspice",
        "models",
        "",
    ];
    for dir in dirs {
        let src = root.join(dir);
        if src
            .ancestors()
            .take_while(|p| *p != root)
            .any(Path::is_symlink)
        {
            continue;
        }
        for name in [GF_INDEX, "gf180mcu.lib.spice", "gf180mcu.lib"] {
            let index = src.join(name);
            if index.is_symlink() || !index.is_file() {
                continue;
            }
            fs::create_dir(cards)?;
            fs::copy(&index, cards.join(GF_INDEX))?;
            copy_gf180_models(&src, cards, &index)?;
            return Ok(true);
        }
    }
    Ok(false)
}

fn install(kit: &str, root: PathBuf) -> Result<()> {
    let root = root.canonicalize().map_err(|e| {
        format!(
            "bundle {}: {e}, supply --from DIR or set ZAMS_OSDI_DIR",
            root.display()
        )
    })?;
    let base = cache()?;
    fs::create_dir_all(&base)?;
    let base = base.canonicalize()?;
    // A temporary directory can itself be hosted under an outer checkout.
    let temp = std::env::temp_dir();
    let temp = temp.canonicalize().unwrap_or(temp);
    if base
        .ancestors()
        .take_while(|p| *p != temp)
        .any(env_compat::is_source_root)
    {
        return Err("set ZAMS_CACHE_DIR outside the source repository".into());
    }
    let scratch = Scratch::in_dir(&base)?;
    let stage = &scratch.0;
    let object = stage.join("object");
    fs::create_dir(&object)?;
    let builder = stage.join("builder");
    fs::create_dir(&builder)?;
    // Embed the pinned builder so a relocated executable needs no source checkout.
    macro_rules! embed {
        ($($file:literal),*) => {
            $(fs::write(builder.join($file), include_bytes!(concat!("../../zams-osdi/pdk/", $file)))?;)*
        }
    }
    if kit == "sg13g2" {
        fs::write(
            builder.join("osdi-inputs.sha256"),
            include_bytes!("../../../scripts/osdi-inputs.sha256"),
        )?;
    } else {
        embed!(
            "prepare_bsim4_ecl.py",
            "bsim4_ecl.sha256",
            "bsim4_ecl_osdi.c",
            "bsim4_ecl_shim.h"
        );
    }
    let name = model(kit).0;
    let mut command = Command::new(python_bin());
    let has_cards = match kit {
        "gf180mcu" => stage_gf180(&root, &stage.join("cards"))?,
        "sky130" => {
            root.join(SKY_INDEX).is_file()
                || root
                    .join("pdk_models/sky130-models")
                    .join(SKY_INDEX)
                    .is_file()
        }
        _ => false,
    };
    if has_cards
        && !root.join("tarballs/ngspice-47.tar.gz").exists()
        && !root.join(name).exists()
        && !root.join("osdi").join(name).exists()
    {
        let engine = installed(&base, "bsim4-ecl")?.ok_or_else(|| {
            format!(
                "install bsim4-ecl before installing standalone {} cards",
                kit.to_ascii_uppercase()
            )
        })?;
        verify(&engine.path, &engine.digest)?;
        fs::copy(engine.path, object.join(name))?;
        fs::write(
            object.join(name).with_added_extension("sha256"),
            engine.digest,
        )?;
    }
    let output = command
        .args(["-I", "-c", STAGE])
        .args([&root, &base, stage].map(|p| tool_path(p).into_owned()))
        .args([kit, name])
        .arg(concat!(env!("CARGO_MANIFEST_DIR"), "/../zams-osdi/pdk"))
        .output()
        .map_err(|e| format!("running {}: {e}", python_bin()))?;
    if !output.status.success() {
        return Err(format!(
            "install {kit}: {}",
            String::from_utf8_lossy(&output.stderr).trim()
        )
        .into());
    }
    let path = object.join(name);
    // Recheck the staged bytes before loading any native code.
    let digest = checked_digest(&path)?;
    check_descriptor(&path, kit, &digest)?;
    let dest = base.join(&digest);
    let installed_path = dest.join(name);
    // Concurrent installers can publish the same object. Keep a healthy hit
    // untouched, and replace a damaged file only from the validated stage.
    if let Err(e) = fs::rename(&object, &dest) {
        if !dest.is_dir() {
            return Err(e.into());
        }
        if verify(&installed_path, &digest).is_err() {
            fs::rename(&path, &installed_path)?;
            publish(
                stage,
                &installed_path.with_added_extension("sha256"),
                &digest,
            )?;
        }
        let sources = path.with_added_extension("sources.sha256");
        if sources.is_file() {
            publish(
                stage,
                &installed_path.with_added_extension("sources.sha256"),
                &fs::read_to_string(sources)?,
            )?;
        }
    }
    verify(&installed_path, &digest)?;
    let mut cards = "-".to_owned();
    if stage.join("cards").exists() {
        cards = fs::read_to_string(stage.join("cards-key"))?;
        let dest = base.join(&cards);
        if let Err(e) = fs::rename(stage.join("cards"), &dest) {
            if !dest.is_dir() {
                return Err(e.into());
            }
        }
    }
    if stage.join("key").exists() {
        let key = fs::read_to_string(stage.join("key"))?;
        publish(stage, &base.join(format!("build-{key}")), &digest)?;
    }
    publish(stage, &base.join(kit), &format!("{digest} {cards}\n"))?;
    println!("{}", tool_path(&installed_path).display());
    Ok(())
}

fn probe_tool(path: &Path) -> std::io::Result<std::process::Output> {
    let msvc = cfg!(windows)
        && path
            .file_stem()
            .is_some_and(|s| s.eq_ignore_ascii_case("cl"));
    Command::new(tool_path(path).as_os_str())
        .arg(if msvc { "/?" } else { "--version" })
        .output()
}

fn doctor(json: bool) -> Result<()> {
    let base = cache()?;
    let bundle = osdi_dir(None)?;
    let compiler = env_compat::OPENVAF_BIN
        .absolute_path()?
        .unwrap_or_else(|| bundle.join("bin/openvaf-r"));
    let compiler = env_compat::executable_path(compiler);
    let ngspice =
        crate::ngspice_binary(None).unwrap_or_else(|_| env_compat::bundled_ngspice(&bundle));
    let mut tools = Vec::new();
    let mut kits = Vec::new();
    if !json {
        println!(
            "OSDI bundle {}\nPDK cache {}",
            bundle.display(),
            base.display()
        );
    }
    let cc = std::env::var_os("CC");
    for (name, mut path) in [
        ("openvaf", compiler),
        ("ngspice", ngspice),
        (python_bin(), python_bin().into()),
        ("cc", cc.as_deref().unwrap_or("cc".as_ref()).into()),
    ] {
        let mut output = probe_tool(&path);
        if cfg!(windows)
            && name == "cc"
            && cc.is_none()
            && !output.as_ref().is_ok_and(|out| out.status.success())
        {
            path = "cl".into();
            output = probe_tool(&path);
        }
        let ok = output.as_ref().is_ok_and(|out| out.status.success());
        let version = match output {
            Ok(out) => String::from_utf8_lossy(if out.stdout.is_empty() {
                &out.stderr
            } else {
                &out.stdout
            })
            .lines()
            .find(|s| s.contains(|c: char| c.is_alphanumeric()))
            .unwrap_or_default()
            .trim_matches(['*', ' '])
            .to_owned(),
            Err(e) => e.to_string(),
        };
        tools.push(format!(
            r#""{name}":{{"path":{},"ok":{ok},"version":{}}}"#,
            quoted(&path.to_string_lossy()),
            quoted(&version)
        ));
        if !json {
            println!(
                "{name} {} ({}) {version}",
                if ok { "ok" } else { "unavailable" },
                path.display()
            );
        }
    }
    for kit in KITS {
        let mut fields = String::new();
        let result = installed(&base, kit).and_then(|entry| {
            let Some(entry) = entry else { return Ok(false) };
            verify(&entry.path, &entry.digest)?;
            if let Some(cards) = entry.cards {
                let index = cards.join(card_index(kit));
                if !index.is_file() {
                    return Err(format!("missing {}", index.display()).into());
                }
                // Reuse the installer's exact path ordering and JSON encoding.
                let check = Command::new(python_bin())
                    .args(["-I", "-c", STAGE, "--verify-cards"])
                    .arg(tool_path(&cards).as_os_str())
                    .output()
                    .map_err(|e| format!("verifying model cards with {}: {e}", python_bin()))?;
                if !check.status.success() {
                    return Err(String::from_utf8_lossy(&check.stderr)
                        .trim()
                        .to_owned()
                        .into());
                }
                fields = format!(r#","library":{}"#, quoted(&index.to_string_lossy()));
            }
            fields += &format!(
                r#","path":{},"sha256":"{}""#,
                quoted(&entry.path.to_string_lossy()),
                entry.digest
            );
            Ok(true)
        });
        let ready = matches!(result, Ok(true));
        let status = match result {
            Ok(true) => "installed".to_string(),
            Ok(false) => format!("missing, run zams pdk install {kit} --from DIR"),
            Err(e) => format!("invalid: {e}, rerun zams pdk install {kit}"),
        };
        let descriptor = model(kit).1;
        kits.push(format!(
            r#""{kit}":{{"descriptor":"{descriptor}","installed":{},"status":{}{fields}}}"#,
            ready,
            quoted(&status)
        ));
        if !json {
            println!("{kit} ({descriptor}) {status}");
        }
    }
    if json {
        println!(
            r#"{{"schema_version":1,"osdi_dir":{},"cache_dir":{},"tools":{{{}}},"pdks":{{{}}}}}"#,
            quoted(&bundle.to_string_lossy()),
            quoted(&base.to_string_lossy()),
            tools.join(","),
            kits.join(",")
        );
    }
    Ok(())
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let args = args.iter().map(String::as_str).collect::<Vec<_>>();
    match args.as_slice() {
        [] => return Err("missing pdk command (see pdk --help)".into()),
        ["--help" | "-h"] | ["install" | "doctor" | "inspect", "--help" | "-h"] => {
            println!("{HELP}")
        }
        ["inspect", rest @ ..] => {
            let flags =
                crate::parse_flags(rest.iter().map(|s| s.to_string()), &["--osdi", "--format"])?
                    .ok_or(HELP)?;
            return compile::with_inspection_receipts(|| crate::analysis::op::inspect(&flags));
        }
        ["doctor"] => return doctor(false),
        ["doctor", "--format", "json"] => return doctor(true),
        ["install", kit, rest @ ..] if KITS.contains(kit) => {
            let root = match rest {
                [] => osdi_dir(None)?,
                ["--from", dir] if !dir.starts_with('-') && !dir.is_empty() => PathBuf::from(dir),
                _ => return Err(HELP.into()),
            };
            return install(kit, root);
        }
        _ => return Err(HELP.into()),
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gf180_staging_supports_bundle_and_standalone_model_trees() -> Result<()> {
        let dir = Scratch::new()?;
        for (id, (sub, index)) in [
            ("pdk_models/gf180mcu-models/models/ngspice", GF_INDEX),
            ("libs.tech/ngspice", GF_INDEX),
            ("models", "gf180mcu.lib.spice"),
            ("", "gf180mcu.lib"),
        ]
        .into_iter()
        .enumerate()
        {
            let root = dir.0.join(format!("bundle {id}"));
            let src = root.join(sub);
            let cards = dir.0.join(format!("cards {id}"));
            fs::create_dir_all(&src)?;
            assert!(!stage_gf180(&root, &cards)?);
            fs::write(
                src.join(index),
                ".lib typical\n.include design.ngspice\n.endl",
            )?;
            fs::write(src.join("design.ngspice"), ".param value=1")?;
            fs::write(src.join("extra.osdi"), "unused")?;
            assert!(stage_gf180(&root, &cards)?);
            assert_eq!(
                fs::read(cards.join(card_index("gf180mcu")))?,
                fs::read(src.join(index))?
            );
            assert_eq!(
                fs::read_to_string(cards.join("design.ngspice"))?,
                ".param value=1"
            );
            assert!(!cards.join("extra.osdi").exists());
        }
        Ok(())
    }

    #[test]
    fn inspect_paths_keep_windows_prefixes_until_ngspice_conversion() -> Result<()> {
        let drive = r"\\?\C:\Model Kits\部品\psp103.osdi";
        let unc = r"\\?\UNC\host\Shared Models\bsim4_ecl.osdi";
        let relative = r".\Local Models\extra.osdi";
        let flags = crate::parse_flags(
            [
                "--osdi".into(),
                format!("{drive}, {unc}"),
                "--osdi".into(),
                relative.into(),
            ],
            &["--osdi", "--format"],
        )?
        .unwrap();
        let paths: Vec<_> = flags["--osdi"].split(',').collect();
        assert_eq!(paths, [drive, unc, relative]);
        let converted: Vec<_> = paths.into_iter().map(crate::ngspice_windows_path).collect();
        assert_eq!(
            converted,
            [
                "C:/Model Kits/部品/psp103.osdi",
                "//host/Shared Models/bsim4_ecl.osdi",
                "./Local Models/extra.osdi",
            ]
        );
        Ok(())
    }

    #[test]
    fn sg13g2_staging_checks_both_digests_and_fingerprints_cards() -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.join("Model Kits 回路");
        let cache = dir.0.join("local cache");
        let stage = cache.join("install stage");
        let models = root.join("ihp_sg13g2/models");
        for path in [
            root.join("osdi"),
            models.clone(),
            stage.join("builder"),
            stage.join("object"),
        ] {
            fs::create_dir_all(path)?;
        }
        let name = model("sg13g2").0;
        let src = root.join("osdi").join(name);
        let dest = stage.join("object").join(name);
        fs::write(&src, b"offline model\0\xff")?;
        let digest = compile::osdi_sha256(&src)?;
        let sidecar = src.with_added_extension("sha256");
        let index = "cornerMOSlv.lib";
        fs::write(models.join(index), b".include device.lib\r\n")?;
        fs::write(models.join("device.lib"), b"* device parameters\r\n")?;
        fs::write(models.join("notes.txt"), b"unrelated")?;
        let run_stage = || {
            Command::new(python_bin())
                .args(["-I", "-c", STAGE])
                .args([&root, &cache, &stage])
                .args(["sg13g2", name])
                .arg(dir.0.join("no checkout"))
                .output()
        };
        let bad = "0".repeat(64);
        for (manifest, checksum) in [(&bad, &digest), (&digest, &bad), (&digest, &digest)] {
            fs::write(
                root.join("pdk_manifest.json"),
                format!(r#"{{"osdi_libraries":[{{"file":"{name}","sha256":"{manifest}"}}]}}"#),
            )?;
            fs::write(&sidecar, format!("{checksum}\r\n"))?;
            let output = run_stage()?;
            let stderr = String::from_utf8_lossy(&output.stderr);
            if manifest != checksum {
                assert!(!output.status.success());
                assert!(stderr.contains("SHA-256 mismatch"), "{stderr}");
                assert!(!dest.exists());
                assert!(!stage.join("cards").exists());
            } else {
                assert!(output.status.success(), "{stderr}");
            }
        }
        assert_eq!(checked_digest(&dest)?, digest);
        let cards = cache.join(fs::read_to_string(stage.join("cards-key"))?);
        fs::rename(stage.join("cards"), &cards)?;
        for file in [index, "device.lib"] {
            assert_eq!(fs::read(cards.join(file))?, fs::read(models.join(file))?);
        }
        assert!(!cards.join("notes.txt").exists());
        let verify_cards = || {
            Command::new(python_bin())
                .args(["-I", "-c", STAGE, "--verify-cards"])
                .arg(tool_path(&cards).as_os_str())
                .output()
        };
        let output = verify_cards()?;
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        fs::write(cards.join("device.lib"), b"* changed")?;
        let output = verify_cards()?;
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("model card SHA-256 mismatch"));
        Ok(())
    }

    #[test]
    fn windows_crlf_receipts_resolve_model_and_optional_cards_under_cache() -> Result<()> {
        let dir = Scratch::new()?;
        let base = dir.0.join("Local Cache 回路");
        fs::create_dir(&base)?;
        let cards = "a".repeat(64);
        let digest = compile::digest(b"offline model".as_slice())?;
        let path = base.join(&digest).join("bsim4_ecl.osdi");
        fs::create_dir(path.parent().unwrap())?;
        fs::write(&path, b"offline model")?;
        fs::write(path.with_added_extension("sha256"), format!("{digest}\r\n"))?;
        for (kit, key) in [("sky130", cards.as_str()), ("bsim4-ecl", "-")] {
            fs::write(base.join(kit), format!("{digest} {key}\r\n"))?;
            let entry = installed(&base, kit)?.unwrap();
            assert_eq!(entry.path, path);
            assert_eq!(entry.digest, digest);
            assert_eq!(entry.cards, (kit == "sky130").then(|| base.join(&cards)));
            verify(&entry.path, &entry.digest)?;
        }
        Ok(())
    }

    #[test]
    fn digest_accepts_one_line_with_optional_terminator() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("model.osdi");
        fs::write(&path, b"model")?;
        let digest = compile::osdi_sha256(&path)?;
        let sidecar = path.with_added_extension("sha256");
        for ending in ["", "\n", "\r\n"] {
            fs::write(&sidecar, format!("{digest}{ending}"))?;
            assert_eq!(checked_digest(&path)?, digest);
        }
        for extra in [" ", "\r", "\r\n\r\n", "\r\nother"] {
            fs::write(&sidecar, format!("{digest}{extra}"))?;
            assert!(checked_digest(&path).is_err());
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn stale_bsim4_warning_checks_exported_symbols() -> Result<()> {
        let dir = Scratch::new()?;
        let source = dir.0.join("marker.c");
        let path = dir.0.join("bsim4_ecl.osdi");
        let warning = |model: &str, marker: &str| -> Result<_> {
            fs::write(&source, marker)?;
            let status = Command::new("cc")
                .current_dir(env!("CARGO_MANIFEST_DIR"))
                .args(["-shared", "-fPIC", "-I../zams-osdi/tests/osdi_mock"])
                .arg(format!("-DMODEL_NAME=\"{model}\""))
                .arg("tests/pdk/router_model.c")
                .arg(&source)
                .arg("-o")
                .arg(&path)
                .status()?;
            assert!(status.success());
            let libs = crate::front::ModelRouter::load_libraries(
                &[LibraryRequest::from_sidecar(&path, false)?],
                &Default::default(),
                |_, _| {},
            )?;
            Ok(stale_warning(&path, &libs[0]))
        };
        let message = warning("bsim4_ecl", "")?.unwrap();
        assert!(message.contains("bsim4_ecl.osdi"));
        assert!(message.contains("ZAMS_OSDI_TIME_INDEPENDENT_STAMP"));
        assert!(message.contains("pure_osdi_transient"));
        assert!(message.contains("zams pdk install bsim4-ecl"));
        for (suffix, value, stale) in [
            ("CHARGE", 1, true),
            ("STAMP", 0, true),
            ("STAMP", 2, true),
            ("STAMP", 1, false),
        ] {
            let marker = format!("const unsigned ZAMS_OSDI_TIME_INDEPENDENT_{suffix} = {value};");
            assert_eq!(warning("bsim4_ecl", &marker)?.is_some(), stale, "{marker}");
        }
        assert!(warning("PSP103VA", "")?.is_none());
        Ok(())
    }
}
