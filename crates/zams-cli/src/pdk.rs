//! Offline PDK installation. A kit receipt is the last file replaced on update.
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
       zams pdk install {sg13g2,sky130,bsim4-ecl} [--from DIR]

Inspect loads trusted native libraries and lists their operating-point outputs
in descriptor order. Repeat --osdi to inspect multiple libraries.
Install from a trusted offline bundle (default ZAMS_OSDI_DIR). Python 3 stages
prebuilt OSDI (requires pdk_manifest.json or .osdi.sha256) or builds PSP103
with pinned OpenVAF-R and Berkeley BSIM4 with a C compiler.
The cache uses ZAMS_CACHE_DIR or zams/osdi under XDG_CACHE_HOME or ~/.cache.
Use .lib sg13g2 mos_tt or .lib sky130 tt when the bundle includes model cards.
Explicit --osdi and pre_osdi libraries take precedence.";

const KITS: [&str; 3] = ["sg13g2", "sky130", "bsim4-ecl"];
const STAGE: &str = include_str!("../pdk/stage.py");
const SKY_INDEX: &str = "models/sky130.lib.spice";

fn card_index(kit: &str) -> &'static str {
    if kit == "sg13g2" {
        "cornerMOSlv.lib"
    } else {
        SKY_INDEX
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

fn checked_digest(path: &Path) -> Result<String> {
    let recorded = fs::read_to_string(path.with_added_extension("sha256"))
        .map_err(|e| format!("cannot verify SHA-256 for {}: {e}", path.display()))?;
    if compile::osdi_sha256(path)? != recorded {
        return Err(format!("PDK SHA-256 mismatch for {}", path.display()).into());
    }
    Ok(recorded)
}

fn verify(path: &Path, digest: &str) -> Result<()> {
    if checked_digest(path)? != digest {
        return Err(format!("PDK SHA-256 mismatch for {}", path.display()).into());
    }
    Ok(())
}

// Resolve after the active corner, hierarchy and geometry bins have been selected.
pub(super) fn bind(
    deck: &mut SpiceDeck,
    verified: &mut BTreeSet<PathBuf>,
    explicit: &[std::sync::Arc<zams_osdi::OsdiLibrary>],
) -> Result<()> {
    let mut needed = BTreeSet::new();
    for e in deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'm' | 'n'))
    {
        if let Some(card) = deck.models.get(&e.args[0]) {
            match card.model_type.to_ascii_lowercase().as_str() {
                "psp103va" => needed.insert("sg13g2"),
                "bsim4_ecl" => needed.insert("bsim4-ecl"),
                _ => continue,
            };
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
        }
        if let Some(entry) = entry {
            if !verified.contains(&entry.path) {
                verify(&entry.path, &entry.digest)?;
                verified.insert(entry.path.clone());
            }
            deck.libraries.push(entry.path.canonicalize()?);
        }
    }
    Ok(())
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

fn check_descriptor(path: &Path, kit: &str) -> Result<()> {
    let libraries =
        crate::front::ModelRouter::libraries(&[path.to_owned()], &Default::default(), |_, _| {})?;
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
    let mut command = Command::new("python3");
    // A standalone SKY130 model tree can use the installed Berkeley engine.
    if kit == "sky130"
        && (root.join(SKY_INDEX).is_file()
            || root
                .join("pdk_models/sky130-models")
                .join(SKY_INDEX)
                .is_file())
        && !root.join("tarballs/ngspice-47.tar.gz").exists()
        && !root.join(name).exists()
        && !root.join("osdi").join(name).exists()
    {
        let engine = installed(&base, "bsim4-ecl")?
            .ok_or("install bsim4-ecl before installing standalone SKY130 cards")?;
        verify(&engine.path, &engine.digest)?;
        fs::copy(engine.path, object.join(name))?;
        fs::write(
            object.join(name).with_added_extension("sha256"),
            engine.digest,
        )?;
    }
    let output = command
        .args(["-I", "-c", STAGE])
        .args([&root, &base, stage])
        .args([kit, name])
        .arg(concat!(env!("CARGO_MANIFEST_DIR"), "/../zams-osdi/pdk"))
        .output()
        .map_err(|e| format!("running python3: {e}"))?;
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
    check_descriptor(&path, kit)?;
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
    println!("{}", installed_path.display());
    Ok(())
}

fn doctor(json: bool) -> Result<()> {
    let base = cache()?;
    let bundle = osdi_dir(None)?;
    let compiler = env_compat::OPENVAF_BIN
        .absolute_path()?
        .unwrap_or_else(|| bundle.join("bin/openvaf-r"));
    let ngspice = crate::ngspice_binary(None).unwrap_or_else(|_| bundle.join("local/bin/ngspice"));
    let mut tools = Vec::new();
    let mut kits = Vec::new();
    if !json {
        println!(
            "OSDI bundle {}\nPDK cache {}",
            bundle.display(),
            base.display()
        );
    }
    for (name, path) in [
        ("openvaf", compiler),
        ("ngspice", ngspice),
        ("python3", "python3".into()),
        (
            "cc",
            std::env::var_os("CC").unwrap_or_else(|| "cc".into()).into(),
        ),
    ] {
        let output = Command::new(&path).arg("--version").output();
        let ok = output.as_ref().is_ok_and(|out| out.status.success());
        let version = match output {
            Ok(out) => String::from_utf8_lossy(&out.stdout)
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
                let check = Command::new("python3")
                    .args(["-I", "-c", STAGE, "--verify-cards"])
                    .arg(&cards)
                    .output()
                    .map_err(|e| format!("verifying model cards with python3: {e}"))?;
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
            return crate::analysis::op::inspect(&flags);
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
            let libs = crate::front::ModelRouter::libraries(
                std::slice::from_ref(&path),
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
