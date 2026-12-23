//! Offline PDK installation. A kit receipt is the last file replaced on update.
use crate::compile::tool_path;
use crate::deck::LibraryRequest;
use crate::{compile, env_compat, quoted, Result, Scratch, SpiceDeck};
use std::io::Write as _;
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
    process::Command,
};
use zams_cli::pdk_install::{self, check_sidecar, Engine, EngineFile, Kit, ModelStore};
use zams_osdi::OsdiLibrary;

const HELP: &str = "Usage: zams pdk doctor [--format text|json] [--dest DIR]
       zams pdk rollback [--dest DIR]
       zams pdk inspect --osdi FILE [--format csv|json | --json]
       zams pdk install {sg13g2,sky130,gf180mcu,bsim4-ecl,vbic,asap7} [--from DIR]

Inspect loads trusted native libraries and lists their operating-point outputs
in descriptor order. Repeat --osdi to inspect multiple libraries.
Install from a trusted offline bundle (default ZAMS_OSDI_DIR). Python 3 stages
prebuilt OSDI (requires pdk_manifest.json or .osdi.sha256) or builds PSP103
with pinned OpenVAF-R and Berkeley BSIM4 with a C compiler.
The cache uses ZAMS_CACHE_DIR or zams/osdi under XDG_CACHE_HOME, Windows LOCALAPPDATA or ~/.cache.
Use .lib sg13g2 mos_tt, .lib sky130 tt or .lib gf180mcu typical with model cards.
Use .lib asap7 tt, ss or ff for ASAP7 (predictive, not silicon-correlated).
Standalone SKY130 and GF180MCU cards can reuse an installed bsim4-ecl engine.
Explicit --osdi and pre_osdi libraries take precedence.";

const GF_INDEX: &str = Kit::GF_INDEX;
const STAGE: &str = include_str!("../pdk/stage.py");
pub(super) const SKY_INDEX: &str = Kit::SKY_INDEX;

fn python_bin() -> &'static str {
    if cfg!(windows) {
        "python"
    } else {
        "python3"
    }
}

pub(super) fn library(file: &str) -> Result<Option<PathBuf>> {
    let kit = match file.to_ascii_lowercase().as_str() {
        "sg13g2" | "cornermoslv.lib" => Kit::Sg13,
        "asap7" | "asap7.lib" => Kit::Asap7,
        "sky130" | "sky130.lib.spice" => Kit::Sky130,
        "gf180mcu" | "gf180mcu.lib.spice" | "gf180mcu.lib" | GF_INDEX => Kit::Gf180,
        _ => return Ok(None),
    };
    if kit == Kit::Asap7 {
        let _ = writeln!(
            std::io::stderr(),
            "ASAP7 is predictive, not silicon-correlated"
        );
    }
    let cards = ModelStore::open(None)?.cards(kit)?;
    if cards.is_none() {
        return Err(format!(
            "cannot open include {file}: run zams pdk install {kit} --from DIR with model cards"
        )
        .into());
    }
    Ok(cards.zip(kit.index()).map(|(dir, index)| dir.join(index)))
}

// While large corner files are being hashed, prime the OSDI reader's
// byte-for-byte receipt for the installed engine. This never loads code or
// marks a path verified. bind() still selects the provider, checks the
// sidecar and receipt, and the reader rechecks every byte before reuse.
pub(super) fn prefetch_engine(index: &Path) -> Option<()> {
    let store = ModelStore::open(None).ok()?;
    if store.cards(Kit::Sky130).ok()??.join(SKY_INDEX) != index {
        return None;
    }
    let engine = store.engine(Engine::Bsim4).ok()??;
    compile::osdi_sha256(&engine.path).ok()?;
    Some(())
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
            if let Some(engine) = Engine::for_card(&card.model_type, &card.numeric) {
                needed.insert(engine);
            }
            if needed.len() == Engine::ALL.len() {
                break;
            }
        }
    }
    needed.retain(|engine| {
        !explicit
            .iter()
            .any(|lib| lib.model_names().any(|name| engine.provides(name)))
    });
    if needed.is_empty() {
        return Ok(providers);
    }
    let store = ModelStore::open(None)?;
    for engine in needed {
        if let Some(entry) = store.engine(engine)? {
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
        let _ = writeln!(std::io::stderr(), "{warning}");
    }
}

fn load_engine(path: &Path, engine: Engine, digest: &str) -> Result<std::sync::Arc<OsdiLibrary>> {
    let request = LibraryRequest {
        path: path.to_owned(),
        expected: Some(digest.into()),
    };
    let libraries =
        crate::front::ModelRouter::load_libraries(&[request], &Default::default(), |_, _| {})?;
    let lib = &libraries[0];
    if !lib.model_names().any(|s| engine.provides(s)) {
        return Err(format!(
            "{}: expected OSDI descriptor {}",
            path.display(),
            engine.descriptor()
        )
        .into());
    }
    Ok(lib.clone())
}

fn check_descriptor(path: &Path, kit: Kit, digest: &str) -> Result<()> {
    let lib = load_engine(path, kit.engine(), digest)?;
    warn_if_stale(path, &lib);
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

fn install(kit: Kit, source: Option<&Path>) -> Result<PathBuf> {
    let store = ModelStore::open(source)?;
    let root = store.bundle();
    let root = root.canonicalize().map_err(|e| {
        format!(
            "bundle {}: {e}, supply --from DIR or set ZAMS_OSDI_DIR",
            root.display()
        )
    })?;
    let vbic = Engine::Vbic.filename();
    let has_vbic = root.join(vbic).is_file() || root.join("osdi").join(vbic).is_file();
    if kit == Kit::Vbic && !has_vbic {
        return Err(format!("missing prebuilt {vbic} for SG13G2 HBTs").into());
    }
    let base = store.cache()?;
    fs::create_dir_all(&base).map_err(|e| format!("create PDK cache {}: {e}", base.display()))?;
    let base = base
        .canonicalize()
        .map_err(|e| format!("resolve PDK cache {}: {e}", base.display()))?;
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
    if kit == Kit::Sg13 {
        fs::write(
            builder.join("osdi-inputs.sha256"),
            include_bytes!("../../../scripts/osdi-inputs.sha256"),
        )?;
    } else if kit == Kit::Asap7 {
        fs::write(
            builder.join("asap7.sha256"),
            include_bytes!("../pdk/asap7.sha256"),
        )?;
    } else if kit != Kit::Vbic {
        embed!(
            "prepare_bsim4_ecl.py",
            "bsim4_ecl.sha256",
            "bsim4_ecl_osdi.c",
            "bsim4_ecl_shim.h"
        );
    }
    let name = kit.engine().filename();
    let mut command = Command::new(python_bin());
    let has_cards = match kit {
        Kit::Gf180 => stage_gf180(&root, &stage.join("cards"))?,
        Kit::Sky130 => {
            root.join(SKY_INDEX).is_file()
                || root
                    .join("pdk_models/sky130-models")
                    .join(SKY_INDEX)
                    .is_file()
        }
        _ => false,
    };
    let engine = if has_cards
        && !root.join("tarballs/ngspice-47.tar.gz").exists()
        && !root.join(name).exists()
        && !root.join("osdi").join(name).exists()
    {
        Some(
            ModelStore::open(None)?
                .engine(kit.engine())?
                .ok_or_else(|| {
                    format!(
                        "install bsim4-ecl before installing standalone {} cards",
                        kit.name().to_ascii_uppercase()
                    )
                })?,
        )
    } else {
        store.archive_engine(kit.engine())?
    };
    if let Some(engine) = engine {
        // stage.py checks the private copy against this pinned digest.
        fs::copy(engine.path, object.join(name))?;
        fs::write(
            object.join(name).with_added_extension("sha256"),
            engine.digest,
        )?;
    }
    let output = command
        .args(["-I", "-c", STAGE])
        .args([&root, &base, stage].map(|p| tool_path(p).into_owned()))
        .args([kit.name(), name])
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
    // stage.py leaves only the pinned VA input and its private includes here,
    // including on a compiler cache hit. Prebuilt objects have no source proof.
    let inputs = stage.join("psp103");
    if inputs.is_dir() {
        let mut paths = fs::read_dir(inputs)?
            .map(|e| e.map(|e| e.path()))
            .collect::<std::io::Result<Vec<_>>>()?;
        paths.sort();
        let mut source = Vec::new();
        for file in paths {
            source.extend(fs::read(file)?);
            source.push(b'\n');
        }
        let scan = zams_osdi::Lifecycle::scan(&source);
        fs::write(
            path.with_added_extension("lifecycle"),
            scan.receipt(&digest),
        )?;
    }
    check_descriptor(&path, kit, &digest)?;
    let dest = base.join(&digest);
    let installed_path = dest.join(name);
    // Concurrent installers can publish the same object. Keep a healthy hit
    // untouched, and replace a damaged file only from the validated stage.
    if let Err(e) = fs::rename(&object, &dest) {
        if !dest.is_dir() {
            return Err(format!("publish engine {}: {e}", dest.display()).into());
        }
        if verify(&installed_path, &digest).is_err() {
            fs::rename(&path, &installed_path)
                .map_err(|e| format!("repair engine {}: {e}", installed_path.display()))?;
            ModelStore::publish_record(&installed_path.with_added_extension("sha256"), &digest)?;
        }
        let receipt = path.with_added_extension("lifecycle");
        if receipt.is_file() {
            ModelStore::publish_record(
                &installed_path.with_added_extension("lifecycle"),
                &fs::read_to_string(receipt)?,
            )?;
        }
        let sources = path.with_added_extension("sources.sha256");
        if sources.is_file() {
            ModelStore::publish_record(
                &installed_path.with_added_extension("sources.sha256"),
                &fs::read_to_string(sources)?,
            )?;
        }
    }
    verify(&installed_path, &digest)?;
    let mut cards = None;
    if stage.join("cards").exists() {
        let key = fs::read_to_string(stage.join("cards-key"))?;
        let dest = base.join(&key);
        cards = Some(key);
        if let Err(e) = fs::rename(stage.join("cards"), &dest) {
            if !dest.is_dir() {
                return Err(format!("publish model cards {}: {e}", dest.display()).into());
            }
        }
    }
    if stage.join("key").exists() {
        let key = fs::read_to_string(stage.join("key"))?;
        ModelStore::publish_record(&base.join(format!("build-{key}")), &digest)?;
    }
    store.publish_kit(kit, &digest, cards)?;
    if kit == Kit::Sg13 && has_vbic {
        if let Err(error) = install(Kit::Vbic, source) {
            let _ = writeln!(
                std::io::stderr(),
                "warning: skipping optional {vbic}: {error}"
            );
        }
    }
    Ok(installed_path)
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

enum ComponentState<T> {
    Ready(T),
    Missing,
    Invalid(String),
}

impl<T> ComponentState<T> {
    fn probe(result: Result<Option<T>>) -> Self {
        match result {
            Ok(Some(value)) => Self::Ready(value),
            Ok(None) => Self::Missing,
            Err(error) => Self::Invalid(error.to_string()),
        }
    }

    fn ready(&self) -> bool {
        matches!(self, Self::Ready(_))
    }
}

struct CheckedEngine {
    file: EngineFile,
    abi: String,
    warning: Option<String>,
}

fn inspect_engine(store: &ModelStore, engine: Engine) -> Result<Option<CheckedEngine>> {
    let Some(file) = store.engine(engine)? else {
        return Ok(None);
    };
    if compile::osdi_sha256(&file.path)? != file.digest {
        return Err(format!("PDK SHA-256 mismatch for {}", file.path.display()).into());
    }
    let (abi, warning) = pdk_install::probe_engine(&file.path, &file.digest)?;
    Ok(Some(CheckedEngine { file, abi, warning }))
}

struct KitState<'a> {
    engine: &'a ComponentState<CheckedEngine>,
    cards: ComponentState<PathBuf>,
}

impl<'a> KitState<'a> {
    fn inspect(store: &ModelStore, kit: Kit, engine: &'a ComponentState<CheckedEngine>) -> Self {
        let cards = store.cards(kit).and_then(|cards| {
            let Some((cards, index)) = cards.zip(kit.index()) else {
                return Ok(None);
            };
            let index = cards.join(index);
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
            Ok(Some(index))
        });
        Self {
            engine,
            cards: ComponentState::probe(cards),
        }
    }

    fn ready(&self, kit: Kit) -> bool {
        self.engine.ready() && (kit.index().is_none() || self.cards.ready())
    }

    fn status(&self, kit: Kit) -> String {
        use ComponentState::*;
        match (self.engine, &self.cards) {
            _ if self.ready(kit) => "installed".into(),
            (Invalid(e), _) | (_, Invalid(e)) => {
                format!("invalid: {e}, rerun zams pdk install {kit}")
            }
            (Ready(_), Missing) => format!(
                "engine installed, model cards missing, run zams pdk install {kit} --from DIR"
            ),
            _ => format!("missing, run zams pdk install {kit} --from DIR"),
        }
    }
}

/// Private child process entry point. The parent captures all output so a
/// failed native load cannot truncate a JSON report.
pub(super) fn probe(path: &Path, digest: &str) -> Result<()> {
    let engine = Engine::ALL
        .into_iter()
        .find(|engine| path.ends_with(engine.filename()))
        .ok_or("unknown OSDI engine")?;
    let lib = load_engine(path, engine, digest)?;
    writeln!(std::io::stdout(), "ABI {}", lib.version())?;
    if engine == Engine::Bsim4 {
        if let Some(message) = check_bsim_outputs(&lib)? {
            writeln!(std::io::stdout(), "{message}")?;
        }
    }
    Ok(())
}

fn check_bsim_outputs(lib: &OsdiLibrary) -> Result<Option<String>> {
    let info = lib
        .model_info()
        .find(|m| Engine::Bsim4.provides(m.name))
        .ok_or("missing bsim4_ecl descriptor")?;
    let missing = [
        "ng_id", "ng_vgs", "ng_vds", "ng_vbs", "ng_cgg", "ng_cgso", "ng_cgdo",
    ]
    .into_iter()
    .filter(|name| {
        !info
            .opvars
            .iter()
            .any(|op| op.name.eq_ignore_ascii_case(name))
    })
    .collect::<Vec<_>>();
    if missing.is_empty() {
        return Ok(None);
    }
    let missing = missing.join(", ");
    let bundle = env_compat::OSDI_DIR.primary_name();
    Ok(Some(format!(
        "stale bsim4_ecl missing {missing}. From the checkout with the offline source bundle, run \
         `python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py \"${bundle}\" target/bsim4_ecl.osdi`, \
         then `sha256sum target/bsim4_ecl.osdi | cut -d ' ' -f1 > target/bsim4_ecl.osdi.sha256` \
         and `zams pdk install bsim4-ecl --from target`."
    )))
}

const REPAIR: &str = "Run zams pdk rollback or zams pdk install --from-archive FILE --sha256 HEX with a trusted host bundle.";

pub(super) fn doctor_error_json(error: &str, hint: &str) -> std::io::Result<()> {
    writeln!(
        std::io::stdout(),
        r#"{{"schema_version":1,"schema":"zams.pdk_doctor/1","ok":false,"status":"fail","error":{},"hint":{},"tools":{{}},"pdks":{{}}}}"#,
        quoted(error),
        quoted(hint)
    )
}

fn doctor(json: bool, dest: Option<&Path>) -> Result<()> {
    let result = doctor_report(json, dest);
    if let Err(e) = &result {
        if e.downcast_ref::<std::io::Error>()
            .is_some_and(|err| err.kind() == std::io::ErrorKind::BrokenPipe)
        {
            return result;
        }
        if json {
            doctor_error_json(&e.to_string(), REPAIR)?;
        }
        return Err(format!("{e}. {REPAIR}").into());
    }
    Ok(())
}

fn doctor_report(json: bool, dest: Option<&Path>) -> Result<()> {
    let store = match ModelStore::open(dest) {
        Ok(store) => store,
        Err(error) if dest.is_none() => {
            // Keep invalid environment overrides fatal. A broken installation
            // is a doctor finding. Never load tools from an unverified generation.
            let paths = env_compat::ZamsPaths::from_env()?;
            let root = paths.install_root(None)?;
            // Legacy inventory reports a broken pointer as a finding.
            // Managed installations must fail and provide repair instructions.
            if root.join(".install.lock").symlink_metadata().is_ok()
                || root.join("current").symlink_metadata().is_err()
            {
                return Err(format!("cannot resolve current OSDI bundle: {error}").into());
            }
            let current = root.join("current");
            let message = format!("invalid {}: {error}", current.display());
            if json {
                writeln!(
                    std::io::stdout(),
                    r#"{{"schema_version":1,"osdi_dir":{},"cache_dir":{},"tools":{{}},"pdks":{{}},"current":{{"ok":false,"path":{},"error":{}}}}}"#,
                    quoted(&root.to_string_lossy()),
                    quoted(&paths.cache_dir(None)?.join("pdk").to_string_lossy()),
                    quoted(&current.to_string_lossy()),
                    quoted(&message)
                )?;
            } else {
                writeln!(std::io::stdout(), "OSDI bundle {message}")?;
            }
            return Ok(());
        }
        Err(error) => return Err(format!("cannot resolve current OSDI bundle: {error}").into()),
    };
    if let Some(root) = dest {
        if !store.is_archive() {
            return Err(format!("no current OSDI bundle in {}", root.display()).into());
        }
    }
    store.verify_archive()?;
    let mut engines = std::collections::BTreeMap::new();
    let mut models = Vec::new();
    for engine in Engine::ALL {
        let state = ComponentState::probe(inspect_engine(&store, engine));
        let name = engine.filename();
        match &state {
            ComponentState::Ready(checked) => {
                let file = &checked.file;
                models.push(format!(
                    r#""{name}":{{"ok":true,"path":{},"sha256":"{}","abi":{}{}}}"#,
                    quoted(&file.path.to_string_lossy()),
                    file.digest,
                    quoted(&checked.abi),
                    if engine==Engine::BsimCmg {r#","correlation":"predictive","notice":"predictive, not silicon-correlated""#} else {""}
                ));
                if !json {
                    writeln!(
                        std::io::stdout(),
                        "{name} SHA-256 ok, OSDI ABI {}",
                        checked.abi
                    )?;
                }
            }
            ComponentState::Invalid(e) => {
                if store.has_archive_engine(engine) {
                    return Err(format!("{name}: {e}").into());
                }
                models.push(format!(r#""{name}":{{"ok":false,"error":{}}}"#, quoted(e)));
                if !json {
                    writeln!(std::io::stdout(), "{name} invalid: {e}")?;
                }
            }
            ComponentState::Missing => {}
        }
        engines.insert(engine, state);
    }
    let error = engines
        .values()
        .find_map(|state| match state {
            ComponentState::Invalid(e) => Some(e.as_str()),
            _ => None,
        })
        .or_else(|| {
            (!engines.values().any(ComponentState::ready)).then_some("no OSDI engines installed")
        });
    let base = store.cache()?;
    let bundle = store.bundle();
    let compiler = store.compiler();
    let ngspice =
        crate::ngspice_binary(None).unwrap_or_else(|_| env_compat::bundled_ngspice(bundle));
    let mut tools = Vec::new();
    let mut kits = Vec::new();
    if !json {
        writeln!(
            std::io::stdout(),
            "OSDI bundle {}\nPDK cache {}",
            bundle.display(),
            base.display()
        )?;
    }
    let cc = std::env::var_os("CC");
    for (name, mut path) in [
        ("openvaf", compiler),
        ("ngspice", ngspice),
        (python_bin(), python_bin().into()),
        ("cc", cc.as_deref().unwrap_or("cc".as_ref()).into()),
    ] {
        path = env_compat::executable_path(path);
        let mut output = probe_tool(&path);
        if cfg!(windows)
            && name == "cc"
            && cc.is_none()
            && !output.as_ref().is_ok_and(|out| out.status.success())
        {
            path = env_compat::executable_path("cl");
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
            writeln!(
                std::io::stdout(),
                "{name} {} ({}) {version}",
                if ok { "ok" } else { "unavailable" },
                path.display()
            )?;
        }
    }
    for kit in Kit::ALL {
        let state = KitState::inspect(&store, kit, &engines[&kit.engine()]);
        let ready = state.ready(kit);
        let status = state.status(kit);
        let mut fields = format!(
            r#","engine_ready":{},"cards_ready":{}"#,
            state.engine.ready(),
            state.cards.ready()
        );
        if kit == Kit::Asap7 {
            fields +=
                r#","correlation":"predictive","notice":"predictive, not silicon-correlated""#;
            if !json {
                writeln!(
                    std::io::stdout(),
                    "ASAP7 is predictive, not silicon-correlated"
                )?;
            }
        }
        if let ComponentState::Ready(entry) = state.engine {
            if kit == Kit::Bsim4Ecl {
                if let Some(message) = &entry.warning {
                    fields += &format!(r#","warning":{}"#, quoted(message));
                    if !json {
                        writeln!(
                            std::io::stdout(),
                            "warning: {}: {message}",
                            entry.file.path.display()
                        )?;
                    }
                }
            }
            fields += &format!(
                r#","path":{},"sha256":"{}","abi":{}"#,
                quoted(&entry.file.path.to_string_lossy()),
                entry.file.digest,
                quoted(&entry.abi)
            );
        }
        if let ComponentState::Ready(index) = state.cards {
            fields += &format!(r#","library":{}"#, quoted(&index.to_string_lossy()));
        }
        let descriptor = kit.engine().descriptor();
        kits.push(format!(
            r#""{kit}":{{"descriptor":"{descriptor}","installed":{},"status":{}{fields}}}"#,
            ready,
            quoted(&status)
        ));
        if !json {
            writeln!(std::io::stdout(), "{kit} ({descriptor}) {status}")?;
        }
    }
    if json {
        // Legacy kit discovery still returns the complete inventory on failure.
        let status = match error {
            Some(e) => format!(
                r#""ok":false,"status":"fail","error":{},"hint":{}"#,
                quoted(e),
                quoted(REPAIR)
            ),
            None => r#""ok":true,"status":"pass""#.to_owned(),
        };
        writeln!(
            std::io::stdout(),
            r#"{{"schema_version":1,"schema":"zams.pdk_doctor/1",{status},"models":{{{}}},"osdi_dir":{},"cache_dir":{},"tools":{{{}}},"pdks":{{{}}}}}"#,
            models.join(","),
            quoted(&bundle.to_string_lossy()),
            quoted(&base.to_string_lossy()),
            tools.join(","),
            kits.join(",")
        )?;
    }
    Ok(())
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let args = args.iter().map(String::as_str).collect::<Vec<_>>();
    match args.as_slice() {
        [] => return Err("missing pdk command (see pdk --help)".into()),
        ["inspect", "--help" | "-h"] => writeln!(
            std::io::stdout(),
            "Usage: zams pdk inspect --osdi FILE [--format csv|json | --json]
Repeat --osdi to list operating-point outputs from multiple trusted libraries."
        )?,
        ["--help" | "-h"] | ["install" | "doctor" | "rollback", "--help" | "-h"] => {
            writeln!(std::io::stdout(), "{HELP}")?
        }
        ["inspect", rest @ ..] => {
            let mut flags = crate::parse_flags(
                rest.iter().map(|s| s.to_string()),
                &["--osdi", "--format", "--json"],
            )?
            .ok_or(HELP)?;
            if flags.remove("--json").is_some() {
                if flags.contains_key("--format") {
                    return Err("use either --json or --format for pdk inspect".into());
                }
                flags.insert("--format".into(), "json".into());
            }
            return compile::with_inspection_receipts(|| crate::analysis::op::inspect(&flags));
        }
        ["doctor", rest @ ..] => {
            let flags =
                crate::parse_flags(rest.iter().map(|s| s.to_string()), &["--format", "--dest"])?
                    .ok_or(HELP)?;
            let json = match flags.get("--format").map(String::as_str) {
                None | Some("text") => false,
                Some("json") => true,
                _ => return Err(HELP.into()),
            };
            return doctor(json, flags.get("--dest").map(Path::new));
        }
        ["rollback", rest @ ..] => {
            let dest = match rest {
                [] => None,
                ["--dest", dir] if !dir.starts_with('-') => Some(Path::new(dir)),
                _ => return Err(HELP.into()),
            };
            writeln!(
                std::io::stdout(),
                "{}",
                pdk_install::rollback(dest)?.display()
            )?;
        }
        ["install", name, rest @ ..] => {
            let kit = Kit::ALL
                .into_iter()
                .find(|kit| kit.name() == *name)
                .ok_or(HELP)?;
            let root = match rest {
                [] => None,
                ["--from", dir] if !dir.starts_with('-') && !dir.is_empty() => Some(Path::new(dir)),
                _ => return Err(HELP.into()),
            };
            writeln!(
                std::io::stdout(),
                "{}",
                tool_path(&install(kit, root)?).display()
            )?;
            if kit == Kit::Asap7 {
                writeln!(std::io::stdout(), "ASAP7 is predictive, not silicon-correlated. Version 107 cards, verify equation version against the DSO.")?;
            }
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
                fs::read(cards.join(Kit::Gf180.index().unwrap()))?,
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
        assert_eq!(flags["--osdi"], format!("{drive}, {unc}\0{relative}"));
        let paths: Vec<_> = crate::osdi_paths(&flags["--osdi"]).collect();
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
        let name = Kit::Sg13.engine().filename();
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
        for (kit, key) in [(Kit::Sky130, cards.as_str()), (Kit::Bsim4Ecl, "-")] {
            fs::write(base.join(kit.name()), format!("{digest} {key}\r\n"))?;
            let entry = zams_cli::pdk_install::Receipt::read(&base, kit)?.unwrap();
            assert_eq!(base.join(&entry.digest).join(kit.engine().filename()), path);
            assert_eq!(entry.digest, digest);
            assert_eq!(entry.cards, (kit == Kit::Sky130).then(|| cards.clone()));
            verify(&path, &entry.digest)?;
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
