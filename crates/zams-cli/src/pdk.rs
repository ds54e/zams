//! Named PDK installation. A kit receipt is the last file replaced on update.
use crate::compile::tool_path;
use crate::deck::LibraryRequest;
use crate::{compile, env_compat, quoted, Result, Scratch, SpiceDeck};
use std::io::Write as _;
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
};
use zams_cli::pdk_cards;
use zams_cli::pdk_install::{
    self, check_dir_path, check_sidecar, regular_file, Engine, EngineFile, Entry, Kit, ModelStore,
    Source,
};
use zams_osdi::OsdiLibrary;

const HELP: &str = "Usage: zams pdk doctor [--format text | --json] [--dest DIR]
       zams pdk build [bsim3] [--builder FILE] [-- ARGS...]
       zams pdk rollback [--dest DIR]
       zams pdk inspect --osdi FILE [--format csv | --json]
       zams pdk install {sg13g2,sg13cmos5l,sky130,gf180mcu,bsim4-ecl,vbic,asap7,tr1um} [--from DIR]
       zams pdk install {sky130,gf180mcu,sg13g2} (--from-archive FILE | --offline) [--sha256 HEX]
SG13CMOS5L (ihp-sg13cmos5l) uses psp103 and .lib sg13cmos5l mos_tt
or .include sg13cmos5l for the same corner (shuttle-unverified).
TR-1um uses .include tr1um (shuttle-unverified), bsim3v3 and bsim3v32.
Without --from, sg13cmos5l and tr1um fetch pinned cards and LICENSE using curl.
SKY130B selects sky130. GF180MCU-D and WaferSpace select gf180mcu.

Inspect loads trusted native libraries and lists their operating-point outputs
in descriptor order. Repeat --osdi to inspect multiple libraries.
Install prebuilt engines and cards without Python. Flat engines need
pdk_manifest.json or .osdi.sha256. Card archives use embedded SHA-256 pins
or an explicit trusted --sha256. Install the host engines first.
The cache uses ZAMS_CACHE_DIR or zams/osdi under XDG_CACHE_HOME, Windows LOCALAPPDATA or ~/.cache.
Use .lib sg13g2 mos_tt, .lib sky130 tt or .lib gf180mcu typical with model cards.
Use .lib asap7 tt, ss or ff for ASAP7 (predictive, not silicon-correlated).
Standalone SKY130 and GF180MCU cards can reuse an installed bsim4-ecl engine.
Explicit --osdi and pre_osdi libraries take precedence.";

#[cfg(test)]
const GF_INDEX: &str = Kit::GF_INDEX;
#[cfg(test)]
const STAGE: &str = include_str!("../pdk/stage.py");
pub(super) const SKY_INDEX: &str = Kit::SKY_INDEX;

#[cfg(test)]
fn python_bin() -> &'static str {
    if cfg!(windows) {
        "python"
    } else {
        "python3"
    }
}

pub(super) fn library<'a>(
    file: &str,
    section: Option<&'a str>,
) -> Result<Option<(PathBuf, Option<&'a str>)>> {
    let Some(kit) = Kit::library(file, section.is_some()) else {
        return Ok(None);
    };
    if kit == Kit::Asap7 {
        let _ = writeln!(
            std::io::stderr(),
            "ASAP7 is predictive, not silicon-correlated"
        );
    }
    let store = ModelStore::open(None)?;
    require_declared(&store, kit)?;
    let Some(cards) = store.cards(kit)? else {
        return Err(format!(
            "cannot open include {file}: run zams pdk install {kit} --from DIR with model cards"
        )
        .into());
    };
    if matches!(kit.spec().source, Source::Github { .. }) {
        kit.spec().verify_snapshot(&cards)?;
    }
    let index = cards.join(kit.installed_index(&cards)?);
    check_dir_path(cards.parent().unwrap(), index.parent().unwrap())?;
    regular_file(&index)?;
    let section = section.or(match kit.spec().entry {
        Some(Entry::LibWithDefault { section, .. }) => Some(section),
        _ => None,
    });
    Ok(Some((index, section)))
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
fn instantiated_cards(deck: &SpiceDeck) -> impl Iterator<Item = (&str, &zams_solve::ModelCard)> {
    deck.elements()
        .iter()
        .filter(|e| matches!(e.kind, 'm' | 'n'))
        .filter_map(|e| {
            let name = e.args[0].as_str();
            Some((name, deck.models.get(name)?))
        })
}

#[cfg(test)]
pub(super) fn required_engines(deck: &SpiceDeck) -> BTreeSet<Engine> {
    let mut needed = BTreeSet::new();
    for engine in instantiated_cards(deck).filter_map(|(_, card)| {
        Engine::for_card_with_strings(&card.model_type, &card.numeric, &card.strings)
    }) {
        needed.insert(engine);
        if needed.len() == Engine::ALL.len() {
            break;
        }
    }
    needed
}

pub(super) fn descriptor_alias(
    card: &zams_solve::ModelCard,
    libraries: &[std::sync::Arc<OsdiLibrary>],
) -> Option<&'static str> {
    zams_osdi::spice_descriptor_alias(&card.model_type, &card.numeric, |name| {
        libraries
            .iter()
            .any(|lib| lib.model_names().any(|n| n.eq_ignore_ascii_case(name)))
    })
}

pub(super) fn bind(
    deck: &SpiceDeck,
    explicit: &[std::sync::Arc<OsdiLibrary>],
) -> Result<Vec<LibraryRequest>> {
    let mut needed = BTreeSet::new();
    let mut v32_level = false;
    for (name, card) in instantiated_cards(deck) {
        let kind = card.model_type.as_str();
        if let Some(engine) = Engine::try_for_card_with_strings(kind, &card.numeric, &card.strings)
            .map_err(|e| format!(".model {name}: {e}"))?
        {
            if engine == Engine::Vbic && descriptor_alias(card, explicit).is_some() {
                continue;
            }
            needed.insert(engine);
            v32_level |= engine == Engine::Bsim3v32 && matches!(kind, "nmos" | "pmos");
        }
    }
    let providers = discover(needed, explicit)?;
    // A core without the 3.2 descriptor can bind a named native model, but
    // would silently select a loaded 3.3 provider for a generic MOS card.
    if v32_level && !zams_osdi::mos::is_bsim3(Engine::Bsim3v32.descriptor()) {
        return Err("MODEL_UNAVAILABLE: solver lacks bsim3v32 routing for MOS level cards".into());
    }
    Ok(providers)
}

fn discover(
    mut needed: BTreeSet<Engine>,
    explicit: &[std::sync::Arc<OsdiLibrary>],
) -> Result<Vec<LibraryRequest>> {
    let mut providers = Vec::new();
    let loaded = |engine: Engine| {
        explicit
            .iter()
            .any(|lib| lib.model_names().any(|name| engine.provides(name)))
    };
    needed.retain(|&engine| !loaded(engine));
    if needed.is_empty() {
        return Ok(providers);
    }
    let store = ModelStore::open(None)?;
    // Preserve the solver's no-PDK diagnostic for 3.3 unless a 3.2
    // provider is loaded explicitly or requested by another card.
    let v32 = Engine::Bsim3v32;
    let v32_in_use = needed.contains(&v32) || loaded(v32);
    for engine in needed {
        // A partial archive may legitimately omit the optional BSIM4
        // provider. Still propagate errors for every declared engine.
        if engine != Engine::Bsim4 && store.declared_missing(engine) {
            return Err(format!(
                "MODEL_UNAVAILABLE: {} absent from active archive",
                engine.filename()
            )
            .into());
        }
        if let Some(entry) = store.engine(engine)? {
            providers.push(LibraryRequest {
                path: zams_api::clean_canonicalize(&entry.path)?,
                expected: Some(entry.digest),
            });
        } else if engine == v32 || (engine == Engine::Bsim3 && v32_in_use) {
            return Err(format!("MODEL_UNAVAILABLE: missing {}", engine.filename()).into());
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

fn require_declared(store: &ModelStore, kit: Kit) -> Result<()> {
    for &engine in kit.spec().required {
        if store.declared_missing(engine) {
            return Err(format!("MODEL_UNAVAILABLE: {kit} requires {}", engine.filename()).into());
        }
    }
    Ok(())
}

// Map spelling aliases to the same profile for both directory and index names.
fn layout_variant(kit: Kit, name: &str) -> Option<&'static str> {
    let alias = kit
        .spec()
        .aliases
        .iter()
        .find(|a| a.eq_ignore_ascii_case(name))?;
    Some(match *alias {
        "gf180mcu-D" => "gf180mcuD",
        "wafer.space" => "WaferSpace",
        other => other,
    })
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum LayoutRank {
    Exact,
    Generic,
    Compatible,
}

// WaferSpace also ships ordinary MCU-D trees and indices. The reverse
// would silently select a different profile for an explicit MCU-D request.
fn layout_rank(wanted: Option<&str>, found: Option<&str>) -> Option<LayoutRank> {
    match (wanted, found) {
        (None, _) | (_, None) => Some(LayoutRank::Generic),
        (Some(w), Some(f)) if w == f => Some(LayoutRank::Exact),
        (Some("WaferSpace"), Some("gf180mcuD")) => Some(LayoutRank::Compatible),
        _ => None,
    }
}

fn layout_indices(
    kit: Kit,
    index: &str,
    aliases: &[&str],
    wanted: Option<&str>,
) -> Vec<(LayoutRank, PathBuf, Option<&'static str>)> {
    let parent = Path::new(index).parent().unwrap();
    let mut indices = vec![(LayoutRank::Generic, PathBuf::from(index), None)];
    let mut add_aliases = |dir: &Path| {
        for &name in aliases {
            let variant = name
                .split_once(".lib")
                .and_then(|(stem, _)| layout_variant(kit, stem));
            let Some(rank) = layout_rank(wanted, variant) else {
                continue;
            };
            let path = dir.join(name);
            if path != Path::new(index) {
                indices.push((rank, path, variant));
            }
        }
    };
    add_aliases(parent);
    if !parent.as_os_str().is_empty() {
        add_aliases(Path::new(""));
    }
    indices.sort_by_key(|entry| entry.0);
    indices
}

struct Layout {
    tree: PathBuf,
    variant: Option<&'static str>,
    dir: &'static str,
    index: PathBuf,
}

fn exact_entry_case(root: &Path, path: &Path) -> PathBuf {
    let Ok(rel) = path.strip_prefix(root) else {
        return path.to_path_buf();
    };
    let mut cur = root.to_path_buf();
    for part in rel.components() {
        let std::path::Component::Normal(target) = part else {
            cur.push(part);
            continue;
        };
        let actual = fs::read_dir(&cur)
            .ok()
            .and_then(|entries| {
                let mut ci = None;
                for entry in entries.flatten() {
                    let name = entry.file_name();
                    if name == target {
                        return Some(name);
                    }
                    if ci.is_none()
                        && name
                            .to_str()
                            .zip(target.to_str())
                            .is_some_and(|(a, b)| a.eq_ignore_ascii_case(b))
                    {
                        ci = Some(name);
                    }
                }
                ci
            })
            .unwrap_or_else(|| target.to_os_string());
        cur.push(actual);
    }
    cur
}

impl Layout {
    fn stage(self, root: &Path, cards: &Path, kit: Kit) -> Result<PathBuf> {
        let src = exact_entry_case(&self.tree, &self.tree.join(self.dir));
        let index = std::path::absolute(exact_entry_case(&src, &src.join(&self.index)))?;
        let license = kit.spec().license;
        // A project containing models/ may have its own, unrelated license.
        // Check the model directory and recognized kit roots only.
        let models = index.parent().unwrap();
        license.verify_if_present(models)?;
        if models != src && src != self.tree {
            license.verify_if_present(&src)?;
        }
        if self.variant.is_some() && self.tree != models {
            license.verify_if_present(&self.tree)?;
        }
        if kit == Kit::Sg13 && self.tree == root.join("ihp-sg13g2") {
            license.verify_if_present(root)?;
        }
        let name = self
            .index
            .to_str()
            .unwrap()
            .replace(std::path::MAIN_SEPARATOR, "/");
        if self.dir == "libs.tech/ngspice" {
            check_dir_path(&self.tree, &self.tree.join("libs.ref"))?;
            if self.tree.join("libs.ref").is_dir() {
                pdk_cards::copy_tree(&self.tree, &format!("{}/{name}", self.dir), cards, kit)?;
                return Ok(index);
            }
        }
        pdk_cards::copy_tree(&src, &name, cards, kit)?;
        Ok(index)
    }
}

// Choose the tree and index together before copying any part of the include closure.
fn stage_layout(root: &Path, cards: &Path, kit: Kit, requested: &str) -> Result<Option<PathBuf>> {
    let Source::Archive {
        directories,
        profiles,
    } = kit.spec().source
    else {
        return Ok(None);
    };
    let Some(Entry::Lib(index, aliases)) = kit.spec().entry else {
        return Ok(None);
    };
    let wanted = layout_variant(kit, requested);
    let root = std::path::absolute(root)?;
    let root_variant = root
        .file_name()
        .and_then(|n| n.to_str())
        .and_then(|n| layout_variant(kit, n));
    if let Some(other) = root_variant.filter(|&v| layout_rank(wanted, Some(v)).is_none()) {
        return Err(format!(
            "{} is a {other} tree, requested {requested}",
            root.display()
        )
        .into());
    }
    let mut trees = vec![(LayoutRank::Generic, "", root_variant)];
    for &profile in profiles {
        let variant = layout_variant(kit, profile.split('/').next().unwrap());
        if let Some(rank) = layout_rank(wanted, variant) {
            trees.push((rank, profile, variant));
        }
    }
    trees.sort_by_key(|entry| (entry.0, entry.1 != requested));

    let parent = Path::new(index).parent().unwrap();
    let indices = layout_indices(kit, index, aliases, wanted);

    let check_sky = kit == Kit::Sky130 && wanted.is_none();
    let mut variants = BTreeSet::new();
    let mut selected = None;
    for (_, profile, variant) in trees {
        let mut tree = root.join(profile);
        if !profile.is_empty() {
            check_dir_path(&root, &tree)?;
            if !tree.is_dir() {
                continue;
            }
            tree = exact_entry_case(&root, &tree);
        }
        // Search all directories in this tree before relaxing the index rank.
        for candidates in indices.chunk_by(|a, b| a.0 == b.0) {
            for &dir in directories {
                let src = tree.join(dir);
                check_dir_path(&tree, &src.join(parent))?;
                for (_, candidate, index_variant) in candidates {
                    if !regular_file(&src.join(candidate))? {
                        continue;
                    }
                    if check_sky {
                        variants.extend(variant);
                        variants.extend(*index_variant);
                        if variants.len() > 1 {
                            return Err(format!(
                                "ambiguous sky130 models in {}: specify sky130A or sky130B",
                                root.display()
                            )
                            .into());
                        }
                    }
                    let layout = Layout {
                        tree: tree.clone(),
                        variant,
                        dir,
                        index: candidate.clone(),
                    };
                    if !check_sky {
                        return layout.stage(&root, cards, kit).map(Some);
                    }
                    selected.get_or_insert(layout);
                }
            }
        }
    }
    if selected.is_none() && wanted.is_some() {
        return Err(format!("missing {requested} model cards in {}", root.display()).into());
    }
    selected
        .map(|layout| layout.stage(&root, cards, kit))
        .transpose()
}

fn stage_cards(root: &Path, cards: &Path, kit: Kit, requested: &str) -> Result<Option<PathBuf>> {
    let Some(index) = kit.index() else {
        return Ok(None);
    };
    if kit == Kit::Asap7 {
        let src = root.join("asap7");
        check_dir_path(root, &src)?;
        if !src.is_dir() {
            return Ok(None);
        }
        fs::create_dir(cards)?;
        let spec = kit.spec();
        for pin in spec.pins() {
            let path = src.join(pin.path);
            check_dir_path(&src, path.parent().unwrap())?;
            if !regular_file(&path)? {
                return Err(format!("missing {}", path.display()).into());
            }
            let dest = cards.join(path.file_name().unwrap());
            pin.copy_verified(&path, &dest)?;
        }
        let mut text = String::from("* ASAP7 is predictive, not silicon-correlated\n");
        for corner in ["tt", "ss", "ff"] {
            text += &format!(
                ".lib {corner}\n.include 7nm_{}_160803.pm\n.endl {corner}\n",
                corner.to_ascii_uppercase()
            );
        }
        fs::write(cards.join(index), text)?;
        return Ok(Some(src));
    }
    stage_layout(root, cards, kit, requested)
}

// Legacy, flat bundles must provide a checksum. Check every supplied pin.
fn prebuilt(root: &Path, name: &str) -> Result<Option<EngineFile>> {
    use zams_cli::cosim_config::reader::Json;
    let osdi = root.join("osdi");
    check_dir_path(root, &osdi)?;
    let path = match (
        regular_file(&osdi.join(name))?,
        regular_file(&root.join(name))?,
    ) {
        (true, true) => {
            return Err(format!("ambiguous prebuilt {name} in {}", root.display()).into())
        }
        (true, false) => osdi.join(name),
        (false, true) => root.join(name),
        (false, false) => return Ok(None),
    };
    let digest = pdk_install::sha256_file(&path)?;
    let manifest = root.join("pdk_manifest.json");
    let sidecar = path.with_added_extension("sha256");
    let has_sidecar = regular_file(&sidecar)?;
    if regular_file(&manifest)? {
        let src =
            crate::source_text::read_input_text(&manifest, crate::source_text::MAX_CONFIG_BYTES)?;
        let mut reader = Json::new(&src, "PDK manifest");
        let mut seen = BTreeSet::new();
        let mut matched = false;
        reader.object(|key, j| {
            if key != "osdi_libraries" {
                return j.skip_value(32);
            }
            j.array(|j| {
                let (mut file, mut hash) = (None, None);
                j.object(|k, j| {
                    match k {
                        "file" => file = Some(j.string()?),
                        "sha256" => hash = Some(j.string()?),
                        _ => j.skip_value(32)?,
                    }
                    Ok(())
                })?;
                let file = file.ok_or("missing PDK manifest library file")?;
                let hash = hash.ok_or("missing SHA-256")?;
                pdk_install::check_library_pin(&file, &hash)?;
                if !seen.insert(file.to_ascii_lowercase()) {
                    return Err(format!("duplicate SHA-256 entry for {file}").into());
                }
                if file == name {
                    matched = hash.eq_ignore_ascii_case(&digest);
                }
                Ok(())
            })?;
            Ok(())
        })?;
        if !reader.rest().is_empty() || !matched {
            return Err(format!("{}: SHA-256 mismatch for {name}", manifest.display()).into());
        }
    } else if !has_sidecar {
        return Err(format!("{name}: missing SHA-256").into());
    }
    if has_sidecar {
        check_sidecar(&path, &digest)?;
    }
    Ok(Some(EngineFile { path, digest }))
}

fn install(kit: Kit, requested: &str, source: Option<&Path>) -> Result<PathBuf> {
    let snapshot = matches!(kit.spec().source, Source::Github { .. });
    let store = ModelStore::open(if snapshot { None } else { source })?;
    let root = store.bundle();
    let base = store.install_cache(kit)?;
    fs::create_dir_all(&base)?;
    let base = zams_api::clean_canonicalize(&base)?;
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
    let cards = stage.join("cards");
    if matches!(kit.spec().source, Source::Engine) {
        for pin in kit.spec().pins() {
            pin.verify_if_present(root)?;
        }
    }
    let card_source = if snapshot {
        kit.spec().stage_snapshot(source, &cards)?;
        None
    } else {
        stage_cards(root, &cards, kit, requested)?
    };
    let has_cards = snapshot || card_source.is_some();
    require_declared(&store, kit)?;
    if has_cards {
        pdk_install::check_corners(&cards, kit)?;
    }
    // Only an explicit --from may refresh a flat engine independently of cards.
    if !has_cards && source.is_none() && kit.index().is_some() {
        return Err(
            format!("missing {kit} model cards: supply --from DIR or --from-archive FILE").into(),
        );
    }
    let mut digests = Vec::new();
    let mut primary = None;
    for &provider in kit.spec().required {
        let name = provider.filename();
        let engine = if store.is_archive() {
            store.require_provider(kit, provider)?
        } else if let Some(engine) = prebuilt(root, name)? {
            engine
        } else if has_cards || source.is_none() {
            ModelStore::open(None)?.require_provider(kit, provider)?
        } else {
            return Err(format!(
                "MODEL_UNAVAILABLE: missing prebuilt {name} in {}",
                root.display()
            )
            .into());
        };
        let path = cache_engine(&base, stage, provider, &engine)?;
        primary.get_or_insert(path);
        digests.push(engine.digest);
    }
    let digest = digests.join(",");
    if has_cards {
        pdk_cards::publish(&store, kit, &digest, &cards)?;
        if let Some(path) = card_source {
            writeln!(
                std::io::stderr(),
                "Installed {requested} model cards from {}",
                path.display()
            )?;
        }
    } else {
        store.publish_kit(kit, &digest, None)?;
    }
    if !store.is_archive() {
        for &provider in kit.spec().optional {
            let name = provider.filename();
            if !root.join("osdi").join(name).is_file() && !root.join(name).is_file() {
                continue;
            }
            let Some(other) = pdk_install::KITS
                .iter()
                .find(|k| k.required == [provider] && k.entry.is_none())
            else {
                let _ = writeln!(
                    std::io::stderr(),
                    "warning: {kit} does not install optional {name}. Supply it with --osdi or a host archive."
                );
                continue;
            };
            if let Err(e) = install(other.kit, other.name, source) {
                let _ = writeln!(
                    std::io::stderr(),
                    "warning: skipping optional {}: {e}",
                    other.name.to_ascii_uppercase()
                );
            }
        }
    }
    Ok(primary.unwrap())
}

fn cache_engine(
    base: &Path,
    stage: &Path,
    provider: Engine,
    engine: &EngineFile,
) -> Result<PathBuf> {
    let name = provider.filename();
    let object = stage.join(name);
    fs::create_dir(&object)?;
    let path = object.join(name);
    fs::copy(&engine.path, &path)?;
    fs::write(path.with_added_extension("sha256"), &engine.digest)?;
    let digest = checked_digest(&path)?;
    warn_if_stale(&path, load_engine(&path, provider, &digest)?.as_ref());
    let dest = base.join(&digest);
    check_dir_path(base, &dest)?;
    let installed_path = dest.join(name);
    if let Err(e) = fs::rename(&object, &dest) {
        if !dest.symlink_metadata()?.is_dir() {
            return Err(e.into());
        }
        regular_file(&installed_path)?;
        regular_file(&installed_path.with_added_extension("sha256"))?;
        if verify(&installed_path, &digest).is_err() {
            zams_cli::publish::replace_regular(&path, &installed_path)?;
            ModelStore::publish_record(&installed_path.with_added_extension("sha256"), &digest)?;
        }
    }
    verify(&installed_path, &digest)?;
    Ok(installed_path)
}

fn named_install(kit: Kit, requested: &str, args: &[&str]) -> Result<PathBuf> {
    if let ["--from", dir] = args {
        if dir.is_empty() || dir.starts_with('-') {
            return Err(HELP.into());
        }
        return install(kit, requested, Some(Path::new(dir))).map_err(crate::outcome::input);
    }
    let Some(pdk_install::Pin {
        path: filename,
        sha256: digest,
        ..
    }) = kit.spec().archive()
    else {
        return match args {
            [] => install(kit, requested, None).map_err(crate::outcome::input),
            _ => Err(HELP.into()),
        };
    };
    let mut flags = args.to_vec();
    let path;
    // Only these complete invocations imply archive discovery. All other
    // options must pass the archive parser before touching the model store.
    if matches!(args, [] | ["--dest", _]) {
        let dest = args.get(1).copied();
        if dest.is_some_and(|dir| dir.is_empty() || dir.starts_with('-')) {
            return Err(HELP.into());
        }
        let dest = dest.map(Path::new);
        let store = ModelStore::open(dest).map_err(crate::outcome::input)?;
        require_declared(&store, kit).map_err(crate::outcome::input)?;
        let local = store.bundle().join(filename);
        let adjacent = std::env::current_exe()?.with_file_name(filename);
        if let Some(file) = [local, adjacent].into_iter().find(|p| p.is_file()) {
            path = file.to_string_lossy().into_owned();
            flags.extend(["--from-archive", &path]);
        } else if env_compat::ZamsPaths::from_env()?
            .cache_dir(None)
            .is_ok_and(|cache| cache.join("archives").join(digest).is_file())
        {
            flags.push("--offline");
        } else if dest.is_some() {
            return Err(crate::outcome::input(format!(
                "missing {filename}: supply --from-archive FILE"
            )));
        } else {
            return install(kit, requested, None).map_err(crate::outcome::input);
        }
    }
    if !args
        .iter()
        .any(|s| matches!(*s, "--sha256" | "--sums" | "--sig"))
    {
        flags.extend(["--sha256", digest]);
    }
    let run = pdk_install::prepare_kit_install(&flags, Some(kit))?;
    if layout_variant(kit, requested).is_some() {
        writeln!(
            std::io::stderr(),
            "Using the generic {kit} archive for {requested}. Use --from DIR to select a local profile."
        )?;
    }
    run().map_err(crate::outcome::input)
}

fn probe_tool(path: &Path) -> std::io::Result<std::process::Output> {
    let msvc = cfg!(windows)
        && path
            .file_stem()
            .is_some_and(|s| s.eq_ignore_ascii_case("cl"));
    crate::env_compat::child_command(tool_path(path).as_os_str())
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
    if store
        .metadata(engine)
        .and_then(|e| e.osdi_minor)
        .is_some_and(|m| abi != format!("0.{m}"))
    {
        return Err(format!(
            "declared osdi_minor disagrees with ABI {abi} for {}",
            file.path.display()
        )
        .into());
    }
    Ok(Some(CheckedEngine { file, abi, warning }))
}

struct KitState<'a> {
    engine: &'a ComponentState<CheckedEngine>,
    cards: ComponentState<PathBuf>,
}

impl<'a> KitState<'a> {
    fn inspect(store: &ModelStore, kit: Kit, engine: &'a ComponentState<CheckedEngine>) -> Self {
        let cards = store.cards(kit).and_then(|cards| {
            let Some(cards) = cards else {
                return Ok(None);
            };
            let index = cards.join(kit.installed_index(&cards)?);
            if !index.is_file() {
                return Err(format!("missing {}", index.display()).into());
            }
            pdk_cards::verify(&cards)?;
            pdk_install::check_corners(&cards, kit)?;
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
    writeln!(crate::outcome::stdout(), "ABI {}", lib.version())?;
    if engine == Engine::Bsim4 {
        if let Some(message) = check_bsim_outputs(&lib)? {
            writeln!(crate::outcome::stdout(), "{message}")?;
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
        crate::outcome::stdout(),
        r#"{{"schema_version":1,"schema":"zams.pdk_doctor/1","ok":false,"status":"fail","error":{},"hint":{},"tools":{{}},"pdks":{{}}}}"#,
        quoted(error),
        quoted(hint)
    )
}

fn doctor(json: bool, dest: Option<&Path>) -> Result<()> {
    let result = doctor_report(json, dest);
    if let Err(e) = &result {
        if crate::outcome::classify(e.as_ref()) == crate::Exit::Output {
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
                    crate::outcome::stdout(),
                    r#"{{"schema_version":1,"osdi_dir":{},"cache_dir":{},"tools":{{}},"pdks":{{}},"current":{{"ok":false,"path":{},"error":{}}}}}"#,
                    quoted(&root.to_string_lossy()),
                    quoted(&paths.cache_dir(None)?.join("pdk").to_string_lossy()),
                    quoted(&current.to_string_lossy()),
                    quoted(&message)
                )?;
            } else {
                writeln!(crate::outcome::stdout(), "OSDI bundle {message}")?;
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
                let metadata = store
                    .metadata(engine)
                    .and_then(|e| {
                        Some(format!(
                            r#","osdi_minor":{},"noise_typed":{},"noise_laws":[{}]"#,
                            e.osdi_minor?,
                            e.noise_typed?,
                            e.noise_laws
                                .as_ref()?
                                .iter()
                                .map(|s| quoted(s))
                                .collect::<Vec<_>>()
                                .join(",")
                        ))
                    })
                    .unwrap_or_default();
                models.push(format!(
                    r#""{name}":{{"ok":true,"path":{},"sha256":"{}","abi":{}{metadata}{}}}"#,
                    quoted(&file.path.to_string_lossy()),
                    file.digest,
                    quoted(&checked.abi),
                    if engine==Engine::BsimCmg {r#","correlation":"predictive","notice":"predictive, not silicon-correlated""#} else {""}
                ));
                if !json {
                    writeln!(
                        crate::outcome::stdout(),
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
                    writeln!(crate::outcome::stdout(), "{name} invalid: {e}")?;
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

    let ngspice =
        crate::ngspice_binary(None).unwrap_or_else(|_| env_compat::bundled_ngspice(bundle));
    let mut tools = Vec::new();
    let mut kits = Vec::new();
    if !json {
        writeln!(
            crate::outcome::stdout(),
            "OSDI bundle {}\nPDK cache {}",
            bundle.display(),
            base.display()
        )?;
    }

    {
        let name = "ngspice";
        let path = env_compat::executable_path(ngspice);
        let output = probe_tool(&path);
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
                crate::outcome::stdout(),
                "{name} {} ({}) {version}",
                if ok { "ok" } else { "unavailable" },
                path.display()
            )?;
        }
    }
    for kit in Kit::ALL {
        let spec = kit.spec();
        let missing = spec.required.iter().find(|e| !engines[e].ready());
        let provider = spec
            .required
            .iter()
            .find(|e| matches!(engines[e], ComponentState::Invalid(_)))
            .or(missing)
            .copied()
            .unwrap_or_else(|| kit.engine());
        let state = KitState::inspect(&store, kit, &engines[&provider]);
        let ready = state.ready(kit);
        let mut status = state.status(kit);
        if let Some(engine) = missing.filter(|_| spec.required.len() > 1) {
            status += &format!(", requires {}", engine.filename());
        }
        let mut fields = format!(
            r#","engine_ready":{},"cards_ready":{}"#,
            state.engine.ready(),
            state.cards.ready()
        );
        let list = |engines: &[Engine]| {
            engines
                .iter()
                .map(|e| quoted(e.filename()))
                .collect::<Vec<_>>()
                .join(",")
        };
        fields += &format!(
            r#","provenance":"{}","required":[{}],"optional":[{}]"#,
            spec.provenance.label(),
            list(spec.required),
            list(spec.optional)
        );
        if kit == Kit::Asap7 {
            fields +=
                r#","correlation":"predictive","notice":"predictive, not silicon-correlated""#;
            if !json {
                writeln!(
                    crate::outcome::stdout(),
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
                            crate::outcome::stdout(),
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
            let descriptors = spec
                .required
                .iter()
                .map(|e| e.descriptor())
                .collect::<Vec<_>>()
                .join(", ");
            writeln!(
                crate::outcome::stdout(),
                "{kit} ({descriptors}) {status} [{}]",
                spec.provenance.label()
            )?;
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
            crate::outcome::stdout(),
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

const BUILD_HELP: &str = "Usage: zams pdk build [bsim3] [--builder FILE] [-- ARGS...]
Run a trusted Bash builder for bsim3v3 and bsim3v32 from the current directory.
The default is tools/osdi-bsim3/build.sh. Arguments after -- go to the builder.
This explicit step is separate from installation. Cargo never runs the builder.";

fn build(args: &[&str]) -> Result<()> {
    let (flags, pass) = args
        .iter()
        .position(|&s| s == "--")
        .map_or((args, &[][..]), |i| (&args[..i], &args[i + 1..]));
    let flags = match flags {
        ["bsim3" | "tr1um", rest @ ..] => rest,
        _ => flags,
    };
    let script = match flags {
        [] => "tools/osdi-bsim3/build.sh",
        ["--builder", file] if !file.is_empty() && !file.starts_with('-') => file,
        _ => return Err(BUILD_HELP.into()),
    };
    let path = Path::new(script);
    if !regular_file(path).map_err(crate::outcome::input)? {
        return Err(crate::outcome::input(format!(
            "missing {script}: supply a trusted OSDI build script with --builder FILE"
        )));
    }
    crate::outcome::phase(crate::Exit::Exec);
    let status = crate::env_compat::child_command("bash")
        .arg("--")
        .arg(path)
        .args(pass)
        .status()?;
    if !status.success() {
        return Err(crate::outcome::execution(format!(
            "{script} failed ({status})"
        )));
    }
    Ok(())
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let args = args.iter().map(String::as_str).collect::<Vec<_>>();
    match args.as_slice() {
        [] => return Err("missing pdk command (see pdk --help)".into()),
        ["build", "--help" | "-h"] => writeln!(crate::outcome::stdout(), "{BUILD_HELP}")?,
        ["build", rest @ ..] => return build(rest),
        ["inspect", "--help" | "-h"] => writeln!(
            std::io::stdout(),
            "Usage: zams pdk inspect --osdi FILE [--format csv | --json]
Repeat --osdi to list operating-point outputs from multiple trusted libraries."
        )?,
        ["--help" | "-h"] | ["install" | "doctor" | "rollback", "--help" | "-h"] => {
            writeln!(crate::outcome::stdout(), "{HELP}")?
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
            crate::outcome::phase(crate::Exit::Input);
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
            crate::outcome::phase(crate::Exit::Input);
            return doctor(json, flags.get("--dest").map(Path::new));
        }
        ["rollback", rest @ ..] => {
            let dest = match rest {
                [] => None,
                ["--dest", dir] if !dir.starts_with('-') => Some(Path::new(dir)),
                _ => return Err(HELP.into()),
            };
            writeln!(
                crate::outcome::stdout(),
                "{}",
                pdk_install::rollback(dest)?.display()
            )?;
        }
        ["install", name, rest @ ..] => {
            let kit = Kit::named(name).ok_or(HELP)?;
            writeln!(
                crate::outcome::stdout(),
                "{}",
                tool_path(&named_install(kit, name, rest)?).display()
            )?;
            if kit == Kit::Tr1um {
                writeln!(
                    std::io::stderr(),
                    "TR-1um (shuttle-unverified), use .include tr1um"
                )?;
            }
            if kit == Kit::Asap7 {
                writeln!(crate::outcome::stdout(), "ASAP7 is predictive, not silicon-correlated. Version 107 cards, verify equation version against the DSO.")?;
            }
        }
        _ => return Err(HELP.into()),
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn required_descriptors(deck: &SpiceDeck) -> Vec<&'static str> {
        required_engines(deck)
            .into_iter()
            .map(Engine::descriptor)
            .collect()
    }

    #[test]
    fn bsim3_discovery_uses_the_instantiated_cards_revision() -> Result<()> {
        for (model, expected) in [
            ("nmos LEVEL=49 VERSION=3.2.4", "bsim3v32"),
            ("pmos level=8 version=\"3.2.0\"", "bsim3v32"),
            ("nmos level=8 version=3.2", "bsim3v32"),
            ("pmos level=49 version=3.24", "bsim3v32"),
            ("pmos level=53 version=3.3.0", "bsim3v3"),
            ("bsim3v3 version=3.24", "bsim3v32"),
            ("bsim3 version=3.2.2", "bsim3v32"),
            ("nmos level=49 version=3.3.0", "bsim3v3"),
            ("pmos level=8 version=3.3", "bsim3v3"),
            ("nmos level=49", "bsim3v3"),
            ("pmos level=53", "bsim3v3"),
            ("nmos level=54 version=3.2.4", "bsim4_ecl"),
            ("BSIM3V32", "bsim3v32"),
            ("sp_bsim3v3", "bsim3v3"),
        ] {
            let deck = zams_solve::parse_spice_str(
                &format!(
                    "MOS\nM1 d g 0 0 m\n.model m {model}\n\
                     .model unused32 nmos level=49 version=3.2.4\n\
                     .model unused33 pmos level=8 version=3.3.0"
                ),
                None,
            )?;
            assert_eq!(required_descriptors(&deck), [expected], "{model}");
        }
        // A malformed bare release is rejected before provider discovery.
        assert!(zams_solve::parse_spice_str(
            "MOS\nM1 d g 0 0 m\n.model m nmos level=49 version=3.2.4a",
            None,
        )
        .is_err());
        assert!(!Engine::Bsim3.provides("BSIM3V32"));
        assert!(!Engine::Bsim3v32.provides("bsim3v3"));
        Ok(())
    }

    #[test]
    fn bsim3_duplicate_versions_are_rejected_before_provider_lookup() {
        for model in [
            "nmos level=49 version=3.2.4 version=3.3",
            "pmos level=53 version=3.24 version=3.3.0",
        ] {
            let text = format!("MOS\nM1 d g 0 0 m\n.model m {model}");
            let err = zams_solve::parse_spice_str(&text, None).unwrap_err();
            assert_eq!(
                err.to_string(),
                "<input>:3: .model m: duplicate model parameter version",
                "{model}"
            );
        }
    }

    #[test]
    fn bsim3_discovery_prefers_string_versions_on_edited_cards() -> Result<()> {
        // A programmatic edit can leave a version in both fields of a ModelCard.
        for (model, numeric, expected) in [
            ("nmos level=49 version=3.2.4", 3.3, "bsim3v32"),
            ("pmos level=53 version=3.3.0", 3.24, "bsim3v3"),
        ] {
            let text = format!("MOS\nM1 d g 0 0 m\n.model m {model}");
            let mut deck = zams_solve::parse_spice_str(&text, None)?;
            deck.mutate_model("m", |card| card.numeric.push(("version".into(), numeric)))?;
            assert_eq!(required_descriptors(&deck), [expected], "{model}");
        }
        Ok(())
    }

    #[test]
    fn bsim3_rejects_malformed_quoted_version_before_provider_lookup() -> Result<()> {
        let deck = zams_solve::parse_spice_str(
            "MOS\nM1 d g 0 0 m\n.model m nmos level=49 version=\"3.2.4a\"",
            None,
        )?;
        assert!(required_descriptors(&deck).is_empty());
        let err = bind(&deck, &[]).err().expect("invalid BSIM3 version");
        assert_eq!(
            err.to_string(),
            ".model m: MODEL_UNAVAILABLE: invalid BSIM3 version \"3.2.4a\" for nmos"
        );
        Ok(())
    }

    #[cfg(unix)]
    fn compile_router_model(path: &Path, model: &str, marker: &str) -> Result<()> {
        let source = path.with_extension("c");
        fs::write(&source, marker)?;
        let status = std::process::Command::new("cc")
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .args(["-shared", "-fPIC", "-I../zams-osdi/tests/osdi_mock"])
            .arg(format!("-DMODEL_NAME=\"{model}\""))
            .arg("tests/pdk/router_model.c")
            .arg(&source)
            .arg("-o")
            .arg(path)
            .status()?;
        assert!(status.success());
        Ok(())
    }

    fn with_flat_store(test: impl FnOnce(&Path) -> Result<()>) -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.to_str().unwrap();
        let vars = [
            (env_compat::OSDI_DIR.primary_name(), root),
            (env_compat::CACHE_DIR.primary_name(), root),
        ];
        crate::command_tests::isolated(&vars, || test(ModelStore::open(None)?.bundle()))
    }

    #[test]
    fn bsim3_missing_provider_order_depends_only_on_instantiated_cards() -> Result<()> {
        with_flat_store(|_| {
            let both_missing = "MODEL_UNAVAILABLE: missing bsim3v3.osdi";
            for (instances, missing) in [
                ("M1 d g 0 0 nch", "MODEL_UNAVAILABLE: missing bsim3v32.osdi"),
                ("M1 d g 0 0 nch\nM2 d g 0 0 pch", both_missing),
                ("M2 d g 0 0 pch\nM1 d g 0 0 nch", both_missing),
            ] {
                let deck = zams_solve::parse_spice_str(
                    &format!(
                        "MOS\n{instances}\n.model nch nmos level=49 version=3.2.4\n\
                         .model pch pmos level=8 version=3.3.0\n\
                         .model unused nmos level=49 version=\"3.2.4a\""
                    ),
                    None,
                )?;
                assert!(deck.models.contains_key("pch"));
                let err = bind(&deck, &[]).err().expect("missing BSIM3 provider");
                assert_eq!(err.to_string(), missing, "{instances}");
            }
            Ok(())
        })
    }

    #[cfg(unix)]
    #[test]
    fn bsim3_explicit_providers_override_only_the_matching_revision() -> Result<()> {
        with_flat_store(|root| {
            let install = |engine: Engine| {
                let path = root.join(engine.filename());
                compile_router_model(&path, engine.descriptor(), "")?;
                load_engine(&path, engine, &pdk_install::sha256_file(&path)?)
            };
            let deck = zams_solve::parse_spice_str(
                "MOS\nM1 d g 0 0 m\n.model m nmos level=49 version=3.2.4",
                None,
            )?;
            let legacy = install(Engine::Bsim3)?;
            let err = bind(&deck, std::slice::from_ref(&legacy))
                .err()
                .unwrap()
                .to_string();
            assert_eq!(err, "MODEL_UNAVAILABLE: missing bsim3v32.osdi");
            let v32 = install(Engine::Bsim3v32)?;
            let requests = discover(required_engines(&deck), std::slice::from_ref(&legacy))?;
            assert_eq!(requests.len(), 1);
            assert!(requests[0].path.ends_with("bsim3v32.osdi"));
            assert_eq!(requests[0].expected.as_deref(), v32.sha256());
            assert!(discover(required_engines(&deck), std::slice::from_ref(&v32))?.is_empty());
            let bound = bind(&deck, &[legacy, v32]);
            if zams_osdi::mos::is_bsim3("bsim3v32") {
                assert!(bound?.is_empty());
            } else {
                assert!(bound
                    .err()
                    .unwrap()
                    .to_string()
                    .contains("MODEL_UNAVAILABLE"));
            }
            Ok(())
        })
    }

    #[cfg(unix)]
    #[test]
    fn bsim3v32_alone_cannot_supply_a_bsim3v3_card() -> Result<()> {
        with_flat_store(|root| {
            let deck = zams_solve::parse_spice_str(
                "MOS\nM1 d g 0 0 m\n.model m nmos level=49 version=3.3.0",
                None,
            )?;
            assert!(bind(&deck, &[])?.is_empty());
            let engine = Engine::Bsim3v32;
            let path = root.join(engine.filename());
            compile_router_model(&path, engine.descriptor(), "")?;
            assert!(bind(&deck, &[])?.is_empty());
            let v32 = load_engine(&path, engine, &pdk_install::sha256_file(&path)?)?;
            for result in [
                bind(&deck, &[v32]),
                discover([Engine::Bsim3, engine].into(), &[]),
            ] {
                let err = result.err().expect("missing BSIM3 3.3 provider");
                assert_eq!(err.to_string(), "MODEL_UNAVAILABLE: missing bsim3v3.osdi");
            }
            Ok(())
        })
    }

    #[cfg(unix)]
    #[test]
    fn bsim3_discovery_and_osdi_agree_on_revision() -> Result<()> {
        use crate::deck::{DeckPlan, ModelCache};
        with_flat_store(|root| {
            for engine in [Engine::Bsim3, Engine::Bsim3v32] {
                compile_router_model(&root.join(engine.filename()), engine.descriptor(), "")?;
            }
            let path = root.join("revision.sp");
            let cache = ModelCache::default();
            let flags = Default::default();
            for (versions, expected) in [
                (
                    &[
                        "3.2", "3.2.0", "3.20", "3.2.2", "3.22", "3.2.3", "3.23", "3.2.4", "3.24",
                    ][..],
                    "bsim3v32",
                ),
                (&["3.3", "3.3.0", "3.30"][..], "bsim3v3"),
            ] {
                for version in versions {
                    for spelling in [
                        version.to_string(),
                        format!("\"{version}\""),
                        format!("'{version}'"),
                    ] {
                        let text = format!("revision\n.model n nmos version={spelling} level=49\nM1 d g 0 0 n\n.op");
                        let deck = zams_solve::parse_spice_str(&text, None)?;
                        assert_eq!(required_descriptors(&deck), [expected], "{spelling}");
                        fs::write(&path, text)?;
                        let cards = crate::cards::Cards::load(&path)?;
                        let plan = DeckPlan::new(&cards, &flags, None)?;
                        let circuit = plan.point(0, &cache)?.circuit()?;
                        assert_eq!(
                            circuit.osdi_model_info(0).unwrap().name,
                            expected,
                            "{spelling}"
                        );
                    }
                }
            }
            Ok(())
        })
    }

    #[cfg(unix)]
    #[test]
    fn bsim3_mixed_providers_are_bit_exact_at_one_and_four_threads() -> Result<()> {
        use crate::deck::{DeckPlan, ModelCache};
        use zams_solve::{linear::Backend, BranchPool};

        with_flat_store(|root| {
            for engine in [Engine::Bsim3, Engine::Bsim3v32] {
                compile_router_model(&root.join(engine.filename()), engine.descriptor(), "")?;
            }
            let path = root.join("mixed.sp");
            fs::write(
                &path,
                "BSIM3 revisions
.step param bias list 0.1 0.5 1 2
Vd d 0 {bias}
Vg g 0 3
R1 d v 1
M1 v g 0 0 nch
M2 d g 0 0 pch
.model nch bsim3v32 type=1 binunit=2
.model pch pmos level=8 version=3.3.0
.op
.end",
            )?;
            let cards = crate::cards::Cards::load(&path)?;
            let flags = Default::default();
            let run = |threads| -> Result<_> {
                let plan = DeckPlan::new(&cards, &flags, None)?;
                assert_eq!(plan.template.point_count(), 4);
                Ok(BranchPool::map_sweep(
                    4,
                    threads,
                    || Ok(ModelCache::default()),
                    |cache, i| {
                        let mut circuit = plan.point(i, cache).unwrap().circuit().unwrap();
                        assert_eq!(circuit.osdi_model_info(0).unwrap().name, "bsim3v32");
                        assert_eq!(circuit.osdi_model_info(1).unwrap().name, "bsim3v3");
                        let op = circuit.operating_point(None, None, &Backend::Auto)?;
                        Ok(op.into_iter().map(f64::to_bits).collect::<Vec<_>>())
                    },
                )?)
            };
            assert_eq!(run(1)?, run(4)?);
            Ok(())
        })
    }

    fn write_card(path: &Path, value: u8) -> Result<()> {
        fs::create_dir_all(path.parent().unwrap())?;
        fs::write(path, format!(".lib tt\n.param v={value}\n.endl tt\n"))?;
        Ok(())
    }

    #[test]
    fn gf180_waferspace_prefers_its_nested_tree_to_plain_mcu_d() -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.join("checkout");
        let mcu = root.join("gf180mcuD");
        let wafer = root.join("WaferSpace");
        let nested_mcu = wafer.join("gf180mcuD");
        let plain = mcu.join(GF_INDEX);
        let nested = nested_mcu.join("models/gf180mcuD.lib.spice");
        write_card(&plain, 1)?;
        write_card(&nested, 2)?;
        for (i, (from, requested, expected)) in [
            (&root, "WAFERSPACE", &nested),
            (&root, "gf180mcuD", &plain),
            (&mcu, "WaferSpace", &plain),
            (&wafer, "WaferSpace", &nested),
            (&nested_mcu, "wafer.space", &nested),
        ]
        .into_iter()
        .enumerate()
        {
            let cards = dir.0.join(i.to_string());
            let source = stage_cards(from, &cards, Kit::Gf180, requested)?;
            assert_eq!(source.as_ref(), Some(expected));
            assert_eq!(fs::read(cards.join(GF_INDEX))?, fs::read(expected)?);
        }
        let standard = nested_mcu.join(GF_INDEX);
        write_card(&standard, 4)?;
        assert_eq!(
            stage_cards(&root, &dir.0.join("standard"), Kit::Gf180, "WaferSpace")?,
            Some(standard)
        );
        // Even a matching child must not override a mismatched explicit root.
        write_card(&wafer.join(GF_INDEX), 3)?;
        let cards = dir.0.join("rejected");
        let err = stage_cards(&wafer, &cards, Kit::Gf180, "gf180mcuD").unwrap_err();
        assert!(err
            .to_string()
            .contains("is a WaferSpace tree, requested gf180mcuD"));
        assert!(!cards.exists());
        Ok(())
    }

    #[test]
    fn gf180_flat_indices_respect_profile_spelling_aliases() -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.join("checkout");
        let d = root.join("models/gf180mcuD.lib.spice");
        let wafer = root.join("WaferSpace.lib.spice");
        write_card(&d, 1)?;
        let generic = root.join(GF_INDEX);
        write_card(&generic, 3)?;
        let cards = dir.0.join("generic");
        assert_eq!(
            stage_cards(&root, &cards, Kit::Gf180, "WaferSpace")?,
            Some(generic)
        );
        write_card(&wafer, 2)?;
        for (requested, expected) in [("wafer.space", wafer), ("GF180MCU-D", d)] {
            let cards = dir.0.join(requested);
            stage_cards(&root, &cards, Kit::Gf180, requested)?;
            assert_eq!(fs::read(cards.join(GF_INDEX))?, fs::read(expected)?);
        }
        let only_wafer = dir.0.join("flat");
        write_card(&only_wafer.join("models/waferspace.lib"), 4)?;
        let cards = dir.0.join("rejected");
        let err = stage_cards(&only_wafer, &cards, Kit::Gf180, "gf180mcu-D").unwrap_err();
        assert!(err.to_string().contains("missing gf180mcu-D model cards"));
        assert!(!cards.exists());
        Ok(())
    }

    #[test]
    fn sky130_explicit_profile_selects_only_its_own_index() -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.join("checkout");
        let a = root.join("models/sky130A.lib.spice");
        let b = root.join("models/sky130B.lib.spice");
        write_card(&a, 1)?;
        let missing = dir.0.join("missing");
        let err = stage_cards(&root, &missing, Kit::Sky130, "sky130B").unwrap_err();
        assert!(err.to_string().contains("sky130B"));
        assert!(!missing.exists());
        write_card(&b, 2)?;
        write_card(&root.join(SKY_INDEX), 3)?;
        for (requested, expected) in [("SKY130B", b), ("sky130a", a)] {
            let cards = dir.0.join(requested);
            let source = stage_cards(&root, &cards, Kit::Sky130, requested)?;
            assert_eq!(source.as_ref(), Some(&expected));
            assert_eq!(fs::read(cards.join(SKY_INDEX))?, fs::read(expected)?);
        }
        let exact = root.join("libs.tech/ngspice/sky130B.lib.spice");
        fs::create_dir_all(exact.parent().unwrap())?;
        fs::rename(root.join("models/sky130B.lib.spice"), &exact)?;
        let cards = dir.0.join("other");
        assert_eq!(
            stage_cards(&root, &cards, Kit::Sky130, "sky130B")?,
            Some(exact)
        );
        Ok(())
    }

    #[test]
    fn sky130_rejects_a_different_variant_as_the_fallback_root() -> Result<()> {
        let dir = Scratch::new()?;
        let a = dir.0.join("sky130A");
        let b = dir.0.join("sky130B");
        write_card(&a.join(SKY_INDEX), 1)?;
        write_card(&b.join(SKY_INDEX), 2)?;
        let cards = dir.0.join("cards");
        let err = stage_cards(&a, &cards, Kit::Sky130, "sky130B").unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("sky130A") && msg.contains("sky130B"), "{msg}");
        assert!(!cards.exists());
        stage_cards(&b, &cards, Kit::Sky130, "sky130B")?;
        assert_eq!(
            fs::read(cards.join(SKY_INDEX))?,
            fs::read(b.join(SKY_INDEX))?
        );
        Ok(())
    }

    #[test]
    fn sky130_requires_a_profile_for_ambiguous_trees_or_indices() -> Result<()> {
        let dir = Scratch::new()?;
        for (i, (a, b)) in [
            (
                "sky130A/models/sky130.lib.spice",
                "sky130B/models/sky130.lib.spice",
            ),
            ("models/sky130A.lib.spice", "models/sky130B.lib.spice"),
            (
                "sky130A/models/sky130.lib.spice",
                "libs.tech/ngspice/sky130B.lib.spice",
            ),
        ]
        .into_iter()
        .enumerate()
        {
            let root = dir.0.join(i.to_string());
            write_card(&root.join(a), 1)?;
            write_card(&root.join(b), 2)?;
            let cards = dir.0.join("cards");
            let err = stage_cards(&root, &cards, Kit::Sky130, "sky130").unwrap_err();
            let msg = err.to_string();
            assert!(
                msg.contains("ambiguous") && msg.contains("sky130A") && msg.contains("sky130B"),
                "{msg}"
            );
            assert!(!cards.exists());
        }
        Ok(())
    }

    #[test]
    fn sg13g2_stages_ihp_checkout_ngspice_models() -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.join("checkout");
        let src = root.join("ihp-sg13g2/libs.tech/ngspice/models/cornerMOSlv.lib");
        write_card(&src, 1)?;
        for requested in ["sg13g2", "ihp-sg13g2"] {
            let cards = dir.0.join(requested);
            let source = stage_cards(&root, &cards, Kit::Sg13, requested)?;
            assert_eq!(source.as_ref(), Some(&src));
            assert_eq!(fs::read(cards.join("cornerMOSlv.lib"))?, fs::read(&src)?);
        }
        let license = root.join("LICENSE");
        fs::write(&license, "changed")?;
        let err = stage_cards(&root, &dir.0.join("bad"), Kit::Sg13, "sg13g2").unwrap_err();
        assert_eq!(
            err.to_string(),
            format!("{}: SHA-256 mismatch", license.display())
        );
        Ok(())
    }

    #[test]
    fn gf180_and_sky130_ignore_an_unrelated_project_license_above_models() -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.join("project");
        write_card(&root.join("models").join(GF_INDEX), 1)?;
        write_card(&root.join(SKY_INDEX), 2)?;
        fs::write(root.join("LICENSE"), "unrelated project")?;
        for kit in [Kit::Gf180, Kit::Sky130] {
            let cards = dir.0.join(kit.name());
            assert!(stage_cards(&root, &cards, kit, kit.name())?.is_some());
        }
        Ok(())
    }

    #[test]
    fn asap7_pin_mismatch_names_the_source_file() -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.join("checkout");
        let source = root.join("asap7").join("LICENSE");
        fs::create_dir_all(source.parent().unwrap())?;
        fs::write(&source, "changed")?;
        let err = stage_cards(&root, &dir.0.join("cards"), Kit::Asap7, "asap7").unwrap_err();
        assert_eq!(
            err.to_string(),
            format!("{}: SHA-256 mismatch", source.display())
        );
        Ok(())
    }

    #[test]
    fn sky130b_and_gf180_layout_profiles_keep_relative_includes() -> Result<()> {
        let dir = Scratch::new()?;
        for (i, (kit, profile, alias, index)) in [
            (
                Kit::Sky130,
                "sky130B",
                "SKY130B",
                "libs.tech/ngspice/sky130.lib.spice",
            ),
            (Kit::Sky130, "sky130B", "sky130", "models/sky130B.lib.spice"),
            (
                Kit::Gf180,
                "gf180mcuD",
                "gf180mcu",
                "libs.tech/ngspice/sm141064.ngspice",
            ),
            (
                Kit::Gf180,
                "GF180MCU-D",
                "gf180mcu-D",
                "models/gf180mcuD.lib.spice",
            ),
            (
                Kit::Gf180,
                "WaferSpace",
                "waferspace",
                "libs.tech/ngspice/gf180mcu.lib.spice",
            ),
            (Kit::Gf180, "waferspace", "GF180MCU", "waferspace.lib"),
        ]
        .into_iter()
        .enumerate()
        {
            let root = dir.0.join(format!("checkout-{i}"));
            let input = root.join(profile).join(index);
            let cards = dir.0.join(format!("cards-{i}"));
            fs::create_dir_all(input.parent().unwrap())?;
            fs::write(&input, ".lib tt\n.inc common.inc\n.endl tt\n")?;
            fs::write(input.with_file_name("common.inc"), ".param v=1")?;
            assert_eq!(Kit::named(alias), Some(kit));
            assert_eq!(Kit::library(profile, true), Some(kit));
            assert_eq!(
                Kit::library(input.file_name().unwrap().to_str().unwrap(), true),
                Some(kit)
            );
            assert!(stage_cards(&root, &cards, kit, alias)?.is_some());
            pdk_install::check_corners(&cards, kit)?;
            let canonical = cards.join(kit.index().unwrap());
            assert_eq!(fs::read(&input)?, fs::read(&canonical)?);
            assert_eq!(
                fs::read_to_string(canonical.with_file_name("common.inc"))?,
                ".param v=1"
            );
        }
        Ok(())
    }

    #[test]
    fn sky130b_preserves_open_pdks_sibling_libraries_and_confines_parents() -> Result<()> {
        let dir = Scratch::new()?;
        let root = dir.0.join("sky130B");
        let models = root.join("libs.tech/ngspice");
        let cards = dir.0.join("installed");
        fs::create_dir_all(models.join("corners"))?;
        fs::create_dir_all(root.join("libs.ref"))?;
        fs::write(
            models.join("sky130.lib.spice"),
            ".lib tt\n.inc corners/tt.spice\n.endl tt",
        )?;
        let corner = models.join("corners/tt.spice");
        fs::write(&corner, ".include ../../../libs.ref/device.inc")?;
        fs::write(root.join("libs.ref/device.inc"), ".param v=1")?;
        let kit = Kit::Sky130;
        assert!(stage_cards(&dir.0, &cards, kit, "sky130B")?.is_some());
        pdk_install::check_corners(&cards, kit)?;
        assert_eq!(
            kit.installed_index(&cards)?,
            "libs.tech/ngspice/sky130.lib.spice"
        );
        assert_eq!(
            fs::read_to_string(cards.join("libs.ref/device.inc"))?,
            ".param v=1"
        );
        fs::write(corner, ".include ../../../../outside.inc")?;
        fs::write(dir.0.join("outside.inc"), "")?;
        let err = stage_cards(&dir.0, &dir.0.join("other"), kit, "sky130B").unwrap_err();
        assert!(err.to_string().contains("escapes root"));
        Ok(())
    }

    #[test]
    fn tr1um_requires_both_engines_and_publishes_one_receipt() -> Result<()> {
        with_flat_store(|_| {
            let store = ModelStore::open(None)?;
            let kit = Kit::Tr1um;
            let base = store.install_cache(kit)?;
            fs::create_dir_all(&base)?;
            let mut hashes = Vec::new();
            for engine in [Engine::Bsim3, Engine::Bsim3v32] {
                let name = engine.filename();
                let digest = compile::digest(name.as_bytes())?;
                let dir = base.join(&digest);
                fs::create_dir(&dir)?;
                fs::write(dir.join(name), name)?;
                fs::write(dir.join(name).with_added_extension("sha256"), &digest)?;
                hashes.push(digest);
            }
            let receipt = base.join(kit.name());
            assert!(store.publish_kit(kit, &hashes[0], None).is_err());
            assert!(!receipt.exists());
            let both = hashes.join(",");
            store.publish_kit(kit, &both, None)?;
            for &engine in kit.spec().required {
                let got = store.require_provider(kit, engine)?;
                assert_eq!(fs::read_to_string(got.path)?, engine.filename());
            }
            assert!(store
                .publish_kit(kit, &format!("{both},bad"), None)
                .is_err());
            assert_eq!(fs::read_to_string(&receipt)?, format!("{both} -\n"));
            let cards = base.join("cards");
            let index = kit.index().unwrap();
            fs::create_dir_all(cards.join(index).parent().unwrap())?;
            fs::write(cards.join(index), "* test index\n")?;
            let key = pdk_cards::fingerprint(&cards)?;
            let installed = pdk_cards::publish(&store, kit, &both, &cards)?;
            assert_eq!(fs::read_to_string(&receipt)?, format!("{both} {key}\n"));
            assert_eq!(store.cards(kit)?.as_ref(), Some(&installed));
            assert_eq!(fs::read_to_string(installed.join(index))?, "* test index\n");
            fs::write(receipt, format!("{} -\n", hashes[0]))?;
            assert!(store.engine(Engine::Bsim3).is_err());
            Ok(())
        })
    }

    #[test]
    fn gf180_staging_follows_continued_file_operands_without_rewriting_cards() -> Result<()> {
        let dir = Scratch::new()?;
        let src = dir.0.join("models");
        let cards = dir.0.join("cards");
        fs::create_dir_all(src.join("dir"))?;
        let index =
            ".lib typical\n.include\n+ dir//x.inc\n.lib dir//models.lib\n+ tt // corner\n.endl";
        fs::write(src.join(GF_INDEX), index)?;
        fs::write(src.join("dir/x.inc"), ".param k=1")?;
        fs::write(src.join("dir/models.lib"), ".lib tt\n.endl")?;
        pdk_cards::copy_tree(&src, GF_INDEX, &cards, Kit::Gf180)?;
        pdk_install::check_corners(&cards, Kit::Gf180)?;
        assert_eq!(fs::read_to_string(cards.join(GF_INDEX))?, index);
        for name in ["dir/x.inc", "dir/models.lib"] {
            assert_eq!(fs::read(cards.join(name))?, fs::read(src.join(name))?);
        }
        Ok(())
    }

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
            assert!(stage_cards(&root, &cards, Kit::Gf180, "gf180mcu")?.is_none());
            fs::write(
                src.join(index),
                ".lib typical\n.include design.ngspice\n.endl",
            )?;
            fs::write(src.join("design.ngspice"), ".param value=1")?;
            fs::write(src.join("extra.osdi"), "unused")?;
            assert!(stage_cards(&root, &cards, Kit::Gf180, "gf180mcu")?.is_some());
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
            std::process::Command::new(python_bin())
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
            std::process::Command::new(python_bin())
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
        let path = dir.0.join("bsim4_ecl.osdi");
        let warning = |model: &str, marker: &str| -> Result<_> {
            compile_router_model(&path, model, marker)?;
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
