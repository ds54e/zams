//! Expand only PDK variables in file operands. Never interpret shell syntax
//! or rescan a substituted value (a real directory name can contain '$').
use super::below_root;
use crate::{
    env_compat::{setting, ZamsPaths},
    Result,
};
use std::{
    env,
    path::{Path, PathBuf},
};

fn variable(text: &str) -> Option<(&str, &str)> {
    let rest = text.strip_prefix('$')?;
    let (key, rest) = if let Some(braced) = rest.strip_prefix('{') {
        braced.split_once('}')?
    } else {
        rest.split_at(
            rest.find(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                .unwrap_or(rest.len()),
        )
    };
    matches!(key, "PDK_ROOT" | "PDK").then_some((key, rest))
}

pub(super) fn starts_variable(text: &str) -> bool {
    variable(text).is_some()
}

pub(super) fn has_variable(text: &str) -> bool {
    text.match_indices('$')
        .any(|(i, _)| starts_variable(&text[i..]))
}

pub(super) fn uses_root(text: &str) -> bool {
    text.match_indices('$')
        .any(|(i, _)| matches!(variable(&text[i..]), Some(("PDK_ROOT", _))))
}

pub(super) fn uses_kit(text: &str) -> bool {
    text.match_indices('$')
        .any(|(i, _)| matches!(variable(&text[i..]), Some(("PDK", _))))
}

pub(super) fn search(dir: &Path, file: &str, paths: &[PathBuf]) -> Result<(PathBuf, bool)> {
    if let Some(path) = expand(dir, file)? {
        return Ok((path, false));
    }
    let name = super::deck_name(dir, file);
    let local = dir.join(name.as_ref());
    if !paths.is_empty() && !local.try_exists()? && Path::new(name.as_ref()).is_relative() {
        for base in paths {
            let path = base.join(super::deck_name(base, file).as_ref());
            if path.is_file() {
                return Ok((path, true));
            }
        }
    }
    Ok((local, false))
}

pub(super) fn substitute(name: &str, root: &Path, kit: &Path) -> PathBuf {
    let mut out = std::ffi::OsString::new();
    let mut rest = name;
    while let Some((prefix, suffix)) = rest.split_once('$') {
        out.push(prefix);
        if let Some((key, tail)) = variable(&rest[prefix.len()..]) {
            out.push(if key == "PDK_ROOT" { root } else { kit });
            rest = tail;
        } else {
            out.push("$");
            rest = suffix;
        }
    }
    out.push(rest);
    PathBuf::from(out)
}

// Reject parent references even when they would resolve back inside the
// tree. Return the checked target so readers do not reopen the original link.
fn contained(root: &Path, relative: &Path, name: &str) -> Result<PathBuf> {
    let escape = || format!("cannot expand {name}: path escapes the PDK directory");
    if !below_root(relative) {
        return Err(escape().into());
    }
    let path = crate::source_text::canonicalize_input(&root.join(relative))
        .map_err(|e| format!("cannot open include {name}: {e}"))?;
    if !path.starts_with(root.canonicalize()?) {
        return Err(escape().into());
    }
    Ok(path)
}

const KITS: &[&str] = &[
    "sky130A",
    "sky130B",
    "gf180mcuA",
    "gf180mcuB",
    "gf180mcuC",
    "gf180mcuD",
    "ihp-sg13g2",
];

// Include origins are canonical. Match the active kit link as well as a
// checkout, without searching a manager's store for inactive versions.
fn enclosing_kit<'a>(dir: &Path, roots: &'a [PathBuf]) -> Option<(&'a Path, &'static str)> {
    for ancestor in dir.ancestors() {
        let Some(kit) = KITS.iter().find(|kit| ancestor.ends_with(kit)) else {
            continue;
        };
        for root in roots {
            let path = root.join(kit);
            if path == ancestor || path.canonicalize().is_ok_and(|p| p == ancestor) {
                return Some((root, kit));
            }
        }
    }
    None
}

// Only infer a missing variant from an exact, unambiguous file match.
// Do not enumerate directories or choose a version from a manager's archive.
fn discover_kit(dir: &Path, name: &str, root: Option<PathBuf>) -> Result<PathBuf> {
    if starts_variable(name) {
        let roots = match root {
            Some(r) => vec![r],
            None => ZamsPaths::from_env()?.pdk_roots(),
        };
        if let Some((root, kit)) = enclosing_kit(dir, &roots) {
            let relative = substitute(name, Path::new("."), Path::new(kit));
            // A missing file in a selected kit must not silently bind to
            // another kit with the same relative file name.
            return contained(root, &relative, name);
        }
        for root in roots {
            let mut found = None;
            for kit in KITS {
                let relative = substitute(name, Path::new("."), Path::new(kit));
                if !below_root(&relative) {
                    break;
                }
                if root.join(&relative).is_file()
                    && found.replace(contained(&root, &relative, name)?).is_some()
                {
                    return Err(format!("ambiguous PDK for {name}: set PDK to select a kit").into());
                }
            }
            if let Some(path) = found {
                return Ok(path);
            }
        }
    }
    Err(format!("cannot expand {name}: set PDK to a kit name or directory").into())
}

pub(super) fn expand(dir: &Path, name: &str) -> Result<Option<PathBuf>> {
    if !name.contains('$') {
        return Ok(None);
    }
    let uses_root = uses_root(name);
    let uses_kit = uses_kit(name);
    if !uses_root && !uses_kit {
        return Ok(None);
    }
    let name = name.replace('\\', "/");
    let name = name.trim_start_matches("./");
    let cwd = env::current_dir()?;
    let root = setting("PDK_ROOT").map(|root| cwd.join(root));
    let kit = setting("PDK").unwrap_or_default();
    if uses_kit && kit.as_os_str().is_empty() {
        return discover_kit(dir, name, root).map(Some);
    }
    // PDK may name an absolute installation or a directory under PDK_ROOT.
    // In a combined path only the kit directory name belongs after the root.
    let component = if uses_root && kit.is_absolute() {
        kit.file_name().map(Path::new).unwrap_or(&kit)
    } else {
        &kit
    };
    let relative = substitute(name, Path::new("."), component);
    if !uses_root {
        // A standalone PDK can be a directory relative to the invocation,
        // even when PDK_ROOT is set for other includes in the same deck.
        if !kit.is_absolute() && !below_root(&relative) {
            return Err(format!("cannot expand {name}: path escapes the PDK directory").into());
        }
        if !starts_variable(name) {
            return contained(&cwd, &relative, name).map(Some);
        }
        if kit.is_absolute() || cwd.join(&relative).is_file() {
            let tail = relative
                .strip_prefix(&kit)
                .map_err(|_| format!("cannot expand {name}: expected a path under PDK"))?;
            return contained(&cwd.join(&kit), tail, name).map(Some);
        }
    }
    if let Some(root) = root {
        return contained(&root, &relative, name).map(Some);
    }
    // Only look up the requested file in known layouts.
    if starts_variable(name) && below_root(&relative) {
        let parent = kit.is_absolute().then(|| kit.parent()).flatten();
        let roots = ZamsPaths::from_env()?.pdk_roots();
        if let Some((root, selected)) = enclosing_kit(dir, &roots) {
            if kit.as_os_str().is_empty() || kit == Path::new(selected) {
                return contained(root, &relative, name).map(Some);
            }
        }
        for root in parent.into_iter().map(Path::to_owned).chain(roots) {
            if root.join(&relative).is_file() {
                return contained(&root, &relative, name).map(Some);
            }
        }
    }
    Err(format!("cannot expand {name}: set PDK_ROOT to the PDK tree").into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iic_osic_tools_is_the_last_discovery_root() {
        assert_eq!(
            ZamsPaths::from_env().unwrap().pdk_roots().last().unwrap(),
            Path::new("/foss/pdks")
        );
    }

    #[test]
    fn explicit_pdk_root_overrides_fallback_even_for_missing_files() {
        // Isolate the environment from other tests running in parallel.
        if let Some(dir) = setting("ZAMS_TEST_PDK_DIR") {
            assert_eq!(
                expand(&dir, "$PDK_ROOT/$PDK/model.inc").unwrap(),
                Some(dir.join("selected/sky130A/model.inc"))
            );
            assert!(expand(&dir, "$PDK_ROOT/$PDK/other.inc").is_err());
            return;
        }

        let dir = crate::Scratch::new().unwrap();
        for root in ["selected", "fallback"] {
            let kit = dir.0.join(root).join("sky130A");
            std::fs::create_dir_all(&kit).unwrap();
            std::fs::write(kit.join("model.inc"), "* model").unwrap();
        }
        std::fs::write(dir.0.join("fallback/sky130A/other.inc"), "* fallback").unwrap();
        let output = std::process::Command::new(env::current_exe().unwrap())
            .args(["--exact", std::thread::current().name().unwrap()])
            .env("ZAMS_TEST_PDK_DIR", &dir.0)
            .env("PDK_ROOT", dir.0.join("selected"))
            .env("PDK", "sky130A")
            .env("VOLARE_HOME", dir.0.join("fallback"))
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        assert!(
            String::from_utf8_lossy(&output.stdout).contains("1 passed"),
            "{output:?}"
        );
    }

    #[test]
    fn expansion_is_single_pass_and_has_identifier_boundaries() {
        let root = Path::new("root with $PDK");
        let kit = Path::new("kit");
        for text in ["$PDK_ROOT/$PDK", "${PDK_ROOT}/${PDK}"] {
            assert_eq!(substitute(text, root, kit), root.join(kit));
        }
        for literal in [
            "$PDK_ROOTED",
            "$PDK2",
            "${PDK:-fallback}",
            "$HOME",
            "$(pwd)",
        ] {
            assert_eq!(substitute(literal, root, kit), Path::new(literal));
            assert!(!starts_variable(literal));
        }
    }

    #[test]
    fn only_a_path_operand_escapes_the_dollar_comment_rule() {
        use crate::cards::physical_card;
        for card in [
            ".include $PDK_ROOT/a",
            ".INC ${PDK}/a",
            ".LIB $PDK/c.lib tt",
            ".lib '${PDK_ROOT}/a b' TT",
        ] {
            assert_eq!(physical_card(&format!("{card} $PDK note"), None), card);
        }
        assert_eq!(physical_card(".param a=1 $PDK", None), ".param a=1");
        assert_eq!(physical_card(".include $PDK_OTHER/f", None), ".include");
        assert_eq!(
            physical_card("M1 d g s b n $mfactor=3", None),
            "M1 d g s b n $mfactor=3"
        );
    }
}
