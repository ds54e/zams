//! Portable model card trees. Preserve include locations and hash the same
//! component-sorted JSON tuples as the maintainer's stage.py.
use crate::{
    pdk_install::{hex, sha256_bytes, sha256_file, Kit, ModelStore},
    quote_json,
};
use std::{
    borrow::Cow,
    collections::BTreeSet,
    fs,
    path::{Component, Path, PathBuf},
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn relative(path: &Path) -> Result<String> {
    let s = path
        .to_str()
        .ok_or("invalid PDK path")?
        .replace(std::path::MAIN_SEPARATOR, "/");
    if !s.is_ascii() || s.contains(['\\', ':']) || s.chars().any(char::is_control) {
        return Err(format!("invalid PDK path {s:?}").into());
    }
    Ok(s)
}

pub fn fingerprint(root: &Path) -> Result<String> {
    let mut files = vec![];
    let mut dirs = vec![root.to_owned()];
    let mut seen = BTreeSet::new();
    while let Some(dir) = dirs.pop() {
        if !fs::symlink_metadata(&dir)?.is_dir() {
            return Err("invalid PDK directory".into());
        }
        for item in fs::read_dir(dir)? {
            let item = item?;
            let path = item.path();
            let rel = relative(path.strip_prefix(root)?)?;
            if !seen.insert(rel.to_ascii_lowercase()) {
                return Err(format!("PDK case collision: {rel}").into());
            }
            let kind = item.file_type()?;
            if kind.is_dir() {
                dirs.push(path);
            } else if kind.is_file() {
                files.push((path, rel));
            } else {
                return Err(format!("symlink or special PDK file {rel}").into());
            }
        }
    }
    files.sort();
    let rows = files
        .into_iter()
        .map(|(path, name)| {
            Ok(format!(
                "[{}, \"{}\"]",
                quote_json(&name),
                sha256_file(&path)?
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(hex(&sha256_bytes(
        format!("[{}]", rows.join(", ")).as_bytes(),
    )))
}

pub fn verify(cards: &Path) -> Result<()> {
    if cards.file_name().and_then(|v| v.to_str()) != Some(&fingerprint(cards)?) {
        return Err(format!("PDK model card SHA-256 mismatch for {}", cards.display()).into());
    }
    Ok(())
}

/// A portable card tree cannot depend on the caller's PDK settings.
pub fn has_variable(text: &str) -> bool {
    text.match_indices('$')
        .any(|(i, _)| zams_solve::SpiceComments::pdk_variable(&text[i..]).is_some())
}

// Use the same logical operands for copying a tree and checking corners.
// Only file directives need to be folded. Never rewrite the staged bytes.
pub(crate) fn file_directives(text: &str) -> impl Iterator<Item = (usize, Cow<'_, str>)> {
    let mut comments = zams_solve::SpiceComments::default();
    let mut lines = text
        .lines()
        .enumerate()
        .filter_map(move |(i, raw)| {
            let line = comments.card(raw, false);
            (!line.is_empty() && !line.starts_with('*')).then_some((i, line))
        })
        .peekable();
    std::iter::from_fn(move || {
        let (i, line) = lines.find(|(_, s)| {
            let cmd = s.split_whitespace().next().unwrap_or_default();
            [".inc", ".include", "include", ".lib", ".endl"]
                .iter()
                .any(|name| cmd.eq_ignore_ascii_case(name))
        })?;
        let mut line = Cow::Borrowed(line);
        while let Some((_, rest)) = lines.next_if(|(_, next)| next.starts_with('+')) {
            let buffer = line.to_mut();
            buffer.push(' ');
            buffer.push_str(rest[1..].trim());
        }
        Some((i, line))
    })
}

fn operand(line: &str) -> Result<Option<&str>> {
    let line = zams_solve::SpiceComments::finish(line);
    let (cmd, args) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
    let lib = cmd.eq_ignore_ascii_case(".lib");
    if !lib
        && !cmd.eq_ignore_ascii_case("include")
        && !cmd.eq_ignore_ascii_case(".inc")
        && !cmd.eq_ignore_ascii_case(".include")
    {
        return Ok(None);
    }
    let args = args.trim_start();
    let (name, tail) = if args.starts_with(['\'', '"']) {
        args[1..]
            .split_once(&args[..1])
            .ok_or("unterminated include")?
    } else {
        args.split_at(args.find([' ', '\t', ';']).unwrap_or(args.len()))
    };
    if lib && (tail.trim().is_empty() || tail.trim_start().starts_with([';', '$'])) {
        return Ok(None);
    }
    if name.is_empty() || name.contains(['\\', ':']) || !name.is_ascii() {
        return Err("invalid PDK include".into());
    }
    if has_variable(name) {
        return Err(format!("invalid PDK include {name}: expected a relative file path").into());
    }
    Ok(Some(name))
}

fn resolve(root: &Path, parent: &Path, name: &str) -> Result<PathBuf> {
    let mut rel = parent.to_owned();
    for part in Path::new(name).components() {
        match part {
            Component::Normal(v) => rel.push(v),
            Component::CurDir => continue,
            Component::ParentDir if rel.pop() => continue,
            _ => return Err(format!("PDK include escapes root: {name}").into()),
        }
        let path = root.join(&rel);
        if path.is_symlink() {
            return Err(format!("symlink in {}", path.display()).into());
        }
    }
    if !root.join(&rel).is_file() {
        return Err(format!("missing PDK include {name}").into());
    }
    Ok(rel)
}

pub fn copy_tree(root: &Path, index: &str, cards: &Path, kit: Kit) -> Result<()> {
    let canonical = if index.starts_with("libs.tech/ngspice/") {
        kit.open_pdks_index()
    } else {
        kit.index()
    };
    let canonical = Path::new(canonical.ok_or("kit has no index")?);
    let mut pending = vec![resolve(root, Path::new(""), index)?];
    let mut seen = BTreeSet::new();
    while let Some(rel) = pending.pop() {
        if !seen.insert(rel.clone()) {
            continue;
        }
        let path = root.join(&rel);
        let text = fs::read_to_string(&path)?;
        let dest = if rel == Path::new(index) {
            cards.join(canonical)
        } else if Path::new(index).parent() == Some(Path::new("")) {
            // Moving a flat index into models/ also moves its include closure.
            cards.join(canonical.parent().unwrap()).join(&rel)
        } else {
            cards.join(&rel)
        };
        if dest.exists() {
            return Err(format!("PDK index alias collides with {}", rel.display()).into());
        }
        fs::create_dir_all(dest.parent().unwrap())?;
        fs::write(dest, &text)?;
        for (i, line) in file_directives(&text) {
            let next = operand(&line)
                .and_then(|name| {
                    name.map(|s| resolve(root, rel.parent().unwrap(), s))
                        .transpose()
                })
                .map_err(|e| format!("{}:{}: {e}", path.display(), i + 1))?;
            if let Some(next) = next {
                pending.push(next);
            }
        }
    }
    Ok(())
}

pub fn publish(store: &ModelStore, kit: Kit, digest: &str, cards: &Path) -> Result<PathBuf> {
    let key = fingerprint(cards)?;
    let base = store.cache()?;
    fs::create_dir_all(&base)?;
    let dest = base.join(&key);
    if let Err(e) = fs::rename(cards, &dest) {
        if !dest.symlink_metadata()?.is_dir() {
            return Err(e.into());
        }
        // Keep healthy cache hits untouched. Only replace a damaged regular
        // tree after validating the new copy. Both callers stage privately.
        if fingerprint(&dest)? != key {
            let backup = cards.with_file_name("damaged-cards");
            fs::rename(&dest, &backup)?;
            if let Err(error) = fs::rename(cards, &dest) {
                if verify(&dest).is_err() {
                    fs::rename(&backup, &dest)?;
                    return Err(error.into());
                }
            }
        }
    }
    verify(&dest)?;
    store.publish_kit(kit, digest, Some(key))?;
    Ok(dest)
}
