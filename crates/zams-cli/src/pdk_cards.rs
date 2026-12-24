//! Portable model card trees. Preserve include locations and hash the same
//! component-sorted JSON tuples as the maintainer's stage.py.
use crate::{
    pdk_install::{hex, sha256_bytes, sha256_file, Kit, ModelStore},
    quote_json,
};
use std::{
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

fn operand(line: &str) -> Result<Option<&str>> {
    let line = line.trim();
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
    let mut pending = vec![resolve(root, Path::new(""), index)?];
    let mut seen = BTreeSet::new();
    while let Some(rel) = pending.pop() {
        if !seen.insert(rel.clone()) {
            continue;
        }
        let path = root.join(&rel);
        let text = fs::read_to_string(&path)?;
        let dest = cards.join(if rel == Path::new(index) {
            Path::new(kit.index().ok_or("kit has no index")?)
        } else {
            &rel
        });
        fs::create_dir_all(dest.parent().unwrap())?;
        fs::write(dest, &text)?;
        for (i, line) in text.lines().enumerate() {
            let next = operand(line)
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
