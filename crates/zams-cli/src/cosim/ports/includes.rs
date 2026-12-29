//! Resolve quoted includes before a backend can search -I ahead of siblings.
//! Keep directives intact so the SV preprocessor still handles macros and guards.
use super::{apply_edits, inventory, read_sv, tokens, BTreeMap, Path, PathBuf, Result};

struct Headers<'a> {
    dir: &'a Path,
    search: &'a [PathBuf],
    copies: BTreeMap<PathBuf, PathBuf>,
    pending: Vec<(PathBuf, PathBuf)>,
}

impl Headers<'_> {
    fn pin(&mut self, source: &Path, text: &str) -> Result<Option<String>> {
        if !text.contains("include") {
            return Ok(None);
        }
        let mut edits = Vec::new();
        for words in tokens(text).windows(3) {
            let ["`", "include", operand] = words else {
                continue;
            };
            let Some(name) = inventory::literal_path(operand) else {
                continue;
            };
            let Some(header) = source
                .parent()
                .into_iter()
                .chain(self.search.iter().map(PathBuf::as_path))
                .map(|dir| dir.join(&name))
                .find(|path| path.is_file())
            else {
                continue;
            };
            let header = header.canonicalize()?;
            // Register before visiting children. Guarded cycles and shared
            // subtrees must point back to the same copy.
            let index = self.copies.len();
            let copy = self.copies.entry(header.clone()).or_insert_with(|| {
                let copy = self.dir.join(format!("header-{index}.svh"));
                self.pending.push((header, copy.clone()));
                copy
            });
            let path = crate::digital::sv_path(copy, true);
            edits.push((
                *operand,
                crate::quoted(path.to_str().ok_or("non-UTF-8 SV include path")?),
            ));
        }
        (!edits.is_empty())
            .then(|| apply_edits(text, edits))
            .transpose()
    }
}

pub(super) fn pin(
    files: &mut [PathBuf],
    inputs: &mut [String],
    search: &[PathBuf],
    dir: &Path,
) -> Result<()> {
    let mut headers = Headers {
        dir,
        search,
        copies: BTreeMap::new(),
        pending: Vec::new(),
    };
    for (i, (file, text)) in files.iter_mut().zip(inputs).enumerate() {
        if let Some(pinned) = headers.pin(file, text)? {
            *text = pinned;
            *file = dir.join(format!("dut-{i}.sv"));
            std::fs::write(&*file, text)?;
        }
    }
    while let Some((header, copy)) = headers.pending.pop() {
        let text = read_sv(&header)?;
        std::fs::write(copy, headers.pin(&header, &text)?.unwrap_or(text))?;
    }
    Ok(())
}
