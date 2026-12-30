//! Resolve quoted includes before a backend can search -I ahead of siblings.
//! Keep directives intact so the SV preprocessor still handles macros and guards.
use super::{apply_edits, inventory, read_sv, tokens, BTreeMap, Path, PathBuf, Result};

struct Headers<'a> {
    search: &'a [PathBuf],
    copies: BTreeMap<PathBuf, String>,
    pending: Vec<(PathBuf, String)>,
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
            let header = zams_api::clean_canonicalize(&header)?;
            // Register before visiting children. Guarded cycles and shared
            // subtrees must point back to the same copy.
            let index = self.copies.len();
            // With -grelative-include, Windows ivlpp treats even C:/... as
            // relative to the including file. Keep every operand a basename.
            let copy = self.copies.entry(header.clone()).or_insert_with(|| {
                let copy = format!("__zams_header_{index}.svh");
                self.pending.push((header, copy.clone()));
                copy
            });
            edits.push((*operand, crate::quoted(copy)));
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
) -> Result<Vec<String>> {
    let mut headers = Headers {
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
        std::fs::write(dir.join(copy), headers.pin(&header, &text)?.unwrap_or(text))?;
    }
    Ok(headers.copies.into_values().collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pinned_includes_use_bare_filenames_at_every_depth() -> Result<()> {
        let project = crate::Scratch::new()?;
        let scratch = crate::Scratch::new()?;
        let headers = project.0.join("shared headers");
        std::fs::create_dir(&headers)?;
        std::fs::write(headers.join("outer.svh"), "`include \"inner file.svh\"\n")?;
        std::fs::write(headers.join("inner file.svh"), "`define WIDTH 4\n")?;
        let mut files = [project.0.join("top.sv")];
        let mut inputs = ["`include \"shared headers/outer.svh\"\n".to_owned()];
        let names = pin(&mut files, &mut inputs, &[], &scratch.0)?;
        assert_eq!(names.len(), 2);

        let mut file = files[0].clone();
        for index in 0..2 {
            let text = read_sv(&file)?;
            let operand = text.trim().strip_prefix("`include ").unwrap();
            assert!(!operand.contains(['/', '\\', ':', ' ']), "{operand}");
            let name = format!("__zams_header_{index}.svh");
            assert_eq!(operand, crate::quoted(&name));
            assert!(names.contains(&name));
            file = scratch.0.join(name);
        }
        assert_eq!(read_sv(&file)?, "`define WIDTH 4\n");
        Ok(())
    }
}
