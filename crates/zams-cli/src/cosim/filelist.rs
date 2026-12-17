//! Ordered, simulator-independent subset of HDL project filelists.
use crate::Result;
use std::{
    fs,
    path::{Path, PathBuf},
};

// Keep canonical paths for filesystem operations and recursion checks. HDL
// tools expect ordinary drive paths or a UNC path with both leading slashes.
pub(super) fn tool_path(path: &mut PathBuf) {
    if cfg!(windows) {
        if let Some(plain) = path.to_str().and_then(without_verbatim_prefix) {
            *path = plain;
        }
    }
}

fn without_verbatim_prefix(path: &str) -> Option<PathBuf> {
    let rest = path.strip_prefix(r"\\?\")?;
    if let Some(share) = rest.strip_prefix(r"UNC\") {
        Some(format!(r"\\{share}").into())
    } else {
        Some(rest.into())
    }
}

#[derive(Default, Debug)]
pub(super) struct FileList {
    pub sources: Vec<PathBuf>,
    pub includes: Vec<PathBuf>,
    pub defines: Vec<String>,
}

impl FileList {
    pub fn read(path: &Path) -> Result<Self> {
        let mut list = Self::default();
        list.expand(path, &mut Vec::new())?;
        Ok(list)
    }

    fn expand(&mut self, path: &Path, stack: &mut Vec<PathBuf>) -> Result<()> {
        let path = path
            .canonicalize()
            .map_err(|e| format!("{}: {e}", path.display()))?;
        if stack.contains(&path) || stack.len() >= 64 {
            return Err(
                format!("recursive or too deeply nested filelist {}", path.display()).into(),
            );
        }
        let src = fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        let src = src.strip_prefix('\u{feff}').unwrap_or(&src);
        stack.push(path.clone());
        let base = path.parent().unwrap();
        for (index, line) in src.lines().enumerate() {
            self.line(line, base, stack)
                .map_err(|e| format!("{}:{}: {e}", path.display(), index + 1))?;
        }
        stack.pop();
        Ok(())
    }

    fn line(&mut self, line: &str, base: &Path, stack: &mut Vec<PathBuf>) -> Result<()> {
        let mut words = words(line)?.into_iter();
        while let Some(word) = words.next() {
            let mut operand = || {
                words
                    .next()
                    .filter(|w| !w.starts_with(['-', '+']))
                    .ok_or_else(|| format!("missing operand for {word}"))
            };
            if word == "-f" {
                self.expand(&base.join(operand()?), stack)?;
            } else if let Some(paths) = word.strip_prefix("+incdir+") {
                for path in paths.split('+') {
                    if path.is_empty() {
                        return Err("empty +incdir+ path".into());
                    }
                    self.includes.push(base.join(path));
                }
            } else if let Some(values) = word.strip_prefix("+define+") {
                for value in values.split('+') {
                    self.define(value)?;
                }
            } else if word == "-I" {
                self.includes.push(base.join(operand()?));
            } else if word == "-D" {
                self.define(&operand()?)?;
            } else if let Some(path) = word.strip_prefix("-I") {
                self.includes.push(base.join(path));
            } else if let Some(value) = word.strip_prefix("-D") {
                self.define(value)?;
            } else if word.starts_with(['-', '+']) {
                return Err(format!("unsupported filelist option {word:?}").into());
            } else {
                self.sources.push(base.join(word));
            }
        }
        Ok(())
    }

    fn define(&mut self, value: &str) -> Result<()> {
        let name = value.split_once('=').map_or(value, |(name, _)| name);
        super::map::identifier(name)?;
        self.defines.push(value.to_owned());
        Ok(())
    }
}

// Double quotes group whitespace. Leave backslashes and SV literal apostrophes intact.
fn words(line: &str) -> Result<Vec<String>> {
    let mut line = line.trim_start();
    let mut words = Vec::new();
    while !line.is_empty() && !line.starts_with('#') && !line.starts_with("//") {
        let mut quoted = false;
        let end = line
            .find(|c: char| {
                if c == '"' {
                    quoted = !quoted;
                }
                !quoted && c.is_whitespace()
            })
            .unwrap_or(line.len());
        let word = line[..end].replace('"', "");
        if quoted || word.is_empty() {
            return Err("unterminated quote or empty filelist argument".into());
        }
        words.push(word);
        line = line[end..].trim_start();
    }
    Ok(words)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tool_arguments_preserve_drive_and_unc_roots() {
        for (input, expected) in [
            (r"\\?\C:\RTL dir\top.sv", r"C:\RTL dir\top.sv"),
            (r"\\?\UNC\server\share\inc", r"\\server\share\inc"),
        ] {
            assert_eq!(without_verbatim_prefix(input).unwrap(), Path::new(expected));
        }
        assert!(without_verbatim_prefix(r"\\server\share\inc").is_none());
    }

    #[test]
    fn nested_paths_and_options_follow_the_declaring_list() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let base = dir.0.canonicalize()?;
        fs::create_dir(base.join("rtl"))?;
        fs::write(
            base.join("project.f"),
            "# project\npkg.sv -f rtl/lib.f top.sv // ordered\n-I local -DTRACE\n",
        )?;
        fs::write(
            base.join("rtl/lib.f"),
            "+incdir+inc+vendor +define+N=8+ON=1'b1\n\"a b.sv\"\n",
        )?;
        let list = FileList::read(&base.join("project.f"))?;
        assert_eq!(
            list.sources,
            ["pkg.sv", "rtl/a b.sv", "top.sv"].map(|p| base.join(p))
        );
        assert_eq!(
            list.includes,
            ["rtl/inc", "rtl/vendor", "local"].map(|p| base.join(p))
        );
        assert_eq!(list.defines, ["N=8", "ON=1'b1", "TRACE"]);
        Ok(())
    }

    #[test]
    fn windows_filelists_preserve_quoted_paths_and_backslashes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let base = dir.0.canonicalize()?;
        fs::write(base.join("project.f"), "\u{feff}-f \"nested list.f\"\r\n")?;
        fs::write(
            base.join("nested list.f"),
            "\u{feff}-I \"local headers\"\r\n\"logic core.sv\"\r\n",
        )?;
        let list = FileList::read(&base.join("project.f"))?;
        assert_eq!(list.includes, [base.join("local headers")]);
        assert_eq!(list.sources, [base.join("logic core.sv")]);
        assert_eq!(
            words(r#""C:\RTL dir\top.sv" "\\server\share\a.sv" // comment"#)?,
            [r"C:\RTL dir\top.sv", r"\\server\share\a.sv"]
        );
        Ok(())
    }

    #[test]
    fn bad_entries_report_file_and_line() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("bad.f");
        for bad in [
            "-f ./bad.f",
            "-f",
            "-I",
            "-D",
            "+incdir+",
            "+define+=1",
            "-unknown",
            "\"a.sv",
        ] {
            fs::write(&path, format!("ok.sv\n{bad}"))?;
            let err = FileList::read(&path).unwrap_err();
            assert!(err.to_string().contains("bad.f:2:"), "{bad}: {err}");
        }
        Ok(())
    }
}
