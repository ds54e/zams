//! Ordered, simulator-independent subset of HDL project filelists.
use crate::Result;
use std::path::{Path, PathBuf};

#[derive(Default, Debug)]
pub(crate) struct FileList {
    pub filelists: Vec<PathBuf>,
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
        let src = crate::source_text::read_bounded_regular_string(
            &path,
            crate::source_text::MAX_CONFIG_BYTES,
        )
        .map_err(|e| format!("{}: {e}", path.display()))?;
        let src = src.strip_prefix('\u{feff}').unwrap_or(&src);
        self.filelists.push(path.clone());
        stack.push(path.clone());
        let base = path.parent().ok_or("filelist has no parent directory")?;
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
            if matches!(word.as_str(), "-f" | "-F") {
                self.expand(&base.join(operand()?), stack)?;
            } else if let Some(path) = word.strip_prefix("+incdir+") {
                if path.is_empty() {
                    return Err("empty +incdir+ path".into());
                }
                self.includes.push(base.join(path));
            } else if let Some(value) = word.strip_prefix("+define+") {
                self.define(value)?;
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
        validate_define(value)?;
        self.defines.push(value.to_owned());
        Ok(())
    }
}

pub(crate) fn validate_define(value: &str) -> Result<()> {
    if value.contains(['\r', '\n', '\0']) {
        return Err("expected a single-line macro definition".into());
    }
    super::identifier(value.split_once('=').map_or(value, |(name, _)| name))
}

// Split plus arguments while quote/escape information is still available.
// Ordinary backslashes (notably drive and UNC paths) and SV apostrophes
// are literal. Comments start only at the beginning of an argument.
pub(super) fn words(line: &str) -> Result<Vec<String>> {
    if line.contains('\0') {
        return Err("NUL in filelist".into());
    }
    let mut chars = line.chars().peekable();
    let mut words = Vec::new();
    while let Some(&first) = chars.peek() {
        if first.is_whitespace() {
            chars.next();
            continue;
        }
        if first == '#' || (first == '/' && chars.clone().nth(1) == Some('/')) {
            break;
        }
        let mut word = String::new();
        let mut quoted = false;
        while let Some(c) = chars.next() {
            match c {
                '"' => quoted = !quoted,
                // A quoted Windows directory can end in a backslash.
                // Keep quoted paths literal, including that last separator.
                '\\' if !quoted => {
                    let escaped = chars
                        .next_if(|&next| next.is_whitespace() || matches!(next, '#' | '+' | '"'));
                    word.push(escaped.unwrap_or('\\'));
                }
                '+' if !quoted => {
                    if let Some(prefix) = ["+incdir+", "+define+"]
                        .into_iter()
                        .find(|p| word.starts_with(p))
                    {
                        words.push(std::mem::replace(&mut word, prefix.to_owned()));
                    } else {
                        word.push(c);
                    }
                }
                c if !quoted && c.is_whitespace() => break,
                _ => word.push(c),
            }
        }
        if quoted || word.is_empty() {
            return Err("unterminated quote or empty filelist argument".into());
        }
        words.push(word);
    }
    Ok(words)
}
