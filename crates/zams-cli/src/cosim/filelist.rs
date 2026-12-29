mod parse;
use super::map::identifier;
pub(super) use parse::{validate_define, FileList};
use std::path::PathBuf;

// A sibling of the including file wins. Explicit include paths come
// next, with other source directories as a project-wide fallback.
pub(super) fn add_source_dirs(dirs: &mut Vec<PathBuf>, sources: &[PathBuf]) {
    let mut seen = std::collections::BTreeSet::new();
    dirs.extend(
        sources
            .iter()
            .filter_map(|s| s.parent())
            .filter(|dir| seen.insert(*dir))
            .map(PathBuf::from),
    );
}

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

#[cfg(test)]
mod tests {
    use super::{parse::words, *};
    use crate::Result;
    use std::{fs, path::Path};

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

    #[test]
    fn escaped_paths_and_literal_plus_signs_survive_nested_lists() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let base = dir.0.canonicalize()?;
        fs::create_dir(base.join("rtl dir"))?;
        fs::write(base.join("root.f"), r#"-DW=1 -F rtl\ dir/child.f -D W=3"#)?;
        fs::write(
            base.join("rtl dir/child.f"),
            r#"+incdir+"lib+v1"+other\ headers +define+W=2+SUM="1+2"+STR=\"a\+b\"
-f further.f \#input\ file.sv // ignored"#,
        )?;
        fs::write(base.join("rtl dir/further.f"), "λ.sv")?;
        let list = FileList::read(&base.join("root.f"))?;
        assert_eq!(
            list.sources,
            ["rtl dir/λ.sv", "rtl dir/#input file.sv"].map(|s| base.join(s))
        );
        assert_eq!(
            list.includes,
            ["rtl dir/lib+v1", "rtl dir/other headers"].map(|s| base.join(s))
        );
        assert_eq!(
            list.defines,
            ["W=1", "W=2", "SUM=1+2", r#"STR="a+b""#, "W=3"]
        );
        Ok(())
    }

    #[test]
    fn mixed_filelist_cycle_and_malformed_arguments_keep_location() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let root = dir.0.join("root.f");
        let child = dir.0.join("child.f");
        fs::write(&root, "-F child.f")?;
        for bad in [
            "-f root.f",
            "-F",
            "bad\0name",
            "+incdir+ok+",
            "+define+A++B",
        ] {
            fs::write(&child, format!("\n{bad}"))?;
            let err = FileList::read(&root).unwrap_err().to_string();
            assert!(
                err.contains("root.f:1:") && err.contains("child.f:2:"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn trailing_windows_directory_separator_is_literal_in_quotes() -> Result<()> {
        assert_eq!(
            words(r#"-I "C:\rtl dir\" "\\host\share\src.sv""#)?,
            ["-I", r"C:\rtl dir\", r"\\host\share\src.sv"]
        );
        Ok(())
    }
}
