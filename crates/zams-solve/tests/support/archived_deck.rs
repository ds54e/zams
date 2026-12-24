use super::osdi_dir::osdi_dir;
use std::fmt::Write;
use std::path::Path;

/// The archived KT4 decks record the generator's absolute checkout path.
pub fn read_deck(path: &Path) -> String {
    let source = std::fs::read_to_string(path).unwrap();
    let root = std::path::absolute(osdi_dir()).unwrap();
    let mut text = String::with_capacity(source.len());
    for line in source.lines() {
        if let Some((cmd, arg)) = line.trim().split_once(char::is_whitespace) {
            let arg = arg.trim().trim_matches(['"', '\'']);
            if cmd.eq_ignore_ascii_case(".include") || cmd.eq_ignore_ascii_case("pre_osdi") {
                // The generator and the test runner can have different path
                // syntax. A rooted Unix path is not absolute on Windows.
                let normalized = arg.replace('\\', "/");
                let rooted = normalized.starts_with('/')
                    || matches!(
                        normalized.as_bytes(),
                        [b'a'..=b'z' | b'A'..=b'Z', b':', b'/', ..]
                    );
                if let Some((_, tail)) = normalized
                    .split_once("/third_party/osdi/")
                    .filter(|_| rooted)
                {
                    writeln!(text, "{cmd} \"{}\"", root.join(tail).display()).unwrap();
                    continue;
                }
            }
        }
        writeln!(text, "{line}").unwrap();
    }
    text
}
