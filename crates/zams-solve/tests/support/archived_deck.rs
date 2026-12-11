use crate::osdi_dir::osdi_dir;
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
            if (cmd.eq_ignore_ascii_case(".include") || cmd.eq_ignore_ascii_case("pre_osdi"))
                && Path::new(arg).is_absolute()
            {
                if let Some((_, tail)) = arg.split_once("/third_party/osdi/") {
                    writeln!(text, "{cmd} \"{}\"", root.join(tail).display()).unwrap();
                    continue;
                }
            }
        }
        writeln!(text, "{line}").unwrap();
    }
    text
}
