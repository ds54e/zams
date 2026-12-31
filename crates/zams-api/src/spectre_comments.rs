use std::borrow::Cow;

/// Strip Spectre comments on a physical line. Both readers keep the
/// opening line of a block comment separately for each included file.
pub fn spectre_line<'a>(raw: &'a str, block: &mut Option<usize>, line: usize) -> Cow<'a, str> {
    let mut text = raw.trim();
    let mut joined = String::new();
    loop {
        if block.is_some() {
            let Some((_, tail)) = text.split_once("*/") else {
                text = "";
                break;
            };
            *block = None;
            text = tail.trim_start();
        }
        let mut quote = None;
        let mut chars = text.char_indices();
        while let Some((i, c)) = chars.next() {
            if quote.is_some() && c == '\\' {
                chars.next();
            } else if quote == Some(c) {
                quote = None;
            } else if quote.is_none() {
                if matches!(c, '"' | '\'') {
                    quote = Some(c);
                } else if text[i..].starts_with("//") {
                    text = text[..i].trim_end();
                    break;
                } else if text[i..].starts_with("/*") {
                    *block = Some(line);
                    let prefix = text[..i].trim_end();
                    if !prefix.is_empty() {
                        if !joined.is_empty() {
                            joined.push(' ');
                        }
                        joined.push_str(prefix);
                    }
                    text = &text[i + 2..];
                    break;
                }
            }
        }
        if block.is_none() {
            break;
        }
    }
    if joined.is_empty() {
        Cow::Borrowed(text)
    } else {
        if !text.is_empty() {
            joined.push(' ');
            joined.push_str(text);
        }
        Cow::Owned(joined)
    }
}
