//! Veryl source spans for the constructs the RTL adapter needs to inspect.
//! Leave expressions intact for Veryl. In particular a quote can introduce
//! a clock domain, and the contents of an embed are a different language.

#[derive(Clone, Copy)]
pub(super) struct Token<'a> {
    pub text: &'a str,
    pub start: usize,
}

impl<'a> Token<'a> {
    pub fn end(self) -> usize {
        self.start + self.text.len()
    }

    pub fn name(self) -> &'a str {
        self.text.strip_prefix("r#").unwrap_or(self.text)
    }

    pub fn identifier(self) -> bool {
        self.text
            .starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
    }
}

pub(super) fn tokens(text: &str) -> Vec<Token<'_>> {
    let mut result = Vec::new();
    let mut rest = text.trim_start();
    while !rest.is_empty() {
        let start = text.len() - rest.len();
        if rest.starts_with("//") {
            rest = rest.split_once('\n').map_or("", |(_, tail)| tail);
        } else if let Some(comment) = rest.strip_prefix("/*") {
            rest = comment.split_once("*/").map_or("", |(_, tail)| tail);
        } else {
            let len = if rest.starts_with('"') {
                let mut chars = rest.char_indices().skip(1);
                loop {
                    match chars.next() {
                        Some((_, '\\')) => {
                            chars.next();
                        }
                        Some((i, '"')) => break i + 1,
                        None => break rest.len(),
                        _ => {}
                    }
                }
            } else if rest.starts_with("{{{")
                && result.len() >= 5
                && starts(&result[result.len() - 5..], &["embed", "("])
            {
                // Veryl balances nested braces even in foreign text.
                let mut depth = 0;
                rest.bytes()
                    .position(|b| {
                        match b {
                            b'{' => depth += 1,
                            b'}' => depth -= 1,
                            _ => {}
                        }
                        depth == 0
                    })
                    .map_or(rest.len(), |i| i + 1)
            } else if rest.starts_with("::") {
                2
            } else {
                // A clock domain can use a raw identifier, as in 'r#type.
                let word = rest.strip_prefix('\'').unwrap_or(rest);
                let word = word.strip_prefix("r#").unwrap_or(word);
                let tail = word.trim_start_matches(|c: char| {
                    c.is_ascii_alphanumeric() || matches!(c, '_' | '$' | '\'')
                });
                (rest.len() - tail.len()).max(rest.chars().next().unwrap().len_utf8())
            };
            let (word, tail) = rest.split_at(len);
            result.push(Token { text: word, start });
            rest = tail;
        }
        rest = rest.trim_start();
    }
    result
}

pub(super) fn starts(tokens: &[Token], words: &[&str]) -> bool {
    tokens
        .iter()
        .take(words.len())
        .map(|t| t.text)
        .eq(words.iter().copied())
}

// Return the tokens after one balanced group, starting at its opening token.
pub(super) fn after_group<'a, 's>(
    tokens: &'a [Token<'s>],
    open: &str,
    close: &str,
) -> Option<&'a [Token<'s>]> {
    let mut depth = 0;
    for (i, t) in tokens.iter().enumerate() {
        if t.text == open {
            depth += 1;
        } else if t.text == close {
            depth -= 1;
            if depth == 0 {
                return Some(&tokens[i + 1..]);
            }
        }
    }
    None
}

// Skip exactly the attributed description, including any sibling attributes.
pub(super) fn after_test<'a, 's>(mut tokens: &'a [Token<'s>]) -> Option<&'a [Token<'s>]> {
    let mut test = false;
    while starts(tokens, &["#", "["]) {
        test |= tokens.get(2)?.text == "test";
        tokens = after_group(&tokens[1..], "[", "]")?;
    }
    if !test {
        return None;
    }
    while let Some((token, tail)) = tokens.split_first() {
        tokens = match token.text {
            "(" => after_group(tokens, "(", ")")?,
            "{" => return after_group(tokens, "{", "}"),
            ";" => return Some(tail),
            body if body.starts_with("{{{") => return Some(tail),
            _ => tail,
        };
    }
    None
}
