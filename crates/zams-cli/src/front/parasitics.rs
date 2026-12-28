//! Borrowed DSPF, SPICE and SPEF records in source order. Names retain their
//! escapes until the consumer knows the hierarchy and bus delimiters. Units,
//! map expansion and ambiguous packed numeric SPEF rows belong to the reader.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    DNet,
    Conn,
    Cap,
    Res,
    End,
    Port,
    Pin,
    Node,
    Coordinates,
    Net,
    DspfPort,
    DspfPin,
    Subnode,
    Resistor,
    Capacitor,
    Data,
    Other,
}

#[derive(Debug, PartialEq)]
pub(crate) struct Card<'a> {
    pub kind: Kind,
    pub line: usize,
    /// Keyword, instance name or first data field (usually a row index).
    pub head: &'a str,
    /// Original operands, including the spelling of any coordinates.
    pub fields: Vec<&'a str>,
    pub xy: Option<[f64; 2]>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Format {
    Detect,
    Dspf,
    Spef,
}

pub(crate) struct Lexer<'a> {
    rest: &'a str,
    line: usize,
    format: Format,
}

impl Kind {
    fn keyword(head: &str) -> Self {
        use Kind::*;
        [
            ("*D_NET", DNet),
            ("*CONN", Conn),
            ("*CAP", Cap),
            ("*RES", Res),
            ("*END", End),
            ("*P", Port),
            ("*I", Pin),
            ("*N", Node),
            ("*C", Coordinates),
            ("*|NET", Net),
            ("*|P", DspfPort),
            ("*|I", DspfPin),
            ("*|S", Subnode),
        ]
        .into_iter()
        .find(|(tag, _)| head.eq_ignore_ascii_case(tag))
        .map_or(Other, |(_, kind)| kind)
    }

    fn operands(self) -> usize {
        use Kind::*;
        match self {
            DNet | Port | Pin => 2,
            Net | DspfPort | Subnode | Node => 1,
            DspfPin | Resistor | Capacitor => 3,
            _ => 0,
        }
    }
}

fn point(fields: &[&str]) -> Result<[f64; 2], &'static str> {
    let error = "expected two finite coordinates";
    let (x, y) = match fields {
        [pair] => pair
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .and_then(|s| s.split_once(','))
            .ok_or(error)?,
        [x, y] => (*x, *y),
        _ => return Err(error),
    };
    let number = |s: &str| {
        s.trim()
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .ok_or(error)
    };
    Ok([number(x)?, number(y)?])
}

impl Card<'_> {
    fn check(&mut self) -> Result<(), &'static str> {
        use Kind::*;
        let n = self.fields.len();
        if n < self.kind.operands()
            || matches!(self.kind, Resistor | Capacitor) && self.fields.last() == Some(&"=")
        {
            return Err("missing operand");
        }
        // DSPF has an optional bare X Y after node, [instance terminal],
        // [direction load]. SPEF also permits a separate *C attribute.
        let at = match self.kind {
            Coordinates => Some(0),
            DspfPort if n > 3 => Some(3),
            DspfPin if n > 5 => Some(5),
            Subnode if n > 1 => Some(1),
            Cap if n > 0 => Some(0),
            Data | Resistor | Capacitor
                if self
                    .fields
                    .last()
                    .is_some_and(|s| s.starts_with('(') && s.contains(',')) =>
            {
                Some(n - 1)
            }
            _ => None,
        };
        if let Some(i) = at {
            self.xy = Some(point(&self.fields[i..])?);
        }
        Ok(())
    }
}

impl<'a> Lexer<'a> {
    pub(crate) fn new(text: &'a str) -> Self {
        Self {
            rest: text,
            line: 1,
            format: Format::Detect,
        }
    }

    fn advance(&mut self, n: usize) {
        let (prefix, rest) = self.rest.split_at(n);
        self.line += prefix.bytes().filter(|&b| b == b'\n').count();
        self.rest = rest;
    }

    fn skip_line(&mut self) {
        self.advance(self.rest.find('\n').unwrap_or(self.rest.len()));
    }

    fn gap(&mut self) -> Result<bool, String> {
        let start = self.line;
        loop {
            self.advance(self.rest.len() - self.rest.trim_start().len());
            if let Some(body) = self.rest.strip_prefix("/*") {
                let end = body
                    .find("*/")
                    .ok_or_else(|| format!("line {}: unterminated block comment", self.line))?;
                self.advance(end + 4);
            } else if self.rest.starts_with("//")
                || (self.format != Format::Spef && self.rest.starts_with([';', '$']))
            {
                self.skip_line();
            } else {
                return Ok(start != self.line);
            }
        }
    }

    // A mapped component in X/*12:A starts with the same bytes as a
    // comment. A closing marker before another slash takes precedence.
    fn mapped(tail: &str) -> bool {
        let suffix = tail.trim_start_matches(|c: char| c.is_ascii_digit());
        suffix.len() < tail.len()
            && !suffix
                .split_once('/')
                .is_some_and(|(s, _)| s.ends_with('*'))
    }

    fn word(&mut self, kind: Kind, index: usize) -> Result<&'a str, String> {
        use Kind::*;
        let rc = matches!(kind, Resistor | Capacitor);
        let pin = matches!(kind, DspfPort | DspfPin | Subnode);
        let name = (rc && index < 2) || pin || (kind == Net && index == 0) || kind == Other;
        let mut chars = self.rest.char_indices();
        let mut group = Vec::new();
        let mut end = self.rest.len();
        while let Some((i, c)) = chars.next() {
            let tail = chars.as_str();
            match c {
                '\0' => return Err(format!("line {}: invalid NUL", self.line)),
                '\\' => {
                    if chars
                        .next()
                        .is_none_or(|(_, c)| matches!(c, '\n' | '\r' | '\0'))
                    {
                        return Err(format!("line {}: dangling escape", self.line));
                    }
                }
                _ if group.last() == Some(&c) => {
                    group.pop();
                }
                _ if matches!(group.last(), Some('"' | '\'')) => {}
                '"' | '\'' => group.push(c),
                '(' => group.push(')'),
                '{' => group.push('}'),
                ')' if pin && group.is_empty() && i > 0 => {
                    end = i;
                    break;
                }
                ')' | '}' => return Err(format!("line {}: unexpected {c}", self.line)),
                _ if !group.is_empty() => {}
                '/' if (tail.starts_with('/') && (!name || self.format == Format::Spef))
                    || tail
                        .strip_prefix('*')
                        .is_some_and(|s| !(self.format == Format::Spef && Self::mapped(s))) =>
                {
                    end = i;
                    break;
                }
                '=' if rc => {
                    end = if i == 0 { 1 } else { i };
                    break;
                }
                _ if c.is_whitespace()
                    || (self.format != Format::Spef && (c == ';' || (c == '$' && !name))) =>
                {
                    end = i;
                    break;
                }
                _ => {}
            }
        }
        if !group.is_empty() {
            return Err(format!("line {}: unterminated quote or group", self.line));
        }
        let word = &self.rest[..end];
        self.advance(end);
        Ok(word)
    }

    // Before the first record, accept a section as well as a full SPEF
    // signature. Once a DSPF card is seen, *CAP is just a SPICE comment.
    fn start(&mut self) -> Result<bool, String> {
        loop {
            self.gap()?;
            if self.rest.is_empty() {
                return Ok(false);
            }
            if self.format == Format::Spef {
                return Ok(true);
            }
            if !self.rest.starts_with('*') || self.rest.starts_with("*|") {
                self.format = Format::Dspf;
                return Ok(true);
            }
            if self.format == Format::Detect {
                let tag = self
                    .rest
                    .split(|c: char| c.is_whitespace() || c == '/')
                    .next()
                    .unwrap();
                if matches!(
                    Kind::keyword(tag),
                    Kind::DNet | Kind::Conn | Kind::Cap | Kind::Res
                ) || ["*SPEF", "*NAME_MAP", "*PORTS", "*C_UNIT", "*R_UNIT"]
                    .iter()
                    .any(|k| tag.eq_ignore_ascii_case(k))
                {
                    self.format = Format::Spef;
                    return Ok(true);
                }
            }
            self.skip_line();
        }
    }

    fn card(&mut self) -> Result<Option<Card<'a>>, String> {
        use Kind::*;
        if !self.start()? {
            return Ok(None);
        }
        let line = self.line;
        let head = if self.rest.starts_with("*|") {
            let n = self
                .rest
                .find(|c: char| c.is_whitespace() || c == '(' || c == '/')
                .unwrap_or(self.rest.len());
            let tag = &self.rest[..n];
            if tag.contains('\0') {
                return Err(format!("line {line}: invalid NUL"));
            }
            self.advance(n);
            tag
        } else {
            self.word(Other, 0)?
        };
        let kind = if head.starts_with('*') {
            Kind::keyword(head)
        } else if self.format == Format::Spef {
            Data
        } else if head.starts_with(['R', 'r']) {
            Resistor
        } else if head.starts_with(['C', 'c']) {
            Capacitor
        } else {
            Other
        };
        let fields = self.fields(line, head, kind)?;
        let mut card = Card {
            kind,
            line,
            head,
            fields,
            xy: None,
        };
        card.check()
            .map_err(|why| format!("line {line}: {head}: {why}"))?;
        Ok(Some(card))
    }

    fn fields(&mut self, line: usize, head: &str, kind: Kind) -> Result<Vec<&'a str>, String> {
        use Kind::*;
        let mut fields: Vec<&str> = Vec::new();
        let mut wrapped = false;
        loop {
            let newline = self.gap()?;
            if self.rest.is_empty() {
                break;
            }
            if self.format == Format::Spef {
                // A reference such as *42 is an operand, even at column one.
                if self.rest.starts_with('*')
                    && !self.rest.as_bytes().get(1).is_some_and(u8::is_ascii_digit)
                {
                    break;
                }
                let complete = match kind {
                    Coordinates => {
                        fields.len() >= 2 || fields.first().is_some_and(|s| s.starts_with('('))
                    }
                    _ => fields.len() >= kind.operands(),
                };
                if (newline && complete)
                    || matches!(kind, Conn | Res | End)
                    || (kind == Cap && !self.rest.starts_with('('))
                {
                    break;
                }
            } else if wrapped {
                if self.rest.starts_with(')') {
                    self.advance(1);
                    wrapped = false;
                    break;
                }
            } else if newline {
                if !matches!(kind, Resistor | Capacitor) || !self.rest.starts_with('+') {
                    break;
                }
                self.advance(1);
                continue;
            } else if fields.is_empty()
                && matches!(kind, DspfPort | DspfPin | Subnode)
                && self.rest.starts_with('(')
            {
                self.advance(1);
                wrapped = true;
                continue;
            }
            fields.push(self.word(kind, fields.len())?);
        }
        if wrapped {
            return Err(format!("line {line}: unterminated {head}"));
        }
        Ok(fields)
    }
}

impl<'a> Iterator for Lexer<'a> {
    type Item = Result<Card<'a>, String>;

    fn next(&mut self) -> Option<Self::Item> {
        self.card().inspect_err(|_| self.rest = "").transpose()
    }
}

#[cfg(test)]
mod tests {
    use super::{Kind::*, *};

    fn lex(text: &str) -> Vec<Card<'_>> {
        Lexer::new(text).collect::<Result<_, _>>().unwrap()
    }

    #[test]
    fn equivalent_extractions_keep_the_same_nets_pins_and_endpoints() {
        let dspf = lex(include_str!(
            "../../../../tests/fixtures/issues/1326/flat.dspf"
        ));
        let spef = lex(include_str!(
            "../../../../tests/fixtures/issues/1326/flat.spef"
        ));
        for (a, b, count) in [(Net, DNet, 2), (DspfPin, Pin, 1), (Resistor, Data, 3)] {
            let left: Vec<_> = dspf
                .iter()
                .filter(|c| c.kind == a)
                .map(|c| &c.fields[..count])
                .collect();
            let right: Vec<_> = spef
                .iter()
                .filter(|c| c.kind == b)
                .map(|c| &c.fields[..count])
                .collect();
            assert_eq!(left.len(), 4);
            assert_eq!(left, right);
        }
    }

    #[test]
    fn cap_points_keep_precision_and_do_not_leak_into_following_rows() {
        let input = "*D_net n 0 *Cap (-8.125000000000002, +3e-8)\n\
                     1 n 1e-12 (0,0)\n2 n m 2e-12\n*RES\n1 n m 2.5\n*END";
        let cards = lex(input);
        assert_eq!(cards[1].xy, Some([-8.125000000000002, 3e-8]));
        assert_eq!(cards[1].fields, ["(-8.125000000000002, +3e-8)"]);
        assert_eq!(cards[2].xy, Some([0., 0.]));
        assert!(cards[3..].iter().all(|c| c.xy.is_none()));
    }

    #[test]
    fn spef_headers_connections_and_packed_sections_keep_source_order() {
        let input = r#"/* header
        */ *spef "IEEE 1481-1998"
*D_NET
*12 0.1:0.2:0.3 *CONN *P In I *C -0.0 1.25e2
*I *42:A O *N a\:2 *C
-3.5 9 *CAP
1 a\:2 0.25 (10.5, -2)
2 *12 *34:B .5
*RES 1 *12 *42:A 1:2:3 *END"#;
        let cards = lex(input);
        assert_eq!(cards, lex(input));
        assert_eq!(
            cards.iter().map(|t| (t.kind, t.line)).collect::<Vec<_>>(),
            [
                (Other, 2),
                (DNet, 3),
                (Conn, 4),
                (Port, 4),
                (Coordinates, 4),
                (Pin, 5),
                (Node, 5),
                (Coordinates, 5),
                (Cap, 6),
                (Data, 7),
                (Data, 8),
                (Res, 9),
                (Data, 9),
                (End, 9)
            ]
        );
        assert_eq!(cards[1].fields, ["*12", "0.1:0.2:0.3"]);
        assert_eq!(cards[3].fields, ["In", "I"]);
        assert_eq!(cards[4].xy.unwrap()[0].to_bits(), (-0.0f64).to_bits());
        assert_eq!(cards[4].fields, ["-0.0", "1.25e2"]);
        assert_eq!(cards[5].fields, ["*42:A", "O"]);
        assert_eq!(cards[6].fields, [r"a\:2"]);
        assert_eq!(cards[7].xy, Some([-3.5, 9.]));
        assert_eq!(cards[9].xy, Some([10.5, -2.]));
        assert_eq!(cards[9].head, "1");
        assert_eq!(cards[10].fields, ["*12", "*34:B", ".5"]);
        assert_eq!(cards[10].xy, None);
        assert_eq!(cards[12].fields, ["*12", "*42:A", "1:2:3"]);
    }

    #[test]
    fn spef_quotes_escapes_maps_and_comments_are_distinct() {
        let cards = lex(r#"*SPEF "first // \"name\"
second /* part */"
*NAME_MAP *1 Xtop
*2 Xµ
*D_NET dq\[1\] 0 /* *CAP */ *CONN
*I *1/*2:p I // *C 1 1
*RES
1/*12 scale*/dq\[1\] *1/*2:p/*x*/5
2 X\/Y\ Z \*END 2 *END"#);
        assert_eq!(
            cards[0].fields,
            ["\"first // \\\"name\\\"\nsecond /* part */\""]
        );
        let pin = cards.iter().find(|t| t.kind == Pin).unwrap();
        assert_eq!(pin.fields, ["*1/*2:p", "I"]);
        let rows: Vec<_> = cards.iter().filter(|t| t.kind == Data).collect();
        assert_eq!(rows[0].fields, [r"dq\[1\]", "*1/*2:p", "5"]);
        assert_eq!(rows[1].fields, [r"X\/Y\ Z", r"\*END", "2"]);
        assert_eq!(rows[1].line, 9);
        assert_eq!(cards.last().unwrap().kind, End);
    }

    #[test]
    fn dspf_name_and_point_survive_parentheses_and_escaped_delimiters() {
        let cards = lex(r"* comment /* ignored
*|NET top\/bus(1) 3.2f
*|p(bus(1) B 0 -7.25 +5) // ignored
*|I (a\ b:p a\ b p I 0 1.23e2 -4)
*|S (tap\)2 (0.125, 9))
*|I (tap M1 D B 0)
*|P (out O 0)");
        assert_eq!(cards[0].kind, Net);
        assert_eq!(cards[0].fields, [r"top\/bus(1)", "3.2f"]);
        assert_eq!(cards[1].kind, DspfPort);
        assert_eq!(cards[1].fields[0], "bus(1)");
        assert_eq!(cards[1].xy, Some([-7.25, 5.]));
        assert_eq!(cards[2].kind, DspfPin);
        assert_eq!(cards[2].fields[..3], [r"a\ b:p", r"a\ b", "p"]);
        assert_eq!(cards[2].xy, Some([123., -4.]));
        assert_eq!(cards[3].kind, Subnode);
        assert_eq!(cards[3].fields, [r"tap\)2", "(0.125, 9)"]);
        assert_eq!(cards[3].xy, Some([0.125, 9.]));
        assert_eq!(cards[4].xy, None);
        assert_eq!(cards[5].xy, None);
    }

    #[test]
    fn rc_cards_keep_values_groups_and_continuation_origins() {
        let input = "\r\n* block\r\nr1 top//tap bus\\;A\r\n+ R=1.5k$comment\r\n\
                     Cc a\\$1 0 C = {2 * c0} ; trailing\r\nR2 d 0 4//tail";
        let cards = lex(input);
        assert_eq!(cards.len(), 3);
        assert_eq!(
            (cards[0].kind, cards[0].head, cards[0].line),
            (Resistor, "r1", 3)
        );
        assert_eq!(cards[0].fields, ["top//tap", r"bus\;A", "R", "=", "1.5k"]);
        assert_eq!((cards[1].kind, cards[1].line), (Capacitor, 5));
        assert_eq!(cards[1].fields, [r"a\$1", "0", "C", "=", "{2 * c0}"]);
        assert_eq!(cards[2].fields, ["d", "0", "4"]);
        assert!(lex(" \n* spice\n; tail\n$ DSPF\n// line\n/* block */").is_empty());
    }

    #[test]
    fn dspf_section_comments_do_not_change_the_format() {
        let cards = lex("*|DSPF 1.3\n*CAP section /*\nC1 n 0 1p\n\
                         *RES section\nR1 a b 10\n*|S (tap /* ) */ -2 4)// end");
        assert_eq!(cards.len(), 4);
        assert_eq!(cards[1].kind, Capacitor);
        assert_eq!(cards[2].kind, Resistor);
        assert_eq!(cards[3].xy, Some([-2., 4.]));
    }

    #[test]
    fn malformed_records_stop_at_the_opening_line() {
        for (bad, why) in [
            ("*D_NET n *CONN", "missing operand"),
            ("*|NET", "missing operand"),
            ("*|I (pin inst)", "missing operand"),
            ("*|P ()", "missing operand"),
            ("*|S (n 1)", "coordinates"),
            ("*|S (n inf 2)", "coordinates"),
            ("*|P (a B 0 1 2", "unterminated"),
            ("*CONN *P a I *C 1 *END", "coordinates"),
            ("*CONN *N x *C 1 NaN", "coordinates"),
            ("*CAP (1, 2, 3)", "coordinates"),
            ("R1 a b", "missing operand"),
            ("R1 a b R=", "missing operand"),
            ("C1 n", "missing operand"),
            ("*|I (a b c B 0 1 1e400)", "coordinates"),
            ("R1 a b {2*k", "unterminated"),
            ("C1 n 0 1p\\", "escape"),
            ("*SPEF \"bad\nname", "unterminated"),
            ("/* never\nclosed", "block comment"),
            ("R1 n\0 0 1", "NUL"),
        ] {
            let input = format!("// preface\n\n{bad}");
            let mut lexer = Lexer::new(&input);
            let error = lexer
                .find_map(Result::err)
                .unwrap_or_else(|| panic!("accepted {bad}"));
            assert!(
                error.starts_with("line 3:") && error.contains(why),
                "{bad}: {error}"
            );
            assert!(lexer.next().is_none());
        }
    }
}
