//! Spectre `amsd` subset. Statements end at a newline or semicolon.
//!
//! ```text
//! amsd {
//!   config inst=top.Xadc view=svrnm
//!   ie vsup=auto rhi=80
//!   ie scope=top.Xadc vsup=1.2
//! }
//! ```
use crate::{
    front::views::{self, Config, Overrides},
    Result,
};
use std::collections::BTreeMap;
use zams_cli::cosim_config::{reader::Json, Supply};
use zams_vams::{Token, TokenKind};

pub(super) fn starts_block(text: &str) -> bool {
    text.strip_prefix("amsd")
        .is_some_and(|rest| rest.trim_start().starts_with('{'))
}

pub(super) fn read_block<'a>(
    first: &str,
    lines: &mut impl Iterator<Item = &'a str>,
) -> Result<String> {
    let mut block = first.to_owned();
    // Only a brace outside a comment or a quoted operand closes the block.
    let mut check_close = first.contains('}');
    loop {
        if check_close {
            match zams_vams::tokenize(&block) {
                Ok(tokens) if tokens.iter().any(|t| t.kind == TokenKind::RBrace) => {
                    return Ok(block);
                }
                Err(errors) if errors.iter().any(|e| e.code != "VAMS-LEX001") => {
                    return Err(errors[0].to_string().into());
                }
                _ => {}
            }
        }
        let line = lines.next().ok_or("unterminated amsd block")?;
        block.push('\n');
        block.push_str(line);
        check_close = line.contains('}');
    }
}

impl Overrides {
    fn field(&mut self, key: &str, value: &str) -> Result<()> {
        if key == "vsup" {
            self.vsup = Some(if value == "auto" {
                Supply::Auto
            } else {
                let v = super::number(value)?;
                if v <= 0. {
                    return Err("vsup requires auto or a positive voltage".into());
                }
                Supply::Volts(v)
            });
        } else {
            // Reuse the connect map's units, policy and range checks.
            let scalar = if key == "x_policy" {
                zams_cli::quote_json(value)
            } else {
                super::number(value)?.to_string()
            };
            self.params
                .field(key, &mut Json::new(&scalar, "amsd IE card"))?;
        }
        Ok(())
    }
}

pub(crate) fn parse(mut config: Config, src: &str, tokens: &[Token]) -> Result<Config> {
    let [keyword, body @ .., eof] = tokens else {
        return Err("expected amsd { ... }".into());
    };
    if !matches!(&keyword.kind, TokenKind::Ident(s) if s == "amsd") {
        return Err(format!("{}: expected amsd {{ ... }}", keyword.span).into());
    }
    let [open, body @ ..] = body else {
        return Err(format!("amsd {}: expected '{{' after amsd", eof.span).into());
    };
    if open.kind != TokenKind::LBrace {
        return Err(format!("amsd {}: expected '{{' after amsd", open.span).into());
    }
    let Some(end) = body
        .iter()
        .position(|t| matches!(t.kind, TokenKind::LBrace | TokenKind::RBrace))
    else {
        return Err(format!("amsd {}: unterminated amsd block, expected '}}'", eof.span).into());
    };
    if body[end].kind == TokenKind::LBrace {
        return Err(format!(
            "amsd {}: nested amsd blocks are unsupported",
            body[end].span
        )
        .into());
    }
    let rest = &body[..end];
    let trailing = &body[end + 1..];
    let trailing = match trailing {
        [semi, tail @ ..] if semi.kind == TokenKind::Semi => tail,
        _ => trailing,
    };
    if let Some(extra) = trailing.first() {
        return Err(format!("amsd {}: unexpected text after amsd block", extra.span).into());
    }
    let mut cards = BTreeMap::new();
    for line in rest.chunk_by(|a, b| a.span.line == b.span.line) {
        for statement in line.split(|t| t.kind == TokenKind::Semi) {
            if let Some(first) = statement.first() {
                parse_statement(src, statement, &mut config, &mut cards)
                    .map_err(|e| format!("amsd {}: {e}", first.span))?;
            }
        }
    }
    views::resolve(config, cards)
}

fn parse_statement(
    src: &str,
    statement: &[Token],
    config: &mut Config,
    cards: &mut BTreeMap<String, Overrides>,
) -> Result<()> {
    let raw = |t: &Token| &src[t.span.start..t.span.end];
    let kind = raw(&statement[0]);
    if !matches!(kind, "config" | "ie") {
        return Err(format!("unsupported amsd statement {kind}, expected config or ie").into());
    }
    let mut rest = &statement[1..];
    let mut fields = BTreeMap::new();
    while !rest.is_empty() {
        let [key, eq, value, tail @ ..] = rest else {
            return Err(format!("expected key=value for {} in {kind}", raw(&rest[0])).into());
        };
        if eq.kind != TokenKind::Eq {
            return Err(format!("expected '=' after {}", raw(key)).into());
        }
        let key = match raw(key) {
            "scope" | "inst" | "instance" => "inst",
            "use" if kind == "config" => "view",
            key => key,
        };
        rest = tail;
        // Dotted paths and scalars such as .8V or 1kOhm span several
        // Verilog tokens. Preserve the spelling for Spectre unit parsing.
        let mut end = value.span.end;
        while let [part, tail @ ..] = rest {
            if part.span.start != end {
                break;
            }
            end = part.span.end;
            rest = tail;
        }
        let text = match &value.kind {
            TokenKind::StringLit(s) if end == value.span.end => s.as_str(),
            _ => &src[value.span.start..end],
        };
        if fields.insert(key, text).is_some() {
            return Err(format!("duplicate {key}").into());
        }
    }
    let scope = fields.remove("inst");
    match kind {
        "config" => {
            let path = scope.ok_or("config requires inst")?;
            let view = fields
                .remove("view")
                .ok_or_else(|| format!("config requires view for {path}"))?;
            if let Some(fallback) = fields.remove("fallback") {
                config.set_fallback(path, fallback)?;
            }
            if let Some(key) = fields.keys().next() {
                return Err(format!(
                    "unknown config field {key} for {path}, expected inst, view or fallback"
                )
                .into());
            }
            views::bind(config, path.to_owned(), view)
        }
        "ie" => {
            let path = scope.unwrap_or("*");
            if path != "*" {
                views::instance_path(path)?;
            }
            if fields.is_empty() {
                return Err("expected IE parameters".into());
            }
            let mut card = Overrides::default();
            for (key, value) in fields {
                card.field(key, value)
                    .map_err(|e| format!("IE card {path} {key}: {e}"))?;
            }
            if cards.insert(path.to_owned(), card).is_some() {
                return Err(format!("duplicate IE card {path}").into());
            }
            Ok(())
        }
        _ => unreachable!(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use views::View;
    use zams_cli::cosim_config::{Config, View as NativeView};

    #[test]
    fn commented_braces_and_statements_leave_the_next_deck_line_intact() -> Result<()> {
        let mut lines = [
            "  /* }; config inst=X1 view=spice;",
            "     { */ config instance=X1 use=rtl; // }",
            "  ie scope=X1 rhi=1k",
            "};",
            "X1 (a) amp",
        ]
        .into_iter();
        let block = read_block("amsd { // }", &mut lines)?;
        let cfg = views::parse(&block)?;
        assert_eq!(cfg.view_for("X1"), View::Rtl);
        assert_eq!(cfg.ie_for("X1").params.model.rhi, 1000.);
        assert_eq!(lines.next(), Some("X1 (a) amp"));
        Ok(())
    }

    #[test]
    fn embedded_relative_binding_cannot_replace_an_ieee_instance_rule() -> Result<()> {
        for action in ["use rtl", "liblist rtl spice"] {
            let cfg = views::parse(&format!(
                "config c; design work.Chip; instance Chip.X1.u {action}; endconfig"
            ))?;
            let err = cfg
                .with_embedded("amsd {\n  config inst=X1.u view=osdi\n}")
                .unwrap_err()
                .to_string();
            assert!(
                err.contains(r#"amsd 2:3: duplicate view for "X1.u""#),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn quoted_delimiters_do_not_end_the_block_or_statement() -> Result<()> {
        let mut lines = [
            r#"  config inst=t.x view=rtl fallback="}; //""#,
            "};",
            "simulator lang=spice",
        ]
        .into_iter();
        let block = read_block("amsd {", &mut lines)?;
        assert_eq!(lines.next(), Some("simulator lang=spice"));
        let err = views::parse(&block).unwrap_err().to_string();
        assert!(
            err.contains(r#"expected fallback=spice, got "}; //""#),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn malformed_fields_report_the_failing_statement_after_a_semicolon() {
        for (statement, reason) in [
            ("config instance=t.x scope=t.y view=rtl", "duplicate inst"),
            ("config inst=t.x use=rtl view=rtl", "duplicate view"),
            ("config inst t.x view=rtl", "expected '=' after inst"),
            ("config inst=t.x view=", "expected key=value"),
            ("ie scope=t.x", "expected IE parameters"),
            ("ie inst=t.x vsup=0", "IE card t.x vsup:"),
        ] {
            let src = format!("amsd {{\r\n  ie vsup=auto; {statement}\r\n}};");
            let err = views::parse(&src).unwrap_err().to_string();
            assert!(
                err.contains(&format!("amsd 2:17: {reason}")),
                "{src}: {err}"
            );
        }
    }

    #[test]
    fn malformed_blocks_and_bindings_name_the_problem() {
        for (src, expected) in [
            ("amsd config", "amsd 1:6: expected '{'"),
            ("amsd {\n", "amsd 2:1: unterminated amsd block"),
            ("amsd { { } }", "amsd 1:8: nested"),
            ("amsd {}; junk", "amsd 1:10: unexpected text"),
            ("amsd { typo x }", "unsupported amsd statement typo"),
            (
                "amsd { config inst=X1 view= }",
                "expected key=value for view",
            ),
            ("amsd { config inst=X1 }", "config requires view for X1"),
            (
                "amsd { config inst=X1 view=rtl foo=1 }",
                "unknown config field foo for X1",
            ),
        ] {
            let err = views::parse(src).unwrap_err().to_string();
            assert!(err.contains(expected), "{src}: {err}");
        }
    }

    #[test]
    fn detect_standalone_formats() -> Result<()> {
        for src in [
            r#"{"views":{"t.u":"rtl"}}"#,
            "amsd { config inst=t.u view=rtl }",
            "config c; design t; instance t.u use rtl; endconfig",
            "/* config */ amsd { config inst=t.u view=rtl }",
            "// amsd\nconfig c; design t; instance t.u use rtl; endconfig",
        ] {
            assert_eq!(views::parse(src)?.view_for("t.u"), View::Rtl);
        }
        Ok(())
    }

    #[test]
    fn equivalent_view_formats() -> Result<()> {
        let native =
            Config::parse(r#"{"views":{"t.A":"spice","t.a":"osdi","t.b.c":"svrnm","t.b":"rtl"}}"#)?;
        let spectre = views::parse(
            r#"amsd {
            config inst=t.A view=spice; config view=osdi inst="t.a"
            config inst=t.b.c use=svrnm // nested
            config inst=t.b view=rtl
        };"#,
        )?;
        let ieee = views::parse(
            "config c; design work.t;
            instance t.A use spice; instance t.a use osdi;
            instance t.b.c use lib.svrnm; instance t.b use rtl; endconfig",
        )?;
        for cfg in [spectre, ieee] {
            assert_eq!(cfg.views.len(), native.views.len());
            for (path, view) in &native.views {
                let expected = match view {
                    NativeView::Spice => View::Spice,
                    NativeView::Osdi => View::Osdi,
                    NativeView::SvRnm => View::SvRnm,
                    NativeView::Rtl => View::Rtl,
                };
                assert_eq!(cfg.views[path], expected);
            }
            assert_eq!(cfg.view_for("t.b.other"), View::Spice);
        }
        Ok(())
    }

    #[test]
    fn embedded_block_keeps_native_cards_and_instance_case() -> Result<()> {
        use std::path::Path;
        let mut cards = crate::cards::Cards::default();
        let src = r#"simulator lang=spectre
subckt cell (p)
R (p 0) resistor r=1k
ends cell
Xa (a) cell
amsd {
  /* } */
  config inst=top.Xa view=rtl
  ie vsup=.8V rhi=1kOhm
} // next card is outside the block
V (a 0) vsource dc=1
"#;
        assert!(crate::spectre::Template::read(
            src,
            Path::new("top.scs"),
            Path::new("."),
            &mut cards
        )?);
        let config = cards.cosim_config.as_ref().unwrap();
        assert_eq!(config.view_for("top.Xa"), View::Rtl);
        assert_eq!(config.view_for("top.xa"), View::Spice);
        assert_eq!(config.default_ie.vsup, Supply::Volts(0.8));
        assert_eq!(config.default_ie.params.model.rhi, 1000.);
        assert_eq!(cards.spectre.len(), 1);
        // A plain analog run must never simulate the original subcircuit
        // in place of the selected RTL instance.
        let error = crate::front::Template::new(&cards, 0).err().unwrap();
        assert!(error.to_string().contains("top.Xa"));
        Ok(())
    }

    #[test]
    fn malformed_embedded_blocks_report_the_deck_origin() {
        use std::path::Path;
        for body in [
            "amsd { config inst=t.x view=bogus }",
            "amsd { config inst=t.x view=spice",
            "amsd {}\namsd {}",
            "subckt cell (p)\namsd {}\nends cell",
        ] {
            let src = format!("simulator lang=spectre\n{body}");
            let err = crate::spectre::Template::read(
                &src,
                Path::new("top.scs"),
                Path::new("."),
                &mut Default::default(),
            )
            .unwrap_err();
            assert!(err.to_string().contains("top.scs:"), "{body}: {err}");
        }
    }

    #[test]
    fn scoped_ie_matches_native() -> Result<()> {
        let cfg = views::parse(
            "amsd { ie inst=t.a vsup=auto trise_ps=3 low_ratio=0.7;
            ie scope=* vsup=1.8 rhi=1k tr_ps=5 high_ratio=0.9 x_policy=x }",
        )?;
        let native = Config::parse(
            r#"{"ie_cards":{"*":{"vsup":1.8,"rhi":1000,"tr_ps":5,"high_ratio":0.9,"x_policy":"x"},"t.a":{"vsup":"auto","trise_ps":3,"low_ratio":0.7}}}"#,
        )?;
        assert_eq!(cfg.ie_cards, native.ie_cards);
        assert_eq!(cfg.default_ie, native.default_ie);
        Ok(())
    }

    #[test]
    fn reject_invalid_bindings_and_cards() {
        for body in [
            "config inst=t.a view=bad",
            "config inst=t.a view=RTL",
            r#"config inst="t.a"view=rtl"#,
            "config scope=t.a inst=t.a view=osdi",
            "config inst=t..a view=rtl",
            "config inst=* view=rtl",
            "config inst=t.a",
            "config view=rtl",
            "config inst=t.a view=rtl; config inst=t.a view=rtl",
            "config inst=t.a view=rtl use=spice",
            "config inst=t.a view=rtl typo=x",
            "ie vsup=0",
            "ie vsup=1e999",
            "ie rlo=-1",
            "ie scope=t..x vsup=1",
            "ie x_policy=invalid",
            "ie vsup=1.2 vsup=auto",
            "ie vsup=auto; ie inst=* rhi=10",
            "ie low_ratio=0.9 high_ratio=0.1",
            "ie scope=t.a typo=1",
            "unknown",
        ] {
            assert!(
                views::parse(&format!("amsd {{ {body} }}")).is_err(),
                "{body}"
            );
        }
        for src in ["amsd {", "amsd {} extra", "amsd { /* }", ""] {
            assert!(views::parse(src).is_err());
        }
        let err = views::parse("config c; design t; instance t.a use lib.unknown; endconfig")
            .unwrap_err();
        assert!(err.to_string().contains("t.a"));
    }
}
