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
use zams_cli::cosim_config::reader::Json;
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
        // The shared reader accepts time in ps, voltage in V, and
        // resistance in Ohm. Preserve its validation and policy semantics.
        let scalar = match key {
            "x_policy" => zams_cli::quote_json(value),
            "vsup" if value == "auto" => zams_cli::quote_json(value),
            _ => {
                let units = match key {
                    "vsup" | "min_span_v" => ("V", 0),
                    "rhi" | "rlo" | "rz" => ("Ohm", 0),
                    "low_ratio" | "high_ratio" => ("", 0),
                    "tr_ps" | "trise_ps" | "tfall_ps" | "tx_ps" | "tx_x_ps" => ("s", -12),
                    _ => return Err(format!("unknown connect field {key:?}").into()),
                };
                super::number_in(value, Some(units))?.to_string()
            }
        };
        self.native_field(key, &mut Json::new(&scalar, "amsd IE card"))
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
    for line in rest.chunk_by(|a, b| a.span.line == b.span.line) {
        for statement in line.split(|t| t.kind == TokenKind::Semi) {
            if let Some(first) = statement.first() {
                parse_statement(src, statement, &mut config, None)
                    .map_err(|e| format!("amsd {}: {e}", first.span))?;
            }
        }
    }
    views::resolve(config)
}

// Project and library statements are collected first by the view resolver.
// Keep their validation and diagnostics while sharing the field grammar.
pub(crate) fn parse_statement(
    src: &str,
    statement: &[Token],
    config: &mut Config,
    project_dir: Option<&std::path::Path>,
) -> Result<()> {
    let raw = |t: &Token| &src[t.span.start..t.span.end];
    let kind = raw(&statement[0]);
    if project_dir.is_none() && !matches!(kind, "config" | "ie") {
        return Err(format!("unsupported amsd statement {kind}, expected config or ie").into());
    }
    let mut rest = &statement[1..];
    let mut fields = BTreeMap::new();
    while !rest.is_empty() {
        let [key, eq, value, tail @ ..] = rest else {
            if project_dir.is_some() {
                return Err(format!("expected key=value in {kind}").into());
            }
            return Err(format!("expected key=value for {} in {kind}", raw(&rest[0])).into());
        };
        if project_dir.is_some() {
            if eq.kind != TokenKind::Eq || value.kind == TokenKind::Eq {
                return Err(format!("expected key=value for {}", raw(key)).into());
            }
        } else if eq.kind != TokenKind::Eq {
            return Err(format!("expected '=' after {}", raw(key)).into());
        } else if value.kind == TokenKind::Eq
            || tail.first().is_some_and(|t| t.kind == TokenKind::Eq)
        {
            return Err(format!("expected value for {} in {kind}", raw(key)).into());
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
            if project_dir.is_some() && part.kind == TokenKind::Eq {
                return Err(format!("expected value for {key}").into());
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
            let project = project_dir.and_then(|_| fields.remove("project"));
            let top = project_dir.and_then(|_| fields.remove("top"));
            let view = fields
                .remove("view")
                .or(project.map(|_| "veryl"))
                .ok_or_else(|| format!("config requires view for {path}"))?;
            if let Some(fallback) = fields.remove("fallback") {
                config.set_fallback(path, fallback)?;
            }
            if let Some(dir) = project_dir {
                if let Some(key) = fields.keys().next() {
                    return Err(format!("unknown config field {key} for {path}").into());
                }
                return views::bind_project(config, path, view, project, top, dir);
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
            if project_dir.is_none() && fields.is_empty() {
                return Err("expected IE parameters".into());
            }
            let mut card = Overrides {
                span: Some(statement[0].span),
                ..Overrides::default()
            };
            if let Some(dir) = project_dir {
                card.library_fields(fields, dir)
                    .map_err(|e| format!("IE card {path}: {e}"))?;
            } else {
                for (key, value) in fields {
                    card.field(key, value)
                        .map_err(|e| format!("IE card {path} {key}: {e}"))?;
                }
            }
            config.insert_ie(path, card)
        }
        _ => Err(format!("unsupported amsd statement {kind}").into()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use views::View;
    use zams_cli::cosim_config::{Config, Supply, View as NativeView};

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
    fn explicit_ie_units_match_native_fields_after_inheritance() -> Result<()> {
        let cfg = views::parse(
            r#"amsd {
                ie instance="top.X1.pad" trise_ps=5ps vsup=auto min_span_v=80mV
                ie scope=X1 tr_ps=1.25ns tx_ps=2e-12s vsup=900mV
                ie rhi=1.5kOhm tfall_ps=9
            }"#,
        )?;
        let native = views::parse(
            r#"{"ie_cards":{
                "X1.pad":{"trise_ps":5,"vsup":"auto","min_span_v":0.08},
                "top.X1":{"tr_ps":1250,"tx_ps":2,"vsup":0.9},
                "*":{"rhi":1500,"tfall_ps":9}
            }}"#,
        )?;
        for path in ["top.X1.pad.child", "X1", "X10", "x1.pad"] {
            assert_eq!(cfg.ie_for(path), native.ie_for(path), "{path}");
        }
        Ok(())
    }

    #[test]
    fn invalid_ie_operands_name_the_statement_scope_and_field() {
        for (assignment, reason) in [
            ("rhi=1V", "expected Ohm"),
            ("vsup=2kOhm", "expected V"),
            ("tr_ps=3mV", "expected s"),
            ("low_ratio=.4V", "unitless ratio"),
            ("bogus=auto", "unknown connect field"),
        ] {
            let src = format!("amsd {{\n  ie scope=X1 {assignment}\n}}");
            let err = views::parse(&src).unwrap_err().to_string();
            let key = assignment.split_once('=').unwrap().0;
            assert!(
                err.contains(&format!("amsd 2:3: IE card X1 {key}:")) && err.contains(reason),
                "{err}"
            );
        }
        let err = views::parse("amsd { ie scope= rhi=3 }")
            .unwrap_err()
            .to_string();
        assert!(err.contains("expected value for scope"), "{err}");
        let err = views::parse(r#"{"ie_cards":{"X1":{"rlo":-3}}}"#)
            .unwrap_err()
            .to_string();
        assert!(err.contains(r#"IE card "X1": rlo:"#), "{err}");
    }

    #[test]
    fn duplicate_ie_aliases_point_to_the_later_declaration() -> Result<()> {
        for (first, second) in [("top.X", "X"), ("X", "top.X"), ("*", "*")] {
            let src =
                format!("amsd {{\r\n  ie scope={first} rhi=1;\r\n    ie inst={second} rlo=2 }}");
            let err = views::parse(&src).unwrap_err().to_string();
            assert!(
                err.contains(&format!("amsd 3:5: duplicate IE card {second}")),
                "{err}"
            );
            assert!(
                err.contains(&format!("first defined as {first} at amsd 2:3")),
                "{err}"
            );
        }
        let err = views::parse(r#"{"ie_cards":{"top.X":{"rlo":3}}}"#)?
            .with_embedded("amsd {\n  ie scope=X rhi=4 }")
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("amsd 2:3: duplicate IE card X") && err.contains("top.X"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn inherited_threshold_diagnostics_retain_the_child_and_parent_scopes() -> Result<()> {
        let cfg = views::parse("config c; design work.Chip; endconfig")?;
        let err = cfg
            .with_embedded(
                "amsd {\n  ie scope=X.pad high_ratio=.5; ie scope=Chip.X low_ratio=.55 }",
            )
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("amsd 2:3: IE card X.pad:") && err.contains("inherits from Chip.X"),
            "{err}"
        );
        let err = views::parse(r#"{"ie_cards":{"top.X.pad":{"high_ratio":0.5}}}"#)?
            .with_embedded("amsd {\n  ie scope=X low_ratio=.55 }")
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("amsd 2:3: IE card top.X.pad:") && err.contains("inherits from X"),
            "{err}"
        );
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
