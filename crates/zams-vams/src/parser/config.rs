//! Standalone IEEE configuration declarations for view selection.
use super::{tokenize, Diagnostic, Parser, Span, TokenKind};
use std::collections::BTreeSet;

#[derive(Debug, PartialEq, Eq)]
pub struct ConfigDecl {
    pub name: String,
    /// One top-level cell, optionally library-qualified.
    pub design: String,
    /// Exact instance use clauses, retained for callers of the original API.
    pub bindings: Vec<InstanceUse>,
    /// All rules in source order, including exact instance use clauses.
    pub rules: Vec<ConfigRule>,
}

#[derive(Debug, PartialEq, Eq)]
pub struct ConfigRule {
    pub selector: ConfigSelector,
    pub action: ConfigAction,
    pub span: Span,
}

#[derive(Debug, PartialEq, Eq)]
pub enum ConfigSelector {
    Default,
    Cell(String),
    Instance(String),
}

#[derive(Debug, PartialEq, Eq)]
pub enum ConfigAction {
    Use(String),
    Liblist(Vec<String>),
}

#[derive(Debug, PartialEq, Eq)]
pub struct InstanceUse {
    pub instance: String,
    /// The `use` clause's `[library.]cell`, interpreted by the consuming frontend.
    pub target: String,
    pub span: Span,
}

/// Parse a single-design configuration. Nested configurations are unsupported.
pub fn parse_config(src: &str) -> Result<ConfigDecl, Vec<Diagnostic>> {
    let mut parser = Parser::new(src, tokenize(src)?, false);
    parser.config_decl().ok_or(parser.errors)
}

impl Parser<'_> {
    fn config_error<T>(&mut self, message: impl Into<String>) -> Option<T> {
        self.errors
            .push(Diagnostic::error("VAMS-CFG008", self.peek().span, message));
        None
    }

    fn config_word(&mut self, word: &str) -> Option<()> {
        self.expect(&TokenKind::Ident(word.into()), word)?;
        Some(())
    }

    fn config_id(&mut self) -> Option<String> {
        let (id, span) = self.expect_ident("configuration")?;
        if id.starts_with('$')
            || matches!(
                id.as_str(),
                "real"
                    | "config"
                    | "design"
                    | "instance"
                    | "use"
                    | "endconfig"
                    | "cell"
                    | "liblist"
            )
        {
            self.errors.push(Diagnostic::error(
                "VAMS-CFG001",
                span,
                format!("invalid configuration identifier {id:?}"),
            ));
            return None;
        }
        Some(id)
    }

    fn config_path(&mut self, hierarchical: bool) -> Option<String> {
        let mut path = self.config_id()?;
        while self.eat(&TokenKind::Dot) {
            path.push('.');
            path.push_str(&self.config_id()?);
            if !hierarchical {
                break;
            }
            // Indexed calls in a netlist are literal names. Keep the original
            // digits (including padding) instead of converting via f64.
            while self.eat(&TokenKind::LBracket) {
                let span = self.peek().span;
                let digits = &self.src[span.start..span.end];
                if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
                    return self.config_error("expected a decimal instance index");
                }
                self.bump();
                self.expect(&TokenKind::RBracket, "']' after instance index")?;
                path.push('[');
                path.push_str(digits);
                path.push(']');
            }
        }
        Some(path)
    }

    fn config_decl(&mut self) -> Option<ConfigDecl> {
        self.config_word("config")?;
        let name = self.config_id()?;
        self.expect(&TokenKind::Semi, "';'")?;
        self.config_word("design")?;
        let design = self.config_path(false)?;
        self.expect(&TokenKind::Semi, "';'")?;
        let top = design.rsplit('.').next()?;
        let mut instances = BTreeSet::new();
        let mut cells = BTreeSet::new();
        let mut has_default = false;
        let mut rules = Vec::new();
        let mut bindings = Vec::new();
        while !self.eat(&TokenKind::Ident("endconfig".into())) {
            let mut span = self.peek().span;
            let selector = if self.eat(&TokenKind::Default) {
                if has_default {
                    self.errors.push(Diagnostic::error(
                        "VAMS-CFG004",
                        span,
                        "duplicate default liblist",
                    ));
                    return None;
                }
                has_default = true;
                ConfigSelector::Default
            } else if self.eat(&TokenKind::Ident("cell".into())) {
                span = self.peek().span;
                let cell = self.config_path(false)?;
                span.end = self.tokens[self.pos - 1].span.end;
                if !cells.insert(cell.clone()) {
                    self.errors.push(Diagnostic::error(
                        "VAMS-CFG005",
                        span,
                        format!("duplicate cell {cell}"),
                    ));
                    return None;
                }
                ConfigSelector::Cell(cell)
            } else if self.eat(&TokenKind::Ident("instance".into())) {
                span = self.peek().span;
                let instance = self.config_path(true)?;
                span.end = self.tokens[self.pos - 1].span.end;
                if instance.split('.').next() != Some(top) {
                    self.errors.push(Diagnostic::error(
                        "VAMS-CFG002",
                        span,
                        format!("instance {instance} must start with design {top}"),
                    ));
                    return None;
                }
                if !instances.insert(instance.clone()) {
                    self.errors.push(Diagnostic::error(
                        "VAMS-CFG003",
                        span,
                        format!("duplicate instance {instance}"),
                    ));
                    return None;
                }
                ConfigSelector::Instance(instance)
            } else if self.peek_kind() == &TokenKind::Eof {
                return self.config_error(format!("missing endconfig for config {name}"));
            } else {
                return self.config_error(format!(
                    "expected default, cell, instance or endconfig in config {name}"
                ));
            };
            let action = if selector != ConfigSelector::Default
                && self.eat(&TokenKind::Ident("use".into()))
            {
                let target = self.config_path(false)?;
                if self.peek_kind() == &TokenKind::Colon {
                    return self.config_error(format!(
                        "unexpected ':' after use {target}, nested configurations are unsupported"
                    ));
                }
                if self.peek_kind() == &TokenKind::Dot {
                    return self.config_error(format!(
                        "expected use [library.]cell, unexpected '.' after {target}"
                    ));
                }
                if let ConfigSelector::Instance(instance) = &selector {
                    bindings.push(InstanceUse {
                        instance: instance.clone(),
                        target: target.clone(),
                        span,
                    });
                }
                ConfigAction::Use(target)
            } else {
                if !self.eat(&TokenKind::Ident("liblist".into())) {
                    let message = match &selector {
                        ConfigSelector::Default => "expected liblist after default".to_owned(),
                        ConfigSelector::Instance(path) => {
                            format!("expected use or liblist after instance {path}")
                        }
                        ConfigSelector::Cell(cell) => {
                            format!("expected use or liblist after cell {cell}")
                        }
                    };
                    return self.config_error(message);
                }
                let mut libs = Vec::new();
                while self.peek().kind != TokenKind::Semi {
                    if matches!(self.peek_kind(), TokenKind::Eof | TokenKind::Default)
                        || matches!(self.peek_kind(), TokenKind::Ident(word) if matches!(word.as_str(), "endconfig" | "instance" | "cell"))
                    {
                        return self.config_error("expected ';' to terminate liblist");
                    }
                    let loc = self.peek().span;
                    let lib = self.config_id()?;
                    if libs.contains(&lib) {
                        self.errors.push(Diagnostic::error(
                            "VAMS-CFG006",
                            loc,
                            format!("duplicate library {lib} in liblist"),
                        ));
                        return None;
                    }
                    libs.push(lib);
                }
                if libs.is_empty() {
                    self.errors.push(Diagnostic::error(
                        "VAMS-CFG007",
                        self.peek().span,
                        "empty liblist",
                    ));
                    return None;
                }
                ConfigAction::Liblist(libs)
            };
            rules.push(ConfigRule {
                selector,
                action,
                span,
            });
            self.expect(&TokenKind::Semi, "';'")?;
        }
        if self.eat(&TokenKind::Colon) {
            self.config_word(&name)?;
        }
        self.expect(&TokenKind::Eof, "end of configuration")?;
        Some(ConfigDecl {
            name,
            design,
            bindings,
            rules,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adjacent_indices_beyond_f64_precision_select_distinct_instances() {
        // Both decimal tokens round to the same f64 in the lexer.
        let src = "config c; design work.Chip;
            instance Chip.bank[9007199254740992] liblist rtl spice;
            instance Chip.bank[9007199254740993] use models.osdi;
            endconfig : c";
        let cfg = parse_config(src).unwrap();
        assert_eq!(
            cfg.rules[0].selector,
            ConfigSelector::Instance("Chip.bank[9007199254740992]".into())
        );
        let [binding] = cfg.bindings.as_slice() else {
            panic!("expected only the use rule in bindings: {:?}", cfg.bindings);
        };
        assert_eq!(binding.instance, "Chip.bank[9007199254740993]");
        assert_eq!(binding.target, "models.osdi");
        assert_eq!(&src[binding.span.start..binding.span.end], binding.instance);
    }

    #[test]
    fn named_endconfig_requires_exact_case_and_ends_the_declaration() {
        for (ending, token, reason) in [
            ("pick", "pick", "expected Pick"),
            (
                "Pick config next; design t; endconfig",
                "config",
                "expected end of configuration",
            ),
        ] {
            let src = format!("config Pick; design t; endconfig : /* label */\r\n  {ending}");
            let errors = parse_config(&src).unwrap_err();
            assert_eq!(errors.len(), 1, "{src}");
            let err = &errors[0];
            assert_eq!(err.code, "VAMS-PAR001");
            assert_eq!(err.span.line, 2);
            assert_eq!(&src[err.span.start..err.span.end], token);
            assert!(err.message.contains(reason), "{err}");
        }
    }

    #[test]
    fn indexed_instance_rules_preserve_literal_digits_and_selector_spans() {
        let selector = "Chip . Xbank [ 02 ][1] . Xbit[3]";
        let src = format!(
            "config c; design work.Chip;
             instance {selector} use models.svrnm;
             instance Chip.Xbank[2][1].Xbit[3] liblist rtl spice;
             endconfig"
        );
        let cfg = parse_config(&src).unwrap();
        let binding = &cfg.bindings[0];
        assert_eq!(binding.instance, "Chip.Xbank[02][1].Xbit[3]");
        assert_eq!(&src[binding.span.start..binding.span.end], selector);
        let duplicate = src.replace("[ 02 ]", "[ 2 ]");
        assert_eq!(parse_config(&duplicate).unwrap_err()[0].code, "VAMS-CFG003");
        for invalid in ["[]", "[3:0]", "[-1]", "[0.5]", "[1k]", "[i]", "[2"] {
            let bad = src.replace("[ 02 ]", invalid);
            let err = &parse_config(&bad).unwrap_err()[0];
            assert!(err.message.contains("instance index"), "{bad}: {err}");
        }
    }

    #[test]
    fn invalid_config_identifiers_point_only_to_the_bad_component() {
        for (rule, token) in [
            ("instance Chip.bank.$bad use rtl;", "$bad"),
            ("cell work.real liblist spice;", "real"),
            ("instance Chip.pad use models.config;", "config"),
            ("default liblist rtl use;", "use"),
        ] {
            let src = format!("config c; design work.Chip;\r\n  {rule}\r\nendconfig");
            let errors = parse_config(&src).unwrap_err();
            assert_eq!(errors.len(), 1, "{rule}");
            let err = &errors[0];
            assert_eq!(err.code, "VAMS-CFG001", "{err}");
            assert_eq!(err.span.line, 2);
            assert_eq!(&src[err.span.start..err.span.end], token);
            assert_eq!(
                err.message,
                format!("invalid configuration identifier {token:?}")
            );
        }
    }

    #[test]
    fn duplicate_qualified_cell_spans_the_second_selector_across_comments() {
        let selector = "work /* library */ .\r\n    Amp";
        let src = format!(
            "config c; design work.Chip;\r\ncell work.Amp use rtl;\r\n  cell {selector} liblist spice;\r\nendconfig"
        );
        let errors = parse_config(&src).unwrap_err();
        let err = &errors[0];
        assert_eq!(err.code, "VAMS-CFG005");
        assert_eq!(err.message, "duplicate cell work.Amp");
        assert_eq!((err.span.line, err.span.col), (3, 8));
        assert_eq!(&src[err.span.start..err.span.end], selector);
    }

    #[test]
    fn instance_root_must_match_the_design_component_exactly() {
        for path in ["lib.Chip.X", "Chipset.X", "chip.X"] {
            let src = format!("config c; design lib.Chip;\ninstance {path} use rtl; endconfig");
            let errors = parse_config(&src).unwrap_err();
            let err = &errors[0];
            assert_eq!(err.code, "VAMS-CFG002", "{src}");
            assert_eq!(&src[err.span.start..err.span.end], path);
            assert!(err.message.contains("must start with design Chip"), "{err}");
        }
    }

    #[test]
    fn missing_liblist_terminator_does_not_consume_the_next_rule() {
        for (next, selector) in [("instance", "t.X"), ("cell", "buf1"), ("default", "")] {
            let src = format!(
                "config c; design t;\ncell amp liblist rtl // missing semicolon\n{next} {selector} liblist spice; endconfig"
            );
            let errors = parse_config(&src).unwrap_err();
            let err = &errors[0];
            assert_eq!(err.code, "VAMS-CFG008");
            assert_eq!(err.span.line, 3);
            assert_eq!(&src[err.span.start..err.span.end], next);
            assert!(err.message.contains("terminate liblist"), "{err}");
        }
    }

    #[test]
    fn qualified_design_and_instance_rules() {
        let src = "config c; design lib.top; // comment
            instance top . u.X use work.rtl;
            /* next */ instance top.u.x use spice;
            endconfig : c";
        let cfg = parse_config(src).unwrap();
        let span = cfg.bindings[0].span;
        assert_eq!(&src[span.start..span.end], "top . u.X");
        assert_eq!(cfg.name, "c");
        assert_eq!(cfg.design, "lib.top");
        assert_eq!(cfg.bindings[0].instance, "top.u.X");
        assert_eq!(cfg.bindings[0].target, "work.rtl");
        assert_eq!(cfg.bindings[0].span.line, 2);
        assert_eq!(cfg.bindings[1].instance, "top.u.x");
    }

    #[test]
    fn cell_and_liblist_rules_preserve_names_order_and_spans() {
        let src = "config c; design lib.t;
            default liblist work sim;
            cell lib . Amp use work.rtl;
            instance t.X liblist sim work;
            endconfig";
        let cfg = parse_config(src).unwrap();
        assert_eq!(cfg.rules.len(), 3);
        assert_eq!(cfg.rules[0].selector, ConfigSelector::Default);
        assert_eq!(
            cfg.rules[0].action,
            ConfigAction::Liblist(vec!["work".into(), "sim".into()])
        );
        let cell = &cfg.rules[1];
        assert_eq!(&src[cell.span.start..cell.span.end], "lib . Amp");
        assert_eq!(cell.selector, ConfigSelector::Cell("lib.Amp".into()));
        assert_eq!(cell.action, ConfigAction::Use("work.rtl".into()));
        assert_eq!(
            cfg.rules[2].selector,
            ConfigSelector::Instance("t.X".into())
        );
        assert_eq!(
            cfg.rules[2].action,
            ConfigAction::Liblist(vec!["sim".into(), "work".into()])
        );
    }

    #[test]
    fn mixed_rules_keep_only_exact_instance_uses_in_bindings() {
        let src = "config swaps; design lib.Chip;
            instance Chip.Bank.Leaf use models.veryl;
            cell lib.Leaf use models.rtl;
            instance Chip.Bank.Other liblist osdi svrnm spice;
            default liblist spice;
            instance Chip.Bank use rtl;
            endconfig : swaps";
        let cfg = parse_config(src).unwrap();
        assert_eq!(cfg.rules.len(), 5);
        assert_eq!(cfg.bindings.len(), 2);
        for (binding, (index, path, target)) in cfg.bindings.iter().zip([
            (0, "Chip.Bank.Leaf", "models.veryl"),
            (4, "Chip.Bank", "rtl"),
        ]) {
            assert_eq!(binding.instance, path);
            assert_eq!(binding.target, target);
            assert_eq!(binding.span, cfg.rules[index].span);
            assert_eq!(&src[binding.span.start..binding.span.end], path);
        }
    }

    #[test]
    fn nested_instance_conflicts_point_to_the_second_selector() {
        for first in ["use rtl", "liblist veryl spice"] {
            for second in ["use osdi", "liblist svrnm spice"] {
                let src = format!(
                    "config c; design lib.Chip;\ninstance Chip.X.Y {first};\ninstance Chip . X . Y {second}; endconfig"
                );
                let errors = parse_config(&src).unwrap_err();
                let err = &errors[0];
                assert_eq!(err.code, "VAMS-CFG003", "{src}");
                assert_eq!(err.span.line, 3);
                assert_eq!(&src[err.span.start..err.span.end], "Chip . X . Y");
            }
        }
    }

    #[test]
    fn conflicting_or_empty_rules_point_to_the_offending_token() {
        for (rules, code, token) in [
            (
                "instance t.a use rtl; instance t.a liblist sim;",
                "VAMS-CFG003",
                "t.a",
            ),
            (
                "default liblist a; default liblist b;",
                "VAMS-CFG004",
                "default",
            ),
            (
                "cell amp liblist a; cell amp use rtl;",
                "VAMS-CFG005",
                "amp",
            ),
            ("cell amp liblist sim work sim;", "VAMS-CFG006", "sim"),
            ("default liblist ;", "VAMS-CFG007", ";"),
        ] {
            let src = format!("config c; design t;\n{rules} endconfig");
            let errors = parse_config(&src).unwrap_err();
            assert_eq!(errors.len(), 1);
            let err = &errors[0];
            assert_eq!(err.code, code, "{rules}");
            assert_eq!(err.span.line, 2);
            assert_eq!(err.span.start, src.rfind(token).unwrap());
            assert_eq!(&src[err.span.start..err.span.end], token);
        }
    }

    #[test]
    fn malformed_rules_report_the_expected_clause_at_the_failure() {
        for (tail, token, reason) in [
            ("", "", "missing endconfig for config c"),
            ("bogus", "bogus", "default, cell, instance or endconfig"),
            ("default use rtl;", "use", "liblist after default"),
            (
                "instance t.x rtl;",
                "rtl",
                "use or liblist after instance t.x",
            ),
            ("cell amp ;", ";", "use or liblist after cell amp"),
            ("cell amp use work.c:config;", ":", "nested configuration"),
            ("instance t.x use lib.a.b;", ".", "use [library.]cell"),
            (
                "default liblist rtl endconfig",
                "endconfig",
                "terminate liblist",
            ),
        ] {
            let src = format!("config c; design t;\n{tail}");
            let errors = parse_config(&src).unwrap_err();
            let err = &errors[0];
            assert_eq!(err.code, "VAMS-CFG008");
            assert_eq!(err.span.line, 2);
            assert_eq!(&src[err.span.start..err.span.end], token);
            assert!(err.message.contains(reason), "{err}");
        }
    }

    #[test]
    fn reject_incomplete_or_unsupported_configs() {
        for tail in [
            "instance t.a use rtl; instance t.a use spice; endconfig",
            "instance T.a use rtl; endconfig",
            "instance t..a use rtl; endconfig",
            "instance t.$bad use rtl; endconfig",
            "instance t.a use work.lib.rtl; endconfig",
            "instance t.a use rtl endconfig",
            "instance t.a use lib.c:config; endconfig",
            "cell a use rtl:config; endconfig",
            "default use work; endconfig",
            "endconfig : d",
            "endconfig junk",
            "/*",
            "",
        ] {
            let errors = parse_config(&format!("config c; design t;\n{tail}")).unwrap_err();
            assert_eq!(errors[0].span.line, 2, "{tail}");
        }
    }
}
