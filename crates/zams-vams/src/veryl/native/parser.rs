//! Parser for the executable subset. Reuse the project scanner and port
//! grammar, then resolve names to slots and constants as the body is read.
use super::super::runner::{identifier, Scanner};
use super::{
    expr::{binary, Kind},
    mask, schedule, Block, Choice, Expr, FlipFlops, Result, Signal, Statement, Target, VerylRunner,
};
use crate::PortDir;
use std::collections::{BTreeMap, BTreeSet};

pub(super) fn compile(source: &str, top: &str) -> Result<VerylRunner> {
    let mut scan = Scanner {
        rest: source,
        line: 1,
    };
    let mut selected = None;
    loop {
        let mut keyword = scan.next().map_err(|e| format!("{}: {e}", scan.line))?;
        if keyword.is_empty() {
            break;
        }
        if keyword == "pub" {
            keyword = scan.next().map_err(|e| format!("{}: {e}", scan.line))?;
        }
        if keyword != "module" {
            return Err(format!(
                "{}: unsupported top-level construct {keyword:?}",
                scan.line
            ));
        }
        let line = scan.line;
        let name = scan.next().map_err(|e| format!("{}: {e}", scan.line))?;
        identifier(name).map_err(|e| format!("{}: {e}", scan.line))?;
        let found = name.eq_ignore_ascii_case(top);
        let ports = scan
            .header(name, found)
            .map_err(|e| format!("{}: {e}", scan.line))?;
        if !found {
            scan.body().map_err(|e| format!("{}: {e}", scan.line))?;
            continue;
        }
        if selected.is_some() {
            return Err(format!("{line}: duplicate module {top}"));
        }
        let ids = ports
            .iter()
            .enumerate()
            .map(|(i, p)| (p.name.clone(), i))
            .collect();
        let signals = ports
            .iter()
            .map(|p| Signal {
                name: p.name.clone(),
                width: p.width,
                line,
            })
            .collect();
        let mut runner = VerylRunner {
            ports,
            ids,
            signals,
            comb: vec![],
            ff: vec![],
            values: vec![],
            started: false,
            path: String::new(),
            design: 0,
        };
        let mut parser = Parser {
            scan: &mut scan,
            runner: &mut runner,
            token: "",
            depth: 0,
            constants: BTreeMap::new(),
            bindings: BTreeSet::new(),
            types: BTreeMap::new(),
        };
        parser.bump()?;
        parser.body()?;
        schedule::schedule(&mut runner)?;
        selected = Some(runner);
    }
    selected.ok_or_else(|| format!("1: missing Veryl module {top}"))
}

const UNARY: &[&str] = &["!", "~", "-", "+", "&", "|", "^", "~&", "~|", "~^"];

struct Parser<'a, 's> {
    scan: &'a mut Scanner<'s>,
    runner: &'a mut VerylRunner,
    token: &'s str,
    depth: usize,
    constants: BTreeMap<String, (u32, u64)>,
    bindings: BTreeSet<usize>,
    types: BTreeMap<String, u32>,
}

impl<'s> Parser<'_, 's> {
    fn line(&self) -> usize {
        self.scan.line
    }

    fn fail<T>(&self, msg: &str) -> Result<T> {
        Err(format!("{}: {msg}, got {:?}", self.line(), self.token))
    }

    // Only join adjacent punctuation. A comment or space between two tokens
    // must never turn them into a different operator or based literal.
    fn bump(&mut self) -> Result<&'s str> {
        let old = self.token;
        let before = self.scan.rest;
        let first = self
            .scan
            .next()
            .map_err(|e| format!("{}: {e}", self.line()))?;
        let start = before.len() - self.scan.rest.len() - first.len();
        let rest = self.scan.rest;
        if first == "#" {
            return Err(format!(
                "{}: unsupported # delay, parameter or attribute",
                self.line()
            ));
        }
        if first == "'"
            || (first.starts_with(|c: char| c.is_ascii_digit()) && rest.starts_with('\''))
        {
            let n = rest
                .bytes()
                .take_while(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'\''))
                .count();
            self.scan.advance(n);
        } else if let Some(op) = [
            "<<<=", ">>>=", "<<<", ">>>", "<:", ">:", "~&", "~|", "<<=", ">>=", "==", "!=", "<=",
            ">=", "&&", "||", "<<", ">>", "^~", "~^", "+=", "-=", "*=", "/=", "%=", "|=", "&=",
            "^=", "::",
        ]
        .iter()
        .find(|op| before[start..].starts_with(**op))
        {
            self.scan.advance(op.len() - first.len());
        }
        self.token = &before[start..before.len() - self.scan.rest.len()];
        Ok(old)
    }

    fn eat(&mut self, expected: &str) -> Result<bool> {
        if self.token != expected {
            return Ok(false);
        }
        self.bump()?;
        Ok(true)
    }

    fn expect(&mut self, expected: &str) -> Result<()> {
        if !self.eat(expected)? {
            return self.fail(&format!("expected {expected:?}"));
        }
        Ok(())
    }

    fn name(&mut self) -> Result<&'s str> {
        identifier(self.token).map_err(|e| format!("{}: {e}", self.line()))?;
        self.bump()
    }

    fn enter(&mut self) -> Result<()> {
        self.depth += 1;
        if self.depth > 64 {
            return self.fail("nesting exceeds 64 levels");
        }
        Ok(())
    }

    fn body(&mut self) -> Result<()> {
        // The closing brace is already consumed by the scanner's lookahead.
        while self.token != "}" {
            let line = self.line();
            match self.token {
                "var" | "let" | "const" => self.declare()?,
                "enum" => self.enumeration()?,
                "always_ff" => self.sequential()?,
                "always_comb" => {
                    self.bump()?;
                    let block = self.block()?;
                    self.runner.comb.push(block);
                }
                "assign" => {
                    self.bump()?;
                    let write = self.assignment(false)?;
                    self.runner.comb.push(vec![write]);
                }
                "" => return Err(format!("{line}: unterminated module body")),
                _ => return self.fail("unsupported module item"),
            }
        }
        Ok(())
    }

    fn width(&mut self) -> Result<u32> {
        let line = self.line();
        let ty = self.bump()?;
        match ty {
            "logic" | "bit" => {
                if !self.eat("<")? {
                    return Ok(1);
                }
                let width = self.expression(8)?.constant(0)?;
                if !(1..=64).contains(&width) {
                    return Err(format!("{line}: vector width {width} outside 1..=64"));
                }
                // In compact declarations the closing angle and '=' are adjacent.
                if self.token == ">=" {
                    self.token = "=";
                } else {
                    self.expect(">")?;
                }
                Ok(width as u32)
            }
            "u8" => Ok(8),
            "u16" => Ok(16),
            "u32" => Ok(32),
            "u64" => Ok(64),
            _ => self
                .types
                .get(ty)
                .copied()
                .ok_or_else(|| format!("{line}: unsupported type {ty:?}")),
        }
    }

    fn fresh_name(&mut self) -> Result<&'s str> {
        if self.runner.ids.contains_key(self.token)
            || self.constants.contains_key(self.token)
            || self.types.contains_key(self.token)
        {
            return self.fail("duplicate declaration");
        }
        self.name()
    }

    fn declare(&mut self) -> Result<()> {
        let line = self.line();
        let kind = self.bump()?;
        let name = self.fresh_name()?;
        let ty = if self.eat(":")? {
            Some(self.width()?)
        } else {
            None
        };
        let expr = if kind == "var" {
            None
        } else {
            self.expect("=")?;
            Some(self.expression(1)?)
        };
        self.expect(";")?;
        let width = ty
            .or_else(|| expr.as_ref().map(|e| e.width))
            .ok_or_else(|| format!("{line}: var requires an explicit type"))?;
        if kind == "const" {
            let value = expr.unwrap().constant(width)? & mask(width);
            self.constants.insert(name.into(), (width, value));
        } else {
            let id = self.runner.signals.len();
            self.runner.ids.insert(name.into(), id);
            self.runner.signals.push(Signal {
                name: name.into(),
                width,
                line,
            });
            if let Some(value) = expr {
                self.bindings.insert(id);
                self.runner.comb.push(vec![Statement::Write(
                    Target {
                        id,
                        width,
                        offset: None,
                    },
                    value,
                )]);
            }
        }
        Ok(())
    }

    fn enumeration(&mut self) -> Result<()> {
        self.bump()?;
        let ty = self.fresh_name()?;
        self.expect(":")?;
        let width = self.width()?;
        self.types.insert(ty.into(), width);
        self.expect("{")?;
        let mut next = Some(0);
        while self.token != "}" {
            let line = self.line();
            let name = self.name()?;
            let value = if self.eat("=")? {
                self.expression(1)?.constant(width)?
            } else {
                next.ok_or_else(|| format!("{line}: enum overflow"))?
            };
            if value > mask(width)
                || self
                    .constants
                    .insert(format!("{ty}::{name}"), (width, value))
                    .is_some()
            {
                return Err(format!("{line}: invalid enum member {name}"));
            }
            next = value.checked_add(1);
            if !self.eat(",")? {
                break;
            }
        }
        self.expect("}")
    }

    fn event(&self, kind: &str, name: Option<&str>) -> Result<usize> {
        let mut ports = self.runner.ports.iter().enumerate().filter(|(_, p)| {
            p.direction == PortDir::Input
                && p.ty.starts_with(kind)
                && name.is_none_or(|n| p.name == n)
        });
        match (ports.next(), ports.next()) {
            (Some((id, _)), None) => Ok(id),
            _ => self.fail(&format!("expected a unique {kind} input {name:?}")),
        }
    }

    fn sequential(&mut self) -> Result<()> {
        self.bump()?;
        let explicit = self.eat("(")?;
        let clock_name = if explicit { Some(self.name()?) } else { None };
        let clock = self.event("clock", clock_name)?;
        let falling = self.runner.ports[clock].ty == "clock_negedge";
        let reset_name = if explicit && self.eat(",")? {
            Some(self.name()?)
        } else {
            None
        };
        if explicit {
            self.expect(")")?;
        }
        self.expect("{")?;
        let (reset, on_reset, normal) = if self.eat("if_reset")? {
            let reset = self.event("reset", reset_name)?;
            let on_reset = self.block()?;
            let normal = self.otherwise()?;
            self.expect("}")?;
            (Some(reset), on_reset, normal)
        } else {
            if reset_name.is_some() {
                return self.fail("expected if_reset for explicit reset");
            }
            (None, vec![], self.statements()?)
        };
        self.runner.ff.push(FlipFlops {
            clock,
            falling,
            reset,
            on_reset,
            normal,
        });
        Ok(())
    }

    fn statements(&mut self) -> Result<Block> {
        let mut block = vec![];
        while !self.eat("}")? {
            block.push(self.statement()?);
        }
        Ok(block)
    }

    fn block(&mut self) -> Result<Block> {
        self.expect("{")?;
        self.statements()
    }

    fn otherwise(&mut self) -> Result<Block> {
        if !self.eat("else")? {
            return Ok(vec![]);
        }
        if self.token == "if" {
            Ok(vec![self.statement()?])
        } else {
            self.block()
        }
    }

    fn choice<T>(
        &mut self,
        case: bool,
        mut item: impl FnMut(&mut Self) -> Result<T>,
        fallback: Option<T>,
    ) -> Result<Choice<T>> {
        let selector = if case {
            Some(self.expression(1)?)
        } else {
            None
        };
        self.expect("{")?;
        let mut arms = vec![];
        let mut otherwise = None;
        while !self.eat("}")? {
            let mut tests = vec![];
            if !self.eat("default")? {
                loop {
                    tests.push(self.expression(1)?);
                    if !self.eat(",")? {
                        break;
                    }
                }
            }
            self.expect(":")?;
            let body = item(self)?;
            if tests.is_empty() {
                if otherwise.replace(body).is_some() {
                    return self.fail("duplicate default");
                }
            } else {
                arms.push((tests, body));
            }
            if !self.eat(",")? && fallback.is_none() && self.token != "}" {
                return self.fail("expected comma after expression");
            }
        }
        let otherwise = otherwise
            .or(fallback)
            .ok_or_else(|| format!("{}: expression requires a default arm", self.line()))?;
        Ok(Choice {
            selector,
            arms,
            otherwise,
        })
    }

    fn statement(&mut self) -> Result<Statement> {
        self.enter()?;
        let stmt = match self.token {
            "if" => {
                self.bump()?;
                let condition = self.expression(1)?;
                let body = self.block()?;
                Statement::Branch(Choice {
                    selector: None,
                    arms: vec![(vec![condition], body)],
                    otherwise: self.otherwise()?,
                })
            }
            "case" | "switch" => {
                let case = self.bump()? == "case";
                Statement::Branch(self.choice(
                    case,
                    |p| {
                        if p.token == "{" {
                            p.block()
                        } else {
                            Ok(vec![p.statement()?])
                        }
                    },
                    Some(vec![]),
                )?)
            }
            _ => self.assignment(true)?,
        };
        self.depth -= 1;
        Ok(stmt)
    }

    fn assignment(&mut self, procedural: bool) -> Result<Statement> {
        let line = self.line();
        let Some(&id) = self.runner.ids.get(self.token) else {
            return self.fail("unsupported statement or unknown assignment target");
        };
        if self
            .runner
            .ports
            .get(id)
            .is_some_and(|p| p.direction == PortDir::Input)
            || self.bindings.contains(&id)
        {
            return self.fail("cannot assign to input or let");
        }
        self.bump()?;
        let mut width = self.runner.signals[id].width;
        let mut offset = None;
        if self.eat("[")? {
            let (index, bits) = self.slice(width)?;
            offset = Some(index);
            width = bits;
        }
        let op = if self.eat("=")? {
            None
        } else if procedural
            && offset.is_none()
            && matches!(
                self.token,
                "+=" | "-="
                    | "*="
                    | "/="
                    | "%="
                    | "&="
                    | "|="
                    | "^="
                    | "<<="
                    | ">>="
                    | "<<<="
                    | ">>>="
            )
        {
            let token = self.bump()?;
            binary(&token[..token.len() - 1]).map(|(op, _)| op)
        } else {
            return self.fail("expected Veryl assignment '='");
        };
        let mut value = self.expression(1)?;
        if let Some(op) = op {
            value = Expr {
                line,
                width,
                kind: Kind::Signal(id),
            }
            .combine(op, value);
        }
        self.expect(";")?;
        Ok(Statement::Write(Target { id, width, offset }, value))
    }

    fn slice(&mut self, width: u32) -> Result<(Expr, u32)> {
        let mut index = self.expression(1)?;
        let line = index.line;
        let mut bits = 1;
        if self.eat(":")? {
            let hi = index.constant(0)?;
            index = self.expression(1)?;
            let lo = index.constant(0)?;
            if hi < lo || hi >= u64::from(width) {
                return Err(format!(
                    "{line}: invalid slice [{hi}:{lo}] for width {width}"
                ));
            }
            bits = (hi - lo + 1) as u32;
        }
        self.expect("]")?;
        let mut reads = BTreeSet::new();
        index.reads(&mut reads);
        if reads.is_empty() {
            index.kind = Kind::Literal(index.index(&[], width)?.into());
        }
        Ok((index, bits))
    }

    fn expression(&mut self, min: u8) -> Result<Expr> {
        self.enter()?;
        let line = self.line();
        let token = self.bump()?;
        let mut expr = match token {
            "(" => {
                let inner = self.expression(1)?;
                self.expect(")")?;
                inner
            }
            "{" => {
                let mut parts = vec![];
                let mut width = 0;
                loop {
                    let part = self.expression(1)?;
                    width += part.width;
                    if width > 64 {
                        return Err(format!("{line}: concatenation exceeds 64 bits"));
                    }
                    parts.push(part);
                    if !self.eat(",")? || self.token == "}" {
                        break;
                    }
                }
                self.expect("}")?;
                Expr {
                    line,
                    width,
                    kind: Kind::Concat(parts),
                }
            }
            "if" | "case" | "switch" => {
                let choice = if token == "if" {
                    let cond = self.expression(1)?;
                    let braced = self.eat("{")?;
                    if !braced {
                        self.expect("?")?;
                    }
                    let yes = self.expression(1)?;
                    let else_braced = if braced {
                        self.expect("}")?;
                        self.expect("else")?;
                        self.token != "if"
                    } else {
                        self.expect(":")?;
                        false
                    };
                    if else_braced {
                        self.expect("{")?;
                    }
                    let no = self.expression(1)?;
                    if else_braced {
                        self.expect("}")?;
                    }
                    Choice {
                        selector: None,
                        arms: vec![(vec![cond], yes)],
                        otherwise: no,
                    }
                } else {
                    self.choice(token == "case", |p| p.expression(1), None)?
                };
                let width = choice
                    .arms
                    .iter()
                    .fold(choice.otherwise.width, |w, (_, e)| w.max(e.width));
                Expr {
                    line,
                    width,
                    kind: Kind::Choice(Box::new(choice)),
                }
            }
            op if UNARY.contains(&op) => {
                let op = *UNARY.iter().find(|&&s| s == op).unwrap();
                let x = self.expression(11)?;
                let width = if matches!(op, "!" | "&" | "|" | "^" | "~&" | "~|" | "~^") {
                    1
                } else {
                    x.width
                };
                Expr {
                    line,
                    width,
                    kind: Kind::Unary(op, Box::new(x)),
                }
            }
            "true" | "false" => Expr::literal(line, token)?,
            name if identifier(name).is_ok() => {
                let qualified;
                let key = if self.eat("::")? {
                    qualified = format!("{name}::{}", self.name()?);
                    &qualified
                } else {
                    name
                };
                if let Some(&(width, value)) = self.constants.get(key) {
                    Expr {
                        line,
                        width,
                        kind: Kind::Literal(value),
                    }
                } else {
                    let id = *self
                        .runner
                        .ids
                        .get(key)
                        .ok_or_else(|| format!("{line}: unknown signal {key}"))?;
                    Expr {
                        line,
                        width: self.runner.signals[id].width,
                        kind: Kind::Signal(id),
                    }
                }
            }
            _ => Expr::literal(line, token)?,
        };
        let mut count = 0;
        loop {
            count += 1;
            if count > 128 {
                return self.fail("expression too long");
            }
            if self.eat("[")? {
                let (index, width) = self.slice(expr.width)?;
                expr = Expr {
                    line,
                    width,
                    kind: Kind::Slice(Box::new(expr), Box::new(index)),
                };
            } else if let Some((op, precedence)) = binary(self.token).filter(|(_, p)| *p >= min) {
                self.bump()?;
                expr = expr.combine(op, self.expression(precedence + 1)?);
            } else {
                break;
            }
        }
        self.depth -= 1;
        Ok(expr)
    }
}
