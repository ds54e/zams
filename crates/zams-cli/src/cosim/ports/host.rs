//! Host labels come from the selected input declarations. A full inventory
//! would also require static bounds on unrelated debug and analog ports.
use super::{
    boundary, branch_end, check_module,
    hierarchy::{host_types, module_items, scope_tokens, Scope, SignalType, Types, Words},
    inventory::infer_single_top,
    logic_kind, oversized_index, range_bounds,
    sky130::fields,
    sv_name, BTreeMap, Mappings, Result,
};
use crate::cosim::dtl::HostPort;
use std::cell::OnceCell;

pub(in crate::cosim) fn host_bounds(
    host: &[HostPort],
    words: &[&str],
    top: Option<&str>,
) -> Result<BTreeMap<String, (i128, i128)>> {
    let top = match top {
        Some(name) => name,
        None => infer_single_top(words)?,
    };
    let mapped: Mappings<'_> = host
        .iter()
        .filter(|p| p.init.len() > 1)
        .map(|p| (p.name.as_str(), ("host", "input", p.init.len())))
        .collect();
    Ok(check_module(words, top, &mapped, &BTreeMap::new(), false, None)?.ranges)
}

pub(super) struct Ranges<'a> {
    words: Words<'a>,
    top: &'a str,
    header: Words<'a>,
    body: Words<'a>,
    constants: OnceCell<Constants>,
    typedefs: Option<Types<'a>>,
}

impl<'a> Ranges<'a> {
    pub(super) fn new(words: Words<'a>, top: &'a str, header: Words<'a>, body: Words<'a>) -> Self {
        Self {
            words,
            top,
            header,
            body,
            constants: OnceCell::new(),
            typedefs: None,
        }
    }

    fn constants(&self) -> &Constants {
        self.constants
            .get_or_init(|| Constants::new(self.words, self.top, self.header, self.body))
    }

    // Static port checks need a single declared dimension. Only host
    // connections may flatten multiple packed dimensions into one bus.
    pub(super) fn bounds(&self, dim: &[&str]) -> Option<(i128, i128)> {
        range_bounds(dim, self.header).or_else(|| {
            if dim.is_empty() || self.body.is_empty() || dim.windows(2).any(|w| w == ["]", "["]) {
                return None;
            }
            self.constants().bounds("", dim)
        })
    }

    pub(super) fn resolve(
        &mut self,
        name: &str,
        kind: &[&str],
        width: usize,
    ) -> Result<(i128, i128)> {
        let (base, dims) = kind.split_at(boundary(kind, &["["]));
        let mismatch = || format!("COSIM-WIDTH: host width mismatch on {name}");
        let top = self.top;
        let unresolved = || format!("COSIM-WIDTH: unresolved range on host port {top}.{name}");
        let bounds = if dims.is_empty() {
            (0, 0)
        } else {
            range_bounds(dims, self.header)
                .or_else(|| self.constants().bounds("", dims))
                .ok_or_else(|| {
                    format!(
                        "COSIM-WIDTH: unresolved range {} on {top}.{name}",
                        dims.concat()
                    )
                })?
        };
        let count = bounds
            .0
            .abs_diff(bounds.1)
            .checked_add(1)
            .ok_or_else(mismatch)?;
        let bits = width as u128;
        if logic_kind(base) {
            if count != bits {
                return Err(mismatch().into());
            }
            return Ok(bounds);
        }
        let key = match base {
            [prefix @ .., pkg, ":", ":", symbol] if logic_kind(prefix) => (*pkg, *symbol),
            [prefix @ .., symbol] if logic_kind(prefix) => ("", *symbol),
            _ => return Err(unresolved().into()),
        };
        let types = match &self.typedefs {
            Some(types) => types,
            None => self.typedefs.insert(host_types(self.words, top)?),
        };
        // A packed array of vectors connects as one flat vector. Resolve
        // the element in its defining package, even for an imported alias.
        let element = match types.get(&key).cloned() {
            Some(SignalType::Logic) if count == bits => return Ok(bounds),
            Some(SignalType::Packed(dim, scope)) => {
                let known = range_bounds(dim, &[]).or_else(|| self.constants().bounds(scope?, dim));
                match known {
                    Some((left, right)) if !dims.is_empty() || (right == 0 && left >= 0) => {
                        Some(left.abs_diff(right).checked_add(1).ok_or_else(mismatch)?)
                    }
                    // For a hidden zero-based width, the harness checks
                    // the actual $bits after simulator elaboration.
                    None if matches!(dim, ["[", left @ .., ":", "0", "]"]
                        if !left.is_empty() && !left.contains(&"]") && !oversized_index(left)) =>
                    {
                        None
                    }
                    _ => return Err(unresolved().into()),
                }
            }
            Some(SignalType::Aggregate(_, true)) => None,
            _ => return Err(unresolved().into()),
        };
        if !bits.is_multiple_of(count) || element.is_some_and(|n| n != bits / count) {
            return Err(mismatch().into());
        }
        Ok(((width - 1) as i128, 0))
    }
}

// The top has no overrides. Body declarations are visible only to
// non-ANSI port declarations in that same module.
#[derive(Default)]
struct Constants {
    values: BTreeMap<String, BTreeMap<String, Option<i128>>>,
    imports: [Vec<(String, String)>; 2],
}

impl Constants {
    fn new(words: &[&str], top: &str, header: &[&str], body: &[&str]) -> Self {
        let mut values = Self::default();
        for i in scope_tokens(words, Scope::Observe) {
            match &words[i..] {
                ["module" | "macromodule", "static" | "automatic", name, ..]
                | ["module" | "macromodule", name, ..]
                    if sv_name(name) == top =>
                {
                    break
                }
                ["import", list @ ..] => values.import(0, list),
                ["package", name, ";", rest @ ..] => {
                    let body = &rest[..boundary(rest, &["endpackage"])];
                    values.declare_items(name, body);
                }
                _ => (),
            }
        }
        let mut rest = header;
        while let ["import", list @ ..] = rest {
            values.import(1, list);
            rest = list.get(boundary(list, &[";"]) + 1..).unwrap_or_default();
        }
        if let ["#", "(", params @ .., ")"] = rest {
            values.declare("", params);
        }
        values.declare_items("", body);
        values
    }

    fn declare_items(&mut self, scope: &str, body: &[&str]) {
        for start in module_items(body) {
            match &body[start..] {
                // Only module imports share the header's precedence.
                ["import", list @ ..] if scope.is_empty() => self.import(1, list),
                item @ ["parameter" | "localparam", ..] => {
                    self.declare(scope, &item[..boundary(item, &[";"])]);
                }
                _ => (),
            }
        }
    }

    fn import(&mut self, level: usize, list: &[&str]) {
        for item in fields(&list[..boundary(list, &[";"])]) {
            if let [pkg, ":", ":", symbol] = item {
                self.imports[level].push(((*pkg).into(), (*symbol).into()));
            }
        }
    }

    fn lookup(&self, scope: &str, name: &str) -> Option<i128> {
        let get = |pkg: &str| self.values.get(pkg)?.get(name).copied();
        if let Some(value) = get(scope) {
            return value;
        }
        if !scope.is_empty() {
            return None;
        }
        for imports in self.imports.iter().rev() {
            if let Some((pkg, _)) = imports.iter().find(|(_, symbol)| symbol == name) {
                return get(pkg)?;
            }
            let mut found = None;
            for (pkg, symbol) in imports {
                if symbol == "*" && get(pkg).is_some() {
                    if found.is_some_and(|other| other != pkg) {
                        return None; // Ambiguous wildcard imports.
                    }
                    found = Some(pkg);
                }
            }
            if let Some(pkg) = found {
                return get(pkg)?;
            }
        }
        None
    }

    fn declare(&mut self, scope: &str, tokens: &[&str]) {
        for field in fields(tokens) {
            let field = match field {
                ["parameter" | "localparam", rest @ ..] => rest,
                _ => field,
            };
            let Some(name) = super::declared_name(field) else {
                continue;
            };
            // An unsupported local declaration still shadows a wildcard.
            let value = match field {
                [_, "=", expr @ ..]
                | ["int" | "integer", _, "=", expr @ ..]
                | ["int" | "integer", "signed" | "unsigned", _, "=", expr @ ..] => {
                    self.eval(scope, expr, 0)
                }
                _ => None,
            };
            self.values
                .entry(scope.into())
                .or_default()
                .insert(name.into(), value);
        }
    }

    fn eval(&self, scope: &str, expr: Words<'_>, depth: usize) -> Option<i128> {
        if depth > 64 {
            return None;
        }
        let eval = |part| self.eval(scope, part, depth + 1);
        // Split at the last top-level operator of lowest precedence.
        let ops = ["+", "-", "*", "/", "%", "<"];
        let mut split = None;
        let mut start = 0;
        while start < expr.len() {
            let i = start + boundary(&expr[start..], &ops);
            if i == expr.len() {
                break;
            }
            // The lexer emits one token per punctuation character.
            let (prec, len) = match &expr[i..] {
                ["<", "<", ..] => (1, 2),
                ["<", ..] => return None,
                ["+" | "-", ..] => (2, 1),
                ["*", "*", ..] => (4, 2),
                _ => (3, 1),
            };
            if i > start && split.is_none_or(|(p, _, _)| prec <= p) {
                split = Some((prec, i, len));
            }
            start = i + len;
        }
        if let Some((_, i, len)) = split {
            let (a, b) = (eval(&expr[..i])?, eval(&expr[i + len..])?);
            return match &expr[i..i + len] {
                ["<", "<"] => a.checked_mul(2_i128.checked_pow(b.try_into().ok()?)?),
                ["+"] => a.checked_add(b),
                ["-"] => a.checked_sub(b),
                ["*", "*"] => a.checked_pow(b.try_into().ok()?),
                ["*"] => a.checked_mul(b),
                ["/"] => a.checked_div(b),
                ["%"] => a.checked_rem(b),
                _ => None,
            };
        }
        match expr {
            [word] => word.parse().ok().or_else(|| self.lookup(scope, word)),
            [pkg, ":", ":", name] => self.lookup(pkg, name),
            ["-", rest @ ..] => eval(rest)?.checked_neg(),
            ["+", rest @ ..] => eval(rest),
            ["(", inner @ .., ")"] => eval(inner),
            ["$clog2", "(", inner @ .., ")"] => {
                let n = u128::try_from(eval(inner)?).ok()?;
                Some(i128::from(u128::BITS - n.saturating_sub(1).leading_zeros()))
            }
            _ => None,
        }
    }

    fn bounds(&self, scope: &str, mut dims: Words<'_>) -> Option<(i128, i128)> {
        let mut width = None;
        while let ["[", rest @ ..] = dims {
            let end = boundary(rest, &["]"]);
            let range = &rest[..end];
            let colon = branch_end(range);
            let left = self.eval(scope, &range[..colon], 0)?;
            let right = self.eval(scope, range.get(colon + 1..)?, 0)?;
            dims = rest.get(end + 1..)?;
            if dims.is_empty() && width.is_none() {
                return Some((left, right));
            }
            let bits = i128::try_from(left.abs_diff(right)).ok()?.checked_add(1)?;
            width = Some(bits.checked_mul(width.unwrap_or(1))?);
        }
        // Multiple packed dimensions connect as a single LSB-first vector.
        dims.is_empty().then_some((width? - 1, 0))
    }
}
