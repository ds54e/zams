//! Shared VCD/FST declarations. Column numbers always refer to the source XWF2.
use super::trace_name;
use crate::Result;
use std::collections::BTreeMap;
use zams_cli::fst::{Decl, Kind};

#[derive(Clone, Copy, Default, PartialEq)]
pub(super) enum TraceLayout {
    #[default]
    Scoped,
    Flat,
}

pub(super) struct Variable {
    name: String,
    /// Use the first source column as the stable VCD identifier.
    pub id: usize,
    pub kind: Kind,
    /// One scalar column or a contiguous bus in MSB-first order.
    pub cols: Vec<usize>,
}

pub(super) struct Layout {
    pub vars: Vec<Variable>,
    mode: TraceLayout,
}

fn indexed(pin: &str) -> Option<(&str, i128)> {
    let (base, index) = pin.strip_suffix(']')?.rsplit_once('[')?;
    // Only canonical decimal suffixes can be packed without losing a name.
    if base.is_empty() || index.starts_with('+') || (index.len() > 1 && index.starts_with('0')) {
        return None;
    }
    let value = index.parse::<i128>().ok()?;
    (value.to_string() == index).then_some((base, value))
}

impl TraceLayout {
    pub fn build(self, labels: &[String], cols: impl IntoIterator<Item = usize>) -> Result<Layout> {
        let mut vars = Vec::new();
        let mut groups = BTreeMap::<_, Vec<_>>::new();
        for col in cols {
            let label = labels[col].as_str();
            let pin = label.strip_prefix("d(").and_then(|s| s.strip_suffix(')'));
            let kind = if pin.is_some() {
                Kind::Wire
            } else {
                Kind::Real
            };
            let mut name = label;
            if self == Self::Scoped {
                if let Some(pin) = pin.filter(|s| !s.is_empty()) {
                    if let Some((base, index)) = indexed(pin) {
                        groups.entry(base).or_default().push((index, col));
                        continue;
                    }
                    name = pin;
                }
            }
            vars.push(Variable {
                name: trace_name(name),
                id: col,
                kind,
                cols: vec![col],
            });
        }
        for (base, mut bits) in groups {
            bits.sort_unstable();
            // Never synthesize unselected bits across a hole in a probe list.
            for run in bits.chunk_by(|a, b| a.0.checked_add(1) == Some(b.0)) {
                // Cosim writes columns in LSB-first order. A contiguous
                // reversed run therefore represents an ascending declaration.
                // Keep numeric ordering for shuffled legacy waveforms.
                let ascending = run.windows(2).all(|pair| pair[1].1 + 1 == pair[0].1);
                let mut cols: Vec<_> = run.iter().map(|&(_, col)| col).collect();
                let (lo, hi) = if ascending {
                    (run[run.len() - 1].0, run[0].0)
                } else {
                    cols.reverse();
                    (run[0].0, run[run.len() - 1].0)
                };
                let (name, kind) = if lo == hi {
                    (format!("{base}[{lo}]"), Kind::Wire)
                } else {
                    (
                        format!("{base}[{hi}:{lo}]"),
                        Kind::Vector(run.len().try_into()?),
                    )
                };
                vars.push(Variable {
                    name: trace_name(&name),
                    id: run.iter().map(|&(_, col)| col).min().unwrap(),
                    kind,
                    cols,
                });
            }
        }
        if self == Self::Scoped {
            vars.sort_unstable_by_key(|var| (var.kind != Kind::Real, var.id));
        }
        Ok(Layout { vars, mode: self })
    }
}

impl Layout {
    pub fn declarations(&self, flat_root: &'static str) -> Vec<Decl<'_>> {
        use Decl::{Scope, Upscope, Var};
        fn module<'a>(decls: &mut Vec<Decl<'a>>, scope: &'static str, vars: &'a [Variable]) {
            decls.push(Scope(scope));
            decls.extend(vars.iter().map(|v| Var(&v.name, v.kind)));
            decls.push(Upscope);
        }
        let mut decls = Vec::new();
        if self.mode == TraceLayout::Flat {
            module(&mut decls, flat_root, &self.vars);
        } else {
            let split = self.vars.partition_point(|v| v.kind == Kind::Real);
            let (analog, digital) = self.vars.split_at(split);
            decls.push(Scope("cosim"));
            if !analog.is_empty() {
                module(&mut decls, "analog", analog);
            }
            if !digital.is_empty() {
                module(&mut decls, "digital", digital);
            }
            decls.push(Upscope);
        }
        decls
    }
}
