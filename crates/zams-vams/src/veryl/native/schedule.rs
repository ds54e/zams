//! Compile combinational dependencies into ordered zero-time delta cycles.
//! Acyclic networks settle in one pass through the layers, even for a chain
//! declared backwards. Reject feedback instead of choosing a history-dependent
//! fixed point or silently imposing an arbitrary iteration limit.
use super::{expr::Kind, mask, Block, Choice, Expr, Result, Signal, Statement, VerylRunner};
use crate::PortDir;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

type Assigned = BTreeMap<usize, u64>;

// In a two-state case over a signal, a complete set of constant labels
// leaves no fall-through path. Count distinct, representable values only.
fn exhaustive(selector: Option<&Expr>, arms: &[(Vec<Expr>, Block)]) -> bool {
    let Some(key) = selector.filter(|e| matches!(e.kind, Kind::Signal(_))) else {
        return false;
    };
    let Some(size) = 1usize.checked_shl(key.width) else {
        return false;
    };
    let labels: BTreeSet<_> = arms
        .iter()
        .flat_map(|(tests, _)| tests)
        .filter_map(|test| test.constant(key.width).ok())
        .filter(|&value| value <= mask(key.width))
        .collect();
    labels.len() == size
}

#[derive(Default)]
struct Flow {
    writes: BTreeMap<usize, usize>,
    reads: BTreeSet<usize>,
}

impl Flow {
    fn read(&mut self, expr: &Expr, assigned: &Assigned, signals: &[Signal]) {
        let mut ids = BTreeSet::new();
        expr.reads(&mut ids);
        self.reads.extend(
            ids.into_iter()
                .filter(|&id| assigned.get(&id) != Some(&mask(signals[id].width))),
        );
    }

    // Bits definitely assigned on entry remain available to later statements.
    // Only bits written on every branch are definite on exit.
    fn visit(&mut self, block: &Block, assigned: &mut Assigned, signals: &[Signal]) {
        for statement in block {
            match statement {
                Statement::Write(target, value) => {
                    self.read(value, assigned, signals);
                    self.writes.insert(target.id, value.line);
                    let offset = match &target.offset {
                        None => 0,
                        Some(Expr {
                            kind: Kind::Literal(index),
                            ..
                        }) => *index,
                        Some(index) => {
                            self.read(index, assigned, signals);
                            continue;
                        }
                    };
                    *assigned.entry(target.id).or_default() |= mask(target.width) << offset;
                }
                Statement::Branch(Choice {
                    selector,
                    arms,
                    otherwise,
                }) => {
                    if let Some(key) = selector {
                        self.read(key, assigned, signals);
                    }
                    for (tests, _) in arms {
                        for test in tests {
                            self.read(test, assigned, signals);
                        }
                    }
                    let fallthrough = !otherwise.is_empty() || !exhaustive(selector.as_ref(), arms);
                    let mut paths = arms
                        .iter()
                        .map(|(_, body)| body)
                        .chain(fallthrough.then_some(otherwise));
                    // Either a branch or the implicit empty fallback is present.
                    let mut common = assigned.clone();
                    self.visit(paths.next().unwrap(), &mut common, signals);
                    for body in paths {
                        let mut path = assigned.clone();
                        self.visit(body, &mut path, signals);
                        for (id, bits) in &mut common {
                            *bits &= path.get(id).copied().unwrap_or_default();
                        }
                    }
                    *assigned = common;
                }
            }
        }
    }
}

pub(super) fn schedule(runner: &mut VerylRunner) -> Result<()> {
    let mut drivers = vec![None; runner.signals.len()];
    let mut lines = vec![0; runner.signals.len()];
    let mut reads = Vec::new();
    let n = runner.comb.len();
    for (i, block) in runner
        .comb
        .iter()
        .chain(runner.ff.iter().map(|ff| &ff.normal))
        .enumerate()
    {
        let mut flow = Flow::default();
        let mut assigned = Assigned::new();
        flow.visit(block, &mut assigned, &runner.signals);
        if i >= n {
            flow.visit(
                &runner.ff[i - n].on_reset,
                &mut Assigned::new(),
                &runner.signals,
            );
        }
        for (id, line) in flow.writes {
            let signal = &runner.signals[id];
            lines[id] = line;
            if drivers[id].replace(i).is_some() {
                return Err(format!("{line}: multiple drivers for {}", signal.name));
            }
            if i < n && assigned.get(&id) != Some(&mask(signal.width)) {
                return Err(format!(
                    "{line}: incomplete combinational assignment to {} would infer a latch",
                    signal.name
                ));
            }
        }
        if i < n {
            reads.push(flow.reads);
        }
    }
    for (id, signal) in runner.signals.iter().enumerate() {
        if drivers[id].is_none()
            && !runner
                .ports
                .get(id)
                .is_some_and(|p| p.direction == PortDir::Input)
        {
            return Err(format!("{}: undriven signal {}", signal.line, signal.name));
        }
    }
    let mut waiting = vec![0; n];
    let mut consumers = vec![Vec::new(); n];
    let mut ready = VecDeque::new();
    for (i, ids) in reads.iter().enumerate() {
        for &id in ids {
            if let Some(driver) = drivers[id].filter(|&j| j < n) {
                waiting[i] += 1;
                consumers[driver].push(i);
            }
        }
        if waiting[i] == 0 {
            ready.push_back(i);
        }
    }
    let mut blocks = std::mem::take(&mut runner.comb);
    while let Some(i) = ready.pop_front() {
        runner.comb.push(std::mem::take(&mut blocks[i]));
        for &j in &consumers[i] {
            waiting[j] -= 1;
            if waiting[j] == 0 {
                ready.push_back(j);
            }
        }
    }
    for (id, driver) in drivers.into_iter().enumerate() {
        if driver.is_some_and(|i| i < n && waiting[i] != 0) {
            let signal = &runner.signals[id];
            return Err(format!(
                "{}: combinational feedback or latch involving {} cannot settle",
                lines[id], signal.name
            ));
        }
    }
    Ok(())
}
