use super::{
    plant::{Plant, Transient},
    Settings,
};
use crate::Result;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Conversion {
    pub code: u16,
    // Bit i is set if an extra tick was spent resolving SAR bit i.
    pub waits: u16,
}

impl Conversion {
    pub fn ticks(self, s: &Settings) -> u8 {
        s.bits + self.waits.count_ones() as u8
    }
}

// Each leaf stores a whole conversion and the constraints on the policy word
// along that physical trajectory. An unvisited observation imposes no constraint.
struct Leaf {
    mask: u8,
    actions: u8,
    result: Conversion,
}

#[derive(Clone, Copy, Default)]
struct Branch {
    result: Conversion,
    node: u8,
    mask: u8,
    actions: u8,
}

fn explore(
    s: &Settings,
    sim: &mut Transient,
    bit: u8,
    branch: Branch,
    leaves: &mut Vec<Leaf>,
) -> Result<()> {
    let in_window = bit < s.window;
    let trial = branch.result.code | (1 << bit);
    let mark = sim.sim.snapshot()?;
    for wait in 0..=u8::from(in_window) {
        let mut child = branch;
        if in_window {
            child.mask |= 1 << branch.node;
        }
        if wait == 1 {
            sim.sim.restore(&mark)?;
            child.actions |= 1 << branch.node;
            child.result.waits |= 1 << bit;
        }
        let ticks = child.result.ticks(s) - bit;
        let high = sim.sample(s, trial, ticks)?;
        if high {
            child.result.code = trial;
        }
        if in_window {
            child.node = 2 * branch.node + 1 + u8::from(high);
        }
        if bit == 0 {
            leaves.push(Leaf {
                mask: child.mask,
                actions: child.actions,
                result: child.result,
            });
        } else {
            explore(s, sim, bit - 1, child, leaves)?;
        }
    }
    Ok(())
}

// Independent exhaustive reference. Every (policy, input) starts from DC,
// traverses the SAR from its MSB and decodes the observed suffix directly.
pub(super) fn cold(s: &Settings, plant: &Plant, input: f64, policy: u8) -> Result<Conversion> {
    let mut sim = plant.cold(s, input)?;
    let mut result = Conversion::default();
    let mut ticks = 0;
    for bit in (0..s.bits).rev() {
        let trial = result.code | (1 << bit);
        ticks += 1;
        if bit < s.window {
            let depth = s.window - bit - 1;
            let first = (1u32 << depth) - 1;
            let history = (u32::from(result.code) >> (bit + 1)) & first;
            if policy & (1 << (first + history)) != 0 {
                ticks += 1;
                result.waits |= 1 << bit;
            }
        }
        if sim.sample(s, trial, ticks)? {
            result.code = trial;
        }
    }
    Ok(result)
}

#[derive(Clone, Copy, Default)]
pub(super) struct Score {
    pub max_error: u16,
    pub worst_ticks: u8,
}
impl Score {
    pub fn add(&mut self, s: &Settings, input: f64, run: Conversion) {
        self.max_error = self.max_error.max(run.code.abs_diff(s.ideal(input)));
        self.worst_ticks = self.worst_ticks.max(run.ticks(s));
    }
    pub fn feasible(self, s: &Settings) -> bool {
        self.max_error <= 1 && self.worst_ticks <= s.bits + s.budget
    }
}

pub(super) fn evaluate(s: &Settings, plant: &Plant, inputs: &[f64]) -> Result<Vec<Score>> {
    let mut scores = vec![Score::default(); 1 << ((1 << s.window) - 1)];
    for &input in inputs {
        let mut tree = plant.cold(s, input)?;
        let mut leaves = Vec::new();
        explore(s, &mut tree, s.bits - 1, Branch::default(), &mut leaves)?;
        for (policy, score) in scores.iter_mut().enumerate() {
            let policy = policy as u8;
            let mut matching = leaves.iter().filter(|l| policy & l.mask == l.actions);
            let leaf = matching.next().ok_or("incomplete rescue policy tree")?;
            let reference = cold(s, plant, input, policy)?;
            if matching.next().is_some() || leaf.result != reference {
                return Err(format!("rescue tree/cold-start disagreement at input {input:e}, policy {policy}: {:?} vs {reference:?}", leaf.result).into());
            }
            score.add(s, input, leaf.result);
        }
    }
    Ok(scores)
}
