#![forbid(unsafe_code)]

use super::{
    plant::{Plant, PreparedInput, Transient},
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

// Replay always gets an independent, uncached conversion.
pub(super) fn cold(s: &Settings, plant: &Plant, input: f64, policy: u8) -> Result<Conversion> {
    let mut sim = plant.prepare(s, input)?.into_transient()?;
    Ok(run_cold(s, &mut sim, policy)?.result)
}

// Decode the observed suffix directly, independently of the branching tree.
fn run_cold(s: &Settings, sim: &mut Transient, policy: u8) -> Result<Leaf> {
    let mut result = Conversion::default();
    let mut visited = 0;
    let mut ticks = 0;
    for bit in (0..s.bits).rev() {
        let trial = result.code | (1 << bit);
        ticks += 1;
        if bit < s.window {
            let depth = s.window - bit - 1;
            let first = (1u32 << depth) - 1;
            let history = (u32::from(result.code) >> (bit + 1)) & first;
            let action = 1 << (first + history);
            visited |= action;
            if policy & action != 0 {
                ticks += 1;
                result.waits |= 1 << bit;
            }
        }
        if sim.sample(s, trial, ticks)? {
            result.code = trial;
        }
    }
    Ok(Leaf {
        mask: visited,
        actions: policy & visited,
        result,
    })
}

struct ColdMemo<'a> {
    settings: &'a Settings,
    input: &'a PreparedInput,
    runs: Vec<Leaf>,
}

impl<'a> ColdMemo<'a> {
    fn new(settings: &'a Settings, input: &'a PreparedInput) -> Self {
        Self {
            settings,
            input,
            runs: Vec::with_capacity(1 << settings.window),
        }
    }

    fn get(&mut self, policy: u8) -> Result<Conversion> {
        // Agreement at every visited node reproduces the same waits, hence
        // the same samples and next nodes. Never infer this mask from explore.
        if let Some(run) = self.runs.iter().find(|r| policy & r.mask == r.actions) {
            return Ok(run.result);
        }
        let run = run_cold(self.settings, &mut self.input.cold()?, policy)?;
        let result = run.result;
        self.runs.push(run);
        Ok(result)
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Score {
    pub max_error: u16,
    pub worst_ticks: u8,
}
impl Score {
    pub fn add(&mut self, s: &Settings, input: f64, run: Conversion) {
        self.add_code(s, s.ideal(input), run);
    }
    fn add_code(&mut self, s: &Settings, ideal: u16, run: Conversion) {
        self.max_error = self.max_error.max(run.code.abs_diff(ideal));
        self.worst_ticks = self.worst_ticks.max(run.ticks(s));
    }
    pub fn feasible(self, s: &Settings) -> bool {
        self.max_error <= 1 && self.worst_ticks <= s.bits + s.budget
    }
}

pub(super) fn evaluate(s: &Settings, plant: &Plant, inputs: &[f64]) -> Result<Vec<Score>> {
    let mut scores = vec![Score::default(); 1 << ((1 << s.window) - 1)];
    for &input in inputs {
        let prepared = plant.prepare(s, input)?;
        let mut leaves = Vec::with_capacity(1 << s.window);
        explore(
            s,
            &mut prepared.cold()?,
            s.bits - 1,
            Branch::default(),
            &mut leaves,
        )?;
        let mut memo = ColdMemo::new(s, &prepared);
        let ideal = s.ideal(input);
        for (policy, score) in scores.iter_mut().enumerate() {
            let policy = policy as u8;
            let mut matching = leaves.iter().filter(|l| policy & l.mask == l.actions);
            let leaf = matching.next().ok_or("incomplete rescue policy tree")?;
            let reference = memo.get(policy)?;
            if matching.next().is_some() || leaf.result != reference {
                return Err(format!("rescue tree/cold-start disagreement at input {input:e}, policy {policy}: {:?} vs {reference:?}", leaf.result).into());
            }
            score.add_code(s, ideal, leaf.result);
        }
    }
    Ok(scores)
}

#[test]
fn memoized_policies_match_exhaustive_cold_starts() -> Result<()> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/rescue_rc.sp");
    let inputs = [0.190625, 0.621875];
    for (window, count) in [(1, 2), (2, 8), (3, 128)] {
        let s = Settings {
            window,
            ..Settings::parse(&Default::default())?
        };
        let plant = Plant::load(&path, &s)?;
        let mut baseline = vec![Score::default(); count];
        for input in inputs {
            let prepared = plant.prepare(&s, input)?;
            let mut memo = ColdMemo::new(&s, &prepared);
            // Start with all actions set to exercise different representatives
            // from the ascending policy order in evaluate.
            for (word, score) in baseline.iter_mut().enumerate().rev() {
                let policy = word as u8;
                let fresh = cold(&s, &plant, input, policy)?;
                assert_eq!(memo.get(policy)?, fresh, "input {input}, policy {policy}");
                score.add(&s, input, fresh);
            }
            assert_eq!(memo.runs.len(), 1 << window);
            for run in &memo.runs {
                assert_eq!(run.mask.count_ones(), u32::from(window));
            }
        }
        let candidate = evaluate(&s, &plant, &inputs)?;
        assert_eq!(candidate.len(), count);
        for (a, b) in baseline.iter().zip(candidate) {
            assert_eq!((a.max_error, a.worst_ticks), (b.max_error, b.worst_ticks));
        }
    }
    Ok(())
}
