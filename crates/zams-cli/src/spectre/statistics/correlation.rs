//! Compile overlapping correlate statements into independent connected components.
//! Each component owns a canonical coordinate order and one joint rejection stream.
use super::*;
use std::{
    cell::{Cell, OnceCell, RefCell},
    collections::BTreeSet,
};

pub(super) struct Correlation {
    devices: Option<Vec<String>>,
    params: Option<Vec<String>>,
    mismatch: bool,
    cc: Coefficient,
    origin: SourceLine,
}

enum Coefficient {
    Constant(f64),
    Expression(String),
}

impl Parser<'_> {
    pub(super) fn correlate(&mut self, group: Option<&str>) -> Result<Correlation> {
        let origin = self.tokens[self.i - 1].1.clone();
        let mut devices = None;
        let mut params = None;
        let mut cc = None;
        while self.tokens.get(self.i + 1).is_some_and(|t| t.0 == "=") {
            let option = self.word()?;
            self.expect("=")?;
            match option {
                "dev" | "param" => {
                    self.expect("[")?;
                    let mut list = BTreeSet::new();
                    let mut members = Vec::new();
                    while self.peek() != Some("]") {
                        if matches!(self.peek(), None | Some("{" | "}" | "[" | "=")) {
                            return Err(error(format!(
                                "{origin}: expected ] in correlate {option} list"
                            )));
                        }
                        members.push(self.word()?);
                    }
                    self.expect("]")?;
                    // Commas separate list members, but also occur inside
                    // expressions elsewhere in the statistics block.
                    for group in members.join(" ").split(',') {
                        if group.trim().is_empty() {
                            return Err(error(format!(
                                "{origin}: empty correlate {option} member"
                            )));
                        }
                        for name in group.split_whitespace() {
                            if !list.insert(name.to_ascii_lowercase()) {
                                return Err(error(format!(
                                    "{origin}: invalid or duplicate correlate {option} member {name}"
                                )));
                            }
                        }
                    }
                    let slot = if option == "dev" {
                        &mut devices
                    } else {
                        &mut params
                    };
                    if slot.replace(list.into_iter().collect()).is_some() {
                        return Err(error(format!(
                            "{origin}: empty or duplicate correlate {option}"
                        )));
                    }
                }
                "cc" if cc.is_none() => {
                    let expr = expression(&self.value()?).map_err(|e| located(Some(&origin), e))?;
                    cc = Some(match expr.parse::<f64>() {
                        Ok(value) => Coefficient::Constant(value),
                        Err(_) => {
                            crate::expr::Expr::parse(&expr).map_err(|e| {
                                error(format!("{origin}: invalid correlate cc: {e}"))
                            })?;
                            Coefficient::Expression(expr)
                        }
                    });
                }
                _ => {
                    return Err(error(format!(
                        "{origin}: invalid or duplicate correlate option {option}"
                    )))
                }
            }
        }
        if devices
            .as_ref()
            .or(params.as_ref())
            .is_none_or(|v: &Vec<String>| v.len() < 2)
        {
            return Err(error(format!(
                "{origin}: correlate needs at least two distinct devices or parameters"
            )));
        }
        if group == Some("process") && devices.is_some() {
            return Err(error(format!(
                "{origin}: correlate dev requires mismatch statistics"
            )));
        }
        Ok(Correlation {
            mismatch: group == Some("mismatch") || devices.is_some(),
            devices,
            params,
            cc: cc.ok_or_else(|| error(format!("{origin}: correlate requires cc")))?,
            origin,
        })
    }
}

// The empty path represents a parameter vector (shared process, or per-instance
// mismatch). Explicit paths identify coordinates in cross-instance vectors.
type Member = (String, String);
type Graph<'a> = BTreeMap<Member, BTreeMap<Member, (f64, &'a SourceLine)>>;

fn member_key<'a>(base: DrawKey<'a>, path: Option<&str>, (p, n): &Member) -> DrawKey<'a> {
    let base = base.named("correlate");
    path.map_or(base, |local| {
        base.named(if p.is_empty() { local } else { p })
    })
    .named(n)
}

impl Correlation {
    fn connect<'a>(&'a self, graph: &mut Graph<'a>, members: &[Member], cc: f64) -> Result<()> {
        for (i, a) in members.iter().enumerate() {
            for b in &members[..i] {
                for (from, to) in [(a, b), (b, a)] {
                    let edges = graph.entry(from.clone()).or_default();
                    if let Some((old, _)) = edges.insert(to.clone(), (cc, &self.origin)) {
                        if old != cc {
                            return Err(error(format!(
                                "{}: conflicting correlate cc for {a:?} and {b:?}",
                                self.origin
                            )));
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

pub(super) enum Correlations {
    Fixed(Plans),
    Parameterized(Vec<Correlation>),
}

impl Default for Correlations {
    fn default() -> Self {
        Self::Fixed(Plans::default())
    }
}

impl Correlations {
    pub(super) fn compile(
        laws: &BTreeMap<String, Laws>,
        declarations: Vec<Correlation>,
    ) -> Result<Self> {
        if declarations
            .iter()
            .any(|d| matches!(d.cc, Coefficient::Expression(_)))
        {
            Ok(Self::Parameterized(declarations))
        } else {
            Ok(Self::Fixed(Plans::compile(
                laws,
                &declarations,
                |_| unreachable!(),
            )?))
        }
    }
}

#[derive(Default)]
pub(super) struct Plans {
    process: Groups,
    mismatch: Groups,
    // Check selectors against the instantiated hierarchy after elaboration.
    required: BTreeMap<String, BTreeMap<String, SourceLine>>,
}

impl Plans {
    pub(super) fn compile(
        laws: &BTreeMap<String, Laws>,
        declarations: &[Correlation],
        mut eval: impl FnMut(&str) -> Result<f64>,
    ) -> Result<Self> {
        let mut plans = Self::default();
        let mut process = Graph::new();
        let mut mismatch = Graph::new();
        let paths: BTreeSet<_> = declarations
            .iter()
            .filter_map(|c| c.devices.as_ref())
            .flatten()
            .collect();
        for c in declarations {
            let cc = match &c.cc {
                Coefficient::Constant(cc) => *cc,
                Coefficient::Expression(expr) => {
                    eval(expr).map_err(|e| error(format!("{}: correlate cc: {e}", c.origin)))?
                }
            };
            if !(-1.0..=1.0).contains(&cc) {
                return Err(error(format!(
                    "{}: non-PSD correlation matrix: cc={cc} outside [-1, 1]",
                    c.origin
                )));
            }
            let params: Vec<_> = match &c.params {
                Some(names) => names.iter().collect(),
                None => laws
                    .iter()
                    .filter_map(|(name, l)| l.mismatch.as_ref().map(|_| name))
                    .collect(),
            };
            if params.is_empty() {
                return Err(error(format!(
                    "{}: correlate dev requires mismatch parameters",
                    c.origin
                )));
            }
            for name in &params {
                let law = laws
                    .get(*name)
                    .and_then(|l| if c.mismatch { &l.mismatch } else { &l.process }.as_ref());
                match law.map(|v| v.dist) {
                    None => {
                        return Err(error(format!(
                            "{}: correlate references missing {} vary {name}",
                            c.origin,
                            if c.mismatch { "mismatch" } else { "process" }
                        )))
                    }
                    Some(Dist::Unif) => {
                        return Err(error(format!(
                            "{}: correlate requires gauss or lnorm for {name}",
                            c.origin
                        )))
                    }
                    _ => (),
                }
            }
            if let Some(devices) = &c.devices {
                for name in params {
                    let members = devices
                        .iter()
                        .map(|path| {
                            plans
                                .required
                                .entry(path.clone())
                                .or_default()
                                .insert(name.clone(), c.origin.clone());
                            (path.clone(), name.clone())
                        })
                        .collect::<Vec<_>>();
                    c.connect(&mut mismatch, &members, cc)?;
                }
            } else {
                let graph = if c.mismatch {
                    &mut mismatch
                } else {
                    &mut process
                };
                for path in std::iter::once("").chain(paths.iter().map(|p| p.as_str())) {
                    let members = params
                        .iter()
                        .map(|p| (path.to_owned(), (*p).clone()))
                        .collect::<Vec<_>>();
                    c.connect(graph, &members, cc)?;
                    if !c.mismatch {
                        break;
                    }
                }
            }
        }
        plans.process = Groups::compile(process)?;
        plans.mismatch = Groups::compile(mismatch)?;
        Ok(plans)
    }
}

#[derive(Default)]
struct Groups {
    coordinates: BTreeMap<String, BTreeMap<String, (usize, usize)>>,
    vectors: Vec<Vector>,
}

struct Vector {
    members: Vec<Member>,
    correlations: Vec<Vec<(Member, f64)>>,
    lower: Vec<Vec<f64>>,
    origin: SourceLine,
}

impl Groups {
    fn compile(graph: Graph<'_>) -> Result<Self> {
        let mut result = Self::default();
        let mut remaining: BTreeSet<_> = graph.keys().collect();
        while let Some(first) = remaining.pop_first() {
            let mut pending = vec![first];
            let mut members = Vec::new();
            while let Some(node) = pending.pop() {
                members.push(node.clone());
                pending.extend(graph[node].keys().filter(|n| remaining.remove(*n)));
            }
            members.sort();
            let origin = graph[first].values().next().unwrap().1;
            let lower = cholesky(members.len(), |i, j| {
                graph[&members[i]].get(&members[j]).map_or(0., |e| e.0)
            }).ok_or_else(|| {
                let names = members.iter().map(|(path, name)| if path.is_empty() {
                    name.clone()
                } else {
                    format!("{path}.{name}")
                }).collect::<Vec<_>>().join(", ");
                error(format!("{origin}: non-PSD correlation matrix for [{names}] (not positive semidefinite)"))
            })?;
            for (i, (path, param)) in members.iter().enumerate() {
                result
                    .coordinates
                    .entry(path.clone())
                    .or_default()
                    .insert(param.clone(), (result.vectors.len(), i));
            }
            let correlations = members
                .iter()
                .map(|m| {
                    graph[m]
                        .iter()
                        .map(|(other, &(cc, _))| (other.clone(), cc))
                        .collect()
                })
                .collect();
            result.vectors.push(Vector {
                members,
                correlations,
                lower,
                origin: origin.clone(),
            });
        }
        Ok(result)
    }

    fn coordinate(&self, path: &str, param: &str) -> Option<(&Vector, usize)> {
        let lookup = |path: &str| self.coordinates.get(path)?.get(param);
        let (group, row) = lookup(path).or_else(|| lookup(""))?;
        Some((&self.vectors[*group], *row))
    }
}

pub(crate) fn cholesky(
    n: usize,
    off_diagonal: impl Fn(usize, usize) -> f64,
) -> Option<Vec<Vec<f64>>> {
    let corr = |i, j| if i == j { 1. } else { off_diagonal(i, j) };
    let tol = 8. * f64::EPSILON * n as f64;
    let mut lower: Vec<Vec<f64>> = Vec::with_capacity(n);
    for i in 0..n {
        // Perfectly correlated coordinates must share the same draw exactly.
        // Factoring the second row independently can leave a spurious pivot
        // of order sqrt(epsilon), even for identical correlation rows.
        if let Some((j, sign)) = (0..i).find_map(|j| {
            let cc = corr(i, j);
            (cc.abs() == 1.).then_some((j, cc))
        }) {
            if (0..n).any(|k| (corr(i, k) - sign * corr(j, k)).abs() > 1e-14) {
                return None;
            }
            let mut row: Vec<_> = lower[j].iter().map(|v| sign * v).collect();
            row.resize(i + 1, 0.);
            lower.push(row);
            continue;
        }
        let mut row = Vec::with_capacity(i + 1);
        for (j, other) in lower.iter().enumerate() {
            let mut residual = corr(i, j);
            for (&a, &b) in row.iter().zip(other) {
                residual -= a * b;
            }
            let value = if other[j] == 0. {
                if residual.abs() > tol {
                    return None;
                }
                0.
            } else {
                residual / other[j]
            };
            row.push(value);
        }
        let pivot = row.iter().fold(1., |r, v| r - v * v);
        if !pivot.is_finite() || pivot < -tol {
            return None;
        }
        row.push(pivot.max(0.).sqrt());
        lower.push(row);
    }
    // A singular pivot can round slightly positive. Taking its square
    // root injects noise of order sqrt(epsilon) into exact constraints.
    // Wait for the entire column: a small pivot can still carry a large
    // part of a later coordinate's variance.
    // Preserve a direct 1 - cc² pivot for a nearly perfect pair.
    for j in 2..n {
        let column = &mut lower[j..];
        if column[0][j] > 0.
            && column.iter().all(|row| row[j] * row[j] <= tol)
            && column[0][1..j].iter().any(|&x| x != 0.)
        {
            for row in column {
                row[j] = 0.;
            }
        }
    }
    Some(lower)
}

#[derive(Default)]
struct Draw {
    next_retry: u64,
    values: Vec<f64>,
}

impl Vector {
    fn redraw(&self, draw: &mut Draw, keys: &[DrawKey], limits: &[f64]) -> Result<()> {
        let mut independent = vec![0.; keys.len()];
        draw.values.resize(keys.len(), 0.);
        loop {
            if draw.next_retry == 1_000_000 {
                draw.values.clear();
                return Err(error(format!(
                    "{}: correlate vector truncation exhausted one million draws for {:?}",
                    self.origin, self.members
                )));
            }
            for (z, key) in independent.iter_mut().zip(keys) {
                *z = key.normal(draw.next_retry);
            }
            draw.next_retry += 1;
            for (x, coefficients) in draw.values.iter_mut().zip(&self.lower) {
                *x = coefficients
                    .iter()
                    .zip(&independent)
                    .map(|(a, b)| a * b)
                    .sum();
            }
            if draw.values.iter().zip(limits).all(|(z, t)| z.abs() <= *t) {
                return Ok(());
            }
        }
    }
}

/// A trial is owned by a single MC run and sweep point. A late, instance-local
/// cutoff can invalidate a vector already used in a sibling. Replay elaboration
/// with the replacement vector, preserving every other component's draw stream.
pub(crate) struct Trial<'a> {
    pub(crate) stats: &'a Statistics,
    pub(crate) variation: Variation,
    bound: OnceCell<Plans>,
    cutoffs: RefCell<BTreeMap<String, BTreeMap<String, f64>>>,
    process_cutoffs: RefCell<BTreeMap<String, f64>>,
    draws: RefCell<BTreeMap<u64, Draw>>,
    rejected: Cell<bool>,
}

impl<'a> Trial<'a> {
    pub(crate) fn new(stats: &'a Statistics, variation: Variation) -> Self {
        Self {
            stats,
            variation,
            bound: OnceCell::new(),
            cutoffs: RefCell::default(),
            process_cutoffs: RefCell::default(),
            draws: Default::default(),
            rejected: Cell::new(false),
        }
    }

    pub(crate) fn replay<T>(&self, mut elaborate: impl FnMut() -> Result<T>) -> Result<T> {
        // Every rejection consumes a candidate in Vector::redraw. Its counter
        // survives replay and bounds each vector independently, including
        // cutoffs that cannot be evaluated until after a draw.
        loop {
            let result = elaborate();
            if !self.rejected.replace(false) {
                return result;
            }
        }
    }

    pub(crate) fn bind_coefficients(&self, eval: impl FnMut(&str) -> Result<f64>) -> Result<()> {
        if let Correlations::Parameterized(declarations) = &self.stats.correlations {
            if self.bound.get().is_none() {
                let plans = Plans::compile(&self.stats.laws, declarations, eval)?;
                self.bound.get_or_init(|| plans);
            }
        }
        Ok(())
    }

    // Bind only cutoffs known to be independent of the random candidate.
    // They share the literal cutoff's joint rejection stream and retry budget.
    pub(crate) fn bind_cutoffs(
        &self,
        path: &str,
        parent: Option<&str>,
        defines: impl Fn(&str) -> bool,
        mut resolve: impl FnMut(&str, Option<f64>) -> Option<f64>,
    ) {
        let mut cutoffs = self.cutoffs.borrow_mut();
        if cutoffs.contains_key(path)
            || (self.plans().process.vectors.is_empty() && self.plans().mismatch.vectors.is_empty())
        {
            return;
        }
        let inherited = parent.and_then(|p| cutoffs.get(p));
        let mut bound = BTreeMap::new();
        for laws in self.stats.laws.values() {
            for law in laws.process.iter().chain(&laws.mismatch) {
                let expr = &law.truncate;
                if expr.parse::<f64>().is_ok() || bound.contains_key(expr) {
                    continue;
                }
                let outer = inherited.and_then(|m| m.get(expr)).copied();
                if let Some(value) = resolve(expr, outer) {
                    bound.insert(expr.clone(), value);
                }
            }
        }
        // A process draw is shared, but its cutoff is evaluated where the
        // varied parameter is defined. An unrelated outer definition of the
        // same cutoff expression must not discard candidates for this row.
        let mut process = self.process_cutoffs.borrow_mut();
        for (name, laws) in &self.stats.laws {
            if let Some(&limit) = laws
                .process
                .as_ref()
                .filter(|_| defines(name))
                .and_then(|law| bound.get(&law.truncate))
            {
                process.entry(name.clone()).or_insert(limit);
            }
        }
        cutoffs.insert(path.into(), bound);
    }

    fn plans(&self) -> &Plans {
        match &self.stats.correlations {
            Correlations::Fixed(plans) => plans,
            Correlations::Parameterized(_) => self.bound.get().expect("coefficients bound at root"),
        }
    }

    pub(crate) fn required(&self) -> &BTreeMap<String, BTreeMap<String, SourceLine>> {
        &self.plans().required
    }

    fn check_limit(&self, draw: &mut Draw, row: usize, limit: f64) -> Result<f64> {
        if draw.values[row].abs() > limit {
            // The limit may depend on the candidate. Re-evaluate it when
            // replaying the hierarchy with the next joint draw.
            draw.values.clear();
            self.rejected.set(true);
            return Err("retry correlated vector".into());
        }
        Ok(draw.values[row])
    }

    // A parameter vector may include a coordinate with no nominal value
    // in this instance. Its local cutoff still constrains the other rows,
    // even when only the sampled caller can supply the cutoff expression.
    pub(crate) fn check_unbound_cutoffs(
        &self,
        path: &str,
        seed: DrawKey,
        sampled: &BTreeMap<String, f64>,
        mut eval: impl FnMut(&str) -> Option<f64>,
    ) -> Result<()> {
        let groups = &self.plans().mismatch;
        if groups.vectors.is_empty() || self.draws.borrow().is_empty() {
            return Ok(());
        }
        for (name, laws) in &self.stats.laws {
            if sampled.contains_key(name) {
                continue;
            }
            let Some((vector, row)) = groups.coordinate(path, name) else {
                continue;
            };
            let law = laws.mismatch.as_ref().unwrap();
            if law.truncate.parse::<f64>().is_ok() {
                continue;
            }
            let key = member_key(seed.named("mismatch"), Some(path), &vector.members[0]);
            if !self.draws.borrow().contains_key(&key.0) {
                continue;
            }
            let Some(limit) = eval(&law.truncate) else {
                continue;
            };
            let mut draws = self.draws.borrow_mut();
            let Some(draw) = draws.get_mut(&key.0).filter(|d| !d.values.is_empty()) else {
                continue;
            };
            if limit == 0. {
                return Err(error(format!("{}: zero truncation limit", law.origin)));
            }
            if limit > 0. {
                self.check_limit(draw, row, limit)?;
            }
        }
        Ok(())
    }

    pub(crate) fn draw(
        &self,
        name: &str,
        instance: Option<(&str, f64)>,
        law: &Vary,
        nominal: f64,
        seed: DrawKey,
        eval: &mut impl FnMut(&str) -> Result<f64>,
    ) -> Result<f64> {
        if self.rejected.get() {
            return Err("retry correlated vector".into());
        }
        let (path, multiplier) = instance.map_or((None, 1.), |(p, m)| (Some(p), m));
        let (groups, base) = match path {
            Some(_) => (&self.plans().mismatch, seed.named("mismatch")),
            None => (&self.plans().process, seed.named("process")),
        };
        let scalar = path.map_or(base, |p| base.named(p)).named(name);
        let path_name = path.unwrap_or("");
        let coordinate = groups.coordinate(path_name, name);
        if let Some(z) = scalar.frozen_value() {
            if let Some((vector, row)) = coordinate {
                for ((p, n), cc) in &vector.correlations[row] {
                    let peer = path
                        .map_or(base, |_| {
                            base.named(if p.is_empty() { path_name } else { p })
                        })
                        .named(n);
                    scalar.correlate(peer, *cc);
                }
            }
            return law.draw(nominal, multiplier, scalar, eval, |_| Ok(z));
        }
        let Some((vector, row)) = coordinate else {
            return law.draw(nominal, multiplier, scalar, eval, |limit| {
                Ok(normal::truncated(scalar.uniform(), limit))
            });
        };
        let key = |member: &Member| member_key(base, path, member);
        law.draw(nominal, multiplier, scalar, eval, |limit| {
            let mut draws = self.draws.borrow_mut();
            let draw = draws.entry(key(&vector.members[0]).0).or_default();
            if draw.values.is_empty() {
                let keys = vector.members.iter().map(key).collect::<Vec<_>>();
                let limits = vector
                    .members
                    .iter()
                    .map(|(device, name)| {
                        let laws = &self.stats.laws[name];
                        let law = if path.is_some() {
                            &laws.mismatch
                        } else {
                            &laws.process
                        };
                        let expr = &law.as_ref().unwrap().truncate;
                        let scope = if device.is_empty() { path_name } else { device };
                        expr.parse::<f64>()
                            .ok()
                            .or_else(|| {
                                if path.is_none() {
                                    self.process_cutoffs.borrow().get(name).copied()
                                } else {
                                    self.cutoffs.borrow().get(scope)?.get(expr).copied()
                                }
                            })
                            .filter(|v| *v > 0.)
                            .unwrap_or(f64::INFINITY)
                    })
                    .collect::<Vec<_>>();
                vector.redraw(draw, &keys, &limits)?;
            }
            self.check_limit(draw, row, limit)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn statistics(text: &str) -> Result<Statistics> {
        let mut lines = vec![Line {
            text: text.into(),
            spice: false,
            origin: SourceLine {
                file: std::path::Path::new("joint.scs").into(),
                line: 1,
            },
            inline: None,
            primary: false,
            outer: None,
        }];
        Ok(Statistics::take(&mut lines)?.unwrap())
    }

    #[test]
    fn small_pivot_can_carry_a_later_correlation() {
        let rho = 1. - f64::EPSILON;
        let residual = (1. - rho * rho).sqrt();
        let pair = cholesky(2, |_, _| rho).unwrap();
        assert_eq!(pair[1][1], residual);
        // After an unrelated first row, b = rho*a + residual*c,
        // where a and c are independent.
        let lower = cholesky(4, |i, j| match (i, j) {
            (2, 1) => rho,
            (3, 2) => residual,
            _ => 0.,
        })
        .unwrap();
        assert_eq!(lower[2][2] * lower[3][2], residual);
        assert_eq!(lower[3][3], 0.);
    }

    #[test]
    fn perfect_correlation_after_a_partial_correlation_is_exact() -> Result<()> {
        for sign in [-1., 1.] {
            let stats = statistics(&format!(
                "statistics {{ process {{ vary a dist=gauss std=1 vary b dist=gauss std=1 vary c dist=gauss std=1 }}
                 correlate param=[a b] cc=.25 correlate param=[a c] cc={} correlate param=[b c] cc={sign} }}",
                0.25 * sign
            ))?;
            for run in 0..32 {
                let trial = Trial::new(&stats, Variation::Process);
                let draw = |n| {
                    trial.draw(
                        n,
                        None,
                        stats.laws(n).unwrap().process.as_ref().unwrap(),
                        0.,
                        DrawKey::new(42, run),
                        &mut |s| Ok(s.parse()?),
                    )
                };
                assert_eq!(draw("b")? - sign * draw("c")?, 0.);
            }
        }
        Ok(())
    }

    #[test]
    fn impossible_expression_cutoff_bounds_elaboration_work() -> Result<()> {
        let stats = statistics(
            "statistics { process { vary a dist=gauss std=1 vary b dist=gauss std=1 truncate tr=tiny }
                          correlate param=[a b] cc=0 }",
        )?;
        let trial = Trial::new(&stats, Variation::Process);
        let mut attempts = 0;
        let result = trial.replay(|| {
            attempts += 1;
            trial.draw(
                "a",
                None,
                stats.laws("a").unwrap().process.as_ref().unwrap(),
                0.,
                DrawKey::new(42, 0),
                &mut |s| {
                    if s == "tiny" {
                        Ok(1e-100)
                    } else {
                        Ok(s.parse()?)
                    }
                },
            )
        });
        assert!(result
            .unwrap_err()
            .to_string()
            .contains("truncation exhausted one million draws"));
        // The final call detects exhaustion before generating another vector.
        assert_eq!(attempts, 1_000_001);
        Ok(())
    }

    #[test]
    fn expression_cutoff_is_recomputed_for_each_candidate() -> Result<()> {
        let stats = statistics(
            "statistics { process { vary p dist=gauss std=1 truncate tr=-1 }
                          process { vary q dist=gauss std=1 truncate tr=abs(p) }
                          correlate param=[p q] cc=0 }",
        )?;
        for run in 0..128 {
            let seed = DrawKey::new(42, run);
            let key = seed.named("process").named("correlate");
            let expected = (0..)
                .map(|retry| ["p", "q"].map(|n| key.named(n).normal(retry)))
                .find(|[p, q]| q.abs() <= p.abs())
                .unwrap();
            let trial = Trial::new(&stats, Variation::Process);
            let actual = trial.replay(|| {
                let law = |n| stats.laws(n).unwrap().process.as_ref().unwrap();
                let p = trial.draw("p", None, law("p"), 0., seed, &mut |s| Ok(s.parse()?))?;
                let q = trial.draw("q", None, law("q"), 0., seed, &mut |s| {
                    if s == "abs(p)" {
                        Ok(p.abs())
                    } else {
                        Ok(s.parse()?)
                    }
                })?;
                Ok([p, q])
            })?;
            assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
        }
        Ok(())
    }

    #[test]
    fn overlapping_pairs_use_the_first_jointly_accepted_vector() -> Result<()> {
        // R has two off-diagonal pairs, (p,q) and (q,r), both with cc=.5.
        // Build the reference factor explicitly and check the retry counter.
        let stats = statistics(
            "statistics { process { vary r dist=gauss std=1 vary p dist=gauss std=1 vary q dist=gauss std=1 }
              correlate param=[q r] cc=.5 correlate param=[q p] cc=.5 truncate tr=.8 }",
        )?;
        let l22 = 0.75_f64.sqrt();
        let l32 = 0.5 / l22;
        let l33 = (1. - l32 * l32).sqrt();
        let mut retried = false;
        for run in 0..128 {
            let seed = DrawKey::new(42, run);
            let trial = Trial::new(&stats, Variation::Process);
            let key = seed.named("process").named("correlate");
            let expected = (0..)
                .find_map(|retry| {
                    let [a, b, c] = ["p", "q", "r"].map(|n| key.named(n).normal(retry));
                    let candidate = [a, 0.5 * a + l22 * b, l32 * b + l33 * c];
                    if candidate.iter().all(|v| v.abs() <= 0.8) {
                        retried |= retry > 0;
                        Some(candidate)
                    } else {
                        None
                    }
                })
                .unwrap();
            for (name, z) in ["p", "q", "r"].into_iter().zip(expected) {
                let law = stats.laws(name).unwrap().process.as_ref().unwrap();
                let actual = trial.draw(name, None, law, 0., seed, &mut |s| Ok(s.parse()?))?;
                assert_eq!(actual.to_bits(), z.to_bits());
            }
        }
        assert!(retried);
        Ok(())
    }
}
