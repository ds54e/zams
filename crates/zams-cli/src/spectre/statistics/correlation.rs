//! Compile overlapping correlate statements into independent connected components.
//! Each component owns a canonical coordinate order and one joint rejection stream.
use super::*;
use std::{
    cell::{Cell, Ref, RefCell},
    collections::BTreeSet,
    sync::Arc,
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
                            let parsed = crate::expr::Expr::parse(&expr).map_err(|e| {
                                error(format!("{origin}: invalid correlate cc: {e}"))
                            })?;
                            if parsed.independent(false) {
                                Coefficient::Constant(parsed.constant_value().map_err(|_| {
                                    error(format!("{origin}: non-finite correlate cc"))
                                })?)
                            } else {
                                Coefficient::Expression(expr)
                            }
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
type Edges<'a> = BTreeMap<Member, (f64, &'a SourceLine)>;

#[derive(Default)]
struct Graph<'a> {
    edges: BTreeMap<Member, Edges<'a>>,
    unbound: BTreeSet<Member>,
}

fn member_name((path, name): &Member) -> String {
    if path.is_empty() {
        name.clone()
    } else {
        format!("{path}.{name}")
    }
}

fn member_key<'a>(base: DrawKey<'a>, path: Option<&str>, (p, n): &Member) -> DrawKey<'a> {
    let base = base.named("correlate");
    path.map_or(base, |local| {
        base.named(if p.is_empty() { local } else { p })
    })
    .named(n)
}

impl Correlation {
    fn connect<'a>(
        &'a self,
        graph: &mut Graph<'a>,
        members: &[Member],
        cc: Option<f64>,
    ) -> Result<()> {
        let Some(cc) = cc else {
            graph.unbound.extend(members.iter().cloned());
            return Ok(());
        };
        // The variance of the sum of an equicorrelated list cannot be negative.
        if members.len() > 2 && cc < -1. / (members.len() - 1) as f64 {
            return Err(error(format!(
                "{}: non-PSD correlation matrix: cc={cc} for {} members",
                self.origin,
                members.len()
            )));
        }
        for (i, a) in members.iter().enumerate() {
            for b in &members[..i] {
                for (from, to) in [(a, b), (b, a)] {
                    let edges = graph.edges.entry(from.clone()).or_default();
                    let (old, first) = edges.entry(to.clone()).or_insert((cc, &self.origin));
                    if *old != cc {
                        return Err(error(format!(
                            "{}: conflicting correlate cc for [{}, {}] (first at {first})",
                            self.origin,
                            member_name(b),
                            member_name(a)
                        )));
                    }
                }
            }
        }
        Ok(())
    }
}

#[derive(Default)]
pub(super) struct Correlations {
    process: Plan,
    mismatch: Plan,
}

impl Correlations {
    pub(super) fn compile(
        laws: &BTreeMap<String, Laws>,
        declarations: Vec<Correlation>,
    ) -> Result<Self> {
        let (mismatch, process) = declarations.into_iter().partition(|c| c.mismatch);
        Ok(Self {
            process: Plan::compile(laws, process)?,
            mismatch: Plan::compile(laws, mismatch)?,
        })
    }
}

enum Plan {
    Fixed(Arc<Compiled>),
    Parameterized(Vec<Correlation>),
}

impl Default for Plan {
    fn default() -> Self {
        Self::Fixed(Arc::default())
    }
}

impl Plan {
    fn compile(laws: &BTreeMap<String, Laws>, declarations: Vec<Correlation>) -> Result<Self> {
        // Validate selectors, literal pairs and complete components even on
        // nominal reads where no trial will ever bind an expression.
        let compiled = Compiled::compile(laws, &declarations, |_| Ok(None))?;
        if declarations
            .iter()
            .any(|d| matches!(d.cc, Coefficient::Expression(_)))
        {
            Ok(Self::Parameterized(declarations))
        } else {
            Ok(Self::Fixed(Arc::new(compiled)))
        }
    }

    fn bind(
        &self,
        laws: &BTreeMap<String, Laws>,
        bound: &RefCell<Option<Arc<Compiled>>>,
        mut eval: impl FnMut(&str) -> Result<f64>,
    ) -> Result<()> {
        if let Self::Parameterized(declarations) = self {
            if bound.borrow().is_none() {
                let compiled = Compiled::compile(laws, declarations, |s| eval(s).map(Some))?;
                *bound.borrow_mut() = Some(Arc::new(compiled));
            }
        }
        Ok(())
    }

    fn initial(&self) -> RefCell<Option<Arc<Compiled>>> {
        RefCell::new(match self {
            Self::Fixed(plan) => Some(plan.clone()),
            Self::Parameterized(_) => None,
        })
    }
}

type Required = BTreeMap<String, BTreeMap<String, SourceLine>>;

#[derive(Default)]
struct Compiled {
    groups: Groups,
    // Check selectors against the instantiated hierarchy after elaboration.
    required: Required,
}

impl Compiled {
    fn compile(
        laws: &BTreeMap<String, Laws>,
        declarations: &[Correlation],
        mut eval: impl FnMut(&str) -> Result<Option<f64>>,
    ) -> Result<Self> {
        let mut required = Required::new();
        let mut graph = Graph::default();
        let paths: BTreeSet<_> = declarations
            .iter()
            .filter_map(|c| c.devices.as_ref())
            .flatten()
            .collect();
        for c in declarations {
            let cc = match &c.cc {
                Coefficient::Constant(cc) => Some(*cc),
                Coefficient::Expression(expr) => {
                    eval(expr).map_err(|e| error(format!("{}: correlate cc: {e}", c.origin)))?
                }
            };
            if let Some(cc) = cc.filter(|v| !(-1.0..=1.0).contains(v)) {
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
                            required
                                .entry(path.clone())
                                .or_default()
                                .entry(name.clone())
                                .or_insert_with(|| c.origin.clone());
                            (path.clone(), name.clone())
                        })
                        .collect::<Vec<_>>();
                    c.connect(&mut graph, &members, cc)?;
                }
            } else {
                for path in std::iter::once("").chain(paths.iter().map(|p| p.as_str())) {
                    let members = params
                        .iter()
                        .map(|p| (path.to_owned(), (*p).clone()))
                        .collect::<Vec<_>>();
                    c.connect(&mut graph, &members, cc)?;
                }
            }
        }
        Ok(Self {
            groups: Groups::compile(graph)?,
            required,
        })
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
        let Graph { edges, unbound } = graph;
        let mut result = Self::default();
        let mut remaining: BTreeSet<_> = edges.keys().collect();
        while let Some(first) = remaining.pop_first() {
            let mut pending = vec![first];
            let mut members = Vec::new();
            while let Some(node) = pending.pop() {
                members.push(node.clone());
                pending.extend(edges[node].keys().filter(|n| remaining.remove(*n)));
            }
            // A missing symbolic edge is not a zero covariance. Only test
            // these components after all their coefficients are known.
            if members.iter().any(|m| unbound.contains(m)) {
                continue;
            }
            members.sort();
            let origin = edges[first]
                .values()
                .next()
                .ok_or("empty correlation component")?
                .1;
            let lower = factor(members.len(), |i, j| {
                edges[&members[i]].get(&members[j]).map_or(0., |e| e.0)
            })
            .map_err(|row| {
                let names = members.iter().map(member_name).collect::<Vec<_>>().join(", ");
                let failed = member_name(&members[row]);
                error(format!("{origin}: non-PSD correlation matrix for [{names}] (not positive semidefinite at {failed})"))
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
                    edges[m]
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

// Near a singularity, subtracting rounded squares from 1 loses the
// conditional variance. Solve Lᵀc = -row and evaluate the variance of
// the prediction error in the original matrix. Errors in the regression
// coefficients enter this quadratic form only to second order.
fn residual_variance(
    lower: &[Vec<f64>],
    row: &[f64],
    corr: &impl Fn(usize, usize) -> f64,
    tol: f64,
) -> f64 {
    let n = row.len();
    let mut c = vec![0_f64; n + 1];
    c[n] = 1.;
    for k in (0..n).rev() {
        if lower[k][k] > tol {
            let rhs = (k + 1..n).fold(row[k], |s, i| c[i].mul_add(lower[i][k], s));
            c[k] = -rhs / lower[k][k];
        }
    }

    // Keep the low parts of both products and additions through cancellation.
    fn dot(c: &[f64], entry: impl Fn(usize) -> f64) -> f64 {
        let (mut sum, mut error) = (0., 0.);
        for (i, &weight) in c.iter().enumerate() {
            let x = entry(i);
            let product = x * weight;
            let next = sum + product;
            let b = next - sum;
            error += (sum - (next - b)) + (product - b) + x.mul_add(weight, -product);
            sum = next;
        }
        sum + error
    }
    dot(&c, |i| dot(&c, |j| corr(i.max(j), i.min(j))))
}

pub(crate) fn cholesky(
    n: usize,
    off_diagonal: impl Fn(usize, usize) -> f64,
) -> Option<Vec<Vec<f64>>> {
    factor(n, off_diagonal).ok()
}

// Report the failing row in canonical member order. The diagonal is
// implicit and even the perfect-correlation path reads only the lower half.
fn factor(
    n: usize,
    off_diagonal: impl Fn(usize, usize) -> f64,
) -> std::result::Result<Vec<Vec<f64>>, usize> {
    let corr = |i: usize, j: usize| {
        if i == j {
            1.
        } else {
            off_diagonal(i.max(j), i.min(j))
        }
    };
    let tol = 8. * f64::EPSILON * n as f64;
    let mut lower: Vec<Vec<f64>> = Vec::with_capacity(n);
    for i in 0..n {
        // Perfectly correlated coordinates must share the same draw exactly.
        // Factoring the second row independently can leave a spurious pivot
        // of order sqrt(epsilon), even for identical correlation rows.
        let mut perfect = None;
        for j in 0..i {
            let cc = corr(i, j);
            if !(-1.0..=1.0).contains(&cc) {
                return Err(i);
            }
            if cc.abs() == 1. {
                perfect = Some((j, cc));
                break;
            }
        }
        if let Some((j, sign)) = perfect {
            // This compares input coefficients, before any factorization
            // roundoff. Copying a row must not erase a distinct covariance.
            if (0..n).any(|k| corr(i, k) != sign * corr(j, k)) {
                return Err(i);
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
            // A diagonal at the noise floor cannot resolve a later
            // covariance. Do not divide a rounding residual by it.
            let value = if other[j] <= tol {
                if residual.abs() > tol {
                    return Err(i);
                }
                0.
            } else {
                residual / other[j]
            };
            row.push(value);
        }
        let mut pivot = row.iter().fold(1., |r, v| r - v * v);
        if i >= 2 && pivot.abs() <= tol {
            pivot = residual_variance(&lower, &row, &corr, tol);
        }
        if !pivot.is_finite() || pivot < -tol {
            return Err(i);
        }
        row.push(pivot.max(0.).sqrt());
        lower.push(row);
    }
    Ok(lower)
}

#[derive(Default)]
struct Draw {
    mismatch: bool,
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
    pub(crate) process_key: Option<DrawKey<'a>>,
    process: RefCell<Option<Arc<Compiled>>>,
    mismatch: RefCell<Option<Arc<Compiled>>>,
    cutoffs: RefCell<BTreeMap<String, BTreeMap<String, f64>>>,
    process_cutoffs: RefCell<BTreeMap<String, f64>>,
    draws: RefCell<BTreeMap<u64, Draw>>,
    rejected: Cell<Option<Variation>>,
    selecting: Cell<bool>,
}

impl<'a> Trial<'a> {
    pub(crate) fn new(stats: &'a Statistics, variation: Variation) -> Self {
        Self {
            stats,
            variation,
            process_key: None,
            process: stats.correlations.process.initial(),
            mismatch: stats.correlations.mismatch.initial(),
            cutoffs: RefCell::default(),
            process_cutoffs: RefCell::default(),
            draws: Default::default(),
            rejected: Cell::new(None),
            selecting: Cell::new(false),
        }
    }

    pub(crate) fn replay<T>(&self, mut elaborate: impl FnMut() -> Result<T>) -> Result<T> {
        // Every rejection consumes a candidate in Vector::redraw. Its counter
        // survives replay and bounds each vector independently, including
        // cutoffs that cannot be evaluated until after a draw.
        loop {
            let result = elaborate();
            let Some(rejected) = self.rejected.take() else {
                return result;
            };
            // A new candidate may select different local declarations.
            self.cutoffs.borrow_mut().clear();
            self.process_cutoffs.borrow_mut().clear();
            // Even a fixed mismatch matrix can have process-dependent
            // cutoffs. Restart its rejection stream with the new process.
            if rejected == Variation::Process {
                if matches!(self.stats.correlations.mismatch, Plan::Parameterized(_)) {
                    self.mismatch.take();
                }
                self.draws.borrow_mut().retain(|_, draw| !draw.mismatch);
            }
        }
    }

    // A guard can itself read a correlated coordinate. Keep its candidate
    // for the selected scope, where the local cutoff is finally available.
    pub(crate) fn guard<T>(&self, select: impl FnOnce() -> Result<T>) -> Result<T> {
        let previous = self.selecting.replace(true);
        let result = select();
        self.selecting.set(previous);
        result
    }

    pub(crate) fn bind_process(&self, eval: impl FnMut(&str) -> Result<f64>) -> Result<()> {
        self.stats
            .correlations
            .process
            .bind(&self.stats.laws, &self.process, eval)
    }

    pub(crate) fn bind_mismatch(&self, eval: impl FnMut(&str) -> Result<f64>) -> Result<()> {
        self.stats
            .correlations
            .mismatch
            .bind(&self.stats.laws, &self.mismatch, eval)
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
            || [
                &self.stats.correlations.process,
                &self.stats.correlations.mismatch,
            ]
            .iter()
            .all(|plan| matches!(plan, Plan::Fixed(p) if p.groups.vectors.is_empty()))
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

    pub(crate) fn required(&self) -> Ref<'_, Required> {
        Ref::map(self.mismatch.borrow(), |plan| {
            &plan
                .as_ref()
                .expect("mismatch coefficients bound at root")
                .required
        })
    }

    fn check_limit(&self, draw: &mut Draw, row: usize, limit: f64) -> Result<f64> {
        if draw.values[row].abs() > limit {
            // The limit may depend on the candidate. Re-evaluate it when
            // replaying the hierarchy with the next joint draw.
            draw.values.clear();
            self.rejected.set(Some(if draw.mismatch {
                Variation::Mismatch
            } else {
                Variation::Process
            }));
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
        let plan = self.mismatch.borrow();
        let groups = &plan
            .as_ref()
            .expect("mismatch coefficients bound at root")
            .groups;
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
        if self.rejected.get().is_some() {
            return Err("retry correlated vector".into());
        }
        let (path, multiplier) = instance.map_or((None, 1.), |(p, m)| (Some(p), m));
        let (plan, base) = match path {
            Some(_) => (self.mismatch.borrow(), seed.named("mismatch")),
            None => (
                self.process.borrow(),
                self.process_key.unwrap_or(seed).named("process"),
            ),
        };
        let scalar = path.map_or(base, |p| base.named(p)).named(name);
        let path_name = path.unwrap_or("");
        let coordinate = plan
            .as_ref()
            .expect("coefficients bound at root")
            .groups
            .coordinate(path_name, name);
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
            return law.draw(nominal, multiplier, scalar, eval, false, |limit| {
                Ok(scalar.latent_normal(z, limit, coordinate.is_some()))
            });
        }
        let Some((vector, row)) = coordinate else {
            return law.draw(nominal, multiplier, scalar, eval, false, |limit| {
                Ok(normal::truncated(scalar.uniform(), limit))
            });
        };
        let key = |member: &Member| member_key(base, path, member);
        let defer = self.selecting.get() && law.truncate.parse::<f64>().is_err();
        law.draw(nominal, multiplier, scalar, eval, defer, |limit| {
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
                draw.mismatch = path.is_some();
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
            include: None,
        }];
        Ok(Statistics::take(&mut lines)?.unwrap())
    }

    #[test]
    fn process_correlation_rebinds_at_each_sweep_point() -> Result<()> {
        let stats = statistics(
            "statistics { process {
                vary x dist=gauss std=2 vary y dist=gauss std=3
                correlate param=[x y] cc=rho
            } }",
        )?;
        let defs = BTreeMap::from([
            ("x".into(), "10".into()),
            ("y".into(), "20".into()),
            ("rho".into(), "0".into()),
        ]);
        for run in 0..8 {
            let sample = |rho| {
                let trial = Trial::new(&stats, Variation::Process);
                let point = BTreeMap::from([("rho".into(), rho)]);
                trial.replay(|| {
                    crate::front::sampled_overrides(&defs, &point, DrawKey::new(42, run), &trial)
                })
            };
            for sign in [1., -1.] {
                let values = sample(sign)?;
                let x = (values["x"] - 10.) / 2.;
                let y = (values["y"] - 20.) / 3.;
                assert!((y - sign * x).abs() < 1e-12, "{values:?}");
            }
            let err = sample(1.25).unwrap_err().to_string();
            assert!(
                err.contains("joint.scs") && err.contains("cc=1.25 outside [-1, 1]"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn individually_valid_pairs_can_form_an_invalid_correlation_matrix() {
        let err = statistics(
            "statistics { process {
                vary x dist=gauss std=1 vary y dist=gauss std=1 vary z dist=gauss std=1
                correlate param=[x y] cc=.9
                correlate param=[y z] cc=.9
                correlate param=[x z] cc=-.9
            } }",
        )
        .err()
        .expect("inconsistent correlations")
        .to_string();
        assert!(
            err.contains("joint.scs") && err.contains("non-PSD correlation matrix"),
            "{err}"
        );
    }

    #[test]
    fn mismatch_coefficients_use_the_shared_process_sample() -> Result<()> {
        let source = "statistics {
            process { vary p dist=gauss std=.1 vary q dist=gauss std=.1
                      correlate param=[p q] cc=sweep }
            mismatch { vary p dist=gauss std=2 vary a dist=gauss std=1 vary b dist=gauss std=1
                       correlate param=[a b] cc=alias }
        }";
        let stats = statistics(source)?;
        let defs = BTreeMap::from([
            ("p".into(), "0".into()),
            ("q".into(), "0".into()),
            ("a".into(), "0".into()),
            ("b".into(), "0".into()),
            ("alias".into(), "p+q".into()),
            ("sweep".into(), "-1".into()),
        ]);
        let coordinates = BTreeMap::from([("sweep".into(), 1.), ("zero".into(), -0.)]);
        for run in 0..32 {
            let key = DrawKey::new(42, run);
            let sample = |stats: &Statistics, mode| {
                let trial = Trial::new(stats, mode);
                trial.replay(|| crate::front::sampled_overrides(&defs, &coordinates, key, &trial))
            };
            let process = sample(&stats, Variation::Process)?;
            assert_eq!(process["p"].to_bits(), process["q"].to_bits());
            for mode in [Variation::All, Variation::Mismatch] {
                let cc = if mode == Variation::All {
                    process["p"] + process["q"]
                } else {
                    0.
                };
                let fixed = statistics(&source.replace("cc=alias", &format!("cc={cc}")))?;
                let actual = sample(&stats, mode)?;
                let expected = sample(&fixed, mode)?;
                for name in ["a", "b", "p", "q", "zero"] {
                    assert_eq!(actual[name].to_bits(), expected[name].to_bits(), "{name}");
                }
                assert_eq!(actual["zero"].to_bits(), (-0.0f64).to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn mismatch_only_coefficient_does_not_freeze_dependent_center() -> Result<()> {
        let source = "statistics {
            process { vary p dist=gauss std=1 }
            mismatch { vary x dist=gauss std=1 vary p dist=gauss std=1
                       correlate param=[x p] cc=(p-p)+0.5 }
        }";
        let defs = BTreeMap::from([("x".into(), "0".into()), ("p".into(), "2*x".into())]);
        let sample = |source| -> Result<_> {
            let stats = statistics(source)?;
            let trial = Trial::new(&stats, Variation::Mismatch);
            trial.replay(|| {
                crate::front::sampled_overrides(
                    &defs,
                    &BTreeMap::new(),
                    DrawKey::new(42, 0),
                    &trial,
                )
            })
        };
        assert_eq!(
            sample(source)?,
            sample(&source.replace("(p-p)+0.5", "0.5"))?
        );
        Ok(())
    }

    #[test]
    fn process_rejection_restarts_mismatch_retries() -> Result<()> {
        check_mismatch_retries("cc=rho truncate tr=.5")
    }

    #[test]
    fn process_rejection_restarts_fixed_mismatch_with_new_cutoff() -> Result<()> {
        check_mismatch_retries("cc=.5 truncate tr=cut")
    }

    fn check_mismatch_retries(mismatch_options: &str) -> Result<()> {
        let stats = statistics(&format!(
            "statistics {{
            process {{ vary p dist=gauss std=1 vary q dist=gauss std=1
                      correlate param=[p q] cc=0 truncate tr=limit }}
            mismatch {{ vary a dist=gauss std=1 vary b dist=gauss std=1
                       correlate param=[a b] {mismatch_options} }}
        }}"
        ))?;
        let mut retried = false;
        for run in 0..32 {
            let seed = DrawKey::new(42, run);
            let mismatch = |trial: &Trial, rho| {
                trial.bind_mismatch(|_| Ok(rho))?;
                trial.draw(
                    "a",
                    Some(("cell", 1.)),
                    stats.laws("a").unwrap().mismatch.as_ref().unwrap(),
                    0.,
                    seed,
                    &mut |s| {
                        if s == "cut" {
                            Ok(0.5 + rho * 4.)
                        } else {
                            Ok(s.parse()?)
                        }
                    },
                )
            };
            let trial = Trial::new(&stats, Variation::All);
            let mut rho = 0.;
            let actual = trial.replay(|| {
                let a = mismatch(&trial, rho)?;
                // A later process row can reject after several mismatch retries.
                let p = trial.draw(
                    "p",
                    None,
                    stats.laws("p").unwrap().process.as_ref().unwrap(),
                    0.,
                    seed,
                    &mut |s| {
                        if s == "limit" {
                            Ok(0.5)
                        } else {
                            Ok(s.parse()?)
                        }
                    },
                );
                if p.is_err() {
                    retried = true;
                    rho = 1.;
                }
                p?;
                Ok(a)
            })?;
            let fresh = Trial::new(&stats, Variation::All);
            assert_eq!(actual, fresh.replay(|| mismatch(&fresh, rho))?);
        }
        assert!(retried);
        Ok(())
    }

    #[test]
    fn factor_checks_coefficients_before_rounding_or_copying_a_row() {
        for cc in [
            1_f64.next_up(),
            (-1_f64).next_down(),
            f64::INFINITY,
            f64::NAN,
        ] {
            assert!(cholesky(2, |_, _| cc).is_none());
            assert!(cholesky(3, |i, j| {
                assert!(i > j);
                if (i, j) == (2, 1) {
                    cc
                } else {
                    1.
                }
            })
            .is_none());
        }
    }

    #[test]
    fn one_ulp_from_a_singular_sum_still_has_variance() {
        for rho in [-0.5_f64, (-0.5_f64).next_up()] {
            // d has correlations [0, 3/4, -3/4] with a, b, c. Its
            // conditional variance stays at 1/4 to rounding precision.
            let lower = cholesky(4, |i, j| match i {
                3 => [0., 0.75, -0.75][j],
                _ => rho,
            })
            .unwrap();
            let variance: f64 = (0..3)
                .map(|j| (j..3).map(|i| lower[i][j]).sum::<f64>().powi(2))
                .sum();
            assert!((variance - 6. * (rho + 0.5)).abs() < 1e-29, "{variance:e}");
            assert!((lower[3][3] - 0.5).abs() < 1e-14);
        }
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
