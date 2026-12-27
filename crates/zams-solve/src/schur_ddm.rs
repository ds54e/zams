//! Exact block elimination on a fixed, non-overlapping MNA partition.
//!
//! The caller supplies global equation numbers in local block and separator
//! order. Interior factors and coupling maps stay sparse. Only the separator
//! is dense. Both solve directions share all numeric factors.

use crate::{
    api::AmsError,
    linear::all_finite,
    sparse_lu::{CscPattern, HelixLu},
    BranchPool, OrderingPolicy,
};
use std::fmt;

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum SchurError {
    InvalidDimensions,
    InvalidCsc,
    InvalidPartition,
    CrossSubdomainCoupling { row: usize, column: usize },
    InvalidDirtyId(usize),
    CleanSubdomainChanged(usize),
    NonFinite,
    SubdomainFactorization { id: usize, source: AmsError },
    SchurFactorization(AmsError),
    Worker(AmsError),
}

impl fmt::Display for SchurError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDimensions => write!(f, "invalid Schur solve dimensions or worker count"),
            Self::InvalidCsc => write!(f, "invalid CSC offsets, row index or duplicate entry"),
            Self::InvalidPartition => write!(f, "invalid or incomplete subdomain partition"),
            Self::CrossSubdomainCoupling { row, column } => {
                write!(f, "direct coupling between interiors at ({row}, {column})")
            }
            Self::InvalidDirtyId(id) => write!(f, "unknown or repeated dirty subdomain {id}"),
            Self::CleanSubdomainChanged(id) => write!(f, "unlisted change to subdomain {id}"),
            Self::NonFinite => write!(f, "non-finite Schur input or result"),
            Self::SubdomainFactorization { id, source } => {
                write!(f, "cannot factor subdomain {id} ({source})")
            }
            Self::SchurFactorization(e) => write!(f, "cannot factor Schur complement ({e})"),
            Self::Worker(e) => write!(f, "Schur worker failed ({e})"),
        }
    }
}

impl std::error::Error for SchurError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::SubdomainFactorization { source, .. }
            | Self::SchurFactorization(source)
            | Self::Worker(source) => Some(source),
            _ => None,
        }
    }
}

type Result<T> = std::result::Result<T, SchurError>;

/// Work performed by the last successful factorization or update.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct SchurStats {
    pub subdomain_factorizations: usize,
    pub schur_factorizations: usize,
}

/// A slot in either rectangular coupling, indexed by its two endpoints.
struct Link {
    inner: usize,
    outer: usize,
    slot: usize,
}

struct Block {
    nodes: Vec<usize>,
    pattern: CscPattern,
    slots: Vec<usize>,
    from_interface: Vec<Link>,
    to_interface: Vec<Link>,
}

struct Separator {
    nodes: Vec<usize>,
    // Dense column-major offset and original CSC slot of each A_ΓΓ entry.
    slots: Vec<(usize, usize)>,
    pattern: CscPattern,
}

struct LocalFactor {
    lu: HelixLu,
    // Nonzero entries of A_Γi A_ii^-1 A_iΓ in separator coordinates.
    contribution: Vec<(usize, f64)>,
}

struct Schur {
    values: Vec<f64>,
    lu: Option<HelixLu>,
}

/// Reusable sparse interior factors and their common Schur complement.
pub struct SchurDdm {
    n: usize,
    blocks: Vec<Block>,
    separator: Separator,
    values: Vec<f64>,
    factors: Vec<LocalFactor>,
    schur: Schur,
    workers: usize,
    subdomain_factorizations: usize,
}

fn validate_vector(values: &[f64], len: usize) -> Result<()> {
    if values.len() != len {
        Err(SchurError::InvalidDimensions)
    } else if !all_finite(values) {
        Err(SchurError::NonFinite)
    } else {
        Ok(())
    }
}

fn gather(values: &[f64], indices: &[usize]) -> Vec<f64> {
    indices.iter().map(|&i| values[i]).collect()
}

// Keep typed errors in the indexed result slots, so failures and reductions
// follow job order even if the last worker finishes first.
fn parallel<T: Send>(
    jobs: usize,
    workers: usize,
    job: impl Fn(usize, &mut Vec<f64>) -> Result<T> + Sync,
) -> Result<Vec<T>> {
    BranchPool::map_sweep(jobs, workers, || Ok(Vec::new()), |work, i| Ok(job(i, work)))
        .map_err(SchurError::Worker)?
        .into_iter()
        .collect()
}

fn substitute(lu: &HelixLu, rhs: &mut [f64], work: &mut Vec<f64>, transpose: bool) -> Result<()> {
    if !all_finite(rhs) {
        return Err(SchurError::NonFinite);
    }
    work.resize(rhs.len(), 0.);
    if transpose {
        lu.solve_transpose(rhs, work);
    } else {
        lu.solve(rhs, work);
    }
    if !all_finite(rhs) {
        return Err(SchurError::NonFinite);
    }
    Ok(())
}

// Visit each CSC column once, in its owner's local order. In particular
// A_iΓ links arrive grouped by separator column even for permuted partitions.
fn partition(
    a: &CscPattern,
    interiors: &[Vec<usize>],
    interface: &[usize],
) -> Result<(Vec<Block>, Separator)> {
    if a.n.checked_add(1) != Some(a.col_ptr.len())
        || a.col_ptr.first() != Some(&0)
        || a.col_ptr.last() != Some(&a.row_idx.len())
        || a.col_ptr.windows(2).any(|p| p[0] > p[1])
    {
        return Err(SchurError::InvalidCsc);
    }
    if interiors.is_empty() || interiors.iter().any(Vec::is_empty) {
        return Err(SchurError::InvalidPartition);
    }
    let k = interiors.len();
    let groups = interiors.iter().map(Vec::as_slice).chain([interface]);
    let mut owner = vec![None; a.n];
    for (id, nodes) in groups.clone().enumerate() {
        for (local, &global) in nodes.iter().enumerate() {
            if global >= a.n || owner[global].replace((id, local)).is_some() {
                return Err(SchurError::InvalidPartition);
            }
        }
    }
    if owner.contains(&None) {
        return Err(SchurError::InvalidPartition);
    }
    let g = interface.len();
    let size = g.checked_mul(g).ok_or(SchurError::InvalidDimensions)?;
    let mut blocks: Vec<_> = interiors
        .iter()
        .map(|nodes| Block {
            nodes: nodes.clone(),
            pattern: CscPattern {
                n: nodes.len(),
                col_ptr: vec![0],
                row_idx: Vec::new(),
            },
            slots: Vec::new(),
            from_interface: Vec::new(),
            to_interface: Vec::new(),
        })
        .collect();
    let mut slots = Vec::new();
    let mut seen = vec![a.n; a.n];
    for (id, nodes) in groups.enumerate() {
        for (j, &column) in nodes.iter().enumerate() {
            for slot in a.col_ptr[column]..a.col_ptr[column + 1] {
                let row = a.row_idx[slot];
                if row >= a.n || seen[row] == column {
                    return Err(SchurError::InvalidCsc);
                }
                seen[row] = column;
                let (other, i) = owner[row].ok_or(SchurError::InvalidPartition)?;
                match (other == k, id == k) {
                    (true, true) => slots.push((j * g + i, slot)),
                    (true, false) => blocks[id].to_interface.push(Link {
                        inner: j,
                        outer: i,
                        slot,
                    }),
                    (false, true) => blocks[other].from_interface.push(Link {
                        inner: i,
                        outer: j,
                        slot,
                    }),
                    (false, false) if other == id => {
                        blocks[id].pattern.row_idx.push(i);
                        blocks[id].slots.push(slot);
                    }
                    _ => return Err(SchurError::CrossSubdomainCoupling { row, column }),
                }
            }
            if let Some(block) = blocks.get_mut(id) {
                block.pattern.col_ptr.push(block.slots.len());
            }
        }
    }
    let separator = Separator {
        nodes: interface.to_vec(),
        slots,
        pattern: CscPattern {
            n: g,
            col_ptr: (0..=g).map(|j| j * g).collect(),
            row_idx: (0..g).cycle().take(size).collect(),
        },
    };
    Ok((blocks, separator))
}

impl Block {
    fn unchanged(&self, before: &[f64], after: &[f64]) -> bool {
        let links = self.from_interface.iter().chain(&self.to_interface);
        self.slots
            .iter()
            .copied()
            .chain(links.map(|link| link.slot))
            .all(|s| before[s].to_bits() == after[s].to_bits())
    }

    fn project(&self, values: &[f64], x: &[f64], out: &mut [f64], transpose: bool) {
        let links = if transpose {
            &self.from_interface
        } else {
            &self.to_interface
        };
        for link in links {
            out[link.outer] += values[link.slot] * x[link.inner];
        }
    }

    fn factor(
        &self,
        id: usize,
        values: &[f64],
        g: usize,
        work: &mut Vec<f64>,
    ) -> Result<LocalFactor> {
        // Parallelism is across blocks. Each local pivot search and solve
        // has the same arithmetic order at every worker count.
        let lu = HelixLu::factor_with_policy(
            &self.pattern,
            &gather(values, &self.slots),
            1,
            OrderingPolicy::AmdDefault,
        )
        .map_err(|source| SchurError::SubdomainFactorization { id, source })?;
        let mut contribution = Vec::new();
        let mut rhs = vec![0.; self.nodes.len()];
        let mut column = vec![0.; g];
        for links in self.from_interface.chunk_by(|a, b| a.outer == b.outer) {
            rhs.fill(0.);
            for link in links {
                rhs[link.inner] = values[link.slot];
            }
            substitute(&lu, &mut rhs, work, false)?;
            column.fill(0.);
            self.project(values, &rhs, &mut column, false);
            let offset = links[0].outer * g;
            for (i, &v) in column.iter().enumerate() {
                if v != 0. {
                    contribution.push((offset + i, v));
                }
            }
        }
        Ok(LocalFactor { lu, contribution })
    }
}

impl Separator {
    fn factor<'a>(
        &self,
        values: &[f64],
        factors: impl IntoIterator<Item = &'a LocalFactor>,
    ) -> Result<Schur> {
        let mut s = vec![0.; self.pattern.row_idx.len()];
        for &(offset, slot) in &self.slots {
            s[offset] = values[slot];
        }
        for factor in factors {
            for &(offset, v) in &factor.contribution {
                s[offset] -= v;
            }
        }
        if !all_finite(&s) {
            return Err(SchurError::NonFinite);
        }
        let lu = if s.is_empty() {
            None
        } else {
            Some(
                HelixLu::factor_with_policy(&self.pattern, &s, 1, OrderingPolicy::AmdDefault)
                    .map_err(SchurError::SchurFactorization)?,
            )
        };
        Ok(Schur { values: s, lu })
    }
}

impl SchurDdm {
    /// Factor a CSC stamp with one value per slot. The position of each
    /// nonempty interior in `interiors` is its ID for [Self::update_subdomains].
    /// Each index must occur exactly once. A structural CSC slot
    /// joining distinct interiors is invalid even when its current value is zero.
    /// An empty separator represents independent diagonal blocks.
    pub fn factor(
        pattern: &CscPattern,
        values: &[f64],
        interiors: &[Vec<usize>],
        interface: &[usize],
        workers: usize,
    ) -> Result<Self> {
        if pattern.n == 0 || workers == 0 {
            return Err(SchurError::InvalidDimensions);
        }
        validate_vector(values, pattern.row_idx.len())?;
        let (blocks, separator) = partition(pattern, interiors, interface)?;
        let factors = parallel(blocks.len(), workers, |id, work| {
            blocks[id].factor(id, values, interface.len(), work)
        })?;
        let schur = separator.factor(values, &factors)?;
        Ok(Self {
            n: pattern.n,
            blocks,
            separator,
            values: values.to_vec(),
            subdomain_factorizations: factors.len(),
            factors,
            schur,
            workers,
        })
    }

    pub fn stats(&self) -> SchurStats {
        SchurStats {
            subdomain_factorizations: self.subdomain_factorizations,
            schur_factorizations: usize::from(self.schur.lu.is_some()),
        }
    }

    /// Dense S in column-major order, using the supplied interface ordering.
    pub fn schur_complement(&self) -> &[f64] {
        &self.schur.values
    }

    /// Replace the full stamp in the original CSC slot order. Each dirty ID
    /// owns its interior and both rectangular couplings. Separator entries can
    /// always change. A rejected update leaves the previous factors intact.
    pub fn update_subdomains(
        &mut self,
        dirty_ids: &[usize],
        new_values: &[f64],
    ) -> Result<SchurStats> {
        validate_vector(new_values, self.values.len())?;
        let mut replacement = vec![None; self.blocks.len()];
        for (job, &id) in dirty_ids.iter().enumerate() {
            if id >= replacement.len() || replacement[id].replace(job).is_some() {
                return Err(SchurError::InvalidDirtyId(id));
            }
        }
        for (id, block) in self.blocks.iter().enumerate() {
            if replacement[id].is_none() && !block.unchanged(&self.values, new_values) {
                return Err(SchurError::CleanSubdomainChanged(id));
            }
        }
        let fresh = parallel(dirty_ids.len(), self.workers, |job, work| {
            let id = dirty_ids[job];
            self.blocks[id].factor(id, new_values, self.separator.nodes.len(), work)
        })?;
        // Always start at the new A_ΓΓ and subtract in absolute block order.
        // Applying deltas to the old S would accumulate rounding history.
        let ordered = self
            .factors
            .iter()
            .zip(replacement)
            .map(|(old, job)| job.map_or(old, |j| &fresh[j]));
        let schur = self.separator.factor(new_values, ordered)?;
        self.subdomain_factorizations = fresh.len();
        for (&id, factor) in dirty_ids.iter().zip(fresh) {
            self.factors[id] = factor;
        }
        self.schur = schur;
        self.values.copy_from_slice(new_values);
        Ok(self.stats())
    }

    /// Solve A x = b in the original equation order.
    pub fn solve(&self, b: &[f64]) -> Result<Vec<f64>> {
        self.solve_system(b, false)
    }

    /// Solve Aᵀ y = c using the same interior and separator factors.
    pub fn solve_transpose(&self, c: &[f64]) -> Result<Vec<f64>> {
        self.solve_system(c, true)
    }

    fn solve_system(&self, rhs: &[f64], transpose: bool) -> Result<Vec<f64>> {
        validate_vector(rhs, self.n)?;
        let nodes = &self.separator.nodes;
        let mut boundary = gather(rhs, nodes);
        if let Some(lu) = &self.schur.lu {
            let terms = parallel(self.blocks.len(), self.workers, |id, work| {
                let block = &self.blocks[id];
                let mut local = gather(rhs, &block.nodes);
                substitute(&self.factors[id].lu, &mut local, work, transpose)?;
                let mut term = vec![0.; nodes.len()];
                block.project(&self.values, &local, &mut term, transpose);
                Ok(term)
            })?;
            for term in terms {
                for (b, v) in boundary.iter_mut().zip(term) {
                    *b -= v;
                }
            }
            substitute(lu, &mut boundary, &mut Vec::new(), transpose)?;
        }

        let interiors = parallel(self.blocks.len(), self.workers, |id, work| {
            let block = &self.blocks[id];
            let mut local = gather(rhs, &block.nodes);
            let links = if transpose {
                &block.to_interface
            } else {
                &block.from_interface
            };
            for link in links {
                local[link.inner] -= self.values[link.slot] * boundary[link.outer];
            }
            substitute(&self.factors[id].lu, &mut local, work, transpose)?;
            Ok(local)
        })?;
        let mut solution = vec![0.; self.n];
        for (&i, value) in nodes.iter().zip(boundary) {
            solution[i] = value;
        }
        for (block, local) in self.blocks.iter().zip(interiors) {
            for (&i, value) in block.nodes.iter().zip(local) {
                solution[i] = value;
            }
        }
        Ok(solution)
    }
}

#[cfg(test)]
#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Csc, CircuitBuilder, Source, GROUND};

    struct Array {
        pattern: CscPattern,
        values: Vec<f64>,
        blocks: Vec<Vec<usize>>,
        interface: Vec<usize>,
        b: Vec<f64>,
        c: Vec<f64>,
    }

    // Sixteen biased transconductance ladders drive and sense a common
    // resistive bus. Each bias source adds a current unknown and a KVL row.
    // The ECO changes one output stage, including both directed couplings.
    fn analog_array(edited: &[usize]) -> Array {
        let mut builder = CircuitBuilder::new();
        let bus: Vec<_> = (0..12).map(|i| builder.node(&format!("bus{i}"))).collect();
        let drive = builder.voltage(bus[0], GROUND, Source::Dc(1.));
        let mut interface = vec![drive.0];
        for (i, &pin) in bus.iter().enumerate() {
            interface.push(pin.0);
            builder.resistor(pin, GROUND, 20.);
            if i > 0 {
                builder.resistor(pin, bus[i - 1], 6.);
            }
        }
        let mut blocks = Vec::new();
        for id in 0..16 {
            let bias = builder.node(&format!("a{id}.bias"));
            let source = builder.voltage(bias, GROUND, Source::Dc(0.7 + 0.01 * id as f64));
            let mut nodes = vec![source.0, bias.0];
            let mut prev = bias;
            for stage in 0..30 {
                let out = builder.node(&format!("a{id}.n{stage}"));
                let eco = stage == 29 && edited.contains(&id);
                builder.resistor(out, GROUND, if eco { 4. } else { 12. });
                builder.resistor(out, prev, 8.);
                builder.vccs(out, GROUND, prev, GROUND, -0.024);
                if stage % 5 == 4 {
                    let tap = (id + stage) % bus.len();
                    let input = bus[(tap + 3) % bus.len()];
                    builder.resistor(bus[tap], out, 16.);
                    builder.vccs(
                        out,
                        GROUND,
                        input,
                        GROUND,
                        if eco { -0.045 } else { -0.018 },
                    );
                    builder.vccs(bus[tap], GROUND, out, GROUND, if eco { 0.03 } else { 0.01 });
                }
                nodes.push(out.0);
                prev = out;
            }
            blocks.push(nodes);
        }
        let circuit = builder.build().unwrap();
        let zero = vec![0.; circuit.initial().len()];
        let (a, _) = circuit.jacobians(0., &zero).unwrap();
        let stamp = Csc::from(&a);
        let b = circuit
            .dc_residual(0., &zero)
            .unwrap()
            .into_iter()
            .map(|r| -r)
            .collect();
        // Differential bus voltage plus the average of all output voltages.
        let mut c = zero;
        c[bus[4].0] = 1.;
        c[bus[9].0] = -1.;
        for block in &blocks {
            c[*block.last().unwrap()] = 1. / 16.;
        }
        Array {
            pattern: CscPattern {
                n: a.dim(),
                col_ptr: stamp.offsets,
                row_idx: stamp.row_indices,
            },
            values: stamp.values,
            blocks,
            interface,
            b,
            c,
        }
    }

    fn norm(x: &[f64]) -> f64 {
        assert!(all_finite(x));
        x.iter().map(|v| v.abs()).fold(0., f64::max)
    }

    impl Array {
        fn factor(&self, workers: usize) -> SchurDdm {
            SchurDdm::factor(
                &self.pattern,
                &self.values,
                &self.blocks,
                &self.interface,
                workers,
            )
            .unwrap()
        }

        fn certify(&self, solver: &SchurDdm) {
            let a = &self.pattern;
            let full = HelixLu::factor_with_policy(a, &self.values, 1, OrderingPolicy::AmdDefault)
                .unwrap();
            for (transpose, rhs) in [(false, &self.b), (true, &self.c)] {
                let mut reference = rhs.clone();
                let mut work = vec![0.; a.n];
                let x = if transpose {
                    full.solve_transpose(&mut reference, &mut work);
                    solver.solve_transpose(rhs).unwrap()
                } else {
                    full.solve(&mut reference, &mut work);
                    solver.solve(rhs).unwrap()
                };
                // Evaluate the original CSC equations independently of the
                // partition. Transposition changes the norm's row sums too.
                let mut r = rhs.clone();
                let mut sums = vec![0.; a.n];
                for (col, offsets) in a.col_ptr.windows(2).enumerate() {
                    for slot in offsets[0]..offsets[1] {
                        let row = a.row_idx[slot];
                        let (i, j) = if transpose { (col, row) } else { (row, col) };
                        r[i] -= self.values[slot] * x[j];
                        sums[i] += self.values[slot].abs();
                    }
                }
                let backward = norm(&r) / (norm(&sums) * norm(&x) + norm(rhs));
                let diff: Vec<_> = x.iter().zip(&reference).map(|(x, y)| x - y).collect();
                let absolute = norm(&diff);
                let relative = absolute / norm(&reference);
                println!(
                    "n={} separator={} factors={} transpose={transpose} backward={backward:e} absolute={absolute:e} relative={relative:e}",
                    a.n, self.interface.len(), solver.stats().subdomain_factorizations
                );
                assert!(backward <= 1e-13 && absolute <= 1e-13 && relative <= 1e-13);
            }
        }

        fn record(&self, solver: &SchurDdm, bytes: &mut Vec<u8>) {
            let stats = solver.stats();
            bytes.extend((stats.subdomain_factorizations as u64).to_le_bytes());
            bytes.extend((stats.schur_factorizations as u64).to_le_bytes());
            let x = solver.solve(&self.b).unwrap();
            let y = solver.solve_transpose(&self.c).unwrap();
            for values in [solver.schur_complement(), &x, &y] {
                bytes.extend((values.len() as u64).to_le_bytes());
                for v in values {
                    bytes.extend(v.to_bits().to_le_bytes());
                }
            }
        }
    }

    #[test]
    fn analog_array_forward_adjoint_and_one_of_sixteen_refactor() {
        let initial = analog_array(&[]);
        let edited = analog_array(&[7]);
        assert!(initial.pattern.n >= 500 && initial.interface.len() <= 24);
        assert_eq!(initial.pattern.col_ptr, edited.pattern.col_ptr);
        assert_eq!(initial.pattern.row_idx, edited.pattern.row_idx);
        let mut solver = initial.factor(4);
        assert_eq!(solver.stats().subdomain_factorizations, 16);
        assert_eq!(solver.stats().schur_factorizations, 1);
        initial.certify(&solver);
        let old_s = solver.schur_complement().to_vec();
        let stats = solver.update_subdomains(&[7], &edited.values).unwrap();
        assert_eq!(stats.subdomain_factorizations, 1);
        assert_eq!(stats.schur_factorizations, 1);
        assert_ne!(old_s, solver.schur_complement());
        edited.certify(&solver);
        assert_eq!(stats, solver.stats());
    }

    #[test]
    fn d1_same_bits_and_sha256_across_workers_and_updates() {
        let initial = analog_array(&[]);
        let edited = analog_array(&[7]);
        let multiple = analog_array(&[7, 12, 1, 6, 0]);
        let run = |workers| {
            let mut solver = initial.factor(workers);
            let mut bytes = Vec::new();
            initial.record(&solver, &mut bytes);
            solver.update_subdomains(&[7], &edited.values).unwrap();
            edited.record(&solver, &mut bytes);
            let stats = solver
                .update_subdomains(&[12, 1, 6, 0], &multiple.values)
                .unwrap();
            assert_eq!(stats.subdomain_factorizations, 4);
            multiple.record(&solver, &mut bytes);
            let fresh = multiple.factor(workers);
            assert!(crate::sparse_lu::same_stamp(
                solver.schur_complement(),
                fresh.schur_complement()
            ));
            let hash = portable_sha::hex(&portable_sha::sha256_bytes(&bytes));
            println!("Schur D1 workers={workers} sha256={hash}");
            (bytes, hash)
        };
        let (one, hash_one) = run(1);
        let (four, hash_four) = run(4);
        assert_eq!(hash_one, hash_four);
        assert_eq!(one, four);
    }

    // A_ΓΓ = 5, S_0 = 1, S_1 = 1/2.
    fn small() -> (CscPattern, [f64; 7]) {
        (
            CscPattern {
                n: 3,
                col_ptr: vec![0, 2, 4, 7],
                row_idx: vec![0, 2, 1, 2, 0, 1, 2],
            },
            [2., 1., 4., -2., 2., -1., 5.],
        )
    }

    #[test]
    fn rejects_cross_couplings_bad_partitions_and_malformed_csc() {
        use SchurError::*;
        let (a, v) = small();
        let blocks = [vec![0], vec![1]];
        let factor = |a: &CscPattern, values: &[f64]| SchurDdm::factor(a, values, &blocks, &[2], 4);
        for (slot, row, column) in [(1, 1, 0), (3, 0, 1)] {
            let mut cross = a.clone();
            cross.row_idx[slot] = row;
            assert_eq!(
                factor(&cross, &v).err(),
                Some(CrossSubdomainCoupling { row, column })
            );
            let mut zero = v;
            zero[slot] = 0.;
            assert_eq!(
                factor(&cross, &zero).err(),
                Some(CrossSubdomainCoupling { row, column })
            );
        }
        for (interiors, interface) in [
            (vec![vec![0, 1], vec![1]], vec![2]),
            (blocks.to_vec(), vec![1, 2]),
            (blocks.to_vec(), vec![]),
            (vec![vec![0], vec![]], vec![1, 2]),
            (blocks.to_vec(), vec![3]),
        ] {
            assert_eq!(
                SchurDdm::factor(&a, &v, &interiors, &interface, 1).err(),
                Some(InvalidPartition)
            );
        }
        let mut malformed = a.clone();
        malformed.col_ptr[1] = usize::MAX;
        assert_eq!(factor(&malformed, &v).err(), Some(InvalidCsc));
        for row in [0, 3] {
            let mut malformed = a.clone();
            malformed.row_idx[1] = row;
            assert_eq!(factor(&malformed, &v).err(), Some(InvalidCsc));
        }
        assert_eq!(factor(&a, &v[..6]).err(), Some(InvalidDimensions));
        assert_eq!(
            SchurDdm::factor(&a, &v, &blocks, &[2], 0).err(),
            Some(InvalidDimensions)
        );
        let mut bad = v;
        bad[1] = f64::NAN;
        assert_eq!(factor(&a, &bad).err(), Some(NonFinite));
        bad[1] = f64::MAX;
        bad[4] = 4.;
        assert_eq!(factor(&a, &bad).err(), Some(NonFinite));
    }

    #[test]
    fn singular_or_incomplete_updates_preserve_the_last_good_factor() {
        use SchurError::*;
        let (a, v) = small();
        let factor = |v: &[f64]| SchurDdm::factor(&a, v, &[vec![0], vec![1]], &[2], 4);
        let mut solver = factor(&v).unwrap();
        assert_eq!(solver.schur_complement(), &[3.5]);
        let rhs = [1., 2., 3.];
        let x = solver.solve(&rhs).unwrap();
        let y = solver.solve_transpose(&rhs).unwrap();
        assert_eq!(solver.solve(&rhs[..2]), Err(InvalidDimensions));
        assert_eq!(
            solver.solve_transpose(&[0., f64::INFINITY, 0.]),
            Err(NonFinite)
        );
        assert_eq!(
            solver.update_subdomains(&[0, 0], &v),
            Err(InvalidDirtyId(0))
        );
        assert_eq!(solver.update_subdomains(&[2], &v), Err(InvalidDirtyId(2)));
        assert_eq!(
            solver.update_subdomains(&[], &v[..6]),
            Err(InvalidDimensions)
        );
        for slot in [2, 3, 5] {
            let mut bad = v;
            bad[slot] += 1.;
            assert_eq!(
                solver.update_subdomains(&[0], &bad),
                Err(CleanSubdomainChanged(1))
            );
        }
        let mut bad = v;
        bad[0] = f64::NAN;
        assert_eq!(solver.update_subdomains(&[0], &bad), Err(NonFinite));
        bad[0] = 0.;
        assert!(matches!(
            factor(&bad),
            Err(SubdomainFactorization { id: 0, .. })
        ));
        assert!(matches!(
            solver.update_subdomains(&[0], &bad),
            Err(SubdomainFactorization { id: 0, .. })
        ));
        bad[0] = 4.;
        bad[6] = 1.;
        assert!(matches!(factor(&bad), Err(SchurFactorization(_))));
        assert!(matches!(
            solver.update_subdomains(&[0], &bad),
            Err(SchurFactorization(_))
        ));
        assert_eq!(solver.stats().subdomain_factorizations, 2);
        assert_eq!(solver.schur_complement(), &[3.5]);
        assert_eq!(solver.solve(&rhs).unwrap(), x);
        assert_eq!(solver.solve_transpose(&rhs).unwrap(), y);
        let mut bus_only = v;
        bus_only[6] = 6.;
        let stats = solver.update_subdomains(&[], &bus_only).unwrap();
        assert_eq!(stats.subdomain_factorizations, 0);
        assert_eq!(stats.schur_factorizations, 1);
        assert_eq!(solver.schur_complement(), &[4.5]);
    }

    #[test]
    fn directed_fill_in_permuted_separator_order() {
        // In separator order [4, 1], A_ΓΓ = [[4, 2], [0, 4]]. Eliminating
        // [2, 0] creates the missing (1, 4) entry. Eliminating [3] changes
        // only the opposite entry (4, 1).
        let a = CscPattern {
            n: 5,
            col_ptr: vec![0, 2, 5, 7, 9, 11],
            row_idx: vec![0, 1, 1, 3, 4, 0, 2, 3, 4, 2, 4],
        };
        let v = [4., 4., 4., 2., 2., 1., 2., 2., 3., 2., 4.];
        let solver = SchurDdm::factor(&a, &v, &[vec![2, 0], vec![3]], &[4, 1], 4).unwrap();
        assert_eq!(solver.schur_complement(), &[4., 1., -1., 4.]);
        let x = solver.solve(&[7., 12., 16., 12., 36.]).unwrap();
        let y = solver.solve_transpose(&[12., 26., 7., 23., 26.]).unwrap();
        for (i, expected) in [1., 2., 3., 4., 5.].into_iter().enumerate() {
            assert!((x[i] - expected).abs() <= 1e-13);
            assert!((y[i] - expected).abs() <= 1e-13);
        }
    }

    #[test]
    fn independent_blocks_without_separator() {
        let a = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 3, 4],
            row_idx: vec![2, 0, 1, 2],
        };
        let solver =
            SchurDdm::factor(&a, &[1., 2., 4., 1.], &[vec![1], vec![2, 0]], &[], 4).unwrap();
        assert_eq!(solver.stats().schur_factorizations, 0);
        assert_eq!(solver.solve(&[2., 8., 4.]).unwrap(), [1., 2., 3.]);
        assert_eq!(solver.solve_transpose(&[5., 8., 3.]).unwrap(), [1., 2., 3.]);
    }
}
