use super::RowMatrix;

/// Mutable rows for building kernel test stamps before conversion to CSC.
#[derive(Clone)]
pub(crate) struct Matrix(Vec<Vec<(usize, f64)>>);

impl RowMatrix for Matrix {
    fn dim(&self) -> usize {
        self.0.len()
    }
    fn nnz(&self) -> usize {
        self.0.iter().map(Vec::len).sum()
    }
    fn row(&self, i: usize) -> &[(usize, f64)] {
        &self.0[i]
    }
}

impl Matrix {
    pub fn new(n: usize) -> Self {
        Self(vec![Vec::new(); n])
    }
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        if v != 0. {
            super::add_entry(&mut self.0[i], j, v);
        }
    }
    pub fn get(&self, i: usize, j: usize) -> f64 {
        let row = self.row(i);
        row.binary_search_by_key(&j, |p| p.0)
            .map_or(0., |k| row[k].1)
    }

    pub fn backward_error(&self, x: &[f64], b: &[f64]) -> f64 {
        let mut eta = 0_f64;
        for (row, &rhs) in self.0.iter().zip(b) {
            let mut ax = 0.;
            let mut scale = rhs.abs();
            for &(j, a) in row {
                let term = a * x[j];
                ax += term;
                scale += term.abs();
            }
            if !(rhs - ax).is_finite() || !scale.is_finite() {
                return f64::INFINITY;
            }
            if scale > f64::MIN_POSITIVE / f64::EPSILON {
                eta = eta.max((rhs - ax).abs() / scale);
            }
        }
        eta
    }
}

pub(crate) fn parallel_chunks(
    values: &mut [f64],
    size: usize,
    workers: usize,
    op: impl Fn(usize, &mut [f64]) + Sync,
) -> crate::Result<()> {
    let batch = values.len().div_ceil(size).div_ceil(workers).max(1) * size;
    std::thread::scope(|scope| {
        let op = &op;
        for (i, part) in values.chunks_mut(batch).enumerate() {
            scope.spawn(move || {
                for (j, chunk) in part.chunks_mut(size).enumerate() {
                    op(i * batch + j * size, chunk);
                }
            });
        }
    });
    Ok(())
}
