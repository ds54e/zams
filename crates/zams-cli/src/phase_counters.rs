//! Deterministic transient counters shared by zams and zams-bench.
//! Keep integer precision even when a counter exceeds the binary64 integer range.

#[derive(Debug, PartialEq, Eq)]
pub struct PhaseCounters {
    /// Iterations recorded by the solver's OSDI Newton histogram.
    pub newton_iterations: u64,
    /// Successful cached sparse LU calls, excluding fixed-pivot refactors.
    pub lu_factorizations: u64,
    pub lu_refactorizations: u64,
    /// Nonzero counts for the last accepted step's linear solve.
    pub structural_nnz: usize,
    pub factor_nnz: usize,
    pub lte_rejections: u64,
}

impl PhaseCounters {
    pub fn json(&self) -> String {
        let fill_in = self.factor_nnz.saturating_sub(self.structural_nnz);
        format!(
            r#"{{"newton_iterations":{},"lu_factorizations":{},"lu_refactorizations":{},"structural_nnz":{},"factor_nnz":{},"lte_rejections":{},"fill_in":{fill_in}}}"#,
            self.newton_iterations,
            self.lu_factorizations,
            self.lu_refactorizations,
            self.structural_nnz,
            self.factor_nnz,
            self.lte_rejections,
        )
    }

    /// Read exactly one canonical record from a sibling sim process. Validate
    /// all labels, values and derived fill before publishing any child data.
    pub fn from_stderr(stderr: &str) -> Result<Self, &'static str> {
        let mut records = stderr
            .lines()
            .filter_map(|s| s.strip_prefix("phase_counters="));
        let record = records.next().ok_or("missing phase counters")?;
        if records.next().is_some() {
            return Err("multiple phase counter records");
        }
        let invalid = "invalid phase counters";
        let mut fields = record.split(',');
        let mut next = || {
            fields
                .next()
                .and_then(|field| field.split_once(':'))
                .map(|(_, value)| value)
                .ok_or(invalid)
        };
        let counters = Self {
            newton_iterations: next()?.parse().map_err(|_| invalid)?,
            lu_factorizations: next()?.parse().map_err(|_| invalid)?,
            lu_refactorizations: next()?.parse().map_err(|_| invalid)?,
            structural_nnz: next()?.parse().map_err(|_| invalid)?,
            factor_nnz: next()?.parse().map_err(|_| invalid)?,
            lte_rejections: next()?.parse().map_err(|_| invalid)?,
        };
        if counters.json() != record {
            return Err(invalid);
        }
        Ok(counters)
    }
}
