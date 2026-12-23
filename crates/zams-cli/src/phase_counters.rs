//! Deterministic solver counters shared by zams and zams-bench.
//! Keep integer precision even when a counter exceeds the binary64 integer range.

use crate::JSON_V1_PREFIX;

#[derive(Debug, Default, PartialEq, Eq)]
pub struct PhaseCounters {
    /// DC iterations, HB linear corrections or transient OSDI Newton histogram iterations.
    pub newton_iterations: u64,
    /// Successful cached sparse LU calls, excluding fixed-pivot refactors.
    pub lu_factorizations: u64,
    pub lu_refactorizations: u64,
    /// Nonzero counts for the last accepted transient step. Zero for DC.
    pub structural_nnz: usize,
    pub factor_nnz: usize,
    pub lte_rejections: u64,
}

impl PhaseCounters {
    fn fill_in(&self) -> usize {
        self.factor_nnz.saturating_sub(self.structural_nnz)
    }

    /// Sum work, keeping the nonzero pair from the transient with the
    /// largest final-step fill. Break ties by factor size, then structural size.
    pub fn merge(&mut self, other: Self) {
        self.newton_iterations = self
            .newton_iterations
            .saturating_add(other.newton_iterations);
        self.lu_factorizations = self
            .lu_factorizations
            .saturating_add(other.lu_factorizations);
        self.lu_refactorizations = self
            .lu_refactorizations
            .saturating_add(other.lu_refactorizations);
        self.lte_rejections = self.lte_rejections.saturating_add(other.lte_rejections);
        if (other.fill_in(), other.factor_nnz, other.structural_nnz)
            > (self.fill_in(), self.factor_nnz, self.structural_nnz)
        {
            self.structural_nnz = other.structural_nnz;
            self.factor_nnz = other.factor_nnz;
        }
    }

    fn flat_fields(&self) -> String {
        let fill_in = self.fill_in();
        format!(
            r#""newton_iterations":{},"lu_factorizations":{},"lu_refactorizations":{},"structural_nnz":{},"factor_nnz":{},"lte_rejections":{},"fill_in":{fill_in}"#,
            self.newton_iterations,
            self.lu_factorizations,
            self.lu_refactorizations,
            self.structural_nnz,
            self.factor_nnz,
            self.lte_rejections,
        )
    }

    /// The Tier 3 runner requires exactly the original seven integer keys on stderr.
    pub fn stderr_json(&self) -> String {
        format!("{{{}}}", self.flat_fields())
    }

    /// Keep the flat keys alongside the phase breakdown. Derive both views
    /// after aggregation so the LU nonzeros always describe the same step.
    pub fn json(&self) -> String {
        let flat = self.flat_fields();
        let calls = u128::from(self.lu_factorizations) + u128::from(self.lu_refactorizations);
        format!(
            concat!(
                r#"{{{}{},"solver_phases":{{"#,
                r#""newton":{{"iterations":{}}},"#,
                r#""lu":{{"calls":{},"factorizations":{},"refactorizations":{},"#,
                r#""structural_nnz":{},"factor_nnz":{},"fill_in":{}}},"#,
                r#""lte":{{"rejections":{}}}}}}}"#
            ),
            JSON_V1_PREFIX,
            flat,
            self.newton_iterations,
            calls,
            self.lu_factorizations,
            self.lu_refactorizations,
            self.structural_nnz,
            self.factor_nnz,
            self.fill_in(),
            self.lte_rejections,
        )
    }

    /// Accept one canonical legacy or versioned record. Re-serialization
    /// checks every label, the derived fill and the entire phase breakdown.
    pub fn from_stderr(stderr: &str) -> Result<Self, &'static str> {
        let mut records = stderr
            .lines()
            .filter_map(|s| s.strip_prefix("phase_counters="));
        let record = records.next().ok_or("missing phase counters")?;
        if records.next().is_some() {
            return Err("multiple phase counter records");
        }
        let invalid = "invalid phase counters";
        let versioned = record
            .strip_prefix('{')
            .and_then(|s| s.strip_prefix(JSON_V1_PREFIX));
        if versioned.is_none() && record.starts_with(r#"{"schema_version":"#) {
            return Err("unsupported phase counters schema_version (expected 1)");
        }
        let mut fields = versioned.unwrap_or(record).split(',');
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
        let canonical = if versioned.is_some() {
            counters.json()
        } else {
            counters.stderr_json()
        };
        if canonical != record {
            return Err(invalid);
        }
        Ok(counters)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stderr_keeps_exactly_seven_counters_alongside_startup_timings() {
        let counters = PhaseCounters::default();
        let record = counters.stderr_json();
        assert_eq!(
            record,
            r#"{"newton_iterations":0,"lu_factorizations":0,"lu_refactorizations":0,"structural_nnz":0,"factor_nnz":0,"lte_rejections":0,"fill_in":0}"#
        );
        let timings = r#"{"parse_ns":1,"osdi_load_ns":2,"qualify_ns":3,"build_ns":4,"solve_ns":5}"#;
        let log = format!("startup_timings={timings}\nphase_counters={record}");
        assert_eq!(PhaseCounters::from_stderr(&log).unwrap(), counters);
    }

    #[test]
    fn timing_fields_are_rejected_inside_phase_counters() {
        let counters = PhaseCounters::default();
        for record in [counters.stderr_json(), counters.json()] {
            for phase in ["parse", "osdi_load", "qualify", "build", "solve"] {
                let fields = record.strip_suffix('}').unwrap();
                let log = format!(r#"phase_counters={fields},"{phase}_ns":4}}"#);
                assert!(PhaseCounters::from_stderr(&log).is_err(), "{log}");
            }
        }
    }

    #[test]
    fn versioned_phases_preserve_legacy_keys_and_validate_derived_counts() {
        let legacy = r#"{"newton_iterations":11,"lu_factorizations":2,"lu_refactorizations":5,"structural_nnz":13,"factor_nnz":17,"lte_rejections":3,"fill_in":4}"#;
        let read = |record: &str| PhaseCounters::from_stderr(&format!("phase_counters={record}"));
        let counts = read(legacy).unwrap();
        assert_eq!(counts.stderr_json(), legacy);
        let report = counts.json();
        let phases = concat!(
            r#"{"newton":{"iterations":11},"#,
            r#""lu":{"calls":7,"factorizations":2,"refactorizations":5,"#,
            r#""structural_nnz":13,"factor_nnz":17,"fill_in":4},"#,
            r#""lte":{"rejections":3}}"#
        );
        let flat = &legacy[1..legacy.len() - 1];
        assert_eq!(
            report,
            format!(r#"{{"schema_version":1,{flat},"solver_phases":{phases}}}"#)
        );
        assert_eq!(read(&report).unwrap(), counts);
        for bad in [
            report.replace(r#""schema_version":1"#, r#""schema_version":2"#),
            report.replace(r#""calls":7"#, r#""calls":8"#),
            report.replace(r#""iterations":11"#, r#""iterations":10"#),
            legacy.replace(r#""fill_in":4"#, r#""fill_in":5"#),
        ] {
            assert!(read(&bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn phase_totals_are_exact_even_when_lu_calls_exceed_u64() {
        let counts = PhaseCounters {
            lu_factorizations: u64::MAX,
            lu_refactorizations: 1,
            ..Default::default()
        };
        let report = counts.json();
        assert!(report.contains(r#""calls":18446744073709551616,"#));
        assert!(report.contains(r#""factorizations":18446744073709551615,"#));
        assert_eq!(
            PhaseCounters::from_stderr(&format!("phase_counters={report}")).unwrap(),
            counts
        );
    }

    #[test]
    fn aggregate_is_independent_of_trial_order_and_batch_boundaries() {
        let trial = |structural_nnz, factor_nnz| PhaseCounters {
            newton_iterations: 3,
            lu_factorizations: 1,
            lu_refactorizations: 2,
            structural_nnz,
            factor_nnz,
            lte_rejections: 4,
        };
        let mut serial = trial(7, 10);
        serial.merge(trial(15, 18));
        serial.merge(trial(31, 32));
        let mut batch = trial(31, 32);
        batch.merge(trial(15, 18));
        let mut parallel = PhaseCounters::default();
        parallel.merge(batch);
        parallel.merge(trial(7, 10));
        assert_eq!(parallel, serial);
        assert_eq!(
            serial.stderr_json(),
            r#"{"newton_iterations":9,"lu_factorizations":3,"lu_refactorizations":6,"structural_nnz":15,"factor_nnz":18,"lte_rejections":12,"fill_in":3}"#
        );
    }

    #[test]
    fn aggregate_preserves_large_integers_and_clamps_negative_fill() {
        let mut counts = PhaseCounters {
            newton_iterations: 1 << 53,
            structural_nnz: 15,
            factor_nnz: 10,
            ..Default::default()
        };
        counts.merge(PhaseCounters {
            newton_iterations: 1,
            ..Default::default()
        });
        let log = format!("phase_counters={}", counts.json());
        assert!(log.contains(r#""newton_iterations":9007199254740993"#));
        assert!(log.contains(r#""fill_in":0"#));
        assert_eq!(PhaseCounters::from_stderr(&log).unwrap(), counts);
    }
}
