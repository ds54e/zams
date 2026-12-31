//! CI certificates for one waveform and one timing measurement on a common print grid.
//! Preserve the original bits, including signed zeros, through capture and replay.

/// Probe the binary64 behavior required by the solver without platform-specific
/// register access. Exercise both tie directions and gradual underflow.
/// Remember any failing solver lane for the lifetime of the CLI process.
pub fn fp_control_word_ok() -> bool {
    use std::hint::black_box;
    use std::sync::atomic::{AtomicBool, Ordering};
    static FAILED: AtomicBool = AtomicBool::new(false);
    let half = black_box(f64::EPSILON / 2.);
    let one = black_box(1_f64);
    let ok = one + half == one
        && one.next_up() + half == one.next_up().next_up()
        && black_box(f64::MIN_POSITIVE) * black_box(0.5) > 0.
        && black_box(f64::from_bits(1)) * black_box(2.) == f64::from_bits(2);
    if !ok {
        FAILED.store(true, Ordering::Relaxed);
    }
    !FAILED.load(Ordering::Relaxed)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DeterminismClass {
    D0StrictZeroUlp,
    D1SameBinaryCrossThread,
    /// Reserved until the caller can supply a bounded D2 policy.
    D2BoundedBudget,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Preset {
    Cx,
    Ax,
    Mx,
}

/// Stamp the actual execution tier when runtime dispatch overrides the build target.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IsaTier {
    Scalar,
    Sse2,
    Avx2,
    Avx2Fma,
    Avx512,
    Neon,
}

impl IsaTier {
    pub fn compiled() -> Self {
        if cfg!(target_feature = "avx512f") {
            Self::Avx512
        } else if cfg!(target_feature = "avx2") && cfg!(target_feature = "fma") {
            Self::Avx2Fma
        } else if cfg!(target_feature = "avx2") {
            Self::Avx2
        } else if cfg!(target_feature = "neon") {
            Self::Neon
        } else if cfg!(target_feature = "sse2") {
            Self::Sse2
        } else {
            Self::Scalar
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct CertRun<'a> {
    pub preset: Preset,
    pub threads: usize,
    /// Artifact identifier supplied by the build or benchmark harness.
    pub binary_id: &'a str,
    pub isa: IsaTier,
    pub times: &'a [f64],
    pub waveform: &'a [f64],
    pub spec_seconds: f64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CertViolation {
    MissingReference,
    InvalidThreadSet,
    InvalidRun,
    InvalidTolerance,
    WrongPreset,
    ProvenanceMismatch,
    GridMismatch,
    BitMismatch,
    WaveformBudget,
    SpecBudget,
    UnsupportedClass,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CertVerdict {
    Pass,
    Fail(Vec<CertViolation>),
}

#[derive(Debug, PartialEq)]
pub struct CertReport {
    pub verdict: CertVerdict,
    /// Largest pairwise distance under the bitwise requirement, including times and spec.
    pub max_ulp_diff: u64,
    /// Accuracy diagnostics below compare each candidate with every cx reference.
    pub max_reference_waveform_ulp: u64,
    pub max_waveform_abs_error: f64,
    pub max_waveform_relative_error: f64,
    pub worst_timepoint: Option<f64>,
    pub max_spec_delta: f64,
}

fn ordered(v: f64) -> u64 {
    let bits = v.to_bits();
    if v.is_sign_negative() {
        !bits
    } else {
        bits | (1 << 63)
    }
}

// The full span also catches two workers on opposite sides of the reference.
fn ulp_span(values: impl Iterator<Item = f64>) -> u64 {
    let (lo, hi) = values
        .map(ordered)
        .fold((u64::MAX, 0), |(lo, hi), v| (lo.min(v), hi.max(v)));
    hi.saturating_sub(lo)
}

/// Require exactly one run at each of 1, 4 and 8 threads and independent cx
/// reference data. D1 uses ||ax - cx||∞ / ||cx||∞. A zero reference requires
/// zero absolute error. Never interpolate, omit a missing point or ignore a NaN.
pub fn certify(
    class: DeterminismClass,
    runs: &[CertRun<'_>],
    references: &[CertRun<'_>],
    reltol: f64,
) -> CertReport {
    use CertViolation::*;
    use DeterminismClass::*;
    let mut violations = Vec::new();
    if class == D2BoundedBudget {
        violations.push(UnsupportedClass);
    }
    if references.is_empty() {
        violations.push(MissingReference);
    }
    if runs.len() != 3
        || ![1, 4, 8]
            .iter()
            .all(|&n| runs.iter().any(|r| r.threads == n))
    {
        violations.push(InvalidThreadSet);
    }
    let d1 = class == D1SameBinaryCrossThread;
    if d1 && (reltol <= 0. || !(10. * reltol).is_finite()) {
        violations.push(InvalidTolerance);
    }
    let expected = match class {
        D0StrictZeroUlp => Preset::Cx,
        D1SameBinaryCrossThread => Preset::Ax,
        D2BoundedBudget => Preset::Mx,
    };
    if runs.iter().any(|r| r.preset != expected)
        || references.iter().any(|r| r.preset != Preset::Cx)
    {
        violations.push(WrongPreset);
    }
    compare(class, runs, references, d1.then_some(reltol), violations)
}

/// Check repeatability within one preset, without claiming accuracy against cx.
/// D0 compares independent single-worker runs. D1 includes a single-worker
/// baseline and at least one other worker count from the same binary and ISA.
/// The fixed qualification matrix and accuracy budgets remain in [`certify`].
pub fn certify_reproducibility(class: DeterminismClass, runs: &[CertRun<'_>]) -> CertReport {
    use CertViolation::*;
    use DeterminismClass::*;
    let mut violations = Vec::new();
    let valid_threads = match class {
        D0StrictZeroUlp => runs.len() >= 2 && runs.iter().all(|r| r.threads == 1),
        D1SameBinaryCrossThread => {
            runs.iter().any(|r| r.threads == 1) && runs.iter().any(|r| r.threads > 1)
        }
        D2BoundedBudget => {
            violations.push(UnsupportedClass);
            false
        }
    };
    if !valid_threads {
        violations.push(InvalidThreadSet);
    }
    if runs.iter().any(|r| r.preset != runs[0].preset) {
        violations.push(WrongPreset);
    }
    compare(class, runs, &[], None, violations)
}

fn compare(
    class: DeterminismClass,
    runs: &[CertRun<'_>],
    references: &[CertRun<'_>],
    accuracy_reltol: Option<f64>,
    mut violations: Vec<CertViolation>,
) -> CertReport {
    use CertViolation::*;
    let mut report = CertReport {
        verdict: CertVerdict::Pass,
        max_ulp_diff: 0,
        max_reference_waveform_ulp: 0,
        max_waveform_abs_error: 0.,
        max_waveform_relative_error: 0.,
        worst_timepoint: None,
        max_spec_delta: 0.,
    };
    if class == DeterminismClass::D1SameBinaryCrossThread
        && runs
            .iter()
            .any(|r| r.binary_id != runs[0].binary_id || r.isa != runs[0].isa)
    {
        violations.push(ProvenanceMismatch);
    }
    if runs.iter().chain(references).any(|r| {
        r.threads == 0
            || r.binary_id.trim().is_empty()
            || r.times.is_empty()
            || r.times.len() != r.waveform.len()
            || !r.spec_seconds.is_finite()
            || !r.times.iter().chain(r.waveform).all(|x| x.is_finite())
            || r.times.windows(2).any(|w| w[0] >= w[1])
    }) {
        violations.push(InvalidRun);
    }
    if !violations.is_empty() {
        report.verdict = CertVerdict::Fail(violations);
        return report;
    }

    let strict = runs
        .iter()
        .chain(references.iter().filter(|_| accuracy_reltol.is_none()));
    let times = runs[0].times;
    if runs
        .iter()
        .chain(references)
        .any(|r| !crate::sparse_lu::same_stamp(r.times, times))
    {
        violations.push(GridMismatch);
    }
    report.max_ulp_diff = ulp_span(strict.clone().map(|r| r.spec_seconds));
    for i in 0..times.len() {
        let aligned = strict.clone().filter(|r| i < r.times.len());
        report.max_ulp_diff = report
            .max_ulp_diff
            .max(ulp_span(aligned.clone().map(|r| r.times[i])))
            .max(ulp_span(aligned.map(|r| r.waveform[i])));
    }
    if report.max_ulp_diff != 0 {
        violations.push(BitMismatch);
    }
    let mut spec_failed = false;
    for cx in references {
        let peak = cx.waveform.iter().fold(0_f64, |p, v| p.max(v.abs()));
        for r in runs {
            let delta = (r.spec_seconds - cx.spec_seconds).abs();
            report.max_spec_delta = report.max_spec_delta.max(delta);
            spec_failed |= delta > (0.001 * cx.spec_seconds.abs()).max(1e-12);
            if !crate::sparse_lu::same_stamp(r.times, cx.times) {
                continue;
            }
            for ((&t, &v), &ref_v) in r.times.iter().zip(r.waveform).zip(cx.waveform) {
                let ulp = ordered(v).abs_diff(ordered(ref_v));
                report.max_reference_waveform_ulp = report.max_reference_waveform_ulp.max(ulp);
                let error = (v - ref_v).abs();
                if error > report.max_waveform_abs_error {
                    report.max_waveform_abs_error = error;
                    report.worst_timepoint = Some(t);
                }
                if error > 0. {
                    report.max_waveform_relative_error =
                        report.max_waveform_relative_error.max(error / peak);
                }
            }
        }
    }
    if let Some(reltol) = accuracy_reltol {
        if report.max_waveform_relative_error > 10. * reltol {
            violations.push(WaveformBudget);
        }
        if spec_failed {
            violations.push(SpecBudget);
        }
    }
    if !violations.is_empty() {
        report.verdict = CertVerdict::Fail(violations);
    }
    report
}

#[cfg(test)]
mod tests {
    use super::{CertVerdict::*, CertViolation::*, DeterminismClass::*, *};

    fn run(threads: usize) -> CertRun<'static> {
        CertRun {
            threads,
            preset: Preset::Cx,
            binary_id: "build-a",
            isa: IsaTier::Scalar,
            times: &[0., 1.],
            waveform: &[-1., 0.],
            spec_seconds: 0.,
        }
    }

    #[test]
    fn empty_ulp_span_is_zero() {
        assert_eq!(ulp_span(std::iter::empty()), 0);
    }

    #[test]
    fn d0_spans_both_sides_of_reference_and_distinguishes_zeros() {
        let mut runs = [1, 4, 8].map(run);
        let reference = [run(1)];
        runs[1].waveform = &[-1., -0.];
        let report = certify(D0StrictZeroUlp, &runs, &reference, 0.);
        assert_eq!(report.verdict, Fail(vec![BitMismatch]));
        assert_eq!(report.max_ulp_diff, 1);
        let above = [(-1_f64).next_up(), 0.];
        let below = [(-1_f64).next_down(), 0.];
        runs[1].waveform = &above;
        runs[2].waveform = &below;
        let report = certify(D0StrictZeroUlp, &runs, &reference, 0.);
        assert_eq!(report.max_ulp_diff, 2);
        assert_eq!(report.max_reference_waveform_ulp, 1);
        assert_eq!(report.worst_timepoint, Some(0.));
        assert_eq!(report.max_waveform_abs_error, f64::EPSILON);
        let mut refs = [run(1), run(4)];
        refs[1].spec_seconds = f64::from_bits(1);
        let report = certify(D0StrictZeroUlp, &[1, 4, 8].map(run), &refs, 0.);
        assert_eq!(report.verdict, Fail(vec![BitMismatch]));
        assert_eq!(report.max_ulp_diff, 1);
    }

    #[test]
    fn d1_inclusive_wave_and_timing_budgets() {
        let mut ax = [1, 4, 8].map(|threads| CertRun {
            preset: Preset::Ax,
            waveform: &[-1., 0.125],
            spec_seconds: 1e-12,
            ..run(threads)
        });
        let check = |runs: &[CertRun], t| {
            let cx = CertRun {
                spec_seconds: t,
                ..run(1)
            };
            certify(D1SameBinaryCrossThread, runs, &[cx], 0.0125)
        };
        let report = check(&ax, 0.);
        assert_eq!(report.verdict, Pass);
        assert_eq!(report.max_ulp_diff, 0);
        assert_eq!(report.max_waveform_relative_error, 0.125);
        assert_eq!(report.max_spec_delta, 1e-12);
        assert_eq!(report.worst_timepoint, Some(1.));
        for r in &mut ax {
            r.spec_seconds = 1001.;
        }
        assert_eq!(check(&ax, 1000.).verdict, Pass);
        let over = [-1., 0.125_f64.next_up()];
        for r in &mut ax {
            r.waveform = &over;
            r.spec_seconds = 1e-12_f64.next_up();
        }
        assert_eq!(
            check(&ax, 0.).verdict,
            Fail(vec![WaveformBudget, SpecBudget])
        );
    }
}
