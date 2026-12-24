// The module is wired in by the v0.33 rebase; see HOOK_NOTE.md. Until then
// the public surface is reachable only through the clean-room integration
// tests, so the binary build must not treat it as dead code.
#![allow(dead_code)]

//! Signal-integrity mask and compliance verdicts for the v0.34.0 SI checker.
//!
//! The checker consumes two-sided interval measurements (`[lo, hi]`) and
//! compares them against one- or two-sided masks. The output is exit-code
//! compatible with the v0.34.0 CLI contract:
//!
//! | Exit | Condition                                                            |
//! |------|----------------------------------------------------------------------|
//! | 0    | G3-confirmed PASS. The interval is strictly inside the mask.         |
//! | 1    | G3-confirmed FAIL. The interval is strictly outside the mask.        |
//! | 3    | Invalid input: non-finite bounds or an inverted interval or mask.    |
//! | 5    | INCONCLUSIVE: the interval straddles a mask edge.                    |
//!
//! `zams.result/2` compatibility: each metric produces a [`Finding`] whose
//! `name`, `status`, `value` and `limits` fields are the ones the outer
//! envelope copies into `results` verbatim.

use std::fmt::Write as _;

/// Measured value together with its tolerance half-widths. The interval is
/// closed on both sides: `[value - lo_tol, value + hi_tol]`.
#[derive(Clone, Copy, Debug)]
pub struct Interval {
    pub lo: f64,
    pub hi: f64,
}

impl Interval {
    pub fn new(lo: f64, hi: f64) -> Result<Self, SiError> {
        if !lo.is_finite() || !hi.is_finite() {
            return Err(SiError::BadInput("non-finite interval"));
        }
        if lo > hi {
            return Err(SiError::BadInput("inverted interval: lo > hi"));
        }
        Ok(Self { lo, hi })
    }

    /// Exact point value disguised as a zero-width interval.
    pub fn point(value: f64) -> Result<Self, SiError> {
        Self::new(value, value)
    }

    pub fn contains(&self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
}

/// One- or two-sided acceptance mask. `None` means unbounded on that side.
#[derive(Clone, Copy, Debug, Default)]
pub struct Mask {
    pub lower: Option<f64>,
    pub upper: Option<f64>,
}

impl Mask {
    pub fn two_sided(lower: f64, upper: f64) -> Result<Self, SiError> {
        if !lower.is_finite() || !upper.is_finite() {
            return Err(SiError::BadInput("non-finite mask bound"));
        }
        if lower > upper {
            return Err(SiError::BadInput("inverted mask: lower > upper"));
        }
        Ok(Self {
            lower: Some(lower),
            upper: Some(upper),
        })
    }
    pub fn at_least(lower: f64) -> Result<Self, SiError> {
        if !lower.is_finite() {
            return Err(SiError::BadInput("non-finite mask bound"));
        }
        Ok(Self {
            lower: Some(lower),
            upper: None,
        })
    }
    pub fn at_most(upper: f64) -> Result<Self, SiError> {
        if !upper.is_finite() {
            return Err(SiError::BadInput("non-finite mask bound"));
        }
        Ok(Self {
            lower: None,
            upper: Some(upper),
        })
    }
}

/// Classification of a single compliance check.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Verdict {
    Pass,
    Fail,
    Inconclusive,
}

impl Verdict {
    /// Exit code reserved for this verdict in the v0.34.0 CLI contract.
    pub fn exit_code(&self) -> i32 {
        match self {
            Verdict::Pass => 0,
            Verdict::Fail => 1,
            Verdict::Inconclusive => 5,
        }
    }
    /// Slug used for the JSON `status` field.
    pub fn as_str(&self) -> &'static str {
        match self {
            Verdict::Pass => "pass",
            Verdict::Fail => "fail",
            Verdict::Inconclusive => "inconclusive",
        }
    }
}

/// Errors raised before a verdict can be reached. Each maps to exit 3.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SiError {
    BadInput(&'static str),
}

impl SiError {
    pub fn exit_code(&self) -> i32 {
        3
    }
    pub fn as_str(&self) -> &'static str {
        match self {
            SiError::BadInput(msg) => msg,
        }
    }
}

impl std::fmt::Display for SiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.as_str())
    }
}

/// Compare `interval` against `mask` under G3 (confirmed / straddling).
///
/// * Entirely inside the mask → [`Verdict::Pass`].
/// * Entirely outside → [`Verdict::Fail`].
/// * Straddles either edge → [`Verdict::Inconclusive`].
pub fn check_interval(interval: Interval, mask: Mask) -> Verdict {
    let below = mask.lower.is_some_and(|lo| interval.hi < lo);
    let above = mask.upper.is_some_and(|hi| interval.lo > hi);
    if below || above {
        return Verdict::Fail;
    }
    let under = mask.lower.is_some_and(|lo| interval.lo < lo);
    let over = mask.upper.is_some_and(|hi| interval.hi > hi);
    if under || over {
        return Verdict::Inconclusive;
    }
    Verdict::Pass
}

/// One SI metric result, shaped for a `zams.result/2` envelope.
#[derive(Clone, Debug)]
pub struct Finding {
    pub name: String,
    pub verdict: Verdict,
    pub interval: Interval,
    pub mask: Mask,
    pub unit: &'static str,
}

impl Finding {
    /// Serialise as the JSON object the v2 envelope copies verbatim under
    /// `results.<name>`. Keys sort alphabetically and floats round-trip.
    pub fn to_json(&self) -> String {
        let mut out = String::new();
        let _ = write!(
            out,
            "{{\"interval\":[{},{}],\"mask\":{},\"name\":{},\"status\":\"{}\",\"unit\":\"{}\"}}",
            self.interval.lo,
            self.interval.hi,
            render_mask(&self.mask),
            quote_json_str(&self.name),
            self.verdict.as_str(),
            self.unit,
        );
        out
    }
}

fn render_mask(mask: &Mask) -> String {
    let lo = mask
        .lower
        .map(|v| format!("{v}"))
        .unwrap_or_else(|| "null".into());
    let hi = mask
        .upper
        .map(|v| format!("{v}"))
        .unwrap_or_else(|| "null".into());
    format!("{{\"lower\":{lo},\"upper\":{hi}}}")
}

fn quote_json_str(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Fold the strictest verdict across a set of findings into one top-level
/// exit code. Priority follows the CLI contract: `3 > 1 > 5 > 0`. Errors
/// take precedence over any finding and are reported with their own code.
pub fn fold_exit(findings: &[Finding]) -> i32 {
    if findings.is_empty() {
        return 5;
    }
    let mut best_rank = 0_i32;
    for f in findings {
        best_rank = best_rank.max(rank(f.verdict.exit_code()));
    }
    unrank(best_rank)
}

/// Lift 0/1/3/5 to a strict rank. 3 beats 1 beats 5 beats 0.
fn rank(code: i32) -> i32 {
    match code {
        3 => 3,
        1 => 2,
        5 => 1,
        _ => 0,
    }
}
fn unrank(r: i32) -> i32 {
    match r {
        3 => 3,
        2 => 1,
        1 => 5,
        _ => 0,
    }
}

/// Signal-integrity declaration carried by a check-manifest case. This is
/// the shape consumed by the SI wiring; individual metrics are optional,
/// but a declared metric is always graded under G3.
#[derive(Clone, Debug, Default)]
pub struct SiCase {
    pub passivity: Option<Mask>,
    pub tdr: Option<Mask>,
    pub eye_height: Option<Mask>,
    pub eye_width: Option<Mask>,
    pub zmask: Option<Mask>,
}

/// Convenience builder that grades every declared metric and returns both
/// the per-metric findings and the folded exit code.
#[derive(Clone, Debug, Default)]
pub struct SiBatch {
    pub findings: Vec<Finding>,
}

impl SiBatch {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn grade(
        &mut self,
        name: impl Into<String>,
        interval: Interval,
        mask: Mask,
        unit: &'static str,
    ) {
        let verdict = check_interval(interval, mask);
        self.findings.push(Finding {
            name: name.into(),
            verdict,
            interval,
            mask,
            unit,
        });
    }
    pub fn exit(&self) -> i32 {
        fold_exit(&self.findings)
    }
}
