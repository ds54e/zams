use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OsdiInitErrorReport {
    pub code: u32,
    pub parameter_id: Option<u32>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum OsdiError {
    LoadFailed(String),
    MissingSymbol(&'static str),
    UnsupportedVersion {
        major: u32,
        minor: u32,
    },
    NullDescriptor,
    InvalidDescriptor(String),
    QualificationFailed {
        model: String,
        reason: String,
    },
    UnknownModel(String),
    UnknownParam(String),
    SetupFailed {
        stage: &'static str,
        flags: u32,
        errors: Vec<OsdiInitErrorReport>,
    },
    EvalFailed {
        flags: u32,
    },
    LayoutMismatch(String),
    InvalidNodeIndex {
        index: usize,
        count: usize,
    },
    EmptyNoiseGrid,
    /// The frequency at this zero-based index is non-finite or non-positive.
    InvalidNoiseFrequency {
        index: usize,
        hz: f64,
    },
    /// The frequency at this zero-based index repeats or precedes its neighbor.
    NonIncreasingNoiseFrequency {
        index: usize,
        previous_hz: f64,
        hz: f64,
    },
    ChargeNotConserved {
        max_col_sum: f64,
    },
    UnsupportedFeature(String),
}

impl fmt::Display for OsdiError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "OSDI {self:?}")
    }
}
impl std::error::Error for OsdiError {}
pub type Result<T> = std::result::Result<T, OsdiError>;
