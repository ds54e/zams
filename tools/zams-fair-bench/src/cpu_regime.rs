/// Council bands for a measured 16-thread large-mesh Zams/peer time ratio.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CpuRegimeGate {
    Competitive,
    SolverTrackResponse,
    DocumentedNonGoalQuotedBasis,
}

impl CpuRegimeGate {
    pub const MAX_RMS_UV: f64 = 17.0;

    /// Use the worse of the two RMS errors against the same tight cx trace.
    /// Missing, nonphysical or unmatched measurements cannot produce a verdict.
    pub fn evaluate(gap_x: f64, rms_uv: f64) -> Option<Self> {
        if !gap_x.is_finite() || gap_x <= 0. || !(0.0..=Self::MAX_RMS_UV).contains(&rms_uv) {
            return None;
        }
        Some(if gap_x <= 5. {
            Self::Competitive
        } else if gap_x <= 20. {
            Self::SolverTrackResponse
        } else {
            Self::DocumentedNonGoalQuotedBasis
        })
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Competitive => "COMPETITIVE",
            Self::SolverTrackResponse => "SOLVER_TRACK_RESPONSE",
            Self::DocumentedNonGoalQuotedBasis => "DOCUMENTED_NON_GOAL_QUOTED_BASIS",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::CpuRegimeGate::{self, *};

    #[test]
    fn inclusive_bands_require_finite_matched_measurements() {
        for (gap, band) in [
            (0.25, Competitive),
            (5., Competitive),
            (5_f64.next_up(), SolverTrackResponse),
            (20., SolverTrackResponse),
            (20_f64.next_up(), DocumentedNonGoalQuotedBasis),
        ] {
            assert_eq!(CpuRegimeGate::evaluate(gap, 17.), Some(band));
            assert_eq!(CpuRegimeGate::evaluate(gap, 17_f64.next_up()), None);
        }
        for bad in [-1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(CpuRegimeGate::evaluate(1., bad), None);
            assert_eq!(CpuRegimeGate::evaluate(bad, 0.), None);
        }
        assert_eq!(CpuRegimeGate::evaluate(0., 0.), None);
    }
}
