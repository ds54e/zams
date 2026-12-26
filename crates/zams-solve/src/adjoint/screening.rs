//! First-order screens in independent standard normal coordinates.
use super::{AdjointTape, TransientParameter};
use crate::{error, DcMismatchDerivative, Result};

/// A one-sided specification in output units.
#[derive(Clone, Copy, Debug)]
pub enum YieldLimit {
    /// Values above this limit fail.
    Upper(f64),
    /// Values below this limit fail.
    Lower(f64),
}

/// Local Gaussian estimate on a fixed event path, not a nonlinear certificate.
#[derive(Clone, Copy, Debug)]
pub struct YieldEstimate {
    /// Distance to failure in standard deviations, negative if nominal fails.
    pub margin_sigma: f64,
    /// Probability of meeting the specification.
    pub yield_probability: f64,
    /// Computed directly for rare failures even when yield rounds to one.
    pub failure_probability: f64,
}

// Same centered series and Laplace continued fraction as the CLI's
// spectre/statistics/normal. Evaluate the smaller probability first.
pub(crate) fn normal_tail(x: f64) -> f64 {
    let scale = (2. * std::f64::consts::PI).sqrt();
    if x >= 2. {
        let fraction = (1..=96).rev().fold(0., |f, k| f64::from(k) / (x + f));
        return (-0.5 * x * x).exp() / (scale * (x + fraction));
    }
    let mut term = x;
    let mut sum = x;
    for k in 1..=24 {
        term *= -0.5 * x * x / f64::from(k);
        sum += term / f64::from(2 * k + 1);
    }
    0.5 - sum / scale
}

/// Linear model J(z) = nominal + sᵀz, with independent N(0,1) innovations.
/// Reuse one adjoint for multiple upper or lower limits. Screening is local
/// to the recorded event path and does not certify a failure probability.
#[derive(Debug)]
pub struct RareEventScreen {
    nominal: f64,
    sigma: f64,
    sensitivities: Vec<f64>,
}

/// Closest point on the linearized limit surface in standard normal space.
#[derive(Debug)]
pub struct RareEventBoundary {
    /// Signed distance in output standard deviations. Negative for lower limits.
    pub signed_sigma: f64,
    /// Minimum-norm shift in the original draw order. A candidate for
    /// [crate::prove::ProveConfig::shifts] when draws match the simulated
    /// innovations one for one. Verify the event on the nonlinear model.
    pub shift: Vec<f64>,
}

impl RareEventScreen {
    /// Supply signed changes per independent standardized draw, in draw order.
    /// Fold shared or correlated physical variations into the draw loadings
    /// before constructing the screen.
    pub fn new(nominal: f64, sensitivities: Vec<f64>) -> Result<Self> {
        if !nominal.is_finite() || !crate::linear::all_finite(&sensitivities) {
            return Err(error("non-finite rare-event linearization"));
        }
        // Fixed draw order. Avoid squaring very large or very small sensitivities.
        let sigma = sensitivities
            .iter()
            .filter(|&&s| s != 0.)
            .fold(0_f64, |norm, &s| norm.hypot(s));
        if !sigma.is_finite() || sigma == 0. {
            return Err(error("rare-event screen needs a finite nonzero gradient"));
        }
        Ok(Self {
            nominal,
            sigma,
            sensitivities,
        })
    }

    pub fn nominal(&self) -> f64 {
        self.nominal
    }

    pub fn sigma(&self) -> f64 {
        self.sigma
    }

    /// Signed output gradient in independent draw order, before ranking.
    pub fn sensitivities(&self) -> &[f64] {
        &self.sensitivities
    }

    /// Estimate yield without constructing a shift vector. For an upper
    /// limit L the margin is (L - nominal) / sigma. Lower limits reverse it.
    pub fn estimate_yield(&self, limit: YieldLimit) -> Result<YieldEstimate> {
        let margin_sigma = match limit {
            YieldLimit::Upper(value) => self.distance(value)?,
            YieldLimit::Lower(value) => -self.distance(value)?,
        };
        let small = normal_tail(margin_sigma.abs());
        let (yield_probability, failure_probability) = if margin_sigma < 0. {
            (small, 1. - small)
        } else {
            (1. - small, small)
        };
        Ok(YieldEstimate {
            margin_sigma,
            yield_probability,
            failure_probability,
        })
    }

    /// Draw indices and signed sensitivities in decreasing order of absolute
    /// influence. Equal magnitudes retain draw order, including signed zeros.
    pub fn ranked_draws(&self, limit: usize) -> Vec<(usize, f64)> {
        let k = limit.min(self.sensitivities.len());
        if k == 0 {
            return Vec::new();
        }
        let strongest = |a: &(usize, f64), b: &(usize, f64)| {
            b.1.abs().total_cmp(&a.1.abs()).then_with(|| a.0.cmp(&b.0))
        };
        // Compact every k contenders in place. Once k draws meet the cutoff,
        // a later tie cannot displace any of them, even for opposite signs.
        let mut draws = Vec::with_capacity((2 * k).min(self.sensitivities.len()));
        let mut cutoff = -1.;
        for (i, &s) in self.sensitivities.iter().enumerate() {
            if s.abs() <= cutoff {
                continue;
            }
            draws.push((i, s));
            if draws.len() == 2 * k {
                let (_, kth, _) = draws.select_nth_unstable_by(k - 1, strongest);
                cutoff = kth.1.abs();
                draws.truncate(k);
            }
        }
        draws.sort_unstable_by(strongest);
        draws.truncate(k);
        draws
    }

    fn distance(&self, limit: f64) -> Result<f64> {
        let delta = limit - self.nominal;
        let signed_sigma = if delta.is_finite() {
            delta / self.sigma
        } else {
            limit / self.sigma - self.nominal / self.sigma
        };
        if !signed_sigma.is_finite() {
            return Err(error("non-finite rare-event boundary distance"));
        }
        Ok(signed_sigma)
    }

    /// Solve sᵀz = limit - nominal for the shortest z. The shift points
    /// toward the boundary on either side of the nominal value.
    pub fn boundary(&self, limit: f64) -> Result<RareEventBoundary> {
        let signed_sigma = self.distance(limit)?;
        let shift = self
            .sensitivities
            .iter()
            .map(|s| (s / self.sigma) * signed_sigma)
            .collect();
        Ok(RareEventBoundary {
            signed_sigma,
            shift,
        })
    }
}

/// Physical output gradient retained for repeated sparse loading projections.
#[derive(Debug)]
pub struct RareEventGradient {
    nominal: f64,
    parameters: Vec<DcMismatchDerivative>,
}

impl RareEventGradient {
    /// Prepare an existing linearization, e.g. the time and parameters from
    /// [super::TimingSensitivity]. Zero gradients are valid until screening.
    pub fn new(nominal: f64, parameters: Vec<DcMismatchDerivative>) -> Result<Self> {
        if !nominal.is_finite()
            || parameters.is_empty()
            || parameters
                .iter()
                .any(|p| !p.nominal.is_finite() || !p.derivative.is_finite())
        {
            return Err(error("invalid rare-event physical gradient"));
        }
        Ok(Self {
            nominal,
            parameters,
        })
    }

    pub fn nominal(&self) -> f64 {
        self.nominal
    }

    /// Card values and signed physical derivatives in request order.
    pub fn parameters(&self) -> &[DcMismatchDerivative] {
        &self.parameters
    }

    /// Project onto independent sparse columns of (parameter index, loading)
    /// in native units per standard deviation. Repeated entries add in order.
    pub fn project(&self, draws: &[impl AsRef<[(usize, f64)]>]) -> Result<RareEventScreen> {
        validate_draws(self.parameters.len(), draws)?;
        self.project_validated(draws)
    }

    fn project_validated(&self, draws: &[impl AsRef<[(usize, f64)]>]) -> Result<RareEventScreen> {
        // Project directly so that neither the individual squares nor the
        // variance need to be representable. Keep sparse column order and
        // retain the low word when shared parameters nearly cancel.
        let sensitivities = draws
            .iter()
            .map(|draw| {
                // The first product added to -0 is exact, including its sign.
                let Some((&(first, load), rest)) = draw.as_ref().split_first() else {
                    return -0.;
                };
                let mut sum = load * self.parameters[first].derivative;
                let mut tail = 0.;
                for &(i, loading) in rest {
                    let (next, low) =
                        crate::linear::two_sum(sum, loading * self.parameters[i].derivative);
                    sum = next;
                    tail += low;
                }
                // Adding an empty +0 correction would erase a negative zero.
                if tail == 0. {
                    sum
                } else {
                    sum + tail
                }
            })
            .collect();
        RareEventScreen::new(self.nominal, sensitivities)
    }
}

fn validate_draws(count: usize, draws: &[impl AsRef<[(usize, f64)]>]) -> Result<()> {
    if draws.is_empty() {
        return Err(error("rare-event screen needs draws"));
    }
    for &(i, loading) in draws.iter().flat_map(|d| d.as_ref()) {
        if i >= count || !loading.is_finite() {
            return Err(error("invalid rare-event draw index or loading"));
        }
    }
    Ok(())
}

impl AdjointTape {
    /// Prepare one physical gradient for multiple variation models. Objective
    /// rows and parameter order follow [Self::stage_gradient].
    pub fn rare_event_gradient(
        &self,
        objective: &[Vec<f64>],
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<RareEventGradient> {
        if params.is_empty() {
            return Err(error("rare-event gradient needs parameters"));
        }
        let gradient = self.stage_gradient(objective, params, workers)?;
        RareEventGradient::new(self.stage_output(objective), gradient)
    }

    /// Prepare a reusable rare-event screen with one reverse sweep. The
    /// stage weights and sparse loading columns follow [Self::mismatch_projected].
    /// Each column is an independent innovation and may move several parameters.
    pub fn rare_event_screen(
        &self,
        objective: &[Vec<f64>],
        params: &[TransientParameter],
        draws: &[impl AsRef<[(usize, f64)]>],
        workers: usize,
    ) -> Result<RareEventScreen> {
        validate_draws(params.len(), draws)?;
        self.rare_event_gradient(objective, params, workers)?
            .project_validated(draws)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, Config, Method, Simulator};

    const SIX_SIGMA_TAIL: f64 = 9.865_876_450_376_98e-10;

    #[test]
    fn rare_event_yield_resolves_both_tails_and_nominal_failures() -> Result<()> {
        let screen = RareEventScreen::new(3., vec![-2.])?;
        for (z, reference) in [
            (0., 0.5),
            (1., 0.15865525393145705),
            (2., 0.02275013194817921),
            (6., SIX_SIGMA_TAIL),
            (10., 7.619853024160526e-24),
        ] {
            let high = 3. + 2. * z;
            let low = 3. - 2. * z;
            let upper = screen.estimate_yield(YieldLimit::Upper(high))?;
            let lower = screen.estimate_yield(YieldLimit::Lower(low))?;
            assert_eq!(upper.margin_sigma, z);
            assert_eq!(lower.margin_sigma, z);
            assert!((upper.failure_probability / reference - 1.).abs() < 1e-14);
            assert!((upper.yield_probability - (1. - reference)).abs() <= f64::EPSILON);
            assert_eq!(lower.failure_probability, upper.failure_probability);
            assert_eq!(lower.yield_probability, upper.yield_probability);
            for reversed in [YieldLimit::Lower(high), YieldLimit::Upper(low)] {
                let failed = screen.estimate_yield(reversed)?;
                assert_eq!(failed.margin_sigma, -z);
                assert_eq!(failed.yield_probability, upper.failure_probability);
                assert_eq!(failed.failure_probability, upper.yield_probability);
            }
        }
        assert!(screen.estimate_yield(YieldLimit::Upper(f64::NAN)).is_err());
        assert!(screen
            .estimate_yield(YieldLimit::Lower(f64::INFINITY))
            .is_err());
        Ok(())
    }

    #[test]
    fn rare_event_gradient_reuses_signed_physical_axes() -> Result<()> {
        let axis = |derivative| DcMismatchDerivative {
            nominal: -0.,
            derivative,
        };
        let gradient = RareEventGradient::new(-0., vec![axis(-2.), axis(3.), axis(-0.)])?;
        assert_eq!(gradient.nominal().to_bits(), (-0_f64).to_bits());
        assert_eq!(
            gradient.parameters()[2].derivative.to_bits(),
            (-0_f64).to_bits()
        );
        let independent = gradient.project(&[[(0, 2.)], [(1, 1.)], [(2, 1.)]])?;
        assert_eq!(independent.sigma(), 5.);
        assert!(independent
            .sensitivities()
            .iter()
            .map(|v| v.to_bits())
            .eq([-4_f64, 3., -0.].map(f64::to_bits)));
        let shared = gradient.project(&[[(0, 2.), (1, 1.)]])?;
        assert_eq!(shared.sensitivities(), &[-1.]);
        let at_limit = shared.estimate_yield(YieldLimit::Lower(0.))?;
        assert_eq!(at_limit.margin_sigma.to_bits(), (-0_f64).to_bits());
        assert!(gradient.project(&[[(0, 3.), (1, 2.)]]).is_err());
        assert!(gradient.project(&[[(3, 1.)]]).is_err());
        assert!(gradient.project(&[[(0, f64::MAX)]]).is_err());
        assert!(RareEventGradient::new(0., vec![]).is_err());
        assert!(RareEventGradient::new(0., vec![axis(f64::NAN)]).is_err());
        assert!(RareEventGradient::new(f64::INFINITY, vec![axis(1.)]).is_err());
        Ok(())
    }

    #[test]
    fn rare_event_limits_preserve_draw_order_and_zero_signs() -> Result<()> {
        let screen = RareEventScreen::new(-0., vec![3., -4., -0., 0.])?;
        assert_eq!(screen.nominal().to_bits(), (-0_f64).to_bits());
        assert_eq!(screen.sigma(), 5.);
        assert_eq!(screen.ranked_draws(2), [(1, -4.), (0, 3.)]);
        assert!(screen.ranked_draws(0).is_empty());
        let ranks = screen.ranked_draws(usize::MAX);
        assert_eq!(ranks[2].0, 2);
        assert_eq!(ranks[2].1.to_bits(), (-0_f64).to_bits());
        for sign in [1., -1.] {
            let boundary = screen.boundary(sign * 25.)?;
            assert_eq!(boundary.signed_sigma, sign * 5.);
            let expected = [3., -4., -0., 0.].map(|s| (sign * s).to_bits());
            assert!(boundary.shift.iter().map(|x| x.to_bits()).eq(expected));
        }
        let tied = RareEventScreen::new(0., vec![1., -1., 1.])?;
        assert_eq!(tied.ranked_draws(2), [(0, 1.), (1, -1.)]);
        Ok(())
    }

    #[test]
    fn rare_event_screen_rejects_invalid_inputs_and_scales_extreme_gradients() -> Result<()> {
        for s in [
            vec![],
            vec![-0., 0.],
            vec![f64::NAN],
            vec![f64::INFINITY],
            vec![f64::MAX; 2],
        ] {
            assert!(RareEventScreen::new(1., s).is_err());
        }
        assert!(RareEventScreen::new(f64::INFINITY, vec![1.]).is_err());
        let small = RareEventScreen::new(0., vec![-1e-200])?;
        assert_eq!(small.boundary(6e-200)?.shift, [-6.]);
        assert!(small.boundary(f64::MAX).is_err());
        assert!(small.boundary(f64::NAN).is_err());
        let large = RareEventScreen::new(-f64::MAX, vec![f64::MAX])?;
        assert_eq!(large.boundary(f64::MAX)?.shift, [2.]);
        Ok(())
    }

    #[test]
    fn rare_event_tape_shared_draws_are_bit_exact_across_workers() -> Result<()> {
        let run = |workers| -> Result<Vec<u64>> {
            let circuit =
                parse_netlist("* divider\nV1 in 0 DC 2\nR1 in out 1k\nR2 out 0 1k\n.end\n")?;
            let out = circuit.node("out").unwrap().0;
            let config = Config {
                osdi_workers: workers,
                adaptive: false,
                method: Method::TrBdf2,
                initial_step: 1e-9,
                max_step: 1e-9,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit, config, vec![], true)?;
            let tape = AdjointTape::record(&mut sim, 2e-9)?;
            let mut weights: Vec<_> = tape.samples().map(|(_, x)| vec![0.; x.len()]).collect();
            weights.last_mut().unwrap()[out] = 1.;
            let params: Vec<_> = ["r1", "r2", "v1"]
                .into_iter()
                .cycle()
                .take(21)
                .map(|name| TransientParameter::Primitive(name.into()))
                .collect();
            // dV/dR1 = -0.0005, dV/dR2 = +0.0005, dV/dV1 = 0.5.
            let draws = [
                vec![(0, 30.), (1, -30.)],
                vec![(20, 1e16), (20, 0.08), (20, -1e16)],
                vec![(20, -0.)],
            ];
            let screen = tape.rare_event_screen(&weights, &params, &draws, workers)?;
            let physical = tape.rare_event_gradient(&weights, &params, workers)?;
            assert_eq!(physical.parameters().len(), params.len());
            for (i, parameter) in physical.parameters().iter().enumerate() {
                let expected = [-0.0005, 0.0005, 0.5][i % 3];
                assert!((parameter.derivative - expected).abs() < 1e-13);
            }
            let projected = physical.project(&draws)?;
            assert!(projected
                .sensitivities()
                .iter()
                .map(|x| x.to_bits())
                .eq(screen.sensitivities().iter().map(|x| x.to_bits())));
            let estimate = projected.estimate_yield(YieldLimit::Upper(1.3))?;
            assert!((estimate.failure_probability / SIX_SIGMA_TAIL - 1.).abs() < 1e-10);
            assert!((screen.nominal() - 1.).abs() < 1e-13);
            assert!((screen.sigma() - 0.05).abs() < 1e-13);
            let boundary = screen.boundary(1.3)?;
            assert!((boundary.signed_sigma - 6.).abs() < 1e-12);
            assert!((boundary.shift[0] + 3.6).abs() < 1e-12);
            assert!((boundary.shift[1] - 4.8).abs() < 1e-12);
            assert_eq!(boundary.shift[2].to_bits(), (-0_f64).to_bits());
            assert!(tape
                .rare_event_screen(&weights, &params, &[[(2, f64::NAN)]], workers)
                .is_err());
            assert!(tape
                .rare_event_screen(&weights, &params, &draws, 0)
                .is_err());
            assert!(tape
                .rare_event_screen(&weights, &params, &[[(21, 1.)]], workers)
                .is_err());
            Ok([screen.nominal(), screen.sigma(), boundary.signed_sigma]
                .into_iter()
                .chain([
                    estimate.margin_sigma,
                    estimate.failure_probability,
                    estimate.yield_probability,
                ])
                .chain(
                    physical
                        .parameters()
                        .iter()
                        .flat_map(|p| [p.nominal, p.derivative]),
                )
                .chain(boundary.shift)
                .chain(screen.sensitivities)
                .map(f64::to_bits)
                .collect())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }
}
