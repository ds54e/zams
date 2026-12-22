//! Attribute one campaign spec at one corner, before any top-k filtering.
use std::collections::BTreeMap;

#[derive(Clone)]
pub(crate) struct RankSpec {
    pub spec_name: String,
    pub corner: String,
    pub campaign_sigma: f64,
    pub n_runs: u64,
}

#[derive(Debug, PartialEq)]
pub(crate) enum RankStatus {
    Ranked,
    Nonlinear {
        adjoint_sigma: f64,
        campaign_sigma: f64,
        threshold: f64,
    },
    Unranked {
        reason: String,
    },
}

#[derive(Debug)]
pub(crate) struct RankRow {
    pub spec_name: String,
    pub corner: String,
    pub device_path: String,
    pub signed_share: f64,
    pub cumulative_share: f64,
    /// Signed square root of the device's variance contribution, in output units.
    pub sigma_contribution: f64,
}

pub(crate) struct Ranking {
    pub status: RankStatus,
    pub rows: Vec<RankRow>,
}

impl Ranking {
    pub fn unranked(reason: impl Into<String>) -> Self {
        Self {
            status: RankStatus::Unranked {
                reason: reason.into(),
            },
            rows: Vec::new(),
        }
    }
}

// Opposite-signed correlated terms may nearly cancel within or across devices.
#[derive(Default)]
struct Sum {
    value: f64,
    correction: f64,
}

impl Sum {
    fn add(&mut self, x: f64) -> f64 {
        let t = self.value + x;
        self.correction += if self.value.abs() >= x.abs() {
            (self.value - t) + x
        } else {
            (x - t) + self.value
        };
        self.value = t;
        t + self.correction
    }
}

impl RankSpec {
    /// Each term is s_i (R s)_i in the original draw coordinates. Squaring
    /// sensitivities after grouping would lose both signs and cross terms.
    pub fn rank<'a>(
        &self,
        variance: f64,
        terms: impl IntoIterator<Item = (Option<&'a str>, f64)>,
    ) -> Ranking {
        if self.n_runs == 0 || !self.campaign_sigma.is_finite() || self.campaign_sigma < 0. {
            return Ranking::unranked("invalid campaign sigma or run count");
        }
        if !variance.is_finite() || variance < 0. {
            return Ranking::unranked("invalid adjoint variance");
        }
        let adjoint_sigma = variance.sqrt();
        let campaign_sigma = self.campaign_sigma;
        let threshold = 3. / (2. * self.n_runs as f64).sqrt() + 0.10;
        let status =
            if (adjoint_sigma - campaign_sigma).abs() / campaign_sigma.max(1e-30) > threshold {
                RankStatus::Nonlinear {
                    adjoint_sigma,
                    campaign_sigma,
                    threshold,
                }
            } else {
                RankStatus::Ranked
            };
        // A flat first derivative can itself be evidence of nonlinearity.
        // Preserve the comparison, but never divide by zero to make rows.
        if variance == 0. {
            return if status == RankStatus::Ranked {
                Ranking::unranked("zero adjoint variance")
            } else {
                Ranking {
                    status,
                    rows: Vec::new(),
                }
            };
        }
        let mut devices = BTreeMap::<&str, Sum>::new();
        for (owner, term) in terms {
            let Some(path) = owner else {
                if term != 0. {
                    return Ranking::unranked(
                        "nonzero variance contribution without a device owner",
                    );
                }
                continue;
            };
            devices.entry(path).or_default().add(term);
        }
        let mut rows: Vec<_> = devices
            .into_iter()
            .map(|(path, sum)| {
                let contribution = sum.value + sum.correction;
                RankRow {
                    spec_name: self.spec_name.clone(),
                    corner: self.corner.clone(),
                    device_path: path.to_owned(),
                    signed_share: contribution / variance,
                    cumulative_share: 0.,
                    sigma_contribution: contribution.abs().sqrt().copysign(contribution),
                }
            })
            .collect();
        rows.sort_by(|a, b| {
            b.signed_share
                .abs()
                .total_cmp(&a.signed_share.abs())
                .then_with(|| a.device_path.cmp(&b.device_path))
        });
        let mut cumulative = Sum::default();
        for row in &mut rows {
            row.cumulative_share = cumulative.add(row.signed_share);
        }
        if !rows
            .last()
            .is_some_and(|row| (row.cumulative_share - 1.).abs() <= 1e-12)
        {
            return Ranking::unranked("device contributions do not resolve total variance");
        }

        Ranking { status, rows }
    }
}
