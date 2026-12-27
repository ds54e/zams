//! Translate between the independent proposal and the deck's draw order.
use super::{Point, Result, Trial, TrialStatus};
use crate::{
    analysis::{dcmatch, mc::summary::Limit, tranmatch, Table},
    deck::LoadedDeck,
    front::{DrawLedger, DrawSites},
};
use zams_solve::high_sigma::{Proposal, Reason};

pub(super) const SCALES: [f64; 3] = [2., 3., 4.];

pub(super) struct Sampling {
    pub proposal: Proposal,
    pub scaled: bool,
    // The importance sampler needs the joint event. Corner searches
    // instead validate their own single metric in Surface::metric.
    required: Vec<usize>,
    pub(super) sites: DrawSites,
    pub(super) keys: Vec<u64>,
    lower: Option<Vec<Vec<f64>>>,
}

impl Sampling {
    pub fn unsupported(&self) -> bool {
        self.sites.unsupported()
    }

    pub fn draw(&self, run: u64) -> (Vec<f64>, f64) {
        if self.scaled {
            (self.proposal.scaled(run, SCALES[run as usize % 3]), 1.)
        } else {
            self.proposal.sample(run)
        }
    }

    fn inject(&self, x: &[f64]) -> DrawLedger {
        let coordinates = self
            .keys
            .iter()
            .enumerate()
            .map(|(i, &key)| {
                let z = self
                    .lower
                    .as_ref()
                    .map_or(x[i], |l| l[i].iter().zip(x).map(|(a, b)| a * b).sum());
                (key, z)
            })
            .collect();
        DrawLedger::latent(coordinates)
    }
}

impl Point<'_> {
    pub(super) fn prepare(
        &mut self,
        metrics: &[String],
        limits: &[Limit],
        seed: u64,
        scaled: bool,
    ) -> Result<()> {
        let mut sampling = self.distribution(seed, scaled)?;
        sampling.required = limits.iter().map(|limit| limit.axis().0).collect();
        let mut proposal = Proposal::new(seed, sampling.keys.len());
        if sampling.unsupported() {
            proposal.veto = Some(Reason::UnsupportedDistribution);
        } else if !scaled {
            for (i, limit) in limits.iter().enumerate() {
                let (column, threshold, sign) = limit.axis();
                let observe = |x: &[f64]| self.injected(&sampling, x, 0, metrics).ok();
                let value = |x: &[f64]| {
                    let trial = observe(x)?;
                    let v = f64::from_bits(*trial.metric_bits.get(column)?);
                    Some(sign * (v - threshold))
                };
                let failed = |x: &[f64]| {
                    let trial = observe(x)?;
                    // Once all centers are present, audit the full joint
                    // event, including failures caused only by .assert.
                    if i + 1 == limits.len() {
                        super::report::joint_failure(&trial, limits)
                    } else {
                        Some(!limit.accepts(f64::from_bits(*trial.metric_bits.get(column)?)))
                    }
                };
                proposal.pilot_with_event(value, failed, |x| {
                    if column < self.request.probe_count() {
                        if let Ok(s) = self.adjoint(&sampling, x, &metrics[column]) {
                            return Some(s.into_iter().map(|v| sign * v).collect());
                        }
                    }
                    // Conditional .meas and unsupported adjoint axes use paired,
                    // cold solves at exactly the same latent coordinates.
                    let mut z = x.to_vec();
                    let h = 0.001;
                    (0..x.len())
                        .map(|i| {
                            z[i] = x[i] + h;
                            let plus = value(&z)?;
                            z[i] = x[i] - h;
                            let minus = value(&z)?;
                            z[i] = x[i];
                            Some((plus - minus) / (2. * h))
                        })
                        .collect()
                });
                // An absolute-value metric can have a zero paired gradient
                // exactly between two lobes. A cusp has a first-order even
                // difference, unlike a smooth stationary point (second order).
                if proposal.veto == Some(Reason::NoGradient) && !sampling.keys.is_empty() {
                    let zero = vec![0.; sampling.keys.len()];
                    if let Some(g) = value(&zero) {
                        for i in 0..4 {
                            let direction = proposal.scaled(i, 0.001);
                            let even = |scale: f64| -> Option<f64> {
                                let z = |h: f64| {
                                    value(&direction.iter().map(|x| h * x).collect::<Vec<_>>())
                                };
                                Some((z(scale)? - g) + (z(-scale)? - g))
                            };
                            if let (Some(a), Some(b)) = (even(1.), even(0.5)) {
                                if a > 0. && (2. * b - a).abs() < 0.01 * a {
                                    proposal.veto = Some(Reason::UnmodeledRegion);
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
        sampling.proposal = proposal;
        self.sampling = Some(sampling);
        Ok(())
    }

    pub(super) fn distribution(&self, seed: u64, scaled: bool) -> Result<Sampling> {
        let ledger = DrawLedger::latent(Default::default());
        let deck = self.plan.latent_trial(self.index, &ledger)?;
        crate::sim::noise::reject_unsupported(&deck, "high-sigma")?;
        let sites = ledger.sites();
        let mut keys: Vec<_> = sites.labels.keys().copied().collect();
        keys.sort_by_key(|k| &sites.labels[k]);

        let lower = if let Some(r) = sites.correlation(&keys) {
            crate::spectre::statistics::cholesky(keys.len(), |i, j| r[i][j])
                .ok_or("unsupported_distribution: invalid correlation")?
                .into()
        } else {
            None
        };
        Ok(Sampling {
            proposal: Proposal::new(seed, keys.len()),
            required: Vec::new(),
            keys,
            sites,
            lower,
            scaled,
        })
    }

    pub(super) fn adjoint(&self, sampling: &Sampling, x: &[f64], probe: &str) -> Result<Vec<f64>> {
        let flags = &self.corner.flags;
        let command = match flags["--analysis"].as_str() {
            "dc" => "dcmatch",
            "tran" => "tranmatch",
            "ac" if flags.contains_key("--extract") => "acmatch",
            _ => return Err("use paired AC".into()),
        };
        let ledger = sampling.inject(x);
        let elaborate = |l: &DrawLedger| self.plan.latent_trial(self.probe_index, l);
        let mut deck = elaborate(&ledger)?;
        let mut table = Table {
            run: self.probe_index,
            campaign_gradient: Some(Vec::new()),
            ..Default::default()
        };
        dcmatch::run(
            &mut deck,
            ledger,
            dcmatch::Readout {
                probe,
                flags,
                command,
            },
            &mut table,
            1,
            elaborate,
        )?;
        table
            .campaign_gradient
            .filter(|s| s.len() == x.len())
            .ok_or_else(|| "no matching adjoint".into())
    }

    pub(super) fn injected(
        &self,
        sampling: &Sampling,
        x: &[f64],
        run: u64,
        metrics: &[String],
    ) -> Result<Trial> {
        let ledger = sampling.inject(x);
        let deck = self.plan.latent_trial(self.index, &ledger)?;
        let trial = self.evaluate(deck, run, metrics, Some(&ledger))?;
        if ledger.sites() != sampling.sites {
            return Err("draw changed active sites or correlation".into());
        }
        if sampling
            .required
            .iter()
            .filter_map(|&column| trial.metric_bits.get(column))
            .any(|b| !f64::from_bits(*b).is_finite())
        {
            return Err("unresolved or non-finite scalar".into());
        }
        Ok(trial)
    }

    pub(super) fn timing(&self, deck: &LoadedDeck, c: zams_solve::Circuit) -> Result<Trial> {
        let flags = &self.corner.flags;
        let probe = &flags["--probe"];
        let t = tranmatch::measure(
            deck,
            c,
            dcmatch::Readout {
                probe,
                flags,
                command: "tranmatch",
            },
            &[],
            1,
        )?;
        Ok(Trial {
            status: TrialStatus::Ok,
            metric_bits: vec![t.time.to_bits()],
        })
    }
}
