//! Rare-event MC at a cold DC bias. Search, curvature probes and estimation
//! all rebuild the same deck from independent standard-normal coordinates.
use super::*;
use crate::{
    front::{DrawKey, DrawLedger, DrawSites},
    probe_core::voltage_difference,
};
use zams_solve::{
    adjoint::danskin_mpp::{evaluate_with_grad_and_culprits, LimitState, MppConfig, MppRegime},
    high_sigma::beta,
    high_sigma_ais::{AisConfig, Mode},
    sorm_yield::{SormConfig, SormProposal},
};

pub(super) fn validate(method: &str, flags: &Flags, corners: usize) -> Result<()> {
    if !matches!(method, "ais" | "sorm") {
        return Err("mc --method requires ais or sorm".into());
    }
    if flags
        .get("--analysis")
        .is_some_and(|s| !matches!(s.as_str(), "op" | "dc"))
        || flags.contains_key("--autonomous")
    {
        return Err("mc --method requires --analysis op or dc".into());
    }
    for key in [
        "--raw-out",
        "-o",
        "--phase-counters",
        "--min-yield",
        BUDGET_FLAG,
    ] {
        if flags.contains_key(key) {
            return Err(format!("mc --method {method} cannot be combined with {key}").into());
        }
    }
    if flags.get("--report").is_some_and(|s| s != "summary") {
        return Err("mc --method supports only --report summary".into());
    }
    let specs = required(flags, "--spec")?;
    if method == "sorm" && specs.contains('\0') {
        return Err("SORM requires exactly one --spec".into());
    }
    // A local SORM approximation has no sampling budget. An explicit budget
    // requests an independent check with the solver's two frozen proposals.
    if method == "ais" || flags.contains_key("--runs") {
        let n = count(flags, "--runs")?;
        if n < 2 {
            return Err("mc --method requires at least two draws per proposal".into());
        }
        crate::limits::trials(corners, if method == "ais" { n } else { 2 * n })?;
    }
    Ok(())
}

struct Bias<'a> {
    plan: &'a DeckPlan<'a>,
    point: usize,
    flags: &'a Flags,
    source: Option<&'a (String, f64, f64)>,
}

impl Bias<'_> {
    fn build(&self, ledger: &DrawLedger) -> Result<LoadedDeck> {
        let mut deck = self.plan.latent_trial(self.point, ledger)?;
        crate::sim::noise::reject_unsupported(&deck, "high-sigma MC")?;
        if deck.soa.iter().any(|m| m.assertion) {
            return Err(
                "high-sigma MC requires explicit probe specs instead of deck assertions".into(),
            );
        }
        if let Some((name, mean, sigma)) = self.source {
            // Give the independent MC source its own site. This also applies
            // the source setter to the two elaborations used by DC mismatch.
            let z = DrawKey::default()
                .frozen(ledger)
                .named("MC source")
                .named(name)
                .gaussian(0);
            deck.set_dc_source(name, sigma.mul_add(z, *mean))?;
        }
        if self.flags["--analysis"] == "dc" {
            let axis = if let Some(row) = self.plan.template.dc_row(self.point)? {
                Some((deck.element_name(row.source)?.to_owned(), row.value))
            } else {
                // --source here names the random variable, never a sweep override.
                match dc_sweep(&deck, &Flags::new())? {
                    Some(SourceSweep::Nested { .. }) => {
                        return Err("high-sigma DC requires a single sweep axis".into())
                    }
                    Some(SourceSweep::Single { source, values, .. }) => {
                        Some((source, *values.last().ok_or("empty DC sweep")?))
                    }
                    None => None,
                }
            };
            if let Some((source, value)) = axis {
                if self
                    .source
                    .is_some_and(|(name, _, _)| name.eq_ignore_ascii_case(&source))
                {
                    return Err("MC --source is also the .dc sweep axis".into());
                }
                deck.set_dc_source(&source, value)?;
            }
        }
        Ok(deck)
    }
}

struct Experiment<'a> {
    bias: Bias<'a>,
    specs: &'a [summary::Spec],
    sites: DrawSites,
    keys: Vec<u64>,
    lower: Option<Vec<Vec<f64>>>,
    solves: AtomicU64,
}

impl<'a> Experiment<'a> {
    fn new(bias: Bias<'a>, specs: &'a [summary::Spec]) -> Result<Self> {
        let ledger = DrawLedger::reliability(Default::default());
        let deck = bias.build(&ledger)?;
        let sites = ledger.sites();
        if sites.labels.is_empty() {
            return Err(
                "high-sigma MC requires statistical draws or --source, --mean and --sigma".into(),
            );
        }
        if sites.unsupported() {
            return Err(
                "unsupported high-sigma distribution or incomplete correlation group".into(),
            );
        }
        let circuit = deck.circuit()?;
        let probes = bias
            .flags
            .get("--probe")
            .map(|list| {
                crate::deck::probe::list(list)
                    .map(|s| deck.resolve_pair(s, &circuit))
                    .collect::<Result<Vec<_>>>()
            })
            .transpose()?;
        for spec in specs {
            let pair = deck.resolve_pair(&spec.name, &circuit)?;
            if probes.as_ref().is_some_and(|p| !p.contains(&pair)) {
                return Err(format!("--spec {} does not match --probe", spec.name).into());
            }
        }
        // Match dcmatch's stable label order, including ties by draw key.
        let mut keys: Vec<_> = sites.labels.keys().copied().collect();
        keys.sort_by_key(|k| &sites.labels[k]);
        let lower = if let Some(r) = sites.correlation(&keys) {
            let tol = 8. * f64::EPSILON * keys.len() as f64;
            let l = crate::spectre::statistics::cholesky(keys.len(), |i, j| r[i][j])
                .filter(|l| l.iter().enumerate().all(|(i, row)| row[i].powi(2) > tol))
                .ok_or("high-sigma correlation must be positive definite")?;
            Some(l)
        } else {
            None
        };
        Ok(Self {
            bias,
            specs,
            sites,
            keys,
            lower,
            solves: AtomicU64::default(),
        })
    }

    fn trial(&self, u: &[f64]) -> Result<(LoadedDeck, DrawLedger)> {
        let coordinates = self
            .keys
            .iter()
            .enumerate()
            .map(|(i, &key)| {
                let z = self
                    .lower
                    .as_ref()
                    .map_or(u[i], |l| l[i].iter().zip(u).map(|(a, b)| a * b).sum());
                (key, z)
            })
            .collect();
        let ledger = DrawLedger::reliability(coordinates);
        let deck = self.bias.build(&ledger)?;
        if !ledger.matches(&self.sites) {
            return Err("draw changed active statistical sites or correlation".into());
        }
        Ok((deck, ledger))
    }

    fn state(&self, spec: &summary::Spec, u: &[f64], limit: f64) -> Result<LimitState> {
        let (mut deck, ledger) = self.trial(u)?;
        let mut table = Table {
            run: self.bias.point,
            bias_gradient: Some(Default::default()),
            ..Default::default()
        };
        dcmatch::run(
            &mut deck,
            ledger,
            dcmatch::Readout {
                probe: &spec.name,
                flags: self.bias.flags,
                command: "dcmatch",
            },
            &mut table,
            1,
            |side| self.bias.build(side),
        )?;
        let bias = table.bias_gradient.unwrap();
        self.solves.fetch_add(bias.solves as u64, Ordering::Relaxed);
        // z = L u, so the signed gradient in independent coordinates is L^T grad_z.
        let sign = spec.sign();
        let mut grad_u = dcmatch::components(&bias.sensitivities, self.lower.as_deref());
        for v in &mut grad_u {
            *v *= sign;
        }
        Ok(LimitState {
            g: sign * (bias.value - limit),
            grad_u,
            grad_p: vec![-sign],
        })
    }

    fn margins(&self, u: &[f64]) -> Result<Vec<f64>> {
        let (deck, _) = self.trial(u)?;
        let mut c = deck.circuit()?;
        c.set_osdi_workers(1);
        let x = deck
            .resistances(&c)?
            .operating_point(&mut c, 0., None, None)?;
        self.solves.fetch_add(1, Ordering::Relaxed);
        self.specs
            .iter()
            .map(|spec| {
                let pair = deck.resolve_pair(&spec.name, &c)?;
                Ok(spec.sample_margin(voltage_difference(&x, pair)))
            })
            .collect()
    }

    fn ais(&self, samples: usize, seed: u64, workers: usize, table: &mut Table) -> Result<()> {
        let start = vec![0.; self.keys.len()];
        let modes: Vec<_> = (0..self.specs.len())
            .map(|i| Mode::new(i, &start))
            .collect();
        let mut cfg = AisConfig::new(&modes, samples);
        cfg.seed = seed;
        cfg.workers = workers;
        let r = cfg
            .estimate(
                self.specs.len(),
                |i, u| {
                    let spec = &self.specs[i];
                    let state = self.state(spec, u, spec.threshold).map_err(solver_error)?;
                    Ok((state.g, state.grad_u))
                },
                |u| self.margins(u).map_err(solver_error),
            )
            .map_err(crate::outcome::execution)?;
        table.columns(
            [
                "method",
                "samples",
                "proposal_failures",
                "p_fail",
                "sigma",
                "se",
                "ci95_low",
                "ci95_high",
                "ess",
                "failure_ess",
                "spice_solves",
                "vrf",
                "sha256",
            ]
            .map(String::from),
        )?;
        table.row_fmt(format_args!(
            "{},{},{},{},{},{},{},{},{},{},{},{},{}",
            hb::quoted("ais", table.json),
            r.samples,
            r.failures,
            r.p_fail,
            r.sigma,
            r.se,
            r.ci95[0],
            r.ci95[1],
            r.ess,
            r.failure_ess,
            self.solves.load(Ordering::Relaxed),
            r.vrf,
            hb::quoted(&r.sha256, table.json),
        ));
        Ok(())
    }

    fn sorm(
        &self,
        samples: Option<usize>,
        seed: u64,
        workers: usize,
        table: &mut Table,
    ) -> Result<()> {
        let spec = &self.specs[0];
        let search = MppConfig {
            workers,
            tolerance: 1e-8,
            ..Default::default()
        };
        let report =
            evaluate_with_grad_and_culprits(&[spec.threshold], self.keys.len(), &search, |u, p| {
                self.state(spec, u, p[0]).map_err(solver_error)
            })
            .map_err(crate::outcome::execution)?;
        if report.regime != MppRegime::Smooth {
            return Err(crate::outcome::execution(
                "SORM requires an isolated MPP with regular curvature",
            ));
        }
        let proposal = SormProposal::from_mpp(
            &report,
            SormConfig {
                workers,
                ..Default::default()
            },
            |u| self.state(spec, u, spec.threshold).map_err(solver_error),
        )
        .map_err(crate::outcome::execution)?;
        let mode = &proposal.modes()[0];
        let p = mode
            .sorm
            .filter(|p| p.hohenbichler_rackwitz < 1.)
            .ok_or_else(|| {
                crate::outcome::execution("inadmissible SORM curvature or probability")
            })?;
        let check = samples
            .map(|n| proposal.estimate(seed, n, |u| Ok(self.margins(u).map_err(solver_error)?[0])))
            .transpose()
            .map_err(crate::outcome::execution)?;
        let mut columns = vec![
            "method",
            "beta_form",
            "p_fail_form",
            "p_fail_sorm",
            "sigma_sorm",
            "p_fail_breitung",
            "principal_curvatures",
            "mpp",
            "draw_labels",
            "spice_solves",
        ];
        if check.is_some() {
            columns.extend([
                "samples_per_proposal",
                "p_fail_adapted",
                "se_adapted",
                "p_fail_isotropic",
                "se_isotropic",
            ]);
        }
        table.columns(columns.into_iter().map(String::from))?;
        let json = table.json;
        let array = |s: String| if json { s } else { hb::quoted(&s, false) };
        let curvatures: Vec<_> = mode.axes.iter().map(|a| a.curvature).collect();
        let labels = self
            .keys
            .iter()
            .map(|k| crate::quoted(&self.sites.labels[k]))
            .collect::<Vec<_>>()
            .join(",");
        let pf = p.hohenbichler_rackwitz;
        table.row_with(|out| {
            write!(
                out,
                "{},{},{},{pf},{},{},{},{},{},{}",
                hb::quoted("sorm", json),
                mode.beta,
                mode.pf_form,
                beta(pf),
                p.breitung,
                array(format!("{curvatures:?}")),
                array(format!("{:?}", mode.u_star)),
                array(format!("[{labels}]")),
                self.solves.load(Ordering::Relaxed)
            )
            .unwrap();
            if let Some(r) = check {
                write!(
                    out,
                    ",{},{},{},{},{}",
                    r.adapted.samples, r.adapted.p_f, r.adapted.se, r.isotropic.p_f, r.isotropic.se
                )
                .unwrap();
            }
        });
        Ok(())
    }
}

fn solver_error(e: Box<dyn std::error::Error>) -> zams_api::AmsError {
    zams_api::AmsError::ProtocolViolation(e.to_string())
}

pub(super) fn run(
    method: &str,
    plan: &DeckPlan,
    point: usize,
    flags: &Flags,
    table: &mut Table,
    spool: &Spool,
    distribution: &Distribution,
) -> Result<()> {
    if distribution
        .source
        .as_ref()
        .is_some_and(|(_, _, s)| !s.is_finite() || *s <= 0.)
    {
        return Err("mc --method requires a finite positive --sigma".into());
    }
    let point = plan
        .template
        .dc_curve(point)?
        .map_or(point, |(_, range)| range.end - 1);
    let bias = Bias {
        plan,
        point,
        flags,
        source: distribution.source.as_ref(),
    };
    let experiment = Experiment::new(bias, &spool.specs)?;
    let samples = flags
        .get("--runs")
        .map(|_| count(flags, "--runs").map(|n| n as usize))
        .transpose()?;
    let seed = distribution.sampling_seed(plan, experiment.keys.len());
    match method {
        "ais" => experiment.ais(samples.unwrap(), seed, spool.workers, table),
        "sorm" => experiment.sorm(samples, seed, spool.workers, table),
        _ => Err("mc --method requires ais or sorm".into()),
    }
}
