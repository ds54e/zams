//! Reports use only fixed JSON keys, enum literals, integers and checked numbers.
//! Debug formatting of finite f64s round-trips the entire binary64 value.
use crate::{invalid, solve, Error, Result};
use std::sync::atomic::{AtomicUsize, Ordering};
use zams_solve::{
    adjoint::danskin_mpp::{evaluate_with_grad_and_culprits, LimitState, MppConfig, MppRegime},
    delta_eco::{DeltaConfig, DeltaRegime, MerkleNetlist},
    fnv1a,
    mfmc::{Evaluation, MfmcConfig, MfmcMode},
    Node, FNV_OFFSET,
};

pub fn number(x: f64) -> Result<String> {
    if !x.is_finite() {
        return Err(Error::Solve("non-finite report value".into()));
    }
    Ok(format!("{x:?}"))
}

fn numbers(values: impl IntoIterator<Item = f64>) -> Result<String> {
    let values = values.into_iter().map(number).collect::<Result<Vec<_>>>()?;
    Ok(format!("[{}]", values.join(",")))
}

pub fn mfmc(
    cfg: MfmcConfig,
    tiers: usize,
    sigma: &[f64],
    evaluate: impl Fn(usize, u64, &[f64]) -> zams_solve::Result<Evaluation> + Sync,
) -> Result<String> {
    // Bound the pilot and the budget-to-cost ratio independently. This
    // also covers a plain-MC fallback with fractional evaluation costs.
    if !(1..=16).contains(&tiers)
        || !(2..=1_000_000).contains(&cfg.n_pilot)
        || cfg.n_pilot * tiers > 1_000_000
        || !(cfg.budget > 0. && cfg.budget <= 1_000_000.)
        || !(0.0..=1.).contains(&cfg.rho_min)
        || sigma.is_empty()
        || sigma.iter().any(|&v| !v.is_finite() || v < 0.)
    {
        return Err(invalid(
            "invalid MFMC tiers, pilot, budget, rho_min or sigma",
        ));
    }
    let r = cfg
        .estimate(tiers, sigma, |tier, id, x| {
            let v = evaluate(tier, id, x)?;
            if !(v.cost >= f64::MIN_POSITIVE
                && v.cost.is_finite()
                && cfg.budget / v.cost <= 1_000_000.)
            {
                return Err(zams_api::AmsError::ProtocolViolation(
                    "expected positive finite cost with budget/cost <= 1e6".into(),
                ));
            }
            Ok(v)
        })
        .map_err(solve)?;
    let mode = match r.mode {
        MfmcMode::MultiFidelity => "MultiFidelity",
        MfmcMode::FallbackPlainMc => "FallbackPlainMc",
    };
    let tiers: Vec<_> = r.allocation.iter().map(|a| a.tier).collect();
    let samples: Vec<_> = r.allocation.iter().map(|a| a.samples).collect();
    Ok(format!(
        concat!(
            r#"{{"mode":"{}","mean":{},"variance":{},"standard_error":{},"ci95":{},"#,
            r#""rho":{},"alpha":{},"tiers":{:?},"samples":{:?},"speedup":{},"total_cost":{}}}"#
        ),
        mode,
        number(r.mean)?,
        number(r.variance)?,
        number(r.standard_error)?,
        numbers(r.ci95)?,
        numbers(r.pilot.iter().map(|p| p.rho))?,
        numbers(r.allocation.iter().map(|a| a.alpha))?,
        tiers,
        samples,
        r.speedup
            .map(number)
            .transpose()?
            .unwrap_or_else(|| "null".into()),
        number(r.total_cost)?
    ))
}

pub fn mpp(
    cfg: MppConfig,
    dimension: usize,
    p: &[f64],
    evaluate: impl Fn(&[f64], &[f64]) -> zams_solve::Result<LimitState> + Sync,
) -> Result<String> {
    if !(1..=128).contains(&dimension)
        || p.is_empty()
        || p.iter().any(|v| !v.is_finite())
        || !cfg.delta_beta_tol.is_finite()
        || cfg.delta_beta_tol < 0.
        || !cfg.start_radius.is_finite()
        || cfg.start_radius <= 0.
    {
        return Err(invalid(
            "invalid MPP dimension, design, radius or tolerance",
        ));
    }
    let count = AtomicUsize::new(0);
    let r = evaluate_with_grad_and_culprits(p, dimension, &cfg, |u, p| {
        count.fetch_add(1, Ordering::Relaxed);
        evaluate(u, p)
    })
    .map_err(solve)?;
    let smoothness = match r.regime {
        MppRegime::Smooth => "Smooth",
        MppRegime::MultiMppSubgradient => "MultiMppSubgradient",
        MppRegime::SingularCurvatureFallback { .. } => "SingularCurvatureFallback",
    };
    let shift = numbers(r.u_star)?;
    let gradient = r
        .grad_beta_wrt_p
        .map(numbers)
        .transpose()?
        .unwrap_or_else(|| "null".into());
    let modes = if r.subgradient_bundle.is_empty() {
        format!(
            r#"{{"beta":{},"u_star":{shift},"grad_beta_wrt_p":{gradient}}}"#,
            number(r.beta)?
        )
    } else {
        r.subgradient_bundle
            .into_iter()
            .map(|m| {
                Ok(format!(
                    r#"{{"beta":{},"u_star":{},"grad_beta_wrt_p":{}}}"#,
                    number(m.beta)?,
                    numbers(m.u_star)?,
                    numbers(m.grad_beta_wrt_p)?
                ))
            })
            .collect::<Result<Vec<_>>>()?
            .join(",")
    };
    Ok(format!(
        concat!(
            r#"{{"beta":{},"u_star":{},"active_modes":[{}],"smoothness":"{}","#,
            r#""grad_beta_wrt_p":{},"eval_count":{},"pf_form":{}}}"#
        ),
        number(r.beta)?,
        shift,
        modes,
        smoothness,
        gradient,
        count.into_inner(),
        number(r.pf_form)?
    ))
}

pub fn delta(
    base: MerkleNetlist,
    edited: MerkleNetlist,
    nodes: &[usize],
    step_s: f64,
    steps: usize,
    workers: usize,
) -> Result<String> {
    let baseline = base.cold(step_s, steps).map_err(solve)?;
    let run = edited
        .delta(
            &baseline,
            DeltaConfig {
                workers,
                ..Default::default()
            },
        )
        .map_err(solve)?;
    let mode = match run.regime {
        DeltaRegime::SynchronousReuse => "SynchronousReuse",
        DeltaRegime::PhaseRegistered { .. } => "PhaseRegistered",
        DeltaRegime::ChaoticFallback1x => "ChaoticFallback1x",
    };
    // A certified port mismatch is always zero. Measure the actual peak
    // voltage difference against an independent joined solve instead.
    let reference = edited.cold(step_s, steps).map_err(solve)?;
    let mut peak: f64 = 0.;
    for (i, &n) in nodes.iter().enumerate() {
        for j in 0..n {
            let a = run.trajectory.voltage(i, Node(j)).unwrap();
            let b = reference.voltage(i, Node(j)).unwrap();
            for (x, y) in a.iter().zip(b) {
                let diff = (x - y).abs();
                if !diff.is_finite() {
                    return Err(Error::Solve("non-finite ECO voltage error".into()));
                }
                peak = peak.max(diff);
            }
        }
    }
    let cert = run.trajectory.certificate();
    // Bind the residuals to both the edited stamps and the certified mesh
    // and samples. Distinct networks can have identical quiet waveforms.
    let waveform = run.trajectory.waveform_hash();
    let cert_hash = [
        edited.root_hash(),
        waveform,
        cert.max_kcl_a.to_bits(),
        cert.max_kvl_v.to_bits(),
        cert.max_port_error_v.to_bits(),
    ]
    .into_iter()
    .fold(FNV_OFFSET, |h, word| fnv1a(h, &word.to_le_bytes()));
    let ratio = run.diff.downstream_cone.len() as f64 / nodes.len().max(1) as f64;
    Ok(format!(
        concat!(
            r#"{{"mode":"{}","cone_ratio":{},"peak_err_v":{},"kcl_residual_a":{},"#,
            r#""kvl_residual_v":{},"max_port_error_v":{},"cert_hash":"{:016x}","#,
            r#""waveform_hash":"{:016x}","root_hash":"{:016x}","reused_blocks":{:?}}}"#
        ),
        mode,
        number(ratio)?,
        number(peak)?,
        number(cert.max_kcl_a)?,
        number(cert.max_kvl_v)?,
        number(cert.max_port_error_v)?,
        cert_hash,
        waveform,
        edited.root_hash(),
        run.reused_blocks
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn json_numbers_are_finite_and_lossless() {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(numbers([1., v]).is_err());
        }
        for v in [f64::MIN, -0., 0., f64::from_bits(1), f64::EPSILON, f64::MAX] {
            assert_eq!(
                number(v).unwrap().parse::<f64>().unwrap().to_bits(),
                v.to_bits()
            );
        }
    }
}
