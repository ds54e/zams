//! `zams study center PLAN.json`: run the deterministic WCD trust-region
//! stepper against a frozen, linearized `zams.center/1` surrogate.
//!
//! Each surface predicts `beta + gradient . (design - initial)`. The envelope
//! values are constant across the trust region, so the stepper's nominal,
//! tangent and noise vetoes still apply exactly as they would to a live oracle.
use super::*;
use crate::outcome::{self, Check, Exit};
use std::io::Read;
use zams_cli::campaign::center::{
    Budget, CenterFreeze, CenterOracle, CenterReport, CenterSurface, Evaluation, Failure,
    TrustRegionStepper,
};

struct Plan {
    freeze: CenterFreeze,
    wcc: bool,
    surfaces: Vec<CenterSurface>,
    envelope: [f64; 5],
}

struct Surrogate<'a> {
    plan: &'a Plan,
}

impl CenterOracle for Surrogate<'_> {
    fn evaluate(&mut self, design: &[f64]) -> std::result::Result<Evaluation, Failure> {
        let origin = &self.plan.freeze.initial;
        let surfaces = self
            .plan
            .surfaces
            .iter()
            .map(|s| {
                let shift: f64 = s
                    .gradient
                    .iter()
                    .zip(design.iter().zip(origin))
                    .map(|(g, (x, x0))| g * (x - x0))
                    .sum();
                CenterSurface {
                    beta: s.beta + shift,
                    ..s.clone()
                }
            })
            .collect();
        let [nominal_g, tangent, distance, sigma_n, lsb] = self.plan.envelope;
        Ok(Evaluation {
            surfaces,
            nominal_g,
            tangent,
            distance,
            sigma_n,
            lsb,
        })
    }
}

fn surface(j: &mut Json) -> Result<CenterSurface> {
    let mut s = CenterSurface::default();
    let mut seen = 0;
    j.object(|key, j| {
        seen += 1;
        match key {
            "spec_name" => s.spec_name = j.string()?,
            "surface_id" => s.surface_id = j.number()?.parse()?,
            "beta" => s.beta = j.finite()?,
            "gradient" => s.gradient = j.array(|j| j.finite())?,
            _ => return Err(format!("unknown center surface field {key}").into()),
        }
        Ok(())
    })?;
    if seen != 4 {
        return Err("center surface needs spec_name, surface_id, beta and gradient".into());
    }
    Ok(s)
}

fn bound(j: &mut Json) -> Result<(f64, f64)> {
    match j.array(|j| j.finite())?.as_slice() {
        &[lo, hi] => Ok((lo, hi)),
        _ => Err("each center bound must be [LO, HI]".into()),
    }
}

fn parse(src: &str) -> Result<Plan> {
    let mut f = CenterFreeze {
        deck_sha256: String::new(),
        spec_sha256: String::new(),
        osdi_manifest_sha256: String::new(),
        pdk_bundle_sha256: String::new(),
        seed: 0,
        budget: Budget::default(),
        radius: 0.125,
        radius_min: 0.001,
        design_axes: vec![],
        initial: vec![],
        grid_step: vec![],
        bounds: vec![],
    };
    let mut schema = String::new();
    let mut wcc = false;
    let mut surfaces = vec![];
    // Without an explicit envelope the vetoes pass with margin.
    let mut envelope = [0., 0., 1., 0., 1.];
    let mut required = BTreeSet::new();
    let mut j = Json::new(src, "center plan");
    j.object(|key, j| {
        match key {
            "schema" => schema = j.string()?,
            "deck_sha256" => f.deck_sha256 = j.string()?,
            "spec_sha256" => f.spec_sha256 = j.string()?,
            "osdi_manifest_sha256" => f.osdi_manifest_sha256 = j.string()?,
            "pdk_bundle_sha256" => f.pdk_bundle_sha256 = j.string()?,
            "seed" => f.seed = j.number()?.parse()?,
            "max_steps" => f.budget.max_steps = j.number()?.parse()?,
            "max_evals" => f.budget.max_evals = j.number()?.parse()?,
            "radius" => f.radius = j.finite()?,
            "radius_min" => f.radius_min = j.finite()?,
            "design_axes" => f.design_axes = j.array(|j| j.string())?,
            "initial" => f.initial = j.array(|j| j.finite())?,
            "grid_step" => f.grid_step = j.array(|j| j.finite())?,
            "bounds" => f.bounds = j.array(bound)?,
            "wcc" => wcc = j.boolean()?,
            "surfaces" => surfaces = j.array(surface)?,
            "envelope" => j.object(|k, j| {
                let slot = match k {
                    "nominal_g" => 0,
                    "tangent" => 1,
                    "distance" => 2,
                    "sigma_n" => 3,
                    "lsb" => 4,
                    _ => return Err(format!("unknown center envelope field {k}").into()),
                };
                envelope[slot] = j.finite()?;
                Ok(())
            })?,
            _ => return Err(format!("unknown center plan field {key}").into()),
        }
        required.insert(key.to_owned());
        Ok(())
    })?;
    if schema != "zams.center/1" || !j.rest().is_empty() {
        return Err("expected one zams.center/1 object".into());
    }
    for key in [
        "max_steps",
        "max_evals",
        "design_axes",
        "initial",
        "grid_step",
        "bounds",
        "surfaces",
    ] {
        if !required.contains(key) {
            return Err(format!("center plan is missing {key}").into());
        }
    }
    if surfaces.is_empty() {
        return Err("center plan surfaces must not be empty".into());
    }
    let dimensions = f.design_axes.len();
    for (i, surface) in surfaces.iter().enumerate() {
        if surface.gradient.len() != dimensions {
            return Err(format!(
                "surfaces[{i}].gradient has {} entries, expected {dimensions} (one per design axis)",
                surface.gradient.len()
            )
            .into());
        }
    }
    Ok(Plan {
        freeze: f,
        wcc,
        surfaces,
        envelope,
    })
}

fn read_plan(input: &Path) -> Result<Plan> {
    const MAX_BYTES: u64 = 64 * 1024 * 1024;
    const TOO_LARGE: &str = "center plan exceeds 64 MiB";

    // Check before opening so a named pipe cannot block waiting for a writer.
    let metadata = input.metadata()?;
    if !metadata.is_file() {
        return Err("expected a regular file for the center plan".into());
    }
    if metadata.len() > MAX_BYTES {
        return Err(TOO_LARGE.into());
    }
    // Allow one extra byte to detect growth without parsing a truncated plan.
    let mut src = String::new();
    let len = fs::File::open(input)?
        .take(MAX_BYTES + 1)
        .read_to_string(&mut src)?;
    if len as u64 > MAX_BYTES {
        return Err(TOO_LARGE.into());
    }
    parse(&src)
}

fn failure(e: Failure) -> Result<Check> {
    let (code, reason) = e.status();
    let exit = Exit::from_code(Some(code.into()));
    if !matches!(exit, Exit::Fail | Exit::Inconclusive) {
        return Err(exit.error(format!("study center: {reason}")));
    }
    let mut c = Check::new("center.final_beta", "center", exit);
    c.reason = Some(reason.into());
    Ok(c)
}

fn success(r: &CenterReport) -> Check {
    let mut c = Check::new("center.final_beta", "center", Exit::Ok);
    c.value = Some(r.final_beta);
    c.min = Some(r.initial_beta);
    c.margin = Some(r.final_beta - r.initial_beta);
    c.reason = Some(if r.improved { "IMPROVED" } else { "CONVERGED" }.into());
    c
}

pub(super) fn run(input: &Path, args: &[String]) -> Result<ExitCode> {
    let flags = crate::parse_flags(args.iter().cloned(), &["--out"])?.ok_or(HELP)?;
    outcome::phase(Exit::Input);
    let plan = read_plan(input).map_err(|e| format!("{}: {e}", input.display()))?;
    let output = if let Some(out) = flags.get("--out").map(Path::new) {
        let dest = zams_cli::publish::regular_output_path(out).map_err(outcome::output)?;
        let source = crate::source_text::canonicalize_input(input)
            .map_err(|e| format!("{}: {e}", input.display()))?;
        if dest == source {
            return Err(format!("--out would overwrite center plan {}", input.display()).into());
        }
        Some((out, dest))
    } else {
        None
    };
    let stepper = TrustRegionStepper {
        freeze: plan.freeze.clone(),
        wcc: plan.wcc,
    };
    outcome::phase(Exit::Exec);
    let check = match stepper.run(&mut Surrogate { plan: &plan }) {
        Ok(report) => {
            if let Some((out, dest)) = output {
                let mut bytes = Vec::new();
                report
                    .write(&mut bytes)
                    .map_err(|_| outcome::output("write"))?;
                zams_cli::publish::write_atomic_synced(&dest, &bytes).map_err(outcome::output)?;
                outcome::artifact(out, &dest, true)?;
            }
            outcome::field("center", report.json());
            if !outcome::json() {
                writeln!(outcome::stdout(), "{}", report.json())?;
            }
            success(&report)
        }
        Err(e) => failure(e)?,
    };
    if !outcome::json() {
        writeln!(
            outcome::stdout(),
            "{} {} {} {}",
            check.exit.status(true),
            check.name,
            crate::json_number(check.value),
            check.reason.as_deref().unwrap_or("")
        )?;
    }
    outcome::check(check);
    Ok(ExitCode::SUCCESS)
}
