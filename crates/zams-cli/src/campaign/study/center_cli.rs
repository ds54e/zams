//! `zams study center PLAN.json`: run the deterministic WCD trust-region
//! stepper against a frozen, linearized `zams.center/1` surrogate.
//!
//! Each surface predicts `beta + gradient . (design - initial)`. The envelope
//! values are constant across the trust region, so the stepper's nominal,
//! tangent and noise vetoes still apply exactly as they would to a live oracle.
use super::*;
use crate::outcome::{self, Check, Exit};
use zams_cli::campaign::center::{
    Budget, CenterFreeze, CenterOracle, CenterReport, CenterSurface, Evaluation, Failure,
    PlanError, TrustRegionStepper,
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
    use crate::source_text::{read_bounded_regular_string, MAX_CONFIG_BYTES};
    use std::io::ErrorKind;

    let src = read_bounded_regular_string(input, MAX_CONFIG_BYTES).map_err(
        |e| -> Box<dyn std::error::Error> {
            match e.kind() {
                ErrorKind::InvalidInput => "expected a regular file for the center plan".into(),
                ErrorKind::FileTooLarge => "center plan exceeds 64 MiB".into(),
                _ => e.into(),
            }
        },
    )?;
    parse(&src)
}

// Private scalar invocation for the library stepper. Keep each corner in
// its own process, including assertion checks and the model cache.
pub(super) fn measure_point(args: &[String]) -> Result<ExitCode> {
    let flags = crate::parse_flags(
        args.iter().cloned(),
        &[
            "--netlist",
            "--analysis",
            "--probe",
            "--set",
            "--temp",
            "--param-seed",
            "--original",
            "--axes",
        ],
    )?
    .ok_or(HELP)?;
    let analysis = flags
        .get("--analysis")
        .ok_or("missing --analysis")?
        .as_str();
    if !matches!(analysis, "op" | "dc" | "ac" | "tran") {
        return Err("expected op, dc, ac or tran".into());
    }
    // Spectre selects inline DC sweeps while reading the deck. Keep the
    // requested analysis for both design-axis validation and trial points.
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    outcome::phase(Exit::Input);
    if let Some(original) = flags.get("--original") {
        let (cards, _) =
            crate::deck::load_inputs(Path::new(original), &flags, false, Some(analysis))?;
        let seed = flags
            .get("--param-seed")
            .ok_or("missing --param-seed")?
            .parse()?;
        let template = crate::front::Template::new(&cards, seed)?;
        let (base, ..) = template.elaborate(0, &mut BTreeSet::new())?;
        for axis in flags.get("--axes").ok_or("missing --axes")?.split(',') {
            if !base.parameters.contains_key(&axis.to_ascii_lowercase()) {
                return Err(format!("unknown design parameter {axis:?}").into());
            }
        }
    }
    let (mut cards, rc) = crate::deck::load_inputs(path, &flags, false, Some(analysis))?;
    cards.scalar_dc = analysis == "dc";
    let plan = DeckPlan::new(&cards, &flags, rc)?;
    if plan.template.scalar_points()?.as_slice() != [0] {
        return Err("centering requires one deck point per corner".into());
    }
    // Use the ordinary analysis point. This leaves Spectre statistics
    // inactive and retains the plan seed for explicit SPICE expressions.
    let mut deck = plan.point(0, &plan.models)?;
    let mut request = ScalarRequest::new(analysis, &deck, &flags)?;
    crate::soa::check_assertions(&deck, crate::soa::Scope::Campaign)?;
    if analysis == "dc" {
        request.dc_grid(&plan, 0, &[])?;
        deck.set_dc_start()?;
    }
    let circuit = deck.circuit()?;
    circuit.set_osdi_workers(1);
    let bound = request.bind(&deck, &circuit)?;
    outcome::phase(Exit::Exec);
    // The scalar runner otherwise resamples statistics on rebuilt DC rows.
    let nominal = crate::front::DrawLedger::default();
    let statistics =
        cards.statistics.is_some() || cards.spectre.iter().any(|t| t.statistics.is_some());
    let draw = statistics.then_some(TrialOverride::Latent(&nominal));
    let values = request.solve(&deck, circuit, bound, 0, draw, &mut None)?;
    let labels = request.labels(&deck);
    if labels.len() != values.len() {
        return Err("unexpected center scalar count".into());
    }
    let fields = labels
        .iter()
        .zip(values)
        .map(|(key, value)| format!("{}:{}", quoted(key), crate::json_number(value)))
        .collect::<Vec<_>>();
    writeln!(outcome::stdout(), "{{{}}}", fields.join(","))?;
    Ok(ExitCode::SUCCESS)
}

fn failure(e: PlanError) -> Result<Check> {
    let (code, reason) = e.failure.status();
    let exit = Exit::from_code(Some(code.into()));
    if !matches!(exit, Exit::Fail | Exit::Inconclusive) {
        let message = if e.detail.is_empty() {
            format!("study center: {reason}")
        } else {
            format!("study center: {reason}: {}", e.detail)
        };
        return Err(exit.error(message));
    }
    if !e.detail.is_empty() {
        outcome::report().diagnostic(reason, "error", &e.detail);
        if !outcome::json() {
            eprintln!("study center: {}", e.detail);
        }
    }
    let mut c = Check::new("center.final_beta", "center", exit);
    c.reason = Some(reason.into());
    Ok(c)
}

fn verdict(r: &CenterReport) -> Check {
    // Only the deck stepper measures the accepted design on every corner.
    // A linear prediction can identify a candidate but cannot certify it.
    let (exit, reason) = if r.final_beta <= 0. {
        (Exit::Fail, "NON_POSITIVE_BETA")
    } else if r.deck.is_none() {
        (Exit::Inconclusive, "SURROGATE_UNVERIFIED")
    } else if r.improved {
        (Exit::Ok, "IMPROVED")
    } else {
        (Exit::Ok, "CONVERGED")
    };
    let mut c = Check::new("center.final_beta", "center", exit);
    c.value = Some(r.final_beta);
    c.min = Some(0.);
    c.margin = Some(r.final_beta);
    c.reason = Some(reason.into());
    c
}

pub(super) fn run(input: &Path, flags: &Flags) -> Result<ExitCode> {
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
    let deck = zams_cli::campaign::center::DeckPlan {
        path: input,
        output: output.as_ref().map(|(out, _)| *out),
        gradients: flags
            .contains_key("--adjoint")
            .then_some(&crate::analysis::sens::design::netlist::DesignAdjoint),
    };
    let check = match stepper.run_plan_detailed(&mut Surrogate { plan: &plan }, Some(deck)) {
        Ok(mut report) => {
            let check = verdict(&report);
            report.exit = check.exit as u8;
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
            check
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
