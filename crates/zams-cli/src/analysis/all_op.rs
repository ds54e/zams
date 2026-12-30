//! Independent cold starts, merged in seed order.
use super::*;
use crate::{outcome, quoted, Exit};

struct Root {
    x: Vec<f64>,
    sign: i8,
    hits: usize,
}

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    workers: usize,
    mut out: impl Write,
) -> Result<()> {
    for key in [
        "--probe",
        "--source",
        "--start",
        "--stop",
        "--step",
        "--instance",
        "--op-info",
        "--raw-out",
        "--phase-counters",
    ] {
        if flags.contains_key(key) {
            return Err(format!("{key} conflicts with --all-op").into());
        }
    }
    let option = |key: &str| flags.get(key).map(|_| count(flags, key)).transpose();
    let seeds = usize::try_from(option("--seeds")?.unwrap_or(25))?;
    crate::limits::points("--seeds", seeds)?;
    let max = option("--max-ops")?;
    let json = json_format(flags)?;
    outcome::phase(Exit::Input);
    if deck.dc.is_some() || deck.dc_list.is_some() {
        return Err("--all-op requires one bias without .dc".into());
    }
    let circuit = deck.circuit()?;
    let resistances = deck.resistances(&circuit)?;
    outcome::phase(Exit::Exec);
    let mut roots: Vec<Root> = Vec::new();
    let mut converged = 0;
    let mut schedule = circuit.dc_search_seeds(seeds);
    let solve = |seed: Option<Vec<f64>>| -> Result<Root> {
        let mut c = deck.circuit()?;
        let x = c.operating_point_at(0., seed.as_deref(), None, &Backend::Auto)?;
        resistances.check(0., &x)?;
        let sign = c.dc_root_sign(&x)?;
        Ok(Root { x, sign, hits: 1 })
    };
    let mut first_error = None;
    for _ in (0..seeds).step_by(workers) {
        let batch: Vec<_> = schedule.by_ref().take(workers).collect();
        let results = std::thread::scope(|scope| {
            let jobs: Vec<_> = batch
                .into_iter()
                .map(|seed| scope.spawn(move || solve(seed).map_err(|e| e.to_string())))
                .collect();
            jobs.into_iter()
                .map(|job| job.join().expect("DC worker"))
                .collect::<Vec<_>>()
        });
        for candidate in results {
            match candidate {
                Err(e) => {
                    first_error.get_or_insert(e);
                }
                Ok(root) => {
                    converged += 1;
                    if let Some(old) = roots
                        .iter_mut()
                        .find(|r| circuit.same_dc_root(&r.x, &root.x))
                    {
                        old.hits += 1;
                    } else {
                        roots.push(root);
                    }
                }
            }
        }
    }
    let distinct = roots.len();
    let once = roots.iter().filter(|r| r.hits == 1).count();
    let mut points = Vec::new();
    for root in &roots {
        let nodes = circuit
            .named_voltages()
            .map(|(name, n)| (name, voltage(&root.x, n)))
            .collect();
        let currents: BTreeMap<_, _> = deck
            .independent_sources()
            .filter(|(_, v, _)| *v)
            .filter_map(|(name, _, _)| circuit.branch(name).map(|b| (name, root.x[b.0])))
            .collect();
        let fields = |map: BTreeMap<&str, f64>| {
            map.into_iter()
                .map(|(key, v)| format!("{}:{v}", quoted(key)))
                .collect::<Vec<_>>()
                .join(",")
        };
        let stability = match root.sign {
            -1 => "unstable",
            1 => "not_excluded",
            _ => "unknown",
        };
        let activity = if currents.is_empty() {
            "unknown"
        } else if currents
            .values()
            .any(|v| v.abs() > 10. * circuit.newton_tolerances()[1])
        {
            "conducting"
        } else {
            "dead_zone"
        };
        let class = if root.sign < 0 {
            "metastable_candidate"
        } else {
            activity
        };
        points.push(format!(r#"{{"voltages":{{{}}},"source_currents_a":{{{}}},"jacobian_sign":{},"stability":"{stability}","activity":"{activity}","classification":"{class}","hits":{}}}"#,fields(nodes),fields(currents),root.sign,root.hits));
    }
    if let Some(e) = first_error {
        outcome::report().diagnostic("DC_SEED", "warning", &e);
    }
    if distinct == 0 {
        outcome::report().record(Exit::Inconclusive, "no operating point found");
    }
    if let Some(max) = max {
        let mut check = outcome::Check::new(
            "operating points found",
            "max_ops",
            if distinct == 0 {
                Exit::Inconclusive
            } else if distinct as u64 > max {
                Exit::Fail
            } else {
                Exit::Ok
            },
        );
        check.max = Some(max as f64);
        check.value = Some(distinct as f64);
        check.margin = Some(max as f64 - distinct as f64);
        outcome::check(check);
    }
    if json {
        writeln!(
            out,
            r#"{{"operating_points":[{}],"distinct_ops":{distinct},"coverage":{{"exhaustive":false,"seeds_tested":{seeds},"seeds_converged":{converged},"seeds_failed":{},"distinct":{distinct},"found_once":{once}}}}}"#,
            points.join(","),
            seeds - converged
        )?;
    } else {
        writeln!(out,"found {distinct} operating points from {seeds} seeds ({converged} converged, non-exhaustive)")?;
        for p in points {
            writeln!(out, "{p}")?;
        }
    }
    Ok(())
}
