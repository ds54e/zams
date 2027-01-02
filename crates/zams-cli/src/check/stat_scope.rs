use super::*;
use crate::{front::DrawLedger, outcome, Exit};

pub(super) fn run(args: impl Iterator<Item = String>) -> Result<()> {
    let Some(flags) = crate::parse_flags_with_inputs(
        args,
        &["--seed", "--variation", "--json"],
        |_, _| false,
        |_| Ok("deck"),
    )
    .map_err(crate::usage_error)?
    else {
        writeln!(io::stdout(), "{HELP}")?;
        return Ok(());
    };
    let path = flags
        .get("deck")
        .ok_or_else(|| Exit::Usage.error("check scope requires DECK"))?;
    let seed = flags
        .get("--seed")
        .map_or(Ok(0), |s| s.parse::<u64>())
        .map_err(|_| Exit::Usage.error("--seed requires an unsigned integer"))?;
    let mode = flags.get("--variation").map_or("both", String::as_str);
    if !matches!(mode, "both" | "process" | "mismatch") {
        return Err(Exit::Usage.error("--variation requires process, mismatch or both"));
    }
    outcome::phase(Exit::Input);
    audit(Path::new(path), seed, mode)
}

// The two source bindings can differ only for waveform and file sources.
// In the absence of an analysis card use the operating point.
fn source_analyses(deck: &LoadedDeck) -> (bool, bool) {
    let waveform = deck.tran.is_some()
        || deck.rf.hb.is_some()
        || deck.rf.hb_autonomous
        || deck.rf.envlp.is_some();
    let bias = !waveform
        || deck.op
        || deck.dc.is_some()
        || deck.dc_list.is_some()
        || deck.ac.is_some()
        || deck.noise.is_some()
        || deck.tf.is_some()
        || deck.sens.is_some()
        || deck.stb.is_some()
        || deck.rf.sweep.is_some()
        || deck.rf.xf.is_some();
    let separate_bias = bias
        && (deck
            .source_cards()
            .any(|(_, args, _)| deck::dc_source_value(args).is_none())
            || deck
                .extra
                .iter()
                .any(|(e, _)| matches!(e, crate::devices::Extra::FileSource { .. })));
    (waveform, separate_bias)
}

fn audit(path: &Path, seed: u64, mode: &str) -> Result<()> {
    input(path)?;
    let mut flags = BTreeMap::from([("--param-seed".into(), seed.to_string())]);
    let (cards, rc) = deck::load_inputs(path, &flags, false, None)?;
    if mode != "both" && cards.statistics.is_some() {
        flags.insert("--variation".into(), mode.into());
    }
    let plan = deck::DeckPlan::for_scope(&cards, &flags, rc)?;
    // Keep the waveform elaboration for draw discovery, including a draw
    // on a waveform that a DC-only deck never uses. Bind a second view only
    // when the declared analyses also need independent-source biases.
    let bias_inputs = std::cell::LazyCell::new(|| deck::load_bias_inputs(path, &flags));
    let mut bias_plan = None;
    let mut checks = Vec::new();
    let mut active_sites = 0;
    for point in 0..plan.template.point_count() {
        let ledger = DrawLedger::auditing();
        let base = plan.frozen_trial(point, &ledger)?;
        let (waveform, separate_bias) = source_analyses(&base);
        let mut views = vec![&plan];
        if separate_bias {
            let bias = match &mut bias_plan {
                Some(bias) => bias,
                slot @ None => {
                    let (cards, rc) = bias_inputs.as_ref().map_err(|e| e.to_string())?;
                    let bias = deck::DeckPlan::for_scope(cards, &flags, rc.clone())?;
                    if bias.template.point_count() != plan.template.point_count() {
                        return Err("bias and waveform scope grids differ".into());
                    }
                    slot.insert(bias)
                }
            };
            bias.frozen_trial(point, &ledger)?;
            if !waveform {
                views.clear();
            }
            views.push(bias);
        }
        let (sites, scopes) = ledger.evidence();
        let mut rows = BTreeMap::<(&str, String), Finding>::new();
        let selected = |kind: &str| mode == "both" || mode == kind;
        let family = |key: &u64| {
            if scopes.statistics.contains_key(key) {
                if sites.labels[key].starts_with("process.") {
                    "process"
                } else {
                    "mismatch"
                }
            } else if sites.device_owner.contains_key(key) {
                "mismatch"
            } else {
                "process"
            }
        };
        if sites.labels.is_empty() && scopes.shadowed.is_empty() && devices(&base).is_empty() {
            return Err("deck contains no active elements".into());
        }
        // Keep the other coordinates off their means. Two zero-centered
        // factors in a product would otherwise both look unused.
        let coordinates: BTreeMap<_, _> = sites
            .labels
            .keys()
            .filter(|key| selected(family(key)))
            .map(|&key| {
                (
                    key,
                    -0.25 - 0.25 * crate::front::DrawKey::new(key, 1).uniform(),
                )
            })
            .collect();
        let trial = |values| {
            let ledger = DrawLedger::latent(values);
            views
                .iter()
                .map(|plan| plan.latent_trial(point, &ledger))
                .collect::<Result<Vec<_>>>()
        };
        let bases = if coordinates.is_empty() {
            vec![base]
        } else {
            trial(coordinates.clone())?
        };
        let elements: Vec<_> = bases.iter().map(devices).collect();
        for (path, name) in &scopes.shadowed {
            let kind = if path.is_empty() {
                "process"
            } else {
                "mismatch"
            };
            if selected(kind) {
                rows.entry((kind, qualified(path, name)))
                    .or_default()
                    .reason = Some("shadowed by parameter override".into());
            }
        }

        // Perturb exactly one standardized coordinate. Moving every draw at
        // once would let a live draw mask dead ones on the very same device.
        for &key in coordinates.keys() {
            let owner = sites.device_owner.get(&key).map_or("", String::as_str);
            let kind = family(&key);
            let name = scopes.statistics.get(&key).unwrap_or(&sites.labels[&key]);
            let row = rows.entry((kind, name.clone())).or_default();
            let mut probe = coordinates.clone();
            probe.insert(
                key,
                0.5 + 0.5 * crate::front::DrawKey::new(key, 2).uniform(),
            );
            // A draw active in both views still counts as a single site.
            let sides = trial(probe)?;
            let mut changed = BTreeSet::new();
            for (elements, side) in elements.iter().zip(&sides) {
                let other = devices(side);
                changed.extend(
                    elements
                        .iter()
                        .filter_map(|(&name, value)| {
                            (other.get(name) != Some(value)).then_some(name)
                        })
                        .chain(other.keys().copied().filter(|n| !elements.contains_key(n))),
                );
            }
            if changed.is_empty() {
                continue;
            }
            active_sites += 1;
            row.active += 1;
            row.elements.extend(changed.iter().map(|s| s.to_string()));
            if kind == "mismatch" {
                let inherited = scopes.instances.get(owner).filter(|(_, m)| *m > 1.);
                // Spectre statistics already average independent instance
                // copies by scaling the draw width by 1/sqrt(m). Expression
                // draws still share one value across all inherited copies.
                let averaged = scopes.statistics.contains_key(&key);
                if let Some((_, m)) = inherited.filter(|_| !averaged) {
                    row.reason = Some(format!(
                        "{owner} m={m} collapses parallel copies into one mismatch draw"
                    ));
                }
                // Flattening includes the instance factor in primitive m.
                // A device's own multiplier still shares the same draw.
                let independent = inherited.filter(|_| averaged).map_or(1., |(_, m)| *m);
                if let Some((name, m)) = changed.iter().find_map(|&name| {
                    let m = elements
                        .iter()
                        .find_map(|e| e.get(name))
                        .map_or(1., |d| d.copies(inherited.is_some()) / independent)
                        .max(1.)
                        * scopes.copies.get(name).unwrap_or(&1.);
                    (m > 1.).then_some((name, m))
                }) {
                    row.reason = Some(format!(
                        "{name} m={m} collapses parallel copies into one mismatch draw"
                    ));
                }
                if sites.edges.iter().any(|(&(a, b), &cc)| {
                    a == key
                        && cc == 1.
                        && sites.device_owner.get(&a) != sites.device_owner.get(&b)
                        && scopes.statistics.get(&a) == scopes.statistics.get(&b)
                }) {
                    row.reason = Some(format!(
                        "{owner} shares a perfectly correlated mismatch draw"
                    ));
                }
            }
            if let Some(reason) =
                sibling_error(kind, owner, &scopes.instances, &elements[0], &changed)
            {
                row.reason = Some(reason);
            }
        }
        for ((kind, name), row) in rows {
            let mut check = row.check(kind, name);
            if plan.template.point_count() > 1 {
                check.point = Some(point);
            }
            checks.push(check);
        }
    }
    emit(checks, mode, seed, active_sites).map_err(outcome::output)
}

fn qualified(path: &str, name: &str) -> String {
    if path.is_empty() {
        name.into()
    } else {
        format!("{path}.{name}")
    }
}

#[derive(Default)]
struct Finding {
    active: usize,
    elements: BTreeSet<String>,
    reason: Option<String>,
}
impl Finding {
    fn check(self, kind: &'static str, name: String) -> outcome::Check {
        let reason = self.reason.or_else(|| {
            (self.active == 0).then(|| "unused or shadowed draw (no active element changes)".into())
        });
        let mut check = outcome::Check::new(
            name,
            kind,
            if reason.is_some() {
                Exit::Fail
            } else {
                Exit::Ok
            },
        );
        check.value = Some(self.active as f64);
        check.unit = Some("active_sites");
        check.object = (!self.elements.is_empty())
            .then(|| self.elements.into_iter().collect::<Vec<_>>().join(", "));
        check.reason = reason;
        check
    }
}

fn emit(checks: Vec<outcome::Check>, mode: &str, seed: u64, active_sites: usize) -> Result<()> {
    let process = checks.iter().filter(|c| c.kind == "process").count();
    let mismatch = checks.len() - process;
    let failed = checks.iter().filter(|c| c.exit == Exit::Fail).count();
    let declared = checks.len();
    let active = checks.iter().filter(|c| c.value != Some(0.)).count();
    outcome::field(
        "stat_scope",
        format!(
            r#"{{"variation":"{mode}","seed":{seed},"declared":{declared},"process":{process},"mismatch":{mismatch},"active":{active},"active_sites":{active_sites},"failed":{failed}}}"#
        ),
    );
    if !outcome::json() {
        writeln!(
            io::stdout(),
            "Statistical scope ({mode}, seed {seed})   {declared} checked, {failed} failed"
        )?;
        writeln!(
            io::stdout(),
            "STATUS  FAMILY    SITES  PARAMETER                ELEMENTS / DIAGNOSIS"
        )?;
    }
    for c in checks {
        if !outcome::json() {
            writeln!(
                io::stdout(),
                "{:<6}  {:<8}  {:>5}  {:<23}  {}",
                c.exit.status(true),
                c.kind,
                c.value.unwrap_or_default(),
                c.name,
                c.reason
                    .as_ref()
                    .or(c.object.as_ref())
                    .map_or("", String::as_str)
            )?;
        }
        outcome::check(c);
    }
    Ok(())
}

// Compare only devices and their referenced models. The top-level parameter
// map, measurements and unused model cards are not evidence of variation.
enum Device<'a> {
    Primitive(
        &'a [String],
        f64,
        Option<zams_solve::Complex64>,
        Option<&'a zams_solve::ModelCard>,
    ),
    Extra(&'a crate::devices::Extra),
    Line(&'a crate::mtline::Line),
    Port(&'a crate::rf::Port),
}

impl PartialEq for Device<'_> {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Primitive(a, m, ac, model), Self::Primitive(b, n, bc, other_model)) => {
                // Elaborated numeric arguments are strings. Multiplication
                // by zero can change the sign bit without changing the device.
                m == n
                    && ac == bc
                    && model == other_model
                    && a.len() == b.len()
                    && a.iter().zip(*b).all(|(x, y)| {
                        x == y || (x.parse::<f64>() == Ok(0.) && y.parse::<f64>() == Ok(0.))
                    })
            }
            (Self::Extra(a), Self::Extra(b)) => a == b,
            (Self::Line(a), Self::Line(b)) => a == b,
            (Self::Port(a), Self::Port(b)) => a == b,
            _ => false,
        }
    }
}

impl Device<'_> {
    fn copies(&self, inherited: bool) -> f64 {
        match self {
            // Hierarchy synthesizes $mfactor for a MOS without local m.
            // Keep the diagnostic on the instance that supplied the copies.
            Device::Primitive(args, ..)
                if inherited && args.rchunks_exact(2).any(|p| p[0] == "$mfactor") =>
            {
                1.
            }
            Device::Primitive(_, multiplier, ..) => *multiplier,
            Device::Extra(crate::devices::Extra::Mos1(_, mos, ..)) => mos.multiplier,
            Device::Extra(_) | Device::Line(_) | Device::Port(_) => 1.,
        }
    }
}

fn devices(deck: &LoadedDeck) -> BTreeMap<&str, Device<'_>> {
    use crate::devices::Extra;
    let mut result = BTreeMap::new();
    for e in deck.elements() {
        // A waveform keyword or controlling branch can share a model's name.
        let model = match e.kind {
            'r' | 'c' | 'd' | 'm' | 'n' | 'q' | 'j' | 'o' | 's' | 'w' => {
                e.args.first().and_then(|name| deck.models.get(name))
            }
            _ => None,
        };
        // Only these families keep copies in trailing key/value pairs.
        // In particular, "Q1 c b e m 2" means model m, area 2.
        let mut copies = e.multiplier;
        if matches!(e.kind, 'r' | 'c' | 'd' | 'm' | 'n') {
            if let Some(pair) = e
                .args
                .rchunks_exact(2)
                .find(|p| matches!(p[0].as_str(), "m" | "$mfactor"))
            {
                copies *= crate::expr::scalar(&pair[1]).unwrap_or(1.);
            }
        }
        result.insert(
            deck.probe_name(&e.name),
            Device::Primitive(&e.args, copies, e.ac, model),
        );
    }
    for (extra, _) in &deck.extra {
        let name = match extra {
            Extra::Mos1(_, _, name, _) | Extra::Resistor(name, ..) | Extra::Mutual(name, ..) => {
                name
            }
            _ => match extra.branch_name() {
                Some(n) => n,
                None => continue,
            },
        };
        result.insert(deck.probe_name(name), Device::Extra(extra));
    }
    // A bound W-line already contains its length and the per-unit-length
    // matrices of its referenced model, including parallel scaling.
    for line in &deck.rf.lines {
        result.insert(deck.probe_name(&line.name), Device::Line(line));
    }
    for port in &deck.rf.ports {
        result.insert(deck.probe_name(&port.name), Device::Port(port));
    }
    result
}

// A process coordinate should move corresponding elements together. An
// instance mismatch coordinate must not move its sibling's copy as well,
// unless both copies live inside the instance that owns the draw: a local
// draw passed down to two children is a deliberate shared value.
fn sibling_error(
    kind: &str,
    owner: &str,
    instances: &BTreeMap<String, (String, f64)>,
    elements: &BTreeMap<&str, Device<'_>>,
    changed: &BTreeSet<&str>,
) -> Option<String> {
    let parent = |s: &str| s.rfind('.').unwrap_or(0);
    for &name in changed {
        for (split, _) in name.match_indices('.') {
            let (path, tail) = name.split_at(split);
            let Some((cell, _)) = instances.get(path) else {
                continue;
            };
            for (peer, (other, _)) in instances {
                if peer.is_empty()
                    || peer == path
                    || other != cell
                    || peer[..parent(peer)] != path[..parent(path)]
                {
                    continue;
                }
                let target = format!("{peer}{tail}");
                if !elements.contains_key(target.as_str()) {
                    continue;
                }
                let shared = changed.contains(target.as_str());
                if kind == "process" && !shared {
                    return Some(format!(
                        "process draw reaches {name} but is shadowed at {target}"
                    ));
                }
                let inside = |p: &str| {
                    !owner.is_empty() && p.strip_prefix(owner).is_some_and(|r| r.starts_with('.'))
                };
                if kind == "mismatch" && shared && !(inside(path) && inside(peer)) {
                    return Some(format!("mismatch draw shared by {name} and {target}"));
                }
            }
        }
    }
    None
}

#[test]
fn nested_siblings_use_the_same_parent_and_cell() {
    let instances = BTreeMap::from([
        ("p.a".into(), ("pair".into(), 1.)),
        ("p.b".into(), ("pair".into(), 1.)),
        ("p.c".into(), ("other".into(), 1.)),
        ("q.b".into(), ("pair".into(), 1.)),
    ]);
    let elements = ["p.a.r", "p.b.r", "p.c.r", "q.b.r"]
        .map(|name| (name, Device::Primitive(&[], 1., None, None)))
        .into_iter()
        .collect();
    let both = BTreeSet::from(["p.a.r", "p.b.r"]);
    let one = BTreeSet::from(["p.a.r"]);
    assert!(sibling_error("process", "", &instances, &elements, &both).is_none());
    assert!(sibling_error("process", "", &instances, &elements, &one).is_some());
    assert!(sibling_error("mismatch", "", &instances, &elements, &both).is_some());
    assert!(sibling_error("mismatch", "", &instances, &elements, &one).is_none());
}

#[test]
fn owner_local_mismatch_may_reach_both_children() {
    let instances = BTreeMap::from([
        ("p".into(), ("top".into(), 1.)),
        ("p.a".into(), ("pair".into(), 1.)),
        ("p.b".into(), ("pair".into(), 1.)),
    ]);
    let elements = ["p.a.r", "p.b.r"]
        .map(|name| (name, Device::Primitive(&[], 1., None, None)))
        .into_iter()
        .collect();
    let both = BTreeSet::from(["p.a.r", "p.b.r"]);
    assert!(sibling_error("mismatch", "p", &instances, &elements, &both).is_none());
    assert!(sibling_error("mismatch", "p.a", &instances, &elements, &both).is_some());
    assert!(sibling_error("mismatch", "", &instances, &elements, &both).is_some());
}
