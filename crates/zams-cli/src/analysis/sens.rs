mod compact;
pub(super) mod design;
mod emit;
use super::{circuit, hb, lti, Backend, Flags, LoadedDeck, Probe, Result, Table};
use crate::devices::Extra;
use std::collections::BTreeMap;
use zams_solve::{
    adjoint::{TransientObjective, TransientParameter},
    checkpoint_sens::{
        checkpointed_transient_sensitivity_with_mos1, CheckpointSchedule, Mos1Instance,
    },
    CheckpointSensitivity, Circuit, Node, ReducedPreset, SensOutput, Simulator, GROUND,
};

// A .tran card alone must not change the default DC/AC selection.
struct Transient<'a> {
    probe: Option<&'a str>,
    schedule: Option<CheckpointSchedule>,
}

fn schedule(value: &str) -> Result<CheckpointSchedule> {
    let n =
        crate::integer::<usize>(value).map_err(|_| "--checkpoints requires a positive integer")?;
    CheckpointSchedule::new(n).map_err(|e| format!("--checkpoints: {e}").into())
}

fn transient_request(flags: &Flags) -> Result<Option<Transient<'_>>> {
    let expr = flags.get("--probe").map(String::as_str);
    if flags.get("--analysis").is_some_and(|a| a == "noise") {
        if flags.contains_key("--checkpoints") {
            return Err("--checkpoints requires transient sensitivity".into());
        }
        return Ok(None);
    }
    if flags.get("--analysis").is_some_and(|a| a != "tran") {
        return Err("sens --analysis requires tran or noise".into());
    }
    let mut budget = flags.get("--checkpoints").map(String::as_str);
    let Some(args) = expr.and_then(|s| s.trim().strip_prefix("tran(")) else {
        if flags.contains_key("--analysis") || budget.is_some() {
            return Ok(Some(Transient {
                probe: expr,
                schedule: budget.map(schedule).transpose()?,
            }));
        }
        return Ok(None);
    };
    let args = args
        .strip_suffix(')')
        .ok_or("expected tran(V(node),checkpoints=N)")?;
    let mut probe = None;
    if !args.trim().is_empty() {
        for arg in crate::deck::probe::list(args) {
            if let Some(value) = arg.strip_prefix("checkpoints=") {
                if budget.replace(value).is_some() {
                    return Err("repeated checkpoints argument".into());
                }
            } else if arg.is_empty() || probe.replace(arg).is_some() {
                return Err("expected tran(V(node),checkpoints=N)".into());
            }
        }
    }
    Ok(Some(Transient {
        probe,
        schedule: budget.map(schedule).transpose()?,
    }))
}

// Validate before loading native libraries and select the deck's analysis domain.
pub(super) fn validate_flags(flags: &Flags) -> Result<&'static str> {
    if let Some(request) = compact::Request::parse(flags)? {
        if flags.contains_key("--emit-ngspice") {
            return Err("--emit-ngspice does not support --compact".into());
        }
        return Ok(request.analysis());
    }
    let transient = transient_request(flags)?.is_some();
    if flags.contains_key("--emit-ngspice") {
        if !transient {
            return Err("--emit-ngspice requires transient sensitivity".into());
        }
        emit::validate_flags(flags)?;
    }
    match flags.get("--preset").map(String::as_str) {
        None => (),
        Some(_) if !transient => return Err("sens --preset requires transient sensitivity".into()),
        Some("cx" | "ax") => (),
        Some("mx") => {
            return Err("transient sens does not support --preset mx (use cx or ax)".into())
        }
        _ => return Err("transient sens --preset requires cx or ax".into()),
    }
    Ok(if transient {
        "tran"
    } else if lti::sweep_override(flags) && !flags.contains_key("--analysis") {
        "ac-sens"
    } else {
        "sens"
    })
}

pub(super) fn validate_export(cards: &crate::cards::Cards, points: usize) -> Result<()> {
    if points != 1 {
        return Err("--emit-ngspice requires a single transient deck point".into());
    }
    if !cards.spectre.is_empty() || cards.control.present {
        return Err("--emit-ngspice requires SPICE input without .control".into());
    }
    Ok(())
}

pub(crate) fn parameter_label(deck: &LoadedDeck, name: &str) -> String {
    let label = deck.display_name(name);
    if label == name {
        if let Some((device, parameter)) = name.rsplit_once('.') {
            return format!("{}.{parameter}", deck.display_name(device));
        }
    }
    label.to_owned()
}

pub(crate) fn resolve_output(deck: &LoadedDeck, c: &Circuit) -> Result<(Node, Node)> {
    let card = deck
        .sens
        .as_ref()
        .ok_or("sens requires a .sens card or --probe")?;
    match &card.output {
        SensOutput::Current(b) => Ok((deck.resolve(&Probe::Current(b.clone()), c)?, GROUND)),
        v => Ok(v.resolve(c)?),
    }
}

// A scalar C across one node has identically zero terminal voltage.
// It has no storage slot, even in a circuit retaining zero-farad axes.
fn shorted_capacitor(e: &zams_solve::SpiceElement) -> Option<f64> {
    let ('c', [p, n], [value, ..]) = (e.kind, e.nodes.as_slice(), e.args.as_slice()) else {
        return None;
    };
    if p == n || (crate::front::is_spice_ground(p) && crate::front::is_spice_ground(n)) {
        return crate::expr::scalar(value).ok();
    }
    None
}

// Return the card nominal and d(stamp value)/d(card value) for each axis.
pub(crate) fn card_axes(deck: &LoadedDeck) -> impl Fn(&str, f64) -> Option<(f64, f64)> + '_ {
    // Native Spectre sources and switches retain inherited M on the flat
    // element. The CLI also stamps current-controlled switches separately.
    let multipliers = std::cell::LazyCell::new(|| {
        let mut copies = deck
            .elements()
            .iter()
            .filter(|e| matches!(e.kind, 'i' | 's' | 'w') && e.multiplier != 1.)
            .map(|e| (e.name.as_str(), e.multiplier))
            .collect::<BTreeMap<_, _>>();
        for (extra, _) in &deck.extra {
            if let Extra::CurrentSwitch {
                name, multiplier, ..
            } = extra
            {
                copies.insert(name.as_str(), *multiplier);
            }
        }
        copies
    });
    move |key, effective| {
        card_axis(&deck.sensitivity_nominals, key, effective, |device| {
            deck.current_multiplier(device)
                .or_else(|| multipliers.get(device).copied())
        })
    }
}

pub(crate) fn card_axis(
    nominals: &BTreeMap<String, (f64, f64)>,
    key: &str,
    effective: f64,
    copies: impl Fn(&str) -> Option<f64>,
) -> Option<(f64, f64)> {
    // A scalar current has one card value, named I in transient requests
    // and I.dc in sensitivity tables. Keep dotted instance paths intact.
    if let Some(&axis) = nominals
        .get(key)
        .or_else(|| nominals.get(key.strip_suffix(".dc")?))
    {
        return Some(axis);
    }
    match key.rsplit_once('.') {
        // Amplitudes add. A phase perturbation already rotates the
        // entire phasor and must not be scaled a second time.
        Some((device, "dc" | "acmag" | "offset" | "amplitude" | "lo" | "hi")) => {
            let m = copies(device)?;
            Some((effective / m, m))
        }
        Some((device, "ron" | "roff")) => {
            let m = copies(device)?;
            Some((effective * m, m.recip()))
        }
        // A transient request may use the bare source name for a SIN offset.
        _ => copies(key).map(|m| (effective / m, m)),
    }
}

pub(super) fn in_card_units(
    deck: &LoadedDeck,
    mut result: zams_solve::SensitivityTable,
) -> Result<zams_solve::SensitivityTable> {
    // The adjoint differentiates the assembled stamp. Pull back the
    // entire column (including mutual terms) before ranking or export.
    let card_axis = card_axes(deck);
    for (i, (name, value)) in result.parameters.iter_mut().enumerate() {
        if let Some((nominal, scale)) = card_axis(name, *value) {
            *value = nominal;
            for point in &mut result.points {
                let d = point.derivatives[i] * scale;
                if !d.is_finite() {
                    return Err(format!("nonfinite sensitivity for {name}").into());
                }
                point.derivatives[i] = d;
            }
        }
    }
    Ok(result)
}

pub(crate) fn solve(
    deck: &LoadedDeck,
    c: &Circuit,
    flags: &Flags,
    workers: usize,
    ac: bool,
) -> Result<zams_solve::SensitivityTable> {
    let checked = |result: zams_solve::SensitivityTable, grid: Option<&[f64]>| {
        if result.parameters.is_empty() || result.points.is_empty() {
            return Err("empty sensitivity result".into());
        }
        if result.points.len() != grid.map_or(1, <[f64]>::len)
            || result.points.iter().enumerate().any(|(i, point)| {
                point.frequency_hz != grid.and_then(|hz| hz.get(i).copied())
                    || point.derivatives.len() != result.parameters.len()
            })
        {
            return Err("incomplete sensitivity result".into());
        }
        in_card_units(deck, result)
    };
    if flags.get("--analysis").is_some_and(|a| a == "noise") {
        let grid = lti::prepare_sweep(deck, "noise", flags)?;
        let output = if let Some(expr) = flags.get("--probe") {
            deck.resolve_pair(expr, c)?
        } else {
            deck.noise
                .as_ref()
                .ok_or("noise sensitivity requires .noise or --probe")?
                .resolve_output(c)?
        };
        let result = c
            .noise_sensitivity(&grid, output, None, &Backend::Auto)
            .map_err(crate::outcome::execution)?;
        return checked(result, Some(&grid));
    }
    let grid = ac
        .then(|| lti::prepare_sweep(deck, "sens", flags))
        .transpose()?;
    c.set_osdi_workers(workers);
    deck.resistances(c)?.check_implicit_dc(c)?;
    let output = if let Some(expr) = flags.get("--probe") {
        deck.resolve_pair(expr, c)?
    } else {
        resolve_output(deck, c)?
    };
    let mut result = if let Some(grid) = &grid {
        c.ac_sensitivity(grid, output, &Backend::Auto)
            .map_err(crate::outcome::execution)?
    } else {
        c.dc_sensitivity(output, &Backend::Auto)
            .map_err(crate::outcome::execution)?
    };
    if ac {
        for e in deck.elements() {
            if let Some(value) = shorted_capacitor(e) {
                result.parameters.push((e.name.clone(), value));
                for point in &mut result.points {
                    point.derivatives.push(Default::default());
                }
            }
        }
    }
    checked(result, grid.as_deref())
}

pub(super) fn run(
    deck: &mut LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    if let Some(request) = compact::Request::parse(flags)? {
        return request.run(deck, table, workers);
    }
    let ac = flags.get("--analysis").is_some_and(|a| a == "noise")
        || deck.sens.as_ref().and_then(|s| s.sweep).is_some()
        || lti::sweep_override(flags);
    let request = transient_request(flags)?;
    deck.retain_zero_capacitance = ac || request.is_some();
    if let Some(request) = request {
        if ac {
            return Err("transient sens cannot be combined with an AC sweep".into());
        }
        return transient(
            deck,
            request,
            table,
            workers,
            crate::solver_options::Surface::Sens.resolve(flags)?,
            flags.get("--emit-ngspice").map(String::as_str),
        );
    }
    let result = solve(deck, &deck.sensitivity_circuit()?, flags, workers, ac)?;
    let cols: &[&str] = if ac {
        &[
            "frequency_hz",
            "parameter",
            "value",
            "derivative_real",
            "derivative_imag",
        ]
    } else {
        &["parameter", "value", "derivative"]
    };
    table.columns(cols.iter().map(|s| s.to_string()))?;
    let parameters: Vec<_> = result
        .parameters
        .iter()
        .map(|(name, value)| (hb::quoted(&parameter_label(deck, name), table.json), *value))
        .collect();
    for point in result.points {
        let hz = point
            .frequency_hz
            .map(|hz| table.screening_fields([Some(hz)]));
        let rows = parameters.iter().zip(point.derivatives);
        for ((name, value), d) in table.contributors(rows, |(_, d)| d.abs()) {
            if let Some(hz) = &hz {
                table.screening_row(format_args!("{hz},{name}"), [*value, d.re, d.im].map(Some));
            } else {
                table.screening_row(format_args!("{name}"), [*value, d.re].map(Some));
            }
        }
    }
    Ok(())
}

struct TransientAxes {
    labels: Vec<String>,
    params: Vec<TransientParameter>,
    shorted: Vec<Contribution>,
    mos1: BTreeMap<String, Mos1Instance>,
}

impl TransientAxes {
    fn terminal(
        &self,
        sim: &mut Simulator,
        stop: f64,
        output: Node,
        schedule: Option<CheckpointSchedule>,
        screening: bool,
    ) -> zams_solve::Result<CheckpointSensitivity> {
        // Adaptive grids already use a single reverse sweep. Fixed-grid
        // screening and folded MOS1 cards need the explicit schedule API.
        if schedule.is_none() && self.mos1.is_empty() && (!screening || sim.config.adaptive) {
            return sim.transient_sensitivity(stop, output, &self.params);
        }
        // Use the solver's window cap here unless the caller chose a budget.
        let budget = schedule.map_or(1024, CheckpointSchedule::max_checkpoints);
        let schedule = if screening {
            CheckpointSchedule::single_sweep(budget)?
        } else {
            CheckpointSchedule::new(budget)?
        };
        checkpointed_transient_sensitivity_with_mos1(
            sim,
            stop,
            output,
            &self.params,
            schedule,
            &self.mos1,
        )
    }
}

// Keep the same axes and flattened element order for both adjoint paths.
fn transient_parameters(deck: &LoadedDeck, c: &Circuit) -> Result<TransientAxes> {
    let mut mos1 = BTreeMap::new();
    // Both SPICE and Spectre stamps retain their internal instance names.
    let names: BTreeMap<_, _> = c.transient_mos1_instances().collect();
    let mut params = Vec::new();
    let mut shorted = Vec::new();
    let slots = deck.osdi_slots();
    let primitive = |name: String| {
        (
            parameter_label(deck, &name),
            TransientParameter::Primitive(name),
        )
    };
    let mut mos = |name: &str, metadata: Option<Mos1Instance>| -> Result<_> {
        let &has_tox = names
            .get(name)
            .ok_or_else(|| format!("missing MOS1 sensitivity stamp for {name}"))?;
        if let Some(metadata) = metadata {
            mos1.insert(name.to_owned(), metadata);
        }
        let axes = [
            "w", "l", "m", "vto", "kp", "lambda", "cox", "cgso", "cgdo", "cgbo",
        ];
        Ok(axes
            .into_iter()
            .chain(has_tox.then_some("tox"))
            .map(|axis| {
                (
                    format!("{}.{axis}", deck.display_name(name)),
                    TransientParameter::Primitive(format!("{name}.{axis}")),
                )
            })
            .collect::<Vec<_>>())
    };
    for (card, e) in deck.cards() {
        let name = &e.name;
        if let Some(nominal) = shorted_capacitor(e) {
            shorted.push(Contribution {
                name: parameter_label(deck, name),
                nominal: deck
                    .sensitivity_nominals
                    .get(name)
                    .map_or(nominal, |&(value, _)| value),
                derivative: 0.,
            });
            continue;
        }
        match e.kind {
            'r' | 'c' | 'l' | 'e' | 'g' | 'f' | 'h' => params.push(primitive(name.clone())),
            'v' | 'i' if e.args.len() == 1 || (e.args.len() == 2 && e.args[0] == "dc") => {
                params.push(primitive(format!("{name}.dc")));
            }
            'v' | 'i' if e.args.first().is_some_and(|kind| kind == "sin") => {
                params.push(primitive(format!("{name}.offset")));
            }
            'd' => {
                params.push(primitive(format!("{name}.is")));
                params.push(primitive(format!("{name}.vt")));
            }
            'm' | 'n' if let Some(slot) = slots.get(card) => {
                for spec in c.transient_osdi_parameters(slot.index())? {
                    let axis = if spec.name == "$mfactor" {
                        "m"
                    } else {
                        &spec.name
                    };
                    let label = format!("{}.{axis}", deck.display_name(name));
                    params.push((label, TransientParameter::Osdi(spec)));
                }
            }
            'm' | 'n' if deck.builtin_bsim4_instance(e) => {
                return Err(
                    format!("{name}: BSIM4 transient sensitivity requires bsim4_ecl.osdi").into(),
                );
            }
            'm' => params.extend(mos(name, None)?),
            _ => {}
        }
    }
    for port in &deck.rf.ports {
        params.push(primitive(format!("{}.dc", port.name)));
        params.push(primitive(format!("{}.z0", port.name)));
    }
    for (extra, _) in &deck.extra {
        match extra {
            Extra::Behavior {
                name,
                kind: crate::devices::BehaviorKind::Relay(relay),
                ..
            } => {
                params.push(primitive(format!("{name}.rclosed")));
                if relay.open.is_finite() {
                    params.push(primitive(format!("{name}.ropen")));
                }
            }
            Extra::Linear { name, .. } | Extra::Mutual(name, ..) => {
                params.push(primitive(name.clone()))
            }
            Extra::Mos1(_, m, name, _) => {
                let instance = Mos1Instance {
                    copies: m.multiplier,
                    junctions: m.junctions.iter().filter(|&&c| c != 0.).count(),
                };
                params.extend(mos(name, Some(instance))?)
            }
            _ => {}
        }
    }
    params.extend(c.transient_device_parameters().into_iter().map(primitive));
    let (labels, params) = params.into_iter().unzip();
    Ok(TransientAxes {
        labels,
        params,
        shorted,
        mos1,
    })
}

struct Contribution {
    name: String,
    nominal: f64,
    derivative: f64,
}

impl Contribution {
    fn score(&self) -> f64 {
        (self.nominal * self.derivative).abs()
    }
}

fn rank(rows: &mut [Contribution]) -> Result<()> {
    for row in rows.iter() {
        if !row.score().is_finite() {
            return Err(format!("nonfinite transient contribution for {}", row.name).into());
        }
    }
    rows.sort_unstable_by(|a, b| {
        b.score()
            .total_cmp(&a.score())
            .then_with(|| a.name.cmp(&b.name))
    });
    Ok(())
}

#[test]
fn rank_breaks_bit_identical_contributions_by_name() -> Result<()> {
    let mut rows = [
        Contribution {
            name: "rz".into(),
            nominal: 2.,
            derivative: -0.125,
        },
        Contribution {
            name: "ra".into(),
            nominal: 1.,
            derivative: 0.25,
        },
    ];
    assert_eq!(rows[0].score().to_bits(), rows[1].score().to_bits());
    rank(&mut rows)?;
    assert_eq!(rows.map(|row| row.name), ["ra", "rz"]);
    Ok(())
}

fn transient_config(
    deck: &LoadedDeck,
    workers: usize,
    solver: crate::solver_options::SolverOptions,
) -> Result<zams_solve::Config> {
    let mut config = deck.transient_config()?;
    if config.method == zams_solve::Method::TrBdf2 {
        // TSTEP is a print interval. Seed the LTE controller from the
        // integration ceiling so changing the print grid preserves the tape.
        let (_, stop) = deck.tran.ok_or("missing .tran")?;
        config.max_step = deck.tran_max_step().unwrap_or(stop / 50.);
        config.initial_step = (0.01 * config.max_step).max(config.min_step);
    }
    config.osdi_workers = workers;
    config.policy_inputs = crate::sim::deck_policy_inputs(deck)?;
    config.observe_trajectory_hash = crate::outcome::json();
    solver.configure_analysis(&mut config);
    Ok(config)
}

// At the step itself the Euler tape carries the impulse average, while
// the settled state carries the outgoing current. They are different
// objectives even when every voltage agrees.
pub(super) fn check_terminal_current(deck: &LoadedDeck, c: &Circuit, output: Node) -> Result<()> {
    // A series meter can carry the same impulse as the driving branch.
    // The tape has no proof that an arbitrary branch is isolated from it.
    if !c.branch_rows().any(|row| row == output) {
        return Ok(());
    }
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    for (name, expr) in deck.extra.iter().filter_map(|(e, _)| e.voltage_law()) {
        if expr.independent(true)
            && crate::expr::knots::discrete_levels(expr)
            && expr.value(&[], stop.next_down()) != expr.value(&[], stop)
        {
            return Err(crate::outcome::execution(format!(
                "cannot evaluate terminal current at the voltage step on {name}"
            )));
        }
    }
    Ok(())
}

fn transient(
    deck: &LoadedDeck,
    request: Transient<'_>,
    table: &mut Table,
    workers: usize,
    solver: crate::solver_options::SolverOptions,
    emit_dir: Option<&str>,
) -> Result<()> {
    let (_, stop) = deck.tran.ok_or("transient sens requires a .tran card")?;
    deck.check_transient_adjoint("tran-sens")?;
    if deck.uic {
        return Err(
            "transient sens requires DC initialization and does not support UIC or Spectre skipdc=yes"
                .into(),
        );
    }
    let mut c = deck.sensitivity_circuit()?;
    // The builder turns each deck .ic entry into a DC clamp, including zero volts.
    if !deck.ic.is_empty() {
        return Err("transient sens does not support .ic clamp release at DC startup".into());
    }
    if solver.preset == crate::solver_options::Preset::Ax {
        c.set_reduced_preset(Some(ReducedPreset::Ax));
    }
    if request.schedule.is_some() {
        c.check_checkpointed_adjoint()?;
    }
    c.set_osdi_workers(workers);
    let card = deck.sens.as_ref().map(|s| &s.output);
    let export = emit_dir
        .map(|dir| -> Result<_> {
            let node = match (request.probe, card) {
                (Some(expr), _) => emit::voltage_node(expr)?,
                (None, Some(SensOutput::Voltage(node, reference))) if reference == "0" => {
                    node.clone()
                }
                _ => return Err("--emit-ngspice requires a single-ended V(node) probe".into()),
            };
            Ok((dir, node))
        })
        .transpose()?;
    let (output, reference) = match request.probe {
        Some(expr) => deck.resolve_pair(expr, &c)?,
        None => resolve_output(deck, &c)?,
    };
    if output == GROUND || reference != GROUND {
        return Err("transient sens requires a ground-referenced V(node) or I(branch)".into());
    }
    check_terminal_current(deck, &c, output)?;
    let config = transient_config(deck, workers, solver)?;
    let axes = transient_parameters(deck, &c)?;
    if axes.params.is_empty() && axes.shorted.is_empty() {
        return Err("no supported transient sensitivity parameters".into());
    }
    let screening = table.screening_limit.is_some() || export.is_some();
    // Export needs stage counts and MOS1 needs the terminal solver's axes.
    // Keep the general tape for non-replayable circuits such as fixed switches.
    let terminal = request.schedule.is_some()
        || c.transient_mos1_names().next().is_some()
        || export.is_some()
        || c.check_checkpointed_adjoint().is_ok();
    let resistances = deck.resistances(&c)?;
    let mut sim = resistances
        .start(c, config, vec![])
        .map_err(crate::outcome::execution)?;
    let (mut gradients, used, counters) = if terminal {
        resistances.check_implicit_tran(&mut sim, stop)?;
        let result = axes
            .terminal(&mut sim, stop, output, request.schedule, screening)
            .map_err(crate::outcome::execution)?;
        (
            result.gradients,
            request.schedule.map_or(0, |_| result.peak_checkpoints),
            Some(emit::Axes::Primitive {
                circuit: &sim.circuit,
                forward_steps: result.forward_steps,
                reverse_stages: result.reverse_stages,
            }),
        )
    } else {
        let tape = resistances.record(&mut sim, stop)?;
        let (_, gradients) = tape
            .objective_gradient(TransientObjective::Terminal(output), &axes.params, workers)
            .map_err(crate::outcome::execution)?;
        (gradients, 0, None)
    };
    crate::sim::observe_run(&sim, 0)?;
    // The number of accepted steps (and thus the peak) can vary by sweep point.
    let metadata = table.json.then_some("checkpoints_used");
    table.columns(
        ["parameter", "value", "derivative"]
            .into_iter()
            .chain(metadata)
            .map(String::from),
    )?;
    if gradients.len() != axes.labels.len() {
        return Err("incomplete transient sensitivity result".into());
    }
    let card_axis = card_axes(deck);
    for (param, gradient) in axes.params.iter().zip(&mut gradients) {
        if let TransientParameter::Primitive(key) = param {
            if let Some((nominal, scale)) = card_axis(key, gradient.nominal) {
                gradient.nominal = nominal;
                gradient.derivative *= scale;
                if !gradient.derivative.is_finite() {
                    return Err(format!("nonfinite transient sensitivity for {key}").into());
                }
            }
        }
    }
    let mut rows = axes
        .labels
        .into_iter()
        .zip(gradients)
        .map(|(name, d)| Contribution {
            name,
            nominal: d.nominal,
            derivative: d.derivative,
        })
        .chain(axes.shorted);
    let mut ranked = Vec::new();
    if screening {
        ranked.extend(rows.by_ref());
        rank(&mut ranked)?;
    }
    // Always use the full ranking for both perturbations, even with --top-k 1.
    if let Some((dir, node)) = export {
        let axes = counters.ok_or("--emit-ngspice requires reverse stage counts")?;
        emit::write(dir, deck, &node, &ranked, axes)?;
    }
    for d in ranked
        .into_iter()
        .chain(rows)
        .take(table.screening_limit.unwrap_or(usize::MAX))
    {
        let label = hb::quoted(&d.name, table.json);
        let fields = [d.nominal, d.derivative]
            .into_iter()
            .chain(metadata.map(|_| used as f64));
        table.screening_row(format_args!("{label}"), fields.map(Some));
    }
    Ok(())
}

#[test]
fn bounded_terminal_replay_matches_the_fixed_grid_tape_at_zero_ulp() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("ladder.sp");
    std::fs::write(
        &path,
        "Biased RC ladder
Vbias in 0 0.75
Iin 0 mid PWL(0 0 2n 0.6m)
R1 in mid 700
C1 mid 0 0.4p
R2 mid out 1.2k
C2 out 0 0.6p
.tran 0.5p 2n
.options method=trbdf2 reltol=1e-10 vntol=1e-13
.end",
    )?;
    let deck = crate::deck::load_transient_deck(&path, &Flags::new())?;
    let stop = deck.tran.unwrap().1;
    let c = deck.sensitivity_circuit()?;
    let output = c.node("out").unwrap();
    let axes = transient_parameters(&deck, &c)?;
    let start = |threads| {
        // This oracle compares the two fixed-grid accumulation orders.
        // The CLI uses adaptive integration and tests replay separately.
        let deck_config = deck.transient_config()?;
        let fixed = zams_solve::Config {
            adaptive: false,
            initial_step: deck_config.max_step,
            osdi_workers: threads,
            ..deck_config
        };
        deck.resistances(&c)?.start(c.clone(), fixed, vec![])
    };
    let mut reference = start(1)?;
    let tape = zams_solve::adjoint::AdjointTape::record(&mut reference, stop)?;
    let (voltage, full) =
        tape.objective_gradient(TransientObjective::Terminal(output), &axes.params, 1)?;
    assert_eq!(full.len(), 5);
    for threads in [1, 4, 8] {
        let run = axes.terminal(&mut start(threads)?, stop, output, None, false)?;
        assert_eq!(run.forward_steps as u64, reference.stats.accepted);
        assert!(run.forward_steps > 1024 && run.replayed_steps > 0);
        assert!((1..=1024).contains(&run.peak_checkpoints));
        assert!((1..=1024).contains(&run.peak_buffered_steps));
        assert!((1..=1024).contains(&run.peak_replay_window));
        assert_eq!(run.voltage.to_bits(), voltage.to_bits());
        assert_eq!(run.gradients.len(), full.len());
        for (g, expected) in run.gradients.iter().zip(&full) {
            assert_eq!(g.nominal.to_bits(), expected.nominal.to_bits());
            assert_eq!(g.derivative.to_bits(), expected.derivative.to_bits());
        }
    }
    Ok(())
}

#[test]
fn rc_ladder_terminal_csv_matches_explicit_checkpoints() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("rc.sp");
    let mut deck = String::from("RC ladder\nV1 n0 0 sin(1 0.1 1meg)\n");
    for i in 0..64 {
        let j = i + 1;
        deck.push_str(&format!("R{i} n{i} n{j} 1\nC{i} n{j} 0 1f\n"));
    }
    std::fs::write(&path, deck + "Rl n64 0 1k\n.tran 20n 2u\n.end")?;
    let csv = |workers, checkpoints: Option<&str>| -> Result<Vec<u8>> {
        let mut flags = Flags::from([
            ("--analysis".into(), "tran".into()),
            ("--probe".into(), "v(n1)".into()),
        ]);
        if let Some(budget) = checkpoints {
            flags.insert("--checkpoints".into(), budget.into());
        }
        let mut deck = crate::deck::load_transient_deck(&path, &flags)?;
        let mut table = Table::for_flags(&flags)?;
        run(&mut deck, &flags, &mut table, workers)?;
        let mut output = Vec::new();
        table.write(&mut output)?;
        Ok(output)
    };
    let expected = csv(1, Some("64"))?;
    assert_eq!(std::str::from_utf8(&expected)?.lines().count(), 131);
    for workers in [1, 4] {
        assert_eq!(csv(workers, None)?, expected);
        assert_eq!(csv(workers, Some("2"))?, expected);
    }
    Ok(())
}

#[test]
fn checkpoint_flags_select_the_terminal_adjoint() -> Result<()> {
    let mut flags = Flags::from([("--probe".into(), "v(out)".into())]);
    assert!(transient_request(&flags)?.is_none());
    flags.insert("--analysis".into(), "tran".into());
    assert!(transient_request(&flags)?.unwrap().schedule.is_none());
    flags.insert("--checkpoints".into(), "4".into());
    let request = transient_request(&flags)?.unwrap();
    assert_eq!(request.probe, Some("v(out)"));
    assert_eq!(request.schedule.unwrap().max_checkpoints(), 4);
    flags.remove("--analysis");
    assert_eq!(
        transient_request(&flags)?
            .unwrap()
            .schedule
            .unwrap()
            .max_checkpoints(),
        4
    );
    flags.insert("--checkpoints".into(), "0".into());
    assert!(transient_request(&flags).is_err());
    Ok(())
}

#[test]
fn on_switch_with_infinite_roff_reports_json_null() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("switch.sp");
    std::fs::write(
        &path,
        "ON switch
V1 in 0 2
S1 in out in 0 contact
R1 out 0 1
.model contact sw(ron=1 vt=0.5)
.sens V(out) DC
.end",
    )?;
    let flags = Flags::from([("--format".into(), "json".into())]);
    let mut deck = crate::deck::load_deck(&path, &flags)?;
    // The SPICE expression parser only accepts finite literals.
    deck.base
        .models
        .get_mut("contact")
        .unwrap()
        .numeric
        .push(("roff".into(), f64::INFINITY));
    let mut table = Table::for_flags(&flags)?;
    run(&mut deck, &flags, &mut table, 1)?;
    let mut output = Vec::new();
    table.write(&mut output)?;
    assert_eq!(
        String::from_utf8(output)?.trim(),
        r#"{"schema_version":1,"columns":["parameter","value","derivative"],"rows":[["v1.dc",2,0.5]
,["s1.ron",1,-0.5]
,["s1.roff",null,0]
,["r1",1,0.5]
]}"#
    );
    Ok(())
}
