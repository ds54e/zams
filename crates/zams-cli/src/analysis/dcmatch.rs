//! Chain rule from zero-draw elaboration to shared physical parameter axes.
use super::*;
use crate::{deck::LoadedDeck, expr::scalar, front::DrawLedger};
use std::sync::Arc;
use zams_osdi::{abi, OsdiLibrary, ParamScope};
use zams_solve::{adjoint::ScopedParam, DcMismatchParameter, GROUND};

pub(super) const HELP: &str = "Estimate first-order DC mismatch at zero statistical draw.
  --probe EXPR          v(node), v(positive,negative), or i(branch). Overrides the deck output.
Spectre accepts NAME (p n) dcmatch or NAME dcmatch oprobe=VSOURCE porti=1.
A native DC sweep reports each source_value, or outer_value and inner_value for two axes.
Gaussian sigma uses the declared width before truncation. Correlated contributions are
signed shares of variance in the declared mismatch coordinates.
  --h VALUE             Elaboration half-step in standard deviations (default 0.001)
Each draw row reports the nominal output, total variance and sigma, signed sensitivity,
and variance contribution. Reused draws move all dependent device parameters together.
Physical axes include resistances, independent DC sources, diode Is/Vt (including model Is/N), and real
OSDI instance and model parameters. Both perturbations must preserve the selected bins,
connectivity, and native node topology.";

// OSDI's insertion order is the flattened deck order. Model perturbations
// apply to each consuming instance, even when they share a model card.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Axis {
    Primitive(String),
    Native {
        instance: usize,
        model: bool,
        position: usize,
    },
}
impl Axis {
    fn parameter(
        &self,
        nominal: f64,
        loading: f64,
        deck: &LoadedDeck,
        native: &[&zams_solve::SpiceElement],
        libs: &[Arc<OsdiLibrary>],
    ) -> Result<Option<DcMismatchParameter>> {
        let (instance, model, position) = match self {
            Self::Primitive(name) => return Ok(Some(DcMismatchParameter::Primitive(name.clone()))),
            Self::Native {
                instance,
                model,
                position,
            } => (instance, model, position),
        };
        let device = native[*instance];
        let card = &deck.models[&device.args[0]];
        let args = device.args[1..].as_chunks::<2>().0;
        let (scope, name) = if *model {
            (ParamScope::Model, &card.numeric[*position].0)
        } else {
            (ParamScope::Instance, &args[*position][0])
        };
        // A later assignment (including a descriptor alias) wins. Label the
        // slot on an unconfigured builder; no device setup or OP is needed.
        let mut marker = crate::native::instance(libs, &card.model_type)?;
        marker.set_real_param(scope, name, 0.)?;
        if *model {
            for (key, _) in &card.numeric[position + 1..] {
                marker.set_param_numeric(scope, key, 1.)?;
            }
        } else {
            for [key, _] in &args[position + 1..] {
                marker.set_param_numeric(scope, key, 1.)?;
            }
        }
        Ok((marker.get_real_param(scope, name)? == 0.).then(|| {
            ScopedParam {
                instance: *instance,
                scope,
                name: name.clone(),
                step: nominal.abs().max(loading.abs()) * f64::EPSILON.cbrt(),
            }
            .into()
        }))
    }
}

#[derive(Default)]
pub(super) struct Changes {
    pub axes: BTreeMap<Axis, (f64, f64)>,
    pub drives: BTreeMap<String, f64>,
}

// Fixed devices stamped by the CLI participate in the nominal Jacobian. Check
// their complete configuration on each side before accepting a zero loading.
#[derive(PartialEq)]
enum FixedDevice<'a> {
    Linear(&'a str, &'a str, &'a str, bool, &'a crate::devices::Control),
    Nodeset(&'a str, f64),
    Mutual(&'a str, &'a str, &'a str),
    Mos1(&'a [String; 4], &'a zams_solve::Mos1),
}

fn fixed_device(extra: &crate::devices::Extra) -> Option<FixedDevice<'_>> {
    use crate::devices::Extra;
    Some(match extra {
        Extra::Linear {
            name,
            p,
            n,
            voltage,
            control,
            ..
        } => FixedDevice::Linear(name, p, n, *voltage, control),
        Extra::Nodeset(node, v) => FixedDevice::Nodeset(node, *v),
        Extra::Mutual(name, a, b, _) => FixedDevice::Mutual(name, a, b),
        Extra::Mos1(pins, m) => FixedDevice::Mos1(pins, m),
        _ => return None,
    })
}

fn changes(
    center: &LoadedDeck,
    side: &LoadedDeck,
    libs: &[Arc<OsdiLibrary>],
    command: &str,
    hz: Option<f64>,
) -> Result<Changes> {
    let dynamic = command != "dcmatch";
    let mut drives = Vec::new();
    let elements = center.elements();
    if elements.len() != side.elements().len() || center.libraries != side.libraries {
        return Err("draw changes deck topology".into());
    }
    if center.options != side.options {
        return Err("draw changes simulator options".into());
    }
    for d in [center, side] {
        if !(d.rf.ports.is_empty() && d.rf.lines.is_empty() && d.nports.is_empty()) {
            return Err("mismatch analysis does not support RF ports or transmission lines".into());
        }
    }
    if center.extra.len() != side.extra.len() {
        return Err("draw changes auxiliary device topology".into());
    }
    let mut changes = Changes::default();
    for ((a, loc), (b, other)) in center.extra.iter().zip(&side.extra) {
        if loc != other || fixed_device(a).is_none_or(|device| Some(device) != fixed_device(b)) {
            let at = loc.as_ref().map(|l| format!(" at {l}")).unwrap_or_default();
            return Err(format!("changed or unsupported mismatch auxiliary device{at}").into());
        }
        use crate::devices::Extra::{Linear, Mutual};
        let (name, value, shifted, supported) = match (a, b) {
            (Linear { name, gain, .. }, Linear { gain: shifted, .. }) => (
                name,
                gain,
                shifted,
                matches!(command, "acmatch" | "stbmatch" | "hbmatch"),
            ),
            (Mutual(name, _, _, k), Mutual(_, _, _, shifted)) => {
                (name, k, shifted, command == "hbmatch")
            }
            _ => continue,
        };
        if value != shifted {
            if !supported {
                return Err(format!("unsupported mismatch auxiliary device gain at {name}").into());
            }
            changes
                .axes
                .insert(Axis::Primitive(name.clone()), (*value, *shifted));
        }
    }
    let mut instance = 0;
    let mut record = |axis, a, b| {
        if a != b {
            changes.axes.insert(axis, (a, b));
        }
    };
    for (e, f) in elements.iter().zip(side.elements()) {
        let topology = || format!("draw changes topology or model bin at {}", e.name);
        if e.kind != f.kind
            || e.name != f.name
            || e.nodes != f.nodes
            || e.location != f.location
            || e.args.len() != f.args.len()
        {
            return Err(topology().into());
        }
        if hz.is_some() && e.ac != f.ac {
            let (Some(_), Some(_)) = (e.ac, f.ac) else {
                return Err(topology().into());
            };
            drives.extend(["acmag", "acphase"].map(|k| format!("{}.{k}", e.name)));
        }
        let args = &e.args;
        if matches!(e.kind, 'm' | 'n') {
            if args.is_empty() || args[0] != f.args[0] || args.len().is_multiple_of(2) {
                return Err(topology().into());
            }
            let model = center
                .models
                .get(&args[0])
                .ok_or_else(|| format!("missing model {} on {}", args[0], e.name))?;
            let other = side.models.get(&args[0]).ok_or_else(topology)?;
            if model.model_type != other.model_type
                || model.strings != other.strings
                || model.numeric.len() != other.numeric.len()
            {
                return Err(topology().into());
            }
            if args != &f.args || model.numeric != other.numeric {
                // Compact-model setup can collapse an internal node while the
                // card and external pins stay identical. Compare at the full
                // elaboration step, including simultaneous parameter changes.
                let pins = e
                    .nodes
                    .iter()
                    .map(|pin| {
                        if pin == "0" {
                            abi::GROUND
                        } else {
                            e.nodes.iter().position(|p| p == pin).unwrap() as u32
                        }
                    })
                    .collect::<Vec<_>>();
                let a = crate::native::configured_arena(center, e, libs, &pins)?;
                let b = crate::native::configured_arena(side, f, libs, &pins)?;
                if a.collapsed_pairs() != b.collapsed_pairs()
                    || a.scatter().node_mapping != b.scatter().node_mapping
                    || a.scatter().local_to_external != b.scatter().local_to_external
                {
                    return Err(format!("draw changes native node topology at {}", e.name).into());
                }
            }
            let native = |model, position| Axis::Native {
                instance,
                model,
                position,
            };
            for (i, ((k, a), (l, b))) in model.numeric.iter().zip(&other.numeric).enumerate() {
                if k != l {
                    return Err(topology().into());
                }
                record(native(true, i), *a, *b);
            }
            for (i, (a, b)) in args[1..]
                .as_chunks::<2>()
                .0
                .iter()
                .zip(f.args[1..].as_chunks::<2>().0)
                .enumerate()
            {
                if a[0] != b[0] {
                    return Err(topology().into());
                }
                if a[1] != b[1] {
                    record(native(false, i), scalar(&a[1])?, scalar(&b[1])?);
                }
            }
            instance += 1;
            continue;
        }
        if let Some(model) = args.first().and_then(|n| center.models.get(n)) {
            let other = side.models.get(&args[0]).ok_or_else(topology)?;
            if args[0] != f.args[0]
                || model.model_type != other.model_type
                || model.numeric.len() != other.numeric.len()
                || model.strings != other.strings
            {
                return Err(topology().into());
            }
            for ((key, a), (rhs, b)) in model.numeric.iter().zip(&other.numeric) {
                if key != rhs {
                    return Err(topology().into());
                }
                if a == b {
                    continue;
                }
                let (field, scale) = match (e.kind, model.model_type.as_str(), key.as_str()) {
                    ('d', "d", "is") => ("is", 1.),
                    ('d', "d", k @ ("cjo" | "vj" | "m")) if dynamic => (k, 1.),
                    ('d', "d", "n") => {
                        // The solver differentiates nominal Vt. Its diode stamp then
                        // scales both Vt and Is to the operating temperature.
                        let tnom = model
                            .numeric
                            .iter()
                            .find(|(k, _)| k == "tnom")
                            .map(|(_, v)| *v)
                            .map_or_else(
                                || center.options.get("tnom").map_or(Ok(27.), |s| scalar(s)),
                                Ok,
                            )?;
                        ("vt", (1.380649e-23 / 1.602176634e-19) * (tnom + 273.15))
                    }
                    _ => {
                        return Err(
                            format!("unsupported model variation {key} at {}", e.name).into()
                        )
                    }
                };
                record(
                    Axis::Primitive(format!("{}.{field}", e.name)),
                    a * scale,
                    b * scale,
                );
            }
        }
        for (i, (a, b)) in args
            .iter()
            .zip(&f.args)
            .enumerate()
            .filter(|(_, (a, b))| a != b)
        {
            let parameter = match e.kind {
                'c' | 'l' if dynamic && args.len() == 1 => e.name.clone(),
                'r' if args.len() == 1 => e.name.clone(),
                'v' | 'i' if args.len() == 1 || (args[0] == "dc" && i == 1) => {
                    format!("{}.dc", e.name)
                }
                'v' | 'i' if command == "hbmatch" && args[0] == "sin" && matches!(i, 1 | 2 | 6) => {
                    let field = match i {
                        1 => "offset",
                        2 => "amplitude",
                        _ => "phase",
                    };
                    format!("{}.{field}", e.name)
                }
                'd' if args.len() == 2 && scalar(&args[0]).is_ok() => {
                    format!("{}.{}", e.name, ["is", "vt"][i])
                }
                _ => {
                    return Err(format!(
                        "draw changes topology or unsupported parameter at {}",
                        e.name
                    )
                    .into())
                }
            };
            record(Axis::Primitive(parameter), scalar(a)?, scalar(b)?);
        }
    }
    if let Some(hz) = hz.filter(|_| !drives.is_empty()) {
        changes.drives = acmatch::drive_coordinates(&side.circuit()?, hz, drives)?;
    }
    Ok(changes)
}

#[derive(Clone, Copy)]
pub(super) struct Readout<'a> {
    pub probe: &'a str,
    pub flags: &'a Flags,
    pub command: &'a str,
}

pub(super) struct Projection {
    pub parameters: Vec<DcMismatchParameter>,
    pub columns: Vec<Vec<(usize, f64)>>,
    pub labels: Vec<String>,
    pub correlation: Option<Vec<Vec<f64>>>,
}

pub(super) fn pair(
    deck: &LoadedDeck,
    c: &Circuit,
    probe: &str,
) -> Result<(zams_solve::Node, zams_solve::Node)> {
    let probe = probe.to_ascii_lowercase();
    if let Some((p, n)) = probe
        .strip_prefix("v(")
        .and_then(|s| s.strip_suffix(')'))
        .and_then(|s| s.split_once(','))
    {
        Ok(zams_solve::SensOutput::Voltage(p.trim().into(), n.trim().into()).resolve(c)?)
    } else {
        Ok((deck.resolve(&Probe::parse(&probe)?, c)?, GROUND))
    }
}

pub(super) fn run(
    deck: &mut LoadedDeck,
    ledger: DrawLedger,
    readout: Readout<'_>,
    table: &mut Table,
    workers: usize,
    elaborate: impl Fn(&DrawLedger) -> Result<LoadedDeck> + Sync,
) -> Result<()> {
    let flags = readout.flags;
    let h = scalar(flags.get("--h").map_or("0.001", String::as_str))?;
    if h <= 0. {
        return Err("--h must be positive".into());
    }
    let command = readout.command;
    // Native DC axes live inside a deck point. Clamp the swept sources on
    // both sides of every draw so their original cards contribute no loading.
    let dc = if command == "dcmatch" {
        dc_sweep(deck, flags)?
    } else {
        None
    };
    if let Some(grid) = &dc {
        grid.set_start(deck)?;
    }
    let sweep = match command {
        "acmatch" => Some("ac"),
        "stbmatch" => Some("stb"),
        _ => None,
    };
    let frequencies = sweep
        .map(|kind| lti::prepare_sweep(deck, kind, flags))
        .transpose()?;
    let hb_grid = (command == "hbmatch")
        .then(|| hbmatch::Grid::new(deck, flags))
        .transpose()?;
    let ratio = acmatch::ratio(deck, flags)?;
    // Only ordinary AC uses the phasors printed on the source cards.
    let drive_hz = frequencies
        .as_ref()
        .filter(|_| command == "acmatch" && ratio.is_none())
        .map(|g| g[0]);
    let sites = ledger.sites();
    if sites.labels.is_empty() {
        return Err("mismatch analysis found no statistical draw sites".into());
    }
    let mut ordered: Vec<_> = sites.labels.iter().collect();
    ordered.sort_by_key(|(_, label)| *label);
    let keys: Vec<_> = ordered.iter().map(|(id, _)| **id).collect();
    let correlation = sites.correlation(&keys);
    let mut parameters = Vec::new();
    let mut indices = BTreeMap::new();
    let mut columns = Vec::new();
    // DeckPlan has verified the selected native libraries.
    let libs = deck
        .libraries
        .iter()
        .map(|p| unsafe { zams_osdi::OsdiLibrary::load(p) })
        .collect::<zams_osdi::Result<Vec<_>>>()?;
    let sides = |i: u64| {
        let (key, label) = ordered[i as usize];
        let perturb = |delta| -> Result<Changes> {
            let side = DrawLedger::shifted(*key, delta);
            let mut shifted = elaborate(&side)?;
            if let Some(grid) = &dc {
                fn axis(a: &DcSweep) -> (&str, f64, f64, f64) {
                    (&a.source, a.start, a.stop, a.step)
                }
                if deck.dc.as_ref().map(axis) != shifted.dc.as_ref().map(axis)
                    || deck.dc2.as_ref().map(axis) != shifted.dc2.as_ref().map(axis)
                    || deck.dc_list != shifted.dc_list
                {
                    return Err("draw changes DC sweep grid".into());
                }
                grid.set_start(&mut shifted)?;
            }
            if side.sites() != sites {
                return Err("draw changes active statistical sites or correlation".into());
            }
            if command == "stbmatch"
                && !lti::stb_probe(&shifted, flags)?.eq_ignore_ascii_case(readout.probe)
            {
                return Err("draw changes STB probe".into());
            }
            if let (Some(kind), Some(grid)) = (sweep, &frequencies) {
                if !lti::sweep_override(flags)
                    && &lti::prepare_sweep(&shifted, kind, flags)? != grid
                {
                    return Err(format!(
                        "draw changes {} frequency grid",
                        kind.to_ascii_uppercase()
                    )
                    .into());
                }
            }
            if let Some(grid) = &hb_grid {
                if hbmatch::Grid::new(&shifted, flags)? != *grid {
                    return Err("draw changes HB frequency grid or harmonics".into());
                }
            }
            if command == "tranmatch"
                && (deck.tran != shifted.tran
                    || deck.ic != shifted.ic
                    || deck.tran_start != shifted.tran_start
                    || deck.transient_config()?.max_step != shifted.transient_config()?.max_step)
            {
                return Err("draw changes transient mesh or initial conditions".into());
            }
            changes(deck, &shifted, &libs, command, drive_hz)
        };
        let context = |e| format!("mismatch draw {label}: {e}");
        Ok((perturb(-h).map_err(context)?, perturb(h).map_err(context)?))
    };
    let batches = mc::trial_batches(ordered.len() as u64, workers, |range| {
        range
            .map(sides)
            .collect::<std::result::Result<Vec<_>, String>>()
    })?;
    let native: Vec<_> = deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'm' | 'n'))
        .collect();
    let c = deck.circuit()?;
    let mut sides: Vec<_> = batches.into_iter().flatten().collect();
    if let Some(hz) = drive_hz {
        acmatch::resolve_drives(&c, hz, &mut sides)?;
    }
    for (minus, plus) in sides {
        let mut minus = minus.axes;
        let mut column = Vec::new();
        // Keep the union; a one-sided dependency can be absent on either side.
        let mut load = |axis: Axis, nominal: f64, lo, hi| -> Result<()> {
            let weight: f64 = (hi - lo) / (2. * h);
            if weight != 0. {
                if let std::collections::btree_map::Entry::Vacant(entry) =
                    indices.entry(axis.clone())
                {
                    let index =
                        axis.parameter(nominal, weight, deck, &native, &libs)?
                            .map(|parameter| {
                                parameters.push(parameter);
                                parameters.len() - 1
                            });
                    entry.insert(index);
                }
                if let Some(index) = indices[&axis] {
                    column.push((index, weight));
                }
            }
            Ok(())
        };
        for (axis, (center, hi)) in plus.axes {
            let lo = minus.remove(&axis).map_or(center, |(_, v)| v);
            load(axis, center, lo, hi)?;
        }
        for (axis, (center, lo)) in minus {
            load(axis, center, lo, center)?;
        }
        columns.push(column);
    }
    let labels = ordered
        .into_iter()
        .map(|(_, label)| {
            if table.json {
                crate::quoted(label)
            } else {
                format!("\"{}\"", label.replace('"', "\"\""))
            }
        })
        .collect::<Vec<_>>();
    let draws = Projection {
        parameters,
        columns,
        labels,
        correlation,
    };
    if let Some(grid) = hb_grid {
        c.set_osdi_workers(workers);
        return hbmatch::report(deck, &c, readout.probe, grid, draws, table);
    }
    if let Some(grid) = frequencies {
        c.set_osdi_workers(workers);
        if command == "stbmatch" {
            return acmatch::stability(&c, readout.probe, &grid, draws, workers, table);
        }
        let output = pair(deck, &c, readout.probe)?;
        return acmatch::report(&c, output, &grid, draws, ratio, workers, table);
    }
    let axes: &[&str] = match &dc {
        Some(SourceSweep::Nested { .. }) => &NESTED_COLUMNS,
        Some(SourceSweep::Single { label, .. }) => &[label],
        None => &[],
    };
    table.columns(
        axes.iter()
            .copied()
            .chain([
                "draw",
                "nominal",
                "variance",
                "sigma",
                "sensitivity",
                "contribution",
            ])
            .map(String::from),
    )?;
    if let Some(grid) = dc {
        let (source, inner, outer) = match grid {
            SourceSweep::Single { source, values, .. } => (source, values, None),
            SourceSweep::Nested { inner, outer } => {
                let values = inner.values()?;
                (inner.source, values, Some(outer))
            }
        };
        let rows = outer.as_ref().map(DcSweep::values).transpose()?;
        // The first circuit was assembled at the start of both axes.
        let mut first = Some(c);
        let prefix = table.prefix.len();
        for &y in rows.as_deref().unwrap_or(&[0.]) {
            if let Some(axis) = &outer {
                deck.set_dc_source(&axis.source, y)?;
            }
            for &x in &inner {
                deck.set_dc_source(&source, x)?;
                table.prefix.truncate(prefix);
                if outer.is_some() {
                    table.prefix.push_str(&format!("{y},"));
                }
                table.prefix.push_str(&format!("{x},"));
                let circuit = match first.take() {
                    Some(c) => c,
                    None => deck.circuit()?,
                };
                scalar_report(deck, circuit, readout, &draws, workers, table)?;
            }
        }
        table.prefix.truncate(prefix);
        return Ok(());
    }
    scalar_report(deck, c, readout, &draws, workers, table)
}

fn scalar_report(
    deck: &LoadedDeck,
    mut c: Circuit,
    readout: Readout<'_>,
    draws: &Projection,
    workers: usize,
    table: &mut Table,
) -> Result<()> {
    let result = if readout.command == "tranmatch" {
        let t = tranmatch::measure(deck, c, readout, draws, workers)?;
        if draws.parameters.is_empty() {
            return scalar_rows(
                table,
                &draws.labels,
                t.time,
                0.,
                std::iter::repeat((0., 0.)),
            );
        }
        t.project(&draws.columns, draws.correlation.as_deref())?
    } else {
        let pair = pair(deck, &c, readout.probe)?;
        if draws.parameters.is_empty() {
            let x = c.operating_point(None, None, &Backend::Auto)?;
            let v = voltage(&x, pair.0) - voltage(&x, pair.1);
            return scalar_rows(table, &draws.labels, v, 0., std::iter::repeat((0., 0.)));
        }
        c.dc_mismatch_projected(
            pair,
            &draws.parameters,
            &draws.columns,
            draws.correlation.as_deref(),
            &Backend::Auto,
        )?
    };
    scalar_rows(
        table,
        &draws.labels,
        result.output,
        result.variance,
        result
            .factors
            .into_iter()
            .map(|f| (f.sensitivity, f.contribution)),
    )
}

fn scalar_rows(
    table: &mut Table,
    labels: &[String],
    nominal: f64,
    variance: f64,
    factors: impl Iterator<Item = (f64, f64)>,
) -> Result<()> {
    let sigma = variance.sqrt();
    for (label, (s, contribution)) in labels.iter().zip(factors) {
        table.row(&format!(
            "{label},{nominal},{variance},{sigma},{s},{contribution}"
        ));
    }
    Ok(())
}

#[test]
fn ac_draw_preserves_card_phase_at_zero_and_signed_magnitude() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let deck = |mag, phase| -> Result<LoadedDeck> {
        let file = dir.0.join("draw.sp");
        std::fs::write(&file, format!("source\nV1 a 0 AC {mag} {phase}\n.end\n"))?;
        crate::deck::load_deck(&file, &Flags::new())
    };
    let center = deck(-1, 30)?;
    let mut sides = [(
        changes(&center, &deck(-2, -90)?, &[], "acmatch", Some(100.))?,
        changes(&center, &deck(0, 150)?, &[], "acmatch", Some(100.))?,
    )];
    acmatch::resolve_drives(&center.circuit()?, 100., &mut sides)?;
    let [(lo, hi)] = sides;
    let mag = Axis::Primitive("v1.acmag".into());
    let phase = Axis::Primitive("v1.acphase".into());
    assert_eq!(lo.axes[&mag], (-1., -2.));
    assert_eq!(hi.axes[&mag], (-1., 0.));
    assert_eq!(lo.axes[&phase], (30., -90.));
    assert_eq!(hi.axes[&phase], (30., 150.));
    Ok(())
}
