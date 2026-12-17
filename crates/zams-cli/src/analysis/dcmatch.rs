//! Chain rule from zero-draw elaboration to shared physical parameter axes.
use super::*;
use crate::{
    deck::{osdi_instance, LoadedDeck},
    expr::scalar,
    front::DrawLedger,
};
use std::sync::OnceLock;
use zams_osdi::{abi, ParamScope};
use zams_solve::{adjoint::ScopedParam, Complex64, DcMismatchParameter};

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
OSDI instance and model parameters. Draws affecting Spectre MOS1 parameters use paired solves.
Both perturbations must preserve the selected bins, connectivity, and native node topology.";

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
        let mut marker = crate::native::instance(&deck.osdi_libraries, &card.model_type)?;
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
    paired: bool,
    pub axes: BTreeMap<Axis, (f64, f64)>,
    pub drives: BTreeMap<String, f64>,
}

// Compare topology separately from numeric parameters. For MOS1 the
// flattened instance and selected model bin must also stay fixed.
#[derive(PartialEq)]
enum FixedDevice<'a> {
    // These devices have no mismatch axes. Their entire elaborated law
    // must stay fixed, including waveform samples and table contents.
    Unchanged(&'a crate::devices::Extra),
    Linear(&'a str, &'a str, &'a str, bool, &'a crate::devices::Control),
    Mutual(&'a str, &'a str, &'a str),
    Mos1(&'a [String; 4], zams_solve::MosType, &'a str, &'a str),
    Resistor(&'a str, &'a [String; 2]),
    Laplace(&'a str, &'a str, &'a str, bool, &'a [String; 2], usize),
}

fn fixed_device(extra: &crate::devices::Extra) -> FixedDevice<'_> {
    use crate::devices::Extra;
    match extra {
        Extra::Behavior { .. }
        | Extra::CurrentSwitch { .. }
        | Extra::FileSource { .. }
        | Extra::Nodeset(..) => FixedDevice::Unchanged(extra),
        Extra::Linear {
            name,
            p,
            n,
            voltage,
            control,
            ..
        } => FixedDevice::Linear(name, p, n, *voltage, control),
        Extra::Mutual(name, a, b, _) => FixedDevice::Mutual(name, a, b),
        Extra::Mos1(pins, m, name, model) => FixedDevice::Mos1(pins, m.kind, name, model),
        Extra::Resistor(name, pins, _) => FixedDevice::Resistor(name, pins),
        Extra::Laplace {
            name,
            p,
            n,
            voltage,
            input,
            transfer,
        } => FixedDevice::Laplace(name, p, n, *voltage, input, transfer.order()),
    }
}

// Only immutable layout data crosses worker boundaries. Native arenas and
// their mutable device state always belong to one elaboration.
struct Layout {
    collapsed: Vec<(u32, u32)>,
    mapping: Vec<u32>,
    external: Vec<u32>,
}

impl Layout {
    fn of(arena: &zams_osdi::OsdiArena) -> Self {
        Self {
            collapsed: arena.collapsed_pairs().to_vec(),
            mapping: arena.scatter().node_mapping.clone(),
            external: arena.scatter().local_to_external.clone(),
        }
    }
}

fn changes(
    center: &LoadedDeck,
    side: &LoadedDeck,
    layouts: &[OnceLock<std::result::Result<Layout, String>>],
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
        if loc != other || fixed_device(a) != fixed_device(b) {
            let at = loc.as_ref().map(|l| format!(" at {l}")).unwrap_or_default();
            return Err(format!("changed or unsupported mismatch auxiliary device{at}").into());
        }
        use crate::devices::Extra::{Laplace, Linear, Mos1, Mutual, Resistor};
        let changed = match (a, b) {
            (Mos1(_, a, ..), Mos1(_, b, ..)) => a != b,
            (Resistor(.., a), Resistor(.., b)) => a != b,
            (Laplace { transfer: a, .. }, Laplace { transfer: b, .. }) => a != b,
            _ => false,
        };
        if changed {
            if !matches!(command, "dcmatch" | "acmatch" | "tranmatch") {
                return Err(format!(
                    "unsupported mismatch auxiliary device variation for {command}"
                )
                .into());
            }
            changes.paired = true;
        }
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
        if osdi_instance(center, e) {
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
                let nominal = layouts[instance]
                    .get_or_init(|| {
                        crate::native::configured_arena(center, e, &center.osdi_libraries, &pins)
                            .map(|arena| Layout::of(&arena))
                            .map_err(|e| e.to_string())
                    })
                    .as_ref()
                    .map_err(Clone::clone)?;
                let shifted =
                    crate::native::configured_arena(side, f, &side.osdi_libraries, &pins)?;
                if nominal.collapsed != shifted.collapsed_pairs()
                    || nominal.mapping != shifted.scatter().node_mapping
                    || nominal.external != shifted.scatter().local_to_external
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

#[derive(Default)]
pub(super) struct PairedValues {
    pub output: Vec<Complex64>,
    // Rejection depends on the numerator alone, even when both paths vary.
    pub numerator: Vec<Complex64>,
}

pub(super) struct Projection {
    // Whole-draw differences for devices without a solver parameter axis.
    pub paired: Vec<(usize, PairedValues)>,
    pub lower: Option<Vec<Vec<f64>>>,
    pub parameters: Vec<DcMismatchParameter>,
    pub columns: Vec<Vec<(usize, f64)>>,
    pub labels: Vec<String>,
    pub correlation: Option<Vec<Vec<f64>>>,
}

// A draw vector s has variance ||L^T s||² for correlation R = L L^T.
// Transform after merging the paired and analytic columns to preserve
// cancellations even for perfectly correlated draws.
pub(super) fn components<T>(s: &[T], lower: Option<&[Vec<f64>]>) -> Vec<T>
where
    T: Copy + Default + std::ops::AddAssign + std::ops::Mul<f64, Output = T>,
{
    let Some(lower) = lower else {
        return s.to_vec();
    };
    let mut out = vec![T::default(); s.len()];
    for (&value, row) in s.iter().zip(lower) {
        for (y, &weight) in out.iter_mut().zip(row) {
            *y += value * weight;
        }
    }
    out
}

pub(super) fn pair(
    deck: &LoadedDeck,
    c: &Circuit,
    probe: &str,
) -> Result<(zams_solve::Node, zams_solve::Node)> {
    deck.resolve_pair(probe, c)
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
    if command == "tranmatch" && deck.uic {
        return Err("tranmatch requires DC initialization and does not support UIC".into());
    }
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
    let native: Vec<_> = deck
        .elements()
        .iter()
        .filter(|e| osdi_instance(deck, e))
        .collect();
    let layouts: Vec<_> = native.iter().map(|_| OnceLock::new()).collect();
    let sides = |i: u64| {
        let (key, label) = ordered[i as usize];
        let perturb = |delta| -> Result<(Changes, LoadedDeck)> {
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
            let mut delta = changes(deck, &shifted, &layouts, command, drive_hz)?;
            if let Some(grid) = &dc {
                // A sweep replaces the card bias but retains M. A zero
                // start hides multiplier changes in the clamped source.
                let varied = |source: &str| {
                    deck.current_multiplier(source) != shifted.current_multiplier(source)
                };
                delta.paired |= match grid {
                    SourceSweep::Single { source, .. } => varied(source),
                    SourceSweep::Nested { inner, outer } => {
                        varied(&inner.source) || varied(&outer.source)
                    }
                };
            }
            Ok((delta, shifted))
        };
        let context = |e| format!("mismatch draw {label}: {e}");
        let (minus, lo) = perturb(-h).map_err(context)?;
        let (plus, hi) = perturb(h).map_err(context)?;
        if !minus.paired && !plus.paired {
            return Ok(((minus, plus), None));
        }
        // Solve the complete draw on both sides, including any shared
        // primitive changes, then leave its analytic column empty.
        let solve = |mut shifted: LoadedDeck| -> Result<PairedValues> {
            if let Some(grid) = &frequencies {
                let c = shifted.circuit()?;
                let output = pair(&shifted, &c, readout.probe)?;
                return acmatch::outputs(&c, output, grid, ratio.as_ref());
            }
            // Reuse the compiled side, with independent continuation for each perturbation.
            if let Some(SourceSweep::Single { source, values, .. }) = &dc {
                if values.len() > 1 && shifted.typed.is_empty() && native.is_empty() {
                    let template = shifted.circuit()?;
                    let (p, n) = pair(&shifted, &template, readout.probe)?;
                    let mut previous = DcSeed::default();
                    let output = values
                        .iter()
                        .map(|&value| {
                            let mut point = ScalarPoint {
                                circuit: template.worker_clone()?,
                                seed: &mut previous,
                            };
                            let bias = shifted.source_bias(source, value);
                            let x = point.settle(Some(bias))?;
                            Ok(Complex64::new(voltage(x, p) - voltage(x, n), 0.))
                        })
                        .collect::<Result<_>>()?;
                    return Ok(PairedValues {
                        output,
                        ..Default::default()
                    });
                }
            }
            let mut values = PairedValues::default();
            scalar_points(&mut shifted, dc.as_ref(), None, |d, mut point, _, _| {
                let value = if command == "tranmatch" {
                    tranmatch::measure(d, point.circuit, readout, &[], 1)?.time
                } else {
                    point.operating_value(d, readout.probe)?
                };
                values.output.push(Complex64::new(value, 0.));
                Ok(())
            })?;
            Ok(values)
        };
        let lo = solve(lo).map_err(context)?;
        let hi = solve(hi).map_err(context)?;
        let difference = |hi: Vec<Complex64>, lo: Vec<Complex64>| {
            hi.into_iter()
                .zip(lo)
                .map(|(a, b)| (a - b) * (0.5 / h))
                .collect()
        };
        let diff = PairedValues {
            output: difference(hi.output, lo.output),
            numerator: difference(hi.numerator, lo.numerator),
        };
        Ok((
            (Changes::default(), Changes::default()),
            Some((i as usize, diff)),
        ))
    };
    let batches = mc::trial_batches(ordered.len() as u64, workers, |range| {
        range
            .map(sides)
            .collect::<std::result::Result<Vec<_>, String>>()
    })?;
    let c = deck.circuit()?;
    let (mut sides, paired): (Vec<_>, Vec<_>) = batches.into_iter().flatten().unzip();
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
                    let index = axis
                        .parameter(nominal, weight, deck, &native)?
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
        .map(|(_, label)| hb::quoted(label, table.json))
        .collect::<Vec<_>>();
    let paired: Vec<_> = paired.into_iter().flatten().collect();
    let lower = match &correlation {
        Some(r) if !paired.is_empty() => Some(
            crate::spectre::statistics::cholesky(r.len(), |i, j| r[i][j])
                .ok_or("invalid mismatch correlation matrix")?,
        ),
        _ => None,
    };
    let draws = Projection {
        paired,
        lower,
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
    let prefix = table.prefix.len();
    let mut point = 0;
    scalar_points(deck, dc.as_ref(), Some(c), |d, mut bias, y, x| {
        table.prefix.truncate(prefix);
        for value in [y, x].into_iter().flatten() {
            table
                .prefix
                .push_str(&table.screening_fields([Some(value)]));
            table.prefix.push(',');
        }
        // The adjoint settles a private clone. In a switch sweep,
        // settle the original too so the next bias inherits its switch bits.
        // Empty projections already settle the original in operating_value.
        if x.is_some()
            && !draws.parameters.is_empty()
            && !bias.circuit.switch_state_snapshot().is_empty()
        {
            bias.settle(None)?;
        }
        scalar_report(d, bias, readout, &draws, workers, table, point)?;
        point += 1;
        Ok(())
    })?;
    table.prefix.truncate(prefix);
    Ok(())
}

#[derive(Clone, Default)]
struct DcSeed {
    solution: Option<Vec<f64>>,
    switches: Vec<bool>,
}

struct ScalarPoint<'a> {
    circuit: Circuit,
    seed: &'a mut DcSeed,
}

impl ScalarPoint<'_> {
    fn settle(&mut self, bias: Option<(&str, f64)>) -> Result<&[f64]> {
        if self.seed.solution.is_some() {
            self.circuit.seed_switch_state(&self.seed.switches)?;
        }
        let x =
            self.circuit
                .operating_point(self.seed.solution.as_deref(), bias, &Backend::Auto)?;
        self.seed.switches = self.circuit.switch_state_snapshot();
        Ok(self.seed.solution.insert(x))
    }

    fn operating_value(&mut self, deck: &LoadedDeck, probe: &str) -> Result<f64> {
        let (p, n) = pair(deck, &self.circuit, probe)?;
        let x = self.settle(None)?;
        Ok(voltage(x, p) - voltage(x, n))
    }
}

fn scalar_points(
    deck: &mut LoadedDeck,
    grid: Option<&SourceSweep>,
    mut first: Option<Circuit>,
    mut visit: impl FnMut(&LoadedDeck, ScalarPoint<'_>, Option<f64>, Option<f64>) -> Result<()>,
) -> Result<()> {
    let mut at = |d: &LoadedDeck, seed: &mut DcSeed, y, x| {
        let circuit = first.take().map_or_else(|| d.circuit(), Ok)?;
        visit(d, ScalarPoint { circuit, seed }, y, x)
    };
    match grid {
        None => at(deck, &mut DcSeed::default(), None, None)?,
        Some(SourceSweep::Single { source, values, .. }) => {
            let mut previous = DcSeed::default();
            for &x in values {
                deck.set_dc_source(source, x)?;
                at(deck, &mut previous, None, Some(x))?;
            }
        }
        Some(SourceSweep::Nested { inner, outer }) => {
            let values = inner.values()?;
            // Each nominal or perturbed grid owns its continuation. At a row
            // boundary both the Newton seed and switch bits come from col 0.
            let mut row_anchor = DcSeed::default();
            for y in outer.values()? {
                deck.set_dc_source(&outer.source, y)?;
                let mut previous = std::mem::take(&mut row_anchor);
                for (col, &x) in values.iter().enumerate() {
                    deck.set_dc_source(&inner.source, x)?;
                    at(deck, &mut previous, Some(y), Some(x))?;
                    if col == 0 {
                        row_anchor.clone_from(&previous);
                    }
                }
            }
        }
    }
    Ok(())
}

fn scalar_report(
    deck: &LoadedDeck,
    mut bias: ScalarPoint<'_>,
    readout: Readout<'_>,
    draws: &Projection,
    workers: usize,
    table: &mut Table,
    point: usize,
) -> Result<()> {
    let correlation = draws.correlation.as_deref();
    let (output, result) = if readout.command == "tranmatch" {
        let t = tranmatch::measure(deck, bias.circuit, readout, &draws.parameters, workers)?;
        (
            t.time,
            (!draws.parameters.is_empty())
                .then(|| t.project(&draws.columns, correlation))
                .transpose()?,
        )
    } else if draws.parameters.is_empty() {
        (bias.operating_value(deck, readout.probe)?, None)
    } else {
        let c = bias.circuit;
        let result = c.dc_mismatch_projected(
            pair(deck, &c, readout.probe)?,
            &draws.parameters,
            &draws.columns,
            correlation,
            &Backend::Auto,
        )?;
        (result.output, Some(result))
    };
    if draws.paired.is_empty() {
        if let Some(r) = result {
            return scalar_rows(
                table,
                &draws.labels,
                output,
                r.variance,
                r.factors
                    .into_iter()
                    .map(|f| (f.sensitivity, f.contribution)),
            );
        }
        return scalar_rows(
            table,
            &draws.labels,
            output,
            0.,
            std::iter::repeat((0., 0.)),
        );
    }
    let mut sensitivities = vec![0.; draws.labels.len()];
    if let Some(r) = result {
        for (s, factor) in sensitivities.iter_mut().zip(r.factors) {
            *s = factor.sensitivity;
        }
    }
    for (i, values) in &draws.paired {
        sensitivities[*i] = values.output[point].re;
    }
    let factors = sensitivities
        .iter()
        .enumerate()
        .map(|(i, &s)| (s, acmatch::contribution(&sensitivities, correlation, i)));
    let variance: f64 = components(&sensitivities, draws.lower.as_deref())
        .into_iter()
        .map(|s| s * s)
        .sum();
    if !variance.is_finite() {
        return Err("non-finite mismatch variance".into());
    }
    scalar_rows(table, &draws.labels, output, variance, factors)
}

fn scalar_rows(
    table: &mut Table,
    labels: &[String],
    nominal: f64,
    variance: f64,
    factors: impl Iterator<Item = (f64, f64)>,
) -> Result<()> {
    let sigma = variance.sqrt();
    let rows = labels.iter().zip(factors);
    for (label, (s, contribution)) in table.contributors(rows, |(_, (_, share))| *share) {
        table.screening_row(
            format_args!("{label}"),
            [nominal, variance, sigma, s, contribution].map(Some),
        );
    }
    Ok(())
}

#[test]
fn swept_current_multiplier_sigma_tracks_bias() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("copies.sp");
    std::fs::write(
        &path,
        "swept copies
.param copies=agauss(2,0.1,1)
I1 0 out 0 m={copies}
R1 out 0 1k
.dc I1 0 1m 1m
.end",
    )?;
    let flags = Flags::new();
    let (cards, _) = crate::deck::load_inputs(&path, &flags, false, Some("dcmatch"))?;
    let plan = DeckPlan::new(&cards, &flags, None)?;
    let cache = crate::deck::ModelCache::default();
    let elaborate = |side: &DrawLedger| plan.frozen_point(0, side, &cache);
    let ledger = DrawLedger::default();
    let mut deck = elaborate(&ledger)?;
    let mut table = Table::default();
    run(
        &mut deck,
        ledger,
        Readout {
            command: "dcmatch",
            probe: "v(out)",
            flags: &flags,
        },
        &mut table,
        1,
        elaborate,
    )?;
    let sigma = table.columns.iter().position(|k| k == "sigma").unwrap();
    assert_eq!(table.rows.lines().count(), 2);
    for (row, expected) in table.rows.lines().zip([0., 0.1]) {
        let value: f64 = row.split(',').nth(sigma).unwrap().parse()?;
        assert!((value - expected).abs() < 1e-10, "{row}");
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
