//! Chain rule from zero-draw elaboration to shared physical parameter axes.
use super::{
    screening::{campaign_rank::Ranking, DeviceRank},
    *,
};
use crate::probe_core::voltage_difference;
use crate::{
    deck::{LoadedDeck, OsdiIdx, OsdiSlots},
    expr::scalar,
    front::DrawLedger,
};
use std::{collections::BTreeSet, sync::OnceLock};
use zams_osdi::{abi, ParamScope};
use zams_solve::{adjoint::ScopedParam, Complex64, DcMismatchParameter};

const DEFAULT_HALF_STEP: f64 = 0.001;

pub(super) const HELP: &str = "Estimate first-order DC mismatch at zero statistical draw.
  --probe EXPR          v(node), v(positive,negative), or i(branch). Overrides the deck output.
  --probe rank(spec,corner,sigma_mc,n_runs,EXPR)  Rank devices by absolute signed variance share.
Device sigma is the signed square root of its contribution. --top-k applies after grouping.
Spectre accepts NAME (p n) dcmatch or NAME dcmatch oprobe=VSOURCE porti=1.
A native DC sweep reports each source_value, or outer_value and inner_value for two axes.
Gaussian sigma uses the declared width before truncation. Correlated contributions are
signed shares of variance in the declared mismatch coordinates.
  --h VALUE             Elaboration half-step in standard deviations (default 0.001)
Each draw row reports the nominal output, total variance and sigma, signed sensitivity,
and variance contribution. Reused draws move all dependent device parameters together.
Physical axes include resistances, controlled gains, independent DC sources, SIN offsets,
diode Is/Vt (including model Is/N) and Rs, switch Ron/Roff, and real OSDI instance
and model parameters.
Capacitance, inductance, mutual coupling and diode charge have zero DC sensitivity.
Paired solves cover Spectre MOS1, built-in MOS threshold, gain and geometry, and BJT BF.
Both perturbations must preserve the selected bins, connectivity, and native node topology.";

// OSDI slots follow circuit assembly order. Model perturbations
// apply to each consuming instance, even when they share a model card.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Axis {
    Primitive(String),
    Native {
        instance: OsdiIdx,
        model: bool,
        position: usize,
    },
}
impl Axis {
    fn parameter(
        &self,
        nominal: f64,
        loading: f64,
        relative_step: f64,
        deck: &LoadedDeck,
        slots: &OsdiSlots,
    ) -> Result<Option<DcMismatchParameter>> {
        let (instance, model, position) = match self {
            Self::Primitive(name) => return Ok(Some(DcMismatchParameter::Primitive(name.clone()))),
            Self::Native {
                instance,
                model,
                position,
            } => (instance, model, position),
        };
        let device = slots.element(deck, *instance);
        let card = &deck.models[&device.args[0]];
        let args = device.args[1..].as_chunks::<2>().0;
        let (scope, name) = if *model {
            (ParamScope::Model, &card.numeric[*position].0)
        } else {
            (ParamScope::Instance, &args[*position][0])
        };
        // A later assignment (including a descriptor alias) wins. Label the
        // slot on an unconfigured builder; no device setup or OP is needed.
        let descriptor = deck.osdi_descriptor(card);
        let mut marker = crate::native::instance(&deck.osdi_libraries, descriptor)?;
        marker.set_real_param(scope, name, 0.)?;
        if *model {
            for (key, _) in &card.numeric[position + 1..] {
                marker.set_param_numeric(scope, key, 1.)?;
            }
        } else {
            for [key, value] in &args[position + 1..] {
                if !value.starts_with('"') && !crate::native::instance_temperature(descriptor, key)
                {
                    marker.set_param_numeric(scope, key, 1.)?;
                }
            }
        }
        Ok((marker.get_real_param(scope, name)? == 0.).then(|| {
            ScopedParam {
                instance: instance.index(),
                scope,
                name: name.clone(),
                step: nominal.abs().max(loading.abs()) * relative_step,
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

// Built-in BSIM4 has an AC stamp but no analytic bias gradient. Even
// independent load draws can move that bias, so pair the whole sweep.
fn pair_ac_sweep(deck: &LoadedDeck) -> bool {
    deck.elements()
        .iter()
        .any(|e| deck.builtin_bsim4_instance(e))
}

// The startup adjoint cannot reverse the coupled flux projection.
fn pair_transient(deck: &LoadedDeck) -> bool {
    deck.extra
        .iter()
        .any(|(e, _)| matches!(e, crate::devices::Extra::Mutual(..)))
}

impl DeckPlan<'_> {
    // For a candidate refusal, classify the same nominal perturbations as
    // mismatch without solving. Paired sweeps need no analytic derivatives.
    pub(crate) fn mismatch_uses_adjoint(
        &self,
        index: usize,
        command: &str,
        require_pair: bool,
    ) -> Result<bool> {
        let ledger = DrawLedger::default();
        let center = self.frozen_point(index, &ledger, &self.models)?;
        if command == "acmatch" && pair_ac_sweep(&center)
            || command == "tranmatch" && pair_transient(&center)
        {
            return Ok(false);
        }
        // With no draw sites, report the element capability for the
        // requested analysis just as for other static compat checks.
        if ledger.is_empty() {
            return Ok(true);
        }
        let slots = center.osdi_slots();
        let layouts: Vec<_> = (0..slots.len()).map(|_| OnceLock::new()).collect();
        let hz = center
            .ac
            .as_ref()
            .filter(|_| command == "acmatch")
            .map(|ac| ac.start);
        let mut paired = false;
        for key in ledger.sites().labels.keys() {
            let perturb = |delta| {
                let side = DrawLedger::batch(std::iter::once(*key), delta);
                let shifted = self.frozen_point(index, &side, &self.models)?;
                changes(&center, &shifted, &slots, &layouts, command, hz)
            };
            let lo = perturb(-DEFAULT_HALF_STEP)?;
            let hi = perturb(DEFAULT_HALF_STEP)?;
            if lo.paired || hi.paired {
                paired = true;
            } else if lo.axes != hi.axes || lo.drives != hi.drives {
                return Ok(true);
            }
        }
        // A purely nominal sweep (e.g. a quadratic draw) still validates
        // small-signal devices unless at least one pair was actually solved.
        Ok(require_pair && !paired)
    }
}

fn changes(
    center: &LoadedDeck,
    side: &LoadedDeck,
    slots: &OsdiSlots,
    layouts: &[OnceLock<std::result::Result<Layout, String>>],
    command: &str,
    hz: Option<f64>,
) -> Result<Changes> {
    let dynamic = command != "dcmatch";
    let supports_pairs = matches!(command, "dcmatch" | "acmatch" | "tranmatch");
    let mut drives = Vec::new();
    let elements = center.elements();
    if elements.len() != side.elements().len() || center.libraries != side.libraries {
        return Err("draw changes deck topology".into());
    }
    if center.options != side.options {
        return Err("draw changes simulator options".into());
    }
    let fixed_hb = command == "hbmatch"
        && center.nports.len() == side.nports.len()
        && center
            .nports
            .iter()
            .zip(&side.nports)
            .all(|(a, b)| a.same_network(b));
    for d in [center, side] {
        if !(d.rf.ports.is_empty() && d.rf.lines.is_empty() && (d.nports.is_empty() || fixed_hb)) {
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
            if command == "tranmatch" && a.step_predicates() != b.step_predicates() {
                return Err(crate::outcome::execution(format!(
                    "transient adjoint cannot differentiate a draw-dependent step time{at}"
                )));
            }
            if command == "tranmatch" && matches!(a, crate::devices::Extra::Behavior { .. }) {
                return Err(crate::outcome::execution(format!(
                    "transient adjoint cannot differentiate a draw-dependent behavioral law{at}"
                )));
            }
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
            if !supports_pairs {
                return Err(format!(
                    "unsupported mismatch auxiliary device variation for {command}"
                )
                .into());
            }
            changes.paired = true;
        }
        let (name, value, shifted) = match (a, b) {
            (Linear { name, gain, .. }, Linear { gain: shifted, .. }) => (name, gain, shifted),
            (Mutual(name, _, _, k), Mutual(_, _, _, shifted)) if dynamic => (name, k, shifted),
            _ => continue,
        };
        if value != shifted {
            changes
                .axes
                .insert(Axis::Primitive(name.clone()), (*value, *shifted));
        }
    }
    let mut record = |axis, a, b| {
        if a != b {
            changes.axes.insert(axis, (a, b));
        }
    };
    for ((card, e), f) in center.cards().zip(side.elements()) {
        let topology = || format!("draw changes topology or model bin at {}", e.name);
        if e.kind != f.kind
            || e.name != f.name
            || e.nodes != f.nodes
            || e.location != f.location
            || e.args.len() != f.args.len()
        {
            return Err(topology().into());
        }
        // Independent current arguments already include M. Other parallel
        // copies affect the whole device law, with no primitive M axis.
        if e.multiplier != f.multiplier && e.kind != 'i' {
            if !supports_pairs {
                return Err(format!(
                    "unsupported multiplier variation at {} for {command}",
                    e.name
                )
                .into());
            }
            changes.paired = true;
        }
        if hz.is_some() && e.ac != f.ac {
            let (Some(_), Some(_)) = (e.ac, f.ac) else {
                return Err(topology().into());
            };
            drives.extend(["acmag", "acphase"].map(|k| format!("{}.{k}", e.name)));
        }
        let args = &e.args;
        if let Some(instance) = slots.get(card) {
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
                let nominal = layouts[instance.index()]
                    .get_or_init(|| {
                        crate::native::configured_arena(center, e, &pins)
                            .map(|arena| Layout::of(&arena))
                            .map_err(|e| e.to_string())
                    })
                    .as_ref()
                    .map_err(Clone::clone)?;
                let shifted = crate::native::configured_arena(side, f, &pins)?;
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
                    // A temperature draw changes setup itself. There is no
                    // descriptor slot to perturb on the nominal instance.
                    if crate::native::instance_temperature(center.osdi_descriptor(model), &a[0]) {
                        if !supports_pairs {
                            return Err(
                                format!("unsupported temperature draw for {command}").into()
                            );
                        }
                        changes.paired = true;
                    } else {
                        record(native(false, i), scalar(&a[1])?, scalar(&b[1])?);
                    }
                }
            }
            continue;
        }
        if e.kind == 's' {
            // Inline switches have four numeric fields. A named model and
            // its optional initial state must stay fixed. Use the same
            // effective parallel resistances as the switch stamp in both cases.
            if args.len() != 4 && args != &f.args {
                return Err(topology().into());
            }
            let model = center.switch_model(e)?;
            let other = side.switch_model(f)?;
            for ((key, a), (_, b)) in model.numeric.into_iter().zip(other.numeric) {
                if a == b {
                    continue;
                }
                if !matches!(key.as_str(), "ron" | "roff") {
                    return Err(format!("unsupported model variation {key} at {}", e.name).into());
                }
                // The transient tape has no switch resistance axis.
                changes.paired |= command == "tranmatch";
                record(Axis::Primitive(format!("{}.{key}", e.name)), a, b);
            }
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
                    // Flicker coefficients never enter the deterministic stamps.
                    // Charge affects dynamic analyses only. Keep the draw itself
                    // so other devices sharing it still contribute.
                    ('d', "d", "kf" | "af") => continue,
                    ('d', "d", "cjo" | "vj" | "m" | "tt" | "fc") if !dynamic => continue,
                    // Re-elaborate the entire draw, including all instances
                    // sharing this model and any co-varying primitive axes.
                    (
                        'm' | 'n',
                        _,
                        "vto" | "vt0" | "vth" | "vth0" | "delvto" | "delvt0" | "kp" | "lambda"
                        | "u0",
                    )
                    | ('q', "npn" | "pnp", "bf")
                    | ('d', "d", "tt" | "fc")
                        if supports_pairs =>
                    {
                        changes.paired = true;
                        continue;
                    }
                    ('d', "d", k @ ("is" | "rs" | "cjo" | "vj" | "m")) => (k, 1.),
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
                // The model name precedes key/value pairs. Only a value
                // may move, never a key, model bin or terminal.
                'm' | 'n'
                    if supports_pairs
                        && i > 0
                        && i.is_multiple_of(2)
                        && matches!(
                            args[i - 1].as_str(),
                            "w" | "l" | "ad" | "as" | "pd" | "ps" | "delvto" | "delvt0"
                        ) =>
                {
                    changes.paired = true;
                    continue;
                }
                // Storage has no DC stamp. Leave the draw column present
                // so shared resistive loadings and correlations still apply.
                'c' | 'l' if i == 0 && (args.len() == 1 || e.kind == 'l') => {
                    if !dynamic {
                        continue;
                    }
                    e.name.clone()
                }
                // A positional value or model can precede key/value pairs.
                // Only the resistance itself may change on this axis.
                'r' if (args.len() - i) % 2 == 1 && (i == 0 || args[i - 1] == "r") => {
                    e.name.clone()
                }
                'v' | 'i' if command == "tranmatch" && combined_sine(args) && i == 1 => continue,
                'e' | 'g' if args.len() == 1 => e.name.clone(),
                // F/H retain the controlling branch as their first argument.
                'f' | 'h' if args.len() == 2 && i == 1 => e.name.clone(),
                'v' | 'i' if args.len() == 1 || (args[0] == "dc" && i == 1) => {
                    format!("{}.dc", e.name)
                }
                // In AC the offset can change the bias Jacobian, but only
                // the AC clause contributes a phasor to the excitation.
                'v' | 'i' if args[0] == "sin" && i == 1 => {
                    if matches!(command, "tranmatch" | "hbmatch") {
                        format!("{}.offset", e.name)
                    } else {
                        format!("{}.dc", e.name)
                    }
                }
                // A DC sweep or explicit bias shadows VO at the operating point.
                'v' | 'i' if combined_sine(args) && i == 3 => {
                    if !matches!(command, "tranmatch" | "hbmatch") {
                        continue;
                    }
                    format!("{}.offset", e.name)
                }
                'v' | 'i' if command == "hbmatch" && args[0] == "sin" && matches!(i, 2 | 6) => {
                    let field = if i == 2 { "amplitude" } else { "phase" };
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
            let (mut a, mut b) = (scalar(a)?, scalar(b)?);
            // Scalar R arguments are R/M, but the hierarchy retains M
            // when the solver differentiates the per-copy resistance.
            if e.kind == 'r' && args.len() == 1 {
                a *= e.multiplier;
                b *= f.multiplier;
            }
            record(Axis::Primitive(parameter), a, b);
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
    pub rank: Option<DeviceRank>,
    mesh: Option<tranmatch::Mesh>,
    // Whole-draw differences for devices without a solver parameter axis.
    pub paired: Vec<(usize, PairedValues)>,
    pub lower: Option<Vec<Vec<f64>>>,
    pub parameters: Vec<DcMismatchParameter>,
    pub columns: Vec<Vec<(usize, f64)>>,
    pub labels: Vec<String>,
    pub correlation: Option<Vec<Vec<f64>>>,
}

/// One cold bias and its derivatives in the deck's standardized draw order.
#[derive(Default)]
pub(super) struct BiasGradient {
    pub value: f64,
    pub sensitivities: Vec<f64>,
    pub solves: usize,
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

fn combined_sine(args: &[String]) -> bool {
    matches!(args, [dc, _, wave, ..] if dc == "dc" && wave == "sin")
}

// Preserve the usual division and its rounding whenever both spans fit.
// Either subtraction or doubling a finite half-step can overflow.
fn centered_slope(hi: f64, lo: f64, h: f64) -> f64 {
    let delta = hi - lo;
    let span = 2. * h;
    if delta.is_finite() && span.is_finite() {
        delta / span
    } else {
        hi.midpoint(-lo) / h
    }
}

// Bias analyses still validate the hidden waveform with the same frozen
// draws. Transient and HB already see the waveform selected by the parser.
fn waveform_analysis<'a>(deck: &LoadedDeck, command: &'a str) -> Option<&'a str> {
    let analysis = match command {
        "dcmatch" | "acmatch" => command,
        "stbmatch" => "stb",
        _ => return None,
    };
    // Skip a second elaboration for ordinary DC-only decks. Translated
    // Spectre locations are virtual, so use the original input when known.
    // Only the parser determines whether a candidate actually has a wave.
    let mut files = BTreeSet::new();
    for source in deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'v' | 'i') && crate::deck::dc_source_value(&e.args).is_some())
    {
        match &source.location {
            Some(loc) if loc.file.is_absolute() => files.insert(loc.file.as_ref()),
            _ if deck.inputs.len() == 1 => files.insert(deck.inputs.first()?.as_path()),
            _ => return Some(analysis),
        };
    }
    files
        .into_iter()
        .any(|path| {
            std::fs::read_to_string(path).map_or(true, |mut text| {
                text.make_ascii_lowercase();
                text.contains("sin") || text.contains("pulse") || text.contains("pwl")
            })
        })
        .then_some(analysis)
}

// Compare only the hidden source operands. Keep the selected analysis,
// sweep, device models and all other elements from the original plan.
type HiddenWaves = BTreeMap<String, Vec<String>>;

fn hidden_waves(bias: &LoadedDeck, waves: &LoadedDeck) -> Result<HiddenWaves> {
    let biases: BTreeMap<_, _> = bias
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'v' | 'i'))
        .filter(|e| crate::deck::dc_source_value(&e.args).is_some())
        .map(|e| (&e.name, e))
        .collect();
    let mut hidden = HiddenWaves::new();
    for wave in waves
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'v' | 'i'))
    {
        let Some(&e) = biases.get(&wave.name) else {
            continue;
        };
        if !matches!(
            wave.args.first().map(String::as_str),
            Some("sin" | "pulse" | "pwl")
        ) {
            continue;
        }
        if wave.nodes != e.nodes || wave.location != e.location {
            return Err(format!("inconsistent DC and transient source {}", e.name).into());
        }
        // Only VO may vary behind an explicit DC bias.
        let mut args = wave.args.clone();
        if args[0] == "sin" {
            args.remove(1);
        }
        hidden.insert(wave.name.clone(), args);
    }
    Ok(hidden)
}

// A guard depending on an outer .step can select a different .dc card
// at each corner. Such a sweep is known only after the corner is bound.
// Replay it with a scalar temperature, keeping the original bias order.
pub(super) fn conditional_temperature(
    deck: &LoadedDeck,
    readout: Readout<'_>,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let point = table.run;
    let mut at = |temp: f64, outer: Option<f64>, start: bool| -> Result<()> {
        if start {
            table.dc_continuation = Some(Box::default());
        }
        let mut flags = readout.flags.clone();
        flags.insert("--temp".into(), temp.to_string());
        let (cards, rc) = crate::deck::load_inputs_preserving_dc(
            Path::new(required(&flags, "--netlist")?),
            &flags,
            "dcmatch",
        )?;
        let mut plan = DeckPlan::with_grid_ledger(
            &cards,
            &flags,
            rc,
            Some(&DrawLedger::default()),
            "dcmatch",
        )?;
        plan.line_domain = deck.line_domain;
        let elaborate = |side: &DrawLedger| -> Result<_> {
            let mut d = plan.frozen_point(point, side, &plan.models)?;
            if d.coordinates != deck.coordinates
                || d.dc != deck.dc
                || d.dc2 != deck.dc2
                || d.dc_list != deck.dc_list
            {
                return Err("temperature or draw changes the selected DC sweep grid".into());
            }
            // Only the independent inner source, if any, still needs a sweep.
            if let Some(list) = &mut d.dc_list {
                list.values = vec![temp];
            }
            for axis in [&mut d.base.dc, &mut d.base.dc2].into_iter().flatten() {
                if axis.source.eq_ignore_ascii_case("temp") {
                    axis.start = temp;
                    axis.stop = temp;
                } else if let Some(y) = outer {
                    axis.start = y;
                    axis.stop = y;
                }
            }
            Ok(d)
        };
        let ledger = DrawLedger::default();
        let mut d = elaborate(&ledger)?;
        crate::soa::check_assertions(&d, crate::soa::Scope::Point(point))?;
        run(
            &mut d,
            ledger,
            Readout {
                flags: &flags,
                ..readout
            },
            table,
            workers,
            elaborate,
        )
    };
    match dc_sweep(deck, readout.flags)? {
        Some(SourceSweep::Single { values, .. }) => {
            for (i, t) in values.into_iter().enumerate() {
                at(t, None, i == 0)?;
            }
        }
        Some(SourceSweep::Nested { inner, outer }) if inner.source.eq_ignore_ascii_case("temp") => {
            let temps = inner.values()?;
            for y in outer.values()? {
                for (i, &t) in temps.iter().enumerate() {
                    at(t, Some(y), i == 0)?;
                }
            }
        }
        Some(SourceSweep::Nested { outer, .. }) => {
            for t in outer.values()? {
                at(t, None, false)?;
            }
        }
        None => return Err("missing temperature sweep".into()),
    }
    Ok(())
}

pub(super) fn run(
    deck: &mut LoadedDeck,
    ledger: DrawLedger,
    mut readout: Readout<'_>,
    table: &mut Table,
    workers: usize,
    elaborate: impl Fn(&DrawLedger) -> Result<LoadedDeck> + Sync,
) -> Result<()> {
    let ranking = match &table.campaign_rank {
        Some((spec, _)) => Some((
            DeviceRank {
                spec: spec.clone(),
                owners: Vec::new(),
            },
            readout.probe,
        )),
        None => DeviceRank::parse(readout.probe)?,
    };
    let mut rank = if let Some((request, probe)) = ranking {
        let reason = if !matches!(readout.command, "dcmatch" | "acmatch") {
            Some(format!(
                "no matching device ranking adjoint for {}",
                readout.command
            ))
        } else if ledger.is_empty() {
            Some("no statistical draw sites".to_owned())
        } else {
            None
        };
        if let Some(reason) = reason {
            DeviceRank::columns(table, &[])?;
            request.emit(table, Ranking::unranked(reason));
            return Ok(());
        }
        readout.probe = probe;
        Some(request)
    } else {
        None
    };
    let flags = readout.flags;
    let h = flags
        .get("--h")
        .map_or(Ok(DEFAULT_HALF_STEP), |s| scalar(s))?;
    if h <= 0. {
        return Err("--h must be positive".into());
    }
    let command = readout.command;
    // Front-end reductions use effective ohms. For multipliers retained by
    // the solver, changes() restores the corresponding per-copy coordinate.
    deck.rf.resistor_nominals.clear();
    if command == "tranmatch" && deck.uic {
        return Err("tranmatch requires DC initialization and does not support UIC".into());
    }
    // Timing always records a tape, including for paired perturbations.
    // Diagnose lines before changes() or the draw worker erases the site.
    if command == "tranmatch" && (flags.contains_key("--threshold") || !deck.rf.lines.is_empty()) {
        deck.check_transient_adjoint(command)?;
    }
    let point = table.run;
    let inputs = waveform_analysis(deck, command)
        .map(|kind| -> Result<_> {
            let (mut cards, rc) = crate::deck::load_waveform_inputs(
                Path::new(required(flags, "--netlist")?),
                flags,
                kind,
            )?;
            // The complementary waveform must use the same rebuilt DC grid.
            if table.rebuilt_dc != [None, None] {
                cards.invocation.command = Some("dcmatch");
            }
            Ok((cards, rc))
        })
        .transpose()?;
    let plan = inputs
        .as_ref()
        .map(|(cards, rc)| {
            DeckPlan::with_grid_ledger(cards, flags, rc.clone(), Some(&DrawLedger::default()), "dc")
        })
        .transpose()?;
    let bind = |d: &LoadedDeck, side: &DrawLedger| -> Result<HiddenWaves> {
        let Some(plan) = &plan else {
            return Ok(HiddenWaves::new());
        };
        let other = plan.frozen_point(point, side, &plan.models)?;
        hidden_waves(d, &other)
    };
    let hidden = bind(deck, &ledger)?;
    let paired_ac = command == "acmatch" && pair_ac_sweep(deck);
    let coupled_start = command == "tranmatch" && pair_transient(deck);
    // Native DC axes live inside a deck point. Clamp the swept sources on
    // both sides of every draw so their original cards contribute no loading.
    // A caller requesting one bias has already set all source values.
    let dc = if command == "dcmatch" && table.bias_gradient.is_none() {
        dc_sweep(deck, flags)?
    } else {
        None
    };
    if let Some(grid) = &dc {
        grid.set_start(deck)?;
    }
    // Resolve the requested measurement before launching any perturbations.
    // Reuse this nominal circuit for the projection at the starting bias.
    let mut mesh = None;
    let nominal = if let Some(request) = &rank {
        let c = deck.circuit()?;
        if let Err(e) = deck.resolve_pair(readout.probe, &c) {
            DeviceRank::columns(table, &[])?;
            request.emit(
                table,
                Ranking::unranked(format!("no matching adjoint for {}: {e}", readout.probe)),
            );
            return Ok(());
        }
        Some(Ok(c))
    } else if command == "tranmatch" {
        let c = deck.circuit()?;
        // A terminal impulse invalidates the objective even without draws.
        // transient_measure also checks the perturbed circuits.
        if !flags.contains_key("--threshold") {
            let (output, _) = deck.resolve_pair(readout.probe, &c)?;
            sens::check_terminal_current(deck, &c, output)?;
        }
        // A draw can move a pole across a step subdivision boundary.
        // Hold the nominal RL mesh fixed on both sides of the difference.
        mesh = Some(tranmatch::mesh(deck, &c, Some(flags))?);
        Some(Ok(c))
    } else if command == "dcmatch" && !ledger.is_empty() {
        // A draw can change model bins even when the nominal model cannot
        // be loaded. Preserve that diagnostic ahead of construction errors.
        let circuit = deck.circuit();
        if let Ok(c) = &circuit {
            deck.resolve_pair(readout.probe, c)?;
        }
        Some(circuit)
    } else {
        None
    };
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
    let coordinates = ledger.coordinates();
    let sites = ledger.sites();
    if sites.labels.is_empty() {
        return Err("mismatch analysis found no statistical draw sites".into());
    }
    let mut ordered: Vec<_> = sites.labels.iter().collect();
    ordered.sort_by_key(|(_, label)| *label);
    let keys: Vec<_> = ordered.iter().map(|(id, _)| **id).collect();
    if let Some(request) = &mut rank {
        request.owners = keys
            .iter()
            .map(|key| sites.device_owner.get(key).cloned())
            .collect();
    }
    let correlation = sites.correlation(&keys);
    let mut parameters = Vec::new();
    let mut indices = BTreeMap::new();
    let mut columns = Vec::new();
    let slots = deck.osdi_slots();
    let layouts: Vec<_> = (0..slots.len()).map(|_| OnceLock::new()).collect();
    let perturb = |group: &[usize], delta: f64| -> Result<(Changes, LoadedDeck)> {
        let ids = group.iter().map(|&i| keys[i]);
        let side = if let Some(mut z) = coordinates.clone() {
            for key in ids {
                *z.entry(key).or_default() += delta;
            }
            if table.bias_gradient.is_some() {
                DrawLedger::reliability(z)
            } else {
                DrawLedger::latent(z)
            }
        } else {
            DrawLedger::batch(ids, delta)
        };
        let mut shifted = elaborate(&side)?;
        let other = bind(&shifted, &side)?;
        if let Some(name) = other
            .keys()
            .chain(hidden.keys())
            .find(|k| other.get(*k) != hidden.get(*k))
        {
            return Err(format!("draw changes topology or unsupported parameter at {name}").into());
        }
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
            if !lti::sweep_override(flags) && &lti::prepare_sweep(&shifted, kind, flags)? != grid {
                return Err(
                    format!("draw changes {} frequency grid", kind.to_ascii_uppercase()).into(),
                );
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
        let mut delta = changes(deck, &shifted, &slots, &layouts, command, drive_hz)?;
        delta.paired |= paired_ac || coupled_start && !delta.axes.is_empty();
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
    let mut history = table.dc_continuation.take();
    // Workers take ownership of their draw's two seeds. The lock protects
    // only the map transfer, never elaboration or a circuit solve.
    let paired_history = history
        .as_mut()
        .map(|h| std::sync::Mutex::new(&mut h.paired));
    let sides = |i: usize| -> std::result::Result<_, (crate::Exit, String)> {
        let label = ordered[i].1;
        let context = |e: Box<dyn std::error::Error>| {
            (
                crate::outcome::classify(e.as_ref()),
                format!("mismatch draw {label}: {e}"),
            )
        };
        let (minus, lo) = perturb(&[i], -h).map_err(context)?;
        let (plus, hi) = perturb(&[i], h).map_err(context)?;
        if !minus.paired && !plus.paired {
            return Ok(((minus, plus), None));
        }
        // Solve the complete draw on both sides, including any shared
        // primitive changes, then leave its analytic column empty.
        let solve = |mut shifted: LoadedDeck, rebuilt: Option<&mut RebuiltDc>| -> Result<_> {
            if let Some(grid) = &frequencies {
                let c = shifted.circuit()?;
                let output = shifted.resolve_pair(readout.probe, &c)?;
                shifted.resistances(&c)?.check_implicit_dc(&c)?;
                return acmatch::outputs(&c, output, grid, ratio.as_ref());
            }
            // Reuse the compiled side, with independent continuation for each perturbation.
            if let Some(SourceSweep::Single { source, values, .. }) = &dc {
                if values.len() > 1 && shifted.typed.is_empty() && slots.is_empty() {
                    let template = shifted.circuit()?;
                    let (p, n) = shifted.resolve_pair(readout.probe, &template)?;
                    let mut previous = DcSeed::default();
                    let output = values
                        .iter()
                        .map(|&value| {
                            let mut point = ScalarPoint {
                                circuit: template.worker_clone()?,
                                seed: &mut previous,
                                rebuilt: None,
                            };
                            let bias = shifted.source_bias(source, value);
                            let x = point.settle(&shifted, Some(bias))?;
                            Ok(Complex64::new(voltage_difference(x, (p, n)), 0.))
                        })
                        .collect::<Result<_>>()?;
                    return Ok(PairedValues {
                        output,
                        ..Default::default()
                    });
                }
            }
            let mut values = PairedValues::default();
            scalar_points(
                &mut shifted,
                dc.as_ref(),
                None,
                rebuilt,
                |d, mut point, _, _| {
                    let value = if let Some(mesh) = &mesh {
                        transient_measure(d, point.circuit, mesh, readout, None, 1)?.0
                    } else {
                        point.operating_value(d, readout.probe)?
                    };
                    values.output.push(Complex64::new(value, 0.));
                    Ok(())
                },
            )?;
            Ok(values)
        };
        let mut seeds = paired_history
            .as_ref()
            .map(|map| map.lock().unwrap().remove(&keys[i]).unwrap_or_default());
        let lo = solve(lo, seeds.as_mut().map(|s| &mut s[0])).map_err(context)?;
        let hi = solve(hi, seeds.as_mut().map(|s| &mut s[1])).map_err(context)?;
        if let (Some(map), Some(seeds)) = (&paired_history, seeds) {
            map.lock().unwrap().insert(keys[i], seeds);
        }
        let difference = |hi: Vec<Complex64>, lo: Vec<Complex64>| {
            hi.into_iter()
                .zip(lo)
                .map(|(a, b)| {
                    let slope = (a - b) * (0.5 / h);
                    // A tiny step can overflow the reciprocal even for a flat response.
                    if command == "dcmatch" && !slope.re.is_finite() {
                        Complex64::new(centered_slope(a.re, b.re, h), 0.)
                    } else {
                        slope
                    }
                })
                .collect()
        };
        let diff = PairedValues {
            output: difference(hi.output, lo.output),
            numerator: difference(hi.numerator, lo.numerator),
        };
        Ok(((Changes::default(), Changes::default()), Some((i, diff))))
    };
    // Only independent, scoped DC draws can share an elaboration. Keep
    // columns in label order, including shadowed draws with no changed axis.
    let owner = |i: usize| sites.device_owner.get(&keys[i]).map(String::as_str);
    let inside = |name: &str, path: &str| {
        name == path || name.strip_prefix(path).is_some_and(|s| s.starts_with('.'))
    };
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in 0..keys.len() {
        if command == "dcmatch"
            && correlation.is_none()
            && (coordinates.is_none() || flags.contains_key("--extract"))
        {
            if let Some(path) = owner(i) {
                if let Some(group) = groups.iter_mut().find(|g| {
                    g.iter()
                        .all(|&j| owner(j).is_some_and(|p| !inside(p, path) && !inside(path, p)))
                }) {
                    group.push(i);
                    continue;
                }
            }
        }
        groups.push(vec![i]);
    }
    let split = |group: &[usize], delta| {
        let (changes, _) = perturb(group, delta).ok()?;
        if changes.paired || !changes.drives.is_empty() {
            return None;
        }
        let mut columns: Vec<_> = group.iter().map(|_| Changes::default()).collect();
        for (axis, values) in changes.axes {
            let name = match &axis {
                Axis::Primitive(name) => name,
                Axis::Native { instance, .. } => &slots.element(deck, *instance).name,
            };
            let index = group
                .iter()
                .position(|&i| inside(name, owner(i).unwrap()))?;
            columns[index].axes.insert(axis, values);
        }
        Some(columns)
    };
    let batches = mc::trial_batches(groups.len() as u64, workers, |range| {
        let mut rows = Vec::new();
        for id in range {
            let group = &groups[id as usize];
            if group.len() > 1 {
                if let (Some(lo), Some(hi)) = (split(group, -h), split(group, h)) {
                    rows.extend(
                        group
                            .iter()
                            .copied()
                            .zip(lo.into_iter().zip(hi).map(|pair| (pair, None))),
                    );
                    continue;
                }
            }
            // Paired solves, topology errors and ambiguous ownership need
            // the complete single-draw path (including its diagnostics).
            for &i in group {
                // Preserve the exit classification across workers, including
                // a missing measurement on either side of a paired solve.
                match sides(i) {
                    Ok(pair) => rows.push((i, pair)),
                    Err(e) => return Ok(Err(e)),
                }
            }
        }
        Ok(Ok(rows))
    })?;
    let mut rows = Vec::new();
    for batch in batches {
        rows.extend(batch.map_err(|(exit, message)| exit.error(message))?);
    }
    let c = nominal.unwrap_or_else(|| deck.circuit())?;
    rows.sort_unstable_by_key(|r| r.0);
    let (mut sides, paired): (Vec<_>, Vec<_>) = rows.into_iter().map(|r| r.1).unzip();
    if let Some(hz) = drive_hz {
        acmatch::resolve_drives(&c, hz, &mut sides)?;
    }
    // HB uses fourth-order Richardson extrapolation. Its optimal relative
    // step is larger than for a centered second-order difference, avoiding
    // cancellation in small charge projections on the two phase grids.
    let relative_step = if hb_grid.is_some() {
        f64::EPSILON.powf(0.2)
    } else {
        f64::EPSILON.cbrt()
    };
    for (minus, plus) in sides {
        let mut minus = minus.axes;
        let mut column = Vec::new();
        // Keep the union; a one-sided dependency can be absent on either side.
        let mut load = |axis: Axis, nominal: f64, lo, hi| -> Result<()> {
            let weight = centered_slope(hi, lo, h);
            if !weight.is_finite() {
                return Err(crate::outcome::execution("non-finite mismatch loading"));
            }
            if weight != 0. {
                if let std::collections::btree_map::Entry::Vacant(entry) =
                    indices.entry(axis.clone())
                {
                    let index = axis
                        .parameter(nominal, weight, relative_step, deck, &slots)?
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
        Some(r) if !paired.is_empty() || table.campaign_gradient.is_some() => Some(
            crate::spectre::statistics::cholesky(r.len(), |i, j| r[i][j])
                .ok_or("invalid mismatch correlation matrix")?,
        ),
        _ => None,
    };
    let draws = Projection {
        rank,
        mesh,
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
        deck.resistances(&c)?.check_implicit_dc(&c)?;
        // With no analytic axes the CLI uses ordinary sweeps directly.
        if draws.parameters.is_empty() {
            if command == "acmatch" && !draws.paired.is_empty() {
                c.check_paired_ac_mismatch_devices()?;
            } else {
                c.check_ac_sensitivity_devices()?;
            }
        }
        c.set_osdi_workers(workers);
        if command == "stbmatch" {
            return acmatch::stability(&c, readout.probe, &grid, draws, workers, table);
        }
        let output = deck.resolve_pair(readout.probe, &c)?;
        return acmatch::report(&c, output, &grid, draws, ratio, workers, table);
    }
    let [outer, inner] = table.rebuilt_dc;
    let axes: &[&str] = match &dc {
        Some(SourceSweep::Nested { .. }) => &NESTED_COLUMNS,
        _ if outer.is_some() => &NESTED_COLUMNS,
        Some(SourceSweep::Single { label, .. }) => &[label],
        None if inner.is_some() => &["source_value"],
        None => &[],
    };
    if draws.rank.is_some() {
        DeviceRank::columns(table, axes)?;
    } else {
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
    }
    let prefix = table.prefix.len();
    let mut point = 0;
    let rebuilt = history.as_mut().map(|h| &mut h.nominal);
    scalar_points(deck, dc.as_ref(), Some(c), rebuilt, |d, mut bias, y, x| {
        table.prefix.truncate(prefix);
        for value in [y.or(outer), x.or(inner)].into_iter().flatten() {
            table
                .prefix
                .push_str(&table.screening_fields([Some(value)]));
            table.prefix.push(',');
        }
        // Empty and fully paired projections continue in operating_value.
        if (x.is_some() || bias.rebuilt.is_some()) && !draws.parameters.is_empty() {
            bias.prepare_adjoint(d)?;
        }
        scalar_report(d, bias, readout, &draws, workers, table, point)?;
        point += 1;
        Ok(())
    })?;
    table.prefix.truncate(prefix);
    table.dc_continuation = history;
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
    rebuilt: Option<&'a mut RebuiltDc>,
}

impl ScalarPoint<'_> {
    fn prepare_adjoint(&mut self, deck: &LoadedDeck) -> Result<()> {
        let traits = self.circuit.traits();
        let nonlinear = traits.nl_static || traits.nl_charge || traits.osdi;
        if !nonlinear && self.circuit.switch_state_snapshot().is_empty() {
            return Ok(());
        }
        let continuing = self.seed.solution.is_some()
            || self
                .rebuilt
                .as_ref()
                .is_some_and(|h| !h.solution.is_empty());
        self.settle(deck, None)?;
        if continuing && nonlinear {
            // The adjoint solves a private OP without a guess argument. Give
            // it the accepted branch as voltage hints. Nodesets are released
            // before linearization and never become constraints on the probe.
            let mut builder = deck.builder()?;
            let x = self.seed.solution.as_ref().unwrap();
            for (name, node) in self.circuit.named_nodes() {
                builder.nodeset(name, x[node.0]);
            }
            self.circuit = deck.finish_circuit(builder)?;
            self.circuit.seed_switch_state(&self.seed.switches)?;
        }
        Ok(())
    }

    fn settle(&mut self, deck: &LoadedDeck, bias: Option<(&str, f64)>) -> Result<&[f64]> {
        if let Some(history) = &mut self.rebuilt {
            // Restamping can change node and switch order. Use the same
            // name-based continuation as the ordinary DC sweep.
            let x = history
                .solve(deck, &mut self.circuit, bias, &mut None)
                .map_err(crate::outcome::execution)?;
            self.seed.switches = self.circuit.switch_state_snapshot();
            return Ok(self.seed.solution.insert(x));
        }
        if self.seed.solution.is_some() {
            self.circuit.seed_switch_state(&self.seed.switches)?;
        }
        let x = deck
            .resistances(&self.circuit)?
            .operating_point(&mut self.circuit, 0., self.seed.solution.as_deref(), bias)
            .map_err(crate::outcome::execution)?;
        self.seed.switches = self.circuit.switch_state_snapshot();
        Ok(self.seed.solution.insert(x))
    }

    fn operating_value(&mut self, deck: &LoadedDeck, probe: &str) -> Result<f64> {
        let (p, n) = deck.resolve_pair(probe, &self.circuit)?;
        let x = self.settle(deck, None)?;
        Ok(voltage_difference(x, (p, n)))
    }
}

fn scalar_points(
    deck: &mut LoadedDeck,
    grid: Option<&SourceSweep>,
    mut first: Option<Circuit>,
    mut rebuilt: Option<&mut RebuiltDc>,
    mut visit: impl FnMut(&LoadedDeck, ScalarPoint<'_>, Option<f64>, Option<f64>) -> Result<()>,
) -> Result<()> {
    let mut at = |d: &LoadedDeck, seed: &mut DcSeed, y, x| {
        let circuit = first.take().map_or_else(|| d.circuit(), Ok)?;
        visit(
            d,
            ScalarPoint {
                circuit,
                seed,
                rebuilt: rebuilt.as_deref_mut(),
            },
            y,
            x,
        )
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

fn transient_measure(
    deck: &LoadedDeck,
    c: Circuit,
    mesh: &tranmatch::Mesh,
    readout: Readout<'_>,
    draws: Option<&Projection>,
    workers: usize,
) -> Result<(f64, Option<zams_solve::DcMismatchProjection>)> {
    let flags = readout.flags;
    let draws = draws.filter(|d| !d.parameters.is_empty());
    if flags.contains_key("--threshold") {
        let params = draws.map_or(&[][..], |d| d.parameters.as_slice());
        let t = mesh.measure(deck, c, readout, params, workers)?;
        return Ok((
            t.time,
            draws
                .map(|d| t.project(&d.columns, d.correlation.as_deref()))
                .transpose()?,
        ));
    }
    if flags
        .keys()
        .any(|k| k.starts_with("--trigger") || matches!(k.as_str(), "--direction" | "--occurrence"))
    {
        return Err("crossing options require --threshold".into());
    }
    if draws.is_some() {
        deck.check_transient_adjoint("tranmatch")?;
    }
    let target = deck.resolve_pair(readout.probe, &c)?;
    sens::check_terminal_current(deck, &c, target.0)?;
    let (mut sim, resistances, stop) = mesh.start(deck, c, workers)?;
    let Some(draws) = draws else {
        resistances
            .advance(&mut sim, stop)
            .map_err(crate::outcome::execution)?;
        crate::sim::observe_run(&sim, 0)?;
        return Ok((voltage_difference(&sim.x, target), None));
    };
    let tape = resistances.record(&mut sim, stop)?;
    crate::sim::observe_run(&sim, 0)?;
    let (p, n) = target;
    let value = voltage_difference(&sim.x, (p, n));
    let mut objective = vec![vec![0.; sim.x.len()]; tape.samples().len()];
    let last = objective.last_mut().unwrap();
    for (node, weight) in [(p, 1.), (n, -1.)] {
        if node != zams_solve::GROUND {
            last[node.0] += weight;
        }
    }
    let result = tape.mismatch_projected(
        &objective,
        &draws.parameters,
        &draws.columns,
        draws.correlation.as_deref(),
        workers,
    )?;
    Ok((value, Some(result)))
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
    let (output, result) = if let Some(mesh) = &draws.mesh {
        transient_measure(deck, bias.circuit, mesh, readout, Some(draws), workers)?
    } else if draws.parameters.is_empty() {
        (bias.operating_value(deck, readout.probe)?, None)
    } else {
        let c = bias.circuit;
        // A continued sweep already checked the selected branch in settle.
        // Otherwise the adjoint solves its own operating point.
        if bias.seed.solution.is_none() {
            deck.resistances(&c)?.check_implicit_dc(&c)?;
        }
        let result = c
            .dc_mismatch_projected(
                deck.resolve_pair(readout.probe, &c)?,
                &draws.parameters,
                &draws.columns,
                correlation,
                &Backend::Auto,
            )
            .map_err(crate::outcome::execution)?;
        (result.output, Some(result))
    };
    // Empty and fully paired projections bypass the solver's output check.
    if !output.is_finite() {
        return Err(crate::outcome::execution("non-finite mismatch output"));
    }
    if draws.paired.is_empty() {
        if let Some(r) = result {
            return scalar_rows(
                table,
                draws,
                output,
                r.variance,
                r.factors
                    .into_iter()
                    .map(|f| (f.sensitivity, f.contribution)),
            );
        }
        return scalar_rows(table, draws, output, 0., std::iter::repeat((0., 0.)));
    }
    let mut sensitivities = vec![0.; draws.labels.len()];
    if let Some(r) = result {
        for (s, factor) in sensitivities.iter_mut().zip(r.factors) {
            *s = factor.sensitivity;
        }
    }
    for (i, values) in &draws.paired {
        sensitivities[*i] = values
            .output
            .get(point)
            .ok_or("missing paired mismatch point")?
            .re;
    }
    let variance: f64 = components(&sensitivities, draws.lower.as_deref())
        .into_iter()
        .map(|s| s * s)
        .sum();
    if !variance.is_finite() {
        return Err(crate::outcome::execution("non-finite mismatch variance"));
    }
    // Correlated signed terms can individually exceed their finite sum.
    // Check every term before ranking or truncating the report.
    let mut factors = Vec::with_capacity(sensitivities.len());
    for (i, &s) in sensitivities.iter().enumerate() {
        let term = acmatch::contribution(&sensitivities, correlation, i);
        if !term.is_finite() {
            return Err(crate::outcome::execution(
                "non-finite mismatch contribution",
            ));
        }
        factors.push((s, term));
    }
    scalar_rows(table, draws, output, variance, factors.into_iter())
}

fn scalar_rows(
    table: &mut Table,
    draws: &Projection,
    nominal: f64,
    variance: f64,
    factors: impl Iterator<Item = (f64, f64)>,
) -> Result<()> {
    if let Some(bias) = &mut table.bias_gradient {
        bias.value = nominal;
        bias.sensitivities = factors.take(draws.labels.len()).map(|(s, _)| s).collect();
        // The adjoint shares the nominal solve. Only paired axes solve both sides.
        bias.solves = 1 + 2 * draws.paired.len();
        return Ok(());
    }
    if let Some(gradient) = &mut table.campaign_gradient {
        let signed: Vec<_> = factors.take(draws.labels.len()).map(|(s, _)| s).collect();
        *gradient = components(&signed, draws.lower.as_deref());
        return Ok(());
    }
    if let Some(rank) = &draws.rank {
        rank.emit(table, rank.rank(variance, factors.map(|(_, term)| term)));
        return Ok(());
    }
    let sigma = variance.sqrt();
    let rows = draws.labels.iter().zip(factors);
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
    let slots = center.osdi_slots();
    let mut sides = [(
        changes(&center, &deck(-2, -90)?, &slots, &[], "acmatch", Some(100.))?,
        changes(&center, &deck(0, 150)?, &slots, &[], "acmatch", Some(100.))?,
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

#[test]
fn bsim4_dcmatch_instance_axes_match_central_draw_replay() -> Result<()> {
    let lib = zams_cli::env_compat::osdi_dir(None)?.join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        return Ok(());
    }
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("mismatch.sp");
    let flags = Flags::from([("--osdi".into(), lib.to_string_lossy().into_owned())]);
    for (mos, sign) in [("nmos", 1.), ("pmos", -1.)] {
        for (axis, mean, width, direction) in [("delvto", 0., 0.01, 1.), ("mulu0", 1., 0.05, -sign)]
        {
            std::fs::write(
                &path,
                format!(
                    "BSIM4 mismatch\n.param draw=agauss({mean},{width},1)\n\
                 .model dut {mos} level=54 vth0={}\nVdd dd 0 {}\nVg g 0 {}\n\
                 Rload dd out 1k\nM1 out g 0 0 dut w=2u l=1u {axis}={{draw}}\n.end",
                    sign * 0.45,
                    sign * 1.5,
                    sign * 1.1
                ),
            )?;
            let (cards, _) = crate::deck::load_inputs(&path, &flags, false, Some("dcmatch"))?;
            let plan = DeckPlan::new(&cards, &flags, None)?;
            let cache = crate::deck::ModelCache::default();
            let elaborate = |side: &DrawLedger| plan.frozen_point(0, side, &cache);
            let ledger = DrawLedger::default();
            let mut deck = elaborate(&ledger)?;
            let discovery = DrawLedger::default();
            elaborate(&discovery)?;
            let sites = discovery.sites();
            let keys: BTreeSet<_> = sites.labels.keys().copied().collect();
            assert_eq!(keys.len(), 1);
            let key = *keys.first().unwrap();

            // Independently replay opposite standardized Monte Carlo draws,
            // rebuilding and solving the complete circuit on both sides.
            let solve = |z| -> Result<_> {
                let draw =
                    DrawLedger::full_replay(BTreeMap::from([(key, z)]), BTreeMap::new(), &keys)?;
                let shifted = elaborate(&draw)?;
                draw.verify_replay()?;
                let c = shifted.circuit()?;
                assert_eq!(c.osdi_model_info(0).unwrap().name, "bsim4_ecl");
                Ok(c.dc(0., &Backend::Auto)?[c.node("out").unwrap().0])
            };
            let h = 0.01;
            let central = (solve(h)? - solve(-h)?) / (2. * h);
            assert!(central * direction > 1e-6, "{mos} {axis}: {central:e}");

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
            let column = table
                .columns
                .iter()
                .position(|k| k == "sensitivity")
                .unwrap();
            assert_eq!(table.rows.lines().count(), 1);
            let actual: f64 = table.rows.trim().split(',').nth(column).unwrap().parse()?;
            let relative = (actual / central - 1.).abs();
            eprintln!(
                "BSIM4 {mos} {axis}: dcmatch={actual:e} central={central:e} relative={relative:e}"
            );
            assert!(relative < 1e-6, "{mos} {axis}: {actual:e} vs {central:e}");
        }
    }
    Ok(())
}

#[test]
fn dae_ir_mixed_bias_tables_are_byte_identical_across_workers() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("mixed.sp");
    std::fs::write(
        &path,
        "Mixed DAE sensitivity
.options gmin=0
.param load=agauss(1000,10,1) drive=agauss(0.75,0.01,1)
Vdd supply 0 0.6
Vg gate 0 DC {drive} AC 1 32
L1 supply rail 1u
R1 rail out {load}
C1 out 0 1p
D1 out 0 dd
.model dd D(IS=1e-14 CJO=2p VJ=0.8 M=0.4)
M1 out gate 0 0 nch w=2u l=1u
.model nch NMOS(level=1 vto=0.4 kp=100u lambda=0.02)
.ac lin 9 10k 1g
.sens V(out) AC LIN 9 10k 1g
.end",
    )?;
    let flags = Flags::new();
    for command in ["dcmatch", "acmatch", "sens"] {
        let (cards, _) = crate::deck::load_inputs(&path, &flags, false, Some(command))?;
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let cache = crate::deck::ModelCache::default();
        let elaborate = |side: &DrawLedger| plan.frozen_point(0, side, &cache);
        let render = |workers| -> Result<_> {
            let ledger = DrawLedger::default();
            let mut deck = elaborate(&ledger)?;
            let mut table = Table::default();
            if command == "sens" {
                sens::run(&mut deck, &flags, &mut table, workers)?;
            } else {
                run(
                    &mut deck,
                    ledger,
                    Readout {
                        command,
                        probe: "v(out)",
                        flags: &flags,
                    },
                    &mut table,
                    workers,
                    elaborate,
                )?;
            }
            Ok((table.columns, table.rows))
        };
        let reference = render(1)?;
        let (label, field) = match command {
            "sens" => ("vg.dc", "derivative_real"),
            "acmatch" => ("drive", "sensitivity_real"),
            _ => ("drive", "sensitivity"),
        };
        let col = reference.0.iter().position(|k| k == field).unwrap();
        let mut count = 0;
        for row in reference.1.lines().filter(|row| row.contains(label)) {
            let d: f64 = row.split(',').nth(col).unwrap().parse()?;
            assert!(d.is_finite() && d != 0., "{row}");
            count += 1;
        }
        assert_eq!(count, if command == "dcmatch" { 1 } else { 9 });
        for workers in [4, 8] {
            assert_eq!(
                render(workers)?,
                reference,
                "{command} at {workers} workers"
            );
        }
    }
    Ok(())
}
