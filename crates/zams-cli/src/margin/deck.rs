//! Serialize the solver's elaborated primitives. A mismatch coordinate belongs
//! to one physical instance, even when many instances share a subcircuit card.
use super::{AxisRequest, Settings};
use crate::{spice_spelling, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    sync::Arc,
};
use zams_osdi::{abi, OsdiError, OsdiLibrary, ParamScope};
use zams_solve::{adjoint::ScopedParam, ModelCard, SpiceDeck, SpiceElement};

pub(crate) struct Axis {
    pub spec: ScopedParam,
    pub sigma: f64,
    nominal: f64,
}

pub(crate) struct WitnessDeck {
    // Each gap in these fragments is one signed physical parameter shift.
    fragments: Vec<String>,
    pub analysis: String,
    pub axes: Vec<Axis>,
}

#[derive(Default)]
struct Writer {
    text: String,
    fragments: Vec<String>,
    axes: Vec<Axis>,
}

impl Writer {
    fn switch_model(&mut self, name: &str, deck: &SpiceDeck, e: &SpiceElement) -> Result<()> {
        // SPICE switch instances have no M parameter. Resolve defaults and
        // parallel resistances per instance without changing the shared model.
        let card = deck.switch_model(e)?;
        write!(self.text, ".model {name} sw(")?;
        for (i, (key, value)) in card.numeric.iter().enumerate() {
            if i != 0 {
                self.text.push(' ');
            }
            write!(self.text, "{key}={value:e}")?;
        }
        writeln!(self.text, ")")?;
        Ok(())
    }

    fn bare_diode(&mut self, e: &SpiceElement) -> Result<()> {
        for arg in &e.args {
            write!(self.text, " {arg}")?;
        }
        // A folded multiplier is already reflected in IS and leaves this at unity.
        if e.multiplier != 1. {
            write!(self.text, " m={}", e.multiplier)?;
        }
        Ok(())
    }

    fn model(&mut self, name: &str, card: &ModelCard, shifts: Vec<Axis>) -> Result<()> {
        // The same level-54 card selects native BSIM4 in ngspice and ECL in zams.
        let ecl = card.model_type == "bsim4_ecl";
        if ecl {
            let pmos = card.numeric.iter().any(|(k, v)| k == "type" && *v < 0.);
            let kind = if pmos { "pmos" } else { "nmos" };
            writeln!(self.text, ".model {name} {kind} level=54")?;
        } else {
            writeln!(self.text, ".model {name} {}", card.model_type)?;
        }
        for (key, value) in &card.numeric {
            if ecl && matches!(key.as_str(), "type" | "level") {
                continue;
            }
            if !shifts.iter().any(|axis| axis.spec.name == *key) {
                writeln!(self.text, "+ {key}={value:e}")?;
            }
        }
        for (key, value) in &card.strings {
            writeln!(self.text, "+ {key}=\"{value}\"")?;
        }
        for axis in shifts {
            self.text.push_str("+ ");
            self.shift(axis)?;
            self.text.push('\n');
        }
        Ok(())
    }

    fn shift(&mut self, axis: Axis) -> Result<()> {
        write!(
            self.text,
            "{}={{{}+margin_scale*(",
            axis.spec.name, axis.nominal
        )?;
        self.fragments.push(std::mem::take(&mut self.text));
        self.text.push_str(")}");
        self.axes.push(axis);
        Ok(())
    }
}

fn device_shifts(
    deck: &SpiceDeck,
    e: &SpiceElement,
    libs: &[Arc<OsdiLibrary>],
    instance: usize,
    requests: &[AxisRequest],
    matched: &mut [bool],
) -> Result<Vec<Axis>> {
    // Local terminal IDs preserve ground and ties without building the full circuit.
    let pins = e
        .nodes
        .iter()
        .map(|name| {
            if name == "0" {
                Ok(abi::GROUND)
            } else {
                Ok(u32::try_from(
                    e.nodes.iter().position(|n| n == name).unwrap(),
                )?)
            }
        })
        .collect::<Result<Vec<_>>>()?;
    let mut arena = crate::native::configured_arena(deck, e, libs, &pins)?;
    let mut shifts = vec![];
    for (request, matched) in requests.iter().zip(matched) {
        match arena.get_real_param(request.scope, &request.name) {
            Ok(nominal) if nominal.is_finite() => {
                // Scale the central difference in native units, including tiny currents such as IS.
                let step = request
                    .fixed_step
                    .unwrap_or(nominal.abs().max(request.sigma) * f64::EPSILON.cbrt());
                shifts.push(Axis {
                    spec: ScopedParam {
                        instance,
                        scope: request.scope,
                        name: request.name.clone(),
                        step,
                    },
                    sigma: request.sigma,
                    nominal,
                });
                *matched = true;
            }
            Ok(_) => {
                return Err(format!("non-finite nominal {} on {}", request.name, e.name).into())
            }
            // Mixed-model circuits can contain devices without this scalar in this scope.
            Err(OsdiError::UnknownParam(_) | OsdiError::UnsupportedFeature(_)) => (),
            Err(err) => return Err(err.into()),
        }
    }
    if shifts.len() > 1 {
        // Two spellings of one descriptor slot cannot be independent axes.
        // Label only the requested slots on a disposable, unconfigured builder.
        let mut labels = crate::native::instance(libs, &deck.models[&e.args[0]].model_type)?;
        for (i, axis) in shifts.iter().enumerate() {
            labels.set_real_param(axis.spec.scope, &axis.spec.name, i as f64)?;
        }
        for (i, axis) in shifts.iter().enumerate() {
            if labels.get_real_param(axis.spec.scope, &axis.spec.name)? != i as f64 {
                return Err(format!(
                    "duplicate --axis for the native parameter {}",
                    axis.spec.name
                )
                .into());
            }
        }
    }
    Ok(shifts)
}

impl WitnessDeck {
    pub fn new(deck: &SpiceDeck, settings: &Settings) -> Result<Self> {
        Self::scaled(deck, settings, 1.)
    }

    pub fn scaled(deck: &SpiceDeck, settings: &Settings, cap_scale: f64) -> Result<Self> {
        crate::sim::noise::reject_unsupported(deck, "margin witness")?;
        let (step, stop) = deck.tran.ok_or("margin requires a transient deck")?;
        if settings.strobe > stop {
            return Err("--strobe exceeds the deck transient stop".into());
        }
        let max_step = deck.transient_config()?.max_step;
        let mut w = Writer::default();
        for (key, val) in &deck.options {
            if val == "true" {
                writeln!(w.text, ".option {key}")?;
            } else {
                writeln!(w.text, ".option {key}={val}")?;
            }
        }
        let mut model_names = BTreeSet::new();
        for (name, model) in &deck.models {
            let flat = spice_spelling(name);
            if !model_names.insert(flat.clone()) {
                return Err(format!("ambiguous flattened model {flat}").into());
            }
            w.model(&flat, model, vec![])?;
        }
        for (node, val) in &deck.ic {
            let canonical = crate::probe_name(deck, node)?;
            writeln!(w.text, ".ic v({})={val:e}", spice_spelling(canonical))?;
        }
        // As in the simulator, the deck's pre_osdi paths name trusted native code.
        let libs = deck
            .libraries
            .iter()
            .map(|p| unsafe { OsdiLibrary::load(p) }.map_err(|e| crate::native::load_error(p, e)))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let mismatch = &settings.mismatch;
        let mut matched = vec![false; mismatch.requests.len()];
        let mut instance = 0;
        let mut private_id = 0;
        let mut private_model = || loop {
            let candidate = format!("margin_model_{private_id}");
            private_id += 1;
            if !model_names.contains(&candidate) {
                break candidate;
            }
        };
        // A flattened terminal is one SPICE identifier. Decode each path
        // component once, without shorting distinct paths that print alike.
        let mut terminals = BTreeMap::new();
        let mut devices = BTreeSet::new();
        for e in deck.elements() {
            let mut nodes = Vec::with_capacity(e.nodes.len());
            for node in &e.nodes {
                let flat = spice_spelling(node);
                let original = *terminals.entry(flat.clone()).or_insert(node);
                if original != node {
                    return Err(
                        format!("ambiguous flattened terminals {original} and {node}").into(),
                    );
                }
                nodes.push(flat);
            }
            let nodes = nodes.join(" ");
            let device = spice_spelling(&e.name);
            if !devices.insert(device.clone()) {
                return Err(format!("ambiguous flattened device {device}").into());
            }
            if matches!(e.kind, 'n' | 'm') {
                let (model, params) = e.args.split_first().ok_or("missing OSDI model")?;
                let card = deck
                    .models
                    .get(model)
                    .ok_or_else(|| format!("unknown OSDI model {model}"))?;
                let shifts = if mismatch.psp_only && !card.model_type.starts_with("psp103") {
                    vec![]
                } else {
                    device_shifts(deck, e, &libs, instance, &mismatch.requests, &mut matched)
                        .map_err(|err| format!("{} ({model}): {err}", e.name))?
                };
                let (model_shifts, instance_shifts): (Vec<_>, Vec<_>) = shifts
                    .into_iter()
                    .partition(|axis| axis.spec.scope == ParamScope::Model);
                let name = if model_shifts.is_empty() {
                    spice_spelling(model)
                } else {
                    let private = private_model();
                    w.model(&private, card, model_shifts)?;
                    private
                };
                let prefix = if card.model_type == "bsim4_ecl" {
                    'm'
                } else {
                    'n'
                };
                write!(w.text, "{prefix}.{device} {nodes} {name}")?;
                for [key, val] in params.as_chunks::<2>().0 {
                    if !instance_shifts.iter().any(|axis| axis.spec.name == *key) {
                        write!(w.text, " {key}={val}")?;
                    }
                }
                for axis in instance_shifts {
                    w.text.push(' ');
                    w.shift(axis)?;
                }
                instance += 1;
            } else if e.kind == 's' {
                let name = private_model();
                w.switch_model(&name, deck, e)?;
                write!(w.text, "s.{device} {nodes} {name}")?;
            } else {
                write!(w.text, "{}.{device} {nodes}", e.kind)?;
                match (e.kind, e.args.as_slice()) {
                    ('v' | 'i', [wave, offset, amplitude, rest @ ..]) if wave == "sin" => {
                        // ngspice defaults a zero or omitted frequency to 1/TSTOP.
                        // The witness ends at the strobe, earlier than the original deck.
                        let frequency = match rest.first() {
                            Some(f) if crate::expr::scalar(f)? != 0. => f.to_owned(),
                            _ => format!("{:e}", stop.recip()),
                        };
                        write!(w.text, " sin({offset} {amplitude} {frequency}")?;
                        for param in rest.iter().skip(1) {
                            write!(w.text, " {param}")?;
                        }
                        w.text.push(')');
                    }
                    ('v' | 'i', [wave, rest @ ..]) if matches!(wave.as_str(), "pwl" | "pulse") => {
                        write!(w.text, " {wave}({})", rest.join(" "))?
                    }
                    ('c' | 'd', [model, params @ ..]) if deck.models.contains_key(model) => {
                        let kind = if e.kind == 'c' { "capacitor" } else { "diode" };
                        write!(w.text, " {}", spice_spelling(model))?;
                        let (pairs, rest) = params.as_chunks::<2>();
                        if !rest.is_empty() {
                            return Err(format!("incomplete {kind} parameter on {}", e.name).into());
                        }
                        let mut seen = BTreeSet::new();
                        for [key, value] in pairs {
                            // Validate before omitting OFF=0, which would
                            // otherwise hide duplicate flags on replay.
                            if !seen.insert(key) {
                                return Err(format!(
                                    "duplicate {kind} parameter {key} on {}",
                                    e.name
                                )
                                .into());
                            }
                            // The solver normalizes bare OFF to a numeric pair.
                            // ngspice accepts it only as a flag.
                            if e.kind == 'd' && key == "off" {
                                match crate::expr::scalar(value)? {
                                    0. => (),
                                    1. => w.text.push_str(" off"),
                                    _ => return Err("diode OFF must be zero or one".into()),
                                }
                            } else {
                                write!(w.text, " {key}={value}")?;
                            }
                        }
                    }
                    ('c', [value]) if cap_scale != 1. => {
                        write!(w.text, " {:e}", crate::expr::scalar(value)? * cap_scale)?
                    }
                    ('d', [] | [_, _]) => w.bare_diode(e)?,
                    ('r' | 'c' | 'l' | 'v' | 'i', _) => write!(w.text, " {}", e.args.join(" "))?,
                    _ => {
                        return Err(
                            format!("cannot export {} as a standalone SPICE card", e.name).into(),
                        )
                    }
                }
            }
            w.text.push('\n');
        }
        for (r, found) in mismatch.requests.iter().zip(matched) {
            if !found {
                return Err(format!(
                    "no matching scalar real {:?} parameter {} in the OSDI devices",
                    r.scope, r.name
                )
                .into());
            }
        }
        w.text.push_str(".control\n");
        for lib in &deck.libraries {
            writeln!(
                w.text,
                "pre_osdi {}",
                crate::ngspice_path(&lib.canonicalize()?)
            )?;
        }
        w.fragments.push(w.text);
        let mut text = String::new();
        let at = settings.strobe;
        let voltage = |node: &str| {
            if node == "0" {
                "0".into()
            } else {
                format!("v({node})")
            }
        };
        writeln!(text, "set numdgt=17\ntran {step:e} {at:e} 0 {max_step:e}")?;
        writeln!(
            text,
            "if abs(time[length(time)-1] - {at:e}) <= {:e}",
            at * 1e-12
        )?;
        writeln!(
            text,
            "let margin_diff = {} - {}",
            voltage(&settings.p),
            voltage(&settings.n)
        )?;
        writeln!(
            text,
            "let margin_sample = margin_diff[length(time)-1] - ({:e})",
            settings.threshold
        )?;
        text.push_str("print margin_sample\nend\nquit\n.endc\n.end\n");
        Ok(Self {
            fragments: w.fragments,
            axes: w.axes,
            analysis: text,
        })
    }

    pub fn render(&self, z: &[f64], scale: f64) -> String {
        assert_eq!(z.len(), self.axes.len());
        let mut out = format!("* zams margin WitnessDeck\n.param margin_scale={scale}\n");
        out.push_str(&self.fragments[0]);
        for ((axis, &zi), tail) in self.axes.iter().zip(z).zip(&self.fragments[1..]) {
            write!(out, "{:e}", zi * axis.sigma).unwrap();
            out.push_str(tail);
        }
        out.push_str(&self.analysis);
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn switch_writes_nonunit_multiplier_after_model() -> Result<()> {
        let deck = zams_solve::parse_spice_str(
            "inline\nS1 p 0 g 0 ron=5 vt=1 vh=0.5\n.option gmin=1u\n.end",
            None,
        )?;
        for (m, ron, roff) in [(1., 5., 1e6), (2.5, 2., 4e5)] {
            let mut switch = deck.elements()[0].clone();
            switch.multiplier = m;
            let mut writer = Writer::default();
            writer.switch_model("gate", &deck, &switch)?;
            assert_eq!(
                writer.text,
                format!(".model gate sw(ron={ron:e} roff={roff:e} vt=1e0 vh=5e-1)\n")
            );
        }
        Ok(())
    }

    #[test]
    fn bare_diode_writes_separate_multiplier_after_positional_fields() -> Result<()> {
        let deck = zams_solve::parse_spice_str("bare\nD1 p 0\nD2 p 0 1e-13 .03\n.end", None)?;
        for e in deck.elements() {
            let mut diode = e.clone();
            diode.multiplier = 3.5;
            let mut writer = Writer::default();
            writer.bare_diode(&diode)?;
            let mut fields = writer.text.split_whitespace().collect::<Vec<_>>();
            assert_eq!(fields.pop(), Some("m=3.5"));
            assert_eq!(fields, e.args);
        }
        Ok(())
    }
}
