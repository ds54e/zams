use super::*;
use crate::deck::{dc_source_value, first_numeric, voltage_terminals, LoadedDeck};
use zams_solve::aging_adjoint::{aging_adjoint, AgingLaw, Analysis, Block, Device, Parameter};
use zams_solve::{Node, Source, SpiceElement, GROUND};

pub(super) const HELP: &str =
    "Usage: zams aging --netlist FILE --aging LAW --thermal-history FILE [OPTIONS]
       zams aging --sens --netlist FILE [OPTIONS] [--json]
Without --sens, use the transient aging options of zams sim --soa.
With --sens, age all MOS1 devices at one DC bias. Use linear R/C and DC V/I.
  --probe 'v(out)'            Fresh and aged output voltage (default shown)
  --device NAME               Report stress derivatives for this MOS1 (default first)
  --lifetime S                Positive seconds (default 315576000, ten years)
  --temp C --set NAME=VALUE   Override deck temperature or a SPICE parameter
  --param NAME,...            Select axes (repeatable, default all). Use M.w, M.l,
                              M.m, M.vto, M.kp, V.dc, I.dc, R, C, temperature_k,
                              lifetime_s with flattened element names.
  --metric NAME               Rank delta_metric (aged minus fresh, default), fresh,
                              aged, delta_vth (BTI) or delta_kp_over_kp (HCI)
  --threads auto|N            Workers for device derivatives (1..256, default 1)
Illustrative law defaults use SI units and activation energy in eV.
  --a-bti 0.045 --ea-ev 0.13 --gamma 2.3 --n 0.21
  --a-hci 1 --vds-min 0.27 --beta 2.1 --n-hci 0.21
Set either prefactor to zero to isolate a mechanism. Use calibrated coefficients
for your devices. See docs/reliability.md for equations. Rank by |p dmetric/dp|.
Normalized is p dmetric/dp / metric, null at zero.";

pub(super) const OPTIONS: &[&str] = &[
    "--device",
    "--probe",
    "--lifetime",
    "--a-bti",
    "--ea-ev",
    "--gamma",
    "--n",
    "--a-hci",
    "--vds-min",
    "--beta",
    "--n-hci",
];
const METRICS: [&str; 5] = [
    "delta_metric",
    "fresh",
    "aged",
    "delta_vth",
    "delta_kp_over_kp",
];

// Reuse the SPICE builder for model defaults, geometry, polarity, multiplier
// and instance shifts. Bind at TNOM so the adjoint scales each card once.
fn block(deck: &mut LoadedDeck, probe: &str) -> Result<(Block, Node)> {
    deck.reject_global_shunts("aging --sens")?;
    if !deck.extra.is_empty()
        || !deck.typed.is_empty()
        || !deck.rf.ports.is_empty()
        || !deck.rf.lines.is_empty()
        || !deck.nports.is_empty()
        || !deck.osdi_libraries.is_empty()
        || !deck.nodeset.is_empty()
        || deck.dc.is_some()
        || deck.dc_list.is_some()
    {
        return Err(
            "aging --sens requires a single MOS1 bias without extra devices, sweeps or nodesets"
                .into(),
        );
    }
    let default = scalar(&deck.options, "tnom", 27.)?;
    let mut nominal = None;
    for e in deck.elements().iter().filter(|e| e.kind == 'm') {
        let model = e
            .args
            .first()
            .and_then(|k| deck.models.get(k))
            .filter(|m| m.is_mos1())
            .ok_or_else(|| format!("{} requires a MOS1 model", e.name))?;
        let temp = first_numeric(model, "tnom").unwrap_or(default);
        if nominal.replace(temp).is_some_and(|prev| prev != temp)
            || e.args
                .iter()
                .skip(1)
                .step_by(2)
                .any(|s| matches!(s.as_str(), "temp" | "dtemp"))
        {
            return Err("aging --sens requires a common TNOM and uniform temperature".into());
        }
    }
    let nominal = nominal.ok_or("aging --sens requires at least one MOS1")?;
    deck.options.insert("temp".into(), nominal.to_string());
    let circuit = deck.circuit()?;
    // The circuit also numbers branch currents. Compact only physical
    // voltage nodes for Block and keep the original device indices.
    let mut nodes = BTreeMap::new();
    let mut local = |pin: Node| {
        if pin == GROUND {
            return GROUND;
        }
        let next = Node(nodes.len());
        *nodes.entry(pin).or_insert(next)
    };
    let mut devices = Vec::new();
    for e in deck.elements() {
        let unsupported = || format!("unsupported aging device or parameters for {}", e.name);
        let pin = |i: usize| circuit.node(&e.nodes[i]).ok_or_else(unsupported);
        let device = match e.kind {
            'm' => {
                let mut m = circuit
                    .mos1_instance(&e.name)
                    .ok_or_else(unsupported)?
                    .clone();
                if m.terminals != [pin(0)?, pin(1)?, pin(2)?, pin(3)?] {
                    return Err(format!("{} has unsupported MOS1 series resistance", e.name).into());
                }
                m.terminals = m.terminals.map(&mut local);
                Device::Mos1(Box::new(m))
            }
            'r' | 'c' if !e.args.is_empty() && !deck.models.contains_key(&e.args[0]) => {
                // DTEMP is retained for resistor noise. Its effect on the
                // resistance has already been applied during elaboration.
                let copies = match e.args.as_slice() {
                    [_] => 1.,
                    [_, t, _] if e.kind == 'r' && t == "dtemp" => 1.,
                    [_, t, _, m, n] if e.kind == 'r' && t == "dtemp" && m == "m" => {
                        number(&e.name, n)?
                    }
                    _ => return Err(unsupported().into()),
                };
                let value = number(&e.name, &e.args[0])? / copies;
                let (p, n) = (local(pin(0)?), local(pin(1)?));
                if e.kind == 'r' {
                    Device::Resistor(p, n, value)
                } else {
                    Device::Capacitor(p, n, value)
                }
            }
            'v' | 'i' if e.multiplier == 1. => {
                let bias = dc_source_value(&e.args)
                    .ok_or_else(|| format!("aging --sens requires a DC bias for {}", e.name))?;
                let (p, n) = (local(pin(0)?), local(pin(1)?));
                if e.kind == 'v' {
                    Device::Voltage(p, n, Source::Dc(bias))
                } else {
                    Device::Current(p, n, Source::Dc(bias))
                }
            }
            _ => return Err(unsupported().into()),
        };
        devices.push(device);
    }
    let (name, reference) = voltage_terminals(probe)?;
    if reference.is_some() {
        return Err("aging --sens requires a single-ended voltage probe".into());
    }
    let output = circuit
        .probe_node(deck.node_name(name)?)
        .and_then(|node| nodes.get(&node))
        .copied()
        .ok_or_else(|| format!("unknown aging output node {name}"))?;
    Ok((
        Block {
            nodes: nodes.len(),
            devices,
        },
        output,
    ))
}

fn parameter(axis: Parameter, elements: &[SpiceElement]) -> String {
    use Parameter::*;
    let name = |i: usize, suffix: &str| format!("{}{}", elements[i].name, suffix);
    match axis {
        Width(i) => name(i, ".w"),
        Length(i) => name(i, ".l"),
        Multiplier(i) => name(i, ".m"),
        Vto(i) => name(i, ".vto"),
        Kp(i) => name(i, ".kp"),
        Resistance(i) | Capacitance(i) => name(i, ""),
        SourceLevel(i, _) => name(i, ".dc"),
        TemperatureK => "temperature_k".into(),
        LifetimeS => "lifetime_s".into(),
    }
}

pub(super) fn run(path: &Path, flags: &Flags, params: Vec<String>, workers: usize) -> Result<()> {
    let selected = metric(flags, &METRICS)?;
    let probe = flags.get("--probe").map_or("v(out)", String::as_str);
    let mut deck = load(path, flags, None)?;
    crate::sim::noise::reject_unsupported(&deck, "aging --sens")?;
    let law = AgingLaw {
        temperature_k: scalar(&deck.options, "temp", 27.)? + 273.15,
        lifetime_s: scalar(flags, "--lifetime", 315_576_000.)?,
        a_bti: scalar(flags, "--a-bti", 0.045)?,
        ea_ev: scalar(flags, "--ea-ev", 0.13)?,
        gamma: scalar(flags, "--gamma", 2.3)?,
        n: scalar(flags, "--n", 0.21)?,
        a_hci: scalar(flags, "--a-hci", 1.)?,
        vds_min: scalar(flags, "--vds-min", 0.27)?,
        beta: scalar(flags, "--beta", 2.1)?,
        n_hci: scalar(flags, "--n-hci", 0.21)?,
    };
    let (block, output) = block(&mut deck, probe)?;
    let elements = deck.elements();
    let selected_device = flags
        .get("--device")
        .map(|name| deck.element_name(name))
        .transpose()?;
    let device = elements
        .iter()
        .position(|e| {
            e.kind == 'm' && selected_device.is_none_or(|name| e.name.eq_ignore_ascii_case(name))
        })
        .ok_or("unknown MOS1 for --device")?;
    let result = aging_adjoint(
        &block,
        &law,
        Analysis::DcWithStress { output, device },
        workers,
    )?;
    // The block differentiates the already folded passive values. Pull
    // their temperature dependence back through all five objectives,
    // including the fresh-bias feedback in the aged and stress gradients.
    let mut thermal = [0.; 5];
    let mut rows = Vec::new();
    for g in result.gradients {
        let parameter = parameter(g.parameter, elements);
        let d = g.derivative;
        let s = g.stress.ok_or("missing device stress gradient")?;
        let mut derivatives = [d.shift, d.fresh, d.eol, s.delta_vth, s.delta_kp_over_kp];
        let mut nominal = g.nominal;
        if matches!(
            g.parameter,
            Parameter::Resistance(_) | Parameter::Capacitance(_)
        ) {
            if let Some(tc) = deck.rf.passive_tc.get(&parameter) {
                for (total, slope) in thermal.iter_mut().zip(derivatives) {
                    *total += slope * (nominal * tc);
                }
            }
            if let Some(&(card, scale)) = deck
                .rf
                .resistor_nominals
                .get(&parameter)
                .or_else(|| deck.sensitivity_nominals.get(&parameter))
            {
                nominal = card;
                derivatives = derivatives.map(|d| d * scale);
            }
        }
        rows.push(Row {
            parameter,
            nominal,
            derivatives,
        });
    }
    let temperature = rows
        .iter_mut()
        .find(|r| r.parameter == "temperature_k")
        .ok_or("missing aging temperature axis")?;
    for (slope, passive) in temperature.derivatives.iter_mut().zip(thermal) {
        *slope += passive;
    }
    if !params.is_empty() {
        let mut by_name: BTreeMap<_, _> = rows
            .into_iter()
            .map(|r| (r.parameter.to_ascii_lowercase(), r))
            .collect();
        rows = params
            .iter()
            .map(|name| {
                by_name
                    .remove(name)
                    .ok_or_else(|| format!("unknown aging parameter {name}").into())
            })
            .collect::<Result<_>>()?;
    }
    let m = result.metrics;
    let d = result
        .degradation
        .iter()
        .find(|d| d.device == device)
        .ok_or("missing aging device")?;
    let name = &elements[device].name;
    if outcome::json() {
        outcome::field("probe", quoted(probe));
        outcome::field("device", quoted(name));
        outcome::field("temperature_k", law.temperature_k.to_string());
        outcome::field("lifetime_s", law.lifetime_s.to_string());
        let devices = result.degradation.iter().map(|v| format!(
            r#"{{"device":{},"delta_vth":{},"delta_kp_over_kp":{},"vto_aged":{},"kp_aged":{}}}"#,
            quoted(&elements[v.device].name), v.delta_vth, v.delta_kp_over_kp, v.vto_aged, v.kp_aged
        )).collect::<Vec<_>>().join(",");
        outcome::field("degradation", format!("[{devices}]"));
    } else {
        writeln!(
            outcome::stdout(),
            "{probe} (V)  {name}  lifetime={:e} s  temperature={} K",
            law.lifetime_s,
            law.temperature_k
        )?;
    }
    report(
        METRICS,
        [m.shift, m.fresh, m.eol, d.delta_vth, d.delta_kp_over_kp],
        selected,
        rows,
    )
}
