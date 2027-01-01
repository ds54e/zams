//! Recover independent source densities on the transient orbit. Native noise
//! probes have private arenas so evaluating a density cannot move the orbit.
use super::{node, scalar, Circuit, Extra, LoadedDeck, Node, Result, GROUND};
use crate::deck::{Contributor, TypedNoise};
use std::collections::BTreeMap;
use std::io::Write as _;
use zams_osdi::OsdiArena;
use zams_solve::{
    api::AmsError,
    floquet::{NoiseSource, NoiseSpectrum},
    voltage, DeviceEval, TabulatedPassive,
};

pub(crate) fn flicker(
    deck: &LoadedDeck,
    flags: &BTreeMap<String, String>,
    analysis: &str,
    autonomous_hb: bool,
) -> Result<bool> {
    let cli = flags.contains_key("--flicker");
    let card = deck.rf.hb_readouts.get(analysis);
    if cli && card.is_some_and(|c| c.flicker == Some(false)) {
        return Err(format!("--flicker conflicts with {analysis} flicker=no").into());
    }
    if analysis == "pnoise"
        && card.is_some_and(|c| c.source.is_some() || c.reference.is_some() || c.limit.is_some())
    {
        return Err("shooting PNoise does not support input references or sideband limits".into());
    }
    let enabled = cli || card.is_some_and(|c| c.flicker == Some(true));
    if enabled {
        validate_models(deck)?;
        if !autonomous_hb
            && flags
                .get("--top-k")
                .map_or(Ok(0), |k| crate::integer::<usize>(k))?
                != 0
        {
            return Err("flicker PNoise supports totals only (--top-k 0)".into());
        }
    } else if flags.contains_key("--autonomous") {
        validate_white_models(deck)?;
    } else {
        validate_models(deck)?;
    }
    Ok(enabled)
}

pub(crate) fn use_model_noise(c: &Circuit, flicker: bool) -> bool {
    if flicker {
        return true;
    }
    if c.has_model_flicker() {
        let _ = writeln!(std::io::stderr(), "warning: white-only periodic noise excludes model 1/f flicker. Use --flicker or flicker=yes to include it.");
        return true;
    }
    false
}

fn invalid(msg: impl Into<String>) -> AmsError {
    AmsError::ProtocolViolation(msg.into())
}
fn option(deck: &LoadedDeck, key: &str, default: f64) -> Result<f64> {
    deck.options.get(key).map_or(Ok(default), |s| scalar(s))
}

// Check the configured instances before startup so a failed Newton solve
// cannot mask a flicker source.
pub(crate) fn validate_hb(deck: &LoadedDeck, circuit: &Circuit) -> Result<()> {
    validate_white_models(deck)?;
    validate_native(deck, circuit, false)
}

pub(crate) fn validate_native(deck: &LoadedDeck, circuit: &Circuit, transient: bool) -> Result<()> {
    for (instance, _, e) in deck.osdi_assembly() {
        let mut arena = circuit.osdi_probe_arena(instance.index())?;
        let capability = arena.noise_capability();
        if capability == zams_osdi::NoiseCapability::WhiteOnly {
            continue;
        }
        arena.require_white_noise_declarations().map_err(|err| {
            let analysis = if transient {
                "transient noise"
            } else {
                "autonomous HB PNoise"
            };
            let hint = if !transient && capability == zams_osdi::NoiseCapability::Colored {
                ". Use --flicker to include flicker noise"
            } else {
                ""
            };
            format!("{}: {analysis} requires white noise: {err}{hint}", e.name)
        })?;
    }
    Ok(())
}

fn sample_native(
    arena: &mut OsdiArena,
    t: f64,
    x: &[f64],
    sources: &mut Vec<NoiseSource>,
) -> zams_solve::Result<()> {
    // The recipe preserves terminal ties and internal MNA rows, so both
    // the local bias and source injections use the orbit's coordinates.
    let bias = arena
        .scatter()
        .local_to_external
        .iter()
        .map(|&row| x[row as usize])
        .collect::<Vec<_>>();
    let sample = arena.white_noise(&bias, t).map_err(|e| {
        invalid(format!(
            "PNoise requires typed white sources (non-white 1/f unsupported): {e}"
        ))
    })?;
    if sample.has_nonzero_colored {
        return Err(invalid(
            "OSDI model contains non-white noise; periodic 1/f noise is unsupported",
        ));
    }
    for src in sample.sources {
        sources.push(NoiseSource {
            rows: src
                .rows
                .into_iter()
                .map(|(row, gain)| (Node(row as usize), gain))
                .collect(),
            spectrum: NoiseSpectrum::White(src.density),
        });
    }
    Ok(())
}

enum Law {
    Resistor(Node, Node, f64),
    BehavioralResistor(crate::devices::resistance::BoundResistance),
    Device(Box<dyn DeviceEval>),
    Typed(TypedNoise),
    JunctionTransistor(usize),
    Diode(usize),
    Native(Box<OsdiArena>),
}

pub(crate) struct Device {
    pub(crate) name: String,
    law: Law,
}

// Validate source types even for totals-only runs, without opening native
// libraries or setting up private attribution arenas.
pub(crate) fn validate_models(deck: &LoadedDeck) -> Result<()> {
    let builtin = deck
        .elements()
        .iter()
        .find(|e| matches!(e.kind, 'm' | 'n') && !crate::deck::osdi_instance(deck, e))
        .map(|e| {
            (
                &e.name,
                e.location.as_ref(),
                deck.models[&e.args[0]].is_mos1(),
            )
        })
        .or_else(|| {
            deck.extra.iter().find_map(|(e, location)| match e {
                Extra::Mos1(_, _, name, _) => Some((name, location.as_ref(), true)),
                _ => None,
            })
        });
    if let Some((name, location, mos1)) = builtin {
        let reason = if mos1 {
            "built-in level-1 MOS (MOS1) does not support periodic or transient noise"
        } else {
            "BSIM4 noise requires bsim4_ecl.osdi"
        };
        return Err(crate::outcome::input(crate::front::located_at(
            location,
            format!("{}: {reason}", deck.display_name(name)),
        )));
    }
    Ok(())
}

pub(crate) fn validate_white_models(deck: &LoadedDeck) -> Result<()> {
    validate_models(deck)?;
    for e in deck.elements().iter().filter(|e| e.kind == 'r') {
        if let Some(model) = deck.rf.resistor_noise.get(&e.name).filter(|m| m.kf != 0.) {
            return Err(crate::front::located_at(
                e.location.as_ref(),
                format!(
                    "resistor model kf={:e} requires explicit flicker noise selection",
                    model.kf
                ),
            )
            .into());
        }
    }
    for (extra, location) in &deck.extra {
        if let Extra::Behavior {
            kind:
                crate::devices::BehaviorKind::Resistance {
                    noise: Some(model), ..
                },
            ..
        } = extra
        {
            if model.kf != 0. {
                return Err(crate::front::located_at(
                    location.as_ref(),
                    "behavioral resistor KF requires explicit flicker noise selection",
                )
                .into());
            }
        }
    }
    // Circuit::has_diode_flicker is solver-private. Both compact and foundry
    // diodes take KF from the first argument's model after deck expansion.
    for e in deck.elements().iter().filter(|e| e.kind == 'd') {
        if e.args
            .first()
            .and_then(|m| deck.models.get(m))
            .is_some_and(|m| m.numeric.iter().any(|(k, v)| k == "kf" && *v != 0.))
        {
            return Err(format!(
                "{}: non-white 1/f diode flicker noise (nonzero KF) requires explicit flicker selection",
                e.name
            )
            .into());
        }
    }
    Ok(())
}

fn load_ports(deck: &LoadedDeck, c: &Circuit, devices: &mut Vec<Device>) -> Result<()> {
    let stamped: BTreeMap<_, _> = c
        .rf_port_noise()
        .filter_map(|(name, stamp)| Some((name?, stamp)))
        .collect();
    for (i, port) in deck.rf.ports.iter().enumerate() {
        if deck.rf.external_load(i) {
            continue;
        }
        let (p, n, density) = if i < deck.rf.analyzed_ports().len() {
            // Use the assembled rows even when a drive has a private terminal.
            *stamped
                .get(port.name.as_str())
                .ok_or_else(|| format!("missing RF port noise stamp for {}", port.name))?
        } else {
            // Unselected terminations are stamped as ordinary DUT resistors.
            (
                node(c, &port.pins[0])?,
                node(c, &port.pins[1])?,
                4. * 1.380649e-23 * deck.rf.noise_kelvin(port) / port.z0,
            )
        };
        if density == 0. {
            continue;
        }
        devices.push(Device {
            name: port.name.clone(),
            law: Law::Resistor(p, n, density),
        });
    }
    Ok(())
}

pub(crate) fn load(
    deck: &LoadedDeck,
    c: &mut Circuit,
    typed: Option<TypedNoise>,
) -> Result<Vec<Device>> {
    let kelvin = option(deck, "temp", 27.)? + 273.15;
    let resistor_noise = |name: &str, r: f64| {
        if r <= 0. || deck.rf.resistor_noise.get(name).is_some_and(|m| !m.enabled) {
            return 0.;
        }
        let temperature = deck.rf.resistor_kelvin.get(name).copied().unwrap_or(kelvin);
        4. * 1.380649e-23 * temperature / r
    };
    let mut devices = Vec::new();
    if let Some(typed) = typed {
        devices.push(Device {
            name: typed.name.clone(),
            law: Law::Typed(typed),
        });
    }
    // Mixed SPICE R= expressions with no live probes are stamped separately
    // from both native deck elements and behavioral resistance laws.
    for (extra, _) in &deck.extra {
        if let Extra::Resistor(name, [p, n], resistance) = extra {
            devices.push(Device {
                name: deck.display_name(name).to_owned(),
                law: Law::Resistor(
                    node(c, p)?,
                    node(c, n)?,
                    resistor_noise(name, resistance.ohms()),
                ),
            });
        }
    }
    for law in deck.resistances(c)?.into_laws() {
        devices.push(Device {
            name: deck.display_name(&law.name).to_owned(),
            law: Law::BehavioralResistor(law),
        });
    }
    if let Some(rc) = &deck.parasitics {
        for (i, (p, n, r)) in rc.resistances().enumerate() {
            devices.push(Device {
                name: rc.resistor_label(i),
                law: Law::Resistor(node(c, p)?, node(c, n)?, 4. * 1.380649e-23 * kelvin / r),
            });
        }
    }
    load_ports(deck, c, &mut devices)?;
    let mut instance = 0;
    let mut diode_index = 0;
    let mut transistors = c
        .junction_transistor_indices()
        .collect::<Vec<_>>()
        .into_iter();
    let resistors: BTreeMap<_, _> = c
        .named_resistor_noise()
        .map(|(name, law)| (name.to_owned(), law))
        .collect();
    let mut switch_index = 0;
    for (_, e) in deck.assembly_order() {
        let resistor_pins = || -> Result<_> {
            let [p, n] = e.nodes.as_slice() else {
                return Err(format!("{}: expected two resistor terminals", e.name).into());
            };
            Ok([node(c, p)?, node(c, n)?])
        };
        let law = match (e.kind, e.args.as_slice()) {
            ('r', [table, v, t, r]) if table == "table" => {
                let parse = |s: &str| {
                    s.trim_matches(['(', ')'])
                        .split_whitespace()
                        .map(scalar)
                        .collect::<Result<Vec<_>>>()
                };
                Law::Device(Box::new(TabulatedPassive::resistor(
                    resistor_pins()?,
                    kelvin,
                    &parse(v)?,
                    &parse(t)?,
                    &parse(r)?,
                )?))
            }
            // Use the assembled stamp for local temperature, parallel
            // copies, active one-ports and series voltage-noise rows.
            ('r', _) => {
                let &(p, n, density) = resistors
                    .get(&e.name)
                    .ok_or_else(|| format!("missing resistor noise stamp for {}", e.name))?;
                Law::Resistor(p, n, density)
            }
            ('q' | 'j', _) => Law::JunctionTransistor(
                transistors
                    .next()
                    .ok_or_else(|| format!("missing transistor noise stamp for {}", e.name))?,
            ),
            ('s', _) => {
                // Periodic shooting admits fixed switch states. Match the
                // residual units of the solver's contact stamp in that state.
                let branch = c.branch(&e.name);
                let index = switch_index;
                switch_index += 1;
                switch_law(index, branch, 4. * 1.380649e-23 * kelvin, c)
            }
            ('d', _) => {
                let law = Law::Diode(diode_index);
                diode_index += 1;
                law
            }
            ('m' | 'n', _) => {
                let law = Law::Native(Box::new(c.osdi_probe_arena(instance)?));
                instance += 1;
                law
            }
            // Spectre decks retain linear controlled sources as native elements.
            // They transfer noise through the circuit without adding their own.
            ('e' | 'f' | 'g' | 'h', _) => continue,
            // Distributed-line noise is included by the HB solver's channel fold.
            ('c' | 'l' | 'v' | 'i' | 't' | 'o', _) => continue,
            _ => return Err(format!("missing periodic white noise model for {}", e.name).into()),
        };
        devices.push(Device {
            name: deck.display_name(&e.name).to_owned(),
            law,
        });
    }
    Ok(devices)
}

pub(crate) fn at(
    devices: &mut [Device],
    circuit: &Circuit,
    t: f64,
    x: &[f64],
) -> zams_solve::Result<Vec<NoiseSource>> {
    let mut sources = Vec::new();
    for device in devices {
        device.sample(circuit, t, x, &mut sources)?;
    }
    Ok(sources)
}

fn switch_law(index: usize, branch: Option<Node>, thermal: f64, c: &mut Circuit) -> Law {
    let sw = c.switch_mut(index);
    let source = if let Some(row) = branch {
        (
            row,
            GROUND,
            if sw.on {
                thermal * sw.ron.max(1e-12)
            } else {
                thermal / sw.roff
            },
        )
    } else {
        (sw.p, sw.n, thermal / if sw.on { sw.ron } else { sw.roff })
    };
    Law::Resistor(source.0, source.1, source.2)
}

impl Device {
    pub(crate) fn typed_contributor(&self, source: usize) -> Option<Contributor> {
        let Law::Typed(typed) = &self.law else {
            return None;
        };
        let id = format!("device[{}].source[{source}]", typed.index);
        typed.contributors.get(&id).cloned()
    }

    pub(crate) fn sample(
        &mut self,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        sources: &mut Vec<NoiseSource>,
    ) -> zams_solve::Result<()> {
        match &mut self.law {
            Law::Resistor(p, n, s) => {
                sources.push(NoiseSource::between(*p, *n, NoiseSpectrum::White(*s)))
            }
            Law::BehavioralResistor(law) => {
                let [p, n] = law.pins;
                sources.push(NoiseSource::between(
                    p,
                    n,
                    NoiseSpectrum::White(law.white_density(t, x)?),
                ));
            }
            Law::Device(device) => {
                let bias = device
                    .nodes()
                    .iter()
                    .map(|&n| voltage(x, n))
                    .collect::<Vec<_>>();
                for (p, n, psd) in device.white_noise_sources(&bias)? {
                    sources.push(NoiseSource::between(p, n, NoiseSpectrum::White(psd)));
                }
            }
            Law::Typed(typed) => {
                for (p, n, psd) in circuit.device_white_noise(typed.index, x)? {
                    sources.push(NoiseSource::between(p, n, NoiseSpectrum::White(psd)));
                }
            }
            Law::JunctionTransistor(index) => {
                for (p, n, psd) in circuit.device_white_noise(*index, x)? {
                    sources.push(NoiseSource::between(p, n, NoiseSpectrum::White(psd)));
                }
            }
            Law::Diode(index) => {
                for (p, n, psd) in circuit.diode_white_noise(*index, x) {
                    sources.push(NoiseSource::between(p, n, NoiseSpectrum::White(psd)));
                }
            }
            Law::Native(native) => {
                sample_native(native, t, x, sources)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn native_noise_diagnostic_names_the_colored_instance_in_unsorted_decks() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let fixtures =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
        for name in ["mos4", "compat"] {
            crate::native_fixture::compile(
                &fixtures.join(format!("mock_{name}.c")),
                &dir.0.join(format!("{name}.osdi")),
                &[],
            );
        }
        let path = dir.0.join("noise.sp");
        std::fs::write(
            &path,
            "mixed noise
pre_osdi ./mos4.osdi ./compat.osdi
.model colored resistor
.model quiet mos4
N9 d 0 colored
N10 d g 0 0 quiet
Vg g 0 1
.end",
        )?;
        let deck = crate::deck::load_deck(&path, &BTreeMap::new())?;
        let circuit = deck.circuit()?;
        for transient in [false, true] {
            let err = validate_native(&deck, &circuit, transient)
                .unwrap_err()
                .to_string();
            assert!(err.starts_with("n9:") && err.contains("colored"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn mixed_ports_keep_their_series_and_norton_noise_in_both_orders() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("mixed.sp");
        for (v, p) in [(2, 1), (1, 2)] {
            std::fs::write(
                &path,
                format!(
                    "mixed ports
V{v} a 0 dc 0 portnum {v} z0=50
P{p} o 0 port={p} z0=50
R9 a o 50
V3 lo 0 SIN(0 1m 1meg)
R3 lo 0 1k
.end"
                ),
            )?;
            let mut deck = crate::deck::load_deck(&path, &BTreeMap::new())?;
            // HB normally stamps a Norton termination behind a private
            // drive node. Stamp the V port on its series KVL row instead.
            let drive = deck.rf.ports.remove(v - 1);
            let mut b = deck.builder()?;
            let [a, o] = ["a", "o"].map(|name| b.node(name));
            let row = b.named_voltage(
                &drive.name,
                a,
                GROUND,
                zams_solve::Source::Dc(0.),
                Default::default(),
            )?;
            b.sens_port_impedance(&drive.name, row, drive.z0, deck.rf.noise_kelvin(&drive))?;
            deck.rf.ports.insert(v - 1, drive);
            let circuit = b.build()?;
            let orbit = circuit.harmonic_balance(1e6, 3)?;
            let mut ports = Vec::new();
            load_ports(&deck, &circuit, &mut ports)?;
            assert_eq!(ports.len(), 2);
            let unit = 4. * 1.380649e-23 * 290. * 50. / 9.;
            for (name, expected) in [(format!("v{v}"), unit), (format!("p{p}"), 4. * unit)] {
                let port = ports.iter_mut().find(|d| d.name == name).unwrap();
                let noise = circuit.hb_pnoise(&orbit, 1e3, o, |t, x| {
                    at(std::slice::from_mut(port), &circuit, t, x)
                })?;
                let psd = noise.output_psd;
                assert!(
                    (psd / expected - 1.).abs() < 2e-12,
                    "{name}: {psd:e} != {expected:e}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn issue_1285_spectre_names_preserve_resistor_and_bjt_noise() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("noise.scs");
        std::fs::write(
            &path,
            "simulator lang=spectre
f1 (r 0) resistor r=1k
hbt1 (c b 0) qm
simulator lang=spice
.model qm npn(is=1e-15 bf=100)",
        )?;
        let deck = crate::deck::load_deck(&path, &BTreeMap::new())?;
        let mut circuit = deck.circuit()?;
        let mut bias = circuit.initial();
        bias[node(&circuit, "c")?.0] = 1.;
        bias[node(&circuit, "b")?.0] = 0.65;
        let mut models = load(&deck, &mut circuit, None)?;
        assert!(models.iter().map(|m| m.name.as_str()).eq(["f1", "hbt1"]));
        let sources = at(&mut models, &circuit, 0., &bias)?;

        // Expect the resistor's thermal source and both transistor shot sources.
        let transistor = circuit.junction_transistor_indices().next().unwrap();
        let thermal = 4. * 1.380649e-23 * 300.15 / 1e3;
        let mut expected = vec![(node(&circuit, "r")?, GROUND, thermal)];
        expected.extend(circuit.device_white_noise(transistor, &bias)?);
        assert_eq!(expected.len(), 3);
        assert_eq!(sources.len(), expected.len());
        for (source, (p, n, density)) in sources.iter().zip(expected) {
            assert!(density > 0.);
            let expected = NoiseSource::between(p, n, NoiseSpectrum::White(density));
            assert_eq!(source.rows, expected.rows);
            assert!(matches!(source.spectrum, NoiseSpectrum::White(s) if s == density));
        }
        Ok(())
    }

    #[test]
    fn behavioral_resistor_white_density_tracks_time_and_branch_bias() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("resistor.sp");
        std::fs::write(&path, "noise\nRheat p n r='1k*(2-1k*i(Vctrl)+time)'\nEbuf buf 0 p n 1\nGcopy p n buf 0 1m\nVctrl ctrl 0 0\nIload ctrl 0 2m\nVp p 0 2\nVn n 0 1\n.temp 47")?;
        let deck = crate::deck::load_deck(&path, &BTreeMap::new())?;
        let mut circuit = deck.circuit()?;
        let mut models = load(&deck, &mut circuit, None)?;
        assert_eq!(models.len(), 1);
        let p = node(&circuit, "p")?;
        let n = node(&circuit, "n")?;
        let thermal = 4. * 1.380649e-23 * 320.15;
        for time in [0., 2.] {
            let bias =
                circuit.operating_point_at(time, None, None, &zams_solve::linear::Backend::Auto)?;
            let expected = thermal / (1000. * (4. + time));
            // The solver's bias-only hook also sees the sampled resistance.
            let local = circuit.device_white_noise(0, &bias)?;
            assert_eq!(local.len(), 1);
            assert_eq!((local[0].0, local[0].1), (p, n));
            assert!((local[0].2 / expected - 1.).abs() < 1e-12);
            let sources = at(&mut models, &circuit, time, &bias)?;
            assert_eq!(sources.len(), 1);
            assert_eq!(
                sources[0].rows,
                NoiseSource::between(p, n, NoiseSpectrum::White(expected)).rows
            );
            assert!(
                matches!(sources[0].spectrum, NoiseSpectrum::White(s) if (s / expected - 1.).abs() < 1e-12)
            );
        }
        Ok(())
    }

    #[test]
    fn switch_noise_matches_conductance_and_branch_equations() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("contact.sp");
        for form in ["conductance", "branch"] {
            for (on, ctrl) in [(false, 0), (true, 2)] {
                let deck_text = format!(
                    "switch noise\n.option switch={form} temp=27\nVctrl c 0 {ctrl}\nS1 p 0 c 0 contact\n.model contact sw(ron=2 roff=1000 vt=1)\n.end"
                );
                std::fs::write(&path, deck_text)?;
                let deck = crate::deck::load_deck(&path, &BTreeMap::new())?;
                let mut circuit = deck.circuit()?;
                let bias =
                    circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
                let mut models = load(&deck, &mut circuit, None)?;
                let sources = at(&mut models, &circuit, 0., &bias)?;
                assert_eq!(sources.len(), 1);
                let source = &sources[0];
                let thermal = 4. * 1.380649e-23 * 300.15;
                let branch = form == "branch";
                let density = if branch && on {
                    thermal * 2.
                } else {
                    thermal / if on { 2. } else { 1000. }
                };
                let row = if branch {
                    circuit.branch("s1")
                } else {
                    circuit.node("p")
                }
                .unwrap();
                let expected = NoiseSource::between(row, GROUND, NoiseSpectrum::White(density));
                assert_eq!(source.rows, expected.rows);
                assert!(matches!(source.spectrum, NoiseSpectrum::White(s) if s == density));
            }
        }
        Ok(())
    }

    #[test]
    fn reverse_biased_emitter_and_forward_bc_shot_noise_scale_with_area_squared() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("bjt.sp");
        std::fs::write(
            &path,
            "BC current only\nQ1 c b 0 m 1\nQ2 c b 0 m 2\n.model m npn\n.end",
        )?;
        let deck = crate::deck::load_deck(&path, &BTreeMap::new())?;
        let mut circuit = deck.circuit()?;
        let mut bias = circuit.initial();
        bias[node(&circuit, "c")?.0] = -0.6;
        let mut models = load(&deck, &mut circuit, None)?;
        let sources = at(&mut models, &circuit, 0., &bias)?;
        assert_eq!(sources.len(), 4);
        for (small, large) in sources[..2].iter().zip(&sources[2..]) {
            let (NoiseSpectrum::White(a), NoiseSpectrum::White(b)) =
                (&small.spectrum, &large.spectrum)
            else {
                panic!("expected shot noise")
            };
            assert!(*a > 0. && (b / a - 4.).abs() < 1e-12);
        }
        Ok(())
    }
}
