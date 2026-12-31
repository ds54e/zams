//! Standalone transient checks. Only serialize resolved numeric stamps, never
//! copy input text, external files, control commands or a simulator's state.
use super::{Contribution, Flags, LoadedDeck, Probe, Result};
use crate::{expr::scalar, outcome, quoted, Scratch};
use std::{fmt::Write as _, fs, ops::Range, path::Path};
use zams_solve::{Circuit, MosType, SpiceElement};

const FILES: [&str; 5] = [
    "01_nominal.sp",
    "02_top1_plus.sp",
    "03_top1_minus.sp",
    "04_top2_plus.sp",
    "manifest.json",
];
const FRACTION: f64 = 0.01;

pub(super) fn validate_flags(flags: &Flags) -> Result<()> {
    for flag in [
        "--osdi",
        "--typed-vams",
        "--parasitics",
        "--dspf",
        "--collapse-shorts",
        "--start",
        "--stop",
        "--points",
        "--scale",
    ] {
        if flags.contains_key(flag) {
            return Err(format!("--emit-ngspice does not support {flag}").into());
        }
    }
    if flags.get("--preset").is_some_and(|p| p == "ax") {
        return Err("--emit-ngspice does not support --preset ax".into());
    }
    let dir = Path::new(&flags["--emit-ngspice"]);
    let meta = fs::symlink_metadata(dir).map_err(|e| output_error(dir, e))?;
    if !meta.is_dir() || meta.permissions().readonly() {
        return Err(output_error(dir, "expected an existing writable directory"));
    }
    for file in FILES {
        let path = dir.join(file);
        match fs::symlink_metadata(&path) {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(output_error(&path, e)),
            Ok(_) => return Err(output_error(&path, "destination already exists")),
        }
    }
    Ok(())
}

pub(super) fn voltage_node(probe: &str) -> Result<String> {
    let (Probe::Voltage(node), None) = Probe::parse_pair(probe)? else {
        return Err("--emit-ngspice requires a single-ended V(node) probe".into());
    };
    Ok(node)
}

fn output_error(path: &Path, e: impl std::fmt::Display) -> Box<dyn std::error::Error> {
    outcome::output(format!("--emit-ngspice {}: {e}", path.display()))
}

fn identifier(name: &str) -> Result<()> {
    if name.is_empty() || !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
        return Err(format!("unsupported SPICE identifier {name:?}").into());
    }
    Ok(())
}

// Record spans while writing the nominal deck. A perturbation replaces exactly
// one numeric token, including when two instances share a model or a .param.
struct Stamp {
    span: Range<usize>,
    value: f64,
    // Change in the exported token per unit change along the adjoint axis.
    slope: f64,
}

struct Spice<'a> {
    text: String,
    parameters: &'a [Contribution],
    circuit: Option<&'a Circuit>,
    spans: [Option<Stamp>; 2],
}

impl Spice<'_> {
    fn value(&mut self, name: &str, value: f64) -> Result<()> {
        self.stamp(name, value, 1.)
    }

    fn stamp(&mut self, name: &str, value: f64, scale: f64) -> Result<()> {
        let Some(i) = self.parameters.iter().position(|p| p.name == name) else {
            write!(self.text, "{value:e}")?;
            return Ok(());
        };
        // MOS axes use the operating-temperature model. ngspice applies
        // temperature itself, so keep the TNOM token and transform only the
        // increment: VTO shifts additively and KP scales proportionally.
        let nominal = self.parameters[i].nominal * scale;
        let (expected, slope) = match name.rsplit_once('.') {
            Some((device, axis @ ("vto" | "kp"))) => {
                let mos = self
                    .circuit
                    .and_then(|c| c.mos1_instance(device))
                    .ok_or_else(|| format!("missing MOS1 stamp for {name}"))?;
                if axis == "kp" {
                    (mos.kp, value / mos.kp)
                } else {
                    let sign = if mos.kind == MosType::Pmos { -1. } else { 1. };
                    (sign * mos.vth, 1.)
                }
            }
            _ => (value, scale),
        };
        if self.spans[i].is_some()
            || (nominal - expected).abs() > 8. * f64::EPSILON * expected.abs()
        {
            return Err(format!("ambiguous or scaled parameter {name}").into());
        }
        let start = self.text.len();
        write!(self.text, "{value:e}")?;
        self.spans[i] = Some(Stamp {
            span: start..self.text.len(),
            value,
            slope,
        });
        Ok(())
    }

    fn source(&mut self, e: &SpiceElement) -> Result<()> {
        if let Some(value) = crate::deck::dc_source_value(&e.args) {
            return self.value(&format!("{}.dc", e.name), value);
        }
        let mut args = e.args.as_slice();
        if args.first().is_some_and(|s| s == "dc") {
            args = &args[1..];
        }
        if let [bias, rest @ ..] = args {
            if let Ok(value) = scalar(bias) {
                write!(self.text, "DC {value:e} ")?;
                args = rest;
            }
        }
        let Some((kind, fields)) = args.split_first() else {
            return Err(format!("missing waveform on {}", e.name).into());
        };
        let valid = match kind.as_str() {
            "pwl" => fields.len() >= 4 && fields.len().is_multiple_of(2),
            "pulse" => (2..=7).contains(&fields.len()),
            "sin" => (3..=6).contains(&fields.len()),
            _ => false,
        };
        if !valid {
            return Err(format!("unsupported waveform on {}", e.name).into());
        }
        write!(self.text, "{kind}(")?;
        let mut last_time = -1.;
        for (i, field) in fields.iter().enumerate() {
            if i != 0 {
                self.text.push(' ');
            }
            let value = scalar(field)?;
            if kind == "pwl" && i % 2 == 0 {
                if value <= last_time {
                    return Err(format!("expected increasing PWL times on {}", e.name).into());
                }
                last_time = value;
            }
            if kind == "sin" && i == 0 {
                self.value(&format!("{}.offset", e.name), value)?;
            } else {
                write!(self.text, "{value:e}")?;
            }
        }
        self.text.push(')');
        Ok(())
    }

    fn mos(&mut self, deck: &LoadedDeck, e: &SpiceElement, index: usize) -> Result<()> {
        let (model, args) = e.args.split_first().ok_or("missing MOS model")?;
        let card = deck.models.get(model).ok_or("unknown MOS model")?;
        if !card.is_mos1()
            || !matches!(card.model_type.as_str(), "nmos" | "pmos")
            || !card.strings.is_empty()
            || e.nodes.len() != 4
        {
            return Err(format!("unsupported MOS model {model}").into());
        }
        // Give every device a private model. The adjoint VTO and KP axes
        // refer to just this instance, even for shared model cards.
        write!(self.text, "model{index}")?;
        let (pairs, rest) = args.as_chunks::<2>();
        if !rest.is_empty() {
            return Err(format!("invalid MOS arguments on {}", e.name).into());
        }
        let mut multiplier = false;
        for [key, val] in pairs {
            let key = match key.as_str() {
                "m" | "$mfactor" => {
                    multiplier = true;
                    "m"
                }
                "w" | "l" | "ad" | "as" | "pd" | "ps" | "nrd" | "nrs" | "temp" => key,
                _ => return Err(format!("unsupported MOS instance parameter {key}").into()),
            };
            write!(self.text, " {key}=")?;
            self.value(&format!("{}.{key}", e.name), scalar(val)?)?;
        }
        if !multiplier {
            self.text.push_str(" m=");
            self.value(&format!("{}.m", e.name), 1.)?;
        }
        write!(
            self.text,
            "\n.model model{index} {}(level=1",
            card.model_type
        )?;
        for (key, value) in &card.numeric {
            let key = key.as_str();
            let key = match key {
                "level" => continue,
                "vt0" => "vto",
                "vto" | "kp" | "lambda" | "gamma" | "phi" | "is" | "js" | "tox" | "cgso"
                | "cgdo" | "cgbo" | "cj" | "cjsw" | "cbd" | "cbs" | "mj" | "mjsw" | "pb" | "fc"
                | "rd" | "rs" | "rsh" | "tnom" | "kf" | "af" => key,
                _ => return Err(format!("unsupported MOS model parameter {key}").into()),
            };
            write!(self.text, " {key}=")?;
            self.value(&format!("{}.{key}", e.name), *value)?;
        }
        self.text.push(')');
        Ok(())
    }

    fn render(&mut self, deck: &LoadedDeck, node: &str) -> Result<()> {
        if deck.uic || deck.tran_uic || !deck.ic.is_empty() {
            return Err("DC initialization without .ic or UIC is required".into());
        }
        // Global .temp and --temp resolve to options. Individual resistor
        // temperatures and swept coordinates must not disappear on export.
        if !deck.rf.resistor_kelvin.is_empty()
            || deck.coordinates.contains_key("temp")
            || deck.coordinates.contains_key("temper")
        {
            return Err("unsupported resistor or swept temperature".into());
        }
        if !deck.extra.is_empty()
            || !deck.libraries.is_empty()
            || !deck.typed.is_empty()
            || deck.parasitics.is_some()
            || !deck.nports.is_empty()
            || !deck.rf.lines.is_empty()
            || !deck.rf.ports.is_empty()
            || !deck.rf.resistor_noise.is_empty()
            || !deck.rf.resistor_nominals.is_empty()
            || !deck.nodeset.is_empty()
            || !deck.capacitor_ic.is_empty()
        {
            return Err("unsupported devices, initial conditions or external dependencies".into());
        }
        identifier(node)?;
        if node == "0"
            || node.eq_ignore_ascii_case("gnd")
            || !deck
                .elements()
                .iter()
                .any(|e| e.nodes.iter().any(|pin| pin == node))
        {
            return Err(format!("unresolved SPICE voltage node {node}").into());
        }
        self.text.push_str("* Terminal voltage verification\n");
        for (index, e) in deck.elements().iter().enumerate() {
            identifier(&e.name)?;
            if !e.name.starts_with(e.kind) || (e.kind != 'r' && e.multiplier != 1.) {
                return Err(format!("unsupported instance {}", e.name).into());
            }
            write!(self.text, "{} ", e.name)?;
            for pin in &e.nodes {
                let pin = if pin.eq_ignore_ascii_case("gnd") {
                    "0"
                } else {
                    pin
                };
                identifier(pin)?;
                write!(self.text, "{pin} ")?;
            }
            match (e.kind, e.args.as_slice()) {
                ('r' | 'c' | 'l', [arg]) if !deck.models.contains_key(arg) => {
                    let scale = deck
                        .sensitivity_nominals
                        .get(&e.name)
                        .map_or(1., |&(_, scale)| scale);
                    self.stamp(&e.name, scalar(arg)?, scale)?;
                }
                ('v' | 'i', _) => self.source(e)?,
                ('m', _) => self.mos(deck, e, index)?,
                _ => return Err(format!("unsupported SPICE element {}", e.name).into()),
            }
            self.text.push('\n');
        }
        let backward_euler = deck
            .options
            .get("method")
            .is_some_and(|m| m.eq_ignore_ascii_case("be"));
        for (key, value) in &deck.options {
            match key.as_str() {
                "method" => match value.to_ascii_lowercase().as_str() {
                    "gear" | "trap" => writeln!(self.text, ".options method={value}")?,
                    "be" => writeln!(self.text, ".options method=gear maxord=1")?,
                    _ => return Err(format!("unsupported transient method {value}").into()),
                },
                "temp" => writeln!(self.text, ".temp {:e}", scalar(value)?)?,
                // The effective first-order override is already in method=be.
                "maxord" if backward_euler => continue,
                "maxord" => {
                    let order = crate::integer::<u8>(value)?;
                    writeln!(self.text, ".options maxord={order}")?;
                }
                "tnom" | "gmin" | "reltol" | "abstol" | "vntol" | "chgtol" | "trtol" => {
                    writeln!(self.text, ".options {key}={:e}", scalar(value)?)?
                }
                _ => return Err(format!("unsupported SPICE option {key}").into()),
            }
        }
        let (step, stop) = deck.tran.ok_or("missing .tran")?;
        let max_step = deck.tran_max_step().unwrap_or(step);
        // ngspice can end a few ulps early after many steps, then return
        // success with "find(AT) : out of interval". Keep AT exact and
        // bracket it by extending only the verification run.
        let end = stop * (1. + 1e-9);
        if !end.is_finite() || end <= stop {
            return Err("cannot bracket the terminal measurement time".into());
        }
        crate::limits::transient(step, end)?;
        writeln!(
            self.text,
            ".tran {step:e} {end:e} {:e} {max_step:e}",
            deck.tran_start
        )?;
        writeln!(
            self.text,
            ".measure tran target FIND v({node}) AT={stop:e}\n.end"
        )?;
        Ok(())
    }
}

#[test]
fn renderer_rejects_dc_clamps_and_uic_independently_of_the_solver() -> Result<()> {
    let dir = Scratch::new()?;
    let path = dir.0.join("startup.sp");
    fs::write(
        &path,
        "* startup\nV1 out 0 1\nR1 out 0 1k\n.tran 1n 2n\n.end\n",
    )?;
    let mut deck = crate::deck::load_deck(&path, &Flags::new())?;
    let render = |deck: &LoadedDeck| {
        Spice {
            text: String::new(),
            parameters: &[],
            circuit: None,
            spans: [None, None],
        }
        .render(deck, "out")
    };
    render(&deck)?;
    deck.uic = true;
    assert!(render(&deck).is_err());
    deck.uic = false;
    deck.ic.insert("out".into(), 0.);
    assert!(render(&deck).is_err());
    Ok(())
}

type Rebind<'a> = dyn Fn(&str, f64) -> Result<LoadedDeck> + 'a;

pub(super) enum Axes<'a> {
    Primitive {
        circuit: &'a Circuit,
        forward_steps: usize,
        reverse_stages: usize,
    },
    Design {
        adjoints: usize,
        rebind: &'a Rebind<'a>,
    },
}

impl Axes<'_> {
    fn reverse_passes(&self) -> Result<usize> {
        let passes = match *self {
            // A terminal objective on trap, Gear or Euler has one implicit
            // stage per accepted step. Check the remainder before dividing.
            Self::Primitive {
                forward_steps,
                reverse_stages,
                ..
            } => {
                if forward_steps == 0 || !reverse_stages.is_multiple_of(forward_steps) {
                    return Err("--emit-ngspice requires a complete reverse sweep".into());
                }
                reverse_stages / forward_steps
            }
            Self::Design { adjoints, .. } => adjoints,
        };
        if passes != 1 {
            return Err(format!("--emit-ngspice requires one reverse pass, got {passes}").into());
        }
        Ok(passes)
    }
}

#[test]
fn export_requires_exactly_one_complete_reverse_sweep() {
    let circuit = zams_solve::parse_netlist("R1 a 0 1k").unwrap();
    let primitive = |forward_steps, reverse_stages| {
        Axes::Primitive {
            circuit: &circuit,
            forward_steps,
            reverse_stages,
        }
        .reverse_passes()
    };
    assert_eq!(primitive(7, 7).unwrap(), 1);
    for (steps, stages) in [(0, 0), (7, 0), (7, 6), (7, 8), (7, 14)] {
        assert!(primitive(steps, stages).is_err());
    }
    for adjoints in [0, 2] {
        let axes = Axes::Design {
            adjoints,
            rebind: &|_, _| unreachable!(),
        };
        assert!(axes.reverse_passes().is_err());
    }
}

pub(super) fn write(
    dir: &str,
    deck: &LoadedDeck,
    node: &str,
    rows: &[Contribution],
    axes: Axes<'_>,
) -> Result<()> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let [first, second, ..] = rows else {
        return Err("--emit-ngspice requires at least two transient parameters".into());
    };
    let (kind, circuit, rebind, counters) = match axes {
        Axes::Primitive {
            circuit,
            forward_steps,
            reverse_stages,
        } => (
            "primitive",
            Some(circuit),
            None,
            format!(
                "\n  \"forward_steps\": {forward_steps},\n  \"reverse_stages\": {reverse_stages},"
            ),
        ),
        Axes::Design { rebind, .. } => ("design", None, Some(rebind), String::new()),
    };
    let render = |deck: &LoadedDeck| -> Result<_> {
        let mut spice = Spice {
            text: String::new(),
            parameters: if rebind.is_some() { &[] } else { &rows[..2] },
            circuit,
            spans: [None, None],
        };
        spice
            .render(deck, node)
            .map_err(|e| outcome::input(format!("--emit-ngspice: {e}")))?;
        Ok(spice)
    };
    let spice = render(deck)?;
    let reverse_passes = axes.reverse_passes()?;
    let delta = [first, second].map(|p| FRACTION * p.nominal.abs());
    let mut parameters = Vec::new();
    for (i, p) in rows[..2].iter().enumerate() {
        let h = delta[i];
        if !h.is_normal() || !(p.nominal + h).is_finite() || !(p.nominal - h).is_finite() {
            return Err(format!(
                "--emit-ngspice needs a finite nonzero 1% step for {}",
                p.name
            )
            .into());
        }
        parameters.push(format!(
            r#"{{"rank":{},"name":{},"nominal":{},"derivative":{},"contribution":{},"delta":{h},"delta_m_pred":{}}}"#,
            i + 1, quoted(&p.name), p.nominal, p.derivative, p.score(), p.derivative * h
        ));
    }
    let dir = Path::new(dir);
    let stage = Scratch::in_dir(dir).map_err(|e| output_error(dir, e))?;
    let save = |file: &str, text: &str| {
        fs::write(stage.0.join(file), text).map_err(|e| output_error(&dir.join(file), e))
    };
    save(FILES[0], &spice.text)?;
    for (file, i, h) in [
        (FILES[1], 0, delta[0]),
        (FILES[2], 0, -delta[0]),
        (FILES[3], 1, delta[1]),
    ] {
        let value = rows[i].nominal + h;
        let text = if let Some(rebind) = rebind {
            render(&rebind(&rows[i].name, value)?)?.text
        } else {
            let mut text = spice.text.clone();
            let stamp = spice.spans[i].as_ref().ok_or_else(|| {
                format!(
                    "--emit-ngspice cannot perturb {} independently",
                    rows[i].name
                )
            })?;
            let value = stamp.value + h * stamp.slope;
            if !value.is_finite() {
                return Err(format!("nonfinite perturbed stamp for {}", rows[i].name).into());
            }
            text.replace_range(stamp.span.clone(), &format!("{value:e}"));
            text
        };
        save(file, &text)?;
    }
    let commands = crate::quoted_list(FILES[..4].iter().map(|file| format!("ngspice -b {file}")));
    let fd = |plus: &str, minus: &str, span: f64| {
        quoted(&format!(
            r#"for f in {plus} {minus}; do ngspice -b "$f" || exit 1; done | awk -v span={span:e} '$1=="target" && $2=="=" {{m[++n]=$3}} END {{if(n!=2) exit 1; printf "%.17g\n",(m[1]-m[2])/span}}'"#
        ))
    };
    let manifest = format!(
        r#"{{
  "schema_version": 1,
  "analysis": "tran",
  "probe": "v({node})",
  "time_s": {stop},
  "measure": "target",
  "axes": "{kind}",{counters}
  "reverse_passes": {reverse_passes},
  "ranking": "abs(p * dM/dp) descending, name ascending",
  "relative_step": {FRACTION},
  "parameters": [
    {}
  ],
  "top1_minus_delta_m_pred": {},
  "commands": [{commands}],
  "central_fd_command": {},
  "top2_fd_command": {}
}}
"#,
        parameters.join(",\n    "),
        -first.derivative * delta[0],
        fd(FILES[1], FILES[2], 2. * delta[0]),
        fd(FILES[3], FILES[0], delta[1])
    );
    save(FILES[4], &manifest)?;

    // No half-written decks and no clobbering, even if a destination appeared
    // during the solve. Publish the manifest only after all four decks.
    for (i, file) in FILES.iter().enumerate() {
        let dest = dir.join(file);
        if let Err(e) = zams_cli::publish::create_no_clobber(&stage.0.join(file), &dest) {
            for previous in &FILES[..i] {
                let _ = fs::remove_file(dir.join(previous));
            }
            return Err(output_error(&dest, e));
        }
    }
    // Nothing is published until the whole set survives the rollback above.
    for file in FILES {
        let dest = dir.join(file);
        outcome::artifact(&dest, &dest, true).map_err(|e| output_error(&dest, e))?;
    }
    Ok(())
}
