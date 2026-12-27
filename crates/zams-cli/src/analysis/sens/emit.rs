//! Standalone transient checks. Only serialize resolved numeric stamps, never
//! copy input text, external files, control commands or a simulator's state.
use super::{Contribution, Flags, LoadedDeck, Result};
use crate::{expr::scalar, outcome, quoted, Scratch};
use std::{fmt::Write as _, fs, ops::Range, path::Path};
use zams_solve::SpiceElement;

const FILES: [&str; 5] = [
    "01_nominal.sp",
    "02_top1_plus.sp",
    "03_top1_minus.sp",
    "04_top2_plus.sp",
    "manifest.json",
];
const FRACTION: f64 = 0.01;

pub(super) fn validate_flags(flags: &Flags) -> Result<()> {
    for flag in ["--osdi", "--typed-vams", "--parasitics", "--dspf"] {
        if flags.contains_key(flag) {
            return Err(format!("--emit-ngspice does not support {flag}").into());
        }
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
struct Spice<'a> {
    text: String,
    parameters: &'a [Contribution],
    spans: [Option<Range<usize>>; 2],
}

impl Spice<'_> {
    fn value(&mut self, name: &str, value: f64) -> Result<()> {
        let Some(i) = self.parameters.iter().position(|p| p.name == name) else {
            write!(self.text, "{value:e}")?;
            return Ok(());
        };
        // Raw linear stamps can round a suffix differently from the decimal
        // expression parser. Write the exact adjoint nominal and reject scaled axes.
        let nominal = self.parameters[i].nominal;
        if self.spans[i].is_some() || (nominal - value).abs() > 8. * f64::EPSILON * value.abs() {
            return Err(format!("ambiguous or scaled parameter {name}").into());
        }
        let start = self.text.len();
        write!(self.text, "{nominal:e}")?;
        self.spans[i] = Some(start..self.text.len());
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
        if !deck.extra.is_empty()
            || !deck.libraries.is_empty()
            || !deck.typed.is_empty()
            || deck.parasitics.is_some()
            || !deck.nports.is_empty()
            || !deck.rf.lines.is_empty()
            || !deck.rf.ports.is_empty()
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
            if !e.name.starts_with(e.kind) || e.multiplier != 1. {
                return Err(format!("unsupported instance {}", e.name).into());
            }
            write!(self.text, "{} ", e.name)?;
            for pin in &e.nodes {
                identifier(pin)?;
                write!(self.text, "{pin} ")?;
            }
            match (e.kind, e.args.as_slice()) {
                ('r' | 'c' | 'l', [arg]) if !deck.models.contains_key(arg) => {
                    self.value(&e.name, scalar(arg)?)?;
                }
                ('v' | 'i', _) => self.source(e)?,
                ('m', _) => self.mos(deck, e, index)?,
                _ => return Err(format!("unsupported SPICE element {}", e.name).into()),
            }
            self.text.push('\n');
        }
        for (key, value) in &deck.options {
            match key.as_str() {
                "method" => match value.to_ascii_lowercase().as_str() {
                    "gear" | "trap" => writeln!(self.text, ".options method={value}")?,
                    "be" => writeln!(self.text, ".options method=gear maxord=1")?,
                    _ => return Err(format!("unsupported transient method {value}").into()),
                },
                "temp" => writeln!(self.text, ".temp {:e}", scalar(value)?)?,
                "tnom" | "gmin" | "reltol" | "abstol" | "vntol" | "chgtol" | "trtol" | "maxord" => {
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

type Rebind<'a> = dyn Fn(&str, f64) -> Result<LoadedDeck> + 'a;

pub(super) fn write(
    dir: &str,
    deck: &LoadedDeck,
    node: &str,
    rows: &[Contribution],
    rebind: Option<&Rebind<'_>>,
) -> Result<()> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let [first, second, ..] = rows else {
        return Err("--emit-ngspice requires at least two transient parameters".into());
    };
    let render = |deck: &LoadedDeck| -> Result<_> {
        let mut spice = Spice {
            text: String::new(),
            parameters: if rebind.is_some() { &[] } else { &rows[..2] },
            spans: [None, None],
        };
        spice
            .render(deck, node)
            .map_err(|e| outcome::input(format!("--emit-ngspice: {e}")))?;
        Ok(spice)
    };
    let spice = render(deck)?;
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
            let span = spice.spans[i].clone().ok_or_else(|| {
                format!(
                    "--emit-ngspice cannot perturb {} independently",
                    rows[i].name
                )
            })?;
            text.replace_range(span, &format!("{value:e}"));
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
    let axes = if rebind.is_some() {
        "design"
    } else {
        "primitive"
    };
    let manifest = format!(
        r#"{{
  "schema_version": 1,
  "analysis": "tran",
  "probe": "v({node})",
  "time_s": {stop},
  "measure": "target",
  "axes": "{axes}",
  "reverse_passes": 1,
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
    Ok(())
}
