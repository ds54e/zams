//! Check the deck's own geometry selection at two neighboring (L,W) points.
use crate::{cards::Cards, deck::DeckPlan, expr::scalar, parse_flags, Result};
use std::io::Write as _;
use std::path::Path;
use zams_osdi::{
    binning::{check_bin_boundary, BinAxis, BinSample, BinTolerance},
    OsdiError,
};
use zams_solve::SpiceLine;

pub fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = parse_flags(
        args,
        &[
            "--netlist",
            "--osdi",
            "--instance",
            "--axis",
            "--length",
            "--width",
            "--step",
            "--bias",
            "--drain",
            "--gate",
            "--charges",
            "--rtol",
            "--gm-atol",
            "--charge-atol",
        ],
    )?
    else {
        writeln!(crate::outcome::stdout(), "Usage: zams pdk check-bin --netlist FILE --instance NAME --axis l|w --length M --width M --step M --bias NODE=V,... [--drain D --gate G --charges D,G,S,B] [--rtol X --gm-atol S --charge-atol C] [--osdi FILE]\nLength, width and step are in metres. Elaborates the SPICE deck at two top-level l,w parameter values in deck units, probing the selected OSDI instance at the supplied descriptor-node bias.")?;
        return Ok(());
    };
    let required = |key| {
        flags
            .get(key)
            .map(String::as_str)
            .ok_or_else(|| format!("missing {key}"))
    };
    let instance = required("--instance")?;
    let axis = match required("--axis")? {
        "l" => BinAxis::Length,
        "w" => BinAxis::Width,
        _ => return Err("--axis must be l or w".into()),
    };
    let length = scalar(required("--length")?)?;
    let width = scalar(required("--width")?)?;
    let step = scalar(required("--step")?)?;
    let (dimension, boundary) = match axis {
        BinAxis::Length => ("l", length),
        BinAxis::Width => ("w", width),
    };
    if boundary - step == boundary || boundary + step == boundary {
        return Err(format!(
            "--step {step:e} is too small to probe both sides of {dimension}={boundary:e} in f64"
        )
        .into());
    }
    let bias = required("--bias")?
        .split(',')
        .map(|pair| {
            let (name, value) = pair
                .split_once('=')
                .ok_or("expected node=value for --bias")?;
            Ok((name.trim(), scalar(value.trim())?))
        })
        .collect::<Result<Vec<_>>>()?;
    let default = BinTolerance::default();
    let option = |key, fallback| flags.get(key).map_or(Ok(fallback), |v| scalar(v));
    let tolerance = BinTolerance {
        relative: option("--rtol", default.relative)?,
        gm_abs: option("--gm-atol", default.gm_abs)?,
        charge_abs: option("--charge-atol", default.charge_abs)?,
    };
    let drain = flags.get("--drain").map_or("d", String::as_str);
    let gate = flags.get("--gate").map_or("g", String::as_str);
    let charges: Vec<_> = flags
        .get("--charges")
        .map_or("d,g,s,b", String::as_str)
        .split(',')
        .map(str::trim)
        .collect();
    let path = Path::new(required("--netlist")?);
    crate::outcome::phase(crate::Exit::Input);
    let mut cards = Cards::load(path)?;
    cards.materialize_runs();
    cards.spice_lines()?;
    let geometry = cards.lines.len();
    cards.lines.push(SpiceLine {
        text: String::new(),
        source: None,
    });
    // Only M instances use .options scale. N instances take SI parameters.
    let mos = instance.rsplit('.').next().unwrap().starts_with(['m', 'M']);
    let mut temperature = None;
    let mut internal_rows = Vec::new();
    let mut sample = |l: f64, w: f64| -> Result<BinSample> {
        let mut scale = 1.;
        let deck = loop {
            let (drawn_l, drawn_w) = (l / scale, w / scale);
            cards.lines[geometry].text = format!(".param l={drawn_l:e} w={drawn_w:e}");
            let plan = DeckPlan::new(&cards, &flags, None)?;
            if plan.template.point_count() != 1 {
                return Err("bin probe requires a single deck point per geometry".into());
            }
            if mos && scale == 1. {
                scale = plan.template.bin_probe_scale()?;
                if scale != 1. {
                    // Rebind the whole deck so guards and model expressions see drawn L/W.
                    continue;
                }
            }
            let deck = plan.point(0, &Default::default())?;
            if deck.parameters.get("l") != Some(&drawn_l)
                || deck.parameters.get("w") != Some(&drawn_w)
            {
                return Err("deck sweep overrides bin probe geometry".into());
            }
            break deck;
        };
        let temp = deck.options.get("temp").map_or(Ok(27.), |s| scalar(s))?;
        if temperature.replace(temp).is_some_and(|old| old != temp) {
            return Err("bin probe requires the same temperature on both sides".into());
        }
        let (index, device) = deck
            .assembly_order()
            .into_iter()
            .map(|(_, e)| e)
            .filter(|e| crate::deck::osdi_instance(&deck, e))
            .enumerate()
            .find(|(_, e)| e.name.eq_ignore_ascii_case(instance))
            .ok_or_else(|| format!("unknown OSDI instance {instance}"))?;
        // A conditional may select a card without explicit dimensions. When
        // dimensions are supplied, check the elaborated instance itself.
        for [key, value] in device.args[1..].as_chunks::<2>().0 {
            let expected = match key.as_str() {
                "l" => l,
                "w" => w,
                _ => continue,
            };
            let actual = scalar(value)?;
            // The matching tolerance can span both probes for very small steps.
            // An explicit dimension must still land on the requested side.
            if key == dimension && actual.partial_cmp(&boundary) != expected.partial_cmp(&boundary)
            {
                let side = if expected < boundary {
                    "below"
                } else {
                    "above"
                };
                return Err(format!(
                    "instance {instance} geometry {key}={actual:e} must be {side} the boundary {boundary:e} for --step {step:e} (probe {expected:e})"
                ).into());
            }
            if (actual - expected).abs() > 8. * f64::EPSILON * expected {
                return Err(format!(
                    "instance {instance} geometry {key}={actual:e} does not match probe {key}={expected:e}"
                ).into());
            }
        }
        let builder = deck.builder()?;
        if flags.contains_key("--charges") {
            return Ok(builder.bin_sample(index, &bias, drain, gate, &charges)?);
        }
        let internal = builder.bin_internal_charge_nodes(index)?;
        let mut rows = charges.clone();
        rows.extend(internal.iter().map(String::as_str));
        let sample = builder.bin_sample(index, &bias, drain, gate, &rows)?;
        internal_rows.push(internal);
        Ok(sample)
    };
    check_bin_boundary(axis, length, width, step, tolerance, |l, w| {
        sample(l, w).map_err(|e| OsdiError::InvalidDescriptor(e.to_string()))
    })?;
    // Equal vector lengths alone cannot establish correspondence if two
    // different private nodes collapse on opposite sides of the boundary.
    if internal_rows.first() != internal_rows.last() {
        return Err("bin probe requires matching internal charge rows".into());
    }
    writeln!(crate::outcome::stdout(), "instance={instance} axis={axis:?} length_m={length:e} width_m={width:e} step_m={step:e} passed=true")?;
    Ok(())
}
