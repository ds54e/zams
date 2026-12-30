//! Assemble the same nested DC solutions in MATLAB's L-fastest order.
use super::*;
use crate::{outcome, quoted, Exit};
use std::{collections::BTreeSet, path::PathBuf};
use zams_cli::publish;
mod mat;

const AXES: [&str; 4] = ["L", "VGS", "VDS", "VSB"];
const FIELDS: [&str; 9] = ["ID", "GM", "GDS", "CGG", "VT", "VTH", "VDSAT", "JD", "FT"];
type Row = [f64; FIELDS.len()];
struct Lut {
    axes: [Vec<f64>; 4],
    data: Vec<Row>,
    width: f64,
    temp: f64,
    nf: f64,
    corner: String,
    info: String,
}

fn mapping(flags: &Flags) -> Result<[String; 4]> {
    let mut names = ["l", "vgs", "vds", "vsb"].map(String::from);
    if let Some(s) = flags.get("--lut-axes") {
        let mut used = BTreeSet::new();
        for (i, pair) in s.split(',').enumerate() {
            let (idx, value) = if let Some((axis, key)) = pair.split_once(['=', ':']) {
                (
                    AXES.iter()
                        .position(|v| axis.eq_ignore_ascii_case(v))
                        .ok_or_else(|| Exit::Usage.error("unknown LUT axis"))?,
                    key,
                )
            } else {
                (i, pair)
            };
            if idx >= 4 || value.is_empty() || !used.insert(idx) {
                return Err(Exit::Usage.error("invalid --lut-axes"));
            }
            names[idx] = value.to_ascii_lowercase();
        }
    }
    if names[0] == names[3] || names[1] == names[2] {
        return Err(Exit::Usage.error("LUT requires distinct L/VSB parameters and VGS/VDS sources"));
    }
    Ok(names)
}
fn axis(values: &mut Vec<f64>) -> Result<()> {
    values.sort_by(f64::total_cmp);
    values.dedup();
    if values.len() < 2 || values.iter().any(|v| !v.is_finite()) {
        return Err(Exit::Usage.error("pygmid needs at least two finite values on every axis"));
    }
    Ok(())
}

fn collect(src: &campaign::Corner, inputs: &mut BTreeSet<PathBuf>) -> Result<Lut> {
    let flags = &src.flags;
    let names = mapping(flags)?;
    let (cards, rc) =
        crate::deck::load_inputs(Path::new(&flags["--netlist"]), flags, false, Some("dc"))?;
    let plan = DeckPlan::new(&cards, flags, rc)?;
    let count = plan.template.point_count();
    let mut axes: [Vec<f64>; 4] = Default::default();
    let mut slices = vec![];
    for i in 0..count {
        let coords = plan.template.point_parameters(i)?;
        let get = |j: usize| {
            coords
                .get(&names[j])
                .copied()
                .ok_or_else(|| Exit::Usage.error(format!("missing --set axis {}", names[j])))
        };
        let l = get(0)?;
        let body = get(3)?;
        axes[0].push(l);
        axes[3].push(body);
        slices.push((i, l, body));
    }
    axis(&mut axes[3])?;
    // Resolve the wiring of the body source at a nonzero bias before
    // indexing any rows. Either orientation of the source is valid.
    let first = slices.iter().position(|&(_, _, b)| b != 0.).unwrap();
    slices.swap(0, first);
    let mut body_sign = None;
    let mut lut = Lut {
        axes,
        data: vec![],
        width: 0.,
        temp: 0.,
        nf: 0.,
        corner: src.name.clone(),
        info: String::new(),
    };
    let workers = threads(flags)?;
    let mut length_scale = 1.;
    for (i, (point, l, body)) in slices.into_iter().enumerate() {
        let mut deck = plan.point(point, &plan.models)?;
        inputs.extend(deck.inputs.iter().cloned());
        inputs.extend(deck.libraries.iter().cloned());
        let Some(sweep @ SourceSweep::Nested { .. }) = dc_sweep(&deck, flags)? else {
            return Err(Exit::Usage.error("LUT needs nested .dc VGS and VDS"));
        };
        sweep.set_start(&mut deck)?;
        let SourceSweep::Nested { inner, outer } = sweep else {
            unreachable!()
        };
        let reverse = inner.source.eq_ignore_ascii_case(&names[2]);
        if flags.contains_key("--lut-axes")
            && (!inner
                .source
                .eq_ignore_ascii_case(&names[if reverse { 2 } else { 1 }])
                || !outer
                    .source
                    .eq_ignore_ascii_case(&names[if reverse { 1 } else { 2 }]))
        {
            return Err(Exit::Usage.error("LUT sources do not match .dc"));
        }
        let c = dc_circuit(&deck, workers)?;
        let selected = flags
            .get("--instance")
            .map(|s| deck.element_name(s))
            .transpose()?;
        let native: Vec<_> = deck
            .elements()
            .iter()
            .filter(|e| crate::deck::osdi_instance(&deck, e))
            .collect();
        let candidates: Vec<_> = deck
            .elements()
            .iter()
            .filter(|e| {
                (e.kind == 'm' || crate::deck::osdi_instance(&deck, e))
                    && selected.is_none_or(|s| e.name.eq_ignore_ascii_case(s))
            })
            .collect();
        let [e] = candidates.as_slice() else {
            return Err(Exit::Usage.error("select one MOS with --instance"));
        };
        if deck.builtin_bsim4_instance(e) {
            return Err("BSIM4 device LUT requires bsim4_ecl.osdi".into());
        }
        let index = native.iter().position(|d| d.name == e.name);
        let polarity = op::model_polarity(&deck, e);
        let (source, bulk) = if e.kind == 'n' {
            let [_, _, s, b] = index
                .and_then(|k| c.osdi_mos_terminals(k))
                .ok_or("missing MOS terminal roles")?;
            (s, b)
        } else {
            let pin = |i: usize| {
                e.nodes
                    .get(i)
                    .and_then(|n| c.node(n))
                    .ok_or("missing MOS pin")
            };
            (pin(2)?, pin(3)?)
        };
        let attr = |key: &str| -> Result<Option<f64>> {
            let args = &e.args[1..];
            let value = args
                .iter()
                .rev()
                .filter_map(|s| s.split_once('='))
                .find(|(k, _)| *k == key)
                .map(|p| p.1)
                .or_else(|| {
                    args.as_chunks::<2>()
                        .0
                        .iter()
                        .rev()
                        .find(|p| p[0] == key)
                        .map(|p| p[1].as_str())
                });
            value.map(crate::expr::scalar).transpose()
        };
        let (m, small_signal_scale, mos1) = if let Some(k) = index {
            (c.osdi_width_multiplier(k)?, c.osdi_opvar_scale(k)?, None)
        } else {
            let mos = c.mos1_probe(&e.name).ok_or("missing MOS1 instance")?;
            (mos.model().multiplier, 1., Some(mos))
        };
        let w = attr("w")?.ok_or("LUT requires explicit instance width")? * 1e6 * m;
        let model = index
            .and_then(|k| c.osdi_model_info(k))
            .map(|info| info.name);
        let family = model.map(op::ModelFamily::classify);
        let length = attr("l")?;
        let matches_length = |mapped: f64| {
            length.is_none_or(|actual| (actual - mapped).abs() <= 1e-10 * mapped.abs())
        };
        if i == 0 {
            // M-card dimensions are already in metres. The mapped parameter
            // can be in metres too (e.g. l={len*1e6}) or in drawn units.
            // Choose one convention for the entire length axis.
            if e.kind == 'm' && !matches_length(l) {
                length_scale = deck.geometry_scale;
            }
            for value in &mut lut.axes[0] {
                *value = *value * length_scale * 1e6;
            }
            axis(&mut lut.axes[0])?;
        }
        let length_m = l * length_scale;
        if !matches_length(length_m) {
            return Err("mapped L does not match device length".into());
        }
        let l = length_m * 1e6;
        let nf = attr("nf")?.unwrap_or(1.);
        // The assembled MOS1 has already been referred to its operating
        // temperature. Use the same setup value as the solver for native models.
        let temp = match index {
            Some(k) => c.osdi_temperature_c(k),
            None => mos1.as_ref().and_then(|mos| mos.model().tnom),
        }
        .ok_or("missing MOS operating temperature")?
            + 273.15;
        if !(w.is_finite() && w > 0. && nf > 0. && temp > 0. && l > 0.) {
            return Err("invalid LUT geometry or temperature".into());
        }
        if i == 0 {
            lut.temp = temp;
            lut.width = w;
            lut.nf = nf;
            let overlap = match family {
                None => "included (MOS1 terminal capacitance)",
                Some(op::ModelFamily::Psp103) => "included (PSP103 terminal capacitance)",
                Some(op::ModelFamily::Bsim4Ecl) => "included (BSIM4 gate capacitance)",
                Some(_) => "model dependent (native CGG)",
            };
            lut.info = format!("Zams {} CGG overlap: {overlap}", e.name);
            let (vg, vd) = if reverse {
                (&outer, &inner)
            } else {
                (&inner, &outer)
            };
            for (j, a) in [(1, vg), (2, vd)] {
                lut.axes[j] = a
                    .values()?
                    .into_iter()
                    .map(|x| (x * polarity) + 0.)
                    .collect();
                axis(&mut lut.axes[j])?;
            }
            let size = lut
                .axes
                .iter()
                .fold(1usize, |n, a| n.saturating_mul(a.len()));
            if size > crate::limits::MAX_LUT_POINTS
                || lut.axes[0].len() * lut.axes[3].len() != count
            {
                return Err(
                    Exit::Usage.error("LUT requires a rectangular grid of at most 4000000 points")
                );
            }
            lut.data = vec![[f64::NAN; 9]; size];
        }
        if (w, temp, nf) != (lut.width, lut.temp, lut.nf) {
            return Err("LUT width, temperature or finger count changed".into());
        }
        // Apply polarity only to voltages the descriptor hasn't already normalized.
        let mut keys = ["id", "gm", "gds", "cgg", "vth", "vdsat"];
        let (vt_sign, sat_sign) = match family {
            Some(op::ModelFamily::Psp103) => {
                // Native cgg is intrinsic. Use the AC gate diagonal below.
                keys[3] = "";
                keys[5] = "vdss";
                (1., 1.)
            }
            Some(op::ModelFamily::Bsim4Ecl | op::ModelFamily::Bsim6) => (1., 1.),
            _ if model.is_some_and(|name| name.eq_ignore_ascii_case("bsimsoi_va")) => (1., 1.),
            _ if model.is_some_and(|name| name.eq_ignore_ascii_case("bsimbulk")) => (polarity, 1.),
            _ => (polarity, polarity),
        };
        nested_dc(
            &deck,
            &c,
            &[],
            &inner,
            &outer,
            &mut Table::default(),
            |_, p| {
                let (vg, vd) = if reverse {
                    (p.outer, p.inner)
                } else {
                    (p.inner, p.outer)
                };
                let vsb = polarity * (voltage(&p.x, source) - voltage(&p.x, bulk));
                let sign = *body_sign.get_or_insert_with(|| {
                    let sign = vsb.signum() * body.signum();
                    for v in &mut lut.axes[3] {
                        *v = sign * *v + 0.;
                    }
                    if sign < 0. {
                        lut.axes[3].reverse();
                    }
                    sign
                });
                let body = sign * body + 0.;
                if !vsb.is_finite() || (vsb - body).abs() > 1e-10 * body.abs().max(1.) {
                    return Err("mapped VSB does not match device source-to-body bias".into());
                }
                let mut slot = 0;
                for (axis, value) in lut
                    .axes
                    .iter()
                    .zip([l, vg * polarity + 0., vd * polarity + 0., body])
                    .rev()
                {
                    slot = slot * axis.len()
                        + axis
                            .binary_search_by(|v| v.total_cmp(&value))
                            .map_err(|_| "changed LUT axis")?;
                }
                let [id, gm, gds, cgg, vt, vdsat] = if let Some(k) = index {
                    // Request the physical drain current. PSP's ide refers
                    // to the active drain of a single copy in reverse mode.
                    let mut fields = c.dc_opvars(k, &p.x, keys)?;
                    // The terminal stamp includes overlaps, fringing and all
                    // parallel copies. Only descriptor outputs need scaling.
                    if c.osdi_use_mos_stamp(k, small_signal_scale)? {
                        let (caps, gm, gds) = c.osdi_mos_admittance(k, &p.x)?;
                        fields[1..4].copy_from_slice(&[Some(gm), Some(gds), Some(caps.cgg()?)]);
                    } else {
                        for value in fields[1..4].iter_mut().flatten() {
                            *value *= small_signal_scale;
                        }
                        if family == Some(op::ModelFamily::Psp103) {
                            fields[3] = Some(c.osdi_caps(k, &p.x)?.cgg()?);
                        }
                    }
                    let mut values = [0.; 6];
                    for (v, opt) in values.iter_mut().zip(fields) {
                        *v = opt.ok_or("missing MOS operating point field")?
                    }
                    let [id, gm, gds, cgg, vt, vdsat] = values;
                    [id, gm, gds, cgg, vt_sign * vt, sat_sign * vdsat]
                } else {
                    // Like oppoint, refer all three small-signal quantities to
                    // the outer pins. SPICE saves report intrinsic gm and gds.
                    let mos = mos1.as_ref().unwrap().sample(&p.x)?;
                    let point = mos.point;
                    [
                        mos.currents[0],
                        point.gm,
                        point.gds,
                        point.caps.cgg()?,
                        mos.vth,
                        point.vov.ok_or("missing MOS1 overdrive")?.max(0.),
                    ]
                };
                let id = polarity * id;
                let row = [id, gm, gds, cgg, vt, vt, vdsat, id / w, gm / (TAU * cgg)];
                if !lut.data[slot][0].is_nan() || row.iter().any(|v| !v.is_finite()) {
                    return Err("duplicate or nonfinite LUT sample".into());
                }
                lut.data[slot] = row;
                Ok(())
            },
        )?;
    }
    if lut.data.iter().any(|r| r[0].is_nan()) {
        return Err("incomplete LUT".into());
    }
    Ok(lut)
}

pub(super) fn run(flags: &Flags, corners: Vec<String>) -> Result<()> {
    json_format(flags).map_err(crate::usage_error)?;
    let path = Path::new(required(flags, "-o")?);
    let stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .ok_or("invalid output name")?;
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .ok_or("missing extension")?;
    let mut inputs = BTreeSet::new();
    if flags.contains_key("--op-info") {
        return Err(Exit::Usage.error("LUT export does not accept --op-info"));
    }
    if outcome::json() {
        outcome::report().threads = Some(threads(flags)?);
    }
    let mut files = vec![];
    for (i, mut src) in campaign::parse_corners(flags, corners)?
        .into_iter()
        .enumerate()
    {
        if src.flags.contains_key("--corner") {
            src.flags.insert("--campaign".into(), String::new());
        }
        let lut = collect(&src, &mut inputs)?;
        let dest = if i == 0 {
            path.to_owned()
        } else {
            path.with_file_name(format!("{stem}_{}.{ext}", src.name))
        };
        if ext == "mat" {
            files.push((dest, mat::encode(&lut, stem)))
        } else if ext == "npy" {
            let (array, json) = mat::numpy(&lut);
            files.push((dest.with_extension("axes.json"), json.into_bytes()));
            files.push((dest, array));
        } else {
            return Err(Exit::Usage.error("expected .mat or .npy"));
        }
    }
    for (path, _) in &files {
        if inputs.contains(&publish::regular_output_path(path).map_err(outcome::output)?) {
            return Err("LUT output aliases input".into());
        }
    }
    for (path, data) in files {
        publish::write_atomic_synced(&path, &data).map_err(outcome::output)?;
        outcome::artifact(&path, &path, true).map_err(outcome::output)?;
    }
    Ok(())
}
