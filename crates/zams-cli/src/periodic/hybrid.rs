use super::*;
use zams_solve::{
    adjoint::{Event, GuardId},
    floquet::{HybridOrbit, ThresholdNoise},
    Logic,
};

fn thresholds(flags: &BTreeMap<String, String>, circuit: &Circuit) -> Result<Vec<ThresholdNoise>> {
    let Some(list) = flags.get("--threshold-noise") else {
        return Ok(vec![]);
    };
    list.split(',')
        .map(|spec| {
            let (name, sample) = spec.split_once('=').ok_or("expected S1=VRMS@BWHZ")?;
            let (rms, bw) = sample
                .split_once('@')
                .ok_or("threshold noise requires both RMS and bandwidth")?;
            let index = circuit
                .switch_index(name.trim())
                .ok_or_else(|| format!("unknown threshold switch {name}"))?;
            Ok(ThresholdNoise {
                guard: GuardId::Switch(index),
                rms_v: scalar(rms)?,
                bandwidth_hz: scalar(bw)?,
            })
        })
        .collect()
}

pub(super) fn run(
    out: impl std::io::Write,
    deck: &LoadedDeck,
    flags: &BTreeMap<String, String>,
    pnoise: bool,
    sim: &Simulator,
    cfg: Shooting,
    section: (GuardId, Logic),
) -> Result<()> {
    if [
        "--readout",
        "--top-k",
        "--sens",
        "--jitter-band",
        "--stop",
        "--scale",
        "--points",
    ]
    .iter()
    .any(|k| flags.contains_key(*k))
        || noise::flicker(deck, flags, "pnoise", false)?
    {
        return Err(
            "event PNoise supports white timing diffusion and independent threshold samples only"
                .into(),
        );
    }
    let sources = thresholds(flags, &sim.circuit)?;
    let orbit = HybridOrbit::shoot(sim, cfg, section).map_err(crate::outcome::execution)?;
    deck.resistances(&sim.circuit)?
        .check_orbit(orbit.tape.samples())?;
    let t0 = orbit.tape.samples().next().unwrap().0;
    let period = orbit.period;
    let f0 = period.recip();
    let c_th = orbit.threshold_variance(&sources)? / period;
    let timing = pnoise
        .then(|| orbit.timing_noise(&sources))
        .transpose()
        .map_err(crate::outcome::execution)?;
    eprintln!("STABLE period_s={period:.15e} f0_hz={f0:.15e} border_error={:.15e} threshold_diffusion_s={c_th:.15e}",orbit.border_error);
    let mut table = crate::analysis::Table::for_flags(flags)?;
    if let Some((diffusion, sigma_dt)) = timing {
        table.columns(
            "offset_hz,l_dbc_per_hz,f0_hz,diffusion_s,sigma_dT_s,threshold_diffusion_s"
                .split(',')
                .map(String::from),
        )?;
        let offsets = noise_grid(deck, flags)?;
        let radius = orbit.multipliers.iter().map(|m| m.abs()).fold(0., f64::max);
        let decay = -radius.ln() * f0 / std::f64::consts::TAU;
        if offsets.iter().any(|&df| df > decay) {
            table.phase_warning = Some(format!("Phase noise offset exceeds the slowest transverse Floquet decay rate ({decay:e} Hz). Event spectra include section dynamics. Device sigma_dT_s uses zero-offset diffusion and may misestimate jitter."));
        }
        for df in offsets {
            let level = if decay < 0.5 * f0 {
                orbit.phase_noise_level(diffusion, &sources, df)?
            } else {
                diffusion.l_dbc_per_hz(df)?
            };
            let db = if table.json && level == f64::NEG_INFINITY {
                "null".into()
            } else {
                format!("{level:.15e}")
            };
            table.row_fmt(format_args!(
                "{df:.15e},{db},{f0:.15e},{:.15e},{:.15e},{c_th:.15e}",
                diffusion.c, sigma_dt
            ));
        }
    } else if let Some(probe) = flags.get("--probe") {
        let pair = deck.resolve_pair(probe, &sim.circuit)?;
        return write_pss(
            out,
            flags,
            probe.clone(),
            orbit
                .tape
                .samples()
                .map(|(t, x)| (t - t0, voltage_difference(x, pair))),
        );
    } else {
        table.columns("event,switch_index,time_s,period_s,dt_dv_s_per_v,norm_before,norm_after,threshold_diffusion_s".split(',').map(String::from))?;
        for e in &orbit.events {
            let Event::Guard {
                id: GuardId::Switch(index),
                ..
            } = orbit.tape.path().events[e.index]
            else {
                return Err("expected switch guard".into());
            };
            table.row_fmt(format_args!(
                "{},{index},{:.15e},{period:.15e},{:.15e},{:.15e},{:.15e},{c_th:.15e}",
                e.index,
                e.time - t0,
                e.threshold_weight,
                e.normalization[0],
                e.normalization[1]
            ));
        }
    }
    table.write(out)
}
