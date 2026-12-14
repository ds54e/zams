//! Common-random-number X4 transient paths, including sampling and reset noise.
use super::{parallel, WitnessDeck, DIMS, STROBES};
use crate::{parse_spice_str, Config, Method, Result};
use zams_solve::{Simulator, Source, SpiceDeck, GROUND};

const PATHS: usize = 16;
const INPUT_DITHER: f64 = 1e-5;

fn trace(deck: &SpiceDeck, seed: Option<u64>) -> Result<[f64; 4]> {
    let mesh = deck.transient_config()?.max_step.min(10e-12);
    let config = Config {
        method: Method::SpiceTrap,
        adaptive: false,
        initial_step: 2. * mesh,
        max_step: 2. * mesh,
        white_noise_seed: seed,
        ..deck.transient_config()?
    };
    // Align a zero-current PWL mesh with every source edge and strobe. A
    // SpiceTrap restart there integrates the X4 charge increment implicitly,
    // damping parasitic trapezoidal ringing on the stiff PSP103 internal nodes.
    let circuit = unsafe { deck.build_circuit()? };
    let mut marks = vec![(0., 0.)];
    let mut start = 0.;
    for at in STROBES {
        while start < at {
            let stop = circuit.next_break(start).unwrap_or(at).min(at);
            let steps = ((stop - start) / mesh).ceil() as usize;
            for i in 1..steps {
                marks.push((start + (stop - start) * (i as f64 / steps as f64), 0.));
            }
            marks.push((stop, 0.));
            start = stop;
        }
    }
    let mut builder = unsafe { deck.circuit_builder()? };
    builder.current(GROUND, GROUND, Source::Pwl(marks));
    let mut sim = Simulator::new(builder.build()?, config, vec![], true)?;
    let p = sim
        .circuit
        .node("xafe.xcomp.qp")
        .ok_or("missing comparator node xafe.xcomp.qp")?;
    let n = sim
        .circuit
        .node("xafe.xcomp.qn")
        .ok_or("missing comparator node xafe.xcomp.qn")?;
    let mut values = [0.; 4];
    for (out, time) in values.iter_mut().zip(STROBES) {
        sim.advance(time)
            .map_err(|e| format!("thermal trace at {:.6e} s: {e}", sim.time))?;
        *out = sim.voltage(p) - sim.voltage(n);
    }
    Ok(values)
}

pub(super) fn input_sigma(template: &WitnessDeck, workers: usize) -> Result<f64> {
    let nominal = template.render(&[0.; DIMS], 1.);
    // Put an ideal series source at the original PWL drive so both input
    // levels move by the same known voltage, through the actual sample switch.
    let card = "v.vvin vin_ext 0 ";
    if nominal.lines().filter(|l| l.starts_with(card)).count() != 1
        || nominal.contains("dbeta_input_drive")
    {
        return Err("expected a unique input source on vin_ext".into());
    }
    let shifted = nominal.replace(
        card,
        "V_dbeta_offset vin_ext dbeta_input_drive 0\nv.vvin dbeta_input_drive 0 ",
    );
    let mut deck = parse_spice_str(&shifted, None)?;
    deck.set_dc_source("v_dbeta_offset", INPUT_DITHER)?;
    let plus = trace(&deck, None)?;
    deck.set_dc_source("v_dbeta_offset", -INPUT_DITHER)?;
    let minus = trace(&deck, None)?;
    let deck = parse_spice_str(&nominal, None)?;
    let samples = parallel(PATHS, workers, |paths| {
        paths
            .map(|i| trace(&deck, Some(0x4832_0000 + i as u64)))
            .collect()
    })?;
    let mut worst = 0_f64;
    for mode in 0..4 {
        let gain = (plus[mode] - minus[mode]) / (2. * INPUT_DITHER);
        let mean = samples.iter().map(|s| s[mode]).sum::<f64>() / PATHS as f64;
        let variance = samples
            .iter()
            .map(|s| (s[mode] - mean).powi(2))
            .sum::<f64>()
            / (PATHS - 1) as f64;
        let input = variance.sqrt() / gain.abs();
        if !input.is_finite() {
            return Err("non-finite input-referred thermal noise".into());
        }
        worst = worst.max(input);
    }
    Ok(worst)
}
