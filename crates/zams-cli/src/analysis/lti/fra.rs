use super::*;
use crate::outcome::Exit;
use zams_solve::fra::FraOptions;

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
    freqs: &[f64],
) -> Result<()> {
    let probe = stb_probe(deck, flags)?;
    let period = flags
        .get("--period")
        .map(|s| crate::periodic::forced_period(s))
        .transpose()?;
    let circuit = circuit(deck)?;
    if circuit.has_discrete_switches() && period.is_none() {
        return Err("switched FRA requires --period".into());
    }
    let reference = |key: &str| -> Result<_> {
        match flags.get(key).map(String::as_str) {
            None | Some("0") => Ok(GROUND),
            Some(name) => circuit
                .probe_node(name)
                .ok_or_else(|| format!("unknown Kelvin reference {name}").into()),
        }
    };
    let value = |key: &str, default: f64| -> Result<_> {
        let v = if flags.contains_key(key) {
            scalar(flags, key)?
        } else {
            default
        };
        if v <= 0. || !v.is_finite() {
            return Err(format!("{key} must be finite and positive").into());
        }
        Ok(v)
    };
    let tolerance = value("--linearity-tol", 0.01)?;
    let options = FraOptions {
        references: [reference("--ret-ref")?, reference("--drv-ref")?],
        volts: value("--fra-volts", 1e-3)?,
        amps: value("--fra-amps", 1e-6)?,
        period,
        workers,
        max_newton: flags
            .get("--max-newton")
            .map_or(Ok(10), |s| crate::integer(s))?,
    };
    let config = if let Some(t) = period {
        crate::periodic::forced_config(deck, t, flags)?
    } else {
        let h = 1. / (256. * freqs.iter().copied().fold(0., f64::max));
        zams_solve::Config {
            adaptive: false,
            max_step: h,
            initial_step: h,
            method: zams_solve::Method::TrBdf2,
            ..Default::default()
        }
    };
    if config.method != zams_solve::Method::TrBdf2
        || flags.get("--method").is_some_and(|s| s != "trbdf2")
    {
        return Err("FRA requires TR-BDF2".into());
    }
    let resistance = deck.resistances(&circuit)?;
    let sim = resistance
        .start(circuit, config, vec![])
        .map_err(crate::outcome::execution)?;
    let points = sim
        .fra(freqs, probe, options)
        .map_err(crate::periodic::event_error)?;
    table.columns(
        [
            "frequency_hz",
            "tv_real",
            "tv_imag",
            "tian_real",
            "tian_imag",
            "directed_real",
            "directed_imag",
            "linearity_error",
        ]
        .map(String::from),
    )?;
    for p in points {
        let exit = if p.linearity_error > tolerance {
            Exit::Inconclusive
        } else {
            Exit::Ok
        };
        let mut check = crate::outcome::Check::new(
            format!("half amplitude at {} Hz", p.frequency_hz),
            "fra_linearity",
            exit,
        );
        check.value = Some(p.linearity_error);
        check.max = Some(tolerance);
        if exit != Exit::Ok {
            writeln!(
                table.diagnostics,
                "INCONCLUSIVE: FRA half-amplitude disagreement at {} Hz",
                p.frequency_hz
            )?;
        }
        crate::outcome::check(check);
        table.numeric_row(
            [
                p.frequency_hz,
                p.voltage.re,
                p.voltage.im,
                p.tian.re,
                p.tian.im,
                p.directed.re,
                p.directed.im,
                p.linearity_error,
            ]
            .map(Some),
        );
    }
    Ok(())
}
