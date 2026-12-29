use super::*;
use zams_solve::oscillator::{pulling_spectrum, vswr_point};

pub(super) fn run(deck: &LoadedDeck, flags: &Flags, out: impl std::io::Write) -> Result<()> {
    let get = |key: &str| flags.get(key).ok_or_else(|| format!("missing {key}"));
    let workers = crate::analysis::threads(flags)?;
    let mut table = Table::for_flags(flags)?;
    let load = ["--vswr", "--load-port", "--points"]
        .iter()
        .any(|k| flags.contains_key(*k));
    let injection = ["--inject", "--inject-amps", "--inject-hz"]
        .iter()
        .any(|k| flags.contains_key(*k));
    if load && injection {
        return Err("select either VSWR or injection".into());
    }
    if load {
        let vswr = scalar(get("--vswr")?)?;
        let points: usize = crate::integer(get("--points")?)?;
        if points == 0 {
            return Err("expected positive --points".into());
        }
        // Even a single angle can require both a matched and a loaded orbit.
        if flags.contains_key("--ppv-out") {
            return Err(crate::Exit::Usage
                .error("--ppv-out requires one orbit and cannot be combined with --vswr"));
        }
        let port = &deck.rf.ports[deck.rf.oscillator_load.ok_or("missing --load-port")?];
        let fund = fundamental(deck, flags)?;
        table.columns(
            "angle_deg,gamma_re,gamma_im,f0_hz,delta_hz,load_power_w"
                .split(',')
                .map(String::from),
        )?;
        let point = |s, angle| -> Result<_> {
            vswr_point(port.z0, s, angle, fund, |load| {
                let mut builder = deck.builder()?;
                let [p, n] = port.pins.each_ref().map(|name| builder.node(name));
                load.stamp(&mut builder, (p, n));
                let circuit = deck.finish_circuit(builder)?;
                let (_, hb, _) = autonomous::solve(
                    deck,
                    &circuit,
                    flags,
                    workers,
                    &mut std::io::stderr().lock(),
                )?;
                Ok((circuit, hb, (p, n)))
            })
        };
        let matched = point(1., 0.)?;
        for i in 0..points {
            let angle = 360. * i as f64 / points as f64;
            let v = if vswr == 1. {
                matched
            } else {
                point(vswr, angle)?
            };
            table.row_fmt(format_args!(
                "{angle},{},{},{},{},{}",
                v.gamma.re,
                v.gamma.im,
                v.frequency_hz,
                v.frequency_hz - matched.frequency_hz,
                v.power_w
            ));
        }
    } else {
        let (p, n) = get("--inject")?
            .split_once(',')
            .ok_or("expected --inject P,N")?;
        let peak = scalar(get("--inject-amps")?)?;
        let hz = scalar(get("--inject-hz")?)?;
        let circuit = deck.circuit()?;
        let node = |s: &str| {
            circuit
                .probe_node(s.trim())
                .ok_or_else(|| format!("unknown injection node {s}"))
        };
        let pins = (node(p)?, node(n)?);
        let (_, hb, _) = autonomous::solve(
            deck,
            &circuit,
            flags,
            workers,
            &mut std::io::stderr().lock(),
        )?;
        let half = circuit.lock_half_range(&hb, pins, 1, peak)?;
        let f0 = hb.frequency_hz;
        let locked = usize::from((f0 - hz).abs() <= half);
        table.columns(
            "f0_hz,inject_hz,half_range_hz,locked,line_hz,amplitude,power_fraction"
                .split(',')
                .map(String::from),
        )?;
        for (f, a) in pulling_spectrum(1, f0, hz, half)? {
            table.row_fmt(format_args!("{f0},{hz},{half},{locked},{f},{a},{}", a * a));
        }
    }
    table.write(out)
}
