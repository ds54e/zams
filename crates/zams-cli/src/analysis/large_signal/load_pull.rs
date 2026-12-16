//! Fundamental power at the DUT reference planes on a harmonically terminated orbit.
use super::super::hb::differential;
use super::{Circuit, Flags, LoadedDeck, Node, Result, Sweep, Table, Z};
use crate::expr::scalar;
use std::collections::BTreeMap;
use zams_solve::GROUND;

pub(super) fn reflection(value: &str) -> Result<Z> {
    let value = value.trim();
    let z = if let Some((re, im)) = value.split_once(',') {
        Z::new(scalar(re.trim())?, scalar(im.trim())?)
    } else if let Some(imag) = value.strip_suffix('j') {
        // Exponent signs belong to the component, e.g. -1e-2+3e-3j.
        let split = imag
            .as_bytes()
            .windows(2)
            .position(|w| matches!(w[1], b'+' | b'-') && !matches!(w[0], b'e' | b'E'));
        let (re, im) = split.map_or(("0", imag), |i| imag.split_at(i + 1));
        Z::new(
            scalar(re)?,
            match im {
                "" | "+" => 1.,
                "-" => -1.,
                _ => scalar(im)?,
            },
        )
    } else {
        Z::new(scalar(value)?, 0.)
    };
    if !z.on_closed_unit_disk() {
        return Err(format!("Gamma {value} must be finite and on the closed unit disk").into());
    }
    Ok(z)
}

fn harmonic_loads(flags: &Flags, k: usize) -> Result<BTreeMap<usize, Z>> {
    let mut loads = BTreeMap::new();
    if let Some(list) = flags.get("--harmonic-loads") {
        for entry in list.split(';') {
            let (h, value) = entry.split_once(':').ok_or("expected harmonic:Gamma")?;
            let h: usize = crate::integer(h.trim())?;
            if !(2..=k).contains(&h) {
                return Err(format!("load harmonic {h} outside 2..={k}").into());
            }
            if loads.insert(h, reflection(value)?).is_some() {
                return Err(format!("duplicate load at harmonic {h}").into());
            }
        }
    }
    Ok(loads)
}

// Each independent source contributes -Vdc * Idc using passive sign convention.
// Bind the fixed factor and its conjugate voltage or branch-current unknowns once.
struct BiasPower {
    sources: Vec<(f64, Node, Node)>,
    ports: Vec<(f64, f64, Node, Node)>,
}

fn dc_value(name: &str, args: &[String]) -> Result<f64> {
    crate::deck::dc_source_value(args)
        .ok_or_else(|| format!("load-pull bias source {name} requires a DC value").into())
}

impl BiasPower {
    fn bind(deck: &LoadedDeck, circuit: &Circuit) -> Result<Self> {
        let node = |name: &str| {
            circuit
                .node(name)
                .ok_or_else(|| format!("unknown node {name}"))
        };
        let mut sources = Vec::new();
        for e in deck
            .elements()
            .iter()
            .filter(|e| matches!(e.kind, 'v' | 'i'))
        {
            let value = dc_value(&e.name, &e.args)?;
            if value == 0. {
                continue;
            }
            let (p, n) = if e.kind == 'v' {
                (
                    circuit
                        .branch(&e.name)
                        .ok_or_else(|| format!("unknown branch {}", e.name))?,
                    GROUND,
                )
            } else {
                (node(&e.nodes[0])?, node(&e.nodes[1])?)
            };
            sources.push((-value, p, n));
        }
        let mut ports = Vec::new();
        for port in deck.rf.ports.iter().filter(|p| p.dc != 0.) {
            ports.push((port.dc, port.z0, node(&port.pins[0])?, node(&port.pins[1])?));
        }
        Ok(Self { sources, ports })
    }

    fn supplied(&self, dc: &[Z]) -> (f64, f64) {
        let sources = self
            .sources
            .iter()
            .map(|&(value, p, n)| value * differential(dc, p, n).re);
        let ports = self
            .ports
            .iter()
            .map(|&(bias, r, p, n)| bias * ((bias - differential(dc, p, n).re) / r));
        sources.chain(ports).fold((0., 0.), |(net, gross), power| {
            (net + power, gross + power.abs())
        })
    }
}

pub(super) fn run(sweep: &Sweep<'_>, flags: &Flags, table: &mut Table) -> Result<()> {
    let inline = flags.get("--load-pull").filter(|s| !s.is_empty());
    if inline.is_some() && flags.contains_key("--gamma") {
        return Err("supply the Gamma list once, with --load-pull or --gamma".into());
    }
    let points = inline
        .or_else(|| flags.get("--gamma"))
        .map_or("0", String::as_str)
        .split(';')
        .map(reflection)
        .collect::<Result<Vec<_>>>()?;
    let k = sweep.hb_harmonics.ok_or("load-pull requires an HB grid")?;
    let mut gamma = vec![Z::default(); k];
    for (h, load) in harmonic_loads(flags, k)? {
        gamma[h - 1] = load;
    }
    let (_, available, peak) = super::fixed_drive(flags, sweep.rs)?;
    let tone = sweep.tone(peak, None)?;
    tone.circuit.set_osdi_workers(sweep.workers);
    let bias = BiasPower::bind(sweep.deck, &tone.circuit)?;
    let [op, on] = tone.output;
    let [ip, inn] = tone.input;
    table.columns(
        [
            "gamma_re",
            "gamma_im",
            "p_out_w",
            "p_in_w",
            "p_avail_w",
            "p_dc_w",
            "pae_delivered",
            "pae_available",
        ]
        .map(String::from),
    )?;
    for g in points {
        gamma[0] = g;
        let loaded = tone
            .circuit
            .harmonic_balance_load_pull(sweep.f1, (op, on), sweep.rl, &gamma)
            .map_err(|e| format!("load-pull at Gamma ({}, {}): {e}", g.re, g.im))?;
        tone.resistances.check_hb(&loaded.orbit)?;
        let bins = &loaded.orbit.harmonics;
        let vout = differential(&bins[1], op, on);
        let pout = 2. * (vout * loaded.load_current[1].conj()).re;
        let vin = differential(&bins[1], ip, inn);
        // The positive-frequency coefficient of the open-circuit sine is -j Vpeak/2.
        let iin = (Z::new(0., -0.5 * peak) - vin) * sweep.rs.recip();
        let pin = 2. * (vin * iin.conj()).re;
        let (net_dc, gross_dc) = bias.supplied(&bins[0]);
        if [pin, pout, net_dc, gross_dc].iter().any(|v| !v.is_finite()) {
            return Err("non-finite load-pull power".into());
        }
        // A floating reference or cancelling supplies can leave only roundoff in net DC.
        let dc_floor = 64.0 * f64::EPSILON * gross_dc.max(pout.abs()).max(pin.abs()).max(available);
        let pae = |input| -> Result<String> {
            if net_dc <= dc_floor {
                return Ok(table.missing().into());
            }
            let percent: f64 = ((pout - input) / net_dc) * 100.;
            if !percent.is_finite() {
                return Err("non-finite load-pull PAE".into());
            }
            Ok(percent.to_string())
        };
        table.row(&format!(
            "{},{},{pout},{pin},{available},{net_dc},{},{}",
            g.re,
            g.im,
            pae(pin)?,
            pae(available)?
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reflection_resolves_the_rounded_unit_circle_boundary() {
        let x = 1_f64.next_down();
        let y = 2_f64.powi(-26);
        assert!(reflection(&format!("{x},{y}")).is_err());
        assert!(reflection(&format!("{x},{}", y.next_down())).is_ok());
        assert!(reflection("1,1e-300").is_err());
        assert!(reflection("-1").is_ok());
    }

    #[test]
    fn reflection_components_use_spice_scales() {
        for value in ["250m,-50m", ".25-50Mj", "25e-5k-5e4uj"] {
            assert_eq!(reflection(value).unwrap(), Z::new(0.25, -0.05));
        }
        assert_eq!(reflection("500m").unwrap(), Z::new(0.5, 0.));
        assert!(reflection("1e308k,0").is_err());
    }

    #[test]
    fn gross_dc_counts_absorbed_and_supplied_power_before_cancellation() {
        let bias = BiasPower {
            sources: vec![(2., Node(0), GROUND), (-1., Node(1), GROUND)],
            ports: vec![(2., 1., Node(1), GROUND)],
        };
        let dc = [Z::new(3., 0.), Z::new(3., 0.)];
        // Source powers +6 W and -3 W, port power -2 W.
        assert_eq!(bias.supplied(&dc), (1., 11.));
    }

    #[test]
    fn bias_sources_require_a_single_dc_value() {
        let value =
            |args: &[&str]| dc_value("v1", &args.iter().map(|v| (*v).into()).collect::<Vec<_>>());
        assert_eq!(value(&["1"]).unwrap(), 1.);
        assert_eq!(value(&["DC", "2"]).unwrap(), 2.);
        for args in [&[][..], &["ac", "1"], &["dc", "0", "ac", "1"]] {
            assert!(value(args).is_err());
        }
    }
}
