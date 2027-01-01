//! Fundamental power at the DUT reference planes on a harmonically terminated orbit.
use super::super::hb::{differential, driven_error};
use super::{Circuit, Flags, LoadedDeck, Node, Result, Sweep, Table, Z};
use crate::{expr::scalar, outcome};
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

fn harmonic_loads(list: Option<&str>, k: usize) -> Result<BTreeMap<usize, Z>> {
    let mut loads = BTreeMap::new();
    if let Some(list) = list {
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
    let dbm = super::fixed_dbm(flags)?;
    sweep.load_pull(
        dbm,
        &points,
        flags.get("--harmonic-loads").map(String::as_str),
        None,
        |p| {
            table.numeric_row([
                Some(p.gamma.re),
                Some(p.gamma.im),
                Some(p.output),
                Some(p.input),
                Some(p.available),
                Some(p.dc),
                p.pae,
                p.pae_available,
            ]);
        },
    )
}

pub(in crate::analysis) struct Power {
    pub gamma: Z,
    pub output: f64,
    pub input: f64,
    pub available: f64,
    pub dc: f64,
    pub pae: Option<f64>,
    pub pae_available: Option<f64>,
    pub rail: Option<f64>,
    pub efficiency: Option<f64>,
}

// The collector/drain supply is one named voltage branch. PAE still charges
// the entire DUT, including base/gate bias and any absorbing DC sources.
fn rail_branch(deck: &LoadedDeck, c: &Circuit, name: &str) -> Result<(Node, f64)> {
    let source = deck.element_name(name)?;
    let v = deck
        .elements()
        .iter()
        .find(|e| e.kind == 'v' && e.name.eq_ignore_ascii_case(source))
        .ok_or_else(|| format!("expected independent DC voltage supply {name}"))?;
    let branch = c
        .branch(&v.name)
        .ok_or_else(|| format!("unknown branch {name}"))?;
    Ok((branch, -dc_value(name, &v.args)?))
}

// Both the ideal harmonic tuner and a physical impedance must use the
// driven orbit for the accepted input and the independent DC sources.
struct Meter {
    bias: BiasPower,
    rail: Option<(Node, f64)>,
    input: [Node; 2],
    rs: f64,
    peak: f64,
    available: f64,
}

impl Meter {
    fn bind(
        sweep: &Sweep<'_>,
        tone: &super::Tone,
        supply: Option<&str>,
        drive: (f64, f64, f64),
    ) -> Result<Self> {
        let (_, available, peak) = drive;
        Ok(Self {
            bias: BiasPower::bind(sweep.deck, &tone.circuit)?,
            rail: supply
                .map(|name| rail_branch(sweep.deck, &tone.circuit, name))
                .transpose()?,
            input: tone.input,
            rs: sweep.rs,
            available,
            peak,
        })
    }

    fn measure(&self, bins: &[Vec<Z>], g: Z, pout: f64) -> Result<Power> {
        let [ip, inn] = self.input;
        let (peak, available) = (self.peak, self.available);
        let vin = differential(&bins[1], ip, inn);
        // The positive-frequency coefficient of the open-circuit sine is -j Vpeak/2.
        let iin = (Z::new(0., -0.5 * peak) - vin) * self.rs.recip();
        let pin = 2. * (vin * iin.conj()).re;
        let (net_dc, gross_dc) = self.bias.supplied(&bins[0]);
        if [pin, pout, net_dc, gross_dc].iter().any(|v| !v.is_finite()) {
            return Err("non-finite load-pull power".into());
        }
        // A floating reference or cancelling supplies can leave only roundoff in net DC.
        let dc_floor = 64.0 * f64::EPSILON * gross_dc.max(pout.abs()).max(pin.abs()).max(available);
        let percent = |power: f64, dc: f64| -> Result<Option<f64>> {
            if dc <= dc_floor {
                return Ok(None);
            }
            let value = (power / dc) * 100.;
            if !value.is_finite() {
                return Err("non-finite load-pull efficiency".into());
            }
            Ok(Some(value))
        };
        let rail = self
            .rail
            .map(|(branch, v)| v * differential(&bins[0], branch, GROUND).re);
        Ok(Power {
            gamma: g,
            output: pout,
            input: pin,
            available,
            dc: net_dc,
            pae: percent(pout - pin, net_dc)?,
            pae_available: percent(pout - available, net_dc)?,
            rail,
            efficiency: percent(pout, rail.unwrap_or_default())?,
        })
    }
}

impl Sweep<'_> {
    pub(in crate::analysis) fn load_pull(
        &self,
        dbm: f64,
        points: &[Z],
        harmonics: Option<&str>,
        supply: Option<&str>,
        mut emit: impl FnMut(Power),
    ) -> Result<()> {
        let k = self.hb_harmonics.ok_or("load-pull requires an HB grid")?;
        let mut gamma = vec![Z::default(); k];
        for (h, load) in harmonic_loads(harmonics, k)? {
            gamma[h - 1] = load;
        }
        let drive = super::drive_power(dbm, self.rs)?;
        let mut tone = self.tone(drive.2, None)?;
        self.power_readout(&mut tone)?;
        tone.circuit.set_osdi_workers(self.workers);
        let meter = Meter::bind(self, &tone, supply, drive)?;
        let [op, on] = tone.output;
        for &g in points {
            gamma[0] = g;
            let loaded = tone
                .circuit
                .harmonic_balance_load_pull(self.f1, (op, on), self.rl, &gamma)
                .map_err(|e| {
                    let e = driven_error(e);
                    outcome::classify(e.as_ref())
                        .error(format!("load-pull at Gamma ({}, {}): {e}", g.re, g.im))
                })?;
            tone.resistances.check_hb(&loaded.orbit)?;
            let bins = &loaded.orbit.harmonics;
            let vout = differential(&bins[1], op, on);
            let pout = 2. * (vout * loaded.load_current[1].conj()).re;
            emit(meter.measure(bins, g, pout)?);
        }
        Ok(())
    }

    // Realize R+jX at F1 as passive series C, L, R. The capacitor opens
    // the DC path. Equal reactances R at X=0 give a loaded Q of one.
    // The full circuit defines harmonic loads and a broadband tangent
    // for the same Floquet stability check as other driven HB orbits.
    pub(in crate::analysis) fn impedance(&self, dbm: f64, z: Z, supply: &str) -> Result<Power> {
        let k = self
            .hb_harmonics
            .ok_or("impedance sweep requires an HB grid")?;
        let w = std::f64::consts::TAU * self.f1;
        let l = (z.re + z.im.max(0.)) / w;
        let c = (w * (z.re + (-z.im).max(0.))).recip();
        if [z.re, l, c]
            .iter()
            .any(|&v| v <= 0. || !v.is_normal() || !v.recip().is_finite())
        {
            return Err("unrepresentable series RLC termination".into());
        }
        let reference = Z::new(self.rl, 0.);
        let g = (z - reference) / (z + reference);
        if !g.is_finite() || g.abs() >= 1. {
            return Err("unrepresentable passive load reflection".into());
        }
        let drive = super::drive_power(dbm, self.rs)?;
        let mut b = self.deck.builder()?;
        let [op, on] = self.deck.rf.analyzed_ports()[1]
            .pins
            .each_ref()
            .map(|name| b.node(name));
        let mid = b.node(" RF tuning inductor");
        let load = b.node(" RF termination");
        b.capacitor(op, mid, c);
        b.inductor(mid, load, l);
        b.resistor(load, on, z.re);
        let mut tone = self.tone_with_builder(drive.2, None, b)?;
        self.power_readout(&mut tone)?;
        tone.circuit.set_osdi_workers(self.workers);
        let meter = Meter::bind(self, &tone, Some(supply), drive)?;
        let hb = tone.circuit.harmonic_balance(self.f1, k).map_err(|e| {
            let e = driven_error(e);
            outcome::classify(e.as_ref()).error(format!("load ({}, {}) ohm: {e}", z.re, z.im))
        })?;
        tone.resistances.check_hb(&hb)?;
        let v = differential(&hb.harmonics[1], load, on);
        // The resistor dissipates all real load power. Include both ±F1 bins.
        let wave = v.abs() / z.re.sqrt();
        meter.measure(&hb.harmonics, g, 2. * wave * wave)
    }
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
