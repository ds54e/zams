//! Finite-amplitude, equal-tone intercepts and fixed-wanted blocker sweeps.
use super::super::hb::driven_error;
use super::{cubic_slope, summary, Flags, Result, Sweep, Table};
use crate::{deck::LoadedDeck, devices::Extra, expr::Expr};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{QpLattice, SpiceDeck, GROUND};

const PRODUCTS: [(i32, i32); 6] = [(1, 0), (0, 1), (2, -1), (-1, 2), (3, -2), (-2, 3)];

// A constant voltage offset on a capacitively isolated group contributes
// only constant stored charge. Remove it before sampling the torus: rounding
// the small RF waveform on top of the offset can swamp the IM3 coefficients.
// Keep the original bias wherever a port or a control observes the group.
fn centered_bias(deck: &LoadedDeck) -> Result<Option<SpiceDeck>> {
    if !deck.typed.is_empty()
        || !deck.nports.is_empty()
        || deck.parasitics.is_some()
        || !deck.rf.lines.is_empty()
        || !deck.ic.is_empty()
        || !deck.elements().iter().any(|e| e.kind == 'c')
    {
        return Ok(None);
    }
    let mut fixed = BTreeSet::from(["0".to_owned(), "gnd".to_owned()]);
    for port in &deck.rf.ports {
        fixed.extend(port.pins.clone());
    }
    let mut links: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    let mut connect = |p, n| {
        links.entry(p).or_default().push(n);
        links.entry(n).or_default().push(p);
    };
    let mut supplies = BTreeMap::new();
    for e in deck.elements() {
        match e.kind {
            'c' if e.args.len() == 1 => (),
            'v' if e.nodes[1] == "0" => {
                if supplies
                    .insert(e.nodes[0].as_str(), e.name.as_str())
                    .is_some()
                {
                    return Ok(None);
                }
            }
            'r' | 'l' => connect(&e.nodes[0], &e.nodes[1]),
            _ => return Ok(None),
        }
    }
    for (device, _) in &deck.extra {
        let Extra::Behavior { p, n, expr, .. } = device else {
            return Ok(None);
        };
        connect(p, n);
        expr.clone().bind(&mut |input| {
            if let Expr::Voltage(p, n) = input {
                fixed.extend([p.clone(), n.clone()]);
            }
            Ok(input.clone())
        })?;
    }
    let mut base = None;
    let mut seen = BTreeSet::new();
    for (&root, &name) in &supplies {
        if seen.contains(root) {
            continue;
        }
        let mut pending = vec![root];
        let mut isolated = true;
        while let Some(node) = pending.pop() {
            if !seen.insert(node) {
                continue;
            }
            if fixed.contains(node) || (node != root && supplies.contains_key(node)) {
                isolated = false;
            }
            if let Some(neighbors) = links.get(node) {
                pending.extend(neighbors);
            }
        }
        if isolated {
            base.get_or_insert_with(|| deck.base.clone())
                .set_dc_source(name, 0.)?;
        }
    }
    Ok(base)
}

#[derive(Clone, Copy)]
enum Readout {
    Ip3,
    Compression,
    Blocker,
}

impl Sweep<'_> {
    fn qp_output(
        &self,
        base: &SpiceDeck,
        f2: f64,
        pin: f64,
        second: Option<f64>,
        lattice: QpLattice,
        readout: Readout,
    ) -> Result<[Option<f64>; 6]> {
        let second = second.map(|p| self.drive_peak(p)).transpose()?;
        let mut tone = self.tone_with_builder(
            self.drive_peak(pin)?,
            second.map(|peak| (f2, peak)),
            self.deck.builder_from(base)?,
        )?;
        tone.circuit.set_osdi_workers(self.workers);
        let [p, n] = tone.output;
        let (certificate, raw);
        let hb = if matches!(readout, Readout::Ip3) {
            self.ip3_readout(&mut tone)?;
            certificate = tone
                .circuit
                .certify_qp_im3(self.f1, f2, lattice, (p, n))
                .map_err(driven_error)?;
            certificate.orbit()
        } else {
            if matches!(readout, Readout::Compression) {
                self.power_readout(&mut tone)?;
            }
            raw = tone
                .circuit
                .harmonic_balance_qp(self.f1, f2, lattice)
                .map_err(driven_error)?;
            &raw
        };
        tone.resistances.check_qp(hb)?;
        let amplitudes = PRODUCTS.map(|(a, b)| {
            let at = |node| {
                if node == GROUND {
                    Some(super::Z::default())
                } else {
                    hb.coefficient(a, b, node)
                }
            };
            Some((at(p)? - at(n)?).abs())
        });
        let carrier = amplitudes[0]
            .unwrap_or_default()
            .max(amplitudes[1].unwrap_or_default());
        let power_scale = 10. * (2000_f64.log10() - self.rl.log10());
        let mut powers = [None; 6];
        for (out, amp) in powers.iter_mut().zip(amplitudes) {
            if let Some(mag) = amp {
                if !mag.is_finite() {
                    return Err("non-finite QPHB output".into());
                }
                if mag > carrier * 1e-12 {
                    *out = Some(20. * mag.log10() + power_scale);
                }
            }
        }
        Ok(powers)
    }
}

// Name the input power like the single-tone sweep, keeping the exit class.
fn at_power(pin: f64) -> impl Fn(Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    move |e| crate::outcome::classify(e.as_ref()).error(format!("RF sweep at {pin} dBm: {e}"))
}

struct EqualPoint {
    pin: f64,
    powers: [Option<f64>; 6],
}

impl EqualPoint {
    fn intercept(&self, last: &Self, side: usize, gain: f64) -> Option<(f64, f64)> {
        let step = self.pin - last.pin;
        let fund = self.powers[side]?;
        let fund_delta = fund - last.powers[side]?;
        let im3 = self.powers[side + 2]?;
        let last_im3 = last.powers[side + 2]?;
        // Intersect the cubic IM3 line with the small-signal gain line.
        // Even a pure cubic compresses the measured two-tone fundamental.
        let estimate = |pin: f64, power: f64| pin + (pin + gain - power) / 2.;
        let intercept = zams_solve::qp_zero_drive_iip3(
            [last.pin, self.pin],
            [estimate(last.pin, last_im3), estimate(self.pin, im3)],
        )
        .ok()?;
        ((fund - self.pin - gain).abs() <= 0.05
            && (last.powers[side]? - last.pin - gain).abs() <= 0.05
            && cubic_slope(self.pin, last.pin, im3, last_im3)
            && (fund_delta / step - 1.).abs() <= 0.1)
            .then_some((intercept, intercept + gain))
    }
}

pub(super) fn run(
    mut sweep: Sweep<'_>,
    flags: &Flags,
    table: &mut Table,
    ip3: Option<f64>,
    powers: impl Iterator<Item = Result<f64>>,
    summary: bool,
) -> Result<()> {
    let blocker = flags.get("--blocker");
    let blocker_hz = blocker
        .filter(|s| !s.is_empty())
        .map(|s| crate::expr::scalar(s))
        .transpose()?;
    if ip3
        .zip(blocker_hz)
        .is_some_and(|(a, b)| (a - b).abs() > 4. * f64::EPSILON * a)
    {
        return Err("--ip3 and --blocker must use the same F2".into());
    }
    let compression = flags.contains_key("--p1db");
    let second = flags
        .get("--fund2")
        .map(|v| crate::expr::scalar(v))
        .transpose()?;
    if second.zip(ip3.or(blocker_hz)).is_some_and(|(a, b)| a != b) {
        return Err("specify the same F2 for QPHB compression and mixing".into());
    }
    let f2 = ip3
        .or(blocker_hz)
        .or(second)
        .or(sweep.deck.rf.fund2.filter(|_| compression))
        .ok_or("--blocker requires F2 or --ip3 F2")?;
    if f2 <= 0. || !f2.is_finite() {
        return Err("positive F2 required".into());
    }
    let wanted = blocker
        .map(|_| {
            flags
                .get("--wanted-dbm")
                .map_or(Ok(-50.), |s| crate::number("--wanted-dbm", s))
        })
        .transpose()?;
    let equal = ip3.is_some();
    let lattice = super::super::hb::qp_lattice(sweep.deck, flags)?;
    if compression {
        // A two-tone box limits mixing products. With F2 off, give the
        // single-tone solver at least its usual harmonic order.
        sweep.hb_harmonics = Some(match lattice {
            QpLattice::Box { k1_max, .. } => k1_max.max(crate::four::DEFAULT_HARMONICS),
            QpLattice::Diamond { .. } => super::super::hb::prepare(sweep.deck, flags)?.1,
        });
    }
    if equal
        && match lattice {
            QpLattice::Diamond { order } => order < 5,
            QpLattice::Box { k1_max, k2_max } => k1_max.min(k2_max) < 3,
        }
    {
        return Err("QPHB IM5 requires total order >= 5 or both box limits >= 3".into());
    }
    let gain = sweep.reference_gain(sweep.f1)?;
    let gains = [
        gain,
        if equal {
            sweep.reference_gain(f2)?
        } else {
            gain
        },
    ];
    let sides = if sweep.f1 < f2 { [0, 1] } else { [1, 0] };
    let centered = centered_bias(sweep.deck)?;
    let base = centered.as_ref().unwrap_or(&sweep.deck.base);
    let baseline = wanted
        .map(|p| -> Result<f64> {
            sweep.qp_output(base, f2, p, None, lattice, Readout::Blocker)?[0]
                .ok_or_else(|| "unresolved wanted tone".into())
        })
        .transpose()?;
    let mut columns = vec!["f1_hz", "f2_hz", "input_dbm", "gain_db"];
    if equal {
        columns.extend([
            "fund1_dbm",
            "fund2_dbm",
            "im3_lower_dbm",
            "im3_upper_dbm",
            "im5_lower_dbm",
            "im5_upper_dbm",
            "iip3_dbm",
            "oip3_dbm",
            "iip3_upper_dbm",
            "oip3_upper_dbm",
        ]);
    }
    if wanted.is_some() {
        columns.extend([
            "wanted_dbm",
            "wanted_output_dbm",
            "blocker_gain_db",
            "blocker_compression_db",
        ]);
    }
    if compression {
        columns.extend([
            "single_input_p1db_dbm",
            "single_output_p1db_dbm",
            "two_tone_input_p1db_dbm",
            "two_tone_output_p1db_dbm",
        ]);
    }
    let mut fields = Vec::with_capacity(columns.len());
    if !summary {
        table.columns(columns.into_iter().map(str::to_owned))?;
    }
    let mut previous: Option<EqualPoint> = None;
    let mut intercepts = [None; 2];
    let mut crossings = [None; 2];
    let mut previous_pin = None;
    for pin in powers {
        let pin = pin?;
        fields.clear();
        fields.extend([Some(sweep.f1), Some(f2), Some(pin), Some(gain)]);
        if equal {
            let powers = sweep
                .qp_output(base, f2, pin, Some(pin), lattice, Readout::Ip3)
                .map_err(at_power(pin))?;
            let current = EqualPoint { pin, powers };
            for side in sides {
                let result = &mut intercepts[side];
                if result.is_none() {
                    *result = previous
                        .as_ref()
                        .and_then(|p| current.intercept(p, side, gains[side]));
                }
            }
            previous = Some(current);
            if summary {
                // No later power can change the two reported rows.
                if intercepts.iter().all(Option::is_some) {
                    break;
                }
                continue;
            }
            fields.extend([powers[0], powers[1]]);
            for order in [2, 4] {
                fields.extend(sides.map(|side| powers[order + side]));
            }
            for side in sides {
                let result = intercepts[side];
                fields.extend([result.map(|r| r.0), result.map(|r| r.1)]);
            }
        }
        if let (Some(wanted), Some(baseline)) = (wanted, baseline) {
            let output = sweep
                .qp_output(base, f2, wanted, Some(pin), lattice, Readout::Blocker)
                .map_err(at_power(pin))?[0]
                .ok_or("unresolved wanted tone under blocker")?;
            fields.extend([wanted, output, output - wanted, baseline - output].map(Some));
        }
        if compression {
            for (i, crossing) in crossings.iter_mut().enumerate() {
                if crossing.is_none() {
                    let mut output = |p| -> Result<f64> {
                        if i == 0 {
                            return Ok(sweep.measure(p, None).map_err(at_power(p))?.0);
                        }
                        sweep
                            .qp_output(base, f2, p, Some(p), lattice, Readout::Compression)
                            .map_err(at_power(p))?[0]
                            .ok_or_else(|| "unresolved compression fundamental".into())
                    };
                    if output(pin)? <= gain + pin - 1. {
                        let mut lo = previous_pin
                            .ok_or("P1dB below first sweep point; lower --start-dbm")?;
                        let mut hi = pin;
                        while hi - lo > 0.001 {
                            let mid = f64::midpoint(lo, hi);
                            if mid == lo || mid == hi {
                                break;
                            }
                            if output(mid)? <= gain + mid - 1. {
                                hi = mid;
                            } else {
                                lo = mid;
                            }
                        }
                        let at = f64::midpoint(lo, hi);
                        *crossing = Some((at, output(at)?));
                    }
                }
                fields.extend([crossing.map(|v| v.0), crossing.map(|v| v.1)]);
            }
            previous_pin = Some(pin);
        }
        table.numeric_row(fields.iter().copied());
        if compression && crossings.iter().all(Option::is_some) && wanted.is_none() {
            break;
        }
    }
    if compression && crossings.iter().any(Option::is_none) {
        return Err(
            "power sweep did not bracket both single-tone and two-tone 1 dB compression".into(),
        );
    }
    if equal {
        for side in sides {
            let intercept = intercepts[side].ok_or(
                "no resolved small-signal cubic IM3 region on both sides in QPHB power sweep",
            )?;
            if summary {
                summary::ip3(table, [sweep.f1, f2], side, gains[side], intercept)?;
            }
        }
    }
    Ok(())
}
