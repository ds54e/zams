//! Finite-amplitude, equal-tone intercepts and fixed-wanted blocker sweeps.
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

impl Sweep<'_> {
    fn qp_output(
        &self,
        base: &SpiceDeck,
        f2: f64,
        pin: f64,
        second: Option<f64>,
        lattice: QpLattice,
    ) -> Result<[Option<f64>; 6]> {
        let second = second.map(|p| self.drive_peak(p)).transpose()?;
        let tone = self.tone_with_builder(
            self.drive_peak(pin)?,
            second.map(|peak| (f2, peak)),
            self.deck.builder_from(base)?,
        )?;
        tone.circuit.set_osdi_workers(self.workers);
        let hb = tone.circuit.harmonic_balance_qp(self.f1, f2, lattice)?;
        tone.resistances.check_qp(&hb)?;
        let [p, n] = tone.output;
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
        let intercept = self.pin + (self.pin + gain - im3) / 2.;
        ((fund - self.pin - gain).abs() <= 0.05
            && (last.powers[side]? - last.pin - gain).abs() <= 0.05
            && cubic_slope(self.pin, last.pin, im3, last_im3)
            && (fund_delta / step - 1.).abs() <= 0.1)
            .then_some((intercept, intercept + gain))
    }
}

pub(super) fn run(
    sweep: &Sweep<'_>,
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
    let f2 = ip3
        .or(blocker_hz)
        .ok_or("--blocker requires F2 or --ip3 F2")?;
    let wanted = blocker
        .map(|_| {
            flags
                .get("--wanted-dbm")
                .map_or(Ok(-50.), |s| crate::number("--wanted-dbm", s))
        })
        .transpose()?;
    let equal = ip3.is_some();
    let lattice = super::super::hb::qp_lattice(sweep.deck, flags)?;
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
            sweep.qp_output(base, f2, p, None, lattice)?[0]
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
    let mut fields = Vec::with_capacity(columns.len());
    if !summary {
        table.columns(columns.into_iter().map(str::to_owned))?;
    }
    let mut previous: Option<EqualPoint> = None;
    let mut intercepts = [None; 2];
    for pin in powers {
        let pin = pin?;
        fields.clear();
        fields.extend([Some(sweep.f1), Some(f2), Some(pin), Some(gain)]);
        if equal {
            let powers = sweep.qp_output(base, f2, pin, Some(pin), lattice)?;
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
            let output = sweep.qp_output(base, f2, wanted, Some(pin), lattice)?[0]
                .ok_or("unresolved wanted tone under blocker")?;
            fields.extend([wanted, output, output - wanted, baseline - output].map(Some));
        }
        table.numeric_row(fields.iter().copied());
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
