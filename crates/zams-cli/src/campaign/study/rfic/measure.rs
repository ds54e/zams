use super::*;

pub(super) struct Measurement {
    pub temp: f64,
    pub rs: f64,
    pub rl: f64,
    pub rows: Vec<Vec<f64>>,
}

// A difference of rounded dBm values loses the sign of very small gains.
// Near unity, form the difference in watts first. At extreme ratios keep
// the logarithms separate so the division cannot erase a finite result.
fn power_db(watts: f64, reference: f64) -> f64 {
    if watts <= 0. || !watts.is_finite() || reference <= 0. || !reference.is_finite() {
        return f64::NAN;
    }
    let ratio = watts / reference;
    if (0.5..=2.).contains(&ratio) {
        (10. / std::f64::consts::LN_10) * ((watts - reference) / reference).ln_1p()
    } else if ratio.is_normal() {
        10. * ratio.log10()
    } else {
        10. * (watts.log10() - reference.log10())
    }
}

fn tuner_impedance(gamma: Z, rl: f64) -> Z {
    // Re((1 + Gamma)/(1 - Gamma)) = (1 - |Gamma|²)/|1 - Gamma|².
    // Use the compensated reflection margin for nearly reactive loads.
    let d = (1. - gamma.re).mul_add(1. - gamma.re, gamma.im * gamma.im);
    Z::new(sp::complement(gamma) / d, 2. * gamma.im / d) * rl
}

fn check_hb_grid(f1: f64, k: usize, f2: Option<f64>) -> Result<()> {
    let highest = f1 * k as f64 + f2.unwrap_or_default();
    crate::rf::check_frequencies(f1, highest, &[])?;
    if let Some(probe) = f2 {
        // The two signed PAC grids overlap only within the retained ±K
        // bands. Match the HB solver's roundoff tolerance before solving.
        if (0..=2 * k).any(|m| {
            (2. * probe - m as f64 * f1).abs() <= 16. * f64::EPSILON * (m.max(1) as f64 * f1)
        }) {
            return Err("HB PAC half-integer aliasing: overlapping F2 sidebands".into());
        }
    }
    Ok(())
}

fn small_signal(deck: &LoadedDeck, grid: &[f64], rs: f64) -> Result<Vec<Vec<f64>>> {
    let points = sp::two_port_sweep(deck, grid, 1, true)?;
    Ok(points
        .into_iter()
        .map(|(p, margins)| {
            let gain = 20. * p.s[1][0].abs().log10();
            let [nf, nfmin, ..] = sp::noise(&p, rs, margins[0]);
            let [k, delta, mu, mu_prime] = sp::stability(&p, margins);
            let b1f = sp::b1f(&p, margins);
            // K has no finite denominator for a unilateral device. The two
            // diagonal reflection margins then decide stability independently.
            // An indeterminate 0/0 at unit reflection has no reliable sign.
            let stable = if k.is_nan() || !b1f.is_finite() {
                f64::NAN
            } else if p.s[0][1] == Z::default() || p.s[1][0] == Z::default() {
                f64::from(margins.iter().all(|&m| m > 0.))
            } else {
                f64::from(k > 1. && b1f > 0.)
            };
            vec![
                p.frequency_hz,
                gain,
                nf,
                nfmin,
                k,
                b1f,
                delta,
                mu,
                mu_prime,
                stable,
            ]
        })
        .collect())
}

impl Mode {
    fn measure(&self, deck: &mut LoadedDeck, rs: f64, rl: f64) -> Result<Vec<Vec<f64>>> {
        match *self {
            Self::Lna(ref grid) => small_signal(deck, grid, rs),
            Self::Linearity {
                f1,
                harmonics,
                samples,
                p1db,
                f2,
                sweep: [lo, hi, step],
            } => {
                if let Some(k) = harmonics {
                    check_hb_grid(f1, k, f2)?;
                }
                let mut extract = |compression| -> Result<_> {
                    let mut rf =
                        large_signal::prepare_sweep(deck, f1, harmonics, samples, false, 1)?;
                    let mut last = lo;
                    let powers = large_signal::power_sweep(lo, hi, step)
                        .take_while(|_| compression || f2.is_some())
                        .inspect(|pin| {
                            if let Ok(pin) = pin {
                                last = *pin;
                            }
                        });
                    let result = large_signal::linearity(&mut rf, compression, f2, powers)?;
                    Ok((result, last))
                };
                // The shared extractor signals a missing lower bracket with
                // this error, a missing upper bracket with None. Retain the AC
                // gain and any independent IP3, restarting shooting from bias.
                const CLIPPED: &str = "P1dB below first sweep point; lower --start-dbm";
                let (mut result, last) = match extract(p1db) {
                    // A combined sweep can continue past a valid IP3 pair
                    // for P1dB alone. Recover the actual PAC endpoint only
                    // when the final drive would disqualify that pair.
                    Ok((mut both, pin)) if p1db && both.iip3.is_some_and(|x| x <= pin) => {
                        let (ip3, at) = extract(false)?;
                        both.iip3 = ip3.iip3;
                        (both, at)
                    }
                    Err(e) if p1db && e.to_string() == CLIPPED => extract(false)?,
                    Err(e) if e.to_string() == "undefined small-signal RF power gain" => (
                        large_signal::Linearity {
                            gain: f64::NAN,
                            p1db: None,
                            iip3: None,
                        },
                        lo,
                    ),
                    other => other?,
                };
                // A reversed fundamental can regain its small-signal magnitude
                // after deep compression. IM3 at or above the linear carrier
                // (IIP3 <= Pin) cannot establish a weak-signal intercept.
                result.iip3 = result.iip3.filter(|&input| input > last);
                let mut row = vec![f1, result.gain];
                if p1db {
                    let (input, output) = result.p1db.unwrap_or((f64::NAN, f64::NAN));
                    row.extend([input, output]);
                }
                if let Some(f2) = f2 {
                    let input = result.iip3.unwrap_or(f64::NAN);
                    row.extend([f2, input, input + result.gain]);
                }
                Ok(vec![row])
            }
            Self::Pa {
                f1,
                harmonics,
                pin,
                ref supply,
                ref loads,
                ref harmonic_loads,
            } => {
                check_hb_grid(f1, harmonics, None)?;
                // Subnormal available watts can round accepted and available
                // power to the same value even with substantial mismatch.
                if !(1e-3 * 10_f64.powf(pin / 10.)).is_normal() {
                    return Err("unrepresentable RFIC available power in watts".into());
                }
                let rf = large_signal::prepare_sweep(deck, f1, Some(harmonics), 64, true, 1)?;
                let mut rows = Vec::new();
                let mut record = |mut p: large_signal::Power, z: Z| {
                    // The harmonic tuner measures Re(V I*). When real power
                    // is within roundoff of the reactive component, even its
                    // sign is unresolved. The series RLC meter uses I²R.
                    if !p.output.is_finite()
                        || p.output < 0.
                        || !z.is_finite()
                        || (matches!(loads, Loads::Gamma(_))
                            && z.re <= 64. * f64::EPSILON * z.im.abs())
                    {
                        p.output = f64::NAN;
                        p.pae = None;
                        p.pae_available = None;
                        p.efficiency = None;
                    }
                    rows.push(vec![
                        f1,
                        pin,
                        p.gamma.re,
                        p.gamma.im,
                        z.re,
                        z.im,
                        p.output,
                        p.input,
                        p.available,
                        p.dc,
                        p.rail.unwrap_or(f64::NAN),
                        power_db(p.output, 1e-3),
                        power_db(p.output, p.available),
                        p.pae.unwrap_or(f64::NAN),
                        p.pae_available.unwrap_or(f64::NAN),
                        p.efficiency.unwrap_or(f64::NAN),
                    ]);
                };
                match loads {
                    Loads::Gamma(gamma) => {
                        rf.load_pull(pin, gamma, harmonic_loads.as_deref(), Some(supply), |p| {
                            let z = tuner_impedance(p.gamma, rl);
                            record(p, z);
                        })?;
                    }
                    Loads::Ohms(impedances) => {
                        for &z in impedances {
                            record(rf.impedance(pin, z, supply)?, z);
                        }
                    }
                }
                Ok(rows)
            }
        }
    }
}

impl plan::Bench {
    pub fn solve(&self, base: &Path, bias: &Bias, flags: &Flags) -> Result<Measurement> {
        let mut flags = flags.clone();
        if let Some(file) = &bias.include {
            flags.insert("--corner".into(), path(base, file)?);
        }
        if let Some(t) = bias.temp {
            flags.insert("--temp".into(), t.to_string());
        }
        for (k, v) in &bias.set {
            crate::collect_override(&mut flags, "--set".into(), &format!("{k}={v}"))?;
        }
        let analysis = matches!(self.mode, Mode::Lna(_)).then_some("sp");
        let (cards, rc) =
            crate::deck::load_inputs(&base.join(&self.netlist), &flags, false, analysis)?;
        let mut plan = DeckPlan::new(&cards, &flags, rc)?;
        if !matches!(
            self.mode,
            Mode::Linearity {
                harmonics: None,
                ..
            }
        ) {
            plan.line_domain = crate::mtline::Domain::Frequency;
        }
        if plan.template.point_count() != 1 {
            return Err("RFIC requires one deck point per corner".into());
        }
        let mut deck = plan.nominal_point(0, &plan.models)?;
        crate::soa::check_assertions(&deck, crate::soa::Scope::Campaign)?;
        let temp = deck
            .options
            .get("temp")
            .map_or(Ok(27.), |v| crate::expr::scalar(v))?;
        let [source, load] = deck.rf.analyzed_ports() else {
            return Err("RFIC requires two analyzed RF ports".into());
        };
        let (rs, rl) = (self.rs.unwrap_or(source.z0), self.rl.unwrap_or(load.z0));
        if !(source.dc / rs).is_finite() || !(load.dc / rl).is_finite() {
            return Err("unrepresentable RF port bias".into());
        }
        deck.rf.ports[0].z0 = rs;
        deck.rf.ports[1].z0 = rl;
        let rows = self.mode.measure(&mut deck, rs, rl)?;
        if rows.is_empty() {
            return Err(Exit::Inconclusive.error("empty RFIC measurement"));
        }
        Ok(Measurement { temp, rs, rl, rows })
    }
}
