use super::*;

pub(super) struct Measurement {
    pub temp: f64,
    pub rs: f64,
    pub rl: f64,
    pub rows: Vec<Vec<f64>>,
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
            let stable = if p.s[0][1] == Z::default() || p.s[1][0] == Z::default() {
                f64::from(margins.iter().all(|&m| m > 0.))
            } else if k.is_nan() || !b1f.is_finite() {
                f64::NAN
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
                let mut rf = large_signal::prepare_sweep(deck, f1, harmonics, samples, false, 1)?;
                let result = large_signal::linearity(
                    &mut rf,
                    p1db,
                    f2,
                    large_signal::power_sweep(lo, hi, step),
                )?;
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
                let rf = large_signal::prepare_sweep(deck, f1, Some(harmonics), 64, true, 1)?;
                let mut rows = Vec::new();
                let mut record = |p: large_signal::Power, z: Z| {
                    let dbm = 10. * p.output.log10() + 30.;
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
                        dbm,
                        dbm - pin,
                        p.pae.unwrap_or(f64::NAN),
                        p.pae_available.unwrap_or(f64::NAN),
                        p.efficiency.unwrap_or(f64::NAN),
                    ]);
                };
                match loads {
                    Loads::Gamma(gamma) => {
                        let one = Z::new(1., 0.);
                        rf.load_pull(pin, gamma, harmonic_loads.as_deref(), Some(supply), |p| {
                            let z = (one + p.gamma) / (one - p.gamma) * rl;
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
