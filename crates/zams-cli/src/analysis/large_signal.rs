//! One-tone compression and weakly nonlinear, per-tone third-order intercepts.
use super::{required, Backend, Flags, LoadedDeck, Result, Table};
use crate::{devices::Extra, expr::scalar};
use std::{f64::consts::TAU, sync::Arc};
use zams_solve::{
    floquet::{ForcedOrbit, Shooting},
    voltage, AnalyticWaveform, Circuit, Complex64 as Z, Config, Node, Source, GROUND,
};

pub(super) const FLAGS: &[&str] = &[
    "--nf",
    "--top-k",
    "--sideband",
    "--ref-sideband",
    "--reference-sideband",
    "--frequency",
    "--noise-truncation-tol",
    "--start",
    "--stop",
    "--points",
    "--scale",
    "--p1db",
    "--ip3",
    "--f1",
    "--fund",
    "--engine",
    "--harmonics",
    "--rs",
    "--rl",
    "--start-dbm",
    "--stop-dbm",
    "--step-db",
    "--samples",
];
pub(super) const HELP: &str =
    "Usage: zams rf --netlist FILE --f1 HZ --rs OHM --rl OHM [--p1db] [--ip3 F2]
Use a DC-biased two-port deck. The first selected RF port drives a single tone at F1.
The second port measures differential load voltage. RS and RL replace the two port
impedances and preserve their open-circuit DC biases. Input dBm is available source
power per tone (open-circuit peak voltage squared / 8 RS). Output dBm is fundamental
or IM3 power delivered to RL. IP3 uses the sideband at F2 - 2 F1.
  --nf [ssb|dsb] --engine hb --ref-sideband H --frequency HZ
                  Compute single- and double-sideband noise figures at the output
                  frequency about the deck pump. Port 1 is the source at 290 K.
                  Port 2 is a noiseless load. --rs and --rl override deck impedances.
                  DSB uses the signal and image gains at sidebands H and -H.
  --top-k N       With --nf, rank device and input-port noise by sideband.
  --noise-truncation-tol X  Relative full/half-band PSD tolerance for NF (default 0.01).
  --start-dbm P   First input power (default -50 dBm, choose a small-signal level)
  --stop-dbm P    Last input power (default +20 dBm)
  --step-db D     Power increment (default 3 dB). P1dB is refined within the bracket.
  --engine shooting|hb   Orbit solver (default shooting). Both engines support P1dB and IP3.
  --fund HZ --harmonics K   HB grid (or use the deck HB card). --f1 also sets the fundamental.
  --samples N     Steps per carrier period (default 64). Recheck at 2N steps.
IP3 requires two successive small-signal points with a 3.0 +/- 0.1 dB/dB IM3 slope
and extrapolated intercepts within 0.05 dB of each other.
HB IP3 requires at least two harmonics and non-overlapping PAC sidebands.
Both analyses may be requested together. F2 must be positive and distinct from F1
and 2 F1. A .tran or .sp analysis card is optional.";

const AC_DRIVE: &str = " RF drive";

struct Tone {
    circuit: Circuit,
    resistances: crate::devices::resistance::Resistances,
    input: [Node; 2],
    output: [Node; 2],
}

struct Sweep<'a> {
    deck: &'a LoadedDeck,
    f1: f64,
    rs: f64,
    rl: f64,
    samples: usize,
    hb_harmonics: Option<usize>,
    workers: usize,
    // Each mesh continues from its own last closed orbit at the same carrier phase.
    strobes: [Option<Arc<[f64]>>; 2],
}

struct Harmonics {
    fundamental: Z,
    im3: Z,
}

impl Tone {
    // A real probe of peak current A contributes A/2 at positive F2.
    fn probe_rhs(&self, dim: usize, peak_current: f64) -> Vec<Z> {
        let mut rhs = vec![Z::default(); dim];
        for (node, sign) in self.input.into_iter().zip([1., -1.]) {
            if node != GROUND {
                rhs[node.0].re += sign * (0.5 * peak_current);
            }
        }
        rhs
    }

    fn harmonics(
        &self,
        period: f64,
        steps: usize,
        peak_current: f64,
        f2: Option<f64>,
        strobe: &mut Option<Arc<[f64]>>,
    ) -> Result<Harmonics> {
        let h = period / steps as f64;
        let config = Config {
            adaptive: false,
            max_step: h,
            initial_step: h,
            ..Default::default()
        };
        let mut sim = self
            .resistances
            .start(self.circuit.clone(), config, vec![])?;
        if let Some(x) = strobe {
            sim.x = x.clone();
        }
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period,
                max_newton: 12,
                atol: 1e-9,
                rtol: 1e-7,
            },
        )?;
        self.resistances.check_orbit(orbit.samples())?;
        if orbit.samples().count() != steps + 1 {
            return Err(
                format!("solver subdivided the {steps}-step RF mesh; increase --samples").into(),
            );
        }
        let (_, first) = orbit.samples().next().unwrap();
        *strobe = Some(Arc::from(first));
        let [p, n] = self.output;
        let fundamental = fundamental(&orbit, period, p, n);
        let mut im3 = Z::default();
        if let Some(f2) = f2 {
            let rhs = self.probe_rhs(first.len(), peak_current);
            let sideband = |node| -> Result<Z> {
                if node == GROUND {
                    Ok(Z::default())
                } else {
                    Ok(orbit.pac(f2, &rhs, node, -2)?.sideband)
                }
            };
            im3 = sideband(p)? - sideband(n)?;
        }
        Ok(Harmonics { fundamental, im3 })
    }
}

impl Sweep<'_> {
    fn tone(&self, peak: f64) -> Result<Tone> {
        let mut b = self.deck.builder()?;
        let ports = self.deck.rf.analyzed_ports();
        let input = ports[0].pins.each_ref().map(|name| b.node(name));
        let output = ports[1].pins.each_ref().map(|name| b.node(name));
        let period = self.f1.recip();
        let drive = AnalyticWaveform::parse("sin", &[0., peak / self.rs, self.f1], period, period)?;
        b.named_current(
            AC_DRIVE,
            input[1],
            input[0],
            Source::Analytic(drive),
            Z::default(),
        )?;
        let circuit = self.deck.finish_circuit(b)?;
        Ok(Tone {
            resistances: self.deck.resistances(&circuit)?,
            circuit,
            input,
            output,
        })
    }

    fn reference_gain(&self) -> Result<f64> {
        let tone = self.tone(0.)?;
        tone.resistances.check_implicit_dc(&tone.circuit)?;
        let [p, n] = tone.output;
        let z = tone.circuit.map_ac_frequencies(
            &[self.f1],
            Some(AC_DRIVE),
            1,
            &Backend::Auto,
            |pt| {
                let v = |n: Node| if n == GROUND { Z::default() } else { pt.x[n.0] };
                (v(p) - v(n)).abs()
            },
        )?[0];
        // z is the output transimpedance for a unit Norton input current.
        let gain = 20. * (2f64.log10() + z.log10()) - 10. * (self.rs.log10() + self.rl.log10());
        if !gain.is_finite() {
            return Err("undefined small-signal RF power gain".into());
        }
        Ok(gain)
    }

    fn measure(&mut self, pin: f64, f2: Option<f64>) -> Result<(f64, Option<f64>)> {
        let peak = (8e-3 * self.rs).sqrt() * 10f64.powf(pin / 20.);
        let tone = self.tone(peak)?;
        // Both engines return two-sided coefficients. Vpeak = 2 |C|, P = 2 |C|² / RL.
        let dbm = |v: f64| 20. * v.log10() + 10. * (2000f64.log10() - self.rl.log10());
        let (carrier, im3) = if let Some(k) = self.hb_harmonics {
            tone.circuit.set_osdi_workers(self.workers);
            let hb = tone.circuit.harmonic_balance(self.f1, k)?;
            tone.resistances.check_hb(&hb)?;
            let [p, n] = tone.output;
            let carrier = super::hb::differential(&hb.harmonics[1], p, n).abs();
            let mut im3 = None;
            if let Some(f2) = f2 {
                let rhs = tone.probe_rhs(hb.harmonics[0].len(), peak / self.rs);
                let bands = tone.circuit.hb_pac(&hb, f2, &rhs)?;
                let amplitude = super::hb::differential(&bands[k - 2], p, n).abs();
                if amplitude > carrier * 1e-10 {
                    im3 = Some(dbm(amplitude));
                }
            }
            (carrier, im3)
        } else {
            let period = self.f1.recip();
            let current = peak / self.rs;
            let coarse = tone.harmonics(period, self.samples, current, f2, &mut self.strobes[0])?;
            let fine =
                tone.harmonics(period, 2 * self.samples, current, f2, &mut self.strobes[1])?;
            check_mesh("fundamental", coarse.fundamental, fine.fundamental)?;
            let carrier = fine.fundamental.abs();
            // A numerically cancelled linear response must not become a finite IP3.
            let im3 = if f2.is_some() && fine.im3.abs().max(coarse.im3.abs()) > carrier * 1e-10 {
                check_mesh("IM3", coarse.im3, fine.im3)?;
                Some(dbm(fine.im3.abs()))
            } else {
                None
            };
            (carrier, im3)
        };
        let pout = dbm(carrier);
        if !pout.is_finite() {
            return Err("unresolved RF fundamental".into());
        }
        Ok((pout, im3))
    }
}

fn check_mesh(name: &str, coarse: Z, fine: Z) -> Result<()> {
    if !coarse.is_finite() || !fine.is_finite() || (coarse - fine).abs() > 0.01 * fine.abs() {
        return Err(format!("{name} disagrees on N and 2N meshes; increase --samples").into());
    }
    Ok(())
}

fn fundamental(orbit: &ForcedOrbit, period: f64, p: Node, n: Node) -> Z {
    let v = |x: &[f64]| voltage(x, p) - voltage(x, n);
    let mut samples = orbit.samples();
    let (mut prev_t, first) = samples.next().unwrap();
    let start = prev_t;
    let offset = v(first);
    let mut prev = Z::default();
    let mut sum = Z::default();
    for (t, x) in samples {
        let (s, c) = (-TAU * ((t - start) / period)).sin_cos();
        let value = Z::new(c, s) * (v(x) - offset);
        sum += (prev + value) * (0.5 * ((t - prev_t) / period));
        prev_t = t;
        prev = value;
    }
    sum
}

pub(super) fn run(
    deck: &mut LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    if flags.contains_key("--nf") {
        return super::hb::rf_noise(deck, flags, table, workers);
    }
    if flags.contains_key("--top-k") || flags.contains_key("--noise-truncation-tol") {
        return Err("RF noise options require --nf".into());
    }
    if [
        "--ref-sideband",
        "--reference-sideband",
        "--sideband",
        "--frequency",
        "--start",
        "--stop",
        "--points",
        "--scale",
    ]
    .iter()
    .any(|k| flags.contains_key(*k))
    {
        return Err("RF noise options require --nf".into());
    }
    let compression = flags.contains_key("--p1db");
    let positive = |key| -> Result<f64> {
        let v = scalar(required(flags, key)?)?;
        if v <= 0. {
            return Err(format!("{key} must be positive").into());
        }
        Ok(v)
    };
    let f2 = flags.get("--ip3").map(|_| positive("--ip3")).transpose()?;
    if !compression && f2.is_none() {
        return Err("RF extraction requires --p1db or --ip3 F2".into());
    }
    let rs = positive("--rs")?;
    let rl = positive("--rl")?;
    let (f1, hb_harmonics) = match flags
        .get("--engine")
        .map(String::as_str)
        .unwrap_or("shooting")
    {
        "shooting" => {
            if flags.contains_key("--harmonics") || flags.contains_key("--fund") {
                return Err("--fund and --harmonics require --engine hb".into());
            }
            (positive("--f1")?, None)
        }
        "hb" => {
            if flags.contains_key("--samples") {
                return Err("--samples requires the shooting engine".into());
            }
            let (fund, k) = super::hb::prepare(deck, flags)?;
            if f2.is_some() && k < 2 {
                return Err("HB IP3 requires at least two harmonics for sideband -2".into());
            }
            (fund, Some(k))
        }
        _ => return Err("--engine requires shooting or hb".into()),
    };
    if f2.is_some_and(|v| v == f1 || v == 2. * f1) {
        return Err("F2 must be distinct from F1 and 2 F1".into());
    }
    let opt = |k, default| flags.get(k).map_or(Ok(default), |s| crate::number(k, s));
    let start = opt("--start-dbm", -50.)?;
    let stop = opt("--stop-dbm", 20.)?;
    let step = opt("--step-db", 3.)?;
    let samples = flags
        .get("--samples")
        .map_or(Ok(64), |s| s.parse::<usize>())?;
    if stop <= start || step <= 0. || start + step <= start || !(20..=65536).contains(&samples) {
        return Err("require increasing dBm limits, positive step and 20..65536 samples".into());
    }
    if deck.rf.analyzed_ports().len() != 2 {
        return Err("RF extraction requires two analyzed RF ports".into());
    }
    if deck
        .elements()
        .iter()
        .any(|e| matches!(e.kind, 'i' | 'v') && e.args.len() > 1 && e.args[0] != "dc")
        || deck.extra.iter().any(|(e, _)| match e {
            Extra::FileSource { .. } => true,
            Extra::Behavior { expr, .. } => expr.uses_time(),
            _ => false,
        })
    {
        return Err("RF extraction requires DC bias sources and a single swept RF drive".into());
    }
    // Stage Newton residuals must resolve the much smaller mixing product.
    // Use tighter RF defaults while honoring explicit deck tolerances.
    for (key, default) in [("reltol", "1e-9"), ("abstol", "1e-15"), ("vntol", "1e-10")] {
        deck.options
            .entry(key.into())
            .or_insert_with(|| default.into());
    }
    deck.rf.ports[0].z0 = rs;
    deck.rf.ports[1].z0 = rl;
    let mut sweep = Sweep {
        deck,
        f1,
        rs,
        rl,
        samples,
        hb_harmonics,
        workers,
        strobes: Default::default(),
    };
    let gain = sweep.reference_gain()?;
    let mut p1db = None;
    let mut iip3 = None;
    let mut previous_im3: Option<(f64, f64)> = None;
    let mut previous_pin: Option<f64> = None;
    let mut pin = start;
    loop {
        let pac = f2.filter(|_| iip3.is_none());
        let (pout, im3) = sweep
            .measure(pin, pac)
            .map_err(|e| format!("RF sweep at {pin} dBm: {e}"))?;
        let linear = gain + pin;
        if let Some(im3) = im3.filter(|_| (pout - linear).abs() <= 0.05) {
            if let Some((last_pin, last_im3)) = previous_im3 {
                let step_db = pin - last_pin;
                let slope_error = (im3 - last_im3) / step_db - 3.;
                // Adjacent extrapolated intercepts must agree within 0.05 dB.
                let stable = (0.5 * slope_error * step_db).abs() <= 0.05;
                if slope_error.abs() <= 0.1 && stable {
                    iip3 = Some(pin + 0.5 * (linear - im3));
                }
            }
            previous_im3 = Some((pin, im3));
        } else {
            previous_im3 = None;
        }
        if compression && p1db.is_none() && pout <= linear - 1. {
            let mut lo = previous_pin.ok_or("P1dB below first sweep point; lower --start-dbm")?;
            let mut hi = pin;
            // Bisect the first observed gain crossing in input dBm.
            while hi - lo > 0.02 {
                let mid = f64::midpoint(lo, hi);
                let (p, _) = sweep.measure(mid, None)?;
                if p <= gain + mid - 1. {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            let at = f64::midpoint(lo, hi);
            p1db = Some((at, sweep.measure(at, None)?.0));
        }
        if (!compression || p1db.is_some()) && (f2.is_none() || iip3.is_some()) {
            break;
        }
        if pin == stop {
            if f2.is_some() && iip3.is_none() {
                return Err("no resolved small-signal cubic IM3 region in power sweep".into());
            }
            return Err("power sweep did not bracket 1 dB compression".into());
        }
        previous_pin = Some(pin);
        let next = (pin + step).min(stop);
        if next <= pin {
            return Err("power sweep step too small to advance".into());
        }
        pin = next;
    }
    let mut columns = vec!["f1_hz", "gain_db"];
    let mut values = vec![f1, gain];
    if let Some((input, output)) = p1db {
        columns.extend(["input_p1db_dbm", "output_p1db_dbm"]);
        values.extend([input, output]);
    }
    if let (Some(f2), Some(input)) = (f2, iip3) {
        columns.extend(["f2_hz", "iip3_dbm", "oip3_dbm"]);
        values.extend([f2, input, input + gain]);
    }
    table.columns(columns.into_iter().map(String::from))?;
    table.row(
        &values
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(","),
    );
    Ok(())
}
