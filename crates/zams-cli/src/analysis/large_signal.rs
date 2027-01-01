//! One-tone compression and weakly nonlinear, per-tone third-order intercepts.
mod hot_s;
mod load_pull;
mod qp;
use super::{hb::summary, required, Backend, Flags, LoadedDeck, Result, Table};
use crate::probe_core::voltage_difference;
use crate::{devices::Extra, expr::scalar};
pub(super) use load_pull::Power;
use std::{f64::consts::TAU, sync::Arc};
use zams_solve::{
    floquet::{ForcedOrbit, Shooting},
    AnalyticWaveform, Circuit, Complex64 as Z, Config, Node, Source, GROUND,
    HB_MAX_TRUNCATION_RTOL,
};

pub(super) const FLAGS: &[&str] = &[
    "--hot-s",
    "--phase-deg",
    "--predict-gamma",
    "--load-pull",
    "--gamma",
    "--harmonic-loads",
    "--pin-dbm",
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
    "--report",
    "--blocker",
    "--wanted-dbm",
    "--f1",
    "--fund2",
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
Usage: zams rf --pll-noise SPEC.json [--threads N] [--osdi FILE]
  Combine integer-N loop noise over the specified offset grid. See docs/analyses.md.
Use a DC-biased two-port deck. The first selected RF port drives a single tone at F1.
The second port measures differential load voltage. RS and RL replace the two port
impedances and preserve their open-circuit DC biases. Input dBm is available source
power per tone (open-circuit peak voltage squared / 8 RS). Output dBm is fundamental
or IM3 power delivered to RL. IP3 uses the sideband at F2 - 2 F1.
  --engine hb --hot-s --pin-dbm P [--phase-deg DEG,...] [--predict-gamma RE,IM]
                  Linearize both matched ports at the fundamental. Sij and Tij multiply
                  an incident perturbation and its conjugate, in the deck time coordinates
                  (port 1 sine pump at -90 degrees). Index i is output and j is input.
                  hot_s22 is S22 + T22 exp[-2j(arg(pump) + phi)], where phi is the
                  pump-relative probe phase in degrees (default 0,90). RS/RL default
                  to port impedances. --predict-gamma compares predicted and full HB
                  outgoing waves at port 2 (RMS power waves in sqrt(W)) and delivered
                  powers for a fundamental load reflection. DC and harmonics stay matched.
  --engine hb --load-pull [LIST] --pin-dbm P
                  Sweep port 2 at fixed available input power (default 0 dBm).
                  Supply fundamental Gamma values in order, e.g. '0;0.4;-0.4' with
                  --harmonics 1 for a linear circuit. --gamma LIST is equivalent.
                  Values may also be RE,IM or complex (e.g. 0.4j). Default is 0.
  --harmonic-loads LIST   Set harmonic:Gamma pairs (default matched).
                  The tuner replaces port 2 and is open at DC. Supply its bias path
                  in the deck. --rs and --rl default to the port reference impedances.
                  With energy storage, Floquet stability may need a broadband load.
                  A complex Gamma, a short (-1) or unequal harmonic loads can leave
                  stability UNKNOWN (exit 5, no sweep rows). Use the same real Gamma
                  (-1 < Gamma <= 1) at all retained harmonics, one point per run, e.g.
                  --harmonics 3 --load-pull 0.4 --harmonic-loads '2:0.4;3:0.4'.
                  p_out_w and p_in_w are fundamental delivered output and accepted input.
                  p_avail_w is available source power. p_dc_w is net power supplied
                  by independent DC sources and port bias generators on the driven orbit.
                  pae_delivered and pae_available are 100 (Pout - Pin) / Pdc, using
                  accepted and available input respectively. Empty for nonpositive Pdc.
  --nf [ssb|dsb] --engine hb --ref-sideband H --frequency HZ
                  Compute single- and double-sideband noise figures at the output
                  frequency about the deck pump. Port 1 is the source at 290 K.
                  Port 2 is a noiseless load. --rs and --rl override deck impedances.
                  DSB uses the signal and image gains at sidebands H and -H.
                  NF excludes model 1/f flicker. Models that declare flicker support
                  white-only totals without contributor ranking.
  --top-k N       With --nf, rank device and input-port noise by sideband.
  --noise-truncation-tol X  Relative tolerance for full/half-band NF power differences
                  and conversion power outside -K..K (default 0.01).
  --start-dbm P   First input power (default -50 dBm, choose a small-signal level)
  --stop-dbm P    Last input power (default +20 dBm)
  --step-db D     Power increment (default 3 dB). P1dB is refined within the bracket.
  --engine shooting|hb   Orbit solver (default shooting). Both engines support P1dB and IP3.
  --report full|summary  With --ip3 alone, summary gives carrier and IM3 frequencies,
                  small-signal gain and per-tone IIP3/OIP3 in dBm. Shooting and HB
                  report the F1 side. QPHB reports both sides in ascending carrier
                  order. The default full report retains the QPHB power sweep.
  --engine qphb --p1db [--fund2 F2]   Report single-tone compression and, with F2,
                  equal two-tone compression per tone. --ip3 F2 also supplies F2.
  --engine qphb --ip3 F2   Sweep equal per-tone powers, reporting both fundamentals,
                  IM3 and IM5 products and intercepts on the lower and upper carrier sides.
                  --harmonics K selects total mixing order (default 5, RF IP3 needs 5..7).
                  --harmonics K1,K2 selects a box (IP3 needs both limits >= 3).
                  QPHB defaults to a -50..-20 dBm sweep. Unresolved IM3 is refused. IM5 may be empty.
  --blocker [F2]  With qphb, sweep F2 power and report the gain loss of a fixed F1
                  relative to the same wanted tone alone. With --ip3, F2 may be omitted.
  --wanted-dbm P  Wanted-tone available power for --blocker (default -50 dBm).
  --fund HZ --harmonics K   HB grid (or use the deck HB card). --f1 also sets the fundamental.
  --samples N     Steps per carrier period (default 64). Recheck at 2N steps.
IP3 requires two successive small-signal points with a 3.0 +/- 0.1 dB/dB IM3 slope
and extrapolated intercepts within 0.05 dB of each other.
Shooting IP3 requires 2 F2 / F1 to be non-integral to avoid PAC sideband aliasing.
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

pub(super) struct Sweep<'a> {
    deck: &'a LoadedDeck,
    f1: f64,
    rs: f64,
    rl: f64,
    samples: usize,
    hb_harmonics: Option<usize>,
    workers: usize,
    // The RF defaults supplied RELTOL, not the deck.
    default_reltol: bool,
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
        workers: usize,
        peak_current: f64,
        f2: Option<f64>,
        strobe: &mut Option<Arc<[f64]>>,
    ) -> Result<Harmonics> {
        let h = period / steps as f64;
        let config = Config {
            adaptive: false,
            osdi_workers: workers,
            // The sample count prescribes a nominal spacing. Allow for
            // rounding the individual times and snapping the final sample.
            max_step: h + 1024. * f64::EPSILON * period,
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
        orbit.require_stable()?;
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
    // Fundamental power is insensitive to the omitted harmonics far below
    // the strictest limit, which the RF default RELTOL of 1e-9 would imply.
    // Keep that limit for mixing products, and honor a RELTOL in the deck.
    fn power_readout(&self, tone: &mut Tone) -> Result<()> {
        if self.default_reltol {
            tone.circuit
                .set_hb_truncation_rtol(HB_MAX_TRUNCATION_RTOL)?;
        }
        Ok(())
    }

    // Mixing products must resolve their own spectrum even if the deck
    // permits a larger Newton error or also requests compression.
    fn ip3_readout(&self, tone: &mut Tone) -> Result<()> {
        tone.circuit.set_hb_truncation_rtol(1e-6)?;
        Ok(())
    }

    fn tone(&self, peak: f64, second: Option<(f64, f64)>) -> Result<Tone> {
        self.tone_with_builder(peak, second, self.deck.builder()?)
    }

    fn tone_with_builder(
        &self,
        peak: f64,
        second: Option<(f64, f64)>,
        mut b: zams_solve::CircuitBuilder,
    ) -> Result<Tone> {
        let ports = self.deck.rf.analyzed_ports();
        let input = ports[0].pins.each_ref().map(|name| b.node(name));
        let output = ports[1].pins.each_ref().map(|name| b.node(name));
        for (name, (hz, amplitude)) in [AC_DRIVE, " RF second tone"]
            .into_iter()
            .zip(std::iter::once((self.f1, peak)).chain(second))
        {
            let period = hz.recip();
            let drive =
                AnalyticWaveform::parse("sin", &[0., amplitude / self.rs, hz], period, period)?;
            b.named_current(
                name,
                input[1],
                input[0],
                Source::Analytic(drive),
                Z::default(),
            )?;
        }
        let circuit = self.deck.finish_circuit(b)?;
        Ok(Tone {
            resistances: self.deck.resistances(&circuit)?,
            circuit,
            input,
            output,
        })
    }

    fn reference_gain(&self, hz: f64) -> Result<f64> {
        let tone = self.tone(0., None)?;
        tone.resistances.check_implicit_dc(&tone.circuit)?;
        let [p, n] = tone.output;
        let z = tone
            .circuit
            .map_ac_frequencies(&[hz], Some(AC_DRIVE), 1, &Backend::Auto, |pt| {
                crate::probe_core::ac_difference(&pt, (p, n)).abs()
            })
            .map_err(crate::outcome::execution)?[0];
        // z is the output transimpedance for a unit Norton input current.
        let gain = 20. * (2f64.log10() + z.log10()) - 10. * (self.rs.log10() + self.rl.log10());
        if !gain.is_finite() {
            return Err("undefined small-signal RF power gain".into());
        }
        Ok(gain)
    }

    fn drive_peak(&self, pin: f64) -> Result<f64> {
        let peak = (8e-3 * self.rs).sqrt() * 10f64.powf(pin / 20.);
        let current = peak / self.rs;
        if !peak.is_finite() || !current.is_finite() || current <= 0. {
            return Err(format!("unrepresentable RF drive at {pin} dBm").into());
        }
        Ok(peak)
    }

    fn measure(&mut self, pin: f64, f2: Option<f64>) -> Result<(f64, Option<f64>)> {
        let peak = self.drive_peak(pin)?;
        let mut tone = self.tone(peak, None)?;
        if f2.is_some() {
            self.ip3_readout(&mut tone)?;
        } else {
            self.power_readout(&mut tone)?;
        }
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
            let coarse = tone.harmonics(
                period,
                self.samples,
                self.workers,
                current,
                f2,
                &mut self.strobes[0],
            )?;
            let fine = tone.harmonics(
                period,
                2 * self.samples,
                self.workers,
                current,
                f2,
                &mut self.strobes[1],
            )?;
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

pub(super) fn power_sweep(start: f64, stop: f64, step: f64) -> impl Iterator<Item = Result<f64>> {
    // Index from the origin to avoid accumulating error. Near zero, cancellation
    // makes the scale of the endpoints more relevant than the last point's ULP.
    let tolerance = 8. * f64::EPSILON * start.abs().max(stop.abs());
    let mut pin = start;
    let mut index = 0_u64;
    std::iter::from_fn(move || {
        if index != 0 {
            if pin == stop {
                return None;
            }
            let next = step.mul_add(index as f64, start);
            if next <= pin {
                pin = stop;
                return Some(Err("power sweep step too small to advance".into()));
            }
            pin = if stop - next <= tolerance { stop } else { next };
        }
        index += 1;
        Some(Ok(pin))
    })
}

fn cubic_slope(pin: f64, last_pin: f64, im3: f64, last_im3: f64) -> bool {
    let step_db = pin - last_pin;
    // A few rounding units in either dBm difference cannot establish a slope.
    let scale = pin
        .abs()
        .max(last_pin.abs())
        .max(im3.abs())
        .max(last_im3.abs())
        .max(1.);
    if step_db <= 64. * f64::EPSILON * scale {
        return false;
    }
    let slope_error = (im3 - last_im3) / step_db - 3.;
    // At fixed small-signal gain, the intercept change is exactly
    // -slope_error * step_db / 2 for both PAC and two-tone extraction.
    slope_error.abs() <= 0.1 && (0.5 * slope_error * step_db).abs() <= 0.05
}

fn check_mesh(name: &str, coarse: Z, fine: Z) -> Result<()> {
    if !coarse.is_finite() || !fine.is_finite() || (coarse - fine).abs() > 0.01 * fine.abs() {
        return Err(format!("{name} disagrees on N and 2N meshes; increase --samples").into());
    }
    Ok(())
}

fn fundamental(orbit: &ForcedOrbit, period: f64, p: Node, n: Node) -> Z {
    let v = |x: &[f64]| voltage_difference(x, (p, n));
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

fn validate_fixed_drive(flags: &Flags, mode: &str) -> Result<()> {
    if flags.get("--engine").map(String::as_str) != Some("hb") {
        return Err(format!("{mode} requires --engine hb").into());
    }
    for key in [
        "--nf",
        "--blocker",
        "--ip3",
        "--p1db",
        "--start-dbm",
        "--stop-dbm",
        "--step-db",
    ] {
        if flags.contains_key(key) {
            return Err(format!("{key} is incompatible with {mode}").into());
        }
    }
    Ok(())
}

fn fixed_dbm(flags: &Flags) -> Result<f64> {
    flags
        .get("--pin-dbm")
        .map_or(Ok(0.), |s| crate::number("--pin-dbm", s))
}

pub(super) fn fixed_drive(flags: &Flags, rs: f64) -> Result<(f64, f64, f64)> {
    drive_power(fixed_dbm(flags)?, rs)
}

fn drive_power(dbm: f64, rs: f64) -> Result<(f64, f64, f64)> {
    let available = 1e-3 * 10f64.powf(dbm / 10.);
    let peak = (8. * available * rs).sqrt();
    if !peak.is_finite() || peak <= 0. {
        return Err("--pin-dbm produces an unrepresentable drive".into());
    }
    Ok((dbm, available, peak))
}

pub(super) fn validate_tones(f1: f64, f2: Option<f64>, shooting: bool) -> Result<()> {
    if f2.is_some_and(|v| v == f1 || v == 2. * f1) {
        return Err("F2 must be distinct from F1 and 2 F1".into());
    }
    if let Some(f2) = f2.filter(|_| shooting) {
        // Shooting PAC has no harmonic truncation. The conjugate sideband
        // grids coincide whenever 2 F2 is a harmonic of the pump.
        let ratio = 2. * (f2 / f1);
        let harmonic = ratio.round();
        if !ratio.is_finite() || (ratio - harmonic).abs() <= 16. * f64::EPSILON * harmonic.max(1.) {
            return Err("shooting PAC half-integer aliasing: 2 F2 is a multiple of F1".into());
        }
    }
    Ok(())
}

pub(super) fn prepare_sweep(
    deck: &mut LoadedDeck,
    f1: f64,
    hb_harmonics: Option<usize>,
    samples: usize,
    load_pull: bool,
    workers: usize,
) -> Result<Sweep<'_>> {
    if deck
        .elements()
        .iter()
        .any(|e| matches!(e.kind, 'i' | 'v') && crate::deck::dc_source_value(&e.args).is_none())
        || deck.extra.iter().any(|(e, _)| match e {
            Extra::FileSource { .. } => true,
            Extra::Behavior { expr, .. } => expr.uses_time(),
            _ => false,
        })
    {
        return Err("RF extraction requires DC bias sources and RF port drive".into());
    }
    // Keep tight tolerances for small mixing products. On refined shooting
    // meshes, cancellation of C/h currents can leave ~0.1 pA of roundoff.
    let abstol = if hb_harmonics.is_some() {
        "1e-15"
    } else {
        "1e-13"
    };
    let default_reltol = !deck.options.contains_key("reltol");
    for (key, default) in [("reltol", "1e-9"), ("abstol", abstol), ("vntol", "1e-10")] {
        deck.options
            .entry(key.into())
            .or_insert_with(|| default.into());
    }
    deck.rf.load_pull = load_pull;
    let [input, output] = deck.rf.analyzed_ports() else {
        return Err("RF extraction requires two analyzed RF ports".into());
    };
    Ok(Sweep {
        deck,
        f1,
        rs: input.z0,
        rl: output.z0,
        samples,
        hb_harmonics,
        workers,
        default_reltol,
        strobes: Default::default(),
    })
}

pub(super) struct Linearity {
    pub gain: f64,
    pub p1db: Option<(f64, f64)>,
    pub iip3: Option<f64>,
}

// Match the driven solver's own refusal, not every failed orbit.
fn truncated(e: &dyn std::error::Error) -> bool {
    e.to_string().starts_with("harmonic truncation at K=")
}

// The gain is uncompressed at lo and the spectrum is unresolved at hi.
// Halve the interval until a resolved point shows 1 dB of compression.
fn resolved_bracket(
    sweep: &mut Sweep<'_>,
    gain: f64,
    mut lo: f64,
    mut hi: f64,
) -> Result<Option<(f64, f64)>> {
    while hi - lo > 0.02 {
        let mid = f64::midpoint(lo, hi);
        match sweep.measure(mid, None) {
            Ok((p, _)) if p <= gain + mid - 1. => return Ok(Some((lo, mid))),
            Ok(_) => lo = mid,
            Err(e) if truncated(e.as_ref()) => hi = mid,
            Err(e) => {
                return Err(crate::outcome::execution(format!(
                    "RF sweep at {mid} dBm: {e}"
                )))
            }
        }
    }
    Ok(None)
}

// Bisect the first observed gain crossing in input dBm.
fn compression_point(
    sweep: &mut Sweep<'_>,
    gain: f64,
    mut lo: f64,
    mut hi: f64,
) -> Result<(f64, f64)> {
    while hi - lo > 0.02 {
        let mid = f64::midpoint(lo, hi);
        let (p, _) = sweep
            .measure(mid, None)
            .map_err(crate::outcome::execution)?;
        if p <= gain + mid - 1. {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let at = f64::midpoint(lo, hi);
    let (p, _) = sweep.measure(at, None).map_err(crate::outcome::execution)?;
    Ok((at, p))
}

// A missing crossing or cubic region is a measurement outcome. The standalone
// command requires every extraction, while a study retains resolved metrics.
pub(super) fn linearity(
    sweep: &mut Sweep<'_>,
    compression: bool,
    f2: Option<f64>,
    powers: impl Iterator<Item = Result<f64>>,
) -> Result<Linearity> {
    let gain = sweep
        .reference_gain(sweep.f1)
        .map_err(crate::outcome::execution)?;
    let mut p1db = None;
    let mut iip3 = None;
    let mut previous_im3: Option<(f64, f64)> = None;
    let mut previous_pin: Option<f64> = None;
    for pin in powers {
        let pin = pin?;
        let pac = f2.filter(|_| iip3.is_none());
        let (pout, im3) = match sweep.measure(pin, pac) {
            Ok(point) => point,
            Err(e) => {
                // Deep compression only brackets P1dB. If its spectrum is
                // unresolved, look for the crossing below this power.
                let bracket = match previous_pin {
                    Some(lo) if compression && p1db.is_none() && truncated(e.as_ref()) => {
                        resolved_bracket(sweep, gain, lo, pin)?
                    }
                    _ => None,
                };
                let Some((lo, hi)) = bracket else {
                    return Err(crate::outcome::execution(format!(
                        "RF sweep at {pin} dBm: {e}"
                    )));
                };
                p1db = Some(compression_point(sweep, gain, lo, hi)?);
                // IIP3 cannot resolve at or above this power.
                break;
            }
        };
        let linear = gain + pin;
        if let Some(im3) = im3.filter(|_| (pout - linear).abs() <= 0.05) {
            if let Some((last_pin, last_im3)) = previous_im3 {
                if cubic_slope(pin, last_pin, im3, last_im3) {
                    iip3 = Some(pin + 0.5 * (linear - im3));
                }
            }
            previous_im3 = Some((pin, im3));
        } else {
            previous_im3 = None;
        }
        if compression && p1db.is_none() && pout <= linear - 1. {
            let lo = previous_pin.ok_or("P1dB below first sweep point; lower --start-dbm")?;
            p1db = Some(compression_point(sweep, gain, lo, pin)?);
        }
        if (!compression || p1db.is_some()) && (f2.is_none() || iip3.is_some()) {
            break;
        }
        previous_pin = Some(pin);
    }
    Ok(Linearity { gain, p1db, iip3 })
}

pub(super) fn run(
    deck: &mut LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let load_pull = flags.contains_key("--load-pull");
    let hot_s = flags.contains_key("--hot-s");
    let summary = summary::requested(flags)?;
    if summary
        && (!flags.contains_key("--ip3")
            || ["--p1db", "--blocker", "--nf", "--hot-s", "--load-pull"]
                .iter()
                .any(|key| flags.contains_key(*key)))
    {
        return Err("--report summary requires --ip3 F2 alone".into());
    }
    if hot_s && load_pull {
        return Err("--hot-s is incompatible with --load-pull".into());
    }
    if hot_s || load_pull {
        validate_fixed_drive(flags, if hot_s { "--hot-s" } else { "--load-pull" })?;
    }
    if hot_s {
        required(flags, "--pin-dbm")?;
    }
    if !hot_s
        && ["--phase-deg", "--predict-gamma"]
            .iter()
            .any(|k| flags.contains_key(*k))
    {
        return Err("--phase-deg and --predict-gamma require --hot-s".into());
    }
    if !load_pull
        && ["--gamma", "--harmonic-loads"]
            .iter()
            .any(|k| flags.contains_key(*k))
    {
        return Err("--gamma and --harmonic-loads require --load-pull".into());
    }
    if !hot_s && !load_pull && flags.contains_key("--pin-dbm") {
        return Err("--pin-dbm requires --hot-s or --load-pull".into());
    }
    let qphb = flags.get("--engine").is_some_and(|s| s == "qphb");
    let blocker = flags.get("--blocker");
    if blocker.is_some() && !qphb {
        return Err("--blocker requires --engine qphb".into());
    }
    if flags.contains_key("--wanted-dbm") && blocker.is_none() {
        return Err("--wanted-dbm requires --blocker".into());
    }
    let compression = flags.contains_key("--p1db");
    if flags.contains_key("--fund2") && !(compression && qphb) {
        return Err("--fund2 requires --engine qphb --p1db".into());
    }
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
    let positive = |key| -> Result<f64> {
        let v = scalar(required(flags, key)?)?;
        if v <= 0. {
            return Err(format!("{key} must be positive").into());
        }
        Ok(v)
    };
    let f2 = flags.get("--ip3").map(|_| positive("--ip3")).transpose()?;
    if !hot_s && !load_pull && !compression && f2.is_none() && blocker.is_none() {
        return Err(
            "RF extraction requires --p1db, --ip3 F2, --blocker F2, --hot-s or --load-pull".into(),
        );
    }
    let ports = deck.rf.analyzed_ports();
    if ports.len() != 2 {
        return Err("RF extraction requires two analyzed RF ports".into());
    }
    let impedance = |key, default| {
        if (hot_s || load_pull) && !flags.contains_key(key) {
            Ok(default)
        } else {
            positive(key)
        }
    };
    let rs = impedance("--rs", ports[0].z0)?;
    let rl = impedance("--rl", ports[1].z0)?;
    let (f1, hb_harmonics) = match flags
        .get("--engine")
        .map(String::as_str)
        .unwrap_or("shooting")
    {
        "shooting" => {
            if flags.contains_key("--harmonics") || flags.contains_key("--fund") {
                return Err("--fund and --harmonics require --engine hb".into());
            }
            crate::periodic::bind_fixed_load_controls(deck, flags)?;
            (positive("--f1")?, None)
        }
        "qphb" => {
            if flags.contains_key("--samples") {
                return Err("--samples requires the shooting engine".into());
            }
            if compression
                && f2.is_none()
                && blocker.is_none()
                && !flags.contains_key("--fund2")
                && deck.rf.fund2.is_none()
            {
                // With only one specified carrier the second source is off.
                let (f, k) = super::hb::prepare(deck, flags)?;
                (f, Some(k))
            } else {
                (super::hb::fundamental(deck, flags)?, None)
            }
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
        _ => return Err("--engine requires shooting, hb, qphb or envlp".into()),
    };
    validate_tones(f1, f2, !qphb && hb_harmonics.is_none())?;
    let opt = |k, default| flags.get(k).map_or(Ok(default), |s| crate::number(k, s));
    let start = opt("--start-dbm", -50.)?;
    let stop = opt("--stop-dbm", if qphb && !compression { -20. } else { 20. })?;
    let step = opt("--step-db", 3.)?;
    let samples = flags
        .get("--samples")
        .map_or(Ok(64), |s| crate::integer::<usize>(s))?;
    if stop <= start || step <= 0. || start + step <= start || !(20..=65536).contains(&samples) {
        return Err("require increasing dBm limits, positive step and 20..65536 samples".into());
    }
    deck.rf.ports[0].z0 = rs;
    deck.rf.ports[1].z0 = rl;
    let mut sweep = prepare_sweep(deck, f1, hb_harmonics, samples, load_pull, workers)?;
    if hot_s {
        return hot_s::run(&sweep, flags, table);
    }
    if load_pull {
        return load_pull::run(&sweep, flags, table);
    }
    let powers = power_sweep(start, stop, step);
    if qphb && hb_harmonics.is_none() {
        return qp::run(sweep, flags, table, f2, powers, summary);
    }
    let Linearity { gain, p1db, iip3 } = linearity(&mut sweep, compression, f2, powers)?;
    if f2.is_some() && iip3.is_none() {
        return Err("no resolved small-signal cubic IM3 region in power sweep".into());
    }
    if compression && p1db.is_none() {
        return Err("power sweep did not bracket 1 dB compression".into());
    }
    let mut columns = vec!["f1_hz", "gain_db"];
    let mut values = vec![f1, gain];
    if let Some((input, output)) = p1db {
        columns.extend(["input_p1db_dbm", "output_p1db_dbm"]);
        values.extend([input, output]);
    }
    if let (Some(f2), Some(input)) = (f2, iip3) {
        if summary {
            return summary::ip3(table, [f1, f2], 0, gain, (input, input + gain));
        }
        columns.extend(["f2_hz", "iip3_dbm", "oip3_dbm"]);
        values.extend([f2, input, input + gain]);
    }
    table.columns(columns.into_iter().map(String::from))?;
    table.numeric_row(values.into_iter().map(Some));
    Ok(())
}

#[test]
fn power_sweep_includes_one_endpoint_and_rejects_roundoff_slopes() -> Result<()> {
    let points = power_sweep(-13., -1., 0.6).collect::<Result<Vec<_>>>()?;
    assert_eq!(points.len(), 21);
    assert_eq!(points.last(), Some(&-1.));
    assert_eq!(
        power_sweep(-2., 1., 2.).collect::<Result<Vec<_>>>()?,
        [-2., 0., 1.]
    );
    assert!(!cubic_slope(
        -1.,
        -1.0000000000000049,
        -43.,
        -43.000000000000014
    ));
    assert!(cubic_slope(-1., -1.6, -43., -44.8));
    Ok(())
}
