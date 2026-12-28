//! Issue #1224. Compare the Touchstone channel in d.sp with the discrete eq.sp.
use super::{touchstone64::parse_touchstone, PassiveModel, C};
use crate::{
    Circuit, CircuitBuilder, Config, DeviceEval, DiodeModel, EvalFlags, EvalPoint, LocalStamp,
    Method, Node, PulseWaveform, Result, Simulator, Source, Tline, GROUND,
};
use std::fmt::Write;
use std::sync::Arc;

const TD: f64 = 0.31e-9;
const PRINT: f64 = 20e-12;
const STOP: f64 = 10e-9;

// Touchstone 1.0 lists S21 before S12. Keep the 15 significant digits
// of the reported file and let the fitter estimate the flight time.
fn channel(reverse: f64) -> Result<PassiveModel> {
    let mut s2p = String::from("# Hz S RI R 50\n");
    for i in 0..=1000 {
        let hz = f64::from(i) * 2e7;
        let w = std::f64::consts::TAU * hz;
        let (s, c) = (-w * TD).sin_cos();
        let h = C::new(c, s) / C::new(1., w * 25e-12);
        let r = h * reverse;
        writeln!(
            s2p,
            "{hz} 0 0 {:.14e} {:.14e} {:.14e} {:.14e} 0 0",
            h.re, h.im, r.re, r.im
        )
        .unwrap();
    }
    let data = parse_touchstone(&s2p, Some(2)).unwrap();
    assert_eq!(data.references(), [50., 50.]);
    assert_eq!(data.samples().len(), 1001);
    let mut hz = Vec::new();
    let mut samples = Vec::new();
    for sample in data.samples() {
        hz.push(sample.freq_hz);
        samples.extend_from_slice(&sample.s);
    }
    PassiveModel::fit(2, &hz, &samples, 1, None)
}

struct Cubic([Node; 2]);
impl DeviceEval for Cubic {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn behavioral_source(&self) -> Option<&str> {
        Some("B1 b 0 I=1m*v(b)*v(b)*v(b)")
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
        let v = p.x[0];
        let i = 1e-3 * v * v * v;
        let g = 3e-3 * v * v;
        stamp.f.copy_from_slice(&[i, -i]);
        stamp.jf.copy_from_slice(&[g, 0., -g, 0.]);
        EvalFlags::default()
    }
}

#[derive(Clone, Copy, Debug)]
enum Load {
    Clamps,
    Cubic,
    ClampsWithCap,
}

fn circuit(channel: Option<Arc<PassiveModel>>, load: Load) -> Result<(Circuit, Node)> {
    let mut b = CircuitBuilder::new();
    let [src, tx, rx] = ["in", "a", "b"].map(|name| b.node(name));
    let pulse = [0., 2., 0.5e-9, 100e-12, 100e-12, 2e-9, 5e-9];
    let drive = PulseWaveform::from_spice(&pulse, PRINT, STOP)?;
    b.voltage(src, GROUND, Source::Pulse(drive));
    b.resistor(src, tx, 50.);
    if let Some(model) = channel {
        b.passive_nport(&[(tx, GROUND, 50.), (rx, GROUND, 50.)], model)?;
    } else {
        b.set_newton_tolerances(1e-6, 1e-12, 1e-8)?;
        let [x, m] = ["x", "m"].map(|name| b.node(name));
        b.tline(Tline {
            p1: tx,
            n1: GROUND,
            p2: x,
            n2: GROUND,
            z0: 50.,
            td: TD,
        })?;
        b.resistor(x, m, 50.);
        b.resistor(m, rx, 50.);
        b.inductor(x, rx, 1.25e-9);
        b.capacitor(m, GROUND, 0.5e-12);
    }
    b.resistor(rx, GROUND, 50.);
    if matches!(load, Load::Cubic) {
        b.device(Box::new(Cubic([rx, GROUND])));
    } else {
        let vdd = b.node("vdd");
        b.voltage(vdd, GROUND, Source::Dc(0.4));
        let diode = DiodeModel {
            vt: 300.15 * (1.380649e-23 / 1.602176634e-19),
            isat: 1e-14,
            rs: 2.,
            ..Default::default()
        };
        b.diode_model(rx, vdd, diode)?;
        b.diode_model(GROUND, rx, diode)?;
        if matches!(load, Load::ClampsWithCap) {
            b.capacitor(rx, GROUND, 1e-15);
        }
    }
    Ok((b.build()?, rx))
}

// Sample dense output without imposing additional steps at print times.
fn trace((circuit, rx): &(Circuit, Node), config: Config) -> Result<(u64, Vec<u64>)> {
    let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
    let mut values = vec![sim.voltage(*rx).to_bits()];
    let mut times = (1..=500).map(|i| f64::from(i) * PRINT).peekable();
    while sim.time < STOP {
        let (step, _) = sim.step(STOP)?;
        while let Some(time) = times.next_if(|&t| t <= step.end) {
            let u = (time - step.start) / (step.end - step.start);
            values.push(step.node_at(*rx, u).to_bits());
        }
        sim.recycle_step(step);
    }
    sim.finish_transient()?;
    assert_eq!(values.len(), 501);
    Ok((sim.trajectory_hash, values))
}

fn check_load(load: Load) -> Result<()> {
    let reference = Config {
        method: Method::SpiceTrap,
        rtol: 1e-6,
        atol: 1e-8,
        initial_step: PRINT * 0.01,
        max_step: 1e-12,
        ..Default::default()
    };
    let (_, expected) = trace(&circuit(None, load)?, reference)?;
    // The source is matched, so attenuating S12 cannot change V(b).
    // Both cases must resolve the same smooth arrival at the load.
    for reverse in [1., 0.9] {
        let d = circuit(Some(Arc::new(channel(reverse)?)), load)?;
        for method in [
            Method::SpiceTrap,
            Method::Gear2,
            Method::BackwardEuler,
            Method::TrBdf2,
        ] {
            for (max_step, limit) in [(PRINT, 150e-6), (1e-12, 25e-6)] {
                let run = |osdi_workers| {
                    trace(
                        &d,
                        Config {
                            method,
                            osdi_workers,
                            max_step,
                            atol: 1e-6,
                            initial_step: PRINT * 0.01,
                            ..Default::default()
                        },
                    )
                };
                let serial = run(1)?;
                let case = format!("{load:?} {method:?} S12/S21={reverse} TMAX={max_step:e}");
                for workers in [4, 8] {
                    assert_eq!(serial, run(workers)?, "{case} {workers}T");
                }
                let peak = serial
                    .1
                    .iter()
                    .zip(&expected)
                    .map(|(&v, &r)| (f64::from_bits(v) - f64::from_bits(r)).abs())
                    .max_by(f64::total_cmp)
                    .unwrap();
                eprintln!("{case} peak error {peak:e} V");
                assert!(peak < limit, "{case} peak error {peak:e} V");
            }
        }
    }
    Ok(())
}

#[test]
fn delayed_pole_drives_zero_charge_clamps() -> Result<()> {
    check_load(Load::Clamps)
}

#[test]
fn delayed_pole_drives_cubic_source() -> Result<()> {
    check_load(Load::Cubic)
}

#[test]
fn delayed_pole_drives_clamps_with_one_ff() -> Result<()> {
    check_load(Load::ClampsWithCap)
}
