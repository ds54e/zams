//! Adaptive Trap regressions on the unforced accepted mesh.
#[path = "../support/mock_mos.rs"]
mod mock_mos;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use zams_solve::*;

// The CLI stamps K cards as cross terms in the winding fluxes.
struct Mutual([Node; 2], f64);

impl DeviceEval for Mutual {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn charge_entry(&self, r: usize, c: usize) -> bool {
        r != c
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.q.copy_from_slice(&[-self.1 * p.x[1], -self.1 * p.x[0]]);
        s.jq[1] = -self.1;
        s.jq[2] = -self.1;
        EvalFlags::default()
    }
}

fn sample(step: &DenseStep, node: Node, times: [f64; 2], values: &mut [f64; 2]) {
    for (t, value) in times.into_iter().zip(values) {
        if step.start < t && t <= step.end {
            *value = step.node_at(node, (t - step.start) / (step.end - step.start));
        }
    }
}

#[test]
fn delayed_sine_resolves_secondary_flux_after_trap_restart() -> Result<()> {
    for rtol in [1e-7, 1e-9] {
        let deck = parse_spice_str(
            &format!(
                "Loaded transformer
I1 0 p SIN(0 10m 1k 100u) AC 10m
Lp p 0 10m
Ls s 0 40m
R2 s 0 1Meg
.tran 1u 200u
.options method=trap reltol={rtol} vntol=1e-9 abstol=1e-14
.end"
            ),
            None,
        )?;
        for k in [0.99, 0.] {
            // SAFETY: This literal deck has no native libraries.
            let mut b = unsafe { deck.circuit_builder()? };
            let ip = b.lookup_branch("lp")?;
            let is = b.lookup_branch("ls")?;
            b.record_sens_mutual("k1", (ip, is), (0.01, 0.04), k);
            b.device(Box::new(Mutual(
                [ip, is],
                k * 0.01_f64.sqrt() * 0.04_f64.sqrt(),
            )));
            let p = b.node("p");
            let s = b.node("s");
            let mut sim = Simulator::new(b.build()?, deck.transient_config()?, vec![], true)?;
            let mut values = [f64::NAN; 2];
            let mut peak = 0_f64;
            let mut crossing = false;
            let mut projected = false;
            while sim.time < 200e-6 {
                let (step, _) = sim.step(200e-6)?;
                if (step.start - 100e-6).abs() < 1e-18 {
                    // At fixed flux the currents are still zero. The load
                    // holds V(s) at zero while V(p) jumps to Lp*(1-K²)*I'.
                    let vp = 0.01 * (1. - k * k) * 10. * std::f64::consts::TAU;
                    assert!((step.first[p.0] - vp).abs() < 1e-12);
                    assert!(step.first[s.0].abs() < 1e-12);
                    assert_eq!([step.first[ip.0], step.first[is.0]], [0., 0.]);
                    projected = true;
                }
                sample(&step, s, [100.1e-6, 100.3e-6], &mut values);
                let v = Quadratic::through(
                    step.first[s.0],
                    step.stage[s.0],
                    step.last[s.0],
                    step.middle,
                );
                peak = peak.max(v.c.abs()).max(step.last[s.0].abs());
                let vertex = -v.b / (2. * v.a);
                if (0. ..1.).contains(&vertex) {
                    peak = peak.max(v.at(vertex).abs());
                }
                crossing |= !Quadratic { c: v.c - 1.3, ..v }.roots().is_empty();
            }
            assert!(projected);
            eprintln!("k={k} rtol={rtol} secondary peak={peak} V");
            assert!(
                peak <= 1.2441 && !crossing,
                "rtol={rtol} peak={peak} crossing={crossing}"
            );
            if k == 0. {
                assert_eq!(peak, 0.);
            } else {
                assert!((values[0] - 1.14195).abs() < 1e-4, "{values:?}");
                assert!((values[1] - 1.24338).abs() < 1e-4, "{values:?}");
            }
        }
    }
    Ok(())
}

fn common_source(tmax: f64, chord_depth: u8, tral: bool) -> Result<[f64; 2]> {
    let mut deck = parse_spice_str(
        &format!(
            "Common source
.model n mos4
VDD vdd 0 1.8
VG g 0 sin(.2 .2005 100u)
R1 vdd out 1meg
M1 out g 0 0 n w=400u l=1u
C1 out 0 1m
.tran 100 10000 0 {tmax}
.end"
        ),
        None,
    )?;
    deck.libraries.push(mock_mos::mock_mos().to_owned());
    // SAFETY: The only library is the repository's MOS4 test fixture.
    let circuit = unsafe { deck.build_circuit()? };
    let out = circuit.node("out").unwrap();
    let gate = circuit.node("g").unwrap();
    let mut config = deck.transient_config()?;
    config.chord_depth = chord_depth;
    config.tral = tral.then(TralConfig::default);
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    let mut values = [f64::NAN; 2];
    let mut charge = 0.;
    let mut sampled_peak = false;
    while sim.time < 3200. {
        let (step, _) = sim.step(10000.)?;
        sampled_peak |= step.end == 2500.;
        // The mock stores Vgs in its sole limiter slot.
        assert_eq!(sim.accepted_osdi_states(0).unwrap()[0], step.last[gate.0]);
        sample(&step, out, [3000., 3200.], &mut values);
        // Throughout this pulse the channel is in saturation, beta = 4 A/V².
        let current = |x: &[f64]| 2. * (x[gate.0] - 0.4).max(0.).powi(2);
        let mean = if step.method == Method::BackwardEuler {
            current(&step.last)
        } else {
            0.5 * (current(&step.first) + current(&step.last))
        };
        charge += (step.end - step.start) * mean;
    }
    assert!(sampled_peak, "missed the gate maximum at tmax={tmax}");
    eprintln!("tmax={tmax} depth={chord_depth} tral={tral} output={values:?} V");
    assert!(charge <= 112.5e-6, "tmax={tmax} charge={charge}");
    Ok(values)
}

#[test]
fn native_mos4_resolves_short_conduction_around_gate_peak() -> Result<()> {
    let fine = common_source(1., 1, false)?;
    for (depth, tral) in [(1, false), (3, false), (1, true)] {
        let coarse = common_source(500., depth, tral)?;
        for (i, expected) in [1.8448283, 1.8359488].into_iter().enumerate() {
            assert!((fine[i] - expected).abs() < 1e-3, "{fine:?}");
            assert!((coarse[i] - expected).abs() < 1e-3, "{coarse:?}");
            assert!((coarse[i] - fine[i]).abs() < 1e-3, "{coarse:?} vs {fine:?}");
        }
    }
    Ok(())
}
