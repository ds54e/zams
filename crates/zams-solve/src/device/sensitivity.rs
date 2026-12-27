use super::{DeviceEval, LocalStamp};

/// BJT and JFET model-card coordinates at fixed local terminal voltages.
/// The tape contracts both residuals, while DC only uses the current rows.
pub(crate) trait TransistorSensitivity: DeviceEval {
    fn parameters(&self) -> Vec<(&'static str, f64)>;
    fn partial(&self, axis: &str, x: &[f64], out: &mut LocalStamp) -> crate::Result<()>;
}

#[cfg(test)]
pub(super) fn certify_transistor<const N: usize>(
    axes: [(&str, f64); N],
    deck: impl Fn([f64; N]) -> String,
) -> crate::Result<()> {
    use crate::adjoint::{AdjointTape, TransientObjective, TransientParameter};
    use crate::{linear::Backend, parse_netlist, Config, Simulator, GROUND};
    const H: f64 = 2e-10;
    const STOP: f64 = 5.1e-9;
    let build = |values| {
        parse_netlist(&format!(
            ".options reltol=1e-10 abstol=1e-15 vntol=1e-12\n{}",
            deck(values)
        ))
    };
    let config = |workers| Config {
        initial_step: H,
        max_step: H,
        adaptive: false,
        osdi_workers: workers,
        ..Config::default()
    };
    let nominal = axes.map(|(_, v)| v);
    let params = axes.map(|(key, _)| TransientParameter::Primitive(key.to_ascii_uppercase()));
    let backend = &Backend::Auto;

    // Recording derivatives must preserve DC and every accepted state
    // under the default adaptive controller, including stage times.
    let reference = |workers, record| -> crate::Result<_> {
        let mut c = parse_netlist(&deck(nominal))?;
        c.set_osdi_workers(workers);
        let mut bits = c
            .operating_point(None, None, backend)?
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>();
        let mut sim = Simulator::new(
            c,
            Config {
                osdi_workers: workers,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        if record {
            AdjointTape::record(&mut sim, STOP)?;
        } else {
            while sim.time < STOP {
                sim.step(STOP)?;
            }
        }
        bits.push(sim.trajectory_digest().unwrap());
        bits.extend(sim.x.iter().map(|v| v.to_bits()));
        Ok(bits)
    };
    let baseline = reference(1, false)?;
    for workers in [1, 4] {
        assert_eq!(reference(workers, true)?, baseline);
    }

    let run = |workers| -> crate::Result<_> {
        let c = build(nominal)?;
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap();
        let dc = c.dc_sensitivity((out, GROUND), backend)?;
        let mismatch =
            c.dc_mismatch_projected((out, GROUND), &params, &[[(0, 1.)]], None, backend)?;
        let mut sim = Simulator::new(c, config(workers), vec![], true)?;
        let tape = AdjointTape::record(&mut sim, STOP)?;
        let (terminal, tran) =
            tape.objective_gradient(TransientObjective::Terminal(out), &params, workers)?;
        let mut bits = vec![dc.points[0].output.re.to_bits(), terminal.to_bits()];
        for (t, x) in tape.samples() {
            bits.push(t.to_bits());
            bits.extend(x.iter().map(|v| v.to_bits()));
        }
        let mut gradients = [[0.; 2]; N];
        for (i, (name, value)) in axes.into_iter().enumerate() {
            let j = dc.parameters.iter().position(|p| p.0 == name).unwrap();
            assert_eq!(dc.parameters[j].1, value);
            assert_eq!(tran[i].nominal, value);
            assert_eq!(mismatch.parameters[i].nominal, value);
            assert_eq!(
                mismatch.parameters[i].derivative,
                dc.points[0].derivatives[j].re
            );
            gradients[i] = [dc.points[0].derivatives[j].re, tran[i].derivative];
            bits.extend(gradients[i].map(f64::to_bits));
        }
        Ok((gradients, bits))
    };
    let (analytic, bits) = run(1)?;
    assert_eq!(run(4)?.1, bits);

    // Independent forward solves, including DC initialization, on one
    // fixed TR-BDF2 mesh. Both central differences must pass on their own.
    let sample = |values| -> crate::Result<_> {
        let mut c = build(values)?;
        let out = c.node("out").unwrap();
        let dc = c.operating_point(None, None, backend)?[out.0];
        let mut sim = Simulator::new(c, config(1), vec![], true)?;
        while sim.time < STOP {
            sim.step(STOP)?;
        }
        Ok([dc, sim.x[out.0]])
    };
    let mut peak = [0_f64; 2];
    for (i, (name, value)) in axes.into_iter().enumerate() {
        for fraction in [2e-4, 1e-4] {
            let mut plus = nominal;
            let mut minus = nominal;
            plus[i] += fraction * value.abs();
            minus[i] -= fraction * value.abs();
            let hi = sample(plus)?;
            let lo = sample(minus)?;
            for (k, analysis) in ["dc", "tran"].into_iter().enumerate() {
                let fd = (hi[k] - lo[k]) / (plus[i] - minus[i]);
                let relative = ((analytic[i][k] - fd) / fd).abs();
                peak[k] = peak[k].max(relative);
                assert!(
                    relative <= 1e-6,
                    "{analysis} {name} h/p={fraction}: analytic={} fd={fd} rel={relative}",
                    analytic[i][k]
                );
            }
        }
    }
    eprintln!(
        "{:?} maximum relative errors DC={:.3e} transient={:.3e}",
        axes.map(|p| p.0),
        peak[0],
        peak[1]
    );
    Ok(())
}
