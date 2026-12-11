#[path = "support/bsim4.rs"]
mod bsim4;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use std::path::Path;
use zams_solve::{
    adjoint::{AdjointTape, ParamScope, ScopedParam},
    CircuitBuilder, Config, Method, Node, Result, Simulator, Source, GROUND,
};

const STOP: f64 = 80e-12;

struct Card<'a> {
    model: &'a str,
    params: &'a [(&'a str, f64)],
}

impl Card<'_> {
    fn circuit(
        &self,
        library: &Path,
        change: Option<(&ScopedParam, f64)>,
    ) -> Result<(Simulator, [Node; 2])> {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(library)? };
        let supply = b.node("supply");
        let gate = b.node("gate");
        b.voltage(supply, GROUND, Source::Dc(1.2));
        b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.85), (STOP, 1.05)]));
        let drains = [b.node("target"), b.node("sibling")];
        for (index, drain) in drains.into_iter().enumerate() {
            let settings = |scope, nominal: &[(&str, f64)]| {
                nominal
                    .iter()
                    .map(|&(name, value)| {
                        let delta = change
                            .filter(|(p, _)| {
                                p.instance == index && p.scope == scope && p.name == name
                            })
                            .map_or(0., |(_, delta)| delta);
                        (name.to_owned(), value + delta)
                    })
                    .collect::<Vec<_>>()
            };
            b.resistor(supply, drain, 2000.);
            b.capacitor(drain, GROUND, 20e-15);
            b.add_osdi_instance(
                self.model,
                &settings(ParamScope::Model, self.params),
                &[],
                &settings(
                    ParamScope::Instance,
                    &[("w", 2e-6), ("l", 0.5e-6), ("delvto", 0.01)],
                ),
                &[drain, gate, GROUND, GROUND],
                27.,
            )?;
        }
        let cfg = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: STOP / 8.,
            max_step: STOP / 8.,
            ..Default::default()
        };
        Ok((Simulator::new(b.build()?, cfg, vec![], true)?, drains))
    }

    fn check(&self, library: &Path, probes: &[(ParamScope, &str, f64)]) -> Result<()> {
        let (mut sim, [target, sibling]) = self.circuit(library, None)?;
        let params: Vec<_> = probes
            .iter()
            .map(|&(scope, name, step)| ScopedParam {
                instance: 0,
                scope,
                name: name.into(),
                step,
            })
            .collect();
        let tape = AdjointTape::record(&mut sim, STOP)?;
        let mut objective = vec![0.; sim.x.len()];
        objective[target.0] = 1.;
        objective[sibling.0] = -1.;
        let sibling_residuals = || -> Result<[u64; 2]> {
            let f = sim.circuit.flow(STOP, &sim.x)?;
            let q = sim.circuit.charges_at(STOP, &sim.x)?;
            Ok([f[sibling.0].to_bits(), q[sibling.0].to_bits()])
        };
        let before = sibling_residuals()?;
        let gradients = tape.param_gradient_scoped(&objective, &params, 2)?;
        assert_eq!(sibling_residuals()?, before);
        for (p, adj) in params.iter().zip(gradients) {
            // Rebuild and integrate the whole circuit on both sides, changing
            // only the selected device. Use a different step from the probe.
            let endpoint = |delta| -> Result<f64> {
                let (mut fd, [target, sibling]) = self.circuit(library, Some((p, delta)))?;
                fd.advance(STOP)?;
                Ok(fd.voltage(target) - fd.voltage(sibling))
            };
            let h = 2. * p.step;
            let fd = (endpoint(h)? - endpoint(-h)?) / (2. * h);
            let err = ((adj - fd) / fd).abs();
            eprintln!(
                "{} {} adj={adj:e} fd={fd:e} relative error={err:e}",
                self.model, p.name
            );
            assert!(err < 0.01);
        }
        Ok(())
    }
}

#[test]
fn scoped_adjoints_agree_with_central_fd() -> std::result::Result<(), Box<dyn std::error::Error>> {
    use ParamScope::{Instance, Model};
    let bundle = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !bundle.try_exists()? {
        eprintln!("skipping scoped adjoint test: missing OSDI bundle");
        return Ok(());
    }
    Card {
        model: "PSP103VA",
        params: &[("swgeo", 1.), ("vfbo", -0.95), ("uo", 0.05)],
    }
    .check(
        &bundle.join("osdi/psp103.osdi"),
        &[
            (Model, "vfbo", 1e-5),
            (Model, "uo", 1e-6),
            (Instance, "w", 1e-10),
            (Instance, "delvto", 1e-5),
        ],
    )?;
    let bsim4 = bsim4::prepare(&bundle)?;
    Card {
        model: "bsim4va",
        params: &[("vth0", 0.65), ("u0", 0.06)],
    }
    .check(
        &bsim4,
        &[
            (Model, "vth0", 1e-5),
            (Model, "u0", 1e-6),
            (Instance, "w", 1e-10),
            (Instance, "delvto", 1e-5),
        ],
    )?;
    std::fs::remove_file(bsim4)?;
    Ok(())
}
