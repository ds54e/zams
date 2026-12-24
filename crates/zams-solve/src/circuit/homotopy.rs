//! Last resort after the entire ordinary DC portfolio has failed.
use super::{is_fatal_osdi_error, Backend, Circuit, DcSteps, DcTerms};
use crate::{error, integrate::NativeImage, Result};
use std::sync::atomic::AtomicBool;

impl Circuit {
    /// Alias for [Self::dc]. All standard DC solves now try the nested
    /// ramp after the ordinary portfolio is exhausted.
    pub fn dc_with_homotopy(&self, t: f64, backend: &Backend) -> Result<Vec<f64>> {
        self.dc(t, backend)
    }

    /// Start with all independent drives off. A nonzero shunt is essential
    /// here because cutoff can make the zero-bias Jacobian singular.
    #[cold]
    pub(super) fn nested_dc(
        &self,
        t: f64,
        backend: &Backend,
        terms: DcTerms,
        history: &Option<NativeImage>,
    ) -> Result<Vec<f64>> {
        let stop = AtomicBool::new(false);
        let solve = |seed: &[f64], alpha, g| {
            self.native_restore(history)?;
            self.dc_newton(t, seed, backend, DcTerms { alpha, g, ..terms }, &stop)
        };
        let mut steps = DcSteps::default();
        let mut alpha = 0.;
        let mut step: f64 = 0.125;
        let mut x = solve(&vec![0.; self.core.init.len()], alpha, 1e-3)?;
        // Predict constrained rails exactly. Otherwise the first tangent
        // still sees every supply-controlled device in cutoff.
        let rails: Vec<_> = self
            .startup_voltage_sources()
            .filter_map(|(law, i)| {
                let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
                let (rail, sign) = super::circuit_components::grounded_rail(p, n)?;
                let mut v = self.source_value(terms, i, t, false);
                if let Some(tr) = self.transitions.iter().find(|tr| tr.branch == law.row) {
                    v += tr.value(t);
                }
                Some((rail.0, sign * v))
            })
            .collect();
        // Dyadic steps reach one exactly. Bound total work as well as
        // consecutive halvings, including when progress is very slow.
        for _ in 0..128 {
            let next = (alpha + step).min(1.);
            // Start each trial from the last accepted bias. Reduce the
            // initial shunt with the interval so a cutback also reduces
            // the displacement of high-impedance nodes.
            let interval = next - alpha;
            let mut g = 1e-8 * interval;
            let mut reductions = 0;
            let trial = (|| {
                let mut seed = x.clone();
                for &(row, voltage) in &rails {
                    seed[row] = voltage * next;
                }
                let mut y = solve(&seed, next, g)?;
                while g > 1e-12 {
                    g *= 0.01;
                    y = solve(&y, next, g)?;
                    reductions += 1;
                }
                solve(&y, next, 0.)
            })();
            match trial {
                Ok(y) => {
                    x = y;
                    alpha = next;
                    if let Some(trace) = &self.doctor {
                        trace.lock().unwrap().reached = Some(alpha);
                    }
                    steps.sources += 1;
                    steps.gmin += reductions;
                    if alpha == 1. {
                        self.native_restore(history)?;
                        if !self.dc_balanced(t, &x, terms)? {
                            return Err(error("nested DC failed the unshunted residual check"));
                        }
                        let mut w = self.workspace.lock().unwrap();
                        w.dc_stats.stage = 6;
                        w.dc_stats.steps = steps;
                        return Ok(x);
                    }
                    step = (step * 2.).min(0.25);
                }
                Err(e) if is_fatal_osdi_error(&e) || interval <= 1. / 65536. => return Err(e),
                Err(_) => {
                    steps.cutbacks += 1;
                    step = interval * 0.5;
                }
            }
        }
        Err(error("nested DC source step limit"))
    }
}
