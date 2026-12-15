//! Independent Pelgrom draws for scalar real OSDI instance parameters.
use super::{native_error, Backend, Circuit, ParamScope};
use crate::{error, noise, Result};
use std::{collections::BTreeSet, sync::Arc};
use zams_osdi::OsdiError;

/// A mismatch coordinate in OSDI assembly order. With W and L in metres,
/// the coefficient is in native parameter units times metres.
#[derive(Clone, Copy, Debug)]
pub struct PelgromParameter<'a> {
    pub instance: usize,
    pub parameter: &'a str,
    pub coefficient: f64,
}

struct Coordinate<'a> {
    spec: PelgromParameter<'a>,
    id: u32,
    mean: f64,
    sigma: f64,
}

/// Independent additive Gaussian mismatch with sigma = coefficient / sqrt(total gate area).
/// W is total width except in per-finger geometry mode (SWGEO=0).
/// Nominal parameter values and geometry come from the configured native instances.
pub struct PelgromMismatch<'a> {
    template: &'a Circuit,
    coordinates: Vec<Coordinate<'a>>,
}

impl<'a> PelgromMismatch<'a> {
    pub fn new(template: &'a Circuit, specs: &[PelgromParameter<'a>]) -> Result<Self> {
        let workspace = template.workspace.lock().unwrap();
        let native = workspace
            .native
            .as_ref()
            .ok_or_else(|| error("no OSDI instances"))?;
        let mut pool = native.pool.lock().unwrap();
        let mut seen = BTreeSet::new();
        let mut coordinates = Vec::with_capacity(specs.len());
        for &spec in specs {
            let arena = pool
                .devices
                .get_mut(spec.instance)
                .ok_or_else(|| error(format!("unknown OSDI instance {}", spec.instance)))?;
            let id = arena
                .real_instance_param_id(spec.parameter)
                .map_err(native_error)?;
            if !seen.insert((spec.instance, id)) {
                return Err(error(format!(
                    "duplicate mismatch coordinate {} on instance {}",
                    spec.parameter, spec.instance
                )));
            }
            let mut read = |name| {
                arena
                    .get_real_param(ParamScope::Instance, name)
                    .map_err(native_error)
            };
            let (w, l) = (read("w")?, read("l")?);
            let mean = read(spec.parameter)?;
            let per_finger = match arena.get_int_param(ParamScope::Model, "swgeo") {
                Ok(mode) => mode == 0,
                Err(OsdiError::UnknownParam(_)) => false,
                Err(e) => return Err(native_error(e)),
            };
            let mut factor = |name| match arena.get_real_param(ParamScope::Instance, name) {
                Ok(value) => Ok(value),
                Err(OsdiError::UnknownParam(_)) => Ok(1.),
                Err(OsdiError::UnsupportedFeature(_)) => arena
                    .get_int_param(ParamScope::Instance, name)
                    .map(f64::from)
                    .map_err(native_error),
                Err(e) => Err(native_error(e)),
            };
            let mult = factor("mult")?;
            let nf = factor("nf")?;
            let mut sqrt_area = w.sqrt() * l.sqrt() * mult.sqrt();
            if per_finger {
                sqrt_area *= nf.sqrt();
            }
            if !sqrt_area.is_finite() || sqrt_area <= 0. || !nf.is_finite() || nf <= 0. {
                return Err(error(format!(
                    "invalid Pelgrom geometry on instance {}",
                    spec.instance
                )));
            }
            let sigma = spec.coefficient / sqrt_area;
            if !mean.is_finite()
                || !spec.coefficient.is_finite()
                || spec.coefficient < 0.
                || !sigma.is_finite()
            {
                return Err(error(format!(
                    "invalid Pelgrom mean or sigma for {}",
                    spec.parameter
                )));
            }
            coordinates.push(Coordinate {
                spec,
                id,
                mean,
                sigma,
            });
        }
        // The recipe and its checkpoint identity are independent of spec order.
        coordinates.sort_by_key(|c| (c.spec.instance, c.id));
        Ok(Self {
            template,
            coordinates,
        })
    }

    /// Absolute card values for one independently addressable trial. Each
    /// Box–Muller draw uses the SplitMix64 mixer keyed by the full trial index,
    /// assembly index and descriptor parameter index (including aliases).
    pub fn sample(&self, seed: u64, trial: u64) -> Result<Vec<(usize, &'a str, f64)>> {
        self.draws(seed, trial).collect()
    }

    fn draws(
        &self,
        seed: u64,
        trial: u64,
    ) -> impl Iterator<Item = Result<(usize, &'a str, f64)>> + '_ {
        let trial_key = noise::mix(noise::mix(seed.wrapping_add(0x9e37_79b9_7f4a_7c15)) ^ trial);
        self.coordinates.iter().map(move |c| {
            let device_key = noise::mix(trial_key ^ c.spec.instance as u64);
            let z = noise::normal(noise::mix(device_key ^ u64::from(c.id)));
            let value = c.sigma.mul_add(z, c.mean);
            if !value.is_finite() {
                return Err(error(format!("non-finite mismatch draw at trial {trial}")));
            }
            Ok((c.spec.instance, c.spec.parameter, value))
        })
    }

    /// Fresh solver and arenas for a DC or transient trial.
    pub fn worker(&self, seed: u64, trial: u64) -> Result<Circuit> {
        self.template
            .worker_clone_with_recipe(&self.sample(seed, trial)?)
    }

    /// Cold-start DC solutions in trial order. Setup and solve failures identify
    /// the failing trial. No trial consumes a previous solution or RNG state.
    pub fn run_dc(
        &self,
        seed: u64,
        trials: usize,
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<Vec<f64>>> {
        if workers == 0 {
            return Err(error("mismatch sweep needs at least one worker"));
        }
        if trials == 0 {
            return Ok(Vec::new());
        }
        let count = workers.min(trials);
        let inner = workers / count;
        let plan = backend.limited_workers(inner);
        let boundary = |lane: usize| lane * (trials / count) + lane.min(trials % count);
        let solve = |lane| -> Result<Vec<Vec<f64>>> {
            let first = boundary(lane);
            let mut worker = self
                .worker(seed, first as u64)
                .map_err(|e| error(format!("mismatch trial {first}: {e}")))?;
            worker.set_osdi_workers(inner);
            // worker_clone_with_recipe appended the unique coordinates in
            // card order. Resolve their slots once, retaining alias precedence
            // and the complete edited cards for any DC recovery clones.
            let slots: Vec<_> = self
                .coordinates
                .iter()
                .map(|c| {
                    worker.core.recipes[c.spec.instance]
                        .0
                        .instance
                        .iter()
                        .rposition(|(name, _)| name == c.spec.parameter)
                        .expect("appended mismatch coordinate")
                })
                .collect();
            let mut solve_trial = |trial| {
                if trial != first {
                    if !slots.is_empty() {
                        let core = Arc::make_mut(&mut worker.core);
                        let recipes = Arc::make_mut(&mut core.recipes);
                        for (draw, &slot) in self.draws(seed, trial as u64).zip(&slots) {
                            let (index, _, value) = draw?;
                            recipes[index].0.instance[slot].1 = value;
                        }
                    }
                    worker.reset_dc_trial(self.template, !slots.is_empty())?;
                }
                worker.operating_point(None, None, &plan)
            };
            (first..boundary(lane + 1))
                .map(|trial| {
                    solve_trial(trial).map_err(|e| error(format!("mismatch trial {trial}: {e}")))
                })
                .collect()
        };
        std::thread::scope(|scope| {
            let mut jobs = Vec::new();
            for lane in 1..count {
                jobs.push(
                    std::thread::Builder::new()
                        .spawn_scoped(scope, move || solve(lane))
                        .map_err(|e| error(format!("cannot start mismatch worker: {e}")))?,
                );
            }
            let mut results = solve(0)?;
            for job in jobs {
                results.extend(
                    job.join()
                        .map_err(|_| error("mismatch worker panicked"))??,
                );
            }
            Ok(results)
        })
    }
}
