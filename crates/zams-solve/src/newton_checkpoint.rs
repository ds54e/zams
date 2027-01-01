//! Between accepted steps, only the weighted matching and an eligible
//! chord affect the next Newton solve. Keep their inputs, never LU storage,
//! workspace identities, entry gates or cached rank certificates.
use super::*;
use crate::disk_io::{invalid, Decoder, Encoder};

#[derive(Default)]
pub(crate) struct NewtonReplay {
    reduced: Option<Box<ReducedNewton>>,
    shape: Option<ReducedShape>,
    setup: LanczosSetup,
    tangent: Option<StageTangent>,
}

impl Circuit {
    pub(crate) fn newton_history(&self, reduced: bool, depth: u8) -> Option<Arc<[u8]>> {
        if !reduced && depth <= 1 {
            return None;
        }
        let w = self.workspace.lock().unwrap();
        let plan = w.reduced.as_ref().filter(|_| reduced);
        let retry = plan
            .and_then(|p| p.lu.factorization.sparse_factor())
            .filter(|lu| lu.used_reduced_retry());
        let carry = plan.filter(|p| {
            depth > 1
                && p.carry.is_some_and(|used| used < depth)
                && p.factored_current
                && !p.healthy_rank.is_empty()
        });
        let full = w.checkpoint_tangent(self).filter(|_| depth > 1);
        if retry.is_none() && carry.is_none() && full.is_none() {
            return None;
        }
        let mut out = Encoder(Vec::new());
        out.flag(retry.is_some());
        out.flag(carry.is_some());
        if let Some(lu) = retry {
            lu.save_retry(&mut out);
        }
        if let Some(plan) = carry {
            out.word(plan.stage.k_bits.unwrap());
            out.word(plan.carry.unwrap().into());
            out.floats(&plan.factored);
            // Only the unchanged-bias native probe reads the old
            // factorization bias. The predictor uses the endpoint.
            let probe = !plan.chord
                && plan.private_count == 0
                && self.tral.is_none()
                && self.pure_osdi_transient();
            out.flag(probe);
            if probe {
                out.floats(&plan.x);
            }
        }
        out.flag(full.is_some());
        if let Some((k, values)) = full {
            out.word(k);
            out.floats(values);
        }
        Some(out.0.into())
    }

    pub(crate) fn prepare_newton_replay(
        &self,
        bytes: Option<&[u8]>,
        config: &crate::Config,
        x: &[f64],
        fallbacks: ReducedFallbacks,
        evolution: &Option<Arc<ModalLayout>>,
    ) -> Result<NewtonReplay> {
        let mut replay = NewtonReplay::default();
        let Some(bytes) = bytes else {
            return Ok(replay);
        };
        let mut input = Decoder(bytes);
        let w = self.workspace.lock().unwrap();
        let retry = input.flag()?;
        let carry = input.flag()?;
        if retry || carry {
            if !config.reduced_newton || fallbacks.failures == REDUCED_FAILURE_LIMIT {
                return Err(invalid());
            }
            let mut circuit = self.clone();
            circuit.reduced_newton = true;
            circuit.evolution.clone_from(evolution);
            let mut plan = ReducedNewton::build_with_setup(
                &circuit,
                config.osdi_workers,
                &w.matrix,
                &mut replay.shape,
                &mut replay.setup,
                fallbacks.mx_lanczos_disabled,
            )
            .map_err(|_| invalid())?;
            if retry {
                plan.lu
                    .factorization
                    .sparse_numeric()
                    .unwrap()
                    .load_retry(&mut input)?;
            }
            if carry {
                let k = input.positive()?;
                let used = u8::try_from(input.word()?).map_err(|_| invalid())?;
                if config.chord_depth <= 1 || used >= config.chord_depth {
                    return Err(invalid());
                }
                // Assemble the passive seed for k. The actual history is
                // always applied anew on stage entry, including on a hit.
                plan.assemble(k, &vec![0.; x.len()])?;
                let values = input.finite_floats(plan.factored.len())?;
                plan.factored.copy_from_slice(&values);
                let lu = plan.lu.factorization.sparse_numeric().unwrap();
                lu.update_jacobian(k, &plan.factored, 0)?;
                lu.record_stage(k, &plan.factored);
                plan.factored_current = true;
                plan.carry = Some(used);
                // As after a perturbed chord, permit entry but require
                // the complete rank check on the next live stamp.
                let generation = plan.factor_generation(k, self.core.gmin);
                plan.healthy_rank.extend(generation);
                for (&i, dst) in plan.correction_rows.iter().chain(&plan.interior).zip(
                    plan.xb
                        .iter_mut()
                        .chain(&mut plan.private_x)
                        .chain(&mut plan.bi),
                ) {
                    *dst = x[i];
                }
                plan.chord = !input.flag()?;
                if !plan.chord {
                    let bias = input.finite_floats(plan.x.len())?;
                    plan.x.copy_from_slice(&bias);
                }
            }
            replay.reduced = Some(Box::new(plan));
        }
        if input.flag()? {
            if carry || config.chord_depth <= 1 {
                return Err(invalid());
            }
            replay.tangent = Some(StageTangent {
                k_bits: input.positive()?.to_bits(),
                armed: false,
                gate: EntryGate::default(),
                replay: Some(input.finite_floats(w.matrix.nnz())?),
            });
        }
        if !input.0.is_empty() || (replay.reduced.is_none() && replay.tangent.is_none()) {
            return Err(invalid());
        }
        Ok(replay)
    }

    pub(crate) fn install_newton_replay(&self, replay: NewtonReplay) {
        let mut w = self.workspace.lock().unwrap();
        if let Some(plan) = replay.reduced {
            w.reduced_shape = replay.shape;
            w.lanczos_setup = replay.setup;
            w.reduced = Some(plan);
        }
        w.stage_tangent = replay.tangent;
    }
}

impl Workspace {
    fn checkpoint_tangent(&self, circuit: &Circuit) -> Option<(u64, &[f64])> {
        let tangent = self.stage_tangent.as_ref()?;
        let bits = tangent.k_bits;
        if let Some(values) = &tangent.replay {
            return Some((bits, values));
        }
        if !self.same_constant_devices(circuit) {
            return None;
        }
        // Dereferencing WorkspaceNative revokes accepted arena residency.
        let values = if let Some(native) = &self.native {
            &native.inner.jr
        } else {
            &self.fused.as_ref()?.values
        };
        let k = f64::from_bits(bits);
        let valid = if let Some(state) = self.condense.as_ref().filter(|s| s.active()) {
            state.checkpoint_matches(bits, values)
        } else {
            self.sparse.sparse[0]
                .as_ref()?
                .factorization
                .sparse_factor()?
                .stage_matches(k, values, 0)
        };
        valid.then_some((bits, values))
    }

    // Only materialize the saved CSC if the predictor actually arms it.
    // The destination has now selected its ordering and condensation plan.
    pub(super) fn replay_tangent(
        &mut self,
        circuit: &Circuit,
        t: f64,
        guess: &[f64],
        eq: Equation,
        k: f64,
        values: &[f64],
    ) -> Result<()> {
        self.mode.analysis = Analysis::Tran;
        self.direct_csc = true;
        self.stamp_system(circuit, t, guess, eq, None, StampForm::LinearOnly);
        if let Some(e) = self.native_error.take() {
            return Err(e);
        }
        if let Some(native) = &mut self.native {
            native.jr.copy_from_slice(values);
        } else {
            self.fused.as_mut().unwrap().values.copy_from_slice(values);
        }
        if let Some(state) = self.condense.as_mut().filter(|s| s.active()) {
            let system = schur::System {
                matrix: &self.matrix,
                values,
                rhs: &vec![0.; guess.len()],
                workers: self.workers,
            };
            let stamp = schur::Stamp {
                k,
                iter: 0,
                mode: circuit.sparse_lu_mode,
                limited: false,
                calls: &mut self.lu_calls,
            };
            if !matches!(
                state.try_iteration(
                    system,
                    stamp,
                    &mut Vec::new(),
                    RankPolicy::NonlinearNewton,
                    &mut self.timing
                ),
                schur::Iteration::Solved(_)
            ) {
                return Err(invalid());
            }
        } else {
            let cache = self.sparse.sparse[0].as_mut().ok_or_else(invalid)?;
            let factor = cache.factorization.sparse_numeric().ok_or_else(invalid)?;
            let before = factor.stats();
            factor.invalidate_numeric();
            factor.update_jacobian(k, values, 0)?;
            factor.record_stage(k, values);
            cache.record_update(before, &mut self.lu_calls, guess.len());
        }
        Ok(())
    }
}
