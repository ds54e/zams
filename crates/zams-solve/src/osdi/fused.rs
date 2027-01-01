//! Fixed-pattern delta stamps. Bind once against the actual sparse factor.
//! The numerical seed belongs to the workspace that owns the CSC output.
use super::*;

#[derive(Debug, Default)]
struct LinearTerms {
    // Local CSC destination and frozen CSR source.
    resist: Vec<(u32, u32)>,
    charge: Vec<(usize, f64)>,
}

#[derive(Debug)]
pub(super) struct LinearJacobian {
    csc: Vec<LinearTerms>,
    pub(super) linear_chunks: Vec<usize>,
    charge_chunks: Vec<usize>,
    // Only shared slots need the post-device addition. The seed restores
    // G on each visit because these destinations are in the touched list.
    deferred: Vec<(usize, f64)>,
}

impl LinearJacobian {
    pub(super) fn new(
        map: &[usize],
        linear: &[(usize, usize, usize)],
        rc: &RcStamp,
        touched: &[usize],
        seed_charge: bool,
    ) -> Result<Self> {
        let mut csc: Vec<_> = (0..map.len().div_ceil(CHUNK_CSC))
            .map(|_| LinearTerms::default())
            .collect();
        for &(_, _, slot) in linear {
            let dst = map[slot];
            csc[dst / CHUNK_CSC]
                .resist
                .push((rc_index(dst % CHUNK_CSC)?, rc_index(slot)?));
        }
        let mut deferred = Vec::new();
        for (slot, c) in rc.capacitance() {
            let dst = map[slot];
            if !seed_charge && touched.binary_search(&dst).is_ok() {
                deferred.push((dst, c));
            } else {
                csc[dst / CHUNK_CSC].charge.push((dst % CHUNK_CSC, c));
            }
        }
        let linear_chunks = csc
            .iter()
            .enumerate()
            .filter_map(|(i, terms)| {
                (!terms.resist.is_empty() || !terms.charge.is_empty()).then_some(i)
            })
            .collect();
        let charge_chunks = csc
            .iter()
            .enumerate()
            .filter_map(|(i, terms)| (!terms.charge.is_empty()).then_some(i))
            .collect();
        Ok(Self {
            csc,
            linear_chunks,
            charge_chunks,
            deferred,
        })
    }

    pub(super) fn add_deferred_charge(&self, values: &mut [f64], k: f64) {
        for &(dst, c) in &self.deferred {
            values[dst] += k * c;
        }
    }

    pub(super) fn build(&self, seed: &mut [f64], frozen: &[(usize, f64)], k: f64) {
        for &i in &self.linear_chunks {
            let dst = &mut seed[i * CHUNK_CSC..];
            let chunk = &self.csc[i];
            chunk.build(dst, frozen, k);
        }
    }

    fn update_k(&self, seed: &mut [f64], frozen: &[(usize, f64)], k: f64) {
        for &i in &self.charge_chunks {
            let dst = &mut seed[i * CHUNK_CSC..];
            let chunk = &self.csc[i];
            for &(j, _) in &chunk.charge {
                dst[j] = 0.;
            }
            chunk.build(dst, frozen, k);
        }
    }
}

impl LinearTerms {
    fn build(&self, dst: &mut [f64], frozen: &[(usize, f64)], k: f64) {
        // Start every coordinate at +0, including C-only coordinates
        // and signed-zero conductances. Never subtract an older k*C.
        for &(j, s) in &self.resist {
            dst[j as usize] = 0. + frozen[s as usize].1;
        }
        for &(j, c) in &self.charge {
            dst[j] += k * c;
        }
    }
}

// Restamping parameters or temperature creates a new workspace, binding
// both the pattern and the numerical image anew. All integrators supply
// their final coefficient k. The other coefficients enter only the RHS.
#[derive(Debug, Default)]
pub(super) struct LinearBase {
    values: Vec<f64>,
    key: Option<(u64, u64)>,
    devices: Option<DeviceIdentities>,
    conductance_bits: Vec<u64>,
    resident: bool,
}

impl LinearBase {
    pub(super) fn new(nnz: usize) -> Self {
        Self {
            values: vec![0.; nnz],
            ..Self::default()
        }
    }

    pub(super) fn invalidate(&mut self) {
        self.resident = false;
    }

    fn seed(&mut self, dst: &mut [f64], touched: &[usize]) {
        // Factorization, scaling and residual checks only borrow &[f64].
        // Other Jacobian writers revoke residency before touching JR.
        if self.resident {
            for &i in touched {
                dst[i] = self.values[i];
            }
        } else {
            dst.copy_from_slice(&self.values);
        }
        // An invalid coefficient must never authorize a touched-only seed.
        self.resident = self.key.is_some();
    }

    fn refresh(
        &mut self,
        plan: &LinearJacobian,
        frozen: &[(usize, f64)],
        k: f64,
        gmin: f64,
        devices: Option<&DeviceIdentities>,
    ) -> bool {
        let key = (k.to_bits(), gmin.to_bits());
        // With no fixed device identity, compare the live G words,
        // including zero and released drive slots.
        let words = || {
            plan.csc
                .iter()
                .flat_map(|chunk| &chunk.resist)
                .map(|&(_, s)| frozen[s as usize].1.to_bits())
        };
        let same_gmin = self.key.is_some_and(|(_, g)| g == key.1);
        let same_g = same_gmin
            && match (&self.devices, devices) {
                (Some((d, s, n)), Some((drivers, switches, norton))) => {
                    d.ptr_eq(drivers) && s.ptr_eq(switches) && n.ptr_eq(norton)
                }
                (None, None) => self.conductance_bits.iter().copied().eq(words()),
                _ => false,
            };
        let same = self.key == Some(key) && same_g;
        if !same {
            if same_g && k.is_finite() {
                plan.update_k(&mut self.values, frozen, k);
            } else {
                self.values.fill(0.);
                plan.build(&mut self.values, frozen, k);
                self.devices = devices.cloned();
                if devices.is_none() {
                    self.conductance_bits.clear();
                    self.conductance_bits.extend(words());
                }
            }
            self.key = (k.is_finite() && gmin.is_finite()).then_some(key);
            self.invalidate();
        }
        same
    }
}

pub(super) fn add_baseline(
    jr: &mut [f64],
    touched: &[usize],
    baseline: &Baseline,
    charge_at_resist: &[usize],
    combined: Option<f64>,
) {
    for &i in touched {
        let mut g = baseline.jr[i];
        if let Some(k) = combined {
            g += k * baseline.jq[charge_at_resist[i]];
        }
        jr[i] += g;
    }
}

impl Native {
    pub(in crate::circuit) fn seed_delta(
        &mut self,
        plan: &LinearDeltaPlan,
        frozen: &[(usize, f64)],
        k: f64,
        gmin: f64,
        devices: Option<&DeviceIdentities>,
    ) {
        self.linear.refresh(&plan.jac, frozen, k, gmin, devices);
        self.jr_unowned_dirty = true;
        self.linear.seed(&mut self.jr, &self.plan.touched);
    }

    pub(in crate::circuit) fn finish_delta(&mut self, plan: &LinearDeltaPlan, k: f64) {
        self.jr_unowned_dirty = true;
        plan.jac.add_deferred_charge(&mut self.jr, k);
        self.add_split_charge(k);
    }

    fn add_split_charge(&mut self, k: f64) {
        if k != 0. && !self.combined_jacobian {
            // Even +0 must participate in the addition for a -0 JR slot.
            self.clear_stale_jq();
            self.jr_unowned_dirty = true;
            for &dst in &self.plan.touched {
                let src = self.charge_at_resist[dst];
                if src < self.jq.nnz() {
                    self.jr[dst] += k * self.jq_csc[src];
                }
            }
        }
    }
}

#[derive(Debug)]
pub(in crate::circuit) struct Fused {
    jac: LinearJacobian,
    linear: LinearBase,
    touched: Vec<usize>,
    diodes: Vec<[Option<usize>; 4]>,
    devices: Vec<DeviceSlots>,
    pub(in crate::circuit) values: Vec<f64>,
}

#[derive(Debug)]
struct DeviceSlots {
    // Ground is discarded at bind time. Keep repeated terminals in order.
    rows: Vec<(usize, usize)>,
    flow: Vec<(usize, usize)>,
    reactive: Vec<(usize, usize)>,
    charge: bool,
}

impl Fused {
    pub(in crate::circuit) fn new(
        map: &[usize],
        core: &Core,
        linear: &[(usize, usize, usize)],
        rc: &RcStamp,
        diodes: &[Slots],
        prepared: &[PreparedDevice],
        native: Option<&Native>,
    ) -> Result<Self> {
        let values = if native.is_some() {
            Vec::new()
        } else {
            vec![0.; map.len()]
        };
        let diodes: Vec<_> = diodes
            .iter()
            .map(|d| d.index.map(|s| s.map(|s| map[s])))
            .collect();
        let devices: Vec<_> = core
            .devices
            .iter()
            .zip(prepared)
            .map(|(dev, d)| {
                let nodes = dev.0.nodes();
                // Only shorts remap charge rows, and they exclude direct CSC.
                // JF and JQ agree wherever their supports overlap.
                let differ = |(f, q): (&Option<usize>, &Option<usize>)| {
                    f.zip(*q).is_some_and(|(f, q)| f != q)
                };
                debug_assert_eq!(d.jf.iter().zip(&d.jq).position(differ), None);
                let bind = |slots: &[Option<usize>]| {
                    slots
                        .iter()
                        .enumerate()
                        .filter_map(|(k, s)| s.map(|s| (k, map[s])))
                        .collect()
                };
                DeviceSlots {
                    rows: nodes
                        .iter()
                        .enumerate()
                        .filter_map(|(k, &n)| (n != GROUND).then_some((k, n.0)))
                        .collect(),
                    flow: bind(&d.jf),
                    reactive: bind(&d.jq),
                    charge: dev.0.has_nonlinear_charge(),
                }
            })
            .collect();
        let mut touched: Vec<_> = diodes
            .iter()
            .flatten()
            .flatten()
            .copied()
            .chain(
                devices
                    .iter()
                    .flat_map(|d| d.flow.iter().chain(&d.reactive).map(|&(_, dst)| dst)),
            )
            .collect();
        if let Some(n) = native {
            touched.extend_from_slice(&n.plan.touched);
        }
        touched.sort_unstable();
        touched.dedup();
        Ok(Self {
            jac: LinearJacobian::new(
                map,
                linear,
                rc,
                &touched,
                seed_charge(prepared.len(), native),
            )?,
            touched,
            linear: LinearBase::new(values.len()),
            diodes,
            devices,
            values,
        })
    }
}

impl Workspace {
    pub(in crate::circuit) fn stamp_fused<const JACOBIAN: bool>(
        &mut self,
        core: &Core,
        t: f64,
        x: &[f64],
        k: f64,
        history: &[f64],
        arenas: Option<&mut Arenas>,
    ) -> Result<bool> {
        let plan = self.fused.as_mut().unwrap();
        let frozen = &self.frozen_linear;
        let prepared = &mut self.prepared;
        let rhs = &mut self.rhs;
        let mut limited = false;
        let primitives = !plan.diodes.is_empty() || !plan.devices.is_empty();
        let (linear, values) = match self.native.as_deref_mut() {
            Some(n) => {
                if JACOBIAN {
                    n.jr_unowned_dirty = true;
                }
                (&mut n.linear, &mut n.jr)
            }
            None => (&mut plan.linear, &mut plan.values),
        };
        if JACOBIAN {
            linear.refresh(
                &plan.jac,
                frozen,
                k,
                core.gmin,
                self.constant_devices.as_ref(),
            );
            linear.seed(values, &plan.touched);
        }
        if let Some(rows) = &self.linear_rows {
            rows.subtract(frozen, x, rhs);
        } else {
            for &(i, j, s) in &self.linear_terms {
                rhs[i] -= frozen[s].1 * x[j];
            }
        }
        if primitives {
            for (d, slots) in core.diodes.iter().zip(&plan.diodes) {
                let v = voltage(x, d.p) - voltage(x, d.n);
                let (v0, i0, g) = d.tangent(v);
                let offset = -(i0 + g * (v - v0));
                if JACOBIAN {
                    for (&s, gain) in slots.iter().zip([g, -g, g, -g]) {
                        if let Some(dst) = s {
                            values[dst] += gain;
                        }
                    }
                } else if !g.is_finite() {
                    return Ok(true);
                }
                inject(rhs, d.p, offset);
                inject(rhs, d.n, -offset);
            }
            #[cfg(any(test, feature = "profiling-counters"))]
            let _phase = (!prepared.is_empty()).then(|| crate::profiling::Phase::Scatter.enter());
            for (d, slots) in prepared.iter().zip(&plan.devices) {
                limited |= d.flags.limited;
                if JACOBIAN {
                    for &(src, dst) in &slots.flow {
                        values[dst] += d.out.jf[src];
                    }
                } else if d
                    .out
                    .jf
                    .iter()
                    .chain(&d.out.f)
                    .chain(&d.out.q)
                    .any(|v| !v.is_finite())
                    || d.out.jq.iter().any(|v| !(k * v).is_finite())
                {
                    // Local laws return derivatives even on a residual visit.
                    // Route invalid results through full assembly and diagnostics.
                    return Ok(true);
                }
                for &(src, row) in &slots.rows {
                    rhs[row] += -d.out.f[src];
                }
            }
        }

        let values = if let Some(n) = self.native.as_mut() {
            n.eval_stamp(
                t,
                x,
                self.mode,
                core.gmin,
                JACOBIAN,
                arenas.unwrap(),
                StampForm::SeededDelta(k),
            )?;
            limited |= n.limited;
            for (i, b) in rhs.iter_mut().enumerate() {
                *b += n.lr[i] - n.f[i];
            }
            &mut n.jr
        } else {
            &mut plan.values
        };
        if JACOBIAN {
            plan.jac.add_deferred_charge(values, k);
        }
        if !self.rc.slots.is_empty() {
            core.q.subtract_rows(x, k, rhs, self.workers)?;
        }
        // Keep nonlinear charge in terminal order. Colored OSDI stamps
        // have already folded k*JQ into each descriptor's JR.
        if k != 0. {
            #[cfg(any(test, feature = "profiling-counters"))]
            let scatter = (!prepared.is_empty()).then(|| crate::profiling::Phase::Scatter.enter());
            for (d, slots) in prepared.iter().zip(&plan.devices) {
                if slots.charge {
                    if JACOBIAN {
                        for &(src, dst) in &slots.reactive {
                            values[dst] += k * d.out.jq[src];
                        }
                    }
                    for &(src, row) in &slots.rows {
                        rhs[row] += k * -d.out.q[src];
                    }
                }
            }
            #[cfg(any(test, feature = "profiling-counters"))]
            drop(scatter);
            if let Some(n) = &mut self.native {
                if JACOBIAN {
                    n.add_split_charge(k);
                }
            }
        }
        // The parallel native-only delta plan also adds a zero-coefficient
        // charge term, including its sign, on a static transient sample.
        if k != 0. || !primitives {
            if let Some(n) = &self.native {
                for (i, b) in rhs.iter_mut().enumerate() {
                    *b += k * (n.lq[i] - n.q[i]);
                }
            }
        }
        for (b, h) in rhs.iter_mut().zip(history) {
            *b += h;
        }
        Ok(limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_stage_direct_then_csr_preserves_entire_jr() -> Result<()> {
        for count in [3, 256] {
            let mut b = CircuitBuilder::with_mock_model("quadratic")?;
            let [p, q, spare] = ["p", "q", "passive"].map(|name| b.node(name));
            for node in [p, q, spare] {
                b.resistor(node, GROUND, 2.);
                b.capacitor(node, GROUND, 0.125);
            }
            for _ in 0..count {
                b.add_osdi_instance("quadratic", &[], &[], &[], &[p, q], 27.)?;
            }
            let mut c = b.build()?;
            c.set_osdi_workers(4);
            c.native_step_origin(Some(0.))?;
            let mut x = c.initial();
            x[p.0] = 0.25;
            x[q.0] = 0.125;
            let mut w = c.workspace.lock().unwrap();
            assert!(!w.use_fused());
            w.mode.limit = true;
            let pool = w.native.as_ref().unwrap().pool.clone();
            for k in [0., 2.] {
                let mut arenas = pool.lock().unwrap();
                arenas.iteration_history();
                let eq = Equation::Transient(k, &x);
                // Confirm the base, then switch to CSR without crossing a stage.
                w.direct_csc = true;
                w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
                assert!(w.direct_csc && w.native_error.is_none());
                let direct = w.native.as_ref().unwrap().jr.clone();
                let direct_rhs = w.rhs.clone();
                w.direct_csc = false;
                w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
                assert!(!w.direct_csc && w.native_error.is_none());
                assert!(same_state(
                    &crate::linear::Csc::from(&w.matrix).values,
                    &direct
                ));
                assert!(same_state(&w.rhs, &direct_rhs));

                // The unseeded resist API must also return just the device
                // entries, including the off-diagonals and a zero passive row.
                w.direct_csc = true;
                w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
                assert!(w.direct_csc && w.native_error.is_none());
                let Workspace {
                    native,
                    matrix,
                    rhs,
                    mode,
                    ..
                } = &mut *w;
                let n = native.as_mut().unwrap();
                n.eval_stamp(
                    1.,
                    &x,
                    *mode,
                    c.core.gmin,
                    true,
                    &mut arenas,
                    StampForm::TransientDelta(k),
                )?;
                for (_, v) in matrix.entries_mut() {
                    *v = 0.;
                }
                n.resist(matrix, rhs, None);
                let mut slope = 2f64.powi(-26);
                if n.combined_jacobian {
                    slope += k * 2f64.powi(-19) * (x[p.0] - x[q.0]);
                }
                let mut expected = vec![0.; direct.len()];
                for (i, j, sign) in [(p, p, 1.), (p, q, -1.), (q, p, -1.), (q, q, 1.)] {
                    expected[n.resist_csc[matrix.slot(i.0, j.0)]] = sign * f64::from(count) * slope;
                }
                assert!(same_state(&n.jr, &expected));
                assert!(same_state(
                    &crate::linear::Csc::from(&*matrix).values,
                    &expected
                ));
                drop(arenas);
                w.direct_csc = false;
                w.stamp_newton(&c, 1., &x, eq, None, true);
                assert!(w.native_error.is_none());
                assert!(same_state(
                    &crate::linear::Csc::from(&w.matrix).values,
                    &direct
                ));
                assert!(same_state(&w.rhs, &direct_rhs));
            }
        }
        Ok(())
    }

    #[test]
    fn primitive_charge_reseeds_outside_native_slots_across_norton_ramp() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let pin = b.node("native");
        let plate = b.node("plate");
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.capacitor(plate, GROUND, 0.1);
        b.nonlinear_capacitor(NonlinearCapacitor::new(plate, GROUND, 0.03, 0.01));
        b.norton_port(plate, None, 0.1, 0.)?;
        let mut c = b.build()?;
        let ramp = NortonRamp::new(0., 8., (0.125, -2.), (2.25, 2.))?;
        c.norton_drives = vec![ramp].into();
        let mut x = c.initial();
        let mut w = c.workspace.lock().unwrap();
        let Workspace { sparse, matrix, .. } = &mut *w;
        CachedNewtonLu::prepare(
            &mut sparse[0],
            matrix,
            &Backend::Sparse,
            1,
            &c.core.plans.newton_plan,
        )?;
        w.prepare_fused(&c.core)?;
        w.mode.limit = true;
        let n = w.native.as_ref().unwrap();
        let slot = w.matrix.slot(plate.0, plate.0);
        let dst = n.resist_csc[slot];
        assert!(!n.plan.touched.contains(&dst));
        assert!(w.fused.as_ref().unwrap().touched.contains(&dst));
        let pool = n.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let k = 3.1;
        // Reuse the settled base at changing biases, rewind into the ramp
        // under the very same handle, then revisit the settled image.
        for t in [8., 9., 2., 5., 8., 9.] {
            let v = t / 16.;
            x[plate.0] = v;
            w.direct_csc = true;
            w.stamp_newton(
                &c,
                t,
                &x,
                Equation::Transient(k, &[]),
                Some(&mut arenas),
                true,
            );
            assert!(w.native_error.is_none());
            assert_eq!(w.constant_devices.is_some(), t >= ramp.end);
            assert_eq!(w.direct_csc, t >= ramp.end);
            let actual = if w.direct_csc {
                w.native.as_ref().unwrap().jr[dst]
            } else {
                w.matrix.get(plate.0, plate.0)
            };
            let expected = (ramp.at(t).0 + k * 0.1) + k * (0.03 + 3. * (0.01 * v * v));
            assert_eq!(actual.to_bits(), expected.to_bits(), "t={t}");
        }
        Ok(())
    }

    fn trace(mixed: bool, workers: usize, scalar: bool) -> Result<Vec<(Vec<u64>, Vec<u64>)>> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let rail = b.node("rail");
        let spare = b.node("passive");
        let plate = b.node("plate");
        b.capacitor(plate, GROUND, 0.2);
        // Two public batches per pin and a private rail shared by all
        // batches. Each color has enough independent work for 20 threads.
        let pins: [_; 20] = std::array::from_fn(|i| b.node(&format!("p{i}")));
        const PER_PIN: usize = 128;
        let batch = scatter::batch_size_for_devices(pins.len() * PER_PIN);
        assert_eq!(PER_PIN, 2 * batch);
        for node in [rail, spare].into_iter().chain(pins) {
            b.resistor(node, GROUND, 7.);
            b.capacitor(node, GROUND, 0.1);
        }
        for pin in pins {
            for _ in 0..PER_PIN {
                b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, rail], 27.)?;
            }
        }
        if mixed {
            b.switch(Switch {
                p: rail,
                n: GROUND,
                control: None,
                ron: 2.,
                roff: 19.,
                threshold: 0.,
                hysteresis: 0.,
                on: false,
            });
            b.diode(pins[0], GROUND, 1e-12, 0.026);
            b.nonlinear_capacitor(NonlinearCapacitor::new(rail, GROUND, 0.03, 0.01));
        } else {
            b.norton_port(rail, None, 0.1, 0.)?;
        }
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        c.native_step_origin(Some(0.))?;
        let mut x = c.initial();
        let mut history = vec![-0.; x.len()];
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        let mut trace = Vec::new();
        for (i, k) in [3.1, 3.1, 3.1, 17.3, 3.1, -0., 0.].into_iter().enumerate() {
            let shunt = if matches!(i, 2 | 3) { 0.375 } else { 0. };
            if matches!(i, 2 | 4) {
                if mixed {
                    c.seed_switch_state(&[i == 2])?;
                } else {
                    c.norton_drives = vec![NortonRamp::constant((shunt, 0.))].into();
                }
            }
            if i == 4 {
                // Reject the changed coefficient and return to the first point.
                c.reset_trial_caches(true);
            }
            x[rail.0] = if i == 3 { -0.07 } else { 0.13 };
            for (j, pin) in pins.iter().enumerate() {
                x[pin.0] = 0.23 + j as f64 * 0.013;
            }
            history[rail.0] = if i == 1 { 0.75 } else { -0. };
            let eq = Equation::Transient(k, &history);
            let mut w = c.workspace.lock().unwrap();
            let Workspace { sparse, matrix, .. } = &mut *w;
            CachedNewtonLu::prepare(
                &mut sparse[0],
                matrix,
                &Backend::Sparse,
                workers,
                &c.core.plans.newton_plan,
            )?;
            if w.use_fused() {
                w.prepare_fused(&c.core)?;
            }
            let n = w.native.as_mut().unwrap();
            if scalar {
                n.colors = None;
                n.begin_trial(Default::default(), None, 1., false);
            }
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            if i != 1 {
                arenas.iteration_history();
            }
            w.mode.limit = true;
            w.direct_csc = true;
            w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
            assert!(
                w.direct_csc && w.native_error.is_none(),
                "{:?}",
                w.native_error
            );
            let n = w.native.as_ref().unwrap();
            let diag = |node: Node| n.jacobian_at_csr_slot(w.matrix.slot(node.0, node.0));
            let base = 1. / 7. + k * 0.1;
            assert_eq!(diag(spare).to_bits(), base.to_bits());
            assert_eq!(diag(plate).to_bits(), (0. + k * 0.2).to_bits());
            let slope = |pin: Node| 2f64.powi(-26) + k * (2f64.powi(-19) * (x[pin.0] - x[rail.0]));
            let mut public = base;
            let mut private = 1. / 7.;
            if mixed {
                public += c.core.diodes[0].tangent(x[pins[0].0]).2;
                private += 1. / c.switches[0].resistance();
            } else {
                private += shunt;
            }
            private += k * 0.1;
            for _ in 0..PER_PIN {
                public += slope(pins[0]);
            }
            for pin in pins {
                for _ in 0..2 {
                    private += (0..batch).fold(0., |s, _| s + slope(pin));
                }
            }
            if mixed && k != 0. {
                private += k * (0.03 + 3. * (0.01 * x[rail.0] * x[rail.0]));
            }
            assert_eq!(diag(pins[0]).to_bits(), public.to_bits(), "public step {i}");
            assert_eq!(diag(rail).to_bits(), private.to_bits(), "private step {i}");
            let stamp = (bits(&n.jr), bits(&w.rhs));
            w.stamp_sources(&c, 1., eq);
            w.stamp_direct::<false>(&c.core, 1., &x, eq, Some(&mut arenas))?;
            assert_eq!(bits(&w.native.as_ref().unwrap().jr), stamp.0);
            assert_eq!(bits(&w.rhs), stamp.1);
            if i == 0 {
                // Scaling and numeric factorization must leave the entire
                // CSC image in place for the next same-k Newton iteration.
                w.solve_iteration(eq, &Backend::Sparse, 0, true, Default::default(), &mut None)?;
                assert_eq!(bits(&w.native.as_ref().unwrap().jr), stamp.0);
            }
            if i == 5 {
                let mode = w.mode;
                let slot = w.matrix.slot(spare.0, spare.0);
                let n = w.native.as_mut().unwrap();
                for form in [StampForm::Absolute, StampForm::Split] {
                    n.eval_stamp(1., &x, mode, c.core.gmin, true, &mut arenas, form)?;
                    assert_eq!(n.jacobian_at_csr_slot(slot).to_bits(), 0);
                }
                drop(arenas);
                w.stamp(&c, 1., &x, eq);
                assert!(w.native_error.is_none());
                assert_eq!(
                    w.native
                        .as_ref()
                        .unwrap()
                        .jacobian_at_csr_slot(slot)
                        .to_bits(),
                    0
                );
            }
            trace.push(stamp);
        }
        assert_eq!(trace[0].0, trace[1].0);
        assert_ne!(trace[0].1, trace[1].1);
        assert_eq!(trace[0], trace[4]);
        Ok(trace)
    }

    #[test]
    fn charge_chunk_refresh_matches_full_rebuild_and_retires_invalid_seeds() {
        let plan = LinearJacobian {
            csc: vec![
                LinearTerms {
                    resist: vec![(0, 0), (1, 1)],
                    charge: vec![],
                },
                LinearTerms {
                    resist: vec![(0, 2), (1, 3)],
                    charge: vec![(0, 0.3), (0, -0.1), (2, 0.7), (3, -0.)],
                },
            ],
            linear_chunks: vec![0, 1],
            charge_chunks: vec![1],
            deferred: Vec::new(),
        };
        let n = CHUNK_CSC + 4;
        let mut linear = LinearBase::new(n);
        let mut dst = vec![f64::NAN; n];
        let mut reference = vec![0.; n];
        let mut frozen = [(0, 2.), (1, -0.), (2, -1.5), (3, -0.)];
        for (k, gmin, g, rebuild) in [
            (0., 0., 2., true),
            (1.3, 0., 2., false),
            (2.7, 0., 2., false),
            (0., 0., 2., false),
            (4., 1e-12, 2., true),
            (5., 1e-12, -3., true),
            (f64::INFINITY, 1e-12, -3., true),
            (6., 1e-12, -3., true),
            (f64::NAN, 1e-12, -3., true),
            (7., 1e-12, -3., true),
        ] {
            frozen[0].1 = g;
            // A charge-only refresh cannot clear this unused G-only slot.
            if rebuild {
                linear.values[2] = 123.;
            }
            reference.fill(0.);
            plan.build(&mut reference, &frozen, k);
            assert!(!linear.refresh(&plan, &frozen, k, gmin, None));
            assert!(!linear.resident);
            linear.seed(&mut dst, &[0]);
            assert_eq!(linear.key.is_some(), k.is_finite());
            assert_eq!(linear.resident, k.is_finite());
            for (i, (&a, &b)) in dst.iter().zip(&reference).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "slot {i} at k={k}");
            }
        }
        // Unchanged conductance allows the first chunk to remain untouched.
        linear.values[2] = -0.;
        assert!(!linear.refresh(&plan, &frozen, 8., 1e-12, None));
        assert_eq!(linear.values[2].to_bits(), (-0_f64).to_bits());
    }

    #[test]
    fn signed_zero_and_resident_linear_slots() {
        let plan = LinearJacobian {
            csc: vec![LinearTerms {
                resist: vec![(0, 0), (1, 1)],
                charge: vec![(0, 0.5), (1, -0.), (2, 0.25)],
            }],
            linear_chunks: vec![0],
            charge_chunks: vec![0],
            deferred: Vec::new(),
        };
        let mut linear = LinearBase::new(3);
        let frozen = [(0, -0.), (1, -0.)];
        let mut dst = [f64::NAN; 3];
        for (k, gmin) in [(-0., 0.), (0., 0.), (0., 1e-12)] {
            assert!(!linear.refresh(&plan, &frozen, k, gmin, None));
            linear.seed(&mut dst, &[0]);
            assert_eq!(dst.map(f64::to_bits), [0; 3]);
            dst = [1., 2., 3.];
            assert!(linear.refresh(&plan, &frozen, k, gmin, None));
            linear.seed(&mut dst, &[0]);
            assert_eq!(dst, [0., 2., 3.]);
        }
    }

    #[test]
    fn public_and_private_delta_stamps_are_bitwise_equal() -> Result<()> {
        let reference = trace(false, 1, false)?;
        assert_eq!(reference, trace(false, 1, true)?);
        assert_eq!(reference, trace(false, 4, true)?);
        for workers in [4, 8, 20] {
            assert_eq!(reference, trace(false, workers, false)?);
        }
        Ok(())
    }

    #[test]
    fn diode_switch_and_native_delta_stamps_are_bitwise_equal() -> Result<()> {
        let reference = trace(true, 1, false)?;
        assert_eq!(reference, trace(true, 1, true)?);
        for workers in [4, 8, 20] {
            assert_eq!(reference, trace(true, workers, false)?);
        }
        Ok(())
    }
}
