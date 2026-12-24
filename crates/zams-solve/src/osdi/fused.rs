//! Fixed-pattern delta stamps. Bind once against the actual sparse factor.
//! Native-only passes add linear terms directly to the device CSC. In a
//! mixed circuit the primitive sum must be rounded before adding native JR.
use super::*;

#[derive(Debug)]
pub(in crate::circuit) struct Fused {
    // (row, column, frozen CSR source, CSC destination), packed to u32.
    conductance: Vec<(u32, u32, u32, u32)>,
    charge_slots: Vec<usize>,
    capacitance: Vec<f64>,
    diodes: Vec<[Option<usize>; 4]>,
    // (JQ source, JR destination) in CSC order, after device reduction.
    reactive: Vec<(usize, usize)>,
    devices: Vec<DeviceSlots>,
    pub(in crate::circuit) values: Vec<f64>,
}

#[derive(Debug)]
struct DeviceSlots {
    // Ground is discarded at bind time. Keep repeated terminals in order.
    rows: Vec<(usize, usize)>,
    jac: Vec<(usize, usize)>,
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
        let conductance = linear
            .iter()
            .map(|&(i, j, s)| Ok((rc_index(i)?, rc_index(j)?, rc_index(s)?, rc_index(map[s])?)))
            .collect::<Result<_>>()?;
        // The linear matrix has one entry per coordinate. Stream its
        // Jacobian in destination order, and its residual in CSR order.
        let mut capacitance: Vec<_> = rc.capacitance().map(|(s, c)| (map[s], c)).collect();
        capacitance.sort_unstable_by_key(|entry| entry.0);
        let (charge_slots, capacitance) = capacitance.into_iter().unzip();
        let values = if diodes.is_empty() && prepared.is_empty() {
            Vec::new()
        } else {
            vec![0.; map.len()]
        };
        let diodes = diodes
            .iter()
            .map(|d| d.index.map(|s| s.map(|s| map[s])))
            .collect();
        let devices = core
            .devices
            .iter()
            .zip(prepared)
            .map(|(dev, d)| {
                let nodes = dev.0.nodes();
                // Shorted supernodes use the ordinary projection path.
                debug_assert_eq!(d.jf, d.jq);
                DeviceSlots {
                    rows: nodes
                        .iter()
                        .enumerate()
                        .filter_map(|(k, &n)| (n != GROUND).then_some((k, n.0)))
                        .collect(),
                    jac: d
                        .jf
                        .iter()
                        .enumerate()
                        .filter_map(|(k, s)| s.map(|s| (k, map[s])))
                        .collect(),
                    charge: dev.0.has_nonlinear_charge(),
                }
            })
            .collect();
        let reactive = native.map_or_else(Vec::new, |n| {
            n.charge_at_resist
                .iter()
                .enumerate()
                .filter_map(|(dst, &src)| (src < n.jq.nnz()).then_some((src, dst)))
                .collect()
        });
        Ok(Self {
            reactive,
            conductance,
            charge_slots,
            capacitance,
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
        let primitives = !plan.values.is_empty();
        if primitives {
            if JACOBIAN {
                plan.values.fill(0.);
            }
            for &(i, j, s, dst) in &plan.conductance {
                let g = frozen[s as usize].1;
                if JACOBIAN {
                    plan.values[dst as usize] = g;
                }
                rhs[i as usize] -= g * x[j as usize];
            }
            for (d, slots) in core.diodes.iter().zip(&plan.diodes) {
                let v = voltage(x, d.p) - voltage(x, d.n);
                let (v0, i0, g) = d.tangent(v);
                let offset = -(i0 + g * (v - v0));
                if JACOBIAN {
                    for (&s, gain) in slots.iter().zip([g, -g, g, -g]) {
                        if let Some(dst) = s {
                            plan.values[dst] += gain;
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
                    for &(src, dst) in &slots.jac {
                        plan.values[dst] += d.out.jf[src];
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
                StampForm::TransientDelta(k),
            )?;
            limited |= n.limited;
            if primitives {
                if JACOBIAN {
                    for (v, &g) in n.jr.iter_mut().zip(&plan.values) {
                        *v += g;
                    }
                }
            } else {
                for &(i, j, s, dst) in &plan.conductance {
                    let g = frozen[s as usize].1;
                    if JACOBIAN {
                        n.jr[dst as usize] += g;
                    }
                    rhs[i as usize] -= g * x[j as usize];
                }
            }
            for (i, b) in rhs.iter_mut().enumerate() {
                *b += n.lr[i] - n.f[i];
            }
            &mut n.jr
        } else {
            &mut plan.values
        };
        if !plan.capacitance.is_empty() {
            if JACOBIAN {
                stamp_slots(
                    values,
                    &plan.charge_slots,
                    &plan.capacitance,
                    self.workers,
                    |v, &c| *v += k * c,
                )?;
            }
            core.q.subtract_rows(x, k, rhs, self.workers)?;
        }
        // Keep the CSR addition order even when several devices share a
        // terminal. Colored OSDI stamps have already folded k*JQ into JR.
        if k != 0. {
            #[cfg(any(test, feature = "profiling-counters"))]
            let scatter = (!prepared.is_empty()).then(|| crate::profiling::Phase::Scatter.enter());
            for (d, slots) in prepared.iter().zip(&plan.devices) {
                if slots.charge {
                    if JACOBIAN {
                        for &(src, dst) in &slots.jac {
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
                if JACOBIAN && !n.combined_jacobian {
                    for &(src, dst) in &plan.reactive {
                        n.jr[dst] += k * n.jq_csc[src];
                    }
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
