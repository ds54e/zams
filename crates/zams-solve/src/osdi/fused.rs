//! Fixed-pattern delta stamps. Bind once against the actual sparse factor.
//! Native-only passes add linear terms directly to the device CSC. In a
//! mixed circuit the primitive sum must be rounded before adding native JR.
use super::*;

#[derive(Debug)]
pub(in crate::circuit) struct Fused {
    // (row, column, frozen CSR source, CSC destination)
    conductance: Vec<(usize, usize, usize, usize)>,
    capacitance: Vec<(usize, usize, usize, f64)>,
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
        charge: &[(usize, f64)],
        diodes: &[Slots],
        prepared: &mut [PreparedDevice],
        native: Option<&Native>,
    ) -> Self {
        let conductance = linear.iter().map(|&(i, j, s)| (i, j, s, map[s])).collect();
        let capacitance = (0..core.q.lin.dim())
            .flat_map(|i| core.q.lin.row(i).iter().map(move |&(j, _)| (i, j)))
            .zip(charge)
            .map(|((i, j), &(s, c))| (i, j, map[s], c))
            .collect();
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
                d.out.clear(nodes.len());
                d.out.dq_dt.reserve(nodes.len());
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
        Self {
            reactive,
            conductance,
            capacitance,
            diodes,
            devices,
            values,
        }
    }
}

impl Workspace {
    pub(in crate::circuit) fn stamp_fused(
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
            plan.values.fill(0.);
            for &(i, j, s, dst) in &plan.conductance {
                let g = frozen[s].1;
                plan.values[dst] = g;
                rhs[i] -= g * x[j];
            }
            for (d, slots) in core.diodes.iter().zip(&plan.diodes) {
                let v = voltage(x, d.p) - voltage(x, d.n);
                let (v0, i0, g) = d.tangent(v);
                let offset = -(i0 + g * (v - v0));
                for (&s, gain) in slots.iter().zip([g, -g, g, -g]) {
                    if let Some(dst) = s {
                        plan.values[dst] += gain;
                    }
                }
                inject(rhs, d.p, offset);
                inject(rhs, d.n, -offset);
            }
            for ((dev, d), slots) in core
                .devices
                .iter()
                .zip(prepared.iter_mut())
                .zip(&plan.devices)
            {
                limited |= evaluate(&*dev.0, t, x, self.mode, &mut d.local, &mut d.out).limited;
                for &(src, dst) in &slots.jac {
                    plan.values[dst] += d.out.jf[src];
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
                true,
                arenas.unwrap(),
                StampForm::TransientDelta(k),
            )?;
            limited |= n.limited;
            if primitives {
                for (v, &g) in n.jr.iter_mut().zip(&plan.values) {
                    *v += g;
                }
            } else {
                for &(i, j, s, dst) in &plan.conductance {
                    let g = frozen[s].1;
                    n.jr[dst] += g;
                    rhs[i] -= g * x[j];
                }
            }
            for (i, b) in rhs.iter_mut().enumerate() {
                *b += n.lr[i] - n.f[i];
            }
            &mut n.jr
        } else {
            &mut plan.values
        };
        for &(i, j, dst, c) in &plan.capacitance {
            let gain = k * c;
            values[dst] += gain;
            rhs[i] -= gain * x[j];
        }
        // Keep the CSR addition order even when several devices share a
        // terminal. Colored OSDI stamps have already folded k*JQ into JR.
        if k != 0. {
            for (d, slots) in prepared.iter().zip(&plan.devices) {
                if slots.charge {
                    for &(src, dst) in &slots.jac {
                        values[dst] += k * d.out.jq[src];
                    }
                    for &(src, row) in &slots.rows {
                        rhs[row] += k * -d.out.q[src];
                    }
                }
            }
            if let Some(n) = &mut self.native {
                if !n.combined_jacobian {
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
