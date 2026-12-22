//! Incidence and unlimited DC assembly for matched Newton blocks.
use super::*;

#[derive(Default)]
struct Incidence {
    branches: Vec<usize>,
    sources: Vec<usize>,
    diodes: Vec<usize>,
    devices: Vec<usize>,
    damping: Vec<usize>,
    voltage_steps: Vec<usize>,
}

pub(super) struct Plan {
    incidence: Vec<Incidence>,
    row_owner: Vec<usize>,
    // Same CSR slots as Workspace. Only the current block's rows are live.
    // Keep partial stamps out of the full solver's cached matrix.
    pub(super) jacobian: Matrix,
}

impl Plan {
    pub(super) fn new(c: &Circuit, terms: DcTerms, blocks: &Blocks) -> Option<Self> {
        let core = &c.core;
        // Only built-in MOS1, BJT and standard diode laws (including their
        // charge callbacks). Each such registration accounts for one device.
        // An opaque DeviceEval may have state or damping beyond its stencil.
        // Small nested sweeps reuse BlockScratch across biases. Keep their
        // allocation-free block solves instead of building a plan per point.
        if !c.dc_block_local
            || (terms.swept2.is_some() && core.init.len() <= DENSE_MAX)
            || !terms.clean()
            || core.traits.osdi
            || core.stateful
            || core.has_behavioral_sources
            || !core.layouts.is_empty()
            || !core.temperature_rows.is_empty()
            || !core.shorts.is_empty()
            || !core.smooth.is_empty()
            || !core.ports.is_empty()
            || !core.norton_ports.is_empty()
            || !core.delay_taps.is_empty()
            || !core.tlines.is_empty()
            || !c.channels.is_empty()
            || !c.switches.is_empty()
            || !c.drivers.is_empty()
            || !c.transitions.is_empty()
            || core.devices.len()
                != core.bjts.len() + c.mos1_devices().count() + core.diode_charge_count
            || core
                .sens_devices
                .iter()
                .any(|(_, d)| matches!(d, sens::Device::Mutual { .. }))
        {
            return None;
        }

        // Matching need not pair row i with column i. Include writers by
        // equation and readers (including control currents) by unknown.
        let mut row_owner = vec![0; core.init.len()];
        let mut col_owner = vec![0; core.init.len()];
        let mut incidence: Vec<_> = blocks.iter().map(|_| Incidence::default()).collect();
        for (id, block) in blocks.iter().enumerate() {
            for &(row, col) in block {
                row_owner[row] = id;
                col_owner[col] = id;
            }
        }
        let mut bind =
            |index, rows: &[Node], cols: &[Node], list: fn(&mut Incidence) -> &mut Vec<usize>| {
                let writers = rows.iter().filter_map(|n| row_owner.get(n.0));
                let readers = cols.iter().filter_map(|n| col_owner.get(n.0));
                for &id in writers.chain(readers) {
                    let indices = list(&mut incidence[id]);
                    // A device can have repeated pins and multiple roles in a
                    // block. Appending once in card order also preserves ties.
                    if indices.last() != Some(&index) {
                        indices.push(index);
                    }
                }
            };
        for (i, &(p, n, a, b, _)) in core.linear_branches.iter().enumerate() {
            bind(i, &[p, n], &[a, b], |l| &mut l.branches);
        }
        for (i, &(p, n, _)) in core.sources.iter().enumerate() {
            bind(i, &[p, n], &[], |l| &mut l.sources);
        }
        for (i, d) in core.diodes.iter().enumerate() {
            let nodes = [d.p, d.n];
            bind(i, &nodes, &nodes, |l| &mut l.diodes);
        }
        for (i, d) in core.devices.iter().enumerate() {
            bind(i, d.0.nodes(), d.0.nodes(), |l| &mut l.devices);
        }
        for &i in &core.damping_devices {
            bind(i, &[], core.devices[i].0.nodes(), |l| &mut l.damping);
        }
        for &col in &core.nonlinear_voltage_rows {
            let id = col_owner[col];
            incidence[id].voltage_steps.push(col);
        }
        Some(Self {
            incidence,
            row_owner,
            jacobian: c.workspace.lock().unwrap().matrix.clone(),
        })
    }

    pub(super) fn excursion(&self, id: usize, local: &[usize], correction: &[f64]) -> f64 {
        self.incidence[id]
            .voltage_steps
            .iter()
            .map(|&i| correction[local[i]].abs())
            .fold(0., f64::max)
    }

    pub(super) fn damping(
        &self,
        id: usize,
        c: &Circuit,
        x: &[f64],
        y: &[f64],
        w: &mut Workspace,
    ) -> f64 {
        let list = &self.incidence[id];
        let diodes = list.diodes.iter().map(|&i| &c.core.diodes[i]);
        let alpha = Circuit::diode_damping_for(x, y, diodes);
        c.device_damping(x, y, w, alpha, &list.damping)
    }

    // Raw SCC tangents and physical flow both use DC_MODE, with no limiting
    // or history. Keep the trial tangent for the next iteration on acceptance.
    pub(super) fn sample(
        &mut self,
        search: &DcSearch<'_>,
        id: usize,
        block: &[(usize, usize)],
        x: &[f64],
        flow: &mut FlowScratch,
    ) -> Result<()> {
        check_stop(search.stop)?;
        let c = search.circuit;
        let core = &c.core;
        let list = &self.incidence[id];
        let mut w = c.workspace.lock().unwrap();
        let FlowScratch {
            r,
            scale,
            tails,
            local,
            out,
        } = flow;
        for &(i, j) in block {
            if !x[j].is_finite() {
                return Err(error("non-finite DC block trial"));
            }
            r[i] = 0.;
            scale[i] = 0.;
            if !tails.0.is_empty() {
                tails.0[i] = 0.;
            }
            let slots = self.jacobian.row_slots(i);
            for (entry, &g) in self.jacobian.entries_mut()[slots.clone()]
                .iter_mut()
                .zip(&w.rc.base[slots])
            {
                entry.1 = g;
            }
        }
        // Only this block's residuals are live. Reuse the other scale
        // slots for absolute current sums, clearing just the touched pins.
        // Individually finite contributions can overflow a shared row.
        let mut clear = |pin: Node| {
            if pin != GROUND {
                scale[pin.0] = 0.;
            }
        };
        for &i in &list.branches {
            let (p, n, ..) = core.linear_branches[i];
            clear(p);
            clear(n);
        }
        for &i in &list.sources {
            let (p, n, _) = core.sources[i];
            clear(p);
            clear(n);
        }
        for &i in &list.diodes {
            clear(core.diodes[i].p);
            clear(core.diodes[i].n);
        }
        for &i in &list.devices {
            for &pin in core.devices[i].0.nodes() {
                clear(pin);
            }
        }
        let mut finite = true;
        let mut add = |row: Node, v: f64| {
            if row == GROUND {
                return;
            }
            if self.row_owner[row.0] == id {
                tails.add(r, row, v);
            }
            scale[row.0] += v.abs();
            finite &= scale[row.0].is_finite();
        };
        // Same order as physical_flow_into. Always read the current global
        // state, including upstream terminals frozen during this solve.
        for &i in &list.branches {
            let (p, n, a, b, g) = core.linear_branches[i];
            let current = g * (voltage(x, a) - voltage(x, b));
            add(p, current);
            add(n, -current);
        }
        for &i in &list.sources {
            let (p, n, _) = core.sources[i];
            let v = c.source_value(search.terms, i, search.t, false);
            add(p, -v);
            add(n, v);
        }
        let entries = self.jacobian.entries_mut();
        for &i in &list.diodes {
            let d = &core.diodes[i];
            let (_, current, g) = d.tangent(voltage(x, d.p) - voltage(x, d.n));
            add(d.p, current);
            add(d.n, -current);
            if !g.is_finite() {
                return Err(error("non-finite DC block conductance"));
            }
            w.diodes[i].add(entries, g);
        }
        for &i in &list.devices {
            let dev = &*core.devices[i].0;
            evaluate(dev, search.t, x, DC_MODE, local, out);
            for (&pin, &v) in dev.nodes().iter().zip(&out.f) {
                add(pin, v);
            }
            // PreparedDevice::scatter uses terminal-major order, even when
            // several pins alias the very same matrix slot.
            for (&slot, &g) in w.prepared[i].jf.iter().zip(&out.jf) {
                if let Some(slot) = slot {
                    if !g.is_finite() {
                        return Err(error("non-finite DC block conductance"));
                    }
                    entries[slot].1 += g;
                }
            }
        }
        w.dc_stats.scc_device_evals += list.diodes.len() + list.devices.len();
        if !finite {
            return Err(error("non-finite DC block coupling"));
        }
        for &(i, _) in block {
            if !tails.0.is_empty() {
                r[i] += tails.0[i];
            }
            if !r[i].is_finite() || !scale[i].is_finite() {
                return Err(error("non-finite DC block residual"));
            }
        }
        Ok(())
    }
}

#[test]
fn raw_rows_match_full_stamp_before_convergence() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let drain = b.node("d");
    let gate = b.node("gate");
    let rail = b.node("vdd");
    let load = b.node("load");
    let branch = b.voltage(rail, GROUND, Source::Dc(1.2));
    b.vcvs(gate, GROUND, rail, GROUND, 0.6);
    b.vccs(load, GROUND, branch, GROUND, -0.75);
    b.resistor(load, GROUND, 500.);
    b.diode(load, GROUND, 1e-14, 0.026);
    b.current(GROUND, load, Source::Dc(1e-6));
    b.capacitor(load, drain, 1e-12);
    for kind in [crate::MosType::Pmos, crate::MosType::Nmos] {
        let source = if kind == crate::MosType::Pmos {
            rail
        } else {
            GROUND
        };
        b.mos1(Mos1::new(kind, drain, gate, source, source));
    }
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let search = DcSearch::new(&c, 0., &Backend::Auto, DcTerms::CLEAN, &stop);
    let blocks = c.dc_blocks()?;
    assert!(blocks.len() > 1);
    let mut plan = Plan::new(&c, search.terms, blocks).unwrap();
    let mut flow = FlowScratch::default();
    for bias in [0., 0.15, 0.59, 0.93] {
        let mut x = c.initial();
        x[gate.0] = 0.7;
        x[rail.0] = 1.2;
        x[branch.0] = -0.001;
        x[load.0] = bias;
        x[drain.0] = 1. - bias;
        let full = search.tangent(&x)?;
        search.sample_into(&x, &mut flow)?;
        let r = flow.r.clone();
        let scale = flow.scale.clone();
        for (id, block) in blocks.iter().enumerate() {
            plan.sample(&search, id, block, &x, &mut flow)?;
            for &(i, _) in block {
                assert_eq!(flow.r[i].to_bits(), r[i].to_bits());
                assert_eq!(flow.scale[i].to_bits(), scale[i].to_bits());
                let bits = |m: &Matrix| {
                    m.row(i)
                        .iter()
                        .map(|&(j, v)| (j, v.to_bits()))
                        .collect::<Vec<_>>()
                };
                assert_eq!(bits(&plan.jacobian), bits(&full), "row {i}, bias {bias}");
            }
        }
    }
    Ok(())
}

#[test]
fn rejects_overflow_on_another_blocks_row() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("input");
    let load = b.node("load");
    b.resistor(input, GROUND, 10.);
    b.diode(load, GROUND, 1e-14, 0.026);
    for _ in 0..2 {
        b.vccs(load, GROUND, input, GROUND, 1.);
    }
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let search = DcSearch::new(&c, 0., &Backend::Auto, DcTerms::CLEAN, &stop);
    let blocks = c.dc_blocks()?;
    assert_eq!(blocks[0], [(input.0, input.0)]);
    let mut plan = Plan::new(&c, search.terms, blocks).unwrap();
    let mut flow = FlowScratch::default();
    let mut x = c.initial();
    x[input.0] = 6e307;
    search.sample_into(&x, &mut flow)?;
    plan.sample(&search, 0, &blocks[0], &x, &mut flow)?;
    x[input.0] = 1e308;
    assert!(plan.sample(&search, 0, &blocks[0], &x, &mut flow).is_err());
    assert!(search.sample_into(&x, &mut flow).is_err());
    Ok(())
}
