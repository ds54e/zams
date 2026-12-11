//! Reconstruct the SpiceTrap truncation vector (built-in storage followed by
//! unassembled instance-local q). Summing native charges first can hide defects
//! at shared terminals. The observer only evaluates its own stateless arenas.
use std::error::Error;
use zams_osdi::{abi, OsdiArena, OsdiLibrary, ParamScope};
use zams_solve::{voltage, Node, Simulator, SpiceDeck, GROUND};

struct Device {
    arena: OsdiArena,
    rows: Vec<usize>,
}

pub struct Channels {
    pub rows: Vec<usize>, // physical MNA row for each truncation channel
    pub names: Vec<String>,
    pub voltage_constraints: Vec<(usize, usize)>,
    devices: Vec<Device>,
    caps: Vec<(Node, Node, f64)>,
    inductors: Vec<(Node, f64)>,
}

impl Channels {
    pub fn new(deck: &SpiceDeck, s: &Simulator) -> Result<Self, Box<dyn Error>> {
        let n = s.x.len();
        let mut this = Self {
            rows: (0..n).collect(),
            names: vec![String::new(); n],
            voltage_constraints: vec![],
            devices: vec![],
            caps: vec![],
            inductors: vec![],
        };
        // Only the installed PSP103 descriptor referenced by the three fixtures.
        let lib = unsafe { OsdiLibrary::load(&deck.libraries[0]) }?;
        for e in deck.elements() {
            let nodes: Vec<_> = e.nodes.iter().map(|k| s.circuit.node(k).unwrap()).collect();
            for (&node, name) in nodes.iter().zip(&e.nodes) {
                if node != GROUND {
                    this.names[node.0] = name.clone();
                }
            }
            if let Some(b) = s.circuit.branch(&e.name) {
                this.names[b.0] = format!("i({})", e.name);
                if e.kind == 'v' {
                    assert_eq!(nodes[1], GROUND);
                    this.voltage_constraints.push((nodes[0].0, b.0));
                }
                if e.kind == 'l' {
                    this.inductors.push((b, e.args[0].parse()?));
                }
            }
            if e.kind == 'c' {
                this.caps.push((nodes[0], nodes[1], e.args[0].parse()?));
            }
            if e.kind != 'n' {
                continue;
            }
            let model = &deck.models[&e.args[0]];
            assert!(model.model_type.eq_ignore_ascii_case("psp103va"));
            let mut builder = lib.instance(&model.model_type)?;
            for (k, v) in &model.numeric {
                builder.set_param_numeric(ParamScope::Model, k, *v)?;
            }
            for (k, v) in &model.strings {
                builder.set_string_param(ParamScope::Model, k, v)?;
            }
            let (params, remainder) = e.args[1..].as_chunks::<2>();
            assert!(remainder.is_empty());
            for [name, value] in params {
                builder.set_param_numeric(ParamScope::Instance, name, value.parse()?)?;
            }
            // In the observer, internal node numbers can start above the live
            // circuit. Map them back by descriptor name after setup and collapse.
            let terminals: Vec<_> = nodes.iter().map(|p| p.0 as u32).collect();
            let arena = builder.setup(300.15, &terminals, n.try_into()?)?;
            assert_eq!(arena.num_states(), 0, "observer requires stateless PSP103");
            let mut rows = vec![];
            for name in arena.active_node_names() {
                let row = s.circuit.osdi_node(this.devices.len(), &name).unwrap().0;
                if this.names[row].is_empty() {
                    this.names[row] = format!("{}.{}", e.name, name);
                }
                rows.push(row);
            }
            this.rows.extend(&rows);
            this.devices.push(Device { arena, rows });
        }
        assert!(!this.devices.is_empty() && this.names.iter().all(|n| !n.is_empty()));
        Ok(this)
    }

    pub fn device_rows(&self) -> impl Iterator<Item = &[usize]> {
        self.devices.iter().map(|d| d.rows.as_slice())
    }

    pub fn sample(&mut self, s: &Simulator) -> Result<Vec<f64>, Box<dyn Error>> {
        let mut q = vec![0.; s.x.len()];
        for &(p, n, c) in &self.caps {
            let dq = c * (voltage(&s.x, p) - voltage(&s.x, n));
            if p != GROUND {
                q[p.0] += dq;
            }
            if n != GROUND {
                q[n.0] -= dq;
            }
        }
        for &(b, l) in &self.inductors {
            q[b.0] = -l * s.x[b.0];
        }
        let mut summed = q.clone();
        for d in &mut self.devices {
            let bias: Vec<_> = d.rows.iter().map(|&r| s.x[r]).collect();
            let eval =
                d.arena
                    .eval_dae_with_gmin(&bias, s.time, abi::ANALYSIS_TRAN, 1e-12, false)?;
            q.extend_from_slice(eval.q);
            for (&r, &local) in d.rows.iter().zip(eval.q) {
                summed[r] += local;
            }
        }
        for (r, (&a, &b)) in summed.iter().zip(s.accepted_charge()).enumerate() {
            assert!(
                (a - b).abs() <= 1e-25 + 1e-12 * b.abs(),
                "reconstructed charge at t={} row {}: {a:e} vs {b:e}",
                s.time,
                self.names[r]
            );
        }
        Ok(q)
    }
}
