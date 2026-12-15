use crate::abi::GROUND;
use crate::library::Model;
use crate::{OsdiError, Result};

/// Physical role of a compact solver slot. In a mixed slot, flow takes
/// precedence over thermal, then terminal, internal and small-signal roles.
/// Charge accounting uses the original descriptor rows independently.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum SlotClass {
    /// Internal noise drive with no large-signal residual.
    SmallSignal,
    Internal,
    Terminal,
    Thermal,
    Flow,
}

/// Descriptor nodes map to compact local voltage/residual indices. GROUND marks
/// discarded rows and columns. Jacobian values remain in descriptor entry order.
#[derive(Debug, Default)]
pub struct ScatterMap {
    pub(crate) terminals: Vec<u32>,
    pub(crate) first_internal: u32,
    pub(crate) collapse_bits: Vec<u8>,
    pub node_mapping: Vec<u32>,
    pub local_to_external: Vec<u32>,
    /// Direct descriptor-to-circuit lookup, including grounded descriptors.
    node_to_external: Box<[u32]>,
    /// One class per active slot, indexed like `local_to_external`.
    pub slot_class: Vec<SlotClass>,
    pub local_is_flow: Vec<bool>,
    pub jacobian: Vec<(u32, u32)>,
    /// Electrical reactive entries in active port, internal potential and temperature
    /// columns, grouped by mapped (column, row) in descriptor order within each group.
    pub(crate) charge_entries: Vec<usize>,
    pub(crate) terminal_columns: Vec<u32>,
    pub(crate) grounded_terminal: bool,
    pub(crate) pairs: Vec<(u32, u32)>,
}

fn root(parent: &mut [usize], mut node: usize) -> usize {
    while parent[node] != node {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    node
}

impl ScatterMap {
    pub(crate) fn build(
        m: &Model,
        term: &[u32],
        first_internal: u32,
        flags: &[u8],
    ) -> Result<Self> {
        let n = m.nodes.len();
        let mut parent: Vec<_> = (0..=n).collect();
        let mut external = vec![None; n + 1];
        external[n] = Some(GROUND);
        // Group sparse circuit IDs without indexing by them. The descriptor
        // index breaks ties so the first pin remains the representative.
        let mut pins: Vec<_> = (0..term.len()).collect();
        pins.sort_unstable_by_key(|&i| (term[i], i));
        let mut internal_limit = GROUND;
        for group in pins.chunk_by(|&a, &b| term[a] == term[b]) {
            let id = term[group[0]];
            let representative = if id == GROUND { n } else { group[0] };
            external[representative] = Some(id);
            for &i in group {
                parent[i] = representative;
            }
            // Internal IDs are consecutive, so only the first collision matters.
            if id >= first_internal {
                internal_limit = internal_limit.min(id);
            }
        }
        let mut pairs = Vec::new();
        for (p, &flag) in m.pairs.iter().zip(flags) {
            if flag == 0 {
                continue;
            }
            let a = root(&mut parent, p.node_1 as usize);
            let b = root(
                &mut parent,
                if p.node_2 == GROUND {
                    n
                } else {
                    p.node_2 as usize
                },
            );
            // A collapse hint cannot short two distinct circuit terminals.
            if external[a].is_some() && external[b].is_some() && external[a] != external[b] {
                continue;
            }
            parent[a] = b;
            external[b] = external[b].or(external[a]);
            pairs.push((p.node_1, p.node_2))
        }
        let mut local_to_external = Vec::with_capacity(n);
        let mut slot_class: Vec<SlotClass> = Vec::with_capacity(n);
        let mut local = vec![GROUND; n + 1];
        let mut node_mapping = vec![GROUND; n];
        let mut node_to_external = vec![GROUND; n].into_boxed_slice();
        let mut terminal_columns = Vec::with_capacity(term.len());
        let mut charge_columns = vec![false; n];
        let mut next = first_internal;
        for (i, &class) in m.node_class.iter().enumerate() {
            let r = root(&mut parent, i);
            if external[r] == Some(GROUND) {
                continue;
            }
            if local[r] == GROUND {
                let id = if let Some(id) = external[r] {
                    id
                } else {
                    if next == internal_limit {
                        return Err(OsdiError::LayoutMismatch(
                            "internal circuit node allocation overlaps a terminal or ground".into(),
                        ));
                    }
                    next += 1;
                    next - 1
                };
                let slot = local_to_external.len() as u32;
                local_to_external.push(id);
                slot_class.push(class);
                local[r] = slot;
                if i < term.len() {
                    terminal_columns.push(slot);
                }
            } else {
                let slot = local[r] as usize;
                slot_class[slot] = slot_class[slot].max(class);
            }
            let slot = local[r] as usize;
            node_mapping[i] = local[r];
            node_to_external[i] = local_to_external[slot];
            // Any eligible descriptor makes its slot a charge column, even
            // when a higher-priority class wins the merged slot.
            charge_columns[slot] |= i < term.len()
                || matches!(
                    class,
                    SlotClass::Terminal | SlotClass::Thermal | SlotClass::Internal
                );
        }
        // Filter before merging rows. Heat and charge can share a compact
        // slot (including ground), even in the same temperature column.
        let mut jacobian = Vec::with_capacity(m.jac.len());
        let mut charge_entries = Vec::new();
        for (i, j) in m.jac.iter().enumerate() {
            let row = j.nodes.node_1 as usize;
            let col = node_mapping[j.nodes.node_2 as usize];
            jacobian.push((node_mapping[row], col));
            if m.electrical[row]
                && j.react_ptr_off != u32::MAX
                && col != GROUND
                && charge_columns[col as usize]
            {
                charge_entries.push(i);
            }
        }
        charge_entries.sort_by_key(|&i| {
            let (row, col) = jacobian[i];
            (col, row)
        });
        Ok(Self {
            terminals: term.to_vec(),
            first_internal,
            collapse_bits: flags.to_vec(),
            local_to_external,
            node_to_external,
            local_is_flow: slot_class.iter().map(|&c| c == SlotClass::Flow).collect(),
            slot_class,
            charge_entries,
            jacobian,
            terminal_columns,
            grounded_terminal: node_mapping[..m.terminals].contains(&GROUND),
            node_mapping,
            pairs,
        })
    }

    pub fn external_node(&self, descriptor_node: usize) -> Result<u32> {
        self.node_to_external
            .get(descriptor_node)
            .copied()
            .ok_or(OsdiError::InvalidNodeIndex {
                index: descriptor_node,
                count: self.node_to_external.len(),
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::abi::{ANALYSIS_TRAN, ENABLE_LIM, OsdiNodePair};
    use crate::{MappedStamp, OsdiArena, OsdiLibrary, ParamScope, mock};
    use SlotClass::*;
    use std::sync::{Arc, OnceLock};

    fn fixture(name: &str) -> Arc<OsdiLibrary> {
        let dir = mock::build_dir();
        mock::gcc(&dir, &format!("mock_{name}.c"), name, &[], true);
        // SAFETY: the in-tree MOS and domains fixtures use audited scalar state
        // and descriptor-declared Jacobian pointers.
        unsafe { OsdiLibrary::load(dir.join(format!("{name}.osdi"))) }.unwrap()
    }

    fn mos() -> &'static Arc<OsdiLibrary> {
        static LIB: OnceLock<Arc<OsdiLibrary>> = OnceLock::new();
        LIB.get_or_init(|| fixture("mos4"))
    }

    #[test]
    fn mos_scatter_fields_preserve_descriptor_order_and_ground_rows() {
        let pins = [8, 3, GROUND, GROUND];
        for collapsed in [false, true] {
            let bits = [u8::from(collapsed)];
            let map = ScatterMap::build(&mos().models[0], &pins, 10, &bits).unwrap();
            let (drain, rows, classes, pairs) = if collapsed {
                (0, vec![8, 3], vec![Terminal, Terminal], vec![(0, 4)])
            } else {
                (
                    2,
                    vec![8, 3, 10],
                    vec![Terminal, Terminal, Internal],
                    vec![],
                )
            };
            let slots = [0, 1, GROUND, GROUND, drain];
            assert_eq!(map.terminals, pins);
            assert_eq!(map.first_internal, 10);
            assert_eq!(map.collapse_bits, bits);
            assert_eq!(map.pairs, pairs);
            assert_eq!(map.node_mapping, slots);
            assert_eq!(map.local_to_external, rows);
            assert_eq!(map.slot_class, classes);
            assert_eq!(map.local_is_flow, vec![false; rows.len()]);
            assert_eq!(map.terminal_columns, [0, 1]);
            assert!(map.grounded_terminal);
            for (i, slot) in slots.into_iter().enumerate() {
                let id = rows.get(slot as usize).copied().unwrap_or(GROUND);
                assert_eq!(map.external_node(i), Ok(id));
            }
            assert_eq!(
                map.external_node(5),
                Err(OsdiError::InvalidNodeIndex { index: 5, count: 5 })
            );

            // The fixture declares a dense row-major Jacobian. Enumerate
            // groups independently, retaining duplicate entries in ABI order.
            let jac: Vec<_> = slots.iter().flat_map(|&r| slots.map(|c| (r, c))).collect();
            assert_eq!(map.jacobian, jac);
            let active = 0..rows.len() as u32;
            let mut entries = Vec::new();
            for col in active.clone() {
                for row in active.clone().chain([GROUND]) {
                    for (i, &pair) in jac.iter().enumerate() {
                        if pair == (row, col) {
                            entries.push(i);
                        }
                    }
                }
            }
            assert_eq!(map.charge_entries, entries);
        }
    }

    #[test]
    fn omitted_pins_allocate_internal_ids_up_to_the_first_collision() {
        let m = &mos().models[0];
        // Two omitted ports fit below pin 9 only when the drain collapses.
        let map = ScatterMap::build(m, &[9, 2], 7, &[1]).unwrap();
        assert_eq!(map.local_to_external, [9, 2, 7, 8]);
        assert_eq!(map.terminal_columns, [0, 1]);
        assert_eq!(map.external_node(4), Ok(9));
        assert!(!map.grounded_terminal);
        for first in [7, GROUND - 2] {
            assert!(matches!(
                ScatterMap::build(m, &[9, 2], first, &[0]),
                Err(OsdiError::LayoutMismatch(_))
            ));
        }
    }

    #[test]
    fn mixed_slots_preserve_terminal_precedence_and_electrical_charge() {
        let mut lib = fixture("domains");
        let m = &mut Arc::get_mut(&mut lib).unwrap().models[0];
        // Exercise additional collapse hints in the Rust builder only.
        m.pairs = [(0, 2), (2, 1), (3, 4), (0, GROUND)]
            .map(|(node_1, node_2)| OsdiNodePair { node_1, node_2 })
            .to_vec();
        let pins = [GROUND - 1, GROUND, GROUND - 1];
        let map = ScatterMap::build(m, &pins, 7, &[1; 4]).unwrap();
        assert_eq!(map.pairs, [(0, 2), (3, 4)]);
        assert_eq!(map.node_mapping, [0, GROUND, 0, 1, 1, 2]);
        assert_eq!(map.local_to_external, [GROUND - 1, 7, 8]);
        assert_eq!(map.slot_class, [Thermal, Flow, SmallSignal]);
        assert_eq!(map.local_is_flow, [false, true, false]);
        assert_eq!(map.terminal_columns, [0]);
        // Include the internal potential's column even though Flow wins its
        // slot. Exclude heat and flow rows before merging duplicate entries.
        assert_eq!(
            map.charge_entries,
            [0, 2, 18, 20, 6, 8, 3, 4, 21, 22, 9, 10]
        );
    }

    fn check_mapped_bits(arena: &mut OsdiArena, x: &[f64], local: &[f64]) {
        let mut rows = Vec::new();
        for i in 0..arena.node_names().len() {
            let id = arena.scatter().external_node(i).unwrap();
            if id != GROUND && !rows.contains(&id) {
                rows.push(id);
            }
        }
        assert_eq!(rows, arena.scatter().local_to_external);
        let start = arena.snapshot();
        let mut run = |mapped| {
            arena.restore(&start).unwrap();
            let flags = ANALYSIS_TRAN | ENABLE_LIM;
            let out = if mapped {
                arena.eval_mapped_stamp(x, &rows, 1e-9, flags, 1e-12, MappedStamp::Newton)
            } else {
                arena.eval_dae_with_gmin(local, 1e-9, flags, 1e-12, true)
            };
            let mut bits = mock::fingerprint(out.unwrap());
            let image = arena.snapshot();
            bits.extend(
                image
                    .state_values()
                    .iter()
                    .chain(image.prev_solve())
                    .map(|v| v.to_bits()),
            );
            bits
        };
        assert_eq!(run(false), run(true));
    }

    #[test]
    fn mapped_mos_evaluation_matches_local_bits_with_and_without_collapse() {
        for rd in [0., 5.] {
            let mut builder = mos().instance("mos4").unwrap();
            builder
                .set_real_param(ParamScope::Instance, "rd", rd)
                .unwrap();
            let mut arena = builder.setup(300., &[8, 3, 5, 5], 10).unwrap();
            let n = if rd == 0. { 3 } else { 4 };
            for gate in [0.8, 4., -0.] {
                let mut x = [f64::NAN; 11];
                x[8] = 0.9;
                x[3] = gate;
                x[5] = -0.;
                x[10] = 0.875;
                check_mapped_bits(&mut arena, &x, &[0.9, gate, -0., 0.875][..n]);
            }
        }
    }

    #[test]
    fn mapped_thermal_evaluation_matches_local_bits_with_ground_and_ties() {
        let lib = fixture("domains");
        for thermal in [0, 1] {
            let mut arena = lib
                .instance("domains")
                .unwrap()
                .setup(300., &[1, GROUND, thermal], 2)
                .unwrap();
            let x = [2.5, 0.4, -0., 0.125, 0.];
            let local = [0.4, 2.5, -0., 0.125, 0.];
            let tied = [0.4, -0., 0.125, 0.];
            check_mapped_bits(&mut arena, &x, if thermal == 0 { &local } else { &tied });
        }
    }
}
