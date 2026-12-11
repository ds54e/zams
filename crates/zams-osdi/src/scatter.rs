use crate::abi::GROUND;
use crate::library::Model;
use crate::{OsdiError, Result};
use std::collections::{HashMap, HashSet};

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
        let mut tied = HashMap::new();
        for (i, &id) in term.iter().enumerate() {
            external[i] = Some(id);
            parent[i] = if id == GROUND {
                n
            } else {
                *tied.entry(id).or_insert(i)
            };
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
        let mut local_to_external = Vec::new();
        let mut slot_class: Vec<SlotClass> = Vec::new();
        let mut local = vec![None; n + 1];
        let mut node_mapping = Vec::new();
        let mut next = first_internal;
        for (i, &class) in m.node_class.iter().enumerate() {
            let r = root(&mut parent, i);
            let slot = if external[r] == Some(GROUND) {
                GROUND
            } else if let Some(slot) = local[r] {
                slot_class[slot as usize] = slot_class[slot as usize].max(class);
                slot
            } else {
                let id = if let Some(id) = external[r] {
                    id
                } else {
                    if next == GROUND || tied.contains_key(&next) {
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
                local[r] = Some(slot);
                slot
            };
            node_mapping.push(slot)
        }
        let jacobian: Vec<_> = m
            .jac
            .iter()
            .map(|j| {
                (
                    node_mapping[j.nodes.node_1 as usize],
                    node_mapping[j.nodes.node_2 as usize],
                )
            })
            .collect();
        let mut charge_columns = HashSet::new();
        let terminal_columns = node_mapping[..term.len()]
            .iter()
            .copied()
            .filter(|&i| i != GROUND && charge_columns.insert(i))
            .collect();
        for (&class, &slot) in m.node_class.iter().zip(&node_mapping) {
            if slot != GROUND
                && matches!(
                    class,
                    SlotClass::Terminal | SlotClass::Thermal | SlotClass::Internal
                )
            {
                charge_columns.insert(slot);
            }
        }
        // Filter before merging rows. Heat and charge can share a compact
        // slot (including ground), even in the same temperature column.
        let mut charge_entries: Vec<_> = m
            .jac
            .iter()
            .enumerate()
            .filter(|(i, j)| {
                m.electrical[j.nodes.node_1 as usize]
                    && j.react_ptr_off != u32::MAX
                    && charge_columns.contains(&jacobian[*i].1)
            })
            .map(|(i, _)| i)
            .collect();
        charge_entries.sort_by_key(|&i| {
            let (row, col) = jacobian[i];
            (col, row)
        });
        Ok(Self {
            terminals: term.to_vec(),
            first_internal,
            collapse_bits: flags.to_vec(),
            local_to_external,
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
        let i = *self
            .node_mapping
            .get(descriptor_node)
            .ok_or(OsdiError::InvalidNodeIndex {
                index: descriptor_node,
                count: self.node_mapping.len(),
            })?;
        Ok(if i == GROUND {
            GROUND
        } else {
            self.local_to_external[i as usize]
        })
    }
}
