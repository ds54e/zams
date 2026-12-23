//! Collision-checked open addressing. Buckets and spans never borrow the
//! growable byte string. Shared extraction arenas stay immutable after binding.
use crate::{error, Node, Result, GROUND};
use std::hash::BuildHasher;
use std::sync::{Arc, OnceLock};

#[derive(Clone, Debug, Default)]
pub struct NameArena {
    text: String,
    spans: Vec<(u32, u32)>,
    table: Vec<u32>,
    hash: std::collections::hash_map::RandomState,
}
impl NameArena {
    pub fn len(&self) -> usize {
        self.spans.len()
    }
    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }
    pub fn name(&self, id: u32) -> &str {
        let (a, b) = self.spans[id as usize];
        &self.text[a as usize..b as usize]
    }
    fn slot(&self, name: &str) -> usize {
        let mask = self.table.len() - 1;
        let mut i = self.hash.hash_one(name) as usize & mask;
        while self.table[i] != u32::MAX && self.name(self.table[i]) != name {
            i = (i + 1) & mask;
        }
        i
    }
    fn rebuild(&mut self, n: usize) {
        self.table = vec![u32::MAX; n];
        for id in 0..self.len() as u32 {
            let i = self.slot(self.name(id));
            self.table[i] = id;
        }
    }
    pub fn get(&self, name: &str) -> Option<&u32> {
        if self.table.is_empty() {
            return None;
        }
        let bucket = &self.table[self.slot(name)];
        (*bucket != u32::MAX).then_some(bucket)
    }
    pub fn contains_key(&self, name: &str) -> bool {
        self.get(name).is_some()
    }
    fn checked_end(start: usize, len: usize) -> Result<u32> {
        start
            .checked_add(len)
            .and_then(|end| u32::try_from(end).ok())
            .ok_or_else(|| error("name arena exceeds 4 GiB"))
    }
    fn append(&mut self, name: &str) -> Result<(u32, u32)> {
        let start = self.text.len();
        let end = Self::checked_end(start, name.len())?;
        self.text.push_str(name);
        Ok((start as u32, end))
    }
    pub fn intern(&mut self, name: &str) -> Result<u32> {
        if self.len() * 4 >= self.table.len() * 3 {
            self.rebuild((2 * self.table.len()).max(16));
        }
        let i = self.slot(name);
        if self.table[i] == u32::MAX {
            let id = self.len() as u32;
            if id == u32::MAX {
                return Err(error("name arena exhausted IDs"));
            }
            let span = self.append(name)?;
            self.spans.push(span);
            self.table[i] = id;
        }
        Ok(self.table[i])
    }
    pub fn rename(&mut self, id: u32, name: &str) -> Result<()> {
        if id as usize >= self.len() || self.contains_key(name) {
            return Err(error("invalid name arena rename"));
        }
        self.spans[id as usize] = self.append(name)?;
        self.rebuild(self.table.len());
        Ok(())
    }
    pub fn iter(&self) -> impl Iterator<Item = (&str, u32)> {
        (0..self.len() as u32).map(|id| (self.name(id), id))
    }
}
impl std::ops::Index<&str> for NameArena {
    type Output = u32;
    fn index(&self, s: &str) -> &u32 {
        self.get(s).unwrap()
    }
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Nodes {
    local: NameArena,
    // CircuitBuilder::node is infallible. Reject the builder at assembly
    // before an incomplete name table can be used in a simulation.
    pub(crate) failure: Option<crate::api::AmsError>,
    rows: Vec<Node>,
    imports: Vec<(Arc<NameArena>, Vec<Node>)>,
    sorted: OnceLock<Vec<(usize, u32)>>,
}
impl Nodes {
    pub fn share(&mut self, arena: Arc<NameArena>) {
        if !self.imports.iter().any(|(a, _)| Arc::ptr_eq(a, &arena)) {
            self.imports
                .push((arena.clone(), vec![GROUND; arena.len()]));
        }
    }
    pub fn get(&self, name: &str) -> Option<&Node> {
        self.local
            .get(name)
            .map(|&i| &self.rows[i as usize])
            .or_else(|| {
                self.imports.iter().find_map(|(a, rows)| {
                    let row = &rows[*a.get(name)? as usize];
                    (*row != GROUND).then_some(row)
                })
            })
    }
    pub fn bind(&mut self, name: &str, node: Node) {
        self.sorted.take();
        for (a, rows) in &mut self.imports {
            if let Some(&id) = a.get(name) {
                rows[id as usize] = node;
                return;
            }
        }
        if let Err(e) = self.local.intern(name) {
            self.failure = Some(e);
            return;
        }
        self.rows.push(node);
    }
    fn pair(&self, (arena, id): (usize, u32)) -> (&str, &Node) {
        if arena == 0 {
            (self.local.name(id), &self.rows[id as usize])
        } else {
            let (a, rows) = &self.imports[arena - 1];
            (a.name(id), &rows[id as usize])
        }
    }
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&str, &Node)> {
        self.sorted
            .get_or_init(|| {
                let mut ids: Vec<_> = (0..self.rows.len() as u32).map(|i| (0, i)).collect();
                for (i, (_, rows)) in self.imports.iter().enumerate() {
                    ids.extend(
                        rows.iter()
                            .enumerate()
                            .filter(|&(_, n)| *n != GROUND)
                            .map(|(j, _)| (i + 1, j as u32)),
                    );
                }
                ids.sort_unstable_by(|&a, &b| self.pair(a).0.cmp(self.pair(b).0));
                ids
            })
            .iter()
            .map(|&id| self.pair(id))
    }
    pub fn values(&self) -> impl Iterator<Item = &Node> {
        self.iter().map(|(_, n)| n)
    }
}
impl PartialEq for Nodes {
    fn eq(&self, other: &Self) -> bool {
        self.iter().eq(other.iter())
    }
}

#[test]
fn name_arena_limit() {
    let max = u32::MAX as usize;
    assert_eq!(NameArena::checked_end(max - 1, 1), Ok(u32::MAX));
    assert!(NameArena::checked_end(max, 1).is_err());
    assert!(NameArena::checked_end(1, usize::MAX).is_err());
}
