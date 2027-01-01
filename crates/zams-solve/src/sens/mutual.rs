//! Validate K cards independently of the front end supplying the flux stamps.
use super::{dc_mismatch::Residual, CircuitBuilder, Device, Node};
use crate::{error, Result};
use std::collections::{BTreeMap, BTreeSet};

impl CircuitBuilder {
    /// Numerical rank of a passive unit-diagonal coupling matrix, or None
    /// for an invalid or indefinite group. Supply each unordered pair once
    /// as (winding index, winding index, signed coefficient).
    pub fn winding_rank(
        n: usize,
        pairs: impl IntoIterator<Item = (usize, usize, f64)>,
    ) -> Option<usize> {
        use std::cmp::Reverse;

        // Store both halves of the off-diagonal. Eliminating a pivot only
        // couples its current neighbors, so even with fill a chain has at
        // most two entries per row.
        let mut rows = vec![BTreeMap::new(); n];
        for (i, j, k) in pairs {
            if i >= n || j >= n || i == j || !(-1. ..=1.).contains(&k) {
                return None;
            }
            let entry = Residual { hi: k, lo: 0. };
            if rows[i].insert(j, entry).is_some() {
                return None;
            }
            rows[j].insert(i, entry);
        }
        for row in &mut rows {
            row.retain(|_, x| x.hi != 0.);
        }

        // Diagonally pivoted LDLᵀ. Nonnegative finite doubles sort by bits.
        // Break ties by minimum degree to avoid turning a star into a clique,
        // then by sorted winding index.
        let tol = 8. * n as f64 * f64::EPSILON;
        let mut diagonal = vec![Residual { hi: 1., lo: 0. }; n];
        let key = |i, d: Residual, degree| (d.hi.max(0.).to_bits(), Reverse(degree), i);
        let mut pivots: BTreeSet<_> = (0..n).map(|i| key(i, diagonal[i], rows[i].len())).collect();
        let mut rank = n;
        for step in 0..n {
            let (_, _, p) = pivots.pop_last()?;
            let pivot = diagonal[p];
            if pivot.hi <= tol {
                // A PSD residual obeys |a_ij|² <= a_ii a_jj. Check the
                // entire residual once, then check only changed entries.
                if rank == n {
                    rank = step;
                    if rows
                        .iter()
                        .any(|row| row.values().any(|x| x.hi.abs() > tol))
                    {
                        return None;
                    }
                }
                // As in the correlation factorization, even a tiny positive
                // pivot can reveal negative energy in the remaining block.
                if pivot.hi <= 0. {
                    break;
                }
            }

            let column = std::mem::take(&mut rows[p]);
            for &i in column.keys() {
                pivots.remove(&key(i, diagonal[i], rows[i].len()));
                rows[i].remove(&p);
            }
            for (&i, &aip) in &column {
                let multiplier = aip.divided_by(pivot);
                let d = diagonal[i].minus_product(multiplier, aip);
                if !d.hi.is_finite() || d.hi < -tol {
                    return None;
                }
                diagonal[i] = d;
                for (&j, &ajp) in column.range(..i) {
                    let old = rows[i]
                        .get(&j)
                        .copied()
                        .unwrap_or(Residual { hi: 0., lo: 0. });
                    let updated = old.minus_product(multiplier, ajp);
                    if !updated.hi.is_finite() || (rank < n && updated.hi.abs() > tol) {
                        return None;
                    }
                    // Keep all nonzero fill, including the low word.
                    if updated.hi == 0. && updated.lo == 0. {
                        rows[i].remove(&j);
                        rows[j].remove(&i);
                    } else {
                        rows[i].insert(j, updated);
                        rows[j].insert(i, updated);
                    }
                }
            }
            for &i in column.keys() {
                pivots.insert(key(i, diagonal[i], rows[i].len()));
            }
        }
        Some(rank)
    }

    pub(in crate::circuit) fn validate_mutual(&self) -> Result<()> {
        let mut pairs = BTreeMap::new();
        let mut neighbors = BTreeMap::<Node, Vec<(Node, f64)>>::new();
        for (name, device) in &self.sens_devices {
            let &Device::Mutual {
                branches: (a, b),
                inductances: (la, lb),
                k,
            } = device
            else {
                continue;
            };
            let invalid = |code, reason| {
                error(format!(
                    "K-{code}: element={name} branches=({}, {}) k={k:?}: {reason}",
                    a.0, b.0
                ))
            };
            if !k.is_finite() {
                return Err(invalid("NONFINITE", "non-finite coupling coefficient"));
            }
            if k.abs() > 1. {
                return Err(invalid("RANGE", "coupling coefficient must be in [-1, 1]"));
            }
            if k.abs() == 1. {
                let pins = |row| {
                    self.inductors
                        .iter()
                        .find(|x| x.2 == row)
                        .map(|&(p, n, ..)| (p.min(n), p.max(n)))
                };
                if pins(a).is_some() && pins(a) == pins(b) {
                    return Err(invalid(
                        "SINGULAR",
                        "singular parallel winding inductance matrix",
                    ));
                }
            }
            if a == b {
                return Err(invalid("SELF", "self-coupling of an inductor"));
            }
            for (branch, l) in [(a, la), (b, lb)] {
                let winding = self.inductors.binary_search_by_key(&branch, |x| x.2);
                if winding.is_err() || !l.is_finite() || l <= 0. {
                    return Err(invalid(
                        "WINDING",
                        &format!("expected an inductor with finite positive inductance at branch={} L={l:?}", branch.0),
                    ));
                }
            }
            if let Some(first) = pairs.insert((a.min(b), a.max(b)), name.as_str()) {
                return Err(invalid(
                    "DUPLICATE",
                    &format!("duplicate K pair first defined by {first}"),
                ));
            }
            // Zero still declares a pair, but does not link the two energy blocks.
            if k != 0. {
                neighbors.entry(a).or_default().push((b, k));
                neighbors.entry(b).or_default().push((a, k));
            }
        }

        let mut seen = BTreeSet::new();
        for &start in neighbors.keys() {
            if !seen.insert(start) {
                continue;
            }
            let mut group = vec![start];
            let mut i = 0;
            while i < group.len() {
                for &(next, _) in &neighbors[&group[i]] {
                    if seen.insert(next) {
                        group.push(next);
                    }
                }
                i += 1;
            }
            let n = group.len();
            if n == 2 {
                continue; // |k| <= 1 is necessary and sufficient.
            }

            // L = diag(sqrt(Li)) K diag(sqrt(Li)). Test the unit-diagonal
            // matrix, with omitted pairs zero, so winding scales cannot hide
            // negative energy. Pivoted LDLᵀ accepts singular PSD groups.
            group.sort_unstable();
            let mut couplings = Vec::new();
            for (i, node) in group.iter().enumerate() {
                for &(other, k) in &neighbors[node] {
                    if *node < other {
                        couplings.push((i, group.binary_search(&other).unwrap(), k));
                    }
                }
            }
            if Self::winding_rank(n, couplings).is_none() {
                let cards: Vec<_> = pairs
                    .iter()
                    .filter(|((a, b), _)| {
                        group.binary_search(a).is_ok() && group.binary_search(b).is_ok()
                    })
                    .map(|(_, &name)| name)
                    .collect();
                let branches: Vec<_> = group.iter().map(|node| node.0).collect();
                return Err(error(format!(
                    "K-NONPSD: elements={cards:?} branches={branches:?}: inductance matrix must be positive semidefinite"
                )));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{api::AmsError, GROUND};

    fn windings<const N: usize>() -> (CircuitBuilder, [Node; N]) {
        let mut b = CircuitBuilder::new();
        let rows = std::array::from_fn(|i| {
            let p = b.node(&format!("w{i}"));
            b.inductor(p, GROUND, 1.)
        });
        (b, rows)
    }

    #[test]
    fn issue_2355_sparse_cycle_preserves_fill_at_the_passivity_boundary() {
        // On an even cycle the alternating mode has eigenvalue 1 - 2k.
        // Dropping the new edge between a pivot's neighbors loses this mode.
        const N: usize = 1024;
        for (k, rank) in [(0.49, Some(N)), (0.5, Some(N - 1)), (0.51, None)] {
            let pairs = (0..N).map(|i| (i, (i + 1) % N, k));
            assert_eq!(CircuitBuilder::winding_rank(N, pairs), rank, "k={k}");
        }
    }

    #[test]
    fn issue_2355_builder_validates_a_large_sparse_group_independently() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("w0");
        let mut prev = b.inductor(p, GROUND, 1.);
        for i in 1..10_000 {
            let p = b.node(&format!("w{i}"));
            let next = b.inductor(p, GROUND, 1.);
            b.record_sens_mutual(&format!("K{i}"), (prev, next), (1., 1.), 0.1);
            prev = next;
        }
        b.validate_mutual()?;
        Ok(())
    }

    #[test]
    fn static_mutual_flux_restamps_through_zero() -> crate::Result<()> {
        let pair = |k| {
            let (mut b, [p, s]) = windings();
            b.mutual_inductance("k1", (p, s), (1., 1.), k);
            (b, p, s)
        };
        let (b, p, s) = pair(0.);
        let mut c = b.build()?;
        for k in [1., 1_f64.next_down(), -0.5, 0., -1.] {
            c = pair(k).0.restamp(c)?;
            assert!(!c.traits().nonlinear() && c.core.devices.is_empty());
            assert!(c.is_purely_linear_for_lu_reuse());
            let mut x = c.initial();
            x[p.0] = 1.;
            x[s.0] = -1.;
            for workers in [1, 4] {
                c.set_osdi_workers(workers);
                let q = c.charges(&x)?;
                assert_eq!(q[p.0].to_bits(), (k - 1.).to_bits());
                assert_eq!(q[s.0].to_bits(), (1. - k).to_bits());
                let (_, jac) = c.transient_jacobians(0., &x)?;
                for (i, j) in [(p.0, s.0), (s.0, p.0)] {
                    assert_eq!(c.core.q.lin.get(i, j), -k);
                    assert_eq!(jac.get(i, j), -k);
                }
            }
        }
        Ok(())
    }

    fn rejected(b: CircuitBuilder, code: &str) -> String {
        let Err(AmsError::ProtocolViolation(message)) = b.build() else {
            panic!("expected {code} at build")
        };
        assert!(message.starts_with(code), "{message}");
        message
    }

    #[test]
    fn coefficient_bounds_are_strict_even_one_ulp_outside() {
        let outside = 1. + f64::EPSILON;
        for (k, code) in [
            (outside, "K-RANGE"),
            (-outside, "K-RANGE"),
            (f64::NAN, "K-NONFINITE"),
            (f64::INFINITY, "K-NONFINITE"),
            (f64::NEG_INFINITY, "K-NONFINITE"),
        ] {
            let (mut b, [p, s]) = windings();
            b.record_sens_mutual("Kbad", (p, s), (1., 1.), k);
            let msg = rejected(b, code);
            assert!(
                msg.contains("Kbad") && msg.contains(&format!("k={k:?}")),
                "{msg}"
            );
        }
    }

    #[test]
    fn rejects_self_coupling_and_invalid_windings() {
        let (mut b, [p]) = windings();
        b.record_sens_mutual("Kself", (p, p), (1., 1.), 0.);
        assert!(rejected(b, "K-SELF").contains("self-coupling"));

        let (mut b, [p]) = windings();
        let voltage = b.node("s");
        b.record_sens_mutual("Kbad", (p, voltage), (1., 1.), 1.);
        rejected(b, "K-WINDING");
    }

    #[test]
    fn duplicate_pair_reports_both_cards_even_when_reversed_or_zero() {
        for reverse in [false, true] {
            let (mut b, [p, s]) = windings();
            b.record_sens_mutual("Kfirst", (p, s), (1., 1.), 0.);
            let pair = if reverse { (s, p) } else { (p, s) };
            b.record_sens_mutual("Ksecond", pair, (1., 1.), -0.5);
            let msg = rejected(b, "K-DUPLICATE");
            assert!(msg.contains("Kfirst") && msg.contains("Ksecond"), "{msg}");
        }
    }

    #[test]
    fn indefinite_three_winding_group_names_only_its_own_cards() {
        // A sign conflict, a missing edge, and a zero-diagonal residual
        // with nonzero off-diagonals after eliminating a perfect coupling.
        for (k12, k23, k13) in [
            (0.9, 0.9, Some(-0.9)),
            (0.9, 0.9, None),
            (1., -1., Some(1.)),
        ] {
            let (mut b, [l1, l2, l3, l4, l5]) = windings();
            b.record_sens_mutual("Kother", (l4, l5), (1., 1.), 1.);
            b.record_sens_mutual("K12", (l1, l2), (1., 1.), k12);
            b.record_sens_mutual("K23", (l2, l3), (1., 1.), k23);
            if let Some(k) = k13 {
                b.record_sens_mutual("K13", (l1, l3), (1., 1.), k);
            }
            let msg = rejected(b, "K-NONPSD");
            assert!(
                msg.contains("positive semidefinite") && !msg.contains("Kother"),
                "{msg}"
            );
            assert!(msg.contains("K12") && msg.contains("K23"), "{msg}");
            assert_eq!(msg.contains("K13"), k13.is_some());
        }
    }

    #[test]
    fn checks_whole_group_even_when_every_triple_is_psd() {
        // Equicorrelation -0.4 has eigenvalue 0.2 for three windings, -0.2 for four.
        let (mut b, rows) = windings::<4>();
        for (i, &a) in rows.iter().enumerate() {
            for (j, &other) in rows[..i].iter().enumerate() {
                b.record_sens_mutual(&format!("K{i}{j}"), (a, other), (1., 1.), -0.4);
            }
        }
        rejected(b, "K-NONPSD");
    }

    #[test]
    fn accepts_positive_definite_and_rank_deficient_transformers() -> Result<()> {
        for [k12, k23, k13] in [[0.5, 0.125, -0.25], [-0.5; 3], [1., -1., -1.]] {
            let (mut b, [l1, l2, l3]) = windings();
            b.record_sens_mutual("K12", (l1, l2), (1., 1.), k12);
            b.record_sens_mutual("K23", (l2, l3), (1., 1.), k23);
            b.record_sens_mutual("K13", (l1, l3), (1., 1.), k13);
            b.build()?;
        }
        Ok(())
    }
}
