use super::{AdjointHeatmap, Candidate};
use crate::{error, Node, Result};

impl AdjointHeatmap {
    fn scan_triangles(
        &self,
        nodes: &[Node],
        width: f64,
        mut emit: impl FnMut(Candidate),
    ) -> Result<()> {
        let mut sums: Vec<_> = nodes
            .iter()
            .copied()
            .filter(|node| self.injectable.get(node.0) == Some(&true))
            .map(|node| (node, -0.0))
            .collect();
        if sums.is_empty() {
            return Ok(());
        }

        let half = width * 0.5;
        let (mut left, mut right) = (0, 0);
        for (_, center) in self.pulse_centers(width) {
            if !center.is_finite() {
                return Err(error("invalid adjoint pulse"));
            }
            // Snapped centers are nondecreasing. Each cursor crosses the tape
            // once, excluding both endpoints even when the half-width rounds to zero.
            while left < self.samples.len() && self.samples[left].time <= center - half {
                left += 1;
            }
            right = right.max(left);
            while right < self.samples.len() && self.samples[right].time < center + half {
                right += 1;
            }

            // Share each weight across nodes. A rolling sum would change the
            // rounding, so replay the window in time order with f64::sum's -0.0 seed.
            for sample in &self.samples[left..right] {
                let weight = (1. - (sample.time - center).abs() / half) * sample.area / half;
                for (node, sum) in &mut sums {
                    *sum += weight * sample.sensitivity(*node)?;
                }
            }
            for (node, sum) in &mut sums {
                if !sum.is_finite() {
                    return Err(error("non-finite adjoint pulse sensitivity"));
                }
                emit(Candidate {
                    node: *node,
                    t_inj: center,
                    signed_lambda: *sum,
                });
                *sum = -0.0;
            }
        }
        Ok(())
    }

    /// Rank physically accessible nodes and mesh phases for complete triangular
    /// pulses. Pass netlist terminal nodes to exclude private compact-model rows.
    /// Clamped potentials, branch currents and numerical zeros are discarded.
    pub fn top_candidates(
        &self,
        nodes: &[Node],
        width: f64,
        limit: usize,
    ) -> Result<Vec<Candidate>> {
        if !(width.is_finite() && width > 0.) {
            return Err(error("invalid adjoint pulse width"));
        }
        if limit == 0 {
            return Ok(Vec::new());
        }

        // The encounter index reproduces stable center-major, caller-node order
        // even when a tie straddles a selection boundary.
        let rank = |(i, a): &(usize, Candidate), (j, b): &(usize, Candidate)| {
            b.signed_lambda
                .abs()
                .total_cmp(&a.signed_lambda.abs())
                .then(i.cmp(j))
        };
        let mut best = Vec::new();
        let mut index = 0;
        self.scan_triangles(nodes, width, |candidate| {
            best.push((index, candidate));
            index += 1;
            // Amortize linear selection over batches of 'limit' new candidates.
            if best.len() == limit.saturating_mul(2) {
                best.select_nth_unstable_by(limit, rank);
                best.truncate(limit);
            }
        })?;
        best.sort_unstable_by(rank);
        if let Some((_, first)) = best.first() {
            let floor = first.signed_lambda.abs() * 1e-12;
            best.retain(|(_, c)| c.signed_lambda.abs() > floor);
        }
        Ok(best.into_iter().take(limit).map(|(_, c)| c).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adjoint::{
        tests::{four_way, BASELINE},
        AdjointSample,
    };

    // Opposite signs, a duplicate, a clamped node and an out-of-range node.
    const NODES: [Node; 8] = [
        Node(2),
        Node(0),
        Node(1),
        Node(2),
        Node(3),
        Node(4),
        Node(5),
        Node(usize::MAX),
    ];

    fn heatmap(case: usize) -> AdjointHeatmap {
        let times: Vec<_> = (0..=64)
            .map(|i| match i {
                // Exercise snapping at both ends for width 8.
                4 if case % 2 == 1 => 4.0_f64.next_down(),
                60 if case % 2 == 1 => 60.0_f64.next_up(),
                _ if case % 2 == 1 && i % 2 == 1 => i as f64 + case as f64 / 32.,
                _ => i as f64,
            })
            .collect();
        let samples = times
            .iter()
            .enumerate()
            .map(|(i, &time)| {
                let value = if case == 0 {
                    1. // ties across centers, including at the truncation boundary
                } else {
                    [1e16, -1., -1e16, 3., -0., 0.125, -2.5][(i + case) % 7]
                };
                AdjointSample {
                    time,
                    area: (times[(i + 1).min(64)] - times[i.saturating_sub(1)]) * 0.5,
                    state: Default::default(),
                    lambda: vec![0., value, -value, -0., 1e-12, 1e-12_f64.next_up()],
                }
            })
            .collect();
        AdjointHeatmap {
            steps: vec![],
            samples,
            injectable: vec![false, true, true, true, true, true],
        }
    }

    // Original per-node binary search and ordered Iterator::sum.
    fn baseline(heat: &AdjointHeatmap, width: f64) -> Result<Vec<Candidate>> {
        let mut all = Vec::new();
        for (_, t_inj) in heat.pulse_centers(width) {
            for node in NODES {
                if heat.injectable.get(node.0) == Some(&true) {
                    all.push(Candidate {
                        node,
                        t_inj,
                        signed_lambda: heat.triangle_sensitivity(node, t_inj, width)?,
                    });
                }
            }
        }
        Ok(all)
    }

    fn record(bits: &mut Vec<u64>, candidates: &[Candidate]) {
        bits.push(candidates.len() as u64);
        for c in candidates {
            bits.extend([
                c.node.0 as u64,
                c.t_inj.to_bits(),
                c.signed_lambda.to_bits(),
            ]);
        }
    }

    #[test]
    fn overflowing_pulses_are_errors_even_when_ranking_one_candidate() {
        let mut heat = heatmap(0);
        heat.samples[32].lambda[1] = f64::MAX;
        assert!(heat.triangle_sensitivity(Node(1), 32., 1.).is_err());
        assert!(heat.top_candidates(&[Node(2), Node(1)], 1., 1).is_err());
    }

    #[test]
    fn edited_heatmap_handles_empty_and_truncated_samples() -> Result<()> {
        let mut heat = heatmap(0);
        heat.samples[32].lambda.clear();
        assert!(heat.triangle_sensitivity(Node(1), 32., 2.).is_err());
        assert!(heat.top_candidates(&NODES, 2., 1).is_err());
        assert!(heat.top_node_peaks(&NODES, 2., 1).is_err());
        heat.samples.clear();
        assert!(heat.top_candidates(&NODES, 2., 1)?.is_empty());
        assert!(heat.top_node_peaks(&NODES, 2., 1)?.is_empty());
        assert_eq!(
            heat.triangle_sensitivity(Node(1), 32., 2.)?.to_bits(),
            (-0_f64).to_bits()
        );
        Ok(())
    }

    #[test]
    fn triangle_scan_four_way_zero_ulp() -> Result<()> {
        four_way(|case, _| {
            let heat = heatmap(case);
            let mut bits = vec![];
            for width in [f64::from_bits(1), 2., 8., 19.75, 64.] {
                let raw = if BASELINE.get() {
                    baseline(&heat, width)?
                } else {
                    let mut raw = vec![];
                    heat.scan_triangles(&NODES, width, |c| raw.push(c))?;
                    raw
                };
                // Inspect zeros before the public method applies its relative floor.
                assert!(raw
                    .iter()
                    .any(|c| c.signed_lambda.to_bits() == (-0.0_f64).to_bits()));
                record(&mut bits, &raw);
            }
            Ok(bits)
        })
    }

    #[test]
    fn top_candidates_four_way_zero_ulp() -> Result<()> {
        four_way(|case, _| {
            let heat = heatmap(case);
            let mut bits = vec![];
            for width in [2., 8., 19.75, 64., 65.] {
                for limit in [0, 1, 5, 31, usize::MAX] {
                    let ranked = if BASELINE.get() {
                        let mut all = baseline(&heat, width)?;
                        all.sort_by(|a, b| b.signed_lambda.abs().total_cmp(&a.signed_lambda.abs()));
                        if let Some(first) = all.first() {
                            let floor = first.signed_lambda.abs() * 1e-12;
                            all.retain(|c| c.signed_lambda.abs() > floor);
                        }
                        all.truncate(limit);
                        all
                    } else {
                        heat.top_candidates(&NODES, width, limit)?
                    };
                    record(&mut bits, &ranked);
                }
            }
            Ok(bits)
        })
    }
}
