//! Partition rail loads in Norton form. Summing the pad transadmittances
//! and the driving-point conductance before the rail solve makes one port
//! per (partition, supply domain). In an implicit stage, Schur elimination
//! also includes the local capacitive response in the port admittance.
use crate::{api::Coupling, error, linear::Matrix, Node, Result, SsL2e, GROUND};
use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub(crate) struct PartitionPort {
    pub dd: Node,
    pub ss: Node,
    pub drivers: Vec<usize>,
    pub currents: [Node; 2],
}
pub(crate) fn ports(drivers: &[SsL2e]) -> Result<Vec<PartitionPort>> {
    let mut groups = BTreeMap::new();
    for (i, d) in drivers
        .iter()
        .enumerate()
        .filter(|(_, d)| d.coupling == Coupling::Lumped)
    {
        let key = (d.partition, d.domain);
        let p = groups.entry(key).or_insert_with(|| PartitionPort {
            dd: d.vdd,
            ss: d.vss,
            drivers: vec![],
            currents: [GROUND; 2],
        });
        if p.dd != d.vdd || p.ss != d.vss {
            return Err(error(
                "a lumped domain port must share supply and return terminals",
            ));
        }
        p.drivers.push(i);
    }
    Ok(groups.into_values().collect())
}
impl PartitionPort {
    pub fn quadrature_errors<'a>(
        &'a self,
        time: f64,
        drivers: &'a [SsL2e],
        states: [&'a [f64]; 3],
        weights: [f64; 2],
        [atol, current_atol]: [f64; 2],
        rtol: f64,
    ) -> impl Iterator<Item = (usize, f64)> + Clone + 'a {
        self.currents
            .iter()
            .enumerate()
            .filter_map(move |(side, branch)| {
                if *branch == GROUND {
                    return None;
                }
                let [start, mid, end] = states.map(|x| x[branch.0]);
                let g: f64 = self
                    .drivers
                    .iter()
                    .map(|&i| drivers[i].conductances(time)[side])
                    .sum();
                // The common h cancels between the charge defect and its tolerance.
                // Each terminal contributes voltage atol to the drop. Charge
                // increments get a looser relative tolerance than state variables.
                // A released leg has zero conductance. Preserve the current
                // tolerance so residual roundoff at the corner cannot force
                // repeated reductions of the following step.
                let scale = (2. * atol * g).max(current_atol)
                    + rtol.sqrt() * start.abs().max(mid.abs()).max(end.abs());
                if scale > 0. {
                    let defect = weights[0] * (start - mid) + weights[1] * (end - mid);
                    Some((branch.0, defect.abs() / scale))
                } else {
                    None
                }
            })
    }
    pub fn stamp_slopes(&self, t: f64, drivers: &[SsL2e], matrix: &mut Matrix) {
        for ((rail, branch), side) in [self.dd, self.ss].into_iter().zip(self.currents).zip(0..) {
            if branch == GROUND {
                continue;
            }
            for &i in &self.drivers {
                let d = &drivers[i];
                let k = d.slopes(t)[side];
                matrix.add(branch.0, rail.0, -k);
                if d.pad != GROUND {
                    matrix.add(branch.0, d.pad.0, k);
                }
            }
        }
    }
}
