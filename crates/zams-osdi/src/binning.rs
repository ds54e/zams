//! Compare adjoining geometry bins at the same electrical bias and temperature.
use crate::abi::{ANALYSIS_TRAN, GROUND};
use crate::library::invalid;
use crate::{OsdiArena, Result};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BinAxis {
    Length,
    Width,
}

/// Absolute floors are in siemens and coulombs. The relative allowance is
/// multiplied by the larger magnitude on either side, independently per quantity.
#[derive(Debug, Clone, Copy)]
pub struct BinTolerance {
    pub gm_abs: f64,
    pub charge_abs: f64,
    pub relative: f64,
}

impl Default for BinTolerance {
    fn default() -> Self {
        Self {
            gm_abs: 1e-10,
            charge_abs: 1e-18,
            relative: 1e-3,
        }
    }
}

#[derive(Debug)]
pub struct BinSample {
    /// Partial of the selected drain current with respect to the gate voltage.
    pub gm: f64,
    /// Charges in the same physical terminal order on both sides of the boundary.
    pub charges: Vec<f64>,
}

impl BinSample {
    /// Sample local drain transconductance and the selected compact charge rows.
    /// Use independent, ungrounded probe terminals. For devices with internal
    /// resistances select the intrinsic drain/gate rows. `bias` uses compact
    /// ordering, while the node arguments use descriptor indices.
    pub fn at_bias(
        arena: &mut OsdiArena,
        bias: &[f64],
        drain: usize,
        gate: usize,
        charge_nodes: &[usize],
    ) -> Result<Self> {
        let slot = |i| {
            arena
                .scatter()
                .node_mapping
                .get(i)
                .copied()
                .filter(|&r| r != GROUND)
                .ok_or_else(|| invalid(format!("unavailable bin probe node {i}")))
        };
        let (d, g) = (slot(drain)?, slot(gate)?);
        if d == g {
            return Err(invalid("tied bin probe drain and gate"));
        }
        let rows = charge_nodes
            .iter()
            .map(|&i| slot(i))
            .collect::<Result<Vec<_>>>()?;
        let start = arena.snapshot();
        let result = arena.eval(bias, 0., ANALYSIS_TRAN).map(|out| {
            let gm = out
                .scatter
                .jacobian
                .iter()
                .zip(out.jr)
                .filter(|(entry, _)| **entry == (d, g))
                .map(|(_, v)| *v)
                .sum();
            Self {
                gm,
                charges: rows.iter().map(|&r| out.q[r as usize]).collect(),
            }
        });
        arena.restore(&start)?;
        result
    }
}

/// Sample at `boundary ± step` along one axis (geometry and step in metres).
/// The callback performs the normal bin selection for each (L,W) and evaluates
/// that card at a common bias. Choose a step small relative to the bin widths.
pub fn check_bin_boundary(
    axis: BinAxis,
    length: f64,
    width: f64,
    step: f64,
    tolerance: BinTolerance,
    mut sample: impl FnMut(f64, f64) -> Result<BinSample>,
) -> Result<()> {
    let mid = match axis {
        BinAxis::Length => length,
        BinAxis::Width => width,
    };
    let (lo, hi) = (mid - step, mid + step);
    if ![length, width, lo, hi]
        .iter()
        .all(|v| v.is_finite() && *v > 0.)
        || !(lo < mid && mid < hi)
        || ![tolerance.gm_abs, tolerance.charge_abs, tolerance.relative]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.)
    {
        return Err(invalid("invalid geometry bin boundary, step or tolerance"));
    }
    let mut at = |v| match axis {
        BinAxis::Length => sample(v, width),
        BinAxis::Width => sample(length, v),
    };
    let (a, b) = (at(lo)?, at(hi)?);
    if a.charges.is_empty() || a.charges.len() != b.charges.len() {
        return Err(invalid(
            "bin probe requires matching terminal charge vectors",
        ));
    }
    let compare = |a: f64, b: f64, floor: f64, quantity: &str| {
        if !a.is_finite()
            || !b.is_finite()
            || (a - b).abs() > floor + tolerance.relative * a.abs().max(b.abs())
        {
            Err(invalid(format!(
                "{axis:?} boundary at (L={length:e}, W={width:e}): {quantity} {a:e} -> {b:e}"
            )))
        } else {
            Ok(())
        }
    };
    compare(a.gm, b.gm, tolerance.gm_abs, "gm")?;
    for (i, (q1, q2)) in a.charges.into_iter().zip(b.charges).enumerate() {
        compare(q1, q2, tolerance.charge_abs, &format!("charge[{i}]"))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn both_axes_hold_the_other_coordinate_fixed_and_detect_component_jumps() {
        for (axis, index) in [(BinAxis::Length, 0), (BinAxis::Width, 1)] {
            for defect in ["smooth", "gm", "charge"] {
                let mid = [1e-6, 2e-6];
                let mut points = Vec::new();
                let checked = check_bin_boundary(
                    axis,
                    mid[0],
                    mid[1],
                    1e-12,
                    BinTolerance::default(),
                    |l, w| {
                        points.push([l, w]);
                        let jumped = [l, w][index] >= mid[index];
                        let gm = 1e-3 * w / l * if jumped && defect == "gm" { 1.1 } else { 1. };
                        let q = 1e-2
                            * w
                            * l
                            * if jumped && defect == "charge" {
                                0.8
                            } else {
                                1.
                            };
                        Ok(BinSample {
                            gm,
                            charges: vec![q, -q],
                        })
                    },
                );
                assert_eq!(points.len(), 2);
                assert_eq!(points[0][1 - index], mid[1 - index]);
                assert_eq!(points[1][1 - index], mid[1 - index]);
                assert!(points[0][index] < mid[index] && mid[index] < points[1][index]);
                if defect == "smooth" {
                    checked.unwrap();
                } else {
                    assert!(checked.unwrap_err().to_string().contains(defect));
                }
            }
        }
    }
}
