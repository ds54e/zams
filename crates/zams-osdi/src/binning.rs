//! Select model bins and compare adjoining bins at a common bias and temperature.
use crate::abi::{ANALYSIS_TRAN, GROUND};
use crate::library::invalid;
use crate::{OsdiArena, Result};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BinAxis {
    Length,
    Width,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BinError {
    NonFiniteGeometry(BinAxis),
    InvalidBounds(BinAxis),
    EmptyTable,
    Gap,
    Overlap { models: Vec<String> },
}

impl std::fmt::Display for BinError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NonFiniteGeometry(axis) => write!(f, "non-finite bin geometry on {axis:?} axis"),
            Self::InvalidBounds(axis) => write!(
                f,
                "invalid bin bounds on {axis:?} axis: expected finite minimum < maximum"
            ),
            Self::EmptyTable => f.write_str("empty bin table"),
            Self::Gap => f.write_str("bin gap"),
            Self::Overlap { models } => write!(f, "bin overlap among {}", models.join(", ")),
        }
    }
}

impl std::error::Error for BinError {}

/// Finite, strictly increasing model limits in metres, checked at declaration.
#[derive(Debug, Clone, Copy)]
pub struct BinBounds {
    lmin: f64,
    lmax: f64,
    wmin: f64,
    wmax: f64,
}

impl BinBounds {
    pub fn new(lmin: f64, lmax: f64, wmin: f64, wmax: f64) -> std::result::Result<Self, BinError> {
        for (axis, lo, hi) in [(BinAxis::Length, lmin, lmax), (BinAxis::Width, wmin, wmax)] {
            if !lo.is_finite() || !hi.is_finite() || lo >= hi {
                return Err(BinError::InvalidBounds(axis));
            }
        }
        Ok(Self {
            lmin,
            lmax,
            wmin,
            wmax,
        })
    }

    /// Limits in LMIN, LMAX, WMIN, WMAX order.
    pub fn as_array(&self) -> [f64; 4] {
        [self.lmin, self.lmax, self.wmin, self.wmax]
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ModelBin<'a> {
    pub name: &'a str,
    pub bounds: BinBounds,
    /// Lexical scope depth. A deeper matching declaration shadows outer ones.
    pub depth: usize,
}

// Scaled geometry and the same decimal bound can round a few units apart.
fn at(x: f64, edge: f64) -> bool {
    (x - edge).abs() <= 4. * f64::EPSILON * edge.abs()
}

fn covers(x: f64, lo: f64, hi: f64) -> bool {
    (x >= lo || at(x, lo)) && (x <= hi || at(x, hi))
}

/// ngspice-47 INPgetModBin accepts distances strictly below one nanometre
/// from either edge. Use only for an unambiguous BSIM3 gap, after the
/// ordinary selection so adjacent bins keep their exact ownership.
pub fn bsim3_edge_match([lmin, lmax, wmin, wmax]: [f64; 4], l: f64, w: f64) -> bool {
    let near = |x: f64, lo: f64, hi: f64| x > 0. && lo - x < 1e-9 && x - hi < 1e-9;
    near(l, lmin, lmax) && near(w, wmin, wmax)
}

/// Select a visible model by scaled length and width in metres. Lower edges
/// are inclusive. Upper edges are inclusive unless another bin covers the
/// point beyond that edge. At the deepest matching scope, overlaps report
/// all conflicting names in lexical order, independent of table order.
pub fn select_bin<'a>(
    bins: impl IntoIterator<Item = ModelBin<'a>, IntoIter: Clone>,
    length: f64,
    width: f64,
) -> std::result::Result<&'a str, BinError> {
    for (axis, value) in [(BinAxis::Length, length), (BinAxis::Width, width)] {
        if !value.is_finite() {
            return Err(BinError::NonFiniteGeometry(axis));
        }
    }
    let bins = bins.into_iter();
    if bins.clone().next().is_none() {
        return Err(BinError::EmptyTable);
    }
    // A disjoint bin across a gap cannot claim either upper edge.
    let candidates = bins.filter(|bin| {
        let b = bin.bounds;
        covers(length, b.lmin, b.lmax) && covers(width, b.wmin, b.wmax)
    });
    // Resolve width first. A bin ending at an internal width edge must not
    // extend the outer length of the slice starting there.
    let wmax = candidates
        .clone()
        .map(|bin| bin.bounds.wmax)
        .reduce(f64::max)
        .ok_or(BinError::Gap)?;
    let slice = candidates.filter(|bin| !at(width, bin.bounds.wmax) || bin.bounds.wmax == wmax);
    let lmax = slice
        .clone()
        .map(|bin| bin.bounds.lmax)
        .reduce(f64::max)
        .ok_or(BinError::Gap)?;
    let matches = slice.filter(|bin| !at(length, bin.bounds.lmax) || bin.bounds.lmax == lmax);
    let depth = matches
        .clone()
        .map(|bin| bin.depth)
        .max()
        .ok_or(BinError::Gap)?;
    let mut visible = matches.filter(|bin| bin.depth == depth).map(|bin| bin.name);
    let first = visible.next().ok_or(BinError::Gap)?;
    if let Some(second) = visible.next() {
        let mut models = vec![first.to_owned(), second.to_owned()];
        models.extend(visible.map(str::to_owned));
        models.sort_unstable();
        return Err(BinError::Overlap { models });
    }
    Ok(first)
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
    if a.charges.is_empty() || a.charges.len() != b.charges.len() {
        return Err(invalid("bin probe requires matching charge vectors"));
    }
    for (i, (q1, q2)) in a.charges.into_iter().zip(b.charges).enumerate() {
        compare(q1, q2, tolerance.charge_abs, &format!("charge[{i}]"))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bin(name: &str, [lmin, lmax, wmin, wmax]: [f64; 4]) -> ModelBin<'_> {
        ModelBin {
            name,
            bounds: BinBounds::new(lmin, lmax, wmin, wmax).unwrap(),
            depth: 0,
        }
    }

    #[test]
    fn lower_edges_and_outer_maxima_are_inclusive() {
        let bins = [
            bin("short", [0., 1., 0., 3.]),
            bin("narrow", [1., 3., 0., 1.]),
            bin("wide", [1., 2., 1., 2.]),
        ];
        for (length, width, expected) in [
            (0., 0., "short"),
            (1., 0., "narrow"),
            (1., 1., "wide"),
            (1_f64.next_down(), 1_f64.next_down(), "wide"),
            (1., 3., "short"),
            (3., 1., "narrow"),
            (2., 2., "wide"),
        ] {
            assert_eq!(select_bin(bins, length, width), Ok(expected));
        }
        assert_eq!(select_bin(bins, 2.1, 2.), Err(BinError::Gap));
    }

    #[test]
    fn upper_edges_before_gaps_belong_to_the_covering_bin() {
        let bins = [
            bin("corner", [0.1, 0.2, 0.5, 1.]),
            bin("long", [1., 10., 0.5, 1.]),
            bin("wide", [0.1, 0.2, 5., 10.]),
        ];
        for (l, w) in [(0.2, 0.7), (0.15, 1.), (0.2, 1.)] {
            assert_eq!(select_bin(bins, l, w), Ok("corner"));
        }
        for (l, w) in [(0.3, 0.7), (0.15, 2.), (0.3, 2.)] {
            assert_eq!(select_bin(bins, l, w), Err(BinError::Gap));
        }
    }

    #[test]
    fn rejects_inverted_equal_and_non_finite_bounds_on_each_axis() {
        for (lo, hi) in [
            (2., 1.),
            (1., 1.),
            (f64::NAN, 1.),
            (0., f64::NAN),
            (f64::NEG_INFINITY, 1.),
            (0., f64::INFINITY),
        ] {
            assert_eq!(
                BinBounds::new(lo, hi, 0., 1.).unwrap_err(),
                BinError::InvalidBounds(BinAxis::Length)
            );
            assert_eq!(
                BinBounds::new(0., 1., lo, hi).unwrap_err(),
                BinError::InvalidBounds(BinAxis::Width)
            );
        }
    }

    #[test]
    fn non_finite_geometry_identifies_the_axis_before_lookup() {
        let bins = [bin("m", [0., 2., 0., 2.])];
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                select_bin(bins, bad, 1.),
                Err(BinError::NonFiniteGeometry(BinAxis::Length))
            );
            assert_eq!(
                select_bin(bins, 1., bad),
                Err(BinError::NonFiniteGeometry(BinAxis::Width))
            );
        }
    }

    #[test]
    fn empty_table_is_distinct_from_a_gap() {
        assert_eq!(select_bin([], 1., 1.), Err(BinError::EmptyTable));
        let bins = [bin("m", [0., 1., 0., 1.])];
        assert_eq!(select_bin(bins, 2., 1.), Err(BinError::Gap));
        assert_eq!(select_bin(bins, 1., 2.), Err(BinError::Gap));
    }

    #[test]
    fn deepest_match_wins_and_same_depth_ties_are_order_independent() {
        let parent = bin("parent", [0., 3., 0., 3.]);
        let a = ModelBin {
            depth: 1,
            ..bin("a", [0., 2., 0., 2.])
        };
        let b = ModelBin { name: "b", ..a };
        let c = ModelBin { name: "c", ..a };
        for bins in [[parent, a], [a, parent]] {
            assert_eq!(select_bin(bins, 1., 1.), Ok("a"));
        }
        for bins in [[parent, c, a, b], [b, a, c, parent]] {
            assert_eq!(
                select_bin(bins, 1., 1.),
                Err(BinError::Overlap {
                    models: vec!["a".into(), "b".into(), "c".into()]
                })
            );
        }
    }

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
