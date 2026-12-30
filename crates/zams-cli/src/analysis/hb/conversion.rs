//! Map solver block positions to the signed sideband labels used by both readouts.
use super::{Flags, HarmonicBalance, Result, Table};
use crate::rf::HbReadout;
use zams_solve::QpHarmonicBalance;

pub(super) enum Orbit {
    One(HarmonicBalance),
    Two(QpHarmonicBalance),
}

impl Orbit {
    pub(super) fn conversion_plan<'a>(
        &self,
        circuit: &'a zams_solve::Circuit,
    ) -> Result<Option<zams_solve::HbPacPlan<'a>>> {
        match self {
            Self::One(hb) => {
                let plan = circuit.hb_pac_plan(hb)?;
                super::noise::check_conversion_energy(circuit, hb, 0.01, "PAC/PXF")?;
                Ok(Some(plan))
            }
            Self::Two(hb) => {
                circuit.check_qp_conversion_energy(hb)?;
                Ok(None)
            }
        }
    }

    pub(super) fn two_tone(&self) -> bool {
        matches!(self, Self::Two(_))
    }

    pub(super) fn dimension(&self) -> usize {
        match self {
            Self::One(hb) => hb.harmonics[0].len(),
            Self::Two(hb) => hb.harmonics[0].len(),
        }
    }

    pub(super) fn columns(&self, table: &mut Table, center: &str, rest: &[&str]) -> Result<()> {
        let indices: &[&str] = if self.two_tone() {
            &["k1", "k2"]
        } else {
            &["sideband"]
        };
        table.columns(
            std::iter::once(center)
                .chain(indices.iter().chain(rest).copied())
                .map(str::to_owned),
        )
    }

    pub(super) fn fields(&self, a: i32, b: i32) -> String {
        if self.two_tone() {
            format!("{a},{b}")
        } else {
            a.to_string()
        }
    }

    pub(super) fn frequency(&self, center: f64, a: i32, b: i32) -> f64 {
        match self {
            Self::One(hb) => f64::from(a).mul_add(hb.frequency_hz, center),
            Self::Two(hb) => {
                let [f1, f2] = hb.frequencies_hz;
                center + f64::from(a).mul_add(f1, f64::from(b) * f2)
            }
        }
    }

    pub(super) fn bands(
        &self,
        flags: &Flags,
        card: Option<&HbReadout>,
        pac_limit: Option<usize>,
    ) -> Result<Vec<(usize, i32, i32)>> {
        let indices: Vec<_> = match self {
            Self::One(hb) => {
                let k = (hb.harmonics.len() - 1) as i32;
                (-k..=k).map(|h| (h, 0)).collect()
            }
            Self::Two(hb) => hb.signed_indices().collect(),
        };
        let selected = if let Some(value) = flags.get("--sideband") {
            Some(if self.two_tone() {
                let (a, b) = value
                    .split_once(',')
                    .ok_or("two-tone --sideband requires K1,K2")?;
                (crate::integer(a.trim())?, crate::integer(b.trim())?)
            } else {
                (crate::integer(value)?, 0)
            })
        } else {
            card.and_then(|c| Some((c.reference?, c.reference2.unwrap_or(0))))
        };
        let limit = card.and_then(|c| c.limit).or(pac_limit);
        let limit2 = card.and_then(|c| c.limit2);
        let norm = |a: i32, b: i32| (a.abs() + b.abs()) as usize;
        if let Some(key) = selected {
            if !indices.contains(&key) {
                return Err(format!("reference sideband {key:?} outside HB lattice").into());
            }
        }
        if let Some(max) = limit {
            let outside = if let Some(bmax) = limit2 {
                !indices.iter().any(|&(a, _)| a == max as i32)
                    || !indices.iter().any(|&(_, b)| b == bmax as i32)
            } else {
                !indices.iter().any(|&(a, b)| norm(a, b) >= max)
            };
            if outside && (pac_limit.is_none() || selected.is_none()) {
                return Err("maxsideband exceeds HB order".into());
            }
        }
        Ok(indices
            .into_iter()
            .enumerate()
            .filter_map(|(i, (a, b))| {
                let keep = if let Some(key) = selected {
                    key == (a, b)
                } else if let Some((x, y)) = limit.zip(limit2) {
                    a.unsigned_abs() as usize <= x && b.unsigned_abs() as usize <= y
                } else {
                    limit.is_none_or(|max| norm(a, b) <= max)
                };
                keep.then_some((i, a, b))
            })
            .collect())
    }
}
