//! One-sided OSDI spectra at a frozen bias.
use crate::abi::{GROUND, NOISE_TYPE_FLICKER, NOISE_TYPE_WHITE, OsdiDescriptor04, OsdiNodePair};
use crate::library::{Model, array, invalid};
use crate::{Result, ScatterMap, SlotClass};

/// Immutable spectra of one native instance on a caller-supplied frequency grid.
/// Source indices follow descriptor order, including colored and internal flow sources.
#[derive(Debug)]
pub struct NoiseTape<'grid> {
    pub(crate) grid: &'grid [f64],
    pub(crate) sources: Vec<(String, u32, u32)>,
    pub(crate) densities: Vec<f64>,
}

impl NoiseTape<'_> {
    pub fn frequencies(&self) -> &[f64] {
        self.grid
    }

    /// Source label and the two external equation rows of its coherent injection.
    pub fn sources(&self) -> &[(String, u32, u32)] {
        &self.sources
    }

    /// One PSD per source at this grid index, in the same order as `sources`.
    pub fn densities(&self, index: usize) -> Option<&[f64]> {
        self.grid.get(index)?;
        let width = self.sources.len();
        Some(&self.densities[index * width..(index + 1) * width])
    }
}

enum NoiseTransfer {
    Flicker,
    Colored,
    Kcl,
    PspNoii,
    UnsupportedFlow,
}

pub(crate) struct NoiseEntry {
    pub index: usize,
    pub name: String,
    pub nodes: OsdiNodePair,
    transfer: NoiseTransfer,
}

/// Spectral support declared by an OSDI descriptor, independent of bias.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NoiseCapability {
    Unknown,
    WhiteOnly,
    Colored,
}

impl Model {
    pub(crate) fn noise_capability(&self) -> NoiseCapability {
        if !self.noise_sources.is_empty() && !self.typed_noise {
            NoiseCapability::Unknown
        } else if self.noise.iter().any(|entry| {
            matches!(
                entry.transfer,
                NoiseTransfer::Flicker | NoiseTransfer::Colored
            )
        }) {
            NoiseCapability::Colored
        } else {
            NoiseCapability::WhiteOnly
        }
    }

    pub(crate) unsafe fn read_noise(&mut self, d: &OsdiDescriptor04) -> Result<()> {
        self.load_noise04 = d.base.load_noise;
        self.typed_noise = !d.noise_source_type.is_null();
        if !self.typed_noise {
            return Ok(());
        }
        let count = d.base.num_noise_src;
        let types = unsafe { array(d.noise_source_type, count, "noise types")? };
        self.load_noise_params = d
            .load_noise_params
            .filter(|_| types.contains(&NOISE_TYPE_FLICKER));
        for (index, ((label, nodes), &ty)) in self.noise_sources.iter().zip(types).enumerate() {
            let nodes = *nodes;
            let transfer = if ty == NOISE_TYPE_FLICKER {
                NoiseTransfer::Flicker
            } else if ty != NOISE_TYPE_WHITE {
                NoiseTransfer::Colored
            } else if label == "igig"
                && self.name.starts_with("PSP103")
                && nodes.node_2 == GROUND
                && self
                    .nodes
                    .get(nodes.node_1 as usize)
                    .is_some_and(|n| n == "flow(NOII)")
            {
                NoiseTransfer::PspNoii
            } else if [nodes.node_1, nodes.node_2]
                .iter()
                .any(|&n| n != GROUND && self.node_class[n as usize] == SlotClass::Flow)
            {
                NoiseTransfer::UnsupportedFlow
            } else {
                NoiseTransfer::Kcl
            };
            self.noise.push(NoiseEntry {
                index,
                name: label.clone(),
                nodes,
                transfer,
            });
        }
        Ok(())
    }
}

#[derive(Debug)]
pub struct WhiteNoiseSource {
    pub descriptor_index: usize,
    pub name: String,
    /// A²/Hz before transfer to circuit rows.
    pub density: f64,
    /// External circuit KCL rows sharing this source's single Wiener increment.
    pub rows: Vec<(u32, f64)>,
}

#[derive(Debug, Default)]
pub struct WhiteNoiseSample {
    /// A non-white source lacks proof of zero power at all frequencies at this bias.
    pub has_nonzero_colored: bool,
    pub sources: Vec<WhiteNoiseSource>,
    /// Fraction of channel power carried by the projected NOII source.
    pub c_igid_squared: Option<f64>,
}

impl WhiteNoiseSample {
    pub(crate) fn from_density(
        desc: &Model,
        scatter: &ScatterMap,
        jr: &[f64],
        density: &[f64],
        flicker_params: Option<(&[f64], &[f64])>,
    ) -> Result<Self> {
        let mut sample = Self::default();
        let mut direct = 0.;
        let mut correlated = None;
        for src in &desc.noise {
            let power = density[src.index];
            let mut rows = Vec::new();
            let mut add = |node: u32, gain: f64| -> Result<()> {
                if node != GROUND {
                    let row = scatter.external_node(node as usize)?;
                    if row != GROUND {
                        if let Some((_, prev)) = rows.iter_mut().find(|(r, _)| *r == row) {
                            *prev += gain;
                        } else {
                            rows.push((row, gain));
                        }
                    }
                }
                Ok(())
            };
            match src.transfer {
                NoiseTransfer::Flicker => {
                    let zero_law = flicker_params
                        .is_some_and(|(p, e)| p[src.index] == 0. && e[src.index].is_finite());
                    sample.has_nonzero_colored |= power != 0. || !zero_law;
                    continue;
                }
                NoiseTransfer::Colored => {
                    sample.has_nonzero_colored = true;
                    continue;
                }
                NoiseTransfer::PspNoii => {
                    let gain = project_noii(desc, jr, src.nodes.node_1, add)?;
                    correlated = Some(gain * gain * power);
                }
                NoiseTransfer::Kcl => {
                    if src.name == "idid" {
                        direct += power;
                    }
                    add(src.nodes.node_1, 1.)?;
                    add(src.nodes.node_2, -1.)?;
                }
                NoiseTransfer::UnsupportedFlow => {
                    return Err(crate::OsdiError::UnsupportedFeature(format!(
                        "{} white noise source {} drives a flow equation",
                        desc.name, src.name
                    )));
                }
            }
            rows.retain(|(_, gain)| *gain != 0.);
            sample.sources.push(WhiteNoiseSource {
                name: src.name.clone(),
                descriptor_index: src.index,
                density: power,
                rows,
            });
        }
        sample.c_igid_squared = correlated.map(|p| {
            if p + direct > 0. {
                p / (p + direct)
            } else {
                0.
            }
        });
        Ok(sample)
    }
}

// Eliminate the algebraic flow(NOII) equation. NOI, DI and SI receive the
// same realization, retaining gate displacement current through the Q stamp.
// Return the intrinsic drain gain before ground and terminal collapsing.
fn project_noii(
    desc: &Model,
    jr: &[f64],
    flow: u32,
    mut add: impl FnMut(u32, f64) -> Result<()>,
) -> Result<f64> {
    let column = desc
        .jac
        .iter()
        .zip(jr)
        .filter(|(j, _)| j.nodes.node_2 == flow);
    let diag: f64 = column
        .clone()
        .filter(|(j, _)| j.nodes.node_1 == flow)
        .map(|(_, g)| *g)
        .sum();
    if diag == 0. || !diag.is_finite() {
        return Err(invalid("singular PSP103 NOII equation"));
    }
    let mut drain_gain = 0.;
    for (j, g) in column.filter(|(j, _)| j.nodes.node_1 != flow) {
        let gain = -g / diag;
        if !gain.is_finite() {
            return Err(invalid("invalid NOII transfer"));
        }
        let row = j.nodes.node_1;
        if desc.nodes[row as usize] == "DI" {
            drain_gain += gain;
        }
        add(row, gain)?;
    }
    Ok(drain_gain)
}
