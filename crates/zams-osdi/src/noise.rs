//! One-sided OSDI spectra at a frozen bias.
use crate::abi::{
    GROUND, NOISE_TYPE_FLICKER, NOISE_TYPE_TABLE, NOISE_TYPE_WHITE, OsdiDescriptor04Prefix,
    OsdiNodePair,
};
use crate::library::{Model, array, invalid};
use crate::{OsdiError, Result, ScatterMap, SlotClass};

pub(crate) fn validate_frequency_grid(grid: &[f64]) -> Result<()> {
    if grid.is_empty() {
        return Err(OsdiError::EmptyNoiseGrid);
    }
    for (index, &hz) in grid.iter().enumerate() {
        if !hz.is_finite() || hz <= 0. {
            return Err(OsdiError::InvalidNoiseFrequency { index, hz });
        }
        if index > 0 && hz <= grid[index - 1] {
            return Err(OsdiError::NonIncreasingNoiseFrequency {
                index,
                previous_hz: grid[index - 1],
                hz,
            });
        }
    }
    Ok(())
}

/// One independent process on the intrinsic drain and gate branches.
/// The gate amplitude is in quadrature and rolls off towards DC.
#[derive(Clone, Copy, Debug)]
pub struct DrainGate {
    pub drain: u32,
    pub gate: u32,
    pub source: u32,
    pub drain_amplitude: f64,
    pub gate_amplitude: f64,
    pub tau: f64,
}

/// Immutable spectra of one native instance on a caller-supplied frequency grid.
/// Source indices follow descriptor order, including colored and internal flow sources.
#[derive(Debug)]
pub struct NoiseTape<'grid> {
    /// Additional coherent drive, excluded from the scalar densities.
    pub drain_gate: Option<DrainGate>,
    /// Native model 1/f term excluded by ngspice RF noise accounting.
    pub model_flicker: Option<usize>,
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
    /// A model with no sources has an empty slice at every valid index.
    pub fn densities(&self, index: usize) -> Option<&[f64]> {
        self.grid.get(index)?;
        let width = self.sources.len();
        Some(&self.densities[index * width..(index + 1) * width])
    }
}

pub(crate) enum NoiseTransfer {
    Flicker,
    Colored,
    Unknown,
    Kcl,
    PspNoii,
    UnsupportedFlow,
}

pub(crate) struct NoiseEntry {
    pub index: usize,
    pub name: String,
    pub nodes: OsdiNodePair,
    pub(crate) transfer: NoiseTransfer,
}

/// Spectral support declared by an OSDI descriptor, independent of bias.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NoiseCapability {
    Unknown,
    WhiteOnly,
    Colored,
}

impl Model {
    pub(crate) fn require_noise_power(&self) -> Result<()> {
        if self.missing_noise_power {
            return Err(OsdiError::UnsupportedFeature(format!(
                "{}: OSDI contains a noise transfer without source power. Rebuild the Verilog-A source with zams pdk compile",
                self.name
            )));
        }
        Ok(())
    }

    pub(crate) fn noise_capability(&self) -> NoiseCapability {
        if self.missing_noise_power || (!self.noise_sources.is_empty() && !self.typed_noise) {
            NoiseCapability::Unknown
        } else if self.noise.iter().any(|entry| {
            matches!(
                entry.transfer,
                NoiseTransfer::Flicker | NoiseTransfer::Colored | NoiseTransfer::Unknown
            )
        }) {
            NoiseCapability::Colored
        } else {
            NoiseCapability::WhiteOnly
        }
    }

    pub(crate) unsafe fn read_noise(&mut self, d: &OsdiDescriptor04Prefix) -> Result<()> {
        self.load_noise04 = d.base.load_noise;
        self.typed_noise = !d.noise_source_type.is_null();
        if self.noise_sources.is_empty() || !self.typed_noise {
            return Ok(());
        }
        let count = d.base.num_noise_src;
        // SAFETY: The descriptor owns count initialized type tags. array checks alignment and
        // representable byte length.
        let types = unsafe { array(d.noise_source_type, count, "noise types")? };
        self.load_noise_params = d
            .load_noise_params
            .filter(|_| types.contains(&NOISE_TYPE_FLICKER));
        for (index, ((label, nodes), &ty)) in self.noise_sources.iter().zip(types).enumerate() {
            let nodes = *nodes;
            let transfer = match ty {
                NOISE_TYPE_WHITE => self.white_transfer(label, nodes),
                NOISE_TYPE_FLICKER => NoiseTransfer::Flicker,
                // A zero at the sampled frequency cannot rule out power elsewhere.
                NOISE_TYPE_TABLE => NoiseTransfer::Colored,
                // Unknown laws have no white-noise guarantee either.
                _ => NoiseTransfer::Unknown,
            };
            if matches!(transfer, NoiseTransfer::PspNoii)
                && let Some(noi) = self.nodes.iter().position(|name| name == "NOI")
                && self.node_class[noi] == SlotClass::Internal
            {
                self.psp_noise_branch = Some((noi, nodes.node_1 as usize));
            }
            self.noise.push(NoiseEntry {
                index,
                name: label.clone(),
                nodes,
                transfer,
            });
        }
        Ok(())
    }

    pub(crate) fn kcl(&self, s: &NoiseEntry) -> bool {
        matches!(self.white_transfer(&s.name, s.nodes), NoiseTransfer::Kcl)
    }

    fn white_transfer(&self, label: &str, nodes: OsdiNodePair) -> NoiseTransfer {
        // The NQS descriptor exposes the same white NOII flow as QS.
        // Only that grounded flow has a known transient projection.
        if label == "igig"
            && (self.name.starts_with("PSP103") || self.name == "PSPNQS103VA")
            && nodes.node_2 == GROUND
            && self.node_class.get(nodes.node_1 as usize) == Some(&SlotClass::Flow)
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
        }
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

/// Independent one-sided current spectra at the intrinsic BSIM4 channel.
/// The thermal contribution is already included in the white sources.
#[derive(Clone, Copy, Debug)]
pub struct Bsim4ChannelNoise {
    /// Circuit rows after node collapse. Either can be [GROUND].
    pub drain: u32,
    pub source: u32,
    /// Channel thermal PSD in A²/Hz, excluding access and bulk resistances.
    pub thermal: f64,
    /// Flicker PSD in A²/Hz at 1 Hz. At f Hz divide by f^exponent.
    pub flicker: f64,
    pub exponent: f64,
}

#[derive(Debug, Default)]
pub struct WhiteNoiseSample {
    /// A non-white source lacks proof of zero power at all frequencies at this bias.
    pub has_nonzero_colored: bool,
    pub drain_gate: Option<DrainGate>,
    pub sources: Vec<WhiteNoiseSource>,
    pub tables: Vec<(u32, u32, Vec<f64>)>,
    /// Typed KCL flicker descriptors, in declaration order. Entries
    /// contain external positive and negative rows, 1 Hz power and exponent.
    pub power_laws: Vec<(u32, u32, f64, f64)>,
    /// Both BSIM4 channel laws from this same frozen operating point.
    pub bsim4_channel: Option<Bsim4ChannelNoise>,
    /// Fraction of channel power carried by the projected NOII source.
    pub c_igid_squared: Option<f64>,
}

impl WhiteNoiseSample {
    pub(crate) fn from_density(
        desc: &Model,
        scatter: &ScatterMap,
        jr: Option<&[f64]>,
        density: &[f64],
        generic: bool,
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
            let transfer = match (&src.transfer, jr) {
                (NoiseTransfer::PspNoii | NoiseTransfer::UnsupportedFlow, None) => {
                    &NoiseTransfer::Kcl
                }
                (kind, _) => kind,
            };
            match transfer {
                NoiseTransfer::Flicker => {
                    if generic && desc.load_noise_params.is_some() && desc.kcl(src) {
                        let (p, e) =
                            flicker_params.ok_or_else(|| invalid("missing OSDI 1/f parameters"))?;
                        let (p, e) = (p[src.index].abs(), e[src.index]);
                        if !p.is_finite()
                            || !(0.0..2.0).contains(&e)
                            || (p - power).abs() > 1e-12 * p.max(power)
                        {
                            return Err(OsdiError::NoiseDensity(format!(
                                "OSDI noise source {} has invalid 1/f power {p} or exponent {e} (requires 0 <= exponent < 2 and power matching the 1 Hz PSD {power})",
                                src.index
                            )));
                        }
                        let row = |i| {
                            if i == GROUND {
                                Ok(GROUND)
                            } else {
                                scatter.external_node(i as usize)
                            }
                        };
                        sample.power_laws.push((
                            row(src.nodes.node_1)?,
                            row(src.nodes.node_2)?,
                            p,
                            e,
                        ));
                    }
                    let zero_law = flicker_params
                        .is_some_and(|(p, e)| p[src.index] == 0. && e[src.index].is_finite());
                    sample.has_nonzero_colored |= power != 0. || !zero_law;
                    continue;
                }
                NoiseTransfer::Colored | NoiseTransfer::Unknown => {
                    sample.has_nonzero_colored = true;
                    continue;
                }
                NoiseTransfer::PspNoii => {
                    let gain = project_noii(desc, jr.unwrap(), src.nodes.node_1, add)?;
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AbiVersion, OsdiArena, OsdiLibrary, mock};
    use std::sync::Arc;

    fn v5_resistor(flags: &[&str]) -> (Arc<OsdiLibrary>, OsdiArena) {
        let dir = mock::build_dir();
        mock::compile(&dir, "mock_compat.c", "noise", flags, true);
        // SAFETY: the audited resistor fixture uses only scalar state and
        // descriptor-declared pointers, with the 0.5 callback layout.
        let lib = unsafe { OsdiLibrary::load(dir.join("noise.osdi")) }.unwrap();
        assert_eq!(lib.version(), AbiVersion::V0_5);
        let arena = lib
            .instance("resistor")
            .unwrap()
            .setup(300., &[0, GROUND], 1)
            .unwrap();
        (lib, arena)
    }

    #[test]
    fn silent_descriptor_has_empty_rows_but_still_requires_a_grid() {
        let (lib, mut arena) = v5_resistor(&["-DNO_NOISE"]);
        assert!(lib.models[0].noise.is_empty());
        assert_eq!(arena.noise_source_count(), 0);
        assert_eq!(arena.noise_capability(), NoiseCapability::WhiteOnly);
        let sample = arena.white_noise(&[1.], 0.).unwrap();
        assert!(sample.sources.is_empty() && !sample.has_nonzero_colored);
        assert_eq!(
            arena.noise_tape(&[1.], &[]).unwrap_err(),
            OsdiError::EmptyNoiseGrid
        );
        let tape = arena.noise_tape(&[1.], &[1., 10.]).unwrap();
        assert!(tape.sources().is_empty());
        assert_eq!(tape.frequencies(), [1., 10.]);
        assert_eq!(tape.densities(0), Some(&[][..]));
        assert_eq!(tape.densities(1), Some(&[][..]));
        assert_eq!(tape.densities(2), None);
    }

    #[test]
    fn invalid_frequencies_report_the_first_bad_point() {
        for hz in [0., -0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                validate_frequency_grid(&[1., hz, 0.]),
                Err(OsdiError::InvalidNoiseFrequency { index: 1, hz: bad })
                    if bad.to_bits() == hz.to_bits()
            ));
        }
        for hz in [2., 1.] {
            assert_eq!(
                validate_frequency_grid(&[1., 2., hz]),
                Err(OsdiError::NonIncreasingNoiseFrequency {
                    index: 2,
                    previous_hz: 2.,
                    hz,
                })
            );
        }
        validate_frequency_grid(&[f64::from_bits(1)]).unwrap();
        validate_frequency_grid(&[1., 1. + f64::EPSILON, f64::MAX]).unwrap();
    }

    #[test]
    fn clocked_gate_normalization_preserves_same_named_kcl_source() -> Result<()> {
        let dir = mock::build_dir();
        mock::compile(
            &dir,
            "mock_gate_pole.c",
            "gate",
            &["-DDUPLICATE_IGIG"],
            true,
        );
        // SAFETY: The audited gate fixture declares both white source slots.
        let lib = unsafe { OsdiLibrary::load(dir.join("gate.osdi")) }?;
        let mut arena = lib.instance("PSP103_mock")?.setup(300., &[7, 3], 8)?;
        arena.enable_clocked_gate_noise();
        let sample = arena.clocked_noise(&[0.; 4], 0., 1., 1e9)?;
        let [gate, kcl] = sample.sources.as_slice() else {
            panic!("expected two independent sources");
        };
        assert_eq!((gate.descriptor_index, kcl.descriptor_index), (0, 1));
        assert_eq!(gate.rows, [(8, 1.)]);
        assert!((gate.density / 1.6e-20 - 1.).abs() < 1e-14);
        assert_eq!(kcl.rows, [(7, 1.), (3, -1.)]);
        assert_eq!(kcl.density, 3e-20);
        Ok(())
    }

    #[test]
    fn v5_table_stays_colored_even_with_zero_flicker_parameters() {
        let (lib, mut arena) = v5_resistor(&["-DTABLE_NOISE", "-DZERO_COLORED_PSD"]);
        let model = &lib.models[0];
        assert!(matches!(model.noise[1].transfer, NoiseTransfer::Colored));
        assert!(model.load_noise_params.is_none());
        assert_eq!(arena.noise_capability(), NoiseCapability::Colored);
        assert!(matches!(
            arena.require_white_noise_declarations(),
            Err(OsdiError::UnsupportedFeature(_))
        ));
        for sample in [
            arena.white_noise(&[1.], 0.),
            arena.periodic_noise(&[1.], 0.),
        ] {
            let sample = sample.unwrap();
            assert!(sample.has_nonzero_colored);
            let indices: Vec<_> = sample.sources.iter().map(|s| s.descriptor_index).collect();
            assert_eq!(indices, [0, 2, 3, 4]);
        }
        let tape = arena.noise_tape(&[1.], &[1., 10.]).unwrap();
        assert_eq!(tape.sources()[1], ("igs".to_owned(), 0, GROUND));
        assert_eq!(tape.densities(0).unwrap()[1], 0.);
    }
}
