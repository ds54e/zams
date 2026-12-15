//! Load single-ended Touchstone data as power-wave passive macromodels.
mod parse;

use crate::Result;
use std::{
    collections::{hash_map::Entry, BTreeSet, HashMap},
    path::{Path, PathBuf},
    sync::{Arc, Mutex},
};
use zams_solve::{passive::PassiveModel, CircuitBuilder, Complex64 as Z, SourceLine};

#[derive(Clone, Copy)]
pub(crate) enum Encoding {
    Ri,
    Ma,
    Db,
}
impl Encoding {
    pub(crate) fn parse(s: &str) -> Result<Self> {
        match s.to_ascii_uppercase().as_str() {
            "RI" => Ok(Self::Ri),
            "MA" => Ok(Self::Ma),
            "DB" => Ok(Self::Db),
            _ => Err("expected Touchstone format RI, MA or DB".into()),
        }
    }
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Ri => "RI",
            Self::Ma => "MA",
            Self::Db => "DB",
        }
    }
    pub(crate) fn pair(self, z: Z) -> (f64, f64) {
        let phase = z.im.atan2(z.re).to_degrees();
        match self {
            Self::Ri => (z.re, z.im),
            Self::Ma => (z.abs(), phase),
            // v1 fields are numeric. -8000 dB decodes to exactly zero in f64.
            Self::Db => (
                if z == Z::default() {
                    -8000.
                } else {
                    20. * z.abs().log10()
                },
                phase,
            ),
        }
    }
}

pub(super) struct Instance {
    pub name: String,
    pub pins: Vec<String>,
    pub multiplier: f64,
    pub file: PathBuf,
    pub origin: SourceLine,
}

pub(super) struct SpiceArgs<'a> {
    pub pins: Vec<String>,
    pub file: &'a str,
    pub multiplier: Option<&'a str>,
}

pub(super) fn spice_args(args: &str) -> Result<SpiceArgs<'_>> {
    let fields = crate::front::comma_fields(args)?;
    let first = fields
        .windows(2)
        .position(|w| w[1] == "=")
        .unwrap_or(fields.len());
    let (head, params) = fields.split_at(first);
    let Some((kind, pins)) = head
        .split_last()
        .filter(|(k, _)| k.eq_ignore_ascii_case("nport"))
    else {
        return Err("expected terminal pairs followed by nport file=\"path.sNp\" [m=value]".into());
    };
    let pins: Vec<_> = pins
        .iter()
        .copied()
        .flat_map(crate::front::terminal_fields)
        .map(str::to_ascii_lowercase)
        .collect();
    if pins.is_empty() || !pins.len().is_multiple_of(2) {
        return Err(format!(
            "{kind} requires terminal pairs, got {} terminals",
            pins.len()
        )
        .into());
    }
    let (mut file, mut multiplier) = (None, None);
    crate::front::visit_assignments(params, |key, values| {
        let [value] = values else {
            return Err(format!("expected nport {key}=value").into());
        };
        if *value == "=" {
            return Err(format!("missing nport {key} value").into());
        }
        let slot = match key.to_ascii_lowercase().as_str() {
            "file" => &mut file,
            "m" => &mut multiplier,
            _ => return Err(format!("unsupported nport parameter {key}").into()),
        };
        if slot.replace(*value).is_some() {
            return Err(format!("duplicate nport parameter {key}").into());
        }
        Ok(())
    })
    .map_err(|e| format!("nport: {e}"))?;
    Ok(SpiceArgs {
        pins,
        file: file.ok_or("missing nport file")?,
        multiplier,
    })
}

pub(super) fn filename(token: &str, origin: &SourceLine) -> Result<PathBuf> {
    let name = token.trim_matches(['"', '\'']);
    if name.is_empty() {
        return Err("empty nport file name".into());
    }
    Ok(origin.file.parent().unwrap_or(Path::new(".")).join(name))
}

#[derive(Clone)]
struct Network {
    references: Vec<f64>,
    model: Arc<PassiveModel>,
}

// The extension supplies the port count in v1. Hash the exact bytes within
// that namespace, so aliases share a fit and same-path edits invalidate it.
#[derive(Default)]
pub(super) struct Cache(Mutex<HashMap<(usize, Vec<u8>), Network>>);

pub(super) struct Bound {
    name: String,
    pins: Vec<String>,
    network: Network,
    origin: SourceLine,
}

impl Cache {
    pub fn bind(&self, instance: Instance, inputs: &mut BTreeSet<PathBuf>) -> Result<Bound> {
        if !instance.multiplier.is_finite() || instance.multiplier <= 0. {
            return Err(format!(
                "{}: {}: nport multiplier m must be finite and positive",
                instance.origin, instance.name
            )
            .into());
        }
        let path = &instance.file;
        let canonical = path
            .canonicalize()
            .map_err(|e| format!("{}: {}: {e}", instance.origin, path.display()))?;
        let mut network = self
            .load(path, &canonical, instance.pins.len())
            .map_err(|e| format!("{}: {}: {e}", instance.origin, path.display()))?;
        // Parallel copies multiply the entire admittance matrix. Dividing
        // all reference impedances by M achieves this with the same S matrix.
        // Only this instance's references change, leaving the fit shared.
        for (i, r) in network.references.iter_mut().enumerate() {
            *r /= instance.multiplier;
            if !r.is_finite() || *r <= 0. || !r.recip().is_finite() {
                return Err(format!(
                    "{}: {}: invalid scaled nport impedance at port {} (m={})",
                    instance.origin,
                    instance.name,
                    i + 1,
                    instance.multiplier
                )
                .into());
            }
        }
        inputs.insert(canonical);
        Ok(Bound {
            name: instance.name,
            pins: instance.pins,
            network,
            origin: instance.origin,
        })
    }

    fn load(&self, path: &Path, canonical: &Path, terminals: usize) -> Result<Network> {
        let ext = path
            .extension()
            .unwrap_or_default()
            .to_string_lossy()
            .to_ascii_lowercase();
        let n = (1..=16)
            .find(|n| ext == format!("s{n}p"))
            .ok_or("expected .s1p through .s16p")?;
        if terminals != 2 * n {
            return Err(format!("expected {n} terminal pairs, got {} terminals", terminals).into());
        }
        let bytes = std::fs::read(canonical)?;
        let mut entries = self.0.lock().unwrap();
        let network = match entries.entry((n, bytes)) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                let data = parse::read(std::str::from_utf8(&entry.key().1)?, n)?;
                entry.insert(Network {
                    model: Arc::new(data.fit()?),
                    references: data.references,
                })
            }
        };
        Ok(network.clone())
    }
}

impl Bound {
    pub fn stamp(
        &self,
        builder: &mut CircuitBuilder,
        channels: Option<&mut Vec<crate::rf::NoiseChannel>>,
    ) -> Result<()> {
        let ports = self
            .pins
            .as_chunks::<2>()
            .0
            .iter()
            .zip(&self.network.references)
            .map(|([p, n], &r)| (builder.node(p), builder.node(n), r))
            .collect::<Vec<_>>();
        crate::rf::stamp_channel(
            builder,
            ports,
            self.network.model.clone(),
            &self.name,
            channels,
        )
        .map_err(|e| format!("{}: {e}", self.origin))?;
        Ok(())
    }
}

struct Samples {
    hz: Vec<f64>,
    scattering: Vec<Z>,
    references: Vec<f64>,
}

impl Samples {
    fn fit(&self) -> Result<PassiveModel> {
        let n = self.references.len();
        let zero = vec![0.; n];
        let peak = self.scattering.iter().map(|s| s.abs()).fold(0., f64::max);
        if peak == 0. {
            return Ok(PassiveModel::from_modes(zero, vec![0.; n * n], vec![])?);
        }
        if self.hz.len() == 1 {
            if self.scattering.iter().any(|s| s.im.abs() > 1e-14 * peak) {
                return Err(
                    "a complex response needs multiple frequencies for a causal fit".into(),
                );
            }
            let model = PassiveModel::from_modes(
                zero,
                self.scattering.iter().map(|s| s.re).collect(),
                vec![],
            )?;
            if 1. - model.passivity_scale() > 1e-3 {
                return Err("sample exceeds passive gain at the requested fit tolerance".into());
            }
            return Ok(model);
        }

        // Start with a pure delay and increase the common-pole order only
        // when needed. A finite-band pole can mimic delay, so also try an
        // undelayed core before increasing the order.
        let energy = self
            .scattering
            .iter()
            .map(|s| (s.abs() / peak).powi(2))
            .sum::<f64>();
        let mut least = f64::INFINITY;
        let mut last_error = None;
        for order in [0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32] {
            if order > 2 * (self.hz.len() - 1) {
                break;
            }
            for delays in [None, Some(zero.as_slice())] {
                match PassiveModel::fit(n, &self.hz, &self.scattering, order, delays) {
                    Ok(model) => {
                        let residual = self
                            .hz
                            .iter()
                            .flat_map(|&f| model.scattering(f))
                            .zip(&self.scattering)
                            .map(|(a, &b)| ((a - b).abs() / peak).powi(2))
                            .sum::<f64>()
                            / energy;
                        if residual <= 1e-6 {
                            return Ok(model);
                        }
                        least = least.min(residual);
                    }
                    Err(e) => last_error = Some(e),
                }
            }
        }
        if least.is_finite() {
            return Err(format!(
                "passive fit relative RMS {:.2} dB exceeds -60 dB",
                10. * least.log10()
            )
            .into());
        }
        Err(last_error.map_or_else(|| "no finite passive fit".into(), |e| e.to_string().into()))
    }
}

#[cfg(test)]
mod tests;
