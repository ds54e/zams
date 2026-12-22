//! Load Touchstone data as single-ended power-wave passive macromodels.
mod mixed;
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
        let magnitude = match self {
            Self::Ri => return (z.re, z.im),
            Self::Ma => z.abs(),
            // Touchstone fields are numeric. -8000 dB decodes to exactly zero.
            Self::Db if z == Z::default() => -8000.,
            Self::Db => 20. * z.abs().log10(),
        };
        (magnitude, z.im.atan2(z.re).to_degrees())
    }

    fn decode(self, a: f64, b: f64) -> Result<Z> {
        let magnitude = match self {
            Self::Ri => return Ok(Z::new(a, b)),
            // Rounding the largest finite magnitude to dB and back can
            // put the exponent just above the overflow threshold.
            Self::Db if a == 20. * f64::MAX.log10() => f64::MAX,
            Self::Db => 10f64.powf(a / 20.),
            Self::Ma if a >= 0. => a,
            Self::Ma => return Err("negative Touchstone magnitude".into()),
        };
        // Avoid turning purely real or imaginary samples into small spurious
        // cross-components. Preserve atan2's sign at zero and +/-180 degrees.
        let degrees = b % 360.;
        let (sin, cos) = match degrees.abs() {
            0. => (degrees, 1.),
            90. => (degrees.signum(), 0.),
            180. => (0f64.copysign(degrees), -1.),
            270. => (-degrees.signum(), 0.),
            _ => degrees.to_radians().sin_cos(),
        };
        Ok(Z::new(cos * magnitude, sin * magnitude))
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

const PASSIVITY_TOL: f64 = 5e-4;

#[derive(Debug)]
pub(super) struct NonPassive {
    pub origin: SourceLine,
    pub path: PathBuf,
    pub frequency_hz: f64,
    pub sigma_max: f64,
}
impl std::fmt::Display for NonPassive {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            out,
            r#"{}: {}: NPORT_NON_PASSIVE: nport passivity violation: {{"code":"nport_passivity","frequency_hz":{},"sigma_max":{},"limit":1,"tolerance":{PASSIVITY_TOL}}}"#,
            self.origin,
            self.path.display(),
            self.frequency_hz,
            self.sigma_max
        )
    }
}
impl std::error::Error for NonPassive {}

#[derive(Clone)]
struct Network {
    references: Vec<f64>,
    model: Arc<PassiveModel>,
}

// The extension supplies the port count in v1. Hash the decoded source within
// that namespace, so aliases share a fit and same-path edits invalidate it.
#[derive(Default)]
pub(super) struct Cache(Mutex<HashMap<(usize, Arc<String>), Network>>);

pub(super) struct Bound {
    name: String,
    pins: Vec<String>,
    network: Network,
    origin: SourceLine,
}

impl Cache {
    pub fn bind(
        &self,
        instance: Instance,
        inputs: &mut BTreeSet<PathBuf>,
        sources: Option<&crate::cards::CampaignSources>,
    ) -> Result<Bound> {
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
        let mut network = self.load(&instance, &canonical, sources).map_err(|e| {
            if e.is::<NonPassive>() {
                e
            } else {
                format!("{}: {}: {e}", instance.origin, path.display()).into()
            }
        })?;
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

    fn load(
        &self,
        instance: &Instance,
        canonical: &Path,
        sources: Option<&crate::cards::CampaignSources>,
    ) -> Result<Network> {
        let path = &instance.file;
        let terminals = instance.pins.len();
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
        let text = match sources {
            Some(sources) => sources.load(canonical)?.0,
            None => Arc::new(crate::source_text::SourceText::load(canonical)?.text()?),
        };
        let mut entries = self.0.lock().unwrap();
        let network = match entries.entry((n, text)) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                let mut data = parse::read(&entry.key().1, n)?;
                let network = Network {
                    model: Arc::new(data.fit(instance)?),
                    references: data.references,
                };
                entry.insert(network)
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

#[derive(Clone, Copy, PartialEq)]
enum Version {
    Legacy,
    V20,
    V21,
}

struct Samples<'a> {
    // Borrow the input for comments. Loading a model need not copy or
    // allocate a separate index of potentially many inline comments.
    source: &'a str,
    version: Version,
    hz: Vec<f64>,
    scattering: Vec<Z>,
    references: Vec<f64>,
}

// Canonical network-only serialization. Preserve the file version, but use
// physical ports, full RI matrices and Hz so a second read is bit-exact even
// after unit scaling, polar decoding, Y/Z conversion or a change of basis.
// Information and noise records are not part of the fitted samples.
impl std::fmt::Display for Samples<'_> {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // Reflowing matrix rows changes line boundaries. Keep all comments
        // in order on dedicated lines, including embedded '!' characters.
        for line in self.source.split(['\r', '\n']) {
            if let Some((_, comment)) = line.split_once('!') {
                writeln!(out, "!{comment}")?;
            }
        }
        let n = self.references.len();
        let legacy = self.version == Version::Legacy;
        let mut references = self.references.as_slice();
        if legacy {
            write!(out, "# HZ S RI R")?;
            if references.windows(2).all(|p| p[0] == p[1]) {
                references = &references[..1];
            }
        } else {
            let version = if self.version == Version::V20 {
                "2.0"
            } else {
                "2.1"
            };
            writeln!(out, "[Version] {version}\n# HZ S RI\n[Number of Ports] {n}")?;
            if n == 2 {
                writeln!(out, "[Two-Port Data Order] 12_21")?;
            }
            writeln!(out, "[Number of Frequencies] {}", self.hz.len())?;
            write!(out, "[Reference]")?;
        }
        for r in references {
            write!(out, " {r}")?;
        }
        writeln!(out)?;
        if !legacy {
            writeln!(out, "[Matrix Format] Full\n[Network Data]")?;
        }
        for (hz, matrix) in self.hz.iter().zip(self.scattering.chunks_exact(n * n)) {
            write!(out, "{hz:e}")?;
            if n == 2 {
                let order = if legacy { [0, 2, 1, 3] } else { [0, 1, 2, 3] };
                for k in order {
                    let z = matrix[k];
                    write!(out, " {:e} {:e}", z.re, z.im)?;
                }
                writeln!(out)?;
                continue;
            }
            for row in matrix.chunks_exact(n) {
                for chunk in row.chunks(4) {
                    for z in chunk {
                        write!(out, " {:e} {:e}", z.re, z.im)?;
                    }
                    writeln!(out)?;
                }
            }
        }
        if !legacy {
            writeln!(out, "[End]")?;
        }
        Ok(())
    }
}

impl Samples<'_> {
    // Validate the decoded power waves before DC extrapolation, rational
    // fitting or enforcement can hide the offending measurement. Decimal
    // rounding can push lossless samples above unity. PassiveModel enforces
    // passivity on the resulting fit, including single-sample models.
    fn check_samples(&self, instance: &Instance) -> Result<()> {
        const DC_TOL: f64 = 0.02; // Match the passive fitter's absolute DC tolerance.
        let n = self.references.len();
        for (&hz, matrix) in self.hz.iter().zip(self.scattering.chunks_exact(n * n)) {
            let sigma = zams_solve::passive::scattering_sigma_max(n, matrix)?;
            if sigma > 1. + PASSIVITY_TOL {
                return Err(NonPassive {
                    origin: instance.origin.clone(),
                    path: instance.file.clone(),
                    frequency_hz: hz,
                    sigma_max: sigma,
                }
                .into());
            }
            // A real impulse response has conjugate symmetry, hence real DC.
            if hz == 0. {
                if let Some((i, z)) = matrix.iter().enumerate().find(|(_, z)| z.im.abs() > DC_TOL) {
                    return Err(format!(
                        r#"nport causal fit requires real DC: {{"code":"nport_complex_dc","frequency_hz":0,"output_port":{},"input_port":{},"imag":{}}}"#,
                        i / n + 1, i % n + 1, z.im
                    ).into());
                }
            }
        }
        Ok(())
    }

    fn fit(&mut self, instance: &Instance) -> Result<PassiveModel> {
        self.check_samples(instance)?;
        let n = self.references.len();
        // Remove tolerated DC roundoff before it can bias the delay estimate.
        if self.hz[0] == 0. {
            for z in &mut self.scattering[..n * n] {
                z.im = 0.;
            }
        }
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
            return Ok(PassiveModel::from_modes(
                zero,
                self.scattering.iter().map(|s| s.re).collect(),
                vec![],
            )?);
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
            // A finite band alone cannot establish noncausality. Report the
            // residual of the best causal passive realization we could fit.
            let db = 10. * least.log10();
            return Err(format!(
                r#"causal passive fit relative RMS {db:.2} dB exceeds -60 dB: {{"code":"nport_fit_residual","relative_rms_db":{db},"limit_db":-60}}"#
            ).into());
        }
        Err(last_error.map_or_else(|| "no finite passive fit".into(), |e| e.to_string().into()))
    }
}

#[cfg(test)]
mod tests;
