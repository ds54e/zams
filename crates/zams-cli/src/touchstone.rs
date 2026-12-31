//! Load Touchstone data as single-ended power-wave passive macromodels.
mod mixed;
mod parse;

/// Decode the measured samples without fitting or clipping the nport model.
pub(crate) fn passivity_network(
    text: &str,
    ports: Option<usize>,
) -> Result<zams_solve::wide_touchstone::Touchstone> {
    use zams_solve::wide_touchstone::{parse_touchstone, Sample, Touchstone};
    let text = crate::strip_bom(text);
    // Keep the wide reader's conversion and size limits for explicit files.
    // The nport decoder also understands option defaults, information and
    // noise sections. It validates those records before discarding them.
    let data = match parse_touchstone(text, ports) {
        Ok(network) => return Ok(network),
        Err(strict) => parse::read_network(text, ports).map_err(|_| strict)?,
    };
    let n = data.references.len();
    let samples = data
        .hz
        .into_iter()
        .zip(data.scattering.chunks_exact(n * n))
        .map(|(freq_hz, s)| Sample {
            freq_hz,
            s: s.to_vec(),
        })
        .collect();
    Ok(Touchstone::from_samples(data.references, samples)?)
}

#[cfg(test)]
pub(super) fn check_network(text: &str, ports: usize) -> Result<()> {
    parse::read(text, ports).map(|_| ())
}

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
        // A finite dB field can still overflow on conversion to linear units.
        // Reject it before axis multiplication or a Y/Z matrix solve.
        if !magnitude.is_finite() {
            return Err("non-finite Touchstone magnitude".into());
        }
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

#[derive(PartialEq)]
pub(super) struct Instance {
    pub clip: bool,
    pub name: String,
    pub pins: Vec<String>,
    pub multiplier: f64,
    pub file: PathBuf,
    pub origin: SourceLine,
}

pub(super) struct SpiceArgs<'a> {
    pub clip: bool,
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
    let (mut file, mut multiplier, mut policy) = (None, None, None);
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
            "passivity" => &mut policy,
            _ => return Err(format!("unsupported nport parameter {key}").into()),
        };
        if slot.replace(*value).is_some() {
            return Err(format!("duplicate nport parameter {key}").into());
        }
        Ok(())
    })
    .map_err(|e| format!("nport: {e}"))?;
    Ok(SpiceArgs {
        clip: clip_policy(policy)?,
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

const MAX_TOUCHSTONE_BYTES: u64 = 256 * 1024 * 1024;
const PASSIVITY_TOL: f64 = 5e-4;

/// Every network the Touchstone reader accepts also fits the causal passive
/// macromodel, so one limit covers both.
pub(super) const TOUCHSTONE_PORTS: usize = zams_solve::passive::touchstone64::MAX_PORTS;
const _: () = assert!(TOUCHSTONE_PORTS == zams_solve::passive::MAX_PORTS);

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
    lumped: bool,
    references: Vec<f64>,
    model: Arc<PassiveModel>,
}

// The extension supplies the port count in v1. Hash the decoded source within
// that namespace, so aliases share a fit and same-path edits invalidate it.
type FitKey = (usize, Arc<String>, bool, bool);
#[derive(Default)]
pub(super) struct Cache(Mutex<HashMap<FitKey, Network>>);

pub(super) struct Bound {
    name: String,
    file: PathBuf,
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
        lumped: bool,
    ) -> Result<Bound> {
        if !instance.multiplier.is_finite() || instance.multiplier <= 0. {
            return Err(format!(
                "{}: {}: nport multiplier m must be finite and positive",
                instance.origin, instance.name
            )
            .into());
        }
        let path = &instance.file;
        let canonical = crate::source_text::canonicalize_input(path)
            .map_err(|e| format!("{}: {}: {e}", instance.origin, path.display()))?;
        crate::machine::protect_reports(|output| output == canonical)?;
        let mut network = self
            .load(&instance, &canonical, sources, lumped)
            .map_err(|e| {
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
            file: instance.file,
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
        lumped: bool,
    ) -> Result<Network> {
        let path = &instance.file;
        let terminals = instance.pins.len();
        let ext = path
            .extension()
            .unwrap_or_default()
            .to_string_lossy()
            .to_ascii_lowercase();
        let n = (1..=TOUCHSTONE_PORTS)
            .find(|n| ext == format!("s{n}p"))
            .ok_or("expected .s1p through .s64p")?;
        if terminals != 2 * n {
            return Err(format!("expected {n} terminal pairs, got {} terminals", terminals).into());
        }
        let text = match sources {
            Some(sources) => {
                sources
                    .load_limited(canonical, Some(MAX_TOUCHSTONE_BYTES))?
                    .0
            }
            None => {
                let bytes = crate::source_text::SourceText::load(canonical)?
                    .bytes_limited(MAX_TOUCHSTONE_BYTES)?;
                Arc::new(crate::source_text::SourceText::decode(bytes))
            }
        };
        let mut entries = self.0.lock().unwrap();
        let network = match entries.entry((n, text, instance.clip, lumped)) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                let mut data = parse::read(&entry.key().1, n)?;
                let model = data
                    .fit(instance, lumped)?
                    .with_measured_band(*data.hz.last().unwrap())?;
                if lumped {
                    model.check_lumped_realization(&data.hz)?;
                }
                let network = Network {
                    lumped,
                    model: Arc::new(model),
                    references: data.references,
                };
                entry.insert(network)
            }
        };
        Ok(network.clone())
    }
}

impl Bound {
    pub(super) fn extrapolation_warning(&self, hz: f64) -> Option<String> {
        let max = self.network.model.fit_band_hz()?;
        (hz > max).then(|| {
            format!(
                "{}: nport {} extrapolates {} to {hz:e} Hz beyond Touchstone fmax {max:e} Hz",
                self.origin,
                self.name,
                self.file.display()
            )
        })
    }

    pub(crate) fn terminals(&self) -> (&str, &[String]) {
        (&self.name, &self.pins)
    }

    pub(crate) fn channel_name(&self) -> Option<&str> {
        (!self.network.lumped).then_some(&self.name)
    }

    // All points in a draw share the fit cache. A changed impedance,
    // port order or Touchstone payload cannot be a fixed HB coefficient.
    pub fn same_network(&self, other: &Self) -> bool {
        self.name == other.name
            && self.pins == other.pins
            && self.network.references == other.network.references
            && Arc::ptr_eq(&self.network.model, &other.network.model)
    }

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
        if self.network.lumped {
            return builder
                .passive_nport_lumped(&ports, self.network.model.clone())
                .map_err(|e| format!("{}: {e}", self.origin).into());
        }
        builder.record_nport(&self.name, &self.origin);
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

// A distributed through with prompt reflections cannot be advanced by a
// common reference-plane delay. Use its measured phase excursion to seed
// the order search for an undelayed rational core. Only training samples
// participate. Ignore weak entries and paths with transmission nulls.
fn through_orders(n: usize, data: &[Z]) -> Option<[usize; 5]> {
    let width = n * n;
    let k = (0..width)
        .filter(|k| k / n != k % n)
        .max_by(|&a, &b| data[a].abs().total_cmp(&data[b].abs()))?;
    let mut path = data[k..].iter().step_by(width);
    let mut previous = *path.next()?;
    let mut lag = 0.;
    for &sample in path {
        if previous.abs().min(sample.abs()) < 0.5 {
            return None;
        }
        let step = previous * sample.conj();
        lag += step.im.atan2(step.re);
        previous = sample;
    }
    // Budget roughly one pole per radian plus room for dispersion and
    // reflected paths. Vary the budget by one conjugate pair and try
    // both parities, since a real pole can absorb the low-frequency loss.
    let estimate = 8. + 1.2 * lag;
    if lag < std::f64::consts::PI || estimate >= 64. {
        return None;
    }
    let low = estimate as usize;
    Some(if low > data.len() / width {
        [low + 1, low, low + 2, low - 1, low - 2]
    } else {
        [low, low - 1, low - 2, low + 1, low + 2]
    })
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
            if !instance.clip && sigma > 1. + PASSIVITY_TOL {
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

    fn fit(&mut self, instance: &Instance, lumped: bool) -> Result<PassiveModel> {
        self.check_samples(instance)?;
        let n = self.references.len();
        // Check the original grid before projecting it. Keeping a full copy
        // through fitting would cost up to 16 million extra complex values.
        let causal = zams_solve::passive::check_sample_causality(&self.hz, &self.scattering, n);
        // Only a second failure at half resolution takes precedence over a
        // fit error. After clipping keep the quantitative fit diagnostic.
        if let (false, Err(cause)) = (instance.clip, &causal) {
            let coarse: Vec<_> = self.hz.iter().step_by(2).copied().collect();
            let samples: Vec<_> = self
                .scattering
                .chunks_exact(n * n)
                .step_by(2)
                .flatten()
                .copied()
                .collect();
            if zams_solve::passive::check_sample_causality(&coarse, &samples, n).is_err() {
                return Err(cause.to_string().into());
            }
        }

        let mut distance = 0_f64;
        let mut before = Vec::new();
        for (&hz, matrix) in self.hz.iter().zip(self.scattering.chunks_exact_mut(n * n)) {
            if instance.clip {
                before.clear();
                before.extend_from_slice(matrix);
            }
            // Remove tolerated DC roundoff before estimating the delay.
            if hz == 0. {
                for z in &mut *matrix {
                    z.im = 0.;
                }
            }
            if instance.clip {
                zams_solve::passive::clip_scattering(matrix, n)?;
                distance = distance.max(
                    matrix
                        .iter()
                        .zip(&before)
                        .map(|(&a, &b)| (a - b).abs().powi(2))
                        .sum::<f64>()
                        .sqrt(),
                );
            } else {
                break; // Only the first frequency can be DC.
            }
        }
        let limit = if instance.clip { -50. } else { -60. };
        let gate = 10_f64.powf(limit / 10.);
        let zero = vec![0.; n];
        if self.hz.len() == 1 {
            let peak = self.scattering.iter().map(|s| s.abs()).fold(0., f64::max);
            if self.scattering.iter().any(|s| s.im.abs() > 1e-14 * peak) {
                return Err(
                    "a complex response needs multiple frequencies for a causal fit".into(),
                );
            }
            return Ok(PassiveModel::from_modes(
                zero,
                self.scattering.iter().map(|s| s.re).collect(),
                vec![],
            )?
            .with_sample_band(self.hz[0])?);
        }
        // Keep both band endpoints. Every fifth interior frequency is
        // unseen by the estimator, including automatic delay extraction.
        let hold = |i: usize| self.hz.len() >= 6 && i % 5 == 3 && i + 1 < self.hz.len();
        let count = (0..self.hz.len()).filter(|&i| !hold(i)).count();
        let mut hz = vec![];
        let mut train = vec![];
        hz.try_reserve_exact(count)?;
        train.try_reserve_exact(count * n * n)?;
        for (i, &f) in self.hz.iter().enumerate() {
            if !hold(i) {
                hz.push(f);
                train.extend_from_slice(&self.scattering[i * n * n..(i + 1) * n * n]);
            }
        }
        let peak = self
            .scattering
            .iter()
            .map(|s| s.abs())
            .fold(0., f64::max)
            .max(f64::MIN_POSITIVE);
        let score = |model: &PassiveModel| {
            let mut sums = vec![[0.; 4]; 2 * n * n];
            for (i, &f) in self.hz.iter().enumerate() {
                for (k, a) in model.scattering(f).into_iter().enumerate() {
                    let b = self.scattering[i * n * n + k];
                    let pair = &mut sums[usize::from(hold(i)) * n * n + k];
                    pair[0] += ((a - b).abs() / peak).powi(2);
                    pair[1] += (b.abs() / peak).powi(2);
                    // At a near short or open, a tiny reflection error can
                    // swamp the terminal voltage (1+Sii) or current (1-Sii).
                    if k / n == k % n && peak >= 0.5 {
                        let one = Z::new(1., 0.);
                        pair[2] += ((one + b).abs() / peak).powi(2);
                        pair[3] += ((one - b).abs() / peak).powi(2);
                    } else {
                        pair[2] = pair[1];
                        pair[3] = pair[1];
                    }
                }
            }
            sums.chunks_exact(n * n)
                .map(|rows| {
                    let mut total = [0., 0.];
                    let mut worst = 0_f64;
                    for &[e, y, voltage, current] in rows {
                        total[0] += e;
                        total[1] += y;
                        worst = worst.max(e / y.min(voltage).min(current).max(1e-20));
                    }
                    worst.max(total[0] / total[1].max(1e-24))
                })
                .fold(0., f64::max)
        };
        let causal = causal.map_err(|e| {
            if instance.clip {
                format!("{e}, clip_distance={distance}")
            } else {
                e.to_string()
            }
        });
        let mut least = f64::INFINITY;
        let mut last_error = None;
        let orders = [0, 1, 2]
            .into_iter()
            .map(|o| (o, false))
            .chain(
                through_orders(n, &train)
                    .into_iter()
                    .flatten()
                    .map(|o| (o, true)),
            )
            .chain(
                [3, 4, 6, 8, 12, 16, 24, 32, 40, 48, 56, 64]
                    .into_iter()
                    .map(|o| (o, false)),
            );
        for (order, undelayed) in orders {
            if order > 64 || order > 2 * (hz.len() - 1) {
                continue;
            }
            if lumped && order * n > 64 {
                return Err(
                    "zero-delay lumped nport fit cannot meet the residual limit within 64 states"
                        .into(),
                );
            }
            let mut needs_delay = false;
            for delays in [None, Some(zero.as_slice())]
                .into_iter()
                .skip(usize::from(undelayed))
            {
                match PassiveModel::fit_with_validation(n, &hz, &train, order, delays, score) {
                    Ok(model) => {
                        let residual = score(&model);
                        if residual <= gate {
                            if lumped && model.delays() != zero {
                                // Try the same order with both planes at zero.
                                // A resolved delay must not be hidden in extra
                                // poles, even when the file has rounded samples.
                                needs_delay = true;
                                continue;
                            }
                            causal?;
                            return Ok(model);
                        }
                        least = least.min(residual);
                        if model.delays() == zero {
                            break;
                        }
                    }
                    Err(e) => last_error = Some(e),
                }
            }
            if needs_delay {
                return Err("lumped nport requires zero delay".into());
            }
        }
        if least.is_finite() {
            let db = 10. * least.log10();
            return Err(format!(r#"causal passive fit relative RMS {db:.2} dB exceeds {limit} dB: {{"code":"nport_fit_residual","relative_rms_db":{db},"limit_db":{limit},"clip_distance":{distance}}}"#).into());
        }
        let reason =
            last_error.map_or_else(|| "no finite passive fit".to_owned(), |e| e.to_string());
        Err(if instance.clip {
            format!("{reason}, clip_distance={distance}").into()
        } else {
            reason.into()
        })
    }
}

/// Fit a standalone Touchstone payload with the same causal passive fit and
/// residual gate used by nport instances. `ports` comes from the extension.
pub(crate) fn fit_standalone(path: &Path, text: &str, ports: usize) -> Result<PassiveModel> {
    Ok(fit_standalone_bounded(path, text, ports)?.model)
}

/// A fitted network with the measured band and the accuracy of the fit there.
pub(crate) struct BoundedFit {
    pub model: PassiveModel,
    /// Reference resistance of each physical port, in ohms.
    pub references: Vec<f64>,
    /// First and last measured frequency.
    pub band: (f64, f64),
    /// Row-major error magnitude of each scattering entry: the largest error
    /// at a measured frequency, and never less than the -60 dB RMS fit gate.
    pub error: Vec<f64>,
}

/// [`fit_standalone`] that also reports how closely the model follows the file.
pub(crate) fn fit_standalone_bounded(path: &Path, text: &str, ports: usize) -> Result<BoundedFit> {
    let instance = Instance {
        clip: false,
        name: String::new(),
        pins: Vec::new(),
        multiplier: 1.,
        file: path.to_path_buf(),
        origin: SourceLine {
            file: Arc::from(path),
            line: 0,
        },
    };
    // Standalone UTF-8 readers bypass the deck loader's BOM handling.
    let mut data = parse::read(text.strip_prefix('\u{feff}').unwrap_or(text), ports)?;
    let (Some(&first), Some(&last)) = (data.hz.first(), data.hz.last()) else {
        return Err("Touchstone file has no frequency samples".into());
    };
    // The fitter projects tolerated imaginary DC components onto the real
    // axis. Measure the error against the original file, including that change.
    let dc = (first == 0.).then(|| data.scattering[..ports * ports].to_vec());
    let model = data.fit(&instance, false)?.with_measured_band(last)?;
    if let Some(dc) = dc {
        data.scattering[..dc.len()].copy_from_slice(&dc);
    }
    let mut peak = vec![0_f64; ports * ports];
    let mut power = vec![0_f64; ports * ports];
    for (&hz, matrix) in data
        .hz
        .iter()
        .zip(data.scattering.chunks_exact(ports * ports))
    {
        for (k, (a, &b)) in model.scattering(hz).into_iter().zip(matrix).enumerate() {
            let residual = (a - b).abs();
            if !residual.is_finite() {
                return Err("non-finite scattering fit residual".into());
            }
            peak[k] = peak[k].max(residual);
            power[k] += b.abs().powi(2);
        }
    }
    let count = data.hz.len() as f64;
    let error = peak
        .iter()
        .zip(&power)
        .map(|(e, p)| e.max(1e-3 * (p / count).sqrt()))
        .collect();
    Ok(BoundedFit {
        model,
        references: data.references,
        band: (first, last),
        error,
    })
}

/// Port count named by a `.sNp` extension, or None outside `.s1p` to `.s64p`.
pub(crate) fn extension_ports(path: &Path) -> Option<usize> {
    extension_ports_up_to(path, TOUCHSTONE_PORTS)
}

pub(crate) fn extension_ports_up_to(path: &Path, limit: usize) -> Option<usize> {
    let ext = path.extension()?.to_str()?.to_ascii_lowercase();
    (1..=limit).find(|n| ext == format!("s{n}p"))
}

pub(super) fn clip_policy(policy: Option<&str>) -> Result<bool> {
    match policy {
        None => Ok(false),
        Some(p) if p.eq_ignore_ascii_case("clip") => Ok(true),
        Some(p) if p.eq_ignore_ascii_case("strict") => Ok(false),
        _ => Err("expected passivity=strict or passivity=clip".into()),
    }
}

#[cfg(test)]
mod tests;
