//! Fold independent noise processes about the forced orbit. For attribution,
//! Fourier transform sqrt(S(t)) b(t)^T lambda(t) before taking powers.
//! Squaring individual MNA rows or individual Jacobian bands loses cross terms.
use super::*;
use crate::{deck::Contributor, periodic::noise as devices, rf::NoiseChannel};
use std::collections::BTreeMap;
use zams_solve::{
    floquet::{NoiseSource, NoiseSpectrum},
    Complex64 as Z, XfSource, XfTable,
};

const KB: f64 = 1.380649e-23;
const T0: f64 = zams_solve::RF_T0_K;
type Powers = BTreeMap<(Contributor, i32), f64>;

struct Attribution {
    samples: usize,
    envelopes: Vec<Vec<Z>>,
    // Each device's independent processes retain their descriptor order.
    signals: Vec<Vec<Vec<Z>>>,
    columns: Vec<usize>,
}

impl Attribution {
    fn new(xf: &XfTable, row_names: &[String], k: usize, devices: usize) -> Result<Self> {
        let m = 2 * (4 * k + 1).next_power_of_two().max(16);
        let columns: BTreeMap<_, _> = xf
            .sources
            .iter()
            .enumerate()
            .filter_map(|(i, s)| match s {
                XfSource::Current(name) => Some((name, i)),
                _ => None,
            })
            .collect();
        let mut envelopes = Vec::with_capacity(row_names.len());
        let columns = row_names
            .iter()
            .map(|name| {
                columns
                    .get(name)
                    .copied()
                    .ok_or("missing HB noise row drive")
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        for &col in &columns {
            let mut envelope = vec![Z::default(); m];
            for (j, point) in xf.points.iter().enumerate() {
                // FFT has negative exponent. Negate the harmonic index for synthesis.
                envelope[(m + k - j) % m] = point.gains[col].conj();
            }
            crate::four::fft(&mut envelope);
            envelopes.push(envelope);
        }
        Ok(Self {
            samples: m,
            envelopes,
            columns,
            signals: (0..devices).map(|_| Vec::new()).collect(),
        })
    }

    fn sample(
        &mut self,
        device: usize,
        i: usize,
        sources: &[NoiseSource],
    ) -> zams_solve::Result<()> {
        let fail = |s: &str| zams_solve::api::AmsError::ProtocolViolation(s.into());
        let m = self.samples;
        // The solver can resample the orbit to verify convergence. Only the
        // first uniform grid belongs in the attribution FFT.
        if i >= m {
            return Ok(());
        }
        let signals = &mut self.signals[device];
        if i == 0 {
            signals.resize_with(sources.len(), || vec![Z::default(); m])
        }
        if sources.len() != signals.len() {
            return Err(fail("HB noise source layout changed"));
        }
        for (src, signal) in sources.iter().zip(signals) {
            let NoiseSpectrum::White(s) = src.spectrum else {
                return Err(fail("HB PNoise requires white sources"));
            };
            let mut gain = Z::default();
            for &(row, weight) in &src.rows {
                if row != GROUND {
                    gain += self
                        .envelopes
                        .get(row.0)
                        .ok_or_else(|| fail("unknown HB noise row"))?[i]
                        * weight
                }
            }
            signal[i] = gain * s.sqrt();
        }
        Ok(())
    }

    fn powers(self, devices: &[devices::Device], typed: &mut Powers) -> Powers {
        let mut powers = Powers::new();
        for (device, signals) in devices.iter().zip(self.signals) {
            for (source, mut signal) in signals.into_iter().enumerate() {
                let contributor = device.typed_contributor(source);
                let m = signal.len();
                crate::four::fft(&mut signal);
                for (j, z) in signal.into_iter().enumerate() {
                    let h = if j < m / 2 {
                        j as i32
                    } else {
                        j as i32 - m as i32
                    };
                    let psd = (z * (1. / m as f64)).abs().powi(2);
                    if psd > 0. {
                        // Preserve the physical-device sum and its exact addition
                        // order for maxsideband. Split only the ranking by label.
                        let owner = Contributor::element(device.name.clone());
                        *powers.entry((owner, h)).or_default() += psd;
                        if let Some(label) = &contributor {
                            *typed.entry((label.clone(), h)).or_default() += psd;
                        }
                    }
                }
            }
        }
        powers
    }
}

// For a reciprocal passive multiport the Bosma covariance contracted with a
// transfer vector is 4kT times the real power dissipated under adjoint drive.
// The series meters read each dual port current. Sum signed complex powers
// before taking the real part, retaining correlations between all ports.
struct LinePower {
    name: String,
    ports: Vec<[Node; 3]>,
}

impl LinePower {
    fn collect(deck: &LoadedDeck, c: &Circuit) -> Result<Vec<Self>> {
        // Native LTRA stamps an ideal Branin line with a named branch when
        // lossless. Only scattering stamps have a Bosma source.
        let meters: BTreeMap<_, _> = deck
            .elements()
            .iter()
            .filter(|e| e.kind == 'v' && e.name == e.nodes[1])
            .map(|e| (&e.name, &e.nodes[0]))
            .collect();
        deck.elements()
            .iter()
            .filter(|e| e.kind == 'o' && c.branch(&e.name).is_none())
            .map(|e| {
                let ports = e
                    .nodes
                    .as_chunks::<2>()
                    .0
                    .iter()
                    .map(|pair| {
                        let terminal = meters
                            .get(&pair[0])
                            .ok_or("missing native line power meter")?;
                        let reference = c.node(&pair[1]).ok_or("missing line reference")?;
                        if c.node(terminal) == Some(reference) {
                            return Err(format!(
                                "{}: scattering port requires distinct terminals",
                                e.name
                            )
                            .into());
                        }
                        Ok([
                            c.node(&pair[0]).ok_or("missing line terminal")?,
                            reference,
                            c.branch(&pair[0])
                                .ok_or("missing native line power meter")?,
                        ])
                    })
                    .collect::<Result<_>>()?;
                Ok(Self {
                    name: deck.display_name(&e.name).to_owned(),
                    ports,
                })
            })
            .collect()
    }

    fn add(&self, xf: &XfTable, columns: &[usize], kelvin: f64, powers: &mut Powers) -> Result<()> {
        let k = xf.points.len() / 2;
        for (j, pt) in xf.points.iter().enumerate() {
            let gain = |r: Node| {
                if r == GROUND {
                    Z::default()
                } else {
                    pt.gains[columns[r.0]]
                }
            };
            let loss: f64 = self
                .ports
                .iter()
                .map(|&[p, n, meter]| ((gain(p) - gain(n)) * gain(meter).conj()).re)
                .sum();
            if !loss.is_finite() {
                return Err(format!("non-finite line noise power for {}", self.name).into());
            }
            if loss > 0. {
                powers.insert(
                    (Contributor::element(self.name.clone()), j as i32 - k as i32),
                    4. * KB * kelvin * loss,
                );
            }
        }
        Ok(())
    }
}

fn channel_powers(
    channels: &[NoiseChannel],
    xf: &XfTable,
    kelvin: f64,
    powers: &mut Powers,
) -> Result<()> {
    for ch in channels {
        let cols = ch
            .drives
            .iter()
            .map(|(name, scale)| {
                xf.sources
                    .iter()
                    .position(|s| matches!(s,XfSource::Voltage(v) if v==name))
                    .map(|i| (i, *scale))
                    .ok_or("missing HB wave drive")
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let k = xf.points.len() / 2;
        for (j, pt) in xf.points.iter().enumerate() {
            let gains: Vec<_> = cols.iter().map(|&(i, scale)| pt.gains[i] * scale).collect();
            let s = ch.model.frequency_scattering(pt.frequency_hz.abs())?;
            // Form the loss matrix before contracting with the transfer gains.
            // In particular, an ideal through has exactly zero covariance.
            let mut loss = 0.;
            let n = gains.len();
            for (i, row) in s.chunks_exact(n).enumerate() {
                for (j, other) in s.chunks_exact(n).enumerate().take(i + 1) {
                    let overlap = row
                        .iter()
                        .zip(other)
                        .fold(Z::default(), |sum, (&a, &b)| sum + a * b.conj());
                    let covariance = Z::new(f64::from(i == j), 0.) - overlap;
                    let covariance = if pt.frequency_hz < 0. {
                        covariance.conj()
                    } else {
                        covariance
                    };
                    let term = gains[i] * covariance * gains[j].conj();
                    loss += if i == j { term.re } else { 2. * term.re };
                }
            }
            let psd = KB * kelvin * loss.max(0.);
            if psd > 0. {
                *powers
                    .entry((Contributor::element(ch.name.clone()), j as i32 - k as i32))
                    .or_default() += psd
            }
        }
    }
    Ok(())
}

// A quiet input can have zero orbit residual and still mix noise from
// outside the adjoint's -K..K bands. Check the flow and charge derivatives
// separately on an odd grid independent of the HB collocation grid.
pub(super) fn check_conversion_energy(
    circuit: &Circuit,
    hb: &HarmonicBalance,
    tolerance: f64,
    analysis: &str,
) -> Result<()> {
    let traits = circuit.traits();
    if !(traits.nl_static || traits.nl_charge || traits.osdi) || tolerance >= 1. {
        return Ok(());
    }
    let k = hb.harmonics.len() - 1;
    let n = 2 * hb.pnoise_sample_count() + 1;
    let roots: Vec<_> = (0..n)
        .map(|i| {
            let (s, c) = (std::f64::consts::TAU * i as f64 / n as f64).sin_cos();
            Z::new(c, s)
        })
        .collect();
    let mut state = vec![0.; hb.harmonics[0].len()];
    let mut reference: Option<[zams_solve::linear::Matrix; 2]> = None;
    let mut traces = BTreeMap::new();
    for i in 0..n {
        for (v, dc) in state.iter_mut().zip(&hb.harmonics[0]) {
            *v = dc.re;
        }
        for (h, band) in hb.harmonics.iter().enumerate().skip(1) {
            let w = roots[i * h % n];
            for (v, &z) in state.iter_mut().zip(band) {
                *v += 2. * (w * z).re;
            }
        }
        let (g, c) = circuit.transient_jacobians(0., &state)?;
        let Some([g0, c0]) = &reference else {
            reference = Some([g, c]);
            continue;
        };
        // Store only changing entries. Include slots that vanish or first
        // become nonzero away from phase zero.
        for (kind, base, current) in [("G", g0, &g), ("C", c0, &c)] {
            for row in 0..state.len() {
                if base.row(row) == current.row(row) {
                    continue;
                }
                for &(col, _) in base.row(row).iter().chain(current.row(row)) {
                    let initial = base.get(row, col);
                    let value = current.get(row, col);
                    if value != initial {
                        traces
                            .entry((kind, row, col))
                            .or_insert_with(|| vec![initial; n])[i] = value;
                    }
                }
            }
        }
    }
    for ((kind, row, col), mut trace) in traces {
        // Normalize before squaring so both tiny capacitances and large
        // transconductances can be tested using relative power.
        let scale = trace.iter().map(|v| v.abs()).fold(0., f64::max);
        for v in &mut trace {
            *v /= scale;
        }
        let total = trace.iter().map(|v| v * v).sum::<f64>() / n as f64;
        let mut kept = (trace.iter().sum::<f64>() / n as f64).powi(2);
        for h in 1..=k {
            let bin = trace
                .iter()
                .enumerate()
                .fold(Z::default(), |sum, (i, &v)| sum + roots[i * h % n] * v);
            kept += 2. * (bin.abs() / n as f64).powi(2);
        }
        // Allow for rounding in the Parseval subtraction at tight tolerances.
        let omitted = (total - kept) / total;
        if !omitted.is_finite() || omitted > tolerance + 8. * n as f64 * f64::EPSILON {
            return Err(format!(
                "HB {analysis} sideband truncation (K={k}, {kind}[{row},{col}] conversion energy outside band={omitted:e}). Increase --harmonics"
            ).into());
        }
    }
    Ok(())
}

// The half-band fold retains the same orbit and adjoint. Cyclostationary
// cross terms can make either fold larger, so check both directions.
fn check_truncation(hz: f64, k: usize, full: f64, half: f64, tolerance: f64) -> Result<()> {
    if (full - half).abs() > tolerance * full {
        return Err(format!("HB noise sideband truncation at {hz} Hz (K={k}, output_psd={full}, half_band_psd={half}); increase --harmonics").into());
    }
    Ok(())
}

fn nf_rows(
    mode: &str,
    xf: &XfTable,
    h: i32,
    port: &crate::rf::Port,
    dut: [f64; 2],
    tolerance: f64,
    powers: Option<&mut Powers>,
) -> Result<(Vec<String>, f64)> {
    let input = xf
        .sources
        .iter()
        .position(|s| *s == XfSource::RfPort(0))
        .ok_or("missing RF input port")?;
    let source: Vec<_> = xf
        .points
        .iter()
        .map(|p| 4. * KB * T0 * port.z0 * p.gains[input].abs().powi(2))
        .collect();
    let total = dut[0] + source.iter().sum::<f64>();
    let k = source.len() / 2;
    let hz = xf.points[k].frequency_hz;
    let half = dut[1] + source[k - k / 2..=k + k / 2].iter().sum::<f64>();
    check_truncation(hz, k, total, half, tolerance)?;
    if let Some(powers) = powers {
        for (j, &psd) in source.iter().enumerate().filter(|(_, p)| **p > 0.) {
            powers.insert(
                (Contributor::element(port.name.clone()), j as i32 - k as i32),
                psd,
            );
        }
    }
    let mut rows = Vec::new();
    let reference_band = band(h, k)?;
    let ssb = source[reference_band];
    let image = if h == 0 { 0. } else { source[band(-h, k)?] };
    for (label, reference) in [("ssb", ssb), ("dsb", ssb + image)] {
        if !mode.is_empty() && mode != label {
            continue;
        }
        if reference <= 0. {
            return Err(format!("zero {label} reference gain at {hz} Hz").into());
        }
        let db = 10. * (total / reference).log10();
        if !db.is_finite() {
            return Err("non-finite HB noise figure".into());
        }
        rows.push(format!(
            "{hz},{h},{},\"{label}\",{T0},{total},\"V^2/Hz\",{reference},{db},{half}",
            xf.points[reference_band].frequency_hz
        ));
    }
    Ok((rows, total))
}

pub(super) fn truncation_tolerance(flags: &Flags) -> Result<f64> {
    let tolerance = flags
        .get("--noise-truncation-tol")
        .map_or(Ok(0.01), |s| scalar(s))?;
    if tolerance < 0. {
        return Err("--noise-truncation-tol must be nonnegative".into());
    }
    Ok(tolerance)
}

fn psd_units(label: &str) -> &'static str {
    if label.starts_with("i(") {
        "A^2/Hz"
    } else {
        "V^2/Hz"
    }
}

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
    label: &str,
    rf: bool,
) -> Result<()> {
    let flicker = devices::flicker(deck, flags, "hbnoise", false)?;
    let grouping = flags.get("--group-by");
    if grouping.is_some() && flicker {
        return Err(crate::outcome::input(
            "--group-by unsupported for flicker HB PNoise",
        ));
    }
    let mut grouped = super::super::groups::Spectrum::default();
    let tolerance = truncation_tolerance(flags)?;
    let (fund, k) = prepare(deck, flags)?;
    let card = deck.rf.hb_readouts.get("hbnoise");
    let source = flags
        .get("--source")
        .or_else(|| card.and_then(|c| c.source.as_ref()))
        .map(|s| deck.element_name(s))
        .transpose()?;
    let top = flags
        .get("--top-k")
        .map(|v| crate::integer::<usize>(v))
        .transpose()?;
    let mut references = ["--sideband", "--ref-sideband", "--reference-sideband"]
        .into_iter()
        .filter_map(|key| flags.get(key));
    let h = references
        .next()
        .map(|v| crate::integer::<i32>(v))
        .transpose()?
        .or(card.and_then(|c| c.reference));
    if references.next().is_some() {
        return Err("supply one reference sideband".into());
    }
    if rf && h.is_none() {
        return Err("--nf requires an explicit reference sideband (--ref-sideband H)".into());
    }
    // Only references index the transfer table. Attribution uses the finer FFT grid.
    let reference = (source.is_some() || rf)
        .then(|| band(h.unwrap_or(0), k))
        .transpose()?;
    let limit = card.filter(|_| !rf).and_then(|c| c.limit);
    if limit.is_some_and(|m| m > k) {
        return Err("maxsideband exceeds HB order".into());
    }
    let filter = h.filter(|_| reference.is_none());
    let ranked =
        grouping.is_some() || top.is_some_and(|v| v > 0) || filter.is_some() || limit.is_some();
    if flicker && (ranked || rf) {
        return Err("flicker PNoise does not support sideband filtering or noise figure".into());
    }
    let mode = flags.get("--nf").map_or("", String::as_str);
    if !matches!(mode, "" | "ssb" | "dsb") {
        return Err("--nf accepts ssb or dsb".into());
    }
    let mut channels = Vec::new();
    let (mut b, typed) = deck.assemble(true, ranked.then_some(&mut channels), None)?;
    let (p, n) = parse_signal(deck, label)?.builder_nodes(&b)?;
    // A private readout row also handles differential voltage and branch currents.
    let output = b.aux_unknown();
    b.vccs(output, GROUND, output, GROUND, 1.);
    b.vccs(output, GROUND, p, n, -1.);
    let mut circuit = deck.finish_circuit(b)?;
    let native_lines = if ranked || deck.rf.native_line_meters {
        LinePower::collect(deck, &circuit)?
    } else {
        Vec::new()
    };
    let typed_name = typed.as_ref().map(|t| t.name.clone());
    // RF noise figure is white-only. The model path can omit declared 1/f
    // sources while retaining white device noise for the full and half folds.
    let use_models = if rf {
        circuit.has_model_flicker()
    } else {
        devices::use_model_noise(&circuit, flicker)
    };
    if grouping.is_some() && use_models {
        return Err(crate::outcome::input(
            "--group-by unsupported for HB model flicker",
        ));
    }
    if use_models && ranked {
        if rf {
            return Err(
                "model flicker prevents ranking. Omit --top-k for white-only noise figure".into(),
            );
        }
        return Err(
            "PNoise with model flicker supports totals only, without ranking or sideband filters"
                .into(),
        );
    }
    if rf && use_models {
        let _ = writeln!(
            std::io::stderr(),
            "warning: white-only RF noise figure excludes model 1/f flicker."
        );
    }
    let mut models = if use_models {
        Vec::new()
    } else {
        devices::load(deck, &mut circuit, typed)?
    };
    circuit.set_osdi_workers(workers);
    let hb = table
        .orbit(&circuit, fund, k)
        .map_err(super::driven_error)?;
    deck.resistances(&circuit)?.check_hb(&hb)?;
    // Assembly can promote a stiff series resistance to its own KVL row.
    // Use the final orbit dimension, including all such branch unknowns.
    let row_names: Vec<_> = if ranked {
        (0..hb.harmonics[0].len())
            .map(|i| format!(" noise row {i}"))
            .collect()
    } else {
        Vec::new()
    };
    check_conversion_energy(&circuit, &hb, tolerance, "noise")?;
    let units = psd_units(label);
    let mut columns = vec!["frequency_hz", "output_psd", "units", "half_band_psd"];
    if source.is_some() {
        columns.extend(["source", "reference_sideband", "input_psd", "input_units"])
    }
    if rf {
        columns = vec![
            "output_hz",
            "reference_sideband",
            "input_hz",
            "nf_mode",
            "t0_k",
            "output_psd",
            "units",
            "reference_psd",
            "nf_db",
            "half_band_psd",
        ]
    }
    if top.is_some() || filter.is_some() {
        columns.extend([
            "rank",
            "contributor",
            "sideband",
            "contributor_psd",
            "others_psd",
        ])
    }
    if grouping.is_none() {
        table.columns(columns.iter().copied().map(str::to_owned))?;
    }
    let kelvin = deck
        .options
        .get("temp")
        .map(|s| scalar(s))
        .transpose()?
        .unwrap_or(27.)
        + 273.15;
    let grid = if rf && card.is_none() && deck.rf.sweep.is_some() {
        "sp"
    } else {
        "hbnoise"
    };
    let offsets = frequencies(deck, flags, "--pnoise", grid)?;
    table.check_nport_band(
        deck,
        fund * k as f64 + offsets.iter().copied().fold(0., f64::max),
    );
    // The solver folds DUT noise only. Spectre hbnoise also observes
    // the port terminations. RF noise figure adds its own source below.
    let port_noise = !rf && deck.rf.analyzed_ports().iter().any(|p| p.spectre);
    for hz in offsets {
        let xf = (ranked || source.is_some() || rf || port_noise)
            .then(|| circuit.hb_noise_transfers_with_rows(&hb, hz, (output, GROUND), &row_names))
            .transpose()?;
        let mut attribution = xf
            .as_ref()
            .filter(|_| ranked)
            .map(|xf| Attribution::new(xf, &row_names, k, models.len()))
            .transpose()?;
        let mut sample = 0;
        let mut point = if use_models {
            // The device path includes intrinsic power laws and passive channels.
            // Each diagonal entry is the one-sided PSD of its probe.
            let p = circuit.hb_model_noise(&hb, hz, [(output, GROUND); 2], flicker)?;
            zams_solve::HbNoisePoint {
                output_psd: p.output_psd[0][0].re,
                half_band_psd: p.half_band_psd[0][0].re,
            }
        } else {
            circuit.hb_pnoise(&hb, hz, output, |t, x| {
                let mut sources = Vec::new();
                for (j, device) in models.iter_mut().enumerate() {
                    let start = sources.len();
                    device.sample(&circuit, t, x, &mut sources)?;
                    if let Some(a) = &mut attribution {
                        a.sample(j, sample, &sources[start..])?
                    }
                }
                sample += 1;
                Ok(sources)
            })?
        };
        let mut powers = Powers::new();
        if port_noise {
            let xf = xf.as_ref().unwrap();
            for (i, source) in xf.sources.iter().enumerate() {
                let XfSource::RfPort(index) = source else {
                    continue;
                };
                let port = &deck.rf.ports[*index];
                if !port.spectre {
                    continue;
                }
                let density = 4. * KB * port.noise_temperature(deck.rf.port_noise) * port.z0;
                for (j, band) in xf.points.iter().enumerate() {
                    let psd = density * band.gains[i].abs().powi(2);
                    if !psd.is_finite() {
                        return Err(format!("non-finite HB port noise for {}", port.name).into());
                    }
                    point.output_psd += psd;
                    if j.abs_diff(k) <= k / 2 {
                        point.half_band_psd += psd;
                    }
                    if ranked && psd > 0. {
                        powers.insert(
                            (Contributor::element(port.name.clone()), j as i32 - k as i32),
                            psd,
                        );
                    }
                }
            }
        }
        check_truncation(hz, k, point.output_psd, point.half_band_psd, tolerance)?;
        let mut total = point.output_psd;
        if let Some(a) = attribution {
            let xf = xf.as_ref().unwrap();
            for line in &native_lines {
                line.add(xf, &a.columns, kelvin, &mut powers)?;
            }
            let mut labels = Powers::new();
            powers.extend(a.powers(&models, &mut labels));
            channel_powers(&channels, xf, kelvin, &mut powers)?;
            let accounted: f64 = powers.values().sum();
            if !accounted.is_finite()
                || (accounted - total).abs() > (1e-8 * total).max(64. * KB * kelvin * f64::EPSILON)
            {
                return Err(format!(
                    "HB noise attribution at {hz} Hz sums to {accounted}, expected {total}"
                )
                .into());
            }
            if let Some(limit) = limit {
                powers.retain(|(_, h), _| h.unsigned_abs() as usize <= limit);
                total = powers.values().sum();
                labels.retain(|(_, h), _| h.unsigned_abs() as usize <= limit);
            }
            if let Some(name) = &typed_name {
                powers.retain(|(owner, _), _| &owner.name != name);
                powers.extend(labels);
            }
        }
        let (base_rows, total) = if rf {
            nf_rows(
                mode,
                xf.as_ref().unwrap(),
                h.unwrap(),
                &deck.rf.ports[0],
                [total, point.half_band_psd],
                tolerance,
                ranked.then_some(&mut powers),
            )?
        } else {
            let mut row = format!("{hz},{total},\"{units}\",{}", point.half_band_psd);
            if let (Some(source), Some(reference)) = (source, reference) {
                let xf = xf.as_ref().unwrap();
                let (i, selected) = xf
                    .sources
                    .iter()
                    .enumerate()
                    .find(|(_, s)| source_matches(deck, s, source))
                    .ok_or("unknown HB noise reference source")?;
                let (source, unit) = source_name(deck, selected);
                let gain = xf.points[reference].gains[i].abs().powi(2);
                if gain == 0. {
                    return Err("zero HB noise reference gain".into());
                }
                let input = total / gain;
                if !input.is_finite() {
                    return Err("non-finite input-referred noise".into());
                }
                row.push_str(&format!(
                    ",{},{},{input},\"{unit}^2/Hz\"",
                    quoted(source, table.json),
                    h.unwrap_or(0)
                ));
            }
            (vec![row], total)
        };
        if let Some(mode) = grouping {
            if filter.is_some() {
                return Err(crate::outcome::input(
                    "--group-by requires all noise sidebands",
                ));
            }
            grouped.add(
                hz,
                base_rows[0].clone(),
                total,
                powers
                    .into_iter()
                    .map(|((owner, _), v)| (owner.group(deck, mode), v)),
            );
            continue;
        }
        let suffixes = ranking(
            powers,
            top,
            filter,
            if ranked { 0. } else { total },
            table.json,
        );
        for row in base_rows {
            for suffix in &suffixes {
                table.row(&format!("{row}{suffix}"));
            }
        }
    }
    if grouping.is_some() {
        grouped.write(table, &columns.join(","))?;
    }
    Ok(())
}

fn ranking(
    powers: Powers,
    top: Option<usize>,
    filter: Option<i32>,
    mut others: f64,
    json: bool,
) -> Vec<String> {
    if top.is_none() && filter.is_none() {
        return vec![String::new()];
    }
    let mut rows: Vec<_> = powers.into_iter().collect();
    rows.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let mut kept = 0;
    rows.retain(|((_, h), power)| {
        if kept < top.unwrap_or(usize::MAX) && filter.is_none_or(|f| *h == f) {
            kept += 1;
            true
        } else {
            others += power;
            false
        }
    });
    if rows.is_empty() {
        let null = if json { "null" } else { "" };
        return vec![format!(",{null},{null},{null},{null},{others}")];
    }
    rows.into_iter()
        .enumerate()
        .map(|(i, ((contributor, h), power))| {
            format!(
                ",{},{},{h},{power},{others}",
                i + 1,
                quoted(&contributor.name, json)
            )
        })
        .collect()
}

pub(super) fn qp(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
    label: &str,
) -> Result<()> {
    let (f1, f2) = tones(deck, flags)?;
    let shape = qp_lattice(deck, flags)?;
    let k = match shape {
        zams_solve::QpLattice::Diamond { order } => order,
        zams_solve::QpLattice::Box { k1_max, k2_max } => k1_max.max(k2_max),
    };
    let flicker = devices::flicker(deck, flags, "hbnoise", false)?;
    if flags.contains_key("--source")
        || flags.contains_key("--sideband")
        || flags.get("--top-k").is_some_and(|s| s != "0")
        || deck
            .rf
            .hb_readouts
            .get("hbnoise")
            .is_some_and(|c| c.source.is_some() || c.reference.is_some() || c.limit.is_some())
    {
        return Err("QP noise supports total output PSD only".into());
    }
    let tolerance = truncation_tolerance(flags)?;
    let grid = frequencies(deck, flags, "--pnoise", "hbnoise")?;
    table.check_nport_band(
        deck,
        super::highest_tone(f1, f2, shape) + grid.iter().copied().fold(0., f64::max),
    );
    let circuit = deck.circuit()?;
    let probe = parse_signal(deck, label)?.nodes(&circuit)?;
    circuit.set_osdi_workers(workers);
    let cert = circuit.certify_qp(f1, f2, shape)?;
    deck.resistances(&circuit)?.check_qp(cert.orbit())?;
    devices::use_model_noise(&circuit, flicker);
    let points = circuit.hb_qpnoise_models(&cert, &grid, [probe; 2], flicker)?;
    table.columns(["frequency_hz", "output_psd", "units", "half_band_psd"].map(str::to_owned))?;
    let unit = psd_units(label);
    for (hz, point) in grid.into_iter().zip(points) {
        let full = point.output_psd[0][0].re;
        let half = point.half_band_psd[0][0].re;
        check_truncation(hz, k, full, half, tolerance)?;
        table.row(&format!("{hz},{full},\"{unit}\",{half}"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn attributed_sources_are_recorded_once_across_solver_verification_passes() {
        let m = 4;
        let mut a = Attribution {
            samples: m,
            envelopes: vec![vec![Z::new(1., 0.); m]],
            signals: vec![vec![]],
            columns: vec![0],
        };
        for (i, density) in [1., 4., 9., 16., 1., 2., 3., 4., 5.]
            .into_iter()
            .enumerate()
        {
            let source = NoiseSource::between(Node(0), GROUND, NoiseSpectrum::White(density));
            a.sample(0, i, &[source]).unwrap();
        }
        let expected = [1., 2., 3., 4.].map(|gain| Z::new(gain, 0.));
        assert_eq!(a.signals[0][0], expected);
    }
}
