//! Physical (flattened, per-instance) adjoints for built-in SPICE devices.
use crate::deck::{dc_source_value, load_deck, LoadedDeck};
use crate::{help, outcome, parse_flags_with, quoted, Exit, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{LN_10, PI, TAU};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use zams_solve::linear::Backend;
use zams_solve::{
    analog_fom_adjoint as amp, comparator_adjoint as cmp, converter_adjoint as dac,
    ldo_adjoint as ldo, sram_adjoint as sram, Circuit, Complex64 as Z, MosType, Node, SpiceDeck,
    SpiceElement, GROUND,
};

type Axis = (String, f64);

struct Options {
    flags: BTreeMap<String, String>,
    params: Vec<String>,
    drives: Vec<String>,
    workers: usize,
}

fn scalar(value: &str) -> Result<f64> {
    crate::expr::measurement_scalar(value.trim()).map_err(crate::usage_error)
}

fn numbers(value: &str) -> Result<Vec<f64>> {
    value.split(',').map(scalar).collect()
}

fn tuple<const N: usize>(value: &str) -> Result<[f64; N]> {
    numbers(value)?.try_into().map_err(|_| {
        Exit::Usage.error(format!(
            "expected {N} comma-separated values, got {value:?}"
        ))
    })
}

fn count(value: &str, max: usize) -> Result<usize> {
    crate::integer(value)
        .ok()
        .filter(|n| (1..=max).contains(n))
        .ok_or_else(|| {
            Exit::Usage.error(format!("expected an integer in 1..={max}, got {value:?}"))
        })
}

impl Options {
    fn get<'a>(&'a self, flag: &str, default: &'a str) -> &'a str {
        self.flags.get(flag).map_or(default, String::as_str)
    }

    fn band(&self) -> Result<[f64; 2]> {
        let [lo, hi] = tuple(self.get("--band", "100,1g"))?;
        if lo <= 0. || hi <= lo || !(TAU * hi).is_finite() {
            return Err(Exit::Usage.error("--band requires 0 < start < stop in Hz"));
        }
        Ok([lo, hi])
    }

    // Some solvers always return the full Jacobian. Select columns by name,
    // preserving the requested order as the secondary ranking key.
    fn select(&self, axes: &[Axis]) -> Result<Vec<usize>> {
        if axes.is_empty() {
            return Err("no differentiable parameters in deck".into());
        }
        let mut keys = BTreeMap::new();
        for (i, (name, _)) in axes.iter().enumerate() {
            if keys.insert(name.to_ascii_lowercase(), i).is_some() {
                return Err(format!("ambiguous parameter {name}").into());
            }
        }
        if self.params.is_empty() {
            return Ok((0..axes.len()).collect());
        }
        self.params
            .iter()
            .map(|name| {
                keys.get(name).copied().ok_or_else(|| {
                    outcome::input(format!("unknown or unsupported parameter {name}"))
                })
            })
            .collect()
    }
}

fn print_help(mode: Option<&str>) -> Result<()> {
    let topics = [
        ("analog", help::FOM_ANALOG),
        ("ldo", help::FOM_LDO),
        ("comparator", help::FOM_COMPARATOR),
        ("sram", help::FOM_SRAM),
        ("converter", help::FOM_CONVERTER),
    ];
    let mut out = std::io::stdout().lock();
    writeln!(out, "{}", help::FOM)?;
    for (name, body) in topics {
        if mode.is_none_or(|m| m == name) {
            writeln!(out, "\n{body}")?;
        }
    }
    Ok(())
}

pub(super) fn run(args: &[String]) -> Result<()> {
    // Each solve and the final reduction are serial. The worker budget
    // partitions independent experiments only, outside that provenance.
    outcome::report().threads = Some(1);
    let Some((mode, args)) = args.split_first() else {
        return Err("expected fom analog|ldo|comparator|sram|converter FILE.sp".into());
    };
    let allowed: &[&str] = match mode.as_str() {
        "--help" => return print_help(None),
        "analog" => &[
            "--input-pos",
            "--input-neg",
            "--vdd",
            "--vss",
            "--output",
            "--freq",
            "--reference",
            "--band",
        ],
        "ldo" => &[
            "--supply",
            "--load",
            "--output",
            "--freq",
            "--load-step",
            "--dropout",
            "--loop-probe",
            "--band",
        ],
        "comparator" => &[
            "--nodes",
            "--dt",
            "--steps",
            "--rise",
            "--threshold",
            "--bracket",
        ],
        "sram" => &["--nodes", "--points"],
        "converter" => &[
            "--output",
            "--output-neg",
            "--bits",
            "--high",
            "--drive",
            "--kind",
            "--settle",
        ],
        _ => return Err(format!("unknown fom mode {mode:?} (see fom --help)").into()),
    };
    if args == ["--help"] {
        return print_help(Some(mode));
    }
    let (path, tail) = args
        .split_first()
        .filter(|(p, _)| !p.starts_with('-'))
        .ok_or("expected a SPICE deck after the fom mode")?;
    let mut params = vec![];
    let mut drives = vec![];
    let allowed = [allowed, &["--param", "--threads"]].concat();
    let Some(flags) = parse_flags_with(tail.iter().cloned(), &allowed, |key, value| {
        match key {
            "--param" => params.extend(value.split(',').map(|v| v.trim().to_ascii_lowercase())),
            "--drive" => drives.push(value.to_owned()),
            _ => return false,
        }
        true
    })?
    else {
        return print_help(Some(mode));
    };
    let mut names = BTreeSet::new();
    if params.iter().any(|p| p.is_empty() || !names.insert(p)) {
        return Err("empty or duplicate --param".into());
    }
    let workers = crate::analysis::threads(&flags)?;
    let opt = Options {
        flags,
        params,
        drives,
        workers,
    };
    outcome::phase(Exit::Input);
    let path = Path::new(path);
    let report = if mode == "analog" {
        let text = crate::source_text::SourceKind::Deck
            .read(path)
            .map_err(|e| outcome::input(format!("{}: {e}", path.display())))?;
        // The amplifier API takes an untitled string and has no base directory.
        let (_, cards) = text
            .split_once('\n')
            .ok_or("missing cards after SPICE title")?;
        if cards
            .lines()
            .filter_map(|s| s.split_whitespace().next())
            .any(|s| {
                matches!(
                    s.to_ascii_lowercase().as_str(),
                    ".inc" | ".include" | ".lib" | ".pre_osdi"
                )
            })
        {
            return Err("fom analog requires a self-contained SPICE deck".into());
        }
        // The solver text API skips control options. Use the standalone
        // reader's ordering and reset rules before both bias and AC solves.
        if cards.lines().any(|line| {
            crate::cards::split(line.trim())
                .0
                .eq_ignore_ascii_case(".control")
        }) {
            let mut input =
                crate::cards::Cards::load_for_analysis(path, false, Some("op"), false, None)?;
            input.prepare_spice_study("fom analog")?;
            let mut netlist = String::new();
            for line in input.lines {
                writeln!(netlist, "{}", line.text)?;
            }
            analog(&netlist, &opt)?
        } else {
            analog(cards, &opt)?
        }
    } else {
        let deck = load_deck(path, &BTreeMap::new()).map_err(outcome::input_source)?;
        if let Some((name, ..)) = deck.first_duplicate_element() {
            return Err(format!("duplicate element {name}").into());
        }
        if !deck.libraries.is_empty()
            || deck
                .extra
                .iter()
                .any(|(device, _)| !matches!(device, crate::devices::Extra::Nodeset(..)))
            || !deck.typed.is_empty()
            || !deck.nports.is_empty()
            || deck.uic
            || !deck.ic.is_empty()
            || !deck.capacitor_ic.is_empty()
        {
            return Err("fom requires built-in devices without initial conditions".into());
        }
        // LDO and converter solve the deck circuit, including its bias hints.
        // The fixed comparator and SRAM topologies rebuild their own circuits.
        if !deck.extra.is_empty() && matches!(mode.as_str(), "comparator" | "sram") {
            return Err(format!("fom {mode} does not support .nodeset").into());
        }
        match mode.as_str() {
            "ldo" => regulator(&deck, &opt)?,
            "comparator" => comparator(&deck, &opt)?,
            "sram" => bitcell(&deck, &opt)?,
            "converter" => converter(&deck, &opt)?,
            _ => unreachable!(),
        }
    };
    report.emit(mode, &opt)
}

#[derive(Default)]
struct Report {
    axes: Vec<Axis>,
    rows: Vec<Row>,
}

struct Row {
    name: &'static str,
    unit: &'static str,
    value: f64,
    gradient: Vec<f64>,
    at: Vec<(&'static str, String)>,
}

impl Row {
    fn at(&mut self, key: &'static str, value: impl ToString) -> &mut Self {
        self.at.push((key, value.to_string()));
        self
    }
}

impl Report {
    fn new(axes: Vec<Axis>) -> Self {
        Self {
            axes,
            ..Default::default()
        }
    }

    fn add(
        &mut self,
        name: &'static str,
        unit: &'static str,
        value: f64,
        gradient: Vec<f64>,
    ) -> &mut Row {
        self.rows.push(Row {
            name,
            unit,
            value,
            gradient,
            at: Vec::new(),
        });
        self.rows.last_mut().unwrap()
    }

    fn emit(self, mode: &str, opt: &Options) -> Result<()> {
        let columns = opt.select(&self.axes)?;
        let json = outcome::json();
        let mut out = String::new();
        if json {
            out.push('[');
        } else {
            writeln!(out, "fom {mode}  |  sensitivities ranked by |p dF/dp|")?;
        }
        for (i, row) in self.rows.iter().enumerate() {
            let Row {
                name,
                unit,
                value,
                gradient,
                at,
            } = row;
            if !value.is_finite() || gradient.len() != self.axes.len() {
                return Err(outcome::execution(format!("invalid {name} result")));
            }
            let mut ranked = Vec::with_capacity(columns.len());
            for &j in &columns {
                let (key, p) = &self.axes[j];
                let g = gradient[j];
                let scaled = p * g;
                if !scaled.is_finite() {
                    return Err(outcome::execution(format!(
                        "invalid {name} derivative for {key}"
                    )));
                }
                ranked.push((key, p, g, scaled));
            }
            ranked.sort_by(|a, b| b.3.abs().total_cmp(&a.3.abs()));
            if json {
                if i > 0 {
                    out.push(',');
                }
                write!(
                    out,
                    r#"{{"name":"{name}","unit":"{unit}","value":{value:e}"#
                )?;
                for (k, v) in at {
                    write!(out, r#","{k}":{v}"#)?;
                }
                out.push_str(r#","sensitivities":["#);
            } else {
                write!(out, "\n{name} = {value:.9e} {unit}")?;
                for (k, v) in at {
                    write!(out, "  ({k}={v})")?;
                }
                writeln!(
                    out,
                    "\n  {:<22} {:>15} {:>15} {:>15}",
                    "parameter", "nominal", "dF/dp", "p dF/dp"
                )?;
            }
            for (rank, (key, p, g, scaled)) in ranked.into_iter().enumerate() {
                if json {
                    if rank > 0 {
                        out.push(',');
                    }
                    write!(
                        out,
                        r#"{{"parameter":{},"nominal":{p:e},"derivative":{g:e},"scaled":{scaled:e}}}"#,
                        quoted(key)
                    )?;
                } else {
                    writeln!(out, "  {key:<22} {p:>15.6e} {g:>15.6e} {scaled:>15.6e}")?;
                }
            }
            if json {
                out.push_str("]}");
            }
        }
        if json {
            out.push(']');
            outcome::field("mode", quoted(mode));
            outcome::field("metrics", out);
        } else {
            std::io::stdout()
                .write_all(out.as_bytes())
                .map_err(outcome::output)?;
        }
        Ok(())
    }
}

fn node(c: &Circuit, name: &str) -> Result<Node> {
    c.probe_node(name)
        .ok_or_else(|| outcome::input(format!("unknown voltage node {name}")))
}

fn dc(e: &SpiceElement) -> Result<f64> {
    dc_source_value(&e.args).ok_or_else(|| outcome::input(format!("expected DC source {}", e.name)))
}

fn passive(e: &SpiceElement) -> Result<f64> {
    let [literal] = e.args.as_slice() else {
        return Err(format!("expected scalar passive {}", e.name).into());
    };
    let value = crate::expr::scalar(literal)?;
    if value <= 0. {
        return Err(format!("nonpositive passive {}", e.name).into());
    }
    Ok(value)
}

fn mos_axes(name: &str, m: &zams_solve::Mos1) -> impl Iterator<Item = Axis> {
    let vto = if m.kind == MosType::Pmos {
        -m.vth
    } else {
        m.vth
    };
    let values = [m.w, m.l, vto, m.kp, m.lambda];
    sram::FIELDS
        .map(|field| format!("{name}.{}", field.to_ascii_lowercase()))
        .into_iter()
        .zip(values)
}

fn analog(cards: &str, opt: &Options) -> Result<Report> {
    let ports = amp::Ports {
        input_pos: opt.get("--input-pos", "vp"),
        input_neg: opt.get("--input-neg", "vn"),
        vdd: opt.get("--vdd", "vdd"),
        vss: opt.get("--vss", "vss"),
        output: opt.get("--output", "out"),
    };
    let freq = scalar(opt.get("--freq", "0"))?;
    let reference = scalar(opt.get("--reference", "0"))?;
    if freq < 0. {
        return Err(Exit::Usage.error("negative --freq"));
    }
    let measure = |hz| amp::analyze(cards, ports, hz, reference, &[], opt.workers);
    let response = measure(freq)?;
    let v = response.values;
    let mut report = Report::new(
        response
            .gradients
            .iter()
            .map(|g| (g.name.clone(), g.nominal))
            .collect(),
    );
    let gradient = |field: fn(amp::Figures) -> f64| {
        response
            .gradients
            .iter()
            .map(|g| field(g.derivative))
            .collect()
    };
    report.add("a_dm_dc", "V/V", v.a_dm_dc, gradient(|d| d.a_dm_dc));
    report.add(
        "dc_gain_db",
        "dB",
        20. * v.a_dm_dc.abs().log10(),
        response
            .gradients
            .iter()
            .map(|g| 20. / LN_10 * g.derivative.a_dm_dc / v.a_dm_dc)
            .collect(),
    );
    report.add(
        "output_offset_v",
        "V",
        v.output_offset,
        gradient(|d| d.output_offset),
    );
    report.add("v_os", "V", v.v_os, gradient(|d| d.v_os));
    for (name, value, g) in [
        ("gain_db", v.av0_db, gradient(|d| d.av0_db)),
        ("cmrr_db", v.cmrr_db, gradient(|d| d.cmrr_db)),
        ("psrr_pos_db", v.psrr_pos_db, gradient(|d| d.psrr_pos_db)),
        ("psrr_neg_db", v.psrr_neg_db, gradient(|d| d.psrr_neg_db)),
    ] {
        report.add(name, "dB", value, g).at("frequency_hz", freq);
    }
    if opt.flags.contains_key("--band") {
        let (hz, phase, slope) = unity(cards, ports, opt.band()?, v.a_dm_dc)?;
        let root = measure(hz)?;
        if (root.values.a_dm.abs() - 1.).abs() > 1e-8 {
            return Err("unresolved unity gain".into());
        }
        let mut df = vec![];
        let mut dpm = vec![];
        for g in &root.gradients {
            // d log H = dH/H. At unity the real part vanishes along
            // the moving crossing and the imaginary part is d phase.
            let fixed = g.derivative.a_dm / root.values.a_dm;
            let d_log_f = -fixed.re / slope.re;
            df.push(hz * d_log_f);
            dpm.push((fixed.im + slope.im * d_log_f).to_degrees());
        }
        report.add("ugf_hz", "Hz", hz, df);
        report.add("phase_margin_deg", "deg", 180. + phase.to_degrees(), dpm);
    }
    Ok(report)
}

// Search the frozen AC pencil without refitting DC or allocating any
// parameter columns on the search grid. Differentiate Y z = b in log f
// analytically with a second RHS, Y dz = -j omega C z.
fn unity(cards: &str, ports: amp::Ports<'_>, [lo, hi]: [f64; 2], dc: f64) -> Result<(f64, f64, Z)> {
    use zams_solve::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};
    let mut c = amp::ac_circuit(cards)?;
    let x = c.operating_point(None, None, &Backend::Sparse)?;
    let (g, cap) = c.ac_jacobians(0., &x)?;
    let map = CscPattern::from_matrix(&g)?;
    let mut lu = ComplexGpLu::analyze(&map.pattern)?;
    let mut y = vec![Z::default(); g.nnz()];
    let mut work = vec![Z::default(); x.len()];
    let out = node(&c, ports.output)?.0;
    let mut drive = vec![Z::default(); x.len()];
    for (name, value) in [(ports.input_pos, 0.5), (ports.input_neg, -0.5)] {
        drive[c.branch(name).ok_or("missing input branch")?.0].re = value;
    }
    let mut sample = |f: f64| -> Result<(Z, Z)> {
        let omega = TAU * f;
        let mut slots = map.csr_to_csc.iter();
        for i in 0..g.dim() {
            for (&(j, value), &slot) in g.row(i).iter().zip(&mut slots) {
                y[slot] = Z::new(value, omega * cap.get(i, j));
            }
        }
        lu.factor(&y)?;
        let mut z = drive.clone();
        lu.solve(&mut z, &mut work);
        let mut dz = vec![Z::default(); z.len()];
        for (i, rhs) in dz.iter_mut().enumerate() {
            for &(j, value) in cap.row(i) {
                *rhs -= Z::new(0., omega * value) * z[j];
            }
        }
        lu.solve(&mut dz, &mut work);
        let slope = dz[out] / z[out];
        if !z[out].is_finite() || !slope.is_finite() {
            return Err("invalid unity-gain sweep response".into());
        }
        Ok((z[out], slope))
    };
    let angle = |z: Z| z.im.atan2(z.re);
    let (mut prev, _) = sample(lo)?;
    if prev.abs() <= 1. {
        return Err("unity-gain band must start above unity".into());
    }
    let mut phase = angle(prev * dc.signum());
    let mut bracket = None;
    let mut last = lo;
    let span = hi.ln() - lo.ln();
    let steps = (32. * span / LN_10).ceil().max(1.) as usize;
    for k in 1..=steps {
        let f = if k == steps {
            hi
        } else {
            (lo.ln() + k as f64 * span / steps as f64).exp()
        };
        let (z, _) = sample(f)?;
        if (prev.abs() > 1.) != (z.abs() > 1.) {
            if bracket.is_some() {
                return Err("multiple unity-gain crossings in --band".into());
            }
            bracket = Some((last, f, phase, prev));
        }
        phase += angle(z / prev);
        last = f;
        prev = z;
    }
    let (mut a, mut b, phase, start) = bracket.ok_or("no unity-gain crossing in --band")?;
    for _ in 0..64 {
        let f = a.midpoint(b);
        let (z, slope) = sample(f)?;
        if (z.abs() - 1.).abs() < 1e-13 && slope.re < -1e-9 {
            return Ok((f, phase + angle(z / start), slope));
        }
        if z.abs() > 1. {
            a = f;
        } else {
            b = f;
        }
    }
    Err("grazing or unresolved unity-gain crossing".into())
}

fn regulator(deck: &LoadedDeck, opt: &Options) -> Result<Report> {
    let c = deck.circuit()?;
    let supply = opt.get("--supply", "vin");
    let load = opt.get("--load", "iload");
    let output = node(&c, opt.get("--output", "out"))?;
    let frequencies_hz = numbers(opt.get("--freq", "1k,1meg"))?;
    let load_step = opt
        .get("--load-step", "10n:1m,20n:1m,30n:1m")
        .split(',')
        .map(|pair| {
            let (time, amps) = pair
                .split_once(':')
                .ok_or_else(|| Exit::Usage.error("expected --load-step T:A,..."))?;
            Ok((scalar(time)?, scalar(amps)?))
        })
        .collect::<Result<Vec<_>>>()?;
    let spec = ldo::LdoSpec {
        supply,
        load,
        output,
        frequencies_hz: &frequencies_hz,
        load_step: &load_step,
        workers: opt.workers,
    };
    let mut names = opt.params.clone();
    let mut seen = BTreeSet::new();
    for name in &names {
        let key = name.strip_suffix(".dc").unwrap_or(name);
        let axis = key
            .rsplit_once('.')
            .map(|(owner, field)| {
                (
                    owner,
                    match field {
                        "vth0" | "vt0" => "vto",
                        _ => field,
                    },
                )
            })
            .unwrap_or((key, ""));
        if !seen.insert(axis) {
            return Err(Exit::Usage.error(format!("duplicate LDO parameter {name}")));
        }
    }
    if names.is_empty() {
        for e in deck.elements() {
            match e.kind {
                'm' => names
                    .extend(sram::FIELDS.map(|k| format!("{}.{}", e.name, k.to_ascii_lowercase()))),
                'r' | 'c' | 'v' | 'i' => names.push(e.name.clone()),
                _ => return Err(format!("unsupported LDO device {}", e.name).into()),
            }
        }
    }
    let params: Vec<_> = names.iter().map(String::as_str).collect();
    let result = ldo::analyze(&c, &spec, &params)?;
    let mut report = Report::new(result.parameters);
    let mut add = |name, unit, m: ldo::Metric| {
        report.add(name, unit, m.value, m.gradient);
    };
    add("v_out_dc", "V", result.v_out_dc);
    add("i_q", "A", result.i_q);
    add("line_regulation", "V/V", result.line_regulation);
    add("load_regulation", "V/A", result.load_regulation);
    for p in result.sweep {
        for (name, unit, metric) in [
            ("psrr_db", "dB", p.psrr_db),
            ("z_out_ohm", "ohm", p.z_out_ohm),
        ] {
            report
                .add(name, unit, metric.value, metric.gradient)
                .at("frequency_hz", p.frequency_hz);
        }
    }
    for (name, unit, peak) in [
        ("worst_psrr_db", "dB", result.worst_psrr_db),
        ("peak_z_out_ohm", "ohm", result.peak_z_out_ohm),
    ] {
        for (i, m) in peak.active {
            report
                .add(name, unit, peak.value, m.gradient)
                .at("frequency_hz", frequencies_hz[i]);
        }
    }
    for (i, m) in result.droop.active {
        report
            .add("droop_v", "V", result.droop.value, m.gradient)
            .at("time_s", result.waveform[i].0);
    }
    if let Some(value) = opt.flags.get("--dropout") {
        let [target, lo, hi] = tuple(value)?;
        dropout(&mut report, &c, &spec, &params, target, lo, hi)?;
    }
    if let Some(probe) = opt.flags.get("--loop-probe") {
        use zams_solve::{stb_adjoint::LoopGain, AcMismatchParameter, AcScale, AcSweep, StbSweep};
        let [start, stop] = opt.band()?;
        let spec = StbSweep {
            probe: probe.clone(),
            sweep: AcSweep {
                scale: AcScale::Dec,
                start,
                stop,
                points: 32,
            },
        };
        let axes: Vec<_> = names
            .into_iter()
            .map(AcMismatchParameter::Primitive)
            .collect();
        let margins = c.stb_adjoint(&spec, LoopGain::Tian, &axes, opt.workers, &Backend::Sparse)?;
        let g = |field: fn(&zams_solve::stb_adjoint::MarginGradient) -> f64| {
            margins.gradients.iter().map(field).collect()
        };
        report.add(
            "ugf_hz",
            "Hz",
            margins.unity_gain.frequency_hz,
            g(|m| m.d_unity_gain_hz),
        );
        report.add(
            "phase_margin_deg",
            "deg",
            margins.phase_margin_deg,
            g(|m| m.d_phase_margin_deg),
        );
        report.add(
            "gain_margin_db",
            "dB",
            margins.gain_margin_db,
            g(|m| m.d_gain_margin_db),
        );
    } else if opt.flags.contains_key("--band") {
        return Err(Exit::Usage.error("--band requires --loop-probe in ldo mode"));
    }
    Ok(report)
}

// At a fixed minimum acceptable Vout, solve for Vin. The implicit derivative
// uses line regulation at that bias, not the slope at the nominal supply.
fn dropout(
    report: &mut Report,
    c: &Circuit,
    spec: &ldo::LdoSpec<'_>,
    params: &[&str],
    target: f64,
    mut lo: f64,
    mut hi: f64,
) -> Result<()> {
    let polarity = spec
        .grounded_supply_polarity(c)
        .ok_or("dropout requires an input voltage source referenced to ground")?;
    let sweep = |vin| c.sweep_worker(&[(spec.supply, polarity * vin)], &[]);
    let vout = |vin| -> Result<f64> {
        Ok(sweep(vin)?.operating_point(None, None, &Backend::Sparse)?[spec.output.0])
    };
    if lo < 0. || hi <= lo || target <= 0. || vout(lo)? >= target || vout(hi)? <= target {
        return Err("dropout requires a rising Vout bracket around the target".into());
    }
    for _ in 0..64 {
        let mid = lo.midpoint(hi);
        if mid == lo || mid == hi {
            break;
        }
        if vout(mid)? < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let at = ldo::analyze(&sweep(hi)?, spec, params)?;
    let line = at.line_regulation.value;
    if line <= 1e-10 || hi < target || (at.v_out_dc.value - target).abs() > 1e-8 * target {
        return Err("unresolved dropout threshold or slope".into());
    }
    let g = params
        .iter()
        .zip(at.v_out_dc.gradient)
        .map(|(&p, dy)| {
            if p.strip_suffix(".dc")
                .unwrap_or(p)
                .eq_ignore_ascii_case(spec.supply)
            {
                0. // This source is swept, independent of its original DC setting.
            } else {
                -dy / line
            }
        })
        .collect();
    report
        .add("dropout_v", "V", hi - target, g)
        .at("target_v", target);
    Ok(())
}

// The two cell solvers expose fixed channel topologies. Match every card
// by its terminals, including the body, and consume it exactly once.
struct Cell<'a> {
    deck: &'a LoadedDeck,
    remaining: Vec<&'a SpiceElement>,
    nodes: BTreeMap<&'static str, String>,
    circuit: Circuit,
}

impl<'a> Cell<'a> {
    fn bind(deck: &'a LoadedDeck, opt: &Options, roles: &'static str) -> Result<Self> {
        deck.reject_global_shunts("fom cell analysis")?;
        let labels = opt
            .get("--nodes", roles)
            .split(',')
            .map(|s| deck.node_name(s.trim()).map(str::to_ascii_lowercase))
            .collect::<Result<Vec<_>>>()?;
        let mut unique = BTreeSet::new();
        if labels.len() != roles.split(',').count()
            || labels
                .iter()
                .any(|n| n.is_empty() || n == "0" || n == "gnd" || !unique.insert(n))
        {
            return Err(Exit::Usage.error(format!("expected distinct --nodes in order {roles}")));
        }
        let mut nodes: BTreeMap<_, _> = roles.split(',').zip(labels).collect();
        nodes.insert("0", "0".into());
        let circuit = deck.circuit()?;
        if circuit.passive_linear_decomposition().active.devices != circuit.mos_models().count() {
            return Err("unsupported device or auxiliary cell stamp".into());
        }
        Ok(Self {
            deck,
            nodes,
            remaining: deck.elements().iter().collect(),
            circuit,
        })
    }

    fn take(&mut self, kind: char, pins: &[&str]) -> Result<&'a SpiceElement> {
        let names = pins.iter().map(|pin| &self.nodes[pin]).collect::<Vec<_>>();
        let i = self
            .remaining
            .iter()
            .position(|e| {
                e.kind == kind
                    && (e.nodes.iter().eq(names.iter().copied())
                        || matches!(kind, 'r' | 'c')
                            && e.nodes.iter().rev().eq(names.iter().copied()))
            })
            .ok_or_else(|| format!("cell requires {kind} on {names:?}"))?;
        Ok(self.remaining.swap_remove(i))
    }

    fn mos(&mut self, pins: [&str; 4], vdd: f64) -> Result<(&'a str, &zams_solve::Mos1)> {
        let e = self.take('m', &pins)?;
        let m = self
            .circuit
            .mos1_instance(&e.name)
            .ok_or("expected built-in MOS1 cell")?;
        // The channel uses the operating-temperature KP and VTO. Check
        // junction parameters on the nominal card, before IS and JS scale.
        let model = e
            .args
            .first()
            .and_then(|name| self.deck.models.get(name))
            .ok_or("missing MOS1 cell model")?;
        let pmos = pins[3] == "vdd";
        if (m.kind == MosType::Pmos) != pmos
            || m.multiplier != 1.
            || m.gamma != 0.
            || m.vth <= 0.
            || model.numeric.iter().any(|(key, value)| {
                (key == "is" && *value > 1e-14) || (key == "js" && *value != 0.)
            })
            || m.cox != 0.
            || m.meyer_cox != 0.
            || m.cgdo != 0.
            || m.cgso != 0.
            || m.cgbo != 0.
            || m.cj != 0.
            || m.terminals
                .iter()
                .zip(&e.nodes)
                .any(|(&n, key)| self.circuit.node(key) != Some(n))
        {
            return Err(format!(
                "expected channel-only MOS1 with matching polarity at {}",
                e.name
            )
            .into());
        }
        // The cell equations omit both body junctions. Limit each
        // reverse leakage to 0.01% of this device's full-on current,
        // using the same operating temperature and supply as the cell.
        let on_bias = if pmos {
            [0., 0., vdd, vdd]
        } else {
            [vdd, vdd, 0., 0.]
        };
        let on = m.channel_drive(&on_bias).current.abs();
        if !on.is_finite() || !m.isat.is_finite() || m.isat > 1e-4 * on {
            return Err(format!(
                "MOS1 junction leakage exceeds the channel-only limit at operating temperature for {}",
                e.name
            ).into());
        }
        Ok((&e.name, m))
    }

    fn finish(self) -> Result<()> {
        if let Some(extra) = self.remaining.first() {
            return Err(format!("unexpected or miswired cell element {}", extra.name).into());
        }
        Ok(())
    }
}

fn comparator(deck: &LoadedDeck, opt: &Options) -> Result<Report> {
    use cmp::{Device::*, Parameter::*};
    let mut cell = Cell::bind(deck, opt, "vdd,clk,vp,vn,ip,in,op,on,dp,dn,tail")?;
    let rail = cell.take('v', &["vdd", "0"])?;
    let vdd = dc(rail)?;
    let vp = dc(cell.take('v', &["vp", "0"])?)?;
    let vn = dc(cell.take('v', &["vn", "0"])?)?;
    let clock = cell.take('v', &["clk", "0"])?;
    let rise = match clock.pwl()? {
        Some(zams_solve::Source::Pwl(knots))
            if knots.len() == 2
                && knots[0] == (0., 0.)
                && knots[1].1 == vdd
                && !opt.flags.contains_key("--rise") =>
        {
            knots[1].0
        }
        None if dc(clock)? == 0. => scalar(opt.get("--rise", "70p"))?,
        _ => {
            return Err(
                "use a 0 V clock with --rise or a two-point PWL ramp from zero to VDD".into(),
            )
        }
    };
    let spec = cmp::Strobe {
        dt: scalar(opt.get("--dt", "1p"))?,
        steps: count(opt.get("--steps", "115"), 1_000_000)?,
        clock_rise: rise,
        v_in: vp - vn,
        v_th_dec: scalar(opt.get("--threshold", "0.26"))?,
        offset_bracket: tuple(opt.get("--bracket", "-0.12,0.12"))?,
    };
    // IndexMut is the solver's constructor interface. Overwrite *every*
    // coordinate and check coverage before running the strobe.
    let mut latch = cmp::Comparator::default();
    let mut axes = vec![];
    let mut keys = vec![];
    let mut signs = vec![];
    let mut bind = |key, axis: Axis, sign| {
        latch[key] = axis.1 * sign;
        axes.push(axis);
        keys.push(key);
        signs.push(sign);
    };
    bind(Vdd, (rail.name.clone(), vdd), 1.);
    bind(Vcm, ("vcm".into(), vp.midpoint(vn)), 1.);
    for (device, pins) in [
        (InputP, ["dp", "ip", "tail", "0"]),
        (InputN, ["dn", "in", "tail", "0"]),
        (LatchNP, ["op", "on", "dp", "0"]),
        (LatchNN, ["on", "op", "dn", "0"]),
        (LatchPP, ["op", "on", "vdd", "vdd"]),
        (LatchPN, ["on", "op", "vdd", "vdd"]),
        (PrechargeP, ["op", "clk", "vdd", "vdd"]),
        (PrechargeN, ["on", "clk", "vdd", "vdd"]),
        (ResetP, ["dp", "clk", "vdd", "vdd"]),
        (ResetN, ["dn", "clk", "vdd", "vdd"]),
        (Tail, ["tail", "clk", "0", "0"]),
    ] {
        let (name, m) = cell.mos(pins, vdd)?;
        let fields = [
            W(device),
            L(device),
            Vto(device),
            Kp(device),
            Lambda(device),
        ];
        for (key, axis) in fields.into_iter().zip(mos_axes(name, m)) {
            let sign = if matches!(key, Vto(_)) && m.kind == MosType::Pmos {
                -1.
            } else {
                1.
            };
            bind(key, axis, sign);
        }
    }
    for (key, a, b) in [
        (CLoadP, "op", "0"),
        (CLoadN, "on", "0"),
        (CGdP, "ip", "dp"),
        (CGdN, "in", "dn"),
        (CCoupP, "ip", "op"),
        (CCoupN, "in", "on"),
        (CInP, "ip", "0"),
        (CInN, "in", "0"),
        (CDrainP, "dp", "0"),
        (CDrainN, "dn", "0"),
        (CTail, "tail", "0"),
        (RSrcP, "vp", "ip"),
        (RSrcN, "vn", "in"),
    ] {
        let kind = if matches!(key, RSrcP | RSrcN) {
            'r'
        } else {
            'c'
        };
        let e = cell.take(kind, &[a, b])?;
        bind(key, (e.name.clone(), passive(e)?), 1.);
    }
    cell.finish()?;
    if keys
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .ne(latch.parameters())
    {
        return Err("incomplete comparator binding".into());
    }
    let columns = opt.select(&axes)?;
    let params: Vec<_> = columns.iter().map(|&i| keys[i]).collect();
    let mut report = Report::new(columns.iter().map(|&i| axes[i].clone()).collect());
    let result = latch
        .analyze(spec, &params, &[], opt.workers)
        .map_err(outcome::execution)?;
    // The strobe solver uses polarity-normalized VTO. Return signed SPICE VTO.
    let signed = |g: Vec<f64>| {
        g.into_iter()
            .zip(&columns)
            .map(|(x, &i)| x * signs[i])
            .collect()
    };
    report.add(
        "t_decision",
        "s",
        result.t_decision,
        signed(result.d_t_decision),
    );
    report.add("v_os_dyn", "V", result.v_os_dyn, signed(result.d_v_os_dyn));
    report.add(
        "delta_v_out",
        "V",
        result.delta_v_out,
        signed(result.d_delta_v_out),
    );
    for peak in result.kickback_bundle {
        report
            .add(
                "v_kick_peak",
                "V",
                result.v_kick_peak,
                signed(peak.gradient),
            )
            .at("step", peak.step)
            .at("sign", peak.sign);
    }
    Ok(report)
}

fn bitcell(deck: &LoadedDeck, opt: &Options) -> Result<Report> {
    let mut cell = Cell::bind(deck, opt, "vdd,q,qb,wl,bl,blb")?;
    let supply = cell.take('v', &["vdd", "0"])?;
    let vdd = dc(supply)?;
    // WL and the bit lines are ideal test ports. The analysis drives them
    // through hold, read and the falling-BL write experiment.
    for port in ["wl", "bl", "blb"] {
        if cell
            .remaining
            .iter()
            .any(|e| e.kind == 'v' && e.nodes.first() == Some(&cell.nodes[port]))
        {
            let level = dc(cell.take('v', &[port, "0"])?)?;
            if level != 0. && level != vdd {
                return Err(format!("SRAM {port} must be a rail bias").into());
            }
        }
    }
    let mut axes = vec![];
    let mut devices = vec![];
    for (out, gate, bl) in [("q", "qb", "bl"), ("qb", "q", "blb")] {
        for pins in [
            [out, gate, "vdd", "vdd"],
            [out, gate, "0", "0"],
            [out, "wl", bl, "0"],
        ] {
            let (name, m) = cell.mos(pins, vdd)?;
            axes.extend(mos_axes(name, m));
            devices.push(sram::Transistor {
                kind: m.kind,
                w: m.w,
                l: m.l,
                vto: if m.kind == MosType::Pmos {
                    -m.vth
                } else {
                    m.vth
                },
                kp: m.kp,
                lambda: m.lambda,
            });
        }
    }
    cell.finish()?;
    axes.push((supply.name.clone(), vdd));
    let spec = sram::SramSpec {
        vdd,
        devices: devices.try_into().map_err(|_| "incomplete SRAM cell")?,
        // The solver also computes an internal mismatch budget. Its scale
        // does not enter the nominal metrics or the physical derivatives.
        a_vt: [3e-9; 6],
        sweep_points: count(opt.get("--points", "129"), 1_000_000)?,
        workers: opt.workers,
    };
    let result = sram::analyze(&spec).map_err(outcome::execution)?;
    let mut report = Report::new(axes);
    for (name, snm) in [("snm_hold", result.snm_hold), ("snm_read", result.snm_read)] {
        for (side, m) in snm.active {
            let label = match side {
                sram::Lobe::Left => "left",
                sram::Lobe::Right => "right",
            };
            report
                .add(name, "V", snm.value, m.gradient.to_vec())
                .at("lobe", quoted(label));
        }
    }
    report.add(
        "write_margin",
        "V",
        result.wm.value,
        result.wm.gradient.to_vec(),
    );
    report.add(
        "i_read",
        "A",
        result.i_read.value,
        result.i_read.gradient.to_vec(),
    );
    Ok(report)
}

fn drive_columns(deck: &SpiceDeck, opt: &Options) -> Result<Vec<(String, Vec<f64>)>> {
    let bits = opt.flags.get("--bits").map(|v| count(v, 12)).transpose()?;
    if !opt.drives.is_empty() {
        if opt.flags.contains_key("--high") {
            return Err(Exit::Usage.error("--high is only for binary drives"));
        }
        let mut columns = vec![];
        for drive in &opt.drives {
            let (source, values) = drive
                .split_once('=')
                .ok_or_else(|| Exit::Usage.error("expected --drive SOURCE=LEVEL,..."))?;
            columns.push((source.to_ascii_lowercase(), numbers(values)?));
        }
        let n = columns[0].1.len();
        if !(2..=4096).contains(&n)
            || !n.is_power_of_two()
            || bits.is_some_and(|b| 1 << b != n)
            || columns.iter().any(|(_, v)| v.len() != n)
        {
            return Err(
                Exit::Usage.error("expected 2^bits levels per converter drive (1..12 bits)")
            );
        }
        return Ok(columns);
    }
    let bits = bits.unwrap_or_else(|| {
        (0..=12)
            .take_while(|i| {
                deck.elements()
                    .iter()
                    .any(|e| e.kind == 'v' && e.name == format!("v{i}"))
            })
            .count()
    });
    let high = scalar(opt.get("--high", "1"))?;
    if !(1..=12).contains(&bits) || high <= 0. {
        return Err(Exit::Usage.error(
            "supply --drive columns or 1..12 binary V0,V1,... sources and positive --high",
        ));
    }
    Ok((0..bits)
        .map(|bit| {
            let levels = (0..1 << bits)
                .map(|k| if k & (1 << bit) == 0 { 0. } else { high })
                .collect();
            (format!("v{bit}"), levels)
        })
        .collect())
}

fn converter(deck: &LoadedDeck, opt: &Options) -> Result<Report> {
    let adc = match opt.get("--kind", "dac") {
        "dac" => false,
        "adc" => true,
        _ => return Err(Exit::Usage.error("--kind expects dac or adc")),
    };
    let columns = drive_columns(deck, opt)?;
    let drives: Vec<_> = columns
        .iter()
        .map(|(name, levels)| dac::CodeDrive {
            source: name.as_str(),
            levels,
        })
        .collect();
    // Hold digital voltage waveforms only for the code sweep. The original
    // deck remains intact for the optional time-domain measurement.
    let mut base = deck.base.clone();
    for d in &drives {
        if deck
            .elements()
            .iter()
            .any(|e| e.kind == 'v' && e.name == d.source)
        {
            base.hold_voltage(d.source, d.levels[0])?;
        }
    }
    let c = deck.builder_from(&base)?.build()?;
    let pos = opt.get("--output", "out");
    let neg = opt.get("--output-neg", "0");
    let output = (node(&c, pos)?, node(&c, neg)?);
    let mut axes = vec![];
    for e in deck.elements() {
        match e.kind {
            'r' => axes.push((e.name.clone(), passive(e)?)),
            'm' => axes.extend(mos_axes(
                &e.name,
                c.mos1_instance(&e.name).ok_or("expected converter MOS1")?,
            )),
            'i' | 'v' if !drives.iter().any(|d| d.source == e.name) => {
                axes.push((e.name.clone(), dc(e)?))
            }
            'i' | 'v' | 'c' | 'e' | 'g' | 'f' | 'h' => (),
            _ => return Err(format!("unsupported converter device {}", e.name).into()),
        }
    }
    let axes: Vec<_> = opt
        .select(&axes)?
        .into_iter()
        .map(|i| axes[i].clone())
        .collect();
    // Unit scales leave physical derivatives unchanged. No mismatch
    // statistics are reported without a user-supplied process model.
    let parameters: Vec<_> = axes
        .iter()
        .map(|(name, _)| dac::Parameter {
            name: name.clone(),
            sigma: 1.,
        })
        .collect();
    let sweep = dac::ConverterSweep {
        bits: drives[0].levels.len().ilog2(),
        output,
        drives: &drives,
        parameters: &parameters,
        tie_tol: 0.,
    };
    let result = sweep.analyze(&c, opt.workers)?;
    let mut report = Report::new(axes);
    for (name, m) in [
        ("offset_v", result.offset),
        ("full_scale_v", result.full_scale),
        ("lsb_v", result.lsb),
    ] {
        report.add(name, "V", m.value, m.gradient);
    }
    sine_metrics(&mut report, &result.codes, adc)?;
    for (name, worst) in [
        ("worst_inl", result.worst_inl),
        ("worst_dnl", result.worst_dnl),
    ] {
        for active in worst.active {
            report
                .add(name, "LSB", worst.magnitude, active.gradient)
                .at("code", active.code)
                .at("sign", active.sign);
        }
    }
    for (k, code) in result.codes.into_iter().enumerate() {
        report
            .add("voltage", "V", code.voltage.value, code.voltage.gradient)
            .at("code", k);
        report
            .add("inl", "LSB", code.inl.value, code.inl.gradient)
            .at("code", k);
        if let Some(step) = code.dnl {
            report
                .add("dnl", "LSB", step.value, step.gradient)
                .at("code", k);
        }
    }
    if let Some(settle) = opt.flags.get("--settle") {
        if output.1 != GROUND {
            return Err(Exit::Usage.error("--settle requires a single-ended voltage output"));
        }
        settling(&mut report, deck, pos, settle, opt.workers)?;
    }
    Ok(report)
}

// Exact full-scale sine integral of the static staircase. A step at x
// in [-1,1] contributes acos(x)/pi to the mean and sqrt(1-x²)/pi to
// the cosine moment. DAC levels move, ADC transition thresholds move.
// Offset and gain cancel by working in endpoint-fitted LSBs.
fn sine_metrics(report: &mut Report, codes: &[dac::CodeMetrics], adc: bool) -> Result<()> {
    let n = codes.len() as f64;
    let size = report.axes.len();
    let (mut mean, mut second, mut cosine) = (0., 0., 0.);
    let mut derivatives = vec![[0.; 3]; size];
    for k in 1..codes.len() {
        let prev = &codes[k - 1].inl;
        let cur = &codes[k].inl;
        let y = k as f64;
        let (a, b, threshold) = if adc {
            if 1. + cur.value - prev.value <= 0. {
                return Err("ADC requires strictly increasing transition voltages".into());
            }
            (y - 1., y, y + cur.value)
        } else {
            (y - 1. + prev.value, y + cur.value, y)
        };
        let x = 2. * threshold / n - 1.;
        let s = (1. - x * x).sqrt();
        let weight = x.acos() / PI;
        mean += (b - a) * weight;
        second += (b * b - a * a) * weight;
        cosine += (b - a) * s / PI;
        for (i, [dm, ds, dc]) in derivatives.iter_mut().enumerate() {
            if adc {
                let dw = -2. * cur.gradient[i] / (n * PI * s);
                *dm += (b - a) * dw;
                *ds += (b * b - a * a) * dw;
                *dc += (b - a) * x * dw;
            } else {
                let (da, db) = (prev.gradient[i], cur.gradient[i]);
                *dm += (db - da) * weight;
                *ds += 2. * (b * db - a * da) * weight;
                *dc += (db - da) * s / PI;
            }
        }
    }
    let signal = 2. * cosine * cosine;
    let residual = second - mean * mean - signal;
    if signal <= 0. || residual <= 0. {
        return Err("unresolved converter sine power".into());
    }
    let sinad = 10. * (signal / residual).log10();
    let gradient: Vec<_> = derivatives
        .into_iter()
        .map(|[dm, ds, dc]| {
            let dp = 4. * cosine * dc;
            10. / LN_10 * (dp / signal - (ds - 2. * mean * dm - dp) / residual)
        })
        .collect();
    report.add(
        "enob",
        "bit",
        (sinad - 1.76) / 6.02,
        gradient.iter().map(|g| g / 6.02).collect(),
    );
    report.add("sinad_db", "dB", sinad, gradient);
    Ok(())
}

fn settling(
    report: &mut Report,
    deck: &LoadedDeck,
    output: &str,
    value: &str,
    workers: usize,
) -> Result<()> {
    use zams_solve::adjoint::{CrossingDirection, TransientParameter};
    use zams_solve::settling_adjoint::{settling_adjoint, Level, SettlingSpec};
    let fields = value.split(',').collect::<Vec<_>>();
    let [supply, input, trigger, start, target, eps] = fields.as_slice() else {
        return Err(Exit::Usage.error("expected --settle SUPPLY,INPUT,TRIGGER,START,TARGET,BAND"));
    };
    let (dt, stop) = deck.tran.ok_or("--settle requires .tran STEP STOP")?;
    let circuit = deck.circuit()?;
    let spec = SettlingSpec {
        supply: supply.to_string(),
        input: node(&circuit, input)?,
        output: node(&circuit, output)?,
        input_threshold: Level::Volts(scalar(trigger)?),
        input_direction: CrossingDirection::Either,
        start: Level::Volts(scalar(start)?),
        target: Level::Volts(scalar(target)?),
        eps_band: Level::Volts(scalar(eps)?),
        peak_tolerance: 0.,
    };
    // Keep the adjoint's fixed TR-BDF2 stages while honoring a tighter
    // integration ceiling than the requested output spacing.
    let config = deck.transient_config()?;
    let dt = dt.min(config.max_step);
    let cfg = zams_solve::Config {
        method: zams_solve::Method::TrBdf2,
        osdi_workers: workers,
        adaptive: false,
        initial_step: dt,
        max_step: dt,
        ..config
    };
    let params: Vec<_> = report
        .axes
        .iter()
        .map(|(name, _)| TransientParameter::Primitive(name.clone()))
        .collect();
    let mut sim = zams_solve::Simulator::new(circuit, cfg, vec![], true)?;
    let step = settling_adjoint(&mut sim, stop, &spec, &params).map_err(outcome::execution)?;
    report.add("t_settle", "s", step.t_settle.value, step.t_settle.gradient);
    report.add(
        "slew_rate",
        "V/s",
        step.slew_rate.value,
        step.slew_rate.gradient,
    );
    report.add("t_pd", "s", step.t_pd.value, step.t_pd.gradient);
    Ok(())
}
