//! In-process SPICE batch execution. Keep parsed cards, never a live circuit,
//! operating point, control VM, CLI invocation or output destination.
use super::{
    Analysis, BatchPlan, Cards, Directive, Exit, FileKind, Options, Plot, RawAnalysis, Report,
};
use crate::{cards, deck::apply_overrides, front, source_text, Result};
use std::collections::BTreeMap;
use std::path::Path;
use zams_solve::SpiceLine;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AnalysisKind {
    Op,
    Dc,
    Tran,
    Ac,
    Sp,
    Noise,
}

#[derive(Debug)]
pub enum Error {
    Invalid(String),
    Unsupported(String),
    Parse(String),
    Solve(String),
    Missing(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Invalid(s)
            | Self::Unsupported(s)
            | Self::Parse(s)
            | Self::Solve(s)
            | Self::Missing(s) => f.write_str(s),
        }
    }
}

impl std::error::Error for Error {}

impl From<Box<dyn std::error::Error>> for Error {
    fn from(error: Box<dyn std::error::Error>) -> Self {
        match error.downcast::<Self>() {
            Ok(error) => *error,
            Err(error) if error.is::<zams_api::support::Refusal>() => {
                Self::Unsupported(error.to_string())
            }
            Err(error) => Self::Parse(error.to_string()),
        }
    }
}

type Outcome<T> = std::result::Result<T, Error>;
pub type Columns = Vec<(String, Vec<f64>)>;

// Check physical cards before even parsing a control block. An invalid command
// or a conditional must not change its status or execute part of the block.
pub(crate) fn check_source(text: &str, file: bool) -> Result<()> {
    if crate::deck::binary_text(text) {
        return Err(Error::Invalid("binary control character in SPICE input".into()).into());
    }
    for raw in text.lines() {
        let (cmd, args) = cards::split(cards::physical_card(raw, None));
        if cmd.eq_ignore_ascii_case(".control") {
            return Err(
                Error::Unsupported(".control is unavailable in embedded sessions".into()).into(),
            );
        }
        if matches!(
            cards::lowercase(cmd).as_ref(),
            "simulator" | "pre_osdi" | ".dspf_include" | ".vec" | ".lib"
        ) || (!file && (cards::is_include(cmd) || cards::is_bare_include(cmd, args)))
        {
            return Err(Error::Unsupported(format!("unsupported embedded input: {cmd}")).into());
        }
    }
    Ok(())
}

// Run after parameter substitution and conditional selection for every point.
// No circuit may reach a model loader or silently change its external inputs.
pub(crate) fn check_dependencies(deck: &zams_solve::SpiceDeck, rf: &crate::rf::Deck) -> Result<()> {
    if !deck.libraries.is_empty()
        || !rf.nports.is_empty()
        || !crate::pdk::required_engines(deck).is_empty()
    {
        return Err(
            Error::Unsupported("external models and networks require the CLI".into()).into(),
        );
    }
    // Match the batch solver's restriction during validation as well.
    if rf.mixed_mode || rf.noise == Some(true) {
        return Err(
            Error::Unsupported("use zams sp for mixed-mode and noise parameters".into()).into(),
        );
    }
    Ok(())
}

pub struct Deck {
    cards: Cards,
}

fn options(workers: usize) -> Outcome<Options> {
    #[cfg(not(target_os = "linux"))]
    zams_osdi::set_staging_directory(std::env::temp_dir());

    if !(1..=256).contains(&workers) {
        return Err(Error::Invalid("expected 1..256 workers".into()));
    }
    Ok(Options {
        workers: Some(workers),
        ..Default::default()
    })
}

impl Deck {
    /// A path permits eager, file-relative includes. Text alone is self-contained.
    pub fn parse(text: &str, path: Option<&Path>) -> Outcome<Self> {
        Self::parse_with_workers(text, path, 1)
    }

    /// Validate the snapshot within the calling session's worker budget.
    pub fn parse_with_workers(text: &str, path: Option<&Path>, workers: usize) -> Outcome<Self> {
        let mut opts = options(workers)?;
        opts.validate = true;
        if text.trim().is_empty() {
            return Err(Error::Invalid("expected nonempty SPICE text".into()));
        }
        let text = source_text::SourceText::decode(text.as_bytes().to_vec());
        check_source(&text, path.is_some())?;
        let path = path.unwrap_or(Path::new("<memory>.sp"));
        if path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("scs"))
        {
            return Err(Error::Unsupported("expected a SPICE deck".into()));
        }
        let mut cards = Cards::snapshot(path, text)?;
        if cards.control.present
            || !cards.control_blocks.is_empty()
            || cards.defer_controls
            || !cards.waves.is_empty()
            || !cards.spectre.is_empty()
            || !cards.stitches.is_empty()
        {
            return Err(Error::Unsupported(
                "expected SPICE without control blocks or deferred file inputs".into(),
            ));
        }
        if cards.lines.is_empty() {
            return Err(Error::Parse("no SPICE cards after the title".into()));
        }
        if !cards
            .lines
            .iter()
            .any(|l| matches!(Directive::line(&l.text), Directive::Execute(_)))
        {
            cards.insert_base(op_card());
        }
        let deck = Self { cards };
        let mut plan = BatchPlan::build(deck.fresh(), &opts)?;
        if plan.search.is_some()
            || plan.steps.iter().any(|s| {
                !matches!(
                    s.analysis,
                    Analysis::Op
                        | Analysis::Dc
                        | Analysis::Tran
                        | Analysis::Ac
                        | Analysis::Sp
                        | Analysis::Noise
                )
            })
        {
            return Err(Error::Unsupported(
                "expected .op, .dc, .tran, .ac, .sp or .noise".into(),
            ));
        }
        plan.execute(&mut Report::new("batch"), &mut Vec::new())?;
        Ok(deck)
    }

    fn fresh(&self) -> Cards {
        let c = &self.cards;
        // Keep this literal exhaustive. New reader state needs an explicit
        // decision about whether it belongs to the snapshot or to one run.
        Cards {
            embedded: c.embedded,
            invocation: c.invocation,
            analysis: c.analysis.clone(),
            title: c.title.clone(),
            lines: c.lines.clone(),
            saves: c.saves.clone(),
            stream_rc: c.stream_rc,
            rc_runs: c.rc_runs.clone(),
            inputs: c.inputs.clone(),
            preloaded: c.preloaded.clone(),
            replay: c.replay.clone(),
            // Per-run state and features excluded by the SPICE reader above.
            stitched: Default::default(),
            stitches: Vec::new(),
            sets: Vec::new(),
            scalar_temp_override: None,
            pending_overrides: None,
            sens_rc: None,
            view_errors: Vec::new(),
            cosim_config: None,
            draw_island: String::new(),
            rows: None,
            pending_tables: None,
            inventory_sweeps: false,
            alter_analysis: None,
            alter_case: None,
            op_sweep_cases: Default::default(),
            dc_replaced: false,
            scalar_dc: false,
            dc_resistor: None,
            source_override: None,
            check_ie_invariance: false,
            sampled_sources: Vec::new(),
            hb_spectrum: false,
            mismatch: Default::default(),
            meter_native_lines: false,
            waves: Default::default(),
            original_cards: Vec::new(),
            statistics: None,
            spectre: Vec::new(),
            spectre_batch: Vec::new(),
            spectre_templates: Vec::new(),
            batch_source: None,
            full_lines: Default::default(),
            mixed_functions: false,
            mixed_option_origins: Default::default(),
            option_warnings: Default::default(),
            control: Default::default(),
            batch_schedule: Default::default(),
            device_edits: BTreeMap::new(),
            model_edits: BTreeMap::new(),
            control_blocks: Vec::new(),
            defer_controls: false,
            control_sites: Default::default(),
            has_control_output: false,
            campaign_includes: None,
            include_paths: None,
        }
    }

    fn edited(
        &self,
        params: &BTreeMap<String, f64>,
        temp: Option<f64>,
        overrides: &mut BTreeMap<String, String>,
    ) -> Outcome<Cards> {
        let mut cards = self.fresh();
        for (name, value) in params {
            if !front::parameters::ordinary_parameter(name) || !value.is_finite() {
                return Err(Error::Invalid(
                    "expected a parameter identifier and finite value".into(),
                ));
            }
            crate::collect_override(overrides, "--set".into(), &format!("{name}={value:e}"))?;
        }
        if let Some(t) = temp {
            if !t.is_finite() || t <= -273.15 {
                return Err(Error::Invalid(
                    "temperature must be finite and above absolute zero".into(),
                ));
            }
            overrides.insert("--temp".into(), format!("{t:e}"));
        }
        apply_overrides(&mut cards, overrides)?;
        Ok(cards)
    }

    fn checked_cards(
        &self,
        params: &BTreeMap<String, f64>,
        temp: Option<f64>,
        overrides: &mut BTreeMap<String, String>,
    ) -> Outcome<Cards> {
        let cards = self.edited(params, temp, overrides)?;
        if !params.is_empty() {
            let known = front::island_parameters(&cards, 0)?;
            if let Some(name) = params.keys().find(|k| !known.contains(*k)) {
                return Err(Error::Missing(format!("unknown parameter {name:?}")));
            }
        }
        Ok(cards)
    }

    pub fn check_edits(&self, params: &BTreeMap<String, f64>, temp: Option<f64>) -> Outcome<()> {
        self.checked_cards(params, temp, &mut BTreeMap::new())?;
        Ok(())
    }

    /// Validate the complete candidate, including dependencies selected by
    /// conditionals at each point. Validation builds circuits without solving.
    pub fn validate_edits(
        &self,
        workers: usize,
        params: &BTreeMap<String, f64>,
        temp: Option<f64>,
    ) -> Outcome<()> {
        let mut opts = options(workers)?;
        opts.validate = true;
        let cards = self.checked_cards(params, temp, &mut opts.overrides)?;
        let mut plan = BatchPlan::build(cards, &opts)?;
        plan.execute(&mut Report::new("batch"), &mut Vec::new())?;
        Ok(())
    }

    pub fn run(
        &self,
        kind: AnalysisKind,
        workers: usize,
        params: &BTreeMap<String, f64>,
        temp: Option<f64>,
    ) -> Outcome<Columns> {
        let mut opts = options(workers)?;
        let kind = match kind {
            AnalysisKind::Op => Analysis::Op,
            AnalysisKind::Dc => Analysis::Dc,
            AnalysisKind::Tran => Analysis::Tran,
            AnalysisKind::Ac => Analysis::Ac,
            AnalysisKind::Sp => Analysis::Sp,
            AnalysisKind::Noise => Analysis::Noise,
        };
        let mut cards = self.edited(params, temp, &mut opts.overrides)?;
        if kind == Analysis::Op
            && !cards
                .lines
                .iter()
                .any(|l| matches!(Directive::line(&l.text), Directive::Execute(Analysis::Op)))
        {
            cards.insert_base(op_card());
        }
        // Request the CLI's full numeric plot. Only publish() opens output
        // paths and this entry point never calls it.
        opts.output.push((FileKind::Npy, Default::default()));
        let mut plan = BatchPlan::build(cards, &opts)?;
        let mut selected = plan
            .steps
            .iter()
            .enumerate()
            .filter(|(_, s)| s.analysis == kind);
        let (index, _) = selected
            .next()
            .ok_or_else(|| Error::Missing(format!("missing .{} analysis", kind.name())))?;
        if selected.next().is_some() {
            return Err(Error::Unsupported(format!(
                "ambiguous .{} analysis",
                kind.name()
            )));
        }
        let lines = std::mem::take(&mut plan.cards.lines);
        let mut plots = Vec::new();
        let mut report = Report::new("batch");
        plan.execute_step(
            super::StepRun::full(index),
            &lines,
            &mut report,
            &mut plots,
            None,
        )
        .map_err(|e| {
            if plan.failure == Exit::Exec {
                Error::Solve(e.to_string())
            } else {
                Error::from(e)
            }
        })?;
        if !report.diagnostics.is_empty() {
            return Err(Error::Solve(report.diagnostics.join("\n")));
        }
        columns(plots)
    }
}

fn op_card() -> SpiceLine {
    SpiceLine {
        text: ".op".into(),
        source: None,
    }
}

// Match the control VM's integrated noise. Each interval interpolates a
// power law on log-log axes, with a linear fallback at zero.
fn noise_power([lo, hi]: [f64; 2], a: f64, b: f64) -> f64 {
    if hi == lo {
        return 0.;
    }
    if lo <= 0. || a <= 0. || b <= 0. || a == b {
        return (hi - lo) * a.midpoint(b);
    }
    let ratio = (hi / lo).ln();
    let exponent = 1. + (b / a).ln() / ratio;
    if exponent.abs() < 1e-10 {
        a * lo * ratio
    } else {
        a * lo * (exponent * ratio).exp_m1() / exponent
    }
}

fn column_names(plot: &Plot) -> Vec<String> {
    if matches!(plot.analysis, RawAnalysis::Sp(_)) {
        let mut names = vec!["frequency_hz".into()];
        for label in &plot.labels {
            names.extend([format!("{label}_re"), format!("{label}_im")]);
        }
        return names;
    }
    let mut labels = plot.columns();
    if matches!(plot.analysis, RawAnalysis::Noise { .. }) {
        labels.extend(["onoise_total".into(), "inoise_total".into()]);
    }
    labels
}

fn columns(plots: Vec<Plot>) -> Outcome<Columns> {
    let first = plots
        .first()
        .ok_or_else(|| Error::Solve("no samples".into()))?;
    let labels = column_names(first);
    let mut axes: Vec<_> = first.coordinates.keys().cloned().collect();
    let keys = axes.clone();
    crate::analysis::qualify_axes(&labels, &mut axes);
    let mut count = 0;
    for plot in &plots {
        if column_names(plot) != labels || plot.coordinates.keys().ne(keys.iter()) {
            return Err(Error::Unsupported("mixed plot schemas".into()));
        }
        // Plot::rows uses chunks_exact. Reject a partial final row before it
        // can disappear, then check the expanded real/imag width before zip.
        let width = plot.axes().len() + plot.labels.len();
        if width == 0 || plot.samples.is_empty() || !plot.samples.len().is_multiple_of(width) {
            return Err(Error::Solve("incomplete plot row".into()));
        }
        count += plot.samples.len() / width;
    }
    let mut columns: Columns = axes
        .into_iter()
        .chain(labels.iter().cloned())
        .map(|name| (name, Vec::with_capacity(count)))
        .collect();
    for plot in plots {
        let noise = matches!(plot.analysis, RawAnalysis::Noise { .. });
        let expected = labels.len() - if noise { 2 } else { 0 };
        let coords: Vec<_> = plot.coordinates.values().copied().collect();
        let mut previous: Option<[f64; 3]> = None;
        let mut power = [0.; 2];
        plot.numeric_rows(|row| {
            if row.len() != expected {
                return Err(Error::Solve(format!(
                    "plot column count mismatch: expected {expected}, got {}",
                    row.len()
                ))
                .into());
            }
            let mut vectors = columns.iter_mut();
            for (&value, (_, vector)) in coords.iter().chain(row).zip(&mut vectors) {
                vector.push(value);
            }
            if noise {
                let &[hz, output, input] = row else {
                    return Err("invalid noise spectrum".into());
                };
                if let Some([lo, a, b]) = previous {
                    power[0] += noise_power([lo, hz], a, output);
                    power[1] += noise_power([lo, hz], b, input);
                }
                previous = Some([hz, output, input]);
                // Cumulative RMS starts afresh at each sweep point.
                for ((_, vector), total) in vectors.zip(power) {
                    vector.push(total.sqrt());
                }
            }
            Ok(())
        })?;
    }
    Ok(columns)
}

#[test]
fn embedded_rejects_malformed_sp_rows() {
    use super::Sample::{Complex, Real};
    let plot = |samples| Plot {
        file: Default::default(),
        kind: FileKind::Npy,
        append: false,
        control_case: None,
        title: String::new(),
        analysis: RawAnalysis::Sp(1),
        dc_label: None,
        encoding: super::Encoding::Binary,
        labels: vec!["s_1_1".into()],
        nodes: vec![],
        bias: None,
        values: vec![],
        coordinates: BTreeMap::new(),
        samples,
        data: None,
        custom: None,
    };
    for samples in [
        vec![Real(1.), Complex(2., 3.), Real(4.)],
        vec![Real(1.), Real(2.)],
        vec![Complex(1., 0.), Complex(2., 3.)],
    ] {
        assert!(matches!(columns(vec![plot(samples)]), Err(Error::Solve(_))));
    }
}

#[test]
fn embedded_repeated_frequency_adds_zero_noise_power() {
    assert_eq!(noise_power([1e3, 1e3], 1e-18, 2e-18), 0.);
    assert_eq!(noise_power([1e3, 1e3], 2e-18, 1e-18), 0.);
}

#[test]
fn embedded_rejects_resolved_external_engines() -> Result<()> {
    let source = "MOS\nM1 d g 0 0 nch l=1u w=2u\n.model nch nmos level=54\n.op\n.end";
    let mut deck = zams_solve::parse_spice_str(source, None)?;
    assert!(!crate::pdk::required_engines(&deck).is_empty());
    assert!(matches!(
        Deck::parse(source, None),
        Err(Error::Unsupported(_))
    ));

    // The parser requires a model for M1. Remove it after parsing to check
    // that the instance alone currently selects no engine.
    assert!(deck.models.remove("nch").is_some());
    assert!(crate::pdk::required_engines(&deck).is_empty());
    Ok(())
}

#[test]
fn embedded_rf_refuses_external_inputs_before_loading() -> Result<()> {
    for (kind, cards) in [
        (AnalysisKind::Sp, "P1 a 0\nP2 b 0\n.sp lin 3 1k 3k 0"),
        (
            AnalysisKind::Noise,
            "V1 a 0 ac 1\n.noise v(b) V1 lin 3 1k 3k",
        ),
    ] {
        let deck =
            |extra: &str| format!("RF\n.param ext=0\nRa a b 50\nRb b 0 50\n{extra}\n{cards}\n.end");
        for path in [None, Some(Path::new("rf.sp"))] {
            assert!(matches!(
                Deck::parse(&deck(".lib absent.lib tt"), path),
                Err(Error::Unsupported(_))
            ));
        }
        let model = "M1 b a 0 0 nch l=1u w=2u\n.model nch nmos level=54";
        assert!(matches!(
            Deck::parse(&deck(model), None),
            Err(Error::Unsupported(_))
        ));
        let network = ".if (ext>0)\nYload b 0 nport file=\"absent.s1p\"\n.endif";
        let parsed = Deck::parse(&deck(network), None)?;
        assert!(matches!(
            parsed.run(kind, 1, &BTreeMap::from([("ext".into(), 1.)]), None),
            Err(Error::Unsupported(_))
        ));
        parsed.run(kind, 1, &BTreeMap::new(), None)?;
    }
    Ok(())
}

#[test]
fn embedded_integrates_each_noise_curve_independently() -> Result<()> {
    let deck = Deck::parse(
        "noise\n.param r=1k\nI1 0 out ac 1\nR1 out 0 {r}\n.step param r list 1k 2k\n.noise v(out) I1 lin 3 1k 3k\n.end",
        None,
    )?;
    let columns: BTreeMap<_, _> = deck
        .run(AnalysisKind::Noise, 1, &BTreeMap::new(), None)?
        .into_iter()
        .collect();
    assert_eq!(
        columns["frequency_hz"],
        [1000., 2000., 3000., 1000., 2000., 3000.]
    );
    for (spectrum, integrated) in [
        ("output_psd", "onoise_total"),
        ("input_psd", "inoise_total"),
    ] {
        for start in [0, 3] {
            assert_eq!(columns[integrated][start], 0.);
            let rms = (2000. * columns[spectrum][start]).sqrt();
            assert!(rms > 0.);
            assert_eq!(columns[integrated][start + 2], rms);
        }
    }
    // Unit 1/f noise integrates to ln(f2/f1).
    assert_eq!(noise_power([1., 10.], 1., 0.1), 10f64.ln());
    Ok(())
}
