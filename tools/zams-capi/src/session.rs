//! Mutable overrides are session-local. A successful source is the only
//! operation that replaces the immutable input snapshot.
#![forbid(unsafe_code)]

use crate::{
    ffi::builtin_builder,
    invalid, plot, sensitivity,
    transient::{Input, Noise, Trace},
};
use std::collections::{BTreeMap, BTreeSet};
use std::io::{ErrorKind, Read};
use std::path::Path;
use std::sync::Arc;
use zams_solve::{SpiceDeck, SpiceTemplate};

pub(crate) const MAX_SOURCE_BYTES: u64 = 1024 * 1024 * 1024;

pub(crate) use zams_batch::embedded::{AnalysisKind, Columns, Error};

struct Deck {
    // Closed, title-normalized input for independent cold parsing. Includes
    // are expanded before this snapshot is made, even on a cache hit.
    source: String,
    parsed: Parsed,
}

enum Parsed {
    Solver {
        template: Arc<SpiceTemplate>,
        saves: Vec<String>,
        parameters: BTreeSet<String>,
    },
    Batch(Box<zams_batch::embedded::Deck>),
}

pub(crate) struct Session {
    workers: usize,
    deck: Option<Arc<Deck>>,
    // The solver treats temperature as a parameter named "temp".
    params: BTreeMap<String, f64>,
}

// Keep input reads outside elaboration. This also snapshots nested includes,
// so no call after source can reopen an external file.
fn read_file(path: &Path, budget: u64) -> Result<String, Error> {
    let io = |e: std::io::Error| {
        let msg = format!("{}: {e}", path.display());
        if e.kind() == ErrorKind::NotFound {
            Error::Missing(msg)
        } else {
            Error::Parse(msg)
        }
    };
    let check = |meta: std::fs::Metadata| {
        if !meta.is_file() || meta.len() > budget {
            return Err(invalid("expected a bounded regular SPICE file"));
        }
        Ok(())
    };
    check(path.metadata().map_err(io)?)?;
    let input = std::fs::File::open(path).map_err(io)?;
    check(input.metadata().map_err(io)?)?;
    let mut text = String::new();
    input
        .take(budget + 1)
        .read_to_string(&mut text)
        .map_err(io)?;
    Ok(text)
}

fn cards(
    text: &str,
    parent: Option<&Path>,
    depth: usize,
    budget: &mut u64,
    out: &mut Vec<String>,
) -> Result<(), Error> {
    *budget = budget
        .checked_sub(text.len() as u64)
        .ok_or_else(|| invalid("input too large"))?;
    if text.bytes().any(|b| matches!(b,0..=8 | 14..=31 | 127)) {
        return Err(invalid("binary control character in SPICE input"));
    }
    let mut logical: Vec<String> = vec![];
    for (i, line) in text
        .trim_start_matches('\u{feff}')
        .split(['\n', '\r'])
        .enumerate()
    {
        let line = line.split([';', '$']).next().unwrap_or_default().trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        if line
            .split_whitespace()
            .next()
            .is_some_and(|cmd| cmd.eq_ignore_ascii_case(".control"))
        {
            return Err(Error::Unsupported(
                ".control is unavailable in embedded sessions".into(),
            ));
        }
        if i == 0 && depth == 0 {
            continue;
        }
        if let Some(tail) = line.strip_prefix('+') {
            let prev = logical
                .last_mut()
                .ok_or_else(|| invalid("orphan continuation"))?;
            prev.push(' ');
            prev.push_str(tail);
        } else {
            logical.push(line.to_owned());
        }
    }
    for line in logical {
        let (cmd, args) = line.split_once(char::is_whitespace).unwrap_or((&line, ""));
        let cmd = cmd.to_ascii_lowercase();
        match cmd.as_str() {
            ".end" => break,
            ".include" | ".inc" => {
                let dir = parent.ok_or_else(|| {
                    Error::Unsupported("in-memory SPICE cannot include files".into())
                })?;
                if depth >= 64 {
                    return Err(invalid("include depth exceeded"));
                }
                let path = dir.join(args.trim().trim_matches(['"', '\'']));
                let include = read_file(&path, *budget)?;
                cards(&include, path.parent(), depth + 1, budget, out)?;
            }
            ".lib" | "pre_osdi" | ".dspf_include" | ".vec" | "include" | "simulator"
            | ".control" | ".sens" | ".tf" | ".stb" | ".four" => {
                return Err(Error::Unsupported(format!(
                    "unsupported embedded input: {cmd}"
                )))
            }
            _ if cmd.starts_with(['i', 'v'])
                && args.to_ascii_lowercase().contains("file")
                && args.to_ascii_lowercase().contains("pwl") =>
            {
                return Err(Error::Unsupported("external PWL file".into()))
            }
            _ => out.push(line),
        }
    }
    Ok(())
}

type SweepPoint = (BTreeMap<String, f64>, SpiceDeck);

fn sweep<'a>(
    template: &'a SpiceTemplate,
    params: &'a BTreeMap<String, f64>,
) -> Result<impl ExactSizeIterator<Item = Result<SweepPoint, Error>> + 'a, Error> {
    let parse = |e: zams_api::AmsError| Error::Parse(e.to_string());
    let points = template.sweep_with_parameters(params).map_err(parse)?;
    if points.len() > 1_000_000 {
        return Err(invalid("too many sweep points"));
    }
    Ok(points.map(move |p| p.map_err(parse)))
}

pub(crate) fn single_point(
    template: &SpiceTemplate,
    params: &BTreeMap<String, f64>,
    message: &str,
) -> Result<SpiceDeck, Error> {
    let mut points = sweep(template, params)?;
    if points.len() != 1 {
        return Err(Error::Unsupported(message.into()));
    }
    Ok(points.next().unwrap()?.1)
}

fn parameter_name(name: &str, value: f64) -> Result<String, Error> {
    if name.is_empty() || !value.is_finite() || zams_solve::expr::identifier_len(name) != name.len()
    {
        return Err(invalid("expected parameter identifier and finite value"));
    }
    let name = name.to_ascii_lowercase();
    if matches!(name.as_str(), "temp" | "temper") && value <= -273.15 {
        return Err(invalid("invalid temperature"));
    }
    Ok(name)
}

// A session retains overrides between calls. Do not let map order decide
// which spelling wins when the caller edits the same temperature twice.
fn set_override(params: &mut BTreeMap<String, f64>, name: String, value: f64) {
    match name.as_str() {
        "temp" => params.remove("temper"),
        "temper" => params.remove("temp"),
        _ => None,
    };
    params.insert(name, value);
}

fn compare(kind: AnalysisKind, actual: &Columns, cold: &Columns) -> Result<(), Error> {
    let mismatch =
        |detail: String| Error::Solve(format!("verify_cold {kind:?} mismatch: {detail}"));
    if actual.len() != cold.len() {
        return Err(mismatch(format!(
            "{} columns, cold has {}",
            actual.len(),
            cold.len()
        )));
    }
    for (index, ((name, values), (other, reference))) in actual.iter().zip(cold).enumerate() {
        if name != other {
            return Err(mismatch(format!(
                "column {index} is {name:?}, cold has {other:?}"
            )));
        }
        if values.len() != reference.len() {
            return Err(mismatch(format!(
                "{name:?} has {} rows, cold has {}",
                values.len(),
                reference.len()
            )));
        }
        for (row, (a, b)) in values.iter().zip(reference).enumerate() {
            if a.to_bits() != b.to_bits() {
                return Err(mismatch(format!(
                    "column {index} {name:?} row {row}: {:#018x}, cold {:#018x} (0 ULP required)",
                    a.to_bits(),
                    b.to_bits()
                )));
            }
        }
    }
    Ok(())
}

impl Session {
    pub fn new(threads: usize) -> Result<Self, Error> {
        if !(1..=20).contains(&threads) {
            return Err(invalid("expected 1..20 workers"));
        }
        Ok(Self {
            workers: threads,
            deck: None,
            params: BTreeMap::new(),
        })
    }

    pub fn clone_with_workers(&self, threads: usize) -> Result<Self, Error> {
        let mut copy = Self::new(threads)?;
        copy.deck = Some(Arc::clone(self.deck()?));
        copy.params = self.params.clone();
        Ok(copy)
    }

    pub fn source(&mut self, text: &str, path: Option<&Path>) -> Result<(), Error> {
        if text.trim().is_empty() {
            return Err(invalid("expected nonempty SPICE text"));
        }
        let mut lines = vec![];
        let mut budget = MAX_SOURCE_BYTES;
        cards(
            text,
            path.and_then(Path::parent),
            0,
            &mut budget,
            &mut lines,
        )?;
        // Build one compact copy, without a second deck-sized join buffer.
        let bytes = lines.iter().map(|line| line.len() + 1).sum::<usize>();
        let mut source = String::with_capacity("embedded\n.end".len() + bytes);
        source.push_str("embedded\n");
        for line in &lines {
            source.push_str(line);
            source.push('\n');
        }
        source.push_str(".end");
        if self.deck.as_ref().is_some_and(|deck| deck.source == source) {
            self.params.clear();
            return Ok(());
        }
        // The batch planner binds checks to the matching analysis and
        // evaluates them on solver steps, independently of the saved grid.
        let parsed = if lines.iter().any(|line| {
            line.split_whitespace().next().is_some_and(|cmd| {
                [".sp", ".noise", ".assert", ".biaschk", ".meas", ".measure"]
                    .iter()
                    .any(|card| cmd.eq_ignore_ascii_case(card))
            })
        }) {
            let batch =
                zams_batch::embedded::Deck::parse_with_workers(&source, None, self.workers)?;
            Parsed::Batch(Box::new(batch))
        } else {
            Self::solver_deck(lines)?
        };
        self.deck = Some(Arc::new(Deck { source, parsed }));
        self.params.clear();
        Ok(())
    }

    fn solver_deck(mut lines: Vec<String>) -> Result<Parsed, Error> {
        let mut saves = vec![];
        let mut has_noise = false;
        // Let the solver elaborate .trannoise expressions alongside ordinary
        // options, before applying the same checks as a typed noise call.
        for line in &mut lines {
            let mut fields = line.split_whitespace();
            if !fields
                .next()
                .is_some_and(|cmd| cmd.eq_ignore_ascii_case(".trannoise"))
            {
                continue;
            }
            if has_noise {
                return Err(invalid("duplicate .trannoise"));
            }
            has_noise = true;
            let mut options = BTreeMap::new();
            for field in fields {
                let (name, value) = field
                    .split_once('=')
                    .ok_or_else(|| invalid("expected .trannoise key=value"))?;
                let key = name.to_ascii_lowercase();
                let key = key.strip_prefix("noise").unwrap_or(&key).to_owned();
                if value.is_empty() || options.insert(key, value).is_some() {
                    return Err(invalid("missing or duplicate .trannoise value"));
                }
            }
            if options.is_empty() {
                return Err(invalid("empty .trannoise"));
            }
            let args = options
                .into_iter()
                .map(|(k, v)| format!("trannoise_{k}={v}"))
                .collect::<Vec<_>>();
            *line = format!(".options {}", args.join(" "));
        }
        lines.retain(|line| {
            let mut words = line.split_whitespace();
            match words
                .next()
                .unwrap_or_default()
                .to_ascii_lowercase()
                .as_str()
            {
                ".save" | ".probe" | ".print" => {
                    saves.extend(words.map(str::to_ascii_lowercase));
                    false
                }
                _ => true,
            }
        });
        if lines.is_empty() {
            return Err(Error::Parse("no SPICE cards after the title".into()));
        }
        let template = SpiceTemplate::from_stream(lines.into_iter().map(|line| (line, None)))
            .map_err(|e| Error::Parse(e.to_string()))?;
        if template.grid().point_count() > 1_000_000 {
            return Err(invalid("too many sweep points"));
        }
        let deck = template.point(0).map_err(|e| Error::Parse(e.to_string()))?;
        Self::validate_point(&deck, &saves)?;
        Ok(Parsed::Solver {
            template: Arc::new(template),
            saves,
            parameters: deck.parameters.into_keys().collect(),
        })
    }

    fn validate_point(deck: &SpiceDeck, saves: &[String]) -> Result<(), Error> {
        if let Some(noise) = Noise::from_options(deck)? {
            let (_, stop) = deck.tran.ok_or_else(|| invalid("noise requires .tran"))?;
            let mut cfg = deck
                .transient_config()
                .map_err(|e| invalid(e.to_string()))?;
            noise.apply(deck, stop, &mut cfg)?;
        }
        let circuit = builtin_builder(deck)?
            .build()
            .map_err(|e| Error::Parse(e.to_string()))?;
        plot::probes(&circuit, saves)?;
        Ok(())
    }

    pub fn source_file(&mut self, path: &str) -> Result<(), Error> {
        let path = Path::new(path);
        if path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("scs"))
        {
            return Err(Error::Unsupported("expected a SPICE deck".into()));
        }
        let text = read_file(path, MAX_SOURCE_BYTES)?;
        self.source(&text, Some(path))
    }

    fn deck(&self) -> Result<&Arc<Deck>, Error> {
        self.deck
            .as_ref()
            .ok_or_else(|| invalid("source a deck first"))
    }

    pub fn set_param(&mut self, name: &str, value: f64) -> Result<(), Error> {
        let deck = self.deck()?;
        let name = parameter_name(name, value)?;
        match &deck.parsed {
            Parsed::Batch(batch) => {
                batch.check_edits(&BTreeMap::from([(name.clone(), value)]), None)?;
            }
            Parsed::Solver { parameters, .. } => {
                if !parameters.contains(&name) {
                    return Err(Error::Missing(format!("unknown parameter {name}")));
                }
            }
        }
        set_override(&mut self.params, name, value);
        Ok(())
    }

    pub fn set_temp(&mut self, temp: f64) -> Result<(), Error> {
        self.deck()?;
        if !temp.is_finite() || temp <= -273.15 {
            return Err(invalid("invalid temperature"));
        }
        set_override(&mut self.params, "temp".into(), temp);
        Ok(())
    }

    pub fn patch_param(&mut self, name: &str, value: f64) -> Result<(), Error> {
        self.patch_params(&[(name, value)])
    }

    /// Validate the final combination, never an intermediate edit. No live
    /// circuit, solver state or partial override survives a failed patch.
    pub fn patch_params(&mut self, edits: &[(&str, f64)]) -> Result<(), Error> {
        let deck = self.deck()?;
        if edits.is_empty() {
            return Ok(());
        }
        let mut candidate = self.params.clone();
        let mut seen = BTreeSet::new();
        for &(name, value) in edits {
            let key = parameter_name(name, value)?;
            let axis = if key == "temper" { "temp" } else { &key };
            if !seen.insert(axis.to_owned()) {
                return Err(invalid(format!("duplicate parameter {name}")));
            }
            set_override(&mut candidate, key, value);
        }
        match &deck.parsed {
            Parsed::Batch(batch) => {
                let temp = candidate.remove("temp");
                batch.validate_edits(self.workers, &candidate, temp)?;
                if let Some(t) = temp {
                    candidate.insert("temp".into(), t);
                }
            }
            Parsed::Solver {
                template,
                saves,
                parameters,
            } => {
                if let Some(name) = seen
                    .iter()
                    .find(|k| *k != "temp" && !parameters.contains(*k))
                {
                    return Err(Error::Missing(format!("unknown parameter {name}")));
                }
                for point in sweep(template, &candidate)? {
                    Self::validate_point(&point?.1, saves)?;
                }
            }
        }
        self.params = candidate;
        Ok(())
    }

    fn cold(&self) -> Result<Self, Error> {
        let mut cold = Self::new(self.workers)?;
        cold.source(&self.deck()?.source, None)?;
        cold.params = self.params.clone();
        Ok(cold)
    }

    pub fn eval(&self, kind: AnalysisKind, verify_cold: bool) -> Result<Columns, Error> {
        let result = self.run(kind)?;
        if verify_cold {
            compare(kind, &result, &self.cold()?.run(kind)?)?;
        }
        Ok(result)
    }

    pub fn eval_tran_noise(&self, noise: Noise, verify_cold: bool) -> Result<Trace, Error> {
        let trace = self.transient()?.run(Some(noise), None)?;
        if verify_cold {
            let cold = self.cold()?.transient()?.run(Some(noise), None)?;
            compare(AnalysisKind::Tran, &trace.columns, &cold.columns)?;
        }
        Ok(trace)
    }

    pub fn op_sens(&self, probe: &str, names: &[&str]) -> Result<Columns, Error> {
        let deck = self.deck()?;
        let Parsed::Solver { template, .. } = &deck.parsed else {
            return Err(Error::Unsupported(
                "OP sensitivity requires a deck without .sp, .noise, assertions or measurements"
                    .into(),
            ));
        };
        let bias = single_point(
            template,
            &self.params,
            "OP sensitivity requires a single deck point",
        )?;
        sensitivity::op(&bias, &deck.source, self.workers, probe, names)
    }

    pub fn run(&self, kind: AnalysisKind) -> Result<Columns, Error> {
        let (template, saves) = match &self.deck()?.parsed {
            Parsed::Batch(batch) => {
                let mut params = self.params.clone();
                let temp = params.remove("temp");
                return batch.run(kind, self.workers, &params, temp);
            }
            Parsed::Solver {
                template, saves, ..
            } => (template, saves),
        };
        let mut columns = vec![];
        for point in sweep(template, &self.params)? {
            let (axes, d) = point?;
            plot::append(&mut columns, &d, saves, axes, kind, self.workers)?;
        }
        Ok(columns)
    }

    pub fn transient(&self) -> Result<Input, Error> {
        let Parsed::Solver { template, .. } = &self.deck()?.parsed else {
            return Err(Error::Unsupported(
                "typed transients require a deck without .sp, .noise, assertions or measurements"
                    .into(),
            ));
        };
        Input::new(template.clone(), self.params.clone(), self.workers)
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sessions_can_move_between_threads() {
        fn send<T: Send>() {}
        send::<Session>();
    }

    #[test]
    fn sibling_temperatures_bind_expressions_and_devices() -> Result<(), Error> {
        let circuit = "* sibling temperatures
.options temp=125
.subckt cell a b tj=27
.options temp={tj}
I1 0 a 1m
R1 a 0 {1k*(1+.01*(temper-27))}
I2 0 b 1m
R2 b 0 1k tc1=.01
.ends
X1 a1 b1 cell tj=50
X2 a2 b2 cell tj=77
.op
.save v(a1) v(b1) v(a2) v(b2)
.end";
        for card in [".options temp={tj}", ".temp {tj}"] {
            let mut session = Session::new(1)?;
            session.source(&circuit.replace(".options temp={tj}", card), None)?;
            let op = AnalysisKind::Op;
            let one = session.eval(op, true)?;
            compare(op, &one, &session.clone_with_workers(4)?.eval(op, true)?)?;
            for (a, b, expected) in [(0, 1, 1.23), (2, 3, 1.5)] {
                assert_eq!(one[a].1, one[b].1);
                assert!((one[a].1[0] - expected).abs() < 1e-14, "{one:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn step_cannot_capture_a_swept_temperature() -> Result<(), Error> {
        for axes in [
            ".temp 27 77\n.step param x list {temper}",
            ".step param x list {TeMpEr}\n.temp 27 77",
            ".step param temper list 27 77\n.step param x list {reading}",
        ] {
            let mut session = Session::new(1)?;
            let src = format!("axes\n.param reading={{temper+1}}\n{axes}\nV1 out 0 {{x}}\n.save v(out)\n.op\n.end");
            let err = session.source(&src, None).unwrap_err();
            assert!(matches!(err, Error::Parse(_)), "{err}");
            assert!(
                err.to_string().contains(".step") && err.to_string().contains("temper"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn session_edits_rebind_sweep_coordinates_and_values() -> Result<(), Error> {
        let mut session = Session::new(1)?;
        let op = AnalysisKind::Op;
        let check = |s: &Session, axes: &[(&str, &[f64])], expected: &[f64]| -> Result<(), Error> {
            let result = s.eval(op, true)?;
            for workers in [4, 8] {
                compare(op, &result, &s.clone_with_workers(workers)?.eval(op, true)?)?;
            }
            assert_eq!(result.len(), axes.len() + 1, "{result:?}");
            for ((label, values), &(name, coords)) in result.iter().zip(axes) {
                assert_eq!(label, name);
                assert_eq!(values, coords);
            }
            let (label, values) = result.last().unwrap();
            assert_eq!(label, "v(out)");
            assert_eq!(values.len(), expected.len());
            for (v, want) in values.iter().zip(expected) {
                assert!((v - want).abs() < 1e-14, "{result:?}");
            }
            Ok(())
        };
        let deck = "divider
.param q=1k r=1 t0=77
V1 in 0 1
R1 in out 1k
R2 out 0 {r}
.save v(out)
.step param r list {q} {2*q}
.op
.end";
        session.source(deck, None)?;
        check(&session, &[("r", &[1000., 2000.])], &[0.5, 2. / 3.])?;
        session.patch_param("q", 2000.)?;
        check(&session, &[("r", &[2000., 4000.])], &[2. / 3., 0.8])?;
        session.set_param("r", 5000.)?;
        check(&session, &[], &[5. / 6.])?;

        let range = deck.replace("list {q} {2*q}", "1k {q} 1k\n.temp 27 77");
        session.source(&range, None)?;
        session.patch_params(&[("q", 3000.), ("temp", 27.)])?;
        assert!(session.patch_param("q", 0.).is_err());
        check(
            &session,
            &[("r", &[1000., 2000., 3000.])],
            &[0.5, 2. / 3., 0.75],
        )?;

        let temp = deck
            .replace("{r}", "1k tc1=0.01")
            .replace(".step param r list {q} {2*q}", ".temp {t0} {t0+50}");
        session.source(&temp, None)?;
        session.set_param("t0", 27.)?;
        check(&session, &[("temp", &[27., 77.])], &[0.5, 0.6])?;
        session.set_temp(50.)?;
        check(&session, &[], &[1.23 / 2.23])?;
        Ok(())
    }

    #[test]
    fn successive_temperature_edits_replace_the_grid_and_each_other() -> Result<(), Error> {
        let mut session = Session::new(1)?;
        session.source(
            "sweep\n.param temper=50\n.temp 27 77\nV1 out 0 {temper}\n.save v(out)\n.op\n.end",
            None,
        )?;
        let read = |s: &Session| -> Result<Vec<f64>, Error> {
            Ok(s.eval(AnalysisKind::Op, true)?.pop().unwrap().1)
        };
        assert_eq!(read(&session)?, [27., 77.]);
        session.set_param("temper", 125.)?;
        assert_eq!(read(&session)?, [125.]);
        session.set_temp(35.)?;
        assert_eq!(read(&session)?, [35.]);
        session.patch_param("temper", 60.)?;
        assert_eq!(read(&session)?, [60.]);
        for edits in [
            [("temp", 35.), ("temper", 60.)],
            [("TeMpEr", 60.), ("TEMP", 35.)],
        ] {
            assert!(matches!(
                session.patch_params(&edits),
                Err(Error::Invalid(message)) if message.contains("duplicate parameter")
            ));
            assert_eq!(read(&session)?, [60.]);
        }
        Ok(())
    }

    #[test]
    fn dc_temperature_option_survives_node_names_and_expression_binding() -> Result<(), Error> {
        for (node, resistor) in [
            ("temper", "1k tc1=.01"),
            ("temperature_out", "1k tc1=.01"),
            ("out", "1k tc1=.01 ; temper appears only in this comment"),
            ("out", "'1k*(1+.01*(temper-27))'"),
        ] {
            let mut session = Session::new(1)?;
            session.source(
                &format!(
                    "divider\nV1 in 0 1\nR1 in {node} 1k\nR2 {node} 0 {resistor}\n\
                     .options tnom=27 TEMP = 125\n.dc V1 1 1 1\n.save v({node})\n.end"
                ),
                None,
            )?;
            let dc = AnalysisKind::Dc;
            let one = session.eval(dc, true)?;
            let four = session.clone_with_workers(4)?.eval(dc, true)?;
            compare(dc, &one, &four)?;
            assert_eq!(one[1].0, format!("v({node})"));
            assert!((one[1].1[0] - 1980. / 2980.).abs() < 1e-14);
            session.set_temp(27.)?;
            assert_eq!(session.eval(dc, true)?[1].1, [0.5]);
        }
        Ok(())
    }

    #[test]
    fn unresolved_measurement_fails_only_the_selected_analysis() -> Result<(), Error> {
        let mut session = Session::new(1)?;
        session.source(
            "divider\nV1 in 0 DC 1 AC 1\nR1 in out 1k\nR2 out 0 1k\n.save v(out)\n\
             .dc V1 0 1 0.1\n.MEASURE dc cross when v(out)=0.7\n.noise v(out) V1 lin 2 1k 2k\n.end",
            None,
        )?;
        let error = session.eval(AnalysisKind::Dc, true).unwrap_err();
        assert!(matches!(error, Error::Solve(_)));
        assert!(error
            .to_string()
            .contains("measurement cross did not resolve"));
        let noise = session.eval(AnalysisKind::Noise, true)?;
        assert_eq!(noise[0].1, [1000., 2000.]);
        Ok(())
    }

    #[test]
    fn verification_rejects_one_ulp_before_publishing() -> Result<(), Error> {
        let mut session = Session::new(1)?;
        session.source("bias\nV1 x 0 1\nR1 x 0 1k\n.save v(x)\n.end", None)?;
        // Simulate a stale parsed deck whose closed source differs by one ULP.
        let deck = session
            .deck
            .as_mut()
            .and_then(Arc::get_mut)
            .expect("unique source for fault injection");
        deck.source = deck.source.replace("V1 x 0 1", "V1 x 0 1.0000000000000002");
        assert_eq!(session.eval(AnalysisKind::Op, false)?[0].1, [1.]);
        let err = session.eval(AnalysisKind::Op, true).unwrap_err();
        assert!(matches!(err, Error::Solve(_)));
        for detail in [
            "verify_cold",
            "v(x)",
            "row 0",
            "0x3ff0000000000000",
            "0x3ff0000000000001",
        ] {
            assert!(err.to_string().contains(detail), "{err}");
        }
        Ok(())
    }

    #[test]
    fn verification_checks_metadata_axes_and_signed_zero() {
        let axis = ("frequency_hz".into(), vec![1., 2.]);
        let signal = ("v(out)".into(), vec![0., 1.]);
        let actual = vec![axis.clone(), signal.clone()];
        for other in [
            vec![axis.clone()],
            vec![signal.clone(), axis.clone()],
            vec![axis.clone(), ("v(out)".into(), vec![0.])],
            vec![("frequency_hz".into(), vec![1., 2.1]), signal],
            vec![axis, ("v(out)".into(), vec![-0., 1.])],
        ] {
            assert!(matches!(
                compare(AnalysisKind::Ac, &actual, &other),
                Err(Error::Solve(_))
            ));
        }
    }

    #[test]
    fn patch_validates_the_whole_transaction_before_commit() -> Result<(), Error> {
        let mut session = Session::new(1)?;
        session.source(
            "divider\n.param a=3 b=2\nV1 in 0 1\nR1 in out {1k/(a-b)}\nR2 out 0 1k\n.save v(out)\n.end",
            None,
        )?;
        session.patch_params(&[("a", 4.), ("temp", 35.)])?;
        let previous = session.params.clone();
        let before = session.eval(AnalysisKind::Op, true)?;
        for edits in [
            &[("a", 2.)][..],
            &[("a", 5.), ("B", 5.)],
            &[("A", 5.), ("a", 6.)],
            &[("a", 6.), ("absent", 1.)],
            &[("a", 7.), ("b", f64::NAN)],
            &[("a", 8.), ("temp", -273.15)],
        ] {
            assert!(session.patch_params(edits).is_err());
            assert_eq!(session.params, previous);
            compare(AnalysisKind::Op, &before, &session.run(AnalysisKind::Op)?)?;
        }
        // The first edit alone would divide by zero.
        session.patch_params(&[("A", 2.), ("b", 1.)])?;
        assert_ne!(before, session.eval(AnalysisKind::Op, true)?);
        Ok(())
    }

    #[test]
    fn verified_patches_on_parsed_deck_hits_and_misses() -> Result<(), Error> {
        use AnalysisKind::*;
        let mut session = Session::new(1)?;
        for (circuit, kinds) in [
            (
                "V1 in 0 dc 1 ac 1\nR1 in out {r}\nR2 out 0 1k\nC1 out 0 1n\n.save v(out)\n\
                 .dc V1 0 1 0.5\n.ac lin 3 1k 3k\n.tran 1n 3n",
                &[Op, Dc, Ac, Tran][..],
            ),
            (
                "P1 a 0\nP2 b 0\nRa a 0 {r}\nRb b 0 {r}\nRs a b 37.5\n.sp lin 3 1k 3k 0",
                &[Sp],
            ),
            (
                "I1 0 out ac 1\nR1 out 0 {r}\n.noise v(out) I1 lin 3 1k 3k",
                &[Noise],
            ),
        ] {
            for step in 0..100 {
                let source = format!("test\n  \n.param r={}\n{circuit}\n\n.end", 120 + step / 2);
                let prev = session.deck.clone();
                session.source(&source, None)?;
                let deck = session.deck()?;
                let hit = prev.is_some_and(|p| Arc::ptr_eq(&p, deck));
                assert_eq!(hit, step % 2 == 1);
                assert!(session.params.is_empty());
                assert!(!Arc::ptr_eq(deck, session.cold()?.deck()?));
                session.patch_param("R", 150. + f64::from(step) / 7.)?;
                for &kind in kinds {
                    let result = session.eval(kind, true)?;
                    assert!(!result.is_empty() && result.iter().all(|(_, v)| !v.is_empty()));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn clones_share_only_the_loaded_deck() -> Result<(), Error> {
        let mut parent = Session::new(1)?;
        assert!(matches!(
            parent.clone_with_workers(1),
            Err(Error::Invalid(_))
        ));
        parent.source(
            "divider\n.param top=1k\nV1 in 0 2\nR1 in out {top*(1+0.01*(temper-27))}\nR2 out 0 1k\n.save v(out)\n.end",
            None,
        )?;
        parent.set_param("top", 2000.)?;
        parent.set_temp(37.)?;
        let mut a = parent.clone_with_workers(2)?;
        let b = parent.clone_with_workers(4)?;
        assert_eq!((parent.workers, a.workers, b.workers), (1, 2, 4));
        assert!(Arc::ptr_eq(parent.deck()?, a.deck()?));
        assert!(Arc::ptr_eq(a.deck()?, b.deck()?));
        let read =
            |s: &Session| -> Result<u64, Error> { Ok(s.run(AnalysisKind::Op)?[0].1[0].to_bits()) };
        let before = read(&parent)?;
        assert_eq!(before, read(&a)?);
        assert_eq!(before, read(&b)?);
        a.set_param("top", 3000.)?;
        let changed = read(&a)?;
        assert_ne!(before, changed);
        a.set_temp(-10.)?;
        assert_ne!(changed, read(&a)?);
        assert_eq!(before, read(&parent)?);
        drop(parent);
        assert_eq!(before, read(&b)?);
        Ok(())
    }

    #[test]
    fn rf_clone_reuses_validated_cards_across_budgets() -> Result<(), Error> {
        let mut parent = Session::new(1)?;
        parent.source(
            "pad\nP1 a 0\nP2 b 0\nRa a 0 150\nRb b 0 150\nRs a b 37.5\n.sp lin 257 1k 1meg 0\n.end",
            None,
        )?;
        for invalid in [0, 21, usize::MAX] {
            assert!(matches!(
                parent.clone_with_workers(invalid),
                Err(Error::Invalid(_))
            ));
        }
        let one = parent.run(AnalysisKind::Sp)?;
        assert_eq!(one.len(), 25);
        for workers in [2, 4] {
            let child = parent.clone_with_workers(workers)?;
            assert!(Arc::ptr_eq(parent.deck()?, child.deck()?));
            let other = child.run(AnalysisKind::Sp)?;
            assert_eq!(other.len(), one.len());
            for ((x, a), (y, b)) in one.iter().zip(other) {
                assert_eq!(*x, y);
                assert!(a
                    .iter()
                    .copied()
                    .map(f64::to_bits)
                    .eq(b.into_iter().map(f64::to_bits)));
            }
        }
        Ok(())
    }

    #[test]
    fn op_matches_native_solver() -> Result<(), Box<dyn std::error::Error>> {
        let circuit = "V1 in 0 2\nR1 in out 1k\nR2 out 0 3k";
        let native = zams_solve::parse_netlist(circuit)?;
        let x: Result<_, zams_api::AmsError> = native.dc(0., &zams_solve::linear::Backend::Auto);
        let mut session = Session::new(1)?;
        session.source(&format!("divider\n{circuit}\n.op\n.end"), None)?;
        let columns = session.run(AnalysisKind::Op)?;
        let (_, values) = columns.iter().find(|(name, _)| name == "v(out)").unwrap();
        assert_eq!(
            values[0].to_bits(),
            x?[native.node("out").unwrap().0].to_bits()
        );
        Ok(())
    }
}
