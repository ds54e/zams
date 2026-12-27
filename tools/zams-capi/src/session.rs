//! Mutable overrides are session-local. A successful source is the only
//! operation that replaces the immutable input snapshot.
#![forbid(unsafe_code)]

use crate::{
    ffi::builtin_builder,
    invalid, plot,
    transient::{Input, Noise},
};
use std::collections::BTreeMap;
use std::io::{ErrorKind, Read};
use std::path::Path;
use std::sync::Arc;
use zams_solve::{SpiceDeck, SpiceTemplate};

pub(crate) const MAX_SOURCE_BYTES: u64 = 1024 * 1024 * 1024;

pub(crate) use zams_batch::embedded::{AnalysisKind, Columns, Error};

enum Deck {
    Solver {
        template: Arc<SpiceTemplate>,
        saves: Vec<String>,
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
        let line = line.split([';', '$']).next().unwrap().trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        if line
            .split_whitespace()
            .next()
            .unwrap()
            .eq_ignore_ascii_case(".control")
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

pub(crate) fn point(
    template: &SpiceTemplate,
    index: usize,
    params: &BTreeMap<String, f64>,
) -> Result<SpiceDeck, Error> {
    let values: Vec<_> = params.iter().map(|(k, &v)| (k.as_str(), v)).collect();
    template
        .point_with_parameters(index, &values)
        .map_err(|e| Error::Parse(e.to_string()))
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
        let deck = if lines.iter().any(|line| {
            let cmd = line.split_whitespace().next().unwrap();
            cmd.eq_ignore_ascii_case(".sp") || cmd.eq_ignore_ascii_case(".noise")
        }) {
            // Includes have already been read under the shared input budget.
            // Use this closed snapshot even if an include changes on disk.
            let text = format!("embedded\n{}\n.end", lines.join("\n"));
            let batch = zams_batch::embedded::Deck::parse_with_workers(&text, None, self.workers)?;
            Deck::Batch(Box::new(batch))
        } else {
            Self::solver_deck(lines)?
        };
        self.deck = Some(Arc::new(deck));
        self.params.clear();
        Ok(())
    }

    fn solver_deck(mut lines: Vec<String>) -> Result<Deck, Error> {
        let mut saves = vec![];
        let mut has_temp = false;
        let mut has_noise = false;
        // Let the solver elaborate .trannoise expressions alongside ordinary
        // options, before applying the same checks as a typed noise call.
        for line in &mut lines {
            let mut fields = line.split_whitespace();
            if !fields.next().unwrap().eq_ignore_ascii_case(".trannoise") {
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
            match words.next().unwrap().to_ascii_lowercase().as_str() {
                ".save" | ".probe" | ".print" => {
                    saves.extend(words.map(str::to_ascii_lowercase));
                    false
                }
                ".temp" => {
                    has_temp = true;
                    true
                }
                _ => true,
            }
        });
        if lines.is_empty() {
            return Err(Error::Parse("no SPICE cards after the title".into()));
        }
        if lines
            .iter()
            .any(|s| s.to_ascii_lowercase().contains("temper"))
        {
            if !has_temp {
                lines.push(".temp 27".into());
            }
            lines.push(".param temper={temp}".into());
        }
        let template = SpiceTemplate::from_stream(lines.into_iter().map(|line| (line, None)))
            .map_err(|e| Error::Parse(e.to_string()))?;
        if template.grid().point_count() > 1_000_000 {
            return Err(invalid("too many sweep points"));
        }
        let deck = template.point(0).map_err(|e| Error::Parse(e.to_string()))?;
        if let Some(noise) = Noise::from_options(&deck)? {
            let (_, stop) = deck.tran.ok_or_else(|| invalid("noise requires .tran"))?;
            let mut cfg = deck
                .transient_config()
                .map_err(|e| invalid(e.to_string()))?;
            noise.apply(&deck, stop, &mut cfg)?;
        }
        let circuit = builtin_builder(&deck)?
            .build()
            .map_err(|e| Error::Parse(e.to_string()))?;
        plot::probes(&circuit, &saves)?;
        Ok(Deck::Solver {
            template: Arc::new(template),
            saves,
        })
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
        if !value.is_finite() || zams_solve::expr::identifier_len(name) != name.len() {
            return Err(invalid("expected parameter identifier and finite value"));
        }
        let name = name.to_ascii_lowercase();
        if name == "temp" && value <= -273.15 {
            return Err(invalid("invalid temperature"));
        }
        match deck.as_ref() {
            Deck::Batch(batch) => {
                batch.check_edits(&BTreeMap::from([(name.clone(), value)]), None)?;
            }
            Deck::Solver { template, .. } => {
                if !template
                    .point(0)
                    .map_err(|e| Error::Parse(e.to_string()))?
                    .parameters
                    .contains_key(&name)
                {
                    return Err(Error::Missing(format!("unknown parameter {name}")));
                }
            }
        }
        self.params.insert(name, value);
        Ok(())
    }

    pub fn set_temp(&mut self, temp: f64) -> Result<(), Error> {
        self.deck()?;
        if !temp.is_finite() || temp <= -273.15 {
            return Err(invalid("invalid temperature"));
        }
        self.params.insert("temp".into(), temp);
        Ok(())
    }

    pub fn run(&self, kind: AnalysisKind) -> Result<Columns, Error> {
        let (template, saves) = match self.deck()?.as_ref() {
            Deck::Batch(batch) => {
                let mut params = self.params.clone();
                let temp = params.remove("temp");
                return batch.run(kind, self.workers, &params, temp);
            }
            Deck::Solver { template, saves } => (template, saves),
        };
        let grid = template.grid();
        let mut columns = vec![];
        for i in 0..grid.point_count() {
            let d = point(template, i, &self.params)?;
            let axes = grid
                .coordinates(i)
                .map_err(|e| Error::Parse(e.to_string()))?;
            plot::append(&mut columns, &d, saves, axes, kind, self.workers)?;
        }
        Ok(columns)
    }

    pub fn transient(&self) -> Result<Input, Error> {
        let Deck::Solver { template, .. } = self.deck()?.as_ref() else {
            return Err(Error::Unsupported(
                "typed transients require a deck without .sp or .noise".into(),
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
