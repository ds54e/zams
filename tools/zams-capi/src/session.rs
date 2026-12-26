//! Mutable overrides are session-local. A successful source is the only
//! operation that replaces the immutable input snapshot.
#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::io::ErrorKind;
use std::path::Path;
use zams_cli::embedded::{AnalysisKind, Columns, Deck, Error};
use zams_cli::source_text::{canonicalize_input, read_input_text, MAX_SOURCE_BYTES};

pub(crate) struct Session {
    workers: usize,
    deck: Option<Box<Deck>>,
    params: BTreeMap<String, f64>,
    temp: Option<f64>,
}

impl Session {
    pub fn new(threads: u32) -> Result<Self, Error> {
        if !(1..=20).contains(&threads) {
            return Err(Error::Invalid("expected 1..20 workers".into()));
        }
        Ok(Self {
            workers: threads as usize,
            deck: None,
            params: BTreeMap::new(),
            temp: None,
        })
    }

    pub fn source(&mut self, text: &str, path: Option<&Path>) -> Result<(), Error> {
        let deck = Deck::parse_with_workers(text, path, self.workers)?;
        self.deck = Some(Box::new(deck));
        self.params.clear();
        self.temp = None;
        Ok(())
    }

    pub fn source_file(&mut self, path: &str) -> Result<(), Error> {
        let input_error = |e: std::io::Error| match e.kind() {
            ErrorKind::NotFound => Error::Missing(format!("{path}: {e}")),
            _ => Error::Parse(format!("{path}: {e}")),
        };
        let path = canonicalize_input(Path::new(path)).map_err(input_error)?;
        let text = read_input_text(&path, MAX_SOURCE_BYTES).map_err(input_error)?;
        self.source(&text, Some(&path))
    }

    fn deck(&self) -> Result<&Deck, Error> {
        self.deck
            .as_deref()
            .ok_or_else(|| Error::Invalid("source a deck first".into()))
    }

    pub fn set_param(&mut self, name: &str, value: f64) -> Result<(), Error> {
        let mut next = self.params.clone();
        next.insert(name.to_ascii_lowercase(), value);
        self.deck()?.check_edits(&next, self.temp)?;
        self.params = next;
        Ok(())
    }

    pub fn set_temp(&mut self, temp: f64) -> Result<(), Error> {
        self.deck()?.check_edits(&self.params, Some(temp))?;
        self.temp = Some(temp);
        Ok(())
    }

    pub fn run(&self, kind: AnalysisKind) -> Result<Columns, Error> {
        self.deck()?
            .run(kind, self.workers, &self.params, self.temp)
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
