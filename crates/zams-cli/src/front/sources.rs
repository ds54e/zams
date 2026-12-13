//! Bind a source's DC component independently of its AC and transient clauses.
use super::{split, tokens, Result};
use std::collections::BTreeSet;

pub(crate) struct Sources {
    steps: BTreeSet<String>,
    pub(crate) use_waveform: bool,
}

impl Sources {
    pub(crate) fn new<'a>(lines: impl Iterator<Item = &'a str>, analysis: Option<&str>) -> Self {
        let mut steps = BTreeSet::new();
        for line in lines {
            let (cmd, args) = split(line);
            if !cmd.eq_ignore_ascii_case(".step") {
                continue;
            }
            let (first, rest) = split(args);
            let name = match first.to_ascii_lowercase().as_str() {
                "lin" | "oct" | "dec" => split(rest).0,
                _ => first,
            };
            // Explicit PARAM stays in the parameter namespace, even when
            // an independent source happens to have the same name.
            if name.starts_with(['v', 'V', 'i', 'I']) {
                steps.insert(name.to_ascii_lowercase());
            }
        }
        Self {
            steps,
            use_waveform: matches!(analysis, None | Some("tran" | "hb" | "hbmatch" | "envlp")),
        }
    }

    pub(crate) fn lower(&self, text: &str, top_level: bool) -> Result<Option<String>> {
        let (name, args) = split(text);
        if !name.starts_with(['v', 'V', 'i', 'I']) {
            return Ok(None);
        }
        let stepped = top_level && self.steps.contains(&name.to_ascii_lowercase());
        let fields = tokens(args)?;
        let pins = if fields.first().is_some_and(|s| s.starts_with('(')) {
            1
        } else {
            2
        };
        let Some(rhs) = fields.get(pins..) else {
            return Ok(None);
        };
        let is_wave = |word: &str| {
            let keyword = word.split_once('(').map_or(word, |(k, _)| k);
            ["pulse", "sin", "pwl", "exp", "am", "sffm"]
                .iter()
                .any(|k| keyword.eq_ignore_ascii_case(k))
        };
        // Grouped expressions stay intact. A top-level assignment starts
        // the trailing instance options, independent of the selected clause.
        let options = rhs
            .windows(2)
            .position(|w| w[1] == "=")
            .unwrap_or(rhs.len());
        let (rhs, modifiers) = rhs.split_at(options);
        let mut components = rhs.to_vec();
        let mut ac = Vec::new();
        if let Some(i) = rhs.iter().position(|word| word.eq_ignore_ascii_case("ac")) {
            let end = rhs[i + 1..]
                .iter()
                .position(|word| is_wave(word) || word.eq_ignore_ascii_case("dc"))
                .map_or(rhs.len(), |n| i + 1 + n);
            ac.extend(components.drain(i..end));
        }
        let wave = components.iter().position(|word| is_wave(word));
        let (dc, transient) = match wave {
            Some(0) => {
                let end = components
                    .iter()
                    .position(|word| word.eq_ignore_ascii_case("dc"))
                    .unwrap_or(components.len());
                (&components[end..], &components[..end])
            }
            _ => components.split_at(wave.unwrap_or(components.len())),
        };
        if !stepped && (dc.is_empty() || transient.is_empty()) {
            return Ok(None);
        }
        let dc = match dc {
            [keyword, rest @ ..] if keyword.eq_ignore_ascii_case("dc") => rest,
            _ => dc,
        };
        if !stepped {
            if dc.is_empty() {
                return Err("missing DC source value".into());
            }
            crate::expr::Expr::parse(&dc.join(" "))?;
        }
        // The solver accepts one time-domain source and an optional AC phasor.
        // Keep the selected expression in its original scope for evaluation.
        let bias;
        let selected = if self.use_waveform && !transient.is_empty() {
            transient
        } else if stepped {
            bias = format!("{{{name}}}");
            &[bias.as_str()][..]
        } else {
            dc
        };
        Ok(Some(format!(
            "{name} {} {}",
            fields[..pins].join(" "),
            selected
                .iter()
                .chain(&ac)
                .chain(modifiers)
                .copied()
                .collect::<Vec<_>>()
                .join(" ")
        )))
    }
}
