//! Attach CLI syntax hints to the selected analysis, after parameter binding.
//! Counting raw operands would misread ungrouped arithmetic and stepped values.
use super::{comma_fields, located, split, Result, SpiceLine};
use std::io::Write as _;
use zams_api::AmsError;

const INCREMENT: &str = "use a nonzero increment from START toward STOP (positive for ascending, negative for descending)";
pub(crate) const DISTO: &str =
    "unsupported .disto analysis, use .tran with .four FREQ PROBE for harmonic distortion";

pub(crate) fn multiple(kind: &str) -> String {
    format!("multiple .{kind} analysis cards require separate plots. Use zams DECK or zams -b DECK to run them in order")
}

// A standalone command consumes a single sweep. Batch execution schedules
// each occurrence separately. Check the selected cards before lowering them
// into the solver, after guards, .alter replacement and control plot selection.
#[derive(Clone, Copy, Default)]
pub(crate) struct Single {
    kind: Option<&'static str>,
    seen: bool,
}

impl Single {
    pub(crate) fn requested(cards: &super::Cards) -> Self {
        if cards.invocation.sequential {
            return Self::default();
        }
        let kind = match cards.analysis.as_deref() {
            Some("dc" | "dcmatch") => "dc",
            Some("ac" | "acmatch") => "ac",
            Some("xf") => "xf",
            Some("tran") => "tran",
            Some("stb") => "stb",
            _ => return Self::default(),
        };
        // A standalone .dc data=TABLE has already become one .op per row.
        let seen = kind == "dc" && cards.rows.as_ref().is_some_and(|r| r.standalone_dc_table);
        Self {
            kind: Some(kind),
            seen,
        }
    }

    pub(crate) fn with_xf(mut self, has_xf: bool) -> Self {
        // XF borrows the AC sweep only in the absence of a dedicated grid.
        if self.kind == Some("xf") && !has_xf {
            self.kind = Some("ac");
        }
        self
    }

    pub(crate) fn check(
        &mut self,
        cmd: &str,
        origin: Option<&zams_solve::SourceLine>,
    ) -> std::result::Result<(), String> {
        if let Some(name) = cmd.strip_prefix('.') {
            self.check_kind(name, origin)?;
        }
        Ok(())
    }

    pub(crate) fn check_kind(
        &mut self,
        name: &str,
        origin: Option<&zams_solve::SourceLine>,
    ) -> std::result::Result<(), String> {
        if let Some(kind) = self.kind.filter(|k| name.eq_ignore_ascii_case(k)) {
            if self.seen {
                return Err(super::located_at(origin, multiple(kind)));
            }
            self.seen = true;
        }
        Ok(())
    }
}

// Xschem decks sometimes use the singular spelling as a display flag.
// Strip only the bare flag, preserving real savecurrents assignments.
pub(crate) fn compat_options(line: &mut SpiceLine) -> Result<()> {
    use crate::cards::vocabulary::{spice, Disposition, Scope};
    let (cmd, args) = split(&line.text);
    if !(cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options")) {
        return Ok(());
    }
    let fields = comma_fields(args).map_err(|e| located(line, e))?;
    let mut keep = Vec::new();
    for (i, field) in fields.iter().enumerate() {
        if spice(&field.to_ascii_lowercase(), Scope::Option) == Some(Disposition::BareFlag)
            && keep.last() != Some(&"=")
            && fields.get(i + 1) != Some(&"=")
        {
            continue;
        }
        keep.push(*field);
    }
    if keep.len() != fields.len() {
        let _ = writeln!(std::io::stderr(), "warning: {}", located(line, "ignoring .option savecurrent for compatibility, use .option savecurrents to select branch currents"));
        line.text = format!("{cmd} {}", keep.join(" "));
    }
    Ok(())
}

fn syntax(cmd: &str) -> Option<&'static str> {
    Some(match cmd {
        ".ac" | "ac" => ".ac LIN|DEC|OCT COUNT START STOP",
        ".tran" => ".tran TSTEP TSTOP [TSTART [TMAX]] [UIC]",
        ".dc" => ".dc SOURCE START STOP INCREMENT [SOURCE2 START STOP INCREMENT] or .dc SOURCE LIST VALUE ...",
        ".tf" => ".tf V(out[,ref]) or I(branch) followed by the input source",
        ".sens" => ".sens V(out[,ref]) or I(branch) optionally followed by DC or AC LIN|DEC|OCT COUNT START STOP",
        ".stb" => ".stb PROBE LIN|DEC|OCT COUNT START STOP",
        _ => return None,
    })
}

// Grouping errors happen before the solver attaches the card's source.
// Check only selected, top-level analyses, leaving unused definitions alone.
pub(crate) fn check(line: &SpiceLine, cmd: &str, args: &str) -> Result<()> {
    if !cmd.starts_with('.') {
        return Ok(());
    }
    let cmd = super::lowercase(cmd);
    match cmd.as_ref() {
        ".disto" => return Err(located(line, DISTO).into()),
        ".op" if args.chars().any(|c| c != ',' && !c.is_whitespace()) => {
            return Err(located(line, op_error(args)).into());
        }
        cmd => {
            if let Some(form) = syntax(cmd) {
                if args.contains(['(', ')', '{', '}', '\'', '"']) {
                    comma_fields(args)
                        .map_err(|e| located(line, format!("{cmd}: {e}, expected {form}")))?;
                }
            }
        }
    }
    Ok(())
}

fn op_error(args: &str) -> String {
    format!("unsupported .op arguments {args:?}, use .op without arguments")
}

pub(crate) fn diagnostic(error: AmsError) -> Box<dyn std::error::Error> {
    if let AmsError::ProtocolViolation(message) = &error {
        // The native expression parser already knows the active declaration
        // and its source. Explain the bad token only after it selects that card.
        if let Some((context, token)) = message.rsplit_once("expression syntax: invalid number ") {
            if let Err(reason) = zams_cli::numeric::parse_scale(token)
                .and_then(zams_cli::numeric::ParsedScale::unambiguous)
            {
                return format!("{context}invalid number {token}: {reason}").into();
            }
        }
        if let Some(detail) = analysis_error(message) {
            return detail.into();
        }
    }
    error.into()
}

fn analysis_error(message: &str) -> Option<String> {
    // The solver wraps card errors as "[file:line: ]command args: {error}".
    // Only translate that envelope, leaving device and parameter errors alone.
    let (origin, body) = message
        .match_indices(": ")
        .find(|(i, _)| {
            message[..*i]
                .rsplit_once(':')
                .is_some_and(|(_, n)| n.parse::<usize>().is_ok())
        })
        .map_or(("", message), |(i, _)| message.split_at(i + 2));
    // Grid construction precedes ordinary card evaluation. This includes
    // the .dc temp sweep lowered to a single .step by "why".
    if body == "invalid DC sweep" {
        return Some(format!("{origin}.step: invalid DC sweep, {INCREMENT}"));
    }
    // A grouped ternary can contain ": " too. Stop at the first separator
    // after a complete card so colons in the solver's reason stay intact.
    let (end, _) = body
        .match_indices(": ")
        .find(|(i, _)| comma_fields(&body[..*i]).is_ok())?;
    let (card, reason) = (&body[..end], &body[end + 2..]);
    let (cmd, args) = split(card);
    let detail = match (cmd, reason) {
        (".disto", _) => return Some(format!("{origin}{DISTO}")),
        (".op", _) => return Some(format!("{origin}{}", op_error(args))),
        (".ac" | "ac", _) if reason.starts_with("invalid AC point count") => {
            format!("{reason}, expected a positive integer point count")
        }
        (".ac" | "ac", _) if reason.starts_with("invalid AC frequency sweep") => {
            format!("{reason}, expected finite frequencies with 0 <= START <= STOP and positive START for DEC or OCT")
        }
        (".tran", _) if reason.starts_with("invalid transient window") => format!(
            "{reason}, expected {} with positive TSTEP and TMAX and 0 <= TSTART < TSTOP",
            syntax(cmd)?
        ),
        (".dc", "invalid DC sweep") => format!("{reason}, {INCREMENT}"),
        (".dc", "unrepresentable sweep size") => {
            format!("{reason}, increase the increment or reduce the sweep range")
        }
        (".dc", _)
            if super::dc_list_args(".dc", args).is_some_and(|(_, values)| values.is_empty()) =>
        {
            return Some(format!("{origin}expected at least one .dc list value"))
        }
        (_, "invalid SPICE statement" | "missing expression") => {
            format!("expected {}", syntax(cmd)?)
        }
        (".dc", _) => format!(
            "{reason}, expected {}. For a linear sweep, {INCREMENT}",
            syntax(cmd)?
        ),
        _ => format!("{reason}, expected {}", syntax(cmd)?),
    };
    Some(format!("{origin}{}: {detail}", card.trim_end()))
}

#[cfg(test)]
mod tests {
    use super::super::*;

    fn elaborate(cards: &Cards, index: usize) -> Result<SpiceDeck> {
        Ok(Template::new(cards, 0)?
            .elaborate(index, &mut BTreeSet::new())?
            .0)
    }

    fn check(card: &str, hints: &[&str]) -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("test.sp");
        let include = dir.0.join("analyses.inc");
        std::fs::write(
            &path,
            "analysis diagnostics\nV1 n 0 1\n.include analyses.inc\n.end",
        )?;
        std::fs::write(&include, format!(".op\n{card}"))?;
        let cards = Cards::load(&path)?;
        for result in [
            elaborate(&cards, 0),
            parse_spice_cards(&cards),
            parse_spice_file(&path),
        ] {
            let error = result.expect_err(card).to_string();
            assert!(
                error.starts_with(&format!("{}:2: ", include.display())),
                "{error}"
            );
            assert!(
                !error.contains("protocol violation") && !error.contains("invalid SPICE statement"),
                "{error}"
            );
            for hint in hints {
                assert!(error.contains(hint), "{card}: expected {hint:?} in {error}");
            }
        }
        Ok(())
    }

    #[test]
    fn unsupported_distortion_and_operating_point_options() -> Result<()> {
        check(
            ".DiStO dec 10 1 10k",
            &["unsupported .disto", ".tran", ".four"],
        )?;
        check(
            ".OP brief",
            &["unsupported .op", "brief", "without arguments"],
        )
    }

    #[test]
    fn missing_analysis_operands_show_the_card_syntax() -> Result<()> {
        for card in [".ac", ".ac dec", ".ac oct 3", ".AC lin 1 0"] {
            check(card, &[".ac LIN|DEC|OCT COUNT START STOP"])?;
        }
        for card in [".tran", ".TRAN 1n"] {
            check(card, &[".tran TSTEP TSTOP"])?;
        }
        for card in [
            ".dc",
            ".dc V1",
            ".dc V1 0",
            ".dc V1 0 1",
            ".dc V1 0 1 1 V2 0 1",
        ] {
            check(card, &[".dc SOURCE START STOP INCREMENT"])?;
        }
        check(".tf", &[".tf V(out", "input source"])?;
        check(".sens", &[".sens V(out", "DC or AC"])?;
        check(".stb", &[".stb PROBE", "COUNT START STOP"])?;
        check(".stb Vp lin", &["count", ".stb PROBE"])
    }

    #[test]
    fn dc_increment_must_advance_toward_stop_on_both_axes() -> Result<()> {
        for args in ["0 1 0", "2 2 -0", "0 1 -1m", "1 0 1m", "0 1 1 V2 1 0 1"] {
            check(
                &format!(".DC V1 {args}"),
                &[".dc V1", "nonzero increment", "toward STOP"],
            )?;
        }
        check(".dc V1 0 1 NaN", &["non-finite", "nonzero increment"])?;
        check(".dc V1 0 1 1e-30", &["increase the increment"])
    }

    #[test]
    fn zero_linear_step_is_located_even_with_equal_bounds() -> Result<()> {
        check(".step lin param x 1 1 0", &[".step", "nonzero increment"])
    }

    #[test]
    fn detailed_ac_errors_keep_solver_details_and_specific_hints() {
        for (card, reason, hint) in [
            (
                ".ac lin 0 1 10",
                "invalid AC point count: got 0",
                "a positive integer point count",
            ),
            (
                "ac dec 2 0 10",
                "invalid AC frequency sweep: START is zero",
                "finite frequencies with 0 <= START <= STOP and positive START for DEC or OCT",
            ),
            (
                ".ac lin {flag ? 1 : 0} 1 10",
                "invalid AC point count: got 0",
                "a positive integer point count",
            ),
        ] {
            for origin in ["", "test.sp:3: "] {
                let message = format!("{origin}{card}: {reason}");
                assert_eq!(
                    super::analysis_error(&message).unwrap(),
                    format!("{message}, expected {hint}")
                );
            }
        }
    }

    #[test]
    fn ac_scale_count_and_bounds() -> Result<()> {
        check(".ac log 1 1 2", &["LIN|DEC|OCT"])?;
        for args in ["lin 0", "oct 1.5", "dec -1"] {
            check(
                &format!(".ac {args} 1 10"),
                &["positive integer point count"],
            )?;
        }
        for args in ["lin 2 1", "dec 0 1", "oct -1 1"] {
            let (scale, bounds) = split(args);
            check(
                &format!(".ac {scale} 2 {bounds}"),
                &["START <= STOP", "positive START"],
            )?;
        }
        Ok(())
    }

    #[test]
    fn transient_window_and_optional_limits() -> Result<()> {
        for args in ["0 1", "1 0", "1 2 -1", "1 2 2", "1 2 0 0", "1 2 0 1 3"] {
            check(
                &format!(".tran {args}"),
                &[
                    "invalid transient window",
                    "positive TSTEP",
                    "TSTART < TSTOP",
                    "TMAX",
                ],
            )?;
        }
        Ok(())
    }

    #[test]
    fn malformed_expressions_and_empty_lists_keep_their_locations() -> Result<()> {
        check(".ac lin 1 {start 10", &["unclosed expression", ".ac LIN"])?;
        check(
            ".tran 1n 2n)",
            &["unmatched expression delimiter", ".tran TSTEP"],
        )?;
        check(".dc V1 0 1 {missing}", &["missing", "INCREMENT"])?;
        check(".dc V1 list", &["expected at least one .dc list value"])
    }

    #[test]
    fn control_commands_and_language_headers_keep_the_physical_line() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("mixed.sp");
        for (body, expected) in [
            (
                "control\n.control\nac lin 0 1 2\n.endc",
                "positive integer point count",
            ),
            ("simulator lang=spice\n.op\n.tran 1n", ".tran TSTEP TSTOP"),
            ("simulator lang=spice\n.op\n.disto", "unsupported .disto"),
            (
                "control\n.control\ndisto dec 5 1 10\n.endc",
                "unsupported .disto",
            ),
            (
                "simulator lang=spice\n.op\n.dc V1 1 0 1",
                "nonzero increment",
            ),
        ] {
            std::fs::write(&path, body)?;
            let err = Cards::load(&path)
                .and_then(|cards| elaborate(&cards, 0))
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("mixed.sp:3: ") && err.contains(expected),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn control_continuations_report_the_offending_physical_line() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("continuation.sp");
        for (body, line, expected) in [
            ("+ rise=1", 3, "unexpected .control continuation"),
            (
                "tran 1n \\",
                4,
                "dangling .control continuation before .endc",
            ),
            ("run\n.control", 4, "nested .control"),
            (
                "run\noption numdgt=6\n+ reltol=1e-4",
                4,
                "place options before run",
            ),
        ] {
            std::fs::write(
                &path,
                format!("continuations\n.CoNtRoL\n{body}\n.EnDc\n.end"),
            )?;
            let err = Cards::load(&path)
                .and_then(|cards| elaborate(&cards, 0))
                .unwrap_err()
                .to_string();
            assert!(
                err.contains(&format!("continuation.sp:{line}: ")) && err.contains(expected),
                "{body}: {err}"
            );
        }
        Ok(())
    }

    #[test]
    fn measurement_errors_keep_the_first_line_across_continuations() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("measure.sp");
        for (args, expected) in [
            ("avg v(n) from=3n\n+ to=2n", "invalid measurement interval"),
            (
                "when v(n)=0.5 rise=LAST\n+ fall=1",
                "only one RISE, FALL or CROSS",
            ),
            (
                "when v(n)=0.5\n+ cross=0",
                "positive crossing count or LAST",
            ),
            (
                "when v(n)=0.5 td=1n\n+ TD=2n",
                "duplicate crossing option td",
            ),
        ] {
            for (prefix, suffix) in [
                (".tran 1n 4n\n.meas", ""),
                (".control\ntran 1n 4n\nmeasure", "\n.endc"),
            ] {
                let line = 2 + prefix.lines().count();
                std::fs::write(
                    &path,
                    format!("measurements\nV1 n 0 1\n{prefix} tran sample {args}{suffix}\n.end"),
                )?;
                let cards = Cards::load(&path)?;
                let err = elaborate(&cards, 0).unwrap_err().to_string();
                assert!(
                    err.contains(&format!("measure.sp:{line}: ")) && err.contains(expected),
                    "{prefix} {args}: {err}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn only_selected_cards_and_bound_values_are_diagnosed() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("selected.sp");
        std::fs::write(
            &path,
            "point selection
V1 n 0 0
.step param delta list 1 0
.if 0
.disto
.op brief
.else
.dc V1 0 1
+ {delta}
.endif",
        )?;
        let cards = Cards::load(&path)?;
        assert_eq!(elaborate(&cards, 0)?.dc.unwrap().step, 1.);
        let error = elaborate(&cards, 1).unwrap_err().to_string();
        assert!(
            error.contains("selected.sp:8: .dc") && error.contains("nonzero increment"),
            "{error}"
        );
        Ok(())
    }

    #[test]
    fn multi_analysis_deck_preserves_grids_and_windows() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("multi.sp");
        std::fs::write(
            &path,
            "multiple analyses
.param size=2
V1 n 0 1 ac 1
V2 m 0 0
.OP
.dc V1 2 0 -1 V2 0 0 -1
.ac lin size + 1 0 2k
.tran 1n 10n 2n 500p
.tf v(n) V1
.noise v(n) V1 dec 1 1 10
.end",
        )?;
        let cards = Cards::load(&path)?;
        for deck in [
            elaborate(&cards, 0)?,
            parse_spice_cards(&cards)?,
            parse_spice_file(&path)?,
        ] {
            assert!(deck.op && deck.tf.is_some() && deck.noise.is_some());
            assert_eq!(deck.dc.as_ref().unwrap().values()?, [2., 1., 0.]);
            assert_eq!(deck.dc2.as_ref().unwrap().values()?, [0.]);
            assert_eq!(deck.ac.unwrap().frequencies()?, [0., 1000., 2000.]);
            assert_eq!(deck.tran, Some((1e-9, 1e-8)));
            assert_eq!(deck.tran_start, 2e-9);
            assert_eq!(deck.transient_config()?.max_step, 5e-10);
        }
        Ok(())
    }
}
