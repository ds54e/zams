//! SPICE batch commands shared by the plain and mixed-language readers.
use super::{append_continuation, lowercase, split, BTreeSet, IncludeSite};
use crate::Result;
use std::path::Path;
use zams_solve::{SourceLine, SpiceLine};

#[derive(Default)]
pub(crate) struct ControlBlock {
    pub cards: Vec<(String, SourceLine)>,
    pub(super) first_run: Option<usize>,
}

// Check order when replaying cached includes, in expanded deck order. Options
// become global cards, so applying a later edit would also change earlier runs.
#[derive(Default)]
pub(crate) struct ControlState {
    pub present: bool,
    started: bool,
}

impl ControlState {
    pub fn accept(&mut self, block: &ControlBlock) -> Result<()> {
        self.present = true;
        for (index, (card, origin)) in block.cards.iter().enumerate() {
            self.started |= block.first_run == Some(index);
            self.check_option(card, origin)?;
        }
        self.started |= block.first_run.is_some();
        Ok(())
    }

    fn check_option(&self, card: &str, origin: &SourceLine) -> Result<()> {
        if self.started && matches!(split(card).0, ".option" | ".options") {
            return Err(format!(
                "{origin}: unsupported .control command: {} (place options before run or an analysis)",
                &card[1..]
            ).into());
        }
        Ok(())
    }

    pub(crate) fn replay(&mut self, line: &SpiceLine) -> Result<()> {
        let (_, command) = split(&line.text);
        if matches!(command, "run" | "analysis") {
            self.started = true;
        } else if let Some(origin) = &line.source {
            self.check_option(command, origin)?;
        }
        Ok(())
    }
}

impl ControlBlock {
    // Keep option-order markers until guarded includes have been selected.
    pub(super) fn append(&self, lines: &mut Vec<SpiceLine>, sites: &mut BTreeSet<IncludeSite>) {
        for (i, (card, source)) in self.cards.iter().enumerate() {
            // Physical provenance survives row lowering, guard selection and
            // repeated expansion of the same include at different positions.
            if card == super::RUN
                || matches!(split(card).0, ".tran" | ".meas" | ".measure" | ".four")
            {
                sites.insert((source.file.clone(), source.line));
            }
            if self.first_run == Some(i) && card != super::RUN {
                lines.push(SpiceLine {
                    text: ".control analysis".into(),
                    source: Some(source.clone()),
                });
            }
            if matches!(split(card).0, ".option" | ".options") {
                lines.push(SpiceLine {
                    text: format!(".control {card}"),
                    source: Some(source.clone()),
                });
            }
            lines.push(SpiceLine {
                text: card.clone(),
                source: Some(source.clone()),
            });
        }
    }

    pub fn read<'a>(
        lines: &mut impl Iterator<Item = (usize, &'a str)>,
        opening: SourceLine,
        args: &str,
        dir: &Path,
    ) -> Result<Self> {
        let mut block = Self::default();
        let mut comments = Comments::default();
        if !comments.strip(args, &opening).trim().is_empty() {
            return Err(format!("{opening}: invalid .control {args}").into());
        }
        let mut pending = None::<(SourceLine, String)>;
        let mut continued = false;
        for (i, raw) in lines {
            let origin = SourceLine {
                file: opening.file.clone(),
                line: i + 1,
            };
            let clean = comments.strip(raw, &origin);
            let text = clean.trim();
            if text.is_empty() {
                continue;
            }
            let (cmd, args) = split(text);
            let end = cmd.eq_ignore_ascii_case(".endc");
            if continued && end {
                return Err(
                    format!("{origin}: dangling .control continuation before .endc").into(),
                );
            }
            let part = text.strip_suffix('\\').unwrap_or(text);
            let join = continued || text.starts_with('+');
            continued = text.ends_with('\\');
            if join {
                let (_, command) = pending
                    .as_mut()
                    .ok_or_else(|| format!("{origin}: unexpected .control continuation"))?;
                append_continuation(command, part.strip_prefix('+').unwrap_or(part));
                continue;
            }
            if let Some((source, command)) = pending.take() {
                block.push(source, &command, dir)?;
            }
            if end {
                if comments.opening.is_some() {
                    return Err(format!("{origin}: unclosed comment in .control").into());
                }
                if !args.is_empty() {
                    return Err(format!("{origin}: invalid {text}").into());
                }
                return Ok(block);
            }
            if cmd.eq_ignore_ascii_case(".control") {
                return Err(format!("{origin}: nested .control (opened at {opening})").into());
            }
            pending = Some((origin, part.into()));
        }
        if let Some(origin) = comments.opening {
            return Err(format!("{origin}: unclosed comment in .control").into());
        }
        if let Some((source, command)) = pending {
            block.push(source, &command, dir)?;
        }
        Err(format!("{opening}: unclosed .control").into())
    }

    fn push(&mut self, origin: SourceLine, command: &str, dir: &Path) -> Result<()> {
        let (cmd, args) = split(command);
        let cmd = lowercase(cmd);
        let card = match cmd.as_ref() {
            "run" if args.is_empty() => {
                self.first_run.get_or_insert(self.cards.len());
                super::RUN.into()
            }
            "op" | "dc" | "tf" | "xf" | "pz" | "tran" | "ac" | "sens" | "noise" | "stb" | "sp"
            | "hb" => {
                self.first_run.get_or_insert(self.cards.len());
                format!(".{cmd} {args}")
            }
            "disto" => {
                return Err(format!("{origin}: {}", crate::front::analysis_cards::DISTO).into())
            }
            "four" | "meas" | "measure" => format!(".{cmd} {args}"),
            "fourier" => format!(".four {args}"),
            "pre_osdi" => format!(
                "pre_osdi {}",
                dir.join(args.trim_matches(['\'', '"'])).display()
            ),
            // UI and output commands must never write files or choose CLI probes.
            "save" | "write" | "wrdata" | "plot" | "print" | "quit" | "echo" | "display"
            | "remzerovec" | "rusage" => return Ok(()),
            "set" | "option" | "options" => {
                let settings = solver_settings(args).map_err(|e| {
                    format!("{origin}: invalid .control command: {cmd} {args} ({e})")
                })?;
                if settings.is_empty() {
                    return Ok(());
                }
                if cmd == "set" {
                    return Err(
                        format!("{origin}: unsupported .control command: set {args}").into(),
                    );
                }
                format!(".{cmd} {settings}")
            }
            _ => {
                let message = format!("{origin}: unsupported .control command: {cmd} {args}");
                return Err(message.trim_end().into());
            }
        };
        self.cards.push((card, origin));
        Ok(())
    }
}

// A single option command can mix display precision and solver settings.
// Consume complete assignments so an output flag cannot mask a state change.
fn solver_settings(args: &str) -> Result<String> {
    let fields = crate::front::comma_fields(args)?;
    let mut solver = Vec::new();
    let mut rest = fields.as_slice();
    while let Some((&key, tail)) = rest.split_first() {
        let (setting, value) = match tail {
            ["=", value, ..] => (&rest[..3], Some(*value)),
            _ => (&rest[..1], None),
        };
        let output = match (lowercase(key).as_ref(), value) {
            ("numdgt" | "measdgt", Some(n)) => n.parse::<u32>().is_ok(),
            ("filetype", Some(kind)) => matches!(lowercase(kind).as_ref(), "ascii" | "binary"),
            (
                "wr_singlescale" | "wr_vecnames" | "noaskquit" | "appendwrite" | "nopage"
                | "nomoremode",
                None,
            ) => true,
            _ => false,
        };
        if !output {
            solver.extend_from_slice(setting);
        }
        rest = &rest[setting.len()..];
    }
    Ok(if solver.len() == fields.len() {
        args.to_owned()
    } else {
        solver.join(" ")
    })
}

#[derive(Default)]
struct Comments {
    depth: usize,
    opening: Option<SourceLine>,
}

impl Comments {
    // Keep quoted paths intact and ignore command-like text even when a
    // nested block comment spans several physical lines.
    fn strip(&mut self, raw: &str, origin: &SourceLine) -> String {
        let mut out = String::new();
        let mut quote = None;
        let mut chars = raw.trim().chars().peekable();
        while let Some(c) = chars.next() {
            if let Some(q) = quote {
                out.push(c);
                if c == q {
                    quote = None;
                } else if c == '\\' {
                    out.extend(chars.next());
                }
            } else if c == '/' && chars.peek() == Some(&'*') {
                chars.next();
                if self.depth == 0 {
                    self.opening = Some(origin.clone());
                    out.push(' ');
                }
                self.depth += 1;
            } else if self.depth > 0 {
                if c == '*' && chars.peek() == Some(&'/') {
                    chars.next();
                    self.depth -= 1;
                    if self.depth == 0 {
                        self.opening = None;
                    }
                }
            } else if c == ';'
                || (c == '/' && chars.peek() == Some(&'/'))
                || (c == '*' && out.trim().is_empty())
                || (c == '$' && (out.is_empty() || out.ends_with(char::is_whitespace)))
            {
                break;
            } else {
                if matches!(c, '\'' | '"') {
                    quote = Some(c);
                }
                out.push(c);
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use crate::{cards::Cards, Result, Scratch};
    use std::fs;

    #[test]
    fn batch_options_apply_to_dot_card_runs_in_both_readers() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("batch.sp");
        for header in ["batch", "simulator lang=spice"] {
            fs::write(
                &path,
                format!(
                    r#"{header}
V1 out 0 1
.tran 1n 4n
.CoNtRoL $setup
  SeT filetype = ascii numdgt=17
  set wr_singlescale
  + wr_vecnames
  option measdgt=12
  OpTiOn method=gear, numdgt=16
  + maxord=1
  options savecurrents
  RuN
  wrdata "wave;form.dat" time
  * output continuation
  + v(out)
  print v(out)
  quit
.EnDc // done
R1 out 0 1k
.end"#
                ),
            )?;
            let deck = crate::front::parse_spice_file(&path)?;
            assert_eq!(deck.options["method"], "be");
            assert_eq!(deck.options["savecurrents"], "true");
            assert_eq!(deck.tran, Some((1e-9, 4e-9)));
            assert_eq!(deck.elements().len(), 2);
            assert!(!dir.0.join("wave;form.dat").exists());
        }
        Ok(())
    }

    #[test]
    fn comments_cannot_close_a_block_or_introduce_commands() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("comments.sp");
        for header in ["comments", "simulator lang=spice"] {
            fs::write(
                &path,
                format!(
                    r#"{header}
V1 out 0 1
.control /* header /* .endc */ */
  * .control /* ignored
  $comment .endc
  // alter V1=2
  ; foreach x 1 2
  /* outer
     /* inner .endc */
     let x=1
  */ TrAn 1n /* step */
  * .endc
  + 4n ; .control
  echo "/*" '//' "$" ";"
  quit
.endc $done
.end"#
                ),
            )?;
            let deck = crate::front::parse_spice_file(&path)?;
            assert_eq!(deck.tran, Some((1e-9, 4e-9)));
        }
        Ok(())
    }

    #[test]
    fn script_diagnostics_name_the_command_and_physical_include_line() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        let include = dir.0.join("commands.inc");
        for header in ["title", "simulator lang=spice"] {
            fs::write(&path, format!("{header}\n.include commands.inc\n.end"))?;
            for (input, command) in [
                ("FoReAcH bias 1 2", "foreach bias 1 2"),
                ("if v(out) > 1", "if v(out) > 1"),
                ("let x = v(out)", "let x = v(out)"),
                ("alter R1=2", "alter R1=2"),
                ("reset", "reset"),
                ("source edits.sp", "source edits.sp"),
                ("set numdgt=17\n+ temp=50", "set numdgt=17 temp=50"),
                ("unknown_command", "unknown_command"),
            ] {
                fs::write(
                    &include,
                    format!(".control\nprint v(out)\n+ v(in)\n/* .endc */\n {input} ; note\n.endc"),
                )?;
                let err = Cards::load(&path).err().unwrap().to_string();
                assert!(
                    err.contains(&format!(
                        "commands.inc:5: unsupported .control command: {command}"
                    )),
                    "{err}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn options_cannot_retroactively_change_an_earlier_run() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        fs::write(dir.0.join("late.inc"), ".control\noption temp=50\n.endc")?;
        for header in ["title", "simulator lang=spice"] {
            fs::write(
                &path,
                format!("{header}\n.tran 1n 4n\n.control\nrun\n.endc\n.include late.inc"),
            )?;
            let err = Cards::load(&path).err().unwrap().to_string();
            assert!(
                err.contains("late.inc:2: unsupported .control command: option temp=50"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn deferred_plots_follow_expanded_guards_and_keep_dot_measurements() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("plots.sp");
        fs::write(
            &path,
            "title
V1 x 0 1
.step param enable list 0 1
.meas tran common max v(x)
.control
tran 1n 2n
.endc
.if 1
.include outer.inc
.endif
.if 0
.control
tran 1n 9n
meas tran inactive max v(x)
.endc
.endif",
        )?;
        fs::write(
            dir.0.join("outer.inc"),
            ".control
meas tran early max v(x)
.endc
.if enable
.include inner.inc
.endif",
        )?;
        fs::write(
            dir.0.join("inner.inc"),
            ".control
tran 1n 4n
measure tran late max v(x)
.endc",
        )?;
        let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
        let plan = crate::front::Template::new(&cards, 0)?;
        assert_eq!(plan.point_count(), 3);
        assert_eq!(plan.axes(), ["alter", "enable"]);
        assert!(plan.has_control_output());
        for (point, (stop, name)) in [(2e-9, "early"), (2e-9, "early"), (4e-9, "late")]
            .into_iter()
            .enumerate()
        {
            let mut inputs = Default::default();
            let (deck, _, measures, ..) = plan.elaborate(point, &mut inputs)?;
            assert_eq!(deck.tran, Some((1e-9, stop)));
            assert_eq!(
                measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(),
                ["common", name]
            );
            assert_eq!(
                inputs.contains(&dir.0.join("inner.inc").canonicalize()?),
                point != 0
            );
        }
        Ok(())
    }

    #[test]
    fn single_control_window_overrides_later_deck_window_without_an_axis() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("single.sp");
        let commands = ".control
tran 1n 4n uic
measure tran local max v(x)
fourier 1g v(x)
.endc";
        fs::write(dir.0.join("single.inc"), commands)?;
        for (header, body) in [
            ("plain", commands),
            ("simulator lang=spice", commands),
            ("guarded", ".if 1\n.include single.inc\n.endif"),
        ] {
            fs::write(
                &path,
                format!("{header}\nV1 x 0 1\n{body}\n.TRAN 2n 8n\n.meas tran common max v(x)"),
            )?;
            let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
            let plan = crate::front::Template::new(&cards, 0)?;
            assert_eq!(plan.point_count(), 1);
            assert!(plan.axes().is_empty());
            let (deck, _, measures, four, ..) = plan.elaborate(0, &mut Default::default())?;
            assert_eq!(deck.tran, Some((1e-9, 4e-9)), "{header}");
            assert_eq!(
                measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(),
                ["local", "common"]
            );
            assert_eq!(four.len(), 1);
        }
        Ok(())
    }

    #[test]
    fn bare_runs_use_the_deck_window_and_own_their_outputs() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("runs.sp");
        let commands = ".control
run
meas tran first max v(x)
four 1g v(x)
tran 1n 2n
measure tran short max v(x)
.endc
.control
RuN
meas tran last max v(x)
fourier 2g v(x)
.endc";
        fs::write(dir.0.join("runs.inc"), commands)?;
        for (header, body) in [
            ("plain", commands),
            ("simulator lang=spice", commands),
            ("guarded", ".if 1\n.include runs.inc\n.endif"),
        ] {
            fs::write(
                &path,
                format!("{header}\nV1 x 0 1\n.tran 1n 4n\n.meas tran common max v(x)\n{body}"),
            )?;
            let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
            let plan = crate::front::Template::new(&cards, 0)?;
            assert_eq!(plan.point_count(), 3, "{header}");
            for (point, (name, stop, requests)) in
                [("first", 4e-9, 1), ("short", 2e-9, 0), ("last", 4e-9, 1)]
                    .into_iter()
                    .enumerate()
            {
                let (deck, _, measures, four, ..) =
                    plan.elaborate(point, &mut Default::default())?;
                assert_eq!(deck.tran, Some((1e-9, stop)), "{header}");
                assert_eq!(
                    measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(),
                    ["common", name]
                );
                assert_eq!(four.len(), requests, "plot {point}");
            }
        }
        Ok(())
    }

    #[test]
    fn alternate_control_plots_replace_or_inherit_the_base_schedule() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("epochs.sp");
        for guard in ["", ".if 1\n"] {
            let end = if guard.is_empty() { "" } else { ".endif" };
            fs::write(
                &path,
                format!(
                    "plots
V1 x 0 1
.control
tran 1n 2n
meas tran first max v(x)
four 1g v(x)
tran 1n 3n
meas tran second max v(x)
.endc
.alter own
{guard}.control
tran 1n 4n
meas tran third max v(x)
tran 1n 5n
meas tran fourth max v(x)
fourier 1g v(x)
.endc
{end}
.alter single
.control
tran 1n 6n
meas tran fifth max v(x)
.endc
.meas tran after max v(x)
.alter inherit
V1 x 0 2"
                ),
            )?;
            let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
            let plan = crate::front::Template::new(&cards, 0)?;
            assert_eq!(plan.point_count(), 7);
            for (point, (epoch, stop, names, requests)) in [
                (0., 2e-9, "first", 1),
                (0., 3e-9, "second", 0),
                (1., 4e-9, "third", 0),
                (1., 5e-9, "fourth", 1),
                (2., 6e-9, "fifth after", 0),
                (3., 2e-9, "first", 1),
                (3., 3e-9, "second", 0),
            ]
            .into_iter()
            .enumerate()
            {
                let (deck, _, measures, four, ..) =
                    plan.elaborate(point, &mut Default::default())?;
                assert_eq!(
                    plan.trial_coordinates(point, 0, crate::spectre::statistics::Variation::All)?
                        ["alter"],
                    epoch
                );
                assert_eq!(deck.tran, Some((1e-9, stop)));
                assert_eq!(
                    measures
                        .iter()
                        .map(|m| m.name.as_str())
                        .collect::<Vec<_>>()
                        .join(" "),
                    names
                );
                assert_eq!(four.len(), requests, "plot {point}");
            }
        }
        Ok(())
    }

    #[test]
    fn deferred_include_rejects_post_run_options() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        fs::write(dir.0.join("late.inc"), ".control\noption temp=50\n.endc")?;
        fs::write(dir.0.join("run.inc"), ".control\nrun\n.endc")?;
        for run in [".control\nrun\n.endc", ".if 1\n.include run.inc\n.endif"] {
            fs::write(
                &path,
                format!("title\nV1 out 0 1\n.tran 1n 4n\n{run}\n.if 1\n.include late.inc\n.endif"),
            )?;
            let err = crate::front::parse_spice_file(&path)
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("late.inc:2: unsupported .control command: option temp=50"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn deferred_options_before_the_first_active_run_are_allowed() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        fs::write(dir.0.join("early.inc"), ".control\noption temp=50\n.endc")?;
        fs::write(
            &path,
            "title
V1 out 0 1
.tran 1n 4n
.if 0
.control
run
.endc
.else
.include early.inc
.endif
.control
run
.endc",
        )?;
        let deck = crate::front::parse_spice_file(&path)?;
        assert_eq!(deck.options["temp"].parse::<f64>()?, 50.);
        Ok(())
    }

    #[test]
    fn malformed_blocks_point_to_the_delimiter_or_comment() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("test.sp");
        for header in ["title", "simulator lang=spice"] {
            for (body, reason) in [
                (".control\nrun", "2: unclosed .control"),
                (".control\n.control\n.endc", "3: nested .control"),
                (
                    ".control\n/* outer /* inner */\n.endc",
                    "3: unclosed comment in .control",
                ),
                (".control\n.endc extra", "3: invalid .endc extra"),
                (".endc", "2: invalid .endc"),
            ] {
                fs::write(&path, format!("{header}\n{body}"))?;
                let err = Cards::load(&path).err().unwrap().to_string();
                assert!(err.contains(&format!("test.sp:{reason}")), "{err}");
            }
        }
        Ok(())
    }
}
