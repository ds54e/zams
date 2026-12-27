//! End the peer at the verified DRIVE boundary and advance without input edits.
use super::*;

#[derive(Debug)]
pub(super) struct Detached;
impl std::fmt::Display for Detached {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("held-drive cut reached")
    }
}
impl std::error::Error for Detached {}

pub(super) fn validate(flags: &Flags, save: bool) -> Result<()> {
    if flags.contains_key("--held-drive")
        && (!flags.contains_key("--restore")
            || save
            || ["--sweep", "--incremental", "--verify-timing"]
                .iter()
                .any(|k| flags.contains_key(*k)))
    {
        return Err(crate::Exit::Usage.error("--held-drive requires --restore without --save-at, --sweep, --incremental or --verify-timing"));
    }
    Ok(())
}

pub(super) fn advance(
    session: &Session,
    c: &mut Circuit,
    mut wave: Option<&mut xwf2::Writer<File>>,
    log: &mut EventLog,
) -> Result<()> {
    let uniform = (!session.adaptive).then_some(session.period);
    while c.sealed < session.stop {
        let tick = match session.mode {
            Mode::Event => SvTick(c.reserve(session.stop, Cause::Stop, None)?.tick),
            Mode::Sampled => SvTick(
                next_tick(c.sealed.0, session.period, session.stop.0, session.quantum)?
                    .ok_or("missing held sample")?,
            ),
        };
        if tick <= c.sealed {
            return Err("held-drive failed to advance".into());
        }
        let events = c.open(tick)?;
        let row = if wave.is_some() {
            c.interval_row(tick, uniform)?
        } else {
            c.needs_dense().then(Vec::new)
        };
        c.observe(&events, log)?;
        // DRIVE stays at the cut. Analog reset receivers still see each OPEN.
        c.power.wire(&c.drives, &c.senses, &c.host.bits);
        let settled = c.settle_islands(PhysTime::at(tick), &[])?;
        c.observe(&settled, log)?;
        let before = if let Some(row) = row {
            c.commit_interval(tick, &events, row, wave.as_deref_mut(), uniform)?
        } else {
            None
        };
        c.seal(tick)?;
        if session.adaptive || tick.0.is_multiple_of(session.period) || tick == session.stop {
            if let Some(writer) = wave.as_deref_mut() {
                c.record(writer, session.mode, before)?;
            }
        }
    }
    Ok(())
}
