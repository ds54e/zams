//! A self-contained circuit. Feed the same card and measurement machinery
//! used for disk-backed decks without opening a temporary netlist.
use crate::{batch_plan, cards::Cards, Result};
use std::io::{self, Write};
use zams_solve::SpiceLine;

const CIRCUIT: &str = "Vbias supply 0 2
Rtop supply mid 1k
Rbottom mid 0 1k
Vstep in 0 PULSE(0 1 0 1n 1n 10u 20u)
Rcharge in out 1k
Cload out 0 1n
.op
.meas dc divider_v find v(mid) at=0
.tran 10n 5u
.meas tran rc_at_1us_v find v(out) at=1u
.meas tran rc_final_v find v(out) at=5u";

pub fn run(args: &[String]) -> Result<()> {
    let mut out = io::stdout().lock();
    if args == ["--help"] {
        writeln!(
            out,
            "Usage: zams demo [--json]\nSimulate a 2 V divider and a 1 μs RC transient in memory."
        )?;
        return Ok(());
    }
    if !args.is_empty() && args != ["--json"] {
        return Err("expected zams demo [--json]".into());
    }
    let cards = Cards {
        lines: CIRCUIT
            .lines()
            .map(|text| SpiceLine {
                text: text.into(),
                source: None,
            })
            .collect(),
        ..Default::default()
    };
    let report = batch_plan::demo(cards)?;
    if args.is_empty() {
        writeln!(
            out,
            "Zams demo · Voltage divider (2 V, equal resistors) and RC transient (τ = 1 μs)"
        )?;
        write!(out, "{}", report.summary())?;
    } else {
        writeln!(out, "{}", report.json())?;
    }
    Ok(())
}
