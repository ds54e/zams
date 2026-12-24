use super::*;
use input::TimingPath;

// Quote punctuation (including bus brackets and Yosys '$') one character
// at a time. The hierarchy divider in a full pin path stays structural.
fn identifier(name: &str) -> String {
    let mut out = String::with_capacity(name.len());
    for c in name.chars() {
        if !c.is_ascii_alphanumeric() && !matches!(c, '_' | '/') {
            out.push('\\');
        }
        out.push(c);
    }
    out
}

#[derive(Default)]
pub struct Sdf {
    arcs: BTreeMap<(String, String, String, bool), f64>,
    pub conflicts: Vec<String>,
}

impl Sdf {
    pub fn record(&mut self, path: &TimingPath, times: &[f64], setup: bool) {
        for (pair, t) in path.points.windows(2).zip(times.windows(2)) {
            let (a, b) = (&pair[0], &pair[1]);
            let (cell, inst, arc) = if a.net == b.net {
                (
                    String::new(),
                    String::new(),
                    format!("INTERCONNECT {} {}", identifier(&a.pin), identifier(&b.pin)),
                )
            } else {
                let (inst, input, output) = a.cell_arc(b).expect("validated cell arc");
                (
                    a.cell.clone(),
                    identifier(inst),
                    format!("IOPATH {} {}", identifier(input), identifier(output)),
                )
            };
            let value = t[1] - t[0];
            let old = self.arcs.entry((cell, inst, arc, b.rise)).or_insert(value);
            if *old != value {
                let worst = if setup {
                    old.max(value)
                } else {
                    old.min(value)
                };
                self.conflicts.push(format!(r#"{{"from":{},"to":{},"previous":{old:e},"candidate":{value:e},"kept":{worst:e}}}"#,q(&a.pin),q(&b.pin)));
                *old = worst;
            }
        }
    }

    pub fn write(&self, file: &str, top: &str) -> Result<()> {
        let mut text=format!("(DELAYFILE\n (SDFVERSION \"3.0\")\n (DESIGN \"{top}\")\n (DIVIDER /)\n (TIMESCALE 1ps)\n");
        for ((cell, inst, arc, rise), delay) in &self.arcs {
            let cell = if cell.is_empty() { top } else { cell };
            let v = delay * 1e12;
            let triple = format!("({v:.12}:{v:.12}:{v:.12})");
            let values = if *rise {
                format!("{triple} ()")
            } else {
                format!("() {triple}")
            };
            writeln!(text," (CELL (CELLTYPE \"{cell}\") (INSTANCE {inst}) (DELAY (ABSOLUTE ({arc} {values}))))")?;
        }
        text.push_str(")\n");
        zams_cli::publish::write_atomic_synced(Path::new(file), text.as_bytes())?;
        Ok(())
    }
}
