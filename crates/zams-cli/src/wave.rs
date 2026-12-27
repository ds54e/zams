//! Native Zams waveform queries and trace exports.
mod layout;
pub(crate) mod npy;
mod query;
pub(crate) mod raw;
pub(crate) mod vcd;
pub(super) use query::run;
use std::io::Write as _;

pub(super) const WRITE_BUFFER_BYTES: usize = 128 * 1024;

// Keep one printable, whitespace-free name in both trace formats. Escape
// literal percent signs too, so an encoded byte cannot collide with text.
fn trace_name(label: &str) -> String {
    use std::fmt::Write;
    let mut name = String::with_capacity(label.len());
    for b in label.bytes() {
        if b.is_ascii_graphic() && !matches!(b, b'%' | b'\\') {
            name.push(char::from(b));
        } else {
            write!(name, "%{b:02X}").unwrap();
        }
    }
    name
}

pub(super) fn zoom(mut args: Vec<String>) -> crate::Result<()> {
    if args.first().is_some_and(|arg| !arg.starts_with('-')) {
        args.insert(0, "--wave-in".into());
    }
    let Some(flags) =
        crate::parse_flags(args, &["--wave-in", "--probe", "--start", "--end", "--run"])?
    else {
        writeln!(
            crate::outcome::stdout(),
            "Usage: zams wave zoom FILE.zwf --probe LABEL --start SEC --end SEC [--run N]"
        )?;
        return Ok(());
    };
    let get = |name| flags.get(name).ok_or_else(|| format!("missing {name}"));
    let path = get("--wave-in")?;
    let probe = get("--probe")?;
    let window = query::Window {
        start: Some(crate::number("--start", get("--start")?)?),
        end: Some(crate::number("--end", get("--end")?)?),
    };
    let run = flags
        .get("--run")
        .map(|v| crate::integer(v))
        .transpose()?
        .unwrap_or(0);
    crate::outcome::phase(crate::Exit::Input);
    let mut reader = query::open_recording(path)?;
    let column = query::column(&reader, probe)?;
    let range = window.sampled_rows(&mut reader, run)?;
    let bounds = reader.min_max(column, range.clone())?;
    let samples = range.end - range.start;
    if crate::outcome::json() {
        writeln!(
            crate::outcome::stdout(),
            r#"{{"analysis":"zoom","columns":["samples","min","max"],"rows":[[{samples},{},{}]]}}"#,
            crate::json_number(bounds.map(|(min, _)| min)),
            crate::json_number(bounds.map(|(_, max)| max))
        )?;
        return Ok(());
    }
    writeln!(crate::outcome::stdout(), "samples,min,max")?;
    match bounds {
        Some((min, max)) => writeln!(crate::outcome::stdout(), "{samples},{min:.17e},{max:.17e}")?,
        None => writeln!(crate::outcome::stdout(), "{samples},,")?,
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;
    use zams_cli::xwf2::{Reader, Writer};

    #[test]
    fn column_layout_and_partial_group() {
        let mut bytes = Vec::new();
        let labels = ["time_s".into(), "v".into()];
        let mut w = Writer::new(&mut bytes, &labels).unwrap();
        // Fill one group, then leave two rows in the final group.
        for i in 0..8194 {
            let t = f64::from(i);
            w.row(&[t, t + 10.]).unwrap();
        }
        w.finish().unwrap();
        assert!(bytes.starts_with(b"ZAMSWF2\0"));
        let mut reader = Reader::open(Cursor::new(bytes)).unwrap();
        assert_eq!(reader.labels(), labels);
        assert_eq!(reader.rows(), 8194);
        assert_eq!(
            reader.samples(0, 8191..8194).unwrap(),
            [8191., 8192., 8193.]
        );
        assert_eq!(
            reader.samples(1, 8191..8194).unwrap(),
            [8201., 8202., 8203.]
        );
    }
    #[test]
    #[ignore = "writes an 8.2 GB recording; run individually under /usr/bin/time -v"]
    fn waveform_full_scale() {
        let tmp = crate::Scratch::new().unwrap();
        let file = std::fs::File::create(tmp.0.join("full.zwf")).unwrap();
        let labels = (0..1025).map(|i| i.to_string()).collect::<Vec<_>>();
        let mut w = Writer::new(file, &labels).unwrap();
        let mut row = (0..1025).map(f64::from).collect::<Vec<_>>();
        for i in 0..1_000_000 {
            row[0] = f64::from(i);
            w.row(&row).unwrap();
        }
        w.finish().unwrap();
        let mut reader =
            Reader::open(std::fs::File::open(tmp.0.join("full.zwf")).unwrap()).unwrap();
        assert_eq!(reader.rows(), 1_000_000);
        assert_eq!(reader.samples(0, 999_999..1_000_000).unwrap(), [999_999.]);
        #[cfg(target_os = "linux")]
        {
            let status = std::fs::read_to_string("/proc/self/status").unwrap();
            let peak = status
                .lines()
                .find_map(|s| s.strip_prefix("VmHWM:"))
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .parse::<u64>()
                .unwrap();
            eprintln!("peak RSS {peak} KiB");
            assert!(peak <= 256 * 1024);
        }
    }
}
