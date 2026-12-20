//! XEZIMWF1, little endian. The magic is followed by a u32 column count,
//! then each UTF-8 label prefixed by its u32 byte length. Each row group
//! starts with a u32 row count followed by contiguous f64s for column 0,
//! then column 1, etc. A zero count terminates a complete recording.
mod query;
pub(crate) mod raw;
pub(crate) mod vcd;
pub(super) use query::run;

use std::io::{self, Write};
use zams_cli::fst;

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

fn fst_writer<W: Write + io::Seek>(
    out: W,
    vars: &[(String, fst::Kind)],
) -> io::Result<fst::Writer<W>> {
    let refs = vars
        .iter()
        .map(|(name, kind)| (name.as_str(), *kind))
        .collect::<Vec<_>>();
    fst::Writer::new(out, &refs)
}

pub struct Writer<W> {
    out: W,
    columns: Vec<Vec<u8>>,
    capacity: usize,
    rows: usize,
}
impl<W: Write> Writer<W> {
    pub fn new(mut out: W, labels: &[String]) -> io::Result<Self> {
        let n = u32::try_from(labels.len()).map_err(io::Error::other)?;
        if n == 0 {
            return Err(io::Error::other("empty waveform schema"));
        }
        out.write_all(b"XEZIMWF1")?;
        out.write_all(&n.to_le_bytes())?;
        for label in labels {
            out.write_all(
                &u32::try_from(label.len())
                    .map_err(io::Error::other)?
                    .to_le_bytes(),
            )?;
            out.write_all(label.as_bytes())?;
        }
        let capacity = (1024 * 1024 / labels.len()).clamp(1, 8192);
        Ok(Self {
            out,
            capacity,
            columns: (0..n).map(|_| Vec::with_capacity(8 * capacity)).collect(),
            rows: 0,
        })
    }
    pub fn row(&mut self, values: &[f64]) -> io::Result<()> {
        if values.len() != self.columns.len() {
            return Err(io::Error::other("waveform row width mismatch"));
        }
        for (col, v) in self.columns.iter_mut().zip(values) {
            col.extend_from_slice(&v.to_le_bytes());
        }
        self.rows += 1;
        if self.rows == self.capacity {
            self.flush_group()?;
        }
        Ok(())
    }
    fn flush_group(&mut self) -> io::Result<()> {
        if self.rows == 0 {
            return Ok(());
        }
        self.out.write_all(&(self.rows as u32).to_le_bytes())?;
        for col in &mut self.columns {
            self.out.write_all(col)?;
            col.clear();
        }
        self.rows = 0;
        Ok(())
    }
    pub fn finish(mut self) -> io::Result<()> {
        self.flush_group()?;
        self.out.write_all(&0u32.to_le_bytes())?;
        self.out.flush()
    }
}

pub(super) enum Recording {
    V1(Writer<std::fs::File>),
    V2(Box<zams_cli::xwf2::Writer<std::fs::File>>),
}
impl Recording {
    pub(super) fn new(file: std::fs::File, labels: &[String], format: &str) -> crate::Result<Self> {
        match format {
            "xwf1" => Ok(Self::V1(Writer::new(file, labels)?)),
            "xwf2" => Ok(Self::V2(Box::new(zams_cli::xwf2::Writer::new(
                file, labels,
            )?))),
            _ => Err("--wave-format requires xwf1 or xwf2".into()),
        }
    }
    pub(super) fn start_run(&mut self) {
        if let Self::V2(w) = self {
            w.start_run();
        }
    }
    pub(super) fn row(&mut self, values: &[f64]) -> io::Result<()> {
        match self {
            Self::V1(w) => w.row(values),
            Self::V2(w) => w.row(values),
        }
    }
    pub(super) fn finish(self) -> io::Result<()> {
        match self {
            Self::V1(w) => w.finish(),
            Self::V2(w) => w.finish(),
        }
    }
}

pub(super) fn zoom(args: Vec<String>) -> crate::Result<()> {
    let Some(flags) =
        crate::parse_flags(args, &["--wave-in", "--probe", "--start", "--end", "--run"])?
    else {
        println!(
            "Usage: zams zoom --wave-in FILE.xwf2 --probe LABEL --start SEC --end SEC [--run N]"
        );
        return Ok(());
    };
    let get = |name| flags.get(name).ok_or_else(|| format!("missing {name}"));
    let mut reader = zams_cli::xwf2::Reader::open(std::fs::File::open(get("--wave-in")?)?)?;
    let column = query::column(&reader, get("--probe")?)?;
    let run = flags
        .get("--run")
        .map(|v| crate::integer(v))
        .transpose()?
        .unwrap_or(0);
    let range = reader.time_window(
        run,
        crate::number("--start", get("--start")?)?,
        crate::number("--end", get("--end")?)?,
    )?;
    let bounds = reader.min_max(column, range.clone())?;
    println!("samples,min,max");
    match bounds {
        Some((min, max)) => println!("{},{min:.17e},{max:.17e}", range.end - range.start),
        None => println!("{},,", range.end - range.start),
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn column_layout_and_partial_group() {
        let mut bytes = Vec::new();
        let mut w = Writer::new(&mut bytes, &["t".into(), "v".into()]).unwrap();
        w.capacity = 2;
        for row in [[0., 10.], [1., 11.], [2., 12.]] {
            w.row(&row).unwrap();
        }
        w.finish().unwrap();
        let mut expected = b"XEZIMWF1".to_vec();
        expected.extend_from_slice(&[2, 0, 0, 0, 1, 0, 0, 0, b't', 1, 0, 0, 0, b'v', 2, 0, 0, 0]);
        for x in [0f64, 1., 10., 11.] {
            expected.extend(x.to_le_bytes());
        }
        expected.extend(1u32.to_le_bytes());
        for x in [2f64, 12.] {
            expected.extend(x.to_le_bytes());
        }
        expected.extend(0u32.to_le_bytes());
        assert_eq!(bytes, expected);
    }
    #[test]
    #[ignore = "writes an 8.2 GB recording; run individually under /usr/bin/time -v"]
    fn waveform_full_scale() {
        let tmp = crate::Scratch::new().unwrap();
        let file = std::fs::File::create(tmp.0.join("full.wave")).unwrap();
        let labels = (0..1025).map(|i| i.to_string()).collect::<Vec<_>>();
        let mut w = Writer::new(file, &labels).unwrap();
        let mut row = (0..1025).map(f64::from).collect::<Vec<_>>();
        for i in 0..1_000_000 {
            row[0] = f64::from(i);
            w.row(&row).unwrap();
        }
        w.finish().unwrap();
        assert!(tmp.0.join("full.wave").metadata().unwrap().len() > 8_200_000_000);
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
