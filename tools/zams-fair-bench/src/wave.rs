//! One real transient or RF table. Parse all columns, even those outside the accuracy contract,
//! so invalid samples cannot disappear during projection.

use crate::{plan::Signals, Result};
use std::str;

#[derive(Debug)]
pub(crate) struct Wave {
    pub input_columns: usize,
    pub trajectory_hash: Option<u64>,
    pub s21: Option<crate::k7::Gain>,
    // Row major in contract order. RF tables retain every numeric column.
    data: Vec<f64>,
    width: usize,
}

impl Wave {
    fn new(input_columns: usize, width: usize) -> Self {
        Self {
            input_columns,
            width,
            data: vec![],
            trajectory_hash: None,
            s21: None,
        }
    }

    pub fn parse(bytes: &[u8], signals: &Signals) -> Result<Self> {
        if signals.workload.rf() {
            let mut wave = csv(str::from_utf8(bytes)?, signals)?;
            wave.s21 = crate::k7::check_rf(signals.workload, &wave)?;
            return Ok(wave);
        }
        let wave = if bytes.starts_with(b"Title:") {
            raw(bytes, signals)?
        } else {
            csv(str::from_utf8(bytes)?, signals)?
        };
        let mut last = None;
        for row in wave.rows() {
            if row[0] < 0.0 || last.is_some_and(|t| row[0] <= t) {
                return Err("expected strictly increasing, nonnegative time".into());
            }
            if signals.code.is_some()
                && (row[2].fract() != 0.0 || !(0.0..9007199254740992.0).contains(&row[2]))
            {
                return Err("digital code must be a nonnegative exact integer below 2^53".into());
            }
            last = Some(row[0]);
        }
        if wave.rows().len() < 2 {
            return Err("expected at least two samples".into());
        }
        Ok(wave)
    }

    pub fn rows(&self) -> std::slice::ChunksExact<'_, f64> {
        self.data.chunks_exact(self.width)
    }

    pub fn endpoints(&self) -> Result<(&[f64], &[f64])> {
        let first = self.rows().next().ok_or("empty waveform")?;
        let last = self.rows().next_back().ok_or("empty waveform")?;
        Ok((first, last))
    }

    #[cfg(test)]
    pub fn empty() -> Self {
        Self::new(2, 2)
    }

    pub fn identical(&self, other: &Self) -> bool {
        self.width == other.width
            && self.trajectory_hash == other.trajectory_hash
            && self.data.len() == other.data.len()
            && self
                .data
                .iter()
                .zip(&other.data)
                .all(|(a, b)| a.to_bits() == b.to_bits())
    }

    pub fn digest(&self) -> String {
        let bytes: Vec<_> = self.data.iter().flat_map(|x| x.to_le_bytes()).collect();
        crate::sha256::digest(&bytes)
    }
}

struct Projection {
    columns: Vec<usize>,
    wave: Wave,
}

impl Projection {
    fn new(names: &[&str], signals: &Signals) -> Result<Self> {
        if signals.workload.rf() {
            if names != crate::k7::rf_columns(signals.workload) {
                return Err("missing or unexpected SP columns".into());
            }
            return Ok(Self {
                columns: (0..names.len()).collect(),
                wave: Wave::new(names.len(), names.len()),
            });
        }
        let mut index = std::collections::BTreeMap::new();
        for (i, name) in names.iter().enumerate() {
            let key = if name.eq_ignore_ascii_case("time_s") {
                "time".to_owned()
            } else {
                name.to_ascii_lowercase()
            };
            if name.is_empty() || index.insert(key, i).is_some() {
                return Err(format!("invalid or duplicate column {name:?}").into());
            }
        }
        let mut columns = vec![*index.get("time").ok_or("missing time column")?];
        for name in signals.names() {
            let column = *index
                .get(&name.to_ascii_lowercase())
                .ok_or_else(|| format!("missing signal {name}"))?;
            if column == columns[0] {
                return Err("time is not a voltage signal".into());
            }
            columns.push(column);
        }
        let wave = Wave::new(names.len(), columns.len());
        Ok(Self { columns, wave })
    }

    fn push(&mut self, values: &[f64]) -> Result<()> {
        if values.iter().any(|v| !v.is_finite()) {
            return Err("non-finite sample".into());
        }
        self.wave
            .data
            .extend(self.columns.iter().map(|&i| values[i]));
        Ok(())
    }
}

fn csv(text: &str, signals: &Signals) -> Result<Wave> {
    let mut lines = text.lines();
    let names: Vec<_> = lines
        .next()
        .ok_or("empty CSV")?
        .split(',')
        .map(str::trim)
        .collect();
    let mut projection = Projection::new(&names, signals)?;
    let mut row = vec![0.0; names.len()];
    for (i, line) in lines.enumerate() {
        let mut fields = line.split(',');
        for value in &mut row {
            *value = fields
                .next()
                .ok_or("short CSV row")?
                .trim()
                .parse()
                .map_err(|_| format!("invalid CSV number on line {}", i + 2))?;
        }
        if fields.next().is_some() {
            return Err(format!("extra CSV column on line {}", i + 2).into());
        }
        projection.push(&row)?;
    }
    Ok(projection.wave)
}

fn line<'a>(input: &mut &'a [u8]) -> Result<&'a str> {
    let end = input
        .iter()
        .position(|&b| b == b'\n')
        .ok_or("truncated RAW header")?;
    let text = str::from_utf8(&input[..end])?.trim();
    *input = &input[end + 1..];
    Ok(text)
}

fn raw(mut input: &[u8], signals: &Signals) -> Result<Wave> {
    let mut variables = None;
    let mut points = None;
    let mut real = false;
    loop {
        let header = line(&mut input)?;
        if header == "Variables:" {
            break;
        }
        let (key, value) = header.split_once(':').ok_or("invalid RAW header")?;
        match (key, value.trim()) {
            ("Flags", "real") => real = true,
            ("Flags", _) => return Err("expected real, point-major SPICE3 RAW".into()),
            ("Plotname", name) if !name.eq_ignore_ascii_case("Transient Analysis") => {
                return Err("expected transient RAW".into())
            }
            ("No. Variables", n) if variables.is_none() => variables = Some(n.parse::<usize>()?),
            ("No. Points", n) if points.is_none() => points = Some(n.parse::<usize>()?),
            ("No. Variables" | "No. Points", _) => return Err("duplicate RAW dimension".into()),
            _ => {}
        }
    }
    let width = variables.ok_or("missing RAW variable count")?;
    let count = points.ok_or("missing RAW point count")?;
    if !real || width < 2 || count < 2 {
        return Err("expected a real, nonempty RAW plot".into());
    }
    let mut names = Vec::new();
    for i in 0..width {
        let mut fields = line(&mut input)?.split_whitespace();
        if fields
            .next()
            .ok_or("missing RAW variable index")?
            .parse::<usize>()?
            != i
        {
            return Err("wrong RAW variable index".into());
        }
        names.push(fields.next().ok_or("missing RAW variable")?);
    }
    let mut projection = Projection::new(&names, signals)?;
    let mut row = vec![0.0; width];
    match line(&mut input)? {
        "Binary:" => {
            if width.checked_mul(count).and_then(|n| n.checked_mul(8)) != Some(input.len()) {
                return Err("wrong RAW byte count or multiple plots".into());
            }
            for sample in input.chunks_exact(width * 8) {
                for (value, word) in row.iter_mut().zip(sample.as_chunks::<8>().0) {
                    *value = f64::from_ne_bytes(*word);
                }
                projection.push(&row)?;
            }
        }
        "Values:" => {
            let mut fields = str::from_utf8(input)?.split_whitespace();
            for point in 0..count {
                if fields.next().ok_or("short RAW plot")?.parse::<usize>()? != point {
                    return Err("wrong RAW point index".into());
                }
                for value in &mut row {
                    *value = fields.next().ok_or("short RAW row")?.parse()?;
                }
                projection.push(&row)?;
            }
            if fields.next().is_some() {
                return Err("extra RAW data or multiple plots".into());
            }
        }
        _ => return Err("missing RAW Values or Binary section".into()),
    }
    Ok(projection.wave)
}
