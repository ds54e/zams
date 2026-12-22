//! Read a real point-major VACASK binary plot.
use super::Result;

pub(crate) fn raw(bytes: &[u8], axis: &str) -> Result<Vec<[f64; 2]>> {
    let marker = b"\nBinary:\n";
    let at = bytes
        .windows(marker.len())
        .position(|w| w == marker)
        .ok_or("missing VACASK binary data")?;
    let header = std::str::from_utf8(&bytes[..at])?;
    let (fields, variables) = header
        .split_once("\nVariables:\n")
        .ok_or("missing variable list")?;
    let field = |key: &str| -> Result<&str> {
        let mut values = fields.lines().filter_map(|line| line.strip_prefix(key));
        let value = values.next().ok_or("missing raw header field")?;
        if values.next().is_some() {
            return Err("duplicate raw header field".into());
        }
        Ok(value.trim())
    };
    if field("Flags:")? != "real" {
        return Err("expected real VACASK vectors".into());
    }
    let points: usize = field("No. Points:")?.parse()?;
    let width: usize = field("No. Variables:")?.parse()?;
    let data = &bytes[at + marker.len()..];
    if points == 0
        || width < 2
        || points.checked_mul(width).and_then(|n| n.checked_mul(8)) != Some(data.len())
    {
        return Err("invalid VACASK data length".into());
    }
    let mut names = Vec::new();
    for line in variables.lines() {
        let mut fields = line.split_whitespace();
        let index: usize = fields.next().ok_or("missing index")?.parse()?;
        let name = fields.next().ok_or("missing vector name")?;
        let kind = fields.next().ok_or("missing vector type")?;
        if index != names.len()
            || fields.next().is_some()
            || !matches!(kind, "notype" | "time" | "voltage" | "current")
            || (matches!(name, "out" | "v(out)") && !matches!(kind, "voltage" | "notype"))
            || (name == axis
                && kind != "notype"
                && kind != if axis == "time" { "time" } else { "voltage" })
        {
            return Err("invalid VACASK variable".into());
        }
        names.push(name);
    }
    if names.len() != width {
        return Err("wrong VACASK variable count".into());
    }
    let column = |aliases: &[&str]| -> Result<usize> {
        let mut matches = names
            .iter()
            .enumerate()
            .filter(|(_, name)| aliases.contains(name));
        let (i, _) = matches.next().ok_or("missing VACASK vector")?;
        if matches.next().is_some() {
            return Err("ambiguous VACASK vector".into());
        }
        Ok(i)
    };
    let x = column(&[axis])?;
    let y = column(&["out", "v(out)"])?;
    let mut samples = Vec::with_capacity(points);
    for point in data.chunks_exact(width * 8) {
        let read = |i: usize| f64::from_ne_bytes(point[i * 8..i * 8 + 8].try_into().unwrap());
        if !(0..width).all(|i| read(i).is_finite()) {
            return Err("non-finite VACASK data".into());
        }
        samples.push([read(x), read(y)]);
    }
    Ok(samples)
}
