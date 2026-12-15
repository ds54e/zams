//! Cartesian deck sweeps. Only the one-dimensional axes are materialized.
use super::{hierarchy::fields, AcScale, AcSweep, BTreeMap, DcSweep};
use crate::{error, Result};

pub struct SweepGrid {
    axes: Vec<(String, Vec<f64>)>,
    pub(super) source_steps: Vec<String>,
    points: usize,
    scalar_temperature: Option<String>,
}
impl Default for SweepGrid {
    fn default() -> Self {
        Self {
            axes: Vec::new(),
            source_steps: Vec::new(),
            points: 1,
            scalar_temperature: None,
        }
    }
}
impl SweepGrid {
    pub fn axes(&self) -> &[(String, Vec<f64>)] {
        &self.axes
    }
    pub fn point_count(&self) -> usize {
        self.points
    }

    /// Consume a top-level sweep directive. A scalar .temp is evaluated with
    /// ordinary cards because it can be a function of a swept parameter.
    pub fn take_card(
        &mut self,
        cmd: &str,
        args: &str,
        mut number: impl FnMut(&str) -> Result<f64>,
    ) -> Result<bool> {
        let temp = cmd.eq_ignore_ascii_case(".temp");
        if !temp && !cmd.eq_ignore_ascii_case(".step") {
            return Ok(false);
        }
        let lower = args.to_ascii_lowercase();
        let words = fields(&lower)?;
        if temp
            && (words.len() <= 1
                || words
                    .iter()
                    .any(|s| matches!(*s, "+" | "-" | "*" | "/" | "^" | "**")))
        {
            self.scalar_temperature = Some(args.to_owned());
            return Ok(false);
        }
        let (name, values, bare) = if temp {
            (
                "temp",
                words
                    .iter()
                    .map(|s| number(s))
                    .collect::<Result<Vec<_>>>()?,
                false,
            )
        } else {
            let (scale, words) = match words.as_slice() {
                [scale @ ("dec" | "oct" | "lin"), rest @ ..] => (*scale, rest),
                words => ("", words),
            };
            let param = words.strip_prefix(&["param"]);
            let (name, grid) = param
                .unwrap_or(words)
                .split_first()
                .ok_or_else(|| error("missing .step parameter"))?;
            let values = match grid {
                ["list", values @ ..] if scale.is_empty() && !values.is_empty() => values
                    .iter()
                    .map(|s| number(s))
                    .collect::<Result<Vec<_>>>()?,
                [start, stop, count] if matches!(scale, "dec" | "oct") => {
                    let count = number(count)?;
                    if count < 1. || count.fract() != 0. || count >= usize::MAX as f64 {
                        return Err(error(
                            "expected positive integral steps per decade or octave",
                        ));
                    }
                    AcSweep {
                        scale: if scale == "dec" {
                            AcScale::Dec
                        } else {
                            AcScale::Oct
                        },
                        start: number(start)?,
                        stop: number(stop)?,
                        points: count as usize,
                    }
                    .parameter_values()?
                }
                [start, stop, step] => DcSweep {
                    source: String::new(),
                    start: number(start)?,
                    stop: number(stop)?,
                    step: number(step)?,
                }
                .values()?,
                _ => {
                    return Err(error(
                        "expected .step [param] NAME LIST values or START STOP INCREMENT",
                    ))
                }
            };
            (*name, values, param.is_none())
        };
        if !name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
            || !name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
        {
            return Err(error(format!("invalid sweep parameter {name}")));
        }
        if self.axes.iter().any(|(k, _)| k == name) {
            return Err(error(format!("duplicate sweep axis {name}")));
        }
        if values
            .iter()
            .any(|v| !v.is_finite() || (name == "temp" && *v <= -273.15))
        {
            return Err(error(format!("invalid {name} sweep value")));
        }
        self.points = self
            .points
            .checked_mul(values.len())
            .ok_or_else(|| error("sweep size overflow"))?;
        if bare && name.starts_with(['v', 'i']) {
            self.source_steps.push(name.into());
        }
        self.axes.push((name.into(), values));
        Ok(true)
    }

    // An option can supersede a scalar .temp, but does not itself enable
    // the implicit parameter. A later .temp replaces this expression again.
    pub(super) fn take_temperature_option(&mut self, args: &str) -> Result<bool> {
        let Some(temperature) = &mut self.scalar_temperature else {
            return Ok(false);
        };
        let words = fields(args)?;
        let mut rest = words.as_slice();
        let mut changed = false;
        while let Some((key, value)) = super::hierarchy::next_option(&mut rest)? {
            if let ("temp", Some(expr)) = (key.as_str(), value) {
                *temperature = expr;
                changed = true;
            }
        }
        Ok(changed)
    }

    /// Bind a scalar .temp in the same parameter scope as a single temperature
    /// taken from a list. Its expression may depend on the current .step point.
    pub fn bind_temperature(&self, defaults: &mut BTreeMap<String, String>) {
        if let Some(expr) = &self.scalar_temperature {
            defaults
                .entry("temp".into())
                .or_insert_with(|| expr.clone());
        }
    }

    /// The last declared axis varies fastest. Repeated values remain separate runs.
    pub fn coordinates(&self, mut index: usize) -> Result<BTreeMap<String, f64>> {
        if index >= self.points {
            return Err(error("sweep index out of range"));
        }
        let mut coordinates = BTreeMap::new();
        for (name, values) in self.axes.iter().rev() {
            coordinates.insert(name.clone(), values[index % values.len()]);
            index /= values.len();
        }
        Ok(coordinates)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn logarithmic_steps_preserve_subnormal_parameter_values() -> Result<()> {
        let mut grid = SweepGrid::default();
        grid.take_card(".step", "oct param x 5e-324 2e-323 1", super::super::number)?;
        assert_eq!(grid.axes()[0].1, [1, 2, 4].map(f64::from_bits));
        Ok(())
    }
}
