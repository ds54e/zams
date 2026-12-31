//! Cartesian deck sweeps. Only the one-dimensional axes are materialized.
use super::{hierarchy::fields, AcScale, AcSweep, BTreeMap, DcSweep};
use crate::{error, Result};
use std::collections::BTreeSet;

// Match the CLI's sweep budget for each materialized axis. The Cartesian
// product stays lazy and need only fit a point index.
const MAX_AXIS: usize = 1_000_000;

fn check_axis(len: usize) -> Result<()> {
    if !(1..=MAX_AXIS).contains(&len) {
        return Err(error("sweep axis must contain 1 through 1000000 points"));
    }
    Ok(())
}

pub struct SweepGrid {
    axes: Vec<(String, Vec<f64>)>,
    // Equal list entries can have different origins. Allocate flags only
    // for axes with a stochastic or deferred dependency.
    tainted: BTreeMap<String, Vec<bool>>,
    // Bare candidates until the hierarchy resolves element vs parameter.
    pub(super) element_steps: Vec<String>,
    points: usize,
    scalar_temperature: Option<String>,
    // A user-defined Spectre parameter named temper has no temperature units.
    independent_temper: bool,
    parameter_temp: bool,
}
impl Default for SweepGrid {
    fn default() -> Self {
        Self {
            axes: Vec::new(),
            tainted: BTreeMap::new(),
            element_steps: Vec::new(),
            points: 1,
            scalar_temperature: None,
            independent_temper: false,
            parameter_temp: false,
        }
    }
}
impl SweepGrid {
    /// Keep a declared Spectre `temper` independent of the operating temperature.
    pub fn with_independent_temper() -> Self {
        Self {
            independent_temper: true,
            ..Self::default()
        }
    }

    /// An explicit SPICE PARAM step can select a user-defined temp.
    pub fn with_parameter_temp() -> Self {
        Self {
            parameter_temp: true,
            ..Self::default()
        }
    }

    pub fn is_temperature(&self, name: &str) -> bool {
        (name == "temp" && !self.parameter_temp) || (name == "temper" && !self.independent_temper)
    }

    /// Recognize candidate SPICE source axes before hierarchy expansion.
    /// Both V.X1.V1 and X1.V1 must survive until the device can be bound.
    pub fn source_candidate(name: &str) -> bool {
        let source = |s: &str| s.starts_with(['v', 'V', 'i', 'I']);
        source(name)
            || name.starts_with(['x', 'X'])
                && name.rsplit_once('.').is_some_and(|(_, leaf)| source(leaf))
    }

    /// Match a normalized parameter name against the physical sweep axes.
    pub fn sweeps(&self, name: &str) -> bool {
        self.axes.iter().any(|(axis, _)| {
            axis == name || (self.is_temperature(name) && self.is_temperature(axis))
        })
    }

    pub(super) fn scalar_temperature(words: &[&str]) -> bool {
        words.len() <= 1
            || words
                .iter()
                .any(|s| matches!(*s, "+" | "-" | "*" | "/" | "^" | "**"))
    }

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
        self.take_card_with_taint(cmd, args, false, |s, _| number(s))
    }

    pub(super) fn take_card_with_taint(
        &mut self,
        cmd: &str,
        args: &str,
        declared_temp: bool,
        mut number: impl FnMut(&str, &mut bool) -> Result<f64>,
    ) -> Result<bool> {
        let temp = cmd.eq_ignore_ascii_case(".temp");
        if !temp && !cmd.eq_ignore_ascii_case(".step") {
            return Ok(false);
        }
        let lower = args.to_ascii_lowercase();
        // Plain numeric lists need no grouped expression parser.
        let words = if lower
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b' ' | b'.' | b'+' | b'-' | b'_'))
        {
            lower.split_ascii_whitespace().collect()
        } else {
            fields(&lower)?
        };
        if temp && Self::scalar_temperature(&words) {
            self.scalar_temperature = Some(args.to_owned());
            return Ok(false);
        }
        let mut flags = Vec::new();
        let mut range_tainted = false;
        let mut list = |items: &[&str]| -> Result<Vec<f64>> {
            check_axis(items.len())?;
            let mut values = Vec::new();
            values
                .try_reserve_exact(items.len())
                .map_err(|_| error("sweep exceeds available storage"))?;
            for (i, item) in items.iter().enumerate() {
                let mut tainted = false;
                values.push(number(item, &mut tainted)?);
                if tainted {
                    flags.resize(items.len(), false);
                    flags[i] = true;
                }
            }
            Ok(values)
        };
        let (name, values, bare) = if temp {
            ("temp", list(&words)?, false)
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
                ["list", values @ ..] if scale.is_empty() && !values.is_empty() => list(values)?,
                [start, stop, count] if matches!(scale, "dec" | "oct") => {
                    let count = number(count, &mut range_tainted)?;
                    if count < 1. || count.fract() != 0. || count >= usize::MAX as f64 {
                        return Err(error(
                            "expected positive integral steps per decade or octave",
                        ));
                    }
                    let sweep = AcSweep {
                        scale: if scale == "dec" {
                            AcScale::Dec
                        } else {
                            AcScale::Oct
                        },
                        start: number(start, &mut range_tainted)?,
                        stop: number(stop, &mut range_tainted)?,
                        points: count as usize,
                    };
                    let samples = sweep.parameter_iter()?;
                    check_axis(samples.len())?;
                    samples.collect::<Result<Vec<_>>>()?
                }
                [start, stop, step] => {
                    let sweep = DcSweep {
                        source: String::new(),
                        start: number(start, &mut range_tainted)?,
                        stop: number(stop, &mut range_tainted)?,
                        step: number(step, &mut range_tainted)?,
                    };
                    check_axis(sweep.intervals()?.0.saturating_add(1))?;
                    sweep.values()?
                }
                _ => {
                    return Err(error(
                        "expected .step [param] NAME LIST values or START STOP INCREMENT",
                    ))
                }
            };
            (*name, values, param.is_none())
        };
        // Only parameter names require expression identifiers. Rebuilt DC
        // grids can also carry a hierarchical source as the outer axis.
        let element = bare
            && (Self::source_candidate(name) || name.starts_with(['r', 'c', 'l']))
            && !name.contains(|c: char| c.is_whitespace() || c.is_control());
        let identifier = name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
            && name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_');
        if !element && !identifier {
            return Err(error(format!("invalid sweep parameter {name}")));
        }
        if declared_temp && !temp && !bare && name == "temp" {
            self.parameter_temp = true;
        }
        if self.sweeps(name) {
            return Err(error(format!("duplicate sweep axis {name}")));
        }
        let temperature = self.is_temperature(name);
        if values
            .iter()
            .any(|v| !v.is_finite() || (temperature && *v <= -273.15))
        {
            return Err(error(format!("invalid {name} sweep value")));
        }
        self.points = self
            .points
            .checked_mul(values.len())
            .ok_or_else(|| error("sweep size overflow"))?;
        if bare && !temperature {
            self.element_steps.push(name.into());
        }
        if range_tainted {
            flags = vec![true; values.len()];
        }
        if !flags.is_empty() {
            self.tainted.insert(name.into(), flags);
        }
        self.axes.push((name.into(), values));
        Ok(true)
    }

    /// Bind a scalar .temp in the same parameter scope as a single temperature
    /// taken from a list. Its expression may depend on the current .step point.
    pub fn bind_temperature(&self, defaults: &mut BTreeMap<String, String>) {
        if let Some(expr) = &self.scalar_temperature {
            if self.independent_temper {
                defaults
                    .entry("temp".into())
                    .or_insert_with(|| expr.clone());
            } else {
                super::SpiceTemplate::bind_spice_temperature(defaults, expr.clone(), true);
            }
        }
    }

    /// The last declared axis varies fastest. Repeated values remain separate runs.
    pub fn coordinates(&self, index: usize) -> Result<BTreeMap<String, f64>> {
        self.coordinates_with_taint(index).map(|(values, _)| values)
    }

    pub(super) fn coordinates_with_taint(
        &self,
        mut index: usize,
    ) -> Result<(BTreeMap<String, f64>, BTreeSet<String>)> {
        if index >= self.points {
            return Err(error("sweep index out of range"));
        }
        let mut coordinates = BTreeMap::new();
        let mut tainted = BTreeSet::new();
        for (name, values) in self.axes.iter().rev() {
            let i = index % values.len();
            coordinates.insert(name.clone(), values[i]);
            if self.tainted.get(name).is_some_and(|flags| flags[i]) {
                tainted.insert(name.clone());
            }
            index /= values.len();
        }
        Ok((coordinates, tainted))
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
