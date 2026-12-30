//! Per-rail, per-sensitized-edge verification of final serialized views.
use super::{
    external,
    liberty::{self, Arc},
    spice, sv, Result, Spec,
};
use std::{collections::BTreeSet, fmt::Write, fs, path::Path};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Timing {
    pub delay: f64,
    pub slew: f64,
}

#[derive(Clone, Copy)]
pub(super) struct Probe {
    pub arc: Arc,
    pub rise: bool,
    pub slew: f64,
    pub load: f64,
    pub grid: bool,
}
pub(super) struct PiLoad {
    pub near: f64,
    pub far: f64,
    pub ohms: f64,
}

impl Probe {
    pub fn grid(s: &Spec, arc: Arc, rise: bool) -> impl Iterator<Item = Self> + '_ {
        s.slews.iter().flat_map(move |&slew| {
            s.loads.iter().map(move |&load| Self {
                arc,
                rise,
                slew,
                load,
                grid: true,
            })
        })
    }

    pub fn input_rise(&self) -> bool {
        self.rise == self.arc.positive
    }

    pub fn pi_load(&self, s: &Spec) -> PiLoad {
        // OpenSTA needs both the near and total capacitance inside the
        // CCS grid. Leave some margin above its lower bound for rounding.
        let far = (0.25 * self.load).min(0.9 * (self.load - s.loads[0]));
        PiLoad {
            near: self.load - far,
            far,
            ohms: 200.,
        }
    }

    pub fn edge(&self) -> &'static str {
        if self.rise {
            "rise"
        } else {
            "fall"
        }
    }
    pub fn key(&self, s: &Spec) -> String {
        let c = s.cells[0];
        format!(
            "{}/{}/{}/{}/{:.9}ps/{:.9}fF/{:.9}V",
            c.name,
            c.pins[self.arc.pin],
            liberty::when(c, self.arc.mask, Some(self.arc.pin)),
            self.edge(),
            self.slew * 1e12,
            self.load * 1e15,
            s.rails[0]
        )
    }
    pub fn masks(&self) -> (usize, usize) {
        let low = self.arc.mask;
        let high = low | (1 << self.arc.pin);
        if self.input_rise() {
            (low, high)
        } else {
            (high, low)
        }
    }
}

fn probes(s: &Spec) -> Vec<Probe> {
    let mut list = Vec::new();
    for arc in liberty::arcs(s.cells[0]) {
        for rise in [true, false] {
            list.extend(Probe::grid(s, arc, rise));
            for a in s.slews.windows(2) {
                for b in s.loads.windows(2) {
                    list.push(Probe {
                        arc,
                        rise,
                        slew: (a[0] + a[1]) / 2.,
                        load: (b[0] + b[1]) / 2.,
                        grid: false,
                    });
                }
            }
        }
    }
    list
}

const PAIRS: [(&str, usize, usize); 3] =
    [("spice/lib", 0, 1), ("spice/sv", 0, 2), ("lib/sv", 1, 2)];

#[derive(Default)]
struct Checks {
    keys: BTreeSet<String>,
    rows: Vec<String>,
    pins: Vec<String>,
    failures: Vec<String>,
    nominal: Vec<[Timing; 3]>,
}

impl Checks {
    fn compare(
        &mut self,
        check: &str,
        key: &str,
        pair: &str,
        a: f64,
        b: f64,
        tol: f64,
    ) -> Result<()> {
        if ![a, b, tol].iter().all(|v| v.is_finite()) {
            return Err(format!("nonfinite {check} {pair} {key}").into());
        }
        if (a - b).abs() > tol {
            self.failures.push(format!(
                "{check} {pair} {key} {a:.9} vs {b:.9} tolerance {tol:.9}"
            ));
        }
        Ok(())
    }

    fn rail(&mut self, s: &Spec, probes: &[Probe], lib: &str, model: &str) -> Result<()> {
        let c = s.cells[0];
        let sta = external::time_arcs(s, lib, probes, external::Mode::Rail)?;
        let sv = sv::measure(s, probes, model)?;
        let (spice, caps) = spice::measure(s, probes, false)?;
        // Each reader binds every observation to its expected probe ID and
        // rejects duplicate or out-of-order IDs before this length check.
        if probes.is_empty()
            || [sta.times.len(), spice.len(), sv.len()]
                .iter()
                .any(|&n| n != probes.len())
        {
            return Err("unequal or empty view key sets".into());
        }
        for (i, pin) in c.pins.iter().enumerate() {
            let key = format!("{}/{pin}/{:.9}V", c.name, s.rails[0]);
            let (a, b) = (caps[i], sta.caps[i]);
            if a <= 0. || b <= 0. {
                return Err(format!("invalid pin.cap {key}").into());
            }
            self.compare("pin.cap", &key, "spice/lib", a, b, a * 0.02)?;
            self.pins.push(format!(
                r#"{{"key":"{key}","spice_ff":{a},"lib_ff":{b},"sv":"N/A"}}"#
            ));
        }
        let nominal = self.nominal.is_empty();
        for (i, p) in probes.iter().enumerate() {
            let key = p.key(s);
            if !self.keys.insert(key.clone()) {
                return Err(format!("duplicate timing key {key}").into());
            }
            let row = [spice[i], sta.times[i], sv[i]];
            if nominal {
                self.nominal.push(row);
            }
            let base = self.nominal[i];
            for (pair, j, k) in PAIRS {
                for (id, a, b, na, nb) in [
                    (
                        "delay",
                        row[j].delay,
                        row[k].delay,
                        base[j].delay,
                        base[k].delay,
                    ),
                    ("slew", row[j].slew, row[k].slew, base[j].slew, base[k].slew),
                ] {
                    self.compare(id, &key, pair, a, b, a.abs() * 0.01)?;
                    if !nominal {
                        self.compare(&format!("droop.{id}"), &key, pair, a - na, b - nb, 0.1)?;
                    }
                }
            }
            let mut line = format!(r#"{{"key":"{key}","grid":{}"#, p.grid);
            for (j, name) in ["spice", "lib", "sv"].iter().enumerate() {
                let t = row[j];
                write!(
                    line,
                    r#","{name}":{{"delay_ps":{},"slew_ps":{},"delta_delay_ps":{},"delta_slew_ps":{}}}"#,
                    t.delay,
                    t.slew,
                    t.delay - base[j].delay,
                    t.slew - base[j].slew
                )?;
            }
            line.push('}');
            self.rows.push(line);
        }
        Ok(())
    }
}

pub(super) fn check(
    spec: &Spec,
    views: Option<&Path>,
    out: &Path,
) -> Result<(String, &'static str)> {
    let mut s = spec.clone();
    s.slews.sort_by(f64::total_cmp);
    s.loads.sort_by(f64::total_cmp);
    if s.deck.is_none()
        || s.cells[0].sequential()
        || s.cells[0].name == "PAD"
        || s.slews.len() < 2
        || s.loads.len() < 2
        || s.loads[0] <= 0.
    {
        return Err(
            "verification needs one combinational netlist and two or more positive points per axis"
                .into(),
        );
    }
    external::require_sta()?;
    let probes = probes(&s);
    let mut checks = Checks::default();
    let mut files = Vec::new();
    let replay = views.filter(|p| p.exists());
    for pct in [100, 95, 90] {
        s.rails = [spec.rails[0] * (pct as f64 / 100.); 3];
        let libname = format!("cell-{pct}.lib");
        let svname = format!("cell-{pct}.sv");
        let (lib, model) = if let Some(dir) = replay {
            let read = |name: &str| -> Result<String> {
                let path = dir.join(name);
                if zams_api::clean_canonicalize(&path)? == out {
                    return Err("report overwrites view".into());
                }
                Ok(fs::read_to_string(path)?)
            };
            (read(&libname)?, read(&svname)?)
        } else {
            let report = liberty::generate(&s)?;
            (report.text, sv::model(&s, &probes, &report.grid)?)
        };
        checks.rail(&s, &probes, &lib, &model)?;
        if !checks.failures.is_empty() {
            return Err(checks.failures.join("\n").into());
        }
        files.extend([(libname, lib), (svname, model)]);
    }
    s.rails = spec.rails;
    let (grid, interior): (Vec<_>, Vec<_>) = probes.into_iter().partition(|p| p.grid);
    let (reference, _) = spice::measure(&s, &interior, true)?;
    let (ccs, pi) = external::consumption(&s, &files[0].1, &interior, Some(&reference))?;
    let (_, lumped) = external::consumption(&s, &files[0].1, &interior, None)?;
    if ccs != "CONSUMED" {
        eprintln!("OpenSTA did not consume nominal-rail CCS");
    }
    let (rx, receiver) = external::receiver::check(&s, &files[0].1, &grid)?;
    // Keep the existing driver verdict in the JSON. The CLI's short
    // text summary must also disclose the separate receiver result.
    let summary = match (ccs, rx) {
        ("CONSUMED", "CONSUMED") => "CONSUMED (driver and receiver)",
        ("CONSUMED", _) => "CONSUMED (driver), receiver NOT_CONSUMED",
        (_, "CONSUMED") => "FALLBACK_NLDM (driver), receiver CONSUMED",
        _ => "FALLBACK_NLDM (driver), receiver NOT_CONSUMED",
    };
    if let Some(dir) = views.filter(|_| replay.is_none()) {
        let parent = dir
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let stage = crate::Scratch::in_dir(parent)?;
        for (name, data) in files {
            fs::write(stage.0.join(name), data)?;
        }
        fs::rename(&stage.0, dir)?;
    }
    Ok((
        format!(
            r#"{{"status":"PASS","timing_met":true,"ccs":"{ccs}","ccs_rail":"nominal","pi":{pi},"lumped":{lumped},"ccs_receiver":{receiver},"pin_cap":[{}],"measurements":[{}]}}"#,
            checks.pins.join(","),
            checks.rows.join(",")
        ),
        summary,
    ))
}
