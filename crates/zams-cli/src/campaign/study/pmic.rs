//! Compile PMIC tests into named study captures and reduce their single
//! nominal run directly into the invocation's ordered checks.
use super::*;
use crate::{
    deck::LoadedDeck,
    outcome::{self, Check, Exit},
    probe_core::voltage_difference,
};
use zams_solve::{linear::Backend, XfSource};

#[derive(Default)]
struct Device {
    name: String,
    voltage: String,
    current: String,
    limits: [Option<f64>; 3],
}
fn device(j: &mut Json) -> Result<Device> {
    let mut d = Device::default();
    j.object(|key, j| {
        match key {
            "name" => d.name = j.string()?,
            "voltage" => d.voltage = j.string()?,
            "current" => d.current = j.string()?,
            "max_v" => d.limits[0] = Some(value(j)?),
            "max_i" => d.limits[1] = Some(value(j)?),
            "max_w" => d.limits[2] = Some(value(j)?),
            _ => return Err(format!("unknown SOA field {key}").into()),
        }
        Ok(())
    })?;
    if d.name.is_empty()
        || d.limits.iter().all(Option::is_none)
        || d.limits.iter().flatten().any(|&v| v < 0.)
    {
        return Err("invalid device or negative SOA limit".into());
    }
    Ok(d)
}

#[derive(Default)]
struct Plan {
    test: Test,
    kind: String,
    limits: BTreeMap<String, f64>,
    period: Option<f64>,
    band: f64,
    release: Option<f64>,
    current: String,
}

fn plan(j: &mut Json) -> Result<Plan> {
    let mut p = Plan::default();
    let mut cap = Capture::default();
    let mut target = None;
    let mut devices = None;
    j.object(|key, j| {
        match key {
            "name" => p.test.name = j.string()?,
            "netlist" => p.test.netlist = j.string()?,
            "kind" => p.kind = j.string()?.replace('-', "_"),
            "source" => cap.drives = j.string()?,
            "probe" => cap.probe = j.string()?,
            "current" => p.current = j.string()?,
            "period" => p.period = Some(value(j)?),
            "frequencies" => cap.grid = j.array(value)?,
            "start" => cap.start = value(j)?,
            "target" => target = Some(value(j)?),
            "band" => p.band = value(j)?,
            "release" => p.release = Some(value(j)?),
            "devices" => devices = Some(j.array(device)?),
            "limits" => j.object(|k, j| {
                p.limits.insert(k.into(), value(j)?);
                Ok(())
            })?,
            _ => return Err(format!("unknown PMIC test field {key}").into()),
        }
        Ok(())
    })?;
    let t = &mut p.test;
    if t.name.is_empty()
        || t.netlist.is_empty()
        || cap.start < 0.
        || p.period.is_some_and(|v| v <= 0.)
    {
        return Err("invalid PMIC name, netlist or time".into());
    }
    if devices.is_some() && p.kind != "soa" {
        return Err(format!("PMIC test {}: devices requires kind soa", t.name).into());
    }
    let metrics: &[&str] = match p.kind.as_str() {
        "psrr" => {
            if cap.grid.is_empty()
                || cap.grid.iter().any(|&f| f <= 0.)
                || cap.drives.is_empty()
                || cap.probe.is_empty()
            {
                return Err("PSRR requires probe, source and positive frequencies".into());
            }
            t.analysis = if p.period.is_some() { "pss" } else { "ac" }.into();
            cap.kind = "psrr".into();
            &["min_db"]
        }
        "soa" => {
            let devices = devices.filter(|d| !d.is_empty()).ok_or("missing devices")?;
            let mut names = BTreeSet::new();
            for d in &devices {
                if !names.insert(&d.name) {
                    return Err("duplicate SOA device".into());
                }
                for (i, &limit) in d.limits.iter().enumerate() {
                    if let Some(limit) = limit {
                        let probe = [
                            d.voltage.clone(),
                            d.current.clone(),
                            format!("{}*{}", d.voltage, d.current),
                        ][i]
                            .clone();
                        t.capture.push(Capture {
                            name: d.name.clone(),
                            kind: "soa".into(),
                            probe,
                            target: limit,
                            unit: ["V", "A", "W"][i].into(),
                            ..Default::default()
                        });
                    }
                }
            }
            t.analysis = "tran".into();
            &[]
        }
        "load_step" | "line_step" | "soft_start" | "short_circuit" => {
            cap.target = target.ok_or("missing regulation target")?;
            if p.band <= 0. || cap.probe.is_empty() {
                return Err("expected output probe and positive regulation band".into());
            }
            cap.kind = "settling".into();
            t.analysis = "tran".into();
            match p.kind.as_str() {
                "soft_start" => &["max_drop_v", "max_inrush_a", "max_regulation_s"],
                "short_circuit" => &["max_peak_a", "max_foldback_a", "max_recovery_s"],
                _ => &["max_undershoot_v", "max_overshoot_v", "max_settling_s"],
            }
        }
        _ => return Err(format!("unknown PMIC test {}", p.kind).into()),
    };
    if p.limits.keys().any(|k| !metrics.contains(&k.as_str())) {
        return Err("unknown PMIC metric limit".into());
    }
    if p.kind != "soa" {
        cap.name = t.name.clone();
        t.capture.push(cap);
    }
    Ok(p)
}

impl Plan {
    fn metric(&self, key: &str, v: f64, unit: &'static str, at: Option<f64>) -> Check {
        let min = key.starts_with("min_");
        let limit = self.limits.get(key).copied();
        let value = v.is_finite().then_some(v);
        // Zero transfer gives +infinity dB, which meets every finite minimum.
        // Keep the JSON value and margin null without losing the verdict.
        let infinite_psrr = key == "min_db" && v == f64::INFINITY;
        let mut check = Check::new(
            format!("{}.{}", self.test.name, key),
            "pmic",
            if value.is_none() && !infinite_psrr {
                Exit::Inconclusive
            } else if limit.is_some_and(|x| if min { v < x } else { v > x }) {
                Exit::Fail
            } else {
                Exit::Ok
            },
        );
        check.binding = limit.is_some();
        if infinite_psrr {
            check.reason = Some("infinite PSRR (zero gain)".into());
        }
        check.unit = Some(unit);
        check.t_s = at;
        check.value = value;
        check.margin = value
            .zip(limit)
            .map(|(v, l)| if min { v - l } else { l - v });
        if min {
            check.min = limit;
        } else {
            check.max = limit;
        }
        check
    }

    fn psrr(&self, deck: &LoadedDeck, workers: usize) -> Result<Vec<Check>> {
        const SUPPLY_ERROR: &str = "PSRR requires an independent voltage supply";
        let cap = &self.test.capture[0];
        let c = deck.circuit()?;
        let source = deck.element_name(&cap.drives)?;
        let Ok(supply @ XfSource::Voltage(_)) = c.xf_source(source) else {
            // PAC also recognizes current drives and RF ports. Only a name
            // absent from that inventory is an unknown periodic drive.
            if self.period.is_some() && !deck.has_dc_source(&cap.drives)? {
                return Err(crate::periodic::UNKNOWN_SOURCE.into());
            }
            return Err(SUPPLY_ERROR.into());
        };
        let pair = deck.resolve_pair(&cap.probe, &c)?;
        let r = deck.resistances(&c)?;
        let gains = if let Some(period) = self.period {
            let flags = Flags::new();
            let config = crate::periodic::forced_config(deck, period, &flags)?;
            let mut sim = r.start(c, config, vec![]).map_err(outcome::execution)?;
            r.advance(&mut sim, cap.start).map_err(outcome::execution)?;
            let drive =
                crate::periodic::drive("PSRR", deck, &sim.circuit, sim.x.len(), Some(&cap.drives))?;
            outcome::phase(Exit::Exec);
            let orbit = crate::periodic::shoot_event(&sim, period, &flags, &r)?;
            cap.grid
                .iter()
                .map(|&f| {
                    orbit
                        .pac(f, &drive.rhs, pair, 0)
                        .map(|p| p.sideband)
                        .map_err(crate::periodic::event_error)
                })
                .collect::<Result<Vec<_>>>()?
        } else {
            if c.has_discrete_switches() {
                return Err("switched PSRR requires period".into());
            }
            r.check_implicit_dc(&c)?;
            let xf = c
                .xf_sweep_with_workers(&cap.grid, pair, workers, &Backend::Auto)
                .map_err(outcome::execution)?;
            let i = xf
                .sources
                .iter()
                .position(|s| s == &supply)
                .ok_or(SUPPLY_ERROR)?;
            xf.points.iter().map(|p| p.gains[i]).collect()
        };
        Ok(gains
            .into_iter()
            .zip(&cap.grid)
            .map(|(g, f)| {
                let mut check = self.metric("min_db", -20. * g.abs().log10(), "dB", None);
                check.name.push_str(&format!("@{f}Hz"));
                check
            })
            .collect())
    }

    fn transient(&self, deck: &LoadedDeck) -> Result<Vec<Check>> {
        let (_, stop) = deck.tran.ok_or("PMIC transient requires .tran")?;
        let c = deck.circuit()?;
        let r = deck.resistances(&c)?;
        let config = deck.transient_config()?;
        let start = |c| {
            outcome::phase(Exit::Exec);
            crate::sim::start_transient(deck, c, config, &r)
        };
        if self.kind == "soa" {
            let specs = self
                .test
                .capture
                .iter()
                .map(|cap| crate::soa::stress(deck, &c, &cap.probe, cap.target))
                .collect::<Result<Vec<_>>>()?;
            let mut sim = start(c)?;
            if !r.is_empty() {
                let initial = sim.snapshot()?;
                r.advance(&mut sim, stop)?;
                sim.restore(&initial)?;
            }
            let readings = sim.soa_stresses(&specs, stop, |_| Ok(()))?;
            return Ok(readings
                .into_iter()
                .zip(&self.test.capture)
                .map(|(reading, cap)| {
                    let peak = reading.peak;
                    let exit = if peak.value.abs() > cap.target {
                        Exit::Fail
                    } else if peak.time_resolved {
                        Exit::Ok
                    } else {
                        Exit::Inconclusive
                    };
                    let mut check = Check::new(
                        format!("{}.{}.{}", self.test.name, cap.name, cap.probe),
                        "soa",
                        exit,
                    );
                    check.object = Some(cap.name.clone());
                    check.unit = Some(match cap.unit.as_str() {
                        "V" => "V",
                        "A" => "A",
                        _ => "W",
                    });
                    check.t_s = Some(peak.time);
                    check.value = Some(peak.value);
                    check.max = Some(cap.target);
                    check.dwell = Some(reading.dwell_s);
                    check.margin = Some(cap.target - peak.value.abs());
                    check
                })
                .collect());
        }
        let mut cap = &self.test.capture[0];
        let mut recovery = Capture::default();
        let pair = deck.resolve_pair(&cap.probe, &c)?;
        let current = || deck.resolve_pair(&self.current, &c);
        let inrush = (self.kind == "soft_start").then(current).transpose()?;
        if cap.start >= stop {
            return Err("empty PMIC interval".into());
        }
        let fault = if self.kind == "short_circuit" {
            let release = self
                .release
                .filter(|&t| cap.start < t && t < stop)
                .ok_or("fault needs start < release < stop")?;
            Some((release, current()?))
        } else {
            None
        };
        let mut sim = start(c)?;
        let jumps = crate::sim::prepare_transient(&mut sim, deck, &r)?;
        r.advance(&mut sim, cap.start)?;
        let mut peak = (0., sim.time);
        let mut foldback = 0.;
        if let Some((release, sense)) = fault {
            let mark = sim.snapshot()?;
            if !r.is_empty() {
                r.advance(&mut sim, release)?;
                sim.restore(&mark)?;
            }
            let reading = sim.peak_soa_with(&[(sense.0, sense.1, false)], release, |step| {
                foldback = voltage_difference(&step.last, sense).abs();
                Ok(())
            })?[0];
            peak = (reading.value.abs(), reading.time);
            recovery.start = release;
            recovery.target = cap.target;
            cap = &recovery;
        }
        let first = voltage_difference(&sim.x, pair);
        let mut settling = calc::Settling::with_band(cap, first, self.band);
        let mut low = (first, sim.time);
        let mut high = low;
        let mut drop = (0., sim.time);
        let mut probes = vec![pair];
        if let Some(sense) = inrush {
            probes.push(sense);
            peak = (voltage_difference(&sim.x, sense).abs(), sim.time);
        }
        let mut left = sim.snapshot()?;
        crate::sim::advance(
            &mut sim,
            deck,
            stop,
            &jumps,
            &r,
            &mut [],
            |sim, step, _, _| {
                let mut sample = |t, x: &[f64]| {
                    let v = voltage_difference(x, pair);
                    settling.sample(t, v);
                    if v < low.0 {
                        low = (v, t);
                    }
                    if v > high.0 {
                        high = (v, t);
                    }
                    if high.0 - v > drop.0 {
                        drop = (high.0 - v, t);
                    }
                    if let Some(sense) = inrush {
                        let i = voltage_difference(x, sense).abs();
                        if i > peak.0 {
                            peak = (i, t);
                        }
                    }
                };
                sample(step.start, &step.first);
                sim.visit_peak_samples(&left, step, &probes, &mut sample)?;
                sample(step.end, &step.last);
                sample(sim.time, &sim.x);
                left = sim.snapshot()?;
                Ok(())
            },
        )?;
        let time = settling.finish();
        let at = time.is_finite().then_some(cap.start + time);
        Ok(match self.kind.as_str() {
            "short_circuit" => vec![
                self.metric("max_peak_a", peak.0, "A", Some(peak.1)),
                self.metric("max_foldback_a", foldback, "A", self.release),
                self.metric("max_recovery_s", time, "s", at),
            ],
            "soft_start" => vec![
                self.metric("max_drop_v", drop.0, "V", Some(drop.1)),
                self.metric("max_inrush_a", peak.0, "A", Some(peak.1)),
                self.metric("max_regulation_s", time, "s", at),
            ],
            _ => vec![
                self.metric(
                    "max_undershoot_v",
                    (cap.target - low.0).max(0.),
                    "V",
                    Some(low.1),
                ),
                self.metric(
                    "max_overshoot_v",
                    (high.0 - cap.target).max(0.),
                    "V",
                    Some(high.1),
                ),
                self.metric("max_settling_s", time, "s", at),
            ],
        })
    }
}

pub(super) fn run(path: &Path, args: &[String]) -> Result<ExitCode> {
    let flags = crate::parse_flags(args.iter().cloned(), &["--threads"])?.ok_or(HELP)?;
    let workers = crate::periodic::shooting_workers(&flags)?;
    outcome::phase(Exit::Input);
    let src = crate::source_text::read_input_text(path, crate::source_text::MAX_CONFIG_BYTES)?;
    let mut json = Json::new(&src, "PMIC");
    let mut tests = vec![];
    let mut schema = String::new();
    json.object(|key, j| {
        match key {
            "schema" => schema = j.string()?,
            "tests" => tests = j.array(plan)?,
            _ => return Err(format!("unknown PMIC field {key}").into()),
        }
        Ok(())
    })?;
    if schema != "zams.pmic/1" || !json.rest().is_empty() || tests.is_empty() {
        return Err("expected zams.pmic/1 and nonempty tests".into());
    }
    let mut names = BTreeSet::new();
    let mut checks = vec![];
    for (i, p) in tests.into_iter().enumerate() {
        if !names.insert(p.test.name.clone()) {
            return Err("duplicate PMIC test name".into());
        }
        let input = path
            .parent()
            .unwrap_or(Path::new("."))
            .join(&p.test.netlist);
        let analysis = if p.test.analysis == "ac" {
            "ac"
        } else {
            "tran"
        };
        let mut flags = flags.clone();
        if p.kind == "soft_start" {
            // Resolve line ICs and charge seeds during elaboration.
            flags.insert("--uic".into(), "true".into());
        }
        let mut inputs = crate::deck::load_inputs(&input, &flags, false, Some(analysis))?;
        let deck = nominal_power_point(&mut inputs, &flags)?;
        if let Some((failed, _)) = crate::soa::assess(&deck, crate::soa::Scope::Point(i))? {
            // The individual metric limits may all pass. Keep the mandatory
            // verdict visible in the text table as well as the JSON checks.
            if !outcome::json() {
                let exit = if failed {
                    Exit::Fail
                } else {
                    Exit::Inconclusive
                };
                writeln!(
                    outcome::stdout(),
                    "{} {}.assert",
                    exit.status(true),
                    p.test.name
                )?;
            }
        }
        let results = if p.kind == "psrr" {
            p.psrr(&deck, workers)?
        } else {
            p.transient(&deck)?
        };
        outcome::phase(Exit::Input);
        for mut check in results {
            check.point = Some(i);
            checks.push(check);
        }
    }
    for check in checks {
        if !outcome::json() {
            let reading = check.reason.clone().unwrap_or_else(|| {
                format!(
                    "{} {}",
                    crate::json_number(check.value),
                    check.unit.unwrap_or("")
                )
            });
            writeln!(
                outcome::stdout(),
                "{} {} {reading}{}",
                check.exit.status(true),
                check.name,
                if check.binding { "" } else { " (report only)" }
            )?;
        }
        outcome::check(check);
    }
    Ok(ExitCode::SUCCESS)
}
