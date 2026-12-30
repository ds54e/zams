use super::{
    engine::{sweep, Bench, Fixture, Target, Window},
    oracle::segment_crossing,
    Report, Result, Spec,
};
use std::fmt::Write;
use zams_solve::{linear::Backend, Source};

type Row = [f64; 4];
type Table = Vec<Row>;

fn dec(x: f64) -> String {
    format!("{x:.6e}")
}
fn round(x: f64) -> f64 {
    dec(x).parse().unwrap()
}
fn columns(row: &[f64]) -> String {
    row.iter().map(|&x| dec(x)).collect::<Vec<_>>().join("  ")
}

fn sample(table: &[Row], x: f64, k: usize) -> Result<f64> {
    let i = table.partition_point(|p| p[0] < x);
    if i < table.len() && table[i][0] == x {
        return Ok(table[i][k]);
    }
    if i == 0 || i == table.len() {
        return Err(format!("outside characterized interval at {x}").into());
    }
    let (a, b) = (table[i - 1], table[i]);
    Ok(a[k] + (b[k] - a[k]) * ((x - a[0]) / (b[0] - a[0])))
}

fn dc(b: &mut Bench, v: f64, y: f64, mask: usize) -> Result<f64> {
    let inputs = b.static_inputs(mask, v);
    let mut c = b.circuit(v, &inputs, Fixture::Bias)?;
    let x = c.operating_point(None, Some(("vpad", y)), &Backend::Sparse)?;
    Ok(-zams_solve::voltage(&x, c.branch("vpad").unwrap()))
}

// Both the independent variable and the sign of pad current matter.
// The columns share ONE voltage axis. Solve again at Vcorner - x for
// the two rail-referenced tables instead of reversing a typical column.
#[derive(Clone, Copy, Default)]
struct Currents {
    drive: [f64; 2],
    hiz: [f64; 2],
}
impl Currents {
    fn components(self) -> Row {
        let [z, zr] = self.hiz;
        [self.drive[0] - z, self.drive[1] - zr, z.min(0.), zr.max(0.)]
    }
}
fn iv(b: &mut Bench, x: f64) -> Result<[Currents; 3]> {
    let mut row = [Currents::default(); 3];
    for (r, v) in row.iter_mut().zip(b.spec.rails) {
        let y = v - x;
        // Retain the physical totals (drive plus both clamps) at the
        // exact pad biases. The reflected grid need not share these knots.
        r.hiz = [dc(b, v, x, 0)?, dc(b, v, y, 0)?];
        r.drive = [dc(b, v, x, 2)?, dc(b, v, y, 3)?];
    }
    Ok(row)
}

fn load_line(t: &[Table; 4], k: usize, v: f64, high: bool, fixture: f64) -> Result<f64> {
    let mut lo = -0.1 * v;
    let mut hi = 1.1 * v;
    let residual = |x: f64| -> Result<f64> {
        let drive = if high {
            sample(&t[1], v - x, k)?
        } else {
            sample(&t[0], x, k)?
        };
        Ok(drive + sample(&t[2], x, k)? + sample(&t[3], v - x, k)? + (x - fixture) / 50.)
    };
    if residual(lo)? > 0. || residual(hi)? < 0. {
        return Err("no I-V load line bracket".into());
    }
    for _ in 0..60 {
        let x = (lo + hi) / 2.;
        if residual(x)? > 0. {
            hi = x
        } else {
            lo = x
        }
    }
    Ok((lo + hi) / 2.)
}

fn check_iv(rows: &[(f64, [Currents; 3])]) -> Result<()> {
    for pair in rows.windows(2) {
        let [(x, first), (y, last)] = [pair[0], pair[1]];
        if y <= x {
            return Err("nonmonotone rounded bias index".into());
        }
        for (k, (a, b)) in first.iter().zip(last).enumerate() {
            for (name, p, q) in [("Hi-Z", a.hiz, b.hiz), ("drive + clamp", a.drive, b.drive)] {
                // Column 1 runs backwards in physical pad voltage.
                if q[0] < p[0] || q[1] > p[1] {
                    return Err(
                        format!("{name}: possible NDR at corner {k}, bias {x} to {y}").into(),
                    );
                }
            }
        }
    }
    Ok(())
}

fn warn_reversal(table: &[Row], name: &str, increasing: bool, warnings: &mut Vec<String>) {
    for pair in table.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        for k in 1..4 {
            if if increasing { b[k] < a[k] } else { b[k] > a[k] } {
                warnings.push(format!(
                    "{name} reversal at corner {}, {} to {} ({} to {})",
                    k - 1,
                    a[0],
                    b[0],
                    a[k],
                    b[k]
                ));
                return;
            }
        }
    }
}

fn waveform(b: &mut Bench, rise: bool, rail: bool, k: usize) -> Result<Table> {
    let s = b.spec;
    let v = s.rails[k];
    let ramp = s.ramp(s.slews[0]);
    let inputs = [Source::Pwl(b.edge(ramp, ramp, v, rise)), Source::Dc(v)];
    let w = Window::ramp(s, ramp, 0);
    let t = b.transient(v, &inputs, Fixture::Terminate(if rail { v } else { 0. }), w)?;
    Ok(t.output.iter().map(|&(x, y)| [x, y, 0., 0.]).collect())
}

pub fn generate(s: &Spec, name: &str) -> Result<Report> {
    if name.len() > 40
        || !name.ends_with(".ibs")
        || !name.starts_with(|c: char| c.is_ascii_alphanumeric())
        || !name
            .chars()
            .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || "_.-".contains(c))
    {
        return Err("IBIS needs a lowercase ASCII .ibs filename up to 40 characters".into());
    }
    // Bind one wrapper for the header, I-V tables and waveform sweeps.
    let deck = s
        .deck
        .as_ref()
        .map(|p| crate::deck::load_deck(p, &Default::default()))
        .transpose()?;
    if let Some(deck) = &deck {
        super::extract::require_dc_start(deck, "IBIS")?;
    }
    let cell = Target {
        deck: deck.as_ref(),
        ..s.cells[0].into()
    };
    let temp = s.temperature(cell.deck)?;
    let mut report = Report::default();
    if let Some(d) = cell.deck {
        report.inputs.extend(d.inputs.iter().cloned());
    }
    let out = &mut report.text;
    writeln!(out,"[IBIS Ver] 5.0\n[File Name] {name}\n[File Rev] 1.0\n[Component] zams_pad\n[Manufacturer] Zams\n[Package]\nR_pkg 0 0 0\nL_pkg 0 0 0\nC_pkg 0 0 0\n[Pin] signal_name model_name\n1 PAD PAD\n2 VDD POWER\n3 GND GND\n[Model] PAD\nModel_type 3-state\nPolarity Non-Inverting\nEnable Active-High\nVmeas = {}\nC_comp {}\n[Voltage Range] {}",dec(s.rails[0]/2.),columns(&[s.comp;3]),columns(&s.rails)).unwrap();
    writeln!(out, "[Temperature Range] {}", columns(&[temp; 3])).unwrap();
    let mut axis: Vec<_> = (-33..=66)
        .map(|i| round(s.rails[2] * i as f64 / 33.))
        .collect();
    if let Some(given) = &s.bias {
        axis = given.iter().copied().map(round).collect();
    }
    let (rows, n) = sweep(s, cell, &axis, |b, &x| iv(b, x))?;
    report.fallbacks += n;
    let mut tables: [Table; 4] = Default::default();
    let mut sorted: Vec<_> = axis.into_iter().zip(rows).collect();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    if sorted[0].0 > round(-s.rails[2]) || sorted.last().unwrap().0 < round(2. * s.rails[2]) {
        return Err("bias_v must cover -Vmax through 2*Vmax".into());
    }
    check_iv(&sorted)?;
    // Test both data states inside the rails where the protection
    // diodes should be off. A disabled output must suppress drive by
    // at least two orders of magnitude at each supply corner.
    let (_, n) = sweep(s, cell, &s.rails, |b, &v| {
        for fraction in [0.25, 0.5, 0.75] {
            let bias = fraction * v;
            for data in [0, 1] {
                let off = dc(b, v, bias, data)?;
                let on = dc(b, v, bias, data | 2)?;
                let drive = if data == 0 { on } else { -on };
                if !drive.is_finite() || drive <= 0. || !off.is_finite() || off.abs() > 0.01 * drive
                {
                    return Err(format!("IBIS enable failed high-impedance check at VDD={v} V, pad={bias} V, data={data}: enabled {on} A, disabled {off} A").into());
                }
            }
        }
        Ok(())
    })?;
    report.fallbacks += n;
    for (x, currents) in sorted {
        let row = currents.map(Currents::components);
        if s.audit {
            report
                .audit
                .push(format!(r#"{{"bias":{x:?},"raw":{row:?}}}"#))
        }
        for (i, t) in tables.iter_mut().enumerate() {
            t.push([x, round(row[0][i]), round(row[1][i]), round(row[2][i])]);
        }
    }
    for (i, name) in ["Pulldown", "Pullup", "GND Clamp", "POWER Clamp"]
        .into_iter()
        .enumerate()
    {
        if i < 2 {
            warn_reversal(
                &tables[i],
                &format!("{name} after clamp subtraction"),
                i == 0,
                &mut report.warnings,
            );
        }
        writeln!(out, "[{name}]").unwrap();
        for row in &tables[i] {
            writeln!(out, "{}", columns(row)).unwrap();
        }
    }
    let mut jobs = vec![];
    for rise in [true, false] {
        for rail in [false, true] {
            for k in 0..3 {
                jobs.push((rise, rail, k))
            }
        }
    }
    let (traces, n) = sweep(s, cell, &jobs, |b, &(rise, rail, k)| {
        waveform(b, rise, rail, k)
    })?;
    report.fallbacks += n;
    let mut waves = String::new();
    out.push_str("[Ramp]\n");
    for (job, group) in jobs.chunks(3).zip(traces.chunks(3)) {
        let (rise, rail, _) = job[0];
        let name = if rise {
            "Rising Waveform"
        } else {
            "Falling Waveform"
        };
        let stop = group[0].last().unwrap()[0];
        let mut table = vec![];
        for i in 0..=999 {
            let time = round(stop * i as f64 / 999.);
            let mut row = [time; 4];
            for (k, w) in group.iter().enumerate() {
                let volts = sample(w, if i == 999 { stop } else { time }, 1)?;
                row[k + 1] = round((volts * 1e6).round() * 1e-6);
            }
            table.push(row);
        }
        if table.windows(2).any(|p| p[1][0] <= p[0][0]) {
            return Err(format!("{name}: nonmonotone rounded time index").into());
        }
        let fixture = if rail { "VDD" } else { "GND" };
        warn_reversal(
            &table,
            &format!("{name} V-t ({fixture} fixture, possible Miller kick)"),
            rise,
            &mut report.warnings,
        );
        let mut slopes = vec![];
        for (k, &v) in s.rails.iter().enumerate() {
            let fixture = if rail { v } else { 0. };
            let a = table[0][k + 1];
            let z = table.last().unwrap()[k + 1];
            for (high, measured) in [(!rise, a), (rise, z)] {
                let dc = load_line(&tables, k + 1, v, high, fixture)?;
                if (dc - measured).abs() > 0.02 * (z - a).abs() {
                    return Err(format!(
                        "{name} corner {k}: V-t endpoint {measured} misses I-V load line {dc}"
                    )
                    .into());
                }
            }
            // The 1000-row export grid can be coarser than the entire edge.
            // Measure the swing and both crossings on the accepted transient.
            let trace = &group[k];
            let a = trace[0][1];
            let swing = trace.last().unwrap()[1] - a;
            let at = |f| {
                trace
                    .windows(2)
                    .rev()
                    .find_map(|p| {
                        let [x, y] = [p[0], p[1]].map(|r| (r[0], r[1]));
                        segment_crossing(x, y, a + f * swing, rise)
                    })
                    .ok_or("missing ramp crossing")
            };
            slopes.push(format!(
                "{:.3e}/{:.3e}",
                0.6 * swing.abs(),
                at(0.8)? - at(0.2)?
            ));
            if s.audit {
                let raw: Vec<_> = trace.iter().flat_map(|r| [r[0], r[1]]).collect();
                report.audit.push(format!(
                    r#"{{"rise":{rise},"rail":{rail},"corner":{k},"wave":{raw:?}}}"#
                ));
            }
        }
        if rail != rise {
            writeln!(
                out,
                "dV/dt_{} {}",
                if rise { "r" } else { "f" },
                slopes.join(" ")
            )
            .unwrap();
        }
        let levels = if rail { s.rails } else { [0.; 3] };
        writeln!(
            waves,
            "[{name}]\nR_fixture = 50\nV_fixture = {}\nV_fixture_min = {}\nV_fixture_max = {}",
            dec(levels[0]),
            dec(levels[1]),
            dec(levels[2])
        )
        .unwrap();
        for row in table {
            writeln!(waves, "{}", columns(&row)).unwrap();
        }
    }
    out.push_str("R_load = 50\n");
    out.push_str(&waves);
    out.push_str("[End]\n");
    Ok(report)
}
