use super::{
    engine::{sweep, Bench, Fixture, Target, Trace, Wave, Window},
    lvf,
    oracle::crossing,
    power::PowerMode,
    sequential::{self, Capture},
    verify::{Probe, Timing},
    Report, Result, Spec,
};
use std::fmt::Write;
use zams_solve::{linear::Backend, Source};

#[derive(Clone, Copy)]
pub(super) struct Arc {
    pub pin: usize,
    pub mask: usize,
    pub positive: bool,
}
pub(super) fn arcs<'a>(c: impl Into<Target<'a>>) -> Vec<Arc> {
    let c = c.into();
    if c.sequential() {
        let mut arcs = vec![Arc {
            pin: 1,
            mask: 0,
            positive: true,
        }];
        if c.template() == "LATCH" {
            arcs.push(Arc {
                pin: 0,
                mask: 2,
                positive: true,
            });
        }
        return arcs;
    }
    let mut arcs = vec![];
    for pin in 0..c.pins.len() {
        for mask in 0..1 << c.pins.len() {
            let other = mask | (1 << pin);
            if c.logic(mask) != c.logic(other) && (c.template() != "PAD" || mask == 2) {
                arcs.push(Arc {
                    pin,
                    mask,
                    positive: c.logic(other),
                });
            }
        }
    }
    arcs
}

pub(super) fn when<'a>(c: impl Into<Target<'a>>, mask: usize, skip: Option<usize>) -> String {
    let c = c.into();
    c.pins
        .iter()
        .enumerate()
        .filter(|(i, _)| Some(*i) != skip)
        .map(|(i, p)| format!("{}{p}", if mask & (1 << i) == 0 { "!" } else { "" }))
        .collect::<Vec<_>>()
        .join(" & ")
}

#[derive(Clone, Copy, PartialEq)]
struct State {
    mask: usize,
    q: Option<bool>,
}

fn states(c: Target<'_>) -> Vec<State> {
    let mut states = vec![];
    for mask in 0..1 << c.pins.len() {
        if c.sequential() {
            for q in [false, true] {
                if c.template() != "LATCH" || mask & 2 == 0 || q == (mask & 1 != 0) {
                    states.push(State { mask, q: Some(q) });
                }
            }
        } else {
            states.push(State { mask, q: None });
        }
    }
    states
}

struct Leakage {
    state: State,
    power: f64,
    rail: f64,
    output: f64,
    gate: Vec<f64>,
}

fn leakage(b: &mut Bench, state: State, mode: PowerMode) -> Result<Leakage> {
    let v = b.spec.rails[0];
    let (c, x) = if let Some(q) = state.q {
        sequential::settled(b, state.mask, q)?
    } else {
        let inputs = b.static_inputs(state.mask, v);
        let mut c = b.circuit(v, &inputs, Fixture::Load(1e-15))?;
        let x = c.operating_point(None, None, &Backend::Sparse)?;
        (c, x)
    };
    let output = zams_solve::voltage(&x, c.node(&b.cell.output.to_ascii_lowercase()).unwrap());
    if b.cell.reference.is_none() {
        let expected = if b.cell.logic(state.mask) { v } else { 0. };
        if !output.is_finite() || (output - expected).abs() > 0.01 * v {
            return Err(format!(
                "DC truth mismatch at {} for input mask {}: {output} V, expected {expected} V",
                b.cell.output, state.mask
            )
            .into());
        }
    }
    let gate: Vec<_> = (0..b.cell.pins.len())
        .map(|i| -zams_solve::voltage(&x, c.branch(&format!("vpin{i}")).unwrap()))
        .collect();
    let rail = mode.dc_power(v, zams_solve::voltage(&x, c.branch("vrail").unwrap()))?;
    // Legacy combinational leakage includes the input sources.
    let mut power = rail;
    if mode == PowerMode::Legacy && state.q.is_none() {
        for (i, current) in gate.iter().enumerate() {
            if state.mask & (1 << i) != 0 {
                power += v * current;
            }
        }
    }
    if !(power * mode.leakage_scale()).is_finite()
        || !rail.is_finite()
        || gate.iter().any(|i| !i.is_finite())
    {
        return Err("non-finite Liberty leakage measurement".into());
    }
    Ok(Leakage {
        state,
        power,
        rail,
        output,
        gate,
    })
}

fn lookup(leaks: &[Leakage], mask: usize, q: Option<bool>) -> &Leakage {
    leaks.iter().find(|l| l.state == State { mask, q }).unwrap()
}

struct Point {
    job: Probe,
    delay: f64,
    transition: f64,
    internal: f64,
    supply: f64,
    cap: [f64; 2],
    reference: f64,
    current: Wave,
    audit: String,
}

fn segment_charge(p: &[(f64, f64)]) -> f64 {
    0.5 * (p[1].0 - p[0].0) * (p[1].1 + p[0].1)
}

fn check_wave(w: &Wave, scale: f64) -> Result<()> {
    if w.len() < 2
        || w.iter()
            .any(|&(t, y)| !t.is_finite() || t < 0. || !(y * scale).is_finite())
        || w.windows(2).any(|p| p[0].0 >= p[1].0)
    {
        return Err("invalid or incomplete Liberty waveform".into());
    }
    Ok(())
}

// Limit pointwise interpolation error, then check the integral of the
// actual retained polygon. Keep times relative to the original stimulus.
fn thin(w: Wave, expected: f64, rail_charge: f64) -> Result<Wave> {
    check_wave(&w, 1e3)?;
    let peak = w.iter().map(|p| p.1.abs()).fold(0., f64::max);
    let mut stack = vec![(0, w.len() - 1)];
    let mut keep = vec![false; w.len()];
    keep[0] = true;
    keep[w.len() - 1] = true;
    while let Some((a, b)) = stack.pop() {
        let (t, i) = w[a];
        let slope = (w[b].1 - i) / (w[b].0 - t);
        let mut worst = peak * 1e-5;
        let mut index = None;
        for (k, &(u, j)) in w.iter().enumerate().take(b).skip(a + 1) {
            let err = (j - i - slope * (u - t)).abs();
            if err > worst {
                worst = err;
                index = Some(k);
            }
        }
        if let Some(k) = index {
            keep[k] = true;
            stack.extend([(a, k), (k, b)]);
        }
    }
    let small: Wave = w
        .iter()
        .zip(keep)
        .filter_map(|(&p, ok)| ok.then_some(p))
        .collect();
    for mut candidate in [small, w] {
        // OpenSTA inverts the first voltage segment at 0 V. An idle
        // prefix gives a zero denominator. Keep one point before onset
        // and check the charge of the exact polygon we will publish.
        if let Some(first) = candidate.iter().position(|p| p.1.abs() > peak * 1e-10) {
            candidate.drain(..first.saturating_sub(1));
        }
        // OpenSTA stores Liberty indices in binary32. Preserve both
        // sides of sharp current steps even when their times alias
        // during parsing or the subsequent ns-to-s conversion.
        for i in 1..candidate.len() {
            let prev = (candidate[i - 1].0 * 1e9) as f32;
            let mut time = (candidate[i].0 * 1e9) as f32;
            if !prev.is_finite() || !time.is_finite() || time * 1e-9 < f32::MIN_POSITIVE {
                return Err("CCS time outside Liberty index range".into());
            }
            if time * 1e-9 <= prev * 1e-9 {
                time = prev.next_up();
                while time * 1e-9 <= prev * 1e-9 {
                    time = time.next_up();
                }
                if !time.is_finite() {
                    return Err("CCS time outside Liberty index range".into());
                }
                candidate[i].0 = f64::from(time) * 1e-9;
            }
        }
        let tolerance = 0.01 * expected.abs();
        let total: f64 = candidate.windows(2).map(segment_charge).sum();
        if (total - expected).abs() > tolerance {
            continue;
        }
        // OpenSTA integrates in binary32, forces the final voltage to VDD
        // and inverts the last segment. Stop at the first sample within
        // 0.01% of full charge so the penultimate voltage stays below VDD
        // even after rounding. Keep the actual sample and recheck its area.
        let limit = 0.9999 * rail_charge.min(expected.abs()).min(total.abs());
        let mut q = 0.;
        for (i, pair) in candidate.windows(2).enumerate() {
            q += segment_charge(pair);
            if limit > 0. && q * expected.signum() >= limit {
                candidate.truncate(i + 2);
                break;
            }
        }
        if (q - expected).abs() <= tolerance {
            return Ok(candidate);
        }
    }
    Err(format!("CCS load charge did not close at {expected:e} C").into())
}

fn combinational(b: &mut Bench, j: Probe) -> Result<(Trace, Window)> {
    let s = b.spec;
    let v = s.rails[0];
    let ramp = s.ramp(j.slew);
    let mut inputs = b.static_inputs(j.arc.mask, v);
    inputs[j.arc.pin] = Source::Pwl(b.edge(ramp, ramp, v, j.input_rise()));
    let window = Window::ramp(s, ramp, j.arc.pin);
    Ok((
        b.transient(v, &inputs, Fixture::Load(j.load), window)?,
        window,
    ))
}

#[derive(Clone, Copy)]
struct Hidden {
    pin: usize,
    mask: usize,
    q: Option<bool>,
    edges: [bool; 2],
}

fn hidden_arcs(c: Target<'_>) -> Vec<Hidden> {
    let mut arcs = vec![];
    for State { mask, q } in states(c) {
        for pin in 0..c.pins.len() {
            let bit = 1 << pin;
            if mask & bit != 0 {
                continue;
            }
            let mut edges = [true; 2];
            if let Some(q) = q {
                let capture = pin == 1 && q != (mask & 1 != 0);
                if c.template() == "LATCH" && (capture || pin == 0 && mask & 2 != 0) {
                    continue;
                }
                edges[0] = !capture;
            } else if c.template() == "PAD" {
                if pin != 0 || mask != 0 {
                    continue;
                }
            } else if c.logic(mask) != c.logic(mask | bit) {
                continue;
            }
            arcs.push(Hidden {
                pin,
                mask,
                q,
                edges,
            });
        }
    }
    arcs
}

fn hidden_energy(
    b: &mut Bench,
    h: Hidden,
    rise: bool,
    slew: f64,
    leaks: &[Leakage],
    cap: f64,
) -> Result<(f64, f64)> {
    let s = b.spec;
    let v = s.rails[0];
    let ramp = s.ramp(slew);
    let bit = 1 << h.pin;
    let before = h.mask | if rise { 0 } else { bit };
    let after = before ^ bit;
    let (inputs, w) = if let Some(q) = h.q {
        let (inputs, w) = sequential::hidden(b, h.pin, before, q, ramp);
        (inputs.to_vec(), w)
    } else {
        let mut inputs = b.static_inputs(before, v);
        inputs[h.pin] = Source::Pwl(b.edge(ramp, ramp, v, rise));
        (inputs, Window::ramp(s, ramp, h.pin))
    };
    let low = s.loads.iter().copied().reduce(f64::min).unwrap();
    let high = s.loads.iter().copied().reduce(f64::max).unwrap();
    let mut measure = |load, extra, step| -> Result<f64> {
        let stop = w.stop + extra;
        let t = b.transient(v, &inputs, Fixture::Load(load), Window { stop, step, ..w })?;
        Ok(t.energy
            - lookup(leaks, before, h.q).rail * (w.mid - w.measure_from)
            - lookup(leaks, after, h.q).rail * (stop - w.mid))
    };
    for step in [w.step, w.step / 2.] {
        let a = measure(low, 0., step)?;
        let b = if high == low {
            a
        } else {
            measure(high, 0., step)?
        };
        let extended = measure(low, 0.5 * s.settle, step)?;
        let center = (a + b) * 0.5;
        let radius = (a - b).abs() * 0.5 + (a - extended).abs();
        if !(center * 1e12).is_finite() || !radius.is_finite() {
            return Err("non-finite Liberty hidden energy".into());
        }
        if radius <= 0.03 * center.abs().max(0.02 * cap * v * v) {
            return Ok((center, radius));
        }
        if step != w.step {
            return Err(crate::Exit::Inconclusive.error(format!(
                "unsettled hidden energy or load dependence: {a:e}, {b:e}, extended {extended:e} J"
            )));
        }
    }
    unreachable!()
}

// DFF data and PAD enable have no propagation arc.
fn extra_charge(b: &mut Bench, pin: usize, slew: f64, load: f64, leaks: &[Leakage]) -> Result<f64> {
    let v = b.spec.rails[0];
    let (t, w, before, after) = if b.cell.template() == "DFF" {
        let (inputs, w) = sequential::condition(b, 1, false, b.spec.ramp(slew));
        let t = b.transient(v, &inputs, Fixture::Load(load), w)?;
        (
            t,
            w,
            lookup(leaks, 0, Some(false)),
            lookup(leaks, 1, Some(false)),
        )
    } else {
        let (t, w) = combinational(
            b,
            Probe {
                arc: Arc {
                    pin,
                    mask: 0,
                    positive: true,
                },
                rise: true,
                grid: true,
                slew,
                load,
            },
        )?;
        (t, w, lookup(leaks, 0, None), lookup(leaks, 1 << pin, None))
    };
    Ok(t.charge.iter().sum::<f64>()
        - before.gate[pin] * (w.mid - w.measure_from)
        - after.gate[pin] * (w.stop - w.mid))
}

// Delay and energy can be signed. Check the actual ns and pJ values since
// a finite SI measurement can overflow during unit conversion.
fn check_point(delay: f64, transition: f64, energy: f64) -> Result<()> {
    if !(delay * 1e9).is_finite() || !(transition * 1e9).is_finite() || transition < 0. {
        return Err("invalid Liberty delay or transition".into());
    }
    if !(energy * 1e12).is_finite() {
        return Err("non-finite Liberty internal energy".into());
    }
    Ok(())
}

pub(super) fn timing(s: &Spec, j: Probe, output: &Wave, w: Window) -> Result<[f64; 2]> {
    check_wave(output, 1.)?;
    let v = s.rails[0];
    let dv = output.last().unwrap().1 - output[0].1;
    let swing = if j.rise { dv } else { -dv };
    if !(0.99 * v..=1.01 * v).contains(&swing) {
        return Err(format!("incomplete output swing {dv} V").into());
    }
    let cross = |f| crossing(output, v * f, j.rise).ok_or("missing output crossing");
    let delay = cross(0.5)? - w.mid;
    let transition = (cross(s.hi)? - cross(s.lo)?).abs() / s.derate;
    Ok([delay, transition])
}

fn characterize(b: &mut Bench, j: Probe, leaks: &[Leakage], mode: PowerMode) -> Result<Point> {
    let s = b.spec;
    let v = s.rails[0];
    let seq = b.cell.sequential();
    let clock_arc = seq && j.arc.pin == 1;
    let input_rise = clock_arc || j.input_rise();
    let (before, after) = if clock_arc {
        // Clock always rises, with data held at the target output.
        let data = usize::from(j.rise);
        (j.arc.mask | data, j.arc.mask | data | (1 << j.arc.pin))
    } else {
        j.masks()
    };
    let initial = lookup(leaks, before, seq.then_some(!j.rise));
    let final_state = lookup(leaks, after, seq.then_some(j.rise));
    let arc = Capture {
        data: j.slew,
        clock: j.slew,
        rise: j.rise,
        load: j.load,
    };
    let mut retries = [s.settle, 4. * s.settle, 16. * s.settle].into_iter();
    let mut settle = 0.;
    let (t, w, pre, post, leak) = loop {
        let (t, w) = if clock_arc {
            arc.clock_arc(b, settle)?
        } else {
            combinational(b, j)?
        };
        let pre = w.mid - w.measure_from;
        let post = w.stop - w.mid;
        let leak = initial.rail * pre + final_state.rail * post;
        // Allow a weak-inversion tail relative to the nominal clock energy.
        // If it exceeds that budget, delay capture and both integrals
        // together until the residual fits the absolute settling bound.
        let residual = (t.initial_power - initial.rail).abs() * pre;
        let limit = if settle == 0. {
            (0.005 * (t.energy - leak).abs()).max(1e-17)
        } else {
            1e-17
        };
        if !clock_arc || (residual.is_finite() && residual <= limit) {
            break (t, w, pre, post, leak);
        }
        let Some(extra) = retries.next() else {
            return Err(crate::Exit::Inconclusive.error(format!(
                "unsettled data edge at clock energy boundary: {residual:e} J exceeds {limit:e} J"
            )));
        };
        settle = extra;
    };
    let [delay, transition] = timing(s, j, &t.output, w)?;
    let dv = t.output.last().unwrap().1 - t.output[0].1;
    // During a linear ramp the conductive current changes continuously.
    // Each half differs from its endpoint baseline by a triangle of
    // base ramp/2 and height (I_after - I_before)/2.
    let i_before = initial.gate[j.arc.pin];
    let i_after = final_state.gate[j.arc.pin];
    let correction = (i_after - i_before) * s.ramp(j.slew) / 8.;
    let gate = [i_before * pre + correction, i_after * post - correction];
    let cap = [0, 1].map(|i| {
        let displacement = t.charge[i] - gate[i];
        // A purely resistive pin can cancel down to the rounding error
        // of the per-step charge sum. Bound it relative to that sum.
        let roundoff = t.output.len() as f64 * f64::EPSILON * t.charge[i].abs();
        if displacement.is_finite() && displacement.abs() <= roundoff {
            0.
        } else {
            displacement / (if input_rise { v / 2. } else { -v / 2. })
        }
    });
    if cap.iter().any(|c| !(c * 1e12).is_finite() || *c < 0.) {
        return Err(format!(
            "{} {}: invalid receiver capacitance {cap:?} F",
            b.cell.name, b.cell.pins[j.arc.pin]
        )
        .into());
    }
    // Only remove the load charge delivered inside the energy window.
    // The earlier CCS trace can still include conditioning feedthrough.
    let energy_swing = if clock_arc {
        let i = t.output.partition_point(|p| p.0 < w.measure_from);
        if i == 0 || i == t.output.len() {
            return Err("clock energy boundary outside measured waveform".into());
        }
        let (a, x) = t.output[i - 1];
        let (b, y) = t.output[i];
        t.output.last().unwrap().1 - (x + (y - x) * (w.measure_from - a) / (b - a))
    } else {
        dv
    };
    let internal = mode.internal(s, j, &t, leak, energy_swing)?;
    check_point(delay, transition, internal)?;
    // A settled output can hide a charging internal node. Estimate the
    // energy of another half settling interval at the mean excess rail
    // power of the last tenth. Use the hidden-arc 3% tolerance and the
    // clock boundary's absolute floor for nearly cancelling energies.
    let residual = 5. * (t.tail_energy - final_state.rail * (0.1 * s.settle)).abs();
    if !residual.is_finite() || residual > (0.03 * internal.abs()).max(1e-17) {
        return Err(crate::Exit::Inconclusive.error(format!(
            "unsettled power measurement, increase settle_ps (rail energy tail {residual:e} J)"
        )));
    }
    let audit = if s.audit {
        let raw = [
            j.slew,
            j.load,
            w.mid,
            delay,
            transition,
            internal,
            t.energy,
            leak,
            dv,
            cap[0],
            cap[1],
            t.charge.iter().sum(),
        ];
        if raw.iter().any(|x| !x.is_finite()) {
            return Err("non-finite Liberty audit measurement".into());
        }
        format!(
            r#"{{"cell":"{}","pin":"{}","mask":{},"rise":{},"raw":{raw:?},"output":{:?},"meter":{:?}}}"#,
            b.cell.name,
            b.cell.pins[j.arc.pin],
            j.arc.mask,
            j.rise,
            flatten(&t.output),
            flatten(&t.current)
        )
    } else {
        String::new()
    };
    let current = thin(t.current, j.load * dv, j.load * v)?;
    Ok(Point {
        job: j,
        delay,
        transition,
        internal,
        supply: t.energy - leak,
        cap,
        reference: w.mid,
        current,
        audit,
    })
}
fn flatten(w: &Wave) -> Vec<f64> {
    w.iter().flat_map(|&(t, v)| [t, v]).collect()
}

// Reintegrate the two input charge windows directly from the transistor
// deck. This also works on replay, without an audit log or a regenerated lib.
pub(super) fn receiver_caps(spec: &Spec, probes: &[Probe]) -> Result<Vec<[f64; 2]>> {
    let mut s = spec.clone();
    s.step *= 0.5;
    let cell = s.cells[0];
    let (leaks, _) = sweep(&s, cell, &states(cell.into()), |b, &m| {
        leakage(b, m, PowerMode::Legacy)
    })?;
    let (caps, _) = sweep(&s, cell, probes, |b, &p| {
        Ok(characterize(b, p, &leaks, PowerMode::Legacy)?.cap)
    })?;
    Ok(caps)
}

fn numbers(v: impl Iterator<Item = f64>) -> String {
    v.map(|x| format!("{x:.14e}"))
        .collect::<Vec<_>>()
        .join(", ")
}

pub(super) fn table(
    out: &mut String,
    kind: &str,
    template: &str,
    cols: usize,
    values: impl Iterator<Item = f64>,
) {
    let rows = table_rows(cols, values);
    writeln!(out, "        {kind} ({template}) {{ values ({rows}); }}").unwrap();
}

fn table_rows(cols: usize, values: impl Iterator<Item = f64>) -> String {
    let values: Vec<_> = values.collect();
    values
        .chunks(cols)
        .map(|r| format!("\"{}\"", numbers(r.iter().copied())))
        .collect::<Vec<_>>()
        .join(", \\\n          ")
}

fn vector(out: &mut String, p: &Point) {
    writeln!(out,"          vector (ccs) {{\n            reference_time : {:.14e};\n            index_1 (\"{:.14e}\");\n            index_2 (\"{:.14e}\");\n            index_3 (\"{}\");\n            values (\"{}\");\n          }}",p.reference*1e9,p.job.slew*1e9,p.job.load*1e12,numbers(p.current.iter().map(|p|p.0*1e9)),numbers(p.current.iter().map(|p|p.1*1e3))).unwrap();
}

fn constraints(
    out: &mut String,
    s: &Spec,
    c: Target<'_>,
    load: f64,
    slews: &[f64],
) -> Result<usize> {
    let mut jobs = vec![];
    for rise in [true, false] {
        for &data in slews {
            for &clock in slews {
                jobs.push(Capture {
                    rise,
                    data,
                    clock,
                    load,
                })
            }
        }
    }
    let (edges, n) = sweep(s, c, &jobs, |b, j| j.constraints(b))?;
    let sense = if c.template() == "LATCH" {
        "falling"
    } else {
        "rising"
    };
    for (i, kind) in ["setup", "hold"].into_iter().enumerate() {
        writeln!(
            out,
            "      timing () {{ related_pin : \"clk\"; timing_type : {kind}_{sense};"
        )
        .unwrap();
        for (k, name) in ["rise_constraint", "fall_constraint"]
            .into_iter()
            .enumerate()
        {
            // Hold probes transition away from the captured bit.
            let half = edges.len() / 2;
            let start = (k ^ i) * half;
            table(
                out,
                name,
                "check",
                slews.len(),
                edges[start..start + half]
                    .iter()
                    .map(|e| e[i] as f64 * 1e-6),
            );
        }
        out.push_str("      }\n");
    }
    Ok(n)
}

pub(super) fn library(s: &Spec, slews: &[f64], loads: &[f64]) -> String {
    // The macro writer emits its own temperature with the supply maps.
    header(s, slews, loads, PowerMode::Legacy, None)
}

fn header(s: &Spec, slews: &[f64], loads: &[f64], mode: PowerMode, temp: Option<f64>) -> String {
    let mut out = String::from("library (zams) {\n  delay_model : table_lookup;\n  time_unit : \"1ns\";\n  voltage_unit : \"1V\";\n  current_unit : \"1mA\";\n");
    mode.header(&mut out, s);
    if let Some(temp) = temp {
        writeln!(out, "  nom_temperature : {temp};").unwrap();
    }
    if let Some(corner) = &s.corner {
        writeln!(
            out,
            "  operating_conditions ({}) {{ voltage : {}; temperature : {}; }}",
            corner.name, corner.vdd, corner.temp_c
        )
        .unwrap();
        writeln!(out, "  default_operating_conditions : {};", corner.name).unwrap();
    }
    if s.mac.is_none() {
        writeln!(out, "  voltage_map (VDD, {});", s.rails[0]).unwrap();
    }
    writeln!(out, "  slew_derate_from_library : {};", s.derate).unwrap();
    for edge in ["rise", "fall"] {
        writeln!(out,"  input_threshold_pct_{edge} : 50;\n  output_threshold_pct_{edge} : 50;\n  slew_lower_threshold_pct_{edge} : {};\n  slew_upper_threshold_pct_{edge} : {};",s.lo*100.,s.hi*100.).unwrap();
    }
    let a = numbers(slews.iter().map(|x| x * 1e9));
    let b = numbers(loads.iter().map(|x| x * 1e12));
    for (group, name, v1, v2, index) in [
        (
            "lu_table",
            "delay",
            "input_net_transition",
            "total_output_net_capacitance",
            &b,
        ),
        (
            "power_lut",
            "energy",
            "input_transition_time",
            "total_output_net_capacitance",
            &b,
        ),
        (
            "lu_table",
            "check",
            "constrained_pin_transition",
            "related_pin_transition",
            &a,
        ),
    ] {
        writeln!(out,"  {group}_template ({name}) {{\n    variable_1 : {v1};\n    variable_2 : {v2};\n    index_1 (\"{a}\");\n    index_2 (\"{index}\");\n  }}").unwrap();
    }
    writeln!(out, r#"  power_lut_template (passive) {{ variable_1 : input_transition_time; index_1 ("{a}"); }}"#).unwrap();
    out.push_str("  output_current_template (ccs) {\n    variable_1 : input_net_transition;\n    variable_2 : total_output_net_capacitance;\n    variable_3 : time;\n  }\n");
    out
}

fn sorted_axis(values: &[f64], scale: f64) -> Result<Vec<f64>> {
    let mut axis = values.to_vec();
    axis.sort_by(f64::total_cmp);
    if axis.is_empty() {
        return Err("empty Liberty axis".into());
    }
    // Match the printed units, then OpenSTA's binary32 conversion back
    // to SI. Distinct input decimals can collapse at either step.
    let mut previous = None;
    for &value in &axis {
        let index = format!("{:.14e}", value * scale).parse::<f32>()?;
        let si = index * scale.recip() as f32;
        if !si.is_finite()
            || si < 0.
            || (value != 0. && si == 0.)
            || previous.is_some_and(|prev| si <= prev)
        {
            return Err("nonmonotone rounded Liberty axis".into());
        }
        previous = Some(si);
    }
    Ok(axis)
}

fn check_macro(report: &Report) -> Result<()> {
    for model in &report.models {
        for sample in model.samples.iter().flatten() {
            check_point(sample.delay, sample.slew, sample.energy)?;
        }
    }
    // The macro report retains total power but individual rails and pin
    // capacitances are only available here in their serialized units.
    // Check numeric attributes only: e.g. "inf" is a legal terminal name.
    for line in report.text.lines().map(str::trim_start) {
        let kind =
            if line.starts_with("cell_leakage_power :") || line.starts_with("leakage_power (") {
                "leakage"
            } else if line.starts_with("capacitance :") {
                "capacitance"
            } else {
                continue;
            };
        let value = line.rsplit_once(" : ").and_then(|(_, s)| s.split_once(';'));
        if !value.is_some_and(|(v, _)| v.parse::<f64>().is_ok_and(f64::is_finite)) {
            return Err(format!("non-finite Liberty macro {kind}").into());
        }
    }
    Ok(())
}

pub fn generate(s: &Spec) -> Result<Report> {
    generate_with_options(s, PowerMode::Legacy, &mut lvf::Run::default())
}

pub(super) fn generate_with_options(
    s: &Spec,
    mode: PowerMode,
    variation: &mut lvf::Run,
) -> Result<Report> {
    let slews = sorted_axis(&s.slews, 1e9)?;
    let loads = sorted_axis(&s.loads, 1e12)?;
    if let Some(m) = &s.mac {
        let report = super::macro_cell::generate(s, m)?;
        check_macro(&report)?;
        return Ok(report);
    }
    let (extracted, wrapper) = super::extract::prepare(s, mode)?;
    let temp = s.temperature(
        wrapper
            .as_ref()
            .or_else(|| extracted.first().map(|x| &x.deck)),
    )?;
    let mut report = Report {
        text: header(s, &slews, &loads, mode, Some(temp)),
        ..Default::default()
    };
    let inputs: Vec<Vec<_>> = extracted
        .iter()
        .map(|x| x.pins.iter().map(String::as_str).collect())
        .collect();
    let mut targets = Vec::new();
    if extracted.is_empty() {
        for &c in &s.cells {
            targets.push(Target {
                deck: wrapper.as_ref(),
                ..c.into()
            });
        }
    }
    for (x, pins) in extracted.iter().zip(&inputs) {
        targets.push(Target {
            name: &x.name,
            output: &x.output,
            pins,
            function: &x.function,
            truth: x.truth,
            reference: None,
            deck: Some(&x.deck),
        });
    }
    for c in targets {
        if let Some(deck) = c.deck {
            report.inputs.extend(deck.inputs.iter().cloned());
        }
        let model = variation.model(s, c)?;
        let out = &mut report.text;
        let (leaks, n) = sweep(s, c, &states(c), |b, &m| leakage(b, m, mode))?;
        report.fallbacks += n;
        let mean =
            leaks.iter().map(|l| l.power).sum::<f64>() * mode.leakage_scale() / leaks.len() as f64;
        if !mean.is_finite() {
            return Err("non-finite Liberty cell leakage power".into());
        }
        writeln!(
            out,
            "  cell ({}) {{\n    cell_leakage_power : {mean:.14e};",
            c.name
        )
        .unwrap();
        for l in &leaks {
            report.checks.limit(s.max_leakage, l.power, 0., "leakage W");
            let mut condition = when(c, l.state.mask, None);
            if let Some(q) = l.state.q {
                condition.push_str(if q { " & iq" } else { " & !iq" });
            }
            writeln!(
                out,
                "    leakage_power () {{ when : \"{}\"; value : {:.14e}; }}",
                condition,
                l.power * mode.leakage_scale()
            )
            .unwrap();
        }
        match c.template() {
            "DFF" => {
                out.push_str("    ff (iq, iqn) { clocked_on : \"clk\"; next_state : \"d\"; }\n")
            }
            "LATCH" => out.push_str("    latch (iq, iqn) { enable : \"clk\"; data_in : \"d\"; }\n"),
            _ => (),
        }
        let mut charges = vec![Vec::new(); c.pins.len()];
        let mut output = String::new();
        let out = &mut output;
        writeln!(
            out,
            "    pin ({}) {{ direction : output; function : \"{}\";",
            c.output, c.function
        )
        .unwrap();
        if c.template() == "PAD" {
            out.push_str("      three_state : \"!en\";\n");
        }
        let arcs = arcs(c);
        if c.reference.is_none() {
            let truth: Vec<_> = leaks
                .iter()
                .map(|l| u8::from(c.logic(l.state.mask)))
                .collect();
            let dc: Vec<_> = leaks.iter().map(|l| l.output).collect();
            report.extracted.push(format!(
                r#"{{"cell":"{}","inputs":[{}],"output":"{}","function":"{}","truth":{truth:?},"dc_v":{dc:?},"timing_groups":{}}}"#,
                c.name, crate::quoted_list(c.pins), c.output, c.function, arcs.len()
            ));
        }
        for arc in arcs {
            let jobs: Vec<_> = [true, false]
                .into_iter()
                .flat_map(|rise| Probe::grid(s, arc, rise))
                .collect();
            let (mut pts, n) = sweep(s, c, &jobs, |b, &j| characterize(b, j, &leaks, mode))?;
            report.fallbacks += n;
            pts.sort_by(|p, q| {
                q.job
                    .rise
                    .cmp(&p.job.rise)
                    .then(p.job.slew.total_cmp(&q.job.slew))
                    .then(p.job.load.total_cmp(&q.job.load))
            });
            for p in &pts {
                report.grid.push(Timing {
                    delay: p.delay * 1e12,
                    slew: p.transition * 1e12,
                });
                // Both receiver capacitances span half of the rail swing.
                charges[arc.pin].push((p.cap[0] + p.cap[1]) * 0.5 * s.rails[0]);
            }
            let halves = [&pts[..pts.len() / 2], &pts[pts.len() / 2..]];
            if mode != PowerMode::Legacy {
                for (rise, fall) in halves[0].iter().zip(halves[1]) {
                    report.balance.cycle(
                        s.rails[0],
                        rise.job.load,
                        rise.supply + fall.supply,
                        [rise.internal, fall.internal],
                    )?;
                }
            }
            let condition = when(c, arc.mask, Some(arc.pin));
            let mut attr = format!("related_pin : \"{}\";", c.pins[arc.pin]);
            let clock_arc = c.sequential() && arc.pin == 1;
            if !condition.is_empty() && !clock_arc {
                write!(attr, " when : \"{condition}\";").unwrap();
            }
            let sense = if clock_arc {
                "non_unate"
            } else if arc.positive {
                "positive_unate"
            } else {
                "negative_unate"
            };
            writeln!(out, "      timing () {{ {attr} timing_sense : {sense};").unwrap();
            if clock_arc {
                out.push_str("        timing_type : rising_edge;\n");
            } else if c.template() == "LATCH" {
                out.push_str("        timing_type : combinational;\n");
            }
            for (i, edge) in ["rise", "fall"].into_iter().enumerate() {
                let grid = halves[i];
                let cols = loads.len();
                for row in grid.chunks(cols) {
                    if row.windows(2).any(|p| {
                        rounded(p[1].delay) < rounded(p[0].delay)
                            || rounded(p[1].transition) < rounded(p[0].transition)
                    }) {
                        return Err(format!(
                            "{} {} {edge}: nonmonotone rounded timing vs load",
                            c.name, c.pins[arc.pin]
                        )
                        .into());
                    }
                }
                table(
                    out,
                    &format!("cell_{edge}"),
                    "delay",
                    cols,
                    grid.iter().map(|p| p.delay * 1e9),
                );
                table(
                    out,
                    &format!("{edge}_transition"),
                    "delay",
                    cols,
                    grid.iter().map(|p| p.transition * 1e9),
                );
                if let Some(model) = &model {
                    let points = grid.iter().map(|p| (p.job, [p.delay, p.transition]));
                    let sigma = variation.grid(s, model, points)?;
                    // A centered first-order Gaussian has identical one-sided sigmas.
                    for (k, kind) in [format!("cell_{edge}"), format!("{edge}_transition")]
                        .iter()
                        .enumerate()
                    {
                        let rows = table_rows(cols, sigma.iter().map(|pair| pair[k] * 1e9));
                        for side in ["early", "late"] {
                            writeln!(out, "        ocv_sigma_{kind} (delay) {{ sigma_type : {side}; values ({rows}); }}").unwrap();
                        }
                    }
                }
                if !clock_arc || i == 0 {
                    for k in 0..2 {
                        table(
                            out,
                            &format!("receiver_capacitance{}_{edge}", k + 1),
                            "delay",
                            cols,
                            halves[if arc.positive { i } else { 1 - i }]
                                .iter()
                                .map(|p| p.cap[k] * 1e12),
                        );
                    }
                }
                writeln!(out, "        output_current_{edge} () {{").unwrap();
                for p in grid {
                    vector(out, p);
                }
                out.push_str("        }\n");
            }
            writeln!(out, "      }}\n      internal_power () {{ {attr}").unwrap();
            for (grid, edge) in halves.into_iter().zip(["rise", "fall"]) {
                table(
                    out,
                    &format!("{edge}_power"),
                    "energy",
                    loads.len(),
                    grid.iter().map(|p| p.internal * 1e12),
                );
            }
            out.push_str("      }\n");
            if s.audit {
                report.audit.extend(pts.into_iter().map(|p| p.audit));
            }
        }
        let out = &mut report.text;
        let hidden = hidden_arcs(c);
        for (i, &pin) in c.pins.iter().enumerate() {
            if charges[i].is_empty() {
                let (q, n) = sweep(s, c, &[i], |b, &pin| {
                    extra_charge(b, pin, slews[0], loads[0], &leaks)
                })?;
                report.fallbacks += n;
                charges[i] = q;
            }
            let q = charges[i].iter().sum::<f64>() / charges[i].len() as f64;
            let cap = q / s.rails[0] * 1e12;
            // A resistive input with no charge storage has exactly zero capacitance.
            if !cap.is_finite() || cap < 0. {
                return Err(format!("{} {pin}: invalid input capacitance {cap} pF", c.name).into());
            }
            if s.audit {
                report.pin_charges.push(format!(
                    r#"{{"cell":"{}","pin":"{pin}","charge":{q:?}}}"#,
                    c.name
                ));
            }
            writeln!(out, "    pin ({pin}) {{ direction : input;").unwrap();
            writeln!(out, "      capacitance : {cap:.14e};").unwrap();
            if c.sequential() && pin == "clk" {
                out.push_str("      clock : true;\n");
            }
            let mut passive = hidden.iter().copied().filter(|h| h.pin == i).peekable();
            // Some SPICE models specify no input storage. There is then no
            // charge scale for certifying tiny passive supply energies. Never
            // publish unverified power or skip a requested hidden-power limit.
            if c.reference.is_none()
                && cap == 0.
                && s.max_hidden.is_none()
                && passive.peek().is_some()
            {
                report.warnings.push(format!(
                    "{} {pin}: zero input charge, hidden power not_characterized",
                    c.name
                ));
                out.push_str("    }\n");
                continue;
            }
            for h in passive {
                let mut condition = when(c, h.mask, Some(i));
                if let Some(q) = h.q {
                    condition.push_str(if q { " & iq" } else { " & !iq" });
                }
                if condition.is_empty() {
                    out.push_str("      internal_power () {\n");
                } else {
                    writeln!(out, "      internal_power () {{ when : \"{condition}\";").unwrap();
                }
                for (k, name) in ["rise_power", "fall_power"].into_iter().enumerate() {
                    let (values, n) = sweep(s, c, &slews, |b, &slew| {
                        if !h.edges[k] {
                            return Ok((0., 0.));
                        }
                        hidden_energy(b, h, k == 0, slew, &leaks, cap * 1e-12)
                    })?;
                    report.fallbacks += n;
                    table(
                        out,
                        name,
                        "passive",
                        slews.len(),
                        values.iter().map(|p| p.0 * 1e12),
                    );
                    for &(value, radius) in &values {
                        report.checks.limit(s.max_hidden, value, radius, "hidden J");
                    }
                    if s.audit {
                        for (&slew, &(energy, radius)) in slews.iter().zip(&values) {
                            report.hidden.push(format!(r#"{{"cell":"{}","pin":"{pin}","when":"{condition}","edge":"{name}","slew":{slew:?},"energy":{energy:?},"radius":{radius:?}}}"#,c.name));
                        }
                    }
                }
                out.push_str("      }\n");
            }
            if c.template() == "PAD" && pin == "en" {
                report
                    .warnings
                    .push("PAD en three-state power not_characterized".into());
            }
            if c.sequential() && pin == "d" {
                report.fallbacks += constraints(out, s, c, *loads.last().unwrap(), &slews)?;
            }
            out.push_str("    }\n");
        }
        out.push_str(&output);
        out.push_str("    }\n  }\n");
    }
    report.text.push_str("}\n");
    Ok(report)
}
fn rounded(x: f64) -> f64 {
    format!("{:.14e}", x * 1e9).parse().unwrap()
}
