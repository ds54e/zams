//! Frozen-state transient AC (`zams sim --actimes T1,T2,...`).
//!
//! A dedicated transient pass lands an accepted step exactly on every
//! requested time, gates the frozen state with
//! [`zams_cli::error_bars::check_actimes_settled`] and only then linearizes
//! `G(x(t_k)) + j 2πf C(x(t_k))` for the deck's `.ac` sweep. An unsettled
//! snapshot never reports a small-signal response and fails closed with
//! exit 5 (`ACTIMES_UNSETTLED`).

use crate::deck::Probe;
use crate::outcome::{CodedError, Exit};
use crate::Result;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use zams_cli::error_bars::{
    check_actimes_settled, ActimesSettlement, DI_RECAPTURE_TOL, DV_RECAPTURE_TOL,
};
use zams_cli::quote_json;
use zams_solve::linear::Backend;
use zams_solve::{Circuit, Node, Simulator};

/// Upper bound on requested snapshots.
pub(super) const MAX_ACTIMES: usize = 64;

// Flags that keep their ordinary meaning in the frozen-state pass.
const ALLOWED: &[&str] = &[
    "--netlist",
    "--probe",
    "--actimes",
    "--uic",
    "--set",
    "--param-seed",
    "--temp",
    "--osdi",
    "--osdi-dir",
];

fn usage(message: impl ToString) -> Box<dyn std::error::Error> {
    Exit::Usage.error(message)
}

fn coded(
    exit: Exit,
    code: &'static str,
    file: &Path,
    hint: &'static str,
    message: String,
) -> Box<dyn std::error::Error> {
    Box::new(CodedError {
        exit,
        code,
        file: file.display().to_string(),
        line: 0,
        object: "--actimes".into(),
        hint,
        message,
    })
}

/// Parse comma-separated SPICE times. A list without any entry parses as
/// empty so the range check, not the parser, rejects it
/// (`ACTIMES_INVALID_RANGE`). A missing entry between times is a syntax error.
pub(super) fn parse_times(spec: &str) -> Result<Vec<f64>> {
    if spec.split(',').all(|item| item.trim().is_empty()) {
        return Ok(Vec::new());
    }
    let mut times = Vec::new();
    for item in spec.split(',') {
        let item = item.trim();
        if item.is_empty() {
            return Err(usage(format!("--actimes has an empty entry in {spec:?}")));
        }
        if times.len() == MAX_ACTIMES {
            return Err(usage(format!(
                "--actimes accepts at most {MAX_ACTIMES} times"
            )));
        }
        let t = crate::expr::scalar(item)
            .map_err(|_| usage(format!("--actimes requires SPICE times, got {item:?}")))?;
        times.push(t);
    }
    Ok(times)
}

struct Output {
    label: String,
    p: Node,
    n: Node,
}

fn outputs(spec: &str, circuit: &Circuit) -> Result<Vec<Output>> {
    let mut out = Vec::new();
    for label in crate::deck::probe::list(spec) {
        let probe = Probe::waveform(label)?;
        let (p, n) = match &probe {
            Probe::Voltage(pair) => {
                let (p, n) = pair.split_once(',').unwrap_or((pair.as_str(), "0"));
                let node = |name: &str| {
                    circuit
                        .node(name)
                        .ok_or_else(|| crate::outcome::input(format!("unknown node {name}")))
                };
                (node(p)?, node(n)?)
            }
            Probe::Current(name) => (
                circuit
                    .branch(name)
                    .ok_or_else(|| crate::outcome::input(format!("unknown branch {name}")))?,
                zams_solve::GROUND,
            ),
            Probe::Device(_) => {
                return Err(usage("--actimes accepts only v(NODE[,REF]) or i(BRANCH)"));
            }
        };
        out.push(Output {
            label: label.to_ascii_lowercase(),
            p,
            n,
        });
    }
    if out.is_empty() {
        return Err(usage(
            "--actimes requires --probe v(NODE[,REF]) or i(BRANCH)",
        ));
    }
    Ok(out)
}

fn max_abs(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0., |m: f64, v| {
        if m.is_nan() || v.is_nan() {
            f64::NAN
        } else {
            m.max(v.abs())
        }
    })
}

// Accepted (time, state) history retained for the drift estimates.
struct History {
    points: Vec<(f64, Vec<f64>)>,
}

impl History {
    fn push(&mut self, t: f64, x: &[f64]) {
        if self.points.len() == 3 {
            self.points.remove(0);
        }
        self.points.push((t, x.to_vec()));
    }
}

fn class_maxima(branches: &BTreeSet<usize>, values: impl Iterator<Item = f64>) -> (f64, f64) {
    let (mut v, mut i) = (0f64, 0f64);
    for (row, value) in values.enumerate() {
        let slot = if branches.contains(&row) {
            &mut i
        } else {
            &mut v
        };
        *slot = if slot.is_nan() || value.is_nan() {
            f64::NAN
        } else {
            slot.max(value.abs())
        };
    }
    (v, i)
}

// A small branch current can be the difference of large KCL terms. Sum
// their magnitudes before cancellation, only at rows fed by a branch.
fn max_kcl_flow(sim: &Simulator, branches: &BTreeSet<usize>, h: f64) -> Result<f64> {
    if branches.is_empty() {
        return Ok(0.);
    }
    let (g, c) = sim.circuit.jacobians(sim.time, &sim.x)?;
    let flow = |row: &[(usize, f64)]| row.iter().map(|&(j, a)| (a * sim.x[j]).abs()).sum::<f64>();
    let terminals = (0..g.dim()).filter(|&i| {
        !branches.contains(&i)
            && g.row(i)
                .iter()
                .any(|&(j, a)| a != 0. && branches.contains(&j))
    });
    Ok(max_abs(
        terminals.map(|i| flow(g.row(i)) + flow(c.row(i)) / h),
    ))
}

fn settlement(
    sim: &Simulator,
    branches: &BTreeSet<usize>,
    history: &History,
    window: f64,
) -> Result<ActimesSettlement> {
    let split = |a: &[f64], b: &[f64]| class_maxima(branches, a.iter().zip(b).map(|(x, y)| x - y));
    let (residual, dc) = sim
        .circuit
        .frozen_dc_recapture(sim.time, &sim.x, &Backend::Auto)?;
    let equilibrium_distance = max_abs(residual.into_iter());
    let (mut dv, mut di) = match dc {
        Some(dc) => split(&dc, &sim.x),
        None => (f64::INFINITY, f64::INFINITY),
    };
    let points = history.points.as_slice();
    let h1 = match points {
        [.., (t1, _), (t2, _)] => t2 - t1,
        _ => window, // No accepted step yet at t = 0.
    };
    let (max_v, max_i) = class_maxima(branches, sim.x.iter().copied());
    let roundoff = |peak: f64| {
        if peak.is_finite() {
            64. * f64::EPSILON * peak
        } else {
            0.
        }
    };
    let current_floor = roundoff(max_i.max(max_kcl_flow(sim, branches, h1)?));
    let mut g2_growth = 0.;
    if let [earlier @ .., (t1, x1), (t2, x2)] = points {
        let (sv, si) = split(x2, x1);
        // Project both rates over at least one print interval. A forced
        // landing can be arbitrarily shorter than the normal step.
        let scale = (window / h1).max(1.);
        dv = max_abs([dv, sv * scale].into_iter());
        di = max_abs([di, si * scale].into_iter());
        if let [(t0, x0)] = earlier {
            let (pv, pi) = split(x1, x0);
            let h0 = t1 - t0;
            // Estimate h * Re(s) from consecutive drift rates.
            let growth = |previous: f64, current: f64, floor: f64, tol: f64| {
                if current <= floor || current * scale <= 1e-3 * tol {
                    return 0.;
                }
                if previous == 0. {
                    return f64::INFINITY;
                }
                let log_ratio = current.ln() - h1.ln() - (previous.ln() - h0.ln());
                log_ratio.max(0.) * (2. * h1 / (h0 + h1))
            };
            let voltage_growth = growth(pv, sv, roundoff(max_v), DV_RECAPTURE_TOL);
            let current_growth = growth(pi, si, current_floor, DI_RECAPTURE_TOL);
            g2_growth = voltage_growth.max(current_growth);
            if h1 < window {
                // A tiny step can round away the entire change. Also
                // measure the slope across both accepted intervals.
                let (v, i) = split(x2, x0);
                let scale = window / (t2 - t0);
                dv = max_abs([dv, v * scale].into_iter());
                di = max_abs([di, i * scale].into_iter());
            }
        }
    }
    // Test the full projected drift so a short landing cannot hide a ramp.
    if di <= current_floor {
        di = 0.;
    }
    Ok(ActimesSettlement {
        dv,
        di,
        equilibrium_distance,
        g2_growth,
    })
}

fn json_number(v: f64) -> String {
    if v.is_finite() {
        format!("{v:e}")
    } else {
        "null".into()
    }
}

pub(super) fn run(flags: BTreeMap<String, String>) -> Result<()> {
    if crate::outcome::active() && !crate::outcome::report().csv_files.is_empty() {
        return Err(usage("--actimes cannot be combined with -o FILE.csv"));
    }
    for (flag, value) in &flags {
        // `--json` reaches commands as `--json-out -`; snapshots live in its summary.
        let json_stdout = flag == "--json-out" && value == "-";
        if !ALLOWED.contains(&flag.as_str()) && !json_stdout {
            return Err(usage(format!("--actimes cannot be combined with {flag}")));
        }
    }
    let times = parse_times(&flags["--actimes"])?;
    let probes = flags
        .get("--probe")
        .ok_or_else(|| usage("--actimes requires --probe v(NODE[,REF]) or i(BRANCH)"))?
        .clone();
    let path = Path::new(
        flags
            .get("--netlist")
            .ok_or_else(|| usage("missing --netlist"))?,
    );
    crate::outcome::phase(Exit::Input);
    let deck = crate::deck::load_transient_deck(path, &flags)?;
    let (window, t_stop) = deck
        .tran
        .ok_or_else(|| crate::outcome::input("--actimes requires a .tran card in the deck"))?;
    deck.ac
        .ok_or_else(|| crate::outcome::input("--actimes requires an .ac card in the deck"))?;
    let frequencies = crate::analysis::prepare_sweep(&deck, "ac", &flags)?;
    let calm = ActimesSettlement {
        dv: 0.,
        di: 0.,
        equilibrium_distance: 0.,
        g2_growth: 0.,
    };
    let range = check_actimes_settled(&times, 0., t_stop, &calm);
    if range.exit_code != 0 {
        crate::outcome::field("reason_code", quote_json(range.reason_code));
        return Err(coded(
            Exit::Input,
            range.reason_code,
            path,
            "list strictly increasing finite times within [0, tstop]",
            format!(
                "--actimes {:?} must list strictly increasing times within [0, {t_stop:e}]",
                flags["--actimes"]
            ),
        ));
    }
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
    let circuit = deck.circuit()?;
    let outputs = outputs(&probes, &circuit)?;
    let branches: BTreeSet<usize> = circuit.branch_rows().map(|n| n.0).collect();
    let resistances = deck.resistances(&circuit)?;
    crate::outcome::phase(Exit::Exec);
    let mut sim = super::start_transient(&deck, circuit, deck.transient_config()?, &resistances)?;
    let jumps = super::prepare_transient(&mut sim, &deck, &resistances)?;
    let mut history = History {
        points: Vec::with_capacity(3),
    };
    history.push(sim.time, &sim.x);

    let json = crate::outcome::json();
    let mut text = String::new();
    let mut snapshots = Vec::with_capacity(times.len());
    let mut unsettled = Vec::new();
    for &t in &times {
        while sim.time < t {
            let (step, _) = crate::measure::transient_step(
                &mut sim,
                t,
                &jumps,
                &super::Projection::Accepted,
                &mut [],
                |_, _, _| Ok(()),
            )?;
            resistances.check_endpoint(&sim, &step)?;
            sim.recycle_step(step);
            history.push(sim.time, &sim.x);
        }
        if sim.time != t {
            return Err(crate::outcome::execution(format!(
                "transient did not land on --actimes {t:e} (reached {:e})",
                sim.time
            )));
        }
        let s = settlement(&sim, &branches, &history, window)?;
        let outcome = check_actimes_settled(&[t], 0., t_stop, &s);
        let settlement_json = format!(
            r#"{{"dv":{},"di":{},"equilibrium_distance":{},"g2_growth":{}}}"#,
            json_number(s.dv),
            json_number(s.di),
            json_number(s.equilibrium_distance),
            json_number(s.g2_growth)
        );
        writeln!(
            text,
            "# actimes t={t:e} reason_code={} dv={:e} di={:e} equilibrium_distance={:e} g2_growth={:e}",
            outcome.reason_code, s.dv, s.di, s.equilibrium_distance, s.g2_growth
        )?;
        let ac_json = if outcome.exit_code == 0 {
            let points = sim.circuit.map_ac_frequencies_at_state(
                &frequencies,
                (t, &sim.x),
                20,
                &Backend::Auto,
                |point| point,
            )?;
            let mut columns = vec![quote_json("frequency")];
            text.push_str("frequency");
            for o in &outputs {
                write!(text, ",mag({0}),phase_deg({0})", o.label)?;
                columns.push(quote_json(&format!("mag({})", o.label)));
                columns.push(quote_json(&format!("phase_deg({})", o.label)));
            }
            text.push('\n');
            let mut rows = Vec::with_capacity(points.len());
            for point in &points {
                let mut row = vec![json_number(point.frequency_hz)];
                write!(text, "{:e}", point.frequency_hz)?;
                for o in &outputs {
                    let at = |n: Node| {
                        if n == zams_solve::GROUND {
                            Default::default()
                        } else {
                            point.x[n.0]
                        }
                    };
                    let v = at(o.p) - at(o.n);
                    let (mag, phase) = (v.abs(), v.im.atan2(v.re).to_degrees());
                    write!(text, ",{mag:e},{phase:e}")?;
                    row.push(json_number(mag));
                    row.push(json_number(phase));
                }
                text.push('\n');
                rows.push(format!("[{}]", row.join(",")));
            }
            format!(
                r#"{{"columns":[{}],"rows":[{}]}}"#,
                columns.join(","),
                rows.join(",")
            )
        } else {
            // Never report a small-signal response for a slewing state.
            unsettled.push(t);
            "null".into()
        };
        snapshots.push(format!(
            r#"{{"time_s":{},"reason_code":{},"settlement":{settlement_json},"ac":{ac_json}}}"#,
            json_number(t),
            quote_json(outcome.reason_code)
        ));
    }
    let reason = if unsettled.is_empty() {
        "PASS"
    } else {
        "ACTIMES_UNSETTLED"
    };
    crate::outcome::field(
        "actimes",
        format!(
            r#"{{"reason_code":{},"t_stop_s":{},"snapshots":[{}]}}"#,
            quote_json(reason),
            json_number(t_stop),
            snapshots.join(",")
        ),
    );
    crate::outcome::field("reason_code", quote_json(reason));
    if !json {
        let mut out = crate::result_output()?;
        out.write_all(text.as_bytes())?;
        out.flush()?;
    }
    if !unsettled.is_empty() {
        let list: Vec<_> = unsettled.iter().map(|t| format!("{t:e}")).collect();
        return Err(coded(
            Exit::Inconclusive,
            "ACTIMES_UNSETTLED",
            path,
            "choose snapshot times after the circuit settles",
            format!("frozen state is not settled at t = {} s", list.join(", ")),
        ));
    }
    Ok(())
}
