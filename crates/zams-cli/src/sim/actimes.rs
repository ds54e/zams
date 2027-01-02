//! Frozen-state transient AC and single-probe Tian stability snapshots.
//!
//! A dedicated transient pass lands an accepted step exactly on every
//! requested time, gates the frozen state with
//! [`zams_cli::error_bars::check_actimes_settled`] and only then linearizes
//! `G(x(t_k)) + j 2πf C(x(t_k))` for the deck's `.ac` or `.stb` sweep. An unsettled
//! snapshot never reports a small-signal response and fails closed with
//! exit 5 (`ACTIMES_UNSETTLED`).

use crate::deck::{LoadedDeck, Probe};
use crate::outcome::{CodedError, Exit};
use crate::Result;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use zams_cli::error_bars::{
    check_actimes_settled, ActimesOutcome, ActimesSettlement, DI_RECAPTURE_TOL, DV_RECAPTURE_TOL,
};
use zams_cli::quote_json;
use zams_solve::linear::Backend;
use zams_solve::{Circuit, Method, Node, Simulator};

/// Upper bound on requested snapshots.
pub(super) const MAX_ACTIMES: usize = 64;

// Flags that keep their ordinary meaning in the frozen-state pass.
const ALLOWED: &[&str] = &[
    "--netlist",
    "--probe",
    "--uic",
    "--set",
    "--param-seed",
    "--temp",
    "--osdi",
    "--osdi-dir",
    "--threads",
];

fn usage(message: impl ToString) -> Box<dyn std::error::Error> {
    Exit::Usage.error(message)
}

fn coded(
    option: &str,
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
        line: None,
        object: option.into(),
        hint,
        message,
    })
}

/// Parse comma-separated SPICE times. A list without any entry parses as
/// empty so the range check, not the parser, rejects it
/// (`ACTIMES_INVALID_RANGE`). A missing entry between times is a syntax error.
fn parse_times(spec: &str, option: &str) -> Result<Vec<f64>> {
    if spec.split(',').all(|item| item.trim().is_empty()) {
        return Ok(Vec::new());
    }
    let mut times = Vec::new();
    for item in spec.split(',') {
        let item = item.trim();
        if item.is_empty() {
            return Err(usage(format!("{option} has an empty entry in {spec:?}")));
        }
        if times.len() == MAX_ACTIMES {
            return Err(usage(format!(
                "{option} accepts at most {MAX_ACTIMES} times"
            )));
        }
        let t = crate::expr::scalar(item)
            .map_err(|_| usage(format!("{option} requires SPICE times, got {item:?}")))?;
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
pub(crate) struct History {
    trap_steps: usize,
    keep: usize,
    points: Vec<(f64, Vec<f64>)>,
}

impl History {
    pub(crate) fn new(keep: usize) -> Self {
        Self {
            trap_steps: 0,
            keep,
            points: Vec::with_capacity(keep),
        }
    }

    pub(crate) fn accept(&mut self, step: &zams_solve::DenseStep, state: &[f64]) {
        // A clipped seal is not a step. Keep only consecutive accepted
        // endpoints, restarting the stencil after a replaced prefix or jump.
        if self
            .points
            .last()
            .is_none_or(|(t, x)| *t != step.start || x.as_slice() != &*step.first)
        {
            self.points.clear();
            self.trap_steps = 0;
            self.push(step.start, &step.first);
        }
        if matches!(step.method, Method::SpiceTrap | Method::Trapezoidal) && &*step.last == state {
            self.trap_steps += 1;
        } else {
            self.trap_steps = 0;
        }
        self.push(step.end, state);
    }

    pub(crate) fn at_seal(&self, sim: &Simulator, window: f64) -> Result<ActimesSettlement> {
        if sim.time != 0.
            && self
                .points
                .last()
                .is_none_or(|(t, x)| *t != sim.time || x.as_slice() != &*sim.x)
        {
            return Err("cosim snapshot missing accepted endpoint".into());
        }
        let branches = sim.circuit.branch_rows().map(|n| n.0).collect();
        settlement(sim, &branches, self, window)
    }

    fn push(&mut self, t: f64, x: &[f64]) {
        if self.points.len() == self.keep {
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

fn roundoff(peak: f64) -> f64 {
    if peak.is_finite() {
        64. * f64::EPSILON * peak
    } else {
        0.
    }
}

// Delayed wave averages combine timestamps resolved to O(eps * t)
// over a step h. This can leave O(eps * t/h) relative noise on a
// constant wave. Use the solver's arrival-time resolution and the
// longer step so a single short landing cannot inflate the allowance.
fn delay_roundoff(
    sim: &Simulator,
    branches: &BTreeSet<usize>,
    points: &[(f64, Vec<f64>)],
    dc: Option<&[f64]>,
    residual: &[f64],
    window: f64,
) -> Result<bool> {
    let (Some(bias), [(tp, p), (_, q), (t0, a), (t1, b), (t2, c)]) = (dc, points) else {
        return Ok(false);
    };
    let relative = 8. * f64::EPSILON * t2 / (t1 - t0).max(t2 - t1);
    for (i, &x) in bias.iter().enumerate() {
        // Comparing like phases cancels alternating error. Alternating
        // growth within the noise bound below can still look like roundoff.
        if (a[i] - p[i]).abs() > roundoff(x.abs()) {
            return Ok(false);
        }
        let tol = if branches.contains(&i) {
            DI_RECAPTURE_TOL
        } else {
            DV_RECAPTURE_TOL
        };
        // The prior span must resolve one tolerance of drift per print
        // interval, even when both steps were forced landings.
        if roundoff(x.abs()) * (window / (t0 - tp)).max(1.) > tol {
            return Ok(false);
        }
        // Even opposite errors must fit within one recapture tolerance.
        let bound = (relative * x.abs()).min(0.5 * tol);
        if ![p[i], q[i], a[i], b[i], c[i]]
            .iter()
            .all(|v| (v - x).abs() <= bound)
        {
            return Ok(false);
        }
    }
    // A resistive ramp can track its instantaneous DC solution exactly.
    // Hold the state fixed and check for changing drives on both intervals.
    for &t in [t0, t1] {
        let r = sim.circuit.frozen_dc_residual(t, &sim.x)?;
        if r != residual {
            return Ok(false);
        }
    }
    Ok(true)
}

fn alternates([x, y, z]: [f64; 3], floor: f64) -> bool {
    x.is_sign_positive() != y.is_sign_positive()
        && z.is_sign_positive() != y.is_sign_positive()
        && x.midpoint(y).abs() <= floor
        && y.midpoint(z).abs() <= floor
}

fn settlement(
    sim: &Simulator,
    branches: &BTreeSet<usize>,
    history: &History,
    window: f64,
) -> Result<ActimesSettlement> {
    let (residual, dc) = sim
        .circuit
        .frozen_dc_recapture(sim.time, &sim.x, &Backend::Auto)?;
    let points = history.points.as_slice();
    let h1 = match points {
        [.., (t1, _), (t2, _)] => t2 - t1,
        _ => window, // No accepted step yet at t = 0.
    };
    // A private ddt row stores a rate, so differencing a constant argument
    // can leave O(eps * |z| / h) even at rest. Require zero DC rate and
    // roundoff-sized samples on both intervals. A short landing alone must
    // not enlarge the allowance, nor hide drift over the print interval.
    let mut quiet_rates = BTreeSet::new();
    let mut roundoff_rates = BTreeSet::new();
    if let (Some(bias), [.., (t0, a), (t1, b), (_, c)]) = (&dc, points) {
        let h = h1.max(t1 - t0);
        for (Node(i), scale) in sim.accepted_rate_scales() {
            let bound = (roundoff(scale) / h).min(DV_RECAPTURE_TOL / window);
            let rates = [a[i], b[i], c[i]];
            // Trap preserves an alternating remainder from an earlier,
            // shorter step. Its interval integral uses the endpoint mean.
            // Check both means and cap even the uncentered excursion over
            // a print interval so large ringing cannot masquerade as rest.
            let within_roundoff = rates.iter().all(|v| v.abs() <= bound);
            let quiet = within_roundoff
                || history.trap_steps >= 2
                    && alternates(rates, bound)
                    && rates.iter().all(|v| v.abs() * window <= DV_RECAPTURE_TOL);
            if bias[i] == 0. && residual[i] == c[i] && quiet {
                quiet_rates.insert(i);
                if within_roundoff {
                    roundoff_rates.insert(i);
                }
            }
        }
    }
    // A zero multiplier can hide the entire rate in the DC residual
    // while its own AC column still contains the oscillating rate.
    if !quiet_rates.is_empty() {
        for Node(i) in sim.circuit.nonlinear_rate_rows() {
            if !roundoff_rates.contains(&i)
                || !sim.circuit.quiet_current_rate(Node(i), sim.time, &sim.x)
            {
                quiet_rates.remove(&i);
            }
        }
    }
    let filtered = |(i, &v): (usize, &f64)| if quiet_rates.contains(&i) { 0. } else { v };
    let (max_v, max_i) = class_maxima(branches, sim.x.iter().enumerate().map(filtered));
    let current_floor = roundoff(max_i.max(max_kcl_flow(sim, branches, h1)?));
    // With constant charge, the trapezoidal rule permits equal and
    // opposite displacement currents at successive endpoints. Certify the
    // alternating component per branch, against the independently solved
    // DC value on *both* intervals. Retain all voltage and residual checks.
    let mut ringing = BTreeMap::new();
    if let (Some(bias), [earlier @ .., (t0, a), (t1, b), (_, c)]) = (&dc, points) {
        if history.trap_steps >= 2 {
            let floor = current_floor * (h1.min(t1 - t0) / window).min(1.);
            for &i in branches {
                if alternates([a[i], b[i], c[i]].map(|v| v - bias[i]), floor) {
                    ringing.insert(i, b[i].midpoint(c[i]));
                }
            }
            // A bridge deadline can be only a few clock ULPs beyond
            // a complete step. When charge subtraction cannot resolve
            // even the recapture tolerance, require two *prior* Trap
            // intervals, bit-identical landing voltages and fixed drives.
            // Still bound the last pair by the KCL roundoff at this step.
            if let Some((tp, p)) = earlier.last() {
                let h0 = t1 - t0;
                let hp = t0 - tp;
                if history.trap_steps >= 3
                    && h1 < h0.min(hp)
                    && current_floor > DI_RECAPTURE_TOL
                    && b.iter()
                        .zip(c)
                        .enumerate()
                        .all(|(i, (u, v))| branches.contains(&i) || u == v)
                    && sim.circuit.frozen_dc_residual(*t1, c)? == residual
                    && sim.circuit.frozen_dc_residual(*t0, c)? == residual
                    && sim.circuit.frozen_dc_residual(*tp, c)? == residual
                {
                    let before = roundoff(max_i.max(max_kcl_flow(sim, branches, h0.max(hp))?))
                        * (h0.min(hp) / window).min(1.);
                    for &i in branches {
                        let [w, x, y, z] = [p[i], a[i], b[i], c[i]].map(|v| v - bias[i]);
                        if alternates([w, x, y], before) && (y + z).abs() <= current_floor {
                            ringing.entry(i).or_insert_with(|| a[i].midpoint(b[i]));
                        }
                    }
                }
            }
        }
    }
    // Either state can certify equilibrium. Centering cancels displacement
    // current at a clamped terminal, but can upset KCL when the branch
    // already balances ripple arriving through several resistive paths.
    let raw = max_abs(residual.iter().enumerate().map(filtered));
    let equilibrium_distance = if ringing.is_empty() {
        raw
    } else {
        let mut centered = sim.x.to_vec();
        for (&i, &mean) in &ringing {
            centered[i] = mean;
        }
        let restamped = sim.circuit.frozen_dc_residual(sim.time, &centered)?;
        raw.min(max_abs(restamped.iter().enumerate().map(filtered)))
    };
    let split = |a: &[f64], b: &[f64]| {
        class_maxima(
            branches,
            a.iter().zip(b).enumerate().map(|(i, (x, y))| {
                if ringing.contains_key(&i) || quiet_rates.contains(&i) {
                    0.
                } else {
                    x - y
                }
            }),
        )
    };
    let (mut dv, mut di) = match &dc {
        Some(dc) => split(dc, &sim.x),
        None => (f64::INFINITY, f64::INFINITY),
    };
    let mut g2_growth = 0.;
    if let [earlier @ .., (t1, x1), (t2, x2)] = points {
        let (sv, si) = split(x2, x1);
        // Keep the DC and raw step differences. Unresolved history noise
        // supplies neither a slope to extrapolate nor a rate ratio.
        let noise = delay_roundoff(sim, branches, points, dc.as_deref(), &residual, window)?;
        // Project both rates over at least one print interval. A forced
        // landing can be arbitrarily shorter than the normal step.
        let scale = if noise { 1. } else { (window / h1).max(1.) };
        dv = max_abs([dv, sv * scale].into_iter());
        di = max_abs([di, si * scale].into_iter());
        if let Some((t0, x0)) = earlier.last().filter(|_| !noise) {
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

#[test]
fn actimes_centering_a_follower_cannot_increase_the_raw_residual() -> Result<()> {
    let circuit = zams_solve::parse_netlist(
        "V1 in 0 0
E1 out 0 in 0 1
Ra out a 250u
Ca a 0 1p
Rb out b 250u
Cb b 0 1p",
    )?;
    let branches = circuit.branch_rows().map(|n| n.0).collect();
    let follower = circuit.branch("e1").unwrap().0;
    let loads = ["a", "b"].map(|name| circuit.node(name).unwrap().0);
    let mut sim = Simulator::new(circuit, Default::default(), vec![], true)?;
    let mut history = History {
        trap_steps: 2,
        keep: 3,
        points: Vec::new(),
    };
    // At each Trap endpoint the follower balances both resistor currents.
    // Centering it alone moves their sum (1.6 uA) onto the output KCL row.
    for (t, ripple) in [(0., 2e-10), (1e-9, -2e-10), (2e-9, 2e-10)] {
        sim.time = t;
        let x = std::sync::Arc::make_mut(&mut sim.x);
        for i in loads {
            x[i] = ripple;
        }
        x[follower] = 2. * ripple / 250e-6;
        history.push(t, x);
    }
    let raw = max_abs(
        sim.circuit
            .frozen_dc_residual(sim.time, &sim.x)?
            .into_iter(),
    );
    let s = settlement(&sim, &branches, &history, 1e-9)?;
    assert!((raw - 8e-7).abs() < 1e-18);
    assert!(s.equilibrium_distance <= raw, "{s:?} vs {raw}");
    assert_eq!(
        check_actimes_settled(&[sim.time], 0., sim.time, &s).exit_code,
        0
    );
    Ok(())
}

fn json_number(v: f64) -> String {
    if v.is_finite() {
        format!("{v:e}")
    } else {
        "null".into()
    }
}

fn settlement_json(s: &ActimesSettlement) -> String {
    format!(
        r#"{{"dv":{},"di":{},"equilibrium_distance":{},"g2_growth":{}}}"#,
        json_number(s.dv),
        json_number(s.di),
        json_number(s.equilibrium_distance),
        json_number(s.g2_growth)
    )
}

// Both analyses must visit exactly the same accepted steps, including
// resistance checks, forced landings and the pre-cancellation KCL floor.
struct SnapshotPass<'a> {
    option: &'static str,
    path: &'a Path,
    deck: LoadedDeck,
    times: Vec<f64>,
    frequencies: Vec<f64>,
    window: f64,
    t_stop: f64,
}

impl<'a> SnapshotPass<'a> {
    fn load(flags: &'a BTreeMap<String, String>, option: &'static str) -> Result<Self> {
        if crate::outcome::active() && !crate::outcome::report().csv_files.is_empty() {
            return Err(usage(format!(
                "{option} cannot be combined with -o FILE.csv"
            )));
        }
        let stb = option == "--stbtimes";
        for flag in flags.keys() {
            let allowed = ALLOWED.contains(&flag.as_str()) || flag == option || flag == "--json";
            if !allowed {
                return Err(usage(format!("{option} cannot be combined with {flag}")));
            }
        }
        let spec = flags
            .get(option)
            .ok_or_else(|| usage(format!("missing {option}")))?;
        let times = parse_times(spec, option)?;
        if !stb && !flags.contains_key("--probe") {
            return Err(usage(
                "--actimes requires --probe v(NODE[,REF]) or i(BRANCH)",
            ));
        }
        let path = Path::new(
            flags
                .get("--netlist")
                .ok_or_else(|| usage("missing --netlist"))?,
        );
        crate::outcome::phase(Exit::Input);
        let deck = crate::deck::load_transient_deck(path, flags)?;
        let (window, t_stop) = deck.tran.ok_or_else(|| {
            crate::outcome::input(format!("{option} requires a .tran card in the deck"))
        })?;
        if stb && deck.stb.is_none() {
            return Err(crate::outcome::input(
                "--stbtimes requires a .stb card in the deck",
            ));
        }
        if !stb && deck.ac.is_none() {
            return Err(crate::outcome::input(
                "--actimes requires an .ac card in the deck",
            ));
        }
        let frequencies =
            crate::analysis::prepare_sweep(&deck, if stb { "stb" } else { "ac" }, flags)?;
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
                option,
                Exit::Input,
                range.reason_code,
                path,
                "list strictly increasing finite times within [0, tstop]",
                format!(
                    "{option} {spec:?} must list strictly increasing times within [0, {t_stop:e}]"
                ),
            ));
        }
        crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
        Ok(Self {
            option,
            path,
            deck,
            times,
            frequencies,
            window,
            t_stop,
        })
    }

    fn visit(
        &self,
        circuit: Circuit,
        workers: Option<usize>,
        mut visit: impl FnMut(&Simulator, ActimesSettlement, ActimesOutcome) -> Result<()>,
    ) -> Result<()> {
        let branches = circuit.branch_rows().map(|n| n.0).collect();
        let resistances = self.deck.resistances(&circuit)?;
        crate::outcome::phase(Exit::Exec);
        let mut config = self.deck.transient_config()?;
        if let Some(workers) = workers {
            config.osdi_workers = workers;
        }
        let mut sim = crate::sim::start_transient(&self.deck, circuit, config, &resistances)?;
        let jumps = crate::sim::prepare_transient(&mut sim, &self.deck, &resistances)?;
        // Delay histories need two extra intervals to check the trend
        // before the forced landing. Other gates use the last three points.
        let keep = if sim.circuit.has_delay_history() {
            5
        } else {
            3
        };
        let mut history = History::new(keep);
        history.push(sim.time, &sim.x);
        for &t in &self.times {
            while sim.time < t {
                let (step, _) = crate::measure::transient_step(
                    &mut sim,
                    t,
                    &jumps,
                    &crate::measure::Projection::Accepted,
                    &mut [],
                    |_, _, _| Ok(()),
                )?;
                resistances.check_endpoint(&sim, &step)?;
                history.accept(&step, &sim.x);
                sim.recycle_step(step);
            }
            if sim.time != t {
                return Err(crate::outcome::execution(format!(
                    "transient did not land on {} {t:e} (reached {:e})",
                    self.option, sim.time
                )));
            }
            let s = settlement(&sim, &branches, &history, self.window)?;
            visit(&sim, s, check_actimes_settled(&[t], 0., self.t_stop, &s))?;
        }
        Ok(())
    }
}

pub(super) fn run(flags: BTreeMap<String, String>) -> Result<()> {
    let pass = SnapshotPass::load(&flags, "--actimes")?;
    let workers = flags
        .contains_key("--threads")
        .then(|| crate::analysis::threads(&flags))
        .transpose()?;
    let circuit = pass.deck.circuit()?;
    let outputs = outputs(&flags["--probe"], &circuit)?;
    let json = crate::outcome::json();
    let mut text = String::new();
    let mut snapshots = Vec::with_capacity(pass.times.len());
    let mut unsettled = Vec::new();
    pass.visit(circuit, workers, |sim, s, outcome| {
        let t = sim.time;
        let settlement_json = settlement_json(&s);
        writeln!(
            text,
            "# actimes t={t:e} reason_code={} dv={:e} di={:e} equilibrium_distance={:e} g2_growth={:e}",
            outcome.reason_code, s.dv, s.di, s.equilibrium_distance, s.g2_growth
        )?;
        let ac_json = if outcome.exit_code == 0 {
            let points = sim.circuit.map_ac_frequencies_at_state(
                &pass.frequencies,
                (t, &sim.x),
                workers.unwrap_or(1),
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
        Ok(())
    })?;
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
            json_number(pass.t_stop),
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
            pass.option,
            Exit::Inconclusive,
            "ACTIMES_UNSETTLED",
            pass.path,
            "choose snapshot times after the circuit settles",
            format!("frozen state is not settled at t = {} s", list.join(", ")),
        ));
    }
    Ok(())
}

/// A single probe and the deck's frequency grid, shared by every landing.
pub(crate) struct StbtimesRequest<'a> {
    pub(crate) probe: &'a str,
    pub(crate) frequencies: &'a [f64],
    pub(crate) workers: usize,
}

pub(crate) struct StbtimesSnapshot<'a> {
    time_s: f64,
    probe: &'a str,
    settlement: ActimesSettlement,
    settled: bool,
    exit: Exit,
    reason: &'static str,
    diagnostic: Option<String>,
    stb: Option<StbTable>,
}

struct StbTable {
    points: Vec<zams_solve::StabilityPoint>,
    phase_deg: Vec<f64>,
    margins: [Option<f64>; 4],
    rhp_poles: Option<usize>,
    stable: Option<bool>,
}

impl<'a> StbtimesRequest<'a> {
    fn snapshot(
        &self,
        sim: &Simulator,
        settlement: ActimesSettlement,
        gate: ActimesOutcome,
    ) -> StbtimesSnapshot<'a> {
        let mut snapshot = StbtimesSnapshot {
            time_s: sim.time,
            probe: self.probe,
            settlement,
            settled: gate.exit_code == 0,
            exit: Exit::Inconclusive,
            reason: gate.reason_code,
            diagnostic: None,
            stb: None,
        };
        if !snapshot.settled {
            return snapshot;
        }
        if let Err(e) = sim.circuit.validate_stb_probe(self.probe) {
            snapshot.reason = "STBTIMES_INVALID_PROBE";
            snapshot.diagnostic = Some(e.to_string());
            return snapshot;
        }
        match sim.circuit.stb_sweep_at_state(
            self.frequencies,
            self.probe,
            (sim.time, &sim.x),
            self.workers,
        ) {
            Err(e) => {
                snapshot.reason = "STBTIMES_UNRESOLVED";
                snapshot.diagnostic = Some(e.to_string());
            }
            Ok(result) => {
                (snapshot.exit, snapshot.reason) = match result.stable {
                    Some(true) => (Exit::Ok, "PASS"),
                    Some(false) => (Exit::Fail, "STBTIMES_UNSTABLE"),
                    None => {
                        snapshot.diagnostic = Some(
                            if result.rhp_poles.is_none() {
                                "closed-loop poles could not be resolved"
                            } else {
                                "sweep does not resolve a complete unity-gain crossing"
                            }
                            .into(),
                        );
                        (Exit::Inconclusive, "STBTIMES_UNRESOLVED")
                    }
                };
                snapshot.stb = Some(StbTable {
                    points: result.points,
                    phase_deg: result.phase_deg,
                    margins: [
                        result.unity_gain_hz,
                        result.phase_margin_deg,
                        result.phase_crossing_hz,
                        result.gain_margin_db,
                    ],
                    rhp_poles: result.rhp_poles,
                    stable: result.stable,
                });
            }
        }
        snapshot
    }
}

const STB_COLUMNS: [&str; 9] = [
    "frequency_hz",
    "real(T)",
    "imag(T)",
    "magnitude",
    "phase_deg",
    "unity_gain_hz",
    "phase_margin_deg",
    "phase_crossing_hz",
    "gain_margin_db",
];

impl StbTable {
    // Match stb's right-hand row convention for each refined crossing.
    fn rows(&self) -> impl Iterator<Item = [Option<f64>; 9]> + '_ {
        let mut margins = self.margins;
        self.points
            .iter()
            .zip(&self.phase_deg)
            .map(move |(point, &phase)| {
                let hz = point.frequency_hz;
                let z = point.return_ratio;
                let mut row = [
                    Some(hz),
                    Some(z.re),
                    Some(z.im),
                    Some(z.abs()),
                    Some(phase),
                    None,
                    None,
                    None,
                    None,
                ];
                for index in [0, 2] {
                    if margins[index].is_some_and(|f| f <= hz) {
                        row[5 + index] = margins[index].take();
                        row[6 + index] = margins[index + 1].take();
                    }
                }
                row
            })
    }

    fn json(&self) -> String {
        let mut out = format!(
            r#"{{"stable":{},"rhp_poles":{},"columns":[{}],"rows":["#,
            self.stable.map_or("null".into(), |x| x.to_string()),
            self.rhp_poles.map_or("null".into(), |n| n.to_string()),
            crate::quoted_list(STB_COLUMNS),
        );
        for (i, row) in self.rows().enumerate() {
            if i != 0 {
                out.push(',');
            }
            out.push('[');
            out.push_str(&row.map(crate::json_number).join(","));
            out.push(']');
        }
        out.push(']');
        for (name, value) in STB_COLUMNS[5..].iter().zip(self.margins) {
            write!(out, r#","{name}":{}"#, crate::json_number(value)).unwrap();
        }
        out.push('}');
        out
    }
}

impl StbtimesSnapshot<'_> {
    pub(crate) fn json(&self) -> String {
        format!(
            r#"{{"time_s":{},"probe":{},"settled":{},"status":"{}","reason_code":{},"settlement":{},"diagnostic":{},"stb":{}}}"#,
            json_number(self.time_s),
            quote_json(self.probe),
            self.settled,
            self.exit.status(true),
            quote_json(self.reason),
            settlement_json(&self.settlement),
            self.diagnostic
                .as_deref()
                .map_or_else(|| "null".into(), quote_json),
            self.stb
                .as_ref()
                .map_or_else(|| "null".into(), StbTable::json),
        )
    }

    fn write_text(&self, text: &mut String) -> std::fmt::Result {
        writeln!(
            text,
            "# stbtimes t={:e} probe={} settled={} status={} reason_code={} settlement={}",
            self.time_s,
            self.probe,
            self.settled,
            self.exit.status(true),
            self.reason,
            settlement_json(&self.settlement)
        )?;
        if let Some(message) = &self.diagnostic {
            writeln!(text, "# {message}")?;
        }
        if let Some(table) = &self.stb {
            writeln!(text, "{}", STB_COLUMNS.join(","))?;
            for row in table.rows() {
                writeln!(
                    text,
                    "{}",
                    row.map(|v| v.map_or_else(String::new, json_number))
                        .join(",")
                )?;
            }
        }
        Ok(())
    }
}

/// Entry point for the sim flag dispatcher, alongside `run` for AC.
pub(super) fn run_stbtimes(flags: BTreeMap<String, String>) -> Result<()> {
    let workers = if flags.contains_key("--threads") {
        crate::analysis::threads(&flags)?
    } else {
        1
    };
    let pass = SnapshotPass::load(&flags, "--stbtimes")?;
    let card = pass.deck.stb.as_ref().unwrap();
    if card.probe.contains(',') {
        return Err(crate::outcome::input(
            "--stbtimes requires a single .stb voltage probe",
        ));
    }
    let probe = if let Some(name) = flags.get("--probe") {
        crate::deck::probe::validate_name(name, "branch")?;
        pass.deck.element_name(name)?
    } else {
        &card.probe
    };
    let request = StbtimesRequest {
        probe,
        frequencies: &pass.frequencies,
        workers,
    };
    let mut snapshots = Vec::with_capacity(pass.times.len());
    let mut text = String::new();
    let mut exit = Exit::Ok;
    let mut reason = "PASS";
    pass.visit(pass.deck.circuit()?, Some(workers), |sim, s, gate| {
        let snapshot = request.snapshot(sim, s, gate);
        if exit.merge(snapshot.exit) != exit {
            exit = snapshot.exit;
            reason = snapshot.reason;
        }
        let mut check = crate::outcome::Check::new(probe, "stbtimes", snapshot.exit);
        check.t_s = Some(sim.time);
        check.object = Some(probe.into());
        check.reason = Some(snapshot.reason.into());
        crate::outcome::check(check);
        if crate::outcome::json() {
            snapshots.push(snapshot.json());
        } else {
            snapshot.write_text(&mut text)?;
        }
        Ok(())
    })?;
    crate::outcome::field(
        "stbtimes",
        format!(
            r#"{{"status":"{}","reason_code":{},"t_stop_s":{},"snapshots":[{}]}}"#,
            exit.status(true),
            quote_json(reason),
            json_number(pass.t_stop),
            snapshots.join(",")
        ),
    );
    crate::outcome::field("reason_code", quote_json(reason));
    if !crate::outcome::json() {
        let mut out = crate::result_output()?;
        out.write_all(text.as_bytes())?;
        out.flush()?;
    }
    if exit == Exit::Inconclusive {
        return Err(coded(
            pass.option,
            exit,
            reason,
            pass.path,
            "check settlement, the zero-volt probe and the .stb frequency range",
            format!("inconclusive frozen stability measurement for {probe}"),
        ));
    }
    Ok(())
}
