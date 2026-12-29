use super::*;
use crate::devices::{BehaviorKind, Extra};
use zams_solve::pmic_adjoint::{pmic_adjoint, PmicWindow, RippleExtrema};
use zams_solve::{Method, Simulator};

pub(super) const HELP: &str = "Usage: zams pmic MANIFEST.json [--threads N] [--json]
       zams pmic --sens --netlist FILE [OPTIONS] [--json]
Without --sens, run the same checks as zams study pmic.
With --sens, differentiate a smooth converter from DC on a fixed .tran mesh.
  --source Vin --load Rload   Supply voltage source and load resistor (defaults shown)
  --start T --stop T          Window in seconds (defaults to .tran start and stop)
  --param NAME,...            Flattened R/L/C, smooth switch or Spectre relay axis
                              Repeat to select more. Defaults to all R/L/C, S.ron
                              and relay.rclosed. Finite relay.ropen is selectable.
  --metric NAME               Rank efficiency (default), v_out or v_ripple_pp
  --set NAME=VALUE --temp C   Override a deck parameter or temperature
  --threads auto|N            Workers for parameter derivatives (1..256, default 1)
Use positive passives, negative VH for S switches and finite edges. No UIC or jumps.
Efficiency is mean load power divided by mean delivered input power. v_out is
the signed mean load voltage. Ripple uses accepted endpoints and averages exact
ties. Rank by |p dmetric/dp|. Normalized is p dmetric/dp / metric, null at zero.";

pub(super) const OPTIONS: &[&str] = &["--source", "--load", "--start", "--stop"];
const METRICS: [&str; 3] = ["efficiency", "v_out", "v_ripple_pp"];

pub(super) fn run(
    path: &Path,
    flags: &Flags,
    mut params: Vec<String>,
    workers: usize,
) -> Result<()> {
    let selected = metric(flags, &METRICS)?;
    let deck = load(path, flags, Some("tran"))?;
    deck.check_passive_resistors(|_| true)?;
    let (_, stop) = deck.tran.ok_or("pmic --sens requires .tran")?;
    let window = PmicWindow {
        input: deck.element_name(flags.get("--source").map_or("Vin", String::as_str))?,
        load: deck.element_name(flags.get("--load").map_or("Rload", String::as_str))?,
        winding: None,
        t_start: scalar(flags, "--start", deck.tran_start)?,
        t_end: scalar(flags, "--stop", stop)?,
        tie_tol: 0.,
    };
    if params.is_empty() {
        params.extend(deck.elements().iter().filter_map(|e| match e.kind {
            'r' | 'l' | 'c' => Some(e.name.clone()),
            's' => Some(format!("{}.ron", e.name)),
            _ => None,
        }));
        for (extra, _) in &deck.extra {
            if let Extra::Behavior {
                name,
                kind: BehaviorKind::Relay(_),
                ..
            } = extra
            {
                params.push(format!("{name}.rclosed"));
            }
        }
    }
    let names = params.iter().map(String::as_str).collect::<Vec<_>>();
    let mut config = deck.transient_config()?;
    // Freeze the mesh across design points. Honor an explicit integrator
    // and TMAX, otherwise use TR-BDF2 and the requested print interval.
    if !deck.options.contains_key("method") {
        config.method = Method::TrBdf2;
    }
    config.adaptive = false;
    config.initial_step = config.max_step;
    config.osdi_workers = workers;
    crate::limits::transient(config.max_step, stop)?;
    let circuit = deck.sensitivity_circuit()?;
    if !deck.resistances(&circuit)?.is_empty() {
        return Err("pmic --sens does not support behavioral resistance".into());
    }
    let mut sim = Simulator::new(circuit, config, vec![], true).map_err(outcome::execution)?;
    let result = pmic_adjoint(&mut sim, stop, window, &names).map_err(outcome::transient_error)?;
    let m = result.metrics;
    let tied = matches!(result.ripple, RippleExtrema::TieBundle { .. });
    let rows = result
        .gradients
        .into_iter()
        .map(|g| Row {
            parameter: g.parameter,
            nominal: g.nominal,
            derivatives: [g.d_eta, g.d_v_out, g.d_v_ripple_pp],
        })
        .collect();
    if outcome::json() {
        outcome::field("source", quoted(window.input));
        outcome::field("load", quoted(window.load));
        outcome::field("start_s", window.t_start.to_string());
        outcome::field("stop_s", window.t_end.to_string());
        outcome::field("input_power_w", m.p_in.to_string());
        outcome::field("output_power_w", m.p_out.to_string());
        outcome::field("ripple_tied", tied.to_string());
        outcome::field("forward_steps", result.forward_steps.to_string());
    } else {
        writeln!(
            outcome::stdout(),
            "{} -> {}  [{:e}, {:e}] s  input={:.9e} W  output={:.9e} W",
            window.input,
            window.load,
            window.t_start,
            window.t_end,
            m.p_in,
            m.p_out
        )?;
        if tied {
            writeln!(outcome::stdout(), "Ripple derivative averages tied extrema")?;
        }
    }
    report(METRICS, [m.eta, m.v_out, m.v_ripple_pp], selected, rows)
}
