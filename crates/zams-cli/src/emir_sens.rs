//! Map the final, unreduced EM/IR trajectory back to extraction-order stamps.
use super::{finite_positive, Flags, SelfHeating};
use crate::{deck::LoadedDeck, json_number, outcome, quoted, Exit, Result};
use std::fmt::Write;
use zams_solve::{
    emir::{amg, WireTrace},
    emir_adjoint::{self, Gradient, GridObjective, Parameter},
    thermal_adjoint, voltage, Circuit, DenseStep, Method, Node, Quadratic, GROUND,
};

pub(super) fn options(flags: &mut Flags) -> Result<()> {
    if flags.remove("--thermal-sens").is_some() {
        for key in ["--sens", "--self-heating"] {
            if flags.insert(key.into(), "on".into()).is_some() {
                return Err(Exit::Usage.error(format!("--thermal-sens already implies {key}")));
            }
        }
    }
    if !flags.contains_key("--sens") {
        return Ok(());
    }
    for key in [
        "--thermal-audit",
        "--rth-wire",
        "--tile-k",
        "--tc1",
        "--peak-basis",
        "--collapse-shorts",
    ] {
        if flags.contains_key(key) {
            return Err(Exit::Usage.error(format!(
                "--sens does not support {key}. Use --self-heating for wire temperature gradients"
            )));
        }
    }
    if outcome::json() {
        // One solver worker per column. --threads schedules the independent
        // readouts, as in other commands with parallel single-worker solves.
        outcome::report().threads = Some(1);
    }
    Ok(())
}

pub(super) struct Wire<'a> {
    pub pins: (Node, Node),
    pub net: &'a str,
    pub id: &'a str,
    pub width: Option<f64>,
    pub ohms: f64,
}

pub(super) struct Grid<'a> {
    pub circuit: &'a Circuit,
    pub pad: Node,
    pub wires: Vec<Wire<'a>>,
    pub traces: &'a [WireTrace],
    pub dc: Option<&'a [f64]>,
}

pub(super) struct Analysis {
    pub steps: Vec<DenseStep>,
    heating: Option<SelfHeating>,
    workers: usize,
}

// A maximum of absolute values uses the sign of its active sample. At a
// tie select the first active segment, endpoint and time in that order.
struct Peak {
    signed: f64,
    time: f64,
    weights: Vec<f64>,
}

// Find the same interior extrema as WireTrace. At a stationary point
// dV/du = 0, so only the three interpolation weights enter the pullback.
fn peak(dc: &[f64], steps: &[DenseStep], signal: impl Fn(&[f64]) -> f64) -> Result<Peak> {
    let mut signed = signal(dc);
    let mut time = 0.;
    let mut left = 0;
    let mut at = 0;
    let mut interior = None;
    for s in steps {
        let tr = s.method == Method::TrBdf2;
        let a = signal(&s.first);
        let b = signal(&s.stage);
        let c = signal(&s.last);
        let q = Quadratic::through(a, b, c, s.middle);
        let u = -0.5 * q.b / q.a;
        if u > 0. && u < 1. && q.at(u).abs() > signed.abs() {
            signed = q.at(u);
            time = s.time_at(u);
            at = left;
            interior = Some((tr, u, s.middle));
        }
        left += 1 + usize::from(tr);
        if c.abs() > signed.abs() {
            signed = c;
            time = s.end;
            at = left;
            interior = None;
        }
    }
    let mut weights = vec![0.; left + 1];
    let sign = signed.signum();
    match interior {
        None => weights[at] = sign,
        Some((true, u, m)) => {
            weights[at] = sign * (u - m) * (u - 1.) / m;
            weights[at + 1] = sign * u * (u - 1.) / (m * (m - 1.));
            weights[at + 2] = sign * u * (u - m) / (1. - m);
        }
        Some((false, ..)) => {
            return Err("--sens needs .option method=trbdf2 for an interior peak".into())
        }
    }
    Ok(Peak {
        signed,
        time,
        weights,
    })
}

fn largest(values: impl Iterator<Item = f64>) -> Result<usize> {
    let mut best = None;
    let mut max = 0.;
    for (i, v) in values.enumerate() {
        if !v.is_finite() {
            return Err("non-finite --sens monitor".into());
        }
        if v > max {
            max = v;
            best = Some(i);
        }
    }
    best.ok_or_else(|| "--sens requires a nonzero hotspot".into())
}

struct Temperature {
    wire: usize,
    rise: f64,
    time: Option<f64>,
    rth: f64,
    derivative: f64,
}

impl Analysis {
    pub fn new(
        deck: &LoadedDeck,
        circuit: &Circuit,
        workers: usize,
        heating: Option<SelfHeating>,
    ) -> Result<Self> {
        if !circuit.is_purely_linear_for_lu_reuse()
            || !deck.extra.is_empty()
            || deck
                .elements()
                .iter()
                .any(|e| !matches!(e.kind, 'r' | 'c' | 'v' | 'i'))
            || deck.uic
            || !deck.ic.is_empty()
            || !circuit.capacitor_ics().is_empty()
        {
            return Err(
                "--sens requires a linear RC grid with independent sources starting from DC".into(),
            );
        }
        Ok(Self {
            steps: Vec::new(),
            workers,
            heating,
        })
    }

    pub fn report(
        self,
        grid: Grid<'_>,
        out: &mut String,
    ) -> Result<(Option<amg::EmirSelfHeatingReport>, String)> {
        let Grid {
            circuit,
            pad,
            ref wires,
            traces,
            dc,
        } = grid;
        let parameters: Vec<_> = wires
            .iter()
            .map(|r| Parameter::Wire {
                p: r.pins.0,
                n: r.pins.1,
                ohms: r.ohms,
            })
            .collect();
        let first = self.steps.first().map(|s| s.first.clone());
        let initial = dc.or(first.as_deref()).ok_or("missing --sens trajectory")?;
        let steps = self.steps.as_slice();
        let ir = largest(
            traces
                .iter()
                .map(|t| dc.map_or(t.drop_v, |x| t.dc(x, pad).1)),
        )?;
        let em = largest(
            traces
                .iter()
                .map(|t| dc.map_or(t.peak, |x| t.dc(x, pad).0.abs())),
        )?;
        let drop = |n| peak(initial, steps, |x| voltage(x, pad) - voltage(x, n));
        let (p, n) = wires[ir].pins;
        let (a, b) = (drop(p)?, drop(n)?);
        let (node, mut ir_peak) = if a.signed.abs() >= b.signed.abs() {
            (p, a)
        } else {
            (n, b)
        };
        let mut current = peak(initial, steps, |x| traces[em].dc(x, pad).0)?;
        let mut objectives = vec![
            GridObjective::Voltage {
                p: pad,
                n: node,
                weights: std::mem::take(&mut ir_peak.weights),
            },
            GridObjective::Current {
                index: em,
                weights: std::mem::take(&mut current.weights),
                direct: 0.,
            },
        ];
        let (thermal, temperature) = self
            .heating
            .map(|h| grid.heat(h, initial, steps, &mut objectives, out))
            .transpose()?
            .unzip();

        let (gradients, work) = emir_adjoint::grid_gradients(
            circuit,
            initial,
            self.steps,
            &parameters,
            &objectives,
            self.workers,
        )?;
        let name = if node == GROUND {
            "0"
        } else {
            circuit
                .named_voltages()
                .filter_map(|(name, n)| (node == n).then_some(name))
                .min()
                .ok_or("unnamed IR hotspot")?
        };
        let human = grid.render(
            out,
            Hotspots {
                name,
                ir_peak,
                em,
                current,
                temperature,
                gradients,
                work,
            },
        )?;
        Ok((thermal, human))
    }
}

struct Hotspots<'a> {
    name: &'a str,
    ir_peak: Peak,
    em: usize,
    current: Peak,
    temperature: Option<Temperature>,
    gradients: Vec<Gradient>,
    work: emir_adjoint::Work,
}

impl Grid<'_> {
    fn heat(
        &self,
        mut h: SelfHeating,
        initial: &[f64],
        steps: &[DenseStep],
        objectives: &mut Vec<GridObjective>,
        out: &mut String,
    ) -> Result<(amg::EmirSelfHeatingReport, Temperature)> {
        let (traces, pad) = (self.traces, self.pad);
        // Supply the same signed samples as the forward AMG wire audit.
        // TR-BDF2 interiors are real solves, unlike dense chord midpoints.
        let mut sample = |time, x: &[f64]| {
            h.samples.push((
                time,
                amg::Solution {
                    voltage: Vec::new(),
                    currents: traces.iter().map(|t| t.dc(x, pad).0).collect(),
                    iterations: 0,
                    relative_residual: 0.,
                    relative_kcl: 0.,
                },
            ))
        };
        sample(0., initial);
        for s in steps {
            if s.method == Method::TrBdf2 {
                sample(s.time_at(s.middle), &s.stage);
            }
            sample(s.end, &s.last);
        }
        let count = h.samples.len();
        let (rth, tcr) = (h.rth, h.tcr);
        let report = h.report(self.wires.iter().map(|r| r.ohms), 1, out)?;
        let maximum = |b: &amg::EmirBranchReport| b.delta_t_k.max(b.transient_peak_k.unwrap_or(0.));
        let wire = largest(report.branches.iter().map(maximum))?;
        let branch = super::thermal_branch(&report, wire)?;
        let rise = maximum(branch);
        let capacity = if rise > branch.delta_t_k {
            SelfHeating::CAPACITY
        } else {
            0.
        };
        let samples: Vec<_> = h.samples[..count]
            .iter()
            .map(|(t, x)| (*t, x.currents[wire]))
            .collect();
        let g =
            thermal_adjoint::joule_adjoint(&samples, self.wires[wire].ohms, tcr, rth, capacity)?;
        if (g.rise - rise).abs() > 1e-9 * rise || !(rth * g.r_th).is_finite() {
            return Err(Exit::Exec.error("--sens could not reproduce the self-heating peak"));
        }
        objectives.push(GridObjective::Current {
            index: wire,
            weights: g.current,
            direct: g.r0,
        });
        Ok((
            report,
            Temperature {
                wire,
                rise,
                time: g.peak_time,
                rth,
                derivative: g.r_th,
            },
        ))
    }

    fn render(&self, out: &mut String, hotspots: Hotspots<'_>) -> Result<String> {
        let Hotspots {
            name,
            ir_peak,
            em,
            current,
            temperature,
            gradients,
            work,
        } = hotspots;
        let mut human = String::new();
        let text = !outcome::json();
        if text {
            writeln!(
                human,
                "Adjoint sensitivities ranked by |R dJ/dR|. Positive impact favors reducing R."
            )?;
        }
        write!(
            out,
            r#""sensitivities":{{"method":"adjoint","ranking":"abs_fractional_impact","tie_policy":"first_active","reverse_stages":{},"transpose_solves":{},"#,
            work.reverse_stages, work.transpose_solves
        )?;
        let drop_v = ir_peak.signed.abs();
        write!(
            out,
            r#""ir_drop":{{"node":{},"peak_v":{drop_v},"time_s":{},"#,
            quoted(name),
            ir_peak.time
        )?;
        if text {
            writeln!(human, "Worst IR drop at {name}  {drop_v:.8e} V")?;
        }
        self.ranking(out, &mut human, &gradients[0], "ir_drop_v", "V", None)?;
        let amps = current.signed;
        write!(
            out,
            r#","em":{{"segment_index":{em},"segment_id":{},"i_seg_a":{amps},"peak_a":{},"time_s":{},"#,
            quoted(self.wires[em].id),
            amps.abs(),
            current.time
        )?;
        if text {
            writeln!(
                human,
                "Peak wire current on {}  {:.8e} A",
                self.wires[em].id,
                amps.abs()
            )?;
        }
        self.ranking(
            out,
            &mut human,
            &gradients[1],
            "i_peak_a",
            "A",
            Some(amps.signum()),
        )?;
        if let Some(Temperature {
            wire,
            rise,
            time,
            rth,
            derivative,
        }) = temperature
        {
            let id = self.wires[wire].id;
            let basis = if time.is_some() {
                "transient"
            } else {
                "steady"
            };
            write!(
                out,
                r#","temperature":{{"segment_index":{wire},"segment_id":{},"peak_delta_t_k":{rise},"basis":"{basis}","time_s":{},"rth_ambient_k_per_w":{rth},"d_t_max_d_rth_w":{derivative},"rth_fractional_impact_k":{},"#,
                quoted(id),
                json_number(time),
                rth * derivative
            )?;
            // Each wire has an independent shunt. Only the active one
            // contributes to the derivative of their shared CLI setting.
            out.push_str(r#""thermal_resistances":["#);
            let shunts = std::iter::once(wire).chain((0..self.wires.len()).filter(|&i| i != wire));
            for i in shunts {
                if i != wire {
                    out.push(',');
                }
                let d = if i == wire { derivative } else { 0. };
                write!(
                    out,
                    r#"{{"segment_index":{i},"segment_id":{},"d_t_max_d_rth_w":{d},"fractional_impact":{}}}"#,
                    quoted(self.wires[i].id),
                    rth * d
                )?;
            }
            out.push_str("],");
            if text {
                writeln!(
                    human,
                    "Peak temperature rise on {id}  {rise:.8e} K ({basis})"
                )?;
                writeln!(
                    human,
                    "  Rth to ambient on {id}  {derivative:+.8e} K/(K/W)   impact {:+.8e} K",
                    rth * derivative
                )?;
                writeln!(human, "Wire resistance contributions")?;
            }
            self.ranking(out, &mut human, &gradients[2], "t_max_k", "K", None)?;
        }
        out.push_str("},");
        Ok(human)
    }

    fn ranking(
        &self,
        out: &mut String,
        human: &mut String,
        gradient: &Gradient,
        metric: &str,
        unit: &str,
        sign: Option<f64>,
    ) -> Result<()> {
        out.push_str(r#""wires":["#);
        for (rank, item) in gradient.culprits.iter().enumerate() {
            let i = item.parameter_index;
            let r = &self.wires[i];
            let derivative = gradient.derivatives[i];
            let impact = item.fractional_impact;
            let width = r.width.filter(|&w| finite_positive(w)).map(|w| -impact / w);
            if width.is_some_and(|v| !v.is_finite()) {
                return Err("non-finite width sensitivity".into());
            }
            if rank != 0 {
                out.push(',');
            }
            write!(
                out,
                r#"{{"segment_index":{i},"net":{},"segment_id":{},"r_ohm":{},"d_{metric}_per_ohm":{derivative},"d_{metric}_per_m":{},"fractional_impact":{impact}"#,
                quoted(r.net),
                quoted(r.id),
                r.ohms,
                json_number(width)
            )?;
            if let Some(s) = sign {
                write!(out, r#","d_i_seg_a_per_ohm":{}"#, s * derivative)?;
            }
            out.push('}');
            if !outcome::json() && rank < 10 {
                writeln!(
                    human,
                    "  {:2}. {}/{}   {derivative:+.8e} {unit}/ohm   impact {impact:+.8e} {unit}",
                    rank + 1,
                    r.net,
                    r.id
                )?;
            }
        }
        out.push_str("]}");
        Ok(())
    }
}
