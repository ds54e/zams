//! Deck adapters for the bipolar DC and native accepted-grid adjoints.
use super::{
    circuit, hb, lti, parameter_label, transient_config, transient_request, CheckpointSchedule,
    Circuit, Extra, Flags, LoadedDeck, Result, SensOutput, Table, TransientParameter, GROUND,
};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{
    adjoint::{ParamScope, ScopedParam, TransientObjective},
    bjt_adjoint, osdi_adjoint, DcMismatchDerivative,
};

// Two nested, centered stencils need enough separation to resolve small
// terminal charges after cancellation, even on the finer pair.
const RELATIVE_STEP: f64 = 2e-5;

enum Mode {
    Bjt,
    Osdi(
        Option<CheckpointSchedule>,
        crate::solver_options::SolverOptions,
    ),
}

pub(super) struct Request {
    mode: Mode,
    probe: Option<[String; 2]>,
    parameters: BTreeSet<String>,
}

struct Report {
    output: f64,
    rows: BTreeMap<String, DcMismatchDerivative>,
    checkpoints: Option<usize>,
}

impl Request {
    pub(super) fn parse(flags: &Flags) -> Result<Option<Self>> {
        let Some(mode) = flags.get("--compact") else {
            if flags.contains_key("--param") {
                return Err("sens --param requires --compact bjt or osdi".into());
            }
            return Ok(None);
        };
        if lti::sweep_override(flags) {
            return Err("compact sensitivity does not support AC sweeps".into());
        }
        let analysis = flags.get("--analysis").map(String::as_str);
        let mut probe = flags.get("--probe").map(String::as_str);
        let mode = match mode.as_str() {
            "bjt" => {
                if !matches!(analysis, None | Some("dc" | "op"))
                    || [
                        "--checkpoints",
                        "--preset",
                        "--osdi",
                        "--typed-vams",
                        "--parasitics",
                    ]
                    .iter()
                    .any(|k| flags.contains_key(*k))
                {
                    return Err("--compact bjt requires a standalone DC bipolar deck".into());
                }
                Mode::Bjt
            }
            "osdi" => {
                let solver = crate::solver_options::Surface::Sens.resolve(flags)?;
                if !matches!(analysis, None | Some("tran"))
                    || solver.preset != crate::solver_options::Preset::Cx
                {
                    return Err(
                        "--compact osdi requires transient sensitivity with preset cx".into(),
                    );
                }
                let request = transient_request(flags)?;
                if let Some(req) = &request {
                    probe = req.probe;
                }
                Mode::Osdi(request.and_then(|r| r.schedule), solver)
            }
            _ => return Err("--compact requires bjt or osdi".into()),
        };
        let mut parameters = BTreeSet::new();
        if let Some(list) = flags.get("--param") {
            for name in list.split(',').map(str::trim) {
                if name.is_empty() || !parameters.insert(name.to_ascii_lowercase()) {
                    return Err(format!("empty or repeated --param entry {name:?}").into());
                }
            }
        }
        Ok(Some(Self {
            mode,
            probe: probe.map(crate::rf::voltage_nodes).transpose()?,
            parameters,
        }))
    }

    pub(super) fn analysis(&self) -> &'static str {
        // The reference adjoint builds its own OP network. Keep the ordinary
        // sensitivity capability checks on the generic path.
        match self.mode {
            Mode::Bjt => "op",
            Mode::Osdi(..) => "tran",
        }
    }

    fn select<T>(&self, axes: &mut BTreeMap<String, T>) -> Result<()> {
        if !self.parameters.is_empty() {
            for key in &self.parameters {
                if !axes.contains_key(key) {
                    return Err(format!("unknown or unsupported compact parameter {key}").into());
                }
            }
            axes.retain(|name, _| self.parameters.contains(name));
        }
        if axes.is_empty() {
            return Err("no supported compact sensitivity parameters".into());
        }
        Ok(())
    }

    pub(super) fn run(self, deck: &LoadedDeck, table: &mut Table, workers: usize) -> Result<()> {
        if deck.sens.as_ref().is_some_and(|s| s.sweep.is_some()) {
            return Err("compact sensitivity does not support a .sens AC sweep".into());
        }
        if deck.uic || !deck.ic.is_empty() {
            return Err("compact sensitivity requires an unclamped DC point without UIC".into());
        }
        let output = match (&self.probe, deck.sens.as_ref().map(|s| &s.output)) {
            (Some([p, n]), _) => (deck.node_name(p)?, deck.node_name(n)?),
            (None, Some(SensOutput::Voltage(p, n))) => (p.as_str(), n.as_str()),
            _ => return Err("compact sensitivity requires --probe or .sens V(out[,ref])".into()),
        };
        let report = match self.mode {
            Mode::Bjt => self.bipolar(deck, output)?,
            Mode::Osdi(schedule, solver) => self.native(deck, output, schedule, workers, solver)?,
        };
        let checkpoints = report.checkpoints.filter(|_| table.json);
        table.columns(
            ["parameter", "value", "derivative", "output_v"]
                .into_iter()
                .chain(checkpoints.map(|_| "checkpoints_used"))
                .map(String::from),
        )?;
        for (name, d) in table.contributors(report.rows.into_iter(), |(_, d)| d.derivative.abs()) {
            let label = hb::quoted(&name, table.json);
            let fields = [d.nominal, d.derivative, report.output]
                .into_iter()
                .chain(checkpoints.map(|n| n as f64));
            table.screening_row(format_args!("{label}"), fields.map(Some));
        }
        Ok(())
    }

    fn bipolar(&self, deck: &LoadedDeck, output: (&str, &str)) -> Result<Report> {
        // reference() builds its own network from SpiceDeck. Never silently omit
        // a CLI-only stamp, and carry over the front end's cold Newton hints.
        if !deck.rf.ports.is_empty()
            || !deck.rf.lines.is_empty()
            || !deck.nports.is_empty()
            || !deck.typed.is_empty()
            || deck.parasitics.is_some()
        {
            return Err("unsupported external stamps in BJT sensitivity".into());
        }
        let mut base = Cow::Borrowed(&deck.base);
        for (extra, _) in &deck.extra {
            let Extra::Nodeset(node, value) = extra else {
                return Err("unsupported extra device in BJT sensitivity".into());
            };
            base.to_mut().nodeset.insert(node.clone(), *value);
        }
        let report = bjt_adjoint::reference(&base, output).map_err(crate::outcome::execution)?;
        let mut rows = BTreeMap::new();
        for (key, (value, gradient)) in report.gradients {
            // The adjoint differentiates flattened R/C/L values. Report the
            // original card and move all its parallel copies together.
            let (nominal, scale) = deck
                .rf
                .resistor_nominals
                .get(&key)
                .or_else(|| deck.sensitivity_nominals.get(&key))
                .copied()
                .unwrap_or((value, 1.));
            let d = DcMismatchDerivative {
                nominal,
                derivative: gradient.v_bg_dc * scale,
            };
            let name = parameter_label(deck, &key);
            if !d.derivative.is_finite() || rows.insert(name.clone(), d).is_some() {
                return Err(format!("invalid or ambiguous BJT parameter {name}").into());
            }
        }
        self.select(&mut rows)?;
        Ok(Report {
            output: report.value.v_bg_dc,
            rows,
            checkpoints: None,
        })
    }

    fn axes(&self, deck: &LoadedDeck, c: &Circuit) -> Result<BTreeMap<String, Vec<ScopedParam>>> {
        let mut axes = BTreeMap::new();
        let devices: Vec<_> = deck
            .elements()
            .iter()
            .filter(|e| crate::deck::osdi_instance(deck, e))
            .collect();
        if devices.is_empty() {
            return Err("--compact osdi requires native OSDI instances".into());
        }
        for (instance, e) in devices.iter().enumerate() {
            for mut p in c.transient_osdi_parameters(instance)? {
                if self.parameters.is_empty() && !matches!(p.name.as_str(), "w" | "l") {
                    continue;
                }
                // The recipe supplies cbrt(epsilon) times the effective value
                // in native units, including any geometry scaling and aliases.
                p.step *= RELATIVE_STEP / f64::EPSILON.cbrt();
                let field = if p.name == "$mfactor" { "m" } else { &p.name };
                let name = format!("{}.{field}", deck.display_name(&e.name));
                if axes.insert(name.clone(), vec![p]).is_some() {
                    return Err(format!("ambiguous OSDI parameter {name}").into());
                }
            }
        }
        // A solver model axis varies a private copy. Differentiate every
        // consumer of an explicitly requested card field in assembly order.
        for key in &self.parameters {
            let Some((model, field)) = key.rsplit_once('.') else {
                continue;
            };
            let Some(card) = deck.models.get(model) else {
                continue;
            };
            let mut fields = card
                .numeric
                .iter()
                .filter(|(k, _)| k.eq_ignore_ascii_case(field));
            let Some((name, value)) = fields.next() else {
                continue;
            };
            if fields.next().is_some() || axes.contains_key(key) {
                return Err(format!("ambiguous OSDI parameter {key}").into());
            }
            for (instance, e) in devices.iter().enumerate() {
                if e.args.first().is_some_and(|m| m == model) {
                    axes.entry(key.clone()).or_default().push(ScopedParam {
                        instance,
                        scope: ParamScope::Model,
                        name: name.clone(),
                        step: if *value == 0. {
                            1e-9
                        } else {
                            value.abs() * RELATIVE_STEP
                        },
                    });
                }
            }
        }
        self.select(&mut axes)?;
        Ok(axes)
    }

    fn native(
        &self,
        deck: &LoadedDeck,
        output: (&str, &str),
        schedule: Option<CheckpointSchedule>,
        workers: usize,
        solver: crate::solver_options::SolverOptions,
    ) -> Result<Report> {
        let (_, stop) = deck.tran.ok_or("--compact osdi requires a .tran card")?;
        let c = circuit(deck)?;
        c.set_osdi_workers(workers);
        let (p, n) = SensOutput::Voltage(output.0.into(), output.1.into()).resolve(&c)?;
        if p == GROUND || p == n {
            return Err(
                "OSDI sensitivity requires a non-ground output distinct from its reference".into(),
            );
        }
        let axes = self.axes(deck, &c)?;
        let params: Vec<_> = axes
            .values()
            .flatten()
            .cloned()
            .map(TransientParameter::Osdi)
            .collect();
        let config = transient_config(deck, workers, solver)?;
        let resistances = deck.resistances(&c)?;
        let mut sim = resistances
            .start(c, config, vec![])
            .map_err(crate::outcome::execution)?;
        resistances.check_implicit_tran(&mut sim, stop)?;
        let result = osdi_adjoint::transient_sensitivity(
            &mut sim,
            stop,
            TransientObjective::Differential { p, n },
            &params,
            osdi_adjoint::Options {
                schedule,
                ..Default::default()
            },
        )
        .map_err(crate::outcome::execution)?;
        if result.gradients.len() != params.len() || !result.value.is_finite() {
            return Err("incomplete OSDI adjoint result".into());
        }
        crate::sim::observe_run(&sim, 0)?;
        let mut rows = BTreeMap::new();
        let mut gradients = result.gradients.as_slice();
        for (key, group) in axes {
            let (terms, rest) = gradients.split_at(group.len());
            gradients = rest;
            let nominal = terms[0].nominal;
            let derivative: f64 = terms.iter().map(|g| g.derivative).sum();
            if !derivative.is_finite() || terms.iter().any(|g| g.nominal != nominal) {
                return Err(format!("inconsistent OSDI parameter {key}").into());
            }
            rows.insert(
                key,
                DcMismatchDerivative {
                    nominal,
                    derivative,
                },
            );
        }
        Ok(Report {
            output: result.value,
            rows,
            checkpoints: Some(result.peak_checkpoints),
        })
    }
}

#[test]
fn compact_transient_resolves_the_selected_preset_before_loading_osdi() {
    let mut flags = Flags::from([
        ("--compact".into(), "osdi".into()),
        ("--preset".into(), "cx".into()),
    ]);
    let request = Request::parse(&flags).unwrap().unwrap();
    let Mode::Osdi(_, solver) = request.mode else {
        panic!("expected OSDI mode")
    };
    assert_eq!(solver.preset, crate::solver_options::Preset::Cx);
    flags.insert("--preset".into(), "ax".into());
    assert!(
        matches!(Request::parse(&flags), Err(e) if e.to_string().contains("requires transient sensitivity with preset cx"))
    );
}
