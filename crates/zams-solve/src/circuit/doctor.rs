//! Optional cold-path evidence. Each speculative worker owns a separate capture.
use super::*;

#[derive(Clone, Debug)]
pub enum RowId {
    Node(String),
    Branch(String),
    OsdiInternal { instance: usize, local: String },
    Storage(usize),
}
#[derive(Clone, Debug)]
pub struct Residual {
    pub row: RowId,
    pub residual: f64,
    pub ratio: f64,
    pub voltage: bool,
}
#[derive(Clone, Debug)]
pub struct RecoveryAttempt {
    pub stage: &'static str,
    pub lane: Option<usize>,
    pub seed_variant: usize,
    pub reached: Option<f64>,
    pub iterations: usize,
    pub success: bool,
    pub worst: Option<Residual>,
}
#[derive(Debug, Default)]
pub struct ConvergenceTrace {
    pub attempts: Vec<RecoveryAttempt>,
    pub residuals: Vec<Residual>,
    pub x: Vec<f64>,
    pub time: f64,
}

type FailedIterate = (Vec<f64>, f64, Option<(f64, Vec<f64>)>);
#[derive(Debug, Default)]
pub(super) struct Capture {
    pub(super) pending: BTreeMap<usize, RecoveryAttempt>,
    pub(super) attempts: Vec<RecoveryAttempt>,
    direct: Option<(Vec<f64>, f64, Vec<Residual>)>,
    pub(super) reached: Option<f64>,
    failed: Option<FailedIterate>,
}

impl Circuit {
    pub fn enable_convergence_trace(&mut self) {
        self.doctor = Some(Default::default());
    }
    #[cold]
    pub(super) fn capture_failure(&self, t: f64, x: &[f64], eq: Equation) {
        if let Some(trace) = &self.doctor {
            let history = match eq {
                Equation::Transient(k, h) => Some((k, h.to_vec())),
                _ => None,
            };
            trace.lock().unwrap().failed = Some((x.to_vec(), t, history));
        }
    }
    pub(super) fn record_stage(
        &self,
        stage: &'static str,
        solve: impl FnOnce() -> Result<Vec<f64>>,
    ) -> Result<Vec<f64>> {
        let Some(trace) = &self.doctor else {
            return solve();
        };
        let before = self.dc_stats().iterations;
        {
            let mut trace = trace.lock().unwrap();
            trace.failed = None;
            trace.reached = None;
        }
        let result = solve();
        let iterations = self.dc_stats().iterations.saturating_sub(before);
        let worst = self.failed_rows().into_iter().next();
        let mut trace = trace.lock().unwrap();
        let reached = trace.reached;
        trace.attempts.push(RecoveryAttempt {
            stage,
            lane: None,
            seed_variant: 0,
            reached,
            iterations,
            worst,
            success: result.is_ok(),
        });
        result
    }
    pub(super) fn dc_newton_traced(
        &self,
        t: f64,
        x: &[f64],
        backend: &Backend,
        terms: DcTerms,
        stop: &AtomicBool,
    ) -> std::result::Result<Vec<f64>, (StageFailure, Vec<f64>)> {
        let trace = self.doctor.as_ref().unwrap();
        trace.lock().unwrap().failed = None;
        let before = self.dc_stats().iterations;
        let result = self
            .validate_dc_guess(x, "Newton")
            .map_err(StageFailure::from)
            .and_then(|_| self.newton(t, x, Equation::Dc(terms), backend, &mut None, stop))
            .map(|v| v.0);
        let iterations = self.dc_stats().iterations - before;
        let mut trace = trace.lock().unwrap();
        trace.attempts.push(RecoveryAttempt {
            stage: "newton",
            lane: None,
            seed_variant: 0,
            reached: None,
            iterations,
            success: result.is_ok(),
            worst: None,
        });
        result.map_err(|e| (e, trace.failed.take().map_or_else(|| x.to_vec(), |f| f.0)))
    }
    pub(super) fn record_direct_failure(&self, t: f64, x: Vec<f64>, terms: DcTerms) {
        let rows = self.rank_rows(t, &x, terms, None);
        let mut trace = self.doctor.as_ref().unwrap().lock().unwrap();
        trace.attempts.last_mut().unwrap().worst = rows.first().cloned();
        trace.direct = Some((x, t, rows));
    }
    pub(super) fn clear_dc_failure(&self) {
        if let Some(trace) = &self.doctor {
            let mut cap = trace.lock().unwrap();
            cap.direct = None;
            cap.failed = None;
        }
    }
    // A failed zero-time projection has no BDF history to rank. Keep its
    // actual event time and left limit for the diagnostic and law scanner.
    pub(super) fn capture_event_failure(&self, t: f64, x: &[f64]) {
        if let Some(trace) = &self.doctor {
            trace.lock().unwrap().failed = Some((x.to_vec(), t, None));
        }
    }
    pub(super) fn failed_rows(&self) -> Vec<Residual> {
        let failed = self.doctor.as_ref().unwrap().lock().unwrap().failed.take();
        failed.map_or_else(Vec::new, |(x, t, h)| {
            self.rank_rows(t, &x, DcTerms::CLEAN, h)
        })
    }
    pub fn convergence_trace(&self) -> ConvergenceTrace {
        let Some(trace) = &self.doctor else {
            return Default::default();
        };
        let mut cap = std::mem::take(&mut *trace.lock().unwrap());
        let (x, time, residuals) = match cap.failed.take() {
            Some((x, t, Some(h))) => {
                let rows = self.rank_rows(t, &x, DcTerms::CLEAN, Some(h));
                (x, t, rows)
            }
            Some((x, t, None)) if cap.direct.is_none() => (x, t, vec![]),
            _ => cap.direct.unwrap_or_else(|| (self.initial(), 0., vec![])),
        };
        ConvergenceTrace {
            attempts: cap.attempts,
            residuals,
            x,
            time,
        }
    }
    fn doctor_row(&self, i: usize) -> RowId {
        if let Some((name, _)) = self.core.branches.iter().find(|(_, n)| n.0 == i) {
            return RowId::Branch(name.to_owned());
        }
        if let Some((name, _)) = self.named_nodes().find(|(_, n)| n.0 == i) {
            return RowId::Node(name.to_owned());
        }
        let mut slot = i.checked_sub(self.core.init.len());
        for (instance, l) in self.core.layouts.iter().enumerate() {
            if let Some(j) = slot {
                if let Some(name) = l.local_names().get(j) {
                    return RowId::OsdiInternal {
                        instance,
                        local: name.to_string(),
                    };
                }
                slot = Some(j - l.local_names().len());
            } else if let Some(name) = l.node_name(i) {
                return RowId::OsdiInternal {
                    instance,
                    local: name.to_owned(),
                };
            }
        }
        RowId::Storage(i)
    }
    // The watchdog replaces rhs with a correction. Sample unlimited physical
    // laws afresh at the retained iterate, including the actual BDF history.
    fn rank_rows(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        history: Option<(f64, Vec<f64>)>,
    ) -> Vec<Residual> {
        let image = self.native_snapshot();
        let sample = self.terminal_balance(t, x, terms, history.is_some());
        let charge = history.as_ref().and_then(|_| self.charges_at(t, x).ok());
        let _ = self.native_restore(&image);
        let Ok((mut r, mut scale, _)) = sample else {
            return vec![];
        };
        if let Some((k, h)) = history {
            let Some(q) = charge else { return vec![] };
            for (i, &v) in q.iter().take(r.len()).enumerate() {
                let d = k * v - h.get(i).copied().unwrap_or_default();
                r[i] += d;
                scale[i] += d.abs();
            }
        }
        let top = TopFive::from_scores(r.iter().enumerate().map(|(i, v)| {
            let atol = if self.source_branch(i) {
                self.core.tolerances[2].min(1e-12)
            } else {
                self.residual_atol(i, self.current_tolerance())
            };
            (i, v.abs() / (atol + 1e-10 * scale[i]))
        }));
        top.entries
            .into_iter()
            .filter(|(_, ratio)| *ratio >= 1.)
            .map(|(i, ratio)| Residual {
                row: self.doctor_row(i),
                residual: r[i],
                ratio,
                voltage: self.source_branch(i),
            })
            .collect()
    }

    /// Intrinsic models in assembly order, including anonymous devices.
    pub fn mos_models(&self) -> impl Iterator<Item = &Mos1> {
        self.mos1_devices()
    }
    /// Intrinsic models with the total stamped D/S access resistance in ohms.
    pub fn mos_models_with_series(&self) -> impl Iterator<Item = (&Mos1, f64)> {
        self.core
            .sens_devices
            .ordinary()
            .iter()
            .filter_map(|(_, device)| {
                let sens::Device::Mos1(m, _, parts) = device else {
                    return None;
                };
                let r = parts.series.clone().map(|i| self.core.resistors[i].2).sum();
                Some((m.as_ref(), r))
            })
    }
    pub fn mos_terminal_flows(&self, x: &[f64]) -> Vec<Vec<f64>> {
        self.mos1_devices()
            .map(|m| terminal::stamp(m, x).f)
            .collect()
    }
    pub fn bipolar_flows(&self, x: &[f64]) -> Vec<Vec<f64>> {
        self.core
            .bjts
            .iter()
            .map(|m| {
                let stamp = terminal::stamp(m.as_ref(), x);
                m.external_pins().map(|i| stamp.f[i]).to_vec()
            })
            .collect()
    }
    /// Total collector and emitter access resistance after area and M scaling.
    pub fn bjt_series_resistance(&self, index: usize) -> Option<f64> {
        Some(self.core.bjts.get(index)?.ce_series_resistance())
    }
    /// Stamped anode access resistance for the junction sampled by diode_bias.
    pub fn diode_series_resistance(&self, index: usize) -> Option<f64> {
        let DiodeInstance::Standard(i) = self.core.diode_instances.get(index)? else {
            return None;
        };
        Some(
            self.core.diodes[*i]
                .series_resistor
                .map_or(0., |r| self.core.resistors[r].2),
        )
    }
    pub fn diode_bias(&self, index: usize, x: &[f64]) -> Option<(f64, f64)> {
        let DiodeInstance::Standard(i) = self.core.diode_instances.get(index)? else {
            return None;
        };
        let (_, i, g) = self.core.diodes[*i].operating_point(x);
        Some((i, g))
    }
    pub fn switch_conductance(&self, index: usize) -> Option<f64> {
        self.switches.get(index).map(|s| 1. / s.resistance())
    }
    /// Contact conductance at the sampled voltage or controlling branch current.
    pub fn switch_conductance_at(&self, index: usize, x: &[f64]) -> Option<f64> {
        let s = self.switches.get(index)?;
        if s.hysteresis >= 0. {
            return self.switch_conductance(index);
        }
        let (p, n) = s.control?;
        let control = voltage(x, p) - voltage(x, n);
        let (fraction, _) =
            crate::device::SmoothSwitch::fraction(control, s.threshold, -s.hysteresis);
        // The smooth stamp is in parallel with the fixed off-state contact.
        let ron = if self.core.switch_branches.contains_key(&index) {
            s.branch_ron()
        } else {
            s.ron
        };
        let off = s.roff.recip();
        Some(off + (ron.recip() - off) * fraction)
    }
    /// Sample discrete contacts from their incoming hysteresis state without
    /// changing the accepted circuit or using its post-event switch word.
    pub fn with_switch_bias(&self, incoming: &[bool], bias: &[f64]) -> Result<Self> {
        if bias.len() != self.core.init.len() {
            return Err(error("switch bias has the wrong dimension"));
        }
        let mut sample = self.clone();
        sample.seed_switch_state(incoming)?;
        sample.update_switches(bias);
        Ok(sample)
    }
    /// Evaluate G and F cards using the assembled control nodes, including
    /// resolved branch references and delay taps.
    pub fn controlled_currents<'a>(&'a self, x: &'a [f64]) -> impl Iterator<Item = (&'a str, f64)> {
        self.core.sens_devices.ordinary().iter().filter_map(move |(name, device)| {
            let sens::Device::Gain { control: (p, n), gain, voltage: false, .. } = device else {
                return None;
            };
            Some((name.as_str(), gain * (voltage(x, *p) - voltage(x, *n))))
        })
    }

    /// A fixed bias, as opposed to a waveform with the same initial value.
    pub fn source_is_dc(&self, name: &str) -> bool {
        self.sweep_source(name)
            .is_ok_and(|src| matches!(self.core.sources[src.index].2, Source::Dc(_)))
    }

    pub fn source_high(&self, name: &str) -> Option<f64> {
        self.source_levels(name).map(|(_, high)| high)
    }
    /// Transient low and high levels, independent of an explicit DC bias.
    pub fn source_levels(&self, name: &str) -> Option<(f64, f64)> {
        let i = self.sweep_source(name).ok()?.index;
        Some(match &self.core.sources[i].2 {
            Source::Pulse(p) => (p.lo.min(p.hi), p.lo.max(p.hi)),
            Source::Pwl(p) | Source::RepeatingPwl(RepeatingPwl { points: p, .. }) => {
                let first = p.first()?.1;
                p.iter()
                    .fold((first, first), |(lo, hi), &(_, v)| (lo.min(v), hi.max(v)))
            }
            Source::Analytic(w) => w.levels()?,
            Source::Dc(v) => (*v, *v),
        })
    }
    pub fn source_bias(&self, name: &str, t: f64, tran: bool) -> Option<f64> {
        let src = self.sweep_source(name).ok()?;
        Some(self.source_value(DcTerms::CLEAN, src.index, t, tran))
    }
    pub fn node_capacitances(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        let matrix = self.capacitance(t, x)?;
        Ok((0..matrix.dim()).map(|i| matrix.get(i, i)).collect())
    }

    pub fn has_transistor_access_resistors(&self) -> bool {
        self.core.bjts.iter().any(|b| b.external_pins() != [0, 1, 2, 3])
            || self.core.sens_devices.ordinary().iter().any(|(_, device)| {
                matches!(device, sens::Device::Mos1(_, _, parts) if !parts.series.is_empty())
            })
    }

    /// Nodal storage at the solved bias, assigning intrinsic transistor
    /// plates to their external pins across access resistors. Eliminating
    /// those resistors in G+sC would mix transconductance into the load.
    pub fn node_load_capacitances(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        let matrix = self.capacitance(t, x)?;
        self.project_load_capacitances(x, Some(&matrix))
    }

    /// Just the BJT and MOS1 loads for callers that reduce other devices
    /// (e.g. diodes and shared BSIM4 tiles) at their own public terminals.
    pub fn transistor_load_capacitances(&self, x: &[f64]) -> Result<Vec<f64>> {
        if x.len() != self.core.init.len() {
            return Err(error("transistor bias dimension"));
        }
        self.project_load_capacitances(x, None)
    }

    fn project_load_capacitances(&self, x: &[f64], matrix: Option<&Matrix>) -> Result<Vec<f64>> {
        let mut pins: Vec<_> = (0..x.len()).map(Node).collect();
        for b in &self.core.bjts {
            for (i, outer) in b.external_pins().into_iter().enumerate() {
                if i != outer {
                    pins[b.nodes()[i].0] = b.nodes()[outer];
                }
            }
        }
        for (_, device) in self.core.sens_devices.ordinary() {
            if let sens::Device::Mos1(_, _, parts) = device {
                for i in parts.series.clone() {
                    let (outer, inner, _) = self.core.resistors[i];
                    pins[inner.0] = outer;
                }
            }
        }
        // Tie both axes before taking the diagonal so a capacitor between
        // two terminals on the same net contributes zero.
        let mut loads = vec![0.; pins.len()];
        let mut add = |row: Node, col: Node, value: f64| {
            if row != GROUND && col != GROUND {
                let pin = pins[row.0];
                if pin != GROUND && pin == pins[col.0] {
                    loads[pin.0] += value;
                }
            }
        };
        if let Some(matrix) = matrix {
            for i in 0..matrix.dim() {
                for &(j, value) in matrix.row(i) {
                    add(Node(i), Node(j), value);
                }
            }
        } else {
            let mut add_device = |dev: &dyn DeviceEval| {
                let nodes = dev.nodes();
                let stamp = terminal::stamp(dev, x);
                for (i, &row) in nodes.iter().enumerate() {
                    for (j, &col) in nodes.iter().enumerate() {
                        add(row, col, stamp.jq[i * nodes.len() + j]);
                    }
                }
            };
            for b in &self.core.bjts {
                add_device(b.as_ref());
            }
            for (_, device) in self.core.sens_devices.ordinary() {
                if let sens::Device::Mos1(m, _, parts) = device {
                    add_device(m.as_ref());
                    let junctions = parts.channel - parts.junctions..parts.channel;
                    for junction in &self.core.devices[junctions] {
                        add_device(junction.0.as_ref());
                    }
                }
            }
        }
        // Only the intrinsic Meyer rate equations need reduction here.
        for caps in self.meyer_caps(x) {
            let caps = caps?;
            for (i, &row) in caps.nodes.iter().enumerate() {
                for (j, &col) in caps.nodes.iter().enumerate() {
                    add(row, col, caps.c[i * caps.nodes.len() + j]);
                }
            }
        }
        if loads.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite load capacitance"));
        }
        Ok(loads)
    }
}
